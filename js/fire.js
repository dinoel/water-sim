/*
 * fire.js — heat in the liquid: what makes oil catch fire and keep it burning.
 *
 * A pool of oil does not burn as a liquid. Its vapour burns, in the air above it, and the
 * liquid only evaporates — exactly as fast as the flame heats its surface. That loop is
 * the whole of a pool fire, and it is split between two files:
 *
 *   here (CPU)   — every particle with a free surface is heated by what the gas above it
 *                  radiates and blows onto it, conducts the heat down into itself, and
 *                  evaporates; the vapour is handed to the gas as a source;
 *   gas.js (GPU) — the vapour mixes with air, burns where it is hot enough, makes soot,
 *                  rises, and radiates; what reaches the surface comes back here.
 *
 * Nothing in between is scripted: whether a spot ignites, whether the flame holds, how
 * fast it creeps across the pool and how fast the pool burns down all come out of that
 * exchange. The numbers that close it are the real ones for olive oil (solver.js).
 *
 * Why a profile under the surface. Oil ignites when its top fraction of a millimetre
 * reaches the fire point, ~360 °C, while a particle is 4.7 cm of oil: as one lump it would
 * need minutes under a blowtorch, where the real surface needs seconds. So an exposed
 * particle carries SKIN_N nodes, 0.2 to 5.4 mm thick, under its free surface, solved
 * implicitly by conduction, with the body of the particle below. When the particle goes
 * under, the profile is folded back into its body with the heat it held.
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory(require('./solver.js'));
  else root.WaterFire = factory(root.WaterSolver);
}(typeof self !== 'undefined' ? self : this, function (WS) {
  'use strict';

  var SIGMA = 5.670374e-8;
  var T0 = WS.T_AMBIENT;
  var SKIN_N = WS.SKIN_N;
  var SKIN_D = [0.0002, 0.0006, 0.0018, 0.0054];      // m, top to bottom
  var SKIN_TOT = SKIN_D[0] + SKIN_D[1] + SKIN_D[2] + SKIN_D[3];
  var CP_AIR = 1005;
  var M_AIR = 0.029;
  var Y_HUMID = 0.0073;       // water vapour in the room: 50 % at 20 °C
  // |nrm| of a particle on the free surface is ~1.05-1.1, inside the liquid ~0.04
  var SURF_N = 0.5;
  /*
   * Convection between the gas and the surface. Still air gives ~10 W/m²·K; a flame
   * licking the surface or a torch jet blowing on it several times more. A plain linear
   * fit in the gas speed — the torch at 6 m/s comes to ~60, a blowtorch's ~100 kW/m².
   */
  var H_NAT = 10, H_FORCED = 8;
  var MAX_SRC = 16384;
  var MIN_FLUX = 1e-4;        // kg/m²·s: below this a surface sends no fuel to the gas
  var MIN_STEAM = 1e-3;       // ... and no steam: warm water breathes, it does not steam
  var MIN_HEAT = 1500;        // W/m²: a surface this much hotter than the air sends it heat
  var CP_VAP = 1300;          // J/kg·K of the vapour leaving the surface
  var SRC = 6;                // floats per source: x, y, fuel kg, steam kg, E kJ/K, E·Ts

  /* The default gas: still room air, and nothing radiating. */
  var STILL = { qIso: 0, qDirX: 0, qDirY: 0, T: T0, Yo: 0.233, speed: 0, Yf: 0 };

  function Fire(fluid, opts) {
    opts = opts || {};
    this.f = fluid;
    this.gas = null;                 // set by the caller: anything with sample(x, y, out)
                                     // (gas.js) giving the fields of STILL
    this.src = new Float32Array(MAX_SRC * SRC); // per m of depth: x, y, fuel kg, steam kg,
                                                // and the exchange with the air (see step)
    this.nSrc = 0;
    this.dropped = 0;
    this.vapour = 0;                 // fuel evaporated, kg/s per m of depth (smoothed)
    this.exposed = 0;                // particles with a free surface in the last step
    this.removed = 0;
    this.heater = opts.heater || null;
    this.surface = new Float32Array(fluid.max * 3);  // stable while workers sort
    this._open = new Uint8Array(fluid.max);
    this._steam = new Float32Array(fluid.max);
    this._g = { qIso: 0, qDirX: 0, qDirY: 0, T: T0, Yo: 0.233, speed: 0, Yf: 0 };
    this._kill = new Int32Array(fluid.max);
    // scratch for the tridiagonal solve
    this._a = new Float64Array(SKIN_N); this._b = new Float64Array(SKIN_N);
    this._c = new Float64Array(SKIN_N); this._d = new Float64Array(SKIN_N);
  }

  /* Sources handed to the gas since it last took them. */
  Fire.prototype.takeSources = function () {
    var n = this.nSrc;
    this.nSrc = 0;
    return { data: this.src, n: n };
  };
  Fire.prototype.clear = function () {
    this.nSrc = this.vapour = this.exposed = 0;
    this.heater = null;
  };

  Fire.prototype.temperatureAt = function (x, y) {
    var best = Infinity, T = null, a = this.surface;
    for (var k = 0; k < this.exposed * 3; k += 3) {
      var dx = a[k] - x, dy = a[k + 1] - y, d = dx * dx + dy * dy * 0.06;
      if (Math.abs(dx) < 0.09 && dy >= -this.f.dp && dy < 0.4 && d < best) {
        best = d; T = a[k + 2];
      }
    }
    return T;
  };

  Fire.prototype._push = function (x, y, fuel, steam, E, Ts) {
    if (this.nSrc >= MAX_SRC) { this.dropped++; return; }
    var o = this.nSrc++ * SRC, s = this.src;
    s[o] = x; s[o + 1] = y; s[o + 2] = fuel; s[o + 3] = steam; s[o + 4] = E; s[o + 5] = E * Ts;
  };

  /*
   * The vapour pressure of the liquid at the surface, as a mole fraction in the air just
   * above it (Clausius–Clapeyron, normalised at the boiling point), and the mass flux it
   * drives into the air, kg/m²·s. Stefan flow is in it: ln(1 + B), so the flux runs away
   * as the surface nears the boiling point instead of stopping at one atmosphere. Air
   * holding more vapour than the surface would gives it back: negative, condensation.
   */
  function evapFlux(th, Ts, h, Tg, yInf) {
    var X = Math.exp(-th.hv * (1 / Ts - 1 / th.Tb));
    if (X > 0.999) X = 0.999;
    var Ys = X * th.M / (X * th.M + (1 - X) * M_AIR);
    var B = (Ys - yInf) / (1 - Ys);
    if (!(B > -0.95)) B = -0.95;
    return h / CP_AIR * Math.log(1 + B);           // h_m·ρ = h/c_p for a Lewis number of one
  }

  // Surface stress is the tangential gradient of surface tension. Oil's
  // tension falls with temperature, so both ends flow toward the colder end.
  // The thin film outruns a whole particle. Exchange the heat of the swept
  // film and its return flow explicitly, conserving the heat of each layer.
  function marangoni(f, i, j, dx, dy, dt) {
    var nx = f.nrmX[i] + f.nrmX[j], ny = f.nrmY[i] + f.nrmY[j];
    var nn = nx * nx + ny * ny;
    if (nn < 0.5) return;
    var dot = (dx * nx + dy * ny) / nn;
    var tx = dx - nx * dot, ty = dy - ny * dot;
    var r = Math.sqrt(tx * tx + ty * ty);
    if (r < 0.5 * f.dp) return;
    var a = i * SKIN_N, b = j * SKIN_N, sk = f.skin;
    var stress = 0.00007 * (sk[a] - sk[b]) / r;   // Pa
    var dv = dt * stress / (2 * f.materials[f.mat[i]].density * SKIN_D[0]);
    f.vx[i] += dv * tx / r; f.vx[j] += dv * tx / r;
    f.vy[i] += dv * ty / r; f.vy[j] += dv * ty / r;
    // Viscous shear across a millimetre of hot oil, viscosity ~0.01 Pa s.
    var swept = Math.min(0.25, Math.abs(stress) * 0.001 / 0.01 * dt / r);
    for (var k = 0; k < 2; k++) {
      var heat = (sk[a + k] - sk[b + k]) * swept;
      sk[a + k] -= heat; sk[b + k] += heat;
    }
  }

  // An unresolved film of water in contact with hotter oil flashes to
  // steam. Charge the oil both sensible and latent heat. Only a submerged
  // contact can do expansion work on the oil above it.
  Fire.prototype.boil = function (i, j, area, dt) {
    var f = this.f, oil = f.materials[f.mat[i]], water = f.materials[f.mat[j]];
    var th = water.thermal, excess = f.temp[i] - th.Tb;
    if (excess <= 0) return;
    var volume = f.dp * f.dp * Math.sqrt(3) / 2;
    var cost = th.Lv + th.c * Math.max(0, th.Tb - f.temp[j]);
    var m = Math.min(5000 * excess * area * dt / cost,
                     (1 - f.burnt[j]) * water.density * volume);
    if (m <= 0) return;
    f.temp[i] -= m * cost / (oil.density * oil.thermal.c * (volume - f.dp * SKIN_TOT));
    f.burnt[j] += m / (water.density * volume);
    this._steam[j] += m;
    if (f.py[i] >= f.py[j]) return;
    // Convert a small fraction of pΔV into kinetic energy of the cap.
    var work = 0.08 * m * 461.5 * th.Tb;
    var speed = Math.max(0, -f.vy[i]);
    var kick = Math.min(6, Math.sqrt(speed * speed + 2 * work / (oil.density * volume))) - speed;
    if (kick <= 0) return;
    f.vy[i] -= kick;
    f.vx[i] += kick * (f.px[i] - f.px[j]) / (2 * f.dp);
  };

  Fire.prototype.contacts = function (dt) {
    var f = this.f, dp = f.dp, gs = f.gstart, nx = f.gnx, h = this.heater;
    var reach = 1.45 * dp, mats = f.materials, sk = f.skin;
    for (var i = 0; i < f.n; i++) {
      var oil = mats[f.mat[i]];
      if (!oil.thermal || !oil.thermal.fuel) continue;
      var x = f.px[i], y = f.py[i];
      if (h && x >= h.left && x <= h.right && y > h.bottom - dp && y < h.bottom) {
        // Thermostatic plate, transfer limited by contact conductance.
        var q = h.conductance * Math.max(0, h.T - f.temp[i]);
        f.temp[i] += dt * q / (oil.density * oil.thermal.c * (dp * Math.sqrt(3) / 2 - SKIN_TOT));
      }
      if (f.temp[i] < T0 + 0.1 && sk[i * SKIN_N] < T0 + 0.1) continue;
      var cx = (x / f.cell + 1) | 0, cy = (y / f.cell + 2) | 0;
      for (var gy = Math.max(0, cy-1); gy <= Math.min(cy+1, f.gny-1); gy++) {
        var row = gy * nx, end = Math.min(f.n, gs[row + Math.min(nx, cx+2)]);
        for (var j = gs[row + Math.max(0, cx-1)]; j < end; j++) {
          if (j === i) continue;
          var dx = f.px[j]-x, dy = f.py[j]-y, r2 = dx*dx + dy*dy;
          if (r2 >= reach*reach) continue;
          var other = mats[f.mat[j]];
          if (other === oil) {
            if (this._open[i] && this._open[j] && sk[i*SKIN_N] > sk[j*SKIN_N])
              marangoni(f, i, j, dx, dy, dt);
            if (h && i < j) {
              // Bulk convection inside the heated vat, independent of the skin.
              var dT = (f.temp[i] - f.temp[j]) * Math.min(0.08, dt * 2);
              f.temp[i] -= dT; f.temp[j] += dT;
            }
          } else if (other.key === 'water' || other.key === 'beer') {
            this.boil(i, j, 0.5 * dp, dt);
          }
        }
      }
    }
  };

  /*
   * One physics step. Call it while the solver is idle (the worker threads edit the same
   * arrays), after a step, so that the surface normals belong to these particles.
   */
  Fire.prototype.step = function (dt) {
    var f = this.f, n = f.n;
    if (!n) this.exposed = 0;
    if (!(dt > 0) || n === 0) return;
    var px = f.px, py = f.py, nrmX = f.nrmX, nrmY = f.nrmY, mat = f.mat;
    var temp = f.temp, skin = f.skin, burnt = f.burnt;
    var mats = f.materials, solid = f.solid, dp = f.dp;
    var gas = this.gas, g = this._g;
    // the body of a particle per metre of exposed surface: its area over its width
    var thick = dp * Math.sqrt(3) / 2;
    var dBody = thick - SKIN_TOT;
    var a = this._a, b = this._b, c = this._c, d = this._d;
    var kills = 0, exposed = 0, fuelRate = 0, sur = SURF_N * SURF_N;

    var oil = false;
    this._steam.fill(0, 0, n);
    for (var i = 0; i < n; i++) {
      var nl = nrmX[i]*nrmX[i] + nrmY[i]*nrmY[i];
      var scale = nl > sur ? dp / Math.sqrt(nl) : 0;
      this._open[i] = nl > sur && (!solid ||
        solid.sample(px[i]-nrmX[i]*scale, py[i]-nrmY[i]*scale) > 0);
      if (mats[mat[i]].thermal && mats[mat[i]].thermal.fuel) oil = true;
    }
    if (oil) this.contacts(dt);

    for (i = 0; i < n; i++) {
      var th = mats[mat[i]] && mats[mat[i]].thermal;
      if (!th) continue;
      var o = i * SKIN_N;
      var nx = nrmX[i], ny = nrmY[i], nl2 = nx * nx + ny * ny;
      if (this._steam[i] > 0) {
        // Vent up the liquid column, avoiding injection inside the oil.
        var vent = py[i] - dp;
        while (vent > dp && f.hasParticleNear(px[i], vent, 0.8*dp)) {
          if (solid && solid.sample(px[i], vent) < 0) break;
          vent -= dp;
        }
        this._push(px[i], vent, 0, this._steam[i], this._steam[i] * CP_VAP * 1e-3, th.Tb);
        if (burnt[i] >= 1) { this._kill[kills++] = i; continue; }
      }
      var rhoC = (mats[mat[i]].density) * th.c;     // J/m³·K

      if (!this._open[i]) {
        // Under the surface: the profile goes back into the body, with the heat it held.
        var dev = 0, e = 0;
        for (var k = 0; k < SKIN_N; k++) { dev += Math.abs(skin[o + k] - temp[i]); e += SKIN_D[k] * skin[o + k]; }
        if (dev > 1e-3) {
          var Tm = (e + dBody * temp[i]) / thick;
          temp[i] = Tm;
          for (k = 0; k < SKIN_N; k++) skin[o + k] = Tm;
        }
        continue;
      }
      var inv = 1 / Math.sqrt(nl2);
      var ox = -nx * inv, oy = -ny * inv;
      var sx = px[i] + ox * dp, sy = py[i] + oy * dp;
      this.surface[3*exposed] = px[i];
      this.surface[3*exposed+1] = py[i];
      this.surface[3*exposed+2] = skin[o];
      exposed++;

      var G = gas ? gas.sample(sx, sy, g) : STILL;
      // Nothing to do in still, cool air over a surface at room temperature.
      if (G.qIso < 50 && G.T < T0 + 3 && G.Yf < 1e-3 && skin[o] < T0 + 0.5 &&
          skin[o] > T0 - 5 && temp[i] < T0 + 0.5) continue;

      /*
       * What arrives at the surface. Radiation: the flux through a surface facing (ox, oy),
       * above what the room sends anyway, from the two angular moments gas.js marches —
       * exact for an isotropic field and for a half-space source. Convection:
       * h·(Tg − Ts), linearised into the solve. Reradiation εσ(Ts⁴ − T0⁴), also
       * linearised, around the last surface temperature.
       */
      var qRad = G.qIso + G.qDirX * ox + G.qDirY * oy;
      if (qRad < 0) qRad = 0;
      qRad *= th.emis;
      var h = H_NAT + H_FORCED * G.speed;
      var Tp = skin[o];
      var eps4 = th.emis * SIGMA * 4 * Tp * Tp * Tp;
      var q0 = qRad + h * G.T + th.emis * SIGMA * (3 * Tp * Tp * Tp * Tp + T0 * T0 * T0 * T0);
      var a0 = h + eps4;

      // Evaporation below the boiling point, explicit: it is small until the surface is
      // nearly there, and from there on the cap below takes over.
      var yInf = th.fuel ? G.Yf : Y_HUMID;
      var mDiff = evapFlux(th, Tp, h, G.T, yInf);
      q0 -= mDiff * th.Lv;

      // the implicit solve, top to bottom, the body below as a fixed temperature
      var Gb = th.k / (0.5 * SKIN_D[SKIN_N - 1] + 0.5 * dBody);
      for (k = 0; k < SKIN_N; k++) {
        var Ck = rhoC * SKIN_D[k] / dt;
        var gu = k > 0 ? th.k / (0.5 * (SKIN_D[k - 1] + SKIN_D[k])) : 0;
        var gd = k < SKIN_N - 1 ? th.k / (0.5 * (SKIN_D[k] + SKIN_D[k + 1])) : Gb;
        a[k] = -gu; c[k] = k < SKIN_N - 1 ? -gd : 0;
        b[k] = Ck + gu + gd;
        d[k] = Ck * skin[o + k];
        if (k === 0) { b[k] += a0; d[k] += q0; }
        if (k === SKIN_N - 1) d[k] += Gb * temp[i];
      }
      for (k = 1; k < SKIN_N; k++) {                 // Thomas
        var w = a[k] / b[k - 1];
        b[k] -= w * c[k - 1]; d[k] -= w * d[k - 1];
      }
      skin[o + SKIN_N - 1] = d[SKIN_N - 1] / b[SKIN_N - 1];
      for (k = SKIN_N - 2; k >= 0; k--) skin[o + k] = (d[k] - c[k] * skin[o + k + 1]) / b[k];

      // the body takes what the bottom node passes down
      temp[i] += Gb * (skin[o + SKIN_N - 1] - temp[i]) * dt / (rhoC * dBody);

      // Above the boiling point the surplus does not heat: it boils off.
      var boiled = 0;
      for (k = 0; k < SKIN_N; k++) {
        if (skin[o + k] > th.Tb) {
          boiled += rhoC * SKIN_D[k] * (skin[o + k] - th.Tb) / th.Lv;
          skin[o + k] = th.Tb;
        }
      }
      var mArea = mDiff * dt + boiled;               // kg per m² of surface, this step
      this.surface[3*exposed-1] = skin[o];
      if (mArea !== 0) {                              // (what condenses fills the burnt back)
        burnt[i] = Math.max(0, burnt[i] + mArea / (mats[mat[i]].density * thick));
        if (burnt[i] >= 1) this._kill[kills++] = i;
      }
      // a lukewarm surface breathes off a trace; it is not worth a source to the gas
      if (!(Math.abs(mArea) >= (th.fuel ? MIN_FLUX : MIN_STEAM) * dt)) mArea = 0;
      if (!th.fuel && th.Tb > 400) mArea = 0;          // mercury vapour: not followed

      /*
       * What the air gets back: the heat convection took from it (or gave it — a hot pool
       * makes its own plume, which is what carries its vapour off), and the vapour itself,
       * which leaves at the temperature of the surface. The gas is handed the exchange
       * rather than the heat — E = (h·area·dt + m·c_p), J/K, toward Ts — and settles it
       * against the cell it lands in, so that it can never heat that cell past the
       * surface: the gas temperature here is a frame old and 5 cm out. The surface is
       * ~one particle wide; per metre of depth that is dp of it.
       */
      var Ts = skin[o], qAir = h * (Ts - G.T);
      if (mArea === 0 && Math.abs(qAir) < MIN_HEAT) continue;
      var mass = mArea * dp;
      var E = (h * dp * dt + mass * CP_VAP) * 1e-3;                     // kJ/K per m
      if (th.fuel) { this._push(sx, sy, mass, 0, E, Ts); fuelRate += mass / dt; }
      else this._push(sx, sy, 0, mass, E, Ts);
    }

    // what has boiled or burnt away leaves; from the end, so the indices stay valid
    if (kills) {
      for (var q = kills - 1; q >= 0; q--) f.remove(this._kill[q]);
      this.removed += kills;
    }
    this.exposed = exposed;
    this.vapour += (fuelRate - this.vapour) * Math.min(1, dt * 2);
  };

  return {
    Fire: Fire, SKIN_D: SKIN_D, SURF_N: SURF_N, H_NAT: H_NAT, H_FORCED: H_FORCED, SRC: SRC,
    evapFlux: evapFlux, STILL: STILL
  };
}));
