/* Cheap physics checks in node: node test/test.js */
var SDF = require('../js/sdf.js');
var WS = require('../js/solver.js');

var fails = 0, checks = 0;
function ok(name, cond, info) {
  checks++;
  if (!cond) { fails++; console.log('  FAIL  ' + name + (info ? '   ' + info : '')); }
  else console.log('  ok    ' + name + (info ? '   ' + info : ''));
}
function near(a, b, tol) { return Math.abs(a - b) <= tol; }

/* ---------- 1. normalisation of the two-dimensional kernels --------- */
console.log('\n[kernels, 2D normalisation]');
(function () {
  var h = 0.0825;
  var k6 = 4 / (Math.PI * Math.pow(h, 8));
  var kS = 10 / (Math.PI * Math.pow(h, 5));
  var N = 2000, sum6 = 0, sumS = 0, dr = h / N;
  for (var i = 0; i < N; i++) {
    var r = (i + 0.5) * dr, t = h * h - r * r, u = h - r;
    sum6 += k6 * t * t * t * 2 * Math.PI * r * dr;
    sumS += kS * u * u * u * 2 * Math.PI * r * dr;
  }
  ok('integral of Poly6 = 1', near(sum6, 1, 2e-3), 'got ' + sum6.toFixed(5));
  ok('integral of Spiky = 1', near(sumS, 1, 2e-3), 'got ' + sumS.toFixed(5));

  // grad Spiky = -30/(pi h^5) (h-r)^2 — checked against the numerical derivative of W
  var r0 = h * 0.37, e = 1e-7;
  var W = function (r) { var u = h - r; return kS * u * u * u; };
  var num = (W(r0 + e) - W(r0 - e)) / (2 * e);
  var ana = -30 / (Math.PI * Math.pow(h, 5)) * (h - r0) * (h - r0);
  ok('grad Spiky matches dW/dr', near(num / ana, 1, 1e-3),
     'numeric ' + num.toFixed(1) + ' / analytic ' + ana.toFixed(1));
})();

/* ---------- 2. the boundary table ----------------------------------- */
console.log('\n[boundary term: a half-plane cut off by the kernel]');
(function () {
  var h = 0.0825;
  var f = new WS.Fluid({ width: 1, height: 1, spacing: h / 2.2, maxParticles: 10 });
  ok('missing(0) = 0.5 (half the kernel behind the wall)', near(f.boundaryMissing(0), 0.5, 5e-3),
     f.boundaryMissing(0).toFixed(4));
  ok('missing(h) = 0', near(f.boundaryMissing(f.h), 0, 1e-3), f.boundaryMissing(f.h).toFixed(4));
  ok('missing(-h) = 1', near(f.boundaryMissing(-f.h), 1, 1e-3), f.boundaryMissing(-f.h).toFixed(4));
  var mono = true;
  for (var d = -f.h; d < f.h; d += f.h / 50)
    if (f.boundaryMissing(d + f.h / 50) > f.boundaryMissing(d) + 1e-6) mono = false;
  ok('missing decreases monotonically', mono);
})();

/* ---------- 3. the equilibrium density ------------------------------ */
console.log('\n[the equilibrium density is measured, not prescribed]');
(function () {
  var dp = 0.0375;
  var f = new WS.Fluid({ width: 8, height: 4.5, spacing: dp, maxParticles: 10 });
  // theoretically rho0 ~ m / area_per_particle for hexagonal packing
  var theo = 1 / (dp * dp * Math.sqrt(3) / 2);
  ok('rho0 is close to 1/(area of a packing cell)', near(f.rho0 / theo, 1, 0.05),
     'rho0=' + f.rho0.toFixed(1) + ' theory=' + theo.toFixed(1));
  ok('rho0 is positive and finite', isFinite(f.rho0) && f.rho0 > 0);
  ok('gradSumSq0 > 0', f.gradSumSq0 > 0, f.gradSumSq0.toExponential(3));
})();

/* ---------- 4. SDF --------------------------------------------------- */
console.log('\n[the SDF of the walls]');
(function () {
  var s = new SDF.Solid(200, 120, 0.025);
  s.paintRect(1.0, 1.0, 3.0, 2.0, 1);
  s.rebuild();
  ok('inside the block the distance is negative', s.sample(2.0, 1.5) < 0, s.sample(2.0, 1.5).toFixed(4));
  ok('outside it is positive', s.sample(2.0, 0.5) > 0, s.sample(2.0, 0.5).toFixed(4));
  var d = s.sample(2.0, 0.7);   // 0.3 m above the top face
  ok('the distance from above is ~0.3 m', near(d, 0.3, 0.03), d.toFixed(4));
  var out = [0, 0];
  s.probe(2.0, 0.7, out);
  ok('the normal above the block points up', out[1] < -0.9, '(' + out[0].toFixed(2) + ',' + out[1].toFixed(2) + ')');
  ok('the normal is a unit vector', near(Math.hypot(out[0], out[1]), 1, 1e-3));
})();

/* ---------- 5. dam break: stability and incompressibility ----------- */
console.log('\n[dam break: 600 steps]');
var damResult = (function () {
  var W = 8, H = 4.5, cell = 0.025;
  var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  solid.addBorder(3);
  solid.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: 0.0375, maxParticles: 20000, solid: solid });
  f.fillRect(0.2, 1.2, 2.6, 4.3, 0.02);
  var n0 = f.n;
  var maxComp = 0, escaped = 0;
  for (var s = 0; s < 600; s++) {
    f.step(1 / 60);
    if (s > 30) maxComp = Math.max(maxComp, f.meanCompression());
  }
  for (var i = 0; i < f.n; i++) {
    if (f.px[i] < -0.01 || f.px[i] > W + 0.01 || f.py[i] > H + 0.01) escaped++;
    if (solid.sample(f.px[i], f.py[i]) < -0.01) escaped++;
  }
  ok('no particle appeared or vanished', f.n === n0, n0 + ' pcs');
  ok('no NaN/Inf', !f.hasNaN());
  ok('nobody leaked through the walls', escaped === 0, escaped + ' offenders');
  // a one-sided metric (positive deviations only), so the disorder of the
  // packing gives a couple of per cent all by itself
  ok('mean compression < 3%', maxComp < 0.03, (maxComp * 100).toFixed(3) + '%');
  var v = f.maxVelocity();
  // the water falls from 3 m, free fall gives ~7.7 m/s; anything above that is
  // numerical run-away. The threshold has room for the bursts at the bottom.
  ok('the velocities do not run away', v < 16, 'max |v| = ' + v.toFixed(2) + ' m/s');
  return f;
})();

/* ---------- 6. hydrostatics: rest stays at rest --------------------- */
console.log('\n[hydrostatics: a column of water at rest]');
(function () {
  var W = 2, H = 3, cell = 0.02, dp = 0.03;
  var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  solid.addBorder(3);
  solid.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 12000, solid: solid });
  // we fill RIGHT UP to the walls, with the equilibrium near-wall offset:
  // otherwise the water first falls, hits the bottom, and we measure something else
  var sp = dp * Math.sqrt(3) / 2, row = 0;
  for (var y = H - 3 * cell - f.wallOffset; y > 1.1; y -= sp, row++) {
    var off = (row % 2) ? dp * 0.5 : 0;
    for (var x = 3 * cell + f.wallOffset + off; x < W - 3 * cell - f.wallOffset; x += dp)
      f.add(x, y, 0, 0);
  }
  var y0 = 1e9;
  for (var i = 0; i < f.n; i++) if (f.py[i] < y0) y0 = f.py[i];

  for (var s = 0; s < 400; s++) f.step(1 / 60);

  // The instantaneous velocity in PBF is (q - p)/dt, that is, the corrections of
  // the solver enter into it as well. Standing water is honestly checked by the
  // displacement of the centre of mass, and the jitter by a fraction of dp per frame
  // (it is smaller than a particle and invisible after screen smoothing in the render).
  var cx0 = 0, cy0 = 0;
  for (i = 0; i < f.n; i++) { cx0 += f.px[i]; cy0 += f.py[i]; }
  cx0 /= f.n; cy0 /= f.n;
  for (s = 0; s < 60; s++) f.step(1 / 60);
  var cx1 = 0, cy1 = 0, vsum = 0;
  for (i = 0; i < f.n; i++) {
    cx1 += f.px[i]; cy1 += f.py[i];
    vsum += Math.sqrt(f.vx[i] * f.vx[i] + f.vy[i] * f.vy[i]);
  }
  cx1 /= f.n; cy1 /= f.n;
  var drift = Math.sqrt((cx1 - cx0) * (cx1 - cx0) + (cy1 - cy0) * (cy1 - cy0));
  ok('water at rest does not flow', drift < 0.005, 'centre of mass over 1 s: ' + (drift * 1000).toFixed(2) + ' mm');
  var jitter = vsum / f.n / 60 / dp;
  ok('the jitter is smaller than a particle', jitter < 0.35,
     (jitter * 100).toFixed(1) + '% of dp per frame');

  var flying = 0;
  for (i = 0; i < f.n; i++) if (f.py[i] < y0 - 0.05) flying++;
  ok('the solver does not throw particles upwards', flying === 0, flying + ' pcs');

  // incompressibility: the density in the body must not grow with depth
  var bins = 4, sum = new Float64Array(bins), cnt = new Int32Array(bins);
  var yMax = -9;
  for (i = 0; i < f.n; i++) if (f.py[i] > yMax) yMax = f.py[i];
  for (i = 0; i < f.n; i++) {
    if (f.bdist[i] < f.h) continue;                  // not at a wall
    var b = Math.min(bins - 1, Math.max(0, Math.floor((f.py[i] - y0) / (yMax - y0 + 1e-9) * bins)));
    sum[b] += f.rho[i] / f.rho0 - 1; cnt[b]++;
  }
  // we skip the top layer: at a free surface the density is understated
  // by definition (there are no neighbours above), and that is not compressibility
  var top = cnt[1] ? sum[1] / cnt[1] : 0, bot = cnt[bins - 1] ? sum[bins - 1] / cnt[bins - 1] : 0;
  ok('the density in the body does not grow with depth', Math.abs(bot - top) < 0.03,
     'below the surface ' + (top * 100).toFixed(2) + '%, at the bottom ' + (bot * 100).toFixed(2) + '%');

  // the surface is horizontal; we take the 4th particle from the top of a column,
  // so that a single droplet does not spoil the measurement
  var cols = 16, colY = [];
  for (var c = 0; c < cols; c++) colY.push([]);
  for (i = 0; i < f.n; i++) {
    c = Math.min(cols - 1, Math.max(0, Math.floor(f.px[i] / W * cols)));
    colY[c].push(f.py[i]);
  }
  var tops = [];
  for (c = 0; c < cols; c++) {
    if (colY[c].length < 8) continue;
    colY[c].sort(function (a, b) { return a - b; });
    tops.push(colY[c][3]);
  }
  var mn = Math.min.apply(null, tops), mx = Math.max.apply(null, tops);
  ok('the free surface is horizontal', mx - mn < 0.1,
     'difference ' + ((mx - mn) * 100).toFixed(1) + ' cm');
})();

/* ---------- 7. communicating vessels -------------------------------- */
console.log('\n[communicating vessels: the level evens out]');
(function () {
  var W = 3, H = 2.5, cell = 0.02;
  var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  solid.addBorder(3);
  solid.paintRect(1.45, 0.0, 1.55, 1.9, 1);   // a partition with a gap at the bottom
  solid.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: 0.03, maxParticles: 9000, solid: solid });
  f.vorticity = 0.05;
  f.fillRect(0.1, 0.6, 1.4, 2.4, 0);          // water on the left only
  for (var s = 0; s < 900; s++) f.step(1 / 60);
  var lTop = 1e9, rTop = 1e9, lN = 0, rN = 0;
  for (var i = 0; i < f.n; i++) {
    if (f.px[i] < 1.4) { lN++; if (f.py[i] < lTop) lTop = f.py[i]; }
    else if (f.px[i] > 1.6) { rN++; if (f.py[i] < rTop) rTop = f.py[i]; }
  }
  ok('the water flowed over into the second vessel', rN > f.n * 0.25, 'left ' + lN + ', right ' + rN);
  ok('the levels evened out to within one and a half rows',
     Math.abs(lTop - rTop) < f.dp * 1.5,
     'difference ' + (Math.abs(lTop - rTop) * 100).toFixed(1) + ' cm');
})();

/* ---------- 8. a thin wall: no tunnelling --------------------------- */
console.log('\n[a fast droplet against a thin wall]');
(function () {
  var W = 2, H = 3, cell = 0.02;
  var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  solid.addBorder(3);
  solid.paintRect(0.0, 2.0, 2.0, 2.06, 1);    // a wall 6 cm thick
  solid.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: 0.03, maxParticles: 500, solid: solid });
  for (var i = 0; i < 60; i++)
    f.add(0.5 + (i % 10) * 0.03, 0.2 + Math.floor(i / 10) * 0.03, 0, 22);  // 22 m/s downwards
  for (var s = 0; s < 200; s++) f.step(1 / 60);
  var through = 0;
  for (i = 0; i < f.n; i++) if (f.py[i] > 2.1) through++;
  ok('nobody slipped through the wall', through === 0, through + ' slipped through');
})();

/* ---------- 9. the tap pours into a tank until it overflows --------- */
console.log('\n[the tap: filling the tank to the brim]');
(function () {
  var W = 2, H = 2.5, cell = 0.02, dp = 0.03;
  var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  solid.addBorder(3);
  solid.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 2500, solid: solid });
  var em = new WS.Emitter(f, { x: 1.0, y: 0.15, dirX: 0, dirY: 1, speed: 2.5, width: dp * 6 });
  var maxComp = 0, maxV = 0;
  for (var s = 0; s < 900; s++) {
    em.step(1 / 60);
    f.step(1 / 60);
    if (s > 60) { maxComp = Math.max(maxComp, f.meanCompression()); maxV = Math.max(maxV, f.maxVelocity()); }
  }
  ok('no NaN under a continuous inflow', !f.hasNaN());
  ok('the tap stopped at the limit', f.n === f.max, f.n + ' / ' + f.max);
  var inside = 0, out = 0;
  for (var i = 0; i < f.n; i++) {
    if (solid.sample(f.px[i], f.py[i]) < -0.01) inside++;
    if (f.px[i] < 0 || f.px[i] > W || f.py[i] > H) out++;
  }
  ok('nobody is in a wall or outside the tank', inside === 0 && out === 0, inside + ' in a wall, ' + out + ' outside');
  ok('the density at the birthplace does not jump', maxComp < 0.05, (maxComp * 100).toFixed(2) + '%');
  ok('the jet does not accelerate anybody', maxV < 16, 'max |v| = ' + maxV.toFixed(2) + ' m/s');

  // the water has to reach the bottom and fill up, not hang in the air
  var deep = 0;
  for (i = 0; i < f.n; i++) if (f.py[i] > H - 0.5) deep++;
  ok('the water filled up from below', deep > f.n * 0.2, deep + ' of ' + f.n + ' in the bottom 50 cm');
})();

/* ---------- 10. a wall is drawn straight over the water ------------- */
console.log('\n[a wall drawn over poured water]');
(function () {
  var W = 2, H = 2.5, cell = 0.02, dp = 0.03;
  var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  solid.addBorder(3);
  solid.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 6000, solid: solid });
  f.fillRect(0.1, 1.2, 1.9, 2.4, 0.01);
  for (var s = 0; s < 120; s++) f.step(1 / 60);
  var before = f.n;

  // a brush stroke across the pool
  solid.paintSegment(0.2, 1.8, 1.8, 1.8, 0.06, 1);
  solid.rebuild();
  var killed = f.removeInside();
  ok('particles trapped in the wall are removed', killed > 0, killed + ' pcs of ' + before);

  var maxV = 0;
  for (s = 0; s < 200; s++) { f.step(1 / 60); maxV = Math.max(maxV, f.maxVelocity()); }
  ok('no NaN after drawing over the water', !f.hasNaN());
  ok('the wall does not shoot water out', maxV < 12, 'max |v| = ' + maxV.toFixed(2) + ' m/s');
  var inside = 0;
  for (var i = 0; i < f.n; i++) if (solid.sample(f.px[i], f.py[i]) < -0.01) inside++;
  ok('nobody was left inside the wall', inside === 0, inside + ' pcs');
})();

/* ---------- 10b. pouring twice between two steps -------------------- */
console.log('\n[the pour tool is idempotent within a frame]');
(function () {
  /*
   * The pour tool asks hasParticleNear before filling a lattice node, and it can run
   * more than once between two physics steps — the loop pours on every frame, and a
   * frame does not always carry a step. The neighbour grid is only rebuilt by a step,
   * so the second pour used to be blind to what the first had just added and stacked a
   * second particle on the very same node. Coincident particles are an infinite
   * density and the next projection threw them apart: pouring exploded upwards instead
   * of falling. Two pours between steps must therefore add exactly what one adds.
   */
  var W = 8, H = 4.5, cell = 0.025, dp = 0.045;
  function pourRun(poursPerStep) {
    var s = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
    s.addBorder(3);
    s.rebuild();
    var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 20000, solid: s });
    f.fillRect(0.3, 3.2, 7.7, 4.4, 0);
    for (var t = 0; t < 60; t++) f.step(1 / 60);
    var dy = dp * Math.sqrt(3) / 2, peak = 0;
    for (var frame = 0; frame < 40; frame++) {
      for (var k = 0; k < poursPerStep; k++) {
        var cx = 4.0, cy = 1.2, r = 0.28;
        for (var row = Math.floor((cy - r) / dy) - 1; row <= Math.ceil((cy + r) / dy) + 1; row++) {
          var y = (row + 0.5) * dy, yy = y - cy;
          if (Math.abs(yy) > r) continue;
          var half = Math.sqrt(Math.max(0, r * r - yy * yy));
          var off = (row & 1) ? dp * 0.5 : 0;
          for (var col = Math.ceil((cx - half - off) / dp - 0.5);
                   col <= Math.floor((cx + half - off) / dp - 0.5); col++) {
            var x = (col + 0.5) * dp + off;
            if (s.sample(x, y) < f.wallOffset) continue;
            if (f.hasParticleNear(x, y, dp * 0.95)) continue;
            f.add(x, y, 0, 0.3, 0);
          }
        }
      }
      f.step(1 / 60);
      var v = f.maxVelocity();
      if (v > peak) peak = v;
    }
    var coincident = 0;
    for (var i = 0; i < f.n; i++)
      for (var j = i + 1; j < f.n; j++) {
        var ax = f.px[i] - f.px[j], ay = f.py[i] - f.py[j];
        if (ax * ax + ay * ay < 1e-12) coincident++;
      }
    return { n: f.n, peak: peak, coincident: coincident, nan: f.hasNaN() };
  }

  var once = pourRun(1), twice = pourRun(2), fourTimes = pourRun(4);
  ok('a single pour stacks nothing on itself', once.coincident === 0 && !once.nan,
     once.n + ' particles, max |v| ' + once.peak.toFixed(2) + ' m/s');
  ok('pouring twice between steps adds no coincident particles',
     twice.coincident === 0, twice.coincident + ' coincident pairs');
  ok('pouring four times between steps adds no more water than once',
     fourTimes.n === once.n && fourTimes.coincident === 0,
     fourTimes.n + ' against ' + once.n + ' particles');
  ok('and it does not launch the water', fourTimes.peak < once.peak * 1.2 && !fourTimes.nan,
     'max |v| ' + fourTimes.peak.toFixed(2) + ' vs ' + once.peak.toFixed(2) + ' m/s');
})();

/* ---------- 11. checking against experiment: dam break ------------- */
console.log('\n[reference Koshizuka & Oka 1996: the dam break front]');
(function () {
  // A column of water of width L and height 2L collapses under its own weight.
  // Dimensionless: T = t*sqrt(2g/L), Z = position of the front / L.
  // The published experiment: T=1 -> 1.5, T=2 -> 2.5, T=3 -> 3.6.
  var expect = { 1: 1.5, 1.5: 2.0, 2: 2.5, 2.5: 3.1, 3: 3.6 };
  function frontAt(dp) {
    var L = 1.0, W = 6, H = 3, cell = 0.02;
    var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
    solid.addBorder(3); solid.rebuild();
    var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 40000, solid: solid });
    var floor = H - 3 * cell, x0 = 3 * cell;
    f.fillRect(x0, floor - 2 * L, x0 + L, floor, 0.005);
    var targets = [1, 1.5, 2, 2.5, 3], out = {}, ti = 0, t = 0;
    while (ti < targets.length && t < 600) {
      f.step(1 / 60); t++;
      var T = (t / 60) * Math.sqrt(2 * 9.81 / L);
      if (T >= targets[ti]) {
        var xs = [];
        for (var i = 0; i < f.n; i++) if (f.py[i] > floor - 0.25) xs.push(f.px[i]);
        xs.sort(function (a, b) { return a - b; });
        out[targets[ti]] = (xs[Math.floor(xs.length * 0.99)] - x0) / L;  // 99th percentile: no single splashes
        ti++;
      }
    }
    var err = 0, c = 0, txt = [];
    for (var k in out) { err += Math.abs(out[k] - expect[k]) / expect[k]; c++; txt.push('T=' + k + ':' + out[k].toFixed(2)); }
    return { err: err / c, txt: txt.join(' '), n: f.n };
  }
  var coarse = frontAt(0.045), fine = frontAt(0.03);
  ok('the front matches the experiment (coarse grid)', coarse.err < 0.12,
     coarse.txt + '  error ' + (coarse.err * 100).toFixed(1) + '%');
  ok('the front matches the experiment (fine grid)', fine.err < 0.10,
     fine.txt + '  error ' + (fine.err * 100).toFixed(1) + '%');
  // convergence: refining the grid should bring us closer to the experiment, not further
  ok('the solution converges under refinement', fine.err < coarse.err + 0.005,
     (coarse.err * 100).toFixed(1) + '% -> ' + (fine.err * 100).toFixed(1) + '%');
})();

/* ---------- 12. the jet holds together instead of thinning out ------ */
console.log('\n[connectedness of a falling jet]');
(function () {
  var W = 3, H = 4.5, cell = 0.025, dp = 0.045;
  var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  solid.addBorder(3); solid.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 30000, solid: solid });
  var em = new WS.Emitter(f, { x: 1.5, y: 0.15, dirX: 0, dirY: 1, speed: 2.0, width: dp * 9 });
  for (var t = 0; t < 260; t++) { em.step(1 / 60); f.step(1 / 60); }

  function slice(y) {
    var xs = [], rho = 0, c = 0;
    for (var i = 0; i < f.n; i++) {
      if (Math.abs(f.py[i] - y) > dp * 1.2) continue;
      xs.push(f.px[i]); rho += f.rho[i] / f.rho0; c++;
    }
    if (c < 4) return null;
    xs.sort(function (a, b) { return a - b; });
    return { w: xs[Math.floor(xs.length * 0.9)] - xs[Math.floor(xs.length * 0.1)], rho: rho / c, n: c };
  }
  var top = slice(0.6), bot = slice(2.2);
  ok('the jet reaches the bottom', top && bot, top && bot ? 'slices obtained' : 'the jet fell apart');
  if (top && bot) {
    // a free jet accelerates and is bound to narrow while staying dense
    ok('the jet stays dense', bot.rho > 0.7,
       'rho/rho0 at the top ' + top.rho.toFixed(2) + ', at the bottom ' + bot.rho.toFixed(2));
    ok('the jet narrows as it accelerates', bot.w <= top.w * 1.15,
       'width ' + (top.w * 100).toFixed(0) + ' cm -> ' + (bot.w * 100).toFixed(0) + ' cm');
  }
})();

/* ---------- 13. the jet does not vanish as it accelerates ----------- */
console.log('\n[visibility of the jet under acceleration]');
(function () {
  var R = require('../js/render.js');
  var sp = R.splat;

  var dpPx, radius, cal, iso;
  function useQuality(dp) {
    dpPx = dp; radius = dp * 2.2 * 1.6;      // blob radius = 1.6 * h
    cal = sp.calibrate(dpPx, radius);
    iso = cal.iso;
  }
  useQuality(7.5);

  /*
   * A jet of nCols particles per row. Rows are emitted every dp*sqrt(3)/2 of path,
   * so at speed v the distance between rows grows as v/v0.
   * We compute the field in the centre of the jet exactly as the GPU sums it.
   */
  function fieldInJet(v0, v, nCols, stretch) {
    var rowGap = dpPx * Math.sqrt(3) / 2 * (v / v0);
    var a = sp.stretchOf(v, stretch);
    var rows = Math.ceil(radius * a / rowGap) + 1;
    var s = 0;
    for (var j = -rows; j <= rows; j++) {
      var off = (Math.abs(j) % 2) ? 0.5 : 0;
      for (var i = -(nCols >> 1); i <= (nCols >> 1); i++) {
        s += sp.weight(j * rowGap, (i + off) * dpPx, radius, a);
      }
    }
    return s;
  }
  function cover(D) {
    var t = (D - iso * sp.COVER_LO) / (iso * (sp.COVER_HI - sp.COVER_LO));
    t = Math.max(0, Math.min(1, t));
    return t * t * (3 - 2 * t);
  }

  ok('the isolevel is positive', iso > 0, 'iso = ' + iso.toFixed(2) +
     ' at full packing ' + cal.fullField.toFixed(2));

  // a jet 7 particles wide, emitted at 2.4 m/s, accelerating to 10 m/s (a 4.5 m fall)
  var v0 = 2.4, worst = 1, line = [];
  [2.4, 4, 6, 8, 10].forEach(function (v) {
    var c = cover(fieldInJet(v0, v, 7, 0.22));
    line.push(v + ' m/s: ' + (c * 100).toFixed(0) + '%');
    if (c < worst) worst = c;
  });
  ok('the jet is visible throughout the acceleration', worst > 0.55, line.join(', '));

  // without stretching the blobs the jet is bound to vanish — otherwise the test catches nothing
  var noStretch = cover(fieldInJet(v0, 10, 7, 0));
  ok('without stretched blobs the jet really does vanish', noStretch < 0.15,
     'coverage ' + (noStretch * 100).toFixed(0) + '%');

  // a thin jet of 3 particles per row must stay noticeable too
  var thin = cover(fieldInJet(v0, 8, 3, 0.22));
  ok('a thin jet (3 particles per row) is visible', thin > 0.3,
     'coverage ' + (thin * 100).toFixed(0) + '%');

  // and calm water must not swell up from the stretching
  var still = fieldInJet(0.5, 0.5, 15, 0.22) / cal.fullField;
  ok('calm water does not swell', still > 0.97 && still < 1.03,
     (still * 100).toFixed(0) + '% of the packing density');
  var slosh = fieldInJet(1.5, 1.5, 15, 0.22) / cal.fullField;
  ok('a light swell does not swell it either', slosh < 1.05,
     (slosh * 100).toFixed(0) + '% of the packing density');

  // the same at all three quality levels: the particle spacing differs,
  // and the isolevel is recomputed — the jet is bound to stay visible
  [['low', 9.5], ['medium', 7.5], ['high', 6.0]].forEach(function (q) {
    useQuality(q[1]);
    var w = 1, st = 1;
    [2.4, 5, 8, 10].forEach(function (v) {
      w = Math.min(w, cover(fieldInJet(2.4, v, 7, 0.22)));
    });
    st = fieldInJet(0.5, 0.5, 15, 0.22) / cal.fullField;
    ok('quality "' + q[0] + '": the jet is visible, the rest is not swollen',
       w > 0.55 && st > 0.97 && st < 1.03,
       'worst jet coverage ' + (w * 100).toFixed(0) + '%, at rest ' + (st * 100).toFixed(0) + '%');
  });
})();

/* ---------- 14. the arrays are not swapped -------------------------- */
console.log('\n[references to the arrays stay put]');
(function () {
  // Sorting the particles by cells can either copy the result into place or simply
  // swap the references to the buffers. The second is free, but our data is shared
  // with the worker threads while the references belong to each of them: let one
  // thread swap them at home, and it starts writing into a buffer the others do not
  // read from. It breaks every other time, by the parity of the swaps.
  var W = 4, H = 3, cell = 0.025;
  var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  solid.addBorder(3); solid.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: 0.04, maxParticles: 8000, solid: solid });
  f.fillRect(0.3, 1.0, 3.7, 2.8, 0.01);

  var names = ['px', 'py', 'qx', 'qy', 'vx', 'vy', 'foam',
               '_sx', '_sy', '_sqx', '_sqy', '_svx', '_svy', '_sf',
               'nbr', 'ncount', 'rho', 'lam', 'gmC', 'scC', 'near', 'gstart'];
  var before = {};
  names.forEach(function (k) { before[k] = f[k]; });

  for (var s = 0; s < 12; s++) f.step(1 / 60);

  var moved = names.filter(function (k) { return f[k] !== before[k]; });
  ok('not a single array was substituted after 12 steps', moved.length === 0,
     moved.length ? 'moved: ' + moved.join(', ') : 'all ' + names.length + ' in place');

  // and just in case: the offsets in the arena are the same too
  var offOk = f.px.byteOffset === before.px.byteOffset &&
              f.vx.byteOffset === before.vx.byteOffset;
  ok('the offsets in shared memory did not change', offOk,
     'px @ ' + f.px.byteOffset + ', vx @ ' + f.vx.byteOffset);
})();

/* ---------- 15. the different liquids -------------------------------- */
console.log('\n[liquids: water, oil, beer, mercury]');
(function () {
  var M = WS.MATERIALS;
  var WATER = 0, OIL = 1, BEER = 2, HG = 3;

  ok('the densities are the real ones', M[WATER].density === 998 && M[OIL].density === 915 &&
     M[BEER].density === 1010 && M[HG].density === 13534,
     M.map(function (m) { return m.name + ' ' + m.density; }).join(', '));

  /* A drop of one liquid inside another: where it will go. */
  function drop(bulk, dropMat, startY, steps) {
    var W = 3, H = 3, cell = 0.02, dp = 0.045;
    var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
    solid.addBorder(3); solid.rebuild();
    var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 20000, solid: solid });
    var dy = dp * Math.sqrt(3) / 2, row = 0;
    for (var y = 1.0; y < 2.9; y += dy, row++) {
      var off = (row % 2) ? dp * 0.5 : 0;
      for (var x = 0.1 + off; x < W - 0.1; x += dp) {
        if (solid.sample(x, y) < dp * 0.55) continue;
        f.add(x, y, 0, 0, Math.hypot(x - 1.5, y - startY) < 0.28 ? dropMat : bulk);
      }
    }
    function meanY(m) {
      var s = 0, c = 0;
      for (var i = 0; i < f.n; i++) if (f.mat[i] === m) { s += f.py[i]; c++; }
      return c ? s / c : 0;
    }
    var rel0 = meanY(dropMat) - meanY(bulk);
    for (var t = 0; t < steps; t++) f.step(1 / 60);
    // y grows downwards, so a decrease in relative height = floating up
    return { rise: rel0 - (meanY(dropMat) - meanY(bulk)), nan: f.hasNaN(), n: f.n };
  }

  var oilUp = drop(WATER, OIL, 2.6, 900);
  ok('oil floats up in water', oilUp.rise > 0.5 && !oilUp.nan,
     'rose by ' + oilUp.rise.toFixed(2) + ' m');

  var hgDown = drop(WATER, HG, 1.3, 900);
  ok('mercury sinks in water', hgDown.rise < -0.5 && !hgDown.nan,
     'sank by ' + (-hgDown.rise).toFixed(2) + ' m');

  var waterInOil = drop(OIL, WATER, 1.3, 900);
  ok('water sinks in oil', waterInOil.rise < -0.5,
     'sank by ' + (-waterInOil.rise).toFixed(2) + ' m');

  // beer and water are of almost the same density (1010 against 998) — and must not
  // separate: in real life they mix as well
  var beer = drop(WATER, BEER, 2.6, 900);
  ok('beer and water do not stratify', Math.abs(beer.rise) < 0.15,
     'shift ' + beer.rise.toFixed(2) + ' m');

  /* The order of the layers: we pour them deliberately wrong and expect a flip. */
  (function () {
    var W = 3, H = 3, cell = 0.02, dp = 0.045;
    var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
    solid.addBorder(3); solid.rebuild();
    var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 20000, solid: solid });
    f.fillRect(0.1, 1.3, 2.9, 1.85, 0.01, HG);     // mercury on top
    f.fillRect(0.1, 1.85, 2.9, 2.4, 0.01, WATER);
    f.fillRect(0.1, 2.4, 2.9, 2.9, 0.01, OIL);     // oil at the bottom
    for (var t = 0; t < 1200; t++) f.step(1 / 60);
    function meanY(m) {
      var s = 0, c = 0;
      for (var i = 0; i < f.n; i++) if (f.mat[i] === m) { s += f.py[i]; c++; }
      return c ? s / c : 0;
    }
    var yo = meanY(OIL), yw = meanY(WATER), yh = meanY(HG);
    ok('the layers settle by density: oil, water, mercury', yo < yw && yw < yh,
       'oil ' + yo.toFixed(2) + ' < water ' + yw.toFixed(2) + ' < mercury ' + yh.toFixed(2) + ' m');
    ok('rearranging the layers threw nobody out', !f.hasNaN() && f.n > 0, f.n + ' particles');
  })();

  /*
   * A single liquid on its own is bound to behave the same at any density: pure
   * mercury must not slosh as though on a planet with four times the gravity.
   * We change ONLY the density, leave everything else as it was, and demand a
   * bit-for-bit match — this is what resting the buoyancy force on the mean
   * density of what has been poured is responsible for.
   */
  (function () {
    var W = 3, H = 3, cell = 0.02, dp = 0.04;
    function run(density) {
      var mats = JSON.parse(JSON.stringify(WS.MATERIALS));
      mats[0].density = density;
      var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
      solid.addBorder(3); solid.rebuild();
      var f = new WS.Fluid({ width: W, height: H, spacing: dp,
                             maxParticles: 20000, solid: solid, materials: mats });
      f.fillRect(0.2, 1.4, 2.8, 2.8, 0);
      for (var t = 0; t < 150; t++) f.step(1 / 60);
      return f;
    }
    var a = run(998), b = run(13534);
    var maxd = 0;
    for (var i = 0; i < a.n; i++)
      maxd = Math.max(maxd, Math.abs(a.py[i] - b.py[i]), Math.abs(a.px[i] - b.px[i]));
    ok('a single liquid behaves the same at any density', maxd === 0,
       'water against mercury in pure form: divergence ' +
       (maxd === 0 ? '0' : maxd.toExponential(1)) + ' m');
  })();
})();

/* ---------- 16. wetting of the walls ---------------------------------- */
console.log('\n[the meniscus: wetting or not]');
(function () {
  /*
   * A flat vessel with vertical walls. We measure how much higher the surface is
   * at the wall than in the middle. A wetting liquid should climb upwards, a
   * non-wetting one (mercury, contact angle 140°) should retreat downwards.
   */
  function meniscus(adh, coh, steps) {
    var W = 2, H = 2.4, cell = 0.02, dp = 0.045;
    var solid = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
    solid.addBorder(3); solid.rebuild();
    var mats = JSON.parse(JSON.stringify(WS.MATERIALS));
    mats[0].adh = adh; mats[0].coh = coh;
    var f = new WS.Fluid({ width: W, height: H, spacing: dp,
                           maxParticles: 20000, solid: solid, materials: mats });
    f.fillRect(0.1, 1.3, 1.9, 2.3, 0.01, 0);
    for (var t = 0; t < steps; t++) f.step(1 / 60);
    var cols = 20, top = [];
    for (var c = 0; c < cols; c++) top.push(1e9);
    for (var i = 0; i < f.n; i++) {
      var ci = Math.min(cols - 1, Math.max(0, Math.floor(f.px[i] / W * cols)));
      if (f.py[i] < top[ci]) top[ci] = f.py[i];
    }
    var edge = (top[0] + top[1] + top[cols - 1] + top[cols - 2]) / 4;
    var mid = 0, k = 0;
    for (c = 6; c < cols - 6; c++) { mid += top[c]; k++; }
    mid /= k;
    return { rise: (mid - edge) * 1000, nan: f.hasNaN() };   // mm, + = higher at the wall
  }

  var wet = meniscus(1.0, 5, 600);
  var dry = meniscus(-0.4, 33, 600);
  var none = meniscus(0, 5, 600);

  ok('a wetting liquid rises at the wall', wet.rise > 5 && !wet.nan,
     'meniscus ' + wet.rise.toFixed(0) + ' mm');
  ok('a non-wetting one retreats from the wall', dry.rise < -25 && !dry.nan,
     'meniscus ' + dry.rise.toFixed(0) + ' mm');
  ok('the sign of the meniscus is set by the wetting', wet.rise > none.rise && none.rise > dry.rise,
     'wets ' + wet.rise.toFixed(0) + ' > neutral ' + none.rise.toFixed(0) +
     ' > does not wet ' + dry.rise.toFixed(0) + ' mm');

  /*
   * The climb is bound to stop. Without a limiter the contact line force exceeded
   * gravity, there was no equilibrium in principle, and the water crawled up the
   * wall for the whole height of the vessel — the meniscus reached 2.5 m.
   */
  var lo = meniscus(1.0, 5, 600), hi = meniscus(1.0, 5, 2400);
  ok('the climb stops instead of creeping forever',
     Math.abs(hi.rise) < 200 && !hi.nan,
     '10 s: ' + lo.rise.toFixed(0) + ' mm, 40 s: ' + hi.rise.toFixed(0) + ' mm');
})();

/* ---------- 17. slow motion is the same water, finer sampled ---------- */
console.log('\n[slow motion: damping does not depend on the step]');
(function () {
  /*
   * Slow motion shortens the step so that every drawn frame is solved rather than
   * guessed. That only tells the truth if the physics is step-independent, and two
   * things used to break it: XSPH viscosity and wall friction are per-step blends with
   * no dt of their own, and the substep and iteration counts were fixed, so a shorter
   * step ran the projection far more often per second of MODEL time. Both drain energy
   * without touching stability, so nothing here looks wrong — the water just quietly
   * goes syrupy the moment you move the slider.
   *
   * A shear with gravity off measures exactly that, and without the chaos of a free
   * surface: the top half starts at +1.5 m/s, the bottom at -1.5, and what matters is
   * how much of the contrast survives a fixed amount of model time.
   */
  function shear(dt, sub, iter, seconds) {
    var W = 3, H = 2, cell = 0.02, dp = 0.05;
    var s = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
    s.addBorder(3);
    s.rebuild();
    var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 4000, solid: s });
    f.substeps = sub; f.iterations = iter; f.gravityY = 0;
    f.fillRect(0.3, 0.3, 2.7, 1.7, 0);
    for (var i = 0; i < f.n; i++) f.vx[i] = f.py[i] < 1.0 ? 1.5 : -1.5;
    for (var t = 0, n = Math.round(seconds / dt); t < n; t++) f.step(dt);
    var up = 0, un = 0, dn = 0, dnn = 0;
    for (i = 0; i < f.n; i++) {
      if (f.py[i] < 1.0) { up += f.vx[i]; un++; } else { dn += f.vx[i]; dnn++; }
    }
    return { keep: (up / un) - (dn / dnn), nan: f.hasNaN() };
  }

  var SEC = 0.4;
  var ref = shear(1 / 60, 3, 3, SEC);        // ordinary playback
  var quarter = shear(1 / 240, 1, 2, SEC);   // 0.25x, the budget honoured
  var floorSp = shear(1 / 300, 1, 2, SEC);   // 0.2x, the slowest step the app uses

  ok('the reference shear is still there to measure', ref.keep > 1 && !ref.nan,
     ref.keep.toFixed(3) + ' of the 3.00 m/s contrast left after ' + SEC + ' s');

  var r4 = quarter.keep / ref.keep, r5 = floorSp.keep / ref.keep;
  ok('0.25x slow motion damps the water the same as 1x',
     r4 > 0.85 && r4 < 1.15 && !quarter.nan,
     'kept ' + (r4 * 100).toFixed(0) + '% of the 1/60 shear');
  ok('the slowest step the slider reaches damps the same too',
     r5 > 0.85 && r5 < 1.15 && !floorSp.nan,
     'kept ' + (r5 * 100).toFixed(0) + '% of the 1/60 shear');

  /*
   * And the shape of the old bug, so this test cannot quietly stop testing anything:
   * the same short step with the counts left at 3 x 3 must still show the damage.
   */
  var naive = shear(1 / 600, 1, 3, SEC).keep / ref.keep;
  ok('fixed pass counts on a short step really do drain the water', naive < 0.6,
     'kept only ' + (naive * 100).toFixed(0) + '% — this is what the budget prevents');
})();

/* ---------- 18. heat in the liquid: ignition and burning ------------- */
console.log('\n[heat in the liquid: ignition and burning]');
(function () {
  var FIRE = require('../js/fire.js');
  var dp = 7.5 / 160;

  /* A settled pool of one liquid, its normals computed by a real step. */
  function pool(mat) {
    var s = new SDF.Solid(320, 180, 0.025); s.addBorder(3); s.rebuild();
    var f = new WS.Fluid({ width: 8, height: 4.5, spacing: dp, maxParticles: 22000, solid: s });
    f.fillRect(0.3, 3.8, 7.7, 4.4, 0.02, mat);   // wall to wall, so it lies still
    for (var t = 0; t < 120; t++) f.step(1 / 60);
    return f;
  }
  /* Radiation of q W/m² falling from the half-space above, in the form gas.js gives. */
  function radiant(q, Tg) {
    return { sample: function (x, y, o) {
      o.qIso = q / 2; o.qDirX = 0; o.qDirY = -q / 2;
      o.T = Tg || 293.15; o.Yo = 0.233; o.speed = 0; o.Yf = 0; return o;
    } };
  }
  // the particles on top of the middle of the pool
  function topOf(f) {
    var best = -1;
    for (var i = 0; i < f.n; i++)
      if (Math.abs(f.px[i] - 4.0) < dp && (best < 0 || f.py[i] < f.py[best])) best = i;
    return best;
  }

  var oil = pool(1), fire = new FIRE.Fire(oil);
  ok('without heat nothing happens', (function () {
    for (var t = 0; t < 60; t++) fire.step(1 / 60);
    return fire.nSrc === 0 && Math.abs(oil.temp[topOf(oil)] - 293.15) < 1e-3;
  })(), 'sources ' + fire.nSrc);

  /*
   * A surface heated by a constant flux q climbs as ΔT = 2q·sqrt(t/(π·kρc)) while the
   * heat has not reached the bottom of the profile. So under 60 kW/m² (57 absorbed)
   * olive oil reaches its flash point, 315 °C, in (π·kρc/4)·(ΔT/q)² = 6.5 s if nothing
   * were lost; reradiation and convection take ~10 % of the flux near the end.
   */
  fire.gas = radiant(60000);
  var i0 = topOf(oil), tFlash = -1, t;
  for (t = 0; t < 30 * 60; t++) {
    fire.step(1 / 60);
    if (oil.skin[i0 * WS.SKIN_N] >= 588) { tFlash = (t + 1) / 60; break; }
  }
  ok('olive oil under a blowtorch reaches its flash point in seconds, as conduction predicts',
     tFlash > 6.0 && tFlash < 9.0, 'at ' + tFlash.toFixed(2) + ' s, 6.5 s without losses');

  /*
   * Burning: a large pool fire gives its own surface 20-40 kW/m² back, and olive oil
   * burns at it at the 30-40 g/m²·s measured for edible and heavy oils. Measured once
   * the surface has reached its steady temperature.
   */
  var oil2 = pool(1), fire2 = new FIRE.Fire(oil2);
  fire2.gas = radiant(35000, 1100);
  var mass0 = 0, Ts = 0, k2 = topOf(oil2);
  for (t = 0; t < 40 * 60; t++) { fire2.step(1 / 60); fire2.takeSources(); }
  var src, kg = 0, width = 0;
  for (t = 0; t < 10 * 60; t++) {
    fire2.step(1 / 60);
    src = fire2.takeSources();
    for (var q = 0; q < src.n; q++) kg += src.data[q * FIRE.SRC + 2];
    width += fire2.exposed * dp / 600;
  }
  // the sources are per metre of depth, one particle width of surface each
  var flux = kg / 10 / width;
  Ts = oil2.skin[k2 * WS.SKIN_N] - 273.15;
  ok('a burning pool evaporates at the measured burning rate of oils',
     flux > 0.020 && flux < 0.050, (flux * 1000).toFixed(1) + ' g/m²·s, surface at ' +
     Ts.toFixed(0) + ' °C (it decomposes at 400)');
  ok('the burning surface stays below the decomposition point', Ts < 400.5 && Ts > 330,
     Ts.toFixed(1) + ' °C');

  /*
   * Water under the same flame never gets past 100 °C, and goes off as steam, not fuel.
   * Its surface stays a few degrees under: evaporating into the air above already takes
   * all the flame gives it, as on a pan of water over a burner.
   */
  var wat = pool(0), fw = new FIRE.Fire(wat);
  fw.gas = radiant(35000, 1100);
  var steam = 0, fuel = 0, hottest = 0;
  for (t = 0; t < 40 * 60; t++) {
    fw.step(1 / 60);
    src = fw.takeSources();
    for (q = 0; q < src.n; q++) { fuel += src.data[q * FIRE.SRC + 2]; steam += src.data[q * FIRE.SRC + 3]; }
    for (var i = 0; i < wat.n; i++) hottest = Math.max(hottest, wat.skin[i * WS.SKIN_N]);
  }
  ok('water under a flame stays under 100 °C and gives steam, not fuel',
     hottest <= 373.16 && hottest > 360 && steam > 0 && fuel === 0,
     'hottest ' + (hottest - 273.15).toFixed(2) + ' °C, steam ' + (steam * 1000).toFixed(0) + ' g/m');

  /* A heated surface that goes under folds its profile back into the body, heat and all. */
  var f3 = pool(1), fire3 = new FIRE.Fire(f3);
  fire3.gas = radiant(30000);
  for (t = 0; t < 120; t++) fire3.step(1 / 60);
  var k3 = topOf(f3), N = WS.SKIN_N, D = FIRE.SKIN_D, thick = dp * Math.sqrt(3) / 2;
  var heat = 0;
  for (var k = 0; k < N; k++) heat += D[k] * f3.skin[k3 * N + k];
  heat += (thick - D[0] - D[1] - D[2] - D[3]) * f3.temp[k3];
  f3.nrmX[k3] = 0; f3.nrmY[k3] = 0;              // as if it had gone under
  fire3.gas = null;
  fire3.step(1 / 60);
  var after = thick * f3.temp[k3], hot = f3.skin[k3 * N];
  ok('a surface that goes under keeps its heat', Math.abs(after - heat) < 1e-6 * heat &&
     hot === f3.temp[k3], 'body now ' + (f3.temp[k3] - 273.15).toFixed(2) + ' °C');

  /*
   * The heat belongs to the particle: it moves with it through sorting and removal. Each
   * particle is tagged by number; after a step every tag must sit on a particle that is
   * where the tagged one was, give or take one frame of motion.
   */
  var f4 = pool(1), wasX = [], wasY = [];
  f4.vx[3] += 0.5;                                // stir it, so the sort has work to do
  for (i = 0; i < f4.n; i++) {
    f4.temp[i] = 1000 + i; wasX.push(f4.px[i]); wasY.push(f4.py[i]);
    for (k = 0; k < N; k++) f4.skin[i * N + k] = 1000 + i + 0.25 * k;
  }
  f4.step(1 / 60);
  var lastTag = f4.temp[f4.n - 1];
  f4.remove(5);
  var moved = 0, worst = 0, far = 0;
  for (i = 0; i < f4.n; i++) {
    var id = f4.temp[i] - 1000;
    if (id !== i) moved++;
    for (k = 0; k < N; k++) worst = Math.max(worst, Math.abs(f4.skin[i * N + k] - f4.temp[i] - 0.25 * k));
    far = Math.max(far, Math.hypot(f4.px[i] - wasX[id], f4.py[i] - wasY[id]));
  }
  ok('the heat moves with its particle through sorting and removal',
     moved > f4.n / 10 && worst === 0 && far < dp && f4.temp[5] === lastTag,
     moved + ' of ' + f4.n + ' reordered, farthest ' + (far * 100).toFixed(2) + ' cm from its tag');
})();

/* ---------- liquid contacts and the torch ------------------------------ */
(function () {
  var Fire = require('../js/fire.js').Fire, dp = 0.045;
  var f = new WS.Fluid({ width: 1, height: 1, spacing: dp, maxParticles: 8 });
  var heat = new Fire(f), dt = 1/60;
  var oil = f.materials[1].thermal;
  var vapour = oil.M * 12187 / 588 * Math.exp(-oil.hv * (1/588 - 1/oil.Tb));
  ok('oil vapour at the flash point is near 45 g/m³', near(vapour, 0.045, 0.002));

  function pair(mat, vertical) {
    f.clear(); heat.clear();
    f.add(0.5, 0.5, 0, 0, 1);
    f.add(0.5 + (vertical ? 0 : dp), 0.5 + (vertical ? dp : 0), 0, 0, mat);
    f.qx.set(f.px); f.qy.set(f.py); f.sortParticles();
    f.nrmX.fill(0); f.nrmY.fill(0);
  }
  pair(1, false);
  f.nrmY.fill(1);
  f.skin[0] = 570;
  heat.step(dt);
  ok('surface stress moves oil and heat toward the colder end',
     f.vx[0] > 0 && f.vx[1] > 0 && f.vy[1] === 0 && f.skin[WS.SKIN_N] > 294);
  ok('the torch reads the nearby skin only',
     near(heat.temperatureAt(0.5, 0.4), f.skin[0], 0.001) && heat.temperatureAt(0.1, 0.4) === null);

  pair(1, false);
  heat.heater = { left: 0.48, right: 0.52, bottom: 0.52, T: 653, conductance: 1200 };
  heat.step(dt);
  ok('the plate heats oil from below', f.temp[0] > f.temp[1] && f.temp[1] >= 293.14);
  heat.clear();
  ok('changing scene clears the heater and surface readings', !heat.heater && !heat.exposed);

  pair(0, true);
  heat.step(dt);
  ok('cold oil and water do not flash', heat.nSrc === 0 && f.vy[0] === 0);
  f.setTemp(0, 633); f.setTemp(1, WS.T_AMBIENT);
  heat.step(dt);
  var steam = 0;
  for (var k = 0; k < heat.nSrc; k++) steam += heat.src[6*k+3];
  var loss = f.burnt[1] * f.materials[0].density * dp*dp * Math.sqrt(3)/2;
  ok('steam from submerged water lifts and cools the oil and accounts for water loss',
     steam > 0 && near(steam, loss, 1e-8) && f.vy[0] < -0.5 && f.temp[0] < 633);
})();

/* ---------- 19. performance ------------------------------------------- */
console.log('\n[performance]');
(function () {
  var f = damResult;
  var t0 = process.hrtime.bigint();
  var N = 60;
  for (var s = 0; s < N; s++) f.step(1 / 60);
  var ms = Number(process.hrtime.bigint() - t0) / 1e6 / N;
  var per = ms / f.n * 1000;
  console.log('  ' + f.n + ' particles: ' + ms.toFixed(2) + ' ms/frame, ' +
              per.toFixed(2) + ' us per particle');
  /*
   * A watchdog for gross regressions, not a frame budget. The threshold is
   * deliberately wide: on this machine the very same code showed from 2.4 to 8.7 us
   * per particle depending on the background load — with a browser open running
   * worker threads the count goes three times slower. A narrow threshold would fail
   * from noise rather than from a bug, and a test that fails at random is worse than
   * no test at all. The real performance comparisons are done by test/bench.js, and
   * only within a single run.
   */
  console.log('  ~' + Math.round(12 / per * 1000) + ' particles fit into 12 ms of physics (node)');
  ok('no gross performance regression', per < 20, per.toFixed(2) + ' us/particle');
})();

console.log('\n' + (fails ? fails + ' of ' + checks + ' checks FAILED' : 'all ' + checks + ' checks passed'));
process.exit(fails ? 1 : 0);
