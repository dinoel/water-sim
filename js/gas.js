/*
 * gas.js — the air above the liquid, on the GPU: where the vapour burns.
 *
 * A staggered grid with an open top. The liquid and walls prescribe velocities
 * at solid faces. Semi-Lagrangian velocity advection, buoyancy and confinement
 * precede a pressure projection with thermal expansion. A finite-volume pass
 * then transports mass, species and sensible heat before sources and reactions.
 *
 *     combustion   mixing-limited: the fuel and oxygen in a cell burn at the rate eddies
 *                  bring them together, gated by temperature — cold vapour does not burn
 *                  however much of it there is, which is why oil below its flash point
 *                  cannot be lit and why a flame that loses its heat goes out;
 *     soot         forms from the burning fuel and where fuel cracks in hot gas short of
 *                  air, and burns off where it is hot and there is oxygen; what escapes
 *                  the flame is the smoke;
 *     radiation    soot, hot products and the fuel vapour absorb and emit; the same
 *                  emission, ray-marched down onto the liquid through the cool vapour
 *                  that shields it, is what keeps a pool fire going.
 *
 * The real constants are used wherever there are any (olive oil: 37 MJ/kg, 2.9 kg of
 * oxygen per kg), so the flame temperature, its height and its smoke are outcomes, not
 * settings. Soot formation, cracking and the mixing below the grid are models, and their
 * constants (C, below) are fitted.
 *
 * The feedback to the liquid: a coarse 10 cm grid of the radiant flux falling on a
 * surface (16 rays per cell through the soot) and of the gas next to it, read back
 * without stalling the GPU — it arrives a frame or two later, far below anything a
 * flame does in that time.
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory(require('./render.js'), require('./solver.js'));
  else root.WaterGas = factory(root.WaterRender, root.WaterSolver);
}(typeof self !== 'undefined' ? self : this, function (WR, WS) {
  'use strict';

  var U = WR.util, oil = WS.MATERIALS[1].thermal;
  var SRC = 6;      // floats per source from fire.js: x, y, fuel kg, steam kg, E kJ/K, E·Ts
  var T0 = 293.15;
  var SIGMA = 5.670374e-8;

  /* The chemistry, olive oil in air. */
  var C = {
    HC: 37e6,          // J per kg of fuel burnt
    S_O2: 2.9,         // kg of oxygen per kg of fuel (C57H104O6 + 80 O2)
    CP: 1300,          // J/kg·K of hot combustion gas
    Y_SOOT: 0.066,     // initial soot yield, before cracking and oxidation
    SOOT_RAD: 0.20,    // effective emitting fraction of unresolved soot
    K_OX: 15,          // 1/s, soot burnout in hot air
    KGAS: 0.4,         // 1/m, Planck-mean absorption of CO2 + H2O at flame temperatures
    KFUEL: 3.0,        // 1/m per atm of fuel vapour: its C–H band at 3.4 µm, heptane-like
    IGN0: 900, IGN1: 1200,   // K, the reaction switches on across this range
    T_CRIT: 1350,            // K, the critical flame temperature: leaner does not burn
    // fuel cracking into soot where it is hot and short of air: k = A·exp(−E/T), 1/s;
    // about 0.3 per second at 1600 K before the oxygen gate
    K_PYR: 1.0e6, E_PYR: 24000,
    // 1/s and ×|vorticity|: how fast eddies below the grid mix fuel and air — for 2.5 cm
    // cells and the 0.3-1 m/s they stir at, 15-40 per second
    MIX0: 30, MIX1: 0.5,
    // Residual hot-gas mixing in m²/s, on top of upwind numerical diffusion.
    DIFF_T: 0.0022,
    EPS: 6,            // vorticity confinement, 1/s
    /*
     * A 2D flow cannot do what turbulence does in 3D: break eddies up and burn their
     * energy off. Its energy climbs to the largest scale instead, and without a sink a
     * torch spun the whole tank up to 20 m/s in ten seconds. Linear drag supplies
     * that sink. Check the resulting plume with test/gas.html?calibrate.
     */
    DRAG: 0.36,
    JET_T: 2000, JET_YO: 0.05, JET_V: 12, JET_R: 0.06  // the torch: a propane flame
  };

  function f(x) { var s = String(x); return s.indexOf('.') < 0 && s.indexOf('e') < 0 ? s + '.0' : s; }

  var HEAD = `#version 300 es
  precision highp float;
  precision highp int;
  precision highp sampler2D;
  uniform ivec2 uN;
  uniform float uDx;
  uniform float uDt;
  const float T0 = ${f(T0)};
  const float T04 = ${f(Math.pow(T0, 4))};
  const float YO2 = 0.233;
  const float YHUM = 0.0073;
  const float SIGMA = ${f(SIGMA)};
  const ivec2 N4[4] = ivec2[4](ivec2(1,0), ivec2(-1,0), ivec2(0,1), ivec2(0,-1));
  /*
   * The density of the gas, kg/m³: an ideal mixture at one atmosphere. The fuel in the
   * gas is what oil gives off at 400 °C, where it decomposes: fatty acids, acrolein,
   * alkenes — about the weight of heptane, 0.1 kg/mol (fire codes burn heavy fuels as
   * such a surrogate). Counted as air, a cell rich in it lost most of its fuel; counted
   * as whole oil molecules (0.885), a single cell of it lay on the pool like a liquid.
   */
  const float MF = ${f(oil.M)};
  float rhoOf(float T, float yf, float yw){
    return 12187.0 / (T * (yf / MF + yw / 0.018 + max(1.0 - yf - yw, 0.0) / 0.029));
  }
  /*
   * The Planck-mean absorption of the gas, 1/m, for s = (T − T0, fuel, oxygen, soot):
   * soot, 1862·fv·T; the products, CO2 and H2O, as the oxygen that is gone and not just
   * pushed aside by fuel; and the fuel vapour itself, by its mole fraction. Over a
   * burning pool that last one matters: the cool, rich vapour between the flame and the
   * liquid takes a third to a half of what the flame sends down — measured in large pool
   * fires — and without it the pool burnt off two to three times too fast.
   */
  float kapOf(float T, float rho, vec4 s, float yw){
    float nf = s.y / MF, n = nf + yw / 0.018 + max(1.0 - s.y - yw, 0.0) / 0.029;
    return ${f(C.SOOT_RAD)} * 1862.0 * (rho * s.w / 1800.0) * T
         + ${f(C.KGAS)} * clamp(1.0 - s.z / YO2 - s.y, 0.0, 1.0)
         + ${f(C.KFUEL)} * nf / n;
  }
  `;

  /* --- points onto the grid: the liquid, and the vapour it gives off ----------- */
  var VS_PTS = `#version 300 es
  in vec4 aP;
  in vec2 aQ;
  uniform vec2 uWorld;
  uniform float uSize;
  out vec2 vV;
  out vec2 vH;
  void main(){
    vH = aQ;
    vec2 uv = aP.xy / uWorld;               // row 0 of the grid is the top of the world
    gl_Position = vec4(uv * 2.0 - 1.0, 0.0, 1.0);
    gl_PointSize = uSize;
    vV = aP.zw;
  }`;

  var FS_LIQ = `#version 300 es
  precision highp float;
  in vec2 vV;
  uniform float uR, uSize;
  out vec4 o;
  void main(){
    vec2 d = (gl_PointCoord - 0.5) * uSize;
    if (dot(d, d) > uR * uR) discard;
    o = vec4(vV, 1.0, 0.0);
  }`;

  /* What a cell got from the liquid this frame, per m³: fuel kg, steam kg, and the heat
     exchange E kJ/K with the surface temperature it pulls toward, as E·Ts */
  var FS_SRC = `#version 300 es
  precision highp float;
  in vec2 vV;
  in vec2 vH;
  uniform float uInvA;
  out vec4 o;
  void main(){ o = vec4(vV, vH) * uInvA; }`;

  /* (obstacle velocity, solid, liquid) per cell */
  var FS_OBS = HEAD + `
  uniform sampler2D uSdf, uLiq;
  out vec4 o;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    // nearest: a float texture need not filter, and the grids coincide anyway
    vec2 sn = vec2(textureSize(uSdf, 0));
    float d = texelFetch(uSdf, ivec2((vec2(c) + 0.5) / vec2(uN) * sn), 0).r;
    vec4 l = texelFetch(uLiq, c, 0);
    float liq = l.z >= 0.5 ? 1.0 : 0.0;
    vec2 v = liq > 0.0 ? l.xy / l.z : vec2(0.0);
    if (d < 0.0) o = vec4(0.0, 0.0, 1.0, 0.0);
    else o = vec4(v, liq, liq);
  }`;

  // MAC: a texel holds the velocities on the left and top faces of a cell.
  // The missing right and bottom faces of the domain are stationary walls.
  var MAC = `
  uniform sampler2D uU, uObs;
  const ivec2 X = ivec2(1,0), Y = ivec2(0,1);
  vec4 obstacle(ivec2 c){
    if (c.x < 0 || c.x >= uN.x || c.y >= uN.y) return vec4(0,0,1,0);
    if (c.y < 0) return vec4(0);
    return texelFetch(uObs, c, 0);
  }
  vec2 face(ivec2 c){
    return texelFetch(uU, clamp(c, ivec2(0), uN-1), 0).xy;
  }
  vec2 opposite(ivec2 c){
    return vec2(c.x+1 < uN.x ? face(c+X).x : 0.0, c.y+1 < uN.y ? face(c+Y).y : 0.0);
  }
  vec2 center(ivec2 c){ return 0.5 * (face(c) + opposite(c)); }
  `;

  var FS_CURL = HEAD + MAC + `
  out vec4 o;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    // Confinement must not amplify the discontinuity at a solid boundary.
    if (c.y == 0 || obstacle(c).z + obstacle(c-X).z + obstacle(c+X).z
                  + obstacle(c-Y).z + obstacle(c+Y).z > 0.5) { o = vec4(0); return; }
    float w = (center(c+X).y - center(c-X).y - center(c+Y).x + center(c-Y).x) * 0.5 / uDx;
    o = vec4(w, 1, 0, 0);
  }`;

  var FS_VEL = HEAD + MAC + `
  uniform sampler2D uS1, uS2, uCurl;
  uniform vec4 uTorch;
  uniform float uJetV, uEps, uDrag;
  out vec4 o;
  vec2 curl(ivec2 c){ return texelFetch(uCurl, clamp(c, ivec2(0), uN-1), 0).xy; }
  vec2 bil(vec2 p){
    ivec2 i = ivec2(floor(p)); vec2 t = fract(p);
    return mix(mix(face(i), face(i+X), t.x), mix(face(i+Y), face(i+X+Y), t.x), t.y);
  }
  float buoyancy(ivec2 c){
    vec4 s = texelFetch(uS1, c, 0);
    float r = rhoOf(T0 + s.x, s.y, texelFetch(uS2,c,0).x) / rhoOf(T0,0.0,YHUM);
    return 9.81 * (r - 1.0) / max(1.0, r);
  }
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    vec4 ob = obstacle(c), l = obstacle(c-X), t = obstacle(c-Y);
    vec2 p = vec2(c), u = face(c);
    // Backtrace each component from its own face, interpolating the transverse speed.
    vec2 ux = vec2(u.x, bil(p+vec2(-0.5,0.5)).y);
    vec2 uy = vec2(bil(p+vec2(0.5,-0.5)).x, u.y);
    u = vec2(bil(p-ux*(uDt/uDx)).x, bil(p-uy*(uDt/uDx)).y);
    u.y += 0.5 * uDt * (buoyancy(c) + buoyancy(ivec2(c.x,max(c.y-1,0))));
    vec2 w = curl(c), wr = curl(c+X), wl = curl(c-X), wb = curl(c+Y), wt = curl(c-Y);
    if (w.y * wr.y * wl.y * wb.y * wt.y > 0.5) {
      vec2 g = vec2(abs(wb.x)-abs(wt.x), abs(wl.x)-abs(wr.x));
      u += uDt * uEps * uDx * w.x * g / max(length(g), 1e-4);
    }
    u *= exp(-uDrag * uDt);
    if (uTorch.w > 0.5) {
      float jet = 1.0 - smoothstep(0.6*uTorch.z, uTorch.z, length(p+vec2(0.5,0)-uTorch.xy));
      u.y = mix(u.y, uJetV, jet);
    }
    if (ob.z > 0.5) u = ob.xy;
    if (l.z > 0.5) u.x = l.x;
    if (t.z > 0.5) u.y = t.y;
    o = vec4(u,0,0);
  }`;

  var FS_DIV = HEAD + MAC + `
  uniform sampler2D uS1, uS2;
  out vec4 o;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    if (obstacle(c).z > 0.5) { o = vec4(0,1,0,0); return; }
    vec2 du = opposite(c) - face(c);
    vec4 s = texelFetch(uS1,c,0), b = texelFetch(uS2,c,0);
    // Relax the volume error toward atmospheric pressure. Heating, reaction and
    // injected mass all contribute. Never replace the transported mass by the EOS.
    float excess = b.w / rhoOf(T0 + s.x, s.y, b.x) - 1.0;
    float expansion = clamp(excess, -0.75, 1.0) * (1.0-exp(-65.0*uDt)) / uDt;
    o = vec4((du.x + du.y) / uDx - expansion, 0, 0, 0);
  }`;

  // Pressure potential, in m²/s. The top has zero pressure, solids zero normal
  // gradient. Weighted Jacobi damps the alternating mode even in a sealed cavity.
  var FS_JAC = HEAD + `
  uniform sampler2D uP, uDiv;
  out vec4 o;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    vec2 b = texelFetch(uDiv,c,0).xy;
    if (b.y > 0.5) { o = vec4(0,1,0,0); return; }
    float p = texelFetch(uP,c,0).x, sum = 0.0;
    for (int k = 0; k < 4; k++) {
      ivec2 n = c+N4[k];
      if (n.y < 0) continue;
      vec2 nb = texelFetch(uP,clamp(n,ivec2(0),uN-1),0).xy;
      sum += nb.y > 0.5 ? p : nb.x;
    }
    o = vec4(mix(p, 0.25*(sum-b.x*uDx*uDx), 0.8),0,0,0);
  }`;

  var FS_GRAD = HEAD + MAC + `
  uniform sampler2D uP;
  out vec4 o;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    vec2 u = face(c);
    if (obstacle(c).z < 0.5) {
      float p = texelFetch(uP,c,0).x;
      if (obstacle(c-X).z < 0.5) u.x -= (p - texelFetch(uP,c-X,0).x) / uDx;
      if (obstacle(c-Y).z < 0.5) u.y -= (p - (c.y == 0 ? 0.0 : texelFetch(uP,c-Y,0).x)) / uDx;
    }
    o = vec4(u,0,0);
  }`;

  // Outgoing mass per unit cell volume, ordered like N4. Compute it once so
  // both sides of each face use exactly the same flux, even at high Courant
  // numbers in the jet. Turbulent diffusion exchanges equal masses both ways.
  var FS_FLUX = HEAD + MAC + `
  uniform sampler2D uS1, uS2;
  uniform bool uFirst;
  out vec4 o;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    float rho = texelFetch(uS2,c,0).w;
    vec4 openFaces = vec4(0);
    for (int k=0; k<4; k++) openFaces[k] = 1.0 - obstacle(c+N4[k]).z;
    if (obstacle(c).z > 0.5) {
      // A moving obstacle displaces the gas it covers. Keep trapped pockets
      // until there is an open neighbour. Initially solids contain no air.
      o = uFirst ? vec4(0) : rho * openFaces / max(dot(openFaces,vec4(1)),1.0);
      return;
    }
    vec2 a = face(c), b = opposite(c);
    vec4 adv = max(vec4(b.x,-a.x,b.y,-a.y),vec4(0)) * (uDt/uDx) * openFaces;
    float th = texelFetch(uS1,c,0).x;
    vec4 diff = vec4(0);
    float kd = min(0.12, ${f(C.DIFF_T)} * uDt/(uDx*uDx));
    for (int k=0; k<4; k++) {
      ivec2 n = c+N4[k];
      if (openFaces[k] < 0.5 || n.y < 0) continue;
      float hot = T0 + max(th, texelFetch(uS1,n,0).x);
      diff[k] = kd * smoothstep(450.0,1100.0,hot) * min(rho,texelFetch(uS2,n,0).w);
    }
    float room = max(0.0, 0.94*rho - dot(diff,vec4(1)));
    o = diff + adv * min(rho, room/max(dot(adv,vec4(1)),1e-8));
  }`;

  // S1 = (T-T0, fuel, oxygen, soot), S2 = (steam, heat release W/m³,
  // net radiation W/m³, density kg/m³). Species are stored as mass fractions.
  var FS_SCAL = HEAD + MAC + `
  uniform sampler2D uS1, uS2, uSrc, uFB, uFlux, uCurl;
  uniform bool uFirst;
  uniform vec4 uTorch;
  uniform float uSrcK, uJetV;
  /* The radiation arriving from everywhere, above the room's, W/m²: G = 2·L0 = 4·q_iso
     from the last feedback march, a frame old. */
  float Gex(vec2 x){
    vec2 q = clamp(x / 4.0 - 0.5, vec2(0.0), vec2(uN / 4) - 1.001);
    ivec2 i = ivec2(floor(q)); vec2 t = q - floor(q);
    int r0 = uN.y / 2;
    float a = texelFetch(uFB, ivec2(i.x, r0 + i.y), 0).x;
    float b = texelFetch(uFB, ivec2(i.x + 1, r0 + i.y), 0).x;
    float c = texelFetch(uFB, ivec2(i.x, r0 + i.y + 1), 0).x;
    float d = texelFetch(uFB, ivec2(i.x + 1, r0 + i.y + 1), 0).x;
    return 4.0 * max(mix(mix(a, b, t.x), mix(c, d, t.x), t.y), 0.0);
  }
  layout(location = 0) out vec4 o1;
  layout(location = 1) out vec4 o2;
  const vec4 AMB1 = vec4(0.0, 0.0, YO2, 0.0);
  const float HC = ${f(C.HC)}, S_O2 = ${f(C.S_O2)}, CP = ${f(C.CP)};
  const float Y_SOOT = ${f(C.Y_SOOT)}, K_OX = ${f(C.K_OX)};
  const float IGN0 = ${f(C.IGN0)}, IGN1 = ${f(C.IGN1)}, MIX0 = ${f(C.MIX0)}, MIX1 = ${f(C.MIX1)};

  const float T_CRIT = ${f(C.T_CRIT)}, K_PYR = ${f(C.K_PYR)}, E_PYR = ${f(C.E_PYR)};
  const vec4 JET = vec4(${f(C.JET_T - T0)}, 0.0, ${f(C.JET_YO)}, 0.0);

  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    vec2 x = vec2(c) + 0.5;
    bool solid = obstacle(c).z > 0.5;
    vec4 old = texelFetch(uS1,c,0), b = texelFetch(uS2,c,0);
    float rho = (solid && uFirst) ? 0.0 : max(b.w - dot(texelFetch(uFlux,c,0),vec4(1)),0.0);
    vec4 q = rho * old;
    float qw = rho * b.x;
    float hottest = T0;
    if (!solid) {
      for (int k=0; k<4; k++) {
        ivec2 n = c+N4[k];
        if (n.x < 0 || n.x >= uN.x || n.y >= uN.y) continue;
        if (n.y < 0) {
          float air = max(face(c).y,0.0) * uDt/uDx * rhoOf(T0,0.0,YHUM);
          rho += air; q += air * AMB1; qw += air * YHUM;
          continue;
        }
        float m = texelFetch(uFlux,n,0)[k^1];
        vec4 sn = texelFetch(uS1,n,0);
        rho += m; q += m * sn; qw += m * texelFetch(uS2,n,0).x;
        if (obstacle(n).z < 0.5) hottest = max(hottest,T0+sn.x);
      }
    }

    // Add each source once, even when it landed on the moving boundary.
    // Condensation can remove at most the vapour actually in this cell.
    if (uSrcK > 0.0) {
      vec4 sm = texelFetch(uSrc,c,0) * uSrcK;
      vec2 m = max(sm.xy,-vec2(q.y,qw));
      float dry = max(0.0,rho + min(m.x,0.0) + min(m.y,0.0));
      float th = q.x / max(rho,1e-10);
      rho = dry + max(m.x,0.0) + max(m.y,0.0);
      q.y += m.x; qw += m.y;
      if (sm.z > 0.0) {
        float E = sm.z * 1000.0;
        th = (dry*CP*th + E*(sm.w/sm.z-T0)) / max(dry*CP+E,1e-10);
      }
      q.x = rho * th;
    }
    // A jet adds hot products. Overwriting the cell would delete fuel.
    if (!solid && uTorch.w > 0.5) {
      float wj = 1.0 - smoothstep(0.6*uTorch.z, uTorch.z, length(x-uTorch.xy));
      float m = wj * rhoOf(T0+JET.x,0.0,YHUM) * uDt * 0.4*uJetV/(uTorch.z*uDx);
      rho += m; q += m * JET; qw += m * YHUM;
      q.x = mix(q.x, rho * JET.x, 1.0-exp(-wj*300.0*uDt));
      hottest = max(hottest, T0+wj*JET.x);
    }
    vec4 s = rho > 1e-10 ? q / rho : AMB1;
    float yw = rho > 1e-10 ? qw / rho : YHUM;
    if (solid || rho <= 1e-10) {
      o1 = s; o2 = vec4(yw,0,0,rho); return;
    }
    float T = T0+s.x;
    float wcur = abs(texelFetch(uCurl,c,0).x);
    float Tn = max(T,hottest);
    float burn = max(0.0, min(s.y, s.z / S_O2));
    float gate = smoothstep(IGN0, IGN1, Tn)
               * smoothstep(T_CRIT - 50.0, T_CRIT + 50.0, T + burn * HC / CP);
    float dyf = burn * (1.0 - exp(-(MIX0 + MIX1 * wcur) * gate * uDt));
    s.y -= dyf; s.z -= (S_O2 - 2.67 * Y_SOOT) * dyf;
    // Soot retains chemical energy until it oxidises.
    float dT = dyf * (HC - Y_SOOT * 32.8e6) / CP;
    s.w += Y_SOOT * dyf;
    /*
     * Fuel that the flame heats without air cracks: the big molecules break up and the
     * carbon clusters into soot. This is what glows yellow inside a flame and what
     * leaves as black smoke; a heavy oil turns a tenth or more of itself into it.
     */
    float Tb = T + dT;
    float kp = K_PYR * exp(-E_PYR / Tb) * clamp(1.0 - s.z / YO2, 0.0, 1.0);
    float dyp = s.y * (1.0 - exp(-kp * uDt));
    s.y -= dyp; s.w += dyp;
    // soot burns off where it is hot and meets oxygen: C + O2 -> CO2, 32.8 MJ/kg
    float kox = K_OX * clamp(s.z / YO2, 0.0, 1.0) * smoothstep(1100.0, 1500.0, T);
    float dys = min(s.w * (1.0 - exp(-kox * uDt)), max(s.z, 0.0) / 2.67);
    s.w -= dys; s.z -= 2.67 * dys;
    dT += dys * 32.8e6 / CP;
    s.x += dT;

    /*
     * ---- radiation: soot (Planck mean 1862·fv·T) and the hot products ----
     * A cell emits 4κσT⁴ and takes back κG of what arrives from all around. Without the
     * second half a sooty flame, emitting as if nothing came back, lost ~6000 K/s and
     * went out the moment the torch left it; a thick flame keeps most of its heat.
     */
    T = s.x + T0;

    float kap = kapOf(T, rho, s, yw);
    float T2 = T * T;
    float net = kap * (4.0 * SIGMA * (T2 * T2 - T04) - Gex(x));      // W/m³
    float th0 = s.x;
    if (net > 0.0 && s.x > 0.5) s.x *= exp(-net / (rho * CP * s.x) * uDt);
    else if (net < 0.0) s.x += min(-net * uDt / (rho * CP), 50.0);
    o1 = s;
    o2 = vec4(yw, dT * CP * rho / uDt, (th0-s.x) * CP * rho / uDt, rho);
  }`;

  /*
   * The radiation field at 5 cm: (absorption 1/m, the excess blackbody radiance
   * σ(T⁴ − T0⁴)/π in kW/m²·sr, how much of it is obstacle).
   */
  var FS_PREP = HEAD + `
  uniform sampler2D uS1, uS2, uObs;
  out vec4 o;
  void main(){
    ivec2 c0 = ivec2(gl_FragCoord.xy) * 2;
    float kap = 0.0, B = 0.0, ob = 0.0, n = 0.0;
    for (int j = 0; j < 2; j++) for (int i = 0; i < 2; i++) {
      ivec2 c = c0 + ivec2(i, j);
      float s = texelFetch(uObs, c, 0).z;
      ob += s;
      if (s > 0.5) continue;
      vec4 v = texelFetch(uS1, c, 0);
      float yw = texelFetch(uS2, c, 0).x;
      float T = v.x + T0, rho = texelFetch(uS2,c,0).w;
      kap += kapOf(T, rho, v, yw);
      float T2 = T * T;
      B += SIGMA * (T2 * T2 - T04) / 3.14159265 * 1e-3;
      n += 1.0;
    }
    o = n > 0.0 ? vec4(kap / n, B / n, ob * 0.25, 0.0) : vec4(0.0, 0.0, 1.0, 0.0);
  }`;

  /*
   * The feedback, one texture read back whole. The first ny/2 rows are the gas at 5 cm —
   * (T − T0, oxygen, fuel, speed), averaged over the gas only (−1000 where there is none);
   * the convection into the surface depends on it, and a torch jet is only 5 cm wide.
   * The ny/4 rows after them, in their first nx/4 columns, are the radiation falling on a
   * surface at 10 cm — (q_iso, q_dir) so that q(n) = q_iso + q_dir·n for the outward
   * normal n — and how much there is to see there, for the sleep test. The
   * spare half of these rows carries integrated heat release per block.
   *
   * Rays: a 2D slice of a fire that runs on along the depth, so radiance depends on the
   * direction in the plane only, and q(n) = (π/2)∫ I(φ) max(0, cos(φ − φn)) dφ — the
   * clamped cosine to first order, which is exact for both an isotropic field and a
   * half-space. A ray that starts inside the liquid is let through until it comes out:
   * a cell centre can lie a few cm under the surface whose flux it stands for.
   */
  var FS_FEED = HEAD + MAC + `
  uniform sampler2D uPrep, uS1, uS2;
  uniform vec2 uWorld;
  out vec4 o;
  const int ND = 16;
  void main(){
    ivec2 f0 = ivec2(gl_FragCoord.xy);
    int rowsB = uN.y / 2;
    if (f0.y >= rowsB) {
      ivec2 fc = ivec2(f0.x, f0.y - rowsB);
      if (fc.x >= uN.x / 4) {
        ivec2 base = (fc - ivec2(uN.x/4,0)) * 4;
        float power = 0.0;
        for (int j = 0; j < 4; j++) for (int i = 0; i < 4; i++)
          power += texelFetch(uS2,base+ivec2(i,j),0).y;
        o = vec4(power*uDx*uDx*0.001,0,0,0);
        return;
      }
      vec2 p0 = (vec2(fc) + 0.5) * 4.0 * uDx;
      float L0 = 0.0; vec2 L1 = vec2(0.0);
      for (int k = 0; k < ND; k++) {
        float a = (float(k) + 0.5) * 6.2831853 / float(ND);
        vec2 d = vec2(cos(a), sin(a));
        float I = 0.0, tr = 1.0, s = 0.0;
        bool emerged = false;
        for (int n = 0; n < 36; n++) {
          float ds = n < 10 ? 0.05 : 0.1;
          vec2 p = p0 + d * (s + 0.5 * ds);
          s += ds;
          if (p.x < 0.0 || p.y < 0.0 || p.x > uWorld.x || p.y > uWorld.y) break;
          vec4 e = texture(uPrep, p / uWorld);
          if (e.z > 0.5) { if (emerged || s > 0.3) break; continue; }
          emerged = true;
          float at = 1.0 - exp(-e.x * ds);
          I += tr * e.y * at;
          tr *= 1.0 - at;
          if (tr < 0.02) break;
        }
        L0 += I; L1 += I * d;
      }
      float dphi = 6.2831853 / float(ND) * 1000.0;      // and kW -> W
      L0 *= dphi; L1 *= dphi;
      // what there is to see: heat, soot or mist, for the sleep test
      float vis = 0.0;
      for (int j = 0; j < 4; j++) for (int i = 0; i < 4; i++) {
        ivec2 c = fc * 4 + ivec2(i, j);
        if (texelFetch(uObs, c, 0).z > 0.5) continue;
        vec4 v = texelFetch(uS1, c, 0);
        vis = max(vis, max(v.x * 0.01, max(v.w * 1000.0, max(v.y * 100.0,
                   (texelFetch(uS2, c, 0).x - YHUM) * 10.0))));
      }
      o = vec4(0.5 * L0, 0.78539816 * L1, vis);
    } else {
      ivec2 b0 = f0 * 2;
      float n = 0.0; vec4 acc = vec4(0.0);
      for (int j = 0; j < 2; j++) for (int i = 0; i < 2; i++) {
        ivec2 c = b0 + ivec2(i, j);
        if (texelFetch(uObs, c, 0).z > 0.5) continue;
        vec4 v = texelFetch(uS1, c, 0);
        acc += vec4(v.x, v.z, v.y, length(center(c)));
        n += 1.0;
      }
      o = n > 0.0 ? acc / n : vec4(-1000.0, YO2, 0.0, 0.0);
    }
  }`;

  // Scale the large reaction rates before filtering. Premultiply by the gas
  // mask, so bilinear interpolation can never pull a solid's contents into air.
  var FS_VIEW = HEAD + `
  uniform sampler2D uS1, uS2, uObs;
  layout(location = 0) out vec4 a;
  layout(location = 1) out vec4 b;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    vec4 ob = texelFetch(uObs,c,0);
    vec4 s = texelFetch(uS1,c,0), t = texelFetch(uS2,c,0);
    float valid = 1.0-ob.z;
    a = valid * vec4(s.x, s.y, t.x, s.w*t.w);
    b = vec4(valid*t.w, valid*min(t.y*1e-6,50.0), valid, ob.w);
  }`;

  var FS_FIRE = HEAD + `
  uniform sampler2D uScene, uA, uB, uField;
  uniform vec2 uRes, uWorld;
  uniform vec4 uTorch;
  uniform float uPxPerM, uDepth, uExpo, uHaze, uAmbient, uIso;
  uniform int uMode;
  out vec4 o;
  const vec3 LAM = vec3(0.610e-6, 0.550e-6, 0.465e-6);
  vec3 planck(float T){
    vec3 x = 0.014388 / (LAM * T);
    vec3 l5 = LAM * LAM * LAM * LAM * LAM;
    return 1.191e-16 / l5 / (exp(min(x, vec3(80.0))) - 1.0);
  }

  // A quadratic B-spline, evaluated with four bilinear samples. A single
  // hot cell has a smooth peak even under the steep visible Planck curve.
  void main(){
    vec2 fr = gl_FragCoord.xy, uv = fr / uRes;
    vec2 n = vec2(uN), p = vec2(uv.x,1.0-uv.y) * n;
    vec2 t = fract(p);
    vec2 lo = 0.5*(1.0-t)*(1.0-t), hi = 0.5*t*t;
    vec2 l = (floor(p)+0.5-lo/(1.0-hi))/n, h = (floor(p)+1.5)/n;
    vec4 a0 = texture(uA,l), a1 = texture(uA,vec2(h.x,l.y));
    vec4 a2 = texture(uA,vec2(l.x,h.y)), a3 = texture(uA,h);
    vec4 a = mix(mix(a0,a1,hi.x),mix(a2,a3,hi.x),hi.y);
    vec4 b = mix(mix(texture(uB,l),texture(uB,vec2(h.x,l.y)),hi.x),
                 mix(texture(uB,vec2(l.x,h.y)),texture(uB,h),hi.x),hi.y);
    float mask = smoothstep(0.3,0.8,b.z);
    if (uMode == 0) {
      float D = texture(uField,uv).r;
      float cover = smoothstep(uIso * ${f(WR.splat.COVER_LO)}, uIso * ${f(WR.splat.COVER_HI)}, D);
      mask = (1.0-cover) * smoothstep(0.3,0.8,b.z+b.w) * smoothstep(0.0,0.12,b.z);
    }
    a /= max(b.z,0.001);
    float rho = b.x / max(b.z,0.001);
    float T = T0+a.x;
    float fv = a.w / 1800.0;
    vec3 tr = exp(-7.0 * fv / LAM * uDepth);
    // Compress the luminous range before bloom. Leave cold smoke unlit.
    float lightT = clamp(1270.0 + 0.37*(T-1100.0), 950.0, 1490.0);
    if (uMode == 0) lightT = min(lightT, 1390.0); // HDR bloom adds the rest
    vec3 em = planck(lightT) * uExpo * (1.0-tr) * smoothstep(670.0,1020.0,T);
    em += vec3(1.0,0.34,0.045) * (1.0-exp(-b.y*0.15)) * 0.65;
    // The blue inner cone follows the nozzle. Fade it into the heated jet.
    vec2 d = (p-uTorch.xy) / uTorch.z;
    float radius = max(0.02,0.86-0.18*d.y);
    float cone = (1.0-smoothstep(0.35,1.0,abs(d.x)/radius))
               * smoothstep(-0.2,0.2,d.y) * (1.0-smoothstep(1.0,4.5,d.y)) * uTorch.w;
    em = mix(em, vec3(0.08,0.60,2.4), cone);
    tr *= 1.0-0.88*cone;

    float Xw = min(exp(-4890.0 * (1.0 / T - 1.0 / 373.15)),0.999);
    float ysat = Xw * 0.018 / (Xw * 0.018 + (1.0-Xw) * 0.029);
    float tm = exp(-150.0 * max(a.z-ysat,0.0) * rho * uDepth);
    float Xo = min(exp(-${f(oil.hv)} * (1.0 / T - 1.0 / ${f(oil.Tb)})), 0.999);
    float yfs = Xo * MF / (Xo * MF + (1.0-Xo) * 0.029);
    // A distribution of tar dew points softens the transition into oil fog.
    float condensed = a.y*a.y / max(a.y + yfs, 1e-8) * (1.0-smoothstep(480.0,650.0,T));
    float ta = exp(-400.0 * condensed * rho * uDepth);

    vec3 lit = em + ((1.0-tr)*0.10*uAmbient*tm + (1.0-tm)*uAmbient*0.9)*ta
             + (1.0-ta)*uAmbient*vec3(0.55,0.56,0.60);
    vec3 keep = mix(vec3(1), tr*tm*ta, mask);
    if (uMode == 1) {
      // Simple draws straight into an sRGB canvas without the HDR post pass.
      lit = pow(1.0-exp(-lit),vec3(1.0/2.2));
      o = vec4(lit*mask, dot(keep, vec3(0.3,0.5,0.2)));
      return;
    }
    vec2 e = 1.0/n, g = p/n;
    float il = 1.0/(texture(uA,g+vec2(-e.x,0)).x+T0);
    float ir = 1.0/(texture(uA,g+vec2(e.x,0)).x+T0);
    float it = 1.0/(texture(uA,g+vec2(0,-e.y)).x+T0);
    float ib = 1.0/(texture(uA,g+vec2(0,e.y)).x+T0);
    vec2 grad = vec2(ir-il, ib-it)/(2.0*e*uWorld);
    // Suppress refraction if either end of the difference straddles a solid.
    float clear = texture(uB,g+vec2(-e.x,0)).z * texture(uB,g+vec2(e.x,0)).z
                * texture(uB,g+vec2(0,-e.y)).z * texture(uB,g+vec2(0,e.y)).z;
    clear = smoothstep(0.95,1.0,clear) * mask * keep.g;
    vec2 off = clamp(2.9e-4*T0*grad*uDepth*uHaze*uPxPerM,vec2(-2),vec2(2))*clear;
    vec3 bg = texture(uScene,(fr+vec2(off.x,-off.y))/uRes).rgb;
    o = vec4(bg*keep + lit*mask,1);
  }`;
  /* ------------------------------------------------------------------------------- */

  function Gas(renderer, opts) {
    var gl = this.gl = renderer.gl;
    this.r = renderer;
    this.Wm = opts.width; this.Hm = opts.height;
    this.dx = opts.cell || 0.025;
    var nx = this.nx = Math.round(this.Wm / this.dx);
    var ny = this.ny = Math.round(this.Hm / this.dx);
    if (nx % 4 || ny % 4) throw new Error('the gas grid must divide by 4');
    this.fx = nx / 4; this.fy = ny / 4;            // the feedback grid, 10 cm cells
    this.C = C;

    var SF = gl.RGBA32F, ST = gl.FLOAT;
    var mk = U.makeTarget, N = gl.NEAREST, L = gl.LINEAR;
    this.U = [mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N), mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N)];
    this.P = [mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N), mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N)];
    this.S = [mk(gl, nx, ny, SF, gl.RGBA, ST, N, { extra: 1 }), mk(gl, nx, ny, SF, gl.RGBA, ST, N, { extra: 1 })];
    this.FLUX = mk(gl, nx, ny, SF, gl.RGBA, ST, N);
    this.DIV = mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N);
    this.CURL = mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N);
    this.OBS = mk(gl, nx, ny, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, N);
    this.LIQ = mk(gl, nx, ny, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, N);
    this.SRC = mk(gl, nx, ny, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, N);
    this.VIEW = mk(gl, nx, ny, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, L, { extra: 1 });
    this.PREP = mk(gl, nx / 2, ny / 2, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, L);
    this.fbW = nx / 2; this.fbH = ny / 2 + this.fy;
    this.FB = mk(gl, this.fbW, this.fbH, gl.RGBA32F, gl.RGBA, gl.FLOAT, N);

    var VS = U.VS_FULL, P = U.program;
    this.pLiq = P(gl, VS_PTS, FS_LIQ, 'gas liquid');
    this.pSrc = P(gl, VS_PTS, FS_SRC, 'gas sources');
    this.pObs = P(gl, VS, FS_OBS, 'gas obstacles');
    this.pCurl = P(gl, VS, FS_CURL, 'gas curl');
    this.pVel = P(gl, VS, FS_VEL, 'gas velocity');
    this.pDiv = P(gl, VS, FS_DIV, 'gas divergence');
    this.pJac = P(gl, VS, FS_JAC, 'gas jacobi');
    this.pGrad = P(gl, VS, FS_GRAD, 'gas gradient');
    this.pFlux = P(gl, VS, FS_FLUX, 'gas flux');
    this.pScal = P(gl, VS, FS_SCAL, 'gas scalars');
    this.pPrep = P(gl, VS, FS_PREP, 'gas radiation');
    this.pFeed = P(gl, VS, FS_FEED, 'gas feedback');
    this.pView = P(gl, VS, FS_VIEW, 'gas view');
    this.pFire = P(gl, VS, FS_FIRE, 'fire');

    var maxP = opts.maxParticles || 22000;
    this.liqData = new Float32Array(maxP * 4);
    this.liqBuf = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, this.liqBuf);
    gl.bufferData(gl.ARRAY_BUFFER, this.liqData.byteLength, gl.DYNAMIC_DRAW);
    this.liqVao = this.pointsVao(this.pLiq, this.liqBuf, 4);
    this.srcBuf = gl.createBuffer();
    this.srcCap = 0;
    this.srcVao = null;

    // readback: a pixel buffer and a fence (a list, in case one in flight ever is not enough)
    this.fbBytes = this.fbW * this.fbH * 16;
    this.ring = [];
    for (var i = 0; i < 1; i++) {
      var b = gl.createBuffer();
      gl.bindBuffer(gl.PIXEL_PACK_BUFFER, b);
      gl.bufferData(gl.PIXEL_PACK_BUFFER, this.fbBytes, gl.STREAM_READ);
      this.ring.push({ buf: b, sync: null });
    }
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null);
    this.fbRaw = new Float32Array(this.fbBytes / 4);
    this.fb = null;                   // the last feedback read: Float32Array, or null

    this.torch = { on: false, x: 0, y: 0 };
    this.cur = 0; this.curS = 0; this.curP = 0;
    this.lastFed = false;
    this.active = false;
    this.quiet = 0;
    this.hasData = false;
    this.maxVis = 0;
    this.reset();
  }

  Gas.prototype.pointsVao = function (prog, buf, stride) {
    var gl = this.gl, vao = gl.createVertexArray();
    gl.bindVertexArray(vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, buf);
    var loc = gl.getAttribLocation(prog, 'aP');
    gl.enableVertexAttribArray(loc);
    gl.vertexAttribPointer(loc, 4, gl.FLOAT, false, stride * 4, 0);
    var lq = gl.getAttribLocation(prog, 'aQ');
    if (lq >= 0 && stride > 4) {
      gl.enableVertexAttribArray(lq);
      gl.vertexAttribPointer(lq, 2, gl.FLOAT, false, stride * 4, 16);
    }
    gl.bindVertexArray(null);
    return vao;
  };

  /* Still room air everywhere, nothing in flight. */
  Gas.prototype.reset = function () {
    var gl = this.gl, i;
    for (i = 0; i < 2; i++) {
      gl.bindFramebuffer(gl.FRAMEBUFFER, this.U[i].fbo);
      gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0, 0]);
      gl.bindFramebuffer(gl.FRAMEBUFFER, this.P[i].fbo);
      gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0, 0]);
      gl.bindFramebuffer(gl.FRAMEBUFFER, this.S[i].fbo);
      gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0.233, 0]);
      gl.clearBufferfv(gl.COLOR, 1, [0.0073, 0, 0, 12187 / (T0 * (0.0073 / 0.018 + 0.9927 / 0.029))]);
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.FB.fbo);
    gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0, 0]);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    for (i = 0; i < this.ring.length; i++) {
      if (this.ring[i].sync) { gl.deleteSync(this.ring[i].sync); this.ring[i].sync = null; }
      this.ring[i].seen = false;
    }
    this.first = true; this.readFrame = 0;
    this.power = 0;
    this.fb = null;
    this.active = false;
    this.quiet = 0;
    this.maxVis = 0;
  };

  Gas.prototype.bindTex = function (unit, tex, prog, name) {
    var gl = this.gl;
    gl.activeTexture(gl.TEXTURE0 + unit);
    gl.bindTexture(gl.TEXTURE_2D, tex);
    gl.uniform1i(prog._u[name], unit);
  };

  Gas.prototype.use = function (prog, dt) {
    var gl = this.gl, u = prog._u;
    gl.useProgram(prog);
    if (u.uN) gl.uniform2i(u.uN, this.nx, this.ny);
    if (u.uDx) gl.uniform1f(u.uDx, this.dx);
    if (u.uDt) gl.uniform1f(u.uDt, dt || 0);
    return u;
  };

  /* The liquid as an obstacle: its particles at 0.62·dp, which covers the bulk whole. */
  Gas.prototype.obstacles = function (liquid) {
    var gl = this.gl, n = liquid ? liquid.n : 0, d = this.liqData, u;
    if (n * 4 > d.length) n = d.length >> 2;
    for (var i = 0, k = 0; i < n; i++) {
      d[k++] = liquid.px[i]; d[k++] = liquid.py[i]; d[k++] = liquid.vx[i]; d[k++] = liquid.vy[i];
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.LIQ.fbo);
    gl.viewport(0, 0, this.nx, this.ny);
    gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0, 0]);
    if (n > 0) {
      gl.bindBuffer(gl.ARRAY_BUFFER, this.liqBuf);
      gl.bufferSubData(gl.ARRAY_BUFFER, 0, d, 0, n * 4);
      var R = 0.62 * (liquid.dp || 0.047) / this.dx, size = Math.ceil(2 * R) + 1;
      u = this.use(this.pLiq);
      gl.uniform2f(u.uWorld, this.Wm, this.Hm);
      gl.uniform1f(u.uSize, size);
      gl.uniform1f(u.uR, R);
      gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE);
      gl.bindVertexArray(this.liqVao);
      gl.drawArrays(gl.POINTS, 0, n);
      gl.disable(gl.BLEND);
    }
    u = this.use(this.pObs);
    this.bindTex(0, this.r.sdfTex, this.pObs, 'uSdf');
    this.bindTex(1, this.LIQ.tex, this.pObs, 'uLiq');
    this.r.fullscreen(this.OBS);
  };

  /* What the liquid gave off since the last frame, kg/m³ per cell. */
  Gas.prototype.sources = function (src) {
    var gl = this.gl;
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.SRC.fbo);
    gl.viewport(0, 0, this.nx, this.ny);
    gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0, 0]);
    if (!src || !src.n) return false;
    var S = SRC;
    if (this.srcCap < src.n) {
      this.srcCap = Math.max(src.n, 4096);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.srcBuf);
      gl.bufferData(gl.ARRAY_BUFFER, this.srcCap * S * 4, gl.DYNAMIC_DRAW);
      if (!this.srcVao) this.srcVao = this.pointsVao(this.pSrc, this.srcBuf, S);
    }
    gl.bindBuffer(gl.ARRAY_BUFFER, this.srcBuf);
    gl.bufferSubData(gl.ARRAY_BUFFER, 0, src.data, 0, src.n * S);
    var u = this.use(this.pSrc);
    gl.uniform2f(u.uWorld, this.Wm, this.Hm);
    gl.uniform1f(u.uSize, 1);
    gl.uniform1f(u.uInvA, 1 / (this.dx * this.dx));
    gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE);
    gl.bindVertexArray(this.srcVao);
    gl.drawArrays(gl.POINTS, 0, src.n);
    gl.disable(gl.BLEND);
    return true;
  };

  Gas.prototype.torchUniform = function (u) {
    var t = this.torch, gl = this.gl;
    gl.uniform4f(u.uTorch, t.x / this.dx, t.y / this.dx, C.JET_R / this.dx, t.on ? 1 : 0);
    if (u.uJetV) gl.uniform1f(u.uJetV, C.JET_V);
  };

  Gas.prototype.substep = function (h, srcK, iters) {
    var gl = this.gl, r = this.r, u, a, b;
    a = this.U[this.cur]; b = this.U[1 - this.cur];
    u = this.use(this.pCurl, h);
    this.bindTex(0, a.tex, this.pCurl, 'uU');
    this.bindTex(1, this.OBS.tex, this.pCurl, 'uObs');
    r.fullscreen(this.CURL);

    // velocity: advect, buoyancy, confinement, the jet
    u = this.use(this.pVel, h);
    this.bindTex(0, a.tex, this.pVel, 'uU');
    this.bindTex(1, this.S[this.curS].tex, this.pVel, 'uS1');
    this.bindTex(2, this.OBS.tex, this.pVel, 'uObs');
    this.bindTex(3, this.CURL.tex, this.pVel, 'uCurl');
    this.bindTex(4, this.S[this.curS].tex2, this.pVel, 'uS2');
    gl.uniform1f(u.uEps, C.EPS);
    gl.uniform1f(u.uDrag, C.DRAG);
    this.torchUniform(u);
    r.fullscreen(b);
    this.cur = 1 - this.cur;

    // divergence, less the expansion of the gas being heated
    u = this.use(this.pDiv, h);
    this.bindTex(0, this.U[this.cur].tex, this.pDiv, 'uU');
    this.bindTex(1, this.OBS.tex, this.pDiv, 'uObs');
    this.bindTex(2, this.S[this.curS].tex2, this.pDiv, 'uS2');
    this.bindTex(3, this.S[this.curS].tex, this.pDiv, 'uS1');
    r.fullscreen(this.DIV);

    // Residual volume error is already carried in rho. Recycling the old
    // potential as well would feed low-frequency pressure waves back into it.
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.P[this.curP].fbo);
    gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0, 0]);
    u = this.use(this.pJac, h);
    this.bindTex(1, this.DIV.tex, this.pJac, 'uDiv');
    for (var k = 0; k < iters; k++) {
      this.bindTex(0, this.P[this.curP].tex, this.pJac, 'uP');
      r.fullscreen(this.P[1 - this.curP]);
      this.curP = 1 - this.curP;
    }

    // subtract the gradient
    a = this.U[this.cur]; b = this.U[1 - this.cur];
    u = this.use(this.pGrad, h);
    this.bindTex(0, a.tex, this.pGrad, 'uU');
    this.bindTex(1, this.P[this.curP].tex, this.pGrad, 'uP');
    this.bindTex(2, this.OBS.tex, this.pGrad, 'uObs');
    r.fullscreen(b);
    this.cur = 1 - this.cur;

    // the scalars and the chemistry
    a = this.S[this.curS]; b = this.S[1 - this.curS];
    u = this.use(this.pFlux, h);
    this.bindTex(0, this.U[this.cur].tex, this.pFlux, 'uU');
    this.bindTex(1, a.tex, this.pFlux, 'uS1');
    this.bindTex(2, a.tex2, this.pFlux, 'uS2');
    this.bindTex(3, this.OBS.tex, this.pFlux, 'uObs');
    gl.uniform1i(u.uFirst, this.first);
    r.fullscreen(this.FLUX);

    u = this.use(this.pScal, h);
    this.bindTex(0, this.U[this.cur].tex, this.pScal, 'uU');
    this.bindTex(1, a.tex, this.pScal, 'uS1');
    this.bindTex(2, a.tex2, this.pScal, 'uS2');
    this.bindTex(3, this.OBS.tex, this.pScal, 'uObs');
    this.bindTex(4, this.SRC.tex, this.pScal, 'uSrc');
    this.bindTex(5, this.CURL.tex, this.pScal, 'uCurl');
    this.bindTex(6, this.FB.tex, this.pScal, 'uFB');
    this.bindTex(7, this.FLUX.tex, this.pScal, 'uFlux');
    gl.uniform1i(u.uFirst, this.first);
    this.first = false;
    gl.uniform1f(u.uSrcK, srcK);
    this.torchUniform(u);
    r.fullscreen(b);
    this.curS = 1 - this.curS;
  };

  /*
   * One frame of model time. liquid: the particles as drawn ({px, py, vx, vy, n, dp});
   * fire: the liquid side, whose vapour this takes.
   */
  Gas.prototype.step = function (dt, fire, liquid) {
    var gl = this.gl;
    this.poll();
    var fed = !!(fire && fire.nSrc > 0);
    if (fed || this.torch.on) { this.active = true; this.quiet = 0; }
    // a frame in which no model time passed leaves the vapour waiting for the next
    if (!this.active || !(dt > 0)) return;
    var src = fire ? fire.takeSources() : null;
    dt = Math.min(dt, 0.07);
    this.r.timer.begin('gas');
    gl.disable(gl.BLEND);
    this.obstacles(liquid);
    var hasSrc = this.sources(src);
    var nsub = Math.max(1, Math.min(13, Math.ceil(dt * 180 - 1e-6)));
    for (var s = 0; s < nsub; s++) this.substep(dt / nsub, hasSrc ? 1 / nsub : 0, 16);
    this.feedback();
    this.lastFed = fed;
    gl.bindVertexArray(null);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
  };

  Gas.prototype.feedback = function () {
    var gl = this.gl, u;
    u = this.use(this.pPrep);
    this.bindTex(0, this.S[this.curS].tex, this.pPrep, 'uS1');
    this.bindTex(1, this.OBS.tex, this.pPrep, 'uObs');
    this.bindTex(2, this.S[this.curS].tex2, this.pPrep, 'uS2');
    this.r.fullscreen(this.PREP);

    u = this.use(this.pFeed);
    this.bindTex(0, this.PREP.tex, this.pFeed, 'uPrep');
    this.bindTex(1, this.S[this.curS].tex, this.pFeed, 'uS1');
    this.bindTex(2, this.S[this.curS].tex2, this.pFeed, 'uS2');
    this.bindTex(3, this.U[this.cur].tex, this.pFeed, 'uU');
    this.bindTex(4, this.OBS.tex, this.pFeed, 'uObs');
    gl.uniform2f(u.uWorld, this.Wm, this.Hm);
    this.r.fullscreen(this.FB);

    // Keep GPU radiation current. CPU feedback can skip alternate frames and
    // must not overwrite an outstanding read.
    var slot = this.ring[0];
    if ((this.readFrame++ & 1) || slot.sync) return;
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, slot.buf);
    gl.readPixels(0, 0, this.fbW, this.fbH, gl.RGBA, gl.FLOAT, 0);
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null);
    slot.sync = gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE, 0);
  };

  /* Take the feedback once the GPU has finished it; never wait for it. */
  Gas.prototype.poll = function () {
    var gl = this.gl, s = this.ring[0], i;
    if (!s.sync) return;
    var st = gl.clientWaitSync(s.sync, 0, 0);     // a zero timeout: only asks
    if (st === gl.TIMEOUT_EXPIRED) return;
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, s.buf);
    gl.getBufferSubData(gl.PIXEL_PACK_BUFFER, 0, this.fbRaw);
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null);
    gl.deleteSync(s.sync); s.sync = null;
    this.fb = this.fbRaw;
    var W = this.fbW, a0 = this.ny / 2, vis = 0, power = 0, j;
    for (j = 0; j < this.fy; j++)
      for (i = 0; i < this.fx; i++) {
        var index = ((a0 + j) * W + i) * 4;
        vis = Math.max(vis, this.fbRaw[index + 3]);
        power += this.fbRaw[index + 4 * this.fx];
      }
    this.power = power; // kW/m in the last sampled gas substep
    this.maxVis = vis;
    // nothing left to see, nothing feeding it: go to sleep, and clean
    if (vis < 0.02 && !this.torch.on && !this.lastFed) {
      if (++this.quiet > 45) this.reset();
    } else this.quiet = 0;
  };

  Gas.prototype.visible = function () { return this.active; };

  /* The four cells around (gx, gy) of an nx × ny grid, and their bilinear weights. */
  Gas.prototype._lerp = function (gx, gy, nx, ny) {
    var o = this._lo || (this._lo = { i: [0, 0, 0, 0], j: [0, 0, 0, 0], w: [0, 0, 0, 0] });
    if (gx < 0) gx = 0; if (gx > nx - 1.001) gx = nx - 1.001;
    if (gy < 0) gy = 0; if (gy > ny - 1.001) gy = ny - 1.001;
    var i = gx | 0, j = gy | 0, tx = gx - i, ty = gy - j;
    o.i[0] = i; o.i[1] = i + 1; o.i[2] = i; o.i[3] = i + 1;
    o.j[0] = j; o.j[1] = j; o.j[2] = j + 1; o.j[3] = j + 1;
    o.w[0] = (1 - tx) * (1 - ty); o.w[1] = tx * (1 - ty); o.w[2] = (1 - tx) * ty; o.w[3] = tx * ty;
    return o;
  };

  /*
   * The gas next to a point of the liquid surface, for fire.js: the radiant flux on it
   * as q(n) = qIso + qDir·n, and the temperature, oxygen, fuel and speed of the gas.
   */
  Gas.prototype.sample = function (x, y, out) {
    var fb = this.fb;
    if (!fb || !this.active) {
      out.qIso = 0; out.qDirX = 0; out.qDirY = 0;
      out.T = T0; out.Yo = 0.233; out.Yf = 0; out.speed = 0;
      return out;
    }
    var W = this.fbW, k, a, b;
    // the radiation, 10 cm cells, below the gas rows
    var g = this._lerp(x / (this.dx * 4) - 0.5, y / (this.dx * 4) - 0.5, this.fx, this.fy);
    var qi = 0, qx = 0, qy = 0, ws = 0, th = 0, yo = 0, yf = 0, sp = 0, a0 = this.ny / 2;
    for (k = 0; k < 4; k++) {
      a = ((a0 + g.j[k]) * W + g.i[k]) * 4;
      qi += g.w[k] * fb[a]; qx += g.w[k] * fb[a + 1]; qy += g.w[k] * fb[a + 2];
    }
    // the gas, 5 cm cells, over the gas only
    g = this._lerp(x / (this.dx * 2) - 0.5, y / (this.dx * 2) - 0.5, this.nx / 2, this.ny / 2);
    for (k = 0; k < 4; k++) {
      b = (g.j[k] * W + g.i[k]) * 4;
      if (fb[b] < -500) continue;                 // no gas in that cell
      ws += g.w[k]; th += g.w[k] * fb[b]; yo += g.w[k] * fb[b + 1];
      yf += g.w[k] * fb[b + 2]; sp += g.w[k] * fb[b + 3];
    }
    out.qIso = qi; out.qDirX = qx; out.qDirY = qy;
    if (ws > 1e-6) {
      out.T = T0 + th / ws; out.Yo = yo / ws; out.Yf = yf / ws; out.speed = sp / ws;
    } else { out.T = T0; out.Yo = 0.233; out.Yf = 0; out.speed = 0; }
    return out;
  };

  /* B_G(T) of the camera's reference: a 1400 K flame shows at 2 in scene units. */
  function planckG(T) {
    var l = 0.55e-6;
    return 1.191e-16 / Math.pow(l, 5) / (Math.exp(0.014388 / (l * T)) - 1);
  }
  var EXPO = 2.0 / planckG(1400);

  Gas.prototype.fireUniforms = function (p, mode, srcTex) {
    var gl = this.gl, r = this.r;
    gl.disable(gl.BLEND);
    this.use(this.pView);
    this.bindTex(0, this.S[this.curS].tex, this.pView, 'uS1');
    this.bindTex(1, this.S[this.curS].tex2, this.pView, 'uS2');
    this.bindTex(2, this.OBS.tex, this.pView, 'uObs');
    r.fullscreen(this.VIEW);
    var u = this.use(this.pFire);
    this.bindTex(0, srcTex || this.VIEW.tex, this.pFire, 'uScene');
    this.bindTex(1, this.VIEW.tex, this.pFire, 'uA');
    this.bindTex(2, this.VIEW.tex2, this.pFire, 'uB');
    this.bindTex(3, r.fieldA.tex, this.pFire, 'uField');
    gl.uniform1f(u.uIso, r.iso);
    this.torchUniform(u);
    gl.uniform2f(u.uRes, r.W, r.H);
    gl.uniform2f(u.uWorld, this.Wm, this.Hm);
    gl.uniform1f(u.uPxPerM, r.pxPerM);
    gl.uniform1f(u.uDepth, p.tankDepth || 2.4);
    gl.uniform1f(u.uExpo, EXPO * (p.fireExposure || 1));
    gl.uniform1f(u.uHaze, p.haze === undefined ? 1 : p.haze);
    gl.uniform1f(u.uAmbient, mode ? 0.35 : 0.6 * (p.backLight || 1));
    gl.uniform1i(u.uMode, mode);
  };

  /* The pretty render: the scene in src, the fire composited over it into dst. */
  Gas.prototype.composite = function (srcTex, dst, p) {
    this.fireUniforms(p, 0, srcTex);
    this.r.fullscreen(dst);
  };

  /* The simple render: the fire blended straight onto the screen. */
  Gas.prototype.overlay = function (p) {
    var gl = this.gl;
    this.fireUniforms(p, 1);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE, gl.SRC_ALPHA);
    this.r.fullscreen(null);
    gl.disable(gl.BLEND);
  };

  return { Gas: Gas, C: C, planckG: planckG };
}));
