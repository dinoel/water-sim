/*
 * gas.js — the air above the liquid, on the GPU: where the vapour burns.
 *
 * The air is an incompressible flow on a 2.5 cm grid laid over the wall field, cell for
 * cell, with the top of the tank open. Every frame it is stepped like this:
 *
 *   obstacles   the walls (from the distance field) and the liquid (its particles
 *               splatted onto the grid, with their velocity: moving liquid pushes air);
 *   velocity    advected semi-Lagrangian; buoyancy from the density against the room's
 *               air — heat and steam make gas light, fuel vapour heavy — which is what
 *               drives a fire; vorticity confinement, which gives back the eddies the
 *               coarse grid smears out; the torch jet;
 *   pressure    the projection, with a source: gas that is heated expands, so the
 *               divergence is not zero but (1/T)·DT/Dt;
 *   scalars     in what is conserved — the density and the masses of fuel vapour,
 *               oxygen, soot and water vapour — advected with MacCormack (second order,
 *               falling back to the plain step where it would overshoot); the mixing of
 *               the eddies below the grid; the vapour the liquid gives off (fire.js);
 *               and the chemistry:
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
  if (typeof module === 'object' && module.exports) module.exports = factory(require('./render.js'));
  else root.WaterGas = factory(root.WaterRender);
}(typeof self !== 'undefined' ? self : this, function (WR) {
  'use strict';

  var U = WR.util;
  var SRC = 6;      // floats per source from fire.js: x, y, fuel kg, steam kg, E kJ/K, E·Ts
  var T0 = 293.15;
  var SIGMA = 5.670374e-8;

  /* The chemistry, olive oil in air. */
  var C = {
    HC: 37e6,          // J per kg of fuel burnt
    S_O2: 2.9,         // kg of oxygen per kg of fuel (C57H104O6 + 80 O2)
    CP: 1300,          // J/kg·K of hot combustion gas
    Y_SOOT: 0.08,      // of the fuel burnt, this much forms soot in the flame
    K_OX: 15,          // 1/s, soot burnout in hot air
    KGAS: 0.4,         // 1/m, Planck-mean absorption of CO2 + H2O at flame temperatures
    KFUEL: 3.0,        // 1/m per atm of fuel vapour: its C–H band at 3.4 µm, heptane-like
    IGN0: 900, IGN1: 1200,   // K, the reaction switches on across this range
    T_CRIT: 1350,            // K, the critical flame temperature: leaner does not burn
    // fuel cracking into soot where it is hot and short of air: k = A·exp(−E/T), 1/s;
    // one per second at 1600 K, five at 1800, nothing below ~1300
    K_PYR: 3.3e6, E_PYR: 24000,
    // 1/s and ×|vorticity|: how fast eddies below the grid mix fuel and air — for 2.5 cm
    // cells and the 0.3-1 m/s they stir at, 15-40 per second
    MIX0: 30, MIX1: 0.5,
    // m²/s: the eddies below the grid also carry fuel and air between cells; a
    // metre-sized fire stirs at 0.01-0.05. In hot gas only: cold air is near still.
    DIFF_T: 0.012,
    EPS: 6,            // vorticity confinement, 1/s
    /*
     * A 2D flow cannot do what turbulence does in 3D: break eddies up and burn their
     * energy off. Its energy climbs to the largest scale instead, and without a sink a
     * torch spun the whole tank up to 20 m/s in ten seconds. This drag is that sink, the
     * one fitted number here: at 0.7/s the plume over a 155 kW/m torch rises at 2-4 m/s,
     * where line-plume theory, 1.66·(g·Q/(ρ·cp·T0))^(1/3), puts it at 2.7.
     */
    DRAG: 0.7,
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
  const float MF = 0.1;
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
    return 1862.0 * (rho * s.w / 1800.0) * T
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

  /*
   * The vorticity, where it means something: in a cell whose four neighbours are all gas.
   * Next to a wall or the liquid the cell inside holds the obstacle's own velocity, and
   * the jump to it reads as a sheet of vorticity that confinement would then spin up —
   * a loop that pumped the air near the walls to 10 m/s with nothing burning. (w, valid)
   */
  var FS_CURL = HEAD + `
  uniform sampler2D uU, uObs;
  out vec4 o;
  bool gas(ivec2 c){
    return c.x >= 0 && c.y >= 1 && c.x < uN.x && c.y < uN.y && texelFetch(uObs, c, 0).z < 0.5;
  }
  vec2 Uf(ivec2 c){ return texelFetch(uU, c, 0).xy; }
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    if (!(gas(c) && gas(c + ivec2(1,0)) && gas(c - ivec2(1,0)) &&
          gas(c + ivec2(0,1)) && gas(c - ivec2(0,1)))) { o = vec4(0.0); return; }
    float w = (Uf(c + ivec2(1,0)).y - Uf(c - ivec2(1,0)).y
             - Uf(c + ivec2(0,1)).x + Uf(c - ivec2(0,1)).x) * 0.5 / uDx;
    o = vec4(w, 1.0, 0.0, 0.0);
  }`;

  var VEL_COMMON = `
  uniform sampler2D uU;
  vec2 Uc(ivec2 c){ c.y = max(c.y, 0); return texelFetch(uU, clamp(c, ivec2(0), uN - 1), 0).xy; }
  vec2 Ubil(vec2 p){
    vec2 q = p - 0.5; ivec2 i = ivec2(floor(q)); vec2 t = q - floor(q);
    return mix(mix(Uc(i), Uc(i + ivec2(1,0)), t.x), mix(Uc(i + ivec2(0,1)), Uc(i + ivec2(1,1)), t.x), t.y);
  }
  uniform sampler2D uCurl;
  vec2 Wc(ivec2 c){ return texelFetch(uCurl, clamp(c, ivec2(0), uN - 1), 0).xy; }`;

  var FS_VEL = HEAD + VEL_COMMON + `
  uniform sampler2D uS1, uS2, uObs;
  uniform vec4 uTorch;      // x, y, radius (cells), on
  uniform float uJetV, uEps, uDrag;
  out vec4 o;
  /*
   * No flow into a wall or the liquid faster than it moves. On this grid (velocities at
   * cell centres, a compact Laplacian) the projection only nears that, and a steady push
   * against the floor — the heavy vapour over a hot pool — leaked through it: the whole
   * room drifted down at 7 cm/s and the vapour went into the pool.
   */
  vec4 obsN(ivec2 n){
    if (n.y < 0) return vec4(0.0);                                       // the open top
    if (n.x < 0 || n.x >= uN.x || n.y >= uN.y) return vec4(0.0, 0.0, 1.0, 0.0);
    return texelFetch(uObs, n, 0);
  }
  vec2 noPen(ivec2 c, vec2 u){
    vec4 r = obsN(c + ivec2(1,0)), l = obsN(c - ivec2(1,0));
    vec4 b = obsN(c + ivec2(0,1)), t = obsN(c - ivec2(0,1));
    if (r.z > 0.5) u.x = min(u.x, r.x);
    if (l.z > 0.5) u.x = max(u.x, l.x);
    if (b.z > 0.5) u.y = min(u.y, b.y);
    if (t.z > 0.5) u.y = max(u.y, t.y);
    return u;
  }
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    vec4 ob = texelFetch(uObs, c, 0);
    if (ob.z > 0.5) { o = vec4(ob.xy, 0.0, 0.0); return; }
    vec2 x = vec2(c) + 0.5;
    vec2 u = Ubil(x - texelFetch(uU, c, 0).xy * (uDt / uDx));
    /*
     * Buoyancy, physics y pointing down. The density against the room's air: heat makes
     * gas light, and so does steam (18 g/mol against 29), while the fuel vapour (100) is
     * heavy and settles. Light gas rises at g·(1 − ρ/ρ0), heavy sinks at g·(ρ/ρ0 − 1)·ρ0/ρ:
     * neither can outrun g, which a parcel cannot do in the fluid around it.
     */
    vec4 s1 = texelFetch(uS1, c, 0);
    float yw = texelFetch(uS2, c, 0).x;
    float R = T0 / (s1.x + T0) * (1.0 + 0.6111 * YHUM) / (1.0 - (1.0 - 0.029 / MF) * s1.y + 0.6111 * yw);
    vec2 acc = vec2(0.0, -9.81 * (R < 1.0 ? 1.0 - R : (1.0 - R) / R));
    // vorticity confinement: spin up the eddies the grid smears out, in open gas only
    vec2 w = Wc(c), wr = Wc(c + ivec2(1,0)), wl = Wc(c - ivec2(1,0));
    vec2 wb = Wc(c + ivec2(0,1)), wt = Wc(c - ivec2(0,1));
    if (w.y * wr.y * wl.y * wb.y * wt.y > 0.5) {
      vec2 g = vec2(abs(wr.x) - abs(wl.x), abs(wb.x) - abs(wt.x));
      float gn = length(g);
      if (gn > 1e-4) { vec2 n = g / gn; acc += uEps * uDx * w.x * vec2(n.y, -n.x); }
    }
    u += acc * uDt;
    u *= exp(-uDrag * uDt);
    if (uTorch.w > 0.5) {
      float wj = 1.0 - smoothstep(0.6 * uTorch.z, uTorch.z, length(x - uTorch.xy));
      u = mix(u, vec2(0.0, uJetV), wj);
    }
    o = vec4(noPen(c, u), 0.0, 0.0);
  }`;

  /* velocity next to a cell: walls and liquid move with their own, the open top copies */
  var DIV_COMMON = `
  uniform sampler2D uObs;
  vec2 Uo(ivec2 c){
    if (c.x < 0 || c.x >= uN.x || c.y >= uN.y) return vec2(0.0);
    if (c.y < 0) return texelFetch(uU, ivec2(c.x, 0), 0).xy;
    vec4 ob = texelFetch(uObs, c, 0);
    return ob.z > 0.5 ? ob.xy : texelFetch(uU, c, 0).xy;
  }`;

  var FS_DIV = HEAD + `
  uniform sampler2D uU, uS2;
  ` + DIV_COMMON + `
  out vec4 o;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    if (texelFetch(uObs, c, 0).z > 0.5) { o = vec4(0.0, 1.0, 0.0, 0.0); return; }
    float div = (Uo(c + ivec2(1,0)).x - Uo(c - ivec2(1,0)).x
               + Uo(c + ivec2(0,1)).y - Uo(c - ivec2(0,1)).y) * 0.5 / uDx;
    o = vec4(div - texelFetch(uS2, c, 0).z, 0.0, 0.0, 0.0);
  }`;

  /* p is a velocity potential (m²/s): u −= ∇p. (p, solid) per cell. */
  var P_COMMON = `
  uniform sampler2D uP;
  float Pn(ivec2 n, float pc){
    if (n.y < 0) return 0.0;                                   // the open top
    if (n.x < 0 || n.x >= uN.x || n.y >= uN.y) return pc;     // the edges are walls
    vec2 q = texelFetch(uP, n, 0).xy;
    return q.y > 0.5 ? pc : q.x;
  }`;

  var FS_JAC = HEAD + P_COMMON + `
  uniform sampler2D uDiv;
  out vec4 o;
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    vec2 b = texelFetch(uDiv, c, 0).xy;
    if (b.y > 0.5) { o = vec4(0.0, 1.0, 0.0, 0.0); return; }
    float pc = texelFetch(uP, c, 0).x;
    float s = Pn(c + ivec2(1,0), pc) + Pn(c - ivec2(1,0), pc)
            + Pn(c + ivec2(0,1), pc) + Pn(c - ivec2(0,1), pc);
    o = vec4((s - b.x * uDx * uDx) * 0.25, 0.0, 0.0, 0.0);
  }`;

  var FS_GRAD = HEAD + P_COMMON + `
  uniform sampler2D uU, uObs;
  out vec4 o;
  /*
   * No flow into a wall or the liquid faster than it moves. On this grid (velocities at
   * cell centres, a compact Laplacian) the projection only nears that, and a steady push
   * against the floor — the heavy vapour over a hot pool — leaked through it: the whole
   * room drifted down at 7 cm/s and the vapour went into the pool.
   */
  vec4 obsN(ivec2 n){
    if (n.y < 0) return vec4(0.0);                                       // the open top
    if (n.x < 0 || n.x >= uN.x || n.y >= uN.y) return vec4(0.0, 0.0, 1.0, 0.0);
    return texelFetch(uObs, n, 0);
  }
  vec2 noPen(ivec2 c, vec2 u){
    vec4 r = obsN(c + ivec2(1,0)), l = obsN(c - ivec2(1,0));
    vec4 b = obsN(c + ivec2(0,1)), t = obsN(c - ivec2(0,1));
    if (r.z > 0.5) u.x = min(u.x, r.x);
    if (l.z > 0.5) u.x = max(u.x, l.x);
    if (b.z > 0.5) u.y = min(u.y, b.y);
    if (t.z > 0.5) u.y = max(u.y, t.y);
    return u;
  }
  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    vec4 ob = texelFetch(uObs, c, 0);
    if (ob.z > 0.5) { o = vec4(ob.xy, 0.0, 0.0); return; }
    float pc = texelFetch(uP, c, 0).x;
    vec2 g = vec2(Pn(c + ivec2(1,0), pc) - Pn(c - ivec2(1,0), pc),
                  Pn(c + ivec2(0,1), pc) - Pn(c - ivec2(0,1), pc)) * 0.5 / uDx;
    o = vec4(noPen(c, texelFetch(uU, c, 0).xy - g), 0.0, 0.0);
  }`;

  /*
   * S1 = (T − T0, fuel, oxygen, soot), mass fractions; S2 = (water vapour, heat release
   * W/m³, dilatation 1/s, —).
   */
  var FS_SCAL = HEAD + VEL_COMMON + `
  uniform sampler2D uS1, uS2, uObs, uSrc, uFB;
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
  const float Y_SOOT = ${f(C.Y_SOOT)}, K_OX = ${f(C.K_OX)}, KGAS = ${f(C.KGAS)};
  const float IGN0 = ${f(C.IGN0)}, IGN1 = ${f(C.IGN1)}, MIX0 = ${f(C.MIX0)}, MIX1 = ${f(C.MIX1)};
  const float YCAP = 0.6, DIFF_T = ${f(C.DIFF_T)};
  const float T_CRIT = ${f(C.T_CRIT)}, K_PYR = ${f(C.K_PYR)}, E_PYR = ${f(C.E_PYR)};
  const vec4 JET = vec4(${f(C.JET_T - T0)}, 0.0, ${f(C.JET_YO)}, 0.0);

  vec4 S1(ivec2 c){ if (c.y < 0) return AMB1; return texelFetch(uS1, clamp(c, ivec2(0), uN - 1), 0); }
  float W(ivec2 c){ if (c.y < 0) return YHUM; return texelFetch(uS2, clamp(c, ivec2(0), uN - 1), 0).x; }
  bool solid(ivec2 c){
    if (c.y < 0) return false;
    if (c.x < 0 || c.x >= uN.x || c.y >= uN.y) return true;
    return texelFetch(uObs, c, 0).z > 0.5;
  }
  /*
   * The gas in a cell as what is conserved: density and the partial densities of fuel,
   * oxygen and soot, (ρ, ρYf, ρYo, ρYs), and of water vapour, ρYw. Advected in these
   * and turned back, the temperature comes out of the moles in the cell — it is what
   * the volume holds at one atmosphere.
   */
  vec4 toQ(vec4 s, float yw, out float qw){
    float r = rhoOf(s.x + T0, s.y, yw);
    qw = r * yw;
    return r * vec4(1.0, s.yzw);
  }
  vec4 fromQ(vec4 q, float qw, out float yw){
    float r = max(q.x, 1e-6);
    yw = qw / r;
    float n = q.y / MF + qw / 0.018 + max(q.x - q.y - qw, 0.0) / 0.029;   // ∝ moles
    return vec4(12187.0 / max(n, 1e-6) - T0, q.yzw / r);
  }

  /* what the liquid gave a gas cell, with its share of sources that landed in the
     liquid beside it */
  vec4 gathered(ivec2 p){
    vec4 sm = texelFetch(uSrc, p, 0);
    for (int k = 0; k < 4; k++) {
      ivec2 nb = p + N4[k];
      if (nb.y < 0 || nb.x < 0 || nb.x >= uN.x || nb.y >= uN.y || !solid(nb)) continue;
      vec4 mn = texelFetch(uSrc, nb, 0);
      if (mn == vec4(0.0)) continue;
      float g = 0.0;
      for (int l = 0; l < 4; l++) if (!solid(nb + N4[l])) g += 1.0;
      sm += mn / max(g, 1.0);
    }
    return sm;
  }
  /* of m kg/m³ of fuel, what a cell at yf (density r) cannot take below YCAP */
  float spill(float m, float yf, float r){
    float room = max(YCAP - yf, 0.0) / (1.0 - YCAP) * r;
    return max(m - room, 0.0);
  }

  void main(){
    ivec2 c = ivec2(gl_FragCoord.xy);
    if (solid(c)) {
      // Inside a wall or the liquid: hold the average of the gas around it, so that
      // sampling next to a surface does not drag in what was here before.
      vec4 s = vec4(0.0); float w = 0.0, n = 0.0;
      for (int k = 0; k < 4; k++) {
        ivec2 q = c + N4[k];
        if (!solid(q)) { s += S1(q); w += W(q); n += 1.0; }
      }
      o1 = n > 0.0 ? s / n : AMB1;
      o2 = vec4(n > 0.0 ? w / n : YHUM, 0.0, 0.0, 0.0);
      return;
    }

    /*
     * ---- MacCormack advection, S1 and the water vapour together ----
     * In what is conserved (toQ). Interpolating between cells mixes their gas, and gas
     * mixes by mass: oil vapour (37 kg/m³ cold) beside air (1.2) makes a mixture that is
     * nearly all vapour by mass, and hot gas beside cold a mixture near the cold, which
     * holds more of it — 300 K and 1500 K in equal volumes give 500 K, not 900. Done in
     * mass fractions and temperature, mixing made heat and lost most of the vapour put
     * into still air, and the correction, sharpening temperature, made mass.
     */
    vec2 x = vec2(c) + 0.5;
    vec2 u = texelFetch(uU, c, 0).xy * (uDt / uDx);
    vec2 q = x - u - 0.5; ivec2 i = ivec2(floor(q)); vec2 t = q - floor(q);
    ivec2 i0 = i; vec2 t0 = t;
    float wa, wb, wc, wd;
    vec4 a = toQ(S1(i), W(i), wa), b = toQ(S1(i + ivec2(1,0)), W(i + ivec2(1,0)), wb);
    vec4 cc = toQ(S1(i + ivec2(0,1)), W(i + ivec2(0,1)), wc), d = toQ(S1(i + ivec2(1,1)), W(i + ivec2(1,1)), wd);
    vec4 fwd = mix(mix(a, b, t.x), mix(cc, d, t.x), t.y);
    float wf = mix(mix(wa, wb, t.x), mix(wc, wd, t.x), t.y);
    vec4 lo = min(min(a, b), min(cc, d)), hi = max(max(a, b), max(cc, d));
    float wlo = min(min(wa, wb), min(wc, wd)), whi = max(max(wa, wb), max(wc, wd));
    // carry the forward result back again; half the round-trip error is the correction
    vec2 y = x + u;
    q = y - Ubil(y) * (uDt / uDx) - 0.5; i = ivec2(floor(q)); t = q - floor(q);
    float w0, w1, w2, w3, wme;
    vec4 b0 = toQ(S1(i), W(i), w0), b1 = toQ(S1(i + ivec2(1,0)), W(i + ivec2(1,0)), w1);
    vec4 b2 = toQ(S1(i + ivec2(0,1)), W(i + ivec2(0,1)), w2), b3 = toQ(S1(i + ivec2(1,1)), W(i + ivec2(1,1)), w3);
    vec4 back = mix(mix(b0, b1, t.x), mix(b2, b3, t.x), t.y);
    float wback = mix(mix(w0, w1, t.x), mix(w2, w3, t.x), t.y);
    vec4 me = toQ(S1(c), W(c), wme);
    // Against a wall or the liquid the cells there hold only a copy of the gas beside
    // them, and the correction, fed with it, made mass: there the plain step is used.
    bool wall = solid(i0) || solid(i0 + ivec2(1,0)) || solid(i0 + ivec2(0,1)) ||
                solid(i0 + ivec2(1,1)) || solid(i) || solid(i + ivec2(1,0)) ||
                solid(i + ivec2(0,1)) || solid(i + ivec2(1,1));
    float k2 = wall ? 0.0 : 0.5;
    vec4 Qm = clamp(fwd + k2 * (me - back), lo, hi);
    float Qwm = clamp(wf + k2 * (wme - wback), wlo, whi);
    /*
     * The clamp bounds each conserved part, not their ratios: a density from one corner
     * and a fuel mass from another gave mass fractions of 2 in a plume. Where the result
     * leaves the corners' range of mass fractions the plain step stands: its fractions
     * are a mass-weighted mean of theirs, so it cannot.
     */
    vec4 ya = vec4(a.yzw, wa) / a.x, yb = vec4(b.yzw, wb) / b.x;
    vec4 yc = vec4(cc.yzw, wc) / cc.x, yd = vec4(d.yzw, wd) / d.x;
    vec4 ym = vec4(Qm.yzw, Qwm) / max(Qm.x, 1e-6);
    if (any(lessThan(ym, min(min(ya, yb), min(yc, yd)) - 1e-4)) ||
        any(greaterThan(ym, max(max(ya, yb), max(yc, yd)) + 1e-4))) { Qm = fwd; Qwm = wf; }
    float yw;
    vec4 s = fromQ(Qm, Qwm, yw);
    /*
     * Mixing below the grid: in hot gas the eddies smaller than a cell carry fuel and
     * air across the flame sheet, ρ·D_t·∇Y through each face. Without it the sheet was
     * one cell thick and vapour slipped through it into the cold air, where it fogged.
     * Fuel and oxygen only: the heat a flame cell would lose to the cold cells beside it
     * the same way quenched the sheet faster than it burnt. Against the cell as it was
     * just carried to: against what it held before, it took the same fuel twice — once
     * carried in, once mixed in — and came to mass fractions of 4.
     */
    float rc = rhoOf(s.x + T0, s.y, yw), Th = s.x + T0;
    vec2 dY = vec2(0.0);
    for (int k = 0; k < 4; k++) {
      ivec2 nq = c + N4[k];
      if (solid(nq)) continue;
      vec4 sn = S1(nq);
      dY += min(rhoOf(sn.x + T0, sn.y, W(nq)), rc) / rc * (sn.yz - s.yz);
      Th = max(Th, sn.x + T0);
    }
    // at most a fifth from each side: a weighted mean, never past what is around it
    float kd = min(DIFF_T * smoothstep(600.0, 1300.0, Th) * uDt / (uDx * uDx), 0.2);
    s.yz = max(s.yz + kd * dY, 0.0);
    // the torch's premixed flame: carried, and gone in ~15 ms (its blue inner cone)
    float cone = mix(mix(texelFetch(uS2, clamp(i0, ivec2(0), uN - 1), 0).w,
                         texelFetch(uS2, clamp(i0 + ivec2(1,0), ivec2(0), uN - 1), 0).w, t0.x),
                     mix(texelFetch(uS2, clamp(i0 + ivec2(0,1), ivec2(0), uN - 1), 0).w,
                         texelFetch(uS2, clamp(i0 + ivec2(1,1), ivec2(0), uN - 1), 0).w, t0.x), t0.y);
    cone *= exp(-uDt / 0.015);

    float T = s.x + T0;
    float rho = rhoOf(T, s.y, yw);
    float D = 0.0;

    // ---- the vapour the liquid gives off (kg/m³ this frame) ----
    if (uSrcK > 0.0) {
      vec4 sm = gathered(c) * uSrcK;
      /*
       * Over a pool near its boiling point the vapour is pure only in a layer a few
       * millimetres thick; a 2.5 cm cell holds it mixed with the air the flame draws in.
       * A cell takes fuel up to YCAP, and what it cannot take rises into the cell above —
       * without that the cell on the surface filled with pure vapour, which no more
       * vapour can enrich, and four fifths of what a burning pool gave off was lost.
       */
      sm.x -= spill(sm.x, s.y, rho);
      ivec2 dn = c + ivec2(0, 1);
      if (dn.y < uN.y && !solid(dn)) {
        vec4 sd = S1(dn);
        sm.x += spill(gathered(dn).x * uSrcK, sd.y, rhoOf(sd.x + T0, sd.y, W(dn)));
      }
      // what condenses back onto the liquid cannot be more than the cell holds
      vec2 m = max(sm.xy, -vec2(s.y, yw) * rho);
      vec2 dy = m / rho;                    // kg per kg of the gas in the cell
      float k = 1.0 / (1.0 + dy.x + dy.y);
      s.yzw = vec3(s.y + dy.x, s.z, s.w) * k;
      yw = (yw + dy.y) * k;
      // the heat exchanged with the surface, settled implicitly against this cell; gas
      // it warms expands and gas it cools shrinks, like any other
      if (sm.z > 0.0) {
        float E = sm.z * 1000.0, Cv = rhoOf(s.x + T0, s.y, yw) * CP, th1 = s.x;
        s.x = (Cv * s.x + E * (sm.w / sm.z - T0)) / (Cv + E);
        D += (s.x - th1) / ((s.x + T0) * uDt);
      }
      // the vapour takes room: at the cell's temperature, the fuel weighs MF kg/mol and
      // water 0.018
      D += (m.x * T / (101325.0 * MF / 8.314) + m.y * T / (101325.0 * 0.018 / 8.314)) / uDt;
    }

    /*
     * ---- combustion ----
     * Two conditions, as fire codes put them. Heat: the cell, or one beside it, must be
     * hot enough to light the mixture. A flame front is far thinner than a cell, so a
     * cell touching a burning one holds it — without that, the products rose off a pool
     * faster than mixing could heat the vapour under them, and every flame lifted off and
     * died. Cold vapour still needs a flame or the torch to light it. Fuel: what the
     * cell can burn must be able to keep a flame at T_CRIT; below that the mixture is
     * too lean — for heavy hydrocarbons that is ~45 g/m³ of vapour, the lower limit.
     */
    float wcur = abs(Wc(c).x);
    float Tn = T;
    for (int k = 0; k < 4; k++) {
      ivec2 nq = c + N4[k];
      if (!solid(nq)) Tn = max(Tn, S1(nq).x + T0);
    }
    float burn = max(0.0, min(s.y, s.z / S_O2));
    float gate = smoothstep(IGN0, IGN1, Tn)
               * smoothstep(T_CRIT - 50.0, T_CRIT + 50.0, T + burn * HC / CP);
    float dyf = burn * (1.0 - exp(-(MIX0 + MIX1 * wcur) * gate * uDt));
    s.y -= dyf; s.z -= S_O2 * dyf;
    float dT = dyf * HC / CP;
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
    rho = rhoOf(T, s.y, yw);
    float kap = kapOf(T, rho, s, yw);
    float T2 = T * T;
    float net = kap * (4.0 * SIGMA * (T2 * T2 - T04) - Gex(x));      // W/m³
    float th0 = s.x;
    if (net > 0.0 && s.x > 0.5) s.x *= exp(-net / (rho * CP * s.x) * uDt);
    else if (net < 0.0) s.x += min(-net * uDt / (rho * CP), 50.0);
    float dTr = s.x - th0;

    // ---- the torch: the products of a propane flame, blown out of the nozzle ----
    if (uTorch.w > 0.5) {
      float wj = 1.0 - smoothstep(0.6 * uTorch.z, uTorch.z, length(x - uTorch.xy));
      s = mix(s, JET, wj);
      cone = max(cone, wj);
      D += wj * 0.6 * uJetV / (uTorch.z * uDx);
    }
    // gas that is heated expands: div u = (1/T) DT/Dt
    D += (dT + dTr) / ((s.x + T0) * uDt);
    o1 = s;
    o2 = vec4(yw, dyf * HC * rho / uDt, D, cone);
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
      float T = v.x + T0, rho = rhoOf(T, v.y, yw);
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
   * normal n — and how much there is to see there, for the sleep test.
   *
   * Rays: a 2D slice of a fire that runs on along the depth, so radiance depends on the
   * direction in the plane only, and q(n) = (π/2)∫ I(φ) max(0, cos(φ − φn)) dφ — the
   * clamped cosine to first order, which is exact for both an isotropic field and a
   * half-space. A ray that starts inside the liquid is let through until it comes out:
   * a cell centre can lie a few cm under the surface whose flux it stands for.
   */
  var FS_FEED = HEAD + `
  uniform sampler2D uPrep, uS1, uS2, uU, uObs;
  uniform vec2 uWorld;
  out vec4 o;
  const int ND = 16;
  void main(){
    ivec2 f0 = ivec2(gl_FragCoord.xy);
    int rowsB = uN.y / 2;
    if (f0.y >= rowsB) {
      ivec2 fc = ivec2(f0.x, f0.y - rowsB);
      if (fc.x >= uN.x / 4) { o = vec4(0.0); return; }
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
        acc += vec4(v.x, v.z, v.y, length(texelFetch(uU, c, 0).xy));
        n += 1.0;
      }
      o = n > 0.0 ? acc / n : vec4(-1000.0, YO2, 0.0, 0.0);
    }
  }`;

  /*
   * What the camera sees through the tank: the slice of fire runs on through the
   * depth of the tank, and the light of each pixel is what that column emits and lets
   * through. Soot glows as a grey-ish body, κλ = 7·fv/λ, at the Planck radiance of its
   * temperature, three wavelengths for the three channels; that alone gives the colours
   * of a fire — dull red at 1000 K, orange, yellow, nearly white at 1600 — and the
   * camera's exposure is set to a 1400 K flame. The reaction zone itself glows faint
   * blue (CH* and C2*), visible only where there is no soot to outshine it. Cold soot is
   * the smoke: it swallows the light behind it. The hot air bends the light behind it
   * (∇n with n − 1 = 2.9e-4·T0/T) — the shimmer over a fire. Water vapour that cools below
   * saturation condenses into a white mist.
   */
  var FS_FIRE = `#version 300 es
  precision highp float;
  uniform sampler2D uScene, uS1, uS2;
  uniform vec2 uRes, uWorld, uCell;
  uniform float uPxPerM, uDepth, uExpo, uGlow, uHaze, uAmbient;
  uniform int uMode;      // 0: over the scene; 1: an overlay, premultiplied
  out vec4 o;
  const float T0 = ${f(T0)};
  /*
   * The density of the gas, kg/m³: an ideal mixture at one atmosphere. The fuel in the
   * gas is what oil gives off at 400 °C, where it decomposes: fatty acids, acrolein,
   * alkenes — about the weight of heptane, 0.1 kg/mol (fire codes burn heavy fuels as
   * such a surrogate). Counted as air, a cell rich in it lost most of its fuel; counted
   * as whole oil molecules (0.885), a single cell of it lay on the pool like a liquid.
   */
  const float MF = 0.1;
  float rhoOf(float T, float yf, float yw){
    return 12187.0 / (T * (yf / MF + yw / 0.018 + max(1.0 - yf - yw, 0.0) / 0.029));
  }
  const vec3 LAM = vec3(0.610e-6, 0.550e-6, 0.465e-6);
  vec3 planck(float T){
    vec3 x = 0.014388 / (LAM * T);
    vec3 l5 = LAM * LAM * LAM * LAM * LAM;
    return 1.191e-16 / l5 / (exp(min(x, vec3(80.0))) - 1.0);
  }
  void main(){
    vec2 fr = gl_FragCoord.xy;
    vec2 g = vec2(fr.x, uRes.y - fr.y) / uPxPerM / uWorld;     // y down, like the grid
    vec4 s1 = texture(uS1, g);
    vec4 s2 = texture(uS2, g);
    float T = s1.x + T0;
    float rho = rhoOf(T, max(s1.y, 0.0), max(s2.x, 0.0));
    float fv = max(s1.w, 0.0) * rho / 1800.0;
    vec3 tr = exp(-7.0 * fv / LAM * uDepth);
    vec3 em = planck(T) * (1.0 - tr) * uExpo;
    em += vec3(0.25, 0.45, 1.0) * s2.y * uDepth * uGlow;
    // the torch's own cone: a clean propane flame shows only this blue
    em += vec3(0.35, 0.55, 1.6) * s2.w * s2.w * 1.4;

    // steam: what the air at T cannot hold condenses (10 µm droplets: β = 150·LWC)
    float X = exp(-4890.0 * (1.0 / T - 1.0 / 373.15));
    X = min(X, 0.999);
    float ysat = X * 0.018 / (X * 0.018 + (1.0 - X) * 0.029);
    float mist = max(s2.x - ysat, 0.0) * rho;
    float tm = exp(-150.0 * mist * uDepth);

    // Fuel vapour that has cooled below its dew point (the same vapour pressure curve
    // as the liquid's): the grey smoke over oil heated past its smoke point. Most of
    // what a hot pool gives off has cracked into light gases that stay gas; the tars,
    // a tenth of it, condense — sub-micron droplets, ~4 m² of shadow per gram.
    float Xo = min(exp(-31700.0 * (1.0 / T - 1.0 / 673.0)), 0.999);
    float yfs = Xo * MF / (Xo * MF + (1.0 - Xo) * 0.029);
    float ta = exp(-400.0 * max(s1.y - yfs, 0.0) * rho * uDepth);

    // smoke scatters a fifth of the light that falls on it, mist and oil fog most of it
    vec3 lit = em + ((1.0 - tr) * 0.2 * uAmbient * tm + (1.0 - tm) * uAmbient * 0.9) * ta
             + (1.0 - ta) * uAmbient * vec3(0.55, 0.56, 0.60);
    vec3 keep = tr * tm * ta;
    if (uMode == 1) {
      lit = 1.0 - exp(-lit);
      o = vec4(lit, dot(keep, vec3(0.3, 0.5, 0.2)));
      return;
    }
    vec2 e = uCell;
    float il = 1.0 / (texture(uS1, g - vec2(e.x, 0.0)).x + T0);
    float ir = 1.0 / (texture(uS1, g + vec2(e.x, 0.0)).x + T0);
    float it = 1.0 / (texture(uS1, g - vec2(0.0, e.y)).x + T0);
    float ib = 1.0 / (texture(uS1, g + vec2(0.0, e.y)).x + T0);
    vec2 grad = vec2(ir - il, ib - it) / (2.0 * e * uWorld);   // 1/(K·m)
    vec2 off = 2.9e-4 * T0 * grad * uDepth * uHaze * uPxPerM;   // px, y down
    vec3 bg = texture(uScene, (fr + vec2(off.x, -off.y)) / uRes).rgb;
    o = vec4(bg * keep + lit, 1.0);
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

    var lin = !!gl.getExtension('OES_texture_float_linear');
    var SF = lin ? gl.RGBA32F : gl.RGBA16F, ST = lin ? gl.FLOAT : gl.HALF_FLOAT;
    var mk = U.makeTarget, N = gl.NEAREST, L = gl.LINEAR;
    this.U = [mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N), mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N)];
    this.P = [mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N), mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N)];
    this.S = [mk(gl, nx, ny, SF, gl.RGBA, ST, L, { extra: 1 }), mk(gl, nx, ny, SF, gl.RGBA, ST, L, { extra: 1 })];
    this.DIV = mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N);
    this.CURL = mk(gl, nx, ny, gl.RG32F, gl.RG, gl.FLOAT, N);
    this.OBS = mk(gl, nx, ny, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, N);
    this.LIQ = mk(gl, nx, ny, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, N);
    this.SRC = mk(gl, nx, ny, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, N);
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
    this.pScal = P(gl, VS, FS_SCAL, 'gas scalars');
    this.pPrep = P(gl, VS, FS_PREP, 'gas radiation');
    this.pFeed = P(gl, VS, FS_FEED, 'gas feedback');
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
      gl.clearBufferfv(gl.COLOR, 1, [0.0073, 0, 0, 0]);
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.FB.fbo);
    gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0, 0]);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    for (i = 0; i < this.ring.length; i++) {
      if (this.ring[i].sync) { gl.deleteSync(this.ring[i].sync); this.ring[i].sync = null; }
      this.ring[i].seen = false;
    }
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
    gl.uniform1f(u.uJetV, C.JET_V);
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
    r.fullscreen(this.DIV);

    // pressure, warm-started from the last step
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
    u = this.use(this.pScal, h);
    this.bindTex(0, this.U[this.cur].tex, this.pScal, 'uU');
    this.bindTex(1, a.tex, this.pScal, 'uS1');
    this.bindTex(2, a.tex2, this.pScal, 'uS2');
    this.bindTex(3, this.OBS.tex, this.pScal, 'uObs');
    this.bindTex(4, this.SRC.tex, this.pScal, 'uSrc');
    this.bindTex(5, this.CURL.tex, this.pScal, 'uCurl');
    this.bindTex(6, this.FB.tex, this.pScal, 'uFB');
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
    var nsub = Math.max(1, Math.min(4, Math.ceil(dt * 120 - 1e-6)));
    for (var s = 0; s < nsub; s++) this.substep(dt / nsub, hasSrc ? 1 / nsub : 0, 30);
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

    // one readback in flight at a time: the next waits until this one is read
    var slot = this.ring[0];
    if (slot.sync) return;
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
    var W = this.fbW, a0 = this.ny / 2, vis = 0, j;
    for (j = 0; j < this.fy; j++)
      for (i = 0; i < this.fx; i++) vis = Math.max(vis, this.fbRaw[((a0 + j) * W + i) * 4 + 3]);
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

  Gas.prototype.fireUniforms = function (u, p, mode) {
    var gl = this.gl, r = this.r;
    gl.uniform2f(u.uRes, r.W, r.H);
    gl.uniform2f(u.uWorld, this.Wm, this.Hm);
    gl.uniform2f(u.uCell, 1 / this.nx, 1 / this.ny);
    gl.uniform1f(u.uPxPerM, r.pxPerM);
    gl.uniform1f(u.uDepth, p.tankDepth || 2.4);
    gl.uniform1f(u.uExpo, EXPO * (p.fireExposure || 1));
    gl.uniform1f(u.uGlow, 6e-8);
    gl.uniform1f(u.uHaze, p.haze === undefined ? 1 : p.haze);
    gl.uniform1f(u.uAmbient, mode ? 0.35 : 0.6 * (p.backLight || 1));
    gl.uniform1i(u.uMode, mode);
  };

  /* The pretty render: the scene in src, the fire composited over it into dst. */
  Gas.prototype.composite = function (srcTex, dst, p) {
    var gl = this.gl, u = this.use(this.pFire);
    this.bindTex(0, srcTex, this.pFire, 'uScene');
    this.bindTex(1, this.S[this.curS].tex, this.pFire, 'uS1');
    this.bindTex(2, this.S[this.curS].tex2, this.pFire, 'uS2');
    this.fireUniforms(u, p, 0);
    gl.disable(gl.BLEND);
    this.r.fullscreen(dst);
  };

  /* The simple render: the fire blended straight onto the screen. */
  Gas.prototype.overlay = function (p) {
    var gl = this.gl, u = this.use(this.pFire);
    this.bindTex(1, this.S[this.curS].tex, this.pFire, 'uS1');
    this.bindTex(2, this.S[this.curS].tex2, this.pFire, 'uS2');
    this.bindTex(0, this.S[this.curS].tex2, this.pFire, 'uScene');   // not read
    this.fireUniforms(u, p, 1);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE, gl.SRC_ALPHA);
    this.r.fullscreen(null);
    gl.disable(gl.BLEND);
  };

  return { Gas: Gas, C: C, planckG: planckG };
}));
