/*
 * render.js — the on-screen render of the water in WebGL2.
 *
 * Particles are not drawn as little circles. Instead:
 *   1) the scene: background + walls, shaded straight from the SDF (the same texture
 *      the physics uses), with procedural stone;
 *   2) splat: every particle is smeared with a gaussian into a float buffer.
 *      R is the density, GB the velocity, A the foaminess;
 *   3) separable blur of the field: it smooths out the discreteness of the particles
 *      (jitter of 20% of dp under it disappears);
 *   4) the "how much water is above" pass: for depth darkening after Beer-Lambert;
 *   5) the composite: the isolevel gives the coverage, the pseudo-height H = sqrt(D - T)
 *      gives the normal (steep at the rim, facing the viewer in the body), then
 *      refraction of the background along the normal, absorption by the spectrum of
 *      water, Fresnel reflection of the sky, the highlight and the foam;
 *   6) spray, foam and bubbles — as sprites on top.
 *
 * The absorption is given by the real coefficients of water (1/m): red dies out
 * about 20 times faster than blue — hence the turquoise at depth with no tinting at all.
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else root.WaterRender = factory();
}(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  /* ------------------------------------------------------------------ */
  /*
   * The splat constants. They live here rather than in the shader text and are
   * substituted into it — so that the "is the jet visible" check in node computes
   * exactly what the GPU draws, and the two do not drift apart under edits.
   */
  var SPLAT_K = 4.5;                        // steepness of the gaussian
  var SPLAT_EDGE = Math.exp(-SPLAT_K);      // subtracted so the blob ends at the rim
  var STRETCH_CAP = 3.0;                    // the ceiling on stretching by velocity
  var STRETCH_MIN = 1.5;                    // m/s, below which we do not stretch at all
  var ISO_FRAC = 0.5;                       // isolevel = half the packing density
  var COVER_LO = 0.65, COVER_HI = 1.15;     // the bounds of the coverage transition
  /*
   * The density field is splatted and blurred at half the screen resolution. It was
   * the bulk of the frame: every particle is a blob 53 px across, blended into two
   * half-float targets — 11 million read-modify-writes at 5 400 particles, 2.5 of the
   * 5.2 ms of a frame on an Iris Xe, and the blur read it all again for another 1.1.
   * At half resolution both are a quarter of the pixels. Nothing is lost that is there:
   * the blob is a gaussian of σ = R/3 (9 px at medium quality, 7 at high) and the blur
   * adds 2 more, so a 2-pixel texel samples it four times over per σ, and the composite
   * reads it back bilinearly. The texel values are the same field sampled more sparsely,
   * so the isolevel and its calibration do not change.
   */
  var FIELD_SCALE = 0.5;
  // The normal and the laplacian of the surface are finite differences 1.25 texels wide
  // as before — in screen pixels that is now 2.5. Their gains are rescaled to match.
  var NORMAL_E = 1.25 / FIELD_SCALE;

  /*
   * How many times the blob is stretched along the velocity. Below STRETCH_MIN we do
   * not stretch: calm water jitters in place, and stretching there would only inflate
   * its volume on screen.
   */
  function stretchOf(speed, k) {
    return 1 + Math.min(Math.max(speed - STRETCH_MIN, 0) * k, STRETCH_CAP);
  }

  /*
   * The weight of a blob. dAlong is the offset along the velocity, dAcross across it.
   * The amplitude is NOT damped by the stretching: a jet that has picked up speed
   * spreads its particles along the flow by exactly the same factor as the blob is
   * stretched, so the growing integral compensates precisely that. Otherwise the field
   * falls below the isolevel and the jet disappears from the screen.
   */
  function splatWeight(dAlong, dAcross, R, a) {
    var u = dAlong / (R * a), v = dAcross / R;
    var r2 = u * u + v * v;
    if (r2 > 1) return 0;
    return Math.max(0, Math.exp(-SPLAT_K * r2) - SPLAT_EDGE);
  }

  /* ------------------------------------------------------------------ */
  /* Shaders                                                             */

  var VS_FULL = `#version 300 es
  void main(){
    vec2 p = vec2((gl_VertexID << 1) & 2, gl_VertexID & 2);
    gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0);
  }`;

  var COMMON = `
  float hash(vec2 p){ return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453); }
  float noise(vec2 p){
    vec2 i = floor(p), f = fract(p);
    f = f * f * (3.0 - 2.0 * f);
    return mix(mix(hash(i), hash(i + vec2(1,0)), f.x),
               mix(hash(i + vec2(0,1)), hash(i + vec2(1,1)), f.x), f.y);
  }
  float fbm(vec2 p){
    float s = 0.0, a = 0.5;
    for(int i = 0; i < 5; i++){ s += a * noise(p); p *= 2.03; a *= 0.5; }
    return s;
  }`;

  /*
   * The noise table of the water: the same fbm as above, baked once into a tileable
   * texture and read back with mipmaps.
   *
   * The ripple used to evaluate it in place, eight fbm per water pixel: 160 sin. On top
   * of the cost, at the finest octaves the lattice was smaller than a pixel — those
   * octaves were not ripple but per-pixel noise that crawled from frame to frame. Read
   * from a mipmapped texture they are filtered out where they are too fine, and only
   * there.
   *
   * Three independent fbm: R and G tilt the ripple, B makes the foam clumps. The tile
   * is NOISE_P lattice cells of the coarsest octave across; every octave has a whole
   * number of cells in it (the lacunarity is 2 rather than 2.03) and its lattice is
   * wrapped, so the edges meet. The octaves are shifted against each other by a
   * fraction of a cell — with an exact factor of 2 their lattices would otherwise line
   * up and leave a grid in the pattern. The values are the same value noise as before,
   * so the spread of the ripple carries over, less what the mipmaps filter out.
   */
  var NOISE_N = 512, NOISE_P = 16;
  function noiseLod(cellsPerPx) {
    return Math.max(0, Math.log2(cellsPerPx * NOISE_N / NOISE_P)).toFixed(3);
  }
  var FS_NOISE = `#version 300 es
  precision highp float;
  out vec4 o;
  // after Quilez, "Integer Hash - III": exact, and the same on every GPU
  uint ihash(uvec2 x){
    uvec2 q = 1103515245U * ((x >> 1U) ^ x.yx);
    return 1103515245U * (q.x ^ (q.y >> 3U));
  }
  float lattice(vec2 i, float per, uint seed){
    uvec2 q = uvec2(mod(i, per));
    return float(ihash(q + uvec2(seed * 7919U, seed * 104729U))) * (1.0 / 4294967296.0);
  }
  float pnoise(vec2 p, float per, uint seed){
    vec2 i = floor(p), f = fract(p);
    f = f * f * (3.0 - 2.0 * f);
    return mix(mix(lattice(i, per, seed),             lattice(i + vec2(1, 0), per, seed), f.x),
               mix(lattice(i + vec2(0, 1), per, seed), lattice(i + vec2(1, 1), per, seed), f.x), f.y);
  }
  float pfbm(vec2 p, uint ch){
    float s = 0.0, a = 0.5, per = ${NOISE_P.toFixed(1)};
    for (int k = 0; k < 5; k++) {
      vec2 sh = vec2(0.37, 0.71) * float(k);
      s += a * pnoise(p + sh, per, ch * 8U + uint(k));
      p *= 2.0; per *= 2.0; a *= 0.5;
    }
    return s;
  }
  void main(){
    vec2 p = gl_FragCoord.xy / ${NOISE_N.toFixed(1)} * ${NOISE_P.toFixed(1)};
    o = vec4(pfbm(p, 0U), pfbm(p, 1U), pfbm(p, 2U), 1.0);
  }`;

  /* --- the background and the walls --------------------------------- */
  var FS_SCENE = `#version 300 es
  precision highp float;
  uniform sampler2D uSdf;
  uniform vec2 uRes;
  uniform float uPxPerM;
  uniform float uWallTex;
  uniform float uBackLight;   // brightness of the panel behind the tank
  uniform float uFill;        // fill light from the camera side
  out vec4 o;
  ` + COMMON + `
  uniform vec2 uSdfTexel;
  float sdfRaw(vec2 uv){ return texture(uSdf, uv).r; }

  /*
   * The brush is rasterised over the cells of the distance grid, and an exact EDT
   * honestly repeats that staircase — the edge of a wall looks jagged. This does not
   * bother the physics (the particle scale there is coarser than a cell) but it does
   * bother the eye, so for display we average the field over a cross of nine samples:
   * the isoline straightens out while the position of the wall stays the same.
   */
  float sdf(vec2 uv){
    vec2 e = uSdfTexel * 0.8;
    float s = sdfRaw(uv) * 0.28;
    s += (sdfRaw(uv + vec2(e.x, 0)) + sdfRaw(uv - vec2(e.x, 0))
        + sdfRaw(uv + vec2(0, e.y)) + sdfRaw(uv - vec2(0, e.y))) * 0.125;
    s += (sdfRaw(uv + e) + sdfRaw(uv - e)
        + sdfRaw(uv + vec2(e.x, -e.y)) + sdfRaw(uv - vec2(e.x, -e.y))) * 0.055;
    return s;
  }

  void main(){
    vec2 px = gl_FragCoord.xy;
    vec2 uv = vec2(px.x / uRes.x, 1.0 - px.y / uRes.y);
    float d = sdf(uv);                       // metres, >0 outside a body
    float dpx = d * uPxPerM;

    /*
     * The background is not a wall but a LIGHT PANEL behind the tank, shining into the camera.
     *
     * That is how liquids are shot: a diffuser is put behind the subject, and the liquid
     * starts to glow against the light. Here this is physically convenient too — the
     * light goes through the body, and the Beer-Lambert law works at full strength: the
     * colour of the water is born of absorption on the way to the viewer, not of
     * tinting.
     *
     * The panel is not smooth: a lattice of glazing bars runs across it. Without a
     * pattern the refraction would not be visible — there would be nothing to distort.
     */
    vec2 tile = px / vec2(78.0, 62.0);
    vec2 fr = abs(fract(tile) - 0.5) * 2.0;
    float seam = smoothstep(0.86, 0.995, max(fr.x, fr.y));
    float cellN = hash(floor(tile) + 3.7);

    // a soft falloff towards the edges: the diffuser has a size, it darkens at the corners
    vec2 pd = (uv - vec2(0.5, 0.44)) * vec2(1.0, 1.2);
    float falloff = 1.0 / (1.0 + 1.6 * dot(pd, pd));
    falloff *= 0.84 + 0.30 * pow(1.0 - uv.y, 1.5);   // the light comes from above

    /*
     * The middle is warmer than the edges. With a lamp behind a diffuser it always is,
     * and this is one of the marks of a real source: light that is even in colour reads
     * to the eye as a flat wash.
     */
    vec3 warm = mix(vec3(0.74, 0.83, 1.00), vec3(1.0, 0.94, 0.82), falloff);
    vec3 bg = warm * uBackLight * falloff;

    // the bars are a shadow, but not a fall into black: otherwise a coloured fringe
    // from the refraction climbs onto them, and the frame itself turns graphic
    bg *= 1.0 - seam * 0.72;
    bg *= 0.90 + 0.20 * fbm(px / 70.0) + (cellN - 0.5) * 0.05;   // matting
    bg *= 0.94 + 0.10 * fbm(px / 17.0);
    bg *= 1.0 - smoothstep(0.72, 0.10, uv.y) * fbm(px * vec2(0.02, 0.006)) * 0.16;

    // ---- the stone ----
    // It is between the panel and the camera, so it is mostly a silhouette. Its texture
    // comes from the weak fill on the viewer side, and its volume from the rim, onto
    // which the back light falls at a grazing angle.
    vec2 t = uv * uRes / 26.0;
    float n = fbm(t) * 0.55 + fbm(t * 3.7) * 0.3 + fbm(t * 11.0) * 0.15;
    vec3 stone = mix(vec3(0.19, 0.185, 0.195), vec3(0.52, 0.50, 0.48), n);
    stone *= 0.82 + 0.35 * fbm(t * 0.6);
    stone *= vec3(0.16, 0.17, 0.20) * uFill;

    // the wall normal from the SDF gradient
    vec2 e = vec2(1.5 / uRes.x, 1.5 / uRes.y);
    vec2 g = vec2(sdf(uv + vec2(e.x, 0)) - sdf(uv - vec2(e.x, 0)),
                  sdf(uv + vec2(0, e.y)) - sdf(uv - vec2(0, e.y)));
    g = normalize(g + vec2(1e-9));
    float lit = clamp(-g.y * 0.5 + 0.5, 0.0, 1.0);
    stone *= 0.60 + 0.70 * lit;

    /*
     * Rim light. The panel is wider than the stone, so its light comes onto the rim
     * from behind — an object lit from the back always has a glowing edge. And that is
     * what stops it from becoming a flat black cut-out.
     */
    float rimW = 1.0 - smoothstep(0.0, 9.0, -dpx);
    stone += warm * uBackLight * rimW * rimW * 0.16;
    stone += warm * uBackLight * (1.0 - smoothstep(0.0, 2.5, -dpx)) * 0.30;

    /*
     * A shadow of the stone on the panel cannot exist, and it used to be here by mistake.
     * The light source is the panel itself, and it is BEHIND the stone; between the stone
     * and the viewer there is no surface for a shadow to fall on. What was written was a
     * darkening by the distance to a body, that is, the same in all directions, upwards
     * included — and that was where the dark patches hanging in the air above the stones
     * came from. An object lit from behind gives a clean silhouette; the transition is
     * handled by the rim light on the edge, which is already there above.
     */

    float inside = 1.0 - smoothstep(-1.2, 1.2, dpx);
    /*
     * We output LINEAR light. The colours above were picked by eye, that is, in gamma
     * encoding; we convert them to linear because what follows is real physics: the
     * Beer-Lambert law, scattering and Fresnel — these are all laws about a flow of
     * energy, and in gamma-encoded numbers they are simply wrong. The frame will be
     * returned to gamma in the post pass.
     */
    // the max before the pow is mandatory: the shading takes the stone a touch below
    // zero, and a negative number to a fractional power gives a NaN — which then spreads
    // through the bloom blur and tears the frame with black blobs.
    o = vec4(pow(max(mix(bg, stone, inside), vec3(0.0)), vec3(2.2)), inside);
  }`;

  /* --- post: the glow of the highlights and tone mapping ------------- */
  /*
   * The water composite is written into an HDR buffer, where the brightness of a
   * highlight can be 20 or 50. Without this the highlight simply hit one and looked
   * like a flat white patch — the chief mark of "rendered" rather than "shot".
   *
   * Hence two passes: first we pick out what is brighter than one and blur it (in a
   * lens, bright light always gives a halo), then we add it back and run it through
   * the ACES film curve, in which the highlights roll off to white smoothly instead
   * of being clipped.
   */
  var FS_BRIGHT = `#version 300 es
  precision highp float;
  uniform sampler2D uSrc;
  uniform vec2 uSrcRes;
  uniform float uThresh;
  out vec4 o;
  void main(){
    // the target is four times smaller than the source
    vec2 uv = gl_FragCoord.xy * 4.0 / uSrcRes;
    vec2 t = 1.0 / uSrcRes;
    vec3 s = texture(uSrc, uv + vec2(-1.0,-1.0)*t).rgb
           + texture(uSrc, uv + vec2( 1.0,-1.0)*t).rgb
           + texture(uSrc, uv + vec2(-1.0, 1.0)*t).rgb
           + texture(uSrc, uv + vec2( 1.0, 1.0)*t).rgb;
    s *= 0.25;
    // insurance against infinities: one of them spreads through the blur
    s = min(s, vec3(64.0));
    if (!(s.r == s.r && s.g == s.g && s.b == s.b)) s = vec3(0.0);
    float lum = dot(s, vec3(0.2126, 0.7152, 0.0722));
    o = vec4(s * max(lum - uThresh, 0.0) / max(lum, 1e-4), 1.0);
  }`;

  var FS_BLOOM = `#version 300 es
  precision highp float;
  uniform sampler2D uSrc;
  uniform vec2 uDir;
  uniform vec2 uSrcRes;
  out vec4 o;
  void main(){
    vec2 texel = 1.0 / uSrcRes;
    vec2 uv = gl_FragCoord.xy * texel;
    const float off[4] = float[4](0.0, 1.3846, 3.2308, 5.1765);
    const float wt[4]  = float[4](0.2270, 0.3162, 0.0702, 0.0101);
    vec3 s = texture(uSrc, uv).rgb * wt[0];
    for (int i = 1; i < 4; i++){
      vec2 d = uDir * off[i] * texel;
      s += texture(uSrc, uv + d).rgb * wt[i];
      s += texture(uSrc, uv - d).rgb * wt[i];
    }
    o = vec4(s, 1.0);
  }`;

  var FS_POST = `#version 300 es
  precision highp float;
  uniform sampler2D uSrc;
  uniform sampler2D uBloom;
  uniform vec2 uRes;
  uniform float uExposure;
  uniform float uBloomAmt;
  uniform float uVignette;
  out vec4 o;
  ` + COMMON + `

  /* The ACES film curve: the highlights converge to white smoothly. */
  vec3 aces(vec3 x){
    return clamp((x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14), 0.0, 1.0);
  }

  void main(){
    vec2 uv = gl_FragCoord.xy / uRes;
    vec3 c = texture(uSrc, uv).rgb;
    c += texture(uBloom, uv).rgb * uBloomAmt;
    c *= uExposure;

    // the lens vignette — weak, only so that the frame is not uniform
    vec2 d = (uv - 0.5) * vec2(1.0, 0.62);
    c *= 1.0 - uVignette * dot(d, d) * 1.9;

    c = aces(c);
    // to sRGB: we computed in linear light, the screen expects gamma encoding
    c = pow(max(c, 0.0), vec3(1.0 / 2.2));
    // grain: it removes banding on smooth gradients and adds a sense of being shot
    c += (hash(gl_FragCoord.xy * 0.37 + fract(uv.x)) - 0.5) * 0.012;
    o = vec4(c, 1.0);
  }`;

  /* --- the particle splat ------------------------------------------- */
  var VS_SPLAT = `#version 300 es
  in vec2 aCorner;
  in vec2 aPos;      // metres
  in vec2 aVel;
  in float aFoam;
  in float aMat;
  uniform vec2 uRes;
  uniform float uPxPerM;
  uniform float uRadius;    // pixels
  uniform float uStretch;   // stretching along the velocity
  out vec2 vLocal;
  out vec2 vVel;
  out float vFoam;
  out float vAmp;
  // The unit vector of the material is computed here: in a fragment shader an output
  // variable cannot be indexed by anything but a constant.
  flat out vec4 vMatW;
  void main(){
    vMatW = vec4(equal(ivec4(int(aMat + 0.5)), ivec4(0, 1, 2, 3)));
    vec2 c = vec2(aPos.x * uPxPerM, uRes.y - aPos.y * uPxPerM);
    // A falling jet stretches out: the particles spread along the flow, and the round
    // blobs stop overlapping — a thin jet simply disappears.
    // We stretch the droplet along the direction of motion (which doubles as motion
    // blur) and damp the amplitude so the field does not "gain mass" out of thin air.
    float sp = length(aVel);
    float a = 1.0 + min(max(sp - ${STRETCH_MIN.toFixed(1)}, 0.0) * uStretch,
                        ${STRETCH_CAP.toFixed(1)});
    vec2 dir = sp > 1e-4 ? aVel / sp : vec2(0.0, 1.0);
    dir.y = -dir.y;                       // the screen Y axis points down
    vec2 perp = vec2(-dir.y, dir.x);
    vec2 off = (dir * aCorner.x * a + perp * aCorner.y) * uRadius;
    gl_Position = vec4((c + off) / uRes * 2.0 - 1.0, 0.0, 1.0);
    vLocal = aCorner;
    vVel = aVel;
    vFoam = aFoam;
    // we do not damp the amplitude — see the comment on splatWeight
    vAmp = 1.0;
  }`;

  var FS_SPLAT = `#version 300 es
  precision highp float;
  in vec2 vLocal;
  in vec2 vVel;
  in float vFoam;
  in float vAmp;
  flat in vec4 vMatW;
  layout(location = 0) out vec4 o;
  layout(location = 1) out vec4 oMat;
  void main(){
    float r2 = dot(vLocal, vLocal);
    if (r2 > 1.0) discard;
    // a gaussian zeroed at the rim (the constants are shared with splatWeight)
    float w = max(exp(-${SPLAT_K.toFixed(1)} * r2) - ${SPLAT_EDGE.toFixed(6)}, 0.0) * vAmp;
    o = vec4(w, vVel * w, vFoam * w);
    // we put the weight into the channel of its own liquid: the sum of the channels is
    // the density, and their ratio gives the share of each liquid in the pixel
    oMat = vMatW * w;
  }`;

  /* --- the simple mode: SDF walls and individual particles ---------- */
  var FS_SIMPLE_SCENE = `#version 300 es
  precision mediump float;
  uniform sampler2D uSdf;
  uniform vec2 uRes;
  uniform float uPxPerM;
  out vec4 o;
  void main(){
    vec2 uv = vec2(gl_FragCoord.x / uRes.x, 1.0 - gl_FragCoord.y / uRes.y);
    float d = texture(uSdf, uv).r;
    float edge = 1.5 / uPxPerM;
    float wall = 1.0 - smoothstep(-edge, edge, d);
    vec3 bg = vec3(0.025, 0.040, 0.065);
    vec3 solid = vec3(0.24, 0.27, 0.32);
    o = vec4(mix(bg, solid, wall), 1.0);
  }`;

  var VS_SIMPLE = `#version 300 es
  in vec2 aCorner;
  in vec2 aPos;
  in float aMat;
  uniform vec2 uRes;
  uniform float uPxPerM;
  uniform float uRadius;
  out vec2 vLocal;
  flat out float vMat;
  void main(){
    vec2 c = vec2(aPos.x * uPxPerM, uRes.y - aPos.y * uPxPerM);
    gl_Position = vec4((c + aCorner * uRadius) / uRes * 2.0 - 1.0, 0.0, 1.0);
    vLocal = aCorner;
    vMat = aMat;
  }`;

  var FS_SIMPLE = `#version 300 es
  precision mediump float;
  in vec2 vLocal;
  flat in float vMat;
  out vec4 o;
  void main(){
    float r2 = dot(vLocal, vLocal);
    if (r2 > 1.0) discard;
    int m = int(vMat + 0.5);
    vec3 c = vec3(0.12, 0.52, 0.95);
    if (m == 1) c = vec3(0.78, 0.72, 0.18);
    else if (m == 2) c = vec3(0.88, 0.42, 0.07);
    else if (m == 3) c = vec3(0.72, 0.76, 0.82);
    c *= 0.82 + 0.18 * (1.0 - r2);
    o = vec4(c, 1.0);
  }`;

  /* --- the separable blur -------------------------------------------- */
  /* We blur both fields at once: the samples are taken at the very same points,
     so the liquid shares are smoothed consistently with the density. */
  var FS_BLUR = `#version 300 es
  precision highp float;
  uniform sampler2D uSrc;
  uniform sampler2D uSrcMat;
  uniform vec2 uDir;         // the step in pixels of the source
  uniform vec2 uSrcRes;
  layout(location = 0) out vec4 o;
  layout(location = 1) out vec4 oMat;
  void main(){
    vec2 texel = 1.0 / uSrcRes;
    vec2 uv = gl_FragCoord.xy * texel;
    /*
     * A gaussian of σ = 2 screen pixels, as it always was (at full resolution it was the
     * binomial of 17 taps). On the half-resolution field that is σ = 1 texel: the
     * binomial 1-4-6-4-1, its outer pairs read by one bilinear sample each at 1.2.
     */
    vec2 d = uDir * 1.2 * texel;
    o = texture(uSrc, uv) * 0.375 + (texture(uSrc, uv + d) + texture(uSrc, uv - d)) * 0.3125;
    oMat = texture(uSrcMat, uv) * 0.375
         + (texture(uSrcMat, uv + d) + texture(uSrcMat, uv - d)) * 0.3125;
  }`;

  /* --- how much water is above a pixel (for depth darkening) -------- */
  var FS_ABOVE = `#version 300 es
  precision highp float;
  uniform sampler2D uField;
  uniform vec2 uRes;
  uniform float uIso;
  uniform float uMPerPx;
  out vec4 o;
  void main(){
    vec2 uv = gl_FragCoord.xy / uRes;
    float acc = 0.0;
    float stepPx = uRes.y / 22.0;
    for (int i = 1; i <= 22; i++){
      float y = gl_FragCoord.y + float(i) * stepPx;   // the screen top is +y
      if (y > uRes.y) break;
      float d = texture(uField, vec2(gl_FragCoord.x, y) / uRes).r;
      acc += smoothstep(uIso * 0.55, uIso * 1.25, d);
    }
    o = vec4(acc * stepPx * uMPerPx, 0.0, 0.0, 1.0);
  }`;

  /* --- the composite -------------------------------------------------- */
  var FS_WATER = `#version 300 es
  precision highp float;
  uniform sampler2D uField;
  uniform sampler2D uScene;
  uniform sampler2D uAbove;
  uniform vec2 uRes;
  uniform float uIso;
  uniform float uFull;
  uniform float uTankDepth;     // metres "into the depth of the screen"
  uniform float uAbsorb;        // the absorption multiplier
  uniform float uScatter;       // turbidity (single scattering)
  uniform float uRefract;
  uniform float uHeight;
  uniform float uFoamAmt;
  uniform float uSpec;
  uniform float uBlur;
  uniform float uRipple;
  uniform float uFoamLight;    // what the foam is lit by, in linear units
  uniform float uTime;
  uniform sampler2D uMat;      // the shares of the liquids in a pixel
  uniform vec3 uAbsorbK[4];     // 1/m, per liquid
  uniform vec3 uScatterK[4];
  uniform vec3 uFoamCol[4];
  uniform vec4 uMetal;         // the "metalness" of each liquid
  uniform vec4 uIor;
  uniform sampler2D uNoise;    // the noise table (FS_NOISE)
  out vec4 o;

  float fieldAt(vec2 p){ return texture(uField, p / uRes).r; }
  // The pseudo-height: 0 at the rim of the water, 1 in the full body. The sqrt dome
  // gives a steep normal at the edge (there the surface turns away from the viewer) and
  // an almost frontal one deeper in. Normalising by (uFull-uIso) makes the relief slider
  // independent of the particle size.
  float heightAt(vec2 p){
    return sqrt(max(0.0, fieldAt(p) - uIso) / max(uFull - uIso, 1e-4));
  }

  /*
   * A pattern carried by the flow, the way flow maps do it (Vlachos, 2010).
   *
   * The noise used to be shifted by vel * uTime, a shift that grows without bound: once
   * the clock has run for a while, a change of the velocity by a few cm/s between two
   * frames moves the pattern by whole cells, and the ripple on moving water decorrelated
   * frame to frame the longer the scene ran. Measured on the same particles at different
   * clock readings, the water pixels jumping by more than 16 levels between two frames
   * went from 0.85 % at 3 s to 1.34 % at 5 min — the ripple's own share doubled — while
   * with the ripple off they stayed at 0.34 %.
   *
   * Here the shift runs only over a cycle of FLOW_T: two layers half a cycle apart, each
   * restarting from a fresh pattern at the moment its weight is zero.
   */
  const float FLOW_T = 1.0;
  const float FBM_MEAN = 0.484375;          // 0.5 * (1/2 + 1/4 + ... + 1/32)
  /*
   * The table, addressed in lattice cells of its coarsest octave. The level of detail
   * is given rather than derived: every scale below is a fixed number of cells per
   * pixel, so it is known in advance — and implicit derivatives would be undefined
   * anyway after the early return of the dry pixels.
   */
  vec3 table(vec2 c, float lod){
    return textureLod(uNoise, c * ${(1 / NOISE_P).toFixed(6)}, lod).rgb;
  }
  // The finer scale of each pair is turned by 37° against the coarser one, so that the
  // axes of their lattices do not line up.
  const mat2 TURN = mat2(0.8, 0.6, -0.6, 0.8);
  // k shifts the layer within the cycle: (time into the cycle, weight, cycle number)
  vec3 flowPhase(float k){
    float c = uTime / FLOW_T + k;
    float ph = fract(c);
    return vec3(ph * FLOW_T, 1.0 - abs(2.0 * ph - 1.0), floor(c));
  }
  // a fresh, bounded offset for every cycle — bounded so the coordinates keep their precision
  vec2 cycleSeed(float c){ return vec2(fract(c * 0.618034), fract(c * 0.381966 + 0.5)) * 97.0; }
  /*
   * A two-valued noise around zero. Two independent layers blended half and half lose
   * contrast (by √2 at the midpoint), so the blend is renormalised — otherwise the ripple
   * would visibly pulse once a cycle. The √2 matches the spread of the old differences.
   */
  vec2 flowNoise(vec2 p, vec2 v, float lod){
    vec3 a = flowPhase(0.0), b = flowPhase(0.5);
    vec2 na = table(p - v * a.x + cycleSeed(a.z), lod).rg - FBM_MEAN;
    vec2 nb = table(p - v * b.x + cycleSeed(b.z + 0.5), lod).rg - FBM_MEAN;
    return (na * a.y + nb * b.y) * (1.41421 / sqrt(a.y * a.y + b.y * b.y));
  }
  // The foam clumps, carried the same way. Their layers restart a quarter cycle off the
  // ripple's, so the two never refresh in the same frame.
  float lumpsAt(vec2 p){
    return table(p, ${noiseLod(0.09)}).b * 0.65
         + table(TURN * p * 2.7 + 4.3, ${noiseLod(0.09 * 2.7)}).b * 0.35 - FBM_MEAN;
  }
  float flowLumps(vec2 p, vec2 v){
    vec3 a = flowPhase(0.25), b = flowPhase(0.75);
    float la = lumpsAt(p - v * a.x + cycleSeed(a.z + 0.25));
    float lb = lumpsAt(p - v * b.x + cycleSeed(b.z + 0.75));
    return FBM_MEAN + (la * a.y + lb * b.y) / sqrt(a.y * a.y + b.y * b.y);
  }

  // A side view: the camera looks horizontally, the water surface mostly faces the
  // viewer, so what is reflected is the "room" behind the camera — a light ceiling
  // above, a dark floor below and a lamp at the upper left.
  /*
   * Reflection is the chief source of plausibility for water: it has almost no colour
   * of its own and lives by showing what is around it. So this is not simply a gradient
   * but a rough "room" behind the viewer: a dark floor, a light ceiling, a narrow bright
   * strip of window and two lamps. All in linear light, the lamps deliberately brighter
   * than one — it is out of them that the halo later grows.
   */
  vec3 env(vec3 d){
    /*
     * The light now stands BEHIND the tank, which means the room in front of it is dark
     * and there is almost nothing to reflect — as is indeed the case when shooting
     * against the light. A weak top glint is left: part of the panel light comes back
     * from the ceiling, and without it the water surface loses its line.
     */
    float t = clamp(d.y * 0.5 + 0.5, 0.0, 1.0);
    vec3 c = mix(vec3(0.004, 0.005, 0.008), vec3(0.10, 0.12, 0.16), pow(t, 1.8));
    float band = exp(-pow((d.y - 0.34) * 6.0, 2.0));
    c += vec3(0.45, 0.55, 0.72) * band * 0.35;
    // two lamps: a warm one at the upper left and a weak cold one at the right
    vec3 l1 = normalize(vec3(-0.40, 0.70, 0.59));
    vec3 l2 = normalize(vec3(0.62, 0.52, 0.59));
    /*
     * clamp, not max — this is mandatory. The dot product of two unit vectors can come
     * out as 1.0000001 because of rounding, and then raising it to the 900th power gives
     * an infinity. Further on it lands in the brightness pass, there Inf/Inf turns into
     * a NaN, the blur carries it around the neighbourhood — and a black wedge appears in
     * the frame.
     */
    float d1 = clamp(dot(d, l1), 0.0, 1.0), d2 = clamp(dot(d, l2), 0.0, 1.0);
    c += vec3(1.0, 0.93, 0.80) * pow(d1, 900.0) * 14.0;
    c += vec3(1.0, 0.95, 0.86) * pow(d1, 26.0) * 0.14;
    c += vec3(0.70, 0.82, 1.0) * pow(d2, 700.0) * 5.0;
    c += vec3(0.62, 0.74, 0.95) * pow(d2, 20.0) * 0.05;
    return c;
  }

  void main(){
    vec2 px = gl_FragCoord.xy;
    vec2 uv = px / uRes;
    vec4 f = texture(uField, uv);
    float D = f.r;
    vec4 sc = texture(uScene, uv);
    vec3 scene = sc.rgb;

    // Wet stone: where the water touches a wall, the surface darkens and starts to
    // glint — a film of water fills the micro-relief.
    float wet = smoothstep(uIso * 0.03, uIso * 0.5, D) * sc.a;
    if (wet > 0.0) {
      scene = mix(scene, scene * scene * 1.35, wet * 0.85);
      scene += vec3(0.35, 0.44, 0.55) * wet * 0.05;
    }

    float cover = smoothstep(uIso * ${COVER_LO.toFixed(2)}, uIso * ${COVER_HI.toFixed(2)}, D);
    if (cover <= 0.001) { o = vec4(scene, 1.0); return; }

    vec2 vel = f.gb / max(D, 1e-4);
    float foam = f.a / max(D, 1e-4);

    // ---- which liquid is in this pixel ----
    vec4 mw = texture(uMat, uv);
    float mTot = mw.x + mw.y + mw.z + mw.w;
    vec4 frac = mTot > 1e-5 ? mw / mTot : vec4(1.0, 0.0, 0.0, 0.0);
    vec3 sigA = uAbsorbK[0] * frac.x + uAbsorbK[1] * frac.y
              + uAbsorbK[2] * frac.z + uAbsorbK[3] * frac.w;
    vec3 sigSb = uScatterK[0] * frac.x + uScatterK[1] * frac.y
               + uScatterK[2] * frac.z + uScatterK[3] * frac.w;
    vec3 foamCol = uFoamCol[0] * frac.x + uFoamCol[1] * frac.y
                 + uFoamCol[2] * frac.z + uFoamCol[3] * frac.w;
    float metal = dot(uMetal, frac);
    float ior = dot(uIor, frac);

    // ---- the surface normal ----
    const float e = ${NORMAL_E.toFixed(3)}, ek = 1.25 / e;   // see NORMAL_E
    float hx = (heightAt(px + vec2(e, 0.0)) - heightAt(px - vec2(e, 0.0))) * ek;
    float hy = (heightAt(px + vec2(0.0, e)) - heightAt(px - vec2(0.0, e))) * ek;
    vec3 nRaw = vec3(-hx * uHeight, -hy * uHeight, 1.0);
    /*
     * The tilt is limited, and this is not cosmetics. The pseudo-height is the root of
     * the density field, and the derivative of a root goes to infinity at the rim:
     * exactly along the edge of the water the normal turns over abruptly, somewhere it
     * is bound to coincide with the direction to the source and catch a full mirror. A
     * cutting white thread ran along the whole shoreline, and the halo smeared it as
     * well. In real water the rim curls over smoothly, on the scale of the meniscus.
     */
    float tilt = length(nRaw.xy);
    if (tilt > 2.6) nRaw.xy *= 2.6 / tilt;      // no steeper than ~69° to the viewer
    vec3 n = normalize(nRaw);

    /*
     * Capillary ripple. This is not decoration: smooth water does not exist, and it is
     * exactly the fine ripple that gives the fractional shimmer by which the eye
     * recognises a liquid. Without it the surface reads as a painted gel.
     *
     * Two scales of noise, carried by the velocity field (the ripple lives on the flow
     * rather than shimmering in place) plus a slow drift — so that standing water
     * breathes too. The amplitude grows with motion: calm is smoother, churn is rippled.
     *
     * The tilt used to be four finite differences per scale, each a full fbm: eight fbm,
     * 160 sin per water pixel. With a step of 1.1 lattice cells the two samples of a
     * difference are as good as independent, so it was in effect a pair of independent
     * noises — which two channels of the table give in one read, at the same spectrum
     * and, with the √2, the same spread. The drift was computed and never used; it is now.
     */
    vec2 g1 = flowNoise(px * 0.055 + uTime * 0.09, vel * 2.2, ${noiseLod(0.055)});
    vec2 g2 = flowNoise(TURN * (px * 0.055 * 2.7 - uTime * 0.13), TURN * (vel * 2.2 * 2.7),
                        ${noiseLod(0.055 * 2.7)});
    float amp = uRipple * (0.35 + 0.65 * clamp(length(vel) * 0.5, 0.0, 1.0));
    n = normalize(n + vec3(g1 * amp + g2 * amp * 0.55, 0.0));

    vec3 view = vec3(0.0, 0.0, 1.0);

    // ---- refraction of the background ----
    float thickFrac = clamp((D - uIso) / max(uFull - uIso, 1e-4), 0.0, 1.0);
    vec2 refr = n.xy * uRefract * (0.35 + 0.65 * thickFrac);
    vec2 rstep = refr / uRes * vec2(1.0, -1.0);
    /*
     * The body blurs the picture behind it: light scatters inside it, and the thicker
     * the layer, the fewer details are visible. We take several samples around a circle
     * whose radius grows with the thickness.
     *
     * The dispersion — a different refractive index for different wavelengths — is taken
     * with ITS OWN offset per channel, but with the same blur. Previously green was taken
     * blurred while red and blue were sharp: on the contrasty lattice of the background
     * that gave a poisonous green fringe along every line. The difference in the
     * refractive index of water between red and violet is about 1%, hence the size of
     * the offsets.
     */
    float blur = uBlur * (0.15 + 0.85 * thickFrac) / max(uRes.x, 1.0);
    const vec2 kern[5] = vec2[5](vec2(0.0), vec2(0.95, 0.3), vec2(-0.6, 0.8),
                                 vec2(-0.7, -0.7), vec2(0.35, -0.95));
    vec3 back = vec3(0.0);
    for (int i = 0; i < 5; i++) {
      vec2 k = kern[i] * blur;
      back.r += texture(uScene, uv + rstep * 0.988 + k).r;
      back.g += texture(uScene, uv + rstep         + k).g;
      back.b += texture(uScene, uv + rstep * 1.012 + k).b;
    }
    back *= 0.2;

    // ---- transport of light in water: absorption + single scattering ----
    // sigma_a are the real absorption coefficients of water (1/m): red dies out almost
    // 20 times faster than blue, hence the turquoise with no tinting at all.
    // Light that entered the body from above dies out over the depth above, part of it
    // scatters towards the viewer along the path — and that is the glow of the water.
    float above = texture(uAbove, uv).r;
    float path = uTankDepth * (0.30 + 0.70 * thickFrac);
    sigA *= uAbsorb;
    vec3 sigS = sigSb * uScatter;
    vec3 sigT = sigA + sigS + 1e-4;

    vec3 Tview = exp(-sigT * path);                // the panel through the body to the viewer
    vec3 Tdown = exp(-sigT * (above * 1.35));      // light from above through the layer

    /*
     * The light comes from the panel BEHIND the tank straight into the camera, so the
     * source of the scattering is that same panel — what we have already taken from the
     * background with refraction. Part of its light arrives directly (Tview), part
     * scatters along the way and arrives blurred: (sigS/sigT)*(1-Tview). At great depth
     * this gives a constant fraction — the diffusion limit, physically correct behaviour.
     *
     * This is exactly why the colour of the water is born here on its own: red dies out
     * along the path twenty times faster than blue, and the body against the light
     * turns turquoise.
     */
    vec3 inscat = back * (sigS / sigT) * (1.0 - Tview);
    // the remains of the light from above are weak, they only enliven the near-surface layer
    inscat += vec3(1.0, 0.97, 0.92) * 0.05 * Tdown * (sigS / sigT) * (1.0 - Tview);
    vec3 body = back * Tview + inscat;

    // ---- reflection + Fresnel (Schlick) ----
    // F0 = ((n-1)/(n+1))^2: 0.02 for water, 0.036 for oil. A metal reflects almost
    // mirror-like and has no transparency at all — hence the separate branch.
    vec3 r = reflect(-view, n);
    vec3 refl = env(r);
    float f0 = (ior - 1.0) / (ior + 1.0); f0 *= f0;
    float ct = max(dot(n, view), 0.0);
    float F = f0 + (1.0 - f0) * pow(1.0 - ct, 5.0);
    vec3 col = mix(body, refl, F * 0.9);

    if (metal > 0.001) {
      /*
       * Mercury is not a liquid with "a colour of its own" but a mirror: it reflects 73%
       * and lets nothing through. Besides the environment we mix in what is behind it:
       * in a side view a mirror shows mostly the wall behind the viewer, and we have no
       * such wall — the scene behind the liquid is the nearest plausible thing here.
       */
      vec3 mf0 = vec3(0.78, 0.76, 0.74);
      vec3 mF = mf0 + (1.0 - mf0) * pow(1.0 - ct, 5.0);
      vec3 mirror = (refl * 1.55 + scene * 0.55) * mF;
      // a sharp narrow highlight — the characteristic mark of a metal
      vec3 hm = normalize(normalize(vec3(-0.40, 0.70, 0.59)) + view);
      mirror += vec3(1.0, 0.98, 0.95) * pow(max(dot(n, hm), 0.0), 420.0) * 3.0;
      col = mix(col, mirror, metal);
    }

    // ---- the highlight ----
    // Two lobes: the narrow one gives sparks on the ripple, the wide one the general gloss.
    vec3 L = normalize(vec3(-0.40, 0.70, 0.59));
    vec3 H = normalize(L + view);
    float nh = clamp(dot(n, H), 0.0, 1.0);
    col += vec3(1.0, 0.97, 0.92) * pow(nh, 220.0) * uSpec * 6.0;
    col += vec3(0.72, 0.84, 1.0) * pow(nh, 22.0) * uSpec * 0.06;

    // ---- the foam ----
    // Foam is not an even white paint but clumps of bubbles. We modulate it with noise
    // that is carried along with the water: the patches live on the flow rather than
    // shimmering in place.
    float edge = 1.0 - smoothstep(0.0, 0.55, thickFrac);   // a thin edge
    float fo = clamp(foam * uFoamAmt, 0.0, 1.0);
    fo = clamp(fo + edge * fo * 0.9, 0.0, 1.0);
    if (fo > 0.001) {
      float lumps = flowLumps(px * 0.09, vel * 1.4);
      fo *= smoothstep(0.18, 0.72, lumps * 0.55 + 0.45 + fo * 0.35);
    }
    /*
     * Foam is not a light source but a loose white material: its brightness is an albedo
     * multiplied by whatever lights it. The colours in the table are given as perceived
     * (gamma), so we convert them to linear and multiply by the illumination of the
     * scene. Without this the foam went into the frame at a brightness of 0.95 against
     * water at 0.03 — that is, thirty times brighter, and any flow turned into a solid
     * white patch.
     */
    vec3 foamLit = pow(foamCol, vec3(2.2)) * uFoamLight;
    // a little gloss: wet foam is not matte
    foamLit += vec3(1.0, 0.98, 0.95) * pow(nh, 60.0) * uFoamLight * 0.5;
    col = mix(col, foamLit, fo * 0.9 * (1.0 - metal));

    // ---- caustics ----
    // A concave patch of the surface gathers light into a beam, a convex one scatters
    // it. The sign of the laplacian of the pseudo-height gives both.
    float curv = (heightAt(px + vec2(e,0.0)) + heightAt(px - vec2(e,0.0))
                + heightAt(px + vec2(0.0,e)) + heightAt(px - vec2(0.0,e))
                - 4.0 * heightAt(px)) * uHeight * ek * ek;
    float caust = clamp(-curv * 0.55, 0.0, 1.5);
    // the light manages to die out on its way through the body — red first
    col += vec3(0.62, 0.84, 0.95) * Tdown * caust * caust * 0.5 * (1.0 - fo) * (1.0 - metal);

    o = vec4(mix(scene, col, cover), 1.0);
  }`;

  /* --- spray / foam / bubbles --------------------------------------- */
  var VS_DIFFUSE = `#version 300 es
  in vec2 aCorner;
  in vec2 aPos;
  in float aType;
  in float aLife;     // 0..1 of the life left
  in float aSize;
  in float aMat;
  uniform vec2 uRes;
  uniform float uPxPerM;
  uniform float uScale;
  uniform vec3 uFoamCol[4];
  uniform vec4 uMetalD;
  out vec2 vLocal;
  out float vType;
  out float vLife;
  out vec3 vCol;
  flat out float vMetal;
  void main(){
    int mi = int(aMat + 0.5);
    vCol = uFoamCol[mi];
    vMetal = uMetalD[mi];
    vec2 c = vec2(aPos.x * uPxPerM, uRes.y - aPos.y * uPxPerM);
    // bubbles are smaller than spray, foam is the largest and loosest
    float r = aSize * uScale * (aType > 1.5 ? 0.75 : (aType > 0.5 ? 1.25 : 0.8));
    gl_Position = vec4((c + aCorner * r) / uRes * 2.0 - 1.0, 0.0, 1.0);
    vLocal = aCorner; vType = aType; vLife = aLife;
  }`;

  var FS_DIFFUSE = `#version 300 es
  precision highp float;
  in vec2 vLocal;
  in float vType;
  in float vLife;
  in vec3 vCol;
  flat in float vMetal;
  uniform float uLight;
  out vec4 o;
  void main(){
    float r = length(vLocal);
    if (r > 1.0) discard;
    float fade = smoothstep(0.0, 0.35, vLife);
    /*
     * The sprites are drawn into the same linear HDR buffer as the water, so their
     * colour is an albedo multiplied by the illumination too. A droplet does not glow.
     */
    if (vType > 1.5) {
      // a bubble: almost transparent, visible by a light ring and a highlight
      float ring = smoothstep(0.50, 0.92, r) * (1.0 - smoothstep(0.92, 1.0, r));
      float gl = pow(max(0.0, 1.0 - length(vLocal - vec2(-0.34, -0.34)) * 2.8), 2.0);
      o = vec4(pow(vec3(0.80, 0.91, 1.0), vec3(2.2)) * uLight * (ring * 0.8 + gl * 2.2),
               (ring * 0.55 + gl * 0.4) * fade);
    } else {
      // spray and foam: the colour is taken from their own liquid — beer foam is creamy,
      // oil foam yellow, mercury droplets mirror-like
      float a = pow(1.0 - r, 1.7);
      vec3 c = pow(vCol, vec3(2.2)) * uLight;
      // a droplet is round: we light it from the same side the lamp shines from
      c *= 0.75 + 0.9 * pow(max(0.0, 1.0 - length(vLocal - vec2(-0.3, 0.34)) * 1.5), 2.0);
      if (vMetal > 0.5) c = mix(c, (vec3(0.5) + vec3(0.9) * (1.0 - r)) * uLight, 0.85);
      o = vec4(c, a * fade * (vType > 0.5 ? 0.70 : 0.85));
    }
  }`;

  /* ------------------------------------------------------------------ */
  /* GL utilities                                                        */

  function compile(gl, type, src, name) {
    var s = gl.createShader(type);
    gl.shaderSource(s, src);
    gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS))
      throw new Error(name + ': ' + gl.getShaderInfoLog(s));
    return s;
  }

  function program(gl, vs, fs, name) {
    var p = gl.createProgram();
    gl.attachShader(p, compile(gl, gl.VERTEX_SHADER, vs, name + '.vs'));
    gl.attachShader(p, compile(gl, gl.FRAGMENT_SHADER, fs, name + '.fs'));
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS))
      throw new Error(name + ' link: ' + gl.getProgramInfoLog(p));
    p._u = {};
    var n = gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS);
    for (var i = 0; i < n; i++) {
      var info = gl.getActiveUniform(p, i);
      p._u[info.name] = gl.getUniformLocation(p, info.name);
    }
    return p;
  }

  function newTex(gl, w, h, internal, format, type, filter) {
    var t = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, t);
    gl.texImage2D(gl.TEXTURE_2D, 0, internal, w, h, 0, format, type, null);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, filter);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, filter);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    return t;
  }

  /* opts.extra — how many additional colour attachments (for MRT). */
  function makeTarget(gl, w, h, internal, format, type, filter, opts) {
    var extra = (opts && opts.extra) || 0;
    var t = newTex(gl, w, h, internal, format, type, filter);
    var f = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, f);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, t, 0);
    var res = { tex: t, fbo: f, w: w, h: h, tex2: null };
    if (extra) {
      res.tex2 = newTex(gl, w, h, internal, format, type, filter);
      gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT1, gl.TEXTURE_2D, res.tex2, 0);
      gl.drawBuffers([gl.COLOR_ATTACHMENT0, gl.COLOR_ATTACHMENT1]);
    }
    var st = gl.checkFramebufferStatus(gl.FRAMEBUFFER);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    if (st !== gl.FRAMEBUFFER_COMPLETE) throw new Error('FBO is incomplete: 0x' + st.toString(16));
    return res;
  }

  /* ------------------------------------------------------------------ */
  /*
   * GPU timing. What the stats used to call "render" is CPU time: how long it took to
   * hand the commands over, not how long the card took to draw them — a frame that
   * costs the GPU 10 ms can show 0.5 there. The timer queries measure the card itself.
   *
   * The answer arrives a few frames later; asking for it at once would stall the
   * pipeline until the GPU catches up, which is exactly the cost being measured. So the
   * queries go into a queue and are read back when they are ready. A "disjoint" frame
   * (the GPU changed clocks or was preempted) gives a meaningless number and is dropped.
   *
   * Every pass gets its own query and the frame is their sum (per pass in the console:
   * app.renderer.timer.ms). Not one query around the whole frame: on Intel under ANGLE
   * (D3D11) such a query returned 0.12 ms for a frame that measurably took 5.3 — about
   * what the last pass alone costs — while the per-pass queries summed to 5.4.
   */
  function GpuTimer(gl) {
    this.gl = gl;
    this.ext = gl.getExtension('EXT_disjoint_timer_query_webgl2');
    this.queue = [];        // [{q, label}] in submission order
    this.spare = [];
    this.open = null;
    this.frame = null;      // per-pass sums of the frame being read back
    this.bad = false;       // that frame saw a disjoint event
    this.total = 0;         // the GPU time of a frame, ms, smoothed
    this.ms = {};           // per pass, ms, smoothed
    this.log = null;        // set to [] to keep every frame unsmoothed (benchmarks)
  }
  GpuTimer.prototype.begin = function (label) {
    if (!this.ext) return;
    if (this.open) this.end();
    var gl = this.gl, q = this.spare.pop() || gl.createQuery();
    gl.beginQuery(this.ext.TIME_ELAPSED_EXT, q);
    this.open = { q: q, label: label };
  };
  GpuTimer.prototype.end = function () {
    if (!this.open) return;
    this.gl.endQuery(this.ext.TIME_ELAPSED_EXT);
    this.queue.push(this.open);
    this.open = null;
  };
  /* Marks the end of a frame in the queue, so the per-pass sums add up to frames. */
  GpuTimer.prototype.endFrame = function () {
    if (!this.ext) return;
    this.end();
    this.queue.push(null);
    this.poll();
  };
  GpuTimer.prototype.poll = function () {
    var gl = this.gl, ext = this.ext;
    var disjoint = gl.getParameter(ext.GPU_DISJOINT_EXT);
    while (this.queue.length) {
      var e = this.queue[0];
      if (e === null) {                          // a whole frame has been read back
        this.queue.shift();
        var f = this.frame, sum = 0;
        if (f && !this.bad) {
          for (var k in f) {
            sum += f[k];
            this.ms[k] = this.ms[k] === undefined ? f[k] : this.ms[k] + (f[k] - this.ms[k]) * 0.1;
          }
          this.total = this.total ? this.total + (sum - this.total) * 0.1 : sum;
          if (this.log) { f.total = sum; this.log.push(f); }
        }
        this.frame = null; this.bad = false;
        continue;
      }
      if (!gl.getQueryParameter(e.q, gl.QUERY_RESULT_AVAILABLE)) break;
      var ns = gl.getQueryParameter(e.q, gl.QUERY_RESULT);
      this.queue.shift();
      this.spare.push(e.q);
      if (disjoint) this.bad = true;             // the whole frame goes, not just this pass
      if (!this.frame) this.frame = {};
      this.frame[e.label] = (this.frame[e.label] || 0) + ns / 1e6;
    }
  };

  /* ------------------------------------------------------------------ */

  function Renderer(canvas, cfg) {
    this.canvas = canvas;
    this.W = canvas.width;
    this.H = canvas.height;
    this.pxPerM = cfg.pxPerM;
    this.maxParticles = cfg.maxParticles;
    this.maxDiffuse = cfg.maxDiffuse;

    // First we check support on a throwaway canvas. If webgl2 is requested from the real
    // canvas and then declined, the canvas stays bound to a gl context forever, and the
    // fallback getContext('2d') returns null.
    var why = Renderer.probe();
    if (why) { this.ok = false; this.reason = why; return; }

    var gl = canvas.getContext('webgl2', {
      alpha: false, antialias: false, depth: false, stencil: false,
      preserveDrawingBuffer: false, powerPreference: 'high-performance'
    });
    if (!gl) { this.ok = false; this.reason = 'WebGL2 is unavailable'; return; }
    this.gl = gl;
    gl.getExtension('EXT_color_buffer_float');
    gl.getExtension('OES_texture_float_linear');

    try { this.init(); this.ok = true; }
    catch (e) { this.ok = false; this.reason = e.message; }
  }

  /* Returns the reason for the refusal, or null if everything needed is there. */
  Renderer.probe = function () {
    try {
      var t = document.createElement('canvas');
      t.width = t.height = 1;
      var g = t.getContext('webgl2');
      if (!g) return 'WebGL2 is unavailable';
      if (!g.getExtension('EXT_color_buffer_float'))
        return 'no float buffers (EXT_color_buffer_float)';
      var lose = g.getExtension('WEBGL_lose_context');
      if (lose) lose.loseContext();
      return null;
    } catch (e) { return e.message || 'WebGL2 is unavailable'; }
  };

  Renderer.prototype.init = function () {
    var gl = this.gl, W = this.W, H = this.H;

    this.pScene = program(gl, VS_FULL, FS_SCENE, 'scene');
    this.pSplat = program(gl, VS_SPLAT, FS_SPLAT, 'splat');
    this.pSimpleScene = program(gl, VS_FULL, FS_SIMPLE_SCENE, 'simple scene');
    this.pSimple = program(gl, VS_SIMPLE, FS_SIMPLE, 'simple particles');
    this.pBlur = program(gl, VS_FULL, FS_BLUR, 'blur');
    this.pAbove = program(gl, VS_FULL, FS_ABOVE, 'above');
    this.pWater = program(gl, VS_FULL, FS_WATER, 'water');
    this.pDiffuse = program(gl, VS_DIFFUSE, FS_DIFFUSE, 'diffuse');
    this.pBright = program(gl, VS_FULL, FS_BRIGHT, 'bright');
    this.pBloom = program(gl, VS_FULL, FS_BLOOM, 'bloom');
    this.pPost = program(gl, VS_FULL, FS_POST, 'post');
    this.pNoise = program(gl, VS_FULL, FS_NOISE, 'noise');
    this.timer = new GpuTimer(gl);

    /*
     * The scene is now in a half-float format: in linear light the dark tones take a
     * tiny piece of the range, and eight bits per channel are not enough — steps showed
     * up on the gradients of the background.
     */
    this.scene = makeTarget(gl, W, H, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, gl.LINEAR);
    // where the composite is written before tone mapping: a highlight can well be 50
    this.hdr = makeTarget(gl, W, H, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, gl.LINEAR);
    // the halo is computed at a quarter resolution — it is blurred anyway
    var bw = W >> 2, bh = H >> 2;
    this.bloomA = makeTarget(gl, bw, bh, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, gl.LINEAR);
    this.bloomB = makeTarget(gl, bw, bh, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, gl.LINEAR);
    // the density field and the field of liquid shares are written and blurred as a pair
    // (at FIELD_SCALE of the screen)
    var fw = Math.ceil(W * FIELD_SCALE), fh = Math.ceil(H * FIELD_SCALE);
    this.fieldA = makeTarget(gl, fw, fh, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, gl.LINEAR,
                             { extra: 1 });
    this.fieldB = makeTarget(gl, fw, fh, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, gl.LINEAR,
                             { extra: 1 });
    this.above = makeTarget(gl, W >> 1, H >> 1, gl.R16F, gl.RED, gl.HALF_FLOAT, gl.LINEAR);

    // the SDF of the walls
    this.sdfTex = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, this.sdfTex);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    this.sdfW = 0;

    // geometry: an empty VAO for the fullscreen passes
    this.emptyVao = gl.createVertexArray();

    // a quad for instancing
    var corners = new Float32Array([-1, -1, 1, -1, -1, 1, 1, 1]);
    this.quad = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, this.quad);
    gl.bufferData(gl.ARRAY_BUFFER, corners, gl.STATIC_DRAW);

    // splat: [x, y, vx, vy, foam, mat]
    this.splatData = new Float32Array(this.maxParticles * 6);
    this.splatBuf = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, this.splatBuf);
    gl.bufferData(gl.ARRAY_BUFFER, this.splatData.byteLength, gl.DYNAMIC_DRAW);
    this.splatVao = this.makeInstVao(this.pSplat, this.splatBuf, [
      ['aPos', 2], ['aVel', 2], ['aFoam', 1], ['aMat', 1]], 6);
    this.simpleVao = this.makeInstVao(this.pSimple, this.splatBuf, [
      ['aPos', 2], ['aVel', 2], ['aFoam', 1], ['aMat', 1]], 6);

    // diffuse: [x, y, type, life, size, mat]
    this.diffData = new Float32Array(this.maxDiffuse * 6);
    this.diffBuf = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, this.diffBuf);
    gl.bufferData(gl.ARRAY_BUFFER, this.diffData.byteLength, gl.DYNAMIC_DRAW);
    this.diffVao = this.makeInstVao(this.pDiffuse, this.diffBuf, [
      ['aPos', 2], ['aType', 1], ['aLife', 1], ['aSize', 1], ['aMat', 1]], 6);

    gl.disable(gl.DEPTH_TEST);
    gl.disable(gl.CULL_FACE);

    // the noise table of the water: baked once, then only read (see FS_NOISE)
    var nt = makeTarget(gl, NOISE_N, NOISE_N, gl.RGBA8, gl.RGBA, gl.UNSIGNED_BYTE, gl.LINEAR);
    gl.useProgram(this.pNoise);
    gl.disable(gl.BLEND);
    this.fullscreen(nt);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.deleteFramebuffer(nt.fbo);
    this.noiseTex = nt.tex;
    gl.bindTexture(gl.TEXTURE_2D, nt.tex);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.REPEAT);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.REPEAT);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR_MIPMAP_LINEAR);
    gl.generateMipmap(gl.TEXTURE_2D);
  };

  Renderer.prototype.makeInstVao = function (prog, buf, attrs, stride) {
    var gl = this.gl;
    var vao = gl.createVertexArray();
    gl.bindVertexArray(vao);
    var lc = gl.getAttribLocation(prog, 'aCorner');
    gl.bindBuffer(gl.ARRAY_BUFFER, this.quad);
    gl.enableVertexAttribArray(lc);
    gl.vertexAttribPointer(lc, 2, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, buf);
    var off = 0;
    for (var i = 0; i < attrs.length; i++) {
      var loc = gl.getAttribLocation(prog, attrs[i][0]);
      if (loc >= 0) {
        gl.enableVertexAttribArray(loc);
        gl.vertexAttribPointer(loc, attrs[i][1], gl.FLOAT, false, stride * 4, off * 4);
        gl.vertexAttribDivisor(loc, 1);
      }
      off += attrs[i][1];
    }
    gl.bindVertexArray(null);
    return vao;
  };

  /* The isolevel: how much the field gathers at full packing. We compute it exactly
   * as rho0 in the physics — as a sum over the hexagonal lattice. */
  Renderer.prototype.calibrate = function (dpPx, radiusPx) {
    var s = 0, dy = dpPx * Math.sqrt(3) / 2;
    var rows = Math.ceil(radiusPx / dy) + 1, cols = Math.ceil(radiusPx / dpPx) + 1;
    for (var j = -rows; j <= rows; j++) {
      var off = (Math.abs(j) % 2) ? 0.5 : 0;
      for (var i = -cols; i <= cols; i++) {
        s += splatWeight(j * dy, (i + off) * dpPx, radiusPx, 1);
      }
    }
    this.fullField = s;
    this.iso = s * ISO_FRAC;
    this.splatRadius = radiusPx;
  };

  /* The optics of the liquids is laid out into arrays for the uniforms: 4 liquids,
   * and then the shader mixes them by their shares in a pixel. */
  Renderer.prototype.setMaterials = function (list) {
    var absorb = new Float32Array(12), scatter = new Float32Array(12);
    var foamCol = new Float32Array(12);
    var metal = new Float32Array(4), ior = new Float32Array(4);
    for (var i = 0; i < 4; i++) {
      var m = list[i] || list[0];
      absorb[i * 3] = m.absorb[0]; absorb[i * 3 + 1] = m.absorb[1]; absorb[i * 3 + 2] = m.absorb[2];
      scatter[i * 3] = m.scatter[0]; scatter[i * 3 + 1] = m.scatter[1]; scatter[i * 3 + 2] = m.scatter[2];
      foamCol[i * 3] = m.foamColor[0]; foamCol[i * 3 + 1] = m.foamColor[1];
      foamCol[i * 3 + 2] = m.foamColor[2];
      metal[i] = m.metal; ior[i] = m.ior;
    }
    this.matUniforms = { absorb: absorb, scatter: scatter, foamCol: foamCol,
                         metal: metal, ior: ior };
  };

  Renderer.prototype.uploadSdf = function (solid) {
    var gl = this.gl;
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, this.sdfTex);
    if (this.sdfW !== solid.nx || this.sdfH !== solid.ny) {
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.R32F, solid.nx, solid.ny, 0, gl.RED, gl.FLOAT, solid.dist);
      this.sdfW = solid.nx; this.sdfH = solid.ny;
    } else {
      gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, solid.nx, solid.ny, gl.RED, gl.FLOAT, solid.dist);
    }
    this.sceneDirty = true;
  };

  Renderer.prototype.fullscreen = function (target) {
    var gl = this.gl;
    if (target) { gl.bindFramebuffer(gl.FRAMEBUFFER, target.fbo); gl.viewport(0, 0, target.w, target.h); }
    else { gl.bindFramebuffer(gl.FRAMEBUFFER, null); gl.viewport(0, 0, this.W, this.H); }
    gl.bindVertexArray(this.emptyVao);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
  };

  Renderer.prototype.drawSimple = function (fluid, p) {
    var gl = this.gl, W = this.W, H = this.H, u;

    // the CPU side first: a timer query would count the GPU waiting for it as GPU time
    var n = Math.min(fluid.n, this.maxParticles), d = this.splatData;
    for (var i = 0, k = 0; i < n; i++) {
      d[k++] = fluid.px[i]; d[k++] = fluid.py[i];
      d[k++] = 0; d[k++] = 0; d[k++] = 0;
      d[k++] = fluid.mat ? fluid.mat[i] : 0;
    }
    this.timer.begin('scene');

    // The background and the walls: one SDF sample per pixel, with no intermediate buffers.
    gl.useProgram(this.pSimpleScene);
    u = this.pSimpleScene._u;
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.sdfTex);
    gl.uniform1i(u.uSdf, 0);
    gl.uniform2f(u.uRes, W, H);
    gl.uniform1f(u.uPxPerM, this.pxPerM);
    gl.disable(gl.BLEND);
    this.fullscreen(null);

    // The particles are drawn straight to the screen as flat coloured circles.
    this.timer.begin('particles');
    gl.bindBuffer(gl.ARRAY_BUFFER, this.splatBuf);
    gl.bufferSubData(gl.ARRAY_BUFFER, 0, d, 0, n * 6);
    if (n > 0) {
      gl.useProgram(this.pSimple);
      u = this.pSimple._u;
      gl.uniform2f(u.uRes, W, H);
      gl.uniform1f(u.uPxPerM, this.pxPerM);
      gl.uniform1f(u.uRadius, (fluid.dp || 0.05) * this.pxPerM * 0.62);
      gl.bindVertexArray(this.simpleVao);
      gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, n);
    }
    gl.bindVertexArray(null);
    // the fire (gas.js), blended over
    if (this.fire && this.fire.visible()) {
      this.timer.begin('fire');
      this.fire.overlay(p || {});
    }
    this.timer.endFrame();
  };

  Renderer.prototype.draw = function (fluid, diffuse, p) {
    var gl = this.gl, W = this.W, H = this.H, u, i, k;
    var T = this.timer;

    // ---- 0. the CPU side first: a timer query counts the GPU waiting for it ----
    var n = fluid.n, d = this.splatData;
    if (n > this.maxParticles) n = this.maxParticles;
    var fmat = fluid.mat;
    for (i = 0, k = 0; i < n; i++) {
      d[k++] = fluid.px[i]; d[k++] = fluid.py[i];
      d[k++] = fluid.vx[i]; d[k++] = fluid.vy[i];
      d[k++] = fluid.foam[i]; d[k++] = fmat ? fmat[i] : 0;
    }
    var dn = diffuse ? Math.min(diffuse.n, this.maxDiffuse) : 0;
    if (dn > 0) {
      var dd = this.diffData, dmat = diffuse.mat;
      for (i = 0, k = 0; i < dn; i++) {
        dd[k++] = diffuse.px[i]; dd[k++] = diffuse.py[i];
        dd[k++] = diffuse.type[i];
        dd[k++] = diffuse.life[i] / (diffuse.life0[i] || 1);
        dd[k++] = diffuse.size[i];
        dd[k++] = dmat ? dmat[i] : 0;
      }
    }
    T.begin('scene');

    // ---- 1. the scene (redrawn when the walls or the light have changed) ----
    if (this._bl !== p.backLight || this._fl !== p.fill) {
      this._bl = p.backLight; this._fl = p.fill; this.sceneDirty = true;
    }
    if (this.sceneDirty) {
      gl.useProgram(this.pScene);
      u = this.pScene._u;
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.sdfTex);
      gl.uniform1i(u.uSdf, 0);
      gl.uniform2f(u.uRes, W, H);
      gl.uniform1f(u.uPxPerM, this.pxPerM);
      gl.uniform2f(u.uSdfTexel, 1 / this.sdfW, 1 / this.sdfH);
      gl.uniform1f(u.uBackLight, p.backLight);
      gl.uniform1f(u.uFill, p.fill);
      gl.disable(gl.BLEND);
      this.fullscreen(this.scene);
      this.sceneDirty = false;
    }

    // ---- 2. the splat of the particles into the float field ----
    T.begin('splat');
    gl.bindBuffer(gl.ARRAY_BUFFER, this.splatBuf);
    gl.bufferSubData(gl.ARRAY_BUFFER, 0, d, 0, n * 6);

    // The vertex shader works in screen pixels: clip space lands on whatever viewport
    // is bound, so the blobs come out the same size on the smaller target.
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fieldA.fbo);
    gl.viewport(0, 0, this.fieldA.w, this.fieldA.h);
    gl.clearColor(0, 0, 0, 0);
    gl.clear(gl.COLOR_BUFFER_BIT);
    if (n > 0) {
      gl.useProgram(this.pSplat);
      u = this.pSplat._u;
      gl.uniform2f(u.uRes, W, H);
      gl.uniform1f(u.uPxPerM, this.pxPerM);
      gl.uniform1f(u.uRadius, this.splatRadius);
      gl.uniform1f(u.uStretch, p.stretch);
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.ONE, gl.ONE);
      gl.bindVertexArray(this.splatVao);
      gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, n);
      gl.disable(gl.BLEND);
    }

    // ---- 3. the blur of the field ----
    T.begin('blur');
    var passes = p.smooth | 0;
    var src = this.fieldA, dst = this.fieldB;
    gl.useProgram(this.pBlur);
    u = this.pBlur._u;
    gl.uniform1i(u.uSrc, 0); gl.uniform1i(u.uSrcMat, 1);
    for (var b = 0; b < passes; b++) {
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, src.tex);
      gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, src.tex2);
      gl.uniform2f(u.uDir, 1, 0); gl.uniform2f(u.uSrcRes, src.w, src.h);
      this.fullscreen(dst);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, dst.tex);
      gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, dst.tex2);
      gl.uniform2f(u.uDir, 0, 1); gl.uniform2f(u.uSrcRes, src.w, src.h);
      this.fullscreen(src);
    }
    var field = src;

    // ---- 4. how much water is above ----
    T.begin('above');
    gl.useProgram(this.pAbove);
    u = this.pAbove._u;
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, field.tex);
    gl.uniform1i(u.uField, 0);
    gl.uniform2f(u.uRes, this.above.w, this.above.h);
    gl.uniform1f(u.uIso, this.iso);
    gl.uniform1f(u.uMPerPx, 1 / this.pxPerM);
    this.fullscreen(this.above);

    // ---- 5. the water composite ----
    T.begin('water');
    gl.useProgram(this.pWater);
    u = this.pWater._u;
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, field.tex);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.scene.tex);
    gl.activeTexture(gl.TEXTURE2); gl.bindTexture(gl.TEXTURE_2D, this.above.tex);
    gl.activeTexture(gl.TEXTURE3); gl.bindTexture(gl.TEXTURE_2D, field.tex2);
    gl.activeTexture(gl.TEXTURE4); gl.bindTexture(gl.TEXTURE_2D, this.noiseTex);
    gl.uniform1i(u.uNoise, 4);
    gl.uniform1i(u.uField, 0); gl.uniform1i(u.uScene, 1); gl.uniform1i(u.uAbove, 2);
    gl.uniform1i(u.uMat, 3);
    if (this.matUniforms) {
      var mu = this.matUniforms;
      gl.uniform3fv(u['uAbsorbK[0]'], mu.absorb);
      gl.uniform3fv(u['uScatterK[0]'], mu.scatter);
      gl.uniform3fv(u['uFoamCol[0]'], mu.foamCol);
      gl.uniform4fv(u.uMetal, mu.metal);
      gl.uniform4fv(u.uIor, mu.ior);
    }
    gl.uniform2f(u.uRes, W, H);
    gl.uniform1f(u.uIso, this.iso);
    gl.uniform1f(u.uFull, this.fullField);
    gl.uniform1f(u.uTankDepth, p.tankDepth);
    gl.uniform1f(u.uAbsorb, p.absorb);
    gl.uniform1f(u.uScatter, p.scatter);
    gl.uniform1f(u.uRefract, p.refract);
    gl.uniform1f(u.uHeight, p.height);
    gl.uniform1f(u.uFoamAmt, p.foam);
    gl.uniform1f(u.uSpec, p.specular);
    gl.uniform1f(u.uBlur, p.blur);
    gl.uniform1f(u.uRipple, p.ripple);
    gl.uniform1f(u.uFoamLight, p.foamLight);
    gl.uniform1f(u.uTime, p.time);
    gl.disable(gl.BLEND);
    this.fullscreen(this.hdr);       // not to the screen but into the HDR buffer

    // ---- 6. spray, foam, bubbles ----
    T.begin('spray');
    if (dn > 0) {
      gl.bindBuffer(gl.ARRAY_BUFFER, this.diffBuf);
      gl.bufferSubData(gl.ARRAY_BUFFER, 0, dd, 0, dn * 6);
      gl.useProgram(this.pDiffuse);
      u = this.pDiffuse._u;
      gl.uniform2f(u.uRes, W, H);
      gl.uniform1f(u.uPxPerM, this.pxPerM);
      gl.uniform1f(u.uScale, p.diffuseScale);
      gl.uniform1f(u.uLight, p.foamLight);
      if (this.matUniforms) {
        gl.uniform3fv(u['uFoamCol[0]'], this.matUniforms.foamCol);
        gl.uniform4fv(u.uMetalD, this.matUniforms.metal);
      }
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
      gl.bindFramebuffer(gl.FRAMEBUFFER, this.hdr.fbo);
      gl.viewport(0, 0, W, H);
      gl.bindVertexArray(this.diffVao);
      gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, dn);
      gl.disable(gl.BLEND);
    }
    gl.bindVertexArray(null);

    // ---- 6b. the fire (gas.js): over everything behind it, before the bloom ----
    var lit = this.hdr;
    if (this.fire && this.fire.visible()) {
      T.begin('fire');
      if (!this.hdr2) this.hdr2 = makeTarget(gl, W, H, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, gl.LINEAR);
      this.fire.composite(this.hdr.tex, this.hdr2, p);
      lit = this.hdr2;
    }

    // ---- 7. the halo from the highlights ----
    T.begin('bloom');
    var bw = this.bloomA.w, bh = this.bloomA.h;
    gl.useProgram(this.pBright);
    u = this.pBright._u;
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, lit.tex);
    gl.uniform1i(u.uSrc, 0);
    gl.uniform2f(u.uSrcRes, W, H);
    gl.uniform1f(u.uThresh, p.bloomThresh);
    this.fullscreen(this.bloomA);

    gl.useProgram(this.pBloom);
    u = this.pBloom._u;
    gl.uniform1i(u.uSrc, 0);
    gl.uniform2f(u.uSrcRes, bw, bh);
    for (var q = 0; q < 2; q++) {
      gl.bindTexture(gl.TEXTURE_2D, this.bloomA.tex);
      gl.uniform2f(u.uDir, 1, 0);
      this.fullscreen(this.bloomB);
      gl.bindTexture(gl.TEXTURE_2D, this.bloomB.tex);
      gl.uniform2f(u.uDir, 0, 1);
      this.fullscreen(this.bloomA);
    }

    // ---- 8. tone mapping to the screen ----
    T.begin('post');
    gl.useProgram(this.pPost);
    u = this.pPost._u;
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, lit.tex);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.bloomA.tex);
    gl.uniform1i(u.uSrc, 0); gl.uniform1i(u.uBloom, 1);
    gl.uniform2f(u.uRes, W, H);
    gl.uniform1f(u.uExposure, p.exposure);
    gl.uniform1f(u.uBloomAmt, p.bloom);
    gl.uniform1f(u.uVignette, p.vignette);
    this.fullscreen(null);
    T.endFrame();
  };

  return {
    Renderer: Renderer,
    // for gas.js, which renders with the same context
    util: { program: program, makeTarget: makeTarget, VS_FULL: VS_FULL },
    // exposed outwards so that the test can compute the field by the same formulas
    splat: {
      K: SPLAT_K, EDGE: SPLAT_EDGE, STRETCH_CAP: STRETCH_CAP,
      ISO_FRAC: ISO_FRAC, COVER_LO: COVER_LO, COVER_HI: COVER_HI,
      weight: splatWeight, stretchOf: stretchOf,
      calibrate: function (dpPx, radiusPx) {
        var o = {};
        Renderer.prototype.calibrate.call(o, dpPx, radiusPx);
        return o;
      }
    }
  };
}));
