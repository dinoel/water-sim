/*
 * solver.js — Position Based Fluids (Macklin & Müller, SIGGRAPH 2013), 2D.
 *
 * No DOM access at all: the file loads both in a browser and in node (the tests).
 *
 * The physics:
 *   - incompressibility through projection of the density constraint C_i = rho_i/rho0 - 1
 *   - Poly6 / Spiky kernels in TWO-DIMENSIONAL normalisation (4/(pi h^8), grad -30/(pi h^5))
 *   - rho0 is not hardcoded but measured on hexagonal packing at start-up,
 *     so the particle spacing dp and the kernel radius h can be changed freely
 *   - artificial pressure s_corr (the fight against tensile instability)
 *   - XSPH viscosity, vorticity confinement (restoring the vorticity that was lost)
 *   - cohesion and the curvature term after Akinci — droplets, meniscus, surface tension
 *   - adhesion to the walls: water wets a surface and runs down it
 *   - the boundary: SDF plus an analytic boundary term for the density. The liquid
 *     missing behind a wall is computed as an integral of the kernel over the half-plane —
 *     the table is computed numerically at initialisation, so the pressure at a wall is
 *     physically correct rather than fitted by eye
 *   - continuous collision detection (a march along the SDF): fast droplets do not
 *     slip through thin walls
 *
 * Performance: every frame the particles are physically reordered by grid cells —
 * neighbours lie next to each other in memory, and the cache hits.
 *
 * SI units: metres, seconds, g = 9.81 m/s². The particle mass m = 1 (nominal),
 * rho0 is a surface density in 2D; the forces that depend on mass have their own
 * dimensionless coefficients.
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else root.WaterSolver = factory();
}(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // The ceiling on the number of neighbours. At h = 2.2*dp equilibrium packing gives ~16,
  // and up to 21 was observed in impacts and compression — 32 leaves room to spare while
  // keeping the neighbour lists twice as compact in the cache.
  var MAXN = 32;
  var MAX_SLOTS = 32;      // the ceiling on the number of worker threads
  var SLOT_STRIDE = 16;    // 16 * 4 bytes = a cache line per thread
  var SQRT3_2 = Math.sqrt(3) / 2;
  /*
   * Heat. A particle is 4.7 cm across, and whether oil ignites is decided in the top
   * millimetre of it, so every particle carries the temperature of its body and a short
   * profile under its free surface: SKIN_N nodes, finest at the top (fire.js).
   */
  var SKIN_N = 4;
  var T_AMBIENT = 293.15;     // K

  /* ------------------------------------------------------------------ */
  /* The boundary table: what fraction of the kernel is cut off by a half-plane standing
   * at a distance d from the particle. missing(d) = int_{x < -d} W dA / int W dA.       */
  function buildBoundaryTable(h, samples) {
    samples = samples || 256;
    var k6 = 4 / (Math.PI * Math.pow(h, 8));
    var h2 = h * h, M = 512;
    var lin = new Float32Array(samples + 1);
    var i, j;
    for (i = 0; i <= samples; i++) {
      var x = -h + 2 * h * i / samples;
      var ymax = Math.sqrt(Math.max(0, h2 - x * x));
      var s = 0, dy = 2 * ymax / M;
      for (j = 0; j <= M; j++) {
        var y = -ymax + dy * j;
        var r2 = x * x + y * y;
        if (r2 < h2) {
          var t = h2 - r2, w = k6 * t * t * t;
          s += (j === 0 || j === M) ? 0.5 * w : w;
        }
      }
      lin[i] = s * dy;
    }
    var cum = new Float32Array(samples + 1), acc = 0, dx = 2 * h / samples;
    for (i = 0; i <= samples; i++) {
      if (i > 0) acc += 0.5 * (lin[i] + lin[i - 1]) * dx;
      cum[i] = acc;
    }
    var total = cum[samples] || 1;
    var tbl = new Float32Array(samples + 1);
    for (i = 0; i <= samples; i++) {
      var d = -h + 2 * h * i / samples;
      var f = (-d + h) / (2 * h) * samples;
      var i0 = Math.max(0, Math.min(samples, Math.floor(f)));
      var i1 = Math.min(samples, i0 + 1);
      var tt = f - i0;
      tbl[i] = (cum[i0] * (1 - tt) + cum[i1] * tt) / total;
    }
    return { table: tbl, samples: samples, h: h };
  }

  /* ------------------------------------------------------------------ */
  /*
   * The memory arena. In single-threaded mode the arrays are ordinary ones; in
   * multi-threaded mode they are carved out of a shared SharedArrayBuffer so that the
   * workers see the very same data without copying. The size is computed in advance: if
   * the formula diverges from the actual allocations, the arena fails with an error at
   * once instead of quietly handing out overlapping pieces.
   */
  function Arena(bytes) {
    var SAB = (typeof SharedArrayBuffer !== 'undefined') ? SharedArrayBuffer : ArrayBuffer;
    this.buf = new SAB(bytes);
    this.off = 0;
    this.shared = (SAB !== ArrayBuffer);
  }
  Arena.prototype._take = function (n, bytesPer) {
    var need = n * bytesPer;
    if (this.off + need > this.buf.byteLength)
      throw new Error('the memory arena is exhausted: needed ' + (this.off + need) +
                      ', allocated ' + this.buf.byteLength);
    var o = this.off; this.off += need;
    return o;
  };
  Arena.prototype.f32 = function (n) { return new Float32Array(this.buf, this._take(n, 4), n); };
  Arena.prototype.i32 = function (n) { return new Int32Array(this.buf, this._take(n, 4), n); };

  /* ------------------------------------------------------------------ */
  /* Materials                                                           */

  var MAX_MAT = 8;
  var MAT_STRIDE = 16;        // a slot per material, with room to spare and on a cache line
  // the indices inside a slot
  var M_GSCALE = 0, M_VISC = 1, M_COH = 2, M_CURV = 3,
      M_ADH = 4, M_FRIC = 5, M_FOAM = 6, M_FOAMLIFE = 7, M_DRAG = 8;

  /*
   * The properties are taken as the real ones, in SI units. The conversion into solver
   * coefficients is below, and it is honestly spelled out wherever it is not linear.
   *
   *              density  viscosity(Pa·s)  tension(N/m)   contact angle
   *   water        998        0.0010          0.072         ~20° (wets)
   *   oil          915        0.0800          0.032         ~10° (wets strongly)
   *   beer        1010        0.0018          0.045         ~25°
   *   mercury    13534        0.0015          0.486        ~140° (does NOT wet)
   *
   * Mercury is 13.6 times heavier than water and yet more fluid than it: its kinematic
   * viscosity is 1.1e-7 against 1.0e-6 for water. Oil is the opposite — 8.7e-5, almost a
   * hundred times thicker than water.
   *
   * The thermal block, for fire.js: conductivity k (W/m·K), heat capacity c (J/kg·K),
   * Tb the temperature at which the surface stops heating and only boils off, Lv the heat
   * that takes per kg, hv = ΔH_vap·M/R (K) for the vapour pressure below Tb, M the molar
   * mass (kg/mol) and emis the emissivity of the surface.
   *
   * Olive oil does not boil: from about 400 °C it decomposes, and its vapour is the
   * products. Tb = 673 K stands for that and Lv is the energy cost per kg.
   * The vapour is a 100 g/mol surrogate. Its effective pressure curve is fitted
   * separately from the decomposition energy. A burning pool pays that energy, and
   * also the 0.75 MJ/kg it takes to warm the oil from the room to Tb, which the profile
   * under the surface accounts for by itself; ~1 MJ/kg in all, which under the 30-40
   * kW/m² a large flame gives back is the ~35 g/m²·s measured for edible and heavy oils.
   * hv is chosen so that the vapour above the surface reaches the lower flammability
   * limit of heavy hydrocarbons (~45 g/m³) at 315 °C — the flash point of olive oil.
   */
  var MATERIALS = [
    {
      key: 'water', name: 'Water', density: 998,
      visc: 0.06, coh: 5.0, curv: 0.12, adh: 0.20, fric: 0.05,
      foam: 5, foamLife: 0.7, drag: 0.02,
      // 1/m, the real absorption coefficients of water
      absorb: [0.45, 0.075, 0.025], scatter: [0.030, 0.055, 0.085],
      ior: 1.333, metal: 0, rough: 0.0,
      foamColor: [0.93, 0.96, 0.99],
      thermal: { k: 0.60, c: 4186, Tb: 373.15, Lv: 2.257e6, hv: 4890, M: 0.018, emis: 0.96 }
    },
    {
      key: 'oil', name: 'Oil', density: 915,
      visc: 0.55, coh: 2.2, curv: 0.10, adh: 0.34, fric: 0.10,
      foam: 0.8, foamLife: 0.25, drag: 0.05,
      // olive: yellow-green, it kills the blue almost outright
      absorb: [0.30, 0.16, 2.40], scatter: [0.10, 0.09, 0.025],
      ior: 1.47, metal: 0, rough: 0.0,
      foamColor: [0.90, 0.86, 0.62],
      thermal: { k: 0.17, c: 1970, Tb: 673, Lv: 0.30e6, hv: 17800, M: 0.100, emis: 0.95,
                 fuel: true }
    },
    {
      key: 'beer', name: 'Beer', density: 1010,
      visc: 0.07, coh: 3.1, curv: 0.12, adh: 0.22, fric: 0.05,
      // the foam is stabilised by protein: it builds up fast and lives long
      foam: 14, foamLife: 5.0, drag: 0.02,
      absorb: [0.42, 0.95, 3.20], scatter: [0.09, 0.05, 0.015],
      ior: 1.34, metal: 0, rough: 0.0,
      foamColor: [0.97, 0.94, 0.86],
      // five per cent of alcohol does not make it burn: it boils like water
      thermal: { k: 0.58, c: 4050, Tb: 373.15, Lv: 2.26e6, hv: 4890, M: 0.018, emis: 0.96 }
    },
    {
      key: 'mercury', name: 'Mercury', density: 13534,
      // the tension is 6.75 times that of water, it does not wet the walls at all —
      // the adhesion is negative, hence the beads and the convex meniscus
      visc: 0.03, coh: 33.0, curv: 0.30, adh: -0.40, fric: 0.02,
      foam: 0, foamLife: 0.2, drag: 0.01,
      absorb: [0, 0, 0], scatter: [0, 0, 0],
      ior: 1.0, metal: 1, rough: 0.06,
      foamColor: [0.85, 0.85, 0.88],
      // a polished metal: it hardly radiates and hardly absorbs radiation
      thermal: { k: 8.3, c: 140, Tb: 630, Lv: 0.295e6, hv: 7110, M: 0.2006, emis: 0.10 }
    }
  ];

  var REF_DENSITY = 998;      // everything is computed relative to water

  /*
   * The gain on the weight difference and its bounds.
   *
   * For a drop of oil of radius 0.28 m in water the theory gives a rise speed of the
   * order of sqrt(A*g*L) = 0.34 m/s (Atwood number A = 0.043) — that is, stratification
   * within a few seconds. The scheme, with a linear difference, gave 3 cm in 15 seconds:
   * numerical dissipation strangles the rise by roughly a factor of a hundred. It has
   * been checked that the viscosity is not to blame (lowering it tenfold speeds the rise
   * up only twofold) but the dissipation in the solver itself.
   *
   * So the difference is multiplied by GAIN. This is compensation for the damping, not
   * embellishment: with it the outcome becomes physically correct — the oil floats up
   * and gathers on top, as it should. The signs and the order of the densities stay the
   * real ones.
   */
  var BUOY_GAIN = 4;
  var GSCALE_MAX = 3;         // the ceiling on "heavier than the surroundings"
  var GSCALE_MIN = -0.75;     // and on "lighter"

  /*
   * How much more weakly the particles of DIFFERENT liquids hold on to each other.
   * This is immiscibility itself: like attracts like more strongly than the other,
   * so oil and water gather into separate layers on their own. The mechanism is the
   * same as in nature — the difference in interfacial tension.
   */
  var MIX_COHESION = 0.15;

  /*
   * How many bytes the arena needs. The list must match the allocations in the
   * constructor — on a mismatch the arena will throw an exception on the very first
   * run, so the mistake does not go unnoticed.
   */
  Fluid.arenaBytes = function (m, cells) {
    var f32 = 26 * m + 2 * m * MAXN + 2 * MAX_SLOTS * SLOT_STRIDE
            + MAX_MAT * MAT_STRIDE + (2 + 2 * SKIN_N) * m;
    var i32 = 6 * m + m * MAXN + 2 * cells;
    return (f32 + i32) * 4 + 64;
  };

  function Fluid(cfg) {
    this.width = cfg.width;                 // the width of the domain, m
    this.height = cfg.height;               // the height of the domain, m
    this.dp = cfg.spacing;                  // the equilibrium distance between particles
    this.h = cfg.h || this.dp * 2.2;        // the kernel radius (~14 neighbours in 2D)
    this.max = cfg.maxParticles || 20000;
    this.solid = cfg.solid || null;

    // --- the parameters, all of them changeable on the fly ---
    this.gravityX = 0;
    this.gravityY = 9.81;
    // The threshold is strict: fewer than about 9 projections per frame and a deep column
    // of water does not converge and starts to "boil", throwing particles upwards.
    // Substeps matter more than iterations here (they tie the velocities to the positions).
    this.iterations = 3;
    this.substeps = 3;
    // The softness of the density constraint. It had been lowered to 1e-4 for the long
    // U-pipe, which held a residual head of a few centimetres at 3e-4; with the pipe
    // work gone the two are indistinguishable on ordinary scenes — a 600-step dam break
    // gives 2.82% against 2.86% mean compression — so the original value stands.
    this.relax = 3.0e-4;      // CFM relaxation, in fractions of the typical sum of gradients
    this.sor = 1.2;           // over-relaxation of the position correction (>1.4 is unstable)
    this.maxCorrection = 0.35;// the ceiling on the correction per iteration, in fractions of dp
    /*
     * How much the liquid is allowed to "pull" on itself. 0 means pressure only under
     * compression (a free surface is guaranteed not to stick to itself), but then a jet
     * that has picked up speed cannot draw itself together by continuity and simply
     * thins out instead of narrowing.
     */
    this.tensionLimit = 0;
    this.sCorrK = 1.0e-4;     // artificial pressure
    this.sCorrDq = 0.25;      // in fractions of h
    this.viscosity = 0.06;    // XSPH
    this.vorticity = 0.35;    // vorticity confinement
    /*
     * Surface tension. It is also what holds a falling jet together: at 0.4 the jet thinned
     * out threefold (rho dropped to 0.28 of rho0) and spread apart, while at 5 it holds
     * rho~0.9 and narrows — as continuity requires. It does not spoil the free surface of
     * the pool in doing so: the flatness and the drift do not change, and a droplet in
     * weightlessness becomes round (elongation 1.74 -> 1.13).
     */
    this.cohesion = 5.0;      // m/s² per neighbour
    this.curvature = 0.12;    // the Akinci curvature term
    this.adhesion = 0.20;     // sticking to the walls
    this.friction = 0.05;     // friction against a wall
    this.foamRate = 5;        // the rate at which foaming builds up
    this.buoyancy = BUOY_GAIN;
    this.wetClimb = 8.0;      // the contact line force (limited to a fraction of g below)
    this.maxSpeed = 26;       // m/s, a safety clamp
    this.drag = 0.02;         // air drag, 1/s

    this.n = 0;
    this.gridN = 0;
    var m = this.max;

    // --- the neighbour grid (the sizes are needed before allocating memory) ---
    this.cell = this.h;
    this.gnx = Math.max(1, Math.ceil(this.width / this.cell) + 2);
    this.gny = Math.max(1, Math.ceil(this.height / this.cell) + 4);
    var cells = this.gnx * this.gny + 1;

    // All the solver arrays are allocated from one arena: in multi-threaded mode this is
    // a shared SharedArrayBuffer, and the workers operate on the very same data.
    var A = cfg.arena || new Arena(Fluid.arenaBytes(m, cells));
    this.arena = A;
    var f32 = function (k) { return A.f32(k); }, i32 = function (k) { return A.i32(k); };

    this.px = f32(m); this.py = f32(m);
    this.qx = f32(m); this.qy = f32(m);          // the predicted ones
    this.vx = f32(m); this.vy = f32(m);
    this.dx = f32(m); this.dy = f32(m);
    this.rho = f32(m);
    this.lam = f32(m);
    this.omg = f32(m);
    this.nrmX = f32(m); this.nrmY = f32(m);
    this.bd = f32(m);                 // the boundary density
    this.bg = f32(m);                 // its derivative with respect to distance
    this.bnx = f32(m); this.bny = f32(m);
    this.bdist = f32(m);
    this.foam = f32(m);
    this.mat = i32(m);                // which liquid is in this particle
    this.temp = f32(m);               // the temperature of its body, K
    this.skin = f32(m * SKIN_N);      // the profile under its free surface, K (fire.js)
    this.burnt = f32(m);              // the fraction that has boiled or burnt off
    /*
     * The table of liquid properties lies in the same shared memory as the particles:
     * the worker threads read it directly, with no message passing.
     */
    this.matParams = f32(MAX_MAT * MAT_STRIDE);

    this.nbr = i32(m * MAXN);
    this.ncount = i32(m);
    // A per-iteration cache: the kernel gradient coefficient and the ready-made artificial
    // pressure term. The positions do not change between the two passes of one iteration,
    // so the second pass does not recompute the root and the kernel from scratch.
    this.gmC = f32(m * MAXN);
    this.scC = f32(m * MAXN);

    // the permutation buffers
    this._sx = f32(m); this._sy = f32(m);
    this._sqx = f32(m); this._sqy = f32(m);
    this._svx = f32(m); this._svy = f32(m);
    this._sf = f32(m);
    this._smat = i32(m);
    this._sskin = f32(m * SKIN_N);
    this.perm = i32(m);
    this.cellOf = i32(m);
    /*
     * The list of near-wall particles. Each thread writes into its own section, starting
     * at its first index: the length of a section is guaranteed to be no greater than the
     * number of particles of that thread, so there can be no overlaps.
     */
    this.near = i32(m);
    /*
     * The thread counters are spaced 64 bytes apart (SLOT_STRIDE): if they were placed
     * back to back, all the threads would write into one cache line, and every write
     * would take it away from the neighbours — false sharing.
     */
    this.nearN = i32(MAX_SLOTS * SLOT_STRIDE);   // the length of the section for a thread
    this.compAcc = f32(MAX_SLOTS * SLOT_STRIDE); // partial sums of the compression

    this.gcount = i32(cells);
    this.gstart = i32(cells);

    // --- the kernel constants (2D!) ---
    this.k6 = 4 / (Math.PI * Math.pow(this.h, 8));
    this.kSpiky = -30 / (Math.PI * Math.pow(this.h, 5));
    /*
     * The gradient is taken from Spiky, even though the root and the division in it are
     * the most expensive operation of the hot loop. Replacing it with the Poly6 gradient
     * (-6*k6*(h^2-r^2)^2 * r_vec) removes both the root and the division and gives 21% of
     * speed, but a check showed the price: the minimum distance between neighbours drops
     * to 0.02*dp, that is, the particles stick together into coincident pairs, and a
     * column of water falls apart. The reason is common to all such kernels: a gradient of
     * the form "a polynomial in r^2 multiplied by r_vec" vanishes as r->0, and at small
     * distances there is simply no repulsion. In Spiky the 1/r factor preserves it.
     */

    this.rho0 = this.measureRestDensity();
    this.gradSumSq0 = this.measureGradSumSq();
    this.wDq = this.poly6(this.sCorrDq * this.h);

    var bt = buildBoundaryTable(this.h, 256);
    this.bTable = bt.table; this.bSamples = bt.samples;
    this.wallOffset = this.measureWallOffset();

    this._probe = [0, 0];
    /*
     * Per-material XSPH blend, rescaled for the current step (see phaseForces2).
     * Scratch, recomputed every step from the shared table — so a worker thread
     * having its own copy is harmless.
     */
    this._viscEff = new Float64Array(MAX_MAT);
    this.stats = { compression: 0 };
    this.setMaterials(cfg.materials || MATERIALS);
  }

  /*
   * Fill the table of liquid properties. Called both at start-up and when the user moves
   * the sliders. The writes need no atomicity: the values change smoothly, and one frame
   * with a mixed set is physically harmless.
   */
  /*
   * The reference for the buoyancy force is the weight of the MEDIAN liquid, not the mean.
   *
   * The mean will not do: mercury is 13.6 times heavier than water and on its own drags
   * the mean so far that both oil and water turn out five times lighter than the
   * reference and both hit the limiter — the difference between them vanishes, and the
   * layers settle in a random order. The median is insensitive to such outliers: with
   * water and oil the reference becomes one of them, and with pure mercury it becomes
   * mercury (and then it gets exactly g, as a lone liquid should).
   *
   * It is computed from the particle count of each liquid, so this is one pass plus
   * sorting four numbers.
   */
  Fluid.prototype.updateAmbient = function () {
    var n = this.n, mat = this.mat, mp = this.matParams;
    if (n === 0) { this.ambientG = 1; return 1; }
    var cnt = this._matCount || (this._matCount = new Int32Array(MAX_MAT));
    cnt.fill(0);
    for (var i = 0; i < n; i++) cnt[mat[i]]++;
    var order = [];
    for (var m = 0; m < MAX_MAT; m++) if (cnt[m]) order.push(m);
    order.sort(function (a, b) {
      return mp[a * MAT_STRIDE + M_GSCALE] - mp[b * MAT_STRIDE + M_GSCALE];
    });
    var half = n * 0.5, acc = 0, med = 1;
    for (var k = 0; k < order.length; k++) {
      med = mp[order[k] * MAT_STRIDE + M_GSCALE];
      acc += cnt[order[k]];
      if (acc >= half) break;
    }
    this.ambientG = med;
    return med;
  };

  Fluid.prototype.setMaterials = function (list) {
    var p = this.matParams;
    this.materials = list;
    for (var i = 0; i < list.length && i < MAX_MAT; i++) {
      var m = list[i], o = i * MAT_STRIDE;
      // the weight relative to water: >1 sinks, <1 floats up. The real one is stored,
      // and the gain and the limiting are applied later in the hot loop.
      p[o + M_GSCALE] = m.density / REF_DENSITY;
      p[o + M_VISC] = m.visc;
      p[o + M_COH] = m.coh;
      p[o + M_CURV] = m.curv;
      p[o + M_ADH] = m.adh;
      p[o + M_FRIC] = m.fric;
      p[o + M_FOAM] = m.foam;
      p[o + M_FOAMLIFE] = m.foamLife;
      p[o + M_DRAG] = m.drag;
    }
  };

  Fluid.prototype.poly6 = function (r) {
    if (r >= this.h) return 0;
    var t = this.h * this.h - r * r;
    return this.k6 * t * t * t;
  };

  /* rho0 is measured rather than prescribed: the sum of the kernel over ideal hexagonal
   * packing with spacing dp. The kernel and the particle spacing agree for any dp/h. */
  Fluid.prototype.measureRestDensity = function () {
    var s = 0, h = this.h, dp = this.dp, h2 = h * h;
    var rows = Math.ceil(h / (dp * SQRT3_2)) + 2;
    var cols = Math.ceil(h / dp) + 2;
    for (var j = -rows; j <= rows; j++) {
      var off = (Math.abs(j) % 2) ? 0.5 : 0;
      for (var i = -cols; i <= cols; i++) {
        var x = (i + off) * dp, y = j * dp * SQRT3_2;
        var r2 = x * x + y * y;
        if (r2 < h2) { var t = h2 - r2; s += this.k6 * t * t * t; }
      }
    }
    return s;
  };

  /* The typical sum_k |grad_k C_i|^2 on equilibrium packing: it turns the CFM relaxation
   * into a dimensionless fraction that does not depend on the scale. */
  Fluid.prototype.measureGradSumSq = function () {
    var h = this.h, dp = this.dp, ks = this.kSpiky;
    var rows = Math.ceil(h / (dp * SQRT3_2)) + 2;
    var cols = Math.ceil(h / dp) + 2;
    var sgx = 0, sgy = 0, sum = 0;
    for (var j = -rows; j <= rows; j++) {
      var off = (Math.abs(j) % 2) ? 0.5 : 0;
      for (var i = -cols; i <= cols; i++) {
        var x = (i + off) * dp, y = j * dp * SQRT3_2;
        var r = Math.sqrt(x * x + y * y);
        if (r < 1e-9 || r >= h) continue;
        var t = h - r, gm = ks * t * t / r;
        var gx = gm * x, gy = gm * y;
        sgx += gx; sgy += gy;
        sum += gx * gx + gy * gy;
      }
    }
    return (sum + sgx * sgx + sgy * sgy) / (this.rho0 * this.rho0);
  };

  Fluid.prototype.boundaryMissing = function (d) {
    var h = this.h;
    if (d >= h) return 0;
    if (d <= -h) return 1;
    var f = (d + h) / (2 * h) * this.bSamples;
    var i0 = f | 0, t = f - i0;
    if (i0 >= this.bSamples) return this.bTable[this.bSamples];
    return this.bTable[i0] * (1 - t) + this.bTable[i0 + 1] * t;
  };

  /*
   * At what distance from a wall does the equilibrium layer of water lie?
   *
   * We compute the density of a particle standing at a distance d from a flat wall: the
   * real neighbours are a half-space of hexagonal packing, plus the boundary term
   * rho0*missing(d) in place of the liquid behind the wall. We look for the d at which
   * the sum is exactly rho0. If this distance is taken by eye, every near-wall particle
   * gets a systematic density error, the solver keeps "correcting" it and pumps the water
   * full of energy.
   */
  Fluid.prototype.measureWallOffset = function () {
    var h = this.h, dp = this.dp, h2 = h * h, k6 = this.k6, rho0 = this.rho0;
    var s = dp * SQRT3_2;
    var rows = Math.ceil(h / s) + 2, cols = Math.ceil(h / dp) + 2;
    var self = this;
    function densityAt(d) {
      // the particle at the origin, the wall at a distance d below it (y = +d),
      // the liquid fills the half-space y <= 0 in layers spaced by s
      var sum = k6 * h2 * h2 * h2;                 // its own contribution
      for (var j = 0; j <= rows; j++) {
        var y = -j * s;
        var off = (j % 2) ? 0.5 : 0;
        for (var i = -cols; i <= cols; i++) {
          if (j === 0 && i === 0) continue;
          var x = (i + off) * dp;
          var r2 = x * x + y * y;
          if (r2 < h2) { var t = h2 - r2; sum += k6 * t * t * t; }
        }
      }
      return sum + rho0 * self.boundaryMissing(d);
    }
    var lo = dp * 0.15, hi = dp * 1.1;
    for (var it = 0; it < 40; it++) {
      var mid = 0.5 * (lo + hi);
      if (densityAt(mid) > rho0) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
  };

  /* ------------------------------------------------------------------ */
  /* Particles                                                           */

  Fluid.prototype.add = function (x, y, vx, vy, mat) {
    if (this.n >= this.max) return -1;
    var i = this.n++;
    this.px[i] = x; this.py[i] = y;
    this.vx[i] = vx || 0; this.vy[i] = vy || 0;
    this.foam[i] = 0; this.rho[i] = this.rho0;
    this.mat[i] = mat || 0;
    this.temp[i] = T_AMBIENT; this.burnt[i] = 0;
    for (var k = 0, o = i * SKIN_N; k < SKIN_N; k++) this.skin[o + k] = T_AMBIENT;
    return i;
  };

  Fluid.prototype.remove = function (i) {
    var last = --this.n;
    if (i !== last) {
      this.px[i] = this.px[last]; this.py[i] = this.py[last];
      this.vx[i] = this.vx[last]; this.vy[i] = this.vy[last];
      this.foam[i] = this.foam[last]; this.mat[i] = this.mat[last];
      this.temp[i] = this.temp[last]; this.burnt[i] = this.burnt[last];
      for (var k = 0; k < SKIN_N; k++) this.skin[i * SKIN_N + k] = this.skin[last * SKIN_N + k];
    }
  };

  Fluid.prototype.clear = function () { this.n = 0; this.gridN = 0; };

  /* Fill a rectangle with hexagonal packing — the same one on which rho0 was measured,
   * so the liquid starts exactly at equilibrium. */
  Fluid.prototype.fillRect = function (x0, y0, x1, y1, jitter, mat) {
    var dp = this.dp, dy = dp * SQRT3_2, row = 0;
    jitter = jitter === undefined ? 0.02 : jitter;
    for (var y = y0 + dp * 0.5; y < y1; y += dy, row++) {
      var off = (row % 2) ? dp * 0.5 : 0;
      for (var x = x0 + dp * 0.5 + off; x < x1; x += dp) {
        if (this.n >= this.max) return;
        if (this.solid && this.solid.sample(x, y) < dp * 0.55) continue;
        this.add(x + (Math.random() - 0.5) * dp * jitter,
                 y + (Math.random() - 0.5) * dp * jitter, 0, 0, mat || 0);
      }
    }
  };

  /* Heat particles i0 … n−1 through, body and skin alike, to T kelvin. */
  Fluid.prototype.setTemp = function (i0, T) {
    for (var i = i0; i < this.n; i++) {
      this.temp[i] = T;
      for (var k = 0; k < SKIN_N; k++) this.skin[i * SKIN_N + k] = T;
    }
  };

  /* ------------------------------------------------------------------ */
  /* The grid: counting sort + physical permutation of the particles          */

  /*
   * The result of the permutation is ALWAYS copied back into the original arrays.
   *
   * It is tempting to simply swap the references to the buffers instead of copying —
   * that is free. But the references live in the object of a particular thread, while the
   * data is shared. Let the main thread take even one step by itself (and it does, while
   * the worker pool is coming up), and its references drift apart from those of the
   * workers: some write into one buffer, others read from another. And it breaks every
   * other time — there are several permutations per step, and their parity decides
   * everything. The copy costs n*7*4 bytes, a few microseconds, and it removes a whole
   * class of such bugs.
   */
  Fluid.prototype.sortParticles = function () {
    var n = this.n, gnx = this.gnx, gny = this.gny, inv = 1 / this.cell;
    var gc = this.gcount, gs = this.gstart, cellOf = this.cellOf, perm = this.perm;
    var qx = this.qx, qy = this.qy;
    var nc = gnx * gny, i, c;
    gc.fill(0);
    for (i = 0; i < n; i++) {
      var cx = (qx[i] * inv + 1) | 0, cy = (qy[i] * inv + 2) | 0;
      if (cx < 0) cx = 0; else if (cx >= gnx) cx = gnx - 1;
      if (cy < 0) cy = 0; else if (cy >= gny) cy = gny - 1;
      c = cy * gnx + cx;
      cellOf[i] = c;
      gc[c]++;
    }
    var sum = 0;
    for (c = 0; c < nc; c++) { gs[c] = sum; sum += gc[c]; gc[c] = gs[c]; }
    gs[nc] = sum;
    for (i = 0; i < n; i++) perm[gc[cellOf[i]]++] = i;

    // we permute them physically — neighbours end up next to each other in memory
    var sx = this._sx, sy = this._sy, sqx = this._sqx, sqy = this._sqy;
    var svx = this._svx, svy = this._svy, sf = this._sf, smt = this._smat;
    var px = this.px, py = this.py, vx = this.vx, vy = this.vy, fm = this.foam;
    var mt = this.mat;
    for (i = 0; i < n; i++) {
      var p = perm[i];
      sx[i] = px[p]; sy[i] = py[p];
      sqx[i] = qx[p]; sqy[i] = qy[p];
      svx[i] = vx[p]; svy[i] = vy[p];
      smt[i] = mt[p];
      sf[i] = fm[p];
    }
    px.set(sx.subarray(0, n)); py.set(sy.subarray(0, n));
    qx.set(sqx.subarray(0, n)); qy.set(sqy.subarray(0, n));
    vx.set(svx.subarray(0, n)); vy.set(svy.subarray(0, n));
    fm.set(sf.subarray(0, n)); mt.set(smt.subarray(0, n));
    // the heat travels with the particle; sx is free again and serves as scratch
    var tp = this.temp, bt = this.burnt, sk = this.skin, ssk = this._sskin, k;
    for (i = 0; i < n; i++) sx[i] = tp[perm[i]];
    tp.set(sx.subarray(0, n));
    for (i = 0; i < n; i++) sx[i] = bt[perm[i]];
    bt.set(sx.subarray(0, n));
    for (i = 0; i < n; i++) {
      var a = perm[i] * SKIN_N, b = i * SKIN_N;
      for (k = 0; k < SKIN_N; k++) ssk[b + k] = sk[a + k];
    }
    sk.set(ssk.subarray(0, n * SKIN_N));
    this.gridN = n;          // everything past this is not in the grid yet
  };

  /*
   * Neighbour search over half the neighbourhood, into HALF lists: a pair i-j is checked
   * once and written once, into the list of the smaller index. We walk the cells in
   * order; "forward" means the remainder of our own cell, the neighbouring cell to the
   * right and the three cells in the row below (they lie in memory back to back, so they
   * are taken as a single range) — every forward particle has a larger index.
   *
   * It used to write the pair into both lists, and then every pass over the lists
   * computed each pair twice — the root, the kernel and the division, once from each
   * end. The single-threaded passes below (the *Half ones) take a pair once and add its
   * contribution to both particles, which halves the arithmetic of the whole step. The
   * multi-threaded step cannot do that — a thread may write only into its own particles —
   * so it keeps the full lists of findNeighborsRange.
   */
  Fluid.prototype.findNeighbors = function () {
    var gnx = this.gnx, gny = this.gny;
    var gs = this.gstart, qx = this.qx, qy = this.qy, h2 = this.h * this.h;
    var nbr = this.nbr, ncount = this.ncount;
    var i, j, rx, ry, ci;

    for (var cy = 0; cy < gny; cy++) {
      var rowBelow = (cy + 1) * gnx;
      for (var cx = 0; cx < gnx; cx++) {
        var c = cy * gnx + cx;
        var s = gs[c], e = gs[c + 1];
        if (s === e) continue;
        // the "forward" range outside our own cell: the right neighbour + three below
        var rs = (cx + 1 < gnx) ? gs[c + 1] : 0;
        var re = (cx + 1 < gnx) ? gs[c + 2] : 0;
        var bs = 0, be = 0;
        if (cy + 1 < gny) {
          var bx0 = cx > 0 ? cx - 1 : 0, bx1 = cx < gnx - 1 ? cx + 1 : gnx - 1;
          bs = gs[rowBelow + bx0]; be = gs[rowBelow + bx1 + 1];
        }
        for (i = s; i < e; i++) {
          var xi = qx[i], yi = qy[i];
          var bi = i * MAXN;
          ci = 0;
          for (j = i + 1; j < e; j++) {
            rx = xi - qx[j]; ry = yi - qy[j];
            if (rx * rx + ry * ry < h2 && ci < MAXN) nbr[bi + ci++] = j;
          }
          for (j = rs; j < re; j++) {
            rx = xi - qx[j]; ry = yi - qy[j];
            if (rx * rx + ry * ry < h2 && ci < MAXN) nbr[bi + ci++] = j;
          }
          for (j = bs; j < be; j++) {
            rx = xi - qx[j]; ry = yi - qy[j];
            if (rx * rx + ry * ry < h2 && ci < MAXN) nbr[bi + ci++] = j;
          }
          ncount[i] = ci;
        }
      }
    }
  };

  /*
   * Neighbour search by a range of particles — for the multi-threaded mode.
   * The neighbourhood is walked in full (9 cells) rather than by halves: every particle
   * writes only into its own list, so the threads do not disturb one another. There is
   * twice as much work as in the symmetric variant, but it is split between the cores.
   */
  Fluid.prototype.findNeighborsRange = function (i0, i1) {
    var gnx = this.gnx, gny = this.gny, inv = 1 / this.cell;
    var gs = this.gstart, qx = this.qx, qy = this.qy, h2 = this.h * this.h;
    var nbr = this.nbr, ncount = this.ncount;
    for (var i = i0; i < i1; i++) {
      var xi = qx[i], yi = qy[i];
      var cx = (xi * inv + 1) | 0, cy = (yi * inv + 2) | 0;
      if (cx < 0) cx = 0; else if (cx >= gnx) cx = gnx - 1;
      if (cy < 0) cy = 0; else if (cy >= gny) cy = gny - 1;
      var cnt = 0, base = i * MAXN;
      var x0 = cx > 0 ? cx - 1 : 0, x1 = cx < gnx - 1 ? cx + 1 : gnx - 1;
      var y0 = cy > 0 ? cy - 1 : 0, y1 = cy < gny - 1 ? cy + 1 : gny - 1;
      for (var gy = y0; gy <= y1; gy++) {
        var rb = gy * gnx;
        var s = gs[rb + x0], e = gs[rb + x1 + 1];
        for (var j = s; j < e; j++) {
          if (j === i) continue;
          var rx = xi - qx[j], ry = yi - qy[j];
          if (rx * rx + ry * ry < h2) {
            nbr[base + cnt++] = j;
            if (cnt === MAXN) { gy = y1; break; }
          }
        }
      }
      ncount[i] = cnt;
    }
  };

  /*
   * The boundary quantities: the distance to a wall, the normal and the "missing"
   * density. The full pass is done once per substep; inside the iterations the positions
   * change, so the distance is recomputed by the cheap pass below.
   */
  Fluid.prototype.phaseBoundaryFull = function (i0, i1, slot) {
    var solid = this.solid, p = this._probe;
    var h = this.h, rho0 = this.rho0;
    var qx = this.qx, qy = this.qy;
    var bd = this.bd, bg = this.bg, bnx = this.bnx, bny = this.bny, bdist = this.bdist;
    var eps = h * 0.02, inv2eps = 1 / (2 * eps);
    var near = this.near, i, d;

    if (!solid) {
      this.nearN[slot * SLOT_STRIDE] = 0;
      for (i = i0; i < i1; i++) {
        bdist[i] = 1e9; bd[i] = 0; bg[i] = 0;
      }
      return;
    }
    // The full pass: at the same time we gather the list of those who can reach a wall at
    // all over a series of iterations. Afterwards we work only with them — in an open pool
    // that is a few per cent of the particles. Each thread starts its section of the list
    // at its own first index, so it does not disturb its neighbours.
    var slack = h + this.dp, cnt = i0;
    for (i = i0; i < i1; i++) {
      d = solid.sample(qx[i], qy[i]);
      bdist[i] = d;
      if (d < slack) near[cnt++] = i;
      if (d < h) {
        solid.probe(qx[i], qy[i], p);
        bnx[i] = p[0]; bny[i] = p[1];
        bd[i] = rho0 * this.boundaryMissing(d);
        bg[i] = rho0 * (this.boundaryMissing(d + eps) - this.boundaryMissing(d - eps)) * inv2eps;
      } else { bd[i] = 0; bg[i] = 0; bnx[i] = 0; bny[i] = 0; }
    }
    this.nearN[slot * SLOT_STRIDE] = cnt - i0;
  };

  /* A fast recompute: only the distance and the boundary density, the normal is reused —
   * it changes slowly. */
  Fluid.prototype.phaseBoundaryFast = function (i0, slot) {
    var solid = this.solid;
    if (!solid) return;
    var h = this.h, rho0 = this.rho0, qx = this.qx, qy = this.qy;
    var bd = this.bd, bg = this.bg, bdist = this.bdist, near = this.near;
    var eps = h * 0.02, inv2eps = 1 / (2 * eps);
    var end = i0 + this.nearN[slot * SLOT_STRIDE];
    for (var k = i0; k < end; k++) {
      var i = near[k];
      var d = solid.sample(qx[i], qy[i]);
      bdist[i] = d;
      if (d < h) {
        bd[i] = rho0 * this.boundaryMissing(d);
        bg[i] = rho0 * (this.boundaryMissing(d + eps) - this.boundaryMissing(d - eps)) * inv2eps;
      } else { bd[i] = 0; bg[i] = 0; }
    }
  };

  /* ------------------------------------------------------------------ */
  /* The step                                                             */

  Fluid.prototype.step = function (dt) {
    if (this.n === 0) return;
    var sub = Math.max(1, this.substeps | 0);
    var h = dt / sub;
    this._foamPass = true; this._foamDt = dt;
    this.updateAmbient();
    for (var s = 0; s < sub; s++) this.substep(h);
    // the second order forces — once per frame, over the neighbour lists of the last substep
    var n = this.n;
    this.phaseForces1Half(n);
    this.phaseForces2Half(n, dt);
    this.phaseForcesApply(0, n, dt);
  };

  /* The single-threaded substep: the same phases as in the multi-threaded one, but over
   * the whole range of particles at once and over half lists — every pair is computed
   * once and applied to both ends. That cannot be split between threads, which is why
   * the multi-threaded step has its own range versions of these phases. */
  Fluid.prototype.substep = function (dt) {
    var n = this.n;
    this.phasePredict(0, n, dt);
    if (this.solid) this.phaseCCD(0, n);
    this.sortParticles();
    this.findNeighbors();
    this.phaseBoundaryFull(0, n, 0);
    if (this._foamPass) { this.computeFoamHalf(n, this._foamDt); this._foamPass = false; }
    for (var iter = 0; iter < this.iterations; iter++) {
      this.phaseDensityHalf(n, iter);
      this.phaseDeltaPHalf(n);
      this.phaseApply(0, n, 0);
      if (iter < this.iterations - 1) this.phaseBoundaryFast(0, 0);
    }
    this.stats.compression = n ? this.compAcc[0] / n : 0;
    this.phaseVelocity(0, n, dt);
  };

  /*
   * Accumulators for the half-list phases: a pair adds to its far end as well, so the
   * sums cannot live in locals. One array, interleaved — the sums of particle j sit side
   * by side, so a pair touches one cache line at its far end instead of one per sum.
   * That alone made the density pass 22% faster than separate arrays did. Doubles, so
   * that scattering does not round every partial sum to float. Only the single-threaded
   * step uses it, so it is an ordinary array outside the shared arena — no worker ever
   * sees it. Up to six sums per particle (phaseForces2Half).
   */
  Fluid.prototype._accum = function () {
    return this._acc || (this._acc = new Float64Array(this.max * 6));
  };

  /*
   * Per-material constants of a step: the air damping and the weight multiplier. They
   * depend only on the material and dt, yet were computed per particle — an exp for every
   * particle in every substep. The values are exactly the same, so this changes no bit.
   */
  Fluid.prototype._matStep = function (dt) {
    var t = this._matT || (this._matT = new Float64Array(MAX_MAT * 2));
    var mp = this.matParams, buoy = this.buoyancy, amb = this.ambientG || 1;
    for (var m = 0; m < MAX_MAT; m++) {
      var o = m * MAT_STRIDE;
      t[2 * m] = Math.exp(-mp[o + M_DRAG] * dt);
      var gd = (mp[o + M_GSCALE] / amb - 1) * buoy;
      if (gd > GSCALE_MAX) gd = GSCALE_MAX;
      else if (gd < GSCALE_MIN) gd = GSCALE_MIN;
      t[2 * m + 1] = gd;
    }
    return t;
  };

  /* --- the phases: each works on its own range [i0, i1) and writes only
   *     into the cells of its own particles, so the threads do not overlap --- */

  /*
   * Prediction of the position + the weight of the liquid.
   *
   * The density constraint holds a UNIFORM particle spacing and knows nothing about mass:
   * the pressure it creates adjusts to whatever acceleration is applied to the liquid. So
   * the weight is introduced here — as a multiplier on gravity: a heavy liquid is pulled
   * down harder than the pressure of the surroundings supports it, and it sinks; a light
   * one is pulled less, and it floats up. This does not disturb a homogeneous liquid at
   * all: the pressure simply settles proportionally lower or higher.
   *
   * What matters is that the force is applied to the WHOLE volume. I tried computing an
   * honest local Archimedes force over the neighbours — it gives the right numbers only
   * at an interface, while deep inside a drop the neighbours are its own and the force
   * cancels: a drop of oil of radius 28 cm averaged 0.07 m/s² instead of 0.9 and did not rise.
   *
   * The reference is the MEAN density of what has been poured, not water. Otherwise pure
   * mercury would slosh as though on a planet with four times the gravity: the
   * acceleration would depend on which liquid was chosen, even though one liquid on its
   * own is bound to behave the same. With the mean as the reference a homogeneous liquid
   * gets exactly g at any density, while in a mixture the light floats up and the heavy
   * sinks — just as required.
   *
   * The multiplier is applied only to submerged liquid: a freely flying droplet must fall
   * with the ordinary g, not with four times it.
   */
  Fluid.prototype.phasePredict = function (i0, i1, dt) {
    var gx = this.gravityX, gy = this.gravityY, vmax = this.maxSpeed;
    var vmax2 = vmax * vmax;
    var px = this.px, py = this.py, qx = this.qx, qy = this.qy;
    var vx = this.vx, vy = this.vy, rho = this.rho, invRho0 = 1 / this.rho0;
    var mat = this.mat, ms = this._matStep(dt);
    for (var i = i0; i < i1; i++) {
      var m2 = mat[i] * 2;
      var damp = ms[m2], gd = ms[m2 + 1];
      // submersion: 0 in flight, 1 in the body of the liquid
      var imm = (rho[i] * invRho0 - 0.6) * 2.86;
      if (imm < 0) imm = 0; else if (imm > 1) imm = 1;
      var gs = 1 + gd * imm;
      var nvx = (vx[i] + gx * gs * dt) * damp;
      var nvy = (vy[i] + gy * gs * dt) * damp;
      var sp2 = nvx * nvx + nvy * nvy;
      if (sp2 > vmax2) { var f = vmax / Math.sqrt(sp2); nvx *= f; nvy *= f; }
      vx[i] = nvx; vy[i] = nvy;
      qx[i] = px[i] + nvx * dt;
      qy[i] = py[i] + nvy * dt;
    }
  };

  /* Pass 1: the density and lambda; along the way we cache everything pass 2 needs —
   * the positions do not change between the two passes of one iteration. */
  Fluid.prototype.phaseDensity = function (i0, i1, iter, slot) {
    var qx = this.qx, qy = this.qy;
    var nbr = this.nbr, ncount = this.ncount;
    var rho = this.rho, lam = this.lam;
    var bd = this.bd, bg = this.bg, bnx = this.bnx, bny = this.bny;
    var gmC = this.gmC, scC = this.scC;
    var kSpiky = this.kSpiky, k6 = this.k6, hh = this.h, hh2 = hh * hh;
    var selfW = k6 * hh2 * hh2 * hh2;
    var rho0 = this.rho0, invRho0 = 1 / rho0;
    var eps = this.relax * this.gradSumSq0;
    var negLimit = -Math.abs(this.tensionLimit);
    var sc = -this.sCorrK, invWdq = 1 / this.wDq;
    var totalC = 0, i, j, k;

    /*
     * The constraint is purely geometric: it holds a UNIFORM particle spacing and knows
     * nothing about mass. And that is right — the difference in densities is handled by a
     * separate buoyancy force (see phaseForces2), which computes the real Archimedes law
     * from the surroundings of a particle. I tried putting an inverse mass into lambda
     * itself instead: it works for mercury, but for oil the density difference is only 8%,
     * and numerical mixing eats it.
     */
    for (i = i0; i < i1; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = qx[i], yi = qy[i];
      var d = selfW, sgx = 0, sgy = 0, sumSq = 0;
      for (k = 0; k < cnt; k++) {
        j = nbr[base + k];
        var rx = xi - qx[j], ry = yi - qy[j];
        var r2 = rx * rx + ry * ry;
        if (r2 >= hh2 || r2 < 1e-18) { gmC[base + k] = 0; scC[base + k] = 0; continue; }
        var t = hh2 - r2;
        var wp = k6 * t * t * t;
        d += wp;
        var r = Math.sqrt(r2), w = hh - r;
        var gm = kSpiky * w * w / r;
        var gjx = gm * rx, gjy = gm * ry;
        sgx += gjx; sgy += gjy;
        sumSq += gjx * gjx + gjy * gjy;
        gmC[base + k] = gm;
        var ratio = wp * invWdq;
        ratio *= ratio; ratio *= ratio;            // ratio^4
        scC[base + k] = sc * ratio * gm;
      }
      d += bd[i];
      var bgi = bg[i];
      if (bgi !== 0) { sgx += bgi * bnx[i]; sgy += bgi * bny[i]; }
      rho[i] = d;
      sumSq = (sumSq + sgx * sgx + sgy * sgy) * invRho0 * invRho0;
      var C = d * invRho0 - 1;
      if (iter === 0 && C > 0) totalC += C;
      // rarefaction pulls the liquid back, but no harder than the given limit:
      // without the limit a free surface starts sticking to itself
      if (C < negLimit) C = negLimit;
      lam[i] = -C / (sumSq + eps);
    }
    if (iter === 0) this.compAcc[slot * SLOT_STRIDE] = totalC;
  };

  /* Pass 2: the position correction — there are no roots and no kernels left here. */
  Fluid.prototype.phaseDeltaP = function (i0, i1) {
    var qx = this.qx, qy = this.qy, lam = this.lam;
    var nbr = this.nbr, ncount = this.ncount;
    var gmC = this.gmC, scC = this.scC;
    var bg = this.bg, bnx = this.bnx, bny = this.bny;
    var dxA = this.dx, dyA = this.dy, invRho0 = 1 / this.rho0;
    for (var i = i0; i < i1; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = qx[i], yi = qy[i], li = lam[i];
      var ax = 0, ay = 0;
      for (var k = 0; k < cnt; k++) {
        var gm = gmC[base + k];
        if (gm === 0) continue;
        var j = nbr[base + k];
        var c = (li + lam[j]) * gm + scC[base + k];
        var rx = xi - qx[j], ry = yi - qy[j];
        ax += c * rx; ay += c * ry;
      }
      var bg2 = bg[i];
      if (bg2 !== 0) { ax += li * bg2 * bnx[i]; ay += li * bg2 * bny[i]; }
      dxA[i] = ax * invRho0; dyA[i] = ay * invRho0;
    }
  };

  /*
   * Pass 1 over half lists. A pair is symmetric in everything the constraint needs: the
   * kernel and |grad| are the same from both ends, and the gradient only changes sign.
   * So the pair is computed once and added to both particles. The cache is per pair, in
   * the slot of the smaller index — which is the only end pass 2 visits it from.
   */
  Fluid.prototype.phaseDensityHalf = function (n, iter) {
    var qx = this.qx, qy = this.qy;
    var nbr = this.nbr, ncount = this.ncount;
    var rho = this.rho, lam = this.lam;
    var bd = this.bd, bg = this.bg, bnx = this.bnx, bny = this.bny;
    var gmC = this.gmC, scC = this.scC;
    var kSpiky = this.kSpiky, k6 = this.k6, hh = this.h, hh2 = hh * hh;
    var selfW = k6 * hh2 * hh2 * hh2;
    var rho0 = this.rho0, invRho0 = 1 / rho0;
    var eps = this.relax * this.gradSumSq0;
    var negLimit = -Math.abs(this.tensionLimit);
    var sc = -this.sCorrK, invWdq = 1 / this.wDq;
    // per particle: [density, grad x, grad y, sum of |grad|^2]
    var A = this._accum();
    var totalC = 0, i, j, k, o;

    for (i = 0; i < n; i++) {
      var b = bg[i];
      o = i << 2;
      A[o] = selfW + bd[i];
      if (b !== 0) { A[o + 1] = b * bnx[i]; A[o + 2] = b * bny[i]; }
      else { A[o + 1] = 0; A[o + 2] = 0; }
      A[o + 3] = 0;
    }
    for (i = 0; i < n; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = qx[i], yi = qy[i];
      var d = 0, sgx = 0, sgy = 0, sumSq = 0;
      for (k = 0; k < cnt; k++) {
        j = nbr[base + k];
        var rx = xi - qx[j], ry = yi - qy[j];
        var r2 = rx * rx + ry * ry;
        if (r2 >= hh2 || r2 < 1e-18) { gmC[base + k] = 0; scC[base + k] = 0; continue; }
        var t = hh2 - r2;
        var wp = k6 * t * t * t;
        var r = Math.sqrt(r2), w = hh - r;
        var gm = kSpiky * w * w / r;
        var gjx = gm * rx, gjy = gm * ry, g2 = gjx * gjx + gjy * gjy;
        var oj = j << 2;
        A[oj] += wp; A[oj + 1] -= gjx; A[oj + 2] -= gjy; A[oj + 3] += g2;
        d += wp; sgx += gjx; sgy += gjy; sumSq += g2;
        gmC[base + k] = gm;
        var ratio = wp * invWdq;
        ratio *= ratio; ratio *= ratio;            // ratio^4
        scC[base + k] = sc * ratio * gm;
      }
      o = i << 2;
      A[o] += d; A[o + 1] += sgx; A[o + 2] += sgy; A[o + 3] += sumSq;
    }
    for (i = 0; i < n; i++) {
      o = i << 2;
      var di = A[o], gx = A[o + 1], gy = A[o + 2];
      rho[i] = di;
      var s2 = (A[o + 3] + gx * gx + gy * gy) * invRho0 * invRho0;
      var C = di * invRho0 - 1;
      if (iter === 0 && C > 0) totalC += C;
      if (C < negLimit) C = negLimit;
      lam[i] = -C / (s2 + eps);
    }
    if (iter === 0) this.compAcc[0] = totalC;
  };

  /* Pass 2 over half lists: the pair term is the same from both ends with the sign of r. */
  Fluid.prototype.phaseDeltaPHalf = function (n) {
    var qx = this.qx, qy = this.qy, lam = this.lam;
    var nbr = this.nbr, ncount = this.ncount;
    var gmC = this.gmC, scC = this.scC;
    var bg = this.bg, bnx = this.bnx, bny = this.bny;
    var dxA = this.dx, dyA = this.dy, invRho0 = 1 / this.rho0;
    var A = this._accum();                     // per particle: [dx, dy]
    var i, o;
    for (i = 0; i < n; i++) {
      var b = bg[i];
      o = i << 1;
      if (b !== 0) { var lb = lam[i] * b; A[o] = lb * bnx[i]; A[o + 1] = lb * bny[i]; }
      else { A[o] = 0; A[o + 1] = 0; }
    }
    for (i = 0; i < n; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = qx[i], yi = qy[i], li = lam[i];
      var ax = 0, ay = 0;
      for (var k = 0; k < cnt; k++) {
        var gm = gmC[base + k];
        if (gm === 0) continue;
        var j = nbr[base + k];
        var c = (li + lam[j]) * gm + scC[base + k];
        var cx = c * (xi - qx[j]), cy = c * (yi - qy[j]);
        var oj = j << 1;
        ax += cx; ay += cy; A[oj] -= cx; A[oj + 1] -= cy;
      }
      o = i << 1;
      A[o] += ax; A[o + 1] += ay;
    }
    for (i = 0; i < n; i++) {
      o = i << 1;
      dxA[i] = A[o] * invRho0; dyA[i] = A[o + 1] * invRho0;
    }
  };

  /*
   * Applying the correction + pushing out of bodies + keeping inside the domain.
   *
   * Over-relaxation: the Jacobi iteration of PBF is under-relaxed, and a multiplier >1
   * noticeably speeds up the convergence of the pressure in deep water. The correction is
   * bounded from above: otherwise a single strong impact can push a particle through a
   * thin wall past its middle, and it would be pushed out on the other side.
   */
  Fluid.prototype.phaseApply = function (i0, i1, slot) {
    var qx = this.qx, qy = this.qy, dxA = this.dx, dyA = this.dy;
    var sor = this.sor, capd = this.maxCorrection * this.dp, cap2 = capd * capd;
    var i;
    for (i = i0; i < i1; i++) {
      var cxx = dxA[i] * sor, cyy = dyA[i] * sor;
      var m2 = cxx * cxx + cyy * cyy;
      if (m2 > cap2) { var sf = capd / Math.sqrt(m2); cxx *= sf; cyy *= sf; }
      qx[i] += cxx; qy[i] += cyy;
    }
    var solid = this.solid;
    if (solid) {
      var p = this._probe, rp = this.wallOffset;
      var near = this.near, end = i0 + this.nearN[slot * SLOT_STRIDE];
      for (var k = i0; k < end; k++) {
        i = near[k];
        var x = qx[i], y = qy[i];
        if (solid.sample(x, y) < rp) {
          var d = solid.probe(x, y, p);
          if (d < rp) { qx[i] = x + p[0] * (rp - d); qy[i] = y + p[1] * (rp - d); }
        }
      }
    }
    var W = this.width, H = this.height;
    for (i = i0; i < i1; i++) {
      if (qx[i] < 0) qx[i] = 0; else if (qx[i] > W) qx[i] = W;
      if (qy[i] > H) qy[i] = H; else if (qy[i] < -H) qy[i] = -H;
    }
  };

  Fluid.prototype.phaseVelocity = function (i0, i1, dt) {
    var px = this.px, py = this.py, qx = this.qx, qy = this.qy;
    var vx = this.vx, vy = this.vy, invDt = 1 / dt;
    for (var i = i0; i < i1; i++) {
      vx[i] = (qx[i] - px[i]) * invDt;
      vy[i] = (qy[i] - py[i]) * invDt;
      px[i] = qx[i]; py[i] = qy[i];
    }
  };

  /* A march along the SDF over a segment: a fast particle will not slip through a wall. */
  Fluid.prototype.phaseCCD = function (i0, i1) {
    var solid = this.solid, p = this._probe;
    var px = this.px, py = this.py, qx = this.qx, qy = this.qy;
    var rp = this.wallOffset, cell = solid.cell;
    for (var i = i0; i < i1; i++) {
      var ax = px[i], ay = py[i];
      var sx = qx[i] - ax, sy = qy[i] - ay;
      var len2 = sx * sx + sy * sy;
      if (len2 < cell * cell) continue;      // a short step — the projection is enough
      var len = Math.sqrt(len2);
      /*
       * Sphere tracing over the same fixed samples. A sample at distance d from a wall
       * proves every point within (d - rp) / 1.5 of it clear, so the samples in that
       * reach are skipped: they could not have stopped the march. The march therefore
       * stops at exactly the sample it always did, after far fewer looks — without this
       * every fast particle took up to 24 samples even in open water, 0.7 ms a substep at
       * 6000 particles, as much as a whole density pass.
       *
       * The 1.5 rather than 1 is because the field is bilinear: between grid nodes its
       * slope can exceed 1, by up to √2 near a corner.
       */
      var d = solid.sample(ax, ay);
      if (d - 1.5 * len > rp) continue;        // the whole segment is clear
      var steps = Math.ceil(len / (cell * 0.75));
      if (steps > 24) steps = 24;
      var inv = steps / (1.5 * len);           // samples per unit of proven clearance
      var s = Math.floor((d - rp) * inv);
      if (s < 1) s = 1;
      while (s <= steps) {
        var t = s / steps;
        d = solid.sample(ax + sx * t, ay + sy * t);
        if (d < rp) {
          var tp = (s - 1) / steps;
          var cx = ax + sx * tp, cy = ay + sy * tp;
          var dd = solid.probe(cx, cy, p);
          if (dd < rp) { cx += p[0] * (rp - dd); cy += p[1] * (rp - dd); }
          qx[i] = cx; qy[i] = cy;
          break;
        }
        var skip = Math.floor((d - rp) * inv);
        s += skip > 1 ? skip : 1;
      }
    }
  };

  /*
   * The second order forces: vorticity confinement (Fedkiw), XSPH viscosity and
   * surface tension after Akinci (cohesion + the curvature term).
   *
   * All of this used to be four separate walks over the neighbour lists, which computed
   * the very same distances. Here there are two: the first gathers the quantities that
   * depend on the neighbours (the vorticity and the surface normal), the second computes
   * the forces from them. In both passes the velocities are only read, the increment is
   * accumulated separately — the result does not depend on the order of the particles.
   */
  /*
   * Pass 1: the vorticity and the normal of the free surface.
   *
   * The positions do not move between the two passes, so pass 1 leaves the distance and
   * the Spiky coefficient of every pair in the per-pair cache (gmC, scC — free once the
   * projection is done), and pass 2 takes no root and no division of its own. 0 in gmC
   * marks a pair out of range: inside it the coefficient is never 0.
   */
  Fluid.prototype.phaseForces1 = function (i0, i1) {
    var nbr = this.nbr, ncount = this.ncount;
    var px = this.px, py = this.py, vx = this.vx, vy = this.vy;
    var rho = this.rho, rho0 = this.rho0, omg = this.omg;
    var hh = this.h, hh2 = hh * hh, kSpiky = this.kSpiky;
    var nrmX = this.nrmX, nrmY = this.nrmY;
    var gmC = this.gmC, rC = this.scC;
    var i, j, k, rx, ry, r2, r, gm;
    for (i = i0; i < i1; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = px[i], yi = py[i], vxi = vx[i], vyi = vy[i];
      var w = 0, sx = 0, sy = 0;
      for (k = 0; k < cnt; k++) {
        j = nbr[base + k];
        rx = xi - px[j]; ry = yi - py[j];
        r2 = rx * rx + ry * ry;
        if (r2 >= hh2 || r2 < 1e-18) { gmC[base + k] = 0; continue; }
        r = Math.sqrt(r2);
        var t = hh - r;
        var g = kSpiky * t * t / r;
        gmC[base + k] = g; rC[base + k] = r;
        gm = g / (rho[j] || rho0);
        // the z component of the curl of the velocity
        w += (vx[j] - vxi) * (gm * ry) - (vy[j] - vyi) * (gm * rx);
        sx += gm * rx; sy += gm * ry;
      }
      omg[i] = w;
      nrmX[i] = hh * sx; nrmY[i] = hh * sy;
    }
  };

  /* Pass 2: the forces themselves. The velocities are only read, the increment is
   * accumulated separately — the result does not depend on the order of the walk. */
  Fluid.prototype.phaseForces2 = function (i0, i1, dt) {
    var nbr = this.nbr, ncount = this.ncount;
    var px = this.px, py = this.py, vx = this.vx, vy = this.vy;
    var rho = this.rho, rho0 = this.rho0, omg = this.omg;
    var hh = this.h, hh2 = hh * hh, kSpiky = this.kSpiky, k6 = this.k6;
    var vort = this.vorticity;
    var nrmX = this.nrmX, nrmY = this.nrmY;
    var dvx = this.dx, dvy = this.dy;
    var mat = this.mat, mp = this.matParams;
    var gmC = this.gmC, rC = this.scC;
    var i, j, k, rx, ry, r2, r, gm;
    var viscEff = this._viscFor(dt);
    for (i = i0; i < i1; i++) {
      var cnt2 = ncount[i], base2 = i * MAXN;
      var xi2 = px[i], yi2 = py[i], vxi2 = vx[i], vyi2 = vy[i];
      var rhoi = rho[i] || rho0;
      var nxi = nrmX[i], nyi = nrmY[i];
      var mi = mat[i], oi = mi * MAT_STRIDE;
      var visc = viscEff[mi], cohI = mp[oi + M_COH], curI = mp[oi + M_CURV];
      var ax = 0, ay = 0, wx = 0, wy = 0, ex = 0, ey = 0;
      for (k = 0; k < cnt2; k++) {
        gm = gmC[base2 + k];
        if (gm === 0) continue;                  // out of range, see phaseForces1
        j = nbr[base2 + k];
        r = rC[base2 + k];
        rx = xi2 - px[j]; ry = yi2 - py[j];
        r2 = rx * rx + ry * ry;
        var rhoj = rho[j] || rho0;
        var tt = hh2 - r2;
        var wpoly = k6 * tt * tt * tt;

        // XSPH: smoothing of the velocity field
        var iw = wpoly / rhoj;
        wx += (vx[j] - vxi2) * iw; wy += (vy[j] - vyi2) * iw;

        // the gradient of the magnitude of the vorticity — the direction N for the confinement
        if (vort > 0) {
          var gv = gm * (omg[j] < 0 ? -omg[j] : omg[j]) / rhoj;
          ex += gv * rx; ey += gv * ry;
        }

        /*
         * The tension between a pair. Like holds on to like twice as strongly as to the
         * other (MIX_COHESION) — and this is immiscibility itself: oil gathers into oil,
         * water into water, and the layers separate. The mechanism is the same as in
         * nature: the interfacial tension is lower than the tension of each liquid.
         */
        var mj = mat[j], oj = mj * MAT_STRIDE;
        var mix = (mj === mi) ? 1 : MIX_COHESION;
        var coh = (cohI + mp[oj + M_COH]) * 0.5 * mix;
        var cur = (curI + mp[oj + M_CURV]) * 0.5 * mix;

        // symmetrisation by density (Akinci): at a surface the force does not drop
        var K = 2 * rho0 / (rhoi + rhoj);
        if (coh > 0) {
          var q = r / hh;
          var spl = 16 * q * q * (1 - q) * (1 - q);   // 0 at r=0 and r=h, max at h/2
          var fmag = -coh * spl * K / r;
          ax += fmag * rx; ay += fmag * ry;
        }
        if (cur > 0) {
          ax -= cur * K * (nxi - nrmX[j]);
          ay -= cur * K * (nyi - nrmY[j]);
        }
      }
      if (vort > 0) {
        var l = Math.sqrt(ex * ex + ey * ey);
        if (l > 1e-8) {
          var o = omg[i] * vort / l;
          ax += ey * o; ay -= ex * o;    // (N x omega), N = (ex,ey)/l
        }
      }

      dvx[i] = visc * wx + ax * dt;
      dvy[i] = visc * wy + ay * dt;
    }
  };

  /*
   * XSPH is a per-step blend of the velocity towards the neighbours, not an
   * acceleration, so it carries no dt of its own. That is fine while the step is
   * always 1/60, but slow motion shortens the step, and a fixed blend applied more
   * often per second of model time turns the water into molasses: at 1/480 the mean
   * kinetic energy of a dam break fell to a tenth of the 1/60 value.
   *
   * So the blend is treated as what it physically is — a decay rate — and rescaled
   * to the length of the step: over dtScale steps a fraction visc each, what
   * survives is (1 - visc)^dtScale. At dt = 1/60 this is exactly the old number, so
   * ordinary playback is bit-for-bit unchanged. The same is done for wall friction
   * in phaseForcesApply.
   */
  Fluid.prototype._viscFor = function (dt) {
    var mp = this.matParams, dtScale = dt * 60, viscEff = this._viscEff;
    for (var k = 0; k < MAX_MAT; k++) {
      var v0 = mp[k * MAT_STRIDE + M_VISC];
      viscEff[k] = (dtScale === 1 || !(v0 > 0)) ? v0
                 : (v0 >= 1 ? 1 : 1 - Math.pow(1 - v0, dtScale));
    }
    return viscEff;
  };

  /*
   * Pass 1 over half lists. From the far end of a pair the curl term keeps its sign
   * (both r and the velocity difference flip), the normal term flips; only the density
   * each end divides by differs. Leaves the pair cache for pass 2, as phaseForces1 does.
   */
  Fluid.prototype.phaseForces1Half = function (n) {
    var nbr = this.nbr, ncount = this.ncount;
    var px = this.px, py = this.py, vx = this.vx, vy = this.vy;
    var rho = this.rho, rho0 = this.rho0;
    var hh = this.h, hh2 = hh * hh, kSpiky = this.kSpiky;
    var gmC = this.gmC, rC = this.scC;
    var A = this._accum();                     // per particle: [curl, normal x, normal y]
    var i, o;
    A.fill(0, 0, n * 3);
    for (i = 0; i < n; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = px[i], yi = py[i], vxi = vx[i], vyi = vy[i];
      var invRi = 1 / (rho[i] || rho0);
      var w = 0, sx = 0, sy = 0;
      for (var k = 0; k < cnt; k++) {
        var j = nbr[base + k];
        var rx = xi - px[j], ry = yi - py[j];
        var r2 = rx * rx + ry * ry;
        if (r2 >= hh2 || r2 < 1e-18) { gmC[base + k] = 0; continue; }
        var r = Math.sqrt(r2), t = hh - r;
        var g = kSpiky * t * t / r;
        gmC[base + k] = g; rC[base + k] = r;
        var gi = g / (rho[j] || rho0), gj = g * invRi;
        // the z component of the curl of the velocity
        var curl = (vx[j] - vxi) * ry - (vy[j] - vyi) * rx;
        var oj = j * 3;
        w += gi * curl; A[oj] += gj * curl;
        sx += gi * rx; sy += gi * ry; A[oj + 1] -= gj * rx; A[oj + 2] -= gj * ry;
      }
      o = i * 3;
      A[o] += w; A[o + 1] += sx; A[o + 2] += sy;
    }
    var omg = this.omg, nrmX = this.nrmX, nrmY = this.nrmY;
    for (i = 0; i < n; i++) {
      o = i * 3;
      omg[i] = A[o]; nrmX[i] = hh * A[o + 1]; nrmY[i] = hh * A[o + 2];
    }
  };

  /*
   * Pass 2 over half lists — the same forces as phaseForces2. Cohesion and curvature are
   * antisymmetric in the pair, so the far end gets the opposite; XSPH and the vorticity
   * gradient weigh each end by the other one's density and vorticity.
   */
  Fluid.prototype.phaseForces2Half = function (n, dt) {
    var nbr = this.nbr, ncount = this.ncount;
    var px = this.px, py = this.py, vx = this.vx, vy = this.vy;
    var rho = this.rho, rho0 = this.rho0, omg = this.omg;
    var hh = this.h, hh2 = hh * hh, k6 = this.k6;
    var vort = this.vorticity;
    var nrmX = this.nrmX, nrmY = this.nrmY;
    var mat = this.mat, mp = this.matParams;
    var gmC = this.gmC, rC = this.scC;
    var viscEff = this._viscFor(dt);
    // per particle: [xsph x, xsph y, force x, force y, vorticity grad x, vorticity grad y]
    var A = this._accum();
    var i, o;
    A.fill(0, 0, n * 6);
    for (i = 0; i < n; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = px[i], yi = py[i], vxi = vx[i], vyi = vy[i];
      var rhoi = rho[i] || rho0, invRi = 1 / rhoi;
      var nxi = nrmX[i], nyi = nrmY[i];
      var oAbsI = omg[i] < 0 ? -omg[i] : omg[i];
      var mi = mat[i], oi = mi * MAT_STRIDE;
      var cohI = mp[oi + M_COH], curI = mp[oi + M_CURV];
      var wx = 0, wy = 0, ax = 0, ay = 0, ex = 0, ey = 0;
      for (var k = 0; k < cnt; k++) {
        var g = gmC[base + k];
        if (g === 0) continue;
        var j = nbr[base + k];
        var r = rC[base + k];
        var rx = xi - px[j], ry = yi - py[j];
        var rhoj = rho[j] || rho0, invRj = 1 / rhoj;
        var tt = hh2 - (rx * rx + ry * ry);
        var wpoly = k6 * tt * tt * tt;
        var oj = j * 6;

        // XSPH: smoothing of the velocity field
        var dvx = vx[j] - vxi, dvy = vy[j] - vyi;
        var iwi = wpoly * invRj, iwj = wpoly * invRi;
        wx += dvx * iwi; wy += dvy * iwi;
        A[oj] -= dvx * iwj; A[oj + 1] -= dvy * iwj;

        // the gradient of the magnitude of the vorticity
        if (vort > 0) {
          var oAbsJ = omg[j] < 0 ? -omg[j] : omg[j];
          var gvi = g * oAbsJ * invRj, gvj = g * oAbsI * invRi;
          ex += gvi * rx; ey += gvi * ry;
          A[oj + 4] -= gvj * rx; A[oj + 5] -= gvj * ry;
        }

        // the tension between a pair — see phaseForces2 for why like holds on to like
        var mj = mat[j], om = mj * MAT_STRIDE;
        var mix = (mj === mi) ? 1 : MIX_COHESION;
        var coh = (cohI + mp[om + M_COH]) * 0.5 * mix;
        var cur = (curI + mp[om + M_CURV]) * 0.5 * mix;
        var K = 2 * rho0 / (rhoi + rhoj);
        if (coh > 0) {
          var q = r / hh;
          var spl = 16 * q * q * (1 - q) * (1 - q);
          var fmag = -coh * spl * K / r;
          var fx = fmag * rx, fy = fmag * ry;
          ax += fx; ay += fy; A[oj + 2] -= fx; A[oj + 3] -= fy;
        }
        if (cur > 0) {
          var cx = cur * K * (nxi - nrmX[j]), cy = cur * K * (nyi - nrmY[j]);
          ax -= cx; ay -= cy; A[oj + 2] += cx; A[oj + 3] += cy;
        }
      }
      o = i * 6;
      A[o] += wx; A[o + 1] += wy; A[o + 2] += ax; A[o + 3] += ay;
      A[o + 4] += ex; A[o + 5] += ey;
    }
    var dvxA = this.dx, dvyA = this.dy;
    for (i = 0; i < n; i++) {
      o = i * 6;
      var fx2 = A[o + 2], fy2 = A[o + 3];
      if (vort > 0) {
        var ex2 = A[o + 4], ey2 = A[o + 5];
        var l = Math.sqrt(ex2 * ex2 + ey2 * ey2);
        if (l > 1e-8) {
          var vf = omg[i] * vort / l;
          fx2 += ey2 * vf; fy2 -= ex2 * vf;  // (N x omega), N = (ex,ey)/l
        }
      }
      var visc = viscEff[mat[i]];
      dvxA[i] = visc * A[o] + fx2 * dt;
      dvyA[i] = visc * A[o + 1] + fy2 * dt;
    }
  };

  /* Applying the accumulated increments + wall friction and wetting. */
  Fluid.prototype.phaseForcesApply = function (i0, i1, dt) {
    var vx = this.vx, vy = this.vy, dvx = this.dx, dvy = this.dy;
    var i, dtScale = dt * 60;
    for (i = i0; i < i1; i++) { vx[i] += dvx[i]; vy[i] += dvy[i]; }
    if (!this.solid) return;
    var hh = this.h;
    var bd = this.bdist, bnx = this.bnx, bny = this.bny;
    var mat = this.mat, mp = this.matParams;
    var rho = this.rho, invRho0 = 1 / this.rho0;
    var gx = this.gravityX, gy = this.gravityY;
    var g = Math.sqrt(gx * gx + gy * gy) || 9.81;
    var climb = this.wetClimb;
    for (i = i0; i < i1; i++) {
      var d = bd[i];
      if (d >= hh) continue;
      var o = mat[i] * MAT_STRIDE;
      var fr = mp[o + M_FRIC], ad = mp[o + M_ADH];
      var nx = bnx[i], ny = bny[i];
      var vn = vx[i] * nx + vy[i] * ny;
      var w = 1 - d / hh; if (w < 0) w = 0;
      var tvx = vx[i] - vn * nx, tvy = vy[i] - vn * ny;
      // a per-step damping fraction, rescaled to the step like the XSPH blend above
      var f = fr * w * w;
      if (dtScale !== 1 && f > 0) f = f >= 1 ? 1 : 1 - Math.pow(1 - f, dtScale);
      vx[i] -= tvx * f; vy[i] -= tvy * f;

      if (ad === 0 || d <= 0) continue;

      // pressing against the wall — this is what the film is due to, but it lifts no meniscus
      var a = ad * w * w * g * dt * 0.35;
      vx[i] -= nx * a; vy[i] -= ny * a;

      /*
       * The contact line force — what the meniscus is actually due to.
       *
       * Pressing along the normal cannot lift the water: the normal is perpendicular to
       * the wall, and the constraint immediately returns the particle to the equilibrium
       * offset. In nature wetting rests on something else — on the uncompensated tension
       * where a free surface meets a wall. That force is directed ALONG the wall and is
       * the stronger the sharper the contact angle. So we apply it tangentially and only
       * right at the contact line: a particle has to be both at the wall and on the free
       * surface.
       *
       * The sign is taken from the coefficient: >0 means the liquid wets and creeps
       * upwards (water, oil), <0 means it does not wet and retreats downwards, giving a
       * convex meniscus and beads (mercury, contact angle 140°).
       *
       * The weight is a BELL in the density, and this is essential. The first attempt took
       * "the fewer the neighbours, the stronger" — that is, the higher the film had
       * climbed, the harder it was pulled further. The feedback is positive: below the
       * threshold nothing moved at all, and above it the water crawled up the wall for the
       * whole height of the vessel. The bell leaves the force only where it belongs — right
       * at the contact line, where the density is intermediate. A film that has risen falls
       * out of it, and the climb stops at equilibrium on its own.
       */
      var q = rho[i] * invRho0;
      var surf = (q - 0.45) * (0.98 - q) * 14;
      if (surf <= 0) continue;
      if (surf > 1) surf = 1;
      var sx = -ny, sy = nx;                 // the tangent to the wall
      if (sx * gx + sy * gy > 0) { sx = -sx; sy = -sy; }   // turn it against gravity
      /*
       * A safety catch: the lifting force cannot exceed gravity. Otherwise there is no
       * equilibrium in principle — the water crawls up the wall for the whole height of
       * the vessel, which is exactly what was observed with a large coefficient.
       */
      var k = ad * surf * w * climb;
      if (k > 0.92) k = 0.92; else if (k < -0.92) k = -0.92;
      var c = k * g * dt;
      vx[i] += sx * c; vy[i] += sy * c;
    }
  };

  /*
   * Diagnostics of foaming (Ihmsen et al. 2012, simplified):
   * the trapped air is the sum of the relative velocities of approaching neighbours,
   * multiplied by the kinetic energy and the density deficit at the surface.
   * computeFoam is the per-thread version over full lists, computeFoamHalf the
   * single-threaded one over half lists; both end in _foamFrom.
   *
   * Each liquid has its own foam: beer foam is stabilised by protein and lives for
   * seconds, water foam collapses in fractions of a second, mercury does not foam at all.
   * The decay depends only on the material, so it is taken once per step, not per particle. */
  Fluid.prototype._foamDecay = function (dt) {
    var t = this._decayT || (this._decayT = new Float64Array(MAX_MAT)), mp = this.matParams;
    for (var m = 0; m < MAX_MAT; m++) t[m] = Math.exp(-dt / mp[m * MAT_STRIDE + M_FOAMLIFE]);
    return t;
  };

  /* The foam source of one particle from its trapped air ta and its neighbour count nb. */
  Fluid.prototype._foamFrom = function (i, ta, nb, dt, decayT) {
    var vxi = this.vx[i], vyi = this.vy[i], hh = this.h;
    var mo = this.mat[i] * MAT_STRIDE, nrm = this.matParams[mo + M_FOAM];
    var v2 = vxi * vxi + vyi * vyi;
    var ke = 0.5 * v2;
    // Fragmentation: few neighbours means a particle is on a rim or in spray.
    // That alone is not enough: an even falling jet also has few neighbours, and it
    // stays transparent. So the term works only together with the relative motion ta —
    // that is, when the jet is really being torn apart.
    var frag = 1 - Math.min(1, nb / 8);
    var wall = (this.bdist[i] < hh * 0.7 && v2 > 6) ? Math.min(1, (v2 - 6) / 26) : 0;
    var gen = Math.min(1, ta / 12) * Math.min(1, ke / 4)
            + Math.min(1, ta / 16) * frag * frag * 0.45
            + wall * 0.5;
    var f = this.foam[i] * decayT[this.mat[i]] + gen * dt * nrm;
    this.foam[i] = f > 1.5 ? 1.5 : f;
  };

  /* The same over half lists: the trapped-air term of a pair is the same from both ends. */
  Fluid.prototype.computeFoamHalf = function (n, dt) {
    var nbr = this.nbr, ncount = this.ncount;
    var qx = this.qx, qy = this.qy, vx = this.vx, vy = this.vy;
    var hh = this.h, hh2 = hh * hh;
    var A = this._accum();                     // per particle: [trapped air, neighbours]
    var i;
    A.fill(0, 0, n * 2);
    for (i = 0; i < n; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = qx[i], yi = qy[i], vxi = vx[i], vyi = vy[i];
      var ta = 0, nb = 0;
      for (var k = 0; k < cnt; k++) {
        var j = nbr[base + k];
        var rx = xi - qx[j], ry = yi - qy[j];
        var r2 = rx * rx + ry * ry;
        if (r2 >= hh2 || r2 < 1e-18) continue;
        var oj = j << 1;
        nb++; A[oj + 1]++;
        var dvx = vxi - vx[j], dvy = vyi - vy[j];
        var dv2 = dvx * dvx + dvy * dvy;
        if (dv2 < 1e-8) continue;
        var r = Math.sqrt(r2), dv = Math.sqrt(dv2);
        // (1 - v_hat·x_hat)/2: one when the particles go head-on
        var dot = (dvx * rx + dvy * ry) / (dv * r);
        var tp = dv * (1 - dot) * 0.5 * (1 - r / hh);
        ta += tp; A[oj] += tp;
      }
      A[i << 1] += ta; A[(i << 1) + 1] += nb;
    }
    var decayT = this._foamDecay(dt);
    for (i = 0; i < n; i++) this._foamFrom(i, A[i << 1], A[(i << 1) + 1], dt, decayT);
  };

  Fluid.prototype.computeFoam = function (i0, i1, dt) {
    var nbr = this.nbr, ncount = this.ncount;
    var qx = this.qx, qy = this.qy, vx = this.vx, vy = this.vy;
    var hh = this.h, hh2 = hh * hh;
    var decayT = this._foamDecay(dt);
    for (var i = i0; i < i1; i++) {
      var cnt = ncount[i], base = i * MAXN;
      var xi = qx[i], yi = qy[i], vxi = vx[i], vyi = vy[i];
      var ta = 0, nb = 0;
      for (var k = 0; k < cnt; k++) {
        var j = nbr[base + k];
        var rx = xi - qx[j], ry = yi - qy[j];
        var r2 = rx * rx + ry * ry;
        if (r2 >= hh2 || r2 < 1e-18) continue;
        nb++;
        var dvx = vxi - vx[j], dvy = vyi - vy[j];
        var dv2 = dvx * dvx + dvy * dvy;
        if (dv2 < 1e-8) continue;
        var r = Math.sqrt(r2), dv = Math.sqrt(dv2);
        // (1 - v_hat·x_hat)/2: one when the particles go head-on
        var dot = (dvx * rx + dvy * ry) / (dv * r);
        ta += dv * (1 - dot) * 0.5 * (1 - r / hh);
      }
      this._foamFrom(i, ta, nb, dt, decayT);
    }
  };

  Fluid.prototype.maxVelocity = function () {
    var m = 0, n = this.n;
    for (var i = 0; i < n; i++) {
      var s = this.vx[i] * this.vx[i] + this.vy[i] * this.vy[i];
      if (s > m) m = s;
    }
    return Math.sqrt(m);
  };

  Fluid.prototype.hasNaN = function () {
    for (var i = 0; i < this.n; i++) {
      if (!isFinite(this.px[i]) || !isFinite(this.py[i]) ||
          !isFinite(this.vx[i]) || !isFinite(this.vy[i])) return true;
    }
    return false;
  };

  Fluid.prototype.meanCompression = function () {
    var s = 0, n = this.n;
    if (!n) return 0;
    for (var i = 0; i < n; i++) {
      var c = this.rho[i] / this.rho0 - 1;
      if (c > 0) s += c;
    }
    return s / n;
  };

  /*
   * Is there a particle closer than r to a point? Over the same neighbour grid.
   * After a step px == qx, so the grid is current for the present positions too.
   *
   * The grid only covers what the last sort saw, and add() appends past its end. Those
   * newcomers have to be checked separately, or a caller that adds particles and asks
   * again before the next step — the pour tool, which can run more than once between
   * two steps — cannot see what it just added and stacks a second particle on the very
   * same lattice node. Coincident particles are an infinite density, and the next
   * projection blows them apart: pouring exploded instead of falling. The tail is one
   * pour long, so scanning it linearly costs nothing.
   */
  Fluid.prototype.hasParticleNear = function (x, y, r) {
    var inv = 1 / this.cell, gnx = this.gnx, gny = this.gny, gs = this.gstart;
    var px = this.px, py = this.py, r2 = r * r;
    var dx, dy;
    // n can shrink between sorts (removeInside, the drain button), so never trust
    // gridN to still be inside the live range
    var gridN = this.gridN < this.n ? this.gridN : this.n;
    for (var u = gridN; u < this.n; u++) {
      dx = x - px[u]; dy = y - py[u];
      if (dx * dx + dy * dy < r2) return true;
    }
    var cx = (x * inv + 1) | 0, cy = (y * inv + 2) | 0;
    if (cx < 0) cx = 0; else if (cx >= gnx) cx = gnx - 1;
    if (cy < 0) cy = 0; else if (cy >= gny) cy = gny - 1;
    var x0 = cx > 0 ? cx - 1 : 0, x1 = cx < gnx - 1 ? cx + 1 : gnx - 1;
    var y0 = cy > 0 ? cy - 1 : 0, y1 = cy < gny - 1 ? cy + 1 : gny - 1;
    for (var gy = y0; gy <= y1; gy++) {
      var rb = gy * gnx, s = gs[rb + x0], e = gs[rb + x1 + 1];
      if (e > gridN) e = gridN;
      for (var j = s; j < e; j++) {
        dx = x - px[j]; dy = y - py[j];
        if (dx * dx + dy * dy < r2) return true;
      }
    }
    return false;
  };

  /*
   * Remove the particles that ended up inside a solid body. This is needed when a wall is
   * drawn straight over the water: otherwise the solver shoots the trapped particles out
   * at an enormous speed. The removal reads as "the wall displaced the water".
   */
  Fluid.prototype.removeInside = function (margin) {
    var solid = this.solid;
    if (!solid) return 0;
    margin = margin === undefined ? this.wallOffset * 0.5 : margin;
    var removed = 0;
    for (var i = this.n - 1; i >= 0; i--) {
      if (solid.sample(this.px[i], this.py[i]) < margin) { this.remove(i); removed++; }
    }
    return removed;
  };

  /*
   * A "hand" in the water: we drag the liquid behind the cursor.
   *
   * There used to be a small acceleration applied here — and it was of no use: the cursor
   * passes a particle in a couple of frames and manages to add a few centimetres per
   * second to it. The right model is clinging to a moving body: the water next to it moves
   * along with it. So the velocity is drawn towards the velocity of the cursor with a
   * weight that falls off from the centre.
   *
   * From this it also follows that a still cursor damps the flow — exactly like a real
   * obstacle lowered into a stream.
   */
  Fluid.prototype.applyStir = function (cx, cy, radius, tvx, tvy, blend) {
    var n = this.n, px = this.px, py = this.py, vx = this.vx, vy = this.vy;
    var r2 = radius * radius;
    for (var i = 0; i < n; i++) {
      var dx = px[i] - cx, dy = py[i] - cy;
      var d2 = dx * dx + dy * dy;
      if (d2 > r2) continue;
      var w = 1 - Math.sqrt(d2) / radius;
      var k = blend * w * w;
      if (k > 0.9) k = 0.9;
      vx[i] += (tvx - vx[i]) * k;
      vy[i] += (tvy - vy[i]) * k;
    }
  };

  /* ------------------------------------------------------------------ */
  /*
   * Emitter — the tap. The jet is emitted not as "so many particles per frame" but in rows
   * with the equilibrium spacing dp: the point of emission travels along with the jet, and
   * a new row is born exactly when the previous one has moved off by the distance between
   * the layers. Otherwise the particles pour into one another, the density at the place of
   * birth jumps several times over, and the solver scatters them with an explosion.
   */
  function Emitter(fluid, cfg) {
    this.f = fluid;
    this.x = cfg.x; this.y = cfg.y;
    this.dirX = cfg.dirX !== undefined ? cfg.dirX : 0;
    this.dirY = cfg.dirY !== undefined ? cfg.dirY : 1;
    this.speed = cfg.speed !== undefined ? cfg.speed : 2.2;
    this.width = cfg.width !== undefined ? cfg.width : fluid.dp * 5;
    this.on = cfg.on !== undefined ? cfg.on : true;
    this.mat = cfg.mat || 0;                     // what we pour
    this.acc = 0;
    this.row = 0;
  }

  Emitter.prototype.step = function (dt) {
    if (!this.on) return 0;
    var f = this.f;
    if (f.n >= f.max) return 0;
    var dp = f.dp, rowGap = dp * SQRT3_2;
    var dl = Math.sqrt(this.dirX * this.dirX + this.dirY * this.dirY) || 1;
    var dx = this.dirX / dl, dy = this.dirY / dl;
    var tx = -dy, ty = dx;                       // across the jet
    this.acc += this.speed * dt;
    var made = 0;
    var guard = 0;
    while (this.acc >= rowGap && f.n < f.max && guard++ < 8) {
      this.acc -= rowGap;
      this.row++;
      // we move the row back by the distance covered since its birth,
      // so that the jet is continuous instead of pulsing in packs
      var back = this.acc;
      var cols = Math.max(1, Math.floor(this.width / dp));
      var off = (this.row % 2) ? 0.5 : 0;
      var half = (cols - 1) * 0.5;
      for (var c = 0; c < cols; c++) {
        var s = (c - half + off) * dp;
        var x = this.x + tx * s + dx * back;
        var y = this.y + ty * s + dy * back;
        if (f.solid && f.solid.sample(x, y) < f.wallOffset) continue;
        if (f.hasParticleNear(x, y, dp * 0.8)) continue;
        if (f.add(x, y, dx * this.speed, dy * this.speed, this.mat) < 0) break;
        made++;
      }
    }
    if (this.acc > rowGap * 8) this.acc = 0;     // insurance against accumulation
    return made;
  };

  /* ------------------------------------------------------------------ */
  /*
   * Diffuse — spray, foam and bubbles (Ihmsen et al. 2012).
   * The type of a particle is decided by the local density of water around it:
   *   spray  — almost no water: free flight, gravity and air friction
   *   foam   — on the surface: floats along with the water, melts fast
   *   bubble — inside the water: floats up (Archimedes) with drag
   */
  function Diffuse(fluid, maxCount) {
    this.f = fluid;
    this.max = maxCount || 14000;
    var m = this.max;
    this.n = 0;
    this.px = new Float32Array(m); this.py = new Float32Array(m);
    this.vx = new Float32Array(m); this.vy = new Float32Array(m);
    this.life = new Float32Array(m);
    this.life0 = new Float32Array(m);
    this.type = new Uint8Array(m);
    this.size = new Float32Array(m);
    this.mat = new Uint8Array(m);     // which liquid a splash came from — for the colour
    this.rate = 1.0;
    this.buoyancy = 5.5;
    this.dragCoef = 4.0;      // the coupling of a bubble to the flow of the water
    /*
     * The air drag for spray is quadratic in the velocity and inversely proportional to
     * the size of a droplet, as it is for a real sphere:
     *   a = (3 rho_air C_d) / (4 rho_water d) * v^2
     * Hence small droplets die out in fractions of a second and settle next to the splash,
     * while large ones fly far. With the linear friction that used to be here, all the
     * spray shot halfway across the screen alike.
     */
    this.airDrag = 0.32;
    this._probe = [0, 0];
  }

  Diffuse.prototype.spawn = function (x, y, vx, vy, life, size, mat) {
    if (this.n >= this.max) return;
    var i = this.n++;
    this.px[i] = x; this.py[i] = y;
    this.vx[i] = vx; this.vy[i] = vy;
    this.life[i] = life; this.life0[i] = life;
    this.size[i] = size; this.type[i] = 0;
    this.mat[i] = mat || 0;
  };

  Diffuse.prototype.kill = function (i) {
    var last = --this.n;
    if (i !== last) {
      this.px[i] = this.px[last]; this.py[i] = this.py[last];
      this.vx[i] = this.vx[last]; this.vy[i] = this.vy[last];
      this.life[i] = this.life[last]; this.life0[i] = this.life0[last];
      this.type[i] = this.type[last]; this.size[i] = this.size[last];
      this.mat[i] = this.mat[last];
    }
  };

  Diffuse.prototype.clear = function () { this.n = 0; };

  Diffuse.prototype.emit = function (dt) {
    var f = this.f, n = f.n, foam = f.foam, dp = f.dp;
    var budget = Math.min(900, this.max - this.n);
    if (budget <= 0 || this.rate <= 0) return;
    for (var i = 0; i < n; i++) {
      var g = foam[i];
      if (g < 0.3) continue;
      var k = (g - 0.3) * this.rate * 0.9 * dt * 60;
      var cnt = k | 0;
      if (Math.random() < k - cnt) cnt++;
      if (cnt > 2) cnt = 2;
      for (var c = 0; c < cnt && budget > 0; c++, budget--) {
        var a = Math.random() * Math.PI * 2;
        var r = Math.sqrt(Math.random()) * dp * 1.1;
        var sp = 0.2 + Math.random() * 0.7;
        // the size goes by the square of a random value: there are many small droplets
        // and only a few large ones — as in the real break-up of a jet
        var u = Math.random();
        this.spawn(f.px[i] + Math.cos(a) * r, f.py[i] + Math.sin(a) * r,
                   f.vx[i] * 0.85 + Math.cos(a) * sp, f.vy[i] * 0.85 + Math.sin(a) * sp,
                   0.45 + Math.random() * 1.3, 0.25 + u * u * 1.25, f.mat[i]);
      }
      if (budget <= 0) break;
    }
  };

  Diffuse.prototype.step = function (dt) {
    this.emit(dt);
    var f = this.f, solid = f.solid;
    var hh = f.h, h2 = hh * hh, rho0 = f.rho0, k6 = f.k6;
    var gx = f.gravityX, gy = f.gravityY;
    var probe = this._probe;
    var inv = 1 / f.cell, gnx = f.gnx, gny = f.gny;
    var gs = f.gstart, fx = f.px, fy = f.py, fvx = f.vx, fvy = f.vy;

    for (var i = this.n - 1; i >= 0; i--) {
      this.life[i] -= dt;
      if (this.life[i] <= 0) { this.kill(i); continue; }
      var x = this.px[i], y = this.py[i];

      var cx = (x * inv + 1) | 0, cy = (y * inv + 2) | 0;
      var dens = 0, avx = 0, avy = 0, wsum = 0;
      if (cx >= 0 && cx < gnx && cy >= 0 && cy < gny) {
        var x0 = cx > 0 ? cx - 1 : 0, x1 = cx < gnx - 1 ? cx + 1 : gnx - 1;
        var y0 = cy > 0 ? cy - 1 : 0, y1 = cy < gny - 1 ? cy + 1 : gny - 1;
        for (var gyy = y0; gyy <= y1; gyy++) {
          var rb = gyy * gnx;
          var s = gs[rb + x0], e = gs[rb + x1 + 1];
          for (var j = s; j < e; j++) {
            var rx = x - fx[j], ry = y - fy[j];
            var r2 = rx * rx + ry * ry;
            if (r2 >= h2) continue;
            var t = h2 - r2, w = k6 * t * t * t;
            dens += w; avx += fvx[j] * w; avy += fvy[j] * w; wsum += w;
          }
        }
      }
      if (wsum > 0) { avx /= wsum; avy /= wsum; }
      var ratio = dens / rho0;

      var vxi = this.vx[i], vyi = this.vy[i];
      if (ratio < 0.3) {                       // SPRAY
        this.type[i] = 0;
        vxi += gx * dt; vyi += gy * dt;
        var sp2 = vxi * vxi + vyi * vyi;
        if (sp2 > 1e-6) {
          var dec = this.airDrag / Math.max(this.size[i], 0.25) * Math.sqrt(sp2) * dt;
          if (dec > 0.85) dec = 0.85;
          vxi -= vxi * dec; vyi -= vyi * dec;
        }
      } else if (ratio < 0.85) {               // FOAM
        this.type[i] = 1;
        vxi = avx; vyi = avy;
        this.life[i] -= dt * 0.5;
      } else {                                 // BUBBLES
        this.type[i] = 2;
        vxi += ((avx - vxi) * this.dragCoef - gx * this.buoyancy) * dt;
        vyi += ((avy - vyi) * this.dragCoef - gy * this.buoyancy) * dt;
      }
      this.vx[i] = vxi; this.vy[i] = vyi;

      var nx2 = x + vxi * dt, ny2 = y + vyi * dt;
      if (solid) {
        var d = solid.sample(nx2, ny2);
        if (d < 0.004) {
          d = solid.probe(nx2, ny2, probe);
          nx2 += probe[0] * (0.004 - d); ny2 += probe[1] * (0.004 - d);
          var vn = this.vx[i] * probe[0] + this.vy[i] * probe[1];
          if (vn < 0) {
            this.vx[i] = (this.vx[i] - vn * probe[0]) * 0.55;
            this.vy[i] = (this.vy[i] - vn * probe[1]) * 0.55;
          }
          if (this.type[i] === 0) this.life[i] -= dt * 2.5;
        }
      }
      this.px[i] = nx2; this.py[i] = ny2;
      if (ny2 > f.height + 0.5 || nx2 < -0.5 || nx2 > f.width + 0.5) this.kill(i);
    }
  };

  return { Fluid: Fluid, Diffuse: Diffuse, Emitter: Emitter,
           MAXN: MAXN, buildBoundaryTable: buildBoundaryTable,
           MATERIALS: MATERIALS, MIX_COHESION: MIX_COHESION,
           REF_DENSITY: REF_DENSITY, BUOY_GAIN: BUOY_GAIN,
           SKIN_N: SKIN_N, T_AMBIENT: T_AMBIENT };
}));
