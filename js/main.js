/*
 * main.js — the scene, the input and the loop.
 *
 * A world of 8 x 4.5 m, a canvas of 1280 x 720 (160 pixels per metre), gravity 9.81.
 * The scale is chosen so that water falls on screen at a recognisable speed while
 * the time step of 1/60 stays within the CFL limit for the kernel.
 */
(function () {
  'use strict';

  var APP_VERSION = '8';        // busts the worker cache on edits
  var CW = 1280, CH = 720;
  var WORLD_W = 8.0, WORLD_H = 4.5;
  var PX_PER_M = CW / WORLD_W;
  var CELL_PX = 4;

  // The ceilings are taken from the measured budget (~2.5-4 us per particle per frame):
  // this is an upper bound, below which the governor will adjust itself anyway.
  var QUALITY = {
    low:    { dpPx: 9.5, cap: 5000 },
    medium: { dpPx: 7.5, cap: 5000 },
    high:   { dpPx: 6.0, cap: 6000 }
  };

  var canvas = document.getElementById('c');
  canvas.width = CW; canvas.height = CH;

  var app = {
    quality: 'medium',
    graphics: 'simple',
    paused: false,
    tool: 'wall',
    material: 0,        // what we pour: 0 water, 1 oil, 2 beer, 3 mercury
    speed: 1.0,         // time speed: 1 = real time
    brush: 26,          // pixels
    stirStrength: 0.5,  // how strongly the water clings to the cursor
    solid: null, fluid: null, diffuse: null, emitter: null, renderer: null,
    fallback: null,
    time: 0,
    maxLive: 26000, throttled: false,
    pool: null, threads: 1, parReason: null, snap: null, timeView: null,
    diffuseView: null, view: null,
    pendingPrime: null,
    physMs: 8, renderMs: 4, fps: 60, steps: 1,
    render: {
      tankDepth: 2.4, absorb: 1.0, scatter: 1.0, refract: 22, height: 1.6,
      foam: 1.0, specular: 0.55, smooth: 1, stretch: 0.22, blur: 14,
      // the bloom threshold is measured: at 1.0 nothing in the frame turned out
      // to be brighter than it, and the glow simply never switched on
      ripple: 0.30, exposure: 1.25, bloom: 1.1, bloomThresh: 0.28, vignette: 0.70,
      // the panel brightness is picked by measurement: at 0.95 it settles on screen
      // around 0.8 — bright, but with room to spare before white, so that the water
      // is left some space to show its colour against the light
      foamLight: 0.42, backLight: 0.95, fill: 3.2,
      diffuseScale: 2.8, time: 0
    }
  };

  /* ------------------------------------------------------------------ */
  /* Building the world                                                  */

  function build(keepWalls) {
    var q = QUALITY[app.quality];
    var dp = q.dpPx / PX_PER_M;
    var nx = Math.ceil(CW / CELL_PX), ny = Math.ceil(CH / CELL_PX);
    var MAXP = 22000;

    if (app.pool) { app.pool.dispose(); app.pool = null; }

    // In multi-threaded mode both the wall field and all the solver arrays have to
    // lie in shared memory — otherwise the worker threads will not see them.
    var par = Parallel.available();
    var oldMask = keepWalls && app.solid ? app.solid.mask.slice() : null;
    var distBuf = par ? new SharedArrayBuffer(nx * ny * 4) : null;
    var solid = new SDF.Solid(nx, ny, CELL_PX / PX_PER_M, distBuf);
    if (oldMask && oldMask.length === solid.mask.length) solid.mask.set(oldMask);
    else solid.addBorder(3);
    solid.rebuild();

    var probe = new WaterSolver.Fluid({ width: WORLD_W, height: WORLD_H, spacing: dp,
                                        maxParticles: 8 });
    var cells = probe.gnx * probe.gny + 1;
    var arena = par ? makeArena(new SharedArrayBuffer(
                        WaterSolver.Fluid.arenaBytes(MAXP, cells))) : null;

    var fluid = new WaterSolver.Fluid({
      width: WORLD_W, height: WORLD_H, spacing: dp,
      maxParticles: MAXP, solid: solid, arena: arena
    });
    var diffuse = new WaterSolver.Diffuse(fluid, 14000);
    var emitter = new WaterSolver.Emitter(fluid, {
      x: WORLD_W * 0.5, y: 0.16, dirX: 0, dirY: 1,
      speed: 2.4, width: dp * 6, on: true
    });

    app.solid = solid; app.fluid = fluid; app.diffuse = diffuse; app.emitter = emitter;
    app.maxLive = q.cap;
    app.snap = { px: new Float32Array(MAXP), py: new Float32Array(MAXP),
                 vx: new Float32Array(MAXP), vy: new Float32Array(MAXP),
                 foam: new Float32Array(MAXP), mat: new Int32Array(MAXP), n: 0 };
    app.timeView = { px: new Float32Array(MAXP), py: new Float32Array(MAXP), n: 0 };
    app.diffuseView = { px: new Float32Array(14000), py: new Float32Array(14000), n: 0 };
    startPool(fluid, solid);

    if (!app.renderer) {
      app.renderer = new WaterRender.Renderer(canvas, {
        pxPerM: PX_PER_M, maxParticles: 22000, maxDiffuse: 14000
      });
      if (!app.renderer.ok) {
        app.fallback = makeFallback();
        note('The pretty render is unavailable: ' + app.renderer.reason + ' — simple mode');
      }
    }
    if (app.renderer.ok) {
      app.renderer.calibrate(q.dpPx, fluid.h * PX_PER_M * 1.6);
      app.renderer.setMaterials(WaterSolver.MATERIALS);
      app.renderer.uploadSdf(solid);
    }
    emitter.mat = app.material;
    syncUI();
  }

  function makeArena(buf) {
    var off = 0;
    return {
      buf: buf,
      f32: function (n) { var a = new Float32Array(buf, off, n); off += n * 4; return a; },
      i32: function (n) { var a = new Int32Array(buf, off, n); off += n * 4; return a; }
    };
  }

  /* Bring up the pool of worker threads. If there is no shared memory — we run on one. */
  function startPool(fluid, solid) {
    app.threads = 1;
    var why = Parallel.reason();
    if (why) { app.parReason = why; return; }
    /*
     * Three threads is not "how many cores" but a measured optimum. Beyond that the
     * limit is not the computation (the threads split it almost perfectly) but the
     * barriers: there are several dozen per frame, and at each one somebody waits for
     * somebody. The more threads, the more often someone is late. The value is exposed
     * in the interface — on another machine the optimum may be different.
     */
    var want = app.threadsWanted || 3;
    try {
      app.pool = new Parallel.Pool({
        fluid: fluid, solid: solid, threads: want, version: APP_VERSION,
        onReady: function () { app.threads = want; app.parReason = null; syncUI(); },
        onError: function (m) { app.parReason = m; app.pool = null; app.threads = 1; }
      });
      app.pool.onStepDone = onPhysicsDone;
    } catch (e) {
      app.parReason = e.message; app.pool = null;
    }
  }

  /* ------------------------------------------------------------------ */
  /* Scenes                                                              */

  var scenes = {
    empty: function () {},

    // The bowl: the lower half of an ellipse. y grows downwards, so the bottom is
    // in the middle of the span, and the edges rise upwards.
    bowl: function (s) {
      var cx = WORLD_W * 0.5, top = 2.05, rx = 2.5, ry = 1.85;
      for (var t = -1; t <= 1; t += 0.003)
        s.paintCircle(cx + t * rx, top + Math.sqrt(Math.max(0, 1 - t * t)) * ry, 0.1, 1);
    },

    // The cascade: two ledges with a rim wall, the water spills downwards
    waterfall: function (s) {
      s.paintRect(0.0, 1.70, 3.30, 1.86, 1);
      s.paintRect(3.14, 1.70, 3.30, 2.30, 1);
      s.paintRect(4.30, 2.80, 8.00, 2.96, 1);
      s.paintRect(4.30, 2.80, 4.46, 3.42, 1);
      s.paintRect(0.0, 3.90, 8.00, 4.06, 1);
    },

    // The funnel: converging walls with a narrow throat and a receiving tray
    funnel: function (s) {
      var cx = WORLD_W * 0.5;
      for (var t = 0; t <= 1; t += 0.003) {
        var y = 1.35 + t * 1.55;
        var w = 2.6 * (1 - t) + 0.13;
        s.paintCircle(cx - w, y, 0.09, 1);
        s.paintCircle(cx + w, y, 0.09, 1);
      }
      s.paintRect(0, 4.00, 8.00, 4.14, 1);
    },

    // The steps: the water runs down in a zigzag
    steps: function (s) {
      for (var i = 0; i < 5; i++) {
        var y = 1.15 + i * 0.60;
        var x0 = (i % 2) ? 0.0 : WORLD_W - 5.4;
        s.paintRect(x0, y, x0 + 5.4, y + 0.13, 1);
        if (i % 2) s.paintRect(x0 + 5.4 - 0.13, y, x0 + 5.4, y + 0.34, 1);
        else s.paintRect(x0, y, x0 + 0.13, y + 0.34, 1);
      }
    },

    // The dam: a partition, with water poured on the left
    dam: function (s) {
      s.paintRect(3.05, 0.9, 3.25, 4.2, 1);
    },

    // A ready-made siphon: an upper tank, a lower receiver and a narrow U-tube.
    // The liquid is added separately after the SDF is rebuilt, so that the tube
    // loads already primed and starts pumping the water right away.
    siphon: function (s) {
      s.paintRect(0.40, 1.00, 2.70, 3.82, 1);
      s.paintRect(0.65, 0.80, 2.45, 3.55, 0);

      s.paintRect(5.00, 3.00, 7.60, 4.45, 1);
      s.paintRect(5.25, 2.80, 7.35, 4.20, 0);

      s.paintRect(1.15, 0.35, 1.85, 2.90, 1);
      s.paintRect(1.15, 0.35, 6.20, 1.00, 1);
      s.paintRect(5.50, 0.35, 6.20, 3.75, 1);
      s.paintRect(1.35, 0.55, 1.65, 2.96, 0);
      s.paintRect(1.35, 0.55, 6.00, 0.80, 0);
      s.paintRect(5.70, 0.55, 6.00, 3.82, 0);
    }
  };

  function fillSiphonScene() {
    var f = app.fluid, dp = f.dp, dy = dp * Math.sqrt(3) * 0.5;
    var row = 0;
    for (var y = 0.5 + dp * 0.5; y < 4.2; y += dy, row++) {
      var off = row % 2 ? dp * 0.5 : 0;
      for (var x = 0.45 + dp * 0.5 + off; x < 7.55; x += dp) {
        var source = x > 0.65 && x < 2.45 && y > 1.55 && y < 3.55;
        var receiver = x > 5.25 && x < 7.35 && y > 3.92 && y < 4.20;
        var tube = (x > 1.35 && x < 1.65 && y > 0.55 && y < 2.96) ||
          (x > 1.35 && x < 6.00 && y > 0.55 && y < 0.80) ||
          (x > 5.70 && x < 6.00 && y > 0.55 && y < 3.82);
        if ((source || receiver || tube) && f.solid.sample(x, y) > f.wallOffset)
          f.add(x, y, 0, 0, 0);
      }
    }
  }

  function loadScene(name, withWater) {
    pendingPour = null;
    app.solid.clear(true, 3);
    scenes[name](app.solid);
    app.solid.rebuild();
    app.fluid.clear(); app.diffuse.clear();
    if (app.renderer.ok) app.renderer.uploadSdf(app.solid);
    if (withWater) {
      if (name === 'dam') app.fluid.fillRect(0.2, 1.35, 2.95, 4.4, 0.02);
      else if (name === 'siphon') fillSiphonScene();
      else app.fluid.fillRect(0.3, 3.3, WORLD_W - 0.3, 4.4, 0.02);
    }
    if (!app.pool || !app.pool.busy) snapshot();
  }

  /* ------------------------------------------------------------------ */
  /* Input                                                               */

  var mouse = { x: 0, y: 0, px: 0, py: 0, down: false, button: 0, inside: false, moved: false };

  function toWorld(ev) {
    var r = canvas.getBoundingClientRect();
    return {
      x: (ev.clientX - r.left) / r.width * WORLD_W,
      y: (ev.clientY - r.top) / r.height * WORLD_H
    };
  }

  canvas.addEventListener('contextmenu', function (e) { e.preventDefault(); });

  canvas.addEventListener('pointerdown', function (e) {
    canvas.setPointerCapture(e.pointerId);
    var w = toWorld(e);
    mouse.x = mouse.px = w.x; mouse.y = mouse.py = w.y;
    mouse.down = true; mouse.button = e.button; mouse.moved = true;
    if (app.tool === 'tap') { app.emitter.x = w.x; app.emitter.y = w.y; }
    else if (app.tool === 'prime' && e.button === 0) app.pendingPrime = { x: w.x, y: w.y };
    else if (app.tool === 'water' && e.button === 0)
      pendingPour = { x: w.x, y: w.y, r: app.brush / PX_PER_M, mat: app.material };
    e.preventDefault();
  });

  canvas.addEventListener('pointermove', function (e) {
    var w = toWorld(e);
    mouse.x = w.x; mouse.y = w.y; mouse.inside = true; mouse.moved = true;
    if (mouse.down && app.tool === 'tap') { app.emitter.x = w.x; app.emitter.y = w.y; }
    else if (mouse.down && mouse.button === 0 && app.tool === 'water')
      pendingPour = { x: w.x, y: w.y, r: app.brush / PX_PER_M, mat: app.material };
  });

  window.addEventListener('pointerup', function () { mouse.down = false; });
  canvas.addEventListener('pointerleave', function () { mouse.inside = false; });

  window.addEventListener('keydown', function (e) {
    if (e.target.tagName === 'INPUT' || e.target.tagName === 'SELECT') return;
    var k = e.key.toLowerCase();
    if (k === '1') setTool('wall');
    else if (k === '2') setTool('erase');
    else if (k === '3') setTool('water');
    else if (k === '4') setTool('tap');
    else if (k === '5') setTool('push');
    else if (k === '6') setTool('prime');
    else if (k === ' ') { app.paused = !app.paused; syncUI(); e.preventDefault(); }
    else if (k === 'c') { app.fluid.clear(); app.diffuse.clear(); }
    else if (k === 'x') { loadScene('empty', false); }
    else if (k === 'h') document.body.classList.toggle('hide-ui');
    else if (k === 'f') { app.emitter.on = !app.emitter.on; syncUI(); }
    else if (k === '[') { app.brush = Math.max(6, app.brush - 4); syncUI(); }
    else if (k === ']') { app.brush = Math.min(90, app.brush + 4); syncUI(); }
  });

  var wallDirty = false;
  var pendingPour = null;

  function applyTool(dt) {
    if (!mouse.down) return;
    var f = app.fluid, s = app.solid;
    var br = app.brush / PX_PER_M;
    var tool = app.tool;
    if (mouse.button === 2 && (tool === 'wall' || tool === 'water')) tool = 'erase';

    // Walls, the eraser and pouring have to respond at once even in slow motion.
    // A push sets a velocity in m/s, so it is applied only on a tick of model
    // time — otherwise we would have to divide the mouse movement by zero.
    if (!(dt > 0) && tool === 'push') {
      mouse.px = mouse.x; mouse.py = mouse.y;
      return;
    }

    if (tool === 'wall' || tool === 'erase') {
      var v = tool === 'wall' ? 1 : 0;
      if (s.paintSegment(mouse.px, mouse.py, mouse.x, mouse.y, br, v)) wallDirty = true;
    } else if (tool === 'water') {
      pourWater(mouse.x, mouse.y, br);
    } else if (tool === 'push') {
      // the cursor speed in m/s — this is what the water around it clings to
      var cvx = (mouse.x - mouse.px) / dt, cvy = (mouse.y - mouse.py) / dt;
      var sp = Math.sqrt(cvx * cvx + cvy * cvy);
      var lim = f.maxSpeed * 0.8;
      if (sp > lim) { cvx *= lim / sp; cvy *= lim / sp; }
      f.applyStir(mouse.x, mouse.y, br * 1.6, cvx, cvy, app.stirStrength);
    }
    mouse.px = mouse.x; mouse.py = mouse.y;
  }

  /*
   * We pour on ONE global hexagonal lattice. Previously every mouse position built
   * its own lattice from the centre of the brush. At 0.05x many such strokes managed
   * to pass between two physics steps, their nodes shifted relative to one another
   * and packed the blob denser than equilibrium. The next density projection pushed
   * it apart with an explosion. The global nodes coincide for all the strokes, so a
   * repeated frame can only add empty places.
   */
  function pourWater(cx, cy, r, mat) {
    var f = app.fluid, dp = f.dp, dy = dp * Math.sqrt(3) / 2;
    if (mat === undefined) mat = app.material;
    var row0 = Math.floor((cy - r) / dy) - 1;
    var row1 = Math.ceil((cy + r) / dy) + 1;
    for (var row = row0; row <= row1; row++) {
      var y = (row + 0.5) * dy;
      var yy = y - cy;
      if (Math.abs(yy) > r) continue;
      var half = Math.sqrt(Math.max(0, r * r - yy * yy));
      var off = (row & 1) ? dp * 0.5 : 0;
      var col0 = Math.ceil((cx - half - off) / dp - 0.5);
      var col1 = Math.floor((cx + half - off) / dp - 0.5);
      for (var col = col0; col <= col1; col++) {
        var x = (col + 0.5) * dp + off;
        if (f.n >= app.maxLive) return;
        if (f.solid.sample(x, y) < f.wallOffset) continue;
        if (f.hasParticleNear(x, y, dp * 0.95)) continue;
        f.add(x, y, 0, 0.3, mat);
      }
    }
  }

  /*
   * Priming the siphon. Along the hexagonal lattice we walk the connected part of the
   * narrow channel in which the point really lies between two walls, and fill it with
   * the selected liquid. The wide open tanks do not fall into the walk, so a single
   * click does not flood the whole scene.
   */
  function primeSiphon(cx, cy) {
    var f = app.fluid, s = app.solid, dp = f.dp;
    var dy = dp * Math.sqrt(3) / 2;
    var nx = Math.ceil(WORLD_W / dp) + 2, ny = Math.ceil(WORLD_H / dy) + 2;
    var total = nx * ny, seen = new Uint8Array(total), queue = new Int32Array(total);
    var probe = [0, 0], maxWidth = f.h * 4.0;

    function point(row, col) {
      return [(col + 0.5 + (row & 1) * 0.5) * dp, (row + 0.5) * dy];
    }
    function narrow(x, y) {
      if (x <= 0 || x >= WORLD_W || y <= 0 || y >= WORLD_H) return false;
      var d = s.sample(x, y);
      if (d < f.wallOffset || d >= maxWidth) return false;
      s.probe(x, y, probe);
      for (var reach = f.h * 0.5; d + reach <= maxWidth; reach += f.h * 0.5)
        if (s.sample(x + probe[0] * reach, y + probe[1] * reach) < f.wallOffset) return true;
      return false;
    }

    // The nearest narrow node, but only within a small radius of the click.
    var row0 = Math.round(cy / dy - 0.5), col0 = Math.round(cx / dp - 0.5 - (row0 & 1) * 0.5);
    var start = -1, best = f.h * f.h * 6.25;
    for (var rr = Math.max(0, row0 - 4); rr <= Math.min(ny - 1, row0 + 4); rr++) {
      for (var cc = Math.max(0, col0 - 4); cc <= Math.min(nx - 1, col0 + 4); cc++) {
        var pp = point(rr, cc), ddx = pp[0] - cx, ddy = pp[1] - cy;
        var d2 = ddx * ddx + ddy * ddy;
        if (d2 < best && narrow(pp[0], pp[1])) { best = d2; start = rr * nx + cc; }
      }
    }
    if (start < 0) {
      note('Click inside the narrow tube of the siphon');
      return;
    }

    var head = 0, tail = 1; queue[0] = start; seen[start] = 1;
    var dirs = [[-1, -1], [-1, 0], [-1, 1], [0, -1], [0, 1],
                [1, -1], [1, 0], [1, 1]];
    while (head < tail) {
      var id = queue[head++], row = Math.floor(id / nx), col = id - row * nx;
      var pa = point(row, col);
      for (var di = 0; di < dirs.length; di++) {
        var nr = row + dirs[di][0], nc = col + dirs[di][1];
        if (nr < 0 || nr >= ny || nc < 0 || nc >= nx) continue;
        var ni = nr * nx + nc;
        if (seen[ni]) continue;
        var pb = point(nr, nc);
        if (!narrow(pb[0], pb[1])) continue;
        if (s.sample((pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5) < f.wallOffset) continue;
        seen[ni] = 1; queue[tail++] = ni;
      }
    }

    var added = 0;
    for (var qi = 0; qi < tail && f.n < app.maxLive; qi++) {
      var qid = queue[qi], qr = Math.floor(qid / nx), qc = qid - qr * nx;
      var q = point(qr, qc);
      if (f.hasParticleNear(q[0], q[1], dp * 0.82)) continue;
      f.add(q[0], q[1], 0, 0, app.material); added++;
    }
    if (added) {
      app.diffuse.clear();
      note('The siphon is primed: ' + added + ' particles added');
    } else note('This tube is already full');
  }

  /* ------------------------------------------------------------------ */
  /* The loop                                                            */

  var DT = 1 / 60;              // the reference step: one per drawn frame at speed 1
  var MAX_STEPS = 4;            // the ceiling of physics steps per frame
  var stepDt = DT;              // the current physics step, in model seconds

  /*
   * The physics step for the current time speed.
   *
   * Slow motion is not a smaller helping of the same 1/60 step — it is the same event
   * filmed at a higher frame rate. The step shrinks with the slider, so at 0.25x the
   * solver runs on 1/240 of model time and still produces one freshly solved state per
   * drawn frame: 240 steps per second of model time instead of 60. Nothing has to be
   * guessed between frames, which is what used to make slow motion jump — three frames
   * out of four were ballistic extrapolation that ignored the walls and the density
   * constraint, and the fourth snapped the water back onto the real solution.
   *
   * The cost per second of WALL time does not change, and in fact drops: it is always
   * about 60 steps, each covering less model time and needing fewer substeps.
   *
   * Above 1x the step stays at 1/60 and several are taken per frame, as before — there
   * is nothing to gain from resolving fast-forward more finely than real time.
   *
   * The floor at 1/300 is measured, not decorative — see planPasses below for what
   * runs out. Under the floor the slider keeps the step and simply takes one every
   * second or third frame; the water is 10 or 20 times slower by then, so the motion
   * between solved states is far too small for the eye to break into steps.
   */
  function stepFor(speed) {
    return speed >= 1 ? DT : Math.max(DT / 5, DT * speed);
  }

  /*
   * How many substeps and solver iterations a step of this length should get.
   *
   * The thing that must stay constant is not the count per step but the number of
   * density projections per second of MODEL time. Each projection nudges positions and
   * bleeds a little energy, so running the tuned nine of them on a step that covers a
   * quarter of the model time means four times the dissipation per second of model
   * time — the water goes syrupy in slow motion while looking perfectly stable.
   *
   * Measured on a shear that starts at a contrast of 3 m/s, as a fraction of what
   * survives 0.4 s at the default 1/60 x 3 x 3 (540 projections per model second):
   *
   *     1/240, 1 sub, 2 iter    480/s     1.00    <- the budget honoured
   *     1/300, 1 sub, 2 iter    600/s     0.96
   *     1/240, 1 sub, 3 iter    720/s     0.97
   *     1/400, 1 sub, 2 iter    800/s     0.86
   *     1/600, 1 sub, 3 iter   1800/s     0.41    <- fixed counts, the old behaviour
   *
   * Substeps go first, since they exist only to keep the INNER step near 1/180 and a
   * short step has nothing left to split. Iterations take what budget is left but never
   * drop below two: at one the projection is under-converged and the water turns
   * springy instead of viscous — peak velocities rose by half and compression trebled,
   * which is the opposite failure and a worse-looking one.
   *
   * At 1/60 this returns 3 and 3, so ordinary playback is untouched.
   */
  var PROJ_PER_MODEL_SEC = 540;        // 60 steps x 3 substeps x 3 iterations
  function planPasses(h) {
    var sub = Math.round(h * 180);
    if (sub < 1) sub = 1; else if (sub > 3) sub = 3;
    var iter = Math.round(PROJ_PER_MODEL_SEC * h / sub);
    if (iter < 2) iter = 2; else if (iter > 3) iter = 3;
    passes.sub = sub; passes.iter = iter;
    return passes;
  }
  var passes = { sub: 3, iter: 3 };

  var acc = 0, last = performance.now();
  var inFlightDt = 0;
  var stepsThisFrame = 0;
  var physEma = 8, renderEma = 4, fpsEma = 60, overFrames = 0;

  /*
   * Everything that touches the solver arrays is done only while the physics is idle:
   * in multi-threaded mode the worker threads edit those very same arrays.
   */
  function idleWindow(dt) {
    if (wallDirty) {
      app.solid.rebuild();
      var killed = app.fluid.removeInside();
      if (killed) app.diffuse.clear();
      if (app.renderer.ok) app.renderer.uploadSdf(app.solid);
      wallDirty = false;
    }
    if (app.pendingPrime) {
      primeSiphon(app.pendingPrime.x, app.pendingPrime.y);
      app.pendingPrime = null;
    }
    if (pendingPour) {
      pourWater(pendingPour.x, pendingPour.y, pendingPour.r, pendingPour.mat);
      pendingPour = null;
    }
    applyTool(dt);
    if (!app.paused && dt > 0) {
      if (!app.throttled && app.fluid.n < app.maxLive) app.emitter.step(dt);
      app.diffuse.step(dt);
    }
  }

  /* A snapshot for drawing: while a frame is drawn, the physics already computes the next. */
  function snapshot() {
    var f = app.fluid, s = app.snap, n = f.n;
    s.px.set(f.px.subarray(0, n)); s.py.set(f.py.subarray(0, n));
    s.vx.set(f.vx.subarray(0, n)); s.vy.set(f.vy.subarray(0, n));
    s.foam.set(f.foam.subarray(0, n));
    s.mat.set(f.mat.subarray(0, n));
    s.n = n;
    s.dp = f.dp;
  }

  /*
   * In slow motion the physics is still solved in stable steps of 1/60, but the image
   * must not freeze between them. We extrapolate only the representation for the render
   * onto the not yet lived remainder of the step. The solver itself and its arrays are
   * left alone: the next exact step picks the frame up smoothly.
   */
  function timeView(base, lead) {
    var v = app.timeView, n = base.n, half = 0.5 * lead * lead;
    var gx = app.fluid.gravityX, gy = app.fluid.gravityY;
    for (var i = 0; i < n; i++) {
      v.px[i] = base.px[i] + base.vx[i] * lead + gx * half;
      v.py[i] = base.py[i] + base.vy[i] * lead + gy * half;
    }
    v.vx = base.vx; v.vy = base.vy;
    v.foam = base.foam; v.mat = base.mat;
    v.n = n; v.dp = base.dp;
    return v;
  }

  function timeDiffuse(base, lead) {
    if (!(lead > 0)) return base;
    var v = app.diffuseView, n = base.n, halfG = 0.5 * app.fluid.gravityY * lead * lead;
    for (var i = 0; i < n; i++) {
      v.px[i] = base.px[i] + base.vx[i] * lead;
      v.py[i] = base.py[i] + base.vy[i] * lead + (base.type[i] === 0 ? halfG : 0);
    }
    v.vx = base.vx; v.vy = base.vy;
    v.life = base.life; v.life0 = base.life0;
    v.type = base.type; v.size = base.size; v.mat = base.mat;
    v.n = n;
    return v;
  }

  /*
   * The duration of a step is taken from the measurement inside the worker thread, and
   * not from the time until the "done" message: the message waits until the main thread
   * is free of drawing, and would credit the physics with somebody else time.
   *
   * Here too, without waiting for the next frame, we launch the next step if the
   * accumulated time is enough. Without this, speeding up past 1x would not work at all
   * in multi-threaded mode: the main thread hands out a command once per frame, that is
   * no faster than 60 steps per second.
   */
  function onPhysicsDone() {
    app.time += inFlightDt;
    inFlightDt = 0;
    var real = app.pool ? app.pool.times[2] : 0;
    if (!(real > 0)) real = performance.now() - app.physT0;
    physEma += (real - physEma) * 0.1;
    if (!app.paused && acc >= stepDt && stepsThisFrame < MAX_STEPS) {
      idleWindow(stepDt);
      startStep();
    } else snapshot();
  }

  /* Start one physics step in the pool. The caller invokes the idle window. */
  function startStep() {
    var pool = app.pool;
    if (!pool || !pool.ready || pool.busy) return false;
    if (app.paused || acc < stepDt) return false;
    snapshot();
    acc -= stepDt;
    stepsThisFrame++;
    app.steps = stepsThisFrame;
    app.physT0 = performance.now();
    inFlightDt = stepDt;
    pool.step(stepDt);
    return true;
  }

  function frame(now) {
    requestAnimationFrame(frame);
    var real = Math.min(0.25, (now - last) / 1000);
    last = now;
    fpsEma += (1 / Math.max(real, 1e-4) - fpsEma) * 0.06;

    // The slider scales the flow of model time, and the step scales with it: below 1x
    // the solver resolves model time more finely instead of standing still between
    // frames, so every drawn frame is a state it actually solved.
    var simDt = app.paused ? 0 : real * app.speed;
    stepDt = stepFor(app.speed);
    var plan = planPasses(stepDt);
    app.fluid.substeps = plan.sub;
    app.fluid.iterations = plan.iter;
    stepsThisFrame = 0;
    app.steps = 0;

    var pool = app.pool;
    if (pool && pool.ready) {
      // --- multi-threaded: the main thread only hands out work and draws ---
      acc += simDt;
      if (acc > stepDt * MAX_STEPS) acc = stepDt * MAX_STEPS;   // we do not pile up debt
      if (!pool.busy) {
        if (acc >= stepDt) { idleWindow(stepDt); startStep(); }
        else { idleWindow(0); snapshot(); }
      }
      app.view = app.snap;
    } else {
      // --- single thread: we compute right here ---
      var t0 = performance.now();
      if (!app.paused) {
        acc += simDt;
        // the ceiling on steps: otherwise after switching tabs one long frame
        // causes an avalanche of steps, which makes the next frame longer still
        while (acc >= stepDt && stepsThisFrame < MAX_STEPS) {
          idleWindow(stepDt);
          app.fluid.step(stepDt);
          app.time += stepDt;
          acc -= stepDt; stepsThisFrame++;
        }
        if (acc > stepDt * MAX_STEPS) acc = 0;
        app.steps = Math.max(1, stepsThisFrame);
      }
      if (stepsThisFrame === 0) idleWindow(0);
      /*
       * We divide by the number of steps: physEma everywhere means the time of ONE
       * step. Without this, in a sped-up simulation the governor would see a number
       * three times larger, consider the physics overloaded and shut the tap — even
       * though the load per step has not changed.
       */
      if (stepsThisFrame > 0)
        physEma += ((performance.now() - t0) / stepsThisFrame - physEma) * 0.1;
      app.view = app.fluid;
    }

    // The load governor: it only shuts off the tap and the brush, but it NEVER
    // removes water that has already been poured. It used to cut particles from the
    // start of the array — and after the sort by cells the top left corner lies there,
    // so cavities were gnawed out of the pool. Water that a person poured must not
    // disappear on its own: there is a drain button for that.
    // An accumulator with hysteresis: about 20 overloaded frames in a row to shut
    // the tap, and as many calm ones to open it back.
    // The rise and the fall are symmetric — otherwise the tap stays shut for a long
    // while after the load has long since dropped.
    if (physEma > 13) overFrames = Math.min(80, overFrames + 2);
    else if (physEma < 9.5) overFrames = Math.max(0, overFrames - 2);
    app.throttled = overFrames > 40;

    var t1 = performance.now();
    var view = app.view || app.fluid;
    /*
     * What is left to bridge. With a step per frame the accumulator is empty by now, so
     * this is only the multi-threaded case of drawing a snapshot taken before the step
     * currently in flight — and it is bounded by the step, which slow motion has already
     * made small. The long ballistic guesses that used to break slow motion are gone.
     */
    var renderLead = app.speed < 1
      ? Math.min(stepDt, acc + ((pool && pool.ready && pool.busy) ? inFlightDt : 0))
      : 0;
    var diffuse = app.diffuse;
    if (renderLead > 0) {
      view = timeView(view, renderLead);
      // In a multi-threaded step diffuse has already been advanced by inFlightDt before
      // the workers were launched. We predict only the remaining tail of time.
      var diffuseLead = (pool && pool.ready && pool.busy)
        ? Math.max(0, renderLead - inFlightDt) : renderLead;
      diffuse = timeDiffuse(diffuse, diffuseLead);
    }
    app.render.time = app.time + renderLead;
    if (app.renderer.ok) {
      if (app.graphics === 'simple') app.renderer.drawSimple(view);
      else app.renderer.draw(view, diffuse, app.render);
    }
    else app.fallback(view, diffuse);
    drawCursor();
    renderEma += (performance.now() - t1 - renderEma) * 0.1;

    app.physMs = physEma; app.renderMs = renderEma; app.fps = fpsEma;
    updateStats();
  }

  /* ------------------------------------------------------------------ */
  /* The tool cursor over the canvas (a separate layer, does not touch WebGL) */

  var cur = document.getElementById('cursor');
  var curCtx = cur.getContext('2d');
  cur.width = CW; cur.height = CH;

  function drawCursor() {
    curCtx.clearRect(0, 0, CW, CH);
    if (!mouse.inside) return;
    var x = mouse.x * PX_PER_M, y = mouse.y * PX_PER_M;
    curCtx.save();
    if (app.tool === 'tap') {
      curCtx.strokeStyle = 'rgba(120,200,255,0.9)';
      curCtx.lineWidth = 2;
      curCtx.beginPath(); curCtx.arc(x, y, 12, 0, 6.284); curCtx.stroke();
      curCtx.beginPath(); curCtx.moveTo(x, y + 12); curCtx.lineTo(x, y + 34); curCtx.stroke();
    } else if (app.tool === 'prime') {
      curCtx.strokeStyle = 'rgba(110,225,255,0.95)';
      curCtx.lineWidth = 2;
      curCtx.beginPath(); curCtx.arc(x, y, 10, 0, 6.284); curCtx.stroke();
      curCtx.beginPath(); curCtx.moveTo(x - 14, y); curCtx.lineTo(x + 14, y);
      curCtx.moveTo(x, y - 14); curCtx.lineTo(x, y + 14); curCtx.stroke();
    } else {
      var r = app.brush * (app.tool === 'push' ? 1.6 : 1);
      curCtx.strokeStyle = app.tool === 'wall' ? 'rgba(255,190,120,0.85)'
        : app.tool === 'erase' ? 'rgba(255,120,120,0.85)'
        : app.tool === 'water' ? 'rgba(120,200,255,0.85)' : 'rgba(200,255,180,0.8)';
      curCtx.lineWidth = 1.5;
      curCtx.setLineDash([5, 4]);
      curCtx.beginPath(); curCtx.arc(x, y, r, 0, 6.284); curCtx.stroke();
    }
    // the position of the tap is always visible
    var e = app.emitter;
    if (e.on) {
      curCtx.setLineDash([]);
      curCtx.strokeStyle = 'rgba(140,210,255,0.35)';
      curCtx.lineWidth = 1;
      curCtx.beginPath();
      curCtx.arc(e.x * PX_PER_M, e.y * PX_PER_M, 9, 0, 6.284);
      curCtx.stroke();
    }
    curCtx.restore();
  }

  /* ------------------------------------------------------------------ */
  /* The fallback render, if there is no WebGL2                          */

  function makeFallback() {
    // If the canvas is already taken by a gl context (the render came up but fell
    // later), there will be no 2D context. We silently draw nothing instead of erroring.
    var ctx = canvas.getContext('2d');
    if (!ctx) return function () {};
    return function (f, d) {
      ctx.fillStyle = '#0a0e14';
      ctx.fillRect(0, 0, CW, CH);
      var s = app.solid, cell = CELL_PX;
      ctx.fillStyle = '#2b2e35';
      for (var y = 0; y < s.ny; y++)
        for (var x = 0; x < s.nx; x++)
          if (s.mask[y * s.nx + x]) ctx.fillRect(x * cell, y * cell, cell, cell);
      ctx.globalCompositeOperation = 'lighter';
      ctx.fillStyle = 'rgba(60,150,220,0.75)';
      var r = (f.dp || app.fluid.dp) * PX_PER_M * 1.5;
      for (var i = 0; i < f.n; i++) {
        ctx.beginPath();
        ctx.arc(f.px[i] * PX_PER_M, f.py[i] * PX_PER_M, r, 0, 6.284);
        ctx.fill();
      }
      ctx.fillStyle = 'rgba(230,245,255,0.5)';
      for (i = 0; i < d.n; i++) {
        ctx.beginPath();
        ctx.arc(d.px[i] * PX_PER_M, d.py[i] * PX_PER_M, 2, 0, 6.284);
        ctx.fill();
      }
      ctx.globalCompositeOperation = 'source-over';
    };
  }

  /* ------------------------------------------------------------------ */
  /* UI                                                                  */

  function $(id) { return document.getElementById(id); }

  var MAT_DESC = [
    'Transparent, red dies out 20 times faster than blue — hence the turquoise.',
    'Lighter than water and 80 times thicker: it floats up, flows lazily, hardly splashes. ' +
    'Yellow-green, because it kills the blue outright.',
    'Almost water in density, so it mixes with it. The foam holds for ' +
    'seconds: protein stabilises it.',
    '13.6 times heavier than water — it drops straight through it. The tension is ' +
    '6.7 times higher, it does not wet the walls: it gathers into beads. Not transparent ' +
    'at all — it is a mirror.'
  ];

  function setTool(t) {
    app.tool = t;
    var b = document.querySelectorAll('[data-tool]');
    for (var i = 0; i < b.length; i++)
      b[i].classList.toggle('on', b[i].dataset.tool === t);
  }

  /* Choosing the liquid — shared by the tap and the Pour brush. */
  function setMaterial(m) {
    app.material = m;
    app.emitter.mat = m;
    var b = document.querySelectorAll('[data-mat]');
    for (var i = 0; i < b.length; i++)
      b[i].classList.toggle('on', +b[i].dataset.mat === m);
    syncUI();
  }

  var noteTimer = null;
  function note(msg) {
    var el = $('note');
    el.textContent = msg;
    el.classList.add('show');
    clearTimeout(noteTimer);
    noteTimer = setTimeout(function () { el.classList.remove('show'); }, 4000);
  }

  var sliders = [
    ['sGrav', 'gravityY', 'fluid', 1],
    // 'mat' — a property of the selected liquid, not of the whole simulation
    ['sVisc', 'visc', 'mat', 1],
    ['sTens', 'coh', 'mat', 1],
    ['sVort', 'vorticity', 'fluid', 1],
    ['sAdh', 'adh', 'mat', 1],
    ['sBuoy', 'buoyancy', 'fluid', 1],
    ['sFlow', 'speed', 'emitter', 1],
    ['sWide', 'width', 'emitter', 1],
    ['sDepth', 'tankDepth', 'render', 1],
    ['sAbs', 'absorb', 'render', 1],
    ['sScat', 'scatter', 'render', 1],
    ['sRefr', 'refract', 'render', 1],
    ['sHeight', 'height', 'render', 1],
    ['sFoam', 'foam', 'render', 1],
    ['sStretch', 'stretch', 'render', 1],
    ['sBlur', 'blur', 'render', 1],
    ['sStir', 'stirStrength', 'app', 1],
    ['sSpeed', 'speed', 'app', 1],
    ['sAir', 'airDrag', 'diffuse', 1],
    ['sFoamGen', 'foam', 'mat', 1],
    ['sSpray', 'rate', 'diffuse', 1],
    ['sSpec', 'specular', 'render', 1],
    ['sSmooth', 'smooth', 'render', 1],
    ['sRipple', 'ripple', 'render', 1],
    ['sExp', 'exposure', 'render', 1],
    ['sBack', 'backLight', 'render', 1],
    ['sFill', 'fill', 'render', 1],
    ['sBloom', 'bloom', 'render', 1],
    ['sVign', 'vignette', 'render', 1]
  ];

  function bindSliders() {
    sliders.forEach(function (sp) {
      var el = $(sp[0]);
      if (!el) return;
      el.addEventListener('input', function () {
        var v = parseFloat(el.value);
        if (sp[2] === 'fluid') app.fluid[sp[1]] = v;
        else if (sp[2] === 'emitter') app.emitter[sp[1]] = v;
        else if (sp[2] === 'diffuse') app.diffuse[sp[1]] = v;
        else if (sp[2] === 'app') app[sp[1]] = v;
        else if (sp[2] === 'mat') {
          WaterSolver.MATERIALS[app.material][sp[1]] = v;
          app.fluid.setMaterials(WaterSolver.MATERIALS);
        }
        else app.render[sp[1]] = v;
        var out = $(sp[0] + 'v');
        if (out) out.textContent = v.toFixed(2);
      });
    });
    $('sBrush').addEventListener('input', function () {
      app.brush = parseFloat(this.value); $('sBrushv').textContent = app.brush | 0;
    });
  }

  function syncUI() {
    sliders.forEach(function (sp) {
      var el = $(sp[0]);
      if (!el) return;
      var v = sp[2] === 'fluid' ? app.fluid[sp[1]]
            : sp[2] === 'emitter' ? app.emitter[sp[1]]
            : sp[2] === 'diffuse' ? app.diffuse[sp[1]]
            : sp[2] === 'app' ? app[sp[1]]
            : sp[2] === 'mat' ? WaterSolver.MATERIALS[app.material][sp[1]]
            : app.render[sp[1]];
      el.value = v;
      var out = $(sp[0] + 'v');
      if (out) out.textContent = (+v).toFixed(2);
    });
    $('sBrush').value = app.brush;
    $('sBrushv').textContent = app.brush | 0;
    var M = WaterSolver.MATERIALS[app.material];
    $('matNote').textContent = M.density + ' kg/m³';
    $('matDesc').textContent = MAT_DESC[app.material];
    $('btnPause').textContent = app.paused ? '► Play' : '❚❚ Pause';
    $('btnTap').classList.toggle('on', app.emitter.on);
    $('quality').value = app.quality;
    $('graphics').value = app.graphics;
    document.body.classList.toggle('simple-render', app.graphics === 'simple');
    var th = $('threads');
    th.value = String(app.threadsWanted || 3);
    th.disabled = !!app.parReason;
    $('threadsNote').textContent = app.parReason
      ? 'one thread: ' + app.parReason
      : app.threads + ' active';
  }

  function updateStats() {
    // physMs is the price of ONE step in both modes; how many there were per
    // frame is shown separately as a multiplier.
    var s = app.fluid.n + ' particles · ' + app.diffuse.n + ' spray · ' +
      app.fps.toFixed(0) + ' fps · step ' + app.physMs.toFixed(1) + ' ms' +
      (app.steps > 1 ? ' ×' + app.steps : '') +
      ' · render ' + app.renderMs.toFixed(1) + ' ms' +
      ' · ' + (app.threads > 1 ? app.threads + ' threads' : '1 thread') +
      (app.graphics === 'simple' ? ' · simple' : ' · pretty');
    if (app.speed !== 1) s += ' · speed ×' + app.speed.toFixed(2);
    if (app.throttled) s += ' · the tap is paused (load)';
    else if (app.fluid.n >= app.maxLive) s += ' · limit ' + app.maxLive;
    $('stats').textContent = s;
  }

  function bindUI() {
    var tb = document.querySelectorAll('[data-tool]');
    for (var i = 0; i < tb.length; i++)
      tb[i].addEventListener('click', function () { setTool(this.dataset.tool); });

    var mb = document.querySelectorAll('[data-mat]');
    for (i = 0; i < mb.length; i++)
      mb[i].addEventListener('click', function () { setMaterial(+this.dataset.mat); });

    var sb = document.querySelectorAll('[data-scene]');
    for (i = 0; i < sb.length; i++)
      sb[i].addEventListener('click', function () {
        loadScene(this.dataset.scene, this.dataset.water === '1');
      });

    $('btnPause').addEventListener('click', function () { app.paused = !app.paused; syncUI(); });
    $('btnClear').addEventListener('click', function () { app.fluid.clear(); app.diffuse.clear(); });
    $('btnTap').addEventListener('click', function () { app.emitter.on = !app.emitter.on; syncUI(); });
    $('btnDrain').addEventListener('click', function () {
      var f = app.fluid, keep = Math.floor(f.n * 0.5);
      // we drain from below: we remove the deepest ones
      var idx = [];
      for (var i = 0; i < f.n; i++) idx.push(i);
      idx.sort(function (a, b) { return f.py[b] - f.py[a]; });
      idx.slice(0, f.n - keep).sort(function (a, b) { return b - a; })
         .forEach(function (i) { f.remove(i); });
    });
    $('quality').addEventListener('change', function () {
      app.quality = this.value;
      build(true);
    });
    $('graphics').addEventListener('change', function () {
      app.graphics = this.value;
      syncUI();
    });
    $('threads').addEventListener('change', function () {
      app.threadsWanted = +this.value;
      if (app.pool) { app.pool.dispose(); app.pool = null; app.threads = 1; }
      startPool(app.fluid, app.solid);
    });
    $('btnHelp').addEventListener('click', function () {
      $('help').classList.toggle('show');
    });
    bindSliders();
  }

  /* ------------------------------------------------------------------ */

  build(false);
  bindUI();
  setTool('wall');
  loadScene('bowl', false);
  syncUI();
  requestAnimationFrame(frame);

  window.app = app;   // for debugging from the console
})();
