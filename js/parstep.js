/*
 * parstep.js — the parallel step of the solver.
 *
 * No DOM and no Worker API: the file loads the same way into a browser worker,
 * into worker_threads under node and into the main thread. That is why the very
 * same logic is covered by tests without a browser.
 *
 * The model is simple: all threads are equal and run the same code, having split
 * the particles into contiguous ranges of indices. Between the phases stands a
 * barrier. This works because every phase writes ONLY into the cells of its own
 * particles, and of the others it reads only what nobody changes in that phase:
 *
 *   prediction, collision with a body -> writes q of its own
 *   sorting                           -> one for all (thread 0), cheap
 *   neighbour search                  -> a full sweep of the neighbourhood, not a
 *                                        symmetric one: that would write into the
 *                                        lists of other threads particles
 *   density and lambda                -> writes rho/lam/cache of its own
 *   position correction               -> reads lam of others (already computed)
 *   applying the correction           -> moves q of its own
 *
 * The main thread does not touch the barriers at all: Atomics.wait is forbidden in it.
 * It only raises the "take a step" flag and receives the ready message.
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else root.ParStep = factory();
}(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  /* --- layout of the control block (Int32Array) --- */
  var C_GEN = 0;      // barrier generation
  var C_COUNT = 1;    // how many threads have reached the barrier
  var C_CMD = 2;      // generation of the command from the main thread
  var C_QUIT = 3;     // 1 — terminate
  var C_N = 4;        // how many particles in this step
  var C_SIZE = 8;

  /* --- the parameters the main thread passes to the workers every step --- */
  var PARAMS = [
    'gravityX', 'gravityY', 'iterations', 'substeps', 'relax', 'sor',
    'maxCorrection', 'tensionLimit', 'pipeTension', 'pipeFlow', 'pipeDrive', 'pipeDamping', 'sCorrK',
    'viscosity', 'vorticity',
    'cohesion', 'curvature', 'adhesion', 'friction', 'foamRate',
    'maxSpeed', 'drag', 'buoyancy', 'ambientG', 'wetClimb'
  ];
  var P_DT = PARAMS.length;          // the time step goes right after
  var P_SIZE = PARAMS.length + 4;

  function writeParams(arr, fluid, dt) {
    for (var i = 0; i < PARAMS.length; i++) arr[i] = fluid[PARAMS[i]];
    arr[P_DT] = dt;
  }
  function readParams(arr, fluid) {
    for (var i = 0; i < PARAMS.length; i++) fluid[PARAMS[i]] = arr[i];
    return arr[P_DT];
  }

  /*
   * The barrier. First we spin idle: putting a thread to sleep and waking it costs
   * several microseconds, while the phases here are short, and most often the others
   * come up to the barrier almost simultaneously. If we did not get there — we sleep.
   */
  /*
   * Idle accounting. Switched on from the outside (PS.probe = {t:Float64Array, id, now})
   * and needed for exactly one question: do the threads stand at the barriers because
   * a barrier is expensive in itself, or because one of them is slower?
   */
  /*
   * How many times to peek into the shared cell before falling asleep. What matters is
   * not the number itself but that between the peeks there is a GROWING local pause:
   * there are few accesses to shared memory (so its line is not driven between the
   * cores), while the total wait is long — enough to wait for a lagging thread and not
   * pay for a wake-up through the OS kernel.
   */
  var SPIN = 400;
  var SPIN_CAP = 4096;
  var sink = 0;                         // so that the pause is not thrown out by the optimiser
  var waitAcc = new Float64Array(64);   // accumulated waiting per thread
  var curId = 0, measuring = false;

  function barrier(ctrl, nT) {
    if (nT < 2) return;
    if (measuring) {
      var t0 = now();
      barrierRaw(ctrl, nT);
      waitAcc[curId] += now() - t0;
      return;
    }
    barrierRaw(ctrl, nT);
  }

  function barrierRaw(ctrl, nT) {
    var gen = Atomics.load(ctrl, C_GEN);
    if (Atomics.add(ctrl, C_COUNT, 1) === nT - 1) {
      Atomics.store(ctrl, C_COUNT, 0);
      Atomics.store(ctrl, C_GEN, gen + 1);
      Atomics.notify(ctrl, C_GEN);
      return;
    }
    /*
     * Waiting with an expanding pause.
     *
     * There are two troubles here, and they pull in opposite directions. If we spin
     * reading the shared cell back to back, its cache line is driven between the cores
     * without pause — and the very threads that are still computing slow down (the total
     * work grew threefold with the number of threads). If, on the other hand, we fall
     * asleep at once, we pay with a wake-up through the OS kernel, and there are several
     * dozen barriers per frame — so the median step time becomes twice as bad as the minimum.
     *
     * So we check often at the beginning (the usual spread of arrival at the barrier is
     * small) and ever more rarely afterwards, separating the checks with a local pause
     * that does not touch shared memory. Only if that failed do we sleep.
     */
    var delay = 1;
    for (var spin = 0; spin < SPIN; spin++) {
      if (Atomics.load(ctrl, C_GEN) !== gen) return;
      for (var d = 0; d < delay; d++) sink += d;
      if (delay < SPIN_CAP) delay <<= 1;
    }
    while (Atomics.load(ctrl, C_GEN) === gen) Atomics.wait(ctrl, C_GEN, gen);
  }

  /* The particle range of a thread: a contiguous piece, the remainder spread over the first ones. */
  function lo(n, id, nT) { var q = (n / nT) | 0, r = n % nT; return id * q + (id < r ? id : r); }

  var now = (typeof performance !== 'undefined' && performance.now)
    ? function () { return performance.now(); }
    : function () { return Date.now(); };

  /*
   * Recomputing the range boundaries from the actual speed of the threads.
   *
   * On modern mobile processors the cores differ: some threads land on the "efficiency"
   * cores and compute twice as slowly. With an equal split of the particles all the
   * others idle at every barrier waiting for the slowest thread — and there are several
   * dozen barriers per frame.
   *
   * So every thread reports how much pure time (without waiting) it spent on its own
   * particles, and the share is recomputed proportionally to the speed. The smoothing is
   * needed so that the boundaries do not jump from a random outlier. The split does not
   * affect the result of the simulation: the computation of each particle does not depend
   * on it, so the numbers stay bit-for-bit the same.
   */
  function rebalance(bounds, times, n, nT, share) {
    var i, sum = 0, ok = true;
    for (i = 0; i < nT; i++) {
      var cnt = bounds[i + 1] - bounds[i], t = times[i * 8];
      if (cnt < 8 || !(t > 0.02)) { ok = false; break; }
      times[i * 8 + 1] = cnt / t;                 // particles per millisecond
    }
    if (!ok) {                                     // too little data — split evenly
      for (i = 0; i <= nT; i++) bounds[i] = lo(n, i, nT);
      return;
    }
    for (i = 0; i < nT; i++) sum += times[i * 8 + 1];
    var acc = 0;
    for (i = 0; i < nT; i++) {
      var want = times[i * 8 + 1] / sum;
      share[i] += (want - share[i]) * 0.35;        // smoothing
      acc += share[i];
    }
    var pos = 0;
    bounds[0] = 0;
    for (i = 0; i < nT - 1; i++) {
      pos += n * share[i] / acc;
      var b = Math.round(pos);
      if (b < bounds[i] + 4) b = bounds[i] + 4;    // we leave nobody without work
      if (b > n) b = n;
      bounds[i + 1] = b;
    }
    bounds[nT] = n;
    for (i = nT; i > 0; i--) if (bounds[i - 1] > bounds[i]) bounds[i - 1] = bounds[i];
  }

  /*
   * One full physics step by nT threads. Called in EVERY thread with the same
   * arguments, except for id.
   */
  function step(f, ctrl, id, nT, dt, bounds, times) {
    var n = f.n;
    if (n === 0) {
      /*
       * The measurement has to be zeroed, not simply skipped. Otherwise on an empty
       * scene the last large value stays, the governor decides the physics is
       * overloaded and keeps the tap shut — forever: there is no water, so the step
       * time will never be recomputed either. Drain the water — and the tap never
       * switches on again.
       */
      if (times) { times[id * 8] = 0; times[id * 8 + 2] = 0; }
      return;
    }
    var i0, i1;
    if (bounds && bounds[nT] === n) { i0 = bounds[id]; i1 = bounds[id + 1]; }
    else { i0 = lo(n, id, nT); i1 = lo(n, id + 1, nT); }
    var tStart = 0;
    if (times) { tStart = now(); waitAcc[id] = 0; curId = id; measuring = true; }
    var sub = Math.max(1, f.substeps | 0), h = dt / sub;
    var iters = f.iterations, foamDone = false;

    for (var s = 0; s < sub; s++) {
      f.phasePredict(i0, i1, h);
      if (f.solid) f.phaseCCD(i0, i1);
      barrier(ctrl, nT);

      // sorting rearranges ALL the particles — one thread does it
      if (id === 0) f.sortParticles();
      barrier(ctrl, nT);

      f.findNeighborsRange(i0, i1);
      f.phaseBoundaryFull(i0, i1, id);
      // foaming is computed before the projection: it damps the impact velocities
      if (!foamDone) f.computeFoam(i0, i1, dt);
      barrier(ctrl, nT);

      /*
       * A barrier is needed between any two phases where the first one READS data of
       * others and the second one WRITES it. Here these are:
       *   density -> correction   (the correction reads lam of others)
       *   correction -> applying  (the correction reads q of others, applying writes it)
       *   applying -> density     (the density reads q of others)
       * The last barrier after the final iteration is not needed: computing the velocities
       * touches only the thread own particles.
       */
      for (var iter = 0; iter < iters; iter++) {
        f.phaseDensity(i0, i1, iter, id);
        barrier(ctrl, nT);
        f.phaseDeltaP(i0, i1);
        barrier(ctrl, nT);
        f.phaseApply(i0, i1, id);
        if (iter < iters - 1) {
          f.phaseBoundaryFast(i0, id);
          barrier(ctrl, nT);
        }
      }

      f.phaseVelocity(i0, i1, h);
      foamDone = true;
    }

    // a barrier is needed here: the forces read positions and velocities of other particles
    barrier(ctrl, nT);
    f.phaseForces1(i0, i1);
    barrier(ctrl, nT);
    f.phaseForces2(i0, i1, dt);
    barrier(ctrl, nT);            // the forces read v of others, and applying writes it
    f.phaseForcesApply(i0, i1, dt);
    barrier(ctrl, nT);
    if (id === 0) f.projectPipeFlow(dt);
    barrier(ctrl, nT);

    if (times) {
      measuring = false;
      var total = now() - tStart;
      times[id * 8] = total - waitAcc[id];   // pure work, without the waiting
      times[id * 8 + 2] = total;             // the full duration of the step
      /*
       * This right here is the honest duration of a physics step. It cannot be measured
       * by the time from the command to the "done" message: the message waits until the
       * main thread is free of drawing, and adds somebody else time to the measurement.
       */
    }

    if (id === 0) {
      var tot = 0;
      for (var w = 0; w < nT; w++) tot += f.compAcc[w * 16];   // stride = SLOT_STRIDE
      f.stats.compression = tot / n;
    }
  }

  /* The worker thread loop: wait for a command, take a step, report readiness. */
  function workerLoop(f, ctrl, params, id, nT, onDone, bounds, times) {
    var seen = 0;
    for (;;) {
      while (Atomics.load(ctrl, C_CMD) === seen) {
        if (Atomics.load(ctrl, C_QUIT)) return;
        Atomics.wait(ctrl, C_CMD, seen, 100);
      }
      seen = Atomics.load(ctrl, C_CMD);
      if (Atomics.load(ctrl, C_QUIT)) return;
      f.n = Atomics.load(ctrl, C_N);
      var dt = readParams(params, f);
      step(f, ctrl, id, nT, dt, bounds, times);
      barrier(ctrl, nT);
      if (id === 0 && onDone) onDone();
    }
  }

  return {
    C_GEN: C_GEN, C_COUNT: C_COUNT, C_CMD: C_CMD, C_QUIT: C_QUIT, C_N: C_N,
    C_SIZE: C_SIZE, P_SIZE: P_SIZE, P_DT: P_DT, PARAMS: PARAMS,
    writeParams: writeParams, readParams: readParams,
    barrier: barrier, step: step, workerLoop: workerLoop, lo: lo,
    rebalance: rebalance, waitOf: function (id) { return waitAcc[id]; },
    setSpin: function (v) { SPIN = v; }
  };
}));
