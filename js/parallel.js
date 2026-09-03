/*
 * parallel.js — driving the worker threads from the main one.
 *
 * The main thread does NOT compute physics. The reason is simple: while it
 * computes it neither draws nor answers the mouse. It only hands out the "step"
 * command and receives the ready message, and it draws from a snapshot of the
 * previous state — so the solve and the drawing run at once, not in turn.
 *
 * This works only with origin isolation enabled (COOP/COEP), otherwise a
 * SharedArrayBuffer is unavailable and there is no memory to share. Hence serve.py.
 */
(function (root) {
  'use strict';

  function available() {
    return typeof SharedArrayBuffer !== 'undefined' &&
           typeof Worker !== 'undefined' &&
           (typeof crossOriginIsolated === 'undefined' || crossOriginIsolated);
  }

  function reason() {
    if (typeof Worker === 'undefined') return 'no Worker';
    if (typeof SharedArrayBuffer === 'undefined')
      return 'no SharedArrayBuffer — the COOP/COEP headers are required (serve.py)';
    if (typeof crossOriginIsolated !== 'undefined' && !crossOriginIsolated)
      return 'the page is not isolated (COOP/COEP) — start it through serve.py';
    return null;
  }

  /*
   * cfg: { fluid, solid, threads, version, onReady }
   * fluid is already built over the shared arena, solid over the shared field buffer.
   */
  function Pool(cfg) {
    this.f = cfg.fluid;
    this.nT = cfg.threads;
    this.ready = false;
    this.busy = false;
    this.onStepDone = null;

    var PS = root.ParStep;
    this.ctrlBuf = new SharedArrayBuffer(PS.C_SIZE * 4);
    this.parBuf = new SharedArrayBuffer(PS.P_SIZE * 8);
    this.boundsBuf = new SharedArrayBuffer(64 * 4);
    this.timesBuf = new SharedArrayBuffer(64 * 8);
    this.ctrl = new Int32Array(this.ctrlBuf);
    this.params = new Float64Array(this.parBuf);
    this.bounds = new Int32Array(this.boundsBuf);
    this.times = new Float64Array(this.timesBuf);
    this.share = new Float64Array(this.nT);
    for (var i = 0; i < this.nT; i++) this.share[i] = 1 / this.nT;

    var self = this, got = 0;
    this.workers = [];
    for (var id = 0; id < this.nT; id++) {
      var w = new Worker('js/worker.js?v=' + cfg.version);
      w.onmessage = function (e) {
        if (e.data.msg === 'ready') { if (++got === self.nT) { self.ready = true; cfg.onReady(); } }
        else if (e.data.msg === 'done') { self.busy = false; if (self.onStepDone) self.onStepDone(); }
      };
      w.onerror = function (e) { cfg.onError && cfg.onError(e.message || 'worker error'); };
      w.postMessage({
        cmd: 'init', v: cfg.version, id: id, nT: this.nT,
        arena: this.f.arena.buf, ctrl: this.ctrlBuf, params: this.parBuf,
        bounds: this.boundsBuf, times: this.timesBuf,
        dist: cfg.solid.dist.buffer, snx: cfg.solid.nx, sny: cfg.solid.ny,
        scell: cfg.solid.cell,
        width: this.f.width, height: this.f.height, spacing: this.f.dp,
        h: this.f.h, max: this.f.max
      });
      this.workers.push(w);
    }
  }

  /* Start a step. Returns false if the previous one has not finished yet. */
  Pool.prototype.step = function (dt) {
    if (!this.ready || this.busy) return false;
    var PS = root.ParStep;
    PS.rebalance(this.bounds, this.times, this.f.n, this.nT, this.share);
    // the mean weight of what has been poured is computed by the main thread: one
    // reduction over the particles, and the workers get it with the rest of the params
    this.f.updateAmbient();
    PS.writeParams(this.params, this.f, dt);
    Atomics.store(this.ctrl, PS.C_N, this.f.n);
    this.busy = true;
    Atomics.store(this.ctrl, PS.C_CMD, Atomics.load(this.ctrl, PS.C_CMD) + 1);
    Atomics.notify(this.ctrl, PS.C_CMD);
    return true;
  };

  Pool.prototype.dispose = function () {
    var PS = root.ParStep;
    Atomics.store(this.ctrl, PS.C_QUIT, 1);
    Atomics.store(this.ctrl, PS.C_CMD, Atomics.load(this.ctrl, PS.C_CMD) + 1);
    Atomics.notify(this.ctrl, PS.C_CMD);
    for (var i = 0; i < this.workers.length; i++) this.workers[i].terminate();
    this.workers.length = 0;
    this.ready = false;
  };

  /* How much real work each thread got — for the statistics. */
  Pool.prototype.load = function () {
    var out = [];
    for (var i = 0; i < this.nT; i++)
      out.push({ ms: this.times[i * 8], n: this.bounds[i + 1] - this.bounds[i] });
    return out;
  };

  root.Parallel = { available: available, reason: reason, Pool: Pool };
}(typeof self !== 'undefined' ? self : this));
