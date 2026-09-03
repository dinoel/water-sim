/*
 * Checking the multi-threaded solver without a browser: node test/parallel.js
 *
 * What matters here is not the speed but that the result matches. The threads split
 * the particles by ranges of indices, and if even one phase writes outside its own
 * range or reads something a neighbour has not finished computing, the result will
 * diverge from the single-threaded one. So we compare bit for bit: the same order of
 * walking the neighbours, the same arithmetic — there must be no divergence at all.
 */
var os = require('os');
var path = require('path');
var { Worker } = require('worker_threads');
var SDF = require('../js/sdf.js');
var WS = require('../js/solver.js');
var PS = require('../js/parstep.js');

var fails = 0, checks = 0;
function ok(name, cond, info) {
  checks++;
  if (!cond) { fails++; console.log('  FAIL  ' + name + (info ? '   ' + info : '')); }
  else console.log('  ok    ' + name + (info ? '   ' + info : ''));
}

var W = 8, H = 4.5, CELL = 0.025, MAXP = 60000;
var DP = +(process.env.DP || 0.045);       // DP=0.026 node test/parallel.js — denser
var STEPS = +(process.env.STEPS || 120);
var JS = path.join(__dirname, '..', 'js').replace(/\\/g, '/');

function makeSolid(distBuf) {
  var s = new SDF.Solid(Math.ceil(W / CELL), Math.ceil(H / CELL), CELL, distBuf);
  s.addBorder(3);
  s.paintRect(4.6, 2.6, 8.0, 2.75, 1);
  s.rebuild();
  return s;
}

function fill(f) { f.fillRect(0.2, 1.1, 3.2, 4.3, 0); }

/* ---------- the reference: a single thread ---------------------------- */
function serial(steps) {
  var solid = makeSolid(null);
  var f = new WS.Fluid({ width: W, height: H, spacing: DP, maxParticles: MAXP, solid: solid });
  fill(f);
  for (var t = 0; t < steps; t++) f.step(1 / 60);
  return f;
}

/*
 * The same computation, but in phases and with a full neighbour search — as in the
 * multi-threaded mode, only in one thread. It separates a "multi-threading bug" from
 * "a different neighbour search algorithm".
 */
function phased(steps, nT) {
  var solid = makeSolid(null);
  var f = new WS.Fluid({ width: W, height: H, spacing: DP, maxParticles: MAXP, solid: solid });
  fill(f);
  var ctrl = new Int32Array(PS.C_SIZE);
  for (var t = 0; t < steps; t++) {
    for (var id = 0; id < nT; id++) PS.step(f, ctrl, id, 1, 1 / 60);   // nT=1: no barriers
  }
  return f;
}
function phasedOne(steps) {
  var solid = makeSolid(null);
  var f = new WS.Fluid({ width: W, height: H, spacing: DP, maxParticles: MAXP, solid: solid });
  fill(f);
  var ctrl = new Int32Array(PS.C_SIZE);
  for (var t = 0; t < steps; t++) PS.step(f, ctrl, 0, 1, 1 / 60);
  return f;
}

/* ---------- the multi-threaded run ------------------------------------ */
/*
 * warmSerial — how many steps the main thread computes ON ITS OWN before the workers
 * join it. This is not made up: the worker pool takes several frames to come up, and
 * all that time the application computes the physics alone. It was exactly on this
 * transition that a bug was caught — sorting swapped the references to the buffers,
 * for the main thread they moved while for the workers they stayed the original ones,
 * and the result broke depending on the PARITY of the number of swaps.
 */
function parallel(steps, nT, cb, warmSerial) {
  var cells = Math.ceil(W / CELL) * Math.ceil(H / CELL);
  var distBuf = new SharedArrayBuffer(cells * 4);
  var solid = makeSolid(distBuf);

  var gnxCells = 0;
  var probe = new WS.Fluid({ width: W, height: H, spacing: DP, maxParticles: MAXP });
  gnxCells = probe.gnx * probe.gny + 1;

  var arenaBuf = new SharedArrayBuffer(WS.Fluid.arenaBytes(MAXP, gnxCells));
  var ctrlBuf = new SharedArrayBuffer(PS.C_SIZE * 4);
  var parBuf = new SharedArrayBuffer(PS.P_SIZE * 8);
  var boundsBuf = new SharedArrayBuffer(64 * 4);
  var timesBuf = new SharedArrayBuffer(64 * 8);
  var ctrl = new Int32Array(ctrlBuf), params = new Float64Array(parBuf);
  var bounds = new Int32Array(boundsBuf), ptimes = new Float64Array(timesBuf);
  var share = new Float64Array(nT);
  for (var q0 = 0; q0 < nT; q0++) share[q0] = 1 / nT;

  var arena = { buf: arenaBuf, off: 0,
    f32: function (n) { var a = new Float32Array(this.buf, this.off, n); this.off += n * 4; return a; },
    i32: function (n) { var a = new Int32Array(this.buf, this.off, n); this.off += n * 4; return a; } };

  var f = new WS.Fluid({ width: W, height: H, spacing: DP, maxParticles: MAXP,
                         solid: solid, arena: arena });
  fill(f);

  var src = `
    const { parentPort, workerData } = require('worker_threads');
    const SDF = require('${JS}/sdf.js');
    const WS  = require('${JS}/solver.js');
    const PS  = require('${JS}/parstep.js');
    const d = workerData;
    let off = 0;
    const arena = { buf: d.arena,
      f32: function(n){ const a=new Float32Array(this.buf,off,n); off+=n*4; return a; },
      i32: function(n){ const a=new Int32Array(this.buf,off,n); off+=n*4; return a; } };
    const solid = new SDF.SolidView(d.snx, d.sny, d.scell, d.dist);
    const f = new WS.Fluid({ width:d.W, height:d.H, spacing:d.dp,
                             maxParticles:d.max, solid: solid, arena: arena });
    const ctrl = new Int32Array(d.ctrl), params = new Float64Array(d.params);
    const bounds = new Int32Array(d.bounds), times = new Float64Array(d.times);
    parentPort.postMessage('ready');
    PS.workerLoop(f, ctrl, params, d.id, d.nT, null, bounds, times);
  `;

  var warm = warmSerial || 0;
  for (var ws = 0; ws < warm; ws++) f.step(1 / 60);

  var workers = [], ready = 0, done = 0, t = warm, t0;
  for (var id = 1; id < nT; id++) {
    var w = new Worker(src, { eval: true, workerData: {
      arena: arenaBuf, ctrl: ctrlBuf, params: parBuf, dist: distBuf,
      snx: solid.nx, sny: solid.ny, scell: solid.cell,
      bounds: boundsBuf, times: timesBuf,
      W: W, H: H, dp: DP, max: MAXP, id: id, nT: nT } });
    w.on('message', function (m) { if (m === 'ready' && ++ready === nT - 1) begin(); });
    w.on('error', function (e) { console.log('  ERROR IN A WORKER: ' + e.message); process.exit(1); });
    workers.push(w);
  }
  if (nT === 1) setImmediate(begin);

  function begin() { t0 = process.hrtime.bigint(); stepsDone = 0; runStep(); }
  var stepsDone = 0;

  /* The main thread does not touch the barriers: it does its share of the work as
     thread 0 and at the shared barrier simply waits for the rest without Atomics.wait. */
  function runStep() {
    if (t >= steps) {
      var ms = Number(process.hrtime.bigint() - t0) / 1e6 / Math.max(1, stepsDone);
      Atomics.store(ctrl, PS.C_QUIT, 1);
      Atomics.store(ctrl, PS.C_CMD, Atomics.load(ctrl, PS.C_CMD) + 1);
      Atomics.notify(ctrl, PS.C_CMD);
      var prof = [];
      for (var q = 0; q < nT; q++)
        prof.push({ id: q, work: ptimes[q * 8], cnt: bounds[q + 1] - bounds[q] });
      Promise.all(workers.map(function (w) { return w.terminate(); })).then(function () {
        cb(f, ms, prof);
      });
      return;
    }
    t++; stepsDone++;
    PS.rebalance(bounds, ptimes, f.n, nT, share);
    PS.writeParams(params, f, 1 / 60);
    Atomics.store(ctrl, PS.C_N, f.n);
    Atomics.store(ctrl, PS.C_CMD, Atomics.load(ctrl, PS.C_CMD) + 1);
    Atomics.notify(ctrl, PS.C_CMD);
    // thread 0 is us
    PS.step(f, ctrl, 0, nT, 1 / 60, bounds, ptimes);
    PS.barrier(ctrl, nT);
    setImmediate(runStep);
  }
}

/* ---------- comparison ------------------------------------------------- */
function diff(a, b) {
  if (a.n !== b.n) return { n: true };
  var maxP = 0, maxV = 0;
  for (var i = 0; i < a.n; i++) {
    maxP = Math.max(maxP, Math.abs(a.px[i] - b.px[i]), Math.abs(a.py[i] - b.py[i]));
    maxV = Math.max(maxV, Math.abs(a.vx[i] - b.vx[i]), Math.abs(a.vy[i] - b.vy[i]));
  }
  return { p: maxP, v: maxV };
}

console.log('\n[multi-threaded solver]');
console.log('  cores in the system: ' + os.cpus().length);

var ref = phasedOne(STEPS);
console.log('  reference (phases, one thread): ' + ref.n + ' particles');

var serialRef = serial(STEPS);
var d0 = diff(serialRef, ref);
ok('the phased path matches the ordinary one in particle count', serialRef.n === ref.n,
   serialRef.n + ' against ' + ref.n);
console.log('  (the symmetric and the full neighbour search sum in a different order,' +
            ' divergence ' + d0.p.toExponential(1) + ' m — this is expected)');

var threads = [2, 4, 6, 8].filter(function (k) { return k <= os.cpus().length; });
var results = [];
(function next(k) {
  if (k >= threads.length) return finish();
  var nT = threads[k];
  parallel(STEPS, nT, function (f, ms, prof) {
    var d = diff(ref, f);
    results.push({ nT: nT, ms: ms, d: d, n: f.n, prof: prof });
    ok(nT + ' thread(s): the result matches the single-threaded one bit for bit',
       d.p === 0 && d.v === 0 && f.n === ref.n,
       'particles ' + f.n + '/' + ref.n + ', position divergence ' +
       (d.p === 0 ? '0' : d.p.toExponential(2)) + ' m');
    next(k + 1);
  });
})(0);

var _origFinish = finish;
finish = function () { handoffChecks(_origFinish); };

/*
 * Separately we check the transition "computed alone -> the workers joined": that is
 * exactly where it used to break. An odd number of warm-up steps is the worst case for
 * the bug with the swapped references.
 */
function handoffChecks(done) {
  var cases = [1, 3, 7];
  (function next(k) {
    if (k >= cases.length) return done();
    var warm = cases[k];
    parallel(STEPS, 4, function (f) {
      var d = diff(ref, f);
      ok('handover to the workers after ' + warm + ' steps alone',
         d.p === 0 && d.v === 0 && f.n === ref.n,
         'divergence ' + (d.p === 0 ? '0' : d.p.toExponential(2)) + ' m');
      next(k + 1);
    }, warm);
  })(0);
}

function finish() {
  // the speed is measured separately, on already warmed-up code
  parallel(STEPS, 1, function (f1, ms1) {
    console.log('\n  speed-up (' + STEPS + ' steps, ' + ref.n + ' particles):');
    console.log('    1 thread : ' + ms1.toFixed(2) + ' ms/step');
    var best = 1;
    results.forEach(function (r) {
      var sp = ms1 / r.ms;
      if (sp > best) best = sp;
      console.log('    ' + r.nT + ' threads: ' + r.ms.toFixed(2) + ' ms/step  ->  speed-up ' +
                  sp.toFixed(2) + 'x');
      if (r.prof && r.prof.length) {
        // After the balancing the working time of the threads should converge, while the
        // number of particles should diverge: the slow cores get less.
        var w = r.prof.map(function (p) { return p.work; });
        var mn = Math.min.apply(null, w), mx = Math.max.apply(null, w);
        console.log('        work ' + mn.toFixed(1) + '..' + mx.toFixed(1) + ' ms' +
                    ' (spread ' + ((mx / Math.max(mn, 1e-6) - 1) * 100).toFixed(0) + '%)' +
                    ', particles per thread: ' + r.prof.map(function (p) { return p.cnt; }).join('/'));
      }
    });
    /*
     * The threshold is deliberately low. The business of the test is correctness; the
     * absolute speed on this machine wanders by a factor of one and a half to two with
     * the background load, and a strict threshold would fail from noise rather than from
     * a regression. We only guard that the parallelism works at all and has not become
     * slower than a single thread.
     */
    ok('multi-threading is not slower than single-threaded', best > 1.15,
       'best ' + best.toFixed(2) + 'x (the threshold is low: the measurement is noisy)');
    console.log('\n' + (fails ? fails + ' of ' + checks + ' FAILED'
                              : 'all ' + checks + ' checks passed'));
    process.exit(fails ? 1 : 0);
  });
}
