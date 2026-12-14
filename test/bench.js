/*
 * Benchmark. We take the MINIMUM over the rounds, not the mean: the minimum is an
 * estimate of the time without interference from the system, and it repeats from run
 * to run, whereas the mean wanders by a factor of one and a half to two.
 *
 *   node test/bench.js
 */
var SDF = require('../js/sdf.js');
var WS = require('../js/solver.js');

function scene(dp, nSteps) {
  var W = 8, H = 4.5, cell = 0.025;
  var s = new SDF.Solid(Math.ceil(W / cell), Math.ceil(H / cell), cell);
  s.addBorder(3);
  s.paintRect(4.6, 2.6, 8.0, 2.75, 1);     // a ledge, to make the flow non-uniform
  s.rebuild();
  var f = new WS.Fluid({ width: W, height: H, spacing: dp, maxParticles: 30000, solid: s });
  var d = new WS.Diffuse(f, 14000);
  f.fillRect(0.2, 1.1, 3.2, 4.3, 0.02);
  for (var t = 0; t < nSteps; t++) { f.step(1 / 60); d.step(1 / 60); }
  return { f: f, d: d };
}

function bench(label, fn, rounds, iters) {
  var best = Infinity, all = [];
  for (var r = 0; r < rounds; r++) {
    var t0 = process.hrtime.bigint();
    for (var i = 0; i < iters; i++) fn();
    var ms = Number(process.hrtime.bigint() - t0) / 1e6 / iters;
    all.push(ms);
    if (ms < best) best = ms;
  }
  all.sort(function (a, b) { return a - b; });
  var med = all[all.length >> 1];
  console.log('  ' + label.padEnd(26) + best.toFixed(3) + ' ms  (median ' +
              med.toFixed(3) + ', spread ' + ((med / best - 1) * 100).toFixed(0) + '%)');
  return best;
}

console.log('\nbreakdown of the step by parts');
var sc = scene(0.045, 150);
var f = sc.f, d = sc.d;
var N = f.n;
f.findNeighborsRange(0, N);           // full lists, for an honest neighbour count
console.log('  particles: ' + f.n + ', neighbours on average ' +
  (function () { var a = 0; for (var i = 0; i < f.n; i++) a += f.ncount[i]; return (a / f.n).toFixed(1); })());

/*
 * The single-threaded step runs over half lists (every pair once, applied to both ends);
 * the multi-threaded one runs every thread over full lists of its own particles. The
 * per-thread figures are printed alongside, to show what the half lists buy.
 */
console.log('  multi-threaded passes, full lists (the cost one thread would pay alone):');
bench('  findNeighborsRange', function () { f.findNeighborsRange(0, N); }, 8, 200);
bench('  density+correction', function () {
  f.phaseDensity(0, N, 1, 0); f.phaseDeltaP(0, N); f.phaseApply(0, N, 0);
}, 8, 200);
bench('  2nd order forces', function () {
  f.phaseForces1(0, N); f.phaseForces2(0, N, 1 / 60); f.phaseForcesApply(0, N, 1 / 60);
}, 8, 200);
bench('  computeFoam', function () { f.computeFoam(0, N, 1 / 60); }, 8, 200);

console.log('  single-threaded passes, half lists:');
var sort = bench('sortParticles', function () { f.sortParticles(); }, 8, 200);
var nbr = bench('findNeighbors (half)', function () { f.findNeighbors(); }, 8, 200);
var bnd = bench('boundary', function () { f.phaseBoundaryFull(0, N, 0); }, 8, 200);
var so = bench('2nd order forces', function () {
  f.phaseForces1Half(N); f.phaseForces2Half(N, 1 / 60); f.phaseForcesApply(0, N, 1 / 60);
}, 8, 200);
var fo = bench('computeFoam', function () { f.computeFoamHalf(N, 1 / 60); }, 8, 200);
var proj = bench('density+correction', function () {
  f.phaseDensityHalf(N, 1); f.phaseDeltaPHalf(N); f.phaseApply(0, N, 0);
}, 8, 200);
var full = bench('FULL step', function () { f.step(1 / 60); }, 8, 120);
var dif = bench('spray (' + d.n + ' pcs)', function () { d.step(1 / 60); }, 8, 120);

var perSub = sort + nbr + bnd;
var iterMs = (full - f.substeps * perSub - so - fo) / (f.substeps * f.iterations);
console.log('');
console.log('  substeps (sort+neighbours+boundary) x' + f.substeps + ' = ' + (f.substeps * perSub).toFixed(2) + ' ms');
console.log('  ' + (f.substeps * f.iterations) + ' solver iterations = ' +
            (full - f.substeps * perSub - so - fo).toFixed(2) + ' ms (' + iterMs.toFixed(3) + ' per iteration)');
console.log('  2nd order forces + foam = ' + (so + fo).toFixed(2) + ' ms');
console.log('');
console.log('  TOTAL ' + (full / f.n * 1000).toFixed(2) + ' us per particle');
console.log('  ' + Math.round(12 / full * f.n) + ' particles fit into 12 ms of physics');

// Only numbers FROM THE SAME run may be compared: between runs the load on the
// machine changes the absolute values by a factor of one and a half to two.
console.log('\nscaling with the number of particles');
sc = f = d = null;                       // release the breakdown so it does not disturb the cache
[0.060, 0.045, 0.036].forEach(function (dp) {
  var s2 = scene(dp, 120);
  var ff = s2.f, n = ff.n;
  var ms = bench('dp=' + (dp * 160).toFixed(1) + 'px, n=' + n,
                 function () { ff.step(1 / 60); }, 6, 100);
  console.log('       -> ' + (ms / n * 1000).toFixed(2) + ' us/particle, ' +
              Math.round(12 / ms * n) + ' particles in 12 ms');
  s2 = ff = null;
});
