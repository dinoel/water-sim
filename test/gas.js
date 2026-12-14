// Open gas.html in WebGL2. These checks read GPU state synchronously, unlike
// the application. Add ?calibrate for the longer fixed-flow line fire.
(function () {
  'use strict';
  var result = document.getElementById('result');
  var r = new WaterRender.Renderer(document.querySelector('canvas'), {
    pxPerM: 160, maxParticles: 16, maxDiffuse: 16
  });
  var gl = r.gl, dx = 0.025, area = dx * dx, dt = 1 / 180;

  function check(name, pass, detail) {
    var msg = (pass ? 'ok  ' : 'FAIL  ') + name + (detail ? '  ' + detail : '');
    result.textContent += '\n' + msg;
    if (!pass) throw new Error(msg);
  }

  function read(target, attachment) {
    var a = new Float32Array(target.w * target.h * 4);
    gl.bindFramebuffer(gl.FRAMEBUFFER, target.fbo);
    gl.readBuffer(gl.COLOR_ATTACHMENT0 + (attachment || 0));
    gl.readPixels(0, 0, target.w, target.h, gl.RGBA, gl.FLOAT, a);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    return a;
  }

  function chamber(nx, ny, closed) {
    var wall = new SDF.Solid(nx, ny, dx);
    wall.addBorder(3);
    if (closed) wall.paintRect(0, 0, nx * dx, 3 * dx, 1);
    wall.rebuild();
    r.uploadSdf(wall);
    var g = new WaterGas.Gas(r, { width: nx * dx, height: ny * dx, cell: dx });
    g.obstacles(null);
    return g;
  }

  function inventory(g) {
    var a = read(g.S[g.curS]), b = read(g.S[g.curS], 1);
    var m = { total: 0, fuel: 0, steam: 0, oxygen: 0 };
    for (var i = 0; i < a.length; i += 4) {
      var mass = b[i+3] * area;
      m.total += mass; m.fuel += mass * a[i+1];
      m.steam += mass * b[i]; m.oxygen += mass * a[i+2];
      if (!(mass >= 0 && a[i+1] >= 0 && a[i+2] >= 0 && b[i] >= 0))
        throw new Error('Invalid density or species at ' + i/4);
    }
    return m;
  }

  function transport() {
    var g = chamber(40, 48, true);
    g.substep(dt, 0, 16);
    var m = inventory(g);
    // Exact binary multiples of a cell volume. Exercise both heavy vapour
    // and a hot rising plume. A moving disc covers the injection site.
    g.sources({ n: 1, data: new Float32Array([0.51, 0.96, area/2, area/4, area, area*630]) });
    g.substep(dt, 1, 16);
    m.total += 0.75 * area; m.fuel += area/2; m.steam += area/4;
    for (var n = 0; n < 360; n++) {
      if (n === 5) g.obstacles({ n: 1, px: [0.51], py: [0.96], vx: [2], vy: [-4], dp: 0.1 });
      if (n === 12) g.obstacles(null);
      g.substep(dt, 0, 16);
    }
    var end = inventory(g);
    Object.keys(m).forEach(function (name) {
      var error = Math.abs(end[name]/m[name] - 1);
      check('closed chamber conserves ' + name, error < 0.0001, error.toExponential(2));
    });

    // A horizontally uniform heavy layer must settle without alternating
    // sinks. Check the actual vertical faces just above and at the floor.
    g = chamber(40, 48, false);
    var src = new Float32Array(34 * 6);
    for (var x = 0; x < 34; x++)
      src.set([(x+3.5)*dx, 44.5*dx, area/8, 0, 0, 0], x*6);
    g.sources({ n: 34, data: src });
    for (n = 0; n < 360; n++) g.substep(dt, n === 0 ? 1 : 0, 16);
    var u = read(g.U[g.cur]), peak = 0;
    for (var y = 41; y <= 45; y++) for (x = 3; x < 37; x++)
      peak = Math.max(peak, Math.abs(u[(y*40+x)*4+1]));
    check('no floor sink', peak < 0.01, peak.toFixed(5) + ' m/s');
    check('heavy vapour stays in the tank', Math.abs(inventory(g).fuel / (34*area/8) - 1) < 0.0001);
  }

  async function renderAndFeedback() {
    var g = chamber(96, 112, false);
    r.calibrate(7.5, 26.4);
    // Uniform luminous soot with a known reaction rate. Sampling the
    // centre at every pixel catches grid-locked dots and dark interiors.
    gl.bindFramebuffer(gl.FRAMEBUFFER, g.S[g.curS].fbo);
    gl.clearBufferfv(gl.COLOR, 0, [1100-293.15, 0, 0.05, 0.006]);
    gl.clearBufferfv(gl.COLOR, 1, [0.0073, 100000, 0, 0.32]);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.clearColor(0,0,0,1); gl.clear(gl.COLOR_BUFFER_BIT);
    g.overlay({});
    var pixels = new Uint8Array(64*64*4), min = 255, max = 0;
    gl.readPixels(160, 192, 64, 64, gl.RGBA, gl.UNSIGNED_BYTE, pixels);
    for (var i = 0; i < pixels.length; i += 4) {
      min = Math.min(min, pixels[i+1]); max = Math.max(max, pixels[i+1]);
    }
    check('Simple has a luminous orange body without grid dots',
          pixels[0] > 220 && min > 100 && pixels[2] < min && max-min < 3);

    gl.bindFramebuffer(gl.FRAMEBUFFER, r.hdr.fbo);
    gl.clearBufferfv(gl.COLOR, 0, [0,0,0,0]);
    gl.bindFramebuffer(gl.FRAMEBUFFER, r.fieldA.fbo);
    gl.clearBufferfv(gl.COLOR, 0, [0,0,0,0]);
    var dst = WaterRender.util.makeTarget(gl, r.W, r.H, gl.RGBA16F, gl.RGBA, gl.HALF_FLOAT, gl.LINEAR);
    g.composite(r.hdr.tex, dst, {});
    var center = 4*(224*384+192);
    check('Pretty shows luminous soot', read(dst)[center] > 1);
    gl.bindFramebuffer(gl.FRAMEBUFFER, r.fieldA.fbo);
    gl.clearBufferfv(gl.COLOR, 0, [r.fullField,0,0,0]);
    g.composite(r.hdr.tex, dst, {});
    check('the liquid field clips the flame', read(dst)[center] === 0);

    g.feedback();
    gl.flush();
    for (var n = 0; !g.fb && n < 120; n++) {
      await new Promise(requestAnimationFrame);
      g.poll();
    }
    check('feedback reports chemical heat release', Math.abs(g.power - 672) < 0.01);
    g.feedback();
    check('alternate frames skip CPU readback', !g.ring[0].sync);
  }

  async function calibrate() {
    var g = chamber(96, 112, false);
    var rate = 0.008, surface = (g.ny-3)*dx;
    var src = new Float32Array(60);
    for (var j = 0; j < 10; j++) {
      var m = rate/600;
      src.set([1.2+(j-4.5)*dx, surface-0.013, m, 0, 1.3*m, 1.3*m*673], j*6);
    }
    g.sources({ n: 10, data: src });
    g.torch.x = 1.2; g.torch.y = surface-0.1;
    var heat = 0, radiation = 0, soot = 0, height = 0, steps = 0;
    var previous, startSoot = 0, endSoot = 0, startFuel = 0, endFuel = 0, vented = 0;
    for (var frame = 0; frame < 480; frame++) {
      g.torch.on = frame < 20;
      if (frame === 120) {
        previous = read(g.S[g.curS]);
        var initial = read(g.S[g.curS], 1);
        for (var k = 0; k < previous.length; k += 4) {
          startSoot += previous[k+3]*initial[k+3]*area;
          startFuel += previous[k+1]*initial[k+3]*area;
        }
      }
      for (var sub = 0; sub < 3; sub++) {
        g.substep(dt, 1/3, 16);
        if (frame < 120) continue;
        var a = read(g.S[g.curS]), b = read(g.S[g.curS], 1), flux = read(g.FLUX);
        var tip = 0;
        endSoot = endFuel = 0;
        for (var i = 0; i < a.length; i += 4) {
          heat += b[i+1]*area*dt;
          radiation += b[i+2]*area*dt;
          endSoot += a[i+3]*b[i+3]*area;
          endFuel += a[i+1]*b[i+3]*area;
          if (i < g.nx*4) {
            soot += flux[i+3]*previous[i+3]*area;
            vented += flux[i+3]*previous[i+1]*area;
          }
          if (a[i]+293.15 > 800 && a[i+3] > 0.0001)
            tip = Math.max(tip, surface-(Math.floor(i/4/g.nx)+0.5)*dx);
        }
        previous = a;
        height += tip;
        steps++;
      }
      g.feedback();
      if (frame % 30 === 0) await new Promise(requestAnimationFrame);
    }
    var Q = heat / (steps*dt) / 1000, ref = 0.035 * Math.pow(Q, 2/3);
    var efficiency = Q*1000/(rate*g.C.HC);
    var smoke = (soot + endSoot - startSoot)/(rate*steps*dt);
    // Include both the change of inventory and the fuel crossing the open top.
    // The surrogate cracking reaction leaves 32.8 of 37 MJ/kg in the carbon.
    var unburnt = (vented + endFuel - startFuel)/(rate*steps*dt);
    var budget = efficiency + unburnt + smoke*32.8e6/g.C.HC;
    check('chemical energy budget including exhaust and storage',
          Math.abs(1-budget) < 0.02, (100*budget).toFixed(2) + '%');
    // Allow for changes of the turbulent trajectory across GPU drivers.
    check('heat release', efficiency > 0.75 && efficiency < 1.1, Q.toFixed(1) + ' kW/m');
    check('radiative fraction', radiation/heat > 0.27 && radiation/heat < 0.43,
          (100*radiation/heat).toFixed(1) + '% (target 30–40%)');
    check('net soot yield', smoke > 0.045 && smoke < 0.10, smoke.toFixed(3) + ' kg/kg');
    check('mean luminous height', Math.abs(height/steps/ref - 1) < 0.4,
          (height/steps).toFixed(2) + ' m vs ' + ref.toFixed(2) + ' m');
  }

  async function run() {
    check('WebGL renderer', r.ok, r.reason);
    transport();
    await renderAndFeedback();
    if (location.search.includes('calibrate')) await calibrate();
    check('no GL errors', gl.getError() === gl.NO_ERROR);
    result.textContent += '\nPassed';
  }
  run().catch(function (e) { result.textContent += '\nFailed: ' + e.message; throw e; });
}());
