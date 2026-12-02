// Run with: node --test tests/
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { geometry: G, lattice: L, solver: S, analysis: A } = require("../core");

const DEG = Math.PI / 180;
const build = (o = {}) => L.buildLattice({ q0: 45 * DEG, ...o });
const qDeg = (s, i) => s.cellQ(i) / DEG;

test("assembled sheets close every pin loop exactly", () => {
  for (const q of [30, 45, 60]) {
    const s = S.createSolver(build({ rows: 3, cols: 4, q0: q * DEG }));
    assert.ok(A.pinReport(s).maxViolation < 1e-9, `pin residual at ${q} deg`);
    assert.ok(A.contactReport(s).maxPenetration < 1e-9, `penetration at ${q} deg`);
    s.lattice.cells.forEach((_, i) => assert.ok(Math.abs(qDeg(s, i) - q) < 1e-9));
  }
});

test("uniform drive contracts every edge equally and matches the pair closure", () => {
  const s = S.createSolver(build({ rows: 3, cols: 3, geometry: { pinDiameter: 3.4 } }));
  s.setAllModes("driven");
  for (const q of [32, 58]) {
    s.setAllTargets(q * DEG);
    s.settle();
    const pitches = A.edgeReport(s).map((e) => e.pitch);
    const expected = Math.hypot(...L.pairClosure(q * DEG, s.geom).center);
    pitches.forEach((p) => assert.ok(Math.abs(p - expected) < 1e-4, `pitch ${p} vs ${expected}`));
    assert.ok(A.pinReport(s).maxViolation < 1e-4);
  }
});

test("body contact limits the uniform drive to about 25.6..64.4 deg", () => {
  const s = S.createSolver(build({ rows: 1, cols: 3, geometry: { pinDiameter: 3.4 } }));
  s.setAllModes("driven");
  s.setAllTargets(15 * DEG);
  s.settle();
  assert.ok(Math.abs(qDeg(s, 0) - 25.62) < 0.1, `low stop ${qDeg(s, 0)}`);
  assert.equal(s.stallKind, "contact");
  s.setAllTargets(75 * DEG);
  s.settle();
  assert.ok(Math.abs(qDeg(s, 0) - 64.38) < 0.1, `high stop ${qDeg(s, 0)}`);
  const c = A.contactReport(s);
  assert.ok(c.maxPenetration < 1e-3 && c.touching > 0);
});

test("without clearance one actuator moves the whole free row", () => {
  const s = S.createSolver(build({ rows: 1, cols: 6, geometry: { pinDiameter: 3.4 } }));
  s.setAllModes("free");
  s.setMode(0, "driven");
  s.setTarget(0, 55 * DEG);
  s.settle();
  s.lattice.cells.forEach((_, i) => assert.ok(Math.abs(qDeg(s, i) - 55) < 1e-3, `cell ${i}: ${qDeg(s, i)}`));
});

test("pin clearance gives finite die-off that shrinks with more play", () => {
  const reach = (pin) => {
    const s = S.createSolver(build({ rows: 1, cols: 10, geometry: { pinDiameter: pin } }));
    s.setAllModes("free");
    s.setMode(0, "driven");
    const ref = s.snapshot();
    s.setTarget(0, 55 * DEG);
    s.settle();
    assert.ok(A.pinReport(s).maxViolation < 1e-4);
    return { d: A.dieOff(s, ref, 0, 0.01 * DEG), s };
  };
  const tight = reach(3.2), loose = reach(2.8);
  assert.ok(loose.d.radius < tight.d.radius, `${loose.d.radius} < ${tight.d.radius}`);
  assert.ok(Math.abs(qDeg(loose.s, 9) - 45) < 1e-6, "far end untouched");
  // Each link lags the previous one (and stops past the reach).
  assert.ok(qDeg(loose.s, 1) < qDeg(loose.s, 0));
  for (let i = 2; i < 4; i += 1) assert.ok(qDeg(loose.s, i) <= qDeg(loose.s, i - 1) + 1e-4);
});

test("reversing the drive leaves a backlash residual (hysteresis)", () => {
  const s = S.createSolver(build({ rows: 1, cols: 6, geometry: { pinDiameter: 3.0 } }));
  s.setAllModes("free");
  s.setMode(0, "driven");
  s.setTarget(0, 55 * DEG); s.settle();
  s.setTarget(0, 45 * DEG); s.settle();
  assert.ok(qDeg(s, 1) - 45 > 0.5, `neighbour keeps ${qDeg(s, 1)}`);
});

test("dilation-locked neighbours hold their angle and anchors hold position", () => {
  const s = S.createSolver(build({ rows: 1, cols: 5, geometry: { pinDiameter: 3.0 } }));
  s.setAllModes("locked");
  s.setMode(2, "driven");
  s.anchor(0);
  const x0 = s.state.bx[0], y0 = s.state.by[0]; // anchors hold the bottom cross
  s.setTarget(2, 50 * DEG);
  s.settle();
  [0, 1, 3, 4].forEach((i) => assert.ok(Math.abs(qDeg(s, i) - 45) < 1e-3));
  assert.equal(s.state.bx[0], x0);
  assert.equal(s.state.by[0], y0);
  assert.ok(A.pinReport(s).maxViolation < 2e-3);
  assert.ok(s.cellQ(2) / DEG > 45.5, "source moves within the play");
});

test("gravity: a row hung between two XYZ anchors sags and the anchors carry its weight", () => {
  const s = S.createSolver(build({ rows: 1, cols: 9, geometry: { pinDiameter: 3.0 } }), { gravity: 9810 });
  s.setAllModes("locked");
  s.anchor(0, true);
  s.anchor(8, true);
  s.settle(6000);
  s.staticForces(2000);
  const f = A.forceReport(s);
  assert.ok(s.state.z[4] < -5, `mid-span sag ${s.state.z[4]}`);
  assert.ok(Math.abs(f.reactionZ - f.weight) < 0.03 * f.weight, `reactions ${f.reactionZ} N vs weight ${f.weight} N`);
  A.edgeReport(s).forEach((e) => assert.ok(e.relativeTilt <= s.tiltLimit() + 1e-3));
  assert.ok(A.pinReport(s).maxViolation < 2e-3);
  assert.ok(f.maxPinForce > 0);
});

test("an expanding cell between two XYZ anchors pops out of plane", () => {
  // The layer stacking lets these joints fold one way, so the trial
  // direction is only a hint: both seeds must end out of plane.
  for (const dir of [1, -1]) {
    const s = S.createSolver(build({ rows: 1, cols: 5, geometry: { pinDiameter: 3.0, pinAxialPlay: 2 } }), { buckleDirection: dir });
    s.setAllModes("driven");
    s.anchor(1, true);
    s.anchor(3, true);
    s.setTarget(2, 56 * DEG);
    s.settle(1500);
    assert.ok(Math.abs(s.state.z[2]) > 0.3, `pop ${s.state.z[2]} mm (seed ${dir})`);
    assert.ok(qDeg(s, 2) > 46, `expanded to ${qDeg(s, 2)}`);
    assert.ok(A.pinReport(s).maxViolation < 2e-3);
  }
});

test("a dilating chain held at both ends pops out of plane", () => {
  // Default axial play. Uniform drive: the chain must lengthen between its
  // anchors, which in plane only backlash can absorb.
  const geometry = { pinDiameter: 3.0 };
  const u = S.createSolver(build({ rows: 1, cols: 7, geometry }));
  u.anchor(0, true); u.anchor(6, true);
  u.setAllModes("driven");
  u.setAllTargets(52 * DEG);
  for (let k = 0; k < 40; k += 1) u.step(1 / 60);
  assert.ok(Math.max(...u.state.z.map(Math.abs)) > 10, `uniform lift ${Math.max(...u.state.z)} mm`);
  assert.ok(qDeg(u, 3) > 51.5, `uniform drive reached ${qDeg(u, 3)}`);
  assert.ok(A.pinReport(u).maxViolation < 2e-3);

  // One actuator, others free (backlash propagation): the free cells must
  // not be back-driven against their friction to keep the chain flat.
  const s = S.createSolver(build({ rows: 1, cols: 7, geometry }));
  s.anchor(0, true); s.anchor(6, true);
  s.setAllModes("free"); s.setMode(3, "driven");
  s.setTarget(3, 55 * DEG);
  for (let k = 0; k < 40; k += 1) s.step(1 / 60);
  assert.ok(Math.max(...s.state.z.map(Math.abs)) > 10, `single-actuator lift ${Math.max(...s.state.z)} mm`);
  assert.ok(qDeg(s, 3) > 53, `driven cell reached ${qDeg(s, 3)}`);
  s.lattice.cells.forEach((_, i) => assert.ok(qDeg(s, i) > 45 - 0.5, `cell ${i} back-driven to ${qDeg(s, i)}`));
  assert.ok(A.pinReport(s).maxViolation < 2e-3);
});

test("a servo pushing into contact stalls at its torque and reports it", () => {
  const s = S.createSolver(build({ rows: 1, cols: 3, geometry: { pinDiameter: 3.4 } }), { servoStallTorque: 50 });
  s.setAllModes("driven");
  s.setAllTargets(70 * DEG);
  s.settle();
  const f = A.forceReport(s);
  assert.equal(s.stallKind, "contact");
  assert.ok(f.maxServoTorque <= 50 + 1e-6 && f.maxServoTorque > 1, `torque ${f.maxServoTorque}`);
  assert.ok(f.maxContactForce > 0);
});

test("top and bottom crosses of a cell go off-angle within the centre-pin backlash", () => {
  const s = S.createSolver(build({ rows: 1, cols: 5, geometry: { pinDiameter: 3.0, pinAxialPlay: 2 } }));
  s.setAllModes("driven");
  s.anchor(1, true);
  s.anchor(3, true);
  s.setTarget(2, 56 * DEG);
  s.settle(1500);
  const hubs = A.hubReport(s);
  const g = s.geom, alphaMax = G.jointTiltLimit(g, "hub"), b = G.jointBacklash(g, "hub");
  assert.ok(Math.max(...hubs.map((h) => h.tilt)) > 0.1 * DEG, "some cell has its crosses off-angle");
  for (const h of hubs) {
    assert.ok(h.tilt <= Math.min(alphaMax, G.preloadTiltLimit(g, "hub")) + 1e-3);
    assert.ok(h.lateral / b + h.tilt / alphaMax <= 1.02, `budget ${h.lateral / b + h.tilt / alphaMax}`);
  }
});

test("one-pager tilt formula reproduces its worked example", () => {
  const deg = (r) => r / DEG;
  assert.ok(Math.abs(deg(G.plateTiltLimit(6, 6.05, 6)) - 0.48) < 0.01);
  assert.ok(Math.abs(deg(G.plateTiltLimit(6, 6.05, 3)) - 0.94) < 0.01);
  assert.ok(Math.abs(deg(G.plateTiltLimit(6, 6.05, 0.1)) - 6.48) < 0.01);
});

test("shape masks remove cells and their edges", () => {
  const lat = build({ rows: 9, cols: 9, mask: L.shapeMask("ring", 9, 9) });
  assert.ok(!lat.index.has("4,4"), "centre removed");
  assert.ok(lat.cells.length < 81);
  for (const e of lat.edges) assert.ok(lat.cells[e.a] && lat.cells[e.b]);
});

test("runs are deterministic", () => {
  const run = () => {
    const s = S.createSolver(build({ rows: 3, cols: 3, geometry: { pinDiameter: 3.1 } }));
    s.setAllModes("free");
    s.setMode(4, "driven");
    s.setTarget(4, 52 * DEG);
    s.settle();
    return Array.from(s.state.th);
  };
  assert.deepEqual(run(), run());
});

test("dynamic mode keeps constraints satisfied while inertia carries free cells", () => {
  const s = S.createSolver(build({ rows: 1, cols: 4, geometry: { pinDiameter: 3.0 } }), { mode: "dynamic" });
  s.setAllModes("free");
  s.setMode(0, "driven");
  s.setTarget(0, 52 * DEG);
  for (let f = 0; f < 120; f += 1) s.step(1 / 60);
  assert.ok(Math.abs(qDeg(s, 0) - 52) < 0.2);
  assert.ok(A.pinReport(s).maxViolation < 1e-3);
});
