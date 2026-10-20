// Run with: node --test tests/
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { lattice: L, solver: S, inverse: I } = require("../core");

const DEG = Math.PI / 180;
const build = (o = {}) => L.buildLattice({ q0: 45 * DEG, geometry: { pinDiameter: 3.0, pinAxialPlay: 1 }, ...o });

test("pitch and drive angle invert each other", () => {
  const g = build({ rows: 1, cols: 2 }).geom;
  for (const q of [30, 45, 60]) assert.ok(Math.abs(I.angleOfPitch(I.pitchOf(q * DEG, g), g) / DEG - q) < 1e-6);
});

test("plan: perimeter anchors, interior actuators, dilation grows with slope", () => {
  const lat = build({ rows: 5, cols: 5 });
  const plan = I.makePlan(lat, { target: { type: "dome", height: 30 } });
  assert.equal(plan.anchors.length, 16);
  assert.equal(plan.actuators.length, 9);
  assert.equal(I.makePlan(lat, { target: { type: "dome", height: 30 }, actuators: "grid:2" }).actuators.length, 4);
  // The dome is flat at its crest and steepest at its rim.
  const centre = lat.index.get("2,2"), side = lat.index.get("2,1");
  assert.ok(plan.lambda[side] > plan.lambda[centre]);
  assert.ok(plan.actuators.find((a) => a.cell === side).q > plan.actuators.find((a) => a.cell === centre).q);
  // Every anchor is sent to the target height under it.
  const f = plan.frame;
  for (const a of plan.anchors) assert.ok(Math.abs(a.z - plan.h(...f.toLocal(lat.cells[a.cell].init.x, lat.cells[a.cell].init.y))) < 1e-9);
});

test("targets: presets, expressions and point files", () => {
  const lat = build({ rows: 3, cols: 3 });
  const f = I.latticeFrame(lat);
  const dome = I.makeTarget({ type: "dome", height: 5 }, f);
  assert.ok(Math.abs(dome(0, 0) - 5) < 1e-9 && Math.abs(dome(f.halfU, 0)) < 1e-9);
  const expr = I.makeTarget({ type: "expression", expression: "H*un*vn", height: 2 }, f);
  assert.ok(Math.abs(expr(f.halfU, f.halfV) - 2) < 1e-9);
  const pts = I.parsePoints("u,v,z\n0,0,3\n10, 0, 1\n# comment\n0\t10\t2");
  assert.deepEqual(pts, [[0, 0, 3], [10, 0, 1], [0, 10, 2]]);
  const surf = I.makeTarget({ type: "points", points: pts }, f);
  assert.equal(surf(0, 0), 3);
});

test("mold-lock shaping conforms a gentle dome within the backlash slack", () => {
  const lat = build({ rows: 4, cols: 4 });
  const s = S.createSolver(lat);
  const plan = I.makePlan(lat, { target: { type: "dome", height: 6 } });
  const flat = I.shapeError(s, plan).rms;
  const r = I.shapeLattice(s, plan, { iterations: 1, strategy: "mold" });
  assert.ok(flat > 1, `flat sheet misses the target by ${flat}`);
  assert.ok(r.final.rms < 0.05 * flat, `shaped rms ${r.final.rms}`);
  assert.ok(s.state.mode.every((m) => m === "locked"), "shape is held by locks");
  const v = s.violationBreakdown();
  assert.ok(Math.max(v.pin, v.hub, v.contact) < 2e-3);
});
