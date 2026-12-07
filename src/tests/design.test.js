// Run with: node --test tests/
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { geometry: G, lattice: L, inverse: I, design: D } = require("../core");

const DEG = Math.PI / 180;

// Triangulated grid of z = f(x, y) over W x D (two triangles per square).
function gridMesh(f, W, Dp, n = 24) {
  const tris = [];
  const P = (i, j) => { const x = -W / 2 + (W * i) / n, y = -Dp / 2 + (Dp * j) / n; return [x, y, f(x, y)]; };
  for (let j = 0; j < n; j += 1) {
    for (let i = 0; i < n; i += 1) {
      tris.push(...P(i, j), ...P(i + 1, j), ...P(i + 1, j + 1), ...P(i, j), ...P(i + 1, j + 1), ...P(i, j + 1));
    }
  }
  return Float64Array.from(tris);
}
function binarySTL(tris) {
  const count = tris.length / 9, buf = new ArrayBuffer(84 + 50 * count), dv = new DataView(buf);
  dv.setUint32(80, count, true);
  for (let t = 0; t < count; t += 1) for (let k = 0; k < 9; k += 1) dv.setFloat32(84 + 50 * t + 12 + 4 * k, tris[9 * t + k], true);
  return buf;
}
function asciiSTL(tris) {
  let s = "solid t\n";
  for (let t = 0; t < tris.length / 9; t += 1) {
    s += " facet normal 0 0 1\n  outer loop\n";
    for (let v = 0; v < 3; v += 1) s += `   vertex ${tris[9 * t + 3 * v]} ${tris[9 * t + 3 * v + 1]} ${tris[9 * t + 3 * v + 2]}\n`;
    s += "  endloop\n endfacet\n";
  }
  return s + "endsolid t\n";
}

const sphere = (R, depth) => (x, y) => -(Math.sqrt(R * R - x * x - y * y) - (R - depth));

test("STL (binary and ASCII) and OBJ give the same height map", () => {
  const f = (x, y) => 10 * Math.exp(-(x * x + y * y) / (2 * 40 * 40));
  const tris = gridMesh(f, 200, 120);
  const a = D.meshToMap(D.parseSTL(binarySTL(tris)), { align: false });
  const b = D.meshToMap(D.parseSTL(new TextEncoder().encode(asciiSTL(tris)).buffer), { align: false });
  let obj = "";
  for (let k = 0; k < tris.length; k += 3) obj += `v ${tris[k]} ${tris[k + 1]} ${tris[k + 2]}\n`;
  for (let t = 0; t < tris.length / 9; t += 1) obj += `f ${3 * t + 1} ${3 * t + 2} ${3 * t + 3}\n`;
  const c = D.meshToMap(D.parseOBJ(obj), { align: false });
  assert.ok(Math.abs(a.W - 200) < 1e-3 && Math.abs(a.D - 120) < 1e-3);
  for (const hm of [a, b, c]) {
    assert.ok(Math.abs(D.sampleMap(hm, 0, 0) - 10) < 0.3, `centre ${D.sampleMap(hm, 0, 0)}`);
    assert.ok(Math.abs(D.sampleMap(hm, 60, 20) - f(60, 20)) < 0.3);
  }
});

test("mesh units, up axis and molding side", () => {
  const f = (x, y) => 0.01 * (x * x + y * y); // bowl, in cm
  const tris = gridMesh(f, 20, 20);
  // Same mesh stored Y-up: swap y and z.
  const yUp = Float64Array.from(tris);
  for (let k = 0; k < yUp.length; k += 3) { const y = yUp[k + 1]; yUp[k + 1] = yUp[k + 2]; yUp[k + 2] = -y; }
  const top = D.meshToMap(yUp, { up: "y", scale: 10, align: false, smooth: 0 });
  assert.ok(Math.abs(top.W - 200) < 1e-6, `width ${top.W} mm`);
  assert.ok(Math.abs(D.sampleMap(top, 100, 0) - 10 * f(10, 0)) < 0.5);
  // A closed slab: the bottom face is flat, so molding against it gives a flat map.
  const slab = [...tris];
  for (let k = 0; k < tris.length; k += 9) slab.push(tris[k], tris[k + 1], -5, tris[k + 6], tris[k + 7], -5, tris[k + 3], tris[k + 4], -5);
  const bottom = D.meshToMap(Float64Array.from(slab), { side: "bottom", align: false, smooth: 0 });
  assert.ok(D.analyzeMap(bottom).depth < 1e-6);
});

test("point clouds are aligned to their long axis and resampled", () => {
  const pts = [];
  const ang = 30 * DEG;
  for (let i = 0; i <= 40; i += 1) {
    for (let j = 0; j <= 20; j += 1) {
      const u = -150 + 7.5 * i, v = -50 + 5 * j, z = 0.001 * u * u;
      pts.push([100 + u * Math.cos(ang) - v * Math.sin(ang), -40 + u * Math.sin(ang) + v * Math.cos(ang), z]);
    }
  }
  const hm = D.pointsToMap(D.parseXYZ("x,y,z\n" + pts.map((p) => p.join(",")).join("\n")));
  assert.ok(Math.abs(hm.W - 300) < 3 && Math.abs(hm.D - 100) < 3, `${hm.W} x ${hm.D}`);
  assert.ok(Math.abs(D.sampleMap(hm, 140, 0) - 0.001 * 140 * 140) < 1.5);
});

test("curvature analysis recovers radii and the kind of curvature", () => {
  const dish = D.analyzeMap(D.functionToMap(sphere(400, 20), 300, 300));
  assert.ok(Math.abs(dish.r95 - 400) / 400 < 0.05, `sphere radius ${dish.r95}`);
  assert.ok(dish.doublyCurved);
  const cyl = D.analyzeMap(D.functionToMap((x) => -(x * x) / (2 * 500), 300, 200));
  assert.ok(Math.abs(cyl.r95 - 500) / 500 < 0.1, `cylinder radius ${cyl.r95}`);
  assert.ok(!cyl.doublyCurved);
  const flat = D.analyzeMap(D.functionToMap(() => 3, 100, 100));
  assert.equal(flat.kappaMax, 0);
  assert.equal(flat.lambdaMax, 1);
});

test("recommendation: cell size from chord error, backlash from joint tilt", () => {
  const mild = D.designFromMap(D.functionToMap(sphere(1000, 10), 400, 400), { tolerance: 1 }).recommendation;
  const sharp = D.designFromMap(D.functionToMap(sphere(250, 40), 400, 400), { tolerance: 1 }).recommendation;
  assert.ok(sharp.pitch < mild.pitch, `pitch ${sharp.pitch} vs ${mild.pitch}`);
  for (const r of [mild, sharp]) {
    if (r.limitedBy === "chord accuracy") assert.ok(r.chordErrorMm <= 1.001);
    assert.ok(r.tiltCapDeg >= r.tiltNeededDeg, `tilt ${r.tiltNeededDeg} needs <= ${r.tiltCapDeg}`);
    assert.ok(r.backlash >= 0.1 && r.holeDiameter > r.pinDiameter);
    assert.ok(r.rows <= 30 && r.cols <= 30 && r.rows >= 2 && r.cols >= 2);
    // The backlash really gives that tilt on the scaled cell.
    assert.ok(G.jointTiltLimit(r.geometry) / DEG >= r.tiltNeededDeg / r.limits.budgetShare - 1e-6);
  }
  // A tighter tolerance never asks for bigger cells.
  const fine = D.designFromMap(D.functionToMap(sphere(250, 40), 400, 400), { tolerance: 0.25 }).recommendation;
  assert.ok(fine.pitch <= sharp.pitch);
  // Stretch beyond cell travel is reported.
  const steep = D.designFromMap(D.functionToMap((x, y) => 0.004 * (x * x + y * y), 300, 300)).recommendation;
  assert.ok(!steep.dilation.feasible && steep.warnings.length);
});

test("every example product gives a buildable lattice and target", () => {
  for (const key of Object.keys(D.PRODUCTS)) {
    const d = D.designFromMap(D.productMap(key));
    const r = d.recommendation;
    const lat = L.buildLattice({ rows: r.rows, cols: r.cols, q0: 45 * DEG, geometry: r.geometry });
    assert.equal(lat.cells.length, r.cells);
    assert.ok(Math.abs(lat.pitch0 - r.pitch) / r.pitch < 1e-6, `${key} pitch`);
    const plan = I.makePlan(lat, { target: d.target, boundary: r.boundary });
    const f = plan.frame;
    // The planned target is the designed surface (offset to a zero-mean rim).
    assert.ok(Math.abs(plan.h(0, 0) - (D.sampleMap(d.heightmap, 0, 0) - d.zOffset)) < 0.01, key);
    const frame = D.framePlan(lat, plan);
    assert.equal(frame.anchors.length, r.anchors);
    for (const p of frame.anchors) assert.ok(p.postHeight >= 15 - 1e-9 && Math.abs(p.z + 0.5 * lat.geom.thickness - plan.h(...f.toLocal(p.x, p.y))) < 1e-9);
  }
});
