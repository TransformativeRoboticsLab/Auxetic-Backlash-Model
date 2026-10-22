// Run with: node --test tests/
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { paper: P } = require("../core");

const sim = (r, needle) => r.summary.find((s) => s.quantity.includes(needle));

test("Eqns. 1-4 at the prototype geometry", () => {
  assert.ok(Math.abs(P.deadBand(0.1) - 5.739) < 1e-3);
  assert.equal(P.dieOff(40, P.deadBand(0.1)), 7);
  assert.equal(P.thetaOfAlpha(1), 80);
  assert.equal(P.thetaOfAlpha(2), 10);
  assert.equal(P.relu(2, 3.5), 0);
  assert.equal(P.relu(5, 3.5), 1.5);
  assert.equal(P.relu(-5, 3.5), -1.5);
});

test("dead-band propagation decreases by dPhi per cell from a commanded cell", () => {
  const g = P.grid(1, 10), dPhi = P.deadBand(0.1);
  const th = P.propagate(g, new Map([[0, 40]]), dPhi, new Float64Array(10).fill(80)).theta;
  for (let i = 1; i < 10; i += 1) assert.ok(Math.abs(th[i] - Math.min(80, 40 + i * dPhi)) < 1e-6);
});

test("strip model inverts exactly at the joints", () => {
  const prof = P.naca4("0018"), n = 11, chord = n * 35;
  const nodes = Array.from({ length: n + 1 }, (_, k) => chord * prof(k / n));
  const inv = P.inverseStrip(nodes, chord, { L: 35 });
  const st = P.stripHeights(inv.alphas, { L: 35, alphaRef: inv.alphaRef, bridge: Infinity });
  st.z.forEach((z, k) => assert.ok(Math.abs(z - nodes[k]) < 1e-6, `node ${k}: ${z} vs ${nodes[k]}`));
});

test("paper headline results are reproduced", () => {
  const eq1 = P.runExperiment("eq1");
  assert.ok(eq1.summary.every((s) => s.status === "match"));
  const f5 = P.runExperiment("fig5");
  assert.equal(sim(f5, "NACA 0018: max height error").status, "match");
  assert.equal(sim(f5, "NACA 2408: max height error").status, "match");
  const f6 = P.runExperiment("fig6");
  assert.equal(sim(f6, "span-wise").status, "match");
  const f4 = P.runExperiment("fig4");
  assert.equal(sim(f4, "Minimum radius").status, "match");
  const f3 = P.runExperiment("fig3a");
  assert.ok(f3.summary.filter((s) => s.status !== "info").every((s) => s.status === "match"));
});

test("servo surface and wave transport", () => {
  const f7 = P.runExperiment("fig7", { sequences: 2, repeats: 2 });
  assert.equal(sim(f7, "Actuator density").status, "match");
  assert.equal(sim(f7, "α range").status, "match");
  const f9 = P.runExperiment("fig9", { duration: 12, sweep: "1" });
  assert.equal(sim(f9, "Quasi-static X travel").status, "match");
  assert.equal(sim(f9, "Y deviation").status, "match");
});

test("measured data feeds the comparison, and the report renders every section", () => {
  const base = P.runExperiment("fig7", { sequences: 2, repeats: 1 });
  const areas = base.tables[0].rows.map((r) => [r[0], Number(r[2])]);
  const measured = P.parseMeasured(`sequence,area\n${areas.map((a) => a.join(",")).join("\n")}`);
  const withData = P.runExperiment("fig7", { sequences: 2, repeats: 1 }, measured);
  assert.equal(sim(withData, "mean absolute error").status, "match");
  const html = P.reportHTML([base, P.runExperiment("eq1")]);
  assert.ok(html.includes('id="fig7"') && html.includes('id="eq1"') && html.includes("<svg"));
  assert.ok(P.resultCSV(base).startsWith("# Fig. 7"));
});
