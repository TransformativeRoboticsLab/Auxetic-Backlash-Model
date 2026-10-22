#!/usr/bin/env node
// Headless experiments with the same core the browser uses.
//
//   node cli/rad.js range      [--rows 1 --cols 3]                 contact-limited uniform drive range
//   node cli/rad.js backlash   [--cols 10 --pin 3.0 --cmds 45,55,45,35]  single-actuator propagation
//   node cli/rad.js hysteresis [--cols 6 --probe 0,3 --lo 40 --hi 55]    probe angle loop vs source
//   node cli/rad.js clearance  [--cols 10 --pins 3.4,3.3,3.2,3.0,2.8]     die-off reach vs pin diameter
//   node cli/rad.js scenario   path/to/scenario.json                       scripted actions (see README)
//   node cli/rad.js shape      [--rows 5 --cols 5 --target dome --height -8 --gravity]  inverse design to a 3D target
//   node cli/rad.js paper      [--exp fig5,fig9] [--hifi] [--measured fig5=heights.csv]  RoboSoft 2027 paper experiments + report
//
// Common options: --rows --cols --hole (mm) --pin (mm) --q0 (deg) --shape rect|disk|ring
//                 --source r,c (0-based) --out <dir> (default outputs/)
"use strict";
const fs = require("fs");
const path = require("path");
const { geometry: G, lattice: L, solver: S, analysis: A, inverse: INV, paper: PAPER } = require("../core");

const DEG = Math.PI / 180;

function parseArgs(argv) {
  const out = { _: [] };
  for (let i = 0; i < argv.length; i += 1) {
    const a = argv[i];
    if (a.startsWith("--")) {
      const key = a.slice(2);
      const next = argv[i + 1];
      if (next === undefined || next.startsWith("--")) out[key] = true;
      else { out[key] = next; i += 1; }
    } else out._.push(a);
  }
  return out;
}

const list = (s, fallback) => (s === undefined ? fallback : String(s).split(",").map(Number));
const cellArg = (s, fallback) => (s === undefined ? fallback : String(s).split(",").map(Number));

function makeSolver(o, extra = {}) {
  const rows = Number(o.rows ?? 1), cols = Number(o.cols ?? 10);
  const lattice = L.buildLattice({
    rows, cols, q0: Number(o.q0 ?? 45) * DEG,
    geometry: { holeDiameter: Number(o.hole ?? 3.4), pinDiameter: Number(o.pin ?? 3.0) },
    mask: L.shapeMask(o.shape || "rect", rows, cols),
  });
  return S.createSolver(lattice, extra);
}

function cellId(solver, rc) {
  const id = solver.lattice.index.get(`${rc[0]},${rc[1]}`);
  if (id === undefined) throw new RangeError(`No cell at row ${rc[0]}, col ${rc[1]}`);
  return id;
}

function outDir(o) {
  const dir = path.resolve(o.out || path.join(__dirname, "..", "outputs"));
  fs.mkdirSync(dir, { recursive: true });
  return dir;
}

function write(dir, name, text) {
  const file = path.join(dir, name);
  fs.writeFileSync(file, text);
  console.log(`wrote ${path.relative(process.cwd(), file)}`);
}

const qRow = (s) => s.lattice.cells.map((_, i) => s.cellQ(i) / DEG);

function header(s) {
  const g = s.geom;
  console.log(`lattice ${s.lattice.rows}x${s.lattice.cols} (${s.lattice.cells.length} cells), hole ${g.holeDiameter} mm, pin ${g.pinDiameter} mm, `
    + `play ${G.pinPlay(g).toFixed(3)} mm, angular backlash ${(G.angularBacklash(g) / DEG).toFixed(3)} deg/pin`);
}

// ---- commands -------------------------------------------------------------
function cmdRange(o) {
  const s = makeSolver({ rows: 1, cols: 3, pin: o.pin ?? 3.4, ...o });
  header(s);
  s.setAllModes("driven");
  const rows = ["q_target_deg,q_measured_deg,mean_pitch_mm,mean_dilation,bodies_touching,max_penetration_mm,stall"];
  const start = s.snapshot();
  const results = {};
  for (const [label, end] of [["low", Number(o.min ?? 10)], ["high", Number(o.max ?? 80)]]) {
    s.restore(start);
    const step = Number(o.step ?? 1) * (end < 45 ? -1 : 1);
    for (let q = s.cellQ(0) / DEG; end < 45 ? q >= end : q <= end; q += step) {
      s.setAllTargets(q * DEG);
      s.settle(2000, 1e-8);
      const m = A.summary(s);
      const pitch = A.edgeReport(s);
      const meanPitch = pitch.reduce((a, e) => a + e.pitch, 0) / Math.max(1, pitch.length);
      rows.push([q.toFixed(3), (s.cellQ(0) / DEG).toFixed(4), meanPitch.toFixed(4), m.meanDilation.toFixed(5), m.bodiesTouching, m.maxPenetration.toExponential(2), s.stallKind || ""].join(","));
      if (s.stalledCount) { results[label] = s.cellQ(0) / DEG; break; }
    }
  }
  console.log(`contact-limited uniform range: ${results.low?.toFixed(3) ?? "<min"} .. ${results.high?.toFixed(3) ?? ">max"} deg`);
  write(outDir(o), "range.csv", rows.join("\n"));
}

function cmdBacklash(o) {
  const s = makeSolver(o);
  header(s);
  const src = cellId(s, cellArg(o.source, [0, 0]));
  s.setAllModes(o.others || "free");
  s.setMode(src, "driven");
  const ref = s.snapshot();
  const cmds = list(o.cmds, [45, 55, 45, 35, 45]);
  const n = s.lattice.cells.length;
  const lines = ["step,command_deg," + s.lattice.cells.map((c) => `q_r${c.row}c${c.col}`).join(",")];
  const report = { source: src, commands: cmds, steps: [] };
  cmds.forEach((q, k) => {
    s.setTarget(src, q * DEG);
    s.settle(Number(o.maxSubsteps ?? 6000), 1e-8);
    const d = A.dieOff(s, ref, src, 0.01 * DEG);
    const m = A.summary(s);
    lines.push([k, q, ...qRow(s).map((v) => v.toFixed(5))].join(","));
    report.steps.push({ command: q, measured: s.cellQ(src) / DEG, stall: s.stallKind || null, dieOffRadius: d.radius,
      reached: d.reached, profileDeg: d.profile.map((p) => ({ distance: p.distance, maxAbsDq: p.maxAbsDq / DEG })),
      pinsEngaged: m.pinsEngaged, maxPinViolation: m.maxPinViolation, maxPenetration: m.maxPenetration });
    const preview = qRow(s).slice(0, Math.min(n, 12)).map((v) => v.toFixed(2)).join(" ");
    console.log(`cmd ${q.toFixed(1)} -> src ${(s.cellQ(src) / DEG).toFixed(3)} | reach ${d.radius} (${d.reached} cells) | ${preview}${n > 12 ? " ..." : ""}${s.stalledCount ? ` [stall: ${s.stallKind}]` : ""}`);
  });
  const dir = outDir(o);
  write(dir, "backlash_angles.csv", lines.join("\n"));
  write(dir, "backlash_report.json", JSON.stringify(report, null, 2));
}

function cmdHysteresis(o) {
  const s = makeSolver({ cols: 6, ...o });
  header(s);
  const src = cellId(s, cellArg(o.source, [0, 0]));
  const probe = cellId(s, cellArg(o.probe, [0, Math.min(3, s.lattice.cols - 1)]));
  s.setAllModes("free");
  s.setMode(src, "driven");
  const lo = Number(o.lo ?? 40), hi = Number(o.hi ?? 55), step = Number(o.step ?? 0.25), cycles = Number(o.cycles ?? 2);
  const lines = ["cycle,branch,command_deg,source_deg,probe_deg"];
  const seq = [];
  for (let k = 0; k < cycles; k += 1) {
    for (let q = lo; q <= hi + 1e-9; q += step) seq.push([k, "up", q]);
    for (let q = hi; q >= lo - 1e-9; q -= step) seq.push([k, "down", q]);
  }
  const branches = { up: new Map(), down: new Map() };
  for (const [k, br, q] of seq) {
    s.setTarget(src, q * DEG);
    s.settle(4000, 1e-8);
    const ps = s.cellQ(probe) / DEG;
    lines.push([k, br, q.toFixed(3), (s.cellQ(src) / DEG).toFixed(5), ps.toFixed(5)].join(","));
    if (k === cycles - 1) branches[br].set(q.toFixed(3), ps);
  }
  let width = 0;
  branches.up.forEach((v, key) => { if (branches.down.has(key)) width = Math.max(width, Math.abs(v - branches.down.get(key))); });
  console.log(`probe r${s.lattice.cells[probe].row}c${s.lattice.cells[probe].col}: max loop width ${width.toFixed(3)} deg over ${lo}..${hi} deg`);
  write(outDir(o), "hysteresis.csv", lines.join("\n"));
}

function cmdClearance(o) {
  const pins = list(o.pins, [3.4, 3.35, 3.3, 3.2, 3.1, 3.0, 2.8]);
  const lines = ["pin_diameter_mm,play_mm,angular_backlash_deg,die_off_radius,cells_reached,far_end_dq_deg"];
  for (const pin of pins) {
    const s = makeSolver({ ...o, pin });
    const src = cellId(s, cellArg(o.source, [0, 0]));
    s.setAllModes("free");
    s.setMode(src, "driven");
    const ref = s.snapshot();
    s.setTarget(src, (Number(o.q0 ?? 45) + Number(o.delta ?? 10)) * DEG);
    s.settle(6000, 1e-8);
    const d = A.dieOff(s, ref, src, 0.01 * DEG);
    const far = d.profile[d.profile.length - 1];
    lines.push([pin, G.pinPlay(s.geom).toFixed(3), (G.angularBacklash(s.geom) / DEG).toFixed(4), d.radius, d.reached, (far.maxAbsDq / DEG).toFixed(4)].join(","));
    console.log(`pin ${pin.toFixed(2)} mm: play ${G.pinPlay(s.geom).toFixed(2)} mm -> die-off radius ${d.radius}, ${d.reached} cells moved, far end ${(far.maxAbsDq / DEG).toFixed(3)} deg`);
  }
  write(outDir(o), "clearance_sweep.csv", lines.join("\n"));
}

// Scenario file: { lattice: {rows, cols, hole, pin, q0, shape}, params: {...},
//   actions: [ {mode: "free", cells: "all"}, {mode: "driven", cell: [r,c]},
//              {anchor: [r,c], z: true}, {release: [r,c]}, {target: 55, cell: [r,c]},
//              {target: 50, cells: "driven"}, {settle: 4000}, {snapshot: "name"} ] }
function cmdScenario(o) {
  const file = o._[1];
  if (!file) throw new Error("scenario needs a JSON file path");
  const spec = JSON.parse(fs.readFileSync(file, "utf8"));
  const s = makeSolver({ ...(spec.lattice || {}) }, spec.params || {});
  header(s);
  const ids = (a) => {
    if (a.cells === "all") return s.lattice.cells.map((c) => c.id);
    if (a.cells === "driven") return s.lattice.cells.filter((c) => s.state.mode[c.id] === "driven").map((c) => c.id);
    if (Array.isArray(a.cells)) return a.cells.map((rc) => cellId(s, rc));
    return [cellId(s, a.cell)];
  };
  const snapshots = [];
  let ref = s.snapshot();
  (spec.actions || []).forEach((a, k) => {
    if (a.mode) ids(a).forEach((i) => s.setMode(i, a.mode));
    if (a.anchor) s.anchor(cellId(s, a.anchor), !!a.z);
    if (a.release) s.release(cellId(s, a.release));
    if (a.target !== undefined) ids(a).forEach((i) => s.setTarget(i, a.target * DEG));
    if (a.reference) ref = s.snapshot();
    if (a.settle) {
      const steps = s.settle(Number(a.settle), 1e-8);
      const m = A.summary(s);
      console.log(`#${k} settled in ${steps} substeps: engaged ${m.pinsEngaged}/${m.pinsTotal}, max servo error ${(m.maxDriveError / DEG).toFixed(3)} deg${s.stalledCount ? `, stall: ${s.stallKind}` : ""}`);
    }
    if (a.snapshot) {
      const src = a.source ? cellId(s, a.source) : 0;
      snapshots.push({ name: a.snapshot, summary: A.summary(s), dieOff: A.dieOff(s, ref, src, 0.01 * DEG),
        cells: A.cellReport(s).map((c) => ({ row: c.row, col: c.col, mode: c.mode, qDeg: c.q / DEG, dilation: c.dilation, z: c.z })) });
    }
  });
  write(outDir(o), `${path.basename(file, ".json")}_result.json`, JSON.stringify({ scenario: spec, snapshots }, null, 2));
}

// Inverse design: approximate a target surface with anchors, selective
// dilation, backlash propagation and locks (core/inverse.js).
function cmdShape(o) {
  const s = makeSolver({ rows: 5, cols: 5, ...o }, { gravity: o.gravity ? 9810 : 0 });
  header(s);
  const target = { type: o.target || "dome", height: Number(o.height ?? -8), sigma: o.sigma && Number(o.sigma), waves: o.waves && Number(o.waves) };
  if (o.expression) { target.type = "expression"; target.expression = String(o.expression); }
  if (o.points) { target.type = "points"; target.points = INV.parsePoints(fs.readFileSync(String(o.points), "utf8")); }
  const plan = INV.makePlan(s.lattice, {
    target, boundary: o.boundary || "perimeter", actuators: o.actuators || "all", others: o.others || "free", lockAfter: !o["no-lock"],
  });
  console.log(`target ${target.type} H=${target.height} mm | q_base ${(plan.qBase / DEG).toFixed(2)} deg, max dilation ${Math.max(...plan.lambda).toFixed(4)} | ${plan.anchors.length} anchors, ${plan.actuators.length} actuated cells, others ${plan.others}${s.params.gravity ? ", gravity on" : ", gravity off"}`);
  const t0 = Date.now();
  const result = INV.shapeLattice(s, plan, { iterations: Number(o.iters ?? 4), strategy: o.strategy || "freeform" }, (p) => {
    if (p.phase === "jacobian" || p.phase === "settling" || p.phase === "pressing") return;
    const err = p.rms !== undefined ? ` rms ${p.rms.toFixed(3)} mm, max ${p.max.toFixed(3)} mm${p.accepted === false ? " (no improvement)" : ""}` : "";
    console.log(`  ${((Date.now() - t0) / 1000).toFixed(1)}s ${p.phase}${p.iteration !== undefined ? ` ${p.iteration + 1}` : ""}${err}`);
  });
  console.log(`final: rms ${result.final.rms.toFixed(3)} mm (${(100 * result.final.relative).toFixed(1)}% of the ${result.final.range.toFixed(2)} mm target range), max ${result.final.max.toFixed(3)} mm`);
  const dir = outDir(o);
  const lines = ["id,row,col,mode,q_deg,x_mm,y_mm,z_mm,target_z_mm,error_mm"];
  const { x, y, z } = s.state;
  s.lattice.cells.forEach((c, i) => {
    const [u, v] = plan.frame.toLocal(x[i], y[i]);
    lines.push([i, c.row, c.col, s.state.mode[i], (s.cellQ(i) / DEG).toFixed(4), x[i].toFixed(4), y[i].toFixed(4), z[i].toFixed(4), plan.h(u, v).toFixed(4), result.err[i].toFixed(4)].join(","));
  });
  write(dir, "shape_cells.csv", lines.join("\n"));
  write(dir, "shape_plan.json", JSON.stringify(INV.exportPlan(result), null, 2));
}

// Every experiment of the RADs paper: summary vs paper, CSV/JSON/SVG per
// experiment and a self-contained HTML report for collaborators.
function cmdPaper(o) {
  const want = o.exp ? String(o.exp).split(",") : null;
  const measured = {};
  if (o.measured) for (const pair of String(o.measured).split(",")) {
    const [id, file] = pair.split("=");
    measured[id] = PAPER.parseMeasured(fs.readFileSync(file, "utf8"));
  }
  const dir = outDir(o);
  const results = [];
  for (const e of PAPER.EXPERIMENTS) {
    if (want ? !want.includes(e.id) : e.highFidelity && !o.hifi) continue;
    const t0 = Date.now();
    process.stdout.write(`${e.figure.padEnd(18)} ${e.title} ... `);
    const r = PAPER.runExperiment(e.id, {}, measured[e.id] || null);
    results.push(r);
    const st = r.summary.map((x) => x.status);
    console.log(`${((Date.now() - t0) / 1000).toFixed(1)}s  ${st.filter((x) => x === "match").length} match, ${st.filter((x) => x === "differs").length} differ`);
    for (const x of r.summary) if (x.status !== "info") console.log(`    ${x.status === "match" ? "ok  " : "DIFF"} ${x.quantity}: paper ${x.paper} | sim ${x.sim}`);
    fs.writeFileSync(path.join(dir, `${e.id}.csv`), PAPER.resultCSV(r));
    fs.writeFileSync(path.join(dir, `${e.id}.json`), JSON.stringify({ ...r, charts: undefined }, null, 2));
    (r.charts || []).forEach((svg, k) => fs.writeFileSync(path.join(dir, `${e.id}_${k + 1}.svg`), svg.replace(/currentColor/g, "#1d2330")));
  }
  write(dir, "rads_simulation_report.html", PAPER.reportHTML(results, { date: new Date().toISOString() }));
  console.log(`per-experiment CSV, JSON and SVG files are in ${path.relative(process.cwd(), dir) || "."}`);
}

const commands = { paper: cmdPaper, shape: cmdShape, range: cmdRange, backlash: cmdBacklash, hysteresis: cmdHysteresis, clearance: cmdClearance, scenario: cmdScenario };

function main() {
  const o = parseArgs(process.argv.slice(2));
  const cmd = commands[o._[0]];
  if (!cmd) {
    console.log(fs.readFileSync(__filename, "utf8").split("\n").slice(1, 13).map((l) => l.replace(/^\/\/ ?/, "")).join("\n"));
    process.exit(o._[0] ? 1 : 0);
  }
  cmd(o);
}

main();
