// UI wiring for the V3 lattice simulator.
(function () {
  "use strict";
  const { geometry: G, lattice: L, solver: S, analysis: A, renderer: V, charts: C, inverse: I, design: D } = window.RAD;
  const DEG = Math.PI / 180;
  const $ = (id) => document.getElementById(id);

  if (!window.THREE) { $("mount").textContent = "Three.js did not load (web/vendor/three.min.js)."; return; }

  const view = V.createRenderer($("mount"));
  let solver = null, reference = null;
  let selected = 0, probe = null, trace = [];
  let frameCount = 0, lastReport = null, lastPins = null, lastDie = null;
  let sweepPhase = 0, lastTime = performance.now(), msAvg = 0, staticsFresh = false;

  // ---- colour maps ------------------------------------------------------
  const SEQ = [[0.267, 0.005, 0.329], [0.229, 0.322, 0.546], [0.128, 0.567, 0.551], [0.369, 0.789, 0.383], [0.993, 0.906, 0.144]];
  const DIV = [[0.17, 0.35, 0.75], [0.55, 0.68, 0.9], [0.93, 0.93, 0.93], [0.95, 0.6, 0.45], [0.78, 0.18, 0.15]];
  const MODE = { driven: [0.95, 0.55, 0.15], free: [0.72, 0.75, 0.8], locked: [0.55, 0.35, 0.85] };
  function ramp(stops, t) {
    const u = Math.max(0, Math.min(1, t)) * (stops.length - 1);
    const k = Math.min(stops.length - 2, Math.floor(u)), f = u - k;
    return stops[k].map((v, i) => v + (stops[k + 1][i] - v) * f);
  }
  const css = (c) => `rgb(${c.map((v) => Math.round(v * 255)).join(",")})`;

  function cellColors(report) {
    const by = $("colorBy").value;
    const cells = report;
    let lo = 0, hi = 1, map = SEQ, label = "";
    let values;
    if (by === "q") { values = cells.map((c) => c.q / DEG); lo = 25; hi = 65; label = "drive angle °"; }
    else if (by === "dilation") { values = cells.map((c) => c.dilation); lo = 0.9; hi = 1.08; label = "local dilation (pitch / build pitch)"; }
    else if (by === "z") {
      values = cells.map((c) => c.z); lo = Math.min(...values); hi = Math.max(...values);
      if (hi - lo < 1e-6) { lo -= 1; hi += 1; }
      label = "height z (mm)";
    } else if (by === "shapeErr" && shapePlan) {
      values = Array.from(I.shapeError(solver, shapePlan).err);
      const m = Math.max(0.5, ...values.map(Math.abs));
      lo = -m; hi = m; map = DIV; label = "height − target (mm)";
    } else if (by === "tb") {
      values = cells.map((c) => c.topBottomTilt / DEG); lo = 0; hi = Math.max(0.1, ...values); label = "top vs bottom tilt °";
    } else if (by === "torque") {
      values = cells.map((c) => Math.abs(c.servoTorque) / 1000); lo = 0; hi = Math.max(1, ...values); label = "|servo torque| N·mm";
    } else if (by === "mode") {
      setLegend(null, "cell mode: orange driven · grey free · purple locked");
      return cells.map((c) => MODE[c.mode]);
    } else {
      values = cells.map((c, i) => (c.q - refQ(i)) / DEG);
      const m = Math.max(0.5, ...values.map(Math.abs));
      lo = -m; hi = m; map = DIV; label = "Δ angle from reference °";
    }
    setLegend({ lo, hi, map }, label);
    return values.map((v) => ramp(map, (v - lo) / (hi - lo)));
  }

  function refQ(i) {
    if (!reference) return solver.cellQ(i);
    return reference.th[2 * i + 1] - reference.th[2 * i] - solver.lattice.cells[i].driveOffset;
  }

  let legendKey = "";
  function setLegend(scale, label) {
    const key = scale ? `${label}|${scale.lo.toFixed(2)}|${scale.hi.toFixed(2)}` : label;
    if (key === legendKey) return;
    legendKey = key;
    const el = $("legend");
    if (!scale) { el.innerHTML = `<div>${label}</div>`; return; }
    const grad = [0, 0.25, 0.5, 0.75, 1].map((t) => css(ramp(scale.map, t))).join(",");
    el.innerHTML = `<div>${label}</div><div class="bar" style="background:linear-gradient(90deg,${grad})"></div>`
      + `<div class="ends"><span>${scale.lo.toFixed(2)}</span><span>${scale.hi.toFixed(2)}</span></div>`;
  }

  // ---- build & scenarios -------------------------------------------------
  function num(id, fallback) { const v = Number($(id).value); return Number.isFinite(v) ? v : fallback; }

  function build() {
    const rows = Math.max(1, Math.min(30, Math.round(num("rows", 1))));
    const cols = Math.max(1, Math.min(30, Math.round(num("cols", 10))));
    $("rows").value = rows; $("cols").value = cols;
    const holeDiameter = num("holeD", 3.4);
    const pinDiameter = Math.min(holeDiameter, num("pinD", 3.0));
    $("pinD").value = pinDiameter;
    const q0 = Math.max(27, Math.min(63, num("q0", 45))) * DEG;
    const hubRaw = $("hubPinD").value.trim();
    const hubPinDiameter = hubRaw === "" ? null : Math.min(holeDiameter, Number(hubRaw));
    const pinAxialPlay = Math.max(0, num("axialPlay", 0.5));
    // Cell radius L scales the whole cross (arms, pads, hub) from the CAD cell.
    const siteRadius = Math.max(4, num("cellR", G.DEFAULT_GEOMETRY.siteRadius));
    const thickness = Math.max(0.5, num("plateT", G.DEFAULT_GEOMETRY.thickness));
    const geometry = { ...D.scaledGeometry(siteRadius, { thickness }), holeDiameter, pinDiameter, hubPinDiameter, pinAxialPlay };
    let lattice;
    try {
      lattice = L.buildLattice({ rows, cols, q0, geometry, mask: L.shapeMask($("shape").value, rows, cols) });
    } catch (err) { alert(err.message); return; }
    if (!lattice.cells.length) { alert("The chosen shape leaves no cells; enlarge the lattice."); return; }
    solver = S.createSolver(lattice, solverParams());
    selected = lattice.index.get(`${Math.floor(rows / 2)},${Math.floor(cols / 2)}`) ?? 0;
    if (rows === 1) selected = 0;
    probe = null; trace = [];
    view.build(solver);
    view.setTargetSurface(null);
    shapePlan = null; shapeGen = null; frameAuto = true;
    applyPreset();
    view.fit(solver);
    const geom = lattice.geom;
    $("mPlay").textContent = `${G.pinPlay(geom).toFixed(3)} mm (centre ${G.jointBacklash(geom, "hub").toFixed(3)} mm)`;
    $("mAng").textContent = `${(G.angularBacklash(geom) / DEG).toFixed(3)}°`;
    $("mTilt").textContent = `${(G.pinTiltLimit(geom) / DEG).toFixed(3)}°`;
    $("mAlpha").textContent = `${(G.jointTiltLimit(geom) / DEG).toFixed(3)}° (centre ${(G.jointTiltLimit(geom, "hub") / DEG).toFixed(3)}°)`;
    $("mPre").textContent = `${(G.preloadTiltLimit(geom) / DEG).toFixed(3)}° (centre ${(G.preloadTiltLimit(geom, "hub") / DEG).toFixed(3)}°)`;
    refreshSelection();
  }

  function solverParams() {
    return {
      mode: $("solverMode").value,
      substeps: Math.max(1, Math.round(num("substeps", 4))),
      driveRate: Math.max(0.01, num("driveRate", 0.25)) * DEG,
      contacts: $("contacts").checked,
      gravity: $("gravity").checked ? 9810 : 0,
      servoStallTorque: Math.max(1, num("stallTorque", 180)),
      freeFriction: Math.max(0, num("freeFriction", 2)),
    };
  }

  function syncParams() {
    if (!solver) return;
    const p = solverParams();
    const switching = p.mode !== solver.params.mode;
    Object.assign(solver.params, p);
    if (switching) solver.restore(solver.snapshot()); // zero velocities
  }

  function applyPreset() {
    if (!solver) return;
    const preset = $("preset").value;
    const n = solver.lattice.cells.length;
    if (preset === "uniform") {
      solver.setAllModes("driven");
      solver.setAllTargets(num("globalTarget", 45) * DEG);
    } else if (preset === "all-free") {
      solver.setAllModes("free");
    } else {
      solver.setAllModes(preset === "single-locked" ? "locked" : "free");
      solver.setMode(selected, "driven");
    }
    if (preset !== "uniform") $("globalTarget").value = (solver.cellQ(selected) / DEG).toFixed(1);
    reference = solver.snapshot();
    trace = [];
    refreshSelection();
    if (n) updateReadouts(true);
  }

  // ---- selection ---------------------------------------------------------
  function cellName(i) { const c = solver.lattice.cells[i]; return `r${c.row + 1} c${c.col + 1}`; }

  function refreshSelection() {
    if (!solver) return;
    $("selName").textContent = cellName(selected);
    const m = solver.state.mode[selected];
    document.querySelectorAll("#modeSeg button").forEach((b) => b.setAttribute("aria-pressed", String(b.dataset.mode === m)));
    const tgt = m === "driven" ? solver.state.target[selected] : solver.cellQ(selected);
    $("target").value = (tgt / DEG).toFixed(1);
    $("targetOut").textContent = `${(tgt / DEG).toFixed(1)}°`;
    $("target").disabled = m !== "driven";
    $("probeTag").textContent = probe === null ? "no probe" : `probe ${cellName(probe)}`;
  }

  view.onPick = (id, e) => {
    if (id === null || !solver) return;
    if (e.shiftKey) { probe = id === probe ? null : id; trace = []; }
    else {
      selected = id;
      if ($("preset").value.startsWith("single")) {
        // Move the single actuator to the clicked cell, keeping everything else.
        const others = $("preset").value === "single-locked" ? "locked" : "free";
        solver.state.mode.forEach((m, i) => { if (m === "driven" && i !== id) solver.setMode(i, others); });
        solver.setMode(id, "driven");
      }
      trace = [];
    }
    refreshSelection();
  };
  view.onUserPan = () => { $("follow").checked = false; };

  // ---- controls ----------------------------------------------------------
  $("rebuild").addEventListener("click", build);
  $("applyPreset").addEventListener("click", applyPreset);
  $("globalTarget").addEventListener("input", () => {
    const q = num("globalTarget", 45);
    $("globalOut").textContent = `${q.toFixed(1)}°`;
    if (!solver) return;
    solver.state.mode.forEach((m, i) => { if (m === "driven") solver.setTarget(i, q * DEG); });
    refreshSelection();
  });
  $("target").addEventListener("input", () => {
    const q = num("target", 45);
    $("targetOut").textContent = `${q.toFixed(1)}°`;
    if (solver && solver.state.mode[selected] === "driven") solver.setTarget(selected, q * DEG);
  });
  document.querySelectorAll("#modeSeg button").forEach((b) => b.addEventListener("click", () => {
    if (!solver) return;
    solver.setMode(selected, b.dataset.mode);
    refreshSelection();
  }));
  $("anchorXY").addEventListener("click", () => { if (solver) solver.anchor(selected, false); });
  $("anchorXYZ").addEventListener("click", () => { if (solver) solver.anchor(selected, true); });
  $("release").addEventListener("click", () => { if (solver) solver.release(selected); });
  ["solverMode", "substeps", "driveRate", "contacts", "gravity", "stallTorque", "freeFriction"].forEach((id) => $(id).addEventListener("change", syncParams));
  $("anchorClamp").addEventListener("click", () => { if (solver) solver.anchor(selected, true, true); });
  $("cellLoad").addEventListener("change", () => { if (solver) solver.setLoad(selected, num("cellLoad", 0) * 1000); });
  $("exaggerate").addEventListener("input", () => { $("exagOut").textContent = `×${num("exaggerate", 1)}`; });
  $("solveStatics").addEventListener("click", () => {
    if (!solver) return;
    $("forceTag").textContent = "solving…";
    setTimeout(() => {
      const drift = solver.staticForces(400);
      staticsFresh = true;
      $("forceTag").textContent = drift < 1e-4 ? "static" : `static (still sliding ${drift.toExponential(1)} mm)`;
      updateReadouts(true);
    }, 20);
  });
  $("setRef").addEventListener("click", () => { if (solver) { reference = solver.snapshot(); updateReadouts(true); } });
  $("clearTrace").addEventListener("click", () => { trace = []; });
  document.querySelectorAll("[data-view]").forEach((b) => b.addEventListener("click", () => {
    document.querySelectorAll("[data-view]").forEach((o) => o.setAttribute("aria-pressed", String(o === b)));
    view.setView(b.dataset.view);
  }));
  $("fitView").addEventListener("click", () => solver && view.fit(solver));

  function download(name, text, type) {
    const blob = new Blob([text], { type });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = name;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }

  $("exportJson").addEventListener("click", () => {
    if (!solver) return;
    const lat = solver.lattice;
    const { x, y, z, th, anchors } = solver.state;
    const out = {
      schema: "rad-lattice-v3.state.v1",
      lattice: { rows: lat.rows, cols: lat.cols, q0Deg: lat.q0 / DEG, shape: $("shape").value, geometry: lat.geom },
      params: { ...solver.params, driveRateDeg: solver.params.driveRate / DEG },
      summary: A.summary(solver),
      selected, probe,
      cells: A.cellReport(solver).map((c, i) => ({
        ...c, qDeg: c.q / DEG, targetDeg: c.target / DEG, x: x[i], y: y[i], z: z[i],
        lowerRad: th[2 * i], upperRad: th[2 * i + 1], anchor: anchors.get(i) ? { ...anchors.get(i), T: Array.from(anchors.get(i).T) } : null,
        bodies: [2 * i, 2 * i + 1].map((b) => ({
          layer: b & 1 ? "top" : "bottom", center: [solver.state.bx[b], solver.state.by[b], solver.state.bz[b]],
          normal: solver.bodyNormal(b), spinRad: th[b],
        })),
      })),
      centrePins: A.hubReport(solver).map((h) => ({ ...h, tiltDeg: h.tilt / DEG })),
      forces: A.forceReport(solver),
      trace,
    };
    download("rad_lattice_state.json", JSON.stringify(out, null, 2), "application/json");
  });

  $("exportCsv").addEventListener("click", () => {
    if (!solver) return;
    const { x, y, z } = solver.state;
    const lines = ["id,row,col,mode,q_deg,target_deg,dq_from_ref_deg,dilation,x_mm,y_mm,z_mm,tilt_deg,top_bottom_tilt_deg,top_bottom_offset_mm,servo_torque_Nmm,reaction_x_N,reaction_y_N,reaction_z_N"];
    A.cellReport(solver).forEach((c, i) => lines.push([
      i, c.row, c.col, c.mode, (c.q / DEG).toFixed(5), (c.target / DEG).toFixed(5), ((c.q - refQ(i)) / DEG).toFixed(5),
      c.dilation.toFixed(6), x[i].toFixed(5), y[i].toFixed(5), z[i].toFixed(5), (c.tilt / DEG).toFixed(5),
      (c.topBottomTilt / DEG).toFixed(5), c.topBottomOffset.toFixed(6), (c.servoTorque / 1000).toFixed(5),
      ...c.reaction.map((v) => (v / 1000).toFixed(6)),
    ].join(",")));
    download("rad_lattice_cells.csv", lines.join("\n"), "text/csv");
  });

  // ---- readouts ----------------------------------------------------------
  function fmt(v, d = 3) { return Number.isFinite(v) ? v.toFixed(d) : "–"; }
  function flag(id, text, level) { const el = $(id); el.textContent = text; el.className = level || ""; }

  function updateReadouts(full) {
    if (!solver) return;
    const cells = A.cellReport(solver);
    const c = cells[selected];
    $("selQ").textContent = `${fmt(c.q / DEG, 3)}°`;
    $("selErr").textContent = c.mode === "driven" ? `${fmt(c.error / DEG, 3)}°` : "–";
    $("selDil").textContent = fmt(c.dilation, 4);
    $("selZ").textContent = `${fmt(c.z, 2)} mm`;
    $("selTB").textContent = `${fmt(c.topBottomTilt / DEG, 3)}°`;
    $("selTBo").textContent = `${fmt(c.topBottomOffset * 1000, 1)} µm`;
    $("selTorque").textContent = `${fmt(c.servoTorque / 1000, 2)} N·mm`;
    const anchored = solver.state.anchors.get(selected);
    $("selReact").textContent = anchored ? c.reaction.map((v) => (v / 1000).toFixed(3)).join(", ") + " N" : "–";
    $("cellLoad").value = (solver.state.load[selected] / 1000).toString();
    if (full || frameCount % 10 === 0) {
      lastReport = A.summary(solver);
      const r = lastReport;
      $("mEngaged").textContent = `${r.pinsEngaged} / ${r.pinsTotal}`;
      flag("mViol", `${r.maxPinViolation.toExponential(1)} mm`, r.maxPinViolation > 0.01 ? "bad" : r.maxPinViolation > 1e-3 ? "warn" : "");
      flag("mPen", `${r.maxPenetration.toExponential(1)} mm`, r.maxPenetration > 0.01 ? "bad" : r.maxPenetration > 1e-3 ? "warn" : "");
      $("mTouch").textContent = String(r.bodiesTouching);
      flag("mErr", `${fmt(r.maxDriveError / DEG, 3)}°`, r.jammed ? "warn" : "");
      $("mDil").textContent = fmt(r.meanDilation, 4);
      $("mZ").textContent = `${fmt(r.zRange[0], 2)} … ${fmt(r.zRange[1], 2)} mm`;
      $("mTB").textContent = `${fmt(r.maxTopBottomTilt / DEG, 3)}° · ${fmt(r.maxTopBottomOffset * 1000, 1)} µm`;
      const f = A.forceReport(solver);
      $("fWeight").textContent = `${fmt(f.weight - f.appliedLoad, 3)} N`;
      flag("fReact", `${fmt(f.reactionZ, 3)} N`, f.weight > 0 && Math.abs(f.verticalBalance) > 0.05 * f.weight ? "warn" : "");
      $("fPin").textContent = `${fmt(f.maxPinForce, 3)} N`;
      $("fHub").textContent = `${fmt(f.maxHubForce, 3)} N`;
      $("fContact").textContent = `${fmt(f.maxContactForce, 3)} N`;
      $("fServo").textContent = `${fmt(f.maxServoTorque, 2)} N·mm`;
      if (!staticsFresh) $("forceTag").textContent = solver.lastStepAccepted ? "live (exact at rest)" : "live (step rejected)";
      if (reference) {
        lastDie = A.dieOff(solver, reference, selected, 0.02 * DEG);
        lastDie.profile.forEach((p) => (p.maxAbsDq /= DEG));
        $("dieTag").textContent = `reach ${lastDie.radius} · ${lastDie.reached} cells`;
        C.dieOff($("dieChart"), lastDie.profile);
      }
    }
    C.hysteresis($("hystChart"), trace);
    return cells;
  }

  // ---- target shape (inverse design) --------------------------------------
  let shapePlan = null, shapeGen = null, shapeStop = false, shapeResult = null, shapeHistory = [], targetPoints = null;
  function targetSpec() {
    const type = $("tgtType").value;
    const spec = { type, height: num("tgtHeight", -8) };
    if (type === "expression") spec.expression = $("tgtExpr").value;
    if (type === "points") spec.points = targetPoints || [];
    if (type === "design") return designResult ? designResult.target : { type: "flat" };
    return spec;
  }
  function buildShapePlan() {
    const plan = I.makePlan(solver.lattice, {
      target: targetSpec(), boundary: $("tgtBoundary").value, actuators: $("tgtActuators").value,
      others: $("tgtOthers").value, lockAfter: $("tgtLock").checked,
    });
    plan.strategy = $("tgtStrategy").value;
    view.setTargetSurface(plan.h, plan.frame);
    view.showTargetSurface($("tgtShow").checked);
    setPlanFrame(plan);
    $("tgtBase").textContent = `${(plan.qBase / DEG).toFixed(2)}° · λ ${Math.max(...plan.lambda).toFixed(4)}${plan.feasible ? "" : " (beyond travel)"}`;
    $("tgtCounts").textContent = `${plan.anchors.length} / ${plan.actuators.length}`;
    return plan;
  }
  function showShapeError(e) {
    $("tgtErr").textContent = `${e.rms.toFixed(3)} (${e.max.toFixed(3)}) mm`;
    if (e.relative !== undefined) $("tgtRel").textContent = `${(100 * e.relative).toFixed(1)}%`;
  }
  function runShapeChunk(t0) {
    // Advance the shaping generator for ~30 ms per frame.
    while (performance.now() - t0 < 30) {
      const r = shapeGen.next();
      if (r.done) {
        shapeResult = r.value;
        shapeGen = null;
        $("tgtStop").disabled = true; $("tgtRun").disabled = false;
        $("shapeTag").textContent = `done · ${shapeResult.final.rms.toFixed(2)} mm RMS`;
        showShapeError(I.shapeError(solver, shapePlan));
        reference = solver.snapshot();
        refreshSelection();
        return;
      }
      const p = r.value;
      if (p.phase === "settling" || p.phase === "pressing") { if (p.phase === "pressing") $("shapeTag").textContent = "pressing onto mold"; continue; }
      if (p.phase === "jacobian") $("shapeTag").textContent = `iter ${p.iteration + 1}: sensitivity ${p.column + 1}/${p.of}`;
      else {
        $("shapeTag").textContent = p.phase;
        if (p.rms !== undefined) { shapeHistory.push(p.rms); showShapeError({ ...p, relative: p.rms / Math.max(1e-9, I.shapeError(solver, shapePlan).range) }); C.history($("tgtChart"), shapeHistory); }
      }
    }
  }
  $("tgtType").addEventListener("change", () => {
    $("tgtExprRow").hidden = $("tgtType").value !== "expression";
    $("tgtFileRow").hidden = $("tgtType").value !== "points";
  });
  $("tgtFile").addEventListener("change", async () => {
    const f = $("tgtFile").files[0];
    if (!f) return;
    targetPoints = I.parsePoints(await f.text());
    $("shapeTag").textContent = `${targetPoints.length} points loaded`;
  });
  $("tgtShow").addEventListener("change", () => view.showTargetSurface($("tgtShow").checked));
  $("tgtPreview").addEventListener("click", () => {
    if (!solver || shapeGen) return;
    try { shapePlan = buildShapePlan(); showShapeError(I.shapeError(solver, shapePlan)); $("shapeTag").textContent = "preview"; }
    catch (err) { alert(err.message); }
  });
  $("tgtRun").addEventListener("click", () => {
    if (!solver || shapeGen) return;
    try { shapePlan = buildShapePlan(); } catch (err) { alert(err.message); return; }
    if (!(solver.params.gravity > 0) && $("tgtStrategy").value === "freeform") {
      $("shapeTag").textContent = "tip: enable gravity — without loads the sheet only leaves the plane by buckling";
    }
    shapeStop = false; shapeHistory = []; shapeResult = null;
    shapeGen = I.shapeSteps(solver, shapePlan, { iterations: Math.max(0, Math.round(num("tgtIters", 4))), strategy: shapePlan.strategy, shouldStop: () => shapeStop, chunk: 2 });
    $("tgtStop").disabled = false; $("tgtRun").disabled = true;
    $("colorBy").value = "shapeErr";
  });
  $("tgtStop").addEventListener("click", () => { shapeStop = true; $("shapeTag").textContent = "stopping after this iteration…"; });
  $("tgtExport").addEventListener("click", () => {
    if (!shapePlan) return;
    const out = shapeResult ? I.exportPlan(shapeResult) : I.exportPlan({ plan: shapePlan, history: [], initial: null, final: null });
    download("rad_shape_plan.json", JSON.stringify(out, null, 2), "application/json");
  });

  // ---- frame and boundary supports ---------------------------------------
  // With a shape plan, the frame sits below the lowest anchor of the plan;
  // otherwise it is set up the first time cells are anchored by hand.
  let frameAuto = true;
  function setPlanFrame(plan) {
    const fp = D.framePlan(solver.lattice, plan);
    view.setFrame({ baseZ: fp.baseZ, plate: fp.plate, frame: plan.frame, margin: solver.geom.siteRadius, railMax: 2.6 * solver.lattice.pitch0 });
    view.showFrame($("showFrame").checked);
    frameAuto = false;
  }
  function autoFrame() {
    if (!frameAuto || !solver || !solver.state.anchors.size) return;
    let zlo = Infinity;
    solver.state.anchors.forEach((_, i) => { zlo = Math.min(zlo, solver.state.z[i]); });
    const t = solver.geom.thickness;
    view.setFrame({ baseZ: zlo - t - Math.max(15, 3 * t), plate: 0.6 * t + 4, frame: I.latticeFrame(solver.lattice), margin: solver.geom.siteRadius, railMax: 2.6 * solver.lattice.pitch0 });
    view.showFrame($("showFrame").checked);
    frameAuto = false;
  }
  $("showFrame").addEventListener("change", () => view.showFrame($("showFrame").checked));

  // ---- design from a molding surface -------------------------------------
  let designMap = null, designResult = null;
  for (const [key, p] of Object.entries(D.PRODUCTS)) {
    const o = document.createElement("option");
    o.value = key; o.textContent = p.name;
    $("dsgProduct").appendChild(o);
  }
  function designSourceChanged() {
    const src = $("dsgSource").value;
    $("dsgProductRow").hidden = src !== "product";
    $("dsgFileRow").hidden = src === "product";
    $("dsgFileOpts").hidden = src === "product";
    $("dsgSideRow").hidden = src !== "mesh";
    $("dsgNote").textContent = src === "product" ? D.PRODUCTS[$("dsgProduct").value].note
      : src === "points" ? "Rows of x, y, z (comma, tab or space separated). The footprint is aligned to its long axis and resampled to a grid."
        : "The mesh is viewed along the up axis and its top (or bottom) face becomes the molding surface.";
    designMap = null;
  }
  $("dsgSource").addEventListener("change", designSourceChanged);
  $("dsgProduct").addEventListener("change", designSourceChanged);
  ["dsgFile", "dsgUnits", "dsgUp", "dsgSide"].forEach((id) => $(id).addEventListener("change", () => { designMap = null; }));
  designSourceChanged();

  async function loadDesignMap() {
    const src = $("dsgSource").value;
    if (src === "product") return D.productMap($("dsgProduct").value);
    const f = $("dsgFile").files[0];
    if (!f) throw new Error("Choose a file first.");
    const scale = Number($("dsgUnits").value) || 1, up = $("dsgUp").value;
    let hm;
    if (src === "points") {
      const pts = D.parseXYZ(await f.text()).map((p) => D.orient(p, up, scale));
      hm = D.pointsToMap(pts);
    } else {
      const tris = /\.obj$/i.test(f.name) ? D.parseOBJ(await f.text()) : D.parseSTL(await f.arrayBuffer());
      hm = D.meshToMap(tris, { up, scale, side: $("dsgSide").value });
    }
    hm.source = f.name;
    return hm;
  }
  const mm = (v, d = 1) => (Number.isFinite(v) ? `${v.toFixed(d)} mm` : "flat");
  function showDesign(r) {
    const a = r.analysis, x = r.recommendation;
    $("dsgSize").textContent = `${a.W.toFixed(0)} × ${a.D.toFixed(0)} × ${a.depth.toFixed(1)} mm`;
    $("dsgRadius").textContent = `${mm(a.r95, 0)} / ${mm(a.rMin, 0)}`;
    $("dsgSlope").textContent = `${a.slopeMaxDeg.toFixed(1)}°`;
    $("dsgStretch").textContent = `${((a.lambdaMax - 1) * 100).toFixed(1)}% (cells give ${((x.dilation.travel - 1) * 100).toFixed(0)}%)`;
    $("dsgStretch").className = x.dilation.feasible ? "" : "bad";
    $("dsgKind").textContent = a.doublyCurved ? `doubly curved (K ${a.gaussMin.toExponential(1)} … ${a.gaussMax.toExponential(1)} mm⁻²)` : "singly curved (developable)";
    $("dsgCell").textContent = `${x.siteRadius.toFixed(1)} mm / ${x.pitch.toFixed(1)} mm`;
    $("dsgLimit").textContent = x.limitedBy;
    $("dsgT").textContent = `${x.thickness.toFixed(1)} mm`;
    $("dsgPin").textContent = `${x.pinDiameter.toFixed(2)} / ${x.holeDiameter.toFixed(2)} mm`;
    $("dsgB").textContent = `${x.backlash.toFixed(2)} mm (${x.angularBacklashDeg.toFixed(2)}° per pin)`;
    $("dsgE").textContent = `${x.axialPlay.toFixed(2)} mm`;
    $("dsgTilt").textContent = `${x.tiltNeededDeg.toFixed(1)}° / ${x.tiltCapDeg.toFixed(1)}° (peak ${x.tiltPeakDeg.toFixed(1)}°)`;
    $("dsgTilt").className = x.tiltPeakDeg > x.tiltCapDeg ? "warn" : "";
    $("dsgChord").textContent = `${x.chordErrorMm.toFixed(2)} mm`;
    $("dsgChord").className = x.chordErrorMm > 1.01 * x.limits.tolerance ? "warn" : "";
    $("dsgGrid").textContent = `${x.rows} × ${x.cols} = ${x.cells} cells · ${x.pins} pins`;
    $("dsgAct").textContent = x.actuatorSpacing > 1 ? `${x.actuators} (every ${x.actuatorSpacing}${x.actuatorSpacing === 2 ? "nd" : "rd"} interior cell)` : `${x.actuators} (all interior cells)`;
    $("dsgFrame").textContent = `${x.anchors}`;
    $("dsgSpread").textContent = `${x.dilation.angleSpreadDeg.toFixed(1)}°`;
    const ul = $("dsgNotes");
    ul.textContent = "";
    for (const [txt, cls] of [...x.warnings.map((w) => [w, "warn"]), ...x.notes.map((nt) => [nt, ""])]) {
      const li = document.createElement("li");
      li.textContent = txt; li.className = cls;
      ul.appendChild(li);
    }
  }
  $("dsgAnalyze").addEventListener("click", async () => {
    $("dsgTag").textContent = "analyzing…";
    try {
      designMap = await loadDesignMap();
      designResult = D.designFromMap(designMap, {
        tolerance: Math.max(0.05, num("dsgTol", 1)), maxCells: Math.max(4, Math.min(30, Math.round(num("dsgMaxCells", 30)))),
        minSiteRadius: Math.max(4, num("dsgMinR", 8)), minBacklash: Math.max(0.02, num("dsgMinB", 0.1)),
      });
      showDesign(designResult);
      $("dsgTag").textContent = designMap.source || "analyzed";
      $("dsgApply").disabled = false; $("dsgExport").disabled = false;
      const opt = $("tgtType").querySelector('option[value="design"]');
      opt.disabled = false;
    } catch (err) {
      $("dsgTag").textContent = "could not read the surface";
      alert(err.message || String(err));
    }
  });
  $("dsgApply").addEventListener("click", () => {
    if (!designResult) return;
    const x = designResult.recommendation;
    const set = (id, v) => { $(id).value = String(v); };
    set("rows", x.rows); set("cols", x.cols);
    set("cellR", x.siteRadius.toFixed(2)); set("plateT", x.thickness.toFixed(2));
    set("pinD", x.pinDiameter.toFixed(2)); set("holeD", x.holeDiameter.toFixed(2)); $("hubPinD").value = "";
    set("axialPlay", x.axialPlay.toFixed(2)); set("q0", 45); set("shape", "rect");
    build();
    set("tgtType", "design");
    $("tgtType").dispatchEvent(new Event("change"));
    set("tgtBoundary", x.boundary);
    set("tgtActuators", x.actuatorSpacing > 1 ? `grid:${x.actuatorSpacing}` : "all");
    set("tgtStrategy", x.strategy);
    set("tgtOthers", "free");
    try {
      shapePlan = buildShapePlan();
      showShapeError(I.shapeError(solver, shapePlan));
      $("shapeTag").textContent = "design loaded: press Shape lattice";
    } catch (err) { alert(err.message); }
    view.fit(solver);
    document.querySelector('.tabs [data-tab="shape"]').click();
  });
  $("dsgExport").addEventListener("click", () => {
    if (!designResult) return;
    const { analysis, recommendation, zOffset, heightmap } = designResult;
    const out = {
      schema: "rad-design.v1", source: heightmap.source, analysis, recommendation, zOffsetMm: zOffset,
      frame: shapePlan && $("tgtType").value === "design" ? D.framePlan(solver.lattice, shapePlan) : null,
      target: designResult.target,
    };
    download("rad_design.json", JSON.stringify(out, null, 2), "application/json");
  });

  // ---- main loop ---------------------------------------------------------
  // Experiment field view: the paper model's alpha/height grid replaces the lattice.
  let experimentMode = false;
  function setExperimentMode(on, field) {
    experimentMode = !!on;
    view.setLatticeVisible(!experimentMode);
    view.setField(experimentMode ? field : null, { exaggerate: num("exaggerate", 1) });
    if (!experimentMode && solver) view.fit(solver);
    $("legend").hidden = experimentMode;
  }

  function tick(now) {
    requestAnimationFrame(tick);
    if (experimentMode) { view.render(); return; }
    if (!solver) return;
    const dt = Math.min(0.05, (now - lastTime) / 1000);
    lastTime = now;
    if ($("animate").checked && solver.state.mode[selected] === "driven") {
      const lo = num("sweepMin", 35), hi = num("sweepMax", 58);
      sweepPhase = (sweepPhase + dt / 8) % 1; // 8 s per cycle
      const tri = sweepPhase < 0.5 ? sweepPhase * 2 : 2 - sweepPhase * 2;
      const q = lo + (hi - lo) * tri;
      solver.setTarget(selected, q * DEG);
      $("target").value = q.toFixed(1);
      $("targetOut").textContent = `${q.toFixed(1)}°`;
    }
    const t0 = performance.now();
    autoFrame();
    if (shapeGen) runShapeChunk(t0);
    else if (!$("paused").checked) { solver.step(1 / 60); staticsFresh = false; }
    const ms = performance.now() - t0;
    msAvg = msAvg ? msAvg * 0.9 + ms * 0.1 : ms;
    frameCount += 1;

    lastPins = A.pinReport(solver);
    const cells = updateReadouts(false);
    if (probe !== null) {
      const pt = [solver.cellQ(selected) / DEG, solver.cellQ(probe) / DEG];
      const last = trace[trace.length - 1];
      if (!last || Math.abs(last[0] - pt[0]) > 0.01 || Math.abs(last[1] - pt[1]) > 0.01) trace.push(pt);
      if (trace.length > 4000) trace.shift();
    }
    if ($("follow").checked) {
      const { x, y } = solver.state;
      let mx = 0, my = 0;
      for (let i = 0; i < x.length; i += 1) { mx += x[i]; my += y[i]; }
      view.setTarget(mx / x.length, my / x.length);
    }
    view.update(solver, {
      colors: cellColors(cells),
      pins: lastPins,
      showPins: $("showPins").checked,
      contacts: $("showContacts").checked ? solver.contactPoints(1e-3) : [],
      showContacts: $("showContacts").checked,
      selected, probe,
      exaggerate: num("exaggerate", 1),
    });
    if (shapePlan) {
      let zm = 0;
      for (let i = 0; i < solver.state.z.length; i += 1) zm += solver.state.z[i] / solver.state.z.length;
      view.updateTargetExaggeration(num("exaggerate", 1), zm);
    }
    view.render();
    const stall = solver.stalledCount ? `  ·  servo stalled (${solver.stallKind})` : "";
    if (msAvg > 120 && Number($("substeps").value) > 1) { $("substeps").value = String(Math.max(1, Number($("substeps").value) - 1)); syncParams(); }
    $("perfLine").textContent = `${solver.lattice.cells.length} cells · ${msAvg.toFixed(1)} ms/frame\n`
      + `residual ${solver.projectionResidual.toExponential(1)} mm${stall}`;
  }

  window.addEventListener("resize", () => view.resize());
  build();
  requestAnimationFrame(tick);
  window.RADApp = { get solver() { return solver; }, build, applyPreset, select: (i) => { selected = i; refreshSelection(); }, setExperimentMode, view };
})();
