// Inverse design: approximate a target 3D surface with the backlash lattice
// through boundary conditions (anchored cells raised or lowered to the target),
// selective cell dilation (a chosen set of actuated cells), backlash
// propagation to the remaining free cells, and dilation locks.
//
// 1. Frame. Targets are given in a lattice-aligned frame: u along the
//    columns, v along the rows, origin at the lattice centre, in mm. The
//    normalised coordinates (un, vn) run from -1 to 1 across the footprint.
// 2. Initial plan (geometry). A flat sheet covers a surface z = h(u, v) only
//    if it stretches by the area ratio sqrt(1 + |grad h|^2). RAD cells dilate
//    isotropically (a conformal map, as in the RLABS paper), so each cell takes
//    the linear dilation lambda = (1 + |grad h|^2)^(1/4). A base angle q_base
//    is chosen so that the largest lambda is still reachable, and each cell's
//    angle follows from the exact pair-closure pitch: pitch(q) = lambda pitch(q_base).
//    Boundary cells are anchored in XYZ and moved to the target height; the
//    extra interior length then has to leave the plane.
// 3. Closed-loop refinement. The actuated cells' targets are corrected by
//    damped Gauss-Newton (Levenberg-Marquardt) on the measured height error,
//    with a finite-difference Jacobian taken on the live backlash model, so
//    dead zones, propagation and buckling are all in the loop. This is the
//    simulator counterpart of the RLABS gradient-descent correction of
//    locking angles.
// 4. Locking. Optionally every cell is then dilation-locked at its reached
//    angle, so the shape is held by locks instead of servos.
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});
  const node = typeof module !== "undefined" && module.exports;
  const L = node ? require("./lattice.js") : RAD.lattice;

  const DEG = Math.PI / 180;

  // ---- frame ------------------------------------------------------------------
  function latticeFrame(lattice) {
    const cells = lattice.cells;
    let ox = 0, oy = 0;
    for (const c of cells) { ox += c.init.x / cells.length; oy += c.init.y / cells.length; }
    const step = L.pairClosure(lattice.q0, lattice.geom).center;
    const l = Math.hypot(step[0], step[1]);
    const eu = [step[0] / l, step[1] / l], ev = [-eu[1], eu[0]];
    let U = 0, V = 0;
    for (const c of cells) {
      U = Math.max(U, Math.abs((c.init.x - ox) * eu[0] + (c.init.y - oy) * eu[1]));
      V = Math.max(V, Math.abs((c.init.x - ox) * ev[0] + (c.init.y - oy) * ev[1]));
    }
    const pad = 0.5 * l; // half a cell beyond the outermost centres
    return {
      origin: [ox, oy], eu, ev, halfU: U + pad, halfV: V + pad,
      toLocal(x, y) { const dx = x - ox, dy = y - oy; return [dx * eu[0] + dy * eu[1], dx * ev[0] + dy * ev[1]]; },
      toWorld(u, v) { return [ox + u * eu[0] + v * ev[0], oy + u * eu[1] + v * ev[1]]; },
    };
  }

  // ---- targets ------------------------------------------------------------------
  // spec: { type, height, sigma, waves, expression, points }
  // returns h(u_mm, v_mm) -> z_mm in the lattice frame.
  function makeTarget(spec, frame) {
    const H = Number(spec.height ?? 10);
    const nu = (u) => (frame.halfU > 0 ? u / frame.halfU : 0);
    const nv = (v) => (frame.halfV > 0 ? v / frame.halfV : 0);
    switch (spec.type || "dome") {
      case "flat": return () => 0;
      case "dome": return (u, v) => H * Math.max(0, 1 - nu(u) ** 2) * Math.max(0, 1 - nv(v) ** 2);
      case "cylinder": return (u) => H * Math.max(0, 1 - nu(u) ** 2);
      case "saddle": return (u, v) => H * (nu(u) ** 2 - nv(v) ** 2);
      case "bump": {
        const s = Number(spec.sigma ?? 0.35);
        return (u, v) => H * Math.exp(-(nu(u) ** 2 + nv(v) ** 2) / (2 * s * s));
      }
      case "wave": {
        const k = Number(spec.waves ?? 1);
        return (u) => H * Math.sin(Math.PI * k * nu(u));
      }
      case "expression": {
        // Evaluated with Math in scope: un, vn normalised (-1..1), u, v in mm, H.
        const fn = new Function("un", "vn", "u", "v", "H", `with (Math) { return (${spec.expression || "0"}); }`);
        return (u, v) => { const z = Number(fn(nu(u), nv(v), u, v, H)); return Number.isFinite(z) ? z : 0; };
      }
      case "points": {
        // Inverse-distance-weighted surface through [u, v, z] samples (mm).
        const pts = (spec.points || []).filter((p) => p.every(Number.isFinite));
        if (!pts.length) return () => 0;
        return (u, v) => {
          let wsum = 0, zsum = 0;
          for (const [pu, pv, pz] of pts) {
            const d2 = (u - pu) ** 2 + (v - pv) ** 2;
            if (d2 < 1e-12) return pz;
            const w = 1 / (d2 * d2);
            wsum += w; zsum += w * pz;
          }
          return zsum / wsum;
        };
      }
      case "heightmap": {
        // Regular grid { nx, ny, x0, y0, dx, dy, z[j * nx + i] } in mm, u = x,
        // v = y; bilinear inside, edge values held outside.
        const m = spec.heightmap;
        if (!m || !(m.nx >= 2) || !(m.ny >= 2) || m.z.length !== m.nx * m.ny) throw new RangeError("Bad height map");
        return (u, v) => {
          const fx = Math.max(0, Math.min(m.nx - 1, (u - m.x0) / m.dx)), fy = Math.max(0, Math.min(m.ny - 1, (v - m.y0) / m.dy));
          const i = Math.min(m.nx - 2, Math.floor(fx)), j = Math.min(m.ny - 2, Math.floor(fy)), a = fx - i, b = fy - j, z = m.z, n = m.nx;
          return (1 - a) * (1 - b) * z[j * n + i] + a * (1 - b) * z[j * n + i + 1] + (1 - a) * b * z[(j + 1) * n + i] + a * b * z[(j + 1) * n + i + 1];
        };
      }
      default: throw new RangeError(`Unknown target type ${spec.type}`);
    }
  }

  // "x,y,z" (or tab/space separated) lines in the lattice frame, mm.
  function parsePoints(text) {
    return String(text).split(/\r?\n/).map((l) => l.trim()).filter((l) => l && !/^[#a-z]/i.test(l))
      .map((l) => l.split(/[\s,;]+/).slice(0, 3).map(Number)).filter((p) => p.length === 3 && p.every(Number.isFinite));
  }

  function gradient(h, u, v, e = 0.5) {
    return [(h(u + e, v) - h(u - e, v)) / (2 * e), (h(u, v + e) - h(u, v - e)) / (2 * e)];
  }

  // ---- pitch <-> angle ----------------------------------------------------------
  function pitchOf(q, geom) { const c = L.pairClosure(q, geom); return c ? Math.hypot(c.center[0], c.center[1]) : NaN; }
  function angleOfPitch(p, geom, lo = 26 * DEG, hi = 64 * DEG) {
    let a = lo, b = hi;
    const pa = pitchOf(a, geom), pb = pitchOf(b, geom);
    if (p <= pa) return a;
    if (p >= pb) return b;
    for (let k = 0; k < 60; k += 1) { const m = 0.5 * (a + b); if (pitchOf(m, geom) < p) a = m; else b = m; }
    return 0.5 * (a + b);
  }

  // ---- plan ---------------------------------------------------------------------
  function boundaryCells(lattice, kind) {
    const has = (r, c) => lattice.index.has(`${r},${c}`);
    const isEdge = (c) => !has(c.row - 1, c.col) || !has(c.row + 1, c.col) || !has(c.row, c.col - 1) || !has(c.row, c.col + 1);
    const cells = lattice.cells;
    if (kind === "none") return [];
    if (kind === "corners") {
      const pick = new Set();
      const ext = (f) => cells.reduce((b, c) => (f(c) > f(b) ? c : b), cells[0]).id;
      pick.add(ext((c) => -c.row - c.col)); pick.add(ext((c) => -c.row + c.col));
      pick.add(ext((c) => c.row - c.col)); pick.add(ext((c) => c.row + c.col));
      return [...pick];
    }
    if (kind === "ends") { // first and last column (two opposite edges)
      const minC = Math.min(...cells.map((c) => c.col)), maxC = Math.max(...cells.map((c) => c.col));
      return cells.filter((c) => c.col === minC || c.col === maxC).map((c) => c.id);
    }
    return cells.filter(isEdge).map((c) => c.id); // perimeter
  }

  function chooseActuators(lattice, anchored, spec) {
    const free = lattice.cells.filter((c) => !anchored.has(c.id));
    if (!spec || spec === "all") return free.map((c) => c.id);
    const m = /^grid:(\d+)$/.exec(spec);
    if (m) {
      const s = Math.max(1, Number(m[1]));
      const r0 = Math.min(...free.map((c) => c.row)), c0 = Math.min(...free.map((c) => c.col));
      const off = Math.floor((s - 1) / 2);
      const picked = free.filter((c) => (c.row - r0) % s === off % s && (c.col - c0) % s === off % s).map((c) => c.id);
      return picked.length ? picked : free.map((c) => c.id);
    }
    throw new RangeError(`Unknown actuator selection ${spec}`);
  }

  // options: { target spec, boundary: perimeter|corners|ends|none, actuators:
  //   all|grid:N, others: free|locked, lockAfter, qMax (deg), qMin (deg) }
  function makePlan(lattice, options = {}) {
    const frame = latticeFrame(lattice);
    const h = makeTarget(options.target || { type: "dome", height: 10 }, frame);
    const geom = lattice.geom;
    const local = lattice.cells.map((c) => frame.toLocal(c.init.x, c.init.y));
    const lambda = local.map(([u, v]) => { const [gu, gv] = gradient(h, u, v); return Math.pow(1 + gu * gu + gv * gv, 0.25); });
    const lamMax = Math.max(1, ...lambda);
    const qHi = (options.qMax ?? 62) * DEG, qLo = (options.qMin ?? 28) * DEG;
    const qBase = Math.max(qLo, Math.min(lattice.q0, angleOfPitch(pitchOf(qHi, geom) / lamMax, geom)));
    const pBase = pitchOf(qBase, geom);
    const qCell = lambda.map((lam) => Math.min(qHi, angleOfPitch(pBase * lam, geom)));
    const anchored = new Set(boundaryCells(lattice, options.boundary || "perimeter"));
    const actuators = chooseActuators(lattice, anchored, options.actuators || "all");
    return {
      schema: "rad-lattice-v3.shape-plan.v1",
      target: options.target || { type: "dome", height: 10 },
      boundary: options.boundary || "perimeter",
      others: options.others || "free",
      lockAfter: options.lockAfter ?? true,
      qBase,
      anchors: [...anchored].map((i) => ({ cell: i, z: h(...local[i]) })),
      actuators: actuators.map((i) => ({ cell: i, q: qCell[i] })),
      lambda, qCell, frame, h,
      feasible: lamMax <= pitchOf(qHi, geom) / pitchOf(qLo, geom),
    };
  }

  // ---- measurement -----------------------------------------------------------------
  // Height error of every cell against the target at the cell's current
  // in-plane position (cells move in-plane as they dilate).
  function shapeError(solver, plan) {
    const { x, y, z } = solver.state;
    const anchored = new Set(plan.anchors.map((a) => a.cell));
    const err = new Float64Array(x.length);
    let ss = 0, max = 0, count = 0;
    for (let i = 0; i < x.length; i += 1) {
      const [u, v] = plan.frame.toLocal(x[i], y[i]);
      err[i] = z[i] - plan.h(u, v);
      if (anchored.has(i)) continue;
      ss += err[i] * err[i]; max = Math.max(max, Math.abs(err[i])); count += 1;
    }
    let lo = Infinity, hi = -Infinity;
    for (let i = 0; i < x.length; i += 1) { const [u, v] = plan.frame.toLocal(x[i], y[i]); const t = plan.h(u, v); lo = Math.min(lo, t); hi = Math.max(hi, t); }
    const rms = Math.sqrt(ss / Math.max(1, count));
    return { err, rms, max, range: hi - lo, relative: hi - lo > 1e-9 ? rms / (hi - lo) : 0 };
  }

  // ---- execution ---------------------------------------------------------------------
  // Generator: yields { phase, ... } progress records; returns the result.
  // The solver is driven in place (it ends in the shaped state).
  //
  // Strategies
  //   "freeform": boundary heights + selective dilation; the sheet leaves the
  //     plane through its loads (gravity), the buckling of blocked expansion,
  //     and the backlash slack. Without gravity a sheet only leaves the plane
  //     when dilation forces it to.
  //   "mold": press the sheet onto the target (a conformal mold, as in the
  //     RLABS molding demonstrations), lock every cell at the angle it reached,
  //     release the mold, let the sheet spring back under its loads, then
  //     correct the actuated cells' angles in closed loop.
  function* shapeSteps(solver, plan, opt = {}) {
    const n = solver.lattice.cells.length;
    // Shapes are matched to ~0.01 mm, so "settled" means moving < 2 um per substep.
    const settleSteps = opt.settleSteps ?? 400, settleTol = opt.settleTol ?? 2e-3;
    // Settle in chunks so a caller (the browser) gets control every few
    // substeps; a small chunk keeps a page responsive on large or bent
    // sheets. At least 2: solver.settle(k) can only report convergence
    // (by returning fewer than k substeps) when k >= 2.
    const chunk = Math.max(2, opt.chunk ?? 8);
    function* settle(k = settleSteps) {
      for (let done = 0; done < k;) {
        const r = solver.settle(Math.min(chunk, k - done), settleTol);
        done += r;
        if (r < Math.min(chunk, k - done + r)) return;
        yield { phase: "settling" };
      }
    }
    const strategy = opt.strategy || plan.strategy || "freeform";
    plan.strategy = strategy;
    const heights = () => {
      const out = new Float64Array(n);
      for (let i = 0; i < n; i += 1) { const [u, v] = plan.frame.toLocal(solver.state.x[i], solver.state.y[i]); out[i] = plan.h(u, v); }
      return out;
    };
    // 1. contract/expand everything to the base angle
    solver.clearAnchors();
    solver.setAllModes("driven");
    solver.setAllTargets(plan.qBase);
    yield* settle();
    yield { phase: "base", q: plan.qBase };
    // 2. boundary conditions: anchor and move to the target heights
    for (const a of plan.anchors) {
      solver.anchor(a.cell, true);
      solver.setAnchorGoal(a.cell, { z: a.z - 0.5 * solver.geom.thickness }); // bottom plate sits t/2 below the cell
    }
    const act = new Set(plan.actuators.map((a) => a.cell));
    if (strategy === "mold") {
      // 3m. press onto the target while the anchors move, cells free to adapt
      for (let i = 0; i < n; i += 1) solver.setMode(i, "free");
      const press = opt.moldSteps ?? 200;
      for (let k = 0; k < press; k += 1) {
        solver.pressHeights(heights()); solver.substep(1 / 240);
        if ((k + 1) % chunk === 0) yield { phase: "pressing" };
      }
      yield* settle(200);
      const pressed = shapeError(solver, plan);
      yield { phase: "pressed", rms: pressed.rms, max: pressed.max };
      // lock what the mold produced; actuated cells keep servo control
      for (let i = 0; i < n; i += 1) solver.setMode(i, act.has(i) ? "driven" : "locked");
      for (const a of plan.actuators) a.q = solver.cellQ(a.cell);
      yield* settle(); // mold released: spring-back under the loads
    } else {
      // 3f. selective dilation; the rest free (backlash propagation) or locked
      for (let i = 0; i < n; i += 1) if (!act.has(i)) solver.setMode(i, plan.others === "locked" ? "locked" : "free");
      for (const a of plan.actuators) { solver.setMode(a.cell, "driven"); solver.setTarget(a.cell, a.q); }
      yield* settle();
    }
    const e0 = shapeError(solver, plan);
    yield { phase: "initial", rms: e0.rms, max: e0.max };
    // 4. closed-loop refinement of the actuated targets (Levenberg-Marquardt,
    //    finite-difference Jacobian on the backlash model)
    const history = [e0.rms];
    const iters = opt.iterations ?? 6, delta = (opt.fdStep ?? 1.0) * DEG, maxStep = (opt.maxStep ?? 4) * DEG;
    const fdSettle = opt.fdSettle ?? 80;
    const qmin = solver.params.qMin + 1 * DEG, qmax = solver.params.qMax - 1 * DEG;
    let mu = opt.damping ?? 1e-2;
    const anchoredSet = new Set(plan.anchors.map((a) => a.cell));
    const free = [];
    for (let i = 0; i < n; i += 1) if (!anchoredSet.has(i)) free.push(i);
    let current = e0;
    for (let it = 0; it < iters && plan.actuators.length; it += 1) {
      if (opt.shouldStop && opt.shouldStop()) break;
      const base = solver.snapshot();
      const r0 = free.map((i) => current.err[i]);
      const k = plan.actuators.length;
      const J = free.map(() => new Float64Array(k));
      for (let j = 0; j < k; j += 1) {
        solver.restore(base);
        const a = plan.actuators[j];
        const sgn = a.q + delta <= qmax ? 1 : -1; // step away from the nearer travel limit
        solver.setTarget(a.cell, a.q + sgn * delta);
        yield* settle(fdSettle);
        const e = shapeError(solver, plan);
        free.forEach((i, r) => { J[r][j] = (e.err[i] - r0[r]) / (sgn * delta); });
        yield { phase: "jacobian", iteration: it, column: j, of: k };
      }
      let accepted = false;
      for (let tries = 0; tries < (opt.lmTries ?? 2) && !accepted; tries += 1) {
        const A = Array.from({ length: k }, () => new Float64Array(k)), g = new Float64Array(k);
        for (let r = 0; r < free.length; r += 1) {
          for (let a = 0; a < k; a += 1) {
            g[a] += J[r][a] * r0[r];
            for (let b = 0; b < k; b += 1) A[a][b] += J[r][a] * J[r][b];
          }
        }
        let trace = 0;
        for (let a = 0; a < k; a += 1) trace += A[a][a];
        for (let a = 0; a < k; a += 1) A[a][a] += mu * (A[a][a] + trace / k) + 1e-12;
        const dq = solveSPD(A, g.map((v) => -v));
        let big = 0;
        for (const v of dq) big = Math.max(big, Math.abs(v));
        const sc = big > maxStep ? maxStep / big : 1;
        solver.restore(base);
        const trial = plan.actuators.map((a, j) => Math.max(qmin, Math.min(qmax, a.q + sc * dq[j])));
        trial.forEach((q, j) => solver.setTarget(plan.actuators[j].cell, q));
        yield* settle();
        const e = shapeError(solver, plan);
        if (e.rms < current.rms - 1e-6) {
          plan.actuators.forEach((a, j) => { a.q = trial[j]; });
          current = e; accepted = true; mu = Math.max(1e-6, mu / 3);
        } else mu *= 4;
      }
      if (!accepted) solver.restore(base);
      history.push(current.rms);
      yield { phase: "iteration", iteration: it, rms: current.rms, max: current.max, accepted };
      if (!accepted) break;
    }
    // 5. lock the reached shape
    let locked = null;
    if (plan.lockAfter) {
      for (let i = 0; i < n; i += 1) solver.setMode(i, "locked");
      yield* settle();
      locked = shapeError(solver, plan);
      yield { phase: "locked", rms: locked.rms, max: locked.max };
    }
    const final = locked || current;
    return {
      plan, history, initial: { rms: e0.rms, max: e0.max }, final: { rms: final.rms, max: final.max, relative: final.relative, range: final.range },
      err: final.err,
    };
  }

  function runToEnd(gen, onProgress) {
    for (;;) {
      const r = gen.next();
      if (r.done) return r.value;
      if (onProgress) onProgress(r.value);
    }
  }

  function shapeLattice(solver, plan, opt, onProgress) { return runToEnd(shapeSteps(solver, plan, opt), onProgress); }

  // Small dense SPD solve (Cholesky).
  function solveSPD(A, b) {
    const n = b.length, Lm = A.map((r) => Float64Array.from(r));
    for (let j = 0; j < n; j += 1) {
      let d = Lm[j][j];
      for (let k = 0; k < j; k += 1) d -= Lm[j][k] * Lm[j][k];
      d = Math.sqrt(Math.max(d, 1e-18));
      Lm[j][j] = d;
      for (let i = j + 1; i < n; i += 1) {
        let s = Lm[i][j];
        for (let k = 0; k < j; k += 1) s -= Lm[i][k] * Lm[j][k];
        Lm[i][j] = s / d;
      }
    }
    const y = new Float64Array(n);
    for (let i = 0; i < n; i += 1) { let s = b[i]; for (let k = 0; k < i; k += 1) s -= Lm[i][k] * y[k]; y[i] = s / Lm[i][i]; }
    const x = new Float64Array(n);
    for (let i = n - 1; i >= 0; i -= 1) { let s = y[i]; for (let k = i + 1; k < n; k += 1) s -= Lm[k][i] * x[k]; x[i] = s / Lm[i][i]; }
    return x;
  }

  // JSON-safe summary of a plan and result.
  function exportPlan(result) {
    const p = result.plan;
    return {
      schema: p.schema, target: p.target, strategy: p.strategy, boundary: p.boundary, others: p.others, lockAfter: p.lockAfter,
      qBaseDeg: p.qBase / DEG,
      anchors: p.anchors.map((a) => ({ cell: a.cell, zMm: a.z })),
      actuators: p.actuators.map((a) => ({ cell: a.cell, qDeg: a.q / DEG })),
      frame: { origin: p.frame.origin, eu: p.frame.eu, ev: p.frame.ev, halfU: p.frame.halfU, halfV: p.frame.halfV },
      history: result.history, initial: result.initial, final: result.final,
    };
  }

  RAD.inverse = { latticeFrame, makeTarget, parsePoints, pitchOf, angleOfPitch, makePlan, shapeError, shapeSteps, shapeLattice, runToEnd, exportPlan, solveSPD };
  if (node) module.exports = RAD.inverse;
})(typeof window === "undefined" ? globalThis : window);
