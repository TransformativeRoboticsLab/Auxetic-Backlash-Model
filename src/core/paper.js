// Experiments of "Reconfigurable Auxetic Devices (RADs): Engineered Backlash
// as a Source of Compliance in Soft Robotic Surfaces" (RoboSoft 2027 draft),
// reproduced with the paper's reduced-order model:
//
//   Eq. 1  DO = dTheta0 / dPhi                      die-off distance (cells)
//   Eq. 2  x = L sin(dTheta)                        gap displacement
//   Eq. 3  f(x) = max(0, x - b) + min(x + b, 0)     dead-band (ReLU) coupling
//   Eq. 4  theta[deg] = 150 - 70 alpha, alpha in [1, 2]
//   Eq. 5  theta_i = theta_{i+1} +/- dPhi           adjacent commanded cells
//   with dPhi = arcsin(b / L).
//
// Grid model: commanded (servo / lock) cells hold their theta; a passive cell
// moves only as far as the dead band forces it, i.e. every neighbour pair
// satisfies |theta_i - theta_j| <= dPhi (Eq. 3 transmits nothing inside the
// band), starting from the previous state (quasi-static, path dependent).
//
// Height model (the paper's boundary condition at the lattice sides): along
// a strip of cells whose ends are held by the frame at the reference pitch,
// a cell of pitch p(alpha) = L sqrt(alpha) longer than the reference pitch
// p_ref must tilt by acos(p_ref / p); each contiguous run of tilted cells rises
// and then falls back to the frame. The inverse sets alpha* = alpha_ref (1 + m^2)
// from the target slope m of every cell (alpha is an area ratio, so the
// linear stretch is sqrt(alpha)).
//
// Where the paper does not state a value, the assumption is named in the
// experiment's notes (and exposed as a parameter).
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});
  const node = typeof module !== "undefined" && module.exports;
  const G = node ? require("./geometry.js") : RAD.geometry;
  const P = node ? require("./plot.js") : RAD.plot;

  const DEG = Math.PI / 180;
  const PROTOTYPE = Object.freeze({ L: 35, bL: 0.1, dTheta0: 40, thickness: 5, pinDiameter: 3, poisson: -0.4, tolerance: 0.1, thetaNoise: 1.5 });

  // ---- Eqns. 1-5 --------------------------------------------------------------
  const deadBand = (bL) => Math.asin(Math.min(1, Math.max(0, bL))) / DEG; // deg
  const dieOff = (dTheta0, dPhi) => (dPhi > 0 ? Math.max(0, Math.ceil(dTheta0 / dPhi - 1e-9)) : Infinity);
  const gapDisplacement = (L, dTheta) => L * Math.sin(dTheta * DEG);
  const relu = (x, b) => Math.max(0, x - b) + Math.min(x + b, 0);
  const thetaOfAlpha = (a) => 150 - 70 * a;
  const alphaOfTheta = (t) => (150 - t) / 70;
  const clampAlpha = (a) => Math.max(1, Math.min(2, a));

  // Seeded PRNG (mulberry32) + Gaussian, so trials are reproducible.
  function rng(seed = 1) {
    let a = seed >>> 0;
    const next = () => { a |= 0; a = (a + 0x6d2b79f5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    const gauss = () => { const u = Math.max(1e-12, next()), v = next(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
    return { next, gauss };
  }

  // ---- grid model ---------------------------------------------------------------
  function grid(rows, cols) {
    const n = rows * cols, nb = Array.from({ length: n }, () => []);
    for (let r = 0; r < rows; r += 1) for (let c = 0; c < cols; c += 1) {
      const i = r * cols + c;
      if (c + 1 < cols) { nb[i].push(i + 1); nb[i + 1].push(i); }
      if (r + 1 < rows) { nb[i].push(i + cols); nb[i + cols].push(i); }
    }
    return { rows, cols, n, nb, idx: (r, c) => r * cols + c };
  }

  // commands: Map cell -> theta (deg); start: previous theta per cell.
  // dPhi may be a number or a per-edge function (i, j) -> dPhi for tolerance studies.
  function propagate(g, commands, dPhi, start) {
    const th = Float64Array.from(start);
    commands.forEach((v, i) => { th[i] = v; });
    const band = typeof dPhi === "function" ? dPhi : () => dPhi;
    let conflicts = 0;
    for (let sweep = 0; sweep < 20000; sweep += 1) {
      let change = 0;
      const order = sweep % 2 ? -1 : 1;
      for (let k = 0; k < g.n; k += 1) {
        const i = order > 0 ? k : g.n - 1 - k;
        if (commands.has(i)) continue;
        let lo = -Infinity, hi = Infinity;
        for (const j of g.nb[i]) { const d = band(i, j); lo = Math.max(lo, th[j] - d); hi = Math.min(hi, th[j] + d); }
        const v = lo > hi ? 0.5 * (lo + hi) : Math.max(lo, Math.min(hi, th[i]));
        change = Math.max(change, Math.abs(v - th[i]));
        th[i] = v;
      }
      if (change < 1e-10) break;
    }
    // Joints still beyond the dead band carry load (cells stressed into shape).
    for (let i = 0; i < g.n; i += 1) for (const j of g.nb[i]) if (j > i && Math.abs(th[i] - th[j]) > band(i, j) + 1e-6) conflicts += 1;
    return { theta: th, stressedJoints: conflicts };
  }

  // ---- height (strip) model -------------------------------------------------------
  const pitch = (L, a) => L * Math.sqrt(a);
  function stripHeights(alphas, { L = PROTOTYPE.L, alphaRef = 1, bridge = 2, sign = 1 } = {}) {
    const n = alphas.length, pr = pitch(L, alphaRef);
    const c = new Float64Array(n), h = new Float64Array(n), tilted = new Uint8Array(n);
    for (let i = 0; i < n; i += 1) {
      const p = pitch(L, alphas[i]);
      c[i] = Math.min(1, pr / p);
      h[i] = p * Math.sqrt(Math.max(0, 1 - c[i] * c[i]));
      tilted[i] = h[i] > 1e-9 ? 1 : 0;
    }
    // runs of tilted cells, bridging short flat gaps (the crest of a hump)
    const runs = [];
    for (let i = 0; i < n;) {
      if (!tilted[i]) { i += 1; continue; }
      let j = i, gap = 0, last = i;
      while (j + 1 < n && (tilted[j + 1] || gap < bridge)) { j += 1; if (tilted[j]) { gap = 0; last = j; } else gap += 1; }
      runs.push([i, last]); i = last + 1;
    }
    const s = new Float64Array(n);
    for (const [a, b] of runs) {
      let total = 0;
      for (let i = a; i <= b; i += 1) total += h[i];
      let best = a, bestErr = Infinity, rise = 0;
      for (let k = a; k <= b + 1; k += 1) {
        const err = Math.abs(rise - (total - rise));
        if (err < bestErr) { bestErr = err; best = k; }
        if (k <= b) rise += h[k];
      }
      for (let i = a; i <= b; i += 1) s[i] = i < best ? sign : -sign;
    }
    const x = new Float64Array(n + 1), z = new Float64Array(n + 1);
    for (let i = 0; i < n; i += 1) { x[i + 1] = x[i] + pitch(L, alphas[i]) * c[i]; z[i + 1] = z[i] + s[i] * h[i]; }
    // close each run exactly on the frame (distribute the split residual)
    for (const [a, b] of runs) {
      const res = z[b + 1] - z[a];
      let tot = 0;
      for (let i = a; i <= b; i += 1) tot += h[i];
      let acc = 0;
      for (let i = a; i <= b; i += 1) { acc += h[i]; z[i + 1] -= res * (acc / (tot || 1)); }
      for (let i = b + 2; i <= n; i += 1) z[i] = z[i - 1] + s[i - 1] * h[i - 1];
    }
    const xc = Array.from({ length: n }, (_, i) => 0.5 * (x[i] + x[i + 1]));
    const zc = Array.from({ length: n }, (_, i) => 0.5 * (z[i] + z[i + 1]));
    return { x: Array.from(x), z: Array.from(z), xc, zc, chord: x[n] };
  }

  // alpha* along a strip from target heights at the n + 1 cell boundaries.
  function inverseStrip(zNodes, chord, { L = PROTOTYPE.L } = {}) {
    const n = zNodes.length - 1, pr = chord / n;
    const alphaRef = (pr / L) ** 2;
    const alphas = [];
    for (let i = 0; i < n; i += 1) {
      const m = (zNodes[i + 1] - zNodes[i]) / pr;
      alphas.push(alphaRef * (1 + m * m));
    }
    return { alphas, alphaRef, clipped: alphas.filter((a) => a > 2).length };
  }

  // ---- surfaces -----------------------------------------------------------------------
  // NACA 4-digit upper surface, x in [0, 1] (closed trailing edge).
  function naca4(code) {
    const m = Number(code[0]) / 100, p = Number(code[1]) / 10, t = Number(code.slice(2)) / 100;
    const yt = (x) => 5 * t * (0.2969 * Math.sqrt(x) - 0.126 * x - 0.3516 * x * x + 0.2843 * x ** 3 - 0.1036 * x ** 4);
    const camber = (x) => {
      if (!m || !p) return [0, 0];
      return x < p ? [(m / p ** 2) * (2 * p * x - x * x), (2 * m / p ** 2) * (p - x)] : [(m / (1 - p) ** 2) * (1 - 2 * p + 2 * p * x - x * x), (2 * m / (1 - p) ** 2) * (p - x)];
    };
    return (x) => {
      const xx = Math.max(0, Math.min(1, x)), [yc, dy] = camber(xx), th = Math.atan(dy);
      return yc + yt(xx) * Math.cos(th);
    };
  }

  // Per-cell surface area of an alpha field with strip heights along columns.
  // Span-wise width uses the assigned Poisson's ratio: w = L (1 - nu (sqrt(alpha) - 1)).
  function surfaceArea(alphaGrid, rows, cols, { L = PROTOTYPE.L, poisson = PROTOTYPE.poisson, alphaRef = 1 } = {}) {
    let area = 0, flat = 0;
    for (let r = 0; r < rows; r += 1) {
      const a = Array.from({ length: cols }, (_, c) => alphaGrid[r * cols + c]);
      const st = stripHeights(a, { L, alphaRef });
      for (let c = 0; c < cols; c += 1) {
        const len = Math.hypot(st.x[c + 1] - st.x[c], st.z[c + 1] - st.z[c]);
        const w = L * (1 - poisson * (Math.sqrt(a[c]) - 1));
        area += len * w; flat += pitch(L, alphaRef) * L;
      }
    }
    return { area, projected: flat };
  }

  function heightGrid(alphaGrid, rows, cols, opt = {}) {
    const z = new Float64Array(rows * cols), x = new Float64Array(rows * cols);
    for (let r = 0; r < rows; r += 1) {
      const st = stripHeights(Array.from({ length: cols }, (_, c) => alphaGrid[r * cols + c]), opt);
      for (let c = 0; c < cols; c += 1) { z[r * cols + c] = st.zc[c]; x[r * cols + c] = st.xc[c]; }
    }
    return { z, x };
  }

  // Curvature bound (Fig. 4B): two plates on a floating pin tilt by
  // alpha_max = 2 theta_max(d_pin, D, t) (pin_backlash_one_pager); over the half
  // cell between pins this gives kappa = alpha_max / (L / 2).
  function maxCurvature(L, bL, { thickness = PROTOTYPE.thickness, pinDiameter = PROTOTYPE.pinDiameter, radialClearance = false } = {}) {
    const b = bL * L, D = pinDiameter + (radialClearance ? 2 * b : b);
    const alpha = 2 * G.plateTiltLimit(pinDiameter, D, thickness);
    return alpha / (L / 2);
  }

  // ---- helpers for results --------------------------------------------------------------
  function status(sim, lo, hi) { return sim >= lo && sim <= hi ? "match" : "differs"; }
  const fieldOf = (g, theta, z) => ({ rows: g.rows, cols: g.cols, alpha: Array.from(theta, (t) => clampAlpha(alphaOfTheta(t))), z: z ? Array.from(z) : null });
  const toRows = (g, arr) => Array.from({ length: g.rows }, (_, r) => Array.from({ length: g.cols }, (_, c) => arr[r * g.cols + c]));
  const alphaMap = (title, g, theta, marks) => P.heatmap({ title, z: toRows(g, Array.from(theta, (t) => clampAlpha(alphaOfTheta(t)))), zlim: [1, 2], colormap: "alpha", zlabel: "α", xlabel: "column", ylabel: "row", marks, labels: g.cols <= 15 ? (v) => v.toFixed(2) : null });

  // ---- experiments -------------------------------------------------------------------------
  const EXPERIMENTS = [];
  const def = (e) => EXPERIMENTS.push(e);

  def({
    id: "eq1", figure: "Eq. 1–3, Fig. 2A", title: "Dead band and die-off distance at the prototype geometry",
    description: "A rotation difference imposed at one end of a 1D chain of passive cells decreases by Δϕ = arcsin(b/L) per joint (Eq. 3) and vanishes after DO = Δθ₀/Δϕ cells (Eq. 1).",
    params: [
      { key: "bL", label: "b/L", value: PROTOTYPE.bL, step: 0.005 },
      { key: "L", label: "L (mm)", value: PROTOTYPE.L, step: 1 },
      { key: "dTheta0", label: "Imposed Δθ₀ (°)", value: PROTOTYPE.dTheta0, step: 1 },
      { key: "cells", label: "Chain length (cells)", value: 15, step: 1, integer: true },
    ],
    run(p) {
      const dPhi = deadBand(p.bL), DO = dieOff(p.dTheta0, dPhi);
      const g = grid(1, p.cells), rest = 80;
      const sim = propagate(g, new Map([[0, rest - p.dTheta0]]), dPhi, new Float64Array(g.n).fill(rest));
      const dTh = Array.from(sim.theta, (t) => rest - t);
      const firstZero = dTh.findIndex((v, i) => i > 0 && v <= 1e-9);
      const reached = firstZero < 0 ? g.n : firstZero; // cells until the rotation has died off
      const xs = Array.from({ length: g.n }, (_, i) => i);
      const x = gapDisplacement(p.L, dPhi);
      const reluX = Array.from({ length: 81 }, (_, k) => -1.5 * p.bL * p.L + (3 * p.bL * p.L * k) / 80);
      return {
        summary: [
          { quantity: "Dead-band half-width Δϕ", paper: "5.7°", sim: `${dPhi.toFixed(2)}°`, status: status(dPhi, 5.65, 5.79) },
          { quantity: "Die-off distance DO (Eq. 1)", paper: "7 cells", sim: `${DO} cells`, status: DO === 7 ? "match" : "differs" },
          { quantity: "Cells until the transmitted rotation reaches zero (simulated chain)", paper: "7 cells", sim: `${reached} cells`, status: reached === 7 ? "match" : "differs" },
          { quantity: "Gap displacement at Δϕ (Eq. 2 = b)", paper: `${(p.bL * p.L).toFixed(2)} mm`, sim: `${x.toFixed(2)} mm`, status: status(x, p.bL * p.L - 1e-6, p.bL * p.L + 1e-6) },
        ],
        charts: [
          P.linePlot({ title: "Rotation transmitted along the chain", xlabel: "cell index from the actuated cell", ylabel: "Δθ (°)", series: [{ name: "Eq. 3 propagation", x: xs, y: dTh, markers: true }], hlines: [{ y: 0 }] }),
          P.linePlot({ title: "Eq. 3 dead-band activation", xlabel: "gap displacement x (mm)", ylabel: "f(x) (mm)", series: [{ name: "f(x)", x: reluX, y: reluX.map((v) => relu(v, p.bL * p.L)) }] }),
        ],
        tables: [{ title: "Chain state", columns: ["cell", "θ (°)", "Δθ (°)", "α"], rows: xs.map((i) => [i, sim.theta[i].toFixed(2), dTh[i].toFixed(2), clampAlpha(alphaOfTheta(sim.theta[i])).toFixed(3)]) }],
        field: fieldOf(g, sim.theta),
        notes: ["The chain starts fully contracted (θ = 80°, α = 1) and the end cell is commanded to 80° − Δθ₀."],
      };
    },
  });

  def({
    id: "fig2b", figure: "Fig. 2B", title: "Die-off distance across the design space (b/L, L)",
    description: "Predicted die-off distance as a function of normalized backlash and cell size, with the print tolerance (±0.10 mm on hole diameters) as an uncertainty band.",
    params: [
      { key: "dTheta0", label: "Imposed Δθ₀ (°)", value: PROTOTYPE.dTheta0, step: 1 },
      { key: "tol", label: "Hole tolerance (mm)", value: PROTOTYPE.tolerance, step: 0.01 },
      { key: "Lmin", label: "L min (mm)", value: 10, step: 1 }, { key: "Lmax", label: "L max (mm)", value: 60, step: 1 },
    ],
    run(p) {
      const bLs = Array.from({ length: 36 }, (_, k) => 0.025 + (0.175 * k) / 35);
      const Ls = Array.from({ length: 11 }, (_, k) => p.Lmin + ((p.Lmax - p.Lmin) * k) / 10);
      const z = Ls.map(() => bLs.map((bL) => dieOff(p.dTheta0, deadBand(bL))));
      const at35 = bLs.map((bL) => dieOff(p.dTheta0, deadBand(bL)));
      const lo = bLs.map((bL) => dieOff(p.dTheta0, deadBand(bL + p.tol / 35)));
      const hi = bLs.map((bL) => dieOff(p.dTheta0, deadBand(Math.max(1e-4, bL - p.tol / 35))));
      const proto = dieOff(p.dTheta0, deadBand(0.1));
      const spread = [dieOff(p.dTheta0, deadBand(0.1 + p.tol / 35)), dieOff(p.dTheta0, deadBand(0.1 - p.tol / 35))];
      const monotone = at35.every((v, i) => i === 0 || v <= at35[i - 1]);
      const Lneeded = p.tol / 0.01;
      return {
        summary: [
          { quantity: "DO at b/L = 0.10, L = 35 mm", paper: "7 cells", sim: `${proto} cells`, status: proto === 7 ? "match" : "differs" },
          { quantity: "DO decreases monotonically for b/L 0.025 → 0.200", paper: "yes", sim: monotone ? "yes" : "no", status: monotone ? "match" : "differs" },
          { quantity: "Tolerance Δ(b/L) at L = 35 mm", paper: "±0.003", sim: `±${(p.tol / 35).toFixed(4)}`, status: status(p.tol / 35, 0.0025, 0.0035) },
          { quantity: "DO shift from tolerance at the prototype", paper: "1–2 cells (large lattice)", sim: `${spread[0]}–${spread[1]} cells`, status: "info" },
          { quantity: "Minimum L for Δ(b/L) ≤ 0.01", paper: "10 mm", sim: `${Lneeded.toFixed(1)} mm`, status: status(Lneeded, 9.5, 10.5) },
        ],
        charts: [
          P.heatmap({ title: "Die-off distance (cells)", z, x: bLs.map((v) => +v.toFixed(3)), y: Ls, xlabel: "normalized backlash b/L", ylabel: "cell size L (mm)", zlabel: "DO", colormap: "viridis" }),
          P.linePlot({ title: "DO vs b/L at L = 35 mm with tolerance band", xlabel: "b/L", ylabel: "DO (cells)", series: [{ name: "nominal", x: bLs, y: at35 }], bands: [{ name: `±${p.tol} mm holes`, x: bLs, lo, hi }] }),
        ],
        tables: [{ title: "DO at L = 35 mm", columns: ["b/L", "Δϕ (°)", "DO", "DO range (tolerance)"], rows: bLs.filter((_, i) => i % 5 === 0).map((bL, k) => [bL.toFixed(3), deadBand(bL).toFixed(2), at35[k * 5], `${lo[k * 5]}–${hi[k * 5]}`]) }],
        notes: [
          "In Eq. 1, DO depends on b/L only; L enters through the fixed hole tolerance, which is a larger share of b at small L.",
          "The paper's figure also shows a region labelled DO = 0. Eq. 1 with Δθ₀ = 40° gives DO = 0 only for b/L ≥ sin 40° ≈ 0.64, outside the plotted range. The figure probably uses an L-dependent imposed rotation that the text does not state.",
        ],
      };
    },
  });

  function zonesSetup(rows, cols) {
    // Four quadrant zones with distinct prescriptions.
    const zoneOf = (r, c) => (r < rows / 2 ? 0 : 2) + (c < cols / 2 ? 0 : 1);
    // Adjacent zone cores are 5 to 7 cells apart, so neighbouring prescriptions
    // must differ by at most ~5-7 dPhi (Eq. 5) to be reachable without stressing joints.
    return { zoneOf, alphas: [1.0, 1.5, 1.4, 1.8] };
  }

  def({
    id: "fig3a", figure: "Fig. 3A", title: "Dilation zones without and with backlash",
    description: "The same zone prescription applied without backlash (each cell takes its zone value: sharp boundaries) and with backlash (only zone-core cells commanded, the rest follow through the dead band: graded transitions over the die-off distance).",
    params: [
      { key: "rows", label: "Rows", value: 11, step: 1, integer: true }, { key: "cols", label: "Columns", value: 15, step: 1, integer: true },
      { key: "bL", label: "b/L", value: PROTOTYPE.bL, step: 0.005 },
    ],
    run(p) {
      const g = grid(p.rows, p.cols), { zoneOf, alphas } = zonesSetup(p.rows, p.cols), dPhi = deadBand(p.bL);
      const sharp = new Float64Array(g.n);
      const cmd = new Map(), marks = toRows(g, new Array(g.n).fill(null));
      // zone cores: the cell at each quadrant centre
      const centres = [[0.25, 0.25], [0.25, 0.75], [0.75, 0.25], [0.75, 0.75]];
      for (let r = 0; r < p.rows; r += 1) for (let c = 0; c < p.cols; c += 1) sharp[g.idx(r, c)] = thetaOfAlpha(alphas[zoneOf(r, c)]);
      centres.forEach(([fr, fc]) => { const r = Math.round(fr * (p.rows - 1)), c = Math.round(fc * (p.cols - 1)); cmd.set(g.idx(r, c), thetaOfAlpha(alphas[zoneOf(r, c)])); marks[r][c] = "#111"; });
      const graded = propagate(g, cmd, dPhi, new Float64Array(g.n).fill(80));
      const row = Math.round(0.25 * (p.rows - 1));
      const profile = (th) => Array.from({ length: p.cols }, (_, c) => clampAlpha(alphaOfTheta(th[g.idx(row, c)])));
      const ps = profile(sharp), pg = profile(graded.theta);
      const jumpSharp = Math.max(...ps.slice(1).map((v, i) => Math.abs(v - ps[i])));
      const jumpGraded = Math.max(...pg.slice(1).map((v, i) => Math.abs(v - pg[i])));
      const maxStep = (alphaOfTheta(80 - dPhi) - 1);
      return {
        summary: [
          { quantity: "Largest α step between neighbours, no backlash", paper: "sharp boundary", sim: jumpSharp.toFixed(3), status: jumpSharp > 0.3 ? "match" : "differs" },
          { quantity: "Largest α step between neighbours, with backlash", paper: "graded", sim: jumpGraded.toFixed(3), status: jumpGraded <= maxStep + 1e-6 ? "match" : "differs" },
          { quantity: "Bound on the step: Δϕ/70°", paper: "—", sim: maxStep.toFixed(3), status: "info" },
          { quantity: "Joints stressed beyond the dead band", paper: "—", sim: String(graded.stressedJoints), status: graded.stressedJoints ? "differs" : "match" },
        ],
        charts: [
          alphaMap("Without backlash (prescription per cell)", g, sharp),
          alphaMap("With backlash (zone cores commanded, outlined)", g, graded.theta, marks),
          P.linePlot({ title: `α along row ${row}`, xlabel: "column", ylabel: "α", ylim: [1, 2], series: [{ name: "no backlash", x: ps.map((_, i) => i), y: ps, dash: "5 3" }, { name: "backlash", x: pg.map((_, i) => i), y: pg, markers: true }] }),
        ],
        field: fieldOf(g, graded.theta),
        notes: ["Zone values are α = 1.0, 1.5, 1.4 and 1.8 in the four quadrants, an assumed prescription; the figure's own zone map is not given numerically. Commands closer than Eq. 5 allows show up as stressed joints."],
      };
    },
  });

  def({
    id: "fig3bc", figure: "Fig. 3B–C", title: "Dilation fields held by locks: linear gradient and expanded corners",
    description: "Dilation locks fix a few cells; every other cell starts contracted and follows through the dead band. Upload a measured α field (CSV grid) to compare.",
    params: [
      { key: "rows", label: "Rows", value: 11, step: 1, integer: true }, { key: "cols", label: "Columns", value: 15, step: 1, integer: true },
      { key: "bL", label: "b/L", value: PROTOTYPE.bL, step: 0.005 },
    ],
    measured: "CSV of measured α: one row of the lattice per line (gradient first, then a blank line, then corners)",
    run(p, measured) {
      const g = grid(p.rows, p.cols), dPhi = deadBand(p.bL), start = new Float64Array(g.n).fill(80);
      const gradCmd = new Map(), cornCmd = new Map();
      for (let r = 0; r < p.rows; r += 1) { gradCmd.set(g.idx(r, 0), 80); gradCmd.set(g.idx(r, p.cols - 1), 10); }
      for (const [r, c] of [[0, 0], [0, p.cols - 1], [p.rows - 1, 0], [p.rows - 1, p.cols - 1]]) cornCmd.set(g.idx(r, c), 10);
      const grad = propagate(g, gradCmd, dPhi, start), corn = propagate(g, cornCmd, dPhi, start);
      const gr = Array.from({ length: p.cols }, (_, c) => clampAlpha(alphaOfTheta(grad.theta[g.idx(0, c)])));
      // linearity of the gradient (R^2 of a straight-line fit over the varying part)
      const xs = gr.map((_, i) => i), mean = (a) => a.reduce((s, v) => s + v, 0) / a.length;
      const mx = mean(xs), my = mean(gr);
      const sxy = xs.reduce((s, x, i) => s + (x - mx) * (gr[i] - my), 0), sxx = xs.reduce((s, x) => s + (x - mx) ** 2, 0);
      const slope = sxy / sxx, r2 = 1 - xs.reduce((s, x, i) => s + (gr[i] - (my + slope * (x - mx))) ** 2, 0) / Math.max(1e-12, gr.reduce((s, v) => s + (v - my) ** 2, 0));
      const summary = [
        { quantity: "Gradient field linearity (R² along a row)", paper: "linear gradient", sim: r2.toFixed(3), status: r2 > 0.95 ? "match" : "differs" },
        { quantity: "Stressed joints (beyond the dead band)", paper: "—", sim: `${grad.stressedJoints} / ${corn.stressedJoints}`, status: "info" },
        { quantity: "Expanded-corner reach (cells from a corner with α > 1.05)", paper: "—", sim: String(Math.max(0, ...Array.from(corn.theta).map((t, i) => (alphaOfTheta(t) > 1.05 ? Math.min(i % p.cols, p.cols - 1 - (i % p.cols)) + Math.min(Math.floor(i / p.cols), p.rows - 1 - Math.floor(i / p.cols)) : 0)))), status: "info" },
      ];
      const charts = [alphaMap("Linear gradient (locks: left α = 1, right α = 2)", g, grad.theta), alphaMap("Expanded corners (locks: corners α = 2)", g, corn.theta)];
      if (measured && measured.grids && measured.grids.length) {
        const cmp = (m, th) => { let s = 0, k = 0; m.forEach((row, r) => row.forEach((v, c) => { if (Number.isFinite(v) && r < p.rows && c < p.cols) { s += Math.abs(v - clampAlpha(alphaOfTheta(th[g.idx(r, c)]))); k += 1; } })); return k ? s / k : NaN; };
        const e1 = cmp(measured.grids[0], grad.theta), e2 = measured.grids[1] ? cmp(measured.grids[1], corn.theta) : NaN;
        summary.push({ quantity: "Mean |α_measured − α_model|, gradient / corners", paper: "—", sim: `${e1.toFixed(3)} / ${Number.isFinite(e2) ? e2.toFixed(3) : "–"}`, status: "info" });
        charts.push(P.heatmap({ title: "Measured: linear gradient", z: measured.grids[0], zlim: [1, 2], colormap: "alpha", zlabel: "α" }));
      }
      return { summary, charts, field: fieldOf(g, grad.theta), notes: ["Lock positions (edge columns, corner cells) are assumptions that reproduce the named patterns; the paper does not list them."] };
    },
  });

  def({
    id: "fig4", figure: "Fig. 4B", title: "Maximum achievable linkage curvature vs cell size and backlash",
    description: "κ_max = α_max/(L/2), with α_max the relative tilt two plates can take on a floating pin (2 θ_max, exact one-pager formula), at cell thickness d = 5 mm.",
    params: [
      { key: "thickness", label: "Cell thickness d (mm)", value: PROTOTYPE.thickness, step: 0.5 },
      { key: "pinDiameter", label: "Pin Ø (mm)", value: PROTOTYPE.pinDiameter, step: 0.1 },
      { key: "radial", label: "b is radial clearance (D = d + 2b)", value: false, type: "bool" },
      { key: "linkages", label: "Linkages L:b/L, …", value: "35:0.10, 25:0.08, 50:0.05", type: "text" },
    ],
    measured: "CSV: L_mm, b_over_L, curvature_per_mm",
    run(p, measured) {
      const opt = { thickness: p.thickness, pinDiameter: p.pinDiameter, radialClearance: !!p.radial };
      const bLs = Array.from({ length: 36 }, (_, k) => 0.025 + (0.175 * k) / 35), Ls = Array.from({ length: 11 }, (_, k) => 10 + 5 * k);
      const z = Ls.map((L) => bLs.map((bL) => maxCurvature(L, bL, opt)));
      const kp = maxCurvature(35, 0.1, opt), flat = z.flat();
      const links = String(p.linkages).split(",").map((s) => s.split(":").map(Number)).filter((a) => a.length === 2 && a.every(Number.isFinite));
      const summary = [
        { quantity: "Minimum radius at the prototype (1/κ)", paper: "≈ 17 mm", sim: `${(1 / kp).toFixed(1)} mm`, status: status(1 / kp, 14, 20) },
        { quantity: "Curvature across the plotted geometries", paper: "≈ 0.02–0.08 mm⁻¹", sim: `${Math.min(...flat).toFixed(3)}–${Math.max(...flat).toFixed(3)} mm⁻¹`, status: "info" },
        ...links.map(([L, bL]) => ({ quantity: `Linkage L = ${L} mm, b/L = ${bL}`, paper: "measured (Fig. 4A)", sim: `${maxCurvature(L, bL, opt).toFixed(4)} mm⁻¹`, status: "info" })),
      ];
      const charts = [P.heatmap({ title: "κ_max (mm⁻¹)", z, x: bLs.map((v) => +v.toFixed(3)), y: Ls, xlabel: "b/L", ylabel: "L (mm)", zlabel: "κ", colormap: "viridis" })];
      const series = [20, 35, 50].map((L) => ({ name: `L = ${L} mm`, x: bLs, y: bLs.map((bL) => maxCurvature(L, bL, opt)) }));
      if (measured && measured.rows) {
        for (const [L, bL, k] of measured.rows) {
          const m = maxCurvature(L, bL, opt);
          summary.push({ quantity: `Measured L = ${L}, b/L = ${bL}`, paper: `${k} mm⁻¹`, sim: `${m.toFixed(4)} mm⁻¹`, status: Math.abs(m - k) <= 0.2 * k ? "match" : "differs" });
        }
        series.push({ name: "measured", x: measured.rows.map((r) => r[1]), y: measured.rows.map((r) => r[2]), line: false, markers: true });
      }
      charts.push(P.linePlot({ title: "κ_max vs b/L", xlabel: "b/L", ylabel: "κ_max (mm⁻¹)", series }));
      return {
        summary, charts,
        notes: [
          "The paper does not give its curvature formula or pin diameter. Treating b as the diametral clearance (b = D − d, the one-pager's convention) with a 3 mm pin reproduces the stated ≈17 mm minimum radius. Treating b as radial (D = d + 2b) gives about 10 mm; toggle it above.",
        ],
      };
    },
  });

  // Airfoil on a lattice with locks on every cell, n_chord cells along the chord.
  function airfoilRun(code, nChord, p, seed) {
    const L = p.L, chord = nChord * pitch(L, p.alphaRef);
    const prof = naca4(code);
    const nodes = Array.from({ length: nChord + 1 }, (_, k) => chord * prof(k / nChord));
    const inv = inverseStrip(nodes, chord, { L });
    let theta = inv.alphas.map((a) => thetaOfAlpha(clampAlpha(a)));
    if (p.lockStates > 1) theta = theta.map((t) => { const a = clampAlpha(alphaOfTheta(t)), q = Math.round((a - 1) * (p.lockStates - 1)) / (p.lockStates - 1); return thetaOfAlpha(1 + q); });
    const trials = [];
    const R = rng(seed);
    for (let k = 0; k < p.trials; k += 1) {
      const th = theta.map((t) => t + (k === 0 && p.trials > 1 ? 0 : p.thetaNoise * R.gauss()));
      // An airfoil between fixed ends is a single hump: one run across the chord.
      const st = stripHeights(th.map((t) => clampAlpha(alphaOfTheta(t))), { L, alphaRef: inv.alphaRef, bridge: Infinity });
      const errs = st.xc.map((x, i) => (100 * Math.abs(st.zc[i] - chord * prof(x / st.chord))) / chord);
      const jointErrs = st.x.map((x, i) => (100 * Math.abs(st.z[i] - chord * prof(x / st.chord))) / chord);
      trials.push({ st, errs, jointErrs, max: Math.max(...errs), jointMax: Math.max(...jointErrs) });
    }
    const dPhi = deadBand(p.bL);
    const stressed = theta.slice(1).filter((t, i) => Math.abs(t - theta[i]) > dPhi + 1e-9).length;
    return { chord, prof, inv, theta, trials, stressed, nominal: trials[0] };
  }

  def({
    id: "fig5", figure: "Fig. 5", title: "11×8 lattice with position locks: NACA 0018 and NACA 2408",
    description: "α*(x) is computed from each target profile (inverse of the strip model), set on the locks without adjustment, and the predicted lattice height is compared with the target along the chord. Trials add lock-angle repeatability noise to every lock.",
    params: [
      { key: "nChord", label: "Cells along chord", value: 11, step: 1, integer: true },
      { key: "L", label: "L (mm)", value: PROTOTYPE.L, step: 1 },
      { key: "alphaRef", label: "Frame dilation α_ref", value: 1, step: 0.05 },
      { key: "trials", label: "Trials", value: 10, step: 1, integer: true },
      { key: "thetaNoise", label: "Lock repeatability (° RMS)", value: 0.3, step: 0.1 },
      { key: "lockStates", label: "Lock positions (0 = continuous)", value: 0, step: 1, integer: true },
      { key: "bL", label: "b/L", value: PROTOTYPE.bL, step: 0.005 },
    ],
    measured: "CSV: profile (0018|2408), x_over_chord, height_mm",
    run(p, measured) {
      const out = { summary: [], charts: [], tables: [], notes: [] };
      ["0018", "2408"].forEach((code, k) => {
        const a = airfoilRun(code, p.nChord, p, 7 + k);
        const worst = Math.max(...a.trials.map((t) => t.max)), peak = a.nominal.max, worstJ = Math.max(...a.trials.map((t) => t.jointMax));
        const tmax = Math.max(...Array.from({ length: 101 }, (_, i) => a.prof(i / 100))) * a.chord;
        out.summary.push(
          { quantity: `NACA ${code}: max height error over ${p.trials} trials`, paper: "< 2% of chord", sim: `${worst.toFixed(2)}% of chord`, status: worst < 2 ? "match" : "differs" },
          { quantity: `NACA ${code}: peak error, nominal locks`, paper: "≈ 1% of chord", sim: `${peak.toFixed(2)}%`, status: peak <= 1.5 ? "match" : "differs" },
          { quantity: `NACA ${code}: max error at the joints (pins) over trials`, paper: "—", sim: `${worstJ.toFixed(2)}%`, status: "info" },
          { quantity: `NACA ${code}: peak error / max thickness`, paper: code === "0018" ? "≈ 6%" : "≈ 12%", sim: `${((peak / 100) * a.chord / tmax * 100).toFixed(1)}%`, status: "info" },
          { quantity: `NACA ${code}: joints beyond the dead band`, paper: "—", sim: `${a.stressed} of ${p.nChord - 1}`, status: "info" },
        );
        const xs = Array.from({ length: 101 }, (_, i) => i / 100);
        const series = [{ name: "target", x: xs, y: xs.map((x) => a.chord * a.prof(x)) }, { name: "model (nominal)", x: a.nominal.st.xc.map((x) => x / a.nominal.st.chord), y: a.nominal.st.zc, line: false, markers: "triangle" }];
        if (measured && measured.rows) {
          const m = measured.rows.filter((r) => String(r[0]).replace(/\D/g, "") === code);
          if (m.length) {
            series.push({ name: "measured", x: m.map((r) => r[1]), y: m.map((r) => r[2]), line: false, markers: true });
            const e = m.map((r) => (100 * Math.abs(r[2] - a.chord * a.prof(r[1]))) / a.chord);
            out.summary.push({ quantity: `NACA ${code}: measured max error`, paper: "< 2%", sim: `${Math.max(...e).toFixed(2)}%`, status: Math.max(...e) < 2 ? "match" : "differs" });
          }
        }
        out.charts.push(P.linePlot({ title: `NACA ${code}: height along the chord`, xlabel: "x / chord", ylabel: "height (mm)", series }));
        const xsC = a.nominal.st.xc.map((x) => x / a.nominal.st.chord);
        out.charts.push(P.linePlot({ title: `NACA ${code}: height error`, xlabel: "x / chord", ylabel: "error (% of chord)", series: a.trials.map((t, i) => ({ name: i === 0 ? "nominal" : i === 1 ? "trials" : "", x: xsC, y: t.errs, color: i === 0 ? P.PALETTE[1] : "#9aa3b2", line: true })), hlines: [{ y: 2, label: "2% of chord", color: "#d64545" }] }));
        out.charts.push(P.linePlot({ title: `NACA ${code}: prescribed cell rotation`, xlabel: "x / chord", ylabel: "θ (°)", series: [{ name: "θ prescribed", x: xsC, y: a.theta, markers: true }] }));
        out.tables.push({ title: `NACA ${code} locks (chord ${a.chord.toFixed(0)} mm)`, columns: ["cell", "x/c", "α*", "θ (°)", "model height (mm)", "target (mm)", "error (% c)"], rows: a.theta.map((t, i) => [i, xsC[i].toFixed(3), clampAlpha(alphaOfTheta(t)).toFixed(3), t.toFixed(2), a.nominal.st.zc[i].toFixed(2), (a.chord * a.prof(xsC[i])).toFixed(2), a.nominal.errs[i].toFixed(2)]) });
        if (k === 0) out.field = { rows: 8, cols: p.nChord, alpha: Array.from({ length: 8 * p.nChord }, (_, i) => clampAlpha(alphaOfTheta(a.theta[i % p.nChord]))), z: Array.from({ length: 8 * p.nChord }, (_, i) => a.nominal.st.zc[i % p.nChord]) };
      });
      out.notes.push(
        "The chord runs along the 11 cells (8 cells of span carry the same section). The frame holds the chord ends at α_ref; 'lock positions' > 1 quantizes α to that many discrete lock states.",
        "Trial 1 is the nominal lock set; the others add Gaussian lock-angle noise (lock repeatability, default 0.3° RMS). The Eq. 4 fit residual (1.5° RMS) is a calibration error, not repeatability. Near-flat cells are very sensitive to it, because tilt grows as √(α − α_ref).",
        "Errors are taken at cell centres, where each rigid plate cuts the chord of the curved profile. That discretization dominates near the leading edge. At the joints the inverse is exact.",
      );
      return out;
    },
  });

  def({
    id: "fig6", figure: "Fig. 6", title: "22×5 lattice conformed to a blended NACA 0018 → 2408 surface",
    description: "Along the 22-cell span the section blends linearly from NACA 0018 to NACA 2408 (5 cells of chord). A surface whose section varies along its span is not developable. Also reported: whether adjacent cells stay inside the dead band, so that no cell is stressed into conformation.",
    params: [
      { key: "nChord", label: "Cells along chord", value: 5, step: 1, integer: true }, { key: "rows", label: "Cells along span", value: 22, step: 1, integer: true },
      { key: "L", label: "L (mm)", value: PROTOTYPE.L, step: 1 }, { key: "bL", label: "b/L", value: PROTOTYPE.bL, step: 0.005 },
      { key: "thetaNoise", label: "Lock repeatability (° RMS)", value: 0.3, step: 0.1 }, { key: "trials", label: "Trials", value: 10, step: 1, integer: true },
    ],
    run(p) {
      const L = p.L, n = p.nChord, chord = n * L, A = naca4("0018"), B = naca4("2408");
      const sec = (w) => (x) => (1 - w) * A(x) + w * B(x);
      const g = grid(p.rows, n), theta = new Float64Array(g.n), heights = new Float64Array(g.n);
      const results = [];
      const R = rng(11);
      for (let r = 0; r < p.rows; r += 1) {
        const f = sec(p.rows > 1 ? r / (p.rows - 1) : 0);
        const inv = inverseStrip(Array.from({ length: n + 1 }, (_, k) => chord * f(k / n)), chord, { L });
        const th = inv.alphas.map((a) => thetaOfAlpha(clampAlpha(a)));
        let worst = 0, nominal = null;
        for (let t = 0; t < p.trials; t += 1) {
          const thn = th.map((v) => v + (t === 0 ? 0 : p.thetaNoise * R.gauss()));
          const st = stripHeights(thn.map((v) => clampAlpha(alphaOfTheta(v))), { L, alphaRef: inv.alphaRef, bridge: Infinity });
          const errs = st.xc.map((x, i) => (100 * Math.abs(st.zc[i] - chord * f(x / st.chord))) / chord);
          worst = Math.max(worst, ...errs);
          if (t === 0) nominal = { st, errs };
        }
        th.forEach((v, c) => { theta[g.idx(r, c)] = v; heights[g.idx(r, c)] = nominal.st.zc[c]; });
        results.push({ r, worst, nominal, th, f });
      }
      const dPhi = deadBand(p.bL);
      let spanMax = 0, chordMax = 0, spanStressed = 0;
      for (let r = 0; r + 1 < p.rows; r += 1) for (let c = 0; c < n; c += 1) { const d = Math.abs(theta[g.idx(r, c)] - theta[g.idx(r + 1, c)]); spanMax = Math.max(spanMax, d); if (d > dPhi) spanStressed += 1; }
      for (let r = 0; r < p.rows; r += 1) for (let c = 0; c + 1 < n; c += 1) chordMax = Math.max(chordMax, Math.abs(theta[g.idx(r, c)] - theta[g.idx(r, c + 1)]));
      const first = results[0], last = results[results.length - 1];
      const xs = (res) => res.nominal.st.xc.map((x) => x / res.nominal.st.chord);
      return {
        summary: [
          { quantity: "NACA 0018 section: max height error", paper: "< 2% of chord", sim: `${first.worst.toFixed(2)}%`, status: first.worst < 2 ? "match" : "differs" },
          { quantity: "NACA 2408 section: max height error", paper: "< 2% of chord", sim: `${last.worst.toFixed(2)}%`, status: last.worst < 2 ? "match" : "differs" },
          { quantity: "Largest span-wise Δθ between neighbours vs Δϕ", paper: "within dead band (no cell stressed)", sim: `${spanMax.toFixed(2)}° vs ${dPhi.toFixed(2)}° (${spanStressed} joints beyond)`, status: spanStressed === 0 ? "match" : "differs" },
          { quantity: "Largest chord-wise Δθ between neighbours", paper: "—", sim: `${chordMax.toFixed(2)}°`, status: "info" },
        ],
        charts: [
          P.heatmap({ title: "Height of the blended surface (mm)", z: toRows(g, heights), colormap: "viridis", zlabel: "mm", xlabel: "chord cell", ylabel: "span row" }),
          alphaMap("α* distribution", g, theta),
          P.linePlot({ title: "Prescribed θ for the two end sections", xlabel: "x / chord", ylabel: "θ (°)", series: [{ name: "NACA 0018 row", x: xs(first), y: first.th, markers: true }, { name: "NACA 2408 row", x: xs(last), y: last.th, markers: true }] }),
          P.linePlot({ title: "Height error by section (nominal)", xlabel: "x / chord", ylabel: "error (% of chord)", series: results.map((res) => ({ name: `row ${res.r}`, x: xs(res), y: res.nominal.errs })), hlines: [{ y: 2, label: "2%", color: "#d64545" }] }),
        ],
        field: { rows: p.rows, cols: n, alpha: Array.from(theta, (t) => clampAlpha(alphaOfTheta(t))), z: Array.from(heights) },
        notes: [
          "Orientation is an interpretation: the 22 cells run along the span and the 5 cells along the chord. Swap them (22 chord × 5 span) to see neighbouring sections exceed the dead band.",
          "The blend is linear along the span. Each span row is an independent chord strip in the height model; span-wise coupling is checked against the dead band rather than solved.",
        ],
      };
    },
  });

  // 11 x 15 lattice of Figs. 7-9: 9 actuated cells in three rows of three.
  function servoLattice(rows = 11, cols = 15) {
    const g = grid(rows, cols);
    const aRows = [Math.round((rows - 1) * 0.2), Math.round((rows - 1) * 0.5), Math.round((rows - 1) * 0.8)];
    const aCols = [Math.round((cols - 1) * 0.2), Math.round((cols - 1) * 0.5), Math.round((cols - 1) * 0.8)];
    const act = [];
    aCols.forEach((c, group) => aRows.forEach((r) => act.push({ i: g.idx(r, c), r, c, group })));
    return { g, act, aRows, aCols };
  }

  def({
    id: "fig7", figure: "Fig. 7", title: "Underactuated servo surface: six dilation zones and surface area",
    description: "Nine actuated cells (18 servos) on an 11×15 lattice of 165 cells command three α values, each in two regions. The passive cells follow through the dead band. Surface area is modeled for five actuation sequences sampled uniformly on α ∈ [1, 2]. Upload measured areas to get the mean absolute error.",
    params: [
      { key: "a1", label: "α₁", value: 1.0, step: 0.05 }, { key: "a2", label: "α₂", value: 1.5, step: 0.05 }, { key: "a3", label: "α₃", value: 2.0, step: 0.05 },
      { key: "bL", label: "b/L", value: PROTOTYPE.bL, step: 0.005 }, { key: "L", label: "L (mm)", value: PROTOTYPE.L, step: 1 },
      { key: "sequences", label: "Area sequences", value: 5, step: 1, integer: true }, { key: "repeats", label: "Repeats per sequence", value: 3, step: 1, integer: true },
    ],
    measured: "CSV: sequence, measured_area_mm2",
    run(p, measured) {
      const { g, act } = servoLattice(), dPhi = deadBand(p.bL), vals = [p.a1, p.a2, p.a3];
      // six regions: 3 column groups x 2 halves; top row of regions alpha1..3, bottom reversed
      const regionAlpha = (a) => (a.r <= (g.rows - 1) / 2 ? vals[a.group] : vals[2 - a.group]);
      const cmd = new Map(act.map((a) => [a.i, thetaOfAlpha(regionAlpha(a))]));
      const sim = propagate(g, cmd, dPhi, new Float64Array(g.n).fill(80));
      const al = Array.from(sim.theta, (t) => clampAlpha(alphaOfTheta(t)));
      const marks = toRows(g, new Array(g.n).fill(null));
      act.forEach((a) => { marks[a.r][a.c] = "#111"; });
      const hz = heightGrid(al, g.rows, g.cols, { L: p.L });
      // surface area over sequences and repeats (tolerance + angle noise)
      const R = rng(5), seqs = [];
      for (let s = 0; s < p.sequences; s += 1) {
        const targets = act.map(() => 1 + R.next());
        const reps = [];
        for (let k = 0; k < p.repeats; k += 1) {
          const band = (i, j) => deadBand(p.bL + (k ? (PROTOTYPE.tolerance / p.L) * R.gauss() : 0));
          const c2 = new Map(act.map((a, j) => [a.i, thetaOfAlpha(targets[j]) + (k ? PROTOTYPE.thetaNoise * R.gauss() : 0)]));
          const th = propagate(g, c2, band, new Float64Array(g.n).fill(80)).theta;
          reps.push(surfaceArea(Array.from(th, (t) => clampAlpha(alphaOfTheta(t))), g.rows, g.cols, { L: p.L }).area);
        }
        const m = reps.reduce((a, b) => a + b, 0) / reps.length;
        const sd = Math.sqrt(reps.reduce((a, b) => a + (b - m) ** 2, 0) / Math.max(1, reps.length - 1));
        seqs.push({ s: s + 1, targets, mean: m, cv: sd / m });
      }
      const summary = [
        { quantity: "Actuator density (servos : cells)", paper: "18 : 165 (≈ 1 : 9)", sim: `18 : ${g.n} (1 : ${(g.n / 18).toFixed(1)})`, status: g.n === 165 ? "match" : "differs" },
        { quantity: "α range reached by the field", paper: "1 → 2 (full spectrum)", sim: `${Math.min(...al).toFixed(2)} → ${Math.max(...al).toFixed(2)}`, status: Math.min(...al) <= 1.01 && Math.max(...al) >= 1.99 ? "match" : "differs" },
        { quantity: "Largest α step between neighbours", paper: "smooth transitions", sim: (Math.max(...g.nb.flatMap((ns, i) => ns.map((j) => Math.abs(al[i] - al[j]))))).toFixed(3), status: "info" },
        { quantity: "Joints stressed beyond the dead band (servos force them)", paper: "—", sim: String(sim.stressedJoints), status: "info" },
        { quantity: "Area CV across repeats (max over sequences)", paper: "< 4%", sim: `${(100 * Math.max(...seqs.map((q) => q.cv))).toFixed(2)}%`, status: Math.max(...seqs.map((q) => q.cv)) < 0.04 ? "match" : "differs" },
      ];
      if (measured && measured.rows && measured.rows.length) {
        const pairs = measured.rows.map(([s, a]) => [seqs[Math.round(s) - 1], a]).filter(([q]) => q);
        const mae = pairs.reduce((acc, [q, a]) => acc + Math.abs(q.mean - a) / a, 0) / pairs.length;
        summary.push({ quantity: "Modeled vs measured area, mean absolute error", paper: "within 12%", sim: `${(100 * mae).toFixed(1)}%`, status: mae <= 0.12 ? "match" : "differs" });
      }
      return {
        summary,
        charts: [
          alphaMap("Commanded field (actuated cells outlined)", g, sim.theta, marks),
          P.heatmap({ title: "Modeled height (mm)", z: toRows(g, hz.z), colormap: "viridis", zlabel: "mm" }),
          P.linePlot({ title: "Modeled surface area per sequence", xlabel: "sequence", ylabel: "area (mm²)", series: [{ name: "model mean", x: seqs.map((q) => q.s), y: seqs.map((q) => q.mean), markers: true }, ...(measured && measured.rows ? [{ name: "measured", x: measured.rows.map((r) => r[0]), y: measured.rows.map((r) => r[1]), line: false, markers: "triangle" }] : [])] }),
        ],
        tables: [{ title: "Area sequences", columns: ["sequence", "actuator α (9 cells)", "modeled area (mm²)", "CV"], rows: seqs.map((q) => [q.s, q.targets.map((v) => v.toFixed(2)).join(" "), q.mean.toFixed(0), `${(100 * q.cv).toFixed(2)}%`]) }],
        field: { rows: g.rows, cols: g.cols, alpha: al, z: Array.from(hz.z) },
        notes: [
          "Actuated cells sit at 20/50/80% of the rows and columns. The region split (column group × upper/lower half) is assumed.",
          "Repeats add the ±0.10 mm hole tolerance to every joint's dead band and the Eq. 4 residual to every servo. The model treats the skin as an ideal interpolant, as in the paper.",
        ],
      };
    },
  });

  // Dilation wave and sphere transport (Fig. 9).
  function waveRun(p) {
    const { g, act, aCols } = servoLattice(), dPhi = deadBand(p.bL), L = p.L;
    let th = new Float64Array(g.n).fill(80);
    const dt = p.dt, steps = Math.round(p.duration / dt);
    const groupAlpha = (t, grp) => {
      // groups switch to alpha = 2 in turn, one third of the period each, with a servo slew
      const ph = ((t / p.period) % 1 + 1) % 1, start = grp / 3, end = (grp + 1) / 3;
      const inWin = ph >= start && ph < end;
      const since = inWin ? (ph - start) * p.period : ph >= end ? (ph - end) * p.period : (ph + 1 - end) * p.period;
      const s = Math.min(1, since / Math.max(1e-6, p.slew));
      return inWin ? 1 + s : 2 - s;
    };
    const pitchRef = pitch(L, 1);
    const cx = (c) => (c + 0.5) * pitchRef, cy = (r) => (r + 0.5) * L;
    const zAt = (z, x, y) => {
      const c = Math.max(0, Math.min(g.cols - 1.001, x / pitchRef - 0.5)), r = Math.max(0, Math.min(g.rows - 1.001, y / L - 0.5));
      const c0 = Math.floor(c), r0 = Math.floor(r), fc = c - c0, fr = r - r0;
      const v = (rr, cc) => z[rr * g.cols + cc];
      return (1 - fr) * ((1 - fc) * v(r0, c0) + fc * v(r0, c0 + 1)) + fr * ((1 - fc) * v(r0 + 1, c0) + fc * v(r0 + 1, c0 + 1));
    };
    const grad = (z, x, y) => { const e = 1; return [(zAt(z, x + e, y) - zAt(z, x - e, y)) / (2 * e), (zAt(z, x, y + e) - zAt(z, x, y - e)) / (2 * e)]; };
    // quasi-static: the sphere sits at the local minimum reached by descent
    let qs = [cx((g.cols - 1) / 2), cy((g.rows - 1) / 2)];
    // extended: rolling sphere with static friction and viscous loss (uncalibrated)
    let dyn = { x: qs[0], y: qs[1], vx: 0, vy: 0, rest: 0 };
    const out = { t: [], qsx: [], qsy: [], dx: [], dy: [], groups: [[], [], []] };
    const lo = [cx(0), cy(0)], hi = [cx(g.cols - 1), cy(g.rows - 1)];
    const clampP = (q) => [Math.max(lo[0], Math.min(hi[0], q[0])), Math.max(lo[1], Math.min(hi[1], q[1]))];
    let zNow = null;
    for (let k = 0; k <= steps; k += 1) {
      const t = k * dt;
      const cmd = new Map(act.map((a) => [a.i, thetaOfAlpha(groupAlpha(t, a.group))]));
      th = propagate(g, cmd, dPhi, th).theta;
      if (p.heightModel === "strip") zNow = heightGrid(Array.from(th, (v) => clampAlpha(alphaOfTheta(v))), g.rows, g.cols, { L }).z;
      else {
        // Servo heights (Sec. IV-B: a second servo per actuated cell sets its
        // height). Actuated cells are raised by heightAmp (alpha - 1); the
        // perimeter is fixed to the support plate at z = 0; passive cells hang
        // as low as the joints allow, changing height by at most b per cell
        // (the same dead band, applied to height).
        const hc = new Map(act.map((a) => [a.i, p.heightAmp * (groupAlpha(t, a.group) - 1)]));
        for (let r = 0; r < g.rows; r += 1) for (let c = 0; c < g.cols; c += 1) if (r === 0 || c === 0 || r === g.rows - 1 || c === g.cols - 1) hc.set(g.idx(r, c), 0);
        zNow = propagate(g, hc, p.bL * L, new Float64Array(g.n)).theta;
      }
      // Gravity baseline: the lattice hangs on its support layer (a bowl that
      // is zero at the fixed perimeter). The paper's model omits it.
      if (p.baselineSag) for (let r = 0; r < g.rows; r += 1) for (let c = 0; c < g.cols; c += 1) {
        const u = (2 * c) / (g.cols - 1) - 1, v = (2 * r) / (g.rows - 1) - 1;
        zNow[r * g.cols + c] -= p.baselineSag * (1 - u * u) * (1 - v * v);
      }
      for (let it = 0; it < 400; it += 1) {
        const [gx, gy] = grad(zNow, qs[0], qs[1]);
        if (Math.hypot(gx, gy) < 1e-4) break;
        qs = clampP([qs[0] - 2 * gx, qs[1] - 2 * gy]);
      }
      const [gx, gy] = grad(zNow, dyn.x, dyn.y), slope = Math.hypot(gx, gy), speed = Math.hypot(dyn.vx, dyn.vy);
      // Static friction grows with dwell time (contact aging of the foam on the
      // skin): mu_s(t_rest) = mu_0 + d_mu (1 - exp(-t_rest / tau)).
      const muS = p.muStatic + p.muAging * (1 - Math.exp(-dyn.rest / Math.max(1e-6, p.agingTime)));
      if (speed < 1e-3 && slope < muS) { dyn.vx = 0; dyn.vy = 0; dyn.rest += dt; }
      else {
        dyn.rest = 0;
        const a = (5 / 7) * 9810; // rolling sphere, mm/s^2
        const fr = speed > 1e-6 ? p.muRolling * a / speed : 0;
        dyn.vx += dt * (-a * gx - p.damping * dyn.vx - fr * dyn.vx);
        dyn.vy += dt * (-a * gy - p.damping * dyn.vy - fr * dyn.vy);
        const np = clampP([dyn.x + dt * dyn.vx, dyn.y + dt * dyn.vy]);
        if (np[0] !== dyn.x + dt * dyn.vx) dyn.vx = 0;
        if (np[1] !== dyn.y + dt * dyn.vy) dyn.vy = 0;
        dyn.x = np[0]; dyn.y = np[1];
      }
      if (k % Math.max(1, Math.round(p.sample / dt)) === 0) {
        out.t.push(t); out.qsx.push(qs[0]); out.qsy.push(qs[1]); out.dx.push(dyn.x); out.dy.push(dyn.y);
        for (let grp = 0; grp < 3; grp += 1) out.groups[grp].push(groupAlpha(t, grp));
      }
    }
    out.field = { rows: g.rows, cols: g.cols, alpha: Array.from(th, (v) => clampAlpha(alphaOfTheta(v))), z: Array.from(zNow) };
    out.centre = cy((g.rows - 1) / 2);
    out.aCols = aCols;
    return out;
  }

  def({
    id: "fig9", figure: "Fig. 8–9", title: "Dilation-wave transport of a sphere and the three regimes",
    description: "Three servo rows switch between α = 1 and α = 2 in turn with period T. The quasi-static model, as in the paper, places the sphere at the local minimum of the modeled surface at every instant. An extended model rolls the sphere with static friction, rolling loss and damping, and sweeps T to classify the regimes. That model is uncalibrated, in the spirit of Supplementary Eq. S1.",
    params: [
      { key: "period", label: "Wave period T (s)", value: 1, step: 0.1 }, { key: "duration", label: "Trial (s)", value: 60, step: 5 },
      { key: "slew", label: "Servo slew time (s)", value: 0.15, step: 0.05 }, { key: "bL", label: "b/L", value: PROTOTYPE.bL, step: 0.005 },
      { key: "heightModel", label: "Height model", value: "servo", type: "select", options: [["servo", "servo heights + backlash"], ["strip", "strip (dilation only)"]] },
      { key: "heightAmp", label: "Height servo stroke at α = 2 (mm)", value: 25, step: 1 },
      { key: "baselineSag", label: "Gravity baseline sag (mm, 0 = paper model)", value: 5, step: 1 },
      { key: "L", label: "L (mm)", value: PROTOTYPE.L, step: 1 },
      { key: "muStatic", label: "Static friction slope μ₀", value: 0.04, step: 0.01 }, { key: "muAging", label: "Friction gain with dwell Δμ", value: 0.3, step: 0.05 },
      { key: "agingTime", label: "Dwell time constant (s)", value: 0.4, step: 0.05 }, { key: "muRolling", label: "Rolling loss", value: 0.02, step: 0.005 },
      { key: "damping", label: "Damping (1/s)", value: 1.5, step: 0.1 },
      { key: "sweep", label: "Periods to classify (s)", value: "0.5, 1, 1.5, 2, 3, 4", type: "text" },
      { key: "dt", label: "Time step (s)", value: 0.02, step: 0.005 }, { key: "sample", label: "Output sample (s)", value: 0.1, step: 0.05 },
    ],
    measured: "CSV: t_s, x_mm, y_mm (tracked sphere position)",
    run(p, measured, progress) {
      const main = waveRun(p);
      const range = (a) => Math.max(...a) - Math.min(...a);
      const qsRange = range(main.qsx), yDev = Math.max(...main.qsy.map((v) => Math.abs(v - main.centre)));
      const periods = String(p.sweep).split(",").map(Number).filter((v) => v > 0);
      const regimes = periods.map((T, k) => {
        if (progress) progress((k + 1) / (periods.length + 1));
        const r = waveRun({ ...p, period: T, duration: Math.min(p.duration, 20) });
        const half = Math.floor(r.dx.length / 2);
        const late = r.dx.slice(half), total = range(r.dx), lateR = range(late);
        const regime = lateR > 100 ? "transport" : total > 20 ? "settles elsewhere" : "stationary";
        return { T, total, late: lateR, regime };
      });
      const summary = [
        { quantity: `Quasi-static X travel at T = ${p.period} s`, paper: "≈ 200 mm (transport regime)", sim: `${qsRange.toFixed(0)} mm`, status: status(qsRange, 120, 300) },
        { quantity: "Y deviation from the centreline", paper: "within 50 mm", sim: `${yDev.toFixed(0)} mm`, status: yDev <= 50 ? "match" : "differs" },
        { quantity: "Extended model regimes by period", paper: "transport (T ≈ 1 s) / settles / stationary (T > 2 s)", sim: regimes.map((r) => `${r.T}s: ${r.regime}`).join(", "), status: "info" },
      ];
      const series = [{ name: "X, quasi-static model", x: main.t, y: main.qsx }, { name: "X, extended model", x: main.t, y: main.dx, dash: "5 3" }, { name: "Y, quasi-static model", x: main.t, y: main.qsy, color: P.PALETTE[2] }];
      if (measured && measured.rows && measured.rows.length) series.push({ name: "X measured", x: measured.rows.map((r) => r[0]), y: measured.rows.map((r) => r[1]), line: false, markers: true, color: "#111" });
      return {
        summary,
        charts: [
          P.linePlot({ title: `Sphere position, T = ${p.period} s`, xlabel: "time (s)", ylabel: "position (mm)", series }),
          P.linePlot({ title: "Servo row dilation states", xlabel: "time (s)", ylabel: "α", ylim: [0.9, 2.1], series: main.groups.map((gA, k) => ({ name: `row ${k + 1} (col ${main.aCols[k]})`, x: main.t, y: gA })) }),
          P.linePlot({ title: "Extended model: travel vs wave period", xlabel: "period T (s)", ylabel: "X range (mm)", series: [{ name: "whole trial", x: regimes.map((r) => r.T), y: regimes.map((r) => r.total), markers: true }, { name: "second half", x: regimes.map((r) => r.T), y: regimes.map((r) => r.late), markers: true }] }),
        ],
        tables: [{ title: "Regimes (extended model)", columns: ["T (s)", "X range (mm)", "X range, 2nd half (mm)", "regime"], rows: regimes.map((r) => [r.T, r.total.toFixed(0), r.late.toFixed(0), r.regime]) }],
        field: main.field,
        data: { t: main.t, quasiStaticX: main.qsx, quasiStaticY: main.qsy, extendedX: main.dx, extendedY: main.dy },
        notes: [
          "The quasi-static prediction does not depend on T. That is the paper's point: it captures only the transport regime.",
          "Height model: by default each actuated cell's height servo raises it by the stroke × (α − 1). Passive cells interpolate through the dead band (≤ b of height change per cell), with the perimeter fixed to the support plate. The stroke is an assumption. The 'strip' option uses dilation alone; with full α 1↔2 commands that bulges the whole lattice (DO ≈ 12 cells), and the sphere runs to the edge.",
          "A small gravity baseline sag (a bowl, zero at the fixed perimeter) is added by default. The paper's model omits it (Sec. V-A); set it to 0 to reproduce that exactly.",
          "The extended model's friction parameters are uncalibrated placeholders. A static friction that grows with dwell time (foam contact aging) is one mechanism that makes slow waves fail to move the sphere. Fit it to the Fig. 9 data (upload a tracked trajectory) before reading regime boundaries from it.",
        ],
      };
    },
  });

  // High-fidelity cross-checks with the 3D contact solver (slower).
  def({
    id: "hifi-dieoff", figure: "Model check", title: "Die-off in the 3D contact model vs Eq. 1",
    highFidelity: true,
    description: "A 1×N chain in the 3D multibody pin-clearance model. Its pin play is set so that the angular backlash asin(play / site radius) equals Δϕ = arcsin(b/L). One end cell is driven and the others are free, and the reach is compared with Eq. 1. This tests the reduced-order model against the joint mechanics it abstracts.",
    params: [{ key: "bL", label: "b/L", value: PROTOTYPE.bL, step: 0.005 }, { key: "command", label: "Command step (°)", value: 18, step: 1 }, { key: "cells", label: "Chain length", value: 8, step: 1, integer: true }],
    run(p) {
      const Lt = node ? require("./lattice.js") : RAD.lattice, S = node ? require("./solver.js") : RAD.solver, A = node ? require("./analysis.js") : RAD.analysis;
      const geom0 = G.DEFAULT_GEOMETRY, dPhi = deadBand(p.bL);
      const play = geom0.siteRadius * Math.sin(dPhi * DEG);
      const lat = Lt.buildLattice({ rows: 1, cols: p.cells, q0: 45 * DEG, geometry: { pinDiameter: geom0.holeDiameter - play, hubPinDiameter: geom0.holeDiameter } });
      const s = S.createSolver(lat);
      s.setAllModes("free"); s.setMode(0, "driven");
      const ref = s.snapshot();
      s.setTarget(0, (45 + p.command) * DEG);
      s.settle(3000, 1e-6);
      const d = A.dieOff(s, ref, 0, 0.05 * DEG);
      const q = lat.cells.map((_, i) => (s.cellQ(i) - ref.th[2 * i + 1] + ref.th[2 * i] + lat.cells[i].driveOffset) / DEG);
      const predicted = dieOff(p.command, dPhi);
      return {
        summary: [
          { quantity: "Die-off, Eq. 1", paper: "—", sim: `${predicted} cells`, status: "info" },
          { quantity: "Die-off, 3D contact model", paper: "—", sim: `${d.radius} cells`, status: Math.abs(d.radius - predicted) <= 1 ? "match" : "differs" },
          { quantity: "Pin play used (mm)", paper: "—", sim: play.toFixed(2), status: "info" },
        ],
        charts: [P.linePlot({ title: "Rotation change along the chain", xlabel: "cell", ylabel: "Δq (°)", series: [{ name: "3D contact model", x: q.map((_, i) => i), y: q, markers: true }, { name: "Eq. 3 (grid)", x: q.map((_, i) => i), y: q.map((_, i) => Math.max(0, p.command - i * dPhi)), dash: "5 3" }] })],
        notes: ["The 3D model's cell is the V2 CAD cross pair, so its drive angle q is not the paper's θ. The comparison is of reach in cells, not of absolute angles. A mismatch means the joint geometry transmits rotation differently from a single dead band per joint."],
      };
    },
  });

  def({
    id: "hifi-hold", figure: "§IV-A", title: "Holding a 20 g load on a locked cell (3D contact model)",
    highFidelity: true,
    description: "A locked lattice with its perimeter anchored in XYZ, under gravity, with a 20 g (0.196 N) load on its centre cell. The deflection is the backlash give under the load. The paper reports shapes holding more than 20 g per cell. This runs the 3D solver, so it takes a few minutes.",
    params: [{ key: "n", label: "Lattice (n × n)", value: 4, step: 1, integer: true }, { key: "grams", label: "Load (g)", value: 20, step: 5 }],
    run(p) {
      const Lt = node ? require("./lattice.js") : RAD.lattice, S = node ? require("./solver.js") : RAD.solver;
      const lat = Lt.buildLattice({ rows: p.n, cols: p.n, q0: 45 * DEG, geometry: { pinDiameter: 3.0 } });
      const s = S.createSolver(lat, { gravity: 9810 });
      s.setAllModes("locked");
      for (const c of lat.cells) if (c.row === 0 || c.col === 0 || c.row === p.n - 1 || c.col === p.n - 1) s.anchor(c.id, true);
      const centre = lat.index.get(`${Math.floor(p.n / 2)},${Math.floor(p.n / 2)}`);
      s.settle(800, 2e-3);
      const z0 = s.state.z[centre];
      s.setLoad(centre, -p.grams * 9.81);
      s.settle(800, 2e-3);
      const z1 = s.state.z[centre];
      const held = s.state.mode.every((m) => m === "locked");
      return {
        summary: [
          { quantity: `Centre deflection under ${p.grams} g`, paper: "shape holds with > 20 g", sim: `${(z0 - z1).toFixed(2)} mm`, status: held ? "match" : "differs" },
          { quantity: "All locks held (no slip)", paper: "yes", sim: held ? "yes" : "no", status: held ? "match" : "differs" },
        ],
        notes: ["Locks are mechanical (unlimited holding torque), so the deflection is the joint slack taken up under the load, not a material compliance."],
      };
    },
  });

  // ---- running, CSV parsing, reports ---------------------------------------------------------
  function defaults(exp) { const o = {}; for (const q of exp.params) o[q.key] = q.value; return o; }
  function runExperiment(id, params = {}, measured = null, progress = null) {
    const exp = EXPERIMENTS.find((e) => e.id === id);
    if (!exp) throw new RangeError(`Unknown experiment ${id}`);
    const p = { ...defaults(exp), ...params };
    for (const q of exp.params) if (q.integer) p[q.key] = Math.round(Number(p[q.key]));
    const t0 = Date.now();
    const result = exp.run(p, measured, progress);
    return { id, figure: exp.figure, title: exp.title, description: exp.description, params: p, elapsedMs: Date.now() - t0, ...result };
  }

  // Numeric CSV -> { rows: [[...]], grids: [[[...]]] } (blank lines separate grids;
  // a non-numeric first column is kept as text).
  function parseMeasured(text) {
    const lines = String(text).split(/\r?\n/);
    const rows = [], grids = [[]];
    for (const raw of lines) {
      const l = raw.trim();
      if (!l) { if (grids[grids.length - 1].length) grids.push([]); continue; }
      if (l.startsWith("#")) continue;
      const cells = l.split(/[,;\t]+/).map((s) => s.trim());
      const nums = cells.map(Number);
      if (nums.slice(1).every(Number.isFinite) && (Number.isFinite(nums[0]) || cells.length > 1)) {
        const row = cells.map((s, i) => (Number.isFinite(nums[i]) ? nums[i] : s));
        if (row.slice(Number.isFinite(nums[0]) ? 0 : 1).every((v) => typeof v === "number")) { rows.push(row); grids[grids.length - 1].push(row.filter((v) => typeof v === "number")); }
      }
    }
    return { rows, grids: grids.filter((g) => g.length) };
  }

  function resultCSV(r) {
    const out = [`# ${r.figure}: ${r.title}`, "quantity,paper,simulation,status"];
    for (const s of r.summary || []) out.push([s.quantity, s.paper, s.sim, s.status].map((v) => `"${String(v).replace(/"/g, '""')}"`).join(","));
    for (const t of r.tables || []) { out.push("", `# ${t.title}`, t.columns.join(",")); for (const row of t.rows) out.push(row.join(",")); }
    if (r.data) { const keys = Object.keys(r.data); out.push("", `# data`, keys.join(",")); for (let i = 0; i < r.data[keys[0]].length; i += 1) out.push(keys.map((k) => r.data[k][i]).join(",")); }
    return out.join("\n");
  }

  function reportHTML(results, meta = {}) {
    const esc = (s) => String(s).replace(/[&<>]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;" }[c]));
    const counts = { match: 0, differs: 0, info: 0 };
    results.forEach((r) => (r.summary || []).forEach((s) => { counts[s.status] = (counts[s.status] || 0) + 1; }));
    const badge = (st) => `<span class="b ${st}">${st === "match" ? "matches paper" : st === "differs" ? "differs" : "info"}</span>`;
    const body = results.map((r) => `
<section id="${r.id}">
  <h2>${esc(r.figure)} — ${esc(r.title)}</h2>
  <p>${esc(r.description || "")}</p>
  <details><summary>Parameters</summary><code>${esc(JSON.stringify(r.params))}</code></details>
  <table><thead><tr><th>Quantity</th><th>Paper</th><th>Simulation</th><th></th></tr></thead><tbody>
  ${(r.summary || []).map((s) => `<tr><td>${esc(s.quantity)}</td><td>${esc(s.paper)}</td><td>${esc(s.sim)}</td><td>${badge(s.status)}</td></tr>`).join("")}
  </tbody></table>
  <div class="charts">${(r.charts || []).join("")}</div>
  ${(r.notes || []).map((n) => `<p class="note">${esc(n)}</p>`).join("")}
</section>`).join("");
    return `<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>RADs simulation report</title><style>
:root{--bg:#fff;--ink:#1d2330;--muted:#5d6677;--line:#d9dde4}
@media (prefers-color-scheme:dark){:root{--bg:#12151b;--ink:#e6e9ef;--muted:#9aa3b2;--line:#2c323d}}
body{background:var(--bg);color:var(--ink);font:14px/1.5 system-ui,-apple-system,Segoe UI,sans-serif;margin:0 auto;max-width:1100px;padding:24px 16px}
h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:28px 0 6px;border-top:1px solid var(--line);padding-top:16px}
table{border-collapse:collapse;width:100%;margin:8px 0}td,th{border-bottom:1px solid var(--line);padding:5px 8px;text-align:left;vertical-align:top}
.charts{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:12px}.note{color:var(--muted);font-size:13px}
.b{border-radius:10px;padding:1px 8px;font-size:12px;white-space:nowrap}.b.match{background:#d9f2e3;color:#14532d}.b.differs{background:#fde2d6;color:#7c2d12}.b.info{background:#e5e7eb;color:#374151}
code{font-size:12px;word-break:break-all}</style></head><body>
<h1>RADs simulation report</h1>
<p>${esc(meta.paper || "Reconfigurable Auxetic Devices (RADs): Engineered Backlash as a Source of Compliance in Soft Robotic Surfaces")}<br>
Generated ${esc(meta.date || new Date().toISOString())} by the RAD lattice simulator. ${counts.match} quantities match the paper, ${counts.differs} differ, and ${counts.info} are informational.</p>
<p class="note">These are predictions of the paper's reduced-order backlash model (Eqns. 1–5) and, for the "Model check" sections, of the 3D pin-clearance contact model. Assumptions the paper does not state are listed under each experiment.</p>
${body}</body></html>`;
  }

  RAD.paper = {
    PROTOTYPE, EXPERIMENTS, deadBand, dieOff, gapDisplacement, relu, thetaOfAlpha, alphaOfTheta,
    grid, propagate, stripHeights, inverseStrip, naca4, surfaceArea, heightGrid, maxCurvature,
    runExperiment, defaults, parseMeasured, resultCSV, reportHTML, rng,
  };
  if (node) module.exports = RAD.paper;
})(typeof window === "undefined" ? globalThis : window);
