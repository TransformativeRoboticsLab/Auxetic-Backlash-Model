// Design from a target shape: turn a molding surface someone needs (points,
// a mesh of an example product, or a built-in product) into a RAD lattice
// specification - cell size, backlash, axial play, plate and pin sizes,
// lattice extent, actuator spacing and the frame that sets the boundary.
//
// 1. Import. Every source becomes a height map z(x, y) on a regular grid,
//    centred on its footprint, with the footprint's long axis along x
//    (lattice columns). Point clouds and meshes are aligned by principal
//    axes; a mesh is rasterised from its top or bottom side (the face a
//    part is molded against).
// 2. Analysis. Footprint, depth, slopes, principal curvatures (the
//    second fundamental form of the graph surface) and the in-plane
//    dilation a flat sheet needs to cover it, lambda = (1 + |grad z|^2)^(1/4).
// 3. Sizing, each from a stated model:
//    - cell pitch p: a chord of length p on radius R deviates from the arc
//      by the sagitta p^2 / (8 R), so p <= sqrt(8 R tol), limited by the
//      cell counts the simulator and the hardware can take;
//    - turning per edge: neighbouring cells on curvature kappa must tilt by
//      theta = kappa p relative to each other;
//    - each pin joint tilts by at most min(alpha_max, e / r_c), with
//      alpha_max = 2 theta_plate(d, D, t) (pin_backlash_one_pager) and half
//      of the shared backlash budget |e|/b + |alpha|/alpha_max <= 1 kept for
//      in-plane play: this gives the smallest diametral backlash b = D - d
//      and axial play e that reach theta;
//    - free play per edge ~ 3 arcsin(b / r) (simulated die-off), which sets
//      how many free cells can follow one actuated cell;
//    - every cell's angle follows from lambda through the pair-closure pitch,
//      and the dilation range must fit the 28-62 deg travel.
// 4. Frame. Perimeter cells are anchored on posts standing on a base plate,
//    each post as tall as the target height over that cell: that is the
//    boundary condition the frame sets.
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});
  const node = typeof module !== "undefined" && module.exports;
  const G = node ? require("./geometry.js") : RAD.geometry;
  const I = node ? require("./inverse.js") : RAD.inverse;

  const DEG = Math.PI / 180;
  const BASE = G.DEFAULT_GEOMETRY;

  // ---- parsing ------------------------------------------------------------------
  // "x,y,z" rows (comma, tab, space or semicolon); header and comment lines skipped.
  function parseXYZ(text) {
    return I.parsePoints(text);
  }

  // Binary or ASCII STL -> Float64Array of triangles (9 numbers each).
  function parseSTL(buffer) {
    const bytes = buffer instanceof ArrayBuffer ? new Uint8Array(buffer) : new Uint8Array(buffer.buffer, buffer.byteOffset, buffer.byteLength);
    const dv = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    if (bytes.length >= 84) {
      const count = dv.getUint32(80, true);
      if (84 + 50 * count === bytes.length) {
        const out = new Float64Array(9 * count);
        for (let i = 0; i < count; i += 1) {
          const o = 84 + 50 * i + 12;
          for (let k = 0; k < 9; k += 1) out[9 * i + k] = dv.getFloat32(o + 4 * k, true);
        }
        return out;
      }
    }
    const text = typeof TextDecoder !== "undefined" ? new TextDecoder().decode(bytes) : Buffer.from(bytes).toString("utf8");
    const nums = [];
    const re = /vertex\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)/g;
    let m;
    while ((m = re.exec(text))) nums.push(Number(m[1]), Number(m[2]), Number(m[3]));
    if (!nums.length || nums.length % 9) throw new RangeError("Not a readable STL file");
    return Float64Array.from(nums);
  }

  // Wavefront OBJ (v / f lines, polygons fanned into triangles).
  function parseOBJ(text) {
    const v = [], tris = [];
    for (const raw of String(text).split(/\r?\n/)) {
      const l = raw.trim();
      if (l.startsWith("v ")) v.push(l.split(/\s+/).slice(1, 4).map(Number));
      else if (l.startsWith("f ")) {
        const ids = l.split(/\s+/).slice(1).map((s) => { const i = parseInt(s, 10); return i < 0 ? v.length + i : i - 1; });
        for (let k = 1; k + 1 < ids.length; k += 1) {
          for (const id of [ids[0], ids[k], ids[k + 1]]) { const p = v[id]; if (!p) throw new RangeError("OBJ face refers to a missing vertex"); tris.push(p[0], p[1], p[2]); }
        }
      }
    }
    if (!tris.length) throw new RangeError("No faces in OBJ file");
    return Float64Array.from(tris);
  }

  // ---- alignment ----------------------------------------------------------------
  // Re-express (x, y, z) samples with z up: `up` names the source axis that
  // becomes z ("z", "y" or "x"); scale converts source units to mm.
  function orient(p, up, scale) {
    const [x, y, z] = p;
    if (up === "y") return [x * scale, -z * scale, y * scale];
    if (up === "x") return [y * scale, z * scale, x * scale];
    return [x * scale, y * scale, z * scale];
  }

  // Rotation in the xy plane putting the footprint's long principal axis on x.
  function principalFrame(xs, ys) {
    let mx = 0, my = 0;
    for (let i = 0; i < xs.length; i += 1) { mx += xs[i]; my += ys[i]; }
    mx /= xs.length; my /= ys.length;
    let sxx = 0, syy = 0, sxy = 0;
    for (let i = 0; i < xs.length; i += 1) { const dx = xs[i] - mx, dy = ys[i] - my; sxx += dx * dx; syy += dy * dy; sxy += dx * dy; }
    const ang = 0.5 * Math.atan2(2 * sxy, sxx - syy);
    return { mx, my, c: Math.cos(ang), s: Math.sin(ang), angle: ang };
  }

  // ---- height maps ----------------------------------------------------------------
  // { nx, ny, x0, y0, dx, dy, z: Float64Array (row-major, j * nx + i), W, D, source }
  function emptyMap(W, D, res) {
    const n = Math.max(9, Math.min(res || 61, 121));
    const nx = W >= D ? n : Math.max(9, Math.round(n * W / D));
    const ny = W >= D ? Math.max(9, Math.round(n * D / W)) : n;
    return { nx, ny, x0: -W / 2, y0: -D / 2, dx: W / (nx - 1), dy: D / (ny - 1), z: new Float64Array(nx * ny), W, D };
  }

  function sampleMap(hm, x, y) {
    const fx = Math.max(0, Math.min(hm.nx - 1, (x - hm.x0) / hm.dx));
    const fy = Math.max(0, Math.min(hm.ny - 1, (y - hm.y0) / hm.dy));
    const i = Math.min(hm.nx - 2, Math.floor(fx)), j = Math.min(hm.ny - 2, Math.floor(fy));
    const a = fx - i, b = fy - j, z = hm.z, n = hm.nx;
    return (1 - a) * (1 - b) * z[j * n + i] + a * (1 - b) * z[j * n + i + 1] + (1 - a) * b * z[(j + 1) * n + i] + a * b * z[(j + 1) * n + i + 1];
  }

  // Fill cells without data from their nearest filled neighbours (repeated
  // 4-neighbour averaging), so a ragged footprint still gives a full grid.
  function fillHoles(hm, has) {
    const { nx, ny, z } = hm;
    for (let pass = 0; pass < nx + ny; pass += 1) {
      let missing = 0;
      const next = Uint8Array.from(has);
      for (let j = 0; j < ny; j += 1) {
        for (let i = 0; i < nx; i += 1) {
          const k = j * nx + i;
          if (has[k]) continue;
          let s = 0, c = 0;
          for (const [di, dj] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) {
            const ii = i + di, jj = j + dj;
            if (ii < 0 || jj < 0 || ii >= nx || jj >= ny || !has[jj * nx + ii]) continue;
            s += z[jj * nx + ii]; c += 1;
          }
          if (c) { z[k] = s / c; next[k] = 1; } else missing += 1;
        }
      }
      has.set(next);
      if (!missing) break;
    }
  }

  // 3x3 binomial smoothing (passes times); removes scan noise before curvature.
  function smoothMap(hm, passes = 1) {
    const { nx, ny } = hm;
    for (let p = 0; p < passes; p += 1) {
      const z = Float64Array.from(hm.z);
      for (let j = 0; j < ny; j += 1) {
        for (let i = 0; i < nx; i += 1) {
          let s = 0, w = 0;
          for (let dj = -1; dj <= 1; dj += 1) {
            for (let di = -1; di <= 1; di += 1) {
              const ii = i + di, jj = j + dj;
              if (ii < 0 || jj < 0 || ii >= nx || jj >= ny) continue;
              const wk = (di ? 1 : 2) * (dj ? 1 : 2);
              s += wk * z[jj * nx + ii]; w += wk;
            }
          }
          hm.z[j * nx + i] = s / w;
        }
      }
    }
    return hm;
  }

  // Height map from scattered points (already in mm, z up).
  function pointsToMap(points, opt = {}) {
    if (points.length < 3) throw new RangeError("Need at least 3 points");
    const xs = points.map((p) => p[0]), ys = points.map((p) => p[1]);
    const fr = opt.align === false ? { mx: 0, my: 0, c: 1, s: 0, angle: 0 } : principalFrame(xs, ys);
    const loc = points.map(([x, y, z]) => { const dx = x - fr.mx, dy = y - fr.my; return [dx * fr.c + dy * fr.s, -dx * fr.s + dy * fr.c, z]; });
    let xlo = Infinity, xhi = -Infinity, ylo = Infinity, yhi = -Infinity;
    for (const [x, y] of loc) { xlo = Math.min(xlo, x); xhi = Math.max(xhi, x); ylo = Math.min(ylo, y); yhi = Math.max(yhi, y); }
    const W = Math.max(1, xhi - xlo), D = Math.max(1, yhi - ylo);
    const hm = emptyMap(W, D, opt.res);
    const cx = (xlo + xhi) / 2, cy = (ylo + yhi) / 2;
    // Bin the points, then average each node's bin (inverse-distance within it).
    const sum = new Float64Array(hm.nx * hm.ny), wsum = new Float64Array(hm.nx * hm.ny);
    for (const [x, y, z] of loc) {
      const fx = (x - cx - hm.x0) / hm.dx, fy = (y - cy - hm.y0) / hm.dy;
      const i = Math.round(fx), j = Math.round(fy);
      if (i < 0 || j < 0 || i >= hm.nx || j >= hm.ny) continue;
      const w = 1 / (1e-3 + (fx - i) ** 2 + (fy - j) ** 2);
      sum[j * hm.nx + i] += w * z; wsum[j * hm.nx + i] += w;
    }
    const has = new Uint8Array(hm.nx * hm.ny);
    for (let k = 0; k < sum.length; k += 1) if (wsum[k] > 0) { hm.z[k] = sum[k] / wsum[k]; has[k] = 1; }
    fillHoles(hm, has);
    smoothMap(hm, opt.smooth ?? 1);
    hm.rotation = fr.angle;
    return hm;
  }

  // Height map from triangles: rasterise every triangle onto the grid and
  // keep the highest (side "top") or lowest (side "bottom") surface.
  function meshToMap(tris, opt = {}) {
    const up = opt.up || "z", scale = opt.scale ?? 1, side = opt.side || "top";
    const nt = tris.length / 9;
    if (!(nt >= 1)) throw new RangeError("Mesh has no triangles");
    const P = new Float64Array(tris.length);
    for (let k = 0; k < tris.length; k += 3) { const q = orient([tris[k], tris[k + 1], tris[k + 2]], up, scale); P[k] = q[0]; P[k + 1] = q[1]; P[k + 2] = q[2]; }
    // Align by the vertex footprint.
    const xs = [], ys = [];
    for (let k = 0; k < P.length; k += 3) { xs.push(P[k]); ys.push(P[k + 1]); }
    const fr = opt.align === false ? { mx: 0, my: 0, c: 1, s: 0, angle: 0 } : principalFrame(xs, ys);
    for (let k = 0; k < P.length; k += 3) {
      const dx = P[k] - fr.mx, dy = P[k + 1] - fr.my;
      P[k] = dx * fr.c + dy * fr.s; P[k + 1] = -dx * fr.s + dy * fr.c;
    }
    let xlo = Infinity, xhi = -Infinity, ylo = Infinity, yhi = -Infinity;
    for (let k = 0; k < P.length; k += 3) { xlo = Math.min(xlo, P[k]); xhi = Math.max(xhi, P[k]); ylo = Math.min(ylo, P[k + 1]); yhi = Math.max(yhi, P[k + 1]); }
    const W = Math.max(1, xhi - xlo), D = Math.max(1, yhi - ylo), cx = (xlo + xhi) / 2, cy = (ylo + yhi) / 2;
    const hm = emptyMap(W, D, opt.res);
    const best = new Float64Array(hm.nx * hm.ny).fill(side === "top" ? -Infinity : Infinity);
    for (let t = 0; t < nt; t += 1) {
      const o = 9 * t;
      const ax = P[o] - cx, ay = P[o + 1] - cy, az = P[o + 2];
      const bx = P[o + 3] - cx, by = P[o + 4] - cy, bz = P[o + 5];
      const qx = P[o + 6] - cx, qy = P[o + 7] - cy, qz = P[o + 8];
      const det = (by - qy) * (ax - qx) + (qx - bx) * (ay - qy);
      if (Math.abs(det) < 1e-12) continue; // seen edge-on from above
      const i0 = Math.max(0, Math.ceil((Math.min(ax, bx, qx) - hm.x0) / hm.dx)), i1 = Math.min(hm.nx - 1, Math.floor((Math.max(ax, bx, qx) - hm.x0) / hm.dx));
      const j0 = Math.max(0, Math.ceil((Math.min(ay, by, qy) - hm.y0) / hm.dy)), j1 = Math.min(hm.ny - 1, Math.floor((Math.max(ay, by, qy) - hm.y0) / hm.dy));
      for (let j = j0; j <= j1; j += 1) {
        const y = hm.y0 + j * hm.dy;
        for (let i = i0; i <= i1; i += 1) {
          const x = hm.x0 + i * hm.dx;
          const l1 = ((by - qy) * (x - qx) + (qx - bx) * (y - qy)) / det;
          const l2 = ((qy - ay) * (x - qx) + (ax - qx) * (y - qy)) / det;
          const l3 = 1 - l1 - l2;
          if (l1 < -1e-9 || l2 < -1e-9 || l3 < -1e-9) continue;
          const z = l1 * az + l2 * bz + l3 * qz, k = j * hm.nx + i;
          if (side === "top" ? z > best[k] : z < best[k]) best[k] = z;
        }
      }
    }
    const has = new Uint8Array(hm.nx * hm.ny);
    for (let k = 0; k < best.length; k += 1) if (Number.isFinite(best[k])) { hm.z[k] = best[k]; has[k] = 1; }
    if (!has.some((v) => v)) throw new RangeError("Mesh has no surface facing the chosen side");
    fillHoles(hm, has);
    smoothMap(hm, opt.smooth ?? 1);
    hm.rotation = fr.angle;
    // A part is molded against its bottom side from below: report that face
    // as seen from the mold, i.e. mirrored in z so it reads as a cavity.
    if (side === "bottom") for (let k = 0; k < hm.z.length; k += 1) hm.z[k] = -hm.z[k];
    return hm;
  }

  // Height map of an analytic surface z = f(x, y) over W x D mm.
  function functionToMap(f, W, D, res) {
    const hm = emptyMap(W, D, res);
    for (let j = 0; j < hm.ny; j += 1) for (let i = 0; i < hm.nx; i += 1) hm.z[j * hm.nx + i] = f(hm.x0 + i * hm.dx, hm.y0 + j * hm.dy);
    return hm;
  }

  // ---- example products -----------------------------------------------------------
  // Real-size molding surfaces (mm). Each is the face the part is formed on.
  const PRODUCTS = {
    dish: {
      name: "Shallow dish (Ø300, 30 deep)", W: 300, D: 300,
      note: "Spherical cavity (radius 390 mm) over the whole square: one curvature everywhere, so the dilation grows evenly toward the centre.",
      f: (x, y) => { const R = (150 * 150 + 30 * 30) / (2 * 30); return -(Math.sqrt(R * R - x * x - y * y) - (R - 30)); },
    },
    seat: {
      name: "Contoured seat pan (420 x 400)", W: 420, D: 400,
      note: "Saddle-like: dished front to back, raised thigh rolls at the sides (mixed Gaussian curvature).",
      f: (x, y) => { const u = x / 210, v = y / 200; return -18 * (1 - v * v) + 22 * Math.pow(Math.abs(u), 3) - 6 * v; },
    },
    door: {
      name: "Car door skin section (600 x 400)", W: 600, D: 400,
      note: "Large radii (about 1.5 m and 3 m): small cells are not needed, backlash can stay tight.",
      f: (x, y) => -(x * x) / (2 * 1500) - (y * y) / (2 * 3000),
    },
    wing: {
      name: "Wing skin panel (chord 300 x span 400)", W: 400, D: 300,
      note: "Upper surface of a NACA 2412 section along y, constant along the span x: single curvature, sharpest at the leading edge.",
      f: (x, y) => {
        const c = 300, xc = Math.max(0, Math.min(1, (y + 150) / c)), t = 0.12, m = 0.02, p = 0.4;
        const yt = 5 * t * (0.2969 * Math.sqrt(xc) - 0.126 * xc - 0.3516 * xc * xc + 0.2843 * xc ** 3 - 0.1015 * xc ** 4);
        const yc = xc < p ? (m / (p * p)) * (2 * p * xc - xc * xc) : (m / ((1 - p) ** 2)) * (1 - 2 * p + 2 * p * xc - xc * xc);
        return c * (yc + yt);
      },
    },
    helmet: {
      name: "Helmet shell crown (260 x 220, 35 high)", W: 260, D: 220,
      note: "Deep doubly curved shell: the most dilation of the examples, close to the limit of RAD cell travel.",
      f: (x, y) => { const u = x / 130, v = y / 110; return 35 * (1 - 0.5 * (u * u + v * v)); },
    },
    hull: {
      name: "Boat hull section (800 x 500)", W: 800, D: 500,
      note: "V-shaped bottom softened to a keel radius, flaring toward the chines.",
      f: (x, y) => { const v = y / 250; return 70 * Math.sqrt(v * v + 0.04) - 0.00004 * x * x; },
    },
  };

  function productMap(key, res) {
    const p = PRODUCTS[key];
    if (!p) throw new RangeError(`Unknown product ${key}`);
    const hm = functionToMap(p.f, p.W, p.D, res);
    hm.source = p.name;
    return hm;
  }

  // ---- analysis ---------------------------------------------------------------------
  function percentile(values, q) {
    if (!values.length) return 0;
    const s = Float64Array.from(values).sort();
    return s[Math.min(s.length - 1, Math.floor(q * (s.length - 1)))];
  }

  function analyzeMap(hm) {
    const { nx, ny, dx, dy, z } = hm;
    const at = (i, j) => z[j * nx + i];
    let zlo = Infinity, zhi = -Infinity;
    for (const v of z) { zlo = Math.min(zlo, v); zhi = Math.max(zhi, v); }
    const kmax = [], kAbs = [], gauss = [], slopes = [], lambdas = [];
    for (let j = 1; j < ny - 1; j += 1) {
      for (let i = 1; i < nx - 1; i += 1) {
        const hx = (at(i + 1, j) - at(i - 1, j)) / (2 * dx), hy = (at(i, j + 1) - at(i, j - 1)) / (2 * dy);
        const hxx = (at(i + 1, j) - 2 * at(i, j) + at(i - 1, j)) / (dx * dx);
        const hyy = (at(i, j + 1) - 2 * at(i, j) + at(i, j - 1)) / (dy * dy);
        const hxy = (at(i + 1, j + 1) - at(i - 1, j + 1) - at(i + 1, j - 1) + at(i - 1, j - 1)) / (4 * dx * dy);
        const g2 = 1 + hx * hx + hy * hy;
        const K = (hxx * hyy - hxy * hxy) / (g2 * g2);
        const H = ((1 + hx * hx) * hyy - 2 * hx * hy * hxy + (1 + hy * hy) * hxx) / (2 * Math.pow(g2, 1.5));
        const disc = Math.sqrt(Math.max(0, H * H - K));
        const k1 = H + disc, k2 = H - disc;
        kmax.push(Math.max(Math.abs(k1), Math.abs(k2)));
        kAbs.push(Math.abs(k1), Math.abs(k2));
        gauss.push(K);
        slopes.push(Math.atan(Math.sqrt(hx * hx + hy * hy)));
        lambdas.push(Math.pow(g2, 0.25));
      }
    }
    const kappaMax = Math.max(0, ...kmax), kappa95 = percentile(kmax, 0.95);
    return {
      W: hm.W, D: hm.D, depth: zhi - zlo, zMin: zlo, zMax: zhi,
      slopeMaxDeg: Math.max(0, ...slopes) / DEG,
      kappaMax, kappa95, rMin: kappaMax > 1e-9 ? 1 / kappaMax : Infinity, r95: kappa95 > 1e-9 ? 1 / kappa95 : Infinity,
      gaussMin: Math.min(0, ...gauss), gaussMax: Math.max(0, ...gauss),
      lambdaMax: Math.max(1, ...lambdas),
      doublyCurved: percentile(gauss.map(Math.abs), 0.9) * Math.max(hm.W, hm.D) ** 2 > 0.05,
    };
  }

  // ---- sizing -------------------------------------------------------------------------
  // Cell geometry scaled from the V2 CAD cell (site radius 22.1 mm).
  function scaledGeometry(siteRadius, extra = {}) {
    const s = siteRadius / BASE.siteRadius;
    return {
      siteRadius, armWidth: BASE.armWidth * s, padRadius: BASE.padRadius * s, hubRadius: BASE.hubRadius * s,
      thickness: extra.thickness ?? Math.max(1.5, BASE.thickness * s),
      pinDiameter: extra.pinDiameter ?? Math.max(1.0, 3.0 * s),
      holeDiameter: extra.holeDiameter ?? Math.max(1.0, 3.0 * s) + 0.4,
      pinAxialPlay: extra.pinAxialPlay ?? 0.5,
      hubHoleDiameter: null, hubPinDiameter: null,
    };
  }

  const PITCH_PER_RADIUS = I.pitchOf(45 * DEG, BASE) / BASE.siteRadius; // pitch at 45 deg / site radius
  const TRAVEL = I.pitchOf(62 * DEG, BASE) / I.pitchOf(28 * DEG, BASE); // largest dilation ratio in 28-62 deg

  // Smallest diametral backlash whose floating-pin tilt 2 theta_plate(d, d + b, t) reaches alpha.
  function backlashForTilt(alpha, d, t) {
    if (alpha <= 0) return 0;
    let lo = 0, hi = d;
    if (2 * G.plateTiltLimit(d, d + hi, t) < alpha) return Infinity;
    for (let k = 0; k < 60; k += 1) { const m = 0.5 * (lo + hi); if (2 * G.plateTiltLimit(d, d + m, t) < alpha) lo = m; else hi = m; }
    return hi;
  }

  const DEFAULT_LIMITS = Object.freeze({
    tolerance: 1.0, // mm, chord (sagitta) error allowed between cell centres
    maxCells: 30, // per side (simulator limit)
    minCellsAcross: 4, // at least this many cells across the short side
    minSiteRadius: 8, // mm, smallest cell that can be made with pins
    maxSiteRadius: 60, // mm
    minBacklash: 0.1, // mm, smallest diametral clearance worth specifying
    budgetShare: 0.5, // share of the joint backlash budget given to tilt
    maxAxialPlayRatio: 0.5, // axial play at most this fraction of the plate thickness
  });

  function recommend(analysis, limits = {}) {
    const L = { ...DEFAULT_LIMITS, ...limits };
    const a = analysis, notes = [], warnings = [];
    const short = Math.min(a.W, a.D), long = Math.max(a.W, a.D);
    // Pitch from the chord error on the design curvature (95th percentile, so
    // one noisy sample does not set the whole lattice).
    const kDesign = Math.max(a.kappa95, 1e-6);
    const pAccuracy = Math.sqrt(8 * L.tolerance / kDesign);
    const pCountMin = long / L.maxCells; // fewer than maxCells along the long side
    const pCountMax = short / L.minCellsAcross;
    const pFabMin = L.minSiteRadius * PITCH_PER_RADIUS, pFabMax = L.maxSiteRadius * PITCH_PER_RADIUS;
    let pitch = Math.min(pAccuracy, pCountMax, pFabMax);
    let limitedBy = pitch === pAccuracy ? "chord accuracy" : pitch === pCountMax ? "cells across the part" : "largest cell";
    if (pitch < Math.max(pCountMin, pFabMin)) {
      const floor = Math.max(pCountMin, pFabMin);
      if (pAccuracy < floor) warnings.push(`Reaching ${L.tolerance} mm chord error would need ${pAccuracy.toFixed(1)} mm cells; the lattice is limited to ${floor.toFixed(1)} mm (${pCountMin >= pFabMin ? `${L.maxCells} cells per side` : "smallest buildable cell"}), so expect about ${((floor * floor * kDesign) / 8).toFixed(2)} mm chord error.`);
      pitch = floor;
      limitedBy = pCountMin >= pFabMin ? "cell count" : "smallest cell";
    }
    const siteRadius = pitch / PITCH_PER_RADIUS;
    const geom = scaledGeometry(siteRadius);
    const t = geom.thickness, d = geom.pinDiameter, rc = geom.padRadius;
    // Joint tilt needed: neighbours on curvature kappa turn by kappa * pitch.
    const thetaDesign = kDesign * pitch, thetaPeak = a.kappaMax * pitch;
    const need = thetaDesign / L.budgetShare;
    let b = Math.max(L.minBacklash, backlashForTilt(need, d, t));
    // The preload limit e / r_c is separate from the backlash budget: 20% margin.
    let e = Math.max(0.05, 1.2 * thetaDesign * rc);
    const eMax = L.maxAxialPlayRatio * t;
    if (!Number.isFinite(b) || b > 0.5 * d) {
      warnings.push(`The curvature needs more tilt per joint (${(need / DEG).toFixed(1)}°) than a pin can give at this cell size; use smaller cells or a thinner plate.`);
      b = Number.isFinite(b) ? Math.min(b, 0.5 * d) : 0.5 * d;
    }
    if (e > eMax) { warnings.push(`Axial play ${e.toFixed(2)} mm exceeds ${(100 * L.maxAxialPlayRatio).toFixed(0)}% of the ${t.toFixed(1)} mm plate; the preload limit e/r_c will cap tilt at ${((eMax / rc) / DEG).toFixed(1)}°.`); e = eMax; }
    // Round to buildable values.
    b = Math.ceil(b * 20) / 20; e = Math.ceil(e * 20) / 20;
    geom.holeDiameter = Math.round((d + b) * 100) / 100;
    geom.pinAxialPlay = e;
    const alphaMax = G.jointTiltLimit(geom), preload = G.preloadTiltLimit(geom);
    const tiltCap = Math.min(alphaMax, preload);
    if (thetaPeak > tiltCap) notes.push(`The sharpest spot (radius ${a.rMin.toFixed(0)} mm) asks for ${(thetaPeak / DEG).toFixed(1)}° per joint, over the ${(tiltCap / DEG).toFixed(1)}° limit: it will be rounded off there.`);
    // Lattice extent.
    const cols = Math.max(2, Math.min(L.maxCells, Math.round(a.W / pitch)));
    const rows = Math.max(2, Math.min(L.maxCells, Math.round(a.D / pitch)));
    // Dilation and actuation.
    const feasible = a.lambdaMax <= TRAVEL;
    if (!feasible) warnings.push(`The surface needs ${((a.lambdaMax - 1) * 100).toFixed(1)}% in-plane stretch, beyond the ${((TRAVEL - 1) * 100).toFixed(0)}% a RAD cell gives between 28° and 62°; steep areas will not be reached.`);
    const playPerEdge = 3 * Math.asin(Math.min(1, b / siteRadius)); // simulated free play per edge
    // Angle change between neighbours from the dilation gradient.
    const dq = dilationAngleSpread(a, pitch);
    const spacing = dq.perCell > 1e-9 ? Math.max(1, Math.min(3, 1 + Math.floor(playPerEdge / dq.perCell))) : 3;
    const interior = Math.max(0, (rows - 2) * (cols - 2));
    const perimeter = rows * cols - interior;
    const actuators = spacing === 1 ? interior : Math.max(1, Math.ceil((rows - 2) / spacing) * Math.ceil((cols - 2) / spacing));
    const pins = 2 * ((rows - 1) * cols + rows * (cols - 1));
    // Mold, lock, correct (RLABS): the frame sets the boundary heights, the
    // sheet is pressed onto a master of the surface, every cell is locked at
    // the angle it took, and the actuated cells correct the spring-back.
    // Free-form shaping (boundary + dilation only) leaves the interior where
    // the dilation buckling and gravity put it, which is far less accurate.
    const strategy = "mold";
    if (a.doublyCurved) notes.push("Doubly curved: the sheet has to change its in-plane metric, which the cells do by dilating as they are pressed onto the master; the frame holds the boundary heights.");
    else notes.push("Singly curved (developable): the sheet bends without stretching, so the frame and the press do most of the work and the actuated cells mainly trim errors.");
    return {
      schema: "rad-design.v1",
      limits: L,
      pitch, siteRadius, limitedBy,
      geometry: geom,
      backlash: b, axialPlay: e, thickness: t, pinDiameter: d, holeDiameter: geom.holeDiameter,
      angularBacklashDeg: Math.asin(Math.min(1, b / siteRadius)) / DEG,
      tiltNeededDeg: thetaDesign / DEG, tiltPeakDeg: thetaPeak / DEG, tiltCapDeg: tiltCap / DEG,
      alphaMaxDeg: alphaMax / DEG, preloadDeg: preload / DEG,
      chordErrorMm: (pitch * pitch * kDesign) / 8,
      rows, cols, cells: rows * cols, pins, anchors: perimeter, actuators, actuatorSpacing: spacing,
      dilation: { lambdaMax: a.lambdaMax, travel: TRAVEL, feasible, angleSpreadDeg: dq.totalDeg, perCellDeg: dq.perCell / DEG },
      playPerEdgeDeg: playPerEdge / DEG,
      boundary: "perimeter", strategy,
      notes, warnings,
    };
  }

  // Angle spread the dilation field asks for: largest lambda maps to the
  // 62 deg end of travel; per-cell gradient from slope change over one pitch.
  function dilationAngleSpread(a, pitch) {
    const qBase = I.angleOfPitch(I.pitchOf(62 * DEG, BASE) / Math.min(a.lambdaMax, TRAVEL), BASE);
    const qTop = I.angleOfPitch(I.pitchOf(qBase, BASE) * Math.min(a.lambdaMax, TRAVEL), BASE);
    const total = Math.max(0, qTop - qBase);
    // lambda changes fastest where curvature is highest: d lambda / ds ~ (1/2) |grad h| kappa (small slopes).
    const slope = Math.tan(Math.min(80, a.slopeMaxDeg) * DEG);
    const dLambda = 0.5 * slope * a.kappa95 * pitch / Math.pow(1 + slope * slope, 0.75);
    const dpdq = (I.pitchOf(qBase + 0.5 * DEG, BASE) - I.pitchOf(qBase - 0.5 * DEG, BASE)) / DEG;
    const perCell = dpdq > 0 ? (dLambda * I.pitchOf(qBase, BASE)) / dpdq : 0;
    return { totalDeg: total / DEG, perCell };
  }

  // ---- frame ------------------------------------------------------------------------------
  // Posts under the anchored cells of a plan, on a base plate below the target.
  function framePlan(lattice, plan, opt = {}) {
    const t = lattice.geom.thickness;
    const anchors = plan.anchors.map((a) => {
      const c = lattice.cells[a.cell];
      return { cell: a.cell, row: c.row, col: c.col, x: c.init.x, y: c.init.y, z: a.z - 0.5 * t };
    });
    let zlo = Infinity;
    for (const a of anchors) zlo = Math.min(zlo, a.z);
    const clearance = opt.clearance ?? Math.max(15, 3 * t);
    const baseZ = (Number.isFinite(zlo) ? zlo : 0) - clearance;
    return { baseZ, plate: 0.6 * t + 4, anchors: anchors.map((a) => ({ ...a, postHeight: a.z - baseZ })) };
  }

  // Target spec for the inverse module (lattice frame u = x, v = y, mm).
  function targetSpec(hm, zOffset = 0) {
    return {
      type: "heightmap",
      heightmap: { nx: hm.nx, ny: hm.ny, x0: hm.x0, y0: hm.y0, dx: hm.dx, dy: hm.dy, z: Array.from(hm.z, (v) => Math.round((v - zOffset) * 1000) / 1000) },
    };
  }

  // Height offset that puts the anchored (perimeter) cells of a rows x cols
  // lattice of the given pitch at z = 0 on average, so the frame moves the
  // anchors as little as possible. Without a lattice: the map's own edge.
  function perimeterMean(hm, rows, cols, pitch) {
    let s = 0, c = 0;
    if (rows && cols && pitch) {
      for (let r = 0; r < rows; r += 1) {
        for (let q = 0; q < cols; q += 1) {
          if (r > 0 && r < rows - 1 && q > 0 && q < cols - 1) continue;
          s += sampleMap(hm, (q - (cols - 1) / 2) * pitch, (r - (rows - 1) / 2) * pitch); c += 1;
        }
      }
      return s / c;
    }
    for (let i = 0; i < hm.nx; i += 1) { s += hm.z[i] + hm.z[(hm.ny - 1) * hm.nx + i]; c += 2; }
    for (let j = 1; j < hm.ny - 1; j += 1) { s += hm.z[j * hm.nx] + hm.z[j * hm.nx + hm.nx - 1]; c += 2; }
    return s / c;
  }

  // One call: source -> height map -> analysis -> recommendation.
  function designFromMap(hm, limits) {
    const analysis = analyzeMap(hm);
    const rec = recommend(analysis, limits);
    const zOffset = perimeterMean(hm, rec.rows, rec.cols, rec.pitch);
    return { heightmap: hm, analysis, recommendation: rec, zOffset, target: targetSpec(hm, zOffset) };
  }

  RAD.design = {
    PRODUCTS, DEFAULT_LIMITS, PITCH_PER_RADIUS, TRAVEL,
    parseXYZ, parseSTL, parseOBJ, orient, pointsToMap, meshToMap, functionToMap, productMap, sampleMap, smoothMap,
    analyzeMap, recommend, scaledGeometry, backlashForTilt, framePlan, targetSpec, perimeterMean, designFromMap,
  };
  if (node) module.exports = RAD.design;
})(typeof window === "undefined" ? globalThis : window);
