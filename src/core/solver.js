// 3D constraint solver for RAD lattices with pin-hole backlash, body contact,
// gravity and constraint forces.
//
// Bodies: every cell has two rigid crosses, a bottom (lower) and a top
// (upper) plate. Each body has 6 generalised coordinates: centre (x, y, z),
// tilt increments (wx, wy) about world X and Y accumulated in a rotation
// matrix T, and its in-plane angle theta about its own normal. The two
// crosses of a cell are joined by the centre (hub) pin, so they can be
// off-angle from one another within that pin's backlash.
//
// Every pin joint - the hub pin of a cell and the two pins on each
// neighbour edge - joins a top plate P resting on a bottom plate Q and uses
// the pin-in-hole backlash law (pin_backlash_one_pager):
//   theta_max = arccos(d / sqrt(D^2 + t^2)) - arctan(t / D)  per plate
//   alpha_max = theta_max(t1) + theta_max(t2)                 floating pin
//   |e| / b + |alpha| / alpha_max <= 1     lateral play and tilt share b = D - d
//   |alpha| <= e_ax / r_c                  axial preload limit
//   0 <= separation <= e_ax                plates stay stacked on the pin
// where e is the in-plane offset of the two hole centres and alpha the angle
// between the two plates. With b = 0 a joint is a rigid revolute.
//
// Other constraints
//   body contact   same-layer crosses of different cells do not interpenetrate
//   servo          thetaTop - thetaBottom - offset = setpoint, |torque| <= stall torque
//   dilation lock  same with the held angle, slips above the holding torque
//   free joint     holds its angle against up to the friction torque, then slips
//   joint limits   qMin <= q <= qMax for free cells
//   anchors        bottom plate of a cell fixed in XY, XYZ, or clamped (also tilt)
//
// Each substep is an implicit, constrained step
//   min 1/(2 tau) dx^T M dx - f^T dx   s.t. linearised constraints,
// i.e. the projection of the predicted pose x + tau M^-1 f (+ h v when
// dynamic) onto the feasible set. Quasi-static: tau is a pseudo-time and
// velocity is discarded, so passive bodies stay put while clearance allows
// (rate-independent play). Dynamic: tau = h^2 with velocity carried over.
// The multipliers divided by tau are the constraint forces; at rest they
// balance gravity and applied loads exactly.
// Units: mm, kg, s -> forces in mN, moments in mN mm.
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});
  const node = typeof module !== "undefined" && module.exports;
  const G = node ? require("./geometry.js") : RAD.geometry;

  const DEG = Math.PI / 180;
  const MODES = ["driven", "free", "locked"];
  const BDOF = 6; // per body: x y z wx wy theta
  const MAXNZ = 12;

  const DEFAULT_PARAMS = Object.freeze({
    mode: "quasistatic", // or "dynamic"
    substeps: 8,
    tolerance: 1e-4, // mm, accepted constraint violation
    sqpPasses: 4, // linearise/solve passes per substep (x3 when thorough)
    cgIterations: 3000, // CG cap per active-set round
    activeSetRounds: 40, // primal-dual active-set rounds per QP
    qpRegularization: 1e-4, // added to the Jacobi-scaled dual diagonal; keeps redundant pin
                            // loops conditioned (without it free plates jitter along their pins)
    maxPassStep: 2.0, // mm (and maxPassStep / siteRadius rad): trust region per QP pass
    stallBisections: 6, // halvings of a servo step before it stalls
    contacts: true,
    contactMargin: 1.0, // mm, broadphase speculative distance
    driveRate: 0.25 * DEG, // max servo set-point change per substep
    qMin: 10 * DEG,
    qMax: 80 * DEG,
    gravity: 0, // mm/s^2 (9810 = Earth), acts once a cell is anchored in Z
    cellMass: 0.012, // kg per cell (two PLA crosses, half each)
    qsTau: 5e-6, // s^2, quasi-static pseudo-time: gravity moves a free body g*tau ~ 0.05 mm per
                 // substep; forces are exact at rest, pseudo-inertia M dx/tau while moving
    damping: 8, // 1/s, dynamic mode
    jointStiffness: 0, // N/mm; 0 = rigid pins/contacts (indeterminate forces take the
                       // minimum-norm split), > 0 = elastic joints
    buckleSeed: 1.0, // mm; smallest out-of-plane trial offset of an anchored sheet (0 = no branch search)
    buckleGrowth: 4, // trial offsets grow by this factor ...
    buckleMaxSeed: 16, // ... up to this amplitude, mm
    buckleDirection: 1, // +1 pop up, -1 pop down: tried first from a flat sheet
    servoStallTorque: 180, // N mm, driven cells (micro servo ~1.8 kg cm)
    lockHoldingTorque: Infinity, // N mm, dilation-locked cells slip above this (mechanical lock)
    freeFriction: 2, // N mm, backdrive friction of free cells (0 = frictionless)
    anchorRate: 0.1, // mm per substep: anchors with a goal move toward it at most this fast
    substepBudget: 40000, // CG iterations one substep may spend on attempts before it falls back
  });

  function segmentClosest(p1, q1, p2, q2, out) {
    // Ericson, Real-Time Collision Detection, 5.1.9
    const d1x = q1[0] - p1[0], d1y = q1[1] - p1[1];
    const d2x = q2[0] - p2[0], d2y = q2[1] - p2[1];
    const rx = p1[0] - p2[0], ry = p1[1] - p2[1];
    const a = d1x * d1x + d1y * d1y, e = d2x * d2x + d2y * d2y, f = d2x * rx + d2y * ry;
    let s, t;
    if (a <= 1e-12 && e <= 1e-12) { s = 0; t = 0; }
    else if (a <= 1e-12) { s = 0; t = Math.min(1, Math.max(0, f / e)); }
    else {
      const c = d1x * rx + d1y * ry;
      if (e <= 1e-12) { t = 0; s = Math.min(1, Math.max(0, -c / a)); }
      else {
        const b = d1x * d2x + d1y * d2y, denom = a * e - b * b;
        s = denom > 1e-12 ? Math.min(1, Math.max(0, (b * f - c * e) / denom)) : 0;
        t = (b * s + f) / e;
        if (t < 0) { t = 0; s = Math.min(1, Math.max(0, -c / a)); }
        else if (t > 1) { t = 1; s = Math.min(1, Math.max(0, (b - c) / a)); }
      }
    }
    out[0] = p1[0] + d1x * s; out[1] = p1[1] + d1y * s;
    out[2] = p2[0] + d2x * t; out[3] = p2[1] + d2y * t;
    return out;
  }

  // T <- Rot(w) T for a rotation vector w = (wx, wy, 0) (Rodrigues).
  function rotateTilt(T, o, wx, wy) {
    const ang = Math.hypot(wx, wy);
    if (ang < 1e-15) return;
    const kx = wx / ang, ky = wy / ang, c = Math.cos(ang), s = Math.sin(ang), v = 1 - c;
    const R = [
      c + kx * kx * v, kx * ky * v, ky * s,
      kx * ky * v, c + ky * ky * v, -kx * s,
      -ky * s, kx * s, c,
    ];
    const M = T.slice(o, o + 9);
    for (let r = 0; r < 3; r += 1) {
      for (let col = 0; col < 3; col += 1) {
        T[o + 3 * r + col] = R[3 * r] * M[col] + R[3 * r + 1] * M[3 + col] + R[3 * r + 2] * M[6 + col];
      }
    }
  }

  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

  function createSolver(lattice, overrides = {}) {
    const params = { ...DEFAULT_PARAMS, ...overrides };
    const geom = lattice.geom;
    const n = lattice.cells.length;
    const nb = 2 * n; // body b = 2 * cell + layer (0 bottom, 1 top)
    const nd = BDOF * nb;
    const prims = G.crossPrimitives(geom);
    const boundR = G.boundingRadius(geom);
    const t = geom.thickness;

    // Body state.
    const bx = new Float64Array(nb), by = new Float64Array(nb), bz = new Float64Array(nb);
    const T = new Float64Array(9 * nb);
    const th = new Float64Array(nb);
    const vel = new Float64Array(nd);
    // Cell state (derived: midpoint of the two crosses = the layer interface).
    const x = new Float64Array(n), y = new Float64Array(n), z = new Float64Array(n);
    const mode = new Array(n).fill("driven");
    const target = new Float64Array(n);
    const setpoint = new Float64Array(n);
    const held = new Float64Array(n);
    const load = new Float64Array(n); // applied vertical force per cell, mN (+ up)
    const anchors = new Map(); // cellId -> { x, y, z, lockZ, clamp, T } of the bottom plate
    const offset = lattice.cells.map((c) => c.driveOffset);

    lattice.cells.forEach((c, i) => {
      for (let layer = 0; layer < 2; layer += 1) {
        const b = 2 * i + layer;
        bx[b] = c.init.x; by[b] = c.init.y; bz[b] = layer ? t / 2 : -t / 2;
        T[9 * b] = 1; T[9 * b + 4] = 1; T[9 * b + 8] = 1;
      }
      th[2 * i] = c.init.lower; th[2 * i + 1] = c.init.upper;
      target[i] = setpoint[i] = held[i] = lattice.q0;
    });

    // ---- joints -------------------------------------------------------------
    // P = top plate, Q = bottom plate; local points are hole centres on the
    // touching faces (z = -t/2 on a top plate's underside, +t/2 on top of a
    // bottom plate).
    const joints = [];
    const jointGeom = (kind) => ({
      b: G.jointBacklash(geom, kind),
      alphaMax: G.jointTiltLimit(geom, kind),
      preload: G.preloadTiltLimit(geom, kind),
      axial: Math.max(0, geom.pinAxialPlay ?? 0),
      rc: kind === "hub" ? geom.hubRadius : geom.padRadius,
    });
    const hubG = jointGeom("hub"), armG = jointGeom("arm");
    lattice.cells.forEach((c, i) => {
      joints.push({ id: joints.length, kind: "hub", cell: i, P: 2 * i + 1, Q: 2 * i, lp: [0, 0, -t / 2], lq: [0, 0, t / 2], g: hubG });
    });
    const pinJoint = new Int32Array(lattice.pins.length);
    for (const pin of lattice.pins) {
      const aTop = (pin.bodyA & 1) === 1;
      const P = aTop ? pin.bodyA : pin.bodyB, Q = aTop ? pin.bodyB : pin.bodyA;
      const lp = aTop ? pin.localA : pin.localB, lq = aTop ? pin.localB : pin.localA;
      pinJoint[pin.id] = joints.length;
      joints.push({ id: joints.length, kind: "pin", pin: pin.id, edge: pin.edge, P, Q, lp: [lp[0], lp[1], -t / 2], lq: [lq[0], lq[1], t / 2], g: armG });
    }

    // Force outputs of the last substep (mN, mN mm).
    const jointForce = new Float64Array(3 * joints.length); // on the top plate, world frame
    const jointMoment = new Float64Array(joints.length); // tilt (preload / budget) moment
    const servoTorque = new Float64Array(n);
    const genForce = new Float64Array(nd); // J^T lambda / tau
    const reaction = new Float64Array(3 * n); // anchor force on the cell
    const pinForce = new Float64Array(3 * lattice.pins.length); // view of jointForce for the edge pins
    const tiltMoment = new Float64Array(lattice.edges.length); // summed pin moments per edge
    let contactForces = [];

    let contacts = [];
    let contactsValid = false;
    const detX = new Float64Array(nb), detY = new Float64Array(nb), detZ = new Float64Array(nb), detTh = new Float64Array(nb);
    let lastStepAccepted = true;
    let searchSkip = 0, searchBackoff = 0; // out-of-plane branch search back-off
    let heightSeed = null; // one-shot per-cell target heights pressed in the next substep
    let anchorMoved = 0, anchorStalled = false, attemptsUsed = 0, stepHint = 1;
    let projectionResidual = 0, stallKind = "", stalledCount = 0, qpIterations = 0, time = 0;
    const stalled = new Uint8Array(n);
    const qStart = new Float64Array(n);
    const atTorqueLimit = new Uint8Array(n);

    // ---- kinematics ---------------------------------------------------------
    const mBody = () => params.cellMass / 2;
    const inertiaTheta = () => mBody() * geom.siteRadius * geom.siteRadius / 3; // about the plate normal
    const inertiaTilt = () => mBody() * geom.siteRadius * geom.siteRadius / 6; // about an in-plane axis
    const cellQ = (i) => th[2 * i + 1] - th[2 * i] - offset[i];

    function bodyNormal(b, out = [0, 0, 0]) {
      out[0] = T[9 * b + 2]; out[1] = T[9 * b + 5]; out[2] = T[9 * b + 8];
      return out;
    }
    function normal(i, out = [0, 0, 0]) {
      const a = bodyNormal(2 * i), c = bodyNormal(2 * i + 1);
      const s = [a[0] + c[0], a[1] + c[1], a[2] + c[2]], l = Math.hypot(...s) || 1;
      out[0] = s[0] / l; out[1] = s[1] / l; out[2] = s[2] / l;
      return out;
    }

    // World offset (from the body centre) of local point (lx, ly) in the
    // plate plane, lifted by lz along the plate normal.
    function bodyOffset(b, lx, ly, lz, out) {
      const a = th[b], c = Math.cos(a), s = Math.sin(a);
      const vx = c * lx - s * ly, vy = s * lx + c * ly, o = 9 * b;
      out[0] = T[o] * vx + T[o + 1] * vy + T[o + 2] * lz;
      out[1] = T[o + 3] * vx + T[o + 4] * vy + T[o + 5] * lz;
      out[2] = T[o + 6] * vx + T[o + 7] * vy + T[o + 8] * lz;
      return out;
    }
    function bodyPoint(b, l, out) {
      bodyOffset(b, l[0], l[1], l[2], out);
      out[0] += bx[b]; out[1] += by[b]; out[2] += bz[b];
      return out;
    }
    // Compatibility helpers in cell terms: an in-plane site on cross `layer`
    // of cell i, at the layer interface.
    function offsetOf(i, layer, local, zLocal, out) {
      const b = 2 * i + layer;
      bodyOffset(b, local[0], local[1], zLocal + (layer ? -t / 2 : t / 2), out);
      out[0] += bx[b] - x[i]; out[1] += by[b] - y[i]; out[2] += bz[b] - z[i];
      return out;
    }
    function sitePoint(i, layer, local, out) {
      return bodyPoint(2 * i + layer, [local[0], local[1], layer ? -t / 2 : t / 2], out);
    }
    function worldPoint(i, layer, local, out) {
      const r = offsetOf(i, layer, local, 0, [0, 0, 0]);
      out[0] = r[0]; out[1] = r[1];
      return out;
    }

    function updateCells() {
      for (let i = 0; i < n; i += 1) {
        x[i] = 0.5 * (bx[2 * i] + bx[2 * i + 1]);
        y[i] = 0.5 * (by[2 * i] + by[2 * i + 1]);
        z[i] = 0.5 * (bz[2 * i] + bz[2 * i + 1]);
      }
    }
    updateCells();

    function applyDx(dx, scale = 1) {
      for (let b = 0; b < nb; b += 1) {
        const o = BDOF * b;
        bx[b] += scale * dx[o]; by[b] += scale * dx[o + 1]; bz[b] += scale * dx[o + 2];
        rotateTilt(T, 9 * b, scale * dx[o + 3], scale * dx[o + 4]);
        th[b] += scale * dx[o + 5];
      }
      updateCells();
    }

    function hasZSupport() {
      for (const a of anchors.values()) if (a.lockZ) return true;
      return false;
    }

    function inverseMass() {
      const minv = new Float64Array(nd);
      const iM = 1 / mBody(), iT = 1 / inertiaTilt(), iR = 1 / inertiaTheta();
      for (let b = 0; b < nb; b += 1) {
        const a = (b & 1) === 0 ? anchors.get(b >> 1) : null, o = BDOF * b;
        minv[o] = minv[o + 1] = a ? 0 : iM;
        minv[o + 2] = a && a.lockZ ? 0 : iM;
        minv[o + 3] = minv[o + 4] = a && a.clamp ? 0 : iT;
        minv[o + 5] = iR;
      }
      return minv;
    }

    function externalForce() {
      const f = new Float64Array(nd);
      if (!hasZSupport()) return f;
      for (let b = 0; b < nb; b += 1) f[BDOF * b + 2] = -mBody() * params.gravity + 0.5 * load[b >> 1];
      return f;
    }

    // ---- contact geometry (in-plane, projected) ---------------------------
    const wp = new Float64Array(4 * prims.length * nb);
    const tmp3 = [0, 0, 0];
    function updateWorldPrims() {
      for (let b = 0; b < nb; b += 1) {
        const base = b * prims.length * 4;
        prims.forEach((pr, k) => {
          const o = base + 4 * k;
          bodyOffset(b, pr.a[0], pr.a[1], 0, tmp3); wp[o] = bx[b] + tmp3[0]; wp[o + 1] = by[b] + tmp3[1];
          bodyOffset(b, pr.b[0], pr.b[1], 0, tmp3); wp[o + 2] = bx[b] + tmp3[0]; wp[o + 3] = by[b] + tmp3[1];
        });
      }
    }

    const cp = [0, 0, 0, 0];
    function primDistance(bodyA, ka, bodyB, kb) {
      const oa = (bodyA * prims.length + ka) * 4, ob = (bodyB * prims.length + kb) * 4;
      segmentClosest([wp[oa], wp[oa + 1]], [wp[oa + 2], wp[oa + 3]], [wp[ob], wp[ob + 1]], [wp[ob + 2], wp[ob + 3]], cp);
      return Math.hypot(cp[0] - cp[2], cp[1] - cp[3]) - prims[ka].radius - prims[kb].radius;
    }

    function contactsStale() {
      if (!contactsValid) return true;
      const limit = 0.5 * params.contactMargin;
      for (let b = 0; b < nb; b += 1) {
        if (Math.abs(bx[b] - detX[b]) + Math.abs(by[b] - detY[b]) + Math.abs(bz[b] - detZ[b]) > limit) return true;
        if (Math.abs(th[b] - detTh[b]) * boundR > limit) return true;
      }
      return false;
    }

    function detectContacts() {
      contacts = [];
      contactsValid = true;
      detX.set(bx); detY.set(by); detZ.set(bz); detTh.set(th);
      if (!params.contacts) return;
      updateWorldPrims();
      const reach = 2 * boundR + params.contactMargin;
      for (const [bodyA, bodyB] of lattice.contactPairs) {
        if (Math.hypot(bx[bodyA] - bx[bodyB], by[bodyA] - by[bodyB]) > reach) continue;
        for (let ka = 0; ka < prims.length; ka += 1) {
          for (let kb = 0; kb < prims.length; kb += 1) {
            if (primDistance(bodyA, ka, bodyB, kb) < params.contactMargin) contacts.push({ bodyA, ka, bodyB, kb });
          }
        }
      }
    }

    const cg = { C: 0, nx: 0, ny: 0, rax: 0, ray: 0, rbx: 0, rby: 0 };
    const ra3 = [0, 0, 0], rb3 = [0, 0, 0];
    function contactGeom(ct) {
      const A = prims[ct.ka], B = prims[ct.kb], a = ct.bodyA, b = ct.bodyB;
      bodyOffset(a, A.a[0], A.a[1], 0, ra3); const a0 = [bx[a] + ra3[0], by[a] + ra3[1]];
      bodyOffset(a, A.b[0], A.b[1], 0, ra3); const a1 = [bx[a] + ra3[0], by[a] + ra3[1]];
      bodyOffset(b, B.a[0], B.a[1], 0, rb3); const b0 = [bx[b] + rb3[0], by[b] + rb3[1]];
      bodyOffset(b, B.b[0], B.b[1], 0, rb3); const b1 = [bx[b] + rb3[0], by[b] + rb3[1]];
      segmentClosest(a0, a1, b0, b1, cp);
      let dx = cp[0] - cp[2], dy = cp[1] - cp[3];
      let dist = Math.hypot(dx, dy);
      cg.C = dist - A.radius - B.radius;
      if (dist < 1e-9) { dx = bx[a] - bx[b]; dy = by[a] - by[b]; dist = Math.hypot(dx, dy) || 1; }
      cg.nx = dx / dist; cg.ny = dy / dist;
      cg.rax = cp[0] - cg.nx * A.radius - bx[a]; cg.ray = cp[1] - cg.ny * A.radius - by[a];
      cg.rbx = cp[2] + cg.nx * B.radius - bx[b]; cg.rby = cp[3] + cg.ny * B.radius - by[b];
      return cg;
    }

    // ---- joint state --------------------------------------------------------
    // Hole centres, mean pin axis, relative hole offset (lateral e, axial
    // separation) and relative plate tilt of a joint.
    function jointState(j) {
      const P = j.P, Q = j.Q;
      const rp = bodyOffset(P, j.lp[0], j.lp[1], j.lp[2], [0, 0, 0]);
      const rq = bodyOffset(Q, j.lq[0], j.lq[1], j.lq[2], [0, 0, 0]);
      const pp = [bx[P] + rp[0], by[P] + rp[1], bz[P] + rp[2]];
      const pq = [bx[Q] + rq[0], by[Q] + rq[1], bz[Q] + rq[2]];
      const nP = bodyNormal(P), nQ = bodyNormal(Q);
      const s = [nP[0] + nQ[0], nP[1] + nQ[1], nP[2] + nQ[2]], l = Math.hypot(...s) || 1;
      const nu = [s[0] / l, s[1] / l, s[2] / l];
      const d = [pp[0] - pq[0], pp[1] - pq[1], pp[2] - pq[2]];
      const sep = dot(d, nu);
      const e = [d[0] - sep * nu[0], d[1] - sep * nu[1], d[2] - sep * nu[2]];
      const u = cross(nP, nQ);
      const alpha = Math.atan2(Math.hypot(...u), dot(nP, nQ));
      return { rp, rq, pp, pq, nP, nQ, nu, d, sep, e, lateral: Math.hypot(...e), u, alpha };
    }

    const SMOOTH = 0.005;
    // Smoothed norm |v|_eps = sqrt(v^2 + eps^2) - eps (eps = 0.5% of the range):
    // the budget |e|/b + |alpha|/alpha_max has a kink where e or alpha is 0,
    // and successive linearisations would otherwise chatter across it.
    const smooth = (v, range) => { const eps = SMOOTH * range; return Math.sqrt(v * v + eps * eps) - eps; };
    const smoothSlope = (v, range) => { const eps = SMOOTH * range; return v / Math.sqrt(v * v + eps * eps); };
    function budgetUsed(g, js) {
      return smooth(js.lateral, g.b) + (g.alphaMax > 0 ? (g.b / g.alphaMax) * smooth(js.alpha, g.alphaMax) : 0);
    }

    function jointViolation(j, js = jointState(j)) {
      const g = j.g;
      let v = Math.max(-js.sep, js.sep - g.axial);
      if (g.b < 1e-9) v = Math.max(v, js.lateral);
      else {
        const budget = budgetUsed(g, js) - g.b;
        v = Math.max(v, budget);
        if (g.alphaMax <= 0) v = Math.max(v, js.alpha * g.rc);
      }
      v = Math.max(v, (js.alpha - g.preload) * g.rc);
      return v;
    }

    // ---- constraint rows ----------------------------------------------------
    // Kinds: 0 joint (ref joint id), 2 contact, 3 servo/lock/friction, 4 limit.
    let rowCount = 0;
    let rowIdx = new Int32Array(0), rowVal = new Float64Array(0), rowNnz = new Uint8Array(0);
    let rowC = new Float64Array(0), rowAlpha = new Float64Array(0), rowIneq = new Uint8Array(0);
    let rowKind = new Int8Array(0), rowRef = new Int32Array(0), rowAngular = new Uint8Array(0), rowMoment = new Uint8Array(0);
    let rowLo = new Float64Array(0), rowHi = new Float64Array(0);
    const driveLambda = new Float64Array(n);
    function ensureRows(cap) {
      if (rowC.length >= cap) return;
      rowIdx = new Int32Array(cap * MAXNZ); rowVal = new Float64Array(cap * MAXNZ); rowNnz = new Uint8Array(cap);
      rowC = new Float64Array(cap); rowAlpha = new Float64Array(cap); rowIneq = new Uint8Array(cap);
      rowKind = new Int8Array(cap); rowRef = new Int32Array(cap); rowAngular = new Uint8Array(cap); rowMoment = new Uint8Array(cap);
      rowLo = new Float64Array(cap); rowHi = new Float64Array(cap);
    }
    // entries: Map dof -> value (merged)
    function pushRow(entries, c, alpha, ineq, kind, ref, angular, bound = Infinity, moment = false) {
      const k = rowCount++, o = k * MAXNZ;
      let e = 0;
      entries.forEach((v, idx) => { rowIdx[o + e] = idx; rowVal[o + e] = v; e += 1; });
      rowNnz[k] = e; rowC[k] = c; rowAlpha[k] = alpha; rowIneq[k] = ineq ? 1 : 0;
      rowKind[k] = kind; rowRef[k] = ref; rowAngular[k] = angular ? 1 : 0; rowMoment[k] = moment ? 1 : 0;
      const acc = kind === 3 && Number.isFinite(bound) ? driveLambda[ref] : 0;
      rowLo[k] = -bound - acc; rowHi[k] = bound - acc;
    }
    const add = (m, idx, v) => m.set(idx, (m.get(idx) || 0) + v);

    // d(point P - point Q) . dir for a joint, scaled by sign.
    function pointEntries(j, js, dir, sign, m = new Map()) {
      for (const [b, r, sg] of [[j.P, js.rp, sign], [j.Q, js.rq, -sign]]) {
        const o = BDOF * b, c = cross(r, dir), nb_ = bodyNormal(b);
        add(m, o, sg * dir[0]); add(m, o + 1, sg * dir[1]); add(m, o + 2, sg * dir[2]);
        add(m, o + 3, sg * c[0]); add(m, o + 4, sg * c[1]);
        add(m, o + 5, sg * dot(nb_, c));
      }
      return m;
    }
    // d(alpha) for unit tilt axis uhat (u = nP x nQ): d alpha = (dwQ - dwP) . uhat
    function tiltEntries(j, uhat, sign, m = new Map()) {
      add(m, BDOF * j.P + 3, -sign * uhat[0]); add(m, BDOF * j.P + 4, -sign * uhat[1]);
      add(m, BDOF * j.Q + 3, sign * uhat[0]); add(m, BDOF * j.Q + 4, sign * uhat[1]);
      return m;
    }
    function planeBasis(nu) {
      const ref = Math.abs(nu[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0];
      let e1 = cross(nu, ref);
      const l = Math.hypot(...e1); e1 = e1.map((v) => v / l);
      return [e1, cross(nu, e1)];
    }

    const jointIncluded = new Uint8Array(joints.length);
    const jointRows = new Uint8Array(joints.length);
    const jointActive = new Uint8Array(joints.length);

    function buildRows(tau) {
      ensureRows(6 * joints.length + contacts.length + 2 * n + 8);
      rowCount = 0;
      const alpha = params.jointStiffness > 0 ? 1 / (params.jointStiffness * 1000) / tau : 0;
      for (const j of joints) {
        const js = jointState(j), g = j.g;
        // Stacking along the pin: 0 <= sep <= e_ax.
        if (g.axial < 1e-9) pushRow(pointEntries(j, js, js.nu, 1), js.sep, alpha, false, 0, j.id, false);
        else {
          // Row inclusion is sticky within a projection (bit flags), so the
          // row set cannot flip between passes.
          if (js.sep < 0.75 * g.axial || jointRows[j.id] & 1) { jointRows[j.id] |= 1; pushRow(pointEntries(j, js, js.nu, 1), js.sep, alpha, true, 0, j.id, false); }
          if (js.sep > 0.25 * g.axial || jointRows[j.id] & 2) { jointRows[j.id] |= 2; pushRow(pointEntries(j, js, js.nu, -1), g.axial - js.sep, alpha, true, 0, j.id, false); }
        }
        const tiltFree = g.preload > 1e-9 && (g.alphaMax > 1e-9 || g.b < 1e-9 ? true : false);
        const uLen = Math.hypot(...js.u);
        const uhat = uLen > 1e-12 ? js.u.map((v) => v / uLen) : null;
        // Rigid tilt: the plates must stay parallel.
        if (g.preload < 1e-9 || (g.b >= 1e-9 && g.alphaMax < 1e-9) || (g.b < 1e-9 && g.alphaMax < 1e-9)) {
          for (let k = 0; k < 2; k += 1) {
            const m = new Map();
            add(m, BDOF * j.P + 3 + k, -1); add(m, BDOF * j.Q + 3 + k, 1);
            pushRow(m, js.u[k], alpha, false, 0, j.id, true, Infinity, true);
          }
        } else if (tiltFree && uhat && (js.alpha > 0.25 * g.preload || jointRows[j.id] & 4)) {
          jointRows[j.id] |= 4;
          // Axial preload limit |alpha| <= e / r_c.
          pushRow(tiltEntries(j, uhat, -1), g.preload - js.alpha, alpha, true, 0, j.id, true, Infinity, true);
        }
        // Lateral play and tilt share the backlash.
        if (g.b < 1e-9) {
          for (const e of planeBasis(js.nu)) pushRow(pointEntries(j, js, e, 1), dot(js.e, e), alpha, false, 0, j.id, false);
        } else {
          const k = g.alphaMax > 1e-9 ? g.b / g.alphaMax : 0;
          const used = budgetUsed(g, js);
          if (used >= 0.25 * g.b || jointIncluded[j.id]) {
            jointIncluded[j.id] = 1;
            const m = new Map();
            if (js.lateral > 1e-12) pointEntries(j, js, js.e.map((v) => v / js.lateral), -smoothSlope(js.lateral, g.b), m);
            if (k > 0 && uhat) tiltEntries(j, uhat, -k * smoothSlope(js.alpha, g.alphaMax), m);
            if (m.size) pushRow(m, g.b - used, alpha, true, 0, j.id, false);
          }
        }
      }
      contacts.forEach((ct, k) => {
        const g = contactGeom(ct), A = BDOF * ct.bodyA, B = BDOF * ct.bodyB;
        const m = new Map([[A, g.nx], [A + 1, g.ny], [A + 5, g.rax * g.ny - g.ray * g.nx],
          [B, -g.nx], [B + 1, -g.ny], [B + 5, -(g.rbx * g.ny - g.rby * g.nx)]]);
        pushRow(m, g.C, alpha, true, 2, k, false);
      });
      const near = 5 * DEG;
      for (let i = 0; i < n; i += 1) {
        const q = cellQ(i), up = BDOF * (2 * i + 1) + 5, lo = BDOF * (2 * i) + 5;
        const lim = (nmm) => tau * nmm * 1000; // lambda' = tau * torque[kg mm^2/s^2 = 1e-3 N mm]
        const m = () => new Map([[up, 1], [lo, -1]]);
        if (mode[i] === "driven") pushRow(m(), q - setpoint[i], 0, false, 3, i, true, lim(params.servoStallTorque));
        else if (mode[i] === "locked") pushRow(m(), q - held[i], 0, false, 3, i, true, lim(params.lockHoldingTorque));
        else {
          if (params.freeFriction > 0) pushRow(m(), q - qStart[i], 0, false, 3, i, true, lim(params.freeFriction));
          if (q < params.qMin + near) pushRow(m(), q - params.qMin, 0, true, 4, i, true);
          if (q > params.qMax - near) pushRow(new Map([[up, -1], [lo, 1]]), params.qMax - q, 0, true, 4, i, true);
        }
      }
    }

    function violationBreakdown() {
      const R = geom.siteRadius;
      const out = { hub: 0, pin: 0, contact: 0, drive: 0 };
      for (const j of joints) out[j.kind] = Math.max(out[j.kind], jointViolation(j));
      for (const ct of contacts) out.contact = Math.max(out.contact, -contactGeom(ct).C);
      for (let i = 0; i < n; i += 1) {
        if (atTorqueLimit[i]) continue;
        if (mode[i] === "driven") out.drive = Math.max(out.drive, Math.abs(cellQ(i) - setpoint[i]) * R);
        else if (mode[i] === "locked") out.drive = Math.max(out.drive, Math.abs(cellQ(i) - held[i]) * R);
      }
      return out;
    }

    function measureWorst() {
      const R = geom.siteRadius;
      let worst = 0;
      for (const j of joints) worst = Math.max(worst, jointViolation(j));
      for (const ct of contacts) worst = Math.max(worst, -contactGeom(ct).C);
      for (let i = 0; i < n; i += 1) {
        let e;
        if (atTorqueLimit[i] && mode[i] !== "free") e = 0;
        else if (mode[i] === "driven") e = Math.abs(cellQ(i) - setpoint[i]);
        else if (mode[i] === "locked") e = Math.abs(cellQ(i) - held[i]);
        else e = Math.max(0, params.qMin - cellQ(i), cellQ(i) - params.qMax);
        worst = Math.max(worst, e * R);
      }
      return worst;
    }

    // ---- dual QP: primal-dual active set + Jacobi-scaled CG ---------------
    function solveDualQP(minv, tol, maxIter, regScale = 1) {
      const mrows = rowCount;
      const scale = new Float64Array(mrows), c = new Float64Array(mrows), reg = new Float64Array(mrows);
      for (let k = 0; k < mrows; k += 1) {
        const o = k * MAXNZ;
        let d = rowAlpha[k] + 1e-12;
        for (let e = 0; e < rowNnz[k]; e += 1) d += rowVal[o + e] * rowVal[o + e] * minv[rowIdx[o + e]];
        scale[k] = 1 / Math.sqrt(d);
        c[k] = scale[k] * rowC[k];
        reg[k] = scale[k] * scale[k] * rowAlpha[k] + Math.max(1e-10, params.qpRegularization * regScale);
      }
      const u = new Float64Array(nd);
      const jt = (v) => {
        u.fill(0);
        for (let k = 0; k < mrows; k += 1) {
          const vk = v[k] * scale[k];
          if (vk === 0) continue;
          const o = k * MAXNZ;
          for (let e = 0; e < rowNnz[k]; e += 1) u[rowIdx[o + e]] += rowVal[o + e] * vk;
        }
      };
      const mul = (v, out) => {
        jt(v);
        for (let d = 0; d < nd; d += 1) u[d] *= minv[d];
        for (let k = 0; k < mrows; k += 1) {
          const o = k * MAXNZ;
          let sum = 0;
          for (let e = 0; e < rowNnz[k]; e += 1) sum += rowVal[o + e] * u[rowIdx[o + e]];
          out[k] = scale[k] * sum + reg[k] * v[k];
        }
      };
      const unit = (k) => (rowAngular[k] ? geom.siteRadius : 1);
      const lam = new Float64Array(mrows), r = new Float64Array(mrows), pv = new Float64Array(mrows);
      const Ap = new Float64Array(mrows), full = new Float64Array(mrows), active = new Uint8Array(mrows);
      const atBound = new Int8Array(mrows);
      const lo = new Float64Array(mrows), hi = new Float64Array(mrows);
      for (let k = 0; k < mrows; k += 1) {
        lo[k] = rowLo[k] / scale[k]; hi[k] = rowHi[k] / scale[k];
        active[k] = !rowIneq[k] || rowC[k] <= 1e-9 || (rowKind[k] === 0 && jointActive[rowRef[k]]) ? 1 : 0;
      }
      let it = 0;
      for (let round = 0; round < params.activeSetRounds; round += 1) {
        mul(lam, full);
        let rr = 0;
        for (let k = 0; k < mrows; k += 1) { r[k] = active[k] ? -c[k] - full[k] : 0; pv[k] = r[k]; rr += r[k] * r[k]; }
        for (let cgIt = 0; cgIt < maxIter && rr > 1e-30; cgIt += 1, it += 1) {
          mul(pv, Ap);
          let pAp = 0;
          for (let k = 0; k < mrows; k += 1) if (active[k]) pAp += pv[k] * Ap[k];
          if (pAp <= 1e-30) break;
          const a = rr / pAp;
          let rrNew = 0, rmax = 0;
          for (let k = 0; k < mrows; k += 1) {
            if (!active[k]) continue;
            lam[k] += a * pv[k];
            r[k] -= a * Ap[k];
            rrNew += r[k] * r[k];
            rmax = Math.max(rmax, (unit(k) * Math.abs(r[k])) / scale[k]);
          }
          if (rmax < tol) break;
          const b = rrNew / rr;
          rr = rrNew;
          for (let k = 0; k < mrows; k += 1) pv[k] = active[k] ? r[k] + b * pv[k] : 0;
        }
        mul(lam, full);
        let changed = 0;
        const allowDrop = round < params.activeSetRounds / 2;
        for (let k = 0; k < mrows; k += 1) {
          if (Number.isFinite(hi[k])) {
            const rho = full[k] + c[k];
            if (active[k] && (lam[k] > hi[k] || lam[k] < lo[k])) {
              atBound[k] = lam[k] > hi[k] ? 1 : -1; lam[k] = atBound[k] > 0 ? hi[k] : lo[k]; active[k] = 0; changed += 1;
            } else if (allowDrop && !active[k] && ((atBound[k] > 0 && rho > tol * scale[k]) || (atBound[k] < 0 && rho < -tol * scale[k]))) {
              active[k] = 1; atBound[k] = 0; changed += 1;
            }
            continue;
          }
          if (!rowIneq[k]) continue;
          if (active[k]) {
            if (allowDrop && lam[k] < -1e-12) { active[k] = 0; lam[k] = 0; changed += 1; }
          } else if (full[k] + c[k] < -tol * scale[k]) { active[k] = 1; changed += 1; }
        }
        if (!changed) break;
      }
      for (let k = 0; k < mrows; k += 1) if (rowIneq[k] && lam[k] < 0) lam[k] = 0;
      for (let k = 0; k < mrows; k += 1) if (rowKind[k] === 0 && rowIneq[k] && !rowMoment[k]) jointActive[rowRef[k]] = active[k] && lam[k] > 0 ? 1 : 0;
      for (let k = 0; k < mrows; k += 1) if (rowKind[k] === 3) atTorqueLimit[rowRef[k]] = atBound[k] !== 0 ? 1 : 0;
      qpIterations += it;
      jt(lam);
      const jtl = Float64Array.from(u);
      const dx = new Float64Array(nd);
      for (let d = 0; d < nd; d += 1) dx[d] = u[d] * minv[d];
      const lamU = new Float64Array(mrows);
      for (let k = 0; k < mrows; k += 1) lamU[k] = lam[k] * scale[k];
      return { dx, lamU, jtl };
    }

    // ---- forces -------------------------------------------------------------
    let contactLambda = new Float64Array(0);
    function resetForces() {
      jointForce.fill(0); jointMoment.fill(0); servoTorque.fill(0); genForce.fill(0); driveLambda.fill(0);
      contactLambda = new Float64Array(contacts.length);
    }
    function accumulateForces(sol, tau) {
      for (let k = 0; k < rowCount; k += 1) {
        const l = sol.lamU[k] / tau;
        if (l === 0) continue;
        const kind = rowKind[k], ref = rowRef[k], o = k * MAXNZ;
        if (kind === 0) {
          if (rowMoment[k]) jointMoment[ref] += Math.abs(l);
          else {
            // Translational entries of the top plate P (first three dofs of P).
            const P = joints[ref].P;
            for (let e = 0; e < rowNnz[k]; e += 1) {
              const idx = rowIdx[o + e];
              if (idx >= BDOF * P && idx < BDOF * P + 3) jointForce[3 * ref + idx - BDOF * P] += rowVal[o + e] * l;
            }
          }
        } else if (kind === 2) contactLambda[ref] += l;
        else if (kind === 3 || kind === 4) {
          let v = 0;
          for (let e = 0; e < rowNnz[k]; e += 1) if (rowIdx[o + e] === BDOF * (2 * ref + 1) + 5) v = rowVal[o + e];
          servoTorque[ref] += v * l;
        }
        if (kind === 3) driveLambda[ref] += sol.lamU[k];
      }
      for (let d = 0; d < nd; d += 1) genForce[d] += sol.jtl[d] / tau;
    }
    function finishForces(f) {
      reaction.fill(0);
      anchors.forEach((a, i) => {
        // Force from the anchor on the bottom plate, balancing everything else on it.
        const o = BDOF * (2 * i);
        reaction[3 * i] = -(f[o] + genForce[o]);
        reaction[3 * i + 1] = -(f[o + 1] + genForce[o + 1]);
        reaction[3 * i + 2] = a.lockZ ? -(f[o + 2] + genForce[o + 2]) : 0;
      });
      for (const pin of lattice.pins) {
        const jid = pinJoint[pin.id];
        for (let e = 0; e < 3; e += 1) pinForce[3 * pin.id + e] = jointForce[3 * jid + e];
      }
      tiltMoment.fill(0);
      for (const pin of lattice.pins) tiltMoment[pin.edge] += jointMoment[pinJoint[pin.id]];
      contactForces = [];
      contacts.forEach((ct, k) => {
        if (!(contactLambda[k] > 0)) return;
        const g = contactGeom(ct), a = ct.bodyA, b = ct.bodyB;
        contactForces.push({ cellA: a >> 1, cellB: b >> 1, layer: a & 1, force: contactLambda[k],
          x: 0.5 * (bx[a] + g.rax + bx[b] + g.rbx), y: 0.5 * (by[a] + g.ray + by[b] + g.rby) });
      });
    }

    // ---- one constrained substep --------------------------------------------
    const saved = { bx: new Float64Array(nb), by: new Float64Array(nb), bz: new Float64Array(nb), T: new Float64Array(9 * nb), th: new Float64Array(nb) };
    function save() { saved.bx.set(bx); saved.by.set(by); saved.bz.set(bz); saved.T.set(T); saved.th.set(th); }
    function restoreSaved() { bx.set(saved.bx); by.set(saved.by); bz.set(saved.bz); T.set(saved.T); th.set(saved.th); updateCells(); }

    function project(minv, tau, thorough, acc) {
      jointIncluded.fill(0); jointRows.fill(0); atTorqueLimit.fill(0);
      let worst = measureWorst();
      const passes = thorough ? 3 * params.sqpPasses : params.sqpPasses;
      for (let pass = 0; pass < passes && worst >= 0.5 * params.tolerance; pass += 1) {
        buildRows(tau);
        if (!rowCount) break;
        // Regularisation continuation: the first pass is well conditioned,
        // later passes polish the remaining residual with less of it.
        const sol = solveDualQP(minv, Math.max(0.5 * params.tolerance, 0.1 * worst), thorough ? 4 * params.cgIterations : params.cgIterations, 0.01 ** pass);
        let big = 0;
        for (let d = 0; d < nd; d += 1) big = Math.max(big, Math.abs(sol.dx[d]) * (d % BDOF >= 3 ? geom.siteRadius : 1));
        if (big > params.maxPassStep) {
          const k = params.maxPassStep / big;
          for (let d = 0; d < nd; d += 1) sol.dx[d] *= k;
          for (let r = 0; r < sol.lamU.length; r += 1) sol.lamU[r] *= k;
          for (let d = 0; d < nd; d += 1) sol.jtl[d] *= k;
        }
        applyDx(sol.dx);
        for (let d = 0; d < nd; d += 1) acc[d] += sol.dx[d];
        accumulateForces(sol, tau);
        worst = measureWorst();
      }
      return worst;
    }

    function buckleShape() {
      const dist = new Float64Array(n).fill(Infinity);
      const queue = [];
      anchors.forEach((_, i) => { dist[i] = 0; queue.push(i); });
      const nbrs = Array.from({ length: n }, () => []);
      for (const e of lattice.edges) { nbrs[e.a].push(e.b); nbrs[e.b].push(e.a); }
      for (let h = 0; h < queue.length; h += 1) {
        const i = queue[h];
        for (const j of nbrs[i]) if (dist[j] === Infinity) { dist[j] = dist[i] + 1; queue.push(j); }
      }
      let max = 0;
      for (let i = 0; i < n; i += 1) if (Number.isFinite(dist[i])) max = Math.max(max, dist[i]);
      return Array.from(dist, (d) => (Number.isFinite(d) && max > 0 ? Math.sin((Math.PI / 2) * (d / max)) : 0));
    }

    function isFlat() {
      let lo = Infinity, hi = -Infinity;
      for (let i = 0; i < n; i += 1) { lo = Math.min(lo, z[i]); hi = Math.max(hi, z[i]); }
      return hi - lo < 0.5 * params.buckleSeed;
    }

    function captureStep(acc) {
      return {
        bx: Float64Array.from(bx), by: Float64Array.from(by), bz: Float64Array.from(bz), T: Float64Array.from(T), th: Float64Array.from(th),
        setpoint: Float64Array.from(setpoint), acc: Float64Array.from(acc), lim: Uint8Array.from(atTorqueLimit),
        jf: Float64Array.from(jointForce), jm: Float64Array.from(jointMoment), servo: Float64Array.from(servoTorque),
        gen: Float64Array.from(genForce), contact: Float64Array.from(contactLambda), worst: measureWorst(), used: 0,
      };
    }
    function restoreStep(c, acc) {
      bx.set(c.bx); by.set(c.by); bz.set(c.bz); T.set(c.T); th.set(c.th); setpoint.set(c.setpoint); acc.set(c.acc);
      atTorqueLimit.set(c.lim); jointForce.set(c.jf); jointMoment.set(c.jm); servoTorque.set(c.servo); genForce.set(c.gen);
      contactLambda = Float64Array.from(c.contact);
      updateCells();
    }

    function enforceAnchors() {
      anchors.forEach((a, i) => {
        const b = 2 * i;
        bx[b] = a.x; by[b] = a.y;
        if (a.lockZ) bz[b] = a.z;
        if (a.clamp) for (let k = 0; k < 9; k += 1) T[9 * b + k] = a.T[k];
      });
      updateCells();
    }

    // torqueStall: a servo reached its stall torque. Labels: contact (bodies
    // touching), boundary (anchors, locks, joint limits), torque (load or
    // friction beyond the servo), solver (no physical cause found).
    function classifyStall(torqueStall = false) {
      for (const ct of contacts) if (contactGeom(ct).C < 1e-3) return "contact";
      if (torqueStall) return "torque";
      if (anchors.size) return "boundary";
      for (let i = 0; i < n; i += 1) {
        if (mode[i] === "locked") return "boundary";
        const q = cellQ(i);
        if (q <= params.qMin + 1e-6 || q >= params.qMax - 1e-6) return "boundary";
      }
      return "solver";
    }

    function substep(h) {
      const dyn = params.mode === "dynamic";
      const tau = dyn ? h * h : params.qsTau;
      const minv = inverseMass();
      const f = externalForce();
      for (let i = 0; i < n; i += 1) {
        const d = target[i] - setpoint[i];
        setpoint[i] += Math.max(-params.driveRate, Math.min(params.driveRate, d));
      }
      const desired = Float64Array.from(setpoint);
      const qNow = new Float64Array(n);
      for (let i = 0; i < n; i += 1) qNow[i] = qStart[i] = cellQ(i);
      if (!params.contacts) contacts = [];
      else if (contactsStale()) detectContacts();

      const pred = new Float64Array(nd);
      for (let d = 0; d < nd; d += 1) pred[d] = tau * minv[d] * f[d] + (dyn && minv[d] > 0 ? h * vel[d] : 0);

      // Anchors with a goal: this substep's rate-limited motion.
      const anchorPlan = new Map();
      anchors.forEach((a, i) => {
        if (!a.goal) return;
        const lim = (v) => Math.max(-params.anchorRate, Math.min(params.anchorRate, v));
        const dx = lim(a.goal.x - a.x), dy = lim(a.goal.y - a.y), dz = a.lockZ ? lim(a.goal.z - a.z) : 0;
        if (Math.abs(dx) + Math.abs(dy) + Math.abs(dz) > 1e-12) anchorPlan.set(i, { x0: a.x, y0: a.y, z0: a.z, dx, dy, dz });
      });
      save();
      const accept = 10 * params.tolerance;
      const worstStart = measureWorst();
      const acc = new Float64Array(nd);
      // Attempts: full step; full step with a thorough solve; halvings of the
      // whole step (servo and load motion); a hold step (servos still, loads
      // applied); otherwise no motion. Then, on a sheet held by two or more
      // anchors, the out-of-plane branch search below (outOfPlaneSearch).
      // seed: signed amplitude (mm) of an out-of-plane trial offset, 0 = none.
      const attempt = (scale, loadScale, thorough, seed = 0) => {
        restoreSaved();
        resetForces();
        acc.fill(0);
        for (let i = 0; i < n; i += 1) if (mode[i] === "driven") setpoint[i] = qNow[i] + scale * (desired[i] - qNow[i]);
        const p = Float64Array.from(pred);
        for (let d = 0; d < nd; d += 1) p[d] *= loadScale;
        // Prescribed anchor motion and a one-shot height seed (mold press)
        // take part in the step and are scaled with it.
        anchorPlan.forEach((m, i) => {
          const a = anchors.get(i), o = BDOF * (2 * i);
          a.x = m.x0 + scale * m.dx; a.y = m.y0 + scale * m.dy; a.z = m.z0 + scale * m.dz;
          p[o] += a.x - bx[2 * i]; p[o + 1] += a.y - by[2 * i]; p[o + 2] += a.z - bz[2 * i];
        });
        if (heightSeed) {
          for (let b = 0; b < nb; b += 1) {
            if (minv[BDOF * b + 2] > 0 && Number.isFinite(heightSeed[b >> 1])) p[BDOF * b + 2] += scale * (heightSeed[b >> 1] - z[b >> 1]);
          }
        }
        if (seed) {
          const shape = buckleShape();
          for (let b = 0; b < nb; b += 1) if (minv[BDOF * b + 2] > 0) p[BDOF * b + 2] += seed * shape[b >> 1];
        }
        applyDx(p);
        for (let d = 0; d < nd; d += 1) acc[d] += p[d];
        const w = project(minv, tau, thorough, acc);
        enforceAnchors();
        return { ok: scale === 0 ? w <= Math.max(accept, worstStart) : w < accept, worst: w };
      };
      // Adaptive step size: start from the scale that last succeeded (grown
      // 2x), so a sheet creeping along its limits does not retry the full
      // step every substep.
      const s0 = Math.min(1, stepHint);
      const plan = [[s0, s0, false], [s0, s0, true]];
      for (let b = 1; b <= params.stallBisections; b += 1) plan.push([s0 * 0.5 ** b, s0 * 0.5 ** b, false]);
      plan.push([0, 1, true]);
      let used = 0, worst = 0, accepted = false, usedLoad = 1;
      attemptsUsed = 0;
      const budgetStart = qpIterations;
      const overBudget = () => qpIterations - budgetStart > params.substepBudget;
      for (const [scale, loadScale, thorough] of plan) {
        if (attemptsUsed > 0 && overBudget()) break;
        const r = attempt(scale, loadScale, thorough);
        attemptsUsed += 1;
        used = scale; usedLoad = loadScale; worst = r.worst;
        if (r.ok) { accepted = true; break; }
      }
      if (!accepted) used = 0;

      // Out-of-plane branch search. A flat or shallow sheet held at its
      // boundary sits at (or near) a bifurcation: pin-to-pin distances change
      // only to second order in z, so the linearised projection sees no
      // out-of-plane route. It then resolves an expanding chain in plane -
      // by stalling the servos, or by back-driving free cells against their
      // friction - even where lifting the rigid bodies out of plane would
      // satisfy every joint at no cost. So the step is also tried from
      // out-of-plane trial offsets of growing amplitude, and the result with
      // the most servo progress wins; at equal progress, the one that slips
      // the free joints least (least frictional work). The flat result is kept
      // whenever no out-of-plane one is better, so sheets whose dilation fits
      // in plane are unaffected.
      // On a lifted sheet, a search that finds nothing better is retried after
      // 1, 3, 7, ... (at most 63) substeps, so a sheet pressed against its tilt
      // limits does not pay for it every substep; a successful one resets it.
      if (searchSkip > 0) searchSkip -= 1;
      else if (params.buckleSeed > 0 && anchors.size >= 2 && !overBudget()) {
        // Slip that matters here is back-driving: free cells turned against
        // the way the servos are moving (an expanding chain kept flat by
        // contracting its free cells). Free cells dragged along with the
        // servos, or moved by anchors, are ordinary propagation and do not
        // start a search.
        let driveSign = 0;
        for (let i = 0; i < n; i += 1) if (mode[i] === "driven") driveSign += Math.sign(desired[i] - qNow[i]);
        driveSign = Math.sign(driveSign);
        const slipOf = () => {
          let s = 0;
          if (!driveSign) return 0;
          for (let i = 0; i < n; i += 1) if (mode[i] === "free") s += Math.max(0, -driveSign * (cellQ(i) - qNow[i]));
          return s;
        };
        const slipTol = 1e-5; // rad, summed over free cells
        const slip = accepted ? slipOf() : Infinity;
        if (used < 1 || slip > slipTol) {
          let best = null, found = false;
          if (accepted) { best = captureStep(acc); best.used = used; best.load = usedLoad; best.slip = slip; }
          const better = (u, s) => !best || u > best.used + 1e-9
            || (u >= best.used - 1e-9 && s < best.slip - (0.05 * best.slip + slipTol));
          // Direction: both ways from a flat sheet (the layer stacking can
          // favour either); once lifted, further along the existing lift.
          let lift = 0, za = 0;
          anchors.forEach((_, i) => { za += z[i]; });
          za /= anchors.size;
          for (let i = 0; i < n; i += 1) lift += z[i] - za;
          const flat = isFlat();
          const dirs = flat ? [params.buckleDirection, -params.buckleDirection] : [Math.sign(lift) || params.buckleDirection];
          const scales = [];
          for (let b = 0; b <= params.stallBisections + 3; b += 1) {
            const sc = (used < 1 ? 1 : used) * 0.5 ** b;
            if (used < 1 && sc <= used + 1e-12) break;
            scales.push(sc);
            if (used >= 1) break;
          }
          for (const dir of dirs) {
            for (let amp = params.buckleSeed; amp <= params.buckleMaxSeed + 1e-9 && !overBudget(); amp *= params.buckleGrowth) {
              // Largest feasible step from this trial offset.
              for (const sc of scales) {
                if (overBudget()) break;
                const r = attempt(sc, sc, true, dir * amp);
                attemptsUsed += 1;
                if (!r.ok) continue;
                const s = slipOf();
                if (better(sc, s)) { best = captureStep(acc); best.used = sc; best.load = sc; best.slip = s; best.worst = r.worst; found = true; }
                break;
              }
            }
          }
          if (best) { restoreStep(best, acc); worst = best.worst; used = best.used; usedLoad = best.load; accepted = true; }
          // A flat sheet is never backed off: that is the bifurcation itself,
          // and skipping it lets free cells slip in plane in the meantime.
          if (found || flat) searchBackoff = 0;
          else { searchBackoff = Math.min(6, searchBackoff + 1); searchSkip = 2 ** searchBackoff - 1; }
        }
      }
      stepHint = accepted && used > 0 ? Math.min(1, 2 * used) : Math.max(1 / 64, stepHint / 2);
      if (!accepted) {
        // Repair: project the current pose with no load and no servo motion.
        // It can only reduce the residual, so the next substep starts clean.
        // Forces from this step are not a load balance (lastStepAccepted = false).
        used = 0; usedLoad = 0;
        const r = attempt(0, 0, true, false);
        if (r.worst <= worstStart) worst = r.worst;
        else {
          restoreSaved();
          resetForces();
          for (let i = 0; i < n; i += 1) if (mode[i] === "driven") setpoint[i] = qNow[i];
          acc.fill(0);
          worst = measureWorst();
        }
      }
      lastStepAccepted = accepted;
      anchors.forEach((a, i) => { a.x = bx[2 * i]; a.y = by[2 * i]; if (a.lockZ) a.z = bz[2 * i]; });
      anchorMoved = 0;
      anchorPlan.forEach((m, i) => { const a = anchors.get(i); anchorMoved = Math.max(anchorMoved, Math.abs(a.x - m.x0), Math.abs(a.y - m.y0), Math.abs(a.z - m.z0)); });
      if (anchorPlan.size && anchorMoved < 1e-9) anchorStalled = true; else if (anchorPlan.size) anchorStalled = false;
      heightSeed = null;
      let torqueStall = false;
      for (let i = 0; i < n; i += 1) {
        if (!atTorqueLimit[i]) continue;
        if (mode[i] === "driven") { setpoint[i] = cellQ(i); torqueStall = true; }
        else if (mode[i] === "locked") held[i] = cellQ(i);
      }
      stalledCount = 0;
      for (let i = 0; i < n; i += 1) {
        stalled[i] = mode[i] === "driven" && ((used < 1 && Math.abs(desired[i] - qNow[i]) > 1e-12) || atTorqueLimit[i]) ? 1 : 0;
        stalledCount += stalled[i];
      }
      stallKind = stalledCount ? classifyStall(torqueStall) : "";
      projectionResidual = worst;
      if (dyn) {
        const damp = Math.max(0, 1 - params.damping * h);
        for (let d = 0; d < nd; d += 1) vel[d] = (acc[d] / h) * damp;
        time += h;
      }
      // Forces balance the load actually applied in this substep.
      if (usedLoad !== 1) for (let d = 0; d < nd; d += 1) f[d] *= accepted ? usedLoad : 0;
      finishForces(f);
    }

    // Static support forces: servos hold their current angles while gravity
    // and loads act, and quasi-static substeps run until the pose stops
    // moving. Returns the last substep's largest motion (mm).
    function staticForces(maxSubsteps = 300, tol = 1e-5) {
      const keepTarget = Float64Array.from(target), keepMode = params.mode;
      params.mode = "quasistatic";
      for (let i = 0; i < n; i += 1) if (mode[i] === "driven") target[i] = setpoint[i] = cellQ(i);
      let drift = Infinity;
      const run = () => {
        const px = Float64Array.from(bx), py = Float64Array.from(by), pz = Float64Array.from(bz);
        substep(1 / 240);
        drift = 0;
        for (let b = 0; b < nb; b += 1) drift = Math.max(drift, Math.abs(bx[b] - px[b]), Math.abs(by[b] - py[b]), Math.abs(bz[b] - pz[b]));
      };
      for (let k = 0; k < maxSubsteps && drift > tol; k += 1) run();
      // Average the forces over a few more substeps: residual sliding along
      // frictionless clearances leaves a little pseudo-inertia in each one.
      const avg = { jf: new Float64Array(jointForce.length), jm: new Float64Array(jointMoment.length), st: new Float64Array(n), re: new Float64Array(3 * n), pf: new Float64Array(pinForce.length), tm: new Float64Array(tiltMoment.length) };
      const K = 12;
      for (let k = 0; k < K; k += 1) {
        run();
        for (const [a, src] of [[avg.jf, jointForce], [avg.jm, jointMoment], [avg.st, servoTorque], [avg.re, reaction], [avg.pf, pinForce], [avg.tm, tiltMoment]]) {
          for (let e = 0; e < a.length; e += 1) a[e] += src[e] / K;
        }
      }
      jointForce.set(avg.jf); jointMoment.set(avg.jm); servoTorque.set(avg.st); reaction.set(avg.re); pinForce.set(avg.pf); tiltMoment.set(avg.tm);
      target.set(keepTarget);
      params.mode = keepMode;
      return drift;
    }

    function step(frameDt = 1 / 60) {
      const h = frameDt / params.substeps;
      for (let s = 0; s < params.substeps; s += 1) substep(h);
    }

    function settle(maxSubsteps = 4000, tol = 1e-7) {
      for (let s = 0; s < maxSubsteps; s += 1) {
        const px = Float64Array.from(bx), py = Float64Array.from(by), pz = Float64Array.from(bz);
        const pT = Float64Array.from(T), pth = Float64Array.from(th), ps = Float64Array.from(setpoint);
        substep(1 / 240);
        let moved = 0;
        for (let b = 0; b < nb; b += 1) {
          moved = Math.max(moved, Math.abs(bx[b] - px[b]), Math.abs(by[b] - py[b]), Math.abs(bz[b] - pz[b]), Math.abs(th[b] - pth[b]) * geom.siteRadius);
        }
        for (let k = 0; k < 9 * nb; k += 1) moved = Math.max(moved, Math.abs(T[k] - pT[k]) * geom.siteRadius);
        let pending = anchorMoved > 1e-9;
        for (let i = 0; i < n; i += 1) if (Math.abs(ps[i] - setpoint[i]) > 1e-12) pending = true;
        if (!pending && moved < tol) return s + 1;
      }
      return maxSubsteps;
    }

    function contactPoints(tol = 1e-3) {
      const out = [];
      for (const ct of contacts) {
        const g = contactGeom(ct);
        if (g.C > tol) continue;
        const a = ct.bodyA, b = ct.bodyB;
        out.push({ x: 0.5 * (bx[a] + g.rax + bx[b] + g.rbx), y: 0.5 * (by[a] + g.ray + by[b] + g.rby), z: 0.5 * (bz[a] + bz[b]),
          layer: a & 1, cellA: a >> 1, cellB: b >> 1, gap: g.C });
      }
      return out;
    }

    // Joint report: hole points, lateral offset, separation, tilt, budget use.
    function jointReport(jid) {
      const j = joints[jid], js = jointState(j), g = j.g;
      const budget = g.b > 1e-9 ? budgetUsed(g, js) / g.b : (js.lateral > 1e-6 || js.alpha > 1e-6 ? Infinity : 0);
      return {
        id: jid, kind: j.kind, cell: j.cell, pin: j.pin, edge: j.edge, top: js.pp, bottom: js.pq, axis: js.nu,
        lateral: js.lateral, separation: js.sep, tilt: js.alpha, budgetUse: budget,
        violation: Math.max(0, jointViolation(j, js)),
        force: [jointForce[3 * jid], jointForce[3 * jid + 1], jointForce[3 * jid + 2]], moment: jointMoment[jid],
      };
    }

    // ---- public API ---------------------------------------------------------
    // A new command or boundary re-arms the out-of-plane branch search at once.
    function rearmSearch() { searchSkip = 0; searchBackoff = 0; }
    function setTarget(i, q) { target[i] = Math.max(params.qMin, Math.min(params.qMax, q)); rearmSearch(); }
    function setAllTargets(q) { for (let i = 0; i < n; i += 1) setTarget(i, q); }
    function setMode(i, md) {
      if (!MODES.includes(md)) throw new RangeError(`Unknown cell mode ${md}`);
      if (md === "locked") held[i] = cellQ(i);
      if (md === "driven" && mode[i] !== "driven") target[i] = setpoint[i] = cellQ(i);
      mode[i] = md;
    }
    function setAllModes(md) { for (let i = 0; i < n; i += 1) setMode(i, md); }
    function setLoad(i, forceMilliNewton) { load[i] = forceMilliNewton; }
    // Anchors hold the bottom plate. lockZ: also height. clamp: also tilt.
    function anchor(i, lockZ = false, clamp = false) {
      const b = 2 * i;
      anchors.set(i, { x: bx[b], y: by[b], z: bz[b], lockZ: lockZ || clamp, clamp, T: T.slice(9 * b, 9 * b + 9) });
      rearmSearch();
      contactsValid = false;
    }
    // Move an anchored cell's bottom plate to a goal position (only given
    // coordinates change), at most params.anchorRate per substep.
    function setAnchorGoal(i, goal) {
      const a = anchors.get(i);
      if (!a) throw new RangeError(`Cell ${i} is not anchored`);
      a.goal = { x: goal.x ?? a.x, y: goal.y ?? a.y, z: goal.z ?? a.z };
    }
    // Press free bodies toward per-cell heights in the next substep (a mold).
    function pressHeights(zTargets) { heightSeed = Float64Array.from(zTargets); }
    function release(i) { anchors.delete(i); rearmSearch(); }
    function clearAnchors() { anchors.clear(); }

    function snapshot() {
      return {
        bx: Float64Array.from(bx), by: Float64Array.from(by), bz: Float64Array.from(bz), T: Float64Array.from(T), th: Float64Array.from(th),
        mode: mode.slice(), target: Float64Array.from(target), setpoint: Float64Array.from(setpoint),
        held: Float64Array.from(held), load: Float64Array.from(load),
        anchors: new Map([...anchors].map(([k, v]) => [k, { ...v, T: v.T.slice(), goal: v.goal ? { ...v.goal } : undefined }])),
      };
    }
    function restore(s) {
      bx.set(s.bx); by.set(s.by); bz.set(s.bz); T.set(s.T); th.set(s.th);
      s.mode.forEach((md, i) => (mode[i] = md));
      target.set(s.target); setpoint.set(s.setpoint); held.set(s.held); load.set(s.load);
      anchors.clear(); s.anchors.forEach((v, k) => anchors.set(k, { ...v, T: v.T.slice(), goal: v.goal ? { ...v.goal } : undefined }));
      vel.fill(0);
      contactsValid = false;
      updateCells();
    }

    return {
      lattice, params, geom, prims, joints,
      state: { x, y, z, th, bx, by, bz, T, mode, target, setpoint, held, load, anchors },
      forces: { pin: pinForce, joint: jointForce, jointMoment, tiltMoment, servoTorque, reaction, get contacts() { return contactForces; } },
      get contacts() { return contacts; },
      get projectionResidual() { return projectionResidual; },
      get stallKind() { return stallKind; },
      get stalledCount() { return stalledCount; },
      get lastStepAccepted() { return lastStepAccepted; },
      get anchorStalled() { return anchorStalled; },
      get attemptsUsed() { return attemptsUsed; }, // attempts the last substep needed (1 = full step)
      get qpIterations() { return qpIterations; },
      get time() { return time; },
      stalled, pinJoint,
      cellQ, normal, bodyNormal, bodyPoint, sitePoint, worldPoint, offsetOf, jointReport, violationBreakdown,
      tiltLimit: () => armG.alphaMax, staticForces, contactPoints, step, substep, settle,
      detectContacts, primDistance, updateWorldPrims,
      setTarget, setAllTargets, setMode, setAllModes, setLoad, anchor, setAnchorGoal, pressHeights, release, clearAnchors, snapshot, restore,
    };
  }

  RAD.solver = { DEFAULT_PARAMS, MODES, DEG, BDOF, createSolver, segmentClosest, rotateTilt };
  if (node) module.exports = RAD.solver;
})(typeof window === "undefined" ? globalThis : window);
