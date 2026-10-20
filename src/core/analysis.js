// Measurements on a solved lattice: pin engagement, penetration, local
// dilation, backlash lag, and die-off from an actuated source.
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});
  const node = typeof module !== "undefined" && module.exports;
  const G = node ? require("./geometry.js") : RAD.geometry;

  const ENGAGE_TOL = 1e-3; // mm: a pin within this of its play limit bears load

  // Inter-cell pins. separation = lateral offset of the two hole centres
  // (the in-plane backlash); budgetUse = (|e|/b + |alpha|/alpha_max), 1 = at
  // the shared clearance limit.
  function pinReport(solver) {
    const { lattice, geom } = solver;
    const play = G.pinPlay(geom);
    let maxViolation = 0, engaged = 0;
    const pins = lattice.pins.map((pin) => {
      const j = solver.jointReport(solver.pinJoint[pin.id]);
      const force = Math.hypot(...j.force); // mN
      const isEngaged = j.budgetUse >= 1 - ENGAGE_TOL / Math.max(play, 1e-9) || force > 1e-6;
      maxViolation = Math.max(maxViolation, j.violation);
      if (isEngaged) engaged += 1;
      return { id: pin.id, edge: pin.edge, a: j.top, b: j.bottom, separation: j.lateral, axialGap: j.separation, tilt: j.tilt,
        utilisation: j.budgetUse, engaged: isEngaged, violation: j.violation, force };
    });
    return { play, pins, maxViolation, engaged, total: pins.length };
  }

  // Centre (hub) pin of each cell: how far the top cross sits off the bottom.
  function hubReport(solver) {
    return solver.lattice.cells.map((c, i) => {
      const j = solver.jointReport(i);
      return { cell: i, lateral: j.lateral, tilt: j.tilt, separation: j.separation, budgetUse: j.budgetUse, violation: j.violation, force: j.force };
    });
  }

  function contactReport(solver) {
    const { lattice, prims } = solver;
    solver.updateWorldPrims();
    let maxPenetration = 0, touching = 0, minClearance = Infinity;
    const touchingPairs = [];
    const { x, y } = solver.state;
    const reach = 2 * G.boundingRadius(solver.geom) + 1;
    for (const [bodyA, bodyB] of lattice.contactPairs) {
      const ia = bodyA >> 1, ib = bodyB >> 1;
      if (Math.hypot(x[ia] - x[ib], y[ia] - y[ib]) > reach) continue;
      let pairMin = Infinity;
      for (let ka = 0; ka < prims.length; ka += 1) {
        for (let kb = 0; kb < prims.length; kb += 1) pairMin = Math.min(pairMin, solver.primDistance(bodyA, ka, bodyB, kb));
      }
      minClearance = Math.min(minClearance, pairMin);
      maxPenetration = Math.max(maxPenetration, -pairMin);
      if (pairMin < ENGAGE_TOL) { touching += 1; touchingPairs.push({ bodyA, bodyB, clearance: pairMin }); }
    }
    return { maxPenetration: Math.max(0, maxPenetration), minClearance: Number.isFinite(minClearance) ? minClearance : null, touching, touchingPairs };
  }

  function edgeReport(solver) {
    const { x, y, z } = solver.state;
    const ref = solver.lattice.pitch0;
    return solver.lattice.edges.map((e) => {
      const pitch = Math.hypot(x[e.a] - x[e.b], y[e.a] - y[e.b], z[e.a] - z[e.b]);
      const na = solver.normal(e.a, [0, 0, 0]), nb = solver.normal(e.b, [0, 0, 0]);
      const tilt = Math.acos(Math.max(-1, Math.min(1, na[0] * nb[0] + na[1] * nb[1] + na[2] * nb[2])));
      const moment = solver.forces ? solver.forces.tiltMoment[e.id] : 0;
      return { id: e.id, a: e.a, b: e.b, axis: e.axis, pitch, dilation: pitch / ref, dz: z[e.a] - z[e.b], relativeTilt: tilt, moment };
    });
  }

  // Per-cell measured drive angle, command error and local dilation (mean
  // incident edge pitch relative to the build pitch).
  function cellReport(solver) {
    const { lattice } = solver;
    const { mode, target, z } = solver.state;
    const edges = edgeReport(solver);
    const sum = new Float64Array(lattice.cells.length), count = new Float64Array(lattice.cells.length);
    for (const e of edges) { sum[e.a] += e.dilation; sum[e.b] += e.dilation; count[e.a] += 1; count[e.b] += 1; }
    const f = solver.forces;
    return lattice.cells.map((c, i) => {
      const nrm = solver.normal(i, [0, 0, 0]);
      const hub = solver.jointReport(i);
      return {
        id: i, row: c.row, col: c.col, mode: mode[i], q: solver.cellQ(i), target: target[i],
        error: mode[i] === "driven" ? solver.cellQ(i) - target[i] : 0,
        dilation: count[i] ? sum[i] / count[i] : 1, z: z[i],
        tilt: Math.acos(Math.max(-1, Math.min(1, nrm[2]))),
        topBottomTilt: hub.tilt, // angle between the top and bottom crosses
        topBottomOffset: hub.lateral, // mm, centre-pin lateral offset
        servoTorque: f ? f.servoTorque[i] : 0, // mN mm
        reaction: f ? [f.reaction[3 * i], f.reaction[3 * i + 1], f.reaction[3 * i + 2]] : [0, 0, 0], // mN
      };
    });
  }

  // Compare the current state with a reference snapshot: which cells moved
  // (|dq| > tol) as a function of grid distance from a source cell.
  function dieOff(solver, reference, sourceId, tol = 1e-4) {
    const cells = solver.lattice.cells;
    const src = cells[sourceId];
    const byDistance = new Map();
    let radius = 0, reached = 0;
    cells.forEach((c, i) => {
      const qRef = reference.th[2 * i + 1] - reference.th[2 * i] - c.driveOffset;
      const dq = solver.cellQ(i) - qRef;
      const d = Math.abs(c.row - src.row) + Math.abs(c.col - src.col);
      const entry = byDistance.get(d) || { distance: d, maxAbsDq: 0, cells: 0 };
      entry.maxAbsDq = Math.max(entry.maxAbsDq, Math.abs(dq));
      entry.cells += 1;
      byDistance.set(d, entry);
      if (Math.abs(dq) > tol) { reached += 1; radius = Math.max(radius, d); }
    });
    return { sourceId, radius, reached, profile: [...byDistance.values()].sort((a, b) => a.distance - b.distance) };
  }

  function summary(solver) {
    const pins = pinReport(solver);
    const contact = contactReport(solver);
    const cells = cellReport(solver);
    const driven = cells.filter((c) => c.mode === "driven");
    const maxDriveError = driven.reduce((m, c) => Math.max(m, Math.abs(c.error)), 0);
    return {
      cells: cells.length,
      pinPlay: pins.play,
      angularBacklash: G.angularBacklash(solver.geom),
      jointTiltLimit: G.jointTiltLimit(solver.geom),
      pinsEngaged: pins.engaged,
      pinsTotal: pins.total,
      maxPinViolation: pins.maxViolation,
      maxPenetration: contact.maxPenetration,
      minClearance: contact.minClearance,
      bodiesTouching: contact.touching,
      maxDriveError,
      jammed: maxDriveError > 0.5 * Math.PI / 180,
      meanDilation: cells.reduce((s, c) => s + c.dilation, 0) / Math.max(1, cells.length),
      zRange: cells.length ? [Math.min(...cells.map((c) => c.z)), Math.max(...cells.map((c) => c.z))] : [0, 0],
      maxTilt: cells.reduce((m, c) => Math.max(m, c.tilt), 0),
      maxTopBottomTilt: cells.reduce((m, c) => Math.max(m, c.topBottomTilt), 0),
      maxTopBottomOffset: cells.reduce((m, c) => Math.max(m, c.topBottomOffset), 0),
      maxHubViolation: hubReport(solver).reduce((m, h) => Math.max(m, h.violation), 0),
    };
  }

  // Force bookkeeping in newtons / newton-millimetres. At rest, anchor
  // reactions balance gravity and applied loads (weight check).
  function forceReport(solver) {
    const { lattice, params, forces } = solver;
    const { anchors, load } = solver.state;
    const pins = lattice.pins.map((p) => {
      const fx = forces.pin[3 * p.id], fy = forces.pin[3 * p.id + 1], fz = forces.pin[3 * p.id + 2];
      return { id: p.id, edge: p.edge, force: Math.hypot(fx, fy, fz) / 1000, vector: [fx / 1000, fy / 1000, fz / 1000] };
    });
    const hubs = lattice.cells.map((c, i) => {
      const fx = forces.joint[3 * i], fy = forces.joint[3 * i + 1], fz = forces.joint[3 * i + 2];
      return { cell: i, force: Math.hypot(fx, fy, fz) / 1000, vector: [fx / 1000, fy / 1000, fz / 1000] };
    });
    const reactions = [...anchors.keys()].map((i) => ({
      cell: i, row: lattice.cells[i].row, col: lattice.cells[i].col, lockZ: anchors.get(i).lockZ,
      force: [forces.reaction[3 * i] / 1000, forces.reaction[3 * i + 1] / 1000, forces.reaction[3 * i + 2] / 1000],
    }));
    const servos = lattice.cells.map((c, i) => ({ cell: i, torque: forces.servoTorque[i] / 1000 }))
      .filter((s) => solver.state.mode[s.cell] !== "free" || s.torque !== 0);
    const supported = [...anchors.values()].some((a) => a.lockZ);
    let applied = 0;
    for (let i = 0; i < lattice.cells.length; i += 1) applied += load[i];
    const weight = supported ? (lattice.cells.length * params.cellMass * params.gravity) / 1000 : 0; // N (kg mm/s^2 = mN)
    const appliedN = supported ? applied / 1000 : 0;
    const reactionZ = reactions.reduce((s, r) => s + r.force[2], 0);
    return {
      units: { force: "N", torque: "N mm" },
      maxPinForce: pins.reduce((m, p) => Math.max(m, p.force), 0),
      maxHubForce: hubs.reduce((m, h) => Math.max(m, h.force), 0),
      maxContactForce: forces.contacts.reduce((m, c) => Math.max(m, c.force / 1000), 0),
      maxServoTorque: servos.reduce((m, s) => Math.max(m, Math.abs(s.torque)), 0),
      weight, appliedLoad: appliedN, reactionZ,
      // Positive residual: reactions short of supporting weight minus loads.
      verticalBalance: reactionZ - weight + appliedN,
      pins, hubs, servos, reactions,
      contacts: forces.contacts.map((c) => ({ ...c, force: c.force / 1000 })),
    };
  }

  RAD.analysis = { ENGAGE_TOL, pinReport, hubReport, contactReport, edgeReport, cellReport, dieOff, summary, forceReport };
  if (node) module.exports = RAD.analysis;
})(typeof window === "undefined" ? globalThis : window);
