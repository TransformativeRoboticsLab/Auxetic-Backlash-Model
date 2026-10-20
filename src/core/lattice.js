// Lattice topology and assembled initial pose.
//
// Each cell owns two rigid bodies (lower and upper cross) on a shared axis.
// Cells form a checkerboard of two site-labelling patterns (parity 0 / 1);
// every neighbouring pair is joined by two pins, each pin joining an upper
// cross of one cell to a lower cross of the other. The pin table is the V2
// fixed mechanism (two_cell_attachment.js connectionPinPairs), with y-edges
// equal to x-edges rotated by 90 deg.
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});
  const G = typeof module !== "undefined" && module.exports ? require("./geometry.js") : RAD.geometry;

  const LOWER = 0, UPPER = 1;
  // Parity-1 cells carry a -90 deg label offset between their two crosses, so
  // every cell reports the same physical drive angle q in a uniform state.
  const DRIVE_OFFSET = [0, -Math.PI / 2];

  // [fromLayer, fromSite, toLayer, toSite] for each of the two pins on an edge.
  const PIN_TABLE = {
    x: [
      [[UPPER, "east", LOWER, "south"], [LOWER, "north", UPPER, "south"]],
      [[LOWER, "north", UPPER, "west"], [UPPER, "north", LOWER, "south"]],
    ],
    y: [
      [[UPPER, "north", LOWER, "east"], [LOWER, "west", UPPER, "east"]],
      [[LOWER, "west", UPPER, "south"], [UPPER, "west", LOWER, "east"]],
    ],
  };

  // Exact two-cell loop closure for a parity-0 cell at the origin with lower
  // cross at 0 and upper cross at q: returns the neighbour centre and angles.
  function pairClosure(q, geom) {
    const r = geom.siteRadius;
    const pe = [r * Math.cos(q), r * Math.sin(q)]; // A upper east
    const pn = [0, r]; // A lower north
    const m = [(pe[0] + pn[0]) / 2, (pe[1] + pn[1]) / 2];
    const dx = pn[0] - pe[0], dy = pn[1] - pe[1];
    const half = Math.hypot(dx, dy) / 2;
    if (half >= r) return null;
    const h = Math.sqrt(r * r - half * half);
    const nx = -dy / (2 * half), ny = dx / (2 * half);
    const cands = [[m[0] + h * nx, m[1] + h * ny], [m[0] - h * nx, m[1] - h * ny]];
    const c = Math.hypot(...cands[0]) > Math.hypot(...cands[1]) ? cands[0] : cands[1];
    const beta = Math.atan2(pe[1] - c[1], pe[0] - c[0]) + Math.PI / 2;
    const upper = Math.atan2(pn[1] - c[1], pn[0] - c[0]) + Math.PI / 2;
    return { center: c, lower: beta, upper };
  }

  // options: rows, cols, q0 (rad), geometry overrides, mask(row, col) -> bool
  function buildLattice(options = {}) {
    const rows = options.rows || 1;
    const cols = options.cols || 3;
    const geom = { ...G.DEFAULT_GEOMETRY, ...(options.geometry || {}) };
    const q0 = options.q0 ?? (45 * Math.PI) / 180;
    const mask = options.mask || (() => true);
    const closure = pairClosure(q0, geom);
    if (!closure) throw new RangeError("Initial drive angle cannot close the pin loop");
    const step = closure.center;
    const stepY = G.rot(step, Math.PI / 2);

    const cells = [];
    const index = new Map();
    for (let row = 0; row < rows; row += 1) {
      for (let col = 0; col < cols; col += 1) {
        if (!mask(row, col)) continue;
        const parity = (row + col) % 2;
        const cx = col * step[0] + row * stepY[0];
        const cy = col * step[1] + row * stepY[1];
        const lower = parity === 0 ? 0 : closure.lower;
        const upper = parity === 0 ? q0 : closure.upper;
        const id = cells.length;
        index.set(`${row},${col}`, id);
        cells.push({
          id, row, col, parity,
          bodies: [2 * id + LOWER, 2 * id + UPPER],
          driveOffset: DRIVE_OFFSET[parity],
          init: { x: cx, y: cy, lower, upper },
        });
      }
    }

    const edges = [];
    const pins = [];
    for (const cell of cells) {
      for (const [axis, dr, dc] of [["x", 0, 1], ["y", 1, 0]]) {
        const other = index.get(`${cell.row + dr},${cell.col + dc}`);
        if (other === undefined) continue;
        const edge = { id: edges.length, axis, a: cell.id, b: other, pins: [] };
        for (const [la, sa, lb, sb] of PIN_TABLE[axis][cell.parity]) {
          edge.pins.push(pins.length);
          pins.push({
            id: pins.length, edge: edge.id,
            bodyA: cell.bodies[la], siteA: sa, localA: G.siteLocal(sa, geom),
            bodyB: cells[other].bodies[lb], siteB: sb, localB: G.siteLocal(sb, geom),
          });
        }
        edges.push(edge);
      }
    }

    // Same-layer body pairs of different cells that can ever touch
    // (8-neighbourhood); lower crosses only meet lower crosses, and so on.
    const contactPairs = [];
    for (const cell of cells) {
      for (const [dr, dc] of [[0, 1], [1, -1], [1, 0], [1, 1]]) {
        const other = index.get(`${cell.row + dr},${cell.col + dc}`);
        if (other === undefined) continue;
        for (const layer of [LOWER, UPPER]) contactPairs.push([cell.bodies[layer], cells[other].bodies[layer]]);
      }
    }

    return { rows, cols, geom, q0, cells, index, edges, pins, contactPairs, pitch0: Math.hypot(...step) };
  }

  // Footprint masks in grid units: "rect", "disk" (inscribed circle) or
  // "ring" (disk with a central hole of 40% of the radius).
  function shapeMask(shape, rows, cols) {
    if (!shape || shape === "rect") return () => true;
    const cr = (rows - 1) / 2, cc = (cols - 1) / 2;
    const R = Math.min(rows, cols) / 2;
    return (row, col) => {
      const d = Math.hypot(row - cr, col - cc);
      if (d > R) return false;
      return shape !== "ring" || d >= 0.4 * R;
    };
  }

  RAD.lattice = { LOWER, UPPER, DRIVE_OFFSET, PIN_TABLE, pairClosure, buildLattice, shapeMask };
  if (typeof module !== "undefined" && module.exports) module.exports = RAD.lattice;
})(typeof window === "undefined" ? globalThis : window);
