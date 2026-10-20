# RAD Lattice V3: backlash and contact simulator

V3 rebuilds the Ahyan Virtual Simulation workbench around one physical model: a
lattice of rigid RAD cells joined by pins with real clearance, whose bodies can
touch. Backlash, die-off, hysteresis and jamming are not prescribed in V3. They
emerge from the pin-hole clearance and body contact. The same JavaScript core
runs in the browser and in Node, so interactive results and batch results agree.

## Run it

**In a browser (no install).** Open `web/index.html` in Chrome, Edge or
Firefox. The scripts are plain files and Three.js is vendored in `web/vendor/`.

**With a local server** (if your browser blocks `file://` pages):

```bash
node cli/serve.js
```

Then open http://127.0.0.1:8771/web/index.html. You can also run
`python3 -m http.server 8771` from this folder.

**Headless experiments (Node 18+):**

```bash
node cli/rad.js range                         # contact-limited uniform drive range
node cli/rad.js backlash --cols 10 --pin 3.0  # one actuator, free neighbours
node cli/rad.js hysteresis --cols 6 --probe 0,3
node cli/rad.js clearance --cols 10           # die-off reach vs pin diameter
node cli/rad.js scenario examples/anchored_row.json
```

Results go to `outputs/` as CSV/JSON (`--out <dir>` to change).

**Tests:**

```bash
npm test
```

## The model

| Item | What V3 does |
| --- | --- |
| Bodies | Every cell is **two rigid crosses**, bottom and top, each with its own 3D position, tilt and in-plane spin. Joined only by the centre pin, the top and bottom of a cell can sit off-angle from one another. The drive angle `q` is the relative spin (parity-1 cells carry the −90° label offset). |
| Pin joints | The centre pin of each cell and the two pins on every neighbour edge all use the pin-in-hole backlash law from `pin_backlash_one_pager.pdf`, with pin Ø d, hole Ø D, backlash b = D − d, plate thickness t. See the joint-math table below. |
| Body contact | Same-layer crosses of different cells collide as capsule/disk unions (in-plane), frictionless and non-penetrating. |
| Actuators | **driven**: a servo to a target, rate-limited, stalls at `servoStallTorque` (180 N·mm). **locked**: a mechanical dilation lock (`lockHoldingTorque`, unlimited by default). **free**: backdrivable, holds against `freeFriction` (2 N·mm) and then slips. |
| Boundary | Anchors act on a cell's bottom cross: **XY**, **XYZ**, or **Clamp** (XYZ plus tilt). |
| Gravity and loads | Real weight (12 g per cell, 9.81 m/s²) plus per-cell vertical loads in N. These act once at least one cell is anchored in Z. |
| Forces | The constraint multipliers divided by the pseudo-time are the physical forces: pin and centre-pin force vectors, contact normal forces, servo torques and anchor reactions. **Solve static forces** (`solver.staticForces()`) holds the servos, relaxes the pose to rest under load, and averages the result. At rest the anchor reactions balance weight minus loads. |
| Quasi-static solver (default) | Each substep is an implicit step: `min ½τ⁻¹ΔxᵀMΔx − fᵀΔx` subject to all linearised constraints. That means projecting the gravity-predicted pose onto the feasible set, which gives rate-independent backlash with real loads. The dual QP is solved with a primal-dual active set and Jacobi-scaled CG, with box bounds for torque limits. Sequential passes re-linearise, and regularisation is continued down across passes. |
| Blocked steps | Steps are bisected. A flat sheet held by two or more Z anchors is a bifurcation point, so a blocked step is also tried from a trial buckling bump, and the result is kept only if it lets the servo move further. This is how an expanding cell between XYZ anchors **pops out of plane**. Stalls are labelled `contact`, `torque`, `boundary` or `solver`. |
| Dynamic solver (optional) | The same constrained step with τ = h², carrying velocity, plus damping. |

### Joint math (from the one-pager)

| Relation | Formula |
| --- | --- |
| Tilt of one plate on the pin (exact contact `d + t sinθ = D cosθ`) | θ_max = arccos(d/√(D²+t²)) − arctan(t/D) |
| Two plates on a floating pin | α_max = θ_max(t₁) + θ_max(t₂) |
| Shared clearance budget (lateral play and tilt draw on the same b) | \|e\|/b + \|α\|/α_max ≤ 1 |
| Axial preload limit | \|α\| ≤ e_ax/r_c (r_c = pad or hub radius) |
| Plates stay stacked | 0 ≤ axial separation ≤ e_ax |

The budget row is the one-pager's `2e_r + t|θ| ≤ b`, summed over both plates and written with the exact θ_max, so it reproduces both endpoints exactly. The norms are smoothed by 0.5% of their range to stop the linearisation chattering at the e = 0 / α = 0 corner, so the raw budget can exceed 1 by at most about 1%. With the defaults (d = 3.0, D = 3.4, t = 4 mm, e_ax = 0.5 mm):

- θ_max = 5.51° per plate
- α_max = 11.03° per joint
- preload limit = 5.85° (arm pads) and 6.23° (centre pin)

`geometry.plateTiltLimit` reproduces the one-pager's worked example (d = 6, b = 0.05: 0.48°, 0.94°, 6.48°). Section 3 of the one-pager, Lankarani–Nikravesh penalty contact and the tilt dead-zone ODE, is not used yet. V3 treats contacts and the dead zone as hard limits, which is the k → ∞ limit of that model.

### What it reproduces (checked by `npm test`, 15 tests)

- Exact assembly and uniform contraction at zero clearance. Body contact limits uniform drive to **25.62°–64.38°**, and the servo pushes into the stop at its stall torque.
- Clearance: finite die-off that shrinks as play grows. Hysteresis on reversal.
- The **top and bottom crosses go off-angle** within the centre-pin budget.
- An expanding cell between two XYZ anchors **pops out of plane**.
- Gravity: a row hung between two XYZ anchors sags, every joint stays within its limits, and the anchor reactions carry its weight to within 3%.
- Locks and anchors hold. The tilt formula matches the one-pager.

### Limits and assumptions

- **Uncalibrated.** Geometry comes from the V2 CAD constants. The centre-pin Ø and the axial play `e_ax` are not measured; both are inputs. There is no friction at pins or contacts, so a loaded frictionless mechanism slides slowly along its clearances. Forces are exact only at rest, and **Solve static forces** relaxes the pose there first.
- Each joint's stacking can fold only one way (the upper plate rests on the lower). The pop direction is therefore set by the geometry; `buckleDirection` is only a hint.
- With gravity off and axial play, nothing holds the stacked plates together, and they can float apart within e_ax.
- Body contact is in-plane only.
- Performance: strings and sheets up to about 10×10 are interactive. Gravity with cantilevered (one-side-supported) cells converges slowly. A single actuator driving a large free sheet can stall early for numerical reasons (`solver`).

## Target shapes (inverse design)

`core/inverse.js` takes a target surface z = h(u, v) and searches for the
boundary conditions, selective cell dilation and locks that make the
backlash lattice approximate it.

**Target input.** Targets use a lattice-aligned frame: u along the columns,
v along the rows, origin at the lattice centre, in mm. `un` and `vn` are the
same coordinates normalised to −1…1 across the footprint. A target can be:

- a preset: dome, Gaussian bump, cylinder, saddle or wave, with height H
  (negative H gives a bowl);
- an expression in `un`, `vn`, `u`, `v` and `H`, for example
  `H*(1-un*un)*(1-vn*vn)`;
- a points file of `u, v, z` lines in mm, interpolated by inverse distance
  weighting.

**Plan (from geometry).**

- *Boundary conditions:* the perimeter cells (or two opposite edges, or the
  corners) are anchored in XYZ and ramped to the target height under them
  (`solver.setAnchorGoal`).
- *Selective dilation:* to cover z = h a flat sheet must stretch by the area
  ratio √(1 + |∇h|²). RAD cells dilate isotropically (the RLABS conformal-map
  view), so each cell takes λ = (1 + |∇h|²)^¼. A base angle is picked so the
  largest λ stays reachable, and each cell's drive angle comes from the exact
  pair-closure pitch: pitch(q) = λ · pitch(q_base).
- *Actuators:* all interior cells, or every 2nd or 3rd cell. The others are
  either free (moved by backlash propagation, with friction) or
  dilation-locked.

**Strategies.**

- `freeform`: anchors and dilation, with the sheet's loads (gravity) and the
  buckling of blocked expansion taking it out of plane.
- `mold`: press the sheet onto the target as a conformal mold
  (`solver.pressHeights`), lock every cell at the angle it reached, release
  the mold, and let it spring back under its loads. This follows the RLABS
  molding demonstrations.

**Closed-loop refinement.** Both strategies then correct the actuated cells'
angles by Levenberg–Marquardt on the measured height error. The Jacobian is
taken by finite differences on the live backlash model, so dead zones,
propagation, joint limits and buckling are all inside the loop. This is the
simulator counterpart of the RLABS gradient-descent correction of locking
angles. Finally every cell can be dilation-locked, so locks hold the shape
instead of servos.

**What to expect.**

- The joints' slack (lateral play, the tilt budget and axial play) already
  admits gentle shapes with almost no dilation. For example, a 6 mm dome over
  a 4×4 sheet needs λ = 1.003, about 0.2°, which is smaller than the
  backlash. Such shapes appear only when something pushes the sheet into
  them: gravity (bowls), a mold, or buckling.
- Without gravity, a free-form sheet stays flat unless dilation forces it out
  of plane, so enable gravity or use the mold strategy.
- Deep shapes are limited by the joint tilt ranges. For example, a 25 mm dome
  over a 4×4 sheet needs about 14° between neighbours against an 11° limit.
  The result reports the remaining error as a share of the target range.
- The cost is one short settle per actuated cell per iteration. Lattices up
  to about 6×6 with every-cell actuation are practical; use every-2nd-cell
  actuation for larger ones.

```bash
node cli/rad.js shape --rows 5 --cols 5 --target dome --height -8 --gravity --iters 3
```

Other `shape` options: `--strategy mold`, `--boundary perimeter|ends|corners|none`,
`--actuators all|grid:2`, `--others free|locked`, `--expression "H*un*vn"`,
`--points surface.csv` and `--no-lock`. The command writes
`outputs/shape_cells.csv` (per-cell height, target and error) and
`outputs/shape_plan.json` (anchors, actuated angles and error history).

## Using the browser app

- Click a cell to select it. Shift-click to set a **probe**: the hysteresis
  chart plots probe angle against selected-cell angle.
- **Scenario** presets: all servo-driven; one actuator with free neighbours
  (backlash propagation); one actuator with locked neighbours; all free. In the
  single-actuator presets, clicking another cell moves the actuator.
- **Selected cell**: mode (driven, free, locked), target angle, XY/XYZ/Clamp
  anchor, a vertical load, and a sweep that cycles the target between two
  angles. Readouts show the top-vs-bottom tilt and offset, the servo torque,
  and the anchor reaction.
- **Lattice**: hole/pin Ø, centre-pin Ø, and axial play e. Readouts show
  θ_max, α_max and the preload limit.
- **Forces**: live values (exact at rest) and **Solve static forces**.
- **Exaggerate out-of-plane**: magnifies heights and plate tilts for display,
  since real tilts are fractions of a degree.
- **Display**: colour by Δq from a reference snapshot (**Set reference**),
  drive angle, local dilation, height or mode. Load-bearing pins are red and
  contact points are yellow.
- **Die-off** chart: the largest |Δq| at each grid distance from the selected
  cell.
- **Export**: full state as JSON, or a per-cell CSV.
- **Target shape**: pick a surface (or write an expression, or load a points
  file), the strategy, boundary, actuators and the treatment of the other
  cells. **Preview** draws the target as a green translucent surface;
  **Shape lattice** runs the plan and the refinement live, showing the error
  history and colouring cells by height − target. **Plan JSON** exports the
  result.

## Scenario files

```json
{
  "lattice": { "rows": 1, "cols": 8, "hole": 3.4, "pin": 3.0, "q0": 45, "shape": "rect" },
  "params":  { "gravity": 9810 },
  "actions": [
    { "mode": "free", "cells": "all" },
    { "anchor": [0, 0], "z": true },
    { "mode": "driven", "cell": [0, 3] },
    { "settle": 3000, "reference": true },
    { "target": 52, "cell": [0, 3] },
    { "settle": 6000 },
    { "snapshot": "actuated", "source": [0, 3] }
  ]
}
```

Cells are `[row, col]`, 0-based. `cells` can be `"all"`, `"driven"` or a list.
`params` overrides any `DEFAULT_PARAMS` key in `core/solver.js`.

## Files

```text
core/geometry.js   cross geometry, pin play, angular backlash, pin tilt limit
core/lattice.js    topology (cells, pins, contact pairs), exact assembly, shape masks
core/solver.js     two-body cells, one-pager pin joints, quasi-static/dynamic constrained solver, forces
core/analysis.js   pin engagement, contact, dilation, die-off, summary
core/inverse.js    target surfaces, shape plans, closed-loop shaping (inverse design)
core/index.js      Node entry point
web/               browser app (index.html, app.js, renderer.js, charts.js)
cli/rad.js         headless experiments; cli/serve.js static server
tests/             node:test suite
examples/          scenario files
```

## Relation to V2

V2 (`../Ahyan Virtual Simulation/V2/web/two-cell-attachment/`) solves each cell's pair closure on its
own, then lays cells out on a pitch grid. It applies backlash as a
distance-based dead-zone field (`backlash_state.js`) and handles locks with
heuristics. V3 keeps V2's cell geometry and pin table but solves the whole
lattice as one constrained multibody system, so it does not need those
approximations.
