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

## Paper experiments (RoboSoft 2027)

The **Paper experiments** tab, and `node cli/rad.js paper` on the command
line, reproduce every simulation result in *Reconfigurable Auxetic Devices
(RADs): Engineered Backlash as a Source of Compliance in Soft Robotic
Surfaces*. They use the paper's own reduced-order model in `core/paper.js`:

- Eq. 3 dead-band coupling on a cell grid, starting from the previous state;
- θ = 150 − 70α;
- a strip height model with the frame boundary condition;
- the inverse α* map.

| Experiment | What it reproduces |
| --- | --- |
| Eq. 1–3 | Δϕ = 5.74°, DO = 7 cells, chain propagation profile |
| Fig. 2B | DO over (b/L, L) with the ±0.10 mm tolerance band, L ≥ 10 mm |
| Fig. 3A | Zones without backlash (sharp) vs with backlash (graded) |
| Fig. 3B–C | Lock-held linear gradient and expanded corners |
| Fig. 4B | Curvature bound (one-pager pin tilt): R_min ≈ 16 mm vs ≈ 17 mm |
| Fig. 5 | NACA 0018 and 2408 on 11×8: < 2% of chord over 10 trials |
| Fig. 6 | 22×5 blended surface, span-wise Δθ inside the dead band |
| Fig. 7 | 18 servos on 165 cells, full α range, surface area and its CV |
| Fig. 8–9 | Dilation-wave transport (quasi-static track), extended sphere model |
| Model checks | Die-off in the 3D contact model; a 20 g hold on a locked lattice |

Each experiment provides:

- editable parameters;
- a **paper vs simulation** table (matches / differs / info);
- SVG charts, data tables and the assumptions it makes;
- a 3D view of the α field and heights;
- CSV, JSON and SVG export, and a **Copy link** that encodes its parameters;
- a measured-data upload (CSV) for Figs. 3B–C, 4, 5, 7 and 9, which adds
  measured-vs-model errors (for example the Fig. 7 area MAE).

**Run all** runs every experiment, then **Download report** produces one
self-contained HTML file to send to collaborators. Runs happen in a Web
Worker when the page is served over http.

Current state: 23 quantities match the paper and 2 differ.

- NACA 0018's nominal peak error is 1.7% at the cell centres (≈ 1% in the
  paper; 0.86% at the joints). This is leading-edge discretization.
- The 5-cell chord of the blended surface gives 3% error on its 0018 section.

The Fig. 9 extended model (friction, rolling, dwell-time aging) is
uncalibrated. It does not yet reproduce the regime ordering and is meant to
be fitted to the tracked data. The 3D-model die-off check shows the contact
model's joints absorbing more rotation than Eq. 3 assumes. Assumptions the
paper does not state (zone values, lock positions, actuator placement, pin
diameter, height-servo stroke) are listed in each experiment.

```bash
node cli/rad.js paper                  # all experiments -> outputs/*.csv|json|svg + rads_simulation_report.html
node cli/rad.js paper --exp fig5,fig9  # selected experiments
node cli/rad.js paper --hifi           # include the 3D contact-model checks
node cli/rad.js paper --measured fig7=areas.csv
```

## Desktop app and sharing

| Route | How |
| --- | --- |
| Double-click launcher (needs Node.js) | `Start RAD Simulator.command` (macOS) or `Start RAD Simulator.bat` (Windows) |
| Installable offline app | Open it over http (`npm start`), then use Chrome/Edge **Install app**. A service worker caches it for offline use. |
| Standalone desktop app | `npm install` once (downloads Electron), then `npm run desktop`; `npm run desktop:build` packages a .dmg, .exe or AppImage into `dist/` |
| Same-network sharing | `npm run share` listens on your LAN and prints the address |
| Web app for collaborators | `.github/workflows/pages.yml` publishes `core/` and `web/`, plus a freshly generated report, to GitHub Pages. Enable it under Settings > Pages > Source: GitHub Actions. |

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

## Design from a molding surface

`core/design.js` (the **Design** tab) goes the other way: it starts from the
surface a part has to be formed on and specifies the lattice that can hold it.

**Input.** One of:

- an example product (shallow dish, contoured seat pan, car door skin, wing
  skin panel, helmet crown, boat hull section), at real size;
- a points file of `x, y, z` rows in any frame (mm, cm, m or inch; Z, Y or X
  up). The footprint is turned so its long axis runs along the lattice
  columns, binned onto a grid, gaps filled and lightly smoothed;
- an STL (binary or ASCII) or OBJ mesh of an example product. It is viewed
  along the up axis and its top face (or bottom face, mirrored as the mold
  sees it) becomes the molding surface.

**Analysis.** Footprint, depth, steepest slope, principal curvatures from the
second fundamental form of the graph surface, Gaussian curvature (singly or
doubly curved), and the in-plane stretch λ = (1 + |∇z|²)^¼ a flat sheet needs.

**Sizing rules.**

- *Cell size.* A chord of length p on a curve of radius R misses it by the
  sagitta p²/(8R), so the pitch is the largest p with p²/(8 R₉₅) ≤ tolerance
  (R₉₅ is the 95th-percentile radius, so one noisy sample cannot set the
  lattice). It is then clamped to at most 30 cells per side, at least 4
  across, and an 8–60 mm cell radius. The cross is scaled from the CAD cell
  (radius 22.1 mm, plate 4 mm, pin 3 mm).
- *Backlash.* Neighbours on curvature κ tilt by θ = κp relative to each other.
  A floating pin tilts at most α_max = 2θ_plate(d, D, t), and that tilt shares
  the backlash budget |e|/b + |α|/α_max ≤ 1 with in-plane play, so half the
  budget is given to tilt: b = D − d is the smallest clearance with
  α_max ≥ 2θ (rounded up to 0.05 mm).
- *Axial play.* The preload limit α ≤ e/r_c gives e = 1.2 θ r_c, capped at half
  the plate thickness.
- *Actuators.* Free play per edge is about 3 arcsin(b/L) (the simulated
  die-off). Where the dilation angle changes by less than that per cell, free
  cells follow and every 2nd or 3rd cell is actuated; otherwise every
  interior cell.
- *Travel.* Cells dilate about 13% between 28° and 62°. Surfaces needing more
  stretch are flagged.
- *Frame.* Perimeter cells are anchored on posts standing on a base plate,
  each post as tall as the surface height over that cell. Rails join the
  posts and set the boundary heights. The target is offset so the anchored
  cells sit at z = 0 on average.

**Build this design** sets the lattice inputs (rows, columns, cell radius L,
plate t, pin and hole Ø, axial play), builds it, and loads the surface into
**Target shape** with the recommended boundary, actuators and the mold, lock,
correct strategy. Free-form shaping without gravity leaves the interior
where buckling puts it, which is far less accurate. For example, the
recommended seat pan is held to under 0.01 mm RMS by mold, lock, correct,
and the dish to 2.6 mm RMS (8% of its range, since it needs 8% stretch).
Free-form shaping leaves 26–41% error on these designs. **Design JSON**
exports the analysis, the specification and the frame post heights.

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
- **Lattice**: cell radius L (scales the whole cross), plate thickness t,
  hole/pin Ø, centre-pin Ø, and axial play e. Readouts show θ_max, α_max and
  the preload limit.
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
- **Design**: see "Design from a molding surface" above.
- **Frame and boundary supports** (Display): a base plate, a post under
  every anchored cell, a clamp pad, and rails joining the posts around the
  boundary. Posts follow the anchors as they move.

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
core/design.js     molding-surface import (points, STL, OBJ, products), curvature analysis, lattice sizing, frame
core/paper.js      the RoboSoft 2027 paper's model and every experiment, CSV/HTML report
core/plot.js       dependency-free SVG charts (browser and CLI)
web/experiments.js Paper experiments workspace; web/worker.js runs experiments off the page
web/sw.js, manifest.webmanifest   installable offline app (PWA)
desktop/main.js    Electron shell; Start RAD Simulator.command / .bat launchers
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
