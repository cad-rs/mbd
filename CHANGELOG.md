# Changelog

## Unreleased

### A joint's Jacobian in one pass

A profile of HHT-α found most of its time in building the constraint
Jacobian, inside every residual it evaluates.
- **One pass per joint**: a joint's rows were evaluated twelve times, once
  per unit motion of its two bodies, each time with their values and with
  second derivatives that are zero along a unit motion. They are now
  evaluated once with the twelve first derivatives as lanes, each lane the
  arithmetic of the jet it replaces: the same Jacobian to the bit.
- **The step's last evaluation** reads the converged pose and velocities
  from the Newmark update and checks the constraint residual alone, where
  it made a full residual (Jacobian, loads, inertias) only for that.
- **Every result is bit-identical**: the full test suite's output is
  unchanged line for line.
- **HHT-α 1.3 to 1.6 times faster** on the chains of 10 to 200 links (50
  links at 1e-8: 1.03 s to 0.63 s for one simulated second) and 1.15 to
  1.35 times on the Tier C trees; Dormand–Prince 1.07 to 1.15 times
  (`docs/PERFORMANCE.md`).

### Cylinder rollers on cams

A cam profile now touches a cylinder: a roller follower, its axis along
the profile marker's Z, as a cam's roller is.
- **Each end's circle** meets the outline as a ball roller's disc does, at
  the end's height along the extrusion: a line contact through the
  roller's two ends, the full law at each, as a cylinder lying on a plane.
  On the eccentric cam it lifts as the ball does, sinking half as far
  (2.7e-8 m against 5.4e-8 m from the closed-form lift); in a notch it
  rests on both flanks at both ends, `mg/(2√2)` each.
- **A misaligned roller**, its axis a little off the profile's Z, presses
  one end deeper: `mg/2 ± k·h·sin ψ` at its two ends on a flat (Tier A,
  to 1e-9). Its ends are taken as round, true to second order in the tilt.
- A roller whose axis lies across the profile's plane (more than 60° off
  its Z) is `degenerate_force` when the contact is evaluated, as two
  profiles' planes that are not parallel are.
- The pairing gate admits it: `contact_unsupported` remains for a capsule
  or a box against a profile.

### Cylinders exact against boxes, polyhedra and cylinders

A cylinder against a box, a convex polyhedron or another cylinder was a
prism of 64 sides. It is now the cylinder itself, by the separating-axis
test on its own reach (its support function), and the contact points
follow the conventions of the plane.
- **The axes**: the polyhedron's faces and the cylinder's ends; its side,
  from the polyhedron's corners and edges seen along the axis; each of the
  polyhedron's edges against a rim, the least overlap over the edge's arc
  of normals. Against another cylinder: the four ends, each side (the least
  over the directions across its axis), and rim against rim, a search over
  all directions (run only where two rims are within reach of each other).
  Over 2000 random poses each, the least axis is the least overlap over all
  directions (a brute-force search), and each axis's overlap is the one
  along its own normal.
- **The points**: an end on a face is its square clipped to the face, the
  area shares of box against box (a whole end 4); the side on a face is
  its line clipped to the face, two ends at the full law; an edge or a
  side across the side, its ends and deepest point as a capsule's axis on
  a box; a rim on an edge or a rim, one point.
- **What the prism got wrong**:
  - standing on a box it rested on 64 corners at the full law each, 16
    times as stiff as on a plane; lying, on the four corners of one side,
    twice as stiff as on a plane;
  - two cylinders crossed met edge to edge at one turn and side to side at
    another, where two thin side faces share a sliver of area: a tenth as
    stiff for cylinders twice as long as they are wide, so a roller's spin
    changed its contact tenfold;
  - rolling over a face rode over the edges by 0.12 % of the radius.
- **Now**: on a face larger than it, a cylinder standing, tilted, lying or
  rolling rests exactly as on the face's plane (Tier A, to 1e-9); crossed
  cylinders meet at one point whatever their turns; a disc on a disc rests
  on the narrower one's four rim points.
- **Cost**: about a microsecond an evaluation against a box, 5 µs against
  another cylinder, about 40 µs while two rims are within reach.

### A cylinder's end is a face of four

A cylinder on a plane now has four points on each end's rim, the deepest
and one each quarter turn on, where it had three a third of a turn apart
(MuJoCo's layout).
- **An end is a face of four**, as a box's: standing, a cylinder rests
  on four points at the full law each and sinks `mg/(4k)`, as a box on its
  four corners (it sank `mg/(3k)`).
- **Its couple against tilting is `2·k·r²`** for a linear law (it was
  `1.5·k·r²`), the same whichever way the four face, and the most any
  layout of points on the rim gives for the same vertical stiffness.
  `tests/cylinder_benchmarks.rs` checks the couple of a tilted cylinder
  in closed form.
- Lying and rolling are unchanged: the deepest point of each rim.
- `cylinder_slide` (Tier C) moves by 1e-5: the friction moment lifts the
  back point, so the cylinder slides on the front and the two side points,
  and at its `μ·h/r = 0.6` that tilts it exactly as far as three points
  did. Its MuJoCo and Chrono references are regenerated, the scene
  holding the new rest penetration and per-point damping.

## 0.21.0 (2026-12-23)

glam 0.34 and gcs 0.7.0, cylinder contact, a faster factorization and
eigensolver.
- **glam 0.34, breaking for Rust users.** The API's vectors, quaternions
  and matrices are glam 0.34's (from 0.29), with gcs 0.7.0 on the same
  glam. A crate that passes them in or reads them out moves to glam 0.34
  with this one; `docs/INTEGRATING.md` shows the conversion from and to
  nalgebra.
- **Cylinder contact.** `ContactGeometry::Cylinder` is exact against a
  plane, a point, a sphere, a capsule and a mesh, and a prism of 64 sides
  against a box, a convex polyhedron or another cylinder. Tier A closed
  forms; Tier C against MuJoCo and Chrono.
- **Faster.** The saddle factorization keeps its symbolic analysis: the
  factor is 2.5 to 5 times faster and Dormand–Prince 1.2 to 1.5 times,
  with bit-identical results. Modal truncation's small eigenproblems are
  8 to 15 times faster, its results moved in their last bits.
- **gcs 0.7.0 moves some results**: kinematics and statics in their last
  bits, integrated runs within their tolerances, the Geneva drive drawn as
  a NURBS onto the circle's own peak. The Octave plant references are
  regenerated.
- Documents written by 0.20 read unchanged. For Rust, `ContactGeometry`
  has one more variant, so an exhaustive `match` on it needs an arm for
  it.

### Cylinder contact

`ContactGeometry::Cylinder { marker, radius, half_length }`: a cylinder
along the marker's Z, flat at its ends (a roller, a wheel, a disc, a pin
on its end).
- **Exact against a plane, a point, a sphere, a capsule and a mesh.** On a
  plane it has six contact points, three on each end's rim (the deepest
  and two a third of a turn either side). Standing on an end it rests on
  three at a third of the weight each; lying on its side it rests on both
  rims and rolls on them at the closed form (`2/3` of the launch speed
  after sliding, on `r − δ/2`, to 1e-4). A point or a sphere meets its
  nearest face, a capsule its ends and its axis's deepest point, a mesh's
  vertices are pressed out of it.
- **A prism of 64 sides** against a box, a convex polyhedron or another
  cylinder, met as convex polyhedra meet: rolling over a face it rides
  over the edges by up to 0.12 % of the radius.
- A cam profile has no model against it (`contact_unsupported`).
- Tier C: rolling and sliding against MuJoCo (2.9e-4 and 5.0e-3) and
  Chrono (1.9e-3 and 4.6e-4). The larger deviations are traced in
  `tests/tier_c/README.md`: MuJoCo's cylinder slides 0.45 % beyond
  `v₀²/(2μg)`, Chrono's rolls faster than a rigid cylinder can, and this
  crate's tilts more on its three points than Chrono's.

### The saddle factorization keeps its symbolic analysis

The sparse LDLᵀ of `[A Jᵀ; J 0]` now keeps, per laid-out pattern, the
order its entries are summed in, the compressed pattern and the symbolic
analysis (ordering, elimination tree, column counts). A factorization then
sums the values in that order and runs the numeric factorization alone.
The operations and their order are unchanged, so every result is
bit-identical.
- **The factor is 2.5 to 5 times faster**: 6, 29 and 110 µs at 10, 50 and
  200 links, against 15–24, 86–91 and 490–630. That is level with faer's
  assembly and factor together (`docs/PERFORMANCE.md`).
- **Dormand–Prince**, which factors at every stage, runs 1.2 to 1.5 times
  faster on the Tier C trees. HHT-α reuses its factor across steps and
  barely changes. A kinematic sweep is about 15 % faster.
- **The analysis is kept by the summed pattern too.** A static solve's
  stiffness comes with a dozen laid-out patterns that sum to fewer, so it
  still finds its analysis made.

### A faster symmetric eigensolver

Modal truncation's small symmetric problems (its Lanczos and residual
blocks) are solved by Householder tridiagonalization and the implicit QL
iteration (EISPACK's `tred2` and `tql2`) in place of cyclic Jacobi.
- **8 to 15 times faster**: 5.3 µs, 52 µs, 0.30 ms and 2.6 ms at sizes 10,
  30, 60 and 120, against 41 µs, 0.70 ms, 4.6 ms and 33 ms. That is faer's
  speed up to 60, and 2.4 times its time at 120.
- **Same accuracy**: on a random 60 × 60, the residuals are within 1e-13 of
  the largest eigenvalue and the vectors orthonormal to 1e-13.
- Modal truncation's results move in their last bits. No printed check
  changes.

### glam 0.34, gcs 0.7.0

glam 0.34 (from 0.29), together with gcs 0.7.0, which moved to it in the
same step (cad-rs/gcs#9).
- **For Rust users**, the vectors, quaternions and matrices in the API
  are glam 0.34's. A crate that passes them in or reads them out moves to
  glam 0.34 with this one. `docs/INTEGRATING.md` shows the conversion
  from and to nalgebra through arrays.
- **glam 0.34 changes no result.** Every test's printed figure matches the
  same gcs on glam 0.29, to the last bit.
- **gcs 0.7.0 moves some results**, by its changes since 0.6.0 (its sines
  and the like from `libm`, its splines evaluated anew):
  - kinematics and statics in their last bits (the printed checks by at
    most 2e-15);
  - integrated runs within their tolerances (`motor_on_arm` against
    MuJoCo, 3.92e-7 to 3.85e-7 rad);
  - the Geneva drive drawn as a NURBS now gives the circle's own peak
    wheel rate, 14.747541. It was 6.5e-5 off it, which had put it
    nearer Chrono by chance (1.7e-6, now 6.3e-5 as the circle).
- **The Octave plant references are regenerated** (the cart pendulum, the
  spatial chain, the gyroscope). The plant's Ridders differences amplify
  an equilibrium's last bits (3e-11 against the old references); against
  the new ones the plants agree to 1.5e-13.

## 0.20.0 (2026-12-23)

Meshes in contact, faster small models, a fix.
- **Meshes in contact.** The boundary moves: a mesh is numbers and in
  scope, while B-rep and mesh files stay the consumer's.
  - `ContactGeometry::Convex` is a point set's convex hull, as mesh
    contact is in MuJoCo and Simscape Multibody.
  - `ContactGeometry::Mesh` is a closed triangle mesh, convex or not. It
    touches through its vertices under a pressure law, as node contact
    does in RecurDyn and MotionSolve.
  - Tier C against MuJoCo's mesh geoms and Chrono's convex hulls and
    triangle meshes.
- **Faster small models**: Dormand–Prince 1.6 to 2.5 times, HHT-α 1.1 to
  1.8 times. The results are bit-identical.
- **Fixed**: a run could hang when the contact events held the step at
  its minimum.
- **Measured**: the crate's linear algebra against faer
  (`docs/PERFORMANCE.md`), which is not adopted.
- **Every earlier result is unchanged to the bit.** For Rust only,
  `ContactGeometry` has two more variants, so an exhaustive `match` on it
  needs arms for them. Documents written by 0.19 read unchanged.

### The linear algebra measured against faer

`docs/PERFORMANCE.md` measures the crate's own linear algebra against
faer 0.24.4 on the same matrices, pinned. faer is not adopted: about 66
crates for a crate that depends on four, and every result would move in
its last bits.
- **Saddle LDLᵀ**: with this crate's constrained ordering handed in, faer
  is as accurate and factors 3 to 5 times faster, because it keeps the
  symbolic analysis and assembles more cheaply. Its own AMD ordering
  pivots on the constraints' zero diagonal (residuals up to 5e-2). The
  refined solves are within 1.3 times.
- **Francis QR** (modal analysis, linear plants) is faster than faer up
  to size 100, and 1.3 and 2.9 times slower at 200 and 400.
- **Cyclic Jacobi** (modal truncation's small symmetric problems) is 6 to
  30 times slower than faer's tridiagonal method: the place to improve.

### Closed triangle meshes in contact

`ContactGeometry::Mesh { marker, vertices, triangles }` is a closed
triangle mesh, convex or not, in the marker's frame. It touches through
its vertices, node contact as in RecurDyn and MotionSolve's node mode.
- **Where it touches**: each vertex is pushed out of the other geometry
  (a plane, a sphere, a capsule, a box, a convex polyhedron). Two meshes
  press each other's vertices both ways, each carrying half. A vertex
  finds its nearest point on another mesh through a bounding-volume tree,
  and its side from angle-weighted pseudo-normals, concave edges
  included.
- **The law is a pressure**: `Impact`'s stiffness and damping per unit
  area. Each vertex carries its area facing the contact, a third of each
  triangle at it projected onto the contact normal.
  - A face pressed flat carries exactly its area, however it is
    triangulated.
  - A finer mesh converges rather than stiffening.
  - The law is not quite a potential, since the shares follow the
    vertices' facing: an undamped tumbling mesh moved its energy by
    0.1–0.3 % over three impacts.
- **Limits**, as in the commercial node contacts:
  - nothing is sensed between vertices, so a mesh must be finer than the
    patches it touches with;
  - a penetration past half the thinnest wall pushes out the far side;
  - a point has no area to press, so a mesh against a point is refused.
- **Tier A** (`tests/mesh_benchmarks.rs`, unit tests):
  - flat contact sinks to the foundation depth `m·g/(k·A)` on any
    triangulation;
  - a non-convex arch rests on its legs alone;
  - a ball on a meshed slab converges to the elastic foundation's closed
    form `2π·k·h²·(R·ln(R/h) − δ)` (error 2.9e-2 → 3.9e-5 over three
    halvings);
  - a ball settles in a meshed V-groove, each face's force along its
    normal at the foundation force (4.6e-4);
  - a ball rolls on a meshed floor at the closed form (6.4e-4);
  - blocks rest on a meshed floor both ways;
  - meshed blocks slide at the Coulomb rate on a plane and on a mesh;
  - the signed distance of a non-convex mesh matches brute force;
  - the data gates.
- **Tier C**: a meshed block sliding to rest on the ground, against
  Chrono's moving triangle mesh: 1.4e-5 and 1.1e-4 (MuJoCo collides a
  mesh as its convex hull, so it is not compared).
- **A ball rolling on a meshed floor**, measured once against Chrono and
  recorded in `tests/tier_c/README.md`, not run in the suite (66 minutes
  for Chrono):
  - this crate's undamped mesh rolls at the closed form to 2e-5, and a
    coarser floor pins it in Tier A;
  - damped as a point contact, it rolls 5.7 % slower, which is the
    rolling resistance of a damped foundation;
  - Chrono's triangle mesh loses 1.4 % against its own plane.

### Fixed

- **A run could hang at its minimum step.** When the contact events held
  the step at its minimum, the step read back from the clock could come
  out a hair above it. The event location then asked for the same step
  again, forever. Found by a meshed block's third impact. Every earlier
  run is unchanged to the bit: the check now also tests the step asked
  for, which only stops that endless retry.

### Convex polyhedra in contact

`ContactGeometry::Convex { marker, vertices }` is the convex hull of a
point set given in the marker's frame. A tessellated part's vertices give
its hull, as mesh contact does in MuJoCo and Simscape Multibody; a part
with a hollow or a re-entrant corner is several. The roadmap's boundary
moves with it: a mesh is numbers and in scope, B-rep and mesh files stay
the consumer's.
- **The hull** is built once per point set (quickhull). The triangles of
  one flat face merge into one polygon, so a box's hull has six square
  faces. Points inside the hull, or on it but at no corner, are passed
  over.
- **Against a plane** it rests on its corners, each a contact point with
  the full law, as a box on its eight.
- **A point, a sphere or a capsule** meets it at its nearest feature, and
  from inside leaves through the nearest face, as against a box.
- **A box or another polyhedron** meets it by the separating-axis test
  between convex polyhedra. The axes are each side's face normals and the
  edge pairs whose Gauss-map arcs cross. A face contact clips the other
  side's face, its corners carrying their share of the overlap's area; an
  edge pair gives one point. The contact-event control watches the
  deepest point, as for two boxes.
- **Tier A** (`tests/convex_benchmarks.rs`, and unit tests on the hull):
  - Written as its eight corners, a box meets a box exactly as the box's
    closed form does over 400 random poses (223 of them edge to edge).
  - It moves as the box does with the same steps: on a plane, on a box,
    under a capsule, against a ball.
  - Closed forms: a prism resting on its six corners; faces resting on
    faces (a turned hexagon on a hexagon, the dodecagon's `6·(4√3 − 6)`
    shares); the nearest feature of a tetrahedron; crossed ridges at one
    point; a capsule across a ridge.
  - A tumbling polyhedron keeps its energy; the data gates.
- **Tier C**: against MuJoCo's mesh geoms (its convex hulls, multi-point
  collision on) and Chrono's convex hulls.
  - Cases: a house-shaped polyhedron sliding on the ground and on an
    octagonal slab, and a ball off a 60° wedge's edge.
  - Agreement: MuJoCo ≤ 7.8e-4, as for the boxes; Chrono ≤ 4.4e-4.
  - MuJoCo keeps at most four points of a face, not symmetrically: its
    hexagonal prism drifts sideways and slides 1.1 % too far. A face of
    more than four corners is compared with Chrono alone (a hexagonal
    prism, 5.2e-4).
- Every earlier result is unchanged, to the bit; every earlier Tier C
  reference reproduces byte for byte.

### Faster small models

Every result is bit-identical; measured pinned, the least of two runs
(`docs/PERFORMANCE.md`).
- **The saddle factorization's ordering is reused**: it depends only on
  the sparsity pattern, which a run repeats. The last few patterns'
  orderings are kept on each thread.
  - At 10 links the ordering was about three quarters of a factorization.
  - A forward-dynamics solve at 10 links fell from 72 µs to 26.
  - Every Dormand–Prince stage and every output frame factors.
- **The Jacobian's frames move to first order only**, and the residual
  evaluation takes the constraint residuals from the same frames.
- **A Dormand–Prince step builds its problem once**, not once per stage.
- **Against 0.19.0**:
  - Dormand–Prince runs 1.6 to 2.5 times faster on every Tier C case;
    on the four-bar at 1e-6 it now costs what MuJoCo's RK4 does.
  - HHT-α runs 1.1 to 1.8 times faster.
  - A kinematic sweep runs 1.9 times faster.
  - A 200-link chain at 1e-6 runs 1.3 times faster.

## 0.19.0 (2026-12-22)

Review, fixes and speed.
- **Faster**:
  - A large chain simulates in about half the time: the constraint
    Jacobian is placed once per joint, and no arithmetic runs on
    subnormals.
  - The small cases are up to 1.8 times faster.
- **Six fixes** from a code review:
  - Dormand–Prince on steps that do not stay finite, and its minimum
    step;
  - the error static equilibrium reports, and its steps at joint limits;
  - reports on a broken system.
- **Refactor**: one stepping driver for both integrators, and `dynamics`
  split into a directory. No API change.
- **Benchmark**: `docs/PERFORMANCE.md` measures this crate against MuJoCo
  and Chrono on one machine.
- **Behaviour changes**:
  - Dormand–Prince now fails a run its minimum step cannot meet. It used
    to shrink below the minimum.
  - Frame and equilibrium reports, `energy` and `measure` validate the
    system first.
  - Some error hints read differently.

### Fixes from the review

Each fix comes with a test that fails without it.
- **A run that stops being a number fails**:
  - The trigger is an overflowing load, for example.
  - Dormand–Prince took such a step: its error norm passes over a NaN.
    It finished with frames of NaN.
  - Now the step fails, as HHT-α's does, and the run ends as
    `integration_failed` there.
- **Dormand–Prince keeps its minimum step**:
  - It proposed its next step without the lower bound HHT-α's controller
    has.
  - So it could shrink below `min_step` without failing. A pendulum at a
    tolerance the minimum could not meet finished in 141 steps a second
    on a 10 ms minimum.
- **Static equilibrium reports the right failure**:
  - Newton might find nothing resisting at first, settle, and then run
    out of iterations while making progress.
  - It used to report the stall it got past (`dynamics_singular`).
  - It now reports `static_not_converged`.
- **Static steps stop at joint limits, as at contacts**: a Newton step no
  longer carries a joint coordinate deep into a stiff stop it was clear of.
  A hinge wound against a stop now rests on it in a few iterations.
- **Reports on a broken system are errors**:
  - The affected calls are a frame's or an equilibrium's `contacts`,
    `friction` and `limits`, and `energy` and `measure`.
  - They now validate the system and return the error code, such as
    `dangling_marker`. They used to panic on a marker the system had
    lost.
- **Settling starts without repeating itself**: the static solve no longer
  re-runs, at the pose where settling starts, the Newton solve that has
  just failed there. Its results are bit-identical.

### Code review and refactor

No API change, and every result bit-identical except where noted: the
test suite's printed output was compared before and after.
- **One stepping driver for both integrators** (`src/stepping.rs`): the
  output-time stepping, the error test's retries, contact events and
  sensors are written once. HHT-α and Dormand–Prince each only attempt a
  step.
  - Dormand–Prince now ends each step exactly at the time it reports, as
    HHT-α does. It used to integrate to `from + h` and report the output
    time, so its results move at the rounding level (an apex in its 14th
    digit).
- **`dynamics.rs` split** into `dynamics/`. It was over the 2000-line
  rule.
  - `mod.rs`: the equations of motion and forward dynamics.
  - `loads.rs`: the loads and measures.
  - `statics.rs`: static equilibrium.
  - `audit.rs`: the energy, momentum and power audits.

  Public paths are unchanged.
- **Saddle solves**: one sparse path and one dense path, so there is no
  eight-argument solver any more.
- **Forward dynamics**: it returns the saddle solution itself. The dynamic
  initial condition builds its problem once.
- **Measure references**: one check of what a measure reads, shared by
  sensors, `measure()` and linear plants. Codes and messages are
  unchanged; the hints now read "add the marker / joint before using it".
- **Smaller changes**:
  - The colouring moved to its own module, without the friction columns
    only HHT-α reads.
  - The profile-pair search closes in on its brackets without probing
    their ends again.
  - The MJCF joint names come from one function.
  - The scaling and bench examples share one chain.

### Faster large models

Measured pinned to the performance cores (see the benchmark below).
- **The constraint Jacobian**, rebuilt in every Newton iteration, places
  each joint's marker frames once instead of once per unit motion of each
  of its bodies (twelve times). The jets are bit-identical, and the build
  is about 2.7 times cheaper.
- **HHT-α's Newton corrections drop entries below 1e-100**. A planar
  motion's out-of-plane rounding, shrinking under the method's damping,
  otherwise reaches values whose products are subnormal numbers. The
  efficient cores of a hybrid processor run those three to four times
  slower for a 200-link chain.
  - One Tier C line moves within the Newton tolerance (the motor arm
    against MuJoCo: 3.89e-7 → 3.92e-7 rad).
  - Every other result is unchanged.
- **Together, one simulated second of an N-link chain takes about half as
  long**: 15.3 s → 7.5 s at 200 links (tol 1e-8), 3.2 s → 1.6 s at 50.
  The small cases gain up to 1.8 times with HHT-α. Modal analysis and
  linear plants gain 1.6 times.

### Performance benchmark

- **`docs/PERFORMANCE.md`**: how fast this crate solves, measured on one
  machine against MuJoCo 4.0.1 and Chrono 10.0.0 on the same systems.
  Commercial tools are not measured. This crate and MuJoCo run pinned to
  the performance cores, which halves and steadies their times. Chrono
  ran unpinned, so its times may be up to two or three times too long.
  - The cost of reaching an accuracy on Tier C's five cases (the error
    against a Dormand–Prince 1e-12 reference, against wall time):
    - MuJoCo's RK4 is 4 to 43 times faster than this crate's
      Dormand–Prince on small open trees.
    - Dormand–Prince is three times faster on the closed four-bar at
      1e-8, and reaches 1e-8 on the stiff cart pendulum, where MuJoCo's
      RK4 does not.
    - Chrono's HHT is 6 to 32 times slower than Dormand–Prince.
    - MuJoCo's default Euler does not reach 1e-6 on any case.
  - HHT-α's `error_tol` is a per-step target: the error over a run is 8
    to 25 000 times the tolerance. Dormand–Prince stays within 7 times
    on smooth motion and 180 times on the stiff case. `docs/INTEGRATING.md`
    says so now.
  - Chains of 10 to 200 links: one simulated second takes 0.09 to 6 s
    here, 0.09 to 12 s for MuJoCo's RK4 at 0.1 ms. At 200 links, a Newton
    iteration costs about one MuJoCo evaluation.
  - One call each on a four-bar, as an agent makes it: 0.03 to 4 ms for
    assembly, statics, reactions, modes, a linear plant and a sweep; 27 ms
    for one simulated second.
- `examples/bench.rs` (`precision`, `chains`, `agent`),
  `tests/tier_c/bench_mujoco.py` and `tests/tier_c/bench_chrono.py`
  reproduce it.

## 0.18.0 (2026-12-22)

Marker measures.
- **Displacement, velocity, angle and angular velocity** of one marker
  relative to another, along one of its axes (Adams `DX`, `VX`, `AX`,
  `WX`). A force function can be of them, a sensor can watch them, and a
  linear plant can output them.
- `measure()` evaluates any measure at a frame.
- Breaking, Rust only: `Argument` has four new variants. Documents are
  unchanged.

### Marker measures

- **Four measures** of marker 1 relative to marker 2 along one of marker
  2's axes (`MarkerAxis`), as Adams measures them (I, J, J):
  - `Argument::Displacement` (`DX`, `DY`, `DZ`);
  - `Argument::Velocity` (`VX`, `VY`, `VZ`, the time derivative in the
    ground frame);
  - `Argument::Angle` (`AX`, `AY`, `AZ`, in (−π, π]);
  - `Argument::AngularVelocity` (`WX`, `WY`, `WZ`).
- They are what a force function's curve is of, what a sensor watches and
  what a linear plant outputs. Before, only time, joint coordinates and
  rates, and marker distances and their rates were.
- `measure(sys, time, &state, &velocity, &argument)` evaluates any
  measure at a frame.
- Tier A (`tests/measure_benchmarks.rs`):
  - a driven cylinder: its translation, rate, turn (wrapped) and spin, and
    the circle a point on it runs, in the ground's frame and in the turning
    one, to 1.3e-15;
  - a turn about each axis alone read as its angle;
  - a force of a displacement and a torque of an angle are springs;
  - a sensor on a displacement stops a drop at `√(2h/g)`;
  - a linear plant's outputs of markers equal those of the joint they
    follow (to 2.4e-11 where the angle is not linear);
  - the document and the gates.
- Breaking, Rust only: `Argument` has four new variants. Documents are
  unchanged.

## 0.17.0 (2026-12-22)

Motors on moving frames, and cams against profiles.
- **Joint efforts** (`ForceElement::JointEffort`): a torque or force along
  a joint coordinate by a function, loading both of the joint's bodies. A
  function of the joint rate is a motor's torque–speed curve.
- **Profile against profile**: a cam profile touches another profile in a
  parallel plane. This covers Geneva wheels, ratchets, gear teeth and
  profiled followers.
- Breaking, Rust only: `ForceElement` has a new variant. Documents are
  unchanged, and a profile pair that was `contact_unsupported` now has a
  model.

### Profile against profile

- **A cam profile touches another profile** in a parallel plane:
  Inventor's 2D contact, and SolidWorks Motion's and Adams'
  curve-to-curve contact. It covers a Geneva wheel and its pin, a ratchet
  and its pawl, gear teeth, and a cam driving a profiled follower.
  - The second outline is carried into the first's plane, turned over
    where the markers face opposite ways. The contact acts midway between
    the markers.
  - Planes more than 60° apart are `degenerate_force`. A smaller tilt,
    as the static and modal solves' derivative steps make, projects the
    second outline onto the first's plane.
- **Candidates**: every corner of either outline against the other
  outline, and every pair of pieces along their common normal. Lines,
  arcs and circles meet in closed form; gcs's other curves are searched
  over their samples, a curve against a curve included.
  - A corner carries where it faces its push. A corner between two lines
    pressed on a line always carries: a face pressed flat is carried by
    the corners at its ends.
  - A pair carries where both points lie within their pieces and, when
    they overlap, each lies inside the other outline with the other piece
    the nearest feature there. So an outline pressed into another is
    pushed out through the nearest side.
- The contact-event control watches one depth per profile pair: the
  deepest corner or carrying pair. It stays continuous where the contact
  passes from one feature to the next.
- Cost: pieces farther apart than a piece's size are not searched, and a
  curve against a curve is searched near its sample lying deepest in the
  other. A Geneva wheel against a circle pin runs 3 300 steps in 0.13 s,
  against a NURBS pin in 0.4 s.
  - Newton's steps on the two common-normal conditions were tried and
    dropped: where the outlines overlap, the curves' crossings satisfy
    both conditions too, and the steps slid there.
- An outline's corners are worked out once, with the outline. Cams
  against rollers and faces give the same numbers, bit for bit.
- Fixed: the contact-event control could panic. It would clamp a step
  between the minimum step and 0.9 of a step just above the minimum.
- Tier A (`tests/profile_pair_benchmarks.rs`):
  - a circle drawn as a profile rides a cam as the sphere roller does, to
    1e-15 m: either first, its marker turned over; and to 3.4e-13 m on an
    eccentric cam's closed form;
  - a pin in a right-angled notch on both flanks, a square on a bench on
    its two corners, a square on its point, a pin in a round seat;
  - gcs's curves: a NURBS pin on a NURBS circle, in the seat and on the
    bench, and an ellipse on the bench by its support;
  - a Geneva wheel follows its kinematics to 6.2e-5 rad (a 1 µm clearance
    and the contact's compliance), its peak rate `(√2 + 1)·ω` to 1e-3;
  - the gates.
- Tier C against Chrono, whose 2D contact is path against path:
  - the roller cases again with the roller as a circle profile, and as a
    NURBS against the NURBS cam: as close as the sphere roller;
  - `geneva`, a Geneva drive: the wheel's angle agrees to 1.4e-8, its flat
    peak rate to 6.3e-5.
- Breaking, Rust only: none beyond the joint efforts'. A pair that was
  `contact_unsupported` now has a model.

### Joint efforts

- **`ForceElement::JointEffort { joint, slot, effort }`**: a torque or
  force along a joint coordinate, given by a `Function`. It drives the
  coordinate up and loads both of the joint's bodies, equal and opposite.
  These are Inventor's joint torque, SolidWorks Motion's
  action-and-reaction torque, Adams' `SFORCE` across a joint and Creo's
  force motor.
  - A function of the joint's own rate is a motor's torque–speed curve;
    a function of time is a load history.
  - `Force` and `Torque` load one body and react on the ground, and the
    joint spring-damper is linear. A motor on a moving frame had no
    element.
- `ForceElement::loaded_joint()`: the joint coordinate an element pushes
  along (a joint spring's, a limit's, an effort's). Validation checks it
  as it checks the coordinate an element measures. A joint effort may
  measure another joint than the one it loads.
- The MJCF export writes a joint effort that is constant, or affine in its
  own coordinate or rate, as a `general` actuator with an affine bias.
- Tier A (`tests/effort_benchmarks.rs`):
  - a DC motor spins a rotor up exponentially;
  - a motor on a free frame turns the frame back, and a ram pushes its
    carriage back;
  - a constant torque holds a pendulum out, the hinge carrying none of it;
  - efforts affine in the coordinate and rate are the joint spring-damper,
    in equilibrium, modes and motion;
  - an effort on one slide that reads another's coordinate gives the modes
    of the non-symmetric stiffness, `det(K − ω²·M) = 0`. Without the
    loaded joint in the solvers' coupling graph, the coloured stiffness
    misses the coupling and this test fails.
- Tier C: `motor_on_arm` against MuJoCo, a motor at the tip of a swinging
  arm. HHT-α agrees to 8.1e-8 m and 3.9e-7 rad, Dormand–Prince to 1.3e-11 m.
- Breaking, Rust only: `ForceElement` has a new variant. Documents are
  unchanged.

## 0.16.2 (2026-12-22)

Linear plants of large models, assembled faster and more exactly.
- **Assembly**: ≈ 0.05 s at 400 links and ≈ 0.56 s at 800 (was ≈ 0.3 s
  and ≈ 2.5 s), beside the linearization.
- **A joint coordinate's row of `C` is exact**: a chain's transfer matrix
  between joint efforts and the same joints' angles is symmetric to
  6e-16 (was 4.5e-11).
- No API changes.

### Linear plant assembly

- Assembling a linear plant from its linearization takes ≈ 0.05 s at 400
  links and ≈ 0.56 s at 800 (was ≈ 0.3 s and ≈ 2.5 s), beside
  linearizations of ≈ 1.2 s and ≈ 15 s. Two changes did it:
  - `A`'s lower rows, `−M⁻¹·[K C]`, are solved for all `2d` columns at
    once by row operations. A column at a time, the back substitution
    strided down the Cholesky factor.
  - `C` is differenced only along the tangent columns of the bodies the
    outputs read, and then taken along each basis vector, rather than
    differenced along every basis vector with every body retracted.
- **A joint coordinate's row of `C` is its exact gradient**: the jets that
  give a joint effort its direction in `B`. Differenced, it carried 2e-10
  of the row.
  - A hanging chain's transfer matrix from joint efforts to the same
    joints' angles was symmetric only to 4.5e-11. It is now symmetric to
    6e-16, as Maxwell–Betti reciprocity has it: the new test
    `a_hanging_chain_plant_is_reciprocal`.
  - Against MuJoCo, the double pendulum's plant moved from 1.7e-10 to
    2.8e-13 and the spatial chain's from 2.9e-11 to 5.4e-12.
  - The Octave references were regenerated (`tests/tier_c/README.md`).
- Other outputs (distances, rates) are still differenced, with Ridders,
  along the columns they read.

## 0.16.1 (2026-12-21)

Reactions on a joint axis a hair off its line.
- **Static multipliers weighed by inertia**: the reactions a static
  equilibrium reports and the `λ₀` that linearizations build on are what
  the joints carry released at rest. A slide axis 1e-12 to 1e-6 rad off
  its line no longer gives reactions where there are none, a refused
  linearization, or a statically indeterminate direction too few.
- No API changes.

### A joint axis a hair off its line

- The static multipliers (the reactions `static_equilibrium` reports, and
  the `λ₀` that `linearize`, modal analysis and linear plants build on) are
  now the ones the joints carry when the system is released at rest: the
  balance `Jᵀλ = Q` weighed by the mass matrix, `[M Jᵀ; J 0]`, solved
  sparse.
  - Before, each coordinate's equation was scaled to unit weight. A
    coordinate the joints hold only through a slide axis a hair off its
    line (1e-12 to 1e-6 rad, as CAD data carries it) then counted as a
    full equation, and the springs' residual along it was scaled up over
    the hair.
  - A chain on slides tilted by 1e-12 reported 0.89 N where there is
    none, and `linearize` refused it as out of balance. With a redundant
    twin on the true line it reported 6.2 N for 4.9 N.
- With redundant rows, the multipliers of the others are split among all
  at least norm, along the null space of `Jᵀ` from the same factorization.
  The dense QR now only names the redundant rows. The null space behind
  `Reaction::indeterminate` is found the same way. A twin a hair off
  reported four indeterminate directions where its five dependent rows
  say five.
- Load-dependent friction in a static solve starts from the same
  multipliers at the start pose.
- `a_slide_a_hair_off_its_line` checks tilts of 1e-12, 1e-10 and 1e-8,
  with and without gravity and a twin. Every other printed number is the
  same but for the spatial chain's Tier C comparisons, which moved within
  their tolerances (the Octave plant to 1.1e-14 of 1e-10). Static solve
  and reaction times are unchanged.

## 0.16.0 (2026-12-21)

gcs 0.6.0.
- **gcs 0.6.0** (was 0.5.0), re-exported as `multibody::gcs`. A CAD
  workspace on gcs 0.6.0 builds one copy of gcs. Results are unchanged.
- **Breaking (Rust only)**: `multibody::gcs` is gcs 0.6.0 (see its
  "Upgrading from 0.5"). Documents read and write as before.

### gcs 0.6.0

- The gcs dependency moves from 0.5.0 to 0.6.0, so a CAD workspace that
  takes gcs 0.6.0 builds one copy of it. That release adds workplanes that
  move, bodies put in at a scale and tangent mates; none of it touches the
  sketches and curves used here.
- Nothing here moves: every test passes, and every number the tests print
  is the same as on 0.5.0.
- **Breaking (Rust only)**: `multibody::gcs` is gcs 0.6.0. Code that uses
  it directly follows gcs's "Upgrading from 0.5": `SpaceEntityKind` has the
  variant `Frame`, and a moving workplane's `origin`, `axes` and
  `to_space` give where it was when it was set free. System and study
  documents read as before.

## 0.15.0 (2026-12-21)

Fixes and conveniences from a CAD workspace's issues.
- **Reactions with rounding in a joint's frame**: a slide frame an ulp
  off no longer gives reactions of thousands of newtons where there are
  none, or a linearization refused as out of balance (cad-rs/mbd#3).
- **Joint coordinates on every frame** (`ResultFrame::joints`,
  `ResultFrame::joint_coordinate`), with no measure list to keep in step
  (cad-rs/mbd#5).
- **Joint limits in one call** (`System::add_joint_limit`), sized with
  `Impact::linear_stop` (cad-rs/mbd#7).
- **Scaled CAD instances**: the rules for baking a scale into a body
  (cad-rs/mbd#6).
- **Breaking (Rust only)**: `ResultFrame` has a new field. Study and system
  documents read as before; result documents gain `joints`.

### Rounding in a joint's frame

- Rounding in a joint's frame no longer upsets the reactions. A slide
  whose frame is built from `sin(π/4)` and `cos(π/4)` that differ in their
  last bit, as on some platforms, leaves a few ulps in the constraint
  Jacobian along the direction it frees. The least squares behind static
  multipliers equilibrate the columns of `J`, which scaled those ulps up
  into an equation: `static_equilibrium` reported reactions of thousands
  of newtons where there were none, and `linearize` refused the pose as
  out of balance (cad-rs/mbd#3, seen on macOS arm64). Those solves, and
  the indeterminate directions `reactions` reports, now take `J` without
  the entries at rounding level beside their row's largest. A spring
  chain on frames an ulp off checks the reactions, with and without a
  redundant slide, and the modes against their closed forms.
- Nothing else moves: every other test prints the same numbers.

### Joint coordinates on every frame

- Every study frame reports every active joint's coordinates with their
  rates, as Inventor's output grapher lists them without asking
  (cad-rs/mbd#5): `ResultFrame::joints` (a `JointCoordinates` per joint:
  a revolute or planar joint's rotation, unwrapped across turns, a slide's
  translation, a cylindrical joint's both), read one with
  `ResultFrame::joint_coordinate(joint, slot)`. A playback or plot no
  longer keeps a `JointCoordinate` measure per joint in step with the
  joint table. `KinematicFrame::joint_coordinates(sys)` gives the same
  for a frame of its own.
- The JSON frames carry them as `joints` (left out where no joint has a
  coordinate), the CSV as `j{id}.rotation.{q,qd,qdd}` and
  `j{id}.translation.{q,qd,qdd}` after the bodies. They cost nothing to
  speak of: a 200-link chain's 501 frames run as fast as before.
- A kinematic study of a crank three turns on, a slide and a cylindrical
  joint checks them against the drivers, the measure and the tables.
- **Breaking (Rust only)**: `ResultFrame` has a new field. Study and system
  documents read as before; result documents gain `joints`.

### Scaled CAD instances

- `docs/INTEGRATING.md` §2 says that a `Body` has no scale, and gives
  the rules for baking a CAD instance's uniform scale `s` into what it
  carries (cad-rs/mbd#6):
  - `com` and marker translations `× s`;
  - mass `× s³` and inertia `× s⁵` where mass is volume × density;
  - inertia `× s²` where the mass is entered and kept;
  - anything set in assembly space unchanged.
  For a non-uniform scale, recompute that part's mass properties from the
  scaled geometry. Whether mass follows the geometry is the CAD side's
  call, so the crate keeps scale out of `Body`.

### Joint limits in one call

- `System::add_joint_limit(id, joint, slot, lower, upper, impact)` puts a
  CAD pair's limits on its joint in one call (cad-rs/mbd#7). The
  `JointLimit` element is named after the joint, and it is checked as it
  goes in, with the codes `validate` gives: the joint is there and has
  the coordinate, the stops are finite and in order, the law is usable.
  A refused stop adds nothing.
- `Impact::linear_stop(inertia, frequency_hz, damping_ratio)` sizes a
  linear stop from what it holds (the part's mass on a slide, its moment
  of inertia about a hinge's axis): `k = I·ω²`, `c = 2ζ·I·ω`. There is
  no single default stiffness, since what suits a small part is far too
  soft for a heavy one.
- A slider and a wheel spend half the stop's period on it, and the damped
  slider keeps the restitution of a stop that lets go at zero force.
  The tests also check that each refused stop gives its error code.

## 0.14.0 (2026-12-21)

gcs 0.5.0, and a fuller sample adapter.
- **gcs 0.5.0** (was 0.3.1), re-exported as `multibody::gcs`. A CAD
  workspace on gcs 0.5.0 builds one copy of gcs. Results are unchanged.
- **The sample adapter** maps couplings (gears, rack and pinion) and mate
  springs too, checked against closed forms.
- **Breaking (Rust only)**: `multibody::gcs` is gcs 0.5.0 (see its
  "Upgrading from 0.3" and "Upgrading from 0.4"). Documents read and write
  as before.

### gcs 0.5.0

- The gcs dependency (the geometric constraint solver) moves from 0.3.1 to
  0.5.0 (cad-rs/mbd#1, cad-rs/mbd#2). That release carries the curve
  handles a CAD workspace on gcs's later API uses. A workspace that pins
  gcs 0.5.0 too builds a single copy of gcs, and its sketches are the ones
  cam profiles take.
- Nothing here moves: every test passes and prints the same numbers as on
  0.3.1, cams on gcs sketch curves included.
- **Breaking (Rust only)**: `multibody::gcs` is gcs 0.5.0. Code that uses
  it directly follows gcs's "Upgrading from 0.3" and "Upgrading from 0.4":
  enums have new variants (`EntityKind::HostCurve`,
  `SolveStatus::ConvergedRedundant` and more) and structs new fields, and
  `add_constraint` panics on a constraint that does not fit the model
  (`try_add_constraint` returns the error). System and study documents read
  as before.

### Sample adapter: couplings and mate springs

- `examples/adapter.rs`, the kernel-neutral sample adapter, also maps a
  CAD side's gear and rack-and-pinion couplings between mates to
  `Coupler`s, and its mate springs (N·mm/deg and N/mm, relaxed at an angle
  or offset from the assembly pose) to `JointSpringDamper`s. A second
  sample model, a spring-held pinion driving a gear and a rack, is run as
  a modal study. `tests/adapter.rs` checks where it rests and how it rings
  against the closed forms (cad-rs/mbd#1).
- The README says that the package in the repository `cad-rs/mbd` is
  `multibody`, the name the dependency must have.

## 0.13.0 (2026-12-17)

Linear plants of large models.
- **Modal truncation** (`Plant::truncated`, a linear plant study's
  `lowest`): the lowest undamped modes, with one residual mode per input
  so the static response stays the whole plant's. A 200-link chain's
  plant cut to 10 modes answers 100 frequencies in ≈ 1 ms (the whole
  plant's take 3 s).
- **Faster linearization**: the dense reductions vectorize, so a
  400-body chain's linearization takes 0.9 s (was 1.4 s). Results move at
  rounding only.
- **Breaking (Rust only)**: `Analysis::LinearPlant` has new fields,
  `lowest` and `static_correction`. Documents read and write as before.

### Modal truncation of linear plants

- `Plant::truncated(count, static_correction)` keeps a plant's lowest
  `count` undamped modes: `2k` states in place of two per degree of
  freedom, as structural codes' modal superposition and MATLAB's modal
  truncation do. It is the Galerkin projection of the whole plant on the
  modes of the stiffness's symmetric part and the mass. Damping and the
  stiffness's unsymmetric part are projected too, so gyroscopic coupling
  in motion is kept. The modes come from shift-invert Lanczos (full
  reorthogonalization, restarted where a repeated mode closes the Krylov
  space) and Jacobi on the small problem.
- **Static correction** (on in a study unless turned off): one residual
  mode per input, as Nastran's residual vectors. It is the static
  deflection under the input's load, with the kept modes' share relieved,
  so a free motion among them leaves it solvable. With it the static
  response to each input is the whole plant's (for a symmetric stiffness),
  and the plant stays strictly proper and second order. A load that
  deforms the mechanism locally needs it. On a hanging chain, a torque at
  the root seen at the root is off by over 100% below the tenth mode with
  10 modes alone, and by 5e-3 with the correction.
- `Linearization::truncated(count)` is the same truncation without inputs.
- On a 200-link chain the truncation to 10 modes (and the correction)
  takes ≈ 10 ms beside the whole plant's 0.28 s, and 100 frequencies of
  its response take ≈ 1 ms (the whole plant's take 3 s). At 400 links,
  ≈ 0.1 s beside 2.2 s, and ≈ 1 ms against 23 s.
- A linear plant study's `lowest` (and `static_correction`) truncates
  every frame's plant. The responses, and the random response, are the
  truncated plant's.
- Tier A: a chain of sliders held from a wall, undamped and with
  proportional damping, against the closed-form modal sum of the modes
  kept, with the static compliances `N/k` and `1/k` exact under the
  correction; a free chain's rigid slide; both copies of a repeated mode;
  twelve identical sliders (every Krylov space closing at once); a
  spinning top's plant with every mode kept.
- **Breaking (Rust only)**: `Analysis::LinearPlant` has new fields,
  `lowest` and `static_correction`. Documents read and write as before.

### Faster dense reductions in the linearization

- A linearization reduces the mass, stiffness and damping to the basis of
  the motions the joints allow. Together with the basis's own
  Gram–Schmidt, that is `O(n·d²)` inner products. Each was summed in one
  sequential chain, which does not vectorize. They are now summed in four
  interleaved lanes (`linalg::dot`), and the mass is reduced
  symmetrically (its upper triangle, mirrored).
- A 400-body chain's linearization takes 0.9 s (was 1.4 s). The mass
  reduction is 5.6 times faster and the stiffness and damping reductions
  2.5 times. At 200 bodies it takes 0.27 s (was 0.37 s).
- Results move at rounding only: the Octave plant checks stay within
  5e-15, and the modes against MuJoCo do not change at the digits shown.

## 0.12.0 (2026-12-16)

Modal analysis for large models.
- **The lowest modes alone** (`Linearization::lowest_modes`, a study's
  `lowest`), by shift-invert Arnoldi. The lowest 10 of 200 degrees of
  freedom take 40 ms; all of them take 0.34 s.
- **All the modes in O(d³)**: the shapes come from the Hessenberg form,
  so 400 degrees of freedom take 4.4 s (were 17 s). The results are
  unchanged.
- **Dormand–Prince takes six evaluations a step** (first same as last),
  with unchanged results.
- **Breaking (Rust only)**: `Analysis::Modal` and `Analysis::Dynamic` have
  a new field, `lowest`. Documents read and write as before.

### Dormand–Prince: first same as last

- A Dormand–Prince step took seven forward-dynamics evaluations. Its last
  stage is now evaluated at the step's end after the projection, which is
  where the next step's first stage is, so a step takes six.
- The fifth-order solution never used the last stage. Only the error
  estimate does, and it now reads it at the projected end. Every accuracy
  figure is unchanged (the pendulum, the unloaded audit, the four-bar, and
  Tier C against MuJoCo to the digits printed), and so are the steps. The
  evaluations drop by a seventh (the pendulum at 1e-10: 1 645, was 1 918).

### The lowest modes alone

- `Linearization::lowest_modes(count)` gives the `count` lowest-frequency
  modes, as `modes()` gives them, without solving for the rest.
  - It runs shift-invert Arnoldi on the first-order matrix, shifted just
    below zero. The modes nearest the shift converge first, and every
    eigenvalue below the last one returned is checked to be among those
    converged.
  - The zero floor is scaled by the largest eigenvalue, estimated by
    power iteration.
  - A repeated eigenvalue's further shapes come from the pencil, as for
    all the modes.
  - Where `count` asks for most of the modes, all of them are solved for.
- A study asks for them with `lowest`: `Analysis::Modal { energy, lowest }`,
  and `Analysis::Dynamic { …, modes, lowest }` for the modes in motion.
- The lowest 10 of a chain take 6 ms at 100 degrees of freedom (all of
  them 55 ms) and 40 ms at 200 (0.34–0.60 s). They agree with all the
  modes to 5e-11.
- Tier A: 40 masses on springs, held from a wall and free. Their 5 lowest
  modes match the closed forms
  `2·√(k/m)·sin((2j − 1)π/(2(2N + 1)))` and `2·√(k/m)·sin(jπ/2N)` to
  1e-10, including the free chain's two modes at 0 Hz.
- **Breaking (Rust only)**: `Analysis::Modal` and `Analysis::Dynamic` have
  a new field `lowest`. Documents read and write as before.

### Mode shapes from the Hessenberg form

- Every mode's shape came from inverse iteration on its own pencil
  `s²M + sC + K`. Each one meant a fresh complex LU of a d × d matrix, so
  all the modes cost O(d⁴).
- Now the first-order matrix's reduction to Hessenberg form keeps its
  transformations. Each shape is an inverse iteration on that form, which
  costs O(d²), brought back through the reduction and the balancing
  (EISPACK's `invit` / `elmbak` / `balbak`).
- A repeated eigenvalue's further shapes still come from the pencil, kept
  mass-orthogonal to the first, so the handling of repeated and defective
  eigenvalues is unchanged.
- All the modes of a chain take 39 ms at 100 degrees of freedom (was 62),
  0.33 s at 200 (was 0.74) and 4.4 s at 400 (was 17). The eigenvalues are
  the same to the bit, and every result printed by the tests is
  unchanged.

## 0.11.0 (2026-12-16)

A fifth-order integrator, and the last linear analyses made to scale.
- **Dormand–Prince 5(4)**, beside HHT-α, for smooth, non-stiff motion at
  tight tolerances. It stays within a few tolerances of exact where HHT-α
  ends hundreds off.
- **The linearization in motion** by implicit differentiation: a 100-body
  chain's modes in motion take 0.54 s a frame (were 8.5 s).
- **The modal energy distribution** in one coloured pass: a 200-body chain
  with a spring on every joint takes 1.4 s (was 41 s).
- **Breaking (Rust only)**: `IntegrationStats::evaluations` and
  `Integrator::method` are new fields. Documents read and write as before.

### Modal energy distribution in one coloured pass

- `energy_distribution` (and a modal study with `energy`) differenced
  every load along each mode's shape: modes × loads × 48 evaluations. A
  200-body chain with a spring-damper on every joint took 41 s, 100 bodies
  3.2 s.
- Now every load's derivatives in the pose and the velocity come from one
  pass:
  - Each force element is applied alone to one scratch vector, and read
    back at its bodies; gravity is evaluated the same way.
  - The pass covers every body coordinate a colour group at a time, as the
    static modal analysis does.
  - A mode's shares are then quadratic forms of those derivatives in its
    shape.
- The 200-body chain now takes 1.4 s and 100 bodies 0.27 s.
- The shares agree with MuJoCo as before or better: the cart pendulum to
  1.6e-11 (was 4.5e-11), the spatial chain to 1.7e-9.

### Linearization in motion by implicit differentiation

- `linearize_in_motion` (modes in motion, the Campbell diagram, plants in
  motion) used to difference the forward dynamics' accelerations along
  each degree of freedom. Each of those differences cost 24 complete
  forward-dynamics solves, each one a factorization. A 100-body chain
  took 8.5 s a frame, so a study with modes on every frame was out of
  reach.
- It now differentiates implicitly:
  - The equations of motion's residual
    `[M·a₀ + b + Jᵀλ₀ − Q;  J·a₀ − (s̈ − γ)]` holds the accelerations and
    multipliers fixed. It is differenced over the pose and the velocity a
    colour group of bodies at a time, because its rows are local.
  - Then `S·[δa; δλ] = −(∂F/∂q·δq + ∂F/∂v·δv)` is solved on the forward
    dynamics' own saddle matrix, one solve per degree of freedom.
  - The velocity a displacement carries (`J⁺·∂(J·v₀)/∂q`) is coloured the
    same way and solved sparse, in place of a dense QR.
- The 100-body chain's modes in motion take 0.54 s a frame (were 8.5 s),
  and its lowest frequency agrees to nine digits.
- The closed forms (whirl, a sleeping top, the shaft pendulum) hold as
  before. The spinning gyroscope's plant agrees with MuJoCo to 8.2e-10
  (was 7.5e-10, tolerance 4e-9). Its Octave reference is regenerated (it
  moved 7e-11).
- One test no longer relies on an order its two modes share. A slow
  top's growing and decaying modes have the same frequency, and the
  rounding decides which is listed first.

### Dormand–Prince 5(4): a fifth-order integrator for smooth motion

- `simulate_runge_kutta(sys, times, &RungeKuttaSettings)` integrates by
  Dormand–Prince 5(4), the counterpart of Adams' non-stiff `RKF45` /
  `ABAM` beside HHT-α. A dynamic study picks it with
  `Integrator::method = "dormand_prince"`. The default stays `"hht"`, and
  a document without `method` reads as before.
  - It integrates the index-1 form: the forward dynamics' accelerations
    at each stage. Every accepted step is projected back onto the
    constraints: positions by the minimum-norm Newton, velocities in the
    kinetic-energy norm.
  - Rotations step on their Lie group (RKMK: the stage rates through
    `dexp⁻¹`), so spatial motion keeps the fifth order.
  - The error is the embedded fourth-order estimate, against the same
    tolerance (m / rad) as HHT-α. Output times, contact events, sensors
    and output frames work as they do for HHT-α.
- Accuracy per step:
  - The pendulum stays within 3–6 tolerances of its exact motion over two
    swings: 5.9e-10 rad in 270 steps at 1e-10. HHT-α is 9.0e-7 rad in
    12 706 steps.
  - The tumbling body keeps its energy to 1.8e-8 over 20 s at 1e-8.
  - The four-bar's loop stays closed to 4e-15 m.
  - Against MuJoCo every Tier C case lands 100–3 000 times closer than
    HHT-α at the same tolerance (`tier_c_runge_kutta_matches_mujoco`).
- An explicit step is bounded by the fastest motion in the model, so
  stiff elements and penalty contact stay HHT-α's. A bouncing ball still
  runs, its impacts costing steps.
- **Breaking (Rust only)**: `IntegrationStats` has a new field
  `evaluations` (stage evaluations, 0 for HHT-α, skipped in documents
  when 0). `Integrator` has a new field `method`.

## 0.10.0 (2026-12-16)

The modal basis comes from the sparse factorization: modal analysis of a
200-body chain takes 0.87 s (was 1.6 s). It is another orthonormal basis
of the same motions, so a linearization's reduced matrices and a plant's
`A`, `B`, `C` are new numbers. Frequencies, shapes, energy shares and
responses are unchanged. Stiff models were evaluated against a BDF
integrator, and none was adopted. No API change.

### Modal basis from the sparse factorization

- The basis of the motions the joints allow (`Linearization::basis`, at
  rest and in motion) came from a dense QR of the Jacobian, about half of a
  200-body modal analysis.
- It now comes from the sparse minimum-norm factorization the solvers
  use: Gram–Schmidt on the projections of the coordinate directions,
  freest first. Each vector is the allowed motion closest to moving one
  coordinate alone, less the vectors before it, and positive along that
  coordinate. The dense QR stays as the fallback.
- A modal analysis of the 200-body chain takes 0.87 s (was 1.6 s), and of
  100 bodies 0.18 s (was 0.25 s). The eigenproblem, O(d³), is most of what
  is left.
- **Visible change**: this is another orthonormal basis of the same
  motions.
  - The reduced matrices and a plant's `A`, `B`, `C` (its states `z`) come
    out in it, so they are not the same numbers as before.
  - The frequencies, mode shapes, energy shares and frequency responses
    are the same, to rounding and to the differences' own size (the
    spinning gyroscope's plant by 4e-11).
- Tier C: the four Octave plant references are regenerated. The runner
  now calls a mode decaying as this crate does (real part below −1e-9 of
  the largest `|s|`), not by `isstable`. On the undamped double
  pendulum, `isstable` reads which side of the axis the rounding fell.

### Stiff models: evaluated

- New `examples/stiffness.rs` measures what stiffness costs the HHT-α
  integrator. A bushing of up to 1e10 N/m in place of a joint takes the
  joint's steps. So does a spring of up to 1e10 N/m damped to 1–10 % of
  critical, rung by a 1 cm stretch. Only an undamped stiff element rung
  hard costs steps (742 446 at 1e10 N/m), and its oscillation is real.
- So there is no BDF (GSTIFF) integrator: it would be faster there only
  by damping that energy away. The roadmap records the evaluation, and
  the integration guide advises damping stiff elements as real ones are.

## 0.9.1 (2026-12-16)

Reactions and diagnosis scale with the model too. A 200-body chain's
reactions take 2 ms a frame (were 0.5 s) and its diagnosis 2 ms (was
8.9 s). Every result is the same to the bit. No API change.

### Reactions and diagnosis without the dense QR

- Reactions (`DynamicFrame::reactions`, `StaticEquilibrium::reactions`,
  and every frame of a study with `reactions: true`) and
  `diagnose` ran a dense rank-revealing QR of the Jacobian each call.
  It found the redundant rows: O(rows · coordinates²).
  - On a 200-body chain this cost 0.5–0.65 s a frame for the reactions,
    more than the frame's dynamics. It cost 8.9 s for a diagnosis.
  - Now the sparse factorization the solvers already use checks first.
    Where it finds the rows independent, nothing is redundant,
    conflicting or indeterminate, and the QR is skipped. Its threshold is
    the stricter of the two, so the QR would have found nothing either.
  - A 200-body chain's reactions take 1.9 ms a frame and its diagnosis
    1.9 ms (100 bodies: 1.0 and 0.9 ms, were 61–100 and 226 ms).
  - A redundant mechanism still goes through the QR, which names its
    redundant rows and the indeterminate directions as before.
- Every result is the same to the bit.

## 0.9.0 (2026-12-16)

Static equilibrium and modal analysis scale with the model. A static
solve's work now grows with the number of bodies, as a dynamic step's
does: a 100-body chain's equilibrium takes 0.12–0.2 s (was 18 s). Its
modes take 0.29 s (was 0.93 s). Results move at rounding, and the
linearizations at the size of their own differences. No API change.

### Static equilibrium on sparse matrices

- A static solve now grows with the number of bodies, as a dynamic step
  does.
  - On the 100-body chain of `examples/scaling.rs`, which now times it,
    it took 18 s and grew as the cube of the body count.
  - It now takes 0.12–0.2 s there, 0.3–0.4 s for 200 bodies and 0.6 s for
    400. A quasi-static sweep is that per frame.
- Three parts were dense:
  - **The tangent stiffness** was differenced column by column: two
    imbalance evaluations per coordinate, each building a dense Jacobian.
    It is now differenced a colour group of bodies at a time, on the
    integrator's colouring, with the sparse Jacobian. Every entry is the
    same to the bit: this was checked against the column-by-column
    differences in every test.
  - **The Newton step** went to the dense QR almost always (7 of 8 steps
    on the chain). The sparse factorization needs a positive body block,
    and a jointed part has no stiffness of its own along its joint. The
    step is now solved on the sparse factorization of the augmented
    Lagrangian `[K + ρ·JᵀJ  Jᵀ; J  0]`, which has the same solution, with
    `ρ` the stiffness's largest diagonal entry. It is refined against the
    unsymmetric matrix. Where that matrix is not definite (a direction
    nothing holds, an unstable pose), the dense path decides, as before.
  - **The reported multipliers and redundant rows** came from two dense
    factorizations. Where the sparse factorization finds the joints' rows
    independent, the multipliers are unique and are now solved sparse, as
    the least squares of the balance with the dense path's equilibration.
    Where rows are redundant, the dense path still names them and splits
    the load at minimum norm, as before.
- Results:
  - Equilibria move only at rounding: the Tier C cart pendulum's pose
    moves by 2e-15.
  - The linearizations' Ridders differences amplify that. The cart
    pendulum's plant moved by 3.2e-10 of its largest response, past the
    1e-10 of the Octave check, so its Octave reference was regenerated.
    The other three came out the same to the byte.
  - Against MuJoCo, the cart pendulum's modes moved to 4.3e-11 (from
    2.3e-11) and its plant to 3.7e-10 (from 2.2e-10), both within
    tolerance. The modal change below brings them back.
  - The stiff cam sweeps' worst errors are now 6.3e-14 m (was 3.1e-14).
  - Everything else is unchanged.

### Modal analysis: coloured differences

- A modal analysis about a static equilibrium is now 3 to 5 times faster
  on long chains: 0.29 s at 100 bodies (was 0.93 s) and 1.9 s at 200 (was
  9.1 s).
- The stiffness and the damping were differenced along each degree of
  freedom of the null-space basis. Each of Ridders' 24 quotients was
  projected onto the whole basis, which costs O(n·d²) per degree of
  freedom.
  - They are now differenced over every body coordinate, a colour group of
    bodies at a time (the static solve's colouring), and reduced to the
    basis once. The chain rule makes this the same quantity.
  - Moving one body on its own pulls at its joints, so its first step is
    1e-2 rather than 1e-3. That keeps the tableau above the constraint
    forces' rounding.
  - The multipliers `λ₀` come from the static solve's sparse path.
- The basis (a dense QR of the Jacobian) and the eigenproblem (O(d³))
  remain. Linearization in motion is unchanged: there a motion's
  accelerations couple every body through the constraints.
- Accuracy against MuJoCo is as before or better: the cart pendulum's
  modes to 2.3e-11 and its plant to 2.2e-10, as in 0.8.2, and the
  gyroscope's modes to 1.1e-11 (was 1.4e-11). The spatial chain's energy
  shares agree to 1.7e-9.
- The Octave references of the cart pendulum and the spatial chain are
  regenerated, because their plants moved by 3.2e-10 and 1.4e-12 since
  0.8.2.

## 0.8.2 (2026-12-16)

A fix to static equilibrium. A static solve could carry a part through a
thin cam or plate. Sometimes it then had nothing to rest on, and failed.
Sometimes, worse, it reported the part at rest beyond the cam, where a
spring held it. Now it lands on the part. No API change.

### Static solves land on thin parts instead of passing through them

- A static step is solved without the stiffness of contacts that are
  still open, so a long step could carry a part through a thin cam or
  plate. This happened in two ways:
  - **Settling from far above.** Its steps grow fourfold. One carried a
    knife edge dropped 70 mm through an ellipse 28 mm high. Another
    carried a ball, a box or a capsule dropped half a metre through a
    plate 4 mm thick. Nothing held them on the far side, and the solve
    failed with `dynamics_singular`.
  - **Newton's own step.** A follower 2 mm above its cam was pressed down
    by a soft spring whose own rest lay 10 cm below the cam. Newton
    carried it there in one step and reported it at rest beyond the cam.
    This was a wrong answer, not an error.
- Now no step, Newton's or settling's, carries a contact point that is
  still clear of its contact more than 1e-9 m past first touch. The limit
  is applied to first order along the step, as the integrator's contact
  events do. The next iteration sees the contact and goes on from there.
  This lifts 0.8.1's known limit (author a follower near its cam).
- The cam sweep matrix now also starts from 70 mm above: 6 cams × 3
  followers, at 1e7, 1e9 and 1e10 N/m from 0.1 mm above and at 1e7 and
  1e10 N/m from 70 mm above. 4 of these 90 fail on 0.8.1, and none now.
- Results change only for static solves that close on a contact:
  - The stiff sweeps now land on the cam instead of settling onto it, and
    come out closer: 9.7e-15 to 3.5e-14 m (were 2.7e-13 to 3.5e-13).
  - The ellipse under a flat face moves at rounding.
  - Everything else, Tier C included, is unchanged.
- Tier A (0.8.1 fails both):
  - `a_static_solve_lands_on_a_thin_cam`: a dropped knife edge and a
    pressed one, each at 1e7 and 1e10 N/m, and a pressed roller. Each is
    checked against `b + r − (m·g + k_s·(b + r − y_s))/(k + k_s)`, to
    4.6e-15 m and better.
  - `a_static_solve_lands_on_a_thin_plate`: a ball at 1e7 and 1e10, and a
    point. Each is checked against `(m·g/k)^(1/e)`, to 2.3e-16 m and
    better.

## 0.8.1 (2026-12-16)

A fix to 0.8.0's stiff static sweeps: a knife edge on a curve cam at
1e9 N/m and above now sweeps a turn too, as 0.8.0 said every follower
did. No API change.

### Stiff knife edges on curve cams

- 0.8.0 said a quasi-static sweep runs with contacts up to 1e10 N/m and
  every follower. A knife edge on a curve cam (an ellipse, a spline) still
  stopped from 1e9 N/m where the cam falls away. A sweep of six cams
  (circle, ellipse, tilted ellipse, NURBS circle, closed spline, tangent
  cam), three followers and three stiffnesses (1e7, 1e9, 1e10 N/m) fails
  36 of 54 on 0.7.0, 8 on 0.8.0, and none now. Two causes:
  - **Settling never handed back to Newton.** Once the edge had settled
    onto the cam, the regularized settling steps closed in by a third an
    iteration and ran out of iterations. Each settling iteration now tries
    Newton's step first (on the fine differences, under Armijo's
    condition), and stops settling when it is taken.
  - **The force tolerance's floor was a little tight.** The contact's own
    geometry rounds too (the cam's turn, its nearest point), so the floor
    is now 16 ulps of `|K|·|q|` (was 4): about 5e-7 N at 1e10 N/m and 5 cm,
    1e-16 m of position.
- Every result is the same but for the ellipse under a flat face, which
  settles, at rounding (1.7e-15 m before, 9.9e-16 m now), and the earlier
  stiff sweep's worst values (now 2.7e-13, 3.5e-13 and 1.4e-15 m).
- Tier A (`stiff_knife_edges_ride_curve_cams`): a knife edge at 1e10 N/m
  on a centred ellipse, against `1/√((w_x/a)² + (w_y/b)²)`, and on the
  eccentric circle as a NURBS, against the circle, each less the sag:
  3.2e-13 and 3.5e-13 m. 0.8.0 stops on both.
- Known limit: a follower authored far above its cam can be carried
  through a thin one by settling's growing steps. Author it on or near
  the cam.

## 0.8.0 (2026-12-16)

Cams of every gcs curve, static sweeps of stiff contacts, and gcs 0.3.1.

- **Cams of ellipses, splines and offset curves**: a cam profile takes
  lines, arcs, ellipse arcs, splines (NURBS) and offset curves end to end,
  or one closed curve alone, against knife-edge, roller and flat-faced
  followers. They go through gcs's public curve API (cad-rs/gcs#4).
  Checked against closed forms to 1e-12 m and better. A circle drawn as a
  rational NURBS agrees with Chrono as the circle does.
- **Faster**: a curve cam's contact evaluation takes a few microseconds,
  ten times faster than when the cams first went in.
- **Static sweeps of stiff contacts**: a quasi-static cam sweep runs with
  contacts up to 1e10 N/m and every follower. Before, it failed from about
  1e9 N/m. Every solve that found its steps before takes the same steps.
- **gcs 0.3.1**, re-exported as `multibody::gcs`.
- **Breaking (Rust only)**: `multibody::gcs` is gcs 0.3.1 (see its
  "Upgrading from 0.2"); `ProfileSegment` has two new fields (`spline`,
  `of`). System and study documents read as before.

### Faster curve cams

- A curve cam's contact evaluation is about ten times faster: a
  four-piece NURBS 3.7 µs against a roller (was 36 µs) and 1.9 µs under a
  flat face (was 50 µs). Its dynamic turn in Tier A takes 0.17 s (was
  1.13 s).
  - The places a curve is looked at (64 a piece, as gcs looks) have their
    points and directions worked out once, with the outline. A query takes
    the lows between them from dot products and closes in by Newton's
    steps kept in their bracket, instead of 64 halvings each.
  - The outline is built once for a run of evaluations: the last eight
    built on a thread are shared (`Outline::shared`).
- The search is gcs's `nearest` and `extremes`, only faster: a unit test
  holds the two to 1e-14 at 200 points round a rational spline, an ellipse
  arc and an offset. Every result is the same but for the ellipse under a
  flat face, at rounding (4.1e-15 m before, 1.7e-15 m now), and the NURBS
  cams against Chrono print the same numbers.

### Static solves of stiff contacts

- A quasi-static sweep of a cam now runs with contacts up to 1e10 N/m, a
  knife edge, a roller or a flat face alike. Before, a roller or a knife
  edge failed from about 1e9 N/m, and a flat face too where the cam falls
  away. Three causes, three fixes:
  - **A step that overshoots across the contact's kink was accepted.** A
    contact pressed in less than the stiffness's difference step (1e-6 m)
    shows it half its stiffness, so the Newton step overshoots to the
    other side, and the line search took any step that lowered the
    imbalance at all. The imbalance then flipped sign for 200 iterations.
    A step must now cut it by a real fraction (Armijo's condition,
    `SUFFICIENT_FALL`), so the half step that lands is taken.
  - **A gap smaller than the difference step looked stiff.** A follower
    left 2e-7 m clear of its cam seemed held by half the contact's
    stiffness, and both Newton and settling stopped short of the cam.
    Where Newton finds no step, the stiffness is differenced again at
    1e-9 m (`KINK_STEP`), and settling uses that too.
  - **The dense fallback lost the constraints beside a stiff contact.**
    Its rank test normalizes each row, so entries of order 1 beside
    1e10 N/m fell below its threshold, and the step came out zero. On the
    retry the constraint block is scaled to the stiffness, a power of two,
    and scaled back.
- The force tolerance is never tighter than the stiffness lets a pose
  resolve, `|K|·ε·|q|` (about 1e-7 N at 1e10 N/m at 5 cm).
- Every solve that found its steps before takes the same steps: all
  earlier tests print the same numbers, but for the ellipse under a flat
  face, which settles where its cam falls away (1.1e-15 m before, 4.1e-15 m
  now).
- Tier A (`a_stiff_follower_is_swept_quasi_statically`): the eccentric cam
  at 1e10 N/m, swept over a turn from exactly touching, against the closed
  forms less the sag `mg/(k·cos²α)`: roller 3.4e-13 m, knife edge
  3.2e-13 m, flat face 1.2e-13 m. Before the fix it stops at t = 0.

### Cams of ellipses, splines and offset curves

- A cam profile now takes every sketch curve of gcs: lines, arcs, ellipse
  arcs, splines (NURBS) and offset curves end to end, or one closed curve
  by itself (a circle, an ellipse, a closed spline). Knife-edge, roller
  and flat-faced followers touch them all.
- `ProfileSegment` carries a spline's degree, knots and weights
  (`spline`) and an offset's curve (`of`), so `from_sketch` takes any
  curve whole. New constructors `ellipse`, `ellipse_arc`, `spline`,
  `offset` and `from_curve`. `curve()` gives the segment as gcs's
  `curves::Curve`.
- Lines, arcs and circles keep their closed forms, and every earlier
  result is unchanged. The other curves are evaluated by gcs's own curve
  code. Their nearest point to a roller and their lowest point under a
  face come from 64 samples a piece, refined to rounding.
- An outline tells whether a point is inside it from its nearest point:
  the point lies against the outward normal there, both pieces' together
  at a corner. A ray's crossings, as before, would have to find both
  crossings of a curve just under a cam's top, 1e-5 apart, where sampling
  misses them. For lines, arcs and circles the answer is the same, and
  every earlier test and Chrono comparison prints the same numbers.
- Tier A (`tests/cam_benchmarks.rs`):
  - an ellipse, off the axis and tilted, under a flat face: its support
    `c·w + √(a²(u·w)² + b²(v·w)²)`, to 1.1e-15 m over a quasi-static turn;
  - two half ellipses as gcs ellipse arcs with smooth joins: 3.7e-15 m;
  - a circle drawn as a closed rational quadratic NURBS of four pieces
    drives a flat face, a roller and a knife edge dynamically to the
    eccentric circle's closed forms, as closely as the circle itself
    (3.8e-9, 5.4e-8, 5.5e-8 m);
  - a roller on an ellipse, a knife edge on the ellipse's offset by the
    roller's radius, and a knife edge on the ellipse rest where the
    test's own foot-point solve says, less the contact's sag: to 1.2e-12,
    1.2e-12 and 2.9e-12 m;
  - from a gcs sketch, serde, and the gates: knots that do not fit (an
    error, not gcs's panic), a spline's knots on a line, an offset of an
    offset, an open spline alone, a closed curve among others, an ellipse
    with no minor radius.
- Tier C: the eccentric cams' circle drawn as that NURBS agrees with the
  circle's Chrono references as the circle does (9.4e-7 roller, 1.7e-7
  flat face). Ellipses and general splines are not compared with Chrono:
  its 2D paths are arcs and segments, and arcs fine enough to keep their
  own effect under the tolerance (512 to a curve) take Chrono hours.
- **Breaking (Rust only)**: `ProfileSegment` has two new fields (`spline`,
  `of`), so a struct literal needs them. Documents read as before.

### gcs 0.3.1

- The constraint solver dependency is gcs `v0.3.1` (was `v0.2.0`). It has
  the public curve API this crate asked for (cad-rs/gcs#4): `gcs::curves`,
  with `Sketch::curve(id)`, evaluation, parameter ranges, nearest points
  and extremes along a direction. Cams on its other curves build on it.
- Nothing here changed with it: every test passes against the same
  committed references.
- **Breaking (Rust only)**: `multibody::gcs` is gcs 0.3.1. Code that uses
  it directly follows gcs's "Upgrading from 0.2" (mostly its assembly
  API; `SolveStatus::Interrupted`, `SolveOptions::stop`).

## 0.7.0 (2026-12-16)

Modal energy distribution, forced and random vibration, and linear plants
to MATLAB and Octave, each in study documents too.

- **Modal energy distribution** (Adams/Linear `KINETIC`, `STRAIN`,
  `DISSIPAT`): per mode, each body's share of the kinetic energy and each
  load's share of the strain and dissipated energy. Strain is taken along
  the coasting motion, so the split does not depend on the coordinates or
  the bodies' origins. Agrees with MuJoCo to 1.7e-9.
- **Forced and random vibration** (Adams/Vibration): forced response,
  output spectral densities with cross spectra, a band's covariance and
  RMS values, and the exact white-noise covariance (Lyapunov). Agrees with
  Octave's `covar` to 2.0e-14. New error code `unbounded_response`.
- **Linear plants to MATLAB and Octave** (Adams/Linear `STATEMAT`,
  `FORMAT=MATLAB`): a script with `A, B, C, D` and the names and units of
  the inputs, outputs and states, bit-exact; the scripts run in GNU Octave
  and agree to 3.4e-15.
- **In studies**: `Analysis::Modal { energy }` and
  `Analysis::LinearPlant { random }` put both on every frame and in the
  CSV.
- **Breaking (Rust only)**: `Analysis::Modal` is a struct variant
  (`Modal { energy }`); `Analysis::LinearPlant`, `PlantFrame` and
  `ResultFrame` have new fields (`random`, `random`, `mode_energy`), so
  struct literals need them. Study and result documents read as before.

### Energy distribution and random vibration in studies

A study document can now ask for both (`src/study.rs`).
- `Analysis::Modal { energy }`: with `energy: true`, every frame carries
  each mode's energy distribution, `ResultFrame::mode_energy`, in the
  order of `modes`.
  - The CSV columns per mode are `mode{k}.kinetic.b{id}`,
    `mode{k}.strain.gravity`, `mode{k}.strain.e{id}` and
    `mode{k}.dissipation.e{id}`, `NaN` where a mode stores or dissipates
    nothing.
  - `{"kind": "modal"}` still reads, as `energy: false`.
- `Analysis::LinearPlant { random }`, with a `RandomInput`, puts the
  outputs' random response on every frame's `PlantFrame::random`:
  - `RandomInput::WhiteNoise { intensity }` gives the exact covariance and
    RMS values, and the densities at the study's frequencies.
  - `RandomInput::Spectrum { densities }`, one matrix per study frequency,
    gives the band's densities, covariance and RMS values.
  - The CSV columns are `plant.y{o}.psd@{ω}` and `plant.y{o}.rms`.
  - Inputs that do not fit the plant or the frequencies are `bad_plant`
    before anything is solved. A frame whose plant does not settle stops
    the study with `unbounded_response`.
- `Plant::white_noise_response(frequencies, W)`: a `RandomResponse` with
  the white-noise covariance and the densities `G·(W/π)·Gᴴ` at the
  frequencies given.
- Tier A:
  - a modal study's distribution is `energy_distribution`'s, and the
    pendulum's `mgL : k` reaches the CSV; a free spin's row is `NaN`;
  - white noise on the slider gives `σ_x² = W/2ck`, `σ_v² = W/2cm` and the
    densities `S·|H|²` on every frame, through the static sweep and a
    dynamic run alike; a spectrum gives `random_response`'s band;
  - the gates and the documents.
- Tier C:
  - the modal energy cases as modal studies agree with MuJoCo to the same
    tolerance (≤ 4.1e-10 in the shares that do not depend on where the
    spatial chain's free spin leaves it);
  - the cart pendulum as a study under white noise agrees with Octave's
    `covar` to 1.5e-10, and the other three plant cases stop with
    `unbounded_response`.
- **Breaking (Rust only; documents read as before)**:
  - `Analysis::Modal` is a struct variant, `Modal { energy: bool }`;
  - `Analysis::LinearPlant` has a new field, `random`;
  - `PlantFrame` has a new field, `random`;
  - `ResultFrame` has a new field, `mode_energy`.

### Forced and random vibration

Adams/Vibration on a linear plant (`src/vibration.rs`).
- `Plant::forced_response(ω, amplitudes)`: the outputs' complex
  amplitudes `G(iω)·u` for inputs oscillating with complex amplitudes
  (amplitude and phase).
- `Plant::output_psd(ω, S_u)`: the outputs' spectral density matrix
  `G·S_u·Gᴴ`, cross spectra between the inputs included.
- `Plant::random_response(frequencies, densities)` → `RandomResponse`:
  the outputs' density matrix at each frequency, their covariance
  `∫ Re S_y dω` (trapezoid, one-sided densities per rad/s) and RMS
  values.
- `Plant::white_noise_covariance(W)`: the outputs' steady covariance under
  white noise of intensity `W`, exactly. It solves the Lyapunov equation
  `A·P + P·Aᵀ + B·W·Bᵀ = 0` by Smith's doubling on the Cayley transform,
  which needs no eigenvectors and is O(n³) per doubling.
- New error code `unbounded_response`: a mode that does not decay
  (undamped, free or unstable), or feedthrough, has no steady random
  response. Mismatched sizes, a density that is not Hermitian or not
  positive, a white-noise intensity that is not symmetric or has a
  negative diagonal, a grid that does not ascend: `bad_plant`.
- Tier A (`tests/vibration_benchmarks.rs`, four tests):
  - a damped slider's receptance `u/(k − mω² + icω)` and its phase,
    a quarter turn behind at resonance;
  - under white noise `σ_x² = W/2ck`, `σ_v² = W/2cm`, uncorrelated, to
    1e-10. A dense band of the same noise integrates to it.
  - two masses under correlated forces: `G·S·Gᴴ` entry by entry, and the
    white-noise covariance against the band's;
  - the gates and the document.
- Tier C against GNU Octave: `run_octave_plant.m` also runs the control
  package's `covar` (SLICOT's Lyapunov solver) wherever `isstable`. For
  the cart pendulum, the only plant case whose modes all decay, it agrees
  with `white_noise_covariance` to 2.0e-14. The other three, with an
  undamped or a free mode, are unbounded on both sides.

### Modal energy distribution

- `energy_distribution(sys, state, &modal)` gives Adams/Linear's
  `KINETIC`, `STRAIN` and `DISSIPAT` tables for a static modal analysis.
  For each mode, a `ModeEnergy` holds:
  - `kinetic`: per free body, its share of the kinetic energy, split into
    its centre of mass's motion along world x, y and z and its rotation's
    six inertia terms;
  - `strain`: gravity's and each force element's share of the stored
    energy (`LoadShares`);
  - `dissipation`: each force element's share of the energy its damping
    takes out.
  Shares are fractions of the mode's total, and a complex shape's energy
  is its cycle average.
- **Strain** is taken along the motion the mechanism would coast through
  from the mode's shape with no load: the geodesic of its kinetic energy.
  - A load that is not in balance on its own (a preloaded spring holding
    a weight off its hanging pose) stores an amount that depends on the
    path at second order.
  - The coasting motion is the path that depends neither on the
    coordinates nor on the bodies' origins.
  - The shares add up to the mode's stiffness. A spring's geometric
    stiffness is its own.
  - Without that path, the pendulum's shares in the Tier A tests would
    move by up to 0.05 with the link's origin.
- Tier A (`tests/modal_energy_benchmarks.rs`, six tests):
  - a sprung, damped pendulum: `mgL : k`, the swing `mL²` and the turn
    `I_zz` of `I_O`, for two link origins;
  - a pendulum a preloaded spring holds off its hanging pose:
    `mgL·cos θ : k`, for three link origins;
  - an inverted pendulum a spring holds up: gravity's share
    `−mgL/(k − mgL)`;
  - two masses with non-proportional dampers: `k·|Δx|²` and `c·|Δx|²` from
    the complex shapes;
  - a stretched spring across a slider: `T/l`;
  - the gates: a free spin and an undamped swing have `None`, another
    system's analysis is `state_mismatch`, and the shares serialize.
- Tier C against MuJoCo 4.0.1 (`<case>.energy.json`):
  - `run_mujoco_modal.py` computes the same shares in MuJoCo's joint
    coordinates. Each spring and damper is isolated by zeroing the others,
    and the coasting acceleration is taken from `qfrc_bias`.
  - Every share agrees to ≤ 1.7e-9. That includes the spatial chain, whose
    springs and gravity are not in balance on their own. There, the path
    term moves MuJoCo's shares by up to 5.7e-4.
  - The earlier references are unchanged to the byte.
- Additive: a new module, function and types.

### Linear plants to MATLAB and Octave

- `Plant::to_matlab()` writes the plant as a MATLAB or GNU Octave script,
  the counterpart of Adams/Linear's `STATEMAT` with `FORMAT=MATLAB`.
  - It defines `A`, `B`, `C` and `D`, and the column cell arrays `inputs`,
    `outputs`, `states`, `input_units` and `output_units`.
  - A header comment gives the operating point's time, what the states
    are, and the `ss` call for a named model.
  - Names follow the ids, as the CSV columns do: `j1.rotation effort`,
    `m3 force [1 0 0]`, `j1.rotation rate`, `m4-m3 distance`. Units are
    SI. A load along a direction that is not a unit vector has none.
  - Every number reads back to the same `f64`: positional between 1e-4
    and 1e6, with an exponent outside, and `NaN`, `Inf`, `-Inf`. An empty
    matrix is `zeros(r, c)`.
- `PlantFrame::to_matlab(time, inputs, outputs)` writes a study frame's
  plant the same way, and `matlab_script` writes one from bare matrices.
- Tier C against GNU Octave 11.3.0 (`tests/tier_c/run_octave_plant.m`).
  The four MuJoCo plant cases' scripts run in Octave, and the header's
  `ss` call, run verbatim with the control package (4.2.1), keeps the
  names. Octave's response agrees with `frequency_response` to ≤ 3.4e-15
  of the largest entry, both solved directly and through `freqresp`.
  The export writes the scripts (`<dir>/<case>.m`, listed in
  `octave.txt`).
- Tier A (`tests/plant_benchmarks.rs`): the script parses back to the
  plant's matrices bit for bit, with the right names and units. Awkward
  numbers (subnormal, `-0`, `f64::MAX`, non-finite) and empty matrices
  round-trip too. A study frame writes the same script.
- Additive: new methods and a new function.

## 0.6.0 (2026-12-15)

Linear plants in studies, and a spinning gyroscope against MuJoCo.

- **Linear plant studies**: `Analysis::LinearPlant` puts the state-space
  model and its frequency response on every frame, about the static
  equilibria of the output times or, with `PlantMotion`, about the
  dynamic run's states. The CSV tables the responses.
- **A gyroscope against MuJoCo**: a gimballed gyroscope's modes at rest
  agree to 1.4e-11. Its plant with the rotor at 50 rad/s agrees to 7.9e-10,
  gyroscopic coupling included: the first outside check of a plant about
  a motion.
- **The study layer against MuJoCo**: every plant case also runs as a
  study, and agrees to the same tolerances.
- **Breaking (Rust only)**: `Analysis` has a new variant, so an exhaustive
  `match` on it needs an arm. `ResultFrame` has a new field (`plant`), so
  a struct literal needs it. Study and result documents read as before.

### A gyroscope against MuJoCo, at rest and spinning

- A gimballed gyroscope (`cases::gyroscope`) joins the Tier C cases. It
  has a yawing outer gimbal and a pitching inner gimbal on torsion
  springs, and an axisymmetric rotor on a free hinge.
  - At rest its modes agree with MuJoCo's linearization to 1.4e-11.
  - With the rotor spinning at 50 rad/s, `linear_plant_in_motion` from the
    gimbals' torques to their angles agrees with MuJoCo's frequency
    response to 7.9e-10, the gyroscopic off-diagonal terms included. It
    is the first Tier C check of a plant about a motion.
- The plant cases also run through a study (`Analysis::LinearPlant` at
  t = 0, the gyroscope with `PlantMotion`). Each frame's response agrees
  with MuJoCo to the same tolerances (≤ 7.9e-10), so the study layer is
  checked against an outside reference too.
- `run_mujoco_modal.py` linearizes about a joint rate given in
  `plant.txt` (`j3=50`). In minimal coordinates a spinning hinge's angle is
  cyclic, so the spin is a steady state there. The earlier references are
  unchanged to the byte.
- Tier A (`tests/plant_benchmarks.rs`): the same gyroscope against its
  closed form `[[I_θ·s² + k_θ, −H·s], [H·s, I_ψ·s² + k_ψ]]⁻¹`, to 1e-8.
  The first test had the determinant's sign wrong (`a·d + H²ω²`). The
  plant, already in line with MuJoCo, showed it.

### Linear plants in studies

- `Analysis::LinearPlant { inputs, outputs, frequencies, motion }` runs a
  linear plant at every output time:
  - without `motion`, about the static equilibrium there (the static
    sweep);
  - with `motion` (`PlantMotion`: an integrator and a `ReferenceFrame`),
    about the dynamic run's state there.
- Every frame carries a `PlantFrame` (`ResultFrame::plant`): `A, B, C, D`
  and the frequency response at the study's frequencies. The CSV adds
  `plant.y{o}.u{i}@{ω}.{re,im}`, so one study tables how a plant changes
  over a quasi-static sweep or a run-up.
- A negative or non-finite frequency is `bad_study`. The plant's own
  gates pass through (`dangling_joint` and the rest).
- Adding the variant and the `ResultFrame` field is additive. Existing
  study and result documents read as before.
- Tier A (`tests/plant_benchmarks.rs`):
  - A static plant study's frames equal `linear_plant` at their
    equilibria, to 1e-10.
  - A study in motion holds the spinning top's gyroscopic response on
    every frame of its run, to 1e-7.
  - Also covered: the CSV columns, both documents' round trip, and the
    gates.

## 0.5.0 (2026-12-15)

Linear plants for control design, and more cam cross-checks.

- **Linear plants** (Adams/Linear `STATEMAT`): `linear_plant` builds the
  state-space `A, B, C, D` about a static equilibrium, and
  `linear_plant_in_motion` builds it about a steady motion. Inputs are
  joint efforts, forces and torques; outputs are force-function measures.
  `Plant::frequency_response` gives the Bode plot's numbers.
  - Checked against closed forms (pendulums, a double pendulum, an
    inverted pendulum, a spinning top, a pendulum on a driven shaft).
  - Checked against MuJoCo's own linearization to ≤ 2.2e-10.
- **Cams**: flat faces against Chrono's 2D paths (≤ 7.5e-7), and a
  circular-arc cam's closed form.
- **Waiting on gcs**: cams of ellipses, splines and offsets wait on a
  public curve API there (ROADMAP §7).
- No breaking changes: everything is new API.

### Linear plants in motion

- `linear_plant_in_motion(sys, frame, reference, inputs, outputs)` is the
  linear plant about a steady motion: a rotor at speed, a mechanism on a
  driven shaft. It is built on the linearization in motion and its
  `ReferenceFrame`.
  - The states are again `(z, ż)`.
  - A displacement carries the velocity change the joints impose with it
    (`P`), and the quasi-velocity is `ż − Ω_z·z`. So a position column of
    `C` also reads `∂y/∂v·(P − N·Ω_z)`.
  - `B` is the static plant's, a load's reduced acceleration.
- Tier A (`tests/plant_benchmarks.rs`), to 1e-8:
  - At rest it is the static plant.
  - A spinning top driven by a torque about X tilts by
    `α/τ = e/(e² − (I_a·Ω·ω)²)` (`e = mgl − I_t·ω²`). Its tip's distance
    from a ground point moves `H·α`, and that distance's rate `iω·H·α`.
    Without the `Ω_z` term the rate is wrong, by −2.25 against 0.104 at
    1 rad/s.
  - A pendulum on a driven shaft, in the shaft's frame: angle and rate,
    `1/(I_h·(ω_n² − ω²))` and `iω` times it.
- `linearize_in_motion` is unchanged. Its velocity carry and drift are
  shared with the plant inside the crate.

### Linear plants: state-space models for control design

- `linear_plant(sys, time, state, inputs, outputs)` is Adams/Linear's
  `STATEMAT`: the mechanism linearized about a static equilibrium as
  `ẋ = A·x + B·u`, `y = C·x + D·u` (`Plant`).
  - Inputs (`PlantInput`) are an effort along a joint coordinate (a
    motor), a force at a marker's origin or a torque on its body.
  - Outputs are force-function `Argument`s: joint coordinates and rates,
    distances and their rates.
  - The states are the linearization's coordinates and their rates.
    `D = 0`.
- `Plant::frequency_response(ω)` gives `C·(iω·I − A)⁻¹·B + D`, the
  transfer functions of a Bode plot (Adams/Vibration).
- New error code `bad_plant` (an input with a zero or non-finite
  direction). References to missing joints or markers are
  `dangling_joint` / `dangling_marker`.
- Tier A (`tests/plant_benchmarks.rs`), frequency responses against
  closed forms at several frequencies, to 1e-9:
  - A damped, sprung pendulum: torque and centre-of-mass force in, and
    angle, angular rate and a distance out, all from
    `1/((mgL + k − Iω²) + i·cω)`.
  - A double pendulum's 2×2 transfer matrix, two hinge torques to two
    hinge angles, `H·(K − ω²M)⁻¹·E`.
  - An inverted pendulum's unstable plant.
  - The structure, the gates and the document.
  - The position outputs' rate columns are differenced either way, so an
    operating point off zero (the upright pendulum's π, a distance) does
    not leak into them. A first version that read the output at a unit
    velocity did, and the closed forms caught it.
- Tier C (`tests/tier_c/README.md`, "Linear plants"): the three modal
  systems as plants from joint efforts to joint coordinates, against
  MuJoCo 4.0.1's own linearization of the same pose and numpy's solve.
  Agreement is ≤ 2.2e-10 of the largest response at each frequency, off
  the diagonal too. `run_mujoco_modal.py` writes the plant references
  from `plant.txt`, and its modal references are unchanged to the byte.

### Flat-faced cams against Chrono

- Two more cam cases run against Chrono 10.0.0, each with a flat face
  under the cam: the eccentric circle (≤ 1.7e-7) and a circular-arc cam
  (≤ 7.5e-7). The circular-arc cam is the tangent cam's base and nose
  circles joined by convex flank arcs of radius 80 mm, each internally
  tangent to both.
- Chrono's 2D contact has no segment-to-segment pair, so a face is
  compared against cams of arcs only. `run_chrono.py` builds the face as a
  thin clockwise rectangle in the follower's plane, its top edge on the
  face. The knife edge has no Chrono shape and stays checked against
  closed forms.
- Tier A (`tests/cam_benchmarks.rs`): the circular-arc cam holds a flat
  face at the support of the arc whose normals face it, `c_i·u + r_i`, to
  2.5e-15 m over a turn. The study is seeded from each last pose, so the
  solves settle where the cam falls away.
- ROADMAP §7 lists the public curve API cams of ellipses, splines and
  offsets wait on in gcs, so that the curve mathematics stays there.

## 0.4.0 (2026-12-08)

Modal analysis in motion, cams, and static solves that settle onto their
contacts.

- **Modal analysis in motion** (Adams' `LINEAR` at an instant of a run):
  `modal_analysis_in_motion` covers rotor whirl and the Campbell diagram.
  Perturbations are measured in the world or in a frame turning with a
  body. A dynamic study can carry the modes on every frame.
- **Cam contact**: closed outlines of gcs sketch curves against
  knife-edge, roller and flat-faced followers. They are checked against
  closed forms, and against Chrono's 2D paths to ≤ 1.3e-5.
- **Static equilibrium settles** where Newton stalls: a part clear of the
  contact that will hold it, or an overshoot into a stiff one.
- **gcs 0.2.0** under its own name, re-exported as `multibody::gcs`.
- **Breaking (Rust only)**:
  - `Analysis::Dynamic` has a `modes` field (`None` keeps 0.3.0's
    behaviour).
  - `ContactGeometry` is no longer `Copy`.
  - `multibody::gcs` is gcs 0.2.0.
  - Study and system documents read as before.

### The constraint solver dependency is `gcs` 0.2.0

- The dependency is the geometric constraint solver under its own name:
  `gcs = { git = "https://github.com/cad-rs/gcs", tag = "v0.2.0" }`, with
  its `serde` feature. No name in this crate's manifest or sources says
  anything else now.
- `multibody::gcs` re-exports it. Its sketch now also has ellipses,
  ellipse arcs, splines and offset curves. A cam profile still takes
  lines, arcs or one circle; any other kind is `bad_force_element`, as
  before.
- The position solve's dense fallback is gcs 0.2.0's Newton. Every test
  and reference agrees as before.

### Static equilibrium settles where Newton stalls

- `static_equilibrium` used to fail where Newton stalls. It now settles
  instead, in the manner of Adams' static `STABILITY` and dynamic
  settling. Newton stalls in two ways:
  - its stiffness is singular, as for a part hanging clear of the contact
    that will hold it (`dynamics_singular` before);
  - no step along its direction lowers the force imbalance, as when it
    overshoots into a stiff contact (`static_not_converged` before).
- Each settling step solves `(K + M/h)·Δ = F`:
  - A part nothing resists yet moves as under its loads for a while
    `√h`.
  - The first step travels 1 µm, and `h` grows fourfold after every step
    kept, so a gap of any width is crossed in a few steps and the
    iteration turns back into Newton's once the stiffness takes over.
  - A step that makes the imbalance a hundredfold worse is refused and
    tried again sixteen times shorter.
- A load that nothing resists at all is still `dynamics_singular`, the
  error Newton stalled on. Every solve Newton finishes is unchanged.
- Tier A:
  - A sphere released a millimetre and half a metre above a plane
    settles at `(mg/k)^(1/e)`, to 1e-9.
  - A static study of the tangent cam seeded from each last pose follows
    the cam down as well as up, to 3.8e-15 m. Where the cam falls away,
    the follower starts clear of it.

### Cams against Chrono

- Two cam cases run against Chrono 10.0.0, which has the only 2D
  path contact of the reference engines (`tests/tier_c/README.md`, "Cams
  against Chrono"). In both, a flywheel cam turns freely and drives a
  roller follower that gravity holds on it:
  - an eccentric circle, compared to ≤ 9.4e-7;
  - the tangent cam, which throws its roller off the nose, compared to
    ≤ 1.3e-5. Halving Chrono's step moves that by up to 4e-6.
- The quantities are the peak lift and its time, the fall time, the final
  lift and the time of one turn.
- The scene export writes a profile as gcs's segments. `run_chrono.py`
  builds it as a clockwise `ChCollisionShapePath2D`, and a sphere against
  it as a closed path of two arcs. It solves joints in an SMC system with
  `ChSolverSparseQR`.
- Chrono 10.0.0's Bullet collides 2D paths with 2D paths only and takes
  a solid's outline clockwise; both were found by experiment.

### Cam contact on gcs sketch curves

- `ContactGeometry::Profile { marker, segments }` is a cam: a closed
  outline in the marker's XY plane, extruded along its Z, material
  inside.
  - Its `ProfileSegment`s are gcs's sketch curves (its `EntityKind` with
    its parameter layout): lines and arcs end to end, either way round, or
    one circle.
  - `ProfileSegment::from_sketch` takes a sketch entity as it stands, and
    gcs is re-exported as `multibody::gcs`.
  - This crate adds the contact geometry only, no curve vocabulary and no
    curve constraint (ROADMAP §1).
- **Followers**: a knife edge (point), a roller (sphere) or a flat face
  (plane). Other pairs are `contact_unsupported`, and a profile that does
  not close is `bad_force_element`.
- **Contact points**: one candidate per segment and one per corner (the
  plane geometry is `src/cam.rs`).
  - A feature carries force only in its own region. A tangent join hands
    the contact on without counting it twice, and a roller in a notch
    presses on both flanks.
  - A face rests on the outline's lowest corners and convex-arc points.
  - A candidate outside its region reports its overlap with share 0, so
    the contact-event control sees every overlap move continuously.
- **Breaking (Rust only)**: `ContactGeometry` is no longer `Copy` (a
  profile owns its segments); clone it where it was copied. Documents are
  unchanged. The gcs dependency now enables its `serde` feature.
- Tier A (`tests/cam_benchmarks.rs`, cams turning at 10 rad/s):
  - An eccentric circle lifts a flat face harmonically, its contact
    compliance included, to 3.8e-9 m.
  - It drives an in-line roller and a knife edge along
    `e·sin θ + √((R + r)² − e²·cos²θ)` to 5.4e-8 m, which is the stiff
    contact's sink under the load.
  - A tangent cam drawn as a gcs sketch (base arc, flanks, nose arc)
    holds a flat face at its hull's support `max(R_b, d·sin θ + R_n)` to
    1.1e-13 m quasi-statically, over a turn in 0.02 rad steps.
  - A roller resting in a right-angled notch carries `mg/√2` on each
    flank.
  - Also covered: the gates and the document. Unit tests cover the
    outline's orientation and closure, the even-odd inside test, the
    hand-over at a smooth join, the notch, a buried knife edge and the
    flat face's lowest points.

### Modal analysis in motion: rotor whirl, the Campbell diagram

- `modal_analysis_in_motion(sys, frame, reference)` and
  `linearize_in_motion` linearize a moving state (a `DynamicFrame`), as
  Adams' `LINEAR` does at an instant of a run.
- Rotations are perturbed along the moving base: `δξ̇ = δω + ω₀ × δξ`. A
  displacement carries the velocity change the joints impose with it:
  `−J⁺·∂(J·v₀)/∂q`. The derivatives are the forward dynamics'.
- The result is written back as `M·z̈ + C·ż + K·z = 0`. The gyroscopic
  coupling is in `C`, the centrifugal terms in `K`, and the modal
  solver is the static analysis's.
- `ReferenceFrame` says where the perturbations are measured:
  - `Inertial`: a rotor about a fixed axis, a sleeping top.
  - `Body { body }`: a frame turning with that body, for a mechanism
    carried by a driven shaft. The frame's rotation is taken out of every
    perturbation, the relative velocity's `Ω × δp` included.
- **Breaking (Rust only)**: `Analysis::Dynamic` gains
  `modes: Option<ReferenceFrame>`. With a frame, every output frame
  carries its modes, so a run-up gives frequency against speed. Study
  documents without the field read as before, and it is not written when
  `None`.
- Tier A (`tests/modal_benchmarks.rs`), against closed forms to 1e-9:
  - A spinning hanging top's forward and backward whirl at four speeds,
    `[I_aΩ ± √(I_a²Ω² + 4·I_t·mgl)]/(2·I_t)`.
  - A top balanced on its pivot: sleeping above
    `I_a²Ω² = 4·I_t·mgl` (nutation and precession), falling below it.
  - A pendulum on a driven shaft, in the shaft's frame, hanging below the
    critical speed and riding out above it.
  - A point mass carried by the shaft on a universal joint. In the world
    frame it swings at `ω₀` both ways; in the shaft's frame at
    `|ω₀ − Ω|` and `ω₀ + Ω`, gyroscopically stable above `ω₀`.
  - At rest the static linearization is recovered.
  - A later instant of a steady motion gives the same frequency, and a
    dynamic study reports modes on every frame.

## 0.3.0 (2026-12-07)

The first release under the name `multibody`.

- **Breaking**: the package is `multibody`. Depend on
  `multibody = { git = "https://github.com/cad-rs/mbd", tag = "v0.3.0" }`
  and `use multibody::*`. The API is otherwise 0.2.0's plus the
  additions below.
- **Modal analysis** (Adams/Linear): `modal_analysis` / `linearize` about
  a static equilibrium, and `Analysis::Modal`. The results are checked
  against closed forms, and against MuJoCo's linearization to ≤ 2.3e-11
  of the spectral radius.
- **Sensors** (Adams `SENSOR`): a run stops where a measure crosses a
  value, in all three analyses.

### The package is `multibody`

- The crate is an independent library for anyone who needs multibody
  dynamics, and its name now says only what it does: the package is
  `multibody` (`use multibody::*`), still at
  `https://github.com/cad-rs/mbd`. Dependents change their dependency's
  key and their `use` paths; nothing else changes.
- The copyright holder is the cad-rs contributors.
- The constraint solver this crate builds on is called gcs
  (`https://github.com/cad-rs/gcs`) in the documentation. The dependency
  keeps that crate's current package name until it is renamed.

### Modal analysis: natural frequencies, damping, mode shapes

- `modal_analysis(sys, time, state)` is Adams/Linear's
  `LINEAR/EIGENSOL`: the mechanism linearized about a static equilibrium,
  with its modes. `linearize` gives the `Linearization` (the basis, and
  the reduced mass, damping and stiffness) on its own.
  `Analysis::Modal` runs the static sweep and puts `ResultFrame::modes`
  on every frame, with CSV columns `mode{k}.{hz,zeta}`.
- The linearization:
  - It works in the joints' null space: one coordinate per degree of
    freedom, drivers holding their joints, redundancy allowed.
  - The constraint forces at equilibrium enter as geometric stiffness.
  - Stiffness and damping are Ridders-extrapolated differences at rest.
    Their steps keep every contact point and joint stop as loaded as it
    is, so a contact sinking 0.2 µm still gives its slope (5e-9).
  - Friction drops out exactly: it carries nothing at rest and its curve
    starts flat.
- The modes:
  - Eigenvalues come from the first-order form, by balancing,
    Hessenberg reduction and Francis double-shift QR (`src/eigen.rs`; the
    crate keeps no linear-algebra dependency).
  - Shapes come from inverse iteration on `s²M + sC + K`. Repeated
    frequencies get mass-orthogonal shapes. A defective eigenvalue reuses
    its one shape.
  - A complex pair is one mode, a real eigenvalue its own. Unrestrained
    motions are snapped to exactly 0 Hz.
- New error codes `not_in_equilibrium` and `modal_not_converged`.
- Tier A (`tests/modal_benchmarks.rs`), against closed forms to 1e-7 or
  better:
  - A compound pendulum, with a damped torsion spring (`ω`, `ζ`, shape,
    and friction leaving it unchanged).
  - An overdamped slider (two real modes).
  - A spherical pendulum: a repeated swing with orthogonal shapes, and a
    free spin at 0 Hz.
  - A double pendulum against its 2×2 eigenproblem (frequencies, shape
    ratios, modal mass).
  - A driver holding the upper hinge.
  - A redundant parallelogram four-bar.
  - A ball bouncing on a Hertzian and on a stiff linear contact among ten
    zero eigenvalues.
  - A pendulum resting on a joint stop.
  - An inverted pendulum's growing mode.
  - The gates and the study.
- Tier C (`tests/tier_c/README.md`, Modal analysis):
  - Three tree cases are re-authored at their static equilibrium: the
    double pendulum, the damped cart pendulum, and the spatial chain with
    damped hinge springs.
  - They are compared eigenvalue by eigenvalue with MuJoCo 4.0.1's
    linearization of the same pose. MuJoCo uses its own minimal
    coordinates and mass matrix, central differences of `mj_inverse`,
    and numpy's eigvals (`run_mujoco_modal.py`).
  - Agreement is ≤ 2.3e-11 of the spectral radius, and 6.3e-10 for the
    chain's free spin, which MuJoCo rounds to ±3e-8 i. MuJoCo's
    inverse-dynamics force at the poses is ≤ 1.6e-13.
  - PyChrono's conda build has no `modal` module.
- Systems that run no modal analysis are unchanged.

### Sensors: stop a run when a measure crosses a value

- `System::sensors` (`Sensor`, `SensorId`, `Crossing`) is Adams'
  `SENSOR`, the "stop when the sensor alerts" of SolidWorks Motion and
  Inventor. A sensor watches a force function's `Argument` (time, a joint
  coordinate or rate, a marker distance or rate) against a threshold. It
  fires when the measure crosses the threshold the watched way, or closes
  in from that side to within its tolerance (Adams' `VALUE ± ERROR`).
- All three analyses stop there:
  - The dynamic step control retries a step that carried a sensor
    across, at the secant estimate, strictly shorter each time and
    bounded by the minimum step.
  - Kinematic and static studies solve between the two output times that
    bracket the crossing (regula falsi, Illinois).
  - The crossing is the last frame. `Simulation::stopped` and
    `StudyResult::stopped` (`SensorEvent`) name the sensor, the time and
    the measure there.
- A sensor only watches: no load, no constraint. Validation adds
  `bad_sensor`. Sensors are carried through rigid-group merging and are
  left out of a document that has none.
- Tier A (`tests/sensor_benchmarks.rs`), against closed forms:
  - A body falling to 0.5 m stops at `√(2h/g)` to 1e-9 s, with its height
    within the 1e-10 m tolerance.
  - A pendulum released at 1 rad passes the bottom at the quarter period
    `K(sin(θ₀/2))/ω₀` (an elliptic integral, by AGM) to 1e-7, and at
    three quarters when the sensor watches a rising angle.
  - A driven crank's tip reaches a distance at its law-of-cosines time in
    a kinematic study.
  - A torsion spring wound by a growing torque reaches 0.3 rad at
    `0.3·k/c` in a static study.
  - Also covered: the gates and defaults, serialization, the dynamic
    study's report, a measure that starts past its threshold, and a
    time sensor.
- Systems without sensors run as before: every existing test and
  reference is unchanged.

## 0.2.0 (2026-12-07)

The first full release: 0.1.0's data model grows into the whole library.

- **Kinematics** (M1, M1.5): position, velocity and acceleration levels on
  twelve joint kinds; drivers; gear, rack-and-pinion and screw couplers;
  redundancy diagnosis; rigid-group merging; measures.
- **Dynamics** (M2): index-3 HHT-α with error control, static
  equilibrium, joint and driver reactions, energy, power and momentum
  audits.
- **Forces** (M3, M5): function forces, springs, dampers, bushings, joint
  spring-dampers, load-dependent joint friction (Stribeck), penalty
  contact on primitives with sliding, rolling and spin friction, and
  joint end stops (Adams `BISTOP`). The step control locates contact
  events.
- **Integration surface** (M4): `Study` / `run_study`, result tables
  (serde and CSV), `docs/INTEGRATING.md` and a sample adapter.
- **Verification**:
  - Tier A: closed forms.
  - Tier B: OndselSolver references for poses and reactions.
  - Tier C: cross-checks against MuJoCo and Project Chrono.
- **Boundary**: constraint solving stays with `gcs` (ROADMAP §1).
  This crate adds the time domain.
- **Breaking against 0.1.0**: `DriverProfile::Keyframes(Vec<_>)` is
  serialized as `Keyframes { points }`.

The entries below are the changes since 0.1.0, newest first.


### Tier C: joint limits against MuJoCo and Chrono

- Three stop cases join the macroscopic Tier C comparison: `slider_stop`,
  `hinge_stop` (no gravity, ζ = 0.1) and `pendulum_stop` (a pendulum
  stopped under gravity).
  - MuJoCo maps the stop as the joint's `range` with `solreflimit =
    (−k/I, −c/I)`, shifted to MuJoCo's coordinate. A jointed body's
    initial velocity goes into the keyframe as its joint's rate.
  - Chrono maps it as its lock-joint limit used as a penalty, whose
    cushion puts the spring on the stop.
- Results: the slider and the arm agree with MuJoCo to ≤ 3.2e-4 and with
  Chrono to ≤ 6.9e-5. Both restitutions are the closed form, 0.7441. The
  pendulum agrees with Chrono to ≤ 3.7e-5. MuJoCo's limit cancels gravity
  along the coordinate while on the stop, so the pendulum is printed for
  MuJoCo (about 4 % longer on the stop), not compared.
- Chrono details, recorded in the Tier C README:
  - A limit brings unilateral constraints even as a penalty. HHT's direct
    solve treats them as equalities, so systems with limits run on NSC
    with the APGD solver.
  - A rotation's open end must be ±π. The hard ends work on the
    half-angle's sine, where −1e6 rad wrapped round and kicked a pendulum.
- **Fix, `write_mjcf`**: a joint spring's `springref` is now in MuJoCo's
  coordinate, which is zero at the exported pose and runs against this
  crate's when the child holds marker 1. It used to be the free value
  as is, which was only right for a spring relaxed where its joint
  starts, as every exported case so far was. A regression test pins both
  signs.
- The MuJoCo references reproduce byte for byte on a rebuilt MuJoCo 4.0.1
  environment, and the Chrono ones are unchanged.

### Joint limits (end stops)

- `ForceElement::JointLimit` puts end stops on a joint coordinate. It is
  Adams' `BISTOP`, the commercial tools' joint limits in a dynamic run.
  The joint is free between `lower` and `upper` (either may be open).
  Past a stop, the overshoot meets the contact's `Impact` law as a force
  or torque along the coordinate that pushes it back. Rotation is
  unwrapped, so a stop may lie past ±π.
- It is a force element, not a constraint: kinematic ranges are
  `gcs`'s (ROADMAP §1). Its energy joins `Energy::elastic`, its
  damping is audited through `power`, and with error control the
  integrator watches the stops as it watches contact points.
- The loads are reported every frame (`ResultFrame::limits`,
  `DynamicFrame::limits`, `StaticEquilibrium::limits`; `LimitLoad`: the
  coordinate, the signed overshoot and the effort), and the CSV gains
  columns `e{id}.{q,overshoot,effort}`. In a kinematic study the driver's
  effort shows a stop's push.
- `Impact`'s validation messages now say "impact" instead of "contact",
  since joint limits validate the same law. Not exported to MJCF.
- Tier A (`tests/limit_benchmarks.rs`), all against closed forms:
  - A slider and a wheel bounce off linear stops. The time on the stop
    is `π·√(m/k)` to 1e-6, the peak overshoot `v₀·√(m/k)` to 1e-6, and
    the rebound is `−v₀` to 1e-7. The wheel's stop lies one and a half
    turns on.
  - A damped stop's restitution with the force held at zero, `exp(−(β/ω)·(π
    − atan(2βω/(ω² − β²))))`, holds to 1e-5 at ζ = 0.05, 0.1 and 0.3.
  - A pendulum resting on its stop satisfies `k·δ = M·g·L·cos δ` to 1e-9.
  - A driven slider's effort equals the stop force.
  - At the default tolerance, a 20 m/s slider on a stiff stop rebounds to
    1.7e-4.
  - The data gates are covered.

### Docs: no second constraint solver

- The boundary with `gcs` is now written down in ROADMAP §1,
  `docs/INTEGRATING.md` §1 and the README. Constraint solving belongs to
  `gcs`: placing parts by mates, dragging, kinematic ranges. This
  crate adds the time domain and no constraint types beyond its joint
  set.
  - A mate with no joint counterpart stays a placement constraint.
  - A dynamic effect of a geometric idea is a force element. A joint's
    end stops, for example, are an impact force on its coordinate, not a
    kinematic limit.
- The distance-between-points primitive once listed for later is dropped
  for that reason.
- ROADMAP §0 now says what the crate takes from `gcs`: the Newton
  core, not its rigid-pose family.
- The README's milestone table gains M5 and the Chrono cross-check.

### Tier C: the multibody cases against Chrono

- `tier_c_matches_chrono` runs five of the six multibody cases against
  Project Chrono 10.0.0 to the same limits as MuJoCo: double pendulum,
  spatial chain, tumbler, cart pendulum and four-bar. Chrono has no joint
  friction, so `rubbing_pendulum` is left out. `cases::chrono_scene`
  now carries bodies with an offset centre of mass, revolute, prismatic
  and spherical joints, a joint's spring-damper and a point-to-point
  spring-damper; anything else is refused. `run_chrono.py` builds them
  as Chrono's lock joints, `ChLinkTSDA` and `ChBodyAuxRef`, and
  integrates with its index-3 HHT (50 µs, sparse QR, which also takes the
  four-bar's redundant constraints). `Case::chrono` marks the cases,
  and the MuJoCo and Chrono tests share one comparison.
- Observed: ≤ 2.6e-6 m, 9.4e-5 rad and 1.4e-6 J, the MuJoCo figures.
  Chrono and MuJoCo agree with each other more closely, to ≤ 1.5e-7 m
  (1.8e-8 m on the double pendulum), so the remainder is this crate's
  integration error at 1e-10.
- Two of Chrono's start-up details are handled in the runner:
  - HHT starts from the state's accelerations, which are zero until
    solved for, and that cost a first-order error of 1e-5–1e-4 m. The
    runner solves for them with an acceleration-level assembly.
  - That assembly moves the velocities on by 1 µs of acceleration (4e-6
    rad on the tumbler), so the runner puts the velocities back.
- The contact references are unchanged.

### Tier C: rolling and spin friction against Chrono's NSC contact

- Chrono has rolling and spin friction only in its NSC (complementarity)
  contact, and `rolling_resistance` and `spinning_ball` now run there.
  `cases::chrono_scene` exports the levers, and the runner switches to
  `ChSystemNSC` with the APGD cone solver and a 10 µs step. Chrono's
  coefficients are lengths (torque = coefficient × normal force), which
  is the lever. The normal is compliant, a spring `k` with damper `c`
  solved implicitly, so a resting ball sits at this crate's `mg/k`. Each
  shape gets half the compliance because Chrono adds the two shapes'
  compliances.
- Spin friction agrees to 1.5e-5. Rolling resistance agrees to 7.9e-4
  (tolerance 2e-3). Chrono's NSC projects rolling friction together with
  the sliding friction and the normal, so its ball keeps slipping at the
  contact point (1.35e-3 m/s at μ = 2), which moves 6.7e-4 m/s from spin
  into speed at the start. The deceleration itself matches the closed
  form to 0.06 % (this crate's to 0.03 %). The slip fades as μ grows, and
  the Tier C README records the sweep. All ten contact cases now have a
  Chrono reference.

### Contact: two planes stay refused, now with the reason and the substitute

- A plane is an unbounded half-space, and two of them overlap without
  bound unless they are parallel, so there is no penetration to push
  back. That makes the plane-plane pair ill-posed rather than missing.
  MuJoCo has no plane-plane pair either.
- `contact_unsupported` now says so, and its hint names the substitute:
  model a flat part as a `Box`. A plate on a plane is box-plane, and two
  plates face to face are box-box, whose face contact spreads over the
  clipped overlap. The same is documented in the `contact` module,
  `docs/INTEGRATING.md` §5b and the roadmap. No behaviour change.

### Tier C: contact against Project Chrono

- A second engine for the contact cases: Project Chrono 10.0.0's SMC
  contact is a penalty contact like this crate's, so the laws are not
  mapped. Hooke is the linear law, and Hertz with the curvature radius set
  to 1 is `k·δ^(3/2)`. `cases::chrono_scene` exports a case as a JSON
  scene (written by `--example tier_c -- export`), and
  `tests/tier_c/run_chrono.py` runs it. The references are committed under
  `tests/tier_c/chrono/`, and `cargo test` never runs Chrono.
- `tier_c_contact_matches_chrono_macroscopically` covers eight of the ten
  cases. Rolling and spin friction exist only in Chrono's NSC contact.
  Every quantity agrees to ≤ 1.7e-4 relative, the rolling speed to 6.1e-4
  (this crate rolls a resting ball on `r − δ/2`). That includes
  `hertz_impact`'s contact duration (3.3e-5), which the MuJoCo test only
  prints (`ContactCase::same_law_only`). The tolerances are set per case
  from the observed values. Halving Chrono's 1 µs step moves no quantity
  by more than 1.2e-5.
- Chrono details the runner works around, documented in the Tier C
  README:
  - Chrono 10.0.0's Bullet capsule lies along Y, although its header says
    Z.
  - Bullet's 1 cm default margin rounds box edges, which deflected the
    edge case by 0.1 rad. A box that is a box gets a 1e-6 margin, while
    the plane's stand-in box keeps 1 cm, the depth up to which a resting
    contact stays smooth.
  - PyChrono's `__init__` stops on a modal SDL3 dialog, so the runner
    imports `pychrono.core` alone.

### Contact events in the step control

- With error control (`error_tol`), a system with contact now begins and
  ends its contacts on step boundaries, to the error tolerance. Before a
  step, a closing contact point may close its gap to at most half the
  tolerance past first touch and at most triple a penetration; after it,
  a step that carried a point more than the tolerance past first touch,
  or out of a contact from deeper than that, is rejected and retried at
  the secant estimate of the crossing (counted in
  `IntegrationStats::rejected`). The penalty force has a kink at zero
  penetration that the error estimate — a step's two ends — cannot
  place, and a contact a step jumps into and out of it cannot see at all.
- No more stepping through thin parts: a ball thrown at 20 m/s at a 2 mm
  plate went through it at the default settings (output every 10 ms) and
  now bounces back elastically (Tier A
  `a_fast_ball_does_not_pass_through_a_thin_plate`).
- Accuracy at the default tolerance: the bouncing ball's worst energy
  error is 2.2e-3 of the drop energy (was 1.3e-2; 2.8e-4 at 1e-8, was
  4.2e-4), a tilted box dropped on a plane 3.5e-4 (was 2.6e-3), with
  fewer rejected steps. The Tier C contact cases at their 1e-9 tolerance
  come 3–8x closer to their converged values (now within 4e-5 of them)
  with half the rejected steps; their deviations from MuJoCo are model
  differences.
- Cost: one contact evaluation per step attempt (geometry and closing
  speeds only), about 5 % on the Tier C contact cases. A capsule's
  deepest point on a box is watched at its full penetration, not the
  part beyond the ends it carries (that part hovers at zero on a lying
  capsule and would throttle every step).
- Systems without contact, and fixed-step runs, are bit-identical (a fixed
  step locates nothing: size it for the fastest approach).

### Tier C: Hertzian contact against MuJoCo

- MuJoCo cannot express a power-law contact below `e = 3` (its spring
  term is `K·d(r)²·r` and impedance powers below 1 are raised to 1; a
  probe fitted the force law at exponents 3.0 and 3.4 for powers 0.5 and
  1.2). The Tier C mapping now linearizes a Hertzian contact at a
  penetration the case names (`ContactCase::linearize_at`), energy-
  equivalently: `k_lin = 2·k·δᵉ⁻¹/(e + 1)`.
- `hertz_impact` (undamped `e = 3/2`, linearized at the closed-form peak):
  restitution and peak penetration agree to ≤ 7.1e-5; the contact
  durations differ by the laws' shapes as predicted (5.100 against
  5.444 ms, ratio 1.067) and are documented, not compared.

### Performance — capsule-box and box-box contact

- Capsule against box: the axis's deepest point is found exactly — the
  signed distance is smooth between the parameters where a box-axis
  coordinate crosses zero or a face plane or two slacks are equal, so the
  minimum is at one of those or at a piece's quadratic vertex (a few dozen
  evaluations instead of a golden-section search and two bisections). A
  sliding capsule on a box runs about 45 % faster (8.3 → 4.6 µs per Newton
  iteration).
- Box against box: the separating-axis test works on the direction-cosine
  matrix (no vector per axis) and the face clipping on a fixed-size
  polygon (no allocation): about 10 % faster, the same per iteration as a
  box on a plane.
- Results unchanged to rounding (Tier C agreement to six digits).

### Contact: area shares for box-box face contact

- A box against a box: the clipped face's corners carry their share of
  the overlap's area (`ContactLoad::share`, scaling the penalty force and
  stored energy) — half of the two centroid fan triangles each bounds, in
  units of a full face's corner, so a full face's four corners carry 1
  each exactly as a box on a plane does. The face contact's stiffness now
  follows the overlap area continuously: two equal boxes turned 45° rest
  on the octagon's eight corners with `8·(√2 − 1)` ≈ 3.31 corner shares
  in all (it was eight), and a hair-turned box, split into eight corners,
  still totals four. Every other pair has share 1 and is unchanged.

### Contact: a box against a box

- New modelled pair: box against box — now every pair of the five
  primitives has a model except two planes. The separating-axis test over
  the fifteen axes (three face normals each, nine edge pairs; an edge axis
  only when clearly shallower, ODE's bias) gives the normal and the
  overlap; on a face axis the other box's most opposed face is clipped
  against the reference face's sides (Sutherland–Hodgman, up to eight
  points, each at its depth below the reference face), on an edge axis one
  point lies between the edges' closest points. Eight slots per element,
  following the clipped polygon (the one pair whose indices do not track
  a feature). Two boxes stacked exactly edge to edge — the degenerate case
  of corner-in-box tests — rest on four points.
- Tier A: a small box on a big one, two equal boxes stacked flush, and the
  top one turned 45° rest on 4, 4 and 8 points with equal shares of the
  weight at the matching penetration; two crossed edges touch at one
  point, along their common perpendicular, at the overlap. Tier C
  `box_on_box`: slide distance and timing agree with MuJoCo to ≤ 7.9e-4
  (138 tests).

### Contact: a capsule against a box

- New modelled pair: capsule against a box (either order), three fixed
  contact points — the two end spheres, and the segment's point deepest
  in the box (a convex one-dimensional search, the middle of a flat
  minimum) carrying the penetration beyond both ends. A capsule lying on a
  face rests on its ends, one lying across an edge or a ridge on the point
  that crosses it, and the load passes continuously between the two.
- Tier A: on a box's top face the ends carry half the weight each and the
  middle nothing; across a narrow ridge the middle carries the whole
  weight, in the middle of the ridge. Tier C `capsule_on_box` (sliding
  along its axis on a box's top): distance and timing agree with MuJoCo to
  ≤ 4.2e-4.
- Tier C mapping: the friction dimensions now share the normal's
  soft-constraint parameters (no separate `solreffriction`). MuJoCo's
  chatter while friction is saturated drops from 1–6 mm hops to
  0.1–0.6 mm; the five friction references are regenerated (frictionless
  ones byte-identical), and every quantity still agrees to ≤ 1e-3
  (136 tests).

### Contact torque

- `ContactLoad::torque`: the torque each point's load puts on the first
  geometry about its marker's origin — the moment of the normal and
  friction force plus the rolling and spin couples — so an element's sum
  is its torque in the reaction convention. The study CSV gains
  `e{id}.tx .ty .tz` for contact elements.
- Tier A: a box sliding at the Coulomb rate takes no net contact torque
  about its centre (its front corners carry more of the weight); the
  study's resting ball takes none about its centre (135 tests).

### Contact: spin friction

- `ContactFriction::spin: Option<FrictionCouple>`: a couple `lever·N`
  against the two geometries' relative angular velocity about the contact
  normal (MuJoCo's torsional friction), regularized like rolling
  resistance and independent of the sliding friction;
  `ContactLoad::spin_torque` reports it. The couple type of rolling
  resistance is renamed `FrictionCouple` (was `RollingResistance`,
  unreleased) since it now serves both.
- Tier A: a ball spinning about the vertical on the ground slows at
  `lever·m·g/I`, to 1e-6. Tier C `spinning_ball` (MuJoCo `condim 4`):
  angle turned and final spin agree to ≤ 2.6e-5; Tier C tracks now carry
  the bodies' orientations too.

### Contact: a point or sphere against a box

- New modelled pair: point / sphere against a box (either order), one
  contact point — the box's closest point to the centre, on a face, an
  edge or a corner; a centre inside the box leaves through the nearest
  face. Box-plane contact is unchanged (bit-identical); capsule-box and
  box-box remain `contact_unsupported`.
- Tier A: a ball resting on a box's top face carries its weight at
  `m·g/k` straight up (static equilibrium, read through
  `StaticEquilibrium::contacts`); a ball glancing off a box's edge keeps
  its speed and its impact parameter about the edge (a central force);
  a point or a sphere centred inside a box leaves through the nearest
  face at the closed-form depth and force point.
- Tier C `sphere_box_edge`: speed and deflection after glancing off an
  edge agree with MuJoCo to ≤ 2e-4 (134 tests).

### Rolling resistance

- `ContactFriction::rolling: Option<RollingResistance>` (`lever`,
  `transition`): a couple `lever·N` opposing the two geometries' relative
  angular velocity in the contact plane, ramped in (`STEP`) over the
  transition speed, on the first geometry and equal and opposite on the
  second — MuJoCo's rolling friction, RecurDyn's rolling friction.
  Independent of the sliding friction. `ContactLoad::rolling_torque`
  reports it. Serde-default: earlier documents read unchanged, and
  contacts without it compute exactly as before.
- Tier A: a rolling ball decelerates at `lever·g/(ρ·(1 + I/(m·ρ²)))`, to
  1e-5; a zero transition speed is `bad_force_element`.
- Tier C `rolling_resistance` (MuJoCo `condim 6`): speed and distance
  agree to ≤ 4.7e-4. MuJoCo shares one elliptic cone between sliding and
  rolling friction, so the case uses μ = 2; at μ = 0.5 MuJoCo's ball creeps
  and decelerates 1.2 % less (`tests/tier_c/README.md`). The README also
  records that MuJoCo's contact chatters under the mapping while friction
  is saturated, without moving the macroscopic quantities (131 tests).

### Studies report friction and contact

- `ResultFrame::friction` / `contacts`: every joint friction element's
  load and every contact point's load, on every frame of every analysis,
  whenever the system has such elements (empty and omitted from the JSON
  otherwise, so earlier result documents still read). A kinematic study's
  are those of its inverse dynamics, even with `reactions: false`.
- CSV columns per force element `e{id}`: friction
  `.load .slip .mu .torque .force`; contact totals `.fx .fy .fz .normal
  .depth` (the force on the first geometry, the summed normal force, the
  deepest penetration) — the per-element contact curves the commercial
  tools plot.
- `StaticEquilibrium::contacts(&sys)`, the static counterpart of
  `DynamicFrame::contacts`.
- Tests: one `common::jointed` builder for a body jointed to the ground
  (the pendulum and five friction rigs); `ForceElement::check()` keeps its
  public signature (130 tests).

### M5-3 — contact cross-checked against MuJoCo

- Tier C gains four contact scenes compared with MuJoCo on macroscopic
  quantities (the two contact models differ): a ball's impact on a plane
  (restitution, contact duration), a head-on impact of two balls (the
  velocities after it), a ball spinning up from sliding to rolling
  (rolling speed, distance), a box sliding to rest (distance, time to 90 %
  of it). MuJoCo 4.0.1 agrees to ≤ 1e-3 relative on every quantity.
- The model mapping lives on the test side (`tests/tier_c/cases.rs::mjcf`,
  documented in `tests/tier_c/README.md`): geoms with an explicit
  `<pair>`, a linear contact as MuJoCo's direct spring-damper
  `solref = (−k/m, −c/m)` at impedance 0.9999, friction as `condim 3` on
  elliptic cones. `write_mjcf` still refuses contact.
- New Tier A benchmark: a ball spinning up from sliding to rolling rolls
  on `r − δ/2` (the penalty's force point is the middle of the overlap) at
  `v₀/(1 + I/(m·ρ²))`, to 1e-6 — the one difference from MuJoCo that
  shows (128 tests).

### Performance — joint friction and joint coordinates

- Joint friction reads its joint's reaction off the constraint Jacobian
  the solver has already built (`Loads` carries the multipliers with that
  Jacobian) instead of re-deriving the joint's rows per evaluation.
- Joint-coordinate gradients (joint spring-dampers, joint friction) place
  the two marker frames once and move them along the six unit motions,
  instead of reading and rotating the pose again per direction.
- The instantaneous forward-dynamics solve factors its saddle-point
  matrix once for every right side the load-dependent friction iteration
  solves.
- Measured on a 1 s pendulum at `error_tol = 1e-10` (release, best of
  interleaved runs against the previous build): load-dependent pin
  friction −25…−30 %, forward dynamics over 101 frames with it −60 % or
  more, a joint spring or constant friction about −10 %. Outputs are
  bit-identical (trajectories, statistics, reactions, statics, friction
  and contact reports, Tier B/C exports, adapter CSV).
- New benchmark: a drawer whose friction feeds itself through the bending
  moment (gain `2·μ·offset/bending_arm`) is `friction_not_converged` above
  gain 1 and settles at the closed form `μ·preload/(1 − gain)` below it
  (125 tests).

### Code review of M5 — deduplication and simplification

- Joint friction and contact dispatch per element in `applied_forces` and
  `energy`, like every other force element (no second pass over the
  force table, no `has_friction` / `has_contact` guards). Their loads now
  accumulate in element-id order with the rest, so a system with another
  element after a friction or contact element differs from before at
  rounding level only; everything else is bit-identical (Tier B/C exports,
  adapter CSV, trajectories, statistics, reactions, statics, friction and
  contact reports).
- One copy of each shared piece: the `STEP` ramp, the slip floor and the
  Stribeck parameter gate (`friction`), the point-load rule (`dynamics`),
  a marker's world rotation (`Problem`), the reported reaction convention
  (`reaction`, now also used by joint friction), the minimum-norm static
  multipliers, and the rigid-body point velocity.
- Joint friction: "no reaction known" is explicit (`Loads` with no
  multipliers) instead of a slice of the wrong length; load-independent
  friction no longer forms the joint wrench it would multiply by zero;
  the MJCF `frictionloss` rule lives in `friction`.
- Integrator: the dense fallback factors the non-symmetric friction `λ`
  block directly; the Woodbury correction is kept for the sparse LDLᵀ,
  where it is as accurate as that factorization (the docs no longer claim
  exactness for both paths).
- Validation: one pass over the force elements; two friction elements on
  one joint are the new `duplicate_friction` (was `friction_unsupported`).
- Removed the unused `contact::contact_points`; `energy()` documents the
  contact penalty energy it already counted.
- Tests: the stiction benchmark builds its slipping case instead of
  patching it through an `if let` that could silently miss; Tier C names
  its energy limit (`ENERGY_LIMIT`, `Case::energy_limit`); shared rigs and
  a shared HHT step fixture instead of copies (124 tests).

### M5-2 — contact and impact

- `ForceElement::Contact` (new `contact` module): penalty contact between
  primitives placed by markers (`ContactGeometry`: point, sphere, capsule,
  box, plane). Modelled pairs are point / sphere / capsule against each
  other and point / sphere / capsule / box against a plane; anything else
  is the new `contact_unsupported`. Mesh and B-rep contact stay with the
  consumer, which maps its geometry onto these primitives.
- Normal force (`Impact`, the Adams `IMPACT` form):
  `max(0, k·d^e + c·ḋ·STEP(d, 0, 0, d_damp, 1))` per contact point — the
  damping ramps in so first touch is continuous, and the clamp means a
  contact never pulls. `Impact::default()` is Adams' default set in SI.
  Tangential: optional `ContactFriction`, regularized Coulomb on the slip
  in the contact plane, sharing M5-1's Stribeck curve.
- Contact points per pair are fixed and stable across frames: the closest
  pair for two swept shapes, one for a sphere or point on a plane, two for
  a capsule on a plane (its end spheres), eight for a box (its corners).
  `DynamicFrame::contacts(&sys)` reports penetration, closing speed,
  normal force, slip and friction force per point (`ContactLoad`),
  including points that carry nothing.
- `energy()` counts the penalty's stored deformation
  `k·d^(e+1)/(e+1)` as elastic energy, so the audit balances through an
  impact; the damping and friction are dissipative and show up in
  `power()`.
- Contact is not exported to MJCF (MuJoCo's soft contact is a different
  model): `mjcf_unsupported`.
- Tier A: `tests/contact_benchmarks.rs` (14 tests) — Hertzian peak
  penetration, restitution, energy and impulse; the linear contact's
  `π·√(m/k)` duration; damping lowering the restitution; resting
  penetration under gravity for a sphere, a box and a capsule; two
  spheres' momentum and restitution; a sliding box's `μ·g`; crossed
  capsules; a point as a zero-radius sphere; a bouncing ball under error
  control; separation leaving the trajectory and the integrator statistics
  bit-identical; the data gates and the document form.
- Note for callers: a stiff contact sizes the step. On a bouncing ball at
  `k = 1e8` the worst energy error over three bounces is 1.3e-2 at the
  default `error_tol` (1e-6), 4.2e-4 at 1e-8 and 2.5e-5 at 1e-10 — see
  `docs/INTEGRATING.md` §5b.
- Docs: two stray table rows that slipped into the top of `ROADMAP.md`
  with the M5-1 commit are removed.

### M5-1 — joint friction

- `ForceElement::JointFriction` on revolute / prismatic / cylindrical /
  spherical joints (`friction` module): Adams-style **load-dependent**
  friction `mu(slip) * N`, where the friction load `N` is the joint's own
  reaction through the bearing geometry — radial force at the pin radius,
  axial force at the thrust-face radius, bending moment over the bearing
  spacing, moment about a sliding axis at its radius, plus a preload. A
  zero arm switches its term off, `reaction_force: false` switches the
  reaction force off (Adams' "input forces to friction"), and with all of
  them off the friction is the constant `mu(slip) * preload`. A
  cylindrical joint shares one friction cone between sliding and turning;
  a spherical joint's couple follows the relative angular velocity.
- Coefficient: the regularized Stribeck curve (`mu_static`, `mu_dynamic`,
  `stiction_velocity`, `friction_velocity`) — a smooth ramp to the static
  coefficient, the `STEP` fall to the dynamic one, constant beyond.
- The equations of motion are now `Q(q, v, lambda)`: the integrator's
  iteration matrix carries the `dr/dlambda` block (differences over the
  rubbing joints' rows, applied as an exact low-rank correction of the
  symmetric saddle factorization) and the instantaneous solves iterate to
  the fixed point of the multipliers (`friction_not_converged` when they
  do not settle). On a rubbing pendulum the block costs 4.4 Newton
  iterations per step against 2.99 frictionless, and 12 matrix rebuilds
  against 49 without it.
- `static_equilibrium` holds mechanisms with stiction: at rest the slip
  measure is the displacement from the pose the solve started at,
  saturating at `max_stiction_deformation` (`0` leaves friction out of
  statics). `StaticEquilibrium::friction` and `DynamicFrame::friction`
  report each element's friction load, slip, coefficient and friction
  force / torque (`FrictionLoad`).
- New codes: `friction_unsupported` (a joint kind without a friction
  model, or two elements on one joint), `friction_not_converged`.
- MJCF export carries load-independent friction as a joint's
  `frictionloss`; load-dependent friction is `mjcf_unsupported`. New Tier
  C case `rubbing_pendulum` (limited by the differing regularizations, not
  by integration error — `tests/tier_c/README.md`); the Tier C energy
  limit is now per case.
- Tier A: `tests/friction_benchmarks.rs` (12 tests: closed-form
  benchmarks, the data gates, the document form).
  Systems without friction elements are bit-identical to before.

### Code review — deduplication and simplification

- API: `write_mjcf(sys)` takes no options (`MjcfOptions` removed; the
  timestep 0.1 ms and RK4 were its only settings). `DEFAULT_ERROR_TOL` is
  re-exported next to `DEFAULT_ALPHA`.
- One copy of each solver helper (pose retraction, driver levels,
  acceleration right side, tangent-vector conversions, max norm, dense
  saddle assembly); one frame builder and one saddle solve in dynamics;
  the integrator's Newton loop reuses the residual a fresh matrix was
  built at; a dead loop in the sparse ordering removed; reactions resolve
  each owner's markers once.
- Fix: a fixed-step simulation no longer keeps the halved step after a
  Newton failure (the no-growth-after-reject rule now applies to error
  control only).
- Tests: shared builders in `tests/common`, duplicate checks of the same
  system merged, calibration prints and stale tests removed (93 tests).
- Outputs bit-identical to before (Tier B/C trajectories, integrator
  statistics, reactions, statics, diagnostics, MJCF / asmt / CSV exports).

### Tier C — MuJoCo cross-check

- `mjcf` module: `write_mjcf(sys)` (RK4 at 0.1 ms) — tree mechanisms
  (hinge / slide / ball / hinge+slide / nested welds, free bodies as
  freejoints with their initial velocity in a keyframe), revolute /
  spherical loop closures as `connect` equalities, gravity, spring-dampers
  as spatial tendons, joint spring-dampers as joint stiffness / damping /
  springref; contacts off, energy on. New code `mjcf_unsupported`.
- `tests/tier_c/`: five cases (double pendulum, spatial ball+hinge chain,
  free tumbler about its intermediate axis, sprung cart-pendulum with a
  tendon spring, four-bar closed by a connect equality), the MuJoCo runner
  (`run_mujoco.py`, Python via uv), committed references from MuJoCo 4.0.1
  (RK4, 0.1 ms); `tests/tier_c.rs`: worst ≤ 2.5e-6 m, ≤ 8.9e-5 rad (the
  slender spatial link about its own axis), energy ≤ 1.4e-6 J, the
  remaining difference being this crate's integration error at a 1e-10
  tolerance (MuJoCo's RK4 holds energy to 1e-14).
- Fix found on the way: the Newton targets now follow the error tolerance
  (velocity corrections below `1e-4·tol/h`, constraint residuals below
  `1e-2·tol`, never below the index-3 rounding floor, accepted when
  stalled there). The fixed 1e-9 target let corrector error accumulate
  over the many steps of a tight tolerance: at 1e-10 the double
  pendulum's energy drift falls 3.2e-6 → 2.5e-7 J, the tumbler's 3.1e-7 →
  4.8e-8 J. Default-tolerance runs are unchanged (same steps).

### M4 card 2 — integrator's guide and sample adapter (M4 complete)

- `docs/INTEGRATING.md`: the contract an adapter writes against — scope,
  units and frames, marker placement (`local = R_bodyᵀ·(world − t_body)`),
  a CAD-mate → `JointKind` table, drivers / couplers / forces, studies,
  result tables and the reaction convention, redundancy, the error-code
  catalogue, determinism and serialization, an adapter checklist, API
  stability.
- `examples/adapter.rs`: a neutral CAD-style model (mm, kg·mm², world-frame
  mates, rpm motors) → `System` with an id lookup, run as a kinematic study
  with reactions, printed as CSV; `tests/adapter.rs` runs it and checks the
  stroke against `r·cos θ + √(l² − r²·sin²θ)`, the three redundant
  equations and the reaction rows.

### M4 card 1 — study API and result tables

- `study` module: `Study { name, analysis, output, measures, reactions }`
  as serde data — `Analysis::Kinematic` (sweep; with `reactions`, the
  inverse-dynamics loads and motor efforts per frame), `Dynamic {
  integrator }` (HHT-α; `Integrator` is the serializable face of
  `HhtSettings`, every field defaulted), `Static` (quasi-static
  equilibrium at every output time, seeded from the previous);
  `TimeGrid::{Uniform, Times}`; `MeasureRequest::{Point, Marker, Relative,
  JointCoordinate}` with labels. `run_study(sys, study)` → `StudyResult`
  (per frame: body poses / velocities / accelerations, `ReactionResult`s
  with effort and uniqueness, measure values, energy, momentum; redundant
  equations; integrator stats). `StudyResult::to_csv`: one wide table.
  New code `bad_study`.
- serde on `Twist`, `EquationOwner`/`EquationRef`, the measure motions,
  `Energy`, `Momentum`, `IntegrationStats`.
- Tests (`tests/study.rs`): the study JSON form pinned as a contract and
  round-tripped (sparse documents fill defaults); kinematic study efforts =
  inverse dynamics; dynamic study ≡ `simulate`, JSON round trip of the
  results, CSV shape and columns; quasi-static holding torque
  `m·g·l·sin θ(t)`; refused studies. (`serde_json`'s `float_roundtrip`
  feature for exact float round trips in the tests.)

### Performance — sparse dynamics and kinematics

`examples/scaling.rs` (N-link pendulum chain under gravity, one simulated
second, default settings): 40 bodies 88 s → 0.7 s; 100 bodies ≈ 2.3 s,
200 bodies ≈ 6 s; dynamic IC at 200 bodies 5.1 s → 9 ms. Step counts and
energy drift are unchanged (the arithmetic of every step is the same up to
the linear solver).

- Owner-local constraint Jacobian (`Problem::jacobian_sparse`): each joint /
  coupler / driver is differentiated along its own bodies only — O(rows)
  jets instead of O(rows × coordinates), entry-for-entry equal to the old
  assembly (unit test).
- Coloured forward differences for the HHT iteration matrix: a distance-2
  colouring of the body coupling graph (joints, couplers, drivers, force
  elements) perturbs non-interfering bodies together — three colours for
  a chain of any length; bit-for-bit equal to column-by-column differences
  (unit test).
- `sparse` module: sparse LDLᵀ (Davis' LDL: elimination tree, up-looking
  numeric factorization) of the saddle-point systems `[A Jᵀ; J 0]` with a
  constrained minimum-degree ordering (a constraint row only after the
  bodies it touches), linear fill for chains and trees (regression test);
  redundant rows are removed on the spot (multiplier 0, the Adams /
  OndselSolver convention; the dense fallback keeps the minimum-norm
  split); iterative refinement against the unshifted matrix; whatever it
  cannot settle (conflicts, unresisted loads, an indefinite iteration
  matrix) falls back to the dense rank-revealing QR, which still names the
  offending equations. Used by forward dynamics, the velocity IC, output
  projection, the integrator, the kinematic velocity / acceleration levels
  (minimum-norm solves with `A = I`) and a new sparse minimum-norm position
  Newton (backtracking; the `gcs` dense Newton remains the fallback).
- Still dense: `diagnose`, `static_equilibrium`, `reactions` (null-space
  analysis) — one-off analyses, not per-step work.

### M3 card 2 — joint spring-dampers, bushings (M3 complete)

- `ForceElement::JointSpringDamper` on a joint coordinate (rotation or
  translation; Inventor joint spring / SolidWorks hinge torsion spring):
  `−k·(q − q₀) − c·q̇ + preload` applied through the coordinate's exact
  tangent gradient (jets), rotation unwrapped across turns — winds any
  number of revolutions. Inactive while its joint is suppressed.
- `ForceElement::Bushing` (Adams BUSHING): diagonal translational and
  torsional stiffness / damping in marker I's axes on the displacement and
  rotation vector of J relative to I (rate as seen from I); reaction on I
  at the same point. Small-deflection element, exact about one I axis.
- `energy` carries both potentials; `static_equilibrium` re-anchors the
  angle unwrapping after every Newton step (a spring may wind past half a
  turn on the way) and allows 200 iterations.
- Tier A: damped torsional pendulum on a hinge spring (≤ 1e-5 of θ₀);
  static winding to 6π + 0.5 rad and a dynamic 2.5-turn winding (peak
  1e-5, energy 1e-5); prismatic joint spring ≡ line spring-damper (1e-10);
  bushing static deflection `d_y = −mg/k_y`, `θ_z = T/k_tz` (1e-12);
  bushing translational / torsional vibration at `√(k/m)` / `√(k_t/I)`
  (1e-7) with energy conserved to 1e-14; validation and serde.

### M3 card 1 — function forces, follower loads, preload, work audit

- `force::Function { argument, curve }`: any `DriverProfile` as a curve
  of `Argument::Time`, `JointCoordinate` / `JointRate` (rotation unwrapped
  across turns), `Distance` / `DistanceRate` between markers
  (constructors `constant`, `linear`, `of_time`) — the SolidWorks Motion
  force-function / Adams function-expression subset CAD users reach for.
- New elements: `Force` (action-only, unit direction in a reference
  marker's frame or the world — a reference on the loaded body is a
  follower force), `Torque` (same for moments), `LineForce` (action-
  reaction along the marker line, Adams translational SFORCE).
  `SpringDamper::preload` (Adams convention, pushes apart; serde-defaulted)
  with its potential in `energy`. `ForceElement::name` / `check` /
  `measured_joint`; validation of curves, directions and measured joints
  (new code `bad_force_element`).
- `power(sys, time, state, velocity)`: `Σ Q·v` of all applied loads — the
  work-energy audit.
- Tier A (`tests/force_benchmarks.rs`): forced damped oscillation at
  Ω/ω = 0.5 / 1 / 2 against the steady-state amplitude and phase
  (≤ 4e-5 of X at resonance); follower vs world-fixed push
  (sin θ vs tan θ equilibria, 1e-10); torque linear in the hinge angle =
  torsional pendulum ω = √(k/I_o); line forces of distance and rate
  reproduce the preloaded spring-damper to 1e-12; preloaded static
  extension `l₀ + (mg + P)/k` and energy conservation; work-energy theorem
  with shaker + rate-dependent drag, error second order in h (1.4e-6 →
  3.6e-7 J of 2.2 J); validation codes and serde round trip.

### M2 card 4 — variable step, momentum audit (M2 complete)

- **Fix: HHT now in the Arnold–Brüls generalized-α form** — the equations
  of motion hold at `t + h` with the true accelerations, an auxiliary
  acceleration carries the α weighting into Newmark. The classical
  recursion (card 2) drops to first order with the configuration-dependent
  world inertia `R·I·Rᵀ`: a free tumbling body at α = −0.3 lost 6.8 % of
  its angular momentum in 20 s; now 7.3e-4, second order like α = 0.
  Results at α = 0 are unchanged.
- Variable step (`HhtSettings::error_tol`, default `Some(1e-6)` m/rad ≈
  Adams `ERROR = 1e-3` mm; `HhtSettings::fixed(α, h)` for fixed steps):
  Zienkiewicz–Xie estimate on the true accelerations, `0.9·r^(−1/3)` with
  hysteresis, no growth after a rejection, steps spread evenly to each
  output time (a sliver step re-excites the index-3 λ oscillation: 16 % →
  0 % rejections on the chain audit). `min_step` / `max_step` bounds;
  `DEFAULT_ERROR_TOL`. Iteration matrix reused across step changes (its
  scaled constraint blocks are h-independent); Newton tolerance 1e-9 and
  five stale iterations before a rebuild (four-bar: 31k → 12k residual
  evaluations, results unchanged).
- Tier A: free fall grows the step (exact, < 30 steps); global error
  ∝ tol^(2/3) on the pendulum (observed order 0.64 / 0.65); a stiff
  critically damped spring (k = 4e4) resolved in 292 steps; **unloaded
  momentum drift audit** — free body tumbling about its intermediate axis
  (20 s) and a spinning two-body spherical chain (10 s): angular momentum
  drift second order in h (5.2e-4 → 1.3e-4), chain 2.1e-5 at α = −0.3.
  Documented: α = 0 is only weakly stable on index-3 constraint modes.

### M2 card 3 — joint reactions (λ recovery) + Tier B reactions

- `reaction` module: `reactions(sys, time, state, multipliers)` and
  `DynamicFrame::reactions` / `StaticEquilibrium::reactions` — per joint
  and driver the force on marker I's body and the torque about marker I's
  origin (world frame, the OndselSolver / Adams convention), the J side,
  the driver `effort` along its coordinate, and the statically
  `indeterminate` wrench directions under redundancy (image of the null
  space of `Jᵀ`; `is_unique`, `determinate_part`).
- `.asmt` export now writes constant gravity (force elements still
  refused).
- Tier B: the pipeline reads OndselSolver's joint/motion reaction series
  (`FXonI … TZonI`); two gravity cases (`gravity_rsur`,
  `gravity_nested_chain`); `tier_b_reactions_match_ondsel` compares inverse
  dynamics on every frame of all seven cases — worst 1.4e-10 N / 1.7e-11
  N·m (peak 40 N), redundant crank-sliders on their determinate part.
  The earlier references' part series reproduced byte for byte.
- Tier A: pendulum hinge load `m·(a_com − g)`, motor effort = inverse
  dynamics torque, static hinge load = weight + push, coaxial double hinge
  (indeterminate split, exact total), planar four-bar (in-plane loads
  determinate, out-of-plane split flagged).

### M2 card 2 — index-3 HHT-α integrator

- `integrate` module: `simulate(sys, times, &HhtSettings)` — dynamic IC at
  the first output time, then index-3 HHT-α steps (`β = (1−α)²/4`,
  `γ = ½ − α`, default α = −0.3 = `DEFAULT_ALPHA`) landing on every output
  time. Lie-group rotation increment `R ← exp(Δθ)·R`; constraint rows
  scaled by `1/(β·h²)`; iteration matrix `[∂r/∂a (1+α)Jᵀ; J 0]` by forward
  differences, reused across steps (modified Newton) and rebuilt when
  convergence slows; a failed step is halved (down to `step/1024`).
  Output frames are projected (velocity onto `J·v = ṡ`, then acceleration
  and λ on the acceleration level); the integrator state is untouched.
  `IntegrationStats` counts steps, rejections, Newton iterations and
  matrix builds. New codes `bad_integrator_settings`, `integration_failed`.
- Tier A time benchmarks: free fall with spin exact at any α (1e-10);
  θ₀ = 0.5 rad pendulum period against the elliptic-integral period
  (1.3e-6 at α = 0, 1.9e-6 at α = −0.3) with energy error 2e-8 / 1e-7 of
  m·g·l over 6 s; small-angle period 2π·√(I_o/mgl); spring-mass
  ω = √(k/m) (6e-6) and trajectory; damped oscillator ζ = 0.1 / 1 / 2.5
  against the closed forms (≤ 1e-6 of A); a four-bar of 3D revolutes
  (three redundant equations) stays closed to 1e-9 on positions and
  projected velocities, with energy error bounded and second order in h
  (3.2e-4 → 8.0e-5 J of 1.95 J); driven pendulum holds its driver and its
  λ is the inverse-dynamics torque; bitwise determinism.

### M2 card 1 — equations of motion, dynamic IC, static equilibrium

- Integrator route decided at the M2 review: index-3 HHT-α (Adams HHT;
  default α = −0.3, variable step), no Baumgarte; rotations advance by a
  Lie-group increment; output frames project velocity/acceleration/λ onto
  the constraint levels (integrator state untouched).
- `Body::velocity` / `Body::angular_velocity`: authored initial velocities
  (world frame, body origin — Adams PART `VX…WZ`), serde-defaulted and
  omitted when zero; a merged group takes its root's.
- `dynamics` module: `mass_matrix` (6×6 about the body origin with the
  center-of-mass offset, world inertia `R·I·Rᵀ`) and the velocity-quadratic
  term; generalized forces from gravity, `SpringDamper` (zero-length
  springs isotropic), `AppliedForce`, `AppliedTorque`;
  `forward_dynamics` (saddle-point solve `[M Jᵀ; J 0]` through the
  rank-revealing factorization — redundant equations listed, minimum-norm
  multipliers; a fully driven mechanism gives inverse-dynamics efforts);
  `velocity_ic` (kinetic-energy-norm projection of authored velocities);
  `dynamic_ic`; `static_equilibrium` (Newton on `Q = Jᵀλ, Φ = 0`, tangent
  stiffness by central differences, line search; driver multipliers are
  holding efforts); `energy` / `momentum` audits.
- New codes `dynamics_singular`, `static_not_converged`,
  `degenerate_force`.
- Tests (`tests/dynamics_benchmarks.rs`, Tier A): free tumbling body (com
  at g, Euler equations), pendulum θ̈ = −(mgl/I_o)·sin θ at five states,
  velocity IC keeps hinge-axis momentum, redundant coaxial hinge, driven
  pendulum = inverse dynamics (motor torque), spring-mass-damper, energy
  and momentum audit, static spring extension mg/k, side-loaded pendulum
  tan θ = F·L/(m·g·l), driver holding torque, failure codes; unit tests
  for the mass matrix (energy, SPD), the bias (momentum rate) and the
  hinge multipliers (= hinge load).

### M1.5 CAD-grade kinematics

- Joint primitives `InLine`, `InPlane`, `Orientation`, `ParallelAxes`,
  `Perpendicular` (Adams JPRIM; CAD mates map one to one), exported to the
  matching OndselSolver joints.
- Couplers (`coupler` module, `System::couplers`, serde-defaulted for old
  documents): `Σ cᵢ·Δqᵢ = 0` over joint coordinates, with `gear`,
  `rack_pinion` and `screw` constructors; new code `bad_coupler`.
  `KinematicState` tracks rotation coordinates unwrapped across turns
  (`joint_angle`). Couplers are refused by the `.asmt` export.
- Measures (`measure` module): `KinematicFrame::point`, `marker`,
  `relative` (Adams-style, expressed in the reference marker) and
  `joint_coordinate` (value, rate, acceleration).
- Rigid-group merging (`merge` module): `merge_fixed_groups` collapses
  welded bodies (combined mass properties, weld-implied placement), checks
  weld loops and multiply-grounded groups (new code `inconsistent_weld`);
  `MergedSystem::expand` maps frames back.
- Tests: decomposed crank-slider ≡ lower pairs; gear pair over six motor
  turns, rack and pinion, screw; measures against closed forms; merged
  nested chain against OndselSolver; two primitive Tier B cases
  (`primitive_crank_slider`, `primitive_rsur`) against OndselSolver.

### Tier B references — green

- `tests/tier_b/*.json`: reference trajectories from OndselSolver
  `09d6175` (release build) for the three cases; `tier_b_matches_ondsel`
  is live. Worst deviation 3.8e-10 (spatial RSUR angular acceleration),
  everything else ≤ 5e-11; limits keep ≥ 25× headroom.
- `write_asmt`: the rotation motion of a joint driven in both rotation and
  translation gets its own alias I marker — OndselSolver lets two motions
  sharing an I marker overwrite each other.
- Reference runner: reads the `.asmt` itself (`assemblyFromFile` pops the
  header inside an `assert()`, which a release build drops).

### Tier B pipeline

- `asmt` module: `write_asmt` exports a system to OndselSolver's `.asmt`
  (the FreeCAD Assembly solver format): parts, grounding fixed joints, the
  seven lower pairs, constant-rate and harmonic motions. New code
  `asmt_unsupported`.
- `tests/tier_b/`: three cases Tier A does not cover (offset crank-slider,
  spatial RSUR with spherical + universal joints, a nested chain with two
  drivers on a cylindrical joint and a prismatic joint in a rotating frame),
  the reference runner source, and `examples/tier_b.rs` (export / convert
  OndselSolver's time series to JSON). The comparison test is ignored until
  the reference JSON is generated.

### Second slice: velocity / acceleration levels, redundancy, sweep

- Velocity and acceleration levels: `solve_frame` (one instant, all three
  levels) and `kinematic_sweep` (a time grid, each instant seeded from the
  previous one by a second-order predictor). Velocities are world-frame
  `Twist`s (linear rate of the body-frame origin + angular rate).
- Analytic Jacobian and `γ`: the joint residuals are written once over
  second-order jets (`jet.rs`); position residual, Jacobian column and
  velocity-quadratic term come from the same code.
- Redundancy diagnosis: a dense rank-revealing QR (`linalg.rs`);
  `diagnose` reports DOF, mobility, redundant and conflicting equations;
  the linear levels skip redundant rows; a failed position IC names the
  conflicting equations.
- Driver profiles (`driver.rs`, split out of `joint.rs` and re-exported
  there): `Harmonic`, `Step5`, `Spline` (clamped cubic) next to `Constant`
  and `Keyframes`, all with exact first/second derivatives
  (`Driver::sample`).
- `position_ic_from`: seeded position IC.
- New codes: `duplicate_driver`, `bad_driver_profile`, `state_mismatch`,
  `underdetermined_motion`, `kinematic_singular`, `bad_time_grid`.
- Tier A benchmarks (`tests/kinematics_benchmarks.rs`): crank-slider over
  three revolutions and four-bar (Freudenstein) over two, position /
  velocity / acceleration against closed forms; both carry three redundant
  equations; undriven and over-driven four-bars report as data.

### Fixes

- A rotation driver past ±π never converged (the residual compared an
  `atan2` angle with the unbounded prescribed one); the residual is now
  wrapped, so motors may run any number of revolutions.
- Validation accepted planar translation and universal rotation drivers
  that the solver silently ignored (a zero equation); they are rejected
  now (`slot_unsupported`), and planar rotation is actually solved.
- **Breaking (format):** `DriverProfile::Keyframes(Vec<_>)` becomes
  `Keyframes { points }` — serde cannot serialize an internally tagged
  newtype variant holding a sequence, so the old form never round-tripped.
- A joint slot carrying two drivers is rejected (`duplicate_driver`), as
  the field docs always said.

### First slice

- `kinematics` module: the flat per-body pose state (translation +
  quaternion), the joint constraint residuals for all seven joint kinds
  (revolute / prismatic / cylindrical / spherical / planar / universal /
  fixed), the driver equations, and the position initial condition as a
  damped Newton-Raphson solve on `gcs::numerics::newton_solve`.

## 0.1.0 (2026-11-14)

- Extracted from a CAD kernel repository into a standalone library
  (same shape as `gcs`): own repository, own license, `[workspace]`
  root, consumed as a git dependency.
- M0 data model: `Body` / `Marker` / `Joint` / `Driver` / `ForceElement` /
  `System` with deterministic `BTreeMap` tables and `{code,detail,hint}`
  validation gates; serde golden round-trip tests.
- Dependency on `gcs` declared for the M1 position-level solver.
