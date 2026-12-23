# multibody — roadmap

The milestone plan for the standalone multibody-dynamics library, kept
since the crate became an independent library (2026-11-14).

## 0. One line

**A standalone crate: maximal-coordinate multibody dynamics — rigid bodies
(mass / inertia / frame) + joints + drivers + force elements in, per-time
state trajectories and joint reactions out. Position-level solving runs on
the Newton core of `gcs`, the standalone geometric constraint solver
(<https://github.com/cad-rs/gcs>); velocity/acceleration levels and time
integration are homegrown (index-3 HHT-α). Constraint solving — placing
parts by mates, dragging, kinematic ranges — is `gcs`'s, not this
crate's (§1).** Kernel-neutral: any CAD kernel
or application can drive it; adapters live with the consumer. The benchmark tier is SolidWorks Motion
(Adams kernel, the Inventor Dynamic Simulation lineage); like `gcs`:
pure math, zero OCCT dependency, consumes numbers not B-rep, deterministic
output.

## 1. Shape and boundaries

| Dimension | Decision |
|---|---|
| Dependencies | glam / serde / thiserror / **gcs** (position-level IC). Zero OCCT, zero CAD kernel / B-rep |
| Input | Numbers and frames: bodies (mass, com, inertia about com), markers, joints, driver curves, force parameters. Mass properties arrive as numbers (whatever mass-property tool the consumer uses, converted to SI by the caller) |
| Output | Per-time state (per-body position/pose/velocity/acceleration) + **joint reactions (λ)** + energy/momentum audit |
| Determinism | Entities numbered by stable key order (OndselSolver's lesson: name-dictionary order → reproducible equation numbering); no parallelism; same input → same output |
| Errors | `{code, detail, hint}` data, never a panic at the boundary |
| Constraint solving | **`gcs`'s** (its `rigid3d` family: mates, distance/angle/concentric/point-on-plane, joints, drives, gears, kinematic limits, drag). This crate adds the time domain on top — velocity and acceleration levels, reactions, forces, contact, integration — and **no constraint types of its own** beyond the joint set it simulates (see "No second constraint solver" below) |
| Consumers | **Kernel-neutral library.** Any CAD kernel or application may use it; every adapter (assembly → `System` conversion, mate mapping, units, result presentation) is the consumer's and lives in the consumer's code. This crate ships no kernel-specific code and no kernel dependency |
| File discipline | single file < 2000 lines; English comments; `cargo check -p multibody` after each edit |

**No kernel in the dependency graph**: the crate depends on math crates and
`gcs` only; it never depends on a CAD kernel, B-rep or document model,
and no kernel is assumed by its API.

**No second constraint solver** (decided 2026-12-07): constraint solving
lives in `gcs`, and this crate does not duplicate it. The boundary:
- `gcs` handles position-level geometry: placing parts by mates
  (distance, angle, parallel, concentric, point on plane, face mates),
  dragging and driving an assembly, and holding a joint coordinate inside
  a kinematic range.
- This crate handles the time domain: it takes an assembled pose and the
  joints between markers and adds velocity and acceleration levels,
  reactions, forces, contact and integration.

New features are checked against that line:
- **No new constraint types.** A mate with no joint here (a point-point
  distance, say) is either mapped by the consumer's adapter onto the
  joint set, or it stays a placement constraint solved by `gcs`. The
  distance-between-points primitive once listed for later is dropped for
  that reason.
- **A dynamic effect of a geometric idea is a force element, not a
  constraint.** A joint's end stops in a dynamic run are an impact force
  on the joint coordinate (Adams `BISTOP`), not a kinematic limit.
- **Curves stay in `gcs`.** Cam contact is a force-based contact on
  `gcs`'s sketch curves (`ContactGeometry::Profile`): this crate adds the
  contact geometry, not a curve vocabulary or a curve constraint.

The joint equations this crate already carries (M1/M1.5) overlap
`gcs`'s at the position level. They stay, because the time domain
needs what `gcs` does not have: velocity- and acceleration-level
terms, second derivatives and reactions. Merging the position level is
possible but would first have to align the conventions: `gcs`
measures joint angles in (−π, π] while this crate unwraps them across
turns, and the two frame orders differ. It is not planned.

## 2. Benchmark definition: what counts as "commercial grade"

Benchmark: SolidWorks Motion (SIMULIA/Adams kernel), Inventor Dynamic
Simulation (same Adams lineage). Capability → milestone mapping:

| Commercial capability | Milestone | Note |
|---|---|---|
| Joint set (revolute/prismatic/cylindrical/spherical/planar/universal + fixed) | M0/M1 | The lower pairs every CAD mate set maps onto |
| Closed-loop assembly simulation (no user break) | M1 | The natural advantage of maximal coordinates |
| Drivers (displacement/velocity/acceleration curves, constant/piecewise-linear/function) | M1 | `MotorProfile` semantics folded in |
| Kinematic output: position/velocity/acceleration | M1 | = OndselSolver's `runKINEMATIC` tier |
| Gravity / spring / damper / applied force-torque | M3 | |
| Joint efforts (a torque or force along a joint by a function, on both of its bodies) | after M5 **done** | Inventor's joint torque, SolidWorks Motion's action-and-reaction torque, Adams' `SFORCE` across a joint, Creo's force motor: a motor's torque–speed curve as a function of the joint rate (`JointEffort`); Tier C against MuJoCo's affine actuator |
| **Dynamic simulation + time integration** (index-3 HHT-α, variable step, error control; Dormand–Prince 5(4) for smooth non-stiff motion) | M2, 0.11.0 | Adams HHT tier; Dormand–Prince for Adams' non-stiff `RKF45` / `ABAM` |
| **Joint reactions** (bearing loads — the commercial headline feature) | M2 | λ recovery |
| Result trajectories / energy / momentum audit | M2 | |
| Joint friction | M5-1 **done** | Commercial staple but mathematically dirty (Stribeck); load-dependent, so after reactions |
| Contact/impact | M5-2 **done**, M5-3 cross-check **done** | Penalty contact on primitives (kernel-neutral); B-rep contact and mesh files are the consumer's |
| Mesh contact | convex polyhedra and closed meshes after M5 **done** | A mesh is numbers, so it is in scope (decided 2026-12-22): its convex hull against every geometry but a cam profile, as MuJoCo's and Simscape Multibody's mesh contact; a closed mesh, convex or not, through its vertices pressed out of the other side (RecurDyn's node contact, MotionSolve's node mode) under a pressure law over each vertex's area, two meshes both ways. Not mesh-to-mesh intersection (Adams' faceted RAPID engine, MotionSolve's mesh-to-mesh): its patches come and go, and contact points here keep their slots. Tier C against Chrono's triangle meshes |
| Cam contact | after M5 **done** | A closed outline of `gcs` sketch curves (lines, arcs, ellipse arcs, splines, offsets; a circle, an ellipse or a closed spline alone) against knife-edge, roller (a ball or a cylinder) and flat-faced followers, and against another such outline in a parallel plane (Inventor's 2D contact, SolidWorks Motion's and Adams' curve-to-curve contact: Geneva wheels, ratchets, gear teeth): a force contact, per-feature regions, no curve constraint (Adams' `CVCV` / `PTCV` are constraints, which stay `gcs`'s); the general curves through gcs's public curve API; Tier C against Chrono's 2D paths |
| Measures for functions, sensors and outputs (displacement, velocity, angle and angular velocity of one marker relative to another, along its axes) | after M5 **done** | Adams `DX`/`VX`/`AX`/`WX` (I, J, J), SolidWorks Motion's expressions over them: what a force function is of, a sensor watches and a linear plant outputs; `measure` evaluates one at a frame |
| Sensors (stop a run when a measure crosses a value) | after M5 **done** | Adams `SENSOR`, SolidWorks Motion / Inventor sensors: a force function's `Argument` against a threshold, located in the dynamic step control and in the kinematic and static sweeps |
| Joint limits (end stops) | after M5 **done** | Adams `BISTOP`: the `IMPACT` law on a joint coordinate's overshoot, a force element (`JointLimit`); kinematic ranges are `gcs`'s. Tier C against MuJoCo's joint range and Chrono's lock-joint limit |
| Modal analysis (natural frequencies, damping, mode shapes) | after M5 **done** | Adams/Linear `LINEAR/EIGENSOL`: the motion linearized about a static equilibrium in the joints' null space, constraint forces as geometric stiffness, eigenvalues by Francis QR; in motion too (rotor whirl, Campbell diagram), in the world frame or one turning with a body; the energy distribution (`KINETIC` / `STRAIN` / `DISSIPAT`: per body, per load, strain along the coasting motion), in a modal study too; Tier C against MuJoCo |
| Linear plant (state-space A, B, C, D; frequency response) | after M5 **done** | Adams/Linear `STATEMAT` for control design: joint efforts, forces and torques in, force-function measures out, about a static equilibrium or a steady motion; `C(iωI − A)⁻¹B` for Bode plots (Adams/Vibration); written as a MATLAB / Octave script (`STATEMAT`, `FORMAT=MATLAB`); modal truncation to the lowest undamped modes with a static correction (Nastran's residual vectors, MATLAB's modal truncation); Tier C against MuJoCo, the scripts run in GNU Octave |
| Forced and random vibration (forced response, spectral densities, RMS, white-noise covariance) | after M5 **done** | Adams/Vibration on a linear plant: `G(iω)·u`, `G·S_u·Gᴴ` with cross spectra, a band's covariance and RMS, and the white-noise covariance exactly (Lyapunov, Smith's doubling); white noise or a spectrum as a linear plant study's random inputs; Tier C against Octave's `covar` (SLICOT) |
| Flexible bodies / control co-simulation | excluded | Different order of magnitude |

**Red line**: no M5 field is pre-seeded in M0–M4 models.

## 3. Architecture: maximal coordinates + constrained DAE

Three schools: maximal coordinates (6 DOF per body, joints as Lagrange
multiplier constraints, DAE index 3 — Adams/OndselSolver), minimal
coordinates / joint space (Featherstone spatial algebra — RecurDyn/game
engines), hybrid. **Maximal coordinates chosen**, because:

1. Closed loops are free — real CAD assemblies almost always have loops;
   minimal coordinates need constraint cutting.
2. Isomorphic to `gcs::rigid3d` (6N unknowns + constraint residuals /
   Jacobians) — the position-level IC reuses the existing solver; M1's
   foundation is ready.
3. OndselSolver uses the same route and its position level is proven
   commercially usable.

Costs (recorded honestly): constraint drift needs stabilization; the
Jacobian was dense (slow past ~100 bodies) — the post-M2 performance
channel (**done**, after M3) made the per-step work sparse: owner-local
Jacobian, coloured differences for the iteration matrix, a sparse LDLᵀ of
the saddle-point systems with a constrained minimum-degree ordering (dense
rank-revealing QR as the diagnosing fallback). A 100-body chain simulates
one second in ≈ 2.3 s, 200 bodies in ≈ 6 s (`examples/scaling.rs`).
A same-machine benchmark against MuJoCo and Chrono followed after 0.18.0
(`docs/PERFORMANCE.md`, `examples/bench.rs`). It covers the cost of
reaching an accuracy, chains to 200 links, and one call each as an agent
makes it, with this crate and MuJoCo pinned to the performance cores (a hybrid
processor's efficient ones ran the same runs two to three times slower).
It found the constraint Jacobian rebuilt twelve times over per joint in
every Newton iteration, and subnormal arithmetic on the efficient cores;
both fixed, a large chain now simulates in about half the time (200
links: 7.5 s for one second at tol 1e-8, 2.4 s at 1e-6).
Static equilibrium followed in 0.9.0: the tangent stiffness by the same
coloured differences, the Newton step on the sparse factorization of the
augmented Lagrangian `[K + ρ·JᵀJ  Jᵀ; J  0]` (a jointed part has no
stiffness of its own along its joint, so `K` alone does not factor). The
100-body chain's equilibrium takes ≈ 0.15 s, 200 bodies ≈ 0.4 s (dense, it
took 18 s at 100 bodies and grew as the cube). Modal analysis followed:
its stiffness and damping by Ridders differences over every coordinate, a
colour group at a time, reduced to the null-space basis afterwards. The
chain's modes take ≈ 0.3 s at 100 bodies and ≈ 1.9 s at 200 (were 0.9 s
and 9 s). In 0.10.0 the null-space basis came from the sparse
factorization too (Gram–Schmidt on the projected coordinate directions,
freest first), in place of a dense QR of `J`: ≈ 0.18 s and 0.87 s. The
eigenproblem stays dense (O(d³) in the degrees of freedom). In 0.9.1 the reactions and
`diagnose` skipped their dense rank-revealing QR wherever the sparse
factorization finds the rows independent (a 200-body chain's reactions
0.5 s → 2 ms a frame, its diagnosis 8.9 s → 2 ms); a redundant mechanism
still goes through it, to name its redundant rows and the indeterminate
directions. The linearization in motion came last (0.11.0). A
motion's accelerations couple every body through the constraints, so
they cannot be differenced by colour groups. The equations of motion's
residual can, with the accelerations held: its derivatives are coloured,
and the accelerations' change is solved from the forward dynamics' saddle
matrix (implicit differentiation). The 100-body chain's modes in motion
take ≈ 0.54 s a frame (were 8.5 s). The modal energy distribution went
the same way: one coloured pass over every load at once (each force
element applied alone to one scratch vector), then quadratic forms per
mode. A 200-body chain with a spring-damper on every joint takes ≈ 1.4 s
(was 41 s). In 0.12.0 the mode shapes came from inverse iteration on the
first-order matrix's Hessenberg form (O(d²) a mode) in place of a fresh
complex LU of the d × d pencil for each (O(d³) a mode): all the modes of
400 degrees of freedom take ≈ 4.4 s (were 17 s). The eigenvalue QR itself
is what is left, O(d³). The lowest few modes alone skip it: shift-invert
Arnoldi on the first-order matrix from just below zero
(`Linearization::lowest_modes`, a study's `lowest`). The lowest 10 of 200
degrees of freedom take ≈ 40 ms (all of them ≈ 0.34 s), and agree with
all of them to 5e-11. In 0.13.0 the linearization's dense reductions
(`NᵀMN`, `NᵀKN`, `NᵀCN` and the basis's Gram–Schmidt, `O(n·d²)` inner
products) were summed in four lanes, which lets them vectorize, and the
mass was reduced symmetrically. A 400-body chain's linearization takes
≈ 0.9 s (was 1.4 s). What is left there is the dense basis itself.
A linear plant of a large model can be kept to its lowest modes
(`Plant::truncated`): shift-invert Lanczos on the symmetric stiffness
from just below zero, then a Galerkin projection with a residual mode
per input for the static response. A 200-link chain's plant takes
≈ 0.28 s and its truncation to 10 modes ≈ 10 ms, after which 100
frequencies of its response take ≈ 1 ms (the whole plant's ≈ 3 s; at
400 links ≈ 23 s against ≈ 1 ms). The plant itself is then the cost, and
nearly all of it is the linearization. Assembling `A`, `B` and `C` from
it takes ≈ 0.05 s at 400 links and ≈ 0.56 s at 800, beside a
linearization of ≈ 1.2 s and ≈ 15 s:
- `−M⁻¹·[K C]` is solved for all its columns at once by row operations;
- `C` is differenced only along the few bodies the outputs read, then
  taken along the basis;
- a joint coordinate's row of `C` is its exact gradient.

Before, a column-at-a-time back substitution and a Ridders run along
every basis vector took ≈ 2.5 s at 800 links.

State representation: position = translation + unit quaternion (same manifold
as gcs); velocity/acceleration = translational + angular, **fixed at M1 to the
inertial (world) frame**: per free body, the linear rate of the body-frame
origin and the angular rate, both world-frame (`Twist`, 6 tangent
coordinates; every body-fixed vector `a` then has `ȧ = ω×a`, which keeps the
Jacobian a set of cross products). M2's Euler equations use the world-frame
inertia `R·I·Rᵀ`. The unit constraint (quaternion norm) joins the joint
equations only at the position level; the tangent-space levels have none.

## 4. Milestones

### M0 Data model + skeleton (small card) — **done**
`Body` / `Marker` / `Joint` / `Driver` / `ForceElement` / `System`
(BTreeMap stable order) + serde + golden. Gates: golden bytes stable +
`cargo test -p multibody`.

### M1 Kinematic three levels (= the full OndselSolver tier, the real body of closed-loop Tier 1) — **done**
- Position-level IC: the joint residuals (own formulation, every row a dot
  product) on the `gcs` damped Newton core; seedable
  (`position_ic_from`) so a sweep stays on one assembly branch; rotation
  drivers wrap their residual so a motor may run any number of turns.
  **Done.**
- Velocity level: `Φ_q·qd = −Φ_t + driver velocity`, one linear solve
  (OndselSolver's VelIC approach: no iteration). **Done.**
- Acceleration level: `Φ_q·qdd = γ(q, qd, t)` (velocity-quadratic right
  side) + driver acceleration. **Done.**
- The Jacobian and `γ` are analytic: the residuals are evaluated on
  second-order jets (forward mode), so the three levels share one
  formulation. `gcs` exposes only its finite-difference Newton
  publicly; its analytic Jacobian, pivoted QR and diagnosis are
  `pub(crate)`, so the crate carries its own dense rank-revealing QR
  (`linalg.rs`) — a candidate to move into `gcs` once it exports one.
- Redundancy (Risk 3): rank-revealing QR of `Φ_qᵀ` → DOF, mobility,
  redundant and conflicting equations (`diagnose`); redundant rows are
  skipped by the linear solves and listed per frame. **Done.**
- Drivers: constant rate, keyframes, harmonic, `STEP5`, clamped cubic
  spline, each with exact first/second derivatives. **Done.** (Drivers on
  general relative coordinates / point motion: see M1.5.)
- Sweep: `kinematic_sweep` with a second-order Taylor predictor seed;
  free DOF and toggle positions are data (`underdetermined_motion`,
  `kinematic_singular`). **Done.**
- Gates: §6 Tier A crank-slider (3 revolutions, position/velocity/
  acceleration vs closed form) and four-bar (Freudenstein residual, branch
  continuity, rocker rate/acceleration) **green** (`tests/kinematics_benchmarks.rs`);
  OndselSolver `.asmt` reference-pose comparison (Tier B, reusing the gap
  doc Phase 5 methodology — the `.asmt` text format is dependency-free;
  the samples are exported from the test systems by `write_asmt`, an
  independent OndselSolver exe produces the reference JSON): **green**
  (`src/asmt.rs`, `examples/tier_b.rs`, `tests/tier_b/` — offset
  crank-slider, spatial RSUR, nested cylindrical/fixed/prismatic chain;
  position/orientation/velocity/acceleration of every part at 101 instants
  agree to ≤ 4e-10 with OndselSolver `09d6175`).

**M1 is complete.**

### M1.5 CAD-grade kinematics — **done**
What the commercial CAD motion tools have at the kinematic level that the
seven lower pairs do not cover (benchmarked against SolidWorks Motion /
Inventor Dynamic Simulation / Creo Mechanism, and the kinematic-only tier
Onshape / Fusion / CATIA DMU):
- Joint primitives (Adams JPRIM: `InLine`, `InPlane`, `Orientation`,
  `ParallelAxes`, `Perpendicular`) so CAD mates map one to one; the lower
  pairs are exactly their combinations (same rows). **Done** — Tier A
  (decomposed crank-slider ≡ lower pairs) + Tier B (primitive crank-slider
  and RSUR vs OndselSolver's PointInLine/PointInPlane/NoRotation/
  ParallelAxes/Perpendicular joints, ≤ 4e-10).
- Couplers (Adams COUPLER `Σ cᵢ·Δqᵢ = 0` over joint coordinates relative
  to the authored configuration): gear, rack-and-pinion, screw, general.
  Rotation coordinates are tracked unwrapped across turns in the state
  (`joint_angle`). **Done** — Tier A (gear pair driving the crank-slider
  over six motor turns, rack and pinion, screw over three turns). Not
  exported to `.asmt` (OndselSolver's gear/rack/screw couple markers, not
  joint coordinates).
- Rigid-group merging (`merge_fixed_groups`): welded bodies collapse to one
  body with combined mass properties (parallel-axis theorem), placed by the
  welds themselves; `MergedSystem::expand` maps frames back. **Done** —
  the merged nested chain (6 coordinates fewer) still matches
  OndselSolver's unmerged reference to 1e-14.
- Measures (`KinematicFrame::point / marker / relative / joint_coordinate`):
  trace paths, point and marker kinematics, Adams-style relative measures
  expressed in a reference marker, joint coordinates with rate and
  acceleration. **Done** — Tier A against the crank-slider closed form.
- Not here: a distance-between-points primitive (Ondsel `SphSphJoint`)
  is a placement constraint, so it stays with `gcs` (§1, no second
  constraint solver). Mate-level conversion from `gcs::rigid3d`
  constraints is the consumer's adapter.

### M2 review — decided (2026-11-14)
**Index-3 HHT-α** (the Adams HHT integrator), **no Baumgarte** (that belongs
to the index-1 ODE route). Default α = −0.3 (Adams' default: light
numerical damping of the high frequencies, negligible at low ones) with
variable-step local error control; the conservation audits run α = 0 at a
fixed step. Rotations advance by a Lie-group increment `R ← exp(Δθ)·R`
(Newmark formulas in the world-frame tangent space); the Newton matrix is
scaled by `1/(β·h²)` (Negrut et al.). Index 3 holds the position
constraints only — velocities drift O(h²) off the velocity constraints —
so **output frames are projected**: velocity, acceleration and λ are
re-solved on the velocity/acceleration constraint levels at each output
instant, the integrator state itself is not touched (stabilized index-2
is a possible later option). M2 also adds per-body initial velocities and
static equilibrium (Creo static / Inventor unknown force).

Correction to the earlier plan: OndselSolver *does* take part — its
kinematic output carries per-joint/driver reaction series
(`FXonI … TZonI`, inverse dynamics), a Tier B reference for λ recovery.

### M2 Forward dynamics + integration (the largest card) — **done**
Cards (one commit each):
1. **Done** — equations of motion, dynamic IC, static equilibrium
   (`dynamics` module): mass matrix about the body origin with the
   center-of-mass offset (`R·I·Rᵀ`), velocity-quadratic term, gravity and
   the M0 force elements, forward dynamics as a rank-revealing
   saddle-point solve (redundancy listed, minimum-norm λ; a fully driven
   mechanism = inverse dynamics), mass-weighted velocity IC, Newton static
   equilibrium, energy/momentum audits; Tier A instantaneous benchmarks.
2. **Done** — HHT-α index-3 integrator (`integrate::simulate`, fixed
   nominal step landing on output times, step halving on Newton failure,
   projected output frames) + Tier A time benchmarks (free fall, pendulum
   period + energy, spring-mass ω = √(k/m), damping three regimes, closed
   four-bar energy error second order in h).
3. **Done** — **λ recovery = joint reactions** (`reaction` module: force
   on I / torque about marker I, world frame; driver efforts; statically
   indeterminate directions under redundancy) + Tier B against
   OndselSolver's joint/motion reaction series on all seven cases (two
   with gravity): worst 1.4e-10 N.
4. **Done** — variable-step error control (Zienkiewicz–Xie estimate,
   hysteresis, default tol 1e-6 m/rad) + long-run angular-momentum drift
   audit (unloaded tumbling body and spherical chain: drift second order
   in h). Found and fixed on the way: classical HHT drops to first order
   with the configuration-dependent world inertia — the integrator now
   uses the Arnold–Brüls generalized-α form (second order for any α).
   Recorded: α = 0 is only weakly stable on index-3 constraint modes.

- Equations of motion (maximal coordinates): `M·v̇ + b = Q(q, v, t) − Jᵀ·λ`;
- Mass matrix `M` (per-body 6×6 composition; the parallel-axis theorem's
  numbers come from the caller's mass-property tool);
- Gates: §6 Tier A dynamics benchmarks + long-run momentum-drift audit +
  Tier B reactions against OndselSolver.
- Estimate: the largest card on the route (the gap doc's T4 estimate of 4+
  weeks is reasonable).

### Stiff integrator (GSTIFF / BDF) — evaluated, not adopted (2026-12-16)
Adams' default integrator is GSTIFF, a variable-order BDF, chosen for
stiff models. `examples/stiffness.rs` asks whether stiffness costs this
crate's HHT-α steps. Each case runs two seconds at the default tolerance:
- **Stiff elements, as models excite them: no cost.** A pendulum on a
  bushing in place of its revolute takes 997, 872 and 871 steps at 1e6,
  1e8 and 1e10 N/m, against 862 on the revolute. Its weight rings the
  bushing at a micrometre or less. α's damping takes the fast motion out,
  and the error control does not follow it.
- **A fast mode rung hard and left undamped: real cost.** Take two masses,
  the second hung on the first by a stiff spring stretched 1 cm. They take
  29 392, 278 076 and 742 446 steps at 1e6, 1e8 and 1e10 N/m.
  - That ringing is real: 1e10 N/m stretched 1 cm stores 5e5 J. BDF would
    be fast here only because its numerical damping removes that energy
    in a few steps: a wrong answer, quickly.
  - With 1 % of critical damping the same pairs take about 3 400 steps,
    and with 10 % about 840, at any of the three stiffnesses.
- **What a higher order would buy is accuracy per step.** The pendulum
  ends 4.7e-3, 3.0e-4, 1.8e-5 and 8.9e-7 rad off after 204, 862, 3 648
  and 16 542 steps at tolerances 1e-4 to 1e-10. That is the second order
  at work, and it is a separate question from stiffness.

So no BDF integrator: stiffness is not where HHT falls short. Damp stiff
elements as real ones are damped (Adams users do the same for GSTIFF's
sake). A higher-order integrator for tight tolerances followed in
0.11.0: Dormand–Prince 5(4) on the index-1 form, every step projected onto
the constraints, rotations by RKMK (`dexp⁻¹`). The pendulum's motion over
two swings stays within 3–6 tolerances of exact: 5.9e-10 rad in 270 steps
at 1e-10. HHT-α is 9.0e-7 rad in 12 706. Against MuJoCo every Tier C case
lands 100–3 000 times closer than HHT-α's run does. It is an explicit
method, so stiff elements and penalty contact stay HHT-α's.

### M3 Force library — **done**
Gravity / linear spring-damper / torsional spring / applied force-torque
(time- and state-functions). Gates: Tier A spring-mass (ω=√(k/m)), forced
oscillation, energy audit.

Cards:
1. **Done** — function forces (`Function` = `DriverProfile` curve of time,
   joint coordinate / rate, marker distance / rate), `Force` / `Torque`
   (world or reference-frame direction: follower loads), `LineForce`,
   spring preload, `power` (work-energy audit). Tier A: forced oscillation
   amplitude/phase in three regimes, follower vs world-fixed equilibria,
   torsional pendulum, work-energy theorem (second order in h).
2. **Done** — joint spring-dampers on joint coordinates (rotation
   multi-turn, translation; Inventor joint springs), 6-DOF bushing (Adams
   BUSHING), their potentials; Tier A damped torsional pendulum, static and
   dynamic multi-turn winding, bushing deflection, frequencies, energy.

### M4 Integration surface (kernel-neutral) — **done**
*Re-scoped 2026-11-15: the crate is a standalone, kernel-neutral library;
wiring it into any particular CAD kernel or application
is that consumer's work, in that consumer's repository.* What this crate
owes every consumer instead:
- a **study API**: an analysis described as data (kinematic sweep, dynamic
  simulation, static equilibrium; output grid, integrator settings,
  requested measures) run through one entry point to one result type;
- **result tables**: per-frame poses, velocities, accelerations, joint
  reactions and driver efforts, requested measures, energy/momentum
  audit — serde-stable (golden tests) plus a flat CSV export;
- an **integrator's guide** with a neutral sample adapter (an example that
  maps a generic "parts + mates + motors" description onto `System`),
  unit-conversion and marker-placement conventions, error-code catalogue;
- API-stability notes (what is public and versioned).
Gates: serde goldens of studies and results, the sample adapter running
in CI, doc examples compiling.

Done (2026-11-15): `study` module (`Study` / `run_study` / `StudyResult`,
CSV export; card 1) and `docs/INTEGRATING.md` with `examples/adapter.rs`
(a millimetre CAD-style model → `System`, checked against the closed form
by `tests/adapter.rs`; card 2).

### M5 Friction and contact (separate card)
Agreed with the user (2026-11-15): **M5-1 joint friction**, then **M5-2
contact/impact**, then an optional **M5-3** second-engine contact
cross-check. Flexible bodies and control co-simulation stay excluded.

#### M5-1 Joint friction — **done**
Adams-style load-dependent friction on the four sliding pairs
(revolute / prismatic / cylindrical / spherical), as
`ForceElement::JointFriction` (`friction` module):
- The friction load is the joint's own reaction turned into a generalized
  load by the bearing geometry — radial force at the pin radius, axial
  force at the thrust-face radius, bending moment over the bearing
  spacing, moment about a sliding axis at its radius, plus a preload; each
  term switched off by a zero arm, the reaction force by Adams' "input
  forces to friction" flag. A cylindrical joint shares one friction cone
  between sliding and turning; a spherical joint's couple follows the
  relative angular velocity.
- The coefficient is the regularized Stribeck curve (smooth ramp to
  `μ_s` over the stiction transition velocity, `STEP` fall to `μ_d` at the
  friction transition velocity, constant beyond).
- **`Q` now depends on `λ`**: the integrator's iteration matrix carries
  the `∂r/∂λ` block (forward differences over the rubbing joints' rows,
  applied as a low-rank correction of the sparse symmetric factorization;
  the dense fallback factors the non-symmetric matrix directly),
  and the instantaneous solves iterate to the fixed point of `λ`. Measured
  on a rubbing pendulum: 4.4 Newton iterations per step against 2.99
  frictionless, and 12 matrix rebuilds against 49 without the block.
- **Static equilibrium holds with stiction**: at rest the slip measure is
  the displacement from the pose the solve started at, saturating at the
  maximum stiction deformation, so a block rests on a slope with the
  friction that holds it reported (`StaticEquilibrium::friction`);
  `max_stiction_deformation = 0` is Adams' "sliding only".
- Gates: Tier A closed forms (`tests/friction_benchmarks.rs`, 12 tests) —
  sliding-block Coulomb acceleration, the exact energy balance of a
  Coulomb pendulum between turning points (and the 4Δ per cycle linear
  decay), a driven pin whose motor effort rises by exactly `μ·R·F_radial`,
  the cylindrical friction cone, a ball socket's `μ·R·M·g/I` spin-down,
  the stiction creep `μ_s·N·tanh(Δ/Δ_max) = M·g·sin θ`, the data gates,
  and the integrator-health check; MJCF export of load-independent
  friction as `frictionloss` with the `rubbing_pendulum` Tier C case
  (model-difference limited, `tests/tier_c/README.md`).

#### M5-2 Contact/impact — **done**
Kernel-neutral penalty contact between primitives, as
`ForceElement::Contact` (`contact` module):
- Geometries placed by markers (`ContactGeometry`): point, sphere, capsule,
  box, plane. Modelled pairs: point/sphere/capsule against each other
  (their closest pair, one contact point), and point/sphere/capsule/box
  against a plane — a capsule on a plane rests on its two end spheres, a
  box on its eight corners. B-rep contact stays with the consumer; an
  unmodelled pair is `contact_unsupported`.
- Normal force (`Impact`, the Adams `IMPACT` form)
  `max(0, k·dᵉ + c·ḋ·STEP(d, 0, 0, d_damp, 1))`: the damping ramps in so
  first touch is continuous, and the clamp means a contact never pulls.
  Tangential: optional regularized Coulomb (`ContactFriction`) on the slip
  in the contact plane, sharing the M5-1 Stribeck curve.
  Rolling resistance and spin friction (added after M5-3): optional
  couples `lever·N` against the relative rolling and spinning
  (`FrictionCouple`, MuJoCo's rolling and torsional friction),
  independent of the sliding friction. A point or sphere
  against a box (added after M5-3): one point, the box's closest; a
  capsule against a box: its two ends and its axis's deepest point; a
  box against a box: the separating-axis test and the clipped face (up to
  eight points) or one edge-pair point. A convex polyhedron (added after
  M5-3, the hull of a point set): on a plane its corners; a point, a
  sphere or a capsule as against a box; a box or another polyhedron by
  the separating-axis test between convex polyhedra (face normals, and
  the edge pairs whose Gauss-map arcs cross), the clipped face or one
  edge-pair point. A closed triangle mesh (added after M5-3, convex or
  not): each vertex pressed out of the other geometry (a plane, a
  sphere, a capsule, a box, a convex polyhedron), two meshes each other's
  vertices both ways (nearest point through a bounding-volume tree, the
  side from angle-weighted pseudo-normals), under a pressure law: a
  vertex carries its area facing the contact. A cylinder (added after
  M5-3): exact against a plane (four points on each end's rim, so an
  end is a face of four as a box's, and it lies and rolls on both rims), a point, a sphere, a
  capsule and a mesh; against a box, a polyhedron or another cylinder
  exact too, by the separating-axis test on its own shape (an end clipped
  to a face, its side's line clipped to a face, one point for an edge or
  a side across it, a rim on an edge or a rim). Only two planes have no model,
  by design: two unbounded half-spaces overlap without bound unless
  parallel (MuJoCo has no plane-plane pair either); the refusal names a
  box as the flat part with an extent.
- The penalty's stored deformation `k·d^(e+1)/(e+1)` joins
  `Energy::elastic`, so the audit balances through an impact;
  `DynamicFrame::contacts` reports penetration, normal force, slip and
  friction force per contact point (points carrying nothing included, so
  indices are stable across frames).
- **Step size** is what a stiff contact costs: on a bouncing ball at
  `k = 1e8` the worst energy error over three bounces is 2.2e-3 at the
  default tolerance, 2.8e-4 at 1e-8 and 1.8e-5 at 1e-10 — the step size,
  not α, is what matters. Contact events (added after M5-3): with error
  control, contacts begin and end on step boundaries to the tolerance and
  a closing contact deepens at most threefold per step, so no step passes
  through a thin part (without them: 1.3e-2, 4.2e-4, 2.5e-5, and a 20 m/s
  ball went through a 2 mm plate). Documented in `docs/INTEGRATING.md`
  §5b. Static solves likewise (0.8.2): no Newton or settling step
  carries a contact point more than 1e-9 m past first touch, so a part
  dropped from far above, or a follower pressed toward its cam by a
  spring, lands on a thin cam or plate (before, a ball dropped 5 cm onto a
  4 mm plate, a knife edge 70 mm onto a 28 mm ellipse and a spring-pressed
  follower 2 mm above it all passed through).
- Gates: Tier A closed forms (`tests/contact_benchmarks.rs`) —
  Hertzian impact peak `δ = ((e+1)mv²/2k)^(1/(e+1))` with restitution 1,
  energy and impulse `2mv`; the linear contact's duration `π√(m/k)`;
  damping monotonically lowering the restitution; resting penetration
  `k·δᵉ = mg` (statics) for a sphere, a box's four corners and a capsule's
  two ends; two spheres' momentum and restitution; a sliding box's `μ·g`;
  crossed capsules' closest-line normal and force; a point as a
  zero-radius sphere; separation costing nothing (bit-identical frames and
  integrator statistics); the bouncing ball under error control; a fast
  ball bouncing off a thin plate; a ball and a point landing statically
  on a thin plate from half a metre; the data gates and the document form.
- Not exported to MJCF (MuJoCo's soft contact is a different model):
  `mjcf_unsupported`.

#### M5-3 Second-engine contact cross-check — **done**
MuJoCo at matched macroscopic quantities — the models differ (penalty
against a soft contact constraint), so only macroscopic agreement is
meaningful, as `rubbing_pendulum` already shows for friction.
- **Mapping** (test side, `tests/tier_c/cases.rs::mjcf`; the exporter
  keeps refusing contact): geometries as MuJoCo geoms with an explicit
  `<pair>`; a linear contact `k·d + c·ḋ` as MuJoCo's direct spring-damper
  `solref = (−k/m, −c/m)` (`m` the reduced mass) at impedance 0.9999, so
  both engines give the contact acceleration `−(k·d + c·ḋ)/m`; friction
  as `condim 3` with elliptic cones. A Hertzian contact has no exact
  counterpart (MuJoCo's spring is `K·d(r)²·r`, power-law only for
  `e ≥ 3`) and maps as the energy-equivalent linear spring at a named
  penetration.
- **Cases** (`tests/tier_c.rs`, measured the same way on both tracks):
  a ball's impact on a plane (restitution, contact duration), a head-on
  impact of two balls (velocities after it), a ball spinning up from
  sliding to rolling (rolling speed, distance), a box sliding to rest
  (distance, time to 90 % of it). MuJoCo 4.0.1 agrees to ≤ 1e-3 relative
  on every quantity.
- The one model difference that shows: the penalty's force point is the
  middle of the overlap, so a resting ball rolls on `r − δ/2` (`δ` its
  penetration) — a Tier A benchmark pins that closed form to 1e-6.
- **Chrono** (added after M5-3): Project Chrono 10.0.0's SMC contact is
  a penalty contact like this crate's, so its Hooke and Hertz laws take
  the cases' laws as they are (`cases::chrono_scene` →
  `tests/tier_c/run_chrono.py`). That includes a Hertz impact's contact
  duration, which the MuJoCo test can only print. Eight cases agree to
  ≤ 1.7e-4 relative, and the rolling speed to 6.1e-4 (the force point
  again). Rolling and spin friction run in Chrono's NSC contact (a
  compliant normal of the same stiffness). Spin friction agrees to
  1.5e-5. Rolling resistance agrees to 7.9e-4, because Chrono projects it
  together with the sliding friction and its ball slips; the
  deceleration itself agrees to 0.06 %.

## 5. Module layout

```text
src/
├── lib.rs          // exports + crate docs (unit system fixed at M0)
├── body.rs         // Body / Marker (mass properties, frames)
├── joint.rs        // joint vocabulary (PairType mapping) + constraint residuals/Jacobians
├── driver.rs       // drivers (curves + slots)
├── force.rs        // force elements (gravity/spring/damper/applied/friction)
├── friction.rs     // joint friction: load from the reaction, Stribeck curve (M5-1)
├── contact.rs      // penalty contact between primitives + Coulomb friction (M5-2)
│   ├── convex.rs   // convex polyhedra: the hull, the separating-axis test
│   └── mesh.rs     // closed triangle meshes: node contact, signed distance
├── system.rs       // System assembly + stable-order numbering + IC entry
├── jet.rs          // second-order jets: residual + Jacobian column + γ from one formulation
├── linalg.rs       // dense rank-revealing QR (redundant/conflicting rows, min-norm solves)
├── kinematics.rs   // three levels: position (delegates to gcs) / velocity / acceleration + sweep
├── dynamics/       // mass matrix, saddle solves, forward dynamics, λ recovery, dynamic IC
│   ├── loads.rs    //   applied forces and the measures force functions read
│   ├── statics.rs  //   static equilibrium and its multipliers
│   └── audit.rs    //   energy, momentum, power
├── coloring.rs     // column groups of the coloured finite differences
├── stepping.rs     // shared by both integrators: output times, error-test retries, contact events, sensors
├── integrate.rs    // index-3 HHT-α (generalized-α): its Newton iteration and error estimate
├── runge_kutta.rs  // Dormand–Prince 5(4), projected onto the constraints
├── results.rs      // trajectories / reactions / energy audit (serializable)
└── error.rs        // {code, detail, hint}
```

(`kinematics.rs` / `jet.rs` / `linalg.rs` / `driver.rs` landed with M1;
`dynamics.rs` / `integrate.rs` / `results.rs` arrive with M2.)

## 6. Verification system (three layers, spanning all milestones)

| Layer | Oracle | Note |
|---|---|---|
| **A Analytic closed form** | mathematical truth | free fall a=g; small-angle pendulum period 2π√(l/g) + energy conservation; spring-mass ω=√(k/m); damped oscillation three-regime closed form; crank-slider x=r·cosθ+√(l²−r²sin²θ); four-bar Freudenstein; gear ratio and torque balance ω₁T₁=ω₂T₂; **long-run angular-momentum drift with no external force** (integrator quality metric) |
| **B OndselSolver reference poses + reactions** | `.asmt` samples → independent exe → reference JSON | position/velocity/acceleration levels (all three complete) + joint/motion reaction series (inverse dynamics, with gravity; M2). The gap doc Phase 5 methodology; OndselSolver is local |
| **C Open-source MBD cross-check** | MuJoCo (Python via uv; `write_mjcf` export, `tests/tier_c/`); Project Chrono (conda PyChrono, `tests/tier_c/chrono/`): HHT for the multibody cases, SMC and NSC contact | tolerance-level sanity (MuJoCo: minimal coordinates, RK4, soft loop equalities; Chrono: maximal coordinates, HHT — the two agree with each other more closely than with this crate); contact on macroscopic quantities only (M5-3), against Chrono's penalty contact on the same laws; cross-check only, no alignment |

Plus: crate-level golden (system serialization bytes stable) and
determinism tests (same input → same trajectory).

## 7. Relationship to existing assets

- `gcs`: depended on (position-level IC); the four upgrade mechanisms
  the gap doc names (weighted-least-squares IC / redundant-constraint
  reporting / sparse ladder / analytic derivatives) enter `gcs`'s own
  ledger on demand, not as a prerequisite of this card.
- `gcs`, cams: a cam profile is gcs's sketch curves. Lines, arcs and
  circles this crate reads from their parameters. gcs also has ellipses,
  ellipse arcs, splines (NURBS) and offset curves; up to 0.2.0 it
  evaluated them only inside the crate. A cam of those needed a public
  curve API in gcs, so that the curve mathematics is written once, there:
  1. **An owned curve value**: a curve taken out of a sketch with all it
     needs, not borrowed from it.
     - Its kind and parameters; a spline's degree, knots and weights;
       for an offset, the curve it is of.
     - `Clone`, `PartialEq`, `Debug`, and serde under the `serde`
       feature, because it is stored in a `System` document.
     - For example `Sketch::curve(id) -> Option<Curve>`.
  2. **Evaluation**: the point, first and second derivatives at a
     parameter (`C(t)`, `C′(t)`, `C″(t)`), what `curve::jet` computes
     now.
  3. **The piece's parameter range** `(t₀, t₁)`, and whether it closes on
     itself (a whole circle, ellipse or closed spline).
  4. **The nearest point** to a given point, global within the range and
     clamped to it, to rounding (`curve::nearest`, with that promise).
  5. **The extremes along a direction**: the parameters in the range
     where `C′(t)·n = 0`, or at least the breaks a spline's pieces meet
     at. A flat-faced follower rests on the outline's lowest points, and
     a spline can have several.

  Points 1–4 are what the roller and the knife edge need, and 5 is what
  the flat face needs.

  Requested upstream as [cad-rs/gcs#4](https://github.com/cad-rs/gcs/issues/4)
  (2026-12-15) and done there the same day: `gcs::curves::Curve` and
  `Sketch::curve(id)` in gcs `v0.3.1` (this crate depends on `v0.7.0`). Its
  nearest point and extremes on ellipses, splines and offsets are found
  from 64 samples a piece, then refined: global to that sampling. Cams of
  all of them are in (`src/cam.rs`).
- Consumers (any CAD kernel or application): they build `System`s
  from their own assembly models and present the results; their adapters
  and any legacy special-case solvers they retire are their own business.
- OndselSolver gap doc: this card is the crate-ization of its Phase 4 plus
  the landing point of the Phase 5 reference test system; Phase 3 (assembly
  solver alignment) remains an independent prerequisite, not blocked by this
  card.

## 8. Risks and non-goals

- **Non-goals**: flexible bodies, control co-simulation, real-time solving,
  GPU — all excluded; contact/friction deferred to the separate M5 card.
- Risk 1: BDF + stabilization tuning (Baumgarte β/γ) — pin every parameter
  against the Tier A benchmarks; "it runs" is not acceptance.
- Risk 2: dense-Jacobian performance wall — correctness first, speed later;
  resolved by the performance channel (sparse per-step work; the
  determinism discipline still holds: same input, same trajectory).
- Risk 3: redundant constraints (real CAD assemblies are over-constrained
  often) — M1 must detect and report them (OndselSolver's pivoted
  factorization mechanism is portable), or a commercial assembly crashes on
  first feed.
- Unit system: M0 fixes one (SI kernel + document-layer conversion, the gcs
  unit-audit pattern).

## 9. Construction order

M0 → M1 (including the Tier B reference pipeline) → M2 (largest card) → M3
→ performance → M4 (integration surface) → Tier C → (M5 separate card). Each card is an independent commit + full gate;
if stopped midway before M2, M1's output (closed-loop kinematic simulation)
is independently usable and better than the current Tier-1 chained
special case.
