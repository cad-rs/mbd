# Integrating multibody

`multibody` is a kernel-neutral multibody-dynamics library. Any CAD kernel
or application can use it; **the adapter from your assembly model to the
crate's data model is yours** and lives in your code. This guide is the
contract that adapter writes against. A complete, runnable sample adapter —
a millimetre-unit "parts + world-frame mates + motors + couplings + mate
springs" model turned into a `System`, run as a study and exported as CSV —
is [`examples/adapter.rs`](../examples/adapter.rs) (`cargo run --example
adapter`; `tests/adapter.rs` checks its crank-slider and its gear train
against the closed forms).

## 1. What you hand over, what you get back

| You provide | You get |
|---|---|
| Rigid bodies with mass properties and an assembled pose | Per output time: every body's pose, velocity, acceleration, and every joint's coordinates with their rates |
| Markers (frames on bodies) and joints between them | Joint and driver reactions (force, torque, actuator effort); joint friction and contact loads |
| Drivers (prescribed joint motion), couplers, force elements, gravity | Measures you ask for (points, markers, relative motion) |
| A `Study`: analysis, output times, measures | Energy / momentum audit, redundancy report, integrator statistics |

Nothing in the crate reads geometry, B-rep or a document model: mass
properties, frames and joint choices arrive as numbers.

**Constraint solving is `gcs`'s, not this crate's** (the geometric
constraint solver at <https://github.com/cad-rs/gcs>). These are
position-level geometry and belong to `gcs` (its `rigid3d` family):
- placing parts by mates (distance, angle, parallel, concentric, point on
  plane, face mates),
- dragging or driving an assembly by hand,
- holding a joint inside a kinematic range.

Solve the placement there first. This crate then takes the assembled pose
and the joints between markers and adds the time domain: velocities,
accelerations, reactions, forces, contact, integration. It has no
constraint types beyond the joint set of §3. Map each mate onto that set
in your adapter. A mate with no counterpart (a fixed point-point distance,
say) is a placement constraint and stays with `gcs`. The dynamic side
of a geometric idea comes as a force element, not a constraint: a contact
rather than a non-penetration constraint.

## 2. Units, frames, conventions

- **SI everywhere**: kg, m, s, rad, N, N·m. Convert at the boundary
  (mm → ×1e-3; kg·mm² → ×1e-6; rpm → ×2π/60).
- **World frame** results. A body's frame is the frame its `translation` /
  `rotation` place in the world (use your part frame). `com` is in body
  coordinates; `inertia_com` is the tensor **about the center of mass, in
  body axes** (any symmetric tensor; principal axes are not required).
- **Velocities** are `Twist { linear, angular }`: the world-frame velocity
  of the body-frame *origin* and the world-frame angular velocity.
- **Quaternions** are glam `DQuat` (serialized `[x, y, z, w]`).
- **Vectors and rotations are glam 0.34's** (`DVec3`, `DQuat`, `DMat3`),
  as gcs's are. From nalgebra, go through arrays, which both take and
  give without a feature: `DVec3::from_array(v.into())` and
  `Vector3::from(p.to_array())`; a rotation as
  `DQuat::from_xyzw(q.i, q.j, q.k, q.w)` from a `UnitQuaternion`'s
  coordinates, and back with `UnitQuaternion::from_quaternion(
  Quaternion::new(r.w, r.x, r.y, r.z))`. (nalgebra's `convert-glam0xx`
  features or the `mint` feature of both do the same with `.into()`.)
- **Grounded** bodies are fixed in the world (mass may be 0); every free
  body needs a positive mass.
- **Bodies have no scale.** A `Body` is placed by a rotation and a
  translation alone, as a rigid body is. Bake an instance's scale into
  what the body carries before you build it (see below).
- Author the system **at an assembled pose**; the position solve closes
  small gaps (minimum-norm Newton), but it is not a mate-placement solver
  (placement is `gcs`'s, §1).

### Scaled instances

A CAD assembly may place a component with a scale. Strip it from the
placement and bake it into the body. With a uniform scale `s` (the length
of each column of the 3×3 block, the rotation the block over `s`):

| What the body carries | Scaled by `s` |
|---|---|
| `translation`, `rotation` | the placement with the scale stripped |
| `com`, each marker's `translation` (body coordinates) | `× s` |
| each marker's `rotation` | unchanged |
| `mass_kg`, if your side computes mass as volume × density | `× s³` |
| `inertia_com`, if mass is volume × density | `× s⁵` |
| `mass_kg`, if the part's mass is entered and kept as is | unchanged |
| `inertia_com`, if the mass is kept | `× s²` |

Which pair of mass rows applies is your side's call: it depends on
whether your mass follows the geometry or was typed in.

Markers placed from world mate frames, as `to_system` in the sample
does, need nothing more. With the scale stripped from the body's
placement, `R_bodyᵀ·(world − t_body)` comes out scaled by itself.

What is set in the assembly's own space keeps its value: spring free
lengths, limit stops, driver motions. Contact geometry described in the
component's own coordinates scales by `s`, as the markers do.

A non-uniform scale changes the part's shape, not only its size.
Recompute that part's mass properties from the scaled geometry, and place
its markers from the scaled mate points. A mirror (a negative
determinant) is not a placement either: model the mirrored part as a
part of its own.

## 3. Markers and joints

A joint connects two markers: `marker1` is **I**, `marker2` is **J**.
Joint equations use the common Z axis (revolute: rotation about it;
prismatic: translation along it; planar: motion in the XY plane). At the
assembled pose the two markers of a joint normally coincide; place both at
the mate origin with Z along the mate axis, each expressed in its own body
frame: `local = R_bodyᵀ·(world − t_body)` (see `to_system` in the sample).

| Typical CAD mate | `JointKind` |
|---|---|
| concentric + coincident (hinge) | `Revolute` |
| slider / translational | `Prismatic` |
| concentric only (pin in slot) | `Cylindrical` |
| ball / point-to-point coincident | `Spherical` |
| face coincident with free in-plane motion | `Planar` |
| universal / Cardan | `Universal` |
| lock / weld / rigid group | `Fixed` (or merge with `merge_fixed_groups`) |
| point on line / point on plane | `InLine` / `InPlane` |
| parallel / perpendicular axes | `ParallelAxes` / `Perpendicular` |
| same orientation, translation free | `Orientation` |

Mates that map onto several primitives (concentric + coincident written
as two mates) work as given: the resulting redundancy is normal and
reported (§6). Gears, rack-and-pinion and screws are `Coupler`s over joint
coordinates.

**Drivers** prescribe a joint coordinate: rotation is the angle of J's X
axis about I's Z from I's X (unbounded across turns); translation is J's
origin along I's Z. Profiles: constant rate, keyframes, spline, harmonic,
STEP5 (`DriverProfile`).

**Forces**: gravity on `System`; `ForceElement` covers spring-dampers
(with preload), joint spring-dampers, bushings, constant and function
forces / torques (`Function` = a curve of one measure, below), follower
loads (a direction in a body marker's frame), line forces and joint
efforts.

**Measures** (`Argument`) are what a force function's curve is of, what a
sensor watches and what a linear plant outputs:
- time;
- a joint coordinate or its rate;
- the distance between two markers' origins, or its rate;
- marker 1 relative to marker 2, along one of marker 2's axes
  (`MarkerAxis`), as Adams measures them (I, J, J):
  - `Displacement` of the origin (`DX`, `DY`, `DZ`);
  - `Velocity` of the origin (`VX`, `VY`, `VZ`). It is the time
    derivative in the ground frame: where marker 2 turns, it is not the
    displacement's rate;
  - `Angle` (`AX`, `AY`, `AZ`): marker 1's next axis projected on
    marker 2's plane across that axis, in (−π, π]. It is exact for a turn
    about that axis alone;
  - `AngularVelocity` (`WX`, `WY`, `WZ`).

`measure(sys, time, &state, &velocity, &argument)` evaluates any of them
at a frame.

**Joint efforts** (`ForceElement::JointEffort { joint, slot, effort }`)
are a torque or force along a joint coordinate, given by a `Function`:
Inventor's joint torque, SolidWorks Motion's action-and-reaction torque,
Creo's force motor. The effort drives the coordinate up and loads both
of the joint's bodies, equal and opposite, so a motor on a moving frame
turns the frame back. `Force` and `Torque` act on one body only, with
the reaction going to the ground.
- **A motor with a torque–speed curve**: a function of the joint's own
  rate. A DC motor is the line from its stall torque to its no-load speed,
  `Function::linear(Argument::JointRate { joint, slot }, stall, −stall /
  no_load)`; a measured curve is a `Spline` of the rate.
- **A load history**: a function of time.
- **A motor that imposes a motion** is a `Driver` (its effort is the
  driver's reaction), not a joint effort.

## 4. Running

```rust
let result = run_study(&sys, &Study {
    name: "one revolution".into(),
    analysis: Analysis::Kinematic,        // or Dynamic { integrator }, Static, Modal { energy }, LinearPlant { … }
    output: TimeGrid::Uniform { start: 0.0, end: 1.0, step: 0.01 },
    measures: vec![/* MeasureRequest::… */],
    reactions: true,
})?;
```

- **Kinematic**: every degree of freedom driven; with `reactions` the
  joint loads and motor efforts are inverse dynamics.
- **Dynamic**: index-3 HHT-α (α = −0.3, error-controlled steps by
  default; `Integrator` exposes the settings). Initial velocities come
  from `Body::velocity` / `angular_velocity`, projected onto the joints.
  With `modes: Some(frame)`, every output frame also carries the modes
  of the motion linearized there (§5d).
  - `Integrator::method` picks the integrator: `hht` (the default), or
    `dormand_prince` for smooth, non-stiff motion at tight tolerances. That
    is Dormand–Prince 5(4), the counterpart of Adams' `RKF45` / `ABAM`,
    with every step projected onto the constraints. It reads `step`,
    `error_tol`, `min_step` and `max_step`, the tolerance meaning what it
    means for HHT-α.
    - Its error stays within a few tolerances of exact on smooth motion
      (up to 180 on a stiffly damped one), where HHT-α's grows to
      hundreds or thousands of tolerances over a run. The costs of both,
      against MuJoCo and Chrono: [`PERFORMANCE.md`](PERFORMANCE.md).
    - An explicit step is bounded by the model's fastest motion, so stiff
      elements and penalty contact belong to HHT-α (Rust:
      `simulate_runge_kutta`, `RungeKuttaSettings`).
  - A stiff element costs no steps as long as it is damped as a real one
    is. A bushing of 1e10 N/m in place of a joint takes the joint's steps,
    and so does a spring of 1e10 N/m damped to 1–10 % of critical, however
    hard it is rung. Undamped and rung hard, its fast oscillation is real,
    and the error control follows it (`examples/stiffness.rs`).
- **Static**: equilibrium at every output time with drivers held — a
  quasi-static sweep. Each solve is Newton's. Where Newton stalls, it
  settles onto what will hold the load, in the manner of Adams' static
  `STABILITY`. That happens when its stiffness is singular (a part
  hanging clear of the contact under it, or a follower above a cam
  falling away) or when it overshoots into a stiff contact. So a sweep
  seeded from the last pose follows a contact that opens and closes. A
  load nothing resists at all is still `dynamics_singular`.
  - A solve's work grows with the number of bodies, as a dynamic step's
    does: a 100-body chain's equilibrium takes about 0.15 s, 200 bodies
    about 0.4 s.
  - Contacts up to 1e10 N/m are swept like soft ones, with a knife edge, a
    roller or a flat face, on cams of any gcs curve. Such a contact sags
    under a nanometre, finer than the stiffness's differences: where Newton
    finds no step it tries again with finer differences, its steps must
    cut the imbalance by a real fraction (Armijo's condition), and
    settling hands back to Newton once what settles rests on something.
    The force tolerance is never tighter than the stiffness lets a pose
    resolve (`|K|·ε·|q|`, about 1e-7 N at 1e10 N/m).
  - No step carries a contact point more than 1e-9 m past first touch.
    So a part dropped from far above (settling's steps grow fourfold), or a
    follower pressed toward its cam by a spring whose own rest lies beyond
    the cam (Newton aims there), lands on a thin cam or plate instead of
    passing through it.
- **Modal** `{ energy, lowest }`: the static sweep, and at every
  equilibrium the natural frequencies, damping ratios and mode shapes of
  the motion linearized about it. With `energy: true`, also how each mode's
  energy is shared out among the bodies and the loads (§5d). With `lowest:
  n`, only the n lowest modes (shift-invert Arnoldi), far cheaper on a
  large model; a dynamic run's `modes` take `lowest` the same way.
- **LinearPlant** `{ inputs, outputs, frequencies, motion, random }`: at
  every equilibrium of the static sweep, or with `motion` (an integrator
  and a `ReferenceFrame`) at every frame of a dynamic run, the linear plant
  and its frequency response. With `random` (white noise or a spectrum),
  also the outputs' random response (§5d).

The lower-level entry points (`position_ic`, `solve_frame`,
`kinematic_sweep`, `dynamic_ic`, `forward_dynamics`, `simulate`,
`static_equilibrium`, `linearize`, `modal_analysis`, `reactions`,
`energy`, `power`, `diagnose`) are public too.

### Sensors: stop when a measure crosses a value

`System::add_sensor` adds Adams' `SENSOR`, the "stop the study when the
sensor alerts" of SolidWorks Motion and Inventor. A `Sensor` watches a
measure against a `threshold`. The measure is a force function's
`Argument` (§3): time, a joint coordinate or rate, a marker distance or
its rate, a marker's displacement, velocity, angle or angular velocity
relative to another. It fires when the measure crosses the threshold the way `crossing`
says (`Rising`, `Falling`, `Either`), or when it closes in from that side
to within `tolerance`. All three analyses stop there:
- **Dynamic**: the step control retries a step that carried the sensor
  across, at the secant estimate of the crossing, until the measure lands
  within `tolerance`. The minimum step bounds that, so for a fast
  measure keep `tolerance` above its rate times `min_step`.
- **Kinematic and static**: the sweep solves between the two output times
  that bracket the crossing (regula falsi) until it lands within
  `tolerance`.

The crossing is the result's last frame, after every output time before
it. `StudyResult::stopped` (and `Simulation::stopped` from `simulate`)
names the sensor, the time and the measure there. A measure that starts
past its threshold, or on it, has to come back across it. A sensor only
watches: it is not a constraint and applies no load. `kinematic_sweep`
itself ignores sensors; a kinematic study honours them.

## 5. Results

`StudyResult` serializes with serde (stable field names; the study
document format is pinned by a golden test) and flattens to one wide CSV
table with `to_csv()` (`b{id}.x…`, `j{id}.rotation.q…`, `j{id}.fx…`,
`d{index}.effort`, measures by name, `energy.*`, `momentum.*`).

Every frame carries every active joint's coordinates with their rates
(`ResultFrame::joints`, read one with `ResultFrame::joint_coordinate(joint,
slot)`): a revolute or planar joint's rotation, unwrapped across turns, a
slide's translation, a cylindrical joint's both. Playback and plots need no
measure list kept in step with the joints; a spherical, universal or fixed
joint has no such coordinate and no entry.

Joint friction and contact loads are reported on every frame whenever the
system has such elements (`ResultFrame::friction` / `contacts`, the
per-element and per-point reports of §5a / §5b), in every analysis — a
kinematic study's are those of the driven motion's inverse dynamics, so a
motor's effort and its joints' friction come from the same solve. In the
CSV a friction element `e{id}` gives `.load .slip .mu .torque .force`,
and a contact element `e{id}` its totals `.fx .fy .fz` (the force on its
first geometry), `.tx .ty .tz` (its torque about that geometry's marker
origin, the reaction convention), `.normal` (the summed normal force) and
`.depth` (the deepest penetration).

Reaction convention (Adams / OndselSolver): the **force on marker I's
body** and the **torque on it about marker I's origin**, world frame;
`Reaction::force_on_j` / `torque_on_j` give the J side. A driver's
`effort` is the torque (rotation) or force (translation) the actuator
applies to J's body along the driven coordinate.

## 5a. Joint friction

`ForceElement::JointFriction` gives a revolute, prismatic, cylindrical or
spherical joint Adams-style friction: `μ(slip)·N`, where the *friction
load* `N` comes from the joint's own reaction (the radial force at the pin
radius, the axial force at the thrust-face radius, the bending moment over
the bearing spacing, a preload), in the joint's generalized units — N·m
for a rotation, N for a translation. What an adapter needs to know:

- **Set the arms you have**, leave the rest at zero: a zero arm switches
  its term off. `reaction_force: false` with every arm zero leaves
  `μ(slip)·preload`, the load-independent Coulomb friction.
- **The coefficient is regularized** (`stiction_velocity`,
  `friction_velocity`, `mu_static`, `mu_dynamic`): a smooth ramp to
  `mu_static`, the Stribeck fall to `mu_dynamic`, constant beyond. Make
  the transition velocities small against the joint's working speed, but
  not so small that the error controller has to crawl through reversals.
- **Nothing sticks for ever in a dynamic run** — that is the commercial
  compromise too. `static_equilibrium` instead measures the slip as the
  displacement from the pose the solve started at, saturating at
  `max_stiction_deformation`, so a mechanism can rest held by stiction
  (`StaticEquilibrium::friction` reports what holds it);
  `max_stiction_deformation: 0.0` keeps friction out of statics entirely.
- **Report it** with `DynamicFrame::friction(&sys)` (and the field on
  `StaticEquilibrium`): per element the friction load, the slip, the
  coefficient and the friction force / torque. The friction is *not* part
  of `Reaction` — a reaction is the constraint load, the friction is an
  applied load the joint's own reaction creates.
- **One element per joint**, and only on the four kinds above
  (`friction_unsupported` otherwise). Friction makes the loads depend on
  the multipliers, so the instantaneous solves iterate to the fixed point
  of `λ` (`friction_not_converged` if an extreme coefficient and arm never
  settle) and the integrator carries the `∂r/∂λ` block.
- Exports: the MJCF cross-check carries load-independent friction as
  MuJoCo's `frictionloss`; anything load-dependent is
  `mjcf_unsupported`. The `.asmt` export does not carry friction.

## 5b. Contact and impact

`ForceElement::Contact` is penalty contact between two geometries placed by
markers (`ContactGeometry`): a point, a sphere, a capsule, a cylinder, a
box, a convex polyhedron, a closed triangle mesh or a plane. Every pair is
modelled except two planes and a mesh against a point. B-rep contact
belongs in your code, which can map its geometry onto these: a ball to a
sphere, a shaft to a capsule, a roller, a wheel or a disc to a cylinder, a
table to a plane, and any other part to a mesh or its convex hull. Reading mesh files stays with you.
- **A convex polyhedron** (`Convex { marker, vertices }`) is the convex
  hull of the points, in the marker's frame. Give it your tessellation's
  vertices: its hull is what touches, as mesh contact does in MuJoCo and
  Simscape Multibody.
- It rests on a plane on its corners, each a contact point with the full
  law, as a box on its eight; it meets a box or another polyhedron as two
  boxes meet. A box is the faster of the two for a box.
- **A cylinder** (`Cylinder { marker, radius, half_length }`) lies along
  the marker's Z, flat at its ends.
  - **Exact** against a plane, a point, a sphere, a capsule and a mesh.
    On a plane it has eight contact points, four on each end's rim: the
    deepest and one each quarter turn on. An end is a face of four, as a
    box's: standing on an end it rests on that end's four, the full law at
    each, at the penetration a quarter of the weight gives; lying on its
    side, on the deepest point of each rim (a
    line contact through its two ends, as a capsule rests on its end
    spheres), and it rolls on them at the closed form. A point or a
    sphere meets its nearest face; a capsule its ends and its axis's
    deepest point, as against a box.
  - **Exact** against a box, a convex polyhedron or another cylinder too,
    by the separating-axis test on the cylinder's own shape (no facets):
    - on a face larger than it, it rests and rolls exactly as on the
      face's plane;
    - on a smaller face or across its edge, its end is clipped to the face,
      each point carrying its share of the clipped area (a whole end 4, as
      a box on a box); its side's line is clipped to the face, its two
      ends at the full law (a cylinder lying across a beam rests on the
      beam's two edges, a box on a roller on the line's two ends);
    - a box's edge or corner pressed into its side, or another cylinder
      crossing it, meets it at one point; parallel cylinders along the
      line their lengths share; a rim on an edge or on a rim at one point;
    - a disc on a disc rests on the narrower one's four rim points.
  - A cylinder against a box costs about a microsecond an evaluation, as a
    convex polyhedron does. Against another cylinder 5 µs, and about
    40 µs while two rims are within reach of each other (rim against rim
    is found by a search over directions).
  - A standing cylinder resists tilting by `2·k·r²` (a linear law),
    which is the most any layout of points on its rim gives for the same
    vertical stiffness. A narrow, tall one still tilts far more under a
    sideways load than a wide, low box: the tilt goes as the height over
    the radius squared (`tests/tier_c/README.md`, "Cylinders").
- **A mesh** (`Mesh { marker, vertices, triangles }`) is a closed
  triangle mesh, convex or not (a bracket, a U-channel, a groove): each
  triangle three vertex indices, anticlockwise seen from outside, every
  edge shared by two triangles (`bad_force_element` names what is not).
  It touches through its vertices, node contact as in RecurDyn and
  MotionSolve's node mode: each vertex pushed out of the other geometry,
  and two meshes each other's vertices both ways.
  - **Its law is a pressure**: `Impact`'s stiffness and damping per unit
    area (N/m² per mᵉ, N·s/m³). Each vertex carries its area facing the
    contact — a third of each triangle at it, projected onto the contact
    normal — so a face pressed flat carries exactly its area however it
    is triangulated, and a finer mesh converges rather than stiffening.
    For a linear law, `k` is the foundation's modulus over its depth
    (`E/h`); a ball of radius `R` pressed `δ` into it pushes back with
    about `π·k·R·δ²`.
  - **Make it finer than what it touches with.** Nothing between
    vertices is sensed: a small sphere, an edge or a corner pressing into
    the middle of a large triangle passes through. Tessellate with a
    maximum edge length (most kernels take one) below the contact patch's
    radius, uniform where contact happens; RecurDyn's and MotionSolve's
    guides ask the same.
  - A penetration deeper than half the thinnest wall pushes out through
    the far side (the nearest surface is the way out).
  - The share follows each vertex's facing, so the law is not quite a
    potential: an undamped mesh tumbling onto a plane moved its energy by
    0.1–0.3 % over three impacts. Give it damping, as any real contact.
  - **Damping rolls slower.** A pressure law's damping pushes harder at
    the front of a rolling patch, where the surface is being pressed,
    than at the back, where it is let go: rolling resistance, as a
    viscoelastic foundation has. A ball given a point contact's damping
    rolled 5.7 % slower on a meshed floor than undamped, which rolls at
    the closed form. Use the damping the material has.
  - Cost grows with the vertices: a block of 290 vertices sliding on a
    floor of 1 300 took 0.8 s for 0.1 s of motion. A box or a convex
    polyhedron is much cheaper where it will do.
- **Two planes** are refused (`contact_unsupported`): a plane is an
  unbounded half-space, and two of them overlap without bound unless they
  are parallel, so there is no penetration to push back. A flat part with
  an extent is a box — a plate on the floor is box-plane, two plates face
  to face box-box (its face contact spreads over the clipped overlap).

- **Normal force** (`Impact`, Adams' `IMPACT`):
  `max(0, k·dᵉ + c·ḋ·STEP(d, 0, 0, d_damp, 1))` per contact point of
  penetration `d`. `exponent` is the local deformation law (3/2 for
  Hertzian spheres, 1.1–2.2 in practice), the damping ramps in over
  `damping_depth` so first touch is continuous, and the force is clamped
  at zero so a contact never pulls. `Impact::default()` is the Adams
  default set in SI.
- **Friction** (`ContactFriction`, optional): regularized Coulomb in the
  contact plane, the same Stribeck curve as joint friction (§5a).
- **Rolling resistance and spin friction** (`ContactFriction::rolling` /
  `spin`, optional `FrictionCouple`s): couples `lever·N` against the
  geometries' relative angular velocity in the contact plane (rolling;
  `lever` = rolling resistance coefficient × rolling radius) and about
  the normal (spinning; `lever` = friction coefficient × patch radius) —
  MuJoCo's rolling and torsional coefficients — ramped in over
  `transition` rad/s; reported per point as `ContactLoad::rolling_torque`
  / `spin_torque`. They are independent of the sliding friction (MuJoCo
  couples all three in one cone).
- **Contact points per pair are fixed**: one for two swept shapes (their
  closest pair), one for a sphere or point against a plane, two for a
  capsule against a plane (its end spheres — a capsule lying flat rests on
  both), eight for a cylinder against a plane (four on each end's rim),
  eight for a box against a plane (its corners), one for a sphere or point
  against a box or a cylinder (its closest point), three for a capsule
  against a box or a cylinder (its ends and its axis's deepest point,
  which carries only the penetration beyond the ends). Points carrying nothing are reported
  too, so an element's indices mean the same thing in every frame. A box
  against a box is the exception: eight slots holding the corners of the
  other box's face clipped against the reference face of the
  separating-axis test (or one point between two crossed edges), which
  follow the clipped polygon rather than a feature. Those points carry
  their share of the overlap's area (`ContactLoad::share`: a full face's
  four corners 1 each, as for a box on a plane), so the face contact's
  stiffness follows the overlap area continuously — a box turned 45° on an
  equal box rests on the octagon's eight corners with 0.828 of a full
  face's stiffness, not twice it. `DynamicFrame::contacts(&sys)` reports penetration, normal force,
  slip and friction force per point.
- **Energy**: the penalty's stored deformation `k·d^(e+1)/(e+1)` is part of
  `Energy::elastic`, so the audit balances through an impact; the damping
  and friction are dissipative and show up in `power()`.
- **Cams** (`ContactGeometry::Profile`): a closed outline in the marker's
  XY plane, extruded along its Z without end, material inside.
  - The outline is drawn with the sketch curves of gcs
    (<https://github.com/cad-rs/gcs>): lines, arcs, ellipse arcs, splines
    (NURBS) and offset curves end to end in order, either way round, or
    one closed curve by itself (a circle, an ellipse, a closed spline).
    Each `ProfileSegment` is gcs's entity kind with its parameters, and a
    spline's knots and weights (`spline`) or an offset's curve (`of`). A
    cam drawn and solved there comes across as it is:
    `ProfileSegment::from_sketch(&sketch, id)`, with gcs re-exported as
    `multibody::gcs`. `ProfileSegment::curve()` gives the segment as gcs's
    `curves::Curve`.
  - Lines, arcs and circles are worked out in closed form. The other
    curves are evaluated by gcs's own curve code: the nearest point to a
    roller and the lowest point under a face come from 64 samples a piece
    of the curve, refined to rounding. A hollow narrower than the samples
    are apart can be missed. A segment touches at one place at a time, so
    draw a curve that would touch twice at once (a wavy spline under a
    face) as two segments. They cost more than a circle's 0.1 µs a contact
    evaluation: a four-piece spline about 2–4 µs, its samples worked out
    once when the profile is first met.
  - A profile touches a point (a knife edge), a sphere (a ball roller,
    centred in the cam's plane), a cylinder (a roller, its axis along the
    profile marker's Z), a plane (a flat-faced follower, its normal taken
    in the cam's plane) or another profile (below). A profile against a
    capsule or a box is `contact_unsupported`.
  - A cylinder roller meets the outline at both its ends, each end's
    circle as a ball's disc, the full law at each (a line contact, as a
    cylinder lying on a plane): under the same load it sinks half as far
    as a ball. A roller misaligned on its follower, its axis a little off
    the profile's Z, presses one end deeper, `k·h·sin ψ` more than the
    other for a linear law; one across the profile's plane (more than 60°
    off) is `degenerate_force`. An outline that does not close, a
    segment that is not one of those curves, a closed curve among others,
    or a spline whose knots do not fit its control points, is
    `bad_force_element`.
  - It gives one contact point per segment and one per corner. Each
    carries force only in its own region: a segment where the follower's
    nearest point lies inside it, a corner where it is nearest on both
    sides. So a tangent join hands the contact on without counting it
    twice, a roller in a concave notch presses on both flanks, and a face
    rests on the outline's lowest points.
  - **Profile against profile**: two outlines in parallel planes, as a
    planar mechanism has them (Inventor's 2D contact, SolidWorks Motion's
    curve-to-curve contact, Adams' curve-to-curve contact). It covers a
    Geneva wheel and its pin, a ratchet and its pawl, gear teeth, and a
    cam driving a profiled follower.
    - The second profile is carried into the first's plane, turned over
      where the markers' Z axes are opposite. The contact acts at the
      height midway between the two markers.
    - Candidates: every corner of either outline against the other
      outline, and every pair of pieces along their common normal. Two
      lines meet only at corners, so a face pressed flat on a face is
      carried by the corners at its ends.
    - A corner carries where it faces its push. A pair carries where both
      of its points lie within their pieces, and, when they overlap, each
      lies inside the other outline with the other piece the nearest
      feature there. An outline pressed into another is pushed out through
      the nearest side, never across it.
    - Lines, arcs and circles meet in closed form. gcs's other curves are
      searched over their samples as above. A curve against a curve is
      searched near its sample lying deepest in the other, each probe a
      nearest-point search on the other.
    - Pieces whose circles lie farther apart than a piece's size are not
      searched: a NURBS circle against a NURBS cam costs about 0.5 ms a
      step, a NURBS pin in a Geneva wheel about 0.1 ms.
    - A circle drawn as a profile rides a cam exactly as the sphere roller
      of its radius does (to 1e-15 m).
    - Planes more than 60° apart are `degenerate_force`. A smaller tilt
      projects the second outline onto the first's plane: the derivative
      steps of the static and modal solves make such tilts.
  - Friction, rolling and spin act as on any contact.
  - A static sweep follows the cam down as well as up. Where the cam
    falls away, the solve starts with the follower clear of it and
    settles back onto it (§4).
- **Step size**: a stiff contact is what sizes the step. With error
  control the integrator locates contact events: every contact begins and
  ends on a step boundary to within `error_tol`, and a closing contact
  deepens at most threefold per step, so a fast part cannot step through
  a thin one (a ball at 20 m/s bounces off a 2 mm plate at the default
  settings). On a bouncing ball at `k = 1e8` the worst energy error over
  three bounces, relative to the drop energy, is 2.2e-3 at the default
  `error_tol` (1e-6), 2.8e-4 at **1e-8** (the recommended figure for
  contact work) and 1.8e-5 at 1e-10. Use the softest stiffness your
  application tolerates, and tighten the tolerance rather than reaching
  for α. A fixed step (`HhtSettings::fixed`) locates nothing: size it for
  the fastest approach and the stiffest contact.
- Exports: contact has no MJCF counterpart in this crate's export (MuJoCo's
  soft contact is a different model), so a system with contact is
  `mjcf_unsupported`.
- Cross-check: on linear contacts mapped onto MuJoCo's soft contact
  (`tests/tier_c/README.md`), restitution, contact duration, impact
  velocities, the sliding-to-rolling transition and a slide distance agree
  with MuJoCo to 1e-3 relative (a Hertzian contact, which MuJoCo cannot
  express, is compared through an energy-equivalent linear spring). One
  convention to know: the force acts in
  the middle of the overlap, so a ball resting at penetration `δ` rolls on
  the radius `r − δ/2`.

## 5c. Joint limits (end stops)

`ForceElement::JointLimit` puts end stops on one coordinate of a joint
(`slot`: the rotation of a revolute, cylindrical or planar joint, the
translation of a prismatic or cylindrical one). It is Adams' `BISTOP`,
which is how the commercial tools' joint limits behave in a dynamic run.

- **Law**: between `lower` and `upper` the joint is free. Past either
  stop, the overshoot `d` meets the contact's `Impact` law,
  `max(0, k·dᵉ + c·ḋ·STEP(d, 0, 0, d_damp, 1))`, as a torque (rotation)
  or force (translation) along the coordinate that pushes it back.
  - `impact` takes the coordinate's units: N·m/radᵉ, N·m·s/rad and rad on
    a rotation.
  - Either end may be `None` (open).
  - Rotation is unwrapped across turns, so a stop at 3π is one and a half
    turns on.
- **A CAD pair's limits in one call**: `System::add_joint_limit(id, joint,
  slot, lower, upper, impact)` adds the element named after its joint
  ("<joint> limit") and checks it as it goes in, with the codes
  `validate` would give: the joint is there and has the coordinate, the
  stops are finite and in order, the law is usable. Add the joint first.
- **Sizing a stop**: `Impact::linear_stop(inertia, frequency_hz,
  damping_ratio)` gives a linear law from what the stop holds: the
  moving part's mass on a slide (kg) or its moment of inertia about a
  hinge's axis (kg·m²). Undamped it rings at `frequency_hz`,
  `k = I·ω²`, and damped at `c = 2ζ·I·ω`. A stop some ten times
  faster than the motion it ends reads as rigid without making the
  integrator crawl. A `ζ` of 0.1–0.5 takes up most of the impact. There
  is no one default: the stiffness that suits a watch hand would hold
  an excavator arm like a rubber band.
- **A force, not a constraint.** A stop is as stiff as you make it, and it
  is not a kinematic range. Holding a coordinate inside its range while
  you place or drag parts is a placement constraint, and that is
  `gcs`'s (§1). In a kinematic study a driven joint simply runs into
  the stop, and the driver's effort shows the stop's push.
- **Damping and restitution**: as with contact, the force is held at zero,
  so a damped stop lets go when `k·d + c·ḋ` reaches zero, before the
  overshoot closes. The restitution of a linear stop is
  `exp(−(β/ω)·(π − atan(2βω/(ω² − β²))))` with `β = c/(2m)` and
  `ω = √(k/m − β²)`, which is above the textbook `exp(−βπ/ω)`.
- **Results**: every frame lists the stops' loads (`ResultFrame::limits`,
  `DynamicFrame::limits`, `StaticEquilibrium::limits`). Each `LimitLoad`
  gives the coordinate, the signed overshoot (positive past the upper
  stop, negative past the lower) and the effort along the coordinate. The
  CSV columns are `e{id}.{q,overshoot,effort}`. The stored energy joins
  `Energy::elastic`.
- **Step size**: with error control the integrator watches the stops as it
  watches contact points, so first touch and release fall on step
  boundaries. A slider at 20 m/s on a stop it spends 1.4 ms on rebounds
  to 1.7e-4 at the default settings with 10 ms outputs. A fixed step
  locates nothing.
- Exports: MuJoCo's joint `range` is a solver constraint, so a system
  with joint limits is `mjcf_unsupported`.
- Cross-check (`tests/tier_c/README.md`): a slider and an arm bouncing off
  damped stops agree with MuJoCo's joint range and with Chrono's lock-joint
  limit to ≤ 3.2e-4 (restitution, time on the stop). A pendulum stopped
  under gravity agrees with Chrono to ≤ 3.7e-5. MuJoCo's limit cancels
  gravity along the coordinate while on the stop, so that case is not
  compared with it.

## 5d. Modal analysis

`modal_analysis(sys, time, state)` linearizes the mechanism about a static
equilibrium and returns its modes: Adams/Linear's `LINEAR/EIGENSOL`. Pass
the `time` and `state` that `static_equilibrium` returns, or run a study
with `Analysis::Modal`. A pose the joints do not hold, or one where the
loads do not balance, is `not_in_equilibrium`.

- **Coordinates**: the motions the joints allow at the pose, one per
  degree of freedom (an orthonormal basis of the constraint Jacobian's
  null space). Drivers hold their joints, as Adams' motions do in a
  linear analysis. Redundant joints are fine.
- **What enters**:
  - Gravity, springs, dampers, bushings, joint spring-dampers and
    function forces.
  - Contacts and joint stops, with their penalty stiffness at the
    equilibrium overlap and their damping.
  - The constraint forces holding the equilibrium, as geometric
    stiffness: that is what makes a pendulum swing at `√(mgL/I)`.
  - **Friction does not enter**: it carries nothing at rest, and its
    curve leaves zero slip with zero slope. So a pose that only friction
    holds is not an equilibrium here.
- **The numbers**: `linearize` gives the reduced mass, damping and
  stiffness matrices and the basis (`Linearization`). The stiffness and
  damping are numerical derivatives at rest (Ridders' extrapolation). Their
  steps stay where every contact point and stop is as loaded as at the
  equilibrium, so even a contact sinking 0.2 µm keeps its slope.
- **Modes** (`Mode`), lowest frequency first:
  - Each has the eigenvalue `s = real + i·imag` (the motion goes as
    `e^{st}`), the undamped natural frequency `|s|/2π` in Hz, and the
    damping ratio `−real/|s|`.
  - A complex pair is reported once.
  - A real eigenvalue is a mode of its own: an overdamped motion, or with
    `real > 0` and damping ratio −1 the growth away from an unstable
    equilibrium.
  - A motion nothing restrains has a double zero eigenvalue: two modes at
    0 Hz. Eigenvalues below 1e-6 of the largest count as zero.
- **Shapes**: per free body, the complex amplitude of its displacement
  (`ModeShape`: linear m, angular rad, world frame, about the body
  origin). They are scaled to unit modal mass and phased so their largest
  component is real and positive. An undamped mode's shape is real. The
  shapes of a repeated frequency are mass-orthogonal.
- **Results**: `ResultFrame::modes` on every frame of a modal study. The
  CSV columns are `mode{k}.hz` and `mode{k}.zeta`, as many as the frame
  with the most modes has, `NaN` past a frame's own.

**In motion** (`modal_analysis_in_motion(sys, frame, reference)`): Adams'
`LINEAR` at an instant of a run. Rotor whirl and the Campbell diagram
need this.
- Pass a moving `DynamicFrame`, from `simulate`, `dynamic_ic` or
  `forward_dynamics`. A dynamic study with `modes: Some(reference)` does
  this at every output frame, so a run-up gives frequency against speed.
- The linearization includes what motion adds: the gyroscopic coupling
  (in the damping matrix) and centrifugal stiffening or softening (in the
  stiffness). A displacement also carries the velocity change the joints
  impose with it.
- **The reference frame**: the eigenvalues are the motion's own when the
  motion is steady in the frame its perturbations are measured in.
  - `ReferenceFrame::Inertial` suits a rotor spinning about a fixed axis or
    a sleeping top, giving forward and backward whirl in the world.
  - `ReferenceFrame::Body { body }` measures in a frame turning with that
    body. Use it for a mechanism carried round by a driven shaft. A
    pendulum on the shaft then shows its centrifugal stiffening and its
    Coriolis-split frequencies.
  - At an arbitrary instant of a transient the result is the instantaneous
    linearization, as in Adams.
- There is no equilibrium gate in motion. Friction is left out, as at rest.

**Energy distribution** (`energy_distribution(sys, state, &modal)`):
Adams/Linear's `KINETIC`, `STRAIN` and `DISSIPAT` tables for a static
modal analysis of the same system and state. Per mode, a `ModeEnergy` gives
shares of the mode's total (× 100 for Adams' percentages):
- `kinetic`: per free body, its share of the kinetic energy. It is split
  into its centre of mass's motion along world x, y and z and its
  rotation's inertia terms xx, yy, zz, xy, xz and yz (world frame, about
  the centre of mass; a cross term may be negative).
- `strain`: gravity's and each force element's share of the stored
  energy, `None` for a mode at 0 Hz. A share can be negative, such as
  gravity's on an inverted pendulum that a spring holds up.
- `dissipation`: each force element's share of the energy its damping
  takes out of the mode, `None` when nothing damps it.

Which part moves in a mode, and which spring or damper to change to move
or damp it, can be read off these tables.
- A complex shape's energies are the sum of its real and imaginary parts':
  the cycle average, independent of the mode's phase and scale.
- **Strain** is the second derivative of each load's potential along the
  mode, taken along the motion the mechanism would coast through from that
  shape with no load at all.
  - A load in balance on its own stores the same along any path.
  - One that is not, such as a preloaded spring holding a weight off its
    hanging pose, stores an amount that depends on the path at second
    order.
  - The coasting motion is the path that does not depend on the
    coordinates, on the bodies' origins or on the units. A model in joint
    coordinates gets the same shares when it adds `∇V·q̈`, with `q̈` the
    coasting acceleration, to its Hessian.
  - The shares add up to the mode's stiffness `φᴴ·K·φ`. A preloaded
    spring's geometric stiffness (a stretched spring across a slider, `T/l`)
    is its own.
- An analysis of another system or of other motions is `state_mismatch`.
  The shapes of a repeated frequency are any mass-orthogonal pair, so their
  shares are those of that pair.
- **In a study**: `Analysis::Modal { energy: true }` puts the distribution
  on every frame (`ResultFrame::mode_energy`, in the order of `modes`).
  The CSV columns per mode are `mode{k}.kinetic.b{id}`,
  `mode{k}.strain.gravity`, `mode{k}.strain.e{id}` and
  `mode{k}.dissipation.e{id}`, `NaN` where a mode stores or dissipates
  nothing. Without `energy` (the default, and `{"kind": "modal"}` in a
  document) nothing is computed for it.

**Linear plants** (`linear_plant(sys, time, state, inputs, outputs)`):
Adams/Linear's `STATEMAT`, the state-space model `ẋ = A·x + B·u`,
`y = C·x + D·u` about a static equilibrium, for control design.
- **Inputs** (`PlantInput`), each a load per unit input:
  - `JointEffort { joint, slot }`: an effort along a joint coordinate, as a
    motor's.
  - `Force { marker, direction }`: a force along a world direction at the
    marker's origin.
  - `Torque { marker, direction }`: a torque on the marker's body.
- **Outputs**: any measure (`Argument`, §3). A joint coordinate's row of
  `C` is exact; the others are differenced along the bodies they read.
- **States**: `x = (z, ż)` along the linearization's basis, so they are
  not joint angles. Transfer functions do not depend on the choice.
  Everything is a deviation from the operating point, and `D = 0`.
- **Frequency response**: `Plant::frequency_response(ω)` gives
  `C·(iω·I − A)⁻¹·B + D` per output and input as `[re, im]`, the numbers
  of a Bode plot (Adams/Vibration's transfer functions). At `ω = 0` it is
  the static gain.
- **In motion** (`linear_plant_in_motion(sys, frame, reference, inputs,
  outputs)`): the plant about a steady motion, such as a rotor at speed or
  a mechanism on a driven shaft. It is built on the linearization in
  motion and its `ReferenceFrame`.
  - A displacement carries the velocity change the joints impose with it.
  - A rotation's rate drifts with the spin.
  - A rate output reads both. So a tilted top spinning about its own axis
    has a still tip, as it should.
  - In a turning frame, give it inputs that turn with the frame, such as
    joint efforts.
- **In a study**: `Analysis::LinearPlant` puts a `PlantFrame` on every
  frame, with `A, B, C, D` and the response at the study's frequencies.
  The CSV columns are `plant.y{o}.u{i}@{ω}.re` and `.im`, so one run tables
  how the plant changes over a quasi-static sweep or a run-up. A negative
  or non-finite frequency is `bad_study`.
- **To MATLAB or Octave** (Adams/Linear `STATEMAT` with
  `FORMAT=MATLAB`): `Plant::to_matlab()` writes a script that defines
  `A`, `B`, `C`, `D` and the names and SI units of the inputs, outputs
  and states, ready for
  `ss(A, B, C, D, 'InputName', inputs, 'OutputName', outputs, 'StateName', states)`.
  - Every number reads back to the same bits.
  - A study frame writes the same with `PlantFrame::to_matlab(time,
    inputs, outputs)`, its inputs and outputs from the study's analysis.
  - `matlab_script` writes one from the bare matrices.
- A plant also serializes, so its matrices can go to any other tool.
  Inputs or outputs on missing joints or markers are
  `dangling_joint` / `dangling_marker`, a coordinate the joint lacks is
  `slot_unsupported`, and a zero direction is `bad_plant`.

**Vibration** (Adams/Vibration), on a `Plant`:
- **Forced response**: `forced_response(ω, amplitudes)`. Inputs
  oscillating at `ω` with complex amplitudes `u` (amplitude and phase,
  `Re(u·e^{iωt})`) drive the outputs at `G(iω)·u`.
- **Spectral density**: `output_psd(ω, S_u)` is `G·S_u·Gᴴ`, from the
  inputs' spectral density matrix (their power spectral densities on the
  diagonal, their cross spectra off it, Hermitian) to the outputs'.
- **Random response over a band**: `random_response(frequencies,
  densities)` gives a `RandomResponse` holding:
  - the outputs' density matrix at each frequency;
  - their covariance `∫ Re S_y dω`, by the trapezoid rule on the grid;
  - their RMS values.
  Densities are one-sided, per rad/s (a density per Hz is `S_f/2π` per
  rad/s).
- **White noise, exactly**: `white_noise_covariance(W)` gives the outputs'
  steady covariance for inputs with `E[u(t)·u(t+τ)ᵀ] = W·δ(τ)`. It solves
  the Lyapunov equation `A·P + P·Aᵀ + B·W·Bᵀ = 0` by Smith's doubling, so
  there is no band and no grid.
  - A one-sided density `S` per rad/s is `W = π·S`, and one per Hz is
    `W = S/2`.
  - `white_noise_response(frequencies, W)` adds the outputs' densities
    `G·(W/π)·Gᴴ` at the frequencies given, as a `RandomResponse`.
  - A mode that does not decay (undamped, free or unstable) has no
    steady response: `unbounded_response`.
- **In a study**: `Analysis::LinearPlant` with `random` gives every
  frame's `PlantFrame::random`:
  - `RandomInput::WhiteNoise { intensity }`: the exact covariance and RMS
    values, and the densities at the study's frequencies
    (`white_noise_response`);
  - `RandomInput::Spectrum { densities }`, one matrix per study frequency
    (which must then ascend): the band's densities, covariance and RMS
    values (`random_response`).
  The CSV columns are each output's power spectral density
  `plant.y{o}.psd@{ω}` and its RMS value `plant.y{o}.rms`. Inputs that do
  not fit are `bad_plant` before anything is solved, and a frame whose
  plant does not settle stops the study with `unbounded_response`.
- Sizes that do not match the plant's inputs, a density that is not
  Hermitian or has a negative diagonal, a white-noise intensity that is
  not symmetric or has a negative diagonal, a grid that does not ascend,
  and a negative frequency are `bad_plant`.

## 6. Redundancy

Real assemblies are over-constrained (a planar linkage built from 3D
joints carries redundant equations). The crate detects them, keeps
solving, lists them (`StudyResult::redundant`, `KinematicFrame::redundant`,
`diagnose`) and marks every affected reaction: `unique == false`, with
`Reaction::indeterminate` the wrench directions whose split between joints
the model cannot determine. Present those loads accordingly.

A static equilibrium's multipliers are what the joints carry when the
system is released at rest from it. That is the balance of the loads
weighed by the parts' inertia, so it does not depend on units. Where
equations are redundant, the load is split among them at least norm. A
joint axis a hair off its line, as CAD data often carries one (1e-12 to
1e-8 rad), changes neither the reactions nor the redundancy reported.

## 7. Failures

Every failure is an `MbdError { code, detail, hint }`, never a panic. The
codes are stable strings (`codes::*`):

| Code | Meaning |
|---|---|
| `dangling_body` / `dangling_marker` / `dangling_joint` | a reference to something not in the system |
| `duplicate_id` / `duplicate_driver` | an id used twice / two drivers on one joint slot |
| `bad_mass_properties` | a free body without positive finite mass |
| `slot_unsupported` | a driver / measure on a coordinate the joint kind lacks |
| `bad_driver_profile` / `bad_coupler` / `bad_force_element` / `bad_sensor` | unusable element data |
| `inconsistent_weld` | fixed joints that cannot all hold |
| `kinematics_not_converged` | the position solve failed (names conflicting equations) |
| `underdetermined_motion` | a kinematic study with free degrees of freedom |
| `kinematic_singular` | a lock-up / toggle position, or over-prescribing drivers |
| `dynamics_singular` | inconsistent dynamics equations, or a load nothing resists |
| `static_not_converged` | no static equilibrium found from the seed |
| `degenerate_force` | a force element without a line of action |
| `bad_integrator_settings` / `integration_failed` | integrator data / a step that cannot complete |
| `bad_time_grid` / `bad_study` | unusable output times or study data |
| `state_mismatch` | a state or multipliers from another system |
| `friction_unsupported` | friction on a joint kind without a friction model, or two friction elements on one joint |
| `friction_not_converged` | the friction load and the reaction it reads never settled |
| `contact_unsupported` | a contact between two geometries with no contact model |
| `not_in_equilibrium` / `modal_not_converged` | a modal analysis away from a static equilibrium / an eigenvalue iteration that did not settle |
| `bad_plant` | a linear plant's input with a zero or non-finite direction; a vibration input that does not fit the plant |
| `unbounded_response` | a plant's steady random response has no bound: a mode does not decay, or the inputs feed straight through |
| `asmt_unsupported` / `mjcf_unsupported` | the OndselSolver `.asmt` / MuJoCo MJCF export cannot represent the input |

## 8. Determinism and serialization

Tables are `BTreeMap`s keyed by stable ids: equation numbering, results
and serialized bytes depend only on the input. The same input gives the
same trajectory, bit for bit. `System`, `Study` and `StudyResult` all
serialize; enable `serde_json`'s `float_roundtrip` feature if you need
exact float round trips through JSON.

## 9. Adapter checklist

1. One `Body` per rigid part (or merge welded groups); mass properties in
   SI about the center of mass, in the part axes.
2. Two markers per mate at the mate frame, each in its own body's frame;
   pick the `JointKind` per §3.
3. Motors → `Driver`s, or `JointEffort`s where the motor gives a torque
   rather than a motion (§3); gears, belts, rack-and-pinion and screws →
   `Coupler`s (§3); springs, loads, gravity → force elements (a spring on
   a mate's own motion → `JointSpringDamper`); bearing friction →
   `JointFriction` (§5a); contact → `Contact` (§5b); a pair's limits →
   `add_joint_limit` (§5c).
4. `sys.validate()` and surface `MbdError` codes to your users.
5. Describe the analysis as a `Study`, `run_study`, map `StudyResult` back
   onto your parts and mates (keep your own id lookup, as the sample's
   `Lookup` does).

## 10. Stability

The public API is what `lib.rs` re-exports. Until 1.0, breaking changes
are listed in `CHANGELOG.md`; documents (`System`, `Study`) add fields
with serde defaults so older documents keep loading.
