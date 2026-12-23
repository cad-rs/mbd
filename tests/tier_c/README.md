# Tier C: MuJoCo and Chrono cross-check

`tests/tier_c.rs` runs `simulate` on the cases in `cases.rs` and compares
body poses and energy against MuJoCo, an independent engine with a
different formulation (minimal coordinates, recursive dynamics) and
integrator (RK4, fixed 0.1 ms step). The systems reach MuJoCo through this
crate's MJCF export (`write_mjcf`). It is a tolerance-level sanity check,
not an alignment (roadmap §6): loops are closed in MuJoCo by soft `connect`
equalities, so the four-bar agrees to the equality stiffness only.

The references are the committed `<case>.json` files; `cargo test` never
needs Python, MuJoCo, Chrono or Octave.

## Regenerating

Python via [uv](https://docs.astral.sh/uv/) (no global install needed):

```sh
cargo run --example tier_c -- export <dir>
uv run --with mujoco python tests/tier_c/run_mujoco.py <dir> tests/tier_c
cargo test --test tier_c -- --nocapture   # prints the worst deviations
```

The Chrono references (`chrono/`, see below) need PyChrono, which is
published only on conda's `projectchrono` channel (the `pychrono` on PyPI
is an unrelated package). With
[micromamba](https://mamba.readthedocs.io/) — on Windows give the root
and the environment a short path: the package's deepest files pass the
260-character path limit under a deep folder and fail to extract:

```sh
micromamba create -r <root> -p <env> -c projectchrono -c conda-forge pychrono=10.0.0 python=3.12
<env>/python -I tests/tier_c/run_chrono.py <dir> tests/tier_c/chrono
```

The export writes the Chrono scenes (`<case>.chrono.json`, listed in
`chrono.txt`) next to the MJCF files; the twenty-three cases take about
twelve minutes, most of it the four cams and the Geneva drive.

## What is compared

Per body `b{id}` and output time: the body-frame origin (`xpos`) and
orientation (`xquat`, `w x y z`), world frame; per output time MuJoCo's
potential + kinetic energy (gravity `−m·g·x_com`, joint and tendon springs
`½·k·(q − q₀)²`) against `energy()`. The worst deviations and the MuJoCo
version are printed by the test.

## The friction case

`rubbing_pendulum` is the one case whose two engines model the same
physics differently: this crate's joint friction is a regularized Stribeck
curve of the slip, MuJoCo's `frictionloss` is a Coulomb constraint its
solver resolves. Only load-independent friction (every arm zero) maps onto
`frictionloss` at all, and the comparison checks the torque's size and
sign through a reversal — not the regularization: over one second the
friction takes 0.3 J out of the pendulum in both engines and the
trajectories part by 3.6e-3 rad (5.4e-4 J). The friction model itself is
checked against closed forms in `tests/friction_benchmarks.rs`, which is
where its accuracy claims live. Its case limits in `cases.rs` are set
from the observed deviation, not from integration error.

## The joint-effort case

`motor_on_arm` exports `JointEffort` as MuJoCo `general` actuators with
an affine bias and no control. The arm hangs from its hinge on a return
torque affine in the hinge angle. The arm holds that hinge's marker 1, so
the coordinate's sign and zero both differ from MuJoCo's. The motor at the
arm's tip spins an unbalanced rotor up along a DC motor's torque–speed
line and turns the arm back as it does. Neither effort is a potential: the
motor's 4.3 J of work over the two seconds shows in both engines' energy
alike.

## Observed

MuJoCo 4.0.1 (RK4, 0.1 ms) against this crate at a 1e-10 local tolerance:
worst ≤ 2.5e-6 m and ≤ 8.9e-5 rad (the slender spatial-chain link spinning
about its own axis; everything else ≤ 4.5e-6 rad), energy ≤ 1.4e-6 J. MuJoCo's
RK4 holds the energy to 1e-14, so the remaining difference is this crate's
integration error at 1e-10 — the practical floor of its index-3 scheme
(tighter tolerances hit rounding, `ε/h` in the velocities). The limits in
`cases.rs` keep ≥ 4x headroom.

`tier_c_runge_kutta_matches_mujoco` runs every case by Dormand–Prince 5(4)
instead (`simulate_runge_kutta`, the same 1e-10 tolerance, the same
limits). Fifth order lands far closer to MuJoCo:

| case | Dormand–Prince vs MuJoCo | HHT-α vs MuJoCo | steps (evaluations) |
|---|---|---|---|
| `double_pendulum` | 7.7e-11 m, 5.1e-10 rad | 1.5e-7 m, 1.0e-6 rad | 499 (3 007) |
| `spatial_chain` | 7.1e-10 m, 2.5e-8 rad | 2.5e-6 m, 8.9e-5 rad | 633 (3 799) |
| `tumbler` | 2.6e-11 m, 9.1e-10 rad | 1.5e-7 m, 1.5e-6 rad | 601 (3 607) |
| `cart_pendulum` | 1.9e-7 m, 7.9e-7 rad | 2.6e-7 m, 1.4e-6 rad | 630 (3 835) |
| `four_bar` | 1.2e-9 m, 1.2e-8 rad | 4.4e-7 m, 4.4e-6 rad | 302 (1 813) |
| `rubbing_pendulum` | 3.6e-3 rad | 3.6e-3 rad | 170 (1 081) |
| `motor_on_arm` | 1.3e-11 m, 4.8e-10 rad | 8.1e-8 m, 3.9e-7 rad | 754 (4 573) |

The rubbing pendulum's figure is the friction models' difference (above).
The cart pendulum's is closer to MuJoCo's own: its stiff damper takes
MuJoCo's RK4 at 0.1 ms near its limit.

## Against Chrono

`tier_c_matches_chrono` runs the same cases, `rubbing_pendulum` and
`motor_on_arm` aside, against Project Chrono 10.0.0, to the same limits.
Chrono has no joint friction, the scenes here carry no joint efforts, and
a scripted torque would only restate this crate's law.
Chrono is a third formulation: maximal coordinates like this crate's, but
its own index-3 HHT integrator (α = −0.2, 50 µs, a sparse QR solve) and its
own joint and spring elements.

**Mapping** (`cases::chrono_scene` → `run_chrono.py`): each body is a
`ChBodyAuxRef`, whose reference frame is the body origin, with the centre
of mass and the principal inertia off it. Revolute, prismatic and
spherical joints are Chrono's lock joints, initialized at both markers'
world frames. A joint spring-damper is the lock joint's own spring-damper
on its free coordinate, and a point-to-point spring-damper is a
`ChLinkTSDA`. Drivers, other joint kinds and other force elements are
refused, and so are preloads and a joint spring's nonzero free value; no
case has any of them. The four-bar's redundant loop constraints are left
to the QR solve, which handles them.

Two details of Chrono's start matter:
- **The starting accelerations.** HHT starts from the accelerations the
  state holds, and those are zero until something solves for them. A
  zero start costs a first-order error over the whole run: the deviations
  were 1e-5–1e-4 m and halved with the step. The runner solves for them
  with an assembly at the acceleration level.
- **That assembly also moves the velocities** on by the accelerations over
  1 µs. The tumbler's spin moved by 1e-5 rad/s, which turned into
  4e-6 rad. The runner puts the velocities back.

**Observed**, against this crate at 1e-10: ≤ 2.6e-6 m, ≤ 9.4e-5 rad (the
spatial chain again; everything else ≤ 4.8e-6 rad) and ≤ 1.4e-6 J. These
are the MuJoCo figures, to within their last digit. Chrono and MuJoCo
agree with each other more closely than either does with this crate: to
≤ 1.5e-7 m, 5.6e-6 rad and 8.9e-7 J, and to 1.8e-8 m on the double
pendulum. Two independent integrators, RK4 on minimal coordinates and
HHT on maximal ones, land on the same trajectories. That supports the
reading above: what remains is this crate's integration error at 1e-10.
Going from a 100 µs step to the 50 µs one moved Chrono's trajectories
by ≤ 4.6e-7 m. The convergence is second order, so the 50 µs run is
within about 1.5e-7 m of converged.

## Contact (M5-3)

`tier_c_contact_matches_mujoco_macroscopically` runs the contact scenes
(`cases::contact_cases`) in both engines. This crate's contact is a
penalty force, MuJoCo's a soft constraint its solver resolves, so the
comparison is macroscopic: each case measures a few quantities the same
way on both engines' body tracks and compares them relatively.

**Mapping** (`cases::mjcf`; `write_mjcf` itself still refuses contact):
the system is exported without its contact elements, and each contact is
added as MuJoCo geoms at its markers (sphere, capsule, box, cylinder,
plane, mesh;
`contype = conaffinity = 0`) with an explicit `<pair>`. A convex
polyhedron is a mesh geom of its points: MuJoCo collides a mesh as its
convex hull, its vertices held in single precision (1.5e-9 m here), and
the mapping turns on its multi-point convex collision (`multiccd`) so a
face on a face rests on several points. A linear contact
`N = k·d + c·ḋ` becomes MuJoCo's direct spring-damper
`solref = (−k/m, −c/m)`, `m` the reduced mass of the two bodies, at an
impedance of 0.9999 (`solimp`): MuJoCo then enforces the contact
acceleration `−(k·d + c·ḋ)/m` — the same law, without this crate's damping
ramp at first touch (here 1 µm) and without a load-dependent resting
penetration. Friction is `condim = 3` with the dynamic coefficient,
elliptic cones, the friction dimensions sharing the normal's spring-damper
(a separate fast `solreffriction` made the contact chatter far more, see
below); rolling resistance
makes it `condim = 6` with the lever as MuJoCo's rolling coefficient, spin
friction `condim = 4` with its lever as the torsional one.

A Hertzian contact (`k·dᵉ`, `e ≠ 1`) has no exact MuJoCo counterpart:
MuJoCo's spring term is `K·d(r)²·r`, the impedance `d` a power of the
penetration no lower than 1 (lower powers are raised to 1 — a probe fitted
the force law at exponents 3.0 and 3.4 for powers 0.5 and 1.2), so it
reaches `rᵉ` only for `e ≥ 3`. The mapping linearizes it instead, at a
penetration `δ` the case names: `k_lin = 2·k·δᵉ⁻¹/(e + 1)` stores the
same energy there. At an impact's peak penetration both engines then
store the impact energy at the same depth and rebound alike; the contact
durations differ by the shapes of the laws — `hertz_impact`: this crate
5.100 ms (Hertz, `2.943·δ/v`), MuJoCo 5.444 ms (linear, `π·δ/v`), the
predicted ratio 1.067 — and are not compared.

| case | quantities | MuJoCo 4.0.1 vs this crate | tolerance |
|---|---|---|---|
| `sphere_impact` — a ball meets a plane at 1 m/s, no gravity, ζ ≈ 0.03 | restitution; contact duration | 3.7e-4; 1.5e-5 | 2e-3 |
| `sphere_collision` — 1 kg ball hits a resting 3 kg ball | the two velocities after | 7.5e-4; 2.2e-4 | 3e-3 |
| `rolling_sphere` — launched at 1 m/s without spin, μ = 0.3 | rolling speed; distance at 0.3 s | 4.8e-4; 2.4e-4 | 1.5e-3 |
| `sliding_box` — slides to rest from 1 m/s, μ = 0.3 | slide distance; time to 90 % of it | 3.3e-4; 7.9e-4 | 3e-3 |
| `rolling_resistance` — rolls at 1 m/s against a 2 mm lever, μ = 2 | speed after 0.5 s; distance | 4.7e-4; 3.8e-4 | 1.5e-3 |
| `sphere_box_edge` — glances off a fixed box's edge at 1 m/s, no gravity | speed after; deflection | 2.7e-4; 2.1e-4 | 1e-3 |
| `spinning_ball` — spins at 20 rad/s on the ground against a 2 mm spin lever | angle turned in 0.5 s; spin at the end | 2.6e-5; 3.2e-6 | 1.5e-3 |
| `capsule_on_box` — slides along its axis on a box's top from 1 m/s, μ = 0.3 | slide distance; time to 90 % of it | 1.0e-4; 4.2e-4 | 2e-3 |
| `box_on_box` — slides to rest on a bigger box's top from 1 m/s, μ = 0.3 | slide distance; time to 90 % of it | 3.3e-4; 7.9e-4 | 3e-3 |
| `house_slide` — a house-shaped convex polyhedron (square base, pentagon gables) slides to rest from 1 m/s, μ = 0.3 | slide distance; time to 90 % of it | 3.2e-4; 7.7e-4 | 3e-3 |
| `house_on_slab` — the same on an octagonal convex slab, two polyhedra face to face | slide distance; time to 90 % of it | 3.3e-4; 7.8e-4 | 3e-3 |
| `sphere_wedge_edge` — glances off a 60° convex wedge's edge at 1 m/s, no gravity | speed after; deflection | 2.7e-4; 2.1e-4 | 1e-3 |
| `cylinder_roll` — a solid cylinder lying across its path, launched at 1 m/s without spin, μ = 0.3: it slides, then rolls on its two rims | rolling speed; distance at 0.3 s | 2.9e-4; 2.3e-4 | 1e-3 |
| `cylinder_slide` — a cylinder standing on an end slides to rest from 1 m/s, μ = 0.3 | slide distance; time to 90 % of it | 9.1e-3; 1.8e-2 | 3e-2 |
| `hertz_impact` — a ball meets a plane at 1 m/s, undamped Hertz `e = 3/2` (linearized for MuJoCo) | restitution; peak penetration | 7.5e-5; 2.2e-5 | 5e-4 |

The deviations are the models', not integration error: this crate runs
the cases at `error_tol = 1e-9`, where every quantity is within 4e-5 of
its converged value (1e-11). (`sphere_box_edge` read 2.0e-4 and 1.5e-4
before the integrator located contact events: a 6e-5 integration error
then happened to point toward MuJoCo.)

The closed forms hold in both: contact duration `π/ω_d`, slide distance
`v₀²/(2μg)`, rolling at about `5/7` of the launch speed (`2/3` for the
cylinder). The rolling speed
shows the one convention that differs: this crate applies the contact
force in the middle of the overlap, so a ball resting at penetration `δ`
rolls on `r − δ/2` (0.713885 m/s here, against MuJoCo's 0.714227 on the
full radius); `tests/contact_benchmarks.rs` pins that closed form to 1e-6.

Three MuJoCo behaviours to know when reading these cases:
- MuJoCo shares **one elliptic friction cone** between sliding and rolling
  friction. With the rolling torque saturated at `lever·N`, little sliding
  friction is left, and at μ = 0.5 the ball cannot be kept rolling: it
  creeps (`v/(ω·r)` reaches 1.0046 in 0.5 s) and decelerates 1.2 % less
  than rolling resistance alone gives. This crate's sliding friction and
  rolling resistance are two independent laws (as in RecurDyn and the
  textbooks), so `rolling_resistance` uses μ = 2, where MuJoCo's coupling
  is down to 0.1 %, and compares the rolling resistance itself.
- MuJoCo's contact **chatters a little while friction is saturated**:
  the body hops by 0.1–0.6 mm and touches 45–80 % of the time (the
  sliding phase of `rolling_sphere`, `sliding_box`, `capsule_on_box`,
  all of `rolling_resistance` and `spinning_ball`). The impulses average
  out, which is why the macroscopic quantities agree. With a separate
  fast friction time constant (`solreffriction = 0.5 ms`, the first
  mapping) the hops reached 1–6 mm and the timing of the capsule's slide
  was off by 6e-3; the mapping now lets the friction dimensions share the
  normal's parameters. A cylinder standing on an end (MuJoCo rests it on
  three rim points a third of a turn apart, this crate on four) is off
  the ground for 51 % of its slide against the box's 47 %, and slides
  0.87 % farther than `v₀²/(2μg)`, the box 0.03 %. That was not traced
  further, so `cylinder_slide` has the loosest tolerance here.
- MuJoCo's **convex collider keeps at most four points of a face**, and
  not symmetrically. A box written as a mesh slides exactly as the box
  geom does (0.1700070 m both), and so does the house on its square
  base. A hexagonal prism sliding on its six bottom corners (as
  `prism_slide` below) rests on at most four of them in MuJoCo. It drifts
  1.8 mm sideways, turns 0.023 rad and slides 1.1 % farther than
  `v₀²/(2μg)`, 2.2 % at a tenth of the step; an octagonal one turns
  0.073 rad and slides 5 % farther. This crate and Chrono keep every
  corner and slide straight, so a face of more than four corners is
  compared with Chrono alone (`cases::wide_face_cases`).

The regeneration commands above cover these cases too (`cases.txt` lists
them; the runner is unchanged).

## Contact against Chrono

`tier_c_contact_matches_chrono_macroscopically` runs the contact cases
against Project Chrono 10.0.0's SMC contact, measured the same way.
Chrono's SMC contact is a penalty force like this crate's, so the laws
are the same, not mapped onto each other: Hooke `kn·δ + gn·m·δ̇` is the
linear law, and Hertz `√(R·δ)·kn·δ`, with the curvature radius `R` set to
1, is `k·δ^(3/2)`. A Hertz impact's contact duration is therefore
compared here, while the MuJoCo test only prints it.

**Mapping** (`cases::chrono_scene` writes a JSON scene,
`run_chrono.py` builds it): `ChSystemSMC` with Bullet collision and
material coefficients given directly (`UseMaterialProperties(false)`).
`kn = k`, and `gn = c/m`, because Chrono multiplies the damping by the
pair's effective mass `m` (the fixed ground is given a mass of 1e30).
Friction has no tangential spring; a tangential damping of `1e4/s · m`
saturates at `μ·N` above a few 1e-4 m/s of slip, which makes Chrono's
Coulomb friction a regularized one, like this crate's. A plane becomes a
20 m × 20 m box, 2 m thick, with its top face on the plane, and every
ground geometry is its own fixed body.

**Rolling and spin friction** exist only in Chrono's NSC
(complementarity) contact, so `rolling_resistance` and `spinning_ball`
run there: `ChSystemNSC`, the APGD cone solver, a 10 µs step. Chrono's
rolling and spinning friction coefficients are lengths, the torque being
the coefficient times the normal force, which is this crate's lever. The
normal is made compliant to match: a compliance `1/k` is a spring `k`
solved implicitly, and a damping factor `c/k` gives the damper `c`. Each
shape gets half the compliance, because Chrono adds the two shapes'
compliances (springs in series); with the full value on each, the ball
sank to twice the penetration. A resting ball then sits at this crate's
`mg/k` (49.90187 mm against 49.90193). Sliding, rolling and spin
friction are rigid there: Coulomb without a regularization. A rigid
normal instead let the initial penetration recover at Chrono's
0.6 m/s cap, which threw the ball 15 mm up.

Three Chrono details the runner works around:
- **The capsule's axis.** Chrono 10.0.0's Bullet capsule lies along its
  shape frame's Y axis, which is Bullet's convention, although the header
  says Z. The runner turns it onto the marker's Z. Without the turn, the
  capsule of `capsule_on_box` lay across its path and rolled away: 0.209 m
  instead of 0.170 m. A capsule standing upright on a box face finds no
  contact at all in Chrono; no case has one.
- **The collision margin.** Bullet rounds a box's edges and corners by
  its margin. Chrono's default of 1 cm turned `sphere_box_edge`'s
  deflection by 0.1 rad, and the error falls in proportion to the margin.
  The margin is also the depth up to which Bullet finds a contact by GJK
  on the shrunk shapes; beyond it, EPA takes over, and a ball rolling on
  a plane jittered and gained speed (2e-3 at a 1e-5 margin, contacts lost
  at 1e-7). So a box that is a box gets a 1e-6 margin and everything else
  keeps 1 cm. Box-box and capsule-box contact do not depend on it. A
  convex hull rounds by its margin as a box does, so it gets 1e-6 too.
- **The step.** Chrono evaluates a contact force once per step, from the
  step's start, so its accuracy is first order in the step. The runner
  uses 1 µs. Halving the step moves no quantity by more than 1.2e-5, so
  the deviations below are differences between the models: this crate's
  damping ramp at first touch, the two friction regularizations, and the
  force point.

| case | quantities | Chrono 10.0.0 vs this crate | tolerance |
|---|---|---|---|
| `sphere_impact` | restitution; contact duration | 3.6e-5; 2.3e-5 | 2e-4 |
| `sphere_collision` | the two velocities after | 8.5e-5; 2.5e-5 | 3e-4 |
| `rolling_sphere` | rolling speed; distance at 0.3 s | 6.1e-4; 3.9e-4 | 1.5e-3 |
| `sliding_box` | slide distance; time to 90 % of it | 4.6e-5; 9.2e-5 | 3e-4 |
| `sphere_box_edge` | speed after; deflection | 1.6e-5; 2.1e-5 | 2e-4 |
| `capsule_on_box` | slide distance; time to 90 % of it | 8.4e-5; 1.7e-4 | 5e-4 |
| `box_on_box` | slide distance; time to 90 % of it | 4.8e-5; 9.6e-5 | 3e-4 |
| `house_slide` (a convex hull) | slide distance; time to 90 % of it | 2.2e-5; 1.2e-4 | 5e-4 |
| `house_on_slab` (two convex hulls) | slide distance; time to 90 % of it | 1.0e-4; 4.4e-4 | 1.5e-3 |
| `sphere_wedge_edge` (a convex hull) | speed after; deflection | 1.9e-5; 2.2e-5 | 2e-4 |
| `cylinder_roll` | rolling speed; distance at 0.3 s | 1.9e-3; 7.7e-4 | 5e-3 |
| `cylinder_slide` | slide distance; time to 90 % of it | 5.6e-4; 8.9e-4 | 2e-3 |
| `prism_slide` (a hexagonal prism's hull, Chrono only) | slide distance; time to 90 % of it | 1.3e-4; 5.2e-4 | 1.5e-3 |
| `meshed_block_slide` (a closed triangle mesh, Chrono only) | slide distance; time to 90 % of it | 1.4e-5; 1.1e-4 | 5e-4 |

**Cylinders** are Chrono's `ChCollisionShapeCylinder`, which lies along
its shape frame's Z as this crate's does (the capsule does not), at the
1e-6 margin. Both cylinder cases deviate more than the box's:
- `cylinder_slide` (5.6e-4, the box 5e-5) mostly for a reason of this
  crate's. The cylinder stands on four rim points, but the friction
  moment (`μ·h/r = 0.6`) lifts the back one, and on the other three it
  tilts 21 times as far as the box (7.8e-4 rad on average; Chrono's
  tilts 2.2e-4). Its centre of mass, 0.1 m up, settles back by
  `0.1 · 7.8e-4 = 7.8e-5` m when it stops and stands up again, and its
  base slides `v₀²/(2μg)`. Chrono's, its own smaller settling taken out,
  slides 2e-4 beyond that. The tilt is the geometry's: the couple of a
  standing cylinder's rim points against tilting is the most a round
  footprint gives (`2·k·r²` on four points), and this one is twice as
  tall as it is wide.
- `cylinder_roll` (1.9e-3) for one of Chrono's: it rolls at 0.667705 m/s,
  faster than the `2/3` of a rigid cylinder, which no lever up to the
  radius gives; at a 1 cm margin it rolls faster still (0.668382). This
  crate rolls at the closed form on `r − δ/2` (0.666449 here,
  `tests/cylinder_benchmarks.rs` pins it to 1e-4) and MuJoCo at 0.666640.

**Meshes** (`cases::mesh_cases`, Chrono only: MuJoCo collides a mesh as
its convex hull). A mesh is Chrono's `ChTriangleMeshConnected` in a
`ChCollisionShapeTriangleMesh`: Bullet's BVH triangle mesh on a ground
body, GImpact on a moving one, at the 1e-6 margin. This crate's mesh law
is a pressure over the vertices' areas, Chrono's is points, so each case
names the area a Chrono point stands for and the scene multiplies the
pressure's stiffness and damping by it (`cases::chrono_scene_with`). For
`meshed_block_slide` that is a quarter of the block's bottom, as if it
rested on four corners; GImpact makes far more points than that, so the
block sits 0.9 µm deep in Chrono against 25 µm here, which the slide does
not feel.

A ball rolling on a static meshed floor was run once and is not among the
cases: it measures each engine's mesh rather than the two against each
other, and it is slow. The ball is `rolling_sphere`'s, launched at 1 m/s
without spin (μ = 0.3) on a plate whose top is a 0.5 mm lattice in a
1.2 cm strip along its path (14 000 vertices). Chrono took 66 minutes
for its 0.3 s and this crate 3 minutes.

| rolling speed (m/s) | |
|---|---|
| closed form `5/7·v₀`, on `R − δ/2` | 0.71389 |
| Chrono, the ball on a plane (`rolling_sphere`) | 0.71432 |
| Chrono, the ball on the meshed plate | 0.70464 |
| this crate, the meshed plate, undamped | 0.71387 |
| this crate, the meshed plate, damped as `rolling_sphere` | 0.67334 |

- **Chrono's triangle mesh** loses 1.4 % of the rolling speed against its
  own plane: the ball meets its many small triangles as points that come
  and go.
- **This crate's mesh, undamped**, rolls at the closed form to 2e-5
  (`tests/mesh_benchmarks.rs` pins it on a coarser floor).
- **Damped, it rolls 5.7 % slower.** A pressure law's damping pushes
  harder where the floor is being pressed, at the front of the patch,
  than where it is let go, at the back. That is rolling resistance, as a
  viscoelastic foundation has. A point contact on a plane stays at one
  depth and has none. Give a mesh the damping its material has, not a
  point contact's.
| `hertz_impact` (Hertz as is) | restitution; peak penetration; contact duration | 2.1e-6; 1.4e-5; 3.3e-5 | 2e-4 |
| `rolling_resistance` (NSC) | speed at the end; distance at 0.5 s | 7.9e-4; 7.4e-4 | 2e-3 |
| `spinning_ball` (NSC) | angle turned; spin at the end | 1.3e-5; 1.5e-5 | 2e-4 |

The rolling speed is the force point again. This crate rolls a resting
ball on `r − δ/2`, 5.6e-4 below the full radius, and Chrono applies the
force at the ball's surface (0.714322 m/s, against 5/7 = 0.714286 on the
full radius).

`rolling_resistance` is the one case where Chrono's model shows, much as
MuJoCo's does. Chrono's NSC contact projects the rolling friction
together with the sliding friction and the normal, and the ball keeps
slipping forward at its contact point: 1.35e-3 m/s at μ = 2, while it
rides 0.04 mm high. Setting up that slip at the start moves 6.7e-4 m/s
from spin into speed, and that is the whole difference. The
deceleration itself, fitted over 0.1–0.5 s, matches the closed form
`lever·g·r/(I/m + r²)` to 0.06 %, and this crate's matches it to 0.03 %.
The slip fades as the sliding friction grows: 9.7e-4 m/s at μ = 10 and
1.9e-4 at μ = 100. The difference also moves with the step, by 1e-4
between 20 µs and 2 µs. Spin friction does not couple: `spinning_ball`
agrees to 1.5e-5 at every step.

## Joint limits

Three cases put a linear stop (`JointLimit`, Adams `BISTOP`) on a joint.
They are measured like the contact cases and run against both engines.
`slider_stop` is a slider hitting a stop at 1 m/s, and `hinge_stop` an arm
turning at 5 rad/s onto a stop, both without gravity and damped to
ζ = 0.1. The arm's centre of mass is 0.3 m out and it starts at 0.4 rad,
which checks the rotation's mapping: the coordinate's zero, its sign and
the inertia about the hinge. `pendulum_stop` is a pendulum released from
horizontal that swings onto a stop under gravity.

**MuJoCo** (`cases::mjcf`): the stop becomes the joint's `range`, with the
direct `solreflimit = (−k/I, −c/I)` (`I` the inertia along the
coordinate) at impedance 0.9999.
- MuJoCo's joint coordinate is zero at the exported pose, so the stops
  are shifted by this crate's value there. They are also turned round
  when the child body holds marker 1.
- The exporter carries initial velocities on free bodies only, so a
  jointed body's goes into the keyframe as its joint's rate.
- MuJoCo's limit sets the coordinate's acceleration to `−(k·d + c·ḋ)/I`
  on the stop, so it cancels every other load along the coordinate there.
  Under gravity the pendulum stays on the stop about 4 % longer, so that case
  is printed for MuJoCo, not compared.

The same pass fixed the plain export: a joint spring's `springref` was
written in this crate's coordinate, not MuJoCo's. It did not show because
every exported spring so far was relaxed at zero, which is also where the
joint starts.

**Chrono** (`run_chrono.py`): the lock joint's own limit (`LimitZ`,
`LimitRz`) as a penalty only.
- Its spring starts a cushion before the limit's end, so an end one
  cushion past the stop puts the spring on the stop. Its law is then this
  crate's, force held at zero included.
- The lock joint measures marker 1 against marker 2, so the ends are
  negated and swapped.
- Even as a penalty, the limit brings unilateral constraints at its two
  ends. HHT's direct solve takes them as equalities and put the slider
  midway between the ends on the first step, so a system with limits runs
  on Chrono's NSC default (implicit Euler, 10 µs) with the APGD cone
  solver.
- Those hard ends work on the half-angle's sine, so an open end of
  −1e6 rad wrapped round to a lower end near −0.35 rad. That kicked the
  pendulum, which starts below it, with −1.7e4 N·m on the first step. A
  rotation's open end is therefore ±π.

| case | quantities | MuJoCo 4.0.1 | Chrono 10.0.0 | tolerances |
|---|---|---|---|---|
| `slider_stop` | restitution; time on the stop | 3.2e-4; 4.5e-6 | 6.9e-5; 5.4e-5 | 1e-3 / 3e-4 |
| `hinge_stop` | restitution; time on the stop | 1.0e-4; 7.3e-7 | 2.6e-5; 1.6e-5 | 5e-4 / 2e-4 |
| `pendulum_stop` | deepest past the stop; time on it; apex after the bounce | 4.6e-2; 3.8e-2; 6.7e-3 (printed) | 3.7e-5; 2.4e-5; 1.5e-5 | – / 2e-4 |

Both restitutions are 0.7441, the force-held-at-zero closed form that the
Tier A benchmark checks (`tests/limit_benchmarks.rs`). Halving Chrono's
step moves its figures by ≤ 1.5e-4.

The runner imports `pychrono.core` alone. The package's `__init__`
imports every module it ships, and one of them stops on a modal "Failed
loading SDL3 library" dialog.

## Cams against Chrono

Four cam cases (`cases::cam_cases`) run against Chrono only, since MuJoCo
has no cam geometry. A flywheel cam (2 kg, 0.02 kg·m² about its axis)
turns freely from 10 rad/s on a revolute. A follower (0.5 kg) on a
prismatic through the cam's axis is pressed onto it by gravity: a roller
of radius 10 mm or a flat face. The contact is linear (1e6 N/m, damped at
ζ = 0.3 on the follower) and frictionless. The cams:
- `cam_eccentric_roller`: a circle of radius 40 mm, 10 mm off the axis. Its
  roller stays on it.
- `cam_tangent_roller`: the tangent cam of `tests/cam_benchmarks.rs`.
  - It has a base arc of radius 40 mm, two tangent flanks and a nose arc
    of radius 15 mm, 50 mm out.
  - On the nose the cam asks −15 m/s² of the roller, more than gravity
    gives. So the roller leaves the nose, flies, and lands again.
- `cam_eccentric_flat`: the eccentric circle under a flat face.
- `cam_arc_flat`: a circular-arc cam under a flat face.
  - Its base and nose circles are the tangent cam's, joined by convex
    flank arcs of radius 80 mm, each internally tangent to both
    (`cases::arc_cam`).
  - Its arcs hand the face on at four smooth joins.
  - The face stays on it: the cam asks at most 5 m/s² of the follower.

The quantities, measured alike on both tracks: the highest lift and when
it comes, when the follower falls back through the middle of its travel,
where it ends, and when the cam has turned once (its speed changes as it
lifts the follower and takes the energy back).

**Chrono** (`run_chrono.py`): a cam profile becomes Chrono's 2D path,
`ChCollisionShapePath2D`, built from `ChLineSegment` and `ChLineArc`.
Chrono 10.0.0's Bullet has some limits here, found by experiment:
- It collides 2D paths with 2D paths only. A lone `ChCollisionShapeArc2D`
  is left out of the collision model with a warning, and a sphere against
  a path falls through. So the roller becomes a closed path of two half
  arcs.
- It takes a solid's outline clockwise. A disc listed counter-clockwise
  falls through a clockwise floor. So the runner reverses the scene's
  counter-clockwise profile, each arc as `counterclockwise = false` from
  its end angle to its start.
- The paths' radius argument makes no difference.
- A disc resting on a segment sinks 4.908e-6 m, and on an arc 4.906e-6 m,
  against `mg/k` = 4.905e-6 m.
- It has no point shape and no segment-to-segment contact. So the knife
  edge is not compared, and a flat face is compared only against cams of
  arcs: the face is a long thin rectangle (0.4 m by 20 mm, clockwise) in
  the follower's plane, its top edge on the face, and the cam's arcs touch
  that edge arc to segment. A tangent cam's straight flanks against the
  face would be segment to segment.

A system with both joints and SMC contact solves its joints with
`ChSolverSparseQR`. This crate's damping sets in over 1 nm here, close to
Chrono's, which damps from first touch. Over the standard micrometre the
tangent cam's fall time differs by 2.9e-5, because the roller's take-off
from the nose is gradual.

| case | quantities | Chrono 10.0.0 | tolerance |
|---|---|---|---|
| `cam_eccentric_roller` | peak lift; peak time; fall time; final lift; turn time | 5.6e-8; 9.4e-7; 1.2e-7; 5.8e-8; 7.3e-8 | 5e-6 |
| `cam_tangent_roller` | the same | 5.1e-6; 4.5e-6; 1.3e-5; 8.0e-8; 2.7e-6 | 5e-5 |
| `cam_eccentric_flat` | the same | 1.1e-7; 2.4e-8; 1.7e-7; 1.2e-7; 1.0e-7 | 5e-6 |
| `cam_arc_flat` | the same | 3.2e-8; 7.5e-7; 5.8e-8; 4.7e-7; 1.7e-7 | 5e-6 |

The tangent cam's differences sit where the roller leaves the nose and
lands. Halving Chrono's step moves them by up to 4e-6: 4.5e-6, 4.1e-6,
9.0e-6, 8.0e-8 and 5.6e-6 at 0.5 µs. The lowest lift is not compared: it
is the landing's depth, set by how the damping takes hold.

**Cams of gcs's other curves.** The two eccentric cases run again with
their circle drawn as a closed rational quadratic NURBS of four pieces
(`cases::nurbs_circle`). It is the same circle, but this crate now takes
it through gcs's general curve code: sampled nearest points and
extremes, the inside told from the nearest point. Against the same Chrono
references it agrees as the circle does, to the printed digits: 9.4e-7
for the roller and 1.7e-7 for the flat face, at the same tolerance.

Ellipses and general splines are not compared with Chrono. Its 2D paths
are segments and arcs only, so such a cam would have to go over as arcs,
and the arcs themselves move the measured quantities. Measured here, each
arc through three points of the curve:

| arcs to the curve | 128 | 256 | 512 |
|---|---|---|---|
| an ellipse under a roller | 1.9e-5 | 1.3e-6 | 3.8e-7 |
| a closed cubic spline under a flat face | 6.4e-5 | 1.2e-5 | 1.2e-6 |

The peak and fall times are what move: a small change in the outline
shifts a flat maximum. Getting under the 5e-6 tolerance takes 512 arcs,
and with that many Chrono 10.0.0's Bullet path collision ran for 50
minutes without finishing one case (each case with a few arcs takes two).
Those curves rest on the closed forms of Tier A (`tests/cam_benchmarks.rs`).

**Profile against profile.** In Chrono every one of these contacts is
already two 2D paths, so two cams of this crate's on both sides go against
the same references:
- The two roller cases run again with the roller drawn as a circle
  profile (`cases::with_profile_rollers`), so that a cam profile touches
  a profile. Then they run once more with both circles as NURBS: the
  eccentric case curve against curve, the tangent cam's lines and arcs
  against a curve. Each agrees with Chrono as the sphere roller does:
  ≤ 9.4e-7 on the eccentric cam and ≤ 1.3e-5 on the tangent cam.
- `geneva` is a Geneva drive.
  - A flywheel crank (2 kg, 0.01 kg·m²) turns freely from 2π rad/s about
    a point `a·√2` from the wheel's axis, `a` = 50 mm. Its pin is a circle
    of radius 5 mm at radius `a`.
  - The pin enters a slot of a four-slot wheel (0.2 kg, 1e-4 kg·m², free
    on its revolute). The slots are 50 µm wider than the pin, down to
    radius 12 mm, with the rim of radius `a` between them. The pin turns
    the wheel a quarter turn back.
  - The contact is linear (1e6 N/m, damped at ζ = 0.2 for the wheel's
    inertia at the pin) and frictionless.
  - It runs again with the pin as a NURBS.

  | quantity | Chrono 10.0.0 | as a NURBS |
  |---|---|---|
  | wheel angle at the pin's mid-travel | 1.4e-8 | 1.4e-8 |
  | wheel angle at the pin's exit | 2.3e-9 | 2.3e-9 |
  | the wheel's peak rate | 6.3e-5 | 1.7e-6 |
  | the crank's turn after 0.5 s | 2.8e-7 | 2.8e-7 |

  The tolerance is 2e-4. The peak rate comes while the pin crosses the
  clearance to the slot's other flank, with the wheel coasting meanwhile.
  The peak is flat, and small differences in how the pin lands on the
  other flank move it. For the same reason, when the peak comes is not
  compared.

## Modal analysis

Three tree cases are re-authored at rest at the static equilibrium that
`static_equilibrium` finds from their authored pose (`cases::modal_cases`).
`modal_analysis` is then compared, eigenvalue by eigenvalue, with MuJoCo's
linearization of the same pose. The cases:
- `modal_double_pendulum`: the double pendulum hanging (undamped).
- `modal_cart_pendulum`: the cart pendulum. Its cart spring, its tendon
  spring and gravity share the equilibrium, and both springs damp.
- `modal_spatial_chain`: the spatial chain with damped torsion springs on
  its two hinges, relaxed off the hanging pose. It has coupled damped
  modes in 3D, and the ball joint's spin about the vertical is free.
- `modal_gyroscope`: a gimballed gyroscope at rest (`cases::gyroscope`).
  - The outer gimbal yaws about Z and the inner gimbal pitches about X in
    it, each on a torsion spring.
  - The rotor, axisymmetric about Y, turns freely on a third hinge.
  - The linear plant below spins the rotor.

```sh
<mujoco env>/python -I tests/tier_c/run_mujoco_modal.py <dir> tests/tier_c/modal
```

**MuJoCo** (`run_mujoco_modal.py`) takes the keyframe pose and linearizes
in its own minimal coordinates:
- The mass matrix is `mj_fullM`.
- The stiffness and damping are central differences (1e-6) of
  `mj_inverse`'s `qfrc_inverse` at zero acceleration, the pose moved
  through `mj_integratePos` (a ball joint's tangent is its body-frame
  rotation vector).
- The eigenvalues of `[[0, I], [−M⁻¹K, −M⁻¹C]]` are numpy's (LAPACK).

So the coordinates, the differentiation and the eigen solver are all
independent of this crate's. The reference also records MuJoCo's
inverse-dynamics force at the pose, which shows that the equilibrium is
MuJoCo's too: ≤ 1.6e-13 N or N·m.

The test matches every eigenvalue to its nearest reference eigenvalue.
The deviation is measured relative to the spectral radius:

| case | spectral radius (1/s) | worst \|Δs\| / radius, MuJoCo 4.0.1 | tolerance |
|---|---|---|---|
| `modal_double_pendulum` | 10.03 | 8.5e-14 | 1e-12 |
| `modal_cart_pendulum` | 12.93 | 2.3e-11 | 1e-10 |
| `modal_spatial_chain` | 47.81 | 6.3e-10 | 5e-9 |
| `modal_gyroscope` | 12.65 | 1.1e-11 | 1e-10 |

The spatial chain's figure is MuJoCo's rounding of the free spin, ±3e-8 i
against this crate's exact zero. Its other eight eigenvalues agree to
8.5e-12, including the two lightly damped swings at 4.48 and 4.52 rad/s.
The test prints both figures.

Contacts and joint stops are not in these cases. MuJoCo's soft
constraints have no load-dependent rest penetration, so their equilibrium
is not this crate's. Those are checked against closed forms in
`tests/modal_benchmarks.rs`. PyChrono 10.0.0's conda build ships without
its `modal` module, so there is no Chrono reference.

### Modal energy distribution

`run_mujoco_modal.py` also writes `modal/<case>.energy.json`: the
energy distribution of each mode at a nonzero frequency, computed in
MuJoCo's own coordinates from its own loads.
- **Kinetic**, per body: `mj_jacBodyCom` gives the centre of mass's
  velocity and the angular velocity in the mode. The inertia is turned
  into the world frame (`ximat`, `body_inertia`).
- **Strain**, per load: gravity is `−qfrc_bias` at rest. Each joint's
  spring, and the tendon a spring between markers becomes, is isolated by
  zeroing the others' stiffness and reading `qfrc_spring`.
  - The second derivative along the mode is the central difference of
    that load along `mj_integratePos` (a curve of constant `qvel`), less
    the load times the coasting acceleration `q̈`. That acceleration is
    `−M⁻¹` times the velocity part of `qfrc_bias`.
- **Dissipation**, per damper: each joint's or tendon's damping alone,
  through `qfrc_damper`, differenced in the velocity.

`tier_c_modal_energy_matches_mujoco` matches each mode by its eigenvalue.
It compares every share: each body's total, its translation's three and
its rotation's six terms, and each load's strain and dissipation. The
worst difference:

| case | modes | worst share difference, MuJoCo 4.0.1 | tolerance |
|---|---|---|---|
| `modal_double_pendulum` | 2 | 8.9e-16 | 1e-7 |
| `modal_cart_pendulum` | 2 | 1.6e-11 | 1e-7 |
| `modal_spatial_chain` | 4 | 1.7e-9 | 1e-7 |
| `modal_gyroscope` | 2 | 4.4e-16 | 1e-7 |

The spatial chain is the telling case. Its springs are relaxed off the
hanging pose, so neither they nor gravity are in balance on their own,
and their split depends on the path the second derivative is taken
along. In MuJoCo's joint coordinates, dropping the coasting term moves a
strain share by up to 5.7e-4. With it, MuJoCo's straight lines in joint
space and this crate's maximal coordinates give the same shares, to
1.7e-9. The free spin (0 Hz) has no reference and is left out.

Each case also runs as a modal study with `energy` (`Analysis::Modal {
energy: true }` at t = 0). The study solves its own equilibrium. For the
spatial chain, that leaves the chain turned 3.6e-5 rad about the vertical,
along its free spin. Every equilibrium along that spin is as good, but the
world-frame parts of the kinetic shares turn with it, by up to 2.0e-5. So
through the study only the shares that do not depend on it are compared:
each body's total, and the strain and dissipation shares. They agree to
8.9e-16, 1.6e-11, 4.8e-10 and 4.4e-16.

### Linear plants

The same three systems are taken as linear plants (`cases::plant_cases`).
The inputs are efforts on joints and the outputs those joints'
coordinates:
- the double pendulum's two hinges;
- the cart pendulum's slide and hinge;
- the spatial chain's two hinges. Its ball joint has no scalar coordinate,
  and its free spin leaves no static gain, so it has no `ω = 0`;
- the gyroscope's two gimbals with the rotor spinning at 50 rad/s, a
  plant about a steady motion (`linear_plant_in_motion`, the world
  frame).
  - In MuJoCo's minimal coordinates the spin angle is cyclic, so the spin
    is a steady state there too. `plant.txt` gives it as `j3=50`, and the
    runner linearizes its inverse dynamics about that joint rate.
  - The gimbals' yaw and pitch couple through the rotor's angular
    momentum, and the off-diagonal responses carry the coupling.
  - A ball joint's tangent would turn with a spinning body, so a spinning
    top would not do here. Hinges keep MuJoCo's coordinates from turning
    with the spin.

The export lists them in `plant.txt` (name, modal case, input and output
joints, frequencies, a joint rate to spin at or `-`), and `run_mujoco_modal.py` writes
`modal/plant_<case>.json`:
- It applies a unit generalized force on each input's degree of freedom
  to MuJoCo's own linearization of the pose, the same `M`, `K` and `C` as
  above.
- It solves `C·(iω·I − A)⁻¹·B` with numpy at each frequency.

The joints of these cases all have their child on marker 2, so MuJoCo's
coordinates and forces run with this crate's. The off-diagonal entries
confirm it.

`Plant::frequency_response` is matched entry by entry at every frequency,
relative to the largest entry there:

| case | frequencies (rad/s) | worst \|ΔG\| / largest, MuJoCo 4.0.1 | tolerance |
|---|---|---|---|
| `plant_double_pendulum` | 0, 2, 6, 15, 40 | 2.8e-13 | 1e-9 |
| `plant_cart_pendulum` | 0, 3, 6, 12, 25 | 2.9e-10 | 1e-9 |
| `plant_spatial_chain` | 1.5, 3, 8, 20 | 5.4e-12 | 1e-9 |
| `plant_gyroscope` (spinning) | 1, 6, 15, 60 | 8.2e-10 | 4e-9 |

A joint coordinate's row of `C` is its exact gradient. That took the
double pendulum from 1.7e-10 to 2.8e-13 and the spatial chain from 2.9e-11
to 5.4e-12: those differences had been the differencing of `C`. What is
left on the cart pendulum and the spinning gyroscope is MuJoCo's own
central differences (1e-6).

Each case also runs as a study (`Analysis::LinearPlant` at t = 0). The
static cases go through the static sweep, and the gyroscope through the
dynamic run from its authored spin (`PlantMotion`). Each study frame's
`PlantFrame` response is matched the same way, to the same tolerance:
2.8e-13, 2.9e-10, 6.3e-12 and 8.2e-10. Where they differ from the direct
call, it is because the study solves its own equilibrium, to the static
solve's tolerance.

The modal references are byte-identical after the runner learned plants.

### Linear plants in Octave

The same four plants also go out as MATLAB scripts (`Plant::to_matlab`),
and GNU Octave runs them (`octave/<case>.json`). This checks the export:
- the scripts are valid MATLAB-language code;
- the `ss` call their header gives works;
- the numbers mean what they say.

The export writes each script as `<dir>/<case>.m`, with its frequencies
appended, and lists them in `octave.txt`. `run_octave_plant.m` then, for
each script:
- runs it;
- evaluates the `ss(A, B, C, D, 'InputName', inputs, 'OutputName',
  outputs, 'StateName', states)` line taken verbatim from its header
  comment, with the control package;
- writes the names the model keeps, and the frequency response two ways:
  `C*((i*w*I - A)\B) + D` solved directly, and the control package's
  `freqresp` of the model.

```sh
octave-cli --no-gui --norc tests/tier_c/run_octave_plant.m <dir> tests/tier_c/octave
```

On Windows the official portable build is enough
(`octave-11.3.0-w64.7z` from `ftp.gnu.org/gnu/octave/windows/` or a GNU
mirror, checked against its `.sig` with the GNU keyring
`ftp.gnu.org/gnu/gnu-keyring.gpg`). It ships the control package. conda-forge
has no Windows Octave.

The runner also takes the outputs' steady covariance under white noise
of intensity `W` (0.3 off the diagonal, `1/i` on it) from the control
package's `covar`, which uses SLICOT's Lyapunov solver. It does so
wherever every eigenvalue's real part is below −1e-9 of the largest
`|s|`, this crate's own criterion, and writes `null` elsewhere. Octave's
`isstable` would read an undamped plant's rounding, which falls on either
side of the axis.

`tier_c_plant_scripts_run_in_octave` holds the names to the plant's
(inputs, outputs, states). It compares both responses with
`frequency_response`, entry by entry relative to the largest at each
frequency. It compares the covariance with `white_noise_covariance`
(Smith's doubling), relative to its largest entry. Where Octave has no
covariance, this crate must refuse with `unbounded_response`.

| case | solved directly | `freqresp` | white-noise covariance | tolerance |
|---|---|---|---|---|
| `plant_double_pendulum` | 7.0e-15 | 3.6e-15 | unbounded both sides (undamped) | 1e-10 |
| `plant_cart_pendulum` | 1.4e-16 | 1.8e-15 | 2.4e-14 | 1e-10 |
| `plant_spatial_chain` | 6.6e-15 | 4.1e-15 | unbounded both sides (free spin) | 1e-10 |
| `plant_gyroscope` | 2.0e-15 | 3.5e-15 | unbounded both sides (free spin) | 1e-10 |

Each case also runs as a study with that white noise
(`RandomInput::WhiteNoise`, the study's plant as in [Linear
plants](#linear-plants)). The cart pendulum's frame agrees with `covar` to
1.2e-12. The study's plant is about the equilibrium it solves for, not
the exported pose, so the plant case's own tolerance, 1e-9, applies.
Before `C`'s joint-coordinate rows were exact, the differencing put the
two 4.1e-10 apart. The other three stop with `unbounded_response`.

The figures are for Octave 11.3.0 with control 4.2.1.
- Octave reads the same matrices, so only rounding separates the
  responses.
- The covariance comes from another algorithm (Bartels–Stewart in SLICOT
  against Smith's doubling here) and agrees as closely.
- The tolerance leaves room for the plant's own numbers to move by a
  solve's tolerance before the references need regenerating. In 0.9.0
  the static solve went sparse, moving the cart pendulum's equilibrium at
  rounding. The modal stiffness then went to coloured differences, a
  change of the differences' own size. Together they moved the cart
  pendulum's plant by 3.2e-10 and the spatial chain's by 1.4e-12. Both
  references were regenerated. The other two came out the same to the
  byte. In 0.10.0 the modal basis changed (`null_space_basis`, another
  orthonormal basis of the same motions). That moved the plants by
  rounding, and the spinning gyroscope's, differenced along the new basis,
  by 4e-11. All four were regenerated. The decay criterion above replaced
  `isstable`, which had flipped to "stable" on the undamped double
  pendulum's new rounding. The linearization in motion then went to
  implicit differentiation, which moved the spinning gyroscope's plant by
  7e-11, so its reference was regenerated once more. After 0.16.1 a
  joint coordinate's row of `C` became its exact gradient, which moved
  all four plants by the differencing's own error (up to 2e-10). All four
  references were regenerated. The double pendulum's off-diagonal
  responses are now equal to the last digits, as reciprocity has them;
  before, they were 8e-11 apart.
- A rerun writes the same files to the byte.
