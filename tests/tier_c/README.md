# Tier C: MuJoCo cross-check

`tests/tier_c.rs` runs `simulate` on the cases in `cases.rs` and compares
body poses and energy against MuJoCo, an independent engine with a
different formulation (minimal coordinates, recursive dynamics) and
integrator (RK4, fixed 0.1 ms step). The systems reach MuJoCo through this
crate's MJCF export (`write_mjcf`). It is a tolerance-level sanity check,
not an alignment (roadmap §6): loops are closed in MuJoCo by soft `connect`
equalities, so the four-bar agrees to the equality stiffness only.

The references are the committed `<case>.json` files; `cargo test` never
needs Python or MuJoCo.

## Regenerating

Python via [uv](https://docs.astral.sh/uv/) (no global install needed):

```sh
cargo run --example tier_c -- export <dir>
uv run --with mujoco python tests/tier_c/run_mujoco.py <dir> tests/tier_c
cargo test --test tier_c -- --nocapture   # prints the worst deviations
```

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

## Observed

MuJoCo 4.0.1 (RK4, 0.1 ms) against this crate at a 1e-10 local tolerance:
worst ≤ 2.5e-6 m and ≤ 8.9e-5 rad (the slender spatial-chain link spinning
about its own axis; everything else ≤ 4.5e-6 rad), energy ≤ 1.4e-6 J. MuJoCo's
RK4 holds the energy to 1e-14, so the remaining difference is this crate's
integration error at 1e-10 — the practical floor of its index-3 scheme
(tighter tolerances hit rounding, `ε/h` in the velocities). The limits in
`cases.rs` keep ≥ 4x headroom.

## Contact (M5-3)

`tier_c_contact_matches_mujoco_macroscopically` runs four contact scenes
(`cases::contact_cases`) in both engines. This crate's contact is a
penalty force, MuJoCo's a soft constraint its solver resolves, so the
comparison is macroscopic: each case measures a few quantities the same
way on both engines' body tracks and compares them relatively.

**Mapping** (`cases::mjcf`; `write_mjcf` itself still refuses contact):
the system is exported without its contact elements, and each contact is
added as MuJoCo geoms at its markers (sphere, capsule, box, plane;
`contype = conaffinity = 0`) with an explicit `<pair>`. A linear contact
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
| `hertz_impact` — a ball meets a plane at 1 m/s, undamped Hertz `e = 3/2` (linearized for MuJoCo) | restitution; peak penetration | 7.5e-5; 2.2e-5 | 5e-4 |

The deviations are the models', not integration error: this crate runs
the cases at `error_tol = 1e-9`, where every quantity is within 4e-5 of
its converged value (1e-11). (`sphere_box_edge` read 2.0e-4 and 1.5e-4
before the integrator located contact events: a 6e-5 integration error
then happened to point toward MuJoCo.)

The closed forms hold in both: contact duration `π/ω_d`, slide distance
`v₀²/(2μg)`, rolling at about `5/7` of the launch speed. The rolling speed
shows the one convention that differs: this crate applies the contact
force in the middle of the overlap, so a ball resting at penetration `δ`
rolls on `r − δ/2` (0.713885 m/s here, against MuJoCo's 0.714227 on the
full radius); `tests/contact_benchmarks.rs` pins that closed form to 1e-6.

Two MuJoCo behaviours to know when reading these cases:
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
  normal's parameters.

The regeneration commands above cover these cases too (`cases.txt` lists
them; the runner is unchanged).
