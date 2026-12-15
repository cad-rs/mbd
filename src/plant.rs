//! Linear plants (Adams/Linear's `STATEMAT`): the mechanism linearized
//! about a static equilibrium as a state-space model
//!
//! `ẋ = A·x + B·u`, `y = C·x + D·u`,
//!
//! for control design, and its frequency response (Adams/Vibration's
//! transfer functions, a Bode plot's numbers).
//!
//! - **State** `x = (z, ż)`: the coordinates along the linearization's
//!   basis, then their rates ([`crate::modal`]). The basis is the joints'
//!   null space, so the states are not joint angles. A transfer function
//!   does not depend on them.
//! - **Inputs** `u` ([`PlantInput`]), each a load of unit magnitude per
//!   unit input:
//!   - an effort along a joint coordinate, as a motor's;
//!   - a force at a marker's origin;
//!   - a torque on a marker's body.
//! - **Outputs** `y`, each a measure ([`Argument`], as a force function or
//!   a sensor reads one): a joint coordinate or rate, a distance or its
//!   rate.
//!
//! All are deviations from the operating point. With position and rate
//! outputs there is no feedthrough: `D = 0`.
//!
//! `A = [[0, I], [−M⁻¹K, −M⁻¹C]]` from the linearization's reduced mass,
//! damping and stiffness. `B = [[0], [M⁻¹·Nᵀ·Q_u]]` with `Q_u` the loads
//! of the inputs. `C = [∂y/∂q·N, ∂y/∂v·N]`, the position part by
//! extrapolated central differences, the rate part exactly (a rate is
//! linear in the velocities).

use glam::DVec3;
use serde::{Deserialize, Serialize};

use crate::body::MarkerId;
use crate::driver::DriverSlot;
use crate::dynamics::{argument_value, coordinate_gradient, flatten, point_force, slot_twists, DynamicFrame};
use crate::eigen::{cholesky, ComplexLu, C64};
use crate::error::{codes, MbdError};
use crate::force::Argument;
use crate::joint::JointId;
use crate::kinematics::{KinematicState, Problem, Twist};
use crate::modal::{linearize, motion_linearization, ridders, Linearization, ReferenceFrame, FIRST_STEP};
use crate::system::System;

/// An input of a linear plant: a load of unit magnitude per unit input,
/// applied at the operating point.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "input", rename_all = "snake_case")]
pub enum PlantInput {
    /// An effort along a joint coordinate (N·m about a rotation, N along a
    /// translation), driving the coordinate up: a motor's.
    JointEffort { joint: JointId, slot: DriverSlot },
    /// A force along the world `direction` at `marker`'s origin, on its
    /// body (N per unit input: `direction` need not be a unit vector).
    Force { marker: MarkerId, direction: DVec3 },
    /// A torque about the world `direction` on `marker`'s body.
    Torque { marker: MarkerId, direction: DVec3 },
}

/// A mechanism linearized about a static equilibrium as a state-space
/// model (see the module notes). The matrices are rows.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Plant {
    pub linearization: Linearization,
    pub inputs: Vec<PlantInput>,
    pub outputs: Vec<Argument>,
    pub a: Vec<Vec<f64>>,
    pub b: Vec<Vec<f64>>,
    pub c: Vec<Vec<f64>>,
    pub d: Vec<Vec<f64>>,
}

/// The linear plant of `sys` about the static equilibrium `state` at
/// `time` (as [`crate::static_equilibrium`] returns it), from `inputs` to
/// `outputs`. The equilibrium gate is [`linearize`]'s. An input or output
/// on a joint or marker the system lacks is [`codes::DANGLING_JOINT`] or
/// [`codes::DANGLING_MARKER`]. A coordinate the joint does not have is
/// [`codes::SLOT_UNSUPPORTED`]. A zero or non-finite direction is
/// [`codes::BAD_PLANT`].
pub fn linear_plant(
    sys: &System,
    time: f64,
    state: &KinematicState,
    inputs: &[PlantInput],
    outputs: &[Argument],
) -> Result<Plant, MbdError> {
    check(sys, inputs, outputs)?;
    let linearization = linearize(sys, time, state)?;
    let rest = vec![Twist::default(); sys.bodies.len()];
    assemble(sys, time, state, &rest, linearization, None, inputs, outputs)
}

/// The linear plant of `sys` about the moving state `frame`, perturbations
/// measured in `reference`: the linearization in motion
/// ([`crate::linearize_in_motion`]) seen from `inputs` to `outputs`, for
/// control design about a steady motion (a rotor at speed, a mechanism on
/// a driven shaft). The state is again `(z, ż)`, and a displacement carries
/// the velocity change the joints impose with it. So a rate output reads
/// `ż` and also the displacement. In a turning frame the transfer
/// functions are those of the motion seen from that frame. Its inputs
/// should then be loads that turn with it, such as joint efforts. Gates as
/// [`linear_plant`]'s and [`crate::linearize_in_motion`]'s.
pub fn linear_plant_in_motion(
    sys: &System,
    frame: &DynamicFrame,
    reference: ReferenceFrame,
    inputs: &[PlantInput],
    outputs: &[Argument],
) -> Result<Plant, MbdError> {
    check(sys, inputs, outputs)?;
    let parts = motion_linearization(sys, frame, reference)?;
    let v0 = slot_twists(sys, &frame.velocity);
    assemble(
        sys,
        frame.time,
        &frame.state,
        &v0,
        parts.linearization,
        Some((parts.carried.as_slice(), parts.drift.as_slice())),
        inputs,
        outputs,
    )
}

/// In motion: the velocity each basis displacement carries, and `Ω_z`.
type Motion<'a> = (&'a [Vec<f64>], &'a [Vec<f64>]);

/// A plant from its linearization at pose `state` and per-slot velocity
/// `v0`; in motion, with the velocity each basis displacement carries and
/// `Ω_z` ([`crate::modal`]'s motion parts).
#[allow(clippy::too_many_arguments)]
fn assemble(
    sys: &System,
    time: f64,
    state: &KinematicState,
    v0: &[Twist],
    linearization: Linearization,
    motion: Option<Motion<'_>>,
    inputs: &[PlantInput],
    outputs: &[Argument],
) -> Result<Plant, MbdError> {
    let problem = Problem::new(sys, time, &state.angles);
    let params = &state.params;
    let basis = &linearization.basis;
    let d = basis.len();
    let project = |f: &[f64]| -> Vec<f64> { basis.iter().map(|u| dot(u, f)).collect() };
    let l = cholesky(&linearization.mass).ok_or_else(|| {
        MbdError::new(
            codes::DYNAMICS_SINGULAR,
            format!("linear plant at t = {time}: a motion the joints allow carries no inertia"),
            "give every free body positive mass and inertia about every axis it can turn about",
        )
    })?;
    let solve = |b: &[f64]| spd_solve(&l, b);

    // A: [[0, I], [−M⁻¹K, −M⁻¹C]].
    let mut a = vec![vec![0.0; 2 * d]; 2 * d];
    for (i, row) in a.iter_mut().enumerate().take(d) {
        row[d + i] = 1.0;
    }
    for j in 0..d {
        let k_col: Vec<f64> = linearization.stiffness.iter().map(|r| r[j]).collect();
        let c_col: Vec<f64> = linearization.damping.iter().map(|r| r[j]).collect();
        let (mk, mc) = (solve(&k_col), solve(&c_col));
        for i in 0..d {
            a[d + i][j] = -mk[i];
            a[d + i][d + j] = -mc[i];
        }
    }

    // B: the inputs' loads, reduced and through M⁻¹.
    let mut b = vec![vec![0.0; inputs.len()]; 2 * d];
    for (j, input) in inputs.iter().enumerate() {
        let mut q = vec![Twist::default(); problem.n_bodies()];
        match *input {
            PlantInput::JointEffort { joint, slot } => {
                for (s, g) in coordinate_gradient(&problem, params, joint, slot) {
                    q[s].linear += g.linear;
                    q[s].angular += g.angular;
                }
            }
            PlantInput::Force { marker, direction } => {
                let at = problem.marker_point(params, marker);
                point_force(&problem, params, &mut q, marker, at, direction);
            }
            PlantInput::Torque { marker, direction } => {
                let s = problem.slot_of[&sys.markers[&marker].body];
                q[s].angular += direction;
            }
        }
        let accel = solve(&project(&flatten(&problem, &q)));
        for i in 0..d {
            b[d + i][j] = accel[i];
        }
    }

    // C: each output's gradient along the basis, by position then rate.
    let at = |p: &[f64], v: &[Twist]| -> Vec<f64> {
        outputs.iter().map(|o| argument_value(&problem, p, v, o)).collect()
    };
    // v₀ + h·x for a tangent vector x.
    let moving = |x: &[f64], h: f64| -> Vec<Twist> {
        v0.iter()
            .zip(problem.twists(x))
            .map(|(a, b)| Twist {
                linear: a.linear + b.linear * h,
                angular: a.angular + b.angular * h,
            })
            .collect()
    };
    // `∂y/∂v·x`: rates are linear in the velocities, so a unit step either
    // way is exact, and a position output does not move with them.
    let rate_along = |x: &[f64]| -> Vec<f64> {
        let (forward, backward) = (at(params, &moving(x, 1.0)), at(params, &moving(x, -1.0)));
        forward.iter().zip(&backward).map(|(f, b)| 0.5 * (f - b)).collect()
    };
    let by_rate: Vec<Vec<f64>> = basis.iter().map(|u| rate_along(u)).collect();
    let mut c = vec![vec![0.0; 2 * d]; outputs.len()];
    for (k, u) in basis.iter().enumerate() {
        let scaled = |h: f64| -> Vec<f64> { u.iter().map(|v| v * h).collect() };
        let mut by_pose = ridders(FIRST_STEP, |h| {
            let plus = at(&problem.retract(params, &scaled(h)), &moving(u, 0.0));
            let minus = at(&problem.retract(params, &scaled(-h)), &moving(u, 0.0));
            Ok(plus.iter().zip(&minus).map(|(p, m)| (p - m) / (2.0 * h)).collect())
        })?;
        // In motion the velocity perturbation is N·w + P·z with
        // w = ż − Ω_z·z: a displacement also reads ∂y/∂v·(P − N·Ω_z).
        if let Some((carried, drift)) = motion {
            let carry = rate_along(&carried[k]);
            for (o, value) in by_pose.iter_mut().enumerate() {
                *value += carry[o] - (0..d).map(|a| by_rate[a][o] * drift[a][k]).sum::<f64>();
            }
        }
        for (o, row) in c.iter_mut().enumerate() {
            row[k] = by_pose[o];
            row[d + k] = by_rate[k][o];
        }
    }
    let feedthrough = vec![vec![0.0; inputs.len()]; outputs.len()];
    Ok(Plant {
        linearization,
        inputs: inputs.to_vec(),
        outputs: outputs.to_vec(),
        a,
        b,
        c,
        d: feedthrough,
    })
}

impl Plant {
    /// The frequency response at `omega` (rad/s): `C·(iω·I − A)⁻¹·B + D`,
    /// per output and input `[re, im]` (an output's amplitude and phase per
    /// unit input oscillating as `e^{iωt}`). At `omega = 0` it is the static
    /// gain, where the plant has one.
    pub fn frequency_response(&self, omega: f64) -> Vec<Vec<[f64; 2]>> {
        let n = self.a.len();
        let shifted: Vec<Vec<C64>> = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let diagonal = if i == j { C64::new(0.0, omega) } else { C64::ZERO };
                        diagonal - C64::real(self.a[i][j])
                    })
                    .collect()
            })
            .collect();
        let lu = ComplexLu::new(shifted);
        let columns: Vec<Vec<C64>> = (0..self.inputs.len())
            .map(|j| lu.solve(&self.b.iter().map(|row| C64::real(row[j])).collect::<Vec<_>>()))
            .collect();
        self.c
            .iter()
            .zip(&self.d)
            .map(|(c_row, d_row)| {
                columns
                    .iter()
                    .zip(d_row)
                    .map(|(x, d)| {
                        let h = c_row.iter().zip(x).fold(C64::real(*d), |acc, (c, v)| acc + v.scale(*c));
                        [h.re, h.im]
                    })
                    .collect()
            })
            .collect()
    }
}

/// The inputs' and outputs' references and numbers.
fn check(sys: &System, inputs: &[PlantInput], outputs: &[Argument]) -> Result<(), MbdError> {
    let marker = |m: MarkerId, what: &str| -> Result<(), MbdError> {
        if sys.markers.contains_key(&m) {
            Ok(())
        } else {
            Err(MbdError::new(
                codes::DANGLING_MARKER,
                format!("linear plant: the {what} is on missing marker {}", m.0),
                "add the marker before using it",
            ))
        }
    };
    let joint = |j: JointId, slot: DriverSlot, what: &str| -> Result<(), MbdError> {
        let Some(found) = sys.joints.get(&j) else {
            return Err(MbdError::new(
                codes::DANGLING_JOINT,
                format!("linear plant: the {what} is on missing joint {}", j.0),
                "add the joint before using it",
            ));
        };
        if found.kind.drives(slot) {
            Ok(())
        } else {
            Err(MbdError::new(
                codes::SLOT_UNSUPPORTED,
                format!("linear plant: the {what} is on {slot:?}, not a coordinate of {:?} joint {}", found.kind, j.0),
                "use a rotation (revolute, cylindrical, planar) or translation (prismatic, cylindrical) coordinate",
            ))
        }
    };
    for input in inputs {
        match *input {
            PlantInput::JointEffort { joint: j, slot } => joint(j, slot, "input")?,
            PlantInput::Force { marker: m, direction } | PlantInput::Torque { marker: m, direction } => {
                marker(m, "input")?;
                if !(direction.is_finite() && direction.length() > 0.0) {
                    return Err(MbdError::new(
                        codes::BAD_PLANT,
                        format!("linear plant: an input on marker {} has direction {direction}", m.0),
                        "give a load input a finite, nonzero direction",
                    ));
                }
            }
        }
    }
    for output in outputs {
        for m in output.markers() {
            marker(m, "output")?;
        }
        if let Some((j, slot)) = output.joint() {
            joint(j, slot, "output")?;
        }
    }
    Ok(())
}

/// `M⁻¹·b` with `l` the lower Cholesky factor of `M`.
fn spd_solve(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut y = b.to_vec();
    for i in 0..n {
        let s: f64 = (0..i).map(|k| l[i][k] * y[k]).sum();
        y[i] = (y[i] - s) / l[i][i];
    }
    for i in (0..n).rev() {
        let s: f64 = (i + 1..n).map(|k| l[k][i] * y[k]).sum();
        y[i] = (y[i] - s) / l[i][i];
    }
    y
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
