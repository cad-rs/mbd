//! Forward dynamics (M2): the equations of motion in maximal coordinates,
//! the dynamic initial condition, static equilibrium, and the energy and
//! momentum audits.
//!
//! **Equations of motion.** Per free body, in the tangent coordinates of
//! [`Twist`] (world-frame velocity of the body-frame origin and angular
//! velocity, roadmap §3):
//!
//! ```text
//! M(q)·v̇ + b(q, v) + Jᵀ·λ = Q(q, v, t)     six rows per free body
//! J·v̇ + γ(q, v)          = s̈(t)           one row per constraint equation
//! ```
//!
//! The body origin is generally not the center of mass, so with the world
//! arm `c = R·com` and the world inertia about the center of mass
//! `J_c = R·I_c·Rᵀ` the mass matrix about the origin is
//!
//! ```text
//! M = | m·1      −m·[c]×           |      b = | m·ω×(ω×c)                  |
//!     | m·[c]×   J_c − m·[c]×[c]×  |          | c×(m·ω×(ω×c)) + ω×(J_c·ω)  |
//! ```
//!
//! (`M·v` is the linear momentum and the angular momentum about the moving
//! origin; `b` the velocity-quadratic remainder). `Q` stacks the external
//! force and the external torque about the body origin; the power of a
//! generalized force is `F·v + τ·ω`, so `−Jᵀλ` is exactly the force and
//! torque (about the origin) the constraints apply to each body. `J`, `γ`
//! and `s̈` are the kinematic levels' Jacobian, quadratic term and driver
//! accelerations: dynamics and kinematics share one constraint formulation.
//!
//! **Linear solves.** The instantaneous problems are saddle-point systems
//! `[M Jᵀ; J 0]`, solved by the sparse saddle-point LDLᵀ (`sparse` module,
//! O(bodies) for chains and trees) with the dense rank-revealing QR as the
//! fallback: redundant constraint equations are consistent dependent rows —
//! their multipliers are not unique; the sparse path removes them
//! (multiplier 0, the Adams / OndselSolver convention), the dense path
//! reports the minimum-norm split, and either way the equations are listed;
//! inconsistent rows are a singular configuration and fail as data.

//!
//! The loads (applied forces and the measures force functions read) are in
//! `loads`, static equilibrium in `statics`, and the energy and momentum
//! audits in `audit`.

mod audit;
mod loads;
mod statics;

use std::collections::BTreeMap;

use glam::{DMat3, DQuat, DVec3};

use crate::body::{Body, BodyId};
use crate::contact::{contact_report, ContactLoad};
use crate::error::{codes, MbdError};
use crate::friction::{friction_report, reads_reactions, FrictionLoad, Loads};
use crate::kinematics::{check_state, describe, position_ic, read_pose, EquationRef, KinematicState, Problem, Twist, BODY_TWIST};
use crate::limit::LimitLoad;
use crate::linalg::{inf_norm, RowFactor};
use crate::sparse::{dense_saddle, SaddleFactor, SparseRows, Triplets};
use crate::system::System;

pub use audit::{energy, momentum, power, Energy, Momentum};
pub(crate) use loads::{applied_forces, argument_value, coordinate_gradient, loads_by_source, point_force, push_along};
pub use loads::measure;
pub(crate) use statics::{static_multipliers, IndependentRows};
pub use statics::{static_equilibrium, StaticEquilibrium};

/// Load-dependent friction: how many times an instantaneous solve may
/// re-solve for the fixed point of the multipliers.
const FRICTION_MAX_ITER: usize = 60;

/// Load-dependent friction: the relative multiplier change an
/// instantaneous solve settles for.
const FRICTION_TOL: f64 = 1.0e-12;

/// A body's mass properties about its frame origin, in world axes, at one
/// orientation.
#[derive(Debug, Clone, Copy)]
pub(crate) struct BodyInertia {
    mass: f64,
    /// World arm from the body origin to the center of mass (`R·com`).
    arm: DVec3,
    /// Inertia about the center of mass, world axes (`R·I_c·Rᵀ`).
    inertia: DMat3,
}

impl BodyInertia {
    fn at(body: &Body, rotation: DQuat) -> Self {
        let r = DMat3::from_quat(rotation);
        Self {
            mass: body.mass_kg,
            arm: rotation * body.com,
            inertia: r * body.inertia_com * r.transpose(),
        }
    }

    /// `M·x` for a tangent vector `x`; for a velocity this is the momentum
    /// (linear, and angular about the body origin).
    pub(crate) fn apply(&self, x: Twist) -> Twist {
        let linear = self.mass * (x.linear + x.angular.cross(self.arm));
        Twist {
            linear,
            angular: self.arm.cross(linear) + self.inertia * x.angular,
        }
    }

    /// The velocity-quadratic term `b(ω)`.
    pub(crate) fn bias(&self, w: DVec3) -> Twist {
        let linear = self.mass * w.cross(w.cross(self.arm));
        Twist {
            linear,
            angular: self.arm.cross(linear) + w.cross(self.inertia * w),
        }
    }

    /// The 6×6 mass matrix (rows and columns: linear xyz, angular xyz).
    fn matrix(&self) -> [[f64; BODY_TWIST]; BODY_TWIST] {
        let cols: [[f64; BODY_TWIST]; BODY_TWIST] =
            std::array::from_fn(|k| self.apply(Twist::unit(k)).to_array());
        std::array::from_fn(|row| std::array::from_fn(|col| cols[col][row]))
    }
}

/// The 6×6 mass matrix of `body` at world orientation `rotation`, about the
/// body-frame origin, in the [`Twist`] coordinates (linear xyz, angular
/// xyz): `T = ½·vᵀ·M·v` is the body's kinetic energy.
pub fn mass_matrix(body: &Body, rotation: DQuat) -> [[f64; BODY_TWIST]; BODY_TWIST] {
    BodyInertia::at(body, rotation).matrix()
}

/// One dynamic instant: a consistent pose and velocity with the
/// acceleration and constraint multipliers the equations of motion give.
#[derive(Debug, Clone, PartialEq)]
pub struct DynamicFrame {
    pub time: f64,
    pub state: KinematicState,
    /// Per-body velocity (grounded bodies carry zero).
    pub velocity: BTreeMap<BodyId, Twist>,
    /// Per-body acceleration (grounded bodies carry zero).
    pub acceleration: BTreeMap<BodyId, Twist>,
    /// The Lagrange multiplier of every constraint equation, in equation
    /// order (joints, couplers, drivers). `−Jᵀλ` is the force and torque
    /// the constraints apply to the bodies; a driver's multiplier is the
    /// actuator effort it takes to impose its motion.
    pub multipliers: Vec<(EquationRef, f64)>,
    /// Redundant equations (dependent but consistent): the multipliers of
    /// the equations they depend on are not unique — one valid split is
    /// reported (see the module notes; [`crate::reactions`] lists the
    /// indeterminate directions).
    pub redundant: Vec<EquationRef>,
}

/// Per-slot twists from a body-keyed map (missing and grounded: zero).
pub(crate) fn slot_twists(sys: &System, map: &BTreeMap<BodyId, Twist>) -> Vec<Twist> {
    sys.bodies
        .iter()
        .map(|(id, body)| {
            if body.grounded {
                Twist::default()
            } else {
                map.get(id).copied().unwrap_or_default()
            }
        })
        .collect()
}

/// Free-body tangent vector from per-slot twists.
pub(crate) fn flatten(problem: &Problem, twists: &[Twist]) -> Vec<f64> {
    let mut x = vec![0.0; problem.n_cols];
    for (slot, col) in problem.col_of.iter().enumerate() {
        if let Some(base) = col {
            x[*base..base + BODY_TWIST].copy_from_slice(&twists[slot].to_array());
        }
    }
    x
}

/// Per-slot inertia (`None` for grounded slots).
pub(crate) fn inertias(sys: &System, params: &[f64]) -> Vec<Option<BodyInertia>> {
    sys.bodies
        .values()
        .enumerate()
        .map(|(slot, body)| {
            (!body.grounded).then(|| BodyInertia::at(body, read_pose(params, slot).1))
        })
        .collect()
}

/// A saddle-point solution with the redundant constraint rows (ascending).
pub(crate) struct SaddleSolution {
    pub(crate) x: Vec<f64>,
    pub(crate) mu: Vec<f64>,
    pub(crate) redundant: Vec<usize>,
}

impl SaddleSolution {
    /// The solution on a sparse factorization (`None` where its solve
    /// declines), with the rows it found redundant.
    fn sparse(factor: &SaddleFactor, top: &[f64], bottom: &[f64]) -> Option<Self> {
        let (x, mu) = factor.solve(top, bottom)?;
        Some(Self {
            x,
            mu,
            redundant: factor.redundant().to_vec(),
        })
    }
}

/// Solve the saddle-point system `[A Jᵀ; J 0]·[x; μ] = [top; bottom]` (`A`
/// as `n × n` triplets): the sparse LDLᵀ ([`SaddleFactor`]) first; the dense
/// rank-revealing QR when the sparse path declines (an inconsistent or
/// singular system — the dense path then names the offending equations).
pub(crate) fn solve_saddle(
    problem: &Problem,
    a: &[(usize, usize, f64)],
    j: &SparseRows,
    top: &[f64],
    bottom: &[f64],
    what: &str,
) -> Result<SaddleSolution, MbdError> {
    let factor = SaddleFactor::new(problem.n_cols, a, j);
    solve_factored(problem, factor.as_ref(), a, j, top, bottom, what)
}

/// [`solve_saddle`] with the sparse factorization of `[A Jᵀ; J 0]` given
/// (`None`: it declined), for several right sides of one matrix.
fn solve_factored(
    problem: &Problem,
    factor: Option<&SaddleFactor>,
    a: &[(usize, usize, f64)],
    j: &SparseRows,
    top: &[f64],
    bottom: &[f64],
    what: &str,
) -> Result<SaddleSolution, MbdError> {
    match factor.and_then(|f| SaddleSolution::sparse(f, top, bottom)) {
        Some(solution) => Ok(solution),
        None => dense_solve(problem, a, j, top, bottom, what, 1.0),
    }
}

/// The dense, diagnosing solve of `[A Jᵀ; J 0]·[x; μ] = [top; bottom]`:
/// the rank-revealing QR names the equations of an inconsistent or
/// singular system. The constraint block is scaled by `constraint_scale`
/// (a power of two; see `statics::solve_static_saddle`), 1 for none.
fn dense_solve(
    problem: &Problem,
    a: &[(usize, usize, f64)],
    j: &SparseRows,
    top: &[f64],
    bottom: &[f64],
    what: &str,
    constraint_scale: f64,
) -> Result<SaddleSolution, MbdError> {
    let n = problem.n_cols;
    let mut rows = dense_saddle(n, a, j);
    let mut rhs: Vec<f64> = top.iter().chain(bottom).copied().collect();
    if constraint_scale != 1.0 {
        for (i, row) in rows.iter_mut().enumerate() {
            for (k, v) in row.iter_mut().enumerate() {
                if (i < n) != (k < n) {
                    *v *= constraint_scale;
                }
            }
        }
        rhs[n..].iter_mut().for_each(|v| *v *= constraint_scale);
    }
    let (x, conflicts) = RowFactor::new(&rows, rows.len()).solve(&rhs);
    if !conflicts.is_empty() {
        let constraint: Vec<usize> = conflicts
            .iter()
            .filter(|&&k| k >= n)
            .map(|&k| k - n)
            .collect();
        let detail = if constraint.is_empty() {
            format!(
                "{what} at t = {}: the loads have a component along a direction nothing resists (no mass, stiffness or constraint)",
                problem.time
            )
        } else {
            format!(
                "{what} at t = {}: inconsistent equations: {}",
                problem.time,
                describe(problem.sys, &problem.refs(&constraint))
            )
        };
        return Err(MbdError::new(
            codes::DYNAMICS_SINGULAR,
            detail,
            "check for a lock-up/toggle position, drivers over-prescribing a degree of freedom, or a free body without inertia",
        ));
    }
    let mut x = x;
    let mut mu = x.split_off(n);
    mu.iter_mut().for_each(|v| *v *= constraint_scale);
    Ok(SaddleSolution {
        x,
        mu,
        redundant: RowFactor::new(&j.to_dense(), n).dependent_sorted(),
    })
}

/// The block-diagonal mass matrix as triplets.
pub(crate) fn mass_triplets(problem: &Problem, inertia: &[Option<BodyInertia>]) -> Triplets {
    let mut t = Vec::with_capacity(problem.n_cols * BODY_TWIST);
    for (slot, col) in problem.col_of.iter().enumerate() {
        let (Some(b), Some(inertia)) = (*col, inertia[slot]) else {
            continue;
        };
        for (i, mrow) in inertia.matrix().iter().enumerate() {
            for (k, v) in mrow.iter().enumerate() {
                if *v != 0.0 {
                    t.push((b + i, b + k, *v));
                }
            }
        }
    }
    t
}

/// The instantaneous forward-dynamics solve at a consistent pose and
/// velocity (slot-indexed): the accelerations (`x`, a free-body tangent
/// vector) and the multipliers (`mu`), with the redundant rows.
pub(crate) fn accelerations(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
) -> Result<SaddleSolution, MbdError> {
    let inertia = inertias(problem.sys, params);
    let mass = mass_triplets(problem, &inertia);
    let j = problem.jacobian_sparse(params);
    let bottom = problem.acceleration_rhs(params, vel);
    // One matrix for every right side the friction iteration below solves.
    let factor = SaddleFactor::new(problem.n_cols, &mass, &j);
    let solve = |loads: Loads| -> Result<SaddleSolution, MbdError> {
        let q = applied_forces(problem, params, vel, loads)?;
        let mut top = vec![0.0; problem.n_cols];
        for (slot, col) in problem.col_of.iter().enumerate() {
            let (Some(b), Some(i)) = (*col, inertia[slot]) else {
                continue;
            };
            let bias = i.bias(vel[slot].angular);
            let f = Twist {
                linear: q[slot].linear - bias.linear,
                angular: q[slot].angular - bias.angular,
            };
            top[b..b + BODY_TWIST].copy_from_slice(&f.to_array());
        }
        solve_factored(problem, factor.as_ref(), &mass, &j, &top, &bottom, "forward dynamics")
    };
    // Load-dependent friction makes `Q` depend on the multipliers: the
    // saddle point is then the fixed point of `λ ↦ solve(Q(λ))`, reached
    // by repeating the solve (the map contracts with the friction
    // coefficient times its arm, so a handful of solves suffice at
    // physical parameters).
    if !reads_reactions(problem.sys) {
        return solve(Loads::NONE);
    }
    let mut lambda = vec![0.0; problem.rows.len()];
    let mut change = f64::INFINITY;
    for _ in 0..FRICTION_MAX_ITER {
        let solution = solve(Loads::dynamic(&lambda, &j))?;
        change = solution
            .mu
            .iter()
            .zip(&lambda)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        lambda.copy_from_slice(&solution.mu);
        if change <= FRICTION_TOL * inf_norm(&lambda).max(1.0) {
            return Ok(solution);
        }
    }
    Err(MbdError::new(
        codes::FRICTION_NOT_CONVERGED,
        format!(
            "the friction load and the reaction it reads did not settle at t = {} after {FRICTION_MAX_ITER} solves (last multiplier change {change:.3e})",
            problem.time,
        ),
        "lower the friction coefficient or the friction arms, or check that the joint can carry the load its friction creates",
    ))
}

/// Forward dynamics at one instant: given a pose and velocity satisfying the
/// constraints (a [`dynamic_ic`] or integrator state), the accelerations and
/// constraint multipliers the equations of motion give. A fully driven
/// mechanism gets its kinematic accelerations back and the multipliers are
/// the inverse-dynamics reactions and actuator efforts.
pub fn forward_dynamics(
    sys: &System,
    time: f64,
    state: &KinematicState,
    velocity: &BTreeMap<BodyId, Twist>,
) -> Result<DynamicFrame, MbdError> {
    sys.validate()?;
    check_state(sys, state)?;
    let problem = Problem::new(sys, time, &state.angles);
    dynamic_frame(&problem, state, slot_twists(sys, velocity))
}

/// Project authored body velocities onto the velocity constraints at a
/// solved pose: the velocity `v` closest to `authored` in the kinetic-energy
/// norm (`min ½(v − v₀)ᵀM(v − v₀)` subject to `J·v = ṡ`). Physically: the
/// constraints act as an impulse, so momentum along every free direction of
/// the mechanism is kept — a pendulum keeps the authored angular momentum
/// about its hinge axis.
pub fn velocity_ic(
    sys: &System,
    time: f64,
    state: &KinematicState,
    authored: &BTreeMap<BodyId, Twist>,
) -> Result<BTreeMap<BodyId, Twist>, MbdError> {
    sys.validate()?;
    check_state(sys, state)?;
    let problem = Problem::new(sys, time, &state.angles);
    let v0 = slot_twists(sys, authored);
    let v = project_velocity(&problem, &state.params, &v0, "velocity initial condition")?;
    Ok(state.by_body(v))
}

/// The kinetic-energy-norm projection of per-slot velocities onto
/// `J·v = ṡ` at pose `params` (see [`velocity_ic`]).
pub(crate) fn project_velocity(
    problem: &Problem,
    params: &[f64],
    v0: &[Twist],
    what: &str,
) -> Result<Vec<Twist>, MbdError> {
    let inertia = inertias(problem.sys, params);
    let momentum: Vec<Twist> = v0
        .iter()
        .zip(&inertia)
        .map(|(v, i)| i.map_or_else(Twist::default, |i| i.apply(*v)))
        .collect();
    let top = flatten(problem, &momentum);
    let (s_vel, _) = problem.driver_levels();
    let j = problem.jacobian_sparse(params);
    let solution = solve_saddle(
        problem,
        &mass_triplets(problem, &inertia),
        &j,
        &top,
        &s_vel,
        what,
    )?;
    Ok(problem.twists(&solution.x))
}

/// A consistent output frame from an integrator state: the velocity
/// projected onto `J·v = ṡ`, then the acceleration and multipliers solved
/// on the acceleration level there (the index-3 state itself is not
/// changed).
pub(crate) fn output_frame(
    problem: &Problem,
    state: &KinematicState,
    raw_velocity: &[Twist],
) -> Result<DynamicFrame, MbdError> {
    let vel = project_velocity(
        problem,
        &state.params,
        raw_velocity,
        "output velocity projection",
    )?;
    dynamic_frame(problem, state, vel)
}

/// The frame at a consistent pose and velocity: the forward-dynamics
/// accelerations and multipliers there.
fn dynamic_frame(
    problem: &Problem,
    state: &KinematicState,
    vel: Vec<Twist>,
) -> Result<DynamicFrame, MbdError> {
    let solved = accelerations(problem, &state.params, &vel)?;
    Ok(DynamicFrame {
        time: problem.time,
        velocity: state.by_body(vel),
        acceleration: state.by_body(problem.twists(&solved.x)),
        multipliers: problem.rows.iter().copied().zip(solved.mu).collect(),
        redundant: problem.refs(&solved.redundant),
        state: state.clone(),
    })
}

impl DynamicFrame {
    /// The problem at this frame (`sys` validated, the state checked
    /// against it) and the per-slot velocity.
    fn instant<'a>(&self, sys: &'a System) -> Result<(Problem<'a>, Vec<Twist>), MbdError> {
        sys.validate()?;
        check_state(sys, &self.state)?;
        let problem = Problem::new(sys, self.time, &self.state.angles);
        Ok((problem, slot_twists(sys, &self.velocity)))
    }

    /// The joint friction at this instant, in force-element id order
    /// (empty without friction elements): the load each element applies,
    /// the friction load it read from the reactions, and the slip it saw.
    /// The friction is already part of this frame's accelerations and
    /// multipliers — this reports it the way the commercial tools plot a
    /// joint's friction force and torque.
    pub fn friction(&self, sys: &System) -> Result<Vec<FrictionLoad>, MbdError> {
        let (problem, vel) = self.instant(sys)?;
        let lambda: Vec<f64> = self.multipliers.iter().map(|(_, l)| *l).collect();
        let jacobian = problem.jacobian_sparse(&self.state.params);
        Ok(friction_report(
            &problem,
            &self.state.params,
            &vel,
            Loads::dynamic(&lambda, &jacobian),
        ))
    }

    /// The contact loads at this instant, in force-element id order and
    /// then candidate-point order (empty without contact elements):
    /// penetration, normal force, slip and friction force per contact
    /// point. Points carrying nothing are reported too, so an element's
    /// indices mean the same thing from frame to frame.
    pub fn contacts(&self, sys: &System) -> Result<Vec<ContactLoad>, MbdError> {
        let (problem, vel) = self.instant(sys)?;
        contact_report(&problem, &self.state.params, &vel)
    }

    /// The joint limit loads at this instant, in force-element id order
    /// (empty without joint limits; elements on suppressed joints left
    /// out): coordinate, overshoot past a stop and the stop's effort.
    pub fn limits(&self, sys: &System) -> Result<Vec<LimitLoad>, MbdError> {
        let (problem, vel) = self.instant(sys)?;
        Ok(crate::limit::report(&problem, &self.state.params, &vel))
    }
}

/// The dynamic initial condition at `time`: the position IC from the
/// authored poses, the authored body velocities projected onto the
/// constraints ([`velocity_ic`]), and the forward-dynamics accelerations
/// and multipliers there.
pub fn dynamic_ic(sys: &System, time: f64) -> Result<DynamicFrame, MbdError> {
    let state = position_ic(sys, time)?;
    let problem = Problem::new(sys, time, &state.angles);
    let authored: Vec<Twist> = sys
        .bodies
        .values()
        .map(|b| {
            if b.grounded {
                Twist::default()
            } else {
                Twist {
                    linear: b.velocity,
                    angular: b.angular_velocity,
                }
            }
        })
        .collect();
    let v = project_velocity(&problem, &state.params, &authored, "velocity initial condition")?;
    dynamic_frame(&problem, &state, v)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn body(com: DVec3, inertia: DVec3) -> Body {
        Body {
            id: BodyId(1),
            name: "b".into(),
            mass_kg: 2.5,
            com,
            inertia_com: DMat3::from_diagonal(inertia),
            translation: DVec3::ZERO,
            rotation: DQuat::IDENTITY,
            grounded: false,
            velocity: DVec3::ZERO,
            angular_velocity: DVec3::ZERO,
        }
    }

    /// The mass matrix is symmetric positive definite and `½vᵀMv` equals the
    /// kinetic energy computed at the center of mass.
    #[test]
    #[allow(clippy::needless_range_loop)]
    fn mass_matrix_is_the_kinetic_energy() {
        let b = body(DVec3::new(0.3, -0.2, 0.5), DVec3::new(0.4, 0.7, 0.9));
        let r = DQuat::from_euler(glam::EulerRot::XYZ, 0.4, -1.1, 0.8);
        let m = mass_matrix(&b, r);
        for i in 0..6 {
            for k in 0..6 {
                assert!((m[i][k] - m[k][i]).abs() < 1e-12, "symmetric");
            }
        }
        let v = DVec3::new(0.3, -1.2, 0.7);
        let w = DVec3::new(-0.8, 0.5, 1.9);
        let x = Twist { linear: v, angular: w }.to_array();
        let quad: f64 = (0..6)
            .map(|i| (0..6).map(|k| x[i] * m[i][k] * x[k]).sum::<f64>())
            .sum();
        let c = r * b.com;
        let jc = DMat3::from_quat(r) * b.inertia_com * DMat3::from_quat(r).transpose();
        let v_com = v + w.cross(c);
        let t = 0.5 * b.mass_kg * v_com.length_squared() + 0.5 * w.dot(jc * w);
        assert!((0.5 * quad - t).abs() < 1e-12, "{} vs {t}", 0.5 * quad);
        // Positive definite: Cholesky succeeds.
        let mut l = [[0.0f64; 6]; 6];
        for i in 0..6 {
            for k in 0..=i {
                let s: f64 = (0..k).map(|p| l[i][p] * l[k][p]).sum();
                if i == k {
                    let d = m[i][i] - s;
                    assert!(d > 0.0, "positive definite");
                    l[i][i] = d.sqrt();
                } else {
                    l[i][k] = (m[i][k] - s) / l[k][k];
                }
            }
        }
    }

    /// The multipliers are physical: on a swinging compound pendulum the
    /// constraint load `−Jᵀλ` on the link is the hinge force `m·a_com − m·g`
    /// with no torque about the hinge point (the hinge is at the body
    /// origin, a principal axis along the hinge).
    #[test]
    fn hinge_multipliers_are_the_hinge_load() {
        use crate::body::{Marker, MarkerId};
        use crate::joint::{Joint, JointId, JointKind};
        let g = DVec3::new(0.0, -9.81, 0.0);
        let mut sys = System::new("pendulum");
        sys.gravity = Some(g);
        let mut base = body(DVec3::ZERO, DVec3::ZERO);
        base.grounded = true;
        base.mass_kg = 0.0;
        sys.add_body(base).unwrap();
        let mut link = body(DVec3::new(0.0, -0.6, 0.0), DVec3::new(0.04, 0.01, 0.03));
        link.id = BodyId(2);
        link.rotation = DQuat::from_rotation_z(1.1);
        link.angular_velocity = DVec3::Z * 2.3;
        sys.add_body(link.clone()).unwrap();
        for (id, b) in [(1, BodyId(1)), (2, BodyId(2))] {
            sys.add_marker(Marker {
                id: MarkerId(id),
                name: format!("m{id}"),
                body: b,
                translation: DVec3::ZERO,
                rotation: DQuat::IDENTITY,
            })
            .unwrap();
        }
        sys.add_joint(Joint {
            id: JointId(1),
            name: "hinge".into(),
            kind: JointKind::Revolute,
            marker1: MarkerId(1),
            marker2: MarkerId(2),
            suppressed: false,
        })
        .unwrap();
        let frame = dynamic_ic(&sys, 0.0).unwrap();
        let problem = Problem::new(&sys, 0.0, &frame.state.angles);
        let j = problem.jacobian(&frame.state.params);
        let mut load = [0.0; BODY_TWIST];
        for ((_, l), row) in frame.multipliers.iter().zip(&j) {
            for (c, v) in load.iter_mut().enumerate() {
                *v -= row[c] * l;
            }
        }
        let (v, a) = (frame.velocity[&BodyId(2)], frame.acceleration[&BodyId(2)]);
        let c = link.rotation * link.com;
        let a_com = a.linear + a.angular.cross(c) + v.angular.cross(v.angular.cross(c));
        let force = link.mass_kg * (a_com - g);
        assert!(
            (DVec3::new(load[0], load[1], load[2]) - force).length() < 1e-9,
            "{load:?} vs {force:?}"
        );
        assert!(
            DVec3::new(load[3], load[4], load[5]).length() < 1e-9,
            "no hinge torque: {load:?}"
        );
    }

    /// `b(ω)` is the rate of the momentum at constant velocity twist: the
    /// time derivative of `M(q(t))·v` along a motion with constant `v, ω`,
    /// plus the transport term `v_o × p` of the moving-origin angular
    /// momentum, is the bias.
    #[test]
    fn bias_is_the_momentum_rate() {
        let b = body(DVec3::new(0.3, -0.2, 0.5), DVec3::new(0.4, 0.7, 0.9));
        let r0 = DQuat::from_euler(glam::EulerRot::XYZ, 0.4, -1.1, 0.8);
        let v = DVec3::new(0.3, -1.2, 0.7);
        let w = DVec3::new(-0.8, 0.5, 1.9);
        let tw = Twist {
            linear: v,
            angular: w,
        };
        let at = |h: f64| BodyInertia::at(&b, DQuat::from_scaled_axis(w * h) * r0).apply(tw);
        let h = 1e-5;
        let (p, m) = (at(h), at(-h));
        let dp = (p.linear - m.linear) / (2.0 * h);
        let dh = (p.angular - m.angular) / (2.0 * h);
        let p0 = at(0.0).linear;
        let bias = BodyInertia::at(&b, r0).bias(w);
        assert!(
            (dp - bias.linear).length() < 1e-8,
            "{dp:?} vs {:?}",
            bias.linear
        );
        // Euler about the moving origin: τ_o = ḣ_o + v_o × p.
        let rate = dh + v.cross(p0);
        assert!(
            (rate - bias.angular).length() < 1e-8,
            "{rate:?} vs {:?}",
            bias.angular
        );
    }
}
