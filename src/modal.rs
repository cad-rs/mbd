//! Modal analysis (Adams/Linear `LINEAR/EIGENSOL`): the mechanism
//! linearized about a static equilibrium, and the natural frequencies,
//! damping ratios and mode shapes of the linearized motion.
//!
//! **The linearization** is taken in the motions the joints allow at the
//! equilibrium pose: an orthonormal basis `N` of the null space of the
//! constraint Jacobian, one column per degree of freedom (drivers hold
//! their joints at their values, as Adams' motions do in a linear
//! analysis). Its columns come freest coordinate first: each is the allowed
//! motion closest to moving one body coordinate alone, less the columns
//! before it, positive along that coordinate. With `z` the coordinates along `N` (the bodies' tangent
//! displacement is `N·z`),
//!
//! `M·z̈ + C·ż + K·z = 0`, with `M = Nᵀ·M_b·N`, `C = −Nᵀ·(∂Q/∂v)·N` and
//! `K = −Nᵀ·∂(Q − Jᵀλ₀)/∂q·N`,
//!
//! `M_b` the bodies' mass matrices, `Q` the applied loads and `λ₀` the
//! multipliers holding the equilibrium. The constraint forces enter the
//! stiffness at `λ₀`. That is the geometric stiffness that makes gravity
//! restore a pendulum through its pivot. Both derivatives are numerical, at
//! rest: Ridders' extrapolated central differences. They are taken over
//! every body coordinate, a colour group of bodies at a time (the static
//! solve's colouring: every load row sees one perturbed coordinate), and
//! then reduced to `N`, so their cost grows with the number of bodies. Their
//! steps stay within the pose and velocity changes that keep every contact
//! point and joint stop as loaded as it is at the equilibrium, so a stiff
//! contact's slope is taken inside its small equilibrium penetration.
//!
//! The following loads enter the linearization:
//! - gravity;
//! - springs, dampers, bushings and joint spring-dampers;
//! - function forces;
//! - contacts and joint limits, with their penalty stiffness at the
//!   equilibrium overlap and their damping.
//!
//! Friction does not enter. At rest it carries nothing, and its regularized
//! curve leaves zero slip with zero slope, so its linearization is exactly
//! zero. A pose that only friction holds is therefore not an equilibrium
//! here.
//!
//! **The modes** are the eigenvalues `s` of the first-order form
//! `[[0, I], [−M⁻¹K, −M⁻¹C]]`, each moving as `e^{st}`:
//! - A complex pair `s = −ζω ± iω√(1 − ζ²)` is one oscillating mode,
//!   reported once.
//! - A real eigenvalue is a mode of its own. It can be an overdamped
//!   motion, or the instability of an unstable equilibrium (`s > 0`).
//! - A motion nothing restrains (a free spin) has a double zero eigenvalue:
//!   two modes at 0 Hz.
//!
//! Eigenvalues below `1e-6` of the largest are taken as the rounding of
//! such motions and reported as exactly zero. The modes come lowest
//! frequency first. [`Linearization::lowest_modes`] gives the lowest few
//! alone. It runs shift-invert Arnoldi from just below zero, which costs
//! far less than all the modes past a few dozen degrees of freedom: the
//! lowest 10 of a 200-degree-of-freedom chain take 40 ms against 0.34 s.
//!
//! **In motion** ([`linearize_in_motion`], Adams' `LINEAR` at an instant of
//! a run): the perturbation of a moving state `(q₀, v₀)`. Positions are
//! perturbed in the world frame along the moving base, so a rotation's
//! perturbation turns with the body's own spin: `δξ̇ = δω + ω₀ × δξ`. A
//! perturbation the joints allow keeps `J·v = ṡ` to first order, so a
//! displacement `N·z` carries the velocity change
//! `P·z = −J⁺·∂(J·v₀)/∂q·N·z` with it. The derivatives are those of the
//! forward dynamics (gyroscopic and centrifugal terms included), taken by
//! implicit differentiation. The equations of motion's residual, with the
//! accelerations and multipliers held, is differenced over every
//! coordinate a colour group at a time (its rows are local), and the
//! accelerations' change is solved from the forward dynamics' own saddle
//! matrix: `S·[δa; δλ] = −(∂F/∂q·δq + ∂F/∂v·δv)`. The result is
//! written back as `M·z̈ + C·ż + K·z = 0`: the gyroscopic
//! coupling lands in `C`, the centrifugal stiffening or softening in `K`.
//! The eigenvalues are those of the motion's instantaneous linearization.
//! They are the motion's own when the motion is steady in the frame the
//! perturbations are measured in ([`ReferenceFrame`]):
//! - the world frame for a rotor spinning about a fixed axis, or a
//!   sleeping top (the Campbell diagram's whirl frequencies);
//! - a frame turning with a body for a mechanism carried round by a driven
//!   shaft, where the frame's rotation `Ω` is taken out of every
//!   perturbation (`ξ`, `v` and `ω` alike, the relative velocity's
//!   `Ω × δp` included).
//!
//! There is no equilibrium gate in motion. Friction is left out in motion
//! as at rest.
//!
//! A mode's shape is the bodies' displacement amplitude in that mode. It
//! comes from inverse iteration on the first-order matrix's Hessenberg
//! form, which costs O(d²) a mode; a repeated eigenvalue's further shapes
//! come from inverse iteration on `s²M + sC + K`, kept mass-orthogonal to
//! the first (a symmetric pendulum's two swings). Each is scaled to unit
//! modal mass (`φᴴ·M·φ = 1`) and phased so that its largest component is
//! real and positive.

use std::collections::BTreeMap;

use glam::DVec3;
use serde::{Deserialize, Serialize};

use crate::body::BodyId;
use crate::contact::contact_report;
use crate::dynamics::{
    accelerations, applied_forces, flatten, inertias, mass_triplets, slot_twists, solve_saddle, static_multipliers, DynamicFrame,
};
use crate::eigen::{cholesky, congruence, ComplexLu, RealLu, Reduced, C64};
use crate::error::{codes, MbdError};
use crate::force::ForceElement;
use crate::friction::Loads;
use crate::integrate::Coloring;
use crate::kinematics::{check_state, null_space_basis, KinematicState, Problem, Twist, BODY_TWIST};
use crate::linalg::{dot, inf_norm, RowFactor};
use crate::system::System;

/// The out-of-balance load, relative to the largest applied load (floor
/// 1), above which a pose is not a static equilibrium.
const EQUILIBRIUM_TOL: f64 = 1.0e-6;

/// The constraint residual (m / rad) above which the joints do not hold.
const ASSEMBLY_TOL: f64 = 1.0e-8;

/// Ridders' differences: the largest first step along a unit direction (m
/// and rad, or m/s and rad/s), the ratio between steps, how many steps.
pub(crate) const FIRST_STEP: f64 = 1.0e-3;
const STEP_RATIO: f64 = 2.0;
const STEPS: usize = 12;

/// The first step of the coloured differences ([`coloured_derivative`]),
/// larger than [`FIRST_STEP`]: a body turned or moved on its own pulls at
/// its joints, so the imbalance it leaves has the constraint forces'
/// rounding in it, and the tableau needs steps well above that floor.
pub(crate) const COLOURED_FIRST_STEP: f64 = 1.0e-2;

/// How far the first step shrinks, at most, to keep every contact point
/// and joint stop on the side of touching it is at.
const SMALLEST_FIRST_STEP: f64 = 1.0e-12;

/// Lowest modes: the Krylov space beyond four vectors per mode wanted, the
/// residual a Ritz value converges to (relative to it), the power
/// iterations that estimate the largest eigenvalue, the shift below zero
/// (relative to that), and the least pivot of the shifted matrix.
pub(crate) const KRYLOV_EXTRA: usize = 20;
pub(crate) const RITZ_TOL: f64 = 1.0e-12;
pub(crate) const POWER_STEPS: usize = 50;
pub(crate) const SHIFT: f64 = 1.0e-3;
pub(crate) const SHIFT_PIVOT: f64 = 1.0e-10;

/// Eigenvalues below this fraction of the largest are reported as zero.
const ZERO_EIGENVALUE: f64 = 1.0e-6;

/// Eigenvalues this close, relative to their size, are one repeated
/// eigenvalue (their shapes are made mass-orthogonal).
const REPEATED: f64 = 1.0e-6;

/// Inverse-iteration sweeps per shape.
const SHAPE_SWEEPS: usize = 3;

/// A shape whose residual `|(s²M + sC + K)·φ|`, relative to the pencil's
/// size and the shape's, exceeds this once the shapes already found for
/// its eigenvalue are taken out is no eigenvector: the eigenvalue is
/// defective (two eigenvalues, one shape), and a shape found is reported
/// again.
const SHAPE_RESIDUAL: f64 = 1.0e-4;

/// A mechanism linearized about a static equilibrium:
/// `mass·z̈ + damping·ż + stiffness·z = 0` in coordinates `z` along
/// `basis`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Linearization {
    pub time: f64,
    /// The free bodies, in the order their six rows appear in a basis
    /// vector.
    pub bodies: Vec<BodyId>,
    /// The motions the joints allow, one orthonormal vector per degree of
    /// freedom, freest coordinate first (see the module notes): six entries
    /// per body (the [`Twist`] order: linear xyz in m, angular xyz in rad,
    /// world frame, about the body origin). A truncated linearization's
    /// ([`Linearization::truncated`]) are the modes kept, as body motions
    /// of unit modal mass.
    pub basis: Vec<Vec<f64>>,
    /// The reduced mass, damping and stiffness (rows; one row and column
    /// per basis vector).
    pub mass: Vec<Vec<f64>>,
    pub damping: Vec<Vec<f64>>,
    pub stiffness: Vec<Vec<f64>>,
}

/// One body's part of a mode shape: the complex amplitude of its tangent
/// displacement (linear m, angular rad; world frame, about the body
/// origin). An undamped mode is real.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct ModeShape {
    pub real: Twist,
    pub imag: Twist,
}

/// One mode of the linearized motion.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Mode {
    /// The eigenvalue `s = real + i·imag` (1/s): the mode moves as
    /// `e^{st}`. A complex conjugate pair is reported once, `imag > 0`;
    /// `imag/2π` is the damped frequency.
    pub real: f64,
    pub imag: f64,
    /// The undamped natural frequency `|s|/2π` (Hz).
    pub frequency_hz: f64,
    /// `−real/|s|` (0 when `s = 0`): 0 undamped, 1 a decaying real
    /// eigenvalue, negative for a mode that grows (an unstable
    /// equilibrium).
    pub damping_ratio: f64,
    /// Per free body, its displacement amplitude in the mode (unit modal
    /// mass).
    pub shape: BTreeMap<BodyId, ModeShape>,
}

/// A modal analysis: the linearization and its modes, lowest frequency
/// first.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ModalAnalysis {
    pub linearization: Linearization,
    pub modes: Vec<Mode>,
}

/// The frame a linearization in motion measures its perturbations in (see
/// the module notes).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(tag = "frame", rename_all = "snake_case")]
pub enum ReferenceFrame {
    /// The world frame: steady motions about a fixed axis, such as a
    /// spinning rotor or a sleeping top.
    #[default]
    Inertial,
    /// The frame turning with `body` at its angular velocity at the
    /// instant: steady motions that turn as a whole, such as a mechanism on
    /// a driven shaft.
    Body { body: BodyId },
}

/// The modes of `sys` about the static equilibrium `state` at `time`
/// (as [`crate::static_equilibrium`] returns it): [`linearize`], then
/// [`Linearization::modes`].
pub fn modal_analysis(sys: &System, time: f64, state: &KinematicState) -> Result<ModalAnalysis, MbdError> {
    let linearization = linearize(sys, time, state)?;
    let modes = linearization.modes()?;
    Ok(ModalAnalysis { linearization, modes })
}

/// Linearize `sys` about the static equilibrium `state` at `time` (see the
/// module notes). A pose the joints do not hold, or at which the loads do
/// not balance, is [`codes::NOT_IN_EQUILIBRIUM`].
pub fn linearize(sys: &System, time: f64, state: &KinematicState) -> Result<Linearization, MbdError> {
    sys.validate()?;
    check_state(sys, state)?;
    let lin = frictionless(sys);
    let problem = Problem::new(&lin, time, &state.angles);
    let params = &state.params;
    let mut phi = vec![0.0; problem.rows.len()];
    problem.constraint_residuals(params, &mut phi);
    if inf_norm(&phi) > ASSEMBLY_TOL {
        return Err(not_in_equilibrium(format!(
            "the joints do not hold at t = {time}: constraint residual {:.3e}",
            inf_norm(&phi)
        )));
    }
    let rest = vec![Twist::default(); problem.n_bodies()];
    let applied = |p: &[f64], v: &[Twist]| -> Result<Vec<f64>, MbdError> {
        Ok(flatten(&problem, &applied_forces(&problem, p, v, Loads::NONE)?))
    };
    let lambda = static_multipliers(&problem, params, &problem.jacobian_sparse(params).without_zeros(), Loads::NONE)?.0;
    // The net load with the constraint forces held at λ₀.
    let net = |p: &[f64]| -> Result<Vec<f64>, MbdError> {
        let held = problem.jacobian_sparse(p).t_mul(&lambda);
        Ok(applied(p, &rest)?.iter().zip(&held).map(|(q, h)| q - h).collect())
    };
    let scale = inf_norm(&applied(params, &rest)?).max(1.0);
    let imbalance = inf_norm(&net(params)?);
    if imbalance > EQUILIBRIUM_TOL * scale {
        return Err(not_in_equilibrium(format!(
            "the loads do not balance at t = {time}: out of balance by {imbalance:.3e} (largest load {scale:.3e})"
        )));
    }

    let basis = motions_allowed(&problem, params);
    let scaled = |u: &[f64], h: f64| -> Vec<f64> { u.iter().map(|v| v * h).collect() };
    let at_rest = loaded(&problem, params, &rest)?;
    let mass = reduced_mass(&problem, params, &basis);

    // `∂(Q − Jᵀλ₀)/∂q` and `∂Q/∂v` over all the coordinates, then reduced.
    let coloring = Coloring::new(&problem);
    let k = coloured_derivative(
        &problem,
        &coloring,
        |t| body_rows(&problem, &coloring, t),
        |e| first_step(COLOURED_FIRST_STEP, &at_rest, |h| loaded(&problem, &problem.retract(params, &scaled(e, h)), &rest)),
        |e, h| {
            let plus = net(&problem.retract(params, &scaled(e, h)))?;
            let minus = net(&problem.retract(params, &scaled(e, -h)))?;
            Ok(quotient(&plus, &minus, h))
        },
    )?;
    let c = coloured_derivative(
        &problem,
        &coloring,
        |t| body_rows(&problem, &coloring, t),
        |e| first_step(COLOURED_FIRST_STEP, &at_rest, |h| loaded(&problem, params, &problem.twists(&scaled(e, h)))),
        |e, h| {
            let plus = applied(params, &problem.twists(&scaled(e, h)))?;
            let minus = applied(params, &problem.twists(&scaled(e, -h)))?;
            Ok(quotient(&plus, &minus, h))
        },
    )?;
    let stiffness = reduced(&basis, &k);
    let damping = reduced(&basis, &c);

    Ok(Linearization {
        time,
        bodies: free_bodies(&problem),
        basis,
        mass,
        damping,
        stiffness,
    })
}

/// The modes of `sys` linearized about the moving state `frame` (a frame
/// of [`crate::simulate`], [`crate::dynamic_ic`] or
/// [`crate::forward_dynamics`]), perturbations measured in `reference`:
/// [`linearize_in_motion`], then [`Linearization::modes`].
pub fn modal_analysis_in_motion(
    sys: &System,
    frame: &DynamicFrame,
    reference: ReferenceFrame,
) -> Result<ModalAnalysis, MbdError> {
    let linearization = linearize_in_motion(sys, frame, reference)?;
    let modes = linearization.modes()?;
    Ok(ModalAnalysis { linearization, modes })
}

/// Linearize `sys` about the moving state `frame`, perturbations measured
/// in `reference` (see the module notes). The reference body must be one
/// of the system's ([`codes::DANGLING_BODY`]). At rest and in the world
/// frame this is [`linearize`]'s linearization, through the forward
/// dynamics instead of the loads, and without its equilibrium gate.
pub fn linearize_in_motion(
    sys: &System,
    frame: &DynamicFrame,
    reference: ReferenceFrame,
) -> Result<Linearization, MbdError> {
    Ok(motion_linearization(sys, frame, reference)?.linearization)
}

/// A linearization in motion with what a plant also needs: per basis
/// vector the velocity change a displacement along it carries (`P·e_b`,
/// full tangent length), and `Ω_z = Nᵀ(W − Ω̂)N` (rows), with `ż = w + Ω_z·z`
/// (see the module notes).
pub(crate) struct MotionParts {
    pub linearization: Linearization,
    pub carried: Vec<Vec<f64>>,
    pub drift: Vec<Vec<f64>>,
}

/// [`linearize_in_motion`] with its [`MotionParts`].
pub(crate) fn motion_linearization(
    sys: &System,
    frame: &DynamicFrame,
    reference: ReferenceFrame,
) -> Result<MotionParts, MbdError> {
    sys.validate()?;
    check_state(sys, &frame.state)?;
    let turning = match reference {
        ReferenceFrame::Inertial => DVec3::ZERO,
        ReferenceFrame::Body { body } => {
            if !sys.bodies.contains_key(&body) {
                return Err(MbdError::new(
                    codes::DANGLING_BODY,
                    format!("modal analysis in motion: the reference frame's body {} is not in the system", body.0),
                    "turn the reference frame with one of the system's bodies",
                ));
            }
            frame.velocity.get(&body).map_or(DVec3::ZERO, |t| t.angular)
        }
    };
    let lin = frictionless(sys);
    let problem = Problem::new(&lin, frame.time, &frame.state.angles);
    let params = &frame.state.params;
    let n = problem.n_cols;
    let mut phi = vec![0.0; problem.rows.len()];
    problem.constraint_residuals(params, &mut phi);
    if inf_norm(&phi) > ASSEMBLY_TOL {
        return Err(not_in_equilibrium(format!(
            "the joints do not hold at t = {}: constraint residual {:.3e}",
            frame.time,
            inf_norm(&phi)
        )));
    }
    let v0 = slot_twists(&lin, &frame.velocity);
    let m = problem.rows.len();
    let basis = motions_allowed(&problem, params);
    let d = basis.len();
    let project = |f: &[f64]| -> Vec<f64> { basis.iter().map(|u| dot(u, f)).collect() };
    let scaled = |u: &[f64], h: f64| -> Vec<f64> { u.iter().map(|v| v * h).collect() };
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
    // The forward dynamics at the state, and its equations as a residual of
    // the pose and velocity with the accelerations and multipliers held:
    // `[M·a₀ + b + Jᵀλ₀ − Q;  J·a₀ − (s̈ − γ)]`. Its derivatives are local, so
    // they are coloured; the accelerations' then follow from one saddle
    // matrix, `S·[δa; δλ] = −(∂F/∂q·δq + ∂F/∂v·δv)` (implicit differentiation).
    let solved = accelerations(&problem, params, &v0)?;
    let a0 = flatten(&problem, &solved.acc);
    let residual = |p: &[f64], v: &[Twist]| -> Result<Vec<f64>, MbdError> {
        let loads = applied_forces(&problem, p, v, Loads::NONE)?;
        let j = problem.jacobian_sparse(p);
        let mut r = j.t_mul(&solved.lambda);
        for ((slot, col), i) in problem.col_of.iter().enumerate().zip(inertias(problem.sys, p)) {
            let (Some(b), Some(i)) = (*col, i) else { continue };
            let ma = i.apply(Twist::from_slice(&a0[b..b + BODY_TWIST]));
            let bias = i.bias(v[slot].angular);
            let own = [ma.linear + bias.linear - loads[slot].linear, ma.angular + bias.angular - loads[slot].angular];
            for (k, w) in own.iter().enumerate() {
                for (axis, value) in w.to_array().iter().enumerate() {
                    r[b + 3 * k + axis] += value;
                }
            }
        }
        let rhs = problem.acceleration_rhs(p, v);
        r.extend(j.rows.iter().zip(rhs).map(|(row, s)| row.iter().map(|&(c, x)| x * a0[c]).sum::<f64>() - s));
        Ok(r)
    };
    // J(q)·v₀, the joints' rates at a pose with the base velocity.
    let rates = |p: &[f64]| -> Vec<f64> { problem.jets(p, &v0).iter().map(|g| g.d).collect() };
    let base = loaded(&problem, params, &v0)?;
    let coloring = Coloring::new(&problem);
    let held = constraint_rows(&problem);
    let all_rows = |t: usize| -> Vec<usize> {
        let mut r = body_rows(&problem, &coloring, t);
        r.extend(held[t].iter().map(|k| n + k));
        r
    };
    let first = |moved: &dyn Fn(f64) -> Result<Vec<bool>, MbdError>| first_step(COLOURED_FIRST_STEP, &base, moved);
    let f_q = coloured_derivative(
        &problem,
        &coloring,
        all_rows,
        |e| first(&|h| loaded(&problem, &problem.retract(params, &scaled(e, h)), &v0)),
        |e, h| Ok(quotient(&residual(&problem.retract(params, &scaled(e, h)), &v0)?, &residual(&problem.retract(params, &scaled(e, -h)), &v0)?, h)),
    )?;
    let f_v = coloured_derivative(
        &problem,
        &coloring,
        all_rows,
        |e| first(&|h| loaded(&problem, params, &moving(e, h))),
        |e, h| Ok(quotient(&residual(params, &moving(e, h))?, &residual(params, &moving(e, -h))?, h)),
    )?;
    let h_q = coloured_derivative(
        &problem,
        &coloring,
        |t| held[t].clone(),
        |_| Ok(COLOURED_FIRST_STEP),
        |e, h| Ok(quotient(&rates(&problem.retract(params, &scaled(e, h))), &rates(&problem.retract(params, &scaled(e, -h))), h)),
    )?;
    let j = problem.jacobian_sparse(params);
    let mass = mass_triplets(&problem, &inertias(problem.sys, params));
    // δa from the residual's change `f` (n + m rows).
    let respond = |f: &[f64]| -> Result<Vec<f64>, MbdError> {
        let (top, bottom): (Vec<f64>, Vec<f64>) = (f[..n].iter().map(|v| -v).collect(), f[n..].iter().map(|v| -v).collect());
        Ok(solve_saddle(&problem, &mass, &j, &top, &bottom, "linearization in motion")?.x)
    };

    // The velocity change each displacement carries: P·e_b = −J⁺·H·N·e_b,
    // the minimum-norm solve.
    let identity: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 1.0)).collect();
    let zeros = vec![0.0; n];
    let mut carried: Vec<Vec<f64>> = Vec::with_capacity(d);
    for u in &basis {
        let rhs: Vec<f64> = apply(&h_q, u, m).iter().map(|v| -v).collect();
        carried.push(solve_saddle(&problem, &identity, &j, &zeros, &rhs, "linearization in motion")?.x);
    }

    // ż = Nᵀ(W − Ω̂)N·z + w and ẇ = B·z + D·w (module notes).
    let spin: Vec<DVec3> = v0.iter().map(|t| t.angular).collect();
    let mut drift = vec![vec![0.0; d]; d];
    let mut b_mat = vec![vec![0.0; d]; d];
    let mut d_mat = vec![vec![0.0; d]; d];
    for (b, (u, pu)) in basis.iter().zip(&carried).enumerate() {
        let moved: Vec<f64> = apply(&f_q, u, n + m).iter().zip(apply(&f_v, pu, n + m)).map(|(a, b)| a + b).collect();
        let col_b = project(&respond(&moved)?);
        let col_d = project(&respond(&apply(&f_v, u, n + m))?);
        let own_spin = project(&cross_blocks(&problem, u, |_| DVec3::ZERO, |slot| spin[slot]));
        let frame_turn = project(&cross_blocks(&problem, u, |_| turning, |_| turning));
        let frame_carry = project(&cross_blocks(&problem, pu, |_| turning, |_| turning));
        for a in 0..d {
            drift[a][b] = own_spin[a] - frame_turn[a];
            b_mat[a][b] = col_b[a] - frame_carry[a];
            d_mat[a][b] = col_d[a] - frame_turn[a];
        }
    }
    // z̈ = (D + Ω_z)·ż + (B − D·Ω_z)·z, written as M·z̈ + C·ż + K·z = 0.
    let mass = reduced_mass(&problem, params, &basis);
    let gyro: Vec<Vec<f64>> = (0..d).map(|a| (0..d).map(|b| d_mat[a][b] + drift[a][b]).collect()).collect();
    let d_drift = mat_mul(&d_mat, &drift);
    let restore: Vec<Vec<f64>> = (0..d).map(|a| (0..d).map(|b| b_mat[a][b] - d_drift[a][b]).collect()).collect();
    let damping = mat_mul(&mass, &gyro).into_iter().map(|r| r.into_iter().map(|v| -v).collect()).collect();
    let stiffness = mat_mul(&mass, &restore).into_iter().map(|r| r.into_iter().map(|v| -v).collect()).collect();
    Ok(MotionParts {
        linearization: Linearization {
            time: frame.time,
            bodies: free_bodies(&problem),
            basis,
            mass,
            damping,
            stiffness,
        },
        carried,
        drift,
    })
}

/// The basis `N` of the motions the joints allow at `params`
/// ([`null_space_basis`]; the dense QR's where the sparse factorization
/// declines).
fn motions_allowed(problem: &Problem, params: &[f64]) -> Vec<Vec<f64>> {
    null_space_basis(&problem.jacobian_sparse(params).without_zeros())
        .unwrap_or_else(|| RowFactor::new(&problem.jacobian(params), problem.n_cols).null_space())
}

/// The first-order matrix `[[0, I], [−k, −c]]`.
fn first_order(k: &[Vec<f64>], c: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let d = k.len();
    let mut a = vec![vec![0.0; 2 * d]; 2 * d];
    for i in 0..d {
        a[i][d + i] = 1.0;
        for j in 0..d {
            a[d + i][j] = -k[i][j];
            a[d + i][d + j] = -c[i][j];
        }
    }
    a
}

/// A fixed start with a component along every coordinate (unit length).
pub(crate) fn start_vector(n: usize) -> Vec<f64> {
    let v: Vec<f64> = (0..n).map(|i| 1.0 + (0.618_033_988_749_895 * (i + 1) as f64).fract()).collect();
    let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    v.into_iter().map(|x| x / norm).collect()
}

/// `size` steps of Arnoldi on `op` (full reorthogonalization) from
/// [`start_vector`]: every Ritz value `θ` of the Krylov space, its Ritz
/// vector, and whether its residual `|h_{m+1,m}·y_m|` is within
/// [`RITZ_TOL`] of `|θ|`. `None` when the small eigenproblem does not
/// settle.
fn arnoldi(op: &dyn Fn(&[f64]) -> Vec<f64>, n: usize, size: usize) -> Option<Vec<(C64, Vec<C64>, bool)>> {
    let mut basis: Vec<Vec<f64>> = vec![start_vector(n)];
    let mut h = vec![vec![0.0; size]; size + 1];
    let mut m = size;
    for j in 0..size {
        let mut w = op(&basis[j]);
        for _ in 0..2 {
            for (i, v) in basis.iter().enumerate() {
                let hij: f64 = v.iter().zip(&w).map(|(a, b)| a * b).sum();
                h[i][j] += hij;
                w.iter_mut().zip(v).for_each(|(x, y)| *x -= hij * y);
            }
        }
        let beta = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        h[j + 1][j] = beta;
        let scale = h.iter().take(j + 2).map(|row| row[j].abs()).fold(0.0_f64, f64::max);
        if beta <= f64::EPSILON * scale {
            // An invariant subspace: its Ritz values are exact.
            m = j + 1;
            break;
        }
        basis.push(w.into_iter().map(|x| x / beta).collect());
    }
    let small: Vec<Vec<f64>> = h[..m].iter().map(|row| row[..m].to_vec()).collect();
    let reduced = Reduced::new(small);
    let values = reduced.eigenvalues()?;
    let last = h[m][m - 1].abs();
    Some(
        values
            .into_iter()
            .map(|(re, im)| {
                let theta = C64::new(re, im);
                let y = reduced.eigenvector(theta, SHAPE_SWEEPS);
                let length = y.iter().map(|v| v.abs() * v.abs()).sum::<f64>().sqrt();
                let converged = last * y[m - 1].abs() <= RITZ_TOL * theta.abs() * length;
                let x: Vec<C64> = (0..n)
                    .map(|r| basis[..m].iter().zip(&y).fold(C64::ZERO, |acc, (v, yk)| acc + yk.scale(v[r])))
                    .collect();
                (theta, x, converged)
            })
            .collect(),
    )
}

/// The free bodies in the order of their tangent columns.
pub(crate) fn free_bodies(problem: &Problem) -> Vec<BodyId> {
    let mut bodies: Vec<(usize, BodyId)> = problem
        .sys
        .bodies
        .keys()
        .zip(&problem.col_of)
        .filter_map(|(id, col)| col.map(|c| (c, *id)))
        .collect();
    bodies.sort_unstable();
    bodies.into_iter().map(|(_, id)| id).collect()
}

/// The derivative of a function of the pose or velocity (a load, a
/// residual) over every tangent coordinate, a colour group of bodies at a
/// time ([`Coloring`]): Ridders' extrapolation of the central quotient
/// `quotient(e, h)` along the group's unit perturbation `e`, from the first
/// step `first(e)` allows. `rows(t)` are the rows body slot `t` enters;
/// every row sees one perturbed coordinate, so a group's quotient holds
/// each of its coordinates' column. As `(row, coordinate, value)` entries.
pub(crate) fn coloured_derivative(
    problem: &Problem,
    coloring: &Coloring,
    rows: impl Fn(usize) -> Vec<usize>,
    first: impl Fn(&[f64]) -> Result<f64, MbdError>,
    quotient: impl Fn(&[f64], f64) -> Result<Vec<f64>, MbdError>,
) -> Result<Vec<(usize, usize, f64)>, MbdError> {
    let mut out = Vec::new();
    for group in &coloring.groups {
        for dir in 0..BODY_TWIST {
            let column = |t: usize| problem.col_of[t].expect("free slot") + dir;
            let mut e = vec![0.0; problem.n_cols];
            for &t in group {
                e[column(t)] = 1.0;
            }
            let derivative = ridders(first(&e)?, |h| quotient(&e, h))?;
            for &t in group {
                for r in rows(t) {
                    if derivative[r] != 0.0 {
                        out.push((r, column(t), derivative[r]));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The rows of the body loads slot `t`'s pose or velocity enters: its own
/// and its neighbours' six.
pub(crate) fn body_rows(problem: &Problem, coloring: &Coloring, t: usize) -> Vec<usize> {
    coloring.neighbors[t]
        .iter()
        .filter_map(|&s| problem.col_of[s])
        .flat_map(|rb| rb..rb + BODY_TWIST)
        .collect()
}

/// Per body slot, the constraint rows its pose enters (the row groups of
/// the joints, couplers and drivers it takes part in).
fn constraint_rows(problem: &Problem) -> Vec<Vec<usize>> {
    let mut out = vec![Vec::new(); problem.n_bodies()];
    let ends = problem.groups.iter().skip(1).map(|g| g.start).chain([problem.rows.len()]);
    for (g, end) in problem.groups.iter().zip(ends) {
        for &s in &g.slots {
            out[s].extend(g.start..end);
        }
    }
    out
}

/// `A·x` of entries `A`, `rows` long.
pub(crate) fn apply(a: &[(usize, usize, f64)], x: &[f64], rows: usize) -> Vec<f64> {
    let mut y = vec![0.0; rows];
    for &(r, c, v) in a {
        y[r] += v * x[c];
    }
    y
}

/// `−Nᵀ·A·N` of a load's derivative `A` (entries), in the basis `N`: a
/// restoring stiffness or damping is positive.
fn reduced(basis: &[Vec<f64>], a: &[(usize, usize, f64)]) -> Vec<Vec<f64>> {
    let applied: Vec<Vec<f64>> = basis
        .iter()
        .map(|u| {
            let mut au = vec![0.0; u.len()];
            for &(r, c, v) in a {
                au[r] += v * u[c];
            }
            au
        })
        .collect();
    basis
        .iter()
        .map(|u| applied.iter().map(|au| -dot(u, au)).collect())
        .collect()
}

/// `Nᵀ·M_b·N`, the bodies' mass matrices reduced to the basis.
fn reduced_mass(problem: &Problem, params: &[f64], basis: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let inertia = inertias(problem.sys, params);
    let momenta: Vec<Vec<f64>> = basis
        .iter()
        .map(|u| {
            let p: Vec<Twist> = problem
                .twists(u)
                .iter()
                .zip(&inertia)
                .map(|(v, i)| i.map_or_else(Twist::default, |i| i.apply(*v)))
                .collect();
            flatten(problem, &p)
        })
        .collect();
    // Symmetric: the upper triangle, mirrored.
    let d = basis.len();
    let mut mass = vec![vec![0.0; d]; d];
    for a in 0..d {
        for b in a..d {
            let v = dot(&basis[a], &momenta[b]);
            mass[a][b] = v;
            mass[b][a] = v;
        }
    }
    mass
}

/// Per free body, `linear(slot) × x_linear` and `angular(slot) × x_angular`
/// of a tangent vector `x`.
fn cross_blocks(
    problem: &Problem,
    x: &[f64],
    linear: impl Fn(usize) -> DVec3,
    angular: impl Fn(usize) -> DVec3,
) -> Vec<f64> {
    let mut out = vec![0.0; x.len()];
    for (slot, col) in problem.col_of.iter().enumerate() {
        let Some(b) = *col else { continue };
        let t = Twist::from_slice(&x[b..b + BODY_TWIST]);
        let turned = Twist {
            linear: linear(slot).cross(t.linear),
            angular: angular(slot).cross(t.angular),
        };
        out[b..b + BODY_TWIST].copy_from_slice(&turned.to_array());
    }
    out
}

fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = b.first().map_or(0, Vec::len);
    a.iter()
        .map(|row| (0..n).map(|j| row.iter().zip(b).map(|(x, r)| x * r[j]).sum()).collect())
        .collect()
}

/// Which contact points and joint stops carry load at a state: the
/// differences may not step across a change of it (a point touching or
/// letting go, a damping force clamped at zero), where the loads have a
/// kink.
pub(crate) fn loaded(problem: &Problem, p: &[f64], v: &[Twist]) -> Result<Vec<bool>, MbdError> {
    let mut on: Vec<bool> = contact_report(problem, p, v)?
        .iter()
        .map(|c| c.normal_force > 0.0)
        .collect();
    on.extend(crate::limit::report(problem, p, v).iter().map(|l| l.effort != 0.0));
    Ok(on)
}

/// The first difference step: `h`, quartered until a step either way
/// along the direction leaves [`loaded`] as it is at `base`.
pub(crate) fn first_step(mut h: f64, base: &[bool], moved: impl Fn(f64) -> Result<Vec<bool>, MbdError>) -> Result<f64, MbdError> {
    while h > SMALLEST_FIRST_STEP && (moved(h)? != base || moved(-h)? != base) {
        h *= 0.25;
    }
    Ok(h)
}

impl Linearization {
    /// The modes of the linearized motion, lowest frequency first (see the
    /// module notes).
    pub fn modes(&self) -> Result<Vec<Mode>, MbdError> {
        let d = self.mass.len();
        if d == 0 {
            return Ok(Vec::new());
        }
        let l = self.mass_factor()?;
        let k = congruence(&l, &self.stiffness);
        let c = congruence(&l, &self.damping);
        let reduced = Reduced::new(first_order(&k, &c));
        let values = reduced.eigenvalues().ok_or_else(|| self.not_settled())?;
        let biggest = values.iter().fold(0.0_f64, |m, (re, im)| m.max(re.hypot(*im)));
        Ok(self.assemble(values, biggest, usize::MAX, |s| {
            Some(self.first_order_shape(&l, &reduced.eigenvector(s, SHAPE_SWEEPS)))
        }))
    }

    /// The `count` lowest-frequency modes, as [`Linearization::modes`]
    /// gives them, without the others. Past a few dozen degrees of freedom
    /// this is far cheaper than all of them: shift-invert Arnoldi on the
    /// first-order matrix, shifted just below zero, so the modes nearest it
    /// converge first. The eigenvalues `|s|` below `1e-6` of the largest
    /// are zero as for all the modes, the largest estimated by power
    /// iteration. Where `count` asks for most of the modes, all of them are
    /// solved for.
    pub fn lowest_modes(&self, count: usize) -> Result<Vec<Mode>, MbdError> {
        let d = self.mass.len();
        let n = 2 * d;
        let mut krylov = 4 * count + KRYLOV_EXTRA;
        if count == 0 || d == 0 {
            return Ok(Vec::new());
        }
        if krylov >= n {
            return Ok(self.modes()?.into_iter().take(count).collect());
        }
        let l = self.mass_factor()?;
        let k = congruence(&l, &self.stiffness);
        let c = congruence(&l, &self.damping);
        // `A·[x; y] = [y; −k·x − c·y]`, and its spectral radius by power
        // iteration (the zero floor's scale and the shift's).
        let apply = |v: &[f64]| -> Vec<f64> {
            let mut out = v[d..].to_vec();
            out.extend((0..d).map(|i| -(0..d).map(|j| k[i][j] * v[j] + c[i][j] * v[d + j]).sum::<f64>()));
            out
        };
        let mut v = start_vector(n);
        let mut growth = 0.0;
        for _ in 0..POWER_STEPS {
            let w = apply(&v);
            let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            if !(norm > 0.0 && norm.is_finite()) {
                return Ok(self.modes()?.into_iter().take(count).collect());
            }
            growth += norm.ln();
            v = w.iter().map(|x| x / norm).collect();
        }
        let biggest = (growth / POWER_STEPS as f64).exp();
        // `(A − σ·I)⁻¹` with `σ = −τ`: `x = P(σ)⁻¹·(−g − (c + σ·I)·f)`,
        // `y = f + σ·x`, `P(σ) = k + σ·c + σ²·I`. The shift moves off an
        // eigenvalue it lands on.
        let mut tau = SHIFT * biggest;
        let lu = loop {
            let sigma = -tau;
            let p: Vec<Vec<f64>> = (0..d)
                .map(|i| (0..d).map(|j| k[i][j] + sigma * c[i][j] + if i == j { sigma * sigma } else { 0.0 }).collect())
                .collect();
            let lu = RealLu::new(p);
            if lu.least_pivot > SHIFT_PIVOT {
                break lu;
            }
            tau *= 1.7;
        };
        let sigma = -tau;
        let invert = |v: &[f64]| -> Vec<f64> {
            let (f, g) = v.split_at(d);
            let rhs: Vec<f64> = (0..d)
                .map(|i| -g[i] - (0..d).map(|j| c[i][j] * f[j]).sum::<f64>() - sigma * f[i])
                .collect();
            let x = lu.solve(&rhs);
            let y: Vec<f64> = f.iter().zip(&x).map(|(f, x)| f + sigma * x).collect();
            x.into_iter().chain(y).collect()
        };
        loop {
            let ritz = arnoldi(&invert, n, krylov).ok_or_else(|| self.not_settled())?;
            // Converged Ritz values, nearest the shift first: `s = σ + 1/θ`.
            let mut near: Vec<(C64, Vec<C64>, bool)> = ritz
                .into_iter()
                .map(|(theta, x, converged)| (C64::real(sigma) + C64::real(1.0) / theta, x, converged))
                .collect();
            near.sort_by(|a, b| (a.0 - C64::real(sigma)).abs().total_cmp(&(b.0 - C64::real(sigma)).abs()));
            // The leading converged run: every eigenvalue nearer the shift
            // than its last is in it.
            let run = near.iter().take_while(|(_, _, ok)| *ok).count();
            let reach = near.get(run).map_or(f64::INFINITY, |(s, _, _)| (*s - C64::real(sigma)).abs());
            let wanted = near[..run].iter().filter(|(s, _, _)| s.im >= 0.0).count();
            let values: Vec<(f64, f64)> = near[..run].iter().map(|(s, _, _)| (s.re, s.im)).collect();
            let vectors: Vec<(C64, Vec<C64>)> = near[..run].iter().map(|(s, x, _)| (*s, x.clone())).collect();
            let modes = self.assemble(values, biggest, count, |s| {
                let (_, x) = vectors.iter().min_by(|a, b| (a.0 - s).abs().total_cmp(&(b.0 - s).abs()))?;
                Some(self.first_order_shape(&l, x))
            });
            // Every eigenvalue below the last mode's |s| lies within
            // `|s| + τ` of the shift, so within the run's reach.
            let last = modes.last().map_or(0.0, |m| C64::new(m.real, m.imag).abs());
            if wanted >= count && modes.len() == count && last + tau < reach {
                return Ok(modes);
            }
            krylov *= 2;
            if krylov >= n {
                return Ok(self.modes()?.into_iter().take(count).collect());
            }
        }
    }

    /// The modes of eigenvalues `values` (all of the first-order matrix's
    /// that matter, both of each conjugate pair): the zero floor at `biggest`,
    /// one per conjugate pair, lowest `|s|` first, the first `count`. A
    /// first shape of each eigenvalue from `first`; a repeated one's next
    /// shapes from the pencil, kept mass-orthogonal to those found.
    fn assemble(
        &self,
        values: Vec<(f64, f64)>,
        biggest: f64,
        count: usize,
        first: impl Fn(C64) -> Option<Vec<C64>>,
    ) -> Vec<Mode> {
        let floor = ZERO_EIGENVALUE * biggest;
        let mut s: Vec<C64> = values
            .into_iter()
            .map(|(re, im)| if re.hypot(im) <= floor { C64::ZERO } else { C64::new(re, im) })
            .filter(|v| v.im >= 0.0)
            .collect();
        s.sort_by(|a, b| {
            a.abs()
                .total_cmp(&b.abs())
                .then(a.re.total_cmp(&b.re))
                .then(a.im.total_cmp(&b.im))
        });
        s.truncate(count);

        // (eigenvalue, shape, whether the shape is its own direction)
        let mut found: Vec<(C64, Vec<C64>, bool)> = Vec::with_capacity(s.len());
        for &sk in &s {
            let near = REPEATED * sk.abs().max(floor);
            let same = |s2: C64| (s2 - sk).abs() <= near;
            let mates: Vec<&Vec<C64>> = found
                .iter()
                .filter(|(s2, _, own)| *own && same(*s2))
                .map(|(_, v, _)| v)
                .collect();
            let repeats = found.iter().filter(|(s2, _, own)| !*own && same(*s2)).count();
            let shape = if mates.is_empty() { first(sk) } else { self.shape(sk, &mates) };
            let shape = match shape {
                Some(v) => (v, true),
                None if !mates.is_empty() => (mates[repeats % mates.len()].clone(), false),
                None => (vec![C64::ZERO; self.mass.len()], false),
            };
            found.push((sk, shape.0, shape.1));
        }
        found.iter().map(|(s, v, _)| self.mode(*s, v)).collect()
    }

    /// The Cholesky factor of the reduced mass.
    pub(crate) fn mass_factor(&self) -> Result<Vec<Vec<f64>>, MbdError> {
        cholesky(&self.mass).ok_or_else(|| {
            MbdError::new(
                codes::DYNAMICS_SINGULAR,
                format!(
                    "modal analysis at t = {}: a motion the joints allow carries no inertia",
                    self.time
                ),
                "give every free body positive mass and inertia about every axis it can turn about",
            )
        })
    }

    pub(crate) fn not_settled(&self) -> MbdError {
        MbdError::new(
            codes::MODAL_NOT_CONVERGED,
            format!("modal analysis at t = {}: the eigenvalue iteration did not settle", self.time),
            "check the model for loads many orders of magnitude apart",
        )
    }

    /// The shape of eigenvalue `s` by inverse iteration on `s²M + sC + K`,
    /// mass-orthogonal to `mates` (the shapes already found for the same
    /// eigenvalue); `None` when no eigenvector is left beside them.
    /// The shape from an eigenvector `x = [ξ; s·ξ]` of the first-order
    /// matrix in the Cholesky coordinates `ξ = Lᵀ·z`, scaled to unit mass
    /// norm.
    fn first_order_shape(&self, l: &[Vec<f64>], x: &[C64]) -> Vec<C64> {
        let d = self.mass.len();
        // z = L⁻ᵀ·ξ: back substitution on the upper triangular Lᵀ.
        let mut z = x[..d].to_vec();
        for i in (0..d).rev() {
            let t = (i + 1..d).fold(z[i], |acc, j| acc - z[j].scale(l[j][i]));
            z[i] = t.scale(1.0 / l[i][i]);
        }
        let norm = self.mass_norm(&z);
        z.iter().map(|v| v.scale(1.0 / norm)).collect()
    }

    fn shape(&self, s: C64, mates: &[&Vec<C64>]) -> Option<Vec<C64>> {
        let d = self.mass.len();
        let s2 = s * s;
        let pencil: Vec<Vec<C64>> = (0..d)
            .map(|i| {
                (0..d)
                    .map(|j| {
                        s2.scale(self.mass[i][j]) + s.scale(self.damping[i][j])
                            + C64::real(self.stiffness[i][j])
                    })
                    .collect()
            })
            .collect();
        let lu = ComplexLu::new(pencil.clone());
        // A fixed start with a component along every coordinate.
        let mut v: Vec<C64> = (0..d)
            .map(|i| C64::real(1.0 + (0.618_033_988_749_895 * (i + 1) as f64).fract()))
            .collect();
        self.orthogonalize(&mut v, mates);
        let norm = self.mass_norm(&v);
        v.iter_mut().for_each(|x| *x = x.scale(1.0 / norm));
        for _ in 0..SHAPE_SWEEPS {
            let mut w = lu.solve(&self.mass_times(&v));
            self.orthogonalize(&mut w, mates);
            let norm = self.mass_norm(&w);
            if !(norm > 0.0 && norm.is_finite()) {
                break;
            }
            v = w.iter().map(|x| x.scale(1.0 / norm)).collect();
        }
        if mates.is_empty() {
            return Some(v);
        }
        let size = pencil
            .iter()
            .map(|row| row.iter().map(|x| x.abs()).sum::<f64>())
            .fold(0.0_f64, f64::max);
        let largest = v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let residual = pencil
            .iter()
            .map(|row| row.iter().zip(&v).fold(C64::ZERO, |acc, (a, x)| acc + *a * *x).abs())
            .fold(0.0_f64, f64::max);
        (residual <= SHAPE_RESIDUAL * size * largest).then_some(v)
    }

    fn mass_times(&self, v: &[C64]) -> Vec<C64> {
        self.mass
            .iter()
            .map(|row| row.iter().zip(v).fold(C64::ZERO, |acc, (m, x)| acc + x.scale(*m)))
            .collect()
    }

    /// `uᴴ·M·v`.
    fn mass_inner(&self, u: &[C64], v: &[C64]) -> C64 {
        u.iter()
            .zip(self.mass_times(v))
            .fold(C64::ZERO, |acc, (a, b)| acc + a.conj() * b)
    }

    fn mass_norm(&self, v: &[C64]) -> f64 {
        self.mass_inner(v, v).re.max(0.0).sqrt()
    }

    /// Take the components along `mates` (mass-normalized) out of `v`,
    /// twice over for rounding.
    fn orthogonalize(&self, v: &mut [C64], mates: &[&Vec<C64>]) {
        for _ in 0..2 {
            for m in mates {
                let p = self.mass_inner(m, v);
                for (x, y) in v.iter_mut().zip(m.iter()) {
                    *x = *x - *y * p;
                }
            }
        }
    }

    /// A mode from its eigenvalue and mass-normalized shape: phased so the
    /// largest body-displacement component is real and positive.
    fn mode(&self, s: C64, phi: &[C64]) -> Mode {
        let n = self.bodies.len() * BODY_TWIST;
        let mut u = vec![C64::ZERO; n];
        for (b, x) in self.basis.iter().zip(phi) {
            for (ui, bi) in u.iter_mut().zip(b) {
                *ui = *ui + x.scale(*bi);
            }
        }
        let top = u
            .iter()
            .enumerate()
            .fold((0, 0.0), |(k, m), (i, x)| if x.abs() > m { (i, x.abs()) } else { (k, m) });
        if top.1 > 0.0 {
            let turn = u[top.0].conj().scale(1.0 / top.1);
            u.iter_mut().for_each(|x| *x = *x * turn);
        }
        let shape = self
            .bodies
            .iter()
            .enumerate()
            .map(|(k, id)| {
                let part = &u[k * BODY_TWIST..(k + 1) * BODY_TWIST];
                let re: Vec<f64> = part.iter().map(|x| x.re).collect();
                let im: Vec<f64> = part.iter().map(|x| x.im).collect();
                (
                    *id,
                    ModeShape {
                        real: Twist::from_slice(&re),
                        imag: Twist::from_slice(&im),
                    },
                )
            })
            .collect();
        let size = s.abs();
        Mode {
            real: s.re,
            imag: s.im,
            frequency_hz: size / std::f64::consts::TAU,
            damping_ratio: if size > 0.0 { -s.re / size } else { 0.0 },
            shape,
        }
    }
}

/// The system without its friction (see the module notes): joint friction
/// elements left out, contacts frictionless.
pub(crate) fn frictionless(sys: &System) -> System {
    let mut lin = sys.clone();
    lin.forces.retain(|_, f| f.friction_joint().is_none());
    for f in lin.forces.values_mut() {
        if let ForceElement::Contact { friction, .. } = f {
            *friction = None;
        }
    }
    lin
}

fn not_in_equilibrium(detail: String) -> MbdError {
    MbdError::new(
        codes::NOT_IN_EQUILIBRIUM,
        format!("modal analysis: {detail}"),
        "linearize about a solved static equilibrium: pass the time and state static_equilibrium returns",
    )
}


/// The central difference quotient `(plus − minus)/2h`.
pub(crate) fn quotient(plus: &[f64], minus: &[f64], h: f64) -> Vec<f64> {
    plus.iter().zip(minus).map(|(p, m)| (p - m) / (2.0 * h)).collect()
}

/// Ridders' extrapolation of a derivative from central difference
/// quotients `quotient(h)` at steps shrinking from `first` (Neville's
/// tableau in `h²`): the entry with the smallest error estimate.
pub(crate) fn ridders(first: f64, quotient: impl Fn(f64) -> Result<Vec<f64>, MbdError>) -> Result<Vec<f64>, MbdError> {
    let ratio2 = STEP_RATIO * STEP_RATIO;
    let mut previous: Vec<Vec<f64>> = Vec::new();
    let mut best: Option<(f64, Vec<f64>)> = None;
    let mut h = first;
    for _ in 0..STEPS {
        let mut row: Vec<Vec<f64>> = vec![quotient(h)?];
        let mut factor = ratio2;
        for j in 1..=previous.len() {
            let (fine, coarse) = (&row[j - 1], &previous[j - 1]);
            let next: Vec<f64> = fine
                .iter()
                .zip(coarse)
                .map(|(a, b)| (a * factor - b) / (factor - 1.0))
                .collect();
            factor *= ratio2;
            let err = max_diff(&next, fine).max(max_diff(&next, coarse));
            if best.as_ref().is_none_or(|(e, _)| err <= *e) {
                best = Some((err, next.clone()));
            }
            row.push(next);
        }
        previous = row;
        h /= STEP_RATIO;
    }
    Ok(best.map_or_else(|| previous.swap_remove(0), |(_, v)| v))
}

fn max_diff(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(0.0_f64, |m, (x, y)| m.max((x - y).abs()))
}
