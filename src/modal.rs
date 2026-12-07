//! Modal analysis (Adams/Linear `LINEAR/EIGENSOL`): the mechanism
//! linearized about a static equilibrium, and the natural frequencies,
//! damping ratios and mode shapes of the linearized motion.
//!
//! **The linearization** is taken in the motions the joints allow at the
//! equilibrium pose: an orthonormal basis `N` of the null space of the
//! constraint Jacobian, one column per degree of freedom (drivers hold
//! their joints at their values, as Adams' motions do in a linear
//! analysis). With `z` the coordinates along `N` (the bodies' tangent
//! displacement is `N·z`),
//!
//! `M·z̈ + C·ż + K·z = 0`, with `M = Nᵀ·M_b·N`, `C = −Nᵀ·(∂Q/∂v)·N` and
//! `K = −Nᵀ·∂(Q − Jᵀλ₀)/∂q·N`,
//!
//! `M_b` the bodies' mass matrices, `Q` the applied loads and `λ₀` the
//! multipliers holding the equilibrium. The constraint forces enter the
//! stiffness at `λ₀`. That is the geometric stiffness that makes gravity
//! restore a pendulum through its pivot. Both derivatives are numerical, at
//! rest: Ridders' extrapolated central differences. Their steps stay
//! within the pose and velocity changes that keep every contact point and
//! joint stop as loaded as it is at the equilibrium, so a stiff contact's
//! slope is taken inside its small equilibrium penetration.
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
//! frequency first.
//!
//! A mode's shape is the bodies' displacement amplitude in that mode, from
//! inverse iteration on `s²M + sC + K`. It is scaled to unit modal mass
//! (`φᴴ·M·φ = 1`) and phased so that its largest component is real and
//! positive. The shapes of a repeated frequency (a symmetric pendulum's two
//! swings) are made mass-orthogonal.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::body::BodyId;
use crate::contact::contact_report;
use crate::dynamics::{applied_forces, flatten, inertias, min_norm_multipliers};
use crate::eigen::{cholesky, congruence, eigenvalues, ComplexLu, C64};
use crate::error::{codes, MbdError};
use crate::force::ForceElement;
use crate::friction::Loads;
use crate::kinematics::{check_state, KinematicState, Problem, Twist, BODY_TWIST};
use crate::linalg::{inf_norm, RowFactor};
use crate::system::System;

/// The out-of-balance load, relative to the largest applied load (floor
/// 1), above which a pose is not a static equilibrium.
const EQUILIBRIUM_TOL: f64 = 1.0e-6;

/// The constraint residual (m / rad) above which the joints do not hold.
const ASSEMBLY_TOL: f64 = 1.0e-8;

/// Ridders' differences: the largest first step along a unit direction (m
/// and rad, or m/s and rad/s), the ratio between steps, how many steps.
const FIRST_STEP: f64 = 1.0e-3;
const STEP_RATIO: f64 = 2.0;
const STEPS: usize = 12;

/// How far the first step shrinks, at most, to keep every contact point
/// and joint stop on the side of touching it is at.
const SMALLEST_FIRST_STEP: f64 = 1.0e-12;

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
    /// freedom: six entries per body (the [`Twist`] order: linear xyz in m,
    /// angular xyz in rad, world frame, about the body origin).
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
    let n = problem.n_cols;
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
    let j = problem.jacobian(params);
    let lambda = min_norm_multipliers(&problem, params, &j, Loads::NONE)?;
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

    let basis = RowFactor::new(&j, n).null_space();
    let d = basis.len();
    let project = |f: &[f64]| -> Vec<f64> { basis.iter().map(|u| dot(u, f)).collect() };
    let scaled = |u: &[f64], h: f64| -> Vec<f64> { u.iter().map(|v| v * h).collect() };
    // Which contact points and joint stops carry load: the differences may
    // not step across a change of it (a point touching or letting go, a
    // damping force clamped at zero), where the loads have a kink.
    let loaded = |p: &[f64], v: &[Twist]| -> Result<Vec<bool>, MbdError> {
        let mut on: Vec<bool> = contact_report(&problem, p, v)?
            .iter()
            .map(|c| c.normal_force > 0.0)
            .collect();
        on.extend(crate::limit::report(&problem, p, v).iter().map(|l| l.effort != 0.0));
        Ok(on)
    };
    let at_rest = loaded(params, &rest)?;
    let first_step = |moved: &dyn Fn(f64) -> Result<Vec<bool>, MbdError>| -> Result<f64, MbdError> {
        let mut h = FIRST_STEP;
        while h > SMALLEST_FIRST_STEP && (moved(h)? != at_rest || moved(-h)? != at_rest) {
            h *= 0.25;
        }
        Ok(h)
    };

    let inertia = inertias(&lin, params);
    let momenta: Vec<Vec<f64>> = basis
        .iter()
        .map(|u| {
            let p: Vec<Twist> = problem
                .twists(u)
                .iter()
                .zip(&inertia)
                .map(|(v, i)| i.map_or_else(Twist::default, |i| i.apply(*v)))
                .collect();
            flatten(&problem, &p)
        })
        .collect();
    let mass: Vec<Vec<f64>> = basis
        .iter()
        .map(|u| momenta.iter().map(|p| dot(u, p)).collect())
        .collect();

    let mut stiffness = vec![vec![0.0; d]; d];
    let mut damping = vec![vec![0.0; d]; d];
    for (b, u) in basis.iter().enumerate() {
        let h = first_step(&|h| loaded(&problem.retract(params, &scaled(u, h)), &rest))?;
        let k = ridders(h, |h| {
            let plus = net(&problem.retract(params, &scaled(u, h)))?;
            let minus = net(&problem.retract(params, &scaled(u, -h)))?;
            Ok(project(&quotient(&plus, &minus, h)))
        })?;
        let h = first_step(&|h| loaded(params, &problem.twists(&scaled(u, h))))?;
        let c = ridders(h, |h| {
            let plus = applied(params, &problem.twists(&scaled(u, h)))?;
            let minus = applied(params, &problem.twists(&scaled(u, -h)))?;
            Ok(project(&quotient(&plus, &minus, h)))
        })?;
        for a in 0..d {
            stiffness[a][b] = -k[a];
            damping[a][b] = -c[a];
        }
    }

    let mut bodies: Vec<(usize, BodyId)> = lin
        .bodies
        .keys()
        .zip(&problem.col_of)
        .filter_map(|(id, col)| col.map(|c| (c, *id)))
        .collect();
    bodies.sort_unstable();
    Ok(Linearization {
        time,
        bodies: bodies.into_iter().map(|(_, id)| id).collect(),
        basis,
        mass,
        damping,
        stiffness,
    })
}

impl Linearization {
    /// The modes of the linearized motion, lowest frequency first (see the
    /// module notes).
    pub fn modes(&self) -> Result<Vec<Mode>, MbdError> {
        let d = self.mass.len();
        if d == 0 {
            return Ok(Vec::new());
        }
        let l = cholesky(&self.mass).ok_or_else(|| {
            MbdError::new(
                codes::DYNAMICS_SINGULAR,
                format!(
                    "modal analysis at t = {}: a motion the joints allow carries no inertia",
                    self.time
                ),
                "give every free body positive mass and inertia about every axis it can turn about",
            )
        })?;
        let k = congruence(&l, &self.stiffness);
        let c = congruence(&l, &self.damping);
        let mut a = vec![vec![0.0; 2 * d]; 2 * d];
        for i in 0..d {
            a[i][d + i] = 1.0;
            for j in 0..d {
                a[d + i][j] = -k[i][j];
                a[d + i][d + j] = -c[i][j];
            }
        }
        let values = eigenvalues(a).ok_or_else(|| {
            MbdError::new(
                codes::MODAL_NOT_CONVERGED,
                format!("modal analysis at t = {}: the eigenvalue iteration did not settle", self.time),
                "check the model for loads many orders of magnitude apart",
            )
        })?;
        let biggest = values.iter().fold(0.0_f64, |m, (re, im)| m.max(re.hypot(*im)));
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
            let shape = match self.shape(sk, &mates) {
                Some(v) => (v, true),
                None => (mates[repeats % mates.len()].clone(), false),
            };
            found.push((sk, shape.0, shape.1));
        }
        Ok(found.iter().map(|(s, v, _)| self.mode(*s, v)).collect())
    }

    /// The shape of eigenvalue `s` by inverse iteration on `s²M + sC + K`,
    /// mass-orthogonal to `mates` (the shapes already found for the same
    /// eigenvalue); `None` when no eigenvector is left beside them.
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
fn frictionless(sys: &System) -> System {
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

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The central difference quotient `(plus − minus)/2h`.
fn quotient(plus: &[f64], minus: &[f64], h: f64) -> Vec<f64> {
    plus.iter().zip(minus).map(|(p, m)| (p - m) / (2.0 * h)).collect()
}

/// Ridders' extrapolation of a derivative from central difference
/// quotients `quotient(h)` at steps shrinking from `first` (Neville's
/// tableau in `h²`): the entry with the smallest error estimate.
fn ridders(first: f64, quotient: impl Fn(f64) -> Result<Vec<f64>, MbdError>) -> Result<Vec<f64>, MbdError> {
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
