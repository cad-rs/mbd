//! Modal energy distribution (Adams/Linear's `KINETIC`, `STRAIN` and
//! `DISSIPAT` tables): how each mode's energy is shared out, among the
//! bodies that carry its motion and the loads that store and dissipate it.
//! A table of it says which part moves in a mode, and which spring or
//! damper to change to move or damp the mode.
//!
//! Every share is a fraction of the mode's total (multiply by 100 for
//! Adams' percentages). A mode's shape is complex in general (`φ = φ_r +
//! i·φ_i`), and each energy is the sum of its real and imaginary parts'.
//! That is the energy averaged over a cycle, which does not depend on the
//! mode's phase or scale.
//!
//! - **Kinetic**, per free body: `m·|v_c|² + ωᴴ·I·ω`, with `v_c` the
//!   velocity of the centre of mass and `I` the inertia about it, both in
//!   the world frame. It is split into the centre of mass's motion along
//!   world x, y and z, and the rotation's diagonal terms (xx, yy, zz) and
//!   cross terms (xy, xz, yz). A cross term may be negative. The bodies'
//!   totals add up to 1.
//! - **Strain**, per load: gravity, and each force element. It is the
//!   second derivative of the load's potential along the mode, taken along
//!   the motion the mechanism would coast through from that shape with no
//!   load at all: a geodesic of its kinetic energy. The shares add up to
//!   the mode's whole stiffness `φᴴ·K·φ` (to the differences' accuracy).
//!   For a load that needs no potential (a follower force), it is the same
//!   second derivative of its work. A load that is in balance on its own at
//!   the equilibrium (a spring at its free length) stores the same along
//!   any path. One that is not (a preloaded spring holding a weight off its
//!   hanging pose) stores an amount that depends on the path at second
//!   order. The coasting motion is the one that does not depend on how the
//!   mechanism is described: its coordinates, its bodies' origins, its
//!   units. In minimal coordinates, it is what a joint-space model gets
//!   when it adds `∇V·q̈`, with `q̈` the coasting acceleration, to its
//!   Hessian.
//!
//!   A share can be negative: gravity on an inverted pendulum, against the
//!   spring that holds it. A mode at 0 Hz (a free spin) stores nothing, and
//!   its strain is `None`.
//! - **Dissipation**, per force element: `φᴴ·C_e·φ`, the power each
//!   element's damping takes out of the mode, from the derivative of its
//!   loads in the velocities. A mode nothing damps, or one at 0 Hz, has
//!   `None`.
//!
//! The derivatives come from one pass over every load at once. Each force
//! element's loads are evaluated alone (gravity's too), and differenced
//! over every body coordinate a colour group of bodies at a time, as the
//! static modal analysis does. A mode's shares are then quadratic forms of
//! them in its shape, so the cost grows with the model, not with its modes
//! times its loads.
//!
//! The shares are those of the static linearization ([`modal_analysis`]).
//! Friction does not enter, as it does not enter that. A modal study with
//! `energy` ([`Analysis::Modal`]) puts them on every frame.
//!
//! [`modal_analysis`]: crate::modal_analysis
//! [`Analysis::Modal`]: crate::Analysis::Modal

use std::collections::BTreeMap;

use glam::{DMat3, DVec3};
use serde::{Deserialize, Serialize};

use crate::body::BodyId;
use crate::dynamics::{accelerations, flatten, loads_by_source};
use crate::error::{codes, MbdError};
use crate::force::ForceId;
use crate::integrate::{element_slots, Coloring};
use crate::kinematics::{check_state, KinematicState, Problem, Twist, BODY_TWIST};
use crate::modal::{
    coloured_derivative, first_step, free_bodies, frictionless, loaded, quotient, ModalAnalysis, Mode,
    COLOURED_FIRST_STEP,
};
use crate::system::System;

/// How one mode's energy is shared out (see the module notes). Each share
/// is a fraction of the mode's total.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ModeEnergy {
    /// Per free body, its share of the kinetic energy.
    pub kinetic: BTreeMap<BodyId, KineticShare>,
    /// The loads' shares of the strain energy: `None` for a mode that
    /// stores none (0 Hz).
    pub strain: Option<LoadShares>,
    /// The force elements' shares of the energy dissipated: `None` for a
    /// mode that dissipates none.
    pub dissipation: Option<LoadShares>,
}

/// A body's share of a mode's kinetic energy, and its parts.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct KineticShare {
    pub total: f64,
    /// The centre of mass's motion along world x, y and z.
    pub translation: DVec3,
    /// The rotation about the centre of mass, with the world-frame inertia:
    /// xx, yy, zz, then the cross terms xy, xz and yz.
    pub rotation: [f64; 6],
}

/// The loads' shares of a mode's strain or dissipated energy.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct LoadShares {
    /// Gravity's share (0 without gravity, and always 0 for dissipation).
    pub gravity: f64,
    /// Each force element's share, by id: every element the linearization
    /// takes in, friction left out.
    pub elements: BTreeMap<ForceId, f64>,
}

/// Where a load comes from.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Source {
    Gravity,
    Element(ForceId),
}

/// Below this, relative to the mode's kinetic energy times `|s|²` (strain)
/// or `|s|` (dissipation), a mode stores or dissipates nothing.
const NOTHING: f64 = 1e-9;

/// The energy distribution of each mode of `analysis`, a static modal
/// analysis of `sys` about `state` ([`crate::modal_analysis`] with the same
/// system and state), in its order. An analysis of another system, or of
/// other bodies, is [`codes::STATE_MISMATCH`].
pub fn energy_distribution(
    sys: &System,
    state: &KinematicState,
    analysis: &ModalAnalysis,
) -> Result<Vec<ModeEnergy>, MbdError> {
    sys.validate()?;
    check_state(sys, state)?;
    let lin = frictionless(sys);
    let time = analysis.linearization.time;
    let problem = Problem::new(&lin, time, &state.angles);
    let mismatch = |detail: &str| {
        MbdError::new(
            codes::STATE_MISMATCH,
            format!("modal energy: the modal analysis is not of this system and state ({detail})"),
            "pass the system and state the modal analysis was taken of",
        )
    };
    if analysis.linearization.bodies != free_bodies(&problem) {
        return Err(mismatch("other free bodies"));
    }
    if analysis.linearization.basis.iter().any(|u| u.len() != problem.n_cols) {
        return Err(mismatch("another basis"));
    }
    let params = &state.params;
    let j = problem.jacobian_sparse(params);
    let allowed = |u: &[f64]| {
        j.rows.iter().all(|row| {
            let along: f64 = row.iter().map(|&(c, v)| v * u[c]).sum();
            let size: f64 = row.iter().map(|&(_, v)| v * v).sum::<f64>().sqrt();
            along.abs() <= 1e-6 * size.max(1.0)
        })
    };
    if !analysis.linearization.basis.iter().all(|u| allowed(u)) {
        return Err(mismatch("motions the joints do not allow"));
    }
    let rest = vec![Twist::default(); problem.n_bodies()];
    let at_rest = loaded(&problem, params, &rest)?;

    // The loads, gravity first, then the force elements; and the system with
    // none, for the coasting motion.
    let mut sources: Vec<(Source, Vec<usize>)> = Vec::new();
    if lin.gravity.is_some() {
        sources.push((Source::Gravity, (0..problem.n_bodies()).collect()));
    }
    for (id, element) in &lin.forces {
        sources.push((Source::Element(*id), element_slots(&problem, element)));
    }
    let mut unloaded = lin.clone();
    unloaded.gravity = None;
    unloaded.forces.clear();
    let coasting = Problem::new(&unloaded, time, &state.angles);
    let still = flatten(&coasting, &accelerations(&coasting, params, &rest)?.acc);
    // Every load's loads as one compact vector: per load, the six rows of
    // each of its slots, in order (`start[s]` where load `s` begins).
    let slots: Vec<Vec<usize>> = sources.iter().map(|(_, s)| s.clone()).collect();
    let start: Vec<usize> = slots
        .iter()
        .scan(0, |at, own| {
            let here = *at;
            *at += BODY_TWIST * own.len();
            Some(here)
        })
        .collect();
    let compact = |p: &[f64], v: &[Twist]| -> Result<Vec<f64>, MbdError> {
        Ok(loads_by_source(&problem, p, v, &slots)?
            .iter()
            .flatten()
            .flat_map(|t| t.to_array())
            .collect())
    };
    let held = compact(params, &rest)?;
    // The compact rows a body slot's pose or velocity enters: its own rows
    // of gravity, and every row of each element it takes part in.
    let mut enters: Vec<Vec<usize>> = vec![Vec::new(); problem.n_bodies()];
    for ((source, own), &at) in sources.iter().zip(&start) {
        match source {
            Source::Gravity => {
                for (i, &slot) in own.iter().enumerate() {
                    enters[slot].extend(at + BODY_TWIST * i..at + BODY_TWIST * (i + 1));
                }
            }
            Source::Element(_) => {
                for &slot in own {
                    enters[slot].extend(at..at + BODY_TWIST * own.len());
                }
            }
        }
    }

    // The derivatives of every load in the pose and the velocity over every
    // coordinate, a colour group of bodies at a time (the static modal
    // analysis's differences, see `crate::modal`), sorted out per load as
    // `(row, coordinate, value)` entries of `∂Q_s/∂q` and `∂Q_s/∂v`.
    let coloring = Coloring::new(&problem);
    let scaled = |e: &[f64], h: f64| -> Vec<f64> { e.iter().map(|x| x * h).collect() };
    let per_load = |entries: Vec<(usize, usize, f64)>| -> Vec<Vec<(usize, usize, f64)>> {
        let mut out = vec![Vec::new(); sources.len()];
        for (r, c, v) in entries {
            let s = start.partition_point(|&at| at <= r) - 1;
            let (i, axis) = ((r - start[s]) / BODY_TWIST, (r - start[s]) % BODY_TWIST);
            if let Some(base) = problem.col_of[slots[s][i]] {
                out[s].push((base + axis, c, v));
            }
        }
        out
    };
    let slopes = per_load(coloured_derivative(
        &problem,
        &coloring,
        |t| enters[t].clone(),
        |e| first_step(COLOURED_FIRST_STEP, &at_rest, |h| loaded(&problem, &problem.retract(params, &scaled(e, h)), &rest)),
        |e, h| {
            let plus = compact(&problem.retract(params, &scaled(e, h)), &rest)?;
            let minus = compact(&problem.retract(params, &scaled(e, -h)), &rest)?;
            Ok(quotient(&plus, &minus, h))
        },
    )?);
    let drags = per_load(coloured_derivative(
        &problem,
        &coloring,
        |t| enters[t].clone(),
        |e| first_step(COLOURED_FIRST_STEP, &at_rest, |h| loaded(&problem, params, &problem.twists(&scaled(e, h)))),
        |e, h| {
            let plus = compact(params, &problem.twists(&scaled(e, h)))?;
            let minus = compact(params, &problem.twists(&scaled(e, -h)))?;
            Ok(quotient(&plus, &minus, h))
        },
    )?);
    // `uᵀ·A·u` of entries `A`.
    let quadratic = |a: &[(usize, usize, f64)], u: &[f64]| -> f64 { a.iter().map(|&(r, c, v)| u[r] * v * u[c]).sum() };

    // Per load, its strain and dissipation along a unit tangent `u`.
    let along = |u: &[f64]| -> Result<(Vec<f64>, Vec<f64>), MbdError> {
        let coast: Vec<f64> = flatten(&coasting, &accelerations(&coasting, params, &problem.twists(u))?.acc)
            .iter()
            .zip(&still)
            .map(|(a, b)| a - b)
            .collect();
        let mut strain = Vec::with_capacity(sources.len());
        let mut dissipation = Vec::with_capacity(sources.len());
        for (s, ((source, own), &at)) in sources.iter().zip(&start).enumerate() {
            // `Q_s(q₀)·coast`: the load at rest on the coasting acceleration.
            let work: f64 = own
                .iter()
                .enumerate()
                .filter_map(|(i, &slot)| problem.col_of[slot].map(|base| (i, base)))
                .map(|(i, base)| {
                    (0..BODY_TWIST).map(|axis| held[at + BODY_TWIST * i + axis] * coast[base + axis]).sum::<f64>()
                })
                .sum();
            strain.push(-quadratic(&slopes[s], u) - work);
            dissipation.push(match source {
                Source::Gravity => 0.0,
                Source::Element(_) => -quadratic(&drags[s], u),
            });
        }
        Ok((strain, dissipation))
    };

    let mut out = Vec::with_capacity(analysis.modes.len());
    for mode in &analysis.modes {
        let (kinetic, total) = kinetic(sys, state, mode);
        let mut strain = vec![0.0; sources.len()];
        let mut dissipation = vec![0.0; sources.len()];
        for part in [false, true] {
            let x = tangent(&problem, state, mode, part);
            let norm = dot(&x, &x).sqrt();
            if norm == 0.0 {
                continue;
            }
            let unit: Vec<f64> = x.iter().map(|v| v / norm).collect();
            let (e, d) = along(&unit)?;
            for (acc, v) in strain.iter_mut().zip(e) {
                *acc += norm * norm * v;
            }
            for (acc, v) in dissipation.iter_mut().zip(d) {
                *acc += norm * norm * v;
            }
        }
        let s = mode.real.hypot(mode.imag);
        let shares = |parts: &[f64], floor: f64| -> Option<LoadShares> {
            let sum: f64 = parts.iter().sum();
            if s == 0.0 || parts.iter().map(|v| v.abs()).sum::<f64>() <= floor || sum == 0.0 {
                return None;
            }
            let mut shares = LoadShares::default();
            for ((source, _), v) in sources.iter().zip(parts) {
                match source {
                    Source::Gravity => shares.gravity = v / sum,
                    Source::Element(id) => {
                        shares.elements.insert(*id, v / sum);
                    }
                }
            }
            Some(shares)
        };
        out.push(ModeEnergy {
            kinetic,
            strain: shares(&strain, NOTHING * total * s * s),
            dissipation: shares(&dissipation, NOTHING * total * s),
        });
    }
    Ok(out)
}

/// The real (`imaginary = false`) or imaginary part of a mode's shape as a
/// tangent vector of `problem`.
fn tangent(problem: &Problem, state: &KinematicState, mode: &Mode, imaginary: bool) -> Vec<f64> {
    let mut x = vec![0.0; problem.n_cols];
    for (id, shape) in &mode.shape {
        let Some(base) = state.slot_of.get(id).and_then(|&slot| problem.col_of[slot]) else {
            continue;
        };
        let twist = if imaginary { shape.imag } else { shape.real };
        x[base..base + BODY_TWIST].copy_from_slice(&twist.to_array());
    }
    x
}

/// Each body's share of a mode's kinetic energy, and the total the shares
/// are of.
fn kinetic(sys: &System, state: &KinematicState, mode: &Mode) -> (BTreeMap<BodyId, KineticShare>, f64) {
    let mut raw: BTreeMap<BodyId, KineticShare> = BTreeMap::new();
    for (id, shape) in &mode.shape {
        let (Some(body), Some((_, rotation))) = (sys.bodies.get(id), state.body_pose(*id)) else {
            continue;
        };
        let arm = rotation * body.com;
        let frame = DMat3::from_quat(rotation);
        let inertia = frame * body.inertia_com * frame.transpose();
        let mut share = KineticShare::default();
        for part in [shape.real, shape.imag] {
            let (v, w) = (part.linear + part.angular.cross(arm), part.angular);
            share.translation += body.mass_kg * v * v;
            let i = |r: usize, c: usize| inertia.col(c)[r];
            let terms = [
                i(0, 0) * w.x * w.x,
                i(1, 1) * w.y * w.y,
                i(2, 2) * w.z * w.z,
                2.0 * i(0, 1) * w.x * w.y,
                2.0 * i(0, 2) * w.x * w.z,
                2.0 * i(1, 2) * w.y * w.z,
            ];
            for (acc, t) in share.rotation.iter_mut().zip(terms) {
                *acc += t;
            }
        }
        share.total = share.translation.element_sum() + share.rotation.iter().sum::<f64>();
        raw.insert(*id, share);
    }
    let total: f64 = raw.values().map(|s| s.total).sum();
    if total > 0.0 {
        for share in raw.values_mut() {
            share.total /= total;
            share.translation /= total;
            for r in &mut share.rotation {
                *r /= total;
            }
        }
    }
    (raw, total)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
