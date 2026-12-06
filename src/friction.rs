//! Joint friction (M5-1): the Adams / SolidWorks Motion friction tier —
//! a friction load that follows the joint's own bearing load.
//!
//! The friction of a lower pair is `μ(slip)·N`, with `N` the *friction
//! load*: the reaction the joint carries, turned into a generalized load
//! by the geometry of the bearing surfaces (a radial force rubs at the pin
//! radius, an axial force at the thrust-face radius, a bending moment is
//! reacted as a force couple over the bearing spacing). The reaction comes
//! from the joint's own multipliers, so the equations of motion become
//!
//! ```text
//! M·v̇ + b + Jᵀλ = Q(q, v, λ)
//! ```
//!
//! — the friction is part of the unknown. The integrator's Newton solves
//! `(v̇, λ)` together and carries the `∂r/∂λ` block of the friction
//! ([`crate::integrate`]); the instantaneous solves iterate the saddle
//! point to the fixed point of `λ`.
//!
//! **Regularization.** Coulomb friction is set-valued at zero slip; like
//! the commercial solvers this crate replaces it with a smooth curve: a
//! ramp `0 → μ_s` over the stiction transition velocity, the Stribeck fall
//! to `μ_d` at the friction transition velocity, `μ_d` beyond. A dynamic
//! run therefore creeps instead of sticking (the creep speed is
//! `v_stiction·load/μ_s·N`, which the transition velocity sizes), and
//! [`crate::static_equilibrium`] measures the slip as a *displacement*
//! from the pose it started at instead — Adams' maximum stiction
//! deformation — so a mechanism can rest held by stiction.

use std::collections::BTreeSet;

use glam::{DQuat, DVec3};
use serde::{Deserialize, Serialize};

use crate::body::MarkerId;
use crate::driver::DriverSlot;
use crate::dynamics::coordinate_gradient;
use crate::force::{ForceElement, ForceId};
use crate::joint::{JointId, JointKind};
use crate::kinematics::{EquationOwner, Problem, Twist};
use crate::sparse::SparseRows;
use crate::system::System;

/// Below this slip (surface units) a direction is taken as zero: the
/// coefficient is zero there anyway, so the friction load is too.
pub(crate) const SLIP_EPS: f64 = 1.0e-300;

/// What the applied loads are evaluated against besides the state: the
/// constraint reaction joint friction reads, and the pose a static solve
/// measures its stiction displacement from.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Loads<'a> {
    /// The reaction, once a solve has one: the multipliers over
    /// [`Problem::rows`] and the constraint Jacobian at the pose being
    /// evaluated, which the solver has built anyway and the multipliers
    /// act through. `None` is "no reaction known", which leaves friction at
    /// its preload.
    pub(crate) reaction: Option<(&'a [f64], &'a SparseRows)>,
    /// The static-equilibrium stiction anchor: the pose the joint
    /// displacement is measured from. `None` in dynamics — the slip is
    /// then the joint's rate.
    pub(crate) anchor: Option<&'a [f64]>,
}

impl<'a> Loads<'a> {
    /// No reaction and no anchor: every load-dependent friction reads a
    /// zero reaction.
    pub(crate) const NONE: Loads<'static> = Loads {
        reaction: None,
        anchor: None,
    };

    /// The multipliers of a dynamic instant, with the Jacobian there.
    pub(crate) fn dynamic(lambda: &'a [f64], jacobian: &'a SparseRows) -> Self {
        Loads {
            reaction: Some((lambda, jacobian)),
            anchor: None,
        }
    }

    /// A static solve: the multipliers with the Jacobian, and the stiction
    /// anchor.
    pub(crate) fn static_at(lambda: &'a [f64], jacobian: &'a SparseRows, anchor: &'a [f64]) -> Self {
        Loads {
            reaction: Some((lambda, jacobian)),
            anchor: Some(anchor),
        }
    }
}

/// The friction load of one element at an instant: what the commercial
/// tools plot as the joint's friction force and torque.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FrictionLoad {
    /// The friction element.
    pub force_element: ForceId,
    /// The joint it rubs.
    pub joint: JointId,
    /// The friction load the reaction gives (N·m for a rotation, N for a
    /// translation): the load a coefficient of 1 would apply.
    pub normal_load: f64,
    /// The slip the coefficient was evaluated at: the joint's rate (rad/s
    /// revolute, m/s prismatic), the relative angular speed (spherical),
    /// or the surface slip speed at the pin (m/s, cylindrical) — in a
    /// static solve, the stiction displacement instead (rad or m).
    pub slip: f64,
    /// The regularized coefficient at that slip.
    pub coefficient: f64,
    /// The friction torque resisting rotation (N·m, a magnitude).
    pub torque: f64,
    /// The friction force resisting sliding (N, a magnitude).
    pub force: f64,
}

/// Whether any element's load depends on the multipliers: such a system's
/// instantaneous solves iterate.
pub(crate) fn reads_reactions(sys: &System) -> bool {
    sys.forces.values().any(ForceElement::reads_reactions)
}

/// The Stribeck curve's parameter gate, shared by joint friction and
/// contact friction: a usable pair of coefficients over a positive
/// stiction width. These are the preconditions of [`stribeck`], so they
/// live with it.
pub(crate) fn check_curve(
    mu_static: f64,
    mu_dynamic: f64,
    v_stiction: f64,
    v_friction: f64,
) -> Result<(), &'static str> {
    if ![mu_static, mu_dynamic, v_stiction, v_friction]
        .iter()
        .all(|v| v.is_finite())
    {
        return Err("non-finite friction coefficients or transition velocities");
    }
    if mu_dynamic < 0.0 || mu_static < mu_dynamic {
        return Err("friction needs mu_static ≥ mu_dynamic ≥ 0");
    }
    if v_stiction <= 0.0 || v_friction < v_stiction {
        return Err("friction needs 0 < stiction_velocity ≤ friction_velocity");
    }
    Ok(())
}

/// The smooth `STEP` ramp on `[0, 1]` (Adams' cubic Hermite): `0` and `1`
/// with zero slope at the ends.
pub(crate) fn smooth_step(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    x * x * (3.0 - 2.0 * x)
}

/// The regularized Stribeck coefficient at slip speed `s ≥ 0`: the ramp to
/// `mu_static` over `v_stiction`, the fall to `mu_dynamic` at
/// `v_friction`, constant beyond.
pub(crate) fn stribeck(mu_static: f64, mu_dynamic: f64, v_stiction: f64, v_friction: f64, s: f64) -> f64 {
    if s >= v_friction {
        return mu_dynamic;
    }
    if s <= v_stiction {
        return mu_static * smooth_step(s / v_stiction);
    }
    mu_static + (mu_dynamic - mu_static) * smooth_step((s - v_stiction) / (v_friction - v_stiction))
}

/// The friction of one element, resolved into the generalized loads the
/// joint's coordinates take.
struct Friction {
    load: FrictionLoad,
    /// Generalized load along the rotation coordinate (N·m), signed:
    /// revolute and cylindrical.
    along_rotation: f64,
    /// Generalized load along the translation coordinate (N), signed:
    /// prismatic and cylindrical.
    along_translation: f64,
    /// The friction couple on marker J's body (N·m, world frame):
    /// spherical, whose slip has no single coordinate.
    couple: DVec3,
}

/// The relative rotation of marker J in marker I's axes.
fn relative_rotation(problem: &Problem, params: &[f64], i: MarkerId, j: MarkerId) -> DQuat {
    problem.marker_rotation(params, i).conjugate() * problem.marker_rotation(params, j)
}

/// A joint's reaction resolved in marker I's axes: the force along the
/// joint axis and across it, the moment about it and across it, and the
/// resultant force. All zero when the element reads no reaction.
#[derive(Default)]
struct Reaction {
    f_axial: f64,
    f_radial: f64,
    m_axial: f64,
    m_bending: f64,
    total: f64,
}

/// One friction element at `(params, vel)` against `loads`; `None` when it
/// applies nothing (not a friction element, a suppressed joint, or a
/// static solve with stiction switched off).
fn evaluate(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    loads: Loads,
    element: &ForceElement,
) -> Option<Friction> {
    let ForceElement::JointFriction {
        id,
        joint,
        mu_static,
        mu_dynamic,
        stiction_velocity,
        friction_velocity,
        reaction_force,
        pin_radius,
        thrust_arm,
        bending_arm,
        preload,
        max_stiction_deformation,
        ..
    } = element
    else {
        return None;
    };
    let sys = problem.sys;
    let j = &sys.joints[joint];
    if j.suppressed {
        return None;
    }
    // A static solve with no stiction deformation leaves friction out
    // (Adams' "sliding only"); otherwise the displacement from the anchor
    // stands in for the slip.
    let creep = match loads.anchor {
        Some(anchor) if *max_stiction_deformation > 0.0 => {
            Some((anchor, 1.0 / max_stiction_deformation))
        }
        Some(_) => return None,
        None => None,
    };

    // The reaction this joint carries, in marker I's axes. An element with
    // no arms and no reaction-force term cannot use it — its load is the
    // preload alone — so constant friction never forms the wrench.
    let r = match loads.reaction.filter(|_| element.reads_reactions()) {
        Some((lambda, jacobian)) => {
            debug_assert_eq!(lambda.len(), problem.rows.len());
            let (force, torque) = problem.joint_wrench(params, *joint, lambda, jacobian);
            let axis = problem.frame(params, vel, j.marker1).z.v;
            let f_axial = force.dot(axis);
            let m_axial = torque.dot(axis);
            Reaction {
                f_axial,
                f_radial: (force - f_axial * axis).length(),
                m_axial,
                m_bending: (torque - m_axial * axis).length(),
                total: force.length(),
            }
        }
        None => Reaction::default(),
    };
    let over = |arm: f64, v: f64| if arm > 0.0 { v / arm } else { 0.0 };
    // Adams' "input forces to friction": the reaction force creates
    // friction only when the element says so.
    let gated = |v: f64| if *reaction_force { v } else { 0.0 };

    // The slip of a joint coordinate: its rate, or — at rest — its
    // displacement from the stiction anchor.
    let slip_of = |slot: DriverSlot| match creep {
        None => problem.coordinate(params, vel, *joint, slot).d,
        Some((anchor, _)) => {
            let now = problem.coordinate(params, vel, *joint, slot).v;
            let was = problem.coordinate(anchor, vel, *joint, slot).v;
            now - was
        }
    };
    // The coefficient at a slip measure: the Stribeck curve of the rate,
    // or the stiction ramp of the displacement. The stiction ramp
    // saturates at `mu_static` over `max_stiction_deformation` and — unlike
    // the velocity regularization — has stiffness at zero displacement,
    // which is what lets a static solve find the force that holds the
    // mechanism (`tanh` is the smooth form of Adams' stiction spring: the
    // deformation is the scale, not a hard cap).
    let mu = |s: f64| match creep {
        None => stribeck(*mu_static, *mu_dynamic, *stiction_velocity, *friction_velocity, s),
        Some((_, inverse)) => mu_static * (s * inverse).tanh(),
    };

    // Per kind: the friction load, the slip it is evaluated at, and how
    // the friction splits over the joint's free directions.
    let (n, slip, coefficient, along_rotation, along_translation, couple) = match j.kind {
        JointKind::Revolute => {
            // The pin rubs at its radius, the thrust face at its own, and
            // a bending moment presses the two pin ends apart.
            let n = pin_radius * gated(r.f_radial)
                + thrust_arm * gated(r.f_axial.abs())
                + 2.0 * pin_radius * over(*bending_arm, r.m_bending)
                + preload;
            let slip = slip_of(DriverSlot::Rotation);
            let coefficient = mu(slip.abs());
            let torque = -coefficient * n * direction(slip);
            (n, slip, coefficient, torque, 0.0, DVec3::ZERO)
        }
        JointKind::Prismatic => {
            // The guide carries the transverse force, the bending moment
            // over its overlap, and the moment about the sliding axis at
            // the pin radius.
            let n = gated(r.f_radial)
                + 2.0 * over(*bending_arm, r.m_bending)
                + over(*pin_radius, r.m_axial.abs())
                + preload;
            let slip = slip_of(DriverSlot::Translation);
            let coefficient = mu(slip.abs());
            let force = -coefficient * n * direction(slip);
            (n, slip, coefficient, 0.0, force, DVec3::ZERO)
        }
        JointKind::Cylindrical => {
            // Sliding and turning rub the same surface: one friction cone,
            // shared by the slip direction at the pin radius.
            let n = gated(r.f_radial) + 2.0 * over(*bending_arm, r.m_bending) + preload;
            let (slide, turn) = (
                slip_of(DriverSlot::Translation),
                slip_of(DriverSlot::Rotation) * pin_radius,
            );
            let s = (slide * slide + turn * turn).sqrt();
            let coefficient = mu(s);
            let (torque, force) = if s > SLIP_EPS {
                (
                    -coefficient * n * pin_radius * turn / s,
                    -coefficient * n * slide / s,
                )
            } else {
                (0.0, 0.0)
            };
            (n, s, coefficient, torque, force, DVec3::ZERO)
        }
        JointKind::Spherical => {
            // The ball rubs at its radius against the resultant force; the
            // slip has no single coordinate, so the couple follows the
            // relative angular velocity (or the relative rotation from the
            // stiction anchor).
            let n = pin_radius * gated(r.total) + preload;
            let slip = match creep {
                None => {
                    let slot = |m: MarkerId| problem.slot_of[&sys.markers[&m].body];
                    vel[slot(j.marker2)].angular - vel[slot(j.marker1)].angular
                }
                Some((anchor, scale)) => {
                    let was = relative_rotation(problem, anchor, j.marker1, j.marker2);
                    let now = relative_rotation(problem, params, j.marker1, j.marker2);
                    let (axis, angle) = (was.conjugate() * now).to_axis_angle();
                    problem.marker_rotation(params, j.marker1) * (axis * angle * scale)
                }
            };
            let s = slip.length();
            let coefficient = mu(s);
            let couple = if s > SLIP_EPS {
                -coefficient * n * slip / s
            } else {
                DVec3::ZERO
            };
            (n, s, coefficient, 0.0, 0.0, couple)
        }
        _ => return None,
    };
    Some(Friction {
        load: FrictionLoad {
            force_element: *id,
            joint: *joint,
            normal_load: n,
            slip,
            coefficient,
            // At most one of the two resists rotation, per kind.
            torque: along_rotation.abs() + couple.length(),
            force: along_translation.abs(),
        },
        along_rotation,
        along_translation,
        couple,
    })
}

/// The sign of the slip, and `0` at an exactly zero slip — where Coulomb
/// friction has no direction (`f64::signum` would answer `+1`).
fn direction(slip: f64) -> f64 {
    if slip > 0.0 {
        1.0
    } else if slip < 0.0 {
        -1.0
    } else {
        0.0
    }
}

/// Add one friction element's load to the per-slot applied loads `q`
/// (force, torque about the body origin): the generalized load rides the
/// joint coordinate's gradient, and a spherical joint's couple acts
/// directly between the two bodies.
pub(crate) fn apply(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    loads: Loads,
    element: &ForceElement,
    q: &mut [Twist],
) {
    let Some(f) = evaluate(problem, params, vel, loads, element) else {
        return;
    };
    let joint = f.load.joint;
    for (slot, load) in [
        (DriverSlot::Rotation, f.along_rotation),
        (DriverSlot::Translation, f.along_translation),
    ] {
        if load == 0.0 {
            continue;
        }
        for (s, grad) in coordinate_gradient(problem, params, joint, slot) {
            q[s].linear += load * grad.linear;
            q[s].angular += load * grad.angular;
        }
    }
    if f.couple != DVec3::ZERO {
        let j = &problem.sys.joints[&joint];
        let slot = |m: MarkerId| problem.slot_of[&problem.sys.markers[&m].body];
        q[slot(j.marker2)].angular += f.couple;
        q[slot(j.marker1)].angular -= f.couple;
    }
}

/// Every friction element's load at an instant, in force-element id order.
pub(crate) fn friction_report(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    loads: Loads,
) -> Vec<FrictionLoad> {
    problem
        .sys
        .forces
        .values()
        .filter_map(|e| evaluate(problem, params, vel, loads, e).map(|f| f.load))
        .collect()
}

/// The constant friction load (`μ_d · preload`) and the joint coordinate
/// it resists, for an element whose friction does not depend on the
/// reaction — what MuJoCo's `frictionloss` can express. `None` for
/// anything load-dependent. With a zero pin radius a cylindrical joint's
/// turning rubs nothing, so only its sliding carries the loss.
pub(crate) fn constant_loss(element: &ForceElement, kind: JointKind) -> Option<(DriverSlot, f64)> {
    let ForceElement::JointFriction {
        mu_dynamic,
        preload,
        ..
    } = element
    else {
        return None;
    };
    if element.reads_reactions() {
        return None;
    }
    let slot = match kind {
        JointKind::Prismatic | JointKind::Cylindrical => DriverSlot::Translation,
        _ => DriverSlot::Rotation,
    };
    Some((slot, mu_dynamic * preload))
}

/// The multiplier indices friction reads: the constraint rows of every
/// joint a load-dependent friction element rubs. `∂Q/∂λ` is zero outside
/// them, so the iteration matrix's `λ` block needs these columns only.
pub(crate) fn read_rows(problem: &Problem) -> Vec<usize> {
    let rubbing: BTreeSet<JointId> = problem
        .sys
        .forces
        .values()
        .filter(|e| e.reads_reactions())
        .filter_map(|e| e.friction_joint())
        .filter(|j| !problem.sys.joints[j].suppressed)
        .collect();
    if rubbing.is_empty() {
        return Vec::new();
    }
    // One pass over the rows, so the result is ascending and unique by
    // construction — it becomes the `LambdaBlock`'s column order.
    problem
        .rows
        .iter()
        .enumerate()
        .filter(|(_, r)| matches!(r.owner, EquationOwner::Joint(j) if rubbing.contains(&j)))
        .map(|(k, _)| k)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_coefficient_curve_is_continuous_and_bounded() {
        let (mu_s, mu_d, v_s, v_d) = (0.3, 0.2, 0.01, 0.1);
        let at = |s| stribeck(mu_s, mu_d, v_s, v_d, s);
        assert_eq!(at(0.0), 0.0);
        assert!((at(v_s) - mu_s).abs() < 1e-15);
        assert!((at(v_d) - mu_d).abs() < 1e-15);
        assert_eq!(at(10.0), mu_d);
        // Monotone up to the peak, down to the plateau, never above μs.
        let mut previous = 0.0;
        for i in 0..=100 {
            let s = v_s * i as f64 / 100.0;
            let m = at(s);
            assert!(m >= previous - 1e-15 && m <= mu_s + 1e-15);
            previous = m;
        }
        for i in 0..=100 {
            let s = v_s + (v_d - v_s) * i as f64 / 100.0;
            let m = at(s);
            assert!(m <= mu_s + 1e-15 && m >= mu_d - 1e-15);
        }
        // Smooth: the slope vanishes at both knots, so the one-sided
        // difference quotients agree well below the curve's own scale
        // (`mu_static / v_stiction`).
        let d = 1e-8;
        let scale = mu_s / v_s;
        for knot in [v_s, v_d] {
            let left = (at(knot) - at(knot - d)) / d;
            let right = (at(knot + d) - at(knot)) / d;
            assert!(
                (left - right).abs() < 1e-3 * scale,
                "kink at {knot}: {left} vs {right}"
            );
        }
    }
}
