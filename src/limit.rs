//! Joint limits: end stops on a joint coordinate (Adams `BISTOP`; the
//! joint limits of Inventor, SolidWorks Motion and RecurDyn) —
//! [`ForceElement::JointLimit`].
//!
//! Between its two stops a joint is free. Past either stop, the
//! coordinate's overshoot `d` meets the contact's [`Impact`] law,
//! `max(0, k·dᵉ + c·ḋ·STEP(d, 0, 0, d_damp, 1))`, as a generalized force
//! along the coordinate that pushes it back: a torque for a rotation, a
//! force for a translation. It reaches the two bodies through the
//! coordinate's gradient, as a joint spring's load does. Rotation is the
//! coordinate unwrapped across turns, so a stop may lie beyond ±π.
//!
//! A stop is a force element, not a constraint: it is as stiff as its
//! `impact` says. A kinematic range, which holds a coordinate inside its
//! stops while parts are placed or dragged, is a placement constraint and
//! belongs to `rcad-gcs` (ROADMAP §1). The stored energy `k·d^(e+1)/(e+1)`
//! joins `Energy::elastic`, and the damping's work is audited through
//! [`crate::power`]. With error control the integrator watches both stops
//! as it watches contact points: first touch and release
//! fall on step boundaries, and no step passes through a stop.

use serde::{Deserialize, Serialize};

use crate::contact::Impact;
use crate::force::{ForceElement, ForceId};
use crate::joint::JointId;
use crate::kinematics::{Problem, Twist};

/// One joint limit element's load at an instant.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LimitLoad {
    pub force_element: ForceId,
    pub joint: JointId,
    /// The joint coordinate (rad, unwrapped across turns / m).
    pub coordinate: f64,
    /// How far the coordinate is past a stop (rad / m): positive past the
    /// upper stop, negative past the lower one, zero between them.
    pub overshoot: f64,
    /// The generalized force the stops apply along the coordinate (N·m /
    /// N): positive from the lower stop, negative from the upper one.
    pub effort: f64,
}

/// `(overshoot, effort)` of stops `lower` / `upper` on a coordinate at
/// `value` moving at `rate` (see [`LimitLoad`]).
pub(crate) fn load(
    lower: Option<f64>,
    upper: Option<f64>,
    impact: &Impact,
    value: f64,
    rate: f64,
) -> (f64, f64) {
    if let Some(u) = upper.filter(|u| value > *u) {
        return (value - u, -impact.force(value - u, rate));
    }
    if let Some(l) = lower.filter(|l| value < *l) {
        return (value - l, impact.force(l - value, -rate));
    }
    (0.0, 0.0)
}

/// The elastic energy the stops store at coordinate `value`.
pub(crate) fn energy(lower: Option<f64>, upper: Option<f64>, impact: &Impact, value: f64) -> f64 {
    let (overshoot, _) = load(lower, upper, impact, value, 0.0);
    impact.energy(overshoot.abs())
}

/// Every joint limit element's load, in force-element id order (elements on
/// suppressed joints are left out).
pub(crate) fn report(problem: &Problem, params: &[f64], vel: &[Twist]) -> Vec<LimitLoad> {
    let sys = problem.sys;
    let mut out = Vec::new();
    for element in sys.forces.values() {
        let ForceElement::JointLimit {
            id,
            joint,
            slot,
            lower,
            upper,
            impact,
            ..
        } = element
        else {
            continue;
        };
        if sys.joints[joint].suppressed {
            continue;
        }
        let c = problem.coordinate(params, vel, *joint, *slot);
        let (overshoot, effort) = load(*lower, *upper, impact, c.v, c.d);
        out.push(LimitLoad {
            force_element: *id,
            joint: *joint,
            coordinate: c.v,
            overshoot,
            effort,
        });
    }
    out
}

/// Every stop's `(penetration, closing speed)` for the integrator's event
/// control, as [`crate::contact`] reports its points: the lower stop's
/// penetration is `lower − q`, the upper's `q − upper` (negative while
/// free).
pub(crate) fn watched(problem: &Problem, params: &[f64], vel: &[Twist]) -> Vec<(f64, f64)> {
    let sys = problem.sys;
    let mut out = Vec::new();
    for element in sys.forces.values() {
        let ForceElement::JointLimit {
            joint,
            slot,
            lower,
            upper,
            ..
        } = element
        else {
            continue;
        };
        if sys.joints[joint].suppressed {
            continue;
        }
        let c = problem.coordinate(params, vel, *joint, *slot);
        out.extend(lower.map(|l| (l - c.v, -c.d)));
        out.extend(upper.map(|u| (c.v - u, c.d)));
    }
    out
}

/// Whether the system has joint limits.
pub(crate) fn any(sys: &crate::system::System) -> bool {
    sys.forces
        .values()
        .any(|f| matches!(f, ForceElement::JointLimit { .. }))
}
