//! The loads on the bodies: gravity and the force elements, as applied
//! forces at a pose and velocity, and the measures force functions, sensors
//! and plant outputs read.

use std::collections::BTreeMap;

use glam::{DMat3, DQuat, DVec3};

use super::slot_twists;
use crate::body::{Body, BodyId, MarkerId};
use crate::contact;
use crate::driver::DriverSlot;
use crate::error::{codes, MbdError};
use crate::force::{Argument, ForceElement, Function, MarkerAxis};
use crate::friction::{self, Loads};
use crate::jet::{FrameJet, PlacedFrame};
use crate::joint::{joint_coordinate, JointId};
use crate::kinematics::{check_state, joint_slots, read_pose, KinematicState, Problem, Twist, BODY_TWIST};
use crate::system::System;

/// Below this length (m) a spring's line of action is undefined.
const LENGTH_EPS: f64 = 1.0e-12;

/// A body's weight `m·g` at world orientation `rotation`, with its torque
/// about the body origin.
fn weight(body: &Body, rotation: DQuat, g: DVec3) -> Twist {
    let f = body.mass_kg * g;
    Twist {
        linear: f,
        angular: (rotation * body.com).cross(f),
    }
}

/// Add the world force `f` acting at the world `point` to the applied load
/// of `marker`'s body slot (force, torque about the body origin).
pub(crate) fn point_force(
    problem: &Problem,
    params: &[f64],
    q: &mut [Twist],
    marker: MarkerId,
    point: DVec3,
    f: DVec3,
) {
    let slot = problem.marker_slot(marker);
    let origin = read_pose(params, slot).0;
    q[slot].linear += f;
    q[slot].angular += (point - origin).cross(f);
}

/// The generalized applied forces `Q` per slot (force, torque about the body
/// origin): gravity and the force elements, at pose `params` and velocity
/// `vel`. Joint friction also reads the constraint multipliers of `loads`
/// (its load follows the joint's reaction); with none known it is at its
/// preload.
pub(crate) fn applied_forces(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    loads: Loads,
) -> Result<Vec<Twist>, MbdError> {
    let sys = problem.sys;
    let mut q = problem.at_rest();
    if let Some(g) = sys.gravity {
        for (slot, body) in sys.bodies.values().enumerate() {
            let w = weight(body, read_pose(params, slot).1, g);
            q[slot].linear += w.linear;
            q[slot].angular += w.angular;
        }
    }
    for element in sys.forces.values() {
        apply_element(problem, params, vel, loads, element, &mut q)?;
    }
    Ok(q)
}

/// Each load's loads alone at a pose and velocity: gravity's first (when
/// the system has gravity), then each force element's in the system's
/// order. Per load, the wrench on each of its slots `slots[s]` (gravity:
/// every body slot; an element: [`crate::coloring::element_slots`]). The
/// elements are applied one at a time to one scratch vector, read back at
/// their slots and cleared there, so the whole costs about one
/// [`applied_forces`].
pub(crate) fn loads_by_source(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    slots: &[Vec<usize>],
) -> Result<Vec<Vec<Twist>>, MbdError> {
    let sys = problem.sys;
    let mut sources = slots.iter();
    let mut out = Vec::with_capacity(slots.len());
    if let Some(g) = sys.gravity {
        let every = sources.next().expect("gravity's slots");
        let weights: Vec<Twist> = sys
            .bodies
            .values()
            .enumerate()
            .map(|(slot, body)| weight(body, read_pose(params, slot).1, g))
            .collect();
        out.push(every.iter().map(|&s| weights[s]).collect());
    }
    let mut scratch = problem.at_rest();
    for (element, own) in sys.forces.values().zip(sources) {
        apply_element(problem, params, vel, Loads::NONE, element, &mut scratch)?;
        out.push(own.iter().map(|&s| std::mem::take(&mut scratch[s])).collect());
        debug_assert!(
            scratch.iter().all(|t| *t == Twist::default()),
            "a force element loaded a body outside its slots"
        );
    }
    Ok(out)
}

/// A generalized force `f` along a joint coordinate, added to the per-slot
/// loads `q`: a torque about the joint axis for rotation, a force along it
/// for translation, on both of the joint's bodies.
pub(crate) fn push_along(problem: &Problem, params: &[f64], joint: JointId, slot: DriverSlot, f: f64, q: &mut [Twist]) {
    for (s, grad) in coordinate_gradient(problem, params, joint, slot) {
        q[s].linear += f * grad.linear;
        q[s].angular += f * grad.angular;
    }
}

/// One force element's loads at a pose and velocity, added to the per-slot
/// loads `q` (see [`applied_forces`]).
fn apply_element(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    loads: Loads,
    element: &ForceElement,
    q: &mut [Twist],
) -> Result<(), MbdError> {
    // A spring, effort or stop on a suppressed joint has nothing to act on.
    if element.loaded_joint().is_some_and(|(joint, _)| problem.sys.joints[&joint].suppressed) {
        return Ok(());
    }
    match element {
        ForceElement::SpringDamper {
            id,
            name,
            marker1,
            marker2,
            stiffness,
            damping,
            free_length,
            preload,
        } => {
            let p1 = problem.frame(params, vel, *marker1).p;
            let p2 = problem.frame(params, vel, *marker2).p;
            let d = p2.v - p1.v;
            let rate = p2.d - p1.d;
            let l = d.length();
            // Tension along marker 1 → marker 2 (pulls marker 1 toward 2).
            let tension = if l > LENGTH_EPS {
                let u = d / l;
                (stiffness * (l - free_length) + damping * u.dot(rate) - preload) * u
            } else if free_length.abs() <= LENGTH_EPS && *preload == 0.0 {
                // A zero-length spring is isotropic: f = k·d + c·ḋ.
                *stiffness * d + *damping * rate
            } else {
                return Err(MbdError::new(
                    codes::DEGENERATE_FORCE,
                    format!(
                        "spring-damper {} ({name}) has coincident markers but free length {free_length}: its line of action is undefined",
                        id.0
                    ),
                    "separate the markers, or use a zero free length for a coincident (bushing-like) spring",
                ));
            };
            point_force(problem, params, q, *marker1, p1.v, tension);
            point_force(problem, params, q, *marker2, p2.v, -tension);
        }
        ForceElement::AppliedForce { marker, force, .. } => {
            let p = problem.frame(params, vel, *marker).p.v;
            point_force(problem, params, q, *marker, p, *force);
        }
        ForceElement::AppliedTorque { marker, torque, .. } => {
            q[problem.marker_slot(*marker)].angular += *torque;
        }
        ForceElement::Force {
            marker,
            reference,
            direction,
            magnitude,
            ..
        } => {
            let f = evaluate(problem, params, vel, magnitude);
            let dir = world_direction(problem, params, vel, *reference, *direction);
            let p = problem.frame(params, vel, *marker).p.v;
            point_force(problem, params, q, *marker, p, f * dir);
        }
        ForceElement::Torque {
            marker,
            reference,
            direction,
            magnitude,
            ..
        } => {
            let t = evaluate(problem, params, vel, magnitude);
            let dir = world_direction(problem, params, vel, *reference, *direction);
            q[problem.marker_slot(*marker)].angular += t * dir;
        }
        ForceElement::LineForce {
            id,
            name,
            marker1,
            marker2,
            tension,
        } => {
            let t = evaluate(problem, params, vel, tension);
            let p1 = problem.frame(params, vel, *marker1).p.v;
            let p2 = problem.frame(params, vel, *marker2).p.v;
            let d = p2 - p1;
            let l = d.length();
            if l <= LENGTH_EPS {
                if t != 0.0 {
                    return Err(MbdError::new(
                        codes::DEGENERATE_FORCE,
                        format!(
                            "line force {} ({name}) has coincident markers and tension {t}: its line of action is undefined",
                            id.0
                        ),
                        "separate the markers",
                    ));
                }
                return Ok(());
            }
            let pull = t * d / l;
            point_force(problem, params, q, *marker1, p1, pull);
            point_force(problem, params, q, *marker2, p2, -pull);
        }
        ForceElement::JointSpringDamper {
            joint,
            slot,
            stiffness,
            damping,
            free_value,
            preload,
            ..
        } => {
            let c = problem.coordinate(params, vel, *joint, *slot);
            let f = -stiffness * (c.v - free_value) - damping * c.d + preload;
            push_along(problem, params, *joint, *slot, f, q);
        }
        ForceElement::JointEffort {
            joint,
            slot,
            effort,
            ..
        } => {
            let f = evaluate(problem, params, vel, effort);
            push_along(problem, params, *joint, *slot, f, q);
        }
        ForceElement::JointLimit {
            joint,
            slot,
            lower,
            upper,
            impact,
            ..
        } => {
            let c = problem.coordinate(params, vel, *joint, *slot);
            let (_, f) = crate::limit::load(*lower, *upper, impact, c.v, c.d);
            if f != 0.0 {
                push_along(problem, params, *joint, *slot, f, q);
            }
        }
        ForceElement::Bushing {
            marker1,
            marker2,
            stiffness,
            damping,
            torsion_stiffness,
            torsion_damping,
            ..
        } => {
            let b = bushing_state(problem, params, vel, *marker1, *marker2);
            let force_i = -(*stiffness * b.d + *damping * b.d_rate);
            let torque_i = -(*torsion_stiffness * b.theta + *torsion_damping * b.w_rel);
            let force = b.axes * force_i;
            let torque = b.axes * torque_i;
            // On J at its origin; the reaction on I at the same point.
            point_force(problem, params, q, *marker2, b.p_j, force);
            point_force(problem, params, q, *marker1, b.p_j, -force);
            q[problem.marker_slot(*marker2)].angular += torque;
            q[problem.marker_slot(*marker1)].angular -= torque;
        }
        ForceElement::JointFriction { .. } => friction::apply(problem, params, vel, loads, element, q),
        ForceElement::Contact { .. } => contact::apply(problem, params, vel, element, q)?,
    }
    Ok(())
}

/// `∂q/∂(v, ω)` of a joint coordinate for each free body of the joint —
/// the direction along which a generalized force on the coordinate acts.
/// The two marker frames are placed once and moved along each unit motion.
pub(crate) fn coordinate_gradient(
    problem: &Problem,
    params: &[f64],
    joint: JointId,
    slot: DriverSlot,
) -> Vec<(usize, Twist)> {
    let j = &problem.sys.joints[&joint];
    let (s1, f1) = problem.placed_frame(params, j.marker1);
    let (s2, f2) = problem.placed_frame(params, j.marker2);
    let mut out = Vec::new();
    for s in joint_slots(problem.sys, &problem.slot_of, joint) {
        if problem.col_of[s].is_none() {
            continue;
        }
        let mut g = [0.0; BODY_TWIST];
        for (dir, d) in g.iter_mut().enumerate() {
            let unit = Twist::unit(dir);
            let moving = |at: usize, f: &PlacedFrame| {
                let u = if at == s { unit } else { Twist::default() };
                f.moving(u.linear, u.angular)
            };
            *d = joint_coordinate(j.kind, slot, &moving(s1, &f1), &moving(s2, &f2))
                .unwrap_or_default()
                .d;
        }
        out.push((s, Twist::from_slice(&g)));
    }
    out
}

/// A bushing's deflection state, in marker I's axes.
pub(super) struct BushingState {
    /// Marker I's axes (columns), world frame.
    axes: DMat3,
    /// Displacement of J's origin from I's, and its rate as seen from I.
    pub(super) d: DVec3,
    d_rate: DVec3,
    /// Rotation vector of J relative to I, and the relative angular velocity.
    pub(super) theta: DVec3,
    w_rel: DVec3,
    /// J's origin, world frame.
    p_j: DVec3,
}

pub(super) fn bushing_state(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    m1: MarkerId,
    m2: MarkerId,
) -> BushingState {
    let (fi, fj) = (
        problem.frame(params, vel, m1),
        problem.frame(params, vel, m2),
    );
    let axes = DMat3::from_cols(fi.x.v, fi.y.v, fi.z.v);
    let mut rel = problem.marker_rotation(params, m1).inverse() * problem.marker_rotation(params, m2);
    if rel.w < 0.0 {
        rel = -rel;
    }
    let dw = fj.p.v - fi.p.v;
    let (wi, wj) = (vel[problem.marker_slot(m1)].angular, vel[problem.marker_slot(m2)].angular);
    let back = axes.transpose();
    BushingState {
        axes,
        d: back * dw,
        d_rate: back * (fj.p.d - fi.p.d - wi.cross(dw)),
        theta: rel.to_scaled_axis(),
        w_rel: back * (wj - wi),
        p_j: fj.p.v,
    }
}

/// A unit direction given in a reference marker's frame (`None`: world),
/// in world coordinates.
fn world_direction(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    reference: Option<MarkerId>,
    direction: DVec3,
) -> DVec3 {
    let unit = direction.normalize();
    let Some(r) = reference else { return unit };
    let f = problem.frame(params, vel, r);
    unit.x * f.x.v + unit.y * f.y.v + unit.z * f.z.v
}

/// A force function at the state `(params, vel)` and the problem's time.
fn evaluate(problem: &Problem, params: &[f64], vel: &[Twist], function: &Function) -> f64 {
    function.at(argument_value(problem, params, vel, &function.argument))
}

/// The value of a measure at a state (a force function's argument, a
/// sensor's measure).
pub(crate) fn argument_value(problem: &Problem, params: &[f64], vel: &[Twist], argument: &Argument) -> f64 {
    match *argument {
        Argument::Time => problem.time,
        Argument::JointCoordinate { joint, slot } => problem.coordinate(params, vel, joint, slot).v,
        Argument::JointRate { joint, slot } => problem.coordinate(params, vel, joint, slot).d,
        Argument::Distance { marker1, marker2 } | Argument::DistanceRate { marker1, marker2 } => {
            let p1 = problem.frame(params, vel, marker1).p;
            let p2 = problem.frame(params, vel, marker2).p;
            let d = p2.v - p1.v;
            let l = d.length();
            if matches!(argument, Argument::Distance { .. }) {
                l
            } else if l > LENGTH_EPS {
                d.dot(p2.d - p1.d) / l
            } else {
                0.0
            }
        }
        Argument::Displacement { marker1, marker2, axis }
        | Argument::Velocity { marker1, marker2, axis }
        | Argument::Angle { marker1, marker2, axis }
        | Argument::AngularVelocity { marker1, marker2, axis } => {
            let (f1, f2) = (problem.frame(params, vel, marker1), problem.frame(params, vel, marker2));
            let [e, next, last] = axes_from(&f2, axis);
            match argument {
                Argument::Displacement { .. } => (f1.p.v - f2.p.v).dot(e),
                Argument::Velocity { .. } => (f1.p.d - f2.p.d).dot(e),
                Argument::Angle { .. } => {
                    // Marker 1's axis after `axis`, from marker 2's.
                    let turned = axes_from(&f1, axis)[1];
                    turned.dot(last).atan2(turned.dot(next))
                }
                // The angular velocity.
                _ => (vel[problem.marker_slot(marker1)].angular - vel[problem.marker_slot(marker2)].angular).dot(e),
            }
        }
    }
}

/// A marker frame's `axis`, and the two after it in turn (x → y → z → x).
fn axes_from(f: &FrameJet, axis: MarkerAxis) -> [DVec3; 3] {
    match axis {
        MarkerAxis::X => [f.x.v, f.y.v, f.z.v],
        MarkerAxis::Y => [f.y.v, f.z.v, f.x.v],
        MarkerAxis::Z => [f.z.v, f.x.v, f.y.v],
    }
}

/// The value of a measure at a state (`velocity` per body, as a frame
/// carries it): a force function's [`Argument`], as a sensor watches it
/// and a linear plant outputs it. A marker or a joint coordinate it reads
/// must be there.
pub fn measure(
    sys: &System,
    time: f64,
    state: &KinematicState,
    velocity: &BTreeMap<BodyId, Twist>,
    argument: &Argument,
) -> Result<f64, MbdError> {
    sys.validate()?;
    check_state(sys, state)?;
    sys.check_reads(argument, "the measure reads")?;
    let problem = Problem::new(sys, time, &state.angles);
    Ok(argument_value(&problem, &state.params, &slot_twists(sys, velocity), argument))
}
