//! The energy and momentum audits of a state, and the power of its loads.

use std::collections::BTreeMap;

use glam::DVec3;

use super::loads::bushing_state;
use super::{accelerations, applied_forces, flatten, inertias, slot_twists};
use crate::body::BodyId;
use crate::contact;
use crate::driver::DriverSlot;
use crate::error::MbdError;
use crate::force::ForceElement;
use crate::friction::{reads_reactions, Loads};
use crate::joint::JointId;
use crate::kinematics::{check_state, read_pose, KinematicState, Problem, Twist};
use crate::system::System;

/// Energy audit of a state: kinetic, gravitational and elastic (spring)
/// potential. Potentials are zero at the world origin / free length.
#[derive(Debug, Clone, Copy, PartialEq, Default, serde::Serialize, serde::Deserialize)]
pub struct Energy {
    pub kinetic: f64,
    pub gravity: f64,
    pub elastic: f64,
}

impl Energy {
    pub fn total(&self) -> f64 {
        self.kinetic + self.gravity + self.elastic
    }
}

/// Momentum audit: total linear momentum and angular momentum about the
/// world origin.
#[derive(Debug, Clone, Copy, PartialEq, Default, serde::Serialize, serde::Deserialize)]
pub struct Momentum {
    pub linear: DVec3,
    pub angular: DVec3,
}

/// The power of every applied force (gravity and the force elements) at a
/// state, `Σ Q·v` (W). With scleronomic constraints the constraint forces do
/// no work, so `dT/dt` equals it — the work-energy audit.
pub fn power(
    sys: &System,
    time: f64,
    state: &KinematicState,
    velocity: &BTreeMap<BodyId, Twist>,
) -> Result<f64, MbdError> {
    sys.validate()?;
    check_state(sys, state)?;
    let problem = Problem::new(sys, time, &state.angles);
    let vel = slot_twists(sys, velocity);
    // A friction load that follows the reactions needs them for the audit.
    let reaction = if reads_reactions(sys) {
        let lambda = accelerations(&problem, &state.params, &vel)?.mu;
        Some((lambda, problem.jacobian_sparse(&state.params)))
    } else {
        None
    };
    let loads = reaction
        .as_ref()
        .map_or(Loads::NONE, |(lambda, j)| Loads::dynamic(lambda, j));
    let q = flatten(&problem, &applied_forces(&problem, &state.params, &vel, loads)?);
    Ok(q.iter()
        .zip(flatten(&problem, &vel))
        .map(|(a, b)| a * b)
        .sum())
}

/// The energy of a state: kinetic `½·vᵀMv`, gravitational `−m·g·x_com`,
/// the springs' `½·k·(l − l₀)² − preload·(l − l₀)` (joint springs alike,
/// bushings `½·dᵀK·d + ½·θᵀK_t·θ`, contacts their penalty's
/// `k·d^(e+1)/(e+1)`). Function forces, dampers and friction are not
/// potentials (their work is audited through [`power`]).
pub fn energy(
    sys: &System,
    state: &KinematicState,
    velocity: &BTreeMap<BodyId, Twist>,
) -> Result<Energy, MbdError> {
    sys.validate()?;
    check_state(sys, state)?;
    let problem = Problem::new(sys, 0.0, &state.angles);
    let vel = slot_twists(sys, velocity);
    let params = &state.params;
    let mut e = Energy::default();
    for (slot, (body, i)) in sys
        .bodies
        .values()
        .zip(inertias(sys, params))
        .enumerate()
    {
        let (t, r) = read_pose(params, slot);
        if let Some(i) = i {
            let p = i.apply(vel[slot]);
            e.kinetic += 0.5 * (p.linear.dot(vel[slot].linear) + p.angular.dot(vel[slot].angular));
        }
        if let Some(g) = sys.gravity {
            e.gravity -= body.mass_kg * g.dot(t + r * body.com);
        }
    }
    let rest = problem.at_rest();
    // A joint coordinate: the tracked (unwrapped) angle for rotation.
    let coordinate = |joint: JointId, slot: DriverSlot| match slot {
        DriverSlot::Rotation => state.joint_angle(joint).unwrap_or_default(),
        DriverSlot::Translation => problem.coordinate(params, &rest, joint, slot).v,
    };
    for element in sys.forces.values() {
        // A spring or stop on a suppressed joint holds nothing.
        if element.loaded_joint().is_some_and(|(joint, _)| sys.joints[&joint].suppressed) {
            continue;
        }
        match element {
            ForceElement::SpringDamper {
                marker1,
                marker2,
                stiffness,
                free_length,
                preload,
                ..
            } => {
                let p1 = problem.frame(params, &rest, *marker1).p.v;
                let p2 = problem.frame(params, &rest, *marker2).p.v;
                let stretch = (p2 - p1).length() - free_length;
                e.elastic += 0.5 * stiffness * stretch * stretch - preload * stretch;
            }
            ForceElement::JointSpringDamper {
                joint,
                slot,
                stiffness,
                free_value,
                preload,
                ..
            } => {
                let s = coordinate(*joint, *slot) - free_value;
                e.elastic += 0.5 * stiffness * s * s - preload * s;
            }
            ForceElement::JointLimit {
                joint,
                slot,
                lower,
                upper,
                impact,
                ..
            } => {
                e.elastic += crate::limit::energy(*lower, *upper, impact, coordinate(*joint, *slot));
            }
            ForceElement::Bushing {
                marker1,
                marker2,
                stiffness,
                torsion_stiffness,
                ..
            } => {
                let b = bushing_state(&problem, params, &rest, *marker1, *marker2);
                e.elastic += 0.5 * (b.d * *stiffness).dot(b.d)
                    + 0.5 * (b.theta * *torsion_stiffness).dot(b.theta);
            }
            // The penalty's stored deformation energy (its damping and
            // friction are dissipative, audited through `power`).
            ForceElement::Contact { .. } => {
                e.elastic += contact::element_energy(&problem, params, &rest, element)?;
            }
            _ => {}
        }
    }
    Ok(e)
}

/// The total linear momentum and the angular momentum about the world
/// origin.
pub fn momentum(
    sys: &System,
    state: &KinematicState,
    velocity: &BTreeMap<BodyId, Twist>,
) -> Result<Momentum, MbdError> {
    check_state(sys, state)?;
    let vel = slot_twists(sys, velocity);
    let mut out = Momentum::default();
    for (slot, i) in inertias(sys, &state.params).into_iter().enumerate() {
        let Some(i) = i else { continue };
        let origin = read_pose(&state.params, slot).0;
        let p = i.apply(vel[slot]);
        out.linear += p.linear;
        out.angular += origin.cross(p.linear) + p.angular;
    }
    Ok(out)
}
