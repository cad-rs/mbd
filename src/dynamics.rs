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

use std::collections::BTreeMap;

use glam::{DMat3, DQuat, DVec3};

use crate::body::{Body, BodyId, MarkerId};
use crate::error::{codes, MbdError};
use crate::contact::{self, contact_report, ContactLoad};
use crate::force::{Argument, ForceElement, Function, MarkerAxis};
use crate::friction::{self, friction_report, reads_reactions, FrictionLoad, Loads};
use crate::limit::LimitLoad;
use crate::driver::DriverSlot;
use crate::integrate::Coloring;
use crate::jet::PlacedFrame;
use crate::joint::{joint_coordinate, JointId};
use crate::kinematics::{
    check_state, describe, joint_slots, position_ic, position_ic_from, read_pose, EquationRef,
    KinematicState, Problem, Twist, BODY_PARAMS, BODY_TWIST,
};
use crate::linalg::{inf_norm, transpose, RowFactor};
use crate::sparse::{dense_saddle, saddle_mul, SaddleFactor, SparseRows, Triplets};
use crate::system::System;

/// Below this length (m) a spring's line of action is undefined.
const LENGTH_EPS: f64 = 1.0e-12;

/// Static equilibrium: Newton iteration cap.
const STATIC_MAX_ITER: usize = 200;

/// Static equilibrium: force-balance tolerance relative to the load scale.
const STATIC_FORCE_TOL: f64 = 1.0e-9;

/// Static equilibrium: constraint residual tolerance (m / rad).
const STATIC_CONSTRAINT_TOL: f64 = 1.0e-10;

/// Static equilibrium: central-difference step of the tangent stiffness.
const STIFFNESS_STEP: f64 = 1.0e-6;

/// Static equilibrium: the finer step the stiffness is differenced with
/// where Newton finds no step on the first, and while settling. A contact
/// whose gap or penetration is smaller than [`STIFFNESS_STEP`] shows the
/// differences across its kink a stiffness it does not have: a follower
/// a hair clear of its cam (a gap of 2e-7 m left by the step before) seems
/// held by half the contact's stiffness, and Newton's step stops short of
/// the cam. Differenced this finely, a gap that wide reads as no
/// stiffness, and the solve settles onto the cam.
const KINK_STEP: f64 = 1.0e-9;

/// Static equilibrium: the imbalance a pose can be told to, in units of
/// rounding: a coordinate is known to an ulp or so, which a stiffness `K`
/// turns into `|K|·ε·|q|` of force (a contact of 1e10 N/m at 5 cm, about
/// 1e-7 N). The force tolerance is never tighter than this many of those:
/// the contact's own geometry (a cam's turn, its nearest point) rounds a
/// few times over.
const RESOLUTION_ULPS: f64 = 16.0;

/// Static equilibrium: largest rotation (rad) one Newton step may apply to a
/// body.
const MAX_STEP_ROTATION: f64 = 0.5;

/// Static equilibrium: how far past first touch (m) a step may carry a
/// contact point still clear of its contact (see [`static_equilibrium`]).
/// Landing [`KINK_STEP`] in, the contact shows its full stiffness to the
/// fine differences.
const TOUCH: f64 = KINK_STEP;

/// Static equilibrium: the least fraction of its predicted fall a Newton
/// step must give the merit (Armijo's condition). An exact Newton step
/// takes the merit along `(1 − s)²` to the fraction `s` of the step, so a
/// step taken to `s` must leave it below `1 − 2·SUFFICIENT_FALL·s` of
/// where it was. A contact pressed in by less than [`STIFFNESS_STEP`]
/// shows half its stiffness to the central differences across its kink:
/// its full step overshoots to the other side and leaves the merit where
/// it was, and is refused for the half step that lands.
const SUFFICIENT_FALL: f64 = 0.1;

/// Settling (the static solve's fallback): the travel (m / rad) of its
/// first step, how much the force imbalance may grow on a step it keeps,
/// how much `h` grows after a kept step and shrinks after a refused one,
/// the refusals per step and the steps it takes at most.
const SETTLE_FIRST: f64 = 1.0e-6;
const SETTLE_GROWTH: f64 = 100.0;
const SETTLE_LONGER: f64 = 4.0;
const SETTLE_SHORTER: f64 = 16.0;
const SETTLE_RETRIES: usize = 20;
const SETTLE_MAX_ITER: usize = 60;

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

/// A solved static equilibrium.
#[derive(Debug, Clone, PartialEq)]
pub struct StaticEquilibrium {
    pub time: f64,
    pub state: KinematicState,
    /// The constraint multipliers holding the loads (see
    /// [`DynamicFrame::multipliers`]); a driver's is the effort that holds
    /// its joint at the prescribed value — the "unknown force" of
    /// Inventor / the static motor load of Creo.
    pub multipliers: Vec<(EquationRef, f64)>,
    /// Redundant equations (non-unique multipliers; the minimum-norm split
    /// is reported).
    pub redundant: Vec<EquationRef>,
    /// Newton iterations taken.
    pub iterations: usize,
    /// The joint friction holding the equilibrium, in force-element id
    /// order (empty without friction elements). At rest the friction is
    /// the stiction one: the load that holds the mechanism within
    /// `max_stiction_deformation` of the pose the solve started from (see
    /// [`crate::ForceElement::JointFriction`]), which is why it is
    /// reported with the equilibrium rather than recomputed from the state.
    pub friction: Vec<FrictionLoad>,
}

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
    let slot = problem.slot_of[&problem.sys.markers[&marker].body];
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
    let mut q = vec![Twist::default(); problem.n_bodies()];
    if let Some(g) = sys.gravity {
        for (slot, body) in sys.bodies.values().enumerate() {
            let r = read_pose(params, slot).1;
            let f = body.mass_kg * g;
            q[slot].linear += f;
            q[slot].angular += (r * body.com).cross(f);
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
/// every body slot; an element: [`crate::integrate::element_slots`]). The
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
            .map(|(slot, body)| {
                let r = read_pose(params, slot).1;
                let f = body.mass_kg * g;
                Twist {
                    linear: f,
                    angular: (r * body.com).cross(f),
                }
            })
            .collect();
        out.push(every.iter().map(|&s| weights[s]).collect());
    }
    let mut scratch = vec![Twist::default(); problem.n_bodies()];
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
fn push_along(problem: &Problem, params: &[f64], joint: JointId, slot: DriverSlot, f: f64, q: &mut [Twist]) {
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
    let sys = problem.sys;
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
            let slot = problem.slot_of[&sys.markers[marker].body];
            q[slot].angular += *torque;
        }
        ForceElement::Force {
            marker,
            reference,
            direction,
            magnitude,
            ..
        } => {
            let f = evaluate(problem, params, vel, magnitude)?;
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
            let t = evaluate(problem, params, vel, magnitude)?;
            let dir = world_direction(problem, params, vel, *reference, *direction);
            let slot = problem.slot_of[&sys.markers[marker].body];
            q[slot].angular += t * dir;
        }
        ForceElement::LineForce {
            id,
            name,
            marker1,
            marker2,
            tension,
        } => {
            let t = evaluate(problem, params, vel, tension)?;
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
            if sys.joints[joint].suppressed {
                return Ok(());
            }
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
            if sys.joints[joint].suppressed {
                return Ok(());
            }
            let f = evaluate(problem, params, vel, effort)?;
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
            if sys.joints[joint].suppressed {
                return Ok(());
            }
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
            let (sj, si) = (
                problem.slot_of[&sys.markers[marker2].body],
                problem.slot_of[&sys.markers[marker1].body],
            );
            q[sj].angular += torque;
            q[si].angular -= torque;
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
struct BushingState {
    /// Marker I's axes (columns), world frame.
    axes: DMat3,
    /// Displacement of J's origin from I's, and its rate as seen from I.
    d: DVec3,
    d_rate: DVec3,
    /// Rotation vector of J relative to I, and the relative angular velocity.
    theta: DVec3,
    w_rel: DVec3,
    /// J's origin, world frame.
    p_j: DVec3,
}

fn bushing_state(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    m1: MarkerId,
    m2: MarkerId,
) -> BushingState {
    let sys = problem.sys;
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
    let slot = |m: MarkerId| problem.slot_of[&sys.markers[&m].body];
    let (wi, wj) = (vel[slot(m1)].angular, vel[slot(m2)].angular);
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
fn evaluate(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    function: &Function,
) -> Result<f64, MbdError> {
    Ok(function.at(argument_value(problem, params, vel, &function.argument)))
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
            // Marker 2's axis, and the two after it in turn.
            let (e, next, last) = match axis {
                MarkerAxis::X => (f2.x.v, f2.y.v, f2.z.v),
                MarkerAxis::Y => (f2.y.v, f2.z.v, f2.x.v),
                MarkerAxis::Z => (f2.z.v, f2.x.v, f2.y.v),
            };
            match argument {
                Argument::Displacement { .. } => (f1.p.v - f2.p.v).dot(e),
                Argument::Velocity { .. } => (f1.p.d - f2.p.d).dot(e),
                Argument::Angle { .. } => {
                    // Marker 1's axis after `axis`, from marker 2's.
                    let turned = match axis {
                        MarkerAxis::X => f1.y.v,
                        MarkerAxis::Y => f1.z.v,
                        MarkerAxis::Z => f1.x.v,
                    };
                    turned.dot(last).atan2(turned.dot(next))
                }
                _ => {
                    let spin = |m: MarkerId| vel[problem.slot_of[&problem.sys.markers[&m].body]].angular;
                    (spin(marker1) - spin(marker2)).dot(e)
                }
            }
        }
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
    check_state(sys, state)?;
    for marker in argument.markers() {
        if !sys.markers.contains_key(&marker) {
            return Err(MbdError::new(
                codes::DANGLING_MARKER,
                format!("the measure reads missing marker {}", marker.0),
                "measure markers the system has",
            ));
        }
    }
    if let Some((joint, slot)) = argument.joint() {
        match sys.joints.get(&joint) {
            None => {
                return Err(MbdError::new(
                    codes::DANGLING_JOINT,
                    format!("the measure reads missing joint {}", joint.0),
                    "measure joints the system has",
                ))
            }
            Some(j) if !j.kind.drives(slot) => {
                return Err(MbdError::new(
                    codes::SLOT_UNSUPPORTED,
                    format!("the measure reads {slot:?}, not a coordinate of {:?} joint {}", j.kind, joint.0),
                    "measure a rotation (revolute, cylindrical, planar) or translation (prismatic, cylindrical) coordinate",
                ))
            }
            Some(_) => {}
        }
    }
    let problem = Problem::new(sys, time, &state.angles);
    Ok(argument_value(&problem, &state.params, &slot_twists(sys, velocity), argument))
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
        let lambda = accelerations(&problem, &state.params, &vel)?.lambda;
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

/// A saddle-point solution with the redundant constraint rows (ascending).
pub(crate) struct SaddleSolution {
    pub(crate) x: Vec<f64>,
    pub(crate) mu: Vec<f64>,
    pub(crate) redundant: Vec<usize>,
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
    solve_factored(problem, factor.as_ref(), a, j, top, bottom, what, 1.0)
}

/// [`solve_saddle`] for a static step, `A` a tangent stiffness (with or
/// without the settling's `M/h`). In turn:
/// - the sparse factorization of `[A Jᵀ; J 0]` as it is;
/// - the sparse factorization of the augmented Lagrangian
///   ([`augmented_step`]), which takes a stiffness whose body blocks are
///   singular, as a jointed part's translation is;
/// - the dense, diagnosing one. Once Newton has found no step (`scaled`),
///   it is fed `J` scaled by a power of two near `A`'s largest entry (and
///   `μ` scaled back): its rank test normalizes each row, and a contact of
///   1e10 N/m would otherwise leave the constraint entries of order 1
///   beside it below its threshold, two bodies' rows the contact couples
///   alike, and the step at nothing. The scaling changes which of several
///   solutions the dense solve picks along a free motion, so a solve that
///   finds its steps without it never meets it.
fn solve_static_saddle(
    problem: &Problem,
    a: &[(usize, usize, f64)],
    j: &SparseRows,
    top: &[f64],
    bottom: &[f64],
    what: &str,
    scaled: bool,
) -> Result<SaddleSolution, MbdError> {
    let n = problem.n_cols;
    if let Some(factor) = SaddleFactor::new(n, a, j) {
        if let Some((x, mu)) = factor.solve(top, bottom) {
            let redundant = factor.redundant().to_vec();
            return Ok(SaddleSolution { x, mu, redundant });
        }
    }
    if let Some(solution) = augmented_step(n, a, j, top, bottom) {
        return Ok(solution);
    }
    let biggest = a.iter().fold(0.0_f64, |m, &(_, _, v)| m.max(v.abs()));
    let scale = if scaled && biggest > 0.0 && biggest.is_finite() { biggest.log2().round().exp2() } else { 1.0 };
    solve_factored(problem, None, a, j, top, bottom, what, scale)
}

/// A static step `[A Jᵀ; J 0]·[x; μ] = [top; bottom]` on the sparse
/// factorization of the augmented Lagrangian
/// `[A + ρ·JᵀJ  Jᵀ; J  0]·[x; μ] = [top + ρ·Jᵀ·bottom; bottom]`, which has
/// the same solution. A part held by a joint has no stiffness of its own
/// along the joint (`A`'s body block is singular there, and the plain
/// factorization's body pivots fail); `ρ` as large as `A`'s diagonal makes
/// the block definite wherever `A` is along the joints. Refined against the
/// augmented matrix as it is, unsymmetric. `None` where the block is not
/// definite (a direction nothing holds, an unstable pose) or the refinement
/// stalls.
fn augmented_step(
    n: usize,
    a: &[(usize, usize, f64)],
    j: &SparseRows,
    top: &[f64],
    bottom: &[f64],
) -> Option<SaddleSolution> {
    let rho = a
        .iter()
        .filter(|&&(r, c, _)| r == c)
        .fold(0.0_f64, |m, &(_, _, v)| m.max(v.abs()));
    if !(rho > 0.0 && rho.is_finite()) {
        return None;
    }
    let mut augmented = a.to_vec();
    let mut top = top.to_vec();
    for (row, b) in j.rows.iter().zip(bottom) {
        for &(r, u) in row {
            top[r] += rho * u * b;
            augmented.extend(row.iter().map(|&(c, v)| (r, c, rho * u * v)));
        }
    }
    let factor = SaddleFactor::definite(n, &augmented, j)?;
    let (x, mu) = factor.solve_against(&top, bottom, |x| saddle_mul(n, &augmented, j, x))?;
    let redundant = factor.redundant().to_vec();
    Some(SaddleSolution { x, mu, redundant })
}

/// [`solve_saddle`] with the sparse factorization of `[A Jᵀ; J 0]` given
/// (`None`: it declined), for several right sides of one matrix. The dense
/// fallback scales the constraint block by `constraint_scale` (a power of
/// two; see [`solve_static_saddle`]), 1 for none.
#[allow(clippy::too_many_arguments)]
fn solve_factored(
    problem: &Problem,
    factor: Option<&SaddleFactor>,
    a: &[(usize, usize, f64)],
    j: &SparseRows,
    top: &[f64],
    bottom: &[f64],
    what: &str,
    constraint_scale: f64,
) -> Result<SaddleSolution, MbdError> {
    if let Some(factor) = factor {
        if let Some((x, mu)) = factor.solve(top, bottom) {
            return Ok(SaddleSolution {
                x,
                mu,
                redundant: factor.redundant().to_vec(),
            });
        }
    }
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

/// The forward-dynamics solve: per-slot accelerations, the multipliers and
/// the redundant rows.
pub(crate) struct Accelerations {
    pub(crate) acc: Vec<Twist>,
    pub(crate) lambda: Vec<f64>,
    /// Redundant constraint rows (ascending).
    pub(crate) redundant: Vec<usize>,
}

/// The instantaneous forward-dynamics solve at a consistent pose and
/// velocity (slot-indexed): acceleration and multipliers.
pub(crate) fn accelerations(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
) -> Result<Accelerations, MbdError> {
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
        solve_factored(problem, factor.as_ref(), &mass, &j, &top, &bottom, "forward dynamics", 1.0)
    };
    let done = |solution: SaddleSolution| Accelerations {
        acc: problem.twists(&solution.x),
        lambda: solution.mu,
        redundant: solution.redundant,
    };
    // Load-dependent friction makes `Q` depend on the multipliers: the
    // saddle point is then the fixed point of `λ ↦ solve(Q(λ))`, reached
    // by repeating the solve (the map contracts with the friction
    // coefficient times its arm, so a handful of solves suffice at
    // physical parameters).
    if !reads_reactions(problem.sys) {
        return Ok(done(solve(Loads::NONE)?));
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
            return Ok(done(solution));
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
        acceleration: state.by_body(solved.acc),
        multipliers: problem.rows.iter().copied().zip(solved.lambda).collect(),
        redundant: problem.refs(&solved.redundant),
        state: state.clone(),
    })
}

impl DynamicFrame {
    /// The joint friction at this instant, in force-element id order
    /// (empty without friction elements): the load each element applies,
    /// the friction load it read from the reactions, and the slip it saw.
    /// The friction is already part of this frame's accelerations and
    /// multipliers — this reports it the way the commercial tools plot a
    /// joint's friction force and torque.
    pub fn friction(&self, sys: &System) -> Result<Vec<FrictionLoad>, MbdError> {
        check_state(sys, &self.state)?;
        let problem = Problem::new(sys, self.time, &self.state.angles);
        let vel = slot_twists(sys, &self.velocity);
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
        check_state(sys, &self.state)?;
        let problem = Problem::new(sys, self.time, &self.state.angles);
        let vel = slot_twists(sys, &self.velocity);
        contact_report(&problem, &self.state.params, &vel)
    }

    /// The joint limit loads at this instant, in force-element id order
    /// (empty without joint limits; elements on suppressed joints left
    /// out): coordinate, overshoot past a stop and the stop's effort.
    pub fn limits(&self, sys: &System) -> Result<Vec<LimitLoad>, MbdError> {
        check_state(sys, &self.state)?;
        let problem = Problem::new(sys, self.time, &self.state.angles);
        let vel = slot_twists(sys, &self.velocity);
        Ok(crate::limit::report(&problem, &self.state.params, &vel))
    }
}

impl StaticEquilibrium {
    /// The contact loads holding the equilibrium, as
    /// [`DynamicFrame::contacts`] reports them (at rest: no damping, no
    /// slip).
    pub fn contacts(&self, sys: &System) -> Result<Vec<ContactLoad>, MbdError> {
        check_state(sys, &self.state)?;
        let problem = Problem::new(sys, self.time, &self.state.angles);
        let rest = vec![Twist::default(); problem.n_bodies()];
        contact_report(&problem, &self.state.params, &rest)
    }

    /// The joint limit loads holding the equilibrium, as
    /// [`DynamicFrame::limits`] reports them (at rest: no damping).
    pub fn limits(&self, sys: &System) -> Result<Vec<LimitLoad>, MbdError> {
        check_state(sys, &self.state)?;
        let problem = Problem::new(sys, self.time, &self.state.angles);
        let rest = vec![Twist::default(); problem.n_bodies()];
        Ok(crate::limit::report(&problem, &self.state.params, &rest))
    }
}

/// The dynamic initial condition at `time`: the position IC from the
/// authored poses, the authored body velocities projected onto the
/// constraints ([`velocity_ic`]), and the forward-dynamics accelerations
/// and multipliers there.
pub fn dynamic_ic(sys: &System, time: f64) -> Result<DynamicFrame, MbdError> {
    let state = position_ic(sys, time)?;
    let authored: BTreeMap<BodyId, Twist> = sys
        .bodies
        .iter()
        .map(|(id, b)| {
            (
                *id,
                Twist {
                    linear: b.velocity,
                    angular: b.angular_velocity,
                },
            )
        })
        .collect();
    let velocity = velocity_ic(sys, time, &state, &authored)?;
    forward_dynamics(sys, time, &state, &velocity)
}

/// `Q − Jᵀλ` at rest (the static force imbalance), with the Jacobian (its
/// exact zeros dropped).
fn static_imbalance(
    problem: &Problem,
    params: &[f64],
    lambda: &[f64],
    anchor: &[f64],
) -> Result<(Vec<f64>, SparseRows), MbdError> {
    let rest = vec![Twist::default(); problem.n_bodies()];
    let jacobian = problem.jacobian_sparse(params);
    let mut f = flatten(
        problem,
        &applied_forces(problem, params, &rest, Loads::static_at(lambda, &jacobian, anchor))?,
    );
    let jacobian = jacobian.without_zeros();
    for (row, l) in jacobian.rows.iter().zip(lambda) {
        for &(c, v) in row {
            f[c] -= v * l;
        }
    }
    Ok((f, jacobian))
}

/// The minimum-norm multipliers balancing the applied loads at rest at
/// `params`: `Jᵀλ = Q` in the least-squares sense, `j` the Jacobian there.
pub(crate) fn min_norm_multipliers(
    problem: &Problem,
    params: &[f64],
    j: &[Vec<f64>],
    loads: Loads,
) -> Result<Vec<f64>, MbdError> {
    let rest = vec![Twist::default(); problem.n_bodies()];
    let q = flatten(problem, &applied_forces(problem, params, &rest, loads)?);
    Ok(RowFactor::new(&transpose(j, problem.n_cols), problem.rows.len())
        .solve(&q)
        .0)
}

/// The rows of `J` other than its dependent ones, factored with the mass
/// matrix, `[M Jᵢᵀ; Jᵢ 0]`. Their multipliers for a load `Q` are those the
/// joints carry when the system is released at rest, `M·a + Jᵢᵀλ = Q`,
/// `Jᵢ·a = 0`: the least squares of the balance `Jᵢᵀλ = Q` in the
/// kinetic-energy metric. That metric is the same in every unit, and it
/// weighs a coordinate the joints hold only weakly by its inertia. A
/// least squares that scales each coordinate's equation to unit weight
/// would instead let a slide axis a hair off its line pin the multipliers
/// at the load's residual over the hair.
pub(crate) struct IndependentRows {
    factor: SaddleFactor,
    /// The rows of `J` kept (ascending).
    rows: Vec<usize>,
    /// The rows of `J` in all.
    m: usize,
}

impl IndependentRows {
    /// `None` when the factorization declines or still finds a row of
    /// `J` without `dependent` redundant (ascending).
    pub(crate) fn new(mass: &[(usize, usize, f64)], j: &SparseRows, dependent: &[usize]) -> Option<Self> {
        let rows: Vec<usize> = (0..j.len()).filter(|k| dependent.binary_search(k).is_err()).collect();
        let kept = SparseRows {
            n_cols: j.n_cols,
            rows: rows.iter().map(|&k| j.rows[k].clone()).collect(),
        };
        let factor = SaddleFactor::new(j.n_cols, mass, &kept).filter(|f| f.redundant().is_empty())?;
        Some(Self { factor, rows, m: j.len() })
    }

    /// The multipliers of every row of `J` (the dependent ones at zero)
    /// for the load `q` released at rest.
    pub(crate) fn multipliers(&self, q: &[f64]) -> Option<Vec<f64>> {
        let (_, mu) = self.factor.solve(q, &vec![0.0; self.rows.len()])?;
        let mut lambda = vec![0.0; self.m];
        for (&k, l) in self.rows.iter().zip(mu) {
            lambda[k] = l;
        }
        Some(lambda)
    }

    /// The null space of `Jᵀ`, one vector per dependent row `k`:
    /// `e_k − x_k`, `x_k` the multipliers of the kept rows that carry row
    /// `k`'s own load `J_kᵀ`.
    pub(crate) fn null_space(&self, j: &SparseRows, dependent: &[usize]) -> Option<Vec<Vec<f64>>> {
        dependent
            .iter()
            .map(|&k| {
                let mut load = vec![0.0; j.n_cols];
                for &(c, v) in &j.rows[k] {
                    load[c] = v;
                }
                let mut v: Vec<f64> = self.multipliers(&load)?.iter().map(|x| -x).collect();
                v[k] += 1.0;
                Some(v)
            })
            .collect()
    }
}

/// `lambda` without its part along the span of `null`: of the multipliers
/// with the same `Jᵀλ` (`null` spanning the null space of `Jᵀ`), the one
/// of least norm.
pub(crate) fn least_norm(lambda: &mut [f64], null: &[Vec<f64>]) {
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(null.len());
    for v in null {
        let mut w = v.clone();
        // Twice, for the orthogonality rounding leaves after one pass.
        for _ in 0..2 {
            for e in &basis {
                let along = dot(&w, e);
                w.iter_mut().zip(e).for_each(|(a, b)| *a -= along * b);
            }
        }
        let norm = dot(&w, &w).sqrt();
        if norm > 1.0e-12 * dot(v, v).sqrt() {
            basis.push(w.iter().map(|a| a / norm).collect());
        }
    }
    for e in &basis {
        let along = dot(lambda, e);
        lambda.iter_mut().zip(e).for_each(|(a, b)| *a -= along * b);
    }
}

/// The multipliers a static equilibrium reports, and the redundant rows of
/// `j` there: the multipliers the joints carry when the system is released
/// at rest ([`IndependentRows`]), which at the equilibrium balance the
/// loads. Where some rows are redundant (the dense rank-revealing QR names
/// them, as [`StaticEquilibrium::redundant`] reports them), the multipliers
/// of the others, split among all at least norm along the null space of
/// `Jᵀ`. All on `J` without its rounding ([`SparseRows::without_noise`]).
/// Where the mass matrix leaves the factorization singular (a free
/// direction with no inertia), the dense minimum-norm solve
/// ([`min_norm_multipliers`]).
pub(crate) fn static_multipliers(
    problem: &Problem,
    params: &[f64],
    j: &SparseRows,
    loads: Loads,
) -> Result<(Vec<f64>, Vec<usize>), MbdError> {
    let j = &j.clone().without_noise();
    let n = problem.n_cols;
    let rest = vec![Twist::default(); problem.n_bodies()];
    let q = flatten(problem, &applied_forces(problem, params, &rest, loads)?);
    let mass = mass_triplets(problem, &inertias(problem.sys, params));
    if let Some(lambda) = IndependentRows::new(&mass, j, &[]).and_then(|f| f.multipliers(&q)) {
        return Ok((lambda, Vec::new()));
    }
    let dense = j.to_dense();
    let dependent = RowFactor::new(&dense, n).dependent_sorted();
    let split = IndependentRows::new(&mass, j, &dependent).and_then(|f| {
        let mut lambda = f.multipliers(&q)?;
        least_norm(&mut lambda, &f.null_space(j, &dependent)?);
        Some(lambda)
    });
    let lambda = match split {
        Some(lambda) => lambda,
        None => min_norm_multipliers(problem, params, &dense, loads)?,
    };
    Ok((lambda, dependent))
}

/// Static equilibrium at `time` (drivers held at their values): the pose at
/// which the applied loads balance the constraint reactions, `Q(q) = Jᵀλ`,
/// `Φ(q, t) = 0`, with velocities zero (dampers carry nothing). Equivalent
/// to Adams static / Creo static analysis; the driver multipliers are the
/// holding efforts (Inventor "unknown force").
///
/// Newton iteration from the position IC (from `seed`, or the authored
/// poses) on the tangent stiffness by central differences, with a
/// backtracking line search. Like the commercial solvers it finds the
/// equilibrium nearest the start, stable or not. The work is sparse, as a
/// dynamic step's is: the stiffness is differenced a colour group of bodies
/// at a time, and the step solved on a sparse factorization (of the
/// augmented Lagrangian `[K + ρ·JᵀJ  Jᵀ; J  0]`, as a jointed part has no
/// stiffness of its own along its joint), so a solve grows with the number
/// of bodies, not its cube.
///
/// Where Newton stalls it settles instead, in the manner of Adams' static
/// `STABILITY` and dynamic settling. This happens when the tangent
/// stiffness is singular, as for a part hanging clear of the contact that
/// will hold it, or when no step along Newton's direction lowers the force
/// imbalance, as when it overshoots into a stiff contact. Each settling
/// step solves `(K + M/h)·Δ = F`:
/// - A part that nothing yet resists moves as under its loads for a while
///   `√h`.
/// - `h` grows fourfold after every step kept, so a gap of any width is
///   crossed in a few steps and the iteration turns back into Newton's once
///   the stiffness takes over.
/// - A step that makes the imbalance a hundredfold worse is refused and
///   tried again shorter.
///
/// No step, Newton's or settling's, carries a contact point more than
/// 1e-9 m past first touch. Both are solved without the stiffness of
/// contacts that are still open, so a part dropped from far above, or a
/// follower pressed toward its cam by a spring, would otherwise pass
/// through a thin cam or plate.
///
/// A load along a direction nothing resists, ever, is still
/// [`codes::DYNAMICS_SINGULAR`]; no convergence is
/// [`codes::STATIC_NOT_CONVERGED`].
pub fn static_equilibrium(
    sys: &System,
    time: f64,
    seed: Option<&KinematicState>,
) -> Result<StaticEquilibrium, MbdError> {
    let mut state = match seed {
        Some(seed) => position_ic_from(sys, time, seed)?,
        None => position_ic(sys, time)?,
    };
    let mut problem = Problem::new(sys, time, &state.angles);
    let n = problem.n_cols;
    let m = problem.rows.len();
    // The pose friction measures its stiction displacement from: where the
    // mechanism stood when the solve started.
    let anchor = state.params.clone();
    let mut params = state.params.clone();
    let mut lambda = vec![0.0; m];
    let mut phi = vec![0.0; m];
    if reads_reactions(sys) {
        // Load-dependent friction has to read a reaction before it can
        // apply anything, and a zero one would leave the direction it
        // resists with no stiffness at all. The multipliers the joints
        // carry released at rest from the start pose are that first
        // estimate.
        let j = problem.jacobian_sparse(&params);
        lambda = static_multipliers(&problem, &params, &j, Loads::static_at(&lambda, &j, &anchor))?.0;
    }
    let (f0, _) = static_imbalance(&problem, &params, &lambda, &anchor)?;
    let load_scale = inf_norm(&f0).max(1.0);
    let merit = |f: &[f64], phi: &[f64]| {
        let a = f.iter().map(|v| v * v).sum::<f64>() / (load_scale * load_scale);
        a + phi.iter().map(|v| v * v).sum::<f64>()
    };
    // Once Newton stalls: the settling step's `h` (see above), the settling
    // steps taken, and the singular-stiffness error Newton stalled on.
    let mut settling: Option<f64> = None;
    let mut settled = 0;
    let mut stalled: Option<MbdError> = None;
    // The finest imbalance the last stiffness lets the pose resolve.
    let mut resolution = 0.0;
    // The bodies the stiffness is differenced together (the problem is
    // rebuilt each iteration, but its coupling is the same).
    let coloring = Coloring::new(&problem);
    for iteration in 0..STATIC_MAX_ITER {
        let (f, jacobian) = static_imbalance(&problem, &params, &lambda, &anchor)?;
        problem.constraint_residuals(&params, &mut phi);
        let force_tol = (STATIC_FORCE_TOL * load_scale).max(resolution);
        if inf_norm(&f) <= force_tol && inf_norm(&phi) <= STATIC_CONSTRAINT_TOL {
            state.params = params;
            state.normalize_quaternions();
            state.angles = problem.track_angles(&state.params);
            // Report the minimum-norm multipliers at the converged pose.
            let converged = problem.jacobian_sparse(&state.params);
            let (lambda, redundant) = static_multipliers(
                &problem,
                &state.params,
                &jacobian,
                Loads::static_at(&lambda, &converged, &anchor),
            )?;
            let rest = vec![Twist::default(); problem.n_bodies()];
            let friction = friction_report(
                &problem,
                &state.params,
                &rest,
                Loads::static_at(&lambda, &converged, &anchor),
            );
            return Ok(StaticEquilibrium {
                time,
                multipliers: problem.rows.iter().copied().zip(lambda).collect(),
                redundant: problem.refs(&redundant),
                iterations: iteration,
                friction,
                state,
            });
        }
        // Tangent stiffness K = −∂(Q − Jᵀλ)/∂q by central differences of
        // step `h`, a colour group of bodies at a time ([`Coloring`]): every
        // row sees one perturbed column, so the entries are those of the
        // differences column by column. As triplets, by row.
        let stiffness = |h: f64| -> Result<Triplets, MbdError> {
            let mut k = Vec::new();
            for group in &coloring.groups {
                for dir in 0..BODY_TWIST {
                    let shifted = |sign: f64| -> Result<Vec<f64>, MbdError> {
                        let mut delta = vec![0.0; n];
                        for &t in group {
                            delta[problem.col_of[t].expect("free slot") + dir] = sign * h;
                        }
                        Ok(static_imbalance(&problem, &problem.retract(&params, &delta), &lambda, &anchor)?.0)
                    };
                    let (fp, fm) = (shifted(1.0)?, shifted(-1.0)?);
                    for &t in group {
                        let c = problem.col_of[t].expect("free slot") + dir;
                        for &s in &coloring.neighbors[t] {
                            let Some(rb) = problem.col_of[s] else { continue };
                            for r in rb..rb + BODY_TWIST {
                                let v = -(fp[r] - fm[r]) / (2.0 * h);
                                if v != 0.0 {
                                    k.push((r, c, v));
                                }
                            }
                        }
                    }
                }
            }
            k.sort_unstable_by_key(|&(r, c, _)| (r, c));
            Ok(k)
        };
        let mut k = stiffness(if settling.is_some() { KINK_STEP } else { STIFFNESS_STEP })?;
        resolution = force_resolution(&problem, &params, &k);
        let neg_phi: Vec<f64> = phi.iter().map(|v| -v).collect();
        let current = merit(&f, &phi);
        // A step tried: the pose, multipliers and merit it leads to.
        let trial = |step: &[f64], dl: &[f64], scale: f64| -> Result<(Vec<f64>, Vec<f64>, f64), MbdError> {
            let trial_step: Vec<f64> = step.iter().map(|v| v * scale).collect();
            let pose = problem.retract(&params, &trial_step);
            let trial_lambda: Vec<f64> = lambda.iter().zip(dl).map(|(l, d)| l + scale * d).collect();
            let (tf, _) = static_imbalance(&problem, &pose, &trial_lambda, &anchor)?;
            let mut tphi = vec![0.0; m];
            problem.constraint_residuals(&pose, &mut tphi);
            Ok((pose, trial_lambda, merit(&tf, &tphi)))
        };
        let mut next = None;
        // Newton, with a backtracking line search; where it finds no step,
        // once more on the stiffness differenced finely, solved with its
        // constraints scaled to it (`solve_static_saddle`). While settling,
        // the fine one alone: once what settles has come to rest on
        // something, Newton's step is good again, and settling stops.
        let attempts: &[bool] = if settling.is_some() { &[true] } else { &[false, true] };
        for &fine in attempts {
            if fine && settling.is_none() {
                k = stiffness(KINK_STEP)?;
            }
            match solve_static_saddle(&problem, &k, &jacobian, &f, &neg_phi, "static equilibrium", fine) {
                Ok(solution) => {
                    let (step, dl, reach) = limit_step(&problem, &params, solution)?;
                    let mut scale = 1.0;
                    for _ in 0..12 {
                        let (pose, l, value) = trial(&step, &dl, scale)?;
                        if value < current * (1.0 - 2.0 * SUFFICIENT_FALL * scale * reach) {
                            next = Some((pose, l));
                            break;
                        }
                        scale *= 0.5;
                    }
                }
                Err(e) => stalled = Some(e),
            }
            if next.is_some() {
                settling = None;
                break;
            }
        }
        if next.is_none() {
            match settling {
                None => {
                    // Settle from here: the first step travels SETTLE_FIRST
                    // at the acceleration the imbalance gives.
                    let mass = mass_triplets(&problem, &inertias(sys, &params));
                    let zero = vec![0.0; m];
                    let drift = solve_saddle(&problem, &mass, &jacobian, &f, &zero, "static settling")
                        .map(|a| inf_norm(&a.x))
                        .unwrap_or(0.0);
                    settling = Some(if drift > 0.0 { SETTLE_FIRST / drift } else { SETTLE_FIRST * SETTLE_FIRST });
                    continue;
                }
                Some(h) => {
                    settled += 1;
                    if settled > SETTLE_MAX_ITER {
                        break;
                    }
                    let mass = mass_triplets(&problem, &inertias(sys, &params));
                    let mut h = h;
                    for _ in 0..SETTLE_RETRIES {
                        let mut regularized: BTreeMap<(usize, usize), f64> =
                            k.iter().map(|&(r, c, v)| ((r, c), v)).collect();
                        for &(r, c, v) in &mass {
                            *regularized.entry((r, c)).or_insert(0.0) += v / h;
                        }
                        let regularized: Triplets = regularized
                            .into_iter()
                            .filter(|&(_, v)| v != 0.0)
                            .map(|((r, c), v)| (r, c, v))
                            .collect();
                        let solved = solve_static_saddle(
                            &problem,
                            &regularized,
                            &jacobian,
                            &f,
                            &neg_phi,
                            "static settling",
                            true,
                        );
                        if let Ok(solution) = solved {
                            let (step, dl, _) = limit_step(&problem, &params, solution)?;
                            let (pose, l, value) = trial(&step, &dl, 1.0)?;
                            if value <= SETTLE_GROWTH * current {
                                next = Some((pose, l));
                                h *= SETTLE_LONGER;
                                break;
                            }
                        }
                        h /= SETTLE_SHORTER;
                    }
                    settling = Some(h);
                }
            }
        }
        let Some((pose, l)) = next else {
            break;
        };
        params = pose;
        lambda = l;
        // Re-anchor the angle unwrapping on the new pose, so a joint spring
        // may wind past half a turn on the way.
        let refs = problem.track_angles(&params);
        problem = Problem::new(sys, time, &refs);
    }
    if let Some(e) = stalled {
        // Newton found the stiffness singular and settling found nothing
        // to rest on either: a load nothing resists.
        return Err(e);
    }
    let (f, _) = static_imbalance(&problem, &params, &lambda, &anchor)?;
    problem.constraint_residuals(&params, &mut phi);
    Err(MbdError::new(
        codes::STATIC_NOT_CONVERGED,
        format!(
            "static equilibrium at t = {time} did not converge: force imbalance {:.3e} (load scale {load_scale:.3e}), constraint residual {:.3e}",
            inf_norm(&f),
            inf_norm(&phi)
        ),
        "seed closer to the expected equilibrium, or check for a mechanism with no stable rest pose",
    ))
}

/// The imbalance `params` can be balanced to under the stiffness `k`: per
/// column, its largest stiffness times the rounding of its coordinate (the
/// body's position for a translation, a radian for a turn), a few ulps
/// ([`RESOLUTION_ULPS`]).
fn force_resolution(problem: &Problem, params: &[f64], k: &[(usize, usize, f64)]) -> f64 {
    let mut stiffest = vec![0.0_f64; problem.n_cols];
    for &(_, c, v) in k {
        stiffest[c] = stiffest[c].max(v.abs());
    }
    let mut out: f64 = 0.0;
    for (slot, col) in problem.col_of.iter().enumerate() {
        let Some(base) = *col else {
            continue;
        };
        let at = &params[slot * BODY_PARAMS..slot * BODY_PARAMS + 3];
        let reach = at.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for (c, stiff) in stiffest.iter().enumerate().skip(base).take(BODY_TWIST) {
            let size = if c < base + 3 { reach } else { 1.0 };
            out = out.max(RESOLUTION_ULPS * f64::EPSILON * stiff * size);
        }
    }
    out
}

/// A static step from `params` by its saddle solution, scaled down so that
/// no body turns more than [`MAX_STEP_ROTATION`] and no contact point
/// still clear of its contact goes more than [`TOUCH`] past first touch
/// (to first order, as the integrator's contact events do), and the scale
/// (1 when it was not).
fn limit_step(
    problem: &Problem,
    params: &[f64],
    solution: SaddleSolution,
) -> Result<(Vec<f64>, Vec<f64>, f64), MbdError> {
    let (mut step, mut dl) = (solution.x, solution.mu);
    let mut biggest: f64 = 0.0;
    for b in problem.col_of.iter().flatten() {
        biggest = biggest.max(DVec3::new(step[b + 3], step[b + 4], step[b + 5]).length());
    }
    let mut s: f64 = 1.0;
    if biggest > MAX_STEP_ROTATION {
        s = MAX_STEP_ROTATION / biggest;
    }
    // Each contact point still clear of its contact, and how much the
    // whole step closes it.
    for (depth, closing) in crate::contact::watched(problem, params, &problem.twists(&step))? {
        if depth < 0.0 && closing > 0.0 {
            s = s.min((TOUCH - depth) / closing);
        }
    }
    if s < 1.0 {
        step.iter_mut().for_each(|v| *v *= s);
        dl.iter_mut().for_each(|v| *v *= s);
    }
    Ok((step, dl, s))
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
    let rest = vec![Twist::default(); problem.n_bodies()];
    for element in sys.forces.values() {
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
                if sys.joints[joint].suppressed {
                    continue;
                }
                // The tracked (unwrapped) angle for rotation.
                let q = match slot {
                    DriverSlot::Rotation => {
                        state.joint_angle(*joint).unwrap_or_default()
                    }
                    DriverSlot::Translation => {
                        problem.coordinate(params, &rest, *joint, *slot).v
                    }
                };
                let s = q - free_value;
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
                if sys.joints[joint].suppressed {
                    continue;
                }
                // The tracked (unwrapped) angle for rotation, as the spring's.
                let q = match slot {
                    DriverSlot::Rotation => {
                        state.joint_angle(*joint).unwrap_or_default()
                    }
                    DriverSlot::Translation => {
                        problem.coordinate(params, &rest, *joint, *slot).v
                    }
                };
                e.elastic += crate::limit::energy(*lower, *upper, impact, q);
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
