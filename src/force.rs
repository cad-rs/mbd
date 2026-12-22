//! Force elements: what the dynamics integrate besides the joint reactions.
//!
//! The vocabulary mirrors the commercial force libraries (Adams SFORCE /
//! VFORCE / VTORQUE / SPRINGDAMPER, SolidWorks Motion force / spring /
//! damper, Inventor applied forces): fixed springs and dampers, and forces
//! whose magnitude is a [`Function`] — a curve (any [`DriverProfile`]:
//! constant / linear, data points, spline, harmonic, STEP5) of time or of a
//! state measure (a joint coordinate or rate, a marker distance or its
//! rate). Joint end stops are Adams' `BISTOP`
//! ([`ForceElement::JointLimit`]).

use glam::DVec3;
use serde::{Deserialize, Serialize};

use crate::body::MarkerId;
use crate::contact::{ContactFriction, ContactGeometry, Impact};
use crate::driver::{DriverProfile, DriverSlot};
use crate::joint::JointId;

/// Stable force-element identity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct ForceId(pub u64);

/// What a force [`Function`]'s curve is evaluated at.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "of", rename_all = "snake_case")]
pub enum Argument {
    /// Simulation time (s).
    Time,
    /// A joint coordinate (rad, unwrapped across turns / m).
    JointCoordinate { joint: JointId, slot: DriverSlot },
    /// The rate of a joint coordinate (rad/s / m/s).
    JointRate { joint: JointId, slot: DriverSlot },
    /// The distance between two markers' origins (m).
    Distance {
        marker1: MarkerId,
        marker2: MarkerId,
    },
    /// The rate of that distance (m/s; positive when separating).
    DistanceRate {
        marker1: MarkerId,
        marker2: MarkerId,
    },
    /// Marker 1's origin relative to marker 2's, along marker 2's `axis`
    /// (m): Adams `DX`, `DY`, `DZ` (I, J, J).
    Displacement {
        marker1: MarkerId,
        marker2: MarkerId,
        axis: MarkerAxis,
    },
    /// The velocity of marker 1's origin relative to marker 2's, along
    /// marker 2's `axis` (m/s): Adams `VX`, `VY`, `VZ` (I, J, J), the
    /// time derivative taken in the ground frame. Where marker 2 turns it
    /// is not the rate of the displacement along its axis, which turns too.
    Velocity {
        marker1: MarkerId,
        marker2: MarkerId,
        axis: MarkerAxis,
    },
    /// How far marker 1's frame is turned from marker 2's about marker 2's
    /// `axis` (rad, in (−π, π]): about Z the angle of marker 1's X axis
    /// projected on marker 2's XY plane, from marker 2's X; about X, marker
    /// 1's Y from marker 2's Y; about Y, marker 1's Z from marker 2's Z
    /// (Adams `AZ`, `AX`, `AY`). A turn about that axis alone is
    /// measured exactly.
    Angle {
        marker1: MarkerId,
        marker2: MarkerId,
        axis: MarkerAxis,
    },
    /// Marker 1's angular velocity relative to marker 2's, along marker 2's
    /// `axis` (rad/s): Adams `WX`, `WY`, `WZ` (I, J, J).
    AngularVelocity {
        marker1: MarkerId,
        marker2: MarkerId,
        axis: MarkerAxis,
    },
}

/// An axis of a marker's frame.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MarkerAxis {
    X,
    Y,
    Z,
}

/// A scalar function: `curve(argument)`. The curve is read as a plain
/// function of its argument — `Constant { start, rate }` is the affine
/// `start + rate·x`, `Keyframes` / `Spline` are data-point curves,
/// `Harmonic` and `Step5` the usual time functions.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Function {
    pub argument: Argument,
    pub curve: DriverProfile,
}

impl Function {
    /// A constant value.
    pub fn constant(value: f64) -> Self {
        Self::linear(Argument::Time, value, 0.0)
    }

    /// `offset + slope·argument`.
    pub fn linear(argument: Argument, offset: f64, slope: f64) -> Self {
        Self {
            argument,
            curve: DriverProfile::Constant {
                start: offset,
                rate: slope,
            },
        }
    }

    /// A curve of time.
    pub fn of_time(curve: DriverProfile) -> Self {
        Self {
            argument: Argument::Time,
            curve,
        }
    }

    /// The curve's value at argument value `x`.
    pub fn at(&self, x: f64) -> f64 {
        self.curve.sample(x).value
    }

    fn markers(&self) -> Vec<MarkerId> {
        self.argument.markers()
    }

    fn joint(&self) -> Option<(JointId, DriverSlot)> {
        self.argument.joint()
    }
}

impl Argument {
    /// The markers the argument measures (for validation).
    pub(crate) fn markers(&self) -> Vec<MarkerId> {
        match *self {
            Argument::Distance { marker1, marker2 }
            | Argument::DistanceRate { marker1, marker2 }
            | Argument::Displacement { marker1, marker2, .. }
            | Argument::Velocity { marker1, marker2, .. }
            | Argument::Angle { marker1, marker2, .. }
            | Argument::AngularVelocity { marker1, marker2, .. } => {
                vec![marker1, marker2]
            }
            _ => Vec::new(),
        }
    }

    /// The joint coordinate the argument measures, if any.
    pub(crate) fn joint(&self) -> Option<(JointId, DriverSlot)> {
        match *self {
            Argument::JointCoordinate { joint, slot } | Argument::JointRate { joint, slot } => {
                Some((joint, slot))
            }
            _ => None,
        }
    }
}

/// A force element acting on the system.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ForceElement {
    /// A linear spring-damper between two markers, along the
    /// marker-to-marker line: tension `k·(l − l₀) + c·l̇ − preload`
    /// (positive tension pulls the markers together; a positive preload
    /// pushes them apart at the free length — the Adams `SPRINGDAMPER`
    /// convention).
    SpringDamper {
        id: ForceId,
        name: String,
        marker1: MarkerId,
        marker2: MarkerId,
        /// Stiffness (N/m).
        stiffness: f64,
        /// Damping (N·s/m).
        damping: f64,
        /// Free length (m).
        free_length: f64,
        /// Force at the free length, pushing apart (N).
        #[serde(default, skip_serializing_if = "is_zero")]
        preload: f64,
    },
    /// A constant force applied at a marker, in the inertial frame (N).
    AppliedForce {
        id: ForceId,
        name: String,
        marker: MarkerId,
        force: DVec3,
    },
    /// A constant torque applied to a marker's body, in the inertial frame (N·m).
    AppliedTorque {
        id: ForceId,
        name: String,
        marker: MarkerId,
        torque: DVec3,
    },
    /// An action-only force at a marker's origin (the reaction goes to
    /// ground): `magnitude · direction`, the unit `direction` expressed in
    /// the `reference` marker's frame (`None`: the world frame). A
    /// reference on the loaded body makes a follower force.
    Force {
        id: ForceId,
        name: String,
        marker: MarkerId,
        #[serde(default)]
        reference: Option<MarkerId>,
        direction: DVec3,
        magnitude: Function,
    },
    /// An action-only torque on a marker's body: `magnitude · direction`,
    /// the unit `direction` in the `reference` marker's frame (`None`:
    /// world).
    Torque {
        id: ForceId,
        name: String,
        marker: MarkerId,
        #[serde(default)]
        reference: Option<MarkerId>,
        direction: DVec3,
        magnitude: Function,
    },
    /// An action-reaction force along the line between two markers (Adams
    /// translational `SFORCE`): positive `tension` pulls them together.
    LineForce {
        id: ForceId,
        name: String,
        marker1: MarkerId,
        marker2: MarkerId,
        tension: Function,
    },
    /// A spring-damper on a joint coordinate (Inventor joint spring, the
    /// SolidWorks torsional spring on a hinge): generalized force
    /// `−k·(q − q₀) − c·q̇ + preload` along the coordinate (torque for
    /// rotation, force for translation). Rotation is measured unwrapped
    /// across turns, so the spring winds any number of revolutions.
    JointSpringDamper {
        id: ForceId,
        name: String,
        joint: JointId,
        slot: DriverSlot,
        /// N·m/rad or N/m.
        stiffness: f64,
        /// N·m·s/rad or N·s/m.
        damping: f64,
        /// The coordinate at which the spring is relaxed (rad / m).
        free_value: f64,
        /// Generalized force at the free value, driving the coordinate up.
        #[serde(default, skip_serializing_if = "is_zero")]
        preload: f64,
    },
    /// A generalized force along a joint coordinate, given by a function
    /// (Inventor's joint torque and joint force, SolidWorks Motion's
    /// action-and-reaction torque, Adams' rotational or translational
    /// `SFORCE` across a joint, Creo's force motor). `effort` drives the
    /// coordinate up: a torque for rotation (N·m), a force for translation
    /// (N). It loads the joint's two bodies equal and opposite, so a motor
    /// on a moving frame turns the frame back.
    ///
    /// A function of the joint's own rate is a motor's torque–speed curve:
    /// `Function::linear(JointRate { .. }, stall, −stall / no_load_speed)`
    /// for a DC motor. A function of time is a load history.
    JointEffort {
        id: ForceId,
        name: String,
        joint: JointId,
        slot: DriverSlot,
        effort: Function,
    },
    /// End stops on a joint coordinate (Adams `BISTOP`; the joint limits
    /// of Inventor, SolidWorks Motion and RecurDyn). Between `lower` and
    /// `upper` the joint is free. Past either end, the overshoot `d` meets
    /// the [`Impact`] law `max(0, k·dᵉ + c·ḋ·STEP(d, 0, 0, d_damp, 1))`
    /// as a generalized force along the coordinate that pushes it back: a
    /// torque for rotation, a force for translation. `impact` takes the
    /// coordinate's units: N·m/radᵉ, N·m·s/rad and rad for a rotation, and
    /// a contact's for a translation. Rotation is measured unwrapped across
    /// turns, so a stop may lie beyond ±π. Either end may be left open.
    ///
    /// A force element, not a constraint: the stop is as stiff as `impact`
    /// says. A kinematic range is a placement constraint, which belongs to
    /// `gcs` (ROADMAP §1). With error control the integrator puts
    /// first touch and release on step boundaries, as for contact.
    JointLimit {
        id: ForceId,
        name: String,
        joint: JointId,
        slot: DriverSlot,
        /// The lower stop (rad / m); `None` leaves that end open.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        lower: Option<f64>,
        /// The upper stop (rad / m); `None` leaves that end open.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        upper: Option<f64>,
        impact: Impact,
    },
    /// Adams-style joint friction on a revolute, prismatic, cylindrical or
    /// spherical joint: the friction load is `μ(slip) · N`, with `N` the
    /// *friction load* the joint's own reaction produces on its bearing
    /// surfaces (M5-1 — the SolidWorks Motion / Inventor joint-friction
    /// tier). `N` is in the joint's generalized units (N·m for a rotation,
    /// N for a translation):
    ///
    /// - **revolute**: `pin_radius·F_radial + thrust_arm·F_axial +
    ///   2·pin_radius·M_bending/bending_arm + preload` (N·m);
    /// - **prismatic**: `F_transverse + 2·M_bending/bending_arm +
    ///   M_axial/pin_radius + preload` (N);
    /// - **cylindrical**: the normal load `F_transverse +
    ///   2·M_bending/bending_arm` with the preload, shared between the
    ///   sliding and turning directions by the slip direction at the pin
    ///   surface (one friction cone, not two independent ones);
    /// - **spherical**: `pin_radius·|F| + preload` (N·m), opposing the
    ///   relative angular velocity.
    ///
    /// `F_radial` / `F_transverse` is the reaction force perpendicular to
    /// the joint axis, `F_axial` the force along it, `M_bending` the
    /// reaction moment perpendicular to the axis and `M_axial` the moment
    /// about it, all from the joint's multipliers — so the friction load
    /// follows the bearing load, as in the commercial solvers. **An arm of
    /// zero switches its term off** (Adams' "input forces to friction"
    /// toggles); with every arm zero the friction is the constant
    /// `μ(slip)·preload`, the load-independent Coulomb friction MuJoCo's
    /// `frictionloss` models.
    ///
    /// The coefficient is the regularized Stribeck curve: a smooth ramp
    /// `0 → mu_static` over `stiction_velocity`, the Stribeck fall to
    /// `mu_dynamic` at `friction_velocity`, constant beyond (both
    /// transitions the `STEP` Hermite the drivers use). The slip is the
    /// joint coordinate's rate (rad/s revolute, m/s prismatic), the
    /// relative angular speed (spherical) or the surface slip speed at the
    /// pin (m/s, cylindrical).
    ///
    /// **Rest.** The regularized curve has no force at zero slip, so a
    /// dynamic run cannot stick for ever (the commercial compromise too).
    /// [`crate::static_equilibrium`] instead measures the slip as the
    /// joint's displacement from the pose it started at, saturating at
    /// `max_stiction_deformation` (Adams' maximum stiction deformation) as
    /// the scale of a smooth stiction spring `μ_s·tanh(Δ/Δ_max)·N`: the
    /// friction holds the mechanism within about that displacement
    /// whenever `μ_s·N` can carry the load, which is how a block stays put
    /// on a slope. Unlike the velocity regularization this ramp has
    /// stiffness at zero displacement, which the static Newton needs. `max_stiction_deformation = 0` leaves friction out of static
    /// equilibrium entirely (Adams' "sliding only" effect).
    JointFriction {
        id: ForceId,
        name: String,
        joint: JointId,
        /// Static friction coefficient (the peak of the curve).
        mu_static: f64,
        /// Dynamic (sliding) friction coefficient.
        mu_dynamic: f64,
        /// Slip at which the coefficient reaches `mu_static` (rad/s or
        /// m/s): Adams' stiction transition velocity. Must be positive —
        /// it is the regularization width.
        stiction_velocity: f64,
        /// Slip at and beyond which the coefficient is `mu_dynamic`
        /// (rad/s or m/s): Adams' friction transition velocity. At least
        /// `stiction_velocity`.
        friction_velocity: f64,
        /// Whether the joint's reaction *force* creates friction (Adams'
        /// "input forces to friction" toggles; the moments have their arms
        /// to switch them off, and a guide's transverse force has no arm).
        /// `false` leaves the preload as the only friction load — the
        /// load-independent Coulomb friction, the one MuJoCo's
        /// `frictionloss` also models.
        #[serde(default = "default_true")]
        reaction_force: bool,
        /// Pin radius (revolute / cylindrical), ball radius (spherical),
        /// or the radius at which a prismatic guide reacts the moment
        /// about the sliding axis (m). `0`: no radial-load friction.
        #[serde(default, skip_serializing_if = "is_zero")]
        pin_radius: f64,
        /// The radius of the thrust face that carries the axial load of a
        /// revolute or cylindrical joint (m). `0`: no axial-load friction.
        #[serde(default, skip_serializing_if = "is_zero")]
        thrust_arm: f64,
        /// The separation of the two bearing surfaces that react a
        /// bending moment — the pin-end spacing or the slider overlap (m).
        /// `0`: no bending-moment friction.
        #[serde(default, skip_serializing_if = "is_zero")]
        bending_arm: f64,
        /// The friction load present with no reaction load at all (N·m for
        /// a rotation, N for a translation): an interference fit, a
        /// clamped seal, a preloaded bearing.
        #[serde(default, skip_serializing_if = "is_zero")]
        preload: f64,
        /// How far the joint may creep before the static-equilibrium
        /// stiction saturates at `mu_static` (rad or m). `0`: friction is
        /// ignored by static equilibrium.
        #[serde(default = "default_stiction_deformation")]
        max_stiction_deformation: f64,
    },
    /// Penalty contact between two primitive geometries (M5-2, the Adams
    /// `CONTACT` / `IMPACT` tier): per contact point of penetration `d`
    /// closing at `ḋ`, a normal force
    /// `max(0, k·dᵉ + c·ḋ·STEP(d, 0, 0, d_damp, 1))` pushing `first` along
    /// the contact normal, plus regularized Coulomb friction in the
    /// contact plane. The geometries are placed by their markers;
    /// [`ContactGeometry`] lists the pairs that have a model, and each pair
    /// reports a fixed set of contact points ([`crate::contact`]: a capsule
    /// on a plane rests on its two ends, a box on its eight corners).
    Contact {
        id: ForceId,
        name: String,
        first: ContactGeometry,
        second: ContactGeometry,
        impact: Impact,
        /// Tangential friction; `None` is a frictionless contact.
        #[serde(default)]
        friction: Option<ContactFriction>,
    },
    /// A 6-DOF linear bushing (Adams `BUSHING`) between markers I
    /// (`marker1`) and J: with `d` the displacement of J's origin from I's
    /// and `θ` the rotation vector of J relative to I, both in I's axes,
    /// the force on J is `−K·d − C·ḋ` and the torque `−K_t·θ − C_t·ω_rel`
    /// (diagonal stiffness / damping per I axis; the equal and opposite
    /// load acts on I at the same point). A small-deflection element, as in
    /// the commercial tools: exact for rotation about one I axis.
    Bushing {
        id: ForceId,
        name: String,
        marker1: MarkerId,
        marker2: MarkerId,
        /// N/m per I axis.
        stiffness: DVec3,
        /// N·s/m per I axis.
        damping: DVec3,
        /// N·m/rad per I axis.
        torsion_stiffness: DVec3,
        /// N·m·s/rad per I axis.
        torsion_damping: DVec3,
    },
}

fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

/// The default maximum stiction deformation (rad or m): small enough to
/// read as "it did not move", large enough for the static Newton to find
/// the stiction force.
fn default_stiction_deformation() -> f64 {
    1.0e-4
}

/// The reaction force creates friction unless the document says otherwise.
fn default_true() -> bool {
    true
}

impl ForceElement {
    pub fn id(&self) -> ForceId {
        match self {
            ForceElement::SpringDamper { id, .. }
            | ForceElement::AppliedForce { id, .. }
            | ForceElement::AppliedTorque { id, .. }
            | ForceElement::Force { id, .. }
            | ForceElement::Torque { id, .. }
            | ForceElement::LineForce { id, .. }
            | ForceElement::JointSpringDamper { id, .. }
            | ForceElement::JointEffort { id, .. }
            | ForceElement::JointLimit { id, .. }
            | ForceElement::JointFriction { id, .. }
            | ForceElement::Contact { id, .. }
            | ForceElement::Bushing { id, .. } => *id,
        }
    }

    pub fn name(&self) -> &str {
        match self {
            ForceElement::SpringDamper { name, .. }
            | ForceElement::AppliedForce { name, .. }
            | ForceElement::AppliedTorque { name, .. }
            | ForceElement::Force { name, .. }
            | ForceElement::Torque { name, .. }
            | ForceElement::LineForce { name, .. }
            | ForceElement::JointSpringDamper { name, .. }
            | ForceElement::JointEffort { name, .. }
            | ForceElement::JointLimit { name, .. }
            | ForceElement::JointFriction { name, .. }
            | ForceElement::Contact { name, .. }
            | ForceElement::Bushing { name, .. } => name,
        }
    }

    /// The markers the element attaches to or measures (for validation).
    pub fn markers(&self) -> Vec<MarkerId> {
        match self {
            ForceElement::SpringDamper {
                marker1, marker2, ..
            }
            | ForceElement::Bushing {
                marker1, marker2, ..
            } => vec![*marker1, *marker2],
            ForceElement::JointSpringDamper { .. }
            | ForceElement::JointLimit { .. }
            | ForceElement::JointFriction { .. } => Vec::new(),
            ForceElement::JointEffort { effort, .. } => effort.markers(),
            ForceElement::Contact { first, second, .. } => {
                vec![first.marker(), second.marker()]
            }
            ForceElement::AppliedForce { marker, .. }
            | ForceElement::AppliedTorque { marker, .. } => {
                vec![*marker]
            }
            ForceElement::Force {
                marker,
                reference,
                magnitude,
                ..
            }
            | ForceElement::Torque {
                marker,
                reference,
                magnitude,
                ..
            } => {
                let mut m = vec![*marker];
                m.extend(*reference);
                m.extend(magnitude.markers());
                m
            }
            ForceElement::LineForce {
                marker1,
                marker2,
                tension,
                ..
            } => {
                let mut m = vec![*marker1, *marker2];
                m.extend(tension.markers());
                m
            }
        }
    }

    /// The joint coordinate the element measures, if any (for validation):
    /// a joint spring's or limit's own, or the one its function reads.
    pub fn measured_joint(&self) -> Option<(JointId, DriverSlot)> {
        if let ForceElement::JointSpringDamper { joint, slot, .. } | ForceElement::JointLimit { joint, slot, .. } = self {
            return Some((*joint, *slot));
        }
        self.function().and_then(Function::joint)
    }

    /// The joint coordinate the element pushes along, if any: a joint
    /// spring's, a joint limit's or a joint effort's (for validation and for
    /// the solver's coupling graph). A joint effort may measure another
    /// coordinate than the one it loads ([`Self::measured_joint`]).
    pub fn loaded_joint(&self) -> Option<(JointId, DriverSlot)> {
        match self {
            ForceElement::JointSpringDamper { joint, slot, .. }
            | ForceElement::JointLimit { joint, slot, .. }
            | ForceElement::JointEffort { joint, slot, .. } => Some((*joint, *slot)),
            _ => None,
        }
    }

    /// The contact geometry pair, if this element is a contact (for the
    /// validation gate: not every pair of primitives has a model).
    pub fn contact_pair(&self) -> Option<(&ContactGeometry, &ContactGeometry)> {
        match self {
            ForceElement::Contact { first, second, .. } => Some((first, second)),
            _ => None,
        }
    }

    /// The joint this element loads as a whole, rather than through one
    /// coordinate: the joint [`ForceElement::JointFriction`] reads the
    /// reaction of (for validation and for the solver's coupling graph).
    pub fn friction_joint(&self) -> Option<JointId> {
        match self {
            ForceElement::JointFriction { joint, .. } => Some(*joint),
            _ => None,
        }
    }

    /// Whether this element's load may depend on the constraint
    /// multipliers — joint friction that reads the reaction force or a
    /// moment. Such a system's equations of motion are `Q(q, q̇, λ)`,
    /// which the solvers iterate on; the answer is deliberately
    /// conservative (a revolute with no arms at all reads nothing, and an
    /// extra solve finds that out).
    pub(crate) fn reads_reactions(&self) -> bool {
        match self {
            ForceElement::JointFriction {
                reaction_force,
                pin_radius,
                thrust_arm,
                bending_arm,
                ..
            } => {
                *reaction_force
                    || *pin_radius != 0.0
                    || *thrust_arm != 0.0
                    || *bending_arm != 0.0
            }
            _ => false,
        }
    }

    fn function(&self) -> Option<&Function> {
        match self {
            ForceElement::Force { magnitude, .. } | ForceElement::Torque { magnitude, .. } => {
                Some(magnitude)
            }
            ForceElement::LineForce { tension, .. } => Some(tension),
            ForceElement::JointEffort { effort, .. } => Some(effort),
            _ => None,
        }
    }

    /// Whether the element's numbers are usable (finite parameters, a
    /// non-zero direction, a valid curve); `Err` carries the reason.
    pub fn check(&self) -> Result<(), &'static str> {
        match self {
            ForceElement::SpringDamper {
                stiffness,
                damping,
                free_length,
                preload,
                ..
            } => {
                if ![*stiffness, *damping, *free_length, *preload]
                    .iter()
                    .all(|v| v.is_finite())
                {
                    return Err("non-finite spring-damper parameters");
                }
            }
            ForceElement::AppliedForce { force: v, .. }
            | ForceElement::AppliedTorque { torque: v, .. } => {
                if !v.is_finite() {
                    return Err("non-finite applied load");
                }
            }
            ForceElement::Force { direction, .. } | ForceElement::Torque { direction, .. } => {
                if !direction.is_finite() || direction.length() < 1e-12 {
                    return Err("the direction must be a finite non-zero vector");
                }
            }
            ForceElement::LineForce { .. } | ForceElement::JointEffort { .. } => {}
            ForceElement::JointSpringDamper {
                stiffness,
                damping,
                free_value,
                preload,
                ..
            } => {
                if ![*stiffness, *damping, *free_value, *preload]
                    .iter()
                    .all(|v| v.is_finite())
                {
                    return Err("non-finite joint spring-damper parameters");
                }
            }
            ForceElement::JointLimit {
                lower,
                upper,
                impact,
                ..
            } => {
                if lower.is_none() && upper.is_none() {
                    return Err("a joint limit needs a lower or an upper stop");
                }
                if lower.iter().chain(upper.iter()).any(|v| !v.is_finite()) {
                    return Err("non-finite joint limit stops");
                }
                if let (Some(l), Some(u)) = (lower, upper) {
                    if l >= u {
                        return Err("a joint limit's lower stop must lie below its upper stop");
                    }
                }
                impact.check()?;
            }
            ForceElement::JointFriction {
                mu_static,
                mu_dynamic,
                stiction_velocity,
                friction_velocity,
                pin_radius,
                thrust_arm,
                bending_arm,
                preload,
                max_stiction_deformation,
                ..
            } => {
                if ![
                    *mu_static,
                    *mu_dynamic,
                    *stiction_velocity,
                    *friction_velocity,
                    *pin_radius,
                    *thrust_arm,
                    *bending_arm,
                    *preload,
                    *max_stiction_deformation,
                ]
                .iter()
                .all(|v| v.is_finite())
                {
                    return Err("non-finite joint friction parameters");
                }
                crate::friction::check_curve(
                    *mu_static,
                    *mu_dynamic,
                    *stiction_velocity,
                    *friction_velocity,
                )?;
                if [
                    *pin_radius,
                    *thrust_arm,
                    *bending_arm,
                    *preload,
                    *max_stiction_deformation,
                ]
                .iter()
                .any(|v| *v < 0.0)
                {
                    return Err("joint friction arms, preload and stiction deformation cannot be negative");
                }
            }
            ForceElement::Contact {
                first,
                second,
                impact,
                friction,
                ..
            } => crate::contact::check(first, second, impact, friction)?,
            ForceElement::Bushing {
                stiffness,
                damping,
                torsion_stiffness,
                torsion_damping,
                ..
            } => {
                if ![stiffness, damping, torsion_stiffness, torsion_damping]
                    .iter()
                    .all(|v| v.is_finite())
                {
                    return Err("non-finite bushing parameters");
                }
            }
        }
        if let Some(f) = self.function() {
            f.curve.check()?;
        }
        Ok(())
    }
}
