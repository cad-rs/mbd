//! Tier C cases (roadmap §6): systems exported to MJCF, simulated by
//! MuJoCo (minimal coordinates, RK4), compared against `simulate` at
//! tolerance level. Shared by `examples/tier_c.rs` (export) and
//! `tests/tier_c.rs` (comparison).

#![allow(dead_code)]

use std::collections::BTreeMap;
use std::fmt::Write as _;

use glam::{DMat3, DQuat, DVec3};
use multibody::*;

pub struct Case {
    pub name: &'static str,
    pub system: System,
    pub end: f64,
    pub hout: f64,
    /// Worst deviation allowed: position (m) and rotation (rad).
    pub limits: (f64, f64),
    /// Worst energy deviation allowed (J): [`ENERGY_LIMIT`] for every case
    /// whose only difference is integration error; a case whose two engines
    /// model the same physics differently says so where it is set.
    pub energy_limit: f64,
    /// Whether the case also runs against Chrono (`run_chrono.py`), to the
    /// same limits: Chrono and MuJoCo agree with each other more closely
    /// than either with this crate, so the limits bound this crate's
    /// integration error (`tests/tier_c/README.md`). `false` where the
    /// Chrono scene cannot carry the case ([`chrono_scene`]).
    pub chrono: bool,
}

/// Energy agreement (J) when both engines evaluate the same potentials.
pub const ENERGY_LIMIT: f64 = 1e-5;

pub fn all() -> Vec<Case> {
    vec![
        double_pendulum(),
        spatial_chain(),
        tumbler(),
        cart_pendulum(),
        four_bar(),
        rubbing_pendulum(),
        motor_on_arm(),
    ]
}

fn ground(sys: &mut System) {
    sys.add_body(Body {
        id: BodyId(1),
        name: "ground".into(),
        mass_kg: 0.0,
        com: DVec3::ZERO,
        inertia_com: DMat3::ZERO,
        translation: DVec3::ZERO,
        rotation: DQuat::IDENTITY,
        grounded: true,
        velocity: DVec3::ZERO,
        angular_velocity: DVec3::ZERO,
    })
    .unwrap();
}

fn link(
    sys: &mut System,
    id: u64,
    mass: f64,
    com: DVec3,
    inertia: DVec3,
    at: DVec3,
    rotation: DQuat,
) {
    sys.add_body(Body {
        id: BodyId(id),
        name: format!("b{id}"),
        mass_kg: mass,
        com,
        inertia_com: DMat3::from_diagonal(inertia),
        translation: at,
        rotation,
        grounded: false,
        velocity: DVec3::ZERO,
        angular_velocity: DVec3::ZERO,
    })
    .unwrap();
}

fn marker(sys: &mut System, id: u64, body: u64, at: DVec3, rotation: DQuat) {
    sys.add_marker(Marker {
        id: MarkerId(id),
        name: format!("m{id}"),
        body: BodyId(body),
        translation: at,
        rotation,
    })
    .unwrap();
}

fn joint(sys: &mut System, id: u64, kind: JointKind, m1: u64, m2: u64) {
    sys.add_joint(Joint {
        id: JointId(id),
        name: format!("j{id}"),
        kind,
        marker1: MarkerId(m1),
        marker2: MarkerId(m2),
        suppressed: false,
    })
    .unwrap();
}

fn gravity(sys: &mut System, g: DVec3) {
    sys.gravity = Some(g * STANDARD_GRAVITY);
}

/// Two links on parallel hinges (world Z), released from 0.9 / −0.4 rad.
fn double_pendulum() -> Case {
    let mut sys = System::new("double pendulum");
    gravity(&mut sys, -DVec3::Y);
    ground(&mut sys);
    let (r1, r2) = (DQuat::from_rotation_z(0.9), DQuat::from_rotation_z(0.5));
    let tip = r1 * DVec3::new(0.0, -0.4, 0.0);
    link(
        &mut sys,
        2,
        1.2,
        DVec3::new(0.0, -0.2, 0.0),
        DVec3::new(0.02, 0.002, 0.02),
        DVec3::ZERO,
        r1,
    );
    link(
        &mut sys,
        3,
        0.8,
        DVec3::new(0.0, -0.15, 0.0),
        DVec3::new(0.01, 0.001, 0.01),
        tip,
        r2,
    );
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 2, DVec3::new(0.0, -0.4, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 4, 3, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    Case {
        name: "double_pendulum",
        system: sys,
        end: 2.0,
        hout: 0.01,
        limits: (1e-6, 5e-6),
        energy_limit: ENERGY_LIMIT,
        chrono: true,
    }
}

/// A spatial chain: a ball joint at the ground, then hinges about the
/// links' X and a tilted axis; asymmetric inertia, offset centres of mass,
/// gravity −Z.
fn spatial_chain() -> Case {
    let mut sys = System::new("spatial chain");
    gravity(&mut sys, -DVec3::Z);
    ground(&mut sys);
    let r1 = DQuat::from_euler(glam::EulerRot::XYZ, 0.5, 0.2, 0.0);
    let p2 = r1 * DVec3::new(0.3, 0.0, 0.0);
    // Joint 2 turns link 2 about link 1's X, joint 3 link 3 about a tilted
    // axis of link 2.
    let tilt_axis = DVec3::new(0.0, 0.6, 0.8);
    let r2 = r1 * DQuat::from_rotation_x(-0.4);
    let p3 = p2 + r2 * DVec3::new(0.25, 0.0, 0.0);
    let r3 = r2 * DQuat::from_axis_angle(tilt_axis, 0.7);
    link(
        &mut sys,
        2,
        1.0,
        DVec3::new(0.15, 0.01, 0.0),
        DVec3::new(0.001, 0.008, 0.009),
        DVec3::ZERO,
        r1,
    );
    link(
        &mut sys,
        3,
        0.7,
        DVec3::new(0.12, 0.0, 0.02),
        DVec3::new(0.0008, 0.005, 0.0055),
        p2,
        r2,
    );
    link(
        &mut sys,
        4,
        0.5,
        DVec3::new(0.1, -0.02, 0.0),
        DVec3::new(0.0005, 0.003, 0.0032),
        p3,
        r3,
    );
    let tilted = DQuat::from_rotation_arc(DVec3::Z, tilt_axis);
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    let z_to_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    marker(&mut sys, 3, 2, DVec3::new(0.3, 0.0, 0.0), z_to_x);
    marker(
        &mut sys,
        4,
        3,
        DVec3::ZERO,
        DQuat::from_rotation_x(0.4) * z_to_x,
    );
    marker(&mut sys, 5, 3, DVec3::new(0.25, 0.0, 0.0), tilted);
    marker(
        &mut sys,
        6,
        4,
        DVec3::ZERO,
        DQuat::from_axis_angle(tilt_axis, -0.7) * tilted,
    );
    joint(&mut sys, 1, JointKind::Spherical, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    joint(&mut sys, 3, JointKind::Revolute, 5, 6);
    Case {
        name: "spatial_chain",
        system: sys,
        end: 1.5,
        hout: 0.01,
        limits: (1e-5, 5e-4),
        energy_limit: ENERGY_LIMIT,
        chrono: true,
    }
}

/// A free asymmetric body spun near its intermediate axis (the tumbling
/// Dzhanibekov case) with an offset centre of mass, no gravity.
fn tumbler() -> Case {
    let mut sys = System::new("tumbler");
    sys.add_body(Body {
        id: BodyId(2),
        name: "b2".into(),
        mass_kg: 2.0,
        com: DVec3::new(0.05, -0.02, 0.01),
        inertia_com: DMat3::from_diagonal(DVec3::new(0.01, 0.02, 0.03)),
        translation: DVec3::new(0.1, 0.2, 0.3),
        rotation: DQuat::from_rotation_x(0.3),
        grounded: false,
        velocity: DVec3::new(0.2, 0.0, -0.1),
        angular_velocity: DVec3::new(0.05, 6.0, 0.02),
    })
    .unwrap();
    Case {
        name: "tumbler",
        system: sys,
        end: 3.0,
        hout: 0.01,
        limits: (1e-5, 1e-5),
        energy_limit: ENERGY_LIMIT,
        chrono: true,
    }
}

/// A cart on a slide (world X) held by a joint spring-damper, a pendulum
/// hinged on it, a tendon spring from the ground to the pendulum tip.
fn cart_pendulum() -> Case {
    let mut sys = System::new("cart pendulum");
    gravity(&mut sys, -DVec3::Y);
    ground(&mut sys);
    let along_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let r = DQuat::from_rotation_z(0.6);
    link(
        &mut sys,
        2,
        3.0,
        DVec3::ZERO,
        DVec3::new(0.02, 0.03, 0.02),
        DVec3::new(0.05, 0.0, 0.0),
        DQuat::IDENTITY,
    );
    link(
        &mut sys,
        3,
        0.8,
        DVec3::new(0.0, -0.25, 0.0),
        DVec3::new(0.02, 0.001, 0.02),
        DVec3::new(0.05, 0.0, 0.0),
        r,
    );
    marker(&mut sys, 1, 1, DVec3::ZERO, along_x);
    marker(&mut sys, 2, 2, DVec3::new(-0.05, 0.0, 0.0), along_x);
    marker(&mut sys, 3, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 4, 3, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 5, 1, DVec3::new(-0.4, -0.3, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 6, 3, DVec3::new(0.0, -0.5, 0.0), DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Prismatic, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    sys.add_force(ForceElement::JointSpringDamper {
        id: ForceId(1),
        name: "cart spring".into(),
        joint: JointId(1),
        slot: DriverSlot::Translation,
        stiffness: 120.0,
        damping: 1.5,
        free_value: 0.0,
        preload: 0.0,
    })
    .unwrap();
    sys.add_force(ForceElement::SpringDamper {
        id: ForceId(2),
        name: "tip spring".into(),
        marker1: MarkerId(5),
        marker2: MarkerId(6),
        stiffness: 40.0,
        damping: 0.3,
        free_length: 0.3,
        preload: 0.0,
    })
    .unwrap();
    Case {
        name: "cart_pendulum",
        system: sys,
        end: 2.0,
        hout: 0.01,
        limits: (1e-5, 1e-5),
        energy_limit: ENERGY_LIMIT,
        chrono: true,
    }
}

/// The four-bar's crank, coupler, rocker and ground lengths.
pub const FOUR_BAR: (f64, f64, f64, f64) = (0.1, 0.3, 0.25, 0.3);

/// A planar four-bar of revolutes about world Z swinging under gravity;
/// MuJoCo closes the loop with a (soft) connect equality.
fn four_bar() -> Case {
    let (a, b, c, d) = FOUR_BAR;
    let mut sys = System::new("four-bar");
    gravity(&mut sys, -DVec3::Y);
    ground(&mut sys);
    let bar = |sys: &mut System, id, len: f64, at: DVec3, angle: f64| {
        link(
            sys,
            id,
            0.5 + len,
            DVec3::new(len / 2.0, 0.0, 0.0),
            DVec3::new(1e-4, 0.004, 0.004),
            at,
            DQuat::from_rotation_z(angle),
        )
    };
    bar(&mut sys, 2, a, DVec3::ZERO, std::f64::consts::FRAC_PI_2);
    bar(&mut sys, 3, b, DVec3::new(0.0, a, 0.0), 0.5455);
    bar(&mut sys, 4, c, DVec3::new(d, 0.0, 0.0), 1.7239);
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 1, DVec3::new(d, 0.0, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 3, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 4, 2, DVec3::new(a, 0.0, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 5, 3, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 6, 3, DVec3::new(b, 0.0, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 7, 4, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 8, 4, DVec3::new(c, 0.0, 0.0), DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 3);
    joint(&mut sys, 2, JointKind::Revolute, 4, 5);
    joint(&mut sys, 4, JointKind::Revolute, 2, 7);
    joint(&mut sys, 3, JointKind::Revolute, 6, 8);
    Case {
        name: "four_bar",
        system: sys,
        end: 1.0,
        hout: 0.01,
        limits: (2e-6, 2e-5),
        energy_limit: ENERGY_LIMIT,
        chrono: true,
    }
}

/// A pendulum whose hinge rubs with a constant friction torque (M5-1,
/// every arm zero so the load is the preload alone) — the one friction
/// model MuJoCo also has, as a joint's `frictionloss`. The two
/// regularizations differ (a solver-side Coulomb constraint against this
/// crate's Stribeck curve of the slip), so the agreement is the loosest of
/// the cases: it checks the torque's size and sign through a reversal, not
/// the regularization.
fn rubbing_pendulum() -> Case {
    let mut sys = System::new("rubbing pendulum");
    gravity(&mut sys, -DVec3::Y);
    ground(&mut sys);
    link(
        &mut sys,
        2,
        1.0,
        DVec3::new(0.0, -0.3, 0.0),
        DVec3::new(0.02, 0.002, 0.02),
        DVec3::ZERO,
        DQuat::from_rotation_z(1.0),
    );
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    sys.add_force(ForceElement::JointFriction {
        id: ForceId(1),
        name: "hinge friction".into(),
        joint: JointId(1),
        mu_static: 0.5,
        mu_dynamic: 0.5,
        stiction_velocity: 1.0e-4,
        friction_velocity: 1.0e-4,
        reaction_force: false,
        pin_radius: 0.0,
        thrust_arm: 0.0,
        bending_arm: 0.0,
        preload: 0.2,
        max_stiction_deformation: 1.0e-4,
    })
    .unwrap();
    Case {
        name: "rubbing_pendulum",
        system: sys,
        end: 1.0,
        hout: 0.01,
        // The friction regularizations differ, so this case is limited by
        // the models, not by integration error: observed 3.6e-3 rad and
        // 5.4e-4 J of the 0.3 J the friction takes out over the second.
        limits: (1e-6, 1e-2),
        energy_limit: 2e-3,
        // Chrono has no joint friction to compare.
        chrono: false,
    }
}

/// A DC motor on a swinging arm: the arm hangs from a hinge held by a
/// return torque affine in the hinge angle, and the motor at its tip spins
/// an unbalanced rotor up along its torque–speed line, turning the arm back
/// as it does (`JointEffort`, MuJoCo's affine actuator bias). The arm's
/// hinge has the arm holding marker 1, so its coordinate runs against
/// MuJoCo's.
fn motor_on_arm() -> Case {
    let mut sys = System::new("motor on arm");
    gravity(&mut sys, -DVec3::Y);
    ground(&mut sys);
    let arm = DQuat::from_rotation_z(0.8);
    link(
        &mut sys,
        2,
        1.5,
        DVec3::new(0.0, -0.25, 0.0),
        DVec3::new(0.03, 0.003, 0.03),
        DVec3::ZERO,
        arm,
    );
    link(
        &mut sys,
        3,
        0.6,
        DVec3::new(0.02, 0.0, 0.0),
        DVec3::new(0.002, 0.002, 0.004),
        arm * DVec3::new(0.0, -0.5, 0.0),
        arm,
    );
    marker(&mut sys, 1, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 2, DVec3::new(0.0, -0.5, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 4, 3, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    let coordinate = |joint: u64| Argument::JointCoordinate {
        joint: JointId(joint),
        slot: DriverSlot::Rotation,
    };
    let rate = |joint: u64| Argument::JointRate {
        joint: JointId(joint),
        slot: DriverSlot::Rotation,
    };
    sys.add_force(ForceElement::JointEffort {
        id: ForceId(1),
        name: "return torque".into(),
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        effort: Function::linear(coordinate(1), 0.5, -2.0),
    })
    .unwrap();
    let (stall, no_load) = (0.3, 40.0);
    sys.add_force(ForceElement::JointEffort {
        id: ForceId(2),
        name: "motor".into(),
        joint: JointId(2),
        slot: DriverSlot::Rotation,
        effort: Function::linear(rate(2), stall, -stall / no_load),
    })
    .unwrap();
    Case {
        name: "motor_on_arm",
        system: sys,
        end: 2.0,
        hout: 0.01,
        limits: (1e-6, 5e-6),
        energy_limit: ENERGY_LIMIT,
        // The Chrono scene carries no joint efforts.
        chrono: false,
    }
}

// ── Contact (M5-3) ──────────────────────────────────────────────────────

/// A contact case (roadmap M5-3). This crate's penalty contact and MuJoCo's
/// soft contact constraint are different models, so only macroscopic
/// quantities are compared ([`ContactCase::measure`], each to `tolerance`
/// relative) — not trajectories. See `tests/tier_c/README.md`.
pub struct ContactCase {
    pub name: &'static str,
    pub system: System,
    pub end: f64,
    pub hout: f64,
    /// The quantities compared, measured the same way on either engine's
    /// track.
    pub measure: fn(&Track) -> Vec<(&'static str, f64)>,
    /// Allowed relative difference of each quantity.
    pub tolerance: f64,
    /// For a Hertzian contact (`exponent ≠ 1`), the penetration at which
    /// MuJoCo's linear spring is made energy-equivalent ([`mjcf`]).
    pub linearize_at: Option<f64>,
    /// Allowed relative difference against Chrono's SMC contact
    /// ([`chrono_scene`]); `None` where Chrono cannot model the case.
    pub chrono: Option<f64>,
    /// Quantities only an engine with this crate's force law matches (a
    /// linearized Hertz contact lasts longer): the MuJoCo comparison
    /// prints them without comparing.
    pub same_law_only: &'static [&'static str],
}

/// Body-origin positions and orientations per output time (free bodies,
/// by id), as either engine reports them.
pub struct Track {
    pub times: Vec<f64>,
    pub bodies: BTreeMap<u64, Vec<DVec3>>,
    pub rotations: BTreeMap<u64, Vec<DQuat>>,
}

impl Track {
    /// The mean velocity of `body` between output samples `a` and `b`
    /// (exact in free flight without gravity).
    fn rate(&self, body: u64, a: usize, b: usize) -> DVec3 {
        let p = &self.bodies[&body];
        (p[b] - p[a]) / (self.times[b] - self.times[a])
    }

/// The world rotation of `body` from sample `a` to sample `b`, as a
    /// rotation vector.
    fn turn(&self, body: u64, a: usize, b: usize) -> DVec3 {
        let q = &self.rotations[&body];
        (q[b] * q[a].inverse()).to_scaled_axis()
    }

    /// When `f` of `body`'s position first goes negative and when it last
    /// is, each linear between the samples around the crossing.
    fn below(&self, body: u64, f: impl Fn(DVec3) -> f64) -> (f64, f64) {
        let v: Vec<f64> = self.bodies[&body].iter().map(|p| f(*p)).collect();
        let first = v.iter().position(|x| *x < 0.0).expect("it goes below");
        let last = v.iter().rposition(|x| *x < 0.0).expect("it goes below");
        let cross = |i: usize, j: usize| {
            self.times[i] + (self.times[j] - self.times[i]) * v[i] / (v[i] - v[j])
        };
        (cross(first - 1, first), cross(last, last + 1))
    }
}

pub fn contact_cases() -> Vec<ContactCase> {
    vec![
        sphere_impact(),
        sphere_collision(),
        rolling_sphere(),
        sliding_box(),
        rolling_resistance(),
        sphere_box_edge(),
        spinning_ball(),
        capsule_on_box(),
        box_on_box(),
        house_slide(),
        house_on_slab(),
        sphere_wedge_edge(),
        cylinder_roll(),
        cylinder_slide(),
        hertz_impact(),
        slider_stop(),
        hinge_stop(),
        pendulum_stop(),
    ]
}

/// The contact stiffness (N/m) and the sphere radius (m) of the cases.
const CONTACT_K: f64 = 1.0e5;
const RADIUS: f64 = 0.05;

/// MuJoCo's damping acts from first touch; this crate ramps it in over the
/// damping depth, here a micrometre (1 µs at the impact speeds used).
const DAMPING_DEPTH: f64 = 1.0e-6;

/// A linear (`e = 1`) contact element, with Coulomb friction `mu` if any
/// (and rolling resistance on it if any).
fn contact(
    sys: &mut System,
    first: ContactGeometry,
    second: ContactGeometry,
    damping: f64,
    mu: Option<f64>,
    rolling: Option<FrictionCouple>,
) {
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "contact".into(),
        first,
        second,
        impact: Impact {
            stiffness: CONTACT_K,
            exponent: 1.0,
            damping,
            damping_depth: DAMPING_DEPTH,
        },
        friction: mu.map(|mu| ContactFriction {
            mu_static: mu,
            mu_dynamic: mu,
            stiction_velocity: 1.0e-3,
            friction_velocity: 1.0e-3,
            rolling,
            spin: None,
        }),
    })
    .unwrap();
}

/// A solid ball of radius [`RADIUS`] with marker `id` at its centre.
fn ball(sys: &mut System, id: u64, mass: f64, at: DVec3, velocity: DVec3) {
    link(
        sys,
        id,
        mass,
        DVec3::ZERO,
        DVec3::splat(0.4 * mass * RADIUS * RADIUS),
        at,
        DQuat::IDENTITY,
    );
    sys.bodies.get_mut(&BodyId(id)).unwrap().velocity = velocity;
    marker(sys, id, id, DVec3::ZERO, DQuat::IDENTITY);
}

fn sphere(marker: u64) -> ContactGeometry {
    ContactGeometry::Sphere {
        marker: MarkerId(marker),
        radius: RADIUS,
    }
}

/// The ground plane: world XY, marker 1.
fn floor(sys: &mut System) {
    ground(sys);
    marker(sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
}

/// A ball meets a plane at 1 m/s with no gravity: the restitution and the
/// contact duration of a lightly damped linear contact (ζ ≈ 0.03).
fn sphere_impact() -> ContactCase {
    let mut sys = System::new("sphere impact");
    floor(&mut sys);
    ball(
        &mut sys,
        2,
        1.0,
        DVec3::new(0.0, 0.0, RADIUS + 0.01),
        DVec3::new(0.0, 0.0, -1.0),
    );
    contact(&mut sys, sphere(2), ContactGeometry::Plane { marker: MarkerId(1) }, 20.0, None, None);
    ContactCase {
        name: "sphere_impact",
        system: sys,
        end: 0.035,
        hout: 1.0e-4,
        measure: |t| {
            let n = t.times.len();
            let v_in = -t.rate(2, 0, 50).z;
            let v_out = t.rate(2, n - 51, n - 1).z;
            let (touch, leave) = t.below(2, |p| p.z - RADIUS);
            vec![("restitution", v_out / v_in), ("contact duration (s)", leave - touch)]
        },
        // MuJoCo 4.0.1: observed 3.7e-4 (restitution) and 1.5e-5 (duration).
        tolerance: 2e-3,
        linearize_at: None,
        // Chrono 10.0.0: observed 3.6e-5 and 2.3e-5.
        chrono: Some(2e-4),
        same_law_only: &[],
    }
}

/// A 1 kg ball hits a resting 3 kg ball head-on at 1 m/s, no gravity: the
/// velocities after the impact (the reduced mass sets the contact's
/// dynamics in both engines).
fn sphere_collision() -> ContactCase {
    let mut sys = System::new("sphere collision");
    ball(
        &mut sys,
        1,
        1.0,
        DVec3::new(-RADIUS - 0.01, 0.0, 0.0),
        DVec3::new(1.0, 0.0, 0.0),
    );
    ball(&mut sys, 2, 3.0, DVec3::new(RADIUS + 0.01, 0.0, 0.0), DVec3::ZERO);
    contact(&mut sys, sphere(1), sphere(2), 20.0, None, None);
    ContactCase {
        name: "sphere_collision",
        system: sys,
        end: 0.05,
        hout: 1.0e-4,
        measure: |t| {
            let n = t.times.len();
            vec![
                ("first ball after (m/s)", t.rate(1, n - 51, n - 1).x),
                ("second ball after (m/s)", t.rate(2, n - 51, n - 1).x),
            ]
        },
        // MuJoCo 4.0.1: observed 7.5e-4 and 2.2e-4.
        tolerance: 3e-3,
        linearize_at: None,
        // Chrono 10.0.0: observed 8.5e-5 and 2.5e-5.
        chrono: Some(3e-4),
        same_law_only: &[],
    }
}

/// A ball launched along the ground at 1 m/s without spin (μ = 0.3): it
/// slides until friction has spun it up to rolling, at `5/7` of the launch
/// speed after `2·v₀/(7·μ·g)` — independent of the contact stiffness.
fn rolling_sphere() -> ContactCase {
    let mut sys = System::new("rolling sphere");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    // Resting at the static penetration `m·g/k`, so it does not bounce.
    let sag = STANDARD_GRAVITY / CONTACT_K;
    ball(
        &mut sys,
        2,
        1.0,
        DVec3::new(0.0, 0.0, RADIUS - sag),
        DVec3::new(1.0, 0.0, 0.0),
    );
    let critical = 2.0 * CONTACT_K.sqrt();
    contact(
        &mut sys,
        sphere(2),
        ContactGeometry::Plane { marker: MarkerId(1) },
        0.5 * critical,
        Some(0.3),
        None,
    );
    ContactCase {
        name: "rolling_sphere",
        system: sys,
        end: 0.3,
        hout: 1.0e-3,
        measure: |t| {
            let n = t.times.len();
            let p = &t.bodies[&2];
            vec![
                ("rolling speed (m/s)", t.rate(2, n - 101, n - 1).x),
                ("distance at 0.3 s (m)", p[n - 1].x - p[0].x),
            ]
        },
        // MuJoCo 4.0.1: observed 4.8e-4 and 2.4e-4.
        tolerance: 1.5e-3,
        linearize_at: None,
        // Chrono 10.0.0: observed 6.1e-4 and 3.9e-4.
        chrono: Some(1.5e-3),
        same_law_only: &[],
    }
}

/// A box slides to rest at 1 m/s (μ = 0.3): its corners carry it, and it
/// stops after `v₀²/(2·μ·g)`.
fn sliding_box() -> ContactCase {
    let mut sys = System::new("sliding box");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    let (h, m) = (DVec3::new(0.1, 0.1, 0.05), 1.0);
    let inertia = DVec3::new(h.y * h.y + h.z * h.z, h.x * h.x + h.z * h.z, h.x * h.x + h.y * h.y) * m / 3.0;
    // Four corners share the weight at rest.
    let sag = m * STANDARD_GRAVITY / (4.0 * CONTACT_K);
    link(&mut sys, 2, m, DVec3::ZERO, inertia, DVec3::new(0.0, 0.0, h.z - sag), DQuat::IDENTITY);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    let critical = 2.0 * (CONTACT_K * m / 4.0).sqrt();
    contact(
        &mut sys,
        ContactGeometry::Box {
            marker: MarkerId(2),
            half_extents: h,
        },
        ContactGeometry::Plane { marker: MarkerId(1) },
        0.5 * critical,
        Some(0.3),
        None,
    );
    ContactCase {
        name: "sliding_box",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| {
            let x: Vec<f64> = t.bodies[&2].iter().map(|p| p.x - t.bodies[&2][0].x).collect();
            let distance = *x.last().unwrap();
            let k = x.iter().position(|v| *v >= 0.9 * distance).unwrap();
            let t90 = t.times[k - 1]
                + (t.times[k] - t.times[k - 1]) * (0.9 * distance - x[k - 1]) / (x[k] - x[k - 1]);
            vec![("slide distance (m)", distance), ("time to 90 % of it (s)", t90)]
        },
        // MuJoCo 4.0.1: observed 3.3e-4 and 7.9e-4.
        tolerance: 3e-3,
        linearize_at: None,
        // Chrono 10.0.0: observed 4.6e-5 and 9.2e-5.
        chrono: Some(3e-4),
        same_law_only: &[],
    }
}

/// A right prism over a regular polygon of `sides` corners on the
/// circumradius `r` (a corner on +X turned by `turn`), from `−h` to `+h`
/// along Z: a convex polyhedron's points.
fn prism(sides: usize, r: f64, h: f64, turn: f64) -> Vec<DVec3> {
    let mut out = Vec::new();
    for z in [-h, h] {
        for k in 0..sides {
            let t = turn + std::f64::consts::TAU * k as f64 / sides as f64;
            out.push(DVec3::new(r * t.cos(), r * t.sin(), z));
        }
    }
    out
}

/// A solid hexagonal prism of mass `m`, circumradius `r`, half-height `h`,
/// as body `id` at `at` sliding along X at 1 m/s, marker `id` at its
/// centre.
fn sliding_prism(sys: &mut System, id: u64, m: f64, r: f64, h: f64, at: DVec3) {
    let across = m * (5.0 * r * r / 24.0 + h * h / 3.0);
    link(sys, id, m, DVec3::ZERO, DVec3::new(across, across, 5.0 * m * r * r / 12.0), at, DQuat::IDENTITY);
    sys.bodies.get_mut(&BodyId(id)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    marker(sys, id, id, DVec3::ZERO, DQuat::IDENTITY);
}

/// A house-shaped convex polyhedron's corners: a square base 0.2 m across
/// 5 cm below the origin, walls 8 cm high, a roof ridge along X 5 cm above
/// them — ten corners, its gable ends pentagons.
fn house() -> Vec<DVec3> {
    let mut out = Vec::new();
    for z in [-0.05, 0.03] {
        for (x, y) in [(-0.1, -0.1), (0.1, -0.1), (0.1, 0.1), (-0.1, 0.1)] {
            out.push(DVec3::new(x, y, z));
        }
    }
    out.extend([DVec3::new(-0.1, 0.0, 0.08), DVec3::new(0.1, 0.0, 0.08)]);
    out
}

/// The house as body 2 (1 kg, its bounding box's inertia; marker 2 at its
/// origin), resting on its four base corners on a surface at `z = 0` and
/// sliding along X at 1 m/s; its contact's damping, half the critical.
fn sliding_house(sys: &mut System) -> f64 {
    let (m, h) = (1.0, DVec3::new(0.1, 0.1, 0.065));
    let inertia = DVec3::new(h.y * h.y + h.z * h.z, h.x * h.x + h.z * h.z, h.x * h.x + h.y * h.y) * m / 3.0;
    let sag = m * STANDARD_GRAVITY / (4.0 * CONTACT_K);
    link(sys, 2, m, DVec3::ZERO, inertia, DVec3::new(0.0, 0.0, 0.05 - sag), DQuat::IDENTITY);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    marker(sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    (CONTACT_K * m / 4.0).sqrt()
}

/// A house-shaped convex polyhedron slides to rest on the ground from
/// 1 m/s (μ = 0.3), on its four base corners.
fn house_slide() -> ContactCase {
    let mut sys = System::new("house slide");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    let damping = sliding_house(&mut sys);
    contact(
        &mut sys,
        ContactGeometry::Convex {
            marker: MarkerId(2),
            vertices: house(),
        },
        ContactGeometry::Plane { marker: MarkerId(1) },
        damping,
        Some(0.3),
        None,
    );
    ContactCase {
        name: "house_slide",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| slide(t, 2),
        tolerance: HOUSE_SLIDE.0,
        linearize_at: None,
        chrono: Some(HOUSE_SLIDE.1),
        same_law_only: &[],
    }
}

/// The house slides to rest on a fixed octagonal slab's top face from
/// 1 m/s (μ = 0.3): two convex polyhedra face to face, the slab's face
/// clipped to the house's base.
fn house_on_slab() -> ContactCase {
    let mut sys = System::new("house on slab");
    gravity(&mut sys, -DVec3::Z);
    ground(&mut sys);
    let slab_h = 0.1;
    marker(&mut sys, 1, 1, DVec3::new(0.3, 0.0, -slab_h), DQuat::IDENTITY);
    let damping = sliding_house(&mut sys);
    contact(
        &mut sys,
        ContactGeometry::Convex {
            marker: MarkerId(2),
            vertices: house(),
        },
        ContactGeometry::Convex {
            marker: MarkerId(1),
            vertices: prism(8, 0.6, slab_h, std::f64::consts::FRAC_PI_8),
        },
        damping,
        Some(0.3),
        None,
    );
    ContactCase {
        name: "house_on_slab",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| slide(t, 2),
        tolerance: HOUSE_ON_SLAB.0,
        linearize_at: None,
        chrono: Some(HOUSE_ON_SLAB.1),
        same_law_only: &[],
    }
}

/// Convex polyhedra resting on a face of more than four corners, against
/// Chrono alone: MuJoCo's convex collider keeps at most four points of a
/// face, not symmetrically, and its hexagonal prism sliding as
/// [`prism_slide`]'s drifts sideways and turns (`tests/tier_c/README.md`).
pub fn wide_face_cases() -> Vec<ContactCase> {
    vec![prism_slide()]
}

/// A hexagonal prism — a convex polyhedron of its twelve corners — slides
/// to rest on the ground from 1 m/s (μ = 0.3), on its six bottom corners.
fn prism_slide() -> ContactCase {
    let mut sys = System::new("prism slide");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    let (r, h, m) = (0.1, 0.05, 1.0);
    // Six corners share the weight at rest.
    let sag = m * STANDARD_GRAVITY / (6.0 * CONTACT_K);
    sliding_prism(&mut sys, 2, m, r, h, DVec3::new(0.0, 0.0, h - sag));
    let critical = 2.0 * (CONTACT_K * m / 6.0).sqrt();
    contact(
        &mut sys,
        ContactGeometry::Convex {
            marker: MarkerId(2),
            vertices: prism(6, r, h, 0.0),
        },
        ContactGeometry::Plane { marker: MarkerId(1) },
        0.5 * critical,
        Some(0.3),
        None,
    );
    ContactCase {
        name: "prism_slide",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| slide(t, 2),
        // Not compared with MuJoCo (`wide_face_cases`).
        tolerance: f64::NAN,
        linearize_at: None,
        chrono: Some(PRISM_SLIDE_CHRONO),
        same_law_only: &[],
    }
}

/// A ball glances off a fixed wedge's vertical edge at 1 m/s, no gravity:
/// the wedge a triangular prism (a convex polyhedron of its six corners)
/// whose faces meet at 60° along the edge, the ball's path passing the
/// edge at `r/√2`. The contact moves from the edge onto a face as the ball
/// turns, so the speed and the deflection check the polyhedron's nearest
/// feature in both engines.
fn sphere_wedge_edge() -> ContactCase {
    let mut sys = System::new("sphere wedge edge");
    ground(&mut sys);
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    let (half, reach, h) = (std::f64::consts::FRAC_PI_6, 0.3, 0.5);
    let mut wedge = Vec::new();
    for z in [-h, h] {
        wedge.push(DVec3::new(0.0, 0.0, z));
        wedge.push(DVec3::new(reach * half.cos(), reach * half.sin(), z));
        wedge.push(DVec3::new(reach * half.cos(), -reach * half.sin(), z));
    }
    let b = RADIUS / 2.0_f64.sqrt();
    ball(&mut sys, 2, 1.0, DVec3::new(-0.1, -b, 0.0), DVec3::new(1.0, 0.0, 0.0));
    contact(
        &mut sys,
        sphere(2),
        ContactGeometry::Convex {
            marker: MarkerId(1),
            vertices: wedge,
        },
        20.0,
        None,
        None,
    );
    ContactCase {
        name: "sphere_wedge_edge",
        system: sys,
        end: 0.15,
        hout: 5.0e-4,
        measure: |t| {
            let n = t.times.len();
            let v = t.rate(2, n - 21, n - 1);
            vec![("speed after (m/s)", v.length()), ("deflection (rad)", v.y.atan2(v.x))]
        },
        tolerance: WEDGE.0,
        linearize_at: None,
        chrono: Some(WEDGE.1),
        same_law_only: &[],
    }
}

/// A solid cylinder (1 kg, r = 5 cm, 20 cm long) of mass `m` as body 2 at
/// `at` turned by `rotation`, its axis along its body Z, sliding along X at
/// 1 m/s; marker 2 at its centre.
fn sliding_cylinder(sys: &mut System, at: DVec3, rotation: DQuat) {
    let (r, hl, m) = (CYLINDER.0, CYLINDER.1, 1.0);
    let across = m * (3.0 * r * r + 4.0 * hl * hl) / 12.0;
    link(sys, 2, m, DVec3::ZERO, DVec3::new(across, across, 0.5 * m * r * r), at, rotation);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    marker(sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
}

/// The cylinder of the cylinder cases: radius and half-length.
const CYLINDER: (f64, f64) = (0.05, 0.1);

fn cylinder(marker: u64) -> ContactGeometry {
    ContactGeometry::Cylinder {
        marker: MarkerId(marker),
        radius: CYLINDER.0,
        half_length: CYLINDER.1,
    }
}

/// A solid cylinder lying on the ground, its axis across the way it goes,
/// launched at 1 m/s without spin (μ = 0.3): it slides, spins up and rolls
/// on its two rims at about 2/3 of the launch speed.
fn cylinder_roll() -> ContactCase {
    let mut sys = System::new("cylinder roll");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    // Two rim points share the weight at rest; the axis along world Y.
    let sag = STANDARD_GRAVITY / (2.0 * CONTACT_K);
    sliding_cylinder(&mut sys, DVec3::new(0.0, 0.0, CYLINDER.0 - sag), DQuat::from_rotation_x(std::f64::consts::FRAC_PI_2));
    let critical = 2.0 * (CONTACT_K / 2.0).sqrt();
    contact(&mut sys, cylinder(2), ContactGeometry::Plane { marker: MarkerId(1) }, 0.5 * critical, Some(0.3), None);
    ContactCase {
        name: "cylinder_roll",
        system: sys,
        end: 0.3,
        hout: 1.0e-3,
        measure: |t| {
            let n = t.times.len();
            let p = &t.bodies[&2];
            vec![
                ("rolling speed (m/s)", t.rate(2, n - 101, n - 1).x),
                ("distance at 0.3 s (m)", p[n - 1].x - p[0].x),
            ]
        },
        tolerance: CYLINDER_ROLL.0,
        linearize_at: None,
        chrono: Some(CYLINDER_ROLL.1),
        same_law_only: &[],
    }
}

/// A cylinder standing on an end slides to rest from 1 m/s (μ = 0.3), on
/// three points of that end's rim.
fn cylinder_slide() -> ContactCase {
    let mut sys = System::new("cylinder slide");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    let sag = STANDARD_GRAVITY / (3.0 * CONTACT_K);
    sliding_cylinder(&mut sys, DVec3::new(0.0, 0.0, CYLINDER.1 - sag), DQuat::IDENTITY);
    let critical = 2.0 * (CONTACT_K / 3.0).sqrt();
    contact(&mut sys, cylinder(2), ContactGeometry::Plane { marker: MarkerId(1) }, 0.5 * critical, Some(0.3), None);
    ContactCase {
        name: "cylinder_slide",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| slide(t, 2),
        tolerance: CYLINDER_SLIDE.0,
        linearize_at: None,
        chrono: Some(CYLINDER_SLIDE.1),
        same_law_only: &[],
    }
}

// The cylinder cases' tolerances against MuJoCo 4.0.1 and Chrono 10.0.0
// (`tests/tier_c/README.md` on each).
// MuJoCo: observed 2.9e-4 and 2.3e-4. Chrono: 1.9e-3 and 7.7e-4 (it rolls
// faster than a rigid cylinder can).
const CYLINDER_ROLL: (f64, f64) = (1e-3, 5e-3);
// MuJoCo: observed 5.0e-3 and 1.1e-2 (it slides 0.45 % beyond v0²/(2μg)).
// Chrono: 4.6e-4 and 7.3e-4 (this crate's cylinder tilts on three points).
const CYLINDER_SLIDE: (f64, f64) = (2.5e-2, 2e-3);

// The convex cases' tolerances against MuJoCo 4.0.1 and Chrono 10.0.0.
// MuJoCo: observed 3.2e-4 and 7.7e-4. Chrono: 2.2e-5 and 1.2e-4.
const HOUSE_SLIDE: (f64, f64) = (3e-3, 5e-4);
// MuJoCo: observed 3.3e-4 and 7.8e-4. Chrono: 1.0e-4 and 4.4e-4.
const HOUSE_ON_SLAB: (f64, f64) = (3e-3, 1.5e-3);
// MuJoCo: observed 2.7e-4 and 2.1e-4. Chrono: 1.9e-5 and 2.2e-5.
const WEDGE: (f64, f64) = (1e-3, 2e-4);
// Chrono: observed 1.3e-4 and 5.2e-4.
const PRISM_SLIDE_CHRONO: f64 = 1.5e-3;

// ── Meshes ──────────────────────────────────────────────────────────────

/// Closed triangle meshes, against Chrono alone (MuJoCo collides a mesh as
/// its convex hull): a moving one on the ground. A mesh's law here is a
/// pressure
/// (`ContactGeometry::Mesh`), Chrono's mesh contact is points: each case
/// comes with the area a Chrono contact point stands for, which turns the
/// pressure law's stiffness and damping into a point's
/// ([`chrono_scene_with`]).
pub fn mesh_cases() -> Vec<(ContactCase, f64)> {
    vec![meshed_block_slide()]
}

/// The surface of the filled cells of the lattice whose planes lie at
/// `xs`, `ys`, `zs` (ascending): a closed, outward mesh, every face cut
/// into the lattice's rectangles (no two filled cells may share only an
/// edge).
fn lattice(xs: &[f64], ys: &[f64], zs: &[f64], filled: impl Fn(usize, usize, usize) -> bool) -> (Vec<DVec3>, Vec<[usize; 3]>) {
    let dims = [xs.len() - 1, ys.len() - 1, zs.len() - 1];
    let full = |i: isize, j: isize, k: isize| {
        i >= 0
            && j >= 0
            && k >= 0
            && (i as usize) < dims[0]
            && (j as usize) < dims[1]
            && (k as usize) < dims[2]
            && filled(i as usize, j as usize, k as usize)
    };
    let mut index: BTreeMap<[usize; 3], usize> = BTreeMap::new();
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut at = |p: [usize; 3]| {
        *index.entry(p).or_insert_with(|| {
            vertices.push(DVec3::new(xs[p[0]], ys[p[1]], zs[p[2]]));
            vertices.len() - 1
        })
    };
    for i in 0..dims[0] {
        for j in 0..dims[1] {
            for k in 0..dims[2] {
                if !filled(i, j, k) {
                    continue;
                }
                let (si, sj, sk) = (i as isize, j as isize, k as isize);
                let faces: [(bool, [[usize; 3]; 4]); 6] = [
                    (!full(si + 1, sj, sk), [[i + 1, j, k], [i + 1, j + 1, k], [i + 1, j + 1, k + 1], [i + 1, j, k + 1]]),
                    (!full(si - 1, sj, sk), [[i, j, k], [i, j, k + 1], [i, j + 1, k + 1], [i, j + 1, k]]),
                    (!full(si, sj + 1, sk), [[i, j + 1, k], [i, j + 1, k + 1], [i + 1, j + 1, k + 1], [i + 1, j + 1, k]]),
                    (!full(si, sj - 1, sk), [[i, j, k], [i + 1, j, k], [i + 1, j, k + 1], [i, j, k + 1]]),
                    (!full(si, sj, sk + 1), [[i, j, k + 1], [i + 1, j, k + 1], [i + 1, j + 1, k + 1], [i, j + 1, k + 1]]),
                    (!full(si, sj, sk - 1), [[i, j, k], [i, j + 1, k], [i + 1, j + 1, k], [i + 1, j, k]]),
                ];
                for (open, quad) in faces {
                    if open {
                        let [a, b, c, d] = quad.map(&mut at);
                        triangles.push([a, b, c]);
                        triangles.push([a, c, d]);
                    }
                }
            }
        }
    }
    (vertices, triangles)
}

/// `n + 1` planes evenly from `from` to `to`.
fn even(from: f64, to: f64, n: usize) -> Vec<f64> {
    (0..=n).map(|k| from + (to - from) * k as f64 / n as f64).collect()
}

/// A contact under a linear pressure law: stiffness `k` (N/m³), damping
/// `c` (N·s/m³), Coulomb friction μ = 0.3.
fn pressed(sys: &mut System, first: ContactGeometry, second: ContactGeometry, k: f64, c: f64) {
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "contact".into(),
        first,
        second,
        impact: Impact {
            stiffness: k,
            exponent: 1.0,
            damping: c,
            damping_depth: DAMPING_DEPTH,
        },
        friction: Some(ContactFriction {
            mu_static: 0.3,
            mu_dynamic: 0.3,
            stiction_velocity: 1.0e-3,
            friction_velocity: 1.0e-3,
            rolling: None,
            spin: None,
        }),
    })
    .unwrap();
}

/// A meshed block — 0.2 × 0.2 × 0.1 m cut into an 8 × 8 × 4 lattice —
/// slides to rest on the ground from 1 m/s (μ = 0.3), as `sliding_box`:
/// its 81 bottom vertices carry the pressure, `4·k/A` so the whole bottom
/// is as stiff as the box's four corners; a Chrono point stands for a
/// quarter of it.
fn meshed_block_slide() -> (ContactCase, f64) {
    let mut sys = System::new("meshed block slide");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    let (h, m) = (DVec3::new(0.1, 0.1, 0.05), 1.0);
    let inertia = DVec3::new(h.y * h.y + h.z * h.z, h.x * h.x + h.z * h.z, h.x * h.x + h.y * h.y) * m / 3.0;
    let area = 4.0 * h.x * h.y;
    let k = 4.0 * CONTACT_K / area;
    let sag = m * STANDARD_GRAVITY / (k * area);
    link(&mut sys, 2, m, DVec3::ZERO, inertia, DVec3::new(0.0, 0.0, h.z - sag), DQuat::IDENTITY);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    let (vertices, triangles) = lattice(&even(-h.x, h.x, 8), &even(-h.y, h.y, 8), &even(-h.z, h.z, 4), |_, _, _| true);
    // Half the critical damping of the four corners' worth, as `sliding_box`.
    let corner = 0.5 * 2.0 * (CONTACT_K * m / 4.0).sqrt();
    pressed(
        &mut sys,
        ContactGeometry::Mesh {
            marker: MarkerId(2),
            vertices,
            triangles,
        },
        ContactGeometry::Plane { marker: MarkerId(1) },
        k,
        4.0 * corner / area,
    );
    let case = ContactCase {
        name: "meshed_block_slide",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| slide(t, 2),
        // Not compared with MuJoCo (`mesh_cases`).
        tolerance: f64::NAN,
        linearize_at: None,
        chrono: Some(MESH_BLOCK_CHRONO),
        same_law_only: &[],
    };
    (case, 0.25 * area)
}

// The mesh cases' tolerances against Chrono 10.0.0: observed 1.4e-5 and
// 1.1e-4.
const MESH_BLOCK_CHRONO: f64 = 5e-4;

/// A ball rolling at 1 m/s against a rolling resistance of lever 2 mm: it
/// decelerates at `e·g/(r·(1 + I/(m·r²)))`, still rolling. The sliding
/// friction is high (μ = 2) because MuJoCo shares one elliptic friction cone
/// between sliding and rolling: at μ = 0.5 the saturated rolling torque
/// leaves it too little sliding friction to keep the ball rolling, and it
/// creeps (1.2 % less deceleration); this crate's two laws are
/// independent, so the case compares the rolling resistance alone.
fn rolling_resistance() -> ContactCase {
    let mut sys = System::new("rolling resistance");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    let sag = STANDARD_GRAVITY / CONTACT_K;
    ball(
        &mut sys,
        2,
        1.0,
        DVec3::new(0.0, 0.0, RADIUS - sag),
        DVec3::new(1.0, 0.0, 0.0),
    );
    sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity =
        DVec3::new(0.0, 1.0 / (RADIUS - 0.5 * sag), 0.0);
    let critical = 2.0 * CONTACT_K.sqrt();
    contact(
        &mut sys,
        sphere(2),
        ContactGeometry::Plane { marker: MarkerId(1) },
        0.5 * critical,
        Some(2.0),
        Some(FrictionCouple {
            lever: 2.0e-3,
            transition: 1.0e-2,
        }),
    );
    ContactCase {
        name: "rolling_resistance",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| {
            let n = t.times.len();
            let p = &t.bodies[&2];
            vec![
                ("speed at the end (m/s)", t.rate(2, n - 2, n - 1).x),
                ("distance at 0.5 s (m)", p[n - 1].x - p[0].x),
            ]
        },
        // MuJoCo 4.0.1: observed 4.7e-4 and 3.8e-4.
        tolerance: 1.5e-3,
        linearize_at: None,
        // Chrono 10.0.0 (NSC): observed 7.9e-4 and 7.4e-4 — its ball
        // slips under rolling friction; the deceleration agrees (README).
        chrono: Some(2e-3),
        same_law_only: &[],
    }
}

/// A ball glances off a fixed box's vertical edge at 1 m/s, no gravity,
/// its path passing the edge at `r/√2`: the contact normal turns through
/// the impact, so the speed and the deflection after it check the edge
/// geometry of both engines.
fn sphere_box_edge() -> ContactCase {
    let mut sys = System::new("sphere box edge");
    ground(&mut sys);
    let half = DVec3::new(0.1, 0.1, 0.5);
    // The box (centred on the ball's plane z = 0) has its corner line
    // x = y = 0 as the edge.
    marker(&mut sys, 1, 1, DVec3::new(half.x, half.y, 0.0), DQuat::IDENTITY);
    let b = RADIUS / 2.0_f64.sqrt();
    ball(&mut sys, 2, 1.0, DVec3::new(-0.1, -b, 0.0), DVec3::new(1.0, 0.0, 0.0));
    contact(
        &mut sys,
        sphere(2),
        ContactGeometry::Box {
            marker: MarkerId(1),
            half_extents: half,
        },
        20.0,
        None,
        None,
    );
    ContactCase {
        name: "sphere_box_edge",
        system: sys,
        end: 0.15,
        hout: 5.0e-4,
        measure: |t| {
            let n = t.times.len();
            let v = t.rate(2, n - 21, n - 1);
            vec![("speed after (m/s)", v.length()), ("deflection (rad)", v.y.atan2(v.x))]
        },
        // MuJoCo 4.0.1: observed 2.7e-4 and 2.1e-4.
        tolerance: 1e-3,
        linearize_at: None,
        // Chrono 10.0.0: observed 1.6e-5 and 2.1e-5.
        chrono: Some(2e-4),
        same_law_only: &[],
    }
}

/// A ball spinning at 20 rad/s about the vertical on the ground, against a
/// spin friction of lever 2 mm: its spin falls linearly at `e·m·g/I`.
fn spinning_ball() -> ContactCase {
    let mut sys = System::new("spinning ball");
    gravity(&mut sys, -DVec3::Z);
    floor(&mut sys);
    let sag = STANDARD_GRAVITY / CONTACT_K;
    ball(&mut sys, 2, 1.0, DVec3::new(0.0, 0.0, RADIUS - sag), DVec3::ZERO);
    sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::new(0.0, 0.0, 20.0);
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "contact".into(),
        first: sphere(2),
        second: ContactGeometry::Plane { marker: MarkerId(1) },
        impact: Impact {
            stiffness: CONTACT_K,
            exponent: 1.0,
            damping: CONTACT_K.sqrt(),
            damping_depth: DAMPING_DEPTH,
        },
        friction: Some(ContactFriction {
            mu_static: 0.5,
            mu_dynamic: 0.5,
            stiction_velocity: 1.0e-3,
            friction_velocity: 1.0e-3,
            rolling: None,
            spin: Some(FrictionCouple {
                lever: 2.0e-3,
                transition: 1.0e-2,
            }),
        }),
    })
    .unwrap();
    ContactCase {
        name: "spinning_ball",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| {
            let n = t.times.len();
            // Summed per output step: the ball turns by more than π.
            let turned: f64 = (1..n).map(|k| t.turn(2, k - 1, k).z).sum();
            let rate = t.turn(2, n - 2, n - 1).z / (t.times[n - 1] - t.times[n - 2]);
            vec![("angle turned (rad)", turned), ("spin at the end (rad/s)", rate)]
        },
        // MuJoCo 4.0.1: observed 2.6e-5 and 3.2e-6.
        tolerance: 1.5e-3,
        linearize_at: None,
        // Chrono 10.0.0 (NSC): observed 1.3e-5 and 1.5e-5.
        chrono: Some(2e-4),
        same_law_only: &[],
    }
}

/// The slide of a box's top face measured along X: the distance and the
/// time to 90 % of it.
fn slide(t: &Track, body: u64) -> Vec<(&'static str, f64)> {
    let x: Vec<f64> = t.bodies[&body].iter().map(|p| p.x - t.bodies[&body][0].x).collect();
    let distance = *x.last().unwrap();
    let k = x.iter().position(|v| *v >= 0.9 * distance).unwrap();
    let t90 = t.times[k - 1]
        + (t.times[k] - t.times[k - 1]) * (0.9 * distance - x[k - 1]) / (x[k] - x[k - 1]);
    vec![("slide distance (m)", distance), ("time to 90 % of it (s)", t90)]
}

/// A capsule lying on a fixed box's top face slides along its axis to rest
/// from 1 m/s (μ = 0.3), on its two end spheres: `v₀²/(2·μ·g)`.
fn capsule_on_box() -> ContactCase {
    let mut sys = System::new("capsule on box");
    gravity(&mut sys, -DVec3::Z);
    ground(&mut sys);
    let (r, hl, m) = (0.03, 0.1, 1.0);
    let half = DVec3::new(0.5, 0.2, 0.1);
    marker(&mut sys, 1, 1, DVec3::new(0.3, 0.0, -half.z), DQuat::IDENTITY);
    // Two ends share the weight at rest; the axis (body Z) along world X.
    let sag = m * STANDARD_GRAVITY / (2.0 * CONTACT_K);
    let across = m * (3.0 * r * r + 4.0 * hl * hl) / 12.0;
    link(
        &mut sys,
        2,
        m,
        DVec3::ZERO,
        DVec3::new(across, across, 0.5 * m * r * r),
        DVec3::new(0.0, 0.0, r - sag),
        DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2),
    );
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    let critical = 2.0 * (CONTACT_K * m / 2.0).sqrt();
    contact(
        &mut sys,
        ContactGeometry::Capsule {
            marker: MarkerId(2),
            radius: r,
            half_length: hl,
        },
        ContactGeometry::Box {
            marker: MarkerId(1),
            half_extents: half,
        },
        0.5 * critical,
        Some(0.3),
        None,
    );
    ContactCase {
        name: "capsule_on_box",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| slide(t, 2),
        // MuJoCo 4.0.1: observed 1.0e-4 and 4.2e-4.
        tolerance: 2e-3,
        linearize_at: None,
        // Chrono 10.0.0: observed 8.4e-5 and 1.7e-4.
        chrono: Some(5e-4),
        same_law_only: &[],
    }
}

/// A box slides to rest on a fixed bigger box's top face from 1 m/s
/// (μ = 0.3), on the four corners of its clipped bottom face.
fn box_on_box() -> ContactCase {
    let mut sys = System::new("box on box");
    gravity(&mut sys, -DVec3::Z);
    ground(&mut sys);
    let below = DVec3::new(0.5, 0.3, 0.1);
    marker(&mut sys, 1, 1, DVec3::new(0.3, 0.0, -below.z), DQuat::IDENTITY);
    let (h, m) = (DVec3::new(0.1, 0.1, 0.05), 1.0);
    let inertia = DVec3::new(h.y * h.y + h.z * h.z, h.x * h.x + h.z * h.z, h.x * h.x + h.y * h.y) * m / 3.0;
    let sag = m * STANDARD_GRAVITY / (4.0 * CONTACT_K);
    link(&mut sys, 2, m, DVec3::ZERO, inertia, DVec3::new(0.0, 0.0, h.z - sag), DQuat::IDENTITY);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    let critical = 2.0 * (CONTACT_K * m / 4.0).sqrt();
    contact(
        &mut sys,
        ContactGeometry::Box {
            marker: MarkerId(2),
            half_extents: h,
        },
        ContactGeometry::Box {
            marker: MarkerId(1),
            half_extents: below,
        },
        0.5 * critical,
        Some(0.3),
        None,
    );
    ContactCase {
        name: "box_on_box",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: |t| slide(t, 2),
        // MuJoCo 4.0.1: observed 3.3e-4 and 7.9e-4.
        tolerance: 3e-3,
        linearize_at: None,
        // Chrono 10.0.0: observed 4.8e-5 and 9.6e-5.
        chrono: Some(3e-4),
        same_law_only: &[],
    }
}

/// A ball meets a plane at 1 m/s through an undamped Hertzian contact
/// (`e = 3/2`), no gravity. MuJoCo's contact is linear, so it is mapped
/// energy-equivalently at the impact's peak penetration
/// `((e + 1)·m·v²/(2k))^(1/(e + 1))`: both engines rebound at the arrival
/// speed and reach the same peak; their contact durations differ by the
/// shapes of the laws (compared against Chrono only, whose Hertz law is
/// this one).
fn hertz_impact() -> ContactCase {
    let mut sys = System::new("hertz impact");
    floor(&mut sys);
    ball(&mut sys, 2, 1.0, DVec3::new(0.0, 0.0, RADIUS + 0.005), DVec3::new(0.0, 0.0, -1.0));
    let (k, e) = (1.0e7, 1.5);
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "contact".into(),
        first: sphere(2),
        second: ContactGeometry::Plane { marker: MarkerId(1) },
        impact: Impact {
            stiffness: k,
            exponent: e,
            damping: 0.0,
            damping_depth: DAMPING_DEPTH,
        },
        friction: None,
    })
    .unwrap();
    let peak = ((e + 1.0) * 1.0 / (2.0 * k)).powf(1.0 / (e + 1.0));
    ContactCase {
        name: "hertz_impact",
        system: sys,
        end: 0.02,
        // MuJoCo's output step must be a multiple of its 0.1 ms step.
        hout: 1.0e-4,
        measure: |t| {
            let n = t.times.len();
            let v_in = -t.rate(2, 0, 50).z;
            let v_out = t.rate(2, n - 51, n - 1).z;
            // The deepest sample, refined by the parabola through it and
            // its neighbours.
            let z: Vec<f64> = t.bodies[&2].iter().map(|p| p.z - RADIUS).collect();
            let k = (1..n - 1).min_by(|&a, &b| z[a].total_cmp(&z[b])).unwrap();
            let (zm, z0, zp) = (z[k - 1], z[k], z[k + 1]);
            let deepest = z0 - 0.125 * (zp - zm).powi(2) / (zp - 2.0 * z0 + zm);
            let (touch, leave) = t.below(2, |p| p.z - RADIUS);
            vec![
                ("restitution", v_out / v_in),
                ("peak penetration (m)", -deepest),
                ("contact duration (s)", leave - touch),
            ]
        },
        // MuJoCo 4.0.1: observed 7.5e-5 and 2.2e-5; the durations differ
        // by the laws (5.100 against 5.444 ms).
        tolerance: 5e-4,
        linearize_at: Some(peak),
        // Chrono 10.0.0: observed 2.1e-6, 1.4e-5 and 3.3e-5.
        chrono: Some(2e-4),
        same_law_only: &["contact duration (s)"],
    }
}

// ── Joint limits ────────────────────────────────────────────────────────

/// The slider's stop (m) and the two hinge stops (rad).
const SLIDER_STOP: f64 = 0.02;
const HINGE_STOP: f64 = -0.6;
const PENDULUM_STOP: f64 = -0.5;

/// A linear joint limit (`e = 1`) on joint 1, damped to ζ = 0.1 on
/// `inertia`, the coordinate's inertia.
fn linear_stop(sys: &mut System, slot: DriverSlot, lower: Option<f64>, upper: Option<f64>, k: f64, inertia: f64) {
    sys.add_force(ForceElement::JointLimit {
        id: ForceId(10),
        name: "stop".into(),
        joint: JointId(1),
        slot,
        lower,
        upper,
        impact: Impact {
            stiffness: k,
            exponent: 1.0,
            damping: 0.2 * (k * inertia).sqrt(),
            damping_depth: DAMPING_DEPTH,
        },
    })
    .unwrap();
}

/// The angle of `body`, turned about world Z from the identity.
fn yaw(t: &Track, body: u64) -> Vec<f64> {
    t.rotations[&body].iter().map(|q| 2.0 * q.z.atan2(q.w)).collect()
}

/// When `f` first goes negative and when it last is, each linear between
/// the samples around the crossing.
fn negative_span(times: &[f64], f: &[f64]) -> (f64, f64) {
    let first = f.iter().position(|x| *x < 0.0).expect("it goes below");
    let last = f.iter().rposition(|x| *x < 0.0).expect("it goes below");
    let cross = |i: usize, j: usize| times[i] + (times[j] - times[i]) * f[i] / (f[i] - f[j]);
    (cross(first - 1, first), cross(last, last + 1))
}

/// The extreme of sampled `f` over `range`, refined by the parabola through
/// the extreme sample and its neighbours (`sign` 1 for a maximum, −1 for a
/// minimum).
fn extreme(f: &[f64], range: std::ops::Range<usize>, sign: f64) -> f64 {
    let k = range.max_by(|&a, &b| (sign * f[a]).total_cmp(&(sign * f[b]))).unwrap();
    let (fm, f0, fp) = (f[k - 1], f[k], f[k + 1]);
    f0 - 0.125 * (fp - fm).powi(2) / (fp - 2.0 * f0 + fm)
}

/// A slider on a prismatic joint along X meets its end stop at 1 m/s, no
/// gravity: the restitution and the time on a linear stop damped to
/// ζ = 0.1 (Adams `BISTOP`; MuJoCo's joint range, Chrono's lock-joint
/// limit).
fn slider_stop() -> ContactCase {
    let mut sys = System::new("slider stop");
    ground(&mut sys);
    let along_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    link(&mut sys, 2, 1.0, DVec3::ZERO, DVec3::splat(0.01), DVec3::ZERO, DQuat::IDENTITY);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    marker(&mut sys, 1, 1, DVec3::ZERO, along_x);
    marker(&mut sys, 2, 2, DVec3::ZERO, along_x);
    joint(&mut sys, 1, JointKind::Prismatic, 1, 2);
    linear_stop(&mut sys, DriverSlot::Translation, None, Some(SLIDER_STOP), 1.0e4, 1.0);
    ContactCase {
        name: "slider_stop",
        system: sys,
        end: 0.1,
        hout: 1.0e-4,
        measure: |t| {
            let n = t.times.len();
            let v_in = t.rate(2, 0, 50).x;
            let v_out = t.rate(2, n - 51, n - 1).x;
            let gap: Vec<f64> = t.bodies[&2].iter().map(|p| SLIDER_STOP - p.x).collect();
            let (touch, leave) = negative_span(&t.times, &gap);
            vec![("restitution", -v_out / v_in), ("time on the stop (s)", leave - touch)]
        },
        // MuJoCo 4.0.1: observed 3.2e-4 and 4.5e-6.
        tolerance: 1e-3,
        linearize_at: None,
        // Chrono 10.0.0 (NSC, its lock-joint limit): observed 6.9e-5 and 5.4e-5.
        chrono: Some(3e-4),
        same_law_only: &[],
    }
}

/// An arm on a hinge about world Z, its centre of mass 0.3 m out and
/// authored at 0.4 rad, turns at −5 rad/s onto a stop at −0.6 rad, no
/// gravity: the restitution and the time on the stop (ζ = 0.1 on the
/// arm's inertia about the hinge). Checks the rotation's mapping — the
/// coordinate's zero, its sign, the inertia about the hinge.
fn hinge_stop() -> ContactCase {
    let mut sys = System::new("hinge stop");
    ground(&mut sys);
    let (m, d) = (1.0, 0.3);
    let inertia = DVec3::new(0.001, 0.01, 0.01);
    link(&mut sys, 2, m, DVec3::new(d, 0.0, 0.0), inertia, DVec3::ZERO, DQuat::from_rotation_z(0.4));
    sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::new(0.0, 0.0, -5.0);
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    linear_stop(&mut sys, DriverSlot::Rotation, Some(HINGE_STOP), None, 100.0, inertia.z + m * d * d);
    ContactCase {
        name: "hinge_stop",
        system: sys,
        end: 0.45,
        hout: 1.0e-4,
        measure: |t| {
            let n = t.times.len();
            let rate = |a: usize, b: usize| t.turn(2, a, b).z / (t.times[b] - t.times[a]);
            let angle = yaw(t, 2);
            let past: Vec<f64> = angle.iter().map(|a| a - HINGE_STOP).collect();
            let (touch, leave) = negative_span(&t.times, &past);
            vec![
                ("restitution", -rate(n - 51, n - 1) / rate(0, 50)),
                ("time on the stop (s)", leave - touch),
            ]
        },
        // MuJoCo 4.0.1: observed 1.0e-4 and 7.3e-7.
        tolerance: 5e-4,
        linearize_at: None,
        // Chrono 10.0.0 (NSC, its lock-joint limit): observed 2.6e-5 and 1.6e-5.
        chrono: Some(2e-4),
        same_law_only: &[],
    }
}

/// A pendulum released from horizontal under gravity swings onto a stop
/// at −0.5 rad (ζ = 0.1): how deep it goes past the stop, how long it
/// stays on it, and the apex it swings back up to. Gravity acts through
/// the stop, which MuJoCo's limit, an acceleration-level constraint,
/// cancels along the coordinate: compared against Chrono's penalty limit,
/// printed for MuJoCo.
fn pendulum_stop() -> ContactCase {
    let mut sys = System::new("pendulum stop");
    gravity(&mut sys, -DVec3::Y);
    ground(&mut sys);
    let (m, l) = (1.0, 0.3);
    let inertia = DVec3::new(0.01, 0.001, 0.01);
    link(
        &mut sys,
        2,
        m,
        DVec3::new(0.0, -l, 0.0),
        inertia,
        DVec3::ZERO,
        DQuat::from_rotation_z(std::f64::consts::FRAC_PI_2),
    );
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    linear_stop(&mut sys, DriverSlot::Rotation, Some(PENDULUM_STOP), None, 200.0, inertia.z + m * l * l);
    ContactCase {
        name: "pendulum_stop",
        system: sys,
        end: 0.8,
        hout: 1.0e-4,
        measure: |t| {
            let angle = yaw(t, 2);
            let past: Vec<f64> = angle.iter().map(|a| a - PENDULUM_STOP).collect();
            let (touch, leave) = negative_span(&t.times, &past);
            let on = t.times.iter().position(|s| *s > touch).unwrap();
            let off = t.times.iter().position(|s| *s > leave).unwrap();
            vec![
                ("deepest past the stop (rad)", PENDULUM_STOP - extreme(&angle, on..off, -1.0)),
                ("time on the stop (s)", leave - touch),
                ("apex after the bounce (rad)", extreme(&angle, off..angle.len() - 1, 1.0)),
            ]
        },
        // MuJoCo 4.0.1: 4.6e-2, 3.8e-2 and 6.7e-3, printed only — its limit
        // cancels gravity along the coordinate while on the stop.
        tolerance: 1e-3,
        linearize_at: None,
        // Chrono 10.0.0 (NSC, its lock-joint limit): observed 3.7e-5,
        // 2.4e-5 and 1.5e-5.
        chrono: Some(2e-4),
        same_law_only: &["deepest past the stop (rad)", "time on the stop (s)", "apex after the bounce (rad)"],
    }
}

/// The MJCF of a Tier C system. Without contact elements, exactly
/// [`write_mjcf`]. With them — which the exporter refuses, the two contact
/// models being different — the system without its contacts, plus the
/// M5-3 model mapping:
/// - each geometry a MuJoCo geom at its marker (sphere, capsule, box,
///   plane), colliding only through its explicit `<pair>`;
/// - a linear contact `N = k·d + c·ḋ` as MuJoCo's direct spring-damper
///   `solref = (−k/m, −c/m)`, `m` the reduced mass of the two bodies, at
///   impedance 0.9999 (`solimp`): the contact acceleration `−(k·d + c·ḋ)/m`
///   in both engines, MuJoCo's without the damping ramp at first touch and
///   without a load-dependent resting penetration;
/// - friction as `condim = 3` with the dynamic coefficient on elliptic
///   cones, its soft-constraint parameters the normal's (with a separate
///   fast `solreffriction` MuJoCo's contact chatters while friction is
///   saturated, the body hopping by millimetres); with spin
///   friction `condim = 4` and with rolling resistance `condim = 6`, their
///   levers as MuJoCo's torsional and rolling coefficients;
/// - a Hertzian contact `N = k·dᵉ` (`e ≠ 1`) approximately, as the linear
///   spring that stores the same energy at the penetration `linearize_at`:
///   `k_lin = 2·k·δᵉ⁻¹/(e + 1)`. MuJoCo has no power law to map it onto —
///   its spring term is `K·d(r)²·r` with the impedance `d` a power of the
///   penetration no lower than 1, so it reaches `rᵉ` only for `e ≥ 3`.
///   Matched at an impact's peak penetration, both engines store the impact
///   energy at the same depth; the contact durations then differ by the
///   shapes of the two laws (Hertz `e = 3/2`: `2.943·δ/v` against `π·δ/v`);
/// - a joint limit (linear) as the joint's `range` with the direct
///   `solreflimit = (−k/I, −c/I)`, `I` the body's inertia along the
///   coordinate, at impedance 0.9999. MuJoCo's coordinate is zero at the
///   exported pose and runs against this crate's when the child holds
///   marker 1, so the stops are shifted and turned to match; an open end
///   goes 1000 away. MuJoCo then enforces the coordinate's acceleration
///   `−(k·d + c·ḋ)/I` on the stop, which cancels any other load along the
///   coordinate there (gravity, say);
/// - a jointed body's initial velocity, which the exporter refuses, as
///   its joint's rate in the keyframe's `qvel`.
///
/// The limit and joint-rate mappings take a system with one joint,
/// between the ground and one free body.
pub fn mjcf(sys: &System, linearize_at: Option<f64>) -> Result<String, String> {
    let contacts: Vec<&ForceElement> = sys
        .forces
        .values()
        .filter(|f| f.contact_pair().is_some())
        .collect();
    let is_limit = |f: &ForceElement| matches!(f, ForceElement::JointLimit { .. });
    let mut bare = sys.clone();
    bare.forces.retain(|_, f| f.contact_pair().is_none() && !is_limit(f));
    // The export carries initial velocities on free bodies only; a jointed
    // body's goes in below as its joint's rate.
    let jointed = |b: BodyId| {
        sys.joints
            .values()
            .any(|j| [j.marker1, j.marker2].iter().any(|m| sys.markers[m].body == b))
    };
    let moving = sys.bodies.values().any(|b| {
        jointed(b.id) && (b.velocity != DVec3::ZERO || b.angular_velocity != DVec3::ZERO)
    });
    if moving {
        for b in bare.bodies.values_mut() {
            b.velocity = DVec3::ZERO;
            b.angular_velocity = DVec3::ZERO;
        }
    }
    let mut xml = write_mjcf(&bare).map_err(|e| e.to_string())?;
    if moving {
        let rate = single_joint(sys)?.rate;
        let key = format!("  <keyframe>\n    <key name=\"initial\" qvel=\"{rate}\"/>\n  </keyframe>\n</mujoco>");
        xml = xml.replacen("</mujoco>", &key, 1);
    }
    for element in sys.forces.values().filter(|f| is_limit(f)) {
        let ForceElement::JointLimit {
            joint,
            lower,
            upper,
            impact,
            ..
        } = element
        else {
            unreachable!()
        };
        if impact.exponent != 1.0 {
            return Err("MuJoCo's limit is a linear spring-damper".into());
        }
        let hinge = single_joint(sys)?;
        // MuJoCo's coordinate is this crate's less its value at the
        // exported pose, turned round when the child holds marker 1; an
        // open end goes far away.
        let far = 1.0e3;
        let ends = [
            lower.map_or(-far * hinge.sign, |l| hinge.sign * (l - hinge.start)),
            upper.map_or(far * hinge.sign, |u| hinge.sign * (u - hinge.start)),
        ];
        let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        let tag = format!("<joint name=\"j{}\" ", joint.0);
        if xml.matches(&tag).count() != 1 {
            return Err(format!("the export has no single joint j{}", joint.0));
        }
        let limit = format!(
            "<joint name=\"j{}\" limited=\"true\" range=\"{lo} {hi}\" solreflimit=\"{} {}\" solimplimit=\"0.9999 0.9999 0.001 0.5 2\" ",
            joint.0,
            -impact.stiffness / hinge.inertia,
            -impact.damping / hinge.inertia,
        );
        xml = xml.replacen(&tag, &limit, 1);
    }
    if contacts.is_empty() {
        return Ok(xml);
    }
    let replace = |xml: &mut String, from: &str, to: &str| -> Result<(), String> {
        if xml.matches(from).count() != 1 {
            return Err(format!("the export has no single `{from}`"));
        }
        *xml = xml.replacen(from, to, 1);
        Ok(())
    };
    replace(&mut xml, "<flag contact=\"disable\" energy=\"enable\"/>", "<flag energy=\"enable\"/>")?;
    replace(&mut xml, "<option timestep=", "<option cone=\"elliptic\" timestep=")?;
    let state = position_ic(sys, 0.0).map_err(|e| e.to_string())?;
    let mut pairs = String::new();
    let mut meshes = String::new();
    for element in contacts {
        let ForceElement::Contact {
            id,
            first,
            second,
            impact,
            friction,
            ..
        } = element
        else {
            unreachable!()
        };
        let stiffness = if impact.exponent == 1.0 {
            impact.stiffness
        } else {
            let depth = linearize_at.ok_or(format!(
                "contact {}: a Hertzian contact maps onto MuJoCo's only linearized at a penetration",
                id.0
            ))?;
            2.0 * impact.stiffness * depth.powf(impact.exponent - 1.0) / (impact.exponent + 1.0)
        };
        let mut inverse_mass = 0.0;
        for (k, g) in [first, second].into_iter().enumerate() {
            let name = format!("c{}_{}", id.0, k + 1);
            let marker = &sys.markers[&g.marker()];
            let body = &sys.bodies[&marker.body];
            let shape = match g {
                ContactGeometry::Sphere { radius, .. } => format!("type=\"sphere\" size=\"{radius}\""),
                ContactGeometry::Capsule {
                    radius,
                    half_length,
                    ..
                } => format!("type=\"capsule\" size=\"{radius} {half_length}\""),
                ContactGeometry::Box { half_extents: e, .. } => {
                    format!("type=\"box\" size=\"{} {} {}\"", e.x, e.y, e.z)
                }
                ContactGeometry::Cylinder {
                    radius,
                    half_length,
                    ..
                } => format!("type=\"cylinder\" size=\"{radius} {half_length}\""),
                ContactGeometry::Plane { .. } => "type=\"plane\" size=\"0 0 1\"".to_string(),
                // MuJoCo collides a mesh as its convex hull.
                ContactGeometry::Convex { vertices, .. } => {
                    let list: Vec<String> = vertices.iter().map(|p| format!("{} {} {}", p.x, p.y, p.z)).collect();
                    let _ = writeln!(meshes, "    <mesh name=\"{name}\" vertex=\"{}\"/>", list.join(" "));
                    format!("type=\"mesh\" mesh=\"{name}\"")
                }
                ContactGeometry::Mesh { .. } => {
                    return Err(format!(
                        "contact {}: MuJoCo collides a mesh as its convex hull, not as the mesh",
                        id.0
                    ))
                }
                ContactGeometry::Point { .. } => {
                    return Err(format!("contact {}: a point has no MuJoCo geom", id.0))
                }
                ContactGeometry::Profile { .. } => {
                    return Err(format!("contact {}: a cam profile has no MuJoCo geom", id.0))
                }
            };
            // The marker in its body's frame; a grounded body is the world.
            let (pos, quat, parent) = if body.grounded {
                let (t, r) = state.body_pose(body.id).unwrap();
                (t + r * marker.translation, r * marker.rotation, "  <worldbody>\n".to_string())
            } else {
                inverse_mass += 1.0 / body.mass_kg;
                let open = xml
                    .lines()
                    .find(|l| l.trim_start().starts_with(&format!("<body name=\"b{}\" ", body.id.0)))
                    .ok_or(format!("body {} is not in the export", body.id.0))?;
                (marker.translation, marker.rotation, format!("{open}\n"))
            };
            let indent = " ".repeat(parent.len() - parent.trim_start().len() + 2);
            let geom = format!(
                "{indent}<geom name=\"{name}\" {shape} pos=\"{} {} {}\" quat=\"{} {} {} {}\" contype=\"0\" conaffinity=\"0\"/>\n",
                pos.x, pos.y, pos.z, quat.w, quat.x, quat.y, quat.z
            );
            replace(&mut xml, &parent, &format!("{parent}{geom}"))?;
        }
        let m = 1.0 / inverse_mass;
        let friction = match friction {
            Some(f) => {
                let lever = |c: Option<FrictionCouple>| c.map_or(0.0, |c| c.lever);
                let (spin, roll) = (lever(f.spin), lever(f.rolling));
                let condim = if f.rolling.is_some() {
                    6
                } else if f.spin.is_some() {
                    4
                } else {
                    3
                };
                format!(
                    " condim=\"{condim}\" friction=\"{0} {0} {spin} {roll} {roll}\"",
                    f.mu_dynamic
                )
            }
            None => " condim=\"1\"".to_string(),
        };
        let _ = writeln!(
            pairs,
            "    <pair geom1=\"c{0}_1\" geom2=\"c{0}_2\"{friction} solref=\"{1} {2}\" solimp=\"0.9999 0.9999 0.001 0.5 2\"/>",
            id.0,
            -stiffness / m,
            -impact.damping / m
        );
    }
    replace(&mut xml, "</mujoco>", &format!("  <contact>\n{pairs}  </contact>\n</mujoco>"))?;
    if !meshes.is_empty() {
        replace(&mut xml, "  <worldbody>\n", &format!("  <asset>\n{meshes}  </asset>\n  <worldbody>\n"))?;
        // A face on a face: several points, not GJK's one.
        replace(&mut xml, "<flag energy=\"enable\"/>", "<flag energy=\"enable\" multiccd=\"enable\"/>")?;
    }
    Ok(xml)
}

/// The one joint of a system with one joint, between the ground and a free
/// body, as MuJoCo sees it; the joint-limit and keyframe mappings of
/// [`mjcf`] take no more.
struct Single {
    /// Turns this crate's coordinate into MuJoCo's: −1 when the child
    /// holds marker 1.
    sign: f64,
    /// This crate's coordinate at the exported pose (MuJoCo's zero).
    start: f64,
    /// The body's inertia along the coordinate (about the hinge, or its
    /// mass on a slide).
    inertia: f64,
    /// MuJoCo's initial `qvel`: the child's rate about or along its
    /// marker's Z.
    rate: f64,
}

fn single_joint(sys: &System) -> Result<Single, String> {
    let mut joints = sys.joints.values();
    let (Some(j), None) = (joints.next(), joints.next()) else {
        return Err("the joint-limit and joint-rate mapping takes a system with one joint".into());
    };
    let free = |m: MarkerId| !sys.bodies[&sys.markers[&m].body].grounded;
    let (child, sign) = match (free(j.marker1), free(j.marker2)) {
        (false, true) => (j.marker2, 1.0),
        (true, false) => (j.marker1, -1.0),
        _ => return Err(format!("joint {}: the mapping takes one free body on the ground", j.id.0)),
    };
    let state = position_ic(sys, 0.0).map_err(|e| e.to_string())?;
    let world = |m: MarkerId| {
        let marker = &sys.markers[&m];
        let (t, r) = state.body_pose(marker.body).unwrap();
        (t + r * marker.translation, r * marker.rotation)
    };
    let body = &sys.bodies[&sys.markers[&child].body];
    let (t, r) = state.body_pose(body.id).unwrap();
    let (p, frame) = world(child);
    let axis = frame * DVec3::Z;
    match j.kind {
        JointKind::Revolute => {
            let turn = DMat3::from_quat(r);
            let about_com = turn * body.inertia_com * turn.transpose();
            let arm = t + r * body.com - p;
            Ok(Single {
                sign,
                start: state.joint_angle(j.id).unwrap_or_default(),
                inertia: axis.dot(about_com * axis) + body.mass_kg * axis.cross(arm).length_squared(),
                rate: body.angular_velocity.dot(axis),
            })
        }
        JointKind::Prismatic => {
            let ((p1, r1), (p2, _)) = (world(j.marker1), world(j.marker2));
            Ok(Single {
                sign,
                start: (p2 - p1).dot(r1 * DVec3::Z),
                inertia: body.mass_kg,
                rate: (body.velocity + body.angular_velocity.cross(p - t)).dot(axis),
            })
        }
        other => Err(format!("joint {}: a {other:?} joint is not mapped", j.id.0)),
    }
}

/// The Chrono scene of a Tier C system (`run_chrono.py`): JSON with the
/// gravity; every free body (mass, centre of mass and principal inertia
/// about it in the body frame, the body origin's initial pose and
/// velocities, world frame); the joints (revolute, prismatic, spherical:
/// both markers' world frames at the start); the springs (a joint's
/// spring-damper on its coordinate, a spring-damper between two points);
/// the joint limits (linear stops on a joint coordinate); and the contacts (their two geometries — on a free body in that body's
/// frame, on the ground in the world —, the `IMPACT` law, the dynamic
/// friction coefficient and the rolling and spin levers). Chrono's SMC
/// contact takes a contact as is: the linear law as its Hooke model,
/// `e = 3/2` as its Hertz model; a scene with rolling or spin friction runs
/// in Chrono's NSC contact, which alone has them (the runner says how).
/// Refused: drivers, other joint kinds, inertia off the body axes, points,
/// exponents other than 1 and 3/2, preloads, a joint spring's free value,
/// and the other force elements — joint friction among them: Chrono has
/// no joint friction, and a scripted torque would restate this crate's law.
pub fn chrono_scene(sys: &System) -> Result<String, String> {
    chrono_scene_with(sys, None)
}

/// [`chrono_scene`], a mesh's pressure law turned into a Chrono point's:
/// its stiffness and damping times `area`, the area a point stands for
/// ([`mesh_cases`]).
pub fn chrono_scene_with(sys: &System, area: Option<f64>) -> Result<String, String> {
    use serde_json::{json, Value};
    let v = |v: DVec3| json!([v.x, v.y, v.z]);
    let q = |q: DQuat| json!([q.w, q.x, q.y, q.z]);
    let state = position_ic(sys, 0.0).map_err(|e| e.to_string())?;
    if !sys.drivers.is_empty() {
        return Err("drivers are not in the Chrono scene".into());
    }
    let owner = |body: BodyId| -> Value {
        if sys.bodies[&body].grounded {
            Value::Null
        } else {
            json!(format!("b{}", body.0))
        }
    };
    // A marker's world frame at the start, with its body.
    let placed = |m: MarkerId| -> Value {
        let marker = &sys.markers[&m];
        let (t, r) = state.body_pose(marker.body).unwrap();
        json!({
            "body": owner(marker.body),
            "position": v(t + r * marker.translation),
            "rotation": q(r * marker.rotation),
        })
    };
    let mut bodies = Vec::new();
    for body in sys.bodies.values().filter(|b| !b.grounded) {
        let i = body.inertia_com;
        let diagonal = i.x_axis.y == 0.0 && i.x_axis.z == 0.0 && i.y_axis.z == 0.0;
        if !diagonal {
            return Err(format!("body {}: the Chrono scene takes the inertia on the body axes", body.id.0));
        }
        let (t, r) = state.body_pose(body.id).unwrap();
        bodies.push(json!({
            "name": format!("b{}", body.id.0),
            "mass": body.mass_kg,
            "com": v(body.com),
            "inertia": v(DVec3::new(i.x_axis.x, i.y_axis.y, i.z_axis.z)),
            "position": v(t),
            "rotation": q(r),
            "velocity": v(body.velocity),
            "angular_velocity": v(body.angular_velocity),
        }));
    }
    let mut joints = Vec::new();
    for joint in sys.joints.values().filter(|j| !j.suppressed) {
        let kind = match joint.kind {
            JointKind::Revolute => "revolute",
            JointKind::Prismatic => "prismatic",
            JointKind::Spherical => "spherical",
            other => return Err(format!("joint {}: {other:?} is not in the Chrono scene", joint.id.0)),
        };
        joints.push(json!({
            "id": joint.id.0,
            "kind": kind,
            "first": placed(joint.marker1),
            "second": placed(joint.marker2),
        }));
    }
    let mut springs = Vec::new();
    let mut limits = Vec::new();
    let mut contacts = Vec::new();
    for element in sys.forces.values() {
        match element {
            ForceElement::JointLimit {
                id,
                joint,
                slot,
                lower,
                upper,
                impact,
                ..
            } => {
                if impact.exponent != 1.0 {
                    return Err(format!("limit {}: Chrono's lock-joint limit is a linear spring-damper", id.0));
                }
                limits.push(json!({
                    "joint": joint.0,
                    "slot": match slot {
                        DriverSlot::Rotation => "rotation",
                        DriverSlot::Translation => "translation",
                    },
                    "lower": lower,
                    "upper": upper,
                    "stiffness": impact.stiffness,
                    "damping": impact.damping,
                }));
            }
            ForceElement::JointSpringDamper {
                id,
                joint,
                slot,
                stiffness,
                damping,
                free_value,
                preload,
                ..
            } => {
                if *free_value != 0.0 || *preload != 0.0 {
                    return Err(format!("force {}: a joint spring relaxed at its zero, without preload", id.0));
                }
                springs.push(json!({
                    "kind": "joint",
                    "joint": joint.0,
                    "slot": match slot {
                        DriverSlot::Rotation => "rotation",
                        DriverSlot::Translation => "translation",
                    },
                    "stiffness": stiffness,
                    "damping": damping,
                }));
            }
            ForceElement::SpringDamper {
                id,
                marker1,
                marker2,
                stiffness,
                damping,
                free_length,
                preload,
                ..
            } => {
                if *preload != 0.0 {
                    return Err(format!("force {}: a spring without preload", id.0));
                }
                springs.push(json!({
                    "kind": "points",
                    "first": placed(*marker1),
                    "second": placed(*marker2),
                    "stiffness": stiffness,
                    "damping": damping,
                    "free_length": free_length,
                }));
            }
            ForceElement::Contact {
                id,
                first,
                second,
                impact,
                friction,
                ..
            } => {
                if impact.exponent != 1.0 && impact.exponent != 1.5 {
                    return Err(format!("contact {}: Chrono's SMC laws are linear (Hooke) and e = 3/2 (Hertz)", id.0));
                }
                let mut geometries = Vec::new();
                for g in [first, second] {
                    let marker = &sys.markers[&g.marker()];
                    let body = &sys.bodies[&marker.body];
                    let (at, rotation) = if body.grounded {
                        let (t, r) = state.body_pose(body.id).unwrap();
                        (t + r * marker.translation, r * marker.rotation)
                    } else {
                        (marker.translation, marker.rotation)
                    };
                    let mut geometry = match g {
                        ContactGeometry::Sphere { radius, .. } => json!({"shape": "sphere", "radius": radius}),
                        ContactGeometry::Capsule {
                            radius,
                            half_length,
                            ..
                        } => json!({"shape": "capsule", "radius": radius, "half_length": half_length}),
                        ContactGeometry::Box { half_extents, .. } => {
                            json!({"shape": "box", "half_extents": v(*half_extents)})
                        }
                        ContactGeometry::Cylinder {
                            radius,
                            half_length,
                            ..
                        } => json!({"shape": "cylinder", "radius": radius, "half_length": half_length}),
                        ContactGeometry::Plane { .. } => json!({"shape": "plane"}),
                        ContactGeometry::Convex { vertices, .. } => {
                            json!({"shape": "convex", "vertices": vertices.iter().map(|p| v(*p)).collect::<Vec<_>>()})
                        }
                        ContactGeometry::Mesh {
                            vertices, triangles, ..
                        } => json!({
                            "shape": "mesh",
                            "vertices": vertices.iter().map(|p| v(*p)).collect::<Vec<_>>(),
                            "triangles": triangles,
                        }),
                        ContactGeometry::Point { .. } => {
                            return Err(format!("contact {}: a point has no Chrono shape", id.0))
                        }
                        // Chrono's 2D path (run_chrono.py); a sphere against it
                        // becomes a 2D disc there.
                        ContactGeometry::Profile { segments, .. } => json!({"shape": "profile", "segments": segments}),
                    };
                    geometry["body"] = owner(body.id);
                    geometry["position"] = v(at);
                    geometry["rotation"] = q(rotation);
                    geometries.push(geometry);
                }
                // A mesh's law is a pressure: a Chrono point's is it times
                // the area the point stands for.
                let meshed = [first, second].iter().any(|g| matches!(g, ContactGeometry::Mesh { .. }));
                let scale = match (meshed, area) {
                    (false, _) => 1.0,
                    (true, Some(area)) => area,
                    (true, None) => return Err(format!("contact {}: a mesh's pressure needs the area a Chrono point stands for", id.0)),
                };
                contacts.push(json!({
                    "geometries": geometries,
                    "stiffness": impact.stiffness * scale,
                    "exponent": impact.exponent,
                    "damping": impact.damping * scale,
                    "mu": friction.map(|f| f.mu_dynamic),
                    "rolling": friction.and_then(|f| f.rolling).map(|c| c.lever),
                    "spin": friction.and_then(|f| f.spin).map(|c| c.lever),
                }));
            }
            other => {
                return Err(format!(
                    "force {} ({}) is not in the Chrono scene",
                    other.id().0,
                    other.name()
                ))
            }
        }
    }
    let scene = json!({
        "gravity": v(sys.gravity.unwrap_or(DVec3::ZERO)),
        "bodies": bodies,
        "joints": joints,
        "springs": springs,
        "limits": limits,
        "contacts": contacts,
    });
    Ok(serde_json::to_string_pretty(&scene).unwrap() + "\n")
}

/// The cam cases: a flywheel cam (body 2) turning freely on a revolute
/// about world Z, a roller follower (body 3) on a prismatic along world Y
/// pressed on it by gravity. Only Chrono has a contact for them (its 2D
/// paths, `run_chrono.py`); MuJoCo has no cam geometry.
pub fn cam_cases() -> Vec<ContactCase> {
    use Follower::*;
    vec![
        cam_case("cam_eccentric_roller", eccentric_cam(), 0.03, Roller, 5e-6),
        cam_case("cam_tangent_roller", tangent_cam(), 0.04, Roller, 5e-5),
        cam_case("cam_eccentric_flat", eccentric_cam(), 0.03, Flat, 5e-6),
        cam_case("cam_arc_flat", arc_cam(), 0.04, Flat, 5e-6),
        geneva(),
    ]
}

/// A Geneva drive: a flywheel crank (body 2) turning freely about
/// `(−C, 0)` carries a pin (a circle profile) at radius `a`, centres
/// `C = a·√2` apart; the pin enters a slot of a four-slot wheel (body 3,
/// free about the origin, slots 50 µm wider than the pin, its rim of
/// radius `a` between them) and turns it a quarter turn back. Both are
/// profiles, so it is two of Chrono's 2D paths against each other, as the
/// cams are; the pin as a NURBS too (`with_nurbs_cams`).
fn geneva() -> ContactCase {
    use glam::DVec2;
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};
    let (a, pin, k) = (0.05, 0.005, 1.0e6);
    let centres = a * 2.0_f64.sqrt();
    let mut sys = System::new("geneva");
    ground(&mut sys);
    link(&mut sys, 2, 2.0, DVec3::ZERO, DVec3::new(0.005, 0.005, 0.01), DVec3::new(-centres, 0.0, 0.0), DQuat::from_rotation_z(GENEVA_START));
    sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::new(0.0, 0.0, GENEVA_RATE);
    link(&mut sys, 3, 0.2, DVec3::ZERO, DVec3::splat(1.0e-4), DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 1, 1, DVec3::new(-centres, 0.0, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 4, 3, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    // The wheel's slots, half-width `half`, down to radius 0.012; its rim
    // between them.
    let half = pin + 25.0e-6;
    let reach = (a * a - half * half).sqrt();
    let edge = (half / a).asin();
    let mut wheel = Vec::new();
    for s in 0..4 {
        let theta = FRAC_PI_4 + s as f64 * FRAC_PI_2;
        let u = DVec2::new(theta.cos(), theta.sin());
        let v = DVec2::new(-u.y, u.x);
        let (p1, p2, p3, p4) = (reach * u - half * v, 0.012 * u - half * v, 0.012 * u + half * v, reach * u + half * v);
        wheel.push(ProfileSegment::line(p1, p2));
        wheel.push(ProfileSegment::line(p2, p3));
        wheel.push(ProfileSegment::line(p3, p4));
        wheel.push(ProfileSegment::arc(DVec2::ZERO, a, theta + edge, theta + FRAC_PI_2 - edge));
    }
    // The wheel's inertia as a mass at the pin's mean radius from its axis.
    let at_pin = 1.0e-4 / (0.03 * 0.03);
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "pin in slot".into(),
        first: ContactGeometry::Profile {
            marker: MarkerId(2),
            segments: vec![ProfileSegment::circle(DVec2::new(a, 0.0), pin)],
        },
        second: ContactGeometry::Profile {
            marker: MarkerId(4),
            segments: wheel,
        },
        impact: Impact {
            stiffness: k,
            exponent: 1.0,
            damping: 2.0 * 0.2 * (k * at_pin).sqrt(),
            damping_depth: 1.0e-9,
        },
        friction: None,
    })
    .unwrap();
    ContactCase {
        name: "geneva",
        system: sys,
        end: 0.5,
        hout: 1.0e-3,
        measure: geneva_index,
        tolerance: 0.0,
        linearize_at: None,
        chrono: Some(2e-4),
        same_law_only: &[],
    }
}

/// The Geneva crank's angle at the start (the pin 0.2 rad short of its
/// slot) and its turning speed (rad/s).
const GENEVA_START: f64 = -std::f64::consts::FRAC_PI_4 - 0.2;
const GENEVA_RATE: f64 = 2.0 * std::f64::consts::PI;

/// The Geneva wheel's angle where the crank has turned to the middle of
/// the pin's travel in the slot and to its exit, its highest rate (through
/// the parabola on the samples about it), and the crank's own turn at the
/// end (what the wheel took out of it and gave back). Not when the rate
/// peaks: at mid-travel the pin crosses the slot's clearance to the other
/// flank, the wheel coasting meanwhile, so the peak is flat.
fn geneva_index(t: &Track) -> Vec<(&'static str, f64)> {
    use std::f64::consts::FRAC_PI_4;
    let turned = |body: u64| -> Vec<f64> {
        let mut angle = 0.0;
        std::iter::once(0.0)
            .chain((1..t.times.len()).map(|k| {
                angle += t.turn(body, k - 1, k).z;
                angle
            }))
            .collect()
    };
    let (crank, wheel) = (turned(2), turned(3));
    let at_crank = |target: f64| {
        let k = crank.iter().position(|c| *c >= target).expect("the crank turns that far");
        let s = (target - crank[k - 1]) / (crank[k] - crank[k - 1]);
        wheel[k - 1] + s * (wheel[k] - wheel[k - 1])
    };
    let rate: Vec<f64> = (1..t.times.len()).map(|k| (wheel[k] - wheel[k - 1]) / (t.times[k] - t.times[k - 1])).collect();
    let top = (1..rate.len() - 1).max_by(|&a, &b| rate[a].abs().total_cmp(&rate[b].abs())).unwrap();
    let (r0, r1, r2) = (rate[top - 1].abs(), rate[top].abs(), rate[top + 1].abs());
    let s = 0.5 * (r0 - r2) / (r0 - 2.0 * r1 + r2);
    vec![
        ("wheel at mid-travel", at_crank(-GENEVA_START)),
        ("wheel at exit", at_crank(-GENEVA_START + FRAC_PI_4)),
        ("peak wheel rate", r1 - 0.25 * (r0 - r2) * s),
        ("crank turn", *crank.last().unwrap()),
    ]
}

/// `sys` with each roller (a sphere on a cam profile) drawn as a circle
/// profile of its radius on its marker; `None` if it has no roller.
pub fn with_profile_rollers(sys: &System) -> Option<System> {
    let mut out = sys.clone();
    let mut any = false;
    for force in out.forces.values_mut() {
        if let ForceElement::Contact { first, second, .. } = force {
            let cam = matches!(first, ContactGeometry::Profile { .. }) || matches!(second, ContactGeometry::Profile { .. });
            for g in [first, second] {
                if let (true, ContactGeometry::Sphere { marker, radius }) = (cam, &*g) {
                    *g = ContactGeometry::Profile {
                        marker: *marker,
                        segments: vec![ProfileSegment::circle(glam::DVec2::ZERO, *radius)],
                    };
                    any = true;
                }
            }
        }
    }
    any.then_some(out)
}

/// What rides on a cam case's cam: a roller of radius [`ROLLER`] centred
/// on the follower's origin, or a flat face through it, looking down.
#[derive(Clone, Copy)]
pub enum Follower {
    Roller,
    Flat,
}

/// A circular-arc cam: the tangent cam's base circle (0.04 about the
/// axis) and nose circle (0.015 at 0.05) joined by convex flank arcs of
/// radius 0.08, each internally tangent to both. It is arcs only, so
/// Chrono's 2D contact takes it against a flat face's segment. Each tangent
/// point lies on the line through the two centres, so neighbouring arcs
/// share their end angles.
pub fn arc_cam() -> Vec<ProfileSegment> {
    use glam::DVec2;
    let (rb, rn, d, rho): (f64, f64, f64, f64) = (0.04, 0.015, 0.05, 0.08);
    // The flank centres: |c| = ρ − R_b and |c − N| = ρ − R_n.
    let x = (d * d - (rho - rn).powi(2) + (rho - rb).powi(2)) / (2.0 * d);
    let y = ((rho - rb).powi(2) - x * x).sqrt();
    let (upper, lower, nose) = (DVec2::new(x, -y), DVec2::new(x, y), DVec2::new(d, 0.0));
    let angle = |v: DVec2| v.y.atan2(v.x);
    let (to_base_upper, to_nose_upper) = (angle(-upper), angle(nose - upper));
    let (to_base_lower, to_nose_lower) = (angle(-lower), angle(nose - lower));
    vec![
        ProfileSegment::arc(DVec2::ZERO, rb, to_base_upper, to_base_lower),
        ProfileSegment::arc(lower, rho, to_base_lower, to_nose_lower),
        ProfileSegment::arc(nose, rn, to_nose_lower, to_nose_upper),
        ProfileSegment::arc(upper, rho, to_nose_upper, to_base_upper),
    ]
}

/// The cams' turning speed at the start (rad/s), the roller's radius.
const CAM_RATE: f64 = 10.0;
const ROLLER: f64 = 0.01;

/// A circle of radius 0.04 about (0, −0.01): the roller starts at its
/// lowest.
fn eccentric_cam() -> Vec<ProfileSegment> {
    vec![ProfileSegment::circle(glam::DVec2::new(0.0, -0.01), 0.04)]
}

/// The circle about `center` of radius `r` drawn as a closed rational
/// quadratic spline: nine control points round its square, the corners
/// weighted `√2/2`, four pieces. It is the circle exactly, through gcs's
/// general curve code rather than the circle's closed form.
pub fn nurbs_circle(center: glam::DVec2, r: f64) -> ProfileSegment {
    let corners = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0)];
    let points: Vec<glam::DVec2> =
        corners.iter().map(|&(x, y)| center + r * glam::DVec2::new(x as f64, y as f64)).collect();
    let h = 0.5_f64.sqrt();
    let spline = multibody::gcs::Spline {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0],
        weights: vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0],
    };
    ProfileSegment::spline(spline, &points)
}

/// `sys` with each cam profile that is one circle drawn as its NURBS
/// ([`nurbs_circle`]); `None` if it has no such profile.
pub fn with_nurbs_cams(sys: &System) -> Option<System> {
    let mut out = sys.clone();
    let mut any = false;
    for force in out.forces.values_mut() {
        if let ForceElement::Contact { first, second, .. } = force {
            for g in [first, second] {
                if let ContactGeometry::Profile { segments, .. } = g {
                    if let [circle] = segments.as_slice() {
                        if circle.kind == multibody::gcs::EntityKind::Circle {
                            let p = &circle.params;
                            *segments = vec![nurbs_circle(glam::DVec2::new(p[0], p[1]), p[2])];
                            any = true;
                        }
                    }
                }
            }
        }
    }
    any.then_some(out)
}

/// A tangent cam: a base circle of radius 0.04 about the axis and a nose
/// circle of radius 0.015 at 0.05, joined by their outer tangents, counter-
/// clockwise end to end (as the Chrono runner takes it).
fn tangent_cam() -> Vec<ProfileSegment> {
    use glam::DVec2;
    let (rb, rn, d): (f64, f64, f64) = (0.04, 0.015, 0.05);
    let beta = ((rb - rn) / d).acos();
    let at = |c: DVec2, r: f64, a: f64| c + r * DVec2::new(a.cos(), a.sin());
    let nose = DVec2::new(d, 0.0);
    vec![
        ProfileSegment::arc(DVec2::ZERO, rb, beta, 2.0 * std::f64::consts::PI - beta),
        ProfileSegment::line(at(DVec2::ZERO, rb, -beta), at(nose, rn, -beta)),
        ProfileSegment::arc(nose, rn, -beta, beta),
        ProfileSegment::line(at(nose, rn, beta), at(DVec2::ZERO, rb, beta)),
    ]
}

/// `lift` is the cam's height under the follower at the start, where the
/// follower is at rest; `tolerance` the relative difference allowed against
/// Chrono. The damping sets in over a nanometre: Chrono's damps from first
/// touch, which matters where the tangent cam throws the roller off its
/// nose and catches it again (README).
fn cam_case(
    name: &'static str,
    segments: Vec<ProfileSegment>,
    lift: f64,
    follower_kind: Follower,
    tolerance: f64,
) -> ContactCase {
    let (k, follower) = (1.0e6, 0.5);
    let mut sys = System::new(name);
    gravity(&mut sys, -DVec3::Y);
    ground(&mut sys);
    link(&mut sys, 2, 2.0, DVec3::ZERO, DVec3::new(0.01, 0.01, 0.02), DVec3::ZERO, DQuat::IDENTITY);
    sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::new(0.0, 0.0, CAM_RATE);
    // The follower starts at rest on its contact.
    let reach = match follower_kind {
        Follower::Roller => ROLLER,
        Follower::Flat => 0.0,
    };
    let start = lift + reach - follower * STANDARD_GRAVITY / k;
    link(&mut sys, 3, follower, DVec3::ZERO, DVec3::splat(0.001), DVec3::new(0.0, start, 0.0), DQuat::IDENTITY);
    let along_y = DQuat::from_rotation_x(-std::f64::consts::FRAC_PI_2);
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 1, DVec3::ZERO, along_y);
    marker(&mut sys, 4, 3, DVec3::ZERO, along_y);
    // A flat face looks down: the marker's Z (its outward normal) onto −Y.
    let face = match follower_kind {
        Follower::Roller => DQuat::IDENTITY,
        Follower::Flat => DQuat::from_rotation_x(std::f64::consts::FRAC_PI_2),
    };
    marker(&mut sys, 5, 3, DVec3::ZERO, face);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Prismatic, 3, 4);
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "cam".into(),
        first: ContactGeometry::Profile {
            marker: MarkerId(2),
            segments,
        },
        second: match follower_kind {
            Follower::Roller => ContactGeometry::Sphere {
                marker: MarkerId(5),
                radius: ROLLER,
            },
            Follower::Flat => ContactGeometry::Plane { marker: MarkerId(5) },
        },
        impact: Impact {
            stiffness: k,
            exponent: 1.0,
            damping: 2.0 * 0.3 * (k * follower).sqrt(),
            damping_depth: 1.0e-9,
        },
        friction: None,
    })
    .unwrap();
    ContactCase {
        name,
        system: sys,
        end: 0.7,
        hout: 1.0e-3,
        measure: cam_lift,
        tolerance: 0.0,
        linearize_at: None,
        chrono: Some(tolerance),
        same_law_only: &[],
    }
}

/// The follower's highest lift (through the parabola on the samples about
/// it) and when it is reached, when it falls back through the middle of its
/// travel, where it ends (at rest on the base circle), and when the cam has
/// turned once. The lowest lift is not compared: the tangent cam throws the
/// roller off its nose, and the landing's depth depends on how the damping
/// sets in (README).
fn cam_lift(t: &Track) -> Vec<(&'static str, f64)> {
    let y: Vec<f64> = t.bodies[&3].iter().map(|p| p.y).collect();
    let vertex = |k: usize| {
        let (a, b, c) = (y[k - 1], y[k], y[k + 1]);
        let s = 0.5 * (a - c) / (a - 2.0 * b + c);
        let h = t.times[k + 1] - t.times[k];
        (t.times[k] + s * h, b - 0.25 * (a - c) * s)
    };
    let inner = 1..y.len() - 1;
    let top = inner.clone().max_by(|&a, &b| y[a].total_cmp(&y[b])).unwrap();
    let (peak_time, peak) = vertex(top);
    let low = y.iter().copied().fold(f64::INFINITY, f64::min);
    let middle = 0.5 * (peak + low);
    let fall = (top..y.len() - 1)
        .find(|&k| y[k] >= middle && y[k + 1] < middle)
        .map(|k| t.times[k] + (t.times[k + 1] - t.times[k]) * (y[k] - middle) / (y[k] - y[k + 1]))
        .unwrap_or(f64::NAN);
    let mut angle = 0.0;
    let mut turn_time = f64::NAN;
    for k in 1..t.times.len() {
        let step = t.turn(2, k - 1, k).z;
        if angle + step >= 2.0 * std::f64::consts::PI {
            let s = (2.0 * std::f64::consts::PI - angle) / step;
            turn_time = t.times[k - 1] + s * (t.times[k] - t.times[k - 1]);
            break;
        }
        angle += step;
    }
    vec![
        ("peak lift", peak),
        ("peak time", peak_time),
        ("fall time", fall),
        ("final lift", *y.last().unwrap()),
        ("turn time", turn_time),
    ]
}

/// A MuJoCo reference: per body `b{id}`, per output time
/// `[x, y, z, qw, qx, qy, qz]` of the body frame; per time
/// `[potential, kinetic]` energy.
#[derive(Debug, serde::Serialize, serde::Deserialize)]
pub struct Reference {
    pub source: String,
    pub times: Vec<f64>,
    pub bodies: std::collections::BTreeMap<String, Vec<Vec<f64>>>,
    pub energy: Vec<Vec<f64>>,
}

/// A Tier C modal case: a tree system authored at rest at one of its
/// static equilibria, so its MJCF export starts there. MuJoCo's
/// linearization about that pose (`run_mujoco_modal.py`) is compared
/// eigenvalue by eigenvalue with [`modal_analysis`].
pub struct ModalCase {
    pub name: &'static str,
    pub system: System,
    /// Worst eigenvalue deviation allowed, relative to the spectral radius.
    pub tolerance: f64,
}

pub fn modal_cases() -> Vec<ModalCase> {
    vec![
        at_rest("modal_double_pendulum", double_pendulum().system, 1e-12),
        at_rest("modal_cart_pendulum", cart_pendulum().system, 1e-10),
        at_rest("modal_spatial_chain", sprung(spatial_chain().system), 5e-9),
        at_rest("modal_gyroscope", gyroscope(), 1e-10),
    ]
}

/// The gyroscope's rotor spin for the plant case (rad/s about its axis,
/// world Y).
pub const GYRO_SPIN: f64 = 50.0;

/// A gimballed gyroscope, all centres of mass at the origin, no gravity.
/// - The outer gimbal (body 2) turns about world Z on joint 1 (yaw).
/// - The inner gimbal (body 3) turns about X in it on joint 2 (pitch).
///   Torsion springs (5 and 4 N·m/rad) hold both at zero.
/// - The rotor (body 4), axisymmetric about Y, spins freely on joint 3.
///
/// It is authored at rest: the plant case spins it.
pub fn gyroscope() -> System {
    let mut sys = System::new("gyroscope");
    ground(&mut sys);
    link(&mut sys, 2, 1.0, DVec3::ZERO, DVec3::new(0.02, 0.02, 0.03), DVec3::ZERO, DQuat::IDENTITY);
    link(&mut sys, 3, 0.8, DVec3::ZERO, DVec3::new(0.015, 0.01, 0.012), DVec3::ZERO, DQuat::IDENTITY);
    link(&mut sys, 4, 2.0, DVec3::ZERO, DVec3::new(0.01, 0.02, 0.01), DVec3::ZERO, DQuat::IDENTITY);
    let to_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let to_y = DQuat::from_rotation_x(-std::f64::consts::FRAC_PI_2);
    for (id, body, frame) in [
        (1, 1, DQuat::IDENTITY),
        (2, 2, DQuat::IDENTITY),
        (3, 2, to_x),
        (4, 3, to_x),
        (5, 3, to_y),
        (6, 4, to_y),
    ] {
        marker(&mut sys, id, body, DVec3::ZERO, frame);
    }
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    joint(&mut sys, 3, JointKind::Revolute, 5, 6);
    for (id, j, k) in [(11, 1, 5.0), (12, 2, 4.0)] {
        sys.add_force(ForceElement::JointSpringDamper {
            id: ForceId(id),
            name: format!("gimbal spring {j}"),
            joint: JointId(j),
            slot: DriverSlot::Rotation,
            stiffness: k,
            damping: 0.0,
            free_value: 0.0,
            preload: 0.0,
        })
        .unwrap();
    }
    sys
}

/// `sys` authored at rest at the static equilibrium its authored pose
/// leads to.
fn at_rest(name: &'static str, mut sys: System, tolerance: f64) -> ModalCase {
    let eq = static_equilibrium(&sys, 0.0, None).unwrap_or_else(|e| panic!("{name}: {e}"));
    for (id, body) in sys.bodies.iter_mut().filter(|(_, b)| !b.grounded) {
        let (at, rotation) = eq.state.body_pose(*id).expect("own body");
        body.translation = at;
        body.rotation = rotation;
        body.velocity = DVec3::ZERO;
        body.angular_velocity = DVec3::ZERO;
    }
    ModalCase {
        name,
        system: sys,
        tolerance,
    }
}

/// The spatial chain with damped torsion springs on its two hinges,
/// relaxed off the hanging pose: an equilibrium that springs and gravity
/// share, and damped, coupled modes in 3D. The ball joint's spin about
/// the vertical stays free.
fn sprung(mut sys: System) -> System {
    for (id, joint, k, c, free) in [(11, 2, 1.5, 0.02, 0.3), (12, 3, 0.8, 0.01, -0.5)] {
        sys.add_force(ForceElement::JointSpringDamper {
            id: ForceId(id),
            name: format!("hinge spring {joint}"),
            joint: JointId(joint),
            slot: DriverSlot::Rotation,
            stiffness: k,
            damping: c,
            free_value: free,
            preload: 0.0,
        })
        .unwrap();
    }
    sys
}

/// A Tier C plant case: a modal case's system (and its MJCF) seen as a
/// linear plant, from efforts on joints to their coordinates. MuJoCo's
/// frequency response from the same linearization
/// (`run_mujoco_modal.py`, `plant.txt`) is compared with
/// [`Plant::frequency_response`]. These cases' joints all have their child
/// on marker 2, so MuJoCo's coordinates run with this crate's.
pub struct PlantCase {
    pub name: &'static str,
    /// The modal case whose system and MJCF it uses.
    pub case: &'static str,
    /// Efforts in, coordinates out: hinges and slides.
    pub inputs: Vec<(JointId, DriverSlot)>,
    pub outputs: Vec<(JointId, DriverSlot)>,
    /// rad/s, clear of resonances.
    pub frequencies: Vec<f64>,
    /// Worst deviation allowed, relative to the largest response at each
    /// frequency.
    pub tolerance: f64,
    /// A steady motion to linearize about instead of the rest pose: a
    /// joint spinning at a rate, its child body turning at it about the
    /// world axis given ([`crate::cases::gyroscope`]'s rotor). Without
    /// it, the plant is the static one.
    pub spin: Option<Spin>,
}

/// A spinning joint: MuJoCo's joint rate, and this crate's body angular
/// velocity that is the same motion.
pub struct Spin {
    pub joint: JointId,
    pub body: BodyId,
    pub axis: DVec3,
    pub rate: f64,
}

pub fn plant_cases() -> Vec<PlantCase> {
    let hinge = |j: u64| (JointId(j), DriverSlot::Rotation);
    let slide = |j: u64| (JointId(j), DriverSlot::Translation);
    vec![
        PlantCase {
            name: "plant_double_pendulum",
            case: "modal_double_pendulum",
            inputs: vec![hinge(1), hinge(2)],
            outputs: vec![hinge(1), hinge(2)],
            frequencies: vec![0.0, 2.0, 6.0, 15.0, 40.0],
            tolerance: 1e-9,
            spin: None,
        },
        PlantCase {
            name: "plant_cart_pendulum",
            case: "modal_cart_pendulum",
            inputs: vec![slide(1), hinge(2)],
            outputs: vec![slide(1), hinge(2)],
            frequencies: vec![0.0, 3.0, 6.0, 12.0, 25.0],
            tolerance: 1e-9,
            spin: None,
        },
        // The ball joint's free spin leaves no static gain: no ω = 0.
        PlantCase {
            name: "plant_spatial_chain",
            case: "modal_spatial_chain",
            inputs: vec![hinge(2), hinge(3)],
            outputs: vec![hinge(2), hinge(3)],
            frequencies: vec![1.5, 3.0, 8.0, 20.0],
            tolerance: 1e-9,
            spin: None,
        },
        // The rotor spinning at speed: the gimbals' yaw and pitch couple
        // through its angular momentum. Clear of the whirls at 3.9 and
        // 31.8 rad/s; the free spin leaves no ω = 0.
        PlantCase {
            name: "plant_gyroscope",
            case: "modal_gyroscope",
            inputs: vec![hinge(2), hinge(1)],
            outputs: vec![hinge(2), hinge(1)],
            frequencies: vec![1.0, 6.0, 15.0, 60.0],
            tolerance: 4e-9,
            spin: Some(Spin {
                joint: JointId(3),
                body: BodyId(4),
                axis: DVec3::Y,
                rate: GYRO_SPIN,
            }),
        },
    ]
}

impl PlantCase {
    pub fn plant_inputs(&self) -> Vec<PlantInput> {
        self.inputs.iter().map(|&(joint, slot)| PlantInput::JointEffort { joint, slot }).collect()
    }

    pub fn plant_outputs(&self) -> Vec<Argument> {
        self.outputs.iter().map(|&(joint, slot)| Argument::JointCoordinate { joint, slot }).collect()
    }

    /// The case's plant of `sys` (its modal case's system), about the
    /// authored pose, or about the spin through `linear_plant_in_motion`
    /// in the world frame.
    pub fn plant(&self, sys: &System) -> Plant {
        let state = position_ic(sys, 0.0).unwrap();
        let (inputs, outputs) = (self.plant_inputs(), self.plant_outputs());
        match &self.spin {
            None => linear_plant(sys, 0.0, &state, &inputs, &outputs).unwrap(),
            Some(spin) => {
                // The same steady motion as MuJoCo's joint rate: the body
                // turning about the joint's world axis.
                let velocity: BTreeMap<BodyId, Twist> = state
                    .order()
                    .iter()
                    .map(|id| {
                        let angular = if *id == spin.body { spin.axis * spin.rate } else { DVec3::ZERO };
                        (*id, Twist { linear: DVec3::ZERO, angular })
                    })
                    .collect();
                let frame = forward_dynamics(sys, 0.0, &state, &velocity).unwrap();
                linear_plant_in_motion(sys, &frame, ReferenceFrame::Inertial, &inputs, &outputs).unwrap()
            }
        }
    }

    /// The case as a study at t = 0 (`Analysis::LinearPlant`), with
    /// `random` inputs if any: the static sweep, or the dynamic run from
    /// the authored spin. The system comes back with that spin authored.
    pub fn study(&self, sys: &System, random: Option<RandomInput>) -> (System, Study) {
        let mut authored = sys.clone();
        if let Some(spin) = &self.spin {
            authored.bodies.get_mut(&spin.body).unwrap().angular_velocity = spin.axis * spin.rate;
        }
        let study = Study {
            name: self.name.into(),
            analysis: Analysis::LinearPlant {
                inputs: self.plant_inputs(),
                outputs: self.plant_outputs(),
                frequencies: self.frequencies.clone(),
                motion: self.spin.as_ref().map(|_| PlantMotion::default()),
                random,
                lowest: None,
                static_correction: true,
            },
            output: TimeGrid::Times { times: vec![0.0] },
            measures: Vec::new(),
            reactions: false,
        };
        (authored, study)
    }
}

/// A MuJoCo plant reference: the inverse-dynamics residual at the pose,
/// and per frequency the response `[re, im]` per output and input.
#[derive(Debug, serde::Serialize, serde::Deserialize)]
pub struct PlantReference {
    pub source: String,
    pub residual: f64,
    pub frequencies: Vec<f64>,
    pub response: Vec<Vec<Vec<[f64; 2]>>>,
}

/// MuJoCo's modal energy distribution of a modal case
/// (`run_mujoco_modal.py`, `<case>.energy.json`): per mode at a nonzero
/// frequency, its eigenvalue, each body's kinetic share (by MuJoCo body
/// name, `b<id>`), and the strain and dissipation shares by load
/// (`gravity`, or the joint `j<id>` whose spring or damper it is).
#[derive(Debug, serde::Serialize, serde::Deserialize)]
pub struct EnergyReference {
    pub source: String,
    pub modes: Vec<EnergyModeReference>,
}

#[derive(Debug, serde::Serialize, serde::Deserialize)]
pub struct EnergyModeReference {
    pub eigenvalue: [f64; 2],
    pub kinetic: BTreeMap<String, KineticReference>,
    pub strain: Option<BTreeMap<String, f64>>,
    pub dissipation: Option<BTreeMap<String, f64>>,
}

#[derive(Debug, serde::Serialize, serde::Deserialize)]
pub struct KineticReference {
    pub total: f64,
    pub translation: [f64; 3],
    pub rotation: [f64; 6],
}

/// What GNU Octave made of a plant's MATLAB script
/// (`run_octave_plant.m`): the names its `ss` model keeps, and the
/// frequency response solved directly and through the control package's
/// `freqresp`, per frequency, output and input `[re, im]`.
#[derive(Debug, serde::Serialize, serde::Deserialize)]
pub struct OctaveReference {
    pub source: String,
    pub frequencies: Vec<f64>,
    pub inputs: Vec<String>,
    pub outputs: Vec<String>,
    pub states: Vec<String>,
    pub direct: Vec<Vec<Vec<[f64; 2]>>>,
    pub model: Vec<Vec<Vec<[f64; 2]>>>,
    /// The outputs' steady covariance under white noise of intensity
    /// `W` (0.3 off the diagonal, `1/i` on it, `i` from 1): the control
    /// package's `covar`, or `None` where a mode does not decay.
    pub covariance: Option<Vec<Vec<f64>>>,
}

/// A MuJoCo modal reference: the largest inverse-dynamics force at the
/// keyframe pose (how well it is an equilibrium of MuJoCo's model) and
/// every eigenvalue `[re, im]` of the linearized motion.
#[derive(Debug, serde::Serialize, serde::Deserialize)]
pub struct ModalReference {
    pub source: String,
    pub residual: f64,
    pub eigenvalues: Vec<[f64; 2]>,
}
