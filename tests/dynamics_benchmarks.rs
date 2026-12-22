//! Tier A dynamics benchmarks (roadmap §6) — closed-form checks of the
//! equations of motion, the dynamic initial condition and static
//! equilibrium. (Time integration benchmarks join with the integrator.)

mod common;
#[path = "tier_c/cases.rs"]
mod tier_c;

use common::*;
use tier_c::FOUR_BAR;
use glam::{DMat3, DQuat, DVec3};
use multibody::*;

fn multiplier(frame: &[(EquationRef, f64)], owner: EquationOwner) -> Vec<f64> {
    frame
        .iter()
        .filter(|(r, _)| r.owner == owner)
        .map(|(_, l)| *l)
        .collect()
}

// ── free body ───────────────────────────────────────────────────────────

/// A free, asymmetric body with an offset center of mass, tumbling under
/// gravity: the center of mass falls at exactly `g` and the rotation obeys
/// the torque-free Euler equations `J_c·α = −ω×(J_c·ω)`. The authored
/// velocity of an unconstrained body is kept as is.
#[test]
fn free_body_falls_at_g_and_obeys_euler() {
    let mut sys = System::new("free").with_standard_gravity();
    let r = DQuat::from_euler(glam::EulerRot::XYZ, 0.3, -0.6, 1.2);
    let mut b = part(
        2,
        3.0,
        DVec3::new(0.2, -0.1, 0.4),
        DVec3::new(0.05, 0.11, 0.16),
        DVec3::new(1.0, 2.0, 3.0),
        r,
    );
    b.velocity = DVec3::new(0.5, -0.2, 1.0);
    b.angular_velocity = DVec3::new(2.0, -1.5, 3.0);
    sys.add_body(b.clone()).unwrap();
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let v = frame.velocity[&BodyId(2)];
    let a = frame.acceleration[&BodyId(2)];
    close_v(v.linear, b.velocity, 1e-12, "authored linear velocity kept");
    close_v(
        v.angular,
        b.angular_velocity,
        1e-12,
        "authored angular velocity kept",
    );
    let c = r * b.com;
    let w = v.angular;
    let a_com = a.linear + a.angular.cross(c) + w.cross(w.cross(c));
    close_v(
        a_com,
        DVec3::new(0.0, 0.0, -G),
        1e-10,
        "center of mass falls at g",
    );
    let rm = DMat3::from_quat(r);
    let jc = rm * b.inertia_com * rm.transpose();
    let alpha = -(jc.inverse() * w.cross(jc * w));
    close_v(a.angular, alpha, 1e-10, "Euler's equations");
    assert!(frame.multipliers.is_empty() && frame.redundant.is_empty());
}

// ── pendulum ────────────────────────────────────────────────────────────

/// The pendulum's angular acceleration is `θ̈ = −(m·g·l / I_o)·sin θ` at
/// every angle and rate (the rate does not enter: the hinge carries the
/// centripetal load).
#[test]
fn pendulum_angular_acceleration() {
    for (theta, rate) in [(0.0, 0.0), (0.4, 0.0), (1.3, 2.0), (-2.5, -3.0), (3.0, 1.0)] {
        let mut sys = pendulum(theta);
        sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::Z * rate;
        let frame = dynamic_ic(&sys, 0.0).unwrap();
        let a = frame.acceleration[&BodyId(2)];
        let expected = -(M * G * L / i_hinge()) * theta.sin();
        close(a.angular.z, expected, 1e-10, "θ̈");
        assert!(
            a.angular.truncate().length() < 1e-10,
            "no out-of-plane rotation"
        );
        assert!(a.linear.length() < 1e-10, "the hinge point stays put");
        close_v(
            frame.velocity[&BodyId(2)].angular,
            DVec3::Z * rate,
            1e-12,
            "consistent rate kept",
        );
    }
}

/// An inconsistent authored velocity (the hinge point moving, an
/// out-of-plane spin) is projected in the kinetic-energy norm: the hinge
/// point comes to rest and the angular momentum about the hinge axis is
/// kept, `ω = ω₀ + m·(c × v₀)_z / I_o`.
#[test]
fn velocity_ic_keeps_hinge_axis_momentum() {
    let theta = 0.7;
    let mut sys = pendulum(theta);
    let (w0, vx) = (1.5, 0.8);
    {
        let b = sys.bodies.get_mut(&BodyId(2)).unwrap();
        b.angular_velocity = DVec3::new(0.9, -0.4, w0);
        b.velocity = DVec3::new(vx, 0.0, 0.0);
    }
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let v = frame.velocity[&BodyId(2)];
    assert!(
        v.linear.length() < 1e-12,
        "hinge point at rest: {:?}",
        v.linear
    );
    assert!(
        v.angular.truncate().length() < 1e-12,
        "spin about the hinge axis only"
    );
    // c = R(θ)·(0, −L, 0) = (L sin θ, −L cos θ, 0); (c × v₀)_z = L cos θ · vx.
    let expected = w0 + M * L * theta.cos() * vx / i_hinge();
    close(v.angular.z, expected, 1e-12, "projected rate");
}

/// Two coaxial revolutes on one hinge: five redundant equations, the same
/// motion as a single revolute, the redundancy reported. The two share the
/// load in an arbitrary way — each reaction is flagged indeterminate, yet
/// together they carry exactly the hinge load.
#[test]
fn redundant_hinge_has_the_same_dynamics() {
    let theta = 0.9;
    let mut sys = pendulum(theta);
    marker(&mut sys, 3, 1, DVec3::new(0.0, 0.0, 0.1), DQuat::IDENTITY);
    marker(&mut sys, 4, 2, DVec3::new(0.0, 0.0, 0.1), DQuat::IDENTITY);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let expected = -(M * G * L / i_hinge()) * theta.sin();
    close(
        frame.acceleration[&BodyId(2)].angular.z,
        expected,
        1e-10,
        "θ̈",
    );
    assert_eq!(frame.redundant.len(), 5, "{:?}", frame.redundant);
    let both = frame.reactions(&sys).unwrap();
    assert!(both.iter().all(|r| !r.is_unique()), "{both:?}");
    let total: DVec3 = both.iter().map(|r| r.force_on_j).sum();
    let a = frame.acceleration[&BodyId(2)];
    let c = DQuat::from_rotation_z(theta) * DVec3::new(0.0, -L, 0.0);
    let a_com = a.linear + a.angular.cross(c);
    close_v(
        total,
        M * (a_com - DVec3::new(0.0, -G, 0.0)),
        1e-9,
        "total hinge load",
    );
}

/// A fully driven pendulum is inverse dynamics: forward dynamics returns
/// the kinematic acceleration, and the driver multiplier is the motor
/// torque `I_o·θ̈ + m·g·l·sin θ` (with the multiplier sign convention
/// `−Jᵀλ` = load on the bodies: λ = −torque on the link). The motor's
/// reaction is that torque as its effort, a pure torque about the joint
/// axis on the link; the hinge carries no axial torque.
#[test]
fn driven_pendulum_is_inverse_dynamics() {
    let mut sys = pendulum(0.0);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Harmonic {
            offset: 0.3,
            amplitude: 0.8,
            frequency_hz: 0.7,
            phase: 0.2,
        },
    });
    for t in [0.0, 0.31, 0.77, 1.4] {
        let kin = solve_frame(&sys, t, None).unwrap();
        let dynamic = forward_dynamics(&sys, t, &kin.state, &kin.velocity).unwrap();
        let s = sys.drivers[0].sample(t);
        close(
            dynamic.acceleration[&BodyId(2)].angular.z,
            s.acceleration,
            1e-9,
            "kinematic θ̈",
        );
        let torque = i_hinge() * s.acceleration + M * G * L * s.value.sin();
        let lambda = multiplier(&dynamic.multipliers, EquationOwner::Driver(0));
        close(lambda[0], -torque, 1e-9, "motor torque");
        let reactions = dynamic.reactions(&sys).unwrap();
        let motor = reactions
            .iter()
            .find(|r| r.owner == EquationOwner::Driver(0))
            .unwrap();
        close(motor.effort.unwrap(), torque, 1e-9, "effort");
        close_v(motor.torque_on_j, DVec3::Z * torque, 1e-9, "torque on the link");
        assert!(motor.force_on_i.length() < 1e-12);
        let hinge = reactions
            .iter()
            .find(|r| r.owner == EquationOwner::Joint(JointId(1)))
            .unwrap();
        assert!(hinge.torque_on_i.z.abs() < 1e-10, "the hinge carries no axial torque");
    }
}

// ── spring-mass-damper ──────────────────────────────────────────────────

const K: f64 = 400.0;
const FREE: f64 = 0.25;

/// A slider on a prismatic joint along world X, a spring-damper from the
/// ground origin to the slider origin, gravity −Y (carried by the joint).
fn spring_mass(x: f64, damping: f64) -> System {
    let mut sys = System::new("spring-mass");
    sys.gravity = Some(DVec3::new(0.0, -G, 0.0));
    sys.add_body(ground()).unwrap();
    sys.add_body(part(
        2,
        M,
        DVec3::new(0.0, 0.05, 0.0),
        DVec3::splat(0.01),
        DVec3::new(x, 0.0, 0.0),
        DQuat::IDENTITY,
    ))
    .unwrap();
    let along_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    marker(&mut sys, 1, 1, DVec3::ZERO, along_x);
    marker(&mut sys, 2, 2, DVec3::ZERO, along_x);
    joint(&mut sys, 1, JointKind::Prismatic, 1, 2);
    sys.add_force(ForceElement::SpringDamper {
        id: ForceId(1),
        name: "spring".into(),
        marker1: MarkerId(1),
        marker2: MarkerId(2),
        stiffness: K,
        damping,
        free_length: FREE,
        preload: 0.0,
    })
    .unwrap();
    sys
}

/// `m·ẍ = −k·(x − l₀) − c·ẋ` along the slide; nothing moves across it.
#[test]
fn spring_mass_damper_acceleration() {
    for (x, v, c) in [
        (0.3, 0.0, 0.0),
        (0.1, 0.0, 0.0),
        (0.4, 1.2, 15.0),
        (0.2, -0.7, 3.0),
    ] {
        let mut sys = spring_mass(x, c);
        sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(v, 0.0, 0.0);
        let frame = dynamic_ic(&sys, 0.0).unwrap();
        let a = frame.acceleration[&BodyId(2)];
        close(a.linear.x, -(K * (x - FREE) + c * v) / M, 1e-10, "ẍ");
        assert!(a.linear.y.abs() < 1e-10 && a.angular.length() < 1e-10);
    }
}

/// The energy audit: kinetic, gravity and spring potential at a known state.
#[test]
fn energy_and_momentum_audit() {
    let (x, v) = (0.35, 0.9);
    let mut sys = spring_mass(x, 0.0);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(v, 0.0, 0.0);
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let e = energy(&sys, &frame.state, &frame.velocity).unwrap();
    close(e.kinetic, 0.5 * M * v * v, 1e-12, "kinetic");
    close(e.elastic, 0.5 * K * (x - FREE).powi(2), 1e-12, "elastic");
    close(
        e.gravity,
        M * G * 0.05,
        1e-12,
        "gravity (com 5 cm above the origin)",
    );
    let p = momentum(&sys, &frame.state, &frame.velocity).unwrap();
    close_v(
        p.linear,
        DVec3::new(M * v, 0.0, 0.0),
        1e-12,
        "linear momentum",
    );
    // About the world origin: r_com × m·v, r_com = (x, 0.05, 0).
    close_v(
        p.angular,
        DVec3::new(x, 0.05, 0.0).cross(DVec3::new(M * v, 0.0, 0.0)),
        1e-12,
        "angular momentum",
    );
}

// ── static equilibrium ──────────────────────────────────────────────────

/// A hanging spring-mass (slide along world Y, gravity −Y) settles at the
/// static extension `m·g/k` below its free length.
#[test]
fn static_spring_extension() {
    let mut sys = System::new("hanging");
    sys.gravity = Some(DVec3::new(0.0, -G, 0.0));
    sys.add_body(ground()).unwrap();
    sys.add_body(part(
        2,
        M,
        DVec3::ZERO,
        DVec3::splat(0.01),
        DVec3::new(0.0, -0.1, 0.0),
        DQuat::IDENTITY,
    ))
    .unwrap();
    let along_y = DQuat::from_rotation_x(-std::f64::consts::FRAC_PI_2); // Z → Y
    marker(&mut sys, 1, 1, DVec3::ZERO, along_y);
    marker(&mut sys, 2, 2, DVec3::ZERO, along_y);
    joint(&mut sys, 1, JointKind::Prismatic, 1, 2);
    sys.add_force(ForceElement::SpringDamper {
        id: ForceId(1),
        name: "spring".into(),
        marker1: MarkerId(1),
        marker2: MarkerId(2),
        stiffness: K,
        damping: 5.0,
        free_length: FREE,
        preload: 0.0,
    })
    .unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let (t, _) = eq.state.body_pose(BodyId(2)).unwrap();
    close(t.y, -(FREE + M * G / K), 1e-10, "static extension");
    assert!(t.x.abs() < 1e-12 && t.z.abs() < 1e-12);
    assert!(eq.iterations >= 1);
}

/// A pendulum pushed sideways by a constant horizontal force at its tip
/// settles at `tan θ = F·L_tip / (m·g·l)`; its hinge carries the weight
/// plus the push.
#[test]
fn static_pendulum_under_side_load() {
    let mut sys = pendulum(0.0);
    let (f, tip) = (7.0, 0.9);
    marker(&mut sys, 3, 2, DVec3::new(0.0, -tip, 0.0), DQuat::IDENTITY);
    sys.add_force(ForceElement::AppliedForce {
        id: ForceId(1),
        name: "push".into(),
        marker: MarkerId(3),
        force: DVec3::new(f, 0.0, 0.0),
    })
    .unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let theta = eq.state.joint_angle(JointId(1)).unwrap();
    close(
        theta,
        (f * tip / (M * G * L)).atan(),
        1e-10,
        "equilibrium angle",
    );
    let r = &eq.reactions(&sys).unwrap()[0];
    close_v(
        r.force_on_i,
        DVec3::new(f, -M * G, 0.0),
        1e-9,
        "load on the ground",
    );
    assert!(r.torque_on_i.length() < 1e-9);
}

/// A motor holding the pendulum at a fixed angle: the driver multiplier is
/// the holding torque `m·g·l·sin θ₀` (Inventor's "unknown force").
#[test]
fn static_holding_torque_of_a_driver() {
    let theta0 = 0.8;
    let mut sys = pendulum(0.0);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant {
            start: theta0,
            rate: 0.0,
        },
    });
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    close(
        eq.state.joint_angle(JointId(1)).unwrap(),
        theta0,
        1e-10,
        "held angle",
    );
    let lambda = multiplier(&eq.multipliers, EquationOwner::Driver(0));
    close(lambda[0], -M * G * L * theta0.sin(), 1e-9, "holding torque");
}

/// Failures are data: a load along a free, unresisted slide has no
/// equilibrium; a spring with coincident markers and a free length has no
/// line of action.
#[test]
fn dynamics_failures_are_data() {
    let mut slide = spring_mass(0.3, 0.0);
    slide.forces.clear();
    slide.gravity = Some(DVec3::new(-G, 0.0, 0.0));
    assert_eq!(
        static_equilibrium(&slide, 0.0, None).unwrap_err().code,
        codes::DYNAMICS_SINGULAR
    );
    let coincident = spring_mass(0.0, 0.0);
    assert_eq!(
        dynamic_ic(&coincident, 0.0).unwrap_err().code,
        codes::DEGENERATE_FORCE
    );
}

// ── time integration (index-3 HHT-α) ───────────────────────────────────

/// Fixed-step settings (the accuracy and conservation benchmarks).
fn hht(alpha: f64, step: f64) -> HhtSettings {
    HhtSettings::fixed(alpha, step)
}

/// Complete elliptic integral of the first kind by the AGM.
fn elliptic_k(k: f64) -> f64 {
    let (mut a, mut b) = (1.0_f64, (1.0 - k * k).sqrt());
    for _ in 0..30 {
        let next = ((a + b) / 2.0, (a * b).sqrt());
        a = next.0;
        b = next.1;
    }
    std::f64::consts::PI / (2.0 * a)
}

/// Mean period of a signal from its upward zero crossings (linear
/// interpolation between samples).
fn period(samples: &[(f64, f64)]) -> f64 {
    let crossings: Vec<f64> = samples
        .windows(2)
        .filter(|w| w[0].1 < 0.0 && w[1].1 >= 0.0)
        .map(|w| w[0].0 + (w[1].0 - w[0].0) * (-w[0].1) / (w[1].1 - w[0].1))
        .collect();
    assert!(
        crossings.len() >= 2,
        "need two crossings, got {}",
        crossings.len()
    );
    (crossings[crossings.len() - 1] - crossings[0]) / (crossings.len() - 1) as f64
}

/// Free fall with a spinning, isotropic body: the Newmark family is exact
/// for constant acceleration, and the Lie-group rotation update is exact
/// for constant angular velocity — at any α.
#[test]
fn free_fall_is_exact() {
    for alpha in [0.0, DEFAULT_ALPHA] {
        let mut sys = System::new("fall").with_standard_gravity();
        let mut b = part(
            2,
            1.5,
            DVec3::ZERO,
            DVec3::splat(0.02),
            DVec3::new(0.0, 0.0, 10.0),
            DQuat::IDENTITY,
        );
        b.velocity = DVec3::new(1.0, -0.5, 3.0);
        b.angular_velocity = DVec3::new(0.3, 2.0, -1.0);
        sys.add_body(b.clone()).unwrap();
        let sim = simulate(&sys, &grid(1.0, 0.1), &hht(alpha, 0.01)).unwrap();
        for f in &sim.frames {
            let t = f.time;
            let (p, r) = f.state.body_pose(BodyId(2)).unwrap();
            let expected = b.translation + b.velocity * t + 0.5 * DVec3::new(0.0, 0.0, -G) * t * t;
            close_v(p, expected, 1e-10, "parabola");
            let spin = DQuat::from_scaled_axis(b.angular_velocity * t);
            assert!(r.dot(spin).abs() > 1.0 - 1e-12, "rotation at t = {t}");
            close_v(
                f.velocity[&BodyId(2)].angular,
                b.angular_velocity,
                1e-10,
                "constant spin",
            );
        }
        assert_eq!(sim.stats.rejected, 0);
    }
}

/// Large-amplitude pendulum (θ₀ = 0.5 rad) released from rest: the period
/// matches the exact elliptic-integral period `4·√(I_o/mgl)·K(sin θ₀/2)`
/// and the energy holds: α = 0 (trapezoidal) is conservative, and α = −0.3
/// dissipates only at O((ω·h)³) per step — invisible at the pendulum frequency.
#[test]
fn pendulum_period_and_energy() {
    let theta0 = 0.5;
    let sys = pendulum(theta0);
    let tau = (i_hinge() / (M * G * L)).sqrt();
    let exact = 4.0 * tau * elliptic_k((theta0 / 2.0).sin());
    let scale = M * G * L;
    for (alpha, period_tol, energy_tol) in [(0.0, 2e-6, 2e-7), (DEFAULT_ALPHA, 2e-6, 1e-6)] {
        let sim = simulate(&sys, &grid(6.0, 0.002), &hht(alpha, 1e-3)).unwrap();
        let samples: Vec<(f64, f64)> = sim
            .frames
            .iter()
            .map(|f| (f.time, f.state.joint_angle(JointId(1)).unwrap()))
            .collect();
        let measured = period(&samples);
        let e0 = energy(&sys, &sim.frames[0].state, &sim.frames[0].velocity)
            .unwrap()
            .total();
        let drift = sim
            .frames
            .iter()
            .map(|f| (energy(&sys, &f.state, &f.velocity).unwrap().total() - e0).abs() / scale)
            .fold(0.0, f64::max);
        close(measured, exact, period_tol, "period");
        assert!(drift < energy_tol, "energy drift {drift:e}");
    }
}

/// Small-angle pendulum: the period is `2π·√(I_o/(m·g·l))` (for a point
/// mass `2π·√(l/g)`).
#[test]
fn small_angle_pendulum_period() {
    let sys = pendulum(0.01);
    let sim = simulate(&sys, &grid(5.0, 0.002), &hht(DEFAULT_ALPHA, 1e-3)).unwrap();
    let samples: Vec<(f64, f64)> = sim
        .frames
        .iter()
        .map(|f| (f.time, f.state.joint_angle(JointId(1)).unwrap()))
        .collect();
    let expected = std::f64::consts::TAU * (i_hinge() / (M * G * L)).sqrt();
    close(period(&samples), expected, 3e-5, "small-angle period");
}

/// Spring-mass released from a stretch: `x(t) = l₀ + A·cos(ω·t)`,
/// `ω = √(k/m)`.
#[test]
fn spring_mass_oscillates_at_sqrt_k_over_m() {
    let amplitude = 0.05;
    let sys = spring_mass(FREE + amplitude, 0.0);
    let omega = (K / M).sqrt();
    let sim = simulate(&sys, &grid(2.0, 0.001), &hht(DEFAULT_ALPHA, 5e-4)).unwrap();
    let samples: Vec<(f64, f64)> = sim
        .frames
        .iter()
        .map(|f| (f.time, f.state.body_pose(BodyId(2)).unwrap().0.x - FREE))
        .collect();
    let worst = samples
        .iter()
        .map(|(t, x)| (x - amplitude * (omega * t).cos()).abs())
        .fold(0.0, f64::max);
    let measured = std::f64::consts::TAU / period(&samples);
    close(measured, omega, 2e-5, "ω = √(k/m)");
    assert!(worst < 1e-3 * amplitude, "trajectory error {worst:e}");
}

/// Damped oscillator in its three regimes (ζ = 0.1 under-, 1 critically,
/// 2.5 over-damped) against the closed forms.
#[test]
fn damped_oscillator_three_regimes() {
    let amplitude = 0.04;
    let omega = (K / M).sqrt();
    for zeta in [0.1, 1.0, 2.5] {
        let c = 2.0 * zeta * (K * M).sqrt();
        let sys = spring_mass(FREE + amplitude, c);
        let exact = |t: f64| -> f64 {
            if zeta < 1.0 {
                let wd = omega * (1.0 - zeta * zeta).sqrt();
                amplitude
                    * (-zeta * omega * t).exp()
                    * ((wd * t).cos() + zeta * omega / wd * (wd * t).sin())
            } else if zeta == 1.0 {
                amplitude * (-omega * t).exp() * (1.0 + omega * t)
            } else {
                let root = (zeta * zeta - 1.0).sqrt();
                let (s1, s2) = (-omega * (zeta - root), -omega * (zeta + root));
                amplitude * (s2 * (s1 * t).exp() - s1 * (s2 * t).exp()) / (s2 - s1)
            }
        };
        let sim = simulate(&sys, &grid(1.5, 0.005), &hht(DEFAULT_ALPHA, 5e-4)).unwrap();
        let worst = sim
            .frames
            .iter()
            .map(|f| (f.state.body_pose(BodyId(2)).unwrap().0.x - FREE - exact(f.time)).abs())
            .fold(0.0, f64::max);
        assert!(worst < 2e-4 * amplitude, "ζ = {zeta}: error {worst:e}");
    }
}

/// The Tier C planar four-bar (crank `a`, coupler `b`, rocker `c`, ground
/// `d` of [`FOUR_BAR`]) from four 3D revolutes about world Z, gravity −Y,
/// authored near crank angle 90° (the position IC closes the loop).
fn four_bar() -> System {
    tier_c::all()
        .into_iter()
        .find(|c| c.name == "four_bar")
        .expect("the four-bar case")
        .system
}

/// The four-bar (three redundant equations) swinging under gravity from
/// rest: index 3 keeps the loop closed, the projected output velocities
/// satisfy the velocity constraints, and the trapezoidal rule holds the
/// energy.
#[test]
fn four_bar_swings_closed_and_conservative() {
    let (_, b, c, _) = FOUR_BAR;
    let sys = four_bar();
    // Energy error at two step sizes: bounded (no secular drift) and
    // second order — halving the step quarters it.
    let run = |step: f64| {
        let sim = simulate(&sys, &grid(2.0, 0.01), &hht(0.0, step)).unwrap();
        let e0 = energy(&sys, &sim.frames[0].state, &sim.frames[0].velocity).unwrap();
        let mut drift: f64 = 0.0;
        let mut swing: f64 = 0.0;
        for f in &sim.frames {
            assert_eq!(f.redundant.len(), 3, "planar loop of 3D revolutes");
            let p = f
                .state
                .world_point(BodyId(3), DVec3::new(b, 0.0, 0.0))
                .unwrap();
            let q = f
                .state
                .world_point(BodyId(4), DVec3::new(c, 0.0, 0.0))
                .unwrap();
            assert!((p - q).length() < 1e-9, "loop closed at t = {}", f.time);
            let arm3 = p - f.state.body_pose(BodyId(3)).unwrap().0;
            let arm4 = q - f.state.body_pose(BodyId(4)).unwrap().0;
            let vp = f.velocity[&BodyId(3)].point_velocity(arm3);
            let vq = f.velocity[&BodyId(4)].point_velocity(arm4);
            assert!(
                (vp - vq).length() < 1e-9,
                "velocity constraint at t = {}",
                f.time
            );
            let e = energy(&sys, &f.state, &f.velocity).unwrap();
            drift = drift.max((e.total() - e0.total()).abs());
            swing = swing.max(e.kinetic);
        }
        (drift, swing)
    };
    let (coarse, peak) = run(1e-3);
    let (fine, _) = run(5e-4);
    assert!(peak > 0.1, "the linkage actually swings: {peak} J");
    let order = (coarse / fine).log2();
    assert!(
        (order - 2.0).abs() < 0.2,
        "second-order energy error: observed order {order}"
    );
    assert!(fine < 1e-4 * peak, "energy error {fine:e} J of {peak} J");
}

/// A driven pendulum in the integrator: the rheonomic driver equation is
/// held exactly and the driver multiplier is the inverse-dynamics torque.
#[test]
fn driven_pendulum_simulates_its_driver() {
    let mut sys = pendulum(0.0);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Harmonic {
            offset: 0.0,
            amplitude: 0.6,
            frequency_hz: 0.5,
            phase: 0.0,
        },
    });
    let sim = simulate(&sys, &grid(2.0, 0.05), &HhtSettings::default()).unwrap();
    for f in &sim.frames {
        let s = sys.drivers[0].sample(f.time);
        close(
            f.state.joint_angle(JointId(1)).unwrap(),
            s.value,
            1e-9,
            "driver angle",
        );
        close(
            f.velocity[&BodyId(2)].angular.z,
            s.velocity,
            1e-9,
            "driver rate",
        );
        let torque = i_hinge() * s.acceleration + M * G * L * s.value.sin();
        let lambda = multiplier(&f.multipliers, EquationOwner::Driver(0));
        close(lambda[0], -torque, 1e-8, "motor torque");
    }
}

/// Same input, same trajectory (bit for bit); bad settings and grids are
/// data.
#[test]
fn integration_is_deterministic_and_validated() {
    let sys = pendulum(1.0);
    let times = grid(0.5, 0.05);
    let a = simulate(&sys, &times, &HhtSettings::default()).unwrap();
    let b = simulate(&sys, &times, &HhtSettings::default()).unwrap();
    assert_eq!(a, b);
    for bad in [
        hht(0.1, 1e-3),
        hht(-0.5, 1e-3),
        hht(0.0, 0.0),
        hht(0.0, f64::NAN),
    ] {
        assert_eq!(
            simulate(&sys, &times, &bad).unwrap_err().code,
            codes::BAD_INTEGRATOR_SETTINGS
        );
    }
    assert_eq!(
        simulate(&sys, &[0.0, 1.0, 0.5], &HhtSettings::default())
            .unwrap_err()
            .code,
        codes::BAD_TIME_GRID
    );
    assert_eq!(
        simulate(&sys, &[], &HhtSettings::default())
            .unwrap_err()
            .code,
        codes::BAD_TIME_GRID
    );
}

// ── joint reactions ─────────────────────────────────────────────────────

/// The swinging pendulum's hinge: the force on the ground (marker I) is
/// `m·g − m·a_com` (the link pulls on the hinge), the force on the link the
/// opposite, no hinge torque; unique.
#[test]
fn pendulum_hinge_reaction() {
    let mut sys = pendulum(1.1);
    sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::Z * 2.3;
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let r = &frame.reactions(&sys).unwrap()[0];
    assert_eq!(r.owner, EquationOwner::Joint(JointId(1)));
    assert!(r.is_unique() && r.effort.is_none());
    let (v, a) = (frame.velocity[&BodyId(2)], frame.acceleration[&BodyId(2)]);
    let c = DQuat::from_rotation_z(1.1) * DVec3::new(0.0, -L, 0.0);
    let a_com = a.linear + a.angular.cross(c) + v.angular.cross(v.angular.cross(c));
    let g = DVec3::new(0.0, -G, 0.0);
    close_v(
        r.force_on_j,
        M * (a_com - g),
        1e-10,
        "hinge force on the link",
    );
    close_v(
        r.force_on_i,
        -M * (a_com - g),
        1e-10,
        "hinge force on the ground",
    );
    assert!(r.torque_on_i.length() < 1e-10 && r.torque_on_j.length() < 1e-10);
}

/// Redundancy in a loop: the planar four-bar of 3D revolutes determines
/// every in-plane load (Fx, Fy, Tz) of each joint and leaves only the
/// out-of-plane split indeterminate.
#[test]
fn indeterminate_reactions_are_flagged() {
    let sys = four_bar();
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let reactions = frame.reactions(&sys).unwrap();
    assert_eq!(reactions.len(), 4);
    for r in &reactions {
        assert!(!r.is_unique(), "{:?}", r.owner);
        for e in &r.indeterminate {
            assert!(
                e[0].abs() < 1e-9 && e[1].abs() < 1e-9 && e[5].abs() < 1e-9,
                "{:?}: in-plane loads must be determinate: {e:?}",
                r.owner
            );
        }
        assert!(
            r.torque_on_i.z.abs() < 1e-9,
            "revolutes carry no axial torque"
        );
    }
}

// ── variable step and long-run audits ───────────────────────────────────

fn adaptive(tol: f64) -> HhtSettings {
    HhtSettings {
        error_tol: Some(tol),
        ..HhtSettings::default()
    }
}

/// Constant acceleration has no local error: the controller doubles the
/// step up to the output spacing and the parabola stays exact.
#[test]
fn free_fall_grows_the_step() {
    let mut sys = System::new("fall").with_standard_gravity();
    let mut b = part(
        2,
        1.5,
        DVec3::ZERO,
        DVec3::splat(0.02),
        DVec3::ZERO,
        DQuat::IDENTITY,
    );
    b.velocity = DVec3::new(1.0, 0.0, 4.0);
    sys.add_body(b.clone()).unwrap();
    let sim = simulate(&sys, &grid(5.0, 0.5), &HhtSettings::default()).unwrap();
    for f in &sim.frames {
        let t = f.time;
        let expected = b.velocity * t + 0.5 * DVec3::new(0.0, 0.0, -G) * t * t;
        close_v(
            f.state.body_pose(BodyId(2)).unwrap().0,
            expected,
            1e-10,
            "parabola",
        );
    }
    assert!(sim.stats.steps < 30, "{:?}", sim.stats);
    assert_eq!(sim.stats.rejected, 0);
}

/// The pendulum (θ₀ = 0.5) under error control, against a fine fixed-step
/// reference: per-step control of an O(h³) local error gives a global error
/// ∝ tol^(2/3) — observed order 2/3 between tolerances a factor 100
/// apart — at a fraction of the fixed-step work.
#[test]
fn error_control_tracks_the_tolerance() {
    let sys = pendulum(0.5);
    let times = grid(4.0, 0.1);
    let reference = simulate(&sys, &times, &hht(0.0, 1e-4)).unwrap();
    let angle = |f: &DynamicFrame| f.state.joint_angle(JointId(1)).unwrap();
    let mut previous: Option<f64> = None;
    for tol in [1e-5, 1e-7, 1e-9] {
        let sim = simulate(&sys, &times, &adaptive(tol)).unwrap();
        let worst = sim
            .frames
            .iter()
            .zip(&reference.frames)
            .map(|(f, r)| (angle(f) - angle(r)).abs())
            .fold(0.0, f64::max);
        assert!(
            worst < 20.0 * tol.powf(2.0 / 3.0),
            "tol {tol:e}: error {worst:e}"
        );
        if let Some(coarser) = previous {
            let order = (coarser / worst).log10() / 2.0;
            assert!(
                (0.5..0.85).contains(&order),
                "observed tolerance order {order}"
            );
        }
        previous = Some(worst);
        if tol == 1e-5 {
            assert!(
                sim.stats.steps < 400,
                "coarse tolerance takes big steps: {:?}",
                sim.stats
            );
        }
    }
}

/// A stiff, critically damped spring: the controller resolves the fast
/// transient and then opens the step; the trajectory follows the closed
/// form.
#[test]
fn stiff_transient_then_rest() {
    let amplitude = 0.04;
    let k = 4.0e4;
    let mut sys = spring_mass(FREE + amplitude, 2.0 * (k * M).sqrt());
    if let Some(ForceElement::SpringDamper { stiffness, .. }) = sys.forces.get_mut(&ForceId(1)) {
        *stiffness = k;
    }
    let omega = (k / M).sqrt();
    let sim = simulate(&sys, &grid(2.0, 0.01), &HhtSettings::default()).unwrap();
    let worst = sim
        .frames
        .iter()
        .map(|f| {
            let exact = amplitude * (-omega * f.time).exp() * (1.0 + omega * f.time);
            (f.state.body_pose(BodyId(2)).unwrap().0.x - FREE - exact).abs()
        })
        .fold(0.0, f64::max);
    assert!(worst < 1e-3 * amplitude, "error {worst:e}");
    assert!(sim.stats.steps < 1000, "{:?}", sim.stats);
}

/// The worst relative drift of angular momentum (about the world origin),
/// linear momentum and energy over a trajectory.
fn drift(sys: &System, sim: &Simulation) -> (f64, f64, f64) {
    let f0 = &sim.frames[0];
    let p0 = momentum(sys, &f0.state, &f0.velocity).unwrap();
    let e0 = energy(sys, &f0.state, &f0.velocity).unwrap().total();
    let (mut dh, mut dp, mut de) = (0.0_f64, 0.0_f64, 0.0_f64);
    for f in &sim.frames {
        let p = momentum(sys, &f.state, &f.velocity).unwrap();
        dh = dh.max((p.angular - p0.angular).length() / p0.angular.length());
        dp = dp.max((p.linear - p0.linear).length() / p0.linear.length().max(1e-3));
        de = de.max((energy(sys, &f.state, &f.velocity).unwrap().total() - e0).abs() / e0);
    }
    (dh, dp, de)
}

/// A free asymmetric body spun near its intermediate axis (the unstable,
/// tumbling case), no gravity.
fn tumbler() -> System {
    let mut sys = System::new("tumbler");
    let mut b = part(
        2,
        2.0,
        DVec3::new(0.05, 0.0, 0.0),
        DVec3::new(0.01, 0.02, 0.03),
        DVec3::ZERO,
        DQuat::IDENTITY,
    );
    b.velocity = DVec3::new(0.1, 0.0, 0.0);
    b.angular_velocity = DVec3::new(0.05, 6.0, 0.02);
    sys.add_body(b).unwrap();
    sys
}

/// Two bodies on a spherical joint, spinning, no gravity.
fn spherical_chain() -> System {
    let mut sys = System::new("chain");
    let mut b1 = part(
        2,
        1.0,
        DVec3::new(0.1, 0.0, 0.0),
        DVec3::new(0.002, 0.004, 0.005),
        DVec3::ZERO,
        DQuat::IDENTITY,
    );
    b1.angular_velocity = DVec3::new(0.3, 0.2, 3.0);
    let mut b2 = part(
        3,
        0.7,
        DVec3::new(0.1, 0.0, 0.0),
        DVec3::new(0.001, 0.003, 0.003),
        DVec3::new(0.2, 0.0, 0.0),
        DQuat::IDENTITY,
    );
    b2.angular_velocity = DVec3::new(-1.0, 2.0, -0.5);
    sys.add_body(b1).unwrap();
    sys.add_body(b2).unwrap();
    marker(&mut sys, 1, 2, DVec3::new(0.2, 0.0, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 2, 3, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Spherical, 1, 2);
    sys
}

/// The industry audit of integrator quality: an unloaded system's angular
/// momentum. A free asymmetric body spun near its intermediate axis (the
/// unstable, tumbling case) and a two-body chain on a spherical joint keep
/// their angular momentum about the world origin, linear momentum and
/// energy over a long run. The drift is second order in the step at any α
/// (the Arnold–Brüls form keeps HHT second order with the configuration-
/// dependent world inertia). Constrained systems run with α < 0: the
/// trapezoidal rule (α = 0) leaves the index-3 constraint-force modes
/// undamped and is only weakly stable on them — the chain blows up after
/// ~9 s at α = 0 — which is why HHT-I3 defaults to α = −0.3.
#[test]
fn unloaded_momentum_drift_audit() {
    let tumbler = tumbler();
    let chain = spherical_chain();
    // (system, end time, settings, label, H / P / E bounds)
    let runs = [
        (
            &tumbler,
            20.0,
            hht(0.0, 1e-3),
            "tumbler α=0 h=1ms",
            [1e-3, 1e-4, 1e-5],
        ),
        (
            &tumbler,
            20.0,
            hht(0.0, 5e-4),
            "tumbler α=0 h=0.5ms",
            [3e-4, 3e-5, 3e-6],
        ),
        (
            &tumbler,
            20.0,
            hht(DEFAULT_ALPHA, 1e-3),
            "tumbler α=-0.3 h=1ms",
            [2e-3, 2e-4, 1e-5],
        ),
        (
            &tumbler,
            20.0,
            HhtSettings::default(),
            "tumbler default",
            [2e-2, 2e-3, 1e-3],
        ),
        (
            &chain,
            10.0,
            hht(DEFAULT_ALPHA, 1e-3),
            "chain α=-0.3 h=1ms",
            [5e-5, 2e-5, 2e-5],
        ),
        (
            &chain,
            10.0,
            HhtSettings::default(),
            "chain default",
            [2e-3, 5e-4, 1e-3],
        ),
    ];
    let mut tumbler_alpha0 = Vec::new();
    for (sys, end, settings, label, bound) in runs {
        let sim = simulate(sys, &grid(end, 0.05), &settings).unwrap();
        let (dh, dp, de) = drift(sys, &sim);
        assert!(
            dh < bound[0] && dp < bound[1] && de < bound[2],
            "{label}: drift H {dh:e} P {dp:e} E {de:e}"
        );
        if label.starts_with("tumbler α=0") {
            tumbler_alpha0.push(dh);
        }
    }
    let order = (tumbler_alpha0[0] / tumbler_alpha0[1]).log2();
    assert!((order - 2.0).abs() < 0.2, "momentum drift order {order}");
}

// ---------------------------------------------------------------------
// Dormand–Prince 5(4) (`simulate_runge_kutta`).

fn runge_kutta(tol: f64) -> RungeKuttaSettings {
    RungeKuttaSettings {
        error_tol: Some(tol),
        ..RungeKuttaSettings::default()
    }
}

/// The large-amplitude pendulum (θ₀ = 0.5 rad) against its exact motion at
/// the quarter periods of two swings (`4·√(I_o/mgl)·K(sin θ₀/2)` apart: 0
/// through the bottom, ∓θ₀ at the turns), where a phase error shows. At a
/// tolerance `tol` Dormand–Prince stays within a few `tol` of it, the fifth
/// order showing in how few steps the tighter tolerances take. HHT-α at
/// the same tolerances ends hundreds of times further off (printed).
#[test]
fn runge_kutta_keeps_the_pendulum_on_its_exact_motion() {
    let theta0 = 0.5;
    let sys = pendulum(theta0);
    let quarter = (i_hinge() / (M * G * L)).sqrt() * elliptic_k((theta0 / 2.0).sin());
    let times: Vec<f64> = (0..=8).map(|k| k as f64 * quarter).collect();
    let exact = |k: usize| [theta0, 0.0, -theta0, 0.0][k % 4];
    let worst = |sim: &Simulation| {
        sim.frames
            .iter()
            .enumerate()
            .map(|(k, f)| (f.state.joint_angle(JointId(1)).unwrap() - exact(k)).abs())
            .fold(0.0_f64, f64::max)
    };
    for tol in [1e-6, 1e-8, 1e-10] {
        let sim = simulate_runge_kutta(&sys, &times, &runge_kutta(tol)).unwrap();
        let hht = simulate(&sys, &times, &HhtSettings { error_tol: Some(tol), ..HhtSettings::default() }).unwrap();
        println!(
            "tolerance {tol:e}: Dormand–Prince {:.1e} rad in {} steps ({} evaluations), HHT {:.1e} rad in {} steps",
            worst(&sim),
            sim.stats.steps,
            sim.stats.evaluations,
            worst(&hht),
            hht.stats.steps
        );
        assert!(worst(&sim) < 10.0 * tol, "at {tol:e}: {:e} rad", worst(&sim));
        assert!(10 * sim.stats.steps < hht.stats.steps, "at {tol:e}: {} steps", sim.stats.steps);
        assert_eq!(sim.stats.evaluations, 6 * (sim.stats.steps + sim.stats.rejected) + 1, "first same as last");
        assert_eq!((sim.stats.newton_iterations, sim.stats.jacobians), (0, 0));
    }
}

/// The unloaded audit of [`unloaded_momentum_drift_audit`] under
/// Dormand–Prince: the tumbling body and the spherical chain keep angular
/// momentum, linear momentum and energy to about the tolerance over the
/// same runs, in far fewer steps than HHT-α keeps them to its bounds.
#[test]
fn runge_kutta_keeps_unloaded_momentum() {
    // (system, end time, label, H / P / E bounds at 1e-6 and at 1e-8)
    let runs = [
        (tumbler(), 20.0, "tumbler", [[2e-4, 2e-5, 1e-5], [1e-6, 1e-7, 1e-7]]),
        (spherical_chain(), 10.0, "chain", [[5e-6, 1e-6, 1e-6], [1e-7, 3e-8, 1e-8]]),
    ];
    for (sys, end, label, bounds) in runs {
        for (tol, bound) in [1e-6, 1e-8].into_iter().zip(bounds) {
            let sim = simulate_runge_kutta(&sys, &grid(end, 0.05), &runge_kutta(tol)).unwrap();
            let (dh, dp, de) = drift(&sys, &sim);
            println!("{label} at {tol:e}: drift H {dh:.1e} P {dp:.1e} E {de:.1e} in {} steps", sim.stats.steps);
            assert!(
                dh < bound[0] && dp < bound[1] && de < bound[2],
                "{label} at {tol:e}: drift H {dh:e} P {dp:e} E {de:e}"
            );
        }
    }
}

/// The four-bar (three redundant equations) under Dormand–Prince: every
/// step is projected, so the loop stays closed and the output velocities
/// satisfy the velocity constraints; the energy holds to the tolerance's
/// size.
#[test]
fn runge_kutta_swings_the_four_bar_closed() {
    let (_, b, c, _) = FOUR_BAR;
    let sys = four_bar();
    let sim = simulate_runge_kutta(&sys, &grid(2.0, 0.01), &runge_kutta(1e-8)).unwrap();
    let e0 = energy(&sys, &sim.frames[0].state, &sim.frames[0].velocity).unwrap();
    let (mut drift, mut swing, mut gap, mut slip): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
    for f in &sim.frames {
        assert_eq!(f.redundant.len(), 3, "planar loop of 3D revolutes");
        let p = f.state.world_point(BodyId(3), DVec3::new(b, 0.0, 0.0)).unwrap();
        let q = f.state.world_point(BodyId(4), DVec3::new(c, 0.0, 0.0)).unwrap();
        gap = gap.max((p - q).length());
        let arm3 = p - f.state.body_pose(BodyId(3)).unwrap().0;
        let arm4 = q - f.state.body_pose(BodyId(4)).unwrap().0;
        slip = slip.max((f.velocity[&BodyId(3)].point_velocity(arm3) - f.velocity[&BodyId(4)].point_velocity(arm4)).length());
        let e = energy(&sys, &f.state, &f.velocity).unwrap();
        drift = drift.max((e.total() - e0.total()).abs());
        swing = swing.max(e.kinetic);
    }
    println!("four-bar: gap {gap:.1e} m, slip {slip:.1e} m/s, energy {drift:.1e} J of {swing:.3} J, {} steps", sim.stats.steps);
    assert!(swing > 0.1, "the linkage actually swings: {swing} J");
    assert!(gap < 1e-12 && slip < 1e-12, "loop {gap:e} m, {slip:e} m/s");
    assert!(drift < 1e-7 * swing, "energy error {drift:e} J of {swing} J");
}

/// A driven pendulum under Dormand–Prince: the driver holds exactly (the
/// projection enforces it at each step's time) and its multiplier is the
/// inverse-dynamics torque.
#[test]
fn runge_kutta_simulates_a_driver() {
    let mut sys = pendulum(0.0);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Harmonic {
            offset: 0.0,
            amplitude: 0.6,
            frequency_hz: 0.5,
            phase: 0.0,
        },
    });
    let sim = simulate_runge_kutta(&sys, &grid(2.0, 0.05), &RungeKuttaSettings::default()).unwrap();
    for f in &sim.frames {
        let s = sys.drivers[0].sample(f.time);
        close(f.state.joint_angle(JointId(1)).unwrap(), s.value, 1e-9, "driver angle");
        close(f.velocity[&BodyId(2)].angular.z, s.velocity, 1e-9, "driver rate");
        let torque = i_hinge() * s.acceleration + M * G * L * s.value.sin();
        let lambda = multiplier(&f.multipliers, EquationOwner::Driver(0));
        close(lambda[0], -torque, 1e-8, "motor torque");
    }
}

/// Bad Runge–Kutta settings and grids are data, as HHT's are.
#[test]
fn runge_kutta_settings_are_validated() {
    let sys = pendulum(0.3);
    let bad = RungeKuttaSettings {
        min_step: 1e-2,
        step: 1e-3,
        ..RungeKuttaSettings::default()
    };
    let err = simulate_runge_kutta(&sys, &[0.0, 1.0], &bad).unwrap_err();
    assert_eq!(err.code, codes::BAD_INTEGRATOR_SETTINGS);
    let err = simulate_runge_kutta(&sys, &[1.0, 0.0], &RungeKuttaSettings::default()).unwrap_err();
    assert_eq!(err.code, codes::BAD_TIME_GRID);
}

/// A torque that overflows the accelerations half a second in (1e308 N·m
/// on a near-massless wheel): both integrators fail the run there as
/// [`codes::INTEGRATION_FAILED`]; neither carries on with a state that is
/// no number.
#[test]
fn a_run_that_overflows_fails() {
    let wheel = part(2, 1.0e-12, DVec3::ZERO, DVec3::splat(1.0e-12), DVec3::ZERO, DQuat::IDENTITY);
    let mut sys = jointed("wheel", JointKind::Revolute, None, wheel, (DQuat::IDENTITY, DQuat::IDENTITY));
    sys.add_force(ForceElement::Torque {
        id: ForceId(1),
        name: "blast".into(),
        marker: MarkerId(2),
        reference: None,
        direction: DVec3::Z,
        magnitude: Function::of_time(DriverProfile::Step5 {
            t0: 0.5,
            v0: 0.0,
            t1: 0.6,
            v1: 1.0e308,
        }),
    })
    .unwrap();
    let times = grid(1.0, 0.01);
    let rk = simulate_runge_kutta(&sys, &times, &RungeKuttaSettings::default()).unwrap_err();
    assert_eq!(rk.code, codes::INTEGRATION_FAILED, "{rk}");
    let hht = simulate(&sys, &times, &HhtSettings::default()).unwrap_err();
    assert_eq!(hht.code, codes::INTEGRATION_FAILED, "{hht}");
}

/// The step bounds hold for Dormand–Prince as for HHT-α. A pendulum
/// swinging from near horizontal at a tolerance that steps of the 10 ms
/// minimum meet at first, but not once it swings fast: the run fails
/// there, rather than shrinking its steps below the minimum (it used to
/// finish in 141 steps a second).
#[test]
fn runge_kutta_keeps_its_minimum_step() {
    let sys = pendulum(1.5);
    let times = grid(1.0, 0.05);
    let settings = RungeKuttaSettings {
        step: 1.0e-2,
        error_tol: Some(1.0e-11),
        min_step: 1.0e-2,
        max_step: f64::INFINITY,
    };
    let err = simulate_runge_kutta(&sys, &times, &settings).unwrap_err();
    assert_eq!(err.code, codes::INTEGRATION_FAILED, "{err}");
    let hht = HhtSettings {
        step: 1.0e-2,
        error_tol: Some(1.0e-11),
        min_step: 1.0e-2,
        ..HhtSettings::default()
    };
    assert_eq!(simulate(&sys, &times, &hht).unwrap_err().code, codes::INTEGRATION_FAILED);
}
