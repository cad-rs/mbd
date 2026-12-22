//! Tier A joint-effort benchmarks (roadmap §6): a generalized force along a
//! joint coordinate, given by a function (`ForceElement::JointEffort`;
//! Inventor's joint torque, SolidWorks Motion's action-and-reaction torque,
//! Adams' `SFORCE` across a joint), against closed forms.
//! - A DC motor's torque–speed line spins a rotor up exponentially.
//! - The effort loads both of the joint's bodies: a motor on a free frame
//!   turns the frame back, a ram pushes its carriage back.
//! - Statically it holds a pendulum out, and the hinge carries none of it.
//! - Affine in its own coordinate and rate, it is the joint spring-damper.
//! - Reading another joint, it couples the two: the modes of the
//!   non-symmetric stiffness.

mod common;

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

fn rotation(joint: u64) -> (JointId, DriverSlot) {
    (JointId(joint), DriverSlot::Rotation)
}

fn effort(id: u64, (joint, slot): (JointId, DriverSlot), effort: Function) -> ForceElement {
    ForceElement::JointEffort {
        id: ForceId(id),
        name: format!("effort {id}"),
        joint,
        slot,
        effort,
    }
}

fn rate_of((joint, slot): (JointId, DriverSlot)) -> Argument {
    Argument::JointRate { joint, slot }
}

fn coordinate_of((joint, slot): (JointId, DriverSlot)) -> Argument {
    Argument::JointCoordinate { joint, slot }
}

/// A rotor on a grounded hinge, driven by a DC motor's torque–speed line
/// `τ = τ₀·(1 − ω/ω₀)`: `ω = ω₀·(1 − e^(−t/T))` with `T = I·ω₀/τ₀`, and
/// `θ = ω₀·(t − T·(1 − e^(−t/T)))`. The power audit reads `τ·ω`.
#[test]
fn a_motor_spins_up_along_its_torque_speed_line() {
    let (stall, no_load) = (2.0, 10.0);
    let mut sys = pendulum(0.0);
    sys.gravity = None;
    let motor = Function::linear(rate_of(rotation(1)), stall, -stall / no_load);
    sys.add_force(effort(5, rotation(1), motor)).unwrap();
    let t_motor = i_hinge() * no_load / stall;
    let settings = HhtSettings {
        error_tol: Some(1e-10),
        ..HhtSettings::default()
    };
    let sim = simulate(&sys, &grid(4.0, 0.05), &settings).unwrap();
    let (mut worst_angle, mut worst_rate) = (0.0_f64, 0.0_f64);
    for f in &sim.frames {
        let t = f.time;
        let w = no_load * (1.0 - (-t / t_motor).exp());
        let theta = no_load * (t - t_motor * (1.0 - (-t / t_motor).exp()));
        worst_angle = worst_angle.max((f.state.joint_angle(JointId(1)).unwrap() - theta).abs());
        worst_rate = worst_rate.max((f.velocity[&BodyId(2)].angular.z - w).abs());
    }
    println!("motor spin-up: angle {worst_angle:.1e} rad, rate {worst_rate:.1e} rad/s");
    assert!(worst_angle < 4e-7, "angle error {worst_angle:e}");
    assert!(worst_rate < 1e-7, "rate error {worst_rate:e}");
    let last = sim.frames.last().unwrap();
    let w = last.velocity[&BodyId(2)].angular.z;
    let p = power(&sys, last.time, &last.state, &last.velocity).unwrap();
    close(p, stall * (1.0 - w / no_load) * w, 1e-12, "motor power");
}

/// The effort acts on both of the joint's bodies, equal and opposite.
/// - A motor between a free frame and its rotor, both centred on the
///   axis, weightless: `ω_rotor = τ·t/I_rotor` and `ω_frame = −τ·t/I_frame`.
/// - A ram on a carriage, both on slides along X: `F` pushes the ram ahead
///   at `F/m_ram` and the carriage back at `F/m_carriage`.
#[test]
fn an_effort_loads_both_bodies_of_its_joint() {
    let torque = 0.4;
    let (i_frame, i_rotor) = (0.2, 0.05);
    let mut sys = System::new("motor on a free frame");
    sys.add_body(ground()).unwrap();
    sys.add_body(part(
        2,
        3.0,
        DVec3::ZERO,
        DVec3::new(0.1, 0.1, i_frame),
        DVec3::ZERO,
        DQuat::IDENTITY,
    ))
    .unwrap();
    sys.add_body(part(
        3,
        1.0,
        DVec3::ZERO,
        DVec3::new(0.01, 0.01, i_rotor),
        DVec3::ZERO,
        DQuat::IDENTITY,
    ))
    .unwrap();
    marker(&mut sys, 1, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 3, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    sys.add_force(effort(5, rotation(1), Function::constant(torque)))
        .unwrap();
    let sim = simulate(&sys, &grid(1.0, 0.1), &HhtSettings::default()).unwrap();
    for f in &sim.frames {
        let t = f.time;
        close(
            f.velocity[&BodyId(3)].angular.z,
            torque * t / i_rotor,
            1e-9,
            "rotor rate",
        );
        close(
            f.velocity[&BodyId(2)].angular.z,
            -torque * t / i_frame,
            1e-9,
            "frame rate",
        );
    }

    let force = 6.0;
    let (m_carriage, m_ram) = (3.0, 1.0);
    let along_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let mut sys = System::new("ram on a carriage");
    sys.add_body(ground()).unwrap();
    sys.add_body(part(
        2,
        m_carriage,
        DVec3::ZERO,
        DVec3::ONE,
        DVec3::ZERO,
        DQuat::IDENTITY,
    ))
    .unwrap();
    sys.add_body(part(
        3,
        m_ram,
        DVec3::ZERO,
        DVec3::ONE,
        DVec3::new(0.5, 0.0, 0.0),
        DQuat::IDENTITY,
    ))
    .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, along_x);
    marker(&mut sys, 2, 2, DVec3::ZERO, along_x);
    marker(&mut sys, 3, 2, DVec3::new(0.5, 0.0, 0.0), along_x);
    marker(&mut sys, 4, 3, DVec3::ZERO, along_x);
    joint(&mut sys, 1, JointKind::Prismatic, 1, 2);
    joint(&mut sys, 2, JointKind::Prismatic, 3, 4);
    let ram = (JointId(2), DriverSlot::Translation);
    sys.add_force(effort(5, ram, Function::constant(force)))
        .unwrap();
    let sim = simulate(&sys, &grid(1.0, 0.1), &HhtSettings::default()).unwrap();
    for f in &sim.frames {
        let t = f.time;
        let x = |b: u64| f.state.body_pose(BodyId(b)).unwrap().0.x;
        close(x(3), 0.5 + 0.5 * force / m_ram * t * t, 1e-9, "ram");
        close(x(2), -0.5 * force / m_carriage * t * t, 1e-9, "carriage");
    }
}

/// A constant torque holds a pendulum out at `M·g·L·sin θ = τ`. The hinge
/// carries the weight and none of the torque about its axis.
#[test]
fn an_effort_holds_a_pendulum_out() {
    let torque = 3.0;
    let mut sys = pendulum(0.2);
    sys.add_force(effort(5, rotation(1), Function::constant(torque)))
        .unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let theta = eq.state.joint_angle(JointId(1)).unwrap();
    close(theta, (torque / (M * G * L)).asin(), 1e-12, "held angle");
    let hinge = &eq.reactions(&sys).unwrap()[0];
    close_v(
        hinge.force_on_i,
        DVec3::new(0.0, -M * G, 0.0),
        1e-12,
        "hinge force",
    );
    assert!(
        hinge.torque_on_i.z.abs() < 1e-12,
        "axial torque {}",
        hinge.torque_on_i.z
    );
}

/// Efforts affine in the joint's own coordinate and rate are the joint
/// spring-damper: the same equilibrium, modes and motion.
#[test]
fn an_affine_effort_is_the_joint_spring_damper() {
    let (k, c, free) = (3.0, 0.2, 0.1);
    let mut spring = pendulum(0.6);
    spring
        .add_force(ForceElement::JointSpringDamper {
            id: ForceId(5),
            name: "spring".into(),
            joint: JointId(1),
            slot: DriverSlot::Rotation,
            stiffness: k,
            damping: c,
            free_value: free,
            preload: 0.0,
        })
        .unwrap();
    let mut efforts = pendulum(0.6);
    let stiff = Function::linear(coordinate_of(rotation(1)), k * free, -k);
    efforts.add_force(effort(5, rotation(1), stiff)).unwrap();
    efforts
        .add_force(effort(
            6,
            rotation(1),
            Function::linear(rate_of(rotation(1)), 0.0, -c),
        ))
        .unwrap();

    let at_rest = |sys: &System| static_equilibrium(sys, 0.0, None).unwrap();
    let (a, b) = (at_rest(&spring), at_rest(&efforts));
    let angle = |s: &KinematicState| s.joint_angle(JointId(1)).unwrap();
    close(angle(&b.state), angle(&a.state), 1e-14, "equilibrium");
    let (ma, mb) = (
        modal_analysis(&spring, 0.0, &a.state).unwrap(),
        modal_analysis(&efforts, 0.0, &b.state).unwrap(),
    );
    assert_eq!(ma.modes.len(), 1);
    close(
        mb.modes[0].frequency_hz,
        ma.modes[0].frequency_hz,
        1e-9,
        "frequency",
    );
    close(
        mb.modes[0].damping_ratio,
        ma.modes[0].damping_ratio,
        1e-9,
        "damping",
    );

    let run = |sys: &System| {
        simulate(
            sys,
            &grid(2.0, 0.05),
            &HhtSettings::fixed(DEFAULT_ALPHA, 1e-3),
        )
        .unwrap()
    };
    let worst = run(&spring)
        .frames
        .iter()
        .zip(run(&efforts).frames.iter())
        .map(|(x, y)| (angle(&x.state) - angle(&y.state)).abs())
        .fold(0.0, f64::max);
    assert!(worst < 1e-12, "motion differs by {worst:e}");
}

/// Three slides in series along X, each sprung, and an effort on the first
/// that reads the third's coordinate, `−k_c·x₃`: the stiffness is no
/// longer symmetric, and the modes are the roots of
/// `det(K − ω²·M)`, with `M_ij` the mass carried past both slides
/// (`Σ m_b` over the bodies from slide `max(i, j)` on). The effort loads
/// bodies its function does not read, which the solvers' coupling graph
/// must know.
#[test]
fn an_effort_may_read_another_joint() {
    let masses = [3.0, 2.0, 1.0];
    let springs = [200.0, 120.0, 50.0];
    let coupling = 15.0;
    let along_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let mut sys = System::new("three slides");
    sys.add_body(ground()).unwrap();
    for (k, m) in masses.iter().enumerate() {
        let at = DVec3::new(0.5 * k as f64, 0.0, 0.0);
        sys.add_body(part(
            k as u64 + 2,
            *m,
            DVec3::ZERO,
            DVec3::ONE,
            at,
            DQuat::IDENTITY,
        ))
        .unwrap();
        let tip = if k == 0 {
            DVec3::ZERO
        } else {
            DVec3::new(0.5, 0.0, 0.0)
        };
        marker(&mut sys, 2 * k as u64 + 1, k as u64 + 1, tip, along_x);
        marker(
            &mut sys,
            2 * k as u64 + 2,
            k as u64 + 2,
            DVec3::ZERO,
            along_x,
        );
        joint(
            &mut sys,
            k as u64 + 1,
            JointKind::Prismatic,
            2 * k as u64 + 1,
            2 * k as u64 + 2,
        );
        sys.add_force(ForceElement::JointSpringDamper {
            id: ForceId(k as u64 + 1),
            name: format!("spring {}", k + 1),
            joint: JointId(k as u64 + 1),
            slot: DriverSlot::Translation,
            stiffness: springs[k],
            damping: 0.0,
            free_value: 0.0,
            preload: 0.0,
        })
        .unwrap();
    }
    let slide = |j: u64| (JointId(j), DriverSlot::Translation);
    let reads_third = Function::linear(coordinate_of(slide(3)), 0.0, -coupling);
    sys.add_force(effort(5, slide(1), reads_third)).unwrap();
    assert_eq!(sys.forces[&ForceId(5)].measured_joint(), Some(slide(3)));
    assert_eq!(sys.forces[&ForceId(5)].loaded_joint(), Some(slide(1)));

    let carried = |i: usize| masses[i..].iter().sum::<f64>();
    let mass = |i: usize, j: usize| carried(i.max(j));
    let mut stiffness = [[0.0; 3]; 3];
    for (i, k) in springs.iter().enumerate() {
        stiffness[i][i] = *k;
    }
    stiffness[0][2] = coupling;
    let det = |a: [[f64; 3]; 3]| {
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    };
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let modal = modal_analysis(&sys, 0.0, &eq.state).unwrap();
    assert_eq!(modal.modes.len(), 3);
    for mode in &modal.modes {
        assert!(
            mode.real.abs() < 1e-9 * mode.imag.abs(),
            "an undamped mode: {mode:?}"
        );
        let w2 = mode.imag * mode.imag;
        let shifted: [[f64; 3]; 3] =
            std::array::from_fn(|i| std::array::from_fn(|j| stiffness[i][j] - w2 * mass(i, j)));
        let residual = det(shifted) / det(stiffness);
        assert!(
            residual.abs() < 1e-9,
            "ω² = {w2}: det(K − ω²M)/det K = {residual:e}"
        );
    }
}

/// Validation, serialization and the MJCF export.
/// - The joint it loads and the one its function measures must both exist
///   and have the slot.
/// - It exports as a MuJoCo actuator when constant or affine in its own
///   coordinate or rate, and not otherwise.
#[test]
fn joint_efforts_validate_round_trip_and_export() {
    let mut sys = pendulum(0.3);
    let motor = Function::linear(rate_of(rotation(1)), 2.0, -0.2);
    sys.add_force(effort(5, rotation(1), motor)).unwrap();
    let element = &sys.forces[&ForceId(5)];
    assert_eq!(element.loaded_joint(), Some(rotation(1)));
    assert_eq!(element.measured_joint(), Some(rotation(1)));
    let text = serde_json::to_string(&sys).unwrap();
    assert!(text.contains("\"kind\":\"joint_effort\""), "{text}");
    assert_eq!(serde_json::from_str::<System>(&text).unwrap(), sys);

    let xml = write_mjcf(&sys).unwrap();
    assert!(
        xml.contains(
            "<general name=\"e5\" joint=\"j1\" biastype=\"affine\" biasprm=\"2 0 -0.2\"/>"
        ),
        "{xml}"
    );

    let refused = |f: ForceElement| {
        let mut s = pendulum(0.3);
        s.add_force(f).unwrap();
        s.validate().unwrap_err().code
    };
    assert_eq!(
        refused(effort(5, rotation(2), Function::constant(1.0))),
        codes::DANGLING_JOINT
    );
    assert_eq!(
        refused(effort(
            5,
            (JointId(1), DriverSlot::Translation),
            Function::constant(1.0)
        )),
        codes::SLOT_UNSUPPORTED
    );
    assert_eq!(
        refused(effort(
            5,
            rotation(1),
            Function::linear(rate_of(rotation(3)), 0.0, 1.0)
        )),
        codes::DANGLING_JOINT
    );

    let mut harmonic = pendulum(0.3);
    let history = Function::of_time(DriverProfile::Harmonic {
        offset: 0.0,
        amplitude: 1.0,
        frequency_hz: 2.0,
        phase: 0.0,
    });
    harmonic.add_force(effort(5, rotation(1), history)).unwrap();
    assert_eq!(
        write_mjcf(&harmonic).unwrap_err().code,
        codes::MJCF_UNSUPPORTED
    );
}
