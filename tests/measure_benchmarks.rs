//! Tier A benchmarks of the marker measures (`Argument::Displacement`,
//! `Velocity`, `Angle`, `AngularVelocity`: Adams' `DX`…, `VX`…, `AX`…,
//! `WX`…), as force functions, sensors and linear plant outputs read
//! them, against closed forms:
//! - on a driven cylinder they read its translation, its rate, its turn
//!   (wrapped into (−π, π]) and its spin; on a point of it turning, the
//!   circle's coordinates and velocity, in the ground's frame and in the
//!   turning frame (where the velocity is not the displacement's rate);
//! - a turn about each axis alone, read about that axis;
//! - a force of a displacement and a torque of an angle are a spring and a
//!   torsion spring (harmonic motion);
//! - a sensor on a displacement stops a drop at `√(2h/g)`;
//! - a linear plant's outputs of markers equal those of the joint they
//!   follow;
//! - the document and the gates.

mod common;

use std::f64::consts::{FRAC_PI_2, PI};

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

fn displacement(m1: u64, m2: u64, axis: MarkerAxis) -> Argument {
    Argument::Displacement {
        marker1: MarkerId(m1),
        marker2: MarkerId(m2),
        axis,
    }
}

fn velocity(m1: u64, m2: u64, axis: MarkerAxis) -> Argument {
    Argument::Velocity {
        marker1: MarkerId(m1),
        marker2: MarkerId(m2),
        axis,
    }
}

fn angle(m1: u64, m2: u64, axis: MarkerAxis) -> Argument {
    Argument::Angle {
        marker1: MarkerId(m1),
        marker2: MarkerId(m2),
        axis,
    }
}

fn spin(m1: u64, m2: u64, axis: MarkerAxis) -> Argument {
    Argument::AngularVelocity {
        marker1: MarkerId(m1),
        marker2: MarkerId(m2),
        axis,
    }
}

/// `x` wrapped into (−π, π].
fn wrapped(x: f64) -> f64 {
    let w = (x + PI).rem_euclid(2.0 * PI) - PI;
    if w == -PI {
        PI
    } else {
        w
    }
}

/// A body on a cylindrical joint along world Z (ground marker 1, body
/// marker 2 at its origin), turned by `θ = 4·sin 2t` (past ±π) and slid by
/// `z = 0.3·sin 3t`; marker 3 on it at radius `R` along its X. The measures
/// read the joint and the circle marker 3 runs on.
#[test]
fn measures_read_a_driven_cylinder() {
    use MarkerAxis::*;
    let r = 0.25;
    let mut sys = jointed(
        "cylinder",
        JointKind::Cylindrical,
        None,
        part(
            2,
            1.0,
            DVec3::ZERO,
            DVec3::ONE,
            DVec3::ZERO,
            DQuat::IDENTITY,
        ),
        (DQuat::IDENTITY, DQuat::IDENTITY),
    );
    marker(&mut sys, 3, 2, DVec3::new(r, 0.0, 0.0), DQuat::IDENTITY);
    let harmonic = |amplitude: f64, w: f64| DriverProfile::Harmonic {
        offset: 0.0,
        amplitude,
        frequency_hz: w / (2.0 * PI),
        phase: 0.0,
    };
    for (slot, profile) in [
        (DriverSlot::Rotation, harmonic(4.0, 2.0)),
        (DriverSlot::Translation, harmonic(0.3, 3.0)),
    ] {
        sys.add_driver(Driver {
            joint: JointId(1),
            slot,
            profile,
        });
    }
    let frames = kinematic_sweep(&sys, &grid(3.0, 0.05)).unwrap();
    let mut worst: f64 = 0.0;
    for f in &frames {
        let t = f.time;
        let (theta, rate) = (4.0 * (2.0 * t).sin(), 8.0 * (2.0 * t).cos());
        let (z, z_rate) = (0.3 * (3.0 * t).sin(), 0.9 * (3.0 * t).cos());
        let (s, c) = theta.sin_cos();
        let read = |a: Argument| measure(&sys, t, &f.state, &f.velocity, &a).unwrap();
        for (what, got, expected) in [
            ("translation", read(displacement(2, 1, Z)), z),
            ("off the axis", read(displacement(2, 1, X)), 0.0),
            ("translation rate", read(velocity(2, 1, Z)), z_rate),
            ("turn", read(angle(2, 1, Z)), wrapped(theta)),
            ("spin", read(spin(2, 1, Z)), rate),
            ("point x", read(displacement(3, 1, X)), r * c),
            ("point y", read(displacement(3, 1, Y)), r * s),
            ("point vy", read(velocity(3, 1, Y)), r * rate * c),
            ("point radius, turning", read(displacement(3, 2, X)), r),
            ("point vx, turning", read(velocity(3, 2, X)), 0.0),
            ("point vy, turning", read(velocity(3, 2, Y)), r * rate),
        ] {
            let error = (got - expected).abs();
            assert!(error < 1e-12, "t = {t}: {what} {got} vs {expected}");
            worst = worst.max(error);
        }
    }
    println!("driven cylinder: worst {worst:.1e}");
}

/// A body turned about one axis of the ground's frame alone reads that
/// turn about that axis, wrapped into (−π, π].
#[test]
fn a_turn_about_each_axis_reads_as_its_angle() {
    use MarkerAxis::*;
    for (axis, turn) in [
        (X, DQuat::from_rotation_x as fn(f64) -> DQuat),
        (Y, DQuat::from_rotation_y),
        (Z, DQuat::from_rotation_z),
    ] {
        for theta in [0.7, -2.9, 3.0, PI + 0.2] {
            let mut sys = System::new("turned");
            sys.add_body(ground()).unwrap();
            sys.add_body(part(
                2,
                1.0,
                DVec3::ZERO,
                DVec3::ONE,
                DVec3::new(0.1, 0.2, 0.3),
                turn(theta),
            ))
            .unwrap();
            marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
            marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
            let state = position_ic(&sys, 0.0).unwrap();
            let still = std::collections::BTreeMap::new();
            let got = measure(&sys, 0.0, &state, &still, &angle(2, 1, axis)).unwrap();
            close(
                got,
                wrapped(theta),
                1e-14,
                &format!("{axis:?} turn {theta}"),
            );
        }
    }
}

/// A force along a slide of `−k` times the slider's displacement, and a
/// torque about a hinge of `−k_t` times its angle, are a spring and a
/// torsion spring: `x₀·cos ωt`, `ω = √(k/m)`, and `θ₀·cos ωt`,
/// `ω = √(k_t/I_o)`.
#[test]
fn forces_of_measures_are_springs() {
    use MarkerAxis::*;
    let (k, x0) = (400.0, 0.05);
    let along_x = DQuat::from_rotation_y(FRAC_PI_2);
    let mut sys = jointed(
        "slider",
        JointKind::Prismatic,
        None,
        part(
            2,
            M,
            DVec3::ZERO,
            DVec3::ONE,
            DVec3::new(x0, 0.0, 0.0),
            DQuat::IDENTITY,
        ),
        (along_x, along_x),
    );
    sys.add_force(ForceElement::Force {
        id: ForceId(1),
        name: "spring".into(),
        marker: MarkerId(2),
        reference: None,
        direction: DVec3::X,
        magnitude: Function::linear(displacement(2, 1, Z), 0.0, -k),
    })
    .unwrap();
    let omega = (k / M).sqrt();
    let sim = simulate(&sys, &grid(2.0, 0.01), &HhtSettings::fixed(0.0, 1e-4)).unwrap();
    let worst = sim
        .frames
        .iter()
        .map(|f| (f.state.body_pose(BodyId(2)).unwrap().0.x - x0 * (omega * f.time).cos()).abs())
        .fold(0.0, f64::max);
    assert!(worst < 1e-5 * x0, "spring error {worst:e}");

    let (kt, theta0) = (3.0, 0.3);
    let mut sys = pendulum(theta0);
    sys.gravity = None;
    sys.add_force(ForceElement::Torque {
        id: ForceId(1),
        name: "torsion".into(),
        marker: MarkerId(2),
        reference: Some(MarkerId(1)),
        direction: DVec3::Z,
        magnitude: Function::linear(angle(2, 1, Z), 0.0, -kt),
    })
    .unwrap();
    let omega = (kt / i_hinge()).sqrt();
    let sim = simulate(&sys, &grid(3.0, 0.01), &HhtSettings::fixed(0.0, 1e-3)).unwrap();
    let worst = sim
        .frames
        .iter()
        .map(|f| (f.state.joint_angle(JointId(1)).unwrap() - theta0 * (omega * f.time).cos()).abs())
        .fold(0.0, f64::max);
    assert!(worst < 1e-5 * theta0, "torsion error {worst:e}");
}

/// A sensor on a falling body's displacement below a ground marker stops
/// the drop at depth `h` after `√(2h/g)`.
#[test]
fn a_sensor_on_a_displacement_stops_a_drop() {
    let h = 0.8;
    let mut sys = System::new("drop");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    sys.add_body(part(
        2,
        1.0,
        DVec3::ZERO,
        DVec3::ONE,
        DVec3::ZERO,
        DQuat::IDENTITY,
    ))
    .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    sys.add_sensor(Sensor {
        id: SensorId(1),
        name: "depth".into(),
        measure: displacement(2, 1, MarkerAxis::Y),
        threshold: -h,
        crossing: Crossing::Falling,
        tolerance: 1e-9,
    })
    .unwrap();
    let sim = simulate(&sys, &grid(1.0, 0.1), &HhtSettings::default()).unwrap();
    let stopped = sim.stopped.expect("the sensor stops the run");
    close(stopped.time, (2.0 * h / G).sqrt(), 1e-6, "drop time");
    close(stopped.value, -h, 1e-8, "drop depth");
}

/// A linear plant's outputs of markers equal those of the joint they
/// follow: a slider on a spring (its displacement and velocity along the
/// slide) and a pendulum held out by a torsion spring (its angle and spin
/// about the hinge), both driven by their joint's effort, at several
/// frequencies. The joint's rows are exact and the markers' differenced.
#[test]
fn plant_outputs_of_markers_match_their_joints() {
    use MarkerAxis::*;
    let along_x = DQuat::from_rotation_y(FRAC_PI_2);
    let mut slider = jointed(
        "slider",
        JointKind::Prismatic,
        None,
        part(2, M, DVec3::ZERO, DVec3::ONE, DVec3::ZERO, DQuat::IDENTITY),
        (along_x, along_x),
    );
    slider
        .add_force(ForceElement::JointSpringDamper {
            id: ForceId(1),
            name: "spring".into(),
            joint: JointId(1),
            slot: DriverSlot::Translation,
            stiffness: 400.0,
            damping: 3.0,
            free_value: 0.0,
            preload: 0.0,
        })
        .unwrap();
    // Held out near 1.8 rad by a torsion spring, where the angle is not
    // linear in the turn's coordinates.
    let mut hinge = pendulum(1.8);
    hinge
        .add_force(ForceElement::JointSpringDamper {
            id: ForceId(1),
            name: "spring".into(),
            joint: JointId(1),
            slot: DriverSlot::Rotation,
            stiffness: 50.0,
            damping: 0.5,
            free_value: 2.0,
            preload: 0.0,
        })
        .unwrap();
    for (sys, slot, outputs) in [
        (
            &slider,
            DriverSlot::Translation,
            [displacement(2, 1, Z), velocity(2, 1, Z)],
        ),
        (
            &hinge,
            DriverSlot::Rotation,
            [angle(2, 1, Z), spin(2, 1, Z)],
        ),
    ] {
        let joint = [
            Argument::JointCoordinate {
                joint: JointId(1),
                slot,
            },
            Argument::JointRate {
                joint: JointId(1),
                slot,
            },
        ];
        let eq = static_equilibrium(sys, 0.0, None).unwrap();
        let input = [PlantInput::JointEffort {
            joint: JointId(1),
            slot,
        }];
        let ours = linear_plant(sys, 0.0, &eq.state, &input, &outputs).unwrap();
        let theirs = linear_plant(sys, 0.0, &eq.state, &input, &joint).unwrap();
        let mut worst: f64 = 0.0;
        for w in [0.0, 1.0, 10.0, 100.0] {
            let (a, b) = (ours.frequency_response(w), theirs.frequency_response(w));
            for o in 0..2 {
                let (x, y) = (a[o][0], b[o][0]);
                let size = y[0].hypot(y[1]);
                let gap = (x[0] - y[0]).hypot(x[1] - y[1]);
                assert!(
                    gap <= 1e-9 * size,
                    "{slot:?} output {o} at ω = {w}: {x:?} vs {y:?}"
                );
                worst = worst.max(gap / size);
            }
        }
        println!("{slot:?}: markers against the joint, worst {worst:.1e} relative");
        let script = ours.to_matlab();
        assert!(script.contains("m2-m1"), "{script}");
    }
}

/// The measures round-trip through a document; one on a missing marker is
/// refused where it is used.
#[test]
fn measures_round_trip_and_gate() {
    let arguments = [
        displacement(2, 1, MarkerAxis::X),
        velocity(2, 1, MarkerAxis::Y),
        angle(2, 1, MarkerAxis::Z),
        spin(2, 1, MarkerAxis::X),
    ];
    for a in arguments {
        let text = serde_json::to_string(&a).unwrap();
        assert_eq!(
            serde_json::from_str::<Argument>(&text).unwrap(),
            a,
            "{text}"
        );
    }
    assert_eq!(
        serde_json::to_string(&arguments[0]).unwrap(),
        r#"{"of":"displacement","marker1":2,"marker2":1,"axis":"x"}"#
    );
    let mut sys = pendulum(0.2);
    let state = position_ic(&sys, 0.0).unwrap();
    let still = std::collections::BTreeMap::new();
    let err = measure(&sys, 0.0, &state, &still, &angle(9, 1, MarkerAxis::Z)).unwrap_err();
    assert_eq!(err.code, codes::DANGLING_MARKER);
    sys.add_force(ForceElement::Torque {
        id: ForceId(1),
        name: "torsion".into(),
        marker: MarkerId(2),
        reference: None,
        direction: DVec3::Z,
        magnitude: Function::linear(angle(9, 1, MarkerAxis::Z), 0.0, 1.0),
    })
    .unwrap();
    assert_eq!(sys.validate().unwrap_err().code, codes::DANGLING_MARKER);
}

/// A frame of a system that has since lost a marker its joint holds: the
/// reports, the energy and the measures say so as data
/// ([`codes::DANGLING_MARKER`]) instead of failing on the missing marker.
#[test]
fn reports_on_a_broken_system_are_errors() {
    let mut sys = pendulum(0.4);
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let rest = static_equilibrium(&sys, 0.0, None).unwrap();
    sys.markers.remove(&MarkerId(2));
    let dangling = |e: MbdError| assert_eq!(e.code, codes::DANGLING_MARKER, "{e}");
    dangling(frame.contacts(&sys).unwrap_err());
    dangling(frame.friction(&sys).unwrap_err());
    dangling(frame.limits(&sys).unwrap_err());
    dangling(rest.contacts(&sys).unwrap_err());
    dangling(rest.limits(&sys).unwrap_err());
    dangling(energy(&sys, &frame.state, &frame.velocity).unwrap_err());
    dangling(measure(&sys, 0.0, &frame.state, &frame.velocity, &Argument::Time).unwrap_err());
}
