//! M4: the study API and result tables — the kernel-neutral integration
//! surface (data contracts, one entry point, CSV export).

mod common;

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

/// The benchmark pendulum at 0.6 rad with a marker at the tip.
fn swing() -> System {
    let mut sys = pendulum(0.6);
    marker(&mut sys, 3, 2, DVec3::new(0.0, -0.9, 0.0), DQuat::IDENTITY);
    sys
}

fn angle_measure() -> MeasureRequest {
    MeasureRequest::JointCoordinate {
        name: "hinge".into(),
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    }
}

/// The study document is a stable contract: the JSON form is pinned, it
/// round-trips, and a sparse document fills in the integrator defaults.
#[test]
fn study_documents_are_stable() {
    let study = Study {
        name: "swing".into(),
        analysis: Analysis::Dynamic {
            integrator: Integrator {
                error_tol: Some(1e-7),
                ..Integrator::default()
            },
            modes: None,
            lowest: None,
        },
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 1.0,
            step: 0.01,
        },
        measures: vec![
            angle_measure(),
            MeasureRequest::Point {
                name: "tip".into(),
                body: BodyId(2),
                local: DVec3::new(0.0, -0.9, 0.0),
            },
        ],
        reactions: true,
    };
    let json = serde_json::to_string(&study).unwrap();
    assert_eq!(
        json,
        r#"{"name":"swing","analysis":{"kind":"dynamic","integrator":{"alpha":-0.3,"step":0.001,"error_tol":1e-7,"min_step":1e-9,"max_step":null,"max_newton":12,"newton_tol":1e-9}},"output":{"grid":"uniform","start":0.0,"end":1.0,"step":0.01},"measures":[{"measure":"joint_coordinate","name":"hinge","joint":1,"slot":"rotation"},{"measure":"point","name":"tip","body":2,"local":[0.0,-0.9,0.0]}],"reactions":true}"#
    );
    assert_eq!(serde_json::from_str::<Study>(&json).unwrap(), study);
    let sparse: Study = serde_json::from_str(
        r#"{"name":"s","analysis":{"kind":"dynamic"},"output":{"grid":"times","times":[0.0,0.5]}}"#,
    )
    .unwrap();
    assert_eq!(
        sparse.analysis,
        Analysis::Dynamic {
            integrator: Integrator::default(),
            modes: None,
            lowest: None,
        }
    );
    assert!(sparse.reactions && sparse.measures.is_empty());
}

/// A kinematic study of the driven pendulum reports the motor effort
/// (inverse dynamics, `I_o·θ̈ + m·g·l·sin θ`) and the hinge angle measure
/// on every frame.
#[test]
fn kinematic_study_reports_efforts() {
    let mut sys = swing();
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Harmonic {
            offset: 0.2,
            amplitude: 0.7,
            frequency_hz: 0.8,
            phase: 0.0,
        },
    });
    let study = Study {
        name: "driven".into(),
        analysis: Analysis::Kinematic,
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 1.0,
            step: 0.1,
        },
        measures: vec![angle_measure()],
        reactions: true,
    };
    let result = run_study(&sys, &study).unwrap();
    assert_eq!(result.frames.len(), 11);
    for frame in &result.frames {
        let s = sys.drivers[0].sample(frame.time);
        let motor = frame
            .reactions
            .iter()
            .find(|r| r.owner == EquationOwner::Driver(0))
            .unwrap();
        close(
            motor.effort.unwrap(),
            i_hinge() * s.acceleration + M * G * L * s.value.sin(),
            1e-9,
            "effort",
        );
        match &frame.measures[0] {
            MeasureValue::JointCoordinate { motion, .. } => {
                close(motion.value, s.value, 1e-10, "angle")
            }
            other => panic!("unexpected {other:?}"),
        }
    }
}

/// A dynamic study is `simulate` plus the tables: the same trajectory, the
/// reactions and audits on every frame, a JSON round trip and a CSV table
/// with one row per output time.
#[test]
fn dynamic_study_tables() {
    let sys = swing();
    let study = Study {
        name: "swing".into(),
        analysis: Analysis::Dynamic {
            integrator: Integrator::default(),
            modes: None,
            lowest: None,
        },
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 0.5,
            step: 0.05,
        },
        measures: vec![
            angle_measure(),
            MeasureRequest::Marker {
                name: "tip".into(),
                marker: MarkerId(3),
            },
        ],
        reactions: true,
    };
    let result = run_study(&sys, &study).unwrap();
    let times: Vec<f64> = (0..=10).map(|k| k as f64 * 0.05).collect();
    let sim = simulate(&sys, &times, &HhtSettings::default()).unwrap();
    assert_eq!(result.frames.len(), sim.frames.len());
    for (r, f) in result.frames.iter().zip(&sim.frames) {
        assert_eq!(
            r.bodies[&BodyId(2)].position,
            f.state.body_pose(BodyId(2)).unwrap().0
        );
        assert_eq!(r.reactions.len(), 1);
        assert!(r.reactions[0].unique);
    }
    assert_eq!(result.stats, Some(sim.stats));
    let e0 = result.frames[0].energy;
    let e1 = result.frames.last().unwrap().energy;
    close(
        e1.kinetic + e1.gravity,
        e0.kinetic + e0.gravity,
        1e-5,
        "energy audit",
    );
    let json = serde_json::to_string(&result).unwrap();
    assert_eq!(serde_json::from_str::<StudyResult>(&json).unwrap(), result);
    let csv = result.to_csv();
    let lines: Vec<&str> = csv.lines().collect();
    assert_eq!(lines.len(), 12, "header + 11 rows");
    let header: Vec<&str> = lines[0].split(',').collect();
    for column in [
        "time",
        "b2.x",
        "b2.qw",
        "b2.alz",
        "j1.fx",
        "j1.tz",
        "hinge.q",
        "tip.wz",
        "energy.kinetic",
        "momentum.hz",
    ] {
        assert!(header.contains(&column), "missing column {column}");
    }
    assert!(lines.iter().all(|l| l.split(',').count() == header.len()));
}

/// A static study is a quasi-static sweep: the motor slowly lifting the
/// pendulum holds it with `m·g·l·sin θ(t)` at every output time.
#[test]
fn static_study_is_quasi_static() {
    let mut sys = swing();
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant {
            start: 0.0,
            rate: 0.5,
        },
    });
    let study = Study {
        name: "lift".into(),
        analysis: Analysis::Static,
        output: TimeGrid::Times {
            times: vec![0.0, 0.5, 1.0, 2.0, 3.0],
        },
        measures: Vec::new(),
        reactions: true,
    };
    let result = run_study(&sys, &study).unwrap();
    for frame in &result.frames {
        let theta = 0.5 * frame.time;
        let motor = frame
            .reactions
            .iter()
            .find(|r| r.owner == EquationOwner::Driver(0))
            .unwrap();
        close(
            motor.effort.unwrap(),
            M * G * L * theta.sin(),
            1e-9,
            "holding torque",
        );
        assert_eq!(frame.bodies[&BodyId(2)].velocity, Twist::default());
    }
}

/// Unusable studies are data.
#[test]
fn bad_studies_are_refused() {
    let sys = swing();
    let base = Study {
        name: "x".into(),
        analysis: Analysis::Dynamic {
            integrator: Integrator::default(),
            modes: None,
            lowest: None,
        },
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 1.0,
            step: 0.0,
        },
        measures: Vec::new(),
        reactions: false,
    };
    assert_eq!(run_study(&sys, &base).unwrap_err().code, codes::BAD_STUDY);
    let missing = Study {
        output: TimeGrid::Times { times: vec![0.0] },
        measures: vec![MeasureRequest::Marker {
            name: "ghost".into(),
            marker: MarkerId(42),
        }],
        ..base.clone()
    };
    assert_eq!(
        run_study(&sys, &missing).unwrap_err().code,
        codes::BAD_STUDY
    );
    let wrong_slot = Study {
        output: TimeGrid::Times { times: vec![0.0] },
        measures: vec![MeasureRequest::JointCoordinate {
            name: "slide".into(),
            joint: JointId(1),
            slot: DriverSlot::Translation,
        }],
        ..base
    };
    assert_eq!(
        run_study(&sys, &wrong_slot).unwrap_err().code,
        codes::BAD_STUDY
    );
}

/// Load-dependent pin friction on the swing's hinge (element 10).
fn pin() -> ForceElement {
    ForceElement::JointFriction {
        id: ForceId(10),
        name: "pin".into(),
        joint: JointId(1),
        mu_static: 0.3,
        mu_dynamic: 0.3,
        stiction_velocity: 1.0e-3,
        friction_velocity: 1.0e-3,
        reaction_force: true,
        pin_radius: 0.02,
        thrust_arm: 0.0,
        bending_arm: 0.0,
        preload: 0.0,
        max_stiction_deformation: 1.0e-4,
    }
}

/// The swing with its rubbing [`pin`], and a ball resting on a ground
/// plane beside it (contact element 11, a linear spring of stiffness
/// [`BALL_K`]).
fn rubbing_swing_and_ball() -> System {
    let mut sys = swing();
    sys.add_force(pin()).unwrap();
    let up = DQuat::from_rotation_arc(DVec3::Z, DVec3::Y);
    marker(&mut sys, 4, 1, DVec3::new(2.0, -1.0, 0.0), up);
    let sag = M * G / BALL_K;
    let at = DVec3::new(2.0, -1.0 + BALL_R - sag, 0.0);
    sys.add_body(part(3, M, DVec3::ZERO, DVec3::splat(0.01), at, DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 5, 3, DVec3::ZERO, DQuat::IDENTITY);
    sys.add_force(ForceElement::Contact {
        id: ForceId(11),
        name: "ball".into(),
        first: ContactGeometry::Sphere {
            marker: MarkerId(5),
            radius: BALL_R,
        },
        second: ContactGeometry::Plane { marker: MarkerId(4) },
        impact: Impact {
            stiffness: BALL_K,
            exponent: 1.0,
            damping: 50.0,
            damping_depth: 1.0e-5,
        },
        friction: None,
    })
    .unwrap();
    sys
}

const BALL_K: f64 = 1.0e5;
const BALL_R: f64 = 0.05;

/// Joint friction and contact loads are reported like the reactions: on
/// every frame, the same as the frames of `simulate` report them, in the
/// JSON and as `e{id}` columns of the CSV.
#[test]
fn friction_and_contact_loads_reach_the_tables() {
    let sys = rubbing_swing_and_ball();
    let study = Study {
        name: "rubbing".into(),
        analysis: Analysis::Dynamic {
            integrator: Integrator::default(),
            modes: None,
            lowest: None,
        },
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 0.2,
            step: 0.05,
        },
        measures: Vec::new(),
        reactions: true,
    };
    let result = run_study(&sys, &study).unwrap();
    let times: Vec<f64> = (0..=4).map(|k| k as f64 * 0.05).collect();
    let sim = simulate(&sys, &times, &HhtSettings::default()).unwrap();
    for (r, f) in result.frames.iter().zip(&sim.frames) {
        assert_eq!(r.friction, f.friction(&sys).unwrap());
        assert_eq!(r.contacts, f.contacts(&sys).unwrap());
    }
    let json = serde_json::to_string(&result).unwrap();
    assert_eq!(serde_json::from_str::<StudyResult>(&json).unwrap(), result);

    let csv = result.to_csv();
    let lines: Vec<&str> = csv.lines().collect();
    let header: Vec<&str> = lines[0].split(',').collect();
    assert!(lines.iter().all(|l| l.split(',').count() == header.len()));
    let column = |name: &str, row: usize| -> f64 {
        let k = header.iter().position(|h| *h == name).unwrap_or_else(|| panic!("no {name}"));
        lines[row + 1].split(',').nth(k).unwrap().parse().unwrap()
    };
    let last = result.frames.len() - 1;
    let friction = result.frames[last].friction[0];
    assert_eq!(column("e10.load", last), friction.normal_load);
    assert_eq!(column("e10.torque", last), friction.torque);
    assert!(friction.torque > 0.0, "the swinging pin rubs");
    // The resting ball: its weight on the plane, straight up.
    close(column("e11.normal", last), M * G, 1e-6, "ball on the plane");
    close(column("e11.fy", last), M * G, 1e-6, "contact force up");
    close(column("e11.fx", last), 0.0, 1e-6, "no sideways force");
    // Through the ball's centre (its marker): no torque about it.
    close(column("e11.tz", last).hypot(column("e11.tx", last)), 0.0, 1e-9, "no torque");
    close(column("e11.depth", last), M * G / BALL_K, 1e-6, "resting penetration");
}

/// A static study reports the contact holding the equilibrium (the ball's
/// weight at its static penetration), and a kinematic one the friction of
/// the driven motion even without reactions (its inverse dynamics).
#[test]
fn static_and_kinematic_studies_report_the_loads() {
    let motor = Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant {
            start: 0.6,
            rate: 1.0,
        },
    };
    let mut sys = rubbing_swing_and_ball();
    sys.add_driver(motor.clone());
    let study = |analysis| Study {
        name: "loads".into(),
        analysis,
        output: TimeGrid::Times {
            times: vec![0.0, 0.5],
        },
        measures: Vec::new(),
        reactions: false,
    };
    let statics = run_study(&sys, &study(Analysis::Static)).unwrap();
    for frame in &statics.frames {
        let normal: f64 = frame.contacts.iter().map(|c| c.normal_force).sum();
        close(normal, M * G, 1e-9, "static contact load");
        close(frame.contacts[0].depth, M * G / BALL_K, 1e-9, "static penetration");
    }
    // A kinematic sweep needs every body driven: the swing alone.
    let mut driven = swing();
    driven.add_force(pin()).unwrap();
    driven.add_driver(motor);
    let sweep = run_study(&driven, &study(Analysis::Kinematic)).unwrap();
    let frames = kinematic_sweep(&driven, &[0.0, 0.5]).unwrap();
    for (r, f) in sweep.frames.iter().zip(&frames) {
        assert!(r.reactions.is_empty());
        assert!(r.contacts.is_empty());
        let solved = forward_dynamics(&driven, f.time, &f.state, &f.velocity).unwrap();
        assert_eq!(r.friction, solved.friction(&driven).unwrap());
        assert!(r.friction[0].torque > 0.0, "the driven pin rubs");
    }
}

/// A dynamic study with `"method": "dormand_prince"` runs Dormand–Prince
/// (`simulate_runge_kutta`) with the document's step settings: its frames
/// and work counters are that run's, and the method round-trips. Without
/// a method a document is HHT's, as before.
#[test]
fn a_dynamic_study_runs_dormand_prince() {
    let sys = swing();
    let study: Study = serde_json::from_str(
        r#"{"name":"swing","analysis":{"kind":"dynamic","integrator":{"method":"dormand_prince","error_tol":1e-9}},"output":{"grid":"uniform","start":0.0,"end":0.5,"step":0.05}}"#,
    )
    .unwrap();
    let Analysis::Dynamic { integrator, .. } = &study.analysis else {
        panic!("a dynamic study");
    };
    assert_eq!(integrator.method, IntegrationMethod::DormandPrince);
    let json = serde_json::to_string(&study).unwrap();
    assert!(json.contains(r#""method":"dormand_prince""#), "{json}");
    assert_eq!(serde_json::from_str::<Study>(&json).unwrap(), study);
    let result = run_study(&sys, &study).unwrap();
    let times: Vec<f64> = (0..=10).map(|k| k as f64 * 0.05).collect();
    let settings = RungeKuttaSettings {
        error_tol: Some(1e-9),
        ..RungeKuttaSettings::default()
    };
    let sim = simulate_runge_kutta(&sys, &times, &settings).unwrap();
    assert_eq!(result.stats, Some(sim.stats));
    assert!(sim.stats.evaluations > 0 && sim.stats.newton_iterations == 0);
    for (r, f) in result.frames.iter().zip(&sim.frames) {
        assert_eq!(r.bodies[&BodyId(2)].position, f.state.body_pose(BodyId(2)).unwrap().0);
    }
    let hht: Study = serde_json::from_str(
        r#"{"name":"s","analysis":{"kind":"dynamic","integrator":{"error_tol":1e-9}},"output":{"grid":"times","times":[0.0,0.5]}}"#,
    )
    .unwrap();
    let Analysis::Dynamic { integrator, .. } = &hht.analysis else {
        panic!("a dynamic study");
    };
    assert_eq!(integrator.method, IntegrationMethod::Hht);
}

/// Every frame reports every joint's coordinates without a measure asked
/// for them (cad-rs/mbd#5), as the commercial tools plot them: a crank
/// motor three turns on (the angle unwrapped), a slide, a cylindrical
/// joint's turn and slide, and no entry for a fixed joint, which has
/// neither. They follow the drivers, equal the measure of the same
/// coordinate, and reach the JSON and the CSV.
#[test]
fn every_frame_reports_the_joint_coordinates() {
    let mut sys = System::new("joints");
    sys.add_body(ground()).unwrap();
    for k in 0..4_u64 {
        let at = DVec3::new(k as f64, 0.0, 0.0);
        sys.add_body(part(k + 2, 1.0, DVec3::ZERO, DVec3::splat(0.1), at, DQuat::IDENTITY))
            .unwrap();
        marker(&mut sys, 10 + k, 1, at, DQuat::IDENTITY);
        marker(&mut sys, 20 + k, k + 2, DVec3::ZERO, DQuat::IDENTITY);
    }
    let kinds = [JointKind::Revolute, JointKind::Prismatic, JointKind::Cylindrical, JointKind::Fixed];
    for (k, kind) in (0..4_u64).zip(kinds) {
        joint(&mut sys, k + 1, kind, 10 + k, 20 + k);
    }
    for (joint, slot, profile) in [
        (1, DriverSlot::Rotation, DriverProfile::Constant { start: 0.3, rate: 20.0 }),
        (
            2,
            DriverSlot::Translation,
            DriverProfile::Harmonic { offset: 0.1, amplitude: 0.05, frequency_hz: 2.0, phase: 0.0 },
        ),
        (3, DriverSlot::Rotation, DriverProfile::Constant { start: 0.0, rate: -7.0 }),
        (3, DriverSlot::Translation, DriverProfile::Constant { start: 0.2, rate: 0.1 }),
    ] {
        sys.add_driver(Driver { joint: JointId(joint), slot, profile });
    }
    let study = Study {
        name: "joints".into(),
        analysis: Analysis::Kinematic,
        output: TimeGrid::Uniform { start: 0.0, end: 1.0, step: 0.1 },
        measures: vec![MeasureRequest::JointCoordinate {
            name: "crank".into(),
            joint: JointId(1),
            slot: DriverSlot::Rotation,
        }],
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    for frame in &result.frames {
        let ids: Vec<u64> = frame.joints.keys().map(|j| j.0).collect();
        assert_eq!(ids, [1, 2, 3], "t = {}", frame.time);
        assert!(frame.joints[&JointId(1)].translation.is_none());
        assert!(frame.joints[&JointId(2)].rotation.is_none());
        for (i, d) in sys.drivers.iter().enumerate() {
            let (s, got) = (d.sample(frame.time), frame.joint_coordinate(d.joint, d.slot).unwrap());
            let what = format!("driver {i} at t = {}", frame.time);
            close(got.value, s.value, 1e-10, &what);
            close(got.velocity, s.velocity, 1e-9, &what);
            close(got.acceleration, s.acceleration, 1e-8, &what);
        }
        let MeasureValue::JointCoordinate { motion, .. } = &frame.measures[0] else { panic!() };
        assert_eq!(Some(*motion), frame.joint_coordinate(JointId(1), DriverSlot::Rotation));
        assert_eq!(frame.joint_coordinate(JointId(4), DriverSlot::Rotation), None);
    }
    let last = result.frames.last().unwrap();
    close(last.joint_coordinate(JointId(1), DriverSlot::Rotation).unwrap().value, 20.3, 1e-10, "three turns on");
    let json = serde_json::to_string(&result).unwrap();
    assert!(json.contains(r#""joints":{"1":{"rotation":{"value":0.3,"#), "{}", &json[..400]);
    assert_eq!(serde_json::from_str::<StudyResult>(&json).unwrap(), result);
    let csv = result.to_csv();
    let header: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
    for column in ["j1.rotation.q", "j1.rotation.qdd", "j2.translation.qd", "j3.rotation.q", "j3.translation.q"] {
        assert!(header.contains(&column), "missing column {column}");
    }
    assert!(!header.iter().any(|c| c.starts_with("j1.translation") || c.starts_with("j4.")));
    let at = header.iter().position(|c| *c == "j1.rotation.q").unwrap();
    let row: Vec<f64> = csv.lines().last().unwrap().split(',').map(|v| v.parse().unwrap()).collect();
    close(row[at], 20.3, 1e-10, "the CSV's last row");
}
