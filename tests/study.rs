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
