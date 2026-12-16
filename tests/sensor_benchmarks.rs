//! Tier A benchmarks of sensors (Adams `SENSOR`): a run stops where a
//! measure crosses a threshold, located to the sensor's tolerance, in all
//! three analyses. The closed forms: a body falling to a height
//! (`√(2h/g)`), a large-amplitude pendulum through the bottom (a quarter
//! period `K(sin(θ₀/2))/ω₀`, and three quarters when only a rising
//! crossing counts), a driven crank's tip reaching a distance (the law of
//! cosines) and a quasi-static spring wound by a growing torque.

mod common;

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

const TOL: f64 = 1.0e-10;

fn sensor(id: u64, measure: Argument, threshold: f64, crossing: Crossing) -> Sensor {
    Sensor {
        id: SensorId(id),
        name: format!("sensor{id}"),
        measure,
        threshold,
        crossing,
        tolerance: TOL,
    }
}

fn tight() -> HhtSettings {
    HhtSettings {
        error_tol: Some(1.0e-10),
        ..HhtSettings::default()
    }
}

/// The complete elliptic integral of the first kind, by the
/// arithmetic-geometric mean.
fn elliptic_k(k: f64) -> f64 {
    let (mut a, mut b) = (1.0_f64, (1.0 - k * k).sqrt());
    while (a - b).abs() > 1e-15 {
        (a, b) = (0.5 * (a + b), (a * b).sqrt());
    }
    std::f64::consts::PI / (2.0 * a)
}

/// A free body dropped from 1 m stops where its height (the distance from
/// a ground marker below it) falls to 0.5 m: at `√(2·0.5/g)`, its height
/// there within the tolerance; every output time before it is kept.
#[test]
fn a_falling_body_stops_at_a_height() {
    let mut sys = System::new("drop");
    sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, M, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(0.0, 0.0, 1.0), DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    let height = Argument::Distance {
        marker1: MarkerId(1),
        marker2: MarkerId(2),
    };
    sys.add_sensor(sensor(1, height, 0.5, Crossing::Falling)).unwrap();
    let times = grid(1.0, 0.05);
    let sim = simulate(&sys, &times, &tight()).unwrap();
    let t_star = (2.0 * 0.5 / G).sqrt();
    let event = sim.stopped.expect("the sensor fires");
    assert_eq!(event.sensor, SensorId(1));
    close(event.time, t_star, 1.0e-9, "time at 0.5 m");
    let last = sim.frames.last().unwrap();
    assert_eq!(last.time, event.time);
    let z = last.state.body_pose(BodyId(2)).unwrap().0.z;
    assert!((z - 0.5).abs() <= TOL, "height {z}");
    assert!((event.value - 0.5).abs() <= TOL);
    let kept = times.iter().filter(|t| **t < t_star).count();
    assert_eq!(sim.frames.len(), kept + 1, "the output times before it, then the crossing");
}

/// A pendulum released at 1 rad passes the bottom (its hinge angle falls
/// through 0) a quarter period on, `K(sin(θ₀/2))/ω₀` with
/// `ω₀ = √(M·g·L/I)`. A sensor that watches a rising angle lets that pass
/// and fires on the way back, three quarters of a period on.
#[test]
fn a_pendulum_sensor_fires_the_way_it_watches() {
    let theta0: f64 = 1.0;
    let omega0 = (M * G * L / i_hinge()).sqrt();
    let quarter = elliptic_k((0.5 * theta0).sin()) / omega0;
    let angle = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    for (crossing, expected) in [
        (Crossing::Falling, quarter),
        (Crossing::Either, quarter),
        (Crossing::Rising, 3.0 * quarter),
    ] {
        let mut sys = pendulum(theta0);
        sys.add_sensor(sensor(1, angle, 0.0, crossing)).unwrap();
        let sim = simulate(&sys, &grid(3.0, 0.1), &tight()).unwrap();
        let event = sim.stopped.expect("the sensor fires");
        close(event.time, expected, 1.0e-7, &format!("{crossing:?} crossing of the bottom"));
        let last = sim.frames.last().unwrap();
        let at = last.state.joint_angle(JointId(1)).unwrap();
        assert!(at.abs() <= TOL, "{crossing:?}: angle {at}");
    }
}

/// A crank of radius 0.1 m driven at 1 rad/s about a hinge 0.3 m from a
/// ground point: its tip gets 0.25 m from the point at
/// `cos t = (r² + d² − D²)/(2·r·d)` on the way out (it starts at `d − r`,
/// the closest). A kinematic study stops there.
#[test]
fn a_driven_crank_stops_at_a_distance() {
    let (r, d, reach) = (0.1, 0.3, 0.25);
    let crank = part(2, 1.0, DVec3::new(0.5 * r, 0.0, 0.0), DVec3::splat(1.0e-3), DVec3::ZERO, DQuat::IDENTITY);
    let mut sys = jointed("crank", JointKind::Revolute, None, crank, (DQuat::IDENTITY, DQuat::IDENTITY));
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant { start: 0.0, rate: 1.0 },
    });
    marker(&mut sys, 3, 2, DVec3::new(r, 0.0, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 4, 1, DVec3::new(d, 0.0, 0.0), DQuat::IDENTITY);
    let distance = Argument::Distance {
        marker1: MarkerId(4),
        marker2: MarkerId(3),
    };
    sys.add_sensor(sensor(7, distance, reach, Crossing::Rising)).unwrap();
    let study = Study {
        name: "reach".into(),
        analysis: Analysis::Kinematic,
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 2.0,
            step: 0.25,
        },
        measures: Vec::new(),
        reactions: true,
    };
    let result = run_study(&sys, &study).unwrap();
    let t_star = ((r * r + d * d - reach * reach) / (2.0 * r * d)).acos();
    let event = result.stopped.expect("the sensor fires");
    assert_eq!(event.sensor, SensorId(7));
    close(event.time, t_star, 1.0e-8, "time at the reach");
    assert_eq!(result.frames.len(), 4 + 1, "0, 0.25, 0.5, 0.75, then the crossing");
    assert_eq!(result.frames.last().unwrap().time, event.time);
    // The table ends at the crossing too.
    let csv = result.to_csv();
    let last_time: f64 = csv.lines().last().unwrap().split(',').next().unwrap().parse().unwrap();
    assert_eq!(last_time, event.time);
}

/// A wheel held by a torsion spring `k` and wound by a torque `c·t`
/// stands, quasi-statically, at `θ = c·t/k`: a static study stops where θ
/// rises through 0.3 rad, at `t = 0.3·k/c`.
#[test]
fn a_quasi_static_sweep_stops_on_a_measure() {
    let (k, c) = (10.0, 2.0);
    let wheel = part(2, 1.0, DVec3::ZERO, DVec3::splat(0.01), DVec3::ZERO, DQuat::IDENTITY);
    let mut sys = jointed("wheel", JointKind::Revolute, None, wheel, (DQuat::IDENTITY, DQuat::IDENTITY));
    sys.add_force(ForceElement::JointSpringDamper {
        id: ForceId(1),
        name: "spring".into(),
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        stiffness: k,
        damping: 0.0,
        free_value: 0.0,
        preload: 0.0,
    })
    .unwrap();
    sys.add_force(ForceElement::Torque {
        id: ForceId(2),
        name: "winding".into(),
        marker: MarkerId(2),
        reference: None,
        direction: DVec3::Z,
        magnitude: Function::linear(Argument::Time, 0.0, c),
    })
    .unwrap();
    let angle = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    sys.add_sensor(sensor(1, angle, 0.3, Crossing::Rising)).unwrap();
    let study = Study {
        name: "wind".into(),
        analysis: Analysis::Static,
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 3.0,
            step: 0.4,
        },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    let event = result.stopped.expect("the sensor fires");
    close(event.time, 0.3 * k / c, 1.0e-8, "time at 0.3 rad");
    assert_eq!(result.frames.len(), 4 + 1, "0, 0.4, 0.8, 1.2, then the crossing");
}

/// The gates, the defaults, serialization, the dynamic study's report, a
/// sensor that starts past its threshold, and a time sensor.
#[test]
fn sensors_name_their_codes() {
    let base = pendulum(0.5);
    let angle = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let code = |s: Sensor| {
        let mut sys = base.clone();
        sys.add_sensor(s).unwrap();
        dynamic_ic(&sys, 0.0).unwrap_err().code
    };
    let far = Argument::Distance {
        marker1: MarkerId(1),
        marker2: MarkerId(9),
    };
    assert_eq!(code(sensor(1, far, 0.1, Crossing::Either)), codes::DANGLING_MARKER);
    let missing = Argument::JointRate {
        joint: JointId(9),
        slot: DriverSlot::Rotation,
    };
    assert_eq!(code(sensor(1, missing, 0.1, Crossing::Either)), codes::DANGLING_JOINT);
    let slide = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Translation,
    };
    assert_eq!(code(sensor(1, slide, 0.1, Crossing::Either)), codes::SLOT_UNSUPPORTED);
    let mut loose = sensor(1, angle, 0.1, Crossing::Either);
    loose.tolerance = 0.0;
    assert_eq!(code(loose), codes::BAD_SENSOR);
    assert_eq!(code(sensor(1, angle, f64::NAN, Crossing::Either)), codes::BAD_SENSOR);

    // Omitted fields take their defaults; a system without sensors writes
    // none.
    let json = r#"{"id":3,"name":"s","measure":{"of":"time"},"threshold":0.5}"#;
    let s: Sensor = serde_json::from_str(json).unwrap();
    assert_eq!((s.crossing, s.tolerance), (Crossing::Either, 1.0e-6));
    assert!(!serde_json::to_string(&base).unwrap().contains("sensors"));
    let mut timed = base.clone();
    timed.add_sensor(s.clone()).unwrap();
    let back: System = serde_json::from_str(&serde_json::to_string(&timed).unwrap()).unwrap();
    assert_eq!(back, timed);

    // A time sensor stops a dynamic study at its time, and says so.
    let study = Study {
        name: "timed".into(),
        analysis: Analysis::Dynamic {
            integrator: Integrator::default(),
            modes: None,
            lowest: None,
        },
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 1.0,
            step: 0.1,
        },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&timed, &study).unwrap();
    let event = result.stopped.expect("the sensor fires");
    assert!((event.time - 0.5).abs() <= 1.0e-6, "{event:?}");
    assert_eq!(result.frames.len(), 5 + 1);
    let doc = serde_json::to_string(&result).unwrap();
    assert!(doc.contains("\"stopped\""), "the result names the sensor");

    // A measure that starts past its threshold must come back across it:
    // the pendulum's angle starts at 0.5, above 0.4 and never rises
    // through it again in 0.3 s.
    let mut above = base.clone();
    above.add_sensor(sensor(1, angle, 0.4, Crossing::Rising)).unwrap();
    let sim = simulate(&above, &grid(0.3, 0.1), &tight()).unwrap();
    assert!(sim.stopped.is_none());
    assert_eq!(sim.frames.len(), 4);
}

/// [`a_falling_body_stops_at_a_height`] under Dormand–Prince: the sensor is
/// located the same way, to its tolerance.
#[test]
fn a_falling_body_stops_at_a_height_under_runge_kutta() {
    let mut sys = System::new("drop");
    sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, M, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(0.0, 0.0, 1.0), DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    let height = Argument::Distance {
        marker1: MarkerId(1),
        marker2: MarkerId(2),
    };
    sys.add_sensor(sensor(1, height, 0.5, Crossing::Falling)).unwrap();
    let times = grid(1.0, 0.05);
    let settings = RungeKuttaSettings {
        error_tol: Some(1.0e-10),
        ..RungeKuttaSettings::default()
    };
    let sim = simulate_runge_kutta(&sys, &times, &settings).unwrap();
    let t_star = (2.0 * 0.5 / G).sqrt();
    let event = sim.stopped.expect("the sensor fires");
    close(event.time, t_star, 1.0e-9, "time at 0.5 m");
    let last = sim.frames.last().unwrap();
    assert_eq!(last.time, event.time);
    let z = last.state.body_pose(BodyId(2)).unwrap().0.z;
    assert!((z - 0.5).abs() <= TOL, "height {z}");
    let kept = times.iter().filter(|t| **t < t_star).count();
    assert_eq!(sim.frames.len(), kept + 1, "the output times before it, then the crossing");
}
