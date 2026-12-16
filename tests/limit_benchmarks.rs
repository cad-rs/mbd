//! Tier A benchmarks of joint limits (end stops, Adams `BISTOP`):
//! closed forms for a slider and a wheel bouncing off linear stops (the
//! rebound, the contact duration `π·√(m/k)`, the peak overshoot `v₀·√(m/k)`,
//! energy kept), a damped stop's restitution with the force held at zero
//! (it lets go before the overshoot closes), a stop beyond a full turn,
//! a pendulum resting on a stop in static equilibrium, a driven slider's
//! effort pressing into a stop, the event control at the default
//! tolerance, and the data gates and reports.

mod common;

use std::f64::consts::{FRAC_PI_2, PI};

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

const STOP: ForceId = ForceId(10);

/// A linear stop (`e = 1`) of stiffness `k` and damping `c`, the damping
/// ramped in over a micrometre (or microradian).
fn linear(k: f64, c: f64) -> Impact {
    Impact {
        stiffness: k,
        exponent: 1.0,
        damping: c,
        damping_depth: 1.0e-6,
    }
}

fn stop(slot: DriverSlot, lower: Option<f64>, upper: Option<f64>, impact: Impact) -> ForceElement {
    ForceElement::JointLimit {
        id: STOP,
        name: "stop".into(),
        joint: JointId(1),
        slot,
        lower,
        upper,
        impact,
    }
}

/// A slider of mass [`M`] on a prismatic joint along world X (coordinate
/// = its X position), moving at `v0`, no gravity.
fn slider(v0: f64) -> System {
    let along_x = DQuat::from_rotation_y(FRAC_PI_2);
    let mut body = part(2, M, DVec3::ZERO, DVec3::splat(0.01), DVec3::ZERO, DQuat::IDENTITY);
    body.velocity = DVec3::new(v0, 0.0, 0.0);
    jointed("slider", JointKind::Prismatic, None, body, (along_x, along_x))
}

fn tight() -> HhtSettings {
    HhtSettings {
        error_tol: Some(1.0e-10),
        ..HhtSettings::default()
    }
}

/// The time a sampled `f` crosses zero between samples `k − 1` and `k`.
fn crossing(t: &[f64], f: &[f64], k: usize) -> f64 {
    t[k - 1] + (t[k] - t[k - 1]) * f[k - 1] / (f[k - 1] - f[k])
}

/// The peak of a sampled `f` through the parabola on its largest sample
/// and the two around it.
fn peak(f: &[f64]) -> f64 {
    let k = (1..f.len() - 1).max_by(|&a, &b| f[a].total_cmp(&f[b])).unwrap();
    let (fm, f0, fp) = (f[k - 1], f[k], f[k + 1]);
    f0 - 0.125 * (fp - fm).powi(2) / (fp - 2.0 * f0 + fm)
}

/// An undamped linear stop is a half period of the spring-mass
/// oscillator: the slider arrives at `v₀`, overshoots by `v₀/ω`, leaves
/// after `π/ω` at `−v₀`, and the energy (kinetic + the stop's elastic)
/// stays put.
#[test]
fn a_slider_bounces_off_a_linear_stop() {
    let (v0, upper, k) = (1.0, 0.1, 1.0e4);
    let mut sys = slider(v0);
    sys.add_force(stop(DriverSlot::Translation, Some(-1.0), Some(upper), linear(k, 0.0)))
        .unwrap();
    let times = grid(0.3, 1.0e-4);
    let sim = simulate(&sys, &times, &tight()).unwrap();
    let omega = (k / M).sqrt();
    let x: Vec<f64> = sim
        .frames
        .iter()
        .map(|f| f.state.body_pose(BodyId(2)).unwrap().0.x - upper)
        .collect();
    let touch = (1..x.len()).find(|&i| x[i] > 0.0).unwrap();
    let leave = (touch..x.len()).find(|&i| x[i] <= 0.0).unwrap();
    close(crossing(&times, &x, touch), upper / v0, 1.0e-9, "first touch");
    close(
        crossing(&times, &x, leave) - crossing(&times, &x, touch),
        PI / omega,
        1.0e-6,
        "time on the stop",
    );
    close(peak(&x), v0 / omega, 1.0e-6, "peak overshoot");
    let last = sim.frames.last().unwrap();
    close(last.velocity[&BodyId(2)].linear.x, -v0, 1.0e-7, "rebound speed");
    // HHT's α = −0.3 damps the 11 Hz stop oscillation a little (observed
    // 2.1e-7 of the energy at this tolerance).
    let e0 = energy(&sys, &sim.frames[0].state, &sim.frames[0].velocity).unwrap().total();
    for f in &sim.frames {
        let e = energy(&sys, &f.state, &f.velocity).unwrap();
        close(e.total(), e0, 1.0e-6, "energy through the stop");
    }
    // The report: on the stop at the peak, the effort is −k·overshoot.
    let k_peak = (1..x.len() - 1).max_by(|&a, &b| x[a].total_cmp(&x[b])).unwrap();
    let report = sim.frames[k_peak].limits(&sys).unwrap();
    assert_eq!(report.len(), 1);
    close(report[0].overshoot, x[k_peak], 1.0e-12, "reported overshoot");
    close(report[0].effort, -k * x[k_peak], 1.0e-9, "reported effort");
    assert_eq!(report[0].force_element, STOP);
}

/// A wheel spinning at 10 rad/s meets an upper stop one and a half turns
/// on (3π, past ±π: the coordinate is unwrapped). Torsional, the same half
/// period: `π·√(I/k)` on the stop, the peak `ω₀·√(I/k)`, back at `−ω₀`.
#[test]
fn a_wheel_meets_a_stop_past_a_full_turn() {
    let (w0, upper, k) = (10.0, 3.0 * PI, 100.0);
    let mut wheel = part(2, M, DVec3::ZERO, DVec3::new(0.04, 0.01, IZZ), DVec3::ZERO, DQuat::IDENTITY);
    wheel.angular_velocity = DVec3::new(0.0, 0.0, w0);
    let mut sys = jointed("wheel", JointKind::Revolute, None, wheel, (DQuat::IDENTITY, DQuat::IDENTITY));
    sys.add_force(stop(DriverSlot::Rotation, None, Some(upper), linear(k, 0.0)))
        .unwrap();
    let times = grid(1.1, 1.0e-4);
    let sim = simulate(&sys, &times, &tight()).unwrap();
    let omega = (k / IZZ).sqrt();
    let over: Vec<f64> = sim
        .frames
        .iter()
        .map(|f| {
            let l = f.limits(&sys).unwrap()[0];
            l.coordinate - upper
        })
        .collect();
    let touch = (1..over.len()).find(|&i| over[i] > 0.0).unwrap();
    let leave = (touch..over.len()).find(|&i| over[i] <= 0.0).unwrap();
    close(crossing(&times, &over, touch), upper / w0, 1.0e-9, "first touch");
    close(
        crossing(&times, &over, leave) - crossing(&times, &over, touch),
        PI / omega,
        1.0e-6,
        "time on the stop",
    );
    close(peak(&over), w0 / omega, 1.0e-6, "peak overshoot");
    let last = sim.frames.last().unwrap();
    close(last.velocity[&BodyId(2)].angular.z, -w0, 1.0e-7, "rebound spin");
}

/// A damped stop holds its force at zero, so the slider lets go when
/// `k·d + c·ḋ` reaches zero, before the overshoot closes. With
/// `β = c/(2m)` and `ω = √(k/m − β²)` the restitution is then
/// `exp(−(β/ω)·(π − atan(2βω/(ω² − β²))))` — above the unclamped
/// `exp(−βπ/ω)`.
#[test]
fn a_damped_stop_lets_go_early() {
    let (v0, k) = (1.0, 1.0e4);
    for zeta in [0.05, 0.1, 0.3] {
        let c = 2.0 * zeta * (k * M).sqrt();
        let mut sys = slider(v0);
        sys.add_force(stop(DriverSlot::Translation, None, Some(0.02), linear(k, c)))
            .unwrap();
        let sim = simulate(&sys, &grid(0.15, 1.0e-3), &tight()).unwrap();
        let e = -sim.frames.last().unwrap().velocity[&BodyId(2)].linear.x / v0;
        let beta = c / (2.0 * M);
        let omega = (k / M - beta * beta).sqrt();
        let held = (-(beta / omega) * (PI - (2.0 * beta * omega / (omega * omega - beta * beta)).atan())).exp();
        close(e, held, 1.0e-5, &format!("restitution at ζ = {zeta}"));
        assert!(e > (-beta * PI / omega).exp(), "ζ = {zeta}: above the unclamped restitution");
    }
}

/// A pendulum held horizontal by a lower stop at π/2 under gravity: at
/// rest the stop's torque `k·δ` carries the weight's `M·g·L·cos δ`.
#[test]
fn a_pendulum_rests_on_its_stop() {
    let k = 1000.0;
    let mut sys = pendulum(FRAC_PI_2);
    sys.add_force(stop(DriverSlot::Rotation, Some(FRAC_PI_2), None, linear(k, 5.0)))
        .unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    // k·δ = M·g·L·cos δ, by Newton.
    let mut delta = 0.0;
    for _ in 0..20 {
        let r = k * delta - M * G * L * delta.cos();
        delta -= r / (k + M * G * L * delta.sin());
    }
    let angle = eq.state.joint_angle(JointId(1)).unwrap();
    close(angle, FRAC_PI_2 - delta, 1.0e-9, "resting angle");
    let report = eq.limits(&sys).unwrap();
    close(report[0].overshoot, -delta, 1.0e-9, "overshoot below the lower stop");
    close(report[0].effort, k * delta, 1.0e-7, "the stop's torque");
}

/// A slider driven at 1 m/s presses 50 mm into a stop at 0.1 m: with no
/// acceleration, the driver's effort is the stop's force, `k·0.05`.
#[test]
fn a_driven_slider_pushes_into_its_stop() {
    let k = 1.0e4;
    let mut sys = slider(0.0);
    sys.add_force(stop(DriverSlot::Translation, None, Some(0.1), linear(k, 0.0)))
        .unwrap();
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Translation,
        profile: DriverProfile::Constant { start: 0.0, rate: 1.0 },
    });
    let study = Study {
        name: "press".into(),
        analysis: Analysis::Kinematic,
        output: TimeGrid::Times { times: vec![0.05, 0.15] },
        measures: Vec::new(),
        reactions: true,
    };
    let result = run_study(&sys, &study).unwrap();
    let free = &result.frames[0];
    assert_eq!(free.limits[0].effort, 0.0, "free before the stop");
    let pressed = &result.frames[1];
    close(pressed.limits[0].coordinate, 0.15, 1.0e-12, "driven coordinate");
    close(pressed.limits[0].overshoot, 0.05, 1.0e-12, "overshoot");
    close(pressed.limits[0].effort, -k * 0.05, 1.0e-9, "stop force");
    let effort = pressed
        .reactions
        .iter()
        .find_map(|r| r.effort)
        .expect("the driver's effort");
    close(effort.abs(), k * 0.05, 1.0e-9, "driver effort");
}

/// At the default tolerance, with output only every 10 ms, a slider at
/// 20 m/s on a stiff stop (1.4 ms on it) still bounces back at its speed:
/// the event control puts first touch and release on step boundaries.
#[test]
fn a_fast_slider_bounces_at_the_default_tolerance() {
    let (v0, k) = (20.0, 1.0e7);
    let mut sys = slider(v0);
    sys.add_force(stop(DriverSlot::Translation, None, Some(0.05), linear(k, 0.0)))
        .unwrap();
    let sim = simulate(&sys, &grid(0.1, 1.0e-2), &HhtSettings::default()).unwrap();
    let last = sim.frames.last().unwrap();
    let v = last.velocity[&BodyId(2)].linear.x;
    println!("rebound {v} m/s, stats {:?}", sim.stats);
    close(v, -v0, 2.0e-3, "rebound speed");
    let e0 = energy(&sys, &sim.frames[0].state, &sim.frames[0].velocity).unwrap().total();
    let e1 = energy(&sys, &last.state, &last.velocity).unwrap().total();
    close(e1, e0, 4.0e-3, "energy after the bounce");
}

/// The data gates, serialization, the study report and the export.
#[test]
fn joint_limits_name_their_codes() {
    let bad = |element: ForceElement| {
        let mut sys = slider(0.0);
        sys.add_force(element).unwrap();
        dynamic_ic(&sys, 0.0).unwrap_err().code
    };
    let ok = linear(1.0e4, 0.0);
    assert_eq!(bad(stop(DriverSlot::Translation, None, None, ok)), codes::BAD_FORCE_ELEMENT);
    assert_eq!(
        bad(stop(DriverSlot::Translation, Some(0.2), Some(0.1), ok)),
        codes::BAD_FORCE_ELEMENT
    );
    assert_eq!(
        bad(stop(DriverSlot::Translation, Some(f64::NAN), None, ok)),
        codes::BAD_FORCE_ELEMENT
    );
    assert_eq!(
        bad(stop(DriverSlot::Translation, None, Some(0.1), linear(0.0, 0.0))),
        codes::BAD_FORCE_ELEMENT
    );
    assert_eq!(
        bad(stop(DriverSlot::Rotation, None, Some(0.1), ok)),
        codes::SLOT_UNSUPPORTED
    );
    let mut dangling = slider(0.0);
    dangling
        .add_force(ForceElement::JointLimit {
            id: STOP,
            name: "stop".into(),
            joint: JointId(9),
            slot: DriverSlot::Translation,
            lower: None,
            upper: Some(0.1),
            impact: ok,
        })
        .unwrap();
    assert_eq!(dynamic_ic(&dangling, 0.0).unwrap_err().code, codes::DANGLING_JOINT);

    // An open end is left out of the document, and comes back as open.
    let element = stop(DriverSlot::Translation, None, Some(0.1), ok);
    let json = serde_json::to_string(&element).unwrap();
    assert!(json.contains("\"kind\":\"joint_limit\"") && !json.contains("lower"), "{json}");
    assert_eq!(serde_json::from_str::<ForceElement>(&json).unwrap(), element);

    // The study reports the stop, and its CSV has the columns.
    let mut sys = slider(1.0);
    sys.add_force(element).unwrap();
    let study = Study {
        name: "bounce".into(),
        analysis: Analysis::Dynamic {
            integrator: Integrator::default(),
            modes: None,
            lowest: None,
        },
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 0.12,
            step: 0.01,
        },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    assert!(result.frames.iter().all(|f| f.limits.len() == 1));
    assert!(result.frames.iter().any(|f| f.limits[0].effort < 0.0), "the stop pushes back");
    let csv = result.to_csv();
    let header = csv.lines().next().unwrap();
    for column in ["e10.q", "e10.overshoot", "e10.effort"] {
        assert!(header.split(',').any(|c| c == column), "{column} in {header}");
    }

    // MuJoCo's joint range is a solver constraint: not exported.
    assert_eq!(write_mjcf(&sys).unwrap_err().code, codes::MJCF_UNSUPPORTED);
}
