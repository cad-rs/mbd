//! M4: the sample adapter (`examples/adapter.rs`) runs and its results are
//! right — the integrator's guide stays honest.

#[path = "../examples/adapter.rs"]
mod adapter;

use multibody::*;

/// The adapted crank-slider (mm / rpm on the CAD side) solves one
/// revolution: the stroke follows `r·cos θ + √(l² − r²·sin²θ)` in metres,
/// the planar loop of 3D joints reports its three redundant equations,
/// and every frame carries the four joint reactions and the motor effort.
#[test]
fn sample_adapter_runs_and_is_right() {
    let (sys, lookup, result) = adapter::run().expect("adapter study");
    assert_eq!(lookup.body_of_part.len(), 4);
    assert_eq!(sys.joints.len(), 4);
    assert_eq!(result.redundant.len(), 3);
    let (r, l) = (0.05_f64, 0.2_f64);
    let omega = std::f64::consts::TAU; // 60 rpm
    for frame in &result.frames {
        let theta = omega * frame.time;
        let x = r * theta.cos() + (l * l - (r * theta.sin()).powi(2)).sqrt();
        match &frame.measures[0] {
            MeasureValue::JointCoordinate { motion, .. } => {
                assert!(
                    (motion.value - (x - (r + l))).abs() < 1e-10,
                    "t = {}",
                    frame.time
                )
            }
            other => panic!("unexpected measure {other:?}"),
        }
        assert_eq!(frame.reactions.len(), 5);
        let motor = frame
            .reactions
            .iter()
            .find(|r| r.owner == EquationOwner::Driver(0))
            .unwrap();
        assert!(motor.effort.is_some_and(f64::is_finite));
    }
    let csv = result.to_csv();
    assert!(csv.starts_with("time,b1.x"));
    assert_eq!(csv.lines().count(), result.frames.len() + 1);
}

/// The adapted gear train (mm, kg·mm², N·mm/deg and degrees on the CAD
/// side) rests where its spring is free (to the static solve's tolerance):
/// the pinion at 10°, the gear at `n = −20/50` of that, the rack moved
/// `R_gear` per radian of the gear.
/// It rings at `ω = √(k/(I_pinion + n²·I_gear + m_rack·(n·R_gear)²))`, the
/// one motion the two couplings leave.
#[test]
fn sample_adapter_maps_couplings_and_springs() {
    let (sys, _, result) = adapter::run_gear_train().expect("gear train study");
    assert_eq!((sys.couplers.len(), sys.forces.len()), (2, 1));
    let frame = &result.frames[0];
    let value = |i: usize| match &frame.measures[i] {
        MeasureValue::JointCoordinate { motion, .. } => motion.value,
        other => panic!("unexpected measure {other:?}"),
    };
    let (n, r_gear) = (-20.0 / 50.0, 0.05);
    let free = 10f64.to_radians();
    for (got, want, what) in [
        (value(0), free, "pinion"),
        (value(1), n * free, "gear"),
        (value(2), r_gear * n * free, "rack"),
    ] {
        assert!((got - want).abs() < 1e-9, "{what}: {got} against {want}");
    }
    let k = 50.0e-3 / 1f64.to_radians();
    let disc = |m: f64, r: f64| 0.5 * m * r * r;
    let inertia = disc(0.2, 0.02) + n * n * disc(0.8, r_gear) + 0.5 * (n * r_gear).powi(2);
    assert_eq!(frame.modes.len(), 1);
    let omega = frame.modes[0].frequency_hz * std::f64::consts::TAU;
    assert!(
        (omega / (k / inertia).sqrt() - 1.0).abs() < 1e-9,
        "ω = {omega}"
    );
}
