//! Tier A benchmarks of linear plants (Adams/Linear `STATEMAT`): the
//! state-space model's frequency response against closed forms:
//! - a damped, sprung pendulum driven by a joint torque and by a force at
//!   its centre of mass, seen through its angle, its rate and a distance;
//! - a double pendulum's 2×2 transfer matrix from two joint torques to two
//!   joint angles;
//! - an inverted pendulum's unstable plant;
//! - the model's structure, the gates and the document;
//! - in motion: the static plant at rest, a spinning top's gyroscopic
//!   response (its tip and its tip's rate), and a pendulum on a driven
//!   shaft in the shaft's frame.
//! - as a study: the frames of a static and of a dynamic plant study, the
//!   CSV, the documents and the gates.
//! - a gimballed gyroscope spinning, its gimbals coupled through the
//!   rotor's angular momentum.
//! - the MATLAB / Octave script, read back bit for bit.

mod common;

use std::f64::consts::PI;

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

/// A complex number as `(re, im)`.
type Cx = (f64, f64);

fn inv(a: Cx) -> Cx {
    let n = a.0 * a.0 + a.1 * a.1;
    (a.0 / n, -a.1 / n)
}

fn mul(a: Cx, b: Cx) -> Cx {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn close_cx(got: [f64; 2], want: Cx, tol: f64, what: &str) {
    let scale = (want.0 * want.0 + want.1 * want.1).sqrt().max(1e-300);
    let err = ((got[0] - want.0).powi(2) + (got[1] - want.1).powi(2)).sqrt();
    assert!(err <= tol * scale, "{what}: {got:?} vs {want:?}");
}

fn at_rest(sys: &System) -> StaticEquilibrium {
    static_equilibrium(sys, 0.0, None).unwrap()
}

/// The benchmark pendulum hanging, with a torsion spring `k` and damper `c`
/// on its hinge, marker 3 at its centre of mass, marker 4 on the ground at
/// `(D, 0, 0)`.
const D: f64 = 0.8;

fn sprung_pendulum(k: f64, c: f64) -> System {
    let mut sys = pendulum(0.0);
    sys.add_force(ForceElement::JointSpringDamper {
        id: ForceId(5),
        name: "hinge spring".into(),
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        stiffness: k,
        damping: c,
        free_value: 0.0,
        preload: 0.0,
    })
    .unwrap();
    marker(&mut sys, 3, 2, DVec3::new(0.0, -L, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 4, 1, DVec3::new(D, 0.0, 0.0), DQuat::IDENTITY);
    sys
}

/// A hinge torque τ on the pendulum `I·θ̈ + c·θ̇ + (mgL + k)·θ = τ` gives
/// `θ/τ = 1/((mgL + k − Iω²) + i·cω)`. A horizontal force F at the centre
/// of mass is the torque `L·F`. The rate is `iω·θ`. The distance from a
/// ground point at `(D, 0)` to the centre of mass changes by
/// `−D·L/√(D² + L²)` per radian.
#[test]
fn a_pendulum_plant_has_its_closed_form_response() {
    let (k, c) = (30.0, 0.4);
    let sys = sprung_pendulum(k, c);
    let eq = at_rest(&sys);
    let inputs = [
        PlantInput::JointEffort {
            joint: JointId(1),
            slot: DriverSlot::Rotation,
        },
        PlantInput::Force {
            marker: MarkerId(3),
            direction: DVec3::X,
        },
    ];
    let outputs = [
        Argument::JointCoordinate {
            joint: JointId(1),
            slot: DriverSlot::Rotation,
        },
        Argument::JointRate {
            joint: JointId(1),
            slot: DriverSlot::Rotation,
        },
        Argument::Distance {
            marker1: MarkerId(4),
            marker2: MarkerId(3),
        },
    ];
    let plant = linear_plant(&sys, eq.time, &eq.state, &inputs, &outputs).unwrap();
    assert_eq!((plant.a.len(), plant.b[0].len(), plant.c.len()), (2, 2, 3));
    let i = i_hinge();
    let stretch = -D * L / (D * D + L * L).sqrt();
    for omega in [0.0, 1.0, ((M * G * L + k) / i).sqrt(), 20.0] {
        let g = inv((M * G * L + k - i * omega * omega, c * omega));
        let h = plant.frequency_response(omega);
        close_cx(h[0][0], g, 1e-9, &format!("θ/τ at {omega}"));
        close_cx(h[0][1], mul((L, 0.0), g), 1e-9, &format!("θ/F at {omega}"));
        close_cx(h[1][0], mul((0.0, omega), g), 1e-9, &format!("θ̇/τ at {omega}"));
        close_cx(h[2][0], mul((stretch, 0.0), g), 1e-8, &format!("distance/τ at {omega}"));
    }
}

/// Link 1 hinged at the origin, link 2 hinged `l1` below it, about Z,
/// gravity −Y (as in the modal benchmarks).
fn double_pendulum(m1: f64, c1: f64, i1: f64, l1: f64, m2: f64, c2: f64, i2: f64) -> System {
    let mut sys = System::new("double pendulum");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    let inertia = |izz: f64| DVec3::new(izz, izz, izz);
    sys.add_body(part(2, m1, DVec3::new(0.0, -c1, 0.0), inertia(i1), DVec3::ZERO, DQuat::IDENTITY))
        .unwrap();
    sys.add_body(part(3, m2, DVec3::new(0.0, -c2, 0.0), inertia(i2), DVec3::new(0.0, -l1, 0.0), DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 2, DVec3::new(0.0, -l1, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 4, 3, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    sys
}

/// The double pendulum in its absolute angles has `(K − ω²M)·Θ = Q`. The
/// upper hinge's torque is `Q = (τ₁, 0)`; the lower's, on link 2 and back
/// on link 1, `Q = (−τ₂, τ₂)`. The outputs are `θ₁` and the lower hinge's
/// `θ₂ − θ₁`. The 2×2 transfer matrix is `H·(K − ω²M)⁻¹·E`.
#[test]
fn a_double_pendulum_plant_has_its_transfer_matrix() {
    let (m1, c1, i1, l1, m2, c2, i2) = (2.0, 0.3, 0.02, 0.6, 1.5, 0.25, 0.01);
    let sys = double_pendulum(m1, c1, i1, l1, m2, c2, i2);
    let eq = at_rest(&sys);
    let hinge = |j: u64| (JointId(j), DriverSlot::Rotation);
    let inputs = [hinge(1), hinge(2)].map(|(joint, slot)| PlantInput::JointEffort { joint, slot });
    let outputs = [hinge(1), hinge(2)].map(|(joint, slot)| Argument::JointCoordinate { joint, slot });
    let plant = linear_plant(&sys, eq.time, &eq.state, &inputs, &outputs).unwrap();
    let mm = [[i1 + m1 * c1 * c1 + m2 * l1 * l1, m2 * l1 * c2], [m2 * l1 * c2, i2 + m2 * c2 * c2]];
    let kk = [(m1 * c1 + m2 * l1) * G, m2 * c2 * G];
    let e = [[1.0, -1.0], [0.0, 1.0]];
    let h = [[1.0, 0.0], [-1.0, 1.0]];
    for omega in [0.0, 2.0, 7.0, 15.0] {
        // (K − ω²M)⁻¹ by the 2×2 inverse.
        let s = [
            [kk[0] - omega * omega * mm[0][0], -omega * omega * mm[0][1]],
            [-omega * omega * mm[1][0], kk[1] - omega * omega * mm[1][1]],
        ];
        let det = s[0][0] * s[1][1] - s[0][1] * s[1][0];
        let inv_s = [[s[1][1] / det, -s[0][1] / det], [-s[1][0] / det, s[0][0] / det]];
        let response = plant.frequency_response(omega);
        for out in 0..2 {
            for inp in 0..2 {
                let mut want = 0.0;
                for a in 0..2 {
                    for b in 0..2 {
                        want += h[out][a] * inv_s[a][b] * e[b][inp];
                    }
                }
                close_cx(response[out][inp], (want, 0.0), 1e-9, &format!("H[{out}][{inp}] at {omega}"));
            }
        }
    }
}

/// Balanced upright, the pendulum's plant is unstable: `θ/τ =
/// 1/(−mgL − Iω²)`, and `A` has the growing eigenvalue `√(mgL/I)`, a
/// root of its characteristic polynomial `λ² − mgL/I`.
#[test]
fn an_inverted_pendulum_plant_is_unstable() {
    let sys = pendulum(PI);
    let eq = at_rest(&sys);
    let torque = PlantInput::JointEffort {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let angle = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let plant = linear_plant(&sys, eq.time, &eq.state, &[torque], &[angle]).unwrap();
    let i = i_hinge();
    for omega in [0.0, 3.0, 10.0] {
        close_cx(plant.frequency_response(omega)[0][0], (1.0 / (-M * G * L - i * omega * omega), 0.0), 1e-9, "θ/τ");
    }
    // One degree of freedom: A = [[0, 1], [a, b]] with a = mgL/I, b = 0.
    close(plant.a[1][0], M * G * L / i, 1e-9, "the destabilizing stiffness");
    assert!(plant.a[1][1].abs() < 1e-12);
}

/// `B`'s position rows are zero (a load sets an acceleration), `D` is zero
/// (no feedthrough to positions or rates), and the plant round-trips.
/// Inputs and outputs on what the system lacks are refused by code.
#[test]
fn plant_structure_gates_and_document() {
    let sys = sprung_pendulum(30.0, 0.4);
    let eq = at_rest(&sys);
    let torque = PlantInput::JointEffort {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let angle = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let plant = linear_plant(&sys, eq.time, &eq.state, &[torque], &[angle]).unwrap();
    assert_eq!(plant.b[0], vec![0.0]);
    assert_eq!(plant.d, vec![vec![0.0]]);
    let back: Plant = serde_json::from_str(&serde_json::to_string(&plant).unwrap()).unwrap();
    assert_eq!(back, plant);

    let plant_of = |inputs: &[PlantInput], outputs: &[Argument]| {
        linear_plant(&sys, eq.time, &eq.state, inputs, outputs).unwrap_err().code
    };
    let missing_joint = PlantInput::JointEffort {
        joint: JointId(9),
        slot: DriverSlot::Rotation,
    };
    assert_eq!(plant_of(&[missing_joint], &[angle]), codes::DANGLING_JOINT);
    let sliding = PlantInput::JointEffort {
        joint: JointId(1),
        slot: DriverSlot::Translation,
    };
    assert_eq!(plant_of(&[sliding], &[angle]), codes::SLOT_UNSUPPORTED);
    let nowhere = Argument::Distance {
        marker1: MarkerId(1),
        marker2: MarkerId(99),
    };
    assert_eq!(plant_of(&[torque], &[nowhere]), codes::DANGLING_MARKER);
    let limp = PlantInput::Force {
        marker: MarkerId(3),
        direction: DVec3::ZERO,
    };
    assert_eq!(plant_of(&[limp], &[angle]), codes::BAD_PLANT);
    // Away from equilibrium the linearization's own gate.
    let swinging = pendulum(0.3);
    let posed = position_ic(&swinging, 0.0).unwrap();
    assert_eq!(
        linear_plant(&swinging, 0.0, &posed, &[torque], &[angle]).unwrap_err().code,
        codes::NOT_IN_EQUILIBRIUM
    );
}

// ---------------------------------------------------------------------
// In motion.

/// At rest, the plant in motion is the static one.
#[test]
fn a_plant_in_motion_at_rest_is_the_static_plant() {
    let sys = sprung_pendulum(30.0, 0.4);
    let eq = at_rest(&sys);
    let rest: std::collections::BTreeMap<BodyId, Twist> =
        eq.state.order().iter().map(|id| (*id, Twist::default())).collect();
    let frame = forward_dynamics(&sys, 0.0, &eq.state, &rest).unwrap();
    let torque = PlantInput::JointEffort {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let outputs = [
        Argument::JointCoordinate {
            joint: JointId(1),
            slot: DriverSlot::Rotation,
        },
        Argument::DistanceRate {
            marker1: MarkerId(4),
            marker2: MarkerId(3),
        },
    ];
    let still = linear_plant(&sys, eq.time, &eq.state, &[torque], &outputs).unwrap();
    let moving = linear_plant_in_motion(&sys, &frame, ReferenceFrame::Inertial, &[torque], &outputs).unwrap();
    for omega in [0.0, 2.0, 9.0] {
        for (a, b) in still.frequency_response(omega).iter().zip(moving.frequency_response(omega)) {
            close_cx(b[0], (a[0][0], a[0][1]), 1e-8, &format!("at {omega}"));
        }
    }
}

/// The top's inertia about its centre of mass: across and about its axis.
const I_ACROSS: f64 = 0.05;
const I_AXIAL: f64 = 0.08;
/// The top's tip, `H` down its axis, and a ground point `R` from it.
const H: f64 = 0.4;
const R: f64 = 0.5;

/// A top hanging from a spherical joint at the origin, centre of mass `l`
/// below, spinning at `spin` about its vertical axis; marker 3 at its tip,
/// marker 4 on the ground at `(0, −R, −H)`.
fn hanging_top(l: f64, spin: f64) -> System {
    let mut body = part(2, M, DVec3::new(0.0, 0.0, -l), DVec3::new(I_ACROSS, I_ACROSS, I_AXIAL), DVec3::ZERO, DQuat::IDENTITY);
    body.angular_velocity = DVec3::new(0.0, 0.0, spin);
    let mut sys = jointed("top", JointKind::Spherical, Some(DVec3::new(0.0, 0.0, -G)), body, (DQuat::IDENTITY, DQuat::IDENTITY));
    marker(&mut sys, 3, 2, DVec3::new(0.0, 0.0, -H), DQuat::IDENTITY);
    marker(&mut sys, 4, 1, DVec3::new(0.0, -R, -H), DQuat::IDENTITY);
    sys
}

/// A spinning top driven by a torque `τ` about world X tilts by `α` about
/// X and `β` about Y. With `e = mgl − I_t·ω²`:
/// `e·α + I_a·Ω·iω·β = τ` and `−I_a·Ω·iω·α + e·β = 0`, so
/// `α/τ = e/(e² − (I_a·Ω·ω)²)`. Its tip moves `H·α` along Y, the distance from
/// the ground point at `(0, −R, −H)`, and that distance's rate is `iω`
/// times it. A tilted top spinning about its own axis keeps its tip still.
/// So the rate needs the spin's drift taken out of the tilt's rate, and
/// with it left in the rate would be wrong.
#[test]
fn a_spinning_top_plant_has_its_gyroscopic_response() {
    let (l, spin) = (0.3, 40.0);
    let sys = hanging_top(l, spin);
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let torque = PlantInput::Torque {
        marker: MarkerId(3),
        direction: DVec3::X,
    };
    let outputs = [
        Argument::Distance {
            marker1: MarkerId(4),
            marker2: MarkerId(3),
        },
        Argument::DistanceRate {
            marker1: MarkerId(4),
            marker2: MarkerId(3),
        },
    ];
    let plant = linear_plant_in_motion(&sys, &frame, ReferenceFrame::Inertial, &[torque], &outputs).unwrap();
    let i_t = I_ACROSS + M * l * l;
    for omega in [0.0, 1.0, 3.0, 20.0, 60.0] {
        let e = M * G * l - i_t * omega * omega;
        let alpha = e / (e * e - (I_AXIAL * spin * omega).powi(2));
        let response = plant.frequency_response(omega);
        close_cx(response[0][0], (H * alpha, 0.0), 1e-8, &format!("tip at {omega}"));
        close_cx(response[1][0], (0.0, omega * H * alpha), 1e-8, &format!("tip rate at {omega}"));
    }
}

/// The pendulum's inertia about its centre of mass (hinge axis X, then Y, Z).
const PENDULUM_INERTIA: DVec3 = DVec3::new(0.03, 0.02, 0.006);

/// A vertical shaft (body 2) driven about world Z at `rate`, carrying a
/// pendulum (body 3) hinged on the shaft's axis about X (joint 2), its
/// centre of mass `L` along its −Z, hanging and turning with the shaft.
fn shaft_pendulum(rate: f64) -> System {
    let mut sys = System::new("shaft pendulum");
    sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    sys.add_body(ground()).unwrap();
    let mut shaft = part(2, 1.0, DVec3::ZERO, DVec3::new(0.01, 0.01, 0.02), DVec3::ZERO, DQuat::IDENTITY);
    shaft.angular_velocity = DVec3::new(0.0, 0.0, rate);
    sys.add_body(shaft).unwrap();
    let mut bob = part(3, M, DVec3::new(0.0, 0.0, -L), PENDULUM_INERTIA, DVec3::ZERO, DQuat::IDENTITY);
    bob.angular_velocity = DVec3::new(0.0, 0.0, rate);
    sys.add_body(bob).unwrap();
    let z_to_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 2, DVec3::ZERO, z_to_x);
    marker(&mut sys, 4, 3, DVec3::ZERO, z_to_x);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant { start: 0.0, rate },
    });
    sys
}

/// Seen from the driven shaft, the pendulum hinged on it is an oscillator
/// with `I_h·ω_n² = mgL − Ω²κ` (`κ = I_y − I_z + mL²`, `I_h = I_x + mL²`).
/// From its hinge's torque to its hinge's angle, `1/(I_h·(ω_n² − ω²))`, and
/// to the angle's rate `iω` times that.
#[test]
fn a_pendulum_on_a_driven_shaft_plant_in_the_shaft_frame() {
    let kappa = PENDULUM_INERTIA.y - PENDULUM_INERTIA.z + M * L * L;
    let i_h = PENDULUM_INERTIA.x + M * L * L;
    let rate = 0.7 * (M * G * L / kappa).sqrt();
    let sys = shaft_pendulum(rate);
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let hinge = (JointId(2), DriverSlot::Rotation);
    let torque = PlantInput::JointEffort {
        joint: hinge.0,
        slot: hinge.1,
    };
    let outputs = [
        Argument::JointCoordinate {
            joint: hinge.0,
            slot: hinge.1,
        },
        Argument::JointRate {
            joint: hinge.0,
            slot: hinge.1,
        },
    ];
    let shaft = ReferenceFrame::Body { body: BodyId(2) };
    let plant = linear_plant_in_motion(&sys, &frame, shaft, &[torque], &outputs).unwrap();
    let stiffness = M * G * L - rate * rate * kappa;
    for omega in [0.0, 1.0, 9.0, 30.0] {
        let g = 1.0 / (stiffness - i_h * omega * omega);
        let response = plant.frequency_response(omega);
        close_cx(response[0][0], (g, 0.0), 1e-8, &format!("angle at {omega}"));
        close_cx(response[1][0], (0.0, omega * g), 1e-8, &format!("rate at {omega}"));
    }
}

// ---------------------------------------------------------------------
// As a study.

/// A linear plant study about the static equilibria of its output times:
/// every frame carries the plant and its response at the study's
/// frequencies, the same as `linear_plant` at that equilibrium. The CSV
/// tables the response as `plant.y{o}.u{i}@{ω}.{re,im}`. The study and its
/// result round-trip.
#[test]
fn a_linear_plant_study_reports_every_frame() {
    let sys = sprung_pendulum(30.0, 0.4);
    let torque = PlantInput::JointEffort {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let angle = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let study = Study {
        name: "plant".into(),
        analysis: Analysis::LinearPlant {
            inputs: vec![torque],
            outputs: vec![angle],
            frequencies: vec![0.0, 2.0, 9.0],
            motion: None,
            random: None,
        },
        output: TimeGrid::Times { times: vec![0.0, 1.0] },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    let eq = at_rest(&sys);
    let direct = linear_plant(&sys, eq.time, &eq.state, &[torque], &[angle]).unwrap();
    for frame in &result.frames {
        let plant = frame.plant.as_ref().expect("a plant on every frame");
        for (w, response) in [0.0, 2.0, 9.0].iter().zip(&plant.response) {
            close_cx(response[0][0], { let h = direct.frequency_response(*w)[0][0]; (h[0], h[1]) }, 1e-10, "study vs direct");
        }
        assert_eq!(plant.a.len(), 2);
    }
    let csv = result.to_csv();
    let header = csv.lines().next().unwrap();
    assert!(header.contains("plant.y1.u1@2.re") && header.contains("plant.y1.u1@9.im"), "{header}");
    let back: StudyResult = serde_json::from_str(&serde_json::to_string(&result).unwrap()).unwrap();
    assert_eq!(back, result);
    let again: Study = serde_json::from_str(&serde_json::to_string(&study).unwrap()).unwrap();
    assert_eq!(again, study);
}

/// With `motion`, the study runs the dynamics and takes the plant about
/// each frame's state: the spinning top's gyroscopic response holds at
/// every frame of its steady spin.
#[test]
fn a_linear_plant_study_in_motion_follows_the_run() {
    let (l, spin) = (0.3, 40.0);
    let sys = hanging_top(l, spin);
    let torque = PlantInput::Torque {
        marker: MarkerId(3),
        direction: DVec3::X,
    };
    let tip = Argument::Distance {
        marker1: MarkerId(4),
        marker2: MarkerId(3),
    };
    let study = Study {
        name: "top".into(),
        analysis: Analysis::LinearPlant {
            inputs: vec![torque],
            outputs: vec![tip],
            frequencies: vec![3.0],
            motion: Some(PlantMotion {
                integrator: Integrator {
                    error_tol: Some(1e-10),
                    ..Integrator::default()
                },
                reference: ReferenceFrame::Inertial,
            }),
            random: None,
        },
        output: TimeGrid::Uniform { start: 0.0, end: 0.1, step: 0.05 },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    assert_eq!(result.frames.len(), 3);
    let i_t = I_ACROSS + M * l * l;
    let e = M * G * l - i_t * 9.0;
    let alpha = e / (e * e - (I_AXIAL * spin * 3.0).powi(2));
    for frame in &result.frames {
        let h = frame.plant.as_ref().unwrap().response[0][0][0];
        close_cx(h, (H * alpha, 0.0), 1e-7, &format!("tip at t = {}", frame.time));
    }
}

/// A frequency that is not a finite, non-negative number is a bad study;
/// a plant input on a missing joint is refused with its own code.
#[test]
fn a_linear_plant_study_gates() {
    let sys = sprung_pendulum(30.0, 0.4);
    let angle = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let study = |inputs: Vec<PlantInput>, frequencies: Vec<f64>| Study {
        name: "plant".into(),
        analysis: Analysis::LinearPlant {
            inputs,
            outputs: vec![angle],
            frequencies,
            motion: None,
            random: None,
        },
        output: TimeGrid::Times { times: vec![0.0] },
        measures: Vec::new(),
        reactions: false,
    };
    let torque = PlantInput::JointEffort {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    assert_eq!(run_study(&sys, &study(vec![torque], vec![-1.0])).unwrap_err().code, codes::BAD_STUDY);
    assert_eq!(run_study(&sys, &study(vec![torque], vec![f64::NAN])).unwrap_err().code, codes::BAD_STUDY);
    let missing = PlantInput::JointEffort {
        joint: JointId(7),
        slot: DriverSlot::Rotation,
    };
    assert_eq!(run_study(&sys, &study(vec![missing], vec![1.0])).unwrap_err().code, codes::DANGLING_JOINT);
}

/// A gimballed gyroscope: an outer gimbal yawing about Z (`ψ`, spring
/// `k_ψ`), an inner gimbal pitching about X in it (`θ`, `k_θ`), and a rotor
/// spinning about Y at `Ω` with angular momentum `H = I_a·Ω`, all centred
/// at the origin. Its angular momentum `I_ψ·ψ̇·Z + I_θ·θ̇·X + H·(Y + θ·Z −
/// ψ·X)` gives
/// `I_θ·θ̈ − H·ψ̇ + k_θ·θ = τ_θ` and `I_ψ·ψ̈ + H·θ̇ + k_ψ·ψ = τ_ψ`, so from
/// the gimbals' torques to their angles
/// `[[I_θ·s² + k_θ, −H·s], [H·s, I_ψ·s² + k_ψ]]⁻¹` at `s = iω`, with
/// `I_ψ` the yawing inertias about Z and `I_θ` the pitching ones about X.
/// The same case is compared with MuJoCo in Tier C.
#[test]
fn a_gimballed_gyroscope_plant_couples_its_gimbals() {
    let (k_psi, k_theta, spin) = (5.0, 4.0, 50.0);
    let (outer, inner, rotor) = (DVec3::new(0.02, 0.02, 0.03), DVec3::new(0.015, 0.01, 0.012), DVec3::new(0.01, 0.02, 0.01));
    let mut sys = System::new("gyroscope");
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, 1.0, DVec3::ZERO, outer, DVec3::ZERO, DQuat::IDENTITY)).unwrap();
    sys.add_body(part(3, 0.8, DVec3::ZERO, inner, DVec3::ZERO, DQuat::IDENTITY)).unwrap();
    let mut wheel = part(4, 2.0, DVec3::ZERO, rotor, DVec3::ZERO, DQuat::IDENTITY);
    wheel.angular_velocity = DVec3::new(0.0, spin, 0.0);
    sys.add_body(wheel).unwrap();
    let to_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let to_y = DQuat::from_rotation_x(-std::f64::consts::FRAC_PI_2);
    for (id, body, frame) in [(1, 1, DQuat::IDENTITY), (2, 2, DQuat::IDENTITY), (3, 2, to_x), (4, 3, to_x), (5, 3, to_y), (6, 4, to_y)] {
        marker(&mut sys, id, body, DVec3::ZERO, frame);
    }
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    joint(&mut sys, 3, JointKind::Revolute, 5, 6);
    for (id, j, k) in [(11, 1, k_psi), (12, 2, k_theta)] {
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
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let hinge = |j: u64| (JointId(j), DriverSlot::Rotation);
    let inputs = [hinge(2), hinge(1)].map(|(joint, slot)| PlantInput::JointEffort { joint, slot });
    let outputs = [hinge(2), hinge(1)].map(|(joint, slot)| Argument::JointCoordinate { joint, slot });
    let plant = linear_plant_in_motion(&sys, &frame, ReferenceFrame::Inertial, &inputs, &outputs).unwrap();
    let (i_psi, i_theta, h) = (outer.z + inner.z + rotor.z, inner.x + rotor.x, rotor.y * spin);
    for omega in [1.0, 6.0, 15.0, 60.0] {
        // [[a, −H·s], [H·s, d]] with s = iω; its inverse over the determinant.
        let a = k_theta - i_theta * omega * omega;
        let d = k_psi - i_psi * omega * omega;
        let hs = (0.0, h * omega);
        // det = a·d − (−H·s)(H·s) = a·d + H²s², and s² = −ω².
        let det = (a * d - h * h * omega * omega, 0.0);
        let inv_det = inv(det);
        let want = [
            [mul((d, 0.0), inv_det), mul(hs, inv_det)],
            [mul((-hs.0, -hs.1), inv_det), mul((a, 0.0), inv_det)],
        ];
        let response = plant.frequency_response(omega);
        for (o, row) in want.iter().enumerate() {
            for (i, w) in row.iter().enumerate() {
                close_cx(response[o][i], *w, 1e-8, &format!("H[{o}][{i}] at {omega}"));
            }
        }
    }
}

// ---------------------------------------------------------------------
// The MATLAB / Octave script.

/// The matrix `name` of a script `matlab_script` wrote: `name = [ ... ];`
/// one row per line, or `zeros(r, c)`.
fn script_matrix(script: &str, name: &str) -> Vec<Vec<f64>> {
    let mut lines = script.lines().skip_while(|l| !l.starts_with(&format!("{name} = ")));
    let first = lines.next().unwrap_or_else(|| panic!("no {name}"));
    if let Some(shape) = first.strip_prefix(&format!("{name} = zeros(")) {
        let rows: usize = shape.split(',').next().unwrap().trim().parse().unwrap();
        return vec![Vec::new(); rows];
    }
    assert_eq!(first, format!("{name} = ["));
    lines
        .take_while(|l| *l != "];")
        .map(|l| {
            assert!(l.starts_with("  "), "{name}: {l}");
            l.trim().split(", ").map(|x| x.parse::<f64>().unwrap()).collect()
        })
        .collect()
}

/// The cell array `name`: `name = {'a'; 'b'};`.
fn script_cells(script: &str, name: &str) -> Vec<String> {
    let line = script.lines().find(|l| l.starts_with(&format!("{name} = "))).unwrap();
    let body = line.strip_prefix(&format!("{name} = {{")).unwrap().strip_suffix("};").unwrap();
    body.split("; ").map(|s| s.strip_prefix('\'').unwrap().strip_suffix('\'').unwrap().replace("''", "'")).collect()
}

fn bits(m: &[Vec<f64>]) -> Vec<Vec<u64>> {
    m.iter().map(|r| r.iter().map(|x| x.to_bits()).collect()).collect()
}

/// `Plant::to_matlab` (Adams/Linear `STATEMAT`, `FORMAT=MATLAB`) writes
/// every matrix so that it reads back to the same bits, with the inputs',
/// outputs' and states' names and units, and nothing a MATLAB or Octave
/// reader would stumble on. A study frame writes the same script.
#[test]
fn a_plant_writes_a_matlab_script() {
    let sys = sprung_pendulum(30.0, 0.4);
    let eq = at_rest(&sys);
    let inputs = [
        PlantInput::JointEffort {
            joint: JointId(1),
            slot: DriverSlot::Rotation,
        },
        PlantInput::Force {
            marker: MarkerId(3),
            direction: DVec3::X,
        },
        PlantInput::Torque {
            marker: MarkerId(3),
            direction: DVec3::new(0.0, 0.0, 2.0),
        },
    ];
    let outputs = [
        Argument::JointCoordinate {
            joint: JointId(1),
            slot: DriverSlot::Rotation,
        },
        Argument::JointRate {
            joint: JointId(1),
            slot: DriverSlot::Rotation,
        },
        Argument::Distance {
            marker1: MarkerId(4),
            marker2: MarkerId(3),
        },
        Argument::DistanceRate {
            marker1: MarkerId(4),
            marker2: MarkerId(3),
        },
    ];
    let plant = linear_plant(&sys, eq.time, &eq.state, &inputs, &outputs).unwrap();
    let script = plant.to_matlab();
    for (name, m) in [("A", &plant.a), ("B", &plant.b), ("C", &plant.c), ("D", &plant.d)] {
        assert_eq!(bits(&script_matrix(&script, name)), bits(m), "{name}");
    }
    assert_eq!(
        script_cells(&script, "inputs"),
        ["j1.rotation effort", "m3 force [1 0 0]", "m3 torque [0 0 2]"]
    );
    assert_eq!(script_cells(&script, "input_units"), ["N*m", "N", ""]);
    assert_eq!(
        script_cells(&script, "outputs"),
        ["j1.rotation", "j1.rotation rate", "m4-m3 distance", "m4-m3 distance rate"]
    );
    assert_eq!(script_cells(&script, "output_units"), ["rad", "rad/s", "m", "m/s"]);
    assert_eq!(script_cells(&script, "states"), ["z1", "z1_dot"]);
    // Every line is a comment, an assignment, a matrix row or a matrix's end.
    for line in script.lines() {
        let ok = line.starts_with('%')
            || line.ends_with(" = [")
            || line == "];"
            || (line.starts_with("  ") && !line.contains(" - "))
            || (line.contains(" = ") && line.ends_with(';'));
        assert!(ok, "{line}");
    }
    assert!(script.contains("sys = ss(A, B, C, D, 'InputName', inputs, 'OutputName', outputs, 'StateName', states);"));

    let frame = PlantFrame {
        a: plant.a.clone(),
        b: plant.b.clone(),
        c: plant.c.clone(),
        d: plant.d.clone(),
        response: Vec::new(),
        random: None,
    };
    assert_eq!(frame.to_matlab(plant.linearization.time, &inputs, &outputs), script);

    // Awkward numbers, empty matrices and quotes in nothing but names.
    let odd = vec![
        vec![0.1, -0.0, 1e-300, f64::MIN_POSITIVE / 8.0],
        vec![123_456.789_012_345_6, 1e6, -9.999_999e-5, 2.0f64.sqrt()],
        vec![f64::NAN, f64::INFINITY, f64::NEG_INFINITY, f64::MAX],
        vec![1e-4, 0.0, -1.0, 7.0 / 3.0],
    ];
    let one = [PlantInput::JointEffort {
        joint: JointId(2),
        slot: DriverSlot::Translation,
    }];
    let column = vec![vec![1.0]; 4];
    let script = matlab_script(0.25, &odd, &column, &[], &[], &one, &[]);
    let back = script_matrix(&script, "A");
    for (r, (got, want)) in back.iter().zip(&odd).enumerate() {
        for (k, (g, w)) in got.iter().zip(want).enumerate() {
            assert!(g.to_bits() == w.to_bits() || (g.is_nan() && w.is_nan()), "A[{r}][{k}]: {g} vs {w}");
        }
    }
    assert_eq!(script_matrix(&script, "B"), column);
    assert!(script.contains("C = zeros(0, 4);"), "{script}");
    assert!(script.contains("D = zeros(0, 1);"), "{script}");
    assert!(script.contains("outputs = cell(0, 1);"), "{script}");
    assert_eq!(script_cells(&script, "inputs"), ["j2.translation effort"]);
    assert_eq!(script_cells(&script, "input_units"), ["N"]);
    assert!(script.contains("at t = 0.25 s."));
}
