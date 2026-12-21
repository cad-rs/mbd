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
//! - modal truncation: a chain of sliders held from a wall, undamped and
//!   with proportional damping, against the closed-form modal sum of the
//!   modes kept; a free chain's rigid slide; a repeated mode's copies, and
//!   twelve identical sliders (every Krylov space closing at once); every
//!   mode of a spinning top kept; and the study's `lowest`.
//! - reciprocity (Maxwell–Betti): a hanging chain's transfer matrix from
//!   joint efforts to the same joints' angles is symmetric.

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
            lowest: None,
            static_correction: true,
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
            lowest: None,
            static_correction: true,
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
            lowest: None,
            static_correction: true,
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

/// `copies` identical chains of `count` sliders of mass `m` along X, side
/// by side, each slider joined to the next by a spring `k` and a damper `c`
/// (and the first to its chain's wall, if `fixed`). Slider `i` (from 1) of
/// chain `n` is body and joint `100·n + i + 1`, its marker ten times that.
fn slider_chains(copies: u64, count: u64, m: f64, k: f64, c: f64, fixed: bool) -> System {
    let mut sys = System::new("slider chains");
    sys.add_body(ground()).unwrap();
    let along_x = DQuat::from_rotation_y(PI / 2.0);
    for n in 0..copies {
        let wall = 5 + n;
        marker(&mut sys, wall, 1, DVec3::new(0.0, n as f64, 0.0), along_x);
        for i in 1..=count {
            let id = 100 * n + i + 1;
            let at = DVec3::new(0.1 * i as f64, n as f64, 0.0);
            sys.add_body(part(id, m, DVec3::ZERO, DVec3::splat(0.01), at, DQuat::IDENTITY)).unwrap();
            marker(&mut sys, 10 * id, id, DVec3::ZERO, along_x);
            joint(&mut sys, id, JointKind::Prismatic, wall, 10 * id);
            if i > 1 || fixed {
                sys.add_force(ForceElement::SpringDamper {
                    id: ForceId(id),
                    name: format!("spring {id}"),
                    marker1: MarkerId(if i == 1 { wall } else { 10 * (id - 1) }),
                    marker2: MarkerId(10 * id),
                    stiffness: k,
                    damping: c,
                    free_length: 0.1,
                    preload: 0.0,
                })
                .unwrap();
            }
        }
    }
    sys
}

/// Slider `i` of chain `n`'s coordinate, and an effort along it.
fn slide(n: u64, i: u64) -> (Argument, PlantInput) {
    let joint = JointId(100 * n + i + 1);
    let slot = DriverSlot::Translation;
    (Argument::JointCoordinate { joint, slot }, PlantInput::JointEffort { joint, slot })
}

/// A chain's modes in closed form: `(ω_j, φ_j)` with `φ_j(i)` the shape at
/// slider `i` (from 1), lowest first. Held from the wall,
/// `θ_j = (2j − 1)π/(2N + 1)` and `φ_j(i) = sin(i·θ_j)`; free,
/// `θ_j = jπ/N` from `j = 0` and `φ_j(i) = cos((i − ½)·θ_j)`; and
/// `ω_j = 2·√(k/m)·sin(θ_j/2)`.
fn chain_modes(count: u64, m: f64, k: f64, fixed: bool) -> Vec<(f64, Vec<f64>)> {
    let n = count as f64;
    (0..count)
        .map(|j| {
            let j = j as f64;
            let theta = if fixed { (2.0 * j + 1.0) * PI / (2.0 * n + 1.0) } else { j * PI / n };
            let shape = (1..=count)
                .map(|i| if fixed { (i as f64 * theta).sin() } else { ((i as f64 - 0.5) * theta).cos() })
                .collect();
            (2.0 * (k / m).sqrt() * (theta / 2.0).sin(), shape)
        })
        .collect()
}

/// The modal sum of the first `kept` modes: slider `b`'s displacement per
/// unit effort on slider `a` at `omega`, with damping `c = β·k` (each mode
/// `ω_j² − ω² + iω·β·ω_j²` over its modal mass `m·Σφ²`).
fn modal_sum(modes: &[(f64, Vec<f64>)], kept: usize, m: f64, beta: f64, a: usize, b: usize, omega: f64) -> Cx {
    modes[..kept].iter().fold((0.0, 0.0), |acc, (w, phi)| {
        let mass = m * phi.iter().map(|x| x * x).sum::<f64>();
        let term = mul((phi[a - 1] * phi[b - 1] / mass, 0.0), inv((w * w - omega * omega, omega * beta * w * w)));
        (acc.0 + term.0, acc.1 + term.1)
    })
}

/// Modal truncation (`Plant::truncated`) of 40 sliders held from a wall,
/// driven at the tip and seen at the tip and the first slider: the truncated
/// plant's response is the closed-form modal sum of the modes kept, the
/// whole plant's that of them all, and its modes are the lowest of the
/// whole. With every mode kept it is the whole plant. Damping proportional
/// to the stiffness (`c = β·k`) leaves the modes uncoupled, so the modes
/// kept are exactly the whole's damped modes too.
#[test]
fn a_truncated_chain_plant_is_its_lowest_modes_summed() {
    let (count, m, k) = (40, 0.5, 2.0e3);
    let modes = chain_modes(count, m, k, true);
    for beta in [0.0, 2e-3] {
        let sys = slider_chains(1, count, m, k, beta * k, true);
        let eq = at_rest(&sys);
        let ((tip, push), (first, _)) = (slide(0, count), slide(0, 1));
        let plant = linear_plant(&sys, eq.time, &eq.state, &[push], &[tip, first]).unwrap();
        let kept = plant.truncated(5, false).unwrap();
        assert_eq!((kept.a.len(), kept.b.len(), kept.c[0].len()), (10, 10, 10));
        let every = plant.truncated(100, true).unwrap();
        assert_eq!(every.a.len(), plant.a.len());
        let w1 = modes[0].0;
        for omega in [0.3 * w1, 2.5 * w1, 7.0 * w1, 12.0 * w1] {
            let n = count as usize;
            let (truncated, whole, all) = (kept.frequency_response(omega), plant.frequency_response(omega), every.frequency_response(omega));
            for (row, at) in [(0, n), (1, 1)] {
                let what = format!("β {beta}, output {row} at ω = {omega:.3}");
                close_cx(truncated[row][0], modal_sum(&modes, 5, m, beta, n, at, omega), 1e-9, &format!("5 modes, {what}"));
                close_cx(whole[row][0], modal_sum(&modes, n, m, beta, n, at, omega), 1e-9, &format!("all, {what}"));
                close_cx(all[row][0], (whole[row][0][0], whole[row][0][1]), 1e-9, &format!("every mode kept, {what}"));
            }
        }
        // The static correction: one residual mode, above the five, and the
        // static compliances exact, `N/k` at the tip and `1/k` at the first
        // slider (the springs in series); without it they miss the modes
        // left out.
        let corrected = plant.truncated(5, true).unwrap();
        assert_eq!(corrected.a.len(), 12);
        let residual = &corrected.linearization.modes().unwrap()[5];
        assert!(residual.frequency_hz * 2.0 * PI > modes[4].0, "{residual:?}");
        let (fixed, bare) = (corrected.frequency_response(0.0), kept.frequency_response(0.0));
        for (row, want) in [(0, count as f64 / k), (1, 1.0 / k)] {
            close_cx(fixed[row][0], (want, 0.0), 1e-9, &format!("β {beta}, static {row}"));
            assert!((bare[row][0][0] - want).abs() > 1e-3 * want, "β {beta}: the bare truncation's static {row}");
        }
        // Below the first mode, only the left-out modes' dynamics are missing.
        let below = 0.3 * w1;
        let (whole, fixed) = (plant.frequency_response(below), corrected.frequency_response(below));
        let off = ((fixed[0][0][0] - whole[0][0][0]).hypot(fixed[0][0][1] - whole[0][0][1])) / whole[0][0][0].hypot(whole[0][0][1]);
        assert!(off < 1e-4, "β {beta}: corrected off by {off:e} below the first mode");

        // Its modes: the lowest five of the whole, damped as the whole's.
        let (low, full) = (kept.linearization.modes().unwrap(), plant.linearization.modes().unwrap());
        assert_eq!(low.len(), 5);
        for ((got, want), (w, _)) in low.iter().zip(&full).zip(&modes) {
            close(got.frequency_hz * 2.0 * PI, *w, 1e-10, "closed form");
            close(got.real, want.real, 1e-9 * w, "damping as the whole's");
            close(got.imag, want.imag, 1e-10 * w, "damped frequency as the whole's");
        }
    }
}

/// A free chain keeps its rigid slide (`λ = 0`) first, the double integrator
/// `−1/(N·m·ω²)`, and the truncated response is the modal sum of the slide
/// and the flexible modes kept.
#[test]
fn a_truncated_free_chain_keeps_its_rigid_slide() {
    let (count, m, k) = (30, 0.5, 2.0e3);
    let modes = chain_modes(count, m, k, false);
    let sys = slider_chains(1, count, m, k, 0.0, false);
    let eq = at_rest(&sys);
    let (tip, push) = slide(0, count);
    let plant = linear_plant(&sys, eq.time, &eq.state, &[push], &[tip]).unwrap();
    let kept = plant.truncated(4, false).unwrap();
    let low = kept.linearization.modes().unwrap();
    // The slide's double zero (two modes at 0 Hz), then three of the chain's.
    assert_eq!(low.len(), 5);
    assert_eq!((low[0].frequency_hz, low[1].frequency_hz), (0.0, 0.0));
    for (got, (w, _)) in low[2..].iter().zip(&modes[1..]) {
        close(got.frequency_hz * 2.0 * PI, *w, 1e-10, "flexible mode");
    }
    let n = count as usize;
    for omega in [0.05 * modes[1].0, 0.5 * modes[1].0, 1.7 * modes[2].0] {
        let what = format!("ω = {omega:.3}");
        close_cx(kept.frequency_response(omega)[0][0], modal_sum(&modes, 4, m, 0.0, n, n, omega), 1e-9, &what);
        close_cx(plant.frequency_response(omega)[0][0], modal_sum(&modes, n, m, 0.0, n, n, omega), 1e-9, &what);
    }
    // The static correction relieves the slide: its residual mode holds the
    // flexible modes' static share left out, so the flexible part of the
    // response (the slide's −1/(N·m·ω²) taken out) is close to the whole's
    // well below the first flexible mode. Without the slide kept, the chain
    // has no static deflection, and the correction is refused.
    let corrected = plant.truncated(4, true).unwrap();
    let flexible = |g: [f64; 2], omega: f64| -> Cx { (g[0] + 1.0 / (n as f64 * m * omega * omega), g[1]) };
    let omega = 0.05 * modes[1].0;
    let whole = flexible(plant.frequency_response(omega)[0][0], omega);
    let off = |truncation: &Plant| -> f64 {
        let got = flexible(truncation.frequency_response(omega)[0][0], omega);
        (got.0 - whole.0).hypot(got.1 - whole.1) / whole.0.hypot(whole.1)
    };
    let (fixed, bare) = (off(&corrected), off(&kept));
    assert!(fixed < 1e-7 && bare > 1e-2, "flexible part off by {fixed:e} corrected, {bare:e} bare");
    let refused = plant.truncated(0, true).unwrap_err();
    assert_eq!(refused.code, codes::BAD_PLANT, "{refused:?}");
}

/// Two identical chains: every mode twice. The truncation keeps both
/// copies of the two lowest (the shift-invert solves' rounding brings the
/// second copy into the Krylov space; where it cannot, the next benchmark,
/// the process restarts), so one chain's tip response is its own two-mode
/// sum and the other chain does not move.
#[test]
fn a_truncation_keeps_both_copies_of_a_repeated_mode() {
    let (count, m, k) = (20, 0.5, 2.0e3);
    let modes = chain_modes(count, m, k, true);
    let sys = slider_chains(2, count, m, k, 0.0, true);
    let eq = at_rest(&sys);
    let ((tip, push), (other, _)) = (slide(0, count), slide(1, count));
    let plant = linear_plant(&sys, eq.time, &eq.state, &[push], &[tip, other]).unwrap();
    let kept = plant.truncated(4, false).unwrap();
    let low = kept.linearization.modes().unwrap();
    for (got, w) in low.iter().zip([modes[0].0, modes[0].0, modes[1].0, modes[1].0]) {
        close(got.frequency_hz * 2.0 * PI, w, 1e-10, "a copy");
    }
    let n = count as usize;
    for omega in [0.4 * modes[0].0, 1.3 * modes[1].0] {
        let response = kept.frequency_response(omega);
        close_cx(response[0][0], modal_sum(&modes, 2, m, 0.0, n, n, omega), 1e-9, "its own chain");
        let still = (response[1][0][0].powi(2) + response[1][0][1].powi(2)).sqrt();
        let own = (response[0][0][0].powi(2) + response[0][0][1].powi(2)).sqrt();
        assert!(still < 1e-10 * own, "the other chain moves: {still:e}");
    }
}

/// With every mode kept, the truncation of a plant in motion (the spinning
/// top: gyroscopic damping, a stiffness with the spin's softening) is a
/// change of coordinates: its transfer functions are the whole plant's.
/// A truncation to no mode leaves the feedthrough alone, and a study's
/// `lowest` reports the truncated plant.
#[test]
fn a_truncation_of_every_mode_is_the_whole_plant() {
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
    // (Not at ω = 0: the free spin leaves the top no static gain.)
    let every = plant.truncated(3, true).unwrap();
    for omega in [1.0, 3.0, 20.0, 60.0] {
        let (got, want) = (every.frequency_response(omega), plant.frequency_response(omega));
        for row in 0..2 {
            close_cx(got[row][0], (want[row][0][0], want[row][0][1]), 1e-9, &format!("output {row} at {omega}"));
        }
    }
    let none = plant.truncated(0, false).unwrap();
    assert!(none.a.is_empty() && none.b.is_empty() && none.c.iter().all(Vec::is_empty));
    assert_eq!(none.frequency_response(2.0), vec![vec![[0.0, 0.0]]; 2]);

    // A study: the truncated plant on its frames.
    let (count, m, k) = (40, 0.5, 2.0e3);
    let chain = slider_chains(1, count, m, k, 0.0, true);
    let (tip, push) = slide(0, count);
    let study: Study = serde_json::from_str(&format!(
        r#"{{"name":"truncated","analysis":{{"kind":"linear_plant","inputs":[{}],"outputs":[{}],"frequencies":[3.0, 40.0],"lowest":5}},"output":{{"grid":"times","times":[0.0]}},"reactions":false}}"#,
        serde_json::to_string(&push).unwrap(),
        serde_json::to_string(&tip).unwrap(),
    ))
    .unwrap();
    assert!(serde_json::to_string(&study).unwrap().contains(r#""lowest":5"#));
    let frame = run_study(&chain, &study).unwrap().frames.remove(0);
    let got = frame.plant.unwrap();
    let eq = at_rest(&chain);
    let direct = linear_plant(&chain, eq.time, &eq.state, &[push], &[tip]).unwrap().truncated(5, true).unwrap();
    assert_eq!(got.a, direct.a);
    for (omega, response) in [3.0, 40.0].iter().zip(&got.response) {
        assert_eq!(response, &direct.frequency_response(*omega));
    }
    let Analysis::LinearPlant { static_correction, .. } = &study.analysis else { unreachable!() };
    assert!(*static_correction, "on unless turned off");
    let bare: Study = serde_json::from_str(&serde_json::to_string(&study).unwrap().replace(r#""lowest":5"#, r#""lowest":5,"static_correction":false"#)).unwrap();
    assert!(serde_json::to_string(&bare).unwrap().contains(r#""static_correction":false"#));
    let frame = run_study(&chain, &bare).unwrap().frames.remove(0);
    assert_eq!(frame.plant.unwrap().a.len(), 10);
}

/// Twelve identical sliders, each on its own spring: one eigenvalue twelve
/// times over, so every Krylov space closes at its first vector and the
/// Lanczos process restarts at every step. All twelve modes kept are the
/// whole plant (`1/(k − m·ω²)` on each slider, nothing across), and five
/// kept are five copies of the one frequency.
#[test]
fn a_truncation_restarts_where_every_mode_is_the_same() {
    let (m, k) = (0.5, 2.0e3);
    let sys = slider_chains(12, 1, m, k, 0.0, true);
    let eq = at_rest(&sys);
    let ((own, push), (next, _)) = (slide(0, 1), slide(1, 1));
    let plant = linear_plant(&sys, eq.time, &eq.state, &[push], &[own, next]).unwrap();
    let every = plant.truncated(12, true).unwrap();
    for omega in [0.0, 30.0, 90.0] {
        let response = every.frequency_response(omega);
        close_cx(response[0][0], (1.0 / (k - m * omega * omega), 0.0), 1e-9, &format!("own at {omega}"));
        assert!(response[1][0][0].abs() + response[1][0][1].abs() < 1e-15, "{response:?}");
    }
    let five = plant.truncated(5, false).unwrap().linearization.modes().unwrap();
    assert_eq!(five.len(), 5);
    for mode in &five {
        close(mode.frequency_hz * 2.0 * PI, (k / m).sqrt(), 1e-10, "a copy");
    }
}

/// `count` links of length `len` hanging along −Y from hinges about world
/// Z (link `i`, body and joint `i + 1`, from the ground's marker or its
/// parent's tip), gravity −Y.
fn hanging_chain(count: u64, len: f64) -> System {
    let mut sys = System::new("hanging chain");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    for i in 1..=count {
        let id = i + 1;
        let at = DVec3::new(0.0, -len * (i - 1) as f64, 0.0);
        sys.add_body(part(id, 0.5, DVec3::new(0.0, -len / 2.0, 0.0), DVec3::new(2e-3, 1e-4, 2e-3), at, DQuat::IDENTITY))
            .unwrap();
        marker(&mut sys, 10 * id, id, DVec3::ZERO, DQuat::IDENTITY);
        marker(&mut sys, 10 * id + 1, id, DVec3::new(0.0, -len, 0.0), DQuat::IDENTITY);
        let parent = if i == 1 { 1 } else { 10 * i + 1 };
        joint(&mut sys, id, JointKind::Revolute, parent, 10 * id);
    }
    sys
}

/// Maxwell–Betti: from joint efforts to the same joints' angles, the
/// transfer matrix of an undamped chain is symmetric at every frequency,
/// `G(iω) = (K − ω²M)⁻¹` in those coordinates. A hanging chain of 20
/// links, efforts at its root, middle and tip joints: symmetric to
/// rounding (6e-16 of the largest entry). A joint coordinate's row of `C`
/// is its exact gradient (the jets that give a joint effort its direction
/// in `B`). Differenced, it carried 2e-10 of the row: the matrix was
/// symmetric only to 4.5e-11, and the root's angle read −7.4e-12 rad/N·m
/// of a torque on the tip hinge, which leaves the links above it hanging
/// straight.
#[test]
fn a_hanging_chain_plant_is_reciprocal() {
    let sys = hanging_chain(20, 0.2);
    let eq = at_rest(&sys);
    let joints = [2, 11, 21];
    let inputs: Vec<PlantInput> = joints
        .iter()
        .map(|&j| PlantInput::JointEffort { joint: JointId(j), slot: DriverSlot::Rotation })
        .collect();
    let outputs: Vec<Argument> = joints
        .iter()
        .map(|&j| Argument::JointCoordinate { joint: JointId(j), slot: DriverSlot::Rotation })
        .collect();
    let plant = linear_plant(&sys, eq.time, &eq.state, &inputs, &outputs).unwrap();
    for omega in [0.0, 1.0, 5.0, 30.0] {
        let g = plant.frequency_response(omega);
        let largest = g.iter().flatten().fold(0.0_f64, |m, e| m.max(e[0].hypot(e[1])));
        for (i, row) in g.iter().enumerate() {
            for (j, &a) in row.iter().enumerate().take(i) {
                let b = g[j][i];
                let gap = (a[0] - b[0]).hypot(a[1] - b[1]);
                assert!(gap <= 1e-12 * largest, "ω = {omega}: G[{i}][{j}] {a:?} vs G[{j}][{i}] {b:?}");
            }
        }
    }
}
