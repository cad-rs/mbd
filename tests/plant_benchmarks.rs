//! Tier A benchmarks of linear plants (Adams/Linear `STATEMAT`): the
//! state-space model's frequency response against closed forms:
//! - a damped, sprung pendulum driven by a joint torque and by a force at
//!   its centre of mass, seen through its angle, its rate and a distance;
//! - a double pendulum's 2×2 transfer matrix from two joint torques to two
//!   joint angles;
//! - an inverted pendulum's unstable plant;
//! - the model's structure, the gates and the document.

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
