//! Stiffness benchmark (roadmap §4, "Stiff integrator — evaluated"): does
//! a stiff element make the HHT-α integrator take more steps? Two seconds
//! at the default error tolerance:
//! - a link hanging from a pivot by a revolute, and by a bushing of rising
//!   stiffness in its place (translation `k`, tilt `k_r`, the turn free);
//! - two masses on slides, a soft spring holding the first to the ground
//!   and a spring of rising stiffness between the two, released stretched
//!   by 1 cm, so its fast mode rings: undamped, and damped to 1 % and 10 %
//!   of critical;
//! - the revolute pendulum at tighter tolerances, against a run at 1e-12:
//!   the steps a second-order method takes for its accuracy.
//!
//! ```text
//! cargo run --release --example stiffness
//! ```

use std::f64::consts::FRAC_PI_2;
use std::time::Instant;

use glam::{DMat3, DQuat, DVec3};
use multibody::*;

fn body(id: u64, mass: f64, com: DVec3, inertia: DVec3, at: DVec3, grounded: bool) -> Body {
    Body {
        id: BodyId(id),
        name: format!("b{id}"),
        mass_kg: mass,
        com,
        inertia_com: DMat3::from_diagonal(inertia),
        translation: at,
        rotation: DQuat::IDENTITY,
        grounded,
        velocity: DVec3::ZERO,
        angular_velocity: DVec3::ZERO,
    }
}

fn marker(sys: &mut System, id: u64, on: u64, rotation: DQuat) {
    sys.add_marker(Marker {
        id: MarkerId(id),
        name: format!("m{id}"),
        body: BodyId(on),
        translation: DVec3::ZERO,
        rotation,
    })
    .unwrap();
}

/// A 0.5 kg link released 0.5 rad off vertical: by a revolute (`None`),
/// or by a bushing of translational stiffness `k` and tilt stiffness `k_r`.
fn pendulum(bushing: Option<(f64, f64)>) -> System {
    let mut sys = System::new("pendulum");
    sys.gravity = Some(DVec3::new(0.0, -STANDARD_GRAVITY, 0.0));
    sys.add_body(body(1, 0.0, DVec3::ZERO, DVec3::ZERO, DVec3::ZERO, true)).unwrap();
    let mut link = body(2, 0.5, DVec3::new(0.0, -0.1, 0.0), DVec3::new(2e-3, 1e-4, 2e-3), DVec3::ZERO, false);
    link.rotation = DQuat::from_rotation_z(0.5);
    sys.add_body(link).unwrap();
    marker(&mut sys, 1, 1, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DQuat::IDENTITY);
    match bushing {
        None => {
            sys.add_joint(Joint {
                id: JointId(1),
                name: "pin".into(),
                kind: JointKind::Revolute,
                marker1: MarkerId(1),
                marker2: MarkerId(2),
                suppressed: false,
            })
            .unwrap();
        }
        Some((k, k_r)) => {
            sys.add_force(ForceElement::Bushing {
                id: ForceId(1),
                name: "bushing".into(),
                marker1: MarkerId(1),
                marker2: MarkerId(2),
                stiffness: DVec3::splat(k),
                damping: DVec3::ZERO,
                torsion_stiffness: DVec3::new(k_r, k_r, 0.0),
                torsion_damping: DVec3::ZERO,
            })
            .unwrap();
        }
    }
    sys
}

/// Two 1 kg masses on slides along X: a 100 N/m spring from the ground to
/// the first, a spring of stiffness `k` damped to `zeta` of critical from
/// the first to the second, the second released 1 cm out.
fn pair(k: f64, zeta: f64) -> System {
    let mut sys = System::new("pair");
    sys.add_body(body(1, 0.0, DVec3::ZERO, DVec3::ZERO, DVec3::ZERO, true)).unwrap();
    sys.add_body(body(2, 1.0, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(0.1, 0.0, 0.0), false)).unwrap();
    sys.add_body(body(3, 1.0, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(0.21, 0.0, 0.0), false)).unwrap();
    let along_x = DQuat::from_rotation_y(FRAC_PI_2);
    for (id, on) in [(1, 1), (2, 2), (3, 1), (4, 3)] {
        marker(&mut sys, id, on, along_x);
    }
    for (id, m1, m2) in [(1, 1, 2), (2, 3, 4)] {
        sys.add_joint(Joint {
            id: JointId(id),
            name: format!("slide{id}"),
            kind: JointKind::Prismatic,
            marker1: MarkerId(m1),
            marker2: MarkerId(m2),
            suppressed: false,
        })
        .unwrap();
    }
    sys.add_force(ForceElement::JointSpringDamper {
        id: ForceId(1),
        name: "soft".into(),
        joint: JointId(1),
        slot: DriverSlot::Translation,
        stiffness: 100.0,
        damping: 0.0,
        free_value: 0.0,
        preload: 0.0,
    })
    .unwrap();
    sys.add_force(ForceElement::SpringDamper {
        id: ForceId(2),
        name: "stiff".into(),
        marker1: MarkerId(2),
        marker2: MarkerId(4),
        stiffness: k,
        // Critical for the two masses' relative motion (reduced mass 0.5 kg).
        damping: 2.0 * zeta * (0.5 * k).sqrt(),
        free_length: 0.1,
        preload: 0.0,
    })
    .unwrap();
    sys
}

/// The link's angle from hanging straight down.
fn angle(frame: &DynamicFrame) -> f64 {
    let (_, r) = frame.state.body_pose(BodyId(2)).unwrap();
    let down = r * DVec3::Y;
    down.x.atan2(down.y)
}

fn run(name: &str, sys: &System, settings: &HhtSettings, times: &[f64]) -> Simulation {
    let t = Instant::now();
    let sim = simulate(sys, times, settings).unwrap();
    println!(
        "{name:34} {:8.1} ms  steps {:6}  rejected {:4}  newton {:6}",
        t.elapsed().as_secs_f64() * 1e3,
        sim.stats.steps,
        sim.stats.rejected,
        sim.stats.newton_iterations
    );
    sim
}

fn main() {
    let times: Vec<f64> = (0..=200).map(|k| k as f64 * 0.01).collect();
    let default = HhtSettings::default();
    run("pendulum on a revolute", &pendulum(None), &default, &times);
    for (k, k_r) in [(1e6, 1e4), (1e8, 1e6), (1e10, 1e8)] {
        run(&format!("pendulum on a bushing k = {k:e}"), &pendulum(Some((k, k_r))), &default, &times);
    }
    // Undamped, the fast mode is a real oscillation the error control
    // follows: 29 392 steps at 1e6 N/m, 278 076 at 1e8 and 742 446 at
    // 1e10 (only the first is run here).
    run("ringing pair k = 1e6, undamped", &pair(1e6, 0.0), &default, &times);
    for zeta in [0.01, 0.1] {
        for k in [1e6, 1e8, 1e10] {
            run(&format!("ringing pair k = {k:e}, zeta {zeta}"), &pair(k, zeta), &default, &times);
        }
    }
    let fine = HhtSettings { error_tol: Some(1e-12), ..default };
    let reference = angle(simulate(&pendulum(None), &times, &fine).unwrap().frames.last().unwrap());
    for tol in [1e-4, 1e-6, 1e-8, 1e-10] {
        let settings = HhtSettings { error_tol: Some(tol), ..default };
        let sim = run(&format!("pendulum at tolerance {tol:e}"), &pendulum(None), &settings, &times);
        println!("{:34} angle after 2 s off by {:.1e} rad", "", (angle(sim.frames.last().unwrap()) - reference).abs());
    }
}
