//! The pendulum chain the scaling and bench examples time.

use glam::{DMat3, DQuat, DVec3};
use multibody::*;

/// N links of length 0.2 m hanging along −Y from a grounded pivot, each
/// hinged about world Z to the one above, released from a 0.5 rad tilt.
pub fn chain(n: usize) -> System {
    let mut sys = System::new("chain");
    sys.gravity = Some(DVec3::new(0.0, -STANDARD_GRAVITY, 0.0));
    let len = 0.2;
    let tilt = DQuat::from_rotation_z(0.5);
    let body = |id: u64, at: DVec3, grounded: bool| Body {
        id: BodyId(id),
        name: format!("b{id}"),
        mass_kg: if grounded { 0.0 } else { 0.5 },
        com: if grounded {
            DVec3::ZERO
        } else {
            DVec3::new(0.0, -len / 2.0, 0.0)
        },
        inertia_com: if grounded {
            DMat3::ZERO
        } else {
            DMat3::from_diagonal(DVec3::new(2e-3, 1e-4, 2e-3))
        },
        translation: at,
        rotation: if grounded { DQuat::IDENTITY } else { tilt },
        grounded,
        velocity: DVec3::ZERO,
        angular_velocity: DVec3::ZERO,
    };
    sys.add_body(body(0, DVec3::ZERO, true)).unwrap();
    for i in 1..=n as u64 {
        sys.add_body(body(
            i,
            tilt * DVec3::new(0.0, -len * (i - 1) as f64, 0.0),
            false,
        ))
        .unwrap();
        let parent = if i == 1 {
            DVec3::ZERO
        } else {
            DVec3::new(0.0, -len, 0.0)
        };
        for (id, on, at) in [(2 * i - 1, i - 1, parent), (2 * i, i, DVec3::ZERO)] {
            sys.add_marker(Marker {
                id: MarkerId(id),
                name: format!("m{id}"),
                body: BodyId(on),
                translation: at,
                rotation: DQuat::IDENTITY,
            })
            .unwrap();
        }
        sys.add_joint(Joint {
            id: JointId(i),
            name: format!("j{i}"),
            kind: JointKind::Revolute,
            marker1: MarkerId(2 * i - 1),
            marker2: MarkerId(2 * i),
            suppressed: false,
        })
        .unwrap();
    }
    sys
}
