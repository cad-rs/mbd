//! Tier A benchmarks of cylinders in contact: standing on a plane on four
//! rim points and lying on both rims, each at the penetration its share of
//! the weight gives, and the couple of a tilted one; rolling at the closed form after sliding; a ball at a
//! cylinder's nearest face; a capsule across one; one across another
//! whatever their turns; standing, lying and rolling on a box as on its
//! plane; standing on a meshed floor; the data gates and the document
//! form.

mod common;

use std::collections::BTreeMap;

use common::*;
use std::f64::consts::{FRAC_PI_2, PI};

use glam::{DMat3, DQuat, DVec2, DVec3};
use multibody::*;

const R: f64 = 0.05;
const H: f64 = 0.1;

fn impact(k: f64, e: f64) -> Impact {
    Impact {
        stiffness: k,
        exponent: e,
        damping: 0.0,
        damping_depth: 1.0e-5,
    }
}

fn contact(first: ContactGeometry, second: ContactGeometry, impact: Impact, friction: Option<ContactFriction>) -> ForceElement {
    ForceElement::Contact {
        id: ForceId(10),
        name: "contact".into(),
        first,
        second,
        impact,
        friction,
    }
}

/// The ground (marker 1, the world XY plane, and marker 3 at `fixed`) and
/// one free body of mass [`M`] at `at` turned by `rotation`, its marker 2 at
/// its origin.
fn rig(gravity: bool, at: DVec3, rotation: DQuat, fixed: DVec3) -> System {
    let mut sys = System::new("cylinder");
    if gravity {
        sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    }
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, M, DVec3::ZERO, DVec3::splat(0.01), at, rotation)).unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 1, fixed, DQuat::IDENTITY);
    sys
}

fn plane() -> ContactGeometry {
    ContactGeometry::Plane { marker: MarkerId(1) }
}

fn cylinder(marker: u64) -> ContactGeometry {
    ContactGeometry::Cylinder {
        marker: MarkerId(marker),
        radius: R,
        half_length: H,
    }
}

/// Lying: the cylinder's axis (its marker's Z) along world Y.
fn lying() -> DQuat {
    DQuat::from_rotation_x(FRAC_PI_2)
}

fn at_rest(sys: &System) -> (Vec<ContactLoad>, DVec3) {
    let rest = static_equilibrium(sys, 0.0, None).unwrap();
    let frame = forward_dynamics(sys, 0.0, &rest.state, &BTreeMap::new()).unwrap();
    (frame.contacts(sys).unwrap(), rest.state.body_pose(BodyId(2)).unwrap().0)
}

/// Standing on an end, a cylinder rests on four points of that end's rim,
/// a quarter of the weight each, at the Hertzian penetration a quarter
/// gives (an end is a face of four, as a box's); lying on its side, on the
/// deepest point of each rim, half each.
#[test]
fn a_cylinder_stands_on_four_rim_points_and_lies_on_two() {
    let (k, e) = (1.0e7, 1.5);
    for (rotation, height, points) in [(DQuat::IDENTITY, H, 4), (lying(), R, 2)] {
        let mut sys = rig(true, DVec3::new(0.0, 0.0, height), rotation, DVec3::ZERO);
        sys.add_force(contact(cylinder(2), plane(), impact(k, e), None)).unwrap();
        let (loads, at) = at_rest(&sys);
        assert_eq!(loads.len(), 8, "four points on each rim");
        let carrying: Vec<&ContactLoad> = loads.iter().filter(|l| l.normal_force > 0.0).collect();
        assert_eq!(carrying.len(), points);
        let share = M * G / points as f64;
        let depth = (share / k).powf(1.0 / e);
        for l in &carrying {
            close(l.normal_force, share, 1.0e-6, "an equal part of the weight");
            close(l.depth, depth, 1.0e-6, "its penetration");
            close_v(l.normal, DVec3::Z, 1.0e-12, "up");
        }
        close(at.z, height - depth, 1.0e-6, "the height it rests at");
    }
}

/// Standing tilted by θ about Y and pressed `δ₀` into a plane at its
/// centre line (a linear law), the four points of the lower rim (the
/// deepest along the tilt, then each quarter turn) carry `4·k·δ₀`, and
/// the couple about the centre is `−k·(2·r²·sinθ·cosθ − 4·h·δ₀·sinθ)`
/// about Y: the rim's `2·k·r²` against tilting, less the lever the force
/// gains as the base swings under the centre.
#[test]
fn a_tilted_cylinder_has_the_couple_of_four_rim_points() {
    let (k, theta, d0): (f64, f64, f64) = (1.0e6, 0.01, 1.0e-3);
    let at = DVec3::new(0.0, 0.0, H * theta.cos() - d0);
    let mut sys = rig(false, at, DQuat::from_rotation_y(theta), DVec3::ZERO);
    sys.add_force(contact(cylinder(2), plane(), impact(k, 1.0), None)).unwrap();
    let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
    assert_eq!(loads.iter().filter(|l| l.normal_force > 0.0).count(), 4);
    let force: f64 = loads.iter().map(|l| l.normal_force).sum();
    let couple: DVec3 = loads.iter().map(|l| l.torque).sum();
    close(force, 4.0 * k * d0, 1.0e-9, "the force");
    let expected = -k * (2.0 * R * R * theta.sin() * theta.cos() - 4.0 * H * d0 * theta.sin());
    close(couple.y, expected, 1.0e-9, "the couple about Y");
    close(couple.x, 0.0, 1.0e-12, "none about X");
}

/// A solid cylinder lying on the ground, launched across its axis at
/// 1 m/s without spin (μ = 0.3), slides until friction has spun it up and
/// then rolls on at `v₀/(1 + I/(m·ρ²))`, `I = m·r²/2` about its axis and
/// `ρ = r − δ/2` (the force point the middle of the overlap): 2/3 of the
/// launch speed for a rigid cylinder. It rolls on its two rims exactly, so
/// the closed form holds to the integrator's tolerance.
#[test]
fn a_cylinder_rolls_at_the_closed_form() {
    rolls_at_the_closed_form(plane(), DVec3::ZERO);
}

/// The same on a box's top: it rolls there exactly as on the plane, with
/// no bumps (as a prism of 64 sides it rode over the edges by 0.12 % of
/// its radius).
#[test]
fn a_cylinder_rolls_on_a_box_at_the_closed_form() {
    let block = ContactGeometry::Box {
        marker: MarkerId(3),
        half_extents: DVec3::new(1.0, 1.0, 0.05),
    };
    rolls_at_the_closed_form(block, DVec3::new(0.0, 0.0, -0.05));
}

fn rolls_at_the_closed_form(ground: ContactGeometry, fixed: DVec3) {
    let k = 1.0e6;
    let delta = M * G / (2.0 * k);
    let mut sys = rig(true, DVec3::new(0.0, 0.0, R - delta), lying(), fixed);
    let body = sys.bodies.get_mut(&BodyId(2)).unwrap();
    let across = M * (3.0 * R * R + 4.0 * H * H) / 12.0;
    body.inertia_com = DMat3::from_diagonal(DVec3::new(across, across, 0.5 * M * R * R));
    body.velocity = DVec3::new(1.0, 0.0, 0.0);
    let friction = ContactFriction {
        mu_static: 0.3,
        mu_dynamic: 0.3,
        stiction_velocity: 1.0e-4,
        friction_velocity: 1.0e-4,
        rolling: None,
        spin: None,
    };
    let damped = Impact {
        damping: 2.0 * (2.0 * k * M).sqrt(),
        ..impact(k, 1.0)
    };
    sys.add_force(contact(cylinder(2), ground, damped, Some(friction))).unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-8),
        ..HhtSettings::default()
    };
    let run = simulate(&sys, &grid(0.3, 0.01), &settings).unwrap();
    let x = |t: f64| run.frames.iter().find(|f| (f.time - t).abs() < 1e-9).unwrap().state.body_pose(BodyId(2)).unwrap().0.x;
    let rolling = (x(0.3) - x(0.2)) / 0.1;
    let rho = R - 0.5 * delta;
    close(rolling, 1.0 / (1.0 + 0.5 * R * R / (rho * rho)), 1.0e-4, "rolling speed");
    // It rolls about its axis, not its marker's X or Y.
    let spin = run.frames.last().unwrap().velocity[&BodyId(2)].angular;
    close(spin.y, rolling / rho, 1.0e-3, "spin about the axis");
}

/// A ball meets a cylinder at its nearest face: beyond the side, beyond an
/// end, beyond the rim, and from inside through the nearer face; pushed
/// along the line from that point, the force point in the middle of the
/// overlap.
#[test]
fn a_ball_meets_a_cylinder_s_nearest_face() {
    let r = 0.02;
    let ball = ContactGeometry::Sphere {
        marker: MarkerId(2),
        radius: r,
    };
    for (centre, nearest, normal) in [
        (DVec3::new(0.06, 0.0, 0.03), DVec3::new(R, 0.0, 0.03), DVec3::X),
        (DVec3::new(0.01, 0.02, 0.11), DVec3::new(0.01, 0.02, H), DVec3::Z),
        (DVec3::new(0.0, -0.059, -0.112), DVec3::new(0.0, -R, -H), DVec3::new(0.0, -0.6, -0.8)),
        (DVec3::new(0.0, 0.045, 0.0), DVec3::new(0.0, R, 0.0), DVec3::Y),
        (DVec3::new(0.01, 0.0, -0.095), DVec3::new(0.01, 0.0, -H), -DVec3::Z),
    ] {
        let mut sys = rig(false, centre, DQuat::IDENTITY, DVec3::ZERO);
        sys.add_force(contact(ball.clone(), cylinder(3), impact(1.0e6, 1.5), None)).unwrap();
        let load = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap()[0];
        let gap = (centre - nearest).dot(normal);
        close(load.depth, r - gap, 1.0e-12, "depth");
        close_v(load.normal, normal, 1.0e-12, "out of the nearest face");
        close_v(load.point, nearest - 0.5 * (r - gap) * normal, 1.0e-12, "the middle of the overlap");
    }
}

/// A capsule lying across a cylinder that lies the other way rests on the
/// point that crosses it, its axis's deepest, with the whole weight; its
/// ends, hanging off the curved side, carry nothing.
#[test]
fn a_capsule_rests_across_a_cylinder() {
    let (rc, k) = (0.01, 1.0e6);
    let depth = M * G / k;
    // The fixed cylinder's axis along X (marker 3 turned), its top at z = 0.
    let mut sys = rig(true, DVec3::new(0.0, 0.0, rc - depth), lying(), DVec3::new(0.0, 0.0, -R));
    sys.markers.get_mut(&MarkerId(3)).unwrap().rotation = DQuat::from_rotation_y(FRAC_PI_2);
    let rod = ContactGeometry::Capsule {
        marker: MarkerId(2),
        radius: rc,
        half_length: 0.08,
    };
    sys.add_force(contact(rod, cylinder(3), impact(k, 1.0), None)).unwrap();
    let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
    assert_eq!(loads[0].normal_force + loads[1].normal_force, 0.0, "the ends carry nothing");
    close(loads[2].normal_force, M * G, 1.0e-9, "the crossing carries the weight");
    close_v(loads[2].normal, DVec3::Z, 1.0e-12, "up");
    close(loads[2].point.y, 0.0, 1.0e-12, "at the crossing");
}

/// A cylinder lying across another meets it at one point, the crossing,
/// straight up, at the depth the two radii give: whatever either's turn
/// about its own axis (as prisms of 64 sides they met edge to edge at one
/// turn and side to side, a tenth as stiff, at another).
#[test]
fn a_cylinder_lies_across_another() {
    let k = 1.0e6;
    let depth = M * G / k;
    for (mine, theirs) in [(0.0, 0.0), (0.5 * PI / 64.0, 0.0), (0.3, 1.2), (2.0, -0.4)] {
        let turned = lying() * DQuat::from_rotation_z(mine);
        let mut sys = rig(true, DVec3::new(0.0, 0.0, R - depth), turned, DVec3::new(0.0, 0.0, -R));
        sys.markers.get_mut(&MarkerId(3)).unwrap().rotation = DQuat::from_rotation_y(FRAC_PI_2) * DQuat::from_rotation_z(theirs);
        sys.add_force(contact(cylinder(2), cylinder(3), impact(k, 1.0), None)).unwrap();
        let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
        let carrying: Vec<&ContactLoad> = loads.iter().filter(|l| l.normal_force > 0.0).collect();
        assert_eq!(carrying.len(), 1, "one crossing");
        close(carrying[0].normal_force, M * G, 1.0e-9, "the weight");
        close_v(carrying[0].normal, DVec3::Z, 1.0e-12, "up");
        close_v(carrying[0].point.truncate().extend(0.0), DVec3::ZERO, 1.0e-12, "at the crossing");
    }
}

/// On a box's top, larger than it, a cylinder standing, tilted or lying
/// rests as on the top's plane: the same points, the same rest. (As a prism
/// of 64 sides it stood on 64 corners and lay on four.)
#[test]
fn a_cylinder_on_a_box_rests_as_on_its_plane() {
    let block = ContactGeometry::Box {
        marker: MarkerId(3),
        half_extents: DVec3::new(0.3, 0.3, 0.05),
    };
    for (rotation, height) in [(DQuat::IDENTITY, H), (lying(), R), (DQuat::from_rotation_x(0.3), H * 0.3_f64.cos() + R * 0.3_f64.sin())] {
        let rest = |second: ContactGeometry, fixed: DVec3| {
            let mut sys = rig(true, DVec3::new(0.01, -0.02, height), rotation, fixed);
            sys.add_force(contact(cylinder(2), second, impact(1.0e7, 1.5), None)).unwrap();
            let rest = static_equilibrium(&sys, 0.0, None).unwrap();
            let loads = forward_dynamics(&sys, 0.0, &rest.state, &BTreeMap::new()).unwrap().contacts(&sys).unwrap();
            let mut carrying: Vec<(f64, DVec3)> = loads.iter().filter(|l| l.normal_force > 0.0).map(|l| (l.normal_force, l.point)).collect();
            let key = |p: DVec3| ((p.x * 1.0e7).round() as i64, (p.y * 1.0e7).round() as i64);
            carrying.sort_by_key(|(_, p)| key(*p));
            (rest.state.body_pose(BodyId(2)).unwrap(), carrying)
        };
        let (on_plane, plane_points) = rest(plane(), DVec3::ZERO);
        let (on_box, box_points) = rest(block.clone(), DVec3::new(0.0, 0.0, -0.05));
        // Without friction it may rest anywhere across: the static solve
        // leaves it where its path ends, to 1e-10.
        close(on_box.0.z, on_plane.0.z, 1.0e-12, "the height it rests at");
        close_v(on_box.0, on_plane.0, 1.0e-8, "where it rests");
        assert_eq!(box_points.len(), plane_points.len());
        for ((fb, pb), (fp, pp)) in box_points.iter().zip(&plane_points) {
            close(*fb, *fp, 1.0e-9, "each point's force");
            // Upright, the square faces the way of a tilt of 1e-9 or so,
            // which rounding turns a little: the points to 1e-8.
            close_v(*pb, *pp, 1.0e-8, "each point");
        }
    }
}

/// A plate from `z = −thickness` to `z = 0`, its top cut into the lattice
/// of `xs` × `ys`, its walls and bottom into a few large triangles.
fn plate(xs: &[f64], ys: &[f64], thickness: f64) -> (Vec<DVec3>, Vec<[usize; 3]>) {
    let (nx, ny) = (xs.len(), ys.len());
    let mut vertices: Vec<DVec3> = Vec::with_capacity(nx * ny + 4);
    for &y in ys {
        for &x in xs {
            vertices.push(DVec3::new(x, y, 0.0));
        }
    }
    let top = |i: usize, j: usize| j * nx + i;
    let (x0, x1, y0, y1) = (xs[0], xs[nx - 1], ys[0], ys[ny - 1]);
    let base = vertices.len();
    vertices.extend([
        DVec3::new(x0, y0, -thickness),
        DVec3::new(x1, y0, -thickness),
        DVec3::new(x1, y1, -thickness),
        DVec3::new(x0, y1, -thickness),
    ]);
    let (b00, b10, b11, b01) = (base, base + 1, base + 2, base + 3);
    // Each face a convex polygon, anticlockwise seen from outside, cut
    // into a fan from its first corner.
    let mut faces: Vec<Vec<usize>> = Vec::new();
    for j in 0..ny - 1 {
        for i in 0..nx - 1 {
            faces.push(vec![top(i, j), top(i + 1, j), top(i + 1, j + 1), top(i, j + 1)]);
        }
    }
    faces.push(vec![b00, b01, b11, b10]);
    faces.push([b00, b10].into_iter().chain((0..nx).rev().map(|i| top(i, 0))).collect());
    faces.push([b01].into_iter().chain((0..nx).map(|i| top(i, ny - 1))).chain([b11]).collect());
    faces.push([b00].into_iter().chain((0..ny).map(|j| top(0, j))).chain([b01]).collect());
    faces.push([b10, b11].into_iter().chain((0..ny).rev().map(|j| top(nx - 1, j))).collect());
    let triangles = faces
        .iter()
        .flat_map(|f| (1..f.len() - 1).map(move |k| [f[0], f[k], f[k + 1]]))
        .collect();
    (vertices, triangles)
}

/// A cylinder standing on a meshed floor (a pressure over the vertices
/// under its end) carries its weight straight up.
#[test]
fn a_cylinder_stands_on_a_meshed_floor() {
    // A floor 0.2 m square, a 5 mm lattice, its top at z = 0.
    let lattice: Vec<f64> = (0..=40).map(|i| -0.1 + 0.2 * i as f64 / 40.0).collect();
    let (vertices, triangles) = plate(&lattice, &lattice, 0.02);
    let floor = ContactGeometry::Mesh {
        marker: MarkerId(3),
        vertices,
        triangles,
    };
    let mut on_mesh = rig(true, DVec3::new(0.0, 0.0, H - 1.0e-5), DQuat::IDENTITY, DVec3::ZERO);
    on_mesh.add_force(contact(cylinder(2), floor, impact(1.0e9, 1.0), None)).unwrap();
    let (loads, _) = at_rest(&on_mesh);
    let force: DVec3 = loads.iter().map(|l| l.normal_force * l.normal).sum();
    close_v(force, DVec3::new(0.0, 0.0, M * G), 1.0e-9, "the weight, straight up");
}

/// The data gates: a radius or a length that is not positive is
/// `bad_force_element`; a cylinder against a cam profile has no model. The
/// document form round-trips.
#[test]
fn cylinder_validation_and_document_form() {
    let base = rig(true, DVec3::new(0.0, 0.0, 0.2), DQuat::IDENTITY, DVec3::ZERO);
    for (radius, half_length) in [(0.0, 0.1), (0.05, -0.1), (f64::NAN, 0.1)] {
        let mut sys = base.clone();
        let bad = ContactGeometry::Cylinder {
            marker: MarkerId(2),
            radius,
            half_length,
        };
        sys.add_force(contact(bad, plane(), impact(1.0e6, 1.0), None)).unwrap();
        assert_eq!(dynamic_ic(&sys, 0.0).unwrap_err().code, codes::BAD_FORCE_ELEMENT);
    }
    let mut cam = base.clone();
    let profile = ContactGeometry::Profile {
        marker: MarkerId(3),
        segments: vec![ProfileSegment::circle(DVec2::ZERO, 0.2)],
    };
    cam.add_force(contact(cylinder(2), profile, impact(1.0e6, 1.0), None)).unwrap();
    assert_eq!(dynamic_ic(&cam, 0.0).unwrap_err().code, codes::CONTACT_UNSUPPORTED);
    let element = contact(cylinder(2), plane(), Impact::default(), None);
    let text = serde_json::to_string(&element).unwrap();
    assert_eq!(serde_json::from_str::<ForceElement>(&text).unwrap(), element, "{text}");
    let read: ContactGeometry = serde_json::from_str(r#"{"shape":"cylinder","marker":2,"radius":0.05,"half_length":0.1}"#).unwrap();
    assert_eq!(read, cylinder(2));
}
