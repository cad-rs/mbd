//! Tier A benchmarks of convex polyhedra in contact: a box written as a
//! convex polyhedron moves as the box does (on a plane, on a box, under a
//! capsule, against a ball); closed forms for a prism resting on its
//! corners, polyhedra resting face to face (their shares of the overlap's
//! area, a full face's corners 1 each), a point or a ball at the nearest
//! feature, crossed ridges touching at one point, a capsule across a ridge;
//! a tumbling polyhedron keeps its energy; the data gates and the
//! document form.

mod common;

use common::*;
use glam::{DQuat, DVec2, DVec3};
use multibody::*;

fn hertz(k: f64) -> Impact {
    Impact {
        stiffness: k,
        exponent: 1.5,
        damping: 0.0,
        damping_depth: 1.0e-4,
    }
}

fn linear(k: f64) -> Impact {
    Impact {
        stiffness: k,
        exponent: 1.0,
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

fn rubbing(mu: f64) -> Option<ContactFriction> {
    Some(ContactFriction {
        mu_static: mu,
        mu_dynamic: mu,
        stiction_velocity: 1.0e-4,
        friction_velocity: 1.0e-4,
        rolling: None,
        spin: None,
    })
}

/// The ground (marker 1, the world XY plane, and marker 3 at `fixed`) and
/// one free body of mass [`M`] at `at`, its marker 2 at its origin.
fn rig(gravity: bool, at: DVec3, rotation: DQuat, fixed: DVec3) -> System {
    let mut sys = System::new("convex");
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

fn convex(marker: u64, vertices: Vec<DVec3>) -> ContactGeometry {
    ContactGeometry::Convex {
        marker: MarkerId(marker),
        vertices,
    }
}

/// A box's eight corners.
fn box_corners(half: DVec3) -> Vec<DVec3> {
    let mut out = Vec::new();
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            for sz in [-1.0, 1.0] {
                out.push(DVec3::new(sx * half.x, sy * half.y, sz * half.z));
            }
        }
    }
    out
}

/// A right prism over a regular polygon of `sides` corners on the
/// circumradius `r` (a corner on +X), from `−h` to `+h` along Z.
fn prism(sides: usize, r: f64, h: f64, turn: f64) -> Vec<DVec3> {
    let mut out = Vec::new();
    for z in [-h, h] {
        for k in 0..sides {
            let t = turn + std::f64::consts::TAU * k as f64 / sides as f64;
            out.push(DVec3::new(r * t.cos(), r * t.sin(), z));
        }
    }
    out
}

/// A triangular prism lying along `along` (X or Y), its ridge up at the
/// origin and its base `depth` below, `half` long each way.
fn ridge(along: DVec3, depth: f64, half: f64, up: f64) -> Vec<DVec3> {
    let across = DVec3::Z.cross(along);
    let mut out = Vec::new();
    for s in [-half, half] {
        out.push(s * along);
        out.push(s * along + depth * across - up * depth * DVec3::Z);
        out.push(s * along - depth * across - up * depth * DVec3::Z);
    }
    out
}

fn loads(sys: &System) -> Vec<ContactLoad> {
    dynamic_ic(sys, 0.0).unwrap().contacts(sys).unwrap()
}

/// A hexagonal prism standing on a plane rests on its six lower corners,
/// each carrying a sixth of the weight at the penetration a sixth gives
/// (the Hertzian law per corner, as a box on its four); points inside the
/// hull or on a face are no corners and report nothing.
#[test]
fn a_prism_rests_on_its_lower_corners() {
    let (k, e, h) = (1.0e6, 1.5, 0.05);
    let mut vertices = prism(6, 0.1, h, 0.0);
    vertices.extend([DVec3::ZERO, DVec3::new(0.0, 0.0, -h), DVec3::new(0.02, 0.01, h)]);
    let mut sys = rig(true, DVec3::new(0.0, 0.0, h), DQuat::IDENTITY, DVec3::ZERO);
    sys.add_force(contact(convex(2, vertices), plane(), hertz(k), None)).unwrap();
    let rest = static_equilibrium(&sys, 0.0, None).unwrap();
    let frame = forward_dynamics(&sys, 0.0, &rest.state, &std::collections::BTreeMap::new()).unwrap();
    let loads = frame.contacts(&sys).unwrap();
    assert_eq!(loads.len(), 12, "a hexagonal prism has twelve corners");
    let touching: Vec<&ContactLoad> = loads.iter().filter(|l| l.depth > 0.0).collect();
    assert_eq!(touching.len(), 6, "it rests on six");
    let expected = (M * G / (6.0 * k)).powf(1.0 / e);
    for load in &touching {
        close(load.depth, expected, 1.0e-6, "corner penetration");
        close(load.normal_force, M * G / 6.0, 1.0e-6, "corner load");
        close_v(load.normal, DVec3::Z, 1.0e-12, "corner normal");
    }
}

/// The largest difference between two runs' body positions and
/// velocities.
fn apart(a: &Simulation, b: &Simulation) -> (f64, f64) {
    assert_eq!(a.frames.len(), b.frames.len());
    let mut worst = (0.0_f64, 0.0_f64);
    for (fa, fb) in a.frames.iter().zip(&b.frames) {
        let (pa, pb) = (fa.state.body_pose(BodyId(2)).unwrap().0, fb.state.body_pose(BodyId(2)).unwrap().0);
        let (va, vb) = (fa.velocity[&BodyId(2)], fb.velocity[&BodyId(2)]);
        worst.0 = worst.0.max((pa - pb).length());
        worst.1 = worst.1.max((va.linear - vb.linear).length()).max((va.angular - vb.angular).length());
    }
    worst
}

/// A box written as a convex polyhedron — its eight corners — moves as the
/// box does, to the integrator's tolerance: sliding on a plane, sliding on
/// a bigger box (either or both as polyhedra), a capsule sliding on it, and
/// a ball glancing off its edge.
#[test]
fn a_box_written_as_a_polyhedron_moves_as_the_box() {
    let settings = HhtSettings {
        error_tol: Some(1.0e-9),
        ..HhtSettings::default()
    };
    let damped = |k: f64| Impact {
        damping: 2000.0,
        damping_depth: 1.0e-5,
        ..hertz(k)
    };
    let as_box = |marker: u64, half: DVec3| ContactGeometry::Box {
        marker: MarkerId(marker),
        half_extents: half,
    };
    let as_hull = |marker: u64, half: DVec3| convex(marker, box_corners(half));
    let compare = |what: &str, build: &dyn Fn(bool) -> System, end: f64| {
        let runs: Vec<Simulation> = [false, true]
            .iter()
            .map(|&hull| simulate(&build(hull), &grid(end, 0.005), &settings).unwrap())
            .collect();
        let (dp, dv) = apart(&runs[0], &runs[1]);
        assert_eq!(runs[0].stats.steps, runs[1].stats.steps, "{what}: the same steps");
        assert!(dp < 1.0e-10 && dv < 1.0e-8, "{what}: positions {dp:e} m, velocities {dv:e}");
    };
    let lid = DVec3::new(0.1, 0.08, 0.05);
    // On a plane.
    compare(
        "box on a plane",
        &|hull| {
            let mut sys = rig(true, DVec3::new(0.0, 0.0, lid.z - 1.0e-4), DQuat::IDENTITY, DVec3::ZERO);
            sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
            let shape = if hull { as_hull(2, lid) } else { as_box(2, lid) };
            sys.add_force(contact(shape, plane(), damped(1.0e6), rubbing(0.25))).unwrap();
            sys
        },
        0.1,
    );
    // On a bigger box: the lid as a polyhedron, the block as one, or both.
    let block = DVec3::new(0.5, 0.4, 0.1);
    for (lid_hull, block_hull) in [(true, false), (false, true), (true, true)] {
        compare(
            &format!("box on a box (lid {lid_hull}, block {block_hull})"),
            &|hull| {
                let mut sys = rig(true, DVec3::new(0.0, 0.0, lid.z - 1.0e-4), DQuat::from_rotation_z(0.3), DVec3::new(0.0, 0.0, -block.z));
                sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.2, 0.0);
                let upper = if hull && lid_hull { as_hull(2, lid) } else { as_box(2, lid) };
                let lower = if hull && block_hull { as_hull(3, block) } else { as_box(3, block) };
                sys.add_force(contact(upper, lower, damped(1.0e6), rubbing(0.3))).unwrap();
                sys
            },
            0.1,
        );
    }
    // A capsule sliding on it, tilted so the axis's deepest point matters.
    compare(
        "capsule on a box",
        &|hull| {
            let r = 0.03;
            let mut sys = rig(true, DVec3::new(0.0, 0.0, r - 1.0e-4), DQuat::from_rotation_y(1.4), DVec3::new(0.0, 0.0, -block.z));
            sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(0.5, 0.0, 0.0);
            let rod = ContactGeometry::Capsule {
                marker: MarkerId(2),
                radius: r,
                half_length: 0.1,
            };
            let lower = if hull { as_hull(3, block) } else { as_box(3, block) };
            sys.add_force(contact(rod, lower, damped(1.0e6), rubbing(0.3))).unwrap();
            sys
        },
        0.1,
    );
    // A ball glancing off its edge.
    compare(
        "ball off a box edge",
        &|hull| {
            let (r, half) = (0.05, DVec3::new(0.1, 0.1, 0.5));
            let b = r / 2.0_f64.sqrt();
            let mut sys = rig(false, DVec3::new(-0.1, -b, 0.0), DQuat::IDENTITY, DVec3::new(half.x, half.y, 0.0));
            sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
            let ball = ContactGeometry::Sphere {
                marker: MarkerId(2),
                radius: r,
            };
            let block = if hull { as_hull(3, half) } else { as_box(3, half) };
            sys.add_force(contact(ball, block, hertz(1.0e7), None)).unwrap();
            sys
        },
        0.2,
    );
}

/// Polyhedra resting face to face, from the separating-axis test and the
/// clipped face: a cube on a big hexagonal prism rests on its four
/// corners, a hexagonal prism on a big box on its six — a full face's
/// corners carry 1 each, as on a plane — and two equal hexagonal prisms
/// stacked, the upper turned 30°, on the twelve corners of the dodecagon
/// their faces overlap in, whose area is `4√3 − 6` of a hexagon's: shares
/// `6·(4√3 − 6)` in all. Each case rests at the penetration
/// `m·g/(k·Σshare)`, its points carrying equal parts, in the middle of the
/// overlap.
#[test]
fn polyhedra_rest_face_to_face() {
    let k = 1.0e6;
    let top = 0.2;
    let dodecagon = 6.0 * (4.0 * 3.0_f64.sqrt() - 6.0);
    let cube = DVec3::splat(0.05);
    let cases: [(&str, ContactGeometry, ContactGeometry, f64, usize, f64); 3] = [
        (
            "cube on a prism",
            ContactGeometry::Box {
                marker: MarkerId(2),
                half_extents: cube,
            },
            convex(3, prism(6, 0.5, 0.1, 0.0)),
            cube.z,
            4,
            4.0,
        ),
        (
            "prism on a box",
            convex(2, prism(6, 0.06, 0.04, 0.0)),
            ContactGeometry::Box {
                marker: MarkerId(3),
                half_extents: DVec3::new(0.5, 0.5, 0.1),
            },
            0.04,
            6,
            6.0,
        ),
        (
            "prism on a prism",
            convex(2, prism(6, 0.1, 0.04, std::f64::consts::FRAC_PI_6)),
            convex(3, prism(6, 0.1, 0.1, 0.0)),
            0.04,
            12,
            dodecagon,
        ),
    ];
    for (what, upper, lower, height, points, shares) in cases {
        let depth = M * G / (shares * k);
        let mut sys = rig(true, DVec3::new(0.0, 0.0, top + height - depth), DQuat::IDENTITY, DVec3::new(0.0, 0.0, top - 0.1));
        sys.add_force(contact(upper, lower, linear(k), None)).unwrap();
        let loads = loads(&sys);
        let carrying: Vec<&ContactLoad> = loads.iter().filter(|l| l.normal_force > 0.0).collect();
        assert_eq!(carrying.len(), points, "{what}: {points} points");
        for l in &carrying {
            close(l.share, shares / points as f64, 1.0e-9, &format!("{what}: its share of the area"));
            close(l.normal_force, M * G / points as f64, 1.0e-9, &format!("{what}: an equal part"));
            close_v(l.normal, DVec3::Z, 1.0e-12, &format!("{what}: up"));
            close(l.point.z, top - 0.5 * depth, 1.0e-12, &format!("{what}: the middle of the overlap"));
        }
    }
}

/// A point or a ball meets a polyhedron at its nearest feature: a point
/// inside a tetrahedron leaves through the nearest face, by the distance
/// to it; a ball beyond a corner, an edge or a face is pushed along the
/// line from the nearest point of it; a ball resting on a face carries its
/// weight at the penetration `m·g/k`.
#[test]
fn a_point_or_a_ball_meets_the_nearest_feature() {
    // The tetrahedron x, y, z ≥ 0, x + y + z ≤ 1 (marker 3 at the origin).
    let tetrahedron = vec![DVec3::ZERO, DVec3::X, DVec3::Y, DVec3::Z];
    let slant = DVec3::ONE / 3.0_f64.sqrt();
    let at = |p: DVec3, first: ContactGeometry| {
        let mut sys = rig(false, p, DQuat::IDENTITY, DVec3::ZERO);
        sys.add_force(contact(first, convex(3, tetrahedron.clone()), hertz(1.0e6), None)).unwrap();
        loads(&sys)[0]
    };
    let point = ContactGeometry::Point { marker: MarkerId(2) };
    // Inside, nearest the slanted face.
    let inner = DVec3::new(0.3, 0.3, 0.3);
    let load = at(inner, point.clone());
    close(load.depth, (1.0 - 0.9) / 3.0_f64.sqrt(), 1.0e-12, "depth to the slanted face");
    close_v(load.normal, slant, 1.0e-12, "out through it");
    // Inside, nearest the face y = 0.
    let load = at(DVec3::new(0.3, 0.05, 0.2), point);
    close(load.depth, 0.05, 1.0e-12, "depth to y = 0");
    close_v(load.normal, -DVec3::Y, 1.0e-12, "out through it");
    let r = 0.1;
    let ball = ContactGeometry::Sphere {
        marker: MarkerId(2),
        radius: r,
    };
    for (centre, nearest) in [
        (DVec3::new(-0.05, -0.05, -0.05), DVec3::ZERO),
        (DVec3::new(0.5, -0.06, -0.06), DVec3::new(0.5, 0.0, 0.0)),
        (DVec3::new(0.2, 0.2, -0.07), DVec3::new(0.2, 0.2, 0.0)),
        (DVec3::splat(0.36), DVec3::splat(1.0 / 3.0)),
    ] {
        let load = at(centre, ball.clone());
        let gap = centre - nearest;
        close(load.depth, r - gap.length(), 1.0e-12, "depth");
        close_v(load.normal, gap.normalize(), 1.0e-12, "along the line from the nearest point");
        close_v(load.point, nearest - 0.5 * (r - gap.length()) * gap.normalize(), 1.0e-12, "the middle of the overlap");
    }
    // Resting on the top face of a frustum under gravity.
    let k = 1.0e6;
    let mut frustum = prism(8, 0.3, 0.0, 0.0);
    for v in frustum.iter_mut().skip(8) {
        *v = DVec3::new(0.5 * v.x, 0.5 * v.y, 0.1);
    }
    for v in frustum.iter_mut().take(8) {
        v.z = -0.1;
    }
    let mut sys = rig(true, DVec3::new(0.01, 0.02, 0.1 + r - M * G / k), DQuat::IDENTITY, DVec3::ZERO);
    sys.add_force(contact(ball, convex(3, frustum), linear(k), None)).unwrap();
    let load = &loads(&sys)[0];
    close(load.normal_force, M * G, 1.0e-9, "the weight");
    close_v(load.normal, DVec3::Z, 1.0e-12, "up");
}

/// Two ridges crossed — a triangular prism along Y, its ridge up at the
/// origin, and one along X turned over, its ridge down `sink` into it —
/// touch at one point between the ridges, pushing along their common
/// perpendicular at the overlap.
#[test]
fn crossed_ridges_touch_at_one_point() {
    let sink = 1.0e-4;
    let mut sys = rig(false, DVec3::new(0.0, 0.0, -sink), DQuat::from_rotation_x(std::f64::consts::PI), DVec3::ZERO);
    sys.add_force(contact(
        convex(2, ridge(DVec3::X, 0.1, 0.2, 1.0)),
        convex(3, ridge(DVec3::Y, 0.1, 0.2, 1.0)),
        hertz(1.0e6),
        None,
    ))
    .unwrap();
    let loads = loads(&sys);
    let carrying: Vec<&ContactLoad> = loads.iter().filter(|l| l.normal_force > 0.0).collect();
    assert_eq!(carrying.len(), 1, "one point");
    close(carrying[0].depth, sink, 1.0e-12, "the overlap");
    close_v(carrying[0].normal, DVec3::Z, 1.0e-12, "the ridges' common perpendicular");
    close_v(carrying[0].point, DVec3::new(0.0, 0.0, -0.5 * sink), 1.0e-12, "between the ridges");
}

/// A capsule lying on a polyhedron's top face rests on its two ends, half
/// the weight each; lying across a ridge with its ends hanging down, on
/// the point that crosses the ridge with the whole weight.
#[test]
fn a_capsule_on_a_polyhedron_rests_on_its_ends_or_across_a_ridge() {
    let (r, k) = (0.03, 1.0e6);
    let rod = ContactGeometry::Capsule {
        marker: MarkerId(2),
        radius: r,
        half_length: 0.1,
    };
    // The capsule's axis (marker Z) along world X.
    let lying = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let resting = |block: Vec<DVec3>, top: f64, sag: f64| {
        let mut sys = rig(true, DVec3::new(0.0, 0.0, top + r - sag), lying, DVec3::ZERO);
        sys.add_force(contact(rod.clone(), convex(3, block), linear(k), None)).unwrap();
        loads(&sys)
    };
    let on_face = resting(prism(8, 0.4, 0.1, 0.0), 0.1, M * G / (2.0 * k));
    assert_eq!(on_face.len(), 3, "two ends and the deepest point");
    close(on_face[0].normal_force, 0.5 * M * G, 1.0e-9, "one end");
    close(on_face[1].normal_force, 0.5 * M * G, 1.0e-9, "the other end");
    assert_eq!(on_face[2].normal_force, 0.0, "nothing more in the middle");
    let across = resting(ridge(DVec3::Y, 0.05, 0.3, 1.0), 0.0, M * G / k);
    assert_eq!(across[0].normal_force + across[1].normal_force, 0.0, "the ends hang over");
    close(across[2].normal_force, M * G, 1.0e-9, "the whole weight on the ridge");
    close(across[2].point.x, 0.0, 1.0e-12, "at the ridge");
    close_v(across[2].normal, DVec3::Z, 1.0e-12, "up, off the ridge");
}

/// An irregular polyhedron dropped turning onto a plane, the contact
/// conservative (Hertzian, no damping, no friction): it bounces and
/// tumbles on its corners, and the energy stays put.
#[test]
fn a_tumbling_polyhedron_keeps_its_energy() {
    let vertices = vec![
        DVec3::new(0.08, 0.01, -0.05),
        DVec3::new(-0.06, 0.07, -0.04),
        DVec3::new(-0.05, -0.08, -0.06),
        DVec3::new(0.02, 0.0, 0.09),
        DVec3::new(0.07, -0.06, 0.03),
        DVec3::new(-0.07, 0.02, 0.05),
    ];
    let mut sys = rig(true, DVec3::new(0.0, 0.0, 0.2), DQuat::from_rotation_x(0.4), DVec3::ZERO);
    sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::new(3.0, -2.0, 5.0);
    sys.add_force(contact(convex(2, vertices), plane(), hertz(1.0e7), None)).unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-9),
        ..HhtSettings::default()
    };
    let run = simulate(&sys, &grid(0.6, 0.01), &settings).unwrap();
    let total = |f: &DynamicFrame| energy(&sys, &f.state, &f.velocity).unwrap().total();
    let start = total(&run.frames[0]);
    let worst = run.frames.iter().map(|f| (total(f) - start).abs()).fold(0.0, f64::max);
    let bounced = run.frames.iter().any(|f| f.contacts(&sys).unwrap().iter().any(|l| l.normal_force > 0.0));
    assert!(bounced, "it reaches the plane");
    // Observed: 3.3e-5 J of 4.1 J.
    assert!(worst < 3.0e-5 * start, "energy drift {worst:e} J of {start} J");
}

/// The data gates: fewer than four points, points in one plane and a
/// point not finite are each `bad_force_element`; a polyhedron against a
/// cam profile has no model. The document form round-trips.
#[test]
fn convex_validation_and_document_form() {
    let base = rig(true, DVec3::new(0.0, 0.0, 0.05), DQuat::IDENTITY, DVec3::ZERO);
    let square = vec![DVec3::ZERO, DVec3::X, DVec3::new(1.0, 1.0, 0.0), DVec3::Y];
    let mut nan = box_corners(DVec3::splat(0.1));
    nan[3].z = f64::NAN;
    for bad in [square, box_corners(DVec3::splat(0.1))[..3].to_vec(), nan] {
        let mut sys = base.clone();
        sys.add_force(contact(convex(2, bad), plane(), hertz(1.0e6), None)).unwrap();
        let refused = dynamic_ic(&sys, 0.0).unwrap_err();
        assert_eq!(refused.code, codes::BAD_FORCE_ELEMENT);
        assert!(refused.detail.contains("four"), "{refused:?}");
    }
    let mut cam = base.clone();
    cam.add_force(contact(
        convex(2, box_corners(DVec3::splat(0.1))),
        ContactGeometry::Profile {
            marker: MarkerId(3),
            segments: vec![ProfileSegment::circle(DVec2::ZERO, 0.2)],
        },
        hertz(1.0e6),
        None,
    ))
    .unwrap();
    assert_eq!(dynamic_ic(&cam, 0.0).unwrap_err().code, codes::CONTACT_UNSUPPORTED);
    let element = contact(convex(2, prism(5, 0.1, 0.02, 0.1)), plane(), Impact::default(), rubbing(0.3));
    let text = serde_json::to_string(&element).unwrap();
    assert_eq!(serde_json::from_str::<ForceElement>(&text).unwrap(), element, "{text}");
    let read: ContactGeometry =
        serde_json::from_str(r#"{"shape":"convex","marker":2,"vertices":[[0,0,0],[1,0,0],[0,1,0],[0,0,1]]}"#).unwrap();
    assert_eq!(read, convex(2, vec![DVec3::ZERO, DVec3::X, DVec3::Y, DVec3::Z]));
}
