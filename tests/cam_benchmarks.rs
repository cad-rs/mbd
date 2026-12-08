//! Tier A benchmarks of cam contact (`ContactGeometry::Profile`): closed
//! forms for cams of gcs sketch curves driven at constant speed:
//! - an eccentric circle against a flat-faced follower (harmonic lift, the
//!   contact's compliance included);
//! - the same against an in-line roller and a knife edge
//!   (`y = e·sin θ + √((R + r)² − e²·cos²θ)`);
//! - a tangent cam drawn as a gcs sketch (base arc, two flanks, nose arc)
//!   against a flat face, quasi-statically: the lift is the support
//!   function of the two circles' hull, through every hand-over between
//!   arcs, lines and joins;
//! - a circular-arc cam (four tangent convex arcs) against a flat face,
//!   quasi-statically: the lift is the support of the arc whose normals
//!   face the follower;
//! - a roller resting in a notch on both flanks;
//! - the gates and the document.

mod common;

use std::f64::consts::{FRAC_PI_2, PI};

use common::*;
use glam::{DQuat, DVec2, DVec3};
use multibody::*;

/// The cam's turning rate (rad/s).
const RATE: f64 = 10.0;

/// The follower's mass.
const FOLLOWER: f64 = 0.5;

/// A cam (body 2) on a revolute about world Z driven at [`RATE`] from
/// angle 0, its profile `segments` on marker 4 at its origin; a follower
/// (body 3) on a prismatic along world Y through the cam's axis, starting
/// at height `y0` moving at `v0`, carrying `follower` on marker 5 at its
/// origin (frame `face`); gravity −Y; the contact `impact`, frictionless.
fn cam_rig(
    segments: Vec<ProfileSegment>,
    follower: fn(MarkerId) -> ContactGeometry,
    face: DQuat,
    (y0, v0): (f64, f64),
    impact: Impact,
) -> System {
    let mut sys = System::new("cam");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    let mut cam = part(2, 1.0, DVec3::ZERO, DVec3::splat(0.01), DVec3::ZERO, DQuat::IDENTITY);
    cam.angular_velocity = DVec3::new(0.0, 0.0, RATE);
    sys.add_body(cam).unwrap();
    let mut slider = part(3, FOLLOWER, DVec3::ZERO, DVec3::splat(0.001), DVec3::new(0.0, y0, 0.0), DQuat::IDENTITY);
    slider.velocity = DVec3::new(0.0, v0, 0.0);
    sys.add_body(slider).unwrap();
    let along_y = DQuat::from_rotation_x(-FRAC_PI_2);
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 4, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 5, 3, DVec3::ZERO, face);
    marker(&mut sys, 6, 1, DVec3::ZERO, along_y);
    marker(&mut sys, 7, 3, DVec3::ZERO, along_y);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Prismatic, 6, 7);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant { start: 0.0, rate: RATE },
    });
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "cam".into(),
        first: ContactGeometry::Profile {
            marker: MarkerId(4),
            segments,
        },
        second: follower(MarkerId(5)),
        impact,
        friction: None,
    })
    .unwrap();
    sys
}

fn linear(k: f64, c: f64) -> Impact {
    Impact {
        stiffness: k,
        exponent: 1.0,
        damping: c,
        damping_depth: 1.0e-9,
    }
}

/// A flat face looking down (−Y) at the cam.
fn face_down() -> DQuat {
    DQuat::from_rotation_x(FRAC_PI_2)
}

fn tight() -> HhtSettings {
    HhtSettings {
        error_tol: Some(1.0e-9),
        ..HhtSettings::default()
    }
}

/// One turn of the cam, every 5 ms.
fn one_turn() -> Vec<f64> {
    grid(2.0 * PI / RATE, 0.005)
}

/// A circle of radius `R` about `(e, 0)` turning at ω lifts a flat face to
/// `e·sin ωt + R`, the harmonic motion. The face rides on the contact's
/// spring, which carries `m·(g + ÿ)`: it sits `m·(g − eω²·sin ωt)/k`
/// lower.
#[test]
fn an_eccentric_cam_lifts_a_flat_face_harmonically() {
    let (e, r, k) = (0.01, 0.05, 1.0e6);
    let c = (k * FOLLOWER).sqrt();
    let y0 = r - FOLLOWER * G / k;
    let sys = cam_rig(
        vec![ProfileSegment::circle(DVec2::new(e, 0.0), r)],
        |m| ContactGeometry::Plane { marker: m },
        face_down(),
        (y0, e * RATE),
        linear(k, c),
    );
    let run = simulate(&sys, &one_turn(), &tight()).unwrap();
    let mut worst: f64 = 0.0;
    for frame in &run.frames {
        let s = (RATE * frame.time).sin();
        let expected = e * s + r - FOLLOWER * (G - e * RATE * RATE * s) / k;
        let y = frame.state.body_pose(BodyId(3)).unwrap().0.y;
        worst = worst.max((y - expected).abs());
    }
    println!("flat face: worst {worst:.2e} m");
    assert!(worst < 1e-8, "worst {worst:e} m");
}

/// The same eccentric circle against an in-line roller of radius `r`
/// lifts its centre to `y = e·sin θ + √((R + r)² − e²·cos²θ)`, and a knife
/// edge (`r = 0`) to the same with `R` alone. The stiff contact sinks
/// 0.05 µm under the follower's load, which is all the deviation.
#[test]
fn an_eccentric_cam_drives_a_roller_and_a_knife_edge() {
    let (e, big_r) = (0.01, 0.04);
    let k = 1.0e8;
    let c = 2.0 * 0.3 * (k * FOLLOWER).sqrt();
    let roller = 0.01;
    for (radius, follower) in [
        (roller, (|m| ContactGeometry::Sphere { marker: m, radius: 0.01 }) as fn(MarkerId) -> ContactGeometry),
        (0.0, |m| ContactGeometry::Point { marker: m }),
    ] {
        let reach = big_r + radius;
        let lift = |t: f64| {
            let th = RATE * t;
            e * th.sin() + (reach * reach - e * e * th.cos() * th.cos()).sqrt()
        };
        let sys = cam_rig(
            vec![ProfileSegment::circle(DVec2::new(e, 0.0), big_r)],
            follower,
            DQuat::IDENTITY,
            (lift(0.0), e * RATE),
            linear(k, c),
        );
        let run = simulate(&sys, &one_turn(), &tight()).unwrap();
        let worst = run
            .frames
            .iter()
            .map(|f| (f.state.body_pose(BodyId(3)).unwrap().0.y - lift(f.time)).abs())
            .fold(0.0_f64, f64::max);
        println!("radius {radius}: worst {worst:.2e} m");
        assert!(worst < 1e-7, "radius {radius}: worst {worst:e} m");
    }
}

/// A tangent cam as gcs draws it: a base circle of radius `R_b` about the
/// axis and a nose circle of radius `R_n` at distance `d`, joined by their
/// outer tangents. The base arc runs round the back, the flanks are
/// tangent lines, and the nose arc closes it. Its outline is the hull of the
/// two circles, so a flat face above it rests at the hull's support
/// `h = max(R_b, d·sin θ + R_n)`, less the contact's `mg/k`, as the cam
/// turns. That takes the dwell on the base arc, the rise on a flank, the
/// nose and every smooth join between them. The sweep is a static study,
/// each solve seeded from the last pose. Where the cam falls away, that
/// seed starts clear of it with nothing resisting the weight, and the
/// solve settles back onto the contact.
#[test]
fn a_tangent_cam_from_a_gcs_sketch_lifts_by_its_hull() {
    let (rb, rn, d, k): (f64, f64, f64, f64) = (0.04, 0.015, 0.05, 1.0e7);
    let beta = ((rb - rn) / d).acos();
    let at = |center: DVec2, r: f64, angle: f64| center + r * DVec2::new(angle.cos(), angle.sin());
    let nose = DVec2::new(d, 0.0);
    let mut sketch = gcs::Sketch::new();
    let base = sketch.add_arc(0.0, 0.0, rb, beta, 2.0 * PI - beta);
    let (p, q) = (at(DVec2::ZERO, rb, -beta), at(nose, rn, -beta));
    let lower = sketch.add_line(p.x, p.y, q.x, q.y);
    let tip = sketch.add_arc(d, 0.0, rn, -beta, beta);
    let (p, q) = (at(nose, rn, beta), at(DVec2::ZERO, rb, beta));
    let upper = sketch.add_line(p.x, p.y, q.x, q.y);
    let segments: Vec<ProfileSegment> =
        [base, lower, tip, upper].iter().map(|id| ProfileSegment::from_sketch(&sketch, *id)).collect();

    let sag = FOLLOWER * G / k;
    let sys = cam_rig(
        segments,
        |m| ContactGeometry::Plane { marker: m },
        face_down(),
        (rb - sag, 0.0),
        linear(k, 0.0),
    );
    let study = Study {
        name: "lift".into(),
        analysis: Analysis::Static,
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 2.0 * PI / RATE,
            step: 0.002,
        },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    let mut worst: f64 = 0.0;
    for frame in &result.frames {
        let expected = rb.max(d * (RATE * frame.time).sin() + rn) - sag;
        worst = worst.max((frame.bodies[&BodyId(3)].position.y - expected).abs());
    }
    println!("tangent cam: worst {worst:.2e} m");
    assert!(worst < 1e-11, "worst {worst:e} m");
}

/// A circular-arc cam: base and nose circles joined by convex flank arcs
/// tangent to both (as in the Tier C cases). It is convex, and each arc's
/// outward normals sweep its own span of directions, so a flat face above
/// it rests at the support `h = c_i·u + r_i` of the arc whose span holds
/// the face's normal `u`, less `mg/k`. The cam turns a full turn in a static
/// study seeded from each last pose. That takes the hand-over at the four
/// smooth joins between arcs, and the settling where the cam falls away.
#[test]
fn a_circular_arc_cam_lifts_a_flat_face_by_its_arcs() {
    let (rb, rn, d, rho, k): (f64, f64, f64, f64, f64) = (0.04, 0.015, 0.05, 0.08, 1.0e7);
    let x = (d * d - (rho - rn).powi(2) + (rho - rb).powi(2)) / (2.0 * d);
    let y = ((rho - rb).powi(2) - x * x).sqrt();
    let (upper, lower, nose) = (DVec2::new(x, -y), DVec2::new(x, y), DVec2::new(d, 0.0));
    let angle = |v: DVec2| v.y.atan2(v.x);
    let arcs = [
        (DVec2::ZERO, rb, angle(-upper), angle(-lower)),
        (lower, rho, angle(-lower), angle(nose - lower)),
        (nose, rn, angle(nose - lower), angle(nose - upper)),
        (upper, rho, angle(nose - upper), angle(-upper)),
    ];
    let segments: Vec<ProfileSegment> = arcs.iter().map(|&(c, r, a, b)| ProfileSegment::arc(c, r, a, b)).collect();
    // The support along the cam-frame direction at angle `phi`.
    let support = |phi: f64| -> f64 {
        let u = DVec2::new(phi.cos(), phi.sin());
        let (c, r, _, _) = arcs
            .iter()
            .find(|(_, _, a, b)| (phi - a).rem_euclid(2.0 * PI) <= (b - a).rem_euclid(2.0 * PI))
            .expect("the arcs' normals go all the way round");
        c.dot(u) + r
    };
    let sag = FOLLOWER * G / k;
    let sys = cam_rig(
        segments,
        |m| ContactGeometry::Plane { marker: m },
        face_down(),
        (rb - sag, 0.0),
        linear(k, 0.0),
    );
    let study = Study {
        name: "lift".into(),
        analysis: Analysis::Static,
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 2.0 * PI / RATE,
            step: 0.002,
        },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    let mut worst: f64 = 0.0;
    for frame in &result.frames {
        // World +Y in the cam's frame, turned by −θ.
        let expected = support(FRAC_PI_2 - RATE * frame.time) - sag;
        worst = worst.max((frame.bodies[&BodyId(3)].position.y - expected).abs());
    }
    println!("circular-arc cam: worst {worst:.2e} m");
    assert!(worst < 1e-11, "worst {worst:e} m");
}

/// A roller resting in a right-angled notch presses on both flanks: each
/// carries `mg/√2` along its normal, at the penetration `mg/(√2·k)`.
#[test]
fn a_roller_rests_in_a_notch_on_both_flanks() {
    let (k, r) = (1.0e6, 0.2);
    let corners = [
        DVec2::new(-1.0, -1.0),
        DVec2::new(1.0, -1.0),
        DVec2::new(1.0, 1.0),
        DVec2::new(0.0, 0.0),
        DVec2::new(-1.0, 1.0),
    ];
    let notch: Vec<ProfileSegment> =
        (0..5).map(|i| ProfileSegment::line(corners[i], corners[(i + 1) % 5])).collect();
    let mut sys = System::new("notch");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    let height = r * 2.0_f64.sqrt();
    sys.add_body(part(3, FOLLOWER, DVec3::ZERO, DVec3::splat(0.001), DVec3::new(0.0, height, 0.0), DQuat::IDENTITY))
        .unwrap();
    let along_y = DQuat::from_rotation_x(-FRAC_PI_2);
    marker(&mut sys, 4, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 5, 3, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 6, 1, DVec3::ZERO, along_y);
    marker(&mut sys, 7, 3, DVec3::ZERO, along_y);
    joint(&mut sys, 2, JointKind::Prismatic, 6, 7);
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "notch".into(),
        first: ContactGeometry::Sphere {
            marker: MarkerId(5),
            radius: r,
        },
        second: ContactGeometry::Profile {
            marker: MarkerId(4),
            segments: notch,
        },
        impact: linear(k, 0.0),
        friction: None,
    })
    .unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let loaded: Vec<ContactLoad> = eq.contacts(&sys).unwrap().into_iter().filter(|l| l.normal_force > 0.0).collect();
    assert_eq!(loaded.len(), 2, "{loaded:?}");
    let each = FOLLOWER * G / 2.0_f64.sqrt();
    for load in &loaded {
        close(load.normal_force, each, 1e-9, "flank load");
        close(load.depth, each / k, 1e-9, "flank penetration");
        close(load.normal.y, 1.0 / 2.0_f64.sqrt(), 1e-9, "flank normal");
    }
    close(loaded[0].normal.x, -loaded[1].normal.x, 1e-12, "mirrored flanks");
}

/// A profile that does not close is a bad element; a profile against a box
/// has no contact model; a system with a profile round-trips through serde.
#[test]
fn profile_gates_and_document() {
    let mut open: Vec<ProfileSegment> = (0..3)
        .map(|i| {
            let a = DVec2::new((i as f64).cos(), (i as f64).sin());
            let b = DVec2::new(((i + 1) as f64).cos(), ((i + 1) as f64).sin());
            ProfileSegment::line(a, b)
        })
        .collect();
    let sys = cam_rig(
        vec![ProfileSegment::circle(DVec2::ZERO, 0.05)],
        |m| ContactGeometry::Point { marker: m },
        DQuat::IDENTITY,
        (0.05, 0.0),
        linear(1e6, 0.0),
    );
    let mut bad = sys.clone();
    if let Some(ForceElement::Contact { first: ContactGeometry::Profile { segments, .. }, .. }) =
        bad.forces.get_mut(&ForceId(10))
    {
        *segments = std::mem::take(&mut open);
    }
    assert_eq!(bad.validate().unwrap_err().code, codes::BAD_FORCE_ELEMENT);
    let mut boxed = sys.clone();
    if let Some(ForceElement::Contact { second, .. }) = boxed.forces.get_mut(&ForceId(10)) {
        *second = ContactGeometry::Box {
            marker: MarkerId(5),
            half_extents: DVec3::splat(0.01),
        };
    }
    assert_eq!(boxed.validate().unwrap_err().code, codes::CONTACT_UNSUPPORTED);
    let text = serde_json::to_string(&sys).unwrap();
    assert!(text.contains("\"shape\":\"profile\""), "{text}");
    let back: System = serde_json::from_str(&text).unwrap();
    assert_eq!(back, sys);
}
