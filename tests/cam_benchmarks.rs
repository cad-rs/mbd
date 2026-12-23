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
//! - the gates and the document;
//! - cams of gcs's other curves: an ellipse and two half ellipses under a
//!   flat face (the support function), a circle drawn as a rational
//!   NURBS against all three followers (the circle's closed forms), a
//!   roller on an ellipse against a knife edge on its offset (a foot-point
//!   solve of the test's own), and their sketch, document and gates;
//! - stiff followers swept quasi-statically, and static solves that land
//!   on a thin cam from far above or pressed by a spring.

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
/// edge (`r = 0`) to the same with `R` alone. The roller is a ball or a
/// cylinder along the cam's axis (which presses on its two ends, so it
/// sinks half as far). The stiff contact sinks 0.05 µm under the
/// follower's load, which is all the deviation.
#[test]
fn an_eccentric_cam_drives_a_roller_and_a_knife_edge() {
    let (e, big_r) = (0.01, 0.04);
    let k = 1.0e8;
    let c = 2.0 * 0.3 * (k * FOLLOWER).sqrt();
    let roller = 0.01;
    for (radius, follower) in [
        (roller, (|m| ContactGeometry::Sphere { marker: m, radius: 0.01 }) as fn(MarkerId) -> ContactGeometry),
        (roller, |m| ContactGeometry::Cylinder {
            marker: m,
            radius: 0.01,
            half_length: 0.005,
        }),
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

/// The notch of [`a_roller_rests_in_a_notch_on_both_flanks`] under a roller
/// of radius `r` on marker 5 (turned by `turn` on the follower), body 3 on
/// a prismatic along Y, at rest.
fn in_the_notch(follower: ContactGeometry, turn: DQuat, k: f64) -> (System, Vec<ContactLoad>) {
    let corners = [
        DVec2::new(-1.0, -1.0),
        DVec2::new(1.0, -1.0),
        DVec2::new(1.0, 1.0),
        DVec2::new(0.0, 0.0),
        DVec2::new(-1.0, 1.0),
    ];
    let notch: Vec<ProfileSegment> = (0..5).map(|i| ProfileSegment::line(corners[i], corners[(i + 1) % 5])).collect();
    let mut sys = System::new("notch");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    sys.add_body(part(3, FOLLOWER, DVec3::ZERO, DVec3::splat(0.001), DVec3::new(0.0, 0.3, 0.0), DQuat::IDENTITY))
        .unwrap();
    let along_y = DQuat::from_rotation_x(-FRAC_PI_2);
    marker(&mut sys, 4, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 5, 3, DVec3::ZERO, turn);
    marker(&mut sys, 6, 1, DVec3::ZERO, along_y);
    marker(&mut sys, 7, 3, DVec3::ZERO, along_y);
    joint(&mut sys, 2, JointKind::Prismatic, 6, 7);
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "notch".into(),
        first: follower,
        second: ContactGeometry::Profile {
            marker: MarkerId(4),
            segments: notch,
        },
        impact: linear(k, 0.0),
        friction: None,
    })
    .unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let loaded = eq.contacts(&sys).unwrap().into_iter().filter(|l| l.normal_force > 0.0).collect();
    (sys, loaded)
}

/// A cylinder roller along the cam's axis rests in the notch on both
/// flanks at both its ends: each of the four carries `mg/(2√2)` along its
/// flank's normal, at the penetration that gives.
#[test]
fn a_cylinder_roller_rests_in_a_notch_at_both_ends() {
    let (k, half) = (1.0e6, 0.05);
    let roller = ContactGeometry::Cylinder {
        marker: MarkerId(5),
        radius: 0.2,
        half_length: half,
    };
    let (_, loaded) = in_the_notch(roller, DQuat::IDENTITY, k);
    assert_eq!(loaded.len(), 4, "{loaded:?}");
    let each = FOLLOWER * G / (2.0 * 2.0_f64.sqrt());
    for load in &loaded {
        close(load.normal_force, each, 1e-9, "flank load");
        close(load.depth, each / k, 1e-9, "flank penetration");
        close(load.normal.y, 1.0 / 2.0_f64.sqrt(), 1e-9, "flank normal");
        close(load.point.z.abs(), half, 1e-12, "at an end");
    }
}

/// A roller turned by ψ about X (misaligned on its follower) presses its
/// lower end deeper: across the flat floor of a wide profile, its two ends
/// carry `mg/2 ± k·h·sin ψ`, which still sum to the weight.
#[test]
fn a_misaligned_roller_loads_one_end_more() {
    let (k, half, psi) = (1.0e6, 0.05, 1.0e-5_f64);
    let mut sys = System::new("floor");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    sys.add_body(part(3, FOLLOWER, DVec3::ZERO, DVec3::splat(0.001), DVec3::new(0.0, 0.2, 0.0), DQuat::IDENTITY))
        .unwrap();
    let along_y = DQuat::from_rotation_x(-FRAC_PI_2);
    marker(&mut sys, 4, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 5, 3, DVec3::ZERO, DQuat::from_rotation_x(psi));
    marker(&mut sys, 6, 1, DVec3::ZERO, along_y);
    marker(&mut sys, 7, 3, DVec3::ZERO, along_y);
    joint(&mut sys, 2, JointKind::Prismatic, 6, 7);
    let floor = [DVec2::new(-1.0, -1.0), DVec2::new(1.0, -1.0), DVec2::new(1.0, 0.0), DVec2::new(-1.0, 0.0)];
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "floor".into(),
        first: ContactGeometry::Cylinder {
            marker: MarkerId(5),
            radius: 0.2,
            half_length: half,
        },
        second: ContactGeometry::Profile {
            marker: MarkerId(4),
            segments: (0..4).map(|i| ProfileSegment::line(floor[i], floor[(i + 1) % 4])).collect(),
        },
        impact: linear(k, 0.0),
        friction: None,
    })
    .unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let mut loaded: Vec<ContactLoad> = eq.contacts(&sys).unwrap().into_iter().filter(|l| l.normal_force > 0.0).collect();
    loaded.sort_by(|a, b| a.point.z.total_cmp(&b.point.z));
    assert_eq!(loaded.len(), 2, "{loaded:?}");
    let weight = FOLLOWER * G;
    let lean = k * half * psi.sin();
    close(loaded[0].normal_force, 0.5 * weight - lean, 1e-9, "the raised end");
    close(loaded[1].normal_force, 0.5 * weight + lean, 1e-9, "the lowered end");
    let mut across = sys.clone();
    across.markers.get_mut(&MarkerId(5)).unwrap().rotation = DQuat::from_rotation_x(FRAC_PI_2);
    assert_eq!(dynamic_ic(&across, 0.0).unwrap_err().code, codes::DEGENERATE_FORCE, "a roller across the cam's plane");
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

// ---------------------------------------------------------------------
// Cams of gcs's other curves: ellipses, ellipse arcs, splines, offsets.

/// An ellipse in the cam's frame: centre, semi-axes along its own axes
/// (the first turned `tilt` from X), as gcs draws it from its major end.
#[derive(Clone, Copy)]
struct Ellipse {
    c: DVec2,
    a: f64,
    b: f64,
    tilt: f64,
}

impl Ellipse {
    fn axes(&self) -> (DVec2, DVec2) {
        let u = DVec2::new(self.tilt.cos(), self.tilt.sin());
        (u, u.perp())
    }

    fn segment(&self) -> ProfileSegment {
        ProfileSegment::ellipse(self.c, self.c + self.a * self.axes().0, self.b)
    }

    fn at(&self, t: f64) -> (DVec2, DVec2) {
        let (u, v) = self.axes();
        (
            self.c + self.a * t.cos() * u + self.b * t.sin() * v,
            -self.a * t.sin() * u + self.b * t.cos() * v,
        )
    }

    /// Its support along the unit `w`: `c·w + √(a²(u·w)² + b²(v·w)²)`.
    fn support(&self, w: DVec2) -> f64 {
        let (u, v) = self.axes();
        self.c.dot(w) + (self.a * self.a * u.dot(w).powi(2) + self.b * self.b * v.dot(w).powi(2)).sqrt()
    }

    /// The signed distance from `p` (negative inside), and the outward
    /// normal at its nearest point: that point from the best of 512
    /// samples, then Newton on `(C(t) − p)·C′(t) = 0`.
    fn distance(&self, p: DVec2) -> (f64, DVec2) {
        let samples = 512;
        let mut t = (0..samples)
            .map(|k| k as f64 * 2.0 * PI / samples as f64)
            .min_by(|x, y| (self.at(*x).0 - p).length().total_cmp(&(self.at(*y).0 - p).length()))
            .unwrap();
        let (u, v) = self.axes();
        for _ in 0..50 {
            let (q, d1) = self.at(t);
            let d2 = -self.a * t.cos() * u - self.b * t.sin() * v;
            let f = (q - p).dot(d1);
            let df = d1.dot(d1) + (q - p).dot(d2);
            let step = f / df;
            t -= step;
            if step.abs() < 1e-17 {
                break;
            }
        }
        let (q, d1) = self.at(t);
        let normal = DVec2::new(d1.y, -d1.x).normalize();
        let local = p - self.c;
        let inside = (local.dot(u) / self.a).powi(2) + (local.dot(v) / self.b).powi(2) < 1.0;
        let d = (p - q).length();
        (if inside { -d } else { d }, normal)
    }

    /// Where a follower of radius `r` (a knife edge at 0) on the line
    /// along the unit `w` through the origin first touches it from far
    /// along `w`: its centre's distance along `w`, and the cosine between
    /// the contact's normal and `w`.
    fn resting(&self, w: DVec2, r: f64) -> (f64, f64) {
        let (mut lo, mut hi) = (self.c.dot(w), self.support(w) + r + 1.0);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if self.distance(mid * w).0 - r > 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let y = 0.5 * (lo + hi);
        (y, self.distance(y * w).1.dot(w))
    }
}

/// A follower geometry on its marker.
type Follower = fn(MarkerId) -> ContactGeometry;

/// A profile's support along a cam-frame direction.
type Support = Box<dyn Fn(DVec2) -> f64>;

/// The follower's height, cam-frame up `w` at time `t` (world +Y turned
/// back by the cam's angle).
fn up_in_cam(t: f64) -> DVec2 {
    let phi = FRAC_PI_2 - RATE * t;
    DVec2::new(phi.cos(), phi.sin())
}

/// A quasi-static turn of the cam, every `step` seconds.
fn static_turn(step: f64) -> Study {
    Study {
        name: "lift".into(),
        analysis: Analysis::Static,
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 2.0 * PI / RATE,
            step,
        },
        measures: Vec::new(),
        reactions: false,
    }
}

/// An ellipse, off the axis and tilted, under a flat face: the face rests
/// at the ellipse's support `c·w + √(a²(u·w)² + b²(v·w)²)` along the
/// cam-frame vertical `w`, less `mg/k`. The same of two half ellipses as
/// gcs ellipse arcs, with one major axis and two minor radii, joined
/// smoothly at the major ends: the support of whichever half faces `w`.
/// A static study over a full turn: the lowest point is gcs's extreme
/// along the face's normal.
#[test]
fn an_ellipse_lifts_a_flat_face_by_its_support() {
    let k = 1.0e7;
    let sag = FOLLOWER * G / k;
    let whole = Ellipse {
        c: DVec2::new(0.004, -0.002),
        a: 0.04,
        b: 0.025,
        tilt: 0.3,
    };
    let (upper, lower) = (
        Ellipse { b: 0.03, ..whole },
        Ellipse { b: 0.02, ..whole },
    );
    let major = whole.c + whole.a * whole.axes().0;
    let halves = vec![
        ProfileSegment::ellipse_arc(whole.c, major, upper.b, 0.0, PI),
        ProfileSegment::ellipse_arc(whole.c, major, lower.b, PI, 2.0 * PI),
    ];
    let cases: [(&str, Vec<ProfileSegment>, Support); 2] = [
        ("ellipse", vec![whole.segment()], Box::new(move |w| whole.support(w))),
        (
            "two half ellipses",
            halves,
            Box::new(move |w: DVec2| {
                if w.dot(whole.axes().1) >= 0.0 {
                    upper.support(w)
                } else {
                    lower.support(w)
                }
            }),
        ),
    ];
    for (name, segments, support) in cases {
        let start = support(up_in_cam(0.0));
        let sys = cam_rig(
            segments,
            |m| ContactGeometry::Plane { marker: m },
            face_down(),
            (start - sag, 0.0),
            linear(k, 0.0),
        );
        let result = run_study(&sys, &static_turn(0.002)).unwrap();
        let mut worst: f64 = 0.0;
        for frame in &result.frames {
            let expected = support(up_in_cam(frame.time)) - sag;
            worst = worst.max((frame.bodies[&BodyId(3)].position.y - expected).abs());
        }
        println!("{name}: worst {worst:.2e} m");
        assert!(worst < 1e-11, "{name}: worst {worst:e} m");
    }
}

/// A circle drawn as a closed rational quadratic spline (nine control
/// points, weights `√2/2` at the corners of its square): the eccentric
/// cam of the tests above, now a NURBS of four pieces. It drives a flat
/// face, an in-line roller and a knife edge through a full turn as the
/// circle does, to the same closed forms.
#[test]
fn a_nurbs_circle_cam_moves_its_followers_as_the_circle_does() {
    let nurbs_circle = |center: DVec2, r: f64| {
        let corners = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let points: Vec<DVec2> = corners.iter().map(|&(x, y)| center + r * DVec2::new(x, y)).collect();
        let h = 0.5_f64.sqrt();
        let spline = gcs::Spline {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0],
            weights: vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0],
        };
        ProfileSegment::spline(spline, &points)
    };
    // The flat face, harmonically.
    let (e, r, k) = (0.01, 0.05, 1.0e6);
    let c = (k * FOLLOWER).sqrt();
    let sys = cam_rig(
        vec![nurbs_circle(DVec2::new(e, 0.0), r)],
        |m| ContactGeometry::Plane { marker: m },
        face_down(),
        (r - FOLLOWER * G / k, e * RATE),
        linear(k, c),
    );
    let run = simulate(&sys, &one_turn(), &tight()).unwrap();
    let mut worst: f64 = 0.0;
    for frame in &run.frames {
        let s = (RATE * frame.time).sin();
        let expected = e * s + r - FOLLOWER * (G - e * RATE * RATE * s) / k;
        worst = worst.max((frame.state.body_pose(BodyId(3)).unwrap().0.y - expected).abs());
    }
    println!("NURBS circle, flat face: worst {worst:.2e} m");
    assert!(worst < 1e-8, "flat face: worst {worst:e} m");

    // The roller and the knife edge.
    let big_r = 0.04;
    let k = 1.0e8;
    let c = 2.0 * 0.3 * (k * FOLLOWER).sqrt();
    for (radius, follower) in [
        (0.01, (|m| ContactGeometry::Sphere { marker: m, radius: 0.01 }) as fn(MarkerId) -> ContactGeometry),
        (0.0, |m| ContactGeometry::Point { marker: m }),
    ] {
        let reach = big_r + radius;
        let lift = |t: f64| {
            let th = RATE * t;
            e * th.sin() + (reach * reach - e * e * th.cos() * th.cos()).sqrt()
        };
        let sys = cam_rig(
            vec![nurbs_circle(DVec2::new(e, 0.0), big_r)],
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
        println!("NURBS circle, radius {radius}: worst {worst:.2e} m");
        assert!(worst < 1e-7, "radius {radius}: worst {worst:e} m");
    }
}

/// A roller of radius `r` on an ellipse, and a knife edge on the ellipse's
/// offset `r` outward (a gcs offset curve), rest at the same height: where
/// the follower's line first comes within `r` of the ellipse, worked out
/// here from the foot point's condition, less the contact's sag
/// `mg/(k·cos²α)` with `α` its normal's angle to the vertical. A knife edge
/// on the ellipse itself is the case `r = 0`. A static study over a full
/// turn, every 4 ms.
#[test]
fn a_roller_on_an_ellipse_is_a_knife_edge_on_its_offset() {
    let k = 1.0e7;
    let ellipse = Ellipse {
        c: DVec2::new(0.003, 0.001),
        a: 0.04,
        b: 0.028,
        tilt: -0.4,
    };
    let r = 0.01;
    let cases: [(&str, f64, ProfileSegment, Follower); 3] = [
        (
            "roller on the ellipse",
            r,
            ellipse.segment(),
            |m| ContactGeometry::Sphere { marker: m, radius: 0.01 },
        ),
        (
            "knife edge on its offset",
            r,
            ProfileSegment::offset(ellipse.segment(), -r),
            |m| ContactGeometry::Point { marker: m },
        ),
        ("knife edge on the ellipse", 0.0, ellipse.segment(), |m| ContactGeometry::Point { marker: m }),
    ];
    for (name, reach, segment, follower) in cases {
        assert_eq!(segment.kind == gcs::EntityKind::Offset, name.contains("offset"));
        let expected = |t: f64| {
            let (y, cos) = ellipse.resting(up_in_cam(t), reach);
            y - FOLLOWER * G / (k * cos * cos)
        };
        let sys = cam_rig(vec![segment], follower, DQuat::IDENTITY, (expected(0.0), 0.0), linear(k, 0.0));
        let result = run_study(&sys, &static_turn(0.004)).unwrap();
        let mut worst: f64 = 0.0;
        for frame in &result.frames {
            worst = worst.max((frame.bodies[&BodyId(3)].position.y - expected(frame.time)).abs());
        }
        println!("{name}: worst {worst:.2e} m");
        assert!(worst < 1e-11, "{name}: worst {worst:e} m");
    }
}

/// gcs sketch curves come over whole: an ellipse, a spline and an offset of
/// it as `from_sketch` takes them are the segments built here, and a
/// system whose profile is a spline and its offset round-trips through
/// serde. Curves that cannot be a cam's outline are bad elements.
#[test]
fn curve_profiles_from_a_sketch_and_their_gates() {
    let mut sketch = gcs::Sketch::new();
    let e = sketch.add_ellipse((0.0, 0.0), (0.05, 0.0), 0.03);
    let points = [(0.0, 0.0), (0.02, 0.03), (0.05, 0.03), (0.07, 0.0)];
    let s = sketch.add_spline(3, &points);
    let o = sketch.add_offset_curve(s, 0.005);
    assert_eq!(
        ProfileSegment::from_sketch(&sketch, e),
        ProfileSegment::ellipse(DVec2::ZERO, DVec2::new(0.05, 0.0), 0.03)
    );
    let spline = ProfileSegment::from_sketch(&sketch, s);
    let control: Vec<DVec2> = points.iter().map(|&(x, y)| DVec2::new(x, y)).collect();
    assert_eq!(spline, ProfileSegment::spline(gcs::Spline::clamped(3, 4), &control));
    let offset = ProfileSegment::from_sketch(&sketch, o);
    assert_eq!(offset, ProfileSegment::offset(spline.clone(), 0.005));
    assert_eq!(offset.of.as_deref(), Some(&spline));

    // A spline closed by a line, as a cam: it serializes whole.
    let closing = ProfileSegment::line(DVec2::new(0.07, 0.0), DVec2::ZERO);
    let sys = cam_rig(
        vec![spline.clone(), closing.clone()],
        |m| ContactGeometry::Point { marker: m },
        DQuat::IDENTITY,
        (0.05, 0.0),
        linear(1e6, 0.0),
    );
    sys.validate().unwrap();
    let text = serde_json::to_string(&sys).unwrap();
    assert!(text.contains("\"knots\"") && text.contains("\"kind\":\"Spline\""), "{text}");
    let back: System = serde_json::from_str(&text).unwrap();
    assert_eq!(back, sys);

    let with = |segments: Vec<ProfileSegment>| {
        let mut bad = sys.clone();
        if let Some(ForceElement::Contact { first: ContactGeometry::Profile { segments: s, .. }, .. }) =
            bad.forces.get_mut(&ForceId(10))
        {
            *s = segments;
        }
        bad.validate().map_err(|e| e.code)
    };
    // Knots that do not fit: refused, not a panic.
    let mut short = spline.clone();
    short.spline.as_mut().unwrap().knots.pop();
    assert_eq!(with(vec![short, closing.clone()]), Err(codes::BAD_FORCE_ELEMENT));
    // A spline's knots on a line, an offset of an offset, an open spline
    // alone, a closed curve among others.
    let mut knotted = closing.clone();
    knotted.spline = spline.spline.clone();
    assert_eq!(with(vec![spline.clone(), knotted]), Err(codes::BAD_FORCE_ELEMENT));
    let twice = ProfileSegment {
        kind: gcs::EntityKind::Offset,
        params: vec![0.001, 0.0, 1.0],
        spline: None,
        of: Some(Box::new(offset.clone())),
    };
    assert_eq!(with(vec![twice]), Err(codes::BAD_FORCE_ELEMENT));
    assert_eq!(with(vec![spline.clone()]), Err(codes::BAD_FORCE_ELEMENT));
    let ellipse = ProfileSegment::ellipse(DVec2::ZERO, DVec2::new(0.05, 0.0), 0.03);
    assert_eq!(with(vec![ellipse.clone(), closing]), Err(codes::BAD_FORCE_ELEMENT));
    assert_eq!(
        with(vec![ProfileSegment::ellipse(DVec2::ZERO, DVec2::new(0.05, 0.0), 0.0)]),
        Err(codes::BAD_FORCE_ELEMENT)
    );
    assert_eq!(with(vec![ellipse]), Ok(()));
}



/// A stiff contact (1e10 N/m: a follower sags 0.5 nm) swept quasi-statically
/// over a turn of the eccentric cam, each solve seeded from the last pose:
/// a roller, a knife edge and a flat face, each starting exactly on the cam
/// (no sag yet, on the contact's kink). They rest at the closed forms of
/// the dynamic tests above, less the sag `mg/(k·cos²α)`, `α` the contact
/// normal's angle to the follower's line. Where the cam rises, the seed
/// starts deep in it; where it falls away, a hair clear of it.
#[test]
fn a_stiff_follower_is_swept_quasi_statically() {
    let (e, big_r, k) = (0.01, 0.04, 1.0e10);
    let weight = FOLLOWER * G;
    let cases: [(&str, Follower, DQuat, f64); 3] = [
        ("roller", |m| ContactGeometry::Sphere { marker: m, radius: 0.01 }, DQuat::IDENTITY, 0.01),
        ("knife edge", |m| ContactGeometry::Point { marker: m }, DQuat::IDENTITY, 0.0),
        ("flat face", |m| ContactGeometry::Plane { marker: m }, face_down(), 0.0),
    ];
    for (name, follower, face, radius) in cases {
        let reach = big_r + radius;
        // The follower's height on the cam turned by θ, and the cosine of
        // the contact normal to the vertical there.
        let rest = |t: f64| {
            let th = RATE * t;
            if name == "flat face" {
                (e * th.sin() + big_r, 1.0)
            } else {
                let y = e * th.sin() + (reach * reach - e * e * th.cos() * th.cos()).sqrt();
                (y, (y - e * th.sin()) / reach)
            }
        };
        let sys = cam_rig(
            vec![ProfileSegment::circle(DVec2::new(e, 0.0), big_r)],
            follower,
            face,
            (rest(0.0).0, 0.0),
            linear(k, 0.0),
        );
        let result = run_study(&sys, &static_turn(0.004)).unwrap();
        let mut worst: f64 = 0.0;
        for frame in &result.frames {
            let (y, cos) = rest(frame.time);
            let expected = y - weight / (k * cos * cos);
            worst = worst.max((frame.bodies[&BodyId(3)].position.y - expected).abs());
        }
        println!("stiff {name}: worst {worst:.2e} m");
        assert!(worst < 1e-12, "{name}: worst {worst:e} m");
    }
}

/// Knife edges on stiff curve cams (1e10 N/m), swept quasi-statically over
/// a turn: a centred ellipse, where the edge rests at
/// `1/√((w_x/a)² + (w_y/b)²)` along the cam-frame vertical `w`, and the
/// eccentric circle drawn as a rational NURBS, as the circle. Less the sag
/// `mg/(k·cos²α)` in both. Where such a cam falls away from the edge, the
/// solve settles onto it, then hands back to Newton: 0.8.0 stopped there.
#[test]
fn stiff_knife_edges_ride_curve_cams() {
    let k = 1.0e10;
    let sag = |cos: f64| FOLLOWER * G / (k * cos * cos);
    let (a, b) = (0.04, 0.028);
    let ellipse = |t: f64| {
        let w = up_in_cam(t);
        let y = 1.0 / ((w.x / a).powi(2) + (w.y / b).powi(2)).sqrt();
        let normal = DVec2::new(w.x * y / (a * a), w.y * y / (b * b)).normalize();
        y - sag(normal.dot(w))
    };
    let (e, r) = (0.01, 0.04);
    let circle = |t: f64| {
        let th = RATE * t;
        let y = e * th.sin() + (r * r - e * e * th.cos() * th.cos()).sqrt();
        y - sag((y - e * th.sin()) / r)
    };
    let h = 0.5_f64.sqrt();
    let corners = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0), (-1.0, -1.0), (0.0, -1.0), (1.0, -1.0), (1.0, 0.0)];
    let points: Vec<DVec2> = corners.iter().map(|&(x, y)| DVec2::new(e, 0.0) + r * DVec2::new(x, y)).collect();
    let spline = gcs::Spline {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0],
        weights: vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0],
    };
    let cases = [
        ("ellipse", ProfileSegment::ellipse(DVec2::ZERO, DVec2::new(a, 0.0), b), &ellipse as &dyn Fn(f64) -> f64),
        ("NURBS circle", ProfileSegment::spline(spline, &points), &circle),
    ];
    for (name, segment, expected) in cases {
        let sys = cam_rig(vec![segment], |m| ContactGeometry::Point { marker: m }, DQuat::IDENTITY, (expected(0.0), 0.0), linear(k, 0.0));
        let result = run_study(&sys, &static_turn(0.004)).unwrap();
        let worst = result
            .frames
            .iter()
            .map(|f| (f.bodies[&BodyId(3)].position.y - expected(f.time)).abs())
            .fold(0.0_f64, f64::max);
        println!("stiff knife edge on the {name}: worst {worst:.2e} m");
        assert!(worst < 1e-12, "{name}: worst {worst:e} m");
    }
}

/// A static solve lands on a thin cam rather than passing through it, on a
/// centred ellipse 28 mm high: a knife edge dropped from 70 mm above it
/// (the settling steps grow fourfold on the way down), and a knife edge and
/// a roller 2 mm above it, pressed down by a soft spring whose own rest is
/// 10 cm below the cam (Newton's first step aims there). Each rests on top
/// at `b + r − δ`, the contact carrying the weight and the spring:
/// `δ = (m·g + k_s·(b + r − y_s))/(k + k_s)`. 0.8.1 carried them all
/// through: the dropped edge with nothing under it (`dynamics_singular`),
/// the pressed ones to rest at the spring's own rest.
#[test]
fn a_static_solve_lands_on_a_thin_cam() {
    let b = 0.028;
    let (spring, free) = (1000.0, -0.1);
    let knife: Follower = |m| ContactGeometry::Point { marker: m };
    let roller: Follower = |m| ContactGeometry::Sphere { marker: m, radius: 0.01 };
    let cases: [(&str, Follower, f64, f64, f64); 5] = [
        ("dropped knife edge", knife, 0.0, 0.07, 1.0e7),
        ("dropped knife edge", knife, 0.0, 0.07, 1.0e10),
        ("pressed knife edge", knife, 0.0, 0.002, 1.0e7),
        ("pressed knife edge", knife, 0.0, 0.002, 1.0e10),
        ("pressed roller", roller, 0.01, 0.002, 1.0e7),
    ];
    for (name, follower, r, gap, k) in cases {
        let top = b + r;
        let ellipse = ProfileSegment::ellipse(DVec2::ZERO, DVec2::new(0.04, 0.0), b);
        let mut sys = cam_rig(vec![ellipse], follower, DQuat::IDENTITY, (top + gap, 0.0), linear(k, 0.0));
        let pressed = name.starts_with("pressed");
        let k_s = if pressed { spring } else { 0.0 };
        if pressed {
            sys.add_force(ForceElement::JointSpringDamper {
                id: ForceId(11),
                name: "spring".into(),
                joint: JointId(2),
                slot: DriverSlot::Translation,
                stiffness: spring,
                damping: 0.0,
                free_value: free,
                preload: 0.0,
            })
            .unwrap();
        }
        let rest = static_equilibrium(&sys, 0.0, None).unwrap();
        let y = rest.state.body_pose(BodyId(3)).unwrap().0.y;
        let expected = top - (FOLLOWER * G + k_s * (top - free)) / (k + k_s);
        println!("{name} at {k:e} N/m: {:.2e} m off", (y - expected).abs());
        assert!((y - expected).abs() < 1e-12, "{name} at {k:e}: {y} vs {expected}");
    }
}
