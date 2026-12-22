//! Tier A benchmarks of a cam profile against another
//! (`ContactGeometry::Profile` on both sides), against closed forms and
//! against the roller follower they must reproduce:
//! - a circle drawn as a profile rides a cam as the sphere roller of the
//!   same radius does: on an eccentric circle (its closed form) and on a
//!   tangent cam of arcs and lines (the sphere's static sweep), either
//!   geometry first, a marker turned over;
//! - a pin rests in a right-angled notch on both flanks, a square on a
//!   bench on its two lower corners, a square on its point on one, a pin in
//!   a round seat at its bottom;
//! - curves of gcs's: a NURBS pin on a NURBS circle, in the seat and on the
//!   bench, an ellipse on the bench by its support;
//! - a Geneva wheel indexed by a pin turns by the mechanism's kinematics
//!   and dwells between;
//! - the gates: two profiles validate and round-trip, tilted planes are a
//!   degenerate force.

mod common;

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use common::*;
use glam::{DQuat, DVec2, DVec3};
use multibody::*;

/// The follower's mass.
const FOLLOWER: f64 = 0.5;

fn linear(k: f64, c: f64) -> Impact {
    Impact {
        stiffness: k,
        exponent: 1.0,
        damping: c,
        damping_depth: 1.0e-9,
    }
}

fn profile(marker: u64, segments: Vec<ProfileSegment>) -> ContactGeometry {
    ContactGeometry::Profile {
        marker: MarkerId(marker),
        segments,
    }
}

/// The closed outline through `corners`, counter-clockwise.
fn polygon(corners: &[DVec2]) -> Vec<ProfileSegment> {
    let n = corners.len();
    (0..n)
        .map(|i| ProfileSegment::line(corners[i], corners[(i + 1) % n]))
        .collect()
}

/// The circle about `center` of radius `r` as a closed rational quadratic
/// spline (nine control points round its square, the corners weighted
/// `√2/2`): the circle exactly, through gcs's general curve code.
fn nurbs_circle(center: DVec2, r: f64) -> ProfileSegment {
    let corners = [
        (1, 0),
        (1, 1),
        (0, 1),
        (-1, 1),
        (-1, 0),
        (-1, -1),
        (0, -1),
        (1, -1),
        (1, 0),
    ];
    let points: Vec<DVec2> = corners
        .iter()
        .map(|&(x, y)| center + r * DVec2::new(x as f64, y as f64))
        .collect();
    let h = 0.5_f64.sqrt();
    let spline = gcs::Spline {
        degree: 2,
        knots: vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        weights: vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0],
    };
    ProfileSegment::spline(spline, &points)
}

/// A follower (body 3) on a prismatic along world Y through the origin,
/// at height `y`, carrying `mine` (its marker 5 at its origin, frame
/// `turned`); the ground's `theirs` on marker 4 at the origin (frame
/// `ground_turned`); gravity −Y; the follower's geometry first.
fn rig(
    (mine, turned): (Vec<ProfileSegment>, DQuat),
    (theirs, ground_turned): (Vec<ProfileSegment>, DQuat),
    y: f64,
    impact: Impact,
) -> System {
    let mut sys = System::new("rig");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    sys.add_body(part(
        3,
        FOLLOWER,
        DVec3::ZERO,
        DVec3::splat(0.001),
        DVec3::new(0.0, y, 0.0),
        DQuat::IDENTITY,
    ))
    .unwrap();
    let along_y = DQuat::from_rotation_x(-FRAC_PI_2);
    marker(&mut sys, 4, 1, DVec3::ZERO, ground_turned);
    marker(&mut sys, 5, 3, DVec3::ZERO, turned);
    marker(&mut sys, 6, 1, DVec3::ZERO, along_y);
    marker(&mut sys, 7, 3, DVec3::ZERO, along_y);
    joint(&mut sys, 2, JointKind::Prismatic, 6, 7);
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "pair".into(),
        first: profile(5, mine),
        second: profile(4, theirs),
        impact,
        friction: None,
    })
    .unwrap();
    sys
}

/// The follower's height at rest, and the contact loads carrying it.
fn at_rest(sys: &System) -> (f64, Vec<ContactLoad>) {
    let eq = static_equilibrium(sys, 0.0, None).unwrap();
    let y = eq.state.body_pose(BodyId(3)).unwrap().0.y;
    let loads = eq
        .contacts(sys)
        .unwrap()
        .into_iter()
        .filter(|l| l.normal_force > 0.0)
        .collect();
    (y, loads)
}

/// The cam turning rate (rad/s).
const RATE: f64 = 10.0;

/// A cam (body 2) driven about world Z at [`RATE`], its profile on marker
/// 4; a follower (body 3) on a prismatic along world Y at height `y0`,
/// carrying `follower` on marker 5 (frame `turned`); the follower first
/// unless `cam_first`.
fn cam_rig(
    cam: Vec<ProfileSegment>,
    follower: ContactGeometry,
    turned: DQuat,
    y0: f64,
    cam_first: bool,
) -> System {
    let mut sys = System::new("cam");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    sys.add_body(part(
        2,
        1.0,
        DVec3::ZERO,
        DVec3::splat(0.01),
        DVec3::ZERO,
        DQuat::IDENTITY,
    ))
    .unwrap();
    sys.add_body(part(
        3,
        FOLLOWER,
        DVec3::ZERO,
        DVec3::splat(0.001),
        DVec3::new(0.0, y0, 0.0),
        DQuat::IDENTITY,
    ))
    .unwrap();
    let along_y = DQuat::from_rotation_x(-FRAC_PI_2);
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 4, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 5, 3, DVec3::ZERO, turned);
    marker(&mut sys, 6, 1, DVec3::ZERO, along_y);
    marker(&mut sys, 7, 3, DVec3::ZERO, along_y);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Prismatic, 6, 7);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant {
            start: 0.0,
            rate: RATE,
        },
    });
    let cam = profile(4, cam);
    let (first, second) = if cam_first {
        (cam, follower)
    } else {
        (follower, cam)
    };
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "cam".into(),
        first,
        second,
        impact: linear(1.0e7, 0.0),
        friction: None,
    })
    .unwrap();
    sys
}

/// The follower's height through a quasi-static turn of the cam.
fn static_turn(sys: &System) -> Vec<(f64, f64)> {
    let study = Study {
        name: "turn".into(),
        analysis: Analysis::Static,
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 2.0 * PI / RATE,
            step: 0.004,
        },
        measures: Vec::new(),
        reactions: false,
    };
    run_study(sys, &study)
        .unwrap()
        .frames
        .iter()
        .map(|f| (f.time, f.bodies[&BodyId(3)].position.y))
        .collect()
}

/// A tangent cam: base circle `R_b` about the axis, nose circle `R_n` at
/// `d`, joined by their outer tangents.
fn tangent_cam() -> Vec<ProfileSegment> {
    let (rb, rn, d): (f64, f64, f64) = (0.04, 0.015, 0.05);
    let beta = ((rb - rn) / d).acos();
    let at = |c: DVec2, r: f64, a: f64| c + r * DVec2::new(a.cos(), a.sin());
    let nose = DVec2::new(d, 0.0);
    vec![
        ProfileSegment::arc(DVec2::ZERO, rb, beta, 2.0 * PI - beta),
        ProfileSegment::line(at(DVec2::ZERO, rb, -beta), at(nose, rn, -beta)),
        ProfileSegment::arc(nose, rn, -beta, beta),
        ProfileSegment::line(at(nose, rn, beta), at(DVec2::ZERO, rb, beta)),
    ]
}

/// A circle of radius `r` drawn as a profile rides an eccentric circle
/// cam (radius `R` about `(e, 0)`) at `y = e·sin θ + √((R + r − δ)² −
/// e²·cos²θ)`, the contact sinking `δ = mg/(k·n_y)` along its normal; and
/// a tangent cam exactly as the sphere roller of its radius does. The
/// roller first or the cam first, the roller's marker turned over (its
/// plane's normal against the cam's): the same heights.
#[test]
fn a_profile_roller_rides_a_cam_as_a_roller_does() {
    let (r, rc, e, k) = (0.01, 0.04, 0.01, 1.0e7);
    let roller = || profile(5, vec![ProfileSegment::circle(DVec2::ZERO, r)]);
    let eccentric = vec![ProfileSegment::circle(DVec2::new(e, 0.0), rc)];
    let start = ((rc + r).powi(2) - e * e).sqrt() - FOLLOWER * G / k;
    let sweep = static_turn(&cam_rig(eccentric, roller(), DQuat::IDENTITY, start, false));
    let mut worst: f64 = 0.0;
    for (t, y) in &sweep {
        let theta = RATE * t;
        let (s, c) = theta.sin_cos();
        let mut sink = 0.0;
        let mut expected = 0.0;
        for _ in 0..20 {
            let reach = rc + r - sink;
            expected = e * s + (reach * reach - e * e * c * c).sqrt();
            sink = FOLLOWER * G / (k * (expected - e * s) / reach);
        }
        worst = worst.max((y - expected).abs());
    }
    println!("profile roller on an eccentric: worst {worst:.2e} m");
    assert!(worst < 1e-12, "worst {worst:e} m");

    let start = 0.04 + r - FOLLOWER * G / k;
    let sphere = static_turn(&cam_rig(
        tangent_cam(),
        ContactGeometry::Sphere {
            marker: MarkerId(5),
            radius: r,
        },
        DQuat::IDENTITY,
        start,
        false,
    ));
    let over = DQuat::from_rotation_y(PI);
    for (label, turned, cam_first) in [
        ("roller first", DQuat::IDENTITY, false),
        ("cam first", DQuat::IDENTITY, true),
        ("turned over", over, false),
        ("turned over, cam first", over, true),
    ] {
        let sweep = static_turn(&cam_rig(tangent_cam(), roller(), turned, start, cam_first));
        let worst = sweep
            .iter()
            .zip(&sphere)
            .map(|(a, b)| (a.1 - b.1).abs())
            .fold(0.0, f64::max);
        println!(
            "profile roller on a tangent cam, {label}: worst {worst:.2e} m against the sphere"
        );
        assert!(worst < 1e-12, "{label}: worst {worst:e} m");
    }
}

/// A pin resting in a right-angled notch presses on both flanks: each
/// carries `mg/√2` along its normal, at the penetration `mg/(√2·k)`. The
/// notch's marker turned over (the notch is symmetric): the same.
#[test]
fn a_pin_rests_in_a_notch_on_both_flanks() {
    let (k, r) = (1.0e6, 0.2);
    let notch = polygon(&[
        DVec2::new(-1.0, -1.0),
        DVec2::new(1.0, -1.0),
        DVec2::new(1.0, 1.0),
        DVec2::new(0.0, 0.0),
        DVec2::new(-1.0, 1.0),
    ]);
    let pin = vec![ProfileSegment::circle(DVec2::ZERO, r)];
    for ground_turned in [DQuat::IDENTITY, DQuat::from_rotation_y(PI)] {
        let sys = rig(
            (pin.clone(), DQuat::IDENTITY),
            (notch.clone(), ground_turned),
            r * 2.0_f64.sqrt(),
            linear(k, 0.0),
        );
        let (y, loads) = at_rest(&sys);
        assert_eq!(loads.len(), 2, "{loads:?}");
        let each = FOLLOWER * G / 2.0_f64.sqrt();
        for load in &loads {
            close(load.normal_force, each, 1e-9, "flank load");
            close(load.depth, each / k, 1e-9, "flank penetration");
            close(load.normal.y, 1.0 / 2.0_f64.sqrt(), 1e-9, "flank normal");
        }
        close(
            loads[0].normal.x,
            -loads[1].normal.x,
            1e-12,
            "mirrored flanks",
        );
        close(y, (r - each / k) * 2.0_f64.sqrt(), 1e-12, "pin height");
    }
}

/// A square of side `s` resting flat on a bench carries its weight on its
/// two lower corners, half each, sunk `mg/(2k)`; stood on a corner (turned
/// 45°), on that corner alone, sunk `mg/k`.
#[test]
fn a_square_rests_on_its_corners() {
    let (k, s) = (1.0e6, 0.2);
    let bench = polygon(&[
        DVec2::new(-1.0, -1.0),
        DVec2::new(1.0, -1.0),
        DVec2::new(1.0, 0.0),
        DVec2::new(-1.0, 0.0),
    ]);
    let h = 0.5 * s;
    let square = polygon(&[
        DVec2::new(-h, -h),
        DVec2::new(h, -h),
        DVec2::new(h, h),
        DVec2::new(-h, h),
    ]);
    let w = FOLLOWER * G;
    let sys = rig(
        (square, DQuat::IDENTITY),
        (bench.clone(), DQuat::IDENTITY),
        h,
        linear(k, 0.0),
    );
    let (y, loads) = at_rest(&sys);
    assert_eq!(loads.len(), 2, "{loads:?}");
    for load in &loads {
        close(load.normal_force, 0.5 * w, 1e-9, "corner load");
        close(load.normal.y, 1.0, 1e-12, "corner normal");
    }
    close(y, h - 0.5 * w / k, 1e-12, "square height");

    let d = h * 2.0_f64.sqrt();
    let diamond = polygon(&[
        DVec2::new(0.0, -d),
        DVec2::new(d, 0.0),
        DVec2::new(0.0, d),
        DVec2::new(-d, 0.0),
    ]);
    let sys = rig(
        (diamond, DQuat::IDENTITY),
        (bench, DQuat::IDENTITY),
        d,
        linear(k, 0.0),
    );
    let (y, loads) = at_rest(&sys);
    assert_eq!(loads.len(), 1, "{loads:?}");
    close(loads[0].normal_force, w, 1e-9, "point load");
    close(y, d - w / k, 1e-12, "diamond height");
}

/// A bench with a round seat of radius `R` cut in its top about the
/// origin: the lower half circle, concave.
fn seat(radius: f64) -> Vec<ProfileSegment> {
    vec![
        ProfileSegment::line(DVec2::new(-1.0, -1.0), DVec2::new(1.0, -1.0)),
        ProfileSegment::line(DVec2::new(1.0, -1.0), DVec2::new(1.0, 0.0)),
        ProfileSegment::line(DVec2::new(1.0, 0.0), DVec2::new(radius, 0.0)),
        ProfileSegment::arc(DVec2::ZERO, radius, PI, 2.0 * PI),
        ProfileSegment::line(DVec2::new(-radius, 0.0), DVec2::new(-1.0, 0.0)),
        ProfileSegment::line(DVec2::new(-1.0, 0.0), DVec2::new(-1.0, -1.0)),
    ]
}

/// A pin of radius `r` in a round seat of radius `R` rests at its bottom,
/// its centre `R − r + mg/k` below the seat's: the pin inside the hollow.
#[test]
fn a_pin_settles_in_a_round_seat() {
    let (k, r, big) = (1.0e6, 0.1, 0.3);
    let pin = vec![ProfileSegment::circle(DVec2::ZERO, r)];
    let sys = rig(
        (pin, DQuat::IDENTITY),
        (seat(big), DQuat::IDENTITY),
        r - big,
        linear(k, 0.0),
    );
    let (y, loads) = at_rest(&sys);
    assert_eq!(loads.len(), 1, "{loads:?}");
    close(loads[0].normal_force, FOLLOWER * G, 1e-9, "seat load");
    close(y, -(big - r + FOLLOWER * G / k), 1e-12, "pin height");
}

/// gcs's curves on both sides: a NURBS pin on a NURBS circle sits with
/// its centre `R + r − mg/k` above the circle's (two curves); the NURBS pin
/// in the round seat and on the bench as the circle does (a curve against
/// an arc and a line); an ellipse turned 30° stands on the bench at its
/// support `√(a²·sin²φ + b²·cos²φ)` less `mg/k`.
#[test]
fn curves_press_by_their_closed_forms() {
    let (k, r, big) = (1.0e6, 0.1, 0.3);
    let w = FOLLOWER * G;
    let pin = || vec![nurbs_circle(DVec2::ZERO, r)];
    let below = vec![nurbs_circle(DVec2::new(0.0, -big - r - 0.5), big)];
    let sys = rig(
        (pin(), DQuat::IDENTITY),
        (below, DQuat::IDENTITY),
        -0.5,
        linear(k, 0.0),
    );
    let (y, loads) = at_rest(&sys);
    assert_eq!(loads.len(), 1, "{loads:?}");
    close(y, -0.5 - w / k, 1e-12, "NURBS pin on a NURBS circle");

    let sys = rig(
        (pin(), DQuat::IDENTITY),
        (seat(big), DQuat::IDENTITY),
        r - big,
        linear(k, 0.0),
    );
    let (y, loads) = at_rest(&sys);
    assert_eq!(loads.len(), 1, "{loads:?}");
    close(y, -(big - r + w / k), 1e-12, "NURBS pin in the seat");

    let bench = polygon(&[
        DVec2::new(-1.0, -1.0),
        DVec2::new(1.0, -1.0),
        DVec2::new(1.0, 0.0),
        DVec2::new(-1.0, 0.0),
    ]);
    let sys = rig(
        (pin(), DQuat::IDENTITY),
        (bench.clone(), DQuat::IDENTITY),
        r,
        linear(k, 0.0),
    );
    let (y, _) = at_rest(&sys);
    close(y, r - w / k, 1e-12, "NURBS pin on the bench");

    let (a, b, phi) = (0.2, 0.08, PI / 6.0);
    let major = DVec2::new(phi.cos(), phi.sin()) * a;
    let ellipse = vec![ProfileSegment::ellipse(DVec2::ZERO, major, b)];
    let support = (a * a * phi.sin().powi(2) + b * b * phi.cos().powi(2)).sqrt();
    let sys = rig(
        (ellipse, DQuat::IDENTITY),
        (bench, DQuat::IDENTITY),
        support,
        linear(k, 0.0),
    );
    let (y, loads) = at_rest(&sys);
    assert_eq!(loads.len(), 1, "{loads:?}");
    close(y, support - w / k, 1e-12, "ellipse on the bench");
}

/// A Geneva wheel of four slots, indexed by a pin on a crank of radius
/// `a` driven at `ω`, centres `C = a·√2` apart: while the pin is in a
/// slot (`|α| ≤ π/4`), the wheel turns with the pin's bearing from its
/// centre, `β = −π/4 − atan2(a·sin α, C − a·cos α)`, a quarter turn back
/// over a quarter of the crank's.
/// - The pin's slot is wider than the pin by 1 µm and the contact sinks
///   under the wheel's inertia: the angle agrees to those over the arm
///   (observed 6.2e-5 rad, against 0 before and a quarter turn after).
/// - This wheel has no locking disc, so it leaves the pin at the speed the
///   clearance and the compliance leave it (observed 0.2 % of its peak)
///   and coasts on.
#[test]
fn a_geneva_wheel_indexes_by_its_kinematics() {
    let (a, pin, omega) = (0.05, 0.005, 2.0 * PI);
    let centres = a * 2.0_f64.sqrt();
    let sys = geneva(a, pin, 1.0e-6, omega);
    let settings = HhtSettings {
        error_tol: Some(1e-9),
        ..HhtSettings::default()
    };
    let start = -FRAC_PI_4 - 0.2;
    // Up to the pin's exit at α = π/4.
    let exit = (FRAC_PI_2 + 0.2) / omega;
    let sim = simulate(&sys, &grid(exit, exit / 150.0), &settings).unwrap();
    let rate = |f: &DynamicFrame| f.velocity[&BodyId(3)].angular.z;
    let mut worst: f64 = 0.0;
    for f in &sim.frames {
        let alpha = (start + omega * f.time).min(FRAC_PI_4);
        let expected = if alpha < -FRAC_PI_4 {
            0.0
        } else {
            -FRAC_PI_4 - (a * alpha.sin()).atan2(centres - a * alpha.cos())
        };
        worst = worst.max((f.state.joint_angle(JointId(2)).unwrap() - expected).abs());
    }
    let peak = sim.frames.iter().map(|f| rate(f).abs()).fold(0.0, f64::max);
    let last = sim.frames.last().unwrap();
    println!(
        "Geneva: worst {worst:.2e} rad, peak {peak:.2} rad/s, left at {:.1e} rad/s ({} steps)",
        rate(last),
        sim.stats.steps
    );
    assert!(worst < 2e-4, "worst {worst:e} rad");
    // The crank's quarter turn: the wheel's peak is (√2 + 1)·ω.
    close(peak, (2.0_f64.sqrt() + 1.0) * omega, 1e-3, "peak rate");
    assert!(rate(last).abs() < 1e-2 * peak, "left at {}", rate(last));
}

/// The Geneva rig: the crank (body 2) about `(−C, 0)` driven from
/// `α = −π/4 − 0.2` at `ω`, its pin a circle at `(a, 0)` on it; the wheel
/// (body 3) free about the origin, slots at 45° + k·90°, `clearance`
/// wider than the pin, its rim of radius `a` between them.
fn geneva(a: f64, pin: f64, clearance: f64, omega: f64) -> System {
    let centres = a * 2.0_f64.sqrt();
    let mut sys = System::new("Geneva");
    sys.add_body(ground()).unwrap();
    let start = -FRAC_PI_4 - 0.2;
    sys.add_body(part(
        2,
        1.0,
        DVec3::ZERO,
        DVec3::splat(0.01),
        DVec3::new(-centres, 0.0, 0.0),
        DQuat::from_rotation_z(start),
    ))
    .unwrap();
    sys.add_body(part(
        3,
        0.2,
        DVec3::ZERO,
        DVec3::new(1e-4, 1e-4, 1e-4),
        DVec3::ZERO,
        DQuat::IDENTITY,
    ))
    .unwrap();
    marker(
        &mut sys,
        1,
        1,
        DVec3::new(-centres, 0.0, 0.0),
        DQuat::IDENTITY,
    );
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 4, 3, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant { start, rate: omega },
    });
    let (k, inertia_at_pin) = (1.0e6, 1e-4 / (0.03 * 0.03));
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "pin in slot".into(),
        first: profile(2, vec![ProfileSegment::circle(DVec2::new(a, 0.0), pin)]),
        second: profile(4, geneva_wheel(a, pin + 0.5 * clearance, 0.012)),
        impact: linear(k, 2.0 * 0.2 * (k * inertia_at_pin).sqrt()),
        friction: None,
    })
    .unwrap();
    sys
}

/// A four-slot Geneva wheel of radius `rim` about the origin: slots of
/// half-width `half` along 45° + k·90°, down to radius `bottom`, the rim's
/// arcs between them; counter-clockwise.
fn geneva_wheel(rim: f64, half: f64, bottom: f64) -> Vec<ProfileSegment> {
    let mut out = Vec::new();
    let reach = (rim * rim - half * half).sqrt();
    let edge = (half / rim).asin();
    for k in 0..4 {
        let theta = FRAC_PI_4 + k as f64 * FRAC_PI_2;
        let u = DVec2::new(theta.cos(), theta.sin());
        let v = DVec2::new(-u.y, u.x);
        let (p1, p2, p3, p4) = (
            reach * u - half * v,
            bottom * u - half * v,
            bottom * u + half * v,
            reach * u + half * v,
        );
        out.push(ProfileSegment::line(p1, p2));
        out.push(ProfileSegment::line(p2, p3));
        out.push(ProfileSegment::line(p3, p4));
        out.push(ProfileSegment::arc(
            DVec2::ZERO,
            rim,
            theta + edge,
            theta + FRAC_PI_2 - edge,
        ));
    }
    out
}

/// Two profiles validate and round-trip; profiles whose planes are not
/// parallel are a degenerate force when they are evaluated.
#[test]
fn profile_pairs_gate_and_round_trip() {
    let pin = vec![ProfileSegment::circle(DVec2::ZERO, 0.1)];
    let bench = polygon(&[
        DVec2::new(-1.0, -1.0),
        DVec2::new(1.0, -1.0),
        DVec2::new(1.0, 0.0),
        DVec2::new(-1.0, 0.0),
    ]);
    let sys = rig(
        (pin.clone(), DQuat::IDENTITY),
        (bench.clone(), DQuat::IDENTITY),
        0.1,
        linear(1e6, 0.0),
    );
    assert!(sys.validate().is_ok());
    let text = serde_json::to_string(&sys).unwrap();
    assert_eq!(serde_json::from_str::<System>(&text).unwrap(), sys);
    let tilted = rig(
        (pin, DQuat::from_rotation_x(FRAC_PI_2)),
        (bench, DQuat::IDENTITY),
        0.1,
        linear(1e6, 0.0),
    );
    let err = static_equilibrium(&tilted, 0.0, None).unwrap_err();
    assert_eq!(err.code, codes::DEGENERATE_FORCE, "{err:?}");
    assert!(err.detail.contains("parallel"), "{err:?}");
}
