//! Tier A benchmarks of contact and impact (M5-2): closed forms for the
//! penalty contact — the Hertzian impact's peak penetration, an elastic
//! impact's restitution, energy and impulse, the linear spring contact's
//! duration, resting penetration under gravity (also landing on a thin
//! plate from far above), box and capsule contact sets, sliding Coulomb
//! friction, and the data gates.

mod common;

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

/// A frictionless Hertzian contact (`e = 3/2`, no damping) of stiffness
/// `k`: conservative, so the closed forms are exact.
fn hertz(k: f64) -> Impact {
    Impact {
        stiffness: k,
        exponent: 1.5,
        damping: 0.0,
        damping_depth: 1.0e-4,
    }
}

fn contact(
    id: u64,
    first: ContactGeometry,
    second: ContactGeometry,
    impact: Impact,
    friction: Option<ContactFriction>,
) -> ForceElement {
    ForceElement::Contact {
        id: ForceId(id),
        name: format!("contact{id}"),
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

/// A ground plane (marker 1 on the ground, the world XY plane, `+Z` out)
/// and one free body of mass [`M`] whose marker 2 sits at its origin.
fn on_the_ground(gravity: bool, at: DVec3, rotation: DQuat, inertia: DVec3) -> System {
    let mut sys = System::new("contact");
    if gravity {
        sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    }
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, M, DVec3::ZERO, inertia, at, rotation))
        .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    sys
}

fn plane() -> ContactGeometry {
    ContactGeometry::Plane { marker: MarkerId(1) }
}

fn sphere(marker: u64, radius: f64) -> ContactGeometry {
    ContactGeometry::Sphere {
        marker: MarkerId(marker),
        radius,
    }
}

/// A free sphere of radius `r` whose centre starts exactly `r` above the
/// plane, moving down at `speed`, with no gravity: a pure impact.
fn impact_rig(r: f64, speed: f64, impact: Impact) -> System {
    let mut sys = on_the_ground(false, DVec3::new(0.0, 0.0, r), DQuat::IDENTITY, DVec3::splat(0.01));
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(0.0, 0.0, -speed);
    sys.add_force(contact(10, sphere(2, r), plane(), impact, None))
        .unwrap();
    sys
}

/// A Hertzian impact is conservative: the peak penetration is where the
/// kinetic energy has all gone into the penalty's potential,
/// `½mv² = k·δ^(e+1)/(e+1)`, the sphere leaves at the speed it arrived
/// with, and the impulse is `2mv`.
#[test]
fn hertzian_impact_has_its_closed_form_peak_and_restitution() {
    let (k, e, v0, r) = (1.0e7, 1.5, 1.0, 0.05);
    let settings = HhtSettings {
        error_tol: Some(1.0e-10),
        ..HhtSettings::default()
    };
    let sys = impact_rig(r, v0, hertz(k));
    // The output step is also the impulse quadrature's.
    let h = 1.0e-5;
    let times = grid(0.012, h);
    let run = simulate(&sys, &times, &settings).unwrap();

    let expected_peak = ((e + 1.0) * M * v0 * v0 / (2.0 * k)).powf(1.0 / (e + 1.0));
    let mut peak = 0.0_f64;
    let mut impulse = 0.0;
    let mut first = None;
    let mut last = None;
    for (step, frame) in run.frames.iter().enumerate() {
        let loads = frame.contacts(&sys).unwrap();
        assert_eq!(loads.len(), 1, "a sphere on a plane touches at one point");
        let load = loads[0];
        peak = peak.max(load.depth);
        impulse += load.normal_force * h;
        if load.normal_force > 0.0 {
            first.get_or_insert(step);
            last = Some(step);
        }
        // The contact never pulls, and the normal always points up.
        assert!(load.normal_force >= 0.0);
        close_v(load.normal, DVec3::Z, 1.0e-12, "contact normal");
        if load.depth <= 0.0 {
            assert_eq!(load.normal_force, 0.0, "no force without penetration");
        }
    }
    close(peak, expected_peak, 2.0e-4, "peak penetration");
    close(impulse, 2.0 * M * v0, 2.0e-3, "normal impulse");

    // Restitution 1: it leaves as fast as it came, and the energy (with
    // the penalty's stored deformation) never moves.
    let rebound = run.frames.last().unwrap().velocity[&BodyId(2)].linear.z;
    close(rebound, v0, 1.0e-5, "rebound speed");
    let e0 = energy(&sys, &run.frames[0].state, &run.frames[0].velocity)
        .unwrap()
        .total();
    for frame in &run.frames {
        let total = energy(&sys, &frame.state, &frame.velocity).unwrap().total();
        close(total, e0, 1.0e-5, "energy through the impact");
    }
    assert!(first.unwrap() > 0 && last.unwrap() < run.frames.len() - 1);
}

/// A linear penalty (`e = 1`) is a spring: the contact lasts exactly half
/// its period, `π·√(m/k)`, whatever the impact speed.
#[test]
fn a_linear_contact_lasts_half_a_spring_period() {
    let (k, r, v0) = (1.0e6, 0.05, 2.0);
    let impact = Impact {
        stiffness: k,
        exponent: 1.0,
        damping: 0.0,
        damping_depth: 1.0e-4,
    };
    let h = 1.0e-5;
    let settings = HhtSettings {
        error_tol: Some(1.0e-11),
        ..HhtSettings::default()
    };
    let sys = impact_rig(r, v0, impact);
    let run = simulate(&sys, &grid(0.008, h), &settings).unwrap();
    let touching: Vec<f64> = run
        .frames
        .iter()
        .filter(|f| f.contacts(&sys).unwrap()[0].normal_force > 0.0)
        .map(|f| f.time)
        .collect();
    let duration = touching.last().unwrap() - touching.first().unwrap();
    let expected = std::f64::consts::PI * (M / k).sqrt();
    close(duration, expected, 1.0e-2, "contact duration");
    // The peak penetration of a linear spring is v·√(m/k).
    let peak = run
        .frames
        .iter()
        .map(|f| f.contacts(&sys).unwrap()[0].depth)
        .fold(0.0_f64, f64::max);
    close(peak, v0 * (M / k).sqrt(), 1.0e-4, "peak penetration");
}

/// Damping takes energy out of an impact: the rebound speed falls as the
/// damping rises, and the force stays continuous at first touch (no
/// impulsive jump at `d = 0`).
#[test]
fn damping_sets_the_restitution() {
    let (k, r, v0) = (1.0e7, 0.05, 1.0);
    let settings = HhtSettings {
        error_tol: Some(1.0e-10),
        ..HhtSettings::default()
    };
    let mut previous = f64::INFINITY;
    for damping in [0.0, 100.0, 500.0, 2000.0] {
        let impact = Impact {
            damping,
            ..hertz(k)
        };
        let sys = impact_rig(r, v0, impact);
        let run = simulate(&sys, &grid(0.012, 1.0e-4), &settings).unwrap();
        let rebound = run.frames.last().unwrap().velocity[&BodyId(2)].linear.z;
        assert!(
            rebound > 0.0 && rebound <= v0 + 1.0e-6,
            "damping {damping}: rebound {rebound}"
        );
        assert!(
            rebound < previous,
            "damping {damping} should rebound slower than {previous}: {rebound}"
        );
        previous = rebound;
    }
}

/// A sphere resting on a plane settles where the penalty carries its
/// weight: `k·δᵉ = m·g`, and static equilibrium finds it.
#[test]
fn a_resting_sphere_penetrates_by_its_weight() {
    let (k, e, r) = (1.0e6, 1.5, 0.05);
    let mut sys = on_the_ground(
        true,
        DVec3::new(0.0, 0.0, r),
        DQuat::IDENTITY,
        DVec3::splat(0.01),
    );
    sys.add_force(contact(10, sphere(2, r), plane(), hertz(k), None))
        .unwrap();
    let rest = static_equilibrium(&sys, 0.0, None).unwrap();
    let expected = (M * G / k).powf(1.0 / e);
    let height = rest.state.body_pose(BodyId(2)).unwrap().0.z;
    close(r - height, expected, 1.0e-6, "resting penetration");
    // And the report at that pose carries exactly the weight.
    let held = loads_at(&sys, &rest.state);
    close(held[0].normal_force, M * G, 1.0e-6, "the contact holds the weight");
    close(held[0].depth, expected, 1.0e-6, "reported penetration");
}

/// The contact loads at a given pose, at rest.
/// A static solve that starts with the sphere clear of the plane: nothing
/// resists its weight until it touches, so Newton's stiffness is singular
/// there. The solve settles onto the contact instead and rests at the
/// same `(mg/k)^(1/e)`, from a millimetre above and from half a metre.
/// A sphere with no plane under it still has nothing to rest on.
#[test]
fn a_static_solve_settles_onto_a_contact_from_above() {
    let (r, k, e) = (0.05, 1.0e7, 1.5);
    let expected = (M * G / k).powf(1.0 / e);
    for gap in [1.0e-3, 0.5] {
        let mut sys = on_the_ground(true, DVec3::new(0.0, 0.0, r + gap), DQuat::IDENTITY, DVec3::splat(0.01));
        sys.add_force(contact(10, sphere(2, r), plane(), hertz(k), None))
            .unwrap();
        let rest = static_equilibrium(&sys, 0.0, None).unwrap();
        let height = rest.state.body_pose(BodyId(2)).unwrap().0.z;
        close(r - height, expected, 1.0e-9, &format!("settled from {gap} m"));
    }
    let falling = on_the_ground(true, DVec3::new(0.0, 0.0, r), DQuat::IDENTITY, DVec3::splat(0.01));
    let err = static_equilibrium(&falling, 0.0, None).unwrap_err();
    assert_eq!(err.code, codes::DYNAMICS_SINGULAR, "{err}");
}

fn loads_at(sys: &System, state: &KinematicState) -> Vec<ContactLoad> {
    let at_rest = std::collections::BTreeMap::new();
    let frame = forward_dynamics(sys, 0.0, state, &at_rest).unwrap();
    frame.contacts(sys).unwrap()
}

/// Two spheres meeting head-on with a conservative penalty: momentum is
/// exactly conserved, the relative velocity reverses (restitution 1), and
/// the energy does not move.
#[test]
fn two_spheres_bounce_elastically() {
    let (k, r) = (1.0e7, 0.05);
    let (m1, m2) = (2.0, 3.0);
    let mut sys = System::new("spheres");
    let mut a = part(
        1,
        m1,
        DVec3::ZERO,
        DVec3::splat(0.01),
        DVec3::new(-r, 0.0, 0.0),
        DQuat::IDENTITY,
    );
    a.velocity = DVec3::new(1.5, 0.0, 0.0);
    let mut b = part(
        2,
        m2,
        DVec3::ZERO,
        DVec3::splat(0.01),
        DVec3::new(r, 0.0, 0.0),
        DQuat::IDENTITY,
    );
    b.velocity = DVec3::new(-0.5, 0.0, 0.0);
    sys.add_body(a).unwrap();
    sys.add_body(b).unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    sys.add_force(contact(10, sphere(1, r), sphere(2, r), hertz(k), None))
        .unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-10),
        ..HhtSettings::default()
    };
    let run = simulate(&sys, &grid(0.02, 1.0e-4), &settings).unwrap();
    let first = &run.frames[0];
    let last = run.frames.last().unwrap();
    let p = |f: &DynamicFrame| m1 * f.velocity[&BodyId(1)].linear + m2 * f.velocity[&BodyId(2)].linear;
    close_v(p(last), p(first), 1.0e-8, "linear momentum");
    let relative = |f: &DynamicFrame| {
        (f.velocity[&BodyId(2)].linear - f.velocity[&BodyId(1)].linear).x
    };
    close(relative(last), -relative(first), 1.0e-5, "restitution 1");
    let total = |f: &DynamicFrame| energy(&sys, &f.state, &f.velocity).unwrap().total();
    close(total(last), total(first), 1.0e-5, "energy");
    // The normal points from the second sphere to the first: `−X` here.
    let hit = run
        .frames
        .iter()
        .find(|f| f.contacts(&sys).unwrap()[0].normal_force > 0.0)
        .unwrap();
    close_v(
        hit.contacts(&sys).unwrap()[0].normal,
        -DVec3::X,
        1.0e-12,
        "normal from the second toward the first",
    );
}

/// A box on a plane rests on its four lower corners — each carrying a
/// quarter of the weight at the penetration that quarter produces — and
/// reports its upper four as separated.
#[test]
fn a_box_rests_on_its_lower_corners() {
    let (k, e) = (1.0e6, 1.5);
    let half = DVec3::new(0.1, 0.08, 0.05);
    let mut sys = on_the_ground(
        true,
        DVec3::new(0.0, 0.0, half.z),
        DQuat::IDENTITY,
        DVec3::new(0.01, 0.01, 0.01),
    );
    sys.add_force(contact(
        10,
        ContactGeometry::Box {
            marker: MarkerId(2),
            half_extents: half,
        },
        plane(),
        hertz(k),
        None,
    ))
    .unwrap();
    let rest = static_equilibrium(&sys, 0.0, None).unwrap();
    let loads = loads_at(&sys, &rest.state);
    assert_eq!(loads.len(), 8, "a box offers its eight corners");
    let (touching, apart): (Vec<&ContactLoad>, Vec<&ContactLoad>) =
        loads.iter().partition(|l| l.depth > 0.0);
    assert_eq!(touching.len(), 4, "it rests on four of them");
    let expected = (M * G / (4.0 * k)).powf(1.0 / e);
    for load in &touching {
        close(load.depth, expected, 1.0e-6, "corner penetration");
        close(load.normal_force, M * G / 4.0, 1.0e-6, "corner load");
        close_v(load.normal, DVec3::Z, 1.0e-12, "corner normal");
    }
    for load in &apart {
        assert_eq!(load.normal_force, 0.0, "a separated corner carries nothing");
    }
    close(
        touching.iter().map(|l| l.normal_force).sum::<f64>(),
        M * G,
        1.0e-6,
        "the corners carry the weight",
    );
}

/// A box sliding on a plane with contact friction slows at `μ·g` — the
/// Coulomb deceleration, with the normal load its own contacts give. The
/// friction acts at the corners, below the centre of mass, so the box
/// rocks until the contact damping settles it; the closed form is the
/// steady state.
#[test]
fn a_sliding_box_slows_at_the_coulomb_rate() {
    let (k, mu) = (1.0e6, 0.25);
    let impact = Impact {
        damping: 3000.0,
        damping_depth: 1.0e-5,
        ..hertz(k)
    };
    let half = DVec3::new(0.1, 0.08, 0.05);
    let depth = (M * G / (4.0 * k)).powf(1.0 / 1.5);
    let mut sys = on_the_ground(
        true,
        DVec3::new(0.0, 0.0, half.z - depth),
        DQuat::IDENTITY,
        DVec3::new(0.01, 0.01, 0.01),
    );
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    sys.add_force(contact(
        10,
        ContactGeometry::Box {
            marker: MarkerId(2),
            half_extents: half,
        },
        plane(),
        impact,
        rubbing(mu),
    ))
    .unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-9),
        ..HhtSettings::default()
    };
    let run = simulate(&sys, &grid(0.1, 0.005), &settings).unwrap();
    for frame in run.frames.iter().filter(|f| f.time >= 0.04) {
        let a = frame.acceleration[&BodyId(2)].linear.x;
        close(a, -mu * G, 2.0e-3, "sliding deceleration");
    }
    let v = run.frames.last().unwrap().velocity[&BodyId(2)].linear.x;
    close(v, 1.0 - mu * G * 0.1, 5.0e-3, "speed after 0.1 s");
    // The friction opposes the slip and the normal load is still the weight.
    let loads = run.frames.last().unwrap().contacts(&sys).unwrap();
    let friction: DVec3 = loads.iter().map(|l| l.friction_force).sum();
    let normal: f64 = loads.iter().map(|l| l.normal_force).sum();
    close(normal, M * G, 5.0e-3, "normal load");
    close(friction.x, -mu * M * G, 5.0e-3, "friction force");
    // Sliding without turning, the contact puts no net torque on the box
    // about its centre (its marker): the front corners carry more of the
    // weight, which balances the friction's moment.
    let torque: DVec3 = loads.iter().map(|l| l.torque).sum();
    close_v(torque, DVec3::ZERO, 5.0e-3, "torque about the centre");
    let front: f64 = loads.iter().filter(|l| l.point.x > 0.0).map(|l| l.normal_force).sum();
    assert!(front > 0.5 * normal, "the front corners carry more: {front}");
}

/// A ball launched along the ground without spin slides until friction has
/// spun it up to rolling. The penalty's contact point is the middle of the
/// overlap, so the ball rolls on the radius `ρ = r − δ/2` (`δ = m·g/k` its
/// resting penetration): it rolls on at `v₀/(1 + I/(m·ρ²))` — `5/7·v₀` for
/// a rigid ball — after sliding for `(v₀ − v)/(μ·g)` at the Coulomb rate.
/// (MuJoCo's contact rolls on the full radius: Tier C's `rolling_sphere`.)
#[test]
fn a_sliding_ball_spins_up_to_rolling() {
    let (r, k, mu, v0) = (0.05, 1.0e5, 0.3, 1.0);
    let inertia = 0.4 * M * r * r;
    let delta = M * G / k;
    let mut sys = on_the_ground(
        true,
        DVec3::new(0.0, 0.0, r - delta),
        DQuat::IDENTITY,
        DVec3::splat(inertia),
    );
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(v0, 0.0, 0.0);
    let impact = Impact {
        stiffness: k,
        exponent: 1.0,
        // Half the critical damping of the ball on its contact spring.
        damping: (k * M).sqrt(),
        damping_depth: 1.0e-5,
    };
    sys.add_force(contact(10, sphere(2, r), plane(), impact, rubbing(mu)))
        .unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-9),
        ..HhtSettings::default()
    };
    let end = 0.3;
    let run = simulate(&sys, &grid(end, 0.01), &settings).unwrap();

    let rho = r - 0.5 * delta;
    let rolling = v0 / (1.0 + inertia / (M * rho * rho));
    let slide = (v0 - rolling) / (mu * G);
    let last = run.frames.last().unwrap();
    let twist = last.velocity[&BodyId(2)];
    close(twist.linear.x, rolling, 1.0e-6, "rolling speed");
    close(twist.angular.y * rho, rolling, 1.0e-6, "no slip at the contact point");
    let distance = v0 * slide - 0.5 * mu * G * slide * slide + rolling * (end - slide);
    close(
        last.state.body_pose(BodyId(2)).unwrap().0.x,
        distance,
        1.0e-5,
        "distance covered",
    );
}

/// Rolling resistance: a ball rolling on the ground feels the couple
/// `e·N` against its rolling and decelerates, still rolling, at
/// `e·g / (ρ·(1 + I/(m·ρ²)))` (`ρ = r − δ/2` its rolling radius, as above);
/// the reported couple is `e·m·g`.
#[test]
fn rolling_resistance_brakes_a_rolling_ball() {
    let (r, k, lever, v0) = (0.05, 1.0e5, 2.0e-3, 1.0);
    let inertia = 0.4 * M * r * r;
    let delta = M * G / k;
    let rho = r - 0.5 * delta;
    let mut sys = on_the_ground(
        true,
        DVec3::new(0.0, 0.0, r - delta),
        DQuat::IDENTITY,
        DVec3::splat(inertia),
    );
    let ball = sys.bodies.get_mut(&BodyId(2)).unwrap();
    ball.velocity = DVec3::new(v0, 0.0, 0.0);
    ball.angular_velocity = DVec3::new(0.0, v0 / rho, 0.0);
    let impact = Impact {
        stiffness: k,
        exponent: 1.0,
        damping: (k * M).sqrt(),
        damping_depth: 1.0e-5,
    };
    let friction = ContactFriction {
        rolling: Some(FrictionCouple {
            lever,
            transition: 1.0e-2,
        }),
        ..rubbing(0.5).unwrap()
    };
    sys.add_force(contact(10, sphere(2, r), plane(), impact, Some(friction)))
        .unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-9),
        ..HhtSettings::default()
    };
    let end = 0.5;
    let run = simulate(&sys, &grid(end, 0.05), &settings).unwrap();

    let a = lever * G / (rho * (1.0 + inertia / (M * rho * rho)));
    let last = run.frames.last().unwrap();
    close(last.velocity[&BodyId(2)].linear.x, v0 - a * end, 1.0e-5, "speed");
    close(
        last.state.body_pose(BodyId(2)).unwrap().0.x,
        v0 * end - 0.5 * a * end * end,
        1.0e-5,
        "distance",
    );
    let couple = last.contacts(&sys).unwrap()[0].rolling_torque;
    close(couple.y, -lever * M * G, 1.0e-6, "rolling-resistance couple");
}

/// Spin friction: a ball spinning about the vertical on the ground (its
/// contact point on the axis, so nothing slides or rolls) feels the couple
/// `e·N` against the spin, and its spin falls linearly at `e·m·g/I`.
#[test]
fn spin_friction_brakes_a_spinning_ball() {
    let (r, k, lever, w0) = (0.05, 1.0e5, 2.0e-3, 20.0);
    let inertia = 0.4 * M * r * r;
    let delta = M * G / k;
    let mut sys = on_the_ground(
        true,
        DVec3::new(0.0, 0.0, r - delta),
        DQuat::IDENTITY,
        DVec3::splat(inertia),
    );
    sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::new(0.0, 0.0, w0);
    let impact = Impact {
        stiffness: k,
        exponent: 1.0,
        damping: (k * M).sqrt(),
        damping_depth: 1.0e-5,
    };
    let friction = ContactFriction {
        spin: Some(FrictionCouple {
            lever,
            transition: 1.0e-2,
        }),
        ..rubbing(0.5).unwrap()
    };
    sys.add_force(contact(10, sphere(2, r), plane(), impact, Some(friction)))
        .unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-9),
        ..HhtSettings::default()
    };
    let end = 0.5;
    let run = simulate(&sys, &grid(end, 0.05), &settings).unwrap();
    let last = run.frames.last().unwrap();
    let rate = lever * M * G / inertia;
    let w = last.velocity[&BodyId(2)].angular;
    close(w.z, w0 - rate * end, 1.0e-6, "spin");
    close(w.x.hypot(w.y), 0.0, 1.0e-9, "no rolling");
    let load = last.contacts(&sys).unwrap()[0];
    close_v(load.spin_torque, DVec3::new(0.0, 0.0, -lever * M * G), 1.0e-6, "spin couple");
    assert_eq!(load.rolling_torque, DVec3::ZERO);
}

/// A fixed box on the ground (marker 3 at its centre, `half` its half
/// extents) and the free body 2 of [`on_the_ground`].
fn by_a_box(gravity: bool, at: DVec3, center: DVec3, half: DVec3) -> (System, ContactGeometry) {
    let mut sys = on_the_ground(gravity, at, DQuat::IDENTITY, DVec3::splat(0.01));
    marker(&mut sys, 3, 1, center, DQuat::IDENTITY);
    let block = ContactGeometry::Box {
        marker: MarkerId(3),
        half_extents: half,
    };
    (sys, block)
}

/// A ball resting on a box's top face carries its weight there, at the
/// penetration `m·g/k`, pushed straight up.
#[test]
fn a_ball_rests_on_a_box() {
    let (r, k) = (0.05, 1.0e6);
    let half = DVec3::new(0.2, 0.2, 0.1);
    let top = 0.2;
    let depth = M * G / k;
    let (mut sys, block) = by_a_box(
        true,
        DVec3::new(0.03, -0.05, top + r - depth),
        DVec3::new(0.0, 0.0, top - half.z),
        half,
    );
    let impact = Impact {
        stiffness: k,
        exponent: 1.0,
        damping: 100.0,
        damping_depth: 1.0e-5,
    };
    sys.add_force(contact(10, sphere(2, r), block, impact, None))
        .unwrap();
    let rest = static_equilibrium(&sys, 0.0, None).unwrap();
    let loads = rest.contacts(&sys).unwrap();
    assert_eq!(loads.len(), 1, "a sphere touches a box at one point");
    close(loads[0].normal_force, M * G, 1.0e-9, "the weight");
    close(loads[0].depth, depth, 1.0e-9, "the penetration");
    close_v(loads[0].normal, DVec3::Z, 1.0e-12, "up, off the top face");
}

/// A static solve lands on a thin plate rather than passing through it: a
/// ball and a point dropped from half a metre above a box 4 mm thick (the
/// settling steps grow fourfold on the way down) rest on its top at the
/// penetration `(m·g/k)^(1/e)`, at 1e7 and at 1e10. 0.8.1 carried them
/// through, and then nothing held them (`dynamics_singular`).
#[test]
fn a_static_solve_lands_on_a_thin_plate() {
    let half = DVec3::new(0.2, 0.2, 0.002);
    for (r, k) in [(0.01, 1.0e7), (0.01, 1.0e10), (0.0, 1.0e7)] {
        let (mut sys, plate) = by_a_box(true, DVec3::new(0.0, 0.0, half.z + r + 0.5), DVec3::ZERO, half);
        let body = if r > 0.0 {
            sphere(2, r)
        } else {
            ContactGeometry::Point { marker: MarkerId(2) }
        };
        sys.add_force(contact(10, body, plate, hertz(k), None)).unwrap();
        let rest = static_equilibrium(&sys, 0.0, None).unwrap();
        let height = rest.state.body_pose(BodyId(2)).unwrap().0.z;
        let expected = half.z + r - (M * G / k).powf(1.0 / 1.5);
        println!("radius {r}, {k:e} N/m^1.5: {:.2e} m off", (height - expected).abs());
        close(height, expected, 1.0e-12, &format!("radius {r} at {k:e}"));
    }
}

/// A ball glancing off a box's vertical edge, frictionless and elastic:
/// the contact force always points from the edge to the ball's centre — a
/// central force about the edge line — so the ball leaves as fast as it
/// came and with the same impact parameter about the edge, deflected
/// sideways.
#[test]
fn a_ball_glances_off_a_box_edge() {
    let (r, v0) = (0.05, 1.0);
    // The edge is the box's corner line x = y = 0; the ball's path passes
    // it at the impact parameter b.
    let b = r / 2.0_f64.sqrt();
    let half = DVec3::new(0.1, 0.1, 0.5);
    let center = DVec3::new(half.x, half.y, 0.0);
    let (mut sys, block) = by_a_box(false, DVec3::new(-0.1, -b, 0.0), center, half);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(v0, 0.0, 0.0);
    sys.add_force(contact(10, sphere(2, r), block, hertz(1.0e7), None))
        .unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-10),
        ..HhtSettings::default()
    };
    let run = simulate(&sys, &grid(0.2, 0.01), &settings).unwrap();
    let last = run.frames.last().unwrap();
    let v = last.velocity[&BodyId(2)].linear;
    let p = last.state.body_pose(BodyId(2)).unwrap().0;
    close(v.length(), v0, 1.0e-6, "speed kept");
    // Angular momentum about the edge line, per unit mass.
    close(p.x * v.y - p.y * v.x, b * v0, 1.0e-6, "impact parameter kept");
    assert!(v.y < -0.5 * v0, "deflected away from the box: {v:?}");
    // The force passes through the centre: no spin (to rounding).
    assert!(last.velocity[&BodyId(2)].angular.length() < 1.0e-12, "no spin");
}

/// Contact events: a ball thrown at 20 m/s at a 2 mm plate bounces off it
/// at the default settings, output every 10 ms. The error estimate alone
/// compares a step's two ends, and a step that carries the ball into the
/// plate and out of its far side looks smooth to it (the ball went
/// through); the event control enters the contact on a step boundary and
/// lets a closing contact deepen at most threefold per step, so the force
/// builds up over steps the estimate sees. Elastic (Hertz, no damping):
/// the ball leaves as fast as it came.
#[test]
fn a_fast_ball_does_not_pass_through_a_thin_plate() {
    let (r, v0, k) = (0.02, 20.0, 1.0e9);
    // The model stops the ball at ((e+1)·m·v²/2k)^(1/(e+1)) ≈ 4 mm, long
    // before its centre could reach the plate.
    let peak = (2.5 * M * v0 * v0 / (2.0 * k)).powf(1.0 / 2.5);
    assert!(peak < 0.25 * r, "{peak}");
    let half = DVec3::new(0.2, 0.2, 0.001);
    let (mut sys, plate) = by_a_box(false, DVec3::new(0.0, 0.0, 0.1), DVec3::ZERO, half);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(0.0, 0.0, -v0);
    sys.add_force(contact(10, sphere(2, r), plate, hertz(k), None))
        .unwrap();
    let run = simulate(&sys, &grid(0.3, 0.01), &HhtSettings::default()).unwrap();
    let last = run.frames.last().unwrap();
    close(last.velocity[&BodyId(2)].linear.z, v0, 1.0e-3, "rebound speed");
    let z = last.state.body_pose(BodyId(2)).unwrap().0.z;
    assert!(z > 5.0, "back above the plate and away: z = {z}");
}

/// A capsule lying on a box's top face rests on its two end spheres, half
/// the weight each (the segment's middle is no deeper than its ends);
/// lying across a narrow ridge with its ends hanging over, it rests on the
/// point that crosses the ridge — the middle of the ridge — with the
/// whole weight.
#[test]
fn a_capsule_on_a_box_rests_on_its_ends_or_across_a_ridge() {
    let (r, k, top) = (0.03, 1.0e6, 0.2);
    let impact = Impact {
        stiffness: k,
        exponent: 1.0,
        damping: 0.0,
        damping_depth: 1.0e-5,
    };
    let rod = ContactGeometry::Capsule {
        marker: MarkerId(2),
        radius: r,
        half_length: 0.1,
    };
    // The capsule's axis (marker Z) along world X.
    let lying = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let resting = |half: DVec3, sag: f64| {
        let at = DVec3::new(0.0, 0.0, top + r - sag);
        let (mut sys, block) = by_a_box(true, at, DVec3::new(0.0, 0.0, top - half.z), half);
        sys.bodies.get_mut(&BodyId(2)).unwrap().rotation = lying;
        sys.add_force(contact(10, rod.clone(), block, impact, None)).unwrap();
        dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap()
    };
    let on_face = resting(DVec3::new(0.3, 0.3, 0.1), M * G / (2.0 * k));
    assert_eq!(on_face.len(), 3, "two ends and the deepest point");
    close(on_face[0].normal_force, 0.5 * M * G, 1.0e-9, "one end");
    close(on_face[1].normal_force, 0.5 * M * G, 1.0e-9, "the other end");
    assert_eq!(on_face[2].normal_force, 0.0, "nothing more in the middle");
    let across = resting(DVec3::new(0.02, 0.3, 0.1), M * G / k);
    assert_eq!(across[0].normal_force + across[1].normal_force, 0.0, "the ends hang over");
    close(across[2].normal_force, M * G, 1.0e-9, "the whole weight on the ridge");
    close(across[2].point.x, 0.0, 1.0e-12, "in the middle of the ridge");
    close_v(across[2].normal, DVec3::Z, 1.0e-12, "up, off the ridge");
}

/// Boxes on boxes, from the separating-axis test and the clipped face: a
/// small box on a big one rests on its four bottom corners; two equal
/// boxes stacked exactly edge to edge (the degenerate case for corner
/// tests) on four; the top one turned 45° on the eight corners of the
/// octagon the two faces overlap in. The points carry their share of the
/// overlap's area — a full face's four corners 1 each, as a box on a plane;
/// the octagon, 0.828 of a face, `8·(√2 − 1)` in all — so each case rests
/// at the penetration `m·g/(k·Σshare)`, its points carrying equal parts.
#[test]
fn boxes_rest_on_boxes() {
    let k = 1.0e6;
    let impact = Impact {
        stiffness: k,
        exponent: 1.0,
        damping: 0.0,
        damping_depth: 1.0e-5,
    };
    let top = 0.2;
    let octagon = 8.0 * (2.0_f64.sqrt() - 1.0);
    let cases = [
        (DVec3::new(0.1, 0.1, 0.05), DVec3::new(0.5, 0.5, 0.1), 0.0, 4, 4.0),
        (DVec3::splat(0.1), DVec3::splat(0.1), 0.0, 4, 4.0),
        (DVec3::splat(0.1), DVec3::splat(0.1), std::f64::consts::FRAC_PI_4, 8, octagon),
    ];
    for (upper, lower, turn, points, shares) in cases {
        let depth = M * G / (shares * k);
        let at = DVec3::new(0.0, 0.0, top + upper.z - depth);
        let (mut sys, block) = by_a_box(true, at, DVec3::new(0.0, 0.0, top - lower.z), lower);
        sys.bodies.get_mut(&BodyId(2)).unwrap().rotation = DQuat::from_rotation_z(turn);
        let lid = ContactGeometry::Box {
            marker: MarkerId(2),
            half_extents: upper,
        };
        sys.add_force(contact(10, lid, block, impact, None)).unwrap();
        let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
        assert_eq!(loads.len(), 8, "eight slots");
        let carrying: Vec<&ContactLoad> = loads.iter().filter(|l| l.normal_force > 0.0).collect();
        assert_eq!(carrying.len(), points, "{points} points at turn {turn}");
        for l in &carrying {
            close(l.share, shares / points as f64, 1.0e-12, "its share of the area");
            close(l.normal_force, M * G / points as f64, 1.0e-9, "an equal part");
            close_v(l.normal, DVec3::Z, 1.0e-12, "up");
            close(l.point.z, top - 0.5 * depth, 1.0e-12, "the middle of the overlap");
        }
    }    // Turned a hair, the square splits into eight corners — yet the
    // shares still add up to (nearly) a full face: no jump in stiffness.
    let (mut sys, block) = by_a_box(true, DVec3::new(0.0, 0.0, top + 0.1 - 1.0e-5), DVec3::new(0.0, 0.0, top - 0.1), DVec3::splat(0.1));
    sys.bodies.get_mut(&BodyId(2)).unwrap().rotation = DQuat::from_rotation_z(1.0e-6);
    let lid = ContactGeometry::Box {
        marker: MarkerId(2),
        half_extents: DVec3::splat(0.1),
    };
    sys.add_force(contact(10, lid, block, impact, None)).unwrap();
    let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
    assert_eq!(loads.iter().filter(|l| l.normal_force > 0.0).count(), 8);
    close(loads.iter().map(|l| l.share).sum::<f64>(), 4.0, 1.0e-5, "shares of a hair-turned face");
}

/// Two boxes touching edge to edge, the edges crossed (one box turned 45°
/// about X, the other about Y): the edge-pair axis wins, and the one
/// contact point sits between the edges, pushing along their common
/// perpendicular at the overlap.
#[test]
fn crossed_box_edges_touch_at_one_point() {
    let (h, sink) = (0.1, 1.0e-4);
    let half = DVec3::splat(h);
    let reach = h * 2.0_f64.sqrt();
    // The lower box's top edge (along Y) at z = 0, the upper box's bottom
    // edge (along X) at z = −sink.
    let (mut sys, block) = by_a_box(false, DVec3::new(0.0, 0.0, reach - sink), DVec3::new(0.0, 0.0, -reach), half);
    sys.markers.get_mut(&MarkerId(3)).unwrap().rotation = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_4);
    sys.bodies.get_mut(&BodyId(2)).unwrap().rotation = DQuat::from_rotation_x(std::f64::consts::FRAC_PI_4);
    let lid = ContactGeometry::Box {
        marker: MarkerId(2),
        half_extents: half,
    };
    sys.add_force(contact(10, lid, block, hertz(1.0e6), None)).unwrap();
    let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
    close(loads[0].depth, sink, 1.0e-12, "the overlap");
    close_v(loads[0].normal, DVec3::Z, 1.0e-12, "the edges' common perpendicular");
    close_v(loads[0].point, DVec3::new(0.0, 0.0, -0.5 * sink), 1.0e-12, "between the edges");
    assert!(loads[1..].iter().all(|l| l.normal_force == 0.0), "one point only");
}

/// A point inside a box leaves through the nearest face, at the depth to
/// it; a sphere whose centre is inside adds its radius.
#[test]
fn a_point_inside_a_box_leaves_through_the_nearest_face() {
    let half = DVec3::new(0.2, 0.1, 0.3);
    // 0.02 inside the +Y face, farther from every other face.
    let at = DVec3::new(0.05, 0.08, -0.1);
    for (first, extra) in [
        (ContactGeometry::Point { marker: MarkerId(2) }, 0.0),
        (sphere(2, 0.03), 0.03),
    ] {
        let (mut sys, block) = by_a_box(false, at, DVec3::ZERO, half);
        sys.add_force(contact(10, first, block, hertz(1.0e6), None))
            .unwrap();
        let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
        close(loads[0].depth, 0.02 + extra, 1.0e-12, "depth to the face");
        close_v(loads[0].normal, DVec3::Y, 1.0e-12, "out through +Y");
        close_v(
            loads[0].point,
            DVec3::new(0.05, 0.5 * (0.08 - extra + 0.1), -0.1),
            1.0e-12,
            "the middle of the overlap",
        );
    }
}

/// A capsule lying on a plane rests on both end spheres (half the weight
/// each); tilted, only the lower end carries anything.
#[test]
fn a_capsule_rests_on_its_two_ends() {
    let (k, e, r, half_length) = (1.0e6, 1.5, 0.03, 0.2);
    // Lying along X: the capsule's Z axis turned onto X.
    let lying = DQuat::from_rotation_arc(DVec3::Z, DVec3::X);
    let mut sys = on_the_ground(true, DVec3::new(0.0, 0.0, r), lying, DVec3::splat(0.02));
    let capsule = ContactGeometry::Capsule {
        marker: MarkerId(2),
        radius: r,
        half_length,
    };
    sys.add_force(contact(10, capsule.clone(), plane(), hertz(k), None))
        .unwrap();
    let rest = static_equilibrium(&sys, 0.0, None).unwrap();
    let loads = loads_at(&sys, &rest.state);
    assert_eq!(loads.len(), 2, "a capsule offers its two ends");
    let expected = (M * G / (2.0 * k)).powf(1.0 / e);
    for load in &loads {
        close(load.depth, expected, 1.0e-6, "end penetration");
        close(load.normal_force, M * G / 2.0, 1.0e-6, "end load");
    }

    // Tilted about Y: one end down, one end up.
    let tilt = 0.01;
    let tilted = DQuat::from_rotation_y(tilt) * lying;
    let mut leaning = on_the_ground(true, DVec3::new(0.0, 0.0, r), tilted, DVec3::splat(0.02));
    leaning
        .add_force(contact(10, capsule, plane(), hertz(k), None))
        .unwrap();
    let frame = dynamic_ic(&leaning, 0.0).unwrap();
    let loads = frame.contacts(&leaning).unwrap();
    assert_eq!(loads.len(), 2);
    assert!(
        (loads[0].depth > 0.0) != (loads[1].depth > 0.0),
        "exactly one end should touch: {loads:?}"
    );
    let lower = loads.iter().find(|l| l.depth > 0.0).unwrap();
    close(
        lower.depth,
        half_length * tilt.sin(),
        1.0e-9,
        "the lower end's penetration is its geometry",
    );
}

/// Two crossed capsules: the normal runs between their axes and the
/// penalty force is the closed form of the overlap.
#[test]
fn crossed_capsules_push_along_their_closest_line() {
    let (k, e, r) = (1.0e6, 1.5, 0.02);
    let overlap = 1.0e-3;
    let mut sys = System::new("crossed");
    sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    sys.add_body(ground()).unwrap();
    // The ground capsule lies along X at the origin; the free one lies
    // along Y, `2r − overlap` above it.
    sys.add_body(part(
        2,
        M,
        DVec3::ZERO,
        DVec3::splat(0.02),
        DVec3::new(0.0, 0.0, 2.0 * r - overlap),
        DQuat::from_rotation_arc(DVec3::Z, DVec3::Y),
    ))
    .unwrap();
    marker(
        &mut sys,
        1,
        1,
        DVec3::ZERO,
        DQuat::from_rotation_arc(DVec3::Z, DVec3::X),
    );
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    let capsule = |m: u64| ContactGeometry::Capsule {
        marker: MarkerId(m),
        radius: r,
        half_length: 0.15,
    };
    sys.add_force(contact(10, capsule(2), capsule(1), hertz(k), None))
        .unwrap();
    let frame = dynamic_ic(&sys, 0.0).unwrap();
    let loads = frame.contacts(&sys).unwrap();
    assert_eq!(loads.len(), 1, "two swept shapes touch at their closest pair");
    close(loads[0].depth, overlap, 1.0e-12, "overlap");
    close_v(loads[0].normal, DVec3::Z, 1.0e-12, "normal between the axes");
    let force = k * overlap.powf(e);
    close(loads[0].normal_force, force, 1.0e-12, "penalty force");
    // The free capsule feels that force less its weight.
    close(
        frame.acceleration[&BodyId(2)].linear.z,
        force / M - G,
        1.0e-9,
        "net acceleration",
    );
}

/// A point geometry is a sphere of no radius: against a plane and against
/// a sphere its penetration is pure geometry.
#[test]
fn a_point_touches_like_a_zero_radius_sphere() {
    let (k, e) = (1.0e6, 1.5);
    let depth = 2.0e-4;
    let mut sys = on_the_ground(
        false,
        DVec3::new(0.0, 0.0, -depth),
        DQuat::IDENTITY,
        DVec3::splat(0.01),
    );
    sys.add_force(contact(
        10,
        ContactGeometry::Point { marker: MarkerId(2) },
        plane(),
        hertz(k),
        None,
    ))
    .unwrap();
    let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
    close(loads[0].depth, depth, 1.0e-12, "point penetration");
    close(loads[0].normal_force, k * depth.powf(e), 1.0e-12, "force");
    close_v(loads[0].point, DVec3::new(0.0, 0.0, -0.5 * depth), 1.0e-12, "contact point");

    // Point against a sphere: the gap is the sphere's radius.
    let r = 0.05;
    let mut pair = on_the_ground(
        false,
        DVec3::new(0.0, 0.0, r - depth),
        DQuat::IDENTITY,
        DVec3::splat(0.01),
    );
    pair.add_force(contact(
        10,
        sphere(2, r),
        ContactGeometry::Point { marker: MarkerId(1) },
        hertz(k),
        None,
    ))
    .unwrap();
    let loads = dynamic_ic(&pair, 0.0).unwrap().contacts(&pair).unwrap();
    close(loads[0].depth, depth, 1.0e-12, "point-sphere penetration");
    close_v(loads[0].normal, DVec3::Z, 1.0e-12, "normal onto the sphere");
}

/// Separated geometries cost nothing: a sphere falling far above the plane
/// is in free fall, and the contact element changes no result.
#[test]
fn separation_costs_nothing() {
    let r = 0.05;
    let plain = on_the_ground(true, DVec3::new(0.0, 0.0, 1.0), DQuat::IDENTITY, DVec3::splat(0.01));
    let mut watched = plain.clone();
    watched
        .add_force(contact(10, sphere(2, r), plane(), hertz(1.0e6), rubbing(0.3)))
        .unwrap();
    let times = grid(0.2, 0.02);
    let a = simulate(&plain, &times, &HhtSettings::default()).unwrap();
    let b = simulate(&watched, &times, &HhtSettings::default()).unwrap();
    for (x, y) in a.frames.iter().zip(&b.frames) {
        assert_eq!(x.state.params(), y.state.params(), "poses must be identical");
        assert_eq!(
            x.velocity[&BodyId(2)],
            y.velocity[&BodyId(2)],
            "velocities must be identical"
        );
    }
    assert_eq!(a.stats, b.stats, "the integrator must take the same steps");
    let loads = b.frames.last().unwrap().contacts(&watched).unwrap();
    assert!(loads[0].depth < 0.0 && loads[0].normal_force == 0.0);
    assert_eq!(loads[0].friction_force, DVec3::ZERO);
    close(
        b.frames.last().unwrap().acceleration[&BodyId(2)].linear.z,
        -G,
        1.0e-12,
        "free fall",
    );
}

/// The data gates: only the modelled pairs (everything but two planes),
/// with usable numbers.
#[test]
fn contact_validation_names_its_codes() {
    let base = on_the_ground(true, DVec3::new(0.0, 0.0, 0.05), DQuat::IDENTITY, DVec3::splat(0.01));
    let mut planes = base.clone();
    planes
        .add_force(contact(
            10,
            plane(),
            ContactGeometry::Plane { marker: MarkerId(2) },
            hertz(1.0e6),
            None,
        ))
        .unwrap();
    let refused = dynamic_ic(&planes, 0.0).unwrap_err();
    assert_eq!(refused.code, codes::CONTACT_UNSUPPORTED);
    assert!(refused.detail.contains("half-spaces") && refused.hint.contains("Box"), "{refused:?}");
    for bad in [
        contact(10, sphere(2, -0.1), plane(), hertz(1.0e6), None),
        contact(
            10,
            sphere(2, 0.05),
            plane(),
            Impact {
                stiffness: 0.0,
                ..hertz(1.0e6)
            },
            None,
        ),
        contact(
            10,
            sphere(2, 0.05),
            plane(),
            Impact {
                exponent: 0.5,
                ..hertz(1.0e6)
            },
            None,
        ),
        contact(
            10,
            sphere(2, 0.05),
            plane(),
            Impact {
                damping_depth: 0.0,
                damping: 1.0,
                ..hertz(1.0e6)
            },
            None,
        ),
        contact(
            10,
            sphere(2, 0.05),
            plane(),
            hertz(1.0e6),
            Some(ContactFriction {
                mu_static: 0.1,
                mu_dynamic: 0.4,
                stiction_velocity: 1.0e-3,
                friction_velocity: 1.0e-2,
                rolling: None,
                spin: None,
            }),
        ),
        contact(
            10,
            sphere(2, 0.05),
            plane(),
            hertz(1.0e6),
            Some(ContactFriction {
                rolling: Some(FrictionCouple {
                    lever: 1.0e-3,
                    transition: 0.0,
                }),
                ..rubbing(0.3).unwrap()
            }),
        ),
    ] {
        let mut sys = base.clone();
        sys.add_force(bad).unwrap();
        assert_eq!(
            dynamic_ic(&sys, 0.0).unwrap_err().code,
            codes::BAD_FORCE_ELEMENT
        );
    }
    // A dangling marker is caught as everywhere else.
    let mut dangling = base.clone();
    dangling
        .add_force(contact(10, sphere(9, 0.05), plane(), hertz(1.0e6), None))
        .unwrap();
    assert_eq!(
        dynamic_ic(&dangling, 0.0).unwrap_err().code,
        codes::DANGLING_MARKER
    );
}

/// The document form: a contact round-trips, and a contact without a
/// `friction` field reads as frictionless.
#[test]
fn contact_serializes_with_defaults() {
    let element = contact(
        10,
        ContactGeometry::Capsule {
            marker: MarkerId(2),
            radius: 0.03,
            half_length: 0.2,
        },
        plane(),
        Impact::default(),
        rubbing(0.3),
    );
    let text = serde_json::to_string(&element).unwrap();
    assert_eq!(
        serde_json::from_str::<ForceElement>(&text).unwrap(),
        element,
        "{text}"
    );
    let terse: ForceElement = serde_json::from_str(
        r#"{"kind":"contact","id":10,"name":"c","first":{"shape":"sphere","marker":2,"radius":0.05},
            "second":{"shape":"plane","marker":1},
            "impact":{"stiffness":100000.0,"exponent":2.2,"damping":10.0,"damping_depth":0.0001}}"#,
    )
    .unwrap();
    let ForceElement::Contact { friction, impact, .. } = terse else {
        panic!("not a contact");
    };
    assert_eq!(friction, None, "frictionless unless the document says so");
    assert_eq!(impact, Impact::default(), "the Adams IMPACT defaults");
    // Rolling resistance round-trips, and a friction document from before
    // it (M5-2) reads as having none.
    let rolling = contact(
        10,
        sphere(2, 0.05),
        plane(),
        Impact::default(),
        Some(ContactFriction {
            rolling: Some(FrictionCouple {
                lever: 1.0e-3,
                transition: 1.0e-2,
            }),
            spin: Some(FrictionCouple {
                lever: 5.0e-4,
                transition: 1.0e-2,
            }),
            ..rubbing(0.3).unwrap()
        }),
    );
    let text = serde_json::to_string(&rolling).unwrap();
    assert_eq!(serde_json::from_str::<ForceElement>(&text).unwrap(), rolling);
    let before: ContactFriction = serde_json::from_str(
        r#"{"mu_static":0.3,"mu_dynamic":0.3,"stiction_velocity":0.0001,"friction_velocity":0.0001}"#,
    )
    .unwrap();
    assert_eq!(Some(before), rubbing(0.3));
}

/// The integrator through real impact events: a ball bouncing on a plane
/// under gravity with a conservative penalty keeps coming back to the
/// height it was dropped from, and the error controller pays for the
/// impacts with its step size, not with rejected steps everywhere.
///
/// With `k = 1e8 N/m^1.5` this run's worst energy error, relative to the
/// drop energy, is 2.2e-3 at the default tolerance 1e-6, 2.8e-4 at 1e-8
/// and 1.8e-5 at 1e-10 (1.3e-2, 4.2e-4 and 2.5e-5 before the contact
/// events located first touch and release). The tolerance here is 1e-8,
/// the figure `docs/INTEGRATING.md` recommends for contact work; the
/// default is held to its own bound.
#[test]
fn a_bouncing_ball_keeps_its_apex_under_error_control() {
    let (k, r, drop) = (1.0e8, 0.05, 0.1);
    let mut sys = on_the_ground(
        true,
        DVec3::new(0.0, 0.0, r + drop),
        DQuat::IDENTITY,
        DVec3::splat(0.01),
    );
    sys.add_force(contact(10, sphere(2, r), plane(), hertz(k), None))
        .unwrap();
    // Three flights: 2·√(2·drop/g) each.
    let flight = 2.0 * (2.0 * drop / G).sqrt();
    let settings = HhtSettings {
        error_tol: Some(1.0e-8),
        ..HhtSettings::default()
    };
    let times = grid(3.1 * flight, 0.002);
    let run = simulate(&sys, &times, &settings).unwrap();

    let height = |f: &DynamicFrame| f.state.body_pose(BodyId(2)).unwrap().0.z - r;
    let total = |f: &DynamicFrame| energy(&sys, &f.state, &f.velocity).unwrap().total();
    let e0 = total(&run.frames[0]);
    let worst = |run: &Simulation| {
        run.frames
            .iter()
            .map(|f| (total(f) - e0).abs() / e0)
            .fold(0.0, f64::max)
    };
    assert!(worst(&run) < 4.0e-4, "energy over the bounces: {:.2e}", worst(&run));
    let default = simulate(&sys, &times, &HhtSettings::default()).unwrap();
    assert!(
        worst(&default) < 3.0e-3,
        "energy at the default tolerance: {:.2e}",
        worst(&default)
    );
    // Every apex comes back to the drop height.
    let mut apexes = Vec::new();
    for w in run.frames.windows(3) {
        if height(&w[1]) > height(&w[0]) && height(&w[1]) >= height(&w[2]) {
            apexes.push(height(&w[1]));
        }
    }
    assert!(apexes.len() >= 3, "expected three apexes, got {apexes:?}");
    for apex in &apexes {
        close(*apex, drop, 2.0e-3, "apex height");
    }
    // The impacts are short, so the controller must shrink the step for
    // them and grow it again: a handful of rejections, not a crawl.
    assert!(
        20 * run.stats.rejected <= run.stats.steps,
        "too many rejected steps through the impacts: {:?}",
        run.stats
    );
    assert!(
        run.stats.steps < 20_000,
        "the run should not crawl: {:?}",
        run.stats
    );
}

/// The bouncing ball of [`a_bouncing_ball_keeps_its_apex_under_error_control`]
/// under Dormand–Prince: the contact events put first touch and release on
/// step boundaries as they do for HHT-α, and the energy and every apex
/// come back. An explicit step is bounded by the contact's own frequency
/// while it lasts, so the impacts cost steps (HHT-α is the integrator for
/// contact), but the flights between them are long steps.
#[test]
fn a_bouncing_ball_keeps_its_apex_under_runge_kutta() {
    let (k, r, drop) = (1.0e8, 0.05, 0.1);
    let mut sys = on_the_ground(true, DVec3::new(0.0, 0.0, r + drop), DQuat::IDENTITY, DVec3::splat(0.01));
    sys.add_force(contact(10, sphere(2, r), plane(), hertz(k), None)).unwrap();
    let flight = 2.0 * (2.0 * drop / G).sqrt();
    let times = grid(3.1 * flight, 0.002);
    let settings = RungeKuttaSettings {
        error_tol: Some(1.0e-8),
        ..RungeKuttaSettings::default()
    };
    let run = simulate_runge_kutta(&sys, &times, &settings).unwrap();
    let height = |f: &DynamicFrame| f.state.body_pose(BodyId(2)).unwrap().0.z - r;
    let total = |f: &DynamicFrame| energy(&sys, &f.state, &f.velocity).unwrap().total();
    let e0 = total(&run.frames[0]);
    let worst = run.frames.iter().map(|f| (total(f) - e0).abs() / e0).fold(0.0, f64::max);
    let mut apexes = Vec::new();
    for w in run.frames.windows(3) {
        if height(&w[1]) > height(&w[0]) && height(&w[1]) >= height(&w[2]) {
            apexes.push(height(&w[1]));
        }
    }
    println!("energy {worst:.1e}, apexes {apexes:?}, {:?}", run.stats);
    assert!(worst < 1.0e-4, "energy over the bounces: {worst:.2e}");
    assert!(apexes.len() >= 3, "expected three apexes, got {apexes:?}");
    for apex in &apexes {
        close(*apex, drop, 2.0e-3, "apex height");
    }
}

/// A static solve whose Newton found nothing resisting at first (a sphere
/// hanging a millimetre above its plane), settled onto the plane, then
/// runs out of iterations winding a spring far from its rest (300 half-
/// radian steps): it reports that it did not converge, not the stall it
/// got past.
#[test]
fn a_static_solve_past_its_stall_reports_no_convergence() {
    let r = 0.05;
    let mut sys = on_the_ground(true, DVec3::new(0.0, 0.0, r + 1.0e-3), DQuat::IDENTITY, DVec3::splat(0.01));
    sys.add_force(contact(10, sphere(2, r), plane(), hertz(1.0e7), None))
        .unwrap();
    // A wheel on a hinge about world Z (gravity along its axis), wound
    // toward 150 rad.
    sys.add_body(part(3, M, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(1.0, 0.0, 0.0), DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 3, 1, DVec3::new(1.0, 0.0, 0.0), DQuat::IDENTITY);
    marker(&mut sys, 4, 3, DVec3::ZERO, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 3, 4);
    sys.add_force(ForceElement::JointSpringDamper {
        id: ForceId(11),
        name: "wound".into(),
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        stiffness: 1.0,
        damping: 0.0,
        free_value: 150.0,
        preload: 0.0,
    })
    .unwrap();
    let err = static_equilibrium(&sys, 0.0, None).unwrap_err();
    assert_eq!(err.code, codes::STATIC_NOT_CONVERGED, "{err}");
}
