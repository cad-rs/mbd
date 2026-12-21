//! Tier A benchmarks of the modal analysis (Adams/Linear): closed forms
//! for linearizations about static equilibria and steady motions, as
//! follows.
//! - A compound pendulum's `ω² = mgc/I_O`, with a damped torsion spring.
//! - An overdamped slider's two real eigenvalues.
//! - A spherical pendulum's repeated swing and its free spin.
//! - A double pendulum's two frequencies and shapes from the 2×2 problem.
//! - A driver holding a joint.
//! - A redundant parallelogram four-bar.
//! - A Hertzian and a stiff linear contact's bounce among rigid-body modes.
//! - A pendulum resting on a joint stop.
//! - An inverted pendulum's growing mode.
//! - The gates and the study.
//! - In motion:
//!   - A spinning pendulum's forward and backward whirl (the Campbell
//!     diagram), and a top that sleeps above its critical spin and falls
//!     below it.
//!   - A pendulum on a driven shaft, below and above its critical speed,
//!     in the shaft's frame.
//!   - A spherical pendulum carried by the shaft, in either frame.
//!   - The static linearization recovered at rest.
//!   - A dynamic study with modes on every frame.

mod common;

use std::f64::consts::{PI, TAU};

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

/// The modes about the static equilibrium found from the authored pose.
fn modes_at_rest(sys: &System) -> ModalAnalysis {
    let eq = static_equilibrium(sys, 0.0, None).unwrap();
    modal_analysis(sys, eq.time, &eq.state).unwrap()
}

fn omega(mode: &Mode) -> f64 {
    mode.frequency_hz * TAU
}

fn spring(id: u64, joint: u64, slot: DriverSlot, k: f64, c: f64) -> ForceElement {
    ForceElement::JointSpringDamper {
        id: ForceId(id),
        name: format!("spring{id}"),
        joint: JointId(joint),
        slot,
        stiffness: k,
        damping: c,
        free_value: 0.0,
        preload: 0.0,
    }
}

/// A compound pendulum hanging at rest oscillates at `ω² = mgL/I_O`
/// (`I_O` about the hinge); its shape turns the link about the hinge with
/// unit modal mass, `I_O·θ² = 1`.
#[test]
fn a_compound_pendulum_swings_at_its_closed_form_frequency() {
    let sys = pendulum(0.0);
    let modal = modes_at_rest(&sys);
    assert_eq!(modal.linearization.basis.len(), 1, "one degree of freedom");
    assert_eq!(modal.modes.len(), 1, "one oscillating pair");
    let mode = &modal.modes[0];
    let w = (M * G * L / i_hinge()).sqrt();
    close(omega(mode), w, 1e-10, "ω");
    close(mode.imag, w, 1e-10, "undamped: imag = ω");
    assert!(mode.damping_ratio.abs() < 1e-12, "ζ = {}", mode.damping_ratio);
    let shape = mode.shape[&BodyId(2)];
    close_v(shape.real.angular, DVec3::new(0.0, 0.0, 1.0 / i_hinge().sqrt()), 1e-10, "θ");
    close_v(shape.real.linear, DVec3::ZERO, 1e-10, "the origin sits on the hinge");
    close_v(shape.imag.angular, DVec3::ZERO, 1e-10, "real shape");
}

/// A torsion spring stiffens the hinge and a damper damps it:
/// `ω² = (mgL + k)/I_O`, `ζ = c/(2·I_O·ω)`, `s = −ζω ± iω√(1 − ζ²)`.
#[test]
fn a_spring_and_damper_on_the_hinge_set_frequency_and_damping() {
    let (k, c) = (30.0, 0.4);
    let mut sys = pendulum(0.0);
    sys.add_force(spring(5, 1, DriverSlot::Rotation, k, c)).unwrap();
    let modal = modes_at_rest(&sys);
    let mode = &modal.modes[0];
    let w = ((M * G * L + k) / i_hinge()).sqrt();
    let zeta = c / (2.0 * i_hinge() * w);
    close(omega(mode), w, 1e-10, "ω");
    close(mode.damping_ratio, zeta, 1e-9, "ζ");
    close(mode.real, -zeta * w, 1e-9, "decay");
    close(mode.imag, w * (1.0 - zeta * zeta).sqrt(), 1e-10, "damped frequency");
    // A damped single-DOF shape is still real up to rounding.
    let shape = mode.shape[&BodyId(2)];
    assert!(shape.imag.angular.length() < 1e-9, "{shape:?}");

    // Joint friction carries nothing at rest and its curve starts flat:
    // it leaves the linearization exactly as it was.
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let mut rubbing = sys.clone();
    rubbing
        .add_force(ForceElement::JointFriction {
            id: ForceId(6),
            name: "friction".into(),
            joint: JointId(1),
            mu_static: 0.3,
            mu_dynamic: 0.2,
            stiction_velocity: 1.0e-3,
            friction_velocity: 2.0e-3,
            reaction_force: true,
            pin_radius: 0.01,
            thrust_arm: 0.0,
            bending_arm: 0.0,
            preload: 0.5,
            max_stiction_deformation: 1.0e-4,
        })
        .unwrap();
    assert_eq!(
        modal_analysis(&rubbing, 0.0, &eq.state).unwrap().modes,
        modal_analysis(&sys, 0.0, &eq.state).unwrap().modes
    );
}

/// A slider on a spring with more than critical damping does not
/// oscillate: two real eigenvalues `−ω(ζ ± √(ζ² − 1))`, each its own mode
/// with damping ratio 1.
#[test]
fn an_overdamped_slider_has_two_real_modes() {
    let (m, k, c) = (M, 400.0, 200.0);
    let along_x = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let body = part(2, m, DVec3::ZERO, DVec3::splat(0.01), DVec3::ZERO, DQuat::IDENTITY);
    let mut sys = jointed("slider", JointKind::Prismatic, None, body, (along_x, along_x));
    sys.add_force(spring(5, 1, DriverSlot::Translation, k, c)).unwrap();
    let modal = modes_at_rest(&sys);
    let w = (k / m).sqrt();
    let zeta = c / (2.0 * (k * m).sqrt());
    assert!(zeta > 1.0);
    let root = (zeta * zeta - 1.0).sqrt();
    assert_eq!(modal.modes.len(), 2, "{:?}", modal.modes);
    let slow = &modal.modes[0];
    let fast = &modal.modes[1];
    close(slow.real, -w * (zeta - root), 1e-9, "slow decay");
    close(fast.real, -w * (zeta + root), 1e-9, "fast decay");
    for mode in [slow, fast] {
        assert_eq!(mode.imag, 0.0);
        close(mode.damping_ratio, 1.0, 1e-12, "real decaying eigenvalue");
        // The shape moves the slider along X (unit modal mass: m·x² = 1).
        close_v(mode.shape[&BodyId(2)].real.linear, DVec3::new(1.0 / m.sqrt(), 0.0, 0.0), 1e-9, "x");
    }
}

/// A body on a spherical joint, axisymmetric about the vertical through
/// its center of mass: the swings about the two horizontal axes share
/// `ω² = mgL/(I⊥ + mL²)` (two modes, mass-orthogonal shapes), and the spin
/// about the vertical is unrestrained (two modes at 0 Hz, turning about Y).
#[test]
fn a_spherical_pendulum_has_a_repeated_swing_and_a_free_spin() {
    let (i_perp, i_axis) = (0.05, 0.02);
    let body = part(
        2,
        M,
        DVec3::new(0.0, -L, 0.0),
        DVec3::new(i_perp, i_axis, i_perp),
        DVec3::ZERO,
        DQuat::IDENTITY,
    );
    let sys = jointed("spherical", JointKind::Spherical, down(), body, (DQuat::IDENTITY, DQuat::IDENTITY));
    let modal = modes_at_rest(&sys);
    assert_eq!(modal.linearization.basis.len(), 3);
    assert_eq!(modal.modes.len(), 4, "{:?}", modal.modes);
    let w = (M * G * L / (i_perp + M * L * L)).sqrt();
    for spin in &modal.modes[..2] {
        assert_eq!((spin.real, spin.imag, spin.frequency_hz), (0.0, 0.0, 0.0));
        let a = spin.shape[&BodyId(2)].real.angular;
        close_v(a, DVec3::new(0.0, 1.0 / i_axis.sqrt(), 0.0), 1e-9, "spin about Y");
    }
    let (s1, s2) = (&modal.modes[2], &modal.modes[3]);
    close(omega(s1), w, 1e-10, "first swing");
    close(omega(s2), w, 1e-10, "second swing");
    let (a1, a2) = (s1.shape[&BodyId(2)].real.angular, s2.shape[&BodyId(2)].real.angular);
    assert!(a1.y.abs() < 1e-9 && a2.y.abs() < 1e-9, "swings are horizontal: {a1:?} {a2:?}");
    assert!(a1.dot(a2).abs() < 1e-9, "orthogonal swings: {a1:?} {a2:?}");
    // Unit modal mass about the pivot: (I⊥ + mL²)·|θ|² = 1.
    close(a1.length(), 1.0 / (i_perp + M * L * L).sqrt(), 1e-9, "first swing mass");
    close(a2.length(), 1.0 / (i_perp + M * L * L).sqrt(), 1e-9, "second swing mass");
}

/// Link 1 hinged at the origin (center of mass `c1` below), link 2 hinged
/// `l1` below that (center of mass `c2` below its hinge), both about Z,
/// gravity −Y, hanging at rest.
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

/// The double pendulum in its absolute angles has
/// `M = [[I1 + m1c1² + m2l1², m2l1c2], [m2l1c2, I2 + m2c2²]]` and
/// `K = diag((m1c1 + m2l1)g, m2c2g)`. The frequencies solve
/// `det(K − ω²M) = 0`, and each shape has `θ2/θ1 = (K11 − ω²M11)/(ω²M12)`.
#[test]
fn a_double_pendulum_matches_its_two_by_two_eigenproblem() {
    let (m1, c1, i1, l1, m2, c2, i2) = (2.0, 0.3, 0.02, 0.6, 1.5, 0.25, 0.01);
    let sys = double_pendulum(m1, c1, i1, l1, m2, c2, i2);
    let modal = modes_at_rest(&sys);
    assert_eq!(modal.modes.len(), 2);
    let mm = [[i1 + m1 * c1 * c1 + m2 * l1 * l1, m2 * l1 * c2], [m2 * l1 * c2, i2 + m2 * c2 * c2]];
    let kk = [(m1 * c1 + m2 * l1) * G, m2 * c2 * G];
    let a = mm[0][0] * mm[1][1] - mm[0][1] * mm[1][0];
    let b = mm[0][0] * kk[1] + mm[1][1] * kk[0];
    let c = kk[0] * kk[1];
    let disc = (b * b - 4.0 * a * c).sqrt();
    let w2 = [(b - disc) / (2.0 * a), (b + disc) / (2.0 * a)];
    for (mode, w2) in modal.modes.iter().zip(w2) {
        close(omega(mode), w2.sqrt(), 1e-9, "ω");
        let ratio = (kk[0] - w2 * mm[0][0]) / (w2 * mm[0][1]);
        let t1 = mode.shape[&BodyId(2)].real.angular.z;
        let t2 = mode.shape[&BodyId(3)].real.angular.z;
        close(t2 / t1, ratio, 1e-8, "θ2/θ1");
        // Unit modal mass in the absolute angles.
        let modal_mass = mm[0][0] * t1 * t1 + 2.0 * mm[0][1] * t1 * t2 + mm[1][1] * t2 * t2;
        close(modal_mass, 1.0, 1e-9, "modal mass");
    }
}

/// A driver holds its joint in a linear analysis, as Adams' motions do:
/// with the upper hinge driven, only the lower link swings, at
/// `ω² = m2c2g/(I2 + m2c2²)`.
#[test]
fn a_driver_holds_its_joint() {
    let (m1, c1, i1, l1, m2, c2, i2) = (2.0, 0.3, 0.02, 0.6, 1.5, 0.25, 0.01);
    let mut sys = double_pendulum(m1, c1, i1, l1, m2, c2, i2);
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant { start: 0.0, rate: 0.0 },
    });
    let modal = modes_at_rest(&sys);
    assert_eq!(modal.linearization.basis.len(), 1);
    close(omega(&modal.modes[0]), (m2 * c2 * G / (i2 + m2 * c2 * c2)).sqrt(), 1e-10, "ω");
    let held = modal.modes[0].shape[&BodyId(2)].real;
    assert!(held.angular.length() < 1e-12 && held.linear.length() < 1e-12, "{held:?}");
}

/// A parallelogram four-bar in the horizontal plane: four revolutes about
/// Z close a planar loop in 3D, so three equations are redundant. The
/// coupler only translates, which leaves one degree of freedom with
/// `ω² = k/(I_crank + I_rocker + m_coupler·r²)` (inertias about the
/// pivots, `k` a torsion spring on the crank). Gravity along the hinge
/// axes is carried by the joints and adds no stiffness: the geometric
/// stiffness of the redundant multipliers cancels.
#[test]
fn a_redundant_parallelogram_has_one_mode() {
    let (r, a, k, th) = (0.4, 1.0, 50.0, PI / 3.0);
    let (m_bar, i_bar, m_c) = (1.2, 0.02, 3.0);
    let tip = DVec3::new(r * th.cos(), r * th.sin(), 0.0);
    let mut sys = System::new("parallelogram");
    sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    sys.add_body(ground()).unwrap();
    let bar = |id: u64, at: DVec3| part(id, m_bar, tip * 0.5, DVec3::new(0.01, 0.01, i_bar), at, DQuat::IDENTITY);
    sys.add_body(bar(2, DVec3::ZERO)).unwrap();
    sys.add_body(part(3, m_c, DVec3::new(a * 0.5, 0.0, 0.0), DVec3::new(0.01, 0.2, 0.2), tip, DQuat::IDENTITY))
        .unwrap();
    sys.add_body(bar(4, DVec3::new(a, 0.0, 0.0))).unwrap();
    for (id, body, at) in [
        (1, 1, DVec3::ZERO),
        (2, 2, DVec3::ZERO),
        (3, 2, tip),
        (4, 3, DVec3::ZERO),
        (5, 3, DVec3::new(a, 0.0, 0.0)),
        (6, 4, tip),
        (7, 4, DVec3::ZERO),
        (8, 1, DVec3::new(a, 0.0, 0.0)),
    ] {
        marker(&mut sys, id, body, at, DQuat::IDENTITY);
    }
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    joint(&mut sys, 2, JointKind::Revolute, 3, 4);
    joint(&mut sys, 3, JointKind::Revolute, 5, 6);
    joint(&mut sys, 4, JointKind::Revolute, 8, 7);
    sys.add_force(spring(9, 1, DriverSlot::Rotation, k, 0.0)).unwrap();
    let modal = modes_at_rest(&sys);
    assert_eq!(modal.linearization.basis.len(), 1, "one degree of freedom despite the redundancy");
    let i_pivot = i_bar + m_bar * (r * 0.5) * (r * 0.5);
    close(omega(&modal.modes[0]), (k / (2.0 * i_pivot + m_c * r * r)).sqrt(), 1e-9, "ω");
    let coupler = modal.modes[0].shape[&BodyId(3)].real;
    assert!(coupler.angular.length() < 1e-9, "the coupler translates: {coupler:?}");
}

/// A free sphere resting on a plane on a damped contact sinks to
/// `δ₀ = (mg/k)^(1/e)`, and bounces on the tangent stiffness
/// `k' = e·k·δ₀^(e−1)` with `ζ = c/(2√(k'm))`. Its other five motions
/// (sliding, turning) meet nothing: ten zero eigenvalues. A Hertzian
/// contact, and a stiff linear one that sinks only 0.2 µm: the slope is
/// still taken inside the penetration.
#[test]
fn a_ball_bounces_on_its_contact_stiffness() {
    for (k, e, c) in [(1.0e6, 1.5, 40.0), (1.0e8, 1.0, 2000.0)] {
        ball_on_a_plane(k, e, c);
    }
}

fn ball_on_a_plane(k: f64, e: f64, c: f64) {
    let r = 0.05;
    let mut sys = System::new("ball");
    sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    sys.add_body(ground()).unwrap();
    let delta = (M * G / k).powf(1.0 / e);
    sys.add_body(part(2, M, DVec3::ZERO, DVec3::splat(0.004), DVec3::new(0.0, 0.0, r - delta), DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    sys.add_force(ForceElement::Contact {
        id: ForceId(10),
        name: "ball".into(),
        first: ContactGeometry::Sphere { marker: MarkerId(2), radius: r },
        second: ContactGeometry::Plane { marker: MarkerId(1) },
        impact: Impact {
            stiffness: k,
            exponent: e,
            damping: c,
            damping_depth: 1.0e-9,
        },
        friction: None,
    })
    .unwrap();
    // The authored pose is the equilibrium (no joints to solve).
    let state = position_ic(&sys, 0.0).unwrap();
    let modal = modal_analysis(&sys, 0.0, &state).unwrap();
    assert_eq!(modal.linearization.basis.len(), 6);
    let (rigid, bounce): (Vec<&Mode>, Vec<&Mode>) = modal.modes.iter().partition(|m| m.frequency_hz == 0.0);
    assert_eq!(rigid.len(), 10, "{:?}", modal.modes);
    assert_eq!(bounce.len(), 1);
    let stiffness = e * k * delta.powf(e - 1.0);
    let w = (stiffness / M).sqrt();
    close(omega(bounce[0]), w, 1e-7, "ω");
    close(bounce[0].damping_ratio, c / (2.0 * (stiffness * M).sqrt()), 1e-7, "ζ");
    let up = bounce[0].shape[&BodyId(2)].real;
    close_v(up.linear, DVec3::new(0.0, 0.0, 1.0 / M.sqrt()), 1e-7, "vertical");
}

/// A pendulum held near horizontal by a lower stop at π/2 (see the limit
/// benchmarks: `k·δ = MgL·cos δ`) swings on the stop's stiffness plus
/// gravity's, `K = k + MgL·sin δ`, damped by the stop: `ζ = c/(2·I_O·ω)`.
#[test]
fn a_pendulum_rests_on_a_stop() {
    let (k, c) = (1000.0, 5.0);
    let mut sys = pendulum(std::f64::consts::FRAC_PI_2);
    sys.add_force(ForceElement::JointLimit {
        id: ForceId(10),
        name: "stop".into(),
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        lower: Some(std::f64::consts::FRAC_PI_2),
        upper: None,
        impact: Impact {
            stiffness: k,
            exponent: 1.0,
            damping: c,
            damping_depth: 1.0e-6,
        },
    })
    .unwrap();
    let mut delta = 0.0;
    for _ in 0..20 {
        let r = k * delta - M * G * L * f64::cos(delta);
        delta -= r / (k + M * G * L * f64::sin(delta));
    }
    let modal = modes_at_rest(&sys);
    let w = ((k + M * G * L * delta.sin()) / i_hinge()).sqrt();
    close(omega(&modal.modes[0]), w, 1e-8, "ω");
    close(modal.modes[0].damping_ratio, c / (2.0 * i_hinge() * w), 1e-8, "ζ");
}

/// A pendulum balanced upright is an equilibrium too, an unstable one:
/// `s = ±√(mgL/I_O)`, the growing mode with damping ratio −1.
#[test]
fn an_inverted_pendulum_has_a_growing_mode() {
    let sys = pendulum(PI);
    let modal = modes_at_rest(&sys);
    assert_eq!(modal.modes.len(), 2);
    let a = (M * G * L / i_hinge()).sqrt();
    let (fall, rise) = (&modal.modes[0], &modal.modes[1]);
    close(fall.real, -a, 1e-9, "decaying");
    close(rise.real, a, 1e-9, "growing");
    close(rise.damping_ratio, -1.0, 1e-12, "unstable");
    assert_eq!((fall.imag, rise.imag), (0.0, 0.0));
}

/// A pose that is not an equilibrium is refused; a study runs a modal
/// analysis at every static equilibrium of its grid and tables the
/// frequencies.
#[test]
fn gates_and_the_modal_study() {
    let sys = pendulum(0.3);
    let state = position_ic(&sys, 0.0).unwrap();
    let err = modal_analysis(&sys, 0.0, &state).unwrap_err();
    assert_eq!(err.code, codes::NOT_IN_EQUILIBRIUM, "{err}");

    let mut sys = pendulum(0.3);
    sys.add_force(spring(5, 1, DriverSlot::Rotation, 30.0, 0.4)).unwrap();
    let study = Study {
        name: "modes".into(),
        analysis: Analysis::Modal { energy: false, lowest: None },
        output: TimeGrid::Times { times: vec![0.0, 1.0] },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    assert_eq!(result.frames.len(), 2);
    let w = ((M * G * L + 30.0) / i_hinge()).sqrt();
    for frame in &result.frames {
        assert_eq!(frame.modes.len(), 1);
        close(omega(&frame.modes[0]), w, 1e-9, "ω");
    }
    let csv = result.to_csv();
    let header: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
    let hz = header.iter().position(|h| *h == "mode1.hz").expect("mode columns");
    assert_eq!(header[hz + 1], "mode1.zeta");
    let row: Vec<f64> = csv.lines().nth(1).unwrap().split(',').map(|v| v.parse().unwrap()).collect();
    close(row[hz], w / TAU, 1e-9, "hz column");
    let text = serde_json::to_string(&result).unwrap();
    let back: StudyResult = serde_json::from_str(&text).unwrap();
    assert_eq!(back, result);
    let again: Study = serde_json::from_str(&serde_json::to_string(&study).unwrap()).unwrap();
    assert_eq!(again, study);
}


// ---------------------------------------------------------------------
// In motion: linearizations about steady motions.

/// The top's inertia about its centre of mass: across and about its axis.
const I_ACROSS: f64 = 0.05;
const I_AXIAL: f64 = 0.08;

/// An axisymmetric top on a spherical joint at the origin, its centre of
/// mass `l` along its axis (world Z; above the pivot when `l > 0`),
/// spinning at `spin` about that axis, gravity −Z.
fn top(l: f64, spin: f64) -> System {
    let mut body = part(
        2,
        M,
        DVec3::new(0.0, 0.0, l),
        DVec3::new(I_ACROSS, I_ACROSS, I_AXIAL),
        DVec3::ZERO,
        DQuat::IDENTITY,
    );
    body.angular_velocity = DVec3::new(0.0, 0.0, spin);
    jointed(
        "top",
        JointKind::Spherical,
        Some(DVec3::new(0.0, 0.0, -G)),
        body,
        (DQuat::IDENTITY, DQuat::IDENTITY),
    )
}

fn spinning(sys: &System, reference: ReferenceFrame) -> ModalAnalysis {
    let frame = dynamic_ic(sys, 0.0).unwrap();
    modal_analysis_in_motion(sys, &frame, reference).unwrap()
}

/// A top hanging below its pivot and spinning at Ω whirls forward and
/// backward at `ω = [I_aΩ ± √(I_a²Ω² + 4·I_t·mgl)]/(2·I_t)` (`I_t` across
/// the axis about the pivot): the Campbell diagram's two branches, split
/// by the gyroscopic coupling, meeting the pendulum's `√(mgl/I_t)` at
/// Ω = 0. The spin itself is unrestrained: two modes at 0 Hz.
#[test]
fn a_spinning_pendulum_whirls_forward_and_backward() {
    let l = 0.3;
    let i_t = I_ACROSS + M * l * l;
    for spin in [0.0, 10.0, 40.0, 150.0] {
        let modal = spinning(&top(-l, spin), ReferenceFrame::Inertial);
        assert_eq!(modal.modes.len(), 4, "Ω = {spin}: {:?}", modal.modes);
        let root = (I_AXIAL * I_AXIAL * spin * spin + 4.0 * i_t * M * G * l).sqrt();
        let backward = (root - I_AXIAL * spin) / (2.0 * i_t);
        let forward = (root + I_AXIAL * spin) / (2.0 * i_t);
        assert_eq!((modal.modes[0].frequency_hz, modal.modes[1].frequency_hz), (0.0, 0.0));
        for (mode, w) in modal.modes[2..].iter().zip([backward, forward]) {
            close(omega(mode), w, 1e-9, &format!("Ω = {spin}: whirl"));
            assert!(mode.damping_ratio.abs() < 1e-9, "Ω = {spin}: {mode:?}");
        }
    }
}

/// A top balanced on its pivot sleeps when `I_a²Ω² > 4·I_t·mgl`, with
/// nutation and precession at `[I_aΩ ± √(I_a²Ω² − 4·I_t·mgl)]/(2·I_t)`.
/// Below that speed it falls: `s = ±r + i·I_aΩ/(2·I_t)` with
/// `r = √(4·I_t·mgl − I_a²Ω²)/(2·I_t)`.
#[test]
fn a_top_sleeps_above_its_critical_spin() {
    let l = 0.2;
    let i_t = I_ACROSS + M * l * l;
    let critical = (4.0 * i_t * M * G * l).sqrt() / I_AXIAL;
    let fast = 1.5 * critical;
    let modal = spinning(&top(l, fast), ReferenceFrame::Inertial);
    let root = (I_AXIAL * I_AXIAL * fast * fast - 4.0 * i_t * M * G * l).sqrt();
    let precession = (I_AXIAL * fast - root) / (2.0 * i_t);
    let nutation = (I_AXIAL * fast + root) / (2.0 * i_t);
    for (mode, w) in modal.modes[2..].iter().zip([precession, nutation]) {
        close(mode.imag, w, 1e-9, "sleeping");
        assert!(mode.real.abs() < 1e-9 * w, "{mode:?}");
    }
    let slow = 0.6 * critical;
    let modal = spinning(&top(l, slow), ReferenceFrame::Inertial);
    let r = (4.0 * i_t * M * G * l - I_AXIAL * I_AXIAL * slow * slow).sqrt() / (2.0 * i_t);
    let b = I_AXIAL * slow / (2.0 * i_t);
    // The two share a frequency (|s| to rounding), so which comes first is
    // the rounding's: tell them by the sign of their real parts.
    let (settling, falling) = if modal.modes[2].real < modal.modes[3].real {
        (&modal.modes[2], &modal.modes[3])
    } else {
        (&modal.modes[3], &modal.modes[2])
    };
    close(falling.real, r, 1e-9, "growing");
    close(settling.real, -r, 1e-9, "decaying");
    close(falling.imag, b, 1e-9, "precessing");
    assert!(falling.damping_ratio < 0.0, "unstable: {falling:?}");
}

/// The pendulum's inertia about its centre of mass (hinge axis X, then Y, Z).
const PENDULUM_INERTIA: DVec3 = DVec3::new(0.03, 0.02, 0.006);

/// A vertical shaft (body 2) driven about world Z at `rate`, carrying a
/// pendulum (body 3) hinged on the shaft's axis about X, its centre of
/// mass `L` along its −Z, authored at hinge angle `theta` and turning
/// with the shaft; gravity −Z.
fn shaft_pendulum(rate: f64, theta: f64) -> System {
    let mut sys = System::new("shaft pendulum");
    sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    sys.add_body(ground()).unwrap();
    let mut shaft = part(2, 1.0, DVec3::ZERO, DVec3::new(0.01, 0.01, 0.02), DVec3::ZERO, DQuat::IDENTITY);
    shaft.angular_velocity = DVec3::new(0.0, 0.0, rate);
    sys.add_body(shaft).unwrap();
    let mut bob = part(3, M, DVec3::new(0.0, 0.0, -L), PENDULUM_INERTIA, DVec3::ZERO, DQuat::from_rotation_x(theta));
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

/// In the frame turning with a driven shaft, a pendulum hinged on it sees
/// `V = −mgL·cos θ − ½Ω²·(κ·sin²θ + I_z)` with `κ = I_y − I_z + mL²`.
/// Below `Ω²κ = mgL` it hangs and swings at `ω² = (mgL − Ω²κ)/I_h`. Above,
/// it rides out at `cos θ₀ = mgL/(Ω²κ)` and swings at
/// `ω² = Ω²κ·sin²θ₀/I_h` (`I_h = I_x + mL²`). The shaft is driven, so the
/// pendulum's swing is the only mode. A later instant of the same steady
/// motion gives the same frequency.
#[test]
fn a_pendulum_on_a_driven_shaft_in_the_shaft_frame() {
    let kappa = PENDULUM_INERTIA.y - PENDULUM_INERTIA.z + M * L * L;
    let i_h = PENDULUM_INERTIA.x + M * L * L;
    let critical = (M * G * L / kappa).sqrt();
    let shaft = ReferenceFrame::Body { body: BodyId(2) };

    let slow = 0.7 * critical;
    let modal = spinning(&shaft_pendulum(slow, 0.0), shaft);
    assert_eq!(modal.modes.len(), 1, "{:?}", modal.modes);
    close(omega(&modal.modes[0]), ((M * G * L - slow * slow * kappa) / i_h).sqrt(), 1e-9, "hanging");

    let fast = 1.8 * critical;
    let cos0 = M * G * L / (fast * fast * kappa);
    let theta0 = cos0.acos();
    let sys = shaft_pendulum(fast, theta0);
    let w = (fast * fast * kappa * (1.0 - cos0 * cos0) / i_h).sqrt();
    close(omega(&spinning(&sys, shaft).modes[0]), w, 1e-9, "riding out");
    let run = simulate(
        &sys,
        &[0.0, 0.25],
        &HhtSettings {
            error_tol: Some(1e-10),
            ..HhtSettings::default()
        },
    )
    .unwrap();
    let later = modal_analysis_in_motion(&sys, &run.frames[1], shaft).unwrap();
    close(omega(&later.modes[0]), w, 1e-6, "a quarter second on");
}

/// At rest, the linearization in motion is the static one: the same modes
/// through the forward dynamics instead of the loads. A reference frame on
/// a body the system lacks is refused.
#[test]
fn in_motion_at_rest_is_the_static_linearization() {
    let mut sys = pendulum(0.0);
    sys.add_force(spring(5, 1, DriverSlot::Rotation, 30.0, 0.4)).unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let rest: std::collections::BTreeMap<BodyId, Twist> =
        eq.state.order().iter().map(|id| (*id, Twist::default())).collect();
    let frame = forward_dynamics(&sys, 0.0, &eq.state, &rest).unwrap();
    let moving = modal_analysis_in_motion(&sys, &frame, ReferenceFrame::Inertial).unwrap();
    let still = modal_analysis(&sys, 0.0, &eq.state).unwrap();
    close(moving.modes[0].real, still.modes[0].real, 1e-9, "decay");
    close(moving.modes[0].imag, still.modes[0].imag, 1e-9, "frequency");
    let err = modal_analysis_in_motion(&sys, &frame, ReferenceFrame::Body { body: BodyId(9) }).unwrap_err();
    assert_eq!(err.code, codes::DANGLING_BODY);
}

/// A dynamic study with modes linearizes every output frame: the hanging
/// top's whirl stays put along its steady spin, and the study document
/// round-trips.
#[test]
fn a_dynamic_study_reports_the_whirl_on_every_frame() {
    let sys = top(-0.3, 40.0);
    let study = Study {
        name: "whirl".into(),
        analysis: Analysis::Dynamic {
            integrator: Integrator {
                error_tol: Some(1e-9),
                ..Integrator::default()
            },
            modes: Some(ReferenceFrame::Inertial),
            lowest: None,
        },
        output: TimeGrid::Uniform { start: 0.0, end: 0.2, step: 0.05 },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study).unwrap();
    let first: Vec<f64> = result.frames[0].modes.iter().map(|m| m.frequency_hz).collect();
    assert_eq!(first.len(), 4);
    for frame in &result.frames {
        for (mode, f) in frame.modes.iter().zip(&first) {
            close(mode.frequency_hz, *f, 1e-8, "steady whirl");
        }
    }
    assert!(result.to_csv().lines().next().unwrap().contains("mode4.hz"));
    let back: Study = serde_json::from_str(&serde_json::to_string(&study).unwrap()).unwrap();
    assert_eq!(back, study);
}


/// A point mass hung from a driven shaft by a universal joint (cross axes
/// along the shaft's X and the pendulum's Y) is a spherical pendulum the
/// shaft carries round. Two linearizations of the same steady motion are
/// both exact here:
/// - In the world frame, it swings at `ω₀ = √(g/L)` both ways, as if the
///   shaft were still. That takes the spin and carried-velocity terms.
/// - In the shaft's frame, Coriolis splits the swing to `|ω₀ − Ω|` and
///   `ω₀ + Ω`, still stable above `Ω = ω₀`, where the planar pendulum
///   above rides out. That takes the frame's rotation out.
#[test]
fn a_carried_spherical_pendulum_in_either_frame() {
    let w0 = (G / L).sqrt();
    for rate in [0.6 * w0, 1.7 * w0] {
        let mut sys = System::new("carried pendulum");
        sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
        sys.add_body(ground()).unwrap();
        let mut shaft = part(2, 1.0, DVec3::ZERO, DVec3::new(0.01, 0.01, 0.02), DVec3::ZERO, DQuat::IDENTITY);
        shaft.angular_velocity = DVec3::new(0.0, 0.0, rate);
        sys.add_body(shaft).unwrap();
        let mut bob = part(3, M, DVec3::new(0.0, 0.0, -L), DVec3::ZERO, DVec3::ZERO, DQuat::IDENTITY);
        bob.angular_velocity = DVec3::new(0.0, 0.0, rate);
        sys.add_body(bob).unwrap();
        marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
        marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
        marker(&mut sys, 3, 2, DVec3::ZERO, DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2));
        marker(&mut sys, 4, 3, DVec3::ZERO, DQuat::from_rotation_x(-std::f64::consts::FRAC_PI_2));
        joint(&mut sys, 1, JointKind::Revolute, 1, 2);
        joint(&mut sys, 2, JointKind::Universal, 3, 4);
        sys.add_driver(Driver {
            joint: JointId(1),
            slot: DriverSlot::Rotation,
            profile: DriverProfile::Constant { start: 0.0, rate },
        });
        let world = spinning(&sys, ReferenceFrame::Inertial);
        assert_eq!(world.modes.len(), 2, "{:?}", world.modes);
        for mode in &world.modes {
            close(omega(mode), w0, 1e-9, "world frame");
            assert!(mode.real.abs() < 1e-9, "{mode:?}");
        }
        let carried = spinning(&sys, ReferenceFrame::Body { body: BodyId(2) });
        let split = [(w0 - rate).abs(), w0 + rate];
        for (mode, w) in carried.modes.iter().zip(split) {
            close(mode.imag, w, 1e-9, "shaft frame");
            assert!(mode.real.abs() < 1e-9, "{mode:?}");
        }
    }
}

/// `count` bodies of mass `m` on slides along X, each joined to the next by
/// a spring of stiffness `k` (and the first to the ground by one, if
/// `fixed`).
fn spring_chain(count: usize, m: f64, k: f64, fixed: bool) -> System {
    spring_chain_along(count, m, k, fixed, DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2))
}

/// [`spring_chain`] with the slides' frames turned by `along_x` (onto X,
/// give or take rounding).
fn spring_chain_along(count: usize, m: f64, k: f64, fixed: bool, along_x: DQuat) -> System {
    let mut sys = System::new("spring chain");
    sys.add_body(ground()).unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, along_x);
    for i in 0..count {
        let id = i as u64 + 2;
        sys.add_body(part(id, m, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(0.1 * (i + 1) as f64, 0.0, 0.0), DQuat::IDENTITY))
            .unwrap();
        marker(&mut sys, 10 * id, id, DVec3::ZERO, along_x);
        joint(&mut sys, id, JointKind::Prismatic, 1, 10 * id);
        let previous = if i == 0 { 1 } else { 10 * (id - 1) };
        if i > 0 || fixed {
            sys.add_force(ForceElement::SpringDamper {
                id: ForceId(id),
                name: format!("spring{id}"),
                marker1: MarkerId(previous),
                marker2: MarkerId(10 * id),
                stiffness: k,
                damping: 0.0,
                free_length: 0.1,
                preload: 0.0,
            })
            .unwrap();
        }
    }
    sys
}

/// The lowest modes alone (`Linearization::lowest_modes`, shift-invert
/// Arnoldi) are the lowest of all the modes, and the chain's closed forms:
/// - 40 masses held by springs from a wall: `ω_j = 2·√(k/m)·sin((2j − 1)π/(2(2N + 1)))`;
/// - the same free of the wall: the rigid slide (two modes at 0 Hz), then
///   `ω_j = 2·√(k/m)·sin(jπ/(2N))`.
#[test]
fn lowest_modes_are_the_lowest_of_all() {
    let (n, m, k): (usize, f64, f64) = (40, 0.5, 2.0e3);
    let w0 = 2.0 * (k / m).sqrt();
    for fixed in [true, false] {
        let sys = spring_chain(n, m, k, fixed);
        let eq = static_equilibrium(&sys, 0.0, None).unwrap();
        let lin = linearize(&sys, 0.0, &eq.state).unwrap();
        let all = lin.modes().unwrap();
        let lowest = lin.lowest_modes(5).unwrap();
        assert_eq!(lowest.len(), 5);
        let exact: Vec<f64> = if fixed {
            (1..=5).map(|j| w0 * ((2 * j - 1) as f64 * PI / (2.0 * (2 * n + 1) as f64)).sin()).collect()
        } else {
            [0.0, 0.0].into_iter().chain((1..=3).map(|j| w0 * (j as f64 * PI / (2.0 * n as f64)).sin())).collect()
        };
        for ((low, every), w) in lowest.iter().zip(&all).zip(&exact) {
            close(omega(low), *w, 1e-10, "closed form");
            close(low.frequency_hz, every.frequency_hz, 1e-10, "as all the modes give it");
            if *w > 0.0 {
                // The same shape, but for its sign: where two entries tie for
                // the largest, the rounding picks the one made positive.
                let along = |m: &Mode| -> Vec<f64> { m.shape.values().map(|s| s.real.linear.x).collect() };
                let (a, b) = (along(low), along(every));
                let sign = a.iter().zip(&b).map(|(x, y)| x * y).sum::<f64>().signum();
                let worst = a.iter().zip(&b).map(|(x, y)| (x - sign * y).abs()).fold(0.0_f64, f64::max);
                assert!(worst < 1e-8, "{fixed}: shape at {} Hz off by {worst:e}", low.frequency_hz);
            }
        }
    }
    // A modal study asks for them with `lowest`; in motion too.
    let sys = spring_chain(n, m, k, true);
    let study: Study = serde_json::from_str(
        r#"{"name":"lowest","analysis":{"kind":"modal","lowest":3},"output":{"grid":"times","times":[0.0]},"reactions":false}"#,
    )
    .unwrap();
    assert!(serde_json::to_string(&study).unwrap().contains(r#""lowest":3"#));
    let frame = &run_study(&sys, &study).unwrap().frames[0];
    assert_eq!(frame.modes.len(), 3);
    close(omega(&frame.modes[2]), w0 * (5.0 * PI / (2.0 * (2 * n + 1) as f64)).sin(), 1e-10, "third, in a study");
    let whirl = top(-0.3, 40.0);
    let in_motion = |lowest: Option<usize>| {
        let study = Study {
            name: "whirl".into(),
            analysis: Analysis::Dynamic {
                integrator: Integrator::default(),
                modes: Some(ReferenceFrame::Inertial),
                lowest,
            },
            output: TimeGrid::Times { times: vec![0.0] },
            measures: Vec::new(),
            reactions: false,
        };
        run_study(&whirl, &study).unwrap().frames[0].modes.clone()
    };
    let (all, one) = (in_motion(None), in_motion(Some(1)));
    assert_eq!(one.len(), 1);
    assert_eq!(one[0].frequency_hz, all[0].frequency_hz);
}

/// Rounding in the slides' frames (`sin(π/4)` and `cos(π/4)` an ulp apart,
/// as another platform's `libm` may give them) leaves the direction each
/// slide frees free (cad-rs/mbd#3). Scaled up as the least squares
/// equilibrate the columns of `J`, the few ulps those columns carry would
/// pin the multipliers at the load's rounding over them: reactions of
/// thousands of newtons where there are none, and a linearization refused
/// as out of balance. Here:
/// - each slide carries its body's weight across it (none without
///   gravity), also where a redundant slide on the first body (on frames
///   without the rounding) sends the multipliers to the dense path;
/// - that pair shares all five directions a slide holds, as statically
///   indeterminate;
/// - the chain linearizes to its closed form.
#[test]
fn rounding_in_a_slide_frame_leaves_it_free() {
    let (n, m, k, g): (usize, f64, f64, f64) = (40, 0.5, 2.0e3, 9.81);
    let w1 = 2.0 * (k / m).sqrt() * (PI / (2.0 * (2 * n + 1) as f64)).sin();
    let exact = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    let ulps = |x: f64, by: i64| f64::from_bits((x.to_bits() as i64 + by) as u64);
    for (dy, dw) in [(0, 1), (1, 0), (-1, 1)] {
        let along_x = DQuat::from_xyzw(0.0, ulps(exact.y, dy), 0.0, ulps(exact.w, dw));
        for (gravity, redundant) in [(false, false), (true, false), (true, true)] {
            let mut sys = spring_chain_along(n, m, k, true, along_x);
            sys.gravity = gravity.then_some(DVec3::new(0.0, -g, 0.0));
            if redundant {
                marker(&mut sys, 3, 1, DVec3::ZERO, exact);
                marker(&mut sys, 21, 2, DVec3::ZERO, exact);
                joint(&mut sys, 1000, JointKind::Prismatic, 3, 21);
            }
            let what = format!("{dy}/{dw} ulps, gravity {gravity}, redundant {redundant}");
            let eq = static_equilibrium(&sys, 0.0, None).unwrap();
            let weight = if gravity { m * g } else { 0.0 };
            let largest = eq.multipliers.iter().fold(0.0_f64, |s, (_, l)| s.max(l.abs()));
            assert!(largest <= weight + 1e-9, "{what}: a multiplier of {largest:e}");
            let mut held = vec![DVec3::ZERO; n];
            for r in reactions(&sys, eq.time, &eq.state, &eq.multipliers).unwrap() {
                let EquationOwner::Joint(JointId(id)) = r.owner else { panic!("{:?}", r.owner) };
                held[if id == 1000 { 0 } else { id as usize - 2 }] += r.force_on_j;
                let shared = if redundant && (id == 2 || id == 1000) { 5 } else { 0 };
                assert_eq!(r.indeterminate.len(), shared, "{what}: joint {id}");
            }
            for (i, f) in held.iter().enumerate() {
                close_v(*f, DVec3::new(0.0, weight, 0.0), 1e-9, &format!("{what}: body {}", i + 2));
            }
            let lowest = linearize(&sys, 0.0, &eq.state).unwrap().lowest_modes(1).unwrap();
            close(omega(&lowest[0]), w1, 1e-10, &what);
        }
    }
}

/// A slide axis a hair off its line, as CAD data carries it (1e-12 to
/// 1e-8 rad: more than rounding, too little to hold anything). The
/// multipliers are what the joints carry released at rest, the balance
/// weighed by inertia, so the springs' residual along a coordinate the
/// slides hold only through the hair is not scaled up over it. A least
/// squares that weighed each coordinate's equation alike reported 0.89 N
/// where there is none at 1e-12 and refused the linearization. Here:
/// - each slide carries its body's weight across its line (none without
///   gravity), also with a redundant twin on the true line;
/// - that pair shares all five directions a slide holds, as statically
///   indeterminate, as the five dependent rows say;
/// - the chain linearizes to its closed form.
#[test]
fn a_slide_a_hair_off_its_line() {
    let (n, m, k, g): (usize, f64, f64, f64) = (40, 0.5, 2.0e3, 9.81);
    let w1 = 2.0 * (k / m).sqrt() * (PI / (2.0 * (2 * n + 1) as f64)).sin();
    let exact = DQuat::from_rotation_y(std::f64::consts::FRAC_PI_2);
    for tilt in [1.0e-12, 1.0e-10, 1.0e-8] {
        let along_x = DQuat::from_rotation_z(tilt) * exact;
        // Past the rank test's 1e-9 a twin is a second slide, which locks
        // the body.
        let twins: &[bool] = if tilt < 1.0e-9 { &[false, true] } else { &[false] };
        for (gravity, redundant) in [(false, false)].into_iter().chain(twins.iter().map(|&r| (true, r))) {
            let mut sys = spring_chain_along(n, m, k, true, along_x);
            sys.gravity = gravity.then_some(DVec3::new(0.0, -g, 0.0));
            if redundant {
                marker(&mut sys, 3, 1, DVec3::ZERO, exact);
                marker(&mut sys, 21, 2, DVec3::ZERO, exact);
                joint(&mut sys, 1000, JointKind::Prismatic, 3, 21);
            }
            let what = format!("tilt {tilt:e}, gravity {gravity}, redundant {redundant}");
            let eq = static_equilibrium(&sys, 0.0, None).unwrap();
            assert_eq!(eq.redundant.len(), if redundant { 5 } else { 0 }, "{what}");
            let weight = if gravity { m * g } else { 0.0 };
            let largest = eq.multipliers.iter().fold(0.0_f64, |s, (_, l)| s.max(l.abs()));
            assert!(largest <= weight + 1e-9, "{what}: a multiplier of {largest:e}");
            let mut held = vec![DVec3::ZERO; n];
            for r in reactions(&sys, eq.time, &eq.state, &eq.multipliers).unwrap() {
                let EquationOwner::Joint(JointId(id)) = r.owner else { panic!("{:?}", r.owner) };
                held[if id == 1000 { 0 } else { id as usize - 2 }] += r.force_on_j;
                let shared = if redundant && (id == 2 || id == 1000) { 5 } else { 0 };
                assert_eq!(r.indeterminate.len(), shared, "{what}: joint {id}");
            }
            // Across the line: (−sin δ, cos δ)·m·g·cos δ.
            for (i, f) in held.iter().enumerate() {
                let at = format!("{what}: body {}", i + 2);
                close(f.y, weight, 1e-9, &at);
                assert!(f.x.abs() <= 2.0 * weight * tilt + 1e-12 && f.z.abs() <= 1e-12, "{at}: {f:?}");
            }
            let lowest = linearize(&sys, 0.0, &eq.state).unwrap().lowest_modes(1).unwrap();
            close(omega(&lowest[0]), w1, 1e-10, &what);
        }
    }
}
