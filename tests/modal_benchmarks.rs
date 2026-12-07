//! Tier A benchmarks of the modal analysis (Adams/Linear): closed forms
//! for linearizations about static equilibria, as follows.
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
        analysis: Analysis::Modal,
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

