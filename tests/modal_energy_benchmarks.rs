//! Tier A benchmarks of the modal energy distribution (Adams/Linear's
//! `KINETIC`, `STRAIN` and `DISSIPAT` tables) against closed forms:
//! - a sprung, damped pendulum: gravity's and the spring's strain
//!   `mgL : k`, the damper's dissipation, the link's kinetic energy split
//!   into its centre of mass's swing and its turn;
//! - the same pendulum held off its hanging pose by a preloaded spring:
//!   `mgL·cos θ : k`, whatever the link's origin;
//! - an inverted pendulum a spring holds up: gravity's negative share;
//! - two masses on springs and non-proportional dampers: each element's
//!   `k·|Δx|²` and `c·|Δx|²` from the mode's own shape;
//! - a slider held across by a stretched spring: the spring's geometric
//!   stiffness `T/l` is its own strain;
//! - the gates: a free spin, an undamped mode, another system's analysis,
//!   the document.

mod common;

use std::f64::consts::FRAC_PI_2;

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

/// The modes and their energy about the equilibrium found from the
/// authored pose.
fn energy(sys: &System) -> (ModalAnalysis, Vec<ModeEnergy>) {
    let eq = static_equilibrium(sys, 0.0, None).unwrap();
    let modal = modal_analysis(sys, eq.time, &eq.state).unwrap();
    let energy = energy_distribution(sys, &eq.state, &modal).unwrap();
    assert_eq!(energy.len(), modal.modes.len());
    for e in &energy {
        let kinetic: f64 = e.kinetic.values().map(|k| k.total).sum();
        close(kinetic, 1.0, 1e-12, "the bodies' kinetic shares");
        for shares in [&e.strain, &e.dissipation].into_iter().flatten() {
            let sum = shares.gravity + shares.elements.values().sum::<f64>();
            close(sum, 1.0, 1e-12, "the loads' shares");
        }
    }
    (modal, energy)
}

fn hinge_spring(id: u64, k: f64, c: f64, free: f64) -> ForceElement {
    ForceElement::JointSpringDamper {
        id: ForceId(id),
        name: format!("spring{id}"),
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        stiffness: k,
        damping: c,
        free_value: free,
        preload: 0.0,
    }
}

/// The benchmark pendulum with its link's origin at `origin` (world, the
/// authored hanging pose): the hinge at the world origin and the centre
/// of mass `L` below it whatever the origin.
fn pendulum_from(origin: DVec3) -> System {
    let rod = link(DVec3::new(0.0, -L, 0.0) - origin, origin, DQuat::IDENTITY);
    let mut sys = System::new("pendulum");
    sys.gravity = down();
    sys.add_body(ground()).unwrap();
    sys.add_body(rod).unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, -origin, DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Revolute, 1, 2);
    sys
}

/// A hanging pendulum with a damped torsion spring free at 0 stores
/// `mgL·θ²/2` in gravity and `k·θ²/2` in the spring, and only the spring's
/// damper dissipates. The link's kinetic energy is its centre of mass's
/// swing along x, `mL²`, and its turn about Z, `I_zz`, of `I_O = I_zz + mL²`.
/// The link's origin does not matter.
#[test]
fn a_sprung_pendulum_shares_its_strain_between_gravity_and_spring() {
    let (k, c) = (30.0, 0.4);
    let weight = M * G * L;
    for origin in [DVec3::ZERO, DVec3::new(0.25, -0.1, 0.05)] {
        let mut sys = pendulum_from(origin);
        sys.add_force(hinge_spring(5, k, c, 0.0)).unwrap();
        let (_, energy) = energy(&sys);
        let e = &energy[0];
        let strain = e.strain.as_ref().unwrap();
        close(strain.gravity, weight / (weight + k), 1e-8, "gravity's strain");
        close(strain.elements[&ForceId(5)], k / (weight + k), 1e-8, "the spring's strain");
        let dissipation = e.dissipation.as_ref().unwrap();
        assert_eq!(dissipation.gravity, 0.0);
        close(dissipation.elements[&ForceId(5)], 1.0, 1e-12, "the damper's dissipation");
        let link = e.kinetic[&BodyId(2)];
        close(link.translation.x, M * L * L / i_hinge(), 1e-9, "the swing");
        close(link.rotation[2], IZZ / i_hinge(), 1e-9, "the turn");
        for small in [link.translation.y, link.translation.z, link.rotation[0], link.rotation[1]] {
            assert!(small.abs() < 1e-9, "{link:?}");
        }
    }
}

/// A spring free at `θ₀` holds the pendulum off its hanging pose, at
/// `mgL·sin θ = k·(θ₀ − θ)`. Neither load is in balance alone there, so
/// their strain is taken along the coasting motion, which for one degree
/// of freedom is the swing at a steady rate: `mgL·cos θ` and `k`. The
/// link's origin, off the hinge or on it, does not change that.
#[test]
fn a_preloaded_pendulum_shares_its_strain_along_the_swing() {
    let (k, free) = (3.0, 0.8);
    for origin in [DVec3::ZERO, DVec3::new(0.3, 0.2, 0.0), DVec3::new(-0.2, -1.1, 0.4)] {
        let mut sys = pendulum_from(origin);
        sys.add_force(hinge_spring(5, k, 0.0, free)).unwrap();
        let eq = static_equilibrium(&sys, 0.0, None).unwrap();
        let theta = eq.state.joint_angle(JointId(1)).unwrap();
        close(M * G * L * theta.sin(), k * (free - theta), 1e-9, "the equilibrium");
        let modal = modal_analysis(&sys, eq.time, &eq.state).unwrap();
        let energy = energy_distribution(&sys, &eq.state, &modal).unwrap();
        let gravity = M * G * L * theta.cos();
        let strain = energy[0].strain.as_ref().unwrap();
        close(strain.gravity, gravity / (gravity + k), 1e-8, &format!("gravity's strain, origin {origin}"));
        close(strain.elements[&ForceId(5)], k / (gravity + k), 1e-8, "the spring's strain");
        assert!(energy[0].dissipation.is_none(), "nothing damps it");
    }
}

/// Upside down, gravity takes `mgL` back from the spring that holds the
/// pendulum up: its share is negative, the spring's above one.
#[test]
fn an_inverted_pendulum_held_up_by_a_spring_has_a_negative_gravity_share() {
    let k = 40.0;
    let weight = M * G * L;
    let mut sys = pendulum_from(DVec3::ZERO);
    sys.bodies.get_mut(&BodyId(2)).unwrap().rotation = DQuat::from_rotation_z(std::f64::consts::PI);
    sys.add_force(hinge_spring(5, k, 0.0, std::f64::consts::PI)).unwrap();
    let (_, energy) = energy(&sys);
    let strain = energy[0].strain.as_ref().unwrap();
    close(strain.gravity, -weight / (k - weight), 1e-8, "gravity's share");
    close(strain.elements[&ForceId(5)], k / (k - weight), 1e-8, "the spring's share");
}

fn spring_damper(id: u64, m1: u64, m2: u64, k: f64, c: f64, free: f64) -> ForceElement {
    ForceElement::SpringDamper {
        id: ForceId(id),
        name: format!("spring{id}"),
        marker1: MarkerId(m1),
        marker2: MarkerId(m2),
        stiffness: k,
        damping: c,
        free_length: free,
        preload: 0.0,
    }
}

/// Two masses sliding along X: the ground, spring 1 (`k1`, `c1`), mass 1,
/// spring 2 (`k2`, `c2`), mass 2, the springs at their free lengths.
/// Damping not proportional to stiffness makes the shapes complex. Each
/// element stores `k·|Δx|²` and dissipates `c·|Δx|²` of the shape's
/// stretch of it, and each mass carries `m·|x|²`.
#[test]
fn two_masses_share_their_energy_element_by_element() {
    let (m1, m2, k1, k2, c1, c2) = (1.5, 0.7, 400.0, 250.0, 3.0, 0.2);
    let along_x = DQuat::from_rotation_y(FRAC_PI_2);
    let mut sys = System::new("two masses");
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, m1, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(1.0, 0.0, 0.0), DQuat::IDENTITY))
        .unwrap();
    sys.add_body(part(3, m2, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(2.2, 0.0, 0.0), DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, along_x);
    marker(&mut sys, 2, 2, DVec3::ZERO, along_x);
    marker(&mut sys, 3, 1, DVec3::ZERO, along_x);
    marker(&mut sys, 4, 3, DVec3::ZERO, along_x);
    joint(&mut sys, 1, JointKind::Prismatic, 1, 2);
    joint(&mut sys, 2, JointKind::Prismatic, 3, 4);
    sys.add_force(spring_damper(11, 1, 2, k1, c1, 1.0)).unwrap();
    sys.add_force(spring_damper(12, 2, 4, k2, c2, 1.2)).unwrap();
    let (modal, energy) = energy(&sys);
    assert_eq!(modal.modes.len(), 2);
    for (mode, e) in modal.modes.iter().zip(&energy) {
        assert!(mode.imag > 0.0, "oscillating");
        let x = |b: u64| {
            let s = mode.shape[&BodyId(b)];
            (s.real.linear.x, s.imag.linear.x)
        };
        let (x1, x2) = (x(2), x(3));
        let sq = |(re, im): (f64, f64)| re * re + im * im;
        let stretch = (x2.0 - x1.0, x2.1 - x1.1);
        assert!(stretch.1.abs() > 1e-4 * stretch.0.abs(), "a complex shape: {x1:?} {x2:?}");
        let strain = [k1 * sq(x1), k2 * sq(stretch)];
        let spent = [c1 * sq(x1), c2 * sq(stretch)];
        let strain_share = e.strain.as_ref().unwrap();
        let spent_share = e.dissipation.as_ref().unwrap();
        for (id, (s, d)) in [11, 12].into_iter().zip(strain.iter().zip(&spent)) {
            close(strain_share.elements[&ForceId(id)], s / (strain[0] + strain[1]), 1e-8, "strain");
            close(spent_share.elements[&ForceId(id)], d / (spent[0] + spent[1]), 1e-8, "dissipation");
        }
        let moving = [m1 * sq(x1), m2 * sq(x2)];
        for (b, t) in [2, 3].into_iter().zip(moving) {
            let share = e.kinetic[&BodyId(b)];
            close(share.total, t / (moving[0] + moving[1]), 1e-9, "kinetic");
            close(share.translation.x, share.total, 1e-12, "all along x");
        }
    }
}

/// A slider on X with an axial spring `k_a` at its free length, and a
/// spring across it, along Y to a ground point `l` below, stretched to a
/// tension `T`. The stretched spring resists the slide through its turn
/// alone, `T/l`: its geometric stiffness is its own strain.
#[test]
fn a_stretched_spring_across_a_slider_stores_its_geometric_stiffness() {
    let (m, k_a, k_b, l, stretch) = (2.0, 50.0, 80.0, 0.5, 0.1);
    let tension = k_b * stretch;
    let along_x = DQuat::from_rotation_y(FRAC_PI_2);
    let mut sys = System::new("slider");
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, m, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(1.0, 0.0, 0.0), DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, along_x);
    marker(&mut sys, 2, 2, DVec3::ZERO, along_x);
    marker(&mut sys, 3, 1, DVec3::new(1.0, -l, 0.0), DQuat::IDENTITY);
    joint(&mut sys, 1, JointKind::Prismatic, 1, 2);
    sys.add_force(spring_damper(11, 1, 2, k_a, 0.0, 1.0)).unwrap();
    sys.add_force(spring_damper(12, 3, 2, k_b, 0.0, l - stretch)).unwrap();
    let (modal, energy) = energy(&sys);
    let across = tension / l;
    close(modal.modes[0].frequency_hz * std::f64::consts::TAU, ((k_a + across) / m).sqrt(), 1e-9, "ω");
    let strain = energy[0].strain.as_ref().unwrap();
    close(strain.elements[&ForceId(11)], k_a / (k_a + across), 1e-8, "the axial spring");
    close(strain.elements[&ForceId(12)], across / (k_a + across), 1e-8, "the spring across");
}

/// A free spin stores nothing and dissipates nothing; an undamped swing
/// dissipates nothing; another system's analysis is refused; the shares
/// serialize.
#[test]
fn energy_gates_and_document() {
    // A spherical pendulum: two swings, and the free spin about Y at 0 Hz.
    let rod = link(DVec3::new(0.0, -L, 0.0), DVec3::ZERO, DQuat::IDENTITY);
    let sys = jointed("spherical", JointKind::Spherical, down(), rod, (DQuat::IDENTITY, DQuat::IDENTITY));
    let (modal, energy) = energy(&sys);
    for (mode, e) in modal.modes.iter().zip(&energy) {
        if mode.frequency_hz == 0.0 {
            assert!(e.strain.is_none() && e.dissipation.is_none(), "{e:?}");
            close(e.kinetic[&BodyId(2)].rotation[1], 1.0, 1e-9, "the spin turns it about Y");
        } else {
            close(e.strain.as_ref().unwrap().gravity, 1.0, 1e-12, "gravity stores the swing");
            assert!(e.dissipation.is_none(), "undamped");
        }
    }
    let back: Vec<ModeEnergy> = serde_json::from_str(&serde_json::to_string(&energy).unwrap()).unwrap();
    assert_eq!(back, energy);

    // The spherical pendulum's swings are not the hinged one's motions,
    // and the two masses are other bodies.
    let hinged = pendulum(0.0);
    let eq = static_equilibrium(&hinged, 0.0, None).unwrap();
    assert_eq!(energy_distribution(&hinged, &eq.state, &modal).unwrap_err().code, codes::STATE_MISMATCH);
    let mut more = hinged.clone();
    more.add_body(part(3, 1.0, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(0.0, -2.0, 0.0), DQuat::IDENTITY))
        .unwrap();
    marker(&mut more, 3, 2, DVec3::new(0.0, -1.0, 0.0), DQuat::IDENTITY);
    marker(&mut more, 4, 3, DVec3::new(0.0, 1.0, 0.0), DQuat::IDENTITY);
    joint(&mut more, 2, JointKind::Revolute, 3, 4);
    let more_eq = static_equilibrium(&more, 0.0, None).unwrap();
    let hinged_modal = modal_analysis(&hinged, eq.time, &eq.state).unwrap();
    assert_eq!(
        energy_distribution(&more, &more_eq.state, &hinged_modal).unwrap_err().code,
        codes::STATE_MISMATCH
    );
}

/// A modal study with `energy` puts each mode's energy distribution on
/// every frame, as `energy_distribution` gives it there, and tables it:
/// `mode{k}.kinetic.b{id}`, `mode{k}.strain.{gravity,e{id}}` and
/// `mode{k}.dissipation.e{id}`, `NaN` for a mode that stores nothing.
/// Without `energy` there is none, and the document reads as before.
#[test]
fn a_modal_study_shares_out_the_energy() {
    let (k, c) = (30.0, 0.4);
    let weight = M * G * L;
    let mut sys = pendulum_from(DVec3::ZERO);
    sys.add_force(hinge_spring(5, k, c, 0.0)).unwrap();
    let study = |energy| Study {
        name: "modes".into(),
        analysis: Analysis::Modal { energy, lowest: None },
        output: TimeGrid::Times { times: vec![0.0, 1.0] },
        measures: Vec::new(),
        reactions: false,
    };
    let result = run_study(&sys, &study(true)).unwrap();
    for frame in &result.frames {
        assert_eq!(frame.mode_energy.len(), frame.modes.len());
        let strain = frame.mode_energy[0].strain.as_ref().unwrap();
        close(strain.gravity, weight / (weight + k), 1e-8, "gravity's strain");
    }
    let (_, direct) = energy(&sys);
    assert_eq!(result.frames[0].mode_energy, direct);

    let csv = result.to_csv();
    let header: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
    let row: Vec<f64> = csv.lines().nth(1).unwrap().split(',').map(|v| v.parse().unwrap()).collect();
    let zeta = header.iter().position(|h| *h == "mode1.zeta").expect("mode columns");
    assert_eq!(
        header[zeta + 1..zeta + 5],
        ["mode1.kinetic.b2", "mode1.strain.gravity", "mode1.strain.e5", "mode1.dissipation.e5"]
    );
    let e = &direct[0];
    let (strain, dissipation) = (e.strain.as_ref().unwrap(), e.dissipation.as_ref().unwrap());
    assert_eq!(
        row[zeta + 1..zeta + 5],
        [
            e.kinetic[&BodyId(2)].total,
            strain.gravity,
            strain.elements[&ForceId(5)],
            dissipation.elements[&ForceId(5)]
        ]
    );
    let back: StudyResult = serde_json::from_str(&serde_json::to_string(&result).unwrap()).unwrap();
    assert_eq!(back, result);

    let plain = run_study(&sys, &study(false)).unwrap();
    assert!(plain.frames.iter().all(|f| f.mode_energy.is_empty() && f.modes.len() == 1));
    assert!(!plain.to_csv().contains("mode1.kinetic"));
    assert_eq!(serde_json::to_string(&study(false).analysis).unwrap(), r#"{"kind":"modal"}"#);
    assert_eq!(serde_json::to_string(&study(true).analysis).unwrap(), r#"{"kind":"modal","energy":true}"#);
    assert_eq!(serde_json::from_str::<Analysis>(r#"{"kind":"modal"}"#).unwrap(), Analysis::Modal { energy: false, lowest: None });

    // The spherical pendulum's free spin stores nothing: NaN in its row.
    let rod = link(DVec3::new(0.0, -L, 0.0), DVec3::ZERO, DQuat::IDENTITY);
    let spherical = jointed("spherical", JointKind::Spherical, down(), rod, (DQuat::IDENTITY, DQuat::IDENTITY));
    let result = run_study(&spherical, &study(true)).unwrap();
    let frame = &result.frames[0];
    let spin = frame.modes.iter().position(|m| m.frequency_hz == 0.0).expect("the free spin");
    assert!(frame.mode_energy[spin].strain.is_none());
    let csv = result.to_csv();
    let header: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
    let row: Vec<f64> = csv.lines().nth(1).unwrap().split(',').map(|v| v.parse().unwrap()).collect();
    let column = |name: String| row[header.iter().position(|h| *h == name).unwrap()];
    assert!(column(format!("mode{}.strain.gravity", spin + 1)).is_nan());
    close(column(format!("mode{}.kinetic.b2", spin + 1)), 1.0, 1e-12, "one body moves");
}
