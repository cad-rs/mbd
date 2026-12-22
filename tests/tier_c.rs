//! Tier C (roadmap §6): `simulate` against MuJoCo on the same systems
//! (MJCF export, `tests/tier_c/README.md`). A different formulation
//! (minimal coordinates) and integrator (RK4): agreement at tolerance level
//! is the cross-check. The contact cases are also run against Project
//! Chrono's penalty (SMC) contact. The references are committed, `cargo
//! test` never runs MuJoCo or Chrono.

#[path = "tier_c/cases.rs"]
mod cases;

use std::path::PathBuf;

use glam::{DQuat, DVec3};
use multibody::*;

use cases::Reference;

fn load(name: &str) -> Reference {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("tests/tier_c/{name}.json"));
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e} — see tests/tier_c/README.md", path.display()));
    serde_json::from_str(&text).unwrap()
}

/// Every case exports to MJCF.
#[test]
fn tier_c_cases_export() {
    for case in cases::all() {
        let xml = write_mjcf(&case.system)
            .unwrap_or_else(|e| panic!("{}: {e}", case.name));
        assert!(
            xml.contains("<mujoco") && xml.contains("</mujoco>"),
            "{}",
            case.name
        );
    }
}

/// Body poses and energy against MuJoCo over every case's horizon, with
/// this crate at a 1e-10 local tolerance (observed, MuJoCo 4.0.1 RK4 at
/// 0.1 ms: ≤ 2.5e-6 m, ≤ 8.9e-5 rad — the slender spatial-chain link
/// spinning about its own axis —, ≤ 1.4e-6 J; the limits in `cases.rs` keep
/// ≥ 4x headroom). The rubbing pendulum is the exception: its two engines
/// regularize Coulomb friction differently, so its limits are set by that
/// (`cases.rs`), and the friction itself is checked against closed forms in
/// `tests/friction_benchmarks.rs`.
#[test]
fn tier_c_matches_mujoco() {
    let mut failures = Vec::new();
    for case in cases::all() {
        let reference = load(case.name);
        let d = deviation(&case, &reference);
        println!("{}: {} ({})", case.name, d.describe("MuJoCo"), reference.source);
        if d.position >= case.limits.0 || d.rotation >= case.limits.1 || d.energy >= case.energy_limit {
            failures.push(format!("{}: {}", case.name, d.describe("MuJoCo")));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// Body poses and energy against Project Chrono over every case its scene
/// can carry (`cases::chrono_scene`; joint friction it cannot), this crate
/// again at a 1e-10 local tolerance, to the same limits as MuJoCo. Chrono
/// is a third formulation, with maximal coordinates like this crate's but
/// its own index-3 HHT integrator (50 µs) and joint and spring elements.
/// Chrono and MuJoCo agree with each other to ≤ 1.5e-7 m, 5.6e-6 rad and
/// 8.9e-7 J, closer than either does with this crate (observed against
/// Chrono 10.0.0: ≤ 2.6e-6 m, 9.4e-5 rad, 1.4e-6 J, the same as against
/// MuJoCo), so the limits bound this crate's integration error
/// (`tests/tier_c/README.md`).
#[test]
fn tier_c_matches_chrono() {
    let mut failures = Vec::new();
    for case in cases::all().into_iter().filter(|c| c.chrono) {
        let reference = load(&format!("chrono/{}", case.name));
        let d = deviation(&case, &reference);
        println!("{}: {} ({})", case.name, d.describe("Chrono"), reference.source);
        if d.position >= case.limits.0 || d.rotation >= case.limits.1 || d.energy >= case.energy_limit {
            failures.push(format!("{}: {}", case.name, d.describe("Chrono")));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// The worst deviations of this crate's run of a case from a reference
/// over its output times — body-origin position (m), orientation (rad),
/// total energy (J) — and each side's worst energy drift from its start.
struct Deviation {
    position: f64,
    rotation: f64,
    energy: f64,
    drift_ours: f64,
    drift_theirs: f64,
}

impl Deviation {
    fn describe(&self, engine: &str) -> String {
        format!(
            "worst |Δ| position {:.2e} m, rotation {:.2e} rad, energy {:.2e} J; energy drift ours {:.1e} / {engine} {:.1e} J",
            self.position, self.rotation, self.energy, self.drift_ours, self.drift_theirs
        )
    }
}

/// Runs a case at a 1e-10 local tolerance on the reference's output times
/// and measures [`Deviation`].
fn deviation(case: &cases::Case, reference: &Reference) -> Deviation {
    let settings = HhtSettings {
        error_tol: Some(1e-10),
        ..HhtSettings::default()
    };
    deviation_of(case, reference, &simulate(&case.system, &reference.times, &settings).unwrap())
}

/// [`Deviation`] of a run of a case from a reference.
fn deviation_of(case: &cases::Case, reference: &Reference, sim: &Simulation) -> Deviation {
    let mut d = Deviation {
        position: 0.0,
        rotation: 0.0,
        energy: 0.0,
        drift_ours: 0.0,
        drift_theirs: 0.0,
    };
    let e0_ours = energy(&case.system, &sim.frames[0].state, &sim.frames[0].velocity)
        .unwrap()
        .total();
    let e0_theirs = reference.energy[0][0] + reference.energy[0][1];
    for (k, frame) in sim.frames.iter().enumerate() {
        for (name, samples) in &reference.bodies {
            let id: u64 = name[1..].parse().unwrap();
            let s = &samples[k];
            let (p, r) = frame.state.body_pose(BodyId(id)).unwrap();
            d.position = d.position.max((p - DVec3::new(s[0], s[1], s[2])).length());
            let theirs = DQuat::from_xyzw(s[4], s[5], s[6], s[3]);
            let turn = r.inverse() * theirs;
            d.rotation = d.rotation.max(2.0 * turn.xyz().length().atan2(turn.w.abs()));
        }
        let e = energy(&case.system, &frame.state, &frame.velocity).unwrap().total();
        let theirs = reference.energy[k][0] + reference.energy[k][1];
        d.energy = d.energy.max((e - theirs).abs());
        d.drift_ours = d.drift_ours.max((e - e0_ours).abs());
        d.drift_theirs = d.drift_theirs.max((theirs - e0_theirs).abs());
    }
    d
}

/// Every case of [`tier_c_matches_mujoco`] run by Dormand–Prince 5(4)
/// instead (`simulate_runge_kutta`, the same 1e-10 tolerance), to the same
/// limits: the index-1 form with its projections reaches the same motion
/// as the index-3 HHT-α. Observed: see `tests/tier_c/README.md`.
#[test]
fn tier_c_runge_kutta_matches_mujoco() {
    let settings = RungeKuttaSettings {
        error_tol: Some(1e-10),
        ..RungeKuttaSettings::default()
    };
    let mut failures = Vec::new();
    for case in cases::all() {
        let reference = load(case.name);
        let sim = simulate_runge_kutta(&case.system, &reference.times, &settings).unwrap();
        let d = deviation_of(&case, &reference, &sim);
        println!(
            "{}: {} in {} steps ({} evaluations)",
            case.name,
            d.describe("MuJoCo"),
            sim.stats.steps,
            sim.stats.evaluations
        );
        if d.position >= case.limits.0 || d.rotation >= case.limits.1 || d.energy >= case.energy_limit {
            failures.push(format!("{}: {}", case.name, d.describe("MuJoCo")));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// The modes about a static equilibrium against MuJoCo's linearization of
/// the same pose (`cases::modal_cases`, `run_mujoco_modal.py`). MuJoCo
/// works in minimal coordinates with its own mass matrix, differences its
/// inverse dynamics and solves with LAPACK, so the coordinates, the
/// differentiation and the eigen solver are all independent of this
/// crate's. Every eigenvalue is matched to the nearest reference one. The
/// deviation is relative to the spectral radius; a free motion's rounding
/// (MuJoCo ±3e-8 i, this crate exactly 0) stays within that. Observed
/// against MuJoCo 4.0.1: see `tests/tier_c/README.md`.
#[test]
fn tier_c_modes_match_mujoco() {
    let mut failures = Vec::new();
    for case in cases::modal_cases() {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("tests/tier_c/modal/{}.json", case.name));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("{}: {e} — see tests/tier_c/README.md", path.display()));
        let reference: cases::ModalReference = serde_json::from_str(&text).unwrap();
        assert!(reference.residual < 1e-9, "{}: not an equilibrium of MuJoCo's model", case.name);
        let state = position_ic(&case.system, 0.0).unwrap();
        let modal = modal_analysis(&case.system, 0.0, &state).unwrap();
        // The full spectrum: a reported pair is both conjugates.
        let mut ours: Vec<(f64, f64)> = Vec::new();
        for m in &modal.modes {
            ours.push((m.real, m.imag));
            if m.imag > 0.0 {
                ours.push((m.real, -m.imag));
            }
        }
        assert_eq!(ours.len(), reference.eigenvalues.len(), "{}", case.name);
        let radius = reference.eigenvalues.iter().fold(0.0_f64, |r, s| r.max(s[0].hypot(s[1])));
        let mut worst: f64 = 0.0;
        // The same among the eigenvalues that are not a free motion's.
        let mut worst_moving: f64 = 0.0;
        for s in &reference.eigenvalues {
            let (k, gap) = ours
                .iter()
                .enumerate()
                .map(|(k, o)| (k, (o.0 - s[0]).hypot(o.1 - s[1])))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap();
            ours.swap_remove(k);
            worst = worst.max(gap / radius);
            if s[0].hypot(s[1]) > 1e-6 * radius {
                worst_moving = worst_moving.max(gap / radius);
            }
        }
        println!(
            "{}: worst |Δs| {worst:.2e} of the spectral radius {radius:.3}, {worst_moving:.2e} without free motions ({})",
            case.name, reference.source
        );
        if worst >= case.tolerance {
            failures.push(format!("{}: {worst:.2e}", case.name));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// The modal energy distribution against MuJoCo's, in its own coordinates
/// (`run_mujoco_modal.py`, `<case>.energy.json`). Each mode at a nonzero
/// frequency is matched to this crate's by its eigenvalue, then:
/// - each body's kinetic share, its translation along world x, y and z
///   and its rotation's six inertia terms;
/// - the strain shares of gravity and of each joint's spring, MuJoCo's
///   taken along the coasting motion in joint space (its Hessian plus
///   `∇V·q̈`), this crate's in maximal coordinates;
/// - each joint damper's share of the energy dissipated.
///
/// The spatial chain's springs are relaxed off the hanging pose, so
/// gravity and the springs are not in balance on their own there. Their
/// split is the one that depends on the path, and the coasting motion is
/// the path both sides take. The largest difference in any share is
/// compared, from `energy_distribution` and from a modal study at t = 0
/// with `energy`. The study's static solve leaves the spatial chain turned
/// 3.6e-5 rad about the vertical, along its free spin, which turns the
/// world-frame parts of the kinetic shares with it; through the study only
/// the shares that do not depend on that are compared: each body's total,
/// and the strain and dissipation shares. Observed against MuJoCo 4.0.1:
/// see `tests/tier_c/README.md`.
#[test]
fn tier_c_modal_energy_matches_mujoco() {
    let mut failures = Vec::new();
    for case in cases::modal_cases() {
        let path =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("tests/tier_c/modal/{}.energy.json", case.name));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("{}: {e} — see tests/tier_c/README.md", path.display()));
        let reference: cases::EnergyReference = serde_json::from_str(&text).unwrap();
        let state = position_ic(&case.system, 0.0).unwrap();
        let modal = modal_analysis(&case.system, 0.0, &state).unwrap();
        let energy = energy_distribution(&case.system, &state, &modal).unwrap();
        let study = Study {
            name: case.name.into(),
            analysis: Analysis::Modal { energy: true, lowest: None },
            output: TimeGrid::Times { times: vec![0.0] },
            measures: Vec::new(),
            reactions: false,
        };
        let studied = run_study(&case.system, &study).unwrap().frames.remove(0);
        // A load's MuJoCo name: the joint its spring is on, or the tendon
        // a spring between markers becomes.
        let joint_of = |id: &ForceId| match &case.system.forces[id] {
            ForceElement::JointSpringDamper { joint, .. } => format!("j{}", joint.0),
            ForceElement::SpringDamper { id, .. } => format!("t{}", id.0),
            other => panic!("{}: no MuJoCo counterpart for {other:?}", case.name),
        };
        let compare = |modes: &[Mode], energy: &[ModeEnergy], components: bool| -> f64 {
            let mut worst: f64 = 0.0;
            let mut note = |what: &str, ours: f64, theirs: f64| {
                let gap = (ours - theirs).abs();
                assert!(gap.is_finite(), "{}: {what}", case.name);
                worst = worst.max(gap);
            };
            for theirs in &reference.modes {
                let [re, im] = theirs.eigenvalue;
                let (k, gap) = modes
                    .iter()
                    .enumerate()
                    .map(|(k, m)| (k, (m.real - re).hypot(m.imag - im)))
                    .min_by(|a, b| a.1.total_cmp(&b.1))
                    .unwrap();
                assert!(gap <= 1e-6 * re.hypot(im), "{}: no mode at {re} + {im}i", case.name);
                let ours = &energy[k];
                assert_eq!(ours.kinetic.len(), theirs.kinetic.len(), "{}: bodies", case.name);
                for (name, t) in &theirs.kinetic {
                    let id = BodyId(name.trim_start_matches('b').parse().unwrap());
                    let o = &ours.kinetic[&id];
                    note("kinetic", o.total, t.total);
                    if !components {
                        continue;
                    }
                    for (a, b) in o.translation.to_array().iter().zip(&t.translation) {
                        note("translation", *a, *b);
                    }
                    for (a, b) in o.rotation.iter().zip(&t.rotation) {
                        note("rotation", *a, *b);
                    }
                }
                for (what, o, t) in [("strain", &ours.strain, &theirs.strain), ("dissipation", &ours.dissipation, &theirs.dissipation)] {
                    match (o, t) {
                        (None, None) => {}
                        (Some(o), Some(t)) => {
                            note(what, o.gravity, t.get("gravity").copied().unwrap_or(0.0));
                            let mut named = 0;
                            for (id, share) in &o.elements {
                                match t.get(&joint_of(id)) {
                                    Some(v) => {
                                        named += 1;
                                        note(what, *share, *v);
                                    }
                                    None => note(what, *share, 0.0),
                                }
                            }
                            assert_eq!(
                                named + usize::from(t.contains_key("gravity")),
                                t.len(),
                                "{}: {what} loads {t:?}",
                                case.name
                            );
                        }
                        _ => panic!("{}: {what} {o:?} vs {t:?}", case.name),
                    }
                }
            }
            worst
        };
        let worst = compare(&modal.modes, &energy, true);
        let through_study = compare(&studied.modes, &studied.mode_energy, false);
        println!(
            "{}: {} modes, worst share difference {worst:.2e}, {through_study:.2e} through a study ({})",
            case.name,
            reference.modes.len(),
            reference.source
        );
        if worst >= ENERGY_TOLERANCE || through_study >= ENERGY_TOLERANCE {
            failures.push(format!("{}: {worst:.2e} / {through_study:.2e}", case.name));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// The largest difference allowed in any energy share.
const ENERGY_TOLERANCE: f64 = 1e-7;

/// Linear plants against MuJoCo (`cases::plant_cases`): the modal cases
/// seen from efforts on their joints to the joints' coordinates. MuJoCo's
/// frequency response comes from its own linearization of the same pose,
/// a unit force on each input's degree of freedom
/// (`run_mujoco_modal.py`). The gyroscope's plant is about its rotor's
/// spin (`linear_plant_in_motion`; MuJoCo about the joint rate, its spin
/// angle cyclic). Each case runs again as a study (`Analysis::LinearPlant`
/// at t = 0) and its frame's response is held to the same tolerance. At
/// every frequency, each entry is matched
/// relative to the largest entry. Observed against MuJoCo 4.0.1: see
/// `tests/tier_c/README.md`.
#[test]
fn tier_c_plants_match_mujoco() {
    let systems: std::collections::BTreeMap<&str, System> =
        cases::modal_cases().into_iter().map(|c| (c.name, c.system)).collect();
    let mut failures = Vec::new();
    for case in cases::plant_cases() {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("tests/tier_c/modal/{}.json", case.name));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("{}: {e} — see tests/tier_c/README.md", path.display()));
        let reference: cases::PlantReference = serde_json::from_str(&text).unwrap();
        assert!(reference.residual < 1e-9, "{}: not an equilibrium of MuJoCo's model", case.name);
        assert_eq!(reference.frequencies, case.frequencies, "{}: regenerate the reference", case.name);
        let sys = &systems[case.case];
        let plant = case.plant(sys);
        // The same plant through a study at t = 0: the static sweep, or
        // the dynamic run from the authored spin.
        let (authored, study) = case.study(sys, None);
        let studied = run_study(&authored, &study).unwrap().frames.remove(0).plant.unwrap();
        let worst = |response: &dyn Fn(usize) -> Vec<Vec<[f64; 2]>>| -> f64 {
            let mut worst: f64 = 0.0;
            for (k, theirs) in reference.response.iter().enumerate() {
                let scale = theirs.iter().flatten().fold(0.0_f64, |m, g| m.max(g[0].hypot(g[1])));
                for (row_ours, row_theirs) in response(k).iter().zip(theirs) {
                    for (a, b) in row_ours.iter().zip(row_theirs) {
                        worst = worst.max((a[0] - b[0]).hypot(a[1] - b[1]) / scale);
                    }
                }
            }
            worst
        };
        let direct = worst(&|k| plant.frequency_response(case.frequencies[k]));
        let through_study = worst(&|k| studied.response[k].clone());
        println!(
            "{}: worst |ΔG| {direct:.2e} of the largest response, {through_study:.2e} through a study ({})",
            case.name, reference.source
        );
        if direct >= case.tolerance || through_study >= case.tolerance {
            failures.push(format!("{}: {direct:.2e} / {through_study:.2e}", case.name));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// The plants' MATLAB scripts (`Plant::to_matlab`) run in GNU Octave
/// (`run_octave_plant.m`, from the scripts `examples/tier_c.rs` exports):
/// - the script runs, and the `ss` call its header gives makes a model
///   that keeps the inputs', outputs' and states' names;
/// - the response Octave solves from the script's matrices, and the one
///   its control package's `freqresp` gives, are this crate's
///   `frequency_response`, each entry relative to the largest at its
///   frequency.
/// - the white-noise covariance its control package's `covar` gives
///   (SLICOT's Lyapunov solver) is `white_noise_covariance`'s, where
///   `isstable` holds; where it does not, this crate refuses with
///   `unbounded_response`. The same holds for the case run as a study with
///   that white noise (`RandomInput::WhiteNoise`), to the plant case's
///   own tolerance: the study's plant is about the equilibrium it solves
///   for, or the state its run reaches, not the exported pose itself.
///
/// Observed with Octave 11.3.0: see `tests/tier_c/README.md`.
#[test]
fn tier_c_plant_scripts_run_in_octave() {
    let systems: std::collections::BTreeMap<&str, System> =
        cases::modal_cases().into_iter().map(|c| (c.name, c.system)).collect();
    let slot = |s: DriverSlot| match s {
        DriverSlot::Rotation => "rotation",
        DriverSlot::Translation => "translation",
    };
    let mut failures = Vec::new();
    for case in cases::plant_cases() {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("tests/tier_c/octave/{}.json", case.name));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("{}: {e} — see tests/tier_c/README.md", path.display()));
        let reference: cases::OctaveReference = serde_json::from_str(&text).unwrap();
        assert_eq!(reference.frequencies, case.frequencies, "{}: regenerate the reference", case.name);
        let inputs: Vec<String> = case.inputs.iter().map(|(j, s)| format!("j{}.{} effort", j.0, slot(*s))).collect();
        let outputs: Vec<String> = case.outputs.iter().map(|(j, s)| format!("j{}.{}", j.0, slot(*s))).collect();
        assert_eq!(reference.inputs, inputs, "{}", case.name);
        assert_eq!(reference.outputs, outputs, "{}", case.name);
        let plant = case.plant(&systems[case.case]);
        let n = plant.a.len() / 2;
        let states: Vec<String> =
            (1..=n).map(|k| format!("z{k}")).chain((1..=n).map(|k| format!("z{k}_dot"))).collect();
        assert_eq!(reference.states, states, "{}", case.name);
        let worst = |theirs: &[Vec<Vec<[f64; 2]>>]| -> f64 {
            let mut worst: f64 = 0.0;
            for (omega, theirs) in case.frequencies.iter().zip(theirs) {
                let ours = plant.frequency_response(*omega);
                let scale = theirs.iter().flatten().fold(0.0_f64, |m, g| m.max(g[0].hypot(g[1])));
                for (row_ours, row_theirs) in ours.iter().zip(theirs) {
                    for (a, b) in row_ours.iter().zip(row_theirs) {
                        worst = worst.max((a[0] - b[0]).hypot(a[1] - b[1]) / scale);
                    }
                }
            }
            worst
        };
        let (direct, model) = (worst(&reference.direct), worst(&reference.model));
        // White noise: Octave's covar against `white_noise_covariance`, or
        // both refusing a plant whose modes do not all decay.
        let m = case.inputs.len();
        let intensity: Vec<Vec<f64>> = (0..m)
            .map(|i| (0..m).map(|j| if i == j { 1.0 / (i + 1) as f64 } else { 0.3 }).collect())
            .collect();
        let gap = |ours: Result<Vec<Vec<f64>>, MbdError>| match (&reference.covariance, ours) {
            (Some(theirs), Ok(ours)) => {
                let scale = theirs.iter().flatten().fold(0.0_f64, |a, v| a.max(v.abs()));
                let gap = ours
                    .iter()
                    .flatten()
                    .zip(theirs.iter().flatten())
                    .fold(0.0_f64, |a, (o, t)| a.max((o - t).abs()));
                gap / scale
            }
            (None, Err(e)) if e.code == codes::UNBOUNDED_RESPONSE => 0.0,
            (theirs, ours) => panic!("{}: covariance {theirs:?} vs {ours:?}", case.name),
        };
        let covariance = gap(plant.white_noise_covariance(&intensity));
        let (authored, study) = case.study(&systems[case.case], Some(RandomInput::WhiteNoise { intensity }));
        let studied = gap(run_study(&authored, &study).map(|mut r| {
            r.frames.remove(0).plant.unwrap().random.unwrap().covariance
        }));
        println!(
            "{}: worst |ΔG| {direct:.2e} solved directly, {model:.2e} through freqresp, covariance {} ({})",
            case.name,
            reference.covariance.as_ref().map_or("unbounded on both sides".to_string(), |_| {
                format!("{covariance:.2e}, {studied:.2e} through a study")
            }),
            reference.source
        );
        if direct >= OCTAVE_TOLERANCE
            || model >= OCTAVE_TOLERANCE
            || covariance >= OCTAVE_TOLERANCE
            || studied >= case.tolerance
        {
            failures.push(format!("{}: {direct:.2e} / {model:.2e} / {covariance:.2e} / {studied:.2e}", case.name));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// Octave reads the same matrices: only the solves' rounding and the
/// plant's own drift since the reference was written separate them.
const OCTAVE_TOLERANCE: f64 = 1e-10;

/// A joint spring's MuJoCo `springref` is in MuJoCo's coordinate, which
/// is zero at the exported pose: the free value less this crate's
/// coordinate there, turned round when the child holds marker 1.
#[test]
fn mjcf_joint_spring_reference_is_mujocos_coordinate() {
    let springref = |sys: &System| -> f64 {
        let xml = write_mjcf(sys).unwrap();
        let line = xml.lines().find(|l| l.contains("<joint name=\"j1\"")).unwrap();
        let at = line.find("springref=\"").unwrap() + "springref=\"".len();
        line[at..].split('"').next().unwrap().parse().unwrap()
    };
    // The double pendulum's upper hinge is authored at 0.9 rad.
    let mut sys = cases::all().remove(0).system;
    sys.add_force(ForceElement::JointSpringDamper {
        id: ForceId(20),
        name: "hinge spring".into(),
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        stiffness: 5.0,
        damping: 0.0,
        free_value: 0.2,
        preload: 0.0,
    })
    .unwrap();
    assert!((springref(&sys) - (0.2 - 0.9)).abs() < 1e-12, "{}", springref(&sys));
    // The markers the other way round: this crate's coordinate is −0.9,
    // and MuJoCo's runs against it.
    let j = sys.joints.get_mut(&JointId(1)).unwrap();
    std::mem::swap(&mut j.marker1, &mut j.marker2);
    assert!((springref(&sys) + (0.2 + 0.9)).abs() < 1e-12, "{}", springref(&sys));
}

/// What the MJCF export cannot represent is refused as data.
#[test]
fn mjcf_refuses_what_it_cannot_express() {
    let mut driven = cases::all().remove(0).system;
    driven.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant {
            start: 0.0,
            rate: 1.0,
        },
    });
    assert_eq!(
        write_mjcf(&driven)
            .unwrap_err()
            .code,
        codes::MJCF_UNSUPPORTED
    );
    let mut loaded = cases::all().remove(0).system;
    loaded
        .add_force(ForceElement::AppliedTorque {
            id: ForceId(9),
            name: "torque".into(),
            marker: MarkerId(2),
            torque: DVec3::Z,
        })
        .unwrap();
    assert_eq!(
        write_mjcf(&loaded)
            .unwrap_err()
            .code,
        codes::MJCF_UNSUPPORTED
    );
}

/// Runs a contact case at a 1e-9 local tolerance (impact work wants it
/// tight, `docs/INTEGRATING.md` §5b) on the reference's output times and
/// measures this crate's track and the reference's the same way:
/// `(quantity, ours, theirs)`.
fn measured(case: &cases::ContactCase, reference: &Reference) -> Vec<(&'static str, f64, f64)> {
    measured_on(&case.system, case, reference)
}

/// [`measured`], with `system` run in the case's place.
fn measured_on(system: &System, case: &cases::ContactCase, reference: &Reference) -> Vec<(&'static str, f64, f64)> {
    let settings = HhtSettings {
        error_tol: Some(1e-9),
        ..HhtSettings::default()
    };
    let sim = simulate(system, &reference.times, &settings).unwrap();
    let free: Vec<BodyId> = system.bodies.values().filter(|b| !b.grounded).map(|b| b.id).collect();
    let pose = |id: BodyId, k: usize| sim.frames[k].state.body_pose(id).unwrap();
    let ours = cases::Track {
        times: reference.times.clone(),
        bodies: free
            .iter()
            .map(|&id| (id.0, (0..sim.frames.len()).map(|k| pose(id, k).0).collect()))
            .collect(),
        rotations: free
            .iter()
            .map(|&id| (id.0, (0..sim.frames.len()).map(|k| pose(id, k).1).collect()))
            .collect(),
    };
    let id_of = |name: &String| -> u64 { name[1..].parse().unwrap() };
    let theirs = cases::Track {
        times: reference.times.clone(),
        bodies: reference
            .bodies
            .iter()
            .map(|(name, s)| (id_of(name), s.iter().map(|s| DVec3::new(s[0], s[1], s[2])).collect()))
            .collect(),
        rotations: reference
            .bodies
            .iter()
            .map(|(name, s)| (id_of(name), s.iter().map(|s| DQuat::from_xyzw(s[4], s[5], s[6], s[3])).collect()))
            .collect(),
    };
    (case.measure)(&ours)
        .into_iter()
        .zip((case.measure)(&theirs))
        .map(|((what, a), (_, b))| (what, a, b))
        .collect()
}

/// Contact (M5-3): this crate's penalty contact against MuJoCo's soft
/// contact on the same scenes, mapped by `cases::mjcf`. The models differ,
/// so the comparison is macroscopic — restitution, contact duration, the
/// velocities after an impact, the sliding-to-rolling transition, a slide
/// distance — each to its case's tolerance, measured the same way on both
/// engines' tracks. The joint stops are compared the same way (MuJoCo's
/// joint range). A quantity only the same force law matches (a linearized
/// Hertz contact's duration, a stop's bounce under gravity, which MuJoCo's
/// limit cancels on the stop) is printed, not compared. Convex polyhedra
/// are MuJoCo's mesh geoms (it collides their hulls), with its multi-point
/// convex collision on.
#[test]
fn tier_c_contact_matches_mujoco_macroscopically() {
    let mut failures = Vec::new();
    for case in cases::contact_cases() {
        let reference = load(case.name);
        for (what, a, b) in measured(&case, &reference) {
            let relative = (a - b).abs() / b.abs();
            let compared = !case.same_law_only.contains(&what);
            println!(
                "{}: {what}: ours {a:.6}, MuJoCo {b:.6} ({relative:.2e} relative{}; {})",
                case.name,
                if compared { "" } else { ", not compared: the laws differ" },
                reference.source
            );
            if compared && relative > case.tolerance {
                failures.push(format!("{} {what}: {a} vs {b}", case.name));
            }
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// Contact against Project Chrono's SMC contact, a penalty contact like
/// this crate's — Hooke (linear) and Hertz (`e = 3/2`) laws taken as they
/// are, so a Hertz impact's duration is compared too (`cases::chrono_scene`).
/// Rolling and spin friction run in Chrono's NSC contact, which alone has
/// them, with a compliant normal of the same stiffness. References in
/// `tests/tier_c/chrono/`. Chrono 10.0.0 agrees to ≤ 1.7e-4 relative, with
/// two exceptions. The rolling speed differs by 6.1e-4, because this crate
/// rolls a resting ball on `r − δ/2`. Rolling resistance differs by
/// 7.9e-4, because Chrono's NSC projects rolling friction together with the
/// sliding friction and leaves the ball slipping at its contact point; the
/// deceleration itself agrees. Halving the SMC step moves no quantity by more than
/// 1.2e-5 (`tests/tier_c/README.md`).
///
/// The cams (`cases::cam_cases`) run here too, as Chrono's 2D paths:
/// - a roller on an eccentric cam agrees to ≤ 9.4e-7;
/// - a flat face on it to ≤ 1.7e-7, and on a circular-arc cam to ≤ 7.5e-7;
/// - the tangent cam agrees to ≤ 1.3e-5. It throws its roller off the nose
///   and catches it again.
///
/// The eccentric cams run again with their circle drawn as a closed
/// rational NURBS (`cases::with_nurbs_cams`), the same curve through gcs's
/// general curve code, against the same Chrono references and tolerance.
/// The rollers run again as circle profiles (`cases::with_profile_rollers`),
/// a profile against a profile as Chrono has them, and then with both
/// circles as NURBS. They agree as the sphere does. The Geneva drive
/// (`cases::cam_cases`), a pin profile in a slotted wheel's profile, agrees
/// to ≤ 6.3e-5: the wheel's angle to 1.4e-8 and its flat peak rate to
/// 6.3e-5.
///
/// Convex polyhedra are Chrono's convex hulls: a house-shaped one sliding
/// on the ground and on an octagonal slab, a ball off a wedge's edge, and
/// (`cases::wide_face_cases`, against Chrono alone) a hexagonal prism
/// sliding on its six bottom corners agree to ≤ 5.2e-4, the slides' times
/// to 90 % the loosest.
///
/// A closed triangle mesh (`cases::mesh_cases`) is Chrono's triangle mesh:
/// a meshed block sliding to rest on the ground agrees to 1.1e-4. Its
/// pressure law becomes a Chrono point's by the area a point stands for.
#[test]
fn tier_c_contact_matches_chrono_macroscopically() {
    let mut failures = Vec::new();
    for case in cases::contact_cases()
        .into_iter()
        .chain(cases::cam_cases())
        .chain(cases::wide_face_cases())
        .chain(cases::mesh_cases().into_iter().map(|(case, _)| case))
    {
        let Some(tolerance) = case.chrono else {
            continue;
        };
        let reference = load(&format!("chrono/{}", case.name));
        let nurbs = cases::with_nurbs_cams(&case.system);
        let rollers = cases::with_profile_rollers(&case.system);
        let both = rollers.as_ref().and_then(cases::with_nurbs_cams);
        let runs = std::iter::once((String::new(), case.system.clone()))
            .chain(nurbs.map(|sys| (" (as a NURBS)".to_string(), sys)))
            .chain(rollers.map(|sys| (" (roller as a profile)".to_string(), sys)))
            .chain(both.map(|sys| (" (roller as a profile, both as NURBS)".to_string(), sys)));
        for (label, system) in runs {
            for (what, a, b) in measured_on(&system, &case, &reference) {
                let relative = (a - b).abs() / b.abs();
                println!(
                    "{}{label}: {what}: ours {a:.6}, Chrono {b:.6} ({relative:.2e} relative; {})",
                    case.name, reference.source
                );
                if relative > tolerance {
                    failures.push(format!("{}{label} {what}: {a} vs {b}", case.name));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// The contact cases reach MuJoCo through the M5-3 mapping (the joint
/// limit cases as joint ranges), and the exporter itself still refuses a
/// contact or a joint limit (the models differ).
#[test]
fn contact_cases_map_onto_mujoco() {
    for case in cases::contact_cases() {
        let xml = cases::mjcf(&case.system, case.linearize_at)
            .unwrap_or_else(|e| panic!("{}: {e}", case.name));
        assert!(xml.contains("<pair ") || xml.contains("solreflimit="), "{}", case.name);
        assert_eq!(
            write_mjcf(&case.system).unwrap_err().code,
            codes::MJCF_UNSUPPORTED
        );
    }
}
