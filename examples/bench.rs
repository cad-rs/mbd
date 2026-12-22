//! Performance benchmark on one machine against MuJoCo and Chrono
//! (`docs/PERFORMANCE.md`):
//!
//! ```text
//! cargo run --release --example bench -- precision <dir>
//!     Tier C's tree cases at several error tolerances: this crate's error
//!     against a Dormand–Prince 1e-12 reference, wall time and steps; and
//!     for the engines' scripts, per case <dir>/<case>.xml (MJCF),
//!     <dir>/<case>.chrono.json, <dir>/<case>.reference.json and the list
//!     <dir>/bench.txt (name end hout)
//! cargo run --release --example bench -- chains <dir> [N ...]
//!     N-link pendulum chains, one simulated second: wall time, steps,
//!     time per step; and <dir>/chain<N>.xml, <dir>/chain<N>.chrono.json,
//!     <dir>/chains.txt
//! cargo run --release --example bench -- agent
//!     One call each on a four-bar, as an agent's tool would make it
//! <mujoco env>/python -I tests/tier_c/bench_mujoco.py <dir>
//! <chrono env>/python -I tests/tier_c/bench_chrono.py <dir>
//!     The same cases in MuJoCo and Chrono, against the same reference
//! ```
//!
//! Times are the least of several runs in one process.

#[path = "../tests/tier_c/cases.rs"]
mod cases;

use std::collections::BTreeMap;
use std::hint::black_box;
use std::path::Path;
use std::time::Instant;

use glam::{DMat3, DQuat, DVec3};
use multibody::*;

/// The Tier C cases timed: trees (and the four-bar, whose loop MuJoCo
/// closes softly).
const CASES: [&str; 5] = [
    "double_pendulum",
    "spatial_chain",
    "tumbler",
    "cart_pendulum",
    "four_bar",
];

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args.first().map(String::as_str) {
        Some("precision") if args.len() == 2 => precision(Path::new(&args[1])),
        Some("chains") if args.len() >= 2 => {
            let counts: Vec<usize> = args[2..].iter().filter_map(|a| a.parse().ok()).collect();
            let counts = if counts.is_empty() {
                vec![10, 50, 100, 200]
            } else {
                counts
            };
            chains(Path::new(&args[1]), &counts)
        }
        Some("agent") => agent(),
        _ => Err(
            "usage: bench precision <dir> | bench chains <dir> [N ...] | bench agent".to_string(),
        ),
    };
    if let Err(e) = result {
        eprintln!("{e}");
        std::process::exit(1);
    }
}

/// The least wall time of `f` (s) over several runs: at least three unless
/// they take two seconds, and on until half a second is spent; and the
/// last result. Every result passes through `black_box`, so no run can be
/// optimized away.
fn timed<T>(mut f: impl FnMut() -> T) -> (f64, T) {
    let clock = Instant::now();
    let mut out = black_box(f());
    let first = clock.elapsed().as_secs_f64();
    let (mut best, mut spent, mut runs) = (first, first, 1);
    while (runs < 3 && spent < 2.0) || (spent < 0.5 && runs < 1000) {
        let clock = Instant::now();
        out = black_box(f());
        let t = clock.elapsed().as_secs_f64();
        best = best.min(t);
        spent += t;
        runs += 1;
    }
    (best, out)
}

/// Every free body's origin at every frame.
fn origins(sys: &System, sim: &Simulation) -> BTreeMap<BodyId, Vec<DVec3>> {
    sys.bodies
        .values()
        .filter(|b| !b.grounded)
        .map(|b| {
            (
                b.id,
                sim.frames
                    .iter()
                    .map(|f| f.state.body_pose(b.id).unwrap().0)
                    .collect(),
            )
        })
        .collect()
}

/// The largest distance between two runs' body origins at the same
/// frames (m).
fn deviation(a: &BTreeMap<BodyId, Vec<DVec3>>, b: &BTreeMap<BodyId, Vec<DVec3>>) -> f64 {
    a.iter()
        .flat_map(|(id, xs)| xs.iter().zip(&b[id]).map(|(x, y)| x.distance(*y)))
        .fold(0.0, f64::max)
}

fn grid(end: f64, step: f64) -> Vec<f64> {
    let n = (end / step).round() as usize;
    (0..=n).map(|k| k as f64 * step).collect()
}

fn write(path: &Path, text: &str) -> Result<(), String> {
    std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))
}

fn precision(dir: &Path) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let mut list = String::new();
    println!("| case | engine | setting | error (m) | wall (ms) | steps |");
    println!("|---|---|---|---|---|---|");
    for case in cases::all().into_iter().filter(|c| CASES.contains(&c.name)) {
        let sys = &case.system;
        let times = grid(case.end, case.hout);
        let tight = RungeKuttaSettings {
            error_tol: Some(1e-12),
            ..RungeKuttaSettings::default()
        };
        let reference = simulate_runge_kutta(sys, &times, &tight).map_err(|e| e.to_string())?;
        let truth = origins(sys, &reference);
        // The reference in the MuJoCo reference format, for the scripts.
        let bodies = sys
            .bodies
            .values()
            .filter(|b| !b.grounded)
            .map(|b| {
                let poses = reference
                    .frames
                    .iter()
                    .map(|f| {
                        let (t, r) = f.state.body_pose(b.id).unwrap();
                        vec![t.x, t.y, t.z, r.w, r.x, r.y, r.z]
                    })
                    .collect();
                (format!("b{}", b.id.0), poses)
            })
            .collect();
        let doc = cases::Reference {
            source: "multibody Dormand–Prince 5(4), error_tol 1e-12".into(),
            times: times.clone(),
            bodies,
            energy: Vec::new(),
        };
        write(
            &dir.join(format!("{}.reference.json", case.name)),
            &serde_json::to_string(&doc).unwrap(),
        )?;
        write(
            &dir.join(format!("{}.xml", case.name)),
            &write_mjcf(sys).map_err(|e| e.to_string())?,
        )?;
        write(
            &dir.join(format!("{}.chrono.json", case.name)),
            &cases::chrono_scene(sys)?,
        )?;
        list.push_str(&format!("{} {} {}\n", case.name, case.end, case.hout));
        for tol in [1e-4, 1e-6, 1e-8, 1e-10] {
            let settings = HhtSettings {
                error_tol: Some(tol),
                ..HhtSettings::default()
            };
            let (wall, sim) = timed(|| simulate(sys, &times, &settings).unwrap());
            row(
                case.name,
                "multibody HHT-α",
                &format!("tol {tol:.0e}"),
                deviation(&origins(sys, &sim), &truth),
                wall,
                sim.stats.steps,
            );
        }
        for tol in [1e-4, 1e-6, 1e-8, 1e-10] {
            let settings = RungeKuttaSettings {
                error_tol: Some(tol),
                ..RungeKuttaSettings::default()
            };
            let (wall, sim) = timed(|| simulate_runge_kutta(sys, &times, &settings).unwrap());
            row(
                case.name,
                "multibody Dormand–Prince",
                &format!("tol {tol:.0e}"),
                deviation(&origins(sys, &sim), &truth),
                wall,
                sim.stats.steps,
            );
        }
    }
    write(&dir.join("bench.txt"), &list)
}

fn row(case: &str, engine: &str, setting: &str, error: f64, wall: f64, steps: usize) {
    println!(
        "| {case} | {engine} | {setting} | {error:.1e} | {:.2} | {steps} |",
        wall * 1e3
    );
}

/// N links of length 0.2 m hanging along −Y from a grounded pivot, each
/// hinged about world Z, released from a 0.5 rad tilt (`examples/scaling.rs`).
fn chain(n: usize) -> System {
    let mut sys = System::new("chain");
    sys.gravity = Some(DVec3::new(0.0, -STANDARD_GRAVITY, 0.0));
    let len = 0.2;
    let tilt = DQuat::from_rotation_z(0.5);
    let body = |id: u64, at: DVec3, grounded: bool| Body {
        id: BodyId(id),
        name: format!("b{id}"),
        mass_kg: if grounded { 0.0 } else { 0.5 },
        com: if grounded {
            DVec3::ZERO
        } else {
            DVec3::new(0.0, -len / 2.0, 0.0)
        },
        inertia_com: if grounded {
            DMat3::ZERO
        } else {
            DMat3::from_diagonal(DVec3::new(2e-3, 1e-4, 2e-3))
        },
        translation: at,
        rotation: if grounded { DQuat::IDENTITY } else { tilt },
        grounded,
        velocity: DVec3::ZERO,
        angular_velocity: DVec3::ZERO,
    };
    sys.add_body(body(0, DVec3::ZERO, true)).unwrap();
    for i in 1..=n as u64 {
        sys.add_body(body(
            i,
            tilt * DVec3::new(0.0, -len * (i - 1) as f64, 0.0),
            false,
        ))
        .unwrap();
        let parent = if i == 1 {
            DVec3::ZERO
        } else {
            DVec3::new(0.0, -len, 0.0)
        };
        for (id, on, at) in [(2 * i - 1, i - 1, parent), (2 * i, i, DVec3::ZERO)] {
            sys.add_marker(Marker {
                id: MarkerId(id),
                name: format!("m{id}"),
                body: BodyId(on),
                translation: at,
                rotation: DQuat::IDENTITY,
            })
            .unwrap();
        }
        sys.add_joint(Joint {
            id: JointId(i),
            name: format!("j{i}"),
            kind: JointKind::Revolute,
            marker1: MarkerId(2 * i - 1),
            marker2: MarkerId(2 * i),
            suppressed: false,
        })
        .unwrap();
    }
    sys
}

fn chains(dir: &Path, counts: &[usize]) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let mut list = String::new();
    println!("| links | engine | setting | wall for 1 s (ms) | steps | per step (µs) | Newton iterations | Jacobians |");
    println!("|---|---|---|---|---|---|---|---|");
    for &n in counts {
        let sys = chain(n);
        let name = format!("chain{n}");
        write(
            &dir.join(format!("{name}.xml")),
            &write_mjcf(&sys).map_err(|e| e.to_string())?,
        )?;
        write(
            &dir.join(format!("{name}.chrono.json")),
            &cases::chrono_scene(&sys)?,
        )?;
        list.push_str(&format!("{name} 1 0.01\n"));
        let times = grid(1.0, 0.01);
        for tol in [1e-6, 1e-8] {
            let settings = HhtSettings {
                error_tol: Some(tol),
                ..HhtSettings::default()
            };
            let (wall, sim) = timed(|| simulate(&sys, &times, &settings).unwrap());
            let steps = sim.stats.steps;
            println!(
                "| {n} | multibody HHT-α | tol {tol:.0e} | {:.1} | {steps} | {:.1} | {} | {} |",
                wall * 1e3,
                wall * 1e6 / steps as f64,
                sim.stats.newton_iterations,
                sim.stats.jacobians
            );
        }
    }
    write(&dir.join("chains.txt"), &list)
}

/// One call each on Tier C's four-bar (gravity, four revolutes, one of them
/// closing the loop), as an agent's tool would make it.
fn agent() -> Result<(), String> {
    let mut sys = cases::all()
        .into_iter()
        .find(|c| c.name == "four_bar")
        .expect("the four-bar")
        .system;
    let ms = |s: f64| s * 1e3;
    println!("| call on the four-bar | wall (ms) |");
    println!("|---|---|");
    let (t, _) = timed(|| position_ic(&sys, 0.0).unwrap());
    println!("| position_ic (assemble) | {:.3} |", ms(t));
    let (t, eq) = timed(|| static_equilibrium(&sys, 0.0, None).unwrap());
    println!("| static_equilibrium | {:.3} |", ms(t));
    let (t, _) = timed(|| eq.reactions(&sys).unwrap());
    println!("| reactions at it | {:.3} |", ms(t));
    let (t, _) = timed(|| modal_analysis(&sys, 0.0, &eq.state).unwrap());
    println!("| modal_analysis | {:.3} |", ms(t));
    let input = [PlantInput::JointEffort {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    }];
    let output = [Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    }];
    let (t, plant) = timed(|| linear_plant(&sys, 0.0, &eq.state, &input, &output).unwrap());
    println!("| linear_plant | {:.3} |", ms(t));
    let (t, _) = timed(|| {
        (0..100)
            .map(|k| plant.frequency_response(0.1 * k as f64))
            .collect::<Vec<_>>()
    });
    println!(
        "| its frequency response at 100 frequencies | {:.3} |",
        ms(t)
    );
    let (t, _) = timed(|| simulate(&sys, &grid(1.0, 0.01), &HhtSettings::default()).unwrap());
    println!(
        "| simulate 1 s (HHT-α, tol 1e-6, 101 frames) | {:.3} |",
        ms(t)
    );
    let study = Study {
        name: "sweep".into(),
        analysis: Analysis::Modal {
            energy: false,
            lowest: None,
        },
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 0.0,
            step: 1.0,
        },
        measures: Vec::new(),
        reactions: true,
    };
    let (t, _) = timed(|| {
        let text = serde_json::to_string(&(&sys, &study)).unwrap();
        let (sys, study): (System, Study) = serde_json::from_str(&text).unwrap();
        serde_json::to_string(&run_study(&sys, &study).unwrap()).unwrap()
    });
    println!("| a modal study as JSON in and out | {:.3} |", ms(t));
    sys.add_driver(Driver {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
        profile: DriverProfile::Constant {
            start: std::f64::consts::FRAC_PI_2,
            rate: 1.0,
        },
    });
    let (t, _) = timed(|| kinematic_sweep(&sys, &grid(1.0, 0.01)).unwrap());
    println!(
        "| kinematic_sweep, crank driven, 101 frames | {:.3} |",
        ms(t)
    );
    Ok(())
}
