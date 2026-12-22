//! Tier C cross-check pipeline (roadmap §6), the developer-side half:
//!
//! ```text
//! cargo run --example tier_c -- export <dir>
//!     writes <dir>/<case>.xml (MJCF) and <dir>/cases.txt (name end hout)
//! uv run --with mujoco python tests/tier_c/run_mujoco.py <dir> tests/tier_c
//!     MuJoCo (RK4) writes tests/tier_c/<case>.json
//! <chrono env>/python -I tests/tier_c/run_chrono.py <dir> tests/tier_c/chrono
//!     Chrono writes tests/tier_c/chrono/<case>.json from the scenes
//!     <dir>/<case>.chrono.json listed in <dir>/chrono.txt
//! <mujoco env>/python -I tests/tier_c/run_mujoco_modal.py <dir> tests/tier_c/modal
//!     MuJoCo's linearization writes tests/tier_c/modal/<case>.json (and
//!     <case>.energy.json, the energy distribution) for the modal cases
//!     <dir>/<case>.xml listed in <dir>/modal.txt
//! octave-cli --no-gui --norc tests/tier_c/run_octave_plant.m <dir> tests/tier_c/octave
//!     GNU Octave runs the plants' MATLAB scripts <dir>/<case>.m listed in
//!     <dir>/octave.txt and writes tests/tier_c/octave/<case>.json
//! ```
//!
//! The JSON references are committed; `cargo test` never needs Python.

#[path = "../tests/tier_c/cases.rs"]
mod cases;

use std::path::Path;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args.first().map(String::as_str) {
        Some("export") if args.len() == 2 => export(Path::new(&args[1])),
        _ => Err("usage: tier_c export <dir>".to_string()),
    };
    if let Err(e) = result {
        eprintln!("{e}");
        std::process::exit(1);
    }
}

fn export(dir: &Path) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let mut list = String::new();
    let all = cases::all()
        .into_iter()
        .map(|c| (c.name, c.system, c.end, c.hout, None))
        .chain(
            cases::contact_cases()
                .into_iter()
                .map(|c| (c.name, c.system, c.end, c.hout, c.linearize_at)),
        );
    for (name, system, end, hout, linearize_at) in all {
        let xml = cases::mjcf(&system, linearize_at).map_err(|e| format!("{name}: {e}"))?;
        let path = dir.join(format!("{name}.xml"));
        std::fs::write(&path, xml).map_err(|e| e.to_string())?;
        list.push_str(&format!("{name} {end} {hout}\n"));
        println!("wrote {}", path.display());
    }
    std::fs::write(dir.join("cases.txt"), list).map_err(|e| e.to_string())?;
    let mut chrono = String::new();
    let with_chrono = cases::all()
        .into_iter()
        .filter(|c| c.chrono)
        .map(|c| (c.name, c.system, c.end, c.hout, None))
        .chain(
            cases::contact_cases()
                .into_iter()
                .chain(cases::cam_cases())
                .chain(cases::wide_face_cases())
                .filter(|c| c.chrono.is_some())
                .map(|c| (c.name, c.system, c.end, c.hout, None)),
        )
        .chain(
            cases::mesh_cases()
                .into_iter()
                .map(|(c, area)| (c.name, c.system, c.end, c.hout, Some(area))),
        );
    for (name, system, end, hout, area) in with_chrono {
        let scene = cases::chrono_scene_with(&system, area).map_err(|e| format!("{name}: {e}"))?;
        let path = dir.join(format!("{name}.chrono.json"));
        std::fs::write(&path, scene).map_err(|e| e.to_string())?;
        chrono.push_str(&format!("{name} {end} {hout}\n"));
        println!("wrote {}", path.display());
    }
    std::fs::write(dir.join("chrono.txt"), chrono).map_err(|e| e.to_string())?;
    let mut modal = String::new();
    for case in cases::modal_cases() {
        let xml = cases::mjcf(&case.system, None).map_err(|e| format!("{}: {e}", case.name))?;
        let path = dir.join(format!("{}.xml", case.name));
        std::fs::write(&path, xml).map_err(|e| e.to_string())?;
        modal.push_str(&format!("{}
", case.name));
        println!("wrote {}", path.display());
    }
    std::fs::write(dir.join("modal.txt"), modal).map_err(|e| e.to_string())?;
    // The plant cases use the modal cases' MJCF: name, case, inputs,
    // outputs, frequencies and a spin (`joint=rate`, or `-`) per line.
    let names = |joints: &[(multibody::JointId, multibody::DriverSlot)]| {
        joints.iter().map(|(j, _)| format!("j{}", j.0)).collect::<Vec<_>>().join(",")
    };
    let mut plants = String::new();
    for case in cases::plant_cases() {
        let frequencies: Vec<String> = case.frequencies.iter().map(|w| format!("{w}")).collect();
        let spin = case
            .spin
            .as_ref()
            .map_or_else(|| "-".to_string(), |s| format!("j{}={}", s.joint.0, s.rate));
        plants.push_str(&format!(
            "{} {} {} {} {} {}\n",
            case.name,
            case.case,
            names(&case.inputs),
            names(&case.outputs),
            frequencies.join(","),
            spin
        ));
    }
    std::fs::write(dir.join("plant.txt"), plants).map_err(|e| e.to_string())?;
    // The same plants as MATLAB scripts (`Plant::to_matlab`) for Octave,
    // each with its frequencies appended.
    let systems: std::collections::BTreeMap<&str, multibody::System> =
        cases::modal_cases().into_iter().map(|c| (c.name, c.system)).collect();
    let mut octave = String::new();
    for case in cases::plant_cases() {
        let frequencies: Vec<String> = case.frequencies.iter().map(|w| format!("{w}")).collect();
        let script = format!(
            "{}frequencies = [{}];\n",
            case.plant(&systems[case.case]).to_matlab(),
            frequencies.join(", ")
        );
        let path = dir.join(format!("{}.m", case.name));
        std::fs::write(&path, script).map_err(|e| e.to_string())?;
        octave.push_str(&format!("{}\n", case.name));
        println!("wrote {}", path.display());
    }
    std::fs::write(dir.join("octave.txt"), octave).map_err(|e| e.to_string())
}
