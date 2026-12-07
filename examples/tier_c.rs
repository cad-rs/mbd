//! Tier C cross-check pipeline (roadmap §6), the developer-side half:
//!
//! ```text
//! cargo run --example tier_c -- export <dir>
//!     writes <dir>/<case>.xml (MJCF) and <dir>/cases.txt (name end hout)
//! uv run --with mujoco python tests/tier_c/run_mujoco.py <dir> tests/tier_c
//!     MuJoCo (RK4) writes tests/tier_c/<case>.json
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
    for case in cases::contact_cases().into_iter().filter(|c| c.chrono.is_some()) {
        let scene = cases::chrono_scene(&case.system).map_err(|e| format!("{}: {e}", case.name))?;
        let path = dir.join(format!("{}.chrono.json", case.name));
        std::fs::write(&path, scene).map_err(|e| e.to_string())?;
        chrono.push_str(&format!("{} {} {}\n", case.name, case.end, case.hout));
        println!("wrote {}", path.display());
    }
    std::fs::write(dir.join("chrono.txt"), chrono).map_err(|e| e.to_string())
}
