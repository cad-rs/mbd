//! A neutral sample adapter (M4, `docs/INTEGRATING.md`): how a consumer —
//! any CAD kernel or application — turns *its own* assembly description
//! into a [`System`], runs a [`Study`] and reads the tables.
//!
//! The "CAD side" here is a made-up but typical export: millimetres,
//! kilograms, kg·mm² inertia, parts placed in the assembly, mates given as a
//! world-frame origin and axis at the assembly pose, motors in rpm, gear and
//! rack-and-pinion couplings between mates, mate springs in N·mm/deg and
//! N/mm. Nothing in it is specific to any kernel — replace it with your own
//! model. A mass the CAD side computes (volume × density) arrives here as a
//! number like any other.
//!
//! ```text
//! cargo run --example adapter            # prints the results CSV
//! ```

#![allow(dead_code)]

use glam::{DMat3, DQuat, DVec3};
use multibody::*;

// ── the consumer's own model (stands in for a CAD kernel's export) ──────

/// A part as a CAD tool reports it (millimetre units).
pub struct Part {
    pub name: String,
    pub fixed: bool,
    pub mass_kg: f64,
    /// Center of mass in the part frame (mm).
    pub com_mm: DVec3,
    /// Inertia about the center of mass, part axes (kg·mm²).
    pub inertia_kg_mm2: DMat3,
    /// Part frame in the assembly (mm) at the assembly pose.
    pub position_mm: DVec3,
    pub rotation: DQuat,
}

/// The mate vocabulary of the made-up CAD side.
#[derive(Clone, Copy)]
pub enum MateKind {
    /// Concentric + coincident: rotation about the axis.
    Hinge,
    /// Sliding along the axis, no rotation.
    Slider,
    /// Point coincidence.
    Ball,
    /// Rigid.
    Weld,
}

/// A mate between two parts: a world-frame origin and axis at the
/// assembly pose (mm).
pub struct Mate {
    pub name: String,
    pub kind: MateKind,
    pub part_a: usize,
    pub part_b: usize,
    pub origin_mm: DVec3,
    pub axis: DVec3,
}

/// A motor on a mate.
pub enum Motor {
    /// Constant speed (rpm) on a hinge.
    Rotary { mate: usize, rpm: f64 },
    /// Constant speed (mm/s) on a slider.
    Linear { mate: usize, mm_per_s: f64 },
}

/// A coupling between two mates (a "mechanical mate").
pub enum Coupling {
    /// Gears or a belt between two hinges: the output turns `ratio` times
    /// the input (negative for an external mesh with both axes the same
    /// way).
    Gear {
        input: usize,
        output: usize,
        ratio: f64,
    },
    /// A pinion's hinge and a rack's slider: the rack moves
    /// `pitch_radius_mm` per radian of the pinion.
    RackPinion {
        pinion: usize,
        rack: usize,
        pitch_radius_mm: f64,
    },
}

/// A spring-damper on a mate's own motion, relaxed at `free` from the
/// assembly pose: on a hinge N·mm/deg, N·mm·s/deg and degrees, on a slider
/// N/mm, N·s/mm and mm.
pub struct MateSpring {
    pub mate: usize,
    pub stiffness: f64,
    pub damping: f64,
    pub free: f64,
}

pub struct Assembly {
    pub parts: Vec<Part>,
    pub mates: Vec<Mate>,
    pub motors: Vec<Motor>,
    pub couplings: Vec<Coupling>,
    pub springs: Vec<MateSpring>,
    /// Gravity (mm/s²), if any.
    pub gravity_mm_s2: Option<DVec3>,
}

// ── the adapter ─────────────────────────────────────────────────────────

const MM: f64 = 1e-3;
const DEG: f64 = std::f64::consts::PI / 180.0;

/// Where each CAD entity went in the system (for reading results back).
pub struct Lookup {
    pub body_of_part: Vec<BodyId>,
    pub joint_of_mate: Vec<JointId>,
}

/// The CAD model as a `System`: SI units, one body per part, two markers
/// per mate (the mate frame, Z along the mate axis, expressed in each part's
/// frame), the joint the mate means, a driver per motor, a coupler per
/// coupling and a joint spring-damper per mate spring. A joint's coordinate
/// is zero at the assembly pose, where its two markers coincide.
pub fn to_system(asm: &Assembly) -> Result<(System, Lookup), MbdError> {
    let mut sys = System::new("adapted assembly");
    sys.gravity = asm.gravity_mm_s2.map(|g| g * MM);
    let mut body_of_part = Vec::new();
    for (i, p) in asm.parts.iter().enumerate() {
        let id = BodyId(i as u64 + 1);
        sys.add_body(Body {
            id,
            name: p.name.clone(),
            mass_kg: if p.fixed { 0.0 } else { p.mass_kg },
            com: p.com_mm * MM,
            inertia_com: p.inertia_kg_mm2 * (MM * MM),
            translation: p.position_mm * MM,
            rotation: p.rotation.normalize(),
            grounded: p.fixed,
            velocity: DVec3::ZERO,
            angular_velocity: DVec3::ZERO,
        })?;
        body_of_part.push(id);
    }
    let mut joint_of_mate = Vec::new();
    for (k, mate) in asm.mates.iter().enumerate() {
        // The mate frame in the world: origin, Z along the axis.
        let world = (
            mate.origin_mm * MM,
            DQuat::from_rotation_arc(DVec3::Z, mate.axis.normalize()),
        );
        let mut markers = [MarkerId(0); 2];
        for (side, part) in [mate.part_a, mate.part_b].into_iter().enumerate() {
            let p = &asm.parts[part];
            let (pt, pr) = (p.position_mm * MM, p.rotation.normalize());
            let inv = pr.inverse();
            let id = MarkerId(2 * k as u64 + side as u64 + 1);
            sys.add_marker(Marker {
                id,
                name: format!("{}:{}", mate.name, if side == 0 { "I" } else { "J" }),
                body: body_of_part[part],
                translation: inv * (world.0 - pt),
                rotation: inv * world.1,
            })?;
            markers[side] = id;
        }
        let id = JointId(k as u64 + 1);
        sys.add_joint(Joint {
            id,
            name: mate.name.clone(),
            kind: match mate.kind {
                MateKind::Hinge => JointKind::Revolute,
                MateKind::Slider => JointKind::Prismatic,
                MateKind::Ball => JointKind::Spherical,
                MateKind::Weld => JointKind::Fixed,
            },
            marker1: markers[0],
            marker2: markers[1],
            suppressed: false,
        })?;
        joint_of_mate.push(id);
    }
    for motor in &asm.motors {
        let (mate, slot, rate) = match motor {
            Motor::Rotary { mate, rpm } => (
                *mate,
                DriverSlot::Rotation,
                rpm * std::f64::consts::TAU / 60.0,
            ),
            Motor::Linear { mate, mm_per_s } => (*mate, DriverSlot::Translation, mm_per_s * MM),
        };
        sys.add_driver(Driver {
            joint: joint_of_mate[mate],
            slot,
            profile: DriverProfile::Constant { start: 0.0, rate },
        });
    }
    for (k, coupling) in asm.couplings.iter().enumerate() {
        let id = CouplerId(k as u64 + 1);
        sys.add_coupler(match *coupling {
            Coupling::Gear {
                input,
                output,
                ratio,
            } => Coupler::gear(
                id,
                "gear",
                joint_of_mate[input],
                joint_of_mate[output],
                ratio,
            ),
            Coupling::RackPinion {
                pinion,
                rack,
                pitch_radius_mm,
            } => Coupler::rack_pinion(
                id,
                "rack and pinion",
                joint_of_mate[pinion],
                joint_of_mate[rack],
                pitch_radius_mm * MM,
            ),
        })?;
    }
    for (k, spring) in asm.springs.iter().enumerate() {
        let mate = &asm.mates[spring.mate];
        // To N·m/rad, N·m·s/rad and rad, or N/m, N·s/m and m.
        let (slot, per, at) = match mate.kind {
            MateKind::Hinge => (DriverSlot::Rotation, MM / DEG, DEG),
            MateKind::Slider => (DriverSlot::Translation, 1.0 / MM, MM),
            MateKind::Ball | MateKind::Weld => {
                return Err(MbdError::new(
                    codes::SLOT_UNSUPPORTED,
                    format!("spring on mate {}: it has no single motion", mate.name),
                    "put a mate spring on a hinge or a slider",
                ))
            }
        };
        sys.add_force(ForceElement::JointSpringDamper {
            id: ForceId(k as u64 + 1),
            name: format!("{} spring", mate.name),
            joint: joint_of_mate[spring.mate],
            slot,
            stiffness: spring.stiffness * per,
            damping: spring.damping * per,
            free_value: spring.free * at,
            preload: 0.0,
        })?;
    }
    sys.validate()?;
    Ok((
        sys,
        Lookup {
            body_of_part,
            joint_of_mate,
        },
    ))
}

// ── sample models, as a CAD tool would export them ──────────────────────

/// The fixed part every model is built on.
fn frame() -> Part {
    Part {
        name: "frame".into(),
        fixed: true,
        mass_kg: 0.0,
        com_mm: DVec3::ZERO,
        inertia_kg_mm2: DMat3::ZERO,
        position_mm: DVec3::ZERO,
        rotation: DQuat::IDENTITY,
    }
}

/// Crank 50 mm, rod 200 mm, slider on world X; the crank motor at 60 rpm.
pub fn crank_slider() -> Assembly {
    let (r, l) = (50.0, 200.0);
    let block = |name: &str, mass: f64, at: DVec3, com: DVec3| Part {
        name: name.into(),
        fixed: false,
        mass_kg: mass,
        com_mm: com,
        inertia_kg_mm2: DMat3::from_diagonal(DVec3::new(120.0, 900.0, 950.0)),
        position_mm: at,
        rotation: DQuat::IDENTITY,
    };
    Assembly {
        parts: vec![
            frame(),
            block("crank", 0.4, DVec3::ZERO, DVec3::new(r / 2.0, 0.0, 0.0)),
            block(
                "rod",
                0.9,
                DVec3::new(r, 0.0, 0.0),
                DVec3::new(l / 2.0, 0.0, 0.0),
            ),
            block("slider", 1.5, DVec3::new(r + l, 0.0, 0.0), DVec3::ZERO),
        ],
        mates: vec![
            Mate {
                name: "crank pivot".into(),
                kind: MateKind::Hinge,
                part_a: 0,
                part_b: 1,
                origin_mm: DVec3::ZERO,
                axis: DVec3::Z,
            },
            Mate {
                name: "crank pin".into(),
                kind: MateKind::Hinge,
                part_a: 1,
                part_b: 2,
                origin_mm: DVec3::new(r, 0.0, 0.0),
                axis: DVec3::Z,
            },
            Mate {
                name: "wrist pin".into(),
                kind: MateKind::Hinge,
                part_a: 2,
                part_b: 3,
                origin_mm: DVec3::new(r + l, 0.0, 0.0),
                axis: DVec3::Z,
            },
            Mate {
                name: "guide".into(),
                kind: MateKind::Slider,
                part_a: 0,
                part_b: 3,
                origin_mm: DVec3::new(r + l, 0.0, 0.0),
                axis: DVec3::X,
            },
        ],
        motors: vec![Motor::Rotary { mate: 0, rpm: 60.0 }],
        couplings: Vec::new(),
        springs: Vec::new(),
        gravity_mm_s2: Some(DVec3::new(0.0, -9806.65, 0.0)),
    }
}

/// A pinion (20 mm pitch radius, 0.2 kg) on a torsion spring of 50
/// N·mm/deg, free at 10°, meshing with a gear (50 mm, 0.8 kg) that drives a
/// rack (0.5 kg) along its top; no gravity.
pub fn gear_train() -> Assembly {
    let (r_pinion, r_gear) = (20.0, 50.0);
    let centre = DVec3::new(r_pinion + r_gear, 0.0, 0.0);
    // A thin disc about its centre: m·r²/4 across, m·r²/2 about its axis.
    let disc = |name: &str, mass: f64, radius: f64, at: DVec3| Part {
        name: name.into(),
        fixed: false,
        mass_kg: mass,
        com_mm: DVec3::ZERO,
        inertia_kg_mm2: DMat3::from_diagonal(DVec3::new(0.25, 0.25, 0.5) * mass * radius * radius),
        position_mm: at,
        rotation: DQuat::IDENTITY,
    };
    let mate = |name: &str, kind: MateKind, part: usize, at: DVec3, axis: DVec3| Mate {
        name: name.into(),
        kind,
        part_a: 0,
        part_b: part,
        origin_mm: at,
        axis,
    };
    let top = centre + DVec3::new(0.0, r_gear, 0.0);
    Assembly {
        parts: vec![
            frame(),
            disc("pinion", 0.2, r_pinion, DVec3::ZERO),
            disc("gear", 0.8, r_gear, centre),
            Part {
                name: "rack".into(),
                fixed: false,
                mass_kg: 0.5,
                com_mm: DVec3::ZERO,
                inertia_kg_mm2: DMat3::from_diagonal(DVec3::new(10.0, 400.0, 400.0)),
                position_mm: top,
                rotation: DQuat::IDENTITY,
            },
        ],
        mates: vec![
            mate("pinion shaft", MateKind::Hinge, 1, DVec3::ZERO, DVec3::Z),
            mate("gear shaft", MateKind::Hinge, 2, centre, DVec3::Z),
            // The gear's top moves along −X as it turns about +Z.
            mate("rack guide", MateKind::Slider, 3, top, DVec3::NEG_X),
        ],
        motors: Vec::new(),
        couplings: vec![
            Coupling::Gear {
                input: 0,
                output: 1,
                ratio: -r_pinion / r_gear,
            },
            Coupling::RackPinion {
                pinion: 1,
                rack: 2,
                pitch_radius_mm: r_gear,
            },
        ],
        springs: vec![MateSpring {
            mate: 0,
            stiffness: 50.0,
            damping: 0.0,
            free: 10.0,
        }],
        gravity_mm_s2: None,
    }
}

/// Adapt, run a kinematic study with reactions and a slider measure.
pub fn run() -> Result<(System, Lookup, StudyResult), MbdError> {
    let (sys, lookup) = to_system(&crank_slider())?;
    let study = Study {
        name: "one revolution".into(),
        analysis: Analysis::Kinematic,
        output: TimeGrid::Uniform {
            start: 0.0,
            end: 1.0,
            step: 0.05,
        },
        measures: vec![MeasureRequest::JointCoordinate {
            name: "stroke".into(),
            joint: lookup.joint_of_mate[3],
            slot: DriverSlot::Translation,
        }],
        reactions: true,
    };
    let result = run_study(&sys, &study)?;
    Ok((sys, lookup, result))
}

/// Adapt the gear train and find where it rests and how it rings: a modal
/// study (static equilibrium, then its modes), each mate's motion measured.
pub fn run_gear_train() -> Result<(System, Lookup, StudyResult), MbdError> {
    let (sys, lookup) = to_system(&gear_train())?;
    let along = |name: &str, mate: usize, slot: DriverSlot| MeasureRequest::JointCoordinate {
        name: name.into(),
        joint: lookup.joint_of_mate[mate],
        slot,
    };
    let study = Study {
        name: "rest and ring".into(),
        analysis: Analysis::Modal {
            energy: false,
            lowest: None,
        },
        output: TimeGrid::Times { times: vec![0.0] },
        measures: vec![
            along("pinion", 0, DriverSlot::Rotation),
            along("gear", 1, DriverSlot::Rotation),
            along("rack", 2, DriverSlot::Translation),
        ],
        reactions: false,
    };
    let result = run_study(&sys, &study)?;
    Ok((sys, lookup, result))
}

fn main() {
    match run().and_then(|crank| Ok((crank, run_gear_train()?))) {
        Ok(((_, lookup, result), (_, _, gears))) => {
            eprintln!(
                "{} frames, {} redundant equations; joint of each mate: {:?}",
                result.frames.len(),
                result.redundant.len(),
                lookup.joint_of_mate
            );
            let ring = &gears.frames[0].modes[0];
            eprintln!("gear train rings at {:.4} Hz", ring.frequency_hz);
            print!("{}", result.to_csv());
        }
        Err(e) => {
            eprintln!("{e} — {}", e.hint);
            std::process::exit(1);
        }
    }
}
