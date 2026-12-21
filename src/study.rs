//! Studies (M4, the kernel-neutral integration surface): an analysis
//! described as data, one entry point, one result type.
//!
//! A consumer — any CAD kernel or application — builds a [`System`] from its
//! own assembly model (its adapter), describes what it wants as a [`Study`]
//! (which analysis, at which output times, which measures) and calls
//! [`run_study`]. The [`StudyResult`] carries, per output time, every body's
//! pose / velocity / acceleration, every joint's coordinates and their
//! rates, the joint and driver reactions, the
//! joint friction, joint limit and contact loads, the requested measures and the
//! energy / momentum audit; it serializes
//! (serde, stable field names) and flattens to a wide CSV table
//! ([`StudyResult::to_csv`]) — the "results table" of the commercial tools.
//!
//! The analyses follow the commercial vocabulary:
//! - **kinematic** — a fully driven mechanism swept over the output times
//!   (with `reactions`, the inverse-dynamics loads and motor efforts on
//!   every frame, as SolidWorks Motion / Inventor report them);
//! - **dynamic** — the index-3 HHT-α simulation ([`simulate`]), and on
//!   request the modes of the motion linearized at every output frame;
//! - **static** — static equilibrium at every output time (drivers held at
//!   their values: a quasi-static sweep, each solve seeded from the last);
//! - **modal** — the static sweep, and at every equilibrium the natural
//!   frequencies, damping ratios and mode shapes of the motion linearized
//!   about it ([`crate::modal`], Adams/Linear), and on request how each
//!   mode's energy is shared out ([`crate::modal_energy`], Adams/Linear's
//!   `KINETIC`, `STRAIN` and `DISSIPAT`);
//! - **linear plant** — the state-space model and its frequency response
//!   at every equilibrium of the static sweep, or at every frame of a
//!   dynamic run ([`crate::plant`], Adams/Linear `STATEMAT`), and on
//!   request the outputs' response to random inputs ([`crate::vibration`],
//!   Adams/Vibration).

use std::collections::{BTreeMap, BTreeSet};

use glam::{DQuat, DVec3};
use serde::{Deserialize, Serialize};

use crate::body::{BodyId, MarkerId};
use crate::contact::ContactLoad;
use crate::driver::DriverSlot;
use crate::dynamics::{
    energy, forward_dynamics, momentum, static_equilibrium, DynamicFrame, Energy, Momentum,
};
use crate::friction::FrictionLoad;
use crate::limit::LimitLoad;
use crate::error::{codes, MbdError};
use crate::integrate::{simulate, HhtSettings, IntegrationStats};
use crate::runge_kutta::{simulate_runge_kutta, RungeKuttaSettings};
use crate::joint::JointId;
use crate::kinematics::{predict, solve_frame, EquationOwner, EquationRef, KinematicFrame, Twist};
use crate::measure::{JointCoordinates, JointMotion, MarkerMotion, PointMotion, RelativeMotion};
use crate::force::{Argument, ForceId};
use crate::modal::{
    linearize, linearize_in_motion, modal_analysis, modal_analysis_in_motion, ModalAnalysis, Mode, ReferenceFrame,
};
use crate::modal_energy::{energy_distribution, LoadShares, ModeEnergy};
use crate::plant::{linear_plant, linear_plant_in_motion, matlab_script, Plant, PlantInput};
use crate::vibration::{check_band, check_density, check_intensity, RandomResponse};
use crate::reaction::Reaction;
use crate::sensor::SensorEvent;
use crate::system::System;

/// Output-grid size cap (a guard against a mistyped step).
const MAX_OUTPUT_TIMES: usize = 10_000_000;

/// An analysis to run on a system, as data.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Study {
    pub name: String,
    pub analysis: Analysis,
    /// The output times (the first is the start of a dynamic run).
    pub output: TimeGrid,
    /// Measures to report at every output time.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub measures: Vec<MeasureRequest>,
    /// Report joint and driver reactions (kinematic: inverse dynamics).
    #[serde(default = "default_true")]
    pub reactions: bool,
}

fn default_true() -> bool {
    true
}

fn is_false(b: &bool) -> bool {
    !*b
}

fn is_true(b: &bool) -> bool {
    *b
}

/// Which analysis a study runs.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Analysis {
    /// Kinematic sweep of a fully driven mechanism.
    Kinematic,
    /// Forward dynamics, index-3 HHT-α.
    Dynamic {
        #[serde(default)]
        integrator: Integrator,
        /// With a frame, every output frame also carries the modes of the
        /// motion linearized there, perturbations measured in that frame
        /// ([`crate::modal`]): a run-up's whirl frequencies, the Campbell
        /// diagram.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        modes: Option<ReferenceFrame>,
        /// With `modes`, only the lowest this many of them
        /// ([`crate::Linearization::lowest_modes`]); all without.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        lowest: Option<usize>,
    },
    /// Static (quasi-static) equilibrium at every output time.
    Static,
    /// Static equilibrium at every output time, and the modes of the
    /// motion linearized about it ([`ResultFrame::modes`]). With `energy`,
    /// also how each mode's energy is shared out among the bodies and the
    /// loads ([`ResultFrame::mode_energy`], [`crate::energy_distribution`]).
    Modal {
        #[serde(default, skip_serializing_if = "is_false")]
        energy: bool,
        /// Only the lowest this many modes
        /// ([`crate::Linearization::lowest_modes`]); all without.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        lowest: Option<usize>,
    },
    /// A linear plant ([`crate::plant`]) at every output time, with its
    /// frequency response at `frequencies` (rad/s) ([`ResultFrame::plant`]).
    /// Without `motion` it is about the static equilibrium there, solved
    /// as `Static` solves it. With `motion` it is about the dynamic run's
    /// state there ([`crate::linear_plant_in_motion`]). With `random`, each
    /// frame also carries the outputs' response to those random inputs
    /// ([`PlantFrame::random`]). With `lowest`, the plant is kept to that
    /// many of its lowest undamped modes ([`Plant::truncated`]), with a
    /// residual mode per input unless `static_correction` is off, and the
    /// responses are the truncated plant's.
    LinearPlant {
        inputs: Vec<PlantInput>,
        outputs: Vec<Argument>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        frequencies: Vec<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        motion: Option<PlantMotion>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        random: Option<RandomInput>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        lowest: Option<usize>,
        #[serde(default = "default_true", skip_serializing_if = "is_true")]
        static_correction: bool,
    },
}

/// Random inputs to a linear plant study (Adams/Vibration's input
/// channels with a PSD; see [`crate::vibration`]). Densities are
/// one-sided, per rad/s.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum RandomInput {
    /// White noise of intensity `W` (symmetric, one row and column per
    /// input): the outputs' exact steady covariance, and their densities
    /// at the study's frequencies ([`Plant::white_noise_response`]). A
    /// one-sided density `S` per rad/s is `W = π·S`, and one per Hz is
    /// `W = S/2`.
    WhiteNoise { intensity: Vec<Vec<f64>> },
    /// The inputs' spectral density matrix at each of the study's
    /// frequencies, which must then ascend, at least two of them: the
    /// outputs' densities there, and their covariance over that band
    /// ([`Plant::random_response`]).
    Spectrum { densities: Vec<Vec<Vec<[f64; 2]>>> },
}

impl RandomInput {
    /// Whether the inputs fit `inputs` plant inputs and the study's
    /// `frequencies` ([`codes::BAD_PLANT`] if not), before any solve.
    fn check(&self, inputs: usize, frequencies: &[f64]) -> Result<(), MbdError> {
        match self {
            RandomInput::WhiteNoise { intensity } => check_intensity(inputs, intensity),
            RandomInput::Spectrum { densities } => {
                check_band(frequencies, densities.len())?;
                densities.iter().try_for_each(|s| check_density(inputs, s))
            }
        }
    }

    fn response(&self, plant: &Plant, frequencies: &[f64]) -> Result<RandomResponse, MbdError> {
        match self {
            RandomInput::WhiteNoise { intensity } => plant.white_noise_response(frequencies, intensity),
            RandomInput::Spectrum { densities } => plant.random_response(frequencies, densities),
        }
    }
}

/// A linear plant study's dynamic run: its integrator, and the frame the
/// perturbations are measured in.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct PlantMotion {
    #[serde(default)]
    pub integrator: Integrator,
    #[serde(default)]
    pub reference: ReferenceFrame,
}

/// A linear plant at one output time ([`crate::Plant`]'s matrices, rows),
/// and its frequency response at the study's frequencies: per frequency,
/// per output and input `[re, im]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlantFrame {
    pub a: Vec<Vec<f64>>,
    pub b: Vec<Vec<f64>>,
    pub c: Vec<Vec<f64>>,
    pub d: Vec<Vec<f64>>,
    pub response: Vec<Vec<Vec<[f64; 2]>>>,
    /// The outputs' response to the study's random inputs
    /// ([`RandomInput`]): their densities at the study's frequencies, their
    /// covariance and RMS values.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub random: Option<RandomResponse>,
}

impl PlantFrame {
    /// The frame's plant as a MATLAB or GNU Octave script, as
    /// [`Plant::to_matlab`] writes it, given the frame's `time` and the
    /// study's inputs and outputs ([`Analysis::LinearPlant`]).
    pub fn to_matlab(&self, time: f64, inputs: &[PlantInput], outputs: &[Argument]) -> String {
        matlab_script(time, &self.a, &self.b, &self.c, &self.d, inputs, outputs)
    }

    fn of(
        plant: Plant,
        lowest: Option<(usize, bool)>,
        frequencies: &[f64],
        random: Option<&RandomInput>,
    ) -> Result<Self, MbdError> {
        let plant = match lowest {
            Some((count, correction)) => plant.truncated(count, correction)?,
            None => plant,
        };
        let response = frequencies.iter().map(|w| plant.frequency_response(*w)).collect();
        let random = random.map(|r| r.response(&plant, frequencies)).transpose()?;
        Ok(Self {
            a: plant.a,
            b: plant.b,
            c: plant.c,
            d: plant.d,
            response,
            random,
        })
    }
}

/// Integrator settings as data (the serializable face of [`HhtSettings`]
/// and [`RungeKuttaSettings`]; every field optional in a document,
/// defaulting as [`HhtSettings`] does).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Integrator {
    /// Which integrator: HHT-α (the default) or Dormand–Prince 5(4)
    /// ([`crate::runge_kutta`]), which reads `step`, `error_tol`,
    /// `min_step` and `max_step` only.
    #[serde(skip_serializing_if = "IntegrationMethod::is_hht")]
    pub method: IntegrationMethod,
    pub alpha: f64,
    /// Initial step (variable step) or the step (fixed), s.
    pub step: f64,
    /// Local error tolerance (m / rad); `None` = fixed step.
    pub error_tol: Option<f64>,
    pub min_step: f64,
    /// `None` = unbounded (output times still bound the steps).
    pub max_step: Option<f64>,
    pub max_newton: usize,
    pub newton_tol: f64,
}

impl Default for Integrator {
    fn default() -> Self {
        let d = HhtSettings::default();
        Self {
            method: IntegrationMethod::Hht,
            alpha: d.alpha,
            step: d.step,
            error_tol: d.error_tol,
            min_step: d.min_step,
            max_step: None,
            max_newton: d.max_newton,
            newton_tol: d.newton_tol,
        }
    }
}

/// The integrators a dynamic study can run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IntegrationMethod {
    /// Index-3 HHT-α ([`crate::simulate`]): stiff elements, contact.
    #[default]
    Hht,
    /// Dormand–Prince 5(4) ([`crate::simulate_runge_kutta`]): smooth,
    /// non-stiff motion at tight tolerances.
    DormandPrince,
}

impl IntegrationMethod {
    fn is_hht(&self) -> bool {
        *self == Self::Hht
    }
}

impl From<&Integrator> for RungeKuttaSettings {
    fn from(i: &Integrator) -> Self {
        RungeKuttaSettings {
            step: i.step,
            error_tol: i.error_tol,
            min_step: i.min_step,
            max_step: i.max_step.unwrap_or(f64::INFINITY),
        }
    }
}

impl From<&Integrator> for HhtSettings {
    fn from(i: &Integrator) -> Self {
        HhtSettings {
            alpha: i.alpha,
            step: i.step,
            error_tol: i.error_tol,
            min_step: i.min_step,
            max_step: i.max_step.unwrap_or(f64::INFINITY),
            max_newton: i.max_newton,
            newton_tol: i.newton_tol,
        }
    }
}

/// Output times.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "grid", rename_all = "snake_case")]
pub enum TimeGrid {
    /// `start, start + step, …` up to `end` (inclusive, to rounding).
    Uniform { start: f64, end: f64, step: f64 },
    /// Explicit times (finite, non-decreasing).
    Times { times: Vec<f64> },
}

impl TimeGrid {
    /// The output times.
    pub fn times(&self) -> Result<Vec<f64>, MbdError> {
        let bad = |detail: String| {
            MbdError::new(
                codes::BAD_STUDY,
                detail,
                "give finite times, end ≥ start and a positive step",
            )
        };
        match self {
            TimeGrid::Uniform { start, end, step } => {
                if !(start.is_finite() && end.is_finite() && step.is_finite())
                    || *step <= 0.0
                    || end < start
                {
                    return Err(bad(format!(
                        "unusable uniform grid {start}..{end} by {step}"
                    )));
                }
                let n = ((end - start) / step + 1e-9).floor() as usize;
                if n >= MAX_OUTPUT_TIMES {
                    return Err(bad(format!(
                        "{n} output times exceed the cap {MAX_OUTPUT_TIMES}"
                    )));
                }
                Ok((0..=n).map(|k| start + k as f64 * step).collect())
            }
            TimeGrid::Times { times } => {
                if times.is_empty()
                    || times.iter().any(|t| !t.is_finite())
                    || times.windows(2).any(|w| w[1] < w[0])
                {
                    return Err(bad(
                        "the explicit times must be non-empty, finite and non-decreasing".into(),
                    ));
                }
                Ok(times.clone())
            }
        }
    }
}

/// A measure to report, with the label it carries in the results.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "measure", rename_all = "snake_case")]
pub enum MeasureRequest {
    /// A body-fixed point (body-frame coordinates).
    Point {
        name: String,
        body: BodyId,
        local: DVec3,
    },
    /// A marker's frame and rates.
    Marker { name: String, marker: MarkerId },
    /// Marker `j` relative to marker `i`, expressed in `i`.
    Relative {
        name: String,
        i: MarkerId,
        j: MarkerId,
    },
    /// A joint coordinate and its rates.
    JointCoordinate {
        name: String,
        joint: JointId,
        slot: DriverSlot,
    },
}

impl MeasureRequest {
    pub fn name(&self) -> &str {
        match self {
            MeasureRequest::Point { name, .. }
            | MeasureRequest::Marker { name, .. }
            | MeasureRequest::Relative { name, .. }
            | MeasureRequest::JointCoordinate { name, .. } => name,
        }
    }

    fn check(&self, sys: &System) -> Result<(), MbdError> {
        let missing = |what: String| {
            MbdError::new(
                codes::BAD_STUDY,
                format!("measure {:?}: {what}", self.name()),
                "measure entities of the system the study runs on",
            )
        };
        match self {
            MeasureRequest::Point { body, local, .. } => {
                if !sys.bodies.contains_key(body) {
                    return Err(missing(format!("no body {}", body.0)));
                }
                if !local.is_finite() {
                    return Err(missing("non-finite point".into()));
                }
            }
            MeasureRequest::Marker { marker, .. } => {
                if !sys.markers.contains_key(marker) {
                    return Err(missing(format!("no marker {}", marker.0)));
                }
            }
            MeasureRequest::Relative { i, j, .. } => {
                for m in [i, j] {
                    if !sys.markers.contains_key(m) {
                        return Err(missing(format!("no marker {}", m.0)));
                    }
                }
            }
            MeasureRequest::JointCoordinate { joint, slot, .. } => match sys.joints.get(joint) {
                None => return Err(missing(format!("no joint {}", joint.0))),
                Some(j) if !j.kind.drives(*slot) => {
                    return Err(missing(format!(
                        "{slot:?} is not a coordinate of {:?} joint {}",
                        j.kind, joint.0
                    )))
                }
                Some(_) => {}
            },
        }
        Ok(())
    }

    fn evaluate(&self, sys: &System, frame: &KinematicFrame) -> Option<MeasureValue> {
        Some(match self {
            MeasureRequest::Point { name, body, local } => MeasureValue::Point {
                name: name.clone(),
                motion: frame.point(*body, *local)?,
            },
            MeasureRequest::Marker { name, marker } => MeasureValue::Marker {
                name: name.clone(),
                motion: frame.marker(sys, *marker)?,
            },
            MeasureRequest::Relative { name, i, j } => MeasureValue::Relative {
                name: name.clone(),
                motion: frame.relative(sys, *i, *j)?,
            },
            MeasureRequest::JointCoordinate { name, joint, slot } => {
                MeasureValue::JointCoordinate {
                    name: name.clone(),
                    motion: frame.joint_coordinate(sys, *joint, *slot)?,
                }
            }
        })
    }
}

/// A measured value at one output time.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "measure", rename_all = "snake_case")]
pub enum MeasureValue {
    Point {
        name: String,
        motion: PointMotion,
    },
    Marker {
        name: String,
        motion: MarkerMotion,
    },
    Relative {
        name: String,
        motion: RelativeMotion,
    },
    JointCoordinate {
        name: String,
        motion: JointMotion,
    },
}

/// A body's state at one output time (world frame, body-frame origin).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct BodyResult {
    pub position: DVec3,
    pub rotation: DQuat,
    pub velocity: Twist,
    pub acceleration: Twist,
}

/// A joint's or driver's load at one output time (see [`Reaction`]).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReactionResult {
    pub owner: EquationOwner,
    pub force_on_i: DVec3,
    pub torque_on_i: DVec3,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub effort: Option<f64>,
    /// Whether the model determines the load completely (no redundancy).
    pub unique: bool,
}

impl From<&Reaction> for ReactionResult {
    fn from(r: &Reaction) -> Self {
        Self {
            owner: r.owner,
            force_on_i: r.force_on_i,
            torque_on_i: r.torque_on_i,
            effort: r.effort,
            unique: r.is_unique(),
        }
    }
}

/// Everything reported at one output time.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ResultFrame {
    pub time: f64,
    pub bodies: BTreeMap<BodyId, BodyResult>,
    /// Every active joint's coordinates with their rates (rotations
    /// unwrapped across turns), by id: what the commercial tools plot for
    /// a joint without a measure asked for it. A joint with neither a
    /// rotation nor a translation of its own (spherical, universal, fixed)
    /// is left out.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub joints: BTreeMap<JointId, JointCoordinates>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub reactions: Vec<ReactionResult>,
    /// Every joint friction element's load, in force-element id order
    /// (empty without friction): what the commercial tools plot as a
    /// joint's friction force and torque.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub friction: Vec<FrictionLoad>,
    /// Every contact point's load, in force-element id and point order
    /// (empty without contact).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub contacts: Vec<ContactLoad>,
    /// Every joint limit element's load, in force-element id order (empty
    /// without joint limits): the stop force or torque the commercial
    /// tools plot for a joint at its end.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub limits: Vec<LimitLoad>,
    /// The modes about this frame's equilibrium, lowest frequency first
    /// (modal studies; see [`crate::modal`]).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub modes: Vec<Mode>,
    /// How each of `modes`' energy is shared out, in their order (modal
    /// studies with `energy`; see [`crate::modal_energy`]).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mode_energy: Vec<ModeEnergy>,
    /// The linear plant at this frame (linear plant studies).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plant: Option<PlantFrame>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub measures: Vec<MeasureValue>,
    pub energy: Energy,
    pub momentum: Momentum,
}

impl ResultFrame {
    /// A joint's coordinate in `slot` at this frame
    /// ([`ResultFrame::joints`]): `None` for a joint that is suppressed,
    /// missing, or has no coordinate there.
    pub fn joint_coordinate(&self, joint: JointId, slot: DriverSlot) -> Option<JointMotion> {
        self.joints.get(&joint)?.get(slot)
    }
}

/// A study's results.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StudyResult {
    pub study: String,
    pub analysis: Analysis,
    pub frames: Vec<ResultFrame>,
    /// Redundant constraint equations at the first frame.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub redundant: Vec<EquationRef>,
    /// Integrator work (dynamic studies).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stats: Option<IntegrationStats>,
    /// The sensor that stopped the study ([`crate::sensor`]): its crossing
    /// is the last frame. `None` when the study ran to its last output time.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stopped: Option<SensorEvent>,
}

/// What a frame reports besides its motion: what [`Study::reactions`]
/// asks for, the friction, contact and joint limit loads whenever the
/// system has such elements, and a modal study's modes.
#[derive(Default)]
struct FrameLoads {
    reactions: Vec<Reaction>,
    friction: Vec<FrictionLoad>,
    contacts: Vec<ContactLoad>,
    limits: Vec<LimitLoad>,
    modes: Vec<Mode>,
    mode_energy: Vec<ModeEnergy>,
    plant: Option<PlantFrame>,
}

impl FrameLoads {
    fn of(sys: &System, study: &Study, frame: &DynamicFrame) -> Result<Self, MbdError> {
        Ok(Self {
            reactions: if study.reactions { frame.reactions(sys)? } else { Vec::new() },
            friction: if rubs(sys) { frame.friction(sys)? } else { Vec::new() },
            contacts: if touches(sys) { frame.contacts(sys)? } else { Vec::new() },
            limits: if crate::limit::any(sys) { frame.limits(sys)? } else { Vec::new() },
            modes: Vec::new(),
            mode_energy: Vec::new(),
            plant: None,
        })
    }
}

/// Whether the system has joint friction / contact elements to report.
fn rubs(sys: &System) -> bool {
    sys.forces.values().any(|f| f.friction_joint().is_some())
}

fn touches(sys: &System) -> bool {
    sys.forces.values().any(|f| f.contact_pair().is_some())
}

/// Run a study on a system.
pub fn run_study(sys: &System, study: &Study) -> Result<StudyResult, MbdError> {
    sys.validate()?;
    for m in &study.measures {
        m.check(sys)?;
    }
    let times = study.output.times()?;
    if let Analysis::LinearPlant {
        inputs,
        frequencies,
        random,
        ..
    } = &study.analysis
    {
        if frequencies.iter().any(|w| !(w.is_finite() && *w >= 0.0)) {
            return Err(MbdError::new(
                codes::BAD_STUDY,
                format!("a linear plant study's frequencies must be finite and not negative: {frequencies:?}"),
                "give the frequencies in rad/s, 0 for the static gain",
            ));
        }
        if let Some(random) = random {
            random.check(inputs.len(), frequencies)?;
        }
    }
    let mut stats = None;
    let stopped: Option<SensorEvent>;
    let mut frames = Vec::with_capacity(times.len());
    let mut redundant = None;
    let mut push = |frame: KinematicFrame, loads: FrameLoads| -> Result<(), MbdError> {
        redundant.get_or_insert_with(|| frame.redundant.clone());
        frames.push(result_frame(sys, study, &frame, loads)?);
        Ok(())
    };
    match &study.analysis {
        Analysis::Kinematic => {
            let (sweep, event) = crate::sensor::sweep(
                sys,
                &times,
                |t, prev: Option<&KinematicFrame>| solve_frame(sys, t, prev.map(|p| predict(p, t)).as_ref()),
                |f| crate::sensor::offsets_at(sys, f.time, &f.state, &f.velocity),
            )?;
            stopped = event;
            for frame in sweep {
                // The loads are the inverse dynamics of the driven motion.
                let loads = if study.reactions || rubs(sys) || touches(sys) || crate::limit::any(sys) {
                    let solved = forward_dynamics(sys, frame.time, &frame.state, &frame.velocity)?;
                    FrameLoads::of(sys, study, &solved)?
                } else {
                    FrameLoads::default()
                };
                push(frame, loads)?;
            }
        }
        Analysis::Dynamic { .. } | Analysis::LinearPlant { motion: Some(_), .. } => {
            let (integrator, modes, plant) = match &study.analysis {
                Analysis::Dynamic { integrator, modes, lowest } => (*integrator, modes.map(|m| (m, *lowest)), None),
                Analysis::LinearPlant {
                    inputs,
                    outputs,
                    frequencies,
                    motion: Some(motion),
                    random,
                    lowest,
                    static_correction,
                } => (
                    motion.integrator,
                    None,
                    Some((
                        motion.reference,
                        inputs,
                        outputs,
                        frequencies,
                        random.as_ref(),
                        lowest.map(|count| (count, *static_correction)),
                    )),
                ),
                _ => unreachable!("the arm's patterns"),
            };
            let sim = match integrator.method {
                IntegrationMethod::Hht => simulate(sys, &times, &HhtSettings::from(&integrator))?,
                IntegrationMethod::DormandPrince => {
                    simulate_runge_kutta(sys, &times, &RungeKuttaSettings::from(&integrator))?
                }
            };
            stats = Some(sim.stats);
            stopped = sim.stopped;
            for frame in sim.frames {
                let mut loads = FrameLoads::of(sys, study, &frame)?;
                if let Some((reference, lowest)) = modes {
                    loads.modes = match lowest {
                        None => modal_analysis_in_motion(sys, &frame, reference)?.modes,
                        Some(count) => linearize_in_motion(sys, &frame, reference)?.lowest_modes(count)?,
                    };
                }
                if let Some((reference, inputs, outputs, frequencies, random, lowest)) = plant {
                    let plant = linear_plant_in_motion(sys, &frame, reference, inputs, outputs)?;
                    loads.plant = Some(PlantFrame::of(plant, lowest, frequencies, random)?);
                }
                push(
                    KinematicFrame {
                        time: frame.time,
                        state: frame.state,
                        velocity: frame.velocity,
                        acceleration: frame.acceleration,
                        redundant: frame.redundant,
                    },
                    loads,
                )?;
            }
        }
        Analysis::Static | Analysis::Modal { .. } | Analysis::LinearPlant { motion: None, .. } => {
            let rest = |eq: &crate::dynamics::StaticEquilibrium| -> BTreeMap<BodyId, Twist> {
                eq.state
                    .order()
                    .iter()
                    .map(|id| (*id, Twist::default()))
                    .collect()
            };
            let (sweep, event) = crate::sensor::sweep(
                sys,
                &times,
                |t, prev: Option<&crate::dynamics::StaticEquilibrium>| {
                    static_equilibrium(sys, t, prev.map(|e| &e.state))
                },
                |eq| crate::sensor::offsets_at(sys, eq.time, &eq.state, &rest(eq)),
            )?;
            stopped = event;
            for eq in sweep {
                let time = eq.time;
                let (modes, mode_energy) = match study.analysis {
                    Analysis::Modal { energy, lowest } => {
                        let modal = match lowest {
                            None => modal_analysis(sys, time, &eq.state)?,
                            Some(count) => {
                                let linearization = linearize(sys, time, &eq.state)?;
                                let modes = linearization.lowest_modes(count)?;
                                ModalAnalysis { linearization, modes }
                            }
                        };
                        let shares = if energy {
                            energy_distribution(sys, &eq.state, &modal)?
                        } else {
                            Vec::new()
                        };
                        (modal.modes, shares)
                    }
                    _ => (Vec::new(), Vec::new()),
                };
                let loads = FrameLoads {
                    reactions: if study.reactions { eq.reactions(sys)? } else { Vec::new() },
                    friction: eq.friction.clone(),
                    contacts: if touches(sys) { eq.contacts(sys)? } else { Vec::new() },
                    limits: if crate::limit::any(sys) { eq.limits(sys)? } else { Vec::new() },
                    modes,
                    mode_energy,
                    plant: match &study.analysis {
                        Analysis::LinearPlant {
                            inputs,
                            outputs,
                            frequencies,
                            random,
                            lowest,
                            static_correction,
                            ..
                        } => Some(PlantFrame::of(
                            linear_plant(sys, time, &eq.state, inputs, outputs)?,
                            lowest.map(|count| (count, *static_correction)),
                            frequencies,
                            random.as_ref(),
                        )?),
                        _ => None,
                    },
                };
                let rest = rest(&eq);
                push(
                    KinematicFrame {
                        time,
                        state: eq.state,
                        velocity: rest.clone(),
                        acceleration: rest,
                        redundant: eq.redundant,
                    },
                    loads,
                )?;
            }
        }
    }
    Ok(StudyResult {
        study: study.name.clone(),
        analysis: study.analysis.clone(),
        frames,
        redundant: redundant.unwrap_or_default(),
        stats,
        stopped,
    })
}

/// One output time's results.
fn result_frame(
    sys: &System,
    study: &Study,
    frame: &KinematicFrame,
    loads: FrameLoads,
) -> Result<ResultFrame, MbdError> {
    let bodies = frame
        .state
        .order()
        .iter()
        .map(|id| {
            let (position, rotation) = frame.state.body_pose(*id).expect("own body");
            (
                *id,
                BodyResult {
                    position,
                    rotation,
                    velocity: frame.velocity[id],
                    acceleration: frame.acceleration[id],
                },
            )
        })
        .collect();
    Ok(ResultFrame {
        time: frame.time,
        bodies,
        joints: frame.joint_coordinates(sys),
        reactions: loads.reactions.iter().map(ReactionResult::from).collect(),
        friction: loads.friction,
        contacts: loads.contacts,
        limits: loads.limits,
        modes: loads.modes,
        mode_energy: loads.mode_energy,
        plant: loads.plant,
        measures: study
            .measures
            .iter()
            .filter_map(|m| m.evaluate(sys, frame))
            .collect(),
        energy: energy(sys, &frame.state, &frame.velocity)?,
        momentum: momentum(sys, &frame.state, &frame.velocity)?,
    })
}

fn owner_label(owner: &EquationOwner) -> String {
    match owner {
        EquationOwner::Joint(id) => format!("j{}", id.0),
        EquationOwner::Coupler(id) => format!("c{}", id.0),
        EquationOwner::Driver(i) => format!("d{i}"),
    }
}

/// The columns of a frame and its rates: position, rotation, linear and
/// angular velocity (bodies add their accelerations).
const POSE_RATES: [&str; 13] = [
    "x", "y", "z", "qx", "qy", "qz", "qw", "vx", "vy", "vz", "wx", "wy", "wz",
];

fn pose_rates(position: DVec3, rotation: DQuat, velocity: Twist) -> Vec<f64> {
    let mut v = position.to_array().to_vec();
    v.extend(rotation.to_array());
    v.extend(velocity.linear.to_array());
    v.extend(velocity.angular.to_array());
    v
}

impl StudyResult {
    /// The results as one wide CSV table: a row per output time; columns
    /// `time`, per body `b{id}.{x,y,z,qx,qy,qz,qw,vx,vy,vz,wx,wy,wz,ax,ay,az,alx,aly,alz}`,
    /// per joint coordinate `j{id}.rotation.{q,qd,qdd}` and
    /// `j{id}.translation.{q,qd,qdd}` (those the joint has), per reaction `j{id}` / `d{index}` `.{fx,fy,fz,tx,ty,tz}` (+ `.effort`
    /// for drivers), per joint friction element `e{id}.{load,slip,mu,torque,force}`
    /// ([`FrictionLoad`]), per contact element
    /// `e{id}.{fx,fy,fz,tx,ty,tz,normal,depth}` (the total force on its
    /// first geometry and its torque about that geometry's marker origin,
    /// the summed normal force and the deepest penetration), per joint
    /// limit element `e{id}.{q,overshoot,effort}` ([`LimitLoad`]), per
    /// mode `mode{k}.{hz,zeta}` (natural frequency and damping ratio, `k`
    /// from 1; as many as the frame with the most modes has, `NaN` past a
    /// frame's own), and with the modes' energy distribution each mode's
    /// shares `mode{k}.kinetic.b{id}` (per body),
    /// `mode{k}.strain.{gravity,e{id}}` and `mode{k}.dissipation.e{id}` (per
    /// force element; `NaN` where a mode stores or dissipates nothing), per
    /// linear plant response `plant.y{o}.u{i}@{ω}.{re,im}` (output `o` from
    /// input `i`, both from 1, at each of the study's frequencies), and with
    /// random inputs each output's power spectral density
    /// `plant.y{o}.psd@{ω}` and its RMS value `plant.y{o}.rms`, per measure
    /// its name with its components, then the
    /// energy (`kinetic`, `gravity`, `elastic`) and momentum
    /// (`px..pz`, `hx..hz`). World frame, SI; values in Rust's shortest
    /// round-trip decimal form.
    pub fn to_csv(&self) -> String {
        let mode_columns = self.frames.iter().map(|f| f.modes.len()).max().unwrap_or(0);
        // The bodies and force elements the modes' energy is shared among.
        let shared = self.frames.iter().any(|f| !f.mode_energy.is_empty());
        let mut sharers: BTreeSet<BodyId> = BTreeSet::new();
        let mut loads: BTreeSet<ForceId> = BTreeSet::new();
        for e in self.frames.iter().flat_map(|f| &f.mode_energy) {
            sharers.extend(e.kinetic.keys());
            for l in [&e.strain, &e.dissipation].into_iter().flatten() {
                loads.extend(l.elements.keys());
            }
        }
        let mut header: Vec<String> = vec!["time".into()];
        let mut body = String::new();
        for (k, frame) in self.frames.iter().enumerate() {
            let mut row = vec![frame.time];
            let mut push = |label: &str, values: &[f64], names: &[&str]| {
                if k == 0 {
                    header.extend(names.iter().map(|n| format!("{label}.{n}")));
                }
                row.extend_from_slice(values);
            };
            for (id, b) in &frame.bodies {
                let mut v = pose_rates(b.position, b.rotation, b.velocity);
                v.extend(b.acceleration.linear.to_array());
                v.extend(b.acceleration.angular.to_array());
                let names: Vec<&str> = POSE_RATES
                    .iter()
                    .copied()
                    .chain(["ax", "ay", "az", "alx", "aly", "alz"])
                    .collect();
                push(&format!("b{}", id.0), &v, &names);
            }
            for (id, c) in &frame.joints {
                for (slot, motion) in [("rotation", c.rotation), ("translation", c.translation)] {
                    if let Some(m) = motion {
                        push(&format!("j{}.{slot}", id.0), &[m.value, m.velocity, m.acceleration], &["q", "qd", "qdd"]);
                    }
                }
            }
            for r in &frame.reactions {
                let mut v = [r.force_on_i.to_array(), r.torque_on_i.to_array()].concat();
                let mut names = vec!["fx", "fy", "fz", "tx", "ty", "tz"];
                if let Some(e) = r.effort {
                    v.push(e);
                    names.push("effort");
                }
                push(&owner_label(&r.owner), &v, &names);
            }
            for f in &frame.friction {
                push(
                    &format!("e{}", f.force_element.0),
                    &[f.normal_load, f.slip, f.coefficient, f.torque, f.force],
                    &["load", "slip", "mu", "torque", "force"],
                );
            }
            for points in frame.contacts.chunk_by(|a, b| a.force_element == b.force_element) {
                let force = points.iter().fold(DVec3::ZERO, |sum, p| {
                    sum + p.normal_force * p.normal + p.friction_force
                });
                let torque = points.iter().fold(DVec3::ZERO, |sum, p| sum + p.torque);
                let normal = points.iter().map(|p| p.normal_force).sum::<f64>();
                let depth = points.iter().map(|p| p.depth).fold(f64::NEG_INFINITY, f64::max);
                push(
                    &format!("e{}", points[0].force_element.0),
                    &[force.x, force.y, force.z, torque.x, torque.y, torque.z, normal, depth],
                    &["fx", "fy", "fz", "tx", "ty", "tz", "normal", "depth"],
                );
            }
            for l in &frame.limits {
                push(
                    &format!("e{}", l.force_element.0),
                    &[l.coordinate, l.overshoot, l.effort],
                    &["q", "overshoot", "effort"],
                );
            }
            for k in 0..mode_columns {
                let values = frame
                    .modes
                    .get(k)
                    .map_or([f64::NAN; 2], |m| [m.frequency_hz, m.damping_ratio]);
                push(&format!("mode{}", k + 1), &values, &["hz", "zeta"]);
                if shared {
                    let e = frame.mode_energy.get(k);
                    let (strain, dissipation) =
                        (e.and_then(|e| e.strain.as_ref()), e.and_then(|e| e.dissipation.as_ref()));
                    let share = |l: Option<&LoadShares>, id: &ForceId| {
                        l.and_then(|l| l.elements.get(id)).copied().unwrap_or(f64::NAN)
                    };
                    let mut values = Vec::new();
                    let mut names = Vec::new();
                    for id in &sharers {
                        values.push(e.and_then(|e| e.kinetic.get(id)).map_or(f64::NAN, |s| s.total));
                        names.push(format!("kinetic.b{}", id.0));
                    }
                    values.push(strain.map_or(f64::NAN, |l| l.gravity));
                    names.push("strain.gravity".into());
                    for id in &loads {
                        values.push(share(strain, id));
                        names.push(format!("strain.e{}", id.0));
                    }
                    for id in &loads {
                        values.push(share(dissipation, id));
                        names.push(format!("dissipation.e{}", id.0));
                    }
                    let names: Vec<&str> = names.iter().map(String::as_str).collect();
                    push(&format!("mode{}", k + 1), &values, &names);
                }
            }
            if let (Some(plant), Analysis::LinearPlant { frequencies, .. }) = (&frame.plant, &self.analysis) {
                for (w, response) in frequencies.iter().zip(&plant.response) {
                    for (o, row) in response.iter().enumerate() {
                        for (i, h) in row.iter().enumerate() {
                            push(&format!("plant.y{}.u{}@{w}", o + 1, i + 1), h, &["re", "im"]);
                        }
                    }
                }
                if let Some(random) = &plant.random {
                    for (w, density) in frequencies.iter().zip(&random.psd) {
                        for (o, row) in density.iter().enumerate() {
                            push(&format!("plant.y{}", o + 1), &[row[o][0]], &[&format!("psd@{w}")]);
                        }
                    }
                    for (o, rms) in random.rms.iter().enumerate() {
                        push(&format!("plant.y{}", o + 1), &[*rms], &["rms"]);
                    }
                }
            }
            for m in &frame.measures {
                match m {
                    MeasureValue::Point { name, motion } => push(
                        name,
                        &[
                            motion.position.to_array(),
                            motion.velocity.to_array(),
                            motion.acceleration.to_array(),
                        ]
                        .concat(),
                        &["x", "y", "z", "vx", "vy", "vz", "ax", "ay", "az"],
                    ),
                    MeasureValue::Marker { name, motion } => push(
                        name,
                        &pose_rates(motion.position, motion.rotation, motion.velocity),
                        &POSE_RATES,
                    ),
                    MeasureValue::Relative { name, motion } => push(
                        name,
                        &[
                            motion.displacement.to_array(),
                            motion.velocity.to_array(),
                            motion.acceleration.to_array(),
                            motion.angular_velocity.to_array(),
                        ]
                        .concat(),
                        &["dx", "dy", "dz", "vx", "vy", "vz", "ax", "ay", "az", "wx", "wy", "wz"],
                    ),
                    MeasureValue::JointCoordinate { name, motion } => push(
                        name,
                        &[motion.value, motion.velocity, motion.acceleration],
                        &["q", "qd", "qdd"],
                    ),
                }
            }
            let (e, p) = (frame.energy, frame.momentum);
            push(
                "energy",
                &[e.kinetic, e.gravity, e.elastic],
                &["kinetic", "gravity", "elastic"],
            );
            push(
                "momentum",
                &[p.linear.to_array(), p.angular.to_array()].concat(),
                &["px", "py", "pz", "hx", "hy", "hz"],
            );
            let cells: Vec<String> = row.iter().map(|v| format!("{v}")).collect();
            body.push_str(&cells.join(","));
            body.push('\n');
        }
        let mut out = header.join(",");
        out.push('\n');
        out.push_str(&body);
        out
    }
}
