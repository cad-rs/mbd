//! Sensors (Adams `SENSOR`, the sensors of SolidWorks Motion and Inventor):
//! a measure watched against a threshold. When the measure crosses the
//! threshold the way the sensor watches, the run stops there. Its last
//! frame lies on the crossing to the sensor's tolerance, and the result
//! names the sensor ([`SensorEvent`]).
//!
//! The measure is a force function's [`Argument`]: time, a joint
//! coordinate or its rate, the distance between two markers or its rate,
//! a marker's displacement, velocity, angle or angular velocity relative to
//! another along one of that one's axes.
//! A dynamic run locates the crossing in its step control: a step that
//! carries a sensor across is retried at the secant estimate of the
//! crossing until the measure lands within the tolerance. A kinematic or
//! static sweep solves between the two output times that bracket the
//! crossing (regula falsi), each solve seeded from the bracket's left end.
//!
//! A measure that starts past its threshold, or on it, has to come back
//! across it: only a crossing fires a sensor. A sensor watches; it is not
//! a constraint and it applies no load.

use serde::{Deserialize, Serialize};

use crate::force::Argument;
use crate::kinematics::{Problem, Twist};
use crate::system::System;

/// Stable sensor identity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct SensorId(pub u64);

/// Which way a sensor's measure has to cross its threshold.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Crossing {
    /// From below to at or above.
    Rising,
    /// From above to at or below.
    Falling,
    /// Either way.
    #[default]
    Either,
}

/// A sensor: stop the run when `measure` crosses `threshold`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Sensor {
    pub id: SensorId,
    pub name: String,
    /// What is watched (rad / m, their rates, or s).
    pub measure: Argument,
    /// The value whose crossing stops the run.
    pub threshold: f64,
    #[serde(default)]
    pub crossing: Crossing,
    /// How close to the threshold the last frame's measure lands, in the
    /// measure's units.
    #[serde(default = "default_tolerance")]
    pub tolerance: f64,
}

fn default_tolerance() -> f64 {
    1.0e-6
}

/// The sensor that stopped a run, when, and its measure there.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SensorEvent {
    pub sensor: SensorId,
    pub time: f64,
    pub value: f64,
}

impl Sensor {
    /// Whether the numbers are usable.
    pub(crate) fn check(&self) -> Result<(), &'static str> {
        if !self.threshold.is_finite() {
            return Err("a sensor needs a finite threshold");
        }
        if !(self.tolerance.is_finite() && self.tolerance > 0.0) {
            return Err("a sensor needs a positive tolerance");
        }
        Ok(())
    }

    /// Whether the measure went across the threshold the way this sensor
    /// watches, from offset `before` to offset `after` (measure less
    /// threshold).
    pub(crate) fn crossed(&self, before: f64, after: f64) -> bool {
        let rising = before < 0.0 && after >= 0.0;
        let falling = before > 0.0 && after <= 0.0;
        match self.crossing {
            Crossing::Rising => rising,
            Crossing::Falling => falling,
            Crossing::Either => rising || falling,
        }
    }

    /// Whether the measure reached the threshold, from offset `before` to
    /// offset `after`: it crossed ([`Sensor::crossed`]), or it closed in
    /// from the side this sensor watches from and is within the tolerance
    /// (Adams' `VALUE ± ERROR`). A run stops on the first instant that
    /// reaches it.
    pub(crate) fn reached(&self, before: f64, after: f64) -> bool {
        let side = match self.crossing {
            Crossing::Rising => before < 0.0,
            Crossing::Falling => before > 0.0,
            Crossing::Either => before != 0.0,
        };
        let closing = side && after * before > 0.0 && after.abs() < before.abs();
        self.crossed(before, after) || (closing && after.abs() <= self.tolerance)
    }
}

/// Every sensor's measure less its threshold at a state, in sensor id
/// order (empty without sensors).
pub(crate) fn offsets(problem: &Problem, params: &[f64], vel: &[Twist]) -> Vec<f64> {
    problem
        .sys
        .sensors
        .values()
        .map(|s| crate::dynamics::argument_value(problem, params, vel, &s.measure) - s.threshold)
        .collect()
}

/// The sensor that fired between two instants with offsets `before` and
/// `after` ([`offsets`]): of those that reached their threshold
/// ([`Sensor::reached`]), the one whose secant crossing comes first, with
/// that crossing's fraction of the interval (1 for a sensor that closed in
/// to its tolerance without crossing).
pub(crate) fn first_crossing(sys: &System, before: &[f64], after: &[f64]) -> Option<(usize, f64)> {
    sys.sensors
        .values()
        .zip(before.iter().zip(after))
        .enumerate()
        .filter(|(_, (s, (b, a)))| s.reached(**b, **a))
        .map(|(i, (s, (b, a)))| (i, if s.crossed(*b, *a) { b / (b - a) } else { 1.0 }))
        .min_by(|x, y| x.1.total_cmp(&y.1))
}

/// The sensors' offsets of a solved instant (a kinematic frame, a static
/// equilibrium at rest).
pub(crate) fn offsets_at(
    sys: &System,
    time: f64,
    state: &crate::kinematics::KinematicState,
    velocity: &std::collections::BTreeMap<crate::body::BodyId, Twist>,
) -> Vec<f64> {
    if sys.sensors.is_empty() {
        return Vec::new();
    }
    let problem = Problem::new(sys, time, &state.angles);
    offsets(&problem, &state.params, &crate::dynamics::slot_twists(sys, velocity))
}

/// How many solves a sweep spends on one crossing at most.
const MAX_REFINE: usize = 100;

/// A sweep of solves over the output times that stops at the first sensor
/// crossing. `solve(t, seed)` solves at `t` from a neighbouring solution;
/// `sense` gives a solution's offsets ([`offsets`]). A crossing between
/// two solved output times is located by regula falsi (Illinois), each
/// solve seeded from the bracket's left end, until the measure lies within
/// the sensor's tolerance; that solution is the sweep's last.
pub(crate) fn sweep<F>(
    sys: &System,
    times: &[f64],
    mut solve: impl FnMut(f64, Option<&F>) -> Result<F, crate::error::MbdError>,
    sense: impl Fn(&F) -> Vec<f64>,
) -> Result<(Vec<F>, Option<SensorEvent>), crate::error::MbdError> {
    let mut out: Vec<F> = Vec::with_capacity(times.len());
    let mut sensed: Vec<f64> = Vec::new();
    for (k, &t) in times.iter().enumerate() {
        let solved = solve(t, out.last())?;
        let offsets = sense(&solved);
        let fired = if k == 0 { None } else { first_crossing(sys, &sensed, &offsets) };
        let Some((i, _)) = fired else {
            out.push(solved);
            sensed = offsets;
            continue;
        };
        let sensor = sys.sensors.values().nth(i).expect("own sensor");
        let (mut ta, mut ga) = (times[k - 1], sensed[i]);
        let (mut tb, mut gb, mut b) = (t, offsets[i], solved);
        // Illinois halves the value of an end kept twice; `at_b` is b's own.
        let mut at_b = gb;
        let mut left: Option<F> = None;
        let mut kept_a = None;
        for _ in 0..MAX_REFINE {
            if at_b.abs() <= sensor.tolerance || tb - ta <= 1.0e-12 * tb.abs().max(1.0) {
                break;
            }
            let tm = ta + (tb - ta) * ga / (ga - gb);
            let seed = left.as_ref().or(out.last());
            let m = solve(tm, seed)?;
            let gm = sense(&m)[i];
            if sensor.crossed(ga, gm) {
                (tb, gb, at_b, b) = (tm, gm, gm, m);
                if kept_a == Some(true) {
                    ga *= 0.5;
                }
                kept_a = Some(true);
            } else {
                (ta, ga) = (tm, gm);
                left = Some(m);
                if kept_a == Some(false) {
                    gb *= 0.5;
                }
                kept_a = Some(false);
            }
        }
        out.push(b);
        let stopped = SensorEvent {
            sensor: sensor.id,
            time: tb,
            value: at_b + sensor.threshold,
        };
        return Ok((out, Some(stopped)));
    }
    Ok((out, None))
}
