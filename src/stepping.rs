//! The stepping both integrators share ([`crate::simulate`]'s HHT-α and
//! [`crate::simulate_runge_kutta`]'s Dormand–Prince): steps landing on
//! every output time, the error test's verdicts and retries, contact events
//! located on step boundaries ([`crate::integrate`], "Contact events") and
//! the sensors that stop a run at their crossing. A step method only
//! attempts single steps ([`Stepper`]).

use std::fmt::Debug;

use crate::dynamics::{output_frame, DynamicFrame};
use crate::error::{codes, MbdError};
use crate::integrate::{IntegrationStats, Simulation};
use crate::kinematics::{KinematicState, Problem};
use crate::sensor::SensorEvent;
use crate::system::System;

/// Contact events: while a contact point closes, its penetration may at
/// most triple in a step.
const EVENT_GROWTH: f64 = 3.0;

/// The step settings [`drive`] reads.
pub(crate) struct Stepping {
    /// The first step with error control, the fixed one without (s).
    pub(crate) step: f64,
    pub(crate) error_tol: Option<f64>,
    pub(crate) min_step: f64,
}

impl Stepping {
    /// Whether these settings and `max_step` can run: the steps and the
    /// tolerance positive and finite (`max_step` may be infinite), with
    /// `min_step ≤ step ≤ max_step`.
    pub(crate) fn usable(&self, max_step: f64) -> bool {
        let positive = |v: f64| v.is_finite() && v > 0.0;
        positive(self.step)
            && positive(self.min_step)
            && self.min_step <= self.step
            && self.step <= max_step
            && self.error_tol.is_none_or(positive)
    }
}

/// [`codes::BAD_INTEGRATOR_SETTINGS`] for `settings`.
pub(crate) fn unusable(settings: &impl Debug, hint: &'static str) -> MbdError {
    MbdError::new(
        codes::BAD_INTEGRATOR_SETTINGS,
        format!("unusable integrator settings: {settings:?}"),
        hint,
    )
}

/// A step method [`drive`] runs.
pub(crate) trait Stepper {
    /// The method's state at an accepted instant.
    type Point;
    /// What failed when the method's attempts keep failing ([`too_small`]).
    const FAILURE: &'static str;
    /// A point's time, pose and (flat) velocity.
    fn instant(point: &Self::Point) -> (f64, &KinematicState, &[f64]);
    /// One attempt at the step from `from` to `t1`, `h` long: its end, the
    /// watched gaps there ([`Events::gaps`]; empty without `events`) and the
    /// error test's verdict. `None` when the method fails; the step is then
    /// retried at half the length.
    fn attempt(
        &mut self,
        from: &Self::Point,
        t1: f64,
        h: f64,
        events: Option<&Events>,
        stats: &mut IntegrationStats,
    ) -> Result<Option<Attempt<Self::Point>>, MbdError>;
}

/// A step attempt the method could take.
pub(crate) struct Attempt<P> {
    pub(crate) end: P,
    pub(crate) gaps: Vec<(f64, f64)>,
    pub(crate) control: Control,
}

/// The error test of a step.
pub(crate) enum Control {
    /// Accept; `Some` proposes the next controller step, `None` keeps it.
    Accept(Option<f64>),
    /// Reject; retry with (at most) this step.
    Reject(f64),
}

/// Contact-event control, on with error control in a system with
/// contact or joint limits: steps begin and end a contact (or a stop) at
/// first touch and last release, to the error tolerance. The penalty force
/// is not smooth there (it starts, or stops, at zero penetration), and the
/// error estimate only compares a step's two ends — it cannot see a contact
/// a step jumps into and out of, nor where in a step a contact began.
pub(crate) struct Events {
    /// How far past first touch or last release a step may carry a
    /// contact point (m) or a stop (rad / m): the error tolerance.
    band: f64,
}

impl Events {
    /// Event control for a run at `error_tol` (none at a fixed step, or
    /// without contact or joint limits).
    pub(crate) fn new(sys: &System, error_tol: Option<f64>) -> Option<Self> {
        let contact = sys.forces.values().any(|f| f.contact_pair().is_some());
        let stops = crate::limit::any(sys);
        error_tol.filter(|_| contact || stops).map(|band| Self { band })
    }

    /// The watched contact points' and stops' `(penetration, closing
    /// speed)` at a pose `params` and velocity `v`
    /// ([`crate::contact::watched`], [`crate::limit::watched`]).
    pub(crate) fn gaps(&self, problem: &Problem, params: &[f64], v: &[f64]) -> Result<Vec<(f64, f64)>, MbdError> {
        let vel = problem.twists(v);
        let mut out = crate::contact::watched(problem, params, &vel)?;
        out.extend(crate::limit::watched(problem, params, &vel));
        Ok(out)
    }

    /// The longest step the closing points allow at their present speed:
    /// a gap closes to at most half the band past first touch, and a
    /// penetration at most triples — so a contact is entered on a step
    /// boundary and its force builds up over steps the error estimate
    /// sees, however fast the approach (no step passes through a thin
    /// part).
    pub(crate) fn cap(&self, gaps: &[(f64, f64)]) -> f64 {
        gaps.iter()
            .filter(|(_, closing)| *closing > 0.0)
            .map(|&(depth, closing)| ((EVENT_GROWTH * depth).max(0.5 * self.band) - depth) / closing)
            .fold(f64::INFINITY, f64::min)
    }

    /// A step that carried a point more than the band past first touch,
    /// or out of a contact from deeper than the band: the step that would
    /// end where the penetration is half the band (secant), just past the
    /// touch or just before the release; `None` when the step is fine.
    pub(crate) fn locate(&self, before: &[(f64, f64)], after: &[(f64, f64)], h: f64) -> Option<f64> {
        let band = self.band;
        before
            .iter()
            .zip(after)
            .filter(|((p0, _), (p1, _))| (*p0 <= 0.0 && *p1 > band) || (*p0 > band && *p1 <= 0.0))
            .map(|((p0, _), (p1, _))| h * (0.5 * band - p0) / (p1 - p0))
            .reduce(f64::min)
    }
}

/// An output grid a run can take: non-empty, finite, non-decreasing.
pub(crate) fn check_grid(times: &[f64]) -> Result<(), MbdError> {
    if times.is_empty() || times.iter().any(|t| !t.is_finite()) || times.windows(2).any(|w| w[1] < w[0]) {
        return Err(MbdError::new(
            codes::BAD_TIME_GRID,
            "the output grid must be non-empty, finite and non-decreasing",
            "pass output times in ascending order, starting at the initial time",
        ));
    }
    Ok(())
}

pub(crate) fn too_small(time: f64, h: f64, why: &str) -> MbdError {
    MbdError::new(
        codes::INTEGRATION_FAILED,
        format!("{why} at t = {time}: the step fell to {h:.3e} s, below the minimum"),
        "the motion may reach a lock-up/toggle position, or the system is too stiff for the tolerance (raise min_step or the error tolerance)",
    )
}

/// The projected output frame at a point.
fn frame_at(sys: &System, time: f64, state: &KinematicState, v: &[f64]) -> Result<DynamicFrame, MbdError> {
    let problem = Problem::new(sys, time, &state.angles);
    output_frame(&problem, state, &problem.twists(v))
}

/// Run `stepper` over an output grid (checked: [`check_grid`]) from the
/// dynamic initial condition `first`, where its point is `start`: one
/// frame per output time, up to the sensor that stops the run.
pub(crate) fn drive<S: Stepper>(
    sys: &System,
    times: &[f64],
    first: DynamicFrame,
    start: S::Point,
    stepper: &mut S,
    stepping: &Stepping,
) -> Result<Simulation, MbdError> {
    let events = Events::new(sys, stepping.error_tol);
    // The sensors' offsets at a point (empty without sensors).
    let sense = |p: &S::Point| -> Vec<f64> {
        if sys.sensors.is_empty() {
            return Vec::new();
        }
        let (time, state, v) = S::instant(p);
        let problem = Problem::new(sys, time, &state.angles);
        crate::sensor::offsets(&problem, &state.params, &problem.twists(v))
    };
    let mut point = start;
    let mut gaps = match &events {
        Some(events) => {
            let (time, state, v) = S::instant(&point);
            events.gaps(&Problem::new(sys, time, &state.angles), &state.params, v)?
        }
        None => Vec::new(),
    };
    let mut sensed = sense(&point);
    let mut frames = vec![first];
    let mut stats = IntegrationStats::default();
    // The controller's step (fixed step: the nominal one).
    let mut h_ctrl = stepping.step;
    for &target in &times[1..] {
        let time_eps = 1e-12 * target.abs().max(1.0);
        loop {
            let now = S::instant(&point).0;
            let remaining = target - now;
            if remaining <= time_eps {
                break;
            }
            let mut h = if stepping.error_tol.is_some() {
                // Spread the way to the output time evenly: no sliver step
                // before each output (a sudden step change re-excites the
                // index-3 λ oscillation and spoils the next error estimate).
                remaining / (remaining / h_ctrl - 1e-9).ceil().max(1.0)
            } else {
                h_ctrl.min(remaining)
            };
            if let Some(events) = &events {
                h = h.min(events.cap(&gaps).max(stepping.min_step));
            }
            // After a rejection the accepted step may not grow (the standard
            // guard against reject / grow oscillation).
            let mut retried = false;
            loop {
                let t1 = if remaining - h <= time_eps { target } else { now + h };
                let h_step = t1 - now;
                let Some(Attempt { end: next, gaps: next_gaps, control }) =
                    stepper.attempt(&point, t1, h_step, events.as_ref(), &mut stats)?
                else {
                    stats.rejected += 1;
                    retried = true;
                    h *= 0.5;
                    if stepping.error_tol.is_some() {
                        h_ctrl = h;
                    }
                    if h < stepping.min_step {
                        return Err(too_small(now, h, S::FAILURE));
                    }
                    continue;
                };
                // Not at the minimum step: neither the step taken nor the
                // one asked for, which the location clamps to it exactly
                // (`h_step`, read back from the clock, may round a hair
                // above it, and the same step was retried forever).
                let located = events
                    .as_ref()
                    .filter(|_| h > stepping.min_step && h_step > stepping.min_step)
                    .and_then(|e| e.locate(&gaps, &next_gaps, h_step));
                if let Some(located) = located {
                    stats.rejected += 1;
                    retried = true;
                    h = located.min(0.9 * h_step).max(stepping.min_step);
                    continue;
                }
                let proposal = match control {
                    Control::Reject(proposal) => {
                        stats.rejected += 1;
                        retried = true;
                        h = proposal.min(0.9 * h_step);
                        h_ctrl = h;
                        if h < stepping.min_step {
                            return Err(too_small(now, h, "the local error test failed"));
                        }
                        continue;
                    }
                    Control::Accept(proposal) => proposal,
                };
                let next_sensed = sense(&next);
                if let Some((i, fraction)) = crate::sensor::first_crossing(sys, &sensed, &next_sensed) {
                    let sensor = sys.sensors.values().nth(i).expect("own sensor");
                    if next_sensed[i].abs() > sensor.tolerance && h_step > 2.0 * stepping.min_step {
                        // Land on the crossing: the step again, to the
                        // secant estimate of where it lies — strictly
                        // shorter, and no shorter than the minimum step (a
                        // crossing within that is as found as it gets).
                        stats.rejected += 1;
                        retried = true;
                        h = (fraction * h_step).min(0.999_999 * h_step).max(stepping.min_step);
                        continue;
                    }
                    // The crossing, to the sensor's tolerance (or to the
                    // minimum step): the last frame.
                    stats.steps += 1;
                    let (time, state, v) = S::instant(&next);
                    frames.push(frame_at(sys, time, state, v)?);
                    let stopped = SensorEvent {
                        sensor: sensor.id,
                        time,
                        value: next_sensed[i] + sensor.threshold,
                    };
                    return Ok(Simulation {
                        frames,
                        stats,
                        stopped: Some(stopped),
                    });
                }
                sensed = next_sensed;
                // (Spread steps are at least half the controller step, so
                // their proposals are representative.) Under error control
                // no growth right after a rejection; a fixed step returns to
                // the nominal one.
                if let Some(p) = proposal {
                    h_ctrl = p;
                }
                if retried && stepping.error_tol.is_some() {
                    h_ctrl = h_ctrl.min(h_step);
                }
                point = next;
                gaps = next_gaps;
                stats.steps += 1;
                break;
            }
        }
        let (_, state, v) = S::instant(&point);
        frames.push(frame_at(sys, target, state, v)?);
    }
    Ok(Simulation {
        frames,
        stats,
        stopped: None,
    })
}
