//! Explicit Runge–Kutta integration: Dormand–Prince 5(4), the counterpart
//! of Adams' non-stiff integrators (`ABAM`, `RKF45`) beside HHT-α.
//!
//! **When.** For smooth, non-stiff motion at tight tolerances. HHT-α is
//! second order, so each tenfold tightening of its tolerance costs it about
//! 2.2 times the steps (`examples/stiffness.rs`). Dormand–Prince is fifth
//! order and costs 1.6 times. On a body tumbling for ten seconds it keeps
//! the energy to 3.4e-9 in 251 steps where HHT keeps it to 2.0e-6 in 4 748
//! (both at 1e-8). An explicit method's step is bounded by the fastest
//! motion in the model, however well damped. Stiff elements and penalty
//! contact are HHT's: there the error control holds a Runge–Kutta step to
//! that bound.
//!
//! **The equations** are the index-1 form: the accelerations of the forward
//! dynamics (`M·v̇ + Jᵀλ = Q − b`, `J·v̇ = ṡ̇ − γ`) at each stage. The
//! positions follow the velocities, the rotations on their Lie group:
//! a stage's rotation is `exp(θ)·R`, with `θ` built from the stage rates
//! `dexp⁻¹_θ(ω)` (Munthe-Kaas), so the fifth order holds for spatial
//! motion too.
//!
//! **The constraints** drift off an index-1 solution, so every accepted
//! step is projected back onto them: the positions by the minimum-norm
//! Newton the position solve uses, the velocities onto `J·v = ṡ` in the
//! kinetic-energy norm (as the dynamic initial condition does).
//!
//! **First same as last.** A step's last stage is evaluated at its end
//! once that is projected, which is where the next step's first stage is,
//! so a step costs six forward-dynamics evaluations, not seven. The
//! fifth-order solution does not use the last stage; only the error
//! estimate does, at the projected end rather than the unprojected one.
//!
//! **The error** of a step is the embedded fourth-order estimate: the
//! larger of the position error and `h` times the velocity error, in m and
//! rad, against the same tolerance as HHT's. Steps land on the output
//! times, contact events and sensors are located as HHT locates them, and
//! every output frame is projected the same way.

use crate::dynamics::{accelerations, dynamic_ic, flatten, output_frame, project_velocity, slot_twists};
use crate::error::{codes, MbdError};
use crate::integrate::{check_grid, too_small, Events, IntegrationStats, Simulation, DEFAULT_ERROR_TOL};
use crate::kinematics::{sparse_position, KinematicState, Problem, BODY_TWIST};
use crate::linalg::inf_norm;
use crate::sensor::SensorEvent;
use crate::system::System;

/// Dormand–Prince 5(4): nodes, stage weights, fifth-order weights and the
/// error weights (fifth minus fourth order).
const C: [f64; 7] = [0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0];
const A: [[f64; 6]; 7] = [
    [0.0; 6],
    [1.0 / 5.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0],
    [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0],
    [19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0, 0.0],
    [9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0, 0.0],
    [35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0],
];
const B: [f64; 7] = [35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0, 0.0];
const E: [f64; 7] = [
    71.0 / 57600.0,
    0.0,
    -71.0 / 16695.0,
    71.0 / 1920.0,
    -17253.0 / 339200.0,
    22.0 / 525.0,
    -1.0 / 40.0,
];

/// Step controller: safety factor, and the largest growth and shrink per
/// step.
const SAFETY: f64 = 0.9;
const MAX_GROWTH: f64 = 5.0;
const MAX_SHRINK: f64 = 0.2;

/// Settings of a Runge–Kutta run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RungeKuttaSettings {
    /// Initial step with error control, the step without (s). Steps are
    /// shortened to land on every output time.
    pub step: f64,
    /// Local error tolerance per step (m / rad, see the module notes):
    /// `Some` = variable step, `None` = the fixed step.
    pub error_tol: Option<f64>,
    pub min_step: f64,
    pub max_step: f64,
}

impl Default for RungeKuttaSettings {
    /// Variable step at [`DEFAULT_ERROR_TOL`] from 1 ms, steps in
    /// `[1e-9 s, ∞)` (output times still bound them).
    fn default() -> Self {
        Self {
            step: 1.0e-3,
            error_tol: Some(DEFAULT_ERROR_TOL),
            min_step: 1.0e-9,
            max_step: f64::INFINITY,
        }
    }
}

fn check_settings(settings: &RungeKuttaSettings) -> Result<(), MbdError> {
    let positive = |v: f64| v.is_finite() && v > 0.0;
    let ok = positive(settings.step)
        && positive(settings.min_step)
        && settings.max_step > 0.0
        && settings.min_step <= settings.step
        && settings.step <= settings.max_step
        && settings.error_tol.is_none_or(positive);
    if ok {
        Ok(())
    } else {
        Err(MbdError::new(
            codes::BAD_INTEGRATOR_SETTINGS,
            format!("unusable integrator settings: {settings:?}"),
            "steps and tolerances must be positive and finite with min_step ≤ step ≤ max_step",
        ))
    }
}

/// An integrator state: the pose, the tangent velocity and the
/// acceleration the forward dynamics gives there, at a time.
#[derive(Clone)]
struct Point {
    time: f64,
    state: KinematicState,
    v: Vec<f64>,
    acc: Vec<f64>,
}

/// `dexp⁻¹_θ(ω)` to the order Dormand–Prince needs: the rate of the
/// rotation vector `θ` of `exp(θ)·R₀` that turns at the world angular
/// velocity `ω`.
fn dexp_inverse(theta: [f64; 3], w: [f64; 3]) -> [f64; 3] {
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let tw = cross(theta, w);
    let ttw = cross(theta, tw);
    [0, 1, 2].map(|i| w[i] - 0.5 * tw[i] + ttw[i] / 12.0)
}

/// One Dormand–Prince step of `h` from `from`: its end, projected onto the
/// constraints, and its error estimate. `None` when the projection fails
/// (the step is retried shorter). First same as last: the first stage is
/// `from`'s own acceleration, and the last is evaluated at the projected
/// end, where the next step's first stage is (the fifth-order solution
/// does not use it, `B[6] = 0`), so a step takes six evaluations.
fn step(sys: &System, from: &Point, h: f64, stats: &mut IntegrationStats) -> Result<Option<(Point, f64)>, MbdError> {
    let n = from.v.len();
    let combine = |weights: &[f64], ks: &[Vec<f64>]| -> Vec<f64> {
        let mut out = vec![0.0; n];
        for (w, k) in weights.iter().zip(ks) {
            if *w != 0.0 {
                out.iter_mut().zip(k).for_each(|(o, v)| *o += h * w * v);
            }
        }
        out
    };
    // The position rate of a stage at velocity `v` and rotation increment
    // `dq`: `v`, its rotations through dexp⁻¹.
    let rate_at = |problem: &Problem, dq: &[f64], v: &[f64]| -> Vec<f64> {
        let mut rate = v.to_vec();
        for b in problem.col_of.iter().flatten() {
            let theta = [dq[b + 3], dq[b + 4], dq[b + 5]];
            let w = [v[b + 3], v[b + 4], v[b + 5]];
            rate[b + 3..b + BODY_TWIST].copy_from_slice(&dexp_inverse(theta, w));
        }
        rate
    };
    // Per stage: the position rates and the accelerations; the first is
    // `from`'s own.
    let mut rates: Vec<Vec<f64>> = vec![from.v.clone()];
    let mut accs: Vec<Vec<f64>> = vec![from.acc.clone()];
    for (c, a) in C.iter().zip(&A).take(C.len() - 1).skip(1) {
        let dq = combine(a, &rates);
        let dv = combine(a, &accs);
        let problem = Problem::new(sys, from.time + c * h, &from.state.angles);
        let params = problem.retract(&from.state.params, &dq);
        let v: Vec<f64> = from.v.iter().zip(&dv).map(|(v, d)| v + d).collect();
        let acc = accelerations(&problem, &params, &problem.twists(&v))?;
        stats.evaluations += 1;
        rates.push(rate_at(&problem, &dq, &v));
        accs.push(flatten(&problem, &acc.acc));
    }
    // The fifth-order end, projected onto the constraints.
    let time = from.time + h;
    let problem = Problem::new(sys, time, &from.state.angles);
    let dq = combine(&B, &rates);
    let mut params = problem.retract(&from.state.params, &dq);
    if !sparse_position(&problem, &mut params) {
        return Ok(None);
    }
    let dv = combine(&B, &accs);
    let v: Vec<f64> = from.v.iter().zip(&dv).map(|(v, d)| v + d).collect();
    let v = flatten(&problem, &project_velocity(&problem, &params, &problem.twists(&v), "Runge–Kutta step")?);
    // The last stage, at the projected end: the error estimate's, and the
    // next step's first.
    let acc = flatten(&problem, &accelerations(&problem, &params, &problem.twists(&v))?.acc);
    stats.evaluations += 1;
    rates.push(rate_at(&problem, &dq, &v));
    accs.push(acc.clone());
    let error = inf_norm(&combine(&E, &rates)).max(h * inf_norm(&combine(&E, &accs)));
    let mut state = from.state.clone();
    state.params = params;
    state.normalize_quaternions();
    state.angles = problem.track_angles(&state.params);
    Ok(Some((Point { time, state, v, acc }, error)))
}

/// Simulate `sys` over an output time grid (finite, non-decreasing; the
/// first time is the start) by Dormand–Prince 5(4) (see the module notes):
/// the dynamic initial condition at `times[0]`, then steps landing on every
/// output time, each output frame projected as [`crate::simulate`]'s are.
/// A step that cannot pass the error test or be projected above
/// `min_step` is [`codes::INTEGRATION_FAILED`].
pub fn simulate_runge_kutta(sys: &System, times: &[f64], settings: &RungeKuttaSettings) -> Result<Simulation, MbdError> {
    check_settings(settings)?;
    check_grid(times)?;
    let first = dynamic_ic(sys, times[0])?;
    let problem = Problem::new(sys, times[0], &first.state.angles);
    let v = flatten(&problem, &slot_twists(sys, &first.velocity));
    let acc = flatten(&problem, &accelerations(&problem, &first.state.params, &problem.twists(&v))?.acc);
    let mut point = Point {
        time: times[0],
        v,
        acc,
        state: first.state.clone(),
    };
    let events = Events::new(sys, settings.error_tol);
    let watch = |p: &Point| -> Result<Vec<(f64, f64)>, MbdError> {
        let problem = Problem::new(sys, p.time, &p.state.angles);
        Events::at(events.as_ref(), &problem, &p.state.params, &p.v)
    };
    let sense = |p: &Point| -> Vec<f64> {
        if sys.sensors.is_empty() {
            return Vec::new();
        }
        let problem = Problem::new(sys, p.time, &p.state.angles);
        crate::sensor::offsets(&problem, &p.state.params, &problem.twists(&p.v))
    };
    let mut gaps = watch(&point)?;
    let mut sensed = sense(&point);
    let mut frames = vec![first];
    let mut stats = IntegrationStats {
        evaluations: 1,
        ..IntegrationStats::default()
    };
    let mut h_ctrl = settings.step;
    for &target in &times[1..] {
        let time_eps = 1e-12 * target.abs().max(1.0);
        while target - point.time > time_eps {
            let remaining = target - point.time;
            let mut h = if settings.error_tol.is_some() {
                // The way to the output time in even steps: no sliver.
                remaining / (remaining / h_ctrl - 1e-9).ceil().max(1.0)
            } else {
                h_ctrl.min(remaining)
            };
            if let Some(events) = &events {
                h = h.min(events.cap(&gaps).max(settings.min_step));
            }
            let mut retried = false;
            loop {
                let landing = target - point.time - h <= time_eps;
                let h_step = if landing { target - point.time } else { h };
                let Some((mut next, error)) = step(sys, &point, h_step, &mut stats)? else {
                    stats.rejected += 1;
                    retried = true;
                    h *= 0.5;
                    if h < settings.min_step {
                        return Err(too_small(point.time, h, "the Runge–Kutta step could not be projected onto the constraints"));
                    }
                    continue;
                };
                if landing {
                    next.time = target;
                }
                let next_gaps = watch(&next)?;
                let located = events
                    .as_ref()
                    .filter(|_| h_step > settings.min_step)
                    .and_then(|e| e.locate(&gaps, &next_gaps, h_step));
                if let Some(located) = located {
                    stats.rejected += 1;
                    retried = true;
                    h = located.min(0.9 * h_step).max(settings.min_step);
                    continue;
                }
                // The step the error asks for next (the fixed step without
                // error control).
                let proposal = settings.error_tol.map(|tol| {
                    let factor = SAFETY * (tol / error.max(f64::MIN_POSITIVE)).powf(0.2);
                    (h_step * factor.clamp(MAX_SHRINK, MAX_GROWTH)).min(settings.max_step)
                });
                if let (Some(tol), Some(p)) = (settings.error_tol, proposal) {
                    if error > tol {
                        stats.rejected += 1;
                        retried = true;
                        h = p.min(0.9 * h_step);
                        h_ctrl = h;
                        if h < settings.min_step {
                            return Err(too_small(point.time, h, "the local error test failed"));
                        }
                        continue;
                    }
                }
                let next_sensed = sense(&next);
                if let Some((i, fraction)) = crate::sensor::first_crossing(sys, &sensed, &next_sensed) {
                    let sensor = sys.sensors.values().nth(i).expect("own sensor");
                    if next_sensed[i].abs() > sensor.tolerance && h_step > 2.0 * settings.min_step {
                        // Land on the crossing, as HHT does.
                        stats.rejected += 1;
                        retried = true;
                        h = (fraction * h_step).min(0.999_999 * h_step).max(settings.min_step);
                        continue;
                    }
                    stats.steps += 1;
                    let problem = Problem::new(sys, next.time, &next.state.angles);
                    let mut frame = output_frame(&problem, &next.state, &problem.twists(&next.v))?;
                    frame.time = next.time;
                    frames.push(frame);
                    let stopped = SensorEvent {
                        sensor: sensor.id,
                        time: next.time,
                        value: next_sensed[i] + sensor.threshold,
                    };
                    return Ok(Simulation {
                        frames,
                        stats,
                        stopped: Some(stopped),
                    });
                }
                sensed = next_sensed;
                if let Some(p) = proposal {
                    // No growth right after a rejection.
                    h_ctrl = if retried { p.min(h_step) } else { p };
                }
                point = next;
                gaps = next_gaps;
                stats.steps += 1;
                break;
            }
        }
        let problem = Problem::new(sys, target, &point.state.angles);
        let mut frame = output_frame(&problem, &point.state, &problem.twists(&point.v))?;
        frame.time = target;
        frames.push(frame);
    }
    Ok(Simulation {
        frames,
        stats,
        stopped: None,
    })
}
