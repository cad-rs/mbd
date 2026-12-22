//! Static equilibrium: the pose at which the applied loads balance the
//! constraint reactions, and the multipliers that hold it.

use std::collections::BTreeMap;

use glam::DVec3;

use super::{applied_forces, dense_solve, flatten, inertias, mass_triplets, solve_saddle, SaddleSolution};
use crate::coloring::Coloring;
use crate::contact::{contact_report, ContactLoad};
use crate::error::{codes, MbdError};
use crate::friction::{friction_report, reads_reactions, FrictionLoad, Loads};
use crate::kinematics::{
    check_state, position_ic, position_ic_from, EquationRef, KinematicState, Problem, BODY_PARAMS, BODY_TWIST,
};
use crate::limit::LimitLoad;
use crate::linalg::{inf_norm, transpose, RowFactor};
use crate::sparse::{saddle_mul, SaddleFactor, SparseRows, Triplets};
use crate::system::System;

/// Static equilibrium: Newton iteration cap.
const STATIC_MAX_ITER: usize = 200;

/// Static equilibrium: force-balance tolerance relative to the load scale.
const STATIC_FORCE_TOL: f64 = 1.0e-9;

/// Static equilibrium: constraint residual tolerance (m / rad).
const STATIC_CONSTRAINT_TOL: f64 = 1.0e-10;

/// Static equilibrium: central-difference step of the tangent stiffness.
const STIFFNESS_STEP: f64 = 1.0e-6;

/// Static equilibrium: the finer step the stiffness is differenced with
/// where Newton finds no step on the first, and while settling. A contact
/// whose gap or penetration is smaller than [`STIFFNESS_STEP`] shows the
/// differences across its kink a stiffness it does not have: a follower
/// a hair clear of its cam (a gap of 2e-7 m left by the step before) seems
/// held by half the contact's stiffness, and Newton's step stops short of
/// the cam. Differenced this finely, a gap that wide reads as no
/// stiffness, and the solve settles onto the cam.
const KINK_STEP: f64 = 1.0e-9;

/// Static equilibrium: the imbalance a pose can be told to, in units of
/// rounding: a coordinate is known to an ulp or so, which a stiffness `K`
/// turns into `|K|·ε·|q|` of force (a contact of 1e10 N/m at 5 cm, about
/// 1e-7 N). The force tolerance is never tighter than this many of those:
/// the contact's own geometry (a cam's turn, its nearest point) rounds a
/// few times over.
const RESOLUTION_ULPS: f64 = 16.0;

/// Static equilibrium: how many times the line search halves a Newton step
/// before it gives up on it.
const LINE_SEARCH_HALVINGS: usize = 12;

/// Static equilibrium: largest rotation (rad) one Newton step may apply to a
/// body.
const MAX_STEP_ROTATION: f64 = 0.5;

/// Static equilibrium: how far past first touch (m) a step may carry a
/// contact point still clear of its contact (see [`static_equilibrium`]).
/// Landing [`KINK_STEP`] in, the contact shows its full stiffness to the
/// fine differences.
const TOUCH: f64 = KINK_STEP;

/// Static equilibrium: the least fraction of its predicted fall a Newton
/// step must give the merit (Armijo's condition). An exact Newton step
/// takes the merit along `(1 − s)²` to the fraction `s` of the step, so a
/// step taken to `s` must leave it below `1 − 2·SUFFICIENT_FALL·s` of
/// where it was. A contact pressed in by less than [`STIFFNESS_STEP`]
/// shows half its stiffness to the central differences across its kink:
/// its full step overshoots to the other side and leaves the merit where
/// it was, and is refused for the half step that lands.
const SUFFICIENT_FALL: f64 = 0.1;

/// Settling (the static solve's fallback): the travel (m / rad) of its
/// first step, how much the force imbalance may grow on a step it keeps,
/// how much `h` grows after a kept step and shrinks after a refused one,
/// the refusals per step and the steps it takes at most.
const SETTLE_FIRST: f64 = 1.0e-6;
const SETTLE_GROWTH: f64 = 100.0;
const SETTLE_LONGER: f64 = 4.0;
const SETTLE_SHORTER: f64 = 16.0;
const SETTLE_RETRIES: usize = 20;
const SETTLE_MAX_ITER: usize = 60;

/// A solved static equilibrium.
#[derive(Debug, Clone, PartialEq)]
pub struct StaticEquilibrium {
    pub time: f64,
    pub state: KinematicState,
    /// The constraint multipliers holding the loads (see
    /// [`crate::DynamicFrame::multipliers`]); a driver's is the effort that holds
    /// its joint at the prescribed value — the "unknown force" of
    /// Inventor / the static motor load of Creo.
    pub multipliers: Vec<(EquationRef, f64)>,
    /// Redundant equations (non-unique multipliers; the minimum-norm split
    /// is reported).
    pub redundant: Vec<EquationRef>,
    /// Newton iterations taken.
    pub iterations: usize,
    /// The joint friction holding the equilibrium, in force-element id
    /// order (empty without friction elements). At rest the friction is
    /// the stiction one: the load that holds the mechanism within
    /// `max_stiction_deformation` of the pose the solve started from (see
    /// [`crate::ForceElement::JointFriction`]), which is why it is
    /// reported with the equilibrium rather than recomputed from the state.
    pub friction: Vec<FrictionLoad>,
}

/// [`solve_saddle`] for a static step, `A` a tangent stiffness (with or
/// without the settling's `M/h`). In turn:
/// - the sparse factorization of `[A Jᵀ; J 0]` as it is;
/// - the sparse factorization of the augmented Lagrangian
///   ([`augmented_step`]), which takes a stiffness whose body blocks are
///   singular, as a jointed part's translation is;
/// - the dense, diagnosing one. Once Newton has found no step (`scaled`),
///   it is fed `J` scaled by a power of two near `A`'s largest entry (and
///   `μ` scaled back): its rank test normalizes each row, and a contact of
///   1e10 N/m would otherwise leave the constraint entries of order 1
///   beside it below its threshold, two bodies' rows the contact couples
///   alike, and the step at nothing. The scaling changes which of several
///   solutions the dense solve picks along a free motion, so a solve that
///   finds its steps without it never meets it.
fn solve_static_saddle(
    problem: &Problem,
    a: &[(usize, usize, f64)],
    j: &SparseRows,
    top: &[f64],
    bottom: &[f64],
    what: &str,
    scaled: bool,
) -> Result<SaddleSolution, MbdError> {
    let n = problem.n_cols;
    let sparse = SaddleFactor::new(n, a, j).and_then(|f| SaddleSolution::sparse(&f, top, bottom));
    if let Some(solution) = sparse.or_else(|| augmented_step(n, a, j, top, bottom)) {
        return Ok(solution);
    }
    let biggest = a.iter().fold(0.0_f64, |m, &(_, _, v)| m.max(v.abs()));
    let scale = if scaled && biggest > 0.0 && biggest.is_finite() { biggest.log2().round().exp2() } else { 1.0 };
    dense_solve(problem, a, j, top, bottom, what, scale)
}

/// A static step `[A Jᵀ; J 0]·[x; μ] = [top; bottom]` on the sparse
/// factorization of the augmented Lagrangian
/// `[A + ρ·JᵀJ  Jᵀ; J  0]·[x; μ] = [top + ρ·Jᵀ·bottom; bottom]`, which has
/// the same solution. A part held by a joint has no stiffness of its own
/// along the joint (`A`'s body block is singular there, and the plain
/// factorization's body pivots fail); `ρ` as large as `A`'s diagonal makes
/// the block definite wherever `A` is along the joints. Refined against the
/// augmented matrix as it is, unsymmetric. `None` where the block is not
/// definite (a direction nothing holds, an unstable pose) or the refinement
/// stalls.
fn augmented_step(
    n: usize,
    a: &[(usize, usize, f64)],
    j: &SparseRows,
    top: &[f64],
    bottom: &[f64],
) -> Option<SaddleSolution> {
    let rho = a
        .iter()
        .filter(|&&(r, c, _)| r == c)
        .fold(0.0_f64, |m, &(_, _, v)| m.max(v.abs()));
    if !(rho > 0.0 && rho.is_finite()) {
        return None;
    }
    let mut augmented = a.to_vec();
    let mut top = top.to_vec();
    for (row, b) in j.rows.iter().zip(bottom) {
        for &(r, u) in row {
            top[r] += rho * u * b;
            augmented.extend(row.iter().map(|&(c, v)| (r, c, rho * u * v)));
        }
    }
    let factor = SaddleFactor::definite(n, &augmented, j)?;
    let (x, mu) = factor.solve_against(&top, bottom, |x| saddle_mul(n, &augmented, j, x))?;
    let redundant = factor.redundant().to_vec();
    Some(SaddleSolution { x, mu, redundant })
}

impl StaticEquilibrium {
    /// The problem at the equilibrium (`sys` validated, the state checked
    /// against it).
    fn problem<'a>(&self, sys: &'a System) -> Result<Problem<'a>, MbdError> {
        sys.validate()?;
        check_state(sys, &self.state)?;
        Ok(Problem::new(sys, self.time, &self.state.angles))
    }

    /// The contact loads holding the equilibrium, as
    /// [`crate::DynamicFrame::contacts`] reports them (at rest: no damping, no
    /// slip).
    pub fn contacts(&self, sys: &System) -> Result<Vec<ContactLoad>, MbdError> {
        let problem = self.problem(sys)?;
        contact_report(&problem, &self.state.params, &problem.at_rest())
    }

    /// The joint limit loads holding the equilibrium, as
    /// [`crate::DynamicFrame::limits`] reports them (at rest: no damping).
    pub fn limits(&self, sys: &System) -> Result<Vec<LimitLoad>, MbdError> {
        let problem = self.problem(sys)?;
        Ok(crate::limit::report(&problem, &self.state.params, &problem.at_rest()))
    }
}

/// `Q − Jᵀλ` at rest (the static force imbalance), with the Jacobian (its
/// exact zeros dropped).
fn static_imbalance(
    problem: &Problem,
    params: &[f64],
    lambda: &[f64],
    anchor: &[f64],
) -> Result<(Vec<f64>, SparseRows), MbdError> {
    let rest = problem.at_rest();
    let jacobian = problem.jacobian_sparse(params);
    let mut f = flatten(
        problem,
        &applied_forces(problem, params, &rest, Loads::static_at(lambda, &jacobian, anchor))?,
    );
    let jacobian = jacobian.without_zeros();
    for (row, l) in jacobian.rows.iter().zip(lambda) {
        for &(c, v) in row {
            f[c] -= v * l;
        }
    }
    Ok((f, jacobian))
}

/// The rows of `J` other than its dependent ones, factored with the mass
/// matrix, `[M Jᵢᵀ; Jᵢ 0]`. Their multipliers for a load `Q` are those the
/// joints carry when the system is released at rest, `M·a + Jᵢᵀλ = Q`,
/// `Jᵢ·a = 0`: the least squares of the balance `Jᵢᵀλ = Q` in the
/// kinetic-energy metric. That metric is the same in every unit, and it
/// weighs a coordinate the joints hold only weakly by its inertia. A
/// least squares that scales each coordinate's equation to unit weight
/// would instead let a slide axis a hair off its line pin the multipliers
/// at the load's residual over the hair.
pub(crate) struct IndependentRows {
    factor: SaddleFactor,
    /// The rows of `J` kept (ascending).
    rows: Vec<usize>,
    /// The rows of `J` in all.
    m: usize,
}

impl IndependentRows {
    /// `None` when the factorization declines or still finds a row of
    /// `J` without `dependent` redundant (ascending).
    pub(crate) fn new(mass: &[(usize, usize, f64)], j: &SparseRows, dependent: &[usize]) -> Option<Self> {
        let rows: Vec<usize> = (0..j.len()).filter(|k| dependent.binary_search(k).is_err()).collect();
        let kept = SparseRows {
            n_cols: j.n_cols,
            rows: rows.iter().map(|&k| j.rows[k].clone()).collect(),
        };
        let factor = SaddleFactor::new(j.n_cols, mass, &kept).filter(|f| f.redundant().is_empty())?;
        Some(Self { factor, rows, m: j.len() })
    }

    /// The multipliers of every row of `J` (the dependent ones at zero)
    /// for the load `q` released at rest.
    pub(crate) fn multipliers(&self, q: &[f64]) -> Option<Vec<f64>> {
        let (_, mu) = self.factor.solve(q, &vec![0.0; self.rows.len()])?;
        let mut lambda = vec![0.0; self.m];
        for (&k, l) in self.rows.iter().zip(mu) {
            lambda[k] = l;
        }
        Some(lambda)
    }

    /// The null space of `Jᵀ`, one vector per dependent row `k`:
    /// `e_k − x_k`, `x_k` the multipliers of the kept rows that carry row
    /// `k`'s own load `J_kᵀ`.
    pub(crate) fn null_space(&self, j: &SparseRows, dependent: &[usize]) -> Option<Vec<Vec<f64>>> {
        dependent
            .iter()
            .map(|&k| {
                let mut load = vec![0.0; j.n_cols];
                for &(c, v) in &j.rows[k] {
                    load[c] = v;
                }
                let mut v: Vec<f64> = self.multipliers(&load)?.iter().map(|x| -x).collect();
                v[k] += 1.0;
                Some(v)
            })
            .collect()
    }
}

/// `lambda` without its part along the span of `null`: of the multipliers
/// with the same `Jᵀλ` (`null` spanning the null space of `Jᵀ`), the one
/// of least norm.
fn least_norm(lambda: &mut [f64], null: &[Vec<f64>]) {
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(null.len());
    for v in null {
        let mut w = v.clone();
        // Twice, for the orthogonality rounding leaves after one pass.
        for _ in 0..2 {
            for e in &basis {
                let along = dot(&w, e);
                w.iter_mut().zip(e).for_each(|(a, b)| *a -= along * b);
            }
        }
        let norm = dot(&w, &w).sqrt();
        if norm > 1.0e-12 * dot(v, v).sqrt() {
            basis.push(w.iter().map(|a| a / norm).collect());
        }
    }
    for e in &basis {
        let along = dot(lambda, e);
        lambda.iter_mut().zip(e).for_each(|(a, b)| *a -= along * b);
    }
}

/// The multipliers a static equilibrium reports, and the redundant rows of
/// `j` there: the multipliers the joints carry when the system is released
/// at rest ([`IndependentRows`]), which at the equilibrium balance the
/// loads. Where some rows are redundant (the dense rank-revealing QR names
/// them, as [`StaticEquilibrium::redundant`] reports them), the multipliers
/// of the others, split among all at least norm along the null space of
/// `Jᵀ`. All on `J` without its rounding ([`SparseRows::without_noise`]).
/// Where the mass matrix leaves the factorization singular (a free
/// direction with no inertia), the dense minimum-norm least squares of
/// `Jᵀλ = Q`.
pub(crate) fn static_multipliers(
    problem: &Problem,
    params: &[f64],
    j: &SparseRows,
    loads: Loads,
) -> Result<(Vec<f64>, Vec<usize>), MbdError> {
    let j = &j.clone().without_noise();
    let n = problem.n_cols;
    let q = flatten(problem, &applied_forces(problem, params, &problem.at_rest(), loads)?);
    let mass = mass_triplets(problem, &inertias(problem.sys, params));
    if let Some(lambda) = IndependentRows::new(&mass, j, &[]).and_then(|f| f.multipliers(&q)) {
        return Ok((lambda, Vec::new()));
    }
    let dense = j.to_dense();
    let dependent = RowFactor::new(&dense, n).dependent_sorted();
    // With no row dependent, the factorization above has declined already.
    let split = (!dependent.is_empty())
        .then(|| IndependentRows::new(&mass, j, &dependent))
        .flatten()
        .and_then(|f| {
            let mut lambda = f.multipliers(&q)?;
            least_norm(&mut lambda, &f.null_space(j, &dependent)?);
            Some(lambda)
        });
    let lambda = match split {
        Some(lambda) => lambda,
        None => RowFactor::new(&transpose(&dense, n), problem.rows.len()).solve(&q).0,
    };
    Ok((lambda, dependent))
}

/// Static equilibrium at `time` (drivers held at their values): the pose at
/// which the applied loads balance the constraint reactions, `Q(q) = Jᵀλ`,
/// `Φ(q, t) = 0`, with velocities zero (dampers carry nothing). Equivalent
/// to Adams static / Creo static analysis; the driver multipliers are the
/// holding efforts (Inventor "unknown force").
///
/// Newton iteration from the position IC (from `seed`, or the authored
/// poses) on the tangent stiffness by central differences, with a
/// backtracking line search. Like the commercial solvers it finds the
/// equilibrium nearest the start, stable or not. The work is sparse, as a
/// dynamic step's is: the stiffness is differenced a colour group of bodies
/// at a time, and the step solved on a sparse factorization (of the
/// augmented Lagrangian `[K + ρ·JᵀJ  Jᵀ; J  0]`, as a jointed part has no
/// stiffness of its own along its joint), so a solve grows with the number
/// of bodies, not its cube.
///
/// Where Newton stalls it settles instead, in the manner of Adams' static
/// `STABILITY` and dynamic settling. This happens when the tangent
/// stiffness is singular, as for a part hanging clear of the contact that
/// will hold it, or when no step along Newton's direction lowers the force
/// imbalance, as when it overshoots into a stiff contact. Each settling
/// step solves `(K + M/h)·Δ = F`:
/// - A part that nothing yet resists moves as under its loads for a while
///   `√h`.
/// - `h` grows fourfold after every step kept, so a gap of any width is
///   crossed in a few steps and the iteration turns back into Newton's once
///   the stiffness takes over.
/// - A step that makes the imbalance a hundredfold worse is refused and
///   tried again shorter.
///
/// No step, Newton's or settling's, carries a contact point more than
/// 1e-9 m past first touch, nor a joint coordinate as far past a stop.
/// Both are solved without the stiffness of contacts and stops that are
/// still open, so a part dropped from far above, or a follower pressed
/// toward its cam by a spring, would otherwise pass through a thin cam or
/// plate, and a joint wound against a stiff stop would land deep in it.
///
/// A load along a direction nothing resists, ever, is still
/// [`codes::DYNAMICS_SINGULAR`]; no convergence is
/// [`codes::STATIC_NOT_CONVERGED`].
pub fn static_equilibrium(
    sys: &System,
    time: f64,
    seed: Option<&KinematicState>,
) -> Result<StaticEquilibrium, MbdError> {
    let mut state = match seed {
        Some(seed) => position_ic_from(sys, time, seed)?,
        None => position_ic(sys, time)?,
    };
    let mut problem = Problem::new(sys, time, &state.angles);
    let m = problem.rows.len();
    // The pose friction measures its stiction displacement from: where the
    // mechanism stood when the solve started.
    let anchor = state.params.clone();
    let mut params = state.params.clone();
    let mut lambda = vec![0.0; m];
    let mut phi = vec![0.0; m];
    if reads_reactions(sys) {
        // Load-dependent friction has to read a reaction before it can
        // apply anything, and a zero one would leave the direction it
        // resists with no stiffness at all. The multipliers the joints
        // carry released at rest from the start pose are that first
        // estimate.
        let j = problem.jacobian_sparse(&params);
        lambda = static_multipliers(&problem, &params, &j, Loads::static_at(&lambda, &j, &anchor))?.0;
    }
    let (f0, _) = static_imbalance(&problem, &params, &lambda, &anchor)?;
    let load_scale = inf_norm(&f0).max(1.0);
    let merit = |f: &[f64], phi: &[f64]| {
        let a = f.iter().map(|v| v * v).sum::<f64>() / (load_scale * load_scale);
        a + phi.iter().map(|v| v * v).sum::<f64>()
    };
    // Once Newton stalls: the settling step's `h` (see above), the settling
    // steps taken, and the singular-stiffness error Newton stalled on.
    let mut settling: Option<f64> = None;
    let mut settled = 0;
    let mut stalled: Option<MbdError> = None;
    // The fine stiffness of a pose Newton has just found no step at, where
    // settling starts: the next iteration's, at the same pose, which need
    // not try Newton's step there again.
    let mut failed_here: Option<Triplets> = None;
    // The finest imbalance the last stiffness lets the pose resolve.
    let mut resolution = 0.0;
    // The bodies the stiffness is differenced together (the problem is
    // rebuilt each iteration, but its coupling is the same).
    let coloring = Coloring::new(&problem);
    for iteration in 0..STATIC_MAX_ITER {
        let (f, jacobian) = static_imbalance(&problem, &params, &lambda, &anchor)?;
        problem.constraint_residuals(&params, &mut phi);
        let force_tol = (STATIC_FORCE_TOL * load_scale).max(resolution);
        if inf_norm(&f) <= force_tol && inf_norm(&phi) <= STATIC_CONSTRAINT_TOL {
            state.params = params;
            state.normalize_quaternions();
            state.angles = problem.track_angles(&state.params);
            // Report the minimum-norm multipliers at the converged pose.
            let converged = problem.jacobian_sparse(&state.params);
            let (lambda, redundant) = static_multipliers(
                &problem,
                &state.params,
                &jacobian,
                Loads::static_at(&lambda, &converged, &anchor),
            )?;
            let friction = friction_report(
                &problem,
                &state.params,
                &problem.at_rest(),
                Loads::static_at(&lambda, &converged, &anchor),
            );
            return Ok(StaticEquilibrium {
                time,
                multipliers: problem.rows.iter().copied().zip(lambda).collect(),
                redundant: problem.refs(&redundant),
                iterations: iteration,
                friction,
                state,
            });
        }
        let stiffness = |h: f64| tangent_stiffness(&problem, &coloring, &params, &lambda, &anchor, h);
        let tried = failed_here.is_some();
        let mut k = match failed_here.take() {
            Some(k) => k,
            None => stiffness(if settling.is_some() { KINK_STEP } else { STIFFNESS_STEP })?,
        };
        resolution = force_resolution(&problem, &params, &k);
        let neg_phi: Vec<f64> = phi.iter().map(|v| -v).collect();
        let current = merit(&f, &phi);
        // A step tried: the pose, multipliers and merit it leads to.
        let trial = |step: &[f64], dl: &[f64], scale: f64| -> Result<(Vec<f64>, Vec<f64>, f64), MbdError> {
            let trial_step: Vec<f64> = step.iter().map(|v| v * scale).collect();
            let pose = problem.retract(&params, &trial_step);
            let trial_lambda: Vec<f64> = lambda.iter().zip(dl).map(|(l, d)| l + scale * d).collect();
            let (tf, _) = static_imbalance(&problem, &pose, &trial_lambda, &anchor)?;
            let mut tphi = vec![0.0; m];
            problem.constraint_residuals(&pose, &mut tphi);
            Ok((pose, trial_lambda, merit(&tf, &tphi)))
        };
        let mut next = None;
        // Newton, with a backtracking line search; where it finds no step,
        // once more on the stiffness differenced finely, solved with its
        // constraints scaled to it (`solve_static_saddle`). While settling,
        // the fine one alone: once what settles has come to rest on
        // something, Newton's step is good again, and settling stops.
        let attempts: &[bool] = match settling {
            _ if tried => &[],
            Some(_) => &[true],
            None => &[false, true],
        };
        for &fine in attempts {
            if fine && settling.is_none() {
                k = stiffness(KINK_STEP)?;
            }
            match solve_static_saddle(&problem, &k, &jacobian, &f, &neg_phi, "static equilibrium", fine) {
                Ok(solution) => {
                    let (step, dl, reach) = limit_step(&problem, &params, solution)?;
                    let mut scale = 1.0;
                    for _ in 0..LINE_SEARCH_HALVINGS {
                        let (pose, l, value) = trial(&step, &dl, scale)?;
                        if value < current * (1.0 - 2.0 * SUFFICIENT_FALL * scale * reach) {
                            next = Some((pose, l));
                            break;
                        }
                        scale *= 0.5;
                    }
                }
                Err(e) => stalled = Some(e),
            }
            if next.is_some() {
                // Newton steps again: whatever it stalled on before holds now.
                settling = None;
                stalled = None;
                break;
            }
        }
        if next.is_none() {
            let mass = mass_triplets(&problem, &inertias(sys, &params));
            match settling {
                None => {
                    // Settle from here: the first step travels SETTLE_FIRST
                    // at the acceleration the imbalance gives.
                    let zero = vec![0.0; m];
                    let drift = solve_saddle(&problem, &mass, &jacobian, &f, &zero, "static settling")
                        .map(|a| inf_norm(&a.x))
                        .unwrap_or(0.0);
                    settling = Some(if drift > 0.0 { SETTLE_FIRST / drift } else { SETTLE_FIRST * SETTLE_FIRST });
                    failed_here = Some(k);
                    continue;
                }
                Some(h) => {
                    settled += 1;
                    if settled > SETTLE_MAX_ITER {
                        break;
                    }
                    let mut h = h;
                    for _ in 0..SETTLE_RETRIES {
                        let mut regularized: BTreeMap<(usize, usize), f64> =
                            k.iter().map(|&(r, c, v)| ((r, c), v)).collect();
                        for &(r, c, v) in &mass {
                            *regularized.entry((r, c)).or_insert(0.0) += v / h;
                        }
                        let regularized: Triplets = regularized
                            .into_iter()
                            .filter(|&(_, v)| v != 0.0)
                            .map(|((r, c), v)| (r, c, v))
                            .collect();
                        let solved = solve_static_saddle(
                            &problem,
                            &regularized,
                            &jacobian,
                            &f,
                            &neg_phi,
                            "static settling",
                            true,
                        );
                        if let Ok(solution) = solved {
                            let (step, dl, _) = limit_step(&problem, &params, solution)?;
                            let (pose, l, value) = trial(&step, &dl, 1.0)?;
                            if value <= SETTLE_GROWTH * current {
                                next = Some((pose, l));
                                h *= SETTLE_LONGER;
                                break;
                            }
                        }
                        h /= SETTLE_SHORTER;
                    }
                    settling = Some(h);
                }
            }
        }
        let Some((pose, l)) = next else {
            break;
        };
        params = pose;
        lambda = l;
        // Re-anchor the angle unwrapping on the new pose, so a joint spring
        // may wind past half a turn on the way.
        let refs = problem.track_angles(&params);
        problem = Problem::new(sys, time, &refs);
    }
    if let Some(e) = stalled {
        // Newton found the stiffness singular and settling found nothing
        // to rest on either: a load nothing resists.
        return Err(e);
    }
    let (f, _) = static_imbalance(&problem, &params, &lambda, &anchor)?;
    problem.constraint_residuals(&params, &mut phi);
    Err(MbdError::new(
        codes::STATIC_NOT_CONVERGED,
        format!(
            "static equilibrium at t = {time} did not converge: force imbalance {:.3e} (load scale {load_scale:.3e}), constraint residual {:.3e}",
            inf_norm(&f),
            inf_norm(&phi)
        ),
        "seed closer to the expected equilibrium, or check for a mechanism with no stable rest pose",
    ))
}

/// The tangent stiffness `K = −∂(Q − Jᵀλ)/∂q` at `params` by central
/// differences of step `h`, a colour group of bodies at a time
/// ([`Coloring`]): every row sees one perturbed column, so the entries are
/// those of the differences column by column. As triplets, by row.
fn tangent_stiffness(
    problem: &Problem,
    coloring: &Coloring,
    params: &[f64],
    lambda: &[f64],
    anchor: &[f64],
    h: f64,
) -> Result<Triplets, MbdError> {
    let n = problem.n_cols;
    let mut k = Vec::new();
    for group in &coloring.groups {
        for dir in 0..BODY_TWIST {
            let shifted = |sign: f64| -> Result<Vec<f64>, MbdError> {
                let mut delta = vec![0.0; n];
                for &t in group {
                    delta[problem.col_of[t].expect("free slot") + dir] = sign * h;
                }
                Ok(static_imbalance(problem, &problem.retract(params, &delta), lambda, anchor)?.0)
            };
            let (fp, fm) = (shifted(1.0)?, shifted(-1.0)?);
            for &t in group {
                let c = problem.col_of[t].expect("free slot") + dir;
                for &s in &coloring.neighbors[t] {
                    let Some(rb) = problem.col_of[s] else { continue };
                    for r in rb..rb + BODY_TWIST {
                        let v = -(fp[r] - fm[r]) / (2.0 * h);
                        if v != 0.0 {
                            k.push((r, c, v));
                        }
                    }
                }
            }
        }
    }
    k.sort_unstable_by_key(|&(r, c, _)| (r, c));
    Ok(k)
}

/// The imbalance `params` can be balanced to under the stiffness `k`: per
/// column, its largest stiffness times the rounding of its coordinate (the
/// body's position for a translation, a radian for a turn), a few ulps
/// ([`RESOLUTION_ULPS`]).
fn force_resolution(problem: &Problem, params: &[f64], k: &[(usize, usize, f64)]) -> f64 {
    let mut stiffest = vec![0.0_f64; problem.n_cols];
    for &(_, c, v) in k {
        stiffest[c] = stiffest[c].max(v.abs());
    }
    let mut out: f64 = 0.0;
    for (slot, col) in problem.col_of.iter().enumerate() {
        let Some(base) = *col else {
            continue;
        };
        let at = &params[slot * BODY_PARAMS..slot * BODY_PARAMS + 3];
        let reach = at.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for (c, stiff) in stiffest.iter().enumerate().skip(base).take(BODY_TWIST) {
            let size = if c < base + 3 { reach } else { 1.0 };
            out = out.max(RESOLUTION_ULPS * f64::EPSILON * stiff * size);
        }
    }
    out
}

/// A static step from `params` by its saddle solution, scaled down so that
/// no body turns more than [`MAX_STEP_ROTATION`] and no contact point or
/// joint coordinate still clear of its contact or stop goes more than
/// [`TOUCH`] past it (to first order, as the integrator's events do), and
/// the scale (1 when it was not).
fn limit_step(
    problem: &Problem,
    params: &[f64],
    solution: SaddleSolution,
) -> Result<(Vec<f64>, Vec<f64>, f64), MbdError> {
    let (mut step, mut dl) = (solution.x, solution.mu);
    let mut biggest: f64 = 0.0;
    for b in problem.col_of.iter().flatten() {
        biggest = biggest.max(DVec3::new(step[b + 3], step[b + 4], step[b + 5]).length());
    }
    let mut s: f64 = 1.0;
    if biggest > MAX_STEP_ROTATION {
        s = MAX_STEP_ROTATION / biggest;
    }
    // Each contact point and stop still clear, and how much the whole step
    // closes it.
    let motion = problem.twists(&step);
    let stops = crate::limit::watched(problem, params, &motion);
    for (depth, closing) in crate::contact::watched(problem, params, &motion)?.into_iter().chain(stops) {
        if depth < 0.0 && closing > 0.0 {
            s = s.min((TOUCH - depth) / closing);
        }
    }
    if s < 1.0 {
        step.iter_mut().for_each(|v| *v *= s);
        dl.iter_mut().for_each(|v| *v *= s);
    }
    Ok((step, dl, s))
}
