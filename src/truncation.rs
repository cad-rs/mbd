//! Modal truncation: a linearization, or a linear plant, kept to its lowest
//! few undamped modes (the modal superposition of structural codes, and
//! MATLAB's modal truncation of a state-space model).
//!
//! The modes kept are the lowest `count` of `K_s·φ = λ·M·φ`, with
//! `K_s = (K + Kᵀ)/2` the stiffness's symmetric part, lowest `|λ|` first,
//! each scaled to unit modal mass. A motion nothing restrains (`λ = 0`) is
//! one mode, and comes first. With `Φ` those shapes (coordinates along the
//! linearization's basis), the truncated motion is `z = Φ·η` and
//!
//! `(ΦᵀMΦ)·η̈ + (ΦᵀCΦ)·η̇ + (ΦᵀKΦ)·η = 0`:
//!
//! the Galerkin projection of the whole linearization, damping and the
//! stiffness's unsymmetric part included. Its basis is `N·Φ`, the modes'
//! shapes as body motions. For a symmetric stiffness with no damping, or
//! damping that the undamped modes uncouple (proportional damping), its
//! modes are exactly the lowest of the whole. Other damping couples the
//! modes kept to those left out, and the truncated modes then approximate
//! the whole's, better the more are kept. With every mode kept it is a
//! change of coordinates, and the plant's transfer functions are the
//! whole's.
//!
//! **Static correction** (a plant's, [`crate::Plant::truncated`]): the
//! modes left out still carry their share of the static response, and a
//! load that deforms the mechanism locally (a torque at a chain's root)
//! is mostly theirs. So the plant's truncation also keeps one residual
//! shape per input, as Nastran's residual vectors do: the static
//! deflection under the input's load, solved with the kept modes' share
//! of the load relieved (`K·x + M·Φ·μ = f`, `Φᵀ·M·x = 0`, which a free
//! motion among the modes kept leaves solvable), mass-orthogonal to the
//! modes kept. The residual shapes are then made modes of their own
//! block (its undamped eigenvectors), above the modes kept. With a
//! symmetric stiffness and no free motion, the truncated plant's static
//! response to each input is then exactly the whole's, and with a free
//! motion its flexible part is. The plant stays strictly proper and
//! second order, and each input adds one mode: `2·(k + m)` states for `k`
//! modes and `m` inputs.
//!
//! The modes come from shift-invert Lanczos on `L⁻¹·K_s·L⁻ᵀ` (`M = L·Lᵀ`),
//! shifted just below zero so a free motion does not make it singular,
//! with full reorthogonalization. Where a Krylov space closes before its
//! size (a repeated eigenvalue whose further copies the start vector
//! misses), the process restarts orthogonal to it. The Ritz pairs of the
//! small symmetric problem come from its tridiagonal QL iteration. The space doubles until every
//! eigenvalue up to the last kept one has converged.

use crate::eigen::{congruence, symmetric_eigen, RealLu};
use crate::error::{codes, MbdError};
use crate::linalg::dot;
use crate::modal::{start_vector, Linearization, KRYLOV_EXTRA, POWER_STEPS, RITZ_TOL, SHIFT, SHIFT_PIVOT};

/// Fresh start vectors tried where a Krylov space closes, before taking
/// it for the whole space.
const FRESH_TRIES: usize = 8;

impl Linearization {
    /// The linearization kept to its `count` lowest undamped modes (see
    /// the [`crate::truncation`] notes): coordinates along the modes' shapes,
    /// their reduced mass, damping and stiffness. A `count` past the degrees
    /// of freedom keeps every mode. A motion the joints allow that carries no
    /// inertia is [`crate::codes::DYNAMICS_SINGULAR`].
    pub fn truncated(&self, count: usize) -> Result<Linearization, MbdError> {
        let shapes = self.undamped_shapes(count)?;
        Ok(self.restricted(&shapes))
    }

    /// The `count` lowest undamped mode shapes (coordinates along the
    /// basis, unit modal mass), lowest `|λ|` first.
    pub(crate) fn undamped_shapes(&self, count: usize) -> Result<Vec<Vec<f64>>, MbdError> {
        let d = self.mass.len();
        let count = count.min(d);
        if count == 0 {
            return Ok(Vec::new());
        }
        let l = self.mass_factor()?;
        let k = symmetric_part(&congruence(&l, &symmetric_part(&self.stiffness)));
        // The spectral radius by power iteration, for the shift's scale.
        let mut v = start_vector(d);
        let mut radius = 0.0;
        for _ in 0..POWER_STEPS {
            let w: Vec<f64> = k.iter().map(|row| dot(row, &v)).collect();
            radius = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            if !(radius > 0.0 && radius.is_finite()) {
                break;
            }
            v = w.iter().map(|x| x / radius).collect();
        }
        if !radius.is_finite() {
            return Err(self.not_settled());
        }
        // `(k − σ·I)⁻¹` with `σ = −τ`, `τ` the square of the first-order
        // shift (`λ = ω²`), moved off an eigenvalue it lands on.
        let mut tau = if radius > 0.0 { SHIFT * SHIFT * radius } else { 1.0 };
        let lu = loop {
            let shifted: Vec<Vec<f64>> = (0..d)
                .map(|i| (0..d).map(|j| k[i][j] + if i == j { tau } else { 0.0 }).collect())
                .collect();
            let lu = RealLu::new(shifted);
            if lu.least_pivot > SHIFT_PIVOT {
                break lu;
            }
            tau *= 1.7;
        };
        let sigma = -tau;
        let invert = |v: &[f64]| lu.solve(v);
        let mut size = (2 * count + KRYLOV_EXTRA).min(d);
        loop {
            let (basis, h, last) = lanczos(&invert, d, size);
            let m = basis.len();
            let (theta, y) = symmetric_eigen(&h).ok_or_else(|| self.not_settled())?;
            // Ritz pairs nearest the shift first (largest |θ|): `λ = σ + 1/θ`.
            // A space of every coordinate holds every eigenvector.
            let mut near: Vec<(f64, &Vec<f64>, bool)> = theta
                .iter()
                .zip(&y)
                .map(|(&t, y)| (sigma + 1.0 / t, y, m == d || last * y[m - 1].abs() <= RITZ_TOL * t.abs()))
                .collect();
            near.sort_by(|a, b| (a.0 - sigma).abs().total_cmp(&(b.0 - sigma).abs()));
            let run = near.iter().take_while(|(_, _, ok)| *ok).count();
            let reach = near.get(run).map_or(f64::INFINITY, |(s, _, _)| (s - sigma).abs());
            let mut wanted: Vec<&(f64, &Vec<f64>, bool)> = near[..run].iter().collect();
            wanted.sort_by(|a, b| a.0.abs().total_cmp(&b.0.abs()).then(a.0.total_cmp(&b.0)));
            wanted.truncate(count);
            // Every eigenvalue with |λ| up to the last kept one lies within
            // `|λ| + τ` of the shift, so within the run's reach.
            let complete = wanted.len() == count && wanted.last().is_some_and(|w| w.0.abs() + tau < reach);
            if complete || size == d {
                if wanted.len() < count {
                    return Err(self.not_settled());
                }
                // Ritz vectors `Q·y` in `ξ = Lᵀ·z`, then `z = L⁻ᵀ·ξ`.
                return Ok(wanted
                    .iter()
                    .map(|(_, y, _)| {
                        let mut z: Vec<f64> = (0..d).map(|r| basis.iter().zip(y.iter()).map(|(q, c)| c * q[r]).sum()).collect();
                        for i in (0..d).rev() {
                            let t = z[i] - (i + 1..d).map(|j| l[j][i] * z[j]).sum::<f64>();
                            z[i] = t / l[i][i];
                        }
                        z
                    })
                    .collect());
            }
            size = (2 * size).min(d);
        }
    }

    /// The residual shapes of generalized `loads` beside the mass-orthonormal
    /// `kept` shapes (see the notes' static correction): the static
    /// deflection under each load with the kept shapes' share relieved,
    /// mass-orthogonal to them and to each other (one that adds nothing is
    /// left out), then turned into the undamped modes of their own block,
    /// lowest first. A stiffness singular beside the kept shapes (a free
    /// motion left out) is [`codes::BAD_PLANT`].
    pub(crate) fn residual_shapes(&self, kept: &[Vec<f64>], loads: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, MbdError> {
        let d = self.mass.len();
        let k = kept.len();
        if loads.is_empty() || k >= d {
            return Ok(Vec::new());
        }
        let times = |a: &[Vec<f64>], x: &[f64]| -> Vec<f64> { a.iter().map(|row| dot(row, x)).collect() };
        // `[[K, s·MΦ], [s·(MΦ)ᵀ, 0]]`, the border scaled to the stiffness.
        let pushed: Vec<Vec<f64>> = kept.iter().map(|x| times(&self.mass, x)).collect();
        let largest = |rows: &[Vec<f64>]| rows.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
        let (stiff, border) = (largest(&self.stiffness), largest(&pushed));
        let s = if stiff > 0.0 && border > 0.0 { stiff / border } else { 1.0 };
        let mut bordered = vec![vec![0.0; d + k]; d + k];
        for (i, row) in bordered.iter_mut().enumerate().take(d) {
            row[..d].copy_from_slice(&self.stiffness[i]);
            for (c, p) in pushed.iter().enumerate() {
                row[d + c] = s * p[i];
            }
        }
        for (c, p) in pushed.iter().enumerate() {
            for (i, v) in p.iter().enumerate() {
                bordered[d + c][i] = s * v;
            }
        }
        let lu = RealLu::new(bordered);
        if lu.least_pivot <= SHIFT_PIVOT {
            return Err(MbdError::new(
                codes::BAD_PLANT,
                format!(
                    "modal truncation at t = {}: the stiffness is singular beside the {k} modes kept (a free motion left out)",
                    self.time
                ),
                "keep more modes (every free motion), or truncate without the static correction",
            ));
        }
        let mass_inner = |a: &[f64], b: &[f64]| dot(a, &times(&self.mass, b));
        let mut found: Vec<Vec<f64>> = Vec::new();
        for f in loads {
            let rhs: Vec<f64> = f.iter().copied().chain(std::iter::repeat_n(0.0, k)).collect();
            let mut x = lu.solve(&rhs);
            x.truncate(d);
            let before = mass_inner(&x, &x).max(0.0).sqrt();
            for _ in 0..2 {
                for v in kept.iter().chain(&found) {
                    let c = mass_inner(v, &x);
                    x.iter_mut().zip(v).for_each(|(a, b)| *a -= c * b);
                }
            }
            let after = mass_inner(&x, &x).max(0.0).sqrt();
            if after > 1e-8 * before && after.is_finite() {
                found.push(x.into_iter().map(|v| v / after).collect());
            }
        }
        // Their own block's undamped modes, lowest first.
        let symmetric = symmetric_part(&self.stiffness);
        let applied: Vec<Vec<f64>> = found.iter().map(|x| times(&symmetric, x)).collect();
        let block: Vec<Vec<f64>> = found.iter().map(|x| applied.iter().map(|kx| dot(x, kx)).collect()).collect();
        let (values, vectors) = symmetric_eigen(&block).ok_or_else(|| self.not_settled())?;
        let mut order: Vec<usize> = (0..values.len()).collect();
        order.sort_by(|&a, &b| values[a].total_cmp(&values[b]));
        Ok(order
            .into_iter()
            .map(|a| {
                let mut x = vec![0.0; d];
                for (c, r) in vectors[a].iter().zip(&found) {
                    x.iter_mut().zip(r).for_each(|(u, v)| *u += c * v);
                }
                x
            })
            .collect())
    }

    /// The Galerkin projection on `shapes` (coordinates along the basis,
    /// mass-orthonormal): the linearization in coordinates `η` with
    /// `z = Σ η_i·shapes[i]`. Its mass is the identity exactly, not
    /// `ΦᵀMΦ`'s rounding, which would couple a free mode to the others.
    pub(crate) fn restricted(&self, shapes: &[Vec<f64>]) -> Linearization {
        let times = |a: &[Vec<f64>], x: &[f64]| -> Vec<f64> { a.iter().map(|row| dot(row, x)).collect() };
        let reduce = |a: &[Vec<f64>]| -> Vec<Vec<f64>> {
            let applied: Vec<Vec<f64>> = shapes.iter().map(|x| times(a, x)).collect();
            shapes.iter().map(|x| applied.iter().map(|ax| dot(x, ax)).collect()).collect()
        };
        let k = shapes.len();
        let mass = (0..k).map(|i| (0..k).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
        let width = self.basis.first().map_or(0, Vec::len);
        let basis = shapes
            .iter()
            .map(|x| {
                let mut u = vec![0.0; width];
                for (n, c) in self.basis.iter().zip(x) {
                    u.iter_mut().zip(n).for_each(|(a, b)| *a += c * b);
                }
                u
            })
            .collect();
        Linearization {
            time: self.time,
            bodies: self.bodies.clone(),
            basis,
            mass,
            damping: reduce(&self.damping),
            stiffness: reduce(&self.stiffness),
        }
    }
}

/// `(A + Aᵀ)/2`.
fn symmetric_part(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    (0..a.len())
        .map(|i| (0..a.len()).map(|j| 0.5 * (a[i][j] + a[j][i])).collect())
        .collect()
}

/// Lanczos on the symmetric `op` (Arnoldi's full reorthogonalization), up
/// to `size` steps from [`start_vector`], restarting orthogonal to the
/// space found where it closes: the orthonormal basis, the symmetric
/// projection `QᵀAQ` (its upper triangle; zero across a restart), and the
/// last step's residual norm (zero when the space is invariant).
fn lanczos(op: &dyn Fn(&[f64]) -> Vec<f64>, n: usize, size: usize) -> (Vec<Vec<f64>>, Vec<Vec<f64>>, f64) {
    let mut basis: Vec<Vec<f64>> = vec![start_vector(n)];
    let mut h = vec![vec![0.0; size]; size];
    let mut last = 0.0;
    let mut tries = 0;
    for j in 0..size {
        let mut w = op(&basis[j]);
        let scale = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        orthogonalize(&mut w, &basis, |i, c| {
            if i >= j {
                h[j][i] += c;
            }
        });
        let beta = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        if j + 1 == size {
            last = beta;
            break;
        }
        if beta > 1e3 * f64::EPSILON * scale {
            h[j][j + 1] = beta;
            basis.push(w.into_iter().map(|x| x / beta).collect());
            continue;
        }
        // The space is invariant: go on from a fresh vector orthogonal to it.
        let fresh = (0..FRESH_TRIES).find_map(|_| {
            tries += 1;
            let mut v: Vec<f64> = (0..n)
                .map(|i| ((i + 1) as f64 * 0.754_877_666_246_693 * (tries + 1) as f64).fract() - 0.5)
                .collect();
            let before = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            orthogonalize(&mut v, &basis, |_, _| {});
            let after = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            (after > 1e-8 * before).then(|| v.into_iter().map(|x| x / after).collect::<Vec<f64>>())
        });
        match fresh {
            Some(v) => basis.push(v),
            None => break,
        }
    }
    let m = basis.len();
    let h = (0..m).map(|i| h[i][..m].to_vec()).collect();
    (basis, h, last)
}

/// Take `w`'s components along the orthonormal `basis` out, twice over for
/// rounding, reporting each `(index, component)` taken.
fn orthogonalize(w: &mut [f64], basis: &[Vec<f64>], mut taken: impl FnMut(usize, f64)) {
    for _ in 0..2 {
        for (i, v) in basis.iter().enumerate() {
            let c = dot(v, w);
            taken(i, c);
            w.iter_mut().zip(v).for_each(|(x, y)| *x -= c * y);
        }
    }
}
