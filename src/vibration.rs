//! Forced and random vibration of a linear plant (Adams/Vibration): what
//! the outputs do when the inputs shake, harmonically or at random.
//!
//! - **Forced response** ([`Plant::forced_response`]): inputs oscillating
//!   at `ω` with complex amplitudes `u` (amplitude `a` and phase `φ` as
//!   `a·(cos φ, sin φ)`, each input as `Re(u·e^{iωt})`) drive the outputs
//!   at `y = G(iω)·u`, with `G` the [`Plant::frequency_response`].
//! - **Random response** ([`Plant::random_response`]): inputs with the
//!   spectral density matrix `S_u(ω)` (its diagonal the inputs' power
//!   spectral densities, off it their cross spectra) give the outputs'
//!   `S_y = G·S_u·Gᴴ`. Their covariance over the band is `∫ Re S_y dω`, by
//!   the trapezoid rule on the frequencies given, and the RMS values are the
//!   square roots of its diagonal. The densities are one-sided, per rad/s.
//!   A density per Hz, `S_f`, is `S_f/2π` per rad/s.
//! - **White noise** ([`Plant::white_noise_covariance`]): inputs with
//!   `E[u(t)·u(t + τ)ᵀ] = W·δ(τ)` give the outputs' steady covariance
//!   `C·P·Cᵀ`, with `A·P + P·Aᵀ + B·W·Bᵀ = 0`, exactly: no band, no grid.
//!   A one-sided density `S` per rad/s is `W = π·S`, and one per Hz is
//!   `W = S/2`. [`Plant::white_noise_response`] adds the outputs'
//!   densities `G·(W/π)·Gᴴ` at given frequencies.
//!   - The Lyapunov equation is solved by Smith's doubling on the Cayley
//!     transform of `A`, which needs no eigenvectors.
//!   - It has a bounded solution only when every mode decays. A plant with
//!     an undamped, a free or an unstable mode is
//!     [`codes::UNBOUNDED_RESPONSE`], as is one with feedthrough (`D ≠ 0`),
//!     whose white-noise output has no finite variance.
//!
//! A linear plant study with random inputs ([`crate::RandomInput`]) puts
//! the response on every frame.

use serde::{Deserialize, Serialize};

use crate::eigen::{eigenvalues, ComplexLu, C64};
use crate::error::{codes, MbdError};
use crate::plant::Plant;

/// The outputs' response to random inputs over a band (see the module
/// notes).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RandomResponse {
    /// Per frequency, the outputs' spectral density matrix `S_y`
    /// (`[re, im]`, Hermitian): its diagonal is their power spectral
    /// densities, one-sided, per rad/s.
    pub psd: Vec<Vec<Vec<[f64; 2]>>>,
    /// The outputs' covariance over the band, `∫ Re S_y dω`: their mean
    /// squares on the diagonal.
    pub covariance: Vec<Vec<f64>>,
    /// The outputs' RMS values over the band.
    pub rms: Vec<f64>,
}

/// Modes that decay slower than this, relative to the fastest eigenvalue,
/// count as not decaying.
const DECAY: f64 = 1e-9;

/// Most doublings of Smith's iteration (each squares the transformed `A`).
const DOUBLINGS: usize = 100;

impl Plant {
    /// The outputs' complex amplitudes when the inputs oscillate at `omega`
    /// (rad/s) with the complex amplitudes `inputs`, one per input (see the
    /// module notes). A count other than the plant's inputs, or a negative
    /// or non-finite frequency, is [`codes::BAD_PLANT`].
    pub fn forced_response(&self, omega: f64, inputs: &[[f64; 2]]) -> Result<Vec<[f64; 2]>, MbdError> {
        frequency_ok(omega)?;
        if inputs.len() != self.inputs.len() {
            return Err(bad(format!(
                "forced response: {} amplitudes for {} inputs",
                inputs.len(),
                self.inputs.len()
            )));
        }
        let g = self.frequency_response(omega);
        Ok(g
            .iter()
            .map(|row| {
                let y = row
                    .iter()
                    .zip(inputs)
                    .fold(C64::ZERO, |acc, (g, u)| acc + c(*g) * c(*u));
                [y.re, y.im]
            })
            .collect())
    }

    /// The outputs' spectral density matrix `G·S_u·Gᴴ` at `omega` (rad/s),
    /// given the inputs' `input_psd` there (see the module notes). A matrix
    /// that is not square in the inputs, not Hermitian, or has a negative
    /// density on its diagonal, is [`codes::BAD_PLANT`].
    pub fn output_psd(&self, omega: f64, input_psd: &[Vec<[f64; 2]>]) -> Result<Vec<Vec<[f64; 2]>>, MbdError> {
        frequency_ok(omega)?;
        check_density(self.inputs.len(), input_psd)?;
        Ok(self.density(omega, input_psd))
    }

    /// The outputs' random response over the band `frequencies` (rad/s,
    /// ascending, at least two), given the inputs' spectral density matrix
    /// at each (see the module notes). A grid that does not ascend, or
    /// densities that do not match it or the inputs, is
    /// [`codes::BAD_PLANT`].
    pub fn random_response(
        &self,
        frequencies: &[f64],
        input_psd: &[Vec<Vec<[f64; 2]>>],
    ) -> Result<RandomResponse, MbdError> {
        check_band(frequencies, input_psd.len())?;
        for s in input_psd {
            check_density(self.inputs.len(), s)?;
        }
        let psd: Vec<Vec<Vec<[f64; 2]>>> =
            frequencies.iter().zip(input_psd).map(|(w, s)| self.density(*w, s)).collect();
        let p = self.outputs.len();
        let mut covariance = vec![vec![0.0; p]; p];
        for (k, step) in frequencies.windows(2).enumerate() {
            let h = 0.5 * (step[1] - step[0]);
            for (i, row) in covariance.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v += h * (psd[k][i][j][0] + psd[k + 1][i][j][0]);
                }
            }
        }
        let rms = (0..p).map(|i| covariance[i][i].max(0.0).sqrt()).collect();
        Ok(RandomResponse { psd, covariance, rms })
    }

    /// The outputs' random response to white-noise inputs of intensity
    /// `intensity` (`W`): their spectral density matrix `G·(W/π)·Gᴴ` at each
    /// of `frequencies` (rad/s, in any order, possibly none), and their
    /// steady covariance and RMS values over all frequencies, exactly
    /// ([`Plant::white_noise_covariance`], whose gates these are).
    pub fn white_noise_response(
        &self,
        frequencies: &[f64],
        intensity: &[Vec<f64>],
    ) -> Result<RandomResponse, MbdError> {
        for w in frequencies {
            frequency_ok(*w)?;
        }
        let covariance = self.white_noise_covariance(intensity)?;
        let density: Vec<Vec<[f64; 2]>> = intensity
            .iter()
            .map(|row| row.iter().map(|v| [v / std::f64::consts::PI, 0.0]).collect())
            .collect();
        let psd = frequencies.iter().map(|w| self.density(*w, &density)).collect();
        let rms = covariance.iter().enumerate().map(|(i, row)| row[i].max(0.0).sqrt()).collect();
        Ok(RandomResponse { psd, covariance, rms })
    }

    /// The outputs' steady covariance under white-noise inputs of
    /// intensity `intensity` (`W`, symmetric, one row and column per input;
    /// see the module notes). A matrix of another size, not symmetric, not
    /// finite, or with a negative diagonal entry is [`codes::BAD_PLANT`]. A
    /// plant whose response does not settle is
    /// [`codes::UNBOUNDED_RESPONSE`].
    pub fn white_noise_covariance(&self, intensity: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, MbdError> {
        let m = self.inputs.len();
        check_intensity(m, intensity)?;
        if self.d.iter().flatten().any(|v| *v != 0.0) {
            return Err(unbounded("the plant feeds its inputs straight through (D ≠ 0)".into()));
        }
        let n = self.a.len();
        let p = self.outputs.len();
        if n == 0 {
            return Ok(vec![vec![0.0; p]; p]);
        }
        let values = eigenvalues(self.a.clone()).ok_or_else(|| {
            MbdError::new(
                codes::MODAL_NOT_CONVERGED,
                "white noise: the plant's eigenvalues did not converge",
                "check the plant's matrices for non-finite entries",
            )
        })?;
        let fastest = values.iter().fold(0.0_f64, |a, (re, im)| a.max(re.hypot(*im)));
        let slowest_decay = values.iter().fold(f64::NEG_INFINITY, |a, (re, _)| a.max(*re));
        if fastest == 0.0 || slowest_decay >= -DECAY * fastest {
            return Err(unbounded(format!(
                "a mode does not decay (largest real part {slowest_decay:.3e} of eigenvalues up to {fastest:.3e})"
            )));
        }
        let slowest = values.iter().fold(f64::INFINITY, |a, (re, im)| a.min(re.hypot(*im)));
        // Q = B·W·Bᵀ.
        let bw: Vec<Vec<f64>> = self
            .b
            .iter()
            .map(|row| (0..m).map(|j| (0..m).map(|k| row[k] * intensity[k][j]).sum()).collect())
            .collect();
        let q: Vec<Vec<f64>> = bw
            .iter()
            .map(|row| self.b.iter().map(|other| dot(row, other)).collect())
            .collect();
        let state = smith(&self.a, &q, (fastest * slowest).sqrt())
            .ok_or_else(|| unbounded("Smith's iteration did not settle".into()))?;
        // C·P·Cᵀ.
        let cp: Vec<Vec<f64>> = self
            .c
            .iter()
            .map(|row| (0..n).map(|j| (0..n).map(|k| row[k] * state[k][j]).sum()).collect())
            .collect();
        Ok(cp.iter().map(|row| self.c.iter().map(|other| dot(row, other)).collect()).collect())
    }

    /// `G·S·Gᴴ` at `omega`.
    fn density(&self, omega: f64, s: &[Vec<[f64; 2]>]) -> Vec<Vec<[f64; 2]>> {
        let g: Vec<Vec<C64>> = self
            .frequency_response(omega)
            .iter()
            .map(|row| row.iter().map(|v| c(*v)).collect())
            .collect();
        let gs: Vec<Vec<C64>> = g
            .iter()
            .map(|row| {
                (0..s.len())
                    .map(|j| row.iter().zip(s).fold(C64::ZERO, |acc, (gk, srow)| acc + *gk * c(srow[j])))
                    .collect()
            })
            .collect();
        gs.iter()
            .map(|row| {
                g.iter()
                    .map(|other| {
                        let v = row.iter().zip(other).fold(C64::ZERO, |acc, (a, b)| acc + *a * b.conj());
                        [v.re, v.im]
                    })
                    .collect()
            })
            .collect()
    }
}

/// A spectral density matrix fits `m` inputs: square, finite and
/// Hermitian, with a real, non-negative diagonal.
pub(crate) fn check_density(m: usize, s: &[Vec<[f64; 2]>]) -> Result<(), MbdError> {
    if s.len() != m || s.iter().any(|r| r.len() != m) || s.iter().flatten().flatten().any(|v| !v.is_finite()) {
        return Err(bad(format!("spectral density: not a finite {m}×{m} matrix")));
    }
    let biggest = s.iter().flatten().fold(0.0_f64, |a, v| a.max(v[0].hypot(v[1])));
    let tol = 1e-12 * biggest;
    for (i, row) in s.iter().enumerate() {
        if row[i][0] < -tol || row[i][1].abs() > tol {
            return Err(bad(format!(
                "spectral density: input {i}'s density {:?} is not real and non-negative",
                row[i]
            )));
        }
        for (j, v) in row.iter().enumerate().take(i) {
            let mirror = s[j][i];
            if (v[0] - mirror[0]).abs() > tol || (v[1] + mirror[1]).abs() > tol {
                return Err(bad(format!("spectral density: not Hermitian at ({i}, {j})")));
            }
        }
    }
    Ok(())
}

/// A white-noise intensity fits `m` inputs: square, finite and symmetric,
/// with a non-negative diagonal.
pub(crate) fn check_intensity(m: usize, w: &[Vec<f64>]) -> Result<(), MbdError> {
    let biggest = w.iter().flatten().fold(0.0_f64, |a, v| a.max(v.abs()));
    if w.len() != m
        || w.iter().any(|r| r.len() != m || r.iter().any(|v| !v.is_finite()))
        || (0..m).any(|i| w[i][i] < 0.0 || (0..m).any(|j| (w[i][j] - w[j][i]).abs() > 1e-12 * biggest))
    {
        return Err(bad(format!(
            "white noise: the intensity must be a finite, symmetric {m}×{m} matrix with a non-negative diagonal"
        )));
    }
    Ok(())
}

/// A band: at least two frequencies, ascending, finite and not negative,
/// and one density matrix at each.
pub(crate) fn check_band(frequencies: &[f64], densities: usize) -> Result<(), MbdError> {
    if frequencies.len() < 2 || densities != frequencies.len() {
        return Err(bad(format!(
            "random response: {} frequencies and {densities} densities (at least two, one each)",
            frequencies.len()
        )));
    }
    for w in frequencies {
        frequency_ok(*w)?;
    }
    if frequencies.windows(2).any(|w| w[1] <= w[0]) {
        return Err(bad("random response: the frequencies do not ascend".into()));
    }
    Ok(())
}

/// `P` with `A·P + P·Aᵀ + Q = 0` for a stable `A`: Smith's doubling on the
/// Cayley transform `A_d = (p·I − A)⁻¹·(p·I + A)`, `Q_d = 2p·(p·I − A)⁻¹·Q·(p·I − A)⁻ᵀ`,
/// `P = Σ A_dᵏ·Q_d·A_dᵀᵏ`. `None` if it does not settle.
fn smith(a: &[Vec<f64>], q: &[Vec<f64>], p: f64) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let shifted = |sign: f64| -> Vec<Vec<f64>> {
        (0..n)
            .map(|i| (0..n).map(|j| if i == j { p } else { 0.0 } + sign * a[i][j]).collect())
            .collect()
    };
    let lu = ComplexLu::new(
        shifted(-1.0)
            .iter()
            .map(|row| row.iter().map(|v| C64::real(*v)).collect())
            .collect(),
    );
    // L⁻¹·X, column by column.
    let solve = |x: &[Vec<f64>]| -> Vec<Vec<f64>> {
        let columns: Vec<Vec<f64>> = (0..n)
            .map(|j| {
                let b: Vec<C64> = x.iter().map(|row| C64::real(row[j])).collect();
                lu.solve(&b).iter().map(|v| v.re).collect()
            })
            .collect();
        transpose(&columns)
    };
    let mut m = solve(&shifted(1.0));
    let lq = solve(q);
    let mut total: Vec<Vec<f64>> = transpose(&solve(&transpose(&lq)))
        .into_iter()
        .map(|row| row.into_iter().map(|v| 2.0 * p * v).collect())
        .collect();
    for _ in 0..DOUBLINGS {
        let term = mul(&mul(&m, &total), &transpose(&m));
        let size = total.iter().flatten().fold(0.0_f64, |a, v| a.max(v.abs()));
        let change = term.iter().flatten().fold(0.0_f64, |a, v| a.max(v.abs()));
        for (row, add) in total.iter_mut().zip(&term) {
            for (v, d) in row.iter_mut().zip(add) {
                *v += d;
            }
        }
        if !change.is_finite() {
            return None;
        }
        if change <= f64::EPSILON * 0.01 * size {
            let sym = (0..n).map(|i| (0..n).map(|j| 0.5 * (total[i][j] + total[j][i])).collect()).collect();
            return Some(sym);
        }
        m = mul(&m, &m);
    }
    None
}

fn mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = b.first().map_or(0, Vec::len);
    a.iter()
        .map(|row| (0..n).map(|j| row.iter().zip(b).map(|(x, r)| x * r[j]).sum()).collect())
        .collect()
}

fn transpose(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.first().map_or(0, Vec::len);
    (0..n).map(|j| a.iter().map(|row| row[j]).collect()).collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn c(v: [f64; 2]) -> C64 {
    C64::new(v[0], v[1])
}

fn frequency_ok(omega: f64) -> Result<(), MbdError> {
    if omega.is_finite() && omega >= 0.0 {
        Ok(())
    } else {
        Err(bad(format!("the frequency {omega} is negative or not finite")))
    }
}

fn bad(detail: String) -> MbdError {
    MbdError::new(codes::BAD_PLANT, format!("linear plant: {detail}"), "match the plant's inputs and outputs")
}

fn unbounded(detail: String) -> MbdError {
    MbdError::new(
        codes::UNBOUNDED_RESPONSE,
        format!("white noise: {detail}"),
        "damp every mode, and hold every free motion, before asking for a steady random response",
    )
}
