//! Dense eigenvalue tools for the modal analysis ([`crate::modal`]): the
//! eigenvalues of a real nonsymmetric matrix (balancing, reduction to upper
//! Hessenberg form, the Francis double-shift QR: the EISPACK `balanc` /
//! `elmhes` / `hqr` sequence), its eigenvectors by inverse iteration on the
//! Hessenberg form and back through the reduction (`invit` / `elmbak` /
//! `balbak`), a Cholesky factor, and the complex LU solve a repeated
//! eigenvalue's further mode shapes run on; and the eigenpairs of a real
//! symmetric matrix by cyclic Jacobi rotations (a modal truncation's
//! undamped modes, [`crate::Linearization::truncated`]).

use std::ops::{Add, Div, Mul, Neg, Sub};

/// QR sweeps allowed per eigenvalue (an exceptional shift at 10 and 20).
const MAX_SWEEPS: usize = 60;

/// Balancing passes allowed (each pass only rescales by powers of two;
/// a handful settle any matrix).
const MAX_BALANCE: usize = 100;

/// Jacobi sweeps allowed (each roughly squares the off-diagonal part once
/// the rotation angles are small; a dozen settle any matrix).
const MAX_JACOBI_SWEEPS: usize = 50;

/// A complex number.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct C64 {
    pub re: f64,
    pub im: f64,
}

impl C64 {
    pub const ZERO: C64 = C64 { re: 0.0, im: 0.0 };

    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn real(re: f64) -> Self {
        Self { re, im: 0.0 }
    }

    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
    }

    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    pub fn scale(self, s: f64) -> Self {
        Self::new(self.re * s, self.im * s)
    }
}

impl Add for C64 {
    type Output = C64;
    fn add(self, o: C64) -> C64 {
        C64::new(self.re + o.re, self.im + o.im)
    }
}

impl Sub for C64 {
    type Output = C64;
    fn sub(self, o: C64) -> C64 {
        C64::new(self.re - o.re, self.im - o.im)
    }
}

impl Mul for C64 {
    type Output = C64;
    fn mul(self, o: C64) -> C64 {
        C64::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}

impl Div for C64 {
    type Output = C64;
    /// Smith's division (no overflow from squaring the divisor).
    fn div(self, o: C64) -> C64 {
        if o.re.abs() >= o.im.abs() {
            let r = o.im / o.re;
            let d = o.re + o.im * r;
            C64::new((self.re + self.im * r) / d, (self.im - self.re * r) / d)
        } else {
            let r = o.re / o.im;
            let d = o.re * r + o.im;
            C64::new((self.re * r + self.im) / d, (self.im * r - self.re) / d)
        }
    }
}

impl Neg for C64 {
    type Output = C64;
    fn neg(self) -> C64 {
        C64::new(-self.re, -self.im)
    }
}

/// The eigenvalues `(re, im)` of the square matrix `a` (rows), complex
/// ones in conjugate pairs; `None` when the QR iteration does not settle.
pub(crate) fn eigenvalues(a: Vec<Vec<f64>>) -> Option<Vec<(f64, f64)>> {
    Reduced::new(a).eigenvalues()
}

/// One step `m` of the reduction to Hessenberg form: the row swapped with
/// row `m`, and the multipliers `(i, y)` of the rows below it.
type Elimination = (usize, usize, Vec<(usize, f64)>);

/// A real matrix balanced and reduced to upper Hessenberg form, with the
/// transformations kept (EISPACK's `balbak` / `elmbak` data), for its
/// eigenvalues and then its eigenvectors one at a time.
pub(crate) struct Reduced {
    h: Vec<Vec<f64>>,
    /// Per row and column, the balancing's scale.
    scale: Vec<f64>,
    /// The reduction's steps, in order.
    steps: Vec<Elimination>,
}

impl Reduced {
    pub(crate) fn new(mut a: Vec<Vec<f64>>) -> Self {
        let scale = balance(&mut a);
        let steps = hessenberg(&mut a);
        Self { h: a, scale, steps }
    }

    /// The eigenvalues (see [`eigenvalues`]).
    pub(crate) fn eigenvalues(&self) -> Option<Vec<(f64, f64)>> {
        if self.h.is_empty() {
            return Some(Vec::new());
        }
        hqr(self.h.clone())
    }

    /// An eigenvector of the original matrix for its eigenvalue `s`
    /// (largest entry 1): inverse iteration on `H − s·I`, whose LU costs
    /// O(n²) as `H` is Hessenberg (EISPACK `invit`), then back through the
    /// reduction (`elmbak`) and the balancing (`balbak`).
    pub(crate) fn eigenvector(&self, s: C64, sweeps: usize) -> Vec<C64> {
        let n = self.h.len();
        let size = self.h.iter().map(|row| row.iter().map(|v| v.abs()).sum::<f64>()).fold(s.abs(), f64::max);
        let tiny = (f64::EPSILON * size).max(f64::MIN_POSITIVE);
        // Rows of `H − s·I`; elimination with partial pivoting between each
        // row and the one below (the only nonzero under the diagonal).
        let mut u: Vec<Vec<C64>> = self
            .h
            .iter()
            .enumerate()
            .map(|(i, row)| row.iter().enumerate().map(|(j, &v)| if i == j { C64::real(v) - s } else { C64::real(v) }).collect())
            .collect();
        let mut ops: Vec<(bool, C64)> = Vec::with_capacity(n);
        for k in 0..n.saturating_sub(1) {
            let swap = u[k + 1][k].abs() > u[k][k].abs();
            if swap {
                u.swap(k, k + 1);
            }
            if u[k][k].abs() < tiny {
                u[k][k] = C64::real(tiny);
            }
            let l = u[k + 1][k] / u[k][k];
            let (upper, lower) = u.split_at_mut(k + 1);
            for (x, v) in lower[0][k..].iter_mut().zip(&upper[k][k..]) {
                *x = *x - l * *v;
            }
            ops.push((swap, l));
        }
        if n > 0 && u[n - 1][n - 1].abs() < tiny {
            u[n - 1][n - 1] = C64::real(tiny);
        }
        let solve = |b: &[C64]| -> Vec<C64> {
            let mut x = b.to_vec();
            for (k, &(swap, l)) in ops.iter().enumerate() {
                if swap {
                    x.swap(k, k + 1);
                }
                x[k + 1] = x[k + 1] - l * x[k];
            }
            for i in (0..n).rev() {
                let row = &u[i];
                let t = row[i + 1..].iter().zip(&x[i + 1..]).fold(x[i], |acc, (a, v)| acc - *a * *v);
                x[i] = t / row[i];
            }
            x
        };
        let normalized = |x: Vec<C64>| -> Vec<C64> {
            let big = x.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            if big > 0.0 && big.is_finite() {
                x.iter().map(|v| v.scale(1.0 / big)).collect()
            } else {
                x
            }
        };
        let mut v = vec![C64::real(1.0); n];
        for _ in 0..sweeps {
            v = normalized(solve(&v));
        }
        // Back through the eliminations, last first, then the balancing.
        for (m, pivot, multipliers) in self.steps.iter().rev() {
            for &(i, y) in multipliers {
                v[i] = v[i] + v[*m].scale(y);
            }
            if pivot != m {
                v.swap(*pivot, *m);
            }
        }
        normalized(v.iter().zip(&self.scale).map(|(x, d)| x.scale(*d)).collect())
    }
}

/// Rescale rows and columns by powers of two (a similarity, so no
/// rounding) until their off-diagonal norms are comparable: the QR then
/// sees a matrix whose small eigenvalues are not lost in the large
/// entries.
fn balance(a: &mut [Vec<f64>]) -> Vec<f64> {
    const RADIX: f64 = 2.0;
    let n = a.len();
    let mut scale = vec![1.0; n];
    for _ in 0..MAX_BALANCE {
        let mut settled = true;
        for i in 0..n {
            let (mut c, mut r) = (0.0, 0.0);
            for j in (0..n).filter(|&j| j != i) {
                c += a[j][i].abs();
                r += a[i][j].abs();
            }
            if c == 0.0 || r == 0.0 {
                continue;
            }
            let s = c + r;
            let mut f = 1.0;
            let g = r / RADIX;
            while c < g {
                f *= RADIX;
                c *= RADIX * RADIX;
            }
            let g = r * RADIX;
            while c > g {
                f /= RADIX;
                c /= RADIX * RADIX;
            }
            if (c + r) / f < 0.95 * s {
                settled = false;
                scale[i] *= f;
                for v in a[i].iter_mut() {
                    *v /= f;
                }
                for row in a.iter_mut() {
                    row[i] *= f;
                }
            }
        }
        if settled {
            break;
        }
    }
    scale
}

/// Reduce to upper Hessenberg form by stabilized elementary similarity
/// transformations (Gaussian elimination with pivoting); the entries
/// below the subdiagonal are left at zero. Returns each step's row swap
/// and multipliers ([`Reduced`]).
fn hessenberg(a: &mut [Vec<f64>]) -> Vec<Elimination> {
    let n = a.len();
    let mut steps = Vec::with_capacity(n);
    for m in 1..n.saturating_sub(1) {
        let mut x: f64 = 0.0;
        let mut pivot = m;
        for (j, row) in a.iter().enumerate().skip(m) {
            if row[m - 1].abs() > x.abs() {
                x = row[m - 1];
                pivot = j;
            }
        }
        if pivot != m {
            a.swap(pivot, m);
            for row in a.iter_mut() {
                row.swap(pivot, m);
            }
        }
        let mut multipliers = Vec::new();
        if x == 0.0 {
            steps.push((m, pivot, multipliers));
            continue;
        }
        for i in m + 1..n {
            let y = a[i][m - 1] / x;
            if y == 0.0 {
                continue;
            }
            multipliers.push((i, y));
            a[i][m - 1] = 0.0;
            let (upper, lower) = a.split_at_mut(i);
            for (x, v) in lower[0][m..].iter_mut().zip(&upper[m][m..]) {
                *x -= y * v;
            }
            for row in a.iter_mut() {
                let v = row[i];
                row[m] += y * v;
            }
        }
        steps.push((m, pivot, multipliers));
    }
    steps
}

/// `|a|` with the sign of `b` (`b = 0` counts as positive).
fn sign(a: f64, b: f64) -> f64 {
    if b >= 0.0 {
        a.abs()
    } else {
        -a.abs()
    }
}

/// The eigenvalues of an upper Hessenberg matrix by the Francis
/// double-shift QR (EISPACK `hqr`, here on 1-based indices to keep the
/// classic recurrences legible).
#[allow(clippy::needless_range_loop)]
fn hqr(h: Vec<Vec<f64>>) -> Option<Vec<(f64, f64)>> {
    let n = h.len();
    let mut a = vec![vec![0.0; n + 1]; n + 1];
    for (i, row) in h.iter().enumerate() {
        a[i + 1][1..].copy_from_slice(row);
    }
    let mut wr = vec![0.0; n + 1];
    let mut wi = vec![0.0; n + 1];
    let mut anorm = 0.0;
    for i in 1..=n {
        for j in (i - 1).max(1)..=n {
            anorm += a[i][j].abs();
        }
    }
    let mut nn = n;
    let mut t = 0.0;
    while nn >= 1 {
        let mut its = 0;
        loop {
            // Look for a negligible subdiagonal element.
            let mut l = nn;
            while l >= 2 {
                let mut s = a[l - 1][l - 1].abs() + a[l][l].abs();
                if s == 0.0 {
                    s = anorm;
                }
                if a[l][l - 1].abs() <= f64::EPSILON * s {
                    a[l][l - 1] = 0.0;
                    break;
                }
                l -= 1;
            }
            let mut x = a[nn][nn];
            if l == nn {
                // One root.
                wr[nn] = x + t;
                wi[nn] = 0.0;
                nn -= 1;
            } else {
                let mut y = a[nn - 1][nn - 1];
                let mut w = a[nn][nn - 1] * a[nn - 1][nn];
                if l == nn - 1 {
                    // Two roots.
                    let p = 0.5 * (y - x);
                    let q = p * p + w;
                    let mut z = q.abs().sqrt();
                    x += t;
                    if q >= 0.0 {
                        z = p + sign(z, p);
                        wr[nn - 1] = x + z;
                        wr[nn] = x + z;
                        if z != 0.0 {
                            wr[nn] = x - w / z;
                        }
                        wi[nn - 1] = 0.0;
                        wi[nn] = 0.0;
                    } else {
                        wr[nn - 1] = x + p;
                        wr[nn] = x + p;
                        wi[nn - 1] = -z;
                        wi[nn] = z;
                    }
                    nn -= 2;
                } else {
                    if its == MAX_SWEEPS {
                        return None;
                    }
                    if its == 10 || its == 20 {
                        // Exceptional shift.
                        t += x;
                        for i in 1..=nn {
                            a[i][i] -= x;
                        }
                        let s = a[nn][nn - 1].abs() + a[nn - 1][nn - 2].abs();
                        x = 0.75 * s;
                        y = x;
                        w = -0.4375 * s * s;
                    }
                    its += 1;
                    // Two consecutive small subdiagonal elements.
                    let (mut p, mut q, mut r, mut z): (f64, f64, f64, f64);
                    let mut m = nn - 2;
                    loop {
                        z = a[m][m];
                        let r0 = x - z;
                        let s0 = y - z;
                        p = (r0 * s0 - w) / a[m + 1][m] + a[m][m + 1];
                        q = a[m + 1][m + 1] - z - r0 - s0;
                        r = a[m + 2][m + 1];
                        let s = p.abs() + q.abs() + r.abs();
                        p /= s;
                        q /= s;
                        r /= s;
                        if m == l {
                            break;
                        }
                        let u = a[m][m - 1].abs() * (q.abs() + r.abs());
                        let v = p.abs() * (a[m - 1][m - 1].abs() + z.abs() + a[m + 1][m + 1].abs());
                        if u <= f64::EPSILON * v {
                            break;
                        }
                        m -= 1;
                    }
                    for i in m + 2..=nn {
                        a[i][i - 2] = 0.0;
                        if i != m + 2 {
                            a[i][i - 3] = 0.0;
                        }
                    }
                    // The double QR step on rows l..nn, columns m..nn.
                    for k in m..nn {
                        if k != m {
                            p = a[k][k - 1];
                            q = a[k + 1][k - 1];
                            r = 0.0;
                            if k != nn - 1 {
                                r = a[k + 2][k - 1];
                            }
                            x = p.abs() + q.abs() + r.abs();
                            if x != 0.0 {
                                p /= x;
                                q /= x;
                                r /= x;
                            }
                        }
                        let s = sign((p * p + q * q + r * r).sqrt(), p);
                        if s == 0.0 {
                            continue;
                        }
                        if k == m {
                            if l != m {
                                a[k][k - 1] = -a[k][k - 1];
                            }
                        } else {
                            a[k][k - 1] = -s * x;
                        }
                        p += s;
                        x = p / s;
                        y = q / s;
                        z = r / s;
                        q /= p;
                        r /= p;
                        for j in k..=nn {
                            p = a[k][j] + q * a[k + 1][j];
                            if k != nn - 1 {
                                p += r * a[k + 2][j];
                                a[k + 2][j] -= p * z;
                            }
                            a[k + 1][j] -= p * y;
                            a[k][j] -= p * x;
                        }
                        let mmin = nn.min(k + 3);
                        for i in l..=mmin {
                            p = x * a[i][k] + y * a[i][k + 1];
                            if k != nn - 1 {
                                p += z * a[i][k + 2];
                                a[i][k + 2] -= p * r;
                            }
                            a[i][k + 1] -= p * q;
                            a[i][k] -= p;
                        }
                    }
                }
            }
            if l + 1 >= nn {
                break;
            }
        }
    }
    Some((1..=n).map(|i| (wr[i], wi[i])).collect())
}

/// The lower Cholesky factor `L` of a symmetric positive definite `m`
/// (`m = L·Lᵀ`); `None` when a pivot is not positive beyond the rounding
/// of the largest diagonal entry.
pub(crate) fn cholesky(m: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = m.len();
    let biggest = (0..n).map(|i| m[i][i].abs()).fold(0.0_f64, f64::max);
    let floor = 1.0e-12 * biggest;
    let mut l = vec![vec![0.0; n]; n];
    for j in 0..n {
        let d = m[j][j] - (0..j).map(|k| l[j][k] * l[j][k]).sum::<f64>();
        if d.is_nan() || d <= floor {
            return None;
        }
        let d = d.sqrt();
        l[j][j] = d;
        for i in j + 1..n {
            let s = m[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            l[i][j] = s / d;
        }
    }
    Some(l)
}

/// `L⁻¹·A·L⁻ᵀ` for a lower triangular `L`.
pub(crate) fn congruence(l: &[Vec<f64>], a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    // X = L⁻¹·A, column by column; then (L⁻¹·Xᵀ)ᵀ.
    let solve = |b: Vec<f64>| -> Vec<f64> {
        let mut x = b;
        for i in 0..n {
            let s: f64 = (0..i).map(|k| l[i][k] * x[k]).sum();
            x[i] = (x[i] - s) / l[i][i];
        }
        x
    };
    let x_cols: Vec<Vec<f64>> = (0..n).map(|c| solve((0..n).map(|r| a[r][c]).collect())).collect();
    // x_cols[c][r] = X[r][c]; row r of X is column r of Xᵀ.
    let y_cols: Vec<Vec<f64>> = (0..n).map(|r| solve((0..n).map(|c| x_cols[c][r]).collect())).collect();
    // y_cols[r] is column r of L⁻¹·Xᵀ, i.e. row r of the result.
    y_cols
}

/// The eigenvalues of a symmetric `a` (its lower triangle is read as the
/// mirror of the upper) and an orthonormal eigenvector of each, by cyclic
/// Jacobi rotations: `(values, vectors)` with `vectors[k]` belonging to
/// `values[k]`, in no particular order. A repeated eigenvalue gets as many
/// orthonormal vectors as its multiplicity. `None` when the sweeps do not
/// settle (a non-finite entry).
pub(crate) fn symmetric_eigen(a: &[Vec<f64>]) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let n = a.len();
    let mut a: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| a[i.min(j)][i.max(j)]).collect()).collect();
    // Columns of the accumulated rotations, stored as rows: v[k] is column k.
    let mut v: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
    let size: f64 = a.iter().flatten().map(|x| x * x).sum();
    if !size.is_finite() {
        return None;
    }
    for _ in 0..MAX_JACOBI_SWEEPS {
        let off: f64 = (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j))).map(|(i, j)| a[i][j] * a[i][j]).sum();
        if off <= (f64::EPSILON * f64::EPSILON) * size {
            let values = (0..n).map(|i| a[i][i]).collect();
            return Some((values, v));
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p][q];
                // A negligible entry beside both diagonal entries is
                // rounding: set it to zero rather than rotate on it.
                if apq.abs() <= f64::EPSILON * 1e-2 * (a[p][p].abs().min(a[q][q].abs())) {
                    a[p][q] = 0.0;
                    a[q][p] = 0.0;
                    continue;
                }
                if apq == 0.0 {
                    continue;
                }
                // Golub & Van Loan's symmetric 2×2 Schur decomposition:
                // J = [[c, s], [−s, c]] makes (JᵀAJ)_pq zero.
                let tau = (a[q][q] - a[p][p]) / (2.0 * apq);
                let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                for row in a.iter_mut() {
                    let (x, y) = (row[p], row[q]);
                    row[p] = c * x - s * y;
                    row[q] = s * x + c * y;
                }
                let (row_p, row_q) = (a[p].clone(), a[q].clone());
                for k in 0..n {
                    a[p][k] = c * row_p[k] - s * row_q[k];
                    a[q][k] = s * row_p[k] + c * row_q[k];
                }
                a[p][q] = 0.0;
                a[q][p] = 0.0;
                let (col_p, col_q) = (v[p].clone(), v[q].clone());
                for k in 0..n {
                    v[p][k] = c * col_p[k] - s * col_q[k];
                    v[q][k] = s * col_p[k] + c * col_q[k];
                }
            }
        }
    }
    None
}

/// A real LU factorization with partial pivoting, and how close to
/// singular it found the matrix: its least pivot relative to its largest
/// entry.
pub(crate) struct RealLu {
    lu: Vec<Vec<f64>>,
    perm: Vec<usize>,
    pub(crate) least_pivot: f64,
}

impl RealLu {
    pub(crate) fn new(mut a: Vec<Vec<f64>>) -> Self {
        let n = a.len();
        let biggest = a.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs())).max(f64::MIN_POSITIVE);
        let mut perm: Vec<usize> = (0..n).collect();
        let mut least = f64::INFINITY;
        for k in 0..n {
            let p = (k..n).max_by(|&x, &y| a[x][k].abs().total_cmp(&a[y][k].abs())).expect("k < n");
            if p != k {
                a.swap(p, k);
                perm.swap(p, k);
            }
            least = least.min(a[k][k].abs() / biggest);
            if a[k][k] == 0.0 {
                continue;
            }
            let pivot = a[k][k];
            let (upper, lower) = a.split_at_mut(k + 1);
            let row_k = &upper[k];
            for row in lower.iter_mut() {
                let f = row[k] / pivot;
                row[k] = f;
                for (x, v) in row[k + 1..].iter_mut().zip(&row_k[k + 1..]) {
                    *x -= f * v;
                }
            }
        }
        Self {
            lu: a,
            perm,
            least_pivot: least,
        }
    }

    /// `x` with `A·x = b` (a nonsingular `A`).
    pub(crate) fn solve(&self, b: &[f64]) -> Vec<f64> {
        let n = self.lu.len();
        let mut x: Vec<f64> = self.perm.iter().map(|&p| b[p]).collect();
        for i in 0..n {
            let row = &self.lu[i];
            x[i] -= row[..i].iter().zip(&x[..i]).map(|(l, v)| l * v).sum::<f64>();
        }
        for i in (0..n).rev() {
            let row = &self.lu[i];
            let t = x[i] - row[i + 1..].iter().zip(&x[i + 1..]).map(|(u, v)| u * v).sum::<f64>();
            x[i] = t / row[i];
        }
        x
    }
}

/// A complex LU factorization with partial pivoting. A pivot that
/// vanishes (the matrix is singular, as an inverse iteration's shifted
/// matrix is meant to be) is replaced by the rounding of the largest
/// entry, so the solve amplifies the null direction instead of failing.
pub(crate) struct ComplexLu {
    lu: Vec<Vec<C64>>,
    perm: Vec<usize>,
}

impl ComplexLu {
    pub fn new(mut a: Vec<Vec<C64>>) -> Self {
        let n = a.len();
        let biggest = a
            .iter()
            .flatten()
            .fold(0.0_f64, |m, v| m.max(v.abs()));
        let tiny = (f64::EPSILON * biggest).max(f64::MIN_POSITIVE);
        let mut perm: Vec<usize> = (0..n).collect();
        for k in 0..n {
            let p = (k..n)
                .max_by(|&x, &y| a[x][k].abs().total_cmp(&a[y][k].abs()))
                .expect("k < n");
            if p != k {
                a.swap(p, k);
                perm.swap(p, k);
            }
            if a[k][k].abs() < tiny {
                a[k][k] = C64::real(tiny);
            }
            let pivot = a[k][k];
            let (upper, lower) = a.split_at_mut(k + 1);
            let row_k = &upper[k];
            for row in lower.iter_mut() {
                let f = row[k] / pivot;
                row[k] = f;
                for (x, v) in row[k + 1..].iter_mut().zip(&row_k[k + 1..]) {
                    *x = *x - f * *v;
                }
            }
        }
        Self { lu: a, perm }
    }

    /// `x` with `A·x = b`.
    pub fn solve(&self, b: &[C64]) -> Vec<C64> {
        let n = self.lu.len();
        let mut x: Vec<C64> = self.perm.iter().map(|&p| b[p]).collect();
        for i in 0..n {
            let row = &self.lu[i];
            x[i] = row[..i].iter().zip(&x[..i]).fold(x[i], |s, (l, v)| s - *l * *v);
        }
        for i in (0..n).rev() {
            let row = &self.lu[i];
            let s = row[i + 1..].iter().zip(&x[i + 1..]).fold(x[i], |s, (l, v)| s - *l * *v);
            x[i] = s / row[i];
        }
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The companion matrix of the monic polynomial with coefficients
    /// `c` (highest power first, the leading 1 left out).
    fn companion(c: &[f64]) -> Vec<Vec<f64>> {
        let n = c.len();
        let mut a = vec![vec![0.0; n]; n];
        for (j, v) in c.iter().enumerate() {
            a[0][j] = -v;
        }
        for i in 1..n {
            a[i][i - 1] = 1.0;
        }
        a
    }

    fn sorted(mut e: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
        e.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        e
    }

    fn assert_roots(got: Vec<(f64, f64)>, want: &[(f64, f64)], tol: f64) {
        let got = sorted(got);
        let want = sorted(want.to_vec());
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want) {
            assert!(
                (g.0 - w.0).abs() <= tol && (g.1 - w.1).abs() <= tol,
                "{got:?} vs {want:?}"
            );
        }
    }

    /// Every eigenvector of the reduced matrix solves `A·x = s·x` of the
    /// original one: through the Hessenberg eliminations and the
    /// balancing, for real roots, complex pairs, and a matrix whose rows
    /// differ in scale by 1e6 (so the balancing rescales).
    #[test]
    fn eigenvectors_come_back_through_the_reduction() {
        let mut badly = companion(&[0.0, 2.0, -10.0, 1.0, -10.0]);
        for (i, row) in badly.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v *= 10f64.powi(3 * (i as i32 - j as i32).signum());
            }
        }
        for a in [companion(&[-6.0, 11.0, -6.0]), companion(&[0.0, 2.0, -10.0, 1.0, -10.0]), badly] {
            let reduced = Reduced::new(a.clone());
            let size = a.iter().map(|r| r.iter().map(|v| v.abs()).sum::<f64>()).fold(0.0_f64, f64::max);
            for (re, im) in reduced.eigenvalues().unwrap() {
                let s = C64::new(re, im);
                let x = reduced.eigenvector(s, 3);
                let largest = x.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                assert!((largest - 1.0).abs() < 1e-12, "scaled to its largest entry");
                for (row, xi) in a.iter().zip(&x) {
                    let ax = row.iter().zip(&x).fold(C64::ZERO, |acc, (r, v)| acc + v.scale(*r));
                    let residual = (ax - s * *xi).abs();
                    assert!(residual <= 1e-10 * size.max(s.abs()), "s = {s:?}: residual {residual:e}");
                }
            }
        }
    }

    /// (x − 1)(x − 2)(x − 3): three real roots.
    #[test]
    fn real_roots_of_a_companion_matrix() {
        let e = eigenvalues(companion(&[-6.0, 11.0, -6.0])).unwrap();
        assert_roots(e, &[(1.0, 0.0), (2.0, 0.0), (3.0, 0.0)], 1e-12);
    }

    /// (x² + 1)(x − 2)(x² + 2x + 5) = x⁵ + 2x³ − 10x² + x − 10: a complex
    /// pair on the axis, a real root, a damped pair.
    #[test]
    fn complex_roots_of_a_companion_matrix() {
        let e = eigenvalues(companion(&[0.0, 2.0, -10.0, 1.0, -10.0])).unwrap();
        assert_roots(
            e,
            &[(0.0, 1.0), (0.0, -1.0), (2.0, 0.0), (-1.0, 2.0), (-1.0, -2.0)],
            1e-11,
        );
    }

    /// An undamped oscillator's first-order form, badly scaled: `±i·ω`
    /// with `ω = 1e4`, and a slow one at `1e-3` beside it.
    #[test]
    fn widely_spaced_oscillators() {
        let (w1, w2) = (1.0e4, 1.0e-3);
        let a = vec![
            vec![0.0, 0.0, 1.0, 0.0],
            vec![0.0, 0.0, 0.0, 1.0],
            vec![-w1 * w1, 0.0, 0.0, 0.0],
            vec![0.0, -w2 * w2, 0.0, 0.0],
        ];
        let e = eigenvalues(a).unwrap();
        let mut im: Vec<f64> = e.iter().map(|v| v.1).collect();
        im.sort_by(f64::total_cmp);
        assert!((im[3] - w1).abs() <= 1e-12 * w1, "{e:?}");
        assert!((im[2] - w2).abs() <= 1e-12 * w2, "{e:?}");
        assert!(e.iter().all(|v| v.0.abs() <= 1e-12 * w1), "{e:?}");
    }

    /// A full nonsymmetric matrix of known spectrum: `T·D·T⁻¹` with `T`
    /// unit lower triangular.
    #[test]
    #[allow(clippy::needless_range_loop)]
    fn a_similarity_keeps_its_spectrum() {
        // D: blocks [[−1, 3], [−3, −1]] (−1 ± 3i), 4, 0.5.
        let d = [
            [-1.0, 3.0, 0.0, 0.0],
            [-3.0, -1.0, 0.0, 0.0],
            [0.0, 0.0, 4.0, 0.0],
            [0.0, 0.0, 0.0, 0.5],
        ];
        let t = [
            [1.0, 0.0, 0.0, 0.0],
            [0.3, 1.0, 0.0, 0.0],
            [-0.7, 0.2, 1.0, 0.0],
            [0.5, -0.4, 0.9, 1.0],
        ];
        // T⁻¹ by forward substitution on the identity.
        let mut ti = [[0.0; 4]; 4];
        for c in 0..4 {
            for i in 0..4 {
                let e = if i == c { 1.0 } else { 0.0 };
                let s: f64 = (0..i).map(|k| t[i][k] * ti[k][c]).sum();
                ti[i][c] = e - s;
            }
        }
        let mul = |a: &[[f64; 4]; 4], b: &[[f64; 4]; 4]| {
            let mut c = [[0.0; 4]; 4];
            for i in 0..4 {
                for j in 0..4 {
                    c[i][j] = (0..4).map(|k| a[i][k] * b[k][j]).sum();
                }
            }
            c
        };
        let a = mul(&mul(&t, &d), &ti);
        let e = eigenvalues(a.iter().map(|r| r.to_vec()).collect()).unwrap();
        assert_roots(e, &[(-1.0, 3.0), (-1.0, -3.0), (4.0, 0.0), (0.5, 0.0)], 1e-12);
    }

    #[test]
    fn cholesky_and_congruence() {
        let m = vec![vec![4.0, 2.0], vec![2.0, 3.0]];
        let l = cholesky(&m).unwrap();
        assert!((l[0][0] - 2.0).abs() < 1e-15 && (l[1][0] - 1.0).abs() < 1e-15);
        assert!((l[1][1] - 2.0_f64.sqrt()).abs() < 1e-15);
        // L⁻¹·M·L⁻ᵀ = I.
        let i = congruence(&l, &m);
        for (r, row) in i.iter().enumerate() {
            for (c, v) in row.iter().enumerate() {
                let want = if r == c { 1.0 } else { 0.0 };
                assert!((v - want).abs() < 1e-15, "{i:?}");
            }
        }
        assert!(cholesky(&[vec![1.0, 1.0], vec![1.0, 1.0]]).is_none());
    }

    #[test]
    fn symmetric_eigenpairs_by_jacobi() {
        // Q·diag(λ)·Qᵀ with a repeated eigenvalue and one at zero.
        let values = [3.0, -1.0, 3.0, 0.0, 7.5];
        let n = values.len();
        // A random-looking orthogonal Q: Gram–Schmidt (twice over) on
        // sines of a different frequency each, plus an offset.
        let mut q: Vec<Vec<f64>> = Vec::new();
        for k in 0..n {
            let mut col: Vec<f64> = (0..n).map(|i| ((i + 1) as f64 * (k + 1) as f64 * 0.7).sin() + 0.1 * k as f64).collect();
            for _ in 0..2 {
                for prev in &q {
                    let p: f64 = prev.iter().zip(&col).map(|(a, b)| a * b).sum();
                    col.iter_mut().zip(prev).for_each(|(x, y)| *x -= p * y);
                }
            }
            let norm = col.iter().map(|x| x * x).sum::<f64>().sqrt();
            q.push(col.into_iter().map(|x| x / norm).collect());
        }
        let a: Vec<Vec<f64>> = (0..n)
            .map(|i| (0..n).map(|j| (0..n).map(|k| q[k][i] * values[k] * q[k][j]).sum()).collect())
            .collect();
        let (got, vectors) = symmetric_eigen(&a).unwrap();
        let mut sorted = got.clone();
        sorted.sort_by(f64::total_cmp);
        let mut want = values.to_vec();
        want.sort_by(f64::total_cmp);
        for (g, w) in sorted.iter().zip(&want) {
            assert!((g - w).abs() < 1e-13, "{got:?}");
        }
        for (k, x) in vectors.iter().enumerate() {
            // A·x = λ·x, and the vectors orthonormal.
            for i in 0..n {
                let ax: f64 = (0..n).map(|j| a[i][j] * x[j]).sum();
                assert!((ax - got[k] * x[i]).abs() < 1e-13, "vector {k}");
            }
            for (l, y) in vectors.iter().enumerate() {
                let p: f64 = x.iter().zip(y).map(|(a, b)| a * b).sum();
                assert!((p - if k == l { 1.0 } else { 0.0 }).abs() < 1e-13);
            }
        }
    }

    #[test]
    fn complex_lu_solves() {
        let a = vec![
            vec![C64::new(1.0, 1.0), C64::new(2.0, 0.0)],
            vec![C64::new(0.0, -1.0), C64::new(3.0, 2.0)],
        ];
        let x = [C64::new(0.5, -1.0), C64::new(2.0, 0.25)];
        let b: Vec<C64> = a
            .iter()
            .map(|row| row[0] * x[0] + row[1] * x[1])
            .collect();
        let got = ComplexLu::new(a).solve(&b);
        for (g, w) in got.iter().zip(&x) {
            assert!((*g - *w).abs() < 1e-14, "{got:?}");
        }
    }
}
