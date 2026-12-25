use super::linear_algebra::{cholesky_solve_spd, DenseMatrix};
use super::norm::{ensure_finite, l2_norm, normalize_in_place, restore_scale};

fn banded_matvec_general(
    diag: &[f64],
    upper: &[Vec<f64>],
    lower: &[Vec<f64>],
    x: &[f64],
) -> Vec<f64> {
    let n = diag.len();
    let mut y = vec![0.0; n];
    for i in 0..n {
        y[i] = diag[i] * x[i];
    }
    debug_assert_eq!(upper.len(), lower.len());
    let bw = upper.len();
    for d in 1..=bw {
        for i in 0..n.saturating_sub(d) {
            let j = i + d;
            y[i] += upper[d - 1][i] * x[j];
            y[j] += lower[d - 1][i] * x[i];
        }
    }
    y
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn validate_bands(
    diag: &[f64],
    upper: &[Vec<f64>],
    lower: &[Vec<f64>],
    rhs: &[f64],
    what: &str,
) -> Result<usize, String> {
    let n = diag.len();
    if rhs.len() != n {
        return Err(format!("{what}: RHS length {} does not match dimension {n}.", rhs.len()));
    }
    if n == 0 {
        return Err(format!("{what}: empty system."));
    }
    if upper.len() != lower.len() {
        return Err(format!("{what}: {} upper bands but {} lower bands.", upper.len(), lower.len()));
    }
    if upper.len() >= n {
        return Err(format!("{what}: {} bands are outside a dimension-{n} matrix.", upper.len()));
    }
    ensure_finite(diag, &format!("{what} diagonal"))?;
    ensure_finite(rhs, &format!("{what} right-hand side"))?;
    for d in 1..=upper.len() {
        let expected = n - d;
        for (side, band) in [("upper", &upper[d - 1]), ("lower", &lower[d - 1])] {
            if band.len() != expected {
                return Err(format!(
                    "{what}: {side} band {d} has length {}, expected {expected}.",
                    band.len()
                ));
            }
            ensure_finite(band, &format!("{what} {side} band {d}"))?;
        }
    }
    Ok(upper.len())
}

pub(crate) fn solve_banded_bicgstab_left_jacobi(
    diag: &[f64],
    upper: &[Vec<f64>],
    lower: &[Vec<f64>],
    rhs: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<Vec<f64>, String> {
    let n = diag.len();
    validate_bands(diag, upper, lower, rhs, "Banded BiCGSTAB")?;
    if tol <= 0.0 || !tol.is_finite() {
        return Err("Invalid tolerance in BiCGSTAB solve.".into());
    }
    if diag.iter().any(|d| !d.is_finite() || *d == 0.0) {
        return Err("Invalid diagonal in BiCGSTAB solve.".into());
    }

    // Left Jacobi preconditioner: solve A' x = b', A' = M^{-1}A, b' = M^{-1}b with M=diag(A).
    ensure_finite(rhs, "Banded BiCGSTAB right-hand side")?;
    let mut b_prime = vec![0.0; n];
    for i in 0..n {
        b_prime[i] = rhs[i] / diag[i];
    }
    let rhs_scale = normalize_in_place(&mut b_prime, "Banded BiCGSTAB preconditioned RHS")?;
    let mut x = vec![0.0; n];
    if rhs_scale == 0.0 {
        return Ok(x);
    }
    let b_norm = l2_norm(&b_prime);
    if !b_norm.is_finite() || b_norm <= 0.0 {
        return Err("Banded BiCGSTAB: invalid normalized RHS norm.".into());
    }

    let mut r = b_prime.clone(); // x=0 => r=b'
    let r0 = r.clone();

    let mut p = vec![0.0; n];
    let mut v = vec![0.0; n];
    let mut s = vec![0.0; n];
    let mut t = vec![0.0; n];

    let mut rho_old = 1.0_f64;
    let mut alpha = 1.0_f64;
    let mut omega = 1.0_f64;

    let initial_relative = l2_norm(&r) / b_norm;
    if !initial_relative.is_finite() {
        return Err("Banded BiCGSTAB: non-finite initial residual.".into());
    }
    if initial_relative <= tol {
        restore_scale(&mut x, rhs_scale, "Banded BiCGSTAB solution")?;
        return Ok(x);
    }

    for _iter in 0..max_iter {
        let rho_new = dot(&r0, &r);
        if !rho_new.is_finite() {
            return Err("BiCGSTAB breakdown (non-finite rho).".into());
        }
        if rho_new.abs() < 1e-300 {
            return Err("BiCGSTAB breakdown (rho ~ 0).".into());
        }

        let beta = (rho_new / rho_old) * (alpha / omega);
        if !beta.is_finite() {
            return Err("BiCGSTAB breakdown (non-finite beta).".into());
        }
        for i in 0..n {
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        }
        ensure_finite(&p, "Banded BiCGSTAB search direction")?;

        // v = A' p = M^{-1}(A p)
        let ap = banded_matvec_general(diag, upper, lower, &p);
        for i in 0..n {
            v[i] = ap[i] / diag[i];
        }
        ensure_finite(&v, "Banded BiCGSTAB operator result")?;

        let denom = dot(&r0, &v);
        if !denom.is_finite() {
            return Err("BiCGSTAB breakdown (non-finite denominator).".into());
        }
        if denom.abs() < 1e-300 {
            return Err("BiCGSTAB breakdown (r0·v ~ 0).".into());
        }
        alpha = rho_new / denom;
        if !alpha.is_finite() {
            return Err("BiCGSTAB breakdown (non-finite alpha).".into());
        }

        for i in 0..n {
            s[i] = r[i] - alpha * v[i];
        }
        ensure_finite(&s, "Banded BiCGSTAB intermediate residual")?;
        let relative = l2_norm(&s) / b_norm;
        if !relative.is_finite() {
            return Err("Banded BiCGSTAB: non-finite residual norm.".into());
        }
        if relative <= tol {
            for i in 0..n {
                x[i] += alpha * p[i];
            }
            restore_scale(&mut x, rhs_scale, "Banded BiCGSTAB solution")?;
            return Ok(x);
        }

        // t = A' s
        let as_vec = banded_matvec_general(diag, upper, lower, &s);
        for i in 0..n {
            t[i] = as_vec[i] / diag[i];
        }
        ensure_finite(&t, "Banded BiCGSTAB operator result")?;

        let t_dot_t = dot(&t, &t);
        if !t_dot_t.is_finite() {
            return Err("BiCGSTAB breakdown (non-finite t·t).".into());
        }
        if t_dot_t.abs() < 1e-300 {
            return Err("BiCGSTAB breakdown (t·t ~ 0).".into());
        }
        omega = dot(&t, &s) / t_dot_t;
        if !omega.is_finite() {
            return Err("BiCGSTAB breakdown (non-finite omega).".into());
        }
        if omega.abs() < 1e-300 {
            return Err("BiCGSTAB breakdown (omega ~ 0).".into());
        }

        for i in 0..n {
            x[i] += alpha * p[i] + omega * s[i];
            r[i] = s[i] - omega * t[i];
        }
        ensure_finite(&x, "Banded BiCGSTAB iterate")?;
        ensure_finite(&r, "Banded BiCGSTAB residual")?;

        let relative = l2_norm(&r) / b_norm;
        if !relative.is_finite() {
            return Err("Banded BiCGSTAB: non-finite residual norm.".into());
        }
        if relative <= tol {
            restore_scale(&mut x, rhs_scale, "Banded BiCGSTAB solution")?;
            return Ok(x);
        }

        rho_old = rho_new;
    }

    Err("BiCGSTAB did not converge within max_iter.".into())
}

pub(crate) fn solve_banded_gauss_seidel(
    diag: &[f64],
    upper: &[Vec<f64>],
    lower: &[Vec<f64>],
    rhs: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<Vec<f64>, String> {
    let n = diag.len();
    let bw = validate_bands(diag, upper, lower, rhs, "Gauss-Seidel")?;
    if !tol.is_finite() || tol <= 0.0 {
        return Err("Invalid tolerance in Gauss-Seidel solve.".into());
    }
    if diag.iter().any(|d| !d.is_finite() || *d == 0.0) {
        return Err("Invalid diagonal in Gauss-Seidel solve.".into());
    }

    ensure_finite(rhs, "Gauss-Seidel right-hand side")?;
    let rhs_norm = l2_norm(rhs);
    if !rhs_norm.is_finite() {
        return Err("Gauss-Seidel: non-finite RHS norm.".into());
    }
    let mut x = vec![0.0; n];
    if rhs_norm == 0.0 {
        return Ok(x);
    }
    let residual_tolerance = tol * rhs_norm;
    if !residual_tolerance.is_finite() {
        return Err("Gauss-Seidel: non-finite residual tolerance.".into());
    }

    for _iter in 0..max_iter {
        let x_old = x.clone();
        for i in 0..n {
            let mut sum = rhs[i];

            // columns < i: (row i, col i-d) stored in lower[d-1][i-d]
            let dmax = bw.min(i);
            for d in 1..=dmax {
                let col = i - d;
                sum -= lower[d - 1][col] * x[col];
            }

            // columns > i: (row i, col i+d) stored in upper[d-1][i]
            let dmax = bw.min(n - 1 - i);
            for d in 1..=dmax {
                let col = i + d;
                sum -= upper[d - 1][i] * x_old[col];
            }

            x[i] = sum / diag[i];
        }

        let ax = banded_matvec_general(diag, upper, lower, &x);
        let mut r = vec![0.0; n];
        for i in 0..n {
            r[i] = ax[i] - rhs[i];
        }
        let residual_norm = l2_norm(&r);
        if !residual_norm.is_finite() {
            return Err("Gauss-Seidel: non-finite residual norm.".into());
        }
        if residual_norm <= residual_tolerance {
            ensure_finite(&x, "Gauss-Seidel solution")?;
            return Ok(x);
        }
    }

    Err("Gauss-Seidel did not converge within max_iter.".into())
}

pub(crate) fn solve_spd_symmetric_banded_cholesky(
    diag: &[f64],
    bands: &[Vec<f64>],
    rhs: &[f64],
) -> Result<Vec<f64>, String> {
    let n = diag.len();
    let bw = validate_bands(diag, bands, bands, rhs, "Banded Cholesky")?;
    if diag.iter().any(|d| *d <= 0.0) {
        return Err("Invalid diagonal in banded Cholesky solve.".into());
    }

    // A is represented by:
    // - diag[i] = A_{i,i}
    // - bands[d-1][i] = A_{i, i+d} = A_{i+d, i} for d=1..bw

    // Cholesky factor L (lower-triangular banded), stored similarly:
    // - l_diag[i] = L_{i,i}
    // - l_sub[d-1][i] = L_{i+d, i}
    let mut l_diag = vec![0.0; n];
    let mut l_sub = (0..bw)
        .map(|d| vec![0.0; n.saturating_sub(d + 1)])
        .collect::<Vec<Vec<f64>>>();

    for i in 0..n {
        let k_min = i.saturating_sub(bw);

        // Compute L_{i,i}
        let mut sum = diag[i];
        for k in k_min..i {
            let d = i - k;
            if d == 0 || d > bw {
                continue;
            }
            let lik = l_sub[d - 1][k];
            sum -= lik * lik;
        }
        if !(sum > 0.0) || !sum.is_finite() {
            return Err(format!(
                "Banded Cholesky failed at i={} (non-SPD pivot).",
                i
            ));
        }
        l_diag[i] = sum.sqrt();

        // Compute column i below diagonal within bandwidth
        let j_max = (i + bw).min(n.saturating_sub(1));
        for j in (i + 1)..=j_max {
            let dj = j - i;
            let mut a_ji = bands[dj - 1][i];

            // subtract Σ_k L_{j,k} L_{i,k}, with k in intersection of bands
            let k_start = k_min.max(j.saturating_sub(bw));
            for k in k_start..i {
                let dik = i - k;
                let djk = j - k;
                if dik == 0 || djk == 0 || dik > bw || djk > bw {
                    continue;
                }
                let lik = l_sub[dik - 1][k];
                let ljk = l_sub[djk - 1][k];
                a_ji -= ljk * lik;
            }

            l_sub[dj - 1][i] = a_ji / l_diag[i];
        }
    }

    // Forward solve: L y = rhs
    let mut y = vec![0.0; n];
    for i in 0..n {
        let k_min = i.saturating_sub(bw);
        let mut sum = rhs[i];
        for k in k_min..i {
            let d = i - k;
            if d == 0 || d > bw {
                continue;
            }
            sum -= l_sub[d - 1][k] * y[k];
        }
        y[i] = sum / l_diag[i];
    }
    ensure_finite(&y, "Banded Cholesky forward solution")?;

    // Back solve: L^T x = y
    let mut x = vec![0.0; n];
    for i_rev in 0..n {
        let i = n - 1 - i_rev;
        let j_max = (i + bw).min(n.saturating_sub(1));
        let mut sum = y[i];
        for j in (i + 1)..=j_max {
            let d = j - i;
            sum -= l_sub[d - 1][i] * x[j];
        }
        x[i] = sum / l_diag[i];
    }
    ensure_finite(&x, "Banded Cholesky solution")?;

    Ok(x)
}

pub(crate) fn solve_spd_symmetric_banded_dense_fallback(
    diag: &[f64],
    bands: &[Vec<f64>],
    rhs: &[f64],
) -> Result<Vec<f64>, String> {
    let n = diag.len();
    validate_bands(diag, bands, bands, rhs, "Dense Cholesky fallback")?;
    let mut a = DenseMatrix::zeros(n);
    for i in 0..n {
        a.set(i, i, diag[i]);
    }
    for d in 1..=bands.len() {
        let b = &bands[d - 1];
        for i in 0..b.len() {
            let j = i + d;
            let v = b[i];
            a.set(i, j, v);
            a.set(j, i, v);
        }
    }
    cholesky_solve_spd(&a, rhs).map_err(|e| format!("Dense Cholesky fallback failed: {e}"))
}

/// Symmetric band matrix: the diagonal and, for every row i, the elements A_{i,k} with
/// i - bandwidth <= k < i (stored row by row; A_{k,i} = A_{i,k}).
#[derive(Debug, Clone)]
pub struct SymmetricBandMatrix {
    n: usize,
    bandwidth: usize,
    diag: Vec<f64>,
    lower: Vec<f64>,
}

impl SymmetricBandMatrix {
    pub fn zeros(n: usize, bandwidth: usize) -> Self {
        Self { n, bandwidth, diag: vec![0.0; n], lower: vec![0.0; n * bandwidth] }
    }

    pub fn dimension(&self) -> usize {
        self.n
    }

    pub fn set_diagonal(&mut self, i: usize, value: f64) {
        self.diag[i] = value;
    }

    /// Largest |A_ii|.
    pub fn max_abs_diagonal(&self) -> f64 {
        self.diag.iter().fold(0.0_f64, |m, d| m.max(d.abs()))
    }

    /// The matrix A + sigma I.
    pub fn shifted(&self, sigma: f64) -> Self {
        let mut shifted = self.clone();
        shifted.diag.iter_mut().for_each(|d| *d += sigma);
        shifted
    }

    /// Set A_{i,k} = A_{k,i} for k < i, i - k <= bandwidth.
    pub fn set_lower(&mut self, i: usize, k: usize, value: f64) {
        assert!(k < i && i - k <= self.bandwidth, "element ({i},{k}) outside the lower band");
        self.lower[i * self.bandwidth + k + self.bandwidth - i] = value;
    }

    /// Cholesky factorization A = L L^T of a symmetric positive definite band matrix; L keeps the band.
    pub fn cholesky(&self) -> Result<BandedCholeskyFactor, String> {
        let (n, bw) = (self.n, self.bandwidth);
        ensure_finite(&self.diag, "Banded Cholesky diagonal")?;
        ensure_finite(&self.lower, "Banded Cholesky lower band")?;
        let mut l = BandedCholeskyFactor { n, bandwidth: bw, diag: vec![0.0; n], lower: self.lower.clone() };
        // Row-oriented Cholesky-Crout: for row i and k < i,
        //   L_ik = (A_ik - sum_{m<k} L_im L_km) / L_kk,   L_ii = sqrt(A_ii - sum_{m<i} L_im^2),
        // where only band elements contribute; row i of L occupies lower[i*bw .. (i+1)*bw] with
        // column k at offset k + bw - i.
        for i in 0..n {
            let first = i.saturating_sub(bw);
            for k in first..i {
                let lo = first.max(k.saturating_sub(bw));
                let mut sum = l.lower[i * bw + k + bw - i];
                for m in lo..k {
                    sum -= l.lower[i * bw + m + bw - i] * l.lower[k * bw + m + bw - k];
                }
                l.lower[i * bw + k + bw - i] = sum / l.diag[k];
            }
            let mut d = self.diag[i];
            for m in first..i {
                let v = l.lower[i * bw + m + bw - i];
                d -= v * v;
            }
            if !(d > 0.0) || !d.is_finite() {
                return Err(format!("Banded Cholesky: non-positive pivot {d:e} in row {i}; the matrix is not positive definite."));
            }
            l.diag[i] = d.sqrt();
        }
        ensure_finite(&l.diag, "Banded Cholesky factor diagonal")?;
        ensure_finite(&l.lower, "Banded Cholesky factor lower band")?;
        Ok(l)
    }
}

/// Banded Cholesky factor L (same storage as `SymmetricBandMatrix`).
#[derive(Debug, Clone)]
pub struct BandedCholeskyFactor {
    n: usize,
    bandwidth: usize,
    diag: Vec<f64>,
    lower: Vec<f64>,
}

impl BandedCholeskyFactor {
    /// Solve L L^T x = rhs.
    pub fn solve(&self, rhs: &[f64]) -> Result<Vec<f64>, String> {
        let (n, bw) = (self.n, self.bandwidth);
        if rhs.len() != n {
            return Err(format!("Banded Cholesky solve: right-hand side of length {} for dimension {n}.", rhs.len()));
        }
        ensure_finite(rhs, "Banded Cholesky solve right-hand side")?;
        ensure_finite(&self.diag, "Banded Cholesky factor diagonal")?;
        ensure_finite(&self.lower, "Banded Cholesky factor lower band")?;
        // Forward substitution L y = rhs.
        let mut x = rhs.to_vec();
        for i in 0..n {
            let mut sum = x[i];
            for k in i.saturating_sub(bw)..i {
                sum -= self.lower[i * bw + k + bw - i] * x[k];
            }
            x[i] = sum / self.diag[i];
        }
        ensure_finite(&x, "Banded Cholesky forward solution")?;
        // Back substitution L^T x = y, by rows of L: once x_i is known, remove its contribution
        // L_ik x_i from the equations k < i.
        for i in (0..n).rev() {
            x[i] /= self.diag[i];
            let xi = x[i];
            for k in i.saturating_sub(bw)..i {
                x[k] -= self.lower[i * bw + k + bw - i] * xi;
            }
        }
        ensure_finite(&x, "Banded Cholesky solution")?;
        Ok(x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Symmetric, diagonally dominant (hence positive definite) band matrix with pseudo-random entries.
    fn spd_band(n: usize, bw: usize) -> (SymmetricBandMatrix, DenseMatrix) {
        let mut band = SymmetricBandMatrix::zeros(n, bw);
        let mut dense = DenseMatrix::zeros(n);
        let mut seed: u64 = 12345;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64) - 0.5
        };
        let mut row_sum = vec![0.0; n];
        for i in 0..n {
            for k in i.saturating_sub(bw)..i {
                let v = next();
                band.set_lower(i, k, v);
                dense.set(i, k, v);
                dense.set(k, i, v);
                row_sum[i] += v.abs();
                row_sum[k] += v.abs();
            }
        }
        for i in 0..n {
            let d = row_sum[i] + 1.0 + next().abs();
            band.set_diagonal(i, d);
            dense.set(i, i, d);
        }
        (band, dense)
    }

    #[test]
    fn banded_cholesky_matches_dense_cholesky() {
        let (band, dense) = spd_band(60, 7);
        let rhs: Vec<f64> = (0..60).map(|i| (i as f64 * 0.37).sin()).collect();
        let x = band.cholesky().unwrap().solve(&rhs).unwrap();
        let x_ref = cholesky_solve_spd(&dense, &rhs).unwrap();
        for i in 0..60 {
            assert!((x[i] - x_ref[i]).abs() < 1e-12 * x_ref[i].abs().max(1.0), "x[{i}] = {} vs {}", x[i], x_ref[i]);
        }
        let ax = dense.matvec(&x).unwrap();
        for i in 0..60 {
            assert!((ax[i] - rhs[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn banded_cholesky_rejects_an_indefinite_matrix() {
        let mut band = SymmetricBandMatrix::zeros(3, 1);
        band.set_diagonal(0, 1.0);
        band.set_diagonal(1, 1.0);
        band.set_diagonal(2, 1.0);
        band.set_lower(1, 0, 2.0); // [[1,2],[2,1]] has eigenvalue -1
        assert!(band.cholesky().is_err());
    }

    #[test]
    fn banded_cholesky_rejects_non_finite_inputs_and_solutions() {
        let mut band = SymmetricBandMatrix::zeros(2, 1);
        band.set_diagonal(0, 1.0);
        band.set_diagonal(1, 2.0);
        band.set_lower(1, 0, 0.1);
        band.set_diagonal(0, f64::NAN);
        assert!(band.cholesky().is_err());

        band.set_diagonal(0, 1.0);
        let factor = band.cholesky().unwrap();
        assert!(factor.solve(&[1.0, f64::NAN]).is_err());

        let mut tiny = SymmetricBandMatrix::zeros(1, 0);
        tiny.set_diagonal(0, 1.0e-320);
        let factor = tiny.cholesky().unwrap();
        assert!(factor.solve(&[1.0e308]).is_err());
    }

    #[test]
    fn banded_bicgstab_scales_tiny_and_huge_rhs_values() {
        let diagonal = vec![1.0];
        let upper: Vec<Vec<f64>> = Vec::new();
        let lower: Vec<Vec<f64>> = Vec::new();
        for scale in [1.0e-200, 1.0e200] {
            let x = solve_banded_bicgstab_left_jacobi(
                &diagonal,
                &upper,
                &lower,
                &[scale],
                1.0e-13,
                20,
            )
            .unwrap();
            assert!((x[0] / scale - 1.0).abs() < 1.0e-13, "scale {scale}: {x:?}");
        }
        let scale = f64::MAX / 1.25;
        let x = solve_banded_bicgstab_left_jacobi(
            &[1.0, 1.0],
            &upper,
            &lower,
            &[scale, scale],
            1.0e-13,
            20,
        )
        .unwrap();
        assert!(x.iter().all(|value| (value / scale - 1.0).abs() < 1.0e-13), "{x:?}");
        assert!(solve_banded_bicgstab_left_jacobi(
            &diagonal,
            &upper,
            &lower,
            &[f64::NAN],
            1.0e-13,
            20,
        )
        .is_err());
    }

    #[test]
    fn banded_solvers_reject_invalid_band_dimensions_before_zero_rhs() {
        let diagonal = [1.0, 1.0];
        let valid = vec![vec![0.1]];
        let short = vec![Vec::<f64>::new()];
        let none: Vec<Vec<f64>> = Vec::new();
        let extra = vec![vec![0.1], Vec::<f64>::new()];
        let nonfinite = vec![vec![f64::NAN]];
        let zero_rhs = [0.0, 0.0];

        assert!(solve_banded_bicgstab_left_jacobi(&diagonal, &valid, &none, &zero_rhs, 1e-13, 20).is_err());
        assert!(solve_banded_bicgstab_left_jacobi(&diagonal, &short, &short, &zero_rhs, 1e-13, 20).is_err());
        assert!(solve_banded_bicgstab_left_jacobi(&diagonal, &extra, &extra, &zero_rhs, 1e-13, 20).is_err());
        assert!(solve_banded_bicgstab_left_jacobi(&diagonal, &nonfinite, &nonfinite, &zero_rhs, 1e-13, 20).is_err());
        assert!(solve_banded_bicgstab_left_jacobi(&diagonal, &valid, &valid, &[0.0], 1e-13, 20).is_err());
        assert!(solve_banded_gauss_seidel(&diagonal, &valid, &none, &zero_rhs, 1e-13, 20).is_err());
        assert!(solve_spd_symmetric_banded_cholesky(&diagonal, &short, &zero_rhs).is_err());
        assert!(solve_spd_symmetric_banded_dense_fallback(&diagonal, &short, &zero_rhs).is_err());
    }

    #[test]
    fn gauss_seidel_rejects_invalid_tolerances() {
        let diagonal = vec![1.0];
        let bands: Vec<Vec<f64>> = Vec::new();
        for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(solve_banded_gauss_seidel(
                &diagonal,
                &bands,
                &bands,
                &[1.0],
                tolerance,
                20,
            )
            .is_err());
        }
    }
}
