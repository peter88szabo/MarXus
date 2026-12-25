use super::norm::{ensure_finite, l2_norm, normalize_in_place};

pub trait LinearOperator {
    fn dim(&self) -> usize;
    fn matvec(&mut self, x: &[f64], y: &mut [f64]) -> Result<(), String>;
}

pub trait Preconditioner {
    fn dim(&self) -> usize;
    fn apply(&self, rhs: &[f64], out: &mut [f64]) -> Result<(), String>;
}

pub struct IdentityPreconditioner {
    n: usize,
}

impl IdentityPreconditioner {
    pub fn new(n: usize) -> Self {
        Self { n }
    }
}

impl Preconditioner for IdentityPreconditioner {
    fn dim(&self) -> usize {
        self.n
    }

    fn apply(&self, rhs: &[f64], out: &mut [f64]) -> Result<(), String> {
        if rhs.len() != self.n || out.len() != self.n {
            return Err("Dimension mismatch in IdentityPreconditioner.".into());
        }
        out.copy_from_slice(rhs);
        Ok(())
    }
}

pub struct JacobiPreconditioner {
    inv_diag: Vec<f64>,
}

impl JacobiPreconditioner {
    pub fn from_diagonal(diag: &[f64]) -> Result<Self, String> {
        if diag.is_empty() {
            return Err("Empty diagonal for Jacobi preconditioner.".into());
        }
        let mut inv = vec![0.0; diag.len()];
        for (i, (o, d)) in inv.iter_mut().zip(diag.iter()).enumerate() {
            if !d.is_finite() || d.abs() < 1e-300 {
                return Err(format!(
                    "Invalid Jacobi diagonal entry at i={} (value={}).",
                    i, d
                ));
            }
            *o = 1.0 / *d;
        }
        Ok(Self { inv_diag: inv })
    }
}

impl Preconditioner for JacobiPreconditioner {
    fn dim(&self) -> usize {
        self.inv_diag.len()
    }

    fn apply(&self, rhs: &[f64], out: &mut [f64]) -> Result<(), String> {
        let n = self.inv_diag.len();
        if rhs.len() != n || out.len() != n {
            return Err("Dimension mismatch in Jacobi preconditioner.".into());
        }
        for i in 0..n {
            out[i] = rhs[i] * self.inv_diag[i];
        }
        Ok(())
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (yy, xx) in y.iter_mut().zip(x.iter()) {
        *yy += a * (*xx);
    }
}

fn sub_scaled(out: &mut [f64], a: &[f64], scale: f64, b: &[f64]) {
    for ((o, aa), bb) in out.iter_mut().zip(a.iter()).zip(b.iter()) {
        *o = *aa - scale * (*bb);
    }
}

pub struct KrylovDiagnostics {
    pub iterations: usize,
    pub final_residual_relative_l2: f64,
}

/// Apply the preconditioner and normalize the RHS before iteration. The solution is multiplied by
/// the returned scale only after convergence, so tiny/huge RHS values do not underflow/overflow the
/// initial residual or dot products merely because of their units.
fn prepare_rhs(
    m_inv: &dyn Preconditioner,
    rhs: &[f64],
    solver: &str,
) -> Result<(Vec<f64>, f64), String> {
    ensure_finite(rhs, &format!("{solver} right-hand side"))?;
    let mut b_prime = vec![0.0; rhs.len()];
    m_inv.apply(rhs, &mut b_prime)?;
    ensure_finite(&b_prime, &format!("{solver} preconditioned right-hand side"))?;
    let rhs_scale = normalize_in_place(&mut b_prime, &format!("{solver} preconditioned right-hand side"))?;
    Ok((b_prime, rhs_scale))
}

fn finish_solution(
    x: Vec<f64>,
    rhs_scale: f64,
    iterations: usize,
    relative_residual: f64,
    solver: &str,
) -> Result<(Vec<f64>, KrylovDiagnostics), String> {
    if !relative_residual.is_finite() || relative_residual < 0.0 {
        return Err(format!("{solver}: invalid final relative residual {relative_residual}."));
    }
    let x: Vec<f64> = if rhs_scale == 0.0 {
        x
    } else {
        x.into_iter().map(|value| value * rhs_scale).collect()
    };
    ensure_finite(&x, &format!("{solver} solution"))?;
    Ok((
        x,
        KrylovDiagnostics {
            iterations,
            final_residual_relative_l2: relative_residual,
        },
    ))
}

pub fn solve_bicgstab_left_preconditioned(
    op: &mut dyn LinearOperator,
    m_inv: &dyn Preconditioner,
    rhs: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<(Vec<f64>, KrylovDiagnostics), String> {
    let n = op.dim();
    if rhs.len() != n || m_inv.dim() != n {
        return Err("Dimension mismatch in BiCGSTAB.".into());
    }
    if n == 0 {
        return Err("Empty system in BiCGSTAB.".into());
    }
    if tol <= 0.0 || !tol.is_finite() {
        return Err("Invalid tolerance in BiCGSTAB.".into());
    }

    // Left preconditioning: solve A' x = b', with A' = M^{-1}A and b' = M^{-1}b.
    // Iteration uses b'/max_i|b'_i|; finish_solution restores the physical RHS scale.
    let (b_prime, rhs_scale) = prepare_rhs(m_inv, rhs, "BiCGSTAB")?;
    if rhs_scale == 0.0 {
        return finish_solution(vec![0.0; n], 0.0, 0, 0.0, "BiCGSTAB");
    }
    let b_norm = l2_norm(&b_prime);
    if !b_norm.is_finite() || b_norm <= 0.0 {
        return Err("BiCGSTAB: invalid normalized RHS norm.".into());
    }

    let mut x = vec![0.0; n];

    let mut r = b_prime.clone();
    let r0 = r.clone();

    let mut p = vec![0.0; n];
    let mut v = vec![0.0; n];
    let mut s = vec![0.0; n];
    let mut t = vec![0.0; n];

    let mut ap = vec![0.0; n];
    let mut as_vec = vec![0.0; n];

    let mut rho_old = 1.0_f64;
    let mut alpha = 1.0_f64;
    let mut omega = 1.0_f64;

    let mut rel = l2_norm(&r) / b_norm;
    if !rel.is_finite() {
        return Err("BiCGSTAB: non-finite initial residual.".into());
    }
    if rel <= tol {
        return finish_solution(x, rhs_scale, 0, rel, "BiCGSTAB");
    }

    for iter in 0..max_iter {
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
        ensure_finite(&p, "BiCGSTAB search direction")?;

        // v = A' p = M^{-1}(A p)
        op.matvec(&p, &mut ap)?;
        ensure_finite(&ap, "BiCGSTAB operator result")?;
        m_inv.apply(&ap, &mut v)?;
        ensure_finite(&v, "BiCGSTAB preconditioned operator result")?;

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

        sub_scaled(&mut s, &r, alpha, &v);
        ensure_finite(&s, "BiCGSTAB intermediate residual")?;
        rel = l2_norm(&s) / b_norm;
        if !rel.is_finite() {
            return Err("BiCGSTAB: non-finite intermediate residual norm.".into());
        }
        if rel <= tol {
            axpy(&mut x, alpha, &p);
            return finish_solution(x, rhs_scale, iter + 1, rel, "BiCGSTAB");
        }

        // t = A' s
        op.matvec(&s, &mut as_vec)?;
        ensure_finite(&as_vec, "BiCGSTAB operator result")?;
        m_inv.apply(&as_vec, &mut t)?;
        ensure_finite(&t, "BiCGSTAB preconditioned operator result")?;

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
        }
        sub_scaled(&mut r, &s, omega, &t);
        ensure_finite(&x, "BiCGSTAB iterate")?;
        ensure_finite(&r, "BiCGSTAB residual")?;

        rel = l2_norm(&r) / b_norm;
        if !rel.is_finite() {
            return Err("BiCGSTAB: non-finite residual norm.".into());
        }
        if rel <= tol {
            return finish_solution(x, rhs_scale, iter + 1, rel, "BiCGSTAB");
        }

        rho_old = rho_new;
    }

    Err(format!(
        "BiCGSTAB did not converge within max_iter (final rel residual {}).",
        rel
    ))
}

pub fn solve_gmres_left_preconditioned_restarted(
    op: &mut dyn LinearOperator,
    m_inv: &dyn Preconditioner,
    rhs: &[f64],
    tol: f64,
    max_iter: usize,
    restart: usize,
) -> Result<(Vec<f64>, KrylovDiagnostics), String> {
    let n = op.dim();
    if rhs.len() != n || m_inv.dim() != n {
        return Err("Dimension mismatch in GMRES.".into());
    }
    if n == 0 {
        return Err("Empty system in GMRES.".into());
    }
    if tol <= 0.0 || !tol.is_finite() {
        return Err("Invalid tolerance in GMRES.".into());
    }
    if restart == 0 {
        return Err("GMRES restart must be > 0.".into());
    }

    // Normalize the preconditioned RHS before constructing the Krylov basis.
    let (b_prime, rhs_scale) = prepare_rhs(m_inv, rhs, "GMRES")?;
    if rhs_scale == 0.0 {
        return finish_solution(vec![0.0; n], 0.0, 0, 0.0, "GMRES");
    }
    let b_norm = l2_norm(&b_prime);
    if !b_norm.is_finite() || b_norm <= 0.0 {
        return Err("GMRES: invalid normalized RHS norm.".into());
    }

    let mut x = vec![0.0; n];
    let mut total_iter = 0usize;

    // r = b' - A' x, but x=0 => r=b'
    let mut r = b_prime.clone();
    let mut rel = l2_norm(&r) / b_norm;
    if !rel.is_finite() {
        return Err("GMRES: non-finite initial residual.".into());
    }
    if rel <= tol {
        return finish_solution(x, rhs_scale, 0, rel, "GMRES");
    }

    // Workspace
    let m = restart.min(max_iter.max(1));
    let mut v: Vec<Vec<f64>> = (0..(m + 1)).map(|_| vec![0.0; n]).collect();
    let mut h: Vec<Vec<f64>> = (0..(m + 1)).map(|_| vec![0.0; m]).collect();
    let mut cs = vec![0.0; m];
    let mut sn = vec![0.0; m];
    let mut g = vec![0.0; m + 1];
    let mut w = vec![0.0; n];
    let mut tmp = vec![0.0; n];
    let mut y = vec![0.0; m];

    while total_iter < max_iter {
        // v0 = r / beta
        let beta = l2_norm(&r);
        if beta <= 0.0 || !beta.is_finite() {
            return Err("GMRES residual norm invalid.".into());
        }
        for i in 0..n {
            v[0][i] = r[i] / beta;
        }
        for x in &mut g {
            *x = 0.0;
        }
        g[0] = beta;

        let mut inner = 0usize;
        for j in 0..m {
            // w = A' vj = M^{-1}(A vj)
            op.matvec(&v[j], &mut tmp)?;
            ensure_finite(&tmp, "GMRES operator result")?;
            m_inv.apply(&tmp, &mut w)?;
            ensure_finite(&w, "GMRES preconditioned operator result")?;

            // Modified Gram-Schmidt
            for i in 0..=j {
                h[i][j] = dot(&w, &v[i]);
                if !h[i][j].is_finite() {
                    return Err("GMRES: non-finite orthogonalization coefficient.".into());
                }
                axpy(&mut w, -h[i][j], &v[i]);
            }
            ensure_finite(&w, "GMRES orthogonalized vector")?;
            h[j + 1][j] = l2_norm(&w);
            if !h[j + 1][j].is_finite() {
                return Err("GMRES: non-finite orthogonalization norm.".into());
            }
            if h[j + 1][j] > 0.0 {
                for i in 0..n {
                    v[j + 1][i] = w[i] / h[j + 1][j];
                }
            } else {
                for i in 0..n {
                    v[j + 1][i] = 0.0;
                }
            }

            // Apply existing Givens rotations to the new column
            for i in 0..j {
                let temp = cs[i] * h[i][j] + sn[i] * h[i + 1][j];
                h[i + 1][j] = -sn[i] * h[i][j] + cs[i] * h[i + 1][j];
                h[i][j] = temp;
            }

            // Create and apply new Givens rotation
            let (c, s) = givens(h[j][j], h[j + 1][j]);
            cs[j] = c;
            sn[j] = s;
            let temp = c * h[j][j] + s * h[j + 1][j];
            h[j + 1][j] = 0.0;
            h[j][j] = temp;

            let temp_g = c * g[j] + s * g[j + 1];
            g[j + 1] = -s * g[j] + c * g[j + 1];
            g[j] = temp_g;

            inner = j + 1;
            total_iter += 1;

            rel = g[inner].abs() / b_norm;
            if !rel.is_finite() {
                return Err("GMRES: non-finite residual estimate.".into());
            }
            if rel <= tol || total_iter >= max_iter {
                break;
            }
        }

        // Solve upper-triangular system for y
        for i in 0..inner {
            y[i] = g[i];
        }
        for i_rev in 0..inner {
            let i = inner - 1 - i_rev;
            let mut sum = y[i];
            for k in (i + 1)..inner {
                sum -= h[i][k] * y[k];
            }
            if h[i][i].abs() < 1e-300 || !h[i][i].is_finite() {
                return Err("GMRES encountered near-singular Hessenberg diagonal.".into());
            }
            y[i] = sum / h[i][i];
        }
        ensure_finite(&y[..inner], "GMRES Hessenberg solution")?;

        // Update x = x + V(:,0..inner-1) y
        for i in 0..n {
            let mut acc = 0.0;
            for j in 0..inner {
                acc += v[j][i] * y[j];
            }
            x[i] += acc;
        }
        ensure_finite(&x, "GMRES iterate")?;

        // Recompute residual r = b' - A' x
        op.matvec(&x, &mut tmp)?;
        ensure_finite(&tmp, "GMRES operator result")?;
        m_inv.apply(&tmp, &mut w)?;
        ensure_finite(&w, "GMRES preconditioned operator result")?;
        for i in 0..n {
            r[i] = b_prime[i] - w[i];
        }
        ensure_finite(&r, "GMRES residual")?;

        rel = l2_norm(&r) / b_norm;
        if !rel.is_finite() {
            return Err("GMRES: non-finite residual norm.".into());
        }
        if rel <= tol {
            return finish_solution(x, rhs_scale, total_iter, rel, "GMRES");
        }
    }

    Err(format!(
        "GMRES did not converge within max_iter (final rel residual {}).",
        rel
    ))
}

fn givens(a: f64, b: f64) -> (f64, f64) {
    if b == 0.0 {
        return (1.0, 0.0);
    }
    if a == 0.0 {
        return (0.0, 1.0);
    }
    let r = a.hypot(b);
    (a / r, b / r)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Identity(usize);

    impl LinearOperator for Identity {
        fn dim(&self) -> usize {
            self.0
        }

        fn matvec(&mut self, x: &[f64], y: &mut [f64]) -> Result<(), String> {
            if x.len() != self.0 || y.len() != self.0 {
                return Err("Identity dimension mismatch.".into());
            }
            y.copy_from_slice(x);
            Ok(())
        }
    }

    #[test]
    fn tiny_and_huge_rhs_values_are_scaled_before_iteration() {
        for scale in [1.0e-200, 1.0e200] {
            let rhs = [scale];
            let preconditioner = IdentityPreconditioner::new(1);

            let (x, diagnostics) = solve_bicgstab_left_preconditioned(
                &mut Identity(1),
                &preconditioner,
                &rhs,
                1.0e-13,
                20,
            )
            .unwrap();
            assert!((x[0] / scale - 1.0).abs() < 1.0e-13, "BiCGSTAB: {x:?}, scale {scale}");
            assert!(diagnostics.final_residual_relative_l2 <= 1.0e-13);

            let (x, diagnostics) = solve_gmres_left_preconditioned_restarted(
                &mut Identity(1),
                &preconditioner,
                &rhs,
                1.0e-13,
                20,
                20,
            )
            .unwrap();
            assert!((x[0] / scale - 1.0).abs() < 1.0e-13, "GMRES: {x:?}, scale {scale}");
            assert!(diagnostics.final_residual_relative_l2 <= 1.0e-13);
        }
    }

    #[test]
    fn large_rhs_entries_do_not_overflow_normalization() {
        // The unscaled L2 norm overflows, while the exact solution stays below f64::MAX with
        // enough margin for the final floating-point restoration.
        let scale = f64::MAX / 1.25;
        let rhs = [scale, scale];
        let preconditioner = IdentityPreconditioner::new(2);
        let (x, _) = solve_bicgstab_left_preconditioned(
            &mut Identity(2),
            &preconditioner,
            &rhs,
            1.0e-13,
            20,
        )
        .unwrap();
        assert!((x[0] / scale - 1.0).abs() < 1.0e-13, "{x:?}");
        assert!((x[1] / scale - 1.0).abs() < 1.0e-13, "{x:?}");
        let (x, _) = solve_gmres_left_preconditioned_restarted(
            &mut Identity(2),
            &preconditioner,
            &rhs,
            1.0e-13,
            20,
            20,
        )
        .unwrap();
        assert!((x[0] / scale - 1.0).abs() < 1.0e-13, "{x:?}");
        assert!((x[1] / scale - 1.0).abs() < 1.0e-13, "{x:?}");
    }

    #[test]
    fn zero_rhs_is_a_zero_solution_and_non_finite_rhs_is_rejected() {
        let preconditioner = IdentityPreconditioner::new(1);
        let (x, diagnostics) = solve_bicgstab_left_preconditioned(
            &mut Identity(1),
            &preconditioner,
            &[0.0],
            1.0e-13,
            20,
        )
        .unwrap();
        assert_eq!(x, vec![0.0]);
        assert_eq!(diagnostics.iterations, 0);

        assert!(solve_bicgstab_left_preconditioned(
            &mut Identity(1),
            &preconditioner,
            &[f64::NAN],
            1.0e-13,
            20,
        )
        .is_err());
        assert!(solve_gmres_left_preconditioned_restarted(
            &mut Identity(1),
            &preconditioner,
            &[f64::INFINITY],
            1.0e-13,
            20,
            20,
        )
        .is_err());
    }
}
