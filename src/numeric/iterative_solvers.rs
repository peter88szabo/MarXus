use super::linear_algebra::DenseMatrix;
use super::norm::{ensure_finite, l2_norm, normalize_in_place, restore_scale};

pub struct BiCgStabDiagnostics {
    pub iterations: usize,
    pub final_residual_relative_l2: f64,
}

fn finish_dense_bicgstab(
    mut x: Vec<f64>,
    rhs_scale: f64,
    iterations: usize,
    relative_residual: f64,
) -> Result<(Vec<f64>, BiCgStabDiagnostics), String> {
    if !relative_residual.is_finite() || relative_residual < 0.0 {
        return Err(format!("Dense BiCGSTAB: invalid final residual {relative_residual}."));
    }
    restore_scale(&mut x, rhs_scale, "Dense BiCGSTAB solution")?;
    Ok((
        x,
        BiCgStabDiagnostics {
            iterations,
            final_residual_relative_l2: relative_residual,
        },
    ))
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn axpy_in_place(y: &mut [f64], a: f64, x: &[f64]) {
    for (yy, xx) in y.iter_mut().zip(x.iter()) {
        *yy += a * (*xx);
    }
}

fn sub_scaled(out: &mut [f64], a: &[f64], scale: f64, b: &[f64]) {
    for ((o, aa), bb) in out.iter_mut().zip(a.iter()).zip(b.iter()) {
        *o = *aa - scale * (*bb);
    }
}

fn jacobi_precondition(diag: &[f64], v: &[f64], out: &mut [f64]) {
    for ((o, vv), d) in out.iter_mut().zip(v.iter()).zip(diag.iter()) {
        *o = *vv / *d;
    }
}

pub(crate) fn solve_bicgstab_left_jacobi_dense(
    a: &DenseMatrix,
    rhs: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<(Vec<f64>, BiCgStabDiagnostics), String> {
    let n = a.size();
    if rhs.len() != n {
        return Err("RHS length mismatch in dense BiCGSTAB solve.".into());
    }
    if n == 0 {
        return Err("Empty system in dense BiCGSTAB solve.".into());
    }
    if tol <= 0.0 || !tol.is_finite() {
        return Err("Invalid tolerance in dense BiCGSTAB solve.".into());
    }

    let diag = a.diagonal()?;
    if diag.iter().any(|d| !d.is_finite() || *d == 0.0) {
        return Err("Invalid diagonal for Jacobi preconditioner in BiCGSTAB.".into());
    }

    // Solve A' x = b' with A' = M^{-1}A and b' = M^{-1}b (left Jacobi).
    ensure_finite(rhs, "Dense BiCGSTAB right-hand side")?;
    let mut b_prime = vec![0.0; n];
    jacobi_precondition(&diag, rhs, &mut b_prime);
    let rhs_scale = normalize_in_place(&mut b_prime, "Dense BiCGSTAB preconditioned RHS")?;
    let mut x = vec![0.0; n];
    if rhs_scale == 0.0 {
        return finish_dense_bicgstab(x, 0.0, 0, 0.0);
    }
    let b_norm = l2_norm(&b_prime);
    if !b_norm.is_finite() || b_norm <= 0.0 {
        return Err("Dense BiCGSTAB: invalid normalized RHS norm.".into());
    }

    let mut r = b_prime.clone();
    let r0 = r.clone();

    let mut p = vec![0.0; n];
    let mut v = vec![0.0; n];
    let mut s = vec![0.0; n];
    let mut t = vec![0.0; n];

    let mut rho_old = 1.0_f64;
    let mut alpha = 1.0_f64;
    let mut omega = 1.0_f64;

    let mut rel = l2_norm(&r) / b_norm;
    if !rel.is_finite() {
        return Err("Dense BiCGSTAB: non-finite initial residual.".into());
    }
    if rel <= tol {
        return finish_dense_bicgstab(x, rhs_scale, 0, rel);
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
        ensure_finite(&p, "Dense BiCGSTAB search direction")?;

        // v = A' p = M^{-1}(A p)
        let ap = a.matvec(&p)?;
        jacobi_precondition(&diag, &ap, &mut v);
        ensure_finite(&v, "Dense BiCGSTAB operator result")?;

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
        ensure_finite(&s, "Dense BiCGSTAB intermediate residual")?;
        rel = l2_norm(&s) / b_norm;
        if !rel.is_finite() {
            return Err("Dense BiCGSTAB: non-finite residual norm.".into());
        }
        if rel <= tol {
            axpy_in_place(&mut x, alpha, &p);
            return finish_dense_bicgstab(x, rhs_scale, iter + 1, rel);
        }

        // t = A' s
        let as_vec = a.matvec(&s)?;
        jacobi_precondition(&diag, &as_vec, &mut t);
        ensure_finite(&t, "Dense BiCGSTAB operator result")?;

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
        ensure_finite(&x, "Dense BiCGSTAB iterate")?;
        ensure_finite(&r, "Dense BiCGSTAB residual")?;

        rel = l2_norm(&r) / b_norm;
        if !rel.is_finite() {
            return Err("Dense BiCGSTAB: non-finite residual norm.".into());
        }
        if rel <= tol {
            return finish_dense_bicgstab(x, rhs_scale, iter + 1, rel);
        }

        rho_old = rho_new;
    }

    Err(format!(
        "BiCGSTAB did not converge within max_iter (final rel residual {}).",
        rel
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dense_bicgstab_scales_tiny_and_huge_rhs_values() {
        let mut identity = DenseMatrix::zeros(1);
        identity.set(0, 0, 1.0);
        for scale in [1.0e-200, 1.0e200] {
            let (x, diagnostics) = solve_bicgstab_left_jacobi_dense(
                &identity,
                &[scale],
                1.0e-13,
                20,
            )
            .unwrap();
            assert!((x[0] / scale - 1.0).abs() < 1.0e-13, "scale {scale}: {x:?}");
            assert!(diagnostics.final_residual_relative_l2 <= 1.0e-13);
        }
        let mut identity_two = DenseMatrix::zeros(2);
        identity_two.set(0, 0, 1.0);
        identity_two.set(1, 1, 1.0);
        let scale = f64::MAX / 1.25;
        let (x, _) = solve_bicgstab_left_jacobi_dense(
            &identity_two,
            &[scale, scale],
            1.0e-13,
            20,
        )
        .unwrap();
        assert!(x.iter().all(|value| (value / scale - 1.0).abs() < 1.0e-13), "{x:?}");
        assert!(solve_bicgstab_left_jacobi_dense(&identity, &[f64::NAN], 1.0e-13, 20).is_err());
    }
}
