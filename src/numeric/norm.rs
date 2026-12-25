//! Scaling-safe vector norms and finite-value validation.

/// Euclidean norm without avoidable overflow or underflow in `x * x`.
///
/// Non-finite input produces a non-finite norm; callers must reject it rather than allowing
/// `f64::max` or a comparison to turn it into an apparently valid value.
pub(crate) fn l2_norm(v: &[f64]) -> f64 {
    let mut scale = 0.0_f64;
    for &x in v {
        if x.is_nan() {
            return f64::NAN;
        }
        scale = scale.max(x.abs());
    }
    if scale == 0.0 {
        return 0.0;
    }
    if !scale.is_finite() {
        return scale;
    }

    let scaled_sum = v
        .iter()
        .map(|&x| {
            let y = x / scale;
            y * y
        })
        .sum::<f64>();
    scale * scaled_sum.sqrt()
}

/// Reject the first non-finite entry with its index and a caller-supplied description.
pub(crate) fn ensure_finite(v: &[f64], what: &str) -> Result<(), String> {
    if let Some((index, &value)) = v.iter().enumerate().find(|(_, x)| !x.is_finite()) {
        return Err(format!("{what}[{index}] is not finite: {value}."));
    }
    Ok(())
}

/// Normalize a vector by its largest magnitude and return the scale needed to restore a linear solution.
/// Unlike normalizing by the L2 norm, this also works when the norm itself overflows although every
/// entry and the eventual linear solution are finite.
pub(crate) fn normalize_in_place(v: &mut [f64], what: &str) -> Result<f64, String> {
    ensure_finite(v, what)?;
    let scale = v.iter().fold(0.0_f64, |scale, x| scale.max(x.abs()));
    if scale > 0.0 {
        for value in v {
            *value /= scale;
        }
    }
    Ok(scale)
}

/// Restore the RHS scale after solving a normalized linear system and reject non-finite results.
pub(crate) fn restore_scale(v: &mut [f64], scale: f64, what: &str) -> Result<(), String> {
    if !scale.is_finite() || scale < 0.0 {
        return Err(format!("{what}: invalid RHS scale {scale}."));
    }
    if scale != 1.0 {
        for value in v.iter_mut() {
            *value *= scale;
        }
    }
    ensure_finite(v, what)
}

/// Validate dimensions, finite values, and ordering of a full eigensystem.
pub(crate) fn validate_eigenpairs(
    n: usize,
    values: &[f64],
    vectors: &[Vec<f64>],
    what: &str,
) -> Result<(), String> {
    if values.len() != n || vectors.len() != n {
        return Err(format!("{what}: inconsistent eigenpair dimensions."));
    }
    ensure_finite(values, &format!("{what} eigenvalues"))?;
    for (k, vector) in vectors.iter().enumerate() {
        if vector.len() != n {
            return Err(format!("{what}: eigenvector {k} has length {}, expected {n}.", vector.len()));
        }
        ensure_finite(vector, &format!("{what} eigenvector {k}"))?;
    }
    if values.windows(2).any(|pair| pair[0] > pair[1]) {
        return Err(format!("{what}: eigenvalues are not ascending."));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn norms_avoid_square_overflow_and_underflow() {
        let huge = l2_norm(&[1.0e200, -1.0e200]);
        assert!((huge / (2.0_f64.sqrt() * 1.0e200) - 1.0).abs() < 1.0e-15);

        let tiny = l2_norm(&[1.0e-200, -1.0e-200]);
        assert!((tiny / (2.0_f64.sqrt() * 1.0e-200) - 1.0).abs() < 1.0e-15);
    }

    #[test]
    fn non_finite_values_are_not_hidden() {
        assert!(l2_norm(&[f64::NAN]).is_nan());
        assert!(l2_norm(&[f64::INFINITY]).is_infinite());
        assert!(ensure_finite(&[1.0, f64::NAN], "test vector").is_err());
    }

    #[test]
    fn normalization_does_not_require_a_representable_l2_norm() {
        let mut rhs = [f64::MAX, f64::MAX];
        let scale = normalize_in_place(&mut rhs, "test RHS").unwrap();
        assert_eq!(scale, f64::MAX);
        assert_eq!(rhs, [1.0, 1.0]);
        let mut solution = [1.0, 1.0];
        restore_scale(&mut solution, scale, "test solution").unwrap();
        assert_eq!(solution, [f64::MAX, f64::MAX]);
    }
}
