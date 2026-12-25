//! Inverse of a small dense matrix by Gauss-Jordan elimination with partial pivoting (W. H. Press,
//! S. A. Teukolsky, W. T. Vetterling, B. P. Flannery, Numerical Recipes in Fortran, 2nd ed. (1992), Sec. 2.1).

use crate::numeric::norm::ensure_finite;

/// Condition and a-posteriori residual diagnostics of a computed dense inverse.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct DenseInverseDiagnostics {
    /// ||A||_inf ||A^-1||_inf, using the computed inverse.
    pub condition_inf: f64,
    /// ||I - A^-1 A||_inf, the maximum row sum of absolute entries.
    pub left_residual_inf: f64,
    /// ||I - A A^-1||_inf, the maximum row sum of absolute entries.
    pub right_residual_inf: f64,
    /// ||A^-1||_inf ||I - A A^-1||_inf: a residual-based forward-error estimate for A X = I.
    /// This is an estimate using the computed inverse norm, not a rigorous bound on the exact inverse.
    pub forward_error_estimate_inf: f64,
    /// eps * condition_inf: a first-order roundoff screening indicator.
    pub roundoff_forward_error_indicator: f64,
}

/// Inverse of the square matrix given by its rows. An error if the matrix is not square or is singular
/// (a pivot of relative size below 1e-14 of the largest element).
pub fn invert_dense(matrix: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    invert_dense_impl(matrix, false).map(|result| result.0)
}

/// [`invert_dense`] together with condition, inverse-residual and forward-error diagnostics.
pub fn invert_dense_with_diagnostics(
    matrix: &[Vec<f64>],
) -> Result<(Vec<Vec<f64>>, DenseInverseDiagnostics), String> {
    invert_dense_impl(matrix, true)
}

fn invert_dense_impl(
    matrix: &[Vec<f64>],
    with_diagnostics: bool,
) -> Result<(Vec<Vec<f64>>, DenseInverseDiagnostics), String> {
    let n = matrix.len();
    if matrix.iter().any(|row| row.len() != n) {
        return Err("invert_dense: the matrix is not square.".into());
    }
    for (r, row) in matrix.iter().enumerate() {
        ensure_finite(row, &format!("invert_dense matrix row {r}"))?;
    }
    let scale = matrix.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    // Augmented matrix [A | I].
    let mut a: Vec<Vec<f64>> = matrix
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut r = row.clone();
            r.extend((0..n).map(|j| if i == j { 1.0 } else { 0.0 }));
            r
        })
        .collect();
    for col in 0..n {
        // Partial pivoting: the largest element of the column at or below the diagonal.
        let pivot_row = (col..n)
            .max_by(|&x, &y| a[x][col].abs().total_cmp(&a[y][col].abs()))
            .unwrap();
        if !(a[pivot_row][col].abs() > 1e-14 * scale) {
            return Err(format!("invert_dense: the matrix is singular (column {col})."));
        }
        a.swap(col, pivot_row);
        let pivot = a[col][col];
        a[col].iter_mut().for_each(|x| *x /= pivot);
        let pivot_row_values = a[col].clone();
        for (r, row) in a.iter_mut().enumerate() {
            if r != col {
                let factor = row[col];
                if factor != 0.0 {
                    row.iter_mut().zip(&pivot_row_values).for_each(|(x, p)| *x -= factor * p);
                }
            }
        }
    }
    let inverse: Vec<Vec<f64>> = a.into_iter().map(|row| row[n..].to_vec()).collect();
    for (r, row) in inverse.iter().enumerate() {
        ensure_finite(row, &format!("invert_dense inverse row {r}"))?;
    }
    if !with_diagnostics || n == 0 {
        return Ok((inverse, DenseInverseDiagnostics::default()));
    }
    let norm_inf = |m: &[Vec<f64>]| {
        m.iter()
            .map(|row| row.iter().map(|x| x.abs()).sum::<f64>())
            .fold(0.0_f64, f64::max)
    };
    let norm_a = norm_inf(matrix);
    let norm_inverse = norm_inf(&inverse);
    let mut left_row_sums = vec![0.0; n];
    let mut right_row_sums = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            let expected = if i == j { 1.0 } else { 0.0 };
            let inverse_a = (0..n).map(|k| inverse[i][k] * matrix[k][j]).sum::<f64>();
            let a_inverse = (0..n).map(|k| matrix[i][k] * inverse[k][j]).sum::<f64>();
            left_row_sums[i] += (inverse_a - expected).abs();
            right_row_sums[i] += (a_inverse - expected).abs();
        }
    }
    let left_residual_inf = left_row_sums.into_iter().fold(0.0_f64, f64::max);
    let right_residual_inf = right_row_sums.into_iter().fold(0.0_f64, f64::max);
    let condition_inf = norm_a * norm_inverse;
    let diagnostics = DenseInverseDiagnostics {
        condition_inf,
        left_residual_inf,
        right_residual_inf,
        forward_error_estimate_inf: norm_inverse * right_residual_inf,
        roundoff_forward_error_indicator: f64::EPSILON * condition_inf,
    };
    if !diagnostics.condition_inf.is_finite()
        || !diagnostics.left_residual_inf.is_finite()
        || !diagnostics.right_residual_inf.is_finite()
        || !diagnostics.forward_error_estimate_inf.is_finite()
    {
        return Err("invert_dense: non-finite inverse diagnostics.".into());
    }
    Ok((inverse, diagnostics))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pseudo_random(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*seed >> 11) as f64 / (1u64 << 53) as f64) - 0.5
    }

    #[test]
    fn the_inverse_times_the_matrix_is_the_identity() {
        let mut seed = 3u64;
        for n in [1usize, 2, 4, 8] {
            let a: Vec<Vec<f64>> = (0..n).map(|_| (0..n).map(|_| pseudo_random(&mut seed)).collect()).collect();
            let inv = invert_dense(&a).unwrap();
            for i in 0..n {
                for j in 0..n {
                    let product: f64 = (0..n).map(|k| inv[i][k] * a[k][j]).sum();
                    assert!((product - if i == j { 1.0 } else { 0.0 }).abs() < 1e-12, "n {n}: ({i},{j}) {product}");
                }
            }
        }
    }

    #[test]
    fn a_zero_leading_element_is_handled_by_pivoting() {
        let inv = invert_dense(&[vec![0.0, 2.0], vec![3.0, 0.0]]).unwrap();
        assert_eq!(inv, vec![vec![0.0, 1.0 / 3.0], vec![0.5, 0.0]]);
    }

    #[test]
    fn singular_and_non_square_matrices_are_errors() {
        assert!(invert_dense(&[vec![1.0, 2.0], vec![2.0, 4.0]]).is_err());
        assert!(invert_dense(&[vec![1.0, 2.0], vec![2.0]]).is_err());
        assert!(invert_dense(&[vec![f64::NAN]]).is_err());
        assert!(invert_dense(&[vec![f64::INFINITY]]).is_err());
    }

    #[test]
    fn diagnostics_use_induced_infinity_norms_and_match_the_plain_inverse() {
        let matrix = vec![vec![1.0, 2.0], vec![3.0, 4.0]];
        let (inverse, diagnostics) = invert_dense_with_diagnostics(&matrix).unwrap();
        assert_eq!(inverse, invert_dense(&matrix).unwrap());
        // ||A||_inf = 7 and ||A^-1||_inf = 3 for this matrix.
        assert!((diagnostics.condition_inf - 21.0).abs() < 1.0e-13);
        assert!(diagnostics.left_residual_inf < 1.0e-14);
        assert!(diagnostics.right_residual_inf < 1.0e-14);
        assert!(diagnostics.forward_error_estimate_inf < 1.0e-13);
        assert_eq!(
            diagnostics.roundoff_forward_error_indicator,
            f64::EPSILON * diagnostics.condition_inf
        );

        let diagonal = vec![vec![2.0, 0.0], vec![0.0, 4.0]];
        let (_, diagonal_diagnostics) = invert_dense_with_diagnostics(&diagonal).unwrap();
        assert_eq!(diagonal_diagnostics.condition_inf, 2.0);
        assert_eq!(diagonal_diagnostics.left_residual_inf, 0.0);
        assert_eq!(diagonal_diagnostics.right_residual_inf, 0.0);
        assert_eq!(diagonal_diagnostics.forward_error_estimate_inf, 0.0);
    }

    #[test]
    fn diagnostics_match_independently_tabulated_nonzero_row_sum_residuals() {
        // Independently evaluated with the same IEEE-754 operations in Python. The row sums,
        // rather than the maximum absolute entries, distinguish these two residuals.
        let matrix = vec![vec![1.0, 2.0], vec![3.0, 5.0]];
        let (_, diagnostics) = invert_dense_with_diagnostics(&matrix).unwrap();
        let expected_left = 1.776_356_839_400_250_5e-15;
        let expected_right = 2.664_535_259_100_375_7e-15;
        assert!(
            (diagnostics.left_residual_inf - expected_left).abs() <= 1.0e-12 * expected_left,
            "{:?}",
            diagnostics
        );
        assert!(
            (diagnostics.right_residual_inf - expected_right).abs() <= 1.0e-12 * expected_right,
            "{:?}",
            diagnostics
        );
        assert_ne!(diagnostics.left_residual_inf, diagnostics.right_residual_inf);
        assert!(diagnostics.forward_error_estimate_inf > 0.0);
    }

    #[test]
    fn diagnostics_expose_an_ill_conditioned_inverse() {
        let matrix = vec![vec![1.0, 1.0], vec![1.0, 1.0 + 1.0e-12]];
        let (inverse, diagnostics) = invert_dense_with_diagnostics(&matrix).unwrap();
        assert!(diagnostics.condition_inf > 1.0e11);
        assert!(diagnostics.roundoff_forward_error_indicator > 1.0e-5);
        let norm_inverse = inverse
            .iter()
            .map(|row| row.iter().map(|x| x.abs()).sum::<f64>())
            .fold(0.0_f64, f64::max);
        assert!(
            (diagnostics.forward_error_estimate_inf
                - norm_inverse * diagnostics.right_residual_inf)
                .abs()
                <= 1.0e-12 * diagnostics.forward_error_estimate_inf.max(1.0)
        );
        assert!(diagnostics.left_residual_inf.is_finite());
        assert!(diagnostics.right_residual_inf.is_finite());
    }
}
