//! Small unit conversions shared by the Conditions preview and the optional
//! grid check. Keep these separate from the solver and from deck parsing.
use crate::constants::KB_CM;
use crate::masterequation::energy_graining::GrainGrid;

/// A UI hint for valid positive list entries. The authoritative syntax check
/// remains the deck parser. A repeated separator has no physical meaning.
pub(super) fn values(text: &str) -> Option<Vec<f64>> {
    let values = text
        .split(|c: char| c.is_whitespace() || c == ',' || c == ';')
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<f64>().ok().filter(|x| x.is_finite() && *x > 0.))
        .collect::<Option<Vec<f64>>>()?;
    (!values.is_empty()).then_some(values)
}

/// The MESS keyword is dimensionless. MarXus uses the minimum bath temperature
/// (K), not the preparation temperature. KB_CM is k_B/(hc), in cm⁻¹/K.
pub(super) fn thermal_scale(t: &[f64]) -> Option<f64> {
    let min = t.iter().copied().reduce(f64::min)?;
    let scale = min * KB_CM;
    (scale.is_finite() && scale > 0.).then_some(scale)
}

/// Return the width actually used at the Workbench's default 1 cm⁻¹ cell
/// resolution. Delegate rounding and the lower bound to the production grid.
pub(super) fn width(ratio: &str, t: &[f64]) -> Option<f64> {
    let raw = ratio.trim().parse::<f64>().ok()? * KB_CM * t.iter().copied().reduce(f64::min)?;
    Some(GrainGrid::new(1.0, raw).ok()?.grain_width_cm1())
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Unsorted temperatures must round to the same whole-cell spacing.
    #[test]
    fn width_uses_lowest_temperature_and_engine_rounding() {
        let temperatures = values("1000, 300 ; 500").unwrap();
        let scale = thermal_scale(&temperatures).unwrap();
        assert_eq!(width(&(39.8 / scale).to_string(), &temperatures), Some(40.));
        assert_eq!(width("0.001", &temperatures), Some(1.));
        assert_eq!(values("-300 800"), None);
        assert_eq!(values("NaN"), None);
        assert_eq!(width("0", &temperatures), None);
    }
}
