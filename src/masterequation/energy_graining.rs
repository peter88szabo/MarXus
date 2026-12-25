//! Energy graining: fine counting cells -> master-equation grains.
//!
//! States are counted on fine cells (1 cm-1 by default), and every convolution (transition-state sums
//! of states, tunneling, inverse Laplace transforms, fragment pairs) is done on the cells. The master
//! equation then works with grains, contiguous blocks of cells: "the energy axis [is divided] into a
//! set of contiguous intervals or grains for which mean values of energy, microcanonical rate
//! coefficient and density of states are assigned" (Pilling, Robertson, Annu. Rev. Phys. Chem. 54, 245
//! (2003), p. 254). Grain values are cell averages:
//!   rho_g = (1/n) sum_{c in g} rho_c                (states per cm-1, averaged over the grain)
//!   W_g   = (1/n) sum_{c in g} N_c                  (number of states of the transition state)
//!   k_g   = W_g/(h rho_g) = sum_c N_c / (h sum_c rho_c),
//! i.e. the grain rate coefficient is the flux-weighted mean (sum of cell fluxes over sum of cell
//! states). Grains lie on one absolute grid common to all wells: grain g collects the absolute cells
//! c = g n - floor(n/2) ... g n - floor(n/2) + n - 1 and is centred at g dE (exactly for odd n, half a cell
//! above for even n), dE = n x cell width. The legacy grain-center approximation evaluates Boltzmann
//! factors at these common centres. The fine-cell convention instead sums absolute-cell Boltzmann
//! factors and uses matching temperature-dependent effective reaction rates, preserving reactive and
//! collisional detailed balance. Cells below the first counted cell of a species hold no states, so
//! the lowest grain of a well may be partially filled.

/// Cells and grains of the master equation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GrainGrid {
    pub cell_width_cm1: f64,
    pub cells_per_grain: usize,
}

impl GrainGrid {
    fn validate(&self) -> Result<(), String> {
        if self.cells_per_grain == 0
            || self.cells_per_grain > isize::MAX as usize
            || !self.cell_width_cm1.is_finite()
            || self.cell_width_cm1 <= 0.0
            || !self.grain_width_cm1().is_finite()
            || self.grain_width_cm1() <= 0.0
        {
            return Err("Grain grid: cell width, cells per grain and grain width must be positive, finite and representable.".into());
        }
        Ok(())
    }

    /// Grid with the requested grain width rounded to a whole number (>= 1) of cells.
    pub fn new(cell_width_cm1: f64, grain_width_cm1: f64) -> Result<Self, String> {
        if !cell_width_cm1.is_finite()
            || !grain_width_cm1.is_finite()
            || cell_width_cm1 <= 0.0
            || grain_width_cm1 <= 0.0
        {
            return Err(format!(
                "Cell width ({cell_width_cm1} cm-1) and grain width ({grain_width_cm1} cm-1) must be positive and finite."
            ));
        }
        let ratio = grain_width_cm1 / cell_width_cm1;
        let rounded = ratio.round();
        if !rounded.is_finite() || rounded > usize::MAX as f64 {
            return Err("Grain grid: the requested cells-per-grain count is not representable.".into());
        }
        let cells_per_grain = (rounded as usize).max(1);
        let grid = Self { cell_width_cm1, cells_per_grain };
        grid.validate()?;
        Ok(grid)
    }

    pub fn grain_width_cm1(&self) -> f64 {
        self.cell_width_cm1 * self.cells_per_grain as f64
    }

    /// Absolute cell of the energy (cm-1) on the common scale.
    pub fn cell_of_energy(&self, energy_cm1: f64) -> Result<isize, String> {
        self.validate()?;
        if !energy_cm1.is_finite() {
            return Err("Grain grid: energy must be finite.".into());
        }
        let rounded = (energy_cm1 / self.cell_width_cm1).round();
        // The upper comparison is conservative because isize::MAX is not exactly representable as f64.
        if !rounded.is_finite() || rounded >= isize::MAX as f64 || rounded < isize::MIN as f64 {
            return Err(format!("Grain grid: energy {energy_cm1} cm-1 lies outside the supported cell-index range."));
        }
        Ok(rounded as isize)
    }

    /// First absolute cell of grain g, with checked index arithmetic.
    pub fn first_cell_of_grain(&self, grain: isize) -> Result<isize, String> {
        self.validate()?;
        let n = self.cells_per_grain as i128;
        let cell = (grain as i128)
            .checked_mul(n)
            .and_then(|value| value.checked_sub(n / 2))
            .ok_or_else(|| format!("Grain grid: first-cell index overflow for grain {grain}."))?;
        isize::try_from(cell).map_err(|_| format!("Grain grid: first cell of grain {grain} lies outside the supported range."))
    }

    /// Grain that contains the absolute cell, with checked index arithmetic.
    pub fn grain_of_cell(&self, cell: isize) -> Result<isize, String> {
        self.validate()?;
        let n = self.cells_per_grain as i128;
        let grain = (cell as i128)
            .checked_add(n / 2)
            .ok_or_else(|| format!("Grain grid: cell-index overflow at {cell}."))?
            .div_euclid(n);
        isize::try_from(grain).map_err(|_| format!("Grain grid: grain of cell {cell} lies outside the supported range."))
    }
}

/// Nonnegative fine-cell values retained for temperature-dependent grain averages.
///
/// `first_cell` is the absolute cell of `values[0]`, and `first_grain` is the first retained
/// master-equation grain. Cells below `first_cell` have zero value. The same representation holds
/// densities of states and transition-state sums of states.
#[derive(Debug, Clone, PartialEq)]
pub struct FineCellData {
    pub grid: GrainGrid,
    pub first_cell: isize,
    pub first_grain: isize,
    pub values: Vec<f64>,
}

impl FineCellData {
    fn first_cell_of_grain_i128(&self, grain: i128) -> Result<i128, String> {
        let n = self.grid.cells_per_grain as i128;
        grain
            .checked_mul(n)
            .and_then(|value| value.checked_sub(n / 2))
            .ok_or_else(|| format!("Fine-cell data: first-cell index overflow for grain {grain}."))
    }

    fn validate_impl(
        &self,
        grain_count: usize,
        grain_width_cm1: f64,
        require_positive_total: bool,
    ) -> Result<(), String> {
        self.grid.validate()?;
        if !grain_width_cm1.is_finite()
            || grain_width_cm1 <= 0.0
            || (self.grid.grain_width_cm1() - grain_width_cm1).abs()
                > 1.0e-12 * grain_width_cm1.max(self.grid.grain_width_cm1())
        {
            return Err("Fine-cell data: inconsistent cell/grain widths.".into());
        }
        if grain_count == 0
            || self.values.is_empty()
            || self.values.iter().any(|value| !value.is_finite() || *value < 0.0)
            || (require_positive_total && self.values.iter().all(|value| *value == 0.0))
        {
            return Err("Fine-cell data: need nonempty, finite, nonnegative values with the required positive total.".into());
        }
        let last_grain = (self.first_grain as i128)
            .checked_add(grain_count as i128 - 1)
            .ok_or_else(|| "Fine-cell data: last-grain index overflow.".to_string())?;
        let last_cell = self
            .first_cell_of_grain_i128(last_grain)?
            .checked_add(self.grid.cells_per_grain as i128 - 1)
            .ok_or_else(|| "Fine-cell data: last-cell index overflow.".to_string())?;
        let required = last_cell
            .checked_sub(self.first_cell as i128)
            .ok_or_else(|| "Fine-cell data: cell-coverage index overflow.".to_string())?;
        if required >= self.values.len() as i128 {
            let data_end = (self.first_cell as i128)
                .checked_add(self.values.len() as i128 - 1)
                .ok_or_else(|| "Fine-cell data: data-end index overflow.".to_string())?;
            return Err(format!(
                "Fine-cell data: cells through {last_cell} are required, but data ends at {data_end}."
            ));
        }
        Ok(())
    }

    /// Validate coverage of `grain_count` grains from `first_grain`. An all-zero channel is valid.
    pub fn validate(&self, grain_count: usize, grain_width_cm1: f64) -> Result<(), String> {
        self.validate_impl(grain_count, grain_width_cm1, false)
    }

    /// Validate a density of states, which must contain at least one positive value.
    pub fn validate_positive(&self, grain_count: usize, grain_width_cm1: f64) -> Result<(), String> {
        self.validate_impl(grain_count, grain_width_cm1, true)
    }

    /// Online log-sum-exp of `(1/n) sum_c values_c exp(-E_c/kT)` on one absolute grain.
    /// If `allow_zero` is true, a grain containing only exact zeros returns negative infinity;
    /// positive values whose logarithmic Boltzmann terms are not finite remain an error.
    fn log_grain_weight_impl(
        &self,
        grain: isize,
        kt_cm1: f64,
        allow_zero: bool,
    ) -> Result<f64, String> {
        if !kt_cm1.is_finite() || kt_cm1 <= 0.0 {
            return Err("Fine-cell data: kT must be positive and finite.".into());
        }
        self.grid.validate()?;
        let n = self.grid.cells_per_grain;
        let start = self.first_cell_of_grain_i128(grain as i128)?;
        let log_n = (n as f64).ln();
        let mut max = f64::NEG_INFINITY;
        let mut scaled_sum = 0.0;
        let mut positive_value = false;
        for offset in 0..n as i128 {
            let cell = start
                .checked_add(offset)
                .ok_or_else(|| format!("Fine-cell data: cell-index overflow in grain {grain}."))?;
            if cell < self.first_cell as i128 {
                continue;
            }
            let index = cell
                .checked_sub(self.first_cell as i128)
                .ok_or_else(|| format!("Fine-cell data: cell-coverage index overflow in grain {grain}."))?;
            if index < 0 || index >= self.values.len() as i128 {
                return Err(format!("Fine-cell data: grain {grain} lies outside the stored cells."));
            }
            let value = self.values[index as usize];
            if !value.is_finite() || value < 0.0 {
                return Err(format!("Fine-cell data: invalid value at absolute cell {cell}."));
            }
            if value == 0.0 {
                continue;
            }
            positive_value = true;
            let energy = cell as f64 * self.grid.cell_width_cm1;
            if !energy.is_finite() {
                return Err(format!("Fine-cell data: non-finite energy at absolute cell {cell}."));
            }
            let term = value.ln() - energy / kt_cm1 - log_n;
            if term.is_nan() || term == f64::INFINITY {
                return Err(format!("Fine-cell data: invalid Boltzmann term at absolute cell {cell}."));
            }
            if term == f64::NEG_INFINITY {
                continue;
            }
            if term > max {
                scaled_sum = if max == f64::NEG_INFINITY {
                    1.0
                } else {
                    scaled_sum * (max - term).exp() + 1.0
                };
                max = term;
            } else {
                scaled_sum += (term - max).exp();
            }
        }
        if max == f64::NEG_INFINITY {
            if allow_zero && !positive_value {
                return Ok(f64::NEG_INFINITY);
            }
            return Err(format!("Fine-cell data: grain {grain} has no finite Boltzmann weight."));
        }
        let log_weight = max + scaled_sum.ln();
        if !log_weight.is_finite() {
            return Err(format!("Fine-cell data: invalid Boltzmann weight at grain {grain}."));
        }
        Ok(log_weight)
    }

    /// Log of `(1/n) sum_{c in g} rho_c exp(-E_c/kT)`, in the units of grain-averaged density.
    /// The integrated weight is `dE` times this value; that common factor cancels in ratios.
    pub fn log_grain_weight(&self, grain: isize, kt_cm1: f64) -> Result<f64, String> {
        self.log_grain_weight_impl(grain, kt_cm1, false)
    }

    /// Logarithmic weighted grain sums, allowing an exactly zero transition-state channel.
    pub fn log_grain_weight_or_zero(&self, grain: isize, kt_cm1: f64) -> Result<f64, String> {
        self.log_grain_weight_impl(grain, kt_cm1, true)
    }

    fn grain_index(&self, index: usize) -> Result<isize, String> {
        (self.first_grain as i128)
            .checked_add(index as i128)
            .ok_or_else(|| "Fine-cell data: grain-index overflow.".to_string())?
            .try_into()
            .map_err(|_| "Fine-cell data: grain index outside the supported range.".into())
    }

    pub fn log_grain_weights(&self, grain_count: usize, kt_cm1: f64) -> Result<Vec<f64>, String> {
        (0..grain_count)
            .map(|i| self.log_grain_weight(self.grain_index(i)?, kt_cm1))
            .collect()
    }

    pub fn log_grain_weights_or_zero(
        &self,
        grain_count: usize,
        kt_cm1: f64,
    ) -> Result<Vec<f64>, String> {
        (0..grain_count)
            .map(|i| self.log_grain_weight_or_zero(self.grain_index(i)?, kt_cm1))
            .collect()
    }
}

/// Averages over the grains first_grain..=last_grain of cell values given for the absolute cells
/// first_cell, first_cell + 1, ...; cells below first_cell count as zero. The values must cover the
/// highest cell of last_grain.
pub fn average_over_grains(
    grid: &GrainGrid,
    values: &[f64],
    first_cell: isize,
    first_grain: isize,
    last_grain: isize,
) -> Result<Vec<f64>, String> {
    grid.validate()?;
    if values.is_empty() || values.iter().any(|value| !value.is_finite()) {
        return Err("Cell averages: values must be nonempty and finite.".into());
    }
    if first_grain > last_grain {
        return Err("Cell averages: first grain lies above last grain.".into());
    }
    let n = grid.cells_per_grain as i128;
    let last_cell = (grid.first_cell_of_grain(last_grain)? as i128)
        .checked_add(n - 1)
        .ok_or_else(|| "Cell averages: last-cell index overflow.".to_string())?;
    let required = last_cell
        .checked_sub(first_cell as i128)
        .ok_or_else(|| "Cell averages: coverage-index overflow.".to_string())?;
    if required >= values.len() as i128 {
        let data_end = (first_cell as i128)
            .checked_add(values.len() as i128 - 1)
            .ok_or_else(|| "Cell averages: data-end index overflow.".to_string())?;
        return Err(format!(
            "Cell values cover the absolute cells {first_cell}..{data_end} but grain {last_grain} needs cell {last_cell}."
        ));
    }
    let count = (last_grain as i128)
        .checked_sub(first_grain as i128)
        .and_then(|value| value.checked_add(1))
        .ok_or_else(|| "Cell averages: grain-count overflow.".to_string())?;
    let count = usize::try_from(count).map_err(|_| "Cell averages: too many grains.".to_string())?;
    let mut out = Vec::new();
    out.try_reserve_exact(count)
        .map_err(|error| format!("Cell averages: cannot allocate {count} grains: {error}"))?;
    for grain in first_grain..=last_grain {
        let start = grid.first_cell_of_grain(grain)? as i128;
        let mut sum = 0.0;
        for offset in 0..n {
            let cell = start
                .checked_add(offset)
                .ok_or_else(|| format!("Cell averages: cell-index overflow in grain {grain}."))?;
            if cell < first_cell as i128 {
                continue;
            }
            let index = cell
                .checked_sub(first_cell as i128)
                .ok_or_else(|| format!("Cell averages: coverage-index overflow in grain {grain}."))?;
            if index < 0 || index >= values.len() as i128 {
                return Err(format!("Cell averages: grain {grain} lies outside the stored cells."));
            }
            sum += values[index as usize];
        }
        let average = sum / n as f64;
        if !average.is_finite() {
            return Err(format!("Cell averages: non-finite average in grain {grain}."));
        }
        out.push(average);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grains_are_centred_on_the_common_grid() {
        let grid = GrainGrid::new(1.0, 5.0).unwrap();
        assert_eq!(grid.first_cell_of_grain(0).unwrap(), -2);
        assert_eq!(grid.first_cell_of_grain(1).unwrap(), 3);
        assert_eq!(grid.first_cell_of_grain(-1).unwrap(), -7);
        for cell in -12..13 {
            let g = grid.grain_of_cell(cell).unwrap();
            assert!(
                grid.first_cell_of_grain(g).unwrap() <= cell
                    && cell < grid.first_cell_of_grain(g + 1).unwrap(),
                "cell {cell}"
            );
        }
        assert_eq!(grid.cell_of_energy(41.6).unwrap(), 42);
        assert_eq!(grid.cell_of_energy(-3.4).unwrap(), -3);
    }

    #[test]
    fn grain_width_is_rounded_to_whole_cells() {
        let grid = GrainGrid::new(1.0, 41.7).unwrap();
        assert_eq!(grid.cells_per_grain, 42);
        assert_eq!(grid.grain_width_cm1(), 42.0);
        assert_eq!(GrainGrid::new(1.0, 0.3).unwrap().cells_per_grain, 1);
        assert!(GrainGrid::new(0.0, 10.0).is_err());
        assert!(GrainGrid::new(1.0, -5.0).is_err());
    }

    #[test]
    fn extreme_grid_indices_return_errors_instead_of_wrapping_or_panicking() {
        for width in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, -1.0] {
            assert!(GrainGrid::new(width, 10.0).is_err());
            assert!(GrainGrid::new(1.0, width).is_err());
        }
        assert!(GrainGrid::new(f64::MIN_POSITIVE, f64::MAX).is_err());
        let grid = GrainGrid::new(1.0, 5.0).unwrap();
        assert!(grid.cell_of_energy(f64::NAN).is_err());
        assert!(grid.cell_of_energy(f64::INFINITY).is_err());
        assert!(grid.cell_of_energy(f64::MAX).is_err());
        assert!(grid.first_cell_of_grain(isize::MAX).is_err());
        assert!(grid.first_cell_of_grain(isize::MIN).is_err());

        // This extreme cell is representable after division; check the result in i128 rather
        // than requiring an error for a mathematically valid index.
        let cell = isize::MAX;
        let grain = grid.grain_of_cell(cell).unwrap();
        let expected = ((cell as i128 + 2).div_euclid(5)) as isize;
        assert_eq!(grain, expected);
        let invalid = GrainGrid { cell_width_cm1: 1.0, cells_per_grain: 0 };
        assert!(invalid.grain_of_cell(cell).is_err());

        assert!(average_over_grains(&grid, &[1.0], 0, 0, isize::MAX).is_err());
        assert_eq!(
            average_over_grains(&grid, &[1.0], isize::MAX, 0, 1).unwrap(),
            vec![0.0, 0.0],
            "cells below first_cell are zero, even at extreme indices"
        );
        assert!(average_over_grains(&grid, &[1.0], 0, isize::MIN, isize::MAX).is_err());
        let single_cell = GrainGrid::new(1.0, 1.0).unwrap();
        assert!(average_over_grains(
            &single_cell,
            &[1.0],
            isize::MIN,
            isize::MAX,
            isize::MAX,
        )
        .is_err());
    }

    #[test]
    fn grain_averages_conserve_the_cell_sum() {
        let grid = GrainGrid::new(1.0, 5.0).unwrap();
        // Cells 3 .. 3+29 hold the values 1..30; grains 0..=6 cover cells -2..=32.
        let values: Vec<f64> = (1..=30).map(|v| v as f64).collect();
        let averages = average_over_grains(&grid, &values, 3, 0, 6).unwrap();
        assert_eq!(averages.len(), 7);
        assert_eq!(averages[0], 0.0); // cells -2..2 lie below the first cell
        assert_eq!(averages[1], (1.0 + 2.0 + 3.0 + 4.0 + 5.0) / 5.0);
        let total: f64 = averages.iter().map(|a| a * 5.0).sum();
        assert_eq!(total, values.iter().sum::<f64>());
    }

    #[test]
    fn a_partially_filled_lowest_grain_averages_over_the_whole_grain() {
        let grid = GrainGrid::new(1.0, 5.0).unwrap();
        // Values start at cell 5: grain 1 (cells 3..7) holds cells 5, 6, 7.
        let averages = average_over_grains(&grid, &[1.0; 10], 5, 1, 2).unwrap();
        assert_eq!(averages, vec![3.0 / 5.0, 1.0]);
    }

    #[test]
    fn values_must_cover_the_highest_grain() {
        let grid = GrainGrid::new(1.0, 5.0).unwrap();
        // Ten values cover the cells 3..=12: grain 2 (cells 8..=12) is covered, grain 3 (13..=17) is not.
        assert!(average_over_grains(&grid, &[1.0; 10], 3, 0, 2).is_ok());
        assert!(average_over_grains(&grid, &[1.0; 10], 3, 0, 3).is_err());
    }

    #[test]
    fn fine_cell_boltzmann_weights_use_absolute_cell_energies() {
        let fine = FineCellData {
            grid: GrainGrid::new(1.0, 2.0).unwrap(),
            first_cell: 0,
            first_grain: 0,
            values: vec![2.0, 4.0, 6.0],
        };
        fine.validate(2, 2.0).unwrap();
        let weights = fine.log_grain_weights(2, 1.0).unwrap();
        // Grain 0 contains cells -1 and 0; the first is below the stored density and has zero states.
        assert!((weights[0] - 0.0).abs() < 1.0e-15);
        // Grain 1 contains cells 1 and 2, not a single Boltzmann factor at its center.
        let expected = (0.5 * (4.0 * (-1.0f64).exp() + 6.0 * (-2.0f64).exp())).ln();
        assert!((weights[1] - expected).abs() < 1.0e-14, "{} vs {expected}", weights[1]);
        let centered = (5.0f64).ln() - 2.0;
        assert!((weights[1] - centered).abs() > 1.0e-3);
    }

    #[test]
    fn fine_cell_weights_reject_invalid_coverage_and_temperatures() {
        let mut fine = FineCellData {
            grid: GrainGrid::new(1.0, 2.0).unwrap(),
            first_cell: 0,
            first_grain: 0,
            values: vec![2.0, 4.0, 6.0],
        };
        assert!(fine.log_grain_weight(0, 0.0).is_err());
        assert!(fine.log_grain_weight(0, f64::NAN).is_err());
        fine.values.pop();
        assert!(fine.validate(2, 2.0).is_err());
        fine.values = vec![0.0; 3];
        assert!(fine.validate(2, 2.0).is_ok(), "an empty reaction channel is valid fine-cell data");
        assert!(fine.validate_positive(2, 2.0).is_err());
    }

    #[test]
    fn fine_cell_log_sum_exp_handles_zero_channels_and_extreme_scales() {
        let mut fine = FineCellData {
            grid: GrainGrid::new(1.0, 2.0).unwrap(),
            first_cell: 0,
            first_grain: 0,
            values: vec![0.0, 1.0e-300, 1.0e300],
        };
        fine.validate(2, 2.0).unwrap();
        assert_eq!(fine.log_grain_weight_or_zero(0, 1.0).unwrap(), f64::NEG_INFINITY);
        assert!(fine.log_grain_weight(0, 1.0).is_err());
        for kt in [0.5, 2.0] {
            let got = fine.log_grain_weight_or_zero(1, kt).unwrap();
            let terms = [(1.0e-300f64).ln() - 1.0 / kt - (2.0f64).ln(), (1.0e300f64).ln() - 2.0 / kt - (2.0f64).ln()];
            let max = terms[0].max(terms[1]);
            let expected = max + terms.iter().map(|term| (term - max).exp()).sum::<f64>().ln();
            assert!((got - expected).abs() < 1.0e-12, "kt={kt}: {got} vs {expected}");
        }

        fine = FineCellData {
            grid: GrainGrid::new(1.0, 1.0).unwrap(),
            first_cell: isize::MAX,
            first_grain: isize::MAX,
            values: vec![1.0],
        };
        assert!(fine.log_grain_weight_or_zero(isize::MAX, f64::MIN_POSITIVE).is_err());
    }
}
