//! Phenomenological rate coefficients from the chemically significant eigenvalues (CSE) of the master
//! equation: the eigenvalue method of Miller and Klippenstein (J. A. Miller, S. J. Klippenstein, J. Phys.
//! Chem. A 110, 10528 (2006), MK06 eqs. 12-29; Bartis, Widom, J. Chem. Phys. 60, 3474 (1974)) in the
//! formulation of Georgievskii, Miller, Burke, Klippenstein, J. Phys. Chem. A 117, 12146 (2013) (G13), in
//! which bimolecular reactants act as decoupled thermal sources and all bimolecular products (and
//! pseudo-first-order sinks) as infinite sinks.
//!
//! With G the relaxation operator J of the final steady state (all wells, no absorbing barrier), its
//! symmetrized form S = D^-1 J D, D = diag(sqrt(f0)), f0 the Boltzmann weights on the absolute energy scale,
//! eigenvalues Lambda_lambda (ascending) and orthonormal eigenvectors u_lambda, the eigenvector of G is
//! f^(lambda) = D u_lambda (normalized with the scalar product of G13 eq. 12). For N wells the N lowest
//! eigenpairs are the chemical eigenstates (G13 Sec. III; MK06 eq. 19), the others the internal-energy
//! relaxation eigenstates. Then (G13 eqs. 15, 23, 25, 27-30, 21, 22):
//!   M_(i,lambda) = (1/sqrt(Q_i)) sum_(grains of i) f^(lambda),   Q_i = sum_(grains of i) f0
//!   p_lambda^(nu) = sum_(all grains) f^(lambda)(E) k_(->nu)(E)        (k = N#/(h rho), eq. 15)
//!   k_(j->i)  = -sqrt(Q_i/Q_j) (M Lambda M^-1)_(i,j),  k_i = (M Lambda M^-1)_(i,i)   (eq. 27; eq. 29)
//!   k_(i->nu) = (1/sqrt(Q_i)) sum_(lambda chem) (M^-1)_(lambda,i) p_lambda^(nu)      (eq. 30)
//!   k_(nu->i) = (sqrt(Q_i)/Q_nu) sum_(lambda chem) M_(i,lambda) p_lambda^(nu)         (eq. 28)
//!   k_(nu->mu) = (1/Q_nu) sum_(lambda relax) p_lambda^(mu) p_lambda^(nu) / Lambda_lambda  (eq. 21)
//!   k_nu^(c) = (1/Q_nu) sum_(all grains) k_(->nu) f0 = k_(nu->nu) + sum_mu k_(nu->mu) + sum_i k_(nu->i)
//!                                                                                  (eqs. 22-23)
//! where nu labels a bimolecular channel (or the escape sink of a well, an energy-independent k). For the
//! bimolecular reactant the capture rate coefficient k^(c) (the high-pressure association rate coefficient
//! of the entrance channels) gives 1/Q_nu = k^(c) / sum k_(->nu) f0, so that the rates (cm3 s-1) need no
//! partition function of the reactants.
//!
//! Diagnostics: the separation Lambda_N / Lambda_(N+1) (the method requires |lambda_N| << |lambda_(N+1)|,
//! MK06 after eq. 24), the projection of every chemical eigenvector on the relaxational subspace,
//! 1 - sum_i M_(i,lambda)^2 (G13 Fig. 2), the loss balance of eq. 29, detailed balance k_(i->j) Q_i =
//! k_(j->i) Q_j, and the double-precision floor eps max S_ii of the eigenvalues.

use super::chemical_activation_eigen::{full_decomposition, require_symmetry, EigenSolver};
use super::chemical_activation_network::{ChannelDestination, ChemicalActivationNetwork};
use super::chemical_activation_operator::ChemicalActivationOperator;
use super::chemical_activation_steady_state::symmetrize;
use crate::numeric::dense_inverse::{invert_dense_with_diagnostics, DenseInverseDiagnostics};
use crate::numeric::norm::ensure_finite;

/// Ratio Lambda_N / Lambda_(N+1) above which a warning says that the chemical eigenvalues are not well
/// separated from the relaxation ones.
pub const CSE_SEPARATION_WARNING: f64 = 0.1;

/// How `ChemicalEigenvalueMax` (0 < value < 1) decides which of the N lowest eigenvectors are chemical.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ChemicalSubspaceCriterion {
    /// From the lowest, the eigenvectors are chemical while their projection on the relaxational subspace,
    /// 1 - F_ne = 1 - sum_i M_(i,lambda)^2, is at most the value: the "relaxation projection threshold" of
    /// MESS's direct method (`MasterEquation::direct_diagonalization_method`, `CalculationMethod direct`).
    #[default]
    RelaxationProjection,
    /// From the lowest, the eigenvalues are chemical while Lambda <= value x Lambda_(N+1): the rule of MESS's
    /// reaction-complex code (`ReactiveComplex::there_are_bound_groups`, `well_reduction_method`).
    EigenvalueRatio,
}

/// Species merging (G13 Sec. IV), with the criteria of MESS (`MasterEquation::direct_diagonalization_method`, and
/// `ReactiveComplex::threshold_well_partition` for the partition).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CseMerging {
    /// `ChemicalEigenvalueMax` (0 < value < 1): the threshold of `criterion`. If fewer than N eigenvectors are
    /// chemical, the wells are partitioned into that many species. MESS has no default (the keyword is required
    /// there); the MarXus default 0.2 is the value of the MESS decks of the validations. MESS's direct method reads a
    /// value above 1 as the threshold Lambda_(N+1)/Lambda >= value; MarXus refuses it (use EigenvalueRatio with
    /// 1/value).
    pub chemical_eigenvalue_max: f64,
    /// `WellProjectionThreshold`: wells whose projection on the chemical subspace is at least this are
    /// primary wells of the partition (MESS default 0.2).
    pub well_projection_threshold: f64,
    /// `ChemicalSubspaceCriterion` (MarXus block): relaxational projection (MESS direct method, default) or
    /// eigenvalue ratio.
    pub criterion: ChemicalSubspaceCriterion,
}

impl Default for CseMerging {
    fn default() -> Self {
        Self { chemical_eigenvalue_max: 0.2, well_projection_threshold: 0.2, criterion: ChemicalSubspaceCriterion::default() }
    }
}

/// Number of chemical eigenvectors by the relaxation projection threshold of MESS's direct method: counted from the
/// lowest while 1 - F_ne <= `threshold` (mess.cc, `direct_diagonalization_method`: `relaxation_projection[itemp] >
/// chemical_threshold` ends the count).
pub fn chemical_projection_count(relaxational_projections: &[f64], threshold: f64) -> Result<usize, String> {
    ensure_finite(relaxational_projections, "CSE relaxational projections")?;
    if !threshold.is_finite() {
        return Err(format!("CSE projection count: non-finite threshold {threshold}."));
    }
    Ok(relaxational_projections.iter().take_while(|&&p| p <= threshold).count())
}

/// Number of chemical eigenvalues: the eigenvalues (ascending) Lambda_0 .. Lambda_(N-1) that are at most
/// `chemical_eigenvalue_max` x Lambda_N, counted from the lowest (MESS: `eigenval[itemp] > chemical_threshold *
/// relax_eval_min` ends the count, with relax_eval_min = eigenval[well_size()]).
pub fn chemical_eigenvalue_count(
    values: &[f64],
    n_wells: usize,
    chemical_eigenvalue_max: f64,
) -> Result<usize, String> {
    if values.len() <= n_wells {
        return Err(format!(
            "CSE eigenvalue count: {} values cannot provide {n_wells} chemical values and one relaxation value.",
            values.len()
        ));
    }
    ensure_finite(values, "CSE eigenvalue spectrum")?;
    if values.windows(2).any(|pair| pair[0] > pair[1]) {
        return Err("CSE eigenvalue count: the spectrum is not ascending.".into());
    }
    if !chemical_eigenvalue_max.is_finite() || chemical_eigenvalue_max < 0.0 {
        return Err(format!("CSE eigenvalue count: invalid threshold {chemical_eigenvalue_max}."));
    }
    let relaxation = values[n_wells];
    if relaxation <= 0.0 {
        return Err(format!("CSE eigenvalue count: nonpositive relaxation eigenvalue {relaxation}."));
    }
    let cutoff = chemical_eigenvalue_max * relaxation;
    if !cutoff.is_finite() {
        return Err("CSE eigenvalue count: non-finite eigenvalue cutoff.".into());
    }
    Ok(values[..n_wells].iter().take_while(|&&v| v <= cutoff).count())
}

/// The wells grouped into chemical species, and the wells in equilibrium with the bimolecular species.
#[derive(Debug, Clone, PartialEq)]
pub struct WellPartition {
    /// Every group: well indices, ascending; the groups are the merged species.
    pub groups: Vec<Vec<usize>>,
    /// Wells not in any group: in equilibrium with the bimolecular species (no rate coefficients of their own).
    pub bimolecular_group: Vec<usize>,
    /// Number of chemical eigenvalues minus the total projection of the groups on the chemical subspace.
    pub projection_error: f64,
}

/// Projection of a group of wells on the chemical subspace: |P_chem |g>|^2 with the group vector
/// |g> = sum_(w in g) sqrt(Q_w/Q_g) |w> (G13 eqs. 31-32): sum_lambda (sum_w sqrt(Q_w) M_(w,lambda))^2 / Q_g.
fn group_projection(group: &[usize], pop_chem: &[Vec<f64>], q: &[f64]) -> f64 {
    let q_group: f64 = group.iter().map(|&w| q[w]).sum();
    let chem_size = pop_chem.first().map_or(0, |row| row.len());
    (0..chem_size)
        .map(|l| {
            let x: f64 = group.iter().map(|&w| q[w].sqrt() * pop_chem[w][l]).sum();
            x * x
        })
        .sum::<f64>()
        / q_group
}

/// Partition of the wells into `chem_size` species, as MESS (`ReactiveComplex::threshold_well_partition`):
/// 1. the wells ordered by their own projection on the chemical subspace; the primary wells are taken in that
///    order while their projection is at least `well_projection_threshold`, and at least `chem_size` of them;
/// 2. of all partitions of the primary wells into `chem_size` groups, the one with the largest total
///    projection;
/// 3. the other wells, one at a time, into the group whose projection they raise most, while that raise is
///    not negative; the wells left over form the bimolecular group.
///
/// `pop_chem[w][lambda]` = M_(w,lambda) of the chemical eigenvectors (G13 eq. 25), `q` the Q_w of the wells.
const MAX_PARTITION_DEPTH: usize = 64;
const MAX_PARTITION_VISITS: usize = 200_000;

pub fn partition_wells(
    pop_chem: &[Vec<f64>],
    q: &[f64],
    chem_size: usize,
    well_projection_threshold: f64,
) -> Result<WellPartition, String> {
    let n = pop_chem.len();
    if n == 0 || q.len() != n {
        return Err("CSE partition: population and well-partition dimensions differ.".into());
    }
    if chem_size == 0 || chem_size > n {
        return Err(format!("CSE partition: invalid chemical size {chem_size} for {n} wells."));
    }
    if !well_projection_threshold.is_finite() || !(0.0..=1.0).contains(&well_projection_threshold) {
        return Err("CSE partition: the well projection threshold must be finite and lie in [0, 1].".into());
    }
    if q.iter().any(|&x| !x.is_finite() || x <= 0.0) {
        return Err("CSE partition: every well partition function must be positive and finite.".into());
    }
    if !q.iter().sum::<f64>().is_finite() {
        return Err("CSE partition: the total partition function is not finite.".into());
    }
    if pop_chem.iter().any(|row| {
        row.len() != chem_size || row.iter().any(|&x| !x.is_finite())
    }) {
        return Err("CSE partition: projected eigenvectors have invalid dimensions or non-finite entries.".into());
    }

    let mut order: Vec<usize> = (0..n).collect();
    let own: Vec<f64> = (0..n)
        .map(|w| {
            let projection = group_projection(&[w], pop_chem, q);
            if projection.is_finite() {
                Ok(projection)
            } else {
                Err(format!("CSE partition: non-finite projection of well {w}."))
            }
        })
        .collect::<Result<_, String>>()?;
    order.sort_by(|&a, &b| own[b].total_cmp(&own[a]).then(a.cmp(&b)));
    let mut primary = Vec::new();
    for &w in &order {
        if own[w] < well_projection_threshold && primary.len() >= chem_size {
            break;
        }
        primary.push(w);
    }
    if primary.len() > MAX_PARTITION_DEPTH {
        return Err(format!(
            "CSE partition: primary-well depth {} exceeds the limit {MAX_PARTITION_DEPTH}.",
            primary.len()
        ));
    }

    // All partitions of the primary wells into exactly chem_size non-empty groups (restricted growth strings).
    let mut best: Option<(f64, Vec<Vec<usize>>)> = None;
    let mut labels = vec![0usize; primary.len()];
    fn visit(
        k: usize,
        used: usize,
        labels: &mut Vec<usize>,
        primary: &[usize],
        chem_size: usize,
        score: &dyn Fn(&[Vec<usize>]) -> f64,
        best: &mut Option<(f64, Vec<Vec<usize>>)>,
        visits: &mut usize,
    ) -> Result<(), String> {
        *visits = visits
            .checked_add(1)
            .ok_or("CSE partition: visitation counter overflow.")?;
        if *visits > MAX_PARTITION_VISITS {
            return Err(format!("CSE partition: more than {MAX_PARTITION_VISITS} partition visits."));
        }
        if k > MAX_PARTITION_DEPTH {
            return Err(format!("CSE partition: recursion depth exceeds {MAX_PARTITION_DEPTH}."));
        }
        if k == primary.len() {
            if used == chem_size {
                let mut groups = vec![Vec::new(); chem_size];
                for (i, &label) in labels.iter().enumerate() {
                    groups[label].push(primary[i]);
                }
                groups.iter_mut().for_each(|g| g.sort());
                let projection = score(&groups);
                if !projection.is_finite() {
                    return Err("CSE partition: non-finite partition score.".into());
                }
                if best.as_ref().map_or(true, |(p, _)| projection > *p) {
                    *best = Some((projection, groups));
                }
            }
            return Ok(());
        }
        // Not enough elements left to open the missing groups.
        if chem_size - used > primary.len() - k {
            return Ok(());
        }
        for label in 0..(used + 1).min(chem_size) {
            labels[k] = label;
            visit(k + 1, used.max(label + 1), labels, primary, chem_size, score, best, visits)?;
        }
        Ok(())
    }
    let score = |groups: &[Vec<usize>]| groups.iter().map(|g| group_projection(g, pop_chem, q)).sum::<f64>();
    let mut visits = 0;
    visit(0, 0, &mut labels, &primary, chem_size, &score, &mut best, &mut visits)?;
    let mut groups = best
        .ok_or("CSE partition: no valid non-empty partition was found.")?
        .1;

    // The other wells, the best (well, group) pair first, while the projection does not decrease.
    let mut rest: Vec<usize> = (0..n).filter(|w| !primary.contains(w)).collect();
    while !rest.is_empty() && !groups.is_empty() {
        let mut choice: Option<(f64, usize, usize)> = None;
        for (r, &w) in rest.iter().enumerate() {
            for (g, group) in groups.iter().enumerate() {
                let mut with = group.clone();
                with.push(w);
                let raise = group_projection(&with, pop_chem, q) - group_projection(group, pop_chem, q);
                if !raise.is_finite() {
                    return Err("CSE partition: non-finite secondary-well projection gain.".into());
                }
                if choice.map_or(true, |(best, _, _)| raise > best) {
                    choice = Some((raise, r, g));
                }
            }
        }
        match choice {
            Some((raise, r, g)) if raise >= 0.0 => {
                groups[g].push(rest.remove(r));
                groups[g].sort();
            }
            _ => break,
        }
    }
    let final_score = score(&groups);
    let projection_error = chem_size as f64 - final_score;
    if !final_score.is_finite() || !projection_error.is_finite() {
        return Err("CSE partition: non-finite final projection error.".into());
    }
    Ok(WellPartition { groups, bimolecular_group: rest, projection_error })
}

/// A prepared distribution F (a pulse) on the CSE description (G13 eqs. 13, 14, 24, 37-41): per unit of F, the populations
/// of the species after the internal-energy relaxation and the yields formed promptly, during the relaxation, in every
/// bimolecular channel and escape sink. The species then follow the phenomenological rate coefficients, so the long-time
/// yield of a channel x is prompt_x + sum_g n_g (fate of g in x), which equals k_x^T J^-1 F (exact with all eigenpairs).
#[derive(Debug, Clone)]
pub struct SourceProjection {
    pub name: String,
    /// n_g after relaxation, per unit of F, for every species (`PhenomenologicalRates::wells` order).
    pub species_populations: Vec<f64>,
    /// Prompt yields per unit of F (`PhenomenologicalRates::bimolecular` order).
    pub prompt_bimolecular: Vec<f64>,
}

/// Check of a source projection with injected total `total`: without a bimolecular group, sum_g n_g + sum_nu prompt_nu =
/// total within 1e-6. The sum is exact with all eigenpairs: the population of mode lambda is sum_g sqrt(Q_g) M_(g,lambda)
/// and its loss Lambda_lambda times that is sum_nu p_lambda^(nu) (reports/nonthermal_sources_design.md, Section 12.2);
/// wells of a bimolecular group carry population of the chemical modes that is in neither sum. A violation is rounding
/// amplified by the back transformation (Frankcombe, Smith, J. Theor. Comput. Chem. 2, 179 (2003)). Negative parts are
/// not checked: they are physical for a preparation colder than the steady state, whose products form later than those
/// of the CSE species decaying from t = 0 (a negative prompt yield; the incubation).
pub(crate) fn projection_warnings(name: &str, species: &[f64], prompt: &[f64], total: f64, bimolecular_group: bool) -> Vec<String> {
    let mut warnings = Vec::new();
    let sum: f64 = species.iter().chain(prompt).sum();
    if !bimolecular_group && (sum - total).abs() > 1e-6 * total.abs() {
        warnings.push(format!(
            "source projection '{name}': species + prompt sum to {sum:.9e}, the source to {total:.9e}; with all eigenpairs \
             they are equal, so the eigenpairs are not resolved in double precision (Frankcombe, Smith 2003). What to do: \
             use the direct time integration for this preparation (`Method TimeIntegration`)."
        ));
    }
    warnings
}

/// Evaluation policy for a computed CSE diagnostic. Numerical failures return `Err` instead of
/// receiving a status; an invalid regime is computed but not endorsed, and `NotEvaluated` marks
/// missing information such as unassigned free-well population or a partial spectrum.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum CseDiagnosticStatus {
    Accepted = 0,
    InvalidRegime = 1,
    NotEvaluated = 2,
}

impl CseDiagnosticStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Accepted => "Accepted",
            Self::InvalidRegime => "InvalidRegime",
            Self::NotEvaluated => "NotEvaluated",
        }
    }
}

/// Absolute and relative tolerances for the independent prompt-return comparison. The absolute
/// tolerance is relative to the capture coefficient of the row being checked.
pub const CSE_RETURN_RELATIVE_TOLERANCE: f64 = 1.0e-6;
pub const CSE_RETURN_ABSOLUTE_TOLERANCE_OF_CAPTURE: f64 = 1.0e-12;

/// Independent checks of the own-row return of a bimolecular species. The closure value is the
/// existing eq. 22 assignment; the spectral values are evaluated independently from eq. 21 and
/// from the complete-spectrum eventual-return sum.
#[derive(Debug, Clone)]
pub struct ReturnDiagnostics {
    pub status: CseDiagnosticStatus,
    /// Independently evaluated prompt return, summing every nonchemical mode.
    pub prompt_spectral_cm3_s: f64,
    /// Own-row value assigned by capture closure (eq. 22), not an independent check.
    pub prompt_closure_cm3_s: f64,
    pub prompt_absolute_deviation_cm3_s: f64,
    pub prompt_relative_deviation: f64,
    /// Eventual return evaluated over the complete spectrum.
    pub eventual_spectral_cm3_s: f64,
    /// Net prompt reaction from the stored non-return rates.
    pub prompt_net_cm3_s: f64,
    /// Capture minus the independent eventual return.
    pub eventual_net_spectral_cm3_s: f64,
    /// Capture minus all stored outgoing rates, including the closure own-row value.
    pub capture_balance_residual_cm3_s: f64,
    /// Sum of absolute closure terms divided by the magnitude of their small remainder.
    pub closure_cancellation_ratio: f64,
}

/// Rate coefficients from a bimolecular species, the reactant or a product (cm3 s-1).
#[derive(Debug, Clone)]
pub struct ReactantRates {
    pub name: String,
    /// Capture (high-pressure association) rate coefficient k^(c).
    pub capture_cm3_s: f64,
    /// k_(R->i) for every species (G13 eq. 28).
    pub to_well_cm3_s: Vec<f64>,
    /// k_(R->nu) for every bimolecular channel (G13 eq. 21); the entry of the species itself is the return
    /// k_(R->R) from the capture balance (eq. 22). Use `return_diagnostics` for its independent check.
    pub to_bimolecular_cm3_s: Vec<f64>,
    pub return_diagnostics: ReturnDiagnostics,
}

/// Evaluate `capture / denominator * sum_modes p_l^2 / Lambda_l` without forming `p_l^2`.
/// Exact zero couplings contribute zero; a positive result that underflows is a numerical error.
fn spectral_return_sum(
    capture: f64,
    denominator: f64,
    p: &[f64],
    values: &[f64],
    modes: std::ops::Range<usize>,
) -> Result<f64, String> {
    if !capture.is_finite() || capture <= 0.0 || !denominator.is_finite() || denominator <= 0.0 {
        return Err("Spectral return: capture and association flux must be positive and finite.".into());
    }
    if p.len() != values.len() || modes.start > modes.end || modes.end > values.len() {
        return Err("Spectral return: inconsistent mode dimensions.".into());
    }
    let mut max_log = f64::NEG_INFINITY;
    let mut scaled_sum = 0.0;
    let mut nonzero = false;
    for l in modes {
        let lambda = values[l];
        if !lambda.is_finite() || lambda <= 0.0 || !p[l].is_finite() {
            return Err(format!("Spectral return: invalid mode {l}."));
        }
        if p[l] == 0.0 {
            continue;
        }
        nonzero = true;
        let log_term = 2.0 * p[l].abs().ln() - lambda.ln();
        if !log_term.is_finite() {
            return Err(format!("Spectral return: non-finite logarithmic term at mode {l}."));
        }
        if log_term > max_log {
            scaled_sum = if max_log == f64::NEG_INFINITY {
                1.0
            } else {
                scaled_sum * (max_log - log_term).exp() + 1.0
            };
            max_log = log_term;
        } else {
            scaled_sum += (log_term - max_log).exp();
        }
    }
    if !nonzero {
        return Ok(0.0);
    }
    let log_rate = capture.ln() - denominator.ln() + max_log + scaled_sum.ln();
    if !log_rate.is_finite() {
        return Err("Spectral return: non-finite logarithmic rate.".into());
    }
    let rate = log_rate.exp();
    if rate == 0.0 {
        return Err(format!(
            "Spectral return: a positive return rate underflows to zero (log rate {log_rate})."
        ));
    }
    if !rate.is_finite() {
        return Err(format!("Spectral return: return rate overflows (log rate {log_rate})."));
    }
    Ok(rate)
}

/// Evaluate `capture / denominator * sum_modes p_mu,l p_r,l / Lambda_l` with signed
/// log-sum-exp scaling. Forming either the capture ratio or a product of two couplings first can
/// overflow or underflow even when the final rate is representable.
fn spectral_cross_sum(
    capture: f64,
    denominator: f64,
    p_mu: &[f64],
    p_r: &[f64],
    values: &[f64],
    modes: std::ops::Range<usize>,
) -> Result<f64, String> {
    if !capture.is_finite() || capture <= 0.0 || !denominator.is_finite() || denominator <= 0.0 {
        return Err("Spectral cross rate: capture and association flux must be positive and finite.".into());
    }
    if p_mu.len() != values.len()
        || p_r.len() != values.len()
        || modes.start > modes.end
        || modes.end > values.len()
    {
        return Err("Spectral cross rate: inconsistent mode dimensions.".into());
    }
    let mut terms = Vec::new();
    for l in modes {
        let lambda = values[l];
        if !lambda.is_finite() || lambda <= 0.0 || !p_mu[l].is_finite() || !p_r[l].is_finite() {
            return Err(format!("Spectral cross rate: invalid mode {l}."));
        }
        if p_mu[l] == 0.0 || p_r[l] == 0.0 {
            continue;
        }
        let log_magnitude = p_mu[l].abs().ln() + p_r[l].abs().ln() - lambda.ln();
        if !log_magnitude.is_finite() {
            return Err(format!("Spectral cross rate: non-finite logarithmic term at mode {l}."));
        }
        let sign = if (p_mu[l] < 0.0) ^ (p_r[l] < 0.0) { -1.0 } else { 1.0 };
        terms.push((sign, log_magnitude));
    }
    if terms.is_empty() {
        return Ok(0.0);
    }
    let max_log = terms.iter().map(|term| term.1).fold(f64::NEG_INFINITY, f64::max);
    // Neumaier compensation reduces avoidable loss when positive and negative modes cancel.
    let mut sum = 0.0_f64;
    let mut compensation = 0.0_f64;
    let mut absolute_sum = 0.0_f64;
    for &(sign, log_magnitude) in &terms {
        let term = sign * (log_magnitude - max_log).exp();
        let next = sum + term;
        compensation += if sum.abs() >= term.abs() {
            (sum - next) + term
        } else {
            (term - next) + sum
        };
        sum = next;
        absolute_sum += term.abs();
    }
    let scaled_sum = sum + compensation;
    if scaled_sum == 0.0 {
        // Exact pairwise cancellation of the represented logarithmic terms is a true zero. Any
        // other zero at working precision is unresolved and must not silently become a rate.
        let mut positive: Vec<f64> = terms.iter().filter(|term| term.0 > 0.0).map(|term| term.1).collect();
        let mut negative: Vec<f64> = terms.iter().filter(|term| term.0 < 0.0).map(|term| term.1).collect();
        positive.sort_by(f64::total_cmp);
        negative.sort_by(f64::total_cmp);
        if positive.len() == negative.len()
            && positive.iter().zip(&negative).all(|(a, b)| a.to_bits() == b.to_bits())
        {
            return Ok(0.0);
        }
        return Err(format!(
            "Spectral cross rate: cancellation leaves an unresolved zero (scaled absolute sum {absolute_sum:.3e})."
        ));
    }
    let cancellation_ratio = absolute_sum / scaled_sum.abs();
    if !cancellation_ratio.is_finite() || cancellation_ratio > CSE_CANCELLATION_WARNING {
        return Err(format!(
            "Spectral cross rate: unresolved cancellation (sum of scaled absolute terms / result = {cancellation_ratio:.3e}, limit {:e}); the residual was not returned as a physical rate",
            CSE_CANCELLATION_WARNING
        ));
    }
    let log_rate = capture.ln() - denominator.ln() + max_log + scaled_sum.abs().ln();
    if !log_rate.is_finite() {
        return Err("Spectral cross rate: non-finite logarithmic rate.".into());
    }
    let magnitude = log_rate.exp();
    if magnitude == 0.0 {
        return Err(format!(
            "Spectral cross rate: a nonzero rate underflows to zero (log magnitude {log_rate})."
        ));
    }
    if !magnitude.is_finite() {
        return Err(format!("Spectral cross rate: rate overflows (log magnitude {log_rate})."));
    }
    Ok(if scaled_sum < 0.0 { -magnitude } else { magnitude })
}

#[allow(clippy::too_many_arguments)]
fn evaluate_return_diagnostics(
    name: &str,
    capture: f64,
    denominator: f64,
    own_index: usize,
    first_relaxation: usize,
    values: &[f64],
    own_p: &[f64],
    to_well: &[f64],
    to_bimolecular: &[f64],
    not_evaluated_reason: Option<&str>,
    warnings: &mut Vec<String>,
) -> Result<ReturnDiagnostics, String> {
    if own_index >= to_bimolecular.len() {
        return Err(format!("Return diagnostics for '{name}': invalid own-channel index."));
    }
    let prompt_closure = to_bimolecular[own_index];
    let prompt_net: f64 = to_well.iter().sum::<f64>()
        + to_bimolecular
            .iter()
            .enumerate()
            .filter(|(nu, _)| *nu != own_index)
            .map(|(_, rate)| rate)
            .sum::<f64>();
    let capture_residual = capture - prompt_net - prompt_closure;
    let closure_scale: f64 = capture.abs()
        + to_well.iter().map(|x| x.abs()).sum::<f64>()
        + to_bimolecular
            .iter()
            .enumerate()
            .filter(|(nu, _)| *nu != own_index)
            .map(|(_, rate)| rate.abs())
            .sum::<f64>();
    let closure_cancellation_ratio = if prompt_closure == 0.0 {
        if closure_scale == 0.0 { 0.0 } else { f64::INFINITY }
    } else {
        closure_scale / prompt_closure.abs()
    };
    if !prompt_net.is_finite() || !capture_residual.is_finite() || closure_scale.is_finite() == false {
        return Err(format!("Return diagnostics for '{name}': non-finite closure arithmetic."));
    }
    if let Some(reason) = not_evaluated_reason {
        warnings.push(format!(
            "CSE return diagnostics for '{name}' are NotEvaluated: {reason}. The own-row value remains a closure assignment, not an independently validated return rate."
        ));
        return Ok(ReturnDiagnostics {
            status: CseDiagnosticStatus::NotEvaluated,
            prompt_spectral_cm3_s: f64::NAN,
            prompt_closure_cm3_s: prompt_closure,
            prompt_absolute_deviation_cm3_s: f64::NAN,
            prompt_relative_deviation: f64::NAN,
            eventual_spectral_cm3_s: f64::NAN,
            prompt_net_cm3_s: prompt_net,
            eventual_net_spectral_cm3_s: f64::NAN,
            capture_balance_residual_cm3_s: capture_residual,
            closure_cancellation_ratio,
        });
    }

    let prompt_spectral = spectral_return_sum(
        capture,
        denominator,
        own_p,
        values,
        first_relaxation..values.len(),
    )?;
    let eventual_spectral =
        spectral_return_sum(capture, denominator, own_p, values, 0..values.len())?;
    let eventual_net = capture - eventual_spectral;
    let absolute_deviation = (prompt_spectral - prompt_closure).abs();
    let deviation_scale = prompt_spectral.abs().max(prompt_closure.abs());
    let relative_deviation = if deviation_scale > 0.0 {
        absolute_deviation / deviation_scale
    } else {
        0.0
    };
    if !eventual_net.is_finite()
        || !absolute_deviation.is_finite()
        || !relative_deviation.is_finite()
    {
        return Err(format!("Return diagnostics for '{name}': non-finite spectral comparison."));
    }

    let tolerance = CSE_RETURN_ABSOLUTE_TOLERANCE_OF_CAPTURE * capture
        + CSE_RETURN_RELATIVE_TOLERANCE * deviation_scale;
    let mut invalid = Vec::new();
    if absolute_deviation > tolerance {
        invalid.push(format!(
            "independent prompt return {prompt_spectral:.9e} cm3 s-1 differs from the closure value {prompt_closure:.9e} cm3 s-1 by {absolute_deviation:.3e} cm3 s-1 (relative {relative_deviation:.3e}, allowed {tolerance:.3e})"
        ));
    }
    let net_tolerance = (CSE_RETURN_ABSOLUTE_TOLERANCE_OF_CAPTURE + CSE_RETURN_RELATIVE_TOLERANCE) * capture;
    if prompt_net <= net_tolerance {
        let resolution = if prompt_net < -net_tolerance {
            "a significant negative sign"
        } else if prompt_net < 0.0 {
            "an unresolved negative sign at the capture-scaled tolerance"
        } else {
            "an unresolved positive magnitude at the capture-scaled tolerance"
        };
        invalid.push(format!(
            "the net prompt reaction is not resolved as positive ({prompt_net:.9e} cm3 s-1, tolerance {net_tolerance:.3e}): {resolution}; it was not clamped"
        ));
    }
    if eventual_net <= net_tolerance {
        let resolution = if eventual_net < -net_tolerance {
            "a significant negative sign"
        } else if eventual_net < 0.0 {
            "an unresolved negative sign at the capture-scaled tolerance"
        } else {
            "an unresolved positive magnitude at the capture-scaled tolerance"
        };
        invalid.push(format!(
            "capture minus the complete-spectrum eventual return is not resolved as positive ({eventual_net:.9e} cm3 s-1, tolerance {net_tolerance:.3e}): {resolution}; it was not clamped"
        ));
    }
    if capture_residual.abs() > net_tolerance {
        invalid.push(format!(
            "the capture-balance residual is {capture_residual:.3e} cm3 s-1, above {net_tolerance:.3e}"
        ));
    }
    if closure_cancellation_ratio > 1.0e12 {
        invalid.push(format!(
            "the own-row closure has cancellation ratio {closure_cancellation_ratio:.3e}"
        ));
    }
    for (index, &rate) in to_well.iter().chain(to_bimolecular.iter()).enumerate() {
        if rate < 0.0 {
            let message = format!("stored rate at flat index {index} is negative ({rate:.9e} cm3 s-1)");
            if rate < -CSE_RETURN_ABSOLUTE_TOLERANCE_OF_CAPTURE * capture {
                invalid.push(message);
            } else {
                warnings.push(format!(
                    "CSE return diagnostics for '{name}': {message}; its sign is unresolved at the capture-scaled tolerance and was not clamped."
                ));
            }
        }
    }
    let status = if invalid.is_empty() {
        CseDiagnosticStatus::Accepted
    } else {
        for reason in &invalid {
            warnings.push(format!(
                "CSE return diagnostics for '{name}' are InvalidRegime: {reason}. The computed row is not endorsed as a physical rate coefficient; use a better-resolved calculation or direct time integration."
            ));
        }
        CseDiagnosticStatus::InvalidRegime
    };
    Ok(ReturnDiagnostics {
        status,
        prompt_spectral_cm3_s: prompt_spectral,
        prompt_closure_cm3_s: prompt_closure,
        prompt_absolute_deviation_cm3_s: absolute_deviation,
        prompt_relative_deviation: relative_deviation,
        eventual_spectral_cm3_s: eventual_spectral,
        prompt_net_cm3_s: prompt_net,
        eventual_net_spectral_cm3_s: eventual_net,
        capture_balance_residual_cm3_s: capture_residual,
        closure_cancellation_ratio,
    })
}

/// Numerical resolution of the full spectrum and of the chemical projection used by CSE.
#[derive(Debug, Clone)]
pub struct CseNumericalDiagnostics {
    pub status: CseDiagnosticStatus,
    /// Condition and left/right residuals of the chemical projection inverse; None with no kinetic species.
    pub projection_inverse: Option<DenseInverseDiagnostics>,
    /// Maximum absolute component of `S u_l - Lambda_l u_l` over every denominator mode.
    pub max_eigen_residual_inf: f64,
    /// Maximum residual divided by `(||S||_inf + |Lambda_l|) ||u_l||_inf`.
    pub max_eigen_relative_residual: f64,
    /// Maximum of `|u_l.u_l - 1|` and `|u_l.u_m|` for `l != m`.
    pub max_orthogonality_deviation: f64,
    /// Modes within a factor 100 of the eigenvalue precision floor.
    pub unresolved_denominator_modes: Vec<usize>,
    /// Largest sum-of-absolute-terms/result ratio in the chemical rate matrices.
    pub max_cancellation_ratio: f64,
}

pub const CSE_EIGEN_RESIDUAL_TOLERANCE: f64 = 1.0e-8;
pub const CSE_ORTHOGONALITY_TOLERANCE: f64 = 1.0e-8;
pub const CSE_INVERSE_RESIDUAL_TOLERANCE: f64 = 1.0e-8;
/// Sign-resolution tolerance for an outgoing well rate, relative to that row's diagonal loss in s^-1.
pub const CSE_WELL_RATE_RELATIVE_TOLERANCE: f64 = 1.0e-10;
pub const CSE_CANCELLATION_WARNING: f64 = 1.0e12;

/// Independent residuals of every returned eigenpair, evaluated with the sparse rows of S.
fn spectrum_diagnostics(
    rows: &[Vec<(usize, f64)>],
    values: &[f64],
    vectors: &[Vec<f64>],
    precision_floor_s_inv: f64,
) -> Result<(f64, f64, f64, Vec<usize>), String> {
    let n = values.len();
    if rows.len() != n || vectors.len() != n || vectors.iter().any(|u| u.len() != n) {
        return Err("CSE spectrum diagnostics: inconsistent matrix/eigenpair dimensions.".into());
    }
    if values.iter().any(|value| !value.is_finite())
        || vectors.iter().flatten().any(|value| !value.is_finite())
        || rows.iter().flatten().any(|&(column, value)| column >= n || !value.is_finite())
    {
        return Err("CSE spectrum diagnostics: non-finite matrix/eigenpair data or invalid column.".into());
    }
    let norm_s = rows
        .iter()
        .map(|row| row.iter().map(|(_, value)| value.abs()).sum::<f64>())
        .fold(0.0_f64, f64::max);
    let mut max_residual: f64 = 0.0;
    let mut max_relative: f64 = 0.0;
    for (l, u) in vectors.iter().enumerate() {
        let lambda = values[l];
        let norm_u = u.iter().fold(0.0_f64, |norm, x| norm.max(x.abs()));
        for (i, row) in rows.iter().enumerate() {
            let su: f64 = row.iter().map(|&(j, value)| value * u[j]).sum();
            let residual = (su - lambda * u[i]).abs();
            if !residual.is_finite() {
                return Err(format!("CSE spectrum diagnostics: non-finite residual at mode {l}, row {i}."));
            }
            max_residual = max_residual.max(residual);
            let scale = (norm_s + lambda.abs()) * norm_u;
            let relative = if scale > 0.0 { residual / scale } else { residual };
            max_relative = max_relative.max(relative);
        }
    }
    let mut max_orthogonality: f64 = 0.0;
    for l in 0..n {
        for m in 0..=l {
            let dot: f64 = vectors[l].iter().zip(&vectors[m]).map(|(a, b)| a * b).sum();
            if !dot.is_finite() {
                return Err(format!("CSE spectrum diagnostics: non-finite eigenvector dot product {l},{m}."));
            }
            let deviation = if l == m { (dot - 1.0).abs() } else { dot.abs() };
            max_orthogonality = max_orthogonality.max(deviation);
        }
    }
    let unresolved = values
        .iter()
        .enumerate()
        .filter(|(_, value)| **value < 100.0 * precision_floor_s_inv)
        .map(|(l, _)| l)
        .collect();
    if !max_relative.is_finite() || !max_orthogonality.is_finite() {
        return Err("CSE spectrum diagnostics: non-finite relative residual or orthogonality.".into());
    }
    Ok((max_residual, max_relative, max_orthogonality, unresolved))
}

fn cancellation_ratio(terms: impl IntoIterator<Item = f64>, result: f64) -> f64 {
    let sum_abs: f64 = terms.into_iter().map(|term| term.abs()).sum();
    if !sum_abs.is_finite() || !result.is_finite() {
        return f64::INFINITY;
    }
    if sum_abs == 0.0 {
        0.0
    } else if result == 0.0 {
        f64::INFINITY
    } else {
        sum_abs / result.abs()
    }
}

/// Phenomenological rate coefficients of a network at one temperature and pressure.
#[derive(Debug, Clone)]
pub struct PhenomenologicalRates {
    /// The kinetic species: the wells, or, where wells are merged (G13 Sec. IV), the merged species, named by
    /// their wells joined with "+". All rate coefficients below refer to these species.
    pub wells: Vec<String>,
    /// The wells of every species (one well each without merging).
    pub well_groups: Vec<Vec<String>>,
    /// Wells in equilibrium with the bimolecular species (MESS's "bimolecular group"): no rate coefficients.
    pub bimolecular_group: Vec<String>,
    /// Number of chemical eigenvalues minus the projection of the species on the chemical subspace (0 without
    /// merging).
    pub partition_projection_error: f64,
    /// Bimolecular channels: product names (the reactant included when a channel leads to it), then the
    /// escape sinks "escape(W)" of the wells with a pseudo-first-order sink.
    pub bimolecular: Vec<String>,
    /// Q_i of the species (relative, common absolute energy scale); the sum over its wells (G13 eq. 32).
    pub partition_functions: Vec<f64>,
    /// The chemical eigenvalues (s-1), ascending: one per species.
    pub chemical_eigenvalues_s_inv: Vec<f64>,
    /// The lowest eigenvalue that is not chemical (s-1); NaN if there is none. Without merging this is
    /// Lambda_(N+1), the lowest relaxation eigenvalue.
    pub relaxation_eigenvalue_s_inv: f64,
    /// 1 - sum_i M_(i,lambda)^2 of every chemical eigenvector.
    pub relaxational_projection: Vec<f64>,
    /// [i][j] = k_(i->j) (s-1); the diagonal is the total loss k_i.
    pub well_to_well_s_inv: Vec<Vec<f64>>,
    /// [i][nu] = k_(i->nu) (s-1).
    pub well_to_bimolecular_s_inv: Vec<Vec<f64>>,
    pub reactant: Option<ReactantRates>,
    /// The rows of the bimolecular products given with a capture rate coefficient, in the order given.
    pub products: Vec<ReactantRates>,
    /// Projections of the prepared distributions given to `phenomenological_rate_coefficients_with_sources`.
    pub source_projections: Vec<SourceProjection>,
    /// The wells of the network, in its order: the rows of `kappa`.
    pub network_wells: Vec<String>,
    /// [w][nu] = kappa_(w,nu) of every well (not merged) and bimolecular channel (G13 eqs. 33-34): close to 1 if the well
    /// is in equilibrium with the bimolecular species nu, close to 0 otherwise; the sum runs over the eigenstates that
    /// are not chemical.
    pub kappa: Vec<Vec<f64>>,
    /// max_w |(1/sqrt(Q_w)) sum_(all lambda) M_(w,lambda) sum_nu p_lambda^(nu) / Lambda_lambda - 1|: the sum rule of eq. 34
    /// extended over every eigenstate and loss channel (the collisions conserve the Boltzmann distribution, so
    /// G f0 = -sum_nu K_nu f0).
    pub kappa_sum_rule_max_deviation: f64,
    /// eps max S_ii (s-1): absolute rounding error of the eigenvalues.
    pub precision_floor_s_inv: f64,
    /// max_i |k_i - sum_j k_(i->j) - sum_nu k_(i->nu)| / k_i (eq. 29).
    pub loss_balance_max_deviation: f64,
    /// max over well pairs of |k_(i->j) Q_i - k_(j->i) Q_j| / max(k_(i->j) Q_i, k_(j->i) Q_j).
    pub detailed_balance_max_deviation: f64,
    pub numerical_diagnostics: CseNumericalDiagnostics,
    pub warnings: Vec<String>,
}

/// Phenomenological rate coefficients from the chemically significant eigenpairs of the operator `op`
/// (assembled without absorbing barrier). `reactant`: name of the bimolecular channel that is the reactant
/// and its capture rate coefficient k^(c) (cm3 s-1); `products`: the same for bimolecular products whose rows
/// (k_(P->i), k_(P->nu)) are wanted, with the capture rate coefficient of the reverse association (1/Q_P =
/// k^(c)/sum k_(->P) f0, eq. 23). `solver`: a full decomposition (all eigenpairs).
/// `merging`: when fewer eigenvalues than wells are chemical, the wells are merged into species (G13 Sec. IV,
/// with the criteria of MESS; `CseMerging`).
pub fn phenomenological_rate_coefficients(
    network: &ChemicalActivationNetwork,
    op: &ChemicalActivationOperator,
    reactant: Option<(&str, f64)>,
    products: &[(&str, f64)],
    solver: EigenSolver,
    merging: &CseMerging,
) -> Result<PhenomenologicalRates, String> {
    phenomenological_rate_coefficients_with_sources(network, op, reactant, products, &[], solver, merging)
}

/// `phenomenological_rate_coefficients`, and the projection of prepared distributions (`sources`: name and F on the
/// states of `op`, e.g. from `project_source`) onto the species and the prompt products (`SourceProjection`).
pub fn phenomenological_rate_coefficients_with_sources(
    network: &ChemicalActivationNetwork,
    op: &ChemicalActivationOperator,
    reactant: Option<(&str, f64)>,
    products: &[(&str, f64)],
    sources: &[(&str, Vec<f64>)],
    solver: EigenSolver,
    merging: &CseMerging,
) -> Result<PhenomenologicalRates, String> {
    network.validate_exit_reachability()?;
    if !(merging.chemical_eigenvalue_max > 0.0 && merging.chemical_eigenvalue_max < 1.0) {
        return Err(format!(
            "CSE analysis: ChemicalEigenvalueMax = {} is outside 0 < value < 1. MESS's direct method reads a value \
             above 1 as the threshold Lambda_(N+1)/Lambda >= value; for that use ChemicalSubspaceCriterion \
             EigenvalueRatio with 1/value.",
            merging.chemical_eigenvalue_max
        ));
    }
    let symmetrized = symmetrize(op)?;
    require_symmetry(symmetrized.max_relative_asymmetry)?;
    let (values, vectors) = full_decomposition(&symmetrized.dense(), solver)?;
    let n_wells = network.wells.len();
    let n_states = op.dimension();
    if n_states <= n_wells {
        return Err("CSE analysis: fewer states than wells.".into());
    }
    for (l, &value) in values.iter().enumerate() {
        if !value.is_finite() || value <= 0.0 {
            return Err(format!(
                "CSE analysis: eigenvalue {l} = {value:e} s-1 is not positive; the CSE rate formulas require positive, non-null denominators."
            ));
        }
    }
    let d = &symmetrized.d;
    // Q_i and the states of every well.
    let mut q = vec![0.0; n_wells];
    for (k, &(w, _)) in op.states.iter().enumerate() {
        q[w] += d[k] * d[k];
    }
    if let Some(w) = q.iter().position(|x| !x.is_finite() || *x <= 0.0) {
        return Err(format!("CSE analysis: well '{}' has no states.", network.wells[w].name));
    }

    // Bimolecular channels and the rate of every state into each of them.
    let mut bimolecular: Vec<String> = Vec::new();
    for well in &network.wells {
        for channel in &well.channels {
            if let ChannelDestination::Products { name } = &channel.destination {
                if !bimolecular.contains(name) {
                    bimolecular.push(name.clone());
                }
            }
        }
    }
    for well in &network.wells {
        if well.bimolecular_sink_s_inv > 0.0 {
            bimolecular.push(format!("escape({})", well.name));
        }
    }
    let mut k_into = vec![vec![0.0; n_states]; bimolecular.len()];
    for (k, &(w, _)) in op.states.iter().enumerate() {
        let well = &network.wells[w];
        for (c, channel) in well.channels.iter().enumerate() {
            if let ChannelDestination::Products { name } = &channel.destination {
                let nu = bimolecular.iter().position(|b| b == name).unwrap();
                // A low-energy reservoir reacts with the Boltzmann average over its grains.
                k_into[nu][k] += op.state_rate(k, &op.channel_rates_s_inv[w][c]);
            }
        }
        if well.bimolecular_sink_s_inv > 0.0 {
            let nu = bimolecular.iter().position(|b| *b == format!("escape({})", well.name)).unwrap();
            k_into[nu][k] += well.bimolecular_sink_s_inv;
        }
    }

    // M (G13 eq. 25) of the wells over all eigenstates (kappa, eq. 34, needs the relaxational ones), and over the
    // N lowest.
    let n_wells_all = n_wells;
    let mut m_all = vec![vec![0.0; vectors.len()]; n_wells_all];
    for (lambda, u) in vectors.iter().enumerate() {
        for (k, &(w, _)) in op.states.iter().enumerate() {
            m_all[w][lambda] += d[k] * u[k];
        }
    }
    for (w, row) in m_all.iter_mut().enumerate() {
        row.iter_mut().for_each(|x| *x /= q[w].sqrt());
    }
    let m_wells: Vec<Vec<f64>> = m_all.iter().map(|row| row[..n_wells_all].to_vec()).collect();

    // Chemical eigenvalues and the species (G13 Sec. IV; MESS direct method and threshold_well_partition).
    // 1 - F_ne of the N lowest eigenvectors (MESS: relaxation_projection[l] = 1 - |eigen_pop row l|^2)
    let projections: Vec<f64> =
        (0..n_wells_all).map(|l| 1.0 - (0..n_wells_all).map(|w| m_wells[w][l] * m_wells[w][l]).sum::<f64>()).collect();
    let chem_size = match merging.criterion {
        ChemicalSubspaceCriterion::RelaxationProjection => chemical_projection_count(&projections, merging.chemical_eigenvalue_max)?,
        ChemicalSubspaceCriterion::EigenvalueRatio => {
            chemical_eigenvalue_count(&values, n_wells_all, merging.chemical_eigenvalue_max)?
        }
    };
    let partition = if chem_size == n_wells_all {
        WellPartition { groups: (0..n_wells_all).map(|w| vec![w]).collect(), bimolecular_group: Vec::new(), projection_error: 0.0 }
    } else if chem_size == 0 {
        WellPartition { groups: Vec::new(), bimolecular_group: (0..n_wells_all).collect(), projection_error: 0.0 }
    } else {
        let pop_chem: Vec<Vec<f64>> = m_wells.iter().map(|row| row[..chem_size].to_vec()).collect();
        partition_wells(&pop_chem, &q, chem_size, merging.well_projection_threshold)?
    };
    let groups = &partition.groups;
    let n = groups.len();
    // Q of the species (eq. 32) and M of the species: the basis vector |g> = sum_(w in g) sqrt(Q_w/Q_g) |w>
    // (eq. 31), so M_(g,lambda) = sum_(w in g) sqrt(Q_w/Q_g) M_(w,lambda).
    let q_species: Vec<f64> = groups.iter().map(|g| g.iter().map(|&w| q[w]).sum()).collect();
    let m: Vec<Vec<f64>> = groups
        .iter()
        .zip(&q_species)
        .map(|(g, &qg)| (0..n).map(|l| g.iter().map(|&w| (q[w] / qg).sqrt() * m_wells[w][l]).sum()).collect())
        .collect();
    let q_wells = q;
    let q = q_species;

    // Its inverse and K = M Lambda M^-1.
    let (m_inv, projection_inverse) = if n > 0 {
        let (inverse, diagnostics) = invert_dense_with_diagnostics(&m)
            .map_err(|e| format!("CSE analysis: the projection matrix M is singular ({e})."))?;
        (inverse, Some(diagnostics))
    } else {
        (Vec::new(), None)
    };
    let k_matrix: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| (0..n).map(|l| m[i][l] * values[l] * m_inv[l][j]).sum()).collect())
        .collect();
    let mut max_cancellation_ratio: f64 = 0.0;
    for i in 0..n {
        for j in 0..n {
            let ratio = cancellation_ratio(
                (0..n).map(|l| m[i][l] * values[l] * m_inv[l][j]),
                k_matrix[i][j],
            );
            max_cancellation_ratio = max_cancellation_ratio.max(ratio);
        }
    }
    // well_to_well[i][j] = k_(i->j) = -sqrt(Q_j/Q_i) K_(j,i); diagonal k_i = K_(i,i) (eqs. 27, 29).
    let well_to_well: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| if i == j { k_matrix[i][i] } else { -(q[j] / q[i]).sqrt() * k_matrix[j][i] }).collect())
        .collect();

    // p_lambda^(nu) for all eigenstates (eq. 15).
    let p: Vec<Vec<f64>> = k_into
        .iter()
        .map(|k_nu| vectors.iter().map(|u| (0..n_states).map(|k| d[k] * u[k] * k_nu[k]).sum()).collect())
        .collect();
    // kappa_(w,nu) (eq. 34) over the eigenstates that are not chemical, and its sum rule over all eigenstates.
    let kappa_sum = |w: usize, nu: usize, modes: std::ops::Range<usize>| -> f64 {
        modes.map(|l| m_all[w][l] * p[nu][l] / values[l]).sum::<f64>() / q_wells[w].sqrt()
    };
    let kappa: Vec<Vec<f64>> =
        (0..n_wells_all).map(|w| (0..bimolecular.len()).map(|nu| kappa_sum(w, nu, n..values.len())).collect()).collect();
    let mut kappa_sum_rule_max_deviation = 0.0_f64;
    for w in 0..n_wells_all {
        let mut sum = 0.0;
        for nu in 0..bimolecular.len() {
            let value = kappa_sum(w, nu, 0..values.len());
            if !value.is_finite() {
                return Err(format!("CSE analysis: non-finite kappa sum for well {w}, channel {nu}."));
            }
            sum += value;
        }
        let deviation = (sum - 1.0).abs();
        if !deviation.is_finite() {
            return Err(format!("CSE analysis: non-finite kappa sum rule for well {w}."));
        }
        kappa_sum_rule_max_deviation = kappa_sum_rule_max_deviation.max(deviation);
    }

    // k_(i->nu) (eq. 30).
    let well_to_bimolecular: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..bimolecular.len()).map(|nu| (0..n).map(|l| m_inv[l][i] * p[nu][l]).sum::<f64>() / q[i].sqrt()).collect())
        .collect();
    if well_to_well.iter().flatten().chain(well_to_bimolecular.iter().flatten()).any(|&x| !x.is_finite()) {
        return Err("CSE analysis: non-finite phenomenological well rate.".into());
    }
    for i in 0..n {
        for nu in 0..bimolecular.len() {
            let ratio = cancellation_ratio(
                (0..n).map(|l| m_inv[l][i] * p[nu][l] / q[i].sqrt()),
                well_to_bimolecular[i][nu],
            );
            max_cancellation_ratio = max_cancellation_ratio.max(ratio);
        }
    }

    // Diagnostics. Negative physical rates are flagged separately from numerical failure: zero and
    // non-finite denominators are errors, while the invalid-regime policy for negative rates remains explicit.
    let mut warnings = Vec::new();
    let mut loss_balance_max_deviation = 0.0_f64;
    for i in 0..n {
        let diagonal = well_to_well[i][i];
        if !diagonal.is_finite() || diagonal == 0.0 {
            return Err(format!("CSE analysis: well {i} has a zero or non-finite loss rate ({diagonal})."));
        }
        if diagonal < 0.0 {
            warnings.push(format!(
                "CSE analysis produced a negative loss rate for well {i} ({diagonal:e} s-1): the result is outside \
                 the physical CSE regime and must not be interpreted as a usable rate coefficient."
            ));
        }
        let out: f64 = (0..n).filter(|&j| j != i).map(|j| well_to_well[i][j]).sum::<f64>()
            + well_to_bimolecular[i].iter().sum::<f64>();
        let deviation = (diagonal - out).abs() / diagonal.abs();
        if !deviation.is_finite() {
            return Err(format!("CSE analysis: non-finite loss balance for well {i}."));
        }
        loss_balance_max_deviation = loss_balance_max_deviation.max(deviation);
    }
    let mut detailed_balance_max_deviation: f64 = 0.0;
    for i in 0..n {
        for j in i + 1..n {
            let (a, b) = (well_to_well[i][j] * q[i], well_to_well[j][i] * q[j]);
            let scale = a.abs().max(b.abs());
            if scale > 0.0 {
                let deviation = (a - b).abs() / scale;
                if !deviation.is_finite() {
                    return Err(format!("CSE analysis: non-finite detailed-balance deviation for wells {i}, {j}."));
                }
                detailed_balance_max_deviation = detailed_balance_max_deviation.max(deviation);
            }
        }
    }
    // Projection of every chemical eigenvector on the relaxational subspace (outside the thermal well vectors).
    let relaxational_projection: Vec<f64> =
        (0..n).map(|l| 1.0 - (0..n_wells_all).map(|w| m_wells[w][l] * m_wells[w][l]).sum::<f64>()).collect();
    let relaxation_eigenvalue = values.get(n).copied().unwrap_or(f64::NAN);
    let precision_floor = f64::EPSILON * symmetrized.band_matrix().max_abs_diagonal();
    let well_names: Vec<String> = network.wells.iter().map(|w| w.name.clone()).collect();
    let species_names: Vec<String> =
        groups.iter().map(|g| g.iter().map(|&w| well_names[w].clone()).collect::<Vec<_>>().join("+")).collect();
    if n < n_wells_all {
        let eigenvalues: Vec<String> = values[..n_wells_all].iter().map(|v| format!("{v:.4e}")).collect();
        let free: Vec<String> = partition.bimolecular_group.iter().map(|&w| well_names[w].clone()).collect();
        let criterion = match merging.criterion {
            ChemicalSubspaceCriterion::RelaxationProjection => format!(
                "only {n} of the {n_wells_all} lowest eigenvectors (eigenvalues {} s-1) have a relaxational projection \
                 1 - F_ne ({}) of at most ChemicalEigenvalueMax = {} (relaxation projection threshold of the MESS direct \
                 method)",
                eigenvalues.join(", "),
                projections.iter().map(|p| format!("{p:.4}")).collect::<Vec<_>>().join(", "),
                merging.chemical_eigenvalue_max
            ),
            ChemicalSubspaceCriterion::EigenvalueRatio => format!(
                "only {n} of the {n_wells_all} lowest eigenvalues ({}) s-1 are at most ChemicalEigenvalueMax = {} x the \
                 lowest relaxation eigenvalue {:.4e} s-1",
                eigenvalues.join(", "),
                merging.chemical_eigenvalue_max,
                values[n_wells_all]
            ),
        };
        warnings.push(format!(
            "species merged (Georgievskii et al. 2013, Sec. IV; MESS partition): {criterion}, so the wells are not all \
             kinetically distinct. Species: {}{}. Partition projection error {:.3e}. Rate coefficients are given for \
             the merged species only; their wells cannot be distinguished at this condition.",
            if species_names.is_empty() { "none".to_string() } else { species_names.join(", ") },
            if free.is_empty() {
                String::new()
            } else {
                format!("; in equilibrium with the bimolecular species (no rate coefficients): {}", free.join(", "))
            },
            partition.projection_error
        ));
    }
    if n > 0 {
        let separation = values[n - 1] / relaxation_eigenvalue;
        if separation > CSE_SEPARATION_WARNING {
            warnings.push(format!(
                "the largest chemical eigenvalue {:e} s-1 is {separation:.3} of the lowest relaxation eigenvalue {relaxation_eigenvalue:e} \
                 s-1: the chemical eigenstates are not well separated (the method requires |lambda_N| << |lambda_(N+1)|, \
                 Miller, Klippenstein 2006). Species are merged only above ChemicalEigenvalueMax = {} (Georgievskii et \
                 al. 2013, Sec. IV).",
                values[n - 1],
                merging.chemical_eigenvalue_max
            ));
        }
    }
    for (l, &value) in values.iter().take(n).enumerate() {
        if value < 100.0 * precision_floor {
            warnings.push(format!(
                "chemical eigenvalue {l} = {value:e} s-1 is within a factor 100 of the double-precision floor \
                 eps*max(S_ii) = {precision_floor:e} s-1: the rate coefficients of this mode are not resolved."
            ));
        }
    }

    let (max_eigen_residual_inf, max_eigen_relative_residual, max_orthogonality_deviation, unresolved_denominator_modes) =
        spectrum_diagnostics(&symmetrized.rows, &values, &vectors, precision_floor)?;
    for &l in unresolved_denominator_modes.iter().filter(|&&l| l >= n) {
        warnings.push(format!(
            "denominator eigenvalue {l} = {:e} s-1 is within a factor 100 of the double-precision floor {:e} s-1; every formula using this mode is unresolved.",
            values[l], precision_floor
        ));
    }
    let mut numerical_invalid = Vec::new();
    if n > 0 && values[n - 1] / relaxation_eigenvalue > CSE_SEPARATION_WARNING {
        numerical_invalid.push(format!(
            "chemical/relaxation separation is {:.3e}, above {:e}",
            values[n - 1] / relaxation_eigenvalue,
            CSE_SEPARATION_WARNING
        ));
    }
    if loss_balance_max_deviation > 1.0e-8 {
        numerical_invalid.push(format!("loss-balance deviation is {loss_balance_max_deviation:.3e}"));
    }
    if detailed_balance_max_deviation > 1.0e-8 {
        numerical_invalid.push(format!("detailed-balance deviation is {detailed_balance_max_deviation:.3e}"));
    }
    if kappa_sum_rule_max_deviation > 1.0e-8 {
        numerical_invalid.push(format!("kappa sum-rule deviation is {kappa_sum_rule_max_deviation:.3e}"));
    }
    for i in 0..n {
        let scale = well_to_well[i][i].abs();
        if well_to_well[i][i] < 0.0 {
            numerical_invalid.push(format!("well {i} has a negative diagonal loss"));
        }
        if (0..n).filter(|&j| j != i).any(|j| well_to_well[i][j] < -CSE_WELL_RATE_RELATIVE_TOLERANCE * scale)
            || well_to_bimolecular[i].iter().any(|&rate| rate < -CSE_WELL_RATE_RELATIVE_TOLERANCE * scale)
        {
            numerical_invalid.push(format!("well {i} has a significantly negative outgoing rate"));
        }
    }
    if let Some(diagnostics) = projection_inverse {
        if diagnostics.left_residual_inf > CSE_INVERSE_RESIDUAL_TOLERANCE
            || diagnostics.right_residual_inf > CSE_INVERSE_RESIDUAL_TOLERANCE
        {
            numerical_invalid.push(format!(
                "projection inverse residuals are left {:.3e}, right {:.3e}",
                diagnostics.left_residual_inf, diagnostics.right_residual_inf
            ));
        }
        if diagnostics.roundoff_forward_error_indicator > 1.0e-6 {
            numerical_invalid.push(format!(
                "projection roundoff indicator is {:.3e}",
                diagnostics.roundoff_forward_error_indicator
            ));
        }
    }
    if max_eigen_relative_residual > CSE_EIGEN_RESIDUAL_TOLERANCE {
        numerical_invalid.push(format!("maximum relative eigen residual is {max_eigen_relative_residual:.3e}"));
    }
    if max_orthogonality_deviation > CSE_ORTHOGONALITY_TOLERANCE {
        numerical_invalid.push(format!("maximum orthogonality deviation is {max_orthogonality_deviation:.3e}"));
    }
    if !unresolved_denominator_modes.is_empty() {
        numerical_invalid.push(format!("unresolved denominator modes are {unresolved_denominator_modes:?}"));
    }
    if max_cancellation_ratio > CSE_CANCELLATION_WARNING {
        numerical_invalid.push(format!("maximum cancellation ratio is {max_cancellation_ratio:.3e}"));
    }
    let numerical_status = if n == 0 {
        CseDiagnosticStatus::NotEvaluated
    } else if numerical_invalid.is_empty() {
        CseDiagnosticStatus::Accepted
    } else {
        warnings.push(format!(
            "CSE numerical diagnostics are InvalidRegime: {}. Computed rates are not endorsed without better resolution.",
            numerical_invalid.join("; ")
        ));
        CseDiagnosticStatus::InvalidRegime
    };
    let numerical_diagnostics = CseNumericalDiagnostics {
        status: numerical_status,
        projection_inverse,
        max_eigen_residual_inf,
        max_eigen_relative_residual,
        max_orthogonality_deviation,
        unresolved_denominator_modes,
        max_cancellation_ratio,
    };

    // Rows of a bimolecular species with capture rate coefficient k^(c) (eqs. 28, 21, 22); 1/Q_nu = k^(c)/sum k_(->nu) f0 (eq. 23).
    // Eq. 21 runs over every eigenstate that is not chemical.
    let mut source_rates = |name: &str, capture: f64, role: &str| -> Result<ReactantRates, String> {
        if !capture.is_finite() || capture <= 0.0 {
            return Err(format!("CSE analysis: the {role} '{name}' has an invalid capture rate {capture}."));
        }
        let r = bimolecular
            .iter()
            .position(|b| b == name)
            .ok_or_else(|| format!("CSE analysis: no channel leads to the {role} '{name}'."))?;
        let denominator: f64 = (0..n_states).map(|k| k_into[r][k] * d[k] * d[k]).sum();
        if !denominator.is_finite() || denominator <= 0.0 {
            return Err(format!("CSE analysis: the {role} '{name}' has no finite positive association flux."));
        }
        let to_well: Vec<f64> =
            (0..n).map(|i| capture * q[i].sqrt() * (0..n).map(|l| m[i][l] * p[r][l]).sum::<f64>() / denominator).collect();
        let mut to_bimolecular: Vec<f64> = (0..bimolecular.len())
            .map(|mu| {
                if mu == r {
                    Ok(0.0)
                } else {
                    spectral_cross_sum(capture, denominator, &p[mu], &p[r], &values, n..values.len())
                }
            })
            .collect::<Result<Vec<_>, String>>()?;
        to_bimolecular[r] = capture - to_well.iter().sum::<f64>() - to_bimolecular.iter().sum::<f64>();
        if to_well.iter().chain(&to_bimolecular).any(|&x| !x.is_finite()) {
            return Err(format!("CSE analysis: non-finite rate in the {role} '{name}' row."));
        }
        let not_evaluated_reason = if partition.bimolecular_group.is_empty() {
            None
        } else {
            Some("wells in the bimolecular group leave chemical-mode population unassigned")
        };
        let return_diagnostics = evaluate_return_diagnostics(
            name,
            capture,
            denominator,
            r,
            n,
            &values,
            &p[r],
            &to_well,
            &to_bimolecular,
            not_evaluated_reason,
            &mut warnings,
        )?;
        Ok(ReactantRates {
            name: name.to_string(),
            capture_cm3_s: capture,
            to_well_cm3_s: to_well,
            to_bimolecular_cm3_s: to_bimolecular,
            return_diagnostics,
        })
    };
    let reactant = reactant.map(|(name, capture)| source_rates(name, capture, "reactant")).transpose()?;
    let products = products
        .iter()
        .map(|&(name, capture)| source_rates(name, capture, "bimolecular product"))
        .collect::<Result<Vec<_>, _>>()?;

    // Prepared distributions (pulses) on the CSE description: the amplitudes c_l = <f^l|F> = sum_k u_lk F_k/d_k
    // (eqs. 12-13, in logarithms since d spans many orders of magnitude), the species populations after the relaxation
    // n_g = sqrt(Q_g) sum_(l chem) M_(g,l) c_l (eqs. 24, 37) and the prompt yields sum_(l relax) p_l^(nu) c_l/Lambda_l
    // (eqs. 38, 41).
    let half_log_d = &symmetrized.half_log_d;
    let mut source_projections = Vec::new();
    for (name, on_states) in sources {
        if on_states.len() != n_states {
            return Err(format!("CSE analysis: the source '{name}' has {} states, the operator {n_states}.", on_states.len()));
        }
        if on_states.iter().any(|&x| !x.is_finite() || x < 0.0) {
            return Err(format!("CSE analysis: the source '{name}' must be finite and nonnegative."));
        }
        let c: Vec<f64> = vectors
            .iter()
            .map(|u| {
                (0..n_states)
                    .filter(|&k| on_states[k] != 0.0 && u[k] != 0.0)
                    .map(|k| u[k].signum() * on_states[k].signum() * (u[k].abs().ln() + on_states[k].abs().ln() - half_log_d[k]).exp())
                    .sum()
            })
            .collect();
        if c.iter().any(|&x| !x.is_finite()) {
            return Err(format!("CSE analysis: non-finite expansion of source '{name}'."));
        }
        let species_populations: Vec<f64> = (0..n).map(|g| q[g].sqrt() * (0..n).map(|l| m[g][l] * c[l]).sum::<f64>()).collect();
        let prompt_bimolecular: Vec<f64> =
            (0..bimolecular.len()).map(|nu| (n..values.len()).map(|l| p[nu][l] * c[l] / values[l]).sum()).collect();
        let source_total = on_states.iter().sum::<f64>();
        if !source_total.is_finite()
            || species_populations.iter().chain(&prompt_bimolecular).any(|&x| !x.is_finite())
        {
            return Err(format!("CSE analysis: non-finite projection of source '{name}'."));
        }
        warnings.extend(projection_warnings(
            name,
            &species_populations,
            &prompt_bimolecular,
            source_total,
            !partition.bimolecular_group.is_empty(),
        ));
        source_projections.push(SourceProjection { name: name.to_string(), species_populations, prompt_bimolecular });
    }

    Ok(PhenomenologicalRates {
        wells: species_names,
        well_groups: groups.iter().map(|g| g.iter().map(|&w| well_names[w].clone()).collect()).collect(),
        bimolecular_group: partition.bimolecular_group.iter().map(|&w| well_names[w].clone()).collect(),
        partition_projection_error: partition.projection_error,
        bimolecular,
        partition_functions: q,
        chemical_eigenvalues_s_inv: values[..n].to_vec(),
        relaxation_eigenvalue_s_inv: relaxation_eigenvalue,
        relaxational_projection,
        well_to_well_s_inv: well_to_well,
        well_to_bimolecular_s_inv: well_to_bimolecular,
        reactant,
        products,
        source_projections,
        network_wells: well_names,
        kappa,
        kappa_sum_rule_max_deviation,
        precision_floor_s_inv: precision_floor,
        loss_balance_max_deviation,
        detailed_balance_max_deviation,
        numerical_diagnostics,
        warnings,
    })
}

/// Numerical and physical diagnostics of the absorbing-chain and eventual-return calculation.
#[derive(Debug, Clone, PartialEq)]
pub struct YieldDiagnostics {
    pub status: CseDiagnosticStatus,
    /// Condition and left/right residuals of `(I - Q)^-1`; None when not evaluated.
    pub chain_inverse: Option<crate::numeric::dense_inverse::DenseInverseDiagnostics>,
    /// Maximum relative mismatch between the stored diagonal loss and the outgoing-rate sum.
    pub loss_balance_max_deviation: f64,
    /// Maximum over wells of |sum_nu fate_(i,nu) - 1|.
    pub fate_mass_max_deviation: f64,
    pub minimum_fundamental_entry: f64,
    pub minimum_fate: f64,
    /// Whether every well has a positive-rate directed path to a positive-rate absorption edge.
    /// None when the traversal was not evaluated.
    pub positive_edge_absorption_reachable: Option<bool>,
    pub chain_eventual_return_cm3_s: f64,
    pub spectral_eventual_return_cm3_s: f64,
    pub eventual_return_absolute_deviation_cm3_s: f64,
    pub eventual_return_relative_deviation: f64,
    pub chain_eventual_net_cm3_s: f64,
    pub spectral_eventual_net_cm3_s: f64,
    pub eventual_net_absolute_deviation_cm3_s: f64,
    /// Capture minus chain net and chain return, before normalization.
    pub capture_fate_residual_cm3_s: f64,
}

impl YieldDiagnostics {
    fn not_evaluated() -> Self {
        Self {
            status: CseDiagnosticStatus::NotEvaluated,
            chain_inverse: None,
            loss_balance_max_deviation: f64::NAN,
            fate_mass_max_deviation: f64::NAN,
            minimum_fundamental_entry: f64::NAN,
            minimum_fate: f64::NAN,
            positive_edge_absorption_reachable: None,
            chain_eventual_return_cm3_s: f64::NAN,
            spectral_eventual_return_cm3_s: f64::NAN,
            eventual_return_absolute_deviation_cm3_s: f64::NAN,
            eventual_return_relative_deviation: f64::NAN,
            chain_eventual_net_cm3_s: f64::NAN,
            spectral_eventual_net_cm3_s: f64::NAN,
            eventual_net_absolute_deviation_cm3_s: f64::NAN,
            capture_fate_residual_cm3_s: f64::NAN,
        }
    }

    fn invalid_not_computed(loss_balance_max_deviation: f64) -> Self {
        Self {
            status: CseDiagnosticStatus::InvalidRegime,
            chain_inverse: None,
            loss_balance_max_deviation,
            fate_mass_max_deviation: f64::NAN,
            minimum_fundamental_entry: f64::NAN,
            minimum_fate: f64::NAN,
            positive_edge_absorption_reachable: None,
            chain_eventual_return_cm3_s: f64::NAN,
            spectral_eventual_return_cm3_s: f64::NAN,
            eventual_return_absolute_deviation_cm3_s: f64::NAN,
            eventual_return_relative_deviation: f64::NAN,
            chain_eventual_net_cm3_s: f64::NAN,
            spectral_eventual_net_cm3_s: f64::NAN,
            eventual_net_absolute_deviation_cm3_s: f64::NAN,
            capture_fate_residual_cm3_s: f64::NAN,
        }
    }
}

/// Yields that follow from the phenomenological rate coefficients of the reactant and of the wells.
/// "Net reaction" excludes the return to the reactant: every quantity below is a fraction.
#[derive(Debug, Clone, PartialEq)]
pub struct ReactantYields {
    /// Prompt branching of the net reaction of the reactant over the wells (stabilization) and the
    /// bimolecular channels other than the reactant (direct, chemically activated products):
    /// k_(R->X) / sum_(X != R) k_(R->X). Order: wells, then `bimolecular` without the reactant.
    pub prompt_branching: Vec<f64>,
    /// Thermal fate of a molecule in each well: the probabilities to end in each bimolecular channel
    /// (`bimolecular` order, the reactant included), from the absorbing chain of the well rate coefficients.
    pub well_fates: Vec<Vec<f64>>,
    /// Long-time yields as fractions of the eventual net reaction (no return to the reactant), for the
    /// bimolecular channels other than the reactant: the direct part, the part through the wells, and
    /// their sum. They equal k_x^T J^-1 F of the final steady state, normalized without the reactant.
    pub direct: Vec<f64>,
    pub via_wells: Vec<f64>,
    pub total: Vec<f64>,
    /// Names of the columns of `direct`, `via_wells` and `total` (the bimolecular channels without the reactant).
    pub channels: Vec<String>,
    pub diagnostics: YieldDiagnostics,
    /// Chain-specific warnings. Significant invalid signs are not clamped; tiny unresolved signs are identified.
    pub warnings: Vec<String>,
}

impl ReactantYields {
    /// Invalid physical regime: preserve the diagnostic and its reason, but do not normalize or
    /// endorse branching fractions that the stored rates cannot resolve.
    fn invalid_not_computed(
        channels: Vec<String>,
        loss_balance_max_deviation: f64,
        warnings: Vec<String>,
    ) -> Self {
        Self {
            prompt_branching: Vec::new(),
            well_fates: Vec::new(),
            direct: Vec::new(),
            via_wells: Vec::new(),
            total: Vec::new(),
            channels,
            diagnostics: YieldDiagnostics::invalid_not_computed(loss_balance_max_deviation),
            warnings,
        }
    }
}

/// Yields of the reactant and thermal fates of the wells from the phenomenological rate coefficients.
/// None without a reactant. A free-well/partial-spectrum `NotEvaluated` return gives empty yield arrays
/// and an explicit status rather than applying the no-free-well closure identity.
pub fn reactant_yields(rates: &PhenomenologicalRates) -> Option<Result<ReactantYields, String>> {
    let reactant = rates.reactant.as_ref()?;
    Some((|| {
        let r_index = rates
            .bimolecular
            .iter()
            .position(|b| *b == reactant.name)
            .ok_or_else(|| format!("Reactant yields: '{}' is not a bimolecular channel.", reactant.name))?;
        let others: Vec<usize> = (0..rates.bimolecular.len()).filter(|&nu| nu != r_index).collect();
        let channels: Vec<String> = others.iter().map(|&nu| rates.bimolecular[nu].clone()).collect();
        let n = rates.wells.len();
        if rates.well_to_well_s_inv.len() != n
            || rates.well_to_well_s_inv.iter().any(|row| row.len() != n)
            || rates.well_to_bimolecular_s_inv.len() != n
            || rates.well_to_bimolecular_s_inv.iter().any(|row| row.len() != rates.bimolecular.len())
            || reactant.to_well_cm3_s.len() != n
            || reactant.to_bimolecular_cm3_s.len() != rates.bimolecular.len()
        {
            return Err("Reactant yields: inconsistent rate-table dimensions.".into());
        }
        // Numerical failures take precedence over an early InvalidRegime/NotEvaluated return:
        // no non-finite input may be hidden by an unavailable chain or spectral diagnostic.
        if rates
            .well_to_well_s_inv
            .iter()
            .flatten()
            .chain(rates.well_to_bimolecular_s_inv.iter().flatten())
            .chain(reactant.to_well_cm3_s.iter())
            .chain(reactant.to_bimolecular_cm3_s.iter())
            .any(|&rate| !rate.is_finite())
        {
            return Err("Reactant yields: a stored rate is not finite.".into());
        }
        let capture = reactant.capture_cm3_s;
        if !capture.is_finite() || capture <= 0.0 {
            return Err(format!("Reactant yields: invalid capture coefficient {capture}."));
        }
        if n == 0 || reactant.return_diagnostics.status == CseDiagnosticStatus::NotEvaluated {
            return Ok(ReactantYields {
                prompt_branching: Vec::new(),
                well_fates: Vec::new(),
                direct: Vec::new(),
                via_wells: Vec::new(),
                total: Vec::new(),
                channels,
                diagnostics: YieldDiagnostics::not_evaluated(),
                warnings: vec![
                    "Reactant yields are NotEvaluated: no closed kinetic chain is available (free wells or unassigned chemical-mode population).".into(),
                ],
            });
        }

        // A nonpositive stored diagonal is an invalid physical regime, not a license to change
        // its sign or substitute a loss recomputed from the same outgoing rates. Keep the raw CSE
        // rates available, but leave all normalized yield arrays empty and mark them InvalidRegime.
        for i in 0..n {
            let diagonal = rates.well_to_well_s_inv[i][i];
            if !diagonal.is_finite() {
                return Err(format!("Reactant yields: well {i} has a non-finite stored diagonal loss ({diagonal})."));
            }
            if diagonal <= 0.0 {
                let mut warnings = vec![format!(
                    "Reactant yields are InvalidRegime: well {i} has a nonpositive stored diagonal loss ({diagonal:.9e} s-1); no absorbing-chain yields were computed, normalized, or clamped."
                )];
                if reactant.return_diagnostics.status == CseDiagnosticStatus::InvalidRegime {
                    warnings.push("Reactant yields are InvalidRegime: the independent reactant-return diagnostic is also InvalidRegime.".into());
                }
                return Ok(ReactantYields::invalid_not_computed(
                    channels,
                    rates.loss_balance_max_deviation,
                    warnings,
                ));
            }
        }
        let net_tolerance = (CSE_RETURN_ABSOLUTE_TOLERANCE_OF_CAPTURE + CSE_RETURN_RELATIVE_TOLERANCE) * capture;
        let mut warnings = Vec::new();
        let mut invalid = Vec::new();
        if reactant.return_diagnostics.status == CseDiagnosticStatus::InvalidRegime {
            invalid.push("the independent reactant-return diagnostic is already InvalidRegime".to_string());
        }

        // Prompt branching of the net reaction. Negative entries are retained: significant ones
        // invalidate the regime, while tiny ones are reported as unresolved signs.
        let mut prompt_branching = reactant.to_well_cm3_s.clone();
        prompt_branching.extend(others.iter().map(|&nu| reactant.to_bimolecular_cm3_s[nu]));
        if let Some((index, &value)) = prompt_branching.iter().enumerate().find(|(_, x)| !x.is_finite()) {
            return Err(format!("Reactant yields: prompt rate at index {index} is not finite (value {value})."));
        }
        for (index, &rate) in prompt_branching.iter().enumerate() {
            if rate < -net_tolerance {
                invalid.push(format!("prompt rate {index} has a significant negative sign ({rate:.9e})"));
            } else if rate < 0.0 {
                warnings.push(format!(
                    "Reactant yields: prompt rate {index} is negative ({rate:.9e}) but unresolved at the capture-scaled tolerance; it was not clamped."
                ));
            }
        }
        let prompt_net: f64 = prompt_branching.iter().sum();
        if !prompt_net.is_finite() {
            return Err(format!("Reactant yields: non-finite net prompt reaction ({prompt_net})."));
        }
        if prompt_net <= net_tolerance {
            let resolution = if prompt_net < -net_tolerance {
                "significant negative"
            } else if prompt_net < 0.0 {
                "unresolved negative"
            } else {
                "unresolved positive"
            };
            invalid.push(format!(
                "the net prompt reaction must be positive and above the capture-scaled resolution, got {prompt_net:.9e} cm3 s-1 ({resolution}, tolerance {net_tolerance:.3e})"
            ));
            for reason in &invalid {
                warnings.push(format!("Reactant yields are InvalidRegime: {reason}; no prompt branching was normalized or endorsed."));
            }
            return Ok(ReactantYields::invalid_not_computed(
                channels,
                rates.loss_balance_max_deviation,
                warnings,
            ));
        }
        prompt_branching.iter_mut().for_each(|x| *x /= prompt_net);

        // The diagonal is the independently stored total loss k_i. Do not recompute it from the
        // same outgoing rates used to construct Q and A; their mismatch is a diagnostic instead.
        let mut loss = Vec::with_capacity(n);
        let mut loss_balance_max_deviation = 0.0_f64;
        for i in 0..n {
            let diagonal = rates.well_to_well_s_inv[i][i];
            if !diagonal.is_finite() || diagonal <= 0.0 {
                return Err(format!(
                    "Reactant yields: well {i} has a nonpositive or non-finite stored diagonal loss ({diagonal})."
                ));
            }
            let outgoing: f64 = (0..n)
                .filter(|&j| j != i)
                .map(|j| rates.well_to_well_s_inv[i][j])
                .sum::<f64>()
                + rates.well_to_bimolecular_s_inv[i].iter().sum::<f64>();
            if !outgoing.is_finite() {
                return Err(format!("Reactant yields: non-finite outgoing-rate sum for well {i}."));
            }
            let deviation = (diagonal - outgoing).abs() / diagonal.abs().max(outgoing.abs());
            if !deviation.is_finite() {
                return Err(format!("Reactant yields: non-finite loss-balance deviation for well {i}."));
            }
            loss_balance_max_deviation = loss_balance_max_deviation.max(deviation);
            loss.push(diagonal);
            // These rates are in s^-1. Their sign resolution must scale with the stored diagonal
            // loss in the same row, never with the unrelated bimolecular capture in cm3/s.
            let well_rate_tolerance = CSE_WELL_RATE_RELATIVE_TOLERANCE * diagonal.abs();
            for j in 0..n {
                if i == j {
                    continue;
                }
                let rate = rates.well_to_well_s_inv[i][j];
                if !rate.is_finite() {
                    return Err(format!("Reactant yields: non-finite well rate {i}->{j} ({rate})."));
                }
                if rate < -well_rate_tolerance {
                    invalid.push(format!(
                        "well rate {i}->{j} has a significant negative sign ({rate:.9e} s-1, tolerance {well_rate_tolerance:.3e})"
                    ));
                } else if rate < 0.0 {
                    warnings.push(format!(
                        "Reactant yields: well rate {i}->{j} is negative ({rate:.9e} s-1) but unresolved at the diagonal-loss-scaled tolerance {well_rate_tolerance:.3e}; it was not clamped."
                    ));
                }
            }
            for (nu, &rate) in rates.well_to_bimolecular_s_inv[i].iter().enumerate() {
                if !rate.is_finite() {
                    return Err(format!("Reactant yields: non-finite absorption rate for well {i}, channel {nu} ({rate})."));
                }
                if rate < -well_rate_tolerance {
                    invalid.push(format!(
                        "well {i} absorption rate to channel {nu} has a significant negative sign ({rate:.9e} s-1, tolerance {well_rate_tolerance:.3e})"
                    ));
                } else if rate < 0.0 {
                    warnings.push(format!(
                        "Reactant yields: well {i} absorption rate to channel {nu} is negative ({rate:.9e} s-1) but unresolved at the diagonal-loss-scaled tolerance {well_rate_tolerance:.3e}; it was not clamped."
                    ));
                }
            }
        }
        if loss_balance_max_deviation > 1.0e-8 {
            invalid.push(format!(
                "stored diagonal losses differ from outgoing sums by up to {loss_balance_max_deviation:.3e}"
            ));
        }

        // Positive-edge absorption reachability, traversed backwards from direct absorption.
        let mut reverse_edges = vec![Vec::new(); n];
        let mut reachable = vec![false; n];
        let mut stack = Vec::new();
        for i in 0..n {
            if rates.well_to_bimolecular_s_inv[i].iter().any(|&rate| rate > 0.0) {
                reachable[i] = true;
                stack.push(i);
            }
            for j in 0..n {
                if i != j && rates.well_to_well_s_inv[i][j] > 0.0 {
                    reverse_edges[j].push(i);
                }
            }
        }
        while let Some(target) = stack.pop() {
            for &source in &reverse_edges[target] {
                if !reachable[source] {
                    reachable[source] = true;
                    stack.push(source);
                }
            }
        }
        let positive_edge_absorption_reachable = reachable.iter().all(|&x| x);
        if !positive_edge_absorption_reachable {
            invalid.push(format!(
                "positive-edge absorption is unreachable from wells {:?}",
                reachable.iter().enumerate().filter(|(_, x)| !**x).map(|(i, _)| i).collect::<Vec<_>>()
            ));
        }

        // Row-source absorbing chain Q_ij = k_(i->j)/k_i and A_i,nu = k_(i->nu)/k_i.
        let i_minus_q: Vec<Vec<f64>> = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        if i == j {
                            1.0
                        } else {
                            -rates.well_to_well_s_inv[i][j] / loss[i]
                        }
                    })
                    .collect()
            })
            .collect();
        if i_minus_q.iter().flatten().any(|&x| !x.is_finite()) {
            return Err("Reactant yields: non-finite absorbing-chain matrix.".into());
        }
        let (fundamental, chain_inverse) = crate::numeric::dense_inverse::invert_dense_with_diagnostics(&i_minus_q)
            .map_err(|e| format!("Reactant yields, well chain: {e}"))?;
        if chain_inverse.left_residual_inf > 1.0e-8 || chain_inverse.right_residual_inf > 1.0e-8 {
            invalid.push(format!(
                "fundamental-matrix inverse residuals are left {:.3e}, right {:.3e}",
                chain_inverse.left_residual_inf, chain_inverse.right_residual_inf
            ));
        }
        if chain_inverse.roundoff_forward_error_indicator > 1.0e-6 {
            invalid.push(format!(
                "fundamental-matrix roundoff indicator is {:.3e}",
                chain_inverse.roundoff_forward_error_indicator
            ));
        }
        let well_fates: Vec<Vec<f64>> = (0..n)
            .map(|i| {
                (0..rates.bimolecular.len())
                    .map(|nu| {
                        (0..n)
                            .map(|j| fundamental[i][j] * rates.well_to_bimolecular_s_inv[j][nu] / loss[j])
                            .sum()
                    })
                    .collect()
            })
            .collect();
        if fundamental.iter().flatten().chain(well_fates.iter().flatten()).any(|&x| !x.is_finite()) {
            return Err("Reactant yields: non-finite fundamental matrix or thermal well fate.".into());
        }
        let minimum_fundamental_entry = fundamental.iter().flatten().fold(f64::INFINITY, |a, &b| a.min(b));
        let minimum_fate = well_fates.iter().flatten().fold(f64::INFINITY, |a, &b| a.min(b));
        if minimum_fundamental_entry < -1.0e-10 || minimum_fate < -1.0e-10 {
            invalid.push(format!(
                "negative chain entries are significant (minimum fundamental {minimum_fundamental_entry:.3e}, minimum fate {minimum_fate:.3e})"
            ));
        } else if minimum_fundamental_entry < 0.0 || minimum_fate < 0.0 {
            warnings.push(format!(
                "Reactant yields: tiny negative chain entries remain unclamped (minimum fundamental {minimum_fundamental_entry:.3e}, minimum fate {minimum_fate:.3e})."
            ));
        }
        let mut fate_mass_max_deviation = 0.0_f64;
        for (i, row) in well_fates.iter().enumerate() {
            let deviation = (row.iter().sum::<f64>() - 1.0).abs();
            if !deviation.is_finite() {
                return Err(format!("Reactant yields: non-finite fate mass for well {i}."));
            }
            fate_mass_max_deviation = fate_mass_max_deviation.max(deviation);
        }
        if fate_mass_max_deviation > 1.0e-8 {
            invalid.push(format!("thermal fate masses deviate from one by up to {fate_mass_max_deviation:.3e}"));
        }

        // Raw direct, well-mediated, and return fluxes. The chain return is compared with the
        // independent complete-spectrum return stored in ReactantRates.
        let direct_raw: Vec<f64> = others.iter().map(|&nu| reactant.to_bimolecular_cm3_s[nu]).collect();
        let via_raw: Vec<f64> = others
            .iter()
            .map(|&nu| (0..n).map(|i| reactant.to_well_cm3_s[i] * well_fates[i][nu]).sum())
            .collect();
        let chain_eventual_net: f64 = direct_raw.iter().chain(&via_raw).sum();
        if !chain_eventual_net.is_finite() {
            return Err(format!("Reactant yields: non-finite eventual net reaction ({chain_eventual_net})."));
        }
        let chain_eventual_return = reactant.to_bimolecular_cm3_s[r_index]
            + (0..n).map(|i| reactant.to_well_cm3_s[i] * well_fates[i][r_index]).sum::<f64>();
        let spectral_eventual_return = reactant.return_diagnostics.eventual_spectral_cm3_s;
        let spectral_eventual_net = reactant.return_diagnostics.eventual_net_spectral_cm3_s;
        let eventual_return_absolute_deviation = (chain_eventual_return - spectral_eventual_return).abs();
        let return_scale = chain_eventual_return.abs().max(spectral_eventual_return.abs());
        let eventual_return_relative_deviation = if return_scale > 0.0 {
            eventual_return_absolute_deviation / return_scale
        } else {
            0.0
        };
        let eventual_net_absolute_deviation = (chain_eventual_net - spectral_eventual_net).abs();
        let capture_fate_residual = capture - chain_eventual_net - chain_eventual_return;
        if !chain_eventual_return.is_finite()
            || !eventual_return_absolute_deviation.is_finite()
            || !eventual_return_relative_deviation.is_finite()
            || !eventual_net_absolute_deviation.is_finite()
            || !capture_fate_residual.is_finite()
        {
            return Err("Reactant yields: non-finite eventual-return diagnostic.".into());
        }
        let return_tolerance = CSE_RETURN_ABSOLUTE_TOLERANCE_OF_CAPTURE * capture
            + CSE_RETURN_RELATIVE_TOLERANCE * return_scale;
        if eventual_return_absolute_deviation > return_tolerance {
            invalid.push(format!(
                "chain eventual return {chain_eventual_return:.9e} differs from spectral return {spectral_eventual_return:.9e} by {eventual_return_absolute_deviation:.3e}"
            ));
        }
        if eventual_net_absolute_deviation > net_tolerance {
            invalid.push(format!(
                "chain eventual net {chain_eventual_net:.9e} differs from spectral net {spectral_eventual_net:.9e} by {eventual_net_absolute_deviation:.3e}"
            ));
        }
        if capture_fate_residual.abs() > net_tolerance {
            invalid.push(format!("capture minus chain net and return is {capture_fate_residual:.3e}"));
        }

        // Everything above has actually been evaluated. Keep it even when the final net
        // normalization is unresolved; only direct/via/total fractions must be suppressed.
        let mut diagnostics = YieldDiagnostics {
            status: CseDiagnosticStatus::Accepted,
            chain_inverse: Some(chain_inverse),
            loss_balance_max_deviation,
            fate_mass_max_deviation,
            minimum_fundamental_entry,
            minimum_fate,
            positive_edge_absorption_reachable: Some(positive_edge_absorption_reachable),
            chain_eventual_return_cm3_s: chain_eventual_return,
            spectral_eventual_return_cm3_s: spectral_eventual_return,
            eventual_return_absolute_deviation_cm3_s: eventual_return_absolute_deviation,
            eventual_return_relative_deviation,
            chain_eventual_net_cm3_s: chain_eventual_net,
            spectral_eventual_net_cm3_s: spectral_eventual_net,
            eventual_net_absolute_deviation_cm3_s: eventual_net_absolute_deviation,
            capture_fate_residual_cm3_s: capture_fate_residual,
        };
        if chain_eventual_net <= net_tolerance {
            let resolution = if chain_eventual_net < -net_tolerance {
                "significant negative"
            } else if chain_eventual_net < 0.0 {
                "unresolved negative"
            } else {
                "unresolved positive"
            };
            invalid.push(format!(
                "the eventual net reaction must be positive and above the capture-scaled resolution, got {chain_eventual_net:.9e} cm3 s-1 ({resolution}, tolerance {net_tolerance:.3e})"
            ));
            for reason in &invalid {
                warnings.push(format!(
                    "Reactant yields are InvalidRegime: {reason}; computed chain values are retained for diagnosis, but no eventual yields were normalized or endorsed."
                ));
            }
            diagnostics.status = CseDiagnosticStatus::InvalidRegime;
            return Ok(ReactantYields {
                prompt_branching,
                well_fates,
                direct: Vec::new(),
                via_wells: Vec::new(),
                total: Vec::new(),
                channels,
                diagnostics,
                warnings,
            });
        }

        let direct: Vec<f64> = direct_raw.iter().map(|x| x / chain_eventual_net).collect();
        let via_wells: Vec<f64> = via_raw.iter().map(|x| x / chain_eventual_net).collect();
        let total: Vec<f64> = direct.iter().zip(&via_wells).map(|(a, b)| a + b).collect();
        if prompt_branching.iter().chain(&direct).chain(&via_wells).chain(&total).any(|&x| !x.is_finite()) {
            return Err("Reactant yields: non-finite normalized yield.".into());
        }
        let status = if invalid.is_empty() {
            CseDiagnosticStatus::Accepted
        } else {
            for reason in &invalid {
                warnings.push(format!("Reactant yields are InvalidRegime: {reason}; the computed values are not endorsed."));
            }
            CseDiagnosticStatus::InvalidRegime
        };
        diagnostics.status = status;
        Ok(ReactantYields {
            prompt_branching,
            well_fates,
            direct,
            via_wells,
            total,
            channels,
            diagnostics,
            warnings,
        })
    })())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::constants::KB_CM;
    use crate::masterequation::chemical_activation_eigen::{thermal_rate_coefficients, DEFAULT_SUM_RULE_TOLERANCE};
    use crate::masterequation::chemical_activation_network::tests::test_well;
    use crate::masterequation::chemical_activation_network::{
        ChannelDestination, ChemicalActivationNetwork, ChemicalActivationOptions, CollisionModel, Conditions, SteadyState,
    };
    use crate::masterequation::chemical_activation_operator::assemble_operator;
    use crate::masterequation::chemical_activation_operator::tests::{conditions, two_well_network};

    fn final_options() -> ChemicalActivationOptions {
        ChemicalActivationOptions { collision_model: CollisionModel::default(), steady_state: SteadyState::Final }
    }

    /// Boltzmann average of k(E) over the grains of well `w` (the high-pressure rate coefficient).
    /// Canonical average of k(E) of a channel over all grains of well w (a low-energy reservoir keeps its
    /// Boltzmann weight).
    fn high_pressure_rate(network: &ChemicalActivationNetwork, w: usize, channel: usize, kt: f64) -> f64 {
        let well = &network.wells[w];
        let f: Vec<f64> = (0..well.grain_count())
            .map(|i| well.density_of_states[i] * (-network.absolute_energy_cm1(w, i) / kt).exp())
            .collect();
        well.channels[channel].rate_constant_s_inv.iter().zip(&f).map(|(k, f)| k * f).sum::<f64>() / f.iter().sum::<f64>()
    }

    // ---- Species merging (G13 Sec. IV; MESS `threshold_well_partition`) ----

    #[test]
    fn the_number_of_chemical_eigenvalues_follows_the_mess_threshold() {
        // Chemical eigenvalues are those with Lambda <= ChemicalEigenvalueMax x Lambda_(N+1), counted from the
        // lowest; Lambda_(N+1) is the lowest relaxation eigenvalue for N wells (MESS, direct method).
        let values = [1.0, 50.0, 300.0, 1000.0];
        assert_eq!(chemical_eigenvalue_count(&values, 3, 0.2).unwrap(), 2);
        assert_eq!(chemical_eigenvalue_count(&values, 3, 0.01).unwrap(), 1);
        assert_eq!(chemical_eigenvalue_count(&values, 3, 0.5).unwrap(), 3);
        assert_eq!(chemical_eigenvalue_count(&values, 3, 0.0005).unwrap(), 0);
        assert!(chemical_eigenvalue_count(&values[..3], 3, 0.2).is_err());
        assert!(chemical_eigenvalue_count(&[1.0, f64::NAN, 300.0, 1000.0], 3, 0.2).is_err());
        assert!(chemical_eigenvalue_count(&[1.0, 50.0, 200.0, 1000.0], 3, f64::NAN).is_err());
        assert!(chemical_eigenvalue_count(&[1.0, 50.0, 300.0, 200.0], 3, 0.2).is_err());
        assert!(chemical_eigenvalue_count(&[-3.0, -2.0, -1.0, 0.0], 3, 0.2).is_err());
    }

    #[test]
    fn wells_in_equilibrium_form_one_group_and_a_decoupled_well_joins_the_bimolecular_group() {
        // One chemical eigenvector, in equilibrium between wells 0 and 1 (Q = 3 and 1), absent from well 2.
        let q = [3.0, 1.0, 2.0];
        let pop = vec![vec![(3.0f64 / 4.0).sqrt()], vec![(1.0f64 / 4.0).sqrt()], vec![0.0]];
        let p = partition_wells(&pop, &q, 1, 0.2).unwrap();
        assert_eq!(p.groups, vec![vec![0, 1]]);
        assert_eq!(p.bimolecular_group, vec![2]);
        assert!(p.projection_error.abs() < 1e-12, "{}", p.projection_error);
    }

    #[test]
    fn the_partition_with_the_largest_projection_is_chosen() {
        // Two chemical eigenvectors: well 2 alone, and wells 0 + 1 in equilibrium.
        let q = [3.0, 1.0, 2.0];
        let pop = vec![vec![0.0, (3.0f64 / 4.0).sqrt()], vec![0.0, (1.0f64 / 4.0).sqrt()], vec![1.0, 0.0]];
        let p = partition_wells(&pop, &q, 2, 0.2).unwrap();
        let mut groups = p.groups.clone();
        groups.sort();
        assert_eq!(groups, vec![vec![0, 1], vec![2]]);
        assert!(p.bimolecular_group.is_empty());
        assert!(p.projection_error.abs() < 1e-12, "{}", p.projection_error);
    }

    #[test]
    fn a_well_with_a_small_projection_joins_the_group_whose_projection_it_raises() {
        // One eigenvector in equilibrium among all three wells. Well 2 has a small weight: its own projection
        // 0.01 lies below the threshold (a secondary well), and adding it raises the group projection to 1.
        let q = [3.0, 0.96, 0.04];
        let total: f64 = q.iter().sum();
        let pop: Vec<Vec<f64>> = q.iter().map(|x| vec![(x / total).sqrt()]).collect();
        let p = partition_wells(&pop, &q, 1, 0.2).unwrap();
        assert_eq!(p.groups, vec![vec![0, 1, 2]]);
        assert!(p.bimolecular_group.is_empty());
        assert!(p.projection_error.abs() < 1e-12, "{}", p.projection_error);
    }

    #[test]
    fn partition_input_and_work_limits_are_enforced() {
        assert!(partition_wells(&[], &[], 1, 0.2).is_err());
        assert!(partition_wells(&[vec![f64::NAN]], &[1.0], 1, 0.2).is_err());
        assert!(partition_wells(&[vec![1.0]], &[0.0], 1, 0.2).is_err());

        let deep_pop = vec![vec![1.0]; MAX_PARTITION_DEPTH + 1];
        let deep_q = vec![1.0; MAX_PARTITION_DEPTH + 1];
        let error = partition_wells(&deep_pop, &deep_q, 1, 0.2).unwrap_err();
        assert!(error.contains("depth"), "{error}");

        let mut wide_pop = vec![vec![0.0; 10]; 20];
        for row in &mut wide_pop {
            row[0] = 1.0;
        }
        let error = partition_wells(&wide_pop, &vec![1.0; 20], 10, 0.2).unwrap_err();
        assert!(error.contains("partition visits"), "{error}");
    }

    /// Two wells A, B with a low isomerization barrier (absolute grain 100, k = W#/(h rho) both ways): they
    /// equilibrate much faster than they react (product thresholds at grains 300 and 340).
    pub(crate) fn fast_equilibrium_network() -> ChemicalActivationNetwork {
        let mut network = two_well_network();
        let planck_cm1_s = 3.3356e-11;
        let ts: isize = 100;
        let w_ts = |absolute: isize| if absolute < ts { 0.0 } else { (1.0 + 0.05 * (absolute - ts) as f64).powi(6) };
        for (w, other) in [(0usize, 1usize), (1, 0)] {
            let offset = network.wells[w].bottom_offset_grains;
            let rho = network.wells[w].density_of_states.clone();
            let channel = network.wells[w]
                .channels
                .iter_mut()
                .find(|c| c.destination == ChannelDestination::Well { index: other })
                .unwrap();
            channel.rate_constant_s_inv = (0..rho.len()).map(|i| w_ts(i as isize + offset) / (planck_cm1_s * rho[i])).collect();
        }
        network
    }

    #[test]
    fn chemical_projection_count_rejects_nonfinite_inputs() {
        assert!(chemical_projection_count(&[0.05, f64::NAN, 0.1], 0.2).is_err());
        assert!(chemical_projection_count(&[0.05], f64::NAN).is_err());
    }

    #[test]
    fn by_default_an_eigenvector_is_chemical_while_its_relaxational_projection_is_below_the_threshold() {
        // MESS direct method (mess.cc, direct_diagonalization_method, "relaxation projection threshold"): for
        // 0 < ChemicalEigenvalueMax < 1 the eigenvectors, from the lowest, are chemical while 1 - F_ne <= the value.
        assert_eq!(ChemicalSubspaceCriterion::default(), ChemicalSubspaceCriterion::RelaxationProjection);
        assert_eq!(chemical_projection_count(&[0.05, 0.15, 0.3], 0.2).unwrap(), 2);
        assert_eq!(chemical_projection_count(&[0.25, 0.1], 0.2).unwrap(), 0);
        let network = fast_equilibrium_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = |threshold: f64| {
            let merging = CseMerging { chemical_eigenvalue_max: threshold, ..CseMerging::default() };
            phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &merging).unwrap()
        };
        let separate = rates(0.999);
        let p = separate.relaxational_projection.clone();
        assert!(p[0] > 0.0 && p[1] > 10.0 * p[0], "the test needs 1 - F_ne of the second eigenvector well above the first: {p:?}");
        assert_eq!(rates(0.5 * p[0]).wells, Vec::<String>::new());
        assert_eq!(rates((p[0] * p[1]).sqrt()).wells, vec!["A+B".to_string()]);
        assert_eq!(separate.wells.len(), 2);
        let merged = rates((p[0] * p[1]).sqrt());
        assert!(merged.warnings.iter().any(|w| w.contains("1 - F_ne")), "{:?}", merged.warnings);
    }

    #[test]
    fn wells_in_fast_equilibrium_are_merged_and_the_group_decays_with_k_uni() {
        let network = fast_equilibrium_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let no_merging = CseMerging { chemical_eigenvalue_max: 0.999, ..CseMerging::default() };
        let separate = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &no_merging).unwrap();
        assert_eq!(separate.wells, vec!["A".to_string(), "B".to_string()]);
        let (l1, l2, l3) = (
            separate.chemical_eigenvalues_s_inv[0],
            separate.chemical_eigenvalues_s_inv[1],
            separate.relaxation_eigenvalue_s_inv,
        );
        assert!(l2 > 10.0 * l1, "the test needs Lambda_2 well above Lambda_1: {l1:e} {l2:e} {l3:e}");
        // A threshold between the two leaves one chemical eigenvalue: A and B are merged.
        let merging = CseMerging { chemical_eigenvalue_max: (l1 * l2).sqrt() / l3, criterion: ChemicalSubspaceCriterion::EigenvalueRatio, ..CseMerging::default() };
        let merged = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &merging).unwrap();
        assert_eq!(merged.wells, vec!["A+B".to_string()]);
        assert_eq!(merged.well_groups, vec![vec!["A".to_string(), "B".to_string()]]);
        assert!(merged.bimolecular_group.is_empty());
        assert_eq!(merged.chemical_eigenvalues_s_inv.len(), 1);
        assert!(merged.warnings.iter().any(|w| w.contains("merged")), "{:?}", merged.warnings);
        // Q of the merged species is the sum (G13 eq. 32).
        let q_sum = separate.partition_functions[0] + separate.partition_functions[1];
        assert!((merged.partition_functions[0] / q_sum - 1.0).abs() < 1e-12);
        // One chemical eigenstate: the rate of the merged species into the bimolecular channels is the thermal
        // k_uni, the average of k(E) over the thermal eigenvector of J (GO10 after eq. 12).
        let th = thermal_rate_coefficients(&network, &op, EigenSolver::FullDecomposition, DEFAULT_SUM_RULE_TOLERANCE).unwrap();
        let out: f64 = merged.well_to_bimolecular_s_inv[0].iter().sum();
        assert!((out / th.k_uni_s_inv - 1.0).abs() < 1e-8, "{out:e} vs {:e}", th.k_uni_s_inv);
        assert!((merged.well_to_well_s_inv[0][0] / out - 1.0).abs() < 1e-8);
    }

    #[test]
    fn separated_wells_are_not_merged_with_the_default_threshold() {
        let network = two_well_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &CseMerging::default()).unwrap();
        assert_eq!(rates.wells, vec!["A".to_string(), "B".to_string()]);
        assert!(rates.bimolecular_group.is_empty());
        assert!(!rates.warnings.iter().any(|w| w.contains("merged")));
    }

    #[test]
    fn a_single_well_gives_the_eigenvector_average_as_its_rate_coefficient() {
        // One chemical eigenstate: k_(W->P) = (1/sqrt(Q)) M^-1 p_1 is the average of k(E) over the thermal
        // eigenvector (Gonzalez-Garcia, Olzmann 2010, after eq. 12), and the total loss k_W = Lambda_1.
        let network = ChemicalActivationNetwork { grain_width_cm1: 10.0, wells: vec![test_well("A", 400, 0, 300)] };
        let cond = Conditions { temperature_kelvin: 600.0, pressure_torr: 760.0 };
        let op = assemble_operator(&network, &cond, &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &CseMerging::default()).unwrap();
        let olzmann = thermal_rate_coefficients(&network, &op, EigenSolver::FullDecomposition, DEFAULT_SUM_RULE_TOLERANCE).unwrap();
        assert_eq!(rates.chemical_eigenvalues_s_inv.len(), 1);
        assert!((rates.well_to_bimolecular_s_inv[0][0] / olzmann.k_uni_s_inv - 1.0).abs() < 1e-8);
        assert!((rates.well_to_well_s_inv[0][0] / rates.chemical_eigenvalues_s_inv[0] - 1.0).abs() < 1e-10);
    }

    #[test]
    fn well_rates_satisfy_the_loss_balance_and_detailed_balance() {
        // Two wells A <-> B, products P from both, an escape sink in B (300 K, 760 Torr).
        let network = two_well_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &CseMerging::default()).unwrap();
        assert_eq!(rates.wells, vec!["A".to_string(), "B".to_string()]);
        assert!(rates.bimolecular.contains(&"P".to_string()) && rates.bimolecular.contains(&"escape(B)".to_string()));
        // Georgievskii et al. (2013) eq. 29: k_i = sum_j k_(i->j) + sum_nu k_(i->nu) (an identity, because the
        // column sums of J are the loss rates).
        assert!(rates.loss_balance_max_deviation < 1e-8, "{}", rates.loss_balance_max_deviation);
        // Detailed balance of the isomerization: k_(A->B) Q_A = k_(B->A) Q_B.
        assert!(rates.detailed_balance_max_deviation < 1e-4, "{}", rates.detailed_balance_max_deviation);
        assert!(rates.well_to_well_s_inv[0][1] > 0.0 && rates.well_to_well_s_inv[1][0] > 0.0);
        // The chemical eigenvalues are well separated from the relaxation ones.
        assert!(rates.chemical_eigenvalues_s_inv[1] < 1e-2 * rates.relaxation_eigenvalue_s_inv);
    }

    #[test]
    fn at_high_pressure_the_rates_approach_the_high_pressure_limits() {
        let network = two_well_network();
        let high = Conditions { temperature_kelvin: 300.0, pressure_torr: 1.0e9 };
        let op = assemble_operator(&network, &high, &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &CseMerging::default()).unwrap();
        let kt = KB_CM * 300.0;
        let isomerization = network.wells[0].channels.iter().position(|c| c.name == "A->B").unwrap();
        let products = network.wells[0].channels.iter().position(|c| matches!(c.destination, ChannelDestination::Products { .. })).unwrap();
        let k_ab = high_pressure_rate(&network, 0, isomerization, kt);
        let k_ap = high_pressure_rate(&network, 0, products, kt);
        let p = rates.bimolecular.iter().position(|n| n == "P").unwrap();
        assert!((rates.well_to_well_s_inv[0][1] / k_ab - 1.0).abs() < 1e-3, "{} vs {k_ab}", rates.well_to_well_s_inv[0][1]);
        assert!((rates.well_to_bimolecular_s_inv[0][p] / k_ap - 1.0).abs() < 1e-3, "{} vs {k_ap}", rates.well_to_bimolecular_s_inv[0][p]);
    }

    #[test]
    fn reactant_rates_satisfy_detailed_balance_with_the_reverse_dissociation() {
        // The products of A are relabelled as the bimolecular reactant R with a capture rate coefficient k_c:
        // k_(R->i) / k_(i->R) = Q_i / Q_R for every well, i.e. k_c / k_inf(A->R) for A (Q_A/Q_R = k_c/k_inf,diss)
        // and (Q_B/Q_A) k_c / k_inf(A->R) for B.
        let mut network = two_well_network();
        let entrance = network.wells[0].channels.iter().position(|c| matches!(c.destination, ChannelDestination::Products { .. })).unwrap();
        network.wells[0].channels[entrance].destination = ChannelDestination::Products { name: "R".into() };
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let k_capture = 3.0e-11;
        let rates = phenomenological_rate_coefficients(&network, &op, Some(("R", k_capture)), &[], EigenSolver::FullDecomposition, &CseMerging::default()).unwrap();
        let reactant = rates.reactant.as_ref().unwrap();
        let r = rates.bimolecular.iter().position(|n| n == "R").unwrap();
        let kt = KB_CM * conditions().temperature_kelvin;
        let k_diss = high_pressure_rate(&network, 0, entrance, kt);
        let q_ratio_ab = rates.partition_functions[1] / rates.partition_functions[0];
        let expected_a = k_capture / k_diss;
        assert!((reactant.to_well_cm3_s[0] / rates.well_to_bimolecular_s_inv[0][r] / expected_a - 1.0).abs() < 1e-3);
        // B is reached from R only through A: k_(R->B) is a small difference of the two chemical modes, which
        // amplifies the non-orthogonality of M (here ~3e-5, the relaxational projections), which limits detailed
        // balance (Georgievskii et al. 2013, Sec. IV): 0.2% here.
        assert!((reactant.to_well_cm3_s[1] / rates.well_to_bimolecular_s_inv[1][r] / (expected_a * q_ratio_ab) - 1.0).abs() < 1e-2);
        // Capture balance (eq. 22): the return to R closes it and is not negative.
        let total: f64 = reactant.to_well_cm3_s.iter().sum::<f64>() + reactant.to_bimolecular_cm3_s.iter().sum::<f64>();
        assert!((total / k_capture - 1.0).abs() < 1e-12);
        assert!(reactant.to_bimolecular_cm3_s[r] >= 0.0);
    }


    #[test]
    fn spectrum_diagnostics_detect_corrupted_eigenpairs() {
        let rows = vec![vec![(0, 2.0)], vec![(1, 3.0)]];
        let vectors = vec![vec![1.0, 0.0], vec![0.0, 1.0]];
        let (absolute, relative, orthogonality, unresolved) =
            spectrum_diagnostics(&rows, &[2.0, 3.0], &vectors, 0.0).unwrap();
        assert_eq!((absolute, relative, orthogonality), (0.0, 0.0, 0.0));
        assert!(unresolved.is_empty());

        let (_, relative, _, _) = spectrum_diagnostics(&rows, &[2.1, 3.0], &vectors, 0.0).unwrap();
        assert!(relative > 1.0e-3, "{relative}");
        let bad_vectors = vec![vec![1.0, 1.0], vec![0.0, 1.0]];
        let (absolute, _, orthogonality, _) =
            spectrum_diagnostics(&rows, &[2.0, 3.0], &bad_vectors, 0.0).unwrap();
        assert!(absolute > 0.0 && orthogonality >= 1.0, "{absolute} {orthogonality}");
        let (_, _, _, unresolved) = spectrum_diagnostics(&rows, &[2.0, 3.0], &vectors, 0.025).unwrap();
        assert_eq!(unresolved, vec![0]);
        assert!(spectrum_diagnostics(&rows, &[2.0], &vectors, 0.0).is_err());
    }

    #[test]
    fn spectral_return_matches_a_closed_form_and_rejects_underflow() {
        let p = [3.0, 4.0];
        let values = [2.0, 8.0];
        let all = spectral_return_sum(2.0, 4.0, &p, &values, 0..2).unwrap();
        let prompt = spectral_return_sum(2.0, 4.0, &p, &values, 1..2).unwrap();
        assert!((all - 3.25).abs() < 1.0e-14, "{all}");
        assert!((prompt - 1.0).abs() < 1.0e-14, "{prompt}");
        assert_eq!(spectral_return_sum(2.0, 4.0, &[0.0, 0.0], &values, 0..2).unwrap(), 0.0);
        let error = spectral_return_sum(1.0, 1.0, &[1.0e-300], &[1.0], 0..1).unwrap_err();
        assert!(error.contains("underflows"), "{error}");
    }

    #[test]
    fn spectral_cross_rates_scale_before_multiplication_and_preserve_signed_cancellation() {
        let values = [1.0e200];
        let p = [1.0e200];
        let overflow_safe = spectral_cross_sum(1.0e-200, 1.0e200, &p, &p, &values, 0..1).unwrap();
        assert!((overflow_safe / 1.0e-200 - 1.0).abs() < 1.0e-12, "{overflow_safe:e}");

        let values = [1.0e-200];
        let p = [1.0e-200];
        let underflow_safe = spectral_cross_sum(1.0e-200, 1.0e-200, &p, &p, &values, 0..1).unwrap();
        assert!((underflow_safe / 1.0e-200 - 1.0).abs() < 1.0e-12, "{underflow_safe:e}");

        let exact_zero = spectral_cross_sum(
            1.0,
            1.0,
            &[1.0, -1.0],
            &[1.0, 1.0],
            &[2.0, 2.0],
            0..2,
        )
        .unwrap();
        assert_eq!(exact_zero, 0.0);
        let negative = spectral_cross_sum(1.0, 1.0, &[-2.0], &[3.0], &[4.0], 0..1).unwrap();
        assert!((negative + 1.5).abs() < 1.0e-15, "{negative}");

        // Three approximately one-third terms and one negative unit term can leave a
        // one-ulp nonzero compensated residual. It is unresolved cancellation, not a rate.
        let third = (-3.0_f64.ln()).exp();
        let error = spectral_cross_sum(
            1.0,
            1.0,
            &[third, third, third, -1.0],
            &[1.0, 1.0, 1.0, 1.0],
            &[1.0, 1.0, 1.0, 1.0],
            0..4,
        )
        .unwrap_err();
        assert!(error.contains("cancellation"), "{error}");
    }

    #[test]
    fn return_diagnostics_change_when_only_the_closure_value_is_corrupted() {
        let values = [1.0, 2.0, 4.0];
        let own_p = [0.1, 0.2, 0.3];
        let capture = 10.0;
        let denominator = 2.0;
        let spectral = spectral_return_sum(capture, denominator, &own_p, &values, 1..3).unwrap();
        let to_well = vec![1.0];
        let to_bimolecular = vec![spectral, 9.0 - spectral];
        let mut warnings = Vec::new();
        let accepted = evaluate_return_diagnostics(
            "R",
            capture,
            denominator,
            0,
            1,
            &values,
            &own_p,
            &to_well,
            &to_bimolecular,
            None,
            &mut warnings,
        )
        .unwrap();
        assert_eq!(accepted.status, CseDiagnosticStatus::Accepted, "{:?}", accepted);

        let mut corrupted = to_bimolecular.clone();
        corrupted[0] += 0.1;
        let invalid = evaluate_return_diagnostics(
            "R",
            capture,
            denominator,
            0,
            1,
            &values,
            &own_p,
            &to_well,
            &corrupted,
            None,
            &mut warnings,
        )
        .unwrap();
        assert_eq!(invalid.status, CseDiagnosticStatus::InvalidRegime);
        assert_eq!(invalid.prompt_spectral_cm3_s, accepted.prompt_spectral_cm3_s);
        assert!(invalid.prompt_absolute_deviation_cm3_s > 0.09);

        let unevaluated = evaluate_return_diagnostics(
            "R",
            capture,
            denominator,
            0,
            1,
            &values,
            &own_p,
            &to_well,
            &to_bimolecular,
            Some("synthetic unassigned population"),
            &mut warnings,
        )
        .unwrap();
        assert_eq!(unevaluated.status, CseDiagnosticStatus::NotEvaluated);
        assert!(unevaluated.prompt_spectral_cm3_s.is_nan());
    }

    #[test]
    fn both_signs_of_an_unresolved_eventual_net_are_invalid() {
        let values = [1.0, 2.0, 4.0];
        let base_p = [0.1, 0.2, 0.3];
        let to_well = [1.904761904761907];
        let to_bimolecular = [8.095238095238093, 0.0];
        for (scale, expected_warning) in [
            (1.0, "unresolved positive magnitude"),
            (1.0 + 1.0e-10, "unresolved negative sign"),
        ] {
            let own_p: Vec<f64> = base_p.iter().map(|p| 6.172133998483675 * scale * p).collect();
            let mut warnings = Vec::new();
            let diagnostics = evaluate_return_diagnostics(
                "R",
                10.0,
                2.0,
                0,
                1,
                &values,
                &own_p,
                &to_well,
                &to_bimolecular,
                None,
                &mut warnings,
            )
            .unwrap();
            let tolerance = (CSE_RETURN_ABSOLUTE_TOLERANCE_OF_CAPTURE + CSE_RETURN_RELATIVE_TOLERANCE) * 10.0;
            assert_eq!(diagnostics.status, CseDiagnosticStatus::InvalidRegime, "{diagnostics:?}");
            assert!(diagnostics.eventual_net_spectral_cm3_s.abs() < tolerance, "{diagnostics:?}");
            assert!(
                warnings.iter().any(|warning| warning.contains(expected_warning)),
                "expected {expected_warning:?}: {warnings:?}"
            );
        }
    }

    #[test]
    fn a_one_well_return_check_resolves_prompt_but_flags_the_eventual_sign() {
        let mut network = two_well_network();
        network.wells.truncate(1);
        network.wells[0].channels.retain(|c| matches!(c.destination, ChannelDestination::Products { .. }));
        network.wells[0].channels[0].destination = ChannelDestination::Products { name: "R".into() };
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(
            &network,
            &op,
            Some(("R", 3.0e-11)),
            &[],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();
        let reactant = rates.reactant.as_ref().unwrap();
        let diagnostics = &reactant.return_diagnostics;
        let r = rates.bimolecular.iter().position(|name| name == "R").unwrap();
        assert_eq!(diagnostics.prompt_closure_cm3_s, reactant.to_bimolecular_cm3_s[r]);
        assert!(diagnostics.prompt_relative_deviation < 1.0e-10, "{:?}", diagnostics);
        assert_eq!(diagnostics.status, CseDiagnosticStatus::InvalidRegime, "{:?}", diagnostics);
        assert!(diagnostics.eventual_net_spectral_cm3_s <= 0.0);
        assert!(
            diagnostics.eventual_net_spectral_cm3_s.abs()
                < (CSE_RETURN_ABSOLUTE_TOLERANCE_OF_CAPTURE + CSE_RETURN_RELATIVE_TOLERANCE)
                    * reactant.capture_cm3_s
        );
        assert!(
            rates.warnings.iter().any(|warning| warning.contains("unresolved negative sign")),
            "{:?}",
            rates.warnings
        );
        let numerical = &rates.numerical_diagnostics;
        assert!(numerical.projection_inverse.is_some());
        assert!(numerical.max_eigen_relative_residual < CSE_EIGEN_RESIDUAL_TOLERANCE, "{:?}", numerical);
        assert!(numerical.max_orthogonality_deviation < CSE_ORTHOGONALITY_TOLERANCE, "{:?}", numerical);
    }


    // ---- Product rows (G13 eqs. 28, 21, 22 for every bimolecular species) and kappa (eqs. 33-34) ----

    /// The two-well network with A's products relabelled as the reactant R; B's products P are then formed from B only.
    fn reactant_and_product_network() -> ChemicalActivationNetwork {
        let mut network = two_well_network();
        network.wells[0].channels[0].destination = ChannelDestination::Products { name: "R".into() };
        network
    }

    #[test]
    fn product_rows_satisfy_detailed_balance_and_the_capture_balance() {
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let (k_r, k_p) = (3.0e-11, 2.0e-12);
        let rates = phenomenological_rate_coefficients(
            &network,
            &op,
            Some(("R", k_r)),
            &[("P", k_p)],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();
        assert_eq!(rates.products.len(), 1);
        let product = &rates.products[0];
        assert_eq!(product.name, "P");
        assert_eq!(product.capture_cm3_s, k_p);
        let (r, p) = (
            rates.bimolecular.iter().position(|n| n == "R").unwrap(),
            rates.bimolecular.iter().position(|n| n == "P").unwrap(),
        );
        let kt = KB_CM * conditions().temperature_kelvin;
        let (k_diss_a, k_diss_b) = (high_pressure_rate(&network, 0, 0, kt), high_pressure_rate(&network, 1, 0, kt));
        // k_(P->B) / k_(B->P) = Q_B/Q_P = k_p / k_inf(B->P), B forming P directly.
        assert!((product.to_well_cm3_s[1] / rates.well_to_bimolecular_s_inv[1][p] / (k_p / k_diss_b) - 1.0).abs() < 1e-3);
        // Capture balance (eq. 22): the return to P closes it and is not negative.
        let total: f64 = product.to_well_cm3_s.iter().sum::<f64>() + product.to_bimolecular_cm3_s.iter().sum::<f64>();
        assert!((total / k_p - 1.0).abs() < 1e-12);
        assert!(product.to_bimolecular_cm3_s[p] >= 0.0);
        // Bimolecular-to-bimolecular (eq. 21, symmetric in nu and mu): k_(R->P) Q_R = k_(P->R) Q_P with
        // Q_R = Q_A k_inf(A->R)/k_r and Q_P = Q_B k_inf(B->P)/k_p.
        let reactant = rates.reactant.as_ref().unwrap();
        let (q_a, q_b) = (rates.partition_functions[0], rates.partition_functions[1]);
        let (q_r, q_p) = (q_a * k_diss_a / k_r, q_b * k_diss_b / k_p);
        assert!((reactant.to_bimolecular_cm3_s[p] * q_r / (product.to_bimolecular_cm3_s[r] * q_p) - 1.0).abs() < 1e-9);
        // The reactant row is the same as without products.
        let alone = phenomenological_rate_coefficients(&network, &op, Some(("R", k_r)), &[], EigenSolver::FullDecomposition, &CseMerging::default())
            .unwrap();
        assert!(alone.products.is_empty());
        assert_eq!(alone.reactant.as_ref().unwrap().to_well_cm3_s, reactant.to_well_cm3_s);
    }

    #[test]
    fn a_product_without_a_channel_is_an_error() {
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let e = phenomenological_rate_coefficients(&network, &op, None, &[("Q", 1.0e-12)], EigenSolver::FullDecomposition, &CseMerging::default())
            .unwrap_err();
        assert!(e.contains("'Q'"), "{e}");
    }

    #[test]
    fn kappa_satisfies_the_sum_rule_and_vanishes_for_chemically_distinct_wells() {
        // G13 eq. 34 over the relaxational eigenstates; with the chemical ones the sum over every loss channel is 1
        // for every well (the collisions conserve the Boltzmann distribution).
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &CseMerging::default()).unwrap();
        assert_eq!(rates.wells, vec!["A", "B"]);
        assert!(rates.kappa_sum_rule_max_deviation < 1e-8, "{}", rates.kappa_sum_rule_max_deviation);
        assert_eq!((rates.kappa.len(), rates.kappa[0].len()), (2, rates.bimolecular.len()));
        for row in &rates.kappa {
            for &kappa in row {
                assert!(kappa.abs() < 0.05, "{:?}", rates.kappa);
            }
        }
    }

    #[test]
    fn wells_in_equilibrium_with_the_bimolecular_species_have_kappas_summing_to_one() {
        // No chemical eigenvalue (both wells in the bimolecular group): every eigenstate is relaxational, so the
        // sum rule is the sum of the kappas themselves.
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let separate = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &CseMerging::default()).unwrap();
        let none = CseMerging {
            chemical_eigenvalue_max: 0.5 * separate.chemical_eigenvalues_s_inv[0] / separate.relaxation_eigenvalue_s_inv,
            criterion: ChemicalSubspaceCriterion::EigenvalueRatio,
            ..CseMerging::default()
        };
        let rates = phenomenological_rate_coefficients(&network, &op, None, &[], EigenSolver::FullDecomposition, &none).unwrap();
        assert_eq!(rates.bimolecular_group, vec!["A", "B"]);
        for row in &rates.kappa {
            assert!((row.iter().sum::<f64>() - 1.0).abs() < 1e-8, "{:?}", rates.kappa);
        }
    }


    #[test]
    fn yield_chain_uses_the_stored_diagonal_loss_and_checks_its_balance() {
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(
            &network,
            &op,
            Some(("R", 3.0e-11)),
            &[],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();
        let baseline = reactant_yields(&rates).unwrap().unwrap();
        let mut altered = rates.clone();
        altered.well_to_well_s_inv[0][0] *= 1.25;
        let changed = reactant_yields(&altered).unwrap().unwrap();
        assert!(changed.diagnostics.loss_balance_max_deviation > 0.05);
        assert_eq!(changed.diagnostics.status, CseDiagnosticStatus::InvalidRegime);
        assert_ne!(changed.well_fates, baseline.well_fates);
        assert!(!changed.prompt_branching.is_empty() && !changed.well_fates.is_empty() && !changed.total.is_empty());
        assert!(changed.diagnostics.chain_inverse.is_some());
        assert!(changed.diagnostics.positive_edge_absorption_reachable.is_some());
        assert!(changed.diagnostics.eventual_return_relative_deviation.is_finite());

        let mut negative_loss = rates.clone();
        negative_loss.well_to_well_s_inv[1][1] = -negative_loss.well_to_well_s_inv[1][1].abs();
        let invalid = reactant_yields(&negative_loss).unwrap().unwrap();
        assert_eq!(invalid.diagnostics.status, CseDiagnosticStatus::InvalidRegime);
        assert!(invalid.diagnostics.chain_inverse.is_none());
        assert_eq!(invalid.diagnostics.positive_edge_absorption_reachable, None);
        assert!(invalid.prompt_branching.is_empty() && invalid.well_fates.is_empty() && invalid.total.is_empty());
        assert!(invalid.warnings.iter().any(|warning| warning.contains("nonpositive stored diagonal loss")));

        let mut nonfinite = negative_loss.clone();
        nonfinite.reactant.as_mut().unwrap().to_well_cm3_s[0] = f64::NAN;
        assert!(reactant_yields(&nonfinite).unwrap().is_err(), "a numerical failure must not be hidden by the invalid diagonal");
    }

    #[test]
    fn well_rate_sign_resolution_uses_the_diagonal_loss_not_the_capture_units() {
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(
            &network,
            &op,
            Some(("R", 3.0e-11)),
            &[],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();
        let diagonal = rates.well_to_well_s_inv[0][0];
        let tiny = 1.0e-12 * diagonal.abs();
        let mut candidate = rates.clone();
        candidate.well_to_well_s_inv[0][1] = -tiny;
        candidate.well_to_bimolecular_s_inv[0][0] = -tiny;
        let mut classifications = Vec::new();
        for capture_scale in [1.0, 1.0e-6] {
            let mut scaled_capture = candidate.clone();
            scaled_capture.reactant.as_mut().unwrap().capture_cm3_s *= capture_scale;
            let yields = reactant_yields(&scaled_capture).unwrap().unwrap();
            let unresolved_well = yields.warnings.iter().any(|warning| {
                warning.contains("well rate 0->1 is negative") && warning.contains("diagonal-loss-scaled tolerance")
            });
            let unresolved_absorption = yields.warnings.iter().any(|warning| {
                warning.contains("well 0 absorption rate to channel 0 is negative")
                    && warning.contains("diagonal-loss-scaled tolerance")
            });
            let significant_well = yields.warnings.iter().any(|warning| {
                warning.contains("well rate 0->1 has a significant negative sign")
            });
            classifications.push((unresolved_well, unresolved_absorption, significant_well));
            assert_eq!(scaled_capture.well_to_well_s_inv[0][1], -tiny, "the sign was clamped");
            assert_eq!(scaled_capture.well_to_bimolecular_s_inv[0][0], -tiny, "the sign was clamped");
        }
        assert_eq!(classifications, vec![(true, true, false), (true, true, false)]);
    }

    #[test]
    fn yield_normalization_rejects_unresolved_net_reactions_of_either_sign() {
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(
            &network,
            &op,
            Some(("R", 3.0e-11)),
            &[],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();
        let assert_invalid = |candidate: &PhenomenologicalRates, message: &str, chain_computed: bool| {
            let yields = reactant_yields(candidate).unwrap().unwrap();
            assert_eq!(yields.diagnostics.status, CseDiagnosticStatus::InvalidRegime);
            assert!(yields.direct.is_empty() && yields.via_wells.is_empty() && yields.total.is_empty());
            if chain_computed {
                assert!(yields.diagnostics.chain_inverse.is_some());
                assert!(yields.diagnostics.positive_edge_absorption_reachable.is_some());
                assert!(!yields.prompt_branching.is_empty() && !yields.well_fates.is_empty());
            } else {
                assert!(yields.diagnostics.chain_inverse.is_none());
                assert_eq!(yields.diagnostics.positive_edge_absorption_reachable, None);
                assert!(yields.prompt_branching.is_empty() && yields.well_fates.is_empty());
            }
            assert!(yields.warnings.iter().any(|warning| warning.contains(message)), "{yields:?}");
        };

        let mut negative_prompt = rates.clone();
        let reactant = negative_prompt.reactant.as_mut().unwrap();
        reactant.to_well_cm3_s.fill(0.0);
        for (nu, rate) in reactant.to_bimolecular_cm3_s.iter_mut().enumerate() {
            *rate = if rates.bimolecular[nu] == "R" { 0.0 } else { -1.0 };
        }
        assert_invalid(&negative_prompt, "net prompt reaction", false);

        let mut negative_eventual = rates.clone();
        let reactant = negative_eventual.reactant.as_mut().unwrap();
        reactant.to_well_cm3_s.fill(0.0);
        reactant.to_well_cm3_s[0] = 1.0;
        reactant.to_bimolecular_cm3_s.fill(0.0);
        for row in &mut negative_eventual.well_to_bimolecular_s_inv {
            row.fill(-1.0);
        }
        assert_invalid(&negative_eventual, "eventual net reaction", true);

        // A positive remainder below the declared capture-scaled resolution is just as
        // unresolved as a negative one; normalizing it would manufacture branching fractions.
        let mut tiny_positive_prompt = rates.clone();
        let capture = tiny_positive_prompt.reactant.as_ref().unwrap().capture_cm3_s;
        let tiny = 1.0e-8 * capture;
        let own = rates.bimolecular.iter().position(|name| name == "R").unwrap();
        let other = (0..rates.bimolecular.len()).find(|&nu| nu != own).unwrap();
        let reactant = tiny_positive_prompt.reactant.as_mut().unwrap();
        reactant.to_well_cm3_s.fill(0.0);
        reactant.to_bimolecular_cm3_s.fill(0.0);
        reactant.to_bimolecular_cm3_s[own] = capture - tiny;
        reactant.to_bimolecular_cm3_s[other] = tiny;
        assert_invalid(&tiny_positive_prompt, "unresolved positive", false);
    }

    #[test]
    fn free_well_groups_make_reactant_yields_not_evaluated() {
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let separate = phenomenological_rate_coefficients(
            &network,
            &op,
            None,
            &[],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();
        let none = CseMerging {
            chemical_eigenvalue_max: 0.5 * separate.chemical_eigenvalues_s_inv[0]
                / separate.relaxation_eigenvalue_s_inv,
            criterion: ChemicalSubspaceCriterion::EigenvalueRatio,
            ..CseMerging::default()
        };
        let rates = phenomenological_rate_coefficients(
            &network,
            &op,
            Some(("R", 3.0e-11)),
            &[],
            EigenSolver::FullDecomposition,
            &none,
        )
        .unwrap();
        assert_eq!(rates.reactant.as_ref().unwrap().return_diagnostics.status, CseDiagnosticStatus::NotEvaluated);
        let yields = reactant_yields(&rates).unwrap().unwrap();
        assert_eq!(yields.diagnostics.status, CseDiagnosticStatus::NotEvaluated);
        assert!(yields.prompt_branching.is_empty() && yields.well_fates.is_empty());
        assert!(yields.direct.is_empty() && yields.via_wells.is_empty() && yields.total.is_empty());
    }


    #[test]
    fn nonfinite_capture_precedes_not_evaluated_and_zero_well_returns() {
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let rates = phenomenological_rate_coefficients(
            &network,
            &op,
            Some(("R", 3.0e-11)),
            &[],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();

        let mut not_evaluated = rates.clone();
        {
            let reactant = not_evaluated.reactant.as_mut().unwrap();
            reactant.return_diagnostics.status = CseDiagnosticStatus::NotEvaluated;
            reactant.capture_cm3_s = f64::NAN;
        }
        assert!(reactant_yields(&not_evaluated).unwrap().is_err());

        let mut no_wells = rates.clone();
        no_wells.wells.clear();
        no_wells.well_to_well_s_inv.clear();
        no_wells.well_to_bimolecular_s_inv.clear();
        {
            let reactant = no_wells.reactant.as_mut().unwrap();
            reactant.to_well_cm3_s.clear();
            reactant.return_diagnostics.status = CseDiagnosticStatus::Accepted;
            reactant.capture_cm3_s = f64::INFINITY;
        }
        assert!(reactant_yields(&no_wells).unwrap().is_err());
    }

    // ---- Projection of a prepared distribution (G13 eqs. 13, 14, 24, 37-41) ----

    #[test]
    fn the_projection_of_the_reactant_shape_gives_the_reactant_rows_per_capture() {
        // F = k_(->R) f0 / sum k_(->R) f0 has amplitudes c = p^(R)/sum k f0, so the species populations are k_(R->i)/k_c
        // (eq. 28) and the prompt yields k_(R->mu)/k_c (eq. 21).
        use crate::masterequation::chemical_activation_sources::thermal_entrance_source;
        use crate::masterequation::chemical_activation_steady_state::project_source;
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let kt = KB_CM * conditions().temperature_kelvin;
        let f = thermal_entrance_source(&network, &[(0, 0)], kt).unwrap();
        let on_states = project_source(&op, &f).unwrap().on_states;
        let k_c = 3.0e-11;
        let rates = phenomenological_rate_coefficients_with_sources(
            &network,
            &op,
            Some(("R", k_c)),
            &[],
            &[("thermal R", on_states)],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();
        let reactant = rates.reactant.as_ref().unwrap();
        let projection = &rates.source_projections[0];
        assert_eq!(projection.name, "thermal R");
        for i in 0..rates.wells.len() {
            assert!((projection.species_populations[i] / (reactant.to_well_cm3_s[i] / k_c) - 1.0).abs() < 1e-9, "{i}");
        }
        let r = rates.bimolecular.iter().position(|b| b == "R").unwrap();
        for mu in (0..rates.bimolecular.len()).filter(|&mu| mu != r) {
            let expected = reactant.to_bimolecular_cm3_s[mu] / k_c;
            assert!((projection.prompt_bimolecular[mu] - expected).abs() <= 1e-9 * expected.abs() + 1e-300, "{mu}");
        }
    }

    #[test]
    fn projected_species_and_prompt_yields_reproduce_the_steady_state_yields_of_a_hot_source() {
        // The pulse identity Y_x = k_x^T J^-1 F (exact with all eigenpairs): the prompt yields plus the species
        // populations times their thermal fates (absorbing chain of the rate coefficients).
        use crate::masterequation::chemical_activation_driver::{run_chemical_activation, ChemicalActivationRun, SourceSpecification};
        use crate::masterequation::chemical_activation_steady_state::{project_source, LinearSolver};
        use crate::masterequation::prepared_distributions::{gaussian, EnergyReference, Representation};
        let network = reactant_and_product_network();
        let op = assemble_operator(&network, &conditions(), &final_options()).unwrap();
        let hot = gaussian(&network, 0, 3300.0, 150.0, Representation::Density, EnergyReference::AboveWellGround).unwrap();
        let on_states = project_source(&op, &hot.mass).unwrap().on_states;
        let rates = phenomenological_rate_coefficients_with_sources(
            &network,
            &op,
            Some(("R", 3.0e-11)),
            &[],
            &[("hot", on_states)],
            EigenSolver::FullDecomposition,
            &CseMerging::default(),
        )
        .unwrap();
        let projection = &rates.source_projections[0];
        let fates = reactant_yields(&rates).unwrap().unwrap().well_fates;
        let mut zero_net = rates.clone();
        let reactant = zero_net.reactant.as_mut().unwrap();
        reactant.to_well_cm3_s.iter_mut().for_each(|x| *x = 0.0);
        reactant.to_bimolecular_cm3_s.iter_mut().for_each(|x| *x = 0.0);
        let mut zero_loss = rates.clone();
        zero_loss.well_to_well_s_inv.iter_mut().flatten().for_each(|x| *x = 0.0);
        zero_loss.well_to_bimolecular_s_inv.iter_mut().flatten().for_each(|x| *x = 0.0);
        for candidate in [&zero_net, &zero_loss] {
            let yields = reactant_yields(candidate).unwrap().unwrap();
            assert_eq!(yields.diagnostics.status, CseDiagnosticStatus::InvalidRegime);
            assert!(yields.diagnostics.chain_inverse.is_none());
            assert!(yields.prompt_branching.is_empty() && yields.well_fates.is_empty() && yields.total.is_empty());
            assert!(!yields.warnings.is_empty());
        }

        let run = ChemicalActivationRun {
            temperatures_kelvin: vec![conditions().temperature_kelvin],
            pressures_torr: vec![conditions().pressure_torr],
            options: final_options(),
            solver: LinearSolver::BandedCholesky,
            source: SourceSpecification::Fixed(hot.mass.clone()),
            tolerance: 1e-8,
        };
        let steady = run_chemical_activation(&network, &run).unwrap().remove(0).result;
        for (x, name) in rates.bimolecular.iter().enumerate() {
            let expected: f64 = if let Some(well) = name.strip_prefix("escape(").and_then(|n| n.strip_suffix(')')) {
                steady.wells.iter().find(|w| w.name == well).unwrap().bimolecular_sink_yield
            } else {
                steady.channels.iter().filter(|c| matches!(&c.destination, ChannelDestination::Products { name: n } if n == name)).map(|c| c.flux).sum()
            };
            let cse = projection.prompt_bimolecular[x]
                + (0..rates.wells.len()).map(|i| projection.species_populations[i] * fates[i][x]).sum::<f64>();
            assert!((cse - expected).abs() < 1e-7 * expected.max(1e-3), "{name}: CSE {cse:e} vs steady state {expected:e}");
        }
    }

    #[test]
    fn a_projection_that_loses_population_or_turns_negative_is_flagged() {
        // With all eigenpairs, sum_g n_g + sum_nu prompt_nu = sum F exactly (reports/nonthermal_sources_design.md,
        // Section 12.2); a deviation or a negative part is rounding amplified by the back transformation (Frankcombe,
        // Smith 2003).
        assert!(projection_warnings("ok", &[0.6, 0.3], &[0.1], 1.0, false).is_empty());
        let lost = projection_warnings("lost", &[0.6, 0.3], &[0.05], 1.0, false);
        assert!(lost.len() == 1 && lost[0].contains("'lost'") && lost[0].contains("sum"), "{lost:?}");
        // Negative parts are physical: a preparation colder than the steady state forms its products later than the
        // species of the CSE description, which decay from t = 0 (a negative prompt yield, species > 1; the incubation).
        assert!(projection_warnings("cold", &[1.0002], &[-0.0002], 1.0, false).is_empty());
        // With a bimolecular group the sum is not complete and is not checked.
        assert!(projection_warnings("group", &[0.6, 0.3], &[0.05], 1.0, true).is_empty());
    }
}
