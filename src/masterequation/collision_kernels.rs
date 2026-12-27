//! Collisional energy-transfer kernels of the energy-grained master equation.
//!
//! The kernels return transition probabilities per event, P(t|j) for an event that takes a
//! molecule from grain j to grain t, on the grid of one well (grain 0 = well bottom). All obey
//! detailed balance exactly, P(t|j) f_j = P(j|t) f_t, where f is the canonical grain Boltzmann weight.
//! Legacy wrappers use f_i = rho_i exp(-E_i/kT) at grain centers; the `with_log_weights` forms accept
//! fine-cell sums on the same absolute energy scale:
//!
//! - Exponential down: P(t|j) ∝ exp(-(E_j - E_t)/<dE_down>) for t <= j, activating probabilities from
//!   detailed balance, normalization by back substitution from the top grain (Robertson, Comprehensive
//!   Chemical Kinetics 43 (2019), eqs. 4.4, 4.7, 4.11, 4.16), from the top grain down. Where the back
//!   substitution fails (sparse states at low energy, Robertson 2019, p. 294), the failing grain and all
//!   grains below it form a reservoir: one thermalized state in the master equation, as the reservoir
//!   state of MESMER (manual, Sec. 14.2.1). The kernel keeps the normalization of every grain above, and
//!   their transitions into reservoir grains; it gives no transitions out of reservoir grains (activation
//!   from the reservoir follows by detailed balance in the operator). Their number is `reservoir_grains`.
//! - MESS exponential: the default MESS pair normalization, with a continuous-time generator on
//!   every grain. The event frequency is the collision frequency times a uniformization factor.
//! - Stepladder: steps of size dE_SL between grains i and i+n, P(i+n|i) = A/(1+A),
//!   P(i|i+n) = 1 - P(i+n|i), A = f_{i+n}/f_i. At grain centers this is
//!   (rho_{i+n}/rho_i) exp(-dE_SL/kT) (Olzmann, Gebhardt, Scherzer, Int. J. Chem. Kinet. 23, 825 (1991),
//!   eqs. 13-18).

/// Transition probabilities per event on one well. Multiply the
/// physical collision frequency by `frequency_scale` for assembly.
#[derive(Debug, Clone)]
pub struct CollisionKernel {
    /// For each source grain j: (target grain t, P(t|j)) for all t != j with P(t|j) > 0.
    pub transitions: Vec<Vec<(usize, f64)>>,
    /// Elastic (no change) probability P(j|j) for each source grain.
    pub elastic: Vec<f64>,
    /// Stepladder step in grains (stepladder only, 0 otherwise).
    pub step_grains: usize,
    /// Multiply the physical collision frequency by this dimensionless
    /// factor when using the probability matrix. Unity for fixed-frequency
    /// kernels. See `mess_exponential_kernel` for uniformization.
    pub frequency_scale: f64,
    /// Exponential down: the grains 0 .. reservoir_grains form the reservoir, because eq. 4.16 cannot be
    /// satisfied at the highest of them; they have no transitions here (and P(j|j) = 0). 0 when eq. 4.16
    /// holds at every grain.
    pub reservoir_grains: usize,
}

/// Upper bound on stored off-diagonal entries per kernel (about 160 MiB for the entries alone).
const MAX_KERNEL_TRANSITION_ENTRIES: usize = 10_000_000;
const KERNEL_ROW_TOLERANCE: f64 = 1.0e-9;

fn checked_band(n: usize, band: usize) -> usize {
    band.max(1).min(n.saturating_sub(1))
}

/// Check the off-diagonal storage bound before allocating any grid-sized kernel workspace.
fn check_kernel_budget(n: usize, band: usize) -> Result<(), String> {
    let mut entries = 0_usize;
    for j in 0..n {
        let lowest = j.saturating_sub(band);
        let highest = j.saturating_add(band).min(n - 1);
        entries = entries
            .checked_add(highest - lowest)
            .ok_or("Collision kernel: transition-entry count overflow.")?;
        if entries > MAX_KERNEL_TRANSITION_ENTRIES {
            return Err(format!(
                "Collision kernel: more than {MAX_KERNEL_TRANSITION_ENTRIES} transition entries requested."
            ));
        }
    }
    Ok(())
}

fn empty_transitions(n: usize) -> Result<Vec<Vec<(usize, f64)>>, String> {
    let mut transitions = Vec::new();
    transitions
        .try_reserve_exact(n)
        .map_err(|e| format!("Collision kernel: cannot allocate {n} source rows: {e}"))?;
    transitions.resize_with(n, Vec::new);
    Ok(transitions)
}

/// Reject invalid probabilities and non-normalized rows before a kernel reaches operator assembly.
fn validate_kernel(kernel: CollisionKernel) -> Result<CollisionKernel, String> {
    let n = kernel.elastic.len();
    if !kernel.frequency_scale.is_finite() || kernel.frequency_scale < 1.0 {
        return Err("Collision kernel: invalid event frequency multiplier.".into());
    }
    if kernel.transitions.len() != n || kernel.reservoir_grains > n {
        return Err("Collision kernel: inconsistent internal dimensions.".into());
    }
    for source in 0..n {
        if source < kernel.reservoir_grains {
            if kernel.elastic[source] != 0.0 || !kernel.transitions[source].is_empty() {
                return Err(format!("Collision kernel: invalid reservoir row {source}."));
            }
            continue;
        }
        let mut total = kernel.elastic[source];
        if !total.is_finite() || !(0.0..=1.0).contains(&total) {
            return Err(format!(
                "Collision kernel: invalid elastic probability at grain {source}: {total}."
            ));
        }
        for &(target, probability) in &kernel.transitions[source] {
            if target >= n
                || target == source
                || !probability.is_finite()
                || probability <= 0.0
                || probability > 1.0
            {
                return Err(format!(
                    "Collision kernel: invalid probability P({target}|{source}) = {probability}."
                ));
            }
            total += probability;
        }
        if !total.is_finite() || (total - 1.0).abs() > KERNEL_ROW_TOLERANCE {
            return Err(format!(
                "Collision kernel: row {source} is not normalized (sum {total})."
            ));
        }
    }
    Ok(kernel)
}

/// Full-grid exponential transfer for a single bath, using the default (no
/// energy-relaxation flags) convention of MESS, Well::_set_kernel. MarXus
/// numbers grains from low to high energy. For upper grain h, lower grain l,
/// d = (h-l) dE, and canonical weights F, the two rates in units of the
/// Lennard-Jones frequency are
///
/// ```text
/// a(l <- h) = exp(-d/alpha) / D_h
/// a(h <- l) = a(l <- h) F_h/F_l
/// D_h = 1 + sum_{l<h} exp(-d/alpha) (1 + F_h/F_l).
/// ```
///
/// Only positive gaps strictly below the cutoff are included. Energies,
/// alpha and dE are in cm^-1. F is computed by the same grain model as
/// the chemical fluxes. The overall scale of F cancels. Pair normalization
/// conserves equilibrium flux even when a sparsely populated bottom grain
/// is reactive. No grains are dropped, grouped or assumed equilibrated.
///
/// Because each upper grain provides its own denominator, the sum leaving
/// a given grain can exceed one. These are continuous-time rates. To keep
/// the shared probability interface, uniformize with one common factor
/// s = max(1, max_j sum_{i!=j} a(i <- j)). Use P(i|j)=a(i <- j)/s and
/// P(j|j)=1-sum_{i!=j}P(i|j). Assembly uses s*omega, giving precisely
/// omega*a and leaving the physical collision frequency unchanged. Scaling
/// each source individually would destroy detailed balance.
pub(super) fn mess_exponential_kernel(
    log_weight: &[f64],
    grain_width: f64,
    mean_down_cm1: f64,
    band: usize,
) -> Result<CollisionKernel, String> {
    let n = log_weight.len();
    let step = grain_width / mean_down_cm1;
    if n == 0 || log_weight.iter().any(|w| !w.is_finite())
        || !grain_width.is_finite() || grain_width <= 0.0
        || !mean_down_cm1.is_finite() || mean_down_cm1 <= 0.0
        || !step.is_finite() || step <= 0.0
    {
        return Err("MESS exponential kernel: invalid thermal weights, grain spacing or energy-transfer scale.".into());
    }
    let band = band.min(n - 1);
    check_kernel_budget(n, band)?;
    let mut transitions = empty_transitions(n)?;
    for h in 1..n {
        let low = h.saturating_sub(band);
        // Work in logarithms. A large density ratio near the well bottom
        // can overflow even though both final coefficients are bounded.
        let pair = |l: usize| {
            let down = -((h - l) as f64) * step;
            (down, down + (log_weight[h] - log_weight[l]))
        };
        let offset = (low..h).map(|l| pair(l).1).fold(0.0, f64::max);
        let mut sum = (-offset).exp();
        for l in low..h {
            let (down, up) = pair(l);
            sum += (down - offset).exp() + (up - offset).exp();
        }
        if !sum.is_finite() || sum <= 0.0 {
            return Err(format!("MESS exponential kernel: invalid normalization at grain {h}."));
        }
        for l in low..h {
            let (down, up) = pair(l);
            let d = (down - offset).exp() / sum;
            let u = (up - offset).exp() / sum;
            if d <= 0.0 || u <= 0.0 || !d.is_finite() || !u.is_finite() {
                return Err(format!("MESS exponential kernel: unrepresentable transition between grains {l} and {h}."));
            }
            transitions[h].push((l, d));
            transitions[l].push((h, u));
        }
    }
    let mut elastic: Vec<f64> = transitions.iter().map(|row| row.iter().map(|&(_, a)| a).sum()).collect();
    let frequency_scale = elastic.iter().copied().fold(1.0, f64::max);
    for (row, loss) in transitions.iter_mut().zip(&mut elastic) {
        for (_, probability) in row {
            *probability /= frequency_scale;
        }
        *loss = (frequency_scale - *loss) / frequency_scale;
    }
    validate_kernel(CollisionKernel { transitions, elastic, step_grains: 0, reservoir_grains: 0, frequency_scale })
}

/// Exponential-down kernel using legacy grain-center Boltzmann weights.
pub fn exponential_down_kernel(
    rho: &[f64],
    grain_width: f64,
    mean_down_cm1: f64,
    kt_cm1: f64,
    band: usize,
) -> Result<CollisionKernel, String> {
    if !kt_cm1.is_finite() || kt_cm1 <= 0.0 {
        return Err("Exponential-down kernel: kT must be positive and finite.".into());
    }
    if rho.iter().any(|r| !(*r > 0.0) || !r.is_finite()) {
        return Err("Exponential-down kernel: the density of states must be positive and finite in every grain.".into());
    }
    let log_weight: Vec<f64> = rho
        .iter()
        .enumerate()
        .map(|(i, rho)| rho.ln() - i as f64 * grain_width / kt_cm1)
        .collect();
    exponential_down_kernel_with_log_weights(rho, &log_weight, grain_width, mean_down_cm1, band)
}

/// Exponential-down kernel using canonical grain Boltzmann weights `w_g`.
/// Activating detailed-balance ratios are `(w_t/w_j) beta^(t-j)`, so fine-cell sums can be used
/// without assuming that every cell in a grain has the same energy.
pub fn exponential_down_kernel_with_log_weights(
    rho: &[f64],
    log_weight: &[f64],
    grain_width: f64,
    mean_down_cm1: f64,
    band: usize,
) -> Result<CollisionKernel, String> {
    let n = rho.len();
    if n == 0 {
        return Err("Exponential-down kernel: empty energy grid.".into());
    }
    if !grain_width.is_finite() || !mean_down_cm1.is_finite() || grain_width <= 0.0 || mean_down_cm1 <= 0.0 {
        return Err("Exponential-down kernel: grain width and <dE_down> must be positive and finite.".into());
    }
    if rho.iter().any(|r| !(*r > 0.0) || !r.is_finite()) {
        return Err("Exponential-down kernel: the density of states must be positive and finite in every grain.".into());
    }
    if log_weight.len() != n || log_weight.iter().any(|w| !w.is_finite()) {
        return Err("Exponential-down kernel: invalid grain Boltzmann weights.".into());
    }

    let log_beta = -grain_width / mean_down_cm1;
    if !log_beta.is_finite() {
        return Err("Exponential-down kernel: non-finite energy-transfer exponent.".into());
    }
    let band = checked_band(n, band);
    check_kernel_budget(n, band)?;

    // For sparse states near the well bottom the activating probabilities of eq. 4.11 can exceed the
    // available normalization, and the back substitution of eq. 4.16 has no positive solution; Robertson
    // (2019, p. 294) traces this to the sparsity of the states, not to numerical error. The back substitution
    // runs from the top; the grains above the first failure keep their normalization (it needs the higher
    // grains only), and the failing grain and all grains below form the reservoir (MESMER manual,
    // Sec. 14.2.1: "a collection of grains that are represented with one grain because we assume that these
    // grains are always thermalized").
    let (transitions, elastic, failed) = normalize_exponential_down(rho, log_weight, log_beta, band)?;
    let reservoir_grains = failed.map_or(0, |j| j + 1);
    if reservoir_grains >= n {
        return Err(format!(
            "Exponential-down normalization (Robertson 2019, eq. 4.16) fails at the top grain {}: the activating \
             probabilities exceed 1 at every grain of the well.",
            n - 1
        ));
    }
    validate_kernel(CollisionKernel { transitions, elastic, step_grains: 0, reservoir_grains, frequency_scale: 1.0 })
}

/// Back substitution of the normalization conditions (Robertson 2019, eq. 4.16) from the top grain down.
/// Returns the transitions and elastic probabilities of every grain above the first grain at which the
/// activating probabilities alone reach 1, and that grain (None if eq. 4.16 holds everywhere); the grains
/// from it down have no transitions.
fn normalize_exponential_down(
    rho: &[f64],
    log_weight: &[f64],
    log_beta: f64,
    band: usize,
) -> Result<(Vec<Vec<(usize, f64)>>, Vec<f64>, Option<usize>), String> {
    let n = rho.len();

    // A_j is the elastic/deactivating normalization of Robertson eq. 4.7. In Boltzmann-weight form,
    // eq. 4.16 is A_j sum_{t<=j} beta^(j-t) + sum_{t>j} A_t (w_t/w_j) beta^(t-j) = 1.
    // It is upper triangular and solved from the top down. Logarithmic A values and log-sum-exp
    // activating sums avoid overflow in weight ratios and normalization reciprocals.
    let mut log_a = vec![f64::NEG_INFINITY; n];
    let mut transitions = empty_transitions(n)?;
    let mut elastic = vec![0.0; n];

    for j in (0..n).rev() {
        let lowest_target = j.saturating_sub(band);
        let highest_target = j.saturating_add(band).min(n - 1);

        // Deactivating part including the elastic term (t = j): sum_{t<=j} beta^(j-t).
        let mut down_sum = 1.0;
        for t in lowest_target..j {
            down_sum += ((j - t) as f64 * log_beta).exp();
        }
        if !down_sum.is_finite() || down_sum < 1.0 {
            return Err(format!("Exponential-down kernel: invalid deactivating sum at grain {j}."));
        }

        let mut up = Vec::new();
        up.try_reserve_exact(highest_target.saturating_sub(j))
            .map_err(|e| format!("Exponential-down kernel: cannot allocate activating row {j}: {e}"))?;
        let mut max_log_up = f64::NEG_INFINITY;
        for t in (j + 1)..=highest_target {
            if !log_a[t].is_finite() {
                return Err(format!("Exponential-down kernel: invalid normalization at grain {t}."));
            }
            let log_p = log_a[t] + log_weight[t] - log_weight[j] + (t - j) as f64 * log_beta;
            if log_p.is_nan() || log_p == f64::INFINITY {
                return Err(format!("Exponential-down kernel: invalid activating probability at grain {j}."));
            }
            max_log_up = max_log_up.max(log_p);
            up.push((t, log_p));
        }

        let log_up_sum = if max_log_up == f64::NEG_INFINITY {
            f64::NEG_INFINITY
        } else {
            let scaled_sum = up
                .iter()
                .map(|(_, log_p)| (log_p - max_log_up).exp())
                .sum::<f64>();
            max_log_up + scaled_sum.ln()
        };
        if log_up_sum >= 0.0 {
            return Ok((transitions, elastic, Some(j)));
        }

        let up_sum = log_up_sum.exp();
        let log_remaining = (-up_sum).ln_1p();
        log_a[j] = log_remaining - down_sum.ln();
        if !log_a[j].is_finite() || log_a[j] > 0.0 {
            return Err(format!("Exponential-down kernel: invalid normalization at grain {j}."));
        }
        elastic[j] = log_a[j].exp();

        let mut list = Vec::new();
        list.try_reserve_exact(highest_target - lowest_target)
            .map_err(|e| format!("Exponential-down kernel: cannot allocate transition row {j}: {e}"))?;
        for t in lowest_target..j {
            let probability = (log_a[j] + (j - t) as f64 * log_beta).exp();
            if probability > 0.0 {
                list.push((t, probability));
            }
        }
        for &(t, log_p) in &up {
            let probability = log_p.exp();
            if probability > 0.0 {
                list.push((t, probability));
            }
        }
        transitions[j] = list;
    }

    Ok((transitions, elastic, None))
}

/// Stepladder kernel using legacy grain-center Boltzmann weights.
pub fn stepladder_kernel(
    rho: &[f64],
    grain_width: f64,
    step_cm1: f64,
    kt_cm1: f64,
) -> Result<CollisionKernel, String> {
    if !kt_cm1.is_finite() || kt_cm1 <= 0.0 {
        return Err("Stepladder kernel: kT must be positive and finite.".into());
    }
    if rho.iter().any(|r| !(*r > 0.0) || !r.is_finite()) {
        return Err("Stepladder kernel: the density of states must be positive and finite in every grain.".into());
    }
    let log_weight: Vec<f64> = rho
        .iter()
        .enumerate()
        .map(|(i, rho)| rho.ln() - i as f64 * grain_width / kt_cm1)
        .collect();
    stepladder_kernel_with_log_weights(rho, &log_weight, grain_width, step_cm1)
}

/// Stepladder kernel using canonical grain Boltzmann weights. The upward detailed-balance
/// ratio is simply `w_(i+n)/w_i`, including any fine-cell energy variation within the grains.
pub fn stepladder_kernel_with_log_weights(
    rho: &[f64],
    log_weight: &[f64],
    grain_width: f64,
    step_cm1: f64,
) -> Result<CollisionKernel, String> {
    let n = rho.len();
    if n == 0 {
        return Err("Stepladder kernel: empty energy grid.".into());
    }
    if !grain_width.is_finite() || !step_cm1.is_finite() || grain_width <= 0.0 || step_cm1 <= 0.0 {
        return Err("Stepladder kernel: grain width and step must be positive and finite.".into());
    }
    if rho.iter().any(|r| !(*r > 0.0) || !r.is_finite()) {
        return Err("Stepladder kernel: the density of states must be positive and finite in every grain.".into());
    }
    if log_weight.len() != n || log_weight.iter().any(|w| !w.is_finite()) {
        return Err("Stepladder kernel: invalid grain Boltzmann weights.".into());
    }

    // The step dE_SL couples grain i with grain i+n, n = dE_SL/dE, rounded to whole grains.
    let step_grains = (step_cm1 / grain_width).round();
    if !step_grains.is_finite() || step_grains < 1.0 {
        return Err(format!(
            "Stepladder kernel: the step {step_cm1} cm-1 is smaller than one grain ({grain_width} cm-1)."
        ));
    }
    if step_grains >= n as f64 || step_grains > usize::MAX as f64 {
        return Err("Stepladder kernel: the step must be smaller than the energy grid.".into());
    }
    let step = step_grains as usize;
    let step_energy = step as f64 * grain_width;
    if !step_energy.is_finite() {
        return Err("Stepladder kernel: non-finite step energy.".into());
    }
    let entries = 2_usize
        .checked_mul(n.saturating_sub(step))
        .ok_or("Stepladder kernel: transition-entry count overflow.")?;
    if n > MAX_KERNEL_TRANSITION_ENTRIES || entries > MAX_KERNEL_TRANSITION_ENTRIES {
        return Err(format!(
            "Stepladder kernel: more than {MAX_KERNEL_TRANSITION_ENTRIES} transition entries requested."
        ));
    }

    let mut transitions = empty_transitions(n)?;
    let mut out_probability = vec![0.0; n];

    // Olzmann et al. (1991), eqs. 16-18: P_up = A/(1+A), P_down = 1-P_up, with
    // ln A = ln w_(i+n) - ln w_i. The logistic forms below avoid overflow in A.
    for i in 0..n.saturating_sub(step) {
        let log_a = log_weight[i + step] - log_weight[i];
        if !log_a.is_finite() {
            return Err(format!("Stepladder kernel: non-finite detailed-balance ratio at grain {i}."));
        }
        let p_up = if log_a >= 0.0 {
            1.0 / (1.0 + (-log_a).exp())
        } else {
            let a = log_a.exp();
            a / (1.0 + a)
        };
        let p_down = 1.0 - p_up;
        if p_up > 0.0 {
            transitions[i].push((i + step, p_up));
        }
        if p_down > 0.0 {
            transitions[i + step].push((i, p_down));
        }
        out_probability[i] += p_up;
        out_probability[i + step] += p_down;
    }

    let mut elastic = vec![0.0; n];
    for (i, &out) in out_probability.iter().enumerate() {
        // Interior grains can have two incident steps. If their sum exceeds one, the approximate
        // stepladder completeness assumption is invalid; do not hide it by clamping or renormalizing.
        if !out.is_finite() || out < 0.0 || out > 1.0 + 1.0e-12 {
            return Err(format!(
                "Stepladder kernel: outgoing probability at grain {i} is {out}, outside [0, 1]."
            ));
        }
        elastic[i] = if out > 1.0 { 0.0 } else { 1.0 - out };
    }
    validate_kernel(CollisionKernel {
        transitions,
        elastic,
        step_grains: step,
        frequency_scale: 1.0,
        reservoir_grains: 0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const KT: f64 = 0.695_034_76 * 500.0;

    fn boltzmann(rho: &[f64], d_e: f64) -> Vec<f64> {
        (0..rho.len()).map(|i| rho[i] * (-(i as f64) * d_e / KT).exp()).collect()
    }

    fn probability(kernel: &CollisionKernel, target: usize, source: usize) -> f64 {
        if target == source {
            return kernel.elastic[source];
        }
        kernel.transitions[source]
            .iter()
            .find(|(t, _)| *t == target)
            .map(|(_, p)| *p)
            .unwrap_or(0.0)
    }

    fn assert_detailed_balance(kernel: &CollisionKernel, f: &[f64]) {
        for j in 0..f.len() {
            for &(t, p) in &kernel.transitions[j] {
                let lhs = p * f[j];
                let rhs = probability(kernel, j, t) * f[t];
                assert!(
                    ((lhs - rhs) / lhs.max(rhs)).abs() < 1e-12,
                    "detailed balance violated for {j}->{t}: {lhs:e} vs {rhs:e}"
                );
            }
        }
    }

    fn assert_log_detailed_balance(kernel: &CollisionKernel, log_weight: &[f64], first: usize) {
        for j in first..log_weight.len() {
            let row_total = kernel.elastic[j] + kernel.transitions[j].iter().map(|(_, p)| p).sum::<f64>();
            assert!((row_total - 1.0).abs() < 1.0e-10, "grain {j}: row sum {row_total}");
            for &(t, p) in &kernel.transitions[j] {
                if t < first || p == 0.0 {
                    continue;
                }
                let reverse = probability(kernel, j, t);
                assert!(reverse > 0.0, "missing reverse transition {t}->{j}");
                let lhs = p.ln() + log_weight[j];
                let rhs = reverse.ln() + log_weight[t];
                assert!(
                    (lhs - rhs).abs() < 1.0e-9,
                    "log detailed balance violated for {j}->{t}: {lhs} vs {rhs}"
                );
            }
        }
    }

    /// With exp(-dE/alpha) = 1/2 and F = (1,16,64), the two
    /// upper-grain denominators are 19/2 and 79/4. The total upward
    /// rate out of the bottom exceeds the collision frequency. A
    /// per-row normalization would fail this independent analytic test.
    #[test]
    fn mess_transfer_recovers_pair_rates_and_is_invariant_to_a_log_offset() {
        let f = [1_f64, 16., 64.];
        let step = 10. / std::f64::consts::LN_2;
        for offset in [0., 1200., -1200.] {
            let weights = f.map(|v| v.ln() + offset);
            let k = mess_exponential_kernel(&weights, 10., step, usize::MAX).unwrap();
            assert_eq!(k.reservoir_grains, 0);
            assert!((k.frequency_scale - 16. / 19. - 64. / 79.).abs() < 1e-12);
            for (to, from, expected) in [(0, 1, 1. / 19.), (1, 0, 16. / 19.),
                (0, 2, 1. / 79.), (2, 0, 64. / 79.), (1, 2, 2. / 79.), (2, 1, 8. / 79.)] {
                assert!((probability(&k, to, from) * k.frequency_scale - expected).abs() < 1e-12);
            }
            assert_detailed_balance(&k, &f);
            assert_log_detailed_balance(&k, &weights, 0);
        }
        let one = mess_exponential_kernel(&[0.], 10., step, 0).unwrap();
        assert_eq!(one.elastic, [1.]);
        let short = mess_exponential_kernel(&f.map(f64::ln), 10., step, 1).unwrap();
        assert_eq!(probability(&short, 2, 0), 0.);
        assert!((probability(&short, 2, 1) * short.frequency_scale - 4. / 7.).abs() < 1e-14);
    }

    /// Avoid silent loss of the reverse rate at the floating point limit.
    /// A large common energy zero is fine but an unrepresentable physical
    /// rate, an empty density, or a nonphysical width is an error.
    #[test]
    fn mess_transfer_rejects_nonfinite_inputs_and_underflow() {
        for weights in [&[][..], &[f64::INFINITY], &[f64::NAN], &[0., 1000.], &[1000., 0.]] {
            assert!(mess_exponential_kernel(weights, 10., 200., 1).is_err());
        }
        for width in [-1., 0., f64::NAN, f64::INFINITY] {
            assert!(mess_exponential_kernel(&[0., 2.], width, 200., 1).is_err());
            assert!(mess_exponential_kernel(&[0., 2.], 10., width, 1).is_err());
        }
    }

    #[test]
    fn exponential_down_lumps_the_grains_from_the_first_failure_down_into_a_reservoir() {
        // Steeply rising density of states at the well bottom, where the back substitution of eq. 4.16 fails
        // (at grain 18). As the reservoir state of MESMER (manual, Sec. 14.2.1): the normalization from the
        // top is kept for every grain above the failure, and the failing grain and all grains below it form
        // the reservoir, which the operator treats as one thermalized state. The kernel gives no transitions
        // out of reservoir grains; the transitions of the grains above, including those into reservoir
        // grains, are those of eq. 4.16 on the complete grid.
        let (d_e, alpha, band) = (20.0, 166.4, 20);
        let rho: Vec<f64> = (0..60).map(|i| (1.0 + 0.05 * i as f64).powi(10)).collect();
        let n = rho.len();
        let kernel = exponential_down_kernel(&rho, d_e, alpha, KT, band).unwrap();

        // Independent: eq. 4.16 from the top grain down to the first failure.
        let b = (-d_e / alpha).exp();
        let g = (-d_e / KT).exp();
        let mut a = vec![0.0; n];
        let mut failed = None;
        for j in (0..n).rev() {
            let down: f64 = (j.saturating_sub(band)..=j).map(|t| b.powi((j - t) as i32)).sum();
            let up: f64 = (j + 1..(j + band + 1).min(n)).map(|t| a[t] * rho[t] / rho[j] * (b * g).powi((t - j) as i32)).sum();
            if up >= 1.0 {
                failed = Some(j);
                break;
            }
            a[j] = (1.0 - up) / down;
        }
        let first = failed.expect("eq. 4.16 fails for this density") + 1;
        assert_eq!(first, 19);
        assert_eq!(kernel.reservoir_grains, first);

        for j in 0..first {
            assert!(kernel.transitions[j].is_empty() && kernel.elastic[j] == 0.0, "grain {j} is in the reservoir");
        }
        for j in first..n {
            let total = kernel.elastic[j] + kernel.transitions[j].iter().map(|(_, p)| p).sum::<f64>();
            assert!((total - 1.0).abs() < 1e-12, "grain {j}: sum_t P(t|j) = {total}");
            for t in j.saturating_sub(band)..(j + band + 1).min(n) {
                let expected = if t <= j { a[j] * b.powi((j - t) as i32) } else { a[t] * rho[t] / rho[j] * (b * g).powi((t - j) as i32) };
                let got = probability(&kernel, t, j);
                assert!(((got - expected) / expected).abs() < 1e-12, "P({t}|{j}) = {got}, expected {expected}");
            }
        }
        // Detailed balance between the grains above the reservoir.
        let f = boltzmann(&rho, d_e);
        for j in first..n {
            for &(t, p) in kernel.transitions[j].iter().filter(|&&(t, _)| t >= first) {
                let (lhs, rhs) = (p * f[j], probability(&kernel, j, t) * f[t]);
                assert!(((lhs - rhs) / lhs.max(rhs)).abs() < 1e-12, "detailed balance {j}->{t}");
            }
        }
    }

    #[test]
    fn exponential_down_reduces_to_unscaled_back_substitution_for_smooth_densities() {
        // Slowly rising density: no reduction; probabilities must equal Robertson eq. 4.16 solved
        // independently here: A_j from back substitution, P(t|j) = A_j b^(j-t) (t <= j) and
        // A_t (rho_t/rho_j) b^(t-j) g^(t-j) (t > j), b = exp(-dE/<dE_down>), g = exp(-dE/kT).
        let d_e = 20.0;
        let alpha = 200.0;
        let band = 30;
        let n = 80;
        // rho(i + n_ref)/rho(i) = exp(0.002 dE n_ref) = exp(0.64) = 1.9 < 3 (n_ref = 16): no reduction.
        let rho: Vec<f64> = (0..n).map(|i| (0.002 * i as f64 * d_e).exp()).collect();
        let kernel = exponential_down_kernel(&rho, d_e, alpha, KT, band).unwrap();
        assert_eq!(kernel.reservoir_grains, 0);

        let b = (-d_e / alpha).exp();
        let g = (-d_e / KT).exp();
        let mut a = vec![0.0; n];
        for j in (0..n).rev() {
            let down: f64 = (j.saturating_sub(band)..=j).map(|t| b.powi((j - t) as i32)).sum();
            let up: f64 = (j + 1..(j + band + 1).min(n))
                .map(|t| a[t] * rho[t] / rho[j] * (b * g).powi((t - j) as i32))
                .sum();
            a[j] = (1.0 - up) / down;
        }
        for j in 0..n {
            for t in j.saturating_sub(band)..(j + band + 1).min(n) {
                let expected = if t <= j {
                    a[j] * b.powi((j - t) as i32)
                } else {
                    a[t] * rho[t] / rho[j] * (b * g).powi((t - j) as i32)
                };
                let got = probability(&kernel, t, j);
                assert!(((got - expected) / expected).abs() < 1e-12, "P({t}|{j}) = {got}, expected {expected}");
            }
        }
    }

    // Density of states rising steeply from the well bottom (rho(i + 9)/rho(i) > 3 for the first grains),
    // for which the back substitution of eq. 4.16 nevertheless succeeds at every grain.
    fn steep_but_normalizable_density() -> Vec<f64> {
        (0..120).map(|i| (1.0 + i as f64 * 38.0 / 2000.0).powi(10)).collect()
    }

    #[test]
    fn exponential_down_uses_plain_back_substitution_wherever_it_succeeds() {
        // No low-energy reduction where eq. 4.16 can be solved, however steep the density of states:
        // the probabilities equal eq. 4.16 solved independently here.
        let (d_e, alpha, band) = (38.0, 202.6, 80);
        let rho = steep_but_normalizable_density();
        let n = rho.len();
        let kernel = exponential_down_kernel(&rho, d_e, alpha, KT, band).unwrap();
        assert_eq!(kernel.reservoir_grains, 0);

        let b = (-d_e / alpha).exp();
        let g = (-d_e / KT).exp();
        let mut a = vec![0.0; n];
        for j in (0..n).rev() {
            let down: f64 = (j.saturating_sub(band)..=j).map(|t| b.powi((j - t) as i32)).sum();
            let up: f64 = (j + 1..(j + band + 1).min(n))
                .map(|t| a[t] * rho[t] / rho[j] * (b * g).powi((t - j) as i32))
                .sum();
            a[j] = (1.0 - up) / down;
        }
        for j in 0..n {
            for t in j.saturating_sub(band)..(j + band + 1).min(n) {
                let expected = if t <= j {
                    a[j] * b.powi((j - t) as i32)
                } else {
                    a[t] * rho[t] / rho[j] * (b * g).powi((t - j) as i32)
                };
                let got = probability(&kernel, t, j);
                assert!(((got - expected) / expected).abs() < 1e-12, "P({t}|{j}) = {got}, expected {expected}");
            }
        }
    }

    #[test]
    fn exponential_down_kernel_is_continuous_in_the_mean_energy_transfer() {
        // <dE_down> = 202.6666 and 202.6668 cm-1 on 38 cm-1 grains: 1.5 <dE_down>/dE crosses 8 in between
        // (the integer window of the low-energy reduction would change from 8 to 9 grains there).
        // The smooth dependence changes P(t|j) by about |t - j| dE d<dE_down>/<dE_down>^2 <= 1.2e-5
        // (|t - j| <= 80); no probability may change by more than 1e-4.
        let (d_e, band) = (38.0, 80);
        let rho = steep_but_normalizable_density();
        let below = exponential_down_kernel(&rho, d_e, 202.6666, KT, band).unwrap();
        let above = exponential_down_kernel(&rho, d_e, 202.6668, KT, band).unwrap();
        for j in 0..rho.len() {
            for t in j.saturating_sub(band)..(j + band + 1).min(rho.len()) {
                let (p, q) = (probability(&below, t, j), probability(&above, t, j));
                assert!(((p - q) / p).abs() < 1e-4, "P({t}|{j}) jumps from {p:e} to {q:e}");
            }
        }
    }

    #[test]
    fn stepladder_follows_olzmann_eqs_16_to_18() {
        let d_e = 10.0;
        let step = 190.0; // 19 grains
        let rho: Vec<f64> = (0..200).map(|i| (1.0 + 0.02 * i as f64).powi(12)).collect();
        let kernel = stepladder_kernel(&rho, d_e, step, KT).unwrap();
        assert_eq!(kernel.step_grains, 19);
        let n = 19;
        for i in 0..rho.len() - n {
            let a = rho[i + n] / rho[i] * (-step / KT).exp();
            let up = probability(&kernel, i + n, i);
            let down = probability(&kernel, i, i + n);
            assert!((up - a / (1.0 + a)).abs() < 1e-14, "P({}|{i}) = {up}", i + n);
            assert!((down - (1.0 - up)).abs() < 1e-14, "P({i}|{}) = {down}", i + n);
        }
        // Only steps of exactly n grains occur.
        for j in 0..rho.len() {
            for &(t, _) in &kernel.transitions[j] {
                assert_eq!(t.abs_diff(j), n);
            }
        }
        assert_detailed_balance(&kernel, &boltzmann(&rho, d_e));
    }

    #[test]
    fn stepladder_step_must_cover_at_least_one_grain() {
        let rho = vec![1.0; 10];
        assert!(stepladder_kernel(&rho, 20.0, 5.0, KT).is_err());
    }

    #[test]
    fn extreme_finite_density_ratios_do_not_create_nan_probabilities() {
        let rho = [1.0e-308, 1.0e308];
        let exponential = exponential_down_kernel(&rho, 1.0, 1.0, 1.0, usize::MAX).unwrap();
        assert!(exponential.elastic.iter().all(|p| p.is_finite()));
        assert!(exponential
            .transitions
            .iter()
            .flatten()
            .all(|(_, p)| p.is_finite() && *p >= 0.0 && *p <= 1.0));

        let step = stepladder_kernel(&rho, 1.0, 1.0, 1.0).unwrap();
        assert_eq!(probability(&step, 1, 0), 1.0);
        assert_eq!(probability(&step, 0, 1), 0.0);
        assert!(step.elastic.iter().all(|p| p.is_finite() && *p >= 0.0));
    }

    #[test]
    fn stepladder_rejects_outgoing_probability_above_one() {
        // A_next > A_prev makes the middle grain's incident down + up probability exceed one.
        assert!(stepladder_kernel(&[1.0, 2.0, 8.0], 1.0, 1.0, 1.0).is_err());
        assert!(stepladder_kernel(&[1.0, 2.0], 1.0, f64::NAN, 1.0).is_err());
        assert!(exponential_down_kernel(&[1.0, 2.0], 1.0, f64::INFINITY, 1.0, 1).is_err());
    }

    #[test]
    fn centered_weight_wrappers_reproduce_the_explicit_weighted_kernels() {
        let (d_e, alpha, band) = (20.0, 200.0, 30);
        let rho: Vec<f64> = (0..80).map(|i| (0.002 * i as f64 * d_e).exp()).collect();
        let log_weight: Vec<f64> = rho
            .iter()
            .enumerate()
            .map(|(i, rho)| rho.ln() - i as f64 * d_e / KT)
            .collect();
        let legacy = exponential_down_kernel(&rho, d_e, alpha, KT, band).unwrap();
        let weighted = exponential_down_kernel_with_log_weights(&rho, &log_weight, d_e, alpha, band).unwrap();
        assert_eq!(legacy.reservoir_grains, weighted.reservoir_grains);
        for (a, b) in legacy.elastic.iter().zip(&weighted.elastic) {
            assert!((a - b).abs() < 1.0e-15);
        }
        for (a, b) in legacy.transitions.iter().zip(&weighted.transitions) {
            assert_eq!(a.len(), b.len());
            for (&(ta, pa), &(tb, pb)) in a.iter().zip(b) {
                assert_eq!(ta, tb);
                assert!((pa - pb).abs() < 1.0e-14);
            }
        }

        let rho: Vec<f64> = (0..200).map(|i| (1.0 + 0.02 * i as f64).powi(12)).collect();
        let log_weight: Vec<f64> = rho
            .iter()
            .enumerate()
            .map(|(i, rho)| rho.ln() - i as f64 * 10.0 / KT)
            .collect();
        let legacy = stepladder_kernel(&rho, 10.0, 190.0, KT).unwrap();
        let weighted = stepladder_kernel_with_log_weights(&rho, &log_weight, 10.0, 190.0).unwrap();
        assert_eq!(legacy.step_grains, weighted.step_grains);
        for (a, b) in legacy.elastic.iter().zip(&weighted.elastic) {
            assert!((a - b).abs() < 1.0e-15);
        }
        for (a, b) in legacy.transitions.iter().zip(&weighted.transitions) {
            assert_eq!(a, b);
        }
    }

    #[test]
    fn noncentered_weights_change_normalization_and_preserve_detailed_balance() {
        let (d_e, alpha, band) = (20.0, 166.4, 20);
        let rho: Vec<f64> = (0..60).map(|i| (1.0 + 0.05 * i as f64).powi(10)).collect();
        let centered: Vec<f64> = rho
            .iter()
            .enumerate()
            .map(|(i, rho)| rho.ln() - i as f64 * d_e / KT)
            .collect();
        let log_weight: Vec<f64> = centered
            .iter()
            .enumerate()
            .map(|(i, weight)| weight + 0.1 * if i % 2 == 0 { -1.0 } else { 1.0 })
            .collect();
        let legacy = exponential_down_kernel(&rho, d_e, alpha, KT, band).unwrap();
        let weighted = exponential_down_kernel_with_log_weights(&rho, &log_weight, d_e, alpha, band).unwrap();
        assert_eq!(legacy.reservoir_grains, 19);
        assert_eq!(weighted.reservoir_grains, 21);
        assert_log_detailed_balance(&weighted, &log_weight, weighted.reservoir_grains);

        let rho: Vec<f64> = (0..200).map(|i| (1.0 + 0.02 * i as f64).powi(12)).collect();
        let log_weight: Vec<f64> = rho
            .iter()
            .enumerate()
            .map(|(i, rho)| rho.ln() - i as f64 * 10.0 / KT + 0.01 * (i as f64 * 0.7).sin())
            .collect();
        let kernel = stepladder_kernel_with_log_weights(&rho, &log_weight, 10.0, 190.0).unwrap();
        assert_log_detailed_balance(&kernel, &log_weight, 0);
        for i in 0..rho.len() - kernel.step_grains {
            let log_a = log_weight[i + kernel.step_grains] - log_weight[i];
            let expected = if log_a >= 0.0 {
                1.0 / (1.0 + (-log_a).exp())
            } else {
                let a = log_a.exp();
                a / (1.0 + a)
            };
            assert!((probability(&kernel, i + kernel.step_grains, i) - expected).abs() < 1.0e-14);
        }
    }

    #[test]
    fn weighted_kernels_reject_invalid_weight_arrays() {
        let rho = [1.0, 1.1, 1.2];
        assert!(exponential_down_kernel_with_log_weights(&rho, &[0.0, f64::NAN], 1.0, 2.0, 1).is_err());
        assert!(stepladder_kernel_with_log_weights(&rho, &[0.0; 2], 1.0, 1.0).is_err());
        assert!(stepladder_kernel_with_log_weights(&rho, &[0.0, f64::INFINITY, 0.0], 1.0, 1.0).is_err());
    }

    #[test]
    fn huge_bands_are_capped_and_work_is_budgeted_before_allocation() {
        let rho = [1.0, 1.1, 1.2, 1.3];
        let huge = exponential_down_kernel(&rho, 1.0, 2.0, 3.0, usize::MAX).unwrap();
        let full = exponential_down_kernel(&rho, 1.0, 2.0, 3.0, rho.len() - 1).unwrap();
        assert_eq!(huge.transitions, full.transitions);
        assert_eq!(huge.elastic, full.elastic);
        assert_eq!(checked_band(1, usize::MAX), 0);
        assert!(check_kernel_budget(MAX_KERNEL_TRANSITION_ENTRIES + 2, MAX_KERNEL_TRANSITION_ENTRIES).is_err());
    }
}
