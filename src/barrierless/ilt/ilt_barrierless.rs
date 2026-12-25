//! Microcanonical rate coefficients from high-pressure rate coefficients by inverse Laplace
//! transformation (ILT).
//!
//! The high-pressure dissociation rate coefficient is the Laplace transform of k(E) rho(E),
//!   k_inf(T) Q(T) = integral k(E) rho(E) exp(-E/kT) dE,
//! so k(E) rho(E) follows by inversion (Slater; Forst; Davies, Green, Pilling, Chem. Phys. Lett. 126,
//! 373 (1986), eq. 1). For a recombination B + C -> A the reverse rate coefficient is related through
//! the equilibrium constant, k_d = k_r (Q_P/Q_R) exp(-dE0/kT) with Q_P = C' (kT)^3/2 L{N_P}, which gives
//! DGP86 eq. 2 for k_r = A exp(-E/kT). "The Arrhenius form ... need not necessarily be employed - more
//! complex functional forms may be transformed analytically" (DGP86 p. 377); for
//!   k_inf(T) = A (T/T_ref)^n exp(-E_inf/kT) = A beta_ref^n beta^-n exp(-beta E_inf),  beta = 1/kT,
//! the Laplace pair L{x^(nu-1)/Gamma(nu)} = beta^-nu (nu > 0) gives (energies in cm-1):
//!
//!   dissociation, k_inf in s-1:
//!     k(E) rho(E) = A beta_ref^n / Gamma(n) integral_0^{E-E_inf} rho(E - E_inf - x) x^(n-1) dx,  n > 0,
//!     and k(E) rho(E) = A rho(E - E_inf) for n = 0 (Robertson, Comprehensive Chemical Kinetics 43 (2019),
//!     eq. 7.28);
//!   association, k_inf in cm3 s-1, fragments' rovibrational density N_P, reduced mass mu:
//!     k(E) rho(E) = A C'(mu) beta_ref^n / Gamma(n + 3/2)
//!                   integral_0^{E-E_th} N_P(E_P) (E - E_th - E_P)^(n+1/2) dE_P,   n > -3/2,
//!     E_th = dE0 + E_inf above the ground state of A (DGP86 eq. 2 for n = 0),
//!     C'(mu) = (2 pi mu / h^2)^(3/2), so that C'(kT)^(3/2) is the translational partition function per
//!     unit volume of the relative motion.
//! The Gamma-function arguments must be positive: n >= 0 (dissociation) and n > -3/2 (association).
//! E_inf must not be negative: otherwise the inversion "predicts that k(E) is non-zero significantly
//! below the threshold energy" (DGP86 p. 377).
//!
//! Numerics: on the grain grid, rho[m] holds the states in ((m-1) dE, m dE] per dE (rho[0] the ground
//! state, see `rrkm::sum_and_density`). The kernel is integrated analytically over each grain,
//!   w_j = integral_{j dE}^{(j+1) dE} x^(nu-1) dx / Gamma(nu) = [(j+1)^nu - j^nu] dE^nu / Gamma(nu+1),
//! which is finite for every nu > 0 (the integrable singularity of x^(nu-1) at x = 0 for nu < 1 is
//! never evaluated), and the integral becomes the discrete convolution sum_{j=0}^{i} w_j rho[i-j], exact
//! for the piecewise-constant density. For nu -> 0 the weights become w_0 = 1, w_j = 0 (the delta kernel).
//!
//! The result is returned as the RRKM-equivalent sum of states W(e) = h k(E) rho(E) at e = E - E_th =
//! i dE (h in cm-1 s), so that k(E) = W(E - E_th)/(h rho(E)) like for a transition state.

use crate::constants::{AMU_TO_KG, CLIGHT_SI, H_PLANCK_CM, KB_CM, PI, PLANCK_SI};
use crate::numeric::lanczos_gamma::gamma_func;
use rustfft::num_complex::Complex;
use rustfft::FftPlanner;

/// k_inf(T) = A (T/T_ref)^n exp(-E_inf/kT).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ModifiedArrhenius {
    /// A: s-1 for a dissociation, cm3 s-1 for an association.
    pub pre_exponential: f64,
    /// n.
    pub temperature_exponent: f64,
    /// T_ref in K.
    pub reference_temperature_kelvin: f64,
    /// E_inf in cm-1.
    pub activation_energy_cm1: f64,
}

impl ModifiedArrhenius {
    pub fn rate(&self, temperature_kelvin: f64) -> f64 {
        self.pre_exponential
            * (temperature_kelvin / self.reference_temperature_kelvin).powf(self.temperature_exponent)
            * (-self.activation_energy_cm1 / (KB_CM * temperature_kelvin)).exp()
    }
}

/// C'(mu) = (2 pi mu / h^2)^(3/2) in cm-3 (cm-1)^(-3/2) for the reduced mass mu in amu:
/// C'(mu) (kT)^(3/2) is the translational partition function per cm3 of the relative motion.
pub fn translational_partition_constant(reduced_mass_amu: f64) -> f64 {
    // Energy unit 1 cm-1 = h c (c in cm/s) joule; (2 pi mu E / h^2)^(3/2) in m-3, times 1e-6 for cm-3.
    let joule_per_cm1 = PLANCK_SI * CLIGHT_SI * 100.0;
    (2.0 * PI * reduced_mass_amu * AMU_TO_KG * joule_per_cm1 / (PLANCK_SI * PLANCK_SI)).powf(1.5) * 1.0e-6
}

fn validate(k_inf: &ModifiedArrhenius, density: &[f64], grain_width_cm1: f64) -> Result<(), String> {
    if !(k_inf.pre_exponential > 0.0) || !k_inf.pre_exponential.is_finite() {
        return Err(format!("ILT: the pre-exponential factor must be finite and positive (got {}).", k_inf.pre_exponential));
    }
    if !(k_inf.reference_temperature_kelvin > 0.0) || !k_inf.reference_temperature_kelvin.is_finite() {
        return Err("ILT: the reference temperature must be finite and positive.".into());
    }
    if !k_inf.activation_energy_cm1.is_finite() {
        return Err("ILT: the activation energy must be finite.".into());
    }
    if k_inf.activation_energy_cm1 < 0.0 {
        return Err(format!(
            "ILT: negative activation energy {} cm-1; the inversion would give k(E) > 0 below the threshold \
             (Davies, Green, Pilling 1986, p. 377).",
            k_inf.activation_energy_cm1
        ));
    }
    if !(grain_width_cm1 > 0.0) || !grain_width_cm1.is_finite() {
        return Err("ILT: the grain width must be finite and positive.".into());
    }
    if density.is_empty() || density.iter().any(|r| !(*r >= 0.0) || !r.is_finite()) {
        return Err("ILT: the density of states must be non-empty, finite and >= 0.".into());
    }
    Ok(())
}

fn arrhenius_beta_ref(k_inf: &ModifiedArrhenius) -> Result<f64, String> {
    let beta_ref = 1.0 / (KB_CM * k_inf.reference_temperature_kelvin);
    if beta_ref.is_finite() && beta_ref > 0.0 {
        Ok(beta_ref)
    } else {
        Err(format!(
            "ILT: the reference temperature gives a nonfinite or nonpositive beta_ref: {beta_ref:e}"
        ))
    }
}

const DIRECT_CONVOLUTION_MAX_WORK: usize = 4096;
const FFT_NEGATIVE_ROUNDOFF_FACTOR: f64 = 128.0;

/// Validate the nonnegative inputs used by the ILT and return the full linear-convolution length.
fn validate_linear_convolution_inputs(a: &[f64], b: &[f64], out_len: usize) -> Result<usize, String> {
    if a.is_empty() || b.is_empty() {
        return Err("linear convolution: both inputs must be non-empty".into());
    }
    if a.iter().chain(b).any(|value| !value.is_finite() || *value < 0.0) {
        return Err("linear convolution: inputs must be finite and nonnegative".into());
    }
    let full_len = a
        .len()
        .checked_add(b.len())
        .and_then(|length| length.checked_sub(1))
        .ok_or("linear convolution: the full output length overflows usize")?;
    if out_len > full_len {
        return Err(format!(
            "linear convolution: requested prefix {out_len} exceeds the full length {full_len}"
        ));
    }
    Ok(full_len)
}

/// Bounds of a[j] * b[i-j] in a full linear (not circular) convolution.
fn convolution_bounds(a_len: usize, b_len: usize, i: usize) -> (usize, usize) {
    (i.saturating_sub(b_len - 1), i.min(a_len - 1))
}

fn direct_convolution_entry(a: &[f64], b: &[f64], i: usize) -> f64 {
    let (first, last) = convolution_bounds(a.len(), b.len(), i);
    (first..=last).map(|j| a[j] * b[i - j]).sum()
}

fn direct_linear_convolution_validated(a: &[f64], b: &[f64], out_len: usize) -> Result<Vec<f64>, String> {
    (0..out_len)
        .map(|i| {
            let value = direct_convolution_entry(a, b, i);
            if value.is_finite() {
                Ok(value)
            } else {
                Err(format!("direct convolution produced a nonfinite value at index {i}: {value:e}"))
            }
        })
        .collect()
}

/// Direct reference path, also used for small workloads where FFT planning and padding cost more.
fn direct_linear_convolution(a: &[f64], b: &[f64], out_len: usize) -> Result<Vec<f64>, String> {
    validate_linear_convolution_inputs(a, b, out_len)?;
    direct_linear_convolution_validated(a, b, out_len)
}

/// log(sum(values)) without overflowing the sum; input finiteness/nonnegativity is checked by the caller.
fn log_sum_nonnegative(values: &[f64]) -> f64 {
    let maximum = values.iter().copied().fold(0.0, f64::max);
    if maximum == 0.0 {
        f64::NEG_INFINITY
    } else {
        let scaled_sum: f64 = values.iter().map(|value| value / maximum).sum();
        maximum.ln() + scaled_sum.ln()
    }
}

/// Check one normalized FFT output. A tiny negative roundoff artifact is recomputed directly, not
/// clamped. A negative value beyond the conservative global roundoff scale is a numerical error.
fn validate_fft_output(
    value: f64,
    index: usize,
    a: &[f64],
    b: &[f64],
    log_scale: f64,
    fft_len: usize,
) -> Result<f64, String> {
    if !value.is_finite() {
        return Err(format!("FFT convolution produced a nonfinite value at index {index}: {value:e}"));
    }
    if value >= 0.0 {
        return Ok(value);
    }
    let log_tolerance = (FFT_NEGATIVE_ROUNDOFF_FACTOR
        * f64::EPSILON
        * (fft_len as f64).log2().max(1.0))
    .ln()
        + log_scale;
    if (-value).ln() > log_tolerance {
        return Err(format!(
            "FFT convolution produced a significant negative value at index {index}: {value:e}"
        ));
    }
    let direct = direct_convolution_entry(a, b, index);
    if !direct.is_finite() || direct < 0.0 {
        return Err(format!(
            "direct recovery of FFT roundoff at index {index} produced an invalid value: {direct:e}"
        ));
    }
    Ok(direct)
}

fn convolution_fft_len(full_len: usize) -> Result<usize, String> {
    full_len
        .checked_next_power_of_two()
        .ok_or_else(|| "FFT convolution: the padded length overflows usize".into())
}

fn fft_linear_convolution_validated(
    a: &[f64],
    b: &[f64],
    out_len: usize,
    full_len: usize,
) -> Result<Vec<f64>, String> {
    if out_len == 0 {
        return Ok(Vec::new());
    }
    // Zero padding to at least a.len()+b.len()-1 prevents circular-wrap aliases.
    let fft_len = convolution_fft_len(full_len)?;
    let mut planner = FftPlanner::<f64>::new();
    let forward = planner.plan_fft_forward(fft_len);
    let inverse = planner.plan_fft_inverse(fft_len);
    let mut a_spectrum = vec![Complex::new(0.0, 0.0); fft_len];
    let mut b_spectrum = vec![Complex::new(0.0, 0.0); fft_len];
    for (target, &value) in a_spectrum.iter_mut().zip(a) {
        target.re = value;
    }
    for (target, &value) in b_spectrum.iter_mut().zip(b) {
        target.re = value;
    }
    forward.process(&mut a_spectrum);
    forward.process(&mut b_spectrum);
    for (left, &right) in a_spectrum.iter_mut().zip(&b_spectrum) {
        *left *= right;
    }
    inverse.process(&mut a_spectrum);

    let log_scale = log_sum_nonnegative(a) + log_sum_nonnegative(b);
    (0..out_len)
        .map(|i| {
            let value = a_spectrum[i];
            if !value.re.is_finite() || !value.im.is_finite() {
                return Err(format!("FFT convolution produced a nonfinite complex value at index {i}"));
            }
            // RustFFT leaves the inverse unnormalized. This is the only inverse normalization.
            let value = value.re / fft_len as f64;
            validate_fft_output(value, i, a, b, log_scale, fft_len)
        })
        .collect()
}

/// Force the FFT path (including for small test cases) and return a prefix of the full linear convolution.
fn fft_linear_convolution(a: &[f64], b: &[f64], out_len: usize) -> Result<Vec<f64>, String> {
    let full_len = validate_linear_convolution_inputs(a, b, out_len)?;
    fft_linear_convolution_validated(a, b, out_len, full_len)
}

/// Return the requested prefix of the full linear convolution, choosing direct or FFT evaluation by work.
fn linear_convolution(a: &[f64], b: &[f64], out_len: usize) -> Result<Vec<f64>, String> {
    let full_len = validate_linear_convolution_inputs(a, b, out_len)?;
    if out_len == 0 {
        return Ok(Vec::new());
    }
    let work = (0..out_len).fold(0usize, |work, i| {
        let (first, last) = convolution_bounds(a.len(), b.len(), i);
        work.saturating_add(last - first + 1)
    });
    if work <= DIRECT_CONVOLUTION_MAX_WORK {
        direct_linear_convolution_validated(a, b, out_len)
    } else {
        fft_linear_convolution_validated(a, b, out_len, full_len)
    }
}

/// sum_{j=0}^{i} w_j rho[i-j] with w_j = integral over [j dE, (j+1) dE) of x^(nu-1)/Gamma(nu) dx
/// = [(j+1)^nu - j^nu] dE^nu / Gamma(nu + 1); nu = 0 gives the delta kernel w_0 = 1.
fn grain_integrated_convolution(nu: f64, density: &[f64], grain_width_cm1: f64) -> Result<Vec<f64>, String> {
    if !nu.is_finite() || nu < 0.0 {
        return Err(format!("ILT convolution: the exponent nu must be finite and nonnegative (got {nu})"));
    }
    if !grain_width_cm1.is_finite() || grain_width_cm1 <= 0.0 {
        return Err("ILT convolution: the grain width must be finite and positive".into());
    }
    if density.is_empty() || density.iter().any(|value| !value.is_finite() || *value < 0.0) {
        return Err("ILT convolution: the density must be non-empty, finite and nonnegative".into());
    }
    if nu == 0.0 {
        // The integrated kernel is exactly delta[j], so avoid both unnecessary work and FFT roundoff.
        return Ok(density.to_vec());
    }
    let n = density.len();
    let scale = grain_width_cm1.powf(nu) / gamma_func(nu + 1.0);
    if !scale.is_finite() || scale <= 0.0 {
        return Err(format!("ILT convolution: the kernel scale is not positive and finite: {scale:e}"));
    }
    // (j+1)^nu - j^nu = j^nu expm1(nu ln(1 + 1/j)) avoids cancellation at large j.
    let w: Vec<f64> = (0..n)
        .map(|j| {
            if j == 0 {
                scale
            } else {
                let jf = j as f64;
                jf.powf(nu) * (nu * (1.0 / jf).ln_1p()).exp_m1() * scale
            }
        })
        .collect();
    if w.iter().any(|value| !value.is_finite() || *value < 0.0) {
        return Err("ILT convolution: the integrated kernel is not finite and nonnegative".into());
    }
    linear_convolution(&w, density, n)
}

fn scale_ilt_result(values: Vec<f64>, prefactor: f64, description: &str) -> Result<Vec<f64>, String> {
    if !prefactor.is_finite() || prefactor <= 0.0 {
        return Err(format!(
            "{description}: the prefactor must be positive and finite (got {prefactor:e})"
        ));
    }
    values
        .into_iter()
        .enumerate()
        .map(|(i, value)| {
            let scaled = prefactor * value;
            if scaled.is_finite() && scaled >= 0.0 {
                Ok(scaled)
            } else {
                Err(format!(
                    "{description}: scaling produced a nonfinite or negative output at index {i}: {scaled:e}"
                ))
            }
        })
        .collect()
}

/// W(e) = h k(E) rho(E), e = E - E_inf = i dE, of a dissociation with high-pressure rate coefficient
/// `k_inf` (s-1); `rho_reactant` is the rovibrational density of the dissociating molecule (per cm-1).
pub fn ilt_sum_of_states_dissociation(
    k_inf: &ModifiedArrhenius,
    rho_reactant: &[f64],
    grain_width_cm1: f64,
) -> Result<Vec<f64>, String> {
    validate(k_inf, rho_reactant, grain_width_cm1)?;
    let nu = k_inf.temperature_exponent;
    if !nu.is_finite() || nu < 0.0 {
        return Err(format!(
            "ILT of a dissociation: temperature exponent n = {nu} is outside the finite n >= 0 domain of the inversion"
        ));
    }
    let beta_ref = arrhenius_beta_ref(k_inf)?;
    let prefactor = H_PLANCK_CM * k_inf.pre_exponential * beta_ref.powf(nu);
    let values = grain_integrated_convolution(nu, rho_reactant, grain_width_cm1)?;
    scale_ilt_result(values, prefactor, "ILT of a dissociation")
}

/// W(e) = h k(E) rho(E), e = E - E_th = i dE with E_th = dE0 + E_inf, of the dissociation whose reverse
/// association has the high-pressure rate coefficient `k_inf` (cm3 s-1); `rho_fragments` is the
/// convolved rovibrational density of the two fragments (per cm-1), `reduced_mass_amu` their reduced mass.
pub fn ilt_sum_of_states_association(
    k_inf: &ModifiedArrhenius,
    rho_fragments: &[f64],
    reduced_mass_amu: f64,
    grain_width_cm1: f64,
) -> Result<Vec<f64>, String> {
    validate(k_inf, rho_fragments, grain_width_cm1)?;
    if !(reduced_mass_amu > 0.0) || !reduced_mass_amu.is_finite() {
        return Err("ILT of an association: the reduced mass must be finite and positive.".into());
    }
    let n = k_inf.temperature_exponent;
    let nu = n + 1.5;
    if !n.is_finite() || !nu.is_finite() || nu <= 0.0 {
        return Err(format!(
            "ILT of an association: temperature exponent n = {n} is outside the finite n > -3/2 domain of the inversion"
        ));
    }
    let beta_ref = arrhenius_beta_ref(k_inf)?;
    let prefactor = H_PLANCK_CM * k_inf.pre_exponential * translational_partition_constant(reduced_mass_amu) * beta_ref.powf(n);
    let values = grain_integrated_convolution(nu, rho_fragments, grain_width_cm1)?;
    scale_ilt_result(values, prefactor, "ILT of an association")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants::BOLTZMANN_SI;

    /// Smooth model density (per cm-1) with a ground state, rho[0] = 1/dE.
    fn model_density(n: usize, d_e: f64) -> Vec<f64> {
        (0..n).map(|i| if i == 0 { 1.0 / d_e } else { 0.02 * (i as f64 * d_e).powf(1.5) / 1000.0 + 0.001 }).collect()
    }

    /// k_inf(T) of a dissociation from W: sum_i (W_i/h) exp(-(E_inf + i dE)/kT) dE / Q(T).
    fn forward_dissociation(w: &[f64], rho: &[f64], d_e: f64, e_inf: f64, t: f64) -> f64 {
        let kt = KB_CM * t;
        let flux: f64 = w.iter().enumerate().map(|(i, w)| w / H_PLANCK_CM * (-(e_inf + i as f64 * d_e) / kt).exp() * d_e).sum();
        let q: f64 = rho.iter().enumerate().map(|(i, r)| r * (-(i as f64) * d_e / kt).exp() * d_e).sum();
        flux / q
    }

    #[test]
    fn dissociation_with_n_one_gives_the_sum_of_states_of_the_reactant() {
        // nu = 1: k rho = A beta_ref integral rho = A beta_ref G(E - E_inf), G including the ground state.
        let d_e = 10.0;
        let rho = model_density(300, d_e);
        let k = ModifiedArrhenius { pre_exponential: 1e13, temperature_exponent: 1.0, reference_temperature_kelvin: 300.0, activation_energy_cm1: 2000.0 };
        let w = ilt_sum_of_states_dissociation(&k, &rho, d_e).unwrap();
        let beta_ref = 1.0 / (KB_CM * 300.0);
        let mut g = 0.0;
        for i in 0..rho.len() {
            g += rho[i] * d_e;
            let expected = H_PLANCK_CM * 1e13 * beta_ref * g;
            assert!(((w[i] - expected) / expected).abs() < 1e-12, "W[{i}] = {} vs {expected}", w[i]);
        }
    }

    #[test]
    fn dissociation_with_n_zero_is_the_shifted_density() {
        // Robertson (2019) eq. 7.28: k(E) = A rho(E - E_inf)/rho(E).
        let d_e = 10.0;
        let rho = model_density(300, d_e);
        let k = ModifiedArrhenius { pre_exponential: 3e12, temperature_exponent: 0.0, reference_temperature_kelvin: 298.0, activation_energy_cm1: 1500.0 };
        let w = ilt_sum_of_states_dissociation(&k, &rho, d_e).unwrap();
        for i in 0..rho.len() {
            let expected = H_PLANCK_CM * 3e12 * rho[i];
            assert!(((w[i] - expected) / expected).abs() < 1e-12);
        }
    }

    #[test]
    fn dissociation_inversion_reproduces_k_inf_for_a_fractional_exponent() {
        // n = 0.5: x^(n-1) is singular at x = 0.
        let d_e = 2.0;
        let rho = model_density(20000, d_e);
        let k = ModifiedArrhenius { pre_exponential: 2e13, temperature_exponent: 0.5, reference_temperature_kelvin: 300.0, activation_energy_cm1: 3000.0 };
        let w = ilt_sum_of_states_dissociation(&k, &rho, d_e).unwrap();
        for t in [300.0, 600.0, 1000.0] {
            let got = forward_dissociation(&w, &rho, d_e, 3000.0, t);
            let expected = k.rate(t);
            assert!(((got - expected) / expected).abs() < 1e-2, "T = {t}: {got:e} vs {expected:e}");
        }
    }

    #[test]
    fn association_inversion_reproduces_the_recombination_rate_coefficient() {
        // n = -1: (E - E_th - E_P)^(n+1/2) is singular at the upper limit. Detailed balance:
        //   k_rec(T) C'(mu) (kT)^(3/2) Q_frag(T) = sum_E k(E) rho(E) exp(-E/kT) dE  (E above the asymptote).
        let d_e = 2.0;
        let rho_p = model_density(20000, d_e);
        let mu = 15.0;
        let k = ModifiedArrhenius { pre_exponential: 5e-11, temperature_exponent: -1.0, reference_temperature_kelvin: 298.0, activation_energy_cm1: 100.0 };
        let w = ilt_sum_of_states_association(&k, &rho_p, mu, d_e).unwrap();
        for t in [300.0, 600.0, 1000.0] {
            let kt = KB_CM * t;
            let flux: f64 = w.iter().enumerate().map(|(i, w)| w / H_PLANCK_CM * (-(100.0 + i as f64 * d_e) / kt).exp() * d_e).sum();
            let q_frag: f64 = rho_p.iter().enumerate().map(|(i, r)| r * (-(i as f64) * d_e / kt).exp() * d_e).sum();
            let got = flux / (translational_partition_constant(mu) * kt.powf(1.5) * q_frag);
            let expected = k.rate(t);
            assert!(((got - expected) / expected).abs() < 1e-2, "T = {t}: {got:e} vs {expected:e}");
        }
    }

    #[test]
    fn translational_partition_constant_gives_the_partition_function_per_volume() {
        // (2 pi mu k_B T / h^2)^(3/2) in SI with k_B T in joule, converted to cm-3.
        let (mu, t) = (20.0, 400.0);
        let si = (2.0 * PI * mu * AMU_TO_KG * BOLTZMANN_SI * t / PLANCK_SI.powi(2)).powf(1.5) * 1e-6;
        let ours = translational_partition_constant(mu) * (KB_CM * t).powf(1.5);
        assert!(((ours - si) / si).abs() < 1e-6, "{ours:e} vs {si:e}");
    }

    #[test]
    fn exponents_outside_the_gamma_function_domain_and_negative_activation_energies_are_rejected() {
        let rho = model_density(100, 10.0);
        let base = ModifiedArrhenius { pre_exponential: 1e13, temperature_exponent: 0.0, reference_temperature_kelvin: 300.0, activation_energy_cm1: 0.0 };
        assert!(ilt_sum_of_states_dissociation(&ModifiedArrhenius { temperature_exponent: -0.1, ..base }, &rho, 10.0).is_err());
        assert!(ilt_sum_of_states_association(&ModifiedArrhenius { temperature_exponent: -1.5, ..base }, &rho, 10.0, 10.0).is_err());
        assert!(ilt_sum_of_states_association(&ModifiedArrhenius { temperature_exponent: -1.4, ..base }, &rho, 10.0, 10.0).is_ok());
        assert!(ilt_sum_of_states_dissociation(&ModifiedArrhenius { activation_energy_cm1: -50.0, ..base }, &rho, 10.0).is_err());
        assert!(ilt_sum_of_states_dissociation(&ModifiedArrhenius { pre_exponential: 0.0, ..base }, &rho, 10.0).is_err());
    }

    fn convolution_sample(len: usize, stride: usize) -> Vec<f64> {
        (0..len).map(|i| ((i * stride % 11) as f64) / 5.0).collect()
    }

    fn assert_convolution_close(actual: &[f64], expected: &[f64], relative_tolerance: f64) {
        assert_eq!(actual.len(), expected.len());
        for (i, (&actual, &expected)) in actual.iter().zip(expected).enumerate() {
            let scale = expected.abs().max(1.0);
            assert!(
                (actual - expected).abs() <= relative_tolerance * scale,
                "index {i}: FFT/direct value {actual:e} differs from reference {expected:e}"
            );
        }
    }

    #[test]
    fn fft_linear_convolution_matches_direct_at_edges_and_prefixes() {
        for (a_len, b_len) in [(1, 1), (1, 5), (5, 1), (2, 3), (3, 2), (4, 4), (5, 3)] {
            let a = convolution_sample(a_len, 3);
            let b = convolution_sample(b_len, 5);
            let full_len = a_len + b_len - 1;
            assert!(convolution_fft_len(full_len).unwrap() >= full_len);
            for out_len in [0, 1, full_len / 2, full_len] {
                let direct = direct_linear_convolution(&a, &b, out_len).unwrap();
                let fft = fft_linear_convolution(&a, &b, out_len).unwrap();
                let automatic = linear_convolution(&a, &b, out_len).unwrap();
                assert_convolution_close(&fft, &direct, 5.0e-12);
                assert_eq!(automatic, direct, "small automatic path must be the direct reference");
            }
        }
    }

    #[test]
    fn automatic_fft_convolution_matches_full_and_prefix_direct_references() {
        let a = convolution_sample(130, 7);
        let b = convolution_sample(97, 9);
        let full_len = a.len() + b.len() - 1;
        assert!(a.len() * b.len() > DIRECT_CONVOLUTION_MAX_WORK);

        let direct_full = direct_linear_convolution(&a, &b, full_len).unwrap();
        let fft_full = fft_linear_convolution(&a, &b, full_len).unwrap();
        let automatic_full = linear_convolution(&a, &b, full_len).unwrap();
        assert_convolution_close(&fft_full, &direct_full, 2.0e-11);
        assert_convolution_close(&automatic_full, &direct_full, 2.0e-11);

        let prefix = 37;
        let direct_prefix = direct_linear_convolution(&a, &b, prefix).unwrap();
        let fft_prefix = fft_linear_convolution(&a, &b, prefix).unwrap();
        let automatic_prefix = linear_convolution(&a, &b, prefix).unwrap();
        assert_convolution_close(&fft_prefix, &direct_prefix, 2.0e-11);
        assert_eq!(automatic_prefix, direct_prefix);
        assert_convolution_close(&automatic_full[..prefix], &automatic_prefix, 2.0e-11);
    }

    #[test]
    fn delta_kernel_and_simple_full_output_pin_linearity_and_inverse_normalization() {
        let a = convolution_sample(33, 4);
        let mut delta = vec![0.0; a.len()];
        delta[0] = 1.0;
        let full_len = a.len() + delta.len() - 1;
        let direct = direct_linear_convolution(&a, &delta, full_len).unwrap();
        let fft = fft_linear_convolution(&a, &delta, full_len).unwrap();
        assert_convolution_close(&fft, &direct, 5.0e-12);
        assert_eq!(grain_integrated_convolution(0.0, &a, 10.0).unwrap(), a);

        let a = [1.0, 2.0, 3.0];
        let b = [4.0, 5.0];
        let expected = [4.0, 13.0, 22.0, 15.0];
        assert_eq!(direct_linear_convolution(&a, &b, 4).unwrap(), expected);
        let fft = fft_linear_convolution(&a, &b, 4).unwrap();
        assert_convolution_close(&fft, &expected, 5.0e-12);
    }

    #[test]
    fn convolution_rejects_invalid_lengths_inputs_and_nonfinite_outputs() {
        assert!(linear_convolution(&[], &[1.0], 1).is_err());
        assert!(linear_convolution(&[1.0], &[], 1).is_err());
        assert!(linear_convolution(&[1.0], &[1.0], 0).unwrap().is_empty());
        assert!(linear_convolution(&[1.0], &[1.0], 2).is_err());
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
            assert!(linear_convolution(&[bad], &[1.0], 1).is_err());
            assert!(linear_convolution(&[1.0], &[bad], 1).is_err());
        }
        assert!(direct_linear_convolution(&[f64::MAX], &[2.0], 1).is_err());
        assert!(fft_linear_convolution(&[f64::MAX], &[2.0], 1).is_err());
        assert!(grain_integrated_convolution(f64::NAN, &[1.0], 1.0).is_err());
        assert!(grain_integrated_convolution(1.0, &[1.0], f64::INFINITY).is_err());
        assert!(grain_integrated_convolution(1.0, &[], 1.0).is_err());
    }

    #[test]
    fn negative_roundoff_is_recomputed_and_significant_negative_is_rejected() {
        let a = [1.0];
        let b = [1.0];
        let log_scale = log_sum_nonnegative(&a) + log_sum_nonnegative(&b);
        let recovered = validate_fft_output(-1.0e-16, 0, &a, &b, log_scale, 8).unwrap();
        assert_eq!(recovered, 1.0, "tiny roundoff must use the direct value, not a clamp");
        let error = validate_fft_output(-1.0e-6, 0, &a, &b, log_scale, 8).unwrap_err();
        assert!(error.contains("significant negative"), "{error}");
        assert!(validate_fft_output(f64::NAN, 0, &a, &b, log_scale, 8).is_err());
        assert!(validate_fft_output(f64::INFINITY, 0, &a, &b, log_scale, 8).is_err());

        let zeros = [0.0];
        let zero_scale = log_sum_nonnegative(&zeros) + log_sum_nonnegative(&zeros);
        assert!(validate_fft_output(-1.0e-16, 0, &zeros, &zeros, zero_scale, 8).is_err());
    }

    #[test]
    fn public_ilt_scaling_rejects_invalid_scales_and_final_products() {
        let base = ModifiedArrhenius {
            pre_exponential: 1.0e13,
            temperature_exponent: 0.0,
            reference_temperature_kelvin: 300.0,
            activation_energy_cm1: 0.0,
        };
        let error = ilt_sum_of_states_dissociation(
            &ModifiedArrhenius { reference_temperature_kelvin: f64::INFINITY, ..base },
            &[1.0],
            1.0,
        )
        .unwrap_err();
        assert!(error.contains("finite and positive"), "{error}");
        assert!(ilt_sum_of_states_association(&base, &[1.0], f64::INFINITY, 1.0).is_err());
        assert!(ilt_sum_of_states_dissociation(
            &ModifiedArrhenius { activation_energy_cm1: f64::INFINITY, ..base },
            &[1.0],
            1.0,
        )
        .is_err());

        let error = ilt_sum_of_states_dissociation(
            &ModifiedArrhenius { pre_exponential: f64::MAX, ..base },
            &[f64::MAX],
            1.0,
        )
        .unwrap_err();
        assert!(error.contains("scaling produced"), "{error}");

        let error = ilt_sum_of_states_dissociation(
            &ModifiedArrhenius { pre_exponential: f64::from_bits(1), ..base },
            &[1.0],
            1.0,
        )
        .unwrap_err();
        assert!(error.contains("prefactor"), "{error}");

        let error = ilt_sum_of_states_dissociation(
            &ModifiedArrhenius {
                temperature_exponent: 2.0,
                reference_temperature_kelvin: 1.0e-300,
                ..base
            },
            &[1.0],
            1.0,
        )
        .unwrap_err();
        assert!(error.contains("prefactor"), "{error}");

        let error = ilt_sum_of_states_association(&base, &[1.0], f64::MAX, 1.0).unwrap_err();
        assert!(error.contains("prefactor"), "{error}");
        assert!(scale_ilt_result(vec![-1.0], 1.0, "test").is_err());
        assert!(scale_ilt_result(vec![1.0], 0.0, "test").is_err());
        assert_eq!(scale_ilt_result(vec![1.0, 2.0], 2.0, "test").unwrap(), [2.0, 4.0]);
    }

    #[test]
    #[ignore = "controlled performance comparison; run explicitly with --nocapture"]
    fn benchmark_direct_and_fft_convolution_at_ilt_size() {
        let n = 20_000;
        let a = convolution_sample(n, 7);
        let b = convolution_sample(n, 9);
        let start = std::time::Instant::now();
        let direct = direct_linear_convolution(&a, &b, n).unwrap();
        let direct_time = start.elapsed();
        let start = std::time::Instant::now();
        let fft = fft_linear_convolution(&a, &b, n).unwrap();
        let fft_time = start.elapsed();
        assert_convolution_close(&fft, &direct, 2.0e-11);
        eprintln!(
            "n={n}: direct={direct_time:?}, fft={fft_time:?}, speedup={:.1}x",
            direct_time.as_secs_f64() / fft_time.as_secs_f64()
        );
    }
}
