use crate::constants::{
    ATM_TO_PASCAL, AU_TO_KCAL, BOLTZMANN_SI, CM1_TO_HARTREE, KB_OVER_H_PER_KELVIN_PER_SECOND,
    PLANCK_SI, R_KCAL_PER_MOL_PER_KELVIN, RGAS_AU,
};
use crate::molecule::MoleculeStruct;
use crate::tunneling::tunneling::eckart;

#[derive(Clone, Copy, Debug)]
pub enum ReactionMolecularity {
    Unimolecular,
    Bimolecular,
}

/// Input for simple high-pressure unimolecular TST/Eyring:
///
/// k_inf(T) = kappa * (k_B T / h) * exp( -ΔG‡ / (R T) )
#[derive(Clone, Copy, Debug)]
pub struct HighPressureTstInput {
    pub temperature_kelvin: f64,
    pub delta_g_dagger_kcal_mol: f64,
    pub tunneling_kappa: f64,
    /// Needed for bimolecular TST; ignored for unimolecular.
    pub pressure_atm: f64,
    pub molecularity: ReactionMolecularity,
}

/// A high-pressure rate and prefactor with units enforced by the variant.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TstRate {
    Unimolecular {
        prefactor_s_inv: f64,
        rate_constant_s_inv: f64,
    },
    /// Per-molecule bimolecular units; multiply by a number density in cm^-3 to obtain s^-1.
    Bimolecular {
        prefactor_cm3_s: f64,
        rate_constant_cm3_s: f64,
    },
}

/// Output bundle for high-pressure TST from free energies.
#[derive(Clone, Copy, Debug)]
pub struct HighPressureTstResult {
    pub rate: TstRate,
    pub exponential_factor: f64,
}

/// Compute a high-pressure TST rate using a free-energy barrier in kcal/mol.
/// The returned variant carries the units appropriate to `input.molecularity`.
pub fn high_pressure_unimolecular_tst_rate(
    input: HighPressureTstInput,
) -> Result<HighPressureTstResult, String> {
    if !input.temperature_kelvin.is_finite() || input.temperature_kelvin <= 0.0 {
        return Err("temperature_kelvin must be positive and finite".into());
    }
    if !input.delta_g_dagger_kcal_mol.is_finite() {
        return Err("delta_g_dagger_kcal_mol must be finite".into());
    }
    if input.tunneling_kappa <= 0.0 || !input.tunneling_kappa.is_finite() {
        return Err("tunneling_kappa must be positive and finite".into());
    }

    let prefactor_base =
        input.tunneling_kappa * KB_OVER_H_PER_KELVIN_PER_SECOND * input.temperature_kelvin;
    let vmolar_factor = match input.molecularity {
        ReactionMolecularity::Unimolecular => 1.0,
        ReactionMolecularity::Bimolecular => {
            if !input.pressure_atm.is_finite() || input.pressure_atm <= 0.0 {
                return Err("pressure_atm must be positive and finite for bimolecular TST".into());
            }
            // Vmolar = (k_B T / P) converted from m^3/molecule to cm^3/molecule.
            let pressure_pa = input.pressure_atm * ATM_TO_PASCAL;
            (BOLTZMANN_SI * input.temperature_kelvin / pressure_pa) * 1.0e6
        }
    };
    let prefactor = prefactor_base * vmolar_factor;
    let exponent =
        -input.delta_g_dagger_kcal_mol / (R_KCAL_PER_MOL_PER_KELVIN * input.temperature_kelvin);
    let exponential_factor = exponent.exp();
    let k = prefactor * exponential_factor;

    if !prefactor.is_finite() || !exponential_factor.is_finite() || !k.is_finite() || k < 0.0 {
        return Err("Computed high-pressure rate is invalid".into());
    }

    let rate = match input.molecularity {
        ReactionMolecularity::Unimolecular => TstRate::Unimolecular {
            prefactor_s_inv: prefactor,
            rate_constant_s_inv: k,
        },
        ReactionMolecularity::Bimolecular => TstRate::Bimolecular {
            prefactor_cm3_s: prefactor,
            rate_constant_cm3_s: k,
        },
    };
    Ok(HighPressureTstResult { rate, exponential_factor })
}

/// Output from computing high-pressure TST using `MoleculeStruct` thermochemistry.
#[derive(Clone, Copy, Debug)]
pub struct HighPressureFromMoleculesResult {
    pub g_reactant_kcal_mol: f64,
    pub g_ts_kcal_mol: f64,
    pub delta_g_dagger_kcal_mol: f64,
    pub rate_constant_s_inv: f64,
}

/// Reaction-level thermodynamic output:
/// dG = G_TS - sum(G_reactants), dZPE, dH0, and rate prefactor pieces.
#[derive(Clone, Copy, Debug)]
pub struct HighPressureThermoResult {
    pub d_g_kcal_mol: f64,
    pub d_zpe_kcal_mol: f64,
    pub d_h0_kcal_mol: f64,
    pub rate: TstRate,
}

#[derive(Clone, Copy, Debug)]
pub struct EckartTunnelingInput {
    pub temperature_kelvin: f64,
    pub imaginary_frequency_cm1: f64,
    pub forward_barrier_kcal_mol: f64,
    pub reverse_barrier_kcal_mol: f64,
    pub integration_step_kcal_mol: f64,
    pub integration_max_kcal_mol: f64,
}

/// Evaluate thermochemistry on reactant/TS and compute k_inf via TST.
///
/// Notes:
/// - Pressure is provided in atm and converted to Pa for `eval_all_therm_func`.
/// - Both species are evaluated at the same T and P.
pub fn high_pressure_unimolecular_tst_from_molecules(
    reactant: &mut MoleculeStruct,
    transition_state: &mut MoleculeStruct,
    temperature_kelvin: f64,
    pressure_atm: f64,
    freq_cutoff_cm1: f64,
    tunneling_kappa: f64,
) -> Result<HighPressureFromMoleculesResult, String> {
    if pressure_atm <= 0.0 {
        return Err("pressure_atm must be positive".into());
    }

    let pressure_pa = pressure_atm * ATM_TO_PASCAL;

    reactant.eval_all_therm_func(temperature_kelvin, pressure_pa, freq_cutoff_cm1);
    transition_state.eval_all_therm_func(temperature_kelvin, pressure_pa, freq_cutoff_cm1);

    let g_reactant_kcal_mol = reactant.thermo.gtot * AU_TO_KCAL;
    let g_ts_kcal_mol = transition_state.thermo.gtot * AU_TO_KCAL;
    let delta_g_dagger_kcal_mol = g_ts_kcal_mol - g_reactant_kcal_mol;

    let rate = high_pressure_unimolecular_tst_rate(HighPressureTstInput {
        temperature_kelvin,
        delta_g_dagger_kcal_mol,
        tunneling_kappa,
        pressure_atm,
        molecularity: ReactionMolecularity::Unimolecular,
    })?;

    let rate_constant_s_inv = match rate.rate {
        TstRate::Unimolecular { rate_constant_s_inv, .. } => rate_constant_s_inv,
        TstRate::Bimolecular { .. } => {
            return Err("Internal error: unimolecular TST returned bimolecular units.".into())
        }
    };
    Ok(HighPressureFromMoleculesResult {
        g_reactant_kcal_mol,
        g_ts_kcal_mol,
        delta_g_dagger_kcal_mol,
        rate_constant_s_inv,
    })
}

/// TST rate for A (+B) -> TS:
///   dG  = G_TS - (G_A + G_B)
///   dZPE = ZPE_TS - (ZPE_A + ZPE_B)
///   dH0 = Eelec_TS - (Eelec_A + Eelec_B) + dZPE
///   rate = kappa * prefac * exp(-dG/(R*T))
///
/// `reactant_b` is `None` for unimolecular reactions.
pub fn high_pressure_tst_with_thermo(
    reactant_a: &mut MoleculeStruct,
    mut reactant_b: Option<&mut MoleculeStruct>,
    transition_state: &mut MoleculeStruct,
    temperature_kelvin: f64,
    pressure_atm: f64,
    freq_cutoff_cm1: f64,
    tunneling_kappa: f64,
    molecularity: ReactionMolecularity,
) -> Result<HighPressureThermoResult, String> {
    // Reject inconsistent reaction stoichiometry before evaluating (and thereby mutating) any molecule.
    match (molecularity, reactant_b.is_some()) {
        (ReactionMolecularity::Unimolecular, true) => {
            return Err("Unimolecular TST requires reactant_b = None.".into())
        }
        (ReactionMolecularity::Bimolecular, false) => {
            return Err("Bimolecular TST requires reactant_b = Some(B).".into())
        }
        _ => {}
    }
    if !temperature_kelvin.is_finite() || temperature_kelvin <= 0.0 {
        return Err("temperature_kelvin must be positive and finite".into());
    }
    if !pressure_atm.is_finite() || pressure_atm <= 0.0 {
        return Err("pressure_atm must be positive and finite".into());
    }
    if !tunneling_kappa.is_finite() || tunneling_kappa <= 0.0 {
        return Err("tunneling_kappa must be positive and finite".into());
    }

    let pressure_pa = pressure_atm * ATM_TO_PASCAL;
    reactant_a.eval_all_therm_func(temperature_kelvin, pressure_pa, freq_cutoff_cm1);
    transition_state.eval_all_therm_func(temperature_kelvin, pressure_pa, freq_cutoff_cm1);
    if let Some(rb) = reactant_b.as_deref_mut() {
        rb.eval_all_therm_func(temperature_kelvin, pressure_pa, freq_cutoff_cm1);
    }

    let g_a = reactant_a.thermo.gtot;
    let zpe_a = reactant_a.zpe * CM1_TO_HARTREE;
    let eelec_a = reactant_a.ene * CM1_TO_HARTREE;

    let (g_b, zpe_b, eelec_b) = match reactant_b {
        Some(rb) => (
            rb.thermo.gtot,
            rb.zpe * CM1_TO_HARTREE,
            rb.ene * CM1_TO_HARTREE,
        ),
        None => (0.0, 0.0, 0.0),
    };

    let g_ts = transition_state.thermo.gtot;
    let zpe_ts = transition_state.zpe * CM1_TO_HARTREE;
    let eelec_ts = transition_state.ene * CM1_TO_HARTREE;

    let d_g = g_ts - (g_a + g_b);
    let d_zpe = zpe_ts - (zpe_a + zpe_b);
    let d_h0 = eelec_ts - (eelec_a + eelec_b) + d_zpe;

    let vmolar = match molecularity {
        ReactionMolecularity::Unimolecular => 1.0,
        ReactionMolecularity::Bimolecular => {
            (BOLTZMANN_SI * temperature_kelvin / pressure_pa) * 1.0e6
        }
    };
    let prefactor = tunneling_kappa * (BOLTZMANN_SI / PLANCK_SI) * temperature_kelvin * vmolar;
    let d_g_kcal = d_g * AU_TO_KCAL;
    let rate_constant = prefactor * (-(d_g_kcal) / (R_KCAL_PER_MOL_PER_KELVIN * temperature_kelvin)).exp();
    if !prefactor.is_finite() || !rate_constant.is_finite() || rate_constant < 0.0 {
        return Err("Computed high-pressure rate is invalid".into());
    }
    let rate = match molecularity {
        ReactionMolecularity::Unimolecular => TstRate::Unimolecular {
            prefactor_s_inv: prefactor,
            rate_constant_s_inv: rate_constant,
        },
        ReactionMolecularity::Bimolecular => TstRate::Bimolecular {
            prefactor_cm3_s: prefactor,
            rate_constant_cm3_s: rate_constant,
        },
    };

    Ok(HighPressureThermoResult {
        d_g_kcal_mol: d_g_kcal,
        d_zpe_kcal_mol: d_zpe * AU_TO_KCAL,
        d_h0_kcal_mol: d_h0 * AU_TO_KCAL,
        rate,
    })
}

/// Canonical Eckart tunneling correction kappa(T) (`tunneling::eckart`).
pub fn eckart_tunneling_kappa(input: EckartTunnelingInput) -> Result<f64, String> {
    if input.temperature_kelvin <= 0.0 {
        return Err("temperature_kelvin must be positive".into());
    }
    if input.imaginary_frequency_cm1 <= 0.0 {
        return Err("imaginary_frequency_cm1 must be positive".into());
    }
    if input.forward_barrier_kcal_mol <= 0.0 || input.reverse_barrier_kcal_mol <= 0.0 {
        return Err("Eckart barriers must be positive".into());
    }
    if input.integration_step_kcal_mol <= 0.0 || input.integration_max_kcal_mol <= 0.0 {
        return Err("Eckart integration settings must be positive".into());
    }

    let beta = 1.0 / (RGAS_AU * input.temperature_kelvin);
    let omega = input.imaginary_frequency_cm1 * CM1_TO_HARTREE;
    let vf = input.forward_barrier_kcal_mol / AU_TO_KCAL;
    let vb = input.reverse_barrier_kcal_mol / AU_TO_KCAL;
    let de = input.integration_step_kcal_mol / AU_TO_KCAL;
    let emax = input.integration_max_kcal_mol / AU_TO_KCAL;

    // Exact Eckart transmission (Miller, J. Am. Chem. Soc. 101, 6810 (1979), eq. 8), evaluated without
    // overflow; large kappa (deep tunneling) is a physical result and is returned as it is.
    let kappa = eckart(beta, omega, vf, vb, de, emax)?;
    if !(kappa.is_finite() && kappa > 0.0) {
        return Err(format!("Eckart tunneling correction is not a positive finite number: {kappa}"));
    }
    Ok(kappa)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deep_tunneling_keeps_the_eckart_correction() {
        // Case1 barrier B23 (H-shift): hw = 2658.84 cm-1, barriers 19.5 and 21.3 kcal/mol, 300 K.
        // kappa = beta exp(beta V_f) integral P(E - V_f) exp(-beta E) dE with the exact Eckart P
        // (Miller 1979 eq. 8) is 7.39e4 (independent trapezoid evaluation on 1 cm-1); it must not be
        // replaced by any other approximation (Wigner would give 7.8).
        let kappa = eckart_tunneling_kappa(EckartTunnelingInput {
            temperature_kelvin: 300.0,
            imaginary_frequency_cm1: 2658.84,
            forward_barrier_kcal_mol: 19.5,
            reverse_barrier_kcal_mol: 21.3,
            integration_step_kcal_mol: 0.002,
            integration_max_kcal_mol: 60.0,
        })
        .unwrap();
        assert!((kappa / 7.3907e4 - 1.0).abs() < 1e-2, "kappa = {kappa:e}");
    }

    fn tst_input(molecularity: ReactionMolecularity) -> HighPressureTstInput {
        HighPressureTstInput {
            temperature_kelvin: 300.0,
            delta_g_dagger_kcal_mol: 5.0,
            tunneling_kappa: 1.2,
            pressure_atm: 2.0,
            molecularity,
        }
    }

    #[test]
    fn tst_result_units_follow_molecularity() {
        let uni = high_pressure_unimolecular_tst_rate(tst_input(ReactionMolecularity::Unimolecular)).unwrap();
        let bi = high_pressure_unimolecular_tst_rate(tst_input(ReactionMolecularity::Bimolecular)).unwrap();
        let (uni_prefactor, uni_rate) = match uni.rate {
            TstRate::Unimolecular { prefactor_s_inv, rate_constant_s_inv } => {
                (prefactor_s_inv, rate_constant_s_inv)
            }
            _ => panic!("wrong unimolecular variant"),
        };
        let (bi_prefactor, bi_rate) = match bi.rate {
            TstRate::Bimolecular { prefactor_cm3_s, rate_constant_cm3_s } => {
                (prefactor_cm3_s, rate_constant_cm3_s)
            }
            _ => panic!("wrong bimolecular variant"),
        };
        let pressure_pa = 2.0 * ATM_TO_PASCAL;
        let vmolar = BOLTZMANN_SI * 300.0 / pressure_pa * 1.0e6;
        assert!((bi_prefactor / uni_prefactor / vmolar - 1.0).abs() < 1.0e-14);
        assert!((bi_rate / uni_rate / vmolar - 1.0).abs() < 1.0e-14);
        assert_eq!(uni.exponential_factor, bi.exponential_factor);

        let mut invalid = tst_input(ReactionMolecularity::Bimolecular);
        invalid.pressure_atm = f64::INFINITY;
        assert!(high_pressure_unimolecular_tst_rate(invalid).is_err());
    }

    #[test]
    fn thermochemistry_rejects_molecularity_mismatches_before_mutation() {
        let mut a = MoleculeStruct::default();
        let mut b = MoleculeStruct::default();
        let mut ts = MoleculeStruct::default();
        a.thermo.gtot = 123.0;
        let error = high_pressure_tst_with_thermo(
            &mut a,
            Some(&mut b),
            &mut ts,
            300.0,
            1.0,
            100.0,
            1.0,
            ReactionMolecularity::Unimolecular,
        )
        .unwrap_err();
        assert!(error.contains("reactant_b"), "{error}");
        assert_eq!(a.thermo.gtot, 123.0);

        let error = high_pressure_tst_with_thermo(
            &mut a,
            None,
            &mut ts,
            300.0,
            1.0,
            100.0,
            1.0,
            ReactionMolecularity::Bimolecular,
        )
        .unwrap_err();
        assert!(error.contains("reactant_b"), "{error}");
        assert_eq!(a.thermo.gtot, 123.0);
    }
}
