//! Offline, runnable master-equation examples. Each entry binds a complete
//! solver input to its saved output. The diagram, editor and run action all
//! use that same input, so a topology alone cannot become a menu item.

use crate::gui::observables::Quantity;

/// Original solver CSVs with installation paths removed. The two
/// documents belong to the same input and must be interpreted together.
#[derive(Clone, Copy)]
pub(in crate::gui) struct Sample {
    pub primary: &'static str,
    pub tables: &'static str,
    pub initial: Quantity,
}

/// All descriptive text is for navigation. Energies, condition counts
/// and plotted values always come from the parsed input and output.
pub(in crate::gui) struct Entry {
    pub label: &'static str,
    pub system: &'static str,
    pub topic: &'static str,
    pub goal: &'static str,
    pub note: &'static str,
    pub path: &'static str,
    pub input: &'static str,
    pub sample: Sample,
}

// Generate the menu, identities and file bindings together. Require the
// input and both result files at compile time. The shared stem includes
// the two inputs that live directly under examples/.
macro_rules! catalog {
    (
        $( $case:ident ($name:literal, $system:literal, $method:literal,
            $dir:literal, $stem:literal, $quantity:ident,
            $goal:literal, $note:literal); )+
    ) => {
        #[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
        pub(in crate::gui) enum Example {
            $($case,)+
        }

        impl Example {
            pub const ALL: &'static [Self] = &[$(Self::$case,)+];

            /// Return immutable input and result text for this case. No
            /// file system lookup or solver work occurs during navigation.
            pub fn info(self) -> &'static Entry {
                match self {
                    $(Self::$case => &Entry {
                        label: $name, system: $system, topic: $method,
                        goal: $goal, note: $note,
                        path: concat!("examples/", $dir, $stem, ".inp"),
                        input: include_str!(concat!("../../../examples/", $dir, $stem, ".inp")),
                        sample: Sample {
                            primary: include_str!(concat!("../../../examples/workbench/results/", $stem, ".csv")),
                            tables: include_str!(concat!("../../../examples/workbench/results/", $stem, "_tables.csv")),
                            initial: Quantity::$quantity,
                        },
                    },)+
                }
            }
        }
    };
}

catalog! {
    Branches("Branching study", "Two products", "CSE",
        "", "workbench_branches", LongTime,
        "Follow R into a single adduct, then compare the yields of P1 and P2 over five temperatures and three pressures. Change TS1 to see which pathways respond.",
        "Synthetic energies and spectra. Long-time percentages are conditional on eventual net reaction.");
    Raised("Raised TS1", "Two products", "CSE",
        "workbench/", "raised_ts1", LongTime,
        "Raise only TS1 from 2.50 to 3.50 kcal/mol. Compare long-time product fractions with the baseline, then select capture to see what stayed fixed.",
        "The two spectra and all other energy levels are unchanged. This is a fictitious reaction.");
    Shock("Cold population", "C₂H₃", "Time integration",
        "workbench/", "cold", TimeYield,
        "Put one unit of W1 in a 300 K Boltzmann distribution. Follow its incubation in a 1000 K bath at 1 atm and compare with the thermal and entrance preparations.",
        "Compare the cumulative exit W1 → P1 at 1 ns. All three preparations have the same total amount, model, bath and time grid.");
    Equilibrium("1000 K control", "C₂H₃", "Time integration",
        "workbench/", "equilibrium", TimeYield,
        "Initialize W1 at the bath temperature. Compare this Boltzmann population with a 300 K population and a flux-weighted entrance at the same pressure.",
        "This is a thermal distribution at t = 0. The excited states can subsequently be depleted.");
    Entrance("Entrance flux", "C₂H₃", "Time integration",
        "workbench/", "entrance", TimeYield,
        "Weight each initial grain by the thermal population times its specific exit rate. Normalize to one and watch the early return to H + C₂H₂.",
        "ThermalEntrance sets a single initial population here. The pulse and feed example demonstrates a continuous source.");
    Thermal("Thermal dissociation", "C₂H₃", "Olzmann",
        "", "workbench_c2h3", Thermal,
        "Find the thermal decay rate of W1 at 1000 K and 1 atm. Use this small, single-condition input to try Check and Run.",
        "Look for k_uni near 14,508 s⁻¹. The steady-state loss coefficient k_tot has a different physical definition.");
    Pressure("Pressure dependence", "C₂H₃", "Olzmann",
        "workbench/", "pressure", Thermal,
        "Plot thermal dissociation at 1000 K for nine pressures from 0.01 to 100 atm. Try a log pressure axis and compare with the high-pressure limit.",
        "The pressure grid is the only change from the single-condition thermal input.");
    Grid("Thermal T and p scan", "C₂H₃", "Olzmann",
        "workbench/", "thermal_grid", Thermal,
        "Plot thermal k(T,p) from 900 to 1100 K. Choose among 0.1, 1 and 10 atm or switch the horizontal axis to pressure.",
        "Use the Eckart partner to isolate the effect of barrier transmission on the same grid.");
    Eckart("Eckart tunneling", "C₂H₃", "Olzmann",
        "workbench/", "eckart", Thermal,
        "Compare the same thermal grid with an Eckart barrier at B1. The imaginary frequency is 872.23 cm⁻¹ and the two depths are 4.42 and 38.86 kcal/mol.",
        "Use the thermal rate coefficient for this comparison. The input energies and real vibrational modes stay fixed.");
    Absorbing("Stabilization", "C₂H₃", "Absorbing barrier",
        "workbench/", "absorbing", Yield,
        "Count return to H + C₂H₂ and trapping below the absorbing boundary at 1000 K and 1 atm. Inspect both fractions on a single-condition plot.",
        "About 6.01% of formed adducts reach the stabilization boundary, placed 10 kBT below the lowest threshold. The answer depends on this boundary.");
    Pulse("Pulse, feed and bath jump", "C₂H₃", "Time integration",
        "workbench/", "pulse_feed", TimeYield,
        "Start cold, add an impulse at 1 ns, feed reactants continuously and heat the bath at 1 µs. Inspect the cumulative yield up to 1 ms.",
        "The impulse is Gaussian in energy. Including the initial unit, 2.5 units have been supplied by 1 ms. The explicit bath is at 1 atm throughout.");
    Rotor("Hindered rotors", "C₂H₄ + HO₂", "Olzmann",
        "workbench/", "hindered_rotors", Thermal,
        "Inspect three hindered rotors in W2 and two in each transition state. Compare thermal rates at 1000 K and three pressures with the excited-level test.",
        "Both rotor inputs omit tunneling. Their collision and rotor parameters come from the MESS example.");
    Levels("Electronic levels", "C₂H₄ + HO₂", "Olzmann",
        "workbench/", "electronic_levels", Thermal,
        "Add electronic test levels at 500 cm⁻¹ in W2 and 7029 cm⁻¹ in HO₂. Check how changing the state count affects the thermal decay.",
        "These extra levels are artificial. Both rotor inputs omit tunneling.");
    Acetyl("Two-well stabilization", "Acetyl + O₂", "Absorbing barrier",
        "workbench/", "acetyl", Yield,
        "Follow acetyl + O₂ capture by inverse Laplace transform (ILT), isomerization and stabilization in He. Compare Int1 and Int2 at seven pressures.",
        "At 298 K and 200.72 Torr, about 57.35% of adducts stabilize in Int1. This MESMER-derived variant omits tunneling and uses 12 cm⁻¹ grains.");
    CaseOne("Case 1 · Product yields", "Z,Z-OH-allyl + O₂", "Final steady state",
        "workbench/", "zz_case1_steady", OverallYield,
        "April 2026 MESS scan at B4P5 = 11.5 kcal/mol above G2. Follow P5 and P7 from R at seven temperatures and three pressures. Includes G13 and Eckart tunneling.",
        "B6P7 joins G4 to P7 in this input. Check this endpoint and the fixed Eckart depths. The R calculation omits separate thermal-source fates because the G3 solve fails the residual check.");
    CaseTwo("Case 2 · Product yields", "Z,Z-OH-allyl + O₂", "Final steady state",
        "workbench/", "zz_case2_steady", OverallYield,
        "November 2025 MESS model with all five wells and B4P5 at 12.7 kcal/mol above G2. Compare P5 from G4 and P7 from G6. Includes G13, Eckart tunneling and both loose channels.",
        "The original bath was 300 K and 760 Torr. This scan extends that model to 270–330 K and 500, 600 and 760 Torr.");
    RatesOne("Case 1 · CSE rates", "Z,Z-OH-allyl + O₂", "CSE diagnostic",
        "workbench/", "zz_case1_cse", Bimolecular,
        "Inspect the April 2026 direct R → P5 and R → P7 coefficients. Choose direct species branching for the spreadsheet convention. B4P5 is 11.5 kcal/mol above G2.",
        "Diagnostic only. Signed projected rates fail the CSE validity checks. Use Case 1 · Product yields for final yields. The full eigensolve can take several minutes.");
    RatesTwo("Case 2 · CSE rates", "Z,Z-OH-allyl + O₂", "CSE diagnostic",
        "workbench/", "zz_case2_cse", Bimolecular,
        "Inspect the November 2025 five-well model’s direct R → P5 and R → P7 coefficients. Choose direct species branching for the spreadsheet convention. B4P5 is 12.7 kcal/mol above G2.",
        "Diagnostic only. Signed projected rates fail the CSE validity checks. Use Case 2 · Product yields for final yields.");
    LowOne("Case 1 · B4P5 at 10.5", "Z,Z-OH-allyl + O₂", "Final steady state",
        "workbench/", "zz_case1_low_steady", OverallYield,
        "Lower B4P5 to 10.5 kcal/mol above G2 in the April 2026 Case 1 scan. Compare P5 and P7.",
        "Fixed Eckart depths and G4 → P7 as supplied. R entrance only. Separate thermal-source fates are omitted.");
    HighOne("Case 1 · B4P5 at 12.5", "Z,Z-OH-allyl + O₂", "Final steady state",
        "workbench/", "zz_case1_high_steady", OverallYield,
        "Raise B4P5 to 12.5 kcal/mol above G2 in the April 2026 Case 1 scan. Compare P5 and P7.",
        "Fixed Eckart depths and G4 → P7 as supplied. R entrance only. Separate thermal-source fates are omitted.");
    LowTwo("Case 2 · B4P5 at 11.7", "Z,Z-OH-allyl + O₂", "Final steady state",
        "workbench/", "zz_case2_low_steady", OverallYield,
        "Lower B4P5 to 11.7 kcal/mol above G2 in the November 2025 five-well network. This is a new sensitivity calculation.",
        "Retains the supplied Eckart depths and loose G6 → P7 channel.");
    HighTwo("Case 2 · B4P5 at 13.7", "Z,Z-OH-allyl + O₂", "Final steady state",
        "workbench/", "zz_case2_high_steady", OverallYield,
        "Raise B4P5 to 13.7 kcal/mol above G2 in the November 2025 five-well network. This is a new sensitivity calculation.",
        "Retains the supplied Eckart depths and loose G6 → P7 channel.");
}
