//! Curated, self-contained MESS-format inputs. Both the text and the
//! optional numeric tables live in the binary, so the installed GUI works
//! offline from any directory. The lists only name repository fixtures.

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
    pub sample: Option<Sample>,
    /// A reviewed table of levels cannot be used as a solver deck.
    pub pes_only: bool,
    pub related: Option<Example>,
}

// Generate each identity, display order and source binding from one list.
// A missing input or result is a compile-time error. The name shared by
// both CSV files is the input's stem, including the two Start page inputs.
macro_rules! catalog {
    (
        ready {
            $( $case:ident ($name:literal, $system:literal, $method:literal,
                $dir:literal, $stem:literal, $quantity:ident,
                $goal:literal, $note:literal $(, $original:ident)?); )+
        }
        original {
            $( $ref:ident ($title:literal, $reaction:literal, $source:literal,
                $path:literal, $description:literal, $caution:literal, $partner:ident); )+
        }
        surfaces {
            $( $surface:ident ($headline:literal, $chemistry:literal, $id:literal,
                $aim:literal, $limit:literal); )+
        }
    ) => {
        #[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
        pub(in crate::gui) enum Example {
            $($case,)+
            $($ref,)+
            $($surface,)+
        }

        impl Example {
            pub const ALL: &'static [Self] = &[$(Self::$case,)+ $(Self::$ref,)+ $(Self::$surface,)+];

            /// Return borrowed, immutable data without loading other
            /// examples, parsing a network or accessing the file system.
            pub fn info(self) -> &'static Entry {
                match self {
                    $(Self::$case => &Entry {
                        label: $name, system: $system, topic: $method,
                        goal: $goal, note: $note,
                        path: concat!("examples/", $dir, $stem, ".inp"),
                        input: include_str!(concat!("../../../examples/", $dir, $stem, ".inp")),
                        pes_only: false, sample: Some(Sample {
                            primary: include_str!(concat!("../../../examples/workbench/results/", $stem, ".csv")),
                            tables: include_str!(concat!("../../../examples/workbench/results/", $stem, "_tables.csv")),
                            initial: Quantity::$quantity,
                        }),
                        related: catalog!(@option $($original)?),
                    },)+
                    $(Self::$ref => &Entry {
                        label: $title, system: $reaction, topic: $source,
                        goal: $description, note: $caution,
                        path: $path, input: include_str!(concat!("../../../", $path)),
                        pes_only: false, sample: None, related: Some(Self::$partner),
                    },)+
                    $(Self::$surface => &Entry {
                        label: $headline, system: $chemistry, topic: "MESS surface",
                        goal: $aim, note: $limit,
                        path: concat!("examples/workbench/surfaces/", $id, ".json"),
                        input: include_str!(concat!("../../../examples/workbench/surfaces/", $id, ".json")),
                        pes_only: true, sample: None, related: None,
                    },)+
                }
            }
        }
    };
    (@option $original:ident) => { Some(Self::$original) };
    (@option) => { None };
}

catalog! {
    ready {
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
            "Compare the cumulative exit W1 → P1 at 1 ns. All three preparations have the same total amount, model, bath and time grid.", OriginalShock);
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
            "Look for k_uni near 14,508 s⁻¹. The steady-state loss coefficient k_tot has a different physical definition.", Activation);
        Pressure("Pressure dependence", "C₂H₃", "Olzmann",
            "workbench/", "pressure", Thermal,
            "Plot thermal dissociation at 1000 K for nine pressures from 0.01 to 100 atm. Try a log pressure axis and compare with the high-pressure limit.",
            "The pressure grid is the only change from the single-condition thermal input.", Activation);
        Grid("Thermal T and p scan", "C₂H₃", "Olzmann",
            "workbench/", "thermal_grid", Thermal,
            "Plot thermal k(T,p) from 900 to 1100 K. Choose among 0.1, 1 and 10 atm or switch the horizontal axis to pressure.",
            "Use the Eckart partner to isolate the effect of barrier transmission on the same grid.", OriginalNoTunnel);
        Eckart("Eckart tunneling", "C₂H₃", "Olzmann",
            "workbench/", "eckart", Thermal,
            "Compare the same thermal grid with an Eckart barrier at B1. The imaginary frequency is 872.23 cm⁻¹ and the two depths are 4.42 and 38.86 kcal/mol.",
            "Use the thermal rate coefficient for this comparison. The input energies and real vibrational modes stay fixed.", OriginalTight);
        Absorbing("Stabilization", "C₂H₃", "Absorbing barrier",
            "workbench/", "absorbing", Yield,
            "Count return to H + C₂H₂ and trapping below the absorbing boundary at 1000 K and 1 atm. Inspect both fractions on a single-condition plot.",
            "About 6.01% of formed adducts reach the stabilization boundary, placed 10 kBT below the lowest threshold. The answer depends on this boundary.", Activation);
        Pulse("Pulse, feed and bath jump", "C₂H₃", "Time integration",
            "workbench/", "pulse_feed", TimeYield,
            "Start cold, add an impulse at 1 ns, feed reactants continuously and heat the bath at 1 µs. Inspect the cumulative yield up to 1 ms.",
            "The impulse is Gaussian in energy. Including the initial unit, 2.5 units have been supplied by 1 ms. The explicit bath is at 1 atm throughout.", OriginalPrepared);
        Rotor("Hindered rotors", "C₂H₄ + HO₂", "Olzmann",
            "workbench/", "hindered_rotors", Thermal,
            "Inspect three hindered rotors in W2 and two in each transition state. Compare thermal rates at 1000 K and three pressures with the excited-level test.",
            "Both rotor inputs omit tunneling. Their collision and rotor parameters come from the MESS example.", OriginalRotor);
        Levels("Electronic levels", "C₂H₄ + HO₂", "Olzmann",
            "workbench/", "electronic_levels", Thermal,
            "Add electronic test levels at 500 cm⁻¹ in W2 and 7029 cm⁻¹ in HO₂. Check how changing the state count affects the thermal decay.",
            "These extra levels are artificial. Both rotor inputs omit tunneling.", OriginalLevels);
        Acetyl("Two-well stabilization", "Acetyl + O₂", "Absorbing barrier",
            "workbench/", "acetyl", Yield,
            "Follow acetyl + O₂ capture by inverse Laplace transform (ILT), isomerization and stabilization in He. Compare Int1 and Int2 at seven pressures.",
            "At 298 K and 200.72 Torr, about 57.35% of adducts stabilize in Int1. This MESMER-derived variant omits tunneling and uses 12 cm⁻¹ grains.", OriginalAcetyl);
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
    original {
        Activation("Chemical activation", "C₂H₃", "Model",
            "examples/c2h3_chemical_activation.inp",
            "Inspect H + C₂H₂ ⇌ C₂H₃ at 1000 K over three pressures.",
            "Select a solution method first. The original grid can produce a one-grain reservoir.", Thermal);
        OriginalPrepared("Prepared experiment", "C₂H₃", "Time integration",
            "examples/c2h3_prepared_experiment.inp",
            "Study the source syntax for the original laser pulse, feed and bath jump.",
            "The original grain can fail reservoir checks. The teaching version uses 15 cm⁻¹ grains and a denser observation grid.", Pulse);
        OriginalShock("Shock incubation", "C₂H₃", "Time integration",
            "validation/c2h3_mess_example/input/c2h3_shock_incubation.inp",
            "Compare the cold start in the C₂H₃ validation deck with the cold population example.",
            "The source grid can fail the reservoir check. The ready version uses a 40 cm⁻¹ grain.", Shock);
        OriginalWide("Full tight TS scan", "C₂H₃", "MESS",
            "validation/c2h3_mess_example/input/c2h3_tight.inp",
            "Inspect the original Eckart tunneling model across 40 conditions.",
            "Choose a solution method and reactant. Check convergence before attempting the full temperature range.", Eckart);
        OriginalTight("Short tight TS", "C₂H₃", "MESS",
            "validation/c2h3_mess_example/input/c2h3_tight_short.inp",
            "Inspect the single-condition input and its Eckart depths for B1.",
            "Choose a method and reactant. The supplied 70 cm⁻¹ grid failed reservoir checks.", Eckart);
        OriginalNoTunnel("Short TS without tunneling", "C₂H₃", "MESS",
            "validation/c2h3_mess_example/input/c2h3_tight_short_notunneling.inp",
            "Inspect the no-tunneling control at 1000 K and 1 atm.",
            "Choose a solution method and reactant. Check the original grain before running.", Grid);
        OriginalRotor("Rotor benchmark", "C₂H₄ + HO₂", "MESS",
            "validation/c2h4_ho2_hindered_rotors/input/c2h4_ho2.inp",
            "Inspect the original 30-condition rotor validation model with Eckart tunneling.",
            "Check the reservoir before running. Tunneling can leave reactive grains in the low-energy reservoir.", Rotor);
        OriginalLevels("Rotor test levels", "C₂H₄ + HO₂", "MESS",
            "validation/c2h4_ho2_hindered_rotors/input/c2h4_ho2_electronic_levels.inp",
            "Inspect the original excited-level test with Eckart tunneling.",
            "The added excited states are synthetic. Tunneling can violate the reservoir assumption.", Levels);
        OriginalAcetyl("Classical Eckart depths", "Acetyl + O₂", "MESMER",
            "validation/acetyl_o2_mesmer/input/acetyl_o2.inp",
            "Inspect the two-well ILT model at 298 K in He and the classical barrier depths used for Eckart tunneling.",
            "Choose a method and reactant R. Check the tunneling and reservoir assumptions together.", Acetyl);
        OriginalZpe("ZPE Eckart depths", "Acetyl + O₂", "MESMER",
            "validation/acetyl_o2_mesmer/input/acetyl_o2_zpe_eckart.inp",
            "Inspect the zero-point barrier depths for the interconversion of Int1 and Int2 at 298 K.",
            "These depths change the tunneling model. The teaching version omits tunneling.", Acetyl);
        OriginalSink("Reservoir sink", "Acetyl + O₂", "MESMER",
            "validation/acetyl_o2_mesmer/input/acetyl_o2_250K.inp",
            "Inspect the 250 K reservoir-sink input at 37.48 Torr in He.",
            "Choose the method and check the reservoir. The related teaching case uses a different bath and molecular input.", Acetyl);

    }
    surfaces {
        VinylOxygen("Vinyl + oxygen", "C₂H₃ + O₂", "c2h3o2",
            "Trace the eight wells W1–W8 and the competing product channels from the vinyl + O₂ entrance.",
            "B1 and B9 use Rotd files. B2 combines two variational paths. These three channels have no single tight saddle.");
        Propargyl("C₃H₃ isomers", "C₃H₃", "c3h3",
            "Explore six wells linked by ring closure and isomerization, with four fragment channels.",
            "B8 and B14 use Rotd. B12, B13, B15 and B16 are variational channels.");
        Nitromethane("Nitromethane", "CH₃NO₂", "ch3no2",
            "Compare the W2c and W2t isomers with W1 and W3. Inspect the roaming and tight pathways separately.",
            "B1, B2 and BRoam use Rotd. B5 and B7 use phase-space theory.");
        EthylOxygen("Ethyl + oxygen", "C₂H₅ + O₂", "c2h5o2",
            "Trace W1 and W2 to the shared exit P1 and inspect the other product channels.",
            "B1 uses Rotd and B6 is variational. P2 and P4 are dummy exits with no supplied energy.");
    }
}
