//! Physical observables for the Workbench. A quantity has one physical
//! definition and one unit across every input. Never infer units from a
//! number's magnitude, collapse isomers by position, or treat a missing
//! solver entry as zero. The machine tables in report_sections.rs already
//! convert normalized yields to percent. The direct time series in
//! deck_cli.rs instead carry the supplied amounts.
mod diagnostics;

use super::{
    archive::{Run, State},
    insights::Summary,
    results::{self, CsvDocument, CsvTable},
};
use std::collections::BTreeMap;

/// The order is also the order in the observable menu. Different
/// denominators and asymptotic vs finite-time fates are distinct choices.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Quantity {
    Yield,
    PreparedYield,
    NetYield,
    OverallYield,
    ProductYield,
    Prompt,
    SpeciesBranch,
    LongTime,
    Direct,
    Through,
    TimeYield,
    EndYield,
    EndNet,
    EndProduct,
    EndPopulation,
    EndTotal,
    Branch,
    Fate,
    CseFate,
    Phenomenological,
    Bimolecular,
    Capture,
    ProductRate,
    OverallRate,
    EndRate,
    Thermal,
    SteadyLoss,
    SteadyPopulation,
    SteadyEnergy,
    ThermalPopulation,
    HighPressure,
    Activation,
    PreparedActivation,
    Association,
    Kappa,
    Population,
    Flux,
    Hazard,
    Coefficient,
    Effective,
    Injected,
    Mean,
    Tail,
    Spread,
    EnergyRate,
    FinalEnergy,
    Relaxation,
    Incubation,
    Collisions,
    Balance,
    ComparisonYield,
    ComparisonPopulation,
    Absolute,
    Relative,
    SteadyBalance,
    SteadyResidual,
    SumRule,
    EigenRatio,
    PrecisionFloor,
    ChemicalEigenvalues,
    RelaxationEigenvalue,
    ModeProjection,
    SpeciesCount,
    Separation,
    CseErrors,
    CseCondition,
    SpectralReturn,
    YieldErrors,
    CaptureResidual,
}

const FIRST: &str = "Rate coefficient  (s⁻¹)";
const SECOND: &str = "Rate coefficient  (cm³ molecule⁻¹ s⁻¹)";
const PERCENT: &str = "Yield  (%)";

/// Names, units and a short explanation are independent of any display
/// override. Exported CSVs always carry the original units and definition.
pub(super) struct Info {
    pub name: &'static str,
    pub axis: &'static str,
    pub help: &'static str,
}

impl Quantity {
    /// Capture and return refer to one incoming pair. The diagonal well
    /// coefficient is total loss, not an isomerization to itself. Long-time
    /// and prompt CSE fractions have different normalizing denominators.
    pub fn info(self) -> Info {
        use Quantity::*;
        let (name, axis, help) = match self {
            Yield => (
                "Yields · formed adducts",
                PERCENT,
                "Each fraction is relative to all formed adducts, including return to the entrance.",
            ),
            PreparedYield => ("Yields · prepared source", PERCENT, "Relative to the unit prepared distribution."),
            NetYield => (
                "Yields · excluding return",
                PERCENT,
                "Conditional on net reaction. The specified entrance return has been excluded.",
            ),
            OverallYield => (
                "Product yields · overall",
                PERCENT,
                "Total product fractions conditional on net reaction in the final steady state.",
            ),
            ProductYield => (
                "Product yields · prompt",
                PERCENT,
                "Prompt product and stabilization fractions conditional on net reaction.",
            ),
            Prompt => (
                "Yields · CSE prompt",
                PERCENT,
                "Prompt products and stabilization, normalized to capture minus prompt return.",
            ),
            SpeciesBranch => (
                "Direct species branching · spreadsheet",
                "Direct branching  (%)",
                "Direct CSE rate divided by the sum to all wells and products. Excludes return and escape. Signed rates require review.",
            ),
            LongTime => (
                "Yields · CSE long-time total",
                PERCENT,
                "Direct products plus products reached through wells, normalized to eventual net reaction.",
            ),
            Direct => (
                "Yields · CSE long-time direct",
                PERCENT,
                "Direct contribution only, normalized to eventual net reaction.",
            ),
            Through => (
                "Yields · CSE through wells",
                PERCENT,
                "Thermal contribution through wells, normalized to eventual net reaction.",
            ),
            TimeYield => (
                "Cumulative yields over time",
                "Cumulative yield  (amount)",
                "Accumulated exits in the units of the supplied amounts. Return to the entrance remains an exit.",
            ),
            EndYield => (
                "Yields · last output time",
                PERCENT,
                "Fraction of formed adducts at each run's final sampled time. Check that the time windows agree.",
            ),
            EndNet => (
                "Yields · last time excluding return",
                PERCENT,
                "Per-exit fraction of net reaction at the final sampled time.",
            ),
            EndProduct => (
                "Product branching · last time",
                PERCENT,
                "Product totals conditional on net reaction at the last sampled time.",
            ),
            EndPopulation => (
                "Populations · last time",
                "Population  (%)",
                "Population remaining in each well as a percentage of the formed adducts.",
            ),
            EndTotal => (
                "Population and exits · last time",
                "Total accounted for  (%)",
                "Sum of all well populations and accumulated exits in the terminal solver table.",
            ),
            Branch => ("Thermal branching", "Branching  (%)", "Share of the total thermal decay coefficient k_uni."),
            Fate => (
                "Thermal fate of a prepared well",
                PERCENT,
                "Final fate of a population thermalized in the indicated initial well.",
            ),
            CseFate => ("Thermal fate · CSE", PERCENT, "Absorbing probability for molecules starting in a kinetic well."),
            Phenomenological => (
                "Phenomenological rates · well",
                "Rate coefficient  (s⁻¹)",
                "CSE well-source rates. The loss column is total loss, including all outgoing channels.",
            ),
            Bimolecular => (
                "Phenomenological rates · bimolecular",
                SECOND,
                "CSE pair-source rates to products and stabilized wells. Select the incoming pair and destination by name.",
            ),
            Capture => (
                "Capture, return & net rates",
                SECOND,
                "Capture is the incoming flux coefficient. Net equals capture minus return to that pair.",
            ),
            ProductRate => (
                "Bimolecular rates · prompt",
                SECOND,
                "Chemical activation and stabilization rates for the intermediate steady state.",
            ),
            OverallRate => (
                "Bimolecular rates · overall",
                SECOND,
                "Final steady-state rates, including reaction through stabilized adducts.",
            ),
            EndRate => (
                "Bimolecular rates · last time",
                SECOND,
                "Capture coefficient multiplied by the product yield at the last output time.",
            ),
            Thermal => (
                "Thermal rate coefficients",
                FIRST,
                "Channel rates, total thermal loss k_uni and the lowest decay eigenvalue λ₁ have distinct meanings.",
            ),
            SteadyLoss => (
                "Steady-state loss · k_tot",
                FIRST,
                "For a unit source, total outward flux divided by the steady population. The thermal eigenvector gives a separate k_uni.",
            ),
            SteadyPopulation => (
                "Steady-state well fractions",
                "Fraction of steady population",
                "Fraction of the steady population in each well for the specified source and boundaries.",
            ),
            SteadyEnergy => (
                "Steady-state mean energy",
                "Mean internal energy  (cm⁻¹)",
                "Population-weighted mean energy above the minimum of each well.",
            ),
            ThermalPopulation => (
                "Thermal well fractions",
                "Fraction of thermal population",
                "Well fractions of the normalized slow thermal eigenvector.",
            ),
            HighPressure => (
                "High-pressure limits",
                FIRST,
                "Thermal high-pressure limits. Repeating a value along pressure does not add a new measurement.",
            ),
            Activation => (
                "Chemical activation rates",
                FIRST,
                "Steady-state channel coefficients for the specified source.",
            ),
            PreparedActivation => (
                "Prepared-source activation rates",
                FIRST,
                "Effective channel coefficients with the stated prepared source.",
            ),
            Association => (
                "Association by detailed balance",
                SECOND,
                "Use the reverse thermal rate only where its underlying channel assignment is valid.",
            ),
            Kappa => (
                "Equilibrium coefficient κ",
                "κ  (dimensionless)",
                "CSE isomer-to-bimolecular equilibrium coefficient, unity at equilibrium.",
            ),
            Population => (
                "Well populations over time",
                "Well population  (amount)",
                "N(t) in each well, in units of the supplied population. A unit pulse starts with total population 1.",
            ),
            Flux => (
                "Instantaneous exit flux",
                "Flux  (amount s⁻¹)",
                "q(t) = dY/dt from the solver at each sampled time, in amount per second.",
            ),
            Hazard => (
                "Instantaneous loss hazard",
                "Loss hazard  (s⁻¹)",
                "Total exit flux divided by the surviving population. Undefined samples are gaps.",
            ),
            Coefficient => (
                "Flux & loss coefficients",
                FIRST,
                "Channel flux coefficient r or total well loss coefficient R at the observation time.",
            ),
            Effective => (
                "Effective rate coefficients",
                FIRST,
                "Effective coefficients integrated from the first output time to the observation time.",
            ),
            Injected => (
                "Injected amounts",
                "Injected amount",
                "Amount supplied through time t by each source. A unit pulse contributes 1, continuous unit formation contributes t in seconds.",
            ),
            Mean => ("Mean internal energy", "Energy  (cm⁻¹)", "Mean energy above the corresponding well minimum."),
            Tail => (
                "Population above threshold",
                "Fraction",
                "Fraction above the lowest exit threshold in each well.",
            ),
            Spread => ("Energy spread", "Energy spread  (cm⁻¹)", "Standard deviation of internal energy in each well."),
            EnergyRate => ("Rate of energy change", "d<E>/dt  (cm⁻¹ s⁻¹)", "Time derivative of the mean internal energy."),
            FinalEnergy => ("Final mean energy", "Energy  (cm⁻¹)", "Final mean energy reported by the prepared calculation."),
            Relaxation => (
                "Vibrational relaxation time",
                "Relaxation time  (s)",
                "Time-dependent vibrational relaxation estimate.",
            ),
            Incubation => (
                "Incubation time",
                "Incubation time  (s)",
                "Incubation time reported by the prepared calculation.",
            ),
            Collisions => (
                "Collision numbers",
                "Number of collisions",
                "Collision count per well in the prepared experiment.",
            ),
            Balance => (
                "Balance error",
                "Balance deviation",
                "Normalized imbalance, or absolute imbalance before injection.",
            ),
            ComparisonYield => (
                "Direct & CSE cumulative yields",
                "Cumulative yield  (amount)",
                "Matched samples in the direct and reduced descriptions.",
            ),
            ComparisonPopulation => (
                "Direct & CSE populations",
                "Population  (amount)",
                "Populations in the common comparison basis.",
            ),
            Absolute => (
                "Direct vs CSE · absolute error",
                "Absolute deviation",
                "Largest absolute deviation on the output grid.",
            ),
            SteadyBalance => ("Steady-state mass balance", "Total fraction", "Sum of all steady exit, stabilization and sink fractions. The target is 1."),
            SteadyResidual => ("Steady-state solve residual", "Relative residual", "Relative residual of J N = F for the specified formation source."),
            SumRule => ("Thermal sum rule", "Relative deviation", "Relative difference |λ₁ − k_uni| / k_uni for the thermal eigenpair."),
            EigenRatio => ("Thermal mode separation", "λ₂ / k_uni", "Second eigenvalue divided by the thermal loss rate. Larger values indicate greater separation."),
            PrecisionFloor => ("Eigenvalue precision floor", "Precision floor  (s⁻¹)", "Numerical resolution estimate for the decay eigenvalues."),
            ChemicalEigenvalues => ("Chemical eigenvalues", "Eigenvalue  (s⁻¹)", "CSE decay modes in solver order at each bath. Mode indices do not identify a fixed well across mergers."),
            RelaxationEigenvalue => ("Lowest relaxation eigenvalue", "Eigenvalue  (s⁻¹)", "Lowest relaxation eigenvalue above the CSE subspace, as printed with each rate matrix."),
            ModeProjection => ("Relaxational projections", "Projection", "Relaxational projections from the CSE matrix header in solver order."),
            SpeciesCount => ("Kinetic species count", "Number of species", "Number of retained CSE species after well merging."),
            Separation => ("CSE mode separation", "λ_N / λ_(N+1)", "Last chemical eigenvalue divided by the lowest relaxation eigenvalue."),
            CseErrors => ("CSE numerical errors", "Dimensionless deviation", "Loss and detailed balance, eigenpair residual and orthogonality diagnostics. Check solver status before interpretation."),
            CseCondition => ("CSE conditioning", "Dimensionless ratio", "Condition estimates for the CSE projection and yield chain, and the reported cancellation ratio."),
            SpectralReturn => ("CSE spectral return", SECOND, "Prompt and eventual spectral return coefficients and the absolute deviation of the prompt return."),
            YieldErrors => ("Long-time yield diagnostics", "Dimensionless deviation", "Loss balance, fate normalization and eventual return checks for the reduced yield chain."),
            CaptureResidual => ("Capture fate residual", SECOND, "Residual in the balance of capture and eventual fates."),
            Relative => (
                "Direct vs CSE · relative error",
                "Relative deviation",
                "Largest reported relative deviation on the output grid.",
            ),
        };
        Info { name, axis, help }
    }

    /// Default to a logarithmic ordinate only for rate-like quantities.
    /// Actual positivity is checked separately before setting this default.
    pub fn rates(self) -> bool {
        matches!(self.info().axis, FIRST | SECOND)
    }
}

/// Constant conditions belong to one sample. A piecewise bath has no
/// single temperature or pressure and is plotted only as a time history.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Bath {
    pub kelvin: f64,
    pub torr: f64,
}

impl Bath {
    /// Accept positive, finite physical conditions only. The CSV uses
    /// Torr for pressure regardless of the units selected in the editor.
    fn new(kelvin: f64, torr: f64) -> Option<Self> {
        (kelvin.is_finite() && kelvin > 0. && torr.is_finite() && torr > 0.)
            .then_some(Self { kelvin, torr })
    }

    /// Parse the exact fixed-bath title emitted for time histories. Static
    /// lists in the deck may be superseded by explicit bath segments.
    fn title(title: &str) -> Option<Self> {
        let (_, v) = title.split_once("T = ")?;
        let (t, v) = v.split_once(" K, p = ")?;
        let (p, _) = v.split_once(" Torr")?;
        Self::new(t.parse().ok()?, p.parse().ok()?)
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Sample {
    pub bath: Option<Bath>,
    pub seconds: Option<f64>,
    pub value: Option<f64>,
}

pub(super) type Channels = BTreeMap<String, Vec<Sample>>;

/// A run has just one in-memory series for each observable and channel.
/// Missing cells are retained to break curve segments at failed conditions.
pub(super) struct Book {
    pub run: Run,
    /// Optional exact input and model match for a MESS overlay. In
    /// particular a familiar filename or product label is insufficient.
    pub matched: Option<super::examples::Example>,
    pub reactant: Option<String>,
    /// Origin and normalization of the recorded time coordinate. An old
    /// CSV with no solution metadata must not be called a unit pulse.
    pub time_source: Option<&'static str>,
    /// Keep the solver's order in a transient network (e.g. G2 before
    /// G13). The map of samples itself is sorted by exact channel name.
    pub time_columns: BTreeMap<Quantity, Vec<String>>,
    pub data: BTreeMap<Quantity, Channels>,
    pub warnings: Vec<String>,
}

/// Finite numeric entry with no imputation. Missing and non-finite fields
/// represent unavailable quantities rather than zero production rates.
fn cell(row: &[String], i: usize) -> Option<f64> {
    row.get(i)?
        .trim()
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
}

/// Translate a human-readable report group into one or more observables.
/// Diagnostic columns (for example return spectral errors and status codes)
/// must never be shown as rate coefficients. Only compare matching units
/// and denominators. Unrecognized columns remain in the table browser.
fn grid_column(title: &str, header: &str) -> Option<(Quantity, String)> {
    use Quantity::*;
    let (phase, group) = title.split_once(": ")?;
    if header.trim().is_empty() {
        return None;
    }
    let cse = phase == "CSE";
    let name = header.to_owned();
    let starts = |s: &str| group.starts_with(s);
    let qty = if starts("Yields (% of the formed adducts)") {
        Yield
    } else if starts("Prepared-source yields") {
        PreparedYield
    } else if starts("Yields without the return to") {
        let source = group
            .strip_prefix("Yields without the return to ")?
            .split_whitespace()
            .next()?;
        return Some((
            if group.contains("last output time") {
                EndNet
            } else {
                NetYield
            },
            format!("{name}  (excluding {source})"),
        ));
    } else if starts("Yields at the last output time") {
        EndYield
    } else if starts("Populations left in the wells") {
        EndPopulation
    } else if phase == "time integration" && starts("Total: populations + yields") {
        EndTotal
    } else if starts("Long-time yields, total") {
        LongTime
    } else if starts("Long-time yields, direct") {
        Direct
    } else if starts("Long-time yields, through") {
        Through
    } else if starts("Bimolecular-to-bimolecular yields") || starts("Bimolecular-to-well yields") {
        if cse {
            Prompt
        } else if group.contains("last output time") {
            EndProduct
        } else if group.contains("overall") {
            OverallYield
        } else {
            ProductYield
        }
    } else if phase == "MESS" && starts("Direct species branching") {
        SpeciesBranch
    } else if starts("Thermal branching") {
        Branch
    } else if starts("Thermal fate of ") {
        if cse {
            CseFate
        } else {
            let from = group
                .strip_prefix("Thermal fate of the molecules thermalized in ")?
                .strip_suffix(" (%)")?;
            return Some((Fate, format!("{from}  ·  {name}")));
        }
    } else if starts("Thermal rate coefficients (1/s)") {
        Thermal
    } else if starts("High-pressure rate coefficients") {
        HighPressure
    } else if starts("Chemical-activation rate coefficients") {
        Activation
    } else if starts("Prepared-source effective chemical-activation") {
        PreparedActivation
    } else if starts("Association by detailed balance") {
        Association
    } else if starts("Capture, return and net reaction of ") {
        let pair = group
            .strip_prefix("Capture, return and net reaction of ")?
            .split_whitespace()
            .next()?
            .trim_end_matches(':');
        let q = match header {
            "capture" | "return" | "net" => Capture,
            "return spectral" | "return abs. deviation" | "eventual return spectral" if cse => {
                SpectralReturn
            }
            _ => return None,
        };
        return Some((q, format!("{pair} {name}")));
    } else if starts("Bimolecular-to-bimolecular rate coefficients")
        || starts("Bimolecular-to-well rate coefficients")
    {
        if cse {
            Bimolecular
        } else if group.contains("last output time") {
            EndRate
        } else if group.contains("overall") {
            OverallRate
        } else {
            ProductRate
        }
    } else if cse && starts("Rate coefficients from ") {
        if group.ends_with("(1/s)") {
            Phenomenological
        } else if group.ends_with("(cm^3/s)") {
            if header.ends_with(" capture")
                || header.ends_with(" return")
                || header.ends_with(" net")
            {
                Capture
            } else if header.contains("->") {
                Bimolecular
            } else {
                return None;
            }
        } else {
            return None;
        }
    } else if cse && starts("Diagnostics of the CSE solution") {
        match header {
            "species" => SpeciesCount,
            "separation" => Separation,
            "loss balance" | "detailed bal." | "eigen rel. residual" | "orthogonality" => CseErrors,
            "projection cond." | "cancellation" => CseCondition,
            // Status codes are categorical and remain in the solver table.
            _ => return None,
        }
    } else if cse && starts("Yield chain diagnostics of ") {
        match header {
            "loss balance" | "fate mass deviation" | "eventual return relative deviation" => {
                YieldErrors
            }
            "chain inverse condition" => CseCondition,
            "capture fate residual (cm^3/s)" => CaptureResidual,
            _ => return None,
        }
    } else if cse && starts("Isomer-to-bimolecular equilibrium coefficients") {
        Kappa
    } else {
        return None;
    };
    Some((qty, name))
}

/// A time trace is an amount unless an explicit report table defines its
/// normalization. In particular a shaped pulse need not inject one molecule
/// in the observation window. Never label an arbitrary amount as percent.
pub(super) fn time_column(title: &str, h: &str) -> Option<(Quantity, String)> {
    use Quantity::*;
    let kind = if title.starts_with("CSE description in time") {
        if h.starts_with("Y(") {
            ComparisonYield
        } else if h.starts_with("X(") {
            ComparisonPopulation
        } else if h == "abs_deviation" {
            Absolute
        } else if h == "rel_deviation" {
            Relative
        } else {
            return None;
        }
    } else if h.starts_with("N(") {
        Population
    } else if h.starts_with("Y(") {
        TimeYield
    } else if h.starts_with("q(") {
        Flux
    } else if h.starts_with("injected(") {
        Injected
    } else if h.starts_with("E(") {
        Mean
    } else if h.starts_with("tail(") {
        Tail
    } else if h == "k_inst" {
        Hazard
    } else if h == "balance" {
        Balance
    } else if h.starts_with("r(") || h.starts_with("R(") {
        Coefficient
    } else if h.starts_with("k^e(") {
        Effective
    } else if h.starts_with("sd(") {
        Spread
    } else if h.starts_with("dE/dt(") {
        EnergyRate
    } else if h.starts_with("E_f(") {
        FinalEnergy
    } else if h.starts_with("tau_vib(") {
        Relaxation
    } else if h == "t_inc" {
        Incubation
    } else if h.starts_with("Z(") {
        Collisions
    } else if title.starts_with("time evolution:")
        && (h.contains("->") || h.starts_with("escape(") || h.starts_with("stab("))
    {
        // Direct runs use the bare channel name for cumulative yield.
        // Match it last so q(A->P) can never be mistaken for Y(A->P).
        TimeYield
    } else {
        return None;
    };
    let label = if kind == TimeYield {
        h.strip_prefix("Y(")
            .and_then(|v| v.strip_suffix(')'))
            .unwrap_or(h)
    } else {
        h
    };
    Some((kind, label.to_owned()))
}

impl Book {
    /// Use the actual time columns before the deck's example defaults.
    /// An input can be run with a different method via the run controls.
    pub fn preferred(&self) -> Quantity {
        use Quantity::*;
        if self.data.contains_key(&Population) {
            return Population;
        }
        if let Some(example) = self.matched {
            return example.info().sample.initial;
        }
        [OverallYield, ProductYield, LongTime]
            .into_iter()
            .find(|q| {
                self.data
                    .get(q)
                    .is_some_and(|c| c.contains_key("R->P5") && c.contains_key("R->P7"))
            })
            .or_else(|| {
                [Thermal, Yield, PreparedYield, LongTime, Phenomenological]
                    .into_iter()
                    .find(|q| self.data.contains_key(q))
            })
            .or_else(|| self.data.keys().next().copied())
            .unwrap_or(LongTime)
    }

    /// Recognize the labeled product pair on a modified copy for the
    /// selection and numerical readout only. An overlay still requires
    /// the digest and settings of a complete, verified baseline.
    pub fn gamma_channels(&self) -> bool {
        self.matched.is_some()
            || self.data.values().any(|c| {
                ["R->P5", "R->P7", "R->escape(G4)"]
                    .iter()
                    .all(|l| c.contains_key(*l))
            })
    }

    /// Parse one completed, contract-checked result set. The production CSV
    /// reader enforces its per-file byte and row limits. File processing
    /// occurs on a worker, with only the compact series returned to the UI.
    pub fn load(run: Run, remaining: &mut usize) -> Result<Self, String> {
        let outcome = run.outcome();
        let primary = results::load_csv_document(&outcome.csv_path)?;
        let tables = results::load_csv_document(&outcome.tables_csv_path)?;
        Self::read(run, &primary, &tables, remaining)
    }

    /// Reject balance failures for quantitative overlays, keeping their
    /// raw diagnostics available in the original result. Preserve other
    /// solver warnings and surface them alongside every affected figure.
    pub fn read(
        run: Run,
        primary: &CsvDocument,
        tables: &CsvDocument,
        remaining: &mut usize,
    ) -> Result<Self, String> {
        let summary = Summary::read_pair(primary, tables);
        if let Some(error) = summary.invalid {
            return Err(error);
        }
        let mut warnings = summary.warnings;
        if run.record.state == State::Legacy {
            warnings.push(
                "Earlier run without a recorded process exit status. Check the original log."
                    .into(),
            );
        }
        // The named incoming pair is explicit in the report even when a
        // CLI override changed it relative to the original input document.
        let reactant = tables.tables.iter().find_map(|t| {
            t.title
                .split_once("Capture, return and net reaction of ")
                .and_then(|(_, v)| v.split_whitespace().next())
                .map(|x| x.trim_end_matches(':').to_owned())
        });
        let time_source = if primary
            .tables
            .iter()
            .any(|t| t.title.starts_with("prepared time integration"))
        {
            Some("Prepared source")
        } else {
            primary.model_settings.iter().find_map(|setting| {
                let plan = setting.strip_prefix("setting.solution: TimeIntegration(")?;
                if plan.contains("initial_state: Pulse") {
                    Some("Pulse · unit initial amount")
                } else if plan.contains("initial_state: ContinuousFormation") {
                    Some("Continuous formation · 1 unit/s")
                } else {
                    None
                }
            })
        };
        let mut book = Self {
            run,
            matched: super::examples::Example::matching_gamma(primary, tables),
            reactant,
            time_source,
            time_columns: BTreeMap::new(),
            data: BTreeMap::new(),
            warnings,
        };
        for table in &tables.tables {
            if table.headers.first().is_none_or(|h| h != "T[K]")
                || table.headers.get(1).is_none_or(|h| h != "P[Torr]")
            {
                continue;
            }
            book.grid(table, remaining, false)?;
        }
        for table in &primary.tables {
            if table.headers.first().is_some_and(|s| s == "t[s]") {
                book.time(table, remaining)?;
            } else if table.headers.first().is_some_and(|s| s == "T[K]")
                && table.headers.get(1).is_some_and(|h| h == "P[Torr]")
            {
                book.grid(table, remaining, true)?;
            }
        }
        book.cse_spectra(primary, remaining)?;
        book.species_branching(tables, remaining)?;
        // Use the very same single-channel test as Overview. Keep the
        // original printed values in Tables for independent verification.
        if summary.association_ambiguous {
            book.data.remove(&Quantity::Association);
        }
        book.data.retain(|_, channels| {
            channels.retain(|_, samples| samples.iter().any(|s| s.value.is_some()));
            !channels.is_empty()
        });
        if book.data.is_empty() {
            return Err(
                "No supported finite observable was found. Open Tables and choose All solver tables for the original columns."
                    .into(),
            );
        }
        Ok(book)
    }

    /// Reproduce the branching convention of the Gamma workbooks. Use
    /// the named incoming pair and both CSE tables of *direct* rates
    /// (cm³ molecule⁻¹ s⁻¹). Sum transitions into distinct molecular
    /// species, including stabilized wells. Omit the incoming diagonal
    /// and the non-species escape sink. Signed projections are retained
    /// as diagnostics. This is neither a long-time fate nor the solver's
    /// prompt yield, whose denominator includes escape.
    ///
    /// Index by exact T [K] and p [Torr], never by position across tables.
    /// A missing, nonfinite or repeated term invalidates the denominator
    /// for that bath. No partial sum or zero imputation is permissible.
    fn species_branching(
        &mut self,
        tables: &CsvDocument,
        remaining: &mut usize,
    ) -> Result<(), String> {
        let Some(source) = self.reactant.as_deref() else {
            return Ok(());
        };
        let Some(rates) = self.data.get(&Quantity::Bimolecular) else {
            return Ok(());
        };
        let mut channels = Vec::new();
        for group in [
            "CSE: Bimolecular-to-bimolecular rate coefficients",
            "CSE: Bimolecular-to-well rate coefficients",
        ] {
            let mut matching = tables.tables.iter().filter(|t| t.title.starts_with(group));
            let (Some(t), None) = (matching.next(), matching.next()) else {
                return Ok(());
            };
            let n = channels.len();
            for label in t.headers.iter().skip(2) {
                let Some((from, to)) = label.split_once("->") else {
                    return Ok(());
                };
                if from != source || from == to || to.starts_with("escape(") {
                    continue;
                }
                let Some(rows) = rates.get(label) else {
                    return Ok(());
                };
                if channels.iter().any(|(name, _)| *name == label) {
                    return Ok(());
                }
                channels.push((label, rows));
            }
            if channels.len() == n {
                return Ok(());
            }
        }
        let key = |b: Bath| (b.kelvin.to_bits(), b.torr.to_bits());
        let mut sums = BTreeMap::new();
        for (index, (_, rows)) in channels.iter().enumerate() {
            for s in *rows {
                let Some(bath) = s.bath else { continue };
                let (count, sum) = sums.entry(key(bath)).or_insert((0usize, Some(0.0)));
                *sum = if *count == index {
                    sum.zip(s.value).map(|(total, v)| total + v)
                } else {
                    None
                };
                *count += 1;
            }
        }
        let mut branching = Channels::new();
        for &(name, samples) in &channels {
            Self::reserve(remaining, samples.len())?;
            let percentages = samples
                .iter()
                .map(|s| {
                    let value = s
                        .bath
                        .and_then(|b| sums.get(&key(b)))
                        .filter(|(count, _)| *count == channels.len())
                        .and_then(|(_, sum)| *sum)
                        .filter(|sum| sum.is_finite() && *sum > 0.)
                        .zip(s.value)
                        .map(|(denominator, k)| 100. * (k / denominator))
                        .filter(|v| v.is_finite());
                    Sample { value, ..*s }
                })
                .collect();
            branching.insert(name.clone(), percentages);
        }
        self.data.insert(Quantity::SpeciesBranch, branching);
        Ok(())
    }

    /// Keep a bounded memory budget over the whole selected set, including
    /// missing observations that are essential to show gaps in curves.
    fn reserve(remaining: &mut usize, n: usize) -> Result<(), String> {
        *remaining = remaining.checked_sub(n).ok_or(
            "The comparison exceeds the plot memory budget. Select fewer runs or use the raw result tables.",
        )?;
        Ok(())
    }

    /// Form complete T,p curves from report groups, including the reversed
    /// product rows of a CSE solution. One well may be merged into another
    /// at high T or low p. Its absent entries stay missing at that condition.
    fn grid(
        &mut self,
        table: &CsvTable,
        remaining: &mut usize,
        primary: bool,
    ) -> Result<(), String> {
        // The primary table contains additional well diagnostics. The
        // repeated header fpop(well) refers to two different population
        // vectors. Identify the solver schema using the companion columns,
        // never the last free-text comment in the title.
        let steady = primary && table.headers.iter().any(|h| h == "k_tot[1/s]");
        let eigen = primary && table.headers.iter().any(|h| h == "lambda_1[1/s]");
        let mut counts = BTreeMap::new();
        for (i, h) in table.headers.iter().enumerate().skip(2) {
            let column = if primary {
                // In chemical_activation_driver the source F is normalized
                // to unit influx and J N = F. The steady loss is 1 / sum N
                // in s^-1. It is independent of the thermal sum rule used
                // to evaluate k_uni. Fractions are dimensionless.
                match (steady, eigen, h.as_str()) {
                    (true, false, "k_tot[1/s]") => Some((Quantity::SteadyLoss, "k_tot".to_owned())),
                    (true, false, "mass_balance") => {
                        Some((Quantity::SteadyBalance, "mass balance".into()))
                    }
                    (true, false, "residual") => {
                        Some((Quantity::SteadyResidual, "residual".into()))
                    }
                    // These three are also in the companion diagnostics
                    // group. Use the primary values exactly once.
                    (false, true, "precision_floor[1/s]") => {
                        Some((Quantity::PrecisionFloor, "floor".into()))
                    }
                    (false, true, "sum_rule_deviation") => {
                        Some((Quantity::SumRule, "sum rule".into()))
                    }
                    (false, true, "lambda_2/k_uni") => {
                        Some((Quantity::EigenRatio, "λ₂ / k_uni".into()))
                    }
                    (true, false, h) => h
                        .strip_prefix("fpop(")
                        .and_then(|v| v.strip_suffix(')'))
                        .map(|w| (Quantity::SteadyPopulation, w.to_owned()))
                        .or_else(|| {
                            h.strip_prefix("<E>(")
                                .and_then(|v| v.strip_suffix(")[cm-1]"))
                                .map(|w| (Quantity::SteadyEnergy, w.to_owned()))
                        }),
                    (false, true, h) => h
                        .strip_prefix("fpop(")
                        .and_then(|v| v.strip_suffix(')'))
                        .map(|w| (Quantity::ThermalPopulation, w.to_owned())),
                    _ => None,
                }
            } else {
                grid_column(&table.title, h)
            };
            let Some((qty, mut label)) = column else {
                continue;
            };
            let index = counts.entry((qty, label.clone())).or_insert(0);
            *index += 1;
            if *index > 1 {
                label.push_str(&format!("  [{}]", *index));
            }
            Self::reserve(remaining, table.rows.len())?;
            let series = self.data.entry(qty).or_default().entry(label).or_default();
            for row in &table.rows {
                let bath = cell(row, 0)
                    .zip(cell(row, 1))
                    .and_then(|(t, p)| Bath::new(t, p))
                    .ok_or_else(|| {
                        format!("Invalid temperature or pressure in {}.", table.title)
                    })?;
                series.push(Sample {
                    bath: Some(bath),
                    seconds: None,
                    value: cell(row, i),
                });
            }
        }
        Ok(())
    }

    /// Read a single condition as printed in the primary title. Explicit
    /// bath histories are kept separate from constant-temperature scans.
    fn time(&mut self, table: &CsvTable, remaining: &mut usize) -> Result<(), String> {
        let bath = Bath::title(&table.title);
        if bath.is_none() && !table.title.contains("bath history") {
            self.warnings.push(format!(
                "Unable to identify bath conditions in {}. The trace is omitted.",
                table.title
            ));
            return Ok(());
        }
        let mut counts = BTreeMap::new();
        for (i, h) in table.headers.iter().enumerate().skip(1) {
            let Some((qty, mut label)) = time_column(&table.title, h) else {
                continue;
            };
            let n = counts.entry((qty, label.clone())).or_insert(0);
            *n += 1;
            if *n > 1 {
                label.push_str(&format!("  [{}]", *n));
            }
            Self::reserve(remaining, table.rows.len())?;
            let series = self
                .data
                .entry(qty)
                .or_default()
                .entry(label.clone())
                .or_insert_with(|| {
                    self.time_columns.entry(qty).or_default().push(label);
                    Vec::new()
                });
            for row in &table.rows {
                let t = cell(row, 0)
                    .filter(|v| *v >= 0.)
                    .ok_or_else(|| format!("Invalid sample time in {}.", table.title))?;
                series.push(Sample {
                    bath,
                    seconds: Some(t),
                    value: cell(row, i),
                });
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::{archive::Record, results::parse_csv_document};
    use super::*;

    /// Isolate the same schema the production parser gets from the CLI.
    fn example(main: &str, extra: &str) -> Result<Book, String> {
        let primary = parse_csv_document(main)?;
        let tables = parse_csv_document(extra)?;
        let run = Run {
            directory: "here".into(),
            index: 5,
            record: Record {
                system: "Ref".into(),
                note: String::new(),
                method: "CSE".into(),
                bath: String::new(),
                state: State::Complete,
            },
        };
        Book::read(run, &primary, &tables, &mut 10000)
    }

    /// Direct integration uses bare exit names. Historical results lack
    /// instantaneous flux. An end-point scan must never replace the time
    /// grid, even if a channel name and the temperature grid are shared.
    #[test]
    fn direct_time_curves_restore_all_seconds_and_keep_exit_columns_distinct() {
        use super::super::plotting::{Along, Options, Selection};
        use Quantity::*;
        let main = "# time evolution: T = 300 K, p = 760 Torr\n\
            t[s],N(G2),N(G4),G4->P5,escape(G4),q(G4->P5),q(escape(G4)),injected(entrance),k_inst,balance\n\
            1e-9,0.8,0.1,0.08,0.02,0.4,0.05,1,0.5,0\n\
            1e-3,0,0,0.95,0.05,0,0,1,,0\n";
        let end = "# time integration: Populations left in the wells at the last output time (% of the formed adducts)\n\
            T[K],P[Torr],N(G2),N(G4)\n300,760,0,0\n400,760,0,0\n";
        let book = example(main, end).unwrap();
        assert_eq!(book.preferred(), Population);
        assert_eq!(book.data[&TimeYield].len(), 2);
        assert_eq!(book.data[&TimeYield]["G4->P5"][1].value, Some(0.95));
        assert_eq!(book.data[&Flux]["q(G4->P5)"][0].value, Some(0.4));
        assert_eq!(book.data[&Hazard]["k_inst"][1].value, None);
        let books = [book];
        let mut o = Options::new(&books, EndPopulation);
        assert_eq!(o.along, Along::Temperature);
        for q in [Population, TimeYield, Flux, Injected, Hazard, Balance] {
            o.update(&books, q);
            assert_eq!(o.along, Along::Time);
            assert!(o.log_x);
            let selection = Selection::build(&books, &o).unwrap();
            assert!(selection.series.iter().all(|s| s.points.len() == 2));
            assert_eq!(
                selection.csv(&books, &o).lines().count(),
                1 + 2 * selection.series.len()
            );
        }
        o.update(&books, TimeYield);
        o.labels.remove("G4->P5");
        o.update(&books, Flux);
        assert_eq!(o.labels.iter().next().unwrap(), "q(escape(G4))");
        assert_eq!(o.labels.len(), 1);
        o.update(&books, TimeYield);
        assert_eq!(o.labels.iter().next().unwrap(), "escape(G4)");
        let legacy = example("# time evolution: T = 300 K, p = 760 Torr\nt[s],N(G2),G4->P5,escape(G4)\n1e-9,0.9,0.08,0.02\n", end).unwrap();
        assert_eq!(legacy.data[&TimeYield].len(), 2);
        assert!(!legacy.data.contains_key(&Flux));
        assert_eq!(legacy.time_source, None);
    }

    /// Assert that label, dimensionality and normalization come from the
    /// group title rather than from column position or a value's magnitude.
    /// Order the well rows differently from the product rows. The
    /// separate escape column must stay out of the workbook sum, even
    /// when negative, and a missing well must leave a gap at that bath.
    #[test]
    fn direct_species_branching_requires_every_named_rate_at_the_same_bath() {
        let grid = "# CSE: Bimolecular-to-bimolecular rate coefficients (cm^3/s)\nT[K],P[Torr],R->P7,R->P5,R->escape(G4)\n300,760,1e-14,4e-14,-2e-14\n310,760,1e-14,3e-14,0\n320,760,1e-14,2e-14,4e-14\n\n# CSE: Bimolecular-to-well rate coefficients (cm^3/s)\nT[K],P[Torr],R->G4,R->G2\n320,760,4e-14,3e-14\n310,760,,2e-14\n300,760,3e-14,2e-14\n\n# CSE: Capture, return and net reaction of R (cm^3/s)\nT[K],P[Torr],capture,return,net\n300,760,11e-14,3e-14,8e-14\n";
        let book = example("# run\nn\n1\n", grid).unwrap();
        let data = &book.data[&Quantity::SpeciesBranch];
        assert!(!data.contains_key("R->escape(G4)"));
        let p5 = &data["R->P5"];
        assert!((p5[0].value.unwrap() - 40.).abs() < 1e-10);
        assert!(p5[1].value.is_none());
        assert!((p5[2].value.unwrap() - 20.).abs() < 1e-10);
        assert!((data["R->P7"][0].value.unwrap() - 10.).abs() < 1e-10);
        let partial = grid.replace(
            "CSE: Bimolecular-to-well",
            "unavailable: Bimolecular-to-well",
        );
        let truncated = example("# run\nn\n1\n", &partial).unwrap();
        assert!(!truncated.data.contains_key(&Quantity::SpeciesBranch));
    }

    #[test]
    fn yields_capture_and_phenomenological_rates_have_separate_units() {
        let text="# CSE: Rate coefficients from A (1/s)\nT[K],P[Torr],A->P1,A->P2,A loss\n600,76,1e3,2e3,3e3\n800,76,4e3,,4e3\n\n# CSE: Bimolecular-to-bimolecular rate coefficients (chemical activation; G13 eq. 21): k(R -> P) (cm^3/s)\nT[K],P[Torr],R->P1,R->P2\n600,76,1e-12,2e-12\n\n# CSE: Capture, return and net reaction of R (cm^3/s)\nT[K],P[Torr],capture,return,net,return spectral,return abs. deviation,return status (0 Accepted; 1 Invalid; 2 NotEval.)\n600,76,3e-12,2e-12,1e-12,2e-12,0,0\n\n# CSE: Long-time yields, total (% of the eventual net reaction of R)\nT[K],P[Torr],R->P1,R->P2\n600,76,25,75\n";
        let b = example("# one table\nsamples\n1\n", text).unwrap();
        assert_eq!(b.data[&Quantity::LongTime]["R->P2"][0].value, Some(75.));
        assert_eq!(b.data[&Quantity::Capture].len(), 3);
        assert_eq!(
            b.data[&Quantity::Capture]["R capture"][0].value,
            Some(3e-12)
        );
        assert_eq!(b.data[&Quantity::Phenomenological]["A->P2"][1].value, None);
        assert_eq!(
            b.data[&Quantity::Bimolecular]["R->P2"][0].value,
            Some(2e-12)
        );
        assert_ne!(
            Quantity::Phenomenological.info().axis,
            Quantity::Bimolecular.info().axis
        );
    }

    /// Steady and thermal rows can have identical conditions and fpop
    /// headings. Each fraction must use the population in its own row.
    #[test]
    fn primary_steady_loss_and_populations_remain_distinct_from_thermal_data() {
        let main = "# final steady state\nT[K],P[Torr],k_tot[1/s],fpop(W),<E>(W)[cm-1],mass_balance\n1000,760,2e5,0.65,1200,1.0\n\n# sum rule\nT[K],P[Torr],lambda_1[1/s],k_uni[1/s],fpop(W)\n1000,760,3e4,3e4,0.92\n";
        let tables =
            "# thermal rate coefficients: Thermal rate coefficients (1/s)\nT[K],P[Torr],k_uni,lambda_1\n1000,760,3e4,3e4\n";
        let b = example(main, tables).unwrap();
        for (q, name, expect) in [
            (Quantity::SteadyLoss, "k_tot", 2e5),
            (Quantity::Thermal, "k_uni", 3e4),
            (Quantity::SteadyPopulation, "W", 0.65),
            (Quantity::SteadyEnergy, "W", 1200.),
            (Quantity::ThermalPopulation, "W", 0.92),
        ] {
            let line = &b.data[&q][name];
            assert_eq!(line.len(), 1);
            assert_eq!(line[0].value, Some(expect));
        }
    }

    /// Prepared amounts are not multiplied by 100. Preserve the true
    /// sampling time and prevent a failed delivery check from being plotted.
    #[test]
    fn source_amounts_and_screening_are_not_normalized_twice() {
        let t = "# prepared time integration: T = 700 K, p = 76 Torr\nt[s],N(A),Y(A->P),balance\n1e-10,1.9,0.1,0\n1e-8,0.2,1.8,0\n";
        let other = "# example\nvalues\n1\n";
        let book = example(t, other).unwrap();
        let s = book.data[&Quantity::TimeYield]["A->P"][1];
        assert_eq!(s.seconds, Some(1e-8));
        assert_eq!(s.value, Some(1.8));
        assert_eq!(s.bath, Bath::new(700., 76.));
        assert!(example(&t.replace(",1.8,0", ",1.8,-1"), other).is_err());
        let hist = example(
            &t.replace(
                "T = 700 K, p = 76 Torr",
                "bath history of the Preparation block",
            ),
            other,
        )
        .unwrap();
        assert_eq!(hist.data[&Quantity::TimeYield]["A->P"][1].bath, None);
    }
}
