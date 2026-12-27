//! Describe a preparation without changing the source or inventing a
//! distribution. Inline previews use the production grammar. The checked
//! preview may also use the auxiliary files from the immutable run snapshot.

use crate::masterequation::preparation_input::{
    parse_preparation, DistributionSpec, PreparationSpec,
};
use crate::masterequation::source_profiles::TimeProfile;

/// A fallible preview of the specified input before the solver builds its
/// grained distribution. Population amounts are in the user's input units.
/// The actual reference energies and any truncation remain in the report.
#[derive(Clone, Debug, Default)]
pub(super) struct Experiment {
    pub description: String,
    pub bath: Option<String>,
    pub gaussian: bool,
}

impl Experiment {
    /// Reading the network overview must never follow a File entry in the
    /// process working directory. Defer external data to checked snapshots.
    pub fn preview(lines: &[String]) -> Self {
        if lines
            .iter()
            .any(|s| s.split_whitespace().next() == Some("File"))
        {
            return Self {
                description: "External data · check the input for a full summary".into(),
                ..Default::default()
            };
        }
        match parse_preparation(lines) {
            Ok(spec) => Self::describe(&spec),
            Err(_) => Self {
                description: "Check the Preparation block in the source".into(),
                ..Default::default()
            },
        }
    }

    /// Keep a time-localized initial population distinct from a prescribed
    /// source rate. The bath affects collision and entrance temperatures,
    /// which can differ from a thermal preparation temperature.
    pub fn describe(spec: &PreparationSpec) -> Self {
        let mut parts = Vec::new();
        if let Some(init) = &spec.initial {
            parts.push(format!(
                "At t = 0   ·   amount {}   ·   {}",
                init.amount,
                distribution(&init.distribution)
            ));
        }
        if let [source] = spec.sources.as_slice() {
            parts.push(format!(
                "Source {}   ·   {}   ·   {}",
                source.name,
                profile(&source.profile),
                distribution(&source.distribution)
            ));
        } else if !spec.sources.is_empty() {
            parts.push(format!("{} sources in the input", spec.sources.len()));
        }
        if parts.is_empty() {
            parts.push("No initial population or source".into());
        }
        let bath = spec.bath.as_ref().and_then(|segments| {
            let first = segments.first()?;
            Some(format!(
                "{} bath segment{}   ·   starts at {} K, {} Torr",
                segments.len(),
                if segments.len() == 1 { "" } else { "s" },
                first.temperature_kelvin,
                first.pressure_torr
            ))
        });
        Self {
            description: parts.join("\n"),
            bath,
            gaussian: spec.sources.iter().any(|s| has_gaussian(&s.profile)),
        }
    }
}

/// Preserve any thermal energy shift. For explicit energy data omit a
/// numerical center here because its reference depends on the distribution.
fn distribution(spec: &DistributionSpec) -> String {
    match spec {
        DistributionSpec::Thermal {
            well,
            temperature_kelvin,
            shift_cm1,
        } => {
            let mut s = format!("{well}, {temperature_kelvin} K Boltzmann population");
            if *shift_cm1 != 0. {
                s.push_str(&format!(", shift {shift_cm1} cm⁻¹"));
            }
            s
        }
        DistributionSpec::ThermalEntrance => "Entrance flux at the initial bath temperature".into(),
        DistributionSpec::Gaussian { well, .. } => format!("{well}, Gaussian in energy"),
        DistributionSpec::SingleEnergy { well, .. } => format!("{well}, single energy"),
        DistributionSpec::Tabulated { well, .. } => {
            format!("{well}, tabulated energy distribution")
        }
        DistributionSpec::Mixture(parts) => format!("Mixture of {} distributions", parts.len()),
    }
}

/// Physical time here is in seconds. A Gaussian width is its standard
/// deviation, distinct from the full width at half maximum or an energy width.
fn profile(p: &TimeProfile) -> String {
    match p {
        TimeProfile::Impulse { time_s, .. } => format!("Impulse at {time_s:.3e} s"),
        TimeProfile::Rectangular { start_s, end_s, .. } => {
            format!("Rectangle {start_s:.3e} to {end_s:.3e} s")
        }
        TimeProfile::Gaussian {
            centre_s, sigma_s, ..
        } => format!("Gaussian at {centre_s:.3e} s, σ = {sigma_s:.3e} s"),
        TimeProfile::Feed { start_s, .. } => format!("Feed starting at {start_s:.3e} s"),
        TimeProfile::PrecursorDecay { .. } => "Precursor decay".into(),
        TimeProfile::Tabulated { .. } => "Tabulated rate".into(),
        TimeProfile::Train(parts) => format!("Train of {} profiles", parts.len()),
    }
}

/// A smooth, very narrow pulse can fit between integrator stages. Flag
/// this profile type for conservation checks even inside a composite train.
fn has_gaussian(p: &TimeProfile) -> bool {
    match p {
        TimeProfile::Gaussian { .. } => true,
        TimeProfile::Train(profiles) => profiles.iter().any(has_gaussian),
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::super::examples::Example;
    use super::*;

    /// A thermal population at the bath temperature and a thermal entrance
    /// select different grains even when both refer to 1000 K.
    #[test]
    fn distinguish_preparation_temperature_and_entrance() {
        let text = |e: Example| {
            e.open()
                .unwrap()
                .summary
                .unwrap()
                .experiment
                .unwrap()
                .description
        };
        assert!(text(Example::Shock).contains("300 K Boltzmann"));
        assert!(text(Example::Equilibrium).contains("1000 K Boltzmann"));
        assert!(text(Example::Entrance).contains("Entrance flux"));
        assert!(Example::Thermal
            .open()
            .unwrap()
            .summary
            .unwrap()
            .experiment
            .is_none());
    }

    /// A mixed pulse train still needs a source-delivery warning.
    #[test]
    fn distinguish_a_gaussian_in_time_from_an_impulse() {
        let pulse = TimeProfile::Impulse {
            time_s: 0.,
            amount: 1.,
        };
        assert!(!has_gaussian(&pulse));
        let train = TimeProfile::Train(vec![
            pulse,
            TimeProfile::Gaussian {
                centre_s: 3.73e-7,
                sigma_s: 1e-10,
                amount: 1.,
            },
        ]);
        assert!(has_gaussian(&train));
        let p = Experiment::preview(&["Preparation".into(), "  File relative.txt".into()]);
        assert!(p.description.contains("External data"));
    }
}
