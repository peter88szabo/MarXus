//! CSE spectra are printed once above each species matrix. The remaining
//! CSE diagnostics have their own temperature and pressure tables.
use super::{Bath, Book, CsvDocument, Quantity, Sample};

/// One spectrum at a fixed bath. Mode numbers refer to the order in this
/// solution. Merging may reduce the number of chemical modes at a new bath.
struct Spectrum {
    bath: Bath,
    chemical: Vec<Option<f64>>,
    relaxation: Option<f64>,
    projections: Vec<Option<f64>>,
    floor: Option<f64>,
}

/// Recover only the explicitly labelled fields of the MarXus matrix
/// header. The printed precision is authoritative for archived results.
/// Nonfinite or missing entries remain gaps, with no interpolation or
/// replacement by a diagonal rate from the species matrix.
fn spectrum(title: &str) -> Option<Spectrum> {
    let bath = Bath::title(title)?;
    let number = |s: &str| s.trim().parse::<f64>().ok().filter(|v| v.is_finite());
    let modes = |s: &str| s.split(',').map(number).collect::<Vec<_>>();
    let (_, values) = title.split_once("chemical eigenvalues [1/s]: ")?;
    let (chemical, more) = values.split_once("; lowest relaxation eigenvalue ")?;
    let relaxation = more.split_once(" 1/s").and_then(|(s, _)| number(s));
    let projections = more
        .split_once("; relaxational projections ")
        .and_then(|(_, s)| s.split_once(';'))
        .map_or_else(Vec::new, |(s, _)| modes(s));
    let floor = more
        .split_once("; precision floor ")
        .and_then(|(_, s)| s.strip_suffix(" 1/s"))
        .and_then(number);
    Some(Spectrum {
        bath,
        chemical: modes(chemical),
        relaxation,
        projections,
        floor,
    })
}

impl Book {
    /// Index chemical decay rates, the lowest relaxation rate and the
    /// precision floor (all s⁻¹) separately from dimensionless projections.
    /// Pad missing modes across baths so plots break at a well merger.
    /// Exclude the following κ matrix, which represents the same bath.
    pub(super) fn cse_spectra(
        &mut self,
        primary: &CsvDocument,
        remaining: &mut usize,
    ) -> Result<(), String> {
        let spectra: Vec<_> = primary
            .tables
            .iter()
            .filter(|t| t.headers.first().is_some_and(|h| h == "From\\To"))
            .filter_map(|t| spectrum(&t.title))
            .collect();
        if spectra.is_empty() {
            return Ok(());
        }
        let mut add = |q: Quantity, name: String, get: &dyn Fn(&Spectrum) -> Option<f64>| {
            Self::reserve(remaining, spectra.len())?;
            let samples = spectra
                .iter()
                .map(|s| Sample {
                    bath: Some(s.bath),
                    seconds: None,
                    value: get(s),
                })
                .collect();
            self.data.entry(q).or_default().insert(name, samples);
            Ok::<(), String>(())
        };
        for index in 0..spectra.iter().map(|s| s.chemical.len()).max().unwrap_or(0) {
            add(
                Quantity::ChemicalEigenvalues,
                format!("λ{}", index + 1),
                &|s| s.chemical.get(index).copied().flatten(),
            )?;
        }
        for index in 0..spectra
            .iter()
            .map(|s| s.projections.len())
            .max()
            .unwrap_or(0)
        {
            add(
                Quantity::ModeProjection,
                format!("Mode {}", index + 1),
                &|s| s.projections.get(index).copied().flatten(),
            )?;
        }
        add(Quantity::RelaxationEigenvalue, "λ relax".into(), &|s| {
            s.relaxation
        })?;
        add(Quantity::PrecisionFloor, "floor".into(), &|s| s.floor)
    }
}
