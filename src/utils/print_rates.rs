#![allow(non_snake_case)]
use std::fs;
use std::io::Write;

use crate::utils::provenance::{write_header as write_provenance_header, RunProvenance};

/// Original public API, retained for downstream callers and its original output format.
#[allow(dead_code)] // The explicit legacy demo uses the provenance-returning variant below.
pub fn print_rrkm_rates(
    file_name: &str,
    nbin_dH0: usize,
    nebin: usize,
    dE: f64,
    dH0: f64,
    kRRKM: &[f64],
) {
    write_rrkm_rates(file_name, nbin_dH0, nebin, dE, dH0, kRRKM, None);
}

/// RRKM table writer with a versioned provenance header.
pub fn print_rrkm_rates_with_provenance(
    file_name: &str,
    nbin_dH0: usize,
    nebin: usize,
    dE: f64,
    dH0: f64,
    kRRKM: &[f64],
    provenance: &RunProvenance,
) {
    write_rrkm_rates(file_name, nbin_dH0, nebin, dE, dH0, kRRKM, Some(provenance));
}

fn write_rrkm_rates(
    file_name: &str,
    nbin_dH0: usize,
    nebin: usize,
    dE: f64,
    dH0: f64,
    kRRKM: &[f64],
    provenance: Option<&RunProvenance>,
) {
    let mut file = fs::File::create(file_name).unwrap();
    if let Some(provenance) = provenance {
        write_provenance_header(&mut file, provenance).unwrap();
    }

    // Write the header line
    writeln!(
        &mut file,
        "{:>15} {:>15} {:>15} {:>15}",
        "E[cm-1]", "E-dH0[cm-1]", "rate(s-1)", "lifetime(s)"
    )
    .unwrap();

    // Write the data
    for i in nbin_dH0..=nebin {
        let ene = i as f64 * dE;
        writeln!(
            &mut file,
            "{:>15.1} {:>15.1} {:>15.6e} {:>15.6e}",
            ene,
            ene - dH0,
            kRRKM[i],
            1.0 / kRRKM[i]
        )
        .unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::provenance::{CodeProvenance, PROVENANCE_SCHEMA};

    #[test]
    fn original_and_provenance_apis_have_their_own_output_contracts() {
        let stem = format!("marxus_print_rates_test_{}", std::process::id());
        let original_path = std::env::temp_dir().join(format!("{stem}_original.dat"));
        let stamped_path = std::env::temp_dir().join(format!("{stem}_stamped.dat"));
        let rates = [1.0, 2.0];

        // This call is also the downstream source-compatibility regression for the original six arguments.
        print_rrkm_rates(original_path.to_str().unwrap(), 0, 1, 1.0, 0.0, &rates);
        let original = std::fs::read_to_string(&original_path).unwrap();
        assert!(!original.contains(PROVENANCE_SCHEMA));
        assert!(original.contains("E[cm-1]"));

        let provenance = RunProvenance {
            code: CodeProvenance {
                revision: None,
                dirty: None,
                package_version: env!("CARGO_PKG_VERSION"),
                toolchain: None,
            },
            settings: vec![("test".into(), "value".into())],
        };
        print_rrkm_rates_with_provenance(
            stamped_path.to_str().unwrap(),
            0,
            1,
            1.0,
            0.0,
            &rates,
            &provenance,
        );
        let stamped = std::fs::read_to_string(&stamped_path).unwrap();
        assert_eq!(stamped.matches(PROVENANCE_SCHEMA).count(), 1);
        assert!(stamped.starts_with(&format!("# {PROVENANCE_SCHEMA}\n")));
        assert!(stamped.contains("# setting.test: value\n"));
        assert!(stamped.contains("E[cm-1]"));

        std::fs::remove_file(original_path).unwrap();
        std::fs::remove_file(stamped_path).unwrap();
    }
}
