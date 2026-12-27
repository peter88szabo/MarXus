//! Regression checks for historical validation data. No archived input
//! or reference rate is offered as a runnable Workbench calculation.

const VINYL: &str =
    include_str!("../../../../validation/c2h3_mess_example/olzmann_comparison_table.csv");
const ROTORS: &str =
    include_str!("../../../../validation/c2h4_ho2_hindered_rotors/rate_comparison.csv");
const LEVELS: &str = include_str!(
    "../../../../validation/c2h4_ho2_hindered_rotors/electronic_levels_comparison.csv"
);
const ACETYL: &str = include_str!("../../../../validation/acetyl_o2_mesmer/comparison_table.csv");

/// Preserve the MESS comparison tables independently of the runnable
/// examples. Check their row and column counts and each reference/solver
/// rate pair, including signed entries. Rates have the recorded units of
/// s⁻¹ or cm³ molecule⁻¹ s⁻¹ according to the reaction order.
#[test]
fn archived_mess_rates_keep_their_source_schema() {
    for (text, rows, columns, reference) in
        [(VINYL, 40, 16, 3), (ROTORS, 180, 8, 5), (LEVELS, 96, 8, 3)]
    {
        let data = text.lines().skip(1).filter(|line| !line.is_empty());
        assert_eq!(data.clone().count(), rows);
        for line in data {
            let fields: Vec<_> = line.split(',').collect();
            assert_eq!(fields.len(), columns);
            for rate in &fields[reference..=reference + 1] {
                assert!(rate.parse::<f64>().is_ok(), "{line}");
            }
        }
    }
}

/// Check the three MESMER variants separately. The input name precedes a
/// quoted reference and quantity, either of which may contain commas. The
/// last five fields are temperature (K), pressure (Torr), rate pair and
/// 100 × (MarXus / MESMER − 1). Keep the unresolved Int1 deviation visible.
#[test]
fn acetyl_rows_retain_the_variant_and_unresolved_loss() {
    let mut counts = [0; 3];
    let mut has_association = false;
    for line in ACETYL.lines().skip(1).filter(|line| !line.is_empty()) {
        let (deck, row) = line.split_once(',').unwrap();
        let index = match deck {
            "acetyl_o2" => 0,
            "acetyl_o2_zpe_eckart" => 1,
            "acetyl_o2_250K" => 2,
            _ => panic!("Unknown acetyl validation input {deck}"),
        };
        let fields: Vec<_> = row.rsplitn(6, ',').collect();
        assert_eq!(fields.len(), 6);
        for rate in &fields[1..=2] {
            assert!(rate.parse::<f64>().is_ok(), "{line}");
        }
        if index == 0 {
            if counts[index] == 0 {
                assert!(fields[5].ends_with(",Int1 loss"));
                assert_eq!(fields[0], "-29.3615");
            }
            has_association |= fields[5].contains("k_inf, cm3/s");
        }
        counts[index] += 1;
    }
    assert_eq!(counts, [36, 15, 15]);
    assert!(has_association);
}
