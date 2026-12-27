//! Parser for MarXus' comment-rich, titled CSV result output.
//!
//! MarXus writes provenance, deck information, warnings, and explanatory
//! comments alongside its machine-readable tables. Blank lines delimit
//! independent blocks. In a block containing CSV data, the first non-comment
//! line of each table segment is its header and subsequent non-comment lines
//! are rows. The first eligible `# ` comment before a header supplies the
//! table title; later comments before that header are annotations. Thus a
//! title followed by several `# not available:` lines keeps its original
//! title instead of treating every comment as a new table.
//!
//! Recognized MarXus metadata prefixes (provenance, `deck`, `solution
//! method`, `setting.*`, `source-*`, `note:`, `grain weights:`, and similar
//! writer diagnostics) are never titles. Comment-only blocks with no
//! eligible title or with an explicit unavailable marker are ignored.
//! Multiple apparent titles without data are considered ambiguous
//! metadata/comment runs and are also ignored. One apparent title without an
//! unavailable marker or a competing title remains a missing-header error.
//! Likewise, multiple apparent titles before one header are treated as a
//! title plus annotations because production writers use that layout for
//! explanations.
//!
//! A comment after rows can start a secondary table only when the following
//! data has header evidence (a new width with a matching row, a MarXus header
//! marker, or a numeric-to-text transition). This recovers the CSE `kappa`
//! tables written after another table without a blank line, while ordinary
//! comments between rows remain non-destructive. Otherwise row widths are
//! checked strictly.
//!
//! Fields are split on literal commas. Quoting and escaping are not part of
//! this format. Header and cell text is preserved exactly, including empty,
//! trailing, and whitespace-containing fields. Only completely empty lines
//! (after removing the `\r` from CRLF input) delimit blocks; whitespace-only
//! lines are data. Lines beginning with `#` but not `# ` are ignored as
//! comments rather than rejected.

/// Maximum CSV input size accepted by the GUI loader: 64 MiB.
pub const MAX_CSV_BYTES: u64 = 64 * 1024 * 1024;

/// Maximum number of data rows across all tables in one CSV document.
pub const MAX_CSV_ROWS: usize = 1_000_000;

/// One titled CSV table.
#[derive(Debug, Clone, Default)]
pub struct CsvTable {
    pub title: String,
    pub headers: Vec<String>,
    pub rows: Vec<Vec<String>>,
}

impl CsvTable {
    /// Extract a column as finite numbers for plotting.
    ///
    /// The returned vector has one entry per row. Empty, whitespace-only,
    /// unparseable, and nonfinite cells (including NaN and infinities) are
    /// represented by `None`. `None` for the outer option means that `index`
    /// is not a column in `headers`. Numeric conversion trims surrounding
    /// whitespace but does not modify the stored cell text.
    pub fn numeric_column(&self, index: usize) -> Option<Vec<Option<f64>>> {
        if index >= self.headers.len() {
            return None;
        }

        Some(
            self.rows
                .iter()
                .map(|row| {
                    row.get(index).and_then(|cell| {
                        let text = cell.trim();
                        if text.is_empty() {
                            return None;
                        }
                        text.parse::<f64>().ok().filter(|value| value.is_finite())
                    })
                })
                .collect(),
        )
    }
}

/// All tables in a titled CSV document.
#[derive(Debug, Clone, Default)]
pub struct CsvDocument {
    pub tables: Vec<CsvTable>,
    /// Solver diagnostics remain visible even if the numeric tables parse.
    pub warnings: Vec<String>,
    /// Printed decisions retain the unrounded solver's classification.
    pub agreements: Vec<String>,
    /// Model-defining provenance only. Omit run paths, timings and
    /// worker counts so a relocated replay can match its reference.
    pub(crate) model_settings: Vec<String>,
}

#[derive(Clone, Copy)]
struct SourceLine<'a> {
    number: usize,
    text: &'a str,
}

#[derive(Clone, Copy)]
struct Title<'a> {
    text: &'a str,
}

fn is_comment(line: &str) -> bool {
    line.starts_with('#')
}

/// Return the title text when a comment is eligible to name a table.
///
/// Indented comments are continuations/diagnostics, and comments without the
/// exact `# ` marker are ignored. The metadata prefixes below are emitted by
/// `deck_cli.rs`, `chemical_activation_driver.rs`, and `provenance.rs`.
fn title_candidate(line: &str) -> Option<&str> {
    let title = line.strip_prefix("# ")?;
    if title.is_empty()
        || title
            .chars()
            .next()
            .map(|character| character.is_whitespace())
            .unwrap_or(false)
        || is_metadata_text(title)
    {
        None
    } else {
        Some(title)
    }
}

fn is_metadata_text(text: &str) -> bool {
    let lower = text.to_ascii_lowercase();
    if lower.contains("not available:") {
        return true;
    }

    const PREFIXES: &[&str] = &[
        "deck ",
        "deck:",
        "grain weights:",
        "solution method:",
        "note:",
        "metadata:",
        "metadata ",
        "comment:",
        "comment ",
        "marxus-provenance:",
        "capture-mode:",
        "package-version:",
        "execution-toolchain:",
        "source-",
        "source:",
        "source of ",
        "prepared-source ",
        "setting.",
        "warning:",
        "reactant ",
        "product ",
        "phi values ",
        "cse analysis",
        "phenomenological rate coefficients from the chemically significant eigenvalues",
        "k_uni ",
        "lambda_1 ",
        "precision_floor ",
        "sum_rule_deviation ",
        "tolerance ",
        "partial output:",
        "well ",
    ];
    PREFIXES.iter().any(|prefix| lower.starts_with(*prefix))
}

fn split_fields(line: &str) -> Vec<String> {
    // `split`, unlike `split_terminator`, retains trailing empty fields.
    line.split(',').map(str::to_string).collect()
}

fn next_data_line(block: &[SourceLine<'_>], start: usize) -> Option<usize> {
    (start..block.len()).find(|index| !is_comment(block[*index].text))
}

fn find_title<'a>(lines: &[SourceLine<'a>]) -> Option<Title<'a>> {
    lines
        .iter()
        .find_map(|line| title_candidate(line.text).map(|text| Title { text }))
}

fn is_finite_number(text: &str) -> bool {
    text.trim()
        .parse::<f64>()
        .map(|value| value.is_finite())
        .unwrap_or(false)
}

/// Heuristic used only at a comment boundary after at least one data row.
/// Same-width table boundaries are inherently ambiguous, so require positive
/// header evidence rather than silently discarding a malformed row.
fn looks_like_header(line: &str, previous_rows: &[Vec<String>]) -> bool {
    let fields = split_fields(line);
    if fields.iter().any(|field| {
        let field = field.trim();
        field.contains('\\') || field.contains('[') || field.contains(']')
    }) {
        return true;
    }

    let Some(previous) = previous_rows.last() else {
        return false;
    };
    fields
        .iter()
        .zip(previous.iter())
        .any(|(candidate, previous)| {
            !candidate.trim().is_empty()
                && is_finite_number(previous)
                && !is_finite_number(candidate)
        })
}

/// Whether a comment after rows starts another table segment in this block.
fn starts_new_table(
    block: &[SourceLine<'_>],
    comment_index: usize,
    previous_rows: &[Vec<String>],
    current_width: usize,
) -> bool {
    if title_candidate(block[comment_index].text).is_none() {
        return false;
    }
    let Some(header_index) = next_data_line(block, comment_index + 1) else {
        return false;
    };
    let candidate_width = split_fields(block[header_index].text).len();

    // A header-only segment after a comment is ambiguous with a malformed
    // row. Require a following row of the candidate width before splitting.
    let Some(row_index) = next_data_line(block, header_index + 1) else {
        return false;
    };
    if split_fields(block[row_index].text).len() != candidate_width {
        return false;
    }

    candidate_width != current_width || looks_like_header(block[header_index].text, previous_rows)
}

fn is_unavailable_comment(line: &str) -> bool {
    is_comment(line) && line.to_ascii_lowercase().contains("not available:")
}

fn parse_comment_only_block(block: &[SourceLine<'_>]) -> Result<(), String> {
    let mut titles = block
        .iter()
        .filter_map(|line| title_candidate(line.text).map(|title| (line.number, title)));
    let Some((title_line, title)) = titles.next() else {
        return Ok(());
    };

    // An explicit unavailable section has no table to recover. Multiple
    // apparent titles without data are ambiguous metadata/comment runs, so
    // do not invent a missing-header error for them. One apparent title
    // without an unavailable marker or competing title remains a useful,
    // strict missing-header error.
    if block.iter().any(|line| is_unavailable_comment(line.text)) || titles.next().is_some() {
        return Ok(());
    }
    Err(format!(
        "line {}: table '{}' has no header; expected a comma-separated header in the same block",
        title_line, title
    ))
}

fn parse_block(
    block: &[SourceLine<'_>],
    document: &mut CsvDocument,
    data_rows: &mut usize,
    max_rows: usize,
) -> Result<(), String> {
    if block.iter().all(|line| is_comment(line.text)) {
        return parse_comment_only_block(block);
    }

    let mut segment_start = 0;
    while segment_start < block.len() {
        let Some(header_index) = next_data_line(block, segment_start) else {
            // Trailing comments after the last table are annotations.
            break;
        };
        let header_line = block[header_index];
        let Some(title) = find_title(&block[segment_start..header_index]) else {
            return Err(format!(
                "line {}: header without a title; expected an eligible '# ' comment before the header",
                header_line.number
            ));
        };
        let headers = split_fields(header_line.text);
        let mut rows = Vec::new();
        let mut cursor = header_index + 1;
        let mut next_segment = None;

        while cursor < block.len() {
            let line = block[cursor];
            if !is_comment(line.text) {
                // Check before splitting or allocating the row so an excessive
                // document is rejected while parsing, not after building it.
                if *data_rows >= max_rows {
                    return Err(format!(
                        "line {}: CSV document exceeds the data row limit of {max_rows}",
                        line.number
                    ));
                }
                let fields = split_fields(line.text);
                if fields.len() != headers.len() {
                    return Err(format!(
                        "line {}: row in table '{}' has {} fields, expected {} from the header at line {}",
                        line.number,
                        title.text,
                        fields.len(),
                        headers.len(),
                        header_line.number
                    ));
                }
                rows.push(fields);
                *data_rows += 1;
                cursor += 1;
                continue;
            }

            if !rows.is_empty() && starts_new_table(block, cursor, &rows, headers.len()) {
                next_segment = Some(cursor);
                break;
            }
            // Metadata, warnings, and explanatory comments do not alter the
            // current table or its title.
            cursor += 1;
        }

        document.tables.push(CsvTable {
            title: title.text.to_string(),
            headers,
            rows,
        });
        if let Some(index) = next_segment {
            segment_start = index;
        } else {
            break;
        }
    }
    Ok(())
}

/// Parse a document containing zero or more MarXus titled CSV blocks.
///
/// Every syntax error includes a one-based source line number. Empty input and
/// input containing only empty lines produce an empty document. Tables with a
/// header but no rows are valid. Metadata-only and unavailable comment blocks
/// are ignored; an unambiguous apparent title without a header and data
/// without a title remain errors. Every row must have exactly as many fields
/// as its header once a table segment is unambiguous. Input larger than
/// [`MAX_CSV_BYTES`] or containing more than [`MAX_CSV_ROWS`] data rows is
/// rejected.
pub fn parse_csv_document(text: &str) -> Result<CsvDocument, String> {
    parse_csv_document_with_limits(text, MAX_CSV_BYTES, MAX_CSV_ROWS)
}

fn check_csv_byte_limit(size: u64, max_bytes: u64) -> Result<(), String> {
    if size > max_bytes {
        Err(format!(
            "CSV document size {size} bytes exceeds the {max_bytes}-byte limit"
        ))
    } else {
        Ok(())
    }
}

fn parse_csv_document_with_limits(
    text: &str,
    max_bytes: u64,
    max_rows: usize,
) -> Result<CsvDocument, String> {
    // Reject oversized text before allocating the source-line index or any
    // table storage. The loader also checks metadata before reading the file.
    check_csv_byte_limit(text.len() as u64, max_bytes)?;

    let lines: Vec<SourceLine<'_>> = text
        .lines()
        .enumerate()
        .map(|(index, raw_line)| SourceLine {
            number: index + 1,
            // `str::lines` handles CRLF on current Rust versions; stripping
            // here as well makes the intended normalization explicit.
            text: raw_line.strip_suffix('\r').unwrap_or(raw_line),
        })
        .collect();

    let mut document = CsvDocument::default();
    // Metadata is deliberately kept separate from headers and data rows.
    // These records accompany the primary tables in CLI output order.
    for comment in lines.iter().filter_map(|s| s.text.strip_prefix("# ")) {
        if let Some((key, _)) = comment.split_once(": ") {
            if matches!(
                key,
                "setting.deck-sha256"
                    | "setting.network-settings"
                    | "setting.collision-model"
                    | "setting.cse-merging"
                    | "setting.solution"
            ) {
                document.model_settings.push(comment.to_owned());
            }
        }
        if comment.starts_with("warning:") || comment.contains("not available:") {
            document.warnings.push(comment.to_owned());
        } else if comment.starts_with("tolerance ") && comment.contains("agreement time t*") {
            document.agreements.push(comment.to_owned());
        }
    }
    let mut data_rows = 0;
    let mut cursor = 0;
    while cursor < lines.len() {
        if lines[cursor].text.is_empty() {
            cursor += 1;
            continue;
        }
        let start = cursor;
        while cursor < lines.len() && !lines[cursor].text.is_empty() {
            cursor += 1;
        }
        parse_block(
            &lines[start..cursor],
            &mut document,
            &mut data_rows,
            max_rows,
        )?;
    }
    Ok(document)
}

/// Read and parse a titled CSV document from `path`.
///
/// Errors include the path; source syntax and row-limit errors additionally
/// retain their source line number. File metadata is checked against
/// [`MAX_CSV_BYTES`] before reading, and text is checked again before parsing.
pub fn load_csv_document(path: &std::path::Path) -> Result<CsvDocument, String> {
    load_csv_document_with_limits(path, MAX_CSV_BYTES, MAX_CSV_ROWS)
}

fn load_csv_document_with_limits(
    path: &std::path::Path,
    max_bytes: u64,
    max_rows: usize,
) -> Result<CsvDocument, String> {
    let metadata = std::fs::metadata(path).map_err(|error| {
        format!(
            "could not read CSV document '{}': {}",
            path.display(),
            error
        )
    })?;
    check_csv_byte_limit(metadata.len(), max_bytes).map_err(|error| {
        format!(
            "could not read CSV document '{}': {}",
            path.display(),
            error
        )
    })?;

    let text = std::fs::read_to_string(path).map_err(|error| {
        format!(
            "could not read CSV document '{}': {}",
            path.display(),
            error
        )
    })?;

    parse_csv_document_with_limits(&text, max_bytes, max_rows).map_err(|error| {
        format!(
            "could not parse CSV document '{}': {}",
            path.display(),
            error
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const PRODUCTION_MAIN: &str = include_str!(
        "../../validation/c2h4_ho2_hindered_rotors/marxus_output/default_absorbing_barrier.csv"
    );
    const PRODUCTION_TABLES: &str = include_str!(
        "../../validation/c2h4_ho2_hindered_rotors/marxus_output/default_absorbing_barrier_tables.csv"
    );

    fn strings(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| (*value).to_string()).collect()
    }

    #[test]
    fn rejects_oversized_text_before_parsing() {
        let valid = "# table\na\n1\n";
        let document = parse_csv_document_with_limits(valid, valid.len() as u64, 1).unwrap();
        assert_eq!(document.tables[0].rows.len(), 1);

        // This would otherwise fail with a missing-title syntax error.
        let error = parse_csv_document_with_limits("not titled CSV", 4, 10).unwrap_err();
        assert!(error.contains("exceeds the 4-byte limit"), "{error}");
        assert!(!error.contains("without a title"), "{error}");
    }

    #[test]
    fn enforces_row_limit_across_tables_during_parsing() {
        let text = "# first\na\n1\n2\n\n# second\nb\n3\n";
        let document = parse_csv_document_with_limits(text, text.len() as u64, 3).unwrap();
        assert_eq!(
            document
                .tables
                .iter()
                .map(|table| table.rows.len())
                .sum::<usize>(),
            3
        );

        let error = parse_csv_document_with_limits(text, text.len() as u64, 2).unwrap_err();
        assert!(error.contains("line 8"), "{error}");
        assert!(error.contains("data row limit of 2"), "{error}");
    }

    #[test]
    fn load_checks_metadata_byte_limit_before_reading() {
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!(
            "marxus-results-byte-limit-{}-{unique}.csv",
            std::process::id()
        ));
        let text = "# table\na\n1\n";
        std::fs::write(&path, text).unwrap();

        let at_limit = load_csv_document_with_limits(&path, text.len() as u64, 1);
        let over_limit = load_csv_document_with_limits(&path, text.len() as u64 - 1, 1);
        std::fs::remove_file(&path).unwrap();

        assert_eq!(at_limit.unwrap().tables[0].rows.len(), 1);
        let error = over_limit.unwrap_err();
        assert!(error.contains("could not read"), "{error}");
        assert!(error.contains("exceeds"), "{error}");
        assert!(!error.contains("could not parse"), "{error}");
        assert!(error.contains(&path.display().to_string()), "{error}");
    }

    #[test]
    fn parses_multiple_blocks_and_preserves_scientific_notation() {
        let document = parse_csv_document(
            "# first table\nT[K],P[Torr],rate\n300,7.5,1.0e-3\n\n# second table\nname,missing,value\nalpha,,2.5E+2\n",
        )
        .unwrap();

        assert_eq!(document.tables.len(), 2);
        let first = &document.tables[0];
        assert_eq!(first.title, "first table");
        assert_eq!(first.headers, strings(&["T[K]", "P[Torr]", "rate"]));
        assert_eq!(first.rows, vec![strings(&["300", "7.5", "1.0e-3"])]);

        let second = &document.tables[1];
        assert_eq!(second.title, "second table");
        assert_eq!(second.headers, strings(&["name", "missing", "value"]));
        assert_eq!(second.rows, vec![strings(&["alpha", "", "2.5E+2"])]);
    }

    #[test]
    fn preserves_empty_trailing_and_whitespace_fields() {
        let document = parse_csv_document("# blanks\nleft,,right\n, value ,\n,,\n").unwrap();
        let table = &document.tables[0];

        assert_eq!(table.headers, strings(&["left", "", "right"]));
        assert_eq!(
            table.rows,
            vec![strings(&["", " value ", ""]), strings(&["", "", ""]),]
        );
    }

    #[test]
    fn handles_crlf_without_leaking_carriage_returns() {
        let document = parse_csv_document(
            "# crlf\r\nname,value\r\nalpha,1.234567e-05\r\n\r\n# next\r\nx,y\r\n2E+3,-4.5e2\r\n",
        )
        .unwrap();

        assert_eq!(document.tables.len(), 2);
        assert_eq!(document.tables[0].title, "crlf");
        assert_eq!(
            document.tables[0].rows[0],
            strings(&["alpha", "1.234567e-05"])
        );
        assert_eq!(document.tables[1].rows[0], strings(&["2E+3", "-4.5e2"]));
        assert!(document
            .tables
            .iter()
            .flat_map(|table| table.headers.iter().chain(table.rows.iter().flatten()))
            .all(|field| !field.contains('\r')));
    }

    #[test]
    fn allows_tables_without_rows_and_ignores_metadata_only_blocks() {
        let document = parse_csv_document(
            "\n# deck input.inp: grain 42 cm-1\n\n# empty rows\na,b\n\n# note: metadata only\n",
        )
        .unwrap();

        assert_eq!(document.tables.len(), 1);
        assert_eq!(document.tables[0].title, "empty rows");
        assert_eq!(document.tables[0].headers, strings(&["a", "b"]));
        assert!(document.tables[0].rows.is_empty());
        assert!(parse_csv_document("\n\n").unwrap().tables.is_empty());
    }

    #[test]
    fn ignores_provenance_metadata_and_comment_runs() {
        let document = parse_csv_document(concat!(
            "# marxus-provenance: 1\n",
            "# capture-mode: runtime-execution-tree-and-toolchain\n",
            "# package-version: 0.1.0\n",
            "# source-revision: abc123\n",
            "# source-dirty: false\n",
            "# execution-toolchain: rustc 1.98\n",
            "# setting.cores: 4\n",
            "# deck input.inp: grain 42 cm-1\n",
            "# grain weights: ExponentialDown\n",
            "# solution method: SteadyStateOlzmann\n",
            "# note: unused option\n",
            "#   well W2 grains 10 channels: B1\n",
            "# actual table\n",
            "# not available: first condition\n",
            "# not available: second condition\n",
            "# an explanatory comment without a metadata prefix\n",
            "T[K],P[Torr],value\n",
            "300,760,1.0e0\n",
            "# warning: annotation between rows\n",
            "500,760,\n",
            "\n",
            "# unavailable section\n",
            "# not available: no result\n",
            "\n",
            "# metadata: this block has no table\n",
            "# source-custom: ignored\n",
            "\n",
            "# second table\n",
            "a,b\n",
            "1,2\n",
        ))
        .unwrap();

        assert_eq!(document.tables.len(), 2);
        assert_eq!(document.tables[0].title, "actual table");
        assert_eq!(document.tables[0].rows.len(), 2);
        assert_eq!(document.tables[0].rows[1], strings(&["500", "760", ""]));
        assert_eq!(document.tables[1].title, "second table");
        assert_eq!(document.tables[1].rows, vec![strings(&["1", "2"])]);
    }

    #[test]
    fn ignores_comment_only_explanation_and_unavailable_blocks() {
        let document = parse_csv_document(concat!(
            "# CSE analysis (FullDecompositionLapack)\n",
            "# Phenomenological rate coefficients from the chemically significant eigenvalues (CSE): explanation\n",
            "#   continued explanation\n",
            "\n",
            "# no results\n",
            "# not available: condition failed\n",
            "\n",
            "# real table\n",
            "a,b\n",
            "1,2\n",
        ))
        .unwrap();

        assert_eq!(document.tables.len(), 1);
        assert_eq!(document.tables[0].title, "real table");
    }

    #[test]
    fn recovers_same_block_secondary_table_with_header_evidence() {
        let document = parse_csv_document(concat!(
            "# primary\n",
            "From\\To,A,B\n",
            "A,1,2\n",
            "# kappa (G13 eq. 34): equilibrium coefficients\n",
            "W\\P,A,B\n",
            "A,3,4\n",
        ))
        .unwrap();

        assert_eq!(document.tables.len(), 2);
        assert_eq!(document.tables[0].title, "primary");
        assert_eq!(
            document.tables[1].title,
            "kappa (G13 eq. 34): equilibrium coefficients"
        );
        assert_eq!(document.tables[1].rows, vec![strings(&["A", "3", "4"])]);
    }

    #[test]
    fn rejects_rows_with_too_few_or_too_many_fields() {
        for (row, actual) in [("1,2", 2), ("1,2,3,4", 4)] {
            let text = format!("# bad\na,b,c\n{row}\n");
            let error = parse_csv_document(&text).unwrap_err();

            assert!(error.contains("line 3"), "{error}");
            assert!(error.contains(&format!("has {actual} fields")), "{error}");
            assert!(error.contains("expected 3"), "{error}");
            assert!(error.contains("header at line 2"), "{error}");
        }
    }

    #[test]
    fn malformed_rows_after_production_comments_are_still_rejected() {
        let error = parse_csv_document(concat!(
            "# real table\n",
            "# not available: condition failed\n",
            "a,b\n",
            "1\n",
        ))
        .unwrap_err();

        assert!(error.contains("line 4"), "{error}");
        assert!(error.contains("expected 2"), "{error}");
    }

    #[test]
    fn rejects_a_header_without_a_title() {
        let error = parse_csv_document("\na,b\n1,2\n").unwrap_err();

        assert!(error.contains("line 2"), "{error}");
        assert!(error.contains("without a title"), "{error}");
    }

    #[test]
    fn rejects_unambiguous_tables_without_headers() {
        for text in [
            "# empty",
            "# empty\n\n",
            "# empty\n\na,b\n",
            "# empty\n# note: metadata\n",
        ] {
            let error = parse_csv_document(text).unwrap_err();

            assert!(error.contains("line 1"), "{error}");
            assert!(error.contains("no header"), "{error}");
            assert!(error.contains("empty"), "{error}");
        }
    }

    #[test]
    fn ignores_non_title_comment_markers() {
        let document = parse_csv_document("#not-a-title\n# actual\na,b\n1,2\n").unwrap();

        assert_eq!(document.tables.len(), 1);
        assert_eq!(document.tables[0].title, "actual");
    }

    #[test]
    fn numeric_column_maps_missing_invalid_and_nonfinite_cells_to_none() {
        let document = parse_csv_document(
            "# numbers\nx,y,z\n1.0,1e2,\n,NaN,inf\n-2.5e-1,not-a-number,-inf\n 6.02e23 ,1e999,NaN\n3,4,5\n",
        )
        .unwrap();
        let table = &document.tables[0];

        assert_eq!(
            table.numeric_column(0),
            Some(vec![Some(1.0), None, Some(-0.25), Some(6.02e23), Some(3.0),])
        );
        assert_eq!(
            table.numeric_column(1),
            Some(vec![Some(100.0), None, None, None, Some(4.0)])
        );
        assert_eq!(
            table.numeric_column(2),
            Some(vec![None, None, None, None, Some(5.0)])
        );
        assert_eq!(table.numeric_column(3), None);
        assert_eq!(CsvTable::default().numeric_column(0), None);
    }

    #[test]
    fn numeric_column_handles_a_manually_constructed_short_row() {
        let table = CsvTable {
            title: "manual".to_string(),
            headers: strings(&["a", "b"]),
            rows: vec![strings(&["1"])],
        };

        assert_eq!(table.numeric_column(0), Some(vec![Some(1.0)]));
        assert_eq!(table.numeric_column(1), Some(vec![None]));
    }

    #[test]
    fn parses_production_main_file_with_metadata_and_unavailable_comments() {
        let document = parse_csv_document(PRODUCTION_MAIN).unwrap();

        assert_eq!(document.tables.len(), 2);
        assert_eq!(
            document.tables[0].title,
            "intermediate steady state (absorbing barrier 10 k_BT below the lowest threshold)"
        );
        assert_eq!(document.tables[0].rows.len(), 10);
        assert_eq!(document.tables[0].headers.len(), 13);
        assert_eq!(document.tables[0].rows[0][0], "300");
        assert_eq!(document.tables[0].rows[0][1], "7.500616827041697");
        assert_eq!(
            document.tables[1].title,
            "bimolecular rate coefficients of P1 [cm3/s], intermediate steady state"
        );
        assert_eq!(document.tables[1].rows.len(), 10);
        assert_eq!(document.tables[1].rows[9][0], "500");
    }

    #[test]
    fn parses_all_production_table_titles_and_rows() {
        let document = parse_csv_document(PRODUCTION_TABLES).unwrap();
        let expected_titles = [
            "species: Partition functions Q (from the ground state; bimolecular species per cm^3)",
            "species: Real equilibrium constants K(X/Y) = Q_X exp(-E_X/kT) / (Q_Y exp(-E_Y/kT)) (bimolecular units cm^3)",
            "intermediate steady state: Yields (% of the formed adducts)",
            "intermediate steady state: Yields without the return to P1 (% of the net reaction)",
            "intermediate steady state: Chemical-activation rate coefficients k_ca (1/s)",
            "intermediate steady state: Bimolecular-to-bimolecular rate coefficients (chemical activation): k(P1 -> P) = k_inf Phi_P (cm^3/s)",
            "intermediate steady state: Bimolecular-to-bimolecular yields (chemical activation) (% of the net reaction of P1)",
            "intermediate steady state: Bimolecular-to-well rate coefficients (stabilization): k(P1 -> W) = k_inf Phi_stab,W (cm^3/s)",
            "intermediate steady state: Bimolecular-to-well yields (stabilization) (% of the net reaction of P1)",
            "intermediate steady state: Capture, return and net reaction of P1: k_inf, k_inf Phi_return, k_inf (1 - Phi_return) (cm^3/s)",
        ];

        assert_eq!(document.tables.len(), expected_titles.len());
        assert_eq!(
            document
                .tables
                .iter()
                .map(|table| table.title.as_str())
                .collect::<Vec<_>>(),
            expected_titles.to_vec()
        );
        assert!(document.tables.iter().all(|table| table.rows.len() == 30));
        assert_eq!(document.tables[0].rows[0][2], "4.333522e6");
        assert_eq!(
            document.tables[2].rows[10],
            strings(&["700", "7.500616827041697", "", "", ""])
        );
        assert_eq!(document.tables[9].rows[29][0], "2000");
        assert_eq!(document.tables[9].rows[29][1], "75006.16827041698");
    }

    #[test]
    fn load_csv_document_reports_read_errors_with_the_path() {
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir()
            .join(format!(
                "marxus-results-no-such-directory-{}-{unique}",
                std::process::id()
            ))
            .join("missing.csv");

        let error = load_csv_document(&path).unwrap_err();
        assert!(error.contains("could not read"), "{error}");
        assert!(error.contains(&path.display().to_string()), "{error}");
    }
}
