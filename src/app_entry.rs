//! Unified `marxus` entry point. Use `--input` to run the CLI or `--gui [path]`
//! to open the graphical Workbench. No arguments also open the Workbench.

/// Dispatch the single `marxus` command to the Workbench or to a deck run.
/// A path following `--gui` is opened for editing. A calculation requires
/// `--input`. Return a usage error when the requested mode is unavailable.
pub fn main_entry() -> Result<(), String> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    // A named GUI request must never accidentally execute a calculation.
    // Keep --input exclusively for the existing non-interactive interface.
    if arguments.first().is_some_and(|arg| arg == "--gui") {
        #[cfg(not(feature = "gui"))]
        return Err("The --gui option requires a build with the default gui feature.".into());
        #[cfg(feature = "gui")]
        return match arguments.as_slice() {
            [_] => crate::gui::run(None).map_err(|error| error.to_string()),
            [_, path] if !path.starts_with('-') => {
                crate::gui::run(Some(path.into())).map_err(|error| error.to_string())
            }
            _ => Err("Usage: marxus --gui [deck.inp or project.marxus.json]".into()),
        };
    }
    if arguments.is_empty() {
        #[cfg(feature = "gui")]
        {
            return crate::gui::run(None).map_err(|error| error.to_string());
        }
        #[cfg(not(feature = "gui"))]
        {
            return Err(
                "no input given; use 'marxus --input deck.inp' (the no-argument GUI requires the default 'gui' feature)"
                    .into(),
            );
        }
    }
    if arguments.len() == 1 && matches!(arguments[0].as_str(), "--help" | "-h") {
        print_usage();
        return Ok(());
    }
    if !has_explicit_input(&arguments) {
        return Err("no input deck given; use 'marxus --input deck.inp [options]'".into());
    }
    crate::deck_cli::main_entry()
}

/// A positional file alone never selects non-interactive execution.
fn has_explicit_input(arguments: &[String]) -> bool {
    arguments
        .iter()
        .any(|argument| argument == "--input" || argument.starts_with("--input="))
}

#[cfg(feature = "gui")]
fn print_usage() {
    println!(
        "MarXus master-equation solver\n\n\
         Usage:\n  marxus --input deck.inp [options]   Run a calculation from the CLI\n  marxus                       Open the graphical Workbench\n  marxus --gui [path]          Open a deck or project for editing\n  marxus --help                Show this help\n\n\
         The deck is supplied with --input. Method and Reactant may be given in the deck;\n\
         explicit CLI options override them. Use --reactant NAME to override Reactant."
    );
}

#[cfg(not(feature = "gui"))]
fn print_usage() {
    println!(
        "MarXus master-equation solver (CLI-only build)\n\n\
         Usage:\n  marxus --input deck.inp [options]   Run a calculation from the CLI\n  marxus --help                Show this help\n\n\
         The deck is supplied with --input. Method and Reactant may be given in the deck;\n\
         explicit CLI options override them. Use --reactant NAME to override Reactant.\n\
         Build with the default 'gui' feature to open the no-argument graphical Workbench."
    );
}

#[cfg(test)]
mod tests {
    use super::has_explicit_input;

    fn arguments(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| (*value).into()).collect()
    }

    #[test]
    fn unified_entry_requires_an_explicit_input_option() {
        assert!(!has_explicit_input(&arguments(&["deck.inp"])));
        assert!(!has_explicit_input(&arguments(&["--method", "cse"])));
        assert!(!has_explicit_input(&arguments(&[
            "--input-file",
            "deck.inp"
        ])));
        assert!(has_explicit_input(&arguments(&["--input", "deck.inp"])));
        assert!(has_explicit_input(&arguments(&["--input=deck.inp"])));
    }
}
