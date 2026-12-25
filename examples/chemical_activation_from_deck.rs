//! Compatibility entry point for the shared deck driver in `src/deck_cli.rs`.
//! Validation scripts and users may continue to invoke this example target.

fn main() -> Result<(), String> {
    MarXus::deck_cli::main_entry()
}
