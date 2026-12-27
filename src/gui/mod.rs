//! Native MarXus Workbench. All chemical calculations use the existing CLI.
mod archive;
mod chart;
mod examples;
mod experiment;
mod figure;
mod grid;
mod input_checks;
mod insights;
mod observables;
mod plotting;
mod project;
mod ranges;
mod results;
mod results_view;
mod runner;
mod species;
mod species_ui;
mod theme;
mod workbench;

pub use workbench::run;
