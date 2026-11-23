//! Unit tests: command-line options (`src/cli.rs`): every option of every subcommand parses with
//! a valid value into the right field, has the documented default, and is refused with a bad
//! value or without what it requires.

mod ceiling;
mod fusions_options;
mod genotype_options;
mod help_and_defaults;
mod helpers;
mod index_options;
mod reference_artifact_options;
mod small_command_options;
mod sv_options;
