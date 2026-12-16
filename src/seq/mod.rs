//! Biological sequence support: alphabets, formats, operations and statistics.

pub mod alphabet;
pub mod edit;
pub mod formats;
pub mod ops;
pub mod stats;

pub use formats::{Alignment, Format};
