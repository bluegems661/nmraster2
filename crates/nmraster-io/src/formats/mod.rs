//! Peak list format readers
//!
//! This module provides parsers for common NMR peak list formats:
//! - **Sparky** (.list): Simple whitespace-separated format
//! - **NMRPipe** (.tab): Tab-separated format from NMRDraw
//! - **CCPN** (.peaks): Analysis/CCPN format
//!
//! All formats are parsed into a unified `PeakList` structure that can be
//! converted to nmraster-core Peak objects.

pub mod types;
pub mod sparky;
pub mod nmrpipe;
pub mod ccpn;

pub use types::{PeakList, PeakListEntry, PeakFormat};
pub use sparky::SparkyReader;
pub use nmrpipe::NMRPipeReader;
pub use ccpn::CCPNReader;
