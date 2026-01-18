//! Type-safe identifiers for NMrASTER entities

use std::fmt;

/// Unique identifier for a peak observation
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct PeakId(pub u32);

impl PeakId {
    /// Create a new PeakId
    pub fn new(id: u32) -> Self {
        Self(id)
    }

    /// Get the raw id value
    pub fn as_u32(self) -> u32 {
        self.0
    }
}

impl fmt::Display for PeakId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Peak({})", self.0)
    }
}

/// Unique identifier for a spin system
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct SpinSystemId(pub u32);

impl SpinSystemId {
    /// Create a new SpinSystemId
    pub fn new(id: u32) -> Self {
        Self(id)
    }

    /// Get the raw id value
    pub fn as_u32(self) -> u32 {
        self.0
    }
}

impl fmt::Display for SpinSystemId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "SpinSystem({})", self.0)
    }
}

/// Identifier for a residue position in the sequence
///
/// Uses i32 to support negative numbering conventions (e.g., -1, 0 for N-terminal tags)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ResidueId(pub i32);

impl ResidueId {
    /// Create a new ResidueId
    pub fn new(id: i32) -> Self {
        Self(id)
    }

    /// Get the raw id value
    pub fn as_i32(self) -> i32 {
        self.0
    }
}

impl fmt::Display for ResidueId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Residue({})", self.0)
    }
}

/// Unique identifier for an experiment/spectrum
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ExperimentId(pub u32);

impl ExperimentId {
    /// Create a new ExperimentId
    pub fn new(id: u32) -> Self {
        Self(id)
    }

    /// Get the raw id value
    pub fn as_u32(self) -> u32 {
        self.0
    }
}

impl fmt::Display for ExperimentId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Experiment({})", self.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_peak_id() {
        let id = PeakId::new(42);
        assert_eq!(id.as_u32(), 42);
        assert_eq!(format!("{}", id), "Peak(42)");
    }

    #[test]
    fn test_spin_system_id() {
        let id = SpinSystemId::new(100);
        assert_eq!(id.as_u32(), 100);
        assert_eq!(format!("{}", id), "SpinSystem(100)");
    }

    #[test]
    fn test_residue_id_negative() {
        let id = ResidueId::new(-5);
        assert_eq!(id.as_i32(), -5);
        assert_eq!(format!("{}", id), "Residue(-5)");
    }

    #[test]
    fn test_experiment_id() {
        let id = ExperimentId::new(1);
        assert_eq!(id.as_u32(), 1);
        assert_eq!(format!("{}", id), "Experiment(1)");
    }

    #[test]
    fn test_id_equality() {
        assert_eq!(PeakId(1), PeakId(1));
        assert_ne!(PeakId(1), PeakId(2));
    }

    #[test]
    fn test_id_ordering() {
        assert!(PeakId(1) < PeakId(2));
        assert!(ResidueId(-1) < ResidueId(0));
    }
}
