//! Peak and chemical shift observation types

use crate::{ExperimentId, PeakId};

/// An observed peak in a spectrum
///
/// Represents an N-dimensional peak with chemical shifts, intensity,
/// and optional volume and sign information.
#[derive(Debug, Clone)]
pub struct Peak {
    /// Unique identifier for this peak
    pub id: PeakId,

    /// Which experiment this peak came from
    pub experiment_id: ExperimentId,

    /// Chemical shifts for each dimension (in ppm)
    /// Order matches the dimension order of the experiment
    pub shifts: Vec<f64>,

    /// Peak intensity (height)
    pub intensity: f64,

    /// Integrated volume (if available)
    pub volume: Option<f64>,

    /// Sign of the peak: +1 (positive) or -1 (negative)
    /// Important for HNCACB where CA is positive and CB is negative
    pub sign: i8,
}

impl Peak {
    /// Create a new peak with positive sign
    pub fn new(
        id: PeakId,
        experiment_id: ExperimentId,
        shifts: Vec<f64>,
        intensity: f64,
    ) -> Self {
        Self {
            id,
            experiment_id,
            shifts,
            intensity,
            volume: None,
            sign: 1,
        }
    }

    /// Create a new peak with all fields specified
    pub fn with_volume_and_sign(
        id: PeakId,
        experiment_id: ExperimentId,
        shifts: Vec<f64>,
        intensity: f64,
        volume: Option<f64>,
        sign: i8,
    ) -> Self {
        Self {
            id,
            experiment_id,
            shifts,
            intensity,
            volume,
            sign,
        }
    }

    /// Get the number of dimensions
    pub fn dimensionality(&self) -> usize {
        self.shifts.len()
    }

    /// Check if this is a positive peak
    pub fn is_positive(&self) -> bool {
        self.sign > 0
    }

    /// Check if this is a negative peak
    pub fn is_negative(&self) -> bool {
        self.sign < 0
    }
}

/// A chemical shift observation with uncertainty information
///
/// Records a single chemical shift value along with its uncertainty
/// and the source peak it was derived from.
#[derive(Debug, Clone)]
pub struct ShiftObservation {
    /// The chemical shift value in ppm
    pub value: f64,

    /// Uncertainty/error estimate (if available)
    pub error: Option<f64>,

    /// The peak this observation came from
    pub source_peak: PeakId,
}

impl ShiftObservation {
    /// Create a new shift observation
    pub fn new(value: f64, source_peak: PeakId) -> Self {
        Self {
            value,
            error: None,
            source_peak,
        }
    }

    /// Create a new shift observation with error
    pub fn with_error(value: f64, error: f64, source_peak: PeakId) -> Self {
        Self {
            value,
            error: Some(error),
            source_peak,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_peak_creation() {
        let peak = Peak::new(
            PeakId::new(1),
            ExperimentId::new(1),
            vec![8.5, 120.0],
            1000.0,
        );

        assert_eq!(peak.id.as_u32(), 1);
        assert_eq!(peak.dimensionality(), 2);
        assert!(peak.is_positive());
        assert!(!peak.is_negative());
    }

    #[test]
    fn test_peak_with_sign() {
        let peak = Peak::with_volume_and_sign(
            PeakId::new(2),
            ExperimentId::new(1),
            vec![8.5, 120.0, 55.0],
            -500.0,
            Some(2500.0),
            -1,
        );

        assert!(peak.is_negative());
        assert!(!peak.is_positive());
        assert_eq!(peak.volume, Some(2500.0));
    }

    #[test]
    fn test_shift_observation() {
        let obs = ShiftObservation::new(55.2, PeakId::new(10));
        assert_eq!(obs.value, 55.2);
        assert!(obs.error.is_none());

        let obs_with_error = ShiftObservation::with_error(55.2, 0.1, PeakId::new(10));
        assert_eq!(obs_with_error.error, Some(0.1));
    }
}
