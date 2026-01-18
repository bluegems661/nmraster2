//! Tolerance schedule for progressive annealing

use crate::peak_graph::affinity::ToleranceSet;

/// A schedule of tolerance sets for annealing
///
/// Defines the sequence of tolerance values used during annealing,
/// from loose (initial) to tight (final).
#[derive(Debug, Clone)]
pub struct ToleranceSchedule {
    /// Ordered sequence of tolerance sets (loose → tight)
    pub stages: Vec<ToleranceSet>,
}

impl ToleranceSchedule {
    /// Create a new tolerance schedule with custom stages
    pub fn new(stages: Vec<ToleranceSet>) -> Self {
        assert!(!stages.is_empty(), "Schedule must have at least one stage");
        Self { stages }
    }

    /// Default NMR annealing schedule (3 stages, linewidth-aware)
    ///
    /// This schedule uses tighter starting tolerances and stops at
    /// linewidth-based minimums to avoid excluding correct correlations:
    /// - Stage 1: Start (H ± 0.10, N ± 0.40, C ± 0.30 ppm)
    /// - Stage 2: Medium (H ± 0.05, N ± 0.25, C ± 0.20 ppm)
    /// - Stage 3: Linewidth minimum (H ± 0.025, N ± 0.15, C ± 0.12 ppm)
    ///
    /// Final tolerances are based on typical NMR linewidths:
    /// - 1H: ~15 Hz at 600 MHz → ~0.025 ppm
    /// - 15N: ~10 Hz at 60 MHz → ~0.15 ppm
    /// - 13C: ~18 Hz at 150 MHz → ~0.12 ppm
    pub fn default_nmr() -> Self {
        Self::new(vec![
            ToleranceSet::new(0.10, 0.40, 0.30),  // Stage 1: Start
            ToleranceSet::new(0.05, 0.25, 0.20),  // Stage 2: Medium
            ToleranceSet::new(0.025, 0.15, 0.12), // Stage 3: Linewidth minimum
        ])
    }

    /// Fast 3-stage schedule for testing or quick analysis
    pub fn fast() -> Self {
        Self::new(vec![
            ToleranceSet::loose(),
            ToleranceSet::medium(),
            ToleranceSet::tight(),
        ])
    }

    /// Single-stage schedule (no annealing, just tight tolerances)
    pub fn single_tight() -> Self {
        Self::new(vec![ToleranceSet::tight()])
    }

    /// Interpolate between initial and final tolerance sets
    ///
    /// Creates `n_stages` evenly-spaced tolerance sets from `initial` to `final`.
    ///
    /// # Example
    ///
    /// ```
    /// use nmraster_inference::annealing::ToleranceSchedule;
    /// use nmraster_inference::peak_graph::affinity::ToleranceSet;
    ///
    /// let schedule = ToleranceSchedule::interpolate(
    ///     ToleranceSet::loose(),
    ///     ToleranceSet::tight(),
    ///     5,
    /// );
    ///
    /// assert_eq!(schedule.stages.len(), 5);
    /// assert_eq!(schedule.stages[0].h_ppm, ToleranceSet::loose().h_ppm);
    /// assert_eq!(schedule.stages[4].h_ppm, ToleranceSet::tight().h_ppm);
    /// ```
    pub fn interpolate(initial: ToleranceSet, final_: ToleranceSet, n_stages: usize) -> Self {
        assert!(n_stages >= 2, "Need at least 2 stages for interpolation");

        let mut stages = Vec::new();

        for i in 0..n_stages {
            let t = i as f64 / (n_stages - 1) as f64;  // 0.0 to 1.0

            let h_ppm = interpolate_value(initial.h_ppm, final_.h_ppm, t);
            let n_ppm = interpolate_value(initial.n_ppm, final_.n_ppm, t);
            let c_ppm = interpolate_value(initial.c_ppm, final_.c_ppm, t);

            stages.push(ToleranceSet::new(h_ppm, n_ppm, c_ppm));
        }

        Self::new(stages)
    }

    /// Number of stages in the schedule
    pub fn num_stages(&self) -> usize {
        self.stages.len()
    }

    /// Get tolerance set for a specific stage
    pub fn get_stage(&self, stage: usize) -> Option<&ToleranceSet> {
        self.stages.get(stage)
    }

    /// Iterate over all stages
    pub fn iter(&self) -> impl Iterator<Item = &ToleranceSet> {
        self.stages.iter()
    }
}

/// Linear interpolation between two values
fn interpolate_value(start: f64, end: f64, t: f64) -> f64 {
    start + t * (end - start)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_schedule_creation() {
        let schedule = ToleranceSchedule::new(vec![
            ToleranceSet::loose(),
            ToleranceSet::tight(),
        ]);

        assert_eq!(schedule.num_stages(), 2);
    }

    #[test]
    #[should_panic(expected = "Schedule must have at least one stage")]
    fn test_empty_schedule_panics() {
        ToleranceSchedule::new(vec![]);
    }

    #[test]
    fn test_default_nmr_schedule() {
        let schedule = ToleranceSchedule::default_nmr();

        assert_eq!(schedule.num_stages(), 3);

        // Check first and last
        assert_eq!(schedule.stages[0].h_ppm, 0.10);   // Start
        assert_eq!(schedule.stages[2].h_ppm, 0.025);  // Linewidth minimum
    }

    #[test]
    fn test_fast_schedule() {
        let schedule = ToleranceSchedule::fast();

        assert_eq!(schedule.num_stages(), 3);
    }

    #[test]
    fn test_single_tight_schedule() {
        let schedule = ToleranceSchedule::single_tight();

        assert_eq!(schedule.num_stages(), 1);
        assert_eq!(schedule.stages[0].h_ppm, ToleranceSet::tight().h_ppm);
    }

    #[test]
    fn test_interpolation() {
        let schedule = ToleranceSchedule::interpolate(
            ToleranceSet::loose(),
            ToleranceSet::tight(),
            5,
        );

        assert_eq!(schedule.num_stages(), 5);

        // First stage should be loose
        assert_eq!(schedule.stages[0].h_ppm, 0.10);

        // Last stage should be tight (linewidth-based)
        assert_eq!(schedule.stages[4].h_ppm, 0.025);

        // Middle should be interpolated
        // 0.10 + 0.5 * (0.025 - 0.10) = 0.10 - 0.0375 = 0.0625
        assert!((schedule.stages[2].h_ppm - 0.0625).abs() < 1e-10);
    }

    #[test]
    fn test_get_stage() {
        let schedule = ToleranceSchedule::fast();

        assert!(schedule.get_stage(0).is_some());
        assert!(schedule.get_stage(2).is_some());
        assert!(schedule.get_stage(3).is_none());
    }

    #[test]
    fn test_iter() {
        let schedule = ToleranceSchedule::fast();

        let count = schedule.iter().count();
        assert_eq!(count, 3);
    }

    #[test]
    fn test_interpolate_value() {
        assert_eq!(interpolate_value(0.0, 10.0, 0.0), 0.0);
        assert_eq!(interpolate_value(0.0, 10.0, 1.0), 10.0);
        assert_eq!(interpolate_value(0.0, 10.0, 0.5), 5.0);
        assert_eq!(interpolate_value(5.0, 15.0, 0.25), 7.5);
    }
}
