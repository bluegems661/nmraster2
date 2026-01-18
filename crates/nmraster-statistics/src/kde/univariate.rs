//! Univariate Kernel Density Estimation

use super::bandwidth::silverman_bandwidth;
use super::kernel::{gaussian_kernel, log_gaussian_kernel};
use rand::Rng;
use rand_distr::{Distribution, Normal};
use serde::{Deserialize, Serialize};

/// Univariate Kernel Density Estimator
///
/// Estimates probability density function from 1D data using Gaussian kernel.
///
/// # Example
///
/// ```
/// use nmraster_statistics::kde::UnivariateKDE;
///
/// let shifts = vec![8.0, 8.1, 8.2, 8.0, 8.1, 8.3, 7.9, 8.0];
/// let kde = UnivariateKDE::train(shifts);
///
/// // Evaluate PDF at a point
/// let density = kde.pdf(8.1);
/// println!("Density at 8.1 ppm: {}", density);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UnivariateKDE {
    /// Training data points
    data: Vec<f64>,

    /// Bandwidth (smoothing parameter)
    bandwidth: f64,

    /// Minimum data value (for bounds checking)
    min: f64,

    /// Maximum data value (for bounds checking)
    max: f64,
}

impl UnivariateKDE {
    /// Train a KDE from data using Silverman's bandwidth
    ///
    /// # Arguments
    ///
    /// * `data` - Training data points
    ///
    /// # Returns
    ///
    /// Trained KDE model
    pub fn train(data: Vec<f64>) -> Self {
        let bandwidth = silverman_bandwidth(&data);
        Self::train_with_bandwidth(data, bandwidth)
    }

    /// Train a KDE with custom bandwidth
    ///
    /// # Arguments
    ///
    /// * `data` - Training data points
    /// * `bandwidth` - Custom bandwidth parameter
    pub fn train_with_bandwidth(data: Vec<f64>, bandwidth: f64) -> Self {
        let min = data
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        let max = data
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);

        Self {
            data,
            bandwidth,
            min,
            max,
        }
    }

    /// Evaluate probability density function at point x
    ///
    /// PDF(x) = (1/n) * Σ K((x - x_i) / h) / h
    ///
    /// # Arguments
    ///
    /// * `x` - Point to evaluate
    ///
    /// # Returns
    ///
    /// Estimated probability density
    pub fn pdf(&self, x: f64) -> f64 {
        if self.data.is_empty() {
            return 0.0;
        }

        let n = self.data.len() as f64;
        let h = self.bandwidth;

        let sum: f64 = self
            .data
            .iter()
            .map(|&xi| {
                let u = (x - xi) / h;
                gaussian_kernel(u)
            })
            .sum();

        sum / (n * h)
    }

    /// Evaluate log probability density (more numerically stable)
    ///
    /// # Arguments
    ///
    /// * `x` - Point to evaluate
    ///
    /// # Returns
    ///
    /// Log of estimated probability density
    pub fn log_pdf(&self, x: f64) -> f64 {
        if self.data.is_empty() {
            return f64::NEG_INFINITY;
        }

        let n = self.data.len() as f64;
        let h = self.bandwidth;

        // Use log-sum-exp trick for numerical stability
        let log_terms: Vec<f64> = self
            .data
            .iter()
            .map(|&xi| {
                let u = (x - xi) / h;
                log_gaussian_kernel(u)
            })
            .collect();

        let max_log = log_terms
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);

        if max_log.is_infinite() {
            return f64::NEG_INFINITY;
        }

        let sum_exp: f64 = log_terms.iter().map(|&log_val| (log_val - max_log).exp()).sum();

        max_log + sum_exp.ln() - n.ln() - h.ln()
    }

    /// Sample from the estimated distribution
    ///
    /// Uses kernel sampling: randomly select a data point and add Gaussian noise
    ///
    /// # Arguments
    ///
    /// * `n_samples` - Number of samples to generate
    ///
    /// # Returns
    ///
    /// Vector of sampled values
    pub fn sample(&self, n_samples: usize) -> Vec<f64> {
        if self.data.is_empty() {
            return vec![];
        }

        let mut rng = rand::thread_rng();
        let normal = Normal::new(0.0, self.bandwidth).unwrap();

        (0..n_samples)
            .map(|_| {
                // Randomly select a data point
                let idx = rng.gen_range(0..self.data.len());
                let base = self.data[idx];

                // Add Gaussian noise
                base + normal.sample(&mut rng)
            })
            .collect()
    }

    /// Get the bandwidth
    pub fn bandwidth(&self) -> f64 {
        self.bandwidth
    }

    /// Get the data range
    pub fn range(&self) -> (f64, f64) {
        (self.min, self.max)
    }

    /// Get number of training points
    pub fn n_points(&self) -> usize {
        self.data.len()
    }

    /// Get reference to training data
    pub fn data(&self) -> &[f64] {
        &self.data
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_train() {
        let data = vec![8.0, 8.1, 8.2, 8.0, 8.1, 8.3, 7.9, 8.0];
        let kde = UnivariateKDE::train(data);

        assert!(kde.bandwidth() > 0.0);
        assert_eq!(kde.n_points(), 8);
        assert_eq!(kde.range(), (7.9, 8.3));
    }

    #[test]
    fn test_pdf() {
        let data = vec![8.0, 8.1, 8.2, 8.0, 8.1, 8.3, 7.9, 8.0];
        let kde = UnivariateKDE::train(data);

        // PDF at center of data should be higher than at edges
        let pdf_center = kde.pdf(8.1);
        let pdf_edge = kde.pdf(10.0);

        assert!(pdf_center > pdf_edge);
        assert!(pdf_center > 0.0);
    }

    #[test]
    fn test_log_pdf() {
        let data = vec![8.0, 8.1, 8.2, 8.0, 8.1, 8.3, 7.9, 8.0];
        let kde = UnivariateKDE::train(data);

        let x = 8.1;
        let pdf = kde.pdf(x);
        let log_pdf = kde.log_pdf(x);

        assert!((log_pdf - pdf.ln()).abs() < 1e-10);
    }

    #[test]
    fn test_sample() {
        let data = vec![8.0, 8.1, 8.2, 8.0, 8.1, 8.3, 7.9, 8.0];
        let kde = UnivariateKDE::train(data);

        let samples = kde.sample(100);

        assert_eq!(samples.len(), 100);

        // Samples should be roughly in the range of original data (with some spread)
        let mean = samples.iter().sum::<f64>() / samples.len() as f64;
        assert!((mean - 8.1).abs() < 0.5); // Should be close to data mean
    }

    #[test]
    fn test_custom_bandwidth() {
        let data = vec![8.0, 8.1, 8.2];
        let kde = UnivariateKDE::train_with_bandwidth(data, 0.05);

        assert_eq!(kde.bandwidth(), 0.05);
    }

    #[test]
    fn test_empty_data() {
        let data = vec![];
        let kde = UnivariateKDE::train(data);

        assert_eq!(kde.pdf(8.0), 0.0);
        assert_eq!(kde.log_pdf(8.0), f64::NEG_INFINITY);
        assert_eq!(kde.sample(10).len(), 0);
    }
}
