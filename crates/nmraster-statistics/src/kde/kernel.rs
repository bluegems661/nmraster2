//! Kernel functions for density estimation

use std::f64::consts::PI;

/// Gaussian (normal) kernel function
///
/// K(u) = (1/√(2π)) * exp(-u²/2)
///
/// # Arguments
///
/// * `u` - Standardized distance: (x - x_i) / h
///
/// # Returns
///
/// Kernel density contribution
#[inline]
pub fn gaussian_kernel(u: f64) -> f64 {
    let normalization = 1.0 / (2.0 * PI).sqrt();
    normalization * (-0.5 * u * u).exp()
}

/// Log of Gaussian kernel (for numerical stability)
///
/// log K(u) = -log(√(2π)) - u²/2
#[inline]
pub fn log_gaussian_kernel(u: f64) -> f64 {
    let log_norm = -0.5 * (2.0 * PI).ln();
    log_norm - 0.5 * u * u
}

/// Multivariate Gaussian kernel (product of univariate kernels)
///
/// For d-dimensional data with different bandwidths per dimension:
/// K(u) = ∏ K_i(u_i)
///
/// # Arguments
///
/// * `u` - Vector of standardized distances
///
/// # Returns
///
/// Product kernel density
#[inline]
pub fn multivariate_gaussian_kernel(u: &[f64]) -> f64 {
    u.iter().map(|&ui| gaussian_kernel(ui)).product()
}

/// Log of multivariate Gaussian kernel
#[inline]
pub fn log_multivariate_gaussian_kernel(u: &[f64]) -> f64 {
    u.iter().map(|&ui| log_gaussian_kernel(ui)).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gaussian_kernel_at_zero() {
        let k = gaussian_kernel(0.0);
        let expected = 1.0 / (2.0 * PI).sqrt();
        assert!((k - expected).abs() < 1e-10);
    }

    #[test]
    fn test_gaussian_kernel_symmetric() {
        let k_pos = gaussian_kernel(1.0);
        let k_neg = gaussian_kernel(-1.0);
        assert!((k_pos - k_neg).abs() < 1e-10);
    }

    #[test]
    fn test_gaussian_kernel_decreases() {
        let k0 = gaussian_kernel(0.0);
        let k1 = gaussian_kernel(1.0);
        let k2 = gaussian_kernel(2.0);

        assert!(k0 > k1);
        assert!(k1 > k2);
    }

    #[test]
    fn test_log_gaussian_kernel() {
        let u = 1.5;
        let k = gaussian_kernel(u);
        let log_k = log_gaussian_kernel(u);

        assert!((log_k - k.ln()).abs() < 1e-10);
    }

    #[test]
    fn test_multivariate_gaussian_kernel() {
        let u = vec![0.0, 0.0, 0.0];
        let k = multivariate_gaussian_kernel(&u);

        let expected = (1.0 / (2.0 * PI).sqrt()).powi(3);
        assert!((k - expected).abs() < 1e-10);
    }

    #[test]
    fn test_log_multivariate_gaussian_kernel() {
        let u = vec![1.0, 2.0];
        let k = multivariate_gaussian_kernel(&u);
        let log_k = log_multivariate_gaussian_kernel(&u);

        assert!((log_k - k.ln()).abs() < 1e-10);
    }
}
