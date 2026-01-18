//! Bandwidth selection for Kernel Density Estimation
//!
//! Implements Silverman's rule of thumb for automatic bandwidth selection.

/// Calculate standard deviation of data
fn std_dev(data: &[f64]) -> f64 {
    if data.is_empty() {
        return 0.0;
    }

    let mean = data.iter().sum::<f64>() / data.len() as f64;
    let variance = data.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / data.len() as f64;
    variance.sqrt()
}

/// Calculate interquartile range (IQR)
fn interquartile_range(data: &[f64]) -> f64 {
    if data.is_empty() {
        return 0.0;
    }

    let mut sorted = data.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());

    let n = sorted.len();
    let q1_idx = n / 4;
    let q3_idx = 3 * n / 4;

    sorted[q3_idx] - sorted[q1_idx]
}

/// Silverman's rule of thumb for univariate bandwidth selection
///
/// Formula: h = 0.9 * min(σ, IQR/1.34) * n^(-1/5)
///
/// Where:
/// - σ is the standard deviation
/// - IQR is the interquartile range
/// - n is the number of data points
///
/// # Arguments
///
/// * `data` - Training data points
///
/// # Returns
///
/// Optimal bandwidth according to Silverman's rule
///
/// # Example
///
/// ```
/// use nmraster_statistics::kde::bandwidth::silverman_bandwidth;
///
/// let data = vec![8.0, 8.1, 8.2, 8.0, 8.1, 8.3, 7.9, 8.0];
/// let h = silverman_bandwidth(&data);
/// println!("Bandwidth: {}", h);
/// ```
pub fn silverman_bandwidth(data: &[f64]) -> f64 {
    if data.is_empty() {
        return 1.0; // Default fallback
    }

    let n = data.len() as f64;
    let sigma = std_dev(data);
    let iqr = interquartile_range(data);

    // Silverman's rule: h = 0.9 * min(σ, IQR/1.34) * n^(-1/5)
    let scale = sigma.min(iqr / 1.34);
    0.9 * scale * n.powf(-0.2)
}

/// Silverman's rule for multivariate bandwidth selection
///
/// For d-dimensional data, uses the product rule:
/// h_i = σ_i * n^(-1/(d+4))
///
/// Where:
/// - σ_i is the standard deviation of dimension i
/// - n is the number of data points
/// - d is the number of dimensions
///
/// # Arguments
///
/// * `data` - Training data (n_samples × n_dimensions)
///
/// # Returns
///
/// Vector of bandwidths, one per dimension
///
/// # Example
///
/// ```
/// use nmraster_statistics::kde::bandwidth::silverman_bandwidth_multivariate;
///
/// let data = vec![
///     vec![8.0, 120.0, 55.0],
///     vec![8.1, 121.0, 56.0],
///     vec![8.2, 119.0, 54.0],
/// ];
/// let bandwidths = silverman_bandwidth_multivariate(&data);
/// ```
pub fn silverman_bandwidth_multivariate(data: &[Vec<f64>]) -> Vec<f64> {
    if data.is_empty() {
        return vec![];
    }

    let n = data.len() as f64;
    let d = data[0].len();

    // Extract each dimension
    let mut bandwidths = Vec::with_capacity(d);

    for dim in 0..d {
        let dim_data: Vec<f64> = data.iter().map(|point| point[dim]).collect();
        let sigma = std_dev(&dim_data);

        // Multivariate rule: h_i = σ_i * n^(-1/(d+4))
        let h = sigma * n.powf(-1.0 / (d as f64 + 4.0));
        bandwidths.push(h);
    }

    bandwidths
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_std_dev() {
        let data = vec![1.0, 2.0, 3.0, 4.0, 5.0];
        let sd = std_dev(&data);
        assert!((sd - 1.414).abs() < 0.01); // Should be ~√2
    }

    #[test]
    fn test_std_dev_constant() {
        let data = vec![5.0, 5.0, 5.0, 5.0];
        let sd = std_dev(&data);
        assert_eq!(sd, 0.0);
    }

    #[test]
    fn test_interquartile_range() {
        let data = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
        let iqr = interquartile_range(&data);
        assert_eq!(iqr, 4.0); // Q3 (6) - Q1 (2) = 4
    }

    #[test]
    fn test_silverman_bandwidth() {
        // Normal-ish data around 8.0
        let data = vec![7.8, 7.9, 8.0, 8.0, 8.1, 8.1, 8.2, 8.3];
        let h = silverman_bandwidth(&data);

        // Should be positive and reasonable (roughly 0.05-0.15 for this data)
        assert!(h > 0.0);
        assert!(h < 1.0);
    }

    #[test]
    fn test_silverman_bandwidth_empty() {
        let data = vec![];
        let h = silverman_bandwidth(&data);
        assert_eq!(h, 1.0); // Fallback value
    }

    #[test]
    fn test_silverman_bandwidth_multivariate() {
        let data = vec![
            vec![8.0, 120.0, 55.0],
            vec![8.1, 121.0, 56.0],
            vec![8.2, 119.0, 54.0],
            vec![8.0, 120.5, 55.5],
        ];

        let bandwidths = silverman_bandwidth_multivariate(&data);

        assert_eq!(bandwidths.len(), 3);
        // All bandwidths should be positive
        assert!(bandwidths.iter().all(|&h| h > 0.0));
    }

    #[test]
    fn test_silverman_multivariate_empty() {
        let data: Vec<Vec<f64>> = vec![];
        let bandwidths = silverman_bandwidth_multivariate(&data);
        assert!(bandwidths.is_empty());
    }
}
