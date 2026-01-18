//! Multivariate Kernel Density Estimation

use super::bandwidth::silverman_bandwidth_multivariate;
use super::kernel::{log_multivariate_gaussian_kernel, multivariate_gaussian_kernel};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Multivariate Kernel Density Estimator
///
/// Estimates joint probability density for multiple chemical shift types
/// using product kernel (independent bandwidth per dimension).
///
/// # Example
///
/// ```
/// use nmraster_statistics::kde::MultivariateKDE;
/// use std::collections::HashMap;
///
/// let mut shifts_per_atom = HashMap::new();
/// shifts_per_atom.insert("H".to_string(), vec![8.0, 8.1, 8.2]);
/// shifts_per_atom.insert("N".to_string(), vec![120.0, 121.0, 119.0]);
///
/// let kde = MultivariateKDE::train(shifts_per_atom);
///
/// // Evaluate joint PDF
/// let mut point = HashMap::new();
/// point.insert("H".to_string(), 8.1);
/// point.insert("N".to_string(), 120.5);
/// let density = kde.pdf(&point);
/// ```
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MultivariateKDE {
    /// Training data (n_samples × n_dimensions)
    data: Vec<Vec<f64>>,

    /// Bandwidth per dimension
    bandwidths: Vec<f64>,

    /// Atom names corresponding to each dimension
    atom_names: Vec<String>,

    /// Mapping from atom name to dimension index
    #[serde(skip)]
    atom_index: HashMap<String, usize>,
}

impl MultivariateKDE {
    /// Train a multivariate KDE from chemical shift data
    ///
    /// # Arguments
    ///
    /// * `shifts_per_atom` - Map from atom name (e.g., "H", "N") to shift values
    ///
    /// # Returns
    ///
    /// Trained multivariate KDE
    ///
    /// # Panics
    ///
    /// Panics if all atoms don't have the same number of observations
    pub fn train(shifts_per_atom: HashMap<String, Vec<f64>>) -> Self {
        if shifts_per_atom.is_empty() {
            return Self {
                data: vec![],
                bandwidths: vec![],
                atom_names: vec![],
                atom_index: HashMap::new(),
            };
        }

        // Sort atom names for consistent ordering
        let mut atom_names: Vec<String> = shifts_per_atom.keys().cloned().collect();
        atom_names.sort();

        // Check all atoms have same number of observations
        let n_samples = shifts_per_atom[&atom_names[0]].len();
        assert!(
            shifts_per_atom
                .values()
                .all(|v| v.len() == n_samples),
            "All atoms must have the same number of observations"
        );

        // Convert to matrix format (n_samples × n_dimensions)
        let data: Vec<Vec<f64>> = (0..n_samples)
            .map(|i| {
                atom_names
                    .iter()
                    .map(|atom| shifts_per_atom[atom][i])
                    .collect()
            })
            .collect();

        // Compute bandwidths using Silverman's rule
        let bandwidths = silverman_bandwidth_multivariate(&data);

        // Create atom index mapping
        let atom_index: HashMap<String, usize> = atom_names
            .iter()
            .enumerate()
            .map(|(i, name)| (name.clone(), i))
            .collect();

        Self {
            data,
            bandwidths,
            atom_names,
            atom_index,
        }
    }

    /// Evaluate joint PDF for all observed atoms
    ///
    /// # Arguments
    ///
    /// * `point` - Map from atom name to chemical shift value
    ///
    /// # Returns
    ///
    /// Joint probability density
    ///
    /// # Panics
    ///
    /// Panics if point contains atoms not in training data
    pub fn pdf(&self, point: &HashMap<String, f64>) -> f64 {
        if self.data.is_empty() {
            return 0.0;
        }

        // Build point vector in correct order
        let x: Vec<f64> = self
            .atom_names
            .iter()
            .map(|atom| *point.get(atom).expect("Missing atom in point"))
            .collect();

        self.pdf_vector(&x)
    }

    /// Evaluate PDF from vector (assumes correct ordering)
    fn pdf_vector(&self, x: &[f64]) -> f64 {
        if self.data.is_empty() {
            return 0.0;
        }

        let n = self.data.len() as f64;
        let h_product: f64 = self.bandwidths.iter().product();

        let sum: f64 = self
            .data
            .iter()
            .map(|xi| {
                let u: Vec<f64> = x
                    .iter()
                    .zip(xi.iter())
                    .zip(self.bandwidths.iter())
                    .map(|((&x_val, &xi_val), &h)| (x_val - xi_val) / h)
                    .collect();

                multivariate_gaussian_kernel(&u)
            })
            .sum();

        sum / (n * h_product)
    }

    /// Evaluate marginal PDF for subset of observed atoms
    ///
    /// For missing atoms, marginalizes over those dimensions by integrating them out.
    /// Since we use product kernels, marginalization = just evaluate on observed dimensions.
    ///
    /// # Arguments
    ///
    /// * `observed` - Map from atom name to chemical shift value (subset of all atoms)
    ///
    /// # Returns
    ///
    /// Marginal probability density
    pub fn marginal_pdf(&self, observed: &HashMap<String, f64>) -> f64 {
        if self.data.is_empty() || observed.is_empty() {
            return 0.0;
        }

        // Get indices of observed dimensions
        let observed_indices: Vec<usize> = observed
            .keys()
            .filter_map(|atom| self.atom_index.get(atom).copied())
            .collect();

        if observed_indices.is_empty() {
            return 0.0;
        }

        // Extract observed dimensions from data
        let marginal_data: Vec<Vec<f64>> = self
            .data
            .iter()
            .map(|point| {
                observed_indices
                    .iter()
                    .map(|&idx| point[idx])
                    .collect()
            })
            .collect();

        // Extract observed bandwidths
        let marginal_bandwidths: Vec<f64> = observed_indices
            .iter()
            .map(|&idx| self.bandwidths[idx])
            .collect();

        // Build observed point vector
        let x: Vec<f64> = observed_indices
            .iter()
            .map(|&idx| *observed.get(&self.atom_names[idx]).unwrap())
            .collect();

        // Evaluate marginal KDE
        let n = marginal_data.len() as f64;
        let h_product: f64 = marginal_bandwidths.iter().product();

        let sum: f64 = marginal_data
            .iter()
            .map(|xi| {
                let u: Vec<f64> = x
                    .iter()
                    .zip(xi.iter())
                    .zip(marginal_bandwidths.iter())
                    .map(|((&x_val, &xi_val), &h)| (x_val - xi_val) / h)
                    .collect();

                multivariate_gaussian_kernel(&u)
            })
            .sum();

        sum / (n * h_product)
    }

    /// Evaluate log PDF (more numerically stable)
    pub fn log_pdf(&self, point: &HashMap<String, f64>) -> f64 {
        if self.data.is_empty() {
            return f64::NEG_INFINITY;
        }

        // Build point vector in correct order
        let x: Vec<f64> = self
            .atom_names
            .iter()
            .map(|atom| *point.get(atom).expect("Missing atom in point"))
            .collect();

        self.log_pdf_vector(&x)
    }

    /// Evaluate log PDF from vector
    fn log_pdf_vector(&self, x: &[f64]) -> f64 {
        if self.data.is_empty() {
            return f64::NEG_INFINITY;
        }

        let n = self.data.len() as f64;
        let log_h_product: f64 = self.bandwidths.iter().map(|h| h.ln()).sum();

        // Log-sum-exp trick
        let log_terms: Vec<f64> = self
            .data
            .iter()
            .map(|xi| {
                let u: Vec<f64> = x
                    .iter()
                    .zip(xi.iter())
                    .zip(self.bandwidths.iter())
                    .map(|((&x_val, &xi_val), &h)| (x_val - xi_val) / h)
                    .collect();

                log_multivariate_gaussian_kernel(&u)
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

        max_log + sum_exp.ln() - n.ln() - log_h_product
    }

    /// Get atom names
    pub fn atom_names(&self) -> &[String] {
        &self.atom_names
    }

    /// Get bandwidths
    pub fn bandwidths(&self) -> &[f64] {
        &self.bandwidths
    }

    /// Get number of training points
    pub fn n_points(&self) -> usize {
        self.data.len()
    }

    /// Get number of dimensions
    pub fn n_dimensions(&self) -> usize {
        self.atom_names.len()
    }

    /// Get reference to training data (n_samples × n_dimensions matrix)
    pub fn data(&self) -> &[Vec<f64>] {
        &self.data
    }

    /// Get data for specific atoms (returns pairs of vectors)
    pub fn get_atom_data(&self, atom1: &str, atom2: &str) -> Option<(Vec<f64>, Vec<f64>)> {
        let idx1 = self.atom_index.get(atom1)?;
        let idx2 = self.atom_index.get(atom2)?;

        let data1: Vec<f64> = self.data.iter().map(|row| row[*idx1]).collect();
        let data2: Vec<f64> = self.data.iter().map(|row| row[*idx2]).collect();

        Some((data1, data2))
    }
}

// Implement deserialization post-processing to rebuild atom_index
impl MultivariateKDE {
    /// Rebuild atom index after deserialization
    pub fn rebuild_index(&mut self) {
        self.atom_index = self
            .atom_names
            .iter()
            .enumerate()
            .map(|(i, name)| (name.clone(), i))
            .collect();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn create_test_kde() -> MultivariateKDE {
        let mut shifts = HashMap::new();
        shifts.insert("H".to_string(), vec![8.0, 8.1, 8.2, 8.0, 8.1]);
        shifts.insert("N".to_string(), vec![120.0, 121.0, 119.0, 120.5, 120.2]);

        MultivariateKDE::train(shifts)
    }

    #[test]
    fn test_train() {
        let kde = create_test_kde();

        assert_eq!(kde.n_dimensions(), 2);
        assert_eq!(kde.n_points(), 5);
        assert_eq!(kde.atom_names(), &["H", "N"]);
        assert_eq!(kde.bandwidths().len(), 2);
    }

    #[test]
    fn test_pdf() {
        let kde = create_test_kde();

        let mut point = HashMap::new();
        point.insert("H".to_string(), 8.1);
        point.insert("N".to_string(), 120.0);

        let density = kde.pdf(&point);

        assert!(density > 0.0);
    }

    #[test]
    fn test_marginal_pdf() {
        let kde = create_test_kde();

        // Observe only H (marginalize over N)
        let mut observed = HashMap::new();
        observed.insert("H".to_string(), 8.1);

        let marginal_density = kde.marginal_pdf(&observed);

        assert!(marginal_density > 0.0);

        // Marginal should be different from joint
        let mut full = HashMap::new();
        full.insert("H".to_string(), 8.1);
        full.insert("N".to_string(), 120.0);
        let joint_density = kde.pdf(&full);

        // They should differ (marginal integrates over N)
        assert_ne!(marginal_density, joint_density);
    }

    #[test]
    fn test_log_pdf() {
        let kde = create_test_kde();

        let mut point = HashMap::new();
        point.insert("H".to_string(), 8.1);
        point.insert("N".to_string(), 120.0);

        let pdf = kde.pdf(&point);
        let log_pdf = kde.log_pdf(&point);

        assert!((log_pdf - pdf.ln()).abs() < 1e-8);
    }

    #[test]
    fn test_empty_kde() {
        let shifts = HashMap::new();
        let kde = MultivariateKDE::train(shifts);

        assert_eq!(kde.n_dimensions(), 0);
        assert_eq!(kde.n_points(), 0);

        let mut point = HashMap::new();
        point.insert("H".to_string(), 8.0);

        assert_eq!(kde.marginal_pdf(&point), 0.0);
    }

    #[test]
    fn test_atom_ordering() {
        let mut shifts = HashMap::new();
        // Insert in different order - should be sorted alphabetically
        shifts.insert("N".to_string(), vec![120.0, 121.0]);
        shifts.insert("CA".to_string(), vec![55.0, 56.0]);
        shifts.insert("H".to_string(), vec![8.0, 8.1]);

        let kde = MultivariateKDE::train(shifts);

        // Should be sorted: CA, H, N
        assert_eq!(kde.atom_names(), &["CA", "H", "N"]);
    }
}
