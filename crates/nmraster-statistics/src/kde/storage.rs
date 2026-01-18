//! KDE model storage and serialization

use super::multivariate::MultivariateKDE;
use super::univariate::UnivariateKDE;
use nmraster_core::AminoAcid;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Write};
use std::path::Path;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum StorageError {
    #[error("IO error: {0}")]
    Io(#[from] std::io::Error),

    #[error("Serialization error: {0}")]
    Serialization(#[from] bincode::Error),

    #[error("Model not found for amino acid: {0:?}")]
    ModelNotFound(AminoAcid),
}

pub type Result<T> = std::result::Result<T, StorageError>;

/// Metadata about trained KDE model
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KDEMetadata {
    /// Amino acid three-letter code
    amino_acid_code: String,

    /// Number of training samples
    pub n_samples: usize,

    /// Atoms included in multivariate KDE
    pub atoms: Vec<String>,

    /// Training date (ISO 8601)
    pub trained_at: String,

    /// BMRB data source information
    pub source: String,
}

impl KDEMetadata {
    /// Get amino acid
    pub fn amino_acid(&self) -> Result<AminoAcid> {
        AminoAcid::from_three_letter(&self.amino_acid_code)
            .map_err(|_| StorageError::Serialization(Box::new(
                bincode::ErrorKind::Custom(format!("Invalid amino acid code: {}", self.amino_acid_code))
            )))
    }
}

/// Trained KDE model for a single amino acid
///
/// Contains both univariate KDEs (one per atom) and a joint multivariate KDE
/// for all observed atoms together.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TrainedKDE {
    /// Metadata
    pub metadata: KDEMetadata,

    /// Univariate KDEs for individual atoms (e.g., "H", "N", "CA")
    pub univariate_kdes: HashMap<String, UnivariateKDE>,

    /// Joint multivariate KDE over all atoms
    pub multivariate_kde: MultivariateKDE,
}

impl TrainedKDE {
    /// Create a new trained KDE model
    pub fn new(
        amino_acid: AminoAcid,
        univariate_kdes: HashMap<String, UnivariateKDE>,
        multivariate_kde: MultivariateKDE,
        source: String,
    ) -> Self {
        let n_samples = multivariate_kde.n_points();
        let atoms = multivariate_kde.atom_names().to_vec();
        let trained_at = chrono::Utc::now().to_rfc3339();

        let metadata = KDEMetadata {
            amino_acid_code: amino_acid.three_letter().to_string(),
            n_samples,
            atoms,
            trained_at,
            source,
        };

        Self {
            metadata,
            univariate_kdes,
            multivariate_kde,
        }
    }

    /// Save model to disk (binary format)
    ///
    /// # Arguments
    ///
    /// * `path` - File path to save to (e.g., "models/ALA.kde")
    pub fn save<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let encoded = bincode::serialize(self)?;
        let mut file = File::create(path)?;
        file.write_all(&encoded)?;
        Ok(())
    }

    /// Load model from disk
    ///
    /// # Arguments
    ///
    /// * `path` - File path to load from
    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self> {
        let mut file = File::open(path)?;
        let mut buffer = Vec::new();
        file.read_to_end(&mut buffer)?;

        let mut model: TrainedKDE = bincode::deserialize(&buffer)?;

        // Rebuild atom index for multivariate KDE (lost during serialization)
        model.multivariate_kde.rebuild_index();

        Ok(model)
    }

    /// Get univariate KDE for specific atom
    pub fn get_univariate(&self, atom: &str) -> Option<&UnivariateKDE> {
        self.univariate_kdes.get(atom)
    }

    /// Get multivariate KDE
    pub fn get_multivariate(&self) -> &MultivariateKDE {
        &self.multivariate_kde
    }
}

/// Collection of trained KDE models for all amino acids
#[derive(Debug, Clone)]
pub struct KDELibrary {
    models: HashMap<AminoAcid, TrainedKDE>,
}

impl KDELibrary {
    /// Create empty library
    pub fn new() -> Self {
        Self {
            models: HashMap::new(),
        }
    }

    /// Load all KDE models from a directory
    ///
    /// Expects files named like "ALA.kde", "GLY.kde", etc.
    ///
    /// # Arguments
    ///
    /// * `dir_path` - Directory containing .kde files
    pub fn load_from_directory<P: AsRef<Path>>(dir_path: P) -> Result<Self> {
        let mut library = Self::new();

        for aa in AminoAcid::all() {
            let filename = format!("{}.kde", aa.three_letter());
            let path = dir_path.as_ref().join(filename);

            if path.exists() {
                let model = TrainedKDE::load(&path)?;
                library.add_model(*aa, model);
            }
        }

        Ok(library)
    }

    /// Add a model to the library
    pub fn add_model(&mut self, amino_acid: AminoAcid, model: TrainedKDE) {
        self.models.insert(amino_acid, model);
    }

    /// Get model for specific amino acid
    pub fn get(&self, amino_acid: AminoAcid) -> Result<&TrainedKDE> {
        self.models
            .get(&amino_acid)
            .ok_or(StorageError::ModelNotFound(amino_acid))
    }

    /// Check if library has model for amino acid
    pub fn has(&self, amino_acid: AminoAcid) -> bool {
        self.models.contains_key(&amino_acid)
    }

    /// Get number of models in library
    pub fn len(&self) -> usize {
        self.models.len()
    }

    /// Check if library is empty
    pub fn is_empty(&self) -> bool {
        self.models.is_empty()
    }

    /// Get all models
    pub fn models(&self) -> &HashMap<AminoAcid, TrainedKDE> {
        &self.models
    }

    /// Create library from existing models (useful for testing)
    pub fn from_models(models: HashMap<AminoAcid, TrainedKDE>) -> Self {
        Self { models }
    }
}

impl Default for KDELibrary {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::TempDir;

    fn create_test_kde() -> TrainedKDE {
        let mut univariate = HashMap::new();
        univariate.insert(
            "H".to_string(),
            UnivariateKDE::train(vec![8.0, 8.1, 8.2]),
        );

        let mut multivariate_data = HashMap::new();
        multivariate_data.insert("H".to_string(), vec![8.0, 8.1, 8.2]);
        multivariate_data.insert("N".to_string(), vec![120.0, 121.0, 119.0]);
        let multivariate = MultivariateKDE::train(multivariate_data);

        TrainedKDE::new(
            AminoAcid::Ala,
            univariate,
            multivariate,
            "test".to_string(),
        )
    }

    #[test]
    fn test_save_and_load() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let path = temp_dir.path().join("ALA.kde");

        let kde = create_test_kde();
        kde.save(&path)?;

        let loaded = TrainedKDE::load(&path)?;

        assert_eq!(loaded.metadata.amino_acid()?, AminoAcid::Ala);
        assert_eq!(loaded.metadata.n_samples, 3);
        assert_eq!(loaded.univariate_kdes.len(), 1);

        Ok(())
    }

    #[test]
    fn test_kde_library() -> Result<()> {
        let temp_dir = TempDir::new()?;

        // Create and save a model
        let kde = create_test_kde();
        let path = temp_dir.path().join("ALA.kde");
        kde.save(&path)?;

        // Load library
        let library = KDELibrary::load_from_directory(temp_dir.path())?;

        assert_eq!(library.len(), 1);
        assert!(library.has(AminoAcid::Ala));
        assert!(!library.has(AminoAcid::Gly));

        let ala_model = library.get(AminoAcid::Ala)?;
        assert_eq!(ala_model.metadata.amino_acid()?, AminoAcid::Ala);

        Ok(())
    }

    #[test]
    fn test_get_univariate() {
        let kde = create_test_kde();

        let h_kde = kde.get_univariate("H");
        assert!(h_kde.is_some());

        let ca_kde = kde.get_univariate("CA");
        assert!(ca_kde.is_none());
    }
}
