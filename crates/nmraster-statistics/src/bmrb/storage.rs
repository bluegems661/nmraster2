//! Chemical shift storage using Apache Parquet

use super::types::{BMRBStatistics, ChemicalShiftEntry, DownloadFilters};
use nmraster_core::{AminoAcid, AtomName};
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use thiserror::Error;

use arrow::array::{
    Array, ArrayRef, Float64Array, Float64Builder, Int32Array, Int32Builder, Int64Array, StringArray,
    StringBuilder,
};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ArrowWriter;
use parquet::file::properties::WriterProperties;

#[derive(Debug, Error)]
pub enum StorageError {
    #[error("IO error: {0}")]
    Io(#[from] std::io::Error),

    #[error("Parquet error: {0}")]
    Parquet(#[from] parquet::errors::ParquetError),

    #[error("Arrow error: {0}")]
    Arrow(#[from] arrow::error::ArrowError),

    #[error("Invalid data: {0}")]
    InvalidData(String),
}

pub type Result<T> = std::result::Result<T, StorageError>;

/// Stores chemical shifts in efficient Parquet format
///
/// # Example
///
/// ```no_run
/// use nmraster_statistics::bmrb::ChemicalShiftStorage;
/// use nmraster_core::AminoAcid;
///
/// # fn example() -> Result<(), Box<dyn std::error::Error>> {
/// let storage = ChemicalShiftStorage::new("data/bmrb/processed/chemical_shifts.parquet");
///
/// // Write data
/// // storage.write_parquet(&entries)?;
///
/// // Query specific atom type
/// let ala_h_shifts = storage.query(AminoAcid::Ala, "H")?;
/// println!("Found {} ALA H shifts", ala_h_shifts.len());
/// # Ok(())
/// # }
/// ```
pub struct ChemicalShiftStorage {
    path: PathBuf,
}

impl ChemicalShiftStorage {
    /// Create a new storage instance
    pub fn new<P: AsRef<Path>>(path: P) -> Self {
        Self {
            path: path.as_ref().to_path_buf(),
        }
    }

    /// Write chemical shifts to Parquet file
    ///
    /// This creates a compressed Parquet file with the following schema:
    /// - bmrb_id: string
    /// - residue_seq_id: int32
    /// - residue_type: string
    /// - atom_name: string
    /// - atom_type: string
    /// - shift_value: double
    /// - shift_error: double (nullable)
    /// - ph: double (nullable)
    /// - temperature: double (nullable)
    /// - pressure: double (nullable)
    /// - citation: string (nullable)
    pub fn write_parquet(&self, entries: &[ChemicalShiftEntry]) -> Result<()> {
        // Ensure parent directory exists
        if let Some(parent) = self.path.parent() {
            std::fs::create_dir_all(parent)?;
        }

        // Define schema
        let schema = Arc::new(Schema::new(vec![
            Field::new("bmrb_id", DataType::Utf8, false),
            Field::new("residue_seq_id", DataType::Int32, false),
            Field::new("residue_type", DataType::Utf8, false),
            Field::new("atom_name", DataType::Utf8, false),
            Field::new("atom_type", DataType::Utf8, false),
            Field::new("shift_value", DataType::Float64, false),
            Field::new("shift_error", DataType::Float64, true),
            Field::new("ph", DataType::Float64, true),
            Field::new("temperature", DataType::Float64, true),
            Field::new("pressure", DataType::Float64, true),
            Field::new("citation", DataType::Utf8, true),
        ]));

        // Build arrays
        let mut bmrb_id_builder = StringBuilder::new();
        let mut seq_id_builder = Int32Builder::new();
        let mut residue_type_builder = StringBuilder::new();
        let mut atom_name_builder = StringBuilder::new();
        let mut atom_type_builder = StringBuilder::new();
        let mut shift_value_builder = Float64Builder::new();
        let mut shift_error_builder = Float64Builder::new();
        let mut ph_builder = Float64Builder::new();
        let mut temp_builder = Float64Builder::new();
        let mut pressure_builder = Float64Builder::new();
        let mut citation_builder = StringBuilder::new();

        for entry in entries {
            bmrb_id_builder.append_value(&entry.bmrb_id);
            seq_id_builder.append_value(entry.residue_seq_id);
            residue_type_builder.append_value(entry.residue_type.three_letter());
            atom_name_builder.append_value(entry.atom_name.as_str());
            atom_type_builder.append_value(match entry.atom_type {
                super::types::Nucleus::H => "H",
                super::types::Nucleus::N => "N",
                super::types::Nucleus::C => "C",
            });
            shift_value_builder.append_value(entry.shift_value);

            if let Some(err) = entry.shift_error {
                shift_error_builder.append_value(err);
            } else {
                shift_error_builder.append_null();
            }

            if let Some(ph) = entry.ph {
                ph_builder.append_value(ph);
            } else {
                ph_builder.append_null();
            }

            if let Some(temp) = entry.temperature {
                temp_builder.append_value(temp);
            } else {
                temp_builder.append_null();
            }

            if let Some(press) = entry.pressure {
                pressure_builder.append_value(press);
            } else {
                pressure_builder.append_null();
            }

            if let Some(cite) = &entry.citation {
                citation_builder.append_value(cite);
            } else {
                citation_builder.append_null();
            }
        }

        // Create arrays
        let columns: Vec<ArrayRef> = vec![
            Arc::new(bmrb_id_builder.finish()),
            Arc::new(seq_id_builder.finish()),
            Arc::new(residue_type_builder.finish()),
            Arc::new(atom_name_builder.finish()),
            Arc::new(atom_type_builder.finish()),
            Arc::new(shift_value_builder.finish()),
            Arc::new(shift_error_builder.finish()),
            Arc::new(ph_builder.finish()),
            Arc::new(temp_builder.finish()),
            Arc::new(pressure_builder.finish()),
            Arc::new(citation_builder.finish()),
        ];

        // Create record batch
        let batch = RecordBatch::try_new(schema.clone(), columns)?;

        // Write to Parquet with compression
        let file = File::create(&self.path)?;
        let props = WriterProperties::builder()
            .set_compression(parquet::basic::Compression::SNAPPY)
            .build();

        let mut writer = ArrowWriter::try_new(file, schema, Some(props))?;
        writer.write(&batch)?;
        writer.close()?;

        println!(
            "Wrote {} chemical shifts to {}",
            entries.len(),
            self.path.display()
        );

        Ok(())
    }

    /// Read all chemical shifts from Parquet file
    pub fn read_parquet(&self) -> Result<Vec<ChemicalShiftEntry>> {
        let file = File::open(&self.path)?;
        let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        let reader = builder.build()?;

        let mut entries = Vec::new();

        for batch_result in reader {
            let batch = batch_result?;
            entries.extend(self.parse_batch(&batch)?);
        }

        Ok(entries)
    }

    /// Query shifts for a specific amino acid and atom
    ///
    /// Returns a vector of shift values (in ppm) for the specified combination.
    pub fn query(&self, amino_acid: AminoAcid, atom: &str) -> Result<Vec<f64>> {
        let file = File::open(&self.path)?;
        let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        let reader = builder.build()?;

        let mut shifts = Vec::new();
        let aa_str = amino_acid.three_letter();

        for batch_result in reader {
            let batch = batch_result?;
            let num_rows = batch.num_rows();

            let residue_types = batch
                .column_by_name("residue_type")
                .ok_or_else(|| StorageError::InvalidData("Missing column: residue_type".into()))?
                .as_any()
                .downcast_ref::<StringArray>()
                .ok_or_else(|| StorageError::InvalidData("Invalid type for residue_type".into()))?;

            let atom_names = batch
                .column_by_name("atom_name")
                .ok_or_else(|| StorageError::InvalidData("Missing column: atom_name".into()))?
                .as_any()
                .downcast_ref::<StringArray>()
                .ok_or_else(|| StorageError::InvalidData("Invalid type for atom_name".into()))?;

            let shift_values = batch
                .column_by_name("shift_value")
                .ok_or_else(|| StorageError::InvalidData("Missing column: shift_value".into()))?
                .as_any()
                .downcast_ref::<Float64Array>()
                .ok_or_else(|| StorageError::InvalidData("Invalid type for shift_value".into()))?;

            for i in 0..num_rows {
                if !residue_types.is_null(i) && !atom_names.is_null(i) && !shift_values.is_null(i)
                {
                    if residue_types.value(i) == aa_str && atom_names.value(i) == atom {
                        shifts.push(shift_values.value(i));
                    }
                }
            }
        }

        Ok(shifts)
    }

    /// Get statistics summary from stored data
    pub fn get_stats(&self) -> Result<BMRBStatistics> {
        let entries = self.read_parquet()?;
        let filters = DownloadFilters::default(); // Placeholder
        Ok(BMRBStatistics::from_entries(&entries, &filters))
    }

    /// Parse a record batch into chemical shift entries
    fn parse_batch(&self, batch: &RecordBatch) -> Result<Vec<ChemicalShiftEntry>> {
        let num_rows = batch.num_rows();
        let mut entries = Vec::with_capacity(num_rows);

        // Get column arrays
        let bmrb_ids = self.get_string_column(batch, "bmrb_id")?;
        let seq_ids = self.get_int32_column(batch, "residue_seq_id")?;
        let residue_types = self.get_string_column(batch, "residue_type")?;
        let atom_names = self.get_string_column(batch, "atom_name")?;
        let atom_types = self.get_string_column(batch, "atom_type")?;
        let shift_values = self.get_float64_column(batch, "shift_value")?;

        for i in 0..num_rows {
            if bmrb_ids.is_null(i)
                || residue_types.is_null(i)
                || atom_names.is_null(i)
                || atom_types.is_null(i)
                || shift_values.is_null(i)
            {
                continue;
            }

            // Skip unknown/modified amino acids (e.g., PHF is phospho-phenylalanine)
            let residue_type = match AminoAcid::from_three_letter(residue_types.value(i)) {
                Ok(aa) => aa,
                Err(_) => {
                    // Skip modified or unknown residues
                    continue;
                }
            };

            let atom_type = match atom_types.value(i) {
                "H" => super::types::Nucleus::H,
                "N" => super::types::Nucleus::N,
                "C" => super::types::Nucleus::C,
                _ => {
                    return Err(StorageError::InvalidData(format!(
                        "Unknown atom type: {}",
                        atom_types.value(i)
                    )))
                }
            };

            entries.push(ChemicalShiftEntry {
                bmrb_id: bmrb_ids.value(i).to_string(),
                residue_seq_id: seq_ids[i],
                residue_type,
                atom_name: AtomName::parse(atom_names.value(i)),
                atom_type,
                shift_value: shift_values.value(i),
                shift_error: None,
                ph: None,
                temperature: None,
                pressure: None,
                citation: None,
            });
        }

        Ok(entries)
    }

    fn get_string_column<'a>(
        &self,
        batch: &'a RecordBatch,
        name: &str,
    ) -> Result<&'a StringArray> {
        batch
            .column_by_name(name)
            .ok_or_else(|| StorageError::InvalidData(format!("Missing column: {}", name)))?
            .as_any()
            .downcast_ref::<StringArray>()
            .ok_or_else(|| StorageError::InvalidData(format!("Invalid type for {}", name)))
    }

    fn get_int32_column<'a>(&self, batch: &'a RecordBatch, name: &str) -> Result<Vec<i32>> {
        let column = batch
            .column_by_name(name)
            .ok_or_else(|| StorageError::InvalidData(format!("Missing column: {}", name)))?;

        // Try Int32 first
        if let Some(int32_array) = column.as_any().downcast_ref::<Int32Array>() {
            return Ok((0..int32_array.len())
                .map(|i| int32_array.value(i))
                .collect());
        }

        // Try Int64 (from Python pandas)
        if let Some(int64_array) = column.as_any().downcast_ref::<Int64Array>() {
            return Ok((0..int64_array.len())
                .map(|i| int64_array.value(i) as i32)
                .collect());
        }

        Err(StorageError::InvalidData(format!("Invalid type for {}", name)))
    }

    fn get_float64_column<'a>(
        &self,
        batch: &'a RecordBatch,
        name: &str,
    ) -> Result<&'a Float64Array> {
        batch
            .column_by_name(name)
            .ok_or_else(|| StorageError::InvalidData(format!("Missing column: {}", name)))?
            .as_any()
            .downcast_ref::<Float64Array>()
            .ok_or_else(|| StorageError::InvalidData(format!("Invalid type for {}", name)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::super::types::Nucleus;
    use tempfile::TempDir;

    fn create_test_entry() -> ChemicalShiftEntry {
        ChemicalShiftEntry {
            bmrb_id: "15000".to_string(),
            residue_seq_id: 1,
            residue_type: AminoAcid::Ala,
            atom_name: AtomName::parse("H"),
            atom_type: Nucleus::H,
            shift_value: 8.25,
            shift_error: Some(0.01),
            ph: Some(7.0),
            temperature: Some(298.0),
            pressure: None,
            citation: None,
        }
    }

    #[test]
    fn test_parquet_roundtrip() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let path = temp_dir.path().join("test.parquet");

        let storage = ChemicalShiftStorage::new(&path);

        // Write test data
        let entries = vec![create_test_entry()];
        storage.write_parquet(&entries)?;

        // Read back
        let loaded = storage.read_parquet()?;

        assert_eq!(loaded.len(), 1);
        assert_eq!(loaded[0].bmrb_id, "15000");
        assert_eq!(loaded[0].residue_type, AminoAcid::Ala);
        assert_eq!(loaded[0].shift_value, 8.25);

        Ok(())
    }

    #[test]
    fn test_query() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let path = temp_dir.path().join("test.parquet");

        let storage = ChemicalShiftStorage::new(&path);

        // Write test data
        let mut entries = vec![];
        for i in 0..10 {
            entries.push(ChemicalShiftEntry {
                bmrb_id: "15000".to_string(),
                residue_seq_id: i,
                residue_type: AminoAcid::Ala,
                atom_name: AtomName::parse("H"),
                atom_type: Nucleus::H,
                shift_value: 8.0 + (i as f64) * 0.1,
                shift_error: None,
                ph: None,
                temperature: None,
                pressure: None,
                citation: None,
            });
        }

        storage.write_parquet(&entries)?;

        // Query ALA H shifts
        let shifts = storage.query(AminoAcid::Ala, "H")?;
        assert_eq!(shifts.len(), 10);
        assert_eq!(shifts[0], 8.0);
        assert_eq!(shifts[9], 8.9);

        Ok(())
    }
}
