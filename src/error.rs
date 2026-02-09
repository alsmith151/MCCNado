//! Custom error handling for MCCNado.

use pyo3::prelude::*;
use thiserror::Error;

/// Custom error type for MCCNado.
#[derive(Debug, Error)]
pub enum MccNadoError {
    /// IO error wrap.
    #[error("IO error: {0}")]
    Io(#[from] std::io::Error),

    /// JSON error wrap.
    #[error("JSON error: {0}")]
    Json(#[from] serde_json::Error),

    /// BAM specific error.
    #[error("BAM error: {0}")]
    Bam(String),

    /// FASTQ specific error.
    #[error("FASTQ error: {0}")]
    Fastq(String),

    /// Read name parsing error.
    #[error("Invalid read name: {name}, reason: {reason}")]
    InvalidReadName {
        /// The problematic read name.
        name: String,
        /// The reason why it failed to parse.
        reason: String,
    },

    /// Missing data error.
    #[error("Missing data: {0}")]
    MissingData(String),

    /// Generic error wrap.
    #[error("Generic error: {0}")]
    Generic(String),
}

impl From<MccNadoError> for PyErr {
    fn from(err: MccNadoError) -> PyErr {
        match err {
            MccNadoError::Io(e) => e.into(),
            MccNadoError::Json(e) => pyo3::exceptions::PyValueError::new_err(e.to_string()),
            MccNadoError::Bam(msg) => pyo3::exceptions::PyIOError::new_err(msg),
            MccNadoError::Fastq(msg) => pyo3::exceptions::PyIOError::new_err(msg),
            MccNadoError::InvalidReadName { name, reason } => {
                pyo3::exceptions::PyValueError::new_err(format!("{}: {}", name, reason))
            }
            MccNadoError::MissingData(msg) => pyo3::exceptions::PyValueError::new_err(msg),
            MccNadoError::Generic(msg) => pyo3::exceptions::PyRuntimeError::new_err(msg),
        }
    }
}

/// Helper to convert MccNadoError to PyResult.
pub fn to_pyresult<T>(res: Result<T, MccNadoError>) -> PyResult<T> {
    res.map_err(Into::into)
}

/// Shortcut to convert MccNadoError directly to PyErr.
pub fn error_to_pyerr(err: MccNadoError) -> PyErr {
    err.into()
}
