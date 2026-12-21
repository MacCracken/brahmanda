//! Error types for brahmanda.
//!
//! Every error constructed by the crate goes through a `#[cold]` helper in
//! this module, which also emits a structured [`tracing`] event:
//!
//! - `warn!` for rejected inputs (non-finite values, out-of-domain parameters)
//! - `error!` for computational failures (non-finite results, quadrature or
//!   root-finding that did not converge)

use thiserror::Error;

/// Errors that can occur in large-scale structure computations.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum BrahmandaError {
    /// Invalid galaxy parameters (mass, radius, etc.).
    #[error("invalid galaxy parameter: {0}")]
    InvalidGalaxy(String),

    /// Invalid cosmological structure parameter.
    #[error("invalid structure parameter: {0}")]
    InvalidStructure(String),

    /// Numerical computation failed to converge.
    #[error("convergence failure after {iterations} iterations: {detail}")]
    ConvergenceFailed { iterations: usize, detail: String },

    /// Generic computation error (overflow, division by zero, etc.).
    #[error("computation error: {0}")]
    Computation(String),

    /// Non-finite input (NaN or Infinity).
    #[error("non-finite input in {context}: {value}")]
    NonFinite { context: &'static str, value: f64 },
}

/// Validate that a single f64 input is finite.
///
/// ```
/// use brahmanda::error::require_finite;
///
/// assert!(require_finite(1.0, "test").is_ok());
/// assert!(require_finite(f64::NAN, "test").is_err());
/// assert!(require_finite(f64::INFINITY, "test").is_err());
/// ```
#[inline]
pub fn require_finite(value: f64, context: &'static str) -> Result<(), BrahmandaError> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(non_finite_input(value, context))
    }
}

/// Validate that all f64 inputs are finite.
///
/// ```
/// use brahmanda::error::require_all_finite;
///
/// assert!(require_all_finite(&[1.0, 2.0, 3.0], "test").is_ok());
/// assert!(require_all_finite(&[1.0, f64::NAN], "test").is_err());
/// ```
#[inline]
pub fn require_all_finite(values: &[f64], context: &'static str) -> Result<(), BrahmandaError> {
    for &v in values {
        require_finite(v, context)?;
    }
    Ok(())
}

/// Validate that a computed result is finite.
///
/// ```
/// use brahmanda::error::ensure_finite;
///
/// assert_eq!(ensure_finite(42.0, "test").unwrap(), 42.0);
/// assert!(ensure_finite(f64::INFINITY, "test").is_err());
/// ```
#[inline]
pub fn ensure_finite(value: f64, context: &'static str) -> Result<f64, BrahmandaError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(non_finite_result(value, context))
    }
}

#[cold]
#[inline(never)]
fn non_finite_input(value: f64, context: &'static str) -> BrahmandaError {
    tracing::warn!(context, value, "non-finite input rejected");
    BrahmandaError::NonFinite { context, value }
}

#[cold]
#[inline(never)]
fn non_finite_result(value: f64, context: &'static str) -> BrahmandaError {
    tracing::error!(context, value, "computation produced a non-finite result");
    BrahmandaError::Computation(format!("{context}: result is {value}"))
}

/// Out-of-domain structure / cosmology parameter.
#[cold]
#[inline(never)]
pub(crate) fn invalid_structure(reason: &'static str) -> BrahmandaError {
    tracing::warn!(reason, "invalid structure parameter");
    BrahmandaError::InvalidStructure(reason.to_string())
}

/// Out-of-domain galaxy parameter.
#[cold]
#[inline(never)]
pub(crate) fn invalid_galaxy(reason: &'static str) -> BrahmandaError {
    tracing::warn!(reason, "invalid galaxy parameter");
    BrahmandaError::InvalidGalaxy(reason.to_string())
}

/// Generic computational failure with a static description.
#[cold]
#[inline(never)]
pub(crate) fn computation(
    context: &'static str,
    detail: impl core::fmt::Display,
) -> BrahmandaError {
    tracing::error!(context, %detail, "computation failed");
    BrahmandaError::Computation(format!("{context}: {detail}"))
}

/// Iterative method that did not converge.
#[cold]
#[inline(never)]
pub(crate) fn not_converged(iterations: usize, detail: &'static str) -> BrahmandaError {
    tracing::error!(iterations, detail, "iteration did not converge");
    BrahmandaError::ConvergenceFailed {
        iterations,
        detail: detail.to_string(),
    }
}
