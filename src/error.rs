use thiserror::Error;

#[derive(Debug, Error)]
pub enum Error {
    #[error("invalid input: {0}")]
    InvalidInput(String),
    #[error("unsupported input: {0}")]
    Unsupported(String),
    #[error("IBP reduction failed: {0}")]
    Reduction(String),
    #[error("incomplete reduction or boundary data: {0}")]
    IncompleteReduction(String),
    #[error("numerical failure: {0}")]
    Numerical(String),
    #[error("resource limit: {0}")]
    Limit(String),
    #[error("requested accuracy was not reached: {0}")]
    Accuracy(String),
    /// Working precision cannot resolve endpoint arithmetic conditioning.
    /// Re-evaluation must use fresh source/boundary data at the suggested bits.
    #[error("insufficient working precision (at least {minimum_bits} bits): {context}")]
    InsufficientPrecision { minimum_bits: u32, context: String },
    /// The endpoint certificate proves a divergent mode. Terminal: never
    /// retried on another grid or at another precision.
    #[error("certified endpoint divergence at {key}: {proof}")]
    CertifiedDivergence { key: String, proof: String },
    /// Endpoint evidence is inconsistent (fail closed). Terminal.
    #[error("endpoint certificate conflict{}: {reason}", conflict_key(.key))]
    EndpointConflict { key: Option<String>, reason: String },
    /// The endpoint value is not certified finite and is withheld. Terminal.
    #[error("endpoint value withheld ({cause}): {reason}")]
    EndpointWithheld { cause: String, reason: String },
    #[error("calculation cancelled")]
    Cancelled,
    #[error("cache error: {0}")]
    Cache(String),
    #[error(transparent)]
    Io(#[from] std::io::Error),
}
pub type Result<T> = std::result::Result<T, Error>;

fn conflict_key(key: &Option<String>) -> String {
    key.as_ref().map(|k| format!(" at {k}")).unwrap_or_default()
}

impl Error {
    /// A terminal endpoint-certification outcome: callers propagate it
    /// unchanged and never retry it.
    pub fn is_terminal_endpoint(&self) -> bool {
        matches!(
            self,
            Self::CertifiedDivergence { .. }
                | Self::EndpointConflict { .. }
                | Self::EndpointWithheld { .. }
        )
    }
}
