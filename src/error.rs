use std::fmt;

/// Errors produced by cosmic-web algorithms.
#[derive(Debug)]
pub enum CosmicError {
    /// Fewer than two agents provided.
    InsufficientAgents(usize),
    /// Dimension mismatch between agents.
    DimensionMismatch { expected: usize, got: usize },
    /// Bandwidth or linking-length parameter is non-positive.
    InvalidParameter(String),
    /// Empty density field.
    EmptyField,
}

impl fmt::Display for CosmicError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InsufficientAgents(n) => {
                write!(f, "need at least 2 agents, got {n}")
            }
            Self::DimensionMismatch { expected, got } => {
                write!(f, "dimension mismatch: expected {expected}, got {got}")
            }
            Self::InvalidParameter(msg) => write!(f, "invalid parameter: {msg}"),
            Self::EmptyField => write!(f, "density field is empty"),
        }
    }
}

impl std::error::Error for CosmicError {}
