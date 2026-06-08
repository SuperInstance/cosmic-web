//! # cosmic-web
//!
//! Fleet agents as large-scale cosmic structure: dense clusters (agent hubs),
//! filaments connecting them (communication channels), and voids (unexplored
//! regions). This crate models the fleet as large-scale structure using tools
//! from cosmology: MST for filaments, watershed for voids, friends-of-friends
//! for clusters, and statistical measures (two-point correlation ξ(r), power
//! spectrum P(k)).

mod cluster;
mod density;
mod error;
mod filament;
mod large_scale;
mod node;
mod void_;

pub use cluster::{Cluster, ClusterFinder};
pub use density::DensityField;
pub use error::CosmicError;
pub use filament::{Filament, FilamentExtractor};
pub use large_scale::LSSStatistics;
pub use node::{HubDetector, HubNode};
pub use void_::{CosmicVoid, VoidFinder};

#[cfg(test)]
mod tests;

/// Euclidean distance between two points.
pub fn euclidean(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt()
}
