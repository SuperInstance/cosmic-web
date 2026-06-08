//! # Cosmic Web
//!
//! The cosmic web as fleet architecture: filaments of repos connected by dependencies,
//! voids where no repos exist, clusters of tightly-coupled modules, and nodes as critical hubs.
//!
//! Large-scale structure of the SuperInstance ecosystem mapped to cosmology.

pub mod filament;
pub mod void_;
pub mod cluster;
pub mod node;
pub mod density;
pub mod large_scale;

pub use filament::{Filament, FilamentDetector};
pub use void_::{Void, VoidDetector};
pub use cluster::{Cluster, ClusterDetector};
pub use node::{HubNode, HubDetector};
pub use density::{DensityField, DensityEstimator};
pub use large_scale::{LSSStats, LSSAnalyzer};

use serde::{Deserialize, Serialize};

/// A dependency edge between two repos.
/// A weighted dependency edge between two repos.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct DependencyEdge {
    pub from: String,
    pub to: String,
    pub weight: f64,
}

/// The full dependency graph of the ecosystem.
/// The full dependency graph of the ecosystem with optional spatial embedding.
///
/// Repos are nodes, dependencies are weighted edges. Supports spring-layout positioning.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct DependencyGraph {
    pub repos: Vec<String>,
    pub edges: Vec<DependencyEdge>,
    /// Optional positional embedding of each repo in N-D space (for density/void analysis).
    pub positions: Option<Vec<Vec<f64>>>,
}

impl DependencyGraph {
    /// Create a new empty graph.
    pub fn new() -> Self {
        Self {
            repos: Vec::new(),
            edges: Vec::new(),
            positions: None,
        }
    }

    /// Create a graph from a list of repos and edges.
    pub fn from_edges(repos: Vec<String>, edges: Vec<DependencyEdge>) -> Self {
        Self {
            repos,
            edges,
            positions: None,
        }
    }

    /// Add a repo to the graph.
    pub fn add_repo(&mut self, name: &str) {
        if !self.repos.contains(&name.to_string()) {
            self.repos.push(name.to_string());
        }
    }

    /// Add a dependency edge.
    pub fn add_edge(&mut self, from: &str, to: &str, weight: f64) {
        self.add_repo(from);
        self.add_repo(to);
        self.edges.push(DependencyEdge {
            from: from.to_string(),
            to: to.to_string(),
            weight,
        });
    }

    /// Get the adjacency list representation.
    pub fn adjacency(&self) -> Vec<Vec<(usize, f64)>> {
        let n = self.repos.len();
        let mut adj = vec![Vec::new(); n];
        let idx: std::collections::HashMap<&str, usize> = self
            .repos
            .iter()
            .enumerate()
            .map(|(i, r)| (r.as_str(), i))
            .collect();
        for e in &self.edges {
            if let (Some(&u), Some(&v)) = (idx.get(e.from.as_str()), idx.get(e.to.as_str())) {
                adj[u].push((v, e.weight));
                adj[v].push((u, e.weight));
            }
        }
        adj
    }

    /// Get index of a repo by name.
    pub fn index_of(&self, name: &str) -> Option<usize> {
        self.repos.iter().position(|r| r == name)
    }

    /// Number of repos.
    pub fn len(&self) -> usize {
        self.repos.len()
    }

    /// Is the graph empty?
    pub fn is_empty(&self) -> bool {
        self.repos.is_empty()
    }

    /// Degree of a repo (number of connections).
    pub fn degree(&self, repo: &str) -> usize {
        self.edges
            .iter()
            .filter(|e| e.from == repo || e.to == repo)
            .count()
    }

    /// Compute a spring-layout 2D embedding for visualization.
    pub fn compute_positions(&mut self, iterations: usize) {
        if self.repos.is_empty() {
            return;
        }
        let n = self.repos.len();
        let mut pos: Vec<Vec<f64>> = (0..n)
            .map(|i| {
                let angle = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
                vec![angle.cos(), angle.sin()]
            })
            .collect();

        let adj = self.adjacency();
        let k = 1.0 / n as f64;

        for _ in 0..iterations {
            let mut forces = vec![vec![0.0; 2]; n];
            // Repulsion between all pairs
            for i in 0..n {
                for j in (i + 1)..n {
                    let dx = pos[i][0] - pos[j][0];
                    let dy = pos[i][1] - pos[j][1];
                    let dist = (dx * dx + dy * dy).sqrt().max(0.01);
                    let f = k * k / dist;
                    forces[i][0] += dx / dist * f;
                    forces[i][1] += dy / dist * f;
                    forces[j][0] -= dx / dist * f;
                    forces[j][1] -= dy / dist * f;
                }
            }
            // Attraction along edges
            for (i, neighbors) in adj.iter().enumerate() {
                for &(j, w) in neighbors {
                    if j > i {
                        let dx = pos[j][0] - pos[i][0];
                        let dy = pos[j][1] - pos[i][1];
                        let dist = (dx * dx + dy * dy).sqrt().max(0.01);
                        let f = dist * dist / k * w;
                        forces[i][0] += dx / dist * f;
                        forces[i][1] += dy / dist * f;
                        forces[j][0] -= dx / dist * f;
                        forces[j][1] -= dy / dist * f;
                    }
                }
            }
            // Apply forces with temperature cooling
            let temp: f64 = 0.1;
            for i in 0..n {
                let mag: f64 = (forces[i][0].powi(2) + forces[i][1].powi(2)).sqrt().max(0.001);
                let scale = if temp < mag { temp } else { mag };
                pos[i][0] += forces[i][0] * scale;
                pos[i][1] += forces[i][1] * scale;
            }
        }
        self.positions = Some(pos);
    }
}

impl Default for DependencyGraph {
    fn default() -> Self {
        Self::new()
    }
}

/// Distance function types for spatial computations.
/// Distance function for spatial computations on repo positions.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub enum DistanceMetric {
    Euclidean,
    Manhattan,
    Cosine,
}

/// Compute distance between two vectors.
pub fn distance(a: &[f64], b: &[f64], metric: DistanceMetric) -> f64 {
    match metric {
        DistanceMetric::Euclidean => a
            .iter()
            .zip(b.iter())
            .map(|(x, y)| (x - y).powi(2))
            .sum::<f64>()
            .sqrt(),
        DistanceMetric::Manhattan => a.iter().zip(b.iter()).map(|(x, y)| (x - y).abs()).sum(),
        DistanceMetric::Cosine => {
            let dot: f64 = a.iter().zip(b.iter()).map(|(x, y)| x * y).sum();
            let mag_a: f64 = a.iter().map(|x| x * x).sum::<f64>().sqrt();
            let mag_b: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
            if mag_a < 1e-12 || mag_b < 1e-12 {
                return 1.0;
            }
            1.0 - dot / (mag_a * mag_b)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_graph_new() {
        let g = DependencyGraph::new();
        assert!(g.is_empty());
        assert_eq!(g.len(), 0);
    }

    #[test]
    fn test_graph_add_repo() {
        let mut g = DependencyGraph::new();
        g.add_repo("alpha");
        g.add_repo("beta");
        g.add_repo("alpha"); // duplicate
        assert_eq!(g.len(), 2);
    }

    #[test]
    fn test_graph_add_edge() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0);
        g.add_edge("b", "c", 0.5);
        assert_eq!(g.len(), 3);
        assert_eq!(g.edges.len(), 2);
    }

    #[test]
    fn test_graph_degree() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0);
        g.add_edge("a", "c", 1.0);
        g.add_edge("a", "d", 1.0);
        assert_eq!(g.degree("a"), 3);
        assert_eq!(g.degree("b"), 1);
        assert_eq!(g.degree("e"), 0);
    }

    #[test]
    fn test_graph_adjacency() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0);
        let adj = g.adjacency();
        let ai = g.index_of("a").unwrap();
        assert!(adj[ai].iter().any(|(j, _)| g.repos[*j] == "b"));
    }

    #[test]
    fn test_graph_from_edges() {
        let g = DependencyGraph::from_edges(
            vec!["x".into(), "y".into()],
            vec![DependencyEdge {
                from: "x".into(),
                to: "y".into(),
                weight: 2.0,
            }],
        );
        assert_eq!(g.len(), 2);
        assert_eq!(g.edges[0].weight, 2.0);
    }

    #[test]
    fn test_distance_euclidean() {
        let a = vec![0.0, 0.0];
        let b = vec![3.0, 4.0];
        let d = distance(&a, &b, DistanceMetric::Euclidean);
        assert!((d - 5.0).abs() < 1e-9);
    }

    #[test]
    fn test_distance_manhattan() {
        let a = vec![0.0, 0.0];
        let b = vec![3.0, 4.0];
        let d = distance(&a, &b, DistanceMetric::Manhattan);
        assert!((d - 7.0).abs() < 1e-9);
    }

    #[test]
    fn test_distance_cosine() {
        let a = vec![1.0, 0.0];
        let b = vec![0.0, 1.0];
        let d = distance(&a, &b, DistanceMetric::Cosine);
        assert!((d - 1.0).abs() < 1e-9); // orthogonal
        let c = vec![1.0, 0.0];
        let d2 = distance(&a, &c, DistanceMetric::Cosine);
        assert!(d2.abs() < 1e-9); // identical
    }

    #[test]
    fn test_compute_positions() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0);
        g.add_edge("b", "c", 1.0);
        g.compute_positions(50);
        assert!(g.positions.is_some());
        let pos = g.positions.unwrap();
        assert_eq!(pos.len(), 3);
        assert_eq!(pos[0].len(), 2);
    }

    #[test]
    fn test_default_graph() {
        let g = DependencyGraph::default();
        assert!(g.is_empty());
    }

    #[test]
    fn test_serde_roundtrip() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.5);
        let json = serde_json::to_string(&g).unwrap();
        let g2: DependencyGraph = serde_json::from_str(&json).unwrap();
        assert_eq!(g, g2);
    }
}
