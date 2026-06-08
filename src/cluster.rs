//! # Cluster — Repo Clusters
//!
//! Clusters are groups of tightly-coupled repos, like galaxy clusters in the cosmic web.
//! Detected via the friends-of-friends (FoF) algorithm with a configurable linking length.
//! The cluster mass function follows a similar scaling relation to the halo mass function.

use crate::{DependencyGraph, distance, DistanceMetric};
use serde::{Deserialize, Serialize};

/// A cluster: a group of tightly-coupled repos.
/// A cluster: a group of tightly-coupled repos detected via friends-of-friends.
///
/// Analogous to a galaxy cluster in the cosmic web.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Cluster {
    /// Repos in this cluster.
    pub repos: Vec<String>,
    /// "Mass" = total internal edge weight.
    pub mass: f64,
    /// Centroid position.
    pub centroid: Vec<f64>,
    /// Radius (max distance from centroid to member).
    pub radius: f64,
}

/// Detector for repo clusters via friends-of-friends algorithm.
/// Friends-of-friends cluster detector with configurable linking weight threshold.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ClusterDetector {
    /// Linking length for FoF algorithm (in edge weight space).
    /// Repos with edge weight >= this are "friends".
    pub linking_weight: f64,
}

impl Default for ClusterDetector {
    fn default() -> Self {
        Self { linking_weight: 0.5 }
    }
}

impl ClusterDetector {
    pub fn new(linking_weight: f64) -> Self {
        Self { linking_weight }
    }

    /// Detect clusters via friends-of-friends on the dependency graph.
    pub fn detect(&self, graph: &DependencyGraph) -> Vec<Cluster> {
        if graph.repos.is_empty() {
            return Vec::new();
        }

        let n = graph.repos.len();
        let idx: std::collections::HashMap<&str, usize> = graph
            .repos
            .iter()
            .enumerate()
            .map(|(i, r)| (r.as_str(), i))
            .collect();

        // Build adjacency with only edges above linking weight
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut edge_weights: std::collections::HashMap<(usize, usize), f64> = std::collections::HashMap::new();
        for e in &graph.edges {
            if e.weight >= self.linking_weight {
                if let (Some(&u), Some(&v)) = (idx.get(e.from.as_str()), idx.get(e.to.as_str())) {
                    adj[u].push(v);
                    adj[v].push(u);
                    edge_weights.insert((u.min(v), u.max(v)), e.weight);
                }
            }
        }

        // FoF: BFS to find connected components
        let mut visited = vec![false; n];
        let mut clusters = Vec::new();

        for start in 0..n {
            if visited[start] {
                continue;
            }
            let mut component = Vec::new();
            let mut queue = std::collections::VecDeque::new();
            queue.push_back(start);
            visited[start] = true;

            while let Some(node) = queue.pop_front() {
                component.push(node);
                for &nb in &adj[node] {
                    if !visited[nb] {
                        visited[nb] = true;
                        queue.push_back(nb);
                    }
                }
            }

            if component.len() < 2 {
                continue; // Single nodes aren't clusters
            }

            let repos: Vec<String> = component.iter().map(|&i| graph.repos[i].clone()).collect();
            let mut mass: f64 = 0.0;
            for &i in &component {
                for &j in &adj[i] {
                    let key = (i.min(j), i.max(j));
                    if let Some(&w) = edge_weights.get(&key) {
                        mass += w;
                    }
                }
            }
            mass /= 2.0; // each edge counted twice

            // Compute centroid from positions if available
            let centroid = match &graph.positions {
                Some(pos) => {
                    let dim = pos[0].len();
                    (0..dim)
                        .map(|d| {
                            component.iter().map(|&i| pos[i][d]).sum::<f64>() / component.len() as f64
                        })
                        .collect()
                }
                None => vec![0.0; 2], // no positions
            };

            // Radius
            let radius = match &graph.positions {
                Some(pos) => component
                    .iter()
                    .map(|&i| distance(&pos[i], &centroid, DistanceMetric::Euclidean))
                    .fold(0.0_f64, f64::max),
                None => (component.len() as f64).sqrt() * 0.5,
            };

            clusters.push(Cluster {
                repos,
                mass,
                centroid,
                radius,
            });
        }

        // Sort by mass descending
        clusters.sort_by(|a, b| b.mass.partial_cmp(&a.mass).unwrap_or(std::cmp::Ordering::Equal));
        clusters
    }

    /// Compute the cluster mass function: histogram of cluster masses.
    /// Returns (bin_centers, counts) analogous to the halo mass function.
    pub fn mass_function(clusters: &[Cluster], n_bins: usize) -> (Vec<f64>, Vec<usize>) {
        if clusters.is_empty() {
            return (Vec::new(), Vec::new());
        }
        let max_mass = clusters.iter().map(|c| c.mass).fold(0.0_f64, f64::max);
        let min_mass = clusters.iter().map(|c| c.mass).fold(f64::MAX, f64::min);
        if (max_mass - min_mass).abs() < 1e-12 {
            return (vec![min_mass], vec![clusters.len()]);
        }
        let bin_width = (max_mass - min_mass) / n_bins as f64;
        let mut counts = vec![0usize; n_bins];
        let mut centers = Vec::new();
        for i in 0..n_bins {
            centers.push(min_mass + (i as f64 + 0.5) * bin_width);
        }
        for c in clusters {
            let bin = ((c.mass - min_mass) / bin_width).floor() as usize;
            let bin = bin.min(n_bins - 1);
            counts[bin] += 1;
        }
        (centers, counts)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DependencyGraph;

    fn make_clustered_graph() -> DependencyGraph {
        let mut g = DependencyGraph::new();
        // Cluster 1
        g.add_edge("a", "b", 0.9);
        g.add_edge("b", "c", 0.8);
        g.add_edge("c", "a", 0.7);
        // Cluster 2
        g.add_edge("d", "e", 0.9);
        g.add_edge("e", "f", 0.8);
        // Weak link between clusters
        g.add_edge("c", "d", 0.1);
        g
    }

    #[test]
    fn test_detect_two_clusters() {
        let g = make_clustered_graph();
        let det = ClusterDetector::new(0.5);
        let clusters = det.detect(&g);
        assert_eq!(clusters.len(), 2);
        assert!(clusters[0].repos.contains(&"a".to_string()) || clusters[0].repos.contains(&"d".to_string()));
    }

    #[test]
    fn test_cluster_mass() {
        let g = make_clustered_graph();
        let det = ClusterDetector::new(0.5);
        let clusters = det.detect(&g);
        for c in &clusters {
            assert!(c.mass > 0.0);
        }
    }

    #[test]
    fn test_cluster_empty_graph() {
        let g = DependencyGraph::new();
        let det = ClusterDetector::default();
        assert!(det.detect(&g).is_empty());
    }

    #[test]
    fn test_single_edge_cluster() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0);
        let det = ClusterDetector::new(0.5);
        let clusters = det.detect(&g);
        assert_eq!(clusters.len(), 1);
        assert_eq!(clusters[0].repos.len(), 2);
    }

    #[test]
    fn test_no_cluster_below_threshold() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 0.1);
        let det = ClusterDetector::new(0.5);
        let clusters = det.detect(&g);
        assert!(clusters.is_empty());
    }

    #[test]
    fn test_mass_function() {
        let g = make_clustered_graph();
        let det = ClusterDetector::new(0.5);
        let clusters = det.detect(&g);
        let (centers, counts) = ClusterDetector::mass_function(&clusters, 5);
        assert_eq!(centers.len(), counts.len());
        assert!(counts.iter().sum::<usize>() > 0);
    }

    #[test]
    fn test_mass_function_empty() {
        let (centers, _counts) = ClusterDetector::mass_function(&[], 5);
        assert!(centers.is_empty());
    }

    #[test]
    fn test_cluster_serde() {
        let c = Cluster {
            repos: vec!["a".into(), "b".into()],
            mass: 1.5,
            centroid: vec![0.5, 0.5],
            radius: 0.3,
        };
        let json = serde_json::to_string(&c).unwrap();
        let c2: Cluster = serde_json::from_str(&json).unwrap();
        assert_eq!(c, c2);
    }

    #[test]
    fn test_detector_default() {
        let det = ClusterDetector::default();
        assert!((det.linking_weight - 0.5).abs() < 1e-9);
    }
}
