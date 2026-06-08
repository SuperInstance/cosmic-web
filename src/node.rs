//! # Node — Critical Hub Nodes
//!
//! Hub nodes are repos depended on by many others — the critical infrastructure of the ecosystem.
//! Like massive galaxy clusters at intersections of filaments, these are single points of failure.
//! Centrality measures: betweenness, degree, eigenvector centrality.

use crate::DependencyGraph;
use serde::{Deserialize, Serialize};

/// A hub node: a critical repo with high centrality.
/// A hub node: a critical repo with high centrality (single point of failure).
///
/// Like massive galaxy clusters at filament intersections.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct HubNode {
    /// Repository name.
    pub repo: String,
    /// Betweenness centrality: fraction of shortest paths through this node.
    pub betweenness: f64,
    /// Degree: number of direct dependencies.
    pub degree: usize,
    /// Eigenvector centrality: influence propagation.
    pub eigenvector_centrality: f64,
}

/// Detector for hub nodes via centrality measures.
/// Hub node detector using betweenness and eigenvector centrality.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HubDetector {
    /// Minimum degree to be considered a hub.
    pub min_degree: usize,
    /// Power iterations for eigenvector centrality.
    pub eigenvector_iterations: usize,
}

impl Default for HubDetector {
    fn default() -> Self {
        Self {
            min_degree: 2,
            eigenvector_iterations: 100,
        }
    }
}

impl HubDetector {
    pub fn new(min_degree: usize) -> Self {
        Self {
            min_degree,
            eigenvector_iterations: 100,
        }
    }

    /// Detect hub nodes by computing centrality measures.
    pub fn detect(&self, graph: &DependencyGraph) -> Vec<HubNode> {
        if graph.repos.is_empty() {
            return Vec::new();
        }

        let n = graph.repos.len();
        let adj = graph.adjacency();

        let degree_centrality: Vec<usize> = (0..n).map(|i| adj[i].len()).collect();
        let betweenness = self.compute_betweenness(&adj, n);
        let eigenvector = self.compute_eigenvector(&adj, n, self.eigenvector_iterations);

        let mut hubs = Vec::new();
        for i in 0..n {
            if degree_centrality[i] >= self.min_degree {
                hubs.push(HubNode {
                    repo: graph.repos[i].clone(),
                    betweenness: betweenness[i],
                    degree: degree_centrality[i],
                    eigenvector_centrality: eigenvector[i],
                });
            }
        }

        // Sort by betweenness (most critical first)
        hubs.sort_by(|a, b| b.betweenness.partial_cmp(&a.betweenness).unwrap_or(std::cmp::Ordering::Equal));
        hubs
    }

    /// Compute betweenness centrality using Brandes' algorithm.
    fn compute_betweenness(&self, adj: &[Vec<(usize, f64)>], n: usize) -> Vec<f64> {
        let mut bc = vec![0.0; n];

        for s in 0..n {
            // BFS from s
            let mut dist = vec![-1i64; n];
            let mut sigma = vec![0u64; n];
            let mut pred: Vec<Vec<usize>> = vec![Vec::new(); n];
            let mut stack = Vec::new();
            let mut queue = std::collections::VecDeque::new();

            dist[s] = 0;
            sigma[s] = 1;
            queue.push_back(s);

            while let Some(v) = queue.pop_front() {
                stack.push(v);
                for &(w, _w) in &adj[v] {
                    if dist[w] < 0 {
                        dist[w] = dist[v] + 1;
                        queue.push_back(w);
                    }
                    if dist[w] == dist[v] + 1 {
                        sigma[w] += sigma[v];
                        pred[w].push(v);
                    }
                }
            }

            let mut delta = vec![0.0; n];
            while let Some(w) = stack.pop() {
                for &v in &pred[w] {
                    if sigma[w] > 0 {
                        delta[v] += (sigma[v] as f64 / sigma[w] as f64) * (1.0 + delta[w]);
                    }
                }
                if w != s {
                    bc[w] += delta[w];
                }
            }
        }

        // Normalize
        let norm = if n > 2 {
            (n - 1) as f64 * (n - 2) as f64
        } else {
            1.0
        };
        for x in &mut bc {
            *x /= norm;
        }

        bc
    }

    /// Compute eigenvector centrality via power iteration.
    fn compute_eigenvector(&self, adj: &[Vec<(usize, f64)>], n: usize, iterations: usize) -> Vec<f64> {
        // Initialize with degree vector for faster convergence
        let mut x: Vec<f64> = (0..n).map(|i| adj[i].len() as f64).collect();
        let init_mag: f64 = x.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-12);
        for v in &mut x { *v /= init_mag; }

        for _ in 0..iterations {
            let mut new_x = vec![0.0; n];
            for i in 0..n {
                for &(j, w) in &adj[i] {
                    new_x[i] += x[j] * w;
                }
            }
            let mag: f64 = new_x.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-12);
            for v in &mut new_x { *v /= mag; }
            x = new_x;
        }

        // Ensure non-negative
        let sum: f64 = x.iter().sum();
        if sum < 0.0 {
            for v in &mut x { *v = -(*v); }
        }

        // Normalize to [0, 1]
        let max_val = x.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        if max_val.abs() > 1e-12 {
            for v in &mut x { *v /= max_val; }
        }

        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DependencyGraph;

    fn make_star_graph() -> DependencyGraph {
        let mut g = DependencyGraph::new();
        // Center "hub" connected to all others
        g.add_edge("hub", "a", 1.0);
        g.add_edge("hub", "b", 1.0);
        g.add_edge("hub", "c", 1.0);
        g.add_edge("hub", "d", 1.0);
        g
    }

    #[test]
    fn test_hub_star_center() {
        let g = make_star_graph();
        let det = HubDetector::new(2);
        let hubs = det.detect(&g);
        assert_eq!(hubs.len(), 1);
        assert_eq!(hubs[0].repo, "hub");
        assert_eq!(hubs[0].degree, 4);
    }

    #[test]
    fn test_hub_betweenness() {
        let g = make_star_graph();
        let det = HubDetector::new(2);
        let hubs = det.detect(&g);
        // Hub should have highest betweenness (all paths go through it)
        assert!(hubs[0].betweenness > 0.9);
    }

    #[test]
    fn test_hub_eigenvector() {
        let g = make_star_graph();
        let det = HubDetector::new(2);
        let hubs = det.detect(&g);
        // Hub should have high eigenvector centrality (it's connected to all)
        assert!(hubs[0].eigenvector_centrality > 0.0);
    }

    #[test]
    fn test_hub_empty() {
        let g = DependencyGraph::new();
        let det = HubDetector::default();
        assert!(det.detect(&g).is_empty());
    }

    #[test]
    fn test_hub_no_hubs() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0); // degree 1 each
        let det = HubDetector::new(2);
        assert!(det.detect(&g).is_empty());
    }

    #[test]
    fn test_hub_chain() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0);
        g.add_edge("b", "c", 1.0);
        g.add_edge("c", "d", 1.0);
        let det = HubDetector::new(2);
        let hubs = det.detect(&g);
        // b and c should be hubs (degree 2)
        assert_eq!(hubs.len(), 2);
        let hub_names: Vec<&str> = hubs.iter().map(|h| h.repo.as_str()).collect();
        assert!(hub_names.contains(&"b"));
        assert!(hub_names.contains(&"c"));
    }

    #[test]
    fn test_hub_node_serde() {
        let h = HubNode {
            repo: "core".into(),
            betweenness: 0.75,
            degree: 10,
            eigenvector_centrality: 0.9,
        };
        let json = serde_json::to_string(&h).unwrap();
        let h2: HubNode = serde_json::from_str(&json).unwrap();
        assert_eq!(h, h2);
    }

    #[test]
    fn test_hub_degree_matches_graph() {
        let g = make_star_graph();
        let det = HubDetector::new(0);
        let hubs = det.detect(&g);
        let hub = hubs.iter().find(|h| h.repo == "hub").unwrap();
        assert_eq!(hub.degree, g.degree("hub"));
    }
}
