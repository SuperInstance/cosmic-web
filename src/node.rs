use serde::{Deserialize, Serialize};

use crate::euclidean;

/// A hub node identified by centrality metrics.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HubNode {
    /// Agent index.
    pub index: usize,
    /// Betweenness centrality: fraction of shortest paths through this node.
    pub betweenness: f64,
    /// Eigenvector centrality score.
    pub eigenvector_score: f64,
}

/// Hub node detector using betweenness and eigenvector centrality.
pub struct HubDetector {
    /// Distance threshold for constructing the adjacency graph.
    pub neighbor_radius: f64,
}

impl HubDetector {
    pub fn new(neighbor_radius: f64) -> Self {
        Self { neighbor_radius }
    }

    /// Compute hub scores for all agents.
    pub fn detect(&self, positions: &[Vec<f64>]) -> Vec<HubNode> {
        let n = positions.len();
        if n == 0 {
            return vec![];
        }

        // Build adjacency
        let adj: Vec<Vec<usize>> = (0..n)
            .map(|i| {
                (0..n)
                    .filter(|&j| j != i && euclidean(&positions[i], &positions[j]) <= self.neighbor_radius)
                    .collect()
            })
            .collect();

        // Betweenness centrality using Brandes' algorithm
        let betweenness = self.brandes(&adj, n);

        // Eigenvector centrality via power iteration
        let eigenvector = self.power_iteration(&adj, n, 100, 1e-6);

        (0..n)
            .map(|i| HubNode {
                index: i,
                betweenness: betweenness[i],
                eigenvector_score: eigenvector[i],
            })
            .collect()
    }

    /// Brandes' algorithm for betweenness centrality.
    fn brandes(&self, adj: &[Vec<usize>], n: usize) -> Vec<f64> {
        let mut cb = vec![0.0; n];
        for s in 0..n {
            let mut stack = vec![];
            let mut pred: Vec<Vec<usize>> = vec![vec![]; n];
            let mut sigma = vec![0.0; n];
            sigma[s] = 1.0;
            let mut dist = vec![-1i64; n];
            dist[s] = 0;
            let mut queue = std::collections::VecDeque::new();
            queue.push_back(s);

            while let Some(v) = queue.pop_front() {
                stack.push(v);
                for &w in &adj[v] {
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
                    delta[v] += (sigma[v] / sigma[w]) * (1.0 + delta[w]);
                }
                if w != s {
                    cb[w] += delta[w];
                }
            }
        }

        // Normalize for undirected graph
        if n > 2 {
            for c in &mut cb {
                *c /= ((n - 1) * (n - 2)) as f64;
            }
        }
        cb
    }

    /// Power iteration for eigenvector centrality.
    fn power_iteration(
        &self,
        adj: &[Vec<usize>],
        n: usize,
        max_iter: usize,
        tol: f64,
    ) -> Vec<f64> {
        let mut x = vec![1.0; n];
        for _ in 0..max_iter {
            let mut x_new = vec![0.0; n];
            for i in 0..n {
                for &j in &adj[i] {
                    x_new[i] += x[j];
                }
            }
            let norm: f64 = x_new.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-12);
            for v in &mut x_new {
                *v /= norm;
            }
            let diff: f64 = x.iter()
                .zip(x_new.iter())
                .map(|(a, b)| (a - b).abs())
                .sum();
            x = x_new;
            if diff < tol {
                break;
            }
        }
        x
    }
}
