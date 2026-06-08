use serde::{Deserialize, Serialize};

use crate::{CosmicError, euclidean};

/// A filament extracted from the MST backbone.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Filament {
    /// Ordered agent indices along the filament path.
    pub path: Vec<usize>,
    /// Thickness (number of nearby agents).
    pub thickness: f64,
    /// Density contrast along the filament.
    pub density_contrast: f64,
}

/// Minimum spanning tree-based filament extractor.
pub struct FilamentExtractor {
    /// Minimum branch length (in distance units) to keep as a filament.
    pub min_branch_length: f64,
}

/// Internal edge for MST construction.
#[derive(Clone)]
struct Edge {
    u: usize,
    v: usize,
    w: f64,
}

impl FilamentExtractor {
    pub fn new(min_branch_length: f64) -> Self {
        Self {
            min_branch_length,
        }
    }

    /// Build MST via Kruskal's algorithm and extract pruned filaments.
    pub fn extract(&self, positions: &[Vec<f64>]) -> Result<Vec<Filament>, CosmicError> {
        let n = positions.len();
        if n < 2 {
            return Err(CosmicError::InsufficientAgents(n));
        }

        // Build all edges
        let mut edges: Vec<Edge> = Vec::new();
        for i in 0..n {
            for j in (i + 1)..n {
                edges.push(Edge {
                    u: i,
                    v: j,
                    w: euclidean(&positions[i], &positions[j]),
                });
            }
        }
        edges.sort_by(|a, b| a.w.partial_cmp(&b.w).unwrap_or(std::cmp::Ordering::Equal));

        // Kruskal's
        let mut parent: Vec<usize> = (0..n).collect();
        let find = |id: usize, p: &mut Vec<usize>| -> usize {
            let mut r = id;
            while p[r] != r {
                r = p[r];
            }
            let mut x = id;
            while p[x] != r {
                let nx = p[x];
                p[x] = r;
                x = nx;
            }
            r
        };

        // Adjacency list for MST
        let mut adj: Vec<Vec<(usize, f64)>> = vec![vec![]; n];
        for e in &edges {
            let ru = find(e.u, &mut parent);
            let rv = find(e.v, &mut parent);
            if ru != rv {
                parent[ru] = rv;
                adj[e.u].push((e.v, e.w));
                adj[e.v].push((e.u, e.w));
            }
        }

        // Find leaf nodes (degree 1)
        let leaves: Vec<usize> = (0..n)
            .filter(|&i| adj[i].len() <= 1)
            .collect();

        // Extract paths between all pairs of leaves (backbone filaments)
        let mut filaments = Vec::new();
        for i in 0..leaves.len() {
            for j in (i + 1)..leaves.len() {
                let path = self.bfs_path(leaves[i], leaves[j], &adj, n);
                if path.is_empty() {
                    continue;
                }
                let length: f64 = path
                    .windows(2)
                    .map(|w| euclidean(&positions[w[0]], &positions[w[1]]))
                    .sum();
                if length >= self.min_branch_length {
                    let thickness = path.len() as f64;
                    // density contrast = mean density along path / mean over all pairs
                    let mean_dist: f64 = path
                        .windows(2)
                        .map(|w| euclidean(&positions[w[0]], &positions[w[1]]))
                        .sum::<f64>()
                        / (path.len().saturating_sub(1).max(1) as f64);
                    let global_mean: f64 = if n > 1 {
                        edges.iter().map(|e| e.w).sum::<f64>() / edges.len().max(1) as f64
                    } else {
                        1.0
                    };
                    let density_contrast = if global_mean > 0.0 {
                        1.0 / (mean_dist / global_mean)
                    } else {
                        1.0
                    };

                    filaments.push(Filament {
                        path,
                        thickness,
                        density_contrast,
                    });
                }
            }
        }

        // If no filaments found from leaves, just return single-edge filaments
        if filaments.is_empty() {
            for e in &edges[..n.saturating_sub(1).min(edges.len())] {
                filaments.push(Filament {
                    path: vec![e.u, e.v],
                    thickness: 2.0,
                    density_contrast: 1.0,
                });
            }
        }

        Ok(filaments)
    }

    fn bfs_path(
        &self,
        start: usize,
        end: usize,
        adj: &[Vec<(usize, f64)>],
        n: usize,
    ) -> Vec<usize> {
        let mut visited = vec![false; n];
        let mut prev = vec![None; n];
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(start);
        visited[start] = true;
        while let Some(node) = queue.pop_front() {
            if node == end {
                break;
            }
            for &(neighbor, _) in &adj[node] {
                if !visited[neighbor] {
                    visited[neighbor] = true;
                    prev[neighbor] = Some(node);
                    queue.push_back(neighbor);
                }
            }
        }
        if !visited[end] {
            return vec![];
        }
        let mut path = vec![];
        let mut cur = end;
        loop {
            path.push(cur);
            if cur == start {
                break;
            }
            cur = prev[cur].unwrap();
        }
        path.reverse();
        path
    }
}
