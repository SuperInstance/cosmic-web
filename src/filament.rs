//! # Filament — Dependency Filaments
//!
//! Filaments are chains of repos connected by imports, like the cosmic web's filaments
//! connecting galaxy clusters. Long filaments represent deep supply chains. Detected via
//! Minimum Spanning Tree (MST) of the dependency graph.

use crate::{DependencyGraph, DependencyEdge};
use serde::{Deserialize, Serialize};

/// A filament: a chain of repos connected by dependencies.
///
/// Like cosmic filaments connecting galaxy clusters. Long filaments = deep supply chains.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Filament {
    /// Repos in the filament chain, ordered by traversal.
    pub repos: Vec<String>,
    /// Total "length" (sum of inverse weights or geometric distance).
    pub length: f64,
    /// Strength: total weight of edges in the filament.
    pub strength: f64,
}

/// Detector for dependency filaments via MST.
/// Filament detector via Minimum Spanning Tree of the dependency graph.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FilamentDetector {
    /// Minimum filament length to report.
    pub min_length: usize,
}

impl Default for FilamentDetector {
    fn default() -> Self {
        Self { min_length: 2 }
    }
}

impl FilamentDetector {
    pub fn new(min_length: usize) -> Self {
        Self { min_length }
    }

    /// Detect filaments by computing MST and extracting chains.
    /// Uses Kruskal's algorithm for MST.
    pub fn detect(&self, graph: &DependencyGraph) -> Vec<Filament> {
        if graph.repos.is_empty() {
            return Vec::new();
        }

        let mst_edges = self.kruskal_mst(graph);
        if mst_edges.is_empty() {
            return Vec::new();
        }

        // Build adjacency from MST edges
        let n = graph.repos.len();
        let idx: std::collections::HashMap<&str, usize> = graph
            .repos
            .iter()
            .enumerate()
            .map(|(i, r)| (r.as_str(), i))
            .collect();

        let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for e in &mst_edges {
            if let (Some(&u), Some(&v)) = (idx.get(e.from.as_str()), idx.get(e.to.as_str())) {
                adj[u].push((v, e.weight));
                adj[v].push((u, e.weight));
            }
        }

        // Find leaf nodes (degree 1 in MST) and trace filaments between them
        let leaves: Vec<usize> = (0..n)
            .filter(|&i| adj[i].len() == 1)
            .collect();

        if leaves.is_empty() {
            // Single node or cycle
            return vec![Filament {
                repos: graph.repos.clone(),
                length: 0.0,
                strength: 0.0,
            }];
        }

        // BFS/DFS from each leaf to find longest paths (filaments)
        let mut filaments = Vec::new();
        let mut visited_pairs: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();

        for &start in &leaves {
            let paths = self.dfs_paths(start, &adj, n);
            for path in paths {
                if path.len() < self.min_length {
                    continue;
                }
                let end = *path.last().unwrap();
                let key = if start < end {
                    (start, end)
                } else {
                    (end, start)
                };
                if visited_pairs.contains(&key) {
                    continue;
                }
                visited_pairs.insert(key);

                let repos: Vec<String> = path.iter().map(|&i| graph.repos[i].clone()).collect();
                let strength: f64 = path
                    .windows(2)
                    .map(|w| {
                        adj[w[0]]
                            .iter()
                            .find(|(j, _)| *j == w[1])
                            .map(|&(_, w)| w)
                            .unwrap_or(1.0)
                    })
                    .sum();
                let length = if strength > 0.0 {
                    path.windows(2)
                        .map(|w| {
                            let w_val = adj[w[0]]
                                .iter()
                                .find(|(j, _)| *j == w[1])
                                .map(|&(_, w)| w)
                                .unwrap_or(1.0);
                            1.0 / w_val.max(0.001)
                        })
                        .sum()
                } else {
                    (path.len() - 1) as f64
                };

                filaments.push(Filament {
                    repos,
                    length,
                    strength,
                });
            }
        }

        filaments.sort_by(|a, b| b.length.partial_cmp(&a.length).unwrap_or(std::cmp::Ordering::Equal));
        filaments
    }

    /// Kruskal's MST algorithm.
    fn kruskal_mst(&self, graph: &DependencyGraph) -> Vec<DependencyEdge> {
        let n = graph.repos.len();
        if n == 0 {
            return Vec::new();
        }

        let mut edges = graph.edges.clone();
        edges.sort_by(|a, b| b.weight.partial_cmp(&a.weight).unwrap_or(std::cmp::Ordering::Equal)); // max weight first = strongest

        let mut parent: Vec<usize> = (0..n).collect();
        let idx: std::collections::HashMap<&str, usize> = graph
            .repos
            .iter()
            .enumerate()
            .map(|(i, r)| (r.as_str(), i))
            .collect();

        let find = |v: usize, parent: &mut Vec<usize>| -> usize {
            let mut root = v;
            while parent[root] != root {
                root = parent[root];
            }
            let mut x = v;
            while parent[x] != root {
                let next = parent[x];
                parent[x] = root;
                x = next;
            }
            root
        };

        let mut mst = Vec::new();
        for e in edges {
            let u = match idx.get(e.from.as_str()) {
                Some(&u) => u,
                None => continue,
            };
            let v = match idx.get(e.to.as_str()) {
                Some(&v) => v,
                None => continue,
            };
            let ru = find(u, &mut parent);
            let rv = find(v, &mut parent);
            if ru != rv {
                parent[ru] = rv;
                mst.push(e);
                if mst.len() == n - 1 {
                    break;
                }
            }
        }
        mst
    }

    /// DFS to find all simple paths from start to leaves.
    fn dfs_paths(
        &self,
        start: usize,
        adj: &[Vec<(usize, f64)>],
        n: usize,
    ) -> Vec<Vec<usize>> {
        let mut result = Vec::new();
        let mut visited = vec![false; n];
        let mut path = vec![start];
        visited[start] = true;
        self.dfs(start, adj, &mut visited, &mut path, &mut result);
        result
    }

    fn dfs(
        &self,
        node: usize,
        adj: &[Vec<(usize, f64)>],
        visited: &mut [bool],
        path: &mut Vec<usize>,
        result: &mut Vec<Vec<usize>>,
    ) {
        let is_leaf = adj[node].iter().all(|&(nb, _)| visited[nb]);
        if is_leaf && path.len() >= self.min_length {
            result.push(path.clone());
        }
        for &(nb, _) in &adj[node] {
            if !visited[nb] {
                visited[nb] = true;
                path.push(nb);
                self.dfs(nb, adj, visited, path, result);
                path.pop();
                visited[nb] = false;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DependencyGraph;

    fn make_chain_graph() -> DependencyGraph {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0);
        g.add_edge("b", "c", 0.8);
        g.add_edge("c", "d", 0.6);
        g.add_edge("d", "e", 0.4);
        g
    }

    #[test]
    fn test_filament_chain() {
        let g = make_chain_graph();
        let det = FilamentDetector::new(2);
        let filaments = det.detect(&g);
        assert!(!filaments.is_empty());
        // The longest filament should go a-e
        let longest = &filaments[0];
        assert!(longest.repos.len() >= 4);
    }

    #[test]
    fn test_filament_empty_graph() {
        let g = DependencyGraph::new();
        let det = FilamentDetector::new(2);
        assert!(det.detect(&g).is_empty());
    }

    #[test]
    fn test_filament_single_node() {
        let mut g = DependencyGraph::new();
        g.add_repo("solo");
        let det = FilamentDetector::new(2);
        let f = det.detect(&g);
        // Single node, no edges → empty or trivial
        assert!(f.is_empty() || f[0].repos.len() == 1);
    }

    #[test]
    fn test_filament_min_length() {
        let g = make_chain_graph();
        let det = FilamentDetector::new(10);
        let f = det.detect(&g);
        // No filament should have >= 10 repos in a 5-node chain
        assert!(f.is_empty() || f.iter().all(|fil| fil.repos.len() < 10));
    }

    #[test]
    fn test_filament_strength() {
        let g = make_chain_graph();
        let det = FilamentDetector::new(2);
        let filaments = det.detect(&g);
        assert!(filaments.iter().all(|f| f.strength > 0.0));
    }

    #[test]
    fn test_filament_length_positive() {
        let g = make_chain_graph();
        let det = FilamentDetector::new(2);
        let filaments = det.detect(&g);
        assert!(filaments.iter().all(|f| f.length > 0.0));
    }

    #[test]
    fn test_filament_serde() {
        let f = Filament {
            repos: vec!["a".into(), "b".into()],
            length: 2.5,
            strength: 1.8,
        };
        let json = serde_json::to_string(&f).unwrap();
        let f2: Filament = serde_json::from_str(&json).unwrap();
        assert_eq!(f, f2);
    }

    #[test]
    fn test_detector_default() {
        let det = FilamentDetector::default();
        assert_eq!(det.min_length, 2);
    }
}
