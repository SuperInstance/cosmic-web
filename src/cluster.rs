use serde::{Deserialize, Serialize};

use crate::euclidean;

/// A friends-of-friends cluster of agents.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Cluster {
    /// Indices of member agents.
    pub members: Vec<usize>,
    /// Geometric centroid.
    pub center: Vec<f64>,
    /// Richness: member count normalised by linking length.
    pub richness: f64,
}

/// Friends-of-friends cluster finder with configurable linking length.
pub struct ClusterFinder {
    /// Maximum distance for linking two agents into the same cluster.
    pub linking_length: f64,
}

impl ClusterFinder {
    pub fn new(linking_length: f64) -> Self {
        Self { linking_length }
    }

    /// Find clusters using the friends-of-friends algorithm.
    pub fn find(&self, positions: &[Vec<f64>]) -> Vec<Cluster> {
        let n = positions.len();
        if n == 0 {
            return vec![];
        }
        let dim = positions[0].len();

        // Union-Find
        let mut parent: Vec<usize> = (0..n).collect();
        let mut rank = vec![0usize; n];

        let find = |id: usize, parent: &mut Vec<usize>| -> usize {
            let mut root = id;
            while parent[root] != root {
                root = parent[root];
            }
            // path compression
            let mut x = id;
            while parent[x] != root {
                let next = parent[x];
                parent[x] = root;
                x = next;
            }
            root
        };

        // Link all pairs within linking_length
        for i in 0..n {
            for j in (i + 1)..n {
                if euclidean(&positions[i], &positions[j]) <= self.linking_length {
                    let ri = find(i, &mut parent);
                    let rj = find(j, &mut parent);
                    if ri != rj {
                        if rank[ri] < rank[rj] {
                            parent[ri] = rj;
                        } else if rank[ri] > rank[rj] {
                            parent[rj] = ri;
                        } else {
                            parent[rj] = ri;
                            rank[ri] += 1;
                        }
                    }
                }
            }
        }

        // Collect members by root
        let mut groups: std::collections::HashMap<usize, Vec<usize>> =
            std::collections::HashMap::new();
        for i in 0..n {
            let root = find(i, &mut parent);
            groups.entry(root).or_default().push(i);
        }

        let mut clusters = Vec::new();
        for (_, members) in groups {
            let count = members.len();
            let mut center = vec![0.0; dim];
            for &idx in &members {
                for (d, v) in center.iter_mut().enumerate() {
                    *v += positions[idx][d];
                }
            }
            for v in center.iter_mut() {
                *v /= count as f64;
            }
            let richness = count as f64 / self.linking_length;
            clusters.push(Cluster {
                members,
                center,
                richness,
            });
        }
        clusters
    }
}
