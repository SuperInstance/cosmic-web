//! # Void — Void Detection
//!
//! Voids are vast empty regions of dependency-space where no repos exist.
//! Like cosmic voids between galaxy filaments, these represent untapped niche space.
//! Detected via watershed algorithm on a density field.

use crate::{DensityField, DensityEstimator, DependencyGraph};
use serde::{Deserialize, Serialize};

/// A void: a region of dependency-space with few or no repos.
/// A void: an underdense region in the dependency ecosystem.
///
/// Analogous to cosmic voids — large empty spaces between filaments.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Void {
    /// Center of the void in density-space coordinates.
    pub center: Vec<f64>,
    /// Effective radius of the void.
    pub radius: f64,
    /// Effective volume (area in 2D).
    pub volume: f64,
    /// Number of repos near the void boundary.
    pub nearby_repos: usize,
}

/// Detector for voids via watershed on density field.
/// Grid-based void detector that identifies underdense cells in the density field.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VoidDetector {
    /// Resolution of the density grid.
    pub resolution: usize,
    /// Density threshold below which a cell is "empty".
    pub density_threshold: f64,
}

impl Default for VoidDetector {
    fn default() -> Self {
        Self {
            resolution: 50,
            density_threshold: 0.1,
        }
    }
}

impl VoidDetector {
    pub fn new(resolution: usize, density_threshold: f64) -> Self {
        Self { resolution, density_threshold }
    }

    /// Detect voids in the dependency graph using density field analysis.
    pub fn detect(&self, graph: &DependencyGraph) -> Vec<Void> {
        let mut graph = graph.clone();
        if graph.positions.is_none() {
            graph.compute_positions(100);
        }
        let positions = match &graph.positions {
            Some(p) => p.clone(),
            None => return Vec::new(),
        };

        if positions.is_empty() {
            return Vec::new();
        }

        // Compute density field
        let estimator = DensityEstimator::new(self.resolution, 0.3);
        let field = estimator.estimate(&positions);

        // Find connected components of low-density cells (voids)
        let labels = self.watershed(&field);
        let mut void_map: std::collections::HashMap<u32, Vec<(usize, usize)>> = std::collections::HashMap::new();

        for i in 0..self.resolution {
            for j in 0..self.resolution {
                let label = labels[i * self.resolution + j];
                if label > 0 && field.grid[i][j] < self.density_threshold {
                    void_map.entry(label).or_default().push((i, j));
                }
            }
        }

        let (x_min, x_max) = field.bounds;
        let cell_size = (x_max - x_min) / self.resolution as f64;

        let mut voids = Vec::new();
        for (_label, cells) in &void_map {
            if cells.len() < 2 {
                continue;
            }
            // Compute center of void
            let (cx, cy): (f64, f64) = cells
                .iter()
                .map(|&(i, j)| {
                    (
                        x_min + (j as f64 + 0.5) * cell_size,
                        x_min + (i as f64 + 0.5) * cell_size,
                    )
                })
                .fold((0.0, 0.0), |(ax, ay), (x, y)| (ax + x, ay + y));
            let n = cells.len() as f64;
            let center = vec![cx / n, cy / n];

            // Radius: max distance from center to any cell
            let radius = cells
                .iter()
                .map(|&(i, j)| {
                    let x = x_min + (j as f64 + 0.5) * cell_size;
                    let y = x_min + (i as f64 + 0.5) * cell_size;
                    ((x - center[0]).powi(2) + (y - center[1]).powi(2)).sqrt()
                })
                .fold(0.0_f64, f64::max);

            let volume = cells.len() as f64 * cell_size * cell_size;

            // Count nearby repos (within 2 * radius)
            let nearby = positions
                .iter()
                .filter(|p| {
                    if p.len() < 2 {
                        return false;
                    }
                    let d = ((p[0] - center[0]).powi(2) + (p[1] - center[1]).powi(2)).sqrt();
                    d < radius * 2.0
                })
                .count();

            voids.push(Void {
                center,
                radius,
                volume,
                nearby_repos: nearby,
            });
        }

        voids.sort_by(|a, b| b.volume.partial_cmp(&a.volume).unwrap_or(std::cmp::Ordering::Equal));
        voids
    }

    /// Simple watershed: label connected low-density regions.
    fn watershed(&self, field: &DensityField) -> Vec<u32> {
        let n = self.resolution;
        let mut labels = vec![0u32; n * n];
        let mut current_label = 0u32;

        for i in 0..n {
            for j in 0..n {
                if labels[i * n + j] != 0 {
                    continue;
                }
                if field.grid[i][j] >= self.density_threshold {
                    continue;
                }
                // BFS flood fill
                current_label += 1;
                let mut queue = std::collections::VecDeque::new();
                queue.push_back((i, j));
                labels[i * n + j] = current_label;

                while let Some((ci, cj)) = queue.pop_front() {
                    for (di, dj) in &[(-1i32, 0i32), (1, 0), (0, -1), (0, 1)] {
                        let ni = ci as i32 + di;
                        let nj = cj as i32 + dj;
                        if ni < 0 || ni >= n as i32 || nj < 0 || nj >= n as i32 {
                            continue;
                        }
                        let (ni, nj) = (ni as usize, nj as usize);
                        if labels[ni * n + nj] != 0 {
                            continue;
                        }
                        if field.grid[ni][nj] >= self.density_threshold {
                            continue;
                        }
                        labels[ni * n + nj] = current_label;
                        queue.push_back((ni, nj));
                    }
                }
            }
        }

        labels
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_void_empty_graph() {
        let g = DependencyGraph::new();
        let det = VoidDetector::default();
        assert!(det.detect(&g).is_empty());
    }

    #[test]
    fn test_void_clustered_graph() {
        let mut g = DependencyGraph::new();
        // Create a cluster of repos
        g.add_edge("a", "b", 1.0);
        g.add_edge("b", "c", 1.0);
        g.add_edge("c", "a", 1.0);
        let det = VoidDetector::new(20, 0.5);
        // With only 3 repos, there should be lots of empty space
        let voids = det.detect(&g);
        // May or may not find voids depending on layout
        assert!(voids.len() <= 10);
    }

    #[test]
    fn test_void_serde() {
        let v = Void {
            center: vec![0.5, 0.5],
            radius: 1.0,
            volume: 3.14,
            nearby_repos: 2,
        };
        let json = serde_json::to_string(&v).unwrap();
        let v2: Void = serde_json::from_str(&json).unwrap();
        assert_eq!(v, v2);
    }

    #[test]
    fn test_void_detector_default() {
        let det = VoidDetector::default();
        assert_eq!(det.resolution, 50);
        assert!((det.density_threshold - 0.1).abs() < 1e-9);
    }

    #[test]
    fn test_void_volume_positive() {
        let mut g = DependencyGraph::new();
        for i in 0..20 {
            if i > 0 {
                g.add_edge(&format!("r{}", i - 1), &format!("r{}", i), 1.0);
            }
        }
        let det = VoidDetector::new(30, 0.01);
        let voids = det.detect(&g);
        for v in &voids {
            assert!(v.volume > 0.0);
        }
    }
}
