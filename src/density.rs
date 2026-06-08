//! # Density — Density Field Estimation
//!
//! Kernel density estimation on the dependency graph positions.
//! Overdense regions → clusters, underdense → voids.
//! Produces a smoothed density map of the ecosystem.

use serde::{Deserialize, Serialize};

/// A 2D density field on a regular grid.
///
/// Overdense regions correspond to clusters, underdense to voids.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct DensityField {
    /// Grid of density values [row][col].
    pub grid: Vec<Vec<f64>>,
    /// Resolution (number of cells per side).
    pub resolution: usize,
    /// Bounds of the field (min, max) in each dimension (assumed square).
    pub bounds: (f64, f64),
}

impl DensityField {
    /// Get density at a specific grid cell.
    pub fn at(&self, i: usize, j: usize) -> f64 {
        self.grid[i][j]
    }

    /// Total density (sum over all cells).
    pub fn total(&self) -> f64 {
        self.grid.iter().flat_map(|row| row.iter()).sum()
    }

    /// Maximum density value.
    pub fn max(&self) -> f64 {
        self.grid
            .iter()
            .flat_map(|row| row.iter())
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max)
    }

    /// Minimum density value.
    pub fn min(&self) -> f64 {
        self.grid
            .iter()
            .flat_map(|row| row.iter())
            .cloned()
            .fold(f64::INFINITY, f64::min)
    }

    /// Mean density.
    pub fn mean(&self) -> f64 {
        let n = self.resolution * self.resolution;
        if n == 0 {
            return 0.0;
        }
        self.total() / n as f64
    }

    /// Contrast: (max - min) / mean.
    pub fn contrast(&self) -> f64 {
        let m = self.mean();
        if m.abs() < 1e-12 {
            return 0.0;
        }
        (self.max() - self.min()) / m
    }

    /// Find overdense cells (above threshold * mean).
    pub fn overdense_cells(&self, threshold: f64) -> Vec<(usize, usize)> {
        let mean = self.mean();
        let cutoff = mean * threshold;
        let mut cells = Vec::new();
        for i in 0..self.resolution {
            for j in 0..self.resolution {
                if self.grid[i][j] > cutoff {
                    cells.push((i, j));
                }
            }
        }
        cells
    }

    /// Find underdense cells (below threshold * mean).
    pub fn underdense_cells(&self, threshold: f64) -> Vec<(usize, usize)> {
        let mean = self.mean();
        let cutoff = mean * threshold;
        let mut cells = Vec::new();
        for i in 0..self.resolution {
            for j in 0..self.resolution {
                if self.grid[i][j] < cutoff {
                    cells.push((i, j));
                }
            }
        }
        cells
    }
}

/// Kernel density estimator.
/// Kernel density estimator using Gaussian kernels on 2D positions.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DensityEstimator {
    /// Grid resolution.
    pub resolution: usize,
    /// Bandwidth (smoothing scale).
    pub bandwidth: f64,
}

impl Default for DensityEstimator {
    fn default() -> Self {
        Self { resolution: 50, bandwidth: 0.3 }
    }
}

impl DensityEstimator {
    pub fn new(resolution: usize, bandwidth: f64) -> Self {
        Self { resolution, bandwidth }
    }

    /// Estimate density field from 2D positions using Gaussian kernel.
    pub fn estimate(&self, positions: &[Vec<f64>]) -> DensityField {
        let n = self.resolution;
        if positions.is_empty() {
            return DensityField {
                grid: vec![vec![0.0; n]; n],
                resolution: n,
                bounds: (0.0, 1.0),
            };
        }

        // Compute bounds from positions
        let x_min = positions
            .iter()
            .map(|p| p[0])
            .fold(f64::INFINITY, f64::min);
        let x_max = positions
            .iter()
            .map(|p| p[0])
            .fold(f64::NEG_INFINITY, f64::max);
        let y_min = positions
            .iter()
            .map(|p| p[1])
            .fold(f64::INFINITY, f64::min);
        let y_max = positions
            .iter()
            .map(|p| p[1])
            .fold(f64::NEG_INFINITY, f64::max);

        let pad = 0.1;
        let lo = x_min.min(y_min) - pad;
        let hi = x_max.max(y_max) + pad;
        let cell_size = (hi - lo) / n as f64;
        let h = self.bandwidth * (hi - lo); // bandwidth as fraction of range
        let h2 = h * h;

        let mut grid = vec![vec![0.0; n]; n];

        // Gaussian KDE
        let kernel_norm = 1.0 / (2.0 * std::f64::consts::PI * h2);
        for p in positions {
            if p.len() < 2 {
                continue;
            }
            let px = p[0];
            let py = p[1];

            // Only compute within a few bandwidths of the point
            let radius_cells = (3.0 * h / cell_size).ceil() as usize;
            let j_center = ((px - lo) / cell_size) as usize;
            let i_center = ((py - lo) / cell_size) as usize;

            let i_lo = i_center.saturating_sub(radius_cells);
            let i_hi = (i_center + radius_cells + 1).min(n);
            let j_lo = j_center.saturating_sub(radius_cells);
            let j_hi = (j_center + radius_cells + 1).min(n);

            for i in i_lo..i_hi {
                for j in j_lo..j_hi {
                    let cx = lo + (j as f64 + 0.5) * cell_size;
                    let cy = lo + (i as f64 + 0.5) * cell_size;
                    let dx = cx - px;
                    let dy = cy - py;
                    let r2 = dx * dx + dy * dy;
                    grid[i][j] += kernel_norm * (-r2 / (2.0 * h2)).exp();
                }
            }
        }

        // Normalize by number of points
        if !positions.is_empty() {
            let inv_n = 1.0 / positions.len() as f64;
            for row in &mut grid {
                for cell in row.iter_mut() {
                    *cell *= inv_n;
                }
            }
        }

        DensityField {
            grid,
            resolution: n,
            bounds: (lo, hi),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_empty_positions() {
        let est = DensityEstimator::new(10, 0.3);
        let field = est.estimate(&[]);
        assert_eq!(field.resolution, 10);
        assert!((field.total()).abs() < 1e-12);
    }

    #[test]
    fn test_single_point() {
        let est = DensityEstimator::new(20, 0.3);
        let field = est.estimate(&[vec![0.5, 0.5]]);
        assert!(field.max() > 0.0);
        assert!((field.min()) >= 0.0);
    }

    #[test]
    fn test_two_points() {
        let est = DensityEstimator::new(20, 0.3);
        let field = est.estimate(&[vec![0.0, 0.0], vec![1.0, 1.0]]);
        assert!(field.max() > 0.0);
        // Should have two peaks
    }

    #[test]
    fn test_density_total() {
        let field = DensityField {
            grid: vec![vec![1.0, 2.0], vec![3.0, 4.0]],
            resolution: 2,
            bounds: (0.0, 1.0),
        };
        assert!((field.total() - 10.0).abs() < 1e-9);
    }

    #[test]
    fn test_density_mean() {
        let field = DensityField {
            grid: vec![vec![1.0, 3.0], vec![5.0, 7.0]],
            resolution: 2,
            bounds: (0.0, 1.0),
        };
        assert!((field.mean() - 4.0).abs() < 1e-9);
    }

    #[test]
    fn test_density_contrast() {
        let field = DensityField {
            grid: vec![vec![0.0, 2.0], vec![2.0, 4.0]],
            resolution: 2,
            bounds: (0.0, 1.0),
        };
        let c = field.contrast();
        assert!(c > 0.0);
    }

    #[test]
    fn test_overdense_cells() {
        let field = DensityField {
            grid: vec![vec![0.1, 0.1], vec![0.1, 10.0]],
            resolution: 2,
            bounds: (0.0, 1.0),
        };
        let cells = field.overdense_cells(2.0);
        assert!(cells.contains(&(1, 1)));
    }

    #[test]
    fn test_underdense_cells() {
        let field = DensityField {
            grid: vec![vec![0.01, 5.0], vec![5.0, 5.0]],
            resolution: 2,
            bounds: (0.0, 1.0),
        };
        let cells = field.underdense_cells(0.5);
        assert!(cells.contains(&(0, 0)));
    }

    #[test]
    fn test_density_field_serde() {
        let field = DensityField {
            grid: vec![vec![1.0, 2.0], vec![3.0, 4.0]],
            resolution: 2,
            bounds: (0.0, 1.0),
        };
        let json = serde_json::to_string(&field).unwrap();
        let f2: DensityField = serde_json::from_str(&json).unwrap();
        assert_eq!(field, f2);
    }

    #[test]
    fn test_estimator_default() {
        let est = DensityEstimator::default();
        assert_eq!(est.resolution, 50);
        assert!((est.bandwidth - 0.3).abs() < 1e-9);
    }
}
