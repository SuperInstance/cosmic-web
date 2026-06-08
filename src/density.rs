use serde::{Deserialize, Serialize};

use crate::CosmicError;

/// Density field computed via Gaussian KDE on agent positions.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DensityField {
    /// 2-D grid stored as grid[row][col] (flattened from ND).
    pub grid: Vec<Vec<f64>>,
    /// Number of grid cells per side.
    pub resolution: usize,
    /// KDE bandwidth.
    pub bandwidth: f64,
    /// Physical extent per side.
    pub extent: f64,
    /// Dimensionality.
    pub dims: usize,
}

impl DensityField {
    /// Build a density field from agent positions using Gaussian KDE.
    ///
    /// For simplicity, this works on a 2-D slice of the data (first two
    /// dimensions). The `resolution` parameter controls grid cells per side.
    pub fn from_positions(
        positions: &[Vec<f64>],
        resolution: usize,
        bandwidth: f64,
    ) -> Result<Self, CosmicError> {
        if positions.is_empty() {
            return Err(CosmicError::InsufficientAgents(0));
        }
        if bandwidth <= 0.0 {
            return Err(CosmicError::InvalidParameter("bandwidth must be > 0".into()));
        }
        if resolution == 0 {
            return Err(CosmicError::InvalidParameter("resolution must be > 0".into()));
        }

        let dims = 2; // working with 2-D projection
        let positions_2d: Vec<[f64; 2]> = positions
            .iter()
            .map(|p| {
                let x = p.first().copied().unwrap_or(0.0);
                let y = p.get(1).copied().unwrap_or(0.0);
                [x, y]
            })
            .collect();

        // Determine extent with padding
        let mut min = [f64::MAX, f64::MAX];
        let mut max = [f64::MIN, f64::MIN];
        for p in &positions_2d {
            for d in 0..2 {
                if p[d] < min[d] {
                    min[d] = p[d];
                }
                if p[d] > max[d] {
                    max[d] = p[d];
                }
            }
        }
        let pad = bandwidth * 3.0;
        let extent_x = (max[0] - min[0]) + 2.0 * pad;
        let extent_y = (max[1] - min[1]) + 2.0 * pad;
        let extent = extent_x.max(extent_y).max(1.0);

        let dx = extent / resolution as f64;
        let h2 = bandwidth * bandwidth;
        let norm = 1.0 / (2.0 * std::f64::consts::PI * h2);

        let mut grid = vec![vec![0.0; resolution]; resolution];

        for (row, grid_row) in grid.iter_mut().enumerate().take(resolution) {
            for (col, cell) in grid_row.iter_mut().enumerate() {
                let gx = min[0] - pad + (col as f64 + 0.5) * dx;
                let gy = min[1] - pad + (row as f64 + 0.5) * dx;
                let mut density = 0.0;
                for p in &positions_2d {
                    let r2 = (gx - p[0]).powi(2) + (gy - p[1]).powi(2);
                    density += norm * (-r2 / (2.0 * h2)).exp();
                }
                *cell = density;
            }
        }

        Ok(Self {
            grid,
            resolution,
            bandwidth,
            extent,
            dims,
        })
    }

    /// Return the flattened 1-D grid (row-major order).
    pub fn flat(&self) -> Vec<f64> {
        self.grid.iter().flatten().copied().collect()
    }

    /// Total density sum.
    pub fn total(&self) -> f64 {
        self.grid.iter().flat_map(|r| r.iter()).sum()
    }

    /// Maximum density value.
    pub fn max_density(&self) -> f64 {
        self.grid
            .iter()
            .flat_map(|r| r.iter())
            .copied()
            .fold(0.0, f64::max)
    }
}
