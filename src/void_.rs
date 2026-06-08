use serde::{Deserialize, Serialize};

use crate::CosmicError;

/// A cosmic void: underdense region.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CosmicVoid {
    /// Center of the void.
    pub center: Vec<f64>,
    /// Effective radius.
    pub radius: f64,
    /// Number of agents enclosed within the void.
    pub enclosed_agents: usize,
}

/// Void finder using watershed segmentation on a density grid.
pub struct VoidFinder {
    /// Grid resolution per side.
    pub resolution: usize,
    /// Density threshold below which a cell is considered empty.
    pub density_threshold: f64,
}

impl VoidFinder {
    pub fn new(resolution: usize, density_threshold: f64) -> Self {
        Self {
            resolution,
            density_threshold,
        }
    }

    /// Find voids in agent positions using watershed on a 2-D density grid.
    pub fn find(&self, positions: &[Vec<f64>]) -> Result<Vec<CosmicVoid>, CosmicError> {
        if positions.is_empty() {
            return Err(CosmicError::InsufficientAgents(0));
        }
        if self.resolution == 0 {
            return Err(CosmicError::InvalidParameter("resolution must be > 0".into()));
        }

        let res = self.resolution;
        // Work with 2D projection
        let pos2d: Vec<[f64; 2]> = positions
            .iter()
            .map(|p| {
                let x = p.first().copied().unwrap_or(0.0);
                let y = p.get(1).copied().unwrap_or(0.0);
                [x, y]
            })
            .collect();

        // Determine bounds
        let mut min = [f64::MAX, f64::MAX];
        let mut max = [f64::MIN, f64::MIN];
        for p in &pos2d {
            for d in 0..2 {
                min[d] = min[d].min(p[d]);
                max[d] = max[d].max(p[d]);
            }
        }
        let pad = 1.0;
        for d in 0..2 {
            min[d] -= pad;
            max[d] += pad;
        }
        let dx = [(max[0] - min[0]) / res as f64, (max[1] - min[1]) / res as f64];

        // Build density grid (count agents per cell)
        let mut density = vec![0usize; res * res];
        for p in &pos2d {
            let ci = (((p[0] - min[0]) / dx[0]) as usize).min(res - 1);
            let ri = (((p[1] - min[1]) / dx[1]) as usize).min(res - 1);
            density[ri * res + ci] += 1;
        }

        // Mark empty cells
        let empty: Vec<bool> = density.iter().map(|&d| d == 0).collect();

        // Watershed: label connected components of empty cells (4-connected)
        let mut labels = vec![0u32; res * res];
        let mut next_label = 1u32;
        for i in 0..empty.len() {
            if empty[i] && labels[i] == 0 {
                // BFS flood fill
                let label = next_label;
                next_label += 1;
                let mut queue = std::collections::VecDeque::new();
                queue.push_back(i);
                labels[i] = label;
                while let Some(idx) = queue.pop_front() {
                    let r = idx / res;
                    let c = idx % res;
                    let neighbors: [(isize, isize); 4] = [(-1, 0), (1, 0), (0, -1), (0, 1)];
                    for (dr, dc) in neighbors {
                        let nr = r as isize + dr;
                        let nc = c as isize + dc;
                        if nr >= 0 && nr < res as isize && nc >= 0 && nc < res as isize {
                            let ni = (nr as usize) * res + (nc as usize);
                            if empty[ni] && labels[ni] == 0 {
                                labels[ni] = label;
                                queue.push_back(ni);
                            }
                        }
                    }
                }
            }
        }

        // Aggregate voids
        let mut void_cells: std::collections::HashMap<u32, Vec<usize>> =
            std::collections::HashMap::new();
        for (i, &label) in labels.iter().enumerate() {
            if label > 0 {
                void_cells.entry(label).or_default().push(i);
            }
        }

        let mut voids = Vec::new();
        for cells in void_cells.values() {
            let count = cells.len();
            // Center in grid coords
            let mut cx = 0.0f64;
            let mut cy = 0.0f64;
            for &idx in cells {
                let r = idx / res;
                let c = idx % res;
                cx += min[0] + (c as f64 + 0.5) * dx[0];
                cy += min[1] + (r as f64 + 0.5) * dx[1];
            }
            cx /= count as f64;
            cy /= count as f64;

            // Count enclosed agents (agents in void cells)
            let mut enclosed = 0usize;
            for &idx in cells {
                enclosed += density[idx];
            }

            // Effective radius from area
            let area = count as f64 * dx[0] * dx[1];
            let radius = (area / std::f64::consts::PI).sqrt();

            voids.push(CosmicVoid {
                center: vec![cx, cy],
                radius,
                enclosed_agents: enclosed,
            });
        }

        // Sort by radius descending
        voids.sort_by(|a, b| b.radius.partial_cmp(&a.radius).unwrap_or(std::cmp::Ordering::Equal));

        Ok(voids)
    }
}
