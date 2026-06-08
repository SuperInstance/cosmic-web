use serde::{Deserialize, Serialize};

use crate::{CosmicError, DensityField, euclidean};

/// Large-scale structure statistics.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LSSStatistics {
    /// Two-point correlation function ξ(r): pairs of (r, xi).
    pub xi_r: Vec<(f64, f64)>,
    /// Power spectrum P(k): pairs of (k, power).
    pub p_k: Vec<(f64, f64)>,
    /// Fractal dimension estimated via box-counting.
    pub fractal_dim: f64,
}

impl LSSStatistics {
    /// Compute LSS statistics from agent positions.
    pub fn from_positions(
        positions: &[Vec<f64>],
        n_bins: usize,
        density_resolution: usize,
        density_bandwidth: f64,
    ) -> Result<Self, CosmicError> {
        let n = positions.len();
        if n < 2 {
            return Err(CosmicError::InsufficientAgents(n));
        }
        if n_bins == 0 {
            return Err(CosmicError::InvalidParameter("n_bins must be > 0".into()));
        }

        let xi_r = compute_xi_r(positions, n_bins);
        let density = DensityField::from_positions(positions, density_resolution, density_bandwidth)?;
        let p_k = compute_power_spectrum(&density);
        let fractal_dim = compute_fractal_dimension(positions);

        Ok(Self {
            xi_r,
            p_k,
            fractal_dim,
        })
    }
}

/// Two-point correlation function: ξ(r) = DD(r)/RR(r) - 1.
fn compute_xi_r(positions: &[Vec<f64>], n_bins: usize) -> Vec<(f64, f64)> {
    let n = positions.len();
    // Compute all pairwise distances
    let mut distances = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            distances.push(euclidean(&positions[i], &positions[j]));
        }
    }

    if distances.is_empty() {
        return vec![];
    }

    let max_dist = distances.iter().copied().fold(0.0f64, f64::max);
    let min_dist = distances.iter().copied().fold(f64::MAX, f64::min);

    if max_dist <= min_dist {
        // All agents at same location or only one pair
        let r = max_dist / 2.0;
        return vec![(r, 0.0)];
    }

    let dr = (max_dist - min_dist) / n_bins as f64;
    let total_pairs = distances.len() as f64;

    let mut dd = vec![0usize; n_bins];
    for &d in &distances {
        let bin = (((d - min_dist) / dr) as usize).min(n_bins - 1);
        dd[bin] += 1;
    }

    // Random distribution: uniform in [min_dist, max_dist]
    let mut result = Vec::with_capacity(n_bins);
    for (i, &dd_val) in dd.iter().enumerate() {
        let r = min_dist + (i as f64 + 0.5) * dr;
        let rr_expected = total_pairs / n_bins as f64;
        let xi = if rr_expected > 0.0 {
            dd_val as f64 / rr_expected - 1.0
        } else {
            0.0
        };
        result.push((r, xi));
    }
    result
}

/// Power spectrum via FFT of density field (radial averaging).
fn compute_power_spectrum(density: &DensityField) -> Vec<(f64, f64)> {
    let res = density.resolution;
    let flat = density.flat();
    let mean = flat.iter().sum::<f64>() / flat.len().max(1) as f64;

    // Subtract mean (overdensity)
    let re: Vec<f64> = flat.iter().map(|v| v - mean).collect();
    let im = vec![0.0; re.len()];

    // Simple DFT for the 2D field (O(N^2) but correct)
    // For practical sizes this is fine; for large grids use a real FFT library.
    let n = res * res;
    let n_k = res / 2;
    let mut power = vec![0.0f64; n_k];
    let mut counts = vec![0usize; n_k];

    // Compute power for each kx, ky
    for ky in 0..res {
        for kx in 0..res {
            // wrap to centered frequencies
            let kx_c = if kx > res / 2 { kx as isize - res as isize } else { kx as isize };
            let ky_c = if ky > res / 2 { ky as isize - res as isize } else { ky as isize };
            let k_mag = ((kx_c * kx_c + ky_c * ky_c) as f64).sqrt();
            let bin = (k_mag as usize).min(n_k.saturating_sub(1));

            // DFT at (kx, ky)
            let mut sum_re = 0.0;
            let mut sum_im = 0.0;
            for y in 0..res {
                for x in 0..res {
                    let angle = 2.0 * std::f64::consts::PI
                        * ((kx_c as f64 * x as f64) + (ky_c as f64 * y as f64))
                        / res as f64;
                    let idx = y * res + x;
                    sum_re += re[idx] * angle.cos() + im[idx] * angle.sin();
                    sum_im += -re[idx] * angle.sin() + im[idx] * angle.cos();
                }
            }
            let p = (sum_re * sum_re + sum_im * sum_im) / (n * n) as f64;
            power[bin] += p;
            counts[bin] += 1;
        }
    }

    let mut result = Vec::new();
    for (i, (&p, &c)) in power.iter().zip(counts.iter()).enumerate() {
        if c > 0 && i > 0 {
            let k = i as f64 * 2.0 * std::f64::consts::PI / density.extent;
            result.push((k, p / c as f64));
        }
    }
    result
}

/// Fractal dimension via box-counting.
fn compute_fractal_dimension(positions: &[Vec<f64>]) -> f64 {
    if positions.len() < 2 {
        return 0.0;
    }

    let dims = positions[0].len();
    let mut min = vec![f64::MAX; dims];
    let mut max = vec![f64::MIN; dims];
    for p in positions {
        for (d, v) in p.iter().enumerate() {
            if d < dims {
                min[d] = min[d].min(*v);
                max[d] = max[d].max(*v);
            }
        }
    }
    let extent: f64 = min
        .iter()
        .zip(max.iter())
        .map(|(a, b)| b - a)
        .fold(0.0f64, f64::max)
        .max(1e-10);

    // Box-counting at multiple scales
    let scales = [0.5, 0.25, 0.125, 0.0625];
    let mut counts = Vec::new();

    for &s in &scales {
        let box_size = extent * s;
        if box_size < 1e-12 {
            continue;
        }
        let mut occupied = std::collections::HashSet::new();
        for p in positions {
            let mut key = Vec::with_capacity(dims);
            for v in p.iter().take(dims.min(p.len())) {
                key.push((*v / box_size).floor() as i64);
            }
            occupied.insert(key);
        }
        counts.push((s, occupied.len() as f64));
    }

    if counts.len() < 2 {
        return 1.0;
    }

    // Linear regression: log(N) = -D * log(s) + const
    let n_pts = counts.len() as f64;
    let sx: f64 = counts.iter().map(|(s, _)| s.ln()).sum();
    let sy: f64 = counts.iter().map(|(_, n)| n.ln()).sum();
    let sxx: f64 = counts.iter().map(|(s, _)| s.ln().powi(2)).sum();
    let sxy: f64 = counts
        .iter()
        .map(|(s, n)| s.ln() * n.ln())
        .sum();

    let denom = n_pts * sxx - sx * sx;
    if denom.abs() < 1e-15 {
        return 1.0;
    }
    let slope = (n_pts * sxy - sx * sy) / denom;
    // D = -slope (since N ~ (1/s)^D)
    slope.abs().min(dims as f64 * 2.0)
}
