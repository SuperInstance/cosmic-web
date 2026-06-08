//! # Large-Scale Structure Statistics
//!
//! Cosmological statistics applied to the dependency ecosystem:
//! two-point correlation function, power spectrum, correlation length.
//! Compare to actual cosmological scaling relations.

use crate::{DependencyGraph, FilamentDetector, VoidDetector, ClusterDetector, distance, DistanceMetric};
use serde::{Deserialize, Serialize};

/// Large-scale structure statistics.
/// Large-scale structure statistics: correlation length, power spectrum, counts of features.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct LSSStats {
    /// Correlation length (scale at which ξ(r) = 1).
    pub correlation_length: f64,
    /// Power spectrum: amplitude at different spatial frequencies.
    pub power_spectrum: Vec<f64>,
    /// Number of clusters detected.
    pub n_clusters: usize,
    /// Number of voids detected.
    pub n_voids: usize,
    /// Number of filaments detected.
    pub n_filaments: usize,
}

/// Analyzer for large-scale structure statistics.
/// Analyzer for cosmological large-scale structure statistics applied to dependency graphs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LSSAnalyzer {
    /// Number of bins for correlation function.
    pub n_bins: usize,
    /// Resolution for density field in void detection.
    pub resolution: usize,
}

impl Default for LSSAnalyzer {
    fn default() -> Self {
        Self { n_bins: 20, resolution: 30 }
    }
}

impl LSSAnalyzer {
    pub fn new(n_bins: usize) -> Self {
        Self { n_bins, resolution: 30 }
    }

    /// Compute full LSS statistics for the dependency graph.
    pub fn analyze(&self, graph: &DependencyGraph) -> LSSStats {
        let filaments = FilamentDetector::default().detect(graph);
        let clusters = ClusterDetector::default().detect(graph);
        let voids = VoidDetector::new(self.resolution, 0.1).detect(graph);

        let mut graph = graph.clone();
        if graph.positions.is_none() {
            graph.compute_positions(100);
        }
        let positions = graph.positions.unwrap_or_default();

        let (correlation_length, power_spectrum) = if positions.len() >= 2 {
            let cf = self.correlation_function(&positions);
            let cl = self.estimate_correlation_length(&cf);
            let ps = self.power_spectrum(&positions);
            (cl, ps)
        } else {
            (0.0, Vec::new())
        };

        LSSStats {
            correlation_length,
            power_spectrum,
            n_clusters: clusters.len(),
            n_voids: voids.len(),
            n_filaments: filaments.len(),
        }
    }

    /// Compute two-point correlation function ξ(r).
    /// Returns (bin_centers, xi_values).
    pub fn correlation_function(&self, positions: &[Vec<f64>]) -> Vec<(f64, f64)> {
        let n = positions.len();
        if n < 2 {
            return Vec::new();
        }

        // Compute all pairwise distances
        let mut distances = Vec::new();
        for i in 0..n {
            for j in (i + 1)..n {
                distances.push(distance(&positions[i], &positions[j], DistanceMetric::Euclidean));
            }
        }

        if distances.is_empty() {
            return Vec::new();
        }

        let max_dist = distances.iter().cloned().fold(0.0_f64, f64::max);
        let min_dist = distances.iter().cloned().fold(f64::MAX, f64::min);
        let range = (max_dist - min_dist).max(1e-12);
        let bin_width = range / self.n_bins as f64;

        // Count pairs in each bin
        let mut dd = vec![0usize; self.n_bins];
        for &d in &distances {
            let bin = ((d - min_dist) / bin_width).floor() as usize;
            let bin = bin.min(self.n_bins - 1);
            dd[bin] += 1;
        }

        // Expected for uniform random distribution
        let _total_pairs = n * (n - 1) / 2;
        let mut result = Vec::new();

        // Estimate total area from positions
        let x_min = positions.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min);
        let x_max = positions.iter().map(|p| p[0]).fold(f64::NEG_INFINITY, f64::max);
        let y_min = positions.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min);
        let y_max = positions.iter().map(|p| p[1]).fold(f64::NEG_INFINITY, f64::max);
        let area = (x_max - x_min) * (y_max - y_min).max(1e-12);
        let density = n as f64 / area;

        for i in 0..self.n_bins {
            let r = min_dist + (i as f64 + 0.5) * bin_width;
            let r_inner = min_dist + i as f64 * bin_width;
            let r_outer = r_inner + bin_width;
            // Expected pairs in annulus
            let annulus_area = std::f64::consts::PI * (r_outer * r_outer - r_inner * r_inner);
            let expected = density * n as f64 * annulus_area / 2.0;
            let xi = if expected > 0.0 {
                dd[i] as f64 / expected - 1.0
            } else {
                0.0
            };
            result.push((r, xi));
        }

        result
    }

    /// Estimate correlation length from ξ(r).
    /// The correlation length is where ξ(r) drops to 1.
    fn estimate_correlation_length(&self, cf: &[(f64, f64)]) -> f64 {
        // Find where ξ crosses 1.0
        for i in 1..cf.len() {
            if cf[i - 1].1 >= 1.0 && cf[i].1 < 1.0 {
                // Linear interpolation
                let frac = (cf[i - 1].1 - 1.0) / (cf[i - 1].1 - cf[i].1);
                return cf[i - 1].0 + frac * (cf[i].0 - cf[i - 1].0);
            }
        }
        // If never crosses, use max distance where ξ > 0
        for &(r, xi) in cf.iter().rev() {
            if xi > 0.0 {
                return r;
            }
        }
        0.0
    }

    /// Compute a simple power spectrum (amplitude vs spatial frequency).
    /// Uses the density field approach.
    fn power_spectrum(&self, positions: &[Vec<f64>]) -> Vec<f64> {
        if positions.len() < 2 {
            return Vec::new();
        }

        let n = self.resolution;
        let est = crate::DensityEstimator::new(n, 0.2);
        let field = est.estimate(positions);

        // Simple 1D power spectrum: for each frequency k, compute amplitude
        let mut spectrum = Vec::new();
        let n_freq = n / 2;

        for k in 1..=n_freq {
            let _wavelength = 2.0 * n as f64 / k as f64;
            let mut real_part = 0.0;
            let mut imag_part = 0.0;

            for i in 0..n {
                let phase_i = 2.0 * std::f64::consts::PI * k as f64 * i as f64 / n as f64;
                for j in 0..n {
                    let phase_j = 2.0 * std::f64::consts::PI * k as f64 * j as f64 / n as f64;
                    let phase = phase_i + phase_j;
                    real_part += field.grid[i][j] * phase.cos();
                    imag_part += field.grid[i][j] * phase.sin();
                }
            }

            let power = (real_part * real_part + imag_part * imag_part) / (n * n) as f64;
            spectrum.push(power);
        }

        spectrum
    }

    /// Compare the ecosystem's scaling to the cosmological correlation function.
    /// Real universe: ξ(r) ∝ (r/r₀)^(-γ) where γ ≈ 1.8, r₀ ≈ 5 h⁻¹ Mpc.
    /// Returns (gamma, r0) fit.
    pub fn fit_scaling_relation(&self, cf: &[(f64, f64)]) -> (f64, f64) {
        if cf.len() < 3 {
            return (0.0, 0.0);
        }

        // Take log of positive values
        let log_data: Vec<(f64, f64)> = cf
            .iter()
            .filter(|(_, xi)| *xi > 0.0)
            .map(|(r, xi)| (r.ln(), xi.ln()))
            .collect();

        if log_data.len() < 2 {
            return (0.0, 0.0);
        }

        // Linear regression on log-log
        let n = log_data.len() as f64;
        let sum_x: f64 = log_data.iter().map(|(x, _)| *x).sum();
        let sum_y: f64 = log_data.iter().map(|(_, y)| *y).sum();
        let sum_xy: f64 = log_data.iter().map(|(x, y)| x * y).sum();
        let sum_x2: f64 = log_data.iter().map(|(x, _)| x * x).sum();

        let denom = n * sum_x2 - sum_x * sum_x;
        if denom.abs() < 1e-12 {
            return (0.0, 0.0);
        }

        let slope = (n * sum_xy - sum_x * sum_y) / denom; // -gamma
        let intercept = (sum_y - slope * sum_x) / n; // ln(A)

        let gamma = -slope;
        let r0 = intercept.exp(); // A = (r0)^gamma

        (gamma, r0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DependencyGraph;

    #[test]
    fn test_analyze_empty() {
        let g = DependencyGraph::new();
        let analyzer = LSSAnalyzer::default();
        let stats = analyzer.analyze(&g);
        assert_eq!(stats.n_clusters, 0);
        assert_eq!(stats.n_voids, 0);
        assert_eq!(stats.n_filaments, 0);
    }

    #[test]
    fn test_analyze_simple() {
        let mut g = DependencyGraph::new();
        g.add_edge("a", "b", 1.0);
        g.add_edge("b", "c", 1.0);
        g.add_edge("c", "d", 1.0);
        let analyzer = LSSAnalyzer::default();
        let stats = analyzer.analyze(&g);
        assert!(stats.power_spectrum.len() > 0);
    }

    #[test]
    fn test_correlation_function() {
        let positions: Vec<Vec<f64>> = (0..10)
            .map(|i| vec![i as f64 * 0.1, i as f64 * 0.1])
            .collect();
        let analyzer = LSSAnalyzer::new(10);
        let cf = analyzer.correlation_function(&positions);
        assert_eq!(cf.len(), 10);
        // At small scales, ξ should be high (points clustered along line)
    }

    #[test]
    fn test_correlation_function_too_few() {
        let analyzer = LSSAnalyzer::default();
        let cf = analyzer.correlation_function(&[vec![0.0, 0.0]]);
        assert!(cf.is_empty());
    }

    #[test]
    fn test_power_spectrum_values() {
        let mut g = DependencyGraph::new();
        for i in 0..15 {
            if i > 0 {
                g.add_edge(&format!("r{}", i - 1), &format!("r{}", i), 1.0);
            }
        }
        let analyzer = LSSAnalyzer::new(15);
        let stats = analyzer.analyze(&g);
        // Power spectrum should have entries
        assert!(!stats.power_spectrum.is_empty());
    }

    #[test]
    fn test_lss_stats_serde() {
        let stats = LSSStats {
            correlation_length: 2.5,
            power_spectrum: vec![1.0, 0.5, 0.25],
            n_clusters: 3,
            n_voids: 2,
            n_filaments: 5,
        };
        let json = serde_json::to_string(&stats).unwrap();
        let s2: LSSStats = serde_json::from_str(&json).unwrap();
        assert_eq!(stats, s2);
    }

    #[test]
    fn test_fit_scaling_relation() {
        let analyzer = LSSAnalyzer::default();
        // Generate fake power-law data: ξ(r) = (r/5.0)^(-1.8)
        let cf: Vec<(f64, f64)> = (1..=20)
            .map(|i| {
                let r = i as f64;
                let xi = (r / 5.0).powf(-1.8);
                (r, xi)
            })
            .collect();
        let (gamma, r0) = analyzer.fit_scaling_relation(&cf);
        assert!((gamma - 1.8).abs() < 0.5);
        assert!(r0 > 0.0);
    }

    #[test]
    fn test_fit_scaling_empty() {
        let analyzer = LSSAnalyzer::default();
        let (gamma, r0) = analyzer.fit_scaling_relation(&[]);
        assert_eq!(gamma, 0.0);
        assert_eq!(r0, 0.0);
    }

    #[test]
    fn test_analyzer_default() {
        let a = LSSAnalyzer::default();
        assert_eq!(a.n_bins, 20);
    }
}
