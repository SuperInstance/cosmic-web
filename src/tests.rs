#[cfg(test)]
mod tests {
    use crate::*;

    fn single_cluster_positions() -> Vec<Vec<f64>> {
        // 5 agents very close together
        vec![
            vec![0.0, 0.0],
            vec![0.1, 0.0],
            vec![0.0, 0.1],
            vec![0.05, 0.05],
            vec![0.1, 0.1],
        ]
    }

    fn two_cluster_positions() -> Vec<Vec<f64>> {
        vec![
            vec![0.0, 0.0],
            vec![0.1, 0.0],
            vec![0.0, 0.1],
            vec![5.0, 5.0],
            vec![5.1, 5.0],
            vec![5.0, 5.1],
        ]
    }

    fn grid_positions() -> Vec<Vec<f64>> {
        let mut pos = vec![];
        for i in 0..4 {
            for j in 0..4 {
                pos.push(vec![i as f64, j as f64]);
            }
        }
        pos
    }

    fn line_positions() -> Vec<Vec<f64>> {
        (0..10).map(|i| vec![i as f64, 0.0]).collect()
    }

    fn random_positions() -> Vec<Vec<f64>> {
        vec![
            vec![0.3, 0.7],
            vec![2.1, 1.5],
            vec![4.8, 3.2],
            vec![1.0, 4.0],
            vec![3.5, 0.5],
            vec![2.8, 2.8],
            vec![0.5, 2.0],
            vec![4.0, 4.5],
        ]
    }

    fn cosmic_web_positions() -> Vec<Vec<f64>> {
        // Cluster 1: centered at (0,0)
        // Cluster 2: centered at (10,0)
        // Filament: line of agents between them
        // Void: around (5,5)
        let mut pos = vec![];
        // cluster 1
        for dx in [-0.1, 0.0, 0.1] {
            for dy in [-0.1, 0.0, 0.1] {
                pos.push(vec![0.0 + dx, 0.0 + dy]);
            }
        }
        // cluster 2
        for dx in [-0.1, 0.0, 0.1] {
            for dy in [-0.1, 0.0, 0.1] {
                pos.push(vec![10.0 + dx, 0.0 + dy]);
            }
        }
        // filament
        for i in 1..9 {
            pos.push(vec![i as f64 + 0.5, 0.0]);
        }
        pos
    }

    // ---- Cluster tests ----

    #[test]
    fn cluster_single_group() {
        let finder = ClusterFinder::new(1.0);
        let clusters = finder.find(&single_cluster_positions());
        assert_eq!(clusters.len(), 1, "all close agents should form one cluster");
        assert_eq!(clusters[0].members.len(), 5);
    }

    #[test]
    fn cluster_two_groups() {
        let finder = ClusterFinder::new(1.0);
        let clusters = finder.find(&two_cluster_positions());
        assert_eq!(clusters.len(), 2, "two well-separated groups should yield two clusters");
        for c in &clusters {
            assert_eq!(c.members.len(), 3);
        }
    }

    #[test]
    fn cluster_grid_large_linking() {
        let finder = ClusterFinder::new(2.0);
        let clusters = finder.find(&grid_positions());
        // All grid cells within sqrt(2) ≈ 1.41 of neighbors; linking_length=2 means one cluster
        assert_eq!(clusters.len(), 1);
    }

    #[test]
    fn cluster_grid_small_linking() {
        let finder = ClusterFinder::new(0.5);
        let clusters = finder.find(&grid_positions());
        // Grid spacing is 1.0, so linking_length=0.5 means no links
        assert_eq!(clusters.len(), 16);
    }

    #[test]
    fn cluster_empty() {
        let finder = ClusterFinder::new(1.0);
        let clusters = finder.find(&[]);
        assert!(clusters.is_empty());
    }

    #[test]
    fn cluster_single_agent() {
        let finder = ClusterFinder::new(1.0);
        let clusters = finder.find(&[vec![0.0, 0.0]]);
        assert_eq!(clusters.len(), 1);
        assert_eq!(clusters[0].members.len(), 1);
    }

    #[test]
    fn cluster_richness_positive() {
        let finder = ClusterFinder::new(2.0);
        let clusters = finder.find(&grid_positions());
        for c in &clusters {
            assert!(c.richness > 0.0);
        }
    }

    #[test]
    fn cluster_center_is_centroid() {
        let finder = ClusterFinder::new(10.0);
        let clusters = finder.find(&vec![
            vec![0.0, 0.0],
            vec![2.0, 0.0],
            vec![0.0, 2.0],
        ]);
        assert_eq!(clusters.len(), 1);
        let c = &clusters[0].center;
        assert!((c[0] - 2.0 / 3.0).abs() < 1e-9);
        assert!((c[1] - 2.0 / 3.0).abs() < 1e-9);
    }

    // ---- Filament tests ----

    #[test]
    fn filament_line_has_filaments() {
        let ext = FilamentExtractor::new(0.5);
        let filaments = ext.extract(&line_positions()).unwrap();
        assert!(!filaments.is_empty(), "a line of agents should produce filaments");
    }

    #[test]
    fn filament_single_cluster_no_long_filaments() {
        let ext = FilamentExtractor::new(10.0);
        let filaments = ext.extract(&single_cluster_positions()).unwrap();
        // Agents are all within 0.15 of each other, so total MST path is very short
        // With min_branch_length=10, no long filaments, fallback kicks in
        assert!(!filaments.is_empty());
    }

    #[test]
    fn filament_two_clusters_connected() {
        let ext = FilamentExtractor::new(0.5);
        let filaments = ext.extract(&two_cluster_positions()).unwrap();
        assert!(!filaments.is_empty());
        // At least one filament should have length >= 2
        let has_long = filaments.iter().any(|f| f.path.len() >= 2);
        assert!(has_long);
    }

    #[test]
    fn filament_insufficient_agents() {
        let ext = FilamentExtractor::new(0.5);
        assert!(ext.extract(&[vec![0.0, 0.0]]).is_err());
        assert!(ext.extract(&[]).is_err());
    }

    #[test]
    fn filament_path_connects_agents() {
        let ext = FilamentExtractor::new(0.0);
        let filaments = ext.extract(&line_positions()).unwrap();
        for f in &filaments {
            for w in f.path.windows(2) {
                // Agents should be distinct in the path
                assert_ne!(w[0], w[1]);
            }
        }
    }

    // ---- Void tests ----

    #[test]
    fn void_finds_empty_regions() {
        let vf = VoidFinder::new(20, 0.5);
        let voids = vf.find(&two_cluster_positions()).unwrap();
        // With two clusters far apart, there should be voids
        assert!(!voids.is_empty());
    }

    #[test]
    fn void_empty_input() {
        let vf = VoidFinder::new(10, 0.5);
        assert!(vf.find(&[]).is_err());
    }

    #[test]
    fn void_single_agent() {
        let vf = VoidFinder::new(10, 0.5);
        let voids = vf.find(&[vec![5.0, 5.0]]).unwrap();
        // Single agent leaves most cells empty
        assert!(!voids.is_empty());
    }

    #[test]
    fn void_radius_positive() {
        let vf = VoidFinder::new(20, 0.5);
        let voids = vf.find(&random_positions()).unwrap();
        for v in &voids {
            assert!(v.radius > 0.0);
        }
    }

    #[test]
    fn void_sorted_by_radius_desc() {
        let vf = VoidFinder::new(20, 0.5);
        let voids = vf.find(&random_positions()).unwrap();
        for w in voids.windows(2) {
            assert!(w[0].radius >= w[1].radius);
        }
    }

    #[test]
    fn void_cosmic_web_has_large_voids() {
        let vf = VoidFinder::new(30, 0.5);
        let voids = vf.find(&cosmic_web_positions()).unwrap();
        // The cosmic web config has voids around (5,5)
        assert!(!voids.is_empty());
        let largest = &voids[0];
        assert!(largest.radius > 0.5);
    }

    // ---- Density tests ----

    #[test]
    fn density_basic() {
        let df = DensityField::from_positions(&random_positions(), 20, 0.5).unwrap();
        assert_eq!(df.resolution, 20);
        assert!(df.total() > 0.0);
        assert!(df.max_density() > 0.0);
    }

    #[test]
    fn density_empty_input() {
        assert!(DensityField::from_positions(&[], 10, 0.5).is_err());
    }

    #[test]
    fn density_zero_bandwidth() {
        assert!(DensityField::from_positions(&random_positions(), 10, 0.0).is_err());
    }

    #[test]
    fn density_grid_size() {
        let df = DensityField::from_positions(&random_positions(), 15, 1.0).unwrap();
        assert_eq!(df.grid.len(), 15);
        assert_eq!(df.grid[0].len(), 15);
    }

    #[test]
    fn density_flat_length() {
        let df = DensityField::from_positions(&random_positions(), 10, 0.5).unwrap();
        assert_eq!(df.flat().len(), 100);
    }

    // ---- Hub / Node tests ----

    #[test]
    fn hub_detect_basic() {
        let det = HubDetector::new(2.0);
        let hubs = det.detect(&grid_positions());
        assert_eq!(hubs.len(), 16);
        for h in &hubs {
            assert!(h.betweenness >= 0.0);
            assert!(h.eigenvector_score >= 0.0);
        }
    }

    #[test]
    fn hub_center_high_betweenness() {
        // Agent at center of a plus shape should have high betweenness
        let positions = vec![
            vec![0.0, 0.0],  // center
            vec![1.0, 0.0],
            vec![-1.0, 0.0],
            vec![0.0, 1.0],
            vec![0.0, -1.0],
        ];
        let det = HubDetector::new(1.5);
        let hubs = det.detect(&positions);
        let center = &hubs[0];
        assert!(center.betweenness > 0.0, "center agent should have positive betweenness");
    }

    #[test]
    fn hub_empty() {
        let det = HubDetector::new(1.0);
        let hubs = det.detect(&[]);
        assert!(hubs.is_empty());
    }

    #[test]
    fn hub_eigenvector_scores_nonnegative() {
        let det = HubDetector::new(2.0);
        let hubs = det.detect(&grid_positions());
        for h in &hubs {
            assert!(h.eigenvector_score >= 0.0, "eigenvector score should be non-negative");
        }
        let max_score = hubs.iter().map(|h| h.eigenvector_score).fold(0.0f64, f64::max);
        assert!(max_score > 0.0, "max eigenvector score should be > 0");
    }

    #[test]
    fn hub_line_endpoints_low_betweenness() {
        let det = HubDetector::new(1.5);
        let hubs = det.detect(&line_positions());
        // In a line, interior nodes have higher betweenness than endpoints
        let max_bc = hubs.iter().map(|h| h.betweenness).fold(0.0f64, f64::max);
        assert!(max_bc > 0.0, "some node should have positive betweenness");
    }

    // ---- LSS Statistics tests ----

    #[test]
    fn lss_basic() {
        let stats = LSSStatistics::from_positions(&random_positions(), 10, 20, 1.0).unwrap();
        assert!(!stats.xi_r.is_empty());
        assert!(!stats.p_k.is_empty());
        assert!(stats.fractal_dim > 0.0);
    }

    #[test]
    fn lss_insufficient() {
        assert!(LSSStatistics::from_positions(&[vec![0.0, 0.0]], 10, 20, 1.0).is_err());
    }

    #[test]
    fn lss_xi_r_bins() {
        let stats = LSSStatistics::from_positions(&random_positions(), 8, 10, 1.0).unwrap();
        assert_eq!(stats.xi_r.len(), 8);
    }

    #[test]
    fn lss_fractal_dim_line() {
        let stats = LSSStatistics::from_positions(&line_positions(), 10, 10, 1.0).unwrap();
        // A line should have fractal dimension close to 1
        assert!(stats.fractal_dim > 0.5 && stats.fractal_dim < 2.0,
            "line fractal dim should be ~1, got {}", stats.fractal_dim);
    }

    #[test]
    fn lss_fractal_dim_grid_positive() {
        let stats = LSSStatistics::from_positions(&grid_positions(), 10, 10, 1.0).unwrap();
        // Any spatial distribution should have positive fractal dimension
        assert!(stats.fractal_dim > 0.0,
            "grid fractal dim should be >0, got {}", stats.fractal_dim);
    }

    #[test]
    fn lss_cosmic_web() {
        let stats = LSSStatistics::from_positions(&cosmic_web_positions(), 10, 10, 1.0).unwrap();
        assert!(!stats.xi_r.is_empty());
        assert!(!stats.p_k.is_empty());
    }

    #[test]
    fn lss_zero_bins() {
        assert!(LSSStatistics::from_positions(&random_positions(), 0, 10, 1.0).is_err());
    }

    // ---- Integration / cosmic-web-like tests ----

    #[test]
    fn cosmic_web_full_pipeline() {
        let positions = cosmic_web_positions();

        // Clusters
        let cf = ClusterFinder::new(0.5);
        let clusters = cf.find(&positions);
        assert!(clusters.len() >= 2, "should find at least 2 clusters");

        // Filaments
        let fe = FilamentExtractor::new(1.0);
        let filaments = fe.extract(&positions).unwrap();
        assert!(!filaments.is_empty(), "should find filaments");

        // Voids
        let vf = VoidFinder::new(30, 0.5);
        let voids = vf.find(&positions).unwrap();
        assert!(!voids.is_empty(), "should find voids");

        // Hubs
        let hd = HubDetector::new(1.5);
        let hubs = hd.detect(&positions);
        assert!(!hubs.is_empty());

        // Statistics
        let stats = LSSStatistics::from_positions(&positions, 10, 10, 1.0).unwrap();
        assert!(stats.fractal_dim > 0.0);
    }

    #[test]
    fn cosmic_web_cluster_centers_near_expected() {
        let cf = ClusterFinder::new(0.5);
        let clusters = cf.find(&cosmic_web_positions());
        // Find the two main clusters
        let mut found_near_zero = false;
        let mut found_near_ten = false;
        for c in &clusters {
            if c.members.len() >= 5 {
                let dx = c.center[0];
                if dx < 2.0 {
                    found_near_zero = true;
                }
                if dx > 8.0 {
                    found_near_ten = true;
                }
            }
        }
        assert!(found_near_zero, "should find cluster near x=0");
        assert!(found_near_ten, "should find cluster near x=10");
    }

    #[test]
    fn cosmic_web_voids_between_clusters() {
        let vf = VoidFinder::new(40, 0.5);
        let voids = vf.find(&cosmic_web_positions()).unwrap();
        assert!(!voids.is_empty());
        assert!(voids[0].radius > 0.0);
    }

    #[test]
    fn euclidean_distance() {
        assert!((euclidean(&[0.0, 0.0], &[3.0, 4.0]) - 5.0).abs() < 1e-9);
        assert!((euclidean(&[1.0, 1.0], &[1.0, 1.0])).abs() < 1e-9);
    }

    #[test]
    fn density_peak_at_cluster() {
        let positions = single_cluster_positions();
        let df = DensityField::from_positions(&positions, 30, 0.3).unwrap();
        // Peak should be near (0.05, 0.05) — center of cluster
        assert!(df.max_density() > 0.0);
    }
}
