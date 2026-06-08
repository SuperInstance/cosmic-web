//! Basic example: Analyze a dependency graph as cosmic large-scale structure.
//!
//! Run with: cargo run --example basic

use cosmic_web::{DependencyGraph, FilamentDetector, ClusterDetector, HubDetector, VoidDetector, LSSAnalyzer};

fn main() {
    // Build a dependency graph representing a fleet of repos
    let mut graph = DependencyGraph::new();

    // Core cluster (tightly coupled)
    graph.add_edge("core", "utils", 0.9);
    graph.add_edge("core", "types", 0.85);
    graph.add_edge("utils", "types", 0.8);

    // Secondary cluster
    graph.add_edge("api", "server", 0.9);
    graph.add_edge("api", "auth", 0.7);
    graph.add_edge("server", "auth", 0.75);

    // Filament connecting clusters
    graph.add_edge("core", "api", 0.3);
    graph.add_edge("utils", "server", 0.2);

    // Outlier
    graph.add_edge("docs", "core", 0.1);

    println!("Dependency Graph: {} repos, {} edges", graph.len(), graph.edges.len());

    // Detect filaments (supply chains)
    let filaments = FilamentDetector::default().detect(&graph);
    println!("\nFilaments: {}", filaments.len());
    for f in &filaments {
        println!("  {} (length={:.2}, strength={:.2})",
            f.repos.join(" → "), f.length, f.strength);
    }

    // Detect clusters (tightly-coupled groups)
    let clusters = ClusterDetector::default().detect(&graph);
    println!("\nClusters: {}", clusters.len());
    for c in &clusters {
        println!("  {:?} (mass={:.2}, radius={:.2})",
            c.repos, c.mass, c.radius);
    }

    // Detect hub nodes (critical infrastructure)
    let hubs = HubDetector::default().detect(&graph);
    println!("\nHub Nodes: {}", hubs.len());
    for h in &hubs {
        println!("  {} (betweenness={:.3}, degree={}, eigen={:.3})",
            h.repo, h.betweenness, h.degree, h.eigenvector_centrality);
    }

    // Full large-scale structure analysis
    let analyzer = LSSAnalyzer::default();
    let stats = analyzer.analyze(&graph);
    println!("\nLarge-Scale Structure:");
    println!("  Correlation length: {:.3}", stats.correlation_length);
    println!("  Clusters: {}", stats.n_clusters);
    println!("  Voids: {}", stats.n_voids);
    println!("  Filaments: {}", stats.n_filaments);
}
