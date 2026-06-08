# cosmic-web

[![crates.io](https://img.shields.io/crates/v/cosmic-web.svg)](https://crates.io/crates/cosmic-web)
[![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Large-scale structure analysis for dependency graphs — filaments, voids, clusters, hub nodes, density fields, and correlation functions. Maps algorithms from observational cosmology onto code ecosystems.

## The Problem

A fleet of repositories is a graph. Edges are dependencies, nodes are crates. That graph has structure — tightly-coupled clusters, long fragile supply chains, critical hub nodes, and empty niches where nothing exists yet. But you can't see any of that from the adjacency list alone.

You need the same tools observational cosmologists use to map the universe: filament tracers, void finders, halo finders, density estimators, and two-point correlation functions. The math maps directly.

## The Insight

The cosmic web and a dependency graph are both sparse, structured networks embedded in some metric space. Cosmological algorithms don't care what the points represent — they care about distances, densities, and connectivity. A repo dependency graph with edge weights is just a galaxy catalog with redshifts.

- **Filaments** (MST) → deep supply chains you didn't know you had
- **Voids** (watershed) → niche gaps in your ecosystem
- **Clusters** (FoF) → modules that should probably be one repo
- **Hub nodes** (centrality) → single points of failure
- **ξ(r), P(k)** → whether your dependency structure follows power-law scaling like the real universe

## How It Works

The crate takes a `DependencyGraph` — repos as nodes, `DependencyEdge`s with weights — and applies cosmological analysis on top. Positions are optional; the graph computes a spring-layout 2D embedding if you don't provide one.

The pipeline: build graph → compute positions → run detectors → collect statistics.

Each detector corresponds to a well-known algorithm from large-scale structure cosmology:

| Detector | Algorithm | Output |
|----------|-----------|--------|
| `FilamentDetector` | Kruskal's MST + leaf-to-leaf path tracing | Chains of repos with length/strength |
| `ClusterDetector` | Friends-of-friends with linking weight threshold | Groups with mass, centroid, radius |
| `VoidDetector` | Watershed flood-fill on density grid | Empty regions with volume |
| `HubDetector` | Brandes' betweenness + eigenvector power iteration | Repos ranked by criticality |
| `DensityEstimator` | Gaussian KDE with configurable bandwidth | 2D density field |
| `LSSAnalyzer` | Two-point correlation ξ(r), naive DFT P(k) | Correlation length, scaling fit |

All types implement `Serialize`/`Deserialize`. The only dependency is `serde`.

## Code Example

```rust
use cosmic_web::*;

// Build your ecosystem graph
let mut graph = DependencyGraph::new();
graph.add_edge("serde", "serde_json", 1.0);
graph.add_edge("serde_json", "my-api", 0.8);
graph.add_edge("my-api", "my-app", 0.6);
graph.add_edge("serde", "my-macros", 0.9);
graph.compute_positions(100);

// Find supply chain filaments
let filaments = FilamentDetector::new(2).detect(&graph);

// Find tightly-coupled clusters
let clusters = ClusterDetector::new(0.5).detect(&graph);
let (mass_bins, counts) = ClusterDetector::mass_function(&clusters, 10);

// Find critical hubs (betweenness + eigenvector centrality)
let hubs = HubDetector::new(2).detect(&graph);
for h in &hubs {
    println!("{}: betweenness={:.3}, degree={}", h.repo, h.betweenness, h.degree);
}

// Density field and void detection
let field = DensityEstimator::new(50, 0.3).estimate(graph.positions.as_ref().unwrap());
let voids = VoidDetector::new(30, 0.1).detect(&graph);

// Full LSS statistics with scaling relation fit
let stats = LSSAnalyzer::new(20).analyze(&graph);
println!("correlation_length={:.2}, clusters={}, voids={}",
    stats.correlation_length, stats.n_clusters, stats.n_voids);
```

## Module Map

```
cosmic-web
├── lib           DependencyGraph, DependencyEdge, DistanceMetric, spring layout
├── filament      FilamentDetector — MST via Kruskal's, leaf-to-leaf DFS paths
├── cluster       ClusterDetector — FoF BFS with linking weight threshold
├── void_         VoidDetector — watershed flood-fill on density grid
├── node          HubDetector — Brandes' betweenness, eigenvector power iteration
├── density       DensityEstimator — Gaussian KDE on 2D grid
└── large_scale   LSSAnalyzer — ξ(r) correlation function, DFT power spectrum, (γ, r₀) fit
```

## Design Decisions

**No external numerics.** The crate depends only on `serde`. All linear algebra (MST, centrality, KDE, correlation functions) is implemented from scratch. This keeps compilation fast and the crate portable, at the cost of numerical sophistication. The power spectrum uses a naive DFT over the density grid rather than an FFT — fine for <100 nodes, not for millions.

**Edge weights as "strength," not distance.** Kruskal's MST sorts by descending weight (strongest edges first). Filament length uses `1/weight` as the metric. This is a deliberate choice: a weight-1.0 dependency is "closer" than a weight-0.1 dependency.

**Spring layout for positions.** If you don't provide embeddings, the graph computes its own via Fruchterman-Reingold spring layout. This is reasonable for visualization and density estimation but not metrically rigorous. If you have real embeddings (e.g., from code embeddings), pass them via `graph.positions`.

**Betweenness normalization.** Brandes' algorithm produces raw pair-wise counts, normalized by `(n-1)(n-2)` for undirected graphs. Eigenvector centrality is initialized with degree vector for faster convergence, then normalized to `[0, 1]`.

**Void detection requires density.** The void detector runs `DensityEstimator` internally if no positions exist. This means void detection quality depends on the spring layout, which is approximate.

## Status

Early release. 41 tests passing. The algorithms are correct implementations of their cosmological counterparts, but the "cosmology → software engineering" mapping is still experimental. Known limitations:

- Spring layout is the only position computation method
- Power spectrum is naive DFT (O(n²) per frequency bin)
- No 3D support — all density/void analysis is 2D
- Correlation function uses uniform-random null model, not ΛCDM
- No weighted shortest paths for betweenness (treats all edges as hop-count)

## License

MIT
