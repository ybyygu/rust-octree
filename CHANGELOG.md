# Changelog

## 0.1.1 - 2026-12-31

- Fix endless build and memory exhaustion when an octant contains more than
  `bucket_size` coincident points (#4). Leaf octants may now hold more than
  `bucket_size` points; search results are unaffected.
- Speed up octree construction with single-pass root bounds and branchless
  octant indexing (#3).
- Build with Rust 2021 edition; the minimum supported Rust version is 1.56.
