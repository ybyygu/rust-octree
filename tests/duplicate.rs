// Building an octree must terminate when points cannot be separated.
// https://github.com/ybyygu/rust-octree/issues/4

use octree::Octree;

fn search(tree: &Octree, p: [f64; 3], r: f64) -> Vec<usize> {
    let mut found: Vec<_> = tree.search(p, r).map(|x| x.0).collect();
    found.sort();
    found
}

#[test]
fn test_build_duplicate_points() {
    let mut tree = Octree::new(vec![[0.0; 3], [0.0; 3], [1.0; 3]]);
    tree.build(1);
    // root + one split: coincident points stay together in a leaf
    assert_eq!(tree.count(), 9);
    assert_eq!(search(&tree, [0.0; 3], 0.1), vec![0, 1]);
    assert_eq!(search(&tree, [1.0; 3], 0.1), vec![2]);
}

#[test]
fn test_build_identical_points() {
    let mut tree = Octree::new(vec![[1.5, 2.5, 3.5]; 10]);
    tree.build(1);
    assert_eq!(tree.count(), 1);
    assert_eq!(search(&tree, [1.5, 2.5, 3.5], 0.1).len(), 10);
}

// distinct points that bisection in f64 cannot separate
#[test]
fn test_build_inseparable_points() {
    let e = f64::EPSILON;
    let mut tree = Octree::new(vec![
        [1.0 - e / 2.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0 + e, 0.0, 0.0],
    ]);
    tree.build(1);
    assert_eq!(search(&tree, [1.0, 0.0, 0.0], 0.1), vec![0, 1, 2]);
}

// close but separable points share the same child for several levels, and must
// still be divided
#[test]
fn test_build_close_points() {
    let mut tree = Octree::new(vec![[0.0; 3], [1e-6, 0.0, 0.0], [100.0; 3]]);
    tree.build(1);
    assert!(tree.count() > 100);
    assert_eq!(search(&tree, [0.0; 3], 1e-7), vec![0]);
}
