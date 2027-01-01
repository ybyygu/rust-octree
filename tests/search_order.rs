use octree::Octree;

#[test]
fn search_visits_shallow_leaves_before_deeper_siblings() {
    let mut tree = Octree::new(vec![
        [-4.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
    ]);
    tree.build(1);

    // The negative half has one leaf. The positive half splits several times.
    let neighbors: Vec<_> = tree.search([0.0; 3], 4.5).collect();
    assert_eq!(
        neighbors,
        vec![(0, 4.0), (4, 0.0), (3, 2.0), (1, 4.0), (2, 3.0)]
    );
}
