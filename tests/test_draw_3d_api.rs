//! Verifies that the 3D drawing API is reachable from outside the crate.

use gemlab::mesh::{Canvas, Cell, Draw, Mesh, Point, Stroke, Style3D};
use gemlab::prelude::*;
use gemlab::shapes::GeoKind;

/// Builds a unit cube with the standard `Hex8` node ordering.
fn unit_cube() -> Mesh {
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    Mesh {
        ndim: 3,
        points: points
            .iter()
            .enumerate()
            .map(|(i, p)| Point {
                id: i,
                marker: 0,
                coords: p.to_vec(),
            })
            .collect(),
        cells: vec![Cell {
            id: 0,
            marker: 0,
            kind: GeoKind::Hex8,
            points: (0..8).collect(),
        }],
        marked_edges: Vec::new(),
        marked_faces: Vec::new(),
    }
}

#[test]
fn draw_3d_api_is_public() {
    let mesh = unit_cube();
    let path = std::env::temp_dir().join(format!("gemlab_draw_3d_api_{}.svg", std::process::id()));

    let mut draw = Draw::new();
    draw.set_style_3d(Style3D::Shaded)
        .set_camera(Camera3D::ISO_PITCH_DEG, Camera3D::ISO_YAW_DEG)
        .set_cutaway(None)
        .set_cutaway(Some([0.0, 0.0, 1.0, 0.5]))
        .set_annotation_3d(|canvas: &mut Canvas, camera: &Camera3D| {
            // the camera is fitted, so map returns page pixels
            let at = camera.map([0.5, 0.5, 0.5]);
            assert!(at[0].is_finite() && at[1].is_finite());
            assert!(camera.depth([1.0, 0.0, 0.0]) > camera.depth([-1.0, 0.0, 0.0]));
            assert_eq!(camera.yaw_deg(), Camera3D::ISO_YAW_DEG);
            assert_eq!(camera.pitch_deg(), Camera3D::ISO_PITCH_DEG);
            let _ = camera.project([1.0, 2.0, 3.0]);
            let _ = camera.right();
            let _ = camera.up();
            let _ = camera.view();
            let _ = camera.centroid_depth(&[[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]]);
            canvas.circle(at, 2.0, &Stroke::hairline(), None);
        });
    draw.all(&mesh, &path).unwrap();

    let svg = std::fs::read_to_string(&path).unwrap();
    let _ = std::fs::remove_file(&path);
    assert!(svg.starts_with("<svg"), "the output is not an SVG document");
    assert!(svg.contains("<circle"), "the annotation circle is missing");
    assert!(svg.contains("<polygon"), "the shaded faces are missing");
}

/// Verifies that a `Block` hands its points out so that an external caller can fit the
/// camera that `draw_3d` requires.
#[test]
fn block_node_points_3d_fits_the_camera_from_outside_the_crate() {
    let block = Block::new_cube(1.0);

    // the block keeps an Hex20 pad internally: the 8 corners plus 12 mid-side nodes
    let points = block.node_points_3d();
    assert_eq!(points.len(), 20, "the block node count is wrong");
    assert_eq!(points[0], [0.0, 0.0, 0.0]);
    assert_eq!(points[6], [1.0, 1.0, 1.0]);
    assert_eq!(points[8], [0.5, 0.0, 0.0], "the mid-side node is missing");

    // 2D blocks have no 3D points
    assert!(Block::new_square(1.0).node_points_3d().is_empty());

    let mut camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
    camera.fit_to_canvas(&points, 800.0, 600.0, 36.0, false, 0.1);

    let path = std::env::temp_dir().join(format!("gemlab_block_draw_3d_{}.svg", std::process::id()));
    let mut canvas = Canvas::new(800.0, 600.0);
    block.draw_3d(&mut canvas, &camera, true).unwrap();
    canvas.save(&path).unwrap();
    let svg = std::fs::read_to_string(&path).unwrap();
    let _ = std::fs::remove_file(&path);

    // the fitted camera keeps the block on the page
    for point in &points {
        let at = camera.map(*point);
        assert!(at[0] >= 0.0 && at[0] <= 800.0 && at[1] >= 0.0 && at[1] <= 600.0);
    }

    assert!(svg.starts_with("<svg"), "the output is not an SVG document");
    // the 12 pad edges, each sampled into a polyline
    assert_eq!(svg.matches("<polyline").count(), 12, "the pad edges are missing");
    assert!(svg.contains("stroke=\"#046002\""), "the pad edge colour is missing");
    assert!(svg.contains(">0</text>"), "the first node id is missing");
    assert!(svg.contains(">19</text>"), "the last node id is missing");
}

/// Builds a camera with the 3D types reached through the prelude.
mod prelude_only {
    use gemlab::prelude::*;

    pub fn camera_from_prelude(style: Style3D) -> (Style3D, Camera3D) {
        (style, Camera3D::new(30.0, 60.0))
    }
}

#[test]
fn the_prelude_exports_the_3d_types() {
    let (style, camera) = prelude_only::camera_from_prelude(Style3D::Book);
    assert_eq!(style, Style3D::Book);
    assert_eq!(camera.yaw_deg(), 30.0);
    assert_eq!(camera.pitch_deg(), 60.0);
    let _: fn(f64, f64) -> Camera3D = Camera3D::new;
}
