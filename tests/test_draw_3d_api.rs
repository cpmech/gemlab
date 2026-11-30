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
