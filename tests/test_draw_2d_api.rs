//! Verifies that the 2D drawing API is reachable from outside the crate.

use gemlab::mesh::{Canvas, Color, Draw, Layout, Samples, Stroke, Style2D};
use gemlab::prelude::*;

/// Builds a layout using only the prelude, proving that the prelude exports the 2D types.
mod prelude_only {
    use gemlab::prelude::*;

    pub fn layout_from_prelude(style: Style2D) -> (Style2D, Layout) {
        let layout = Layout::new((800.0, 600.0), (0.0, 1.0, 0.0, 1.0), false);
        (style, layout)
    }
}

#[test]
fn draw_2d_api_is_public() {
    let mesh: Mesh = Samples::two_qua4();
    let path = std::env::temp_dir().join(format!("gemlab_draw_2d_api_{}.svg", std::process::id()));

    let mut draw = Draw::new();
    draw.set_style_2d(Style2D::Book)
        .set_annotation(|canvas: &mut Canvas, layout: &Layout| {
            let _ = layout.map([0.0, 0.0]);
            let _ = layout.scale();
            let _ = layout.bounds();
            let _ = layout.canvas_size();
            canvas.circle([10.0, 10.0], 1.0, &Stroke::hairline(), Some(Color::BLACK.fill()));
        });
    draw.all(&mesh, &path).unwrap();

    let svg = std::fs::read_to_string(&path).unwrap();
    let _ = std::fs::remove_file(&path);
    assert!(svg.starts_with("<svg"), "the output is not an SVG document");
    assert!(svg.contains("<circle"), "the annotation circle is missing");

    let (style, layout) = prelude_only::layout_from_prelude(Style2D::Book);
    assert_eq!(style, Style2D::Book);
    assert_eq!(layout.bounds(), (0.0, 1.0, 0.0, 1.0));
}
