use super::{GeoClass, Scratchpad};
use crate::mesh::Camera3D;
use crate::mesh::Layout;
use crate::StrError;
use figsvg::{Anchor, Canvas, Colour, Stroke};
use russell_tensor::Tensor1;
use std::path::Path;

/// Number of points sampled along each edge to handle nonlinear shapes
const N_SAMPLES: usize = 11;

/// Margin around the bounding box in [Scratchpad::draw_shape_simple], as a ratio of each extent
const SIMPLE_MARGIN: f64 = 0.1;

/// Margin of the 3D page fit in [Scratchpad::draw_shape_simple], in page pixels
const SIMPLE_MARGIN_3D_PX: f64 = 36.0;

impl Scratchpad {
    /// Draws the geometric shape defined by `geo_kind` on a 2D canvas
    ///
    /// # Input
    ///
    /// * `canvas` -- where to draw the shape
    /// * `layout` -- maps the model coordinates to page pixels
    /// * `colour` -- color of the edges
    /// * `with_ids` -- draw the IDs of the nodes
    ///
    /// # Notes
    ///
    /// - The edges are sampled at [N_SAMPLES] points, so nonlinear shapes are curved.
    /// - 3D shapes must be drawn with [Scratchpad::draw_shape_3d]; this method returns an
    ///   error for them.
    /// - All coordinates must be set (see [Scratchpad::ok_xxt]); otherwise an error is
    ///   returned.
    pub fn draw_shape(
        &self,
        canvas: &mut Canvas,
        layout: &Layout,
        colour: Colour,
        with_ids: bool,
    ) -> Result<(), StrError> {
        if !self.ok_xxt {
            return Err("all components of the coordinates matrix must be set first");
        }
        if self.space_ndim() == 3 {
            return Err("3D shapes must be drawn with draw_shape_3d");
        }
        if self.geo_kind.ndim() == 1 {
            let mut lin_pad = self.clone();
            draw_edge(canvas, layout, &mut lin_pad, colour);
        } else {
            let Some(edge_kind) = self.geo_kind.edge_kind() else {
                return Ok(());
            };
            let Ok(mut edge_pad) = Scratchpad::new(self.space_ndim(), edge_kind) else {
                return Ok(());
            };
            for e in 0..self.geo_kind.nedge() {
                for i in 0..self.geo_kind.edge_nnode() {
                    let m = self.geo_kind.edge_node_id(e, i);
                    for j in 0..self.space_ndim() {
                        edge_pad.set_xx(i, j, self.xxt.get(j, m));
                    }
                }
                draw_edge(canvas, layout, &mut edge_pad, colour);
            }
        }
        if with_ids {
            // The white disc is the circular label background, keeping the red rim for
            // corner nodes and the gold one for mid-side nodes.
            let m_corner_max = corner_node_count(self.geo_kind.class());
            for m in 0..self.geo_nnode() {
                let (size, rim) = label_style(m, m_corner_max);
                let text = format!("{m}");
                let point = layout.map([self.xxt.get(0, m), self.xxt.get(1, m)]);
                draw_label(canvas, &text, point, size, rim);
            }
        }
        Ok(())
    }

    /// Draws the geometric shape defined by `geo_kind` on a 3D canvas
    ///
    /// # Input
    ///
    /// * `canvas` -- where to draw the shape
    /// * `camera` -- projects the model coordinates to page pixels
    /// * `colour` -- color of the edges
    /// * `with_ids` -- draw the IDs of the nodes
    ///
    /// # Notes
    ///
    /// - The edges are sampled at [N_SAMPLES] points, so nonlinear shapes are curved.
    /// - The camera must be fitted to the shape (see [Scratchpad::draw_shape_simple] for
    ///   a ready-made isometric view).
    /// - All coordinates must be set (see [Scratchpad::ok_xxt]); otherwise an error is
    ///   returned.
    pub fn draw_shape_3d(
        &self,
        canvas: &mut Canvas,
        camera: &Camera3D,
        colour: Colour,
        with_ids: bool,
    ) -> Result<(), StrError> {
        if !self.ok_xxt {
            return Err("all components of the coordinates matrix must be set first");
        }
        if self.space_ndim() != 3 {
            return Err("draw_shape_3d requires a 3D shape");
        }
        if self.geo_kind.ndim() == 1 {
            let mut lin_pad = self.clone();
            draw_edge_3d(canvas, camera, &mut lin_pad, colour);
        } else {
            let Some(edge_kind) = self.geo_kind.edge_kind() else {
                return Ok(());
            };
            let Ok(mut edge_pad) = Scratchpad::new(self.space_ndim(), edge_kind) else {
                return Ok(());
            };
            for e in 0..self.geo_kind.nedge() {
                for i in 0..self.geo_kind.edge_nnode() {
                    let m = self.geo_kind.edge_node_id(e, i);
                    for j in 0..self.space_ndim() {
                        edge_pad.set_xx(i, j, self.xxt.get(j, m));
                    }
                }
                draw_edge_3d(canvas, camera, &mut edge_pad, colour);
            }
        }
        if with_ids {
            let m_corner_max = corner_node_count(self.geo_kind.class());
            for m in 0..self.geo_nnode() {
                let (size, rim) = label_style(m, m_corner_max);
                let text = format!("{m}");
                let point = camera.map([self.xxt.get(0, m), self.xxt.get(1, m), self.xxt.get(2, m)]);
                draw_label(canvas, &text, point, size, rim);
            }
        }
        Ok(())
    }

    /// Draws shape (simple version)
    ///
    /// The figure is an 800 × 600 canvas fitted to the shape's bounding box grown by
    /// [SIMPLE_MARGIN] on each side. A 3D shape uses an isometric [Camera3D] fitted to
    /// the same margin instead of a 2D layout.
    pub fn draw_shape_simple(&self, filename: &str) -> Result<(), StrError> {
        if !self.ok_xxt {
            return Err("all components of the coordinates matrix must be set first");
        }
        let mut canvas = Canvas::new(800.0, 600.0);
        if self.space_ndim() == 3 {
            let mut camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
            let points = self.node_points_3d();
            camera.fit_to_canvas(&points, 800.0, 600.0, SIMPLE_MARGIN_3D_PX, false, SIMPLE_MARGIN);
            self.draw_shape_3d(&mut canvas, &camera, Colour::BLACK, true)?;
        } else {
            let layout = Layout::new((800.0, 600.0), self.bounds_with_margin(), false);
            self.draw_shape(&mut canvas, &layout, Colour::BLACK, true)?;
        }
        canvas.save(Path::new(filename)).map_err(|_| "cannot save SVG file")
    }

    /// Returns the bounding box of the shape grown by [SIMPLE_MARGIN] on each side
    pub(crate) fn bounds_with_margin(&self) -> (f64, f64, f64, f64) {
        let mut xmin = [f64::MAX; 2];
        let mut xmax = [f64::MIN; 2];
        for m in 0..self.geo_nnode() {
            for i in 0..2 {
                xmin[i] = f64::min(xmin[i], self.xxt.get(i, m));
                xmax[i] = f64::max(xmax[i], self.xxt.get(i, m));
            }
        }
        let mut dx = xmax[0] - xmin[0];
        let mut dy = xmax[1] - xmin[1];
        if dx <= 0.0 {
            dx = 1.0;
        }
        if dy <= 0.0 {
            dy = 1.0;
        }
        (
            xmin[0] - SIMPLE_MARGIN * dx,
            xmax[0] + SIMPLE_MARGIN * dx,
            xmin[1] - SIMPLE_MARGIN * dy,
            xmax[1] + SIMPLE_MARGIN * dy,
        )
    }

    /// Returns the coordinates of every node as 3D points
    fn node_points_3d(&self) -> Vec<[f64; 3]> {
        (0..self.geo_nnode())
            .map(|m| [self.xxt.get(0, m), self.xxt.get(1, m), self.xxt.get(2, m)])
            .collect()
    }
}

/// Returns the number of corner nodes of the given shape class
fn corner_node_count(class: GeoClass) -> usize {
    match class {
        GeoClass::Lin => 2,
        GeoClass::Tri => 3,
        GeoClass::Qua => 4,
        GeoClass::Tet => 4,
        GeoClass::Hex => 8,
    }
}

/// Returns the label size and rim color of node `m`
fn label_style(m: usize, m_corner_max: usize) -> (f64, Colour) {
    if m < m_corner_max {
        (10.0, Colour::new(0xff, 0x00, 0x00))
    } else {
        (8.0, Colour::new(0xff, 0xd7, 0x00))
    }
}

/// Draws a node label with its circular background
fn draw_label(canvas: &mut Canvas, text: &str, point: [f64; 2], size: f64, rim: Colour) {
    let radius = 0.55 * size + 1.5;
    canvas.circle(point, radius, &Stroke::hairline().with_colour(rim), Some(Colour::WHITE));
    let text_point = [point[0], point[1] + 0.35 * size];
    canvas.text(text, text_point, size, Anchor::MiddleBaseline, Colour::BLACK);
}

/// Draws one edge of a 2D shape, sampling it to handle nonlinear shapes
fn draw_edge(canvas: &mut Canvas, layout: &Layout, edge_pad: &mut Scratchpad, colour: Colour) {
    const KSI_MIN: f64 = -1.0; // all Lin shapes go from -1 to +1
    const KSI_DEL: f64 = 2.0;
    let mut x = Tensor1::new();
    let mut points = Vec::with_capacity(N_SAMPLES);
    for i in 0..N_SAMPLES {
        let ksi = KSI_MIN + KSI_DEL * (i as f64) / ((N_SAMPLES - 1) as f64);
        let Ok(()) = edge_pad.calc_coords(&mut x, &[ksi]) else {
            return;
        };
        points.push(layout.map([x.get(0), x.get(1)]));
    }
    let stroke = Stroke {
        width: 3.0,
        colour,
        dash: None,
    };
    canvas.polyline(&points, &stroke);
}

/// Draws one edge of a 3D shape, sampling it to handle nonlinear shapes
fn draw_edge_3d(canvas: &mut Canvas, camera: &Camera3D, edge_pad: &mut Scratchpad, colour: Colour) {
    const KSI_MIN: f64 = -1.0; // all Lin shapes go from -1 to +1
    const KSI_DEL: f64 = 2.0;
    let mut x = Tensor1::new();
    let mut points = Vec::with_capacity(N_SAMPLES);
    for i in 0..N_SAMPLES {
        let ksi = KSI_MIN + KSI_DEL * (i as f64) / ((N_SAMPLES - 1) as f64);
        let Ok(()) = edge_pad.calc_coords(&mut x, &[ksi]) else {
            return;
        };
        points.push(camera.map([x.get(0), x.get(1), x.get(2)]));
    }
    let stroke = Stroke {
        width: 3.0,
        colour,
        dash: None,
    };
    canvas.polyline(&points, &stroke);
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use crate::mesh::{Canvas, Colour, Layout};
    use crate::shapes::scratchpad_testing::aux;
    use crate::shapes::GeoKind;

    const SAVE_FIGURE: bool = false;

    #[test]
    fn draw_shape_works() {
        // select all kinds
        let kinds = vec![
            // Lin
            GeoKind::Lin2,
            GeoKind::Lin3,
            GeoKind::Lin4,
            GeoKind::Lin5,
            // Tri
            GeoKind::Tri3,
            GeoKind::Tri6,
            GeoKind::Tri10,
            GeoKind::Tri15,
            // Qua
            GeoKind::Qua4,
            GeoKind::Qua8,
            GeoKind::Qua9,
            GeoKind::Qua12,
            GeoKind::Qua16,
            GeoKind::Qua17,
            // Tet
            GeoKind::Tet4,
            GeoKind::Tet10,
            GeoKind::Tet20,
            // Hex
            GeoKind::Hex8,
            GeoKind::Hex20,
            GeoKind::Hex32,
        ];
        for kind in kinds {
            let space_ndim = usize::max(2, kind.ndim());
            let pad = aux::gen_scratchpad_with_coords(space_ndim, kind);
            if space_ndim == 3 {
                // 3D shapes are drawn with the camera counterpart
                assert_eq!(
                    pad.draw_shape(
                        &mut Canvas::new(800.0, 600.0),
                        &Layout::new((800.0, 600.0), (0.0, 1.0, 0.0, 1.0), false),
                        Colour::BLACK,
                        true,
                    )
                    .err(),
                    Some("3D shapes must be drawn with draw_shape_3d")
                );
                continue;
            }
            let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            pad.draw_shape(&mut canvas, &layout, Colour::BLACK, true).unwrap();
            if SAVE_FIGURE {
                let filename = format!("/tmp/gemlab/test_draw_shape_{}.svg", kind.to_string());
                canvas.save(std::path::Path::new(&filename)).unwrap();
            }
        }
    }

    #[test]
    fn draw_shape_3d_works() {
        use crate::mesh::Camera3D;

        let kinds = vec![
            GeoKind::Lin2,
            GeoKind::Tri6,
            GeoKind::Qua8,
            GeoKind::Tet4,
            GeoKind::Tet10,
            GeoKind::Hex8,
            GeoKind::Hex20,
        ];
        for kind in kinds {
            let pad = aux::gen_scratchpad_with_coords(3, kind);
            let points: Vec<[f64; 3]> = (0..kind.nnode())
                .map(|m| [pad.xxt.get(0, m), pad.xxt.get(1, m), pad.xxt.get(2, m)])
                .collect();
            let mut camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
            camera.fit_to_canvas(&points, 800.0, 600.0, 36.0, false, 0.1);
            let mut canvas = Canvas::new(800.0, 600.0);
            pad.draw_shape_3d(&mut canvas, &camera, Colour::BLACK, true).unwrap();
            let svg = canvas.finish();
            assert!(
                svg.contains("<polyline"),
                "the 3D edges of {} are missing",
                kind.to_string()
            );
            assert!(
                svg.contains("</text>"),
                "the 3D node ids of {} are missing",
                kind.to_string()
            );
            assert!(
                svg.contains("<circle"),
                "the label discs of {} are missing",
                kind.to_string()
            );
        }

        // the simple renderer accepts 3D shapes too
        let pad = aux::gen_scratchpad_with_coords(3, GeoKind::Hex8);
        let path = std::env::temp_dir().join(format!("gemlab_shape_3d_{}.svg", std::process::id()));
        pad.draw_shape_simple(path.to_str().unwrap()).unwrap();
        let svg = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert!(svg.contains("<polyline"));
        assert!(svg.contains("</text>"));
    }

    #[test]
    fn draw_shape_handles_unset_coordinates() {
        let pad = crate::shapes::Scratchpad::new(2, GeoKind::Qua4).unwrap();
        let mut canvas = Canvas::new(800.0, 600.0);
        let layout = Layout::new((800.0, 600.0), (0.0, 1.0, 0.0, 1.0), false);
        assert_eq!(
            pad.draw_shape(&mut canvas, &layout, Colour::BLACK, true).err(),
            Some("all components of the coordinates matrix must be set first")
        );
        assert_eq!(
            pad.draw_shape_simple("/tmp/gemlab/unused.svg").err(),
            Some("all components of the coordinates matrix must be set first")
        );
        let camera = crate::mesh::Camera3D::new(0.0, 0.0);
        assert_eq!(
            pad.draw_shape_3d(&mut canvas, &camera, Colour::BLACK, true).err(),
            Some("all components of the coordinates matrix must be set first")
        );
    }

    #[test]
    fn draw_shape_simple_works() {
        let pad = aux::gen_scratchpad_with_coords_aligned(GeoKind::Qua8);
        let mut canvas = Canvas::new(800.0, 600.0);
        let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
        let colour = Colour::new(0x12, 0x34, 0x56);
        pad.draw_shape(&mut canvas, &layout, colour, false).unwrap();
        assert!(canvas.finish().contains("stroke=\"#123456\""));
        if SAVE_FIGURE {
            pad.draw_shape_simple("/tmp/gemlab/test_draw_shape_simple.svg").unwrap();
        }
    }
}
