use super::{GeoClass, Scratchpad};
use crate::mesh::Layout;
use crate::StrError;
use figsvg::{Anchor, Canvas, Colour, Stroke};
use russell_tensor::Tensor1;
use std::path::Path;

/// Number of points sampled along each edge to handle nonlinear shapes
const N_SAMPLES: usize = 11;

/// Margin around the bounding box in [Scratchpad::draw_shape_simple], as a ratio of each extent
const SIMPLE_MARGIN: f64 = 0.1;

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
    /// - 3D shapes are not available on the figsvg path until Phase 2C; nothing is drawn
    ///   for them.
    /// - All coordinates must be set (see [Scratchpad::ok_xxt]); otherwise nothing is drawn.
    pub fn draw_shape(&self, canvas: &mut Canvas, layout: &Layout, colour: Colour, with_ids: bool) {
        if !self.ok_xxt || self.space_ndim() == 3 {
            return;
        }
        if self.geo_kind.ndim() == 1 {
            let mut lin_pad = self.clone();
            draw_edge(canvas, layout, &mut lin_pad, colour);
        } else {
            let Some(edge_kind) = self.geo_kind.edge_kind() else {
                return;
            };
            let Ok(mut edge_pad) = Scratchpad::new(self.space_ndim(), edge_kind) else {
                return;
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
            // The white disc stands in for the circular background box that plotpy drew
            // behind each label, keeping the red rim for corner nodes and the gold one
            // for mid-side nodes.
            let m_corner_max = match self.geo_kind.class() {
                GeoClass::Lin => 2,
                GeoClass::Tri => 3,
                GeoClass::Qua => 4,
                GeoClass::Tet => 4,
                GeoClass::Hex => 8,
            };
            for m in 0..self.geo_nnode() {
                let (size, rim) = if m < m_corner_max {
                    (10.0, Colour::new(0xff, 0x00, 0x00))
                } else {
                    (8.0, Colour::new(0xff, 0xd7, 0x00))
                };
                let text = format!("{m}");
                let point = layout.map([self.xxt.get(0, m), self.xxt.get(1, m)]);
                let radius = 0.55 * size + 1.5;
                canvas.circle(point, radius, &Stroke::hairline().with_colour(rim), Some(Colour::WHITE));
                let text_point = [point[0], point[1] + 0.35 * size];
                canvas.text(&text, text_point, size, Anchor::MiddleBaseline, Colour::BLACK);
            }
        }
    }

    /// Draws shape (simple version)
    ///
    /// The figure is an 800 × 600 canvas fitted to the shape's bounding box grown by
    /// [SIMPLE_MARGIN] on each side.
    ///
    /// # Note
    ///
    /// 3D shapes are not available on the figsvg path until Phase 2C; this method
    /// returns an error for them.
    pub fn draw_shape_simple(&self, filename: &str) -> Result<(), StrError> {
        if !self.ok_xxt {
            return Err("all components of the coordinates matrix must be set first");
        }
        if self.space_ndim() == 3 {
            return Err("3D drawing is not available on the figsvg path until Phase 2C");
        }
        let layout = Layout::new((800.0, 600.0), self.bounds_with_margin(), false);
        let mut canvas = Canvas::new(800.0, 600.0);
        self.draw_shape(&mut canvas, &layout, Colour::BLACK, true);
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
            let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            pad.draw_shape(&mut canvas, &layout, Colour::BLACK, true);
            if SAVE_FIGURE {
                let filename = format!("/tmp/gemlab/test_draw_shape_{}.svg", kind.to_string());
                canvas.save(std::path::Path::new(&filename)).unwrap();
            }
        }
    }

    #[test]
    fn draw_shape_draws_edges_and_ids_in_the_caller_colour() {
        let pad = aux::gen_scratchpad_with_coords(2, GeoKind::Qua4);
        let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
        let mut canvas = Canvas::new(800.0, 600.0);
        let colour = Colour::new(0x0a, 0x3c, 0x8f);
        pad.draw_shape(&mut canvas, &layout, colour, true);

        let path = std::env::temp_dir().join(format!("gemlab_scratchpad_draw_shape_{}.svg", std::process::id()));
        canvas.save(&path).map_err(|_| "cannot save SVG file").unwrap();
        let svg = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();

        // one sampled polyline per edge, in the caller's colour, at width 3.0
        assert_eq!(svg.matches("<polyline").count(), 4);
        assert!(svg.contains("stroke=\"#0a3c8f\""));
        assert!(svg.contains("stroke-width=\"3\""));

        // one white disc behind each id, rimmed in red for the corner nodes
        assert_eq!(svg.matches("fill=\"#ffffff\"").count(), 4, "one disc per node id");
        assert_eq!(
            svg.matches("stroke=\"#ff0000\"").count(),
            4,
            "red rims for the corner ids"
        );
        assert!(!svg.contains("#ffd700"), "a corner-only shape has no gold rims");
        assert_eq!(
            svg.matches("r=\"7\"").count(),
            4,
            "radius 7 for the 10 px corner labels"
        );

        // node ids of the corners
        for m in 0..4 {
            assert!(svg.contains(&format!(">{m}</text>")), "missing node id {m}");
        }
        let corner = layout.map([pad.xxt.get(0, 1), pad.xxt.get(1, 1)]);
        assert!(svg.contains("font-size=\"10\""), "corner ids must be 10 px");
        assert!(
            svg.contains(&format!("x=\"{}\"", number(corner[0]))),
            "missing the label at node 1"
        );
        let y = number(corner[1] + 0.35 * 10.0);
        assert!(
            svg.contains(&format!("y=\"{y}\"")),
            "the label at node 1 must sit on the node"
        );
    }

    #[test]
    fn draw_shape_rims_the_mid_side_ids_in_gold() {
        let pad = aux::gen_scratchpad_with_coords(2, GeoKind::Qua8);
        let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
        let mut canvas = Canvas::new(800.0, 600.0);
        pad.draw_shape(&mut canvas, &layout, Colour::BLACK, true);

        let path = std::env::temp_dir().join(format!("gemlab_scratchpad_draw_shape_qua8_{}.svg", std::process::id()));
        canvas.save(&path).map_err(|_| "cannot save SVG file").unwrap();
        let svg = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();

        // one white disc per node, red on the corners and gold on the mid-side nodes
        assert_eq!(svg.matches("fill=\"#ffffff\"").count(), 8, "one disc per node id");
        assert_eq!(
            svg.matches("stroke=\"#ff0000\"").count(),
            4,
            "red rims for the corner ids"
        );
        assert_eq!(
            svg.matches("stroke=\"#ffd700\"").count(),
            4,
            "gold rims for the mid-side ids"
        );
        assert_eq!(
            svg.matches("r=\"7\"").count(),
            4,
            "radius 7 for the 10 px corner labels"
        );
        assert_eq!(
            svg.matches("r=\"5.9\"").count(),
            4,
            "radius 5.9 for the 8 px mid-side labels"
        );

        // the ids themselves, the corner ones at 10 px and the mid-side ones at 8 px
        for m in 0..8 {
            assert!(svg.contains(&format!(">{m}</text>")), "missing node id {m}");
        }
        assert_eq!(svg.matches("font-size=\"10\"").count(), 4);
        assert_eq!(svg.matches("font-size=\"8\"").count(), 4);

        // a mid-side label is centred vertically on its node
        let mid = layout.map([pad.xxt.get(0, 4), pad.xxt.get(1, 4)]);
        let y = number(mid[1] + 0.35 * 8.0);
        assert!(svg.contains(&format!("y=\"{y}\"")), "missing the label at node 4");
    }

    #[test]
    fn draw_shape_simple_writes_a_file_and_rejects_3d_shapes() {
        let pad = aux::gen_scratchpad_with_coords(2, GeoKind::Qua4);
        let path = std::env::temp_dir().join(format!("gemlab_draw_shape_simple_{}.svg", std::process::id()));
        pad.draw_shape_simple(path.to_str().unwrap()).unwrap();
        let svg = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert!(svg.starts_with("<svg"));
        assert_eq!(svg.matches("<polyline").count(), 4);
        assert!(svg.contains(">0</text>"));

        let pad_3d = aux::gen_scratchpad_with_coords(3, GeoKind::Tet4);
        assert_eq!(
            pad_3d.draw_shape_simple(path.to_str().unwrap()).err(),
            Some("3D drawing is not available on the figsvg path until Phase 2C")
        );
        assert!(!path.exists());
    }

    /// Formats a number like the SVG writer does, for attribute checks
    fn number(value: f64) -> String {
        let mut text = format!("{value:.3}");
        while text.ends_with('0') {
            text.pop();
        }
        if text.ends_with('.') {
            text.pop();
        }
        if text == "-0" {
            "0".to_string()
        } else {
            text
        }
    }
}
