use super::draw::canvas2d::{draw_cell_outline, edge_path, lin_cell_stroke};
use super::draw::{Camera3D, Canvas, Layout, Stroke};
use super::{CellId, Mesh};
use crate::StrError;

impl Mesh {
    /// Draws the boundaries of a single cell on a 2D canvas
    ///
    /// # Input
    ///
    /// * `canvas` -- where to draw the cell
    /// * `layout` -- maps the model coordinates to page pixels
    /// * `cell_id` -- the ID of the cell
    #[allow(dead_code)]
    pub(crate) fn draw_cell(&self, canvas: &mut Canvas, layout: &Layout, cell_id: CellId) -> Result<(), StrError> {
        if cell_id >= self.cells.len() {
            return Err("cell_id is out-of-range");
        }
        let stroke = lin_cell_stroke(super::draw::Style2D::Diagnostic);
        draw_cell_outline(self, cell_id, layout, &stroke, None, canvas);
        Ok(())
    }

    /// Draws the boundaries of a single cell on a 3D canvas
    ///
    /// # Input
    ///
    /// * `canvas` -- where to draw the cell
    /// * `camera` -- projects the model coordinates to page pixels
    /// * `stroke` -- color and width of the cell edges
    /// * `cell_id` -- the ID of the cell
    #[allow(dead_code)]
    pub(crate) fn draw_cell_3d(
        &self,
        canvas: &mut Canvas,
        camera: &Camera3D,
        stroke: &Stroke,
        cell_id: CellId,
    ) -> Result<(), StrError> {
        if cell_id >= self.cells.len() {
            return Err("cell_id is out-of-range");
        }
        let cell = &self.cells[cell_id];
        let kind = cell.kind;
        let map_point = |id: usize| {
            let x = &self.points[id].coords;
            camera.map([x[0], x[1], x[2]])
        };

        // one-dimensional cells are a single open edge
        if kind.ndim() == 1 {
            let points: Vec<[f64; 2]> = cell.points.iter().map(|&id| map_point(id)).collect();
            edge_path(&points, kind, canvas, stroke);
            return Ok(());
        }

        // two- and three-dimensional cells keep their natural edges
        let Some(edge_kind) = kind.edge_kind() else {
            return Ok(());
        };
        for e in 0..kind.nedge() {
            let mut points = Vec::with_capacity(kind.edge_nnode());
            for i in 0..kind.edge_nnode() {
                let id = cell.points[kind.edge_node_id(e, i)];
                points.push(map_point(id));
            }
            edge_path(&points, edge_kind, canvas, stroke);
        }
        Ok(())
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use crate::mesh::draw::{Camera3D, Canvas, Layout, Stroke};
    use crate::mesh::Samples;
    use crate::shapes::GeoKind;

    fn layout() -> Layout {
        Layout::new((800.0, 600.0), (-0.1, 1.1, -0.1, 1.1), false)
    }

    #[test]
    fn draw_cell_2d_covers_all_curve_kinds() {
        for mesh in [Samples::lin_cells(), Samples::tri_cells(), Samples::qua_cells()] {
            let mut canvas = Canvas::new(800.0, 600.0);
            for cell_id in 0..mesh.cells.len() {
                mesh.draw_cell(&mut canvas, &layout(), cell_id).unwrap();
            }
        }
    }

    #[test]
    fn draw_cell_3d_covers_all_edge_kinds() {
        for mesh in [Samples::tet_cells(), Samples::hex_cells(), Samples::lin_cells_3d()] {
            let mut camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
            let points: Vec<[f64; 3]> = mesh
                .points
                .iter()
                .map(|p| [p.coords[0], p.coords[1], p.coords[2]])
                .collect();
            camera.fit_to_canvas(&points, 800.0, 600.0, 36.0, false, 0.1);
            let mut canvas = Canvas::new(800.0, 600.0);
            for cell_id in 0..mesh.cells.len() {
                mesh.draw_cell_3d(&mut canvas, &camera, &Stroke::hairline(), cell_id)
                    .unwrap();
            }
            let svg = canvas.finish();
            assert!(svg.contains("<path"), "the cell edges are missing");
        }
    }

    #[test]
    fn draw_cell_catches_out_of_range_ids() {
        let mesh = Samples::one_lin2();
        let mut canvas = Canvas::new(800.0, 600.0);
        assert_eq!(
            mesh.draw_cell(&mut canvas, &layout(), 1).err(),
            Some("cell_id is out-of-range")
        );
        let camera = Camera3D::new(0.0, 0.0);
        assert_eq!(
            mesh.draw_cell_3d(&mut canvas, &camera, &Stroke::hairline(), 1).err(),
            Some("cell_id is out-of-range")
        );
    }

    #[test]
    fn draw_cell_2d_handles_non_cell_edges() {
        // a Lin cell is drawn as an open edge, while shells keep their edges
        let mesh = Samples::one_lin2();
        let mut canvas = Canvas::new(800.0, 600.0);
        mesh.draw_cell(&mut canvas, &layout(), 0).unwrap();
        assert!(canvas.finish().contains("<path"));
        assert_eq!(mesh.cells[0].kind, GeoKind::Lin2);
    }
}
