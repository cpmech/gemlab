use super::draw::canvas2d::{curve_commands, CurveCommand};
use super::{CellId, Mesh, PointId};
use crate::shapes::GeoKind;
use crate::StrError;
use plotpy::{Canvas, PolyCode};

impl Mesh {
    /// Draws the boundaries of a single cell by using the associated Lin type
    ///
    /// # Input
    ///
    /// * `canvas` -- where to draw the cell
    /// * `cell_id` -- the ID of the cell
    /// * `pads` -- an access to a map of Scratchpads (exploiting memoization)
    #[rustfmt::skip]
    pub(crate) fn draw_cell(&self, canvas: &mut Canvas, cell_id: CellId) -> Result<(), StrError> {
        if cell_id >= self.cells.len() {
            return Err("cell_id is out-of-range");
        }
        let cell_kind = self.cells[cell_id].kind;
        let ii = &self.cells[cell_id].points;
        match cell_kind {
            // Lin
            GeoKind::Lin2 => {
                self.add_curve(canvas, cell_kind, ii, true, true);
            }
            GeoKind::Lin3 => {
                self.add_curve(canvas, cell_kind, ii, true, true);
            }
            GeoKind::Lin4 => {
                self.add_curve(canvas, cell_kind, ii, true, true);
            }
            GeoKind::Lin5 => {
                self.add_curve(canvas, cell_kind, ii, true, true);
            }
            // Tri
            GeoKind::Tri3 => {
                self.add_curve(canvas, GeoKind::Lin2, &[ii[0], ii[1]], true, false);
                self.add_curve(canvas, GeoKind::Lin2, &[ii[1], ii[2]], false, false);
                self.add_curve(canvas, GeoKind::Lin2, &[ii[2], ii[0]], false, true);
            }
            GeoKind::Tri6 => {
                self.add_curve(canvas, GeoKind::Lin3, &[ii[0], ii[1], ii[3]], true, false);
                self.add_curve(canvas, GeoKind::Lin3, &[ii[1], ii[2], ii[4]], false, false);
                self.add_curve(canvas, GeoKind::Lin3, &[ii[2], ii[0], ii[5]], false, true);
            }
            GeoKind::Tri10 => {
                self.add_curve(canvas, GeoKind::Lin4, &[ii[0], ii[1], ii[3], ii[6]], true, false);
                self.add_curve(canvas, GeoKind::Lin4, &[ii[1], ii[2], ii[4], ii[7]], false, false);
                self.add_curve(canvas, GeoKind::Lin4, &[ii[2], ii[0], ii[5], ii[8]], false, true);
            }
            GeoKind::Tri15 => {
                self.add_curve(canvas, GeoKind::Lin5, &[ii[0], ii[1], ii[3], ii[6], ii[7]], true, false);
                self.add_curve(canvas, GeoKind::Lin5, &[ii[1], ii[2], ii[4], ii[8], ii[9]], false, false);
                self.add_curve(canvas, GeoKind::Lin5, &[ii[2], ii[0], ii[5], ii[10], ii[11]], false, true);
            }
            // Qua
            GeoKind::Qua4 => {
                self.add_curve(canvas, GeoKind::Lin2, &[ii[0], ii[1]], true, false);
                self.add_curve(canvas, GeoKind::Lin2, &[ii[1], ii[2]], false, false);
                self.add_curve(canvas, GeoKind::Lin2, &[ii[2], ii[3]], false, false);
                self.add_curve(canvas, GeoKind::Lin2, &[ii[3], ii[0]], false, true);
            }
            GeoKind::Qua8 => {
                self.add_curve(canvas, GeoKind::Lin3, &[ii[0], ii[1], ii[4]], true, false);
                self.add_curve(canvas, GeoKind::Lin3, &[ii[1], ii[2], ii[5]], false, false);
                self.add_curve(canvas, GeoKind::Lin3, &[ii[2], ii[3], ii[6]], false, false);
                self.add_curve(canvas, GeoKind::Lin3, &[ii[3], ii[0], ii[7]], false, true);
            }
            GeoKind::Qua9 => {
                self.add_curve(canvas, GeoKind::Lin3, &[ii[0], ii[1], ii[4]], true, false);
                self.add_curve(canvas, GeoKind::Lin3, &[ii[1], ii[2], ii[5]], false, false);
                self.add_curve(canvas, GeoKind::Lin3, &[ii[2], ii[3], ii[6]], false, false);
                self.add_curve(canvas, GeoKind::Lin3, &[ii[3], ii[0], ii[7]], false, true);
            }
            GeoKind::Qua12 => {
                self.add_curve(canvas, GeoKind::Lin4, &[ii[0], ii[1], ii[4], ii[8]], true, false);
                self.add_curve(canvas, GeoKind::Lin4, &[ii[1], ii[2], ii[5], ii[9]], false, false);
                self.add_curve(canvas, GeoKind::Lin4, &[ii[2], ii[3], ii[6], ii[10]], false, false);
                self.add_curve(canvas, GeoKind::Lin4, &[ii[3], ii[0], ii[7], ii[11]], false, true);
            }
            GeoKind::Qua16 => {
                self.add_curve(canvas, GeoKind::Lin4, &[ii[0], ii[1], ii[4], ii[8]], true, false);
                self.add_curve(canvas, GeoKind::Lin4, &[ii[1], ii[2], ii[5], ii[9]], false, false);
                self.add_curve(canvas, GeoKind::Lin4, &[ii[2], ii[3], ii[6], ii[10]], false, false);
                self.add_curve(canvas, GeoKind::Lin4, &[ii[3], ii[0], ii[7], ii[11]], false, true);
            }
            GeoKind::Qua17 => {
                self.add_curve(canvas, GeoKind::Lin5, &[ii[0], ii[1], ii[4], ii[9], ii[10]], true, false);
                self.add_curve(canvas, GeoKind::Lin5, &[ii[1], ii[2], ii[5], ii[11], ii[12]], false, false);
                self.add_curve(canvas, GeoKind::Lin5, &[ii[2], ii[3], ii[6], ii[13], ii[14]], false, false);
                self.add_curve(canvas, GeoKind::Lin5, &[ii[3], ii[0], ii[7], ii[15], ii[16]], false, true);
            }
            // Tet
            GeoKind::Tet4 => {
                for e in 0..cell_kind.nedge() {
                    let a = cell_kind.edge_node_id(e, 0);
                    let b = cell_kind.edge_node_id(e, 1);
                    self.add_curve(canvas, GeoKind::Lin2, &[ii[a], ii[b]], true, true);
                }
            }
            GeoKind::Tet10 => {
                for e in 0..cell_kind.nedge() {
                    let a = cell_kind.edge_node_id(e, 0);
                    let b = cell_kind.edge_node_id(e, 1);
                    let c = cell_kind.edge_node_id(e, 2);
                    self.add_curve(canvas, GeoKind::Lin3, &[ii[a], ii[b], ii[c]], true, true);
                }
            }
            GeoKind::Tet20 => {
                for e in 0..cell_kind.nedge() {
                    let a = cell_kind.edge_node_id(e, 0);
                    let b = cell_kind.edge_node_id(e, 1);
                    let c = cell_kind.edge_node_id(e, 2);
                    let d = cell_kind.edge_node_id(e, 3);
                    self.add_curve(canvas, GeoKind::Lin4, &[ii[a], ii[b], ii[c], ii[d]], true, true);
                }
            }
            // Hex
            GeoKind::Hex8 => {
                for e in 0..cell_kind.nedge() {
                    let a = cell_kind.edge_node_id(e, 0);
                    let b = cell_kind.edge_node_id(e, 1);
                    self.add_curve(canvas, GeoKind::Lin2, &[ii[a], ii[b]], true, true);
                }
            }
            GeoKind::Hex20 => {
                for e in 0..cell_kind.nedge() {
                    let a = cell_kind.edge_node_id(e, 0);
                    let b = cell_kind.edge_node_id(e, 1);
                    let c = cell_kind.edge_node_id(e, 2);
                    self.add_curve(canvas, GeoKind::Lin3, &[ii[a], ii[b], ii[c]], true, true);
                }
            }
            GeoKind::Hex32 => {
                for e in 0..cell_kind.nedge() {
                    let a = cell_kind.edge_node_id(e, 0);
                    let b = cell_kind.edge_node_id(e, 1);
                    let c = cell_kind.edge_node_id(e, 2);
                    let d = cell_kind.edge_node_id(e, 3);
                    self.add_curve(canvas, GeoKind::Lin4, &[ii[a], ii[b], ii[c], ii[d]], true, true);
                }
            }
        }
        Ok(())
    }

    /// Adds a Polyline or Bezier curve to the canvas
    ///
    /// # Input
    ///
    /// * `canvas` -- the canvas
    /// * `lin_kind` -- the type of line
    /// * `lin_points` -- the id of points of the line
    /// * `begin` -- a flag telling to begin the polyline/Bezier
    /// * `end` -- a flag telling to stop the polyline/Bezier
    fn add_curve(&self, canvas: &mut Canvas, lin_kind: GeoKind, lin_points: &[PointId], begin: bool, end: bool) {
        let pp = &self.points;
        let ii = lin_points;
        if self.ndim == 2 {
            let points: Vec<[f64; 2]> = ii.iter().map(|&id| [pp[id].coords[0], pp[id].coords[1]]).collect();
            let commands = curve_commands(&points, lin_kind);
            if commands.is_empty() {
                panic!("INTERNAL ERROR: lin_kind is not Lin");
            }
            if begin {
                canvas.polycurve_begin();
            }
            for (index, command) in commands.into_iter().enumerate() {
                if index == 0 && !begin {
                    continue;
                }
                match command {
                    CurveCommand::Move(p) => {
                        canvas.polycurve_add(p[0], p[1], PolyCode::MoveTo);
                    }
                    CurveCommand::Line(p) => {
                        canvas.polycurve_add(p[0], p[1], PolyCode::LineTo);
                    }
                    CurveCommand::Quadratic { ctrl, end } => {
                        canvas.polycurve_add(ctrl[0], ctrl[1], PolyCode::Curve3).polycurve_add(
                            end[0],
                            end[1],
                            PolyCode::Curve3,
                        );
                    }
                    CurveCommand::Cubic { ctrl1, ctrl2, end } => {
                        canvas
                            .polycurve_add(ctrl1[0], ctrl1[1], PolyCode::Curve4)
                            .polycurve_add(ctrl2[0], ctrl2[1], PolyCode::Curve4)
                            .polycurve_add(end[0], end[1], PolyCode::Curve4);
                    }
                }
            }
            if end {
                canvas.polycurve_end(false);
            }
        } else {
            match lin_kind {
                GeoKind::Lin2 => {
                    if begin {
                        canvas.polyline_3d_begin();
                        canvas.polyline_3d_add(pp[ii[0]].coords[0], pp[ii[0]].coords[1], pp[ii[0]].coords[2]);
                    }
                    canvas.polyline_3d_add(pp[ii[1]].coords[0], pp[ii[1]].coords[1], pp[ii[1]].coords[2]);
                    if end {
                        canvas.polyline_3d_end();
                    }
                }
                GeoKind::Lin3 => {
                    if begin {
                        canvas.polyline_3d_begin();
                        canvas.polyline_3d_add(pp[ii[0]].coords[0], pp[ii[0]].coords[1], pp[ii[0]].coords[2]);
                    }
                    canvas
                        .polyline_3d_add(pp[ii[2]].coords[0], pp[ii[2]].coords[1], pp[ii[2]].coords[2])
                        .polyline_3d_add(pp[ii[1]].coords[0], pp[ii[1]].coords[1], pp[ii[1]].coords[2]);
                    if end {
                        canvas.polyline_3d_end();
                    }
                }
                GeoKind::Lin4 => {
                    if begin {
                        canvas.polyline_3d_begin();
                        canvas.polyline_3d_add(pp[ii[0]].coords[0], pp[ii[0]].coords[1], pp[ii[0]].coords[2]);
                    }
                    canvas
                        .polyline_3d_add(pp[ii[2]].coords[0], pp[ii[2]].coords[1], pp[ii[2]].coords[2])
                        .polyline_3d_add(pp[ii[3]].coords[0], pp[ii[3]].coords[1], pp[ii[3]].coords[2])
                        .polyline_3d_add(pp[ii[1]].coords[0], pp[ii[1]].coords[1], pp[ii[1]].coords[2]);
                    if end {
                        canvas.polyline_3d_end();
                    }
                }
                GeoKind::Lin5 => {
                    if begin {
                        canvas.polyline_3d_begin();
                        canvas.polyline_3d_add(pp[ii[0]].coords[0], pp[ii[0]].coords[1], pp[ii[0]].coords[2]);
                    }
                    canvas
                        .polyline_3d_add(pp[ii[3]].coords[0], pp[ii[3]].coords[1], pp[ii[3]].coords[2])
                        .polyline_3d_add(pp[ii[2]].coords[0], pp[ii[2]].coords[1], pp[ii[2]].coords[2])
                        .polyline_3d_add(pp[ii[4]].coords[0], pp[ii[4]].coords[1], pp[ii[4]].coords[2])
                        .polyline_3d_add(pp[ii[1]].coords[0], pp[ii[1]].coords[1], pp[ii[1]].coords[2]);
                    if end {
                        canvas.polyline_3d_end();
                    }
                }
                _ => panic!("INTERNAL ERROR: lin_kind is not Lin"),
            }
        }
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use crate::mesh::Samples;
    use crate::shapes::GeoKind;
    use plotpy::Canvas;

    #[test]
    #[should_panic(expected = "INTERNAL ERROR: lin_kind is not Lin")]
    fn add_curve_catches_errors() {
        let mesh = Samples::one_lin2();
        let mut canvas = Canvas::new();
        mesh.add_curve(&mut canvas, GeoKind::Tri3, &[], true, true);
    }

    #[test]
    fn draw_cell_2d_covers_all_curve_kinds() {
        for mesh in [Samples::lin_cells(), Samples::tri_cells(), Samples::qua_cells()] {
            let mut canvas = Canvas::new();
            for cell_id in 0..mesh.cells.len() {
                mesh.draw_cell(&mut canvas, cell_id).unwrap();
            }
        }
    }

    #[test]
    fn draw_cell_catches_out_of_range_ids() {
        let mesh = Samples::one_lin2();
        let mut canvas = Canvas::new();
        assert_eq!(mesh.draw_cell(&mut canvas, 1).err(), Some("cell_id is out-of-range"));
    }
}
