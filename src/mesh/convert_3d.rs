//! 3D mesh order elevation and conversion (`Tet4/10/20`, `Hex8/20/27/32`) via
//! isoparametric `Scratchpad` mapping (`C2`).
//!
//! Preserves and remaps `marked_edges` and `marked_faces` through the corner map,
//! propagates boundary/interface markers onto newly inserted edge and face nodes
//! using `gemlab`'s marker priority (`-1 > -2 > -5 > -10`), and interpolates
//! curved surfaces faithfully when elevating from curved quadratic `Tet10`/`Hex20`.

use super::{Cell, Mesh, Point, PointId};
use crate::StrError;
use crate::shapes::{GeoClass, GeoKind, Scratchpad};
use russell_tensor::Tensor1;
use std::collections::HashMap;

#[inline]
fn merge_marker(cur: i32, cand: i32) -> i32 {
    if cand == 0 {
        cur
    } else if cur == 0 || cand > cur {
        cand
    } else {
        cur
    }
}

impl Mesh {
    /// Upgrades or downgrades a 3D tetrahedral or hexahedral mesh to `target`
    /// (for example `Tet10 -> Tet20` or `Hex20 -> Hex32`) using isoparametric
    /// [`Scratchpad`] interpolation (`C2`).
    ///
    /// # Notes
    ///
    /// 1. All cells must have the same [`GeoKind`] in [`GeoClass::Tet`] or [`GeoClass::Hex`].
    /// 2. `target` must belong to the same [`GeoClass`] as the source cells.
    /// 3. `marked_edges` and `marked_faces` are preserved and remapped to the new point IDs.
    /// 4. Newly inserted edge and face nodes inherit boundary markers with `gemlab`
    ///    priority (`-1 > -2 > -5 > -10`).
    pub fn convert_3d(&self, target: GeoKind) -> Result<Mesh, StrError> {
        if self.ndim != 3 {
            return Err("ndim must be equal to 3");
        }
        let ncell = self.cells.len();
        if ncell < 1 {
            return Err("the conversion requires at least one cell");
        }

        let source = self.cells[0].kind;
        let class = source.class();
        if class != GeoClass::Tet && class != GeoClass::Hex {
            return Err("source GeoClass must be Tet or Hex");
        }
        if target.class() != class {
            return Err("target class must equal the GeoClass of current cells");
        }
        if source == target {
            return Ok(self.clone());
        }

        let source_nnode = source.nnode();
        let target_nnode = target.nnode();
        let ncorner = if class == GeoClass::Tet { 4 } else { 8 };
        let nedge = target.nedge();
        let nface = target.nface();
        let target_edge_nnode = target.edge_nnode();
        let target_face_nnode = target.face_nnode();
        let face_ncorner = if class == GeoClass::Tet { 3 } else { 4 };

        // Classify each non-corner target local node `m`:
        // - EdgeNode(e, t_slot): lies on local edge `e` at fractional position `t` in (0, 1)
        // - FaceNode(f): lies strictly inside local face `f`
        // - CellInterior: strictly inside the cell
        #[derive(Clone, Copy)]
        enum LocalRole {
            Corner,
            Edge(usize, u8),
            Face(usize),
            Interior,
        }

        let mut roles = vec![LocalRole::Interior; target_nnode];
        for m in 0..ncorner {
            roles[m] = LocalRole::Corner;
        }
        for e in 0..nedge {
            let r0 = target.reference_coords(target.edge_node_id(e, 0));
            let r1 = target.reference_coords(target.edge_node_id(e, 1));
            let dr = [r1[0] - r0[0], r1[1] - r0[1], r1[2] - r0[2]];
            let len2 = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
            for i in 2..target_edge_nnode {
                let m = target.edge_node_id(e, i);
                let rm = target.reference_coords(m);
                let dm = [rm[0] - r0[0], rm[1] - r0[1], rm[2] - r0[2]];
                let t = ((dm[0] * dr[0] + dm[1] * dr[1] + dm[2] * dr[2]) / len2).clamp(0.0, 1.0);
                // Quantize to 12ths: exact for 1/2 (6), 1/3 (4), 2/3 (8), 1/4 (3), 3/4 (9).
                let slot = (t * 12.0).round() as u8;
                roles[m] = LocalRole::Edge(e, slot);
            }
        }
        for f in 0..nface {
            for i in face_ncorner..target_face_nnode {
                let m = target.face_node_id(f, i);
                if matches!(roles[m], LocalRole::Interior) {
                    roles[m] = LocalRole::Face(f);
                }
            }
        }

        // Build source edge -> marker and face -> marker lookups (using old corner IDs).
        let mut src_edge_markers: HashMap<(PointId, PointId), i32> = HashMap::new();
        for &(m, a, b) in &self.marked_edges {
            if m != 0 {
                let key = (a.min(b), a.max(b));
                src_edge_markers
                    .entry(key)
                    .and_modify(|cur| *cur = merge_marker(*cur, m))
                    .or_insert(m);
            }
        }
        let mut src_face_markers: HashMap<Vec<PointId>, i32> = HashMap::new();
        let mut src_face_edge_markers: HashMap<(PointId, PointId), i32> = HashMap::new();
        for &(m, p0, p1, p2, p3) in &self.marked_faces {
            if m == 0 {
                continue;
            }
            let corners_list: Vec<PointId> = if p3 == usize::MAX {
                vec![p0, p1, p2]
            } else {
                vec![p0, p1, p2, p3]
            };
            let mut key = corners_list.clone();
            key.sort_unstable();
            src_face_markers
                .entry(key)
                .and_modify(|cur| *cur = merge_marker(*cur, m))
                .or_insert(m);
            let k = corners_list.len();
            for i in 0..k {
                let a = corners_list[i];
                let b = corners_list[(i + 1) % k];
                let ekey = (a.min(b), a.max(b));
                src_face_edge_markers
                    .entry(ekey)
                    .and_modify(|cur| *cur = merge_marker(*cur, m))
                    .or_insert(m);
            }
        }

        // Also harvest existing source mid-edge markers (e.g., from Tet10/Hex20).
        if source.edge_nnode() > 2 {
            for cell in &self.cells {
                if cell.kind != source {
                    return Err("all cells must have the same GeoKind");
                }
                for e in 0..source.nedge() {
                    let c0 = cell.points[source.edge_node_id(e, 0)];
                    let c1 = cell.points[source.edge_node_id(e, 1)];
                    let ekey = (c0.min(c1), c0.max(c1));
                    for i in 2..source.edge_nnode() {
                        let p = cell.points[source.edge_node_id(e, i)];
                        let pm = self.points[p].marker;
                        if pm != 0 {
                            src_edge_markers
                                .entry(ekey)
                                .and_modify(|cur| *cur = merge_marker(*cur, pm))
                                .or_insert(pm);
                        }
                    }
                }
            }
        }

        let mut dest = Mesh {
            ndim: 3,
            points: Vec::new(),
            cells: Vec::with_capacity(ncell),
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };

        let mut pad = Scratchpad::new(3, source)?;
        let mut x = Tensor1::new();

        // Deduplication maps keyed by NEW corner IDs.
        let mut corner_map: HashMap<PointId, PointId> = HashMap::new();
        let mut edge_node_map: HashMap<(PointId, PointId, u8), PointId> = HashMap::new();
        let mut face_node_map: HashMap<Vec<PointId>, PointId> = HashMap::new();

        for (cell_id, src_cell) in self.cells.iter().enumerate() {
            if src_cell.kind != source {
                return Err("all cells must have the same GeoKind");
            }
            for m in 0..source_nnode {
                let p = src_cell.points[m];
                for j in 0..3 {
                    pad.set_xx(m, j, self.points[p].coords[j]);
                }
            }

            let mut new_nodes = vec![0usize; target_nnode];

            // 1. Corners.
            for m in 0..ncorner {
                let old_id = src_cell.points[m];
                let new_id = if let Some(&id) = corner_map.get(&old_id) {
                    id
                } else {
                    let id = dest.points.len();
                    dest.points.push(Point {
                        id,
                        marker: self.points[old_id].marker,
                        coords: self.points[old_id].coords.clone(),
                    });
                    corner_map.insert(old_id, id);
                    id
                };
                new_nodes[m] = new_id;
            }

            // 2. Edge, face, and cell-interior nodes.
            for m in ncorner..target_nnode {
                match roles[m] {
                    LocalRole::Corner => {}
                    LocalRole::Edge(e, slot) => {
                        let old_c0 = src_cell.points[target.edge_node_id(e, 0)];
                        let old_c1 = src_cell.points[target.edge_node_id(e, 1)];
                        let new_c0 = new_nodes[target.edge_node_id(e, 0)];
                        let new_c1 = new_nodes[target.edge_node_id(e, 1)];
                        let (ka, kb, canon_slot) = if new_c0 < new_c1 {
                            (new_c0, new_c1, slot)
                        } else {
                            (new_c1, new_c0, 12 - slot)
                        };
                        let new_id = if let Some(&id) = edge_node_map.get(&(ka, kb, canon_slot)) {
                            id
                        } else {
                            let old_ekey = (old_c0.min(old_c1), old_c0.max(old_c1));
                            let em = src_edge_markers.get(&old_ekey).copied().unwrap_or(0);
                            let marker = if em != 0 {
                                em
                            } else {
                                src_face_edge_markers.get(&old_ekey).copied().unwrap_or(0)
                            };
                            pad.calc_coords(&mut x, target.reference_coords(m))?;
                            let id = dest.points.len();
                            dest.points.push(Point {
                                id,
                                marker,
                                coords: vec![x.get(0), x.get(1), x.get(2)],
                            });
                            edge_node_map.insert((ka, kb, canon_slot), id);
                            id
                        };
                        new_nodes[m] = new_id;
                    }
                    LocalRole::Face(f) => {
                        let mut old_fkey = Vec::with_capacity(face_ncorner);
                        let mut new_fkey = Vec::with_capacity(face_ncorner);
                        for i in 0..face_ncorner {
                            let lm = target.face_node_id(f, i);
                            old_fkey.push(src_cell.points[lm]);
                            new_fkey.push(new_nodes[lm]);
                        }
                        old_fkey.sort_unstable();
                        new_fkey.sort_unstable();
                        let new_id = if let Some(&id) = face_node_map.get(&new_fkey) {
                            id
                        } else {
                            let marker = src_face_markers.get(&old_fkey).copied().unwrap_or(0);
                            pad.calc_coords(&mut x, target.reference_coords(m))?;
                            let id = dest.points.len();
                            dest.points.push(Point {
                                id,
                                marker,
                                coords: vec![x.get(0), x.get(1), x.get(2)],
                            });
                            face_node_map.insert(new_fkey, id);
                            id
                        };
                        new_nodes[m] = new_id;
                    }
                    LocalRole::Interior => {
                        pad.calc_coords(&mut x, target.reference_coords(m))?;
                        let id = dest.points.len();
                        dest.points.push(Point {
                            id,
                            marker: 0,
                            coords: vec![x.get(0), x.get(1), x.get(2)],
                        });
                        new_nodes[m] = id;
                    }
                }
            }

            dest.cells.push(Cell {
                id: cell_id,
                marker: src_cell.marker,
                kind: target,
                points: new_nodes,
            });
        }

        // Remap marked_edges and marked_faces through corner_map.
        for &(m, a, b) in &self.marked_edges {
            if let (Some(&na), Some(&nb)) = (corner_map.get(&a), corner_map.get(&b)) {
                dest.marked_edges.push((m, na, nb));
            }
        }
        for &(m, p0, p1, p2, p3) in &self.marked_faces {
            if let (Some(&n0), Some(&n1), Some(&n2)) = (corner_map.get(&p0), corner_map.get(&p1), corner_map.get(&p2)) {
                if p3 == usize::MAX {
                    dest.marked_faces.push((m, n0, n1, n2, usize::MAX));
                } else if let Some(&n3) = corner_map.get(&p3) {
                    dest.marked_faces.push((m, n0, n1, n2, n3));
                }
            }
        }

        Ok(dest)
    }
}

#[cfg(test)]
mod tests {
    use crate::mesh::{Cell, Mesh, Point, Samples};
    use crate::shapes::{GeoKind, Scratchpad};

    #[test]
    fn convert_3d_captures_errors() {
        let m2 = Samples::one_tri3();
        assert_eq!(m2.convert_3d(GeoKind::Tet10).err(), Some("ndim must be equal to 3"));
        let empty = Mesh {
            ndim: 3,
            points: Vec::new(),
            cells: Vec::new(),
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        assert_eq!(
            empty.convert_3d(GeoKind::Tet10).err(),
            Some("the conversion requires at least one cell")
        );
        let h8 = Samples::one_hex8();
        assert_eq!(
            h8.convert_3d(GeoKind::Tet10).err(),
            Some("target class must equal the GeoClass of current cells")
        );
    }

    #[test]
    fn convert_3d_tet10_to_tet20_and_hex20_to_hex32_preserve_markers_and_jacobians() {
        // Tet4 -> Tet10 -> Tet20 on a 2-tet mesh with marked face.
        let t4 = Mesh {
            ndim: 3,
            points: vec![
                Point {
                    id: 0,
                    marker: -1,
                    coords: vec![0.0, 0.0, 0.0],
                },
                Point {
                    id: 1,
                    marker: -2,
                    coords: vec![1.0, 0.0, 0.0],
                },
                Point {
                    id: 2,
                    marker: -3,
                    coords: vec![0.0, 1.0, 0.0],
                },
                Point {
                    id: 3,
                    marker: -4,
                    coords: vec![0.0, 0.0, 1.0],
                },
                Point {
                    id: 4,
                    marker: 0,
                    coords: vec![0.0, 0.0, -1.0],
                },
            ],
            cells: vec![
                Cell {
                    id: 0,
                    marker: 1,
                    kind: GeoKind::Tet4,
                    points: vec![0, 1, 2, 3],
                },
                Cell {
                    id: 1,
                    marker: 2,
                    kind: GeoKind::Tet4,
                    points: vec![0, 2, 1, 4],
                },
            ],
            marked_edges: vec![(-1, 0, 1)],
            marked_faces: vec![(-5, 0, 1, 2, usize::MAX)],
        };
        let t10 = t4.convert_3d(GeoKind::Tet10).unwrap();
        t10.check_all().unwrap();
        assert_eq!(t10.cells[0].kind, GeoKind::Tet10);
        assert_eq!(t10.marked_faces.len(), 1);
        assert_eq!(t10.marked_edges.len(), 1);

        let t20 = t10.convert_3d(GeoKind::Tet20).unwrap();
        t20.check_all().unwrap();
        assert_eq!(t20.cells[0].kind, GeoKind::Tet20);
        assert_eq!(t20.marked_faces.len(), 1);
        assert_eq!(t20.marked_edges.len(), 1);
        // Check Scratchpad Jacobian on every Tet20 cell.
        let mut pad = Scratchpad::new(3, GeoKind::Tet20).unwrap();
        for cell in &t20.cells {
            t20.set_pad(&mut pad, &cell.points);
            assert!(pad.calc_jacobian(&[0.25, 0.25, 0.25]).unwrap() > 0.0);
        }

        // Hex8 -> Hex20 -> Hex32 on a 2-hex mesh with marked face.
        let mut h8 = Samples::two_hex8();
        h8.marked_faces.push((-10, 0, 1, 5, 4));
        let expected_mf = h8.marked_faces.len();
        let h20 = h8.convert_3d(GeoKind::Hex20).unwrap();
        h20.check_all().unwrap();
        assert_eq!(h20.marked_faces.len(), expected_mf);

        let h32 = h20.convert_3d(GeoKind::Hex32).unwrap();
        h32.check_all().unwrap();
        assert_eq!(h32.cells[0].kind, GeoKind::Hex32);
        assert_eq!(h32.marked_faces.len(), expected_mf);
        let mut hpad = Scratchpad::new(3, GeoKind::Hex32).unwrap();
        for cell in &h32.cells {
            h32.set_pad(&mut hpad, &cell.points);
            assert!(hpad.calc_jacobian(&[0.0, 0.0, 0.0]).unwrap() > 0.0);
        }
    }
}
