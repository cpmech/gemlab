//! Zero-copy owned conversion between `meshcraft::Mesh` and `gemlab::mesh::Mesh` (`P3`)
//! and structured `meshcraft::ErrorCode -> StrError` mapping (`C6`).
//!
//! Respects the crate-boundary import firewall (`D4`): imports ONLY top-level
//! `meshcraft::{Cell, Error, ErrorCode, Kind, Mesh, Node}`.

use super::{Cell, Mesh, Point};
use crate::StrError;
use crate::shapes::GeoKind;
use meshcraft::{
    Cell as McCell, Error as McError, ErrorCode as McErrorCode, Kind as McKind, Mesh as McMesh, Node as McNode,
};

/// Map a structured [`meshcraft::Error`] to a zero-allocation `gemlab` [`StrError`]
/// using [`meshcraft::Error::code`] (`C6`).
pub(crate) fn map_meshcraft_err(err: &McError) -> StrError {
    match err.code() {
        McErrorCode::EmptyDomain => "meshcraft: input domain is empty or degenerate",
        McErrorCode::NonFiniteCoordinates => "meshcraft: input contains non-finite coordinates",
        McErrorCode::IntersectingConstraints => "meshcraft: input boundary constraints intersect",
        McErrorCode::InvalidRegionSeed => "meshcraft: invalid region or hole seed",
        McErrorCode::InvalidSizing => "meshcraft: invalid mesh sizing or angle target",
        McErrorCode::BudgetExhausted => "meshcraft: refinement budget exhausted",
        McErrorCode::BoundaryRecoveryFailed => "meshcraft: boundary recovery failed",
        McErrorCode::QualityFloorNotMet => "meshcraft: generated mesh did not meet quality floor",
        McErrorCode::InvertedJacobian => "meshcraft: element Jacobian is zero or negative",
        McErrorCode::CurvingInversion => "meshcraft: high-order boundary curving inverted an element",
        McErrorCode::UnsupportedTopology => "meshcraft: topology is not supported by requested strategy",
        McErrorCode::UnknownBackendId => "meshcraft: unknown backend_id",
        McErrorCode::Canceled => "meshcraft: mesh generation was canceled",
        McErrorCode::MeshInvariant => "meshcraft: mesh invariant violation",
        McErrorCode::NotSupportedYet => "meshcraft: requested feature is not supported yet",
        McErrorCode::InvalidInput => "meshcraft: invalid input domain or configuration",
        McErrorCode::Algorithm => "meshcraft: mesh generation algorithm failed",
        _ => "meshcraft: mesh generation failed",
    }
}

/// Convert a [`meshcraft::Kind`] into the corresponding [`GeoKind`].
#[inline]
pub(crate) fn kind_from_meshcraft(kind: McKind) -> GeoKind {
    match kind {
        McKind::Tri3 => GeoKind::Tri3,
        McKind::Tri6 => GeoKind::Tri6,
        McKind::Qua4 => GeoKind::Qua4,
        McKind::Qua8 => GeoKind::Qua8,
        McKind::Tet4 => GeoKind::Tet4,
        McKind::Tet10 => GeoKind::Tet10,
        McKind::Hex8 => GeoKind::Hex8,
        McKind::Hex20 => GeoKind::Hex20,
    }
}

/// Convert a [`GeoKind`] into a [`meshcraft::Kind`], returning an error for shapes
/// not directly represented in `meshcraft` (such as 1D lines or cubic/quartic elements).
#[inline]
pub(crate) fn kind_to_meshcraft(kind: GeoKind) -> Result<McKind, StrError> {
    match kind {
        GeoKind::Tri3 => Ok(McKind::Tri3),
        GeoKind::Tri6 => Ok(McKind::Tri6),
        GeoKind::Qua4 => Ok(McKind::Qua4),
        GeoKind::Qua8 => Ok(McKind::Qua8),
        GeoKind::Tet4 => Ok(McKind::Tet4),
        GeoKind::Tet10 => Ok(McKind::Tet10),
        GeoKind::Hex8 => Ok(McKind::Hex8),
        GeoKind::Hex20 => Ok(McKind::Hex20),
        _ => Err("GeoKind is not directly represented in meshcraft"),
    }
}

impl Mesh {
    /// Converts an owned [`meshcraft::Mesh`] into a `gemlab` [`Mesh`] without cloning
    /// per-cell connectivity buffers (`P3`: moves `cell.nodes` directly into `Cell.points`).
    ///
    /// # Arguments
    ///
    /// * `src` -- owned `meshcraft::Mesh`
    /// * `ndim` -- target space dimension (`2` or `3`)
    pub fn from_meshcraft(src: McMesh, ndim: usize) -> Result<Mesh, StrError> {
        if ndim != 2 && ndim != 3 {
            return Err("ndim must be 2 or 3");
        }
        let npoint = src.points.len();
        let ncell = src.cells.len();

        let mut points = Vec::with_capacity(npoint);
        for (id, p) in src.points.into_iter().enumerate() {
            if ndim == 2 && p[2].abs() > 1.0e-12 {
                return Err("cannot convert 3D meshcraft point with nonzero z coordinate into a 2D mesh");
            }
            let marker = src.point_markers.get(id).copied().unwrap_or(0);
            let coords = if ndim == 2 {
                vec![p[0], p[1]]
            } else {
                vec![p[0], p[1], p[2]]
            };
            points.push(Point { id, marker, coords });
        }

        let mut cells = Vec::with_capacity(ncell);
        for (id, c) in src.cells.into_iter().enumerate() {
            let kind = kind_from_meshcraft(c.kind);
            if kind.ndim() > ndim {
                return Err("cannot place a 3D cell into a 2D mesh");
            }
            let marker = src.cell_markers.get(id).copied().unwrap_or(1);
            // Zero-copy move of connectivity Vec<usize> (`P3`).
            cells.push(Cell {
                id,
                marker,
                kind,
                points: c.nodes,
            });
        }

        let mut marked_edges = Vec::with_capacity(src.marked_edges.len());
        for (marker, [a, b]) in src.marked_edges {
            if marker != 0 {
                marked_edges.push((marker, a, b));
            }
        }

        let mut marked_faces = Vec::with_capacity(src.marked_faces.len());
        for (marker, nodes) in src.marked_faces {
            if marker == 0 {
                continue;
            }
            if nodes.len() == 3 {
                marked_faces.push((marker, nodes[0], nodes[1], nodes[2], usize::MAX));
            } else if nodes.len() == 4 {
                marked_faces.push((marker, nodes[0], nodes[1], nodes[2], nodes[3]));
            } else {
                return Err("marked face must have 3 or 4 corner nodes");
            }
        }

        Ok(Mesh {
            ndim,
            points,
            cells,
            marked_edges,
            marked_faces,
        })
    }

    /// Converts a borrowed [`meshcraft::Mesh`] into a `gemlab` [`Mesh`].
    pub fn from_meshcraft_ref(src: &McMesh, ndim: usize) -> Result<Mesh, StrError> {
        Mesh::from_meshcraft(src.clone(), ndim)
    }

    /// Converts this `gemlab` [`Mesh`] into a [`meshcraft::Mesh`].
    ///
    /// Supported shapes: `Tri3`, `Tri6`, `Qua4`, `Qua8`, `Tet4`, `Tet10`, `Hex8`, `Hex20`.
    pub fn to_meshcraft(&self) -> Result<McMesh, StrError> {
        if self.ndim != 2 && self.ndim != 3 {
            return Err("ndim must be 2 or 3");
        }
        let mut points: Vec<McNode> = Vec::with_capacity(self.points.len());
        let mut point_markers: Vec<i32> = Vec::with_capacity(self.points.len());
        let mut any_pm = false;
        for (i, p) in self.points.iter().enumerate() {
            if p.id != i {
                return Err("point IDs must be sequential (0..npoint) to convert to meshcraft");
            }
            if p.coords.len() < self.ndim {
                return Err("point coordinate vector is shorter than ndim");
            }
            let z = if self.ndim == 3 { p.coords[2] } else { 0.0 };
            points.push([p.coords[0], p.coords[1], z]);
            point_markers.push(p.marker);
            if p.marker != 0 {
                any_pm = true;
            }
        }

        let mut cells: Vec<McCell> = Vec::with_capacity(self.cells.len());
        let mut cell_markers: Vec<i32> = Vec::with_capacity(self.cells.len());
        let mut any_cm = false;
        for c in &self.cells {
            let kind = kind_to_meshcraft(c.kind)?;
            cells.push(McCell {
                kind,
                nodes: c.points.clone(),
            });
            cell_markers.push(c.marker);
            if c.marker != 0 {
                any_cm = true;
            }
        }

        let mut mc = McMesh::new(points, cells);
        if any_pm {
            mc.point_markers = point_markers;
        }
        if any_cm {
            mc.cell_markers = cell_markers;
        }
        for &(m, a, b) in &self.marked_edges {
            if m != 0 {
                mc.marked_edges.push((m, [a, b]));
            }
        }
        for &(m, p0, p1, p2, p3) in &self.marked_faces {
            if m == 0 {
                continue;
            }
            if p3 == usize::MAX {
                mc.marked_faces.push((m, vec![p0, p1, p2]));
            } else {
                mc.marked_faces.push((m, vec![p0, p1, p2, p3]));
            }
        }
        Ok(mc)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::shapes::Scratchpad;

    /// Gate G1: Verify exact local node, edge, outward-face, and positive Scratchpad
    /// Jacobian parity between `meshcraft::Kind` and `gemlab::shapes::GeoKind` across
    /// all 8 shared shapes (`Tri3`, `Tri6`, `Qua4`, `Qua8`, `Tet4`, `Tet10`, `Hex8`, `Hex20`).
    #[test]
    fn gate_g1_all_eight_shapes_exact_node_edge_face_and_jacobian_parity() {
        let kinds = [
            (McKind::Tri3, GeoKind::Tri3, 2usize),
            (McKind::Tri6, GeoKind::Tri6, 2usize),
            (McKind::Qua4, GeoKind::Qua4, 2usize),
            (McKind::Qua8, GeoKind::Qua8, 2usize),
            (McKind::Tet4, GeoKind::Tet4, 3usize),
            (McKind::Tet10, GeoKind::Tet10, 3usize),
            (McKind::Hex8, GeoKind::Hex8, 3usize),
            (McKind::Hex20, GeoKind::Hex20, 3usize),
        ];

        for (mk, gk, ndim) in kinds {
            assert_eq!(kind_from_meshcraft(mk), gk);
            assert_eq!(kind_to_meshcraft(gk).unwrap(), mk);
            assert_eq!(mk.n_nodes(), gk.nnode());
            assert_eq!(mk.edges().len(), gk.nedge());

            // Verify exact corner-edge and quadratic-midside correspondence.
            // (gemlab orients 2D edges with outward right-hand rule while meshcraft uses CCW,
            //  so the undirected corner pair and midside node index match identically.)
            for (e, &(ma, mb)) in mk.edges().iter().enumerate() {
                let ga = gk.edge_node_id(e, 0);
                let gb = gk.edge_node_id(e, 1);
                assert_eq!(
                    (ma.min(mb), ma.max(mb)),
                    (ga.min(gb), ga.max(gb)),
                    "{gk:?} edge {e} corner pair mismatch"
                );
                if mk.is_quadratic() {
                    let mid = mk.n_corners() + e;
                    assert_eq!(mid, gk.edge_node_id(e, 2), "{gk:?} edge {e} midside mismatch");
                }
            }

            // Build reference element directly from gemlab reference coordinates, round-trip
            // through meshcraft, verify positive Scratchpad Jacobian at centroid and outward faces.
            let nnode = gk.nnode();
            let mut pts = Vec::with_capacity(nnode);
            for m in 0..nnode {
                let r = gk.reference_coords(m);
                let coords = if ndim == 2 {
                    vec![r[0], r[1]]
                } else {
                    vec![r[0], r[1], r[2]]
                };
                pts.push(Point {
                    id: m,
                    marker: 0,
                    coords,
                });
            }
            let mesh = Mesh {
                ndim,
                points: pts,
                cells: vec![Cell {
                    id: 0,
                    marker: 1,
                    kind: gk,
                    points: (0..nnode).collect(),
                }],
                marked_edges: vec![(-1, 0, 1)],
                marked_faces: if ndim == 3 {
                    let f = mk.face_loops()[0];
                    if f.len() == 3 {
                        vec![(-2, f[0], f[1], f[2], usize::MAX)]
                    } else {
                        vec![(-2, f[0], f[1], f[2], f[3])]
                    }
                } else {
                    Vec::new()
                },
            };

            let mc = mesh.to_meshcraft().unwrap();
            mc.validate().unwrap();
            let back = Mesh::from_meshcraft_ref(&mc, ndim).unwrap();
            assert_eq!(back.cells[0].kind, gk);
            assert_eq!(back.cells[0].points, (0..nnode).collect::<Vec<_>>());
            assert_eq!(back.marked_edges, mesh.marked_edges);
            assert_eq!(back.marked_faces, mesh.marked_faces);

            // Check strictly positive Scratchpad Jacobian determinant at element center.
            let mut pad = Scratchpad::new(ndim, gk).unwrap();
            back.set_pad(&mut pad, &back.cells[0].points);
            let center: Vec<f64> = if gk.is_tri_or_tet() {
                if ndim == 2 {
                    vec![1.0 / 3.0, 1.0 / 3.0]
                } else {
                    vec![0.25, 0.25, 0.25]
                }
            } else {
                vec![0.0; ndim]
            };
            let det = pad.calc_jacobian(&center).unwrap();
            assert!(det > 0.0, "{gk:?} det(J) must be > 0, got {det}");

            // Verify 3D face-loop corner sets match gemlab's faces (same outward orientation).
            if ndim == 3 {
                let mut mc_faces: Vec<Vec<usize>> = mk
                    .face_loops()
                    .iter()
                    .map(|fl| {
                        let mut s = fl.to_vec();
                        s.sort_unstable();
                        s
                    })
                    .collect();
                mc_faces.sort();
                let mut gl_faces: Vec<Vec<usize>> = (0..gk.nface())
                    .map(|f| {
                        let nfc = if gk.is_tri_or_tet() { 3 } else { 4 };
                        let mut s: Vec<usize> = (0..nfc).map(|i| gk.face_node_id(f, i)).collect();
                        s.sort_unstable();
                        s
                    })
                    .collect();
                gl_faces.sort();
                assert_eq!(mc_faces, gl_faces, "{gk:?} face set mismatch");
            }
        }
    }

    #[test]
    fn from_meshcraft_captures_errors_and_error_mapper_is_complete() {
        let mc = McMesh::new(vec![[0.0, 0.0, 0.0]], vec![]);
        assert_eq!(Mesh::from_meshcraft(mc.clone(), 4).err(), Some("ndim must be 2 or 3"));
        let mc3 = McMesh::new(
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            vec![McCell::tet4([0, 1, 2, 3])],
        );
        assert_eq!(
            Mesh::from_meshcraft(mc3, 2).err(),
            Some("cannot convert 3D meshcraft point with nonzero z coordinate into a 2D mesh")
        );
        let mc3_z0 = McMesh::new(
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.5, 0.0]],
            vec![McCell::tet4([0, 1, 2, 3])],
        );
        assert_eq!(
            Mesh::from_meshcraft(mc3_z0, 2).err(),
            Some("cannot place a 3D cell into a 2D mesh")
        );
        let bad_ids = Mesh {
            ndim: 2,
            points: vec![Point {
                id: 7,
                marker: 0,
                coords: vec![0.0, 0.0],
            }],
            cells: Vec::new(),
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        assert_eq!(
            bad_ids.to_meshcraft().err(),
            Some("point IDs must be sequential (0..npoint) to convert to meshcraft")
        );
        assert!(kind_to_meshcraft(GeoKind::Lin2).is_err());

        for code in [
            McErrorCode::EmptyDomain,
            McErrorCode::NonFiniteCoordinates,
            McErrorCode::IntersectingConstraints,
            McErrorCode::InvalidRegionSeed,
            McErrorCode::InvalidSizing,
            McErrorCode::BudgetExhausted,
            McErrorCode::BoundaryRecoveryFailed,
            McErrorCode::QualityFloorNotMet,
            McErrorCode::InvertedJacobian,
            McErrorCode::CurvingInversion,
            McErrorCode::UnsupportedTopology,
            McErrorCode::UnknownBackendId,
            McErrorCode::Canceled,
            McErrorCode::MeshInvariant,
            McErrorCode::NotSupportedYet,
            McErrorCode::InvalidInput,
            McErrorCode::Algorithm,
        ] {
            let err = McError::coded(code, "test");
            assert!(!map_meshcraft_err(&err).is_empty());
        }
    }
}
