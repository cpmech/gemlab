use gemlab::geometry::{Point2d, Triangle2d, in_tetrahedron, in_triangle};
use gemlab::graph::{GraphDir, GraphUnd};
use gemlab::integ::{self, CommonArgs, Gauss};
use gemlab::mesh::{
    At, Block, Blocks2d, Blocks3d, Cell, Constraint2d, Features, Mesh, Mesher, Point, Structured, join_meshes,
};
use gemlab::recovery::{get_extrap_matrix, get_points_coords};
use gemlab::shapes::{GeoCase, GeoKind, Scratchpad};
use gemlab::util::GridSearch;
use russell_lab::{Matrix, Vector, approx_eq, mat_approx_eq, vec_approx_eq};
use russell_tensor::{LinElasticity, Tensor1, Tensor2, Tensor4};
use std::collections::HashSet;

#[test]
fn tet10_and_tet20_features_and_marked_faces_work() {
    // Two Tet10 cells sharing interior face (0, 1, 2) with midside nodes (5, 6, 7):
    // Cell 0: corners (0, 1, 2, 3), Cell 1: corners (0, 2, 1, 4) -> 6 exterior faces total.
    let tet10_mesh = Mesh {
        ndim: 3,
        points: vec![
            Point {
                id: 0,
                marker: 0,
                coords: vec![0.0, 0.0, 0.0],
            },
            Point {
                id: 1,
                marker: 0,
                coords: vec![1.0, 0.0, 0.0],
            },
            Point {
                id: 2,
                marker: 0,
                coords: vec![0.0, 1.0, 0.0],
            },
            Point {
                id: 3,
                marker: 0,
                coords: vec![0.0, 0.0, 1.0],
            },
            Point {
                id: 4,
                marker: 0,
                coords: vec![0.0, 0.0, -1.0],
            },
            // Shared face midside nodes: (0,1), (1,2), (2,0)
            Point {
                id: 5,
                marker: 0,
                coords: vec![0.5, 0.0, 0.0],
            },
            Point {
                id: 6,
                marker: 0,
                coords: vec![0.5, 0.5, 0.0],
            },
            Point {
                id: 7,
                marker: 0,
                coords: vec![0.0, 0.5, 0.0],
            },
            // Cell 0 upper edges: (0,3), (1,3), (2,3)
            Point {
                id: 8,
                marker: 0,
                coords: vec![0.0, 0.0, 0.5],
            },
            Point {
                id: 9,
                marker: 0,
                coords: vec![0.5, 0.0, 0.5],
            },
            Point {
                id: 10,
                marker: 0,
                coords: vec![0.0, 0.5, 0.5],
            },
            // Cell 1 lower edges: (0,4), (2,4), (1,4)
            Point {
                id: 11,
                marker: 0,
                coords: vec![0.0, 0.0, -0.5],
            },
            Point {
                id: 12,
                marker: 0,
                coords: vec![0.0, 0.5, -0.5],
            },
            Point {
                id: 13,
                marker: 0,
                coords: vec![0.5, 0.0, -0.5],
            },
        ],
        cells: vec![
            Cell {
                id: 0,
                marker: 1,
                kind: GeoKind::Tet10,
                points: vec![0, 1, 2, 3, 5, 6, 7, 8, 9, 10],
            },
            Cell {
                id: 1,
                marker: 1,
                kind: GeoKind::Tet10,
                points: vec![0, 2, 1, 4, 7, 6, 5, 11, 12, 13],
            },
        ],
        marked_edges: Vec::new(),
        marked_faces: vec![(-10, 0, 1, 3, usize::MAX)],
    };
    tet10_mesh.check_all().unwrap();
    let feat10 = Features::new(&tet10_mesh, false);
    assert_eq!(
        feat10.faces.len(),
        6,
        "Tet10: expected 6 exterior faces (shared interior face must cancel)"
    );
    for (key, face) in &feat10.faces {
        assert_eq!(key.3, usize::MAX, "Tet10: triangular face key must end with usize::MAX");
        assert_eq!(face.key(), *key, "Tet10: Face::key() must match map key");
    }
    let marked: Vec<_> = feat10.faces.values().filter(|f| f.marker == -10).collect();
    assert_eq!(marked.len(), 1, "Tet10: marked exterior face must be preserved");

    // Also test real unstructured Tet10 and Tet20 quarter-ring 3D meshes
    for target in [GeoKind::Tet10, GeoKind::Tet20] {
        let mesh = Mesher::quarter_ring_3d(1.0, 2.0, 1.0, 2, 3, 1, target, None, false).unwrap();
        let features = Features::new(&mesh, false);
        assert!(!features.faces.is_empty());
        // With N cells, 4*N total faces = 2*N_int + N_ext => (4*N - N_ext) must be even and > 0
        let total_cell_faces = 4 * mesh.cells.len();
        assert!(
            features.faces.len() < total_cell_faces,
            "{target:?}: exterior faces must be strictly fewer than total cell faces"
        );
        assert_eq!(
            (total_cell_faces - features.faces.len()) % 2,
            0,
            "{target:?}: interior faces must cancel in pairs"
        );
        for (key, face) in &features.faces {
            assert_eq!(key.3, usize::MAX);
            assert_eq!(face.key(), *key);
        }
    }
}

#[test]
fn mesh_renumber_points_validates_and_remaps_marked_edges_and_faces() {
    let mut mesh = Mesh {
        ndim: 3,
        points: vec![
            Point {
                id: 0,
                marker: 0,
                coords: vec![0.0, 0.0, 0.0],
            },
            Point {
                id: 1,
                marker: 0,
                coords: vec![1.0, 0.0, 0.0],
            },
            Point {
                id: 2,
                marker: 0,
                coords: vec![0.0, 1.0, 0.0],
            },
            Point {
                id: 3,
                marker: 0,
                coords: vec![0.0, 0.0, 1.0],
            },
        ],
        cells: vec![Cell {
            id: 0,
            marker: 1,
            kind: GeoKind::Tet4,
            points: vec![0, 1, 2, 3],
        }],
        marked_edges: vec![(-1, 0, 1)],
        marked_faces: vec![(-2, 0, 1, 2, usize::MAX)],
    };

    // Invalid map (duplicate target) must return Err and leave mesh untouched
    let snapshot = mesh.clone();
    assert!(mesh.renumber_points(&[0, 0, 2, 3]).is_err());
    assert_eq!(mesh.points[0].coords, snapshot.points[0].coords);
    assert_eq!(mesh.points[1].coords, snapshot.points[1].coords);
    assert_eq!(mesh.cells[0].points, snapshot.cells[0].points);

    // Invalid map (out-of-bounds target) must also leave mesh untouched
    assert!(mesh.renumber_points(&[0, 1, 2, 9]).is_err());
    assert_eq!(mesh.points[3].coords, snapshot.points[3].coords);

    // Valid permutation reverses point ids: 0->3, 1->2, 2->1, 3->0
    mesh.renumber_points(&[3, 2, 1, 0]).unwrap();
    assert_eq!(mesh.marked_edges, vec![(-1, 3, 2)]);
    assert_eq!(mesh.marked_faces, vec![(-2, 3, 2, 1, usize::MAX)]);
    mesh.check_all().unwrap();
}

#[test]
fn join_meshes_preserves_triangular_marked_faces() {
    let a = Mesh {
        ndim: 3,
        points: vec![
            Point {
                id: 0,
                marker: 0,
                coords: vec![0.0, 0.0, 0.0],
            },
            Point {
                id: 1,
                marker: 0,
                coords: vec![1.0, 0.0, 0.0],
            },
            Point {
                id: 2,
                marker: 0,
                coords: vec![0.0, 1.0, 0.0],
            },
            Point {
                id: 3,
                marker: 0,
                coords: vec![0.0, 0.0, 1.0],
            },
        ],
        cells: vec![Cell {
            id: 0,
            marker: 1,
            kind: GeoKind::Tet4,
            points: vec![0, 1, 2, 3],
        }],
        marked_edges: Vec::new(),
        marked_faces: vec![(-1, 0, 1, 3, usize::MAX)],
    };
    let b = Mesh {
        ndim: 3,
        points: vec![
            Point {
                id: 0,
                marker: 0,
                coords: vec![0.0, 0.0, 0.0],
            },
            Point {
                id: 1,
                marker: 0,
                coords: vec![1.0, 0.0, 0.0],
            },
            Point {
                id: 2,
                marker: 0,
                coords: vec![0.0, 1.0, 0.0],
            },
            Point {
                id: 3,
                marker: 0,
                coords: vec![0.0, 0.0, -1.0],
            },
        ],
        cells: vec![Cell {
            id: 0,
            marker: 1,
            kind: GeoKind::Tet4,
            points: vec![0, 2, 1, 3],
        }],
        marked_edges: Vec::new(),
        marked_faces: vec![(-2, 0, 1, 3, usize::MAX)],
    };

    let joined = join_meshes(&[&a, &b]).unwrap();
    assert_eq!(joined.marked_faces.len(), 2);
    assert_eq!(joined.marked_faces[1].0, -2);
    assert_eq!(joined.marked_faces[1].4, usize::MAX);
    joined.check_all().unwrap();
}

#[test]
fn read_text_mesh_rejects_invalid_ndim_and_zero_sizes() {
    assert_eq!(
        Mesh::from_text("1 1 1 0 0\n0 0 0.0\n0 1 lin2 0 0\n").err(),
        Some("ndim must be 2 or 3")
    );
    assert_eq!(Mesh::from_text("4 0 0 0 0\n").err(), Some("ndim must be 2 or 3"));
    let empty = Mesh::from_text("2 0 0 0 0\n").unwrap();
    assert_eq!(empty.ndim, 2);
    assert!(empty.points.is_empty());
    assert!(empty.cells.is_empty());
}

#[test]
fn features_search_point_ids_applies_filter_to_xy_and_xyz() {
    let mesh2d = Structured::rectangle(0.0, None, 1.0, 1, 1, &[0.0, 1.0], &[1], &[1], GeoKind::Qua4, false).unwrap();
    let feat2d = Features::new(&mesh2d, false);
    assert_eq!(feat2d.search_point_ids(At::XY(0.0, 0.0), |_| true).unwrap().len(), 1);
    assert_eq!(
        feat2d.search_point_ids(At::XY(0.0, 0.0), |_| false).err(),
        Some("cannot find any point with given constraints/filter")
    );

    let mesh3d = Block::new(&[
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ])
    .unwrap()
    .subdivide(GeoKind::Hex8)
    .unwrap();
    let feat3d = Features::new(&mesh3d, false);
    assert_eq!(
        feat3d.search_point_ids(At::XYZ(0.0, 0.0, 0.0), |_| true).unwrap().len(),
        1
    );
    assert_eq!(
        feat3d.search_point_ids(At::XYZ(0.0, 0.0, 0.0), |_| false).err(),
        Some("cannot find any point with given constraints/filter")
    );
}

#[test]
fn structured_generators_handle_empty_single_and_invalid_inputs() {
    let empty2 = Blocks2d {
        points: Vec::new(),
        regions: Vec::new(),
        div_weights: Vec::new(),
        edge_constraints: Vec::new(),
        marked_edges: Vec::new(),
    };
    assert!(Structured::from_blocks_2d(&empty2, GeoKind::Qua4, false).is_err());

    let empty3 = Blocks3d {
        points: Vec::new(),
        regions: Vec::new(),
        div_weights: Vec::new(),
        face_constraints: Vec::new(),
        marked_edges: Vec::new(),
        marked_faces: Vec::new(),
    };
    assert!(Structured::from_blocks_3d(&empty3, GeoKind::Hex8, false).is_err());

    let single2 = Blocks2d {
        points: vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
        regions: vec![(1, 0, 1, 2, 3)],
        div_weights: Vec::new(),
        edge_constraints: Vec::new(),
        marked_edges: Vec::new(),
    };
    let m2 = Structured::from_blocks_2d(&single2, GeoKind::Qua4, true).unwrap();
    assert_eq!(m2.cells.len(), 4);

    let single3 = Blocks3d {
        points: vec![
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.0, 1.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
            (1.0, 0.0, 1.0),
            (1.0, 1.0, 1.0),
            (0.0, 1.0, 1.0),
        ],
        regions: vec![(1, 0, 1, 2, 3, 4, 5, 6, 7)],
        div_weights: Vec::new(),
        face_constraints: Vec::new(),
        marked_edges: Vec::new(),
        marked_faces: Vec::new(),
    };
    let m3 = Structured::from_blocks_3d(&single3, GeoKind::Hex8, true).unwrap();
    assert_eq!(m3.cells.len(), 8);

    // ny = 0 must return Err rather than panicking
    assert!(Structured::rectangle(0.0, None, 1.0, 1, 1, &[0.0, 1.0], &[0], &[1], GeoKind::Qua4, false).is_err());
}

#[test]
fn block_adjacent_constraints_preserve_curved_mid_edge_nodes() {
    // Single Qua8 cell with two adjacent circular-arc constraints sharing corner 1:
    // side 0 (bottom, 0->1): circle centered at (0.5, 2.0), radius = sqrt(0.25 + 4.0)
    // side 1 (right,  1->2): circle centered at (-1.0, 0.5), radius = sqrt(4.0 + 0.25)
    let r = f64::hypot(0.5, 2.0);
    let mut block = Block::new(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]).unwrap();
    block.set_ndiv(&[1, 1]).unwrap();
    block
        .set_edge_constraint(0, Some(Constraint2d::Circle(0.5, 2.0, r)))
        .unwrap();
    block
        .set_edge_constraint(1, Some(Constraint2d::Circle(-1.0, 0.5, r)))
        .unwrap();
    let mesh = block.subdivide(GeoKind::Qua8).unwrap();

    // Node 4 is the mid-edge node of edge 0 (0-1); node 5 is the mid-edge node of edge 1 (1-2).
    // Both must lie on their respective circles (not straightened to the flat chord!).
    let p4 = &mesh.points[mesh.cells[0].points[4]].coords;
    let p5 = &mesh.points[mesh.cells[0].points[5]].coords;
    approx_eq(f64::hypot(p4[0] - 0.5, p4[1] - 2.0), r, 1e-12);
    approx_eq(f64::hypot(p5[0] + 1.0, p5[1] - 0.5), r, 1e-12);
}

#[test]
fn recovery_single_point_extrap_and_class_validation() {
    for kind in [GeoKind::Lin3, GeoKind::Tri6, GeoKind::Qua8, GeoKind::Qua9] {
        let mut pad = Scratchpad::new(2, kind).unwrap();
        let gauss = Gauss::new_sized(kind.class(), 1).unwrap();
        let ee = get_extrap_matrix(&mut pad, &gauss).unwrap();
        assert_eq!(ee.dims(), (kind.nnode(), 1));
        for i in 0..kind.nnode() {
            approx_eq(ee.get(i, 0), 1.0, 1e-15);
        }
    }

    // Mismatched Gauss class returns Err instead of panicking
    let mut pad = Scratchpad::new(2, GeoKind::Qua4).unwrap();
    let tri_gauss = Gauss::new(GeoKind::Tri3);
    assert_eq!(
        get_extrap_matrix(&mut pad, &tri_gauss).err(),
        Some("gauss.class must be equal to pad.kind.class()")
    );
    assert_eq!(
        get_points_coords(&mut pad, &tri_gauss).err(),
        Some("gauss.class must be equal to pad.geo_kind.class()")
    );
}

#[test]
fn scratchpad_guards_and_approximate_ksi_fixes() {
    // Unset coords error on calc_normal_vector and triangulate
    let mut pad_line = Scratchpad::new(2, GeoKind::Lin2).unwrap();
    let mut un = Tensor1::new();
    assert_eq!(
        pad_line.calc_normal_vector(&mut un, &[0.0]).err(),
        Some("all components of the coordinates matrix must be set first")
    );
    let mut pad_tri = Scratchpad::new(2, GeoKind::Tri3).unwrap();
    assert_eq!(
        pad_tri.triangulate(|_, _, _, _| {}).err(),
        Some("all components of the coordinates matrix must be set first")
    );

    // approximate_ksi on unset coords does not clobber ksi with NaN
    let mut ksi = [0.25, 0.25];
    assert_eq!(
        pad_tri.approximate_ksi(&mut ksi, &Tensor1::new(), 5, 1e-12).err(),
        Some("all components of the coordinates matrix must be set first")
    );
    assert_eq!(ksi, [0.25, 0.25]);

    // approximate_ksi with nit_max = 1 converges in 1 Newton step on a linear triangle
    pad_tri.set_xx(0, 0, 1.0);
    pad_tri.set_xx(0, 1, 2.0);
    pad_tri.set_xx(1, 0, 4.0);
    pad_tri.set_xx(1, 1, 2.0);
    pad_tri.set_xx(2, 0, 2.0);
    pad_tri.set_xx(2, 1, 5.0);
    let x = Tensor1::from(&[2.25, 3.0, 0.0]);
    let nit = pad_tri.approximate_ksi(&mut ksi, &x, 1, 1e-12).unwrap();
    assert_eq!(nit, 1);
}

#[test]
#[should_panic(expected = "geo_ndim must be ≥ 1")]
fn geo_case_rejects_zero_geo_ndim() {
    let _ = GeoCase::new(0, 2);
}

#[test]
fn integ_3d_shell_and_mat10_alt_and_axisymmetric_guards() {
    // 3D Qua4 shell rectangle 2.0 x 3.0 in z = 5.0 plane (area = 6.0)
    let mut shell = Scratchpad::new(3, GeoKind::Qua4).unwrap();
    shell.set_xx(0, 0, 0.0);
    shell.set_xx(0, 1, 0.0);
    shell.set_xx(0, 2, 5.0);
    shell.set_xx(1, 0, 2.0);
    shell.set_xx(1, 1, 0.0);
    shell.set_xx(1, 2, 5.0);
    shell.set_xx(2, 0, 2.0);
    shell.set_xx(2, 1, 3.0);
    shell.set_xx(2, 2, 5.0);
    shell.set_xx(3, 0, 0.0);
    shell.set_xx(3, 1, 3.0);
    shell.set_xx(3, 2, 5.0);
    let gauss_q = Gauss::new(GeoKind::Qua4);

    let area = integ::scalar_field(&mut shell, &gauss_q, |_| Ok(1.0)).unwrap();
    approx_eq(area, 6.0, 1e-14);

    let mut a = Vector::new(4);
    let mut args = CommonArgs::new(&mut shell, &gauss_q);
    integ::vec_01_ns(&mut a, &mut args, |_, _| Ok(2.0)).unwrap();
    vec_approx_eq(&a, &[3.0, 3.0, 3.0, 3.0], 1e-14);

    let mut b = Vector::new(12);
    integ::vec_02_nv(&mut b, &mut args, |v, _, _| {
        v.set(0, 1.0);
        v.set(1, 2.0);
        v.set(2, 3.0);
        Ok(())
    })
    .unwrap();
    vec_approx_eq(&b, &[1.5, 3.0, 4.5, 1.5, 3.0, 4.5, 1.5, 3.0, 4.5, 1.5, 3.0, 4.5], 1e-14);

    // Axisymmetric flag in 3D returns Err
    args.axisymmetric = true;
    assert_eq!(
        integ::vec_01_ns(&mut a, &mut args, |_, _| Ok(1.0)).err(),
        Some("axisymmetric requires space_ndim = 2")
    );
    assert_eq!(
        integ::vec_02_nv(&mut b, &mut args, |_, _, _| Ok(())).err(),
        Some("axisymmetric requires space_ndim = 2")
    );

    // mat_05_btn rejects 3D shell pad_alt with 2D solid pad
    let mut pad2d = Scratchpad::new(2, GeoKind::Qua4).unwrap();
    pad2d.set_xx(0, 0, 1.0);
    pad2d.set_xx(0, 1, 0.0);
    pad2d.set_xx(1, 0, 2.0);
    pad2d.set_xx(1, 1, 0.0);
    pad2d.set_xx(2, 0, 2.0);
    pad2d.set_xx(2, 1, 1.0);
    pad2d.set_xx(3, 0, 1.0);
    pad2d.set_xx(3, 1, 1.0);
    let mut kk_btn = Matrix::new(4, 8);
    let mut args2d = CommonArgs::new(&mut pad2d, &gauss_q);
    assert_eq!(
        integ::mat_05_btn::<4, _>(&mut kk_btn, &mut args2d, &mut shell, |_, _, _, _, _| Ok(())).err(),
        Some("mat_05_btn requires pad_alt with geo_ndim = space_ndim")
    );

    // mat_10_bdb_alt respects (ii0, jj0) offsets and works on mixed-order axisymmetric pads
    let mut mixed = Scratchpad::new_mixed(2, GeoKind::Qua8, GeoKind::Qua4).unwrap();
    mixed.set_xx(0, 0, 1.0);
    mixed.set_xx(0, 1, 0.0);
    mixed.set_xx(1, 0, 2.0);
    mixed.set_xx(1, 1, 0.0);
    mixed.set_xx(2, 0, 2.0);
    mixed.set_xx(2, 1, 1.0);
    mixed.set_xx(3, 0, 1.0);
    mixed.set_xx(3, 1, 1.0);
    let gauss_q8 = Gauss::new(GeoKind::Qua8);
    let elast = LinElasticity::<4>::new(1000.0, 0.25, false).unwrap();
    let mut kk_ref = Matrix::new(18, 18);
    let mut kk_alt = Matrix::new(18, 18);
    {
        let mut args_m = CommonArgs::new(&mut mixed, &gauss_q8);
        args_m.axisymmetric = true;
        args_m.ii0 = 1;
        args_m.jj0 = 2;
        integ::mat_10_bdb::<4, _>(&mut kk_ref, &mut args_m, |dd, _, _, _| {
            dd.set_tensor(1.0, elast.stiffness());
            Ok(())
        })
        .unwrap();
        integ::mat_10_bdb_alt::<4, _>(&mut kk_alt, &mut args_m, |dd: &mut Tensor4<4>, _, _, _| {
            dd.set_tensor(1.0, elast.stiffness());
            Ok(())
        })
        .unwrap();
    }
    mat_approx_eq(&kk_alt, &kk_ref, 1e-11);

    // Exercise mat_08_ntn axisymmetric guard in 3D
    let mut hex = Scratchpad::new(3, GeoKind::Hex8).unwrap();
    let gauss_h = Gauss::new(GeoKind::Hex8);
    let mut kk_h = Matrix::new(24, 24);
    let mut args_h = CommonArgs::new(&mut hex, &gauss_h);
    args_h.axisymmetric = true;
    assert_eq!(
        integ::mat_08_ntn::<6, _>(&mut kk_h, &mut args_h, |_: &mut Tensor2<6>, _, _, _| Ok(())).err(),
        Some("axisymmetric requires space_ndim = 2")
    );
}

#[test]
fn geometry_collinear_angles_and_nan_barycentric() {
    // Collinear triangle where floating-point dot / (len1 * len2) can slightly exceed ±1.0
    let a = Point2d::new(0.0, 0.0);
    let b = Point2d::new(1e-7, 1e-7);
    let c = Point2d::new(3e-7, 3e-7);
    let tri = Triangle2d::from_points(&a, &b, &c);
    let (h0, h1, h2) = tri.internal_angles();
    assert!(h0.is_finite() && h1.is_finite() && h2.is_finite());

    assert!(!in_triangle(&[f64::NAN, 0.5, 0.5]));
    assert!(!in_tetrahedron(&[0.25, f64::NAN, 0.25, 0.5]));
}

#[test]
fn graph_edge_cases_and_disconnected_cuthill_mckee() {
    // Non-contiguous ids rejected cleanly (no OOB panic)
    assert!(GraphUnd::from_edges(&[[0, 2]], true, false).is_err());
    assert!(GraphDir::new(&[[0, 2]]).is_err());

    // Self-loops do not corrupt undirected edge count
    let g_loop = GraphUnd::from_edges(&[[0, 1], [1, 1]], true, true).unwrap();
    assert_eq!(g_loop.get_nedge(), 1);

    // Disconnected graph: cuthill_mckee must still return a valid permutation of 0..nnode
    let mut g_disc = GraphUnd::from_edges(&[[0, 1], [2, 3]], true, false).unwrap();
    let ord = g_disc.cuthill_mckee(None).unwrap();
    assert_eq!(ord.len(), 4);
    let unique: HashSet<usize> = ord.iter().copied().collect();
    assert_eq!(unique.len(), 4);

    // Unreachable BFS returns empty path instead of [destination]
    assert!(g_disc.shortest_path_bfs(0, 3).is_empty());
    assert_eq!(g_disc.shortest_path_bfs(0, 0), vec![0]);

    // Directed graph: keeps lightest parallel edge (0->1 weight 2 vs 10, vs 0->2->1 weight 5)
    // and preserves dist(0, 0) = 0 despite positive self-loop (0->0 weight 5)
    let mut g_dir = GraphDir::new(&[[0, 1], [0, 1], [0, 2], [2, 1], [0, 0]]).unwrap();
    g_dir
        .set_weight(0, 2.0)
        .set_weight(1, 10.0)
        .set_weight(2, 2.5)
        .set_weight(3, 2.5)
        .set_weight(4, 5.0);
    g_dir.shortest_paths_fw();
    assert_eq!(g_dir.path(0, 1).unwrap(), vec![0, 1]);
    let mat_str = g_dir.str_mat(false);
    let row0: Vec<&str> = mat_str.lines().nth(1).unwrap().split_whitespace().collect();
    assert_eq!(row0, vec!["│", "0", "2", "2.5", "│"]);
}

#[test]
fn grid_search_allows_ndiv_one() {
    let mut g2 = GridSearch::new(&[0.0, 0.0], &[1.0, 1.0], Some(1), None, None).unwrap();
    g2.insert(42, &[0.5, 0.5]).unwrap();
    assert_eq!(g2.search(&[0.5, 0.5]).unwrap(), Some(42));

    let mut g3 = GridSearch::new(&[0.0, 0.0, 0.0], &[1.0, 1.0, 1.0], Some(1), None, None).unwrap();
    g3.insert(7, &[0.2, 0.3, 0.4]).unwrap();
    assert_eq!(g3.search(&[0.2, 0.3, 0.4]).unwrap(), Some(7));
}
