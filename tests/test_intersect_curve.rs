use gemlab::mesh::{
    embed_curves, intersect_curve, Block, Curve, GridCells, IntersectCurveOptions, Mesh, Samples, Structured,
    Unstructured,
};
use gemlab::prelude::*;
use russell_lab::array_approx_eq;
use russell_lab::math::PI;
use serial_test::serial;

/// Verifies contiguity, interior containment, and boundary accuracy of all segments of a curve
fn verify_curve_segments(mesh: &Mesh, curve: &Curve, opts: &IntersectCurveOptions) -> usize {
    let mut grid = GridCells::new(mesh, None, None, None, None).unwrap();
    grid.set_boundary_tol(opts.tol_boundary).unwrap();
    let res = intersect_curve(&grid, curve, opts).unwrap();
    let mut ksi = [0.0; 4];
    let segs = &res.segments;
    assert!(!segs.is_empty());
    for (k, seg) in segs.iter().enumerate() {
        assert!(seg.t_end > seg.t_start);
        if k == 0 || segs[k - 1].piece != seg.piece {
            assert_eq!(seg.t_start, 0.0);
        } else {
            assert_eq!(seg.t_start, segs[k - 1].t_end);
        }
        if k == segs.len() - 1 || segs[k + 1].piece != seg.piece {
            assert_eq!(seg.t_end, 1.0);
        }
        let len = seg.t_end - seg.t_start;
        if len > 4.0 * opts.epsilon {
            for i in 1..10 {
                let t = seg.t_start + 2.0 * opts.epsilon + (len - 4.0 * opts.epsilon) * (i as f64) / 10.0;
                let x = curve.eval_piece(seg.piece, t);
                let f = grid.boundary_value(&mut ksi, &x, seg.solid_cell_id).unwrap();
                assert!(
                    f > -1e-6,
                    "point at t = {} must be inside cell {} (f = {})",
                    t,
                    seg.solid_cell_id,
                    f
                );
            }
        }
        if k > 0 && segs[k - 1].piece == seg.piece {
            let x = curve.eval_piece(seg.piece, seg.t_start);
            let f_prev = grid.boundary_value(&mut ksi, &x, segs[k - 1].solid_cell_id).unwrap();
            assert!(
                f_prev.abs() < 1e-5,
                "intersection must lie on boundary of previous cell (f = {})",
                f_prev
            );
            let f_curr = grid.boundary_value(&mut ksi, &x, seg.solid_cell_id).unwrap();
            assert!(
                f_curr.abs() < 1e-2,
                "intersection must lie near boundary of next cell (f = {})",
                f_curr
            );
        }
    }
    segs.len()
}

fn rect_mesh(lx: f64, ly: f64, nx: usize, ny: usize, kind: GeoKind) -> Mesh {
    let mut b = Block::new(&[[0.0, 0.0], [lx, 0.0], [lx, ly], [0.0, ly]]).unwrap();
    b.set_ndiv(&[nx, ny]).unwrap();
    b.subdivide(kind).unwrap()
}

fn cuboid_mesh(lx: f64, ly: f64, lz: f64, nx: usize, ny: usize, nz: usize, kind: GeoKind) -> Mesh {
    let mut b = Block::new(&[
        [0.0, 0.0, 0.0],
        [lx, 0.0, 0.0],
        [lx, ly, 0.0],
        [0.0, ly, 0.0],
        [0.0, 0.0, lz],
        [lx, 0.0, lz],
        [lx, ly, lz],
        [0.0, ly, lz],
    ])
    .unwrap();
    b.set_ndiv(&[nx, ny, nz]).unwrap();
    b.subdivide(kind).unwrap()
}

/// CM 2015 Benchmark 2: straight lines crossing a 2D unstructured Tri3 mesh on [0, 1] x [0, 1]
#[test]
#[serial]
fn cm2015_ex2_tri3_straight_lines() {
    let pslg = Samples::one_qua4();
    let mut mesh = Unstructured::call_trigen(&pslg, &[], false, None, Some(0.015), None, false).unwrap();
    let curves = vec![
        Curve::Segment {
            a: vec![0.05, 0.15],
            b: vec![0.95, 0.85],
        },
        Curve::Segment {
            a: vec![0.05, 0.85],
            b: vec![0.95, 0.20],
        },
        Curve::Segment {
            a: vec![0.10, 0.50],
            b: vec![0.90, 0.50],
        },
    ];
    let opts = IntersectCurveOptions::new(); // eps_c = 1e-7, eps_b = 1e-7, eps = 1e-4, Lin2
    let mut expected_total = 0;
    for c in &curves {
        let n = verify_curve_segments(&mesh, c, &opts);
        assert!(n >= 8);
        expected_total += n;
    }
    let embedded = embed_curves(&mut mesh, &curves, &opts).unwrap();
    assert_eq!(embedded.len(), expected_total);
    for seg in &embedded {
        assert_eq!(mesh.cells[seg.rod_cell_id].kind, GeoKind::Lin2);
        assert_eq!(mesh.cells[seg.solid_cell_id].kind, GeoKind::Tri3);
    }
    mesh.check_all().unwrap();
}

/// CM 2015 Benchmark 3: heart-shaped Bézier curves crossing a 2D nonlinear Qua12 (cubic serendipity) mesh
#[test]
fn cm2015_ex3_qua12_heart_bezier() {
    // 6 x 6 Qua12 mesh over [0, 6] x [0, 6] with smooth nonlinear interior distortion
    let mut mesh = rect_mesh(6.0, 6.0, 6, 6, GeoKind::Qua12);
    for p in &mut mesh.points {
        let (x, y) = (p.coords[0], p.coords[1]);
        if x > 0.0 && x < 6.0 && y > 0.0 && y < 6.0 {
            p.coords[0] += 0.12 * f64::sin(PI * y / 3.0);
            p.coords[1] += 0.12 * f64::sin(PI * x / 3.0);
        }
    }
    // Two symmetric piecewise cubic Bézier halves forming a heart inside [0.5, 5.5] x [0.8, 5.4]
    let right_heart = Curve::BezierControl {
        points: vec![vec![3.0, 1.0], vec![5.2, 2.2], vec![5.4, 4.8], vec![3.0, 4.4]],
    };
    let left_heart = Curve::BezierControl {
        points: vec![vec![3.0, 1.0], vec![0.8, 2.2], vec![0.6, 4.8], vec![3.0, 4.4]],
    };
    let mut opts = IntersectCurveOptions::new();
    opts.kind = GeoKind::Lin3;
    let n_right = verify_curve_segments(&mesh, &right_heart, &opts);
    let n_left = verify_curve_segments(&mesh, &left_heart, &opts);
    assert!(n_right >= 5);
    assert!(n_left >= 5);

    let embedded = embed_curves(&mut mesh, &[right_heart, left_heart], &opts).unwrap();
    assert_eq!(embedded.len(), n_right + n_left);
    // Start and end points of both halves merge cleanly
    let right_start = mesh.cells[embedded[0].rod_cell_id].points[0];
    let left_start = mesh.cells[embedded[n_right].rod_cell_id].points[0];
    assert_eq!(right_start, left_start);
    let right_end = mesh.cells[embedded[n_right - 1].rod_cell_id].points[1];
    let left_end = mesh.cells[embedded[n_right + n_left - 1].rod_cell_id].points[1];
    assert_eq!(right_end, left_end);
    for seg in &embedded {
        assert_eq!(mesh.cells[seg.rod_cell_id].kind, GeoKind::Lin3);
        assert_eq!(mesh.cells[seg.solid_cell_id].kind, GeoKind::Qua12);
    }
    mesh.check_all().unwrap();
}

/// CM 2015 Benchmark 4: flower-like curve on coarse (3 x 3) and refined (6 x 6) meshes with lambda = 0.02
#[test]
fn cm2015_ex4_flower_coarse_and_refined() {
    let flower = || {
        Curve::Function(Box::new(|s: f64| {
            let theta = 2.0 * PI * s;
            let r = 1.75 + 1.0 * f64::cos(8.0 * theta);
            vec![3.0 + r * f64::cos(theta), 3.0 + r * f64::sin(theta)]
        }))
    };
    let mut opts = IntersectCurveOptions::new();
    opts.kind = GeoKind::Lin3;
    opts.lambda = Some(0.02);

    // Coarse 3 x 3 mesh over [0, 6] x [0, 6]: central cell 4 is crossed 8 times (16 boundary intersections)
    let mut coarse = rect_mesh(6.0, 6.0, 3, 3, GeoKind::Qua4);
    let n_coarse = verify_curve_segments(&coarse, &flower(), &opts);
    let emb_coarse = embed_curves(&mut coarse, &[flower()], &opts).unwrap();
    assert_eq!(emb_coarse.len(), n_coarse);
    let n_central = emb_coarse.iter().filter(|s| s.solid_cell_id == 4).count();
    assert_eq!(n_central, 8);
    coarse.check_all().unwrap();

    // Refined 6 x 6 mesh over [0, 6] x [0, 6]: more segments, every segment verified
    let mut refined = rect_mesh(6.0, 6.0, 6, 6, GeoKind::Qua4);
    let n_refined = verify_curve_segments(&refined, &flower(), &opts);
    assert!(n_refined > n_coarse);
    let emb_refined = embed_curves(&mut refined, &[flower()], &opts).unwrap();
    assert_eq!(emb_refined.len(), n_refined);
    refined.check_all().unwrap();
}

/// CM 2015 Benchmark 5a: parabolic curve within a 3D twisted cube of quadratic Hex20 elements
#[test]
fn cm2015_ex5_twisted_hex20_cube_parabolic_curve() {
    // Unit cube [0, 1]^3 subdivided into 4 x 4 x 4 = 64 Hex20 cells, then twisted by 45 degrees along z
    let mut mesh = cuboid_mesh(1.0, 1.0, 1.0, 4, 4, 4, GeoKind::Hex20);
    for p in &mut mesh.points {
        let dx = p.coords[0] - 0.5;
        let dy = p.coords[1] - 0.5;
        let z = p.coords[2];
        let angle = (PI / 4.0) * z;
        let (c, s) = (f64::cos(angle), f64::sin(angle));
        p.coords[0] = 0.5 + c * dx - s * dy;
        p.coords[1] = 0.5 + s * dx + c * dy;
    }
    // Parabolic curve staying strictly inside the twisted cube
    let parabola = Curve::Lagrange {
        points: vec![vec![0.25, 0.25, 0.10], vec![0.50, 0.50, 0.85], vec![0.75, 0.75, 0.10]],
    };
    let mut opts = IntersectCurveOptions::new();
    opts.kind = GeoKind::Lin3;
    let n = verify_curve_segments(&mesh, &parabola, &opts);
    assert!(n >= 8);
    let embedded = embed_curves(&mut mesh, &[parabola], &opts).unwrap();
    assert_eq!(embedded.len(), n);
    for seg in &embedded {
        assert_eq!(mesh.cells[seg.rod_cell_id].kind, GeoKind::Lin3);
        assert_eq!(mesh.cells[seg.solid_cell_id].kind, GeoKind::Hex20);
    }
    mesh.check_all().unwrap();
}

/// CM 2015 Benchmark 5b: 3D Tet4 mesh crossed by the spiral curve of Eq. (9)
#[test]
#[serial]
fn cm2015_ex6_tet4_spiral_eq9() {
    let mut mesh = Unstructured::quarter_ring_3d(1.0, 2.0, 1.0, 2, 4, GeoKind::Tet4, Some(0.02), false).unwrap();
    // Eq. (9) of Durand, Farias & Pedroso (2015) restricted to the quarter-ring arc alpha(s) in [0.1, 1.4]
    let spiral = Curve::Function(Box::new(|s: f64| {
        let rr = 1.5;
        let r = 0.2;
        let w = 3.0;
        let alpha = 0.1 + 1.3 * s;
        let phi = 2.0 * PI * w * s;
        vec![
            rr * f64::cos(alpha) - r * f64::sin(phi) * f64::cos(alpha),
            rr * f64::sin(alpha) - r * f64::sin(phi) * f64::sin(alpha),
            0.5 + r * f64::cos(phi),
        ]
    }));
    let mut opts = IntersectCurveOptions::new();
    opts.kind = GeoKind::Lin3;
    let n = verify_curve_segments(&mesh, &spiral, &opts);
    assert!(n >= 10);
    let embedded = embed_curves(&mut mesh, &[spiral], &opts).unwrap();
    assert_eq!(embedded.len(), n);
    for seg in &embedded {
        assert_eq!(mesh.cells[seg.rod_cell_id].kind, GeoKind::Lin3);
        assert_eq!(mesh.cells[seg.solid_cell_id].kind, GeoKind::Tet4);
    }
    mesh.check_all().unwrap();
}

/// Deterministic regression tests pinned against the legacy old_gemlab (GenMsh) golden oracle outputs
#[test]
fn oracle_regression_old_gemlab_golden_coordinates() {
    // 1. addcells_test: 2 x Qua4 on [0, 2] x [0, 1] + straight Lin2 + cubic BezierPoints Lin3
    let mut mesh = rect_mesh(2.0, 1.0, 2, 1, GeoKind::Qua4);
    let line = Curve::Segment {
        a: vec![0.1, 0.3],
        b: vec![1.9, 0.7],
    };
    let bezier = Curve::BezierPoints {
        points: vec![vec![0.2, 0.2], vec![0.8, 0.8], vec![1.2, 0.2], vec![1.8, 0.8]],
    };
    let mut opts_lin2 = IntersectCurveOptions::new();
    opts_lin2.kind = GeoKind::Lin2;
    let segs_line = embed_curves(&mut mesh, &[line], &opts_lin2).unwrap();
    let mut opts_lin3 = IntersectCurveOptions::new();
    opts_lin3.kind = GeoKind::Lin3;
    let segs_bez = embed_curves(&mut mesh, &[bezier], &opts_lin3).unwrap();

    assert_eq!(segs_line.len(), 2);
    assert_eq!(segs_line[0].solid_cell_id, 0);
    assert_eq!(segs_line[1].solid_cell_id, 1);
    array_approx_eq(
        &mesh.points[mesh.cells[segs_line[0].rod_cell_id].points[1]].coords,
        &[1.000000088222096, 0.5000000196049100],
        1e-6,
    );

    assert_eq!(segs_bez.len(), 2);
    assert_eq!(segs_bez[0].solid_cell_id, 0);
    assert_eq!(segs_bez[1].solid_cell_id, 1);
    let r0 = &mesh.cells[segs_bez[0].rod_cell_id];
    let r1 = &mesh.cells[segs_bez[1].rod_cell_id];
    array_approx_eq(
        &mesh.points[r0.points[1]].coords,
        &[1.000000090636952, 0.4999998344890451],
        1e-6,
    );
    array_approx_eq(
        &mesh.points[r0.points[2]].coords,
        &[0.6843750586184614, 0.8562499970444348],
        1e-6,
    );
    array_approx_eq(
        &mesh.points[r1.points[2]].coords,
        &[1.315625058618465, 0.1437499970444634],
        1e-6,
    );
    mesh.check_all().unwrap();

    // 2. rd_hex20 (Lin3): 2 x Hex20 on [0, 2] x [0, 1] x [0, 1] + 3D straight + 3D BezierPoints
    let mut mesh = cuboid_mesh(2.0, 1.0, 1.0, 2, 1, 1, GeoKind::Hex20);
    let line3d = Curve::Segment {
        a: vec![0.1, 0.2, 0.3],
        b: vec![1.9, 0.8, 0.7],
    };
    let bez3d = Curve::BezierPoints {
        points: vec![
            vec![0.2, 0.2, 0.2],
            vec![0.8, 0.8, 0.5],
            vec![1.2, 0.2, 0.5],
            vec![1.8, 0.8, 0.8],
        ],
    };
    let segs = embed_curves(&mut mesh, &[line3d, bez3d], &opts_lin3).unwrap();
    assert_eq!(segs.len(), 4);
    assert_eq!(
        segs.iter().map(|s| s.solid_cell_id).collect::<Vec<_>>(),
        vec![0, 1, 0, 1]
    );
    let c0 = &mesh.cells[segs[0].rod_cell_id];
    array_approx_eq(
        &mesh.points[c0.points[1]].coords,
        &[1.000000088222096, 0.5000000294073650, 0.5000000196049100],
        1e-6,
    );
    let c2 = &mesh.cells[segs[2].rod_cell_id];
    array_approx_eq(
        &mesh.points[c2.points[1]].coords,
        &[1.000000090636952, 0.4999998344890451, 0.4999999940888945],
        1e-6,
    );
    array_approx_eq(
        &mesh.points[c2.points[2]].coords,
        &[0.6843750586184614, 0.8562499970444348, 0.4765625169944254],
        1e-6,
    );
    mesh.check_all().unwrap();

    // 3. qring_rods: curved Qua8 quarter ring + BezierPoints Lin3 + Lagrange Lin3
    let mut mesh = Structured::quarter_ring_2d(1.0, 2.0, &[1.0, 1.0], 4, GeoKind::Qua8, false).unwrap();
    let qring_bez = Curve::BezierPoints {
        points: vec![
            vec![1.723413567771364, 0.3038843109171281],
            vec![1.450231126086872, 0.978063811730269],
            vec![0.9780638117302691, 1.450231126086872],
            vec![0.3038843109171282, 1.723413567771364],
        ],
    };
    let qring_lag = Curve::Lagrange {
        points: vec![
            vec![1.2310096912652601, 0.2170602220836629],
            vec![0.8838834764831844, 0.8838834764831844],
            vec![0.2170602220836629, 1.2310096912652601],
        ],
    };
    let segs = embed_curves(&mut mesh, &[qring_bez, qring_lag], &opts_lin3).unwrap();
    assert_eq!(segs.len(), 8);
    // All 6 radial intersections lie on the exact sector rays theta = pi/8, pi/4, 3*pi/8
    let expected_angles = [PI / 8.0, PI / 4.0, 3.0 * PI / 8.0, PI / 8.0, PI / 4.0, 3.0 * PI / 8.0];
    for (idx, &ang) in [0usize, 1, 2, 4, 5, 6].iter().zip(expected_angles.iter()) {
        let p = &mesh.points[mesh.cells[segs[*idx].rod_cell_id].points[1]].coords;
        let theta = f64::atan2(p[1], p[0]);
        assert!((theta - ang).abs() < 1e-6, "angle mismatch: {} vs {}", theta, ang);
    }
    // At theta = pi/4, Structured::quarter_ring_2d and old_gemlab Qring2d share the exact ray y = x
    array_approx_eq(
        &mesh.points[mesh.cells[segs[1].rod_cell_id].points[1]].coords,
        &[1.239209767407679, 1.239209802800543],
        1e-6,
    );
    array_approx_eq(
        &mesh.points[mesh.cells[segs[5].rod_cell_id].points[1]].coords,
        &[0.8838833789204534, 0.8838835740459036],
        1e-6,
    );
    mesh.check_all().unwrap();
}
