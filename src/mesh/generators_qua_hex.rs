use super::{ArgsRing, Block, Blocks2d, Blocks3d, Constraint2d, Constraint3d, Mesh, join_meshes};
use crate::StrError;
use crate::graph::GraphUnd;
use crate::shapes::GeoKind;
use russell_lab::math::{COS_PI_BY_8, ONE_BY_SQRT_2, PI, SIN_PI_BY_8, SQRT_2};
use russell_lab::{sort2, sort4};
use std::collections::HashMap;

/// Groups generators of structured meshes (Qua and Hex -- sometimes Tri)
pub struct Structured {}

impl Structured {
    /// Generates a structured mesh from a set of blocks in 2D
    pub fn from_blocks_2d(blocks: &Blocks2d, target: GeoKind, renumber: bool) -> Result<Mesh, StrError> {
        // allocate empty meshes array
        let nb = blocks.regions.len();
        if nb == 0 {
            return Err("blocks.regions must have at least one region");
        }
        if !blocks.div_weights.is_empty() && blocks.div_weights.len() != nb {
            return Err("blocks.div_weights must be empty or have length equal to blocks.regions.len()");
        }
        if !blocks.edge_constraints.is_empty() && blocks.edge_constraints.len() != nb {
            return Err("blocks.edge_constraints must be empty or have length equal to blocks.regions.len()");
        }
        let mut meshes = Vec::with_capacity(nb);

        // create a map of boundary markers
        let mut marked_edges_map = HashMap::new();
        blocks.marked_edges.iter().for_each(|(marker, p1, p2)| {
            let mut edge_key = (*p1, *p2);
            sort2(&mut edge_key.0, &mut edge_key.1);
            marked_edges_map.insert(edge_key, *marker);
        });

        // loop over each block
        for i in 0..nb {
            // allocate block
            let att = blocks.regions[i].0;
            let pp = [
                blocks.regions[i].1,
                blocks.regions[i].2,
                blocks.regions[i].3,
                blocks.regions[i].4,
            ];
            let c0 = blocks.points[pp[0]];
            let c1 = blocks.points[pp[1]];
            let c2 = blocks.points[pp[2]];
            let c3 = blocks.points[pp[3]];
            let mut b = Block::new(&[[c0.0, c0.1], [c1.0, c1.1], [c2.0, c2.1], [c3.0, c3.1]])?;

            // set marker
            b.set_marker(att);

            // set division weights
            if let Some((wx, wy)) = blocks.div_weights.get(i) {
                if !wx.is_empty() && !wy.is_empty() {
                    b.set_div_weights_2d(wx, wy)?;
                }
            }

            // set constraints
            if let Some(Some(c)) = blocks.edge_constraints.get(i) {
                b.set_edge_constraint(c.0, Some(c.1.clone()))?;
            }

            // set marked edges
            if !marked_edges_map.is_empty() {
                let kind = GeoKind::Qua4;
                for e in 0..4 {
                    let j0 = kind.edge_node_id(e, 0);
                    let j1 = kind.edge_node_id(e, 1);
                    let mut edge_key = (pp[j0], pp[j1]);
                    sort2(&mut edge_key.0, &mut edge_key.1);
                    if let Some(marker) = marked_edges_map.get(&edge_key) {
                        b.set_edge_marker(e, *marker)?;
                    }
                }
            }

            // subdivide block => create mesh
            meshes.push(b.subdivide(target)?);
        }

        // join all meshes
        let mut mesh = if meshes.len() == 1 {
            meshes.pop().unwrap()
        } else {
            join_meshes(&meshes.iter().collect::<Vec<_>>())?
        };

        // renumber the vertices
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a structured mesh from a set of blocks in 3D
    pub fn from_blocks_3d(blocks: &Blocks3d, target: GeoKind, renumber: bool) -> Result<Mesh, StrError> {
        // allocate empty meshes array
        let nb = blocks.regions.len();
        if nb == 0 {
            return Err("blocks.regions must have at least one region");
        }
        if !blocks.div_weights.is_empty() && blocks.div_weights.len() != nb {
            return Err("blocks.div_weights must be empty or have length equal to blocks.regions.len()");
        }
        if !blocks.face_constraints.is_empty() && blocks.face_constraints.len() != nb {
            return Err("blocks.face_constraints must be empty or have length equal to blocks.regions.len()");
        }
        let mut meshes = Vec::with_capacity(nb);

        // create a map of boundary markers
        let mut marked_edges_map = HashMap::new();
        let mut marked_faces_map = HashMap::new();
        blocks.marked_edges.iter().for_each(|(marker, p1, p2)| {
            let mut edge_key = (*p1, *p2);
            sort2(&mut edge_key.0, &mut edge_key.1);
            marked_edges_map.insert(edge_key, *marker);
        });
        blocks.marked_faces.iter().for_each(|(marker, p1, p2, p3, p4)| {
            let mut face_key = (*p1, *p2, *p3, *p4);
            sort4(&mut face_key.0, &mut face_key.1, &mut face_key.2, &mut face_key.3);
            marked_faces_map.insert(face_key, *marker);
        });

        // loop over each block
        for i in 0..nb {
            let marker = blocks.regions[i].0;
            let pp = [
                blocks.regions[i].1,
                blocks.regions[i].2,
                blocks.regions[i].3,
                blocks.regions[i].4,
                blocks.regions[i].5,
                blocks.regions[i].6,
                blocks.regions[i].7,
                blocks.regions[i].8,
            ];
            let c0 = blocks.points[pp[0]];
            let c1 = blocks.points[pp[1]];
            let c2 = blocks.points[pp[2]];
            let c3 = blocks.points[pp[3]];
            let c4 = blocks.points[pp[4]];
            let c5 = blocks.points[pp[5]];
            let c6 = blocks.points[pp[6]];
            let c7 = blocks.points[pp[7]];
            let mut b = Block::new(&[
                [c0.0, c0.1, c0.2],
                [c1.0, c1.1, c1.2],
                [c2.0, c2.1, c2.2],
                [c3.0, c3.1, c3.2],
                [c4.0, c4.1, c4.2],
                [c5.0, c5.1, c5.2],
                [c6.0, c6.1, c6.2],
                [c7.0, c7.1, c7.2],
            ])?;

            // set marker
            b.set_marker(marker);

            // set division weights
            if let Some((wx, wy, wz)) = blocks.div_weights.get(i) {
                if !wx.is_empty() && !wy.is_empty() && !wz.is_empty() {
                    b.set_div_weights_3d(wx, wy, wz)?;
                }
            }

            // set constraints
            if let Some(Some(c)) = blocks.face_constraints.get(i) {
                b.set_face_constraint(c.0, Some(c.1.clone()))?;
            }

            // set marked edges
            if !marked_edges_map.is_empty() {
                let kind = GeoKind::Hex8;
                for e in 0..12 {
                    let j0 = kind.edge_node_id(e, 0);
                    let j1 = kind.edge_node_id(e, 1);
                    let mut edge_key = (pp[j0], pp[j1]);
                    sort2(&mut edge_key.0, &mut edge_key.1);
                    if let Some(marker) = marked_edges_map.get(&edge_key) {
                        b.set_edge_marker(e, *marker)?;
                    }
                }
            }

            // set marked faces
            if !marked_faces_map.is_empty() {
                let kind = GeoKind::Hex8;
                for f in 0..6 {
                    let j0 = kind.face_node_id(f, 0);
                    let j1 = kind.face_node_id(f, 1);
                    let j2 = kind.face_node_id(f, 2);
                    let j3 = kind.face_node_id(f, 3);
                    let mut face_key = (pp[j0], pp[j1], pp[j2], pp[j3]);
                    sort4(&mut face_key.0, &mut face_key.1, &mut face_key.2, &mut face_key.3);
                    if let Some(marker) = marked_faces_map.get(&face_key) {
                        b.set_face_marker(f, *marker)?;
                    }
                }
            }

            // subdivide block => create mesh
            meshes.push(b.subdivide(target)?);
        }

        // join all meshes
        let mut mesh = if meshes.len() == 1 {
            meshes.pop().unwrap()
        } else {
            join_meshes(&meshes.iter().collect::<Vec<_>>())?
        };

        // renumber the vertices
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a mesh representing a quarter of a ring in 2D
    ///
    /// ```text
    /// y ^
    ///   |
    ///   ***=---__
    ///   |        '*._
    ///   |            *._
    ///   |               *.
    ///   ***=-__           *.
    ///   .      '-.          *
    ///             *.         *
    ///   .           *         *
    ///                *         *
    ///   .             *         *
    ///                 #         #
    ///   o -   -   -   # ------- # --> x
    ///               rmin       rmax
    /// ```
    ///
    /// # Input
    ///
    /// * `rmin` -- inner radius
    /// * `rmax` -- outer radius
    /// * `wr` -- weights for divisions along the radius (the len must be > 0 and the sum must be ≥ 1.0)
    /// * `na` -- number of divisions along alpha (must be > 0)
    /// * `target` -- [crate::shapes::GeoClass::Qua] shapes only
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn quarter_ring_2d(
        rmin: f64,
        rmax: f64,
        wr: &[f64],
        na: usize,
        target: GeoKind,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        if wr.is_empty() {
            return Err("the length of wr must be ≥ 1");
        }
        let sum_wr = wr.iter().fold(0.0, |acc, w| acc + w);
        if sum_wr < 1.0 {
            return Err("the sum of wr must be ≥ 1.0");
        }
        if na < 1 {
            return Err("na must be ≥ 1");
        }
        let mut block = Block::new_square(1.0);
        let wa = vec![1.0; na];
        block.set_div_weights_2d(wr, &wa).unwrap();
        block.set_transform_into_ring(Some(ArgsRing {
            amin: 0.0,
            amax: PI / 2.0,
            rmin,
            rmax,
            zmin: 0.0, // ignored
            zmax: 1.0, // ignored
        }))?;
        let mut mesh = block.subdivide(target)?;
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a mesh representing a quarter of a ring in 3D (extrusion along z)
    ///
    /// ```text
    /// y ^
    ///   |
    ///   ***=---__
    ///   |        '*._
    ///   |            *._
    ///   |               *.
    ///   ***=-__           *.
    ///   .      '-.          *
    ///             *.         *
    ///   .           *         *
    ///                *         *
    ///   .             *         *
    ///                 #         #
    /// z o -   -   -   # ------- # --> x
    ///               rmin       rmax
    /// ```
    ///
    /// # Input
    ///
    /// * `rmin` -- inner radius
    /// * `rmax` -- outer radius
    /// * `z` -- thickness (zmin = 0.0)
    /// * `wr` -- weights for divisions along the radius (the len must be > 0 and the sum must be ≥ 1.0)
    /// * `na` -- number of divisions along alpha (must be > 0)
    /// * `nz` -- number of divisions along z (thickness) (must be > 0)
    /// * `target` -- [crate::shapes::GeoClass::Qua] shapes only
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn quarter_ring_3d(
        rmin: f64,
        rmax: f64,
        z: f64,
        wr: &[f64],
        na: usize,
        nz: usize,
        target: GeoKind,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        if wr.is_empty() {
            return Err("the length of wr must be ≥ 1");
        }
        let sum_wr = wr.iter().fold(0.0, |acc, w| acc + w);
        if sum_wr < 1.0 {
            return Err("the sum of wr must be ≥ 1.0");
        }
        if na < 1 {
            return Err("na must be ≥ 1");
        }
        if nz < 1 {
            return Err("nz must be ≥ 1");
        }
        let mut block = Block::new_cube(1.0);
        let wa = vec![1.0; na];
        let wz = vec![1.0; nz];
        block.set_div_weights_3d(wr, &wa, &wz).unwrap();
        block.set_transform_into_ring(Some(ArgsRing {
            amin: 0.0,
            amax: PI / 2.0,
            rmin,
            rmax,
            zmin: 0.0,
            zmax: z,
        }))?;
        let mut mesh = block.subdivide(target)?;
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a mesh representing a quarter of a disk in 2D (A-version)
    ///
    /// ```text
    /// y ^
    ///   .
    /// r #**=---__
    ///   |        '*._
    ///   |            *._
    ///   |              .*.
    ///   |            .'   *.
    ///   |          .'       *
    ///   |---------'          *
    ///   |         |           *
    ///   |         |            *
    ///   |         |             *
    ///   |         |             #
    ///   o-----------------------# --> x
    ///                           r
    ///   |<---a--->|<-----b----->|
    ///   |<----------r---------->|
    /// ```
    ///
    /// # Input
    ///
    /// * `r` -- the radius
    /// * `na` -- number of divisions along 'a' (must be > 0)
    /// * `nb` -- number of divisions along 'b' (must be > 0)
    /// * `target` -- [crate::shapes::GeoClass::Qua] shapes only
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn quarter_disk_2d_a(r: f64, na: usize, nb: usize, target: GeoKind, renumber: bool) -> Result<Mesh, StrError> {
        let m = r / 2.0;
        let n = r / SQRT_2;
        let p = 1.15 * m / SQRT_2;
        let mut block_1 = Block::new(&[[0.0, 0.0], [m, 0.0], [p, p], [0.0, m]])?;
        let mut block_2 = Block::new(&[[m, 0.0], [r, 0.0], [n, n], [p, p]])?;
        let mut block_3 = Block::new(&[[0.0, m], [p, p], [n, n], [0.0, r]])?;
        block_1.set_ndiv(&[na, na])?;
        block_2.set_ndiv(&[nb, na])?;
        block_3.set_ndiv(&[na, nb])?;
        let ct = Constraint2d::Circle(0.0, 0.0, r);
        block_2.set_edge_constraint(1, Some(ct.clone()))?;
        block_3.set_edge_constraint(2, Some(ct))?;
        let mesh_1 = block_1.subdivide(target)?;
        let mesh_2 = block_2.subdivide(target)?;
        let mesh_3 = block_3.subdivide(target)?;
        let mut mesh = join_meshes(&[&mesh_1, &mesh_2, &mesh_3])?;
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a mesh representing a quarter of a disk in 2D (B-version)
    ///
    /// ```text
    /// y ^
    ///   .
    /// r #**=---__
    ///   |        '*._
    ///   |            *._
    ///   |               ..
    ///   |             .'  *.
    ///   |**=-__     .'      *
    ///   |      '*..'         *
    ///   |         \           *
    ///   |          '           *
    ///   |           |           *
    ///   |           |           #
    ///   o-----------------------# --> x
    ///                           r
    ///   |<----a---->|<----b---->|
    ///   |<----------r---------->|
    /// ```
    ///
    /// # Input
    ///
    /// * `a` -- distance such that the outer cells belong to a ring (must be < r)
    /// * `r` -- the radius
    /// * `na` -- number of divisions along 'a' (must be > 0)
    /// * `nb` -- number of divisions along 'b' (must be > 0)
    /// * `target` -- [crate::shapes::GeoClass::Qua] shapes only
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn quarter_disk_2d_b(
        a: f64,
        r: f64,
        na: usize,
        nb: usize,
        target: GeoKind,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        if a >= r {
            return Err("'a' must be smaller than 'r'");
        }
        const COS_PI_BY_4: f64 = ONE_BY_SQRT_2;
        let b = r - a;
        let c1 = a * SIN_PI_BY_8;
        let c2 = a * COS_PI_BY_4;
        let c3 = a * COS_PI_BY_8;
        let d1 = r * SIN_PI_BY_8;
        let d2 = r * COS_PI_BY_4;
        let d3 = r * COS_PI_BY_8;
        let m = a / 2.0;
        let n = a + b / 2.0;
        let e = n * COS_PI_BY_4;
        #[rustfmt::skip]
        let mut block_1 = Block::new(&[
            [0.0, 0.0],
            [  a, 0.0],
            [ c2,  c2],
            [0.0,   a],
            [  m, 0.0],
            [ c3,  c1],
            [ c1,  c3],
            [0.0,   m],
        ])?;
        #[rustfmt::skip]
        let mut block_2 = Block::new(&[
            [ a, 0.0],
            [ r, 0.0],
            [d2,  d2],
            [c2,  c2],
            [ n, 0.0],
            [d3,  d1],
            [ e,   e],
            [c3,  c1],
        ])?;
        #[rustfmt::skip]
        let mut block_3 = Block::new(&[
            [0.0,  a],
            [ c2, c2],
            [ d2, d2],
            [0.0,  r],
            [ c1, c3],
            [ e,   e],
            [ d1, d3],
            [0.0,  n],
        ])?;
        block_1.set_ndiv(&[na, na])?;
        block_2.set_ndiv(&[nb, na])?;
        block_3.set_ndiv(&[na, nb])?;
        let ct = Constraint2d::Circle(0.0, 0.0, r);
        block_2.set_edge_constraint(1, Some(ct.clone()))?;
        block_3.set_edge_constraint(2, Some(ct))?;
        let mesh_1 = block_1.subdivide(target)?;
        let mesh_2 = block_2.subdivide(target)?;
        let mesh_3 = block_3.subdivide(target)?;
        let mut mesh = join_meshes(&[&mesh_1, &mesh_2, &mesh_3])?;
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a mesh representing a quarter of a disk in 3D (extrusion along z) (A-version)
    ///
    /// ```text
    /// y ^
    ///   .
    /// r #**=---__
    ///   |        '*._
    ///   |            *._
    ///   |              .*.
    ///   |            .'   *.
    ///   |          .'       *
    ///   |---------'          *
    ///   |         |           *
    ///   |         |            *
    ///   |         |             *
    ///   |         |             #
    /// z o-----------------------# --> x
    ///                           r
    ///   |<---a--->|<-----b----->|
    ///   |<----------r---------->|
    /// ```
    ///
    /// # Input
    ///
    /// * `r` -- radius
    /// * `z` -- thickness (zmin = 0.0)
    /// * `na` -- number of divisions along 'a' on the x-y plane (must be > 0)
    /// * `nb` -- number of divisions along 'b' on the x-y plane (must be > 0)
    /// * `nz` -- number of divisions along 'z' (thickness) (must be > 0)
    /// * `target` -- [crate::shapes::GeoClass::Hex] shapes only
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn quarter_disk_3d_a(
        r: f64,
        z: f64,
        na: usize,
        nb: usize,
        nz: usize,
        target: GeoKind,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        let m = r / 2.0;
        let n = r / SQRT_2;
        let p = 1.15 * m / SQRT_2;
        #[rustfmt::skip]
        let mut block_1 = Block::new(&[
            [0.0, 0.0, 0.0],
            [  m, 0.0, 0.0],
            [  p,   p, 0.0],
            [0.0,   m, 0.0],
            [0.0, 0.0,   z],
            [  m, 0.0,   z],
            [  p,   p,   z],
            [0.0,   m,   z],
        ])?;
        #[rustfmt::skip]
        let mut block_2 = Block::new(&[
            [m, 0.0, 0.0],
            [r, 0.0, 0.0],
            [n,   n, 0.0],
            [p,   p, 0.0],
            [m, 0.0,   z],
            [r, 0.0,   z],
            [n,   n,   z],
            [p,   p,   z],
        ])?;
        #[rustfmt::skip]
        let mut block_3 = Block::new(&[
            [0.0, m, 0.0],
            [  p, p, 0.0],
            [  n, n, 0.0],
            [0.0, r, 0.0],
            [0.0, m,   z],
            [  p, p,   z],
            [  n, n,   z],
            [0.0, r,   z],
        ])?;
        block_1.set_ndiv(&[na, na, nz])?;
        block_2.set_ndiv(&[nb, na, nz])?;
        block_3.set_ndiv(&[na, nb, nz])?;
        let ct = Constraint3d::CylinderZ(0.0, 0.0, r);
        block_2.set_face_constraint(1, Some(ct.clone()))?;
        block_3.set_face_constraint(3, Some(ct))?;
        let mesh_1 = block_1.subdivide(target)?;
        let mesh_2 = block_2.subdivide(target)?;
        let mesh_3 = block_3.subdivide(target)?;
        let mut mesh = join_meshes(&[&mesh_1, &mesh_2, &mesh_3])?;
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a mesh representing a quarter of a disk in 3D (extrusion along z) (B-version)
    ///
    /// ```text
    /// y ^
    ///   .
    /// r #**=---__
    ///   |        '*._
    ///   |            *._
    ///   |               ..
    ///   |             .'  *.
    ///   |**=-__     .'      *
    ///   |      '*..'         *
    ///   |         \           *
    ///   |          '           *
    ///   |           |           *
    ///   |           |           #
    /// z o-----------------------# --> x
    ///                           r
    ///   |<----a---->|<----b---->|
    ///   |<----------r---------->|
    /// ```
    ///
    /// # Input
    ///
    /// * `a` -- distance such that the outer cells belong to a ring (must be < r)
    /// * `r` -- the radius
    /// * `z` -- thickness
    /// * `na` -- number of divisions along 'a' on the x-y plane (must be > 0)
    /// * `nb` -- number of divisions along 'b' on the x-y plane (must be > 0)
    /// * `nz` -- number of divisions along 'z' (thickness) (must be > 0)
    /// * `target` -- [crate::shapes::GeoClass::Hex] shapes only
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn quarter_disk_3d_b(
        a: f64,
        r: f64,
        z: f64,
        na: usize,
        nb: usize,
        nz: usize,
        target: GeoKind,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        if a >= r {
            return Err("'a' must be smaller than 'r'");
        }
        const COS_PI_BY_4: f64 = ONE_BY_SQRT_2;
        let b = r - a;
        let c1 = a * SIN_PI_BY_8;
        let c2 = a * COS_PI_BY_4;
        let c3 = a * COS_PI_BY_8;
        let d1 = r * SIN_PI_BY_8;
        let d2 = r * COS_PI_BY_4;
        let d3 = r * COS_PI_BY_8;
        let m = a / 2.0;
        let n = a + b / 2.0;
        let e = n * COS_PI_BY_4;
        let f = z / 2.0;
        #[rustfmt::skip]
        let mut block_1 = Block::new(&[
            [0.0, 0.0, 0.0],
            [  a, 0.0, 0.0],
            [ c2,  c2, 0.0],
            [0.0,   a, 0.0],
            [0.0, 0.0,   z],
            [  a, 0.0,   z],
            [ c2,  c2,   z],
            [0.0,   a,   z],
            [  m, 0.0, 0.0],
            [ c3,  c1, 0.0],
            [ c1,  c3, 0.0],
            [0.0,   m, 0.0],
            [  m, 0.0,   z],
            [ c3,  c1,   z],
            [ c1,  c3,   z],
            [0.0,   m,   z],
            [0.0, 0.0,   f],
            [  a, 0.0,   f],
            [ c2,  c2,   f],
            [0.0,   a,   f],
        ])?;
        #[rustfmt::skip]
        let mut block_2 = Block::new(&[
            [ a, 0.0, 0.0],
            [ r, 0.0, 0.0],
            [d2,  d2, 0.0],
            [c2,  c2, 0.0],
            [ a, 0.0,   z],
            [ r, 0.0,   z],
            [d2,  d2,   z],
            [c2,  c2,   z],
            [ n, 0.0, 0.0],
            [d3,  d1, 0.0],
            [ e,   e, 0.0],
            [c3,  c1, 0.0],
            [ n, 0.0,   z],
            [d3,  d1,   z],
            [ e,   e,   z],
            [c3,  c1,   z],
            [ a, 0.0,   f],
            [ r, 0.0,   f],
            [d2,  d2,   f],
            [c2,  c2,   f],
        ])?;
        #[rustfmt::skip]
        let mut block_3 = Block::new(&[
            [0.0,  a, 0.0],
            [ c2, c2, 0.0],
            [ d2, d2, 0.0],
            [0.0,  r, 0.0],
            [0.0,  a,   z],
            [ c2, c2,   z],
            [ d2, d2,   z],
            [0.0,  r,   z],
            [ c1, c3, 0.0],
            [ e,   e, 0.0],
            [ d1, d3, 0.0],
            [0.0,  n, 0.0],
            [ c1, c3,   z],
            [ e,   e,   z],
            [ d1, d3,   z],
            [0.0,  n,   z],
            [0.0,  a,   f],
            [ c2, c2,   f],
            [ d2, d2,   f],
            [0.0,  r,   f],
        ])?;
        block_1.set_ndiv(&[na, na, nz])?;
        block_2.set_ndiv(&[nb, na, nz])?;
        block_3.set_ndiv(&[na, nb, nz])?;
        let ct = Constraint3d::CylinderZ(0.0, 0.0, r);
        block_2.set_face_constraint(1, Some(ct.clone()))?;
        block_3.set_face_constraint(3, Some(ct))?;
        let mesh_1 = block_1.subdivide(target)?;
        let mesh_2 = block_2.subdivide(target)?;
        let mesh_3 = block_3.subdivide(target)?;
        let mut mesh = join_meshes(&[&mesh_1, &mesh_2, &mesh_3])?;
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a mesh representing a quarter of a plate with a hole in 2D
    ///
    /// ```text
    /// y ^
    ///   ---------------------------------
    ///   |                             .'|
    ///   |                           .'  |
    ///   |                         .'    |
    ///   |                       .'      |
    ///   #**=---__             .'        |
    ///   |        '*._       .'          |
    ///   |            *._  .'            |
    ///   |               .'              |
    ///   |             .'  *.            |
    ///   #**=-__     .'      *           |
    ///          '*..'         *          |
    ///   .         \           *         |
    ///              '           *        |
    ///   .           |          *        |
    ///               |          |        |
    ///   o   -   -   ---------------------  --> x
    ///   |<----r---->|<----a--->|<--b--->|
    ///   |<----------------l------------>|
    /// ```
    ///
    /// # Input
    ///
    /// * `r` -- the radius of the hole
    /// * `a` -- distance to make a ring around the hole
    /// * `b` -- the difference `l-(r+a)` with 'l' being the length of the square plate
    /// * `na` -- number of divisions along 'a' (must be > 0)
    /// * `nb` -- number of divisions along 'b' (must be > 0)
    /// * `n45` -- number of divisions along the 45 degrees angle
    /// * `target` -- [crate::shapes::GeoClass::Qua] shapes only
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn quarter_plate_hole_2d(
        r: f64,
        a: f64,
        b: f64,
        na: usize,
        nb: usize,
        n45: usize,
        target: GeoKind,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        const COS_PI_BY_4: f64 = ONE_BY_SQRT_2;
        let ra = r + a;
        let c1 = r * SIN_PI_BY_8;
        let c2 = r * COS_PI_BY_4;
        let c3 = r * COS_PI_BY_8;
        let d1 = ra * SIN_PI_BY_8;
        let d2 = ra * COS_PI_BY_4;
        let d3 = ra * COS_PI_BY_8;
        let m = r + a / 2.0;
        let n = ra + b / 2.0;
        let l = ra + b;
        let hl = l / 2.0;
        let e = (c2 + d2) / 2.0;
        let f = (d2 + l) / 2.0;
        #[rustfmt::skip]
        let mut block_1 = Block::new(&[
            [ r, 0.0],
            [ra, 0.0],
            [d2,  d2],
            [c2,  c2],
            [ m, 0.0],
            [d3,  d1],
            [ e,   e],
            [c3,  c1],
        ])?;
        #[rustfmt::skip]
        let mut block_2 = Block::new(&[
            [ c2, c2],
            [ d2, d2],
            [0.0, ra],
            [0.0,  r],
            [  e,  e],
            [ d1, d3],
            [0.0,  m],
            [ c1, c3],
        ])?;
        #[rustfmt::skip]
        let mut block_3 = Block::new(&[
            [ ra, 0.0],
            [  l, 0.0],
            [  l,   l],
            [ d2,  d2],
            [  n, 0.0],
            [  l,  hl],
            [  f,   f],
            [ d3,  d1],
        ])?;
        #[rustfmt::skip]
        let mut block_4 = Block::new(&[
            [ d2, d2],
            [  l,  l],
            [0.0,  l],
            [0.0, ra],
            [  f,  f],
            [ hl,  l],
            [0.0,  n],
            [ d1, d3],
        ])?;
        let ct_r = Constraint2d::Circle(0.0, 0.0, r);
        let ct_ra = Constraint2d::Circle(0.0, 0.0, ra);
        block_1.set_edge_constraint(3, Some(ct_r.clone()))?;
        block_1.set_edge_constraint(1, Some(ct_ra.clone()))?;
        block_1.set_ndiv(&[na, n45])?;
        block_2.set_edge_constraint(3, Some(ct_r))?;
        block_2.set_edge_constraint(1, Some(ct_ra.clone()))?;
        block_2.set_ndiv(&[na, n45])?;
        block_3.set_edge_constraint(3, Some(ct_ra.clone()))?;
        block_3.set_ndiv(&[nb, n45])?;
        block_4.set_edge_constraint(3, Some(ct_ra.clone()))?;
        block_4.set_ndiv(&[nb, n45])?;
        let mesh_1 = block_1.subdivide(target)?;
        let mesh_2 = block_2.subdivide(target)?;
        let mesh_3 = block_3.subdivide(target)?;
        let mesh_4 = block_4.subdivide(target)?;
        let mut mesh = join_meshes(&[&mesh_1, &mesh_2, &mesh_3, &mesh_4])?;
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a mesh representing a quarter of a plate with a hole in 3D (extrusion along z)
    ///
    /// ```text
    /// y ^
    ///   ---------------------------------
    ///   |                             .'|
    ///   |                           .'  |
    ///   |                         .'    |
    ///   |                       .'      |
    ///   #**=---__             .'        |
    ///   |        '*._       .'          |
    ///   |            *._  .'            |
    ///   |               .'              |
    ///   |             .'  *.            |
    ///   #**=-__     .'      *           |
    ///          '*..'         *          |
    ///   .         \           *         |
    ///              '           *        |
    ///   .           |          *        |
    ///               |          |        |
    /// z o   -   -   ---------------------  --> x
    ///   |<----r---->|<----a--->|<--b--->|
    ///   |<----------------l------------>|
    /// ```
    ///
    /// # Input
    ///
    /// * `r` -- the radius of the hole
    /// * `a` -- distance to make a ring around the hole
    /// * `b` -- the difference `l-(r+a)` with 'l' being the length of the square plate
    /// * `z` -- thickness (zmin = 0)
    /// * `na` -- number of divisions along 'a' (must be > 0)
    /// * `nb` -- number of divisions along 'b' (must be > 0)
    /// * `n45` -- number of divisions along the 45 degrees angle
    /// * `nz` -- number of divisions along 'z' (must be > 0)
    /// * `target` -- [crate::shapes::GeoClass::Hex] shapes only
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn quarter_plate_hole_3d(
        r: f64,
        a: f64,
        b: f64,
        z: f64,
        na: usize,
        nb: usize,
        n45: usize,
        nz: usize,
        target: GeoKind,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        const COS_PI_BY_4: f64 = ONE_BY_SQRT_2;
        let ra = r + a;
        let c1 = r * SIN_PI_BY_8;
        let c2 = r * COS_PI_BY_4;
        let c3 = r * COS_PI_BY_8;
        let d1 = ra * SIN_PI_BY_8;
        let d2 = ra * COS_PI_BY_4;
        let d3 = ra * COS_PI_BY_8;
        let m = r + a / 2.0;
        let n = ra + b / 2.0;
        let l = ra + b;
        let hl = l / 2.0;
        let e = (c2 + d2) / 2.0;
        let f = (d2 + l) / 2.0;
        let hz = z / 2.0;
        #[rustfmt::skip]
        let mut block_1 = Block::new(&[
            [ r, 0.0, 0.0],
            [ra, 0.0, 0.0],
            [d2,  d2, 0.0],
            [c2,  c2, 0.0],
            [ r, 0.0,   z],
            [ra, 0.0,   z],
            [d2,  d2,   z],
            [c2,  c2,   z],
            [ m, 0.0, 0.0],
            [d3,  d1, 0.0],
            [ e,   e, 0.0],
            [c3,  c1, 0.0],
            [ m, 0.0,   z],
            [d3,  d1,   z],
            [ e,   e,   z],
            [c3,  c1,   z],
            [ r, 0.0,  hz],
            [ra, 0.0,  hz],
            [d2,  d2,  hz],
            [c2,  c2,  hz],
        ])?;
        #[rustfmt::skip]
        let mut block_2 = Block::new(&[
            [ c2, c2, 0.0],
            [ d2, d2, 0.0],
            [0.0, ra, 0.0],
            [0.0,  r, 0.0],
            [ c2, c2,   z],
            [ d2, d2,   z],
            [0.0, ra,   z],
            [0.0,  r,   z],
            [  e,  e, 0.0],
            [ d1, d3, 0.0],
            [0.0,  m, 0.0],
            [ c1, c3, 0.0],
            [  e,  e,   z],
            [ d1, d3,   z],
            [0.0,  m,   z],
            [ c1, c3,   z],
            [ c2, c2,  hz],
            [ d2, d2,  hz],
            [0.0, ra,  hz],
            [0.0,  r,  hz],
        ])?;
        #[rustfmt::skip]
        let mut block_3 = Block::new(&[
            [ ra, 0.0, 0.0],
            [  l, 0.0, 0.0],
            [  l,   l, 0.0],
            [ d2,  d2, 0.0],
            [ ra, 0.0,   z],
            [  l, 0.0,   z],
            [  l,   l,   z],
            [ d2,  d2,   z],
            [  n, 0.0, 0.0],
            [  l,  hl, 0.0],
            [  f,   f, 0.0],
            [ d3,  d1, 0.0],
            [  n, 0.0,   z],
            [  l,  hl,   z],
            [  f,   f,   z],
            [ d3,  d1,   z],
            [ ra, 0.0,  hz],
            [  l, 0.0,  hz],
            [  l,   l,  hz],
            [ d2,  d2,  hz],
        ])?;
        #[rustfmt::skip]
        let mut block_4 = Block::new(&[
            [ d2, d2, 0.0],
            [  l,  l, 0.0],
            [0.0,  l, 0.0],
            [0.0, ra, 0.0],
            [ d2, d2,   z],
            [  l,  l,   z],
            [0.0,  l,   z],
            [0.0, ra,   z],
            [  f,  f, 0.0],
            [ hl,  l, 0.0],
            [0.0,  n, 0.0],
            [ d1, d3, 0.0],
            [  f,  f,   z],
            [ hl,  l,   z],
            [0.0,  n,   z],
            [ d1, d3,   z],
            [ d2, d2,  hz],
            [  l,  l,  hz],
            [0.0,  l,  hz],
            [0.0, ra,  hz],
        ])?;
        let ct_r = Constraint3d::CylinderZ(0.0, 0.0, r);
        let ct_ra = Constraint3d::CylinderZ(0.0, 0.0, ra);
        block_1.set_face_constraint(0, Some(ct_r.clone()))?;
        block_1.set_face_constraint(1, Some(ct_ra.clone()))?;
        block_1.set_ndiv(&[na, n45, nz])?;
        block_2.set_face_constraint(0, Some(ct_r))?;
        block_2.set_face_constraint(1, Some(ct_ra.clone()))?;
        block_2.set_ndiv(&[na, n45, nz])?;
        block_3.set_face_constraint(0, Some(ct_ra.clone()))?;
        block_3.set_ndiv(&[nb, n45, nz])?;
        block_4.set_face_constraint(0, Some(ct_ra.clone()))?;
        block_4.set_ndiv(&[nb, n45, nz])?;
        let mesh_1 = block_1.subdivide(target)?;
        let mesh_2 = block_2.subdivide(target)?;
        let mesh_3 = block_3.subdivide(target)?;
        let mesh_4 = block_4.subdivide(target)?;
        let mut mesh = join_meshes(&[&mesh_1, &mesh_2, &mesh_3, &mesh_4])?;
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }

    /// Generates a rectangle with horizontal layers
    ///
    /// ```text
    /// n is the number of horizontal levels
    /// n_layer = n - 1
    ///
    ///         xa        xb             xc
    /// y[n-1]  o---------o---------------o
    ///         |         |               |
    ///         |         |               | << ny[n-2]
    ///         |         |               |
    /// y[n-2]  o---------o---------------o
    ///         |         |               |
    ///                . . . . . . .        << ny[1]
    ///         |         |               |
    /// y[1]    o---------o---------------o
    ///         |         |               | << ny[0]
    /// y[0]    o---------o---------------o
    ///         xa        xb             xc
    ///                   na           nb
    /// ```
    ///
    /// # Input
    ///
    /// * `xa` -- minimum x-coordinate
    /// * `xb` -- (optional) a transitional x-coordinate (e.g., to accommodate a "footing" width)
    /// * `xc` -- maximum x-coordinate
    /// * `na` -- If `xb` is Some value, `na` is the number of spacings between `xa` and `xb`.
    ///   Otherwise, if `xb` is None, `na` is the number of spacings between `xa` and `xc`.
    ///   `na` must be greater than 0.
    /// * `nb` -- If `xb` is Some value, `nb` is the number of spacings between `xb` and `xc`.
    ///   Otherwise, if `xb` is None, `nb` is ignored.
    ///   `nb` must be greater than 0.
    /// * `y` -- is a list of increasing y-coordinates, including the first and last y-coordinate
    ///   The length of `y` must be greater than or equal to 2.
    /// * `ny` -- is the number of spacings between `y[i]` and `y[i+1]`. The length of `ny`, which
    ///   is equal to the number of layers, must be equal to the length of `y` minus one, i.e.,
    ///   `n_layer = ny.len() = y.len() - 1`
    /// * `markers` -- is a list of markers for each layer; it's length is equal to `n_layer`
    /// * `target` -- is the resulting GeoKind and must be a [crate::shapes::GeoClass::Qua]
    /// * `renumber` -- renumbers the points to minimize the bandwidth of the associated graph's matrix
    pub fn rectangle(
        xa: f64,
        xb: Option<f64>,
        xc: f64,
        na: usize,
        nb: usize,
        y: &[f64],
        ny: &[usize],
        markers: &[i32],
        target: GeoKind,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        if xc <= xa {
            return Err("xc must be > xa");
        }
        if let Some(xxb) = xb {
            if xxb <= xa || xxb >= xc {
                return Err("xb must satisfy: xa < xb < xc");
            }
        }
        if na < 1 || nb < 1 {
            return Err("na and nb must be > 0");
        }
        if y.len() < 2 {
            return Err("y.len() must be ≥ 2");
        }
        let n_layer = y.len() - 1;
        if ny.len() != n_layer {
            return Err("ny.len() must be equal to n_layer = y.len() - 1");
        }
        if markers.len() != n_layer {
            return Err("markers.len() must be equal to n_layer = y.len() - 1");
        }
        let mut meshes = Vec::new();
        let mut ya = y[0];
        if let Some(xxb) = xb {
            for l in 0..n_layer {
                let yb = y[l + 1];
                if yb <= ya {
                    return Err("y values must be sorted ascending");
                }
                let mut ba = Block::new(&[[xa, ya], [xxb, ya], [xxb, yb], [xa, yb]])?;
                let mut bb = Block::new(&[[xxb, ya], [xc, ya], [xc, yb], [xxb, yb]])?;
                ba.set_ndiv(&[na, ny[l]])?;
                bb.set_ndiv(&[nb, ny[l]])?;
                ba.set_marker(markers[l]);
                bb.set_marker(markers[l]);
                meshes.push(ba.subdivide(target)?);
                meshes.push(bb.subdivide(target)?);
                ya = yb;
            }
        } else {
            for l in 0..n_layer {
                let yb = y[l + 1];
                if yb <= ya {
                    return Err("y values must be sorted ascending");
                }
                let mut block = Block::new(&[[xa, ya], [xc, ya], [xc, yb], [xa, yb]])?;
                block.set_ndiv(&[na, ny[l]])?;
                block.set_marker(markers[l]);
                meshes.push(block.subdivide(target)?);
                ya = yb;
            }
        }
        let mut mesh = if meshes.len() == 1 {
            meshes.pop().unwrap()
        } else {
            join_meshes(&meshes.iter().collect::<Vec<_>>())?
        };
        if renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use super::Structured;
    use crate::geometry::point_point_distance;
    use crate::graph::GraphUnd;
    use crate::mesh::{Blocks2d, Blocks3d, Color, Constraint2d, Constraint3d, Draw, Mesh, Stroke};
    use crate::shapes::GeoKind;
    use russell_lab::{approx_eq, array_approx_eq};

    const SAVE_FIGURE: bool = false;
    const MAX_NPOINT_PRINT: usize = 200;

    fn print_bandwidth(mesh: &mut Mesh) {
        let graph = GraphUnd::from_mesh(mesh, true, false).unwrap();
        if mesh.points.len() < MAX_NPOINT_PRINT {
            graph.print_non_zero_pattern();
        }
        GraphUnd::renumber_mesh(mesh, false).unwrap();
        let graph_after = GraphUnd::from_mesh(mesh, true, false).unwrap();
        if mesh.points.len() < MAX_NPOINT_PRINT {
            graph_after.print_non_zero_pattern();
        }
        println!("bandwidth (before) = {}", graph.calc_bandwidth());
        println!("bandwidth (after)  = {}", graph_after.calc_bandwidth());
    }

    fn draw(mesh: &Mesh, larger: bool, filename: &str) {
        let mut draw = Draw::new();
        draw.show_cell_ids(true).show_point_ids(true);
        if larger {
            draw.set_size(600.0, 600.0);
        }
        draw.all(mesh, filename).unwrap();
    }

    #[test]
    fn from_blocks_2d_works() {
        let r = 0.866;
        let w = 2.0;
        let h = 1.0;
        let l = h / 2.0;
        let m = f64::sqrt(r * r - l * l);
        //     -100        -200
        // 3-----------2-----------5
        // |           |           |
        // |           |           |
        // |           |           |
        // |           |           |
        // 0-----------1-----------4
        let blocks = Blocks2d {
            points: vec![
                (0.0, 0.0),     // 0
                (w / 2.0, 0.0), // 1
                (w / 2.0, h),   // 2
                (0.0, h),       // 3
                (w, 0.0),       // 4
                (w, h),         // 5
            ],
            regions: vec![
                (1, 0, 1, 2, 3), // marker, p1, p2, p3, p4
                (2, 1, 4, 5, 2),
            ],
            div_weights: vec![
                (Vec::new(), Vec::new()), // default number of divisions and weighting
                (vec![1.0], vec![1.0]),   // one division with weight 1.0 along each direction
            ],
            edge_constraints: vec![
                None,                                         // block 0
                Some((1, Constraint2d::Circle(w + m, l, r))), // block 1
            ],
            marked_edges: vec![(-100, 3, 2), (-200, 2, 5)],
        };
        // blocks.write_json("/tmp/gemlab/example_qua_input.json").unwrap();

        let mesh = Structured::from_blocks_2d(&blocks, GeoKind::Qua8, false).unwrap();

        if SAVE_FIGURE {
            let mut draw = Draw::new();
            draw.show_point_ids(true)
                .show_point_marker(true)
                .show_cell_ids(true)
                .show_cell_marker(true)
                .show_edge_markers(true);
            draw.set_size(800.0, 300.0).set_annotation(|canvas, layout| {
                let stroke = Stroke::hairline();
                canvas.circle(layout.map([w + m, l]), r * layout.scale(), &stroke, None);
            });
            draw.all(&mesh, "/tmp/gemlab/test_from_blocks_2d.svg").unwrap();
        }

        mesh.check_overlapping_points(0.01).unwrap();
        mesh.check_all().unwrap();
        assert_eq!(mesh.points.len(), 26);
        assert_eq!(mesh.cells.len(), 5);
        array_approx_eq(&mesh.points[2].coords, &[0.5, l], 1e-15);
        array_approx_eq(&mesh.points[9].coords, &[1.0, l], 1e-15);
        array_approx_eq(&mesh.points[22].coords, &[w, h], 1e-15);
        array_approx_eq(&mesh.points[24].coords, &[w + m - r, l], 1e-15);
        assert_eq!(mesh.cells[0].marker, 1);
        assert_eq!(mesh.cells[3].marker, 1);
        assert_eq!(mesh.cells[4].marker, 2);
        assert_eq!(mesh.marked_edges, &[(-100, 13, 14), (-100, 13, 18), (-200, 18, 22)]);
    }

    #[test]
    fn from_blocks_2d_works_2() {
        let blocks = Blocks2d::read_json("data/input/example_qua_input.json").unwrap();
        let mesh = Structured::from_blocks_2d(&blocks, GeoKind::Qua8, false).unwrap();

        if SAVE_FIGURE {
            let mut draw = Draw::new();
            draw.show_point_ids(false)
                .show_point_marker(true)
                .show_cell_ids(true)
                .show_cell_marker(true)
                .show_edge_markers(true)
                .set_size(600.0, 600.0);
            draw.all(&mesh, "/tmp/gemlab/test_from_blocks_2d_2.svg").unwrap();
        }

        mesh.check_overlapping_points(0.01).unwrap();
        mesh.check_all().unwrap();
        assert_eq!(mesh.points.len(), 37);
        assert_eq!(mesh.cells.len(), 8);
    }

    #[test]
    fn from_blocks_3d_works() {
        let r = 0.866;
        let w = 2.0;
        let h = 1.0;
        let l = h / 2.0;
        let m = f64::sqrt(r * r - l * l);
        //               z
        //               |       -1
        //               6-------------------9
        //              /.                  /|
        //             / .                 / |
        //            /  .    -200      -2/  |
        //           /   .               /   |
        //          /    .              /    |
        //         7-------------------8     |
        //        /.     .            /|     |
        //       / .     .           / |     |-3
        //      /  .     .          /  |     |
        //     /   .     .         /   |     |
        //    /    .     .        /    |     |
        //  10==================11     |     |
        //   |     .     .       |     |     |
        //   |     .     .       |     |     |
        //   |     .     0 - - - | - - | - - 3 ---y
        //   |     .    /        |     |    /
        //   |     .   /         | -3  |   /
        //   |     .  /          |  0  |  /
        //   |     . /  -100     |  0  | /
        //   |     ./            |     |/
        //   |     1 - - - - - - | - - 2
        //   |    /              |    /
        //   |   /               |   /
        //   |  /                |  /
        //   | /                 | /
        //   |/                  |/
        //   4===================5
        //  /        -4
        // x
        let blocks = Blocks3d {
            points: vec![
                (0.0, 0.0, 0.0), //  0
                (1.0, 0.0, 0.0), //  1
                (1.0, 1.0, 0.0), //  2
                (0.0, 1.0, 0.0), //  3
                (2.0, 0.0, 0.0), //  4
                (2.0, 1.0, 0.0), //  5
                (0.0, 0.0, 1.0), //  6
                (1.0, 0.0, 1.0), //  7
                (1.0, 1.0, 1.0), //  8
                (0.0, 1.0, 1.0), //  9
                (2.0, 0.0, 1.0), // 10
                (2.0, 1.0, 1.0), // 11
            ],
            regions: vec![
                (1, 0, 1, 2, 3, 6, 7, 8, 9), // marker, p1, p2, p3, p4, p5, p6, p7, p8
                (2, 1, 4, 5, 2, 7, 10, 11, 8),
            ],
            div_weights: vec![
                (vec![1.0], vec![1.0], vec![1.0, 1.0]), // b0
                (vec![1.0], vec![1.0], vec![1.0, 1.0]), // b1
            ],
            face_constraints: vec![
                None,                                            // block 0
                Some((1, Constraint3d::CylinderZ(w + m, l, r))), // block 1
            ],
            marked_edges: vec![(-4, 4, 5), (-3, 9, 3), (-1, 6, 9), (-2, 8, 9)],
            marked_faces: vec![(-100, 4, 5, 11, 10), (-200, 6, 7, 8, 9), (-300, 11, 8, 2, 5)],
        };
        // blocks.write_json("/tmp/gemlab/example_hex_input.json").unwrap();

        let mesh = Structured::from_blocks_3d(&blocks, GeoKind::Hex20, false).unwrap();

        if SAVE_FIGURE {
            let mut draw = Draw::new();
            draw.show_point_ids(true)
                .show_point_marker(true)
                .show_cell_ids(true)
                .show_cell_marker(true);
            draw.set_size(1000.0, 1000.0).set_annotation_3d(|canvas, camera| {
                let stroke = Stroke::hairline()
                    .with_width(1.0)
                    .with_color(Color::new(0xd6, 0x8b, 0x13));
                const NSEG: usize = 32;
                let xc = w + m;
                let yc = l;
                for z in [0.0, 1.0] {
                    let mut points = Vec::with_capacity(NSEG + 1);
                    for k in 0..=NSEG {
                        let angle = 2.0 * std::f64::consts::PI * (k as f64) / (NSEG as f64);
                        let (sin, cos) = angle.sin_cos();
                        points.push(camera.map([xc + r * cos, yc + r * sin, z]));
                    }
                    canvas.polyline(&points, &stroke);
                }
                for k in 0..4 {
                    let angle = 0.5 * std::f64::consts::PI * (k as f64);
                    let (sin, cos) = angle.sin_cos();
                    let p0 = camera.map([xc + r * cos, yc + r * sin, 0.0]);
                    let p1 = camera.map([xc + r * cos, yc + r * sin, 1.0]);
                    canvas.line(p0, p1, &stroke);
                }
            });
            draw.all(&mesh, "/tmp/gemlab/test_from_blocks_3d.svg").unwrap();
        }

        mesh.check_overlapping_points(0.01).unwrap();
        mesh.check_all().unwrap();
        assert_eq!(mesh.points.len(), 51);
        assert_eq!(mesh.cells.len(), 4);
        array_approx_eq(&mesh.points[6].coords, &[1.0, 1.0, 0.5], 1e-15);
        array_approx_eq(&mesh.points[32].coords, &[2.0, 0.0, 0.0], 1e-15);
        array_approx_eq(&mesh.points[40].coords, &[w + m - r, 0.5, 0.5], 1e-15);
        array_approx_eq(&mesh.points[47].coords, &[w + m - r, 0.5, 1.0], 1e-15);
        array_approx_eq(&mesh.points[45].coords, &[2.0, 1.0, 1.0], 1e-15);
        assert_eq!(mesh.cells[0].marker, 1);
        assert_eq!(mesh.cells[1].marker, 1);
        assert_eq!(mesh.cells[2].marker, 2);
        assert_eq!(mesh.cells[3].marker, 2);
        // println!("{}", mesh);
        assert_eq!(
            mesh.marked_edges,
            &[
                (-3, 3, 7), //
                (-3, 7, 23),
                (-1, 20, 23),
                (-2, 22, 23),
                (-4, 32, 33),
            ]
        );
        assert_eq!(
            mesh.marked_faces,
            &[
                (-300, 2, 6, 33, 35),
                (-300, 6, 22, 35, 45),
                (-200, 20, 21, 22, 23),
                (-100, 32, 33, 34, 35),
                (-100, 34, 35, 44, 45)
            ]
        );
    }

    #[test]
    fn quarter_ring_2d_captures_errors() {
        assert_eq!(
            Structured::quarter_ring_2d(3.0, 6.0, &[], 1, GeoKind::Qua16, false).err(),
            Some("the length of wr must be ≥ 1")
        );
        assert_eq!(
            Structured::quarter_ring_2d(3.0, 6.0, &[0.0], 1, GeoKind::Qua16, false).err(),
            Some("the sum of wr must be ≥ 1.0")
        );
        assert_eq!(
            Structured::quarter_ring_2d(3.0, 6.0, &[1.0], 0, GeoKind::Qua16, false).err(),
            Some("na must be ≥ 1")
        );
    }

    #[test]
    fn quarter_ring_2d_works() {
        let mesh = Structured::quarter_ring_2d(3.0, 6.0, &[1.0], 1, GeoKind::Qua16, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.points.len(), 16);
        assert_eq!(mesh.cells.len(), 1);
        for p in [0, 11, 7, 3] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 3.0, 1e-15);
        }
        for p in [4, 12, 15, 10] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 4.0, 1e-15);
        }
        for p in [8, 13, 14, 6] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 5.0, 1e-15);
        }
        for p in [1, 5, 9, 2] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_quarter_ring_2d.svg");
        }
    }

    #[test]
    fn quarter_ring_3d_captures_errors() {
        assert_eq!(
            Structured::quarter_ring_3d(3.0, 6.0, 2.0, &[], 1, 1, GeoKind::Hex8, false).err(),
            Some("the length of wr must be ≥ 1")
        );
        assert_eq!(
            Structured::quarter_ring_3d(3.0, 6.0, 2.0, &[0.0], 1, 1, GeoKind::Hex8, false).err(),
            Some("the sum of wr must be ≥ 1.0")
        );
        assert_eq!(
            Structured::quarter_ring_3d(3.0, 6.0, 2.0, &[1.0], 0, 1, GeoKind::Hex8, false).err(),
            Some("na must be ≥ 1")
        );
        assert_eq!(
            Structured::quarter_ring_3d(3.0, 6.0, 2.0, &[1.0], 1, 0, GeoKind::Hex8, false).err(),
            Some("nz must be ≥ 1")
        );
    }

    #[test]
    fn quarter_ring_3d_works() {
        let mut mesh = Structured::quarter_ring_3d(3.0, 6.0, 2.0, &[1.0], 2, 1, GeoKind::Hex32, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.points.len(), 52);
        assert_eq!(mesh.cells.len(), 2);
        for p in [0, 15, 14, 3, 41, 40, 33] {
            let d = point_point_distance(&mesh.points[p].coords[0..2], &[0.0, 0.0]).unwrap();
            approx_eq(d, 3.0, 1e-15);
        }
        for p in [1, 10, 11, 2, 36, 37, 32] {
            let d = point_point_distance(&mesh.points[p].coords[0..2], &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, true, "/tmp/gemlab/test_quarter_ring_3d.svg");
        }
        if false {
            print_bandwidth(&mut mesh);
        }
    }

    #[test]
    fn quarter_disk_2d_a_works_qua8() {
        let mesh = Structured::quarter_disk_2d_a(6.0, 1, 1, GeoKind::Qua8, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.points.len(), 16);
        assert_eq!(mesh.cells.len(), 3);
        for p in [8, 11, 9, 14, 13] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_quarter_disk_2d_a_qua8.svg");
        }
    }

    #[test]
    fn quarter_disk_2d_a_works_qua8_finer() {
        let mesh = Structured::quarter_disk_2d_a(6.0, 3, 3, GeoKind::Qua8, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.points.len(), 100);
        assert_eq!(mesh.cells.len(), 27);
        for p in [50, 53, 51, 62, 61, 71, 70, 99, 96, 98, 91, 94, 92] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_quarter_disk_2d_a_qua8_finer.svg");
        }
    }

    #[test]
    fn quarter_disk_2d_a_works_qua16() {
        let mesh = Structured::quarter_disk_2d_a(6.0, 1, 1, GeoKind::Qua16, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.points.len(), 37);
        assert_eq!(mesh.cells.len(), 3);
        for p in [16, 19, 22, 17, 29, 31, 28] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_quarter_disk_2d_a_qua16.svg");
        }
    }

    #[test]
    fn quarter_disk_2d_b_captures_errors() {
        assert_eq!(
            Structured::quarter_disk_2d_b(6.1, 6.0, 1, 1, GeoKind::Qua8, false).err(),
            Some("'a' must be smaller than 'r'")
        );
    }

    #[test]
    fn quarter_disk_2d_b_works_qua8() {
        let mesh = Structured::quarter_disk_2d_b(3.0, 6.0, 1, 1, GeoKind::Qua8, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.points.len(), 16);
        assert_eq!(mesh.cells.len(), 3);
        for p in [8, 11, 9, 14, 13] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_quarter_disk_2d_b_qua8.svg");
        }
    }

    #[test]
    fn quarter_disk_2d_b_works_qua8_finer() {
        let mesh = Structured::quarter_disk_2d_b(3.0, 6.0, 3, 3, GeoKind::Qua8, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.points.len(), 100);
        assert_eq!(mesh.cells.len(), 27);
        for p in [50, 53, 51, 62, 61, 71, 70, 99, 96, 98, 91, 94, 92] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, true, "/tmp/gemlab/test_quarter_disk_2d_b_qua8_finer.svg");
        }
    }

    #[test]
    fn quarter_disk_2d_b_works_qua16() {
        let mesh = Structured::quarter_disk_2d_b(3.0, 6.0, 1, 1, GeoKind::Qua16, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.points.len(), 37);
        assert_eq!(mesh.cells.len(), 3);
        for p in [16, 19, 22, 17, 29, 31, 28] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_quarter_disk_2d_b_qua16.svg");
        }
    }

    #[test]
    fn quarter_disk_3d_a_works_hex32() {
        let mesh = Structured::quarter_disk_3d_a(6.0, 1.5, 1, 1, 1, GeoKind::Hex32, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.cells.len(), 3);
        for p in [
            32, 38, 39, 33, 54, 55, 52, // z-min
            48, 50, 62, // z-1/3
            49, 51, 63, // z-2/3
            34, 44, 45, 35, 58, 59, 53, // z-max
        ] {
            let d = point_point_distance(&mesh.points[p].coords[0..2], &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, true, "/tmp/gemlab/test_quarter_disk_3d_a_hex32.svg");
        }
    }

    #[test]
    fn quarter_disk_3d_b_captures_errors() {
        assert_eq!(
            Structured::quarter_disk_3d_b(6.1, 6.0, 1.5, 1, 1, 1, GeoKind::Hex32, false).err(),
            Some("'a' must be smaller than 'r'")
        );
    }

    #[test]
    fn quarter_disk_3d_b_works_hex32() {
        let mesh = Structured::quarter_disk_3d_b(3.0, 6.0, 1.5, 1, 1, 1, GeoKind::Hex32, false).unwrap();
        mesh.check_overlapping_points(0.02).unwrap();
        assert_eq!(mesh.cells.len(), 3);
        for p in [
            32, 38, 39, 33, 54, 55, 52, // z-min
            48, 50, 62, // z-1/3
            49, 51, 63, // z-2/3
            34, 44, 45, 35, 58, 59, 53, // z-max
        ] {
            let d = point_point_distance(&mesh.points[p].coords[0..2], &[0.0, 0.0]).unwrap();
            approx_eq(d, 6.0, 1e-15);
        }
        if SAVE_FIGURE {
            draw(&mesh, true, "/tmp/gemlab/test_quarter_disk_3d_b_hex32.svg");
        }
    }

    #[test]
    fn quarter_plate_hole_2d_works() {
        let mesh = Structured::quarter_plate_hole_2d(1.0, 1.0, 1.0, 1, 1, 1, GeoKind::Qua12, false).unwrap();
        assert_eq!(mesh.points.len(), 33);
        assert_eq!(mesh.cells.len(), 4);
        mesh.check_overlapping_points(0.01).unwrap();
        for p in [0, 11, 7, 3, 19, 16, 13] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 1.0, 1e-15);
        }
        for p in [1, 5, 9, 2, 14, 17, 12] {
            let d = point_point_distance(&mesh.points[p].coords, &[0.0, 0.0]).unwrap();
            approx_eq(d, 2.0, 1e-15);
        }
        assert_eq!(mesh.points[21].coords, &[3.0, 3.0]);
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_quarter_plate_hole_2d.svg");
        }
    }

    #[test]
    fn quarter_plate_hole_3d_works() {
        let mesh = Structured::quarter_plate_hole_3d(1.0, 1.0, 1.0, 1.5, 1, 1, 1, 1, GeoKind::Hex32, false).unwrap();
        assert_eq!(mesh.points.len(), 66 + 18);
        assert_eq!(mesh.cells.len(), 4);
        mesh.check_overlapping_points(0.01).unwrap();
        // z-min
        for p in [0, 1, 2, 32, 33, 52, 53, 72] {
            assert_eq!(mesh.points[p].coords[2], 0.0);
        }
        // z-max
        for p in [4, 5, 6, 7, 34, 35, 54, 55, 73] {
            assert_eq!(mesh.points[p].coords[2], 1.5);
        }
        // hole/inner
        for p in [0, 15, 14, 3, 41, 40, 33] {
            let d = point_point_distance(&mesh.points[p].coords[0..2], &[0.0, 0.0]).unwrap();
            approx_eq(d, 1.0, 1e-15);
        }
        // hole/outer (ring)
        for p in [1, 10, 11, 2, 36, 37, 32] {
            let d = point_point_distance(&mesh.points[p].coords[0..2], &[0.0, 0.0]).unwrap();
            approx_eq(d, 2.0, 1e-15);
        }
        array_approx_eq(&mesh.points[26].coords, &[2.0, 0.0, 0.5], 1e-15);
        array_approx_eq(&mesh.points[49].coords, &[0.0, 2.0, 1.0], 1e-15);
        array_approx_eq(&mesh.points[70].coords, &[3.0, 3.0, 0.5], 1e-15);
        if SAVE_FIGURE {
            draw(&mesh, true, "/tmp/gemlab/test_quarter_plate_hole_3d.svg");
        }
    }

    #[test]
    fn rectangle_handles_errors() {
        assert_eq!(
            Structured::rectangle(0.0, None, -1.0, 1, 1, &[1.0, 2.0], &[1], &[10], GeoKind::Qua4, false).err(),
            Some("xc must be > xa")
        );
        assert_eq!(
            Structured::rectangle(
                0.0,
                Some(0.0),
                1.0,
                1,
                1,
                &[1.0, 2.0],
                &[1],
                &[10],
                GeoKind::Qua4,
                false
            )
            .err(),
            Some("xb must satisfy: xa < xb < xc")
        );
        assert_eq!(
            Structured::rectangle(0.0, None, 1.0, 0, 1, &[1.0, 2.0], &[1], &[10], GeoKind::Qua4, false).err(),
            Some("na and nb must be > 0")
        );
        assert_eq!(
            Structured::rectangle(0.0, None, 1.0, 1, 0, &[1.0, 2.0], &[1], &[10], GeoKind::Qua4, false).err(),
            Some("na and nb must be > 0")
        );
        assert_eq!(
            Structured::rectangle(0.0, None, 1.0, 1, 1, &[1.0], &[1], &[10], GeoKind::Qua4, false).err(),
            Some("y.len() must be ≥ 2")
        );
        assert_eq!(
            Structured::rectangle(0.0, None, 1.0, 1, 1, &[1.0, 2.0], &[], &[10], GeoKind::Qua4, false).err(),
            Some("ny.len() must be equal to n_layer = y.len() - 1")
        );
        assert_eq!(
            Structured::rectangle(0.0, None, 1.0, 1, 1, &[1.0, 2.0], &[1], &[], GeoKind::Qua4, false).err(),
            Some("markers.len() must be equal to n_layer = y.len() - 1")
        );
        assert_eq!(
            Structured::rectangle(0.0, None, 1.0, 1, 1, &[2.0, 2.0], &[1], &[10], GeoKind::Qua4, false).err(),
            Some("y values must be sorted ascending")
        );
        assert_eq!(
            Structured::rectangle(0.0, None, 1.0, 1, 1, &[1.0, 2.0], &[1], &[10], GeoKind::Tri3, false).err(),
            Some("in 2D, the GeoClass of target must be Qua")
        );
        assert_eq!(
            Structured::rectangle(
                0.0,
                Some(0.5),
                1.0,
                1,
                1,
                &[2.0, 2.0],
                &[1],
                &[10],
                GeoKind::Qua4,
                false
            )
            .err(),
            Some("y values must be sorted ascending")
        );
        assert_eq!(
            Structured::rectangle(
                0.0,
                Some(0.5),
                1.0,
                1,
                1,
                &[1.0, 2.0],
                &[1],
                &[10],
                GeoKind::Tri3,
                false
            )
            .err(),
            Some("in 2D, the GeoClass of target must be Qua")
        );
    }

    #[test]
    fn rectangle_works() {
        let (xa, xc, na, nb) = (1.0, 3.0, 1, 1);
        let target = GeoKind::Qua4;

        // one column / one layer = single cell -------------------------------

        let mesh = Structured::rectangle(xa, None, xc, na, nb, &[2.0, 5.0], &[1], &[10], target, false).unwrap();
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_layered_rectangle_1.svg");
        }
        mesh.check_overlapping_points(1e-2).unwrap();
        mesh.check_all().unwrap();
        assert_eq!(
            format!("{}", mesh),
            "# header\n\
             # ndim npoint ncell nmarked_edge nmarked_face\n\
             2 4 1 0 0\n\
             \n\
             # points\n\
             # id marker x y {z}\n\
             0 0 1.0 2.0\n\
             1 0 3.0 2.0\n\
             2 0 3.0 5.0\n\
             3 0 1.0 5.0\n\
             \n\
             # cells\n\
             # id marker kind points\n\
             0 10 qua4 0 1 2 3\n"
        );

        // two columns / one layer = two cells -------------------------------

        let mesh = Structured::rectangle(xa, Some(1.5), xc, na, nb, &[2.0, 5.0], &[1], &[20], target, false).unwrap();
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_layered_rectangle_2.svg");
        }
        mesh.check_overlapping_points(1e-2).unwrap();
        mesh.check_all().unwrap();
        assert_eq!(
            format!("{}", mesh),
            "# header\n\
             # ndim npoint ncell nmarked_edge nmarked_face\n\
             2 6 2 0 0\n\
             \n\
             # points\n\
             # id marker x y {z}\n\
             0 0 1.0 2.0\n\
             1 0 1.5 2.0\n\
             2 0 1.5 5.0\n\
             3 0 1.0 5.0\n\
             4 0 3.0 2.0\n\
             5 0 3.0 5.0\n\
             \n\
             # cells\n\
             # id marker kind points\n\
             0 20 qua4 0 1 2 3\n\
             1 20 qua4 1 4 5 2\n"
        );

        // one column / two layers = two cells -------------------------------

        let mesh = Structured::rectangle(
            xa,
            None,
            xc,
            na,
            nb,
            &[2.0, 3.0, 5.0],
            &[1, 1],
            &[10, 20],
            target,
            false,
        )
        .unwrap();
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_layered_rectangle_3.svg");
        }
        mesh.check_overlapping_points(1e-2).unwrap();
        mesh.check_all().unwrap();
        assert_eq!(
            format!("{}", mesh),
            "# header\n\
             # ndim npoint ncell nmarked_edge nmarked_face\n\
             2 6 2 0 0\n\
             \n\
             # points\n\
             # id marker x y {z}\n\
             0 0 1.0 2.0\n\
             1 0 3.0 2.0\n\
             2 0 3.0 3.0\n\
             3 0 1.0 3.0\n\
             4 0 3.0 5.0\n\
             5 0 1.0 5.0\n\
             \n\
             # cells\n\
             # id marker kind points\n\
             0 10 qua4 0 1 2 3\n\
             1 20 qua4 3 2 4 5\n"
        );

        // two columns / two layers = four cells -------------------------------

        let mut mesh = Structured::rectangle(
            xa,
            Some(1.5),
            xc,
            na,
            nb,
            &[2.0, 3.0, 5.0],
            &[1, 1],
            &[10, 20],
            target,
            false,
        )
        .unwrap();
        if SAVE_FIGURE {
            draw(&mesh, false, "/tmp/gemlab/test_layered_rectangle_4.svg");
        }
        mesh.check_overlapping_points(1e-2).unwrap();
        mesh.check_all().unwrap();
        assert_eq!(
            format!("{}", mesh),
            "# header\n\
             # ndim npoint ncell nmarked_edge nmarked_face\n\
             2 9 4 0 0\n\
             \n\
             # points\n\
             # id marker x y {z}\n\
             0 0 1.0 2.0\n\
             1 0 1.5 2.0\n\
             2 0 1.5 3.0\n\
             3 0 1.0 3.0\n\
             4 0 3.0 2.0\n\
             5 0 3.0 3.0\n\
             6 0 1.5 5.0\n\
             7 0 1.0 5.0\n\
             8 0 3.0 5.0\n\
             \n\
             # cells\n\
             # id marker kind points\n\
             0 10 qua4 0 1 2 3\n\
             1 10 qua4 1 4 5 2\n\
             2 20 qua4 3 2 6 7\n\
             3 20 qua4 2 5 8 6\n"
        );
        if false {
            print_bandwidth(&mut mesh);
        }
    }
}
