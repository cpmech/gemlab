//! Pure-Rust unstructured 2D and 3D FEA mesh generation powered by `meshcraft::gemlab`.
//!
//! Replaces the legacy C/C++ `tritet`-backed `Unstructured` generator with a
//! thread-safe, deterministic, WASM-capable, multi-element (`Tri*`, `Qua*`,
//! `Tet*`, `Hex*`) API:
//! - [`Mesher::planar`] / [`Mesher::from_pslg`] -> [`Mesher2d`]
//! - [`Mesher::solid`] / [`Mesher::from_plc`] -> [`Mesher3d`]
//! - [`Mesher::quarter_ring_2d`] (supports `Tri*` and `Qua*` with exact circular curving)
//! - [`Mesher::quarter_ring_3d`] (9-arg signature with `nz`; supports `Tet*` and `Hex*`)
//! - [`Mesh::smooth`] and [`Mesh::improve_tets`]
//!
//! Respects the crate-boundary import firewall (`D4`): imports ONLY
//! `meshcraft::gemlab::*` and top-level `meshcraft::{Mesh, Cell, Kind, Node, Error, ErrorCode}`.

use super::convert_meshcraft::map_meshcraft_err;
use super::{CellMarker, Features, Mesh, PointId, PointMarker};
use crate::StrError;
use crate::graph::GraphUnd;
use crate::integ::Gauss;
use crate::shapes::{GeoClass, GeoKind, Scratchpad};
use meshcraft::gemlab::{
    self as mc_gemlab, Curve2D, Effort, ElementTarget2D, ElementTarget3D, HexStrategy as McHexStrategy, PlcInput3D,
    PointSizingSource, PslgInput2D, QuadStrategy as McQuadStrategy, Request2D, Request3D, SegmentSizingSource,
    SmoothPreset as McSmoothPreset, SurfacePatch3D, SweepAxis3D,
};
use russell_lab::math::PI;
use std::collections::{BTreeMap, BTreeSet, HashMap};

const MARKER_A: i32 = -1;
const MARKER_B: i32 = -2;
const MARKER_C: i32 = -3;
const MARKER_D: i32 = -4;
const MARKER_INNER: i32 = -5;
const MARKER_OUTER: i32 = -6;
const MARKER_SYM_X: i32 = -7;
const MARKER_SYM_Y: i32 = -8;
const MARKER_ZMIN: i32 = -9;
const MARKER_ZMAX: i32 = -10;

/// Intent-based 2D quadrilateral meshing strategy (no paper names exposed).
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum QuadStrategy {
    /// Automatically pick the best quadrilateral meshing strategy for the domain.
    #[default]
    Auto,
    /// Constrained Delaunay triangulation + minimum-weight matching recombination.
    IndirectBlossom,
    /// Advancing-front triangle-to-quadrilateral conversion.
    AdvancingFront,
    /// Quadtree-based all-quadrilateral generation.
    Quadtree,
    /// Bipartite-graph indirect quadrilateral recombination.
    Bipartite,
    /// Frontal L-infinity direct quadrilateral generation.
    FrontalDirect,
}

impl QuadStrategy {
    fn to_mc(self) -> McQuadStrategy {
        match self {
            Self::Auto => McQuadStrategy::Auto,
            Self::IndirectBlossom => McQuadStrategy::IndirectBlossom,
            Self::AdvancingFront => McQuadStrategy::AdvancingFront,
            Self::Quadtree => McQuadStrategy::Quadtree,
            Self::Bipartite => McQuadStrategy::Bipartite,
            Self::FrontalDirect => McQuadStrategy::FrontalDirect,
        }
    }
}

/// Intent-based 3D hexahedral meshing strategy (no paper names exposed).
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum HexStrategy {
    /// Automatically pick the best supported hexahedral strategy for the domain.
    #[default]
    Auto,
    /// Structured axis-aligned Cartesian box grid.
    StructuredBox,
    /// 2.5D swept (extruded or revolved) hexahedral mesh from a 2D quadrilateral base.
    Swept2p5D,
    /// Block-structured tubular conduit / hollow cylinder / stepped shaft.
    Tubular,
    /// Adaptive octree / grid-buffer all-hexahedral generation.
    OctreeGrid,
}

impl HexStrategy {
    fn to_mc(self) -> McHexStrategy {
        match self {
            Self::Auto => McHexStrategy::Auto,
            Self::StructuredBox => McHexStrategy::StructuredBox,
            Self::Swept2p5D => McHexStrategy::Swept2p5D,
            Self::Tubular => McHexStrategy::Tubular,
            Self::OctreeGrid => McHexStrategy::OctreeGrid,
        }
    }
}

/// Intent-based fixed-topology mesh smoothing preset.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum SmoothPreset {
    /// Disable post-generation smoothing.
    None,
    /// Fast interior smoothing with minimal overhead.
    Fast,
    /// Balanced FEA quality smoothing (default).
    #[default]
    Standard,
    /// Aggressive optimization-based smoothing.
    HighQuality,
    /// Barrier-based untangling followed by quality smoothing.
    Untangle,
}

impl SmoothPreset {
    fn to_mc(self) -> McSmoothPreset {
        match self {
            Self::None => McSmoothPreset::None,
            Self::Fast => McSmoothPreset::Fast,
            Self::Standard => McSmoothPreset::Standard,
            Self::HighQuality => McSmoothPreset::HighQuality,
            Self::Untangle => McSmoothPreset::Untangle,
        }
    }
}

/// Speed versus quality effort level for unstructured mesh generation.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum MesherEffort {
    /// Prioritize speed (skip heavy global optimization passes).
    Fast,
    /// Balanced FEA quality and runtime (default).
    #[default]
    Standard,
    /// Maximum element quality with full topological and smoothing passes.
    HighQuality,
}

impl MesherEffort {
    fn to_mc(self) -> Effort {
        match self {
            Self::Fast => Effort::Fast,
            Self::Standard => Effort::Standard,
            Self::HighQuality => Effort::HighQuality,
        }
    }
}

/// Fluent builder for 2D unstructured FEA meshes (`Tri3`, `Tri6`, `Tri10`, `Tri15`,
/// `Qua4`, `Qua8`, `Qua9`, `Qua12`, `Qua16`, `Qua17`).
#[derive(Clone, Debug)]
pub struct Mesher2d {
    input: PslgInput2D,
    req: Request2D,
    renumber: bool,
}

impl Mesher2d {
    /// Create a new empty 2D planar mesher builder.
    pub fn new() -> Self {
        Self {
            input: PslgInput2D::new(),
            req: Request2D::default(),
            renumber: false,
        }
    }

    /// Add a 2D point `(x, y)` with `marker` (`0` = unmarked), returning its point index.
    pub fn add_point(&mut self, marker: PointMarker, x: f64, y: f64) -> PointId {
        self.input.add_point([x, y], marker)
    }

    /// Add a constrained segment between point indices `a` and `b` with `marker`.
    pub fn add_segment(&mut self, marker: i32, a: PointId, b: PointId) -> &mut Self {
        self.input.add_segment(a, b, marker);
        self
    }

    /// Add a region seed `(x, y)` with material `marker` and optional per-region `max_area`.
    ///
    /// Multiple seeds carrying the same `marker` in separate connected PSLG zones keep
    /// distinct `max_area` caps (`G2`).
    pub fn add_region(&mut self, marker: CellMarker, x: f64, y: f64, max_area: Option<f64>) -> &mut Self {
        self.input.add_region([x, y], marker, max_area);
        self
    }

    /// Add an interior hole seed `(x, y)`.
    pub fn add_hole(&mut self, x: f64, y: f64) -> &mut Self {
        self.input.add_hole([x, y]);
        self
    }

    /// Attach a circular arc curve to all segments carrying `marker`.
    pub fn add_circle_arc(&mut self, marker: i32, cx: f64, cy: f64, radius: f64) -> &mut Self {
        self.input.add_curve(
            marker,
            Curve2D::CircleArc {
                center: [cx, cy],
                radius,
            },
        );
        self
    }

    /// Attach an elliptical arc curve to all segments carrying `marker`.
    pub fn add_ellipse_arc(&mut self, marker: i32, cx: f64, cy: f64, rx: f64, ry: f64, angle_rad: f64) -> &mut Self {
        self.input.add_curve(
            marker,
            Curve2D::EllipseArc {
                center: [cx, cy],
                rx,
                ry,
                angle_rad,
            },
        );
        self
    }

    /// Set a global maximum cell area.
    pub fn set_max_area(&mut self, max_area: f64) -> &mut Self {
        self.req.sizing.max_measure = Some(max_area);
        self
    }

    /// Set a global target edge length.
    pub fn set_target_edge_length(&mut self, h: f64) -> &mut Self {
        self.req.sizing.target_edge_length = Some(h);
        self
    }

    /// Set the minimum corner angle target (degrees).
    pub fn set_min_angle(&mut self, min_angle_deg: f64) -> &mut Self {
        self.req.sizing.min_angle_deg = Some(min_angle_deg);
        self
    }

    /// Set the Lipschitz sizing gradation rate (`|grad h| <= gradation`).
    pub fn set_gradation(&mut self, gradation: f64) -> &mut Self {
        self.req.sizing.gradation = gradation;
        self
    }

    /// Add a local point sizing source with target edge length `h` within `radius` around `(x, y)`.
    pub fn set_point_sizing(&mut self, x: f64, y: f64, h: f64, radius: f64) -> &mut Self {
        self.req.sizing.point_sources.push(PointSizingSource {
            coords: [x, y, 0.0],
            h,
            radius,
        });
        self
    }

    /// Add a local segment sizing source with target edge length `h` within `radius` of `[a, b]`.
    pub fn set_segment_sizing(&mut self, a: [f64; 2], b: [f64; 2], h: f64, radius: f64) -> &mut Self {
        self.req.sizing.segment_sources.push(SegmentSizingSource {
            a: [a[0], a[1], 0.0],
            b: [b[0], b[1], 0.0],
            h,
            radius,
        });
        self
    }

    /// Assign per-marker `max_area` caps onto existing region seeds (convenience helper
    /// for 2D super-cell PSLGs created via [`Mesher::from_pslg`]).
    pub fn set_max_areas(&mut self, max_areas: &HashMap<CellMarker, f64>) -> &mut Self {
        for r in &mut self.input.regions {
            if let Some(&ma) = max_areas.get(&r.marker) {
                r.max_area = Some(ma);
            }
        }
        self
    }

    /// Set the quadrilateral generation strategy (used when `target` is `Qua*`).
    pub fn set_quad_strategy(&mut self, strategy: QuadStrategy) -> &mut Self {
        self.req.quad_strategy = strategy.to_mc();
        self
    }

    /// Set the post-generation smoothing preset.
    pub fn set_smooth(&mut self, preset: SmoothPreset) -> &mut Self {
        self.req.smooth = preset.to_mc();
        self
    }

    /// Set the generation effort level (`Fast`, `Standard`, `HighQuality`).
    pub fn set_effort(&mut self, effort: MesherEffort) -> &mut Self {
        self.req.effort = effort.to_mc();
        self
    }

    /// Optionally pin a specific cataloged `meshcraft` backend identifier (expert escape hatch).
    pub fn set_backend_id(&mut self, id: &str) -> &mut Self {
        self.req.backend_id = Some(id.to_string());
        self
    }

    /// Enable or disable bandwidth-minimizing Cuthill-McKee point renumbering on output.
    pub fn set_renumber(&mut self, renumber: bool) -> &mut Self {
        self.renumber = renumber;
        self
    }

    /// Generate the 2D FEA mesh of element shape `target`.
    ///
    /// Cubic and quartic shapes (`Tri10`, `Tri15`, `Qua9`, `Qua12`, `Qua16`, `Qua17`)
    /// are always elevated from a curved quadratic `meshcraft` mesh (`Tri6` or `Qua8`)
    /// so curved boundary geometry and `marked_edges` are faithfully preserved (`C2`).
    pub fn generate(&self, target: GeoKind) -> Result<Mesh, StrError> {
        let (mc_target, needs_upgrade) = match target {
            GeoKind::Tri3 => (ElementTarget2D::Tri3, false),
            GeoKind::Tri6 => (ElementTarget2D::Tri6, false),
            GeoKind::Tri10 | GeoKind::Tri15 => (ElementTarget2D::Tri6, true),
            GeoKind::Qua4 => (ElementTarget2D::Qua4, false),
            GeoKind::Qua8 => (ElementTarget2D::Qua8, false),
            GeoKind::Qua9 | GeoKind::Qua12 | GeoKind::Qua16 | GeoKind::Qua17 => (ElementTarget2D::Qua8, true),
            _ => return Err("target GeoKind must be a 2D Tri or Qua shape"),
        };

        let mut req = self.req.clone();
        req.target = mc_target;
        let (mc_mesh, _) = mc_gemlab::generate_2d(&self.input, &req).map_err(|e| map_meshcraft_err(&e))?;
        let mut mesh = Mesh::from_meshcraft(mc_mesh, 2)?;

        if needs_upgrade {
            mesh = mesh.convert_2d(target)?;
            snap_elevated_curves_2d(&mut mesh, &self.input.curves);
        }
        if self.renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }
}

/// Fluent builder for 3D unstructured FEA meshes (`Tet4`, `Tet10`, `Tet20`,
/// `Hex8`, `Hex20`, `Hex32`).
#[derive(Clone, Debug)]
pub struct Mesher3d {
    input: PlcInput3D,
    req: Request3D,
    renumber: bool,
}

impl Mesher3d {
    /// Create a new empty 3D solid mesher builder.
    pub fn new() -> Self {
        Self {
            input: PlcInput3D::new(),
            req: Request3D::default(),
            renumber: false,
        }
    }

    /// Add a 3D vertex `(x, y, z)` with `marker` (`0` = unmarked), returning its index.
    pub fn add_point(&mut self, marker: PointMarker, x: f64, y: f64, z: f64) -> PointId {
        self.input.add_point([x, y, z], marker)
    }

    /// Add a planar polygonal facet with `marker` (arbitrary winding and non-convex
    /// planar polygons are normalized automatically).
    pub fn add_facet(&mut self, marker: i32, vertices: &[PointId]) -> usize {
        self.input.add_facet(vertices.to_vec(), marker)
    }

    /// Add a marked 3D edge `(marker, [a, b])`.
    pub fn add_marked_edge(&mut self, marker: i32, a: PointId, b: PointId) -> &mut Self {
        self.input.add_marked_edge(marker, [a, b]);
        self
    }

    /// Add a 3D region seed `(x, y, z)` with material `marker` and optional `max_volume`.
    pub fn add_region(&mut self, marker: CellMarker, x: f64, y: f64, z: f64, max_volume: Option<f64>) -> &mut Self {
        self.input.add_region([x, y, z], marker, max_volume);
        self
    }

    /// Add a 3D interior hole seed `(x, y, z)`.
    pub fn add_hole(&mut self, x: f64, y: f64, z: f64) -> &mut Self {
        self.input.add_hole([x, y, z]);
        self
    }

    /// Attach an analytic cylindrical surface patch to all facets carrying `marker`.
    pub fn add_cylinder_patch(
        &mut self,
        marker: i32,
        axis_point: [f64; 3],
        axis_dir: [f64; 3],
        radius: f64,
    ) -> &mut Self {
        self.input.add_marker_patch(
            marker,
            SurfacePatch3D::Cylinder {
                axis_point,
                axis: axis_dir,
                radius,
            },
        );
        self
    }

    /// Attach an analytic spherical surface patch to all facets carrying `marker`.
    pub fn add_sphere_patch(&mut self, marker: i32, center: [f64; 3], radius: f64) -> &mut Self {
        self.input
            .add_marker_patch(marker, SurfacePatch3D::Sphere { center, radius });
        self
    }

    /// Set a global maximum cell volume.
    pub fn set_max_volume(&mut self, max_volume: f64) -> &mut Self {
        self.req.sizing.max_measure = Some(max_volume);
        self
    }

    /// Set a global target edge length.
    pub fn set_target_edge_length(&mut self, h: f64) -> &mut Self {
        self.req.sizing.target_edge_length = Some(h);
        self
    }

    /// Set the minimum dihedral angle target (degrees).
    pub fn set_min_angle(&mut self, min_dihedral_deg: f64) -> &mut Self {
        self.req.sizing.min_angle_deg = Some(min_dihedral_deg);
        self
    }

    /// Set the Lipschitz sizing gradation rate (`|grad h| <= gradation`).
    pub fn set_gradation(&mut self, gradation: f64) -> &mut Self {
        self.req.sizing.gradation = gradation;
        self
    }

    /// Add a local 3D point sizing source with target edge length `h` within `radius`.
    pub fn set_point_sizing(&mut self, x: f64, y: f64, z: f64, h: f64, radius: f64) -> &mut Self {
        self.req.sizing.point_sources.push(PointSizingSource {
            coords: [x, y, z],
            h,
            radius,
        });
        self
    }

    /// Add a local 3D segment sizing source with target edge length `h` within `radius` of `[a, b]`.
    pub fn set_segment_sizing(&mut self, a: [f64; 3], b: [f64; 3], h: f64, radius: f64) -> &mut Self {
        self.req
            .sizing
            .segment_sources
            .push(SegmentSizingSource { a, b, h, radius });
        self
    }

    /// Assign per-marker `max_volume` caps onto existing region seeds.
    pub fn set_max_volumes(&mut self, max_volumes: &HashMap<CellMarker, f64>) -> &mut Self {
        for r in &mut self.input.regions {
            if let Some(&mv) = max_volumes.get(&r.marker) {
                r.max_volume = Some(mv);
            }
        }
        self
    }

    /// Set the hexahedral generation strategy (used when `target` is `Hex*`).
    pub fn set_hex_strategy(&mut self, strategy: HexStrategy) -> &mut Self {
        self.req.hex_strategy = strategy.to_mc();
        self
    }

    /// Set the post-generation smoothing preset.
    pub fn set_smooth(&mut self, preset: SmoothPreset) -> &mut Self {
        self.req.smooth = preset.to_mc();
        self
    }

    /// Set the generation effort level (`Fast`, `Standard`, `HighQuality`).
    pub fn set_effort(&mut self, effort: MesherEffort) -> &mut Self {
        self.req.effort = effort.to_mc();
        self
    }

    /// Optionally pin a specific cataloged `meshcraft` backend identifier (expert escape hatch).
    pub fn set_backend_id(&mut self, id: &str) -> &mut Self {
        self.req.backend_id = Some(id.to_string());
        self
    }

    /// Enable or disable bandwidth-minimizing Cuthill-McKee point renumbering on output.
    pub fn set_renumber(&mut self, renumber: bool) -> &mut Self {
        self.renumber = renumber;
        self
    }

    /// Generate the 3D FEA mesh of element shape `target`.
    ///
    /// Higher-order shapes (`Tet20`, `Hex32`) are always elevated from a
    /// curved quadratic `meshcraft` mesh (`Tet10` or `Hex20`) so curved boundary
    /// surfaces and `marked_faces`/`marked_edges` are faithfully preserved (`C2`).
    pub fn generate(&self, target: GeoKind) -> Result<Mesh, StrError> {
        let (mc_target, needs_upgrade) = match target {
            GeoKind::Tet4 => (ElementTarget3D::Tet4, false),
            GeoKind::Tet10 => (ElementTarget3D::Tet10, false),
            GeoKind::Tet20 => (ElementTarget3D::Tet10, true),
            GeoKind::Hex8 => (ElementTarget3D::Hex8, false),
            GeoKind::Hex20 => (ElementTarget3D::Hex20, false),
            GeoKind::Hex32 => (ElementTarget3D::Hex20, true),
            _ => return Err("target GeoKind must be a 3D Tet or Hex shape"),
        };

        let mut req = self.req.clone();
        req.target = mc_target;
        let (mc_mesh, _) = mc_gemlab::generate_3d(&self.input, &req).map_err(|e| map_meshcraft_err(&e))?;
        let mut mesh = Mesh::from_meshcraft(mc_mesh, 3)?;

        if needs_upgrade {
            mesh = mesh.convert_3d(target)?;
            snap_elevated_patches_3d(&mut mesh, &self.input.marker_patches);
        }
        if self.renumber {
            GraphUnd::renumber_mesh(&mut mesh, false)?;
        }
        Ok(mesh)
    }
}

/// Entry point for pure-Rust unstructured 2D and 3D FEA mesh generation.
pub struct Mesher {}

impl Mesher {
    /// Start a fluent 2D planar mesher builder ([`Mesher2d`]).
    pub fn planar() -> Mesher2d {
        Mesher2d::new()
    }

    /// Start a fluent 3D solid mesher builder ([`Mesher3d`]).
    pub fn solid() -> Mesher3d {
        Mesher3d::new()
    }

    /// Build a [`Mesher2d`] from a 2D `gemlab` [`Mesh`] representing a PSLG (`C1` dual-mode):
    ///
    /// - **Mode 1 (2D region-cell PSLG)**: `pslg.cells` are 2D super-cells (`Tri*`/`Qua*`);
    ///   all boundary and interior edges are extracted via [`Features::new`]`(pslg, true)` and
    ///   each cell's centroid becomes a region seed carrying `cell.marker`.
    /// - **Mode 2 (1D wire PSLG)**: `pslg.cells` are 1D line segments (`Lin2`/`Lin3`); each
    ///   line cell becomes a constrained segment carrying `cell.marker` (call `.add_region`
    ///   to tag enclosed regions).
    pub fn from_pslg(pslg: &Mesh) -> Result<Mesher2d, StrError> {
        if pslg.ndim != 2 {
            return Err("the PSLG mesh must be 2D");
        }
        if pslg.points.len() < 3 {
            return Err("the PSLG mesh must have at least 3 points");
        }

        let mut builder = Mesher2d::new();
        for p in &pslg.points {
            builder.add_point(p.marker, p.coords[0], p.coords[1]);
        }

        let is_wire = !pslg.cells.is_empty() && pslg.cells.iter().all(|c| c.kind.is_lin());
        if is_wire {
            for cell in &pslg.cells {
                if cell.points.len() < 2 {
                    return Err("wire PSLG cell must have at least 2 points");
                }
                builder.add_segment(cell.marker, cell.points[0], cell.points[1]);
            }
            for &(m, a, b) in &pslg.marked_edges {
                builder.add_segment(m, a, b);
            }
        } else {
            let features = Features::new(pslg, true);
            let mut sorted_keys: Vec<_> = features.edges.keys().cloned().collect();
            sorted_keys.sort();
            for key in sorted_keys {
                let edge = &features.edges[&key];
                if edge.points.len() < 2 {
                    return Err("edges must have at least 2 points");
                }
                builder.add_segment(edge.marker, edge.points[0], edge.points[1]);
            }
            for cell in &pslg.cells {
                let ncorner = match cell.kind.class() {
                    GeoClass::Tri => 3,
                    GeoClass::Qua => 4,
                    _ => cell.points.len(),
                };
                if ncorner < 3 {
                    continue;
                }
                let mut cx = 0.0;
                let mut cy = 0.0;
                for &pid in &cell.points[..ncorner] {
                    cx += pslg.points[pid].coords[0];
                    cy += pslg.points[pid].coords[1];
                }
                cx /= ncorner as f64;
                cy /= ncorner as f64;
                builder.add_region(cell.marker, cx, cy, None);
            }
        }
        Ok(builder)
    }

    /// Build a [`Mesher3d`] from a 3D `gemlab` [`Mesh`] representing a PLC
    /// (consisting of 2D shell facets and/or 3D volume cells whose faces are extracted).
    pub fn from_plc(plc: &Mesh) -> Result<Mesher3d, StrError> {
        if plc.ndim != 3 {
            return Err("the PLC mesh must be 3D");
        }
        if plc.points.len() < 4 {
            return Err("the PLC mesh must have at least 4 points");
        }

        let mut builder = Mesher3d::new();
        for p in &plc.points {
            builder.add_point(p.marker, p.coords[0], p.coords[1], p.coords[2]);
        }
        for &(m, a, b) in &plc.marked_edges {
            if m != 0 {
                builder.add_marked_edge(m, a, b);
            }
        }

        let features = Features::new(plc, true);
        for &cell_id in &features.shells {
            let facet = &plc.cells[cell_id];
            let ncorner = match facet.kind.class() {
                GeoClass::Tri => 3,
                GeoClass::Qua => 4,
                _ => facet.points.len(),
            };
            builder.add_facet(facet.marker, &facet.points[..ncorner]);
        }
        let mut sorted_face_keys: Vec<_> = features.faces.keys().cloned().collect();
        sorted_face_keys.sort();
        for fk in sorted_face_keys {
            let face = &features.faces[&fk];
            let ncorner = match face.kind.class() {
                GeoClass::Tri => 3,
                GeoClass::Qua => 4,
                _ => face.points.len(),
            };
            builder.add_facet(face.marker, &face.points[..ncorner]);
        }
        Ok(builder)
    }

    /// Generates a 2D quarter-ring mesh (`rmin <= r <= rmax`, first quadrant) supporting
    /// both triangular (`Tri3`, `Tri6`, `Tri10`, `Tri15`) and quadrilateral (`Qua4`, `Qua8`,
    /// `Qua9`, `Qua12`, `Qua16`, `Qua17`) element shapes with exact circular-arc curving.
    ///
    /// Preserves the classic `gemlab` quarter-ring marker convention:
    /// - Corners: `A = -1`, `B = -2`, `C = -3`, `D = -4`
    /// - Boundaries: `INNER = -5`, `OUTER = -6`, `SYM_X = -7`, `SYM_Y = -8`
    pub fn quarter_ring_2d(
        rmin: f64,
        rmax: f64,
        nr: usize,
        na: usize,
        target: GeoKind,
        global_max_area: Option<f64>,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        if nr < 1 {
            return Err("number of divisions along the radius must be ≥ 1");
        }
        if na < 1 {
            return Err("number of divisions along alpha must be ≥ 1");
        }
        if !(rmin.is_finite() && rmax.is_finite() && rmin > 0.0 && rmax > rmin) {
            return Err("rmin and rmax must be finite with 0 < rmin < rmax");
        }
        let class = target.class();
        if class != GeoClass::Tri && class != GeoClass::Qua {
            return Err("the GeoClass of target must be Tri or Qua");
        }

        let mut builder = build_quarter_ring_pslg_2d(rmin, rmax, nr, na);
        if let Some(ma) = global_max_area {
            builder.set_max_area(ma);
        } else if class == GeoClass::Qua {
            let dr = (rmax - rmin) / (nr as f64);
            let da = (0.5 * PI) / (na as f64);
            let h = dr.min(0.5 * (rmin + rmax) * da);
            builder.set_target_edge_length(h);
        }
        builder.set_renumber(renumber);
        builder.generate(target)
    }

    /// Generates a 3D quarter-ring solid mesh (`rmin <= r <= rmax`, `0 <= z <= thickness`,
    /// first quadrant) supporting both tetrahedral (`Tet4`, `Tet10`, `Tet20`) and
    /// hexahedral (`Hex8`, `Hex20`, `Hex32`) element shapes (`C5`: 9-arg signature).
    ///
    /// Preserves the classic `gemlab` quarter-ring marker convention:
    /// - Corners: `A = -1`, `B = -2`, `C = -3`, `D = -4`
    /// - Cylindrical / symmetry faces: `INNER = -5`, `OUTER = -6`, `SYM_X = -7`, `SYM_Y = -8`
    /// - End caps: `ZMIN = -9`, `ZMAX = -10`
    pub fn quarter_ring_3d(
        rmin: f64,
        rmax: f64,
        thickness: f64,
        nr: usize,
        na: usize,
        nz: usize,
        target: GeoKind,
        global_max_volume: Option<f64>,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        Self::quarter_ring_3d_with_effort(
            rmin,
            rmax,
            thickness,
            nr,
            na,
            nz,
            target,
            global_max_volume,
            MesherEffort::Standard,
            renumber,
        )
    }

    /// Same as [`Mesher::quarter_ring_3d`] with an explicit [`MesherEffort`] control
    /// (for example `MesherEffort::Fast` for high-density benchmarks).
    pub fn quarter_ring_3d_with_effort(
        rmin: f64,
        rmax: f64,
        thickness: f64,
        nr: usize,
        na: usize,
        nz: usize,
        target: GeoKind,
        global_max_volume: Option<f64>,
        effort: MesherEffort,
        renumber: bool,
    ) -> Result<Mesh, StrError> {
        if nr < 1 {
            return Err("number of divisions along the radius must be ≥ 1");
        }
        if na < 1 {
            return Err("number of divisions along alpha must be ≥ 1");
        }
        if nz < 1 {
            return Err("number of divisions along z must be ≥ 1");
        }
        if !(thickness.is_finite() && thickness > 0.0) {
            return Err("thickness must be > 0.0");
        }
        if !(rmin.is_finite() && rmax.is_finite() && rmin > 0.0 && rmax > rmin) {
            return Err("rmin and rmax must be finite with 0 < rmin < rmax");
        }
        let class = target.class();
        if class != GeoClass::Tet && class != GeoClass::Hex {
            return Err("the GeoClass of target must be Tet or Hex");
        }

        if class == GeoClass::Hex {
            // 2.5D swept hexahedra from a verified 2D curved quarter-ring quad mesh!
            let base_builder = build_quarter_ring_pslg_2d(rmin, rmax, nr, na);
            let dr = (rmax - rmin) / (nr as f64);
            let da = (0.5 * PI) / (na as f64);
            let mut h2d = dr.min(0.5 * (rmin + rmax) * da);
            if let Some(mv) = global_max_volume {
                let dz = thickness / (nz as f64);
                let area_cap = (mv / dz).max(1.0e-12);
                h2d = h2d.min(area_cap.sqrt());
            }
            let mut base_req = Request2D::new(ElementTarget2D::Qua4);
            base_req.sizing.target_edge_length = Some(h2d);
            base_req.effort = effort.to_mc();
            let sweep = SweepAxis3D::Extrude {
                origin: [0.0, 0.0, 0.0],
                axis: [0.0, 0.0, 1.0],
                height: thickness,
                layers: nz,
            };
            let quadratic = target != GeoKind::Hex8;
            let (mc_mesh, _) = mc_gemlab::generate_swept_hex(
                &base_builder.input,
                &base_req,
                &sweep,
                quadratic,
                [MARKER_ZMIN, MARKER_ZMAX],
                1,
            )
            .map_err(|e| map_meshcraft_err(&e))?;
            let mut mesh = Mesh::from_meshcraft(mc_mesh, 3)?;
            assign_quarter_ring_3d_corner_markers(&mut mesh, rmin, rmax, thickness);
            if target == GeoKind::Hex32 {
                mesh = mesh.convert_3d(target)?;
                let mut patches = BTreeMap::new();
                patches.insert(
                    MARKER_INNER,
                    SurfacePatch3D::Cylinder {
                        axis_point: [0.0, 0.0, 0.0],
                        axis: [0.0, 0.0, 1.0],
                        radius: rmin,
                    },
                );
                patches.insert(
                    MARKER_OUTER,
                    SurfacePatch3D::Cylinder {
                        axis_point: [0.0, 0.0, 0.0],
                        axis: [0.0, 0.0, 1.0],
                        radius: rmax,
                    },
                );
                snap_elevated_patches_3d(&mut mesh, &patches);
            }
            if renumber {
                GraphUnd::renumber_mesh(&mut mesh, false)?;
            }
            return Ok(mesh);
        }

        // Tetrahedral route (`Tet4`, `Tet10`, `Tet20`): build PLC with `nz` z-layers and
        // exact cylindrical SurfacePatch3D on INNER (-5) and OUTER (-6).
        let mut builder = build_quarter_ring_plc_3d(rmin, rmax, thickness, nr, na, nz);
        if let Some(mv) = global_max_volume {
            builder.set_max_volume(mv);
        }
        builder.set_effort(effort);
        if effort == MesherEffort::Fast {
            builder.set_smooth(SmoothPreset::None);
        }
        builder.set_renumber(renumber);
        builder.generate(target)
    }
}

fn build_quarter_ring_pslg_2d(rmin: f64, rmax: f64, nr: usize, na: usize) -> Mesher2d {
    const AMIN: f64 = 0.0;
    const AMAX: f64 = PI / 2.0;
    let dr = (rmax - rmin) / (nr as f64);
    let da = (AMAX - AMIN) / (na as f64);

    let mut b = Mesher2d::new();
    let mut ring: Vec<PointId> = Vec::with_capacity(2 * (nr + 1) + 2 * (na - 1));

    // y = 0 line: A -> C (MARKER_SYM_X)
    ring.push(b.add_point(MARKER_A, rmin, 0.0));
    for i in 1..=nr {
        let m = if i == nr { MARKER_C } else { 0 };
        let r = rmin + (i as f64) * dr;
        let pid = b.add_point(m, r, 0.0);
        b.add_segment(MARKER_SYM_X, *ring.last().unwrap(), pid);
        ring.push(pid);
    }

    // Outer circle: C -> D (MARKER_OUTER)
    for i in 1..=na {
        let m = if i == na { MARKER_D } else { 0 };
        let a = AMIN + (i as f64) * da;
        let (x, y) = if i == na {
            (0.0, rmax)
        } else {
            (rmax * a.cos(), rmax * a.sin())
        };
        let pid = b.add_point(m, x, y);
        b.add_segment(MARKER_OUTER, *ring.last().unwrap(), pid);
        ring.push(pid);
    }

    // x = 0 line: D -> B (MARKER_SYM_Y)
    for i in 1..=nr {
        let m = if i == nr { MARKER_B } else { 0 };
        let r = rmin + ((nr - i) as f64) * dr;
        let pid = b.add_point(m, 0.0, r);
        b.add_segment(MARKER_SYM_Y, *ring.last().unwrap(), pid);
        ring.push(pid);
    }

    // Inner circle: B -> A (MARKER_INNER)
    for i in 1..na {
        let a = AMIN + ((na - i) as f64) * da;
        let pid = b.add_point(0, rmin * a.cos(), rmin * a.sin());
        b.add_segment(MARKER_INNER, *ring.last().unwrap(), pid);
        ring.push(pid);
    }
    b.add_segment(MARKER_INNER, *ring.last().unwrap(), ring[0]);

    let rmid = 0.5 * (rmin + rmax);
    let amid = 0.25 * PI;
    b.add_region(1, rmid * amid.cos(), rmid * amid.sin(), None);
    b.add_circle_arc(MARKER_INNER, 0.0, 0.0, rmin);
    b.add_circle_arc(MARKER_OUTER, 0.0, 0.0, rmax);
    b
}

fn build_quarter_ring_plc_3d(rmin: f64, rmax: f64, thickness: f64, nr: usize, na: usize, nz: usize) -> Mesher3d {
    const AMIN: f64 = 0.0;
    const AMAX: f64 = PI / 2.0;
    let dr = (rmax - rmin) / (nr as f64);
    let da = (AMAX - AMIN) / (na as f64);
    let dz = thickness / (nz as f64);

    let mut b = Mesher3d::new();
    let n_ring = 2 * (nr + 1) + 2 * (na - 1);
    let mut layers: Vec<Vec<PointId>> = Vec::with_capacity(nz + 1);

    for k in 0..=nz {
        let z = (k as f64) * dz;
        let is_cap = k == 0 || k == nz;
        let mut ring = Vec::with_capacity(n_ring);

        // y = 0 line: A -> C
        ring.push(b.add_point(if is_cap { MARKER_A } else { 0 }, rmin, 0.0, z));
        for i in 1..=nr {
            let m = if is_cap && i == nr { MARKER_C } else { 0 };
            let r = rmin + (i as f64) * dr;
            ring.push(b.add_point(m, r, 0.0, z));
        }
        // outer arc: C -> D
        for i in 1..=na {
            let m = if is_cap && i == na { MARKER_D } else { 0 };
            let a = AMIN + (i as f64) * da;
            let (x, y) = if i == na {
                (0.0, rmax)
            } else {
                (rmax * a.cos(), rmax * a.sin())
            };
            ring.push(b.add_point(m, x, y, z));
        }
        // x = 0 line: D -> B
        for i in 1..=nr {
            let m = if is_cap && i == nr { MARKER_B } else { 0 };
            let r = rmin + ((nr - i) as f64) * dr;
            ring.push(b.add_point(m, 0.0, r, z));
        }
        // inner arc: B -> A (excluding A)
        for i in 1..na {
            let a = AMIN + ((na - i) as f64) * da;
            ring.push(b.add_point(0, rmin * a.cos(), rmin * a.sin(), z));
        }
        layers.push(ring);
    }

    // Bottom cap (z = 0, MARKER_ZMIN) and top cap (z = thickness, MARKER_ZMAX):
    // PlcInput3D automatically sub-triangulates non-convex annular polygons while preserving markers!
    let mut bot_cap = layers[0].clone();
    bot_cap.reverse(); // outward normal -Z
    b.add_facet(MARKER_ZMIN, &bot_cap);
    b.add_facet(MARKER_ZMAX, &layers[nz]); // outward normal +Z

    // Lateral quads between consecutive z-layers.
    for k in 0..nz {
        let lo = &layers[k];
        let hi = &layers[k + 1];
        for i in 0..n_ring {
            let j = (i + 1) % n_ring;
            let marker = if i < nr {
                MARKER_SYM_X
            } else if i < nr + na {
                MARKER_OUTER
            } else if i < 2 * nr + na {
                MARKER_SYM_Y
            } else {
                MARKER_INNER
            };
            b.add_facet(marker, &[lo[i], lo[j], hi[j], hi[i]]);
        }
    }

    let rmid = 0.5 * (rmin + rmax);
    let amid = 0.25 * PI;
    b.add_region(1, rmid * amid.cos(), rmid * amid.sin(), 0.5 * thickness, None);
    b.add_cylinder_patch(MARKER_INNER, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], rmin);
    b.add_cylinder_patch(MARKER_OUTER, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], rmax);
    b
}

fn assign_quarter_ring_3d_corner_markers(mesh: &mut Mesh, rmin: f64, rmax: f64, thickness: f64) {
    let tol = 1.0e-7 * rmax.max(thickness).max(1.0);
    for p in &mut mesh.points {
        let on_cap = p.coords[2].abs() <= tol || (p.coords[2] - thickness).abs() <= tol;
        if !on_cap {
            continue;
        }
        let x = p.coords[0];
        let y = p.coords[1];
        if (x - rmin).abs() <= tol && y.abs() <= tol {
            p.marker = MARKER_A;
        } else if x.abs() <= tol && (y - rmin).abs() <= tol {
            p.marker = MARKER_B;
        } else if (x - rmax).abs() <= tol && y.abs() <= tol {
            p.marker = MARKER_C;
        } else if x.abs() <= tol && (y - rmax).abs() <= tol {
            p.marker = MARKER_D;
        }
    }
}

fn cell_jacobians_positive(mesh: &Mesh, cid: usize) -> bool {
    let cell = &mesh.cells[cid];
    let Ok(mut pad) = Scratchpad::new(mesh.ndim, cell.kind) else {
        return false;
    };
    mesh.set_pad(&mut pad, &cell.points);
    let gauss = Gauss::new(cell.kind);
    for p in 0..gauss.npoint() {
        if !pad.calc_jacobian(gauss.coords(p)).is_ok_and(|j| j > 0.0) {
            return false;
        }
    }
    let nc = match cell.kind.class() {
        GeoClass::Tri => 3,
        GeoClass::Qua => 4,
        GeoClass::Tet => 4,
        GeoClass::Hex => 8,
        GeoClass::Lin => 2,
    };
    (0..nc).all(|m| pad.calc_jacobian(cell.kind.reference_coords(m)).is_ok_and(|j| j > 0.0))
}

/// Project elevated high-order (`Tri10`, `Tri15`, `Qua9`, `Qua12`, `Qua16`, `Qua17`)
/// boundary edge-interior nodes onto registered analytic [`Curve2D`] geometry (`m1`),
/// using Scratchpad Jacobian backtracking to guarantee strictly positive Jacobians.
fn snap_elevated_curves_2d(mesh: &mut Mesh, curves: &BTreeMap<i32, Curve2D>) {
    if curves.is_empty() || mesh.marked_edges.is_empty() {
        return;
    }
    let mut edge_curve: BTreeMap<(usize, usize), Curve2D> = BTreeMap::new();
    for &(marker, a, b) in &mesh.marked_edges {
        if let Some(&curve) = curves.get(&marker) {
            if !matches!(curve, Curve2D::Line { .. }) {
                edge_curve.insert((a.min(b), a.max(b)), curve);
            }
        }
    }
    if edge_curve.is_empty() {
        return;
    }

    let mut point_cells: Vec<Vec<usize>> = vec![Vec::new(); mesh.points.len()];
    let mut targets: BTreeMap<usize, [f64; 2]> = BTreeMap::new();
    for (cid, cell) in mesh.cells.iter().enumerate() {
        for &pid in &cell.points {
            point_cells[pid].push(cid);
        }
        let en = cell.kind.edge_nnode();
        if en <= 2 {
            continue;
        }
        for e in 0..cell.kind.nedge() {
            let a = cell.points[cell.kind.edge_node_id(e, 0)];
            let b = cell.points[cell.kind.edge_node_id(e, 1)];
            if let Some(curve) = edge_curve.get(&(a.min(b), a.max(b))) {
                for m in 2..en {
                    let pid = cell.points[cell.kind.edge_node_id(e, m)];
                    let orig = [mesh.points[pid].coords[0], mesh.points[pid].coords[1]];
                    let q = curve.project(orig);
                    if q[0].is_finite() && q[1].is_finite() {
                        targets.entry(pid).or_insert(q);
                    }
                }
            }
        }
    }

    for (pid, target) in targets {
        let orig = [mesh.points[pid].coords[0], mesh.points[pid].coords[1]];
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        for _ in 0..8 {
            mesh.points[pid].coords[0] = orig[0] + alpha * (target[0] - orig[0]);
            mesh.points[pid].coords[1] = orig[1] + alpha * (target[1] - orig[1]);
            if point_cells[pid].iter().all(|&cid| cell_jacobians_positive(mesh, cid)) {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            mesh.points[pid].coords[0] = orig[0];
            mesh.points[pid].coords[1] = orig[1];
        }
    }
}

fn push_unique_plane_3d(planes: &mut Vec<([f64; 3], [f64; 3])>, po: [f64; 3], pn: [f64; 3], plane_tol: f64) {
    for &(ep, en) in planes.iter() {
        let cx = pn[1] * en[2] - pn[2] * en[1];
        let cy = pn[2] * en[0] - pn[0] * en[2];
        let cz = pn[0] * en[1] - pn[1] * en[0];
        let cross_norm = (cx * cx + cy * cy + cz * cz).sqrt();
        if cross_norm <= 1.0e-4 {
            let d = ((po[0] - ep[0]) * en[0] + (po[1] - ep[1]) * en[1] + (po[2] - ep[2]) * en[2]).abs();
            if d <= plane_tol {
                return;
            }
        }
    }
    planes.push((po, pn));
}

/// Project elevated high-order (`Tet20`, `Hex32`) boundary edge/face interior nodes
/// onto registered analytic [`SurfacePatch3D`] geometry (`m1`), preserving co-incident
/// topological planar boundary/interface faces (`S1`) and using Gauss + corner Scratchpad
/// Jacobian backtracking (`S2`) to prevent element inversion.
fn snap_elevated_patches_3d(mesh: &mut Mesh, marker_patches: &BTreeMap<i32, SurfacePatch3D>) {
    let curved_patches: BTreeMap<i32, SurfacePatch3D> = marker_patches
        .iter()
        .filter(|&(_, p)| !matches!(p, SurfacePatch3D::Plane { .. }))
        .map(|(&m, &p)| (m, p))
        .collect();
    if curved_patches.is_empty() || mesh.marked_faces.is_empty() {
        return;
    }

    let mut face_markers: BTreeMap<Vec<usize>, i32> = BTreeMap::new();
    let mut max_coord = 1.0_f64;
    for p in &mesh.points {
        for &c in &p.coords {
            max_coord = max_coord.max(c.abs());
        }
    }
    for &(marker, p0, p1, p2, p3) in &mesh.marked_faces {
        if marker == 0 {
            continue;
        }
        let mut key = if p3 == usize::MAX {
            vec![p0, p1, p2]
        } else {
            vec![p0, p1, p2, p3]
        };
        key.sort_unstable();
        face_markers.insert(key, marker);
    }

    let n_pts = mesh.points.len();
    let mut point_cells: Vec<Vec<usize>> = vec![Vec::new(); n_pts];
    let mut face_inc: BTreeMap<Vec<usize>, Vec<(usize, usize)>> = BTreeMap::new();
    for (cid, cell) in mesh.cells.iter().enumerate() {
        for &pid in &cell.points {
            point_cells[pid].push(cid);
        }
        let nfc = if cell.kind.is_tri_or_tet() { 3 } else { 4 };
        for f in 0..cell.kind.nface() {
            let mut key: Vec<usize> = (0..nfc).map(|i| cell.points[cell.kind.face_node_id(f, i)]).collect();
            key.sort_unstable();
            face_inc.entry(key).or_default().push((cid, f));
        }
    }

    let plane_tol = 1.0e-7 * max_coord;
    let mut node_curved_markers: BTreeMap<usize, BTreeSet<i32>> = BTreeMap::new();
    let mut node_planes: Vec<Vec<([f64; 3], [f64; 3])>> = vec![Vec::new(); n_pts];

    for (key, owners) in &face_inc {
        let is_bnd_or_iface = owners.len() == 1
            || (owners.len() == 2
                && (mesh.cells[owners[0].0].marker != mesh.cells[owners[1].0].marker
                    || face_markers.contains_key(key)));
        if !is_bnd_or_iface {
            continue;
        }
        let marker = face_markers.get(key).copied().unwrap_or(0);
        let (cid, f) = owners[0];
        let cell = &mesh.cells[cid];
        let nfc = if cell.kind.is_tri_or_tet() { 3 } else { 4 };
        let fn_total = cell.kind.face_nnode();
        if fn_total <= nfc {
            continue;
        }

        if marker != 0 && curved_patches.contains_key(&marker) {
            for m in nfc..fn_total {
                let pid = cell.points[cell.kind.face_node_id(f, m)];
                node_curved_markers.entry(pid).or_default().insert(marker);
            }
        } else {
            let p0 = cell.points[cell.kind.face_node_id(f, 0)];
            let p1 = cell.points[cell.kind.face_node_id(f, 1)];
            let p2 = cell.points[cell.kind.face_node_id(f, 2)];
            let a = &mesh.points[p0].coords;
            let b = &mesh.points[p1].coords;
            let c = &mesh.points[p2].coords;
            let e1 = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let e2 = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let n = [
                e1[1] * e2[2] - e1[2] * e2[1],
                e1[2] * e2[0] - e1[0] * e2[2],
                e1[0] * e2[1] - e1[1] * e2[0],
            ];
            let nl = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            if nl > 1.0e-15 {
                let po = [a[0], a[1], a[2]];
                let pn = [n[0] / nl, n[1] / nl, n[2] / nl];
                for m in 0..fn_total {
                    let pid = cell.points[cell.kind.face_node_id(f, m)];
                    push_unique_plane_3d(&mut node_planes[pid], po, pn, plane_tol);
                }
            }
        }
    }

    for (pid, curved_markers) in node_curved_markers {
        if curved_markers.len() != 1 {
            continue;
        }
        let Some(&cm) = curved_markers.iter().next() else {
            continue;
        };
        let Some(patch) = curved_patches.get(&cm) else {
            continue;
        };
        let orig = [
            mesh.points[pid].coords[0],
            mesh.points[pid].coords[1],
            mesh.points[pid].coords[2],
        ];
        let target = patch.project(orig);
        if !target.iter().all(|c| c.is_finite()) {
            continue;
        }
        let planes_ok = node_planes[pid].iter().all(|&(po, pn)| {
            let d = ((target[0] - po[0]) * pn[0] + (target[1] - po[1]) * pn[1] + (target[2] - po[2]) * pn[2]).abs();
            d <= plane_tol
        });
        if !planes_ok {
            continue;
        }

        let mut alpha = 1.0_f64;
        let mut accepted = false;
        for _ in 0..8 {
            mesh.points[pid].coords[0] = orig[0] + alpha * (target[0] - orig[0]);
            mesh.points[pid].coords[1] = orig[1] + alpha * (target[1] - orig[1]);
            mesh.points[pid].coords[2] = orig[2] + alpha * (target[2] - orig[2]);
            if point_cells[pid].iter().all(|&cid| cell_jacobians_positive(mesh, cid)) {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            mesh.points[pid].coords[0] = orig[0];
            mesh.points[pid].coords[1] = orig[1];
            mesh.points[pid].coords[2] = orig[2];
        }
    }
}

impl Mesh {
    /// Applies boundary-preserving, fixed-topology FEA mesh smoothing (`meshcraft::gemlab`).
    pub fn smooth(&self, preset: SmoothPreset) -> Result<Mesh, StrError> {
        let mc = self.to_meshcraft()?;
        let smoothed = mc_gemlab::smooth_mesh(&mc, preset.to_mc(), None).map_err(|e| map_meshcraft_err(&e))?;
        Mesh::from_meshcraft(smoothed, self.ndim)
    }

    /// Applies boundary-preserving 3D tetrahedral topological improvement (`meshcraft::gemlab`).
    pub fn improve_tets(&self, effort: MesherEffort) -> Result<Mesh, StrError> {
        if self.ndim != 3 {
            return Err("improve_tets requires a 3D mesh");
        }
        let mc = self.to_meshcraft()?;
        let improved = mc_gemlab::improve_tets(&mc, effort.to_mc(), None).map_err(|e| map_meshcraft_err(&e))?;
        Mesh::from_meshcraft(improved, 3)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::{Cell, Point, Samples};

    #[test]
    fn mesher_planar_and_solid_work_and_validate_backend_id() {
        // 2D planar rectangle with Tri3, Tri6, Qua4, Qua8
        let mut m2 = Mesher::planar();
        let p0 = m2.add_point(-1, 0.0, 0.0);
        let p1 = m2.add_point(-2, 2.0, 0.0);
        let p2 = m2.add_point(-3, 2.0, 1.0);
        let p3 = m2.add_point(-4, 0.0, 1.0);
        m2.add_segment(-10, p0, p1)
            .add_segment(-20, p1, p2)
            .add_segment(-30, p2, p3)
            .add_segment(-40, p3, p0)
            .add_region(1, 1.0, 0.5, Some(0.25))
            .set_min_angle(25.0)
            .set_gradation(0.3)
            .set_smooth(SmoothPreset::Standard)
            .set_effort(MesherEffort::Standard)
            .set_renumber(true);

        let tri3 = m2.generate(GeoKind::Tri3).unwrap();
        tri3.check_all().unwrap();
        assert!(tri3.cells.iter().all(|c| c.kind == GeoKind::Tri3));

        let qua4 = m2.generate(GeoKind::Qua4).unwrap();
        qua4.check_all().unwrap();
        assert!(qua4.cells.iter().all(|c| c.kind == GeoKind::Qua4));

        // Smooth helper works cleanly
        let smoothed = tri3.smooth(SmoothPreset::Fast).unwrap();
        smoothed.check_all().unwrap();

        // Unknown backend_id maps cleanly to StrError
        let mut bad = m2.clone();
        bad.set_backend_id("not_a_real_backend");
        assert_eq!(bad.generate(GeoKind::Tri3).err(), Some("meshcraft: unknown backend_id"));

        // 3D solid cube with Tet4, Tet10, Hex8, Hex20
        let mut m3 = Mesher::solid();
        for z in [0.0, 1.0] {
            for (x, y) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                m3.add_point(0, x, y, z);
            }
        }
        m3.add_facet(-1, &[0, 3, 2, 1]);
        m3.add_facet(-2, &[4, 5, 6, 7]);
        m3.add_facet(-3, &[0, 1, 5, 4]);
        m3.add_facet(-4, &[1, 2, 6, 5]);
        m3.add_facet(-5, &[2, 3, 7, 6]);
        m3.add_facet(-6, &[3, 0, 4, 7]);
        m3.add_region(1, 0.5, 0.5, 0.5, Some(0.1));
        m3.set_hex_strategy(HexStrategy::StructuredBox);
        m3.set_target_edge_length(0.5);

        let tet4 = m3.generate(GeoKind::Tet4).unwrap();
        tet4.check_all().unwrap();
        let imp = tet4.improve_tets(MesherEffort::Fast).unwrap();
        imp.check_all().unwrap();

        let hex20 = m3.generate(GeoKind::Hex20).unwrap();
        hex20.check_all().unwrap();
        assert!(hex20.cells.iter().all(|c| c.kind == GeoKind::Hex20));
    }

    #[test]
    fn from_pslg_supports_both_region_cells_and_1d_wire_mode() {
        // Mode 1: 2D super-cell PSLG (Samples::two_qua4)
        let pslg = Samples::two_qua4();
        let mut m = Mesher::from_pslg(&pslg).unwrap();
        let mut max_areas = HashMap::new();
        max_areas.insert(1, 0.25);
        max_areas.insert(2, 0.25);
        m.set_max_areas(&max_areas);
        let mesh = m.generate(GeoKind::Tri6).unwrap();
        mesh.check_all().unwrap();
        assert!(mesh.cells.iter().all(|c| c.kind == GeoKind::Tri6));

        // Mode 2: 1D wire PSLG (Lin2 segments)
        let wire = Mesh {
            ndim: 2,
            points: vec![
                Point {
                    id: 0,
                    marker: -1,
                    coords: vec![0.0, 0.0],
                },
                Point {
                    id: 1,
                    marker: -2,
                    coords: vec![2.0, 0.0],
                },
                Point {
                    id: 2,
                    marker: -3,
                    coords: vec![2.0, 1.0],
                },
                Point {
                    id: 3,
                    marker: -4,
                    coords: vec![0.0, 1.0],
                },
            ],
            cells: vec![
                Cell {
                    id: 0,
                    marker: -10,
                    kind: GeoKind::Lin2,
                    points: vec![0, 1],
                },
                Cell {
                    id: 1,
                    marker: -20,
                    kind: GeoKind::Lin2,
                    points: vec![1, 2],
                },
                Cell {
                    id: 2,
                    marker: -30,
                    kind: GeoKind::Lin2,
                    points: vec![2, 3],
                },
                Cell {
                    id: 3,
                    marker: -40,
                    kind: GeoKind::Lin2,
                    points: vec![3, 0],
                },
            ],
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        let mut mw = Mesher::from_pslg(&wire).unwrap();
        mw.add_region(5, 1.0, 0.5, Some(0.25));
        let wmesh = mw.generate(GeoKind::Tri3).unwrap();
        wmesh.check_all().unwrap();
        assert!(wmesh.cells.iter().all(|c| c.marker == 5));
    }

    #[test]
    fn from_plc_works_on_cube_shell_mesh() {
        let plc = Samples::one_hex8();
        let mut m = Mesher::from_plc(&plc).unwrap();
        m.add_region(7, 0.5, 0.5, 0.5, Some(0.2));
        let mesh = m.generate(GeoKind::Tet4).unwrap();
        mesh.check_all().unwrap();
        assert!(mesh.cells.iter().all(|c| c.marker == 7));
    }

    #[test]
    fn quarter_ring_2d_and_3d_support_all_tri_qua_tet_hex_kinds() {
        // 2D: Tri3, Tri6, Tri10, Tri15, Qua4, Qua8, Qua16
        for kind in [
            GeoKind::Tri3,
            GeoKind::Tri6,
            GeoKind::Tri10,
            GeoKind::Tri15,
            GeoKind::Qua4,
            GeoKind::Qua8,
            GeoKind::Qua16,
        ] {
            let mesh = Mesher::quarter_ring_2d(1.0, 2.0, 2, 4, kind, None, false).unwrap();
            mesh.check_all().unwrap();
            assert!(mesh.cells.iter().all(|c| c.kind == kind));
            // Verify inner and outer arc nodes lie on exact circles!
            for p in &mesh.points {
                let r = (p.coords[0] * p.coords[0] + p.coords[1] * p.coords[1]).sqrt();
                if p.marker == MARKER_INNER {
                    assert!((r - 1.0).abs() < 1.0e-8, "{kind:?} inner r={r}");
                } else if p.marker == MARKER_OUTER {
                    assert!((r - 2.0).abs() < 1.0e-8, "{kind:?} outer r={r}");
                }
            }
        }

        // 3D: Tet4, Tet10, Tet20, Hex8, Hex20, Hex32
        for kind in [
            GeoKind::Tet4,
            GeoKind::Tet10,
            GeoKind::Tet20,
            GeoKind::Hex8,
            GeoKind::Hex20,
            GeoKind::Hex32,
        ] {
            let mesh = Mesher::quarter_ring_3d(1.0, 2.0, 1.0, 2, 4, 2, kind, None, false)
                .unwrap_or_else(|e| panic!("quarter_ring_3d({kind:?}) failed: {e}"));
            mesh.check_all()
                .unwrap_or_else(|e| panic!("quarter_ring_3d({kind:?}) check_all failed: {e}"));
            assert!(mesh.cells.iter().all(|c| c.kind == kind));
            assert!(mesh.points.iter().any(|p| p.marker == MARKER_A));
            assert!(mesh.points.iter().any(|p| p.marker == MARKER_B));
            assert!(mesh.points.iter().any(|p| p.marker == MARKER_C));
            assert!(mesh.points.iter().any(|p| p.marker == MARKER_D));
            // Verify machine-precision cylindrical boundary geometry on all 3D shapes
            // including elevated cubic Tet20 and Hex32 (`m1`).
            let mut max_in = 0.0_f64;
            let mut max_out = 0.0_f64;
            for p in &mesh.points {
                let r = (p.coords[0] * p.coords[0] + p.coords[1] * p.coords[1]).sqrt();
                if p.marker == MARKER_INNER {
                    max_in = max_in.max((r - 1.0).abs());
                } else if p.marker == MARKER_OUTER {
                    max_out = max_out.max((r - 2.0).abs());
                }
            }
            assert!(max_in < 1.0e-12, "{kind:?} inner max_err={max_in:.3e}");
            assert!(max_out < 1.0e-12, "{kind:?} outer max_err={max_out:.3e}");
        }
    }

    #[test]
    fn mesher_builders_setters_and_error_paths_are_covered() {
        // Exercise all enum converters directly.
        for qs in [
            QuadStrategy::Auto,
            QuadStrategy::IndirectBlossom,
            QuadStrategy::AdvancingFront,
            QuadStrategy::Quadtree,
            QuadStrategy::Bipartite,
            QuadStrategy::FrontalDirect,
        ] {
            let _ = qs.to_mc();
        }
        for hs in [
            HexStrategy::Auto,
            HexStrategy::StructuredBox,
            HexStrategy::Swept2p5D,
            HexStrategy::Tubular,
            HexStrategy::OctreeGrid,
        ] {
            let _ = hs.to_mc();
        }
        for sp in [
            SmoothPreset::None,
            SmoothPreset::Fast,
            SmoothPreset::Standard,
            SmoothPreset::HighQuality,
            SmoothPreset::Untangle,
        ] {
            let _ = sp.to_mc();
        }
        for ef in [MesherEffort::Fast, MesherEffort::Standard, MesherEffort::HighQuality] {
            let _ = ef.to_mc();
        }

        // 2D builder setters: hole, ellipse arc, point/segment sizing, quad strategy, error kind.
        let mut m2 = Mesher::planar();
        let a0 = m2.add_point(-1, 0.0, 0.0);
        let a1 = m2.add_point(-2, 4.0, 0.0);
        let a2 = m2.add_point(-3, 4.0, 4.0);
        let a3 = m2.add_point(-4, 0.0, 4.0);
        let h0 = m2.add_point(0, 1.5, 1.5);
        let h1 = m2.add_point(0, 2.5, 1.5);
        let h2 = m2.add_point(0, 2.5, 2.5);
        let h3 = m2.add_point(0, 1.5, 2.5);
        m2.add_segment(-10, a0, a1)
            .add_segment(-20, a1, a2)
            .add_segment(-30, a2, a3)
            .add_segment(-40, a3, a0)
            .add_segment(-50, h0, h1)
            .add_segment(-50, h1, h2)
            .add_segment(-50, h2, h3)
            .add_segment(-50, h3, h0)
            .add_region(1, 0.5, 0.5, None)
            .add_hole(2.0, 2.0)
            .set_max_area(0.5)
            .set_target_edge_length(0.8)
            .set_point_sizing(0.0, 0.0, 0.4, 0.5)
            .set_segment_sizing([0.0, 0.0], [4.0, 0.0], 0.5, 0.3)
            .set_quad_strategy(QuadStrategy::IndirectBlossom)
            .set_smooth(SmoothPreset::Fast)
            .set_effort(MesherEffort::Fast);
        assert_eq!(
            m2.generate(GeoKind::Tet4).err(),
            Some("target GeoKind must be a 2D Tri or Qua shape")
        );
        let holed_qua = m2.generate(GeoKind::Qua4).unwrap();
        holed_qua.check_all().unwrap();
        assert_eq!(
            holed_qua.improve_tets(MesherEffort::Fast).err(),
            Some("improve_tets requires a 3D mesh")
        );
        let sm = holed_qua.smooth(SmoothPreset::Standard).unwrap();
        sm.check_all().unwrap();

        // Exercise add_ellipse_arc on an elliptical quarter-domain with Tri10 elevation.
        let mut ell = Mesher::planar();
        let rx = 2.0;
        let ry = 1.0;
        let o = ell.add_point(-1, 0.0, 0.0);
        let mut arc_pts = Vec::new();
        let n_seg = 6usize;
        for i in 0..=n_seg {
            let th = (0.5 * PI) * (i as f64) / (n_seg as f64);
            arc_pts.push(ell.add_point(0, rx * th.cos(), ry * th.sin()));
        }
        ell.add_segment(-2, o, arc_pts[0]);
        for i in 0..n_seg {
            ell.add_segment(-10, arc_pts[i], arc_pts[i + 1]);
        }
        ell.add_segment(-3, arc_pts[n_seg], o);
        ell.add_region(1, 0.5, 0.3, None);
        ell.add_ellipse_arc(-10, 0.0, 0.0, rx, ry, 0.0);
        ell.set_target_edge_length(0.4);
        let ell_tri10 = ell.generate(GeoKind::Tri10).unwrap();
        ell_tri10.check_all().unwrap();
        for p in &ell_tri10.points {
            if p.marker == -10 {
                let val = (p.coords[0] / rx).powi(2) + (p.coords[1] / ry).powi(2);
                assert!((val - 1.0).abs() < 1.0e-10, "Tri10 ellipse boundary error: val={val}");
            }
        }

        // 3D builder setters: marked_edge, hole, sphere patch, max_volume, max_volumes,
        // min_angle, gradation, smooth, effort, backend_id, renumber, point/segment sizing.
        let mut m3 = Mesher::solid();
        for z in [0.0, 1.0] {
            for (x, y) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                m3.add_point(0, x, y, z);
            }
        }
        m3.add_facet(-1, &[0, 3, 2, 1]);
        m3.add_facet(-2, &[4, 5, 6, 7]);
        m3.add_facet(-3, &[0, 1, 5, 4]);
        m3.add_facet(-4, &[1, 2, 6, 5]);
        m3.add_facet(-5, &[2, 3, 7, 6]);
        m3.add_facet(-6, &[3, 0, 4, 7]);
        m3.add_marked_edge(-100, 0, 1)
            .add_region(1, 0.5, 0.5, 0.5, None)
            .set_max_volume(0.2)
            .set_min_angle(10.0)
            .set_gradation(0.35)
            .set_point_sizing(0.5, 0.5, 0.5, 0.4, 0.2)
            .set_segment_sizing([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0.4, 0.1)
            .set_smooth(SmoothPreset::Fast)
            .set_effort(MesherEffort::Fast)
            .set_renumber(true);
        let mut mv_map = HashMap::new();
        mv_map.insert(1, 0.2);
        m3.set_max_volumes(&mv_map);
        assert_eq!(
            m3.generate(GeoKind::Tri3).err(),
            Some("target GeoKind must be a 3D Tet or Hex shape")
        );
        let tet4 = m3.generate(GeoKind::Tet4).unwrap();
        tet4.check_all().unwrap();
        let tet4_sm = tet4.smooth(SmoothPreset::Fast).unwrap();
        tet4_sm.check_all().unwrap();
        let tet4_imp = tet4.improve_tets(MesherEffort::Fast).unwrap();
        tet4_imp.check_all().unwrap();

        let mut bad3 = m3.clone();
        bad3.set_backend_id("unknown_3d_backend");
        assert_eq!(
            bad3.generate(GeoKind::Tet4).err(),
            Some("meshcraft: unknown backend_id")
        );

        // Exercise add_sphere_patch & add_hole setters on a builder.
        let mut sph = Mesher::solid();
        sph.add_sphere_patch(-1, [0.0, 0.0, 0.0], 1.0);
        sph.add_hole(0.0, 0.0, 0.0);
        assert_eq!(sph.input.holes.len(), 1);
        assert!(sph.input.marker_patches.contains_key(&-1));

        // Error branches on from_pslg, from_plc, quarter_ring_2d, quarter_ring_3d.
        assert_eq!(
            Mesher::from_pslg(&Samples::one_hex8()).err(),
            Some("the PSLG mesh must be 2D")
        );
        let tiny2 = Mesh {
            ndim: 2,
            points: vec![Point {
                id: 0,
                marker: 0,
                coords: vec![0.0, 0.0],
            }],
            cells: Vec::new(),
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        assert_eq!(
            Mesher::from_pslg(&tiny2).err(),
            Some("the PSLG mesh must have at least 3 points")
        );
        assert_eq!(
            Mesher::from_plc(&Samples::two_qua4()).err(),
            Some("the PLC mesh must be 3D")
        );
        let tiny3 = Mesh {
            ndim: 3,
            points: vec![Point {
                id: 0,
                marker: 0,
                coords: vec![0.0, 0.0, 0.0],
            }],
            cells: Vec::new(),
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        assert_eq!(
            Mesher::from_plc(&tiny3).err(),
            Some("the PLC mesh must have at least 4 points")
        );

        assert!(Mesher::quarter_ring_2d(1.0, 2.0, 0, 2, GeoKind::Tri3, None, false).is_err());
        assert!(Mesher::quarter_ring_2d(1.0, 2.0, 2, 0, GeoKind::Tri3, None, false).is_err());
        assert!(Mesher::quarter_ring_2d(2.0, 1.0, 2, 2, GeoKind::Tri3, None, false).is_err());
        assert!(Mesher::quarter_ring_2d(1.0, 2.0, 2, 2, GeoKind::Tet4, None, false).is_err());
        let qr2_area = Mesher::quarter_ring_2d(1.0, 2.0, 2, 3, GeoKind::Tri3, Some(0.2), true).unwrap();
        qr2_area.check_all().unwrap();

        assert!(Mesher::quarter_ring_3d(1.0, 2.0, 1.0, 0, 2, 1, GeoKind::Tet4, None, false).is_err());
        assert!(Mesher::quarter_ring_3d(1.0, 2.0, 1.0, 2, 0, 1, GeoKind::Tet4, None, false).is_err());
        assert!(Mesher::quarter_ring_3d(1.0, 2.0, 1.0, 2, 2, 0, GeoKind::Tet4, None, false).is_err());
        assert!(Mesher::quarter_ring_3d(1.0, 2.0, 0.0, 2, 2, 1, GeoKind::Tet4, None, false).is_err());
        assert!(Mesher::quarter_ring_3d(2.0, 1.0, 1.0, 2, 2, 1, GeoKind::Tet4, None, false).is_err());
        assert!(Mesher::quarter_ring_3d(1.0, 2.0, 1.0, 2, 2, 1, GeoKind::Tri3, None, false).is_err());
        let qr3_hex_fast = Mesher::quarter_ring_3d_with_effort(
            1.0,
            2.0,
            1.0,
            2,
            3,
            2,
            GeoKind::Hex8,
            Some(0.25),
            MesherEffort::Fast,
            true,
        )
        .unwrap();
        qr3_hex_fast.check_all().unwrap();
        let qr3_tet_fast = Mesher::quarter_ring_3d_with_effort(
            1.0,
            2.0,
            1.0,
            2,
            3,
            2,
            GeoKind::Tet4,
            Some(0.25),
            MesherEffort::Fast,
            true,
        )
        .unwrap();
        qr3_tet_fast.check_all().unwrap();
    }

    #[test]
    fn tet20_shared_cap_marker_snaps_both_caps_to_exact_cylinder() {
        // S1 + S2 regression: both z = 0 and z = 1 caps share marker -9, and y = 0 is unmarked (0).
        let (rmin, rmax, thickness) = (1.0_f64, 2.0_f64, 1.0_f64);
        let (nr, na, nz) = (2usize, 4usize, 2usize);
        let dr = (rmax - rmin) / (nr as f64);
        let da = (0.5 * PI) / (na as f64);
        let dz = thickness / (nz as f64);
        let n_ring = 2 * (nr + 1) + 2 * (na - 1);

        let mut b = Mesher::solid();
        let mut layers: Vec<Vec<PointId>> = Vec::with_capacity(nz + 1);
        for k in 0..=nz {
            let z = (k as f64) * dz;
            let mut ring = Vec::with_capacity(n_ring);
            ring.push(b.add_point(0, rmin, 0.0, z));
            for i in 1..=nr {
                ring.push(b.add_point(0, rmin + (i as f64) * dr, 0.0, z));
            }
            for i in 1..=na {
                let a = (i as f64) * da;
                let (x, y) = if i == na {
                    (0.0, rmax)
                } else {
                    (rmax * a.cos(), rmax * a.sin())
                };
                ring.push(b.add_point(0, x, y, z));
            }
            for i in 1..=nr {
                ring.push(b.add_point(0, 0.0, rmin + ((nr - i) as f64) * dr, z));
            }
            for i in 1..na {
                let a = ((na - i) as f64) * da;
                ring.push(b.add_point(0, rmin * a.cos(), rmin * a.sin(), z));
            }
            layers.push(ring);
        }
        let mut bot = layers[0].clone();
        bot.reverse();
        b.add_facet(-9, &bot);
        b.add_facet(-9, &layers[nz]); // same marker -9 on z = 1!
        for k in 0..nz {
            let lo = &layers[k];
            let hi = &layers[k + 1];
            for i in 0..n_ring {
                let j = (i + 1) % n_ring;
                let marker = if i < nr {
                    0 // unmarked y = 0 planar wall
                } else if i < nr + na {
                    -6
                } else if i < 2 * nr + na {
                    -8
                } else {
                    -5
                };
                b.add_facet(marker, &[lo[i], lo[j], hi[j], hi[i]]);
            }
        }
        let rmid = 0.5 * (rmin + rmax);
        let amid = 0.25 * PI;
        b.add_region(1, rmid * amid.cos(), rmid * amid.sin(), 0.5 * thickness, None);
        b.add_cylinder_patch(-5, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], rmin);
        b.add_cylinder_patch(-6, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], rmax);

        let mesh = b.generate(GeoKind::Tet20).unwrap();
        mesh.check_all().unwrap();
        let mut z0_in = 0usize;
        let mut z1_in = 0usize;
        for p in &mesh.points {
            assert!(p.coords[1] >= -1.0e-11, "unmarked y=0 wall drifted: {}", p.coords[1]);
            assert!(
                p.coords[2] >= -1.0e-11 && p.coords[2] <= thickness + 1.0e-11,
                "cap z drifted: {}",
                p.coords[2]
            );
            if p.marker == -5 {
                let r = (p.coords[0] * p.coords[0] + p.coords[1] * p.coords[1]).sqrt();
                assert!((r - rmin).abs() < 1.0e-12, "Tet20 inner r={r}");
                if p.coords[2].abs() < 1.0e-11 {
                    z0_in += 1;
                } else if (p.coords[2] - thickness).abs() < 1.0e-11 {
                    z1_in += 1;
                }
            }
        }
        assert!(
            z0_in > 0 && z1_in > 0,
            "expected Tet20 inner rim nodes on both z=0 and z=1"
        );
    }
}
