//! Makes available common structures needed to generate or use meshes
//!
//! You may write `use gemlab::prelude::*` in your code and obtain
//! access to commonly used functionality.

pub use crate::mesh::{
    At, Block, Camera3D, Cell, CellId, CellMarker, Curve, Draw, Edge, Edges, EmbeddedCurveSegment, Face, Faces,
    Features, HexStrategy, IntersectCurveOptions, Layout, Mesh, MeshQualityReport, Mesher, Mesher2d, Mesher3d,
    MesherEffort, Point, PointId, PointMarker, QuadStrategy, SmoothPreset, Structured, Style2D, Style3D, embed_curves,
    join_meshes,
};
pub use crate::shapes::{GeoClass, GeoKind, Scratchpad};
pub use crate::util::any_x;
