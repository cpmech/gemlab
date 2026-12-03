//! Makes available common structures needed to generate or use meshes
//!
//! You may write `use gemlab::prelude::*` in your code and obtain
//! access to commonly used functionality.

pub use crate::mesh::{
    embed_curves, join_meshes, At, Block, Camera3D, Cell, CellId, CellMarker, Curve, Draw, Edge, Edges,
    EmbeddedCurveSegment, Face, Faces, Features, IntersectCurveOptions, Layout, Mesh, Point, PointId, PointMarker,
    Structured, Style2D, Style3D, Unstructured,
};
pub use crate::shapes::{GeoClass, GeoKind, Scratchpad};
pub use crate::util::any_x;
