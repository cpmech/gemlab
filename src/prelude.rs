//! Makes available common structures needed to generate or use meshes
//!
//! You may write `use gemlab::prelude::*` in your code and obtain
//! access to commonly used functionality.

pub use crate::mesh::{
    join_meshes, At, Block, Camera3D, Cell, CellId, CellMarker, Draw, Edge, Edges, Face, Faces, Features, Layout, Mesh,
    Point, PointId, PointMarker, Structured, Style2D, Style3D, Unstructured,
};
pub use crate::shapes::{GeoClass, GeoKind, Scratchpad};
pub use crate::util::any_x;
