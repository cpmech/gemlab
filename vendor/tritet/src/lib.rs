//! Triangle and tetrahedron mesh generators

/// Defines a type alias for the error type as a static string
pub type StrError = &'static str;

mod constants;
mod conversion;
mod input_data_tet_mesh;
mod input_data_tri_mesh;
mod tetgen;
mod tetgen_paraview;
mod trigen;
mod trigen_paraview;
mod util;
pub use input_data_tet_mesh::*;
pub use input_data_tri_mesh::*;
pub use tetgen::*;
pub use trigen::*;
pub use util::*;
