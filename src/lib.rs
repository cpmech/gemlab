//! Gemlab -- Geometry, meshes, and integration for finite element analyses

/// Defines a type alias for the error type as a static string
pub type StrError = &'static str;

pub mod geometry;
pub mod graph;
pub mod integ;
pub mod mesh;
pub mod prelude;
pub mod recovery;
pub mod shapes;
pub mod util;

// run code from README file
#[cfg(doctest)]
mod test_readme {
    macro_rules! external_doc_test {
        ($x:expr) => {
            #[doc = $x]
            struct _ExternalDocTest;
        };
    }
    external_doc_test!(include_str!("../README.md"));
}
