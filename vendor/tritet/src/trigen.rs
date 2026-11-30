use crate::constants::{handle_status, TRITET_TO_TRIANGLE};
use crate::conversion::to_i32;
use crate::InputDataTriMesh;
use crate::StrError;

#[repr(C)]
pub(crate) struct ExtTrigen {
    data: [u8; 0],
    marker: core::marker::PhantomData<(*mut u8, core::marker::PhantomPinned)>,
}

extern "C" {
    fn tri_new_trigen(npoint: i32, nsegment: i32, nregion: i32, nhole: i32) -> *mut ExtTrigen;
    fn tri_drop_trigen(trigen: *mut ExtTrigen);
    fn tri_set_point(trigen: *mut ExtTrigen, index: i32, marker: i32, x: f64, y: f64) -> i32;
    fn tri_set_segment(trigen: *mut ExtTrigen, index: i32, marker: i32, a: i32, b: i32) -> i32;
    fn tri_set_region(trigen: *mut ExtTrigen, index: i32, marker: i32, x: f64, y: f64, max_area: f64) -> i32;
    fn tri_set_hole(trigen: *mut ExtTrigen, index: i32, x: f64, y: f64) -> i32;
    fn tri_run_delaunay(trigen: *mut ExtTrigen, verbose: i32) -> i32;
    fn tri_run_voronoi(trigen: *mut ExtTrigen, verbose: i32) -> i32;
    fn tri_run_triangulate(
        trigen: *mut ExtTrigen,
        verbose: i32,
        quadratic: i32,
        allow_new_points_on_bry: i32,
        global_max_area: f64,
        global_min_angle: f64,
    ) -> i32;
    fn tri_out_npoint(trigen: *mut ExtTrigen) -> i32;
    fn tri_out_nsegment(trigen: *mut ExtTrigen) -> i32;
    fn tri_out_ncell(trigen: *mut ExtTrigen) -> i32;
    fn tri_out_cell_npoint(trigen: *mut ExtTrigen) -> i32;
    fn tri_out_point(trigen: *mut ExtTrigen, index: i32, dim: i32) -> f64;
    fn tri_out_point_marker(trigen: *mut ExtTrigen, index: i32) -> i32;
    fn tri_out_segment_point(trigen: *mut ExtTrigen, index: i32, side: i32) -> i32;
    fn tri_out_segment_marker(trigen: *mut ExtTrigen, index: i32) -> i32;
    fn tri_out_cell_point(trigen: *mut ExtTrigen, index: i32, corner: i32) -> i32;
    fn tri_out_cell_marker(trigen: *mut ExtTrigen, index: i32) -> i32;
    fn tri_out_voronoi_npoint(trigen: *mut ExtTrigen) -> i32;
    fn tri_out_voronoi_point(trigen: *mut ExtTrigen, index: i32, dim: i32) -> f64;
    fn tri_out_voronoi_nedge(trigen: *mut ExtTrigen) -> i32;
    fn tri_out_voronoi_edge_point(trigen: *mut ExtTrigen, index: i32, side: i32) -> i32;
    fn tri_out_voronoi_edge_point_b_direction(trigen: *mut ExtTrigen, index: i32, dim: i32) -> f64;
}

/// Holds the index of an endpoint on a Voronoi edge or the direction of the Voronoi edge
#[derive(Clone, Debug)]
pub enum VoronoiEdgePoint {
    /// The index of the endpoint
    Index(usize),

    /// The direction of the infinite ray
    Direction(f64, f64),
}

/// Implements high-level functions to call Shewchuk's Triangle C-Code
///
/// The input of Trigen is either a cloud of points or a Planar Straight Line Graph (PSLG)
/// (see definitions below and also in the README file). The cloud of points is used for Voronoi
/// tessellation whereas the PSLG is used for mesh generation. The setting up of the input data is
/// done via the following member functions:
///
/// * [Trigen::set_point] -- sets the point coordinates
/// * [Trigen::set_segment] -- sets the segment endpoint IDs
/// * [Trigen::set_region] -- marks a region within the PSLG
/// * [Trigen::set_hole] -- marks a hole within the PSLG
///
/// **Note:** All indices are zero-based.
///
/// # Warning
///
/// **Not thread-safe:** the underlying Triangle C library keeps process-wide (static) state
/// for its robust geometric predicates, which is (re)initialized on every call to
/// [Trigen::generate_delaunay], [Trigen::generate_voronoi], and [Trigen::generate_mesh].
/// Calling those methods concurrently from multiple threads may produce incorrect results or
/// crash. Serialize calls with a process-wide mutex (or run the generators in separate processes).
///
/// # Examples
///
/// ## Delaunay triangulation
///
/// ```
/// use tritet::{StrError, Trigen};
///
/// const SAVE_FIGURE: bool = false;
///
/// fn main() -> Result<(), StrError> {
///     // allocate data for 10 points
///     let mut trigen = Trigen::new(10, None, None, None)?;
///
///     // set points
///     trigen
///         .set_point(0, 0, 0.478554, 0.00869692)?
///         .set_point(1, 0, 0.13928, 0.180603)?
///         .set_point(2, 0, 0.578587, 0.760349)?
///         .set_point(3, 0, 0.903726, 0.975904)?
///         .set_point(4, 0, 0.0980015, 0.981755)?
///         .set_point(5, 0, 0.133721, 0.348832)?
///         .set_point(6, 0, 0.648071, 0.369534)?
///         .set_point(7, 0, 0.230951, 0.558482)?
///         .set_point(8, 0, 0.0307942, 0.459123)?
///         .set_point(9, 0, 0.540745, 0.331184)?;
///
///     // generate Delaunay triangulation
///     trigen.generate_delaunay(false)?;
///
///     // draw triangles
///     if SAVE_FIGURE {
///         let mut plot = Plot::new();
///         trigen.draw_triangles(&mut plot, true, true, true, true, None, None, None);
///         plot.set_equal_axes(true)
///             .set_figure_size_points(600.0, 600.0)
///             .save("/tmp/tritet/doc_triangle_delaunay_1.svg")?;
///     }
///     Ok(())
/// }
/// ```
///
/// ![doc_triangle_delaunay_1.svg](https://raw.githubusercontent.com/cpmech/tritet/main/data/figures/doc_triangle_delaunay_1.svg)
///
/// ## Voronoi tessellation
///
/// ```
/// use tritet::{StrError, Trigen};
///
/// const SAVE_FIGURE: bool = false;
///
/// fn main() -> Result<(), StrError> {
///     // allocate data for 10 points
///     let mut trigen = Trigen::new(10, None, None, None)?;
///
///     // set points
///     trigen
///         .set_point(0, 0, 0.478554, 0.00869692)?
///         .set_point(1, 0, 0.13928, 0.180603)?
///         .set_point(2, 0, 0.578587, 0.760349)?
///         .set_point(3, 0, 0.903726, 0.975904)?
///         .set_point(4, 0, 0.0980015, 0.981755)?
///         .set_point(5, 0, 0.133721, 0.348832)?
///         .set_point(6, 0, 0.648071, 0.369534)?
///         .set_point(7, 0, 0.230951, 0.558482)?
///         .set_point(8, 0, 0.0307942, 0.459123)?
///         .set_point(9, 0, 0.540745, 0.331184)?;
///
///     // generate Voronoi tessellation
///     trigen.generate_voronoi(false)?;
///
///     // draw Voronoi diagram
///     if SAVE_FIGURE {
///         let mut plot = Plot::new();
///         trigen.draw_voronoi(&mut plot);
///         plot.set_equal_axes(true)
///             .set_figure_size_points(600.0, 600.0)
///             .save("/tmp/tritet/doc_triangle_voronoi_1.svg")?;
///     }
///     Ok(())
/// }
/// ```
///
/// ![doc_triangle_voronoi_1.svg](https://raw.githubusercontent.com/cpmech/tritet/main/data/figures/doc_triangle_voronoi_1.svg)
///
/// ## Mesh generation
///
/// ```
/// use tritet::{StrError, Trigen};
///
/// const SAVE_FIGURE: bool = false;
///
/// fn main() -> Result<(), StrError> {
///     // allocate data for 12 points, 10 segments, 2 regions, and 1 hole
///     let mut trigen = Trigen::new(12, Some(10), Some(2), Some(1))?;
///
///     // set points
///     trigen
///         .set_point(0, 0, 0.0, 0.0)?
///         .set_point(1, 0, 1.0, 0.0)?
///         .set_point(2, 0, 1.0, 1.0)?
///         .set_point(3, 0, 0.0, 1.0)?
///         .set_point(4, 0, 0.2, 0.2)?
///         .set_point(5, 0, 0.8, 0.2)?
///         .set_point(6, 0, 0.8, 0.8)?
///         .set_point(7, 0, 0.2, 0.8)?
///         .set_point(8, 0, 0.0, 0.5)?
///         .set_point(9, 0, 0.2, 0.5)?
///         .set_point(10, 0, 0.8, 0.5)?
///         .set_point(11, 0, 1.0, 0.5)?;
///
///     // set segments
///     trigen
///         .set_segment(0, -1, 0, 1)?
///         .set_segment(1, -1, 1, 2)?
///         .set_segment(2, -1, 2, 3)?
///         .set_segment(3, -1, 3, 0)?
///         .set_segment(4, -1, 4, 5)?
///         .set_segment(5, -1, 5, 6)?
///         .set_segment(6, -1, 6, 7)?
///         .set_segment(7, -1, 7, 4)?
///         .set_segment(8, -1, 8, 9)?
///         .set_segment(9, -1, 10, 11)?;
///
///     // set regions
///     trigen
///         .set_region(0, 1, 0.1, 0.1, None)?
///         .set_region(1, 2, 0.1, 0.9, None)?;
///
///     // set holes
///     trigen.set_hole(0, 0.5, 0.5)?;
///
///     // generate o2 mesh without constraints
///     trigen.generate_mesh(false, true, false, None, None)?;
///     assert_eq!(trigen.out_ncell(), 12);
///
///     // draw mesh
///     if SAVE_FIGURE {
///         let mut plot = Plot::new();
///         trigen.draw_triangles(&mut plot, true, true, true, true, None, None, None);
///         plot.set_equal_axes(true)
///              .set_figure_size_points(600.0, 600.0)
///              .save("/tmp/tritet/doc_triangle_mesh_1.svg")?;
///     }
///     Ok(())
/// }
/// ```
///
/// The above example can also be implemented using [InputDataTriMesh] as follows:
///
/// ```
/// use tritet::{InputDataTriMesh, StrError, Trigen};
///
/// const SAVE_FIGURE: bool = false;
///
/// fn main() -> Result<(), StrError> {
///     // set input data
///     let input_data = InputDataTriMesh {
///         points: vec![
///             (0, 0.0, 0.0), // boundary marker, x, y
///             (0, 1.0, 0.0),
///             (0, 1.0, 1.0),
///             (0, 0.0, 1.0),
///             (0, 0.2, 0.2),
///             (0, 0.8, 0.2),
///             (0, 0.8, 0.8),
///             (0, 0.2, 0.8),
///             (0, 0.0, 0.5),
///             (0, 0.2, 0.5),
///             (0, 0.8, 0.5),
///             (0, 1.0, 0.5),
///         ],
///         segments: vec![
///             (-1, 0, 1), // boundary marker, point indices
///             (-1, 1, 2),
///             (-1, 2, 3),
///             (-1, 3, 0),
///             (-1, 4, 5),
///             (-1, 5, 6),
///             (-1, 6, 7),
///             (-1, 7, 4),
///             (-1, 8, 9),
///             (-1, 10, 11),
///         ],
///         holes: vec![
///             (0.5, 0.5), // x, y
///         ],
///         regions: vec![
///             (1, 0.1, 0.1, None), // marker, x, y, max area
///             (2, 0.1, 0.9, None),
///         ],
///     };
///
///     // allocate generator from input data
///     let trigen = Trigen::from_input_data(&input_data)?;
///
///     // generate o2 mesh without constraints
///     trigen.generate_mesh(false, true, false, None, None)?;
///     assert_eq!(trigen.out_ncell(), 12);
///
///     // draw mesh
///     if SAVE_FIGURE {
///         let mut plot = Plot::new();
///         trigen.draw_triangles(&mut plot, true, true, true, true, None, None, None);
///         plot.set_equal_axes(true)
///             .set_figure_size_points(600.0, 600.0)
///             .save("/tmp/tritet/doc_triangle_mesh_1.svg")?;
///     }
///     Ok(())
/// }
/// ```
///
/// ![doc_triangle_mesh_1.svg](https://raw.githubusercontent.com/cpmech/tritet/main/data/figures/doc_triangle_mesh_1.svg)
///
/// # Definition of geometric terms -- by J.R.Shewchuk
///
/// For convenience, the following definitions are mirrored from [J. R. Shewchuk' Triangle Website](https://www.cs.cmu.edu/~quake/triangle.defs.html#ccdt).
///
/// A Delaunay triangulation of a vertex set is a triangulation of the vertex set with the property that no vertex in the vertex set falls in the interior of the circumcircle (circle that passes through all three vertices) of any triangle in the triangulation.
///
/// A Voronoi diagram of a vertex set is a subdivision of the plane into polygonal regions (some of which may be infinite), where each region is the set of points in the plane that are closer to some input vertex than to any other input vertex. (The Voronoi diagram is the geometric dual of the Delaunay triangulation.)
///
/// A Planar Straight Line Graph (PSLG) is a collection of vertices and segments. Segments are edges whose endpoints are vertices in the PSLG, and whose presence in any mesh generated from the PSLG is enforced.
///
/// A constrained Delaunay triangulation of a PSLG is similar to a Delaunay triangulation, but each PSLG segment is present as a single edge in the triangulation. A constrained Delaunay triangulation is not truly a Delaunay triangulation. Some of its triangles might not be Delaunay, but they are all constrained Delaunay.
///
/// A conforming Delaunay triangulation (CDT) of a PSLG is a true Delaunay triangulation in which each PSLG segment may have been subdivided into several edges by the insertion of additional vertices, called Steiner points. Steiner points are necessary to allow the segments to exist in the mesh while maintaining the Delaunay property. Steiner points are also inserted to meet constraints on the minimum angle and maximum triangle area.
///
/// A constrained conforming Delaunay triangulation (CCDT) of a PSLG is a constrained Delaunay triangulation that includes Steiner points. It usually takes fewer vertices to make a good-quality CCDT than a good-quality CDT, because the triangles do not need to be Delaunay (although they still must be constrained Delaunay).
///
/// # Boundary markers -- by J.R.Shewchuk
///
/// Boundary markers are tags used mainly to identify which output vertices and edges are associated with which PSLG segment, and to identify which vertices and edges occur on a boundary of the triangulation. A common use is to determine where boundary conditions should be applied to a finite element mesh. You can prevent boundary markers from being written into files produced by Triangle by using the -B switch.
///
/// The boundary marker associated with each segment in an output .poly file and each edge in an output .edge file is chosen as follows:
///
/// * If an output edge is part or all of a PSLG segment with a nonzero boundary marker, then the edge is assigned the same marker as the segment.
/// * Otherwise, if the edge occurs on a boundary of the triangulation (including boundaries of holes), then the edge is assigned the marker one (1).
/// * Otherwise, the edge is assigned the marker zero (0).
///
/// The boundary marker associated with each vertex in an output .node file is chosen as follows:
///
/// * If a vertex is assigned a nonzero boundary marker in the input file, then it is assigned the same marker in the output .node file.
/// * Otherwise, if the vertex lies on a PSLG segment (including the segment's endpoints) with a nonzero boundary marker, then the vertex is assigned the same marker. If the vertex lies on several such segments, one of the markers is chosen arbitrarily.
/// * Otherwise, if the vertex occurs on a boundary of the triangulation, then the vertex is assigned the marker one (1).
/// * Otherwise, the vertex is assigned the marker zero (0).
///
/// If you want Triangle to determine for you which vertices and edges are on the boundary, assign them the boundary marker zero (or use no markers at all) in your input files. In the output files, all boundary vertices, edges, and segments will be assigned the value one.
///
/// # References
///
/// See also [J. R. Shewchuk' Triangle Website](https://www.cs.cmu.edu/~quake/triangle.html).
///
/// * **Jonathan Richard Shewchuk**, Triangle: Engineering a 2D Quality Mesh Generator and Delaunay Triangulator, in Applied Computational Geometry: Towards Geometric Engineering (Ming C. Lin and Dinesh Manocha, editors), volume 1148 of Lecture Notes in Computer Science, pages 203-222, Springer-Verlag, Berlin, May 1996.
/// * **Jonathan Richard Shewchuk**, Delaunay Refinement Algorithms for Triangular Mesh Generation, Computational Geometry: Theory and Applications 22(1-3):21-74, May 2002.
pub struct Trigen {
    ext_trigen: *mut ExtTrigen, // data allocated by the c-code
    npoint: usize,              // number of input points in the PSLG
    nsegment: Option<usize>,    // number of input segments in the PSLG
    nregion: Option<usize>,     // number of input regions in the PSLG
    nhole: Option<usize>,       // number of input holes in the PSLG
    all_points_set: bool,       // indicates that all points have been set
    all_segments_set: bool,     // indicates that all segments have been set
    all_regions_set: bool,      // indicates that all regions have been set
    all_holes_set: bool,        // indicates that all holes have been set
}

impl Drop for Trigen {
    /// Tells the c-code to release memory
    fn drop(&mut self) {
        unsafe {
            tri_drop_trigen(self.ext_trigen);
        }
    }
}

impl Trigen {
    /// Allocates a new instance from input data
    ///
    /// # Input
    ///
    /// * `data` -- the [InputDataTriMesh] containing points, segments, holes, and regions
    pub fn from_input_data(data: &InputDataTriMesh) -> Result<Self, StrError> {
        let npoint = data.points.len();
        let nsegment = data.segments.len();
        let nregion = data.regions.len();
        let nhole = data.holes.len();
        let mut trigen = Trigen::new(npoint, Some(nsegment), Some(nregion), Some(nhole))?;
        for (i, p) in data.points.iter().enumerate() {
            trigen.set_point(i, p.0, p.1, p.2)?;
        }
        for (i, s) in data.segments.iter().enumerate() {
            trigen.set_segment(i, s.0, s.1, s.2)?;
        }
        for (i, r) in data.regions.iter().enumerate() {
            trigen.set_region(i, r.0, r.1, r.2, r.3)?;
        }
        for (i, h) in data.holes.iter().enumerate() {
            trigen.set_hole(i, h.0, h.1)?;
        }
        Ok(trigen)
    }

    /// Allocates a new instance
    ///
    /// # Input
    ///
    /// * `npoint` -- is the number of points in the input PSLG
    /// * `nsegment` -- (only for [Trigen::generate_mesh]) is the number of segments in the input PSLG
    /// * `nregion` -- (only for [Trigen::generate_mesh]) is the number of regions in the input PSLG
    /// * `nhole` -- (only for [Trigen::generate_mesh]) is the number of holes in the input PSLG
    pub fn new(
        npoint: usize,
        nsegment: Option<usize>,
        nregion: Option<usize>,
        nhole: Option<usize>,
    ) -> Result<Self, StrError> {
        if npoint < 3 {
            return Err("npoint must be ≥ 3");
        }
        if let Some(ns) = nsegment {
            if ns < 3 {
                return Err("nsegment must be ≥ 3");
            }
        }
        let npoint_i32: i32 = to_i32(npoint);
        let nsegment_i32: i32 = match nsegment {
            Some(v) => to_i32(v),
            None => 0,
        };
        let nregion_i32: i32 = match nregion {
            Some(v) => to_i32(v),
            None => 0,
        };
        let nhole_i32: i32 = match nhole {
            Some(v) => to_i32(v),
            None => 0,
        };
        unsafe {
            let ext_triangle = tri_new_trigen(npoint_i32, nsegment_i32, nregion_i32, nhole_i32);
            if ext_triangle.is_null() {
                return Err("INTERNAL ERROR: cannot allocate ExtTriangle");
            }
            Ok(Trigen {
                ext_trigen: ext_triangle,
                npoint,
                nsegment,
                nregion,
                nhole,
                all_points_set: false,
                all_segments_set: false,
                all_regions_set: false,
                all_holes_set: false,
            })
        }
    }

    /// Sets the point coordinates
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the point and goes from `0` to `npoint` (specified in [Trigen::new])
    /// * `marker` -- is a marker for the point
    /// * `x` -- is x-coordinate of the point
    /// * `y` -- is y-coordinate of the point
    ///
    /// # Note about boundary markers -- by J.R.Shewchuk
    ///
    /// The boundary marker associated with each vertex in the output is chosen as follows:
    ///
    /// * If a vertex is assigned a nonzero boundary marker in the input, then it is assigned the same marker in the output.
    /// * Otherwise, if the vertex lies on a PSLG segment (including the segment's endpoints) with a nonzero boundary marker, then the vertex is assigned the same marker. If the vertex lies on several such segments, one of the markers is chosen arbitrarily.
    /// * Otherwise, if the vertex occurs on a boundary of the triangulation, then the vertex is assigned the marker one (1).
    /// * Otherwise, the vertex is assigned the marker zero (0).
    pub fn set_point(&mut self, index: usize, marker: i32, x: f64, y: f64) -> Result<&mut Self, StrError> {
        unsafe {
            let status = tri_set_point(self.ext_trigen, to_i32(index), marker, x, y);
            handle_status(status)?;
        }
        self.all_points_set = index == self.npoint - 1;
        Ok(self)
    }

    /// Sets the segment endpoint IDs
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the segment and goes from 0 to `nsegment` (passed down to `new`)
    /// * `marker` -- a marker to identify the segment (e.g., a boundary segment)
    /// * `a` -- is the ID (index) of the first point on the segment
    /// * `b` -- is the ID (index) of the second point on the segment
    ///
    /// # Note about boundary markers -- by J.R.Shewchuk
    ///
    /// The boundary marker associated with each segment in the output is chosen as follows:
    ///
    /// * If an output edge is part or all of a PSLG segment with a nonzero boundary marker, then the edge is assigned the same marker as the segment.
    /// * Otherwise, if the edge occurs on a boundary of the triangulation (including boundaries of holes), then the edge is assigned the marker one (1).
    /// * Otherwise, the edge is assigned the marker zero (0).
    pub fn set_segment(&mut self, index: usize, marker: i32, a: usize, b: usize) -> Result<&mut Self, StrError> {
        let nsegment = match self.nsegment {
            Some(n) => n,
            None => return Err("cannot set segment because the number of segments is None"),
        };
        unsafe {
            let status = tri_set_segment(self.ext_trigen, to_i32(index), marker, to_i32(a), to_i32(b));
            handle_status(status)?;
        }
        self.all_segments_set = index == nsegment - 1;
        Ok(self)
    }

    /// Marks a region within the Planar Straight Line Graph (PSLG)
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the region and goes from 0 to `nregion` (passed down to `new`)
    /// * `marker` -- is the marker to identify a group of triangles belonging to this region
    /// * `x` -- is the x-coordinate of the region
    /// * `y` -- is the y-coordinate of the region
    /// * `max_area` -- is the maximum area constraint for the triangles belonging to this region
    pub fn set_region(
        &mut self,
        index: usize,
        marker: i32,
        x: f64,
        y: f64,
        max_area: Option<f64>,
    ) -> Result<&mut Self, StrError> {
        let nregion = match self.nregion {
            Some(n) => n,
            None => return Err("cannot set region because the number of regions is None"),
        };
        let area_constraint = max_area.unwrap_or(-1.0);
        unsafe {
            let status = tri_set_region(self.ext_trigen, to_i32(index), marker, x, y, area_constraint);
            handle_status(status)?;
        }
        self.all_regions_set = index == nregion - 1;
        Ok(self)
    }

    /// Marks a hole within the Planar Straight Line Graph (PSLG)
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the hole and goes from 0 to `nhole` (passed down to `new`)
    /// * `x` -- is the x-coordinate of the hole
    /// * `y` -- is the y-coordinate of the hole
    pub fn set_hole(&mut self, index: usize, x: f64, y: f64) -> Result<&mut Self, StrError> {
        let nhole = match self.nhole {
            Some(n) => n,
            None => return Err("cannot set hole because the number of holes is None"),
        };
        unsafe {
            let status = tri_set_hole(self.ext_trigen, to_i32(index), x, y);
            handle_status(status)?;
        }
        self.all_holes_set = index == nhole - 1;
        Ok(self)
    }

    /// Generates a Delaunay triangulation
    ///
    /// # Warning
    ///
    /// **Not thread-safe:** see the note in [Trigen]. Serialize calls with a process-wide mutex.
    ///
    /// # Input
    ///
    /// * `verbose` -- Prints Triangle's messages to the console
    pub fn generate_delaunay(&self, verbose: bool) -> Result<(), StrError> {
        if !self.all_points_set {
            return Err("cannot generate Delaunay triangulation because not all points are set");
        }
        unsafe {
            let status = tri_run_delaunay(self.ext_trigen, if verbose { 1 } else { 0 });
            handle_status(status)?;
        }
        Ok(())
    }

    /// Generates a Voronoi tessellation and Delaunay triangulation
    ///
    /// # Warning
    ///
    /// **Not thread-safe:** see the note in [Trigen]. Serialize calls with a process-wide mutex.
    ///
    /// # Input
    ///
    /// * `verbose` -- Prints Triangle's messages to the console
    pub fn generate_voronoi(&self, verbose: bool) -> Result<(), StrError> {
        if !self.all_points_set {
            return Err("cannot generate Voronoi tessellation because not all points are set");
        }
        unsafe {
            let status = tri_run_voronoi(self.ext_trigen, if verbose { 1 } else { 0 });
            handle_status(status)?;
        }
        Ok(())
    }

    /// Generates a conforming constrained Delaunay triangulation with some quality constraints
    ///
    /// # Warning
    ///
    /// **Not thread-safe:** see the note in [Trigen]. Serialize calls with a process-wide mutex.
    ///
    /// # Input
    ///
    /// * `verbose` -- Prints Triangle's messages to the console
    /// * `quadratic` -- Generates the middle nodes; e.g., nnode = 6
    /// * `allow_new_points_on_bry:bool` -- Allow the insertion of new (Steiner) points on the boundary
    /// * `global_max_area` -- The maximum area constraint for all generated triangles. Note, this option
    ///   will override any region-specific area constraints set via [Trigen::set_region].
    /// * `global_min_angle` -- The minimum angle constraint is given in degrees (the default minimum angle is twenty degrees)
    pub fn generate_mesh(
        &self,
        verbose: bool,
        quadratic: bool,
        allow_new_points_on_bry: bool,
        global_max_area: Option<f64>,
        global_min_angle: Option<f64>,
    ) -> Result<(), StrError> {
        if !self.all_points_set {
            return Err("cannot generate mesh of triangles because not all points are set");
        }
        if !self.all_segments_set {
            return Err("cannot generate mesh of triangles because not all segments are set");
        }
        let max_area = global_max_area.unwrap_or(0.0);
        let min_angle = global_min_angle.unwrap_or(0.0);
        unsafe {
            let status = tri_run_triangulate(
                self.ext_trigen,
                if verbose { 1 } else { 0 },
                if quadratic { 1 } else { 0 },
                if allow_new_points_on_bry { 1 } else { 0 },
                max_area,
                min_angle,
            );
            handle_status(status)?;
        }
        Ok(())
    }

    /// Returns the number of (output) points of the Delaunay triangulation (constrained or not)
    pub fn out_npoint(&self) -> usize {
        unsafe { tri_out_npoint(self.ext_trigen) as usize }
    }

    /// Returns the number of (output) segments generated on the PSLG (not the interior)
    ///
    /// **Note:** This option is only available when calling [Trigen::generate_mesh]
    pub fn out_nsegment(&self) -> usize {
        unsafe { tri_out_nsegment(self.ext_trigen) as usize }
    }

    /// Returns the number of (output) triangles (aka cells) on the Delaunay triangulation (constrained or not)
    pub fn out_ncell(&self) -> usize {
        unsafe { tri_out_ncell(self.ext_trigen) as usize }
    }

    /// Returns the number of nodes on a triangle (e.g., 3 or 6)
    pub fn out_cell_npoint(&self) -> usize {
        unsafe { tri_out_cell_npoint(self.ext_trigen) as usize }
    }

    /// Returns the (output) generated point
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the point and goes from `0` to `out_npoint`
    /// * `dim` -- is the space dimension index: 0 or 1
    ///
    /// # Output
    ///
    /// Returns `x` or `y`
    ///
    /// # Warning
    ///
    /// This function will return zero values if `index` or `dim` is out of range.
    pub fn out_point(&self, index: usize, dim: usize) -> f64 {
        unsafe { tri_out_point(self.ext_trigen, to_i32(index), to_i32(dim)) }
    }

    /// Returns the marker of an output point
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the point and goes from `0` to `out_npoint`
    ///
    /// # Warning
    ///
    /// This function will return zero if `index` is out of range.
    ///
    /// # Note about boundary markers -- by J.R.Shewchuk
    ///
    /// The boundary marker associated with each vertex in the output is chosen as follows:
    ///
    /// * If a vertex is assigned a nonzero boundary marker in the input, then it is assigned the same marker in the output.
    /// * Otherwise, if the vertex lies on a PSLG segment (including the segment's endpoints) with a nonzero boundary marker, then the vertex is assigned the same marker. If the vertex lies on several such segments, one of the markers is chosen arbitrarily.
    /// * Otherwise, if the vertex occurs on a boundary of the triangulation, then the vertex is assigned the marker one (1).
    /// * Otherwise, the vertex is assigned the marker zero (0).
    pub fn out_point_marker(&self, index: usize) -> i32 {
        unsafe { tri_out_point_marker(self.ext_trigen, to_i32(index)) }
    }

    /// Returns the ID of a point of a segment generated on the PSLG
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the PSLG segment and goes from `0` to `out_nsegment`
    /// * `side` -- `0` or `1`; corresponds to the "side" of the segment
    ///
    /// # Warning
    ///
    /// This function will return zero values if the `index` or `side` is out of range.
    pub fn out_segment_point(&self, index: usize, side: usize) -> usize {
        unsafe { tri_out_segment_point(self.ext_trigen, to_i32(index), to_i32(side)) as usize }
    }

    /// Returns the marker attached to the output segment
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the PSLG segment and goes from `0` to `out_nsegment`
    ///
    /// # Warning
    ///
    /// This function will return zero values if the `index` is out of range.
    ///
    /// # Note about boundary markers -- by J.R.Shewchuk
    ///
    /// The boundary marker associated with each segment in the output is chosen as follows:
    ///
    /// * If an output edge is part or all of a PSLG segment with a nonzero boundary marker, then the edge is assigned the same marker as the segment.
    /// * Otherwise, if the edge occurs on a boundary of the triangulation (including boundaries of holes), then the edge is assigned the marker one (1).
    /// * Otherwise, the edge is assigned the marker zero (0).
    pub fn out_segment_marker(&self, index: usize) -> i32 {
        unsafe { tri_out_segment_marker(self.ext_trigen, to_i32(index)) }
    }

    /// Returns the ID of a point on the triangle (aka cell)
    ///
    /// ```text
    ///     NODES
    ///       2
    ///      / \     The middle nodes are
    ///     /   \    only generated if the
    ///    5     4   quadratic flag is true
    ///   /       \
    ///  /         \
    /// 0-----3-----1
    /// ```
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the triangle and goes from 0 to `out_ncell`
    /// * `m` -- is the local index of the node and goes from 0 to `out_cell_npoint`
    ///
    /// # Warning
    ///
    /// This function will return 0 if `index` or `m` is out of range.
    pub fn out_cell_point(&self, index: usize, m: usize) -> usize {
        unsafe {
            let corner = TRITET_TO_TRIANGLE[m];
            tri_out_cell_point(self.ext_trigen, to_i32(index), to_i32(corner)) as usize
        }
    }

    /// Returns the marker of a triangle (aka cell)
    ///
    /// # Warning
    ///
    /// This function will return 0 if the `index` is out of range.
    pub fn out_cell_marker(&self, index: usize) -> i32 {
        unsafe { tri_out_cell_marker(self.ext_trigen, to_i32(index)) }
    }

    /// Returns the number of points of the Voronoi tessellation
    pub fn out_voronoi_npoint(&self) -> usize {
        unsafe { tri_out_voronoi_npoint(self.ext_trigen) as usize }
    }

    /// Returns the x-y coordinates of a point on the Voronoi tessellation
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the point and goes from 0 to `out_voronoi_npoint`
    /// * `dim` -- is the space dimension index: 0 or 1
    ///
    /// # Warning
    ///
    /// This function will return 0.0 if `index` or `dim` is out of range.
    pub fn out_voronoi_point(&self, index: usize, dim: usize) -> f64 {
        unsafe { tri_out_voronoi_point(self.ext_trigen, to_i32(index), to_i32(dim)) }
    }

    /// Returns the number of edges on the Voronoi tessellation
    pub fn out_voronoi_nedge(&self) -> usize {
        unsafe { tri_out_voronoi_nedge(self.ext_trigen) as usize }
    }

    /// Returns the index of the first endpoint on a Voronoi edge
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the edge and goes from 0 to `out_voronoi_nedge`
    ///
    /// # Warning
    ///
    /// This function will return 0 if `index` is out of range.
    pub fn out_voronoi_edge_point_a(&self, index: usize) -> usize {
        unsafe { tri_out_voronoi_edge_point(self.ext_trigen, to_i32(index), 0) as usize }
    }

    /// Returns the index of the second endpoint on a Voronoi edge or the direction of the Voronoi edge
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the edge and goes from 0 to `out_voronoi_nedge`
    ///
    /// # Warning
    ///
    /// This function will return Index(0) if `index` is out of range.
    pub fn out_voronoi_edge_point_b(&self, index: usize) -> VoronoiEdgePoint {
        unsafe {
            let index_i32 = to_i32(index);
            let id = tri_out_voronoi_edge_point(self.ext_trigen, index_i32, 1);
            if id == -1 {
                let x = tri_out_voronoi_edge_point_b_direction(self.ext_trigen, index_i32, 0);
                let y = tri_out_voronoi_edge_point_b_direction(self.ext_trigen, index_i32, 1);
                VoronoiEdgePoint::Direction(x, y)
            } else {
                VoronoiEdgePoint::Index(id as usize)
            }
        }
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
