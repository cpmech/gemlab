use crate::constants::{handle_status, TRITET_TO_TETGEN};
use crate::conversion::to_i32;
use crate::StrError;
use crate::{InputDataTetMesh, TETGEN_IS_AVAILABLE};

#[repr(C)]
pub(crate) struct ExtTetgen {
    data: [u8; 0],
    marker: core::marker::PhantomData<(*mut u8, core::marker::PhantomPinned)>,
}

extern "C" {
    fn tet_new_tetgen(npoint: i32, nfacet: i32, facet_npoint: *const i32, nregion: i32, nhole: i32) -> *mut ExtTetgen;
    fn tet_drop_tetgen(tetgen: *mut ExtTetgen);
    fn tet_set_point(tetgen: *mut ExtTetgen, index: i32, marker: i32, x: f64, y: f64, z: f64) -> i32;
    fn tet_set_facet_point(tetgen: *mut ExtTetgen, index: i32, m: i32, p: i32) -> i32;
    fn tet_set_facet_marker(tetgen: *mut ExtTetgen, index: i32, marker: i32) -> i32;
    fn tet_set_region(tetgen: *mut ExtTetgen, index: i32, marker: i32, x: f64, y: f64, z: f64, max_volume: f64) -> i32;
    fn tet_set_hole(tetgen: *mut ExtTetgen, index: i32, x: f64, y: f64, z: f64) -> i32;
    fn tet_run_delaunay(tetgen: *mut ExtTetgen, verbose: i32) -> i32;
    fn tet_run_tetrahedralize(
        tetgen: *mut ExtTetgen,
        verbose: i32,
        o2: i32,
        global_max_volume: f64,
        global_min_angle: f64,
    ) -> i32;
    fn tet_out_npoint(tetgen: *mut ExtTetgen) -> i32;
    fn tet_out_ncell(tetgen: *mut ExtTetgen) -> i32;
    fn tet_out_cell_npoint(tetgen: *mut ExtTetgen) -> i32;
    fn tet_out_point(tetgen: *mut ExtTetgen, index: i32, dim: i32) -> f64;
    fn tet_out_point_marker(tetgen: *mut ExtTetgen, index: i32) -> i32;
    fn tet_out_cell_point(tetgen: *mut ExtTetgen, index: i32, corner: i32) -> i32;
    fn tet_out_cell_marker(tetgen: *mut ExtTetgen, index: i32) -> i32;
    fn tet_out_n_marked_face(tetgen: *mut ExtTetgen) -> i32;
    fn tet_out_marked_face(
        tetgen: *mut ExtTetgen,
        index: i32,
        points_len_6: *mut i32,
        marker: *mut i32,
        cell: *mut i32,
    );
}

/// Implements high-level functions to call Si's Tetgen Cpp-Code
///
/// **Note:** All indices are zero-based.
///
/// # Warning
///
/// **Not thread-safe:** the underlying TetGen C++ library keeps process-wide (static) state
/// for its robust geometric predicates, which is (re)initialized on every call to
/// [Tetgen::generate_delaunay] and [Tetgen::generate_mesh]. Calling those methods concurrently
/// from multiple threads may produce incorrect results or crash. Serialize calls with a
/// process-wide mutex (or run the generators in separate processes).
///
/// # Examples
///
/// ## Delaunay triangulation
///
/// ```
/// use tritet::{StrError, Tetgen};
///
/// const SAVE_FIGURE: bool = false;
///
/// fn main() -> Result<(), StrError> {
///     // allocate data for 4 points
///     let mut tetgen = Tetgen::new(5, None, None, None)?;
///
///     // set points
///     tetgen
///         .set_point(0, 0, 0.0, 1.0, 0.0)?
///         .set_point(1, 0, 0.0, 0.0, 0.0)?
///         .set_point(2, 0, 1.0, 1.0, 0.0)?
///         .set_point(3, 0, 0.0, 1.0, 1.0)?
///         .set_point(4, 0, 1.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0)?;
///
///     // generate Delaunay triangulation
///     tetgen.generate_delaunay(false)?;
///
///     // draw edges of tetrahedra
///     if SAVE_FIGURE{
///         let mut plot = Plot::new();
///         tetgen.draw_wireframe(&mut plot, true, true, true, false, None, None, None);
///         plot.set_equal_axes(true)
///            .set_figure_size_points(600.0, 600.0)
///            .save("/tmp/tritet/doc_tetgen_delaunay_1.svg")?;
///     }
///
///     assert_eq!(tetgen.out_ncell(), 3);
///     assert_eq!(tetgen.out_npoint(), 5);
///     Ok(())
/// }
/// ```
///
/// ![doc_tetgen_delaunay_1.svg](https://raw.githubusercontent.com/cpmech/tritet/main/data/figures/doc_tetgen_delaunay_1.svg)
///
/// ## Mesh generation
///
/// ```
/// use tritet::{StrError, Tetgen};
///
/// const SAVE_FIGURE: bool = false;
///
/// fn main() -> Result<(), StrError> {
///     // allocate data for 4 points
///     let mut tetgen = Tetgen::new(4, Some(vec![3, 3, 3, 3]), Some(1), None)?;
///
///     // set points
///     tetgen
///         .set_point(0, 0, 0.0, 1.0, 0.0)?
///         .set_point(1, 0, 0.0, 0.0, 0.0)?
///         .set_point(2, 0, 1.0, 1.0, 0.0)?
///         .set_point(3, 0, 0.0, 1.0, 1.0)?;
///
///     // set facets
///     tetgen
///         .set_facet_point(0, 0, 0)?
///         .set_facet_point(0, 1, 2)?
///         .set_facet_point(0, 2, 1)?;
///     tetgen
///         .set_facet_point(1, 0, 0)?
///         .set_facet_point(1, 1, 1)?
///         .set_facet_point(1, 2, 3)?;
///     tetgen
///         .set_facet_point(2, 0, 0)?
///         .set_facet_point(2, 1, 3)?
///         .set_facet_point(2, 2, 2)?;
///     tetgen
///         .set_facet_point(3, 0, 1)?
///         .set_facet_point(3, 1, 2)?
///         .set_facet_point(3, 2, 3)?;
///
///     // set region
///     tetgen.set_region(0, 1, 0.1, 0.9, 0.1, None)?;
///
///     // generate mesh
///     let global_max_volume = Some(0.5);
///     tetgen.generate_mesh(false, false, global_max_volume, None)?;
///
///     // draw edges of tetrahedra
///     if SAVE_FIGURE{
///         let mut plot = Plot::new();
///         tetgen.draw_wireframe(&mut plot, true, true, true, true, None, None, None);
///         plot.set_equal_axes(true)
///             .set_figure_size_points(600.0, 600.0)
///             .save("/tmp/tritet/doc_tetgen_mesh_1.svg")?;
///     }
///
///     assert_eq!(tetgen.out_ncell(), 7);
///     assert_eq!(tetgen.out_npoint(), 10);
///     Ok(())
/// }
/// ```
///
/// The above example can also be implemented using [InputDataTetMesh] as follows:
///
/// ```
/// use tritet::{InputDataTetMesh, StrError, Tetgen};
///
/// const SAVE_FIGURE: bool = false;
///
/// fn main() -> Result<(), StrError> {
///     // set input data
///     let input_data = InputDataTetMesh {
///         points: vec![
///             (0, 0.0, 1.0, 0.0), // marker, x, y, z
///             (0, 0.0, 0.0, 0.0),
///             (0, 1.0, 1.0, 0.0),
///             (0, 0.0, 1.0, 1.0),
///         ],
///         facets: vec![
///             (0, vec![0, 2, 1]), // marker, point indices
///             (0, vec![0, 1, 3]),
///             (0, vec![0, 3, 2]),
///             (0, vec![1, 2, 3]),
///         ],
///         holes: vec![],                           // no holes
///         regions: vec![(1, 0.1, 0.9, 0.1, None)], // region marker, x, y, z, max volume
///     };
///
///     // allocate generator from input data
///     let tetgen = Tetgen::from_input_data(&input_data)?;
///
///     // generate mesh
///     let global_max_volume = Some(0.5);
///     tetgen.generate_mesh(false, false, global_max_volume, None)?;
///
///     // draw edges of tetrahedra
///     if SAVE_FIGURE {
///         let mut plot = Plot::new();
///         tetgen.draw_wireframe(&mut plot, true, true, true, true, None, None, None);
///         plot.set_equal_axes(true)
///             .set_figure_size_points(600.0, 600.0)
///             .save("/tmp/tritet/doc_tetgen_mesh_1.svg")?;
///     }
///
///     assert_eq!(tetgen.out_ncell(), 7);
///     assert_eq!(tetgen.out_npoint(), 10);
///     Ok(())
/// }
/// ```
///
/// ![doc_tetgen_mesh_1.svg](https://raw.githubusercontent.com/cpmech/tritet/main/data/figures/doc_tetgen_mesh_1.svg)
///
/// # Feature
///
/// The methods of this struct require the `with_tetgen` feature to be enabled.
pub struct Tetgen {
    ext_tetgen: *mut ExtTetgen,       // data allocate by the c-code
    npoint: usize,                    // number of points
    facet_npoint: Option<Vec<usize>>, // number of points on each facet
    total_facet_npoint: usize,        // total number of facet points
    facet_point_set_count: usize,     // counts the number of facet point already set
    nregion: Option<usize>,           // number of regions
    nhole: Option<usize>,             // number of holes
    all_points_set: bool,             // indicates that all points have been set
    all_facets_set: bool,             // indicates that all facets have been set
    all_regions_set: bool,            // indicates that all regions have been set
    all_holes_set: bool,              // indicates that all holes have been set
}

impl Drop for Tetgen {
    /// Tells the c-code to release memory
    fn drop(&mut self) {
        if !TETGEN_IS_AVAILABLE {
            return;
        }
        unsafe {
            tet_drop_tetgen(self.ext_tetgen);
        }
    }
}

impl Tetgen {
    /// Allocates a new instance from input data
    ///
    /// # Input
    ///
    /// * `data` -- the [InputDataTetMesh] containing points, facets, holes, and regions
    pub fn from_input_data(data: &InputDataTetMesh) -> Result<Self, StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        let npoint = data.points.len();
        let nregion = data.regions.len();
        let nhole = data.holes.len();
        let facet_npoint: Vec<usize> = data.facets.iter().map(|f| f.1.len()).collect();
        let mut tetgen = Tetgen::new(npoint, Some(facet_npoint), Some(nregion), Some(nhole))?;
        for (i, p) in data.points.iter().enumerate() {
            tetgen.set_point(i, p.0, p.1, p.2, p.3)?;
        }
        for (i, f) in data.facets.iter().enumerate() {
            for (m, point_index) in f.1.iter().enumerate() {
                tetgen.set_facet_point(i, m, *point_index)?;
            }
            tetgen.set_facet_marker(i, f.0)?;
        }
        for (i, r) in data.regions.iter().enumerate() {
            tetgen.set_region(i, r.0, r.1, r.2, r.3, r.4)?;
        }
        for (i, h) in data.holes.iter().enumerate() {
            tetgen.set_hole(i, h.0, h.1, h.2)?;
        }
        Ok(tetgen)
    }

    /// Allocates a new instance
    ///
    /// # Input
    ///
    /// * `npoint` -- is the number of points in the input PLC
    /// * `facet_npoint` -- (only for [Tetgen::generate_mesh]) is a list containing the number of points
    ///   on each facet. For example, `Some(vec![3, 3, 3, 3])` for four triangular facets.
    /// * `nregion` -- (only for [Tetgen::generate_mesh]) is the number of regions in the input PLC
    /// * `nhole` -- (only for [Tetgen::generate_mesh]) is the number of holes in the input PLC
    pub fn new(
        npoint: usize,
        facet_npoint: Option<Vec<usize>>,
        nregion: Option<usize>,
        nhole: Option<usize>,
    ) -> Result<Self, StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        if npoint < 4 {
            return Err("npoint must be ≥ 4");
        }
        let npoint_i32: i32 = to_i32(npoint);
        let mut nfacet_i32: i32 = 0;
        let mut total_facet_npoint = 0;
        let mut facet_npoint_i32: Vec<i32> = Vec::new();
        if let Some(facets) = &facet_npoint {
            nfacet_i32 = to_i32(facets.len());
            if nfacet_i32 < 4 {
                return Err("nfacet must be ≥ 4");
            }
            for npoint in facets {
                if *npoint < 3 {
                    return Err("facet npoint must be ≥ 3");
                }
                total_facet_npoint += npoint;
                facet_npoint_i32.push(to_i32(*npoint));
            }
        }
        let nregion_i32: i32 = match nregion {
            Some(v) => to_i32(v),
            None => 0,
        };
        let nhole_i32: i32 = match nhole {
            Some(v) => to_i32(v),
            None => 0,
        };
        unsafe {
            let ext_tetgen = tet_new_tetgen(
                npoint_i32,
                nfacet_i32,
                facet_npoint_i32.as_ptr(),
                nregion_i32,
                nhole_i32,
            );
            if ext_tetgen.is_null() {
                return Err("INTERNAL ERROR: cannot allocate ExtTetgen");
            }
            Ok(Tetgen {
                ext_tetgen,
                npoint,
                facet_npoint,
                total_facet_npoint,
                facet_point_set_count: 0,
                nregion,
                nhole,
                all_points_set: false,
                all_facets_set: false,
                all_regions_set: false,
                all_holes_set: false,
            })
        }
    }

    /// Sets the point coordinates
    ///
    /// **Note:** TetGen automatically assigns the marker 1 for points on the boundary.
    /// Thus, we cannot use marker = 1.
    pub fn set_point(&mut self, index: usize, marker: i32, x: f64, y: f64, z: f64) -> Result<&mut Self, StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        unsafe {
            let status = tet_set_point(self.ext_tetgen, to_i32(index), marker, x, y, z);
            handle_status(status)?;
        }
        self.all_points_set = index == self.npoint - 1;
        Ok(self)
    }

    /// Sets the facet's point IDs
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the facet and goes from 0 to `nfacet` (passed down to `new`)
    /// * `m` -- is the local index of the point on the facet and goes from 0 to `facet_npoint`
    /// * `p` -- is the ID (index) of the point on the facet
    pub fn set_facet_point(&mut self, index: usize, m: usize, p: usize) -> Result<&mut Self, StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        match &self.facet_npoint {
            Some(n) => n,
            None => return Err("cannot set facet point because facet_npoint is None"),
        };
        unsafe {
            let status = tet_set_facet_point(self.ext_tetgen, to_i32(index), to_i32(m), to_i32(p));
            handle_status(status)?;
        }
        if index == 0 && m == 0 {
            self.facet_point_set_count = 0;
        }
        self.facet_point_set_count += 1;
        if self.facet_point_set_count == self.total_facet_npoint {
            self.all_facets_set = true;
        }
        Ok(self)
    }

    /// Sets the facet's marker (OPTIONAL)
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the facet and goes from 0 to `nfacet` (passed down to `new`)
    /// * `marker` -- is the marker
    pub fn set_facet_marker(&mut self, index: usize, marker: i32) -> Result<&mut Self, StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        match &self.facet_npoint {
            Some(n) => n,
            None => return Err("cannot set facet marker because facet_npoint is None"),
        };
        unsafe {
            let status = tet_set_facet_marker(self.ext_tetgen, to_i32(index), marker);
            handle_status(status)?;
        }
        Ok(self)
    }

    /// Marks a region within the Piecewise Linear Complexes (PLCs)
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the region and goes from 0 to `nregion` (passed down to `new`)
    /// * `marker` -- is the marker to identify a group of tetrahedra belonging to this region
    /// * `x` -- is the x-coordinate of the region
    /// * `y` -- is the y-coordinate of the region
    /// * `z` -- is the z-coordinate of the region
    /// * `max_volume` -- is the maximum volume constraint for the tetrahedra belonging to this region
    pub fn set_region(
        &mut self,
        index: usize,
        marker: i32,
        x: f64,
        y: f64,
        z: f64,
        max_volume: Option<f64>,
    ) -> Result<&mut Self, StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        let nregion = match self.nregion {
            Some(n) => n,
            None => return Err("cannot set region because the number of regions is None"),
        };
        let volume_constraint = max_volume.unwrap_or(-1.0);
        unsafe {
            let status = tet_set_region(self.ext_tetgen, to_i32(index), marker, x, y, z, volume_constraint);
            handle_status(status)?;
        }
        self.all_regions_set = index == nregion - 1;
        Ok(self)
    }

    /// Marks a hole within the Piecewise Linear Complexes (PLCs)
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the hole and goes from 0 to `nhole` (passed down to `new`)
    /// * `x` -- is the x-coordinate of the hole
    /// * `y` -- is the y-coordinate of the hole
    /// * `z` -- is the z-coordinate of the hole
    pub fn set_hole(&mut self, index: usize, x: f64, y: f64, z: f64) -> Result<&mut Self, StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        let nhole = match self.nhole {
            Some(n) => n,
            None => return Err("cannot set hole because the number of holes is None"),
        };
        unsafe {
            let status = tet_set_hole(self.ext_tetgen, to_i32(index), x, y, z);
            handle_status(status)?;
        }
        self.all_holes_set = index == nhole - 1;
        Ok(self)
    }

    /// Generates a Delaunay triangulation
    ///
    /// # Warning
    ///
    /// **Not thread-safe:** see the note in [Tetgen]. Serialize calls with a process-wide mutex.
    ///
    /// # Input
    ///
    /// * `verbose` -- Prints Tetgen's messages to the console
    pub fn generate_delaunay(&self, verbose: bool) -> Result<(), StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        if !self.all_points_set {
            return Err("cannot generate Delaunay tetrahedralization because not all points are set");
        }
        unsafe {
            let status = tet_run_delaunay(self.ext_tetgen, if verbose { 1 } else { 0 });
            handle_status(status)?;
        }
        Ok(())
    }

    /// Generates a conforming constrained Delaunay triangulation with some quality constraints
    ///
    /// # Warning
    ///
    /// **Not thread-safe:** see the note in [Tetgen]. Serialize calls with a process-wide mutex.
    ///
    /// # Input
    ///
    /// * `verbose` -- Prints Tetgen's messages to the console
    /// * `o2` -- Generates the middle nodes; e.g., nnode = 10
    /// * `global_max_volume` -- The maximum volume constraint for all generated tetrahedra
    /// * `global_min_angle` -- The minimum dihedral angle constraint in degrees. If `None`, no quality
    ///   constraint is enforced.
    ///
    /// **Note:** TetGen automatically assigns the marker 1 for points on the boundary.
    pub fn generate_mesh(
        &self,
        verbose: bool,
        o2: bool,
        global_max_volume: Option<f64>,
        global_min_angle: Option<f64>,
    ) -> Result<(), StrError> {
        if !TETGEN_IS_AVAILABLE {
            return Err("Tetgen is not available; enable it via '--features with_tetgen'");
        }
        if !self.all_points_set {
            return Err("cannot generate mesh of tetrahedra because not all points are set");
        }
        if !self.all_facets_set {
            return Err("cannot generate mesh of tetrahedra because not all facets are set");
        }
        let max_volume = global_max_volume.unwrap_or(0.0);
        let min_angle = global_min_angle.unwrap_or(0.0);
        unsafe {
            let status = tet_run_tetrahedralize(
                self.ext_tetgen,
                if verbose { 1 } else { 0 },
                if o2 { 1 } else { 0 },
                max_volume,
                min_angle,
            );
            handle_status(status)?;
        }
        Ok(())
    }

    /// Returns the number of (output) points of the Delaunay triangulation (constrained or not)
    pub fn out_npoint(&self) -> usize {
        if !TETGEN_IS_AVAILABLE {
            return 0;
        }
        unsafe { tet_out_npoint(self.ext_tetgen) as usize }
    }

    /// Returns the number of (output) tetrahedra (aka cell) on the Delaunay triangulation (constrained or not)
    pub fn out_ncell(&self) -> usize {
        if !TETGEN_IS_AVAILABLE {
            return 0;
        }
        unsafe { tet_out_ncell(self.ext_tetgen) as usize }
    }

    /// Returns the number of points on a (output) tetrahedron (e.g., 4 or 10)
    pub fn out_cell_npoint(&self) -> usize {
        if !TETGEN_IS_AVAILABLE {
            return 0;
        }
        unsafe { tet_out_cell_npoint(self.ext_tetgen) as usize }
    }

    /// Returns the x-y-z coordinates of an output point
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the point and goes from `0` to `out_npoint`
    /// * `dim` -- is the space dimension index: 0, 1, or 2
    ///
    /// # Warning
    ///
    /// This function will return 0.0 if `index` or `dim` is out of range.
    pub fn out_point(&self, index: usize, dim: usize) -> f64 {
        if !TETGEN_IS_AVAILABLE {
            return 0.0;
        }
        unsafe { tet_out_point(self.ext_tetgen, to_i32(index), to_i32(dim)) }
    }

    /// Returns the marker of an output point
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the point and goes from `0` to `out_npoint`
    ///
    /// # Warning
    ///
    /// This function will return zero values if either `index` is out of range.
    pub fn out_point_marker(&self, index: usize) -> i32 {
        if !TETGEN_IS_AVAILABLE {
            return 0;
        }
        unsafe { tet_out_point_marker(self.ext_tetgen, to_i32(index)) }
    }

    /// Returns the ID of a point defining an output cell (aka tetrahedron)
    ///
    /// ```text
    ///       This library (tritet)
    ///               NODES
    ///             |
    ///             3
    ///            /|`.
    ///            ||  `,
    ///           / |    ',
    ///           | |      \
    ///          /  |       `.
    ///          |  |         `,
    ///         /   7            9
    ///         |   |             \
    ///        /    |              `.
    ///        |    |                ',
    ///       8     |                  \
    ///       |     0 ,,_               `.
    ///      |     /     ``'-., 6         `.
    ///      |    /               `''-.,,_  ',
    ///     |    /                        ``'2 ,,
    ///     |   '                       ,.-``
    ///    |   4                   _,-'`
    ///    ' /                 ,.'`
    ///   | /             _ 5 `
    ///   '/          ,-'`
    ///  |/      ,.-``
    ///  /  _,-``
    /// 1 '`
    /// ```
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the tetrahedron and goes from `0` to `out_ncell`
    /// * `m` -- is the local index of the node and goes from `0` to `out_cell_npoint`
    ///
    /// # Warning
    ///
    /// This function will return 0 if `index` or `m` is out of range.
    pub fn out_cell_point(&self, index: usize, m: usize) -> usize {
        if !TETGEN_IS_AVAILABLE {
            return 0;
        }
        unsafe {
            let corner = TRITET_TO_TETGEN[m];
            tet_out_cell_point(self.ext_tetgen, to_i32(index), to_i32(corner)) as usize
        }
    }

    /// Returns the marker of an output cell (aka tetrahedron)
    ///
    /// # Input
    ///
    /// * `index` -- is the index of the tetrahedron and goes from `0` to `out_ncell`
    ///
    /// # Warning
    ///
    /// This function will return 0 if `index` is out of range.
    pub fn out_cell_marker(&self, index: usize) -> i32 {
        if !TETGEN_IS_AVAILABLE {
            return 0;
        }
        unsafe { tet_out_cell_marker(self.ext_tetgen, to_i32(index)) }
    }

    /// Returns the number of marked faces
    pub fn out_n_marked_face(&self) -> usize {
        if !TETGEN_IS_AVAILABLE {
            return 0;
        }
        unsafe { tet_out_n_marked_face(self.ext_tetgen) as usize }
    }

    /// Returns a marked face
    ///
    /// # Input
    ///
    /// * `index` -- is index of a marked face and goes from `0` to `out_n_marked_face`
    ///
    /// # Output
    ///
    /// Returns:
    ///
    /// * `points` -- (len = 6) the global IDs of the points on the face; 3 or 6 (if o2)
    ///   **Note:** The points are ordered as in the figure below; but the face normals
    ///   are **not** inward or outward, i.e., the face normals are random.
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
    /// Also returns `(marker, cell)`, where:
    ///
    /// * `marker` -- is the marker associated with the face
    /// * `cell` -- is the global ID of the cell touching this face
    ///
    /// # Warning
    ///
    /// This function will return zero values if `index` is out of range.
    ///
    /// # Examples
    ///
    /// The following code snippet illustrates how to collect all marked faces.
    /// Each face is identified by a key with 3 sorted indices (global point ids).
    ///
    /// ```text
    /// struct Face {
    ///     key: [i32; 3],
    ///     points: [i32; 6],
    ///     marker: i32,
    /// }
    ///
    /// let mut marked_faces: Vec<_> = (0..12)
    ///     .map(|i| {
    ///         let mut face = Face {
    ///             key: [0; 3],
    ///             points: [0; 6],
    ///             marker: 0,
    ///         };
    ///         (face.marker, _) = tetgen.out_marked_face(i, &mut face.points);
    ///         face.key[0] = face.points[0];
    ///         face.key[1] = face.points[1];
    ///         face.key[2] = face.points[2];
    ///         face.key.sort();
    ///         face
    ///     })
    ///     .collect();
    ///
    /// marked_faces.sort_by(|a, b| a.key.partial_cmp(&b.key).unwrap());
    /// ```
    pub fn out_marked_face(&self, index: usize, points: &mut [i32; 6]) -> (i32, usize) {
        if !TETGEN_IS_AVAILABLE {
            return (0, 0);
        }
        let mut marker: i32 = 0;
        let mut cell: i32 = 0;
        unsafe {
            tet_out_marked_face(
                self.ext_tetgen,
                to_i32(index),
                points.as_mut_ptr(),
                &mut marker,
                &mut cell,
            );
        }
        (marker, cell as usize)
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
