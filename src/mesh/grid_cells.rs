use super::Mesh;
use super::draw::canvas2d::{draw_cell_outline, draw_lattice, edge_path, parse_color};
use super::draw::{Camera3D, Canvas, Layout, Stroke};
use crate::StrError;
use crate::geometry::{tetrahedron_coords, triangle_coords};
use crate::shapes::GeoKind;
use crate::util::calc_container_key;
use figsvg::Anchor;
use russell_stat::Histogram;
use russell_tensor::Tensor1;
use std::collections::{HashMap, HashSet};
use std::fmt::{self, Write};

/// Default tolerance for all directions
pub const GRID_CELLS_TOLERANCE: f64 = 1e-4;

/// Default border tolerance to handle imprecision near the borders
pub const GRID_CELLS_BORDER_TOL: f64 = 1e-2;

/// Defines a bounding-box ratio in to mark cells as "large" compared others
///
/// Example: If a cell has a max(bounding_box_length) / largest >= 0.75,
///          Then this cell is put into the large_cells list
///
/// This constant enables the strategy of putting some cells in a selected list of large cells.
/// The other constant [GRID_CELLS_LARGE_PCT] also influences the algorithm by enabling or disabling this strategy.
///
/// The value must be from zero to one.
pub const GRID_CELLS_LARGE_CUTOFF: f64 = 0.75;

/// Controls the count percentage of large cells allowed.
///
/// Example: If 20% of cells are too large, then we put them in a separated list of large cells;
///          otherwise, the mesh is homogeneous enough so put all cells in the containers.
///
/// If the actual ratio is greater than this constant (i.e., many cells are large such as
/// in a homogeneous mesh), the "strategy" of selecting large cells is abandoned.
/// The other constant [GRID_CELLS_LARGE_CUTOFF] also influences the algorithm.
///
/// The value must be from zero to one.
pub const GRID_CELLS_LARGE_PCT: f64 = 0.2;

/// Default tolerance on the boundary function to accept points on (or very near) the boundary of a cell
///
/// A point `x` is inside a cell if `f(ξ(x)) ≥ -tol`, where `f` is the boundary function (see
/// [GeoKind::boundary_function]) and `ξ(x)` are the reference coordinates of `x`.
pub const GRID_CELLS_BOUNDARY_TOL: f64 = 1e-10;

/// Ratio of the largest bounding-box length used to expand the bounding box of higher-order cells
///
/// The edges and faces of higher-order cells (e.g., Qua8 or Hex20) may be curved and bulge out of
/// the bounding box of the cell nodes. Thus, the bounding box is expanded by this ratio of its
/// largest length (the "halo"). The value 0.1 follows Durand, Farias, and Pedroso (2015).
pub const GRID_CELLS_HALO_RATIO: f64 = 0.1;

/// Maximum number of iterations of the inverse isoparametric mapping
const INVERSE_MAP_NIT_MAX: usize = 30;

/// Factor multiplying the machine epsilon and the length scale to give the tolerance of the inverse mapping
const INVERSE_MAP_TOL_FACTOR: f64 = 1e3;

/// Specifies the key of containers (or bins in the grid)
type ContainerKey = usize;

/// Specifies the identification number of cells (must be sequential from 0 to ncell - 1)
type CellId = usize;

/// Defines the container type
type Container = HashSet<CellId>;

/// Defines the containers type: Key to Container
type Containers = HashMap<ContainerKey, Container>;

/// Defines the bounding box of a cell
const N_MIN_MAX: usize = 2; // 2 means {min,max}
const I_MIN: usize = 0;
const I_MAX: usize = 1;
type BboxMinMax = Vec<Vec<f64>>; // [ndim][N_MIN_MAX]

/// Implements a grid for fast searching cells where a point falls in
///
/// All 2D and 3D cell kinds are supported, including the higher-order shapes with curved edges
/// or faces. Only cells with `geo_ndim = space_ndim` are inserted into the grid; other cells such
/// as lines (rods, cables) or shells in 3D are ignored. Thus, a point is never located in a line
/// cell, even if the mesh already contains line cells embedded into the continuum cells.
///
/// The fast barycentric formulas are employed for Tri3 and Tet4. For the other kinds, the
/// reference coordinates `ξ(x)` are computed by the inverse isoparametric mapping
/// ([crate::shapes::Scratchpad::approximate_ksi]) and the point is located with the boundary
/// function ([GeoKind::boundary_function]). The bounding box of higher-order cells is expanded
/// by a halo (see [GRID_CELLS_HALO_RATIO]) to account for curved edges or faces.
///
/// # References
///
/// * Durand, R., Farias, M. M., and Pedroso, D. M. (2015) Computing intersections between
///   non-compatible curves and finite elements, Computational Mechanics, 56(3):463–475,
///   <https://doi.org/10.1007/s00466-015-1181-y>
/// * Durand, R., Farias, M. M., Pedroso, D. M., and Meschke, G. (2021) Reinforcing bars modeling
///   using a rod–solid interface element without the need for mesh compatibility, Finite Elements
///   in Analysis and Design, 197:103634, <https://doi.org/10.1016/j.finel.2021.103634>
pub struct GridCells<'a> {
    mesh: &'a Mesh,                  // the mesh
    ndiv: Vec<usize>,                // (ndim) number of divisions along each direction
    xmin: Vec<f64>,                  // (ndim) min values
    xmax: Vec<f64>,                  // (ndim) max values
    side_length: f64,                // side length of a container
    bounding_boxes: Vec<BboxMinMax>, // (ncell) bounding boxes of the cell nodes
    halos: Vec<f64>,                 // (ncell) expansion of the bounding boxes (zero for multilinear cells)
    active: Vec<bool>,               // (ncell) indicates the cells with geo_ndim = space_ndim
    containers: Containers,          // structure to hold all items
    large_cells: Container,          // holds the CellId of large cells
    tolerance: f64,                  // tolerance to expand bounding boxes when checking points
    boundary_tol: f64,               // tolerance on the boundary function
}

impl<'a> GridCells<'a> {
    /// Allocates a new instance
    ///
    /// # Input
    ///
    /// * `tolerance` -- is a tolerance to expand the bounding box of triangles and compare points; e.g. 1e-4
    ///     - If None, [GRID_CELLS_TOLERANCE] is used
    /// * `border_tol` -- is a tolerance used to expand the border a little bit and then
    ///   accommodate eventual imprecision near the borders; e.g. 1e-2
    ///     - If None, [GRID_CELLS_BORDER_TOL] is used
    /// * `large_cutoff` -- is the ratio to define large cells compared to the largest bounding box length; e.g. 0.75
    ///     - If None, [GRID_CELLS_LARGE_CUTOFF] is used
    /// * `large_pct` -- is the ratio (percentage) of allowed large cells; e.g. 0.2
    ///     - If None, [GRID_CELLS_LARGE_PCT] is used
    ///
    /// # Notes
    ///
    /// 1. Only cells with `geo_ndim = space_ndim` are inserted into the grid (e.g., Lin cells are ignored)
    /// 2. The mesh must have at least one cell with `geo_ndim = space_ndim`
    /// 3. The tolerance on the boundary function is [GRID_CELLS_BOUNDARY_TOL]; see [GridCells::set_boundary_tol]
    pub fn new(
        mesh: &'a Mesh,
        tolerance: Option<f64>,
        border_tol: Option<f64>,
        large_cutoff: Option<f64>,
        large_pct: Option<f64>,
    ) -> Result<Self, StrError> {
        // constants
        let ndim = mesh.ndim;
        let ncell = mesh.cells.len();

        // tolerance
        let tolerance = match tolerance {
            Some(v) => v,
            None => GRID_CELLS_TOLERANCE,
        };
        if tolerance <= 0.0 {
            return Err("tolerance must be > 0.0");
        }

        // border tolerance
        let border_tol = match border_tol {
            Some(v) => v,
            None => GRID_CELLS_BORDER_TOL,
        };
        if border_tol < 0.0 {
            return Err("border_tol must be ≥ 0.0");
        }

        // large cells cutoff
        let large_cells_cutoff = match large_cutoff {
            Some(v) => v,
            None => GRID_CELLS_LARGE_CUTOFF,
        };
        if large_cells_cutoff < 0.0 || large_cells_cutoff > 1.0 {
            return Err("large_cutoff must be in [0.0, 1.0]");
        }

        // large cells pct
        let large_cells_pct = match large_pct {
            Some(v) => v,
            None => GRID_CELLS_LARGE_PCT,
        };
        if large_cells_pct < 0.0 || large_cells_pct > 1.0 {
            return Err("large_pct must be in [0.0, 1.0]");
        }

        // find limits, bounding boxes, and largest bounding box
        let mut x = vec![0.0; ndim];
        let mut xmin = vec![f64::MAX; ndim];
        let mut xmax = vec![f64::MIN; ndim];
        let mut x_min_max = vec![vec![0.0; N_MIN_MAX]; ndim];
        let mut bbox_largest = vec![f64::MIN; ndim];
        let mut bounding_boxes = Vec::with_capacity(ncell);
        let mut halos = vec![0.0; ncell];
        let mut active = vec![false; ncell];
        let mut nactive = 0;
        for cell in &mesh.cells {
            for m in 0..cell.points.len() {
                let point_id = cell.points[m];
                for i in 0..ndim {
                    x[i] = mesh.points[point_id].coords[i];
                    if m == 0 {
                        x_min_max[i][I_MIN] = x[i];
                        x_min_max[i][I_MAX] = x[i];
                    } else {
                        x_min_max[i][I_MIN] = f64::min(x_min_max[i][I_MIN], x[i]);
                        x_min_max[i][I_MAX] = f64::max(x_min_max[i][I_MAX], x[i]);
                    }
                }
            }
            if cell.kind.ndim() == ndim {
                // halo
                let halo = if cell.kind.is_multilinear() {
                    0.0
                } else {
                    let mut largest_length = 0.0;
                    for i in 0..ndim {
                        largest_length = f64::max(largest_length, x_min_max[i][I_MAX] - x_min_max[i][I_MIN]);
                    }
                    GRID_CELLS_HALO_RATIO * largest_length
                };
                // limits and largest bounding box
                for i in 0..ndim {
                    xmin[i] = f64::min(xmin[i], x_min_max[i][I_MIN] - halo);
                    xmax[i] = f64::max(xmax[i], x_min_max[i][I_MAX] + halo);
                    bbox_largest[i] = f64::max(bbox_largest[i], x_min_max[i][I_MAX] - x_min_max[i][I_MIN] + 2.0 * halo);
                }
                halos[cell.id] = halo;
                active[cell.id] = true;
                nactive += 1;
            }
            // add to bounding box maps
            bounding_boxes.push(x_min_max.clone());
        }
        if nactive == 0 {
            return Err("the mesh must have at least one cell with geo_ndim = space_ndim");
        }

        // compute the largest length of the largest bounding box
        let mut bbox_largest_length = bbox_largest[0];
        for i in 1..ndim {
            bbox_largest_length = f64::max(bbox_largest_length, bbox_largest[i]);
        }

        // handle large cells
        let mut bbox_large_length = f64::MIN; // largest length lower than the cutoff
        let mut large_cells = HashSet::new();
        for cell_id in 0..ncell {
            if !active[cell_id] {
                continue;
            }
            let x_min_max = &bounding_boxes[cell_id];
            let h2 = 2.0 * halos[cell_id];
            let mut largest_length = x_min_max[0][I_MAX] - x_min_max[0][I_MIN] + h2;
            for i in 1..ndim {
                largest_length = f64::max(largest_length, x_min_max[i][I_MAX] - x_min_max[i][I_MIN] + h2);
            }
            if largest_length >= large_cells_cutoff * bbox_largest_length {
                large_cells.insert(cell_id);
            } else {
                for i in 0..ndim {
                    bbox_large_length = f64::max(bbox_large_length, x_min_max[i][I_MAX] - x_min_max[i][I_MIN] + h2);
                }
            }
        }

        // the large-cells strategy degenerates when every cell is large
        if bbox_large_length == f64::MIN {
            bbox_large_length = bbox_largest_length; // no cell was classified small
        }

        // make the side_length equal to the largest bounding box dimension
        let pct = (large_cells.len() as f64) / (nactive as f64);
        let mut side_length = if pct <= large_cells_pct {
            bbox_large_length // use the largest length lower than the cutoff
        } else {
            large_cells.clear(); // abandon the large cells strategy
            bbox_largest_length // use the largest length among them all
        };

        // expand side_length by two times the tolerance (left and right)
        side_length += 2.0 * tolerance;

        // expand borders
        if border_tol > 0.0 {
            for i in 0..ndim {
                xmin[i] -= border_tol;
                xmax[i] += border_tol;
            }
        }

        // number of divisions
        let mut ndiv = vec![0; ndim];
        for i in 0..ndim {
            assert!(xmax[i] > xmin[i]);
            ndiv[i] = f64::ceil((xmax[i] - xmin[i]) / side_length) as usize;
        }

        // update xmax after deciding on the side_length and number of divisions
        for i in 0..ndim {
            xmax[i] = xmin[i] + side_length * (ndiv[i] as f64);
        }

        // insert (not large) cells into containers
        let mut containers = HashMap::new();
        for cell_id in 0..ncell {
            if !active[cell_id] || large_cells.contains(&cell_id) {
                continue; // skip inactive and large cells
            }
            let x_min_max = &bounding_boxes[cell_id];
            let halo = halos[cell_id];
            for r in 0..N_MIN_MAX {
                for s in 0..N_MIN_MAX {
                    for t in 0..(ndim - 1) {
                        let sign = |k: usize| if k == I_MIN { -1.0 } else { 1.0 };
                        x[0] = x_min_max[0][r] + sign(r) * halo;
                        x[1] = x_min_max[1][s] + sign(s) * halo;
                        if ndim == 3 {
                            x[2] = x_min_max[2][t] + sign(t) * halo;
                        }
                        let key = calc_container_key(ndim, side_length, &ndiv, &xmin, &x);
                        let container = containers.entry(key).or_insert(HashSet::new());
                        container.insert(cell_id);
                    }
                }
            }
        }

        // allocate grid
        Ok(GridCells {
            mesh,
            ndiv,
            xmin,
            xmax,
            side_length,
            bounding_boxes,
            halos,
            active,
            containers,
            large_cells,
            tolerance,
            boundary_tol: GRID_CELLS_BOUNDARY_TOL,
        })
    }

    /// Sets the tolerance on the boundary function to accept points on (or very near) the boundary of a cell
    ///
    /// A point `x` is inside a cell if `f(ξ(x)) ≥ -tol`, where `f` is the boundary function
    /// (see [GeoKind::boundary_function]). The default value is [GRID_CELLS_BOUNDARY_TOL].
    pub fn set_boundary_tol(&mut self, tol: f64) -> Result<&mut Self, StrError> {
        if tol < 0.0 {
            return Err("boundary_tol must be ≥ 0.0");
        }
        self.boundary_tol = tol;
        Ok(self)
    }

    /// Returns the tolerance on the boundary function
    pub fn boundary_tol(&self) -> f64 {
        self.boundary_tol
    }

    /// Returns the space dimension of the mesh
    pub fn ndim(&self) -> usize {
        self.mesh.ndim
    }

    /// Computes the boundary function value of a point with respect to a cell
    ///
    /// The boundary function `f(ξ(x))` is positive if `x` is inside the cell, zero if `x` is on
    /// the boundary of the cell, and negative if `x` is outside the cell (see [GeoKind::boundary_function]).
    ///
    /// # Input
    ///
    /// * `x` -- (ndim) the point coordinates
    /// * `cell_id` -- the cell
    ///
    /// # Output
    ///
    /// * `ksi_or_zeta` -- (len ≥ ndim + 1) If Tri3 or Tet4, returns zeta (ndim + 1); Otherwise returns ksi (ndim).
    ///   `ksi` are the natural coordinates and `zeta` are the triangle/tetrahedron coordinates
    /// * Returns `None` if the cell is not a continuum cell (`geo_ndim ≠ space_ndim`), a coordinate
    ///   of `x` is non-finite, the point is outside the bounding box (expanded by the halo and
    ///   tolerances) of the cell, or the inverse mapping fails to converge (a point far outside a
    ///   distorted cell)
    ///
    /// # Panics
    ///
    /// A panic will occur if the dimensions of `ksi_or_zeta` or `x` are incorrect or `cell_id` is out of bounds.
    pub fn boundary_value(&self, ksi_or_zeta: &mut [f64], x: &[f64], cell_id: CellId) -> Option<f64> {
        if !self.active[cell_id] {
            return None;
        }
        let ndim = self.mesh.ndim;
        for i in 0..ndim {
            if !x[i].is_finite() {
                return None; // a non-finite point cannot be located
            }
        }
        let x_min_max = &self.bounding_boxes[cell_id];
        let mut largest_length = 0.0;
        for i in 0..ndim {
            largest_length = f64::max(largest_length, x_min_max[i][I_MAX] - x_min_max[i][I_MIN]);
        }
        let margin = self.halos[cell_id] + self.tolerance + 2.0 * self.boundary_tol * largest_length;
        for i in 0..ndim {
            if x[i] < x_min_max[i][I_MIN] - margin || x[i] > x_min_max[i][I_MAX] + margin {
                return None; // outside the bounding box
            }
        }
        let cell = &self.mesh.cells[cell_id];
        match cell.kind {
            GeoKind::Tri3 => {
                let xa = &self.mesh.points[cell.points[0]].coords;
                let xb = &self.mesh.points[cell.points[1]].coords;
                let xc = &self.mesh.points[cell.points[2]].coords;
                triangle_coords(ksi_or_zeta, xa, xb, xc, x);
                Some(f64::min(f64::min(ksi_or_zeta[0], ksi_or_zeta[1]), ksi_or_zeta[2]))
            }
            GeoKind::Tet4 => {
                let xa = &self.mesh.points[cell.points[0]].coords;
                let xb = &self.mesh.points[cell.points[1]].coords;
                let xc = &self.mesh.points[cell.points[2]].coords;
                let xd = &self.mesh.points[cell.points[3]].coords;
                tetrahedron_coords(ksi_or_zeta, xa, xb, xc, xd, x);
                Some(f64::min(
                    f64::min(ksi_or_zeta[0], ksi_or_zeta[1]),
                    f64::min(ksi_or_zeta[2], ksi_or_zeta[3]),
                ))
            }
            _ => {
                let mut pad = self.mesh.get_pad(cell_id);
                let xx = if ndim == 2 {
                    Tensor1::from(&[x[0], x[1], 0.0])
                } else {
                    Tensor1::from(&[x[0], x[1], x[2]])
                };
                let mut scale = largest_length;
                for i in 0..ndim {
                    scale = f64::max(scale, f64::abs(x[i]));
                }
                let tol = INVERSE_MAP_TOL_FACTOR * f64::EPSILON * scale;
                match pad.approximate_ksi(&mut ksi_or_zeta[..ndim], &xx, INVERSE_MAP_NIT_MAX, tol) {
                    Ok(_) => Some(cell.kind.boundary_function(ksi_or_zeta)),
                    Err(_) => None,
                }
            }
        }
    }

    /// Checks whether a point is in a cell or not
    ///
    /// The point `x` is inside the cell if `f(ξ(x)) ≥ -boundary_tol`, where `f` is the boundary
    /// function (see [GridCells::boundary_value] and [GridCells::set_boundary_tol]).
    ///
    /// # Input
    ///
    /// * `x` -- (ndim) the point coordinates
    /// * `cell_id` -- the cell
    ///
    /// # Output
    ///
    /// * `ksi_or_zeta` -- (len ≥ ndim + 1) If Tri3 or Tet4, returns zeta (ndim + 1); Otherwise returns ksi (ndim).
    /// * Returns true if the point is inside the cell (or on its boundary)
    ///
    /// # Panics
    ///
    /// A panic will occur if the dimensions of `ksi_or_zeta` or `x` are incorrect or `cell_id` is out of bounds.
    pub fn in_cell(&self, ksi_or_zeta: &mut [f64], x: &[f64], cell_id: CellId) -> bool {
        match self.boundary_value(ksi_or_zeta, x, cell_id) {
            Some(f) => f >= -self.boundary_tol,
            None => false,
        }
    }

    /// Searches the cell where the given point falls in
    ///
    /// # Input
    ///
    /// * `x` -- (ndim) the point coordinates
    ///
    /// # Output
    ///
    /// * `ksi_or_zeta` -- (len = 4) If Tri3 or Tet4, returns zeta; Otherwise returns ksi.
    ///   `ksi` are the natural coordinates (ndim) and `zeta` are the triangle/tetrahedron coordinates (ndim+1)
    /// * returns the index of the cell or None if no cell contains the point
    ///
    /// # Errors
    ///
    /// A non-finite coordinate of `x` is an error.
    pub fn search(&self, ksi_or_zeta: &mut [f64], x: &[f64]) -> Result<Option<CellId>, StrError> {
        // check
        if ksi_or_zeta.len() != 4 {
            return Err("length of ksi_or_zeta must be equal to 4");
        }
        if x.len() != self.mesh.ndim {
            return Err("length of x must be equal to ndim");
        }
        let ndim = self.mesh.ndim;
        for i in 0..ndim {
            if !x[i].is_finite() {
                return Err("point coordinates must be finite");
            }
        }

        // check if the point is out-of-bounds
        for i in 0..ndim {
            if x[i] < self.xmin[i] || x[i] > self.xmax[i] {
                return Err("given point coordinates are outside the grid");
            }
        }

        // check if the point is in a large cell
        for cell_id in &self.large_cells {
            if self.in_cell(ksi_or_zeta, x, *cell_id) {
                return Ok(Some(*cell_id));
            }
        }

        // get the container where `x` falls in
        let key = calc_container_key(ndim, self.side_length, &self.ndiv, &self.xmin, x);
        let container = match self.containers.get(&key) {
            Some(c) => c,
            None => return Ok(None), // no container with cells in it
        };

        // search the cell where the point falls in
        for cell_id in container {
            if self.in_cell(ksi_or_zeta, x, *cell_id) {
                return Ok(Some(*cell_id));
            }
        }

        // not found
        Ok(None)
    }

    /// Searches the cell where the given point falls in, optionally excluding a cell, using a given tolerance
    ///
    /// This function does exactly what [GridCells::search_excluding] does, except that a point is
    /// accepted in a cell when `f(ξ(x)) ≥ -boundary_tol`, where `f` is the boundary function
    /// (see [GeoKind::boundary_function]) and `ξ(x)` are the reference coordinates of `x`. Thus, the
    /// caller may use a tolerance other than the one set with [GridCells::set_boundary_tol].
    ///
    /// Unlike [GridCells::search], this function:
    ///
    /// 1. Evaluates all candidate cells and returns the one in which the point is the most interior
    ///    (the largest boundary function value); ties are broken by the smallest cell id. Thus, the
    ///    result is deterministic when the point lies on the boundary shared by several cells.
    /// 2. Skips the `excluded` cell (e.g., the cell that a curve has just left).
    /// 3. Falls back to a search over all continuum cells if no cell is found in the container
    ///    (e.g., when a point grazes the edge of a container).
    ///
    /// # Input
    ///
    /// * `x` -- (ndim) the point coordinates
    /// * `excluded` -- a cell to be excluded from the search
    /// * `boundary_tol` -- tolerance on the boundary function; must be finite and ≥ 0.0
    ///
    /// # Output
    ///
    /// * `ksi_or_zeta` -- (len = 4) If Tri3 or Tet4, returns zeta; Otherwise returns ksi.
    ///   `ksi` are the natural coordinates (ndim) and `zeta` are the triangle/tetrahedron coordinates (ndim+1)
    /// * returns the index of the cell or None if no cell contains the point
    ///
    /// # Errors
    ///
    /// Returns an error if `boundary_tol` is not finite or negative, or if `x` has a non-finite coordinate.
    pub fn search_excluding_with_tol(
        &self,
        ksi_or_zeta: &mut [f64],
        x: &[f64],
        excluded: Option<CellId>,
        boundary_tol: f64,
    ) -> Result<Option<CellId>, StrError> {
        // check
        if !boundary_tol.is_finite() || boundary_tol < 0.0 {
            return Err("boundary_tol must be finite and ≥ 0.0");
        }
        if ksi_or_zeta.len() != 4 {
            return Err("length of ksi_or_zeta must be equal to 4");
        }
        if x.len() != self.mesh.ndim {
            return Err("length of x must be equal to ndim");
        }
        let ndim = self.mesh.ndim;
        for i in 0..ndim {
            if !x[i].is_finite() {
                return Err("point coordinates must be finite");
            }
        }

        // check if the point is out-of-bounds
        for i in 0..ndim {
            if x[i] < self.xmin[i] || x[i] > self.xmax[i] {
                return Err("given point coordinates are outside the grid");
            }
        }

        // collect the candidates in deterministic order
        let key = calc_container_key(ndim, self.side_length, &self.ndiv, &self.xmin, x);
        let mut candidates: Vec<CellId> = self.large_cells.iter().copied().collect();
        if let Some(container) = self.containers.get(&key) {
            candidates.extend(container.iter().copied());
        }
        candidates.sort();

        // find the best cell among the candidates
        let mut best = self.find_best(ksi_or_zeta, x, excluded, candidates.into_iter(), boundary_tol);

        // fall back to all cells
        if best.is_none() {
            best = self.find_best(ksi_or_zeta, x, excluded, 0..self.mesh.cells.len(), boundary_tol);
        }
        Ok(best)
    }

    /// Searches the cell where the given point falls in, optionally excluding a cell
    ///
    /// Unlike [GridCells::search], this function:
    ///
    /// 1. Evaluates all candidate cells and returns the one in which the point is the most interior
    ///    (the largest boundary function value); ties are broken by the smallest cell id. Thus, the
    ///    result is deterministic when the point lies on the boundary shared by several cells.
    /// 2. Skips the `excluded` cell (e.g., the cell that a curve has just left).
    /// 3. Falls back to a search over all continuum cells if no cell is found in the container
    ///    (e.g., when a point grazes the edge of a container).
    ///
    /// The tolerance is given by [GridCells::set_boundary_tol]; see
    /// [GridCells::search_excluding_with_tol] for an explicit tolerance.
    ///
    /// # Input
    ///
    /// * `x` -- (ndim) the point coordinates
    /// * `excluded` -- a cell to be excluded from the search
    ///
    /// # Output
    ///
    /// * `ksi_or_zeta` -- (len = 4) If Tri3 or Tet4, returns zeta; Otherwise returns ksi.
    ///   `ksi` are the natural coordinates (ndim) and `zeta` are the triangle/tetrahedron coordinates (ndim+1)
    /// * returns the index of the cell or None if no cell contains the point
    ///
    /// # Errors
    ///
    /// A non-finite coordinate of `x` is an error.
    pub fn search_excluding(
        &self,
        ksi_or_zeta: &mut [f64],
        x: &[f64],
        excluded: Option<CellId>,
    ) -> Result<Option<CellId>, StrError> {
        self.search_excluding_with_tol(ksi_or_zeta, x, excluded, self.boundary_tol)
    }

    /// Finds the cell with the largest boundary function value (deterministic)
    fn find_best<I>(
        &self,
        ksi_or_zeta: &mut [f64],
        x: &[f64],
        excluded: Option<CellId>,
        candidates: I,
        boundary_tol: f64,
    ) -> Option<CellId>
    where
        I: Iterator<Item = CellId>,
    {
        let mut best: Option<(CellId, f64)> = None;
        let mut best_ksi_or_zeta = [0.0; 4];
        for cell_id in candidates {
            if Some(cell_id) == excluded {
                continue;
            }
            if let Some(f) = self.boundary_value(ksi_or_zeta, x, cell_id) {
                if f >= -boundary_tol {
                    let better = match best {
                        Some((_, f_best)) => f > f_best,
                        None => true,
                    };
                    if better {
                        best = Some((cell_id, f));
                        best_ksi_or_zeta.copy_from_slice(&ksi_or_zeta[..4]);
                    }
                }
            }
        }
        match best {
            Some((cell_id, _)) => {
                ksi_or_zeta[..4].copy_from_slice(&best_ksi_or_zeta);
                Some(cell_id)
            }
            None => None,
        }
    }

    /// Returns the grid limits (xmin,xmax)
    pub fn limits(&self) -> (Vec<f64>, Vec<f64>) {
        (self.xmin.clone(), self.xmax.clone())
    }

    /// Draws the container cells, the large cells, their ids, and the search lattice
    ///
    /// # Note
    ///
    /// 3D grids must be drawn with [GridCells::draw_3d]; this method does nothing for
    /// them, because it has no error channel.
    pub fn draw(&self, canvas: &mut Canvas, layout: &Layout, with_ids: bool) {
        if self.mesh.ndim != 2 {
            return;
        }

        // collect the cells in deterministic (sorted) order because the containers
        // and the large-cells set are HashMaps/HashSets
        let mut container_keys: Vec<_> = self.containers.keys().copied().collect();
        container_keys.sort();
        let mut container_cells = Vec::new();
        for key in container_keys {
            let mut cell_ids: Vec<_> = self.containers[&key].iter().copied().collect();
            cell_ids.sort();
            container_cells.extend(cell_ids);
        }
        let mut large_cells: Vec<_> = self.large_cells.iter().copied().collect();
        large_cells.sort();

        // container cells
        let stroke = Stroke::medium().with_color(parse_color("#fcb827"));
        let container_fill = parse_color("#fefddc");
        for &cell_id in &container_cells {
            draw_cell_outline(self.mesh, cell_id, layout, &stroke, Some(container_fill), canvas);
        }

        // large cells
        let large_fill = parse_color("#fffca3");
        for &cell_id in &large_cells {
            draw_cell_outline(self.mesh, cell_id, layout, &stroke, Some(large_fill), canvas);
        }

        // cell ids at the cell centers
        if with_ids {
            let color = parse_color("#f16100");
            for &cell_id in container_cells.iter().chain(large_cells.iter()) {
                let Some(cell) = self.mesh.cells.get(cell_id) else {
                    continue;
                };
                let mut center = [0.0; 2];
                for &point_id in &cell.points {
                    center[0] += self.mesh.points[point_id].coords[0];
                    center[1] += self.mesh.points[point_id].coords[1];
                }
                let ndiv = cell.points.len() as f64;
                center[0] /= ndiv;
                center[1] /= ndiv;
                let label = format!("{}", cell.id);
                canvas.text(&label, layout.map(center), 8.0, Anchor::MiddleBaseline, color);
            }
        }

        // search lattice
        draw_lattice(canvas, layout, &self.xmin, &self.xmax, &self.ndiv, with_ids);
    }

    /// Draws the container cells, the large cells, and their ids on a 3D canvas
    ///
    /// # Note
    ///
    /// 2D grids must be drawn with [GridCells::draw]; this method returns an error for
    /// them.
    pub fn draw_3d(&self, canvas: &mut Canvas, camera: &Camera3D, with_ids: bool) -> Result<(), StrError> {
        if self.mesh.ndim != 3 {
            return Err("draw_3d requires a 3D mesh");
        }

        // collect the cells in deterministic (sorted) order because the containers
        // and the large-cells set are HashMaps/HashSets
        let mut container_keys: Vec<_> = self.containers.keys().copied().collect();
        container_keys.sort();
        let mut container_cells = Vec::new();
        for key in container_keys {
            let mut cell_ids: Vec<_> = self.containers[&key].iter().copied().collect();
            cell_ids.sort();
            container_cells.extend(cell_ids);
        }
        let mut large_cells: Vec<_> = self.large_cells.iter().copied().collect();
        large_cells.sort();

        // container cells
        let stroke = Stroke::medium().with_color(parse_color("#fcb827"));
        let container_fill = parse_color("#fefddc");
        for &cell_id in &container_cells {
            draw_cell_3d(self.mesh, canvas, camera, cell_id, &stroke, Some(container_fill));
        }

        // large cells
        let large_fill = parse_color("#fffca3");
        for &cell_id in &large_cells {
            draw_cell_3d(self.mesh, canvas, camera, cell_id, &stroke, Some(large_fill));
        }

        // cell ids at the cell centers
        if with_ids {
            let color = parse_color("#f16100");
            for &cell_id in container_cells.iter().chain(large_cells.iter()) {
                let Some(cell) = self.mesh.cells.get(cell_id) else {
                    continue;
                };
                let mut center = [0.0; 3];
                for &point_id in &cell.points {
                    for i in 0..3 {
                        center[i] += self.mesh.points[point_id].coords[i];
                    }
                }
                let ndiv = cell.points.len() as f64;
                for i in 0..3 {
                    center[i] /= ndiv;
                }
                let label = format!("{}", cell.id);
                canvas.text(&label, camera.map(center), 8.0, Anchor::MiddleBaseline, color);
            }
        }
        Ok(())
    }

    /// Compute some statistics
    pub fn stat(&self) -> String {
        let mut unique_items = HashSet::new();
        let mut max_container_num_items = 0;
        let mut container_num_items = Vec::new();
        for container in self.containers.values() {
            let n = container.len();
            max_container_num_items = usize::max(max_container_num_items, n);
            container_num_items.push(n);
            for id in container {
                unique_items.insert(id);
            }
        }
        let mut b = String::new();
        let ncell = unique_items.len() + self.large_cells.len();
        writeln!(&mut b, "Summary").unwrap();
        writeln!(&mut b, "=======").unwrap();
        writeln!(&mut b, "ncell total = {:?}", ncell).unwrap();
        writeln!(&mut b, "xmin = {:?}", self.xmin).unwrap();
        writeln!(&mut b, "xmax = {:?}", self.xmax).unwrap();
        writeln!(&mut b, "side_length = {:?}", self.side_length).unwrap();
        writeln!(&mut b, "num of non-empty containers = {}", self.containers.len()).unwrap();
        writeln!(&mut b, "max container num items = {}", max_container_num_items).unwrap();
        write!(&mut b, "\nHistogram of container num items\n").unwrap();
        writeln!(&mut b, "================================").unwrap();
        let stations: Vec<_> = (0..max_container_num_items + 2).collect();
        let mut hist = Histogram::new(&stations).unwrap();
        hist.count(&container_num_items);
        hist.set_bar_char('*');
        hist.set_bar_max_len(60);
        write!(&mut b, "{}", hist).unwrap();
        b
    }
}

impl<'a> fmt::Display for GridCells<'a> {
    /// Shows info about GridCells
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // items
        let mut unique_items = HashSet::new();
        let mut indices: Vec<_> = self.containers.keys().collect();
        indices.sort();
        for index in indices {
            let container = self.containers.get(index).unwrap();
            let mut ids: Vec<_> = container.iter().copied().collect();
            ids.sort();
            writeln!(f, "{}: {:?}", index, ids).unwrap();
            for id in ids {
                unique_items.insert(id);
            }
        }
        // summary
        let mut large_ids: Vec<_> = self.large_cells.iter().collect();
        let mut ids: Vec<_> = unique_items.iter().collect();
        large_ids.sort();
        ids.sort();
        writeln!(f, "large_cells = {:?}", large_ids).unwrap();
        writeln!(f, "ncell = {}", unique_items.len() + self.large_cells.len()).unwrap();
        writeln!(f, "ncontainer = {}", self.containers.len()).unwrap();
        writeln!(f, "ndiv = {:?}", self.ndiv).unwrap();
        Ok(())
    }
}

/// Draws one cell of a 3D grid: its projected corner fill and its natural edges
fn draw_cell_3d(
    mesh: &Mesh,
    canvas: &mut Canvas,
    camera: &Camera3D,
    cell_id: usize,
    stroke: &Stroke,
    fill: Option<figsvg::Color>,
) {
    let Some(cell) = mesh.cells.get(cell_id) else {
        return;
    };
    let kind = cell.kind;
    let map_point = |id: usize| {
        let x = &mesh.points[id].coords;
        camera.map([x[0], x[1], x[2]])
    };

    // fill the cell faces (3D solid) or corner polygon (2D shell) when the cell has an area
    if let Some(fill_color) = fill {
        if kind.nface() > 0 {
            let nface_corner = kind.face_kind().map_or(0, |fk| fk.nedge());
            if nface_corner >= 3 {
                for f in 0..kind.nface() {
                    let mut corners = Vec::with_capacity(nface_corner);
                    for i in 0..nface_corner {
                        let id = cell.points[kind.face_node_id(f, i)];
                        corners.push(map_point(id));
                    }
                    canvas.polygon(&corners, &Stroke::none(), Some(fill_color.fill()));
                }
            }
        } else if kind.nedge() > 0 {
            let mut corners = Vec::with_capacity(kind.nedge());
            for e in 0..kind.nedge() {
                let id = cell.points[kind.edge_node_id(e, 0)];
                corners.push(map_point(id));
            }
            canvas.polygon(&corners, &Stroke::none(), Some(fill_color.fill()));
        }
    }

    // draw the natural edges
    if kind.ndim() == 1 {
        let points: Vec<[f64; 2]> = cell.points.iter().map(|&id| map_point(id)).collect();
        edge_path(&points, kind, canvas, stroke);
        return;
    }
    let Some(edge_kind) = kind.edge_kind() else {
        return;
    };
    for e in 0..kind.nedge() {
        let mut points = Vec::with_capacity(kind.edge_nnode());
        for i in 0..kind.edge_nnode() {
            let id = cell.points[kind.edge_node_id(e, i)];
            points.push(map_point(id));
        }
        edge_path(&points, edge_kind, canvas, stroke);
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use super::GridCells;
    use crate::mesh::draw::{Camera3D, Canvas, Layout};
    use crate::mesh::{Cell, GRID_CELLS_BORDER_TOL, GRID_CELLS_TOLERANCE, Mesh, Mesher, Point, Samples, Structured};
    use crate::shapes::GeoKind;
    use russell_lab::array_approx_eq;
    use russell_tensor::Tensor1;

    /// Generates a quarter-ring mesh (curved cells) with the given kind
    fn quarter_ring(kind: GeoKind) -> Mesh {
        let (rmin, rmax) = (1.0, 2.0);
        if kind == GeoKind::Tet20 {
            // single distorted cell (curved edges and faces) because tetgen generates up to Tet10 only
            let points = (0..kind.nnode())
                .map(|m| {
                    let r = kind.reference_coords(m);
                    let coords = vec![
                        1.0 + 2.0 * r[0] + 0.1 * f64::sin(3.0 * r[1]),
                        1.0 + 2.0 * r[1] + 0.1 * f64::sin(3.0 * r[2]),
                        0.5 * r[2] + 0.05 * f64::sin(3.0 * r[0]),
                    ];
                    Point {
                        id: m,
                        marker: 0,
                        coords,
                    }
                })
                .collect();
            let cells = vec![Cell {
                id: 0,
                marker: 1,
                kind,
                points: (0..kind.nnode()).collect(),
            }];
            return Mesh {
                ndim: 3,
                points,
                cells,
                marked_edges: Vec::new(),
                marked_faces: Vec::new(),
            };
        }
        if kind.is_tri_or_tet() {
            if kind.ndim() == 2 {
                Mesher::quarter_ring_2d(rmin, rmax, 2, 3, kind, None, false).unwrap()
            } else {
                Mesher::quarter_ring_3d(rmin, rmax, 0.5, 2, 3, 1, kind, None, false).unwrap()
            }
        } else if kind.ndim() == 2 {
            Structured::quarter_ring_2d(rmin, rmax, &[1.0, 1.0], 3, kind, false).unwrap()
        } else {
            Structured::quarter_ring_3d(rmin, rmax, 0.5, &[1.0, 1.0], 3, 1, kind, false).unwrap()
        }
    }

    /// Returns reference points strictly inside the reference domain
    fn interior_ref_points(kind: GeoKind) -> Vec<Vec<f64>> {
        let ndim = kind.ndim();
        let centroid = if kind.is_tri_or_tet() {
            vec![1.0 / ((ndim + 1) as f64); ndim]
        } else {
            vec![0.0; ndim]
        };
        let mut points = vec![centroid.clone()];
        for m in 0..kind.nnode() {
            let node = kind.reference_coords(m);
            points.push((0..ndim).map(|i| 0.8 * node[i] + 0.2 * centroid[i]).collect());
        }
        points
    }

    const CONTINUUM_KINDS: [GeoKind; 16] = [
        GeoKind::Tri3,
        GeoKind::Tri6,
        GeoKind::Tri10,
        GeoKind::Tri15,
        GeoKind::Qua4,
        GeoKind::Qua8,
        GeoKind::Qua9,
        GeoKind::Qua12,
        GeoKind::Qua16,
        GeoKind::Qua17,
        GeoKind::Tet4,
        GeoKind::Tet10,
        GeoKind::Tet20,
        GeoKind::Hex8,
        GeoKind::Hex20,
        GeoKind::Hex32,
    ];

    #[test]
    fn search_works_with_all_continuum_kinds() {
        for kind in CONTINUUM_KINDS {
            let mesh = quarter_ring(kind);
            let ndim = mesh.ndim;
            let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
            let mut ksi_or_zeta = vec![0.0; 4];
            let mut x = Tensor1::new();
            for cell in &mesh.cells {
                let mut pad = mesh.get_pad(cell.id);
                for ksi in interior_ref_points(kind) {
                    pad.calc_coords(&mut x, &ksi).unwrap();
                    let xv: Vec<f64> = (0..ndim).map(|i| x.get(i)).collect();
                    let xx = xv.as_slice();
                    // the cell is found (the point is strictly inside)
                    assert_eq!(grid.search(&mut ksi_or_zeta, xx).unwrap(), Some(cell.id), "{:?}", kind);
                    assert_eq!(
                        grid.search_excluding(&mut ksi_or_zeta, xx, None).unwrap(),
                        Some(cell.id),
                        "{:?}",
                        kind
                    );
                    if kind != GeoKind::Tri3 && kind != GeoKind::Tet4 {
                        array_approx_eq(&ksi_or_zeta[..ndim], &ksi, 1e-10);
                    }
                    // no other cell contains this point
                    assert_eq!(
                        grid.search_excluding(&mut ksi_or_zeta, xx, Some(cell.id)).unwrap(),
                        None
                    );
                    // the boundary function is positive
                    assert!(grid.boundary_value(&mut ksi_or_zeta, xx, cell.id).unwrap() > 0.0);
                }
            }
            // points outside the mesh (in the hole and beyond the outer radius)
            if kind == GeoKind::Tet20 {
                continue; // single cell
            }
            let mut hole = vec![0.4, 0.4, 0.25];
            let mut outer = vec![1.6, 1.6, 0.25];
            hole.truncate(ndim);
            outer.truncate(ndim);
            assert_eq!(grid.search(&mut ksi_or_zeta, &hole).unwrap(), None);
            assert_eq!(grid.search_excluding(&mut ksi_or_zeta, &hole, None).unwrap(), None);
            assert_eq!(grid.search(&mut ksi_or_zeta, &outer).unwrap(), None);
            assert_eq!(grid.search_excluding(&mut ksi_or_zeta, &outer, None).unwrap(), None);
        }
    }

    #[test]
    fn search_works_on_curved_boundaries() {
        // points just inside the curved outer boundary (r = 2) are found in the higher-order cells
        for kind in [
            GeoKind::Qua8,
            GeoKind::Qua17,
            GeoKind::Hex20,
            GeoKind::Tri6,
            GeoKind::Tet10,
        ] {
            let mesh = quarter_ring(kind);
            let ndim = mesh.ndim;
            let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
            let mut ksi_or_zeta = vec![0.0; 4];
            let r = 2.0 - 1e-3;
            for alpha in [0.1, 0.3, 0.7, 1.0, 1.4] {
                let mut x = vec![r * f64::cos(alpha), r * f64::sin(alpha), 0.25];
                x.truncate(ndim);
                assert!(grid.search(&mut ksi_or_zeta, &x).unwrap().is_some(), "{:?}", kind);
            }
        }
    }

    #[test]
    fn search_works_with_bulging_qua8() {
        // The right edge is a parabola through (1.0,0.0), (1.45,0.5), (1.4,1.0)
        // x(η) = 1.45 + 0.2 η - 0.25 η², which reaches 1.49 at η = 0.4
        // Thus, the cell bulges out of the bounding box of its nodes (max x = 1.45)
        #[rustfmt::skip]
        let mesh = Mesh {
            ndim: 2,
            points: vec![
                Point { id: 0, marker: 0, coords: vec![0.0, 0.0] },
                Point { id: 1, marker: 0, coords: vec![1.0, 0.0] },
                Point { id: 2, marker: 0, coords: vec![1.4, 1.0] },
                Point { id: 3, marker: 0, coords: vec![0.0, 1.0] },
                Point { id: 4, marker: 0, coords: vec![0.5, 0.0] },
                Point { id: 5, marker: 0, coords: vec![1.45, 0.5] },
                Point { id: 6, marker: 0, coords: vec![0.7, 1.0] },
                Point { id: 7, marker: 0, coords: vec![0.0, 0.5] },
            ],
            cells: vec![
                Cell { id: 0, marker: 1, kind: GeoKind::Qua8, points: vec![0, 1, 2, 3, 4, 5, 6, 7] },
            ],
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let mut pad = mesh.get_pad(0);
        let mut x = Tensor1::new();
        pad.calc_coords(&mut x, &[0.99, 0.4]).unwrap();
        assert!(x.get(0) > 1.45); // outside the bounding box of the nodes
        let mut ksi = vec![0.0; 4];
        assert_eq!(grid.search(&mut ksi, &[x.get(0), x.get(1)]).unwrap(), Some(0));
        array_approx_eq(&ksi[..2], &[0.99, 0.4], 1e-12);
        let f = grid.boundary_value(&mut ksi, &[x.get(0), x.get(1)], 0).unwrap();
        assert!(f > 0.0 && f < 0.0101);
        // just outside the curved edge
        pad.calc_coords(&mut x, &[1.01, 0.4]).unwrap();
        assert_eq!(grid.search(&mut ksi, &[x.get(0), x.get(1)]).unwrap(), None);
        assert!(!grid.in_cell(&mut ksi, &[x.get(0), x.get(1)], 0));
    }

    #[test]
    fn line_cells_are_ignored() {
        // the Lin2 cell is not inserted into the grid
        let mesh = Samples::tri3_qua4_lin2();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let lin_ids: Vec<_> = mesh.cells.iter().filter(|c| c.kind.ndim() == 1).map(|c| c.id).collect();
        assert!(!lin_ids.is_empty());
        for lin in &lin_ids {
            for container in grid.containers.values() {
                assert!(!container.contains(lin));
            }
            assert!(!grid.large_cells.contains(lin));
            let mut ksi = vec![0.0; 4];
            let x = &mesh.points[mesh.cells[*lin].points[0]].coords;
            assert!(!grid.in_cell(&mut ksi, x, *lin));
            assert_eq!(grid.boundary_value(&mut ksi, x, *lin), None);
            assert_ne!(grid.search_excluding(&mut ksi, x, None).unwrap(), Some(*lin));
        }

        // a mesh without continuum cells is rejected
        let mesh = Samples::one_lin2();
        assert_eq!(
            GridCells::new(&mesh, None, None, None, None).err(),
            Some("the mesh must have at least one cell with geo_ndim = space_ndim")
        );
    }

    #[test]
    fn search_excluding_works() {
        //  3-----------2-----------5
        //  |           |           |
        //  |    [0]    |    [1]    |
        //  |           |           |
        //  0-----------1-----------4
        let mesh = Samples::two_qua4();
        let mut grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let mut ksi = vec![0.0; 4];

        // a point on the shared edge belongs to both cells; the smallest id wins
        let x = &[1.0, 0.5];
        assert_eq!(grid.search_excluding(&mut ksi, x, None).unwrap(), Some(0));
        assert_eq!(grid.search_excluding(&mut ksi, x, Some(0)).unwrap(), Some(1));
        array_approx_eq(&ksi[..2], &[-1.0, 0.0], 1e-15);
        assert_eq!(grid.search_excluding(&mut ksi, x, Some(1)).unwrap(), Some(0));
        array_approx_eq(&ksi[..2], &[1.0, 0.0], 1e-15);

        // the most interior cell wins
        assert_eq!(
            grid.search_excluding(&mut ksi, &[1.0 + 1e-12, 0.5], None).unwrap(),
            Some(1)
        );

        // boundary tolerance
        let x_out = &[2.0 + 1e-6, 0.5];
        assert_eq!(grid.search_excluding(&mut ksi, x_out, None).unwrap(), None);
        assert_eq!(grid.set_boundary_tol(-1.0).err(), Some("boundary_tol must be ≥ 0.0"));
        grid.set_boundary_tol(1e-5).unwrap();
        assert_eq!(grid.boundary_tol(), 1e-5);
        assert_eq!(grid.search_excluding(&mut ksi, x_out, None).unwrap(), Some(1));

        // errors
        assert_eq!(
            grid.search_excluding(&mut [0.0], x, None).err(),
            Some("length of ksi_or_zeta must be equal to 4")
        );
        assert_eq!(
            grid.search_excluding(&mut ksi, &[0.0], None).err(),
            Some("length of x must be equal to ndim")
        );
        assert_eq!(
            grid.search_excluding(&mut ksi, &[10.0, 0.0], None).err(),
            Some("given point coordinates are outside the grid")
        );
    }

    #[test]
    fn search_rejects_non_finite_coordinates() {
        let mesh = Samples::one_qua4();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let mut ksi = vec![0.0; 4];
        let x_center = &[0.5, 0.5];

        // sanity check: a finite point is found
        assert_eq!(grid.search(&mut ksi, x_center).unwrap(), Some(0));

        // boundary_value returns None for NaN and for infinity
        assert_eq!(grid.boundary_value(&mut ksi, &[f64::NAN, 0.5], 0), None);
        assert_eq!(grid.boundary_value(&mut ksi, &[0.5, f64::NAN], 0), None);
        assert_eq!(grid.boundary_value(&mut ksi, &[f64::INFINITY, 0.5], 0), None);
        assert_eq!(grid.boundary_value(&mut ksi, &[0.5, f64::INFINITY], 0), None);

        // a Tri3 cell: without the finite check the barycentric path would return Some(NaN)
        let tri_mesh = Samples::two_tri3();
        let tri_grid = GridCells::new(&tri_mesh, None, None, None, None).unwrap();
        assert_eq!(tri_grid.boundary_value(&mut ksi, &[f64::NAN, 0.5], 0), None);
        assert_eq!(tri_grid.boundary_value(&mut ksi, &[0.5, f64::NAN], 0), None);

        // search and search_excluding return an error
        for x in [
            [f64::NAN, 0.5],
            [0.5, f64::NAN],
            [f64::INFINITY, 0.5],
            [0.5, f64::INFINITY],
        ] {
            assert_eq!(
                grid.search(&mut ksi, &x).err(),
                Some("point coordinates must be finite")
            );
            assert_eq!(
                grid.search_excluding(&mut ksi, &x, None).err(),
                Some("point coordinates must be finite")
            );
            assert_eq!(
                grid.search_excluding_with_tol(&mut ksi, &x, None, 1e-10).err(),
                Some("point coordinates must be finite")
            );
        }
    }

    #[test]
    fn search_excluding_with_tol_works() {
        // Cell 0 of this mesh is the unit right triangle (0,0), (1,0), (0,1); it has a
        // straight edge at x = x_edge (0.0). Its barycentric coordinate for node (1,0)
        // equals x; thus, a point at x = x_edge - 5e-8 has f = -5e-8 (dimensionless),
        // which lies between the tight and the loose tolerances below.
        let mesh = Samples::two_tri3();
        let cell = &mesh.cells[0];
        let x_edge = cell
            .points
            .iter()
            .map(|&point_id| mesh.points[point_id].coords[0])
            .fold(f64::INFINITY, f64::min);
        let y_min = cell
            .points
            .iter()
            .map(|&point_id| mesh.points[point_id].coords[1])
            .fold(f64::INFINITY, f64::min);
        let y_max = cell
            .points
            .iter()
            .map(|&point_id| mesh.points[point_id].coords[1])
            .fold(f64::NEG_INFINITY, f64::max);
        assert_eq!(x_edge, 0.0);
        assert_eq!(y_min, 0.0);
        assert_eq!(y_max, 1.0);
        let y_mid = 0.5 * (y_min + y_max);

        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let mut ksi = vec![0.0; 4];

        // the point is just outside the left edge
        let x = &[x_edge - 5e-8, y_mid];

        // a tight tolerance rejects the point
        assert_eq!(grid.search_excluding_with_tol(&mut ksi, x, None, 1e-10).unwrap(), None);

        // a loose tolerance accepts the point in cell 0
        assert_eq!(
            grid.search_excluding_with_tol(&mut ksi, x, None, 1e-7).unwrap(),
            Some(0)
        );

        // the explicit tolerance does not change the grid's tolerance
        assert_eq!(grid.boundary_tol(), super::GRID_CELLS_BOUNDARY_TOL);

        // invalid tolerances
        for boundary_tol in [-1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(
                grid.search_excluding_with_tol(&mut ksi, x, None, boundary_tol).err(),
                Some("boundary_tol must be finite and ≥ 0.0")
            );
        }
    }

    const SAVE_FIGURE: bool = false;

    #[test]
    fn new_handles_errors() {
        let mesh = Samples::one_tri3();
        assert_eq!(
            GridCells::new(&mesh, Some(-1.0), None, None, None).err(),
            Some("tolerance must be > 0.0")
        );
        assert_eq!(
            GridCells::new(&mesh, None, Some(-1.0), None, None).err(),
            Some("border_tol must be ≥ 0.0")
        );
        assert_eq!(
            GridCells::new(&mesh, None, None, Some(-1.0), None).err(),
            Some("large_cutoff must be in [0.0, 1.0]")
        );
        assert_eq!(
            GridCells::new(&mesh, None, None, Some(2.0), None).err(),
            Some("large_cutoff must be in [0.0, 1.0]")
        );
        assert_eq!(
            GridCells::new(&mesh, None, None, None, Some(-1.0)).err(),
            Some("large_pct must be in [0.0, 1.0]")
        );
        assert_eq!(
            GridCells::new(&mesh, None, None, None, Some(2.0)).err(),
            Some("large_pct must be in [0.0, 1.0]")
        );
    }

    #[test]
    fn new_works_with_large_pct_one() {
        // homogeneous mesh: all active cells are classified as large
        let mesh = Samples::two_qua4();
        let grid = GridCells::new(&mesh, None, None, None, Some(1.0)).unwrap();

        // the side length must not be left as f64::MIN (the bad signature)
        assert!(grid.side_length.is_finite());
        assert!(grid.side_length > 0.0);
        let (xmin, xmax) = grid.limits();
        assert_eq!(xmin.len(), mesh.ndim);
        assert_eq!(xmax.len(), mesh.ndim);
        for i in 0..mesh.ndim {
            assert!(xmin[i].is_finite() && xmax[i].is_finite());
            assert!(xmax[i] > xmin[i]);
        }

        // the centroid of the first and of the last cell are found
        let mut ksi = vec![0.0; 4];
        let ndim = mesh.ndim;
        for cell_id in [0, mesh.cells.len() - 1] {
            let cell = &mesh.cells[cell_id];
            let mut center = vec![0.0; ndim];
            for &point_id in &cell.points {
                for i in 0..ndim {
                    center[i] += mesh.points[point_id].coords[i] / (cell.points.len() as f64);
                }
            }
            assert_eq!(grid.search(&mut ksi, &center).unwrap(), Some(cell_id));
            assert_eq!(grid.search_excluding(&mut ksi, &center, None).unwrap(), Some(cell_id));
        }
    }

    #[test]
    fn new_works_1() {
        #[rustfmt::skip]
        let mesh = Mesh {
            ndim: 2,
            points: vec![
                Point { id: 0, marker: 0, coords: vec![0.0, 0.0] },
                Point { id: 1, marker: 0, coords: vec![1.0, 0.0] },
                Point { id: 2, marker: 0, coords: vec![1.0, 1.0] },
                Point { id: 3, marker: 0, coords: vec![0.0, 1.0] },
            ],
            cells: vec![
                Cell { id: 0, marker: 1, kind: GeoKind::Tri3, points: vec![0, 1, 3] },
                Cell { id: 1, marker: 1, kind: GeoKind::Tri3, points: vec![1, 2, 3] },
            ],
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        let tolerance = 1e-3;
        let border_tol = 0.1;
        let grid = GridCells::new(&mesh, Some(tolerance), Some(border_tol), None, None).unwrap();
        let max_len = 1.0;
        let sl = max_len + 2.0 * tolerance; // because the bbox is expanded
        let xmin = &[-0.1, -0.1];
        let xmax = &[-0.1 + sl * 2.0, -0.1 + sl * 2.0];
        assert_eq!(grid.side_length, sl);
        assert_eq!(grid.ndiv, &[2, 2]);
        assert_eq!(grid.xmin, xmin);
        assert_eq!(grid.xmax, xmax);
        assert_eq!(grid.bounding_boxes.len(), 2);
        assert_eq!(grid.containers.len(), 4);
        let bbox_0 = &grid.bounding_boxes[0];
        let bbox_1 = &grid.bounding_boxes[1];
        assert_eq!(bbox_0, &[[0.0, 1.0], [0.0, 1.0]]);
        assert_eq!(bbox_1, &[[0.0, 1.0], [0.0, 1.0]]);
        let container_0 = grid.containers.get(&0).unwrap();
        let container_1 = grid.containers.get(&1).unwrap();
        let container_2 = grid.containers.get(&2).unwrap();
        let container_3 = grid.containers.get(&3).unwrap();
        assert_eq!(container_0.len(), 2);
        assert_eq!(container_1.len(), 2);
        assert_eq!(container_2.len(), 2);
        assert_eq!(container_3.len(), 2);
        assert_eq!(
            format!("{}", grid),
            "0: [0, 1]\n\
             1: [0, 1]\n\
             2: [0, 1]\n\
             3: [0, 1]\n\
             large_cells = []\n\
             ncell = 2\n\
             ncontainer = 4\n\
             ndiv = [2, 2]\n"
        );
        assert_eq!(
            format!("{}", grid.stat()),
            "Summary\n\
             =======\n\
             ncell total = 2\n\
             xmin = [-0.1, -0.1]\n\
             xmax = [1.904, 1.904]\n\
             side_length = 1.002\n\
             num of non-empty containers = 4\n\
             max container num items = 2\n\
             \n\
             Histogram of container num items\n\
             ================================\n\
             [0, 1) | 0 \n\
             [1, 2) | 0 \n\
             [2, 3) | 4 ************************************************************\n\
             \x20\x20\x20sum = 4\n"
        );
        let (mi, ma) = grid.limits();
        assert_eq!(mi, xmin);
        assert_eq!(ma, xmax);

        if SAVE_FIGURE {
            let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            grid.draw(&mut canvas, &layout, true);
            canvas
                .save(std::path::Path::new("/tmp/gemlab/test_grid_cells_new_works_1.svg"))
                .unwrap();
        }

        // with zero border
        let grid = GridCells::new(&mesh, None, Some(0.0), None, None).unwrap();
        let sl = max_len + 2.0 * GRID_CELLS_TOLERANCE;
        assert_eq!(grid.xmin, &[0.0, 0.0]);
        assert_eq!(grid.ndiv, &[1, 1]);
        assert_eq!(grid.xmax, &[sl, sl]);
    }

    #[test]
    fn new_works_2() {
        #[rustfmt::skip]
        let mesh = Mesh {
            ndim: 2,
            points: vec![
                Point { id: 0, marker: 0, coords: vec![0.0, 0.0] },
                Point { id: 1, marker: 0, coords: vec![1.0, 0.0] },
                Point { id: 2, marker: 0, coords: vec![1.2, 1.5] },
                Point { id: 3, marker: 0, coords: vec![0.0, 1.0] },
            ],
            cells: vec![
                Cell { id: 0, marker: 1, kind: GeoKind::Tri3, points: vec![0, 1, 3] },
                Cell { id: 1, marker: 1, kind: GeoKind::Tri3, points: vec![1, 2, 3] },
            ],
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        let tolerance = 1e-3;
        let border_tol = 0.1;
        let grid = GridCells::new(&mesh, Some(tolerance), Some(border_tol), None, None).unwrap();
        let max_len = 1.5;
        let sl = max_len + 2.0 * tolerance; // because the bbox is expanded
        assert_eq!(grid.side_length, sl);
        assert_eq!(grid.ndiv, &[1, 2]);
        assert_eq!(grid.xmin, &[-0.1, -0.1]);
        assert_eq!(grid.xmax, &[-0.1 + sl, -0.1 + sl * 2.0]);
        assert_eq!(grid.bounding_boxes.len(), 2);
        assert_eq!(grid.containers.len(), 2);
        let bbox_0 = &grid.bounding_boxes[0];
        let bbox_1 = &grid.bounding_boxes[1];
        assert_eq!(bbox_0, &[[0.0, 1.0], [0.0, 1.0]]);
        assert_eq!(bbox_1, &[[0.0, 1.2], [0.0, 1.5]]);
        let container_0 = grid.containers.get(&0).unwrap();
        let container_1 = grid.containers.get(&1).unwrap();
        assert_eq!(container_0.len(), 2);
        assert_eq!(container_1.len(), 1);
        assert_eq!(
            format!("{}", grid),
            "0: [0, 1]\n\
             1: [1]\n\
             large_cells = []\n\
             ncell = 2\n\
             ncontainer = 2\n\
             ndiv = [1, 2]\n"
        );
        if SAVE_FIGURE {
            let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            grid.draw(&mut canvas, &layout, true);
            canvas
                .save(std::path::Path::new("/tmp/gemlab/test_grid_cells_new_works_2.svg"))
                .unwrap();
        }
    }

    #[test]
    fn new_works_3() {
        let mesh = Samples::one_tet4();
        let tolerance = 1e-3;
        let border_tol = 0.1;
        let grid = GridCells::new(&mesh, Some(tolerance), Some(border_tol), None, None).unwrap();
        let max_len = 1.0;
        let sl = max_len + 2.0 * tolerance; // because the bbox is expanded
        assert_eq!(grid.side_length, sl);
        assert_eq!(grid.ndiv, &[2, 2, 2]);
        assert_eq!(grid.xmin, &[-0.1, -0.1, -0.1]);
        assert_eq!(grid.xmax, &[-0.1 + sl * 2.0, -0.1 + sl * 2.0, -0.1 + sl * 2.0]);
        assert_eq!(grid.bounding_boxes.len(), 1);
        assert_eq!(grid.containers.len(), 8);
        let bbox_0 = &grid.bounding_boxes[0];
        assert_eq!(bbox_0, &[[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]);
        assert_eq!(
            format!("{}", grid),
            "0: [0]\n\
             1: [0]\n\
             2: [0]\n\
             3: [0]\n\
             4: [0]\n\
             5: [0]\n\
             6: [0]\n\
             7: [0]\n\
             large_cells = []\n\
             ncell = 1\n\
             ncontainer = 8\n\
             ndiv = [2, 2, 2]\n"
        );
        if SAVE_FIGURE {
            let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            grid.draw(&mut canvas, &layout, true);
            canvas
                .save(std::path::Path::new("/tmp/gemlab/test_grid_cells_new_works_3.svg"))
                .unwrap();
        }
    }

    #[test]
    fn new_works_large_cells() {
        let mesh = Samples::tri3_from_delaunay();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let max_len = mesh.points[1].coords[1] - mesh.points[0].coords[1];
        let sl = max_len + 2.0 * GRID_CELLS_TOLERANCE; // because the bbox is expanded
        let g = GRID_CELLS_BORDER_TOL;
        assert_eq!(grid.side_length, sl);
        assert_eq!(grid.ndiv, &[2, 2]);
        assert_eq!(grid.xmin, &[mesh.points[0].coords[0] - g, mesh.points[5].coords[1] - g]);
        assert_eq!(
            grid.xmax,
            &[
                mesh.points[0].coords[0] - g + sl * 2.0,
                mesh.points[5].coords[1] - g + sl * 2.0
            ]
        );
        assert_eq!(grid.bounding_boxes.len(), mesh.cells.len());
        assert_eq!(grid.containers.len(), 4);
        let bbox_0 = &grid.bounding_boxes[0];
        assert_eq!(
            bbox_0,
            &[
                [mesh.points[2].coords[0], mesh.points[6].coords[0]],
                [mesh.points[6].coords[1], mesh.points[4].coords[1]]
            ]
        );
        assert_eq!(
            format!("{}", grid),
            "0: [0, 1, 2, 3, 5, 6, 7, 9, 11]\n\
             1: [6, 7, 9]\n\
             2: [0, 2, 3, 4, 6, 9]\n\
             3: [4, 6, 9]\n\
             large_cells = [8, 10]\n\
             ncell = 12\n\
             ncontainer = 4\n\
             ndiv = [2, 2]\n"
        );
        if SAVE_FIGURE {
            let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            grid.draw(&mut canvas, &layout, true);
            canvas
                .save(std::path::Path::new(
                    "/tmp/gemlab/test_grid_cells_new_works_large_cells.svg",
                ))
                .unwrap();
        }
    }

    #[test]
    fn draw_works_on_the_figsvg_canvas() {
        let mesh = Samples::tri3_from_delaunay();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
        let mut canvas = Canvas::new(800.0, 600.0);
        grid.draw(&mut canvas, &layout, true);

        let path = std::env::temp_dir().join(format!("gemlab_grid_cells_draw_{}.svg", std::process::id()));
        canvas.save(&path).map_err(|_| "cannot save SVG file").unwrap();
        let svg = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();

        // container and large cell boundaries; a cell shared by several containers
        // is drawn once per container, matching the 2D output
        let occurrences: usize = grid.containers.values().map(|c| c.len()).sum::<usize>() + grid.large_cells.len();
        assert_eq!(svg.matches("<polygon").count(), occurrences);
        assert_eq!(svg.matches("stroke=\"#fcb827\"").count(), 3 * occurrences);
        assert!(svg.contains("fill=\"#fefddc\""));
        assert!(svg.contains("fill=\"#fffca3\""));

        // orange cell ids
        assert!(svg.contains("fill=\"#f16100\""));
        assert!(svg.contains(">8</text>"));

        // search lattice with grey cell labels
        assert!(svg.contains("<line"));
        assert!(svg.contains("stroke=\"#427ce5\""));
        assert!(svg.contains("fill=\"#5d5d5d\""));
    }

    #[test]
    fn draw_works_3d() {
        let mesh = Samples::two_hex8();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let points: Vec<[f64; 3]> = mesh
            .points
            .iter()
            .map(|p| [p.coords[0], p.coords[1], p.coords[2]])
            .collect();
        let mut camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
        camera.fit_to_canvas(&points, 800.0, 600.0, 36.0, false, 0.1);
        let mut canvas = Canvas::new(800.0, 600.0);
        grid.draw_3d(&mut canvas, &camera, true).unwrap();
        let svg = canvas.finish();

        // projected cell fills and outlines
        assert!(svg.contains("<polygon"));
        assert!(svg.contains("fill=\"#fefddc\""));
        assert!(svg.contains("stroke=\"#fcb827\""));

        // orange cell ids
        assert!(svg.contains("fill=\"#f16100\""));
        assert!(svg.contains("</text>"));

        // the 2D entry point rejects the 3D grid
        let layout = Layout::new((800.0, 600.0), (0.0, 1.0, 0.0, 1.0), false);
        let mut canvas = Canvas::new(800.0, 600.0);
        grid.draw(&mut canvas, &layout, true);
        assert!(!canvas.finish().contains("<line"));
    }

    #[test]
    fn find_works_1() {
        let mesh = Samples::three_tri3();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        assert_eq!(
            format!("{}", grid),
            "0: [0, 1, 2]\n\
             1: [1, 2]\n\
             large_cells = []\n\
             ncell = 3\n\
             ncontainer = 2\n\
             ndiv = [2, 1]\n"
        );
        let mut ksi_or_zeta = vec![0.0; 4];

        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.0, 0.2]).unwrap(), Some(0));
        assert_eq!(ksi_or_zeta, &[1.0, 0.0, 0.0, 0.0]);

        match grid.search(&mut ksi_or_zeta, &[1.2, 0.0]).unwrap() {
            Some(cell_id) => match cell_id {
                0 => assert_eq!(ksi_or_zeta, &[0.0, 1.0, 0.0, 0.0]),
                1 => assert_eq!(ksi_or_zeta, &[1.0, 0.0, 0.0, 0.0]),
                2 => assert_eq!(ksi_or_zeta, &[1.0, 0.0, 0.0, 0.0]),
                _ => panic!("found wrong cell_id"),
            },
            None => panic!("cannot find cell_id"),
        }

        if SAVE_FIGURE {
            let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            grid.draw(&mut canvas, &layout, true);
            canvas
                .save(std::path::Path::new("/tmp/gemlab/test_grid_cells_find_works_1.svg"))
                .unwrap();
        }
    }

    #[test]
    fn find_handles_errors() {
        let mesh = Samples::one_tri3();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        assert_eq!(
            grid.search(&mut [0.0], &[0.0]).err(),
            Some("length of ksi_or_zeta must be equal to 4")
        );
        assert_eq!(
            grid.search(&mut [0.0, 0.0, 0.0, 0.0], &[0.0]).err(),
            Some("length of x must be equal to ndim")
        );
        assert_eq!(
            grid.search(&mut [0.0, 0.0, 0.0, 0.0], &[10.0, 10.0]).err(),
            Some("given point coordinates are outside the grid")
        );
    }

    #[test]
    fn find_works_2() {
        let mesh = Samples::tri3_from_delaunay();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        assert_eq!(
            format!("{}", grid),
            "0: [0, 1, 2, 3, 5, 6, 7, 9, 11]\n\
             1: [6, 7, 9]\n\
             2: [0, 2, 3, 4, 6, 9]\n\
             3: [4, 6, 9]\n\
             large_cells = [8, 10]\n\
             ncell = 12\n\
             ncontainer = 4\n\
             ndiv = [2, 2]\n"
        );
        let mut ksi_or_zeta = vec![0.0; 4];
        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.4, 0.2]).unwrap(), Some(11));
        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.6, 0.3]).unwrap(), Some(7));
        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.1, 0.7]).unwrap(), Some(2));
        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.8, 0.8]).unwrap(), Some(8));
        let res = grid.search(&mut ksi_or_zeta, &mesh.points[5].coords).unwrap();
        if res != Some(7) {
            assert_eq!(res, Some(11));
        }
        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.1, 0.1]).unwrap(), None);
        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.6, 0.2]).unwrap(), None);
        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.4, 1.0]).unwrap(), None);
        assert_eq!(
            grid.search(&mut ksi_or_zeta, &[10.0, 1.0]).err(),
            Some("given point coordinates are outside the grid")
        );
    }

    #[test]
    fn find_works_3() {
        let mesh = Samples::one_tet4();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        assert_eq!(
            format!("{}", grid),
            "0: [0]\n\
             1: [0]\n\
             2: [0]\n\
             3: [0]\n\
             4: [0]\n\
             5: [0]\n\
             6: [0]\n\
             7: [0]\n\
             large_cells = []\n\
             ncell = 1\n\
             ncontainer = 8\n\
             ndiv = [2, 2, 2]\n"
        );
        let mut ksi_or_zeta = vec![0.0; 4];

        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.0, 0.0, 0.0]).unwrap(), Some(0));
        assert_eq!(ksi_or_zeta, &[1.0, 0.0, 0.0, 0.0]);

        assert_eq!(grid.search(&mut ksi_or_zeta, &[1.0, 0.0, 0.0]).unwrap(), Some(0));
        assert_eq!(ksi_or_zeta, &[0.0, 1.0, 0.0, 0.0]);

        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.0, 1.0, 0.0]).unwrap(), Some(0));
        assert_eq!(ksi_or_zeta, &[0.0, 0.0, 1.0, 0.0]);

        assert_eq!(grid.search(&mut ksi_or_zeta, &[0.0, 0.0, 1.0]).unwrap(), Some(0));
        assert_eq!(ksi_or_zeta, &[0.0, 0.0, 0.0, 1.0]);

        assert_eq!(grid.search(&mut ksi_or_zeta, &[1.0, 1.0, 1.0]).ok(), Some(None));

        assert_eq!(
            grid.search(&mut ksi_or_zeta, &[10.0, 1.0, 1.0]).err(),
            Some("given point coordinates are outside the grid")
        );

        if SAVE_FIGURE {
            let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            grid.draw(&mut canvas, &layout, true);
            canvas
                .save(std::path::Path::new("/tmp/gemlab/test_grid_cells_find_works_3.svg"))
                .unwrap();
        }
    }
}
