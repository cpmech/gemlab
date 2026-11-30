use super::draw::canvas2d::{draw_cell_outline, draw_lattice, edge_path, parse_colour};
use super::draw::{Camera3D, Canvas, Layout, Stroke};
use super::Mesh;
use crate::geometry::{in_tetrahedron, in_triangle, tetrahedron_coords, triangle_coords};
use crate::shapes::GeoKind;
use crate::util::calc_container_key;
use crate::StrError;
use figsvg::{Anchor, MEDIUM_PX};
use russell_stat::Histogram;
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
/// # Reference
///
/// * Durand, Farias, and Pedroso (2015) Computing intersections between
///   non-compatible curves and finite elements, Computational Mechanics;
///   DOI=10.1007/s00466-015-1181-y
pub struct GridCells<'a> {
    mesh: &'a Mesh,                  // the mesh
    ndiv: Vec<usize>,                // (ndim) number of divisions along each direction
    xmin: Vec<f64>,                  // (ndim) min values
    xmax: Vec<f64>,                  // (ndim) max values
    side_length: f64,                // side length of a container
    bounding_boxes: Vec<BboxMinMax>, // (ncell) bounding boxes
    containers: Containers,          // structure to hold all items
    large_cells: Container,          // holds the CellId of large cells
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
        let mut bounding_boxes = Vec::new();
        for cell in &mesh.cells {
            for m in 0..cell.points.len() {
                let point_id = cell.points[m];
                for i in 0..ndim {
                    // coords
                    x[i] = mesh.points[point_id].coords[i];
                    // limits
                    xmin[i] = f64::min(xmin[i], x[i]);
                    xmax[i] = f64::max(xmax[i], x[i]);
                    // bounding box
                    if m == 0 {
                        x_min_max[i][I_MIN] = x[i];
                        x_min_max[i][I_MAX] = x[i];
                    } else {
                        x_min_max[i][I_MIN] = f64::min(x_min_max[i][I_MIN], x[i]);
                        x_min_max[i][I_MAX] = f64::max(x_min_max[i][I_MAX], x[i]);
                    }
                }
            }
            // largest bounding box
            for i in 0..ndim {
                bbox_largest[i] = f64::max(bbox_largest[i], x_min_max[i][I_MAX] - x_min_max[i][I_MIN]);
            }
            // add to bounding box maps
            bounding_boxes.push(x_min_max.clone());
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
            let x_min_max = &bounding_boxes[cell_id];
            let mut largest_length = x_min_max[0][I_MAX] - x_min_max[0][I_MIN];
            for i in 1..ndim {
                largest_length = f64::max(largest_length, x_min_max[i][I_MAX] - x_min_max[i][I_MIN]);
            }
            if largest_length >= large_cells_cutoff * bbox_largest_length {
                large_cells.insert(cell_id);
            } else {
                for i in 0..ndim {
                    bbox_large_length = f64::max(bbox_large_length, x_min_max[i][I_MAX] - x_min_max[i][I_MIN]);
                }
            }
        }

        // make the side_length equal to the largest bounding box dimension
        let pct = (large_cells.len() as f64) / (ncell as f64);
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
            if large_cells.contains(&cell_id) {
                continue; // skip large cells
            }
            let x_min_max = &bounding_boxes[cell_id];
            for r in 0..N_MIN_MAX {
                for s in 0..N_MIN_MAX {
                    for t in 0..(ndim - 1) {
                        x[0] = x_min_max[0][r];
                        x[1] = x_min_max[1][s];
                        if ndim == 3 {
                            x[2] = x_min_max[2][t];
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
            containers,
            large_cells,
        })
    }

    /// Checks whether point is in cell or not
    fn in_cell(&self, ksi_or_zeta: &mut [f64], x: &[f64], cell_id: CellId) -> bool {
        let x_min_max = &self.bounding_boxes[cell_id];
        for i in 0..self.mesh.ndim {
            if x[i] < x_min_max[i][I_MIN] || x[i] > x_min_max[i][I_MAX] {
                return false; // outside the bounding box
            }
        }
        let cell = &self.mesh.cells[cell_id];
        if cell.kind == GeoKind::Tri3 {
            let xa = &self.mesh.points[cell.points[0]].coords;
            let xb = &self.mesh.points[cell.points[1]].coords;
            let xc = &self.mesh.points[cell.points[2]].coords;
            triangle_coords(ksi_or_zeta, xa, xb, xc, x);
            return in_triangle(ksi_or_zeta);
        }
        if cell.kind == GeoKind::Tet4 {
            let xa = &self.mesh.points[cell.points[0]].coords;
            let xb = &self.mesh.points[cell.points[1]].coords;
            let xc = &self.mesh.points[cell.points[2]].coords;
            let xd = &self.mesh.points[cell.points[3]].coords;
            tetrahedron_coords(ksi_or_zeta, xa, xb, xc, xd, x);
            return in_tetrahedron(ksi_or_zeta);
        }

        // TODO: handle other cell kinds
        panic!("GridCells can only handle Tri3 and Tet4 cells at the moment");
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
    pub fn search(&self, ksi_or_zeta: &mut [f64], x: &[f64]) -> Result<Option<CellId>, StrError> {
        // check
        if ksi_or_zeta.len() != 4 {
            return Err("length of ksi_or_zeta must be equal to 4");
        }
        if x.len() != self.mesh.ndim {
            return Err("length of x must be equal to ndim");
        }

        // check if the point is out-of-bounds
        let ndim = self.mesh.ndim;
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
        let stroke = Stroke {
            width: MEDIUM_PX,
            colour: parse_colour("#fcb827"),
            dash: None,
        };
        let container_fill = parse_colour("#fefddc");
        for &cell_id in &container_cells {
            draw_cell_outline(self.mesh, cell_id, layout, &stroke, Some(container_fill), canvas);
        }

        // large cells
        let large_fill = parse_colour("#fffca3");
        for &cell_id in &large_cells {
            draw_cell_outline(self.mesh, cell_id, layout, &stroke, Some(large_fill), canvas);
        }

        // cell ids at the cell centers
        if with_ids {
            let colour = parse_colour("#f16100");
            for &cell_id in container_cells.iter().chain(large_cells.iter()) {
                let Some(cell) = self.mesh.cells.get(cell_id) else {
                    continue;
                };
                let mut centre = [0.0; 2];
                for &point_id in &cell.points {
                    centre[0] += self.mesh.points[point_id].coords[0];
                    centre[1] += self.mesh.points[point_id].coords[1];
                }
                let ndiv = cell.points.len() as f64;
                centre[0] /= ndiv;
                centre[1] /= ndiv;
                let label = format!("{}", cell.id);
                canvas.text(&label, layout.map(centre), 8.0, Anchor::MiddleBaseline, colour);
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
        let stroke = Stroke {
            width: MEDIUM_PX,
            colour: parse_colour("#fcb827"),
            dash: None,
        };
        let container_fill = parse_colour("#fefddc");
        for &cell_id in &container_cells {
            draw_cell_3d(self.mesh, canvas, camera, cell_id, &stroke, Some(container_fill));
        }

        // large cells
        let large_fill = parse_colour("#fffca3");
        for &cell_id in &large_cells {
            draw_cell_3d(self.mesh, canvas, camera, cell_id, &stroke, Some(large_fill));
        }

        // cell ids at the cell centers
        if with_ids {
            let colour = parse_colour("#f16100");
            for &cell_id in container_cells.iter().chain(large_cells.iter()) {
                let Some(cell) = self.mesh.cells.get(cell_id) else {
                    continue;
                };
                let mut centre = [0.0; 3];
                for &point_id in &cell.points {
                    for i in 0..3 {
                        centre[i] += self.mesh.points[point_id].coords[i];
                    }
                }
                let ndiv = cell.points.len() as f64;
                for i in 0..3 {
                    centre[i] /= ndiv;
                }
                let label = format!("{}", cell.id);
                canvas.text(&label, camera.map(centre), 8.0, Anchor::MiddleBaseline, colour);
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
    fill: Option<figsvg::Colour>,
) {
    let Some(cell) = mesh.cells.get(cell_id) else {
        return;
    };
    let kind = cell.kind;
    let map_point = |id: usize| {
        let x = &mesh.points[id].coords;
        camera.map([x[0], x[1], x[2]])
    };

    // fill the corner polygon when the cell has an area
    if let Some(fill_colour) = fill {
        if kind.nedge() > 0 {
            let mut corners = Vec::with_capacity(kind.nedge());
            for e in 0..kind.nedge() {
                let id = cell.points[kind.edge_node_id(e, 0)];
                corners.push(map_point(id));
            }
            let fill_stroke = Stroke {
                width: 0.0,
                colour: fill_colour,
                dash: None,
            };
            canvas.polygon(&corners, &fill_stroke, Some(fill_colour));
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
    use crate::mesh::{Cell, Mesh, Point, Samples, GRID_CELLS_BORDER_TOL, GRID_CELLS_TOLERANCE};
    use crate::shapes::GeoKind;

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
