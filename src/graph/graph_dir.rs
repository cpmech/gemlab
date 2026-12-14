use crate::StrError;
use crate::mesh::Layout;
use figsvg::annotate::arrow_head;
use figsvg::{Anchor, Canvas, Color, MEDIUM_PX, Stroke, Transform};
use russell_lab::AsArray2D;
use russell_lab::{Matrix, NumMatrix};
use std::cmp;
use std::collections::HashSet;
use std::fmt::Write;
use std::path::Path;
use std::{collections::HashMap, vec};

/// Defines a directed graph structure with weighted edges
///
/// The graph is represented using:
/// - An edge list storing connections between nodes
/// - A weight vector for edge weights
/// - A distance matrix for shortest paths
/// - A next-hop matrix for path reconstruction
///
/// # Performance Notes
/// - Uses dense matrices, so best for small to medium graphs
/// - Algorithms are not highly optimized - for large graphs consider a specialized library
/// - Floyd-Warshall algorithm has O(n³) time complexity
///
/// # Example
/// ```
/// use gemlab::graph::GraphDir;
///
/// // Create graph with 4 nodes and 4 edges
/// let edges = [[0, 1], [0, 3], [1, 2], [2, 3]];
/// let mut graph = GraphDir::new(&edges).unwrap();
///
/// // Set edge weights
/// graph.set_weight(0, 5.0)  // Edge 0: 0→1 with weight 5.0
///     .set_weight(1, 10.0)  // Edge 1: 0→3 with weight 10.0
///     .set_weight(2, 3.0)   // Edge 2: 1→2 with weight 3.0
///     .set_weight(3, 1.0);  // Edge 3: 2→3 with weight 1.0
///
/// // Compute shortest paths
/// graph.shortest_paths_fw();
///
/// // Get shortest path from node 0 to 3
/// let path = graph.path(0, 3).unwrap();
/// assert_eq!(path, &[0, 1, 2, 3]); // Path with total weight 9.0
/// ```
pub struct GraphDir {
    /// Holds all edges (connectivity)
    ///
    /// Size: (nedge, 2)
    edges: NumMatrix<usize>,

    /// Holds the weights of edges
    ///
    /// The default value is 1.0.
    ///
    /// Size: nedge
    weights: Vec<f64>,

    /// Holds the distances (is the distance matrix)
    ///
    /// If the real coordinates of points are provided, the distance is the Euclidean distance
    /// multiplied by the weight of the edge. Otherwise, the distance is simply the weight of the edge.
    ///
    /// Size: (nnode, nnode)
    dist: Matrix,

    /// Holds the next tree connection (next-hop matrix)
    ///
    /// The value of usize::MAX is used to indicate "no connection".
    ///
    /// Size: (nnode, nnode)
    next: NumMatrix<usize>,

    /// Indicates whether the distance and 'next' matrices are ready (e.g., after shortest paths have been computed)
    ready_path: bool,
}

impl GraphDir {
    /// Creates a new directed graph from an edge list
    ///
    /// # Arguments
    ///
    /// * `edges` - 2D array where each row defines an edge as [source, target]
    ///   Additional nodes in each edge are ignored
    ///
    /// # Panics
    ///
    /// * Panics if the edge list is empty. The message will be something like: "index out of bounds: the len is 0 but the index is 0"
    /// * Panics if edges have fewer than 2 nodes
    ///
    /// # Examples
    ///
    /// ```
    /// use gemlab::graph::GraphDir;
    ///
    /// // Create graph with 3 nodes and 2 edges
    /// let edges = [[0, 1], [1, 2]];
    /// let graph = GraphDir::new(&edges).unwrap();
    /// assert_eq!(graph.get_nnode(), 3);
    /// assert_eq!(graph.get_nedge(), 2);
    /// ```
    pub fn new<'a, T>(edges: &'a T) -> Result<Self, StrError>
    where
        T: AsArray2D<'a, usize>,
    {
        // find number of nodes
        let (nedge, ncorner) = edges.size();
        if ncorner < 2 {
            return Err("edges must have at least two nodes");
        }
        let mut nodes = HashSet::new();
        for e in 0..nedge {
            let (a, b) = (edges.at(e, 0), edges.at(e, 1));
            nodes.insert(a);
            nodes.insert(b);
        }
        let nnode = nodes.len();
        for &node in &nodes {
            if node >= nnode {
                return Err("edge vertex ids must be contiguous starting from 0");
            }
        }

        // allocate graph
        Ok(GraphDir {
            edges: NumMatrix::from(edges),
            weights: vec![1.0; nedge],
            dist: Matrix::new(nnode, nnode),
            next: NumMatrix::new(nnode, nnode),
            ready_path: false,
        })
    }

    /// Sets the weight of an edge
    ///
    /// # Arguments
    /// * `edge` - Index of the edge to set weight for
    /// * `non_neg_value` - Non-negative weight value
    ///
    /// # Panics
    /// Panics if:
    /// - Edge index is out of bounds
    /// - Weight is negative
    ///
    /// # Example
    /// ```
    /// use gemlab::graph::GraphDir;
    ///
    /// let edges = [[0, 1], [1, 2]];
    /// let mut graph = GraphDir::new(&edges).unwrap();
    /// graph.set_weight(0, 5.0);  // Set weight of edge 0 to 5.0
    /// graph.set_weight(1, 3.0);  // Set weight of edge 1 to 3.0
    /// ```
    pub fn set_weight(&mut self, edge: usize, non_neg_value: f64) -> &mut Self {
        assert!(non_neg_value >= 0.0, "edge weight must be ≥ 0");
        self.weights[edge] = non_neg_value;
        self.ready_path = false;
        self
    }

    /// Returns the number of edges
    pub fn get_nedge(&self) -> usize {
        self.edges.nrow()
    }

    /// Returns the number of nodes
    pub fn get_nnode(&self) -> usize {
        self.dist.nrow()
    }

    /// Computes all-pairs shortest paths using Floyd-Warshall algorithm
    ///
    /// This function computes shortest paths between all pairs of nodes using the Floyd-Warshall algorithm
    ///
    /// An example of a graph with weights:
    ///
    /// ```text
    ///          $10
    ///    0 ––––––––––→ 3
    ///    │      1      ↑
    ///    │             │
    /// $5 │ 0         3 │ $1
    ///    │             │
    ///    ↓      2      |
    ///    1 ––––––––––→ 2
    ///          $3
    ///
    /// the weights are indicated by the dollar sign
    /// ```
    ///
    /// The initial distance matrix is:
    ///
    /// ```text
    /// j=   0  1  2  3
    ///   ┌             ┐ i=
    ///   │  0  5  ∞ 10 │  0  ⇒  w(0→1)=5, w(0→3)=10
    ///   │  ∞  0  3  ∞ │  1  ⇒  w(1→2)=3
    ///   │  ∞  ∞  0  1 │  2  ⇒  w(2→3)=1
    ///   │  ∞  ∞  ∞  0 │  3
    ///   └             ┘
    /// ∞ means that there are no connections from i to j
    /// i,j are node indices
    /// ```
    ///
    /// The final distance matrix is:
    ///
    /// ```text
    /// ┌         ┐
    /// │ 0 5 8 9 │
    /// │ ∞ 0 3 4 │
    /// │ ∞ ∞ 0 1 │
    /// │ ∞ ∞ ∞ 0 │
    /// └         ┘
    /// ```
    ///
    /// See, e.g., <https://algorithms.discrete.ma.tum.de/graph-algorithms/spp-floyd-warshall/index_en.html>
    ///
    /// The complexity of the algorithm is O(n³) where n is number of nodes
    ///
    /// # Examples
    ///
    /// ```
    /// use gemlab::graph::GraphDir;
    ///
    /// let edges = [[0, 1], [1, 2], [2, 3]];
    /// let mut graph = GraphDir::new(&edges).unwrap();
    /// graph.set_weight(0, 5.0).set_weight(1, 3.0).set_weight(2, 1.0);
    ///
    /// graph.shortest_paths_fw();
    ///
    /// // Get shortest path from node 0 to 3
    /// let path = graph.path(0, 3).unwrap();
    /// assert_eq!(path, &[0, 1, 2, 3]);
    /// ```
    pub fn shortest_paths_fw(&mut self) {
        self.calc_dist_and_next();
        let nnode = self.dist.nrow();
        for k in 0..nnode {
            for i in 0..nnode {
                for j in 0..nnode {
                    let sum = self.dist.get(i, k) + self.dist.get(k, j);
                    if self.dist.get(i, j) > sum {
                        self.dist.set(i, j, sum);
                        self.next.set(i, j, self.next.get(i, k));
                    }
                }
            }
        }
        self.ready_path = true;
    }

    /// Returns a path from start to end points
    ///
    /// **Important**: The shortest paths must be computed first.
    pub fn path(&self, start_point: usize, end_point: usize) -> Result<Vec<usize>, StrError> {
        if !self.ready_path {
            return Err("a path finding algorithm (e.g., shortest_paths_fw) must be called first");
        }
        let mut path = vec![start_point];
        let mut current_point = start_point;
        while current_point != end_point {
            if current_point == usize::MAX {
                return Err("no path found");
            }
            current_point = self.next.get(current_point, end_point);
            path.push(current_point);
        }
        Ok(path)
    }

    /// Calculates the distance matrix and initializes the next-hop matrix
    ///
    /// Note: there is no need to call this function because it is called by `shortest_paths_fw` already.
    /// Nonetheless, it may be useful for debugging the initial matrices.
    pub fn calc_dist_and_next(&mut self) {
        // initialize 'dist' and 'next' matrices
        let nnode = self.dist.nrow();
        for i in 0..nnode {
            for j in 0..nnode {
                if i == j {
                    self.dist.set(i, j, 0.0);
                } else {
                    self.dist.set(i, j, f64::MAX);
                }
                self.next.set(i, j, usize::MAX);
            }
        }

        // compute distances and initialize next-hop matrix
        let nedge = self.edges.nrow();
        for e in 0..nedge {
            let (i, j) = (self.edges.get(e, 0), self.edges.get(e, 1));
            if self.weights[e] < self.dist.get(i, j) {
                self.dist.set(i, j, self.weights[e]);
                self.next.set(i, j, j);
            }
        }
    }

    /// Returns a string representation of the distance or next matrices
    ///
    /// If `next_mat` is true, the next-hop matrix is returned; otherwise, the distance matrix is returned.
    pub fn str_mat(&self, next_mat: bool) -> String {
        // handle empty matrix
        let (nrow, ncol) = self.dist.dims();
        if nrow == 0 || ncol == 0 {
            print!("[]");
        }
        // find largest width
        let mut width = 0;
        let mut buf = String::new();
        for i in 0..nrow {
            for j in 0..ncol {
                if next_mat {
                    let val = self.next.get(i, j);
                    if val == usize::MAX {
                        write!(&mut buf, "∞").unwrap();
                    } else {
                        write!(&mut buf, "{}", val).unwrap();
                    }
                } else {
                    let val = self.dist.get(i, j);
                    if val == f64::MAX {
                        write!(&mut buf, "∞").unwrap();
                    } else {
                        write!(&mut buf, "{}", val).unwrap();
                    }
                }
                width = cmp::max(buf.chars().count(), width);
                buf.clear();
            }
        }
        // draw matrix
        width += 1;
        buf.clear();
        writeln!(&mut buf, "┌{:1$}┐", " ", width * ncol + 1).unwrap();
        for i in 0..nrow {
            if i > 0 {
                writeln!(&mut buf, " │").unwrap();
            }
            for j in 0..ncol {
                if j == 0 {
                    write!(&mut buf, "│").unwrap();
                }
                if next_mat {
                    let val = self.next.get(i, j);
                    if val == usize::MAX {
                        write!(&mut buf, "{:>1$}", "∞", width).unwrap();
                    } else {
                        write!(&mut buf, "{:>1$}", val, width).unwrap();
                    }
                } else {
                    let val = self.dist.get(i, j);
                    if val == f64::MAX {
                        write!(&mut buf, "{:>1$}", "∞", width).unwrap();
                    } else {
                        write!(&mut buf, "{:>1$}", val, width).unwrap();
                    }
                }
            }
        }
        writeln!(&mut buf, " │").unwrap();
        write!(&mut buf, "└{:1$}┘", " ", width * ncol + 1).unwrap();
        buf
    }

    /// Draws the graph
    ///
    /// # Arguments
    ///
    /// * `full_path`: The full path to save the plot
    /// * `show_edge_ids`: Whether to show edge IDs or not
    /// * `show_weights`: Whether to show edge weights or not
    /// * `precision`: (optional) The precision for the edge weights
    /// * `labels_n`: (optional) A dictionary with node labels
    /// * `labels_e`: (optional) A dictionary with edge labels
    /// * `radius`: (optional) The radius of the vertex circle
    /// * `gap_arrows`: (optional) The gap between arrows
    /// * `gap_labels`: (optional) The gap between the edge arrows and the respective label
    /// * `fig_width_pt`: (optional) The figure width in points
    ///
    /// # Notes
    ///
    /// - The figure is a square SVG canvas of `fig_width_pt * 96 / 72` pixels on each side
    /// - The model window is the node bounding box grown by twice the radius on every side,
    ///   so the node circles are never clipped
    /// - A `gap_arrows` greater than `2 * radius` is clamped to `1.8 * radius`
    pub fn draw(
        &self,
        full_path: &str,
        coords: &[Vec<f64>],
        show_edge_ids: bool,
        show_weights: bool,
        precision: Option<usize>,
        labels_n: Option<HashMap<usize, String>>,
        labels_e: Option<HashMap<usize, String>>,
        radius: Option<f64>,
        gap_arrows: Option<f64>,
        gap_labels: Option<f64>,
        fig_width_pt: Option<f64>,
    ) -> Result<(), StrError> {
        // check
        let nnode = coords.len();
        if nnode != self.dist.nrow() {
            return Err("number of nodes in coordinates must match the number of nodes in the graph");
        }

        // constants
        let mut gap_arrows = gap_arrows.unwrap_or(0.15);
        let gap_labels = gap_labels.unwrap_or(0.12);
        let radius = radius.unwrap_or(0.2);
        if gap_arrows > 2.0 * radius {
            gap_arrows = 1.8 * radius;
        }

        // find the limits of the nodes
        let mut xmin = coords[0][0];
        let mut ymin = coords[0][1];
        let mut xmax = xmin;
        let mut ymax = ymin;
        for point in coords {
            xmin = xmin.min(point[0]);
            xmax = xmax.max(point[0]);
            ymin = ymin.min(point[1]);
            ymax = ymax.max(point[1]);
        }

        // page and model window: the window is the node bounding box grown by twice the
        // radius on every side, so no circle touches the border of the square canvas
        let page_px = fig_width_pt.unwrap_or(600.0) * 96.0 / 72.0;
        let bounds = (
            xmin - 2.0 * radius,
            xmax + 2.0 * radius,
            ymin - 2.0 * radius,
            ymax + 2.0 * radius,
        );
        let layout = Layout::new((page_px, page_px), bounds, false);
        let mut canvas = Canvas::new(page_px, page_px);

        // node circles: no fill and a rim of 0.8 px
        let stroke_n = Stroke::hairline()
            .with_width(0.8)
            .with_color(Color::new(0xb4, 0x0b, 0x00));
        let radius_px = radius * layout.scale();
        for point in coords {
            canvas.circle(layout.map([point[0], point[1]]), radius_px, &stroke_n, None);
        }

        // edge geometry: the shaft is offset sideways by half the arrow gap, so shortening
        // it by sqrt(radius² - w²) puts both ends exactly on the node circles
        let w = gap_arrows / 2.0;
        let l = f64::sqrt(radius * radius - w * w);

        // draw edges and collect the edge labels (drawn after the node labels below)
        let stroke_e = Stroke::hairline()
            .with_width(MEDIUM_PX)
            .with_color(Color::new(0x47, 0x47, 0x47));
        let mut edge_labels: Vec<([f64; 2], String, bool)> = Vec::new();
        let nedge = self.edges.nrow();
        for k in 0..nedge {
            let a = &coords[self.edges.get(k, 0)];
            let b = &coords[self.edges.get(k, 1)];
            let (xa, xb) = ([a[0], a[1]], [b[0], b[1]]);
            let dx = [xb[0] - xa[0], xb[1] - xa[1]];
            let ll = f64::hypot(dx[0], dx[1]);
            let mu = [dx[0] / ll, dx[1] / ll];
            let nu = [-dx[1] / ll, dx[0] / ll];
            let xi = [xa[0] + l * mu[0] - w * nu[0], xa[1] + l * mu[1] - w * nu[1]];
            let xj = [xb[0] - l * mu[0] - w * nu[0], xb[1] - l * mu[1] - w * nu[1]];
            let xc = [
                (xi[0] + xj[0]) / 2.0 - gap_labels * nu[0],
                (xi[1] + xj[1]) / 2.0 - gap_labels * nu[1],
            ];

            // the shaft ends on the target circle, where the filled head has its tip
            let start = layout.map(xi);
            let tip = layout.map(xj);
            canvas.line(start, tip, &stroke_e);
            arrow_head(&mut canvas, tip, [tip[0] - start[0], tip[1] - start[1]], &stroke_e);

            if show_edge_ids || show_weights {
                let mut lbl = String::new();
                let mut sep = "";
                if show_edge_ids {
                    lbl.push_str(&format!("{}", k));
                    sep = "| ";
                };
                if show_weights {
                    match precision {
                        Some(p) => lbl.push_str(&format!("{}${:.2$}", sep, self.weights[k], p)),
                        None => lbl.push_str(&format!("{}${}", sep, self.weights[k])),
                    }
                }
                if let Some(labels_e) = labels_e.as_ref() {
                    lbl = labels_e.get(&k).unwrap_or(&lbl).to_string();
                }
                let vertical = show_edge_ids && show_weights && f64::abs(dx[0]) < 1e-3;
                edge_labels.push((layout.map(xc), lbl, vertical));
            }
        }

        // node labels on top of the edges; the baseline sits below the anchor point so
        // that the text is vertically centered on the node
        let node_label_px = 8.0;
        for (i, point) in coords.iter().enumerate() {
            let mut lbl = &format!("{}", i);
            if let Some(labels_n) = labels_n.as_ref() {
                lbl = labels_n.get(&i).unwrap_or(lbl);
            }
            let at = layout.map([point[0], point[1]]);
            let at = [at[0], at[1] + 0.35 * node_label_px];
            canvas.text(lbl, at, node_label_px, Anchor::MiddleBaseline, Color::BLACK);
        }

        // edge labels: a label carrying both the id and the weight turns with a vertical
        // edge, rotating about its own anchor point so that it lies along the edge
        for (at, lbl, vertical) in &edge_labels {
            if *vertical {
                // SVG's +angle is clockwise (y grows down), matplotlib's counter-clockwise, so -90 reads bottom-to-top.
                canvas.group(Some(Transform::rotate(-90.0, at[0], at[1])), None, |c| {
                    c.text(lbl, *at, 7.0, Anchor::MiddleBaseline, Color::new(0x00, 0x74, 0xc5));
                });
            } else {
                canvas.text(lbl, *at, 7.0, Anchor::MiddleBaseline, Color::new(0x00, 0x74, 0xc5));
            }
        }

        // save
        canvas.save(Path::new(full_path)).map_err(|_| "cannot save SVG file")
    }
}

#[cfg(test)]
mod tests {
    use super::GraphDir;
    use crate::mesh::Layout;
    use russell_lab::read_table;
    use std::collections::HashMap;
    use std::sync::atomic::{AtomicU64, Ordering};

    const SAVE_FIGURE: bool = false;

    /// Returns a unique path in the temporary directory
    fn temp_path(label: &str) -> String {
        static NEXT_ID: AtomicU64 = AtomicU64::new(0);
        let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
        let name = format!("gemlab_graph_dir_{}_{}_{}.svg", label, std::process::id(), id);
        std::env::temp_dir().join(name).to_string_lossy().into_owned()
    }

    /// Returns the three points of a `<polygon points="..." ... />` line
    fn parse_polygon(line: &str) -> [[f64; 2]; 3] {
        let start = line.find("points=\"").unwrap() + "points=\"".len();
        let end = start + line[start..].find('"').unwrap();
        let mut points = [[0.0; 2]; 3];
        for (i, pair) in line[start..end].split(' ').enumerate() {
            let (x, y) = pair.split_once(',').unwrap();
            points[i] = [x.parse().unwrap(), y.parse().unwrap()];
        }
        points
    }

    /// Returns the two ends of a `<line x1=".." y1=".." x2=".." y2=".." ... />` line
    fn parse_line(line: &str) -> [[f64; 2]; 2] {
        let mut ends = [[0.0; 2]; 2];
        for (i, key) in ["x1=\"", "y1=\"", "x2=\"", "y2=\""].iter().enumerate() {
            let start = line.find(key).unwrap() + key.len();
            let end = start + line[start..].find('"').unwrap();
            ends[i / 2][i % 2] = line[start..end].parse().unwrap();
        }
        ends
    }

    #[test]
    fn draw_rejects_mismatched_coordinates() {
        let graph = GraphDir::new(&[[0, 1]]).unwrap();
        let coords = vec![vec![0.0, 0.0]];
        let err = graph.draw(
            &temp_path("mismatch"),
            &coords,
            false,
            false,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        );
        assert_eq!(
            err.err(),
            Some("number of nodes in coordinates must match the number of nodes in the graph")
        );
    }

    #[test]
    fn draw_reports_a_missing_parent_directory() {
        let graph = GraphDir::new(&[[0, 1]]).unwrap();
        let coords = vec![vec![0.0, 0.0], vec![1.0, 0.0]];
        let path = std::env::temp_dir()
            .join("gemlab_graph_dir_no_such_dir")
            .join("graph.svg");
        let err = graph.draw(
            path.to_string_lossy().as_ref(),
            &coords,
            false,
            false,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        );
        assert_eq!(err.err(), Some("cannot save SVG file"));
    }

    #[test]
    fn draw_works_on_the_figsvg_canvas() {
        // 0 → 1 → 2, with a weight on the second edge
        let edges = [[0, 1], [1, 2]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.set_weight(1, 2.5);
        let coords = vec![vec![0.0, 0.0], vec![1.5, 1.0], vec![3.0, 0.0]];
        let radius = 0.25;
        let gap_arrows = 0.30; // w = 0.15 and l = sqrt(0.25² - 0.15²) = 0.2
        let labels_n = HashMap::from([(0, "A".to_string()), (1, "B".to_string()), (2, "C".to_string())]);
        let labels_e = HashMap::from([(0, "e0".to_string()), (1, "e1".to_string())]);
        let path = temp_path("canvas");
        graph
            .draw(
                &path,
                &coords,
                true,
                true,
                Some(2),
                Some(labels_n),
                Some(labels_e),
                Some(radius),
                Some(gap_arrows),
                None,
                None,
            )
            .unwrap();

        // the file exists and is a square SVG of 800 × 800 px (600 pt at 96 dpi)
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert!(text.starts_with("<svg"));
        assert!(text.contains("viewBox=\"0 0 800 800\""));

        // the node and edge labels are text content
        for lbl in ["A", "B", "C", "e0", "e1"] {
            assert!(text.contains(&format!(">{lbl}</text>")), "the label {lbl} is missing");
        }

        // the three node circles carry the red rim
        assert_eq!(text.matches("<circle").count(), 3);
        assert_eq!(text.matches("stroke=\"#b40b00\"").count(), 3);

        // the layout of the drawing: the node box grown by 2·radius on every side
        let layout = Layout::new(
            (800.0, 800.0),
            (
                0.0 - 2.0 * radius,
                3.0 + 2.0 * radius,
                0.0 - 2.0 * radius,
                1.0 + 2.0 * radius,
            ),
            false,
        );
        // the 4 × 2 model window is fitted into the 800 - 2·8 px margin box: 196 px/unit
        assert_eq!(layout.scale(), 196.0);
        let center = layout.map([coords[1][0], coords[1][1]]); // target of edge 0 → 1
        let r_page = radius * layout.scale();
        assert_eq!(center, [400.0, 302.0]);
        assert_eq!(r_page, 49.0);

        // the arrowhead of edge 0 → 1 is the filled triangle whose tip is closest to node 1
        let mut head = [[0.0; 2]; 3];
        let mut closest = f64::MAX;
        for line in text.lines().filter(|line| line.starts_with("<polygon points=\"")) {
            let points = parse_polygon(line);
            let distance = f64::hypot(points[0][0] - center[0], points[0][1] - center[1]);
            if distance < closest {
                closest = distance;
                head = points;
            }
        }
        assert!(text.contains("fill=\"#474747\""), "the filled arrowhead is missing");

        // the tip of the head and the end of its shaft lie exactly on the target circle
        let d_tip = f64::hypot(head[0][0] - center[0], head[0][1] - center[1]);
        assert!(
            (d_tip - r_page).abs() < 2e-3,
            "the tip must lie on the circle: {d_tip:.3} px from the center, whose radius is {r_page} px"
        );
        for line in text.lines().filter(|line| line.starts_with("<line ")) {
            let ends = parse_line(line);
            let d0 = f64::hypot(ends[0][0] - center[0], ends[0][1] - center[1]);
            let d1 = f64::hypot(ends[1][0] - center[0], ends[1][1] - center[1]);
            if d1 < d0 {
                assert!(
                    (d1 - r_page).abs() < 2e-3,
                    "a shaft end must lie on the circle: {d1:.3} px vs {r_page} px"
                );
            }
        }

        // the base of the head (the midpoint of its two back corners) lies outside the
        // circle: the shaft is offset w = 0.15 (29.4 px) sideways, so going back the
        // 7 px of the head from the tip puts the base
        // sqrt((l·196 + 7)² + (w·196)²) = sqrt(46.2² + 29.4²) = 54.76 px from the center
        let base = [(head[1][0] + head[2][0]) / 2.0, (head[1][1] + head[2][1]) / 2.0];
        let d_base = f64::hypot(base[0] - center[0], base[1] - center[1]);
        assert!(
            d_base > r_page,
            "the base of the head must lie outside the circle: {d_base:.3} px vs {r_page} px"
        );
        assert!(
            (d_base - 54.76).abs() < 0.02,
            "the base is {d_base:.3} px from the center; expected 54.76 px"
        );
    }

    #[test]
    fn draw_is_deterministic() {
        let edges = [[0, 1], [1, 2], [0, 2]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.set_weight(2, 3.25);
        let coords = vec![vec![0.0, 0.0], vec![1.0, 1.2], vec![2.0, 0.0]];
        let path_a = temp_path("deterministic_a");
        let path_b = temp_path("deterministic_b");
        for path in [&path_a, &path_b] {
            graph
                .draw(
                    path,
                    &coords,
                    true,
                    true,
                    Some(3),
                    None,
                    None,
                    None,
                    None,
                    None,
                    Some(300.0),
                )
                .unwrap();
        }
        let bytes_a = std::fs::read(&path_a).unwrap();
        let bytes_b = std::fs::read(&path_b).unwrap();
        let _ = std::fs::remove_file(&path_a);
        let _ = std::fs::remove_file(&path_b);
        assert!(bytes_a.starts_with(b"<svg"));
        assert_eq!(bytes_a, bytes_b);
    }

    #[test]
    fn draw_rotates_the_label_of_a_vertical_edge() {
        // a vertical edge (Δx = 0) and a horizontal one, with both the id and the weight shown
        let mut graph = GraphDir::new(&[[0, 1]]).unwrap();
        graph.set_weight(0, 10.0);
        let dir = std::env::temp_dir().join(format!("gemlab_graph_dir_rotate_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let vertical_path = dir.join("vertical.svg");
        let horizontal_path = dir.join("horizontal.svg");
        let vertical_coords = vec![vec![0.0, 0.0], vec![0.0, 1.0]];
        let horizontal_coords = vec![vec![0.0, 0.0], vec![1.0, 0.0]];
        for (path, coords) in [
            (&vertical_path, &vertical_coords),
            (&horizontal_path, &horizontal_coords),
        ] {
            graph
                .draw(
                    path.to_string_lossy().as_ref(),
                    coords,
                    true,
                    true,
                    Some(1),
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                )
                .unwrap();
        }
        let vertical_svg = std::fs::read_to_string(&vertical_path).unwrap();
        let horizontal_svg = std::fs::read_to_string(&horizontal_path).unwrap();
        let _ = std::fs::remove_dir_all(&dir);

        // the label of the vertical edge turns with it, so it sits inside a -90° rotated group
        let lbl = ">0| $10.0</text>";
        let open = vertical_svg
            .find("<g transform=\"rotate(-90 ")
            .expect("the label of the vertical edge must be rotated");
        let text = vertical_svg.find(lbl).expect("the vertical edge label is missing");
        let close = open + vertical_svg[open..].find("</g>").unwrap();
        assert!(
            open < text,
            "the group must open before the label: group at {open}, label at {text}"
        );
        assert!(
            text < close,
            "the label must sit between the group tags: label at {text}, group closes at {close}"
        );
        // the vertical document has a single edge, which explains its single rotated group
        assert_eq!(vertical_svg.matches("<g transform=\"rotate(-90 ").count(), 1);

        // the label of the horizontal edge stays horizontal: no rotated group of either sign
        assert!(horizontal_svg.contains(lbl), "the horizontal edge label is missing");
        for sign in ["rotate(90 ", "rotate(-90 "] {
            assert_eq!(
                horizontal_svg.matches(sign).count(),
                0,
                "the horizontal edge label must not be rotated, but {sign:?} is present"
            );
        }
    }

    #[test]
    #[should_panic(expected = "index out of bounds: the len is 0 but the index is 0")]
    fn new_panics_on_empty_graph() {
        let edges = Vec::new();
        GraphDir::new(&edges).unwrap();
    }

    #[test]
    fn new_handles_missing_edge_nodes() {
        let edges = [[0]];
        assert_eq!(GraphDir::new(&edges).err(), Some("edges must have at least two nodes"));
    }

    #[test]
    fn new_handles_single_node() {
        let edges = [[0, 0]];
        let graph = GraphDir::new(&edges).unwrap();
        assert_eq!(graph.get_nnode(), 1);
        assert_eq!(graph.get_nedge(), 1);
    }

    #[test]
    fn set_weight_handles_zero_weight() {
        let edges = [[0, 1]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.set_weight(0, 0.0);
        assert_eq!(graph.weights[0], 0.0);
    }

    #[test]
    #[should_panic(expected = "edge weight must be ≥ 0")]
    fn set_weight_panics_on_negative_weight() {
        let edges = [[0, 1]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.set_weight(0, -1.0);
    }

    #[test]
    fn shortest_paths_fw_handles_disconnected_graph() {
        // 0   1   2
        let edges = [[0, 0], [1, 1], [2, 2]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.shortest_paths_fw();

        assert_eq!(graph.path(0, 1).err(), Some("no path found"));
        assert_eq!(graph.path(1, 2).err(), Some("no path found"));
        assert_eq!(graph.path(2, 0).err(), Some("no path found"));
    }

    #[test]
    fn shortest_paths_fw_handles_self_loops() {
        // 0 ↔ 1
        // ↕   ↕
        // 2 ↔ 3
        let edges = [[0, 1], [1, 0], [1, 3], [3, 1], [0, 2], [2, 0], [2, 3], [3, 2]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.shortest_paths_fw();

        assert_eq!(graph.path(0, 3).unwrap(), &[0, 1, 3]);
        assert_eq!(graph.path(3, 0).unwrap(), &[3, 1, 0]);
    }

    #[test]
    fn path_captures_missing_shortest_paths_calculation() {
        let edges = [[0, 1], [1, 2]];
        let graph = GraphDir::new(&edges).unwrap();
        assert_eq!(
            graph.path(0, 1).err(),
            Some("a path finding algorithm (e.g., shortest_paths_fw) must be called first")
        );
    }

    #[test]
    fn path_handles_direct_connection() {
        let edges = [[0, 1], [1, 2]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.shortest_paths_fw();
        assert_eq!(graph.path(0, 1).unwrap(), &[0, 1]);
    }

    #[test]
    fn path_handles_same_start_and_end() {
        let edges = [[0, 1], [1, 2]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.shortest_paths_fw();
        assert_eq!(graph.path(0, 0).unwrap(), &[0]);
    }

    #[test]
    fn calc_dist_and_next_initializes_correctly() {
        let edges = [[0, 1], [1, 2]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph.calc_dist_and_next();

        assert_eq!(graph.dist.get(0, 1), 1.0);
        assert_eq!(graph.dist.get(1, 2), 1.0);
        assert_eq!(graph.dist.get(0, 0), 0.0);
        assert_eq!(graph.dist.get(2, 2), 0.0);
        assert_eq!(graph.dist.get(0, 2), f64::MAX);

        assert_eq!(graph.next.get(0, 1), 1);
        assert_eq!(graph.next.get(1, 2), 2);
        assert_eq!(graph.next.get(0, 2), usize::MAX);
    }

    #[test]
    fn new_works() {
        //  0 ––––––––––→ 3
        //  │      1      ↑
        //  │             │
        //  │ 0         3 │
        //  │             │
        //  ↓      2      |
        //  1 ––––––––––→ 2

        // edge:       0       1       2       3
        let edges = [[0, 1], [0, 3], [1, 2], [2, 3]];
        let graph = GraphDir::new(&edges).unwrap();

        // check edges
        assert_eq!(
            format!("{}", graph.edges),
            "┌     ┐\n\
             │ 0 1 │\n\
             │ 0 3 │\n\
             │ 1 2 │\n\
             │ 2 3 │\n\
             └     ┘"
        );

        // check weights
        assert_eq!(&graph.weights, &[1.0, 1.0, 1.0, 1.0]);

        // check 'dist'
        assert_eq!(graph.dist.dims(), (4, 4));

        // check 'next'
        assert_eq!(graph.next.dims(), (4, 4));

        // check 'ready_path'
        assert_eq!(graph.ready_path, false);

        // check getters
        assert_eq!(graph.get_nedge(), 4);
        assert_eq!(graph.get_nnode(), 4);
    }

    #[test]
    fn shortest_paths_fw_works_4nodes_no_weights() {
        //  0 ––––––––––→ 3
        //  │      1      ↑
        //  │             │
        //  │ 0         3 │
        //  │             │
        //  ↓      2      |
        //  1 ––––––––––→ 2

        // edge:       0       1       2       3
        let edges = [[0, 1], [0, 3], [1, 2], [2, 3]];
        let mut graph = GraphDir::new(&edges).unwrap();

        // initial 'dist' matrix
        graph.calc_dist_and_next();
        assert_eq!(
            format!("{}", graph.str_mat(false)),
            "┌         ┐\n\
             │ 0 1 ∞ 1 │\n\
             │ ∞ 0 1 ∞ │\n\
             │ ∞ ∞ 0 1 │\n\
             │ ∞ ∞ ∞ 0 │\n\
             └         ┘"
        );

        // call shortest_paths_fw
        graph.shortest_paths_fw();

        // check 'dist'
        assert_eq!(
            format!("{}", graph.str_mat(false)),
            "┌         ┐\n\
             │ 0 1 2 1 │\n\
             │ ∞ 0 1 2 │\n\
             │ ∞ ∞ 0 1 │\n\
             │ ∞ ∞ ∞ 0 │\n\
             └         ┘"
        );

        // check paths
        assert_eq!(graph.path(0, 3).unwrap(), &[0, 3]);
        assert_eq!(graph.path(0, 1).unwrap(), &[0, 1]);
        assert_eq!(graph.path(1, 2).unwrap(), &[1, 2]);
        assert_eq!(graph.path(2, 3).unwrap(), &[2, 3]);
        assert_eq!(graph.path(3, 0).err(), Some("no path found"));
        assert_eq!(graph.path(1, 0).err(), Some("no path found"));
        assert_eq!(graph.path(2, 1).err(), Some("no path found"));
        assert_eq!(graph.path(3, 2).err(), Some("no path found"));
        assert_eq!(graph.path(0, 2).unwrap(), &[0, 1, 2]);
    }

    #[test]
    fn shortest_paths_fw_works_4nodes() {
        //          $10
        //    0 ––––––––––→ 3
        //    │      1      ↑
        //    │             │
        // $5 │ 0         3 │ $1
        //    │             │
        //    ↓      2      |
        //    1 ––––––––––→ 2
        //          $3
        //
        // the weights are indicated by the dollar sign

        // edge:       0       1       2       3
        let edges = [[0, 1], [0, 3], [1, 2], [2, 3]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph
            .set_weight(0, 5.0)
            .set_weight(1, 10.0)
            .set_weight(2, 3.0)
            .set_weight(3, 1.0);

        // initial 'dist' matrix
        graph.calc_dist_and_next();
        assert_eq!(
            format!("{}", graph.str_mat(false)),
            "┌             ┐\n\
             │  0  5  ∞ 10 │\n\
             │  ∞  0  3  ∞ │\n\
             │  ∞  ∞  0  1 │\n\
             │  ∞  ∞  ∞  0 │\n\
             └             ┘"
        );

        // call shortest_paths_fw
        graph.shortest_paths_fw();

        // check 'dist'
        assert_eq!(
            format!("{}", graph.str_mat(false)),
            "┌         ┐\n\
             │ 0 5 8 9 │\n\
             │ ∞ 0 3 4 │\n\
             │ ∞ ∞ 0 1 │\n\
             │ ∞ ∞ ∞ 0 │\n\
             └         ┘"
        );

        // check path
        assert_eq!(graph.path(0, 3).unwrap(), &[0, 1, 2, 3]); // lower cost path with 5+3+1 < 10
        assert_eq!(graph.path(0, 1).unwrap(), &[0, 1]);
        assert_eq!(graph.path(1, 2).unwrap(), &[1, 2]);
        assert_eq!(graph.path(2, 3).unwrap(), &[2, 3]);
        assert_eq!(graph.path(3, 0).err(), Some("no path found"));
        assert_eq!(graph.path(1, 0).err(), Some("no path found"));
        assert_eq!(graph.path(2, 1).err(), Some("no path found"));
        assert_eq!(graph.path(3, 2).err(), Some("no path found"));
        assert_eq!(graph.path(0, 2).unwrap(), &[0, 1, 2]);

        // call shortest_paths_fw again with different weights
        graph.set_weight(3, 13.0);
        graph.shortest_paths_fw();

        // check 'dist'
        assert_eq!(
            format!("{}", graph.str_mat(false)),
            "┌             ┐\n\
             │  0  5  8 10 │\n\
             │  ∞  0  3 16 │\n\
             │  ∞  ∞  0 13 │\n\
             │  ∞  ∞  ∞  0 │\n\
             └             ┘"
        );

        // check path
        assert_eq!(graph.path(0, 3).unwrap(), &[0, 3]);
        assert_eq!(graph.path(0, 1).unwrap(), &[0, 1]);
        assert_eq!(graph.path(1, 2).unwrap(), &[1, 2]);
        assert_eq!(graph.path(2, 3).unwrap(), &[2, 3]);
        assert_eq!(graph.path(3, 0).err(), Some("no path found"));
        assert_eq!(graph.path(1, 0).err(), Some("no path found"));
        assert_eq!(graph.path(2, 1).err(), Some("no path found"));
        assert_eq!(graph.path(3, 2).err(), Some("no path found"));
        assert_eq!(graph.path(0, 2).unwrap(), &[0, 1, 2]);

        if SAVE_FIGURE {
            let coords = vec![vec![0.0, 1.0], vec![0.0, 0.0], vec![1.0, 0.0], vec![1.0, 1.0]];
            graph
                .draw(
                    "/tmp/russell/test_shortest_paths_fw_works_2.svg",
                    &coords,
                    true,
                    true,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                )
                .unwrap();
        }
    }

    #[test]
    fn shortest_paths_fw_works_6nodes() {
        //              $3
        //      4 ––––––––––––––→ 5 .  6
        //      ↑        0        │  `. $4
        //      │                 │    `.
        //      │                 │      `v
        //  $11 │ 1            $7 │ 4      3
        //      │                 │     ,^
        //      │                 │   ,' $9
        //      │    2       3    ↓ ,'  5
        //      1 ←––––– 0 –––––→ 2
        //           $6      $8
        //
        // the weights are indicated by the dollar sign

        // edge:       0       1       2       3       4       5       6
        let edges = [[4, 5], [1, 4], [0, 1], [0, 2], [5, 2], [2, 3], [5, 3]];
        let mut graph = GraphDir::new(&edges).unwrap();
        graph
            .set_weight(0, 3.0)
            .set_weight(1, 11.0)
            .set_weight(2, 6.0)
            .set_weight(3, 8.0)
            .set_weight(4, 7.0)
            .set_weight(5, 9.0)
            .set_weight(6, 4.0);

        // check getters
        assert_eq!(graph.get_nedge(), 7);
        assert_eq!(graph.get_nnode(), 6);

        // initial 'dist' matrix
        graph.calc_dist_and_next();
        assert_eq!(
            format!("{}", graph.str_mat(false)),
            "┌                   ┐\n\
             │  0  6  8  ∞  ∞  ∞ │\n\
             │  ∞  0  ∞  ∞ 11  ∞ │\n\
             │  ∞  ∞  0  9  ∞  ∞ │\n\
             │  ∞  ∞  ∞  0  ∞  ∞ │\n\
             │  ∞  ∞  ∞  ∞  0  3 │\n\
             │  ∞  ∞  7  4  ∞  0 │\n\
             └                   ┘"
        );

        // shortest paths
        graph.shortest_paths_fw();

        // check 'dist'
        assert_eq!(
            format!("{}", graph.str_mat(false)),
            "┌                   ┐\n\
             │  0  6  8 17 17 20 │\n\
             │  ∞  0 21 18 11 14 │\n\
             │  ∞  ∞  0  9  ∞  ∞ │\n\
             │  ∞  ∞  ∞  0  ∞  ∞ │\n\
             │  ∞  ∞ 10  7  0  3 │\n\
             │  ∞  ∞  7  4  ∞  0 │\n\
             └                   ┘"
        );

        // check paths
        assert_eq!(graph.path(0, 3).unwrap(), &[0, 2, 3]);
        assert_eq!(graph.path(4, 3).unwrap(), &[4, 5, 3]);
        assert_eq!(graph.path(0, 2).unwrap(), &[0, 2]);
        assert_eq!(graph.path(0, 5).unwrap(), &[0, 1, 4, 5]);
        assert_eq!(graph.path(2, 4).err(), Some("no path found"));
        assert_eq!(graph.path(1, 0).err(), Some("no path found"));

        if SAVE_FIGURE {
            let coords = vec![
                vec![1.0, 0.0],
                vec![0.0, 0.0],
                vec![2.0, 0.0],
                vec![3.0, 1.0],
                vec![0.0, 2.0],
                vec![2.0, 2.0],
            ];
            let labels_n = HashMap::from([
                (0, "N0".to_string()),
                (1, "N1".to_string()),
                (2, "N2".to_string()),
                (3, "N3".to_string()),
                (4, "N4".to_string()),
                (5, "N5".to_string()),
            ]);
            let labels_e = HashMap::from([
                (0, "E0".to_string()),
                (1, "E1".to_string()),
                (2, "E2".to_string()),
                (3, "E3".to_string()),
                (4, "E4".to_string()),
                (5, "E5".to_string()),
                (6, "E6".to_string()),
            ]);
            graph
                .draw(
                    "/tmp/russell/test_shortest_paths_fw_works_3.svg",
                    &coords,
                    true,
                    true,
                    None,
                    Some(labels_n),
                    Some(labels_e),
                    Some(0.1),
                    Some(0.0),
                    None,
                    Some(400.0),
                )
                .unwrap();
        }
    }

    #[test]
    fn shortest_paths_fw_works_sioux_falls() {
        // read the graph
        let table: HashMap<String, Vec<f64>> = read_table(
            "data/graphs/SiouxFalls.flow",
            Some(&["from", "to", "volume_capacity", "cost"]),
        )
        .unwrap();

        // create the graph
        let from = table.get("from").unwrap();
        let to = table.get("to").unwrap();
        let edges: Vec<_> = from
            .iter()
            .zip(to.iter())
            .map(|(a, b)| vec![*a as usize - 1, *b as usize - 1])
            .collect();
        let mut graph = GraphDir::new(&edges).unwrap();

        // set the weights
        let cost = table.get("cost").unwrap();
        for (e, &c) in cost.iter().enumerate() {
            graph.set_weight(e, c);
        }

        // shortest paths
        graph.shortest_paths_fw();

        // check paths
        assert_eq!(graph.path(0, 20).unwrap(), &[0, 2, 11, 12, 23, 20]);
        assert_eq!(graph.path(2, 21).unwrap(), &[2, 11, 12, 23, 22, 21]);
        assert_eq!(graph.path(9, 15).unwrap(), &[9, 15]);
        assert_eq!(graph.path(10, 11).unwrap(), &[10, 11]);
        assert_eq!(graph.path(3, 20).unwrap(), &[3, 2, 11, 12, 23, 20]);
        assert_eq!(graph.path(8, 10).unwrap(), &[8, 9, 10]);
        assert_eq!(graph.path(11, 21).unwrap(), &[11, 12, 23, 22, 21]);
        assert_eq!(graph.path(5, 16).unwrap(), &[5, 7, 6, 17, 15, 16]);
        assert_eq!(graph.path(9, 11).unwrap(), &[9, 10, 11]);

        if SAVE_FIGURE {
            // define the graph layout data
            let columns = [
                vec![0, 2, 11, 12],
                vec![3, 10, 13, 22, 23],
                vec![4, 8, 9, 14, 21, 20],
                vec![1, 5, 7, 15, 16, 18, 19],
                vec![6, 17],
            ];
            let y_coords = [
                vec![7.0, 6.0, 4.0, 0.0],                // col0
                vec![6.0, 4.0, 2.0, 1.0, 0.0],           // col1
                vec![6.0, 5.0, 4.0, 2.0, 1.0, 0.0],      // col2
                vec![7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 0.0], // col3
                vec![5.0, 4.0],                          // col4
            ];
            let scale_x = 1.8;
            let scale_y = 1.3;

            // create coordinates
            let mut coords = vec![vec![0.0, 0.0]; graph.get_nnode()];
            for (j, col) in columns.iter().enumerate() {
                let x = j as f64 * scale_x;
                for (i, n) in col.iter().enumerate() {
                    coords[*n][0] = x;
                    coords[*n][1] = y_coords[j][i] * scale_y;
                }
            }

            // draw the graph
            graph
                .draw(
                    "/tmp/russell/test_shortest_paths_fw_works_4.svg",
                    &coords,
                    true,
                    true,
                    Some(1),
                    None,
                    None,
                    None,
                    None,
                    None,
                    Some(800.0),
                )
                .unwrap();
        }
    }
}
