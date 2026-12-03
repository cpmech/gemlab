//! Algorithms for computing intersections between non-compatible curves and finite element meshes
//! and embedding the resulting line cells into continuum meshes.
//!
//! # References
//!
//! * Durand, R., Farias, M. M., and Pedroso, D. M. (2015) Computing intersections between
//!   non-compatible curves and finite elements, Computational Mechanics, 56(3):463–475,
//!   <https://doi.org/10.1007/s00466-015-1181-y>
//! * Durand, R., Farias, M. M., Pedroso, D. M., and Meschke, G. (2021) Reinforcing bars modeling
//!   using a rod–solid interface element without the need for mesh compatibility, Finite Elements
//!   in Analysis and Design, 197:103634, <https://doi.org/10.1016/j.finel.2021.103634>

use crate::mesh::{Cell, CellId, CellMarker, GridCells, Mesh, Point, PointId, PointMarker};
use crate::shapes::GeoKind;
use crate::StrError;
use std::fmt;

/// Defines the signature of a generic parametric curve `x = g(s)` with `s ∈ [0, 1]`
pub type CurveFn = Box<dyn Fn(f64) -> Vec<f64> + Send + Sync>;

/// Defines a parametric curve `x = g(s)` with `s ∈ [0, 1]` to be embedded into a mesh
///
/// The polylines are split at their vertices; thus, the generated line cells never span a kink
/// and every vertex of the polyline becomes a node of the generated line cells.
pub enum Curve {
    /// Straight segment from `a` to `b`
    Segment { a: Vec<f64>, b: Vec<f64> },

    /// Polyline through the given points (at least 2 points; at least 3 points if closed)
    ///
    /// If `closed`, the last point is connected back to the first one; thus, the first and the
    /// last generated line cells share the starting point (e.g., closed stirrups).
    Polyline { points: Vec<Vec<f64>>, closed: bool },

    /// Lagrange interpolation through `n ≥ 2` points equally spaced along `s`
    ///
    /// The points are reached at `sᵢ = i / (n - 1)`.
    Lagrange { points: Vec<Vec<f64>> },

    /// Piecewise cubic Bézier path through points on the curve
    ///
    /// The number of points must be `3 k + 1` with `k ≥ 1`. Each group of four consecutive
    /// points `P₀, P₁, P₂, P₃` (sharing the end points) defines a cubic Bézier curve passing
    /// through all four points at `t = 0, 1/3, 2/3, 1`, respectively. The control points are
    /// `Q₀ = P₀`, `Q₁ = (-5 P₀ + 18 P₁ - 9 P₂ + 2 P₃) / 6`, `Q₂ = (2 P₀ - 9 P₁ + 18 P₂ - 5 P₃) / 6`,
    /// and `Q₃ = P₃`.
    BezierPoints { points: Vec<Vec<f64>> },

    /// Piecewise cubic Bézier path given by its control points
    ///
    /// The number of control points must be `3 k + 1` with `k ≥ 1`. The curve passes through
    /// the control points `Q₀, Q₃, Q₆, ...` only.
    BezierControl { points: Vec<Vec<f64>> },

    /// Generic parametric curve `x = g(s)` with `s ∈ [0, 1]` and `len(x) = ndim`
    Function(CurveFn),
}

impl fmt::Debug for Curve {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Curve::Segment { a, b } => write!(f, "Segment {{ a: {:?}, b: {:?} }}", a, b),
            Curve::Polyline { points, closed } => write!(f, "Polyline {{ points: {:?}, closed: {} }}", points, closed),
            Curve::Lagrange { points } => write!(f, "Lagrange {{ points: {:?} }}", points),
            Curve::BezierPoints { points } => write!(f, "BezierPoints {{ points: {:?} }}", points),
            Curve::BezierControl { points } => write!(f, "BezierControl {{ points: {:?} }}", points),
            Curve::Function(_) => write!(f, "Function"),
        }
    }
}

impl Curve {
    /// Returns the number of smooth pieces of the curve
    ///
    /// A polyline with `n` points has `n - 1` pieces (`n` pieces if closed); the other curves have one piece.
    pub fn npiece(&self) -> usize {
        match self {
            Curve::Polyline { points, closed } => {
                if *closed {
                    points.len()
                } else {
                    usize::max(points.len(), 1) - 1
                }
            }
            _ => 1,
        }
    }

    /// Validates the curve definition against the space dimension
    pub fn validate(&self, ndim: usize) -> Result<(), StrError> {
        let check_points = |points: &[Vec<f64>]| -> Result<(), StrError> {
            for p in points {
                if p.len() != ndim {
                    return Err("all points of the curve must have ndim coordinates");
                }
            }
            Ok(())
        };
        match self {
            Curve::Segment { a, b } => {
                check_points(&[a.clone(), b.clone()])?;
                let len2: f64 = (0..ndim).map(|i| (b[i] - a[i]) * (b[i] - a[i])).sum();
                if len2 == 0.0 {
                    return Err("the segment must have a non-zero length");
                }
                Ok(())
            }
            Curve::Polyline { points, closed } => {
                if points.len() < 2 {
                    return Err("the polyline must have at least 2 points");
                }
                if *closed && points.len() < 3 {
                    return Err("the closed polyline must have at least 3 points");
                }
                check_points(points)?;
                for i in 0..points.len() - 1 {
                    if squared_distance(&points[i], &points[i + 1]) <= 1e-30 {
                        return Err("the polyline has coinciding consecutive points");
                    }
                }
                if *closed && squared_distance(&points[points.len() - 1], &points[0]) <= 1e-30 {
                    return Err("the closed polyline must not end at its first point");
                }
                Ok(())
            }
            Curve::Lagrange { points } => {
                if points.len() < 2 {
                    return Err("the Lagrange curve must have at least 2 points");
                }
                check_points(points)
            }
            Curve::BezierPoints { points } | Curve::BezierControl { points } => {
                if points.len() < 4 || (points.len() - 1) % 3 != 0 {
                    return Err("the number of points of the Bézier path must be 3 k + 1 with k ≥ 1");
                }
                check_points(points)
            }
            Curve::Function(g) => {
                for s in [0.0, 0.5, 1.0] {
                    if g(s).len() != ndim {
                        return Err("the curve function must return ndim coordinates");
                    }
                }
                Ok(())
            }
        }
    }

    /// Evaluates a point on a piece of the curve
    ///
    /// # Input
    ///
    /// * `piece` -- the index of the piece (see [Curve::npiece])
    /// * `t` -- the parametric coordinate along the piece, `t ∈ [0, 1]`
    ///
    /// # Panics
    ///
    /// A panic will occur if the curve is invalid (see [Curve::validate]) or `piece` is out of bounds.
    pub fn eval_piece(&self, piece: usize, t: f64) -> Vec<f64> {
        match self {
            Curve::Segment { a, b } => linear(a, b, t),
            Curve::Polyline { points, .. } => {
                let n = points.len();
                linear(&points[piece], &points[(piece + 1) % n], t)
            }
            Curve::Lagrange { points } => {
                let n = points.len();
                let ndim = points[0].len();
                let mut x = vec![0.0; ndim];
                for i in 0..n {
                    let si = (i as f64) / ((n - 1) as f64);
                    let mut li = 1.0;
                    for j in 0..n {
                        if j != i {
                            let sj = (j as f64) / ((n - 1) as f64);
                            li *= (t - sj) / (si - sj);
                        }
                    }
                    for k in 0..ndim {
                        x[k] += li * points[i][k];
                    }
                }
                x
            }
            Curve::BezierPoints { points } => bezier_path(points, t, false),
            Curve::BezierControl { points } => bezier_path(points, t, true),
            Curve::Function(g) => g(t),
        }
    }

    /// Evaluates a point on the curve
    ///
    /// For polylines with `m` pieces, the global coordinate `s` maps to the piece `p = ⌊s m⌋`
    /// with local coordinate `t = s m - p`. For the other curves, `t = s`.
    ///
    /// # Panics
    ///
    /// A panic will occur if the curve is invalid (see [Curve::validate]).
    pub fn eval(&self, s: f64) -> Vec<f64> {
        let (piece, t) = self.piece_and_local(s);
        self.eval_piece(piece, t)
    }

    /// Converts the global coordinate `s` into the piece index and the local coordinate `t`
    fn piece_and_local(&self, s: f64) -> (usize, f64) {
        let m = self.npiece();
        let ms = s * (m as f64);
        let piece = usize::min(f64::max(ms.floor(), 0.0) as usize, m - 1);
        (piece, ms - (piece as f64))
    }

    /// Converts the piece index and the local coordinate `t` into the global coordinate `s`
    fn global(&self, piece: usize, t: f64) -> f64 {
        ((piece as f64) + t) / (self.npiece() as f64)
    }
}

/// Holds options for the computation of intersections between curves and cells
///
/// # References
///
/// * Durand, R., Farias, M. M., and Pedroso, D. M. (2015) Computing intersections between
///   non-compatible curves and finite elements, Computational Mechanics, 56(3):463–475,
///   <https://doi.org/10.1007/s00466-015-1181-y>
/// * Durand, R., Farias, M. M., Pedroso, D. M., and Meschke, G. (2021) Reinforcing bars modeling
///   using a rod–solid interface element without the need for mesh compatibility, Finite Elements
///   in Analysis and Design, 197:103634, <https://doi.org/10.1016/j.finel.2021.103634>
#[derive(Clone, Copy, Debug)]
pub struct IntersectCurveOptions {
    /// Kind of the generated line cells: Lin2, Lin3, Lin4, or Lin5 (default = Lin2)
    pub kind: GeoKind,

    /// Marker of the generated line cells (default = -1)
    pub marker: CellMarker,

    /// Marker of the point at the beginning of the curve (default = 0)
    pub start_marker: PointMarker,

    /// Marker of the point at the end of the curve (default = 0)
    pub end_marker: PointMarker,

    /// Tolerance `ε_c` on the boundary function: a point is inside a cell if `f(ξ) > -ε_c` (default = 1e-7)
    pub tol_boundary: f64,

    /// Tolerance `ε_b` of the bisection method, as a ratio of the curve parameter (default = 1e-7)
    pub tol_bisection: f64,

    /// Parametric increment `ε` to step into the next cell after an intersection (default = 1e-4)
    ///
    /// This increment is also the smallest parametric length of the last segment: the end of
    /// the curve is reached when the intersection parameter exceeds `1 - ε`.
    pub epsilon: f64,

    /// Parametric step `λ` of the march that finds the first exit from the current cell (default = Some(1e-2))
    ///
    /// The march walks along the curve with increments `λ` until a point outside the current
    /// cell is found; then, the bisection runs between the current point and the exit point.
    /// Thus, all crossings producing segments with parametric length greater than `λ` are found,
    /// even if the curve enters and leaves the same cell several times. With `None`, the
    /// bisection runs over the whole remaining curve, as in the original algorithm without
    /// step control, and may miss multiple crossings.
    pub lambda: Option<f64>,

    /// Relaxation `r` of the bisection step, `Δs ← (0.5 + r) Δs` (default = 1e-7)
    ///
    /// A small positive value lets the trial point reach the ends of the search interval.
    /// With zero, the original bisection method is recovered.
    pub relax: f64,

    /// Tolerance to merge the end points of curves embedded in the same call (default = 1e-8)
    ///
    /// The end points of a curve are merged with the end points of previously embedded curves
    /// if their distance is smaller than this tolerance. Points of the original mesh are never
    /// merged with points of the curves because the line cells are non-compatible with the mesh.
    pub tol_merge: f64,

    /// Records all trial points of the bisection method (default = false)
    pub record_trials: bool,
}

impl IntersectCurveOptions {
    /// Allocates a new instance with default values
    pub fn new() -> Self {
        IntersectCurveOptions {
            kind: GeoKind::Lin2,
            marker: -1,
            start_marker: 0,
            end_marker: 0,
            tol_boundary: 1e-7,
            tol_bisection: 1e-7,
            epsilon: 1e-4,
            lambda: Some(1e-2),
            relax: 1e-7,
            tol_merge: 1e-8,
            record_trials: false,
        }
    }

    /// Validates the options
    pub fn validate(&self) -> Result<(), StrError> {
        if !self.kind.is_lin() {
            return Err("the kind of the generated cells must be Lin2, Lin3, Lin4, or Lin5");
        }
        if self.tol_boundary < 0.0 {
            return Err("tol_boundary must be ≥ 0.0");
        }
        if self.tol_bisection <= 0.0 {
            return Err("tol_bisection must be > 0.0");
        }
        if self.epsilon <= self.tol_bisection || self.epsilon >= 0.5 {
            return Err("epsilon must satisfy tol_bisection < epsilon < 0.5");
        }
        if let Some(lambda) = self.lambda {
            if lambda <= 0.0 || lambda > 1.0 {
                return Err("lambda must be in (0.0, 1.0]");
            }
        }
        // The geometric bisection only needs q = 0.5 + relax < 1. With the trial parameter clamped to the
        // known-interior bracket, every relax in [0.0, 0.5) is safe; tightening the bound would be an
        // unjustified restriction.
        if self.relax < 0.0 || self.relax >= 0.5 {
            return Err("relax must be in [0.0, 0.5)");
        }
        if self.tol_merge < 0.0 {
            return Err("tol_merge must be ≥ 0.0");
        }
        Ok(())
    }
}

impl Default for IntersectCurveOptions {
    fn default() -> Self {
        Self::new()
    }
}

/// Holds a piece of a curve crossing a single cell
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveSegment {
    /// The index of the piece of the curve (see [Curve::npiece])
    pub piece: usize,

    /// The cell crossed by this segment
    pub solid_cell_id: CellId,

    /// The local parametric coordinate along the piece at the beginning of the segment
    pub t_start: f64,

    /// The local parametric coordinate along the piece at the end of the segment
    pub t_end: f64,
}

/// Holds a trial point of the bisection method
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BisectionTrial {
    /// The index of the piece of the curve
    pub piece: usize,

    /// The cell being tested
    pub cell_id: CellId,

    /// The local parametric coordinate of the trial point
    pub t: f64,

    /// The boundary function value (NaN if the point is far from the cell)
    pub f: f64,
}

/// Holds the results of the intersection between a curve and the cells of a mesh
#[derive(Clone, Debug)]
pub struct CurveIntersection {
    /// The segments of the curve, in order along the curve, each crossing a single cell
    pub segments: Vec<CurveSegment>,

    /// The cumulated number of iterations of the bisection method
    pub n_bisection: usize,

    /// The cumulated number of points tested by the march with step `λ`
    pub n_march: usize,

    /// All trial points of the bisection method (if requested)
    pub trials: Vec<BisectionTrial>,
}

/// Holds a line cell generated by embedding a curve into a mesh
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EmbeddedCurveSegment {
    /// The index of the curve in the input slice
    pub curve: usize,

    /// The generated line cell
    pub rod_cell_id: CellId,

    /// The cell of the original mesh containing the line cell
    pub solid_cell_id: CellId,

    /// The global parametric coordinate of the curve at the beginning of the line cell
    pub s_start: f64,

    /// The global parametric coordinate of the curve at the end of the line cell
    pub s_end: f64,
}

/// Computes all intersections between a curve and the continuum cells of a mesh
///
/// This function implements the intersection algorithm of Durand, Farias, and Pedroso (2015).
/// A point `x = g(s)` is inside a cell if the boundary function evaluated at the reference
/// coordinates `ξ(x)` satisfies `f(ξ) > -ε_c`. Starting from the cell containing `g(ε)`, the
/// algorithm finds the exit from the current cell by a bisection method with a fixed number of
/// iterations, `n = ⌊log₂(Δs / ε_b)⌋ + 1`, records the segment, steps into the next cell at
/// `s + ε` (or `s + 2 ε` when the curve grazes a vertex or an edge), and repeats until the end
/// of the curve. An optional march with step `λ` brackets the first exit from the current cell
/// so that curves entering and leaving the same cell several times are handled.
///
/// The cells with `geo_ndim < space_ndim` (e.g., line cells) are ignored by [GridCells].
///
/// # Input
///
/// * `grid` -- the grid of cells of the mesh
/// * `curve` -- the curve
/// * `opts` -- the options
///
/// # References
///
/// * Durand, R., Farias, M. M., and Pedroso, D. M. (2015) Computing intersections between
///   non-compatible curves and finite elements, Computational Mechanics, 56(3):463–475,
///   <https://doi.org/10.1007/s00466-015-1181-y>
/// * Durand, R., Farias, M. M., Pedroso, D. M., and Meschke, G. (2021) Reinforcing bars modeling
///   using a rod–solid interface element without the need for mesh compatibility, Finite Elements
///   in Analysis and Design, 197:103634, <https://doi.org/10.1016/j.finel.2021.103634>
pub fn intersect_curve(
    grid: &GridCells,
    curve: &Curve,
    opts: &IntersectCurveOptions,
) -> Result<CurveIntersection, StrError> {
    opts.validate()?;
    curve.validate(grid.ndim())?;
    let mut res = CurveIntersection {
        segments: Vec::new(),
        n_bisection: 0,
        n_march: 0,
        trials: Vec::new(),
    };
    for piece in 0..curve.npiece() {
        intersect_piece(grid, curve, piece, opts, &mut res)?;
    }
    Ok(res)
}

/// Computes the intersections of a single smooth piece of a curve
fn intersect_piece(
    grid: &GridCells,
    curve: &Curve,
    piece: usize,
    opts: &IntersectCurveOptions,
    res: &mut CurveIntersection,
) -> Result<(), StrError> {
    // constants
    let eps = opts.epsilon;
    let tol_b = opts.tol_bisection;
    let tol_c = opts.tol_boundary;
    let max_nseg = 100 * ((1.0 / eps) as usize + 1);

    // auxiliary
    let mut ksi_or_zeta = [0.0; 4];
    let g = |t: f64| curve.eval_piece(piece, t);
    let boundary_value = |ksi_or_zeta: &mut [f64], cell_id: CellId, t: f64| -> f64 {
        grid.boundary_value(ksi_or_zeta, &g(t), cell_id).unwrap_or(f64::NAN)
    };
    let find = |ksi_or_zeta: &mut [f64], t: f64, excluded: Option<CellId>| -> Option<CellId> {
        // the grid's own tolerance may differ from the options, so the explicit tolerance is required
        grid.search_excluding_with_tol(ksi_or_zeta, &g(t), excluded, tol_c)
            .unwrap_or(None)
    };

    // find the first crossed cell
    let mut curr = match find(&mut ksi_or_zeta, eps, None) {
        Some(cell_id) => cell_id,
        None => return Err("cannot find the cell containing the beginning of the curve"),
    };

    // march along the curve
    let mut t = 0.0; // the trial point
    let mut t_prev = 0.0; // the previous intersection
    let mut nseg = 0;
    loop {
        // start of the known-interior bracket
        let t_lo = t_prev;

        // default search interval
        let mut step = 0.5 * (1.0 - t);

        // find the first exit from the current cell
        if let Some(lambda) = opts.lambda {
            let mut t_march = t;
            loop {
                t_march += lambda;
                if t_march > 1.0 {
                    break;
                }
                res.n_march += 1;
                let f = boundary_value(&mut ksi_or_zeta, curr, t_march);
                if f.is_nan() || f <= -tol_c {
                    step = 0.5 * (t_march - t);
                    break;
                }
            }
        }

        // bisection
        t += step;
        let n = if step > tol_b {
            f64::log2(step / tol_b) as usize + 1
        } else {
            1
        };
        for _ in 0..n {
            let f = boundary_value(&mut ksi_or_zeta, curr, t);
            if opts.record_trials {
                res.trials.push(BisectionTrial {
                    piece,
                    cell_id: curr,
                    t,
                    f,
                });
            }
            step *= 0.5 + opts.relax;
            if f > -tol_c {
                t += step; // forward
            } else {
                t -= step; // backward
            }
            if t > 1.0 {
                t = 1.0;
            }
            if t < t_lo {
                t = t_lo;
            }
            res.n_bisection += 1;
        }

        // record the segment
        let end_reached = t > 1.0 - eps;
        let t_end = if end_reached { 1.0 } else { t };
        res.segments.push(CurveSegment {
            piece,
            solid_cell_id: curr,
            t_start: t_prev,
            t_end,
        });
        if end_reached {
            return Ok(());
        }
        nseg += 1;
        if nseg > max_nseg {
            return Err("the number of segments exceeds the limit (check the curve and tolerances)");
        }

        // find the next cell; try again with a double step if the curve grazes a vertex or an edge
        let mut t_next = f64::min(t + eps, 1.0);
        let mut next = find(&mut ksi_or_zeta, t_next, Some(curr));
        if next.is_none() {
            t_next = f64::min(t + 2.0 * eps, 1.0);
            next = find(&mut ksi_or_zeta, t_next, Some(curr));
        }
        curr = match next {
            Some(cell_id) => cell_id,
            None => return Err("cannot find the next cell crossed by the curve (the curve may leave the mesh)"),
        };
        t_prev = t;
        t = t_next;
    }
}

/// Embeds curves into a mesh by adding non-compatible line cells
///
/// The curves are intersected with the continuum cells of the mesh (see [intersect_curve]), and
/// one line cell (Lin2, Lin3, Lin4, or Lin5) is appended to the mesh for every segment of curve
/// crossing a cell. Consecutive line cells share their end points; the intersection points are
/// new points of the mesh, never merged with the points of the original cells. The interior
/// nodes of Lin3, Lin4, and Lin5 cells are placed on the curve at the corresponding parametric
/// coordinates (e.g., the Lin3 middle node is at `g((s₀ + s₁) / 2)`).
///
/// The end points of the curve are located exactly at `g(0)` and `g(1)`. The end points of a
/// curve are merged with the end points of the previously embedded curves (in the same call) if
/// their distance is smaller than `opts.tol_merge`.
///
/// # Input
///
/// * `mesh` -- the mesh; the new points and cells are appended to it
/// * `curves` -- the curves
/// * `opts` -- the options
///
/// # Output
///
/// Returns the list of generated line cells, with the containing cell of the original mesh.
///
/// # References
///
/// * Durand, R., Farias, M. M., and Pedroso, D. M. (2015) Computing intersections between
///   non-compatible curves and finite elements, Computational Mechanics, 56(3):463–475,
///   <https://doi.org/10.1007/s00466-015-1181-y>
/// * Durand, R., Farias, M. M., Pedroso, D. M., and Meschke, G. (2021) Reinforcing bars modeling
///   using a rod–solid interface element without the need for mesh compatibility, Finite Elements
///   in Analysis and Design, 197:103634, <https://doi.org/10.1016/j.finel.2021.103634>
///
/// # Examples
///
/// ```
/// use gemlab::mesh::Samples;
/// use gemlab::prelude::*;
/// use gemlab::StrError;
///
/// fn main() -> Result<(), StrError> {
///     //  3-----------2-----------5
///     //  |           |           |
///     //  |  *======= | ======*   |   * a straight rod
///     //  |           |           |
///     //  0-----------1-----------4
///     let mut mesh = Samples::two_qua4();
///     let curve = Curve::Segment { a: vec![0.25, 0.5], b: vec![1.75, 0.5] };
///     let opts = IntersectCurveOptions::new();
///     let segments = embed_curves(&mut mesh, &[curve], &opts)?;
///     assert_eq!(segments.len(), 2);
///     assert_eq!(segments[0].solid_cell_id, 0);
///     assert_eq!(segments[1].solid_cell_id, 1);
///     let rod = &mesh.cells[segments[0].rod_cell_id];
///     assert_eq!(rod.kind, GeoKind::Lin2);
///     let x = &mesh.points[rod.points[1]].coords;
///     assert!(f64::abs(x[0] - 1.0) < 1e-6);
///     Ok(())
/// }
/// ```
pub fn embed_curves(
    mesh: &mut Mesh,
    curves: &[Curve],
    opts: &IntersectCurveOptions,
) -> Result<Vec<EmbeddedCurveSegment>, StrError> {
    opts.validate()?;
    for curve in curves {
        curve.validate(mesh.ndim)?;
    }

    // compute all intersections with the original mesh
    let intersections = {
        let mut grid = GridCells::new(mesh, None, None, None, None)?;
        grid.set_boundary_tol(opts.tol_boundary)?;
        let mut intersections = Vec::with_capacity(curves.len());
        for curve in curves {
            intersections.push(intersect_curve(&grid, curve, opts)?);
        }
        intersections
    };

    // append points and cells
    let kind = opts.kind;
    let nnode = kind.nnode();
    let mut end_points: Vec<PointId> = Vec::new();
    let mut results = Vec::new();
    for (c, (curve, intersection)) in curves.iter().zip(intersections.iter()).enumerate() {
        let npiece = curve.npiece();
        let closed = match curve {
            Curve::Polyline { closed, .. } => *closed,
            Curve::Segment { .. } => false,
            _ => squared_distance(&curve.eval(0.0), &curve.eval(1.0)) <= opts.tol_merge * opts.tol_merge,
        };
        let nseg = intersection.segments.len();
        if closed && nseg < 2 {
            return Err("a closed curve inside a single cell requires at least two segments \
                        (refine the mesh or split the curve)");
        }
        let mut first_point: Option<PointId> = None;
        let mut prev_point: Option<PointId> = None;
        for (k, seg) in intersection.segments.iter().enumerate() {
            // first node
            let p0 = match prev_point {
                Some(id) => id,
                None => {
                    let x = curve.eval_piece(seg.piece, seg.t_start);
                    let id = add_end_point(mesh, &mut end_points, x, opts.start_marker, opts.tol_merge);
                    first_point = Some(id);
                    id
                }
            };

            // second node
            let last = k == nseg - 1;
            let p1 = if last && closed {
                first_point.unwrap() // cannot fail because the first segment sets it
            } else if last {
                let x = curve.eval_piece(seg.piece, seg.t_end);
                add_end_point(mesh, &mut end_points, x, opts.end_marker, opts.tol_merge)
            } else {
                add_point(mesh, curve.eval_piece(seg.piece, seg.t_end), 0)
            };
            if p0 == p1 && !(last && closed) {
                return Err("the curve segment has coinciding end points (check tol_merge)");
            }

            // interior nodes
            let mut points = vec![p0, p1];
            for m in 2..nnode {
                let r = kind.reference_coords(m)[0];
                let t = seg.t_start + 0.5 * (r + 1.0) * (seg.t_end - seg.t_start);
                points.push(add_point(mesh, curve.eval_piece(seg.piece, t), 0));
            }

            // line cell
            let rod_cell_id = mesh.cells.len();
            mesh.cells.push(Cell {
                id: rod_cell_id,
                marker: opts.marker,
                kind,
                points,
            });
            results.push(EmbeddedCurveSegment {
                curve: c,
                rod_cell_id,
                solid_cell_id: seg.solid_cell_id,
                s_start: curve.global(seg.piece, seg.t_start),
                s_end: curve.global(seg.piece, seg.t_end),
            });
            prev_point = Some(p1);
        }
        debug_assert!(intersection.segments.last().map(|s| s.piece) == Some(npiece - 1));
    }
    Ok(results)
}

/// Appends a new point to the mesh
fn add_point(mesh: &mut Mesh, coords: Vec<f64>, marker: PointMarker) -> PointId {
    let id = mesh.points.len();
    mesh.points.push(Point { id, marker, coords });
    id
}

/// Appends a new end point to the mesh or returns an existing end point at the same location
fn add_end_point(
    mesh: &mut Mesh,
    end_points: &mut Vec<PointId>,
    coords: Vec<f64>,
    marker: PointMarker,
    tol_merge: f64,
) -> PointId {
    for &id in end_points.iter() {
        let dist: f64 = mesh.points[id]
            .coords
            .iter()
            .zip(coords.iter())
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<f64>()
            .sqrt();
        if dist < tol_merge {
            if marker != 0 {
                mesh.points[id].marker = marker;
            }
            return id;
        }
    }
    let id = add_point(mesh, coords, marker);
    end_points.push(id);
    id
}

/// Computes a point on the straight segment from `a` to `b`
fn linear(a: &[f64], b: &[f64], t: f64) -> Vec<f64> {
    a.iter().zip(b.iter()).map(|(xa, xb)| (1.0 - t) * xa + t * xb).collect()
}

/// Computes the squared distance between two points
fn squared_distance(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(xa, xb)| (xa - xb) * (xa - xb)).sum()
}

/// Computes a point on a piecewise cubic Bézier path
///
/// If `control`, the points are the control points; otherwise, the points are on the curve.
fn bezier_path(points: &[Vec<f64>], s: f64, control: bool) -> Vec<f64> {
    let ndim = points[0].len();
    let nb = (points.len() - 1) / 3; // number of Bézier curves
    let ds = 1.0 / (nb as f64);
    let ib = usize::min(f64::max((s / ds).floor(), 0.0) as usize, nb - 1);
    let t = (s - (ib as f64) * ds) / ds;
    let k = 3 * ib;
    let (p0, p1, p2, p3) = (&points[k], &points[k + 1], &points[k + 2], &points[k + 3]);
    let mut x = vec![0.0; ndim];
    for j in 0..ndim {
        let (q0, q1, q2, q3) = if control {
            (p0[j], p1[j], p2[j], p3[j])
        } else {
            (
                p0[j],
                (-5.0 * p0[j] + 18.0 * p1[j] - 9.0 * p2[j] + 2.0 * p3[j]) / 6.0,
                (2.0 * p0[j] - 9.0 * p1[j] + 18.0 * p2[j] - 5.0 * p3[j]) / 6.0,
                p3[j],
            )
        };
        let u = 1.0 - t;
        x[j] = u * u * u * q0 + 3.0 * u * u * t * q1 + 3.0 * u * t * t * q2 + t * t * t * q3;
    }
    x
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use super::{embed_curves, intersect_curve, Curve, IntersectCurveOptions};
    use crate::mesh::{Cell, GridCells, Mesh, Point, Samples, Structured, Unstructured, GRID_CELLS_BOUNDARY_TOL};
    use crate::shapes::GeoKind;
    use russell_lab::math::PI;
    use russell_lab::{approx_eq, array_approx_eq};
    use russell_tensor::Tensor1;
    use serial_test::serial; // because the trigen/tetgen C libraries are not thread-safe

    /// Returns the mesh of the first example of Durand, Farias, and Pedroso (2015)
    ///
    /// ```text
    /// 5.0  5-------6-------7-----------8-----------9
    ///      |       |       |           |           |
    ///      |  [0]  |  [1]  |    [2]    |    [3]    |
    ///      |       |       |           |           |
    /// 0.0  0-------1-------2-----------3-----------4
    ///     0.0     5.0    10.0        16.0        22.0
    /// ```
    fn four_qua4() -> Mesh {
        let xx = [0.0, 5.0, 10.0, 16.0, 22.0];
        let mut points = Vec::new();
        for (j, y) in [0.0, 5.0].iter().enumerate() {
            for (i, x) in xx.iter().enumerate() {
                points.push(Point {
                    id: i + 5 * j,
                    marker: 0,
                    coords: vec![*x, *y],
                });
            }
        }
        let cells = (0..4)
            .map(|e| Cell {
                id: e,
                marker: 1,
                kind: GeoKind::Qua4,
                points: vec![e, e + 1, e + 6, e + 5],
            })
            .collect();
        Mesh {
            ndim: 2,
            points,
            cells,
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        }
    }

    /// Returns a structured mesh of nx by ny square Qua4 cells with side length l
    fn grid_qua4(nx: usize, ny: usize, l: f64) -> Mesh {
        let mut points = Vec::new();
        for j in 0..(ny + 1) {
            for i in 0..(nx + 1) {
                let id = points.len();
                points.push(Point {
                    id,
                    marker: 0,
                    coords: vec![(i as f64) * l, (j as f64) * l],
                });
            }
        }
        let mut cells = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let a = i + j * (nx + 1);
                cells.push(Cell {
                    id: cells.len(),
                    marker: 1,
                    kind: GeoKind::Qua4,
                    points: vec![a, a + 1, a + nx + 2, a + nx + 1],
                });
            }
        }
        Mesh {
            ndim: 2,
            points,
            cells,
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        }
    }

    /// Checks the consistency of the segments of a curve
    ///
    /// 1. The segments are contiguous and cover the whole curve
    /// 2. Points sampled strictly within each segment are inside the host cell
    /// 3. The interior intersection points are on (or near) the boundary of both neighboring host cells
    fn check_segments(mesh: &Mesh, curve: &Curve, opts: &IntersectCurveOptions) -> usize {
        let mut grid = GridCells::new(mesh, None, None, None, None).unwrap();
        grid.set_boundary_tol(opts.tol_boundary).unwrap();
        let res = intersect_curve(&grid, curve, opts).unwrap();
        let mut ksi = [0.0; 4];
        let segs = &res.segments;
        assert!(!segs.is_empty());
        for (k, seg) in segs.iter().enumerate() {
            assert!(seg.t_end > seg.t_start);
            // contiguity
            if k == 0 || segs[k - 1].piece != seg.piece {
                assert_eq!(seg.t_start, 0.0);
            } else {
                assert_eq!(seg.t_start, segs[k - 1].t_end);
            }
            if k == segs.len() - 1 || segs[k + 1].piece != seg.piece {
                assert_eq!(seg.t_end, 1.0);
            }
            // interior points are inside the host cell (with a margin of epsilon near the ends)
            let len = seg.t_end - seg.t_start;
            if len > 4.0 * opts.epsilon {
                for i in 1..10 {
                    let t = seg.t_start + 2.0 * opts.epsilon + (len - 4.0 * opts.epsilon) * (i as f64) / 10.0;
                    let x = curve.eval_piece(seg.piece, t);
                    let f = grid.boundary_value(&mut ksi, &x, seg.solid_cell_id).unwrap();
                    assert!(
                        f > -1e-6,
                        "point at t = {} must be inside cell {} (f = {})",
                        t,
                        seg.solid_cell_id,
                        f
                    );
                }
            }
            // intersection points are on the boundary of the previous cell (bisection precision) and
            // near the boundary of the next cell (the next cell is found at t + ε; thus, a corner of
            // a cell crossed over a parametric length smaller than ε may be skipped)
            if k > 0 && segs[k - 1].piece == seg.piece {
                let x = curve.eval_piece(seg.piece, seg.t_start);
                let f = grid.boundary_value(&mut ksi, &x, segs[k - 1].solid_cell_id).unwrap();
                assert!(
                    f.abs() < 1e-5,
                    "intersection must be on the boundary of the previous cell (f = {})",
                    f
                );
                let f = grid.boundary_value(&mut ksi, &x, seg.solid_cell_id).unwrap();
                assert!(
                    f.abs() < 1e-2,
                    "intersection must be near the boundary of the next cell (f = {})",
                    f
                );
            }
        }
        segs.len()
    }

    #[test]
    fn options_and_curves_are_validated() {
        let mut opts = IntersectCurveOptions::default();
        assert_eq!(opts.validate(), Ok(()));
        opts.kind = GeoKind::Tri3;
        assert_eq!(
            opts.validate().err(),
            Some("the kind of the generated cells must be Lin2, Lin3, Lin4, or Lin5")
        );
        let mut opts = IntersectCurveOptions::new();
        opts.tol_boundary = -1.0;
        assert_eq!(opts.validate().err(), Some("tol_boundary must be ≥ 0.0"));
        let mut opts = IntersectCurveOptions::new();
        opts.tol_bisection = 0.0;
        assert_eq!(opts.validate().err(), Some("tol_bisection must be > 0.0"));
        let mut opts = IntersectCurveOptions::new();
        opts.epsilon = 1e-8;
        assert_eq!(
            opts.validate().err(),
            Some("epsilon must satisfy tol_bisection < epsilon < 0.5")
        );
        let mut opts = IntersectCurveOptions::new();
        opts.lambda = Some(0.0);
        assert_eq!(opts.validate().err(), Some("lambda must be in (0.0, 1.0]"));
        let mut opts = IntersectCurveOptions::new();
        opts.relax = 0.5;
        assert_eq!(opts.validate().err(), Some("relax must be in [0.0, 0.5)"));
        let mut opts = IntersectCurveOptions::new();
        opts.tol_merge = -1.0;
        assert_eq!(opts.validate().err(), Some("tol_merge must be ≥ 0.0"));

        let p2 = vec![vec![0.0, 0.0], vec![1.0, 0.0]];
        assert_eq!(
            Curve::Segment {
                a: vec![0.0],
                b: vec![1.0, 0.0]
            }
            .validate(2)
            .err(),
            Some("all points of the curve must have ndim coordinates")
        );
        assert_eq!(
            Curve::Segment {
                a: vec![1.0, 0.0],
                b: vec![1.0, 0.0]
            }
            .validate(2)
            .err(),
            Some("the segment must have a non-zero length")
        );
        assert_eq!(
            Curve::Polyline {
                points: vec![vec![0.0, 0.0]],
                closed: false
            }
            .validate(2)
            .err(),
            Some("the polyline must have at least 2 points")
        );
        assert_eq!(
            Curve::Polyline {
                points: p2.clone(),
                closed: true
            }
            .validate(2)
            .err(),
            Some("the closed polyline must have at least 3 points")
        );
        assert_eq!(
            Curve::Lagrange {
                points: vec![vec![0.0, 0.0]]
            }
            .validate(2)
            .err(),
            Some("the Lagrange curve must have at least 2 points")
        );
        assert_eq!(
            Curve::BezierPoints { points: p2.clone() }.validate(2).err(),
            Some("the number of points of the Bézier path must be 3 k + 1 with k ≥ 1")
        );
        assert_eq!(
            Curve::BezierControl {
                points: vec![p2[0].clone(); 5]
            }
            .validate(2)
            .err(),
            Some("the number of points of the Bézier path must be 3 k + 1 with k ≥ 1")
        );
        assert_eq!(
            Curve::Function(Box::new(|_| vec![0.0])).validate(2).err(),
            Some("the curve function must return ndim coordinates")
        );
        assert_eq!(
            Curve::Lagrange { points: p2.clone() }.validate(3).err(),
            Some("all points of the curve must have ndim coordinates")
        );
        assert_eq!(
            Curve::Polyline {
                points: p2.clone(),
                closed: false
            }
            .validate(2),
            Ok(())
        );
        assert_eq!(Curve::Function(Box::new(|s| vec![s, s])).validate(2), Ok(()));
    }

    #[test]
    fn curves_are_evaluated_correctly() {
        // segment
        let c = Curve::Segment {
            a: vec![1.0, 4.0],
            b: vec![21.0, 1.0],
        };
        assert_eq!(c.npiece(), 1);
        array_approx_eq(&c.eval(0.2), &[5.0, 3.4], 1e-15);

        // polyline
        let pts = vec![vec![0.0, 0.0], vec![1.0, 0.0], vec![1.0, 1.0]];
        let c = Curve::Polyline {
            points: pts.clone(),
            closed: false,
        };
        assert_eq!(c.npiece(), 2);
        array_approx_eq(&c.eval(0.25), &[0.5, 0.0], 1e-15);
        array_approx_eq(&c.eval(0.75), &[1.0, 0.5], 1e-15);
        array_approx_eq(&c.eval(1.0), &[1.0, 1.0], 1e-15);
        let c = Curve::Polyline {
            points: pts.clone(),
            closed: true,
        };
        assert_eq!(c.npiece(), 3);
        array_approx_eq(&c.eval(5.0 / 6.0), &[0.5, 0.5], 1e-15);
        array_approx_eq(&c.eval(1.0), &[0.0, 0.0], 1e-15);
        assert_eq!(c.global(2, 0.5), 5.0 / 6.0);

        // Lagrange: passes through the points at s = i/(n-1)
        let pts = vec![vec![0.0, 0.0], vec![1.0, 2.0], vec![2.0, -1.0], vec![3.0, 0.5]];
        let c = Curve::Lagrange { points: pts.clone() };
        for (i, p) in pts.iter().enumerate() {
            array_approx_eq(&c.eval((i as f64) / 3.0), p, 1e-14);
        }

        // Bézier path through points: passes through all points at s = i/(3 nb)
        let pts = vec![
            vec![0.0, 0.0],
            vec![1.0, 1.0],
            vec![2.0, 1.5],
            vec![3.0, 1.0],
            vec![4.0, 0.0],
            vec![5.0, -1.0],
            vec![6.0, 0.0],
        ];
        let c = Curve::BezierPoints { points: pts.clone() };
        for (i, p) in pts.iter().enumerate() {
            array_approx_eq(&c.eval((i as f64) / 6.0), p, 1e-14);
        }

        // Bézier path with control points: passes through every third point and is tangent to the polygon
        let c = Curve::BezierControl { points: pts.clone() };
        array_approx_eq(&c.eval(0.0), &pts[0], 1e-15);
        array_approx_eq(&c.eval(0.5), &pts[3], 1e-15);
        array_approx_eq(&c.eval(1.0), &pts[6], 1e-15);
        // midpoint of the first curve: (Q0 + 3 Q1 + 3 Q2 + Q3) / 8
        array_approx_eq(&c.eval(0.25), &[1.5, (0.0 + 3.0 + 4.5 + 1.0) / 8.0], 1e-15);

        // function
        let c = Curve::Function(Box::new(|s| vec![f64::cos(s), f64::sin(s)]));
        array_approx_eq(&c.eval(0.5), &[f64::cos(0.5), f64::sin(0.5)], 1e-15);
        assert_eq!(format!("{:?}", c), "Function");
        assert_eq!(
            format!(
                "{:?}",
                Curve::Segment {
                    a: vec![0.0],
                    b: vec![1.0]
                }
            ),
            "Segment { a: [0.0], b: [1.0] }"
        );
    }

    #[test]
    fn intersect_curve_reproduces_durand_et_al_2015_tables_1_and_2() {
        // Example "four linear cells and a straight line" with εc = 1e-7, εb = 1e-4, and ε = 1e-3
        let mesh = four_qua4();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let curve = Curve::Segment {
            a: vec![1.0, 4.0],
            b: vec![21.0, 1.0],
        };
        let mut opts = IntersectCurveOptions::new();
        opts.tol_boundary = 1e-7;
        opts.tol_bisection = 1e-4;
        opts.epsilon = 1e-3;
        opts.lambda = None;
        opts.relax = 0.0; // original bisection
        opts.record_trials = true;
        let res = intersect_curve(&grid, &curve, &opts).unwrap();

        // Table 1: the first 13 trial points and the boundary function values
        #[rustfmt::skip]
        let table_1 = [
            (0.500000, -2.400000), (0.250000, -0.400000), (0.125000,  0.550000), (0.187500,  0.100000),
            (0.218750, -0.150000), (0.203125, -0.025000), (0.195312,  0.037500), (0.199219,  0.006250),
            (0.201172, -0.009375), (0.200195, -0.001562), (0.199707,  0.002344), (0.199951,  0.000391),
            (0.200073, -0.000586),
        ];
        let mut pad = mesh.get_pad(0);
        let mut ksi = vec![0.0; 2];
        for (i, (s, f)) in table_1.iter().enumerate() {
            approx_eq(res.trials[i].t, *s, 1e-6);
            assert_eq!(res.trials[i].cell_id, 0);
            // the trial points far from the cell are not mapped (NaN); thus, compute f here
            let x = curve.eval(res.trials[i].t);
            pad.approximate_ksi(&mut ksi, &Tensor1::from(&[x[0], x[1], 0.0]), 10, 1e-12)
                .unwrap();
            approx_eq(GeoKind::Qua4.boundary_function(&ksi), *f, 1e-6);
            if *f >= 0.0 || !res.trials[i].f.is_nan() {
                approx_eq(res.trials[i].f, *f, 1e-6);
            }
        }

        // Table 2: number of iterations and intersection points
        assert_eq!(res.segments.len(), 4);
        let mut n = [0; 4];
        for trial in &res.trials {
            n[trial.cell_id] += 1;
        }
        assert_eq!(n, [13, 12, 12, 11]);
        assert_eq!(res.n_bisection, 13 + 12 + 12 + 11);
        #[rustfmt::skip]
        let table_2 = [
            (0.200012,  5.000244, 3.399963),
            (0.450013, 10.000263, 2.649961),
            (0.749967, 15.999341, 1.750099),
        ];
        for (i, (s, x, y)) in table_2.iter().enumerate() {
            let seg = &res.segments[i];
            assert_eq!(seg.solid_cell_id, i);
            approx_eq(seg.t_end, *s, 1e-6);
            array_approx_eq(&curve.eval(seg.t_end), &[*x, *y], 1e-6);
            assert_eq!(res.segments[i + 1].t_start, seg.t_end);
        }
        // the last tested point (s = 0.999939) is snapped to the end of the curve
        assert_eq!(res.segments[3].solid_cell_id, 3);
        assert_eq!(res.segments[3].t_end, 1.0);

        // default options: the intersections are found with a higher precision
        let res = intersect_curve(&grid, &curve, &IntersectCurveOptions::new()).unwrap();
        assert_eq!(res.segments.len(), 4);
        assert_eq!(res.trials.len(), 0);
        for (i, s) in [0.2, 0.45, 0.75].iter().enumerate() {
            approx_eq(res.segments[i].t_end, *s, 1e-6);
        }
        assert!(res.n_march > 0);
        check_segments(&mesh, &curve, &IntersectCurveOptions::new());
    }

    #[test]
    fn embed_curves_works_with_all_line_kinds() {
        let curve = || Curve::Segment {
            a: vec![1.0, 4.0],
            b: vec![21.0, 1.0],
        };
        let s_exact = [0.0, 0.2, 0.45, 0.75, 1.0];
        for kind in [GeoKind::Lin2, GeoKind::Lin3, GeoKind::Lin4, GeoKind::Lin5] {
            let mut mesh = four_qua4();
            let npoint_ini = mesh.points.len();
            let mut opts = IntersectCurveOptions::new();
            opts.kind = kind;
            opts.marker = -7;
            opts.start_marker = -1;
            opts.end_marker = -2;
            let res = embed_curves(&mut mesh, &[curve()], &opts).unwrap();
            assert_eq!(res.len(), 4);
            assert_eq!(mesh.cells.len(), 8);
            assert_eq!(mesh.points.len(), npoint_ini + 5 + 4 * (kind.nnode() - 2));
            let c = curve();
            for (k, seg) in res.iter().enumerate() {
                assert_eq!(seg.curve, 0);
                assert_eq!(seg.solid_cell_id, k);
                assert_eq!(seg.rod_cell_id, 4 + k);
                approx_eq(seg.s_start, s_exact[k], 1e-6);
                approx_eq(seg.s_end, s_exact[k + 1], 1e-6);
                let rod = &mesh.cells[seg.rod_cell_id];
                assert_eq!(rod.kind, kind);
                assert_eq!(rod.marker, -7);
                // consecutive cells share points
                if k > 0 {
                    assert_eq!(rod.points[0], mesh.cells[seg.rod_cell_id - 1].points[1]);
                }
                // nodes are on the curve at the corresponding parameters
                for m in 0..kind.nnode() {
                    let r = kind.reference_coords(m)[0];
                    let s = seg.s_start + 0.5 * (r + 1.0) * (seg.s_end - seg.s_start);
                    array_approx_eq(&mesh.points[rod.points[m]].coords, &c.eval(s), 1e-14);
                }
            }
            // end points are exact and marked
            let first = &mesh.points[mesh.cells[4].points[0]];
            let last = &mesh.points[mesh.cells[7].points[1]];
            assert_eq!(first.coords, &[1.0, 4.0]);
            assert_eq!(last.coords, &[21.0, 1.0]);
            assert_eq!(first.marker, -1);
            assert_eq!(last.marker, -2);
            assert_eq!(mesh.points[mesh.cells[4].points[1]].marker, 0);
            mesh.check_all().unwrap();
        }
    }

    #[test]
    fn embed_curves_works_with_polylines() {
        // 2 x 2 unit cells
        let mut mesh = Samples::block_2d_four_qua4();
        let (xmin, xmax) = mesh.get_limits();
        let (l, h) = (xmax[0] - xmin[0], xmax[1] - xmin[1]);
        let p = |a: f64, b: f64| vec![xmin[0] + a * l, xmin[1] + b * h];

        // open polyline: the vertex at (0.75, 0.25) is a node
        let open = Curve::Polyline {
            points: vec![p(0.1, 0.1), p(0.75, 0.25), p(0.6, 0.9)],
            closed: false,
        };
        // closed triangle (stirrup)
        let closed = Curve::Polyline {
            points: vec![p(0.2, 0.2), p(0.8, 0.3), p(0.5, 0.8)],
            closed: true,
        };
        let opts = IntersectCurveOptions::new();
        assert_eq!(check_segments(&mesh, &open, &opts), 4);
        assert_eq!(check_segments(&mesh, &closed, &opts), 6);
        let npoint_ini = mesh.points.len();
        let ncell_ini = mesh.cells.len();
        let res = embed_curves(&mut mesh, &[open, closed], &opts).unwrap();
        assert_eq!(res.len(), 4 + 6);

        // open polyline
        let vertex = mesh.cells[ncell_ini + 1].points[1];
        array_approx_eq(&mesh.points[vertex].coords, &p(0.75, 0.25), 1e-15);
        approx_eq(res[1].s_end, 0.5, 1e-15);
        approx_eq(res[3].s_end, 1.0, 1e-15);

        // closed polyline: the last cell ends at the first point
        let first = mesh.cells[ncell_ini + 4].points[0];
        let last = mesh.cells[ncell_ini + 9].points[1];
        assert_eq!(first, last);
        array_approx_eq(&mesh.points[first].coords, &p(0.2, 0.2), 1e-15);
        assert_eq!(res[9].curve, 1);
        approx_eq(res[9].s_end, 1.0, 1e-15);

        // number of new points: open (5 points), closed (6 points, including the 3 vertices)
        assert_eq!(mesh.points.len(), npoint_ini + 5 + 6);
        mesh.check_all().unwrap();
    }

    #[test]
    fn embed_curves_merges_end_points() {
        let mut mesh = Samples::two_qua4();
        let a = Curve::Segment {
            a: vec![0.25, 0.5],
            b: vec![1.5, 0.75],
        };
        let b = Curve::Segment {
            a: vec![1.5, 0.75],
            b: vec![1.75, 0.25],
        };
        let mut opts = IntersectCurveOptions::new();
        opts.end_marker = -3;
        let res = embed_curves(&mut mesh, &[a, b], &opts).unwrap();
        assert_eq!(res.len(), 3);
        let joint = mesh.cells[res[1].rod_cell_id].points[1];
        assert_eq!(mesh.cells[res[2].rod_cell_id].points[0], joint);
        assert_eq!(mesh.points[joint].marker, -3);
        // without merging
        let mut mesh = Samples::two_qua4();
        let a = Curve::Segment {
            a: vec![0.25, 0.5],
            b: vec![1.5, 0.75],
        };
        let b = Curve::Segment {
            a: vec![1.5, 0.75],
            b: vec![1.75, 0.25],
        };
        opts.tol_merge = 0.0;
        let res = embed_curves(&mut mesh, &[a, b], &opts).unwrap();
        assert_ne!(
            mesh.cells[res[2].rod_cell_id].points[0],
            mesh.cells[res[1].rod_cell_id].points[1]
        );
    }

    #[test]
    fn intersect_curve_handles_vertices_and_edges() {
        //  6-----7-----8
        //  | [2] | [3] |
        //  3-----4-----5
        //  | [0] | [1] |
        //  0-----1-----2
        let mesh = Samples::block_2d_four_qua4();
        let (xmin, xmax) = mesh.get_limits();
        let (l, h) = (xmax[0] - xmin[0], xmax[1] - xmin[1]);
        let p = |a: f64, b: f64| vec![xmin[0] + a * l, xmin[1] + b * h];
        let opts = IntersectCurveOptions::new();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();

        // diagonal through the central vertex: only two cells
        let diagonal = Curve::Segment {
            a: p(0.1, 0.1),
            b: p(0.9, 0.9),
        };
        let res = intersect_curve(&grid, &diagonal, &opts).unwrap();
        let cells: Vec<_> = res.segments.iter().map(|s| s.solid_cell_id).collect();
        assert_eq!(cells.len(), 2);
        approx_eq(res.segments[0].t_end, 0.5, 1e-6);
        check_segments(&mesh, &diagonal, &opts);

        // along the horizontal edge shared by the bottom and top cells
        let along = Curve::Segment {
            a: p(0.1, 0.5),
            b: p(0.9, 0.5),
        };
        let res = intersect_curve(&grid, &along, &opts).unwrap();
        assert_eq!(res.segments.len(), 2);
        approx_eq(res.segments[0].t_end, 0.5, 1e-6);
        check_segments(&mesh, &along, &opts);

        // grazing: passes through the vertex (0.5, 1.0) on the top boundary
        let graze = Curve::Polyline {
            points: vec![p(0.25, 0.75), p(0.5, 1.0), p(0.75, 0.75)],
            closed: false,
        };
        assert_eq!(check_segments(&mesh, &graze, &opts), 2);
    }

    #[test]
    fn intersect_curve_finds_multiple_crossings_of_the_same_cell() {
        // CM 2015 Fig. 12: 3 x 3 cells over a 6 x 6 square; an 8-petal flower crosses the central cell
        // [2,4] x [2,4] eight times (16 intersection points with its boundary).
        let mesh = grid_qua4(3, 3, 2.0);
        let flower = || {
            Curve::Function(Box::new(|s: f64| {
                let theta = 2.0 * PI * s;
                let r = 1.75 + 1.0 * f64::cos(8.0 * theta);
                vec![3.0 + r * f64::cos(theta), 3.0 + r * f64::sin(theta)]
            }))
        };
        let central = 4;
        let mut opts = IntersectCurveOptions::new();
        opts.lambda = Some(0.02);
        check_segments(&mesh, &flower(), &opts);
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let res = intersect_curve(&grid, &flower(), &opts).unwrap();
        let n_central = res.segments.iter().filter(|s| s.solid_cell_id == central).count();
        assert_eq!(n_central, 8);
        // without the march, crossings are missed (the bisection finds one root at a time)
        opts.lambda = None;
        let res_no_march = intersect_curve(&grid, &flower(), &opts).unwrap();
        let n_central_no_march = res_no_march
            .segments
            .iter()
            .filter(|s| s.solid_cell_id == central)
            .count();
        assert!(n_central_no_march < n_central);
    }

    #[test]
    #[serial]
    fn intersect_curve_works_with_curved_cells_and_curves() {
        // circular arc of radius 1.5 within a quarter ring of Qua8, Qua12, Qua17, Tri6, Tri15
        for kind in [
            GeoKind::Qua8,
            GeoKind::Qua12,
            GeoKind::Qua17,
            GeoKind::Tri6,
            GeoKind::Tri15,
        ] {
            let mesh = if kind.is_tri_or_tet() {
                Unstructured::quarter_ring_2d(1.0, 2.0, 2, 4, kind, None, false).unwrap()
            } else {
                Structured::quarter_ring_2d(1.0, 2.0, &[1.0, 1.0, 1.0], 4, kind, false).unwrap()
            };
            let arc = Curve::Function(Box::new(|s: f64| {
                let a = 0.05 + 1.4 * s;
                vec![1.55 * f64::cos(a), 1.55 * f64::sin(a)]
            }));
            let mut opts = IntersectCurveOptions::new();
            opts.kind = GeoKind::Lin3;
            let n = check_segments(&mesh, &arc, &opts);
            assert!(n >= 4, "{:?}", kind);
            // Bézier curve through points and Lagrange curve
            let pts = vec![vec![1.2, 0.2], vec![1.7, 0.6], vec![1.3, 1.0], vec![0.4, 1.5]];
            check_segments(&mesh, &Curve::BezierPoints { points: pts.clone() }, &opts);
            check_segments(&mesh, &Curve::BezierControl { points: pts.clone() }, &opts);
            check_segments(&mesh, &Curve::Lagrange { points: pts }, &opts);
        }
    }

    #[test]
    #[serial]
    fn intersect_curve_works_in_3d() {
        // straight line and helix in hexahedra
        for kind in [GeoKind::Hex8, GeoKind::Hex20, GeoKind::Hex32] {
            let mesh = Structured::quarter_ring_3d(1.0, 2.0, 1.0, &[1.0, 1.0], 4, 2, kind, false).unwrap();
            let line = Curve::Segment {
                a: vec![1.3, 0.2, 0.1],
                b: vec![0.3, 1.4, 0.9],
            };
            assert!(check_segments(&mesh, &line, &IntersectCurveOptions::new()) >= 3);
            let helix = Curve::Function(Box::new(|s: f64| {
                let a = 0.1 + 1.3 * s;
                let r = 1.5 + 0.2 * f64::sin(6.0 * PI * s);
                vec![r * f64::cos(a), r * f64::sin(a), 0.1 + 0.8 * s]
            }));
            let mut opts = IntersectCurveOptions::new();
            opts.kind = GeoKind::Lin3;
            assert!(check_segments(&mesh, &helix, &opts) >= 4);
        }
        // spiral in tetrahedra
        for kind in [GeoKind::Tet4, GeoKind::Tet10] {
            let mesh = Unstructured::quarter_ring_3d(1.0, 2.0, 1.0, 2, 4, kind, Some(0.01), false).unwrap();
            let spiral = Curve::Function(Box::new(|s: f64| {
                let a = 0.1 + 1.3 * s;
                let w = 4.0;
                let (rr, r) = (1.5, 0.2);
                vec![
                    (rr - r * f64::sin(2.0 * PI * w * s)) * f64::cos(a),
                    (rr - r * f64::sin(2.0 * PI * w * s)) * f64::sin(a),
                    0.5 + r * f64::cos(2.0 * PI * w * s),
                ]
            }));
            assert!(check_segments(&mesh, &spiral, &IntersectCurveOptions::new()) >= 10);
        }
    }

    #[test]
    fn embed_curves_ignores_previously_embedded_curves() {
        let mut mesh = Samples::block_2d_four_qua4();
        let (xmin, xmax) = mesh.get_limits();
        let (l, h) = (xmax[0] - xmin[0], xmax[1] - xmin[1]);
        let p = |a: f64, b: f64| vec![xmin[0] + a * l, xmin[1] + b * h];
        let opts = IntersectCurveOptions::new();
        let horizontal = Curve::Segment {
            a: p(0.1, 0.3),
            b: p(0.9, 0.3),
        };
        let res1 = embed_curves(&mut mesh, &[horizontal], &opts).unwrap();
        let vertical = Curve::Segment {
            a: p(0.3, 0.1),
            b: p(0.3, 0.9),
        };
        let res2 = embed_curves(&mut mesh, &[vertical], &opts).unwrap();
        assert_eq!(res1.len(), 2);
        assert_eq!(res2.len(), 2);
        for seg in res1.iter().chain(res2.iter()) {
            assert!(mesh.cells[seg.solid_cell_id].kind.ndim() == 2);
        }
    }

    #[test]
    fn intersect_curve_captures_errors() {
        let mesh = Samples::two_qua4();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let opts = IntersectCurveOptions::new();
        let outside = Curve::Segment {
            a: vec![-1.0, 0.5],
            b: vec![1.5, 0.5],
        };
        assert_eq!(
            intersect_curve(&grid, &outside, &opts).err(),
            Some("cannot find the cell containing the beginning of the curve")
        );
        let leaving = Curve::Segment {
            a: vec![0.5, 0.5],
            b: vec![3.0, 0.5],
        };
        assert_eq!(
            intersect_curve(&grid, &leaving, &opts).err(),
            Some("cannot find the next cell crossed by the curve (the curve may leave the mesh)")
        );
        let mut bad = IntersectCurveOptions::new();
        bad.relax = -1.0;
        let ok = Curve::Segment {
            a: vec![0.5, 0.5],
            b: vec![1.5, 0.5],
        };
        assert_eq!(
            intersect_curve(&grid, &ok, &bad).err(),
            Some("relax must be in [0.0, 0.5)")
        );
        let mut mesh = Samples::two_qua4();
        assert_eq!(
            embed_curves(&mut mesh, &[ok], &bad).err(),
            Some("relax must be in [0.0, 0.5)")
        );
        let wrong = Curve::Segment {
            a: vec![0.5, 0.5, 0.0],
            b: vec![1.5, 0.5, 0.0],
        };
        assert_eq!(
            embed_curves(&mut mesh, &[wrong], &opts).err(),
            Some("all points of the curve must have ndim coordinates")
        );
    }

    #[test]
    fn intersect_curve_honors_tol_boundary_on_a_new_grid() {
        // Cell 0 of this mesh is the unit right triangle (0,0), (1,0), (0,1); its boundary
        // function on the left edge x = 0 is exactly x. The curve runs parallel to this edge,
        // 5e-8 outside it, which is inside the default tol_boundary = 1e-7 but outside the
        // grid's default boundary tolerance of 1e-10.
        let mesh = Samples::two_tri3();
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        assert_eq!(grid.boundary_tol(), GRID_CELLS_BOUNDARY_TOL);
        let curve = Curve::Segment {
            a: vec![-5e-8, 0.25],
            b: vec![-5e-8, 0.75],
        };
        let res = intersect_curve(&grid, &curve, &IntersectCurveOptions::new()).unwrap();
        assert_eq!(res.segments.len(), 1);
        assert_eq!(res.segments[0].solid_cell_id, 0);
        assert_eq!(res.segments[0].t_start, 0.0);
        assert_eq!(res.segments[0].t_end, 1.0);
    }

    #[test]
    fn intersect_curve_clamps_the_bisection_to_the_interior_bracket() {
        // Two Qua4 cells with a very thin cell 0: its exit parameter lies inside
        // (epsilon, 2 epsilon), so the relaxed bisection tends to step backward past t = 0.
        #[rustfmt::skip]
        let mesh = Mesh {
            ndim: 2,
            points: vec![
                Point { id: 0, marker: 0, coords: vec![0.0, 0.0] },
                Point { id: 1, marker: 0, coords: vec![1.5e-4, 0.0] },
                Point { id: 2, marker: 0, coords: vec![1.0, 0.0] },
                Point { id: 3, marker: 0, coords: vec![0.0, 1.0] },
                Point { id: 4, marker: 0, coords: vec![1.5e-4, 1.0] },
                Point { id: 5, marker: 0, coords: vec![1.0, 1.0] },
            ],
            cells: vec![
                Cell { id: 0, marker: 1, kind: GeoKind::Qua4, points: vec![0, 1, 4, 3] },
                Cell { id: 1, marker: 1, kind: GeoKind::Qua4, points: vec![1, 2, 5, 4] },
            ],
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        let grid = GridCells::new(&mesh, None, None, None, None).unwrap();
        let curve = Curve::Segment {
            a: vec![0.0, 0.5],
            b: vec![1.0, 0.5],
        };
        let mut opts = IntersectCurveOptions::new();
        opts.relax = 0.05;
        let res = intersect_curve(&grid, &curve, &opts).unwrap();
        assert!(res.segments.len() >= 2);
        for seg in &res.segments {
            assert!(0.0 <= seg.t_start && seg.t_start <= 1.0);
            assert!(0.0 <= seg.t_end && seg.t_end <= 1.0);
            assert!(seg.t_end >= seg.t_start);
        }
        for k in 1..res.segments.len() {
            assert!(res.segments[k].t_start >= res.segments[k - 1].t_end);
        }
        assert_eq!(res.segments.last().unwrap().t_end, 1.0);
    }

    #[test]
    fn polyline_validate_rejects_coinciding_points() {
        let p0 = vec![0.0, 0.0];
        let p1 = vec![1.0, 0.0];
        let p2 = vec![1.0, 1.0];

        // an open polyline with coinciding consecutive points
        let open = Curve::Polyline {
            points: vec![p0.clone(), p1.clone(), p1.clone()],
            closed: false,
        };
        assert_eq!(
            open.validate(2).err(),
            Some("the polyline has coinciding consecutive points")
        );

        // a closed polyline with coinciding consecutive points
        let closed_coinciding = Curve::Polyline {
            points: vec![p0.clone(), p1.clone(), p1.clone(), p2.clone()],
            closed: true,
        };
        assert_eq!(
            closed_coinciding.validate(2).err(),
            Some("the polyline has coinciding consecutive points")
        );

        // a closed polyline whose last point repeats the first one
        let closed_repeated = Curve::Polyline {
            points: vec![p0.clone(), p1.clone(), p2.clone(), p0.clone()],
            closed: true,
        };
        assert_eq!(
            closed_repeated.validate(2).err(),
            Some("the closed polyline must not end at its first point")
        );

        // valid polylines
        let valid_open = Curve::Polyline {
            points: vec![p0.clone(), p1.clone(), p2.clone()],
            closed: false,
        };
        assert_eq!(valid_open.validate(2), Ok(()));
        let valid_closed = Curve::Polyline {
            points: vec![p0, p1, p2],
            closed: true,
        };
        assert_eq!(valid_closed.validate(2), Ok(()));
    }

    #[test]
    fn embed_curves_rejects_a_closed_curve_inside_one_cell() {
        let mut mesh = Samples::one_qua4();
        let curve = Curve::Function(Box::new(|s| {
            vec![0.5 + 1e-3 * (2.0 * PI * s).cos(), 0.5 + 1e-3 * (2.0 * PI * s).sin()]
        }));
        let npoint = mesh.points.len();
        let ncell = mesh.cells.len();
        assert_eq!(
            embed_curves(&mut mesh, &[curve], &IntersectCurveOptions::new()).err(),
            Some(
                "a closed curve inside a single cell requires at least two segments \
                 (refine the mesh or split the curve)"
            )
        );
        assert_eq!(mesh.points.len(), npoint);
        assert_eq!(mesh.cells.len(), ncell);
    }

    #[test]
    fn embed_curves_rejects_coinciding_end_points() {
        let mut mesh = Samples::two_qua4();
        let curve = Curve::Segment {
            a: vec![0.25, 0.5],
            b: vec![0.25 + 1e-9, 0.5],
        };
        assert_eq!(
            embed_curves(&mut mesh, &[curve], &IntersectCurveOptions::new()).err(),
            Some("the curve segment has coinciding end points (check tol_merge)")
        );
    }
}
