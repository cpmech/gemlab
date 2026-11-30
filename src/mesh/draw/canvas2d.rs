//! Styles and SVG path construction for the 2D renderer.
//!
//! Part of the drawing layer that moved to `figsvg` by porting
//! `pedroso_mesher`'s `core/io/svg.rs` renderer, released under the MIT license.
//! The ported 3D scene lives in [super::render3d] and [super::camera3d]; this
//! module holds gemlab's own 2D layers and the curve commands they share with
//! the 3D renderer, so a curved edge is the exact Bézier of its isoparametric
//! control nodes (quadratic for `Lin3`, cubic for `Lin4` and `Lin5`).

use super::viewport::{format_tick, nice_step, Layout};
use crate::mesh::{Features, Mesh};
use crate::shapes::{GeoKind, Lin5};
use figsvg::{Anchor, Canvas, Colour, Stroke, HAIRLINE_PX, MEDIUM_PX};
use russell_lab::Vector;
use std::collections::BTreeMap;

/// Style of the 2D mesh drawing.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Style2D {
    /// Book style: black ink, no fills, thin edges.
    #[default]
    Book,

    /// Diagnostic style: colored cells, ids, and a labeled frame.
    Diagnostic,
}

/// A geometric edge of the 2D mesh with its adjacent cell count.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Edge2D {
    /// Geometry kind of the edge.
    pub kind: GeoKind,

    /// Full control-node set in ascending order; used only for deduplication.
    pub key: Vec<usize>,

    /// Control nodes in the edge's own order (endpoints first); used for drawing.
    pub points: Vec<usize>,

    /// Number of adjacent 2D cells.
    pub cell_count: usize,
}

impl Edge2D {
    /// Returns `true` when the edge belongs to a single cell.
    pub fn is_boundary(&self) -> bool {
        self.cell_count <= 1
    }
}

/// Returns each geometric edge once, ordered by its sorted control-node set.
///
/// Edges are keyed by the sorted control nodes, so cell order and edge
/// direction do not matter. A single adjacent cell makes the edge a boundary
/// edge; two or more cells make it an interior edge.
///
/// The `points` keep the edge order (the two endpoints first, as read by
/// [curve_commands]) and are canonicalized by [canonical_edge_order], so the
/// result does not depend on which of the cells sharing an edge is seen first.
pub(crate) fn deduplicated_edges(mesh: &Mesh) -> Vec<Edge2D> {
    let features = Features::new(mesh, true);
    let mut set: BTreeMap<Vec<usize>, Edge2D> = BTreeMap::new();
    for (edge_key, edge) in &features.edges {
        let mut points = edge.points.clone();
        canonical_edge_order(&mut points);
        let mut key = points.clone();
        key.sort_unstable();
        let cell_count = features.all_2d_edges.get(edge_key).map_or(0, |cells| cells.len());
        let item = Edge2D {
            kind: edge.kind,
            key,
            points,
            cell_count,
        };
        set.entry(item.key.clone()).or_insert(item);
    }
    set.into_values().collect()
}

/// Puts an edge in the canonical order used for drawing.
///
/// `Features::edges` is a `HashMap` and the two cells sharing an interior edge
/// store it in opposite orientations, so the orientation seen first may vary.
/// The edge is therefore ordered by its two endpoints (`points[0]` and
/// `points[1]`). Swapping the endpoints reverses the edge, and the interior
/// nodes are reversed along with them following the `Lin3`, `Lin4`, and `Lin5`
/// node ordering: a reversed Bézier is the same curve.
fn canonical_edge_order(points: &mut [usize]) {
    if points.len() < 2 || points[0] <= points[1] {
        return;
    }
    points.swap(0, 1);
    match points.len() {
        // Lin4: (-1, +1, -1/3, +1/3) becomes (+1, -1, +1/3, -1/3)
        4 => points.swap(2, 3),
        // Lin5: (-1, +1, 0, -1/2, +1/2) becomes (+1, -1, 0, +1/2, -1/2)
        5 => points.swap(3, 4),
        _ => {}
    }
}

/// One command of a linear or curved edge path.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum CurveCommand {
    /// Start a new subpath.
    Move([f64; 2]),
    /// Add a straight segment.
    Line([f64; 2]),
    /// Add a quadratic Bezier segment.
    Quadratic { ctrl: [f64; 2], end: [f64; 2] },
    /// Add a cubic Bezier segment.
    Cubic {
        ctrl1: [f64; 2],
        ctrl2: [f64; 2],
        end: [f64; 2],
    },
}

/// Returns the stroke used for a mesh edge in the given style.
pub(crate) fn edge_stroke(style: Style2D, boundary: bool) -> Stroke {
    match style {
        Style2D::Book => {
            if boundary {
                Stroke::medium()
            } else {
                Stroke::hairline()
            }
        }
        Style2D::Diagnostic => Stroke {
            width: if boundary { MEDIUM_PX } else { HAIRLINE_PX },
            colour: Colour::new(0x00, 0x55, 0xd4),
            dash: None,
        },
    }
}

/// Draws one edge with the stroke preset of the given style.
pub(crate) fn draw_edge(points: &[[f64; 2]], kind: GeoKind, boundary: bool, style: Style2D, canvas: &mut Canvas) {
    let stroke = edge_stroke(style, boundary);
    edge_path(points, kind, canvas, &stroke);
}

/// Draws the diagnostic frame and its left and bottom ticks.
pub(crate) fn draw_frame(layout: &Layout, canvas: &mut Canvas) {
    let (xmin, xmax, ymin, ymax) = layout.bounds();
    let top_left = layout.map([xmin, ymax]);
    let bottom_right = layout.map([xmax, ymin]);
    let (left, top) = (top_left[0], top_left[1]);
    let (right, bottom) = (bottom_right[0], bottom_right[1]);
    let frame = Stroke::hairline();
    canvas.rect(left, top, right - left, bottom - top, &frame, None);

    let target_x = (((right - left) / 80.0).round() as usize).clamp(2, 8);
    let target_y = (((bottom - top) / 80.0).round() as usize).clamp(2, 8);
    let (x_ticks, y_ticks) = layout.ticks(target_x.max(target_y));
    let x_step = nice_step(xmax - xmin, target_x.max(target_y));
    let y_step = nice_step(ymax - ymin, target_x.max(target_y));

    for value in x_ticks {
        let x = layout.map([value, ymin])[0];
        canvas.line([x, bottom], [x, bottom - 3.0], &frame);
        let label = format_tick(value, x_step);
        canvas.text(&label, [x, bottom - 4.0], 8.0, Anchor::MiddleBottom, Colour::BLACK);
    }
    for value in y_ticks {
        let y = layout.map([xmin, value])[1];
        canvas.line([left, y], [left + 3.0, y], &frame);
        let label = format_tick(value, y_step);
        canvas.text(&label, [left + 5.0, y], 8.0, Anchor::StartBaseline, Colour::BLACK);
    }
}

/// Colour of the search lattice lines: the default diagnostic canvas edge color.
pub(crate) const LATTICE_LINE_COLOUR: &str = "#427ce5";

/// Colour of the search lattice cell labels.
pub(crate) const LATTICE_LABEL_COLOUR: &str = "#5d5d5d";

/// Font size of the lattice cell labels, in page pixels.
pub(crate) const LATTICE_LABEL_PX: f64 = 8.0;

/// Draws a search lattice and, when asked, the ids of its cells.
///
/// The geometry follows the diagnostic lattice: one line on each division and a
/// cell id at the centre of each cell, numbered along x first. Only the cell ids are
/// drawn, because the lattice is always drawn with `with_point_ids = false`.
pub(crate) fn draw_lattice(
    canvas: &mut Canvas,
    layout: &Layout,
    xmin: &[f64],
    xmax: &[f64],
    ndiv: &[usize],
    with_ids: bool,
) {
    if ndiv.len() < 2 || ndiv[0] == 0 || ndiv[1] == 0 {
        return;
    }
    let delta_x = (xmax[0] - xmin[0]) / (ndiv[0] as f64);
    let delta_y = (xmax[1] - xmin[1]) / (ndiv[1] as f64);
    let stroke = Stroke {
        width: HAIRLINE_PX,
        colour: parse_colour(LATTICE_LINE_COLOUR),
        dash: None,
    };
    for i in 0..=ndiv[0] {
        let x = xmin[0] + delta_x * (i as f64);
        canvas.line(layout.map([x, xmin[1]]), layout.map([x, xmax[1]]), &stroke);
    }
    for j in 0..=ndiv[1] {
        let y = xmin[1] + delta_y * (j as f64);
        canvas.line(layout.map([xmin[0], y]), layout.map([xmax[0], y]), &stroke);
    }
    if with_ids {
        let colour = parse_colour(LATTICE_LABEL_COLOUR);
        let mut id_cell = 0;
        for j in 0..ndiv[1] {
            let y = xmin[1] + delta_y * ((j as f64) + 0.5);
            for i in 0..ndiv[0] {
                let x = xmin[0] + delta_x * ((i as f64) + 0.5);
                let label = format!("{id_cell}");
                canvas.text(
                    &label,
                    layout.map([x, y]),
                    LATTICE_LABEL_PX,
                    Anchor::MiddleBaseline,
                    colour,
                );
                id_cell += 1;
            }
        }
    }
}

/// Draws one cell boundary, filling and stroking it on the 2D canvas.
///
/// The fill follows the corner nodes, and each edge keeps its control nodes, so
/// higher-order edges stay curved. One-dimensional cells are drawn as open edges.
pub(crate) fn draw_cell_outline(
    mesh: &Mesh,
    cell_id: usize,
    layout: &Layout,
    stroke: &Stroke,
    fill: Option<Colour>,
    canvas: &mut Canvas,
) {
    let Some(cell) = mesh.cells.get(cell_id) else {
        return;
    };
    let map_point = |id: usize| layout.map([mesh.points[id].coords[0], mesh.points[id].coords[1]]);
    if cell.kind.ndim() == 1 {
        let points: Vec<[f64; 2]> = cell.points.iter().map(|&id| map_point(id)).collect();
        edge_path(&points, cell.kind, canvas, stroke);
        return;
    }
    if cell.kind.ndim() != 2 {
        return;
    }
    if let Some(fill_colour) = fill {
        let mut corners = Vec::with_capacity(cell.kind.nedge());
        for e in 0..cell.kind.nedge() {
            let id = cell.points[cell.kind.edge_node_id(e, 0)];
            corners.push(map_point(id));
        }
        let fill_stroke = Stroke {
            width: 0.0,
            colour: fill_colour,
            dash: None,
        };
        canvas.polygon(&corners, &fill_stroke, Some(fill_colour));
    }
    let Some(edge_kind) = cell.kind.edge_kind() else {
        return;
    };
    for e in 0..cell.kind.nedge() {
        let mut points = Vec::with_capacity(cell.kind.edge_nnode());
        for i in 0..cell.kind.edge_nnode() {
            let id = cell.points[cell.kind.edge_node_id(e, i)];
            points.push(map_point(id));
        }
        edge_path(&points, edge_kind, canvas, stroke);
    }
}

/// Returns the radius, stroke, and fill of a point dot.
pub(crate) fn point_dot(style: Style2D) -> (f64, Stroke, Colour) {
    match style {
        Style2D::Book => (1.6, Stroke::hairline(), Colour::WHITE),
        Style2D::Diagnostic => (
            2.4,
            Stroke::hairline().with_colour(Colour::WHITE).with_width(1.0),
            Colour::BLACK,
        ),
    }
}

/// Returns the font size and color of a point id.
pub(crate) fn point_label(style: Style2D) -> (f64, Colour) {
    match style {
        Style2D::Book => (6.5, Colour::BLACK),
        Style2D::Diagnostic => (7.0, Colour::new(0xcd, 0x00, 0x00)),
    }
}

/// Returns the font size and color of a cell id.
pub(crate) fn cell_label(style: Style2D) -> (f64, Colour) {
    match style {
        Style2D::Book => (7.0, Colour::BLACK),
        Style2D::Diagnostic => (8.0, Colour::new(0x22, 0x97, 0x1f)),
    }
}

/// Returns the fill color of a 2D cell, when the style fills cells.
pub(crate) fn cell_fill(style: Style2D) -> Option<Colour> {
    match style {
        Style2D::Book => None,
        Style2D::Diagnostic => Some(Colour::new(0xe3, 0xf3, 0xff)),
    }
}

/// Returns the stroke of a lin cell.
pub(crate) fn lin_cell_stroke(style: Style2D) -> Stroke {
    match style {
        Style2D::Book => Stroke::medium(),
        Style2D::Diagnostic => Stroke {
            width: MEDIUM_PX,
            colour: Colour::new(0xcd, 0x00, 0x00),
            dash: None,
        },
    }
}

/// Font size of an edge marker, in page pixels.
pub(crate) const EDGE_MARKER_PX: f64 = 9.0;

/// Length of a normal-vector arrowhead along its axis, in page pixels.
pub(crate) const NORMAL_ARROW_PX: f64 = 5.0;

/// Draws the cells: the fill, the deduplicated edges, and the lin cells.
pub(crate) fn draw_cells(mesh: &Mesh, layout: &Layout, style: Style2D, canvas: &mut Canvas) {
    if let Some(fill) = cell_fill(style) {
        let stroke = Stroke {
            width: 0.0,
            colour: fill,
            dash: None,
        };
        for cell in &mesh.cells {
            if cell.kind.ndim() != 2 {
                continue;
            }
            let mut points = Vec::with_capacity(cell.kind.nedge());
            for e in 0..cell.kind.nedge() {
                let id = cell.points[cell.kind.edge_node_id(e, 0)];
                points.push(layout.map([mesh.points[id].coords[0], mesh.points[id].coords[1]]));
            }
            canvas.polygon(&points, &stroke, Some(fill));
        }
    }

    for edge in deduplicated_edges(mesh) {
        let points: Vec<[f64; 2]> = edge
            .points
            .iter()
            .map(|&id| layout.map([mesh.points[id].coords[0], mesh.points[id].coords[1]]))
            .collect();
        draw_edge(&points, edge.kind, edge.is_boundary(), style, canvas);
    }

    let stroke = lin_cell_stroke(style);
    for cell in &mesh.cells {
        if cell.kind.ndim() != 1 {
            continue;
        }
        let points: Vec<[f64; 2]> = cell
            .points
            .iter()
            .map(|&id| layout.map([mesh.points[id].coords[0], mesh.points[id].coords[1]]))
            .collect();
        edge_path(&points, cell.kind, canvas, &stroke);
    }
}

/// Draws the cell ids at the cell centers.
pub(crate) fn draw_cell_ids(mesh: &Mesh, layout: &Layout, style: Style2D, show_marker: bool, canvas: &mut Canvas) {
    let (size, colour) = cell_label(style);
    for cell in &mesh.cells {
        let mut x = [0.0; 2];
        if cell.kind == GeoKind::Qua9 || cell.kind == GeoKind::Qua17 {
            for i in 0..2 {
                x[i] = (3.0 * mesh.points[cell.points[0]].coords[i] + mesh.points[cell.points[2]].coords[i]) / 4.0;
            }
        } else if cell.kind == GeoKind::Tri10 {
            for i in 0..2 {
                x[i] = (mesh.points[cell.points[0]].coords[i] + mesh.points[cell.points[9]].coords[i]) / 2.0;
            }
        } else {
            for m in 0..cell.points.len() {
                for i in 0..2 {
                    x[i] += mesh.points[cell.points[m]].coords[i];
                }
            }
            for i in 0..2 {
                x[i] /= cell.points.len() as f64;
            }
        }
        let msg = if show_marker {
            format!("{}({})", cell.id, cell.marker)
        } else {
            format!("{}", cell.id)
        };
        canvas.text(&msg, layout.map(x), size, Anchor::MiddleBaseline, colour);
    }
}

/// Draws a dot at each point.
pub(crate) fn draw_point_dots(mesh: &Mesh, layout: &Layout, style: Style2D, canvas: &mut Canvas) {
    let (radius, stroke, fill) = point_dot(style);
    for point in &mesh.points {
        canvas.circle(
            layout.map([point.coords[0], point.coords[1]]),
            radius,
            &stroke,
            Some(fill),
        );
    }
}

/// Draws the point ids.
pub(crate) fn draw_point_ids(mesh: &Mesh, layout: &Layout, style: Style2D, show_marker: bool, canvas: &mut Canvas) {
    let (size, colour) = point_label(style);
    for point in &mesh.points {
        let msg = if point.marker != 0 && show_marker {
            format!("{}({})", point.id, point.marker)
        } else {
            format!("{}", point.id)
        };
        canvas.text(
            &msg,
            layout.map([point.coords[0], point.coords[1]]),
            size,
            Anchor::MiddleBaseline,
            colour,
        );
    }
}

/// Draws a hairline normal-vector shaft from `base` with a small filled arrowhead at `tip`.
pub(crate) fn draw_normal_vector(canvas: &mut Canvas, base: [f64; 2], tip: [f64; 2]) {
    let (dx, dy) = (tip[0] - base[0], tip[1] - base[1]);
    let length = f64::hypot(dx, dy);
    if !length.is_finite() || length <= 0.0 {
        return;
    }
    canvas.line(base, tip, &Stroke::hairline());

    // the arrowhead is filled geometry; it shrinks on a shaft shorter than its length
    let (ux, uy) = (dx / length, dy / length);
    let head = NORMAL_ARROW_PX.min(0.8 * length);
    let half = head / 3.0;
    let centre = [tip[0] - head * ux, tip[1] - head * uy];
    let left = [centre[0] - half * uy, centre[1] + half * ux];
    let right = [centre[0] + half * uy, centre[1] - half * ux];
    canvas.polygon(&[tip, left, right], &Stroke::hairline(), Some(Colour::BLACK));
}

/// Parses a `#rrggbb` colour, falling back to black for any other spelling.
///
/// figsvg colours are opaque RGB triples, so named colours and alpha channels have
/// no representation on the 2D canvas.
pub(crate) fn parse_colour(text: &str) -> Colour {
    let text = text.trim();
    let hex = text.strip_prefix('#').unwrap_or(text);
    if hex.len() != 6 || !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Colour::BLACK;
    }
    let channel = |i: usize| u8::from_str_radix(&hex[i..i + 2], 16).unwrap_or(0);
    Colour::new(channel(0), channel(2), channel(4))
}

/// Appends the SVG path for a linear or curved edge.
///
/// The points are page coordinates in the order of the edge control nodes.
/// Linear edges use `M` and `L`; quadratic and cubic edges use `Q` and `C`.
pub(crate) fn edge_path(points: &[[f64; 2]], kind: GeoKind, canvas: &mut Canvas, stroke: &Stroke) {
    let commands = curve_commands(points, kind);
    if commands.is_empty() {
        return;
    }
    let mut data = String::new();
    for command in commands {
        match command {
            CurveCommand::Move(p) => {
                data.push_str(&format!("M {} {}", number(p[0]), number(p[1])));
            }
            CurveCommand::Line(p) => {
                data.push_str(&format!(" L {} {}", number(p[0]), number(p[1])));
            }
            CurveCommand::Quadratic { ctrl, end } => {
                data.push_str(&format!(
                    " Q {} {} {} {}",
                    number(ctrl[0]),
                    number(ctrl[1]),
                    number(end[0]),
                    number(end[1])
                ));
            }
            CurveCommand::Cubic { ctrl1, ctrl2, end } => {
                data.push_str(&format!(
                    " C {} {} {} {} {} {}",
                    number(ctrl1[0]),
                    number(ctrl1[1]),
                    number(ctrl2[0]),
                    number(ctrl2[1]),
                    number(end[0]),
                    number(end[1])
                ));
            }
        }
    }
    canvas.path(&data, stroke, None);
}

/// Builds the path commands for a linear or curved edge.
///
/// The formulas are the ones used by the curved-edge renderer: a quadratic edge
/// has the control point `q = (-a - b + 4c) / 2`; a cubic edge has
/// `qc = (-5a + 2b + 18c - 9d) / 6` and `qd = (2a - 5b - 9c + 18d) / 6`.
/// A quartic edge is first interpolated to a cubic at `xi = -1/3` and
/// `xi = +1/3`, then converted with the same cubic formulas.
pub(crate) fn curve_commands(points: &[[f64; 2]], kind: GeoKind) -> Vec<CurveCommand> {
    match kind {
        GeoKind::Lin2 => {
            if points.len() < 2 {
                return Vec::new();
            }
            vec![CurveCommand::Move(points[0]), CurveCommand::Line(points[1])]
        }
        GeoKind::Lin3 => {
            if points.len() < 3 {
                return Vec::new();
            }
            let [a, b, c] = [points[0], points[1], points[2]];
            let q = [(-a[0] - b[0] + 4.0 * c[0]) / 2.0, (-a[1] - b[1] + 4.0 * c[1]) / 2.0];
            vec![CurveCommand::Move(a), CurveCommand::Quadratic { ctrl: q, end: b }]
        }
        GeoKind::Lin4 => {
            if points.len() < 4 {
                return Vec::new();
            }
            vec![
                CurveCommand::Move(points[0]),
                cubic_command(points[0], points[1], points[2], points[3]),
            ]
        }
        GeoKind::Lin5 => {
            if points.len() < 5 {
                return Vec::new();
            }
            let a = points[0];
            let b = points[1];
            let c = interpolate_lin5(points, -1.0 / 3.0);
            let d = interpolate_lin5(points, 1.0 / 3.0);
            vec![CurveCommand::Move(a), cubic_command(a, b, c, d)]
        }
        _ => Vec::new(),
    }
}

/// Returns a cubic Bezier command for the four control values.
fn cubic_command(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> CurveCommand {
    let ctrl1 = [
        (-5.0 * a[0] + 2.0 * b[0] + 18.0 * c[0] - 9.0 * d[0]) / 6.0,
        (-5.0 * a[1] + 2.0 * b[1] + 18.0 * c[1] - 9.0 * d[1]) / 6.0,
    ];
    let ctrl2 = [
        (2.0 * a[0] - 5.0 * b[0] - 9.0 * c[0] + 18.0 * d[0]) / 6.0,
        (2.0 * a[1] - 5.0 * b[1] - 9.0 * c[1] + 18.0 * d[1]) / 6.0,
    ];
    CurveCommand::Cubic { ctrl1, ctrl2, end: b }
}

/// Interpolates a quartic edge at the reference coordinate `r`.
fn interpolate_lin5(points: &[[f64; 2]], r: f64) -> [f64; 2] {
    let mut interp = Vector::new(5);
    Lin5::calc_interp(&mut interp, &[r]);
    let mut x = [0.0; 2];
    for k in 0..5 {
        for i in 0..2 {
            x[i] += points[k][i] * interp[k];
        }
    }
    x
}

/// Formats a number for SVG path data, trimming trailing zeros.
pub(super) fn number(value: f64) -> String {
    if !value.is_finite() {
        return "0".to_string();
    }
    let mut text = format!("{value:.3}");
    while text.ends_with('0') {
        text.pop();
    }
    if text.ends_with('.') {
        text.pop();
    }
    if text == "-0" {
        "0".to_string()
    } else {
        text
    }
}

#[cfg(test)]
mod tests {
    use super::super::viewport::Layout;
    use super::*;
    use crate::mesh::{Cell, Point, Samples};
    use figsvg::Canvas;

    fn page_points(mesh: &Mesh, layout: &Layout, edge: &Edge2D) -> Vec<[f64; 2]> {
        edge.points
            .iter()
            .map(|&id| layout.map([mesh.points[id].coords[0], mesh.points[id].coords[1]]))
            .collect()
    }

    fn assert_close(a: [f64; 2], b: [f64; 2]) {
        assert!(
            (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9,
            "expected {b:?}, got {a:?}"
        );
    }

    // Returns a single Qua8 cell on the unit square whose bottom mid-side node
    // has the lowest id and sits below the bottom edge:
    //
    //   4---------6---------3
    //   |                   |
    //   7                   5
    //   |                   |
    //   1----0 (0.5,0.35)---2
    #[rustfmt::skip]
    fn adversarial_qua8() -> Mesh {
        Mesh {
            ndim: 2,
            points: vec![
                Point { id: 0, marker: 0, coords: vec![0.5, 0.35] },
                Point { id: 1, marker: 0, coords: vec![0.0, 0.0] },
                Point { id: 2, marker: 0, coords: vec![1.0, 0.0] },
                Point { id: 3, marker: 0, coords: vec![1.0, 1.0] },
                Point { id: 4, marker: 0, coords: vec![0.0, 1.0] },
                Point { id: 5, marker: 0, coords: vec![1.0, 0.5] },
                Point { id: 6, marker: 0, coords: vec![0.5, 1.0] },
                Point { id: 7, marker: 0, coords: vec![0.0, 0.5] },
            ],
            cells: vec![
                Cell { id: 0, marker: 1, kind: GeoKind::Qua8, points: vec![1, 2, 3, 4, 0, 5, 6, 7] },
            ],
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        }
    }

    #[test]
    fn linear_and_quadratic_paths_are_written() {
        let mut canvas = Canvas::new(100.0, 100.0);
        edge_path(
            &[[1.0, 2.0], [10.0, 2.0]],
            GeoKind::Lin2,
            &mut canvas,
            &Stroke::hairline(),
        );
        edge_path(
            &[[0.0, 0.0], [10.0, 0.0], [5.0, 5.0]],
            GeoKind::Lin3,
            &mut canvas,
            &Stroke::hairline(),
        );
        let svg = canvas.finish();
        assert!(svg.contains("d=\"M 1 2 L 10 2\""));
        assert!(svg.contains("d=\"M 0 0 Q 5 10 10 0\""));
        assert!(svg.contains("stroke-width=\"0.53\""));
        assert!(svg.contains("fill=\"none\""));
    }

    #[test]
    fn cubic_paths_are_written() {
        let mut canvas = Canvas::new(100.0, 100.0);
        edge_path(
            &[[0.0, 0.0], [10.0, 0.0], [3.0, 0.0], [7.0, 0.0]],
            GeoKind::Lin4,
            &mut canvas,
            &Stroke::medium(),
        );
        let svg = canvas.finish();
        assert!(svg.contains("d=\"M 0 0 C 1.833 0 8.167 0 10 0\""));
        assert!(svg.contains("stroke-width=\"0.93\""));
    }

    #[test]
    fn quartic_paths_are_interpolated_to_cubics() {
        let mut canvas = Canvas::new(100.0, 100.0);
        edge_path(
            &[[0.0, 0.0], [10.0, 0.0], [5.0, 0.0], [2.5, 0.0], [7.5, 0.0]],
            GeoKind::Lin5,
            &mut canvas,
            &Stroke::hairline(),
        );
        let svg = canvas.finish();
        assert!(svg.contains("d=\"M 0 0 C 3.333 0 6.667 0 10 0\""));
    }

    #[test]
    fn unsupported_or_short_edges_draw_nothing() {
        let mut canvas = Canvas::new(100.0, 100.0);
        edge_path(&[[0.0, 0.0]], GeoKind::Lin2, &mut canvas, &Stroke::hairline());
        edge_path(
            &[[0.0, 0.0], [1.0, 0.0]],
            GeoKind::Lin3,
            &mut canvas,
            &Stroke::hairline(),
        );
        edge_path(
            &[[0.0, 0.0], [1.0, 0.0]],
            GeoKind::Tri3,
            &mut canvas,
            &Stroke::hairline(),
        );
        let svg = canvas.finish();
        assert!(!svg.contains("<path"));
    }

    #[test]
    fn style_presets_select_widths_and_colors() {
        let book_boundary = edge_stroke(Style2D::Book, true);
        assert_eq!(book_boundary.width, MEDIUM_PX);
        assert_eq!(book_boundary.colour, Colour::BLACK);
        let book_interior = edge_stroke(Style2D::Book, false);
        assert_eq!(book_interior.width, HAIRLINE_PX);
        let diagnostic = edge_stroke(Style2D::Diagnostic, true);
        assert_eq!(diagnostic.colour, Colour::new(0x00, 0x55, 0xd4));
    }

    #[test]
    fn point_and_label_presets_cover_both_styles() {
        let (book_radius, book_stroke, book_fill) = point_dot(Style2D::Book);
        assert_eq!(book_radius, 1.6);
        assert_eq!(book_stroke.colour, Colour::BLACK);
        assert_eq!(book_fill, Colour::WHITE);
        let (diagnostic_radius, diagnostic_stroke, diagnostic_fill) = point_dot(Style2D::Diagnostic);
        assert_eq!(diagnostic_radius, 2.4);
        assert_eq!(diagnostic_stroke.colour, Colour::WHITE);
        assert_eq!(diagnostic_fill, Colour::BLACK);

        assert_eq!(point_label(Style2D::Book), (6.5, Colour::BLACK));
        assert_eq!(cell_label(Style2D::Book), (7.0, Colour::BLACK));
        assert_eq!(point_label(Style2D::Diagnostic).0, 7.0);
        assert_eq!(cell_label(Style2D::Diagnostic).0, 8.0);
        assert_eq!(cell_fill(Style2D::Book), None);
        assert!(cell_fill(Style2D::Diagnostic).is_some());
        assert_eq!(lin_cell_stroke(Style2D::Book).colour, Colour::BLACK);
        assert_eq!(
            lin_cell_stroke(Style2D::Diagnostic).colour,
            Colour::new(0xcd, 0x00, 0x00)
        );
    }

    #[test]
    fn draw_edge_uses_the_style_stroke() {
        let mut canvas = Canvas::new(100.0, 100.0);
        draw_edge(
            &[[0.0, 0.0], [10.0, 0.0]],
            GeoKind::Lin2,
            false,
            Style2D::Book,
            &mut canvas,
        );
        let svg = canvas.finish();
        assert!(svg.contains("d=\"M 0 0 L 10 0\""));
        assert!(svg.contains("stroke-width=\"0.53\""));
    }

    #[test]
    fn colour_strings_are_parsed_or_fall_back_to_black() {
        assert_eq!(parse_colour("#f9d835"), Colour::new(0xf9, 0xd8, 0x35));
        assert_eq!(parse_colour(" #FF0000 "), Colour::new(0xff, 0x00, 0x00));
        assert_eq!(parse_colour("gold"), Colour::BLACK);
        assert_eq!(parse_colour("#12345"), Colour::BLACK);
        assert_eq!(parse_colour("#zzzzzz"), Colour::BLACK);
    }

    #[test]
    fn normal_vectors_are_a_hairline_with_a_filled_head() {
        let mut canvas = Canvas::new(100.0, 100.0);
        draw_normal_vector(&mut canvas, [50.0, 50.0], [50.0, 30.0]);
        let svg = canvas.finish();
        assert!(svg.contains("<line x1=\"50\" y1=\"50\" x2=\"50\" y2=\"30\" stroke=\"#000000\" stroke-width=\"0.53\""));
        assert_eq!(svg.matches("<polygon").count(), 1);
        assert!(svg.contains("fill=\"#000000\" />"));
        // the head points along the shaft: its tip is the shaft tip
        assert!(svg.contains("<polygon points=\"50,30 "));
    }

    #[test]
    fn normal_vectors_of_zero_length_draw_nothing() {
        let mut canvas = Canvas::new(100.0, 100.0);
        draw_normal_vector(&mut canvas, [10.0, 10.0], [10.0, 10.0]);
        let svg = canvas.finish();
        assert!(!svg.contains("<line"));
        assert!(!svg.contains("<polygon"));
    }

    #[test]
    fn two_quadrilaterals_share_one_interior_edge_drawn_once() {
        let mesh = Samples::two_qua4();
        let edges = deduplicated_edges(&mesh);
        assert_eq!(edges.len(), 7);
        let interior: Vec<_> = edges.iter().filter(|e| !e.is_boundary()).collect();
        assert_eq!(interior.len(), 1);
        // canonical order: ascending endpoints (the cells store it as [2, 1])
        assert_eq!(interior[0].key, vec![1, 2]);
        assert_eq!(interior[0].points, vec![1, 2]);
        assert_eq!(interior[0].cell_count, 2);
        assert_eq!(interior[0].kind, GeoKind::Lin2);

        let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
        let mut canvas = Canvas::new(800.0, 600.0);
        for edge in &edges {
            let points = page_points(&mesh, &layout, edge);
            draw_edge(&points, edge.kind, edge.is_boundary(), Style2D::Book, &mut canvas);
        }
        let svg = canvas.finish();
        assert_eq!(svg.matches("<path").count(), 7);
        assert_eq!(svg.matches("d=\"M ").count(), 7);
    }

    #[test]
    fn higher_order_edges_keep_the_edge_order_of_the_control_nodes() {
        let mesh = adversarial_qua8();
        let edges = deduplicated_edges(&mesh);

        // one boundary Lin3 edge per side, ordered by the sorted control nodes
        assert_eq!(edges.len(), 4);
        for edge in &edges {
            assert_eq!(edge.kind, GeoKind::Lin3);
            assert!(edge.is_boundary());
        }
        let keys: Vec<_> = edges.iter().map(|e| e.key.clone()).collect();
        assert_eq!(keys, vec![vec![0, 1, 2], vec![1, 4, 7], vec![2, 3, 5], vec![3, 4, 6]]);

        // bottom edge: the mid-side node 0 comes last, never first
        assert_eq!(edges[0].points, vec![1, 2, 0]);
        assert_eq!(edges[1].points, vec![1, 4, 7]);
        assert_eq!(edges[2].points, vec![2, 3, 5]);
        assert_eq!(edges[3].points, vec![3, 4, 6]);
    }

    #[test]
    fn quadratic_edge_control_passes_through_the_higher_order_node() {
        let mesh = adversarial_qua8();
        let edges = deduplicated_edges(&mesh);
        let bottom = edges.iter().find(|e| e.key == vec![0, 1, 2]).unwrap();
        assert_eq!(bottom.points, vec![1, 2, 0]);

        // the control point q = (-a - b + 4c) / 2 makes the curve pass through
        // the mid-side node (0.5, 0.35) at its midpoint
        let model = [[0.0, 0.0], [1.0, 0.0], [0.5, 0.35]];
        assert_eq!(
            curve_commands(&model, GeoKind::Lin3),
            vec![
                CurveCommand::Move([0.0, 0.0]),
                CurveCommand::Quadratic {
                    ctrl: [0.5, 0.7],
                    end: [1.0, 0.0],
                },
            ]
        );

        // the same edge at the page coordinates of the layout
        let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
        let commands = curve_commands(&page_points(&mesh, &layout, bottom), GeoKind::Lin3);
        assert_eq!(commands.len(), 2);
        let CurveCommand::Move(start) = commands[0] else {
            panic!("the first command must be a Move");
        };
        let CurveCommand::Quadratic { ctrl, end } = commands[1] else {
            panic!("the second command must be a Quadratic");
        };
        assert_close(start, layout.map([0.0, 0.0]));
        assert_close(ctrl, layout.map([0.5, 0.7]));
        assert_close(end, layout.map([1.0, 0.0]));

        // the midpoint of the quadratic is the mid-side node itself
        let mid = [
            0.25 * start[0] + 0.5 * ctrl[0] + 0.25 * end[0],
            0.25 * start[1] + 0.5 * ctrl[1] + 0.25 * end[1],
        ];
        assert_close(mid, layout.map([0.5, 0.35]));
    }

    #[test]
    fn quadratic_edges_are_keyed_independently_of_cell_order_and_direction() {
        let mesh = Samples::block_2d_four_qua8();
        let mut reversed = mesh.clone();
        reversed.cells.reverse();
        for (id, cell) in reversed.cells.iter_mut().enumerate() {
            cell.id = id;
            let p = cell.points.clone();
            cell.points = vec![p[1], p[0], p[3], p[2], p[4], p[7], p[6], p[5]];
        }

        let original = deduplicated_edges(&mesh);
        let other = deduplicated_edges(&reversed);
        assert_eq!(original.len(), other.len());
        for (a, b) in original.iter().zip(other.iter()) {
            assert_eq!(a.kind, b.kind);
            assert_eq!(a.points, b.points);
            assert_eq!(a.cell_count, b.cell_count);
        }
        assert!(original.iter().any(|e| e.kind == GeoKind::Lin3));
        assert!(original.iter().any(|e| !e.is_boundary()));
    }

    #[test]
    fn cubic_and_quartic_edges_are_canonical_across_cell_order() {
        // the cells store a shared edge in opposite orientations, including the
        // interior nodes of Lin4 and Lin5 edges, which must be reversed too
        let cases = [
            (Samples::block_2d_four_qua12(), GeoKind::Lin4),
            (Samples::block_2d_four_qua17(), GeoKind::Lin5),
        ];
        for (mesh, kind) in cases {
            let mut reversed = mesh.clone();
            reversed.cells.reverse();
            for (id, cell) in reversed.cells.iter_mut().enumerate() {
                cell.id = id;
            }
            let original = deduplicated_edges(&mesh);
            let other = deduplicated_edges(&reversed);
            assert_eq!(original.len(), other.len());
            for (a, b) in original.iter().zip(other.iter()) {
                assert_eq!(a.key, b.key);
                assert_eq!(a.points, b.points, "kind {:?}", a.kind);
                assert_eq!(a.cell_count, b.cell_count);
            }
            assert!(original.iter().any(|e| e.kind == kind));
            assert!(original.iter().any(|e| !e.is_boundary()));
        }
    }
}
