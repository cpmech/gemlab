//! Orthographic 3D scene rendering on the figsvg canvas.
//!
//! Ported from `pedroso_mesher`'s `core/io/svg.rs`, released under the MIT
//! license. The face extraction and deduplication, the half-space cutaway, the
//! 30 degree feature-edge test, the Lambertian palette, and the painter sorting
//! follow that renderer.
//!
//! A scene is the boundary of the 3D cells viewed through an orthographic
//! [Camera3D]: every unique face is shaded and painted from far to near, so the
//! nearer faces overwrite the farther ones. Curved edges project their
//! isoparametric control nodes and evaluate the quadratic and cubic formulas of
//! [super::canvas2d::curve_commands]; the projection is affine, so the curve on
//! the page is the projection of the curve in space.

use super::camera3d::{dot, Camera3D, Style3D};
use super::canvas2d::edge_path;
use super::viewport::nice_ticks;
use crate::mesh::{Mesh, Point};
use crate::shapes::GeoKind;
use crate::StrError;
use figsvg::{Anchor, Canvas, Colour, Stroke, HAIRLINE_PX};
use std::collections::BTreeMap;

/// Margin between the projected model and the canvas edge, in page pixels.
pub(crate) const MARGIN_3D_PX: f64 = 36.0;

/// Fixed, world-space light direction used by the Lambertian face shading.
const LIGHT_DIRECTION: [f64; 3] = [-0.4, -0.6, 0.8];

/// Cosine of the 30 degree feature-edge threshold.
const FEATURE_COSINE: f64 = 0.866_025_403_784_438_6;

/// Dark (unlit) cool slate used for exterior faces.
const COOL_BASE: Colour = Colour::new(0x26, 0x34, 0x45);

/// Light (lit) cool slate used for exterior faces.
const COOL_HIGHLIGHT: Colour = Colour::new(0xb6, 0xc8, 0xda);

/// Dark (unlit) warm amber used for faces exposed by the cutaway.
const WARM_BASE: Colour = Colour::new(0x8f, 0x33, 0x14);

/// Light (lit) warm amber used for faces exposed by the cutaway.
const WARM_HIGHLIGHT: Colour = Colour::new(0xff, 0xbe, 0x84);

/// Thin stroke around every shaded face polygon.
const FACE_INK: Colour = Colour::new(0x1b, 0x28, 0x36);

/// Thick stroke of the feature edges.
const FEATURE_INK: Colour = Colour::new(0x0f, 0x17, 0x2a);

/// Warm stroke of the cross-section outline drawn over the cut faces.
const CUT_INK: Colour = Colour::new(0xb4, 0x53, 0x09);

/// Fill of the cross-section faces in the book style.
const CUT_BOOK_FILL: Colour = Colour::new(0xee, 0xf2, 0xf7);

/// Fill of the node markers.
const NODE_INK: Colour = Colour::new(0x1f, 0x29, 0x37);

/// Stroke of the normal-vector arrows, matching the diagnostic layers.
const NORMAL_INK: Colour = Colour::new(0xf4, 0x00, 0xf4);

/// Stroke of the boundary-edge layer, matching the diagnostic layers.
const BOUNDARY_INK: Colour = Colour::new(0x00, 0x1a, 0x9e);

/// Colour of the floor grid in the book style.
const GRID_INK_BOOK: Colour = Colour::new(0xcb, 0xd5, 0xe1);

/// Colour of the floor grid in the shaded style.
const GRID_INK_SHADED: Colour = Colour::new(0x33, 0x41, 0x55);

/// Colour of the labels on the shaded style.
const LABEL_INK_SHADED: Colour = Colour::new(0xf8, 0xfa, 0xfc);

/// Colour of the cell ids on the shaded style.
const CELL_INK_SHADED: Colour = Colour::new(0xfd, 0xe6, 0x8a);

/// Colour of the `X` axis of the direction triad.
const AXIS_X_INK: Colour = Colour::new(0xd6, 0x27, 0x28);

/// Colour of the `Y` axis of the direction triad.
const AXIS_Y_INK: Colour = Colour::new(0x2c, 0xa0, 0x2c);

/// Colour of the `Z` axis of the direction triad.
const AXIS_Z_INK: Colour = Colour::new(0x1f, 0x77, 0xb4);

/// Sentinel marking a polygon vertex inserted by the cutaway clipping.
const SRC_NONE: usize = usize::MAX;

/// Layers of markers and overlays drawn on top of the 3D scene.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Layers3D {
    /// Draws a dot at every point.
    pub point_dots: bool,

    /// Draws the id of every point.
    pub point_ids: bool,

    /// Shows the point marker within parentheses.
    pub point_marker: bool,

    /// Draws the id of every cell.
    pub cell_ids: bool,

    /// Shows the cell marker within parentheses.
    pub cell_marker: bool,

    /// Draws the marked edges.
    pub edge_markers: bool,

    /// Draws the marked faces.
    pub face_markers: bool,

    /// Draws outward normal vectors on the boundary faces.
    pub normal_vectors: bool,

    /// Draws the boundary edges as a heavy overlay.
    pub boundary_edges: bool,
}

/// Options of the figsvg 3D renderer.
#[derive(Clone, Debug)]
pub(crate) struct RenderOptions {
    /// Style of the drawing.
    pub style: Style3D,

    /// Optional cutaway plane `[a, b, c, d]` keeping the half-space `n · x <= d`.
    pub cutaway: Option<[f64; 4]>,

    /// Canvas width in page pixels.
    pub width: f64,

    /// Canvas height in page pixels.
    pub height: f64,

    /// Fits each page axis independently instead of keeping one uniform scale.
    pub unequal_exes: bool,

    /// Grows the projected window by this fraction of each extent on both sides.
    pub m_range: f64,

    /// Model window `(xmin, xmax, ymin, ymax, zmin, zmax)` used by the page fit.
    pub range_3d: Option<(f64, f64, f64, f64, f64, f64)>,

    /// Omits the floor grid.
    pub hide_3d_grid: bool,

    /// Fills the visible boundary faces.
    pub show_faces: bool,

    /// Strokes the cell outlines and the feature edges.
    pub show_cells: bool,

    /// Optional `(origin, size)` of the direction triad.
    pub triad: Option<([f64; 3], f64)>,

    /// Marker and overlay layers.
    pub layers: Layers3D,

    /// Multiplier to scale the length of the normal vectors.
    pub m_normal_vector: f64,

    /// Multiplier to scale the length of the marker leaders.
    pub m_normal_vector_marker: f64,
}

impl Default for RenderOptions {
    fn default() -> Self {
        Self {
            style: Style3D::Book,
            cutaway: None,
            width: 800.0,
            height: 600.0,
            unequal_exes: false,
            m_range: 0.2,
            range_3d: None,
            hide_3d_grid: true,
            show_faces: true,
            show_cells: true,
            triad: None,
            layers: Layers3D::default(),
            m_normal_vector: 0.05,
            m_normal_vector_marker: 0.1,
        }
    }
}

/// One polyline of the scene, either a straight segment or an isoparametric
/// curve with its control nodes.
#[derive(Clone, Debug, PartialEq)]
struct EdgePolyline {
    /// Control points in the order expected by [super::canvas2d::curve_commands].
    points: Vec<[f64; 3]>,

    /// Kind of the polyline; [GeoKind::Lin2] for a plain segment.
    kind: GeoKind,
}

impl EdgePolyline {
    /// Returns a straight segment between two points.
    fn segment(a: [f64; 3], b: [f64; 3]) -> Self {
        EdgePolyline {
            points: vec![a, b],
            kind: GeoKind::Lin2,
        }
    }
}

/// One unique cell face before any cutaway clipping.
#[derive(Clone, Debug)]
struct FaceRecord {
    /// Corner node ids in outward loop order.
    nodes: Vec<usize>,

    /// Corner coordinates in the same order.
    points: Vec<[f64; 3]>,

    /// Full control polyline of each corner edge, in loop order.
    edges: Vec<EdgePolyline>,

    /// Unit outward normal of the first owner.
    normal: [f64; 3],

    /// Number of cell faces using the face (`1` means exterior).
    uses: usize,

    /// Cell index of the first owner.
    cell: usize,

    /// Local face index of the first owner.
    sub: usize,
}

/// One polygon vertex tracked through Sutherland–Hodgman clipping.
#[derive(Clone, Copy, Debug)]
struct ClipVertex {
    /// World position, possibly inserted on a polygon edge.
    point: [f64; 3],

    /// Index of the original polygon corner, or [SRC_NONE] when inserted.
    source: usize,

    /// Original polygon edge that produced an inserted vertex.
    edge: usize,
}

/// The kept half-space `n · x <= d` of a cutaway view.
#[derive(Clone, Copy, Debug)]
struct CutPlane {
    /// Unit normal pointing toward the removed half-space.
    normal: [f64; 3],

    /// Offset `d` of the plane.
    offset: f64,

    /// Absolute tolerance in model units used for on-plane tests.
    eps: f64,
}

impl CutPlane {
    /// Returns the signed distance of a point to the plane.
    fn side(&self, point: [f64; 3]) -> f64 {
        dot(self.normal, point) - self.offset
    }
}

/// One drawn face polygon, already clipped to the cutaway plane if needed.
#[derive(Clone, Debug)]
struct FaceDraw {
    /// World polygon after clipping.
    polygon: Vec<[f64; 3]>,

    /// Page polygon of [FaceDraw::polygon].
    screen: Vec<[f64; 2]>,

    /// Outward normal of the face.
    normal: [f64; 3],

    /// Control polylines of the clipped corner edges.
    outline: Vec<EdgePolyline>,

    /// Control polylines of the feature edges of this face.
    features: Vec<EdgePolyline>,

    /// Painter depth key (face centroid along the view direction).
    depth: f64,

    /// `(cell index, local face index)` tie-break key.
    order: (usize, usize),
}

/// One unique corner edge of the exterior shell.
#[derive(Clone, Debug)]
struct EdgeDraw {
    /// Control polyline in the direction of its first owner.
    line: EdgePolyline,

    /// True when at least one adjacent face flags the edge as a feature.
    feature: bool,

    /// True when exactly one `cell` owns the edge, i.e. the edge is free on the
    /// boundary of the union of cells.
    open: bool,
}

/// Everything the 3D renderer needs to draw the scene.
#[derive(Clone, Debug)]
struct Scene3D {
    /// Boundary faces, painter-sorted once projected.
    exterior: Vec<FaceDraw>,

    /// Faces exposed by the cutaway, always painted last.
    cut_faces: Vec<FaceDraw>,

    /// Outline of the cut faces.
    cut_lines: Vec<([f64; 3], [f64; 3])>,

    /// Unique corner edges of the exterior shell.
    edges: Vec<EdgeDraw>,

    /// Unique faces before clipping, in extraction order.
    faces: Vec<FaceRecord>,

    /// Cutaway plane, when one was requested.
    cut: Option<CutPlane>,
}

/// Renders a 3D mesh on the figsvg canvas.
///
/// The camera orientation comes from the caller and the page mapping is fitted
/// here, so the same camera can project annotation points after the call.
///
/// # Errors
///
/// Returns an error when the mesh has no cells, references a missing node,
/// holds a non-finite coordinate, has no drawable face or cable, projects to a
/// degenerate figure, or when the cutaway plane is invalid.
pub(crate) fn render_mesh_3d(
    mesh: &Mesh,
    canvas: &mut Canvas,
    camera: &mut Camera3D,
    opts: &RenderOptions,
) -> Result<(), StrError> {
    let prepared = prepare_scene(mesh, camera, opts)?;
    draw_scene(
        &prepared.scene,
        camera,
        mesh,
        &prepared.cables,
        prepared.diagonal,
        prepared.window,
        opts,
        canvas,
    );
    Ok(())
}

/// A scene projected to the page, ready to be drawn.
struct Prepared {
    /// Painter-sorted scene.
    scene: Scene3D,

    /// 1D cells drawn on top of the scene.
    cables: Vec<EdgePolyline>,

    /// Length of the diagonal of the model bounding box.
    diagonal: f64,

    /// Model window used by the page fit and the floor grid.
    window: (f64, f64, f64, f64, f64, f64),
}

/// Builds, clips, projects, and painter-sorts the scene.
fn prepare_scene(mesh: &Mesh, camera: &mut Camera3D, opts: &RenderOptions) -> Result<Prepared, StrError> {
    if mesh.cells.is_empty() {
        return Err("the mesh has no cells");
    }
    let (used, minimum, maximum) = collect_used_nodes(mesh)?;
    let diagonal = length(sub(maximum, minimum)).max(1.0e-12);
    let cut = build_cut_plane(opts.cutaway, diagonal)?;
    let cables = collect_cables(mesh);
    let mut scene = build_scene(mesh, camera, cut);
    if scene.exterior.is_empty() && scene.cut_faces.is_empty() && cables.is_empty() {
        return Err(if cut.is_some() {
            "the cutaway plane removes the whole mesh"
        } else {
            "the mesh has no drawable faces"
        });
    }

    // page fit: the projected extent of the range box, or of the used nodes
    let reference: Vec<[f64; 3]> = match opts.range_3d {
        Some((xmin, xmax, ymin, ymax, zmin, zmax)) => box_corners([xmin, ymin, zmin], [xmax, ymax, zmax]),
        None => used.iter().map(|&id| point3(&mesh.points[id])).collect(),
    };
    camera.fit_to_canvas(
        &reference,
        opts.width,
        opts.height,
        MARGIN_3D_PX,
        opts.unequal_exes,
        opts.m_range,
    );

    // project every polygon and reject a figure that collapses to lines
    let mut has_area = false;
    for face in scene.exterior.iter_mut() {
        project_face(face, camera)?;
        has_area = has_area || polygon_area(&face.screen).abs() > 1.0e-9;
    }
    for face in scene.cut_faces.iter_mut() {
        project_face(face, camera)?;
        has_area = has_area || polygon_area(&face.screen).abs() > 1.0e-9;
    }
    if !has_area && (!scene.exterior.is_empty() || !scene.cut_faces.is_empty()) {
        return Err("the mesh is degenerate in this view (every face collapses)");
    }

    // painter's algorithm: far faces first, ties broken by cell/face indices
    scene.exterior.sort_by(|a, b| {
        a.depth
            .total_cmp(&b.depth)
            .then(a.order.0.cmp(&b.order.0))
            .then(a.order.1.cmp(&b.order.1))
    });

    let window = match opts.range_3d {
        Some(range) => range,
        None => (minimum[0], maximum[0], minimum[1], maximum[1], minimum[2], maximum[2]),
    };
    Ok(Prepared {
        scene,
        cables,
        diagonal,
        window,
    })
}

/// Returns the coordinates of a mesh point as a 3D array.
fn point3(point: &Point) -> [f64; 3] {
    [
        point.coords.first().copied().unwrap_or(0.0),
        point.coords.get(1).copied().unwrap_or(0.0),
        point.coords.get(2).copied().unwrap_or(0.0),
    ]
}

/// Collects the sorted unique nodes used by the cells and their bounding box.
fn collect_used_nodes(mesh: &Mesh) -> Result<(Vec<usize>, [f64; 3], [f64; 3]), StrError> {
    let mut used: Vec<usize> = Vec::new();
    for cell in &mesh.cells {
        for &node in &cell.points {
            if node >= mesh.points.len() {
                return Err("the mesh references a node outside its point list");
            }
            used.push(node);
        }
    }
    used.sort_unstable();
    used.dedup();
    if used.is_empty() {
        return Err("the mesh has no referenced nodes");
    }
    let mut minimum = [f64::INFINITY; 3];
    let mut maximum = [f64::NEG_INFINITY; 3];
    for &node in &used {
        let point = point3(&mesh.points[node]);
        if !point.iter().all(|value| value.is_finite()) {
            return Err("the mesh has a non-finite node coordinate");
        }
        for k in 0..3 {
            minimum[k] = minimum[k].min(point[k]);
            maximum[k] = maximum[k].max(point[k]);
        }
    }
    Ok((used, minimum, maximum))
}

/// Builds the validated cutaway plane, if one was requested.
fn build_cut_plane(cutaway: Option<[f64; 4]>, diagonal: f64) -> Result<Option<CutPlane>, StrError> {
    let Some([a, b, c, d]) = cutaway else {
        return Ok(None);
    };
    if !(a.is_finite() && b.is_finite() && c.is_finite() && d.is_finite()) {
        return Err("the cutaway plane must have finite coefficients");
    }
    let normal = match normalize([a, b, c]) {
        Some(normal) => normal,
        None => return Err("the cutaway plane normal must be non-zero"),
    };
    Ok(Some(CutPlane {
        normal,
        offset: d,
        eps: 1.0e-9 * diagonal.max(1.0),
    }))
}

/// Returns the eight corners of a box.
fn box_corners(min: [f64; 3], max: [f64; 3]) -> Vec<[f64; 3]> {
    let mut corners = Vec::with_capacity(8);
    for k in 0..8 {
        let x = if k & 1 == 0 { min[0] } else { max[0] };
        let y = if k & 2 == 0 { min[1] } else { max[1] };
        let z = if k & 4 == 0 { min[2] } else { max[2] };
        corners.push([x, y, z]);
    }
    corners
}

/// Collects every 1D cell as a drawn polyline.
fn collect_cables(mesh: &Mesh) -> Vec<EdgePolyline> {
    let mut cables = Vec::new();
    for cell in &mesh.cells {
        let kind = cell.kind;
        if kind.ndim() != 1 || cell.points.len() < kind.nnode() {
            continue;
        }
        let mut points = Vec::with_capacity(kind.nnode());
        let mut valid = true;
        for m in 0..kind.nnode() {
            match mesh.points.get(cell.points[m]) {
                Some(point) => points.push(point3(point)),
                None => {
                    valid = false;
                    break;
                }
            }
        }
        if valid {
            cables.push(EdgePolyline { points, kind });
        }
    }
    cables
}

/// Extracts every unique face of the 3D and planar cells of a mesh.
///
/// Faces shared by two cells are recorded once, counting the uses; only
/// exterior faces (a single use) are shaded, while interior faces are available
/// to the cutaway as plane-aligned cross-sections.
fn extract_faces(mesh: &Mesh) -> Vec<FaceRecord> {
    let mut faces: Vec<FaceRecord> = Vec::new();
    let mut index: BTreeMap<Vec<usize>, usize> = BTreeMap::new();
    for (cell_index, cell) in mesh.cells.iter().enumerate() {
        let kind = cell.kind;
        if cell.points.len() < kind.nnode() {
            continue;
        }
        let Some(edge_kind) = kind.edge_kind() else {
            continue;
        };
        match kind.ndim() {
            3 => {
                for f in 0..kind.nface() {
                    let count = kind.face_nedge();
                    let mut local = Vec::with_capacity(count);
                    for i in 0..count {
                        local.push(kind.face_node_id(f, i));
                    }
                    let mut edges = Vec::with_capacity(count);
                    let mut valid = true;
                    for k in 0..count {
                        let mut points = Vec::with_capacity(kind.edge_nnode());
                        for i in 0..kind.edge_nnode() {
                            let position = kind.face_edge_node_id(f, k, i);
                            match cell.points.get(position) {
                                Some(&node) if node < mesh.points.len() => {
                                    points.push(point3(&mesh.points[node]));
                                }
                                _ => {
                                    valid = false;
                                    break;
                                }
                            }
                        }
                        if !valid {
                            break;
                        }
                        edges.push(EdgePolyline {
                            points,
                            kind: edge_kind,
                        });
                    }
                    if valid {
                        record_face(mesh, &mut faces, &mut index, cell, cell_index, &local, f, edges);
                    }
                }
            }
            2 => {
                let count = kind.nedge();
                let local: Vec<usize> = (0..count).collect();
                let mut edges = Vec::with_capacity(count);
                let mut valid = true;
                for k in 0..count {
                    let mut points = Vec::with_capacity(kind.edge_nnode());
                    for i in 0..kind.edge_nnode() {
                        let position = kind.edge_node_id_inward(k, i);
                        match cell.points.get(position) {
                            Some(&node) if node < mesh.points.len() => {
                                points.push(point3(&mesh.points[node]));
                            }
                            _ => {
                                valid = false;
                                break;
                            }
                        }
                    }
                    if !valid {
                        break;
                    }
                    edges.push(EdgePolyline {
                        points,
                        kind: edge_kind,
                    });
                }
                if valid {
                    record_face(mesh, &mut faces, &mut index, cell, cell_index, &local, 0, edges);
                }
            }
            _ => {}
        }
    }
    faces
}

/// Records one face, merging it with an existing face that shares all corners.
#[allow(clippy::too_many_arguments)]
fn record_face(
    mesh: &Mesh,
    faces: &mut Vec<FaceRecord>,
    index: &mut BTreeMap<Vec<usize>, usize>,
    cell: &crate::mesh::Cell,
    cell_index: usize,
    local: &[usize],
    sub: usize,
    edges: Vec<EdgePolyline>,
) {
    if local.len() < 3 || edges.len() != local.len() {
        return;
    }
    let mut nodes = Vec::with_capacity(local.len());
    let mut points = Vec::with_capacity(local.len());
    for &position in local {
        match cell.points.get(position) {
            Some(&node) if node < mesh.points.len() => {
                let point = point3(&mesh.points[node]);
                if !point.iter().all(|value| value.is_finite()) {
                    return;
                }
                nodes.push(node);
                points.push(point);
            }
            _ => return,
        }
    }
    let normal = match polygon_normal(&points) {
        Some(normal) => normal,
        None => return,
    };
    let mut key = nodes.clone();
    key.sort_unstable();
    if let Some(&face) = index.get(&key) {
        faces[face].uses += 1;
        return;
    }
    let face = faces.len();
    index.insert(key, face);
    faces.push(FaceRecord {
        nodes,
        points,
        edges,
        normal,
        uses: 1,
        cell: cell_index,
        sub,
    });
}

/// Per-exterior-face edge flags: `true` for feature (dihedral > 30 degrees) and
/// open boundary edges. Interior faces have no entry.
fn boundary_features(faces: &[FaceRecord]) -> Vec<Option<Vec<bool>>> {
    let mut edge_faces: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (face, record) in faces.iter().enumerate() {
        if record.uses != 1 {
            continue;
        }
        let count = record.nodes.len();
        for i in 0..count {
            let a = record.nodes[i];
            let b = record.nodes[(i + 1) % count];
            if a == b {
                continue;
            }
            let key = (a.min(b), a.max(b));
            let list = edge_faces.entry(key).or_default();
            if !list.contains(&face) {
                list.push(face);
            }
        }
    }
    let mut features: Vec<Option<Vec<bool>>> = vec![None; faces.len()];
    for (face, record) in faces.iter().enumerate() {
        if record.uses != 1 {
            continue;
        }
        let count = record.nodes.len();
        let mut flags = vec![false; count];
        for i in 0..count {
            let a = record.nodes[i];
            let b = record.nodes[(i + 1) % count];
            if a == b {
                continue;
            }
            let key = (a.min(b), a.max(b));
            let list = match edge_faces.get(&key) {
                Some(list) => list,
                None => continue,
            };
            // one adjacent face: open boundary/silhouette; more than two:
            // non-manifold, drawn for safety; exactly two: dihedral angle
            let mut feature = list.len() != 2;
            if list.len() == 2 {
                let other = if list[0] == face { list[1] } else { list[0] };
                let cosine = dot(record.normal, faces[other].normal).clamp(-1.0, 1.0);
                feature = cosine < FEATURE_COSINE;
            }
            flags[i] = feature;
        }
        features[face] = Some(flags);
    }
    features
}

/// Builds the painter-sorted scene, applying the cutaway when requested.
fn build_scene(mesh: &Mesh, camera: &Camera3D, cut: Option<CutPlane>) -> Scene3D {
    let faces = extract_faces(mesh);
    let features = boundary_features(&faces);
    let camera_sees_cut = cut.is_some_and(|plane| dot(plane.normal, camera.view()) > 0.0);
    let mut exterior: Vec<FaceDraw> = Vec::new();
    let mut cut_faces: Vec<FaceDraw> = Vec::new();
    let mut cut_lines: Vec<([f64; 3], [f64; 3])> = Vec::new();

    // exterior boundary faces, clipped to the kept half-space when needed
    for (index, record) in faces.iter().enumerate() {
        if record.uses != 1 {
            continue;
        }
        let flags = match features[index].as_ref() {
            Some(flags) => flags.as_slice(),
            None => continue,
        };
        let order = (record.cell, record.sub);
        let mut add = |polygon: Vec<[f64; 3]>, outline: Vec<EdgePolyline>, edges: Vec<EdgePolyline>| {
            exterior.push(make_face_draw(camera, polygon, record.normal, outline, edges, order));
        };
        match cut {
            None => {
                let (outline, edge_lines) = unclipped_segments(record, flags);
                add(record.points.clone(), outline, edge_lines);
            }
            Some(plane) => {
                let kept = record
                    .points
                    .iter()
                    .filter(|point| plane.side(**point) <= plane.eps)
                    .count();
                if kept == 0 {
                    // the whole face is behind the plane: dropped
                    continue;
                }
                if kept == record.points.len() {
                    let (outline, edge_lines) = unclipped_segments(record, flags);
                    add(record.points.clone(), outline, edge_lines);
                    continue;
                }
                let vertices: Vec<ClipVertex> = record
                    .points
                    .iter()
                    .enumerate()
                    .map(|(i, point)| ClipVertex {
                        point: *point,
                        source: i,
                        edge: SRC_NONE,
                    })
                    .collect();
                let clipped = match clip_polygon(&vertices, &plane) {
                    Some(clipped) => clipped,
                    None => continue,
                };
                let polygon: Vec<[f64; 3]> = clipped.iter().map(|vertex| vertex.point).collect();
                if polygon_normal(&polygon).is_none() {
                    continue;
                }
                let (outline, edge_lines) = clipped_segments(&clipped, record, flags);
                add(polygon, outline, edge_lines);
            }
        }
    }

    // interior faces lying exactly in the cut plane: when the cut runs along
    // cell interfaces, they are the cross section and are painted like caps
    if let Some(plane) = cut {
        if camera_sees_cut {
            for record in faces.iter() {
                if record.uses < 2 {
                    continue;
                }
                let on_plane = record.points.iter().all(|point| plane.side(*point).abs() <= plane.eps);
                if !on_plane {
                    continue;
                }
                let count = record.points.len();
                for i in 0..count {
                    cut_lines.push((record.points[i], record.points[(i + 1) % count]));
                }
                cut_faces.push(make_face_draw(
                    camera,
                    record.points.clone(),
                    plane.normal,
                    Vec::new(),
                    Vec::new(),
                    (record.cell, record.sub),
                ));
            }
        }
    }

    // cross-section caps: the intersection of every straddling 3D cell with the
    // cut plane; together with the plane-aligned interior faces above they seal
    // the kept solid and paint the newly exposed interior warm amber
    if let Some(plane) = cut {
        if camera_sees_cut {
            for (cell_index, cell) in mesh.cells.iter().enumerate() {
                let kind = cell.kind;
                if kind.ndim() != 3 || cell.points.len() < kind.nnode() {
                    continue;
                }
                let mut corners = Vec::with_capacity(kind.nnode());
                let mut valid = true;
                for m in 0..kind.nnode() {
                    match mesh.points.get(cell.points[m]) {
                        Some(point) => corners.push(point3(point)),
                        None => {
                            valid = false;
                            break;
                        }
                    }
                }
                if !valid {
                    continue;
                }
                let edges: Vec<(usize, usize)> = (0..kind.nedge())
                    .map(|e| (kind.edge_node_id(e, 0), kind.edge_node_id(e, 1)))
                    .collect();
                let cap = match cap_polygon(&corners, &edges, &plane) {
                    Some(cap) => cap,
                    None => continue,
                };
                if polygon_normal(&cap).is_none() {
                    continue;
                }
                let count = cap.len();
                for i in 0..count {
                    cut_lines.push((cap[i], cap[(i + 1) % count]));
                }
                cut_faces.push(make_face_draw(
                    camera,
                    cap,
                    plane.normal,
                    Vec::new(),
                    Vec::new(),
                    (cell_index, kind.nnode()),
                ));
            }
        }
    }

    let edges = collect_edges(&faces, &features);
    Scene3D {
        exterior,
        cut_faces,
        cut_lines,
        edges,
        faces,
        cut,
    }
}

/// Builds one painter item from a world-space polygon and its edge polylines.
fn make_face_draw(
    camera: &Camera3D,
    polygon: Vec<[f64; 3]>,
    normal: [f64; 3],
    outline: Vec<EdgePolyline>,
    features: Vec<EdgePolyline>,
    order: (usize, usize),
) -> FaceDraw {
    let depth = camera.centroid_depth(&polygon);
    FaceDraw {
        polygon,
        screen: Vec::new(),
        normal,
        outline,
        features,
        depth,
        order,
    }
}

/// Unclipped outline and feature segments of a face.
fn unclipped_segments(record: &FaceRecord, flags: &[bool]) -> (Vec<EdgePolyline>, Vec<EdgePolyline>) {
    let mut features = Vec::new();
    for (k, edge) in record.edges.iter().enumerate() {
        if flags.get(k).copied().unwrap_or(false) {
            features.push(edge.clone());
        }
    }
    (record.edges.clone(), features)
}

/// Clipped outline and feature segments, mapped back to the original face edges.
fn clipped_segments(
    vertices: &[ClipVertex],
    record: &FaceRecord,
    flags: &[bool],
) -> (Vec<EdgePolyline>, Vec<EdgePolyline>) {
    let count = vertices.len();
    let original_count = flags.len();
    let mut outline = Vec::new();
    let mut features = Vec::new();
    if count < 2 || original_count == 0 {
        return (outline, features);
    }
    for i in 0..count {
        let a = vertices[i];
        let b = vertices[(i + 1) % count];
        let edge = if a.source != SRC_NONE && b.source != SRC_NONE {
            if (a.source + 1) % original_count == b.source {
                Some(a.source)
            } else {
                None
            }
        } else if a.source == SRC_NONE && b.source != SRC_NONE {
            if a.edge != SRC_NONE && (a.edge + 1) % original_count == b.source {
                Some(a.edge)
            } else {
                None
            }
        } else if a.source != SRC_NONE && b.source == SRC_NONE {
            if b.edge == a.source {
                Some(a.source)
            } else {
                None
            }
        } else if a.edge != SRC_NONE && a.edge == b.edge {
            Some(a.edge)
        } else {
            None
        };
        let Some(edge) = edge else {
            continue;
        };
        if edge >= original_count {
            continue;
        }
        // a whole original edge keeps its control nodes, so a curve stays curved
        // under the cutaway; a partially removed edge is drawn as a chord
        let whole = a.source != SRC_NONE && b.source != SRC_NONE && (a.source + 1) % original_count == b.source;
        let line = if whole {
            record.edges[edge].clone()
        } else {
            EdgePolyline::segment(a.point, b.point)
        };
        if flags[edge] {
            features.push(line.clone());
        }
        outline.push(line);
    }
    (outline, features)
}

/// Collects the unique corner edges of the exterior shell.
///
/// An edge is `open` when only one cell owns it. A closed skin still has two
/// exterior faces on every edge, so counting cells rather than faces is what
/// distinguishes a free edge of the union from an edge interior to it.
fn collect_edges(faces: &[FaceRecord], features: &[Option<Vec<bool>>]) -> Vec<EdgeDraw> {
    let mut map: BTreeMap<(usize, usize), EdgeDraw> = BTreeMap::new();
    let mut cells: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (face, record) in faces.iter().enumerate() {
        if record.uses != 1 {
            continue;
        }
        let flags = match features[face].as_ref() {
            Some(flags) => flags,
            None => continue,
        };
        let count = record.nodes.len();
        for i in 0..count {
            let a = record.nodes[i];
            let b = record.nodes[(i + 1) % count];
            if a == b {
                continue;
            }
            let key = (a.min(b), a.max(b));
            let flagged = flags.get(i).copied().unwrap_or(false);
            let item = map.entry(key).or_insert_with(|| EdgeDraw {
                line: record.edges[i].clone(),
                feature: flagged,
                open: false,
            });
            item.feature = item.feature || flagged;
            let owners = cells.entry(key).or_default();
            if !owners.contains(&record.cell) {
                owners.push(record.cell);
            }
        }
    }
    map.into_iter()
        .map(|(key, mut item)| {
            item.open = cells.get(&key).is_some_and(|owners| owners.len() == 1);
            item
        })
        .collect()
}

/// Sutherland–Hodgman clip of a face polygon against the kept half-space.
///
/// Returns `None` when nothing of the face survives (fully behind the plane) or
/// when the clipped remainder collapses below a triangle.
fn clip_polygon(vertices: &[ClipVertex], plane: &CutPlane) -> Option<Vec<ClipVertex>> {
    let count = vertices.len();
    if count < 3 {
        return None;
    }
    let tolerance = plane.eps * 0.25;
    let mut output: Vec<ClipVertex> = Vec::with_capacity(count + 2);
    for i in 0..count {
        let a = vertices[i];
        let b = vertices[(i + 1) % count];
        let side_a = plane.side(a.point);
        let side_b = plane.side(b.point);
        let a_kept = side_a <= plane.eps;
        let b_kept = side_b <= plane.eps;
        if a_kept {
            push_clip_vertex(&mut output, a, tolerance);
        }
        if a_kept != b_kept {
            let denominator = side_a - side_b;
            if denominator.abs() <= f64::MIN_POSITIVE {
                continue;
            }
            let t = (side_a / denominator).clamp(0.0, 1.0);
            let point = lerp(a.point, b.point, t);
            if !point.iter().all(|value| value.is_finite()) {
                return None;
            }
            let inserted = if distance(point, a.point) <= tolerance {
                a
            } else if distance(point, b.point) <= tolerance {
                b
            } else {
                ClipVertex {
                    point,
                    source: SRC_NONE,
                    edge: if a.source != SRC_NONE { a.source } else { a.edge },
                }
            };
            push_clip_vertex(&mut output, inserted, tolerance);
        }
    }
    if output.len() >= 2 {
        let first = output[0].point;
        let last = output[output.len() - 1].point;
        if distance(first, last) <= tolerance {
            output.pop();
        }
    }
    if output.len() < 3 {
        return None;
    }
    Some(output)
}

/// Pushes a clipped vertex unless it duplicates the previous one.
fn push_clip_vertex(output: &mut Vec<ClipVertex>, vertex: ClipVertex, tolerance: f64) {
    if let Some(last) = output.last() {
        if distance(last.point, vertex.point) <= tolerance {
            return;
        }
    }
    output.push(vertex);
}

/// Pushes a point unless an equivalent one is already stored.
fn push_unique_point(points: &mut Vec<[f64; 3]>, point: [f64; 3], tolerance: f64) {
    if points.iter().any(|existing| distance(*existing, point) <= tolerance) {
        return;
    }
    points.push(point);
}

/// Cross-section polygon of a 3D cell and the cutaway plane.
///
/// Only cells strictly straddling the plane produce a cap, so cells that merely
/// touch the plane do not emit a spurious warm face.
fn cap_polygon(corners: &[[f64; 3]], edges: &[(usize, usize)], plane: &CutPlane) -> Option<Vec<[f64; 3]>> {
    let tolerance = plane.eps * 0.25;
    let mut sides = Vec::with_capacity(corners.len());
    let mut has_kept = false;
    let mut has_removed = false;
    for corner in corners {
        let side = plane.side(*corner);
        if side < -plane.eps {
            has_kept = true;
        }
        if side > plane.eps {
            has_removed = true;
        }
        sides.push(side);
    }
    if !(has_kept && has_removed) {
        return None;
    }
    let mut points: Vec<[f64; 3]> = Vec::new();
    for &(first, second) in edges {
        if first >= corners.len() || second >= corners.len() {
            continue;
        }
        let side_a = sides[first];
        let side_b = sides[second];
        if side_a.abs() <= plane.eps {
            push_unique_point(&mut points, corners[first], tolerance);
        }
        if side_b.abs() <= plane.eps {
            push_unique_point(&mut points, corners[second], tolerance);
        }
        let crosses = (side_a < -plane.eps && side_b > plane.eps) || (side_a > plane.eps && side_b < -plane.eps);
        if crosses {
            let denominator = side_a - side_b;
            if denominator.abs() <= f64::MIN_POSITIVE {
                continue;
            }
            let t = (side_a / denominator).clamp(0.0, 1.0);
            let point = lerp(corners[first], corners[second], t);
            if point.iter().all(|value| value.is_finite()) {
                push_unique_point(&mut points, point, tolerance);
            }
        }
    }
    if points.len() < 3 {
        return None;
    }
    order_planar_polygon(points, plane.normal)
}

/// Orders coplanar points counter-clockwise around their centroid, seen from
/// `normal`, producing a deterministic simple polygon for convex cross-sections.
fn order_planar_polygon(mut points: Vec<[f64; 3]>, normal: [f64; 3]) -> Option<Vec<[f64; 3]>> {
    let unit_normal = normalize(normal)?;
    let helper = if unit_normal[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let axis = normalize(cross(unit_normal, helper))?;
    let other = cross(unit_normal, axis);
    let mut centroid = [0.0; 3];
    for point in &points {
        for (k, value) in point.iter().enumerate() {
            centroid[k] += value;
        }
    }
    let count = points.len() as f64;
    for value in centroid.iter_mut() {
        *value /= count;
    }
    points.sort_by(|a, b| {
        let offset_a = sub(*a, centroid);
        let offset_b = sub(*b, centroid);
        let angle_a = dot(offset_a, other).atan2(dot(offset_a, axis));
        let angle_b = dot(offset_b, other).atan2(dot(offset_b, axis));
        angle_a
            .total_cmp(&angle_b)
            .then(a[0].total_cmp(&b[0]))
            .then(a[1].total_cmp(&b[1]))
            .then(a[2].total_cmp(&b[2]))
    });
    Some(points)
}

/// Projects a face polygon to page coordinates, rejecting non-finite output.
fn project_face(face: &mut FaceDraw, camera: &Camera3D) -> Result<(), StrError> {
    face.screen.clear();
    for point in &face.polygon {
        let [x, y] = camera.map(*point);
        if !x.is_finite() || !y.is_finite() {
            return Err("the mesh cannot be projected to a finite figure");
        }
        face.screen.push([x, y]);
    }
    Ok(())
}

/// Returns the unit outward normal of a planar polygon (Newell's method).
fn polygon_normal(points: &[[f64; 3]]) -> Option<[f64; 3]> {
    let count = points.len();
    if count < 3 {
        return None;
    }
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    for i in 0..count {
        let a = points[i];
        let b = points[(i + 1) % count];
        nx += (a[1] - b[1]) * (a[2] + b[2]);
        ny += (a[2] - b[2]) * (a[0] + b[0]);
        nz += (a[0] - b[0]) * (a[1] + b[1]);
    }
    normalize([nx, ny, nz])
}

/// Area of a polygon projected on the page (shoelace formula, signed).
fn polygon_area(points: &[[f64; 2]]) -> f64 {
    let count = points.len();
    if count < 3 {
        return 0.0;
    }
    let mut twice = 0.0;
    for i in 0..count {
        let a = points[i];
        let b = points[(i + 1) % count];
        twice += a[0] * b[1] - b[0] * a[1];
    }
    0.5 * twice
}

/// Returns a stroke that paints nothing, used for fill-only shapes.
fn no_stroke(colour: Colour) -> Stroke {
    Stroke {
        width: 0.0,
        colour,
        dash: None,
    }
}

/// Returns a solid stroke.
fn solid(width: f64, colour: Colour) -> Stroke {
    Stroke {
        width,
        colour,
        dash: None,
    }
}

/// Draws one polyline, evaluating the quadratic and cubic edge formulas on the
/// projected control points.
fn draw_polyline(canvas: &mut Canvas, camera: &Camera3D, line: &EdgePolyline, stroke: &Stroke) {
    if line.points.len() < 2 {
        return;
    }
    let points: Vec<[f64; 2]> = line.points.iter().map(|point| camera.map(*point)).collect();
    edge_path(&points, line.kind, canvas, stroke);
}

/// Returns the stroke of the face outlines for the style.
fn face_stroke(style: Style3D) -> Stroke {
    match style {
        Style3D::Book => Stroke::hairline(),
        Style3D::Shaded => solid(0.4, FACE_INK),
    }
}

/// Returns the stroke of the feature edges for the style.
fn feature_stroke(style: Style3D) -> Stroke {
    match style {
        Style3D::Book => Stroke::medium(),
        Style3D::Shaded => solid(0.9, FEATURE_INK),
    }
}

/// Returns the stroke of the cut-section outline for the style.
fn cut_stroke(style: Style3D) -> Stroke {
    match style {
        Style3D::Book => Stroke::medium(),
        Style3D::Shaded => solid(0.8, CUT_INK),
    }
}

/// Returns the stroke of the boundary-edge overlay for the style.
fn boundary_stroke(style: Style3D) -> Stroke {
    match style {
        Style3D::Book => Stroke::medium(),
        Style3D::Shaded => solid(2.0, BOUNDARY_INK),
    }
}

/// Returns the stroke of a cable (a 1D cell) for the style.
fn cable_stroke(style: Style3D) -> Stroke {
    match style {
        Style3D::Book => Stroke::medium(),
        Style3D::Shaded => solid(1.0, LABEL_INK_SHADED),
    }
}

/// Returns the stroke of the floor grid for the style.
fn grid_stroke(style: Style3D) -> Stroke {
    match style {
        Style3D::Book => solid(HAIRLINE_PX, GRID_INK_BOOK),
        Style3D::Shaded => solid(HAIRLINE_PX, GRID_INK_SHADED),
    }
}

/// Returns the radius, stroke, and fill of a point dot.
fn point_dot(style: Style3D) -> (f64, Stroke, Colour) {
    match style {
        Style3D::Book => (1.6, Stroke::hairline(), Colour::WHITE),
        Style3D::Shaded => (2.2, solid(0.8, Colour::WHITE), NODE_INK),
    }
}

/// Returns the font size and colour of a point id.
fn point_label(style: Style3D) -> (f64, Colour) {
    match style {
        Style3D::Book => (6.5, Colour::BLACK),
        Style3D::Shaded => (7.0, LABEL_INK_SHADED),
    }
}

/// Returns the font size and colour of a cell id.
fn cell_label(style: Style3D) -> (f64, Colour) {
    match style {
        Style3D::Book => (7.0, Colour::BLACK),
        Style3D::Shaded => (8.0, CELL_INK_SHADED),
    }
}

/// Returns the font size and colour of an edge or face marker.
fn marker_label(style: Style3D) -> (f64, Colour) {
    match style {
        Style3D::Book => (9.0, Colour::BLACK),
        Style3D::Shaded => (9.0, LABEL_INK_SHADED),
    }
}

/// Returns the fill colour of a shaded face, blending between its base and
/// highlight with the fixed Lambertian light.
fn shade_face(is_cut: bool, normal: [f64; 3], light: [f64; 3]) -> Colour {
    let (base, highlight) = if is_cut {
        (WARM_BASE, WARM_HIGHLIGHT)
    } else {
        (COOL_BASE, COOL_HIGHLIGHT)
    };
    let intensity = match normalize(normal) {
        Some(unit) => (0.5 * (1.0 + dot(unit, light))).clamp(0.0, 1.0),
        None => 0.5,
    };
    mix_rgb(base, highlight, intensity)
}

/// Blends two 8-bit sRGB colours.
fn mix_rgb(base: Colour, highlight: Colour, t: f64) -> Colour {
    let blend = |first: u8, second: u8| -> u8 {
        let value = f64::from(first) + (f64::from(second) - f64::from(first)) * t;
        value.round().clamp(0.0, 255.0) as u8
    };
    Colour::new(
        blend(base.r, highlight.r),
        blend(base.g, highlight.g),
        blend(base.b, highlight.b),
    )
}

/// Draws the whole scene on the canvas.
#[allow(clippy::too_many_arguments)]
fn draw_scene(
    scene: &Scene3D,
    camera: &Camera3D,
    mesh: &Mesh,
    cables: &[EdgePolyline],
    diagonal: f64,
    window: (f64, f64, f64, f64, f64, f64),
    opts: &RenderOptions,
    canvas: &mut Canvas,
) {
    // opaque page: the figsvg canvas has no background of its own
    canvas.rect(
        0.0,
        0.0,
        opts.width,
        opts.height,
        &no_stroke(Colour::WHITE),
        Some(Colour::WHITE),
    );

    if !opts.hide_3d_grid {
        draw_grid(canvas, camera, window, opts.style);
    }

    let light = normalize(LIGHT_DIRECTION).unwrap_or([0.0, 0.0, 1.0]);
    let outline_stroke = face_stroke(opts.style);
    let feature_ink = feature_stroke(opts.style);

    // exterior faces, back to front, each followed by its feature edges so that
    // nearer faces hide the edges behind them
    for face in &scene.exterior {
        if opts.show_faces {
            let fill = match opts.style {
                Style3D::Book => Colour::WHITE,
                Style3D::Shaded => shade_face(false, face.normal, light),
            };
            canvas.polygon(&face.screen, &no_stroke(fill), Some(fill));
        }
        if opts.show_cells {
            for line in &face.outline {
                draw_polyline(canvas, camera, line, &outline_stroke);
            }
            for line in &face.features {
                draw_polyline(canvas, camera, line, &feature_ink);
            }
        }
    }

    // cross-section faces: always appended after the exterior shell because
    // they are the nearest surface wherever they project
    for face in &scene.cut_faces {
        let fill = match opts.style {
            Style3D::Book => CUT_BOOK_FILL,
            Style3D::Shaded => shade_face(true, face.normal, light),
        };
        canvas.polygon(&face.screen, &no_stroke(fill), Some(fill));
    }

    // warm cross-section outline drawn on top of the section mosaic
    if !scene.cut_lines.is_empty() {
        let stroke = cut_stroke(opts.style);
        for (a, b) in &scene.cut_lines {
            canvas.line(camera.map(*a), camera.map(*b), &stroke);
        }
    }

    // boundary edges: only the edges free on the boundary of the union of cells
    if opts.layers.boundary_edges {
        let stroke = boundary_stroke(opts.style);
        for edge in &scene.edges {
            if !edge.open {
                continue;
            }
            if let Some(plane) = scene.cut {
                let (a, b) = (edge.line.points[0], edge.line.points[edge.line.points.len() - 1]);
                if plane.side(a) > plane.eps || plane.side(b) > plane.eps {
                    continue;
                }
            }
            draw_polyline(canvas, camera, &edge.line, &stroke);
        }
    }

    // cables (1D cells) are geometry of their own and always show
    for cable in cables {
        draw_polyline(canvas, camera, cable, &cable_stroke(opts.style));
    }

    if opts.layers.normal_vectors {
        draw_normal_vectors(canvas, camera, scene, diagonal, opts);
    }
    if opts.layers.face_markers {
        draw_face_markers(canvas, camera, mesh, scene, diagonal, opts);
    }
    if opts.layers.edge_markers {
        draw_edge_markers(canvas, camera, mesh, opts.style, scene.cut);
    }
    if opts.layers.cell_ids {
        draw_cell_ids(canvas, camera, mesh, opts, scene.cut);
    }
    if opts.layers.point_dots {
        draw_point_dots(canvas, camera, mesh, opts.style, scene.cut);
    }
    if opts.layers.point_ids {
        draw_point_ids(canvas, camera, mesh, opts, scene.cut);
    }
    if let Some((origin, size)) = opts.triad {
        draw_triad(canvas, camera, origin, size);
    }
}

/// Draws faint grid lines on the `z = zmin` side of the model window.
fn draw_grid(canvas: &mut Canvas, camera: &Camera3D, window: (f64, f64, f64, f64, f64, f64), style: Style3D) {
    let (xmin, xmax, ymin, ymax, z, _) = window;
    if !(xmax > xmin && ymax > ymin) {
        return;
    }
    let stroke = grid_stroke(style);
    let x_ticks = nice_ticks(xmin, xmax, 6);
    let y_ticks = nice_ticks(ymin, ymax, 6);
    for x in x_ticks {
        let a = camera.map([x, ymin, z]);
        let b = camera.map([x, ymax, z]);
        canvas.line(a, b, &stroke);
    }
    for y in y_ticks {
        let a = camera.map([xmin, y, z]);
        let b = camera.map([xmax, y, z]);
        canvas.line(a, b, &stroke);
    }
    let corners = [[xmin, ymin, z], [xmax, ymin, z], [xmax, ymax, z], [xmin, ymax, z]];
    for i in 0..4 {
        let a = camera.map(corners[i]);
        let b = camera.map(corners[(i + 1) % 4]);
        canvas.line(a, b, &stroke);
    }
}

/// Draws the `X`, `Y`, and `Z` direction triad at a world point.
fn draw_triad(canvas: &mut Canvas, camera: &Camera3D, origin: [f64; 3], size: f64) {
    if !(size.is_finite() && size > 0.0) {
        return;
    }
    let base = camera.map(origin);
    for (axis, colour, label) in [
        ([1.0, 0.0, 0.0], AXIS_X_INK, "X"),
        ([0.0, 1.0, 0.0], AXIS_Y_INK, "Y"),
        ([0.0, 0.0, 1.0], AXIS_Z_INK, "Z"),
    ] {
        let tip = [
            origin[0] + size * axis[0],
            origin[1] + size * axis[1],
            origin[2] + size * axis[2],
        ];
        let at = camera.map(tip);
        canvas.line(base, at, &solid(1.33, colour));
        canvas.text(label, at, 9.0, Anchor::MiddleBaseline, colour);
    }
}

/// Draws a small arrow from `base` to `tip` in page coordinates.
fn draw_arrow(canvas: &mut Canvas, base: [f64; 2], tip: [f64; 2], colour: Colour) {
    let (dx, dy) = (tip[0] - base[0], tip[1] - base[1]);
    let length = f64::hypot(dx, dy);
    if !length.is_finite() || length <= 0.0 {
        return;
    }
    canvas.line(base, tip, &solid(0.53, colour));
    let (ux, uy) = (dx / length, dy / length);
    let head = 5.0f64.min(0.8 * length);
    let half = head / 3.0;
    let centre = [tip[0] - head * ux, tip[1] - head * uy];
    let left = [centre[0] - half * uy, centre[1] + half * ux];
    let right = [centre[0] + half * uy, centre[1] - half * ux];
    canvas.polygon(&[tip, left, right], &no_stroke(colour), Some(colour));
}

/// Draws the outward normal vectors of the boundary faces.
fn draw_normal_vectors(canvas: &mut Canvas, camera: &Camera3D, scene: &Scene3D, diagonal: f64, opts: &RenderOptions) {
    let size = diagonal * opts.m_normal_vector;
    if !(size.is_finite() && size > 0.0) {
        return;
    }
    for face in &scene.faces {
        if face.uses != 1 {
            continue;
        }
        if hidden_by_cut(scene.cut, &face.points) {
            continue;
        }
        let Some(centre) = centroid(&face.points) else {
            continue;
        };
        let tip = [
            centre[0] + size * face.normal[0],
            centre[1] + size * face.normal[1],
            centre[2] + size * face.normal[2],
        ];
        draw_arrow(canvas, camera.map(centre), camera.map(tip), NORMAL_INK);
    }
}

/// Draws the marked faces with a leader along their normal.
fn draw_face_markers(
    canvas: &mut Canvas,
    camera: &Camera3D,
    mesh: &Mesh,
    scene: &Scene3D,
    diagonal: f64,
    opts: &RenderOptions,
) {
    if mesh.marked_faces.is_empty() {
        return;
    }
    let mut by_key: BTreeMap<[usize; 4], usize> = BTreeMap::new();
    for (index, face) in scene.faces.iter().enumerate() {
        if face.uses == 1 {
            by_key.entry(face_key(&face.nodes)).or_insert(index);
        }
    }
    let (size, colour) = marker_label(opts.style);
    let s = diagonal * opts.m_normal_vector_marker;
    for &(marker, p1, p2, p3, p4) in &mesh.marked_faces {
        let key = face_key(&[p1, p2, p3, p4]);
        let Some(&index) = by_key.get(&key) else {
            continue;
        };
        let face = &scene.faces[index];
        if hidden_by_cut(scene.cut, &face.points) {
            continue;
        }
        let Some(centre) = centroid(&face.points) else {
            continue;
        };
        let tip = [
            centre[0] + s * face.normal[0],
            centre[1] + s * face.normal[1],
            centre[2] + s * face.normal[2],
        ];
        let base_page = camera.map(centre);
        let tip_page = camera.map(tip);
        canvas.line(base_page, tip_page, &solid(0.53, colour));
        canvas.text(&format!("{marker}"), tip_page, size, Anchor::MiddleBaseline, colour);
    }
}

/// Draws the marked edges at their projected midpoints.
fn draw_edge_markers(canvas: &mut Canvas, camera: &Camera3D, mesh: &Mesh, style: Style3D, cut: Option<CutPlane>) {
    let (size, colour) = marker_label(style);
    for &(marker, p1, p2) in &mesh.marked_edges {
        if p1 >= mesh.points.len() || p2 >= mesh.points.len() {
            continue;
        }
        let a = point3(&mesh.points[p1]);
        let b = point3(&mesh.points[p2]);
        let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
        if let Some(plane) = cut {
            if plane.side(mid) > plane.eps {
                continue;
            }
        }
        let at = camera.map(mid);
        canvas.text(&format!("{marker}"), at, size, Anchor::MiddleBaseline, colour);
    }
}

/// Draws the id of every cell at its projected centre.
fn draw_cell_ids(canvas: &mut Canvas, camera: &Camera3D, mesh: &Mesh, opts: &RenderOptions, cut: Option<CutPlane>) {
    let (size, colour) = cell_label(opts.style);
    for cell in &mesh.cells {
        let count = cell.points.len();
        if count == 0 {
            continue;
        }
        let mut centre = [0.0; 3];
        let mut valid = true;
        for &node in &cell.points {
            match mesh.points.get(node) {
                Some(point) => {
                    let p = point3(point);
                    for k in 0..3 {
                        centre[k] += p[k];
                    }
                }
                None => {
                    valid = false;
                    break;
                }
            }
        }
        if !valid {
            continue;
        }
        // the same weighted centres used by the 2D renderer for these kinds
        if cell.kind == GeoKind::Qua9 || cell.kind == GeoKind::Qua17 {
            if let (Some(a), Some(b)) = (cell.points.first(), cell.points.get(2)) {
                if a < &mesh.points.len() && b < &mesh.points.len() {
                    let p0 = point3(&mesh.points[*a]);
                    let p2 = point3(&mesh.points[*b]);
                    for k in 0..3 {
                        centre[k] = (3.0 * p0[k] + p2[k]) / 4.0;
                    }
                }
            }
        } else if cell.kind == GeoKind::Tri10 {
            if let (Some(a), Some(b)) = (cell.points.first(), cell.points.get(9)) {
                if a < &mesh.points.len() && b < &mesh.points.len() {
                    let p0 = point3(&mesh.points[*a]);
                    let p9 = point3(&mesh.points[*b]);
                    for k in 0..3 {
                        centre[k] = 0.5 * (p0[k] + p9[k]);
                    }
                }
            }
        } else {
            for k in 0..3 {
                centre[k] /= count as f64;
            }
        }
        if let Some(plane) = cut {
            if plane.side(centre) > plane.eps {
                continue;
            }
        }
        let at = camera.map(centre);
        let msg = if opts.layers.cell_marker {
            format!("{}({})", cell.id, cell.marker)
        } else {
            format!("{}", cell.id)
        };
        canvas.text(&msg, at, size, Anchor::MiddleBaseline, colour);
    }
}

/// Draws a dot at every point.
fn draw_point_dots(canvas: &mut Canvas, camera: &Camera3D, mesh: &Mesh, style: Style3D, cut: Option<CutPlane>) {
    let (radius, stroke, fill) = point_dot(style);
    for point in &mesh.points {
        let p = point3(point);
        if let Some(plane) = cut {
            if plane.side(p) > plane.eps {
                continue;
            }
        }
        canvas.circle(camera.map(p), radius, &stroke, Some(fill));
    }
}

/// Draws the id of every point.
fn draw_point_ids(canvas: &mut Canvas, camera: &Camera3D, mesh: &Mesh, opts: &RenderOptions, cut: Option<CutPlane>) {
    let (size, colour) = point_label(opts.style);
    for point in &mesh.points {
        let p = point3(point);
        if let Some(plane) = cut {
            if plane.side(p) > plane.eps {
                continue;
            }
        }
        let msg = if point.marker != 0 && opts.layers.point_marker {
            format!("{}({})", point.id, point.marker)
        } else {
            format!("{}", point.id)
        };
        canvas.text(&msg, camera.map(p), size, Anchor::MiddleBaseline, colour);
    }
}

/// Returns a `[usize; 4]` face key; a triangular face is padded with
/// [usize::MAX], following the mesh's marked-face convention.
fn face_key(nodes: &[usize]) -> [usize; 4] {
    let mut values: Vec<usize> = nodes.iter().copied().filter(|&node| node != SRC_NONE).collect();
    values.sort_unstable();
    let mut key = [SRC_NONE; 4];
    for (i, value) in values.into_iter().take(4).enumerate() {
        key[i] = value;
    }
    key
}

/// Returns the centroid of a point set.
fn centroid(points: &[[f64; 3]]) -> Option<[f64; 3]> {
    if points.is_empty() {
        return None;
    }
    let mut sum = [0.0; 3];
    for point in points {
        for k in 0..3 {
            sum[k] += point[k];
        }
    }
    let count = points.len() as f64;
    Some([sum[0] / count, sum[1] / count, sum[2] / count])
}

/// Returns true when every point is on the removed side of the cutaway plane.
fn hidden_by_cut(cut: Option<CutPlane>, points: &[[f64; 3]]) -> bool {
    match cut {
        Some(plane) => points.iter().all(|point| plane.side(*point) > plane.eps),
        None => false,
    }
}

/// Returns `a - b`.
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Returns the cross product of two 3D vectors.
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Returns the length of a 3D vector.
fn length(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Returns the distance between two 3D points.
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    length(sub(a, b))
}

/// Interpolates a straight line between two 3D points.
fn lerp(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    [
        a[0] + t * (b[0] - a[0]),
        a[1] + t * (b[1] - a[1]),
        a[2] + t * (b[2] - a[2]),
    ]
}

/// Normalizes a vector; `None` when it is zero or non-finite.
fn normalize(a: [f64; 3]) -> Option<[f64; 3]> {
    let size = length(a);
    if !size.is_finite() || size <= f64::MIN_POSITIVE {
        return None;
    }
    Some([a[0] / size, a[1] / size, a[2] / size])
}

#[cfg(test)]
mod tests {
    use super::super::canvas2d::{curve_commands, CurveCommand};
    use super::*;
    use crate::mesh::{Cell, Samples};

    fn point(id: usize, coords: [f64; 3]) -> Point {
        Point {
            id,
            marker: 0,
            coords: vec![coords[0], coords[1], coords[2]],
        }
    }

    fn mesh(points: &[[f64; 3]], cells: &[(GeoKind, Vec<usize>)]) -> Mesh {
        Mesh {
            ndim: 3,
            points: points.iter().enumerate().map(|(i, p)| point(i, *p)).collect(),
            cells: cells
                .iter()
                .enumerate()
                .map(|(i, (kind, nodes))| Cell {
                    id: i,
                    marker: 0,
                    kind: *kind,
                    points: nodes.clone(),
                })
                .collect(),
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        }
    }

    const CUBE: [[f64; 3]; 8] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];

    fn unit_cube() -> Mesh {
        mesh(&CUBE, &[(GeoKind::Hex8, vec![0, 1, 2, 3, 4, 5, 6, 7])])
    }

    fn two_hex_cubes() -> Mesh {
        let mut points = CUBE.to_vec();
        points.extend_from_slice(&[[2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [2.0, 0.0, 1.0], [2.0, 1.0, 1.0]]);
        mesh(
            &points,
            &[
                (GeoKind::Hex8, vec![0, 1, 2, 3, 4, 5, 6, 7]),
                (GeoKind::Hex8, vec![1, 8, 9, 2, 5, 10, 11, 6]),
            ],
        )
    }

    /// A `Hex20` cube whose bottom-front mid-edge node bulges upward.
    fn hex20_bulged() -> Mesh {
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.5, 0.0, 0.4],
            [1.0, 0.5, 0.0],
            [0.5, 1.0, 0.0],
            [0.0, 0.5, 0.0],
            [0.5, 0.0, 1.0],
            [1.0, 0.5, 1.0],
            [0.5, 1.0, 1.0],
            [0.0, 0.5, 1.0],
            [0.0, 0.0, 0.5],
            [1.0, 0.0, 0.5],
            [1.0, 1.0, 0.5],
            [0.0, 1.0, 0.5],
        ];
        let nodes: Vec<usize> = (0..20).collect();
        mesh(&points, &[(GeoKind::Hex20, nodes)])
    }

    fn options() -> RenderOptions {
        RenderOptions {
            m_range: 0.0,
            ..RenderOptions::default()
        }
    }

    fn iso_camera() -> Camera3D {
        Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG)
    }

    fn render(mesh: &Mesh, opts: &RenderOptions) -> (String, Camera3D) {
        let mut camera = iso_camera();
        let mut canvas = Canvas::new(opts.width, opts.height);
        render_mesh_3d(mesh, &mut canvas, &mut camera, opts).unwrap();
        (canvas.finish(), camera)
    }

    fn scene_of(mesh: &Mesh) -> Scene3D {
        let camera = iso_camera();
        build_scene(mesh, &camera, None)
    }

    #[test]
    fn a_unit_cube_has_six_faces_and_twelve_feature_edges() {
        let scene = scene_of(&unit_cube());
        assert_eq!(scene.faces.len(), 6);
        assert_eq!(scene.exterior.len(), 6);
        assert_eq!(scene.edges.len(), 12);
        assert_eq!(scene.edges.iter().filter(|edge| edge.feature).count(), 12);
        assert_eq!(scene.cut_faces.len(), 0);
    }

    #[test]
    fn the_open_flag_marks_the_free_edges_of_two_hex8() {
        let mesh = Samples::two_hex8();
        let scene = scene_of(&mesh);
        // the skin has the 12 edges of the union box, but the mesh splits each of
        // its four vertical edges at the shared plane, so 16 mesh edges cover them;
        // the four edges of the shared plane z = 1 are interior to the union
        assert_eq!(scene.edges.len(), 20);

        let ends = |edge: &EdgeDraw| {
            let first = edge.line.points[0];
            let last = edge.line.points[edge.line.points.len() - 1];
            (first, last)
        };
        let both_at = |edge: &EdgeDraw, z: f64| {
            let (first, last) = ends(edge);
            first[2] == z && last[2] == z
        };
        let one_at = |edge: &EdgeDraw, z: f64| {
            let (first, last) = ends(edge);
            (first[2] == z) != (last[2] == z)
        };

        // the feature layer is unchanged: the ring edges are coplanar and the
        // other 16 edges are perpendicular to their neighbours
        assert_eq!(scene.edges.iter().filter(|edge| edge.feature).count(), 16);

        // only the free edges of the union are open: 4 bottom + 4 top + the 8
        // vertical segments that meet at the shared plane
        let open: Vec<&EdgeDraw> = scene.edges.iter().filter(|edge| edge.open).collect();
        assert_eq!(open.len(), 16);
        assert_eq!(open.iter().filter(|edge| both_at(edge, 0.0)).count(), 4);
        assert_eq!(open.iter().filter(|edge| both_at(edge, 2.0)).count(), 4);
        assert_eq!(open.iter().filter(|edge| one_at(edge, 1.0)).count(), 8);
        assert!(
            open.iter().all(|edge| !both_at(edge, 1.0)),
            "no open edge may lie entirely on the shared plane"
        );

        // the four ring edges at z = 1 are adjacent to both cells, hence closed
        let closed: Vec<&EdgeDraw> = scene.edges.iter().filter(|edge| !edge.open).collect();
        assert_eq!(closed.len(), 4);
        assert!(closed.iter().all(|edge| both_at(edge, 1.0)));
    }

    #[test]
    fn the_book_and_shaded_styles_are_deterministic_and_distinct() {
        let mesh = unit_cube();
        let mut book = options();
        book.style = Style3D::Book;
        let (first, _) = render(&mesh, &book);
        let (second, _) = render(&mesh, &book);
        assert_eq!(first, second);
        assert_eq!(first.matches("<polygon").count(), 6);

        let mut shaded = options();
        shaded.style = Style3D::Shaded;
        let (first_shaded, _) = render(&mesh, &shaded);
        let (second_shaded, _) = render(&mesh, &shaded);
        assert_eq!(first_shaded, second_shaded);
        assert_eq!(first_shaded.matches("<polygon").count(), 6);
        assert_ne!(first, first_shaded);
        assert!(first.contains("fill=\"#ffffff\""));
        // every cube face is lit differently, so at least one cool tone is painted
        let light = normalize(LIGHT_DIRECTION).unwrap();
        let painted = [
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0],
        ]
        .iter()
        .any(|normal| first_shaded.contains(&format!("fill=\"{}\"", shade_face(false, *normal, light).to_hex())));
        assert!(painted, "the shaded style must paint a cool tone");
    }

    #[test]
    fn the_painter_order_puts_far_faces_before_near_faces() {
        let mesh = unit_cube();
        let opts = options();
        let mut camera = iso_camera();
        let prepared = prepare_scene(&mesh, &mut camera, &opts).unwrap();
        let faces = &prepared.scene.exterior;
        assert_eq!(faces.len(), 6);
        for pair in faces.windows(2) {
            assert!(pair[0].depth <= pair[1].depth);
        }
        let far = faces.first().unwrap();
        let near = faces.last().unwrap();
        assert!(!faces.is_empty());
        assert!(far.depth < near.depth);
        // the far face is the one facing away from the camera
        assert!(dot(far.normal, camera.view()) < 0.0);
        assert!(dot(near.normal, camera.view()) > 0.0);
    }

    #[test]
    fn the_cutaway_keeps_the_kept_half_space_and_fills_the_cap() {
        let mesh = unit_cube();
        let mut opts = options();
        opts.cutaway = Some([1.0, 0.0, 0.0, 0.5]);
        opts.style = Style3D::Book;
        let prepared = {
            let mut camera = iso_camera();
            prepare_scene(&mesh, &mut camera, &opts).unwrap()
        };
        let scene = &prepared.scene;
        assert_eq!(scene.exterior.len(), 5);
        assert_eq!(scene.cut_faces.len(), 1);
        for face in &scene.exterior {
            for point in &face.polygon {
                assert!(point[0] <= 0.5 + 1.0e-9, "a removed point survived at {point:?}");
            }
        }
        for point in &scene.cut_faces[0].polygon {
            assert!((point[0] - 0.5).abs() < 1.0e-9);
        }

        let (svg, _) = render(&mesh, &opts);
        assert_eq!(svg.matches("<polygon").count(), 6);
        assert!(svg.contains(&format!("fill=\"{}\"", CUT_BOOK_FILL.to_hex())));
        assert!(svg.contains(&format!("stroke=\"{}\"", cut_stroke(Style3D::Book).colour.to_hex())));

        // the shaded style paints the same cap with the warm palette
        let mut shaded = opts.clone();
        shaded.style = Style3D::Shaded;
        let light = normalize(LIGHT_DIRECTION).unwrap();
        let warm = shade_face(true, [1.0, 0.0, 0.0], light);
        let (svg, _) = render(&mesh, &shaded);
        assert!(svg.contains(&format!("fill=\"{}\"", warm.to_hex())));
    }

    #[test]
    fn a_quadratic_edge_is_projected_as_a_curve() {
        let mesh = hex20_bulged();
        let opts = options();
        let mut camera = iso_camera();
        let prepared = prepare_scene(&mesh, &mut camera, &opts).unwrap();
        let line = prepared
            .scene
            .exterior
            .iter()
            .flat_map(|face| face.features.iter())
            .find(|line| line.points.len() == 3 && line.points[2] == [0.5, 0.0, 0.4])
            .expect("the bulged edge must be a feature");
        assert_eq!(line.kind, GeoKind::Lin3);

        let projected: Vec<[f64; 2]> = line.points.iter().map(|point| camera.map(*point)).collect();
        let commands = curve_commands(&projected, GeoKind::Lin3);
        assert_eq!(commands.len(), 2);
        let CurveCommand::Move(start) = commands[0] else {
            panic!("the first command must be a move");
        };
        let CurveCommand::Quadratic { ctrl, end } = commands[1] else {
            panic!("the second command must be a quadratic");
        };
        let middle = [
            0.25 * start[0] + 0.5 * ctrl[0] + 0.25 * end[0],
            0.25 * start[1] + 0.5 * ctrl[1] + 0.25 * end[1],
        ];
        let node = camera.map([0.5, 0.0, 0.4]);
        assert!((middle[0] - node[0]).abs() < 1.0e-9);
        assert!((middle[1] - node[1]).abs() < 1.0e-9);

        // the mid-edge node is far off the chord, so the curve is not a chord
        let chord = [0.5 * (start[0] + end[0]), 0.5 * (start[1] + end[1])];
        assert!(f64::hypot(middle[0] - chord[0], middle[1] - chord[1]) > 1.0);

        let (svg, _) = render(&mesh, &opts);
        assert!(svg.contains(" Q "), "the curved edge must be emitted as a quadratic");
    }

    #[test]
    fn two_cells_deduplicate_the_shared_face() {
        let scene = scene_of(&two_hex_cubes());
        assert_eq!(scene.faces.len(), 11);
        assert_eq!(scene.exterior.len(), 10);
        assert_eq!(scene.edges.len(), 20);
    }

    #[test]
    fn a_shell_and_a_cable_render_without_solid_cells() {
        // an isolated shell has only open boundary edges, so each of its four
        // edges is drawn once as an outline and once as an open-boundary feature
        let shell = mesh(
            &[[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]],
            &[(GeoKind::Qua4, vec![0, 1, 2, 3])],
        );
        let (svg, _) = render(&shell, &options());
        assert_eq!(svg.matches("<polygon").count(), 1);
        assert_eq!(svg.matches("<path").count(), 8);

        let cable = mesh(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], &[(GeoKind::Lin2, vec![0, 1])]);
        let (svg, _) = render(&cable, &options());
        assert_eq!(svg.matches("<polygon").count(), 0);
        assert_eq!(svg.matches("<path").count(), 1);
        assert!(svg.contains("d=\"M "));
    }

    #[test]
    fn invalid_and_degenerate_scenes_are_rejected() {
        let empty = Mesh {
            ndim: 3,
            points: vec![point(0, [0.0, 0.0, 0.0])],
            cells: Vec::new(),
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        let mut camera = iso_camera();
        assert_eq!(
            render_mesh_3d(&empty, &mut Canvas::new(100.0, 100.0), &mut camera, &options()).err(),
            Some("the mesh has no cells")
        );

        let collinear = mesh(
            &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]],
            &[(GeoKind::Tet4, vec![0, 1, 2, 3])],
        );
        let mut camera = iso_camera();
        assert!(render_mesh_3d(&collinear, &mut Canvas::new(100.0, 100.0), &mut camera, &options()).is_err());

        // a flat shell viewed exactly edge-on collapses to a line
        let flat = mesh(
            &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            &[(GeoKind::Tri3, vec![0, 1, 2])],
        );
        let mut camera = Camera3D::new(0.0, 0.0);
        assert_eq!(
            render_mesh_3d(&flat, &mut Canvas::new(100.0, 100.0), &mut camera, &options()).err(),
            Some("the mesh is degenerate in this view (every face collapses)")
        );

        // malformed meshes
        let missing = Mesh {
            ndim: 3,
            points: vec![point(0, [0.0, 0.0, 0.0])],
            cells: vec![Cell {
                id: 0,
                marker: 0,
                kind: GeoKind::Tet4,
                points: vec![0, 1, 2, 3],
            }],
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        let mut camera = iso_camera();
        assert_eq!(
            render_mesh_3d(&missing, &mut Canvas::new(100.0, 100.0), &mut camera, &options()).err(),
            Some("the mesh references a node outside its point list")
        );

        let no_nodes = Mesh {
            ndim: 3,
            points: vec![point(0, [0.0, 0.0, 0.0])],
            cells: vec![Cell {
                id: 0,
                marker: 0,
                kind: GeoKind::Lin2,
                points: Vec::new(),
            }],
            marked_edges: Vec::new(),
            marked_faces: Vec::new(),
        };
        let mut camera = iso_camera();
        assert_eq!(
            render_mesh_3d(&no_nodes, &mut Canvas::new(100.0, 100.0), &mut camera, &options()).err(),
            Some("the mesh has no referenced nodes")
        );

        let bad_coord = mesh(
            &[[f64::NAN, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            &[(GeoKind::Tet4, vec![0, 1, 2, 3])],
        );
        let mut camera = iso_camera();
        assert_eq!(
            render_mesh_3d(&bad_coord, &mut Canvas::new(100.0, 100.0), &mut camera, &options()).err(),
            Some("the mesh has a non-finite node coordinate")
        );

        let cube = unit_cube();
        for cutaway in [
            Some([0.0, 0.0, 0.0, 1.0]),
            Some([1.0, 0.0, 0.0, f64::INFINITY]),
            Some([1.0, 0.0, 0.0, -10.0]),
        ] {
            let mut opts = options();
            opts.cutaway = cutaway;
            let mut camera = iso_camera();
            assert!(
                render_mesh_3d(&cube, &mut Canvas::new(100.0, 100.0), &mut camera, &opts).is_err(),
                "the invalid cutaway {cutaway:?} was accepted"
            );
        }
    }

    #[test]
    fn the_grid_and_the_triad_are_optional_layers() {
        let mesh = unit_cube();
        let (plain, _) = render(&mesh, &options());

        let mut opts = options();
        opts.hide_3d_grid = false;
        opts.triad = Some(([0.0, 0.0, 0.0], 0.5));
        let (extra, _) = render(&mesh, &opts);
        assert!(extra.matches("<line").count() > plain.matches("<line").count());
        for axis in ["X", "Y", "Z"] {
            assert!(extra.contains(&format!(">{axis}</text>")), "the {axis} axis is missing");
        }
    }

    #[test]
    fn markers_and_ids_are_drawn_when_requested() {
        let mut mesh = unit_cube();
        mesh.points[0].marker = 7;
        mesh.cells[0].marker = 3;
        mesh.marked_edges.push((-100, 0, 1));
        mesh.marked_faces.push((-200, 0, 1, 2, 3));
        let mut opts = options();
        opts.style = Style3D::Shaded;
        opts.layers = Layers3D {
            point_dots: true,
            point_ids: true,
            point_marker: true,
            cell_ids: true,
            cell_marker: true,
            edge_markers: true,
            face_markers: true,
            normal_vectors: true,
            boundary_edges: true,
        };
        let (svg, _) = render(&mesh, &opts);
        assert_eq!(svg.matches("<circle").count(), 8);
        assert!(svg.contains(">0(7)</text>"), "the point marker is missing");
        assert!(svg.contains(">0(3)</text>"), "the cell marker is missing");
        assert!(svg.contains(">-100</text>"), "the edge marker is missing");
        assert!(svg.contains(">-200</text>"), "the face marker is missing");
        assert!(svg.contains(&format!("stroke=\"{}\"", NORMAL_INK.to_hex())));
        assert!(svg.contains(&format!("stroke=\"{}\"", BOUNDARY_INK.to_hex())));
    }

    #[test]
    fn the_markers_of_a_cut_view_skip_the_removed_side() {
        // keep x <= 0.5: points 0, 3, 4, 7 survive
        let mut mesh = unit_cube();
        mesh.marked_faces.push((-300, 0, 4, 7, 3));
        mesh.marked_faces.push((-400, 1, 2, 6, 5));
        let mut opts = options();
        opts.cutaway = Some([1.0, 0.0, 0.0, 0.5]);
        opts.layers = Layers3D {
            point_dots: true,
            point_ids: true,
            cell_ids: true,
            cell_marker: true,
            face_markers: true,
            boundary_edges: true,
            ..Layers3D::default()
        };
        let (svg, _) = render(&mesh, &opts);
        assert_eq!(svg.matches("<circle").count(), 4);
        for id in [0, 3, 4, 7] {
            assert!(svg.contains(&format!(">{id}</text>")), "the kept point {id} is missing");
        }
        for id in [1, 2, 5, 6] {
            assert!(
                !svg.contains(&format!(">{id}</text>")),
                "the removed point {id} is drawn"
            );
        }
        assert!(svg.contains(">-300</text>"), "the kept face marker is missing");
        assert!(!svg.contains(">-400</text>"), "the removed face marker is drawn");
        assert!(svg.contains(">0(0)</text>"), "the cell id is missing");
    }

    /// Two `Hex8` cells stacked along `z`, sharing the `z = 1` face.
    fn two_hex_cubes_stacked() -> Mesh {
        let mut points = CUBE.to_vec();
        points.extend_from_slice(&[[0.0, 0.0, 2.0], [1.0, 0.0, 2.0], [1.0, 1.0, 2.0], [0.0, 1.0, 2.0]]);
        mesh(
            &points,
            &[
                (GeoKind::Hex8, vec![0, 1, 2, 3, 4, 5, 6, 7]),
                (GeoKind::Hex8, vec![4, 5, 6, 7, 8, 9, 10, 11]),
            ],
        )
    }

    #[test]
    fn a_cut_along_a_cell_interface_paints_the_section() {
        let mesh = two_hex_cubes_stacked();
        let mut opts = options();
        opts.cutaway = Some([0.0, 0.0, 1.0, 1.0]);
        opts.style = Style3D::Shaded;
        let prepared = {
            let mut camera = iso_camera();
            prepare_scene(&mesh, &mut camera, &opts).unwrap()
        };
        let scene = &prepared.scene;
        // the bottom cell keeps its five faces; the interface is the section
        assert_eq!(scene.exterior.len(), 5);
        assert_eq!(scene.cut_faces.len(), 1);
        assert_eq!(scene.cut_faces[0].polygon.len(), 4);
        assert_eq!(scene.cut_lines.len(), 4);

        let light = normalize(LIGHT_DIRECTION).unwrap();
        let warm = shade_face(true, [0.0, 0.0, 1.0], light);
        let (svg, _) = render(&mesh, &opts);
        assert_eq!(svg.matches("<polygon").count(), 6);
        assert!(svg.contains(&format!("fill=\"{}\"", warm.to_hex())));
    }

    #[test]
    fn a_corner_cut_inserts_clipped_vertices() {
        let mesh = unit_cube();
        let mut opts = options();
        opts.cutaway = Some([1.0, 1.0, 1.0, 0.9]);
        let prepared = {
            let mut camera = iso_camera();
            prepare_scene(&mesh, &mut camera, &opts).unwrap()
        };
        let scene = &prepared.scene;
        // four corners are removed, so the cross-section is a hexagon
        assert_eq!(scene.cut_faces.len(), 1);
        assert_eq!(scene.cut_faces[0].polygon.len(), 6);
        // the three faces with one kept corner clip to pentagons and the other
        // three to triangles
        let pentagons = scene.exterior.iter().filter(|face| face.polygon.len() == 5).count();
        let triangles = scene.exterior.iter().filter(|face| face.polygon.len() == 3).count();
        assert_eq!(pentagons, 3);
        assert_eq!(triangles, 3);
        // the clipped outline keeps a polyline for every surviving corner edge
        for face in &scene.exterior {
            assert!(!face.outline.is_empty());
        }
    }
}
