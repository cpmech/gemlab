mod camera3d;
pub(crate) mod canvas2d;
pub(crate) mod render3d;
mod viewport;

pub use camera3d::{Camera3D, Style3D};
pub use canvas2d::Style2D;
pub use figsvg::{Anchor, Canvas, Colour, Stroke, Transform};
pub use viewport::Layout;

use super::canvas2d::{
    draw_cell_ids, draw_cells, draw_frame, draw_normal_vector, draw_point_dots, draw_point_ids, parse_colour,
    EDGE_MARKER_PX,
};
use super::{Features, Mesh};
use crate::mesh::Triangulation;
use crate::shapes::{GeoClass, GeoKind, Scratchpad};
use crate::StrError;
use figsvg::{
    Anchor as FigAnchor, Canvas as FigCanvas, Colour as FigColour, Stroke as FigStroke, Transform as FigTransform,
};
use plotpy::{Canvas as PlotCanvas, Curve, InsetAxes, Plot, Text};
use russell_lab::math::PI;
use russell_lab::{sort2, sort4, Vector};
use russell_tensor::Tensor1;
use std::ffi::OsStr;

/// Implements functions to draw cells, edges, and faces or the whole mesh
pub struct Draw<'a> {
    /// The plotpy structure to draw figures (plots)
    plot: Plot,

    /// Multiplier used to set the drawing area range
    m_range: f64,

    /// Tolerance to decide if an edge is horizontal or vertical
    tol_edge_marker: f64,

    /// Multiplier to scale the length of the normal vectors
    m_normal_vector: f64,

    /// Multiplier to scale the length of the normal vectors for markers
    m_normal_vector_marker: f64,

    /// Canvas to draw edges
    canvas_edges: PlotCanvas,

    /// Canvas to draw points (dot indicators)
    canvas_point_dots: Curve,

    /// Canvas to draw point ids
    canvas_point_ids: Text,

    /// Canvas to draw cell ids
    canvas_cell_ids: Text,

    /// Canvas to draw cells
    canvas_cells: PlotCanvas,

    /// Canvas to draw lin cells
    canvas_lin_cells: PlotCanvas,

    /// Canvas to draw shells (triangles and quadrilaterals in 3D)
    canvas_shells: PlotCanvas,

    /// Canvas to draw edge markers
    canvas_edge_markers: Text,

    /// Canvas to draw face markers lines
    canvas_edge_markers_lines: PlotCanvas,

    /// Canvas to draw face markers
    canvas_face_markers: Text,

    /// Canvas to draw face markers lines
    canvas_face_markers_lines: PlotCanvas,

    /// Canvas to draw normal vectors (2D)
    canvas_normals_2d: PlotCanvas,

    /// Canvas to draw normal vectors (3D)
    canvas_normals_3d: PlotCanvas,

    /// Canvas to draw boundary edges in 3D
    canvas_boundary_edges_3d: PlotCanvas,

    /// Canvas to draw boundary faces (3D)
    canvas_boundary_faces: PlotCanvas,

    /// Canvas to draw the glyph indicating the X-Y-Z directions in 3D plots
    ///
    /// Belongs to the plotpy 3D path, which the figsvg 3D renderer replaces; the
    /// figsvg renderer draws its own triad.
    #[allow(dead_code)]
    canvas_glyph_3d: PlotCanvas,

    /// Shows cells (wireframe in 3D)
    show_cells: bool,

    /// Shows cell ids
    show_cell_ids: bool,

    /// Shows cell marker within parenthesis
    show_cell_marker: bool,

    /// Shows point ids
    show_point_ids: bool,

    /// Shows point marker within parenthesis (if not zero)
    show_point_marker: bool,

    /// Shows point dots
    show_point_dots: bool,

    /// Shows edge markers
    show_edge_markers: bool,

    /// Shows face markers
    show_face_markers: bool,

    /// Shows normal vectors on boundaries
    show_normal_vectors: bool,

    /// Draws boundary edges (3D)
    show_boundary_edges_3d: bool,

    /// Draws boundary faces (3D)
    show_boundary_faces: bool,

    /// Shows the glyph indicating the X-Y-Z directions in 3D plots
    show_glyph_3d: bool,

    /// View the figure interactively in a window
    view: bool,

    /// Generates the plot without equal axes
    unequal_exes: bool,

    /// Specifies the camera elevation for 3D plots (default: 30 deg)
    camera_elevation: f64,

    /// Specifies the camera azimuth for 3D plots (default: 30 deg)
    camera_azimuth: f64,

    /// Hides the 3D grid and panes (make them transparent)
    hide_3d_grid: bool,

    /// Hides the axes (2D or 3D)
    hide_axes: bool,

    /// Origin point of the 3D glyph
    glyph_3d_origin: [f64; 3],

    /// Size of the 3D glyph
    glyph_3d_size: f64,

    /// Specifies the plot range (xmin, xmax, ymin, ymax)
    range_2d: Option<(f64, f64, f64, f64)>,

    /// Specifies the plot range (xmin, xmax, ymin, ymax, zmin, zmax)
    range_3d: Option<(f64, f64, f64, f64, f64, f64)>,

    /// Specifies the figure size in points
    size: Option<(f64, f64)>,

    /// Holds a (callback) function to perform some extra drawing on the plot area
    ///
    /// This callback belongs to the plotpy 3D path.
    ///
    /// The function is `|plot, before| {}` where:
    ///
    /// * `plot` -- the `plot` reference that can be used perform some extra drawings.
    /// * `before` -- **true** indicates that the callback function is being called before all other drawing functions.
    extra: Option<Box<dyn Fn(&mut Plot, bool) + 'a>>,

    /// Style of the figsvg 2D renderer
    style_2d: Style2D,

    /// Style of the figsvg 3D renderer
    style_3d: Style3D,

    /// Cutaway plane of the figsvg 3D renderer
    cutaway_3d: Option<[f64; 4]>,

    /// Figsvg canvas used by the 2D renderer, created on demand
    canvas_2d: Option<FigCanvas>,

    /// Layout used by the figsvg 2D renderer
    layout_2d: Option<Layout>,

    /// Holds a (callback) function to perform extra drawing on the figsvg 2D canvas
    ///
    /// The function is `|canvas, layout| {}` and is called after the mesh and
    /// before the file is saved.
    annotation: Option<Box<dyn Fn(&mut FigCanvas, &Layout) + 'a>>,

    /// Holds a (callback) function to perform extra drawing on the figsvg 3D canvas
    ///
    /// The function is `|canvas, camera| {}` and is called after the mesh and
    /// before the file is saved.
    annotation_3d: Option<Box<dyn Fn(&mut FigCanvas, &Camera3D) + 'a>>,

    /// Enables zooming a region of the plot (2D meshes only)
    ///
    /// Holds `((xmin, xmax, ymin, ymax), (u0, v0, w, h))` for the zoomed region; where:
    ///
    /// * `(xmin, xmax, ymin, ymax)` -- the region to be zoomed
    /// * `(u0, v0, w, h)` -- the position (normalized coordinates, `(u0, v0)` being the
    ///   bottom-left corner) and size (width,height) of the zoomed region
    zoom_2d: Option<((f64, f64, f64, f64), (f64, f64, f64, f64))>,

    /// Configures some characteristics of the zoom indicator
    ///
    /// Holds `(color, alpha, linewidth)` for the zoom indicator.
    zoom_indicator_config: (String, f64, f64),

    /// Holds a (callback) function to perform some extra drawing on the zoom area
    ///
    /// The function is `|inset| {}` where:
    ///
    /// * `inset` -- Is the InsetAxes reference for further configuration
    zoom_extra: Option<Box<dyn Fn(&mut InsetAxes) + 'a>>,
}

impl<'a> Draw<'a> {
    /// Allocates a new instance
    pub fn new() -> Self {
        let mut canvas_edges = PlotCanvas::new();
        let mut canvas_point_dots = Curve::new();
        let mut canvas_point_ids = Text::new();
        let mut canvas_cell_ids = Text::new();
        let mut canvas_cells = PlotCanvas::new();
        let mut canvas_lin_cells = PlotCanvas::new();
        let mut canvas_shells = PlotCanvas::new();
        let mut canvas_edge_markers = Text::new();
        let mut canvas_edge_markers_lines = PlotCanvas::new();
        let mut canvas_face_markers = Text::new();
        let mut canvas_face_markers_lines = PlotCanvas::new();
        let mut canvas_normals_2d = PlotCanvas::new();
        let mut canvas_normals_3d = PlotCanvas::new();
        let mut canvas_boundary_edges_3d = PlotCanvas::new();
        let mut canvas_boundary_faces = PlotCanvas::new();
        let canvas_glyph_3d = PlotCanvas::new();
        canvas_edges
            .set_face_color("None")
            .set_line_width(1.0)
            .set_edge_color("#2440cd");
        canvas_point_dots
            .set_marker_color("black")
            .set_marker_line_color("white")
            .set_marker_style("o")
            .set_line_style("None");
        canvas_point_ids
            .set_extra("clip_on=True")
            .set_color("red")
            .set_fontsize(7.0)
            .set_align_horizontal("center")
            .set_align_vertical("center")
            .set_bbox(true)
            .set_bbox_facecolor("white")
            .set_bbox_edgecolor("None")
            .set_bbox_style("round,pad=0.15");
        canvas_cell_ids
            .set_extra("clip_on=True")
            .set_color("#22971f")
            .set_fontsize(8.0)
            .set_align_horizontal("center")
            .set_align_vertical("center")
            .set_bbox(true)
            .set_bbox_facecolor("white")
            .set_bbox_edgecolor("None")
            .set_bbox_style("square,pad=0.15");
        canvas_cells
            .set_face_color("#e3f3ff")
            .set_edge_color("#0055d4")
            .set_line_width(1.0);
        canvas_lin_cells
            .set_face_color("None")
            .set_edge_color("#cd0000")
            .set_line_width(2.0);
        canvas_shells
            .set_edge_color("None")
            .set_face_color("#32b31880")
            .set_line_width(1.0);
        canvas_edge_markers
            .set_color("#000000ff")
            .set_fontsize(9.0)
            .set_align_horizontal("center")
            .set_align_vertical("center")
            .set_bbox(true)
            .set_bbox_facecolor("#fff0a3ff")
            .set_bbox_edgecolor("black")
            .set_bbox_style("square,pad=0.15");
        canvas_edge_markers_lines
            .set_edge_color("#000000ff")
            .set_line_width(1.0);
        canvas_face_markers
            .set_color("#000000ff")
            .set_fontsize(9.0)
            .set_align_horizontal("center")
            .set_align_vertical("center")
            .set_bbox(true)
            .set_bbox_facecolor("#aaffb5ff")
            .set_bbox_edgecolor("black")
            .set_bbox_style("square,pad=0.15");
        canvas_face_markers_lines
            .set_face_color("None")
            .set_edge_color("#000000ff")
            .set_line_width(1.0);
        canvas_normals_2d
            .set_face_color("None")
            .set_edge_color("#f400f4ff")
            .set_line_width(2.0)
            .set_arrow_scale(5.0)
            .set_arrow_style("->");
        canvas_normals_3d
            .set_face_color("None")
            .set_edge_color("#f400f4ff")
            .set_line_width(2.0);
        canvas_boundary_edges_3d.set_edge_color("#001a9eff").set_line_width(2.0);
        canvas_boundary_faces.set_edge_color("None").set_face_color("#0095ff80");
        Draw {
            plot: Plot::new(),
            m_range: 0.2,
            tol_edge_marker: 1e-3,
            m_normal_vector: 0.05,
            m_normal_vector_marker: 0.1,
            canvas_edges,
            canvas_point_dots,
            canvas_point_ids,
            canvas_cell_ids,
            canvas_cells,
            canvas_lin_cells,
            canvas_shells,
            canvas_edge_markers,
            canvas_edge_markers_lines,
            canvas_face_markers,
            canvas_face_markers_lines,
            canvas_normals_2d,
            canvas_normals_3d,
            canvas_boundary_edges_3d,
            canvas_boundary_faces,
            canvas_glyph_3d,
            show_cells: true,
            show_cell_ids: false,
            show_cell_marker: true,
            show_point_ids: false,
            show_point_marker: false,
            show_point_dots: false,
            show_edge_markers: false,
            show_face_markers: false,
            show_normal_vectors: false,
            show_boundary_edges_3d: false,
            show_boundary_faces: true,
            show_glyph_3d: false,
            view: false,
            unequal_exes: false,
            camera_elevation: 30.0,
            camera_azimuth: 30.0,
            hide_3d_grid: true,
            hide_axes: false,
            glyph_3d_size: 1.0,
            glyph_3d_origin: [0.0, 0.0, 0.0],
            range_2d: None,
            range_3d: None,
            size: None,
            extra: None,
            style_2d: Style2D::Book,
            style_3d: Style3D::Book,
            cutaway_3d: None,
            canvas_2d: None,
            layout_2d: None,
            annotation: None,
            annotation_3d: None,
            zoom_2d: None,
            zoom_indicator_config: ("#f9d835".to_string(), 1.0, 2.0),
            zoom_extra: None,
        }
    }

    /// Get a mutable reference to the canvas to draw edges
    pub fn get_canvas_edges(&mut self) -> &mut PlotCanvas {
        &mut self.canvas_edges
    }

    /// Get a mutable reference to the canvas to draw points
    pub fn get_canvas_points(&mut self) -> &mut Curve {
        &mut self.canvas_point_dots
    }

    /// Get a mutable reference to the canvas to draw point ids
    pub fn get_canvas_point_ids(&mut self) -> &mut Text {
        &mut self.canvas_point_ids
    }

    /// Get a mutable reference to the canvas to draw cell ids
    pub fn get_canvas_cell_ids(&mut self) -> &mut Text {
        &mut self.canvas_cell_ids
    }

    /// Get a mutable reference to the canvas to draw cells
    pub fn get_canvas_cells(&mut self) -> &mut PlotCanvas {
        &mut self.canvas_cells
    }

    /// Get a mutable reference to the canvas to draw lin cells
    pub fn get_canvas_lin_cells(&mut self) -> &mut PlotCanvas {
        &mut self.canvas_lin_cells
    }

    /// Get a mutable reference to the canvas to draw edge markers
    pub fn get_canvas_edge_markers(&mut self) -> &mut Text {
        &mut self.canvas_edge_markers
    }

    /// Get a mutable reference to the canvas to draw edge markers lines
    pub fn get_canvas_edge_markers_lines(&mut self) -> &mut PlotCanvas {
        &mut self.canvas_edge_markers_lines
    }

    /// Get a mutable reference to the canvas to draw face markers
    pub fn get_canvas_face_markers(&mut self) -> &mut Text {
        &mut self.canvas_face_markers
    }

    /// Get a mutable reference to the canvas to draw face markers lines
    pub fn get_canvas_face_markers_lines(&mut self) -> &mut PlotCanvas {
        &mut self.canvas_face_markers_lines
    }

    /// Get a mutable reference to the canvas to draw normals 2D
    pub fn get_canvas_normals_2d(&mut self) -> &mut PlotCanvas {
        &mut self.canvas_normals_2d
    }

    /// Get a mutable reference to the canvas to draw normals 3D
    pub fn get_canvas_normals_3d(&mut self) -> &mut PlotCanvas {
        &mut self.canvas_normals_3d
    }

    /// Get a mutable reference to the canvas tro draw boundary faces (3D)
    pub fn get_canvas_boundary_faces(&mut self) -> &mut PlotCanvas {
        &mut self.canvas_boundary_faces
    }

    /// Sets the multiplier used to set the drawing area range
    ///
    /// In 2D the multiplier grows the model window on both sides before it is
    /// fitted to the canvas; in 3D it grows the projected window by the same
    /// fraction of each extent.
    ///
    /// Default: `0.2`
    pub fn set_m_range(&mut self, value: f64) -> &mut Self {
        self.m_range = value;
        self
    }

    /// Sets the tolerance to decide if an edge is horizontal or vertical
    ///
    /// Default: `1e-3`
    pub fn set_tol_edge_marker(&mut self, value: f64) -> &mut Self {
        self.tol_edge_marker = value;
        self
    }

    /// Sets the multiplier to scale the length of the normal vectors
    ///
    /// Default: `0.05`
    pub fn set_m_normal_vector(&mut self, value: f64) -> &mut Self {
        self.m_normal_vector = value;
        self
    }

    /// Sets the multiplier to scale the length of the normal vectors for markers
    ///
    /// Default: `0.1`
    pub fn set_m_normal_vector_marker(&mut self, value: f64) -> &mut Self {
        self.m_normal_vector_marker = value;
        self
    }

    /// Shows cells (wireframe in 3D)
    ///
    /// Default: `true`
    pub fn show_cells(&mut self, value: bool) -> &mut Self {
        self.show_cells = value;
        self
    }

    /// Shows cell ids
    ///
    /// Default: `false`
    pub fn show_cell_ids(&mut self, value: bool) -> &mut Self {
        self.show_cell_ids = value;
        self
    }

    /// Shows cell marker within parenthesis
    ///
    /// Default: `true`
    pub fn show_cell_marker(&mut self, value: bool) -> &mut Self {
        self.show_cell_marker = value;
        self
    }

    /// Shows point ids
    ///
    /// Default: `false`
    pub fn show_point_ids(&mut self, value: bool) -> &mut Self {
        self.show_point_ids = value;
        self
    }

    /// Shows point marker within parenthesis (if not zero)
    ///
    /// Default: `false`
    pub fn show_point_marker(&mut self, value: bool) -> &mut Self {
        self.show_point_marker = value;
        self
    }

    /// Shows point dots
    ///
    /// Default: `false`
    pub fn show_point_dots(&mut self, value: bool) -> &mut Self {
        self.show_point_dots = value;
        self
    }

    /// Shows edge markers
    ///
    /// Default: `false`
    pub fn show_edge_markers(&mut self, value: bool) -> &mut Self {
        self.show_edge_markers = value;
        self
    }

    /// Shows face markers
    ///
    /// Default: `false`
    pub fn show_face_markers(&mut self, value: bool) -> &mut Self {
        self.show_face_markers = value;
        self
    }

    /// Shows normal vectors on boundaries
    ///
    /// Default: `false`
    pub fn show_normal_vectors(&mut self, value: bool) -> &mut Self {
        self.show_normal_vectors = value;
        self
    }

    /// Shows boundary edges (3D)
    ///
    /// In the figsvg 3D renderer the layer strokes every edge of the exterior
    /// shell: black in [Style3D::Book] and the diagnostic blue in
    /// [Style3D::Shaded]. The filled boundary faces and the cell outlines already
    /// draw the shell, so this heavier overlay is opt-in.
    ///
    /// Default: `false`
    pub fn show_boundary_edges_3d(&mut self, value: bool) -> &mut Self {
        self.show_boundary_edges_3d = value;
        self
    }

    /// Shows boundary faces (3D)
    ///
    /// In the figsvg 3D renderer this fills the visible boundary faces; turning
    /// it off leaves the cell outlines of [show_cells](Self::show_cells).
    ///
    /// Default: `true`
    pub fn show_boundary_faces(&mut self, value: bool) -> &mut Self {
        self.show_boundary_faces = value;
        self
    }

    /// Shows the glyph indicating the X-Y-Z directions in 3D plots
    ///
    /// Default: `false`
    pub fn show_glyph_3d(&mut self, value: bool) -> &mut Self {
        self.show_glyph_3d = value;
        self
    }

    /// View the figure interactively in a window
    ///
    /// **Note:** this flag belongs to the plotpy 3D path; the figsvg renderers
    /// always write the file and never open a window.
    pub fn set_view_flag(&mut self, value: bool) -> &mut Self {
        self.view = value;
        self
    }

    /// Generates the plot without equal axes
    ///
    /// Default: `false`
    pub fn set_unequal_exes(&mut self, value: bool) -> &mut Self {
        self.unequal_exes = value;
        self
    }

    /// Sets the camera position for 3D plots
    ///
    /// `elevation` is the pitch, in degrees: `0` is a horizontal view and `90` a
    /// top view. `azimuth` is the yaw, in degrees: `0` looks at the `-Y` side of
    /// the model and `90` at the `+X` side. The default `(30, 30)` is a
    /// three-quarter view; `(Camera3D::ISO_PITCH_DEG, Camera3D::ISO_YAW_DEG)` is
    /// the true isometric view.
    pub fn set_camera(&mut self, elevation: f64, azimuth: f64) -> &mut Self {
        self.camera_elevation = elevation;
        self.camera_azimuth = azimuth;
        self
    }

    /// Sets an option to hide the 3D grid and panes (make them transparent)
    ///
    /// The figsvg 3D renderer never draws panes; with `false` it draws a faint
    /// grid on the bottom side of the model window.
    ///
    /// Default: `true`
    pub fn set_hide_3d_grid(&mut self, value: bool) -> &mut Self {
        self.hide_3d_grid = value;
        self
    }

    /// Sets whether to hide the axes (2D or 3D)
    ///
    /// In [Style2D::Diagnostic], this also hides the frame and its ticks. In 3D
    /// it hides the direction triad, even when [show_glyph_3d](Self::show_glyph_3d)
    /// is on.
    pub fn set_hide_axes(&mut self, value: bool) -> &mut Self {
        self.hide_axes = value;
        self
    }

    /// Specifies the origin point of the 3D glyph and its size
    pub fn set_glyph_3d(&mut self, x: f64, y: f64, z: f64, size: f64) -> &mut Self {
        self.glyph_3d_origin = [x, y, z];
        self.glyph_3d_size = size;
        self
    }

    /// Specifies the plot range in 2D
    ///
    /// Default: `None` (automatic range)
    pub fn set_range_2d(&mut self, xmin: f64, xmax: f64, ymin: f64, ymax: f64) -> &mut Self {
        self.range_2d = Some((xmin, xmax, ymin, ymax));
        self
    }

    /// Specifies the plot range in 3D
    ///
    /// Default: `None` (automatic range)
    pub fn set_range_3d(&mut self, xmin: f64, xmax: f64, ymin: f64, ymax: f64, zmin: f64, zmax: f64) -> &mut Self {
        self.range_3d = Some((xmin, xmax, ymin, ymax, zmin, zmax));
        self
    }

    /// Specifies the figure size in points
    ///
    /// Both figsvg renderers convert the size to pixels with `width * 4 / 3` and
    /// `height * 4 / 3`; the default canvas is `800 x 600` pixels.
    ///
    /// Default: `None` (automatic size)
    pub fn set_size(&mut self, width: f64, height: f64) -> &mut Self {
        self.size = Some((width, height));
        self
    }

    /// Sets the style of the figsvg 2D renderer
    ///
    /// Default: [Style2D::Book]
    pub fn set_style_2d(&mut self, style: Style2D) -> &mut Self {
        self.style_2d = style;
        self
    }

    /// Sets the style of the figsvg 3D renderer
    ///
    /// [Style3D::Book] paints white faces with black outlines; [Style3D::Shaded]
    /// uses the Lambertian cool slate exterior and warm amber cut faces.
    ///
    /// Default: [Style3D::Book]
    pub fn set_style_3d(&mut self, style: Style3D) -> &mut Self {
        self.style_3d = style;
        self
    }

    /// Sets the half-space cutaway of the figsvg 3D renderer
    ///
    /// The plane is `[a, b, c, d]` with normal `n = [a, b, c]`; the kept
    /// half-space is `n · x <= d`, so `n` must point toward the camera for the
    /// cross-section to be visible. `None` disables the cutaway.
    ///
    /// Default: `None`
    pub fn set_cutaway(&mut self, plane: Option<[f64; 4]>) -> &mut Self {
        self.cutaway_3d = plane;
        self
    }

    /// Sets a callback function to perform extra drawing on the figsvg 3D canvas
    ///
    /// Default: `None`
    ///
    /// The function is `|canvas, camera| { ... }` and is called after the mesh
    /// and before the file is saved. `camera.map(point)` projects a world point to
    /// page pixels, so the callback can annotate the figure in model coordinates.
    pub fn set_annotation_3d<F>(&mut self, callback: F) -> &mut Self
    where
        F: Fn(&mut FigCanvas, &Camera3D) + 'a,
    {
        self.annotation_3d = Some(Box::new(callback));
        self
    }

    /// Sets a callback function to perform extra drawing on the figsvg 2D canvas
    ///
    /// Default: `None`
    ///
    /// The function is `|canvas, layout| { ... }` and is called after the mesh
    /// and before the file is saved. This callback is the 2D replacement for
    /// [extra](Self::extra).
    pub fn set_annotation<F>(&mut self, callback: F) -> &mut Self
    where
        F: Fn(&mut FigCanvas, &Layout) + 'a,
    {
        self.annotation = Some(Box::new(callback));
        self
    }

    /// Sets a callback function to perform extra drawing on the 3D plot area
    ///
    /// **Note:** this callback belongs to the plotpy 3D path and does not affect
    /// [Draw::all]; use [set_annotation](Self::set_annotation) for the figsvg 2D
    /// canvas and [set_annotation_3d](Self::set_annotation_3d) for the figsvg 3D
    /// canvas.
    ///
    /// Default: `None`
    ///
    /// The function is `|plot, before| { ... }` where:
    ///
    /// * `plot` -- is the `plot` mutable reference that can be used perform some extra drawings.
    /// * `before` -- indicates if the function is being called before all other drawing functions.
    ///   The value `false` means that the function is being called `after` all other functions,
    ///   and just before the call to `plot.save()`.
    pub fn extra(&mut self, callback: impl Fn(&mut Plot, bool) + 'a) -> &mut Self {
        self.extra = Some(Box::new(callback));
        self
    }

    /// Enables zooming a region of the plot (2D meshes only)
    ///
    /// The 2D renderer draws the zoom window as a colored indicator rectangle on the
    /// main drawing and the same layers (cells, cell ids, point dots, point ids) in an
    /// inset clipped at its own rectangle. The frame, the edge markers, and the normal
    /// vectors are not repeated in the inset.
    ///
    /// # Input
    ///
    /// * `xmin, xmax, ymin, ymax` - the region to be zoomed
    /// * `u0, v0, w, h` - the position (normalized coordinates) and size (width,height) of the
    ///   inset, with `(u0, v0)` the **bottom-left** corner: the page rectangle is
    ///   `x0 = u0·W`, `y0 = H·(1 − v0 − h)`, `width = w·W`, `height = h·H`
    ///
    /// # Examples
    ///
    /// ```
    /// use gemlab::mesh::{Draw, Samples};
    /// use gemlab::StrError;
    /// use plotpy::Text;
    ///
    /// const SAVE_FIGURE: bool = false;
    ///
    /// fn main() -> Result<(), StrError> {
    ///     if SAVE_FIGURE {
    ///         let mesh = Samples::block_2d_four_qua12();
    ///         let mut draw = Draw::new();
    ///         draw.show_cell_ids(true)
    ///             .show_point_ids(true)
    ///             .show_point_dots(true)
    ///             .set_range_2d(-0.5, 6.0, -0.5, 6.0)
    ///             .zoom_2d(-0.05, 1.55, -0.05, 1.55, 0.6, 0.6, 0.3, 0.3)
    ///             .zoom_extra(|inset| {
    ///                 let mut text = Text::new();
    ///                 text.draw(0.3, 1.0, "HELLO");
    ///                 inset.add(&text);
    ///             })
    ///             .all(&mesh, "/tmp/gemlab/doc_draw_works_qua12.svg")?;
    ///     }
    ///     Ok(())
    /// }
    /// ```
    ///
    /// ![doc_draw_works_qua12](https://raw.githubusercontent.com/cpmech/gemlab/main/data/figures/doc_draw_works_qua12.svg)
    pub fn zoom_2d(
        &mut self,
        xmin: f64,
        xmax: f64,
        ymin: f64,
        ymax: f64,
        u0: f64,
        v0: f64,
        w: f64,
        h: f64,
    ) -> &mut Self {
        self.zoom_2d = Some(((xmin, xmax, ymin, ymax), (u0, v0, w, h)));
        self
    }

    /// Disables the mesh zooming
    ///
    /// Default: `None` (no zoom)
    pub fn disable_zoom_2d(&mut self) -> &mut Self {
        self.zoom_2d = None;
        self
    }

    /// Configures some characteristics of the zoom indicator
    ///
    /// Default: `("#f9d835", 1.0, 2.0)`
    ///
    /// The alpha value belongs to the plotpy 3D path; figsvg's `Colour` has no alpha
    /// channel, so the 2D renderer strokes the indicator with the RGB channels only
    /// (at the default alpha of 1.0 nothing is lost, and other values are ignored).
    ///
    /// # Input
    ///
    /// * `color` - color of the zoom indicator as `#rrggbb`
    /// * `alpha` - transparency of the zoom indicator (plotpy only)
    /// * `linewidth` - width of the zoom indicator line
    pub fn zoom_indicator(&mut self, color: &str, alpha: f64, linewidth: f64) -> &mut Self {
        self.zoom_indicator_config = (color.to_string(), alpha, linewidth);
        self
    }

    /// Sets a callback function to perform extra drawing on the zoom area
    ///
    /// Default: `None`
    ///
    /// **Note:** This callback belongs to the plotpy 3D path; the figsvg renderers
    /// draw without it, so it is ignored.
    ///
    /// The function is `|inset| {}` where:
    ///
    /// * `inset` -- Is the InsetAxes reference for further configuration
    ///
    /// # Examples
    ///
    /// See [zoom_2d](Self::zoom_2d) method for an example.
    pub fn zoom_extra(&mut self, callback: impl Fn(&mut InsetAxes) + 'a) -> &mut Self {
        self.zoom_extra = Some(Box::new(callback));
        self
    }

    /// Draws all points (dots)
    pub fn point_dots(&mut self, mesh: &Mesh) {
        if mesh.ndim == 2 {
            self.ensure_canvas_2d(mesh);
            let layout = self.copy_layout_2d();
            let style = self.style_2d;
            let canvas = self.canvas_2d.as_mut().expect("the figsvg 2D canvas must exist");
            draw_point_dots(mesh, &layout, style, canvas);
            return;
        }
        self.canvas_point_dots.points_3d_begin();
        mesh.points.iter().for_each(|point| {
            self.canvas_point_dots
                .points_3d_add(point.coords[0], point.coords[1], point.coords[2]);
        });
        self.canvas_point_dots.points_3d_end();
        self.plot.add(&self.canvas_point_dots);
    }

    /// Draws all point ids (labels)
    ///
    /// **Note:** Non-zero point markers are shown within parentheses.
    pub fn point_ids(&mut self, mesh: &Mesh) {
        if mesh.ndim == 2 {
            self.ensure_canvas_2d(mesh);
            let layout = self.copy_layout_2d();
            let style = self.style_2d;
            let show_marker = self.show_point_marker;
            let canvas = self.canvas_2d.as_mut().expect("the figsvg 2D canvas must exist");
            draw_point_ids(mesh, &layout, style, show_marker, canvas);
            return;
        }
        mesh.points.iter().for_each(|point| {
            let msg = if point.marker != 0 && self.show_point_marker {
                format!("{}({})", point.id, point.marker)
            } else {
                format!("{}", point.id)
            };
            self.canvas_point_ids
                .draw_3d(point.coords[0], point.coords[1], point.coords[2], &msg);
        });
        self.plot.add(&self.canvas_point_ids);
    }

    /// Draws cells
    pub fn cells(&mut self, mesh: &Mesh) -> Result<(), StrError> {
        if mesh.ndim == 2 {
            self.ensure_canvas_2d(mesh);
            let layout = self.copy_layout_2d();
            let style = self.style_2d;
            let canvas = self.canvas_2d.as_mut().expect("the figsvg 2D canvas must exist");
            draw_cells(mesh, &layout, style, canvas);
            return Ok(());
        }

        // holds the IDs of shell cells
        let mut shell_cell_ids = Vec::new();

        // loop over cells (draws the wireframe in 3D)
        for cell_id in 0..mesh.cells.len() {
            let class = mesh.cells[cell_id].kind.class();
            if class == GeoClass::Tri || class == GeoClass::Qua {
                shell_cell_ids.push(cell_id);
            }
            let canvas = if mesh.cells[cell_id].kind.is_lin() {
                &mut self.canvas_lin_cells
            } else {
                &mut self.canvas_cells
            };
            mesh.draw_cell(canvas, cell_id)?;
        }

        // loop over shell cells to draw the 3D surface (the wireframe is already drawn)
        if !shell_cell_ids.is_empty() {
            let surface: Vec<_> = shell_cell_ids.iter().map(|&id| &mesh.cells[id]).collect();
            let res = Triangulation::from_surface(mesh, &surface);
            self.canvas_shells
                .draw_triangles_3d(&res.xx, &res.yy, &res.zz, &res.triangles);
            self.plot.add(&self.canvas_shells);
        }

        // add (wireframe) to plot
        self.plot.add(&self.canvas_cells);
        self.plot.add(&self.canvas_lin_cells);
        Ok(())
    }

    /// Draws ids and markers of cells
    ///
    /// **Note:** Cell markers are shown within parentheses.
    pub fn cell_ids(&mut self, mesh: &Mesh) -> Result<(), StrError> {
        if mesh.ndim == 2 {
            self.ensure_canvas_2d(mesh);
            let layout = self.copy_layout_2d();
            let style = self.style_2d;
            let show_marker = self.show_cell_marker;
            let canvas = self.canvas_2d.as_mut().expect("the figsvg 2D canvas must exist");
            draw_cell_ids(mesh, &layout, style, show_marker, canvas);
            return Ok(());
        }

        // auxiliary
        let mut x = Vector::new(mesh.ndim);

        // loop over all cells
        for cell_id in 0..mesh.cells.len() {
            // compute coordinates of the label
            let cell = &mesh.cells[cell_id];
            x.fill(0.0);
            if cell.kind == GeoKind::Qua9 || cell.kind == GeoKind::Qua17 {
                for i in 0..mesh.ndim {
                    x[i] = (3.0 * mesh.points[cell.points[0]].coords[i] + mesh.points[cell.points[2]].coords[i]) / 4.0;
                }
            } else if cell.kind == GeoKind::Tri10 {
                for i in 0..mesh.ndim {
                    x[i] = (mesh.points[cell.points[0]].coords[i] + mesh.points[cell.points[9]].coords[i]) / 2.0;
                }
            } else {
                for m in 0..cell.points.len() {
                    for i in 0..mesh.ndim {
                        x[i] += mesh.points[cell.points[m]].coords[i];
                    }
                }
                for i in 0..mesh.ndim {
                    x[i] /= cell.points.len() as f64;
                }
            }

            // add label
            let msg = if self.show_cell_marker {
                format!("{}({})", cell.id, cell.marker)
            } else {
                format!("{}", cell.id)
            };
            self.canvas_cell_ids.draw_3d(x[0], x[1], x[2], msg.as_str());
        }

        self.plot.add(&self.canvas_cell_ids);
        Ok(())
    }

    /// Draws edge markers
    ///
    /// In 2D, the marker text is rotated by the angle of the edge normal so that it
    /// runs along the leader; [set_tol_edge_marker](Self::set_tol_edge_marker) snaps
    /// near-horizontal and near-vertical normals to 0 and 90 degrees.
    pub fn edge_markers(&mut self, features: &Features) -> Result<(), StrError> {
        let mesh = features.mesh;
        let ndim = mesh.ndim;
        if ndim == 2 {
            self.ensure_canvas_2d(mesh);
            let layout = self.copy_layout_2d();
            let canvas = self.canvas_2d.as_mut().expect("the figsvg 2D canvas must exist");
            return draw_edge_markers_2d(
                canvas,
                &layout,
                features,
                self.m_normal_vector_marker,
                self.tol_edge_marker,
            );
        }
        let mut x = Tensor1::new();
        for (marker, p1, p2) in &mesh.marked_edges {
            for i in 0..ndim {
                x.set(i, 0.5 * (mesh.points[*p1].coords[i] + mesh.points[*p2].coords[i]));
            }
            self.canvas_edge_markers
                .draw_3d(x.get(0), x.get(1), x.get(2), &format!("{}", marker));
        }
        self.plot.add(&self.canvas_edge_markers_lines);
        self.plot.add(&self.canvas_edge_markers);
        Ok(())
    }

    /// Draws face markers
    pub fn face_markers(&mut self, features: &Features) -> Result<(), StrError> {
        let mesh = &features.mesh;
        let ndim = mesh.ndim;
        if ndim == 2 {
            return Ok(());
        }
        let ksi3 = &[1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0];
        let ksi4 = &[0.0, 0.0, 0.0];
        let mut un = Tensor1::new();
        let mut x = Tensor1::new();
        let mut sum = 0.0;
        for i in 0..ndim {
            sum += f64::abs(features.max[i] - features.min[i]) * f64::abs(features.max[i] - features.min[i]);
        }
        let s = f64::sqrt(sum) * self.m_normal_vector_marker;
        for (marker, p1, p2, p3, p4) in &mesh.marked_faces {
            let mut key = (*p1, *p2, *p3, *p4);
            sort4(&mut key.0, &mut key.1, &mut key.2, &mut key.3);
            if let Some(face) = features.faces.get(&key) {
                let mut pad = Scratchpad::new(ndim, face.kind)?;
                mesh.set_pad(&mut pad, &face.points);
                if face.kind.class() == GeoClass::Tri {
                    pad.calc_normal_vector(&mut un, ksi3)?;
                    pad.calc_coords(&mut x, ksi3)?;
                } else {
                    pad.calc_normal_vector(&mut un, ksi4)?;
                    pad.calc_coords(&mut x, ksi4)?;
                }
                self.canvas_face_markers.draw_3d(
                    x.get(0) + 0.5 * s * un.get(0),
                    x.get(1) + 0.5 * s * un.get(1),
                    x.get(2) + 0.5 * s * un.get(2),
                    &format!("{}", marker),
                );
                self.canvas_face_markers_lines.polyline_3d_begin();
                self.canvas_face_markers_lines
                    .polyline_3d_add(x.get(0), x.get(1), x.get(2));
                self.canvas_face_markers_lines.polyline_3d_add(
                    x.get(0) + s * un.get(0),
                    x.get(1) + s * un.get(1),
                    x.get(2) + s * un.get(2),
                );
                self.canvas_face_markers_lines.polyline_3d_end();
            }
        }
        self.plot.add(&self.canvas_face_markers_lines);
        self.plot.add(&self.canvas_face_markers);
        Ok(())
    }

    /// Draws normal vectors on boundary edges, faces, and shells
    ///
    /// A 2D normal is a hairline shaft along the outward normal with a small filled
    /// arrowhead; it is black in both styles.
    pub fn normal_vectors(&mut self, features: &Features) -> Result<(), StrError> {
        let ndim = features.mesh.ndim;
        if ndim == 2 {
            let mesh = features.mesh;
            self.ensure_canvas_2d(mesh);
            let layout = self.copy_layout_2d();
            let canvas = self.canvas_2d.as_mut().expect("the figsvg 2D canvas must exist");
            return draw_normal_vectors_2d(canvas, &layout, features, self.m_normal_vector);
        }
        let mut sum = 0.0;
        for i in 0..ndim {
            sum += f64::abs(features.max[i] - features.min[i]) * f64::abs(features.max[i] - features.min[i]);
        }
        let s = f64::sqrt(sum) * self.m_normal_vector;
        let ksi3 = &[1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0];
        let ksi4 = &[0.0, 0.0, 0.0];
        let mut un = Tensor1::new();
        let mut x = Tensor1::new();
        // iterate in deterministic (sorted) order because `features.faces` is a HashMap
        let mut face_keys: Vec<_> = features.faces.keys().copied().collect();
        face_keys.sort();
        for face_key in face_keys {
            let face = &features.faces[&face_key];
            let ncell = features.all_faces[&face_key].len();
            if ncell == 1 {
                // boundary faces only
                let mut pad = Scratchpad::new(ndim, face.kind)?;
                features.mesh.set_pad(&mut pad, &face.points);
                if face.kind.class() == GeoClass::Tri {
                    pad.calc_normal_vector(&mut un, ksi3)?;
                    pad.calc_coords(&mut x, ksi3)?;
                } else {
                    pad.calc_normal_vector(&mut un, ksi4)?;
                    pad.calc_coords(&mut x, ksi4)?;
                }
                self.canvas_normals_3d.polyline_3d_begin();
                self.canvas_normals_3d.polyline_3d_add(x.get(0), x.get(1), x.get(2));
                self.canvas_normals_3d.polyline_3d_add(
                    x.get(0) + s * un.get(0),
                    x.get(1) + s * un.get(1),
                    x.get(2) + s * un.get(2),
                );
                self.canvas_normals_3d.polyline_3d_end();
            }
        }
        for cell_id in &features.shells {
            let cell = &features.mesh.cells[*cell_id];
            let mut pad = Scratchpad::new(ndim, cell.kind)?;
            features.mesh.set_pad(&mut pad, &cell.points);
            if cell.kind.class() == GeoClass::Tri {
                pad.calc_normal_vector(&mut un, ksi3)?;
                pad.calc_coords(&mut x, ksi3)?;
            } else {
                pad.calc_normal_vector(&mut un, ksi4)?;
                pad.calc_coords(&mut x, ksi4)?;
            }
            self.canvas_normals_3d.polyline_3d_begin();
            self.canvas_normals_3d.polyline_3d_add(x.get(0), x.get(1), x.get(2));
            self.canvas_normals_3d.polyline_3d_add(
                x.get(0) + s * un.get(0),
                x.get(1) + s * un.get(1),
                x.get(2) + s * un.get(2),
            );
            self.canvas_normals_3d.polyline_3d_end();
        }
        self.plot.add(&self.canvas_normals_3d);
        Ok(())
    }

    /// Draw boundary edges (3D)
    pub fn boundary_edges_3d(&mut self, features: &Features) {
        if features.mesh.ndim == 3 {
            let edge_keys = features.get_boundary_edges();
            if !edge_keys.is_empty() {
                for (i, j) in &edge_keys {
                    let a = &features.mesh.points[*i].coords;
                    let b = &features.mesh.points[*j].coords;
                    self.canvas_boundary_edges_3d.polyline_3d_begin();
                    self.canvas_boundary_edges_3d.polyline_3d_add(a[0], a[1], a[2]);
                    self.canvas_boundary_edges_3d.polyline_3d_add(b[0], b[1], b[2]);
                    self.canvas_boundary_edges_3d.polyline_3d_end();
                }
                self.plot.add(&self.canvas_boundary_edges_3d);
            }
        }
    }

    /// Draw boundary faces (3D)
    pub fn boundary_faces(&mut self, features: &Features) {
        if features.mesh.ndim == 3 {
            let res = features.triangulate_3d_boundary();
            if !res.triangles.is_empty() {
                self.canvas_boundary_faces
                    .draw_triangles_3d(&res.xx, &res.yy, &res.zz, &res.triangles);
                self.plot.add(&self.canvas_boundary_faces);
            }
        }
    }

    /// Returns the figsvg canvas size in pixels
    fn canvas_size_px(&self) -> (f64, f64) {
        match self.size {
            Some((width, height)) => (width * 4.0 / 3.0, height * 4.0 / 3.0),
            None => (800.0, 600.0),
        }
    }

    /// Returns the options of the figsvg 3D renderer built from the current settings
    fn render_options(&self, width: f64, height: f64) -> render3d::RenderOptions {
        render3d::RenderOptions {
            style: self.style_3d,
            cutaway: self.cutaway_3d,
            width,
            height,
            unequal_exes: self.unequal_exes,
            m_range: self.m_range,
            range_3d: self.range_3d,
            hide_3d_grid: self.hide_3d_grid,
            show_faces: self.show_boundary_faces,
            show_cells: self.show_cells,
            triad: if self.show_glyph_3d && !self.hide_axes {
                Some((self.glyph_3d_origin, self.glyph_3d_size))
            } else {
                None
            },
            layers: render3d::Layers3D {
                point_dots: self.show_point_dots,
                point_ids: self.show_point_ids,
                point_marker: self.show_point_marker,
                cell_ids: self.show_cell_ids,
                cell_marker: self.show_cell_marker,
                edge_markers: self.show_edge_markers,
                face_markers: self.show_face_markers,
                normal_vectors: self.show_normal_vectors,
                boundary_edges: self.show_boundary_edges_3d,
            },
            m_normal_vector: self.m_normal_vector,
            m_normal_vector_marker: self.m_normal_vector_marker,
        }
    }

    /// Replaces the figsvg canvas and layout for the given mesh
    fn reset_canvas_2d(&mut self, mesh: &Mesh) {
        let layout = Layout::from_mesh(
            mesh,
            self.range_2d,
            self.m_range,
            self.canvas_size_px(),
            self.unequal_exes,
        );
        let (width, height) = layout.canvas_size();
        self.canvas_2d = Some(FigCanvas::new(width, height));
        self.layout_2d = Some(layout);
    }

    /// Creates the figsvg canvas and layout on first use
    fn ensure_canvas_2d(&mut self, mesh: &Mesh) {
        if self.canvas_2d.is_none() || self.layout_2d.is_none() {
            self.reset_canvas_2d(mesh);
        }
    }

    /// Returns a copy of the figsvg layout
    fn copy_layout_2d(&self) -> Layout {
        self.layout_2d
            .as_ref()
            .expect("the figsvg 2D layout must exist")
            .clone()
    }

    /// Returns the layer settings shared by the main drawing and the zoom inset
    fn layers_2d(&self) -> Layers2D {
        Layers2D {
            style: self.style_2d,
            show_cells: self.show_cells,
            show_cell_ids: self.show_cell_ids,
            show_cell_marker: self.show_cell_marker,
            show_point_dots: self.show_point_dots,
            show_point_ids: self.show_point_ids,
            show_point_marker: self.show_point_marker,
        }
    }

    /// Draws the zoom indicator on the main drawing and the inset with the zoomed layers
    ///
    /// The zoom window maps through the main layout to the indicator rectangle. The
    /// placement `(u0, v0, w, h)` is normalized on the canvas with `(u0, v0)` the
    /// bottom-left corner of the inset, so page `y0 = H * (1 - v0 - h)`. The inset
    /// content is clipped at its own rectangle; the frame, the edge markers, and the
    /// normal vectors belong to the main drawing only.
    fn draw_zoom_2d(&self, canvas: &mut FigCanvas, layout: &Layout, mesh: &Mesh) {
        let Some(((xmin, xmax, ymin, ymax), (u0, v0, w, h))) = self.zoom_2d else {
            return;
        };

        // indicator rectangle, mapped through the main layout
        let (colour, _alpha, linewidth) = &self.zoom_indicator_config;
        let stroke = FigStroke {
            width: *linewidth,
            colour: parse_colour(colour),
            dash: None,
        };
        let top_left = layout.map([xmin, ymax]);
        let bottom_right = layout.map([xmax, ymin]);
        canvas.rect(
            top_left[0],
            top_left[1],
            bottom_right[0] - top_left[0],
            bottom_right[1] - top_left[1],
            &stroke,
            None,
        );

        // inset rectangle; (u0, v0) is the bottom-left corner
        let (page_w, page_h) = layout.canvas_size();
        let x0 = u0 * page_w;
        let y0 = page_h * (1.0 - v0 - h);
        let width = w * page_w;
        let height = h * page_h;

        // inset content, clipped exactly at the rectangle
        let clip = canvas.clip_rect(x0, y0, x0 + width, y0 + height);
        let inset = Layout::in_rect((x0, y0, width, height), (xmin, xmax, ymin, ymax), self.unequal_exes);
        let layers = self.layers_2d();
        canvas.group(None, Some(clip), |c| draw_layers_2d(c, &inset, mesh, layers));

        // hairline border, drawn over the clipped content
        canvas.rect(x0, y0, width, height, &FigStroke::hairline(), None);
    }

    /// Configures the plot range (3D)
    ///
    /// Belongs to the plotpy 3D path; [Draw::all] does not use it.
    #[allow(dead_code)]
    fn config_plot_range(&mut self, mesh: &Mesh) {
        let (xmin, xmax) = mesh.get_limits();
        let dx = xmax[0] - xmin[0];
        let dy = xmax[1] - xmin[1];
        if dx > 0.0 && dy > 0.0 {
            let gx = self.m_range * dx;
            let gy = self.m_range * dy;
            let dz = xmax[2] - xmin[2];
            let gz = self.m_range * dz;
            self.plot.set_range_3d(
                xmin[0] - gx,
                xmax[0] + gx,
                xmin[1] - gy,
                xmax[1] + gy,
                xmin[2] - gz,
                xmax[2] + gz,
            );
        }
    }

    /// Draws the mesh
    ///
    /// 2D meshes render on the figsvg canvas with [Style2D]; 3D meshes render
    /// with the orthographic [Camera3D] and [Style3D] on the same kind of canvas.
    ///
    /// **Note:** the plotpy layer methods ([cells](Self::cells),
    /// [point_dots](Self::point_dots), [boundary_faces](Self::boundary_faces), ...)
    /// fill an internal plot that this method no longer saves; the `show_*` and
    /// `set_*` options above configure the figsvg renderers.
    ///
    /// # Input
    ///
    /// * `mesh` -- the mesh to be drawn
    /// * `filepath` -- may be a String, &str, or Path
    ///
    /// # Examples
    ///
    /// ```
    /// use gemlab::mesh::{Draw, Samples};
    /// use gemlab::StrError;
    /// use plotpy::Canvas;
    ///
    /// const SAVE_FIGURE: bool = false;
    ///
    /// fn main() -> Result<(), StrError> {
    ///     if SAVE_FIGURE {
    ///         // use sample mesh
    ///         let mesh = Samples::ring_eight_qua8_rad1_thick1();
    ///
    ///         // draw circles
    ///         let mut circle_in = Canvas::new();
    ///         let mut circle_out = Canvas::new();
    ///         circle_in
    ///             .set_face_color("None")
    ///             .set_edge_color("#ff000080")
    ///             .set_line_width(7.0)
    ///             .draw_circle(0.0, 0.0, 1.0);
    ///         circle_out
    ///             .set_face_color("None")
    ///             .set_edge_color("#0000ff80")
    ///             .set_line_width(7.0)
    ///             .draw_circle(0.0, 0.0, 2.0);
    ///
    ///         // draw mesh
    ///         let mut draw = Draw::new();
    ///         draw.extra(|plot, before| {
    ///             if !before {
    ///                 plot.add(&circle_in);
    ///                 plot.add(&circle_out);
    ///             }
    ///         })
    ///         .show_cell_ids(true)
    ///         .all(&mesh, "/tmp/gemlab/doc_example_mesh_draw.svg")?;
    ///     }
    ///     Ok(())
    /// }
    /// ```
    ///
    /// ![doc_example_mesh_draw](https://raw.githubusercontent.com/cpmech/gemlab/main/data/figures/doc_example_mesh_draw.svg)
    pub fn all<P>(&mut self, mesh: &Mesh, filepath: &P) -> Result<(), StrError>
    where
        P: AsRef<OsStr> + ?Sized,
    {
        if mesh.ndim == 2 {
            self.reset_canvas_2d(mesh);
            let layout = self.copy_layout_2d();
            let layers = self.layers_2d();
            let mut canvas = self.canvas_2d.take().expect("the figsvg 2D canvas must exist");
            draw_layers_2d(&mut canvas, &layout, mesh, layers);
            if self.show_edge_markers || self.show_normal_vectors {
                let features = Features::new(mesh, false);
                if self.show_edge_markers {
                    draw_edge_markers_2d(
                        &mut canvas,
                        &layout,
                        &features,
                        self.m_normal_vector_marker,
                        self.tol_edge_marker,
                    )?;
                }
                if self.show_normal_vectors {
                    draw_normal_vectors_2d(&mut canvas, &layout, &features, self.m_normal_vector)?;
                }
            }
            if self.style_2d == Style2D::Diagnostic && !self.hide_axes {
                draw_frame(&layout, &mut canvas);
            }
            self.draw_zoom_2d(&mut canvas, &layout, mesh);
            if let Some(callback) = self.annotation.as_ref() {
                callback(&mut canvas, &layout);
            }
            let path = std::path::Path::new(filepath.as_ref());
            return canvas.save(path).map_err(|_| "cannot save SVG file");
        }

        // 3D meshes render through the figsvg orthographic renderer
        let (width, height) = self.canvas_size_px();
        let mut canvas = FigCanvas::new(width, height);
        let mut camera = Camera3D::new(self.camera_azimuth, self.camera_elevation);
        let opts = self.render_options(width, height);
        render3d::render_mesh_3d(mesh, &mut canvas, &mut camera, &opts)?;
        if let Some(callback) = self.annotation_3d.as_ref() {
            callback(&mut canvas, &camera);
        }
        let path = std::path::Path::new(filepath.as_ref());
        canvas.save(path).map_err(|_| "cannot save SVG file")
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/// The layer settings shared by the main drawing and the zoom inset
#[derive(Clone, Copy, Debug)]
struct Layers2D {
    /// Style of the 2D renderer
    style: Style2D,

    /// Draws the cells
    show_cells: bool,

    /// Draws the cell ids
    show_cell_ids: bool,

    /// Shows the cell marker within parentheses
    show_cell_marker: bool,

    /// Draws the point dots
    show_point_dots: bool,

    /// Draws the point ids
    show_point_ids: bool,

    /// Shows the point marker within parentheses
    show_point_marker: bool,
}

/// Draws the layers shared by the main drawing and the zoom inset
fn draw_layers_2d(canvas: &mut FigCanvas, layout: &Layout, mesh: &Mesh, layers: Layers2D) {
    if layers.show_cells {
        draw_cells(mesh, layout, layers.style, canvas);
    }
    if layers.show_cell_ids {
        draw_cell_ids(mesh, layout, layers.style, layers.show_cell_marker, canvas);
    }
    if layers.show_point_dots {
        draw_point_dots(mesh, layout, layers.style, canvas);
    }
    if layers.show_point_ids {
        draw_point_ids(mesh, layout, layers.style, layers.show_point_marker, canvas);
    }
}

/// Returns the length of the diagonal of the features bounding box
fn bbox_diagonal(features: &Features) -> f64 {
    let mut sum = 0.0;
    for i in 0..features.mesh.ndim {
        let size = f64::abs(features.max[i] - features.min[i]);
        sum += size * size;
    }
    f64::sqrt(sum)
}

/// Draws the 2D edge markers: a leader from the edge midpoint and the rotated marker text
fn draw_edge_markers_2d(
    canvas: &mut FigCanvas,
    layout: &Layout,
    features: &Features,
    m_normal_vector_marker: f64,
    tol_edge_marker: f64,
) -> Result<(), StrError> {
    let mesh = features.mesh;
    let s = bbox_diagonal(features) * m_normal_vector_marker;
    let ksi = &[0.0, 0.0];
    let mut un = Tensor1::new();
    let mut x = Tensor1::new();
    for (marker, p1, p2) in &mesh.marked_edges {
        let mut key = (*p1, *p2);
        sort2(&mut key.0, &mut key.1);
        let Some(edge) = features.edges.get(&key) else {
            continue;
        };
        let mut pad = Scratchpad::new(mesh.ndim, edge.kind)?;
        mesh.set_pad(&mut pad, &edge.points);
        pad.calc_normal_vector(&mut un, ksi)?;
        pad.calc_coords(&mut x, ksi)?;

        // the marker runs along the edge normal; snap near-horizontal and
        // near-vertical normals so that the text stays exactly horizontal or vertical
        let deg = if f64::abs(un.get(1)) < tol_edge_marker {
            0.0
        } else if f64::abs(un.get(0)) < tol_edge_marker {
            90.0
        } else {
            f64::atan(un.get(1) / un.get(0)) * 180.0 / PI
        };

        // the text is rotated about the anchor itself, so the glyphs stay on the leader tip
        let midpoint = layout.map([x.get(0), x.get(1)]);
        let anchor = layout.map([x.get(0) + s * un.get(0), x.get(1) + s * un.get(1)]);
        canvas.line(midpoint, anchor, &FigStroke::hairline());
        canvas.group(Some(FigTransform::rotate(deg, anchor[0], anchor[1])), None, |c| {
            c.text(
                &format!("{}", marker),
                anchor,
                EDGE_MARKER_PX,
                FigAnchor::MiddleBaseline,
                FigColour::BLACK,
            );
        });
    }
    Ok(())
}

/// Draws the 2D normal vectors of the boundary edges
fn draw_normal_vectors_2d(
    canvas: &mut FigCanvas,
    layout: &Layout,
    features: &Features,
    m_normal_vector: f64,
) -> Result<(), StrError> {
    let mesh = features.mesh;
    let s = bbox_diagonal(features) * m_normal_vector;
    let ksi = &[0.0, 0.0];
    let mut un = Tensor1::new();
    let mut x = Tensor1::new();

    // iterate in deterministic (sorted) order because `features.edges` is a HashMap
    let mut edge_keys: Vec<_> = features.edges.keys().copied().collect();
    edge_keys.sort();
    for edge_key in edge_keys {
        let edge = &features.edges[&edge_key];
        if features.all_2d_edges[&edge_key].len() != 1 {
            continue; // boundary edges only
        }
        let mut pad = Scratchpad::new(mesh.ndim, edge.kind)?;
        mesh.set_pad(&mut pad, &edge.points);
        pad.calc_normal_vector(&mut un, ksi)?;
        pad.calc_coords(&mut x, ksi)?;
        let base = layout.map([x.get(0), x.get(1)]);
        let tip = layout.map([x.get(0) + s * un.get(0), x.get(1) + s * un.get(1)]);
        draw_normal_vector(canvas, base, tip);
    }
    Ok(())
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use super::{Camera3D, Draw, Style2D, Style3D};
    use crate::mesh::{Features, Mesh, Samples};
    use md5::{Digest, Md5};
    use plotpy::{Plot, Text};
    use std::sync::atomic::{AtomicU64, Ordering};

    const SAVE_FIGURE: bool = false;

    // Regenerate with:
    // cargo test print_golden_two_qua4_book_md5 -- --ignored --nocapture
    const GOLDEN_TWO_QUA4_BOOK_MD5: &str = "695f3668f36307c8aa67997ae55b233e";

    fn render_golden_two_qua4_book() -> String {
        let mesh = Samples::two_qua4();
        let path = std::env::temp_dir().join("gemlab_golden_two_qua4_book.svg");
        let mut draw = Draw::new();
        draw.all(&mesh, &path).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        format!("{:x}", Md5::digest(&bytes))
    }

    /// Renders a 2D mesh into a uniquely named file in the temporary directory and
    /// returns the SVG text, removing the file
    fn render_2d_text(draw: &mut Draw, mesh: &Mesh, label: &str) -> String {
        static NEXT_ID: AtomicU64 = AtomicU64::new(0);
        let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
        let filename = format!("gemlab_draw_{}_{}_{}.svg", label, std::process::id(), id);
        let path = std::env::temp_dir().join(filename);
        draw.all(mesh, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.starts_with("<svg"), "the SVG header of {} is missing", label);
        let _ = std::fs::remove_file(&path);
        text
    }

    /// Renders a 2D mesh into a uniquely named file in the temporary directory,
    /// checks that a real SVG was produced, and removes the file
    fn render_2d_and_check(draw: &mut Draw, mesh: &Mesh, label: &str) {
        let text = render_2d_text(draw, mesh, label);
        assert!(text.contains("<path d=\"M "), "the cell paths of {} are missing", label);
    }

    fn labels_and_caption() -> (Text, Text) {
        // labels for cell local ids
        let mut labels = Text::new();
        labels
            .set_color("#17af14")
            .set_align_vertical("bottom")
            .set_align_horizontal("center");

        // captions such as Lin3, Lin4, Tri3, ...
        let mut caption = Text::new();
        caption
            .set_fontsize(12.0)
            .set_align_horizontal("center")
            .set_align_vertical("top")
            .set_bbox(true)
            .set_bbox_style("round4,pad=0.3,rounding_size=0.15")
            .set_bbox_edgecolor("None")
            .set_bbox_facecolor("#57e986");
        (labels, caption)
    }

    fn draw_cell_local_ids(plot: &mut Plot, labels: &mut Text, mesh: &Mesh, dx: f64, dy: f64, dz: f64) {
        for cell in &mesh.cells {
            for m in 0..cell.points.len() {
                let (x, y) = (
                    mesh.points[cell.points[m]].coords[0],
                    mesh.points[cell.points[m]].coords[1],
                );
                if mesh.ndim == 2 {
                    labels.draw(x + dx, y + dy, format!("{}", m).as_str());
                } else {
                    let z = mesh.points[cell.points[m]].coords[2];
                    labels.draw_3d(x + dx, y + dy, z + dz, format!("{}", m).as_str());
                }
            }
        }
        plot.add(labels);
    }

    #[test]
    fn draw_cells_and_points_work() {
        // lin cells ---------------------------------------------------------------------------
        let mesh = Samples::lin_cells();
        let mut draw = Draw::new();
        draw.show_point_dots(true);
        render_2d_and_check(&mut draw, &mesh, "cells_and_points_lin");

        // lin cells in 3d ---------------------------------------------------------------------
        let mesh = Samples::lin_cells_3d();
        let mut draw = Draw::new();
        draw.cells(&mesh).unwrap();
        draw.point_dots(&mesh);

        if SAVE_FIGURE {
            let (mut labels, mut caption) = labels_and_caption();
            draw_cell_local_ids(&mut draw.plot, &mut labels, &mesh, 0.0, 0.05, 0.0);
            caption.draw_3d(1.2, 1.33, 1.33, "Lin2");
            caption.draw_3d(1.4 + 1.2, 1.33, 1.33, "Lin3");
            caption.draw_3d(2.8 + 1.2, 1.33, 1.33, "Lin4");
            caption.draw_3d(4.2 + 1.2, 1.33, 1.33, "Lin5");
            draw.plot.add(&caption);
            draw.plot
                .set_figure_size_points(600.0, 600.0)
                .set_equal_axes(true)
                .set_range_3d(0.0, 5.3, 0.0, 1.2, 0.0, 1.2)
                .save("/tmp/gemlab/test_draw_cells_and_points_work_1_lin_3d.svg")
                .unwrap();
        }

        // tri cells ---------------------------------------------------------------------------
        let mesh = Samples::tri_cells();
        let mut draw = Draw::new();
        draw.show_point_dots(true);
        render_2d_and_check(&mut draw, &mesh, "cells_and_points_tri");

        // qua cells ---------------------------------------------------------------------------
        let mesh = Samples::qua_cells();
        let mut draw = Draw::new();
        draw.show_point_dots(true);
        render_2d_and_check(&mut draw, &mesh, "cells_and_points_qua");

        // tet cells ---------------------------------------------------------------------------
        let mesh = Samples::tet_cells();
        let mut draw = Draw::new();
        draw.cells(&mesh).unwrap();
        draw.point_dots(&mesh);

        if SAVE_FIGURE {
            let (mut labels, mut caption) = labels_and_caption();
            draw_cell_local_ids(&mut draw.plot, &mut labels, &mesh, 0.03, 0.0, 0.03);
            caption.draw_3d(0.5, -0.15, 0.0, "Tet4");
            caption.draw_3d(1.7, -0.15, 0.0, "Tet10");
            caption.draw_3d(1.1, 1.05, 0.8, "Tet20");
            draw.plot.add(&caption);
            draw.plot
                .set_figure_size_points(600.0, 600.0)
                .set_equal_axes(true)
                .set_range_3d(0.0, 2.2, 0.0, 2.2, 0.0, 2.2)
                .save("/tmp/gemlab/test_draw_cells_and_points_work_4_tet.svg")
                .unwrap();
        }

        // hex cells ---------------------------------------------------------------------------
        let mesh = Samples::hex_cells();
        let mut draw = Draw::new();
        draw.cells(&mesh).unwrap();
        draw.point_dots(&mesh);

        if SAVE_FIGURE {
            let (mut labels, mut caption) = labels_and_caption();
            draw_cell_local_ids(&mut draw.plot, &mut labels, &mesh, 0.03, 0.0, 0.03);
            caption.draw_3d(0.5, -0.25, 0.0, "Hex8");
            caption.draw_3d(2.3, -0.25, 0.0, "Hex20");
            caption.draw_3d(0.3, 1.1, 2.0, "Hex32");
            draw.plot.add(&caption);
            draw.plot
                .set_figure_size_points(600.0, 600.0)
                .set_equal_axes(true)
                .set_range_3d(0.0, 3.0, 0.0, 3.0, 0.0, 2.5)
                .save("/tmp/gemlab/test_draw_cells_and_points_work_5_hex.svg")
                .unwrap();
        }

        // ring --------------------------------------------------------------------------------
        let mesh = Samples::ring_eight_qua8_rad1_thick1();
        let mut draw = Draw::new();
        draw.show_point_dots(true);
        render_2d_and_check(&mut draw, &mesh, "cells_and_points_ring");
    }

    #[test]
    fn draw_works_qua12() {
        let mesh = Samples::block_2d_four_qua12();
        let mut draw = Draw::new();
        draw.show_cell_ids(true)
            .show_point_ids(true)
            .show_point_dots(true)
            .set_range_2d(-0.5, 6.0, -0.5, 6.0)
            .zoom_2d(-0.05, 1.55, -0.05, 1.55, 0.6, 0.6, 0.3, 0.3)
            .zoom_extra(|inset| {
                let mut text = Text::new();
                text.draw(0.3, 1.0, "HELLO");
                inset.add(&text);
            });
        render_2d_and_check(&mut draw, &mesh, "qua12");
    }

    #[test]
    fn draw_works_qua16() {
        let mesh = Samples::block_2d_four_qua16();
        let mut draw = Draw::new();
        draw.show_cell_ids(true).show_point_ids(true).show_point_dots(true);
        render_2d_and_check(&mut draw, &mesh, "qua16");
    }

    #[test]
    fn draw_works_qua17() {
        let mesh = Samples::block_2d_four_qua17();
        let mut draw = Draw::new();
        draw.show_cell_ids(true).show_point_ids(true).show_point_dots(true);
        render_2d_and_check(&mut draw, &mesh, "qua17");
    }

    #[test]
    fn draw_works_mixed_2d() {
        let mesh = Samples::mixed_shapes_2d();
        let mut draw = Draw::new();
        draw.show_cell_ids(true).show_point_ids(true).show_point_dots(true);
        render_2d_and_check(&mut draw, &mesh, "mixed_2d");
    }

    #[test]
    fn golden_two_qua4_book_style() {
        assert_eq!(render_golden_two_qua4_book(), GOLDEN_TWO_QUA4_BOOK_MD5);
    }

    #[test]
    fn draw_2d_edge_markers_rotate_and_label() {
        // Samples::two_qua4 carries six marked edges: -100, -200, -300 twice, and -400 twice
        let mesh = Samples::two_qua4();
        assert_eq!(mesh.marked_edges.len(), 6);
        let mut draw = Draw::new();
        draw.show_edge_markers(true);
        let svg = render_2d_text(&mut draw, &mesh, "edge_markers");

        // one rotated group, one leader, and one label per marked edge
        assert_eq!(svg.matches("<g transform=\"rotate(").count(), 6);
        assert_eq!(svg.matches("<line ").count(), 6);
        assert_eq!(svg.matches("</text>").count(), 6);
        for marker in ["-100", "-200", "-300", "-400"] {
            assert!(
                svg.contains(&format!(">{}</text>", marker)),
                "the marker {} is missing",
                marker
            );
        }

        // the top and bottom normals are vertical (90 degrees); the left and right ones are horizontal (0)
        assert_eq!(svg.matches("transform=\"rotate(90 ").count(), 4);
        assert_eq!(svg.matches("transform=\"rotate(0 ").count(), 2);
    }

    #[test]
    fn draw_2d_normal_vectors_match_the_boundary_edges() {
        let mesh = Samples::two_qua4();
        let features = Features::new(&mesh, true);
        let boundary = features
            .edges
            .keys()
            .filter(|key| features.all_2d_edges[*key].len() == 1)
            .count();
        assert_eq!(boundary, 6);

        let mut draw = Draw::new();
        draw.show_normal_vectors(true);
        let svg = render_2d_text(&mut draw, &mesh, "normals");

        // one filled arrowhead and one hairline shaft per boundary edge
        assert_eq!(svg.matches("<polygon").count(), boundary);
        assert_eq!(svg.matches("<line ").count(), boundary);
        assert_eq!(svg.matches("fill=\"#000000\" />").count(), boundary);
        assert!(svg.contains("stroke-width=\"0.53\""));

        // the diagnostic style keeps the normals black; its filled cells add polygons too
        let mut draw = Draw::new();
        draw.set_style_2d(Style2D::Diagnostic).show_normal_vectors(true);
        let svg = render_2d_text(&mut draw, &mesh, "normals_diagnostic");
        assert_eq!(svg.matches("fill=\"#000000\" />").count(), boundary);
        assert_eq!(svg.matches("<polygon").count(), boundary + mesh.cells.len());
    }

    #[test]
    fn draw_2d_zoom_draws_a_clipped_inset_and_the_indicator() {
        // window (0,1) x (0,1) placed at (u0, v0, w, h) = (0.6, 0.6, 0.3, 0.3) on the
        // 800 x 600 canvas: x0 = 480, y0 = 600 * (1 - 0.6 - 0.3) = 60, 240 x 180
        let mesh = Samples::two_qua4();
        let mut draw = Draw::new();
        draw.show_cell_ids(true)
            .show_point_dots(true)
            .show_edge_markers(true)
            .show_normal_vectors(true)
            .zoom_indicator("#123456", 1.0, 2.0)
            .zoom_2d(0.0, 1.0, 0.0, 1.0, 0.6, 0.6, 0.3, 0.3);
        let svg = render_2d_text(&mut draw, &mesh, "zoom");

        // the indicator rectangle is the window mapped through the main layout
        let indicator = "<rect x=\"120\" y=\"160\" width=\"280\" height=\"280\" \
                         stroke=\"#123456\" stroke-width=\"2\"";
        assert!(
            svg.contains(indicator),
            "the zoom indicator rectangle is missing from:\n{}",
            svg
        );

        // the inset rectangle is clipped at its own page rectangle
        let definition = "<clipPath id=\"clip0\"><rect x=\"480\" y=\"60\" width=\"240\" height=\"180\" /></clipPath>";
        assert!(svg.contains(definition), "the inset clip rectangle is missing");
        let border = "<rect x=\"480\" y=\"60\" width=\"240\" height=\"180\" \
                      stroke=\"#000000\" stroke-width=\"0.53\"";
        assert!(svg.contains(border), "the inset border is missing");

        // the inset holds the cells, ids, and dots, but neither the markers nor the normals
        let start = svg
            .find("<g clip-path=\"url(#clip")
            .expect("the inset clip group is missing");
        let body = &svg[start..];
        let end = body.find("</g>").expect("the inset clip group is not closed");
        let inset = &body[..end];
        assert!(inset.contains("<path d=\"M "), "the inset cells are missing");
        assert!(inset.contains("<circle "), "the inset point dots are missing");
        assert!(inset.contains("</text>"), "the inset ids are missing");
        assert!(!inset.contains("<polygon"), "the inset repeats the normals");
        assert!(!inset.contains("rotate("), "the inset repeats the edge markers");
        assert!(!inset.contains("<rect"), "the inset repeats the frame");

        // disabling the zoom removes both the inset and the indicator
        draw.disable_zoom_2d();
        let svg = render_2d_text(&mut draw, &mesh, "zoom_off");
        assert!(!svg.contains("clip-path"));
        assert!(!svg.contains("#123456"));
        assert!(!svg.contains("<defs>"));
    }

    #[test]
    #[ignore]
    fn print_golden_two_qua4_book_md5() {
        println!("{}", render_golden_two_qua4_book());
    }

    #[test]
    fn draw_3d_places_the_annotation_at_the_projected_origin() {
        let mesh = Samples::two_hex8();
        let path = std::env::temp_dir().join(format!("gemlab_draw_3d_annotation_{}.svg", std::process::id()));
        let annotation = std::cell::Cell::new([f64::NAN, f64::NAN]);
        let mut draw = Draw::new();
        draw.set_style_3d(Style3D::Shaded)
            .set_camera(Camera3D::ISO_PITCH_DEG, Camera3D::ISO_YAW_DEG)
            .set_size(600.0, 600.0)
            .show_point_dots(true)
            .set_annotation_3d(|canvas, camera| {
                let at = camera.map([0.0, 0.0, 0.0]);
                annotation.set(at);
                canvas.circle(at, 1.0, &figsvg::Stroke::hairline(), None);
            })
            .all(&mesh, &path)
            .unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert!(text.starts_with("<svg"), "the SVG header is missing");
        assert!(text.contains("viewBox=\"0 0 800 800\""), "set_size must reach the page");
        let at = annotation.get();
        assert!(at[0].is_finite() && at[1].is_finite());
        let circle = format!(
            "<circle cx=\"{}\" cy=\"{}\"",
            super::canvas2d::number(at[0]),
            super::canvas2d::number(at[1])
        );
        assert!(text.contains(&circle), "the annotation circle center {at:?} is missing");
    }

    #[test]
    fn draw_3d_honours_the_cutaway_and_the_book_style() {
        let mesh = Samples::two_hex8();
        let path = std::env::temp_dir().join(format!("gemlab_draw_3d_cutaway_{}.svg", std::process::id()));
        let mut draw = Draw::new();
        draw.set_cutaway(Some([0.0, 0.0, 1.0, 0.5]))
            .set_style_3d(Style3D::Shaded)
            .set_range_3d(0.0, 1.0, 0.0, 1.0, 0.0, 2.0)
            .set_m_range(0.0)
            .all(&mesh, &path)
            .unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert!(text.starts_with("<svg"), "the SVG header is missing");
        assert!(text.contains("<polygon"), "the shaded faces are missing");
        assert!(text.contains("stroke=\"#b45309\""), "the cut outline is missing");

        // the book style paints white faces and black lettering
        let path = std::env::temp_dir().join(format!("gemlab_draw_3d_book_{}.svg", std::process::id()));
        let mut draw = Draw::new();
        draw.show_cell_ids(true).set_m_range(0.0).all(&mesh, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert!(text.contains("fill=\"#ffffff\""), "the book faces are missing");
        assert!(text.contains("</text>"), "the cell ids are missing");
    }

    /// Renders a 3D mesh in the shaded style and returns the SVG text
    fn render_3d_text(mesh: &Mesh, label: &str, boundary_edges: bool) -> String {
        let path = std::env::temp_dir().join(format!("gemlab_draw_3d_{}_{}.svg", label, std::process::id()));
        let mut draw = Draw::new();
        draw.set_style_3d(Style3D::Shaded)
            .set_m_range(0.0)
            .show_boundary_edges_3d(boundary_edges);
        draw.all(mesh, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert!(text.starts_with("<svg"), "the SVG header of {} is missing", label);
        text
    }

    /// Counts the heavy boundary-edge overlay of the shaded style, which is the
    /// only layer drawn with width 2 in the boundary ink
    fn overlay_strokes(svg: &str) -> usize {
        let width = svg.matches("stroke-width=\"2\"").count();
        let ink = svg.matches("stroke=\"#001a9e\"").count();
        assert_eq!(width, ink, "the width-2 strokes must all be the boundary ink");
        width
    }

    #[test]
    fn the_boundary_edges_overlay_draws_only_open_edges() {
        // the overlay is opt-in
        let mesh = Samples::two_hex8();
        let svg = render_3d_text(&mesh, "two_hex8_off", false);
        assert_eq!(overlay_strokes(&svg), 0);

        // two Hex8 stacked along z: the ring at the shared plane z = 1 is not
        // open, so 4 bottom + 4 top + 8 vertical segments remain
        let svg = render_3d_text(&mesh, "two_hex8", true);
        assert_eq!(overlay_strokes(&svg), 16);

        // an isolated Hex8: all 12 edges of the cube are free
        let svg = render_3d_text(&Samples::one_hex8(), "one_hex8", true);
        assert_eq!(overlay_strokes(&svg), 12);

        // an isolated Qua4 shell in 3D: every one of its four edges is free, so
        // the overlay count equals its edge count
        let mut shell = Samples::one_qua4();
        shell.ndim = 3;
        for point in &mut shell.points {
            point.coords.push(0.0);
        }
        let svg = render_3d_text(&shell, "qua4_shell", true);
        assert_eq!(overlay_strokes(&svg), 4);
    }

    #[test]
    fn draw_works_hex8() {
        if SAVE_FIGURE {
            let mesh = Samples::two_hex8();
            let mut draw = Draw::new();
            draw.show_cell_ids(true)
                .show_point_ids(true)
                .show_point_dots(true)
                .set_size(600.0, 600.0);
            draw.get_canvas_point_ids()
                .set_align_horizontal("left")
                .set_align_vertical("bottom")
                .set_color("black")
                .set_fontsize(10.0)
                .set_bbox_facecolor("gold")
                .set_bbox_alpha(0.5);
            draw.all(&mesh, "/tmp/gemlab/test_draw_works_hex8.svg").unwrap();
        }
    }

    #[test]
    fn draw_works_hex20() {
        if SAVE_FIGURE {
            let mesh = Samples::block_3d_eight_hex20();
            let mut draw = Draw::new();
            draw.show_cell_ids(true)
                .show_point_ids(true)
                .show_point_dots(true)
                .set_size(600.0, 600.0);
            draw.get_canvas_point_ids()
                .set_align_horizontal("left")
                .set_align_vertical("bottom")
                .set_color("black")
                .set_fontsize(10.0)
                .set_bbox_facecolor("gold")
                .set_bbox_alpha(0.5);
            draw.all(&mesh, "/tmp/gemlab/test_draw_works_hex20.svg").unwrap();
        }
    }

    #[test]
    fn draw_works_mixed_3d() {
        if SAVE_FIGURE {
            let mesh = Samples::mixed_shapes_3d();
            let mut draw = Draw::new();
            draw.show_cell_ids(true)
                .show_point_ids(true)
                .show_point_dots(true)
                .show_normal_vectors(true)
                .set_m_normal_vector(0.08)
                .set_m_range(0.0)
                .set_glyph_3d(1.8, 0.2, 0.0, 0.25)
                .set_hide_axes(true)
                .set_hide_3d_grid(true)
                .set_range_3d(0.0, 1.0, -0.5, 2.0, 0.0, 1.0)
                .set_size(800.0, 800.0)
                .set_camera(30.0, 30.0)
                .set_view_flag(false);
            draw.get_canvas_point_ids()
                .set_align_horizontal("left")
                .set_align_vertical("bottom")
                .set_color("black")
                .set_fontsize(10.0)
                .set_bbox_facecolor("gold")
                .set_bbox_alpha(0.5);
            draw.all(&mesh, "/tmp/gemlab/test_draw_works_mixed_3d.svg").unwrap();
        }
    }

    #[test]
    fn test_figure_setters() {
        let mut draw = Draw::new();

        // Test show_cell_ids
        assert!(!draw.show_cell_ids);
        draw.show_cell_ids(true);
        assert!(draw.show_cell_ids);

        // Test show_cell_att
        assert!(draw.show_cell_marker);
        draw.show_cell_marker(false);
        assert!(!draw.show_cell_marker);

        // Test show_point_ids
        assert!(!draw.show_point_ids);
        draw.show_point_ids(true);
        assert!(draw.show_point_ids);

        // Test show_point_marker
        assert!(!draw.show_point_marker);
        draw.show_point_marker(true);
        assert!(draw.show_point_marker);

        // Test show_point_dots
        assert!(!draw.show_point_dots);
        draw.show_point_dots(true);
        assert!(draw.show_point_dots);

        // Test unequal_axes
        assert!(!draw.unequal_exes);
        draw.set_unequal_exes(true);
        assert!(draw.unequal_exes);

        // Test range_2d
        assert!(draw.range_2d.is_none());
        draw.set_range_2d(-1.0, 1.0, -2.0, 2.0);
        assert_eq!(draw.range_2d, Some((-1.0, 1.0, -2.0, 2.0)));

        // Test range_3d
        assert!(draw.range_3d.is_none());
        draw.set_range_3d(-1.0, 1.0, -2.0, 2.0, -3.0, 3.0);
        assert_eq!(draw.range_3d, Some((-1.0, 1.0, -2.0, 2.0, -3.0, 3.0)));

        // Test size
        assert!(draw.size.is_none());
        draw.set_size(800.0, 600.0);
        assert_eq!(draw.size, Some((800.0, 600.0)));

        // Test extra
        assert!(draw.extra.is_none());
        draw.extra(|_, _| {});
        assert!(draw.extra.is_some());

        // Test style_2d
        assert_eq!(draw.style_2d, Style2D::Book);
        draw.set_style_2d(Style2D::Diagnostic);
        assert_eq!(draw.style_2d, Style2D::Diagnostic);

        // Test annotation
        assert!(draw.annotation.is_none());
        draw.set_annotation(|_, _| {});
        assert!(draw.annotation.is_some());

        // Test style_3d
        assert_eq!(draw.style_3d, Style3D::Book);
        draw.set_style_3d(Style3D::Shaded);
        assert_eq!(draw.style_3d, Style3D::Shaded);

        // Test cutaway
        assert!(draw.cutaway_3d.is_none());
        draw.set_cutaway(Some([1.0, 0.0, 0.0, 0.5]));
        assert_eq!(draw.cutaway_3d, Some([1.0, 0.0, 0.0, 0.5]));
        draw.set_cutaway(None);
        assert!(draw.cutaway_3d.is_none());

        // Test annotation_3d
        assert!(draw.annotation_3d.is_none());
        draw.set_annotation_3d(|_, _| {});
        assert!(draw.annotation_3d.is_some());

        // Test zoom_2d
        assert!(draw.zoom_2d.is_none());
        draw.zoom_2d(-0.5, 0.5, -1.0, 1.0, 0.1, 0.2, 0.3, 0.4);
        assert_eq!(draw.zoom_2d, Some(((-0.5, 0.5, -1.0, 1.0), (0.1, 0.2, 0.3, 0.4))));

        // Test disable_zoom_2d
        draw.disable_zoom_2d();
        assert!(draw.zoom_2d.is_none());

        // Test zoom_indicator
        draw.zoom_indicator("#ff0000", 0.8, 2.5);
        assert_eq!(draw.zoom_indicator_config, ("#ff0000".to_string(), 0.8, 2.5));

        // Test zoom_extra
        assert!(draw.zoom_extra.is_none());
        draw.zoom_extra(|_| {});
        assert!(draw.zoom_extra.is_some());

        // Test method chaining
        let mut draw = Draw::new();
        draw.show_cell_ids(true)
            .show_point_ids(true)
            .show_point_dots(true)
            .set_size(800.0, 600.0)
            .set_range_2d(-1.0, 1.0, -1.0, 1.0);
        assert!(draw.show_cell_ids);
        assert!(draw.show_point_ids);
        assert!(draw.show_point_dots);
        assert_eq!(draw.size, Some((800.0, 600.0)));
        assert_eq!(draw.range_2d, Some((-1.0, 1.0, -1.0, 1.0)));
    }

    #[test]
    fn draw_2d_diagnostic_frame_and_annotation_work() {
        let mesh = Samples::two_qua4();
        let path = std::env::temp_dir().join("gemlab_draw_diagnostic.svg");
        let annotation = std::cell::Cell::new([f64::NAN, f64::NAN]);
        let mut draw = Draw::new();
        draw.set_style_2d(Style2D::Diagnostic)
            .show_cell_ids(true)
            .show_point_ids(true)
            .show_point_dots(true)
            .set_annotation(|canvas, layout| {
                let at = layout.map([0.5, 0.5]);
                annotation.set(at);
                canvas.circle(at, 1.0, &figsvg::Stroke::hairline(), None);
            })
            .all(&mesh, &path)
            .unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("<rect"));
        assert!(text.contains("font-size=\"8\""));
        assert!(text.contains("fill=\"#e3f3ff\""));
        let at = annotation.get();
        let circle = format!(
            "<circle cx=\"{}\" cy=\"{}\"",
            super::canvas2d::number(at[0]),
            super::canvas2d::number(at[1])
        );
        assert!(text.contains(&circle), "the annotation circle center {at:?} is missing");
        let _ = std::fs::remove_file(path);

        let path = std::env::temp_dir().join("gemlab_draw_diagnostic_hidden.svg");
        let mut draw = Draw::new();
        draw.set_style_2d(Style2D::Diagnostic)
            .set_hide_axes(true)
            .all(&mesh, &path)
            .unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(!text.contains("<rect"));
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn draw_edge_markers_works() {
        if SAVE_FIGURE {
            let mesh = Samples::two_qua4();
            let features = Features::new(&mesh, false);
            let mut draw = Draw::new();
            draw.cells(&mesh).unwrap();
            draw.point_dots(&mesh);
            draw.edge_markers(&features).unwrap();
            draw.plot
                .set_equal_axes(true)
                .save("/tmp/gemlab/test_draw_edge_markers_works_1.svg")
                .unwrap();

            let mesh = Samples::ring_eight_qua8_rad1_thick1();
            let features = Features::new(&mesh, false);
            let mut draw = Draw::new();
            draw.cells(&mesh).unwrap();
            draw.point_dots(&mesh);
            draw.edge_markers(&features).unwrap();
            draw.plot
                .set_equal_axes(true)
                .set_figure_size_points(600.0, 600.0)
                .save("/tmp/gemlab/test_draw_edge_markers_works_2.svg")
                .unwrap();

            let mesh = Samples::two_hex8();
            let features = Features::new(&mesh, true);
            let mut draw = Draw::new();
            draw.cells(&mesh).unwrap();
            draw.point_dots(&mesh);
            draw.edge_markers(&features).unwrap();
            draw.plot
                .set_equal_axes(true)
                .set_figure_size_points(600.0, 600.0)
                .save("/tmp/gemlab/test_draw_edge_markers_works_3.svg")
                .unwrap();
        }
    }

    #[test]
    fn draw_normals_works() {
        if SAVE_FIGURE {
            let mesh = Samples::two_qua4();
            let features = Features::new(&mesh, false);
            let mut draw = Draw::new();
            draw.cells(&mesh).unwrap();
            draw.point_dots(&mesh);
            draw.normal_vectors(&features).unwrap();
            draw.plot
                .set_equal_axes(true)
                .save("/tmp/gemlab/test_draw_normals_works_1.svg")
                .unwrap();

            let mesh = Samples::ring_eight_qua8_rad1_thick1();
            let features = Features::new(&mesh, false);
            let mut draw = Draw::new();
            draw.cells(&mesh).unwrap();
            draw.point_dots(&mesh);
            draw.normal_vectors(&features).unwrap();
            draw.plot
                .set_equal_axes(true)
                .set_figure_size_points(600.0, 600.0)
                .save("/tmp/gemlab/test_draw_normals_works_2.svg")
                .unwrap();

            let mesh = Samples::two_hex8();
            let features = Features::new(&mesh, true);
            let mut draw = Draw::new();
            draw.cells(&mesh).unwrap();
            draw.point_dots(&mesh);
            draw.normal_vectors(&features).unwrap();
            draw.plot
                .set_equal_axes(true)
                .set_figure_size_points(600.0, 600.0)
                // .show("/tmp/gemlab/test_draw_normals_works_3.svg")
                .save("/tmp/gemlab/test_draw_normals_works_3.svg")
                .unwrap();
        }
    }

    #[test]
    fn draw_face_markers_works() {
        if SAVE_FIGURE {
            let mesh = Samples::two_hex8();
            let features = Features::new(&mesh, true);
            let mut draw = Draw::new();
            draw.cells(&mesh).unwrap();
            draw.point_dots(&mesh);
            draw.face_markers(&features).unwrap();
            draw.plot
                .set_equal_axes(true)
                .set_figure_size_points(600.0, 600.0)
                // .show("/tmp/gemlab/test_draw_face_markers_works.svg")
                .save("/tmp/gemlab/test_draw_face_markers_works.svg")
                .unwrap();
        }
    }

    #[test]
    fn draw_boundary_edges_works() {
        if SAVE_FIGURE {
            // let mesh = Samples::two_hex8();
            let mesh = Samples::block_3d_eight_hex20();
            let features = Features::new(&mesh, true);
            let mut draw = Draw::new();
            draw.boundary_edges_3d(&features);
            draw.point_dots(&mesh);
            draw.plot
                .set_equal_axes(true)
                .set_figure_size_points(800.0, 800.0)
                // .show("/tmp/gemlab/test_draw_boundary_edges_works.svg")
                .save("/tmp/gemlab/test_draw_boundary_edges_works.svg")
                .unwrap();
        }
    }

    #[test]
    fn draw_boundary_faces_works() {
        if SAVE_FIGURE {
            // let mesh = Samples::two_hex8();
            let mesh = Samples::block_3d_eight_hex20();
            let features = Features::new(&mesh, true);
            let mut draw = Draw::new();
            // draw.cells(&mesh).unwrap();
            // draw.point_dots(&mesh);
            draw.boundary_faces(&features);
            draw.boundary_edges_3d(&features);
            draw.plot
                .set_equal_axes(true)
                .set_figure_size_points(800.0, 800.0)
                // .show("/tmp/gemlab/test_draw_boundary_faces_works.svg")
                .save("/tmp/gemlab/test_draw_boundary_faces_works.svg")
                .unwrap();
        }
    }
}
