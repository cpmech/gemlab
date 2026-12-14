mod camera3d;
pub(crate) mod canvas2d;
pub(crate) mod render3d;
mod viewport;

pub use camera3d::{Camera3D, Style3D};
pub use canvas2d::Style2D;
pub use figsvg::{Anchor, Canvas, Color, Fill, LineStyle, Stroke, Transform};
pub use viewport::Layout;

use super::canvas2d::{
    EDGE_MARKER_PX, draw_cell_ids, draw_cells, draw_frame, draw_normal_vector, draw_point_dots, draw_point_ids,
    parse_color,
};
use super::{Features, Mesh};
use crate::StrError;
use crate::shapes::Scratchpad;
use figsvg::{
    Anchor as FigAnchor, Canvas as FigCanvas, Color as FigColor, Stroke as FigStroke, Transform as FigTransform,
};
use russell_lab::math::PI;
use russell_lab::sort2;
use russell_tensor::Tensor1;
use std::ffi::OsStr;

/// Implements functions to draw cells, edges, and faces or the whole mesh
pub struct Draw<'a> {
    /// Multiplier used to set the drawing area range
    m_range: f64,

    /// Tolerance to decide if an edge is horizontal or vertical
    tol_edge_marker: f64,

    /// Multiplier to scale the length of the normal vectors
    m_normal_vector: f64,

    /// Multiplier to scale the length of the normal vectors for markers
    m_normal_vector_marker: f64,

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

    /// Enables zooming a circular region of the plot (2D meshes only)
    ///
    /// Holds `((xc, yc, radius), (u0, v0, d))` for the zoomed region; where:
    ///
    /// * `(xc, yc, radius)` -- the center and radius of the window in model units
    /// * `(u0, v0, d)` -- the position (normalized coordinates, `(u0, v0)` being the
    ///   bottom-left corner) and side of the inset as a fraction of the canvas width
    zoom_circle_2d: Option<((f64, f64, f64), (f64, f64, f64))>,

    /// Configures some characteristics of the zoom indicator
    ///
    /// Holds `(color, alpha, linewidth)` for the zoom indicator.
    zoom_indicator_config: (String, f64, f64),
}

impl<'a> Draw<'a> {
    /// Allocates a new instance
    pub fn new() -> Self {
        Draw {
            m_range: 0.2,
            tol_edge_marker: 1e-3,
            m_normal_vector: 0.05,
            m_normal_vector_marker: 0.1,
            show_cells: true,
            show_cell_ids: false,
            show_cell_marker: true,
            show_point_ids: false,
            show_point_marker: false,
            show_point_dots: false,
            show_edge_markers: false,
            show_face_markers: false,
            show_normal_vectors: false,
            show_boundary_edges_3d: true,
            show_boundary_faces: true,
            show_glyph_3d: false,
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
            style_2d: Style2D::Book,
            style_3d: Style3D::Book,
            cutaway_3d: None,
            canvas_2d: None,
            layout_2d: None,
            annotation: None,
            annotation_3d: None,
            zoom_2d: None,
            zoom_circle_2d: None,
            zoom_indicator_config: ("#f9d835".to_string(), 1.0, 2.0),
        }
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
    /// In the figsvg 3D renderer the layer strokes every open edge of the
    /// exterior shell: black in [Style3D::Book] and the diagnostic blue in
    /// [Style3D::Shaded]. An edge shared by two cells is interior to the union
    /// even when both of its faces lie on the exterior skin, so a ring at a
    /// shared plane is not stroked.
    ///
    /// Default: `true`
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
    /// and before the file is saved.
    pub fn set_annotation<F>(&mut self, callback: F) -> &mut Self
    where
        F: Fn(&mut FigCanvas, &Layout) + 'a,
    {
        self.annotation = Some(Box::new(callback));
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
    ///             .set_annotation(|canvas, layout| {
    ///                 let at = layout.map([0.3, 1.0]);
    ///                 canvas.text("HELLO", at, 12.0, gemlab::mesh::Anchor::MiddleBaseline, gemlab::mesh::Color::BLACK);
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
        self.zoom_circle_2d = None;
        self
    }

    /// Enables zooming a circular region of the plot (2D meshes only)
    ///
    /// The 2D renderer draws the zoom window as a colored indicator circle on the main
    /// drawing and the same layers (cells, cell ids, point dots, point ids) in a circular
    /// inset. The inset paints an opaque white background disc, maps the model square
    /// `[xc - radius, xc + radius] x [yc - radius, yc + radius]` with zero inner margin so
    /// the indicator rim matches the inset rim 1-to-1, clips at the circle inscribed in its
    /// square, and strokes the inset border with the same color and linewidth as
    /// [zoom_indicator](Self::zoom_indicator). The frame, the edge markers, and the normal
    /// vectors are not repeated in the inset.
    ///
    /// `zoom_circle_2d` and [zoom_2d](Self::zoom_2d) are alternatives: setting one clears
    /// the other, and [disable_zoom_2d](Self::disable_zoom_2d) clears both.
    ///
    /// **Approximation:** the indicator circle is sized with the horizontal scale of the
    /// main layout. Under [set_unequal_exes](Self::set_unequal_exes)`(true)` that scale
    /// differs from the vertical one, so the indicator is only approximate; the inset
    /// content itself always uses an isotropic layout.
    ///
    /// # Input
    ///
    /// * `xc, yc, radius` - the window in model units: the square
    ///   `[xc − radius, xc + radius] × [yc − radius, yc + radius]`
    /// * `u0, v0, d` - the position (normalized coordinates) and side of the inset square,
    ///   with `(u0, v0)` the **bottom-left** corner and `d` a fraction of the canvas width:
    ///   `x0 = u0·W`, `y0 = H·(1 − v0) − d·W`, side `d·W`
    ///
    /// # Examples
    ///
    /// ```
    /// use gemlab::mesh::{Draw, Samples};
    /// use gemlab::StrError;
    ///
    /// const SAVE_FIGURE: bool = false;
    ///
    /// fn main() -> Result<(), StrError> {
    ///     if SAVE_FIGURE {
    ///         let mesh = Samples::block_2d_four_qua12();
    ///         let mut draw = Draw::new();
    ///         draw.show_cell_ids(true)
    ///             .show_point_dots(true)
    ///             .set_range_2d(-0.5, 6.0, -0.5, 6.0)
    ///             .zoom_circle_2d(0.75, 0.75, 0.75, 0.6, 0.6, 0.3);
    ///         draw.all(&mesh, "/tmp/gemlab/doc_draw_zoom_circle_2d.svg")?;
    ///     }
    ///     Ok(())
    /// }
    /// ```
    pub fn zoom_circle_2d(&mut self, xc: f64, yc: f64, radius: f64, u0: f64, v0: f64, d: f64) -> &mut Self {
        self.zoom_circle_2d = Some(((xc, yc, radius), (u0, v0, d)));
        self.zoom_2d = None;
        self
    }

    /// Disables the mesh zooming
    ///
    /// Default: `None` (no zoom)
    pub fn disable_zoom_2d(&mut self) -> &mut Self {
        self.zoom_2d = None;
        self.zoom_circle_2d = None;
        self
    }

    /// Configures some characteristics of the zoom indicator
    ///
    /// Default: `("#f9d835", 1.0, 2.0)`
    ///
    /// # Input
    ///
    /// * `color` - color of the zoom indicator as `#rrggbb`
    /// * `alpha` - opacity of the zoom indicator in `[0, 1]`
    /// * `linewidth` - width of the zoom indicator line
    pub fn zoom_indicator(&mut self, color: &str, alpha: f64, linewidth: f64) -> &mut Self {
        self.zoom_indicator_config = (color.to_string(), alpha, linewidth);
        self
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
        let (color, alpha, linewidth) = &self.zoom_indicator_config;
        let stroke = FigStroke::hairline()
            .with_width(*linewidth)
            .with_color(parse_color(color))
            .with_opacity(*alpha);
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

    /// Draws the circular zoom indicator on the main drawing and the inset with the zoomed layers
    ///
    /// The window is the model square `[xc - radius, xc + radius] x [yc - radius, yc + radius]`.
    /// The placement `(u0, v0, d)` is normalized on the canvas with `(u0, v0)` the bottom-left
    /// corner of the inset square and `d` a fraction of the canvas width, so page
    /// `y0 = H * (1 - v0) - d * W`. The inset content is clipped at the circle inscribed in
    /// that square; the frame, the edge markers, and the normal vectors belong to the main
    /// drawing only.
    fn draw_zoom_circle_2d(&self, canvas: &mut FigCanvas, layout: &Layout, mesh: &Mesh) {
        let Some(((xc, yc, radius), (u0, v0, d))) = self.zoom_circle_2d else {
            return;
        };

        // indicator circle, mapped through the main layout
        let (color, alpha, linewidth) = &self.zoom_indicator_config;
        let stroke = FigStroke::hairline()
            .with_width(*linewidth)
            .with_color(parse_color(color))
            .with_opacity(*alpha);
        canvas.circle(layout.map([xc, yc]), radius * layout.scale(), &stroke, None);

        // inset square; (u0, v0) is the bottom-left corner and the side is a fraction of the width
        let (page_w, page_h) = layout.canvas_size();
        let x0 = u0 * page_w;
        let side = d * page_w;
        let y0 = page_h * (1.0 - v0) - side;
        let center = [x0 + side * 0.5, y0 + side * 0.5];

        // opaque white background disc inside the inset circle
        canvas.circle(center, side * 0.5, &FigStroke::none(), Some(FigColor::WHITE.fill()));

        // inset content, framed rim-to-rim with zero inner margin and clipped at the inscribed circle
        let clip = canvas.clip_circle(center, side * 0.5);
        let inset = Layout::in_rect_exact(
            (x0, y0, side, side),
            (xc - radius, xc + radius, yc - radius, yc + radius),
            false,
        );
        let layers = self.layers_2d();
        canvas.group(None, Some(clip), |c| draw_layers_2d(c, &inset, mesh, layers));

        // border drawn over the clipped content using the zoom indicator's color and linewidth
        canvas.circle(center, side * 0.5, &stroke, None);
    }

    /// Draws the mesh
    ///
    /// 2D meshes render on the figsvg canvas with [Style2D]; 3D meshes render
    /// with the orthographic [Camera3D] and [Style3D] on the same kind of canvas.
    ///
    /// **Note:** the `show_*` and `set_*` options configure the figsvg renderers;
    /// [set_annotation](Self::set_annotation) and
    /// [set_annotation_3d](Self::set_annotation_3d) add custom content after the mesh.
    ///
    /// # Input
    ///
    /// * `mesh` -- the mesh to be drawn
    /// * `filepath` -- may be a String, &str, or Path
    ///
    /// # Examples
    ///
    /// ```
    /// use gemlab::mesh::{Draw, Samples, Stroke};
    /// use gemlab::StrError;
    ///
    /// const SAVE_FIGURE: bool = false;
    ///
    /// fn main() -> Result<(), StrError> {
    ///     if SAVE_FIGURE {
    ///         // use sample mesh
    ///         let mesh = Samples::ring_eight_qua8_rad1_thick1();
    ///
    ///         // draw mesh with the two circle guides
    ///         let mut draw = Draw::new();
    ///         draw.set_annotation(|canvas, layout| {
    ///             let stroke_in = Stroke::medium().with_color(gemlab::mesh::Color::new(0xff, 0x00, 0x00));
    ///             let stroke_out = Stroke::medium().with_color(gemlab::mesh::Color::new(0x00, 0x00, 0xff));
    ///             canvas.circle(layout.map([0.0, 0.0]), 1.0 * layout.scale(), &stroke_in, None);
    ///             canvas.circle(layout.map([0.0, 0.0]), 2.0 * layout.scale(), &stroke_out, None);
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
            self.draw_zoom_circle_2d(&mut canvas, &layout, mesh);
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

        // the text is rotated about the anchor itself, so the glyphs stay on the leader tip
        let midpoint = layout.map([x.get(0), x.get(1)]);
        let anchor = layout.map([x.get(0) + s * un.get(0), x.get(1) + s * un.get(1)]);

        // the marker runs along the page-space leader (+y is down in SVG); snap near-horizontal
        // and near-vertical normals so that the text stays exactly horizontal or vertical
        let deg = if f64::abs(un.get(1)) < tol_edge_marker {
            0.0
        } else if f64::abs(un.get(0)) < tol_edge_marker {
            90.0
        } else {
            f64::atan((anchor[1] - midpoint[1]) / (anchor[0] - midpoint[0])) * 180.0 / PI
        };

        canvas.line(midpoint, anchor, &FigStroke::hairline());
        canvas.group(Some(FigTransform::rotate(deg, anchor[0], anchor[1])), None, |c| {
            c.text(
                &format!("{}", marker),
                anchor,
                EDGE_MARKER_PX,
                FigAnchor::MiddleBaseline,
                FigColor::BLACK,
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
    use super::{Camera3D, Draw, FigAnchor, FigCanvas, FigColor, Style2D, Style3D};
    use crate::mesh::{Features, Mesh, Samples};
    use md5::{Digest, Md5};
    use std::sync::atomic::{AtomicU64, Ordering};

    const SAVE_FIGURE: bool = false;

    // Regenerate with:
    // cargo test print_golden_two_qua4_book_md5 -- --ignored --nocapture
    const GOLDEN_TWO_QUA4_BOOK_MD5: &str = "3c68793fcf2697c86d5ba64283bc4014";

    fn render_golden_two_qua4_book() -> String {
        let mesh = Samples::two_qua4();
        let path = std::env::temp_dir().join("gemlab_golden_two_qua4_book.svg");
        let mut draw = Draw::new();
        draw.all(&mesh, &path).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        Md5::digest(&bytes).iter().map(|b| format!("{:02x}", b)).collect()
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

    /// Draws the local ids of the cell nodes on the 3D canvas
    fn draw_cell_local_ids(canvas: &mut FigCanvas, camera: &Camera3D, mesh: &Mesh) {
        for cell in &mesh.cells {
            for m in 0..cell.points.len() {
                let p = &mesh.points[cell.points[m]].coords;
                let at = camera.map([p[0], p[1], p[2]]);
                canvas.text(
                    &format!("{m}"),
                    at,
                    9.0,
                    FigAnchor::MiddleBaseline,
                    FigColor::new(0x17, 0xaf, 0x14),
                );
            }
        }
    }

    /// Draws a short caption at the projected world point
    fn draw_caption(canvas: &mut FigCanvas, camera: &Camera3D, point: [f64; 3], text: &str) {
        canvas.text(text, camera.map(point), 12.0, FigAnchor::MiddleTop, FigColor::BLACK);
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
        if SAVE_FIGURE {
            let mut draw = Draw::new();
            draw.show_point_dots(true)
                .set_size(600.0, 600.0)
                .set_range_3d(0.0, 5.3, 0.0, 1.2, 0.0, 1.2)
                .set_annotation_3d(|canvas, camera| {
                    draw_cell_local_ids(canvas, camera, &mesh);
                    draw_caption(canvas, camera, [1.2, 1.33, 1.33], "Lin2");
                    draw_caption(canvas, camera, [2.6, 1.33, 1.33], "Lin3");
                    draw_caption(canvas, camera, [4.0, 1.33, 1.33], "Lin4");
                    draw_caption(canvas, camera, [5.4, 1.33, 1.33], "Lin5");
                });
            draw.all(&mesh, "/tmp/gemlab/test_draw_cells_and_points_work_1_lin_3d.svg")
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
        if SAVE_FIGURE {
            let mut draw = Draw::new();
            draw.show_point_dots(true)
                .set_size(600.0, 600.0)
                .set_range_3d(0.0, 2.2, 0.0, 2.2, 0.0, 2.2)
                .set_annotation_3d(|canvas, camera| {
                    draw_cell_local_ids(canvas, camera, &mesh);
                    draw_caption(canvas, camera, [0.5, -0.15, 0.0], "Tet4");
                    draw_caption(canvas, camera, [1.7, -0.15, 0.0], "Tet10");
                    draw_caption(canvas, camera, [1.1, 1.05, 0.8], "Tet20");
                });
            draw.all(&mesh, "/tmp/gemlab/test_draw_cells_and_points_work_4_tet.svg")
                .unwrap();
        }

        // hex cells ---------------------------------------------------------------------------
        let mesh = Samples::hex_cells();
        if SAVE_FIGURE {
            let mut draw = Draw::new();
            draw.show_point_dots(true)
                .set_size(600.0, 600.0)
                .set_range_3d(0.0, 3.0, 0.0, 3.0, 0.0, 2.5)
                .set_annotation_3d(|canvas, camera| {
                    draw_cell_local_ids(canvas, camera, &mesh);
                    draw_caption(canvas, camera, [0.5, -0.25, 0.0], "Hex8");
                    draw_caption(canvas, camera, [2.3, -0.25, 0.0], "Hex20");
                    draw_caption(canvas, camera, [0.3, 1.1, 2.0], "Hex32");
                });
            draw.all(&mesh, "/tmp/gemlab/test_draw_cells_and_points_work_5_hex.svg")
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
            .zoom_2d(-0.05, 1.55, -0.05, 1.55, 0.6, 0.6, 0.3, 0.3);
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
    fn draw_2d_zoom_circle_draws_a_clipped_inset_and_the_indicator() {
        // main layout of Samples::two_qua4: window (-0.4, 2.4) x (-0.2, 1.2) on the
        // 800 x 600 canvas, so the scale is 280 px/unit and the origin is (8, 104)
        let mesh = Samples::two_qua4();
        let mut draw = Draw::new();
        draw.show_point_dots(true)
            .zoom_indicator("#123456", 1.0, 2.0)
            .zoom_circle_2d(0.5, 0.5, 0.4, 0.6, 0.6, 0.3);
        let svg = render_2d_text(&mut draw, &mesh, "zoom_circle");

        // indicator circle: (0.5, 0.5) maps to (260, 300) and r = 0.4 * 280 = 112
        let indicator = "<circle cx=\"260\" cy=\"300\" r=\"112\" \
                         stroke=\"#123456\" stroke-width=\"2\"";
        assert!(
            svg.contains(indicator),
            "the zoom indicator circle is missing from:\n{}",
            svg
        );

        // inset square: x0 = 0.6 * 800 = 480, side = 0.3 * 800 = 240,
        // y0 = 600 * (1 - 0.6) - 240 = 0, so the circle is centered at (600, 120) with r = 120
        let definition = "<clipPath id=\"clip0\"><circle cx=\"600\" cy=\"120\" r=\"120\" /></clipPath>";
        assert!(svg.contains(definition), "the inset clip circle is missing");

        // opaque white background disc painted before the clipped inset group
        let background = "<circle cx=\"600\" cy=\"120\" r=\"120\" stroke=\"none\" fill=\"#ffffff\" />";
        let bg_pos = svg
            .find(background)
            .expect("the opaque white inset background disc is missing");

        // border circle stroked over the clipped inset using zoom_indicator's color and linewidth
        let border = "<circle cx=\"600\" cy=\"120\" r=\"120\" \
                      stroke=\"#123456\" stroke-width=\"2\"";
        let border_pos = svg
            .find(border)
            .expect("the indicator-matched inset border circle is missing");

        // the clipped inset holds the window's cells and dots; with zero inner margin, the
        // inset scale is side / (2 * radius) = 240 / 0.8 = 300, so model (0, 0) and (1, 0)
        // map to (450, 270) and (750, 270) and the window center (0.5, 0.5) maps to (600, 120)
        let start = svg
            .find("<g clip-path=\"url(#clip")
            .expect("the inset clip group is missing");
        assert!(
            bg_pos < start,
            "the white background disc must precede the clipped mesh"
        );
        assert!(
            border_pos > start,
            "the border circle must be drawn over the clipped mesh"
        );
        let body = &svg[start..];
        let end = body.find("</g>").expect("the inset clip group is not closed");
        let inset = &body[..end];
        assert_eq!(
            inset.matches("<path d=\"M ").count(),
            7,
            "the inset cell edges are missing"
        );
        assert_eq!(inset.matches("<circle ").count(), 6, "the inset point dots are missing");
        assert!(
            inset.contains("M 450 270 L 750 270"),
            "the inset does not map the zoom window rim-to-rim"
        );
    }

    #[test]
    fn draw_2d_zoom_indicator_honors_alpha() {
        let mesh = Samples::two_qua4();
        let mut draw = Draw::new();
        draw.zoom_indicator("#123456", 0.5, 2.0)
            .zoom_circle_2d(0.5, 0.5, 0.4, 0.6, 0.6, 0.3);
        let svg = render_2d_text(&mut draw, &mesh, "zoom_circle_alpha");
        assert!(
            svg.contains("stroke=\"#123456\" stroke-width=\"2\" stroke-opacity=\"0.5\""),
            "expected translucent zoom indicator stroke in:\n{}",
            svg
        );
    }

    #[test]
    fn draw_2d_zoom_circle_uses_the_horizontal_scale_for_the_indicator_only() {
        // with unequal axes the main layout has sx = 784 / 2.8 = 280 and sy = 584 / 1.4
        let mesh = Samples::two_qua4();
        let mut draw = Draw::new();
        draw.set_unequal_exes(true)
            .zoom_indicator("#123456", 1.0, 2.0)
            .zoom_circle_2d(0.5, 0.5, 0.4, 0.6, 0.6, 0.3);
        let svg = render_2d_text(&mut draw, &mesh, "zoom_circle_unequal");

        // the indicator is centered at (260, 300) and uses the horizontal scale: r = 112
        let indicator = "<circle cx=\"260\" cy=\"300\" r=\"112\" stroke=\"#123456\"";
        assert!(
            svg.contains(indicator),
            "the indicator does not use the horizontal scale in:\n{}",
            svg
        );
        assert!(!svg.contains("r=\"166.857\""), "the indicator uses the vertical scale");

        // the inset is isotropic with exact rim-to-rim scale 300:
        // model (0, 0) and (1, 0) map to (450, 270) and (750, 270)
        let start = svg
            .find("<g clip-path=\"url(#clip")
            .expect("the inset clip group is missing");
        let body = &svg[start..];
        let end = body.find("</g>").expect("the inset clip group is not closed");
        let inset = &body[..end];
        assert!(
            inset.contains("M 450 270 L 750 270"),
            "the inset content is not isotropic"
        );
    }

    #[test]
    fn draw_2d_zoom_circle_replaces_the_rectangular_zoom() {
        let mesh = Samples::two_qua4();
        let mut draw = Draw::new();
        draw.zoom_2d(0.0, 1.0, 0.0, 1.0, 0.6, 0.6, 0.3, 0.3)
            .zoom_circle_2d(0.5, 0.5, 0.4, 0.6, 0.6, 0.3);
        assert!(draw.zoom_2d.is_none());
        assert!(draw.zoom_circle_2d.is_some());

        let svg = render_2d_text(&mut draw, &mesh, "zoom_circle_replaces_zoom");
        assert_eq!(
            svg.matches("<rect").count(),
            1,
            "the rectangular zoom left an indicator or a clip (expected only the canvas background rect)"
        );
        assert_eq!(svg.matches("<clipPath").count(), 1);
        assert!(svg.contains("<clipPath id=\"clip0\"><circle "));

        // the reverse setting also keeps only one zoom
        draw.zoom_2d(0.0, 1.0, 0.0, 1.0, 0.6, 0.6, 0.3, 0.3);
        assert!(draw.zoom_2d.is_some());
        assert!(draw.zoom_circle_2d.is_none());

        // disabling clears both
        draw.zoom_circle_2d(0.5, 0.5, 0.4, 0.6, 0.6, 0.3).disable_zoom_2d();
        assert!(draw.zoom_2d.is_none());
        assert!(draw.zoom_circle_2d.is_none());
        let svg = render_2d_text(&mut draw, &mesh, "zoom_circle_off");
        assert!(!svg.contains("clip-path"));
        assert!(!svg.contains("<defs>"));
    }

    #[test]
    fn draw_2d_zoom_circle_is_deterministic() {
        let mesh = Samples::two_qua4();
        let mut draw = Draw::new();
        draw.show_cell_ids(true)
            .show_point_dots(true)
            .zoom_circle_2d(0.5, 0.5, 0.4, 0.6, 0.6, 0.3);
        let first = render_2d_text(&mut draw, &mesh, "zoom_circle_deterministic");
        let second = render_2d_text(&mut draw, &mesh, "zoom_circle_deterministic");
        assert_eq!(first, second);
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
    fn draw_3d_honors_the_cutaway_and_the_book_style() {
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
    ///
    /// `boundary_edges` overrides the boundary-edge option when given; `None`
    /// keeps the default.
    fn render_3d_text(mesh: &Mesh, label: &str, boundary_edges: Option<bool>) -> String {
        let path = std::env::temp_dir().join(format!("gemlab_draw_3d_{}_{}.svg", label, std::process::id()));
        let mut draw = Draw::new();
        draw.set_style_3d(Style3D::Shaded).set_m_range(0.0);
        if let Some(value) = boundary_edges {
            draw.show_boundary_edges_3d(value);
        }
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
        // the overlay is on by default: two Hex8 stacked along z, so the ring at
        // the shared plane z = 1 is not open; 4 bottom + 4 top + 8 vertical
        // segments remain
        let mesh = Samples::two_hex8();
        let svg = render_3d_text(&mesh, "two_hex8_default", None);
        assert_eq!(overlay_strokes(&svg), 16);

        // the option still turns the overlay off
        let svg = render_3d_text(&mesh, "two_hex8_off", Some(false));
        assert_eq!(overlay_strokes(&svg), 0);

        // an isolated Hex8: all 12 edges of the cube are free
        let svg = render_3d_text(&Samples::one_hex8(), "one_hex8", None);
        assert_eq!(overlay_strokes(&svg), 12);

        // an isolated Qua4 shell in 3D: every one of its four edges is free, so
        // the overlay count equals its edge count
        let mut shell = Samples::one_qua4();
        shell.ndim = 3;
        for point in &mut shell.points {
            point.coords.push(0.0);
        }
        let svg = render_3d_text(&shell, "qua4_shell", None);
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
                .set_camera(30.0, 30.0);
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

        // Test show_boundary_edges_3d
        assert!(draw.show_boundary_edges_3d);
        draw.show_boundary_edges_3d(false);
        assert!(!draw.show_boundary_edges_3d);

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

        // Test zoom_circle_2d
        assert!(draw.zoom_circle_2d.is_none());
        draw.zoom_circle_2d(0.5, 0.5, 0.4, 0.6, 0.6, 0.3);
        assert_eq!(draw.zoom_circle_2d, Some(((0.5, 0.5, 0.4), (0.6, 0.6, 0.3))));
        assert!(draw.zoom_2d.is_none());

        // Test disable_zoom_2d
        draw.disable_zoom_2d();
        assert!(draw.zoom_2d.is_none());
        assert!(draw.zoom_circle_2d.is_none());

        // Test zoom_indicator
        draw.zoom_indicator("#ff0000", 0.8, 2.5);
        assert_eq!(draw.zoom_indicator_config, ("#ff0000".to_string(), 0.8, 2.5));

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
        assert!(text.matches("<rect").count() > 1);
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
        assert_eq!(text.matches("<rect").count(), 1);
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn draw_edge_markers_works() {
        if SAVE_FIGURE {
            let mesh = Samples::two_qua4();
            Draw::new()
                .show_point_dots(true)
                .show_edge_markers(true)
                .all(&mesh, "/tmp/gemlab/test_draw_edge_markers_works_1.svg")
                .unwrap();

            let mesh = Samples::ring_eight_qua8_rad1_thick1();
            Draw::new()
                .show_point_dots(true)
                .show_edge_markers(true)
                .set_size(600.0, 600.0)
                .all(&mesh, "/tmp/gemlab/test_draw_edge_markers_works_2.svg")
                .unwrap();

            let mesh = Samples::two_hex8();
            Draw::new()
                .show_point_dots(true)
                .show_edge_markers(true)
                .set_size(600.0, 600.0)
                .all(&mesh, "/tmp/gemlab/test_draw_edge_markers_works_3.svg")
                .unwrap();
        }
    }

    #[test]
    fn draw_normals_works() {
        if SAVE_FIGURE {
            let mesh = Samples::two_qua4();
            Draw::new()
                .show_point_dots(true)
                .show_normal_vectors(true)
                .all(&mesh, "/tmp/gemlab/test_draw_normals_works_1.svg")
                .unwrap();

            let mesh = Samples::ring_eight_qua8_rad1_thick1();
            Draw::new()
                .show_point_dots(true)
                .show_normal_vectors(true)
                .set_size(600.0, 600.0)
                .all(&mesh, "/tmp/gemlab/test_draw_normals_works_2.svg")
                .unwrap();

            let mesh = Samples::two_hex8();
            Draw::new()
                .show_point_dots(true)
                .show_normal_vectors(true)
                .set_size(600.0, 600.0)
                .all(&mesh, "/tmp/gemlab/test_draw_normals_works_3.svg")
                .unwrap();
        }
    }

    #[test]
    fn draw_face_markers_works() {
        if SAVE_FIGURE {
            let mesh = Samples::two_hex8();
            Draw::new()
                .show_point_dots(true)
                .show_face_markers(true)
                .set_size(600.0, 600.0)
                .all(&mesh, "/tmp/gemlab/test_draw_face_markers_works.svg")
                .unwrap();
        }
    }

    #[test]
    fn draw_boundary_edges_works() {
        if SAVE_FIGURE {
            let mesh = Samples::block_3d_eight_hex20();
            Draw::new()
                .show_boundary_edges_3d(true)
                .show_point_dots(true)
                .set_size(800.0, 800.0)
                .all(&mesh, "/tmp/gemlab/test_draw_boundary_edges_works.svg")
                .unwrap();
        }
    }

    #[test]
    fn draw_boundary_faces_works() {
        if SAVE_FIGURE {
            let mesh = Samples::block_3d_eight_hex20();
            Draw::new()
                .show_boundary_edges_3d(true)
                .set_size(800.0, 800.0)
                .all(&mesh, "/tmp/gemlab/test_draw_boundary_faces_works.svg")
                .unwrap();
        }
    }
}
