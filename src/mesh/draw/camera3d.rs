//! Orthographic 3D camera and style for the mesh drawing module.
//!
//! Ported from `pedroso_mesher`'s `core/io/svg.rs`, released under the MIT
//! license; the basis keeps that renderer's angle conventions:
//!
//! * `yaw = 0` looks at the `-Y` side of the model and `yaw = 90` at the `+X` side;
//! * `pitch = 0` is a horizontal view and `pitch = 90` a top view;
//! * `yaw = 45` with `pitch = atan(1 / sqrt(2))` is a true isometric view.
//!
//! The projection is orthographic: a world point is mapped to the camera plane
//! with `u = x · right`, `v = x · up`, and its depth is `x · view`, where a
//! larger depth is nearer the camera. Projecting is affine, so a straight line
//! in space stays a straight line on the page and a Bézier curve keeps its
//! control points (see [super::render3d]).

/// Style of the 3D mesh drawing.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Style3D {
    /// Book style: white faces, black outlines, heavier feature edges, no shading.
    #[default]
    Book,

    /// Shaded style: Lambertian cool slate faces and warm amber cut faces.
    Shaded,
}

/// Orthographic camera with a yaw/pitch basis and an optional page fit.
///
/// The basis is set by [Camera3D::new]. Until [Camera3D::fit_to_canvas] is
/// called, [Camera3D::map] returns the raw camera-plane coordinates `[u, v]`;
/// after the fit it returns page pixels with `v` growing downward.
#[derive(Clone, Copy, Debug)]
pub struct Camera3D {
    /// Camera-plane axis pointing to the right on the page.
    right: [f64; 3],

    /// Camera-plane axis pointing up on the page.
    up: [f64; 3],

    /// Direction from the scene toward the camera; larger depth is nearer.
    view: [f64; 3],

    /// Rotation about the world `Z` axis, in degrees.
    yaw_deg: f64,

    /// Camera elevation, in degrees.
    pitch_deg: f64,

    /// Page mapping computed by [Camera3D::fit_to_canvas].
    fit: Option<Fit3D>,
}

/// Mapping of the projected `[u, v]` window into page pixels.
#[derive(Clone, Copy, Debug)]
struct Fit3D {
    /// Left edge of the window on the `u` axis.
    u_min: f64,

    /// Top edge of the window on the `v` axis.
    v_max: f64,

    /// Pixels per model unit on the `u` axis.
    su: f64,

    /// Pixels per model unit on the `v` axis.
    sv: f64,

    /// Page coordinate of the window's left edge.
    ox: f64,

    /// Page coordinate of the window's top edge.
    oy: f64,
}

impl Camera3D {
    /// Yaw of the true isometric view, in degrees.
    pub const ISO_YAW_DEG: f64 = 45.0;

    /// Pitch of the true isometric view (`atan(1 / sqrt(2))`), in degrees.
    pub const ISO_PITCH_DEG: f64 = 35.264_389_682_754_65;

    /// Creates a camera from the yaw and pitch angles, in degrees.
    ///
    /// `yaw_deg` rotates the model about the world `Z` axis: `0` looks at the
    /// `-Y` side and `90` at the `+X` side. `pitch_deg` is the elevation: `0`
    /// is a horizontal view and `90` a top view. Non-finite angles are taken
    /// as zero.
    pub fn new(yaw_deg: f64, pitch_deg: f64) -> Self {
        let yaw_deg = if yaw_deg.is_finite() { yaw_deg } else { 0.0 };
        let pitch_deg = if pitch_deg.is_finite() { pitch_deg } else { 0.0 };
        let yaw = yaw_deg.to_radians();
        let pitch = pitch_deg.to_radians();
        let (sin_yaw, cos_yaw) = yaw.sin_cos();
        let (sin_pitch, cos_pitch) = pitch.sin_cos();
        Camera3D {
            right: [cos_yaw, sin_yaw, 0.0],
            up: [-sin_pitch * sin_yaw, sin_pitch * cos_yaw, cos_pitch],
            view: [cos_pitch * sin_yaw, -cos_pitch * cos_yaw, sin_pitch],
            yaw_deg,
            pitch_deg,
            fit: None,
        }
    }

    /// Returns the yaw angle in degrees.
    pub fn yaw_deg(&self) -> f64 {
        self.yaw_deg
    }

    /// Returns the pitch angle in degrees.
    pub fn pitch_deg(&self) -> f64 {
        self.pitch_deg
    }

    /// Returns the camera-plane axis that points to the right on the page.
    pub fn right(&self) -> [f64; 3] {
        self.right
    }

    /// Returns the camera-plane axis that points up on the page.
    pub fn up(&self) -> [f64; 3] {
        self.up
    }

    /// Returns the direction from the scene toward the camera.
    pub fn view(&self) -> [f64; 3] {
        self.view
    }

    /// Projects a world point to camera-plane coordinates `[u, v]`.
    pub fn project(&self, point: [f64; 3]) -> [f64; 2] {
        [dot(point, self.right), dot(point, self.up)]
    }

    /// Returns the signed depth of a world point (larger is nearer the camera).
    pub fn depth(&self, point: [f64; 3]) -> f64 {
        dot(point, self.view)
    }

    /// Returns the mean depth of a polygon; `0` for an empty polygon.
    pub fn centroid_depth(&self, points: &[[f64; 3]]) -> f64 {
        if points.is_empty() {
            return 0.0;
        }
        let mut sum = 0.0;
        for point in points {
            sum += self.depth(*point);
        }
        sum / points.len() as f64
    }

    /// Maps a world point to page pixels.
    ///
    /// Before [Camera3D::fit_to_canvas] this is the camera-plane projection;
    /// afterwards it is the fitted page position, with `v` growing downward.
    pub fn map(&self, point: [f64; 3]) -> [f64; 2] {
        let [u, v] = self.project(point);
        match self.fit {
            Some(fit) => [fit.ox + (u - fit.u_min) * fit.su, fit.oy + (fit.v_max - v) * fit.sv],
            None => [u, v],
        }
    }

    /// Fits the projected extent of `points` into a `width` by `height` canvas.
    ///
    /// The window is the projected bounding box grown by `m_range` of each
    /// extent on both sides, following the 2D layout's range multiplier. The
    /// window is then fitted inside a `margin_px` border and centered; with
    /// `unequal_exes` each axis fills the available box independently, so a
    /// square model would be stretched. Non-finite points are ignored.
    pub fn fit_to_canvas(
        &mut self,
        points: &[[f64; 3]],
        width: f64,
        height: f64,
        margin_px: f64,
        unequal_exes: bool,
        m_range: f64,
    ) {
        let (mut u_min, mut u_max) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut v_min, mut v_max) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut found = false;
        for point in points {
            let [u, v] = self.project(*point);
            if !u.is_finite() || !v.is_finite() {
                continue;
            }
            u_min = u_min.min(u);
            u_max = u_max.max(u);
            v_min = v_min.min(v);
            v_max = v_max.max(v);
            found = true;
        }
        if !found {
            (u_min, u_max, v_min, v_max) = (0.0, 1.0, 0.0, 1.0);
        }

        let grow = if m_range.is_finite() && m_range > 0.0 {
            m_range
        } else {
            0.0
        };
        let span_u = (u_max - u_min).max(1.0e-12);
        let span_v = (v_max - v_min).max(1.0e-12);
        let mut window_u_min = u_min - grow * span_u;
        let mut window_v_max = v_max + grow * span_v;
        let mut window_span_u = span_u * (1.0 + 2.0 * grow);
        let mut window_span_v = span_v * (1.0 + 2.0 * grow);
        let finite = window_u_min.is_finite()
            && window_v_max.is_finite()
            && window_span_u.is_finite()
            && window_span_v.is_finite();
        if !finite {
            // an extreme range multiplier overflows: fall back to the raw extent
            window_u_min = u_min;
            window_v_max = v_max;
            window_span_u = span_u;
            window_span_v = span_v;
        }

        let width = if width.is_finite() { width.max(1.0) } else { 1.0 };
        let height = if height.is_finite() { height.max(1.0) } else { 1.0 };
        let margin = if margin_px.is_finite() { margin_px.max(0.0) } else { 0.0 };
        let avail_w = (width - 2.0 * margin).max(10.0);
        let avail_h = (height - 2.0 * margin).max(10.0);
        let (su, sv) = if unequal_exes {
            (avail_w / window_span_u, avail_h / window_span_v)
        } else {
            let scale = (avail_w / window_span_u).min(avail_h / window_span_v);
            (scale, scale)
        };
        self.fit = Some(Fit3D {
            u_min: window_u_min,
            v_max: window_v_max,
            su,
            sv,
            ox: margin + 0.5 * (avail_w - window_span_u * su),
            oy: margin + 0.5 * (avail_h - window_span_v * sv),
        });
    }
}

/// Returns the dot product of two 3D vectors.
pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::SQRT_2;

    /// Page margin used by the tests, in pixels.
    const MARGIN: f64 = 36.0;

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-12, "expected {b}, got {a}");
    }

    fn close2(a: [f64; 2], b: [f64; 2]) {
        close(a[0], b[0]);
        close(a[1], b[1]);
    }

    fn cube_points() -> Vec<[f64; 3]> {
        let mut points = Vec::new();
        for z in [0.0, 1.0] {
            for y in [0.0, 1.0] {
                for x in [0.0, 1.0] {
                    points.push([x, y, z]);
                }
            }
        }
        points
    }

    #[test]
    fn yaw_zero_looks_at_the_minus_y_side() {
        let camera = Camera3D::new(0.0, 0.0);
        close3(camera.right(), [1.0, 0.0, 0.0]);
        close3(camera.up(), [0.0, 0.0, 1.0]);
        close3(camera.view(), [0.0, -1.0, 0.0]);
        // +X is to the right and +Z is up; +Y is behind the camera.
        close2(camera.project([2.0, 3.0, 4.0]), [2.0, 4.0]);
        assert!(camera.depth([0.0, -5.0, 0.0]) > camera.depth([0.0, 5.0, 0.0]));
    }

    #[test]
    fn yaw_ninety_looks_at_the_plus_x_side() {
        let camera = Camera3D::new(90.0, 0.0);
        close3(camera.right(), [0.0, 1.0, 0.0]);
        close3(camera.up(), [0.0, 0.0, 1.0]);
        close3(camera.view(), [1.0, 0.0, 0.0]);
        close2(camera.project([3.0, 2.0, 1.0]), [2.0, 1.0]);
        assert!(camera.depth([5.0, 0.0, 0.0]) > camera.depth([-5.0, 0.0, 0.0]));
    }

    #[test]
    fn pitch_zero_is_horizontal_and_pitch_ninety_is_a_top_view() {
        let horizontal = Camera3D::new(0.0, 0.0);
        close3(horizontal.up(), [0.0, 0.0, 1.0]);
        close2(horizontal.project([1.0, 2.0, 3.0]), [1.0, 3.0]);

        let top = Camera3D::new(0.0, 90.0);
        close3(top.right(), [1.0, 0.0, 0.0]);
        close3(top.up(), [0.0, 1.0, 0.0]);
        close3(top.view(), [0.0, 0.0, 1.0]);
        close2(top.project([1.0, 2.0, 3.0]), [1.0, 2.0]);
        assert!(top.depth([0.0, 0.0, 5.0]) > top.depth([0.0, 0.0, -5.0]));
    }

    #[test]
    fn the_isometric_view_has_three_equal_axis_lengths() {
        let camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
        let expected = (2.0f64 / 3.0).sqrt();
        for axis in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            let uv = camera.project(axis);
            close(f64::hypot(uv[0], uv[1]), expected);
        }

        // Z is vertical; X and Y are 30 degrees below and above the horizontal.
        let z = camera.project([0.0, 0.0, 1.0]);
        close2(z, [0.0, expected]);
        let x = camera.project([1.0, 0.0, 0.0]);
        let y = camera.project([0.0, 1.0, 0.0]);
        close(x[0], 0.5 * SQRT_2);
        close(y[0], 0.5 * SQRT_2);
        close(x[1], -expected / 2.0);
        close(y[1], expected / 2.0);
        assert!(camera.depth([1.0, 0.0, 0.0]) > 0.0);
    }

    #[test]
    fn the_page_fit_centers_the_projection_inside_the_margin() {
        let mut camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
        let points = cube_points();
        camera.fit_to_canvas(&points, 800.0, 600.0, MARGIN, false, 0.0);

        let (mut xmin, mut xmax) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut ymin, mut ymax) = (f64::INFINITY, f64::NEG_INFINITY);
        for point in &points {
            let p = camera.map(*point);
            xmin = xmin.min(p[0]);
            xmax = xmax.max(p[0]);
            ymin = ymin.min(p[1]);
            ymax = ymax.max(p[1]);
        }
        // the taller axis touches both margins, the other one is centered
        close(ymin, MARGIN);
        close(ymax, 600.0 - MARGIN);
        close(ymin + ymax, 600.0);
        assert!(xmin >= MARGIN - 1e-9);
        assert!(xmax <= 800.0 - MARGIN + 1e-9);
        close(xmin + xmax, 800.0);
        assert!(ymax - ymin > xmax - xmin);
    }

    #[test]
    fn unequal_exes_fills_both_axes_and_the_range_multiplier_shrinks_the_drawing() {
        let mut camera = Camera3D::new(0.0, 90.0);
        camera.fit_to_canvas(&cube_points(), 800.0, 600.0, 10.0, true, 0.0);
        close2(camera.map([0.0, 0.0, 0.0]), [10.0, 590.0]);
        close2(camera.map([1.0, 1.0, 0.0]), [790.0, 10.0]);

        let mut tight = Camera3D::new(0.0, 90.0);
        tight.fit_to_canvas(&cube_points(), 800.0, 600.0, 10.0, false, 0.0);
        let mut grown = Camera3D::new(0.0, 90.0);
        grown.fit_to_canvas(&cube_points(), 800.0, 600.0, 10.0, false, 0.5);
        let a = tight.map([0.0, 0.0, 0.0]);
        let b = tight.map([1.0, 1.0, 0.0]);
        let c = grown.map([0.0, 0.0, 0.0]);
        let d = grown.map([1.0, 1.0, 0.0]);
        assert!(f64::abs(d[0] - c[0]) < f64::abs(b[0] - a[0]));
        // both are centered on the page
        close(a[0] + b[0], 800.0);
        close(c[0] + d[0], 800.0);
    }

    #[test]
    fn a_degenerate_extent_and_non_finite_inputs_stay_finite() {
        let mut camera = Camera3D::new(30.0, 30.0);
        camera.fit_to_canvas(&[[2.0, 3.0, 4.0]], 800.0, 600.0, 10.0, false, 0.2);
        let p = camera.map([2.0, 3.0, 4.0]);
        assert!(p[0].is_finite() && p[1].is_finite());

        let mut camera = Camera3D::new(f64::NAN, f64::INFINITY);
        assert_eq!(camera.yaw_deg(), 0.0);
        assert_eq!(camera.pitch_deg(), 0.0);
        camera.fit_to_canvas(&[[f64::NAN, 0.0, 0.0]], 800.0, 600.0, 10.0, false, 0.0);
        let p = camera.map([0.0, 0.0, 0.0]);
        assert!(p[0].is_finite() && p[1].is_finite());

        // an extreme range multiplier falls back to the raw extent
        camera.fit_to_canvas(&cube_points(), 800.0, 600.0, 10.0, false, f64::MAX);
        let p = camera.map([0.5, 0.5, 0.5]);
        assert!(p[0].is_finite() && p[1].is_finite());
    }

    fn close3(a: [f64; 3], b: [f64; 3]) {
        close(a[0], b[0]);
        close(a[1], b[1]);
        close(a[2], b[2]);
    }
}
