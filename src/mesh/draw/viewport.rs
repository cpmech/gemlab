//! Maps model coordinates to page pixels for the 2D SVG renderer.
//!
//! Ported from `pedroso_mesher`'s `core/io/svg.rs`, released under the MIT
//! license: the model window is fitted into the canvas with a fixed margin and a
//! uniform scale (or one scale per axis), and page `y` grows downward. The tick
//! selection (`nice_step`, `nice_ticks`) and the inset rectangle
//! ([Layout::in_rect]) are gemlab's additions for the diagnostic frame and the
//! zoom inset.
//!
//! The model window is the explicit `range_2d` when one is set; otherwise it is
//! the mesh bounding box grown by `m_range` of each extent on both sides. The
//! window is fitted into the canvas with an 8 px margin. Page `y` grows
//! downward, so the mapping flips the model `y` axis.

use crate::mesh::Mesh;

/// Margin between the model window and the canvas edge, in page pixels.
pub const LAYOUT_MARGIN_PX: f64 = 8.0;

/// Maps model coordinates to page pixels.
#[derive(Clone, Debug)]
pub struct Layout {
    canvas_w: f64,
    canvas_h: f64,
    bounds: (f64, f64, f64, f64),
    sx: f64,
    sy: f64,
    ox: f64,
    oy: f64,
}

impl Layout {
    /// Creates a layout for the given canvas size and model window.
    ///
    /// The window is `(xmin, xmax, ymin, ymax)`. When `unequal_exes` is
    /// `false`, both axes use the same scale and the drawing is centered; when
    /// it is `true`, each axis fills the available margin box independently.
    pub fn new(canvas_size: (f64, f64), bounds: (f64, f64, f64, f64), unequal_exes: bool) -> Self {
        Self::with_margin(canvas_size, bounds, unequal_exes, LAYOUT_MARGIN_PX)
    }

    /// Creates a layout for the given canvas size, model window, and inner margin.
    fn with_margin(canvas_size: (f64, f64), bounds: (f64, f64, f64, f64), unequal_exes: bool, margin: f64) -> Self {
        let (canvas_w, canvas_h) = canvas_size;
        let (xmin, xmax, ymin, ymax) = bounds;
        let avail_w = (canvas_w - 2.0 * margin).max(0.0);
        let avail_h = (canvas_h - 2.0 * margin).max(0.0);
        let dx = xmax - xmin;
        let dy = ymax - ymin;

        let (sx, sy, ox, oy) = if unequal_exes {
            let sx = if dx > 0.0 { avail_w / dx } else { 1.0 };
            let sy = if dy > 0.0 { avail_h / dy } else { 1.0 };
            (sx, sy, margin, margin)
        } else {
            let fit_w = if dx > 0.0 { avail_w / dx } else { f64::INFINITY };
            let fit_h = if dy > 0.0 { avail_h / dy } else { f64::INFINITY };
            let scale = if fit_w.is_finite() && fit_h.is_finite() {
                f64::min(fit_w, fit_h)
            } else if fit_w.is_finite() {
                fit_w
            } else if fit_h.is_finite() {
                fit_h
            } else {
                1.0
            };
            let ox = margin + (avail_w - dx * scale) * 0.5;
            let oy = margin + (avail_h - dy * scale) * 0.5;
            (scale, scale, ox, oy)
        };

        Layout {
            canvas_w,
            canvas_h,
            bounds,
            sx,
            sy,
            ox,
            oy,
        }
    }

    /// Creates a layout from a mesh, honoring `range_2d` when it is set.
    pub fn from_mesh(
        mesh: &Mesh,
        range_2d: Option<(f64, f64, f64, f64)>,
        m_range: f64,
        canvas_size: (f64, f64),
        unequal_exes: bool,
    ) -> Self {
        let bounds = match range_2d {
            Some(range) => range,
            None => {
                let (min, max) = mesh.get_limits();
                let dx = max[0] - min[0];
                let dy = max[1] - min[1];
                (
                    min[0] - m_range * dx,
                    max[0] + m_range * dx,
                    min[1] - m_range * dy,
                    max[1] + m_range * dy,
                )
            }
        };
        Self::new(canvas_size, bounds, unequal_exes)
    }

    /// Creates a layout that fits a model window into a page rectangle.
    ///
    /// `rect` is `(x0, y0, width, height)` in page pixels, with `(x0, y0)` the
    /// top-left corner. The window `(xmin, xmax, ymin, ymax)` is fitted inside the
    /// rectangle with the usual margin, so the inset can use the same mapping as the
    /// main drawing.
    pub fn in_rect(rect: (f64, f64, f64, f64), bounds: (f64, f64, f64, f64), unequal_exes: bool) -> Self {
        let (x0, y0, width, height) = rect;
        let mut layout = Self::new((width, height), bounds, unequal_exes);
        layout.ox += x0;
        layout.oy += y0;
        layout
    }

    /// Creates a layout that fits a model window into a page rectangle with zero inner margin.
    ///
    /// `rect` is `(x0, y0, width, height)` in page pixels, with `(x0, y0)` the
    /// top-left corner. Unlike [`Layout::in_rect`], no [`LAYOUT_MARGIN_PX`] padding
    /// is subtracted, so a square window `[xc - r, xc + r] x [yc - r, yc + r]` maps
    /// 1-to-1 onto the inscribed circle of a square inset.
    pub fn in_rect_exact(rect: (f64, f64, f64, f64), bounds: (f64, f64, f64, f64), unequal_exes: bool) -> Self {
        let (x0, y0, width, height) = rect;
        let mut layout = Self::with_margin((width, height), bounds, unequal_exes, 0.0);
        layout.ox += x0;
        layout.oy += y0;
        layout
    }

    /// Maps a model point to page pixels.
    pub fn map(&self, p: [f64; 2]) -> [f64; 2] {
        let (xmin, _, _, ymax) = self.bounds;
        [self.ox + (p[0] - xmin) * self.sx, self.oy + (ymax - p[1]) * self.sy]
    }

    /// Returns the horizontal scale in pixels per model unit.
    ///
    /// With `unequal_exes`, the vertical scale is independent; this method
    /// still returns the horizontal one.
    pub fn scale(&self) -> f64 {
        self.sx
    }

    /// Returns the model window `(xmin, xmax, ymin, ymax)`.
    pub fn bounds(&self) -> (f64, f64, f64, f64) {
        self.bounds
    }

    /// Returns the canvas size in page pixels.
    pub fn canvas_size(&self) -> (f64, f64) {
        (self.canvas_w, self.canvas_h)
    }

    /// Returns "nice" tick values for the horizontal and vertical axes.
    ///
    /// The steps follow the 1-2-5 sequence times a power of ten.
    pub fn ticks(&self, target: usize) -> (Vec<f64>, Vec<f64>) {
        let (xmin, xmax, ymin, ymax) = self.bounds;
        (nice_ticks(xmin, xmax, target), nice_ticks(ymin, ymax, target))
    }
}

/// Returns a 1-2-5 step that produces about `target` intervals over `span`.
pub(crate) fn nice_step(span: f64, target: usize) -> f64 {
    let count = target.max(1) as f64;
    let raw = span.abs() / count;
    if !raw.is_finite() || raw <= 0.0 {
        return 1.0;
    }
    let exponent = raw.log10().floor();
    let base = 10f64.powf(exponent);
    let fraction = raw / base;
    let nice = if fraction <= 1.0 {
        1.0
    } else if fraction <= 2.0 {
        2.0
    } else if fraction <= 5.0 {
        5.0
    } else {
        10.0
    };
    nice * base
}

/// Returns the multiples of a 1-2-5 step that lie inside `[min, max]`.
pub(crate) fn nice_ticks(min: f64, max: f64, target: usize) -> Vec<f64> {
    let (lo, hi) = if min <= max { (min, max) } else { (max, min) };
    if !lo.is_finite() || !hi.is_finite() || lo == hi {
        return Vec::new();
    }
    let step = nice_step(hi - lo, target);
    let first = (lo / step).ceil() as i64;
    let last = (hi / step).floor() as i64;
    if first > last {
        return Vec::new();
    }
    (first..=last)
        .map(|k| {
            let value = k as f64 * step;
            if value.abs() < step * 1e-9 {
                0.0
            } else {
                value
            }
        })
        .collect()
}

/// Formats a tick label without trailing zeros.
pub(crate) fn format_tick(value: f64, step: f64) -> String {
    let mut decimals = 0;
    let mut scaled = step.abs();
    while decimals < 12 {
        let rounded = scaled.round();
        if (scaled - rounded).abs() <= 1e-9 * scaled.abs().max(1.0) {
            break;
        }
        scaled *= 10.0;
        decimals += 1;
    }
    let mut text = format!("{:.*}", decimals, value);
    if text.contains('.') {
        while text.ends_with('0') {
            text.pop();
        }
        if text.ends_with('.') {
            text.pop();
        }
    }
    if text == "-0" {
        "0".to_string()
    } else {
        text
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::Samples;

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-9, "expected {b}, got {a}");
    }

    #[test]
    fn bounding_box_is_grown_by_the_range_multiplier() {
        let mesh = Samples::two_qua4();
        let layout = Layout::from_mesh(&mesh, None, 0.2, (800.0, 600.0), false);
        let (xmin, xmax, ymin, ymax) = layout.bounds();
        close(xmin, -0.4);
        close(xmax, 2.4);
        close(ymin, -0.2);
        close(ymax, 1.2);
        close(layout.scale(), 280.0);
        assert_eq!(layout.canvas_size(), (800.0, 600.0));

        let bottom_left = layout.map([xmin, ymin]);
        let top_right = layout.map([xmax, ymax]);
        assert!(bottom_left[0] >= LAYOUT_MARGIN_PX - 1e-9);
        assert!(bottom_left[1] <= 600.0 - LAYOUT_MARGIN_PX + 1e-9);
        assert!(top_right[0] <= 800.0 - LAYOUT_MARGIN_PX + 1e-9);
        assert!(top_right[1] >= LAYOUT_MARGIN_PX - 1e-9);
    }

    #[test]
    fn explicit_range_overrides_the_mesh_bounding_box() {
        let mesh = Samples::two_qua4();
        let layout = Layout::from_mesh(&mesh, Some((10.0, 20.0, 30.0, 40.0)), 0.5, (800.0, 600.0), false);
        assert_eq!(layout.bounds(), (10.0, 20.0, 30.0, 40.0));
        assert!(layout.map([10.0, 30.0])[0] >= LAYOUT_MARGIN_PX - 1e-9);
        assert!(layout.map([20.0, 40.0])[0] <= 800.0 - LAYOUT_MARGIN_PX + 1e-9);
    }

    #[test]
    fn equal_aspect_is_limited_by_the_horizontal_side_for_a_wide_mesh() {
        let layout = Layout::new((800.0, 600.0), (0.0, 10.0, 0.0, 1.0), false);
        close(layout.scale(), 784.0 / 10.0);
        let a = layout.map([0.0, 0.0]);
        let b = layout.map([10.0, 1.0]);
        close(a[0], LAYOUT_MARGIN_PX);
        close(b[0], 800.0 - LAYOUT_MARGIN_PX);
        assert!(a[1] >= LAYOUT_MARGIN_PX - 1e-9);
        assert!(b[1] <= 600.0 - LAYOUT_MARGIN_PX + 1e-9);
        let height_used = a[1] - b[1];
        close(height_used, 78.4);
    }

    #[test]
    fn equal_aspect_is_limited_by_the_vertical_side_for_a_tall_mesh() {
        let layout = Layout::new((800.0, 600.0), (0.0, 1.0, 0.0, 10.0), false);
        close(layout.scale(), 584.0 / 10.0);
        let a = layout.map([0.0, 0.0]);
        let b = layout.map([1.0, 10.0]);
        assert!(a[0] >= LAYOUT_MARGIN_PX - 1e-9);
        assert!(b[0] <= 800.0 - LAYOUT_MARGIN_PX + 1e-9);
        close(a[1], 600.0 - LAYOUT_MARGIN_PX);
        close(b[1], LAYOUT_MARGIN_PX);
        let width_used = b[0] - a[0];
        close(width_used, 58.4);
    }

    #[test]
    fn unequal_exes_uses_independent_scales() {
        let layout = Layout::new((800.0, 600.0), (0.0, 10.0, 0.0, 1.0), true);
        close(layout.scale(), 78.4);
        let a = layout.map([0.0, 0.0]);
        let b = layout.map([10.0, 1.0]);
        close(a[0], LAYOUT_MARGIN_PX);
        close(b[0], 800.0 - LAYOUT_MARGIN_PX);
        close(a[1], 600.0 - LAYOUT_MARGIN_PX);
        close(b[1], LAYOUT_MARGIN_PX);
    }

    #[test]
    fn y_grows_downward_so_the_model_bottom_left_is_the_page_bottom_left() {
        let layout = Layout::new((800.0, 600.0), (0.0, 784.0, 0.0, 584.0), false);
        let bottom_left = layout.map([0.0, 0.0]);
        let top_left = layout.map([0.0, 584.0]);
        close(bottom_left[0], LAYOUT_MARGIN_PX);
        close(bottom_left[1], 600.0 - LAYOUT_MARGIN_PX);
        close(top_left[0], LAYOUT_MARGIN_PX);
        close(top_left[1], LAYOUT_MARGIN_PX);
    }

    #[test]
    fn one_map_pair_is_known() {
        let layout = Layout::new((100.0, 100.0), (0.0, 2.0, 0.0, 1.0), false);
        let p = layout.map([1.5, 0.25]);
        close(p[0], 71.0);
        close(p[1], 60.5);
    }

    #[test]
    fn inset_layout_is_placed_inside_its_rectangle() {
        let layout = Layout::in_rect((480.0, 60.0, 240.0, 180.0), (0.0, 1.0, 0.0, 1.0), false);
        assert_eq!(layout.canvas_size(), (240.0, 180.0));
        close(layout.scale(), 164.0);
        let bottom_left = layout.map([0.0, 0.0]);
        let top_right = layout.map([1.0, 1.0]);
        close(bottom_left[0], 480.0 + 8.0 + 30.0);
        close(bottom_left[1], 60.0 + 8.0 + 164.0);
        close(top_right[0], 480.0 + 8.0 + 30.0 + 164.0);
        close(top_right[1], 60.0 + 8.0);
        assert!(bottom_left[0] >= 480.0 && top_right[0] <= 720.0);
        assert!(top_right[1] >= 60.0 && bottom_left[1] <= 240.0);
    }

    #[test]
    fn exact_inset_layout_maps_square_window_rim_to_rim() {
        let layout = Layout::in_rect_exact((480.0, 0.0, 240.0, 240.0), (0.1, 0.9, 0.1, 0.9), false);
        assert_eq!(layout.canvas_size(), (240.0, 240.0));
        close(layout.scale(), 240.0 / 0.8);
        let center = layout.map([0.5, 0.5]);
        close(center[0], 600.0);
        close(center[1], 120.0);
        let right_rim = layout.map([0.9, 0.5]);
        close(right_rim[0], 720.0);
        close(right_rim[1], 120.0);
        let top_rim = layout.map([0.5, 0.9]);
        close(top_rim[0], 600.0);
        close(top_rim[1], 0.0);
    }

    #[test]
    fn tick_steps_follow_the_one_two_five_sequence() {
        close(nice_step(10.0, 5), 2.0);
        close(nice_step(1.0, 5), 0.2);
        close(nice_step(0.3, 3), 0.1);
        close(nice_step(123.0, 4), 50.0);
        close(nice_step(0.004, 2), 0.002);
    }

    #[test]
    fn tick_values_are_inside_the_window_and_labels_are_trimmed() {
        let ticks = nice_ticks(0.0, 10.0, 5);
        let expected = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0];
        assert_eq!(ticks.len(), expected.len());
        for (value, want) in ticks.iter().zip(expected.iter()) {
            close(*value, *want);
        }
        assert_eq!(format_tick(1.0, 0.5), "1");
        assert_eq!(format_tick(0.30000000000000004, 0.1), "0.3");
        assert_eq!(format_tick(20.0, 10.0), "20");
        assert_eq!(format_tick(-0.0, 1.0), "0");
        assert_eq!(format_tick(2.5, 0.5), "2.5");
        assert_eq!(format_tick(0.0004, 0.0001), "0.0004");
    }

    #[test]
    fn ticks_are_computed_for_both_axes() {
        let layout = Layout::new((800.0, 600.0), (0.0, 10.0, -1.0, 1.0), false);
        let (x_ticks, y_ticks) = layout.ticks(5);
        assert!(x_ticks.len() >= 3);
        assert!(y_ticks.len() >= 2);
        assert!(x_ticks.iter().all(|v| *v >= 0.0 && *v <= 10.0));
        assert!(y_ticks.iter().all(|v| *v >= -1.0 && *v <= 1.0));
    }
}
