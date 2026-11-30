#[cfg(test)]
pub mod aux {
    use crate::shapes::{GeoKind, Scratchpad};
    use russell_lab::math::SQRT_2;

    // to test if variables are cleared before sum
    pub const NOISE: f64 = 1234.56;

    /// Generates pad Lin2 for tests
    pub fn gen_pad_lin2(l: f64) -> Scratchpad {
        let mut pad = Scratchpad::new(2, GeoKind::Lin2).unwrap();
        pad.set_xx(0, 0, 3.0);
        pad.set_xx(0, 1, 4.0);
        pad.set_xx(1, 0, 3.0 + l / SQRT_2);
        pad.set_xx(1, 1, 4.0 + l / SQRT_2);
        pad
    }

    /// Generates pad Tri3 for tests
    pub fn gen_pad_tri3() -> Scratchpad {
        let mut pad = Scratchpad::new(2, GeoKind::Tri3).unwrap();
        pad.set_xx(0, 0, 3.0);
        pad.set_xx(0, 1, 4.0);
        pad.set_xx(1, 0, 8.0);
        pad.set_xx(1, 1, 4.0);
        pad.set_xx(2, 0, 5.0);
        pad.set_xx(2, 1, 9.0);
        pad
    }

    /// Generates pad Qua4 for tests (a and b are half widths)
    pub fn gen_pad_qua4(xc: f64, yc: f64, a: f64, b: f64) -> Scratchpad {
        let mut pad = Scratchpad::new(2, GeoKind::Qua4).unwrap();
        pad.set_xx(0, 0, xc - a);
        pad.set_xx(0, 1, yc - b);
        pad.set_xx(1, 0, xc + a);
        pad.set_xx(1, 1, yc - b);
        pad.set_xx(2, 0, xc + a);
        pad.set_xx(2, 1, yc + b);
        pad.set_xx(3, 0, xc - a);
        pad.set_xx(3, 1, yc + b);
        pad
    }

    /// Generates pad Qua8 for tests (a and b are half widths)
    pub fn gen_pad_qua8(xc: f64, yc: f64, a: f64, b: f64) -> Scratchpad {
        let mut pad = Scratchpad::new(2, GeoKind::Qua8).unwrap();
        pad.set_xx(0, 0, xc - a);
        pad.set_xx(0, 1, yc - b);
        pad.set_xx(1, 0, xc + a);
        pad.set_xx(1, 1, yc - b);
        pad.set_xx(2, 0, xc + a);
        pad.set_xx(2, 1, yc + b);
        pad.set_xx(3, 0, xc - a);
        pad.set_xx(3, 1, yc + b);
        pad.set_xx(4, 0, xc);
        pad.set_xx(4, 1, yc - b);
        pad.set_xx(5, 0, xc + a);
        pad.set_xx(5, 1, yc);
        pad.set_xx(6, 0, xc);
        pad.set_xx(6, 1, yc + b);
        pad.set_xx(7, 0, xc - a);
        pad.set_xx(7, 1, yc);
        pad
    }

    /// Coordinates of the curved 8-node element used by the mixed-order integration tests
    #[rustfmt::skip]
    pub const CURVED_QUA8: [[f64; 2]; 8] = [
        [0.00, 0.00], [2.00, 0.10], [1.70, 1.30], [-0.20, 1.00],
        [1.00, 0.35], [2.05, 0.72], [0.75, 1.45], [-0.10, 0.55],
    ];

    /// Generates a Qua8 pad with the curved coordinates, shifted by `x_shift` in the first coordinate
    pub fn gen_pad_curved_qua8(x_shift: f64) -> Scratchpad {
        let mut pad = Scratchpad::new(2, GeoKind::Qua8).unwrap();
        for m in 0..8 {
            pad.set_xx(m, 0, CURVED_QUA8[m][0] + x_shift);
            pad.set_xx(m, 1, CURVED_QUA8[m][1]);
        }
        pad
    }

    /// Generates a mixed pad with a Qua4 field over the curved Qua8 geometry
    pub fn gen_pad_mixed_qua4_qua8(x_shift: f64) -> Scratchpad {
        let mut pad = Scratchpad::new_mixed(2, GeoKind::Qua4, GeoKind::Qua8).unwrap();
        for m in 0..8 {
            pad.set_xx(m, 0, CURVED_QUA8[m][0] + x_shift);
            pad.set_xx(m, 1, CURVED_QUA8[m][1]);
        }
        pad
    }

    /// Generates a bilinear Qua4 pad from the four corners of the curved element
    pub fn gen_pad_bilinear_qua4(x_shift: f64) -> Scratchpad {
        let mut pad = Scratchpad::new(2, GeoKind::Qua4).unwrap();
        for m in 0..4 {
            pad.set_xx(m, 0, CURVED_QUA8[m][0] + x_shift);
            pad.set_xx(m, 1, CURVED_QUA8[m][1]);
        }
        pad
    }

    /// Generates a mixed pad with a Qua8 field over the straight-edged Qua4 geometry (the four corners)
    pub fn gen_pad_mixed_qua8_qua4() -> Scratchpad {
        let mut pad = Scratchpad::new_mixed(2, GeoKind::Qua8, GeoKind::Qua4).unwrap();
        for m in 0..4 {
            pad.set_xx(m, 0, CURVED_QUA8[m][0]);
            pad.set_xx(m, 1, CURVED_QUA8[m][1]);
        }
        pad
    }

    /// Generates an equal-order mixed pad from the coordinates of a plain pad (kind = geo_kind)
    pub fn gen_pad_equal_order_mixed(pad: &Scratchpad) -> Scratchpad {
        let mut mixed = Scratchpad::new_mixed(pad.space_ndim(), pad.kind, pad.kind).unwrap();
        for j in 0..pad.xxt.nrow() {
            for m in 0..pad.xxt.ncol() {
                mixed.set_xx(m, j, pad.xxt.get(j, m));
            }
        }
        mixed
    }

    /// Generates pad Tet4 for tests
    pub fn gen_pad_tet4() -> Scratchpad {
        let mut pad = Scratchpad::new(3, GeoKind::Tet4).unwrap();
        pad.set_xx(0, 0, 2.0);
        pad.set_xx(0, 1, 3.0);
        pad.set_xx(0, 2, 4.0);
        pad.set_xx(1, 0, 6.0);
        pad.set_xx(1, 1, 3.0);
        pad.set_xx(1, 2, 2.0);
        pad.set_xx(2, 0, 2.0);
        pad.set_xx(2, 1, 5.0);
        pad.set_xx(2, 2, 1.0);
        pad.set_xx(3, 0, 4.0);
        pad.set_xx(3, 1, 3.0);
        pad.set_xx(3, 2, 6.0);
        pad
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/*

//
// NOTE: we don't need the functions below to be activated and making the coverage tool to go crazy.
// We only use these functions to create the figures that are already saved in data/figures.
//
#[cfg(test)]
mod tests {
    use super::aux;
    use crate::mesh::{Canvas, Colour, Layout};

    #[test]
    fn gen_pad_functions_figs() {
        let pad = aux::gen_pad_lin2(1.0);
        if false {
            let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            pad.draw_shape(&mut canvas, &layout, Colour::new(0x42, 0x7c, 0xe5), true);
            canvas.save(std::path::Path::new("/tmp/gemlab/test_gen_pad_functions_lin2.svg")).unwrap();
        }

        let pad = aux::gen_pad_tri3();
        if false {
            let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            pad.draw_shape(&mut canvas, &layout, Colour::new(0x42, 0x7c, 0xe5), true);
            canvas.save(std::path::Path::new("/tmp/gemlab/test_gen_pad_functions_tri3.svg")).unwrap();
        }

        let pad = aux::gen_pad_qua4(2.0, 1.0, 2.0, 1.5);
        if false {
            let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            pad.draw_shape(&mut canvas, &layout, Colour::new(0x42, 0x7c, 0xe5), true);
            canvas.save(std::path::Path::new("/tmp/gemlab/test_gen_pad_functions_qua4.svg")).unwrap();
        }

        let pad = aux::gen_pad_qua8(2.0, 1.0, 2.0, 1.5);
        if false {
            let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            pad.draw_shape(&mut canvas, &layout, Colour::new(0x42, 0x7c, 0xe5), true);
            canvas.save(std::path::Path::new("/tmp/gemlab/test_gen_pad_functions_qua8.svg")).unwrap();
        }

        let pad = aux::gen_pad_tet4();
        if false {
            // 3D shapes are not drawn on the figsvg path until Phase 2C
            let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
            let mut canvas = Canvas::new(800.0, 600.0);
            pad.draw_shape(&mut canvas, &layout, Colour::new(0x42, 0x7c, 0xe5), true);
            canvas.save(std::path::Path::new("/tmp/gemlab/test_gen_pad_functions_tet4.svg")).unwrap();
        }
    }
}
*/
