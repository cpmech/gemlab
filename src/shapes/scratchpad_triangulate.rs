use super::{GeoClass, Scratchpad};
use crate::StrError;
use russell_tensor::Tensor1;

impl Scratchpad {
    /// Triangulates a Tri or Qua geometric shape
    ///
    /// This function connects the existing nodes of the geometry (`geo_kind`) to make triangles.
    /// For some shapes, a few extra nodes are defined.
    ///
    /// # Output
    ///
    /// The results are available via the callback function: `f(t, i, m, x)` where:
    ///
    /// * `t` -- is the index of the triangle in `0..kind.triangulate_ntriangle()`
    /// * `i` -- is the corner index in `0..3`
    /// * `m` -- is the node number in `0..(kind.nnode()+kind.triangulate_extra_nnode())`
    /// * `x` -- holds the real coordinates of the node
    ///
    /// # Notes
    ///
    /// 1. This function works with Tri and Qua classes only
    pub fn triangulate<F>(&mut self, mut f: F) -> Result<(), StrError>
    where
        F: FnMut(usize, usize, usize, &Tensor1),
    {
        let kind = self.geo_kind;
        let class = kind.class();
        let tri_or_qua = class == GeoClass::Tri || class == GeoClass::Qua;
        if !tri_or_qua {
            return Err("triangulate works with Tri and Qua classes only");
        }
        if !self.ok_xxt {
            return Err("all components of the coordinates matrix must be set first");
        }
        let space_ndim = self.space_ndim();
        let nnode = kind.nnode();
        let mut x = Tensor1::new();
        for t in 0..kind.triangulate_ntriangle() {
            for i in 0..3 {
                let m = kind.triangulate_triangle_nodes(t, i);
                if m >= nnode {
                    // interpolation required
                    let k = m - nnode;
                    let ksi = kind.triangulate_extra_coords(k);
                    self.calc_coords(&mut x, ksi)?;
                } else {
                    // no interpolation required
                    for j in 0..space_ndim {
                        x.set(j, self.xxt.get(j, m));
                    }
                };
                f(t, i, m, &x);
            }
        }
        Ok(())
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use crate::geometry::{Point2d, Triangle2d};
    use crate::mesh::{Camera3D, Canvas as FigCanvas, Color, Layout, Stroke};
    use crate::shapes::scratchpad_testing::aux;
    use crate::shapes::{GeoClass, GeoKind};
    use russell_lab::approx_eq;
    use russell_lab::math::PI;

    const SAVE_FIGURE: bool = false;

    #[test]
    fn pad_triangulate_works() {
        let ninety = PI / 2.0;
        let forty_five = PI / 4.0;
        for kind in GeoKind::VALUES {
            let ntriangle = kind.triangulate_ntriangle();
            if ntriangle > 0 {
                let edge_nnode = kind.edge_nnode();
                let n_quads = (edge_nnode - 1) * (edge_nnode - 1);
                if kind.class() == GeoClass::Tri {
                    assert_eq!(ntriangle, n_quads);
                } else {
                    assert_eq!(ntriangle, n_quads * 2);
                }
                let expected_area = if kind.class() == GeoClass::Tri {
                    2.0 / (ntriangle as f64)
                } else {
                    4.0 / (ntriangle as f64)
                };
                let mut pad = aux::gen_scratchpad_with_coords_aligned(kind);
                let nnode_total = kind.nnode() + kind.triangulate_extra_nnode();
                let mut xx = vec![0.0; nnode_total];
                let mut yy = vec![0.0; nnode_total];
                let mut triangles = vec![vec![0; 3]; ntriangle];
                pad.triangulate(|t, i, m, x| {
                    xx[m] = x.get(0);
                    yy[m] = x.get(1);
                    triangles[t][i] = m;
                })
                .unwrap();
                for t in 0..ntriangle {
                    let a = triangles[t][0];
                    let b = triangles[t][1];
                    let c = triangles[t][2];
                    let xa = Point2d::from_slice(&[xx[a], yy[a]]);
                    let xb = Point2d::from_slice(&[xx[b], yy[b]]);
                    let xc = Point2d::from_slice(&[xx[c], yy[c]]);
                    let tri = Triangle2d::from_points(&xa, &xb, &xc);
                    approx_eq(tri.signed_area(), expected_area, 1e-14);
                    let (h0, h1, h2) = tri.internal_angles();
                    if kind.class() == GeoClass::Tri {
                        let mut angles = [h0, h1, h2];
                        angles.sort_by(|a, b| a.partial_cmp(b).unwrap());
                        let (smallest, middle, largest) = (angles[0], angles[1], angles[2]);
                        approx_eq(smallest, forty_five, 1e-14);
                        approx_eq(middle, forty_five, 1e-14);
                        approx_eq(largest, ninety, 1e-14);
                    } else {
                        if t % 2 == 0 {
                            approx_eq(h0, ninety, 1e-14);
                            approx_eq(h1, forty_five, 1e-14);
                            approx_eq(h2, forty_five, 1e-14);
                        } else {
                            approx_eq(h0, forty_five, 1e-14);
                            approx_eq(h1, ninety, 1e-14);
                            approx_eq(h2, forty_five, 1e-14);
                        }
                    }
                }
                if SAVE_FIGURE {
                    let layout = Layout::new((800.0, 600.0), pad.bounds_with_margin(), false);
                    let mut canvas = FigCanvas::new(800.0, 600.0);
                    for t in &triangles {
                        let points: Vec<_> = t.iter().map(|&m| layout.map([xx[m], yy[m]])).collect();
                        canvas.polygon(&points, &Stroke::hairline(), None);
                    }
                    pad.draw_shape(&mut canvas, &layout, Color::BLACK, true).unwrap();
                    let filename = format!("/tmp/gemlab/test_pad_triangulation_works_{}.svg", kind.to_string());
                    canvas.save(std::path::Path::new(&filename)).unwrap();
                }
            }
        }
    }

    #[test]
    fn pad_triangulate_works_2() {
        let space_ndim = 3; // shells
        for kind in GeoKind::VALUES {
            let ntriangle = kind.triangulate_ntriangle();
            if ntriangle > 0 {
                let mut pad = aux::gen_scratchpad_with_coords(space_ndim, kind);
                let nnode_total = kind.nnode() + kind.triangulate_extra_nnode();
                let mut xx = vec![0.0; nnode_total];
                let mut yy = vec![0.0; nnode_total];
                let mut zz = vec![0.0; nnode_total];
                let mut triangles = vec![vec![0; 3]; ntriangle];
                pad.triangulate(|t, i, m, x| {
                    xx[m] = x.get(0);
                    yy[m] = x.get(1);
                    zz[m] = x.get(2);
                    triangles[t][i] = m;
                })
                .unwrap();
                for t in 0..ntriangle {
                    let a = triangles[t][0];
                    let b = triangles[t][1];
                    let c = triangles[t][2];
                    let xa = Point2d::from_slice(&[xx[a], yy[a]]);
                    let xb = Point2d::from_slice(&[xx[b], yy[b]]);
                    let xc = Point2d::from_slice(&[xx[c], yy[c]]);
                    let tri = Triangle2d::from_points(&xa, &xb, &xc);
                    assert!(tri.signed_area() > 0.0);
                }
                if SAVE_FIGURE {
                    let points: Vec<[f64; 3]> = (0..nnode_total).map(|m| [xx[m], yy[m], zz[m]]).collect();
                    let mut camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
                    camera.fit_to_canvas(&points, 600.0, 600.0, 36.0, false, 0.1);
                    let mut canvas = FigCanvas::new(600.0, 600.0);
                    let stroke = Stroke::hairline()
                        .with_width(1.0)
                        .with_color(Color::new(0xfc, 0xb8, 0x27));
                    for t in &triangles {
                        let points: Vec<_> = t.iter().map(|&m| camera.map([xx[m], yy[m], zz[m]])).collect();
                        let mut cx = 0.0;
                        let mut cy = 0.0;
                        for p in &points {
                            cx += p[0];
                            cy += p[1];
                        }
                        canvas.polygon(&points, &stroke, Some(Color::new(0xfe, 0xfd, 0xdc).fill()));
                        canvas.text(
                            &format!("{}", t[0]),
                            [cx / 3.0, cy / 3.0],
                            8.0,
                            figsvg::Anchor::MiddleBaseline,
                            Color::BLACK,
                        );
                    }
                    pad.draw_shape_3d(&mut canvas, &camera, Color::BLACK, false).unwrap();
                    let filename = format!("/tmp/gemlab/test_pad_triangulation_works_2_{}.svg", kind.to_string());
                    canvas.save(std::path::Path::new(&filename)).unwrap();
                }
            }
        }
    }
}
