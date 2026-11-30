use super::AsCell;
use crate::mesh::{GeoClass, Mesh, PointId};
use crate::shapes::{GeoKind, Scratchpad};
use std::collections::HashMap;

/// Holds the result of a triangulation
pub struct Triangulation {
    /// X coordinates of the points
    pub xx: Vec<f64>,

    /// Y coordinates of the points
    pub yy: Vec<f64>,

    /// Z coordinates of the points
    pub zz: Vec<f64>,

    /// Triangles (connectivity) defined by point indices
    pub triangles: Vec<Vec<PointId>>,
}

impl Triangulation {
    /// Triangulates a surface defined by Cells or Faces (AsCell) in 2D or 3D
    ///
    /// **Note:** Only Tri and Qua cells will be triangulated; other cell classes will be ignored.
    /// Therefore, the result may be empty if no Tri or Qua cells are found on the surface.
    pub fn from_surface<T: AsCell>(mesh: &Mesh, surface: &[&T]) -> Self {
        // constants
        let ndim = mesh.ndim;

        // auxiliary
        let mut old_point_id_to_new_point_id: HashMap<PointId, PointId> = HashMap::new();
        let mut pads: HashMap<GeoKind, Scratchpad> = HashMap::new();
        let mut connectivity = vec![0; 3]; // 3 nodes per triangle

        // results
        let mut res = Triangulation {
            xx: Vec::new(),
            yy: Vec::new(),
            zz: Vec::new(),
            triangles: Vec::new(),
        };

        // loop over all surface cells
        for cell in surface {
            // skip non-Tri/Qua cells
            let kind = cell.kind();
            let class = kind.class();
            let tri_or_qua = class == GeoClass::Tri || class == GeoClass::Qua;
            if !tri_or_qua {
                continue;
            }

            // constants
            let points = cell.points();
            let nnode = kind.nnode();
            let extra_nnode = kind.triangulate_extra_nnode();
            let mut extra_points = vec![usize::MAX; extra_nnode];

            // set scratchpad
            let pad = pads.entry(kind).or_insert_with(|| Scratchpad::new(ndim, kind).unwrap());
            mesh.set_pad(pad, points);

            // loop over triangles and add them to the list of triangles
            pad.triangulate(|_, i, m, x| {
                let p = if m < nnode {
                    // existing point
                    let p_old = points[m];
                    *old_point_id_to_new_point_id.entry(p_old).or_insert_with(|| {
                        let p_new = res.xx.len();
                        res.xx.push(x.get(0));
                        res.yy.push(x.get(1));
                        if ndim == 3 {
                            res.zz.push(x.get(2));
                        }
                        p_new
                    })
                } else {
                    // extra point
                    let k = m - nnode;
                    if extra_points[k] == usize::MAX {
                        let p_new = res.xx.len();
                        extra_points[k] = p_new;
                        res.xx.push(x.get(0));
                        res.yy.push(x.get(1));
                        if ndim == 3 {
                            res.zz.push(x.get(2));
                        }
                        p_new
                    } else {
                        extra_points[k]
                    }
                };
                connectivity[i] = p;
                if i == 2 {
                    // last corner
                    res.triangles.push(connectivity.clone());
                }
            })
            .unwrap();
        }

        // done
        res
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#[cfg(test)]
mod tests {
    use super::Triangulation;
    use crate::mesh::Samples;
    use crate::mesh::{Camera3D, Canvas, Colour, Layout, Stroke};

    fn bounds_2d(xx: &[f64], yy: &[f64]) -> (f64, f64, f64, f64) {
        let mut xmin = f64::MAX;
        let mut xmax = f64::MIN;
        let mut ymin = f64::MAX;
        let mut ymax = f64::MIN;
        for i in 0..xx.len() {
            xmin = xmin.min(xx[i]);
            xmax = xmax.max(xx[i]);
            ymin = ymin.min(yy[i]);
            ymax = ymax.max(yy[i]);
        }
        let dx = (xmax - xmin).max(1.0);
        let dy = (ymax - ymin).max(1.0);
        (xmin - 0.1 * dx, xmax + 0.1 * dx, ymin - 0.1 * dy, ymax + 0.1 * dy)
    }

    fn draw_triangles_2d(filename: &str, xx: &[f64], yy: &[f64], triangles: &[Vec<usize>]) {
        let mut canvas = Canvas::new(600.0, 600.0);
        let layout = Layout::new((600.0, 600.0), bounds_2d(xx, yy), false);
        let stroke = Stroke {
            width: 1.0,
            colour: Colour::new(0xfc, 0xb8, 0x27),
            dash: None,
        };
        let fill = Colour::new(0xfe, 0xfd, 0xdc);
        for tri in triangles {
            let points: Vec<[f64; 2]> = tri.iter().map(|&m| layout.map([xx[m], yy[m]])).collect();
            canvas.polygon(&points, &stroke, Some(fill));
        }
        canvas.save(std::path::Path::new(filename)).unwrap();
    }

    fn draw_triangles_3d(filename: &str, xx: &[f64], yy: &[f64], zz: &[f64], triangles: &[Vec<usize>]) {
        let points: Vec<[f64; 3]> = (0..xx.len()).map(|i| [xx[i], yy[i], zz[i]]).collect();
        let mut camera = Camera3D::new(Camera3D::ISO_YAW_DEG, Camera3D::ISO_PITCH_DEG);
        camera.fit_to_canvas(&points, 600.0, 600.0, 36.0, false, 0.1);
        let mut canvas = Canvas::new(600.0, 600.0);
        let stroke = Stroke {
            width: 1.0,
            colour: Colour::new(0xfc, 0xb8, 0x27),
            dash: None,
        };
        let fill = Colour::new(0xfe, 0xfd, 0xdc);
        for tri in triangles {
            let points: Vec<[f64; 2]> = tri.iter().map(|&m| camera.map([xx[m], yy[m], zz[m]])).collect();
            canvas.polygon(&points, &stroke, Some(fill));
        }
        canvas.save(std::path::Path::new(filename)).unwrap();
    }

    const SAVE_FIGURE: bool = false;

    #[test]
    fn triangulate_surface_works_1() {
        let mesh = Samples::one_qua4();
        let surface: Vec<_> = mesh.cells.iter().collect();
        let res = Triangulation::from_surface(&mesh, &surface);
        if SAVE_FIGURE {
            draw_triangles_2d(
                "/tmp/gemlab/triangulate_surface_works_1.svg",
                &res.xx,
                &res.yy,
                &res.triangles,
            );
        }
        assert_eq!(res.xx.len(), 4);
        assert_eq!(res.yy.len(), 4);
        assert_eq!(res.zz.len(), 0);
        assert_eq!(res.triangles.len(), 2);
    }

    #[test]
    fn triangulate_surface_works_2() {
        let mesh = Samples::qua8_tri6_lin2();
        let surface: Vec<_> = mesh.cells.iter().collect();
        let res = Triangulation::from_surface(&mesh, &surface);
        if SAVE_FIGURE {
            draw_triangles_2d(
                "/tmp/gemlab/triangulate_surface_works_2.svg",
                &res.xx,
                &res.yy,
                &res.triangles,
            );
        }
        let npoint = mesh.points.len() + 1; // extra point at the center of Qua8
        assert_eq!(res.xx.len(), npoint);
        assert_eq!(res.yy.len(), npoint);
        assert_eq!(res.zz.len(), 0);
        assert_eq!(res.triangles.len(), 8 + 4); // 8 from Qua8 and 4 from Tri6
    }

    #[test]
    fn triangulate_surface_works_3() {
        let mesh = Samples::qua8_tri6_lin2_three_dimensional();
        let surface: Vec<_> = mesh.cells.iter().collect();
        let res = Triangulation::from_surface(&mesh, &surface);
        if SAVE_FIGURE {
            draw_triangles_3d(
                "/tmp/gemlab/triangulate_surface_works_3.svg",
                &res.xx,
                &res.yy,
                &res.zz,
                &res.triangles,
            );
        }
        let npoint = mesh.points.len() + 1; // extra point at the center of Qua8
        assert_eq!(res.xx.len(), npoint);
        assert_eq!(res.yy.len(), npoint);
        assert_eq!(res.zz.len(), npoint);
        assert_eq!(res.triangles.len(), 8 + 4); // 8 from Qua8 and 4 from Tri6
    }

    #[test]
    fn triangulate_surface_works_4() {
        let mesh = Samples::block_2d_four_qua12();
        let surface: Vec<_> = mesh.cells.iter().collect();
        let res = Triangulation::from_surface(&mesh, &surface);
        if SAVE_FIGURE {
            draw_triangles_2d(
                "/tmp/gemlab/triangulate_surface_works_4.svg",
                &res.xx,
                &res.yy,
                &res.triangles,
            );
        }
        let ncell = 4;
        let ntriangle = ncell * 18; // 4 Qua12, each triangulated into 2*9 triangles
        let npoint = mesh.points.len() + 4 * ncell; // 4 extra points per Qua12
        assert_eq!(res.xx.len(), npoint);
        assert_eq!(res.yy.len(), npoint);
        assert_eq!(res.zz.len(), 0);
        assert_eq!(res.triangles.len(), ntriangle);
    }
}
