# Geometry, meshes, and numerical integration for finite element analyses <!-- omit from toc -->

[![Arch](https://github.com/cpmech/gemlab/actions/workflows/arch.yml/badge.svg)](https://github.com/cpmech/gemlab/actions/workflows/arch.yml)
[![Ubuntu](https://github.com/cpmech/gemlab/actions/workflows/ubuntu.yml/badge.svg)](https://github.com/cpmech/gemlab/actions/workflows/ubuntu.yml)

[![documentation](https://img.shields.io/badge/gemlab-documentation-blue)](https://docs.rs/gemlab)

## Contents <!-- omit from toc -->

- [Introduction](#introduction)
  - [Documentation](#documentation)
- [Installation](#installation)
  - [Arch Linux](#arch-linux)
  - [Debian/Ubuntu Linux](#debianubuntu-linux)
- [Examples](#examples)
  - [MSH file format](#msh-file-format)
  - [Unstructured mesh generation](#unstructured-mesh-generation)
  - [Numerical integration](#numerical-integration)
  - [Drawing](#drawing)
- [Comparing figures](#comparing-figures)
  - [Usage](#usage)
- [Roadmap](#roadmap)
- [References](#references)
- [Appendix A - Shapes and local numbering of nodes](#appendix-a---shapes-and-local-numbering-of-nodes)
  - [Lines (Lin)](#lines-lin)
  - [Triangles (Tri)](#triangles-tri)
  - [Quadrilaterals (Qua)](#quadrilaterals-qua)
  - [Tetrahedra (Tet)](#tetrahedra-tet)
  - [Hexahedra (Hex)](#hexahedra-hex)
- [Appendix B - Geometry versus space dimensions](#appendix-b---geometry-versus-space-dimensions)



## Introduction

This crate contains structures and functions for geometry computations, mesh generation and manipulation (including computing intersections between non-compatible curves and continuum meshes for embedded reinforcements), and numerical integration for finite element analyses (FEM/FEA).

### Documentation

[![documentation](https://img.shields.io/badge/gemlab-documentation-blue)](https://docs.rs/gemlab)


## Installation

This crate builds with no external numerical library: `russell_lab` 6.1 and `meshcraft` 0.2 ship 100% pure-Rust BLAS/LAPACK and meshing kernels, so a plain `cargo build` works on a machine with no numerical library or C/C++ compiler at all. The tests and examples that draw figures write SVG through `figsvg`, so they need nothing beyond the Rust toolchain.

The following optional (Rust) features are available:

* `open_blas`: Use OpenBLAS for the dense kernels (needs its development headers)
* `intel_mkl`: Use Intel oneAPI MKL for the dense kernels; takes precedence over `open_blas` when both are enabled

Without either feature the build keeps the native Rust kernels. The [Russell README](https://github.com/cpmech/russell) has the installation steps for each platform.

### Arch Linux

The build needs nothing beyond the Rust toolchain.

For the OpenBLAS accelerator, install it and enable `open_blas`:

```bash
pacman -Syu blas-openblas
```

```toml
[dependencies]
gemlab = { version = "*", features = ["open_blas"] }
```

Intel MKL is installed with `zscripts/arch-install-intel-toolkit.bash` and enabled with `intel_mkl`; see the [Russell README](https://github.com/cpmech/russell) for the remaining steps.

### Debian/Ubuntu Linux

The build needs nothing beyond the Rust toolchain.

For the OpenBLAS accelerator, install it and enable `open_blas`:

```bash
sudo apt-get install -y libopenblas-dev
```

```toml
[dependencies]
gemlab = { version = "*", features = ["open_blas"] }
```

Intel MKL is installed from the Intel oneAPI toolkit and enabled with `intel_mkl`; see the [Russell README](https://github.com/cpmech/russell).



## Examples

### MSH file format

The MSH file format contains three mandatory sections and two optional sections. The MSH file is a plain text file where comments are marked with `#` and empty lines are allowed. The mandatory sections are `header`, `points`, and `cells`. We use "cells" here to refer to 2D polygons or 3D polyhedra (aka Elements in the Finite Element Method). The `header` section specifies the space dimension (2 or 3), the number of points, the number of cells, and the optional number of marked edges and faces. The optional sections specify the marked edges and faces. An example of MSH file is shown below:

```text
#
#           8-------------11
#          /.             /|
#     {-5}/ .        {-5}/ |
#        /  .   {-9}    /  |{123}
#       /   .          /   |       id = 1
# 2.0  9-------------10    |       marker = 2
#      |    .         |    |
#      |    4---------|----7*
#      |   /.         |   /|
#      |  / .         |  / |
#      | /  .         | /  |{-4}
#      |/   .         |/   |
# 1.0  5--------------6    |       id = 0
#      |    .         |{-8}|       marker = 1
#      |    0---------|----3  0.0
#      |   /          |   /
#      |  /           |  /
#      | /            | /
#      |/             |/
# 0.0  1*-------------2*  1.0
#     0.0            1.0
#
# header
# ndim npoint ncell nmarked_edge nmarked_face
     3     12     2            4            2

# points
# id marker x y z
   0  0 0.0 0.0 0.0
   1 -1 1.0 0.0 0.0
   2 -1 1.0 1.0 0.0
   3  0 0.0 1.0 0.0
   4  0 0.0 0.0 1.0
   5  0 1.0 0.0 1.0
   6  0 1.0 1.0 1.0
   7 -1 0.0 1.0 1.0
   8  0 0.0 0.0 2.0
   9  0 1.0 0.0 2.0
  10  0 1.0 1.0 2.0
  11  0 0.0 1.0 2.0

# cells
# id marker kind points
   0  1  hex8  0 1 2 3 4 5  6  7
   1  2  hex8  4 5 6 7 8 9 10 11

# marked edges
# marker p1 p2
123 7 11
-5 11 10
-4 7 3
-5 8 9

# marked faces
# marker p1 p2 p3 {p4}
-8 3 2 7 6
-9 8 10 9 11
```

### Unstructured mesh generation

Pure-Rust 2D and 3D unstructured mesh generation (`Tri*`, `Qua*`, `Tet*`, `Hex*`) is provided by `Mesher` (backed by `meshcraft`):

```rust
use gemlab::mesh::Mesher;
use gemlab::shapes::GeoKind;
use gemlab::StrError;

fn main() -> Result<(), StrError> {
    let mut mesher = Mesher::planar();
    let p0 = mesher.add_point(-1, 0.0, 0.0);
    let p1 = mesher.add_point(-2, 2.0, 0.0);
    let p2 = mesher.add_point(-3, 2.0, 1.0);
    let p3 = mesher.add_point(-4, 0.0, 1.0);
    mesher
        .add_segment(-10, p0, p1)
        .add_segment(-20, p1, p2)
        .add_segment(-30, p2, p3)
        .add_segment(-40, p3, p0)
        .add_region(1, 1.0, 0.5, Some(0.25));

    let mesh = mesher.generate(GeoKind::Tri6)?;
    mesh.check_all()?;
    let report = mesh.quality_report()?;
    assert!(report.passed_gate);
    assert!(mesh.cells.iter().all(|c| c.kind == GeoKind::Tri6));
    Ok(())
}
```

### Numerical integration

```rust
use gemlab::integ::Gauss;
use gemlab::mesh::{At, Features, Mesh};
use gemlab::shapes::Scratchpad;
use gemlab::StrError;
use std::collections::HashSet;

fn main() -> Result<(), StrError> {
    // Input the raw mesh data using a text file
    //
    // 1.0  5------,6.------7
    //      | [3],'   `.[4] |
    //      |  ,'       `.  |
    //      |,'           `.|
    // 0.5  3      [2]      4
    //      |`.           .'|
    //      |  `.       .'  |
    //      | [0]`.   .'[1] |
    // 0.0  0------`1'------2
    //     0.0     0.5     1.0
    let path = "./data/meshes/four_tri3_one_qua4.msh";
    let mesh = Mesh::read(path)?;

    // Extract features such boundary edges and faces.
    // Search entities along the boundary of the mesh given coordinates.
    // The `At` enum provides an easy way to define the type of the
    // constraint such as line, plane, circle, etc.
    let feat = Features::new(&mesh, false);
    assert_eq!(feat.search_point_ids(At::Y(0.5), |_| true)?, &[3, 4]);
    assert_eq!(feat.search_edge_keys(At::X(1.0), |_| true)?, &[(2, 4), (4, 7)]);

    // Perform numerical integration to compute
    // the area of cell # 2
    let ndim = 2;
    let cell_2 = &mesh.cells[2];
    let mut pad = Scratchpad::new(ndim, cell_2.kind)?;
    mesh.set_pad(&mut pad, &cell_2.points);
    let gauss = Gauss::new(cell_2.kind);
    let mut area = 0.0;
    for p in 0..gauss.npoint() {
        let iota = gauss.coords(p);
        let weight = gauss.weight(p);
        let det_jac = pad.calc_jacobian(iota)?;
        area += weight * det_jac;
    }
    assert_eq!(area, 0.5);
    Ok(())
}
```

### Drawing

Meshes are drawn to SVG with [`figsvg`](https://docs.rs/figsvg): `Draw::new()`
collects the options and `all(&mesh, path)` writes the file. A 2D mesh is mapped
through a `Layout`, which places model coordinates on the page, and a 3D mesh
through the orthographic `Camera3D`. `Style2D::{Book, Diagnostic}` and
`Style3D::{Book, Shaded}` select the look, `set_annotation` and
`set_annotation_3d` add custom content in model coordinates, `set_cutaway`
slices a 3D model with a half-space, and `zoom_2d` and `zoom_circle_2d` magnify
a rectangular or circular window in a clipped inset. `zoom_circle_2d` clips the
same layers at the circle inscribed in its square inset and marks the model
window with a colored indicator circle.

```rust
use gemlab::mesh::{Draw, Samples, Style2D};
use gemlab::StrError;

fn main() -> Result<(), StrError> {
    let mesh = Samples::two_qua4();
    let path = std::env::temp_dir().join("gemlab_readme_2d.svg");

    let mut draw = Draw::new();
    draw.set_style_2d(Style2D::Diagnostic)
        .show_cell_ids(true)
        .all(&mesh, &path)?;
    Ok(())
}
```

```rust
use gemlab::mesh::{Camera3D, Color, Draw, Samples, Stroke, Style3D};
use gemlab::StrError;

fn main() -> Result<(), StrError> {
    let mesh = Samples::two_hex8();
    let path = std::env::temp_dir().join("gemlab_readme_3d.svg");

    let mut draw = Draw::new();
    draw.set_style_3d(Style3D::Shaded)
        .set_camera(Camera3D::ISO_PITCH_DEG, Camera3D::ISO_YAW_DEG)
        .set_cutaway(Some([0.0, 0.0, 1.0, 1.5]))
        .set_annotation_3d(|canvas, camera| {
            let at = camera.map([1.0, 1.0, 1.0]);
            canvas.circle(at, 4.0, &Stroke::hairline(), Some(Color::new(0xff, 0x00, 0x00).fill()));
        })
        .all(&mesh, &path)?;
    Ok(())
}
```



## Comparing figures

The tests that draw meshes (e.g., in `src/mesh/draw.rs`) save their SVG output to
`/tmp/gemlab`, while the committed reference figures live in `data/figures`. The
script `zscripts/compare-figures.py` compares the generated figures against the
references and reports which ones are **identical**, **different**, or **missing**.

It offers two comparison modes:

1. **Text mode** (default) — normalizes both SVGs before comparing: it removes the
   `<!DOCTYPE>`, XML comments, and the `<metadata>` block (which holds a timestamp
   and the name of the producer), and rounds floating-point numbers (`--decimals`).
   This catches real content differences while ignoring formatting noise.
2. **Raster mode** (`--raster`) — rasterizes both SVGs to PNG at the same pixel
   width (using `rsvg-convert`, `inkscape`, or ImageMagick, whichever is
   installed) and compares pixels. It reports the mean absolute error, the
   percentage of differing pixels, and the maximum delta; this is tolerant to
   renderer and anti-aliasing differences.

Both modes are selected with `--pattern` and can emit a machine-readable summary
with `--json`. In raster mode, `--diff-image DIR` additionally writes a red
diff heat-map and a side-by-side PNG for every differing figure. The exit status
is `0` only when every compared figure is identical (or within tolerance) and none
is missing, which makes the tool suitable for CI.

### Usage

```bash
# text compare of the figures produced by the draw.rs tests
./zscripts/compare-figures.py --pattern 'test_draw_*.svg'

# show a unified diff for the figures that differ
./zscripts/compare-figures.py --pattern 'test_draw_*.svg' --diff

# pixel compare (tolerant to renderer differences), writing diff images
./zscripts/compare-figures.py --pattern 'test_draw_*.svg' --raster \
    --pixel-tol 24 --max-diff-pct 1.0 --diff-image /tmp/gemlab/diffs

# refresh the committed reference figures from the current output
# (review the differences first!)
./zscripts/compare-figures.py --pattern 'test_draw_*.svg' --update
```

Run `./zscripts/compare-figures.py --help` for the full list of options.
Raster mode requires `numpy` and `Pillow` in addition to a SVG rasteriser.



## Roadmap

- [x] Implement read/write mesh functions
- [x] Add tests for the numerical integrations
- [x] Implement triangle and tetrahedron generators
- [x] Implement drawing functions



## References

Curve–mesh intersection and non-compatible embedding of 1D curves (such as reinforcing bars) into 2D and 3D finite element meshes follow:

1. Durand, R., Farias, M. M., and Pedroso, D. M. (2015) Computing intersections between non-compatible curves and finite elements, *Computational Mechanics*, 56(3):463–475. [https://doi.org/10.1007/s00466-015-1181-y](https://doi.org/10.1007/s00466-015-1181-y)
2. Durand, R., Farias, M. M., Pedroso, D. M., and Meschke, G. (2021) Reinforcing bars modeling using a rod–solid interface element without the need for mesh compatibility, *Finite Elements in Analysis and Design*, 197:103634. [https://doi.org/10.1016/j.finel.2021.103634](https://doi.org/10.1016/j.finel.2021.103634)



## Appendix A - Shapes and local numbering of nodes

### Lines (Lin)

![lin_cells](https://raw.githubusercontent.com/cpmech/gemlab/main/data/figures/test_draw_cells_and_points_work_1_lin.svg)

### Triangles (Tri)

![tri_cells](https://raw.githubusercontent.com/cpmech/gemlab/main/data/figures/test_draw_cells_and_points_work_2_tri.svg)

### Quadrilaterals (Qua)

![qua_cells](https://raw.githubusercontent.com/cpmech/gemlab/main/data/figures/test_draw_cells_and_points_work_3_qua.svg)

### Tetrahedra (Tet)

![tet_cells](https://raw.githubusercontent.com/cpmech/gemlab/main/data/figures/test_draw_cells_and_points_work_4_tet.svg)

### Hexahedra (Hex)

![hex_cells](https://raw.githubusercontent.com/cpmech/gemlab/main/data/figures/test_draw_cells_and_points_work_5_hex.svg)



## Appendix B - Geometry versus space dimensions

The following table shows what combinations of geometry-number-of-dimensions (`geo_ndim`) and
space-number-of-dimensions (`space_ndim`) are possible. There are three cases:

1. Case `CABLE` -- `geo_ndim = 1` and `space_ndim = 2 or 3`; e.g., line in 2D or 3D (cables and rods)
2. Case `SHELL` -- `geo_ndim = 2` and `space_ndim = 3`; e.g. Tri or Qua in 3D (shells and surfaces)
3. Case `SOLID` -- `geo_ndim = space_ndim`; e.g., Tri and Qua in 2D or Tet and Hex in 3D

| `geo_ndim` | `space_ndim = 2` | `space_ndim = 3` |
| :--------: | :--------------: | :--------------: |
|     1      |     `CABLE`      |     `CABLE`      |
|     2      |     `SOLID`      |     `SHELL`      |
|     3      |    impossible    |     `SOLID`      |
