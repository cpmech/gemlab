# Changelog

All notable changes to this project are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)
and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [6.1.0] - 2026-12-13

### Added

- Post-meshing geometric quality diagnostics and in-place improvement methods in
  `src/mesh/improve_meshcraft.rs`:
  - `MeshQualityReport` (re-exported in `gemlab::mesh` and `gemlab::prelude`)
  - `Mesh::quality_report(&self) -> Result<MeshQualityReport, StrError>`
  - `Mesh::smooth_mesh(&mut self, preset, passes)` and `Mesh::smooth_mesh_with_backend`
  - `Mesh::improve_tetrahedra(&mut self, effort)` and `Mesh::improve_tetrahedra_with_backend`
- Works seamlessly on any `Mesh` produced by `Mesher`, `Structured`, `Blocks2d`, `Blocks3d`, or
  loaded from `.msh` files while preserving the existing `Mesh::smooth` and `Mesh::improve_tets`
  copying APIs.

### Changed

- Updated `meshcraft` dependency to `0.2.1` (migrated internally to `algebra_linear 5.0`'s
  pure-Rust iterative sparse solver).

## [6.0.0] - 2026-12-12

### Added

- Pure-Rust unstructured 2D and 3D FEA mesh generation through `Mesher`, `Mesher2d`, and
  `Mesher3d` backed by `meshcraft` 0.2 (`meshcraft::gemlab`), supporting `Tri*`, `Qua*`, `Tet*`,
  and `Hex*` elements with zero C/C++ build dependencies and full thread safety.
- Intent-based meshing controls (`QuadStrategy`, `HexStrategy`, `SmoothPreset`, `MesherEffort`),
  plus `Mesh::smooth`, `Mesh::improve_tets`, `Mesh::from_meshcraft` (zero-copy owned cell move),
  `Mesh::from_meshcraft_ref`, and `Mesh::to_meshcraft`.
- `Mesh::convert_3d` supporting 3D order elevation (`Tet4/10 -> Tet20`, `Hex8/20 -> Hex32`) with
  `marked_edges`/`marked_faces` remapping and boundary marker propagation.
- Generalized `Mesher::quarter_ring_2d` (supporting both `Tri*` and `Qua*` with exact circular
  curving) and 9-argument `Mesher::quarter_ring_3d(..., nz, target, max_volume, renumber)`
  (supporting both `Tet*` and `Hex*`).

### Changed

- **Breaking:** upgraded Rust edition from `2021` to `2024`.
- **Breaking:** removed the C/C++ `tritet` dependency, `Unstructured`, `msh2tri`, and `msh2tet`
  binaries; use `Mesher` (`Mesher::planar`, `Mesher::solid`, `Mesher::from_pslg`,
  `Mesher::from_plc`, `Mesher::quarter_ring_2d`, `Mesher::quarter_ring_3d`) instead.

### Fixed

- `Mesh::convert_2d` now preserves and remaps `marked_edges` and propagates edge markers when
  elevating from linear `Tri3`/`Qua4` meshes.

## [5.8.0] - 2026-12-12

### Changed

- **Breaking:** upgraded the drawing backend from `figsvg` 1.1 to **`figsvg` 2.2.0** and re-exported
  `Fill` and `LineStyle` alongside `Anchor`, `Canvas`, `Color`, `Stroke`, and `Transform` from
  `gemlab::mesh`. Annotation callbacks passed to `Draw::set_annotation` and `Draw::set_annotation_3d`
  now use `figsvg` 2.x's `Option<Fill>` (`color.fill()` / `color.fill_alpha(alpha)`) and
  `Stroke::{none, with_style, with_opacity}` builders.
- `Draw::zoom_indicator` now forwards its `alpha` parameter to `Stroke::with_opacity(alpha)` instead
  of ignoring transparency, and `GridSearch::draw` / `GridSearch::draw_3d` restore translucent
  item-marker fills (`fill_alpha`).
- `Draw::zoom_circle_2d` frames the zoom window rim-to-rim with zero inner margin
  (`Layout::in_rect_exact`), paints an opaque `#ffffff` background disc beneath the clipped inset,
  and strokes the inset border with the zoom indicator's configured color, opacity, and linewidth.

## [5.7.0] - 2026-12-10

### Changed

- Updated dependencies (`figsvg` 1.1.0, `russell_lab` / `russell_stat` / `russell_tensor` 5.8).

## [5.6.0] - 2026-12-03

### Added

- The curve-mesh intersection algorithm of Durand, Farias, and Pedroso (2015): `intersect_curve`
  finds where a non-compatible curve crosses the continuum cells of a mesh, and `embed_curves`
  appends the crossing pieces as Lin2 to Lin5 cells. A rod or cable can now be modeled without
  matching the solid mesh.
- `Curve` with Segment, Polyline (open and closed), Lagrange, piecewise cubic `BezierPoints` and
  `BezierControl`, and generic parametric `Function` kinds, all split at their kinks before the
  intersection, plus `IntersectCurveOptions` to control the boundary, bisection, and merge
  tolerances, the step `epsilon`, the optional march `lambda`, and the bisection relaxation.
- `GeoKind::boundary_function` and `GeoKind::is_multilinear`, the dimensionless signed distance of a
  point to a reference cell, and `GridCells::boundary_value`, which locates a point in any continuum
  cell, including higher-order cells with curved edges and faces through a halo.

## [5.6.1] - 2026-12-04

### Fixed

- `intersect_curve` now looks cells up with `opts.tol_boundary`, through the new
  `GridCells::search_excluding_with_tol`, instead of the grid's default 1e-10. A curve that starts
  within `tol_boundary` of an element edge is no longer rejected when the caller passes an
  unmodified `GridCells`.
- The relaxed bisection clamps the trial parameter to the known-interior bracket. A curve that
  starts on an outer boundary and crosses a cell thinner than `epsilon` no longer steps to `t < 0`
  and loses the intersection.
- `Curve::Polyline::validate` rejects coinciding consecutive points and a closed polyline that ends
  at its first point, and `embed_curves` rejects a closed curve that fits in a single cell and a
  segment whose end points merge. Neither can emit a degenerate line cell with two coinciding nodes
  anymore.
- `GeoKind::boundary_function` returns `NaN` for a non-finite reference coordinate, and `GridCells`
  rejects a non-finite point coordinate before the bounding-box test. A `NaN` point is no longer
  misreported as interior or binned as cell zero.
- `embed_curves` builds its grid on the mesh it mutates instead of a full clone, and a homogeneous
  mesh with `large_pct = 1.0` gets a valid container side length. The first removes an O(n) copy per
  call; the second keeps every cell reachable in the grid.

## [5.5.1] - 2026-12-01

### Added

- `Draw::zoom_circle_2d` draws a circular zoom inset for 2D meshes. The window is
  a model square given by its center and radius in model units; the inset is
  placed like `zoom_2d`, with a normalized bottom-left corner and a side that is
  a fraction of the canvas width. The inset repeats the same layers (cells, ids,
  dots) through an isotropic layout, clips them at the circle inscribed in the
  square, and frames them with a hairline circle, while the window is marked on
  the main drawing by the same colored indicator used by `zoom_2d`. Under
  unequal axes the indicator circle is sized with the horizontal scale only, so
  it is approximate; the inset content itself stays isotropic.

## [5.5.0] - 2026-12-01

### Changed

- **Breaking:** the 2D renderer behind `Draw::all` was rewritten on `figsvg`.
  A 2D mesh is now painted onto an SVG canvas instead of a `plotpy`
  (Matplotlib) figure, so drawing needs no Python process and produces the same
  bytes on every run. `Style2D::{Book, Diagnostic}` selects the look — `Book`
  keeps black ink on white cells, `Diagnostic` paints the cells and adds a
  labeled frame — and `set_style_2d` picks it.
- **Breaking:** the 3D renderer of `Draw::all` was rewritten on the same
  `figsvg` canvas. A new orthographic `Camera3D` replaces the `plotpy` camera,
  and `Style3D::{Book, Shaded}` selects white faces or a Lambertian palette;
  `set_style_3d` and `set_camera` configure them. The renderer extracts and
  deduplicates the boundary faces, tests feature edges at 30 degrees, sorts the
  faces far-to-near (painter's algorithm), and draws curved edges from their
  isoparametric control nodes.
- **Breaking:** `Draw::extra` and `Draw::zoom_extra`, which took `plotpy`
  callbacks, were replaced by `set_annotation(|canvas, layout| ...)` for 2D and
  `set_annotation_3d(|canvas, camera| ...)` for 3D. Both are plain `figsvg`
  callbacks called after the mesh and before the file is saved, so a downstream
  crate can add to a figure without depending on the renderer directly.
- **Breaking:** `Block::draw`, `GridCells::draw`, `GridSearch::draw`, and
  `Scratchpad::draw_shape` now take a `&mut Canvas` and a `&Layout` instead of a
  `&mut Plot`, so they draw onto the caller's canvas instead of into a plot that
  only they owned. `Block::draw` drops its `set_range` flag because the layout
  owns the range; `GridCells::draw` returns `()` and draws nothing for a 3D
  grid; `GridSearch::draw` returns a `Result`. `Scratchpad::draw_shape_simple`
  keeps its one-path signature and fits a `Layout` or an isometric `Camera3D`
  itself.
- `GraphDir::draw` keeps its signature and now writes an SVG document on the
  same canvas, so the graph figures need no Python/Matplotlib either.
- The 2D edge set is deduplicated and keeps each edge's own node order while
  using a sorted key only for the lookup. An interior node of a `Lin3`, `Lin4`,
  or `Lin5` edge therefore no longer moves to the front of the curve, which used
  to bend a quadratic or cubic the wrong way.
- The 2D edge markers and boundary normal vectors now reach the SVG that `all`
  writes: a leader and a rotated marker per marked edge, and a hairline shaft
  with a fixed-size arrowhead per boundary edge.
- `show_boundary_edges_3d` keeps its default (`true`) and now strokes only the
  open edges: an edge shared by two cells is interior to the union even when
  both of its faces lie on the exterior skin, so a ring at a shared plane is no
  longer stroked.
- `zoom_2d` now reaches the 2D output: the zoom window is drawn as a colored
  indicator and the same layers (cells, ids, dots) are repeated in a clipped
  inset. `zoom_indicator` keeps its `(color, alpha, linewidth)` signature, but
  `figsvg` has no alpha channel, so only the RGB channels and the width are used.
- `drawmsh` always writes the file, selects `Style2D::Diagnostic` for a 2D mesh
  so the frame and the cell colors are kept, and renders a 3D mesh through the
  new camera.
- The `SAVE_FIGURE` developer figures — triangle ids, Gauss points in 2D and 3D,
  generator markers, triangulated surfaces, scratchpad mappings, and
  extrapolation surfaces — moved from `plotpy` to the `figsvg` canvas.
- `plotpy` is no longer a direct dependency of `gemlab`; `figsvg` 1.0.0 replaces
  it as the drawing backend. `plotpy` remains a transitive dependency through
  `tritet` 3.4, so this is not a `plotpy`-free dependency tree, but nothing in
  `gemlab`'s drawing path uses it.
- **Breaking:** `figsvg` 1.0.0 spells its color type `Color` and its builders
  `with_color`, so the re-exported type is now `gemlab::mesh::Color`. The older
  British spellings are gone, with no aliases left behind.

### Removed

- `Draw::extra` and `Draw::zoom_extra` (use `set_annotation`, `set_annotation_3d`,
  and `zoom_2d`).
- All thirteen `get_canvas_*` accessors (`edges`, `points`, `point_ids`,
  `cell_ids`, `cells`, `lin_cells`, `edge_markers`, `edge_markers_lines`,
  `face_markers`, `face_markers_lines`, `normals_2d`, `normals_3d`,
  `boundary_faces`), which exposed the internal `plotpy` layers. Layer content
  is now configured with the `show_*` options and extended with
  `set_annotation`/`set_annotation_3d`.
- `Draw::set_view_flag` and the interactive `view` option: `Draw::all` always
  saves the file.
- The `plotpy`-only layer methods `cells`, `cell_ids`, `point_ids`,
  `point_dots`, `edge_markers`, `face_markers`, `normal_vectors`,
  `boundary_faces`, and `boundary_edges_3d`; the `show_*` options replace them.
- The `plotpy` dependency from `Cargo.toml` and the Matplotlib instructions from
  the README and the installation notes.
- `drawmsh --view`.

### Added

- `Draw::set_style_2d`, `Draw::set_style_3d`, `Draw::set_cutaway`,
  `Draw::set_annotation`, and `Draw::set_annotation_3d`.
- The public `Layout`, which maps model coordinates to page pixels (`map`,
  `scale`, `bounds`, `canvas_size`, `ticks`, and the constructors `new`,
  `from_mesh`, `in_rect`), and the public `Camera3D` (`new`, `fit_to_canvas`,
  `map`, `project`, `depth`, `centroid_depth`, and the
  `ISO_YAW_DEG`/`ISO_PITCH_DEG` constants).
- Public `Style2D`, `Style3D`, `Layout`, and `Camera3D` in `gemlab::mesh` and in
  the prelude, plus the `figsvg` re-exports `Anchor`, `Canvas`, `Color`,
  `Stroke`, and `Transform`.
- `Draw::set_cutaway(Option<[f64; 4]>)`, a half-space `n · x <= d`. The removed
  half-space is clipped with Sutherland–Hodgman and capped, and its point dots,
  point ids, cell ids, and markers are hidden, so a section reads as a section
  rather than as a mesh with dangling labels.
- 3D drawing for the figure helpers: `Block::draw_3d`, `GridCells::draw_3d`,
  `GridSearch::draw_3d`, and `Scratchpad::draw_shape_3d`, all taking a fitted
  `&Camera3D`.
- `Block::node_points_3d`, which returns the block's node coordinates so an
  external caller can fit a `Camera3D` with `Camera3D::fit_to_canvas` before
  calling `Block::draw_3d`. A 2D block returns an empty vector.
- Tests for the new surface: an external-crate test of the 2D and 3D public API,
  a golden render of `Samples::two_qua4`, `drawmsh` CLI tests on a 2D and a 3D
  mesh, and coverage of the cutaway, the clipped sections, and the error paths.
