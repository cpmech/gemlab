//! Post-meshing geometric quality diagnostics, smoothing, and tetrahedral improvement
//! powered by `meshcraft::gemlab`.
//!
//! Respects the crate-boundary import firewall (`D4`): imports ONLY
//! `meshcraft::gemlab::*`. Works on any [`Mesh`] produced by [`super::Mesher`],
//! [`super::Structured`], [`super::Blocks2d`], [`super::Blocks3d`], or loaded from disk.

use super::Mesh;
use super::convert_meshcraft::map_meshcraft_err;
use super::mesher::{MesherEffort, SmoothPreset};
use crate::StrError;
use meshcraft::gemlab as mc_gemlab;
use serde::{Deserialize, Serialize};

/// Geometric quality and validity diagnostics for a 2D or 3D [`Mesh`].
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MeshQualityReport {
    /// Total number of points (nodes) in the mesh.
    pub node_count: usize,
    /// Total number of cells (elements) in the mesh.
    pub cell_count: usize,
    /// Minimum Durand et al. (2019) quality measure across all cells.
    pub min_durand_q: f64,
    /// Arithmetic mean Durand et al. (2019) quality measure across all cells.
    pub mean_durand_q: f64,
    /// Minimum corner angle (2D) or dihedral angle (3D) in degrees.
    pub min_angle_deg: f64,
    /// Maximum corner angle (2D) or dihedral angle (3D) in degrees.
    pub max_angle_deg: f64,
    /// Number of inverted or degenerate cells (`0` on valid meshes).
    pub inverted_cells: usize,
    /// True if the mesh passes all structural, orientation, and Jacobian checks.
    pub passed_gate: bool,
}

impl From<mc_gemlab::MeshReport> for MeshQualityReport {
    fn from(r: mc_gemlab::MeshReport) -> Self {
        Self {
            node_count: r.node_count,
            cell_count: r.cell_count,
            min_durand_q: r.min_durand_q,
            mean_durand_q: r.mean_durand_q,
            min_angle_deg: r.min_angle_deg,
            max_angle_deg: r.max_angle_deg,
            inverted_cells: r.inverted_cells,
            passed_gate: r.passed_gate,
        }
    }
}

impl Mesh {
    /// Computes geometric quality diagnostics (Durand et al. quality measure, corner/dihedral
    /// angles, inverted cell count, and overall validity gate) using `meshcraft::gemlab`.
    ///
    /// Supported shapes: `Tri3`, `Tri6`, `Qua4`, `Qua8`, `Tet4`, `Tet10`, `Hex8`, `Hex20`.
    /// Works on meshes from [`super::Mesher`], [`super::Structured`], [`super::Blocks2d`],
    /// [`super::Blocks3d`], or `.msh` files.
    pub fn quality_report(&self) -> Result<MeshQualityReport, StrError> {
        let mc = self.to_meshcraft()?;
        let rep = mc_gemlab::quality_report(&mc);
        Ok(MeshQualityReport::from(rep))
    }

    /// Returns a smoothed copy of this mesh using fixed-topology, boundary-preserving
    /// smoothing (`meshcraft::gemlab`).
    ///
    /// Supports linear meshes (`Tri3`, `Qua4`, `Tet4`, `Hex8`).
    pub fn smooth(&self, preset: SmoothPreset) -> Result<Mesh, StrError> {
        let mut out = self.clone();
        out.smooth_mesh(preset, 1)?;
        Ok(out)
    }

    /// Applies fixed-topology, boundary-preserving smoothing in place for `passes` rounds
    /// while holding boundary and marked vertices fixed.
    ///
    /// Supports linear meshes (`Tri3`, `Qua4`, `Tet4`, `Hex8`). Passing `passes == 0`
    /// validates the mesh representation and returns without modifying coordinates.
    pub fn smooth_mesh(&mut self, preset: SmoothPreset, passes: usize) -> Result<(), StrError> {
        self.smooth_mesh_with_backend(preset, passes, None)
    }

    /// Applies fixed-topology, boundary-preserving smoothing in place with an optional
    /// catalog `backend_id` override.
    pub fn smooth_mesh_with_backend(
        &mut self,
        preset: SmoothPreset,
        passes: usize,
        backend_id: Option<&str>,
    ) -> Result<(), StrError> {
        let mut mc = self.to_meshcraft()?;
        if passes == 0 {
            return Ok(());
        }
        let mc_preset = preset.to_mc();
        for _ in 0..passes {
            mc = mc_gemlab::smooth_mesh(&mc, mc_preset, backend_id).map_err(|e| map_meshcraft_err(&e))?;
        }
        *self = Mesh::from_meshcraft(mc, self.ndim)?;
        Ok(())
    }

    /// Returns an improved copy of a 3D linear tetrahedral (`Tet4`) mesh using
    /// boundary-preserving topological sliver removal (`meshcraft::gemlab`).
    pub fn improve_tets(&self, effort: MesherEffort) -> Result<Mesh, StrError> {
        if self.ndim != 3 {
            return Err("improve_tets requires a 3D mesh");
        }
        let mut out = self.clone();
        out.improve_tetrahedra(effort)?;
        Ok(out)
    }

    /// Runs 3D boundary-preserving tetrahedral topological sliver removal in place
    /// on a linear tetrahedral (`Tet4`) mesh.
    pub fn improve_tetrahedra(&mut self, effort: MesherEffort) -> Result<(), StrError> {
        self.improve_tetrahedra_with_backend(effort, None)
    }

    /// Runs 3D boundary-preserving tetrahedral topological sliver removal in place
    /// with an optional catalog `backend_id` override.
    pub fn improve_tetrahedra_with_backend(
        &mut self,
        effort: MesherEffort,
        backend_id: Option<&str>,
    ) -> Result<(), StrError> {
        if self.ndim != 3 {
            return Err("improve_tetrahedra requires a 3D mesh");
        }
        let mc = self.to_meshcraft()?;
        let improved = mc_gemlab::improve_tets(&mc, effort.to_mc(), backend_id).map_err(|e| map_meshcraft_err(&e))?;
        *self = Mesh::from_meshcraft(improved, 3)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::{Block, Mesher, Structured};
    use crate::shapes::GeoKind;

    #[test]
    fn quality_report_works_on_structured_blocks_msh_and_quadratic_meshes() {
        // Structured 2D Qua4 mesh
        let q4 = Structured::quarter_ring_2d(1.0, 2.0, &[1.0; 3], 4, GeoKind::Qua4, false).unwrap();
        let rep = q4.quality_report().unwrap();
        assert_eq!(rep.node_count, q4.points.len());
        assert_eq!(rep.cell_count, q4.cells.len());
        assert!(rep.passed_gate);
        assert_eq!(rep.inverted_cells, 0);
        assert!(rep.min_durand_q > 0.5);
        assert!(rep.mean_durand_q > 0.5);
        assert!(rep.min_angle_deg > 45.0 && rep.max_angle_deg < 135.0);

        // Quadratic curved 2D Qua8 mesh
        let q8 = Structured::quarter_ring_2d(1.0, 2.0, &[1.0; 3], 4, GeoKind::Qua8, false).unwrap();
        let rep8 = q8.quality_report().unwrap();
        assert!(rep8.passed_gate);
        assert_eq!(rep8.inverted_cells, 0);
        assert!(rep8.min_durand_q > 0.5);

        // Structured 3D Hex8 and Hex20 meshes
        let h8 = Structured::quarter_ring_3d(1.0, 2.0, 1.0, &[1.0; 2], 3, 2, GeoKind::Hex8, false).unwrap();
        let reph8 = h8.quality_report().unwrap();
        assert!(reph8.passed_gate);
        assert_eq!(reph8.inverted_cells, 0);
        assert!(reph8.min_durand_q > 0.5);

        let h20 = Structured::quarter_ring_3d(1.0, 2.0, 1.0, &[1.0; 2], 3, 2, GeoKind::Hex20, false).unwrap();
        let reph20 = h20.quality_report().unwrap();
        assert!(reph20.passed_gate);
        assert!(reph20.min_durand_q > 0.5);

        // Block-generated mesh
        let mut block = Block::new(&[[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]]).unwrap();
        block.set_ndiv(&[3, 2]).unwrap();
        let bm = block.subdivide(GeoKind::Qua4).unwrap();
        let rep_b = bm.quality_report().unwrap();
        assert!(rep_b.passed_gate);
        assert_eq!(rep_b.cell_count, 6);

        // Disk-loaded .msh mesh
        let disk = Mesh::read("./data/meshes/four_tri3_one_qua4.msh").unwrap();
        let rep_d = disk.quality_report().unwrap();
        assert!(rep_d.passed_gate);
        assert_eq!(rep_d.cell_count, 5);

        // Serialization round-trip
        let json = serde_json::to_string(&rep_b).unwrap();
        let back: MeshQualityReport = serde_json::from_str(&json).unwrap();
        assert_eq!(back.node_count, rep_b.node_count);
        assert_eq!(back.cell_count, rep_b.cell_count);
        assert_eq!(back.inverted_cells, rep_b.inverted_cells);
        assert_eq!(back.passed_gate, rep_b.passed_gate);
        assert!((back.min_durand_q - rep_b.min_durand_q).abs() < 1e-15);
        assert!((back.mean_durand_q - rep_b.mean_durand_q).abs() < 1e-15);
        assert!((back.min_angle_deg - rep_b.min_angle_deg).abs() < 1e-15);
        assert!((back.max_angle_deg - rep_b.max_angle_deg).abs() < 1e-15);
    }

    #[test]
    fn quality_report_flags_inverted_cell() {
        let mut m = Structured::quarter_ring_2d(1.0, 2.0, &[1.0], 1, GeoKind::Qua4, false).unwrap();
        // Flip the single quad cell to invert its Jacobian
        m.cells[0].points.swap(1, 3);
        let rep = m.quality_report().unwrap();
        assert!(!rep.passed_gate);
        assert_eq!(rep.inverted_cells, 1);
    }

    #[test]
    fn smooth_mesh_in_place_improves_perturbed_structured_grid_and_validates_errors() {
        let mut m = Structured::quarter_ring_2d(1.0, 2.0, &[1.0; 4], 4, GeoKind::Qua4, false).unwrap();
        // Perturb an interior node while keeping boundary nodes fixed
        let mut interior_id = None;
        for p in &m.points {
            let r = (p.coords[0].powi(2) + p.coords[1].powi(2)).sqrt();
            if r > 1.15 && r < 1.85 && p.coords[0] > 0.15 && p.coords[1] > 0.15 {
                interior_id = Some(p.id);
                break;
            }
        }
        let pid = interior_id.unwrap();
        m.points[pid].coords[0] += 0.12;
        m.points[pid].coords[1] -= 0.08;

        let before = m.quality_report().unwrap();
        assert!(before.passed_gate);

        // Zero passes leaves mesh unchanged
        let snap = m.clone();
        m.smooth_mesh(SmoothPreset::Standard, 0).unwrap();
        assert_eq!(m.points[pid].coords, snap.points[pid].coords);

        // Multi-pass smoothing improves minimum Durand quality without inverting
        m.smooth_mesh(SmoothPreset::Standard, 2).unwrap();
        m.check_all().unwrap();
        let after = m.quality_report().unwrap();
        assert!(after.passed_gate);
        assert!(after.min_durand_q >= before.min_durand_q);

        // Functional copy API still works
        let copy = m.smooth(SmoothPreset::Fast).unwrap();
        copy.check_all().unwrap();

        // Unknown backend_id returns mapped error
        assert_eq!(
            m.smooth_mesh_with_backend(SmoothPreset::Standard, 1, Some("nonexistent_smoother"))
                .err(),
            Some("meshcraft: unknown backend_id")
        );

        // Quadratic mesh smoothing is rejected explicitly
        let mut q8 = Structured::quarter_ring_2d(1.0, 2.0, &[1.0; 2], 2, GeoKind::Qua8, false).unwrap();
        assert_eq!(
            q8.smooth_mesh(SmoothPreset::Standard, 1).err(),
            Some("meshcraft: topology is not supported by requested strategy")
        );
    }

    #[test]
    fn improve_tetrahedra_in_place_and_copy_work_and_validate_errors() {
        let mut tet = Mesher::quarter_ring_3d(1.0, 2.0, 1.0, 2, 3, 2, GeoKind::Tet4, Some(0.25), false).unwrap();
        let before = tet.quality_report().unwrap();
        assert!(before.passed_gate);

        let copy = tet.improve_tets(MesherEffort::Fast).unwrap();
        copy.check_all().unwrap();

        tet.improve_tetrahedra(MesherEffort::Fast).unwrap();
        tet.check_all().unwrap();
        let after = tet.quality_report().unwrap();
        assert!(after.passed_gate);
        assert!(after.min_durand_q >= before.min_durand_q - 1e-12);

        // Unknown backend_id error path
        assert_eq!(
            tet.improve_tetrahedra_with_backend(MesherEffort::Fast, Some("bad_improver"))
                .err(),
            Some("meshcraft: unknown backend_id")
        );

        // 2D mesh rejected by improve_tetrahedra and improve_tets
        let mut tri = Mesher::quarter_ring_2d(1.0, 2.0, 2, 3, GeoKind::Tri3, Some(0.25), false).unwrap();
        assert_eq!(
            tri.improve_tetrahedra(MesherEffort::Fast).err(),
            Some("improve_tetrahedra requires a 3D mesh")
        );
        assert_eq!(
            tri.improve_tets(MesherEffort::Fast).err(),
            Some("improve_tets requires a 3D mesh")
        );

        // Non-Tet4 3D mesh rejected explicitly
        let mut h8 = Structured::quarter_ring_3d(1.0, 2.0, 1.0, &[1.0; 2], 2, 2, GeoKind::Hex8, false).unwrap();
        assert_eq!(
            h8.improve_tetrahedra(MesherEffort::Fast).err(),
            Some("meshcraft: topology is not supported by requested strategy")
        );
    }
}
