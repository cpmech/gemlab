use std::path::Path;
use std::process::Command;

/// Runs the `drawmsh` binary on a 2D mesh and checks that the SVG keeps the frame
///
/// The binary draws 2D meshes with [gemlab::mesh::Style2D::Diagnostic]; the filled
/// cells and the frame come from that style, so a successful run proves that the
/// diagnostic tool still selects it.
#[test]
fn drawmsh_draws_the_frame_of_a_2d_mesh() {
    // the binary writes into a fixed output directory
    let out_dir = Path::new("/tmp/gemlab");
    std::fs::create_dir_all(out_dir).unwrap();

    // copy the mesh to a uniquely named input so that the output name is unique
    let stem = format!("gemlab_drawmsh_{}", std::process::id());
    let input = std::env::temp_dir().join(format!("{}.msh", stem));
    let source = concat!(env!("CARGO_MANIFEST_DIR"), "/data/meshes/two_quads_horizontal.msh");
    std::fs::copy(source, &input).unwrap();

    let result = Command::new(env!("CARGO_BIN_EXE_drawmsh"))
        .arg(&input)
        .output()
        .expect("failed to run drawmsh");
    assert!(
        result.status.success(),
        "drawmsh failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    let svg_path = out_dir.join(format!("{}.svg", stem));
    let svg = std::fs::read_to_string(&svg_path).unwrap();
    assert!(svg.starts_with("<svg"), "the SVG header is missing");
    assert!(svg.contains("<rect"), "the diagnostic frame is missing");
    assert!(svg.contains("fill=\"#e3f3ff\""), "the diagnostic cell fill is missing");

    let _ = std::fs::remove_file(&input);
    let _ = std::fs::remove_file(&svg_path);
}
