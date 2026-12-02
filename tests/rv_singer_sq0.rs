mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn singer_sq0_reports_strict_and_up_to_boundary_equalities() {
    let output = stdout(example("rv-singer-sq0"));
    assert!(output.contains("target rank 1, support [0], low words 1, Frobenius words 1, canonical words 1, difference words 2"), "{output}");
    assert!(output.contains("target rank 0, support [], low words 1, Frobenius words 1, canonical words 0, difference words 1"), "{output}");
    assert!(output.contains("target rank 1, support [0], low words 1, Frobenius words 1, canonical words 1, difference words 0, null words 0"), "{output}");
    assert!(output
        .lines()
        .any(|line| line.starts_with("Cobar(2, 6){cword{")));
    assert!(output
        .lines()
        .any(|line| line.starts_with("Cobar(3, 8){cword{")));
    assert_eq!(
        output
            .matches("Kameko pairing verified, Frobenius equality verified, coboundary verified")
            .count(),
        3
    );
}

#[test]
fn singer_sq0_pairs_with_every_high_degree_basis_row() {
    let output = stdout(interpret("rvSingerSq0Data[[0,1,2],14,0];"));
    assert!(
        output.contains("target degree 31, target rank 2, support [0]"),
        "{output}"
    );
}

#[test]
fn singer_sq0_rejects_invalid_source_data_and_bounds_the_computation() {
    let overflow = format!("show rvSingerSq0Image[[0],{},0];", usize::MAX / 2);
    for (program, message) in [
        ("rvSingerSq0Data[[],0,0];", "requires at least one variable"),
        (
            "show rvSingerSq0Image[[1,0],0,0];",
            "indices must be strictly increasing",
        ),
        (
            "show rvSingerSq0Null[[0,1],1,0];",
            "basis index 0 is outside 0..0",
        ),
        (
            "show rvSingerSq0Image[[1],0,1];",
            "basis index 1 is outside 0..1",
        ),
        (&overflow, "cobar internal degree is out of range"),
        (
            "rvSingerSq0Data[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15],0,0];",
            "rank polynomial type exceeds the enumeration limit",
        ),
    ] {
        let error = diagnostic(interpret(program));
        assert!(error.contains(message), "{program}\n{error}");
    }
}
