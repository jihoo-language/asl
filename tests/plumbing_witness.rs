mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn the_interpreter_reports_actual_chain_supports() {
    assert_eq!(
        stdout(example("plumbing-witness")),
        concat!(
            "plumbJoinWitness[Ell,1,2,0,1,0,0,0] = lifts = [[0]], target = [0, 1], ",
            "detector = [(1, 1)], pairing = 1\n",
            "plumbJoinWitness[Ell,4,5,0,4,0,0,0] = lifts = [[0], [3, 4], [12, 13, 15, 16], ",
            "[39, 40, 42, 43, 48, 49, 51, 52]], ",
            "target = [39, 40, 42, 43, 48, 49, 51, 52, 66, 67, 69, 70, 75, 76, 78, 79], ",
            "detector = [(1, 1), (1, 2), (1, 17), (1, 26), (2, 7), (2, 10), (2, 11), ",
            "(2, 55), (2, 56), (2, 71), (3, 25), (3, 34), (3, 37), (3, 38), (4, 79)], pairing = 1\n",
        )
    );
}

#[test]
fn invalid_witness_grades_and_covectors_are_diagnosed() {
    let declaration = "plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};";
    for (query, expected) in [
        ("[Ell,1,2,0,1,0,0,1]{0,0,0,0,1}", "differential at index 1"),
        ("[Ell,1,2,0,2,0,0,0]{0,0,0,0,1}", "leaves the u truncation"),
        ("[Ell,1,3,0,2,0,0,0]{0,0,0,0,1}", "differential at index 0"),
        ("[Ell,1,2,-1,1,0,0,0]{0,0,0,0,1}", "nonempty sublevel"),
        ("[Ell,1,2,0,1,0,0,0]{0,0,0,0,0}", "not characteristic"),
    ] {
        let error = diagnostic(interpret(&format!(
            "{declaration} plumbJoinWitness{query};"
        )));
        assert!(error.contains(expected), "{query}\n{error}");
    }
}
