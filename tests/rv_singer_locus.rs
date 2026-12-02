mod common;

use common::{diagnostic, example, interpret, stdout};

const GENERATORS: &str =
    "let h0 = singerGen[1,0,0]; let h1 = singerGen[1,1,0]; let h2 = singerGen[1,3,0];";

#[test]
fn the_affine_locus_distinguishes_the_triple_and_fourth_obstructions() {
    assert_eq!(
        stdout(example("rv-singer-locus")),
        concat!(
            "singerHigherLocus = target Ext(2,4) rank 1, canonical [0], indeterminacy dimension 0, zero attainable no\n",
            "singerHigherChoice = detector [0], pairing = 1\n",
            "singerHigherLocus = target Ext(2,8) rank 1, canonical [0], indeterminacy dimension 1, zero attainable yes\n",
            "singerHigherChoice = correction [([(1, 0, 0), (1, 1, 0), (2, 3, 0)], 0)], verified = yes\n",
            "singerHigherLocus = target Ext(2,5) rank 1, canonical [], indeterminacy dimension 1, zero attainable yes\n",
            "singerHigherChoice = correction [([(1, 0, 0), (1, 0, 0), (1, 0, 0), (2, 0, 0)], 0)], verified = yes\n",
        )
    );
}

#[test]
fn an_empty_operand_has_only_the_zero_class_in_its_locus() {
    assert_eq!(
        stdout(interpret(&format!("{GENERATORS} singerHigherLocus(h0,zero[Singer(1,2)],h0);"))),
        "singerHigherLocus = target Ext(2,5) rank 1, canonical [], indeterminacy dimension 0, zero attainable yes\n"
    );
}

#[test]
fn validates_arity_and_the_candidate_and_propagates_proper_failures() {
    for (query, message) in [
        ("singerHigherLocus();", "requires between 3 and 8 inputs"),
        (
            "singerHigherLocus(h0,h0);",
            "requires between 3 and 8 inputs",
        ),
        (
            "singerHigherLocus(h0,h0,h0,h0,h0,h0,h0,h0,h0);",
            "accepts at most 8 inputs",
        ),
        (
            "singerHigherLocus(singerGen[0,0,0],h0,h0);",
            "requires positive input ranks",
        ),
        (
            "show singerHigherContains(h0,h0,h1,h0);",
            "requires an Ext class",
        ),
        (
            "singerHigherChoice(zero[Ext(2,5)],h0,h1,h0);",
            "requires a candidate in Ext(2,4)",
        ),
        (
            "singerHigherLocus(h0,h1,h0,zero[Singer(1,0)]);",
            "proper arity 3 class in Ext(2,4)",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{GENERATORS} {query}")));
        assert!(error.contains(message), "{query}\n{error}");
    }
}
