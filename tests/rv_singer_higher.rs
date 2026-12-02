mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn higher_singer_obstructions_reuse_canonical_lifts() {
    assert_eq!(
        stdout(example("rv-singer-higher")),
        concat!(
            "Ext(2, 8){g0}\n",
            "Cobar(1, 9){cword{[2, 0, 1]} + cword{[0, 3]}}\n",
        )
    );
}

#[test]
fn higher_singer_distinguishes_final_and_proper_obstructions() {
    let generators =
        "let h0 = singerGen[1,0,0]; let h1 = singerGen[1,1,0]; let h2 = singerGen[1,3,0];";
    for (expression, expected) in [
        (
            "singerHigherNull(h0,h1,h2,h0)",
            "nonzero arity 4 class in Ext(2,8) on cuts [0, 1, 2, 3, 4] with support [0]",
        ),
        (
            "singerHigherCobar(h0,h1,h0,h1)",
            "nonzero proper arity 3 class in Ext(2,4) on cuts [0, 1, 2, 3] with support [0]",
        ),
        ("singerHigherClass()", "requires between 2 and 8 inputs"),
        ("singerHigherCobar(h0)", "requires between 2 and 8 inputs"),
        (
            "singerHigherClass(h0,h0,h0,h0,h0,h0,h0,h0,h0)",
            "accepts at most 8 inputs",
        ),
        (
            "singerHigherCobar(h0,zero[Singer(0,0)])",
            "requires positive input ranks",
        ),
        (
            "singerHigherClass(h0,cword{[2]})",
            "singerHigherClass requires a Singer element",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{generators} show {expression};")));
        assert!(error.contains(expected), "{expression}\n{error}");
    }
}
