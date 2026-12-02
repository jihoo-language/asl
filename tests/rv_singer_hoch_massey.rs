mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn hochschild_massey_certifies_corrections_and_the_exclusion_of_zero() {
    let output = stdout(example("rv-singer-hoch-massey"));
    let lines: Vec<_> = output.lines().collect();
    assert_eq!(lines.len(), 4);
    assert_ne!(lines[0], lines[1]);
    assert!(lines[0].starts_with("SingerHH(4, 8, 1, 4){"));
    assert!(lines[1].starts_with("SingerHH(4, 8, 1, 4){"));
    assert!(lines[2].contains("right correction SingerHoch(4, 8, 1, 3) ["));
    assert!(lines[2].ends_with("verified = yes"));
    assert!(lines[3].starts_with("singerHHMasseyChoice = detector ["));
    assert!(lines[3].ends_with("pairing = 1"));
}

#[test]
fn hochschild_massey_validates_types_windows_arities_and_adjacent_products() {
    let inputs = r"
        let x = singerHHGen[4,8,0,1,1];
        let y = singerHHGen[4,8,0,1,0];
        let zeroX = zero[SingerHH(4,8,0,1)];
    ";
    for (query, expected) in [
        (
            "show singerHHMassey(x,y,zeroX);",
            "first adjacent product is nonzero",
        ),
        (
            "show singerHHMassey(zeroX,x,y);",
            "second adjacent product is nonzero",
        ),
        (
            "show singerHHMassey(zero[SingerHH(4,8,0,0)],x,x);",
            "requires positive input arities",
        ),
        (
            "show singerHHMassey(zero[SingerHH(4,7,0,1)],x,x);",
            "requires a common Hochschild window",
        ),
        (
            "show singerHHMassey(singerHHRep(x),x,x);",
            "requires a Singer Hochschild class",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{inputs} {query}")));
        assert!(error.contains(expected), "{query}\n{error}");
    }
}

#[test]
fn hochschild_massey_terms_evaluate_in_a_lambda() {
    let program = r"
        let z = zero[SingerHH(2,0,0,1)];
        let evaluate = \x : SingerHH(2,0,0,1) => singerHHMassey(x,z,z);
        assert evaluate(singerHHGen[2,0,0,1,0]) == zero[SingerHH(2,0,0,2)];
    ";
    assert_eq!(stdout(interpret(program)), "");
}
