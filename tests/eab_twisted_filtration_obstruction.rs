mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn integral_quotients_distinguish_real_obstructions_from_antecedent_changes() {
    let output = stdout(example("elementary-abelian-filtration-obstruction"));
    for expected in [
        "eabTwObstruction[Integral, 0] = levels 1 -> 0, degree 0, twist 0",
        "connecting chain [(0, [([], 2)])]",
        "quotient free rank 0, torsion [6]",
        "residue order 3",
        "verified detector {0: 1} into Z/6, value 2",
        "connecting chain [(0, [([], 6)])]",
        "closed lift [(1, [([], -1)]), (2, [([], 3)])]",
        "level 0 image 3Z, index 3, successive index 3",
        "eabTwDims[Weighted, 1, 0] = free rank 0, torsion [2]",
        "top class has no lift at the previous threshold",
        "eabTwObstruction[Cubic, 0] = levels 1 -> 0, degree 0, twist 7",
        "connecting chain [(0, [([0, 0, 1], -1), ([0, 1, 0], -1), ([1, 0, 0], -1)])]",
        "verified detector {0: 1} into Z/2, value 1",
        "eabTwObstruction[LocalF, 0] = levels 1 -> 0, degree 1, twist 1",
        "connecting chain [(0, [([2], -1)])]",
    ] {
        assert!(
            output.contains(expected),
            "missing {expected:?} in {output}"
        );
    }
}

#[test]
fn obstruction_lifts_check_the_previous_slice_the_native_top_grade_and_actual_residue() {
    let setup = r#"
        eabTwisted Weighted[]{(1,0),(0,0),(0,0)}{(0,1,eabZTerm[[],0,6]{}),(0,2,eabZTerm[[],0,2]{})};
        eabTwFiltration F(Weighted){0,1,2};
        let h = eabZClass(eabZTerm[[],0,1]{});
    "#;
    for (input, expected) in [
        ("show eabTwObstructionLift[F,0](h);", "into Z/6, value 2"),
        (
            "show eabTwObstructionLift[F,2](h);",
            "preceding higher threshold",
        ),
        ("eabTwObstruction[F,3](h);", "exceeds the top level"),
        ("eabTwObstruction[F,0](S.lo);", "an EAbH top class"),
        ("show eabTwObstructionLift[F,0](S.hi);", "an EAbH top class"),
        (
            "show eabTwObstructionLift[F,0](eabZClass(eabZTerm[[0],0,1]{0}));",
            "variable labels",
        ),
    ] {
        let actual = diagnostic(interpret(&format!("{setup}{input}")));
        assert!(actual.contains(expected), "{input}\n{actual}");
    }
    let missing = diagnostic(interpret(
        r#"
        eabTwisted Stalled[]{(2,0),(1,0),(0,0)}{(1,2,eabZTerm[[],0,2]{})};
        eabTwFiltration G(Stalled){0,2,5};
        show eabTwObstructionLift[G,0](eabZClass(eabZTerm[[],0,1]{}));
        "#,
    ));
    assert!(
        missing.contains("no lift at previous threshold 2"),
        "{missing}"
    );
}
