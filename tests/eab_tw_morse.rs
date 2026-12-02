mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn morse_reductions_are_named_objects_with_exact_native_contractions() {
    let output = stdout(example("elementary-abelian-morse"));
    for expected in [
        "eabTwMorseData[ScalarMorse] = matched 2, critical original slots [0, 3], longest nonzero alternating term 5, verified = yes",
        "eabTwDims[ScalarMorse, 1, 0] = free rank 0, torsion [30]",
        "EAbTwCochain(ScalarSource, 0, 0){3: [(1, [])], 4: [(15, [])], 5: [(-5, [])]}",
        "EAbTwCochain(ScalarSource, 0, 0){4: [(-3, [])], 5: [(1, [])]}",
        "eabTwMorseData[SignedMorse] = matched 2, critical original slots [0, 3], longest nonzero alternating term 5, verified = yes",
        "eabTwMorseData[Ordered] = matched 1, critical original slots [2, 1], longest nonzero alternating term 3, verified = yes",
        "eabTwMorseData[Vanished] = matched 1, critical original slots [], longest nonzero alternating term 0, verified = yes",
        "eabTwDims[Vanished, 0, 0] = free rank 0, torsion []",
    ] {
        assert!(output.lines().any(|line| line == expected), "{expected}\n{output}");
    }
    assert!(output.ends_with("card = 1 / 1\ncard = 1 / 1\n"), "{output}");
}

#[test]
fn morse_matchings_reject_bad_slots_entries_and_reversed_cycles() {
    let base = r"
        let u = eabZTerm[[],0,1]{};
        let v = eabZTerm[[],0,2]{};
        eabTwisted T[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,u),(1,3,u),(0,3,v),(1,2,v)};
    ";
    for (statement, wanted) in [
        ("eabTwMorse R(T){(0,2),(1,3)};", "0 -> 2 -> 1 -> 3 -> 0"),
        ("eabTwMorse R(T){(0,2),(0,3)};", "reuses a matched summand"),
        (
            "eabTwMorse R(T){(0,3)};",
            "requires a signed unit of intrinsic degree zero and trivial twist",
        ),
        ("eabTwMorse R(T){(0,1)};", "has a zero entry"),
        ("eabTwMorse R(T){(0,4)};", "invalid Morse pivot"),
        (
            "eabTwMorse T(T){};",
            "twisted complex 'T' is already defined",
        ),
        (
            "eabTwMorse R(Absent){};",
            "unknown twisted complex 'Absent'",
        ),
        ("show eabTwMorseH[T];", "unknown Morse reduction 'T'"),
        (
            "eabTwMorseData[Missing];",
            "unknown Morse reduction 'Missing'",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{base}{statement}")));
        assert!(error.contains(wanted), "{statement}\n{error}");
    }
    let higher_degree = r"
        eabTwisted T[5]{(0,1),(0,0)}{(0,1,eabEulerZ[[5]]{1})};
        eabTwMorse R(T){(0,1)};
    ";
    assert!(diagnostic(interpret(higher_degree))
        .contains("requires a signed unit of intrinsic degree zero"));
}

#[test]
fn morse_path_overflow_is_a_controlled_coefficient_diagnostic() {
    let source = format!(
        "let u = eabZTerm[[],0,1]{{}}; let v = eabZTerm[[],0,2]{{}}; let huge = eabZTerm[[],0,{}]{{}};
         eabTwisted T[]{{(1,0),(1,0),(1,0),(0,0),(0,0),(0,0)}}{{(0,4,huge),(1,4,u),(1,5,v),(2,3,v),(2,5,u)}};
         eabTwMorse R(T){{(1,4),(2,5)}};",
        i128::MAX
    );
    let error = diagnostic(interpret(&source));
    assert!(error.contains("signed i128 range"), "{error}");
}

#[test]
fn morse_maps_work_through_the_full_dg_expression_depth() {
    let nested = |depth: usize| {
        format!(
            "eabTwisted T[]{{(0,0)}}{{}}; eabTwMorse R(T){{}}; let i = eabTwMorseI[R]; show {}i{};",
            "eabTwHomD(".repeat(depth),
            ")".repeat(depth)
        )
    };
    let actual = stdout(interpret(&nested(64)));
    assert!(actual.starts_with("EAbTwHom(R, T, 64, 0)"), "{actual}");
    let error = diagnostic(interpret(&nested(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
