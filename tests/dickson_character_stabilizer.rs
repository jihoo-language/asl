mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn character_stabilizer_coordinates_reconstruct_actual_integral_classes() {
    let output = stdout(example("dickson-character-stabilizer"));
    for line in [
        "betti(ParDickson([0, 2], 3, 2)) = [4]",
        "ParDickson([0, 2], 3, 2){C0}",
        "RVPoly([0, 2], 2){x2^2 + x0*x2}",
        "eabParabolic[[0, 1, 2], 12, 1] = essential dimension 9, stabilizer generators 4, constraint rank 7, fixed dimension 2",
        "ParDickson([0, 1, 2], 1, 5){u*C1}",
        "ParDickson([0, 1, 2], 1, 5){u^5}",
        "eabParabolic[[0, 1, 2], 10, 5] = essential dimension 4, stabilizer generators 4, constraint rank 3, fixed dimension 1",
        "ParDickson([0, 1, 2], 5, 3){u^3}",
        "betti(ParDickson([7], 1, 64)) = [2]",
        "ParDickson([0, 1, 2], 5, 64){u^64}",
    ] {
        assert!(output.contains(line), "missing {line:?} in {output}");
    }
}

#[test]
fn character_stabilizer_gradings_and_twisted_differentials_are_checked() {
    let overflow = format!("show parDicksonMon[[0,2],3]{{0,{}}};", usize::MAX);
    for (input, expected) in [
        ("show parDicksonMon[[0],0]{1};", "nonzero character"),
        ("show parDicksonMon[[0],2]{1};", "character mask 2 exceeds"),
        ("show parDicksonMon[[0,2],1]{1};", "one exponent"),
        (&overflow, "degree is out of range"),
        (
            "betti ParDickson([0,2],3,64);",
            "basis exceeds the enumeration limit",
        ),
        (
            "show parDicksonExpand(rvmon[[0]]{1});",
            "a ParDickson value",
        ),
        (
            "show parDicksonDecompose[3](rvmon[[0,2]]{0,2});",
            "unmatched adapted leading exponents",
        ),
        (
            "show parDicksonIntegral[0](parDicksonMon[[0,2],3]{0,1});",
            "nonzero differential exponent",
        ),
        (
            "show parDicksonIntegral[2](parDicksonMon[[0],1]{1});",
            "twist selector must be 0 or 1",
        ),
        (
            "show parDicksonIntegral[0](parDicksonMon[[0],1]{0});",
            "requires positive degree",
        ),
        (
            "show parDicksonOfClass[1](eabZClass(eabEulerZ[[0,2]]{2}));",
            "twist 0 or the selected character",
        ),
        (
            "show parDicksonOfClass[1](eabZClass(eabZTerm[[0,2],0,1]{0,2}));",
            "not invariant under the character stabilizer",
        ),
        (
            "show parDicksonMul(parDicksonMon[[0,2],1]{1,0},parDicksonMon[[0,2],2]{1,0});",
            "identical variable labels and characters",
        ),
    ] {
        let actual = diagnostic(interpret(input));
        assert!(actual.contains(expected), "{input}\n{actual}");
    }
}

#[test]
fn character_stabilizer_expressions_respect_the_full_syntax_depth() {
    let pairs = "parDicksonDecompose[1](parDicksonExpand(".repeat(32);
    let closes = ")".repeat(64);
    let valid = format!("let x = parDicksonMon[[7],1]{{4}}; show {pairs}x{closes};");
    assert_eq!(stdout(interpret(&valid)), "ParDickson([7], 1, 4){u^4}\n");
    let invalid =
        format!("let x = parDicksonMon[[7],1]{{4}}; show parDicksonExpand({pairs}x{closes});");
    assert!(diagnostic(interpret(&invalid)).contains("syntax nesting exceeds 64 levels"));
}

#[test]
fn character_stabilizer_accepts_the_last_mask_bit() {
    let rank = usize::BITS as usize;
    let last = rank - 1;
    let labels: Vec<_> = (0..rank).collect();
    let mut u = vec![0; rank];
    u[0] = 1;
    let mut high = vec![0; rank];
    high[last] = 1;
    let chi = (1usize << last) | 1;
    let source = format!(
        "let u = parDicksonMon[{labels:?},{chi}]{{{}}}; \
         assert parDicksonExpand(u) == add(rvmon[{labels:?}]{{{}}},rvmon[{labels:?}]{{{}}}); \
         assert parDicksonDecompose[{chi}](parDicksonExpand(u)) == u;",
        exponent_list(&u),
        exponent_list(&u),
        exponent_list(&high)
    );
    assert_eq!(stdout(interpret(&source)), "");
}

fn exponent_list(exponents: &[usize]) -> String {
    exponents
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}
