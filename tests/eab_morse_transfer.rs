mod common;

use common::{diagnostic, example, interpret, stdout};

const SETUP: &str = r"
    eabTwisted A[]{(0,0)}{};
    eabTwisted B[]{(0,0)}{};
    eabTwMorse R(A){};
    eabTwMorse S(B){};
    let f = eabTwHomId[A];
";

#[test]
fn the_higher_morse_operators_compute_genuine_signed_matrix_identities() {
    let out = stdout(example("elementary-abelian-morse-transfer"));
    assert!(out.contains("EAbTwHom(R, R, -1, 0)"), "{out}");
    assert_eq!(out.matches("EAbTwHom(R, R, 0, 0)").count(), 2, "{out}");
    assert!(out.contains("EAbTwHom(L, L, 0, 1)"), "{out}");
}

#[test]
fn transfer_rejects_bad_arity_bad_objects_and_cohomology_operands() {
    for (source, expected) in [
        ("show eabTwMorseTransfer[R]();", "between 1 and 16"),
        (
            "show eabTwMorseTransfer[R](f);",
            "one reduction at each endpoint",
        ),
        (
            "show eabTwMorseTransfer[R,S](f);",
            "declared original objects",
        ),
        (
            "show eabTwMorseTransfer[R,T](f);",
            "unknown Morse reduction",
        ),
        (
            "show eabTwMorseCoherence[R,R](eabTwExtClass(f));",
            "an EAbTwHom cochain",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{SETUP}{source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let args = vec!["f"; 17].join(",");
    let error = diagnostic(interpret(&format!(
        "{SETUP}show eabTwMorseTransfer[R,R]({args});"
    )));
    assert!(error.contains("at most 16 matrix operands"), "{error}");
}

#[test]
fn iterated_unary_morse_transfer_preserves_the_language_depth_limit() {
    let program = |depth| {
        let mut source = String::from("eabTwisted X[]{(0,0)}{};");
        let mut previous = String::from("X");
        let mut input = String::from("eabTwHomId[X]");
        for i in 0..depth {
            let current = format!("R{i}");
            source.push_str(&format!("eabTwMorse {current}({previous}){{}};"));
            input = format!("eabTwMorseTransfer[{current},{current}]({input})");
            previous = current;
        }
        source.push_str(&format!("assert {input} == eabTwHomId[{previous}];"));
        source
    };
    assert_eq!(stdout(interpret(&program(64))), "");
    let error = diagnostic(interpret(&program(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
