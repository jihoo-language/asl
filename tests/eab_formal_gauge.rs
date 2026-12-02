mod common;

use common::{diagnostic, example, interpret, stdout};

const SETUP: &str = r"
    let six = eabZTerm[[],0,6]{};
    let two = eabZTerm[[],0,2]{};
    eabTwisted K[]{(1,0),(0,0)}{};
    let t6 = eabTwHomEntry[K,K,1,0,0,1](six);
    let t2 = eabTwHomEntry[K,K,1,0,0,1](two);
    let A = eabTwDef[K,0]{t6,zero[EAbTwHom(K,K,1,0)]};
    let B = eabTwDef[K,0]{t6,t6};
    let C = eabTwDef[K,0]{t6,t2};
    let w0 = zero[EAbTwHom(K,K,0,0)];
";

#[test]
fn formal_gauge_solves_joint_integer_constraints_and_keeps_the_actual_endpoints() {
    let output = stdout(example("elementary-abelian-formal-gauge"));
    assert!(output.contains("eabTwGaugeWitness = solvable"), "{output}");
    assert!(output.contains("all columns verified"), "{output}");
    assert!(
        [
            "detector modulo 6, pairing 2",
            "detector modulo 6, pairing -2"
        ]
        .iter()
        .any(|expected| output.contains(expected)),
        "{output}",
    );
    assert!(output.contains("EAbTwGauge(L, 1, 1)"), "{output}");
    assert!(output.contains("(1, 1): [(-1, [])]"), "{output}");
}

#[test]
fn formal_gauges_check_constructors_and_value_dependent_composition() {
    for (source, expected) in [
        ("show eabTwGauge(A,B,w0,w0);", "equation fails at order 2"),
        (
            "show eabTwGauge(A,B);",
            "requires 2 positive-order coefficients",
        ),
        ("show eabTwGaugeSolve(A,C);", "detector modulo 6"),
        (
            "show eabTwGaugeCompose(eabTwGaugeSolve(A,B),eabTwGaugeId(A));",
            "requires equal middle jets",
        ),
        (
            "show eabTwGaugeCoeff[3](eabTwGaugeId(A));",
            "coefficient 3 is outside 0..=2",
        ),
        ("show eabTwGaugeSource(A);", "an EAbTwGauge"),
    ] {
        let error = diagnostic(interpret(&format!("{SETUP}{source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let _ = diagnostic(interpret(&format!(
        "{SETUP}show add(eabTwGaugeId(A),eabTwGaugeId(A));"
    )));
    let finite = r"card \g : EAbTwGauge(K,0,0) => S.hi;";
    assert_eq!(
        stdout(interpret(&format!("{SETUP}{finite}"))),
        "card = 1 / 1\n"
    );
    let general = r"card \g : EAbTwGauge(K,0,2) => S.hi;";
    let error = diagnostic(interpret(&format!("{SETUP}{general}")));
    assert!(
        error.contains("cannot enumerate positive-order formal gauges"),
        "{error}"
    );
}

#[test]
fn gauge_inversion_keeps_the_full_expression_depth() {
    let source = |depth| {
        format!(
            "{SETUP}let g = eabTwGaugeId(A); assert {}g{} == g;",
            "eabTwGaugeInverse(".repeat(depth),
            ")".repeat(depth),
        )
    };
    assert_eq!(stdout(interpret(&source(64))), "");
    let error = diagnostic(interpret(&source(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
