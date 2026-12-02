mod common;

use common::{diagnostic, example, interpret, stdout};

const SETUP: &str = r"
    let one = eabZTerm[[],0,1]{};
    eabTwisted X[]{(1,0),(0,0),(1,0),(0,0)}{(0,1,one),(2,3,one)};
    eabTwMorse R(X){(2,3)};
    let A = eabTwDef[X,0]{zero[EAbTwHom(X,X,1,0)]};
    let B = eabTwDef[X,0]{eabTwHomEntry[X,X,1,0,0,1](one)};
    let I = eabTwGaugeId(A);
    let J = eabTwGaugeId(B);
    let RI = eabTwGaugeTransfer[R](I);
";

#[test]
fn formal_gauge_transport_verifies_functorial_homotopies_and_relative_detectors() {
    let output = stdout(example("elementary-abelian-gauge-transfer"));
    assert!(
        output.contains("eabTwGaugeTransferCompositionWitness = relative homotopy"),
        "{output}"
    );
    assert!(
        output.contains("eabTwGaugeTransferLiftWitness = relative homotopy"),
        "{output}"
    );
    assert!(
        output.contains("eabTwGaugeLiftTransferWitness = relative homotopy"),
        "{output}"
    );
    assert!(
        output.contains("eabTwGaugeHomotopyWitness = relative homotopy"),
        "{output}"
    );
    assert!(
        output.contains("detector modulo 6, pairing 1")
            || output.contains("detector modulo 6, pairing -1"),
        "{output}"
    );
    assert!(output.contains("all columns verified"), "{output}");
}

#[test]
fn formal_gauge_transport_checks_nominal_ownership_and_actual_jet_content() {
    for (source, expected) in [
        (
            "show eabTwGaugeTransfer[R](RI);",
            "contraction's source object",
        ),
        ("show eabTwGaugeLift[R](A,A,I);", "EAbTwGauge(R, 0, 1)"),
        (
            "show eabTwGaugeLift[R](A,B,RI);",
            "requires the reduced source and target jets",
        ),
        (
            "show eabTwGaugeTransferComposition[R,0](I,J);",
            "requires equal middle jets",
        ),
        (
            "show eabTwGaugeHomotopic(I,J);",
            "requires equal source and target jets",
        ),
        (
            "show eabTwGaugeLiftTransfer[R,2](I);",
            "coefficient 2 is outside 0..=1",
        ),
        (
            "show eabTwGaugeHomotopyCoeff[2](I,I);",
            "coefficient 2 is outside 0..=1",
        ),
        ("show eabTwGaugeTransfer[R](A);", "an EAbTwGauge"),
    ] {
        let error = diagnostic(interpret(&format!("{SETUP}{source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}

#[test]
fn formal_gauge_transport_uses_the_normal_expression_depth() {
    let source = |depth: usize| {
        format!(
            "{SETUP}assert {}eabTwGaugeTransfer[R](I){} == RI;",
            "eabTwGaugeInverse(".repeat(depth - 1),
            ")".repeat(depth - 1),
        )
    };
    assert_eq!(stdout(interpret(&source(64))), "");
    let error = diagnostic(interpret(&source(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
