mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn actual_transferred_obstructions_maps_and_chain_comparisons() {
    let output = stdout(example("elementary-abelian-deformation-transfer"));
    for line in [
        "order 2, twist 0, source raw nonzero, reduced raw nonzero, correction nonzero, raw obstructions differ, Ext² obstruction nonzero",
        "into Z/6, value 2, coordinate order 3, verified = yes",
        "order 2, twist 0, source raw zero, reduced raw nonzero, correction nonzero, raw obstructions differ, Ext² obstruction zero, verified = yes",
        "eabTwDims[CubicSource, 1, 0] = free rank 3, torsion [30, 30]",
        "eabTwDims[CubicTarget, 1, 0] = free rank 3, torsion [30, 30]",
        "eabTwDims[Again, 1, 0] = free rank 0, torsion [30]",
        "EAbTwDef(Small, 0, 4){",
        "a3={(0, 1): [(30, [])]}",
        "EAbTwHom(SignedR, SignedR, 1, 1){(0, 1): [(-1, [1, 1, 1])]}",
        "order 2, twist 0, source raw nonzero, reduced raw nonzero, correction zero, raw obstructions agree, Ext² obstruction nonzero",
    ] {
        assert!(output.contains(line), "missing {line:?} in {output}");
    }
}

#[test]
fn invalid_extensions_bad_arities_and_wrong_nominal_endpoints_are_rejected() {
    let setup = r#"
        eabTwisted K[]{(2,0),(1,0),(0,0)}{};
        eabTwisted Other[]{(2,0),(1,0),(0,0)}{};
        eabTwMorse R(K){};
        let a = eabZTerm[[],0,1]{};
        let z = zero[EAbTwHom(K,K,1,0)];
        let good = eabTwDef[K,0]{z};
        let blocked = eabTwDef[K,0]{add(eabTwHomEntry[K,K,1,0,1,2](a),eabTwHomEntry[K,K,1,0,0,1](a))};
    "#;
    for (command, wanted) in [
        (
            "show eabTwDefTransferNext[R](blocked,z);",
            "does not solve the Maurer–Cartan obstruction",
        ),
        (
            "show eabTwDefTransfer[R](eabTwDef[Other,0]{});",
            "requires a jet of the contraction's source object",
        ),
        (
            "eabTwDefTransferCompare[R](eabTwDef[R,0]{});",
            "requires a jet of the contraction's source object",
        ),
        ("show eabTwDefTransferI[R,2](good);", "outside 0..=1"),
        ("show eabTwDefTransfer[R](z);", "an EAbTwDef jet"),
        (
            "show eabTwDefTransferNext[R](good,eabTwHomId[K]);",
            "EAbTwHom(K, K, 1, 0)",
        ),
        ("show eabTwDefTransfer[R](good,z);", "expected ')'"),
        ("show eabTwDefTransferNext[R](good);", "expected ','"),
    ] {
        let error = diagnostic(interpret(&format!("{setup}\n{command}")));
        assert!(error.contains(wanted), "{command}\n{error}");
    }
}

#[test]
fn finite_empty_target_and_full_expression_depth_are_supported() {
    let setup = r#"
        eabTwisted K[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,1]{})};
        eabTwMorse Empty(K){(0,1)};
        let empty = eabTwDef[K,0]{};
        assert eabTwDefTransfer[Empty](empty) == eabTwDef[Empty,0]{};
        assert eabTwDefTransferI[Empty,0](empty) == zero[EAbTwHom(Empty,K,0,0)];
    "#;
    let input = format!(
        "{}empty{}",
        "eabTwDefTruncate[0](".repeat(63),
        ")".repeat(63)
    );
    let output = stdout(interpret(&format!(
        "{setup} show eabTwDefTransfer[Empty]({input});"
    )));
    assert!(output.contains("EAbTwDef(Empty, 0, 0){}"));
    let error = diagnostic(interpret(&format!(
        "{setup} show eabTwDefTruncate[0](eabTwDefTransfer[Empty]({input}));"
    )));
    assert!(error.contains("syntax nesting exceeds 64 levels"));
}
