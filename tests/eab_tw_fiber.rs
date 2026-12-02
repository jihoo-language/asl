mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn ordinary_fiber_groups_and_signed_mapping_operations_share_endpoints() {
    let output = stdout(example("elementary-abelian-homotopy-fiber"));
    for fragment in [
        "eabTwDims[SixFiber, 2, 0] = free rank 0, torsion [6]",
        "defining [{0: 6}], inclusion next [{0: 1}], exact at F, K, and L = yes",
        "EAbTwH(SixFiber, 2, 0){t0=1}",
        "eabTwFiberTriangle[CharacterFiber, 1, 1]",
    ] {
        assert!(
            output.contains(fragment),
            "missing {fragment:?} in {output}"
        );
    }
    assert_eq!(output.matches("exact at F, K, and L = yes").count(), 2);
}

#[test]
fn declarations_and_gauges_validate_actual_closedness_and_nominal_endpoints() {
    const PREFIX: &str = r"
        eabTwisted U[]{(1,0)}{};
        eabTwisted V[]{(1,0)}{};
        eabTwisted Six[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,6]{})};
        let W = eabTwHomEntry[U,Six,-1,0,1,0](eabZTerm[[],0,1]{});
        eabTwFiber Old(zero[EAbTwHom(U,Six,0,0)]);
        eabTwFiber New(eabTwHomD(W));
        eabTwFiber Different(zero[EAbTwHom(V,Six,0,0)]);
    ";
    for (script, expected) in [
        ("eabTwFiber U(eabTwHomId[U]);", "already defined"),
        ("eabTwisted Old[]{}{};", "already defined"),
        (
            "eabTwFiber Bad(eabTwExtClass(eabTwHomId[U]));",
            "Lift an Ext class with eabTwExtRep",
        ),
        ("eabTwFiber Bad(W);", "degree-zero defining morphism"),
        (
            "eabTwFiber Bad(eabTwHomEntry[Six,Six,0,0,1,1](eabZTerm[[],0,1]{}));",
            "not closed",
        ),
        ("show eabTwFiberProjection[U];", "unknown homotopy fiber"),
        (
            "show eabTwFiberGauge[Old,Different](W);",
            "requires the same named source, target, and defining character",
        ),
        (
            "show eabTwFiberGauge[Old,New](eabTwHomD(W));",
            "eabTwFiberGauge",
        ),
        (
            "show eabTwFiberGauge[Old,New](zero[EAbTwHom(U,Six,-1,0)]);",
            "requires f' = f + ∂W",
        ),
        (
            "assert eabTwFiberProjection[Old] == eabTwFiberProjection[New];",
            "EAbTwHom(New, U, 0, 0)",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{PREFIX} {script}")));
        assert!(error.contains(expected), "{script}\n{error}");
    }
}

#[test]
fn empty_and_huge_shifts_are_checked_in_the_named_fiber() {
    let source = r"
        eabTwisted Empty[]{}{};
        eabTwFiber F(zero[EAbTwHom(Empty,Empty,0,0)]);
        eabTwDims[F,0,0];
        eabTwFiberTriangle[F,0,0];
        assert eabTwFiberProjection[F] == zero[EAbTwHom(F,Empty,0,0)];
    ";
    let output = stdout(interpret(source));
    assert!(output.contains("free rank 0, torsion []"), "{output}");
    assert!(output.ends_with("exact at F, K, and L = yes\n"), "{output}");
    let source = format!(
        "eabTwisted U[]{{}}{{}}; eabTwisted V[]{{({},0)}}{{}}; eabTwFiber Bad(zero[EAbTwHom(U,V,0,0)]);",
        usize::MAX
    );
    assert!(diagnostic(interpret(&source)).contains("shift of target slot 0 is out of range"));
}

#[test]
fn native_fiber_maps_work_at_the_full_syntax_depth() {
    let nested = |depth| {
        format!(
            "eabTwisted U[]{{}}{{}}; eabTwFiber F(eabTwHomId[U]); show {}eabTwFiberProjection[F]{};",
            "eabTwHomD(".repeat(depth),
            ")".repeat(depth)
        )
    };
    assert_eq!(stdout(interpret(&nested(64))), "EAbTwHom(F, U, 64, 0){}\n");
    assert!(diagnostic(interpret(&nested(65))).contains("syntax nesting exceeds 64 levels"));
}
