mod common;

use common::{diagnostic, example, interpret, stdout};

const PREFIX: &str = r"
    let one = eabZTerm[[],0,1]{};
    let six = eabZTerm[[],0,6]{};
    eabTwisted X[]{(1,0),(0,0),(1,0),(0,0)}{(0,1,six),(2,3,one)};
    eabTwisted Y[]{(1,0),(0,0),(1,0),(0,0)}{(0,1,six),(2,3,one)};
    eabTwFiltration F(X){0,3,1,5};
    eabTwFiltration Copy(X){0,3,1,5};
    let id = eabTwHomId[X];
    let keep = add(eabTwHomEntry[X,X,0,0,0,0](one),eabTwHomEntry[X,X,0,0,1,1](one));
    let w = eabTwHomEntry[X,X,-1,0,3,2](one);
    let d = eabTwPageGen[F,4,1,1,0,0];
    let rawD = eabTwEmbed[X,1,0,2](one);
    let rawC = eabTwEmbed[X,0,0,3](one);
";

#[test]
fn maps_and_lag_certificates_use_the_actual_signed_representatives() {
    let output = stdout(example("elementary-abelian-filtered-maps"));
    for fragment in [
        "Wz [(3, [([], 1)])], D(Wz) [(2, [([], 1)])]",
        "upper column 5, lower column 0",
        "Wz [], D(Wz) [], W(Dz) [(3, [([], 1)])]",
        "lower column 5",
        "W(Dz) [(2, [([], 1)])], D(W(Dz)) [], sign -1",
        "eabTwPageDims[F, 4, 0, 1, 0] = free rank 0, torsion [6]",
        "EAbTwPage(F, 4, 0, 1, 0){t0=5}",
        "D(f(z)) [(0, [([], 6)])], f(Dz) [(0, [([], -6)])], sign -1",
        "signed identities verified = yes",
    ] {
        assert!(
            output.contains(fragment),
            "missing {fragment:?} in {output}"
        );
    }
    assert_eq!(
        output
            .matches("denominator and equality verified = yes")
            .count(),
        3
    );
}

#[test]
fn nominal_endpoints_strict_support_and_homotopy_relations_are_checked() {
    for (input, expected) in [
        ("show eabTwPageMap[F,F,-1](id,d);", "shift 0 above bound -1"),
        (
            "show eabTwPageMap[Copy,F,0](id,d);",
            "different named source filtration",
        ),
        (
            "show eabTwPageMap[F,F,0](eabTwHomId[Y],d);",
            "named underlying filtration endpoints",
        ),
        (
            "show eabTwPageMap[F,F,0](eabTwHomEntry[X,X,0,0,0,0](one),d);",
            "requires a closed raw morphism",
        ),
        (
            "eabTwPageHomotopy[F,F,0,4,1](id,keep,w,rawD);",
            "shift 4 above bound 3",
        ),
        (
            "eabTwPageHomotopy[F,F,0,5,1](keep,id,w,rawD);",
            "must equal f−g",
        ),
        (
            "eabTwPageHomotopy[F,F,0,5,1](id,keep,id,rawD);",
            "cochain of degree k−1",
        ),
        (
            "eabTwPageHomotopy[F,F,0,5,5](id,keep,w,rawC);",
            "requires a cycle to this page",
        ),
        (
            "eabTwPageHomotopy[F,F,0,5,1](id,keep,w,rawC);",
            "input lies above its column",
        ),
        (
            "eabTwPageHomotopy[F,F,0,0,1](id,keep,w,rawD);",
            "start at E1",
        ),
        (
            "eabTwPageHomotopy[F,F,0,5,1](id,keep,w,d);",
            "requires a raw twisted cochain numerator",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{PREFIX} {input}")));
        assert!(error.contains(expected), "{input}\n{error}");
    }
}

#[test]
fn extreme_columns_and_zero_map_shifts_use_checked_public_grades() {
    let overflow = format!("{PREFIX} show eabTwPageMap[F,F,{}](id,d);", i128::MAX);
    assert!(diagnostic(interpret(&overflow)).contains("shifted column is out of range"));
    let zero = format!(
        "{PREFIX} show eabTwPageMap[F,F,{}](zero[EAbTwHom(X,X,0,0)],d);",
        i128::MIN
    );
    assert_eq!(
        stdout(interpret(&zero)),
        format!("EAbTwPage(F, 4, {}, 1, 0){{}}\n", i128::MIN + 1)
    );
}

#[test]
fn recursively_checked_page_map_values_reach_the_syntax_depth_boundary() {
    let nested = |depth| {
        let mut value = "d".to_owned();
        for _ in 0..depth {
            value = format!("eabTwPageMap[F,F,0](id,{value})");
        }
        format!("{PREFIX} show {value};")
    };
    assert_eq!(
        stdout(interpret(&nested(64))),
        "EAbTwPage(F, 4, 1, 1, 0){f0=1}\n"
    );
    assert!(diagnostic(interpret(&nested(65))).contains("syntax nesting exceeds 64 levels"));
}

#[test]
fn an_actual_morse_contraction_has_the_prescribed_page_lag() {
    let source = r"
        eabTwMorse Reduced(X){(2,3)};
        eabTwFiltration ReducedF(Reduced){0,3};
        let projection = eabTwMorseP[Reduced];
        let inclusion = eabTwMorseI[Reduced];
        let projector = eabTwHomCompose(projection,inclusion);
        let lag = eabTwMorseH[Reduced];
        assert projector == keep;
        assert eabTwPageMap[F,ReducedF,0](projection,d) == zero[EAbTwPage(ReducedF,4,1,1,0)];
        let a = eabTwPageGen[F,3,3,0,0,0];
        let b = eabTwPageMap[F,ReducedF,0](projection,a);
        assert b == eabTwPageGen[ReducedF,3,3,0,0,0];
        assert eabTwPageD(b) == eabTwPageMap[F,ReducedF,0](projection,eabTwPageD(a));
        eabTwPageMapWitness[F,ReducedF,0](projection,a);
        eabTwPageHomotopy[F,F,0,5,1](id,projector,lag,rawD);
    ";
    let output = stdout(interpret(&format!("{PREFIX}{source}")));
    assert!(
        output.contains("upper column 5, lower column 0"),
        "{output}"
    );
    assert!(
        output.contains("denominator and equality verified = yes"),
        "{output}"
    );
    assert!(
        output.contains("signed identities verified = yes"),
        "{output}"
    );
}
