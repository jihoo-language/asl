mod common;

use common::{diagnostic, example, interpret, stdout};

const UNIT: &str = r"
    eabTwisted Base[]{(0,0)}{};
    let z = zero[EAbTwHom(Base,Base,1,0)];
    let jet = eabTwDef[Base,0]{z};
    eabTwDefObject X(jet);
";

#[test]
fn formal_hom_computes_integral_groups_t_action_and_actual_primitives() {
    let out = stdout(example("elementary-abelian-formal-hom"));
    for expected in [
        "eabDefDims[X, K, 0, 0] = free rank 0, torsion []",
        "eabDefDims[X, K, 1, 0] = free rank 0, torsion [1296]",
        "eabDefDims[K, K, 0, 0] = free rank 0, torsion [1296]",
        "eabDefDims[K, K, 1, 0] = free rank 0, torsion [1296]",
        "eabDefWitness[X, K, 1, 0, 0] = order 1296",
        "eabDefDims[X1, K1, 1, 0] = free rank 0, torsion [2, 18]",
        "eabDefDims[X, Free, 0, 0] = free rank 1, torsion []",
        "eabDefDims[X, Free, 1, 0] = free rank 1, torsion [2, 2, 2]",
    ] {
        assert!(out.contains(expected), "missing {expected}\n{out}");
    }
    assert!(out
        .lines()
        .any(|line| line.ends_with("D(primitive) = order * cycle verified")));
    assert!(out
        .lines()
        .any(|line| line.starts_with("EAbDefHom(X, K, 0, 0){")
            && line.contains("216")
            && line.contains("-36")));
}

#[test]
fn formal_hom_finite_mixed_smith_classes_work_in_functions_and_product_types() {
    let mut source = format!(
        r"{UNIT}
        let two = eabZTerm[[],0,2]{{}};
        let six = eabZTerm[[],0,6]{{}};
        eabTwisted BaseK[]{{(1,0),(0,0)}}{{(0,1,six)}};
        let c = eabTwHomEntry[BaseK,BaseK,1,0,0,1](two);
        eabTwDefObject K(eabTwDef[BaseK,0]{{c}});
        let a = eabDefGen[X,K,1,0,0];
        let b = eabDefGen[X,K,1,0,1];
        let zeroClass = zero[EAbDefExt(X,K,1,0)];
        let shift = \g : EAbDefExt(X,K,1,0) => add(g,a);
        let pair = \g : EAbDefExt(X,K,1,0) => (g,S.lo);
        let project = \w : EAbDefExt(X,K,1,0) * S => fst(w);
        betti One -> EAbDefExt(X,K,1,0);
        "
    );
    for a in ["zeroClass", "a"] {
        let mut value = a.to_owned();
        for _ in 0..18 {
            source.push_str(&format!(
                "assert project(({value},S.hi)) == {value};\nassert project(pair({value})) == {value};\nassert shift({value}) == add({value},a);\n"
            ));
            value = format!("add({value},b)");
        }
    }
    assert!(stdout(interpret(&source)).ends_with(" = [36]\n"));
}

#[test]
fn long_jets_do_not_require_toeplitz_materialization() {
    let coefficients = vec!["z"; 64].join(",");
    let source = format!(
        r"{UNIT}
        let large = eabTwDef[Base,0]{{{coefficients}}};
        eabTwDefObject Long(large);
        eabDefDims[Long,Long,0,0];
        let top = eabDefSeries[Long,Long,0,0]{{(64,eabTwHomId[Base])}};
        assert eabDefCoeff[64](top) == eabTwHomId[Base];
        assert eabDefMulT(top) == zero[EAbDefHom(Long,Long,0,0)];
        "
    );
    assert_eq!(
        stdout(interpret(&source)),
        "eabDefDims[Long, Long, 0, 0] = free rank 65, torsion []\n"
    );
    let error = diagnostic(interpret(&format!(
        "{source} eabTwDefModel TooLarge(large);"
    )));
    assert!(error.contains("65 summands"), "{error}");
}

#[test]
fn validates_names_series_degrees_and_formal_addresses() {
    let source = format!("{UNIT} eabTwDefObject Y(jet); eabTwDefObject X0(eabTwDef[Base,0]{{}});");
    for (command, expected) in [
        ("eabTwDefObject W(One.pt);", "requires an EAbTwDef jet"),
        ("eabTwDefObject X(jet);", "already defined"),
        (
            "eabDefDims[Absent,X,0,0];",
            "unknown deformation object 'Absent'",
        ),
        ("eabDefDims[X,X0,0,0];", "same truncation order"),
        (
            "show eabDefCompose(eabDefId[X],eabDefId[Y]);",
            "same named middle deformation object",
        ),
        (
            "show eabDefCoeff[2](eabDefId[X]);",
            "formal coefficient 2 is outside",
        ),
        (
            "show eabDefSeries[X,X,0,0]{(0,eabTwHomId[Base]),(0,eabTwHomId[Base])};",
            "repeated formal exponent",
        ),
        (
            "show eabDefSeries[X,X,1,0]{(0,eabTwHomId[Base])};",
            "eabDefSeries coefficient",
        ),
        (
            "show eabDefD(zero[EAbDefHom(X,X,170141183460469231731687303715884105727,0)]);",
            "degree is out of range",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{source} {command}")));
        assert!(error.contains(expected), "{command}\n{error}");
    }
    let other = r"
        eabTwisted Signed[3]{(0,0)}{};
        eabTwDefObject T(eabTwDef[Signed,0]{zero[EAbTwHom(Signed,Signed,1,0)]});
        eabTwDefObject Sg(eabTwDef[Signed,1]{zero[EAbTwHom(Signed,Signed,1,1)]});
    ";
    for (command, expected) in [
        ("eabDefDims[X,T,0,0];", "identical variable labels"),
        ("eabDefDims[T,Sg,0,0];", "same formal character"),
        (
            "show eabDefSeries[Sg,Sg,0,0]{(1,eabTwHomId[Signed])};",
            "eabDefSeries coefficient",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{source} {other} {command}")));
        assert!(error.contains(expected), "{command}\n{error}");
    }
}

#[test]
fn formal_hom_preserves_the_language_depth_limit() {
    let nested = |depth| {
        let mut value = "id".to_owned();
        for _ in 0..depth {
            value = format!("eabDefCompose(id,{value})");
        }
        format!("{UNIT} let id = eabDefId[X]; assert {value} == id;")
    };
    assert!(stdout(interpret(&nested(64))).is_empty());
    assert!(diagnostic(interpret(&nested(65))).contains("syntax nesting exceeds 64 levels"));
}

#[test]
fn formal_projection_and_primitive_keep_the_signed_endpoint_until_exact_division() {
    let source = format!(
        r"{UNIT}
        eabTwisted K[]{{(1,0),(0,0)}}{{(0,1,eabZTerm[[],0,-2]{{}})}};
        eabTwDefObject Y(eabTwDef[K,0]{{zero[EAbTwHom(K,K,1,0)]}});
        let endpoint = eabDefSeries[X,Y,1,0]{{(1,eabTwHomEntry[Base,K,1,0,0,0](eabZTerm[[],0,{}]{{}}))}};
        assert eabDefClass(endpoint) == zero[EAbDefExt(X,Y,1,0)];
        let h = eabDefPrimitive(endpoint);
        assert eabTwHomGet[1,0](eabDefCoeff[1](h)) == eabZTerm[[],0,{}]{{}};
        assert eabDefCoeff[0](h) == zero[EAbTwHom(Base,K,0,0)];
        assert eabDefD(h) == endpoint;
        ",
        i128::MIN,
        -(i128::MIN / 2)
    );
    assert!(stdout(interpret(&source)).is_empty());
}
