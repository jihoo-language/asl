mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn mixed_obstructions_and_ordinary_models_use_both_matrix_orders() {
    let output = stdout(example("elementary-abelian-monomial-jets"));
    for expected in [
        "characters [0, 0], rank 5, monomials [[0, 0], [0, 1], [1, 0], [0, 2], [2, 0]]",
        "eabTwMonomialProduct[Axes] = [2, 0]",
        "eabTwMonomialProduct[Axes] = 0",
        "eabTwDims[RealAxes, 2, 0] = free rank 0, torsion [2, 2, 6, 6, 6]",
        "eabTwDims[RealFull, 2, 0] = free rank 0, torsion [6, 36, 36]",
        "border [1, 1], twist 0, obstruction [(3, [([], 2)])]",
        "coordinate order 3",
        "border [1, 2], twist 0, obstruction [(3, [([], -1)])]",
        "coordinate order 6",
        "border [2, 1], twist 0, obstruction []",
        "EAbTwMultiDef(L, Signed)",
        "betti(EAbTwMultiDef(K, Point)) = [1]",
    ] {
        assert!(
            output.contains(expected),
            "missing {expected:?} in {output}"
        );
    }
}

#[test]
fn bad_borders_and_incompatible_substitutions_have_specific_diagnostics() {
    let setup = r#"
        eabTwisted K[]{(2,0),(1,0),(1,0),(0,0)}{(0,2,eabZTerm[[],0,6]{})};
        let s = eabTwHomEntry[K,K,1,0,1,3](eabZTerm[[],0,1]{});
        let t = eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,2]{});
        eabTwMonomialBase A{0,0}{{2,0},{0,2}};
        eabTwMonomialBase B{0,0}{{2,0},{1,1},{0,2}};
        eabTwMonomialBase Larger{0,0}{{2,1},{0,2}};
        eabTwMonomialBase Mixed{1,0}{{1,0},{0,1}};
        let j = eabTwMultiDef[K,A]{({1,0},s),({0,1},t)};
        eabTwisted L[5]{(0,0)}{};
        let mixed = eabTwMultiDef[L,Mixed]{};
    "#;
    let extreme = format!("eabTwMonomialBase Huge{{0}}{{{{{}}}}};", usize::MAX);
    for (source, expected) in [
        ("eabTwMonomialBase Bad{0,0}{{1,0},{1,1}};", "distinct antichain"),
        ("eabTwMonomialBase Bad{0,0}{{1,0},{1,0}};", "distinct antichain"),
        ("eabTwMonomialBase Bad{0,0}{{1}};", "expects 2 parameter coordinates"),
        ("eabTwMonomialBase Bad{0}{};", "requires 1..="),
        (&extreme, "at most 512 surviving monomials"),
        ("eabTwMonomialBase A{0}{{1}};", "already defined"),
        ("show eabTwMultiCoeff{0,0}(j);", "constant monomial"),
        ("show eabTwMultiCoeff{1,1}(j);", "does not survive"),
        ("show eabTwMultiObstruction{2,0}(j);", "already survives"),
        ("show eabTwMultiObstruction{2,1}(j);", "missing predecessor [1, 1]"),
        ("show eabTwMultiLift[Larger]{1,1}(j);", "add exactly the border monomial"),
        ("show eabTwMultiExtend[B]{1,1}(j,s);", "curvature at monomial [1, 1], entry (0, 3)"),
        ("show eabTwMultiLift[B]{1,1}(j);", "coordinate order 3"),
        ("show eabTwMultiPrimitive{1,1}(j);", "coordinate order 3"),
        ("show eabTwMultiRestrict[B](j);", "new monomial [1, 1]"),
        ("show eabTwMultiDef[K,B]{({1,0},s),({0,1},t)};", "curvature at monomial [1, 1]"),
        ("show eabTwMultiDef[K,A]{({1,0},s),({1,0},s)};", "repeated deformation coefficient"),
        ("show eabTwMultiDef[K,Mixed]{};", "parameter 0 has invalid character"),
        ("show eabTwMultiSpecialize[0,2]{1,1}(j);", "every active monomial through total degree 2"),
        ("show eabTwMultiSpecialize[1,1]{1,1}(mixed);", "parameter 1 has character 0"),
        ("show eabTwMultiSpecialize[0,1]{1}(j);", "expects 2 parameter coordinates"),
        ("show add(j,j);", "add"),
        ("eabTwMonomialBase Wide{0}{{16}}; let big = eabTwMultiDef[K,Wide]{}; eabTwMultiModel Big(big);", "above the twisted complex limit"),
    ] {
        let actual = diagnostic(interpret(&format!("{setup}\n{source}")));
        assert!(actual.contains(expected), "{source}\n{actual}");
    }
}

#[test]
fn specialization_checks_exact_wide_arithmetic_and_full_syntax_depth() {
    let mut maxima = Vec::new();
    for i in 0..=12 {
        maxima.push(format!("{{{i},{}}}", 12 - i));
    }
    let maxima = maxima.join(",");
    let extreme = i128::MAX;
    let setup = format!(
        "eabTwisted K[]{{(1,0),(0,0)}}{{}};
         let s = eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,2]{{}});
         eabTwMonomialBase B{{0,0}}{{{maxima}}};
         let wide = eabTwMultiDef[K,B]{{({{12,0}},s),({{0,12}},neg(s))}};
         let one = eabTwMultiDef[K,B]{{({{1,0}},s)}};"
    );
    let exact = format!(
        "let u = eabTwMultiSpecialize[0,12]{{{extreme},{extreme}}}(wide);
         assert eabTwDefCoeff[12](u) == zero[EAbTwHom(K,K,1,0)];"
    );
    assert_eq!(stdout(interpret(&format!("{setup}{exact}"))), "");
    let overflow = diagnostic(interpret(&format!(
        "{setup}show eabTwMultiSpecialize[0,1]{{{extreme},0}}(one);"
    )));
    assert!(
        overflow.contains("out of the signed i128 range"),
        "{overflow}"
    );
    let prefix = "eabTwMultiRestrict[B](".repeat(64);
    let suffix = ")".repeat(64);
    let valid = format!("{setup}show {prefix}one{suffix};");
    assert!(stdout(interpret(&valid)).contains("EAbTwMultiDef(K, B)"));
    let invalid = format!("{setup}show eabTwMultiRestrict[B]({prefix}one{suffix});");
    assert!(diagnostic(interpret(&invalid)).contains("syntax nesting exceeds 64 levels"));
}

#[test]
fn mixed_border_lifts_divide_the_signed_endpoint_before_narrowing() {
    let min = i128::MIN;
    let half = -(min / 2);
    let source = format!(
        r"
        eabTwisted K[]{{(2,0),(1,0),(1,0),(0,0)}}{{(0,2,eabZTerm[[],0,2]{{}})}};
        let s = eabTwHomEntry[K,K,1,0,1,3](eabZTerm[[],0,1]{{}});
        let t = eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,{min}]{{}});
        eabTwMonomialBase Axes{{0,0}}{{{{1,0}},{{0,1}}}};
        eabTwMonomialBase Square{{0,0}}{{{{1,1}}}};
        let jet = eabTwMultiDef[K,Axes]{{({{1,0}},s),({{0,1}},t)}};
        assert eabTwMultiObstruction{{1,1}}(jet) == eabTwHomEntry[K,K,2,0,0,3](eabZTerm[[],0,{min}]{{}});
        let lifted = eabTwMultiLift[Square]{{1,1}}(jet);
        let filling = eabTwHomEntry[K,K,1,0,2,3](eabZTerm[[],0,{half}]{{}});
        assert eabTwMultiCoeff{{1,1}}(lifted) == filling;
        assert lifted == eabTwMultiExtend[Square]{{1,1}}(jet,filling);
    "
    );
    assert!(stdout(interpret(&source)).is_empty());
}
