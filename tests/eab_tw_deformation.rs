mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn actual_deformation_obstructions_lifts_gauges_and_models() {
    let output = stdout(example("elementary-abelian-deformation-jets"));
    for line in [
        "eabTwDefNext = order 3, twist 0, obstruction [(3, [([], 2)])]",
        "into Z/6, value 2, coordinate order 3",
        "eabTwDims[Blocked, 0, 0] = free rank 1, torsion []",
        "eabTwDims[Blocked, 1, 0] = free rank 1, torsion []",
        "eabTwDims[Blocked, 2, 0] = free rank 0, torsion [72]",
        "extendable, primitive [(11, [([], 1)])]",
        "eabTwDims[Good, 0, 0] = free rank 1, torsion []",
        "eabTwDims[Good, 1, 0] = free rank 1, torsion []",
        "eabTwDims[Good, 2, 0] = free rank 0, torsion [216]",
        "eabTwDims[Auto, 2, 0] = free rank 0, torsion [216]",
        "eabTwDims[Alternate, 2, 0] = free rank 0, torsion [216]",
        "eabTwDefNext = order 7, twist 0, obstruction [(3, [([], 2)])]",
        "eabTwDefNext = order 2, twist 0, obstruction [(0, [([2], 1)])]",
        "EAbTwDef(Line, 1, 1){a1={(0, 0): [(-1, [1])]}}",
    ] {
        assert!(output.contains(line), "missing {line:?} in {output}");
    }
}

#[test]
fn invalid_deformation_operations_name_the_actual_defect() {
    let decl = r#"
        eabTwisted K[]{(2,0),(1,0),(1,0),(0,0)}{(0,2,eabZTerm[[],0,6]{})};
        let x = eabTwHomEntry[K,K,1,0,1,3](eabZTerm[[],0,1]{});
        let y = eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,6]{});
        let e = eabTwHomEntry[K,K,1,0,2,3](eabZTerm[[],0,1]{});
        let z = zero[EAbTwHom(K,K,1,0)];
        let empty = eabTwDef[K,0]{};
        let j = eabTwDef[K,0]{add(x,y)};
        let blocked = eabTwDef[K,0]{add(add(x,y),eabTwHomEntry[K,K,1,0,0,2](eabZTerm[[],0,1]{})),
            add(neg(e),eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,3]{}))};
        eabTwisted V[]{(2,0),(1,0),(0,0)}{};
        let vx = eabTwHomEntry[V,V,1,0,1,2](eabZTerm[[],0,1]{});
        let vy = eabTwHomEntry[V,V,1,0,0,1](eabZTerm[[],0,1]{});
        let vf = eabTwDef[V,0]{add(vx,vy)};
        let vo = eabTwDef[V,0]{zero[EAbTwHom(V,V,1,0)]};
    "#;
    let huge = format!(
        "let large = eabTwDef[K,0]{{{}z}}; eabTwDefModel Large(large);",
        "z,".repeat(16)
    );
    for (command, expected) in [
        (
            "show eabTwDef[K,0]{e};",
            "nonzero deformation curvature at order 1, entry (0, 3)",
        ),
        (
            "show eabTwDef[K,0]{add(x,y),z};",
            "nonzero deformation curvature at order 2, entry (0, 3)",
        ),
        (
            "show eabTwDefExtend(blocked,neg(e));",
            "nonzero deformation curvature at order 3, entry (0, 3)",
        ),
        ("show eabTwDefLift(blocked);", "coordinate order 3"),
        ("show eabTwDefPrimitive(blocked);", "coordinate order 3"),
        ("show eabTwDefLift(vf);", "into Z, value 1"),
        ("show eabTwDefGauge(vf,vo);", "into Z, value 1"),
        (
            "show eabTwDefGauge(eabTwDefLift(j),eabTwDef[K,0]{z,z});",
            "identical lower coefficients",
        ),
        ("show eabTwDefGauge(j,empty);", "EAbTwDef(K, 0, 1)"),
        ("show eabTwDefCoeff[0](j);", "outside 1..=1"),
        ("show eabTwDefCoeff[1](empty);", "outside 1..=0"),
        ("show eabTwDefTruncate[2](j);", "cannot truncate"),
        ("show eabTwDef[K,1]{};", "character mask 1 exceeds"),
        ("show eabTwDef[K,0]{eabTwHomId[K]};", "EAbTwHom(K, K, 1, 0)"),
        ("show add(j,j);", "add"),
        ("betti EAbTwDef(K,0,1);", "cannot be enumerated"),
        ("betti EAbTwDef(K,0,257);", "order at most 256"),
        ("eabTwDefModel K(j);", "already defined"),
        (&huge, "above the twisted complex limit"),
    ] {
        let error = diagnostic(interpret(&format!("{decl}\n{command}")));
        assert!(error.contains(expected), "{command}\n{error}");
    }
}

#[test]
fn coefficient_and_truncation_check_the_full_syntax_depth() {
    let setup = "eabTwisted U[]{(0,0)}{}; let j = eabTwDef[U,0]{};";
    let nested = format!("{}j{}", "eabTwDefTruncate[0](".repeat(64), ")".repeat(64));
    let output = stdout(interpret(&format!(
        "{setup} show {nested}; betti EAbTwDef(U,0,3);"
    )));
    assert!(output.contains("EAbTwDef(U, 0, 0){}"));
    assert!(output.contains("betti(EAbTwDef(U, 0, 3)) = [1]"));
    let error = diagnostic(interpret(&format!(
        "{setup} show eabTwDefTruncate[0]({nested});"
    )));
    assert!(error.contains("syntax nesting exceeds 64 levels"));
}

#[test]
fn wide_signed_curvatures_cancel_before_the_coefficient_range_check() {
    let extreme = i128::MAX;
    let source = format!(
        "eabTwisted K[]{{(2,0),(1,0),(1,0),(0,0)}}{{(0,2,eabZTerm[[],0,2]{{}})}};
         let a1 = add(eabTwHomEntry[K,K,1,0,1,3](eabZTerm[[],0,2]{{}}),
                      eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,{extreme}]{{}}));
         let a2 = eabTwHomEntry[K,K,1,0,2,3](eabZTerm[[],0,-{extreme}]{{}});
         let j = eabTwDef[K,0]{{a1,a2}};
         eabTwDefModel Realized(j);
         assert eabTwDefCoeff[2](j) == a2;"
    );
    assert_eq!(stdout(interpret(&source)), "");
}

#[test]
fn integral_endpoint_differences_and_lifts_narrow_only_their_actual_outputs() {
    let max = i128::MAX;
    let min = i128::MIN;
    let gauge = -((max / 6) + 1);
    let program = format!(
        r"
        eabTwisted Chain[]{{(1,0),(0,0)}}{{(0,1,eabZTerm[[],0,6]{{}})}};
        let left = eabTwDef[Chain,0]{{eabTwHomEntry[Chain,Chain,1,0,0,1](eabZTerm[[],0,{max}]{{}})}};
        let right = eabTwDef[Chain,0]{{eabTwHomEntry[Chain,Chain,1,0,0,1](eabZTerm[[],0,-5]{{}})}};
        let excluded = eabTwDef[Chain,0]{{eabTwHomEntry[Chain,Chain,1,0,0,1](eabZTerm[[],0,-2]{{}})}};
        assert eabTwDefDifference(left,right) == zero[EAbTwExt(Chain,Chain,1,0)];
        assert eabTwDefGauge(left,right) == eabTwHomEntry[Chain,Chain,0,0,0,0](eabZTerm[[],0,{gauge}]{{}});
        let three = eabTwHomEntry[Chain,Chain,1,0,0,1](eabZTerm[[],0,3]{{}});
        assert eabTwDefDifference(left,excluded) == eabTwExtClass(three);
        eabTwisted K[]{{(2,0),(1,0),(1,0),(0,0)}}{{(0,2,eabZTerm[[],0,2]{{}})}};
        let a = add(eabTwHomEntry[K,K,1,0,1,3](eabZTerm[[],0,1]{{}}),eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,2]{{}}));
        let b = add(eabTwHomEntry[K,K,1,0,2,3](eabZTerm[[],0,-1]{{}}),eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,{min}]{{}}));
        let jet = eabTwDef[K,0]{{a,b}};
        let wanted = eabTwHomEntry[K,K,1,0,2,3](eabZTerm[[],0,{}]{{}});
        let higher = eabTwDefLift(jet);
        assert eabTwDefCoeff[3](higher) == wanted;
        assert higher == eabTwDefExtend(jet,wanted);
        assert eabTwHomD(eabTwDefPrimitive(jet)) == eabTwDefObstruction(jet);
        ",
        -(min / 2)
    );
    assert!(stdout(interpret(&program)).is_empty());
    let error = diagnostic(interpret(&format!(
        "{program}\nshow eabTwDefGauge(left,excluded);"
    )));
    assert!(
        error.contains("Z/6") && error.contains("coordinate order 2"),
        "{error}"
    );
    let error = diagnostic(interpret(&format!("{program}\nshow eabTwHomD(wanted);")));
    assert!(
        error.contains("signed i128 range"),
        "{error}"
    );
}
