mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn complete_toda_brackets_certify_both_integral_and_torsion_membership() {
    let output = stdout(example("elementary-abelian-toda"));
    for expected in [
        "eabTwTodaData = U -> U, degree 0, twist 0",
        "quotient free rank 0, torsion [6], affine residue Class { free: {}, torsion: {0: 1} }",
        "verified detector {0: 1} into Z/6, value 5",
        "z' [(0, [([], 7)])], w []",
        "eabTwTodaData = U -> C12, degree 0, twist 0",
        "z' [(0, [([], 19)])], w [(1, [([], 1)])]",
        "verified detector {0: 1} into Z, value 1",
        "eabTwTodaData = LineU -> LineU, degree 1, twist 1",
    ] {
        assert!(
            output.contains(expected),
            "missing {expected:?} in {output}"
        );
    }
}

#[test]
fn toda_rejects_incompatible_types_nonzero_products_and_excluded_fillers() {
    let setup = r#"
        eabTwisted U[]{(1,0)}{};
        eabTwisted C6[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,6]{})};
        let f = eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,6]{}));
        let g = eabTwExtClass(eabTwHomEntry[U,C6,0,0,0,0](eabZTerm[[],0,1]{}));
        let h = eabTwExtClass(eabTwHomEntry[C6,U,1,0,0,1](eabZTerm[[],0,1]{}));
        let id = eabTwExtClass(eabTwHomId[U]);
    "#;
    let overflow = format!(
        "show eabTwTodaBase(zero[EAbTwExt(U,U,{},0)],zero[EAbTwExt(U,U,1,0)],id);",
        i128::MAX
    );
    for (command, expected) in [
        ("show eabTwTodaBase(f,h,g);", "composable morphisms"),
        (
            "show eabTwTodaBase(f,g,eabTwHomId[U]);",
            "an EAbTwExt class",
        ),
        (
            "show eabTwTodaContains(f,g,h,zero[EAbTwExt(U,U,1,0)]);",
            "EAbTwExt(U, U, 0, 0)",
        ),
        (
            "show eabTwTodaBase(id,id,zero[EAbTwExt(U,U,1,0)]);",
            "g∘f to vanish",
        ),
        (
            "show eabTwTodaBase(zero[EAbTwExt(U,U,1,0)],id,id);",
            "h∘g to vanish",
        ),
        (
            "show eabTwTodaNull(f,g,h,zero[EAbTwExt(U,U,0,0)]);",
            "into Z/6, value 5",
        ),
        (&overflow, "degree is out of range"),
    ] {
        let error = diagnostic(interpret(&format!("{setup}{command}")));
        assert!(error.contains(expected), "{command}\n{error}");
    }
}

#[test]
fn affine_certificates_keep_signed_endpoints_wide_until_after_smith_division() {
    let max = i128::MAX;
    let min = i128::MIN;
    let rejected_high = max - 1;
    let fill = max / 6 + 1;
    let source = format!(
        r#"
        eabTwisted U[]{{(1,0)}}{{}};
        eabTwisted C6[]{{(1,0),(0,0)}}{{(0,1,eabZTerm[[],0,6]{{}})}};
        let f=eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,6]{{}}));
        let g=eabTwExtClass(eabTwHomEntry[U,C6,0,0,0,0](eabZTerm[[],0,1]{{}}));
        let h=eabTwExtClass(eabTwHomEntry[C6,U,1,0,0,1](eabZTerm[[],0,1]{{}}));
        let extreme=eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,{max}]{{}}));
        let high=eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,{rejected_high}]{{}}));
        let low=eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,{min}]{{}}));
        assert eabTwTodaContains(f,g,h,extreme) == S.hi;
        assert eabTwTodaContains(f,g,h,high) == S.lo;
        assert eabTwTodaContains(f,g,h,low) == S.lo;
        let u=eabTwTodaU(f,g,h,extreme);
        let v=eabTwTodaV(f,g,h,extreme);
        let w=eabTwTodaNull(f,g,h,extreme);
        assert eabTwHomGet[1,0](u) == eabZTerm[[],0,1]{{}};
        assert eabTwHomGet[0,0](v) == eabZTerm[[],0,{fill}]{{}};
        assert eabTwHomD(u) == eabTwHomCompose(eabTwExtRep(f),eabTwExtRep(g));
        assert eabTwHomD(v) == eabTwHomCompose(eabTwExtRep(g),eabTwExtRep(h));
        assert w == zero[EAbTwHom(U,U,-1,0)];
        eabTwTodaWitness(f,g,h,extreme);
        eabTwTodaWitness(f,g,h,high);
        eabTwTodaWitness(f,g,h,low);
    "#
    );
    let output = stdout(interpret(&source));
    assert!(
        output.contains(&format!("z' [(0, [([], {max})])], w []")),
        "{output}"
    );
    assert!(output.contains("into Z/6, value 5"), "{output}");
    assert!(output.contains("into Z/6, value 3"), "{output}");
}

#[test]
fn torsion_basepoint_has_a_small_null_homotopy_for_a_wide_difference() {
    let modulus = 5_i128 << 124;
    let f = i128::MAX - 3;
    let source = format!(
        r#"
        eabTwisted U[]{{(1,0)}}{{}};
        eabTwisted C[]{{(1,0),(0,0)}}{{(0,1,eabZTerm[[],0,4]{{}})}};
        eabTwisted D[]{{(1,0),(0,0)}}{{(0,1,eabZTerm[[],0,{modulus}]{{}})}};
        let f=eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,{f}]{{}}));
        let g=eabTwExtClass(eabTwHomEntry[U,C,0,0,0,0](eabZTerm[[],0,1]{{}}));
        let h=eabTwExtClass(eabTwHomEntry[C,D,1,0,0,1](eabZTerm[[],0,1]{{}}));
        let t=eabTwTodaBase(f,g,h);
        assert eabTwTodaContains(f,g,h,t)==S.hi;
        let w=eabTwTodaNull(f,g,h,t);
        assert eabTwHomGet[1,0](w)==eabZTerm[[],0,-2]{{}};
        eabTwTodaWitness(f,g,h,t);
    "#
    );
    let output = stdout(interpret(&source));
    assert!(output.contains("w [(1, [([], -2)])]"), "{output}");
    let diagnostic = diagnostic(interpret(&format!("{source}\nshow eabTwHomD(w);")));
    assert!(
        diagnostic.contains("signed i128 range"),
        "{diagnostic}"
    );
}
