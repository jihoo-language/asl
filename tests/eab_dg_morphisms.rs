mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn signed_morphisms_have_native_primitives_yoneda_products_and_action() {
    assert_eq!(
        stdout(example("elementary-abelian-dg-morphisms")),
        concat!(
            "eabTwExtDims[KSix, KFour, -1, 0] = free rank 0, torsion []\n",
            "eabTwExtDims[KSix, KFour, 0, 0] = free rank 0, torsion [2]\n",
            "eabTwExtDims[KSix, KFour, 1, 0] = free rank 0, torsion [2]\n",
            "eabTwExtDims[KSix, KFour, 2, 0] = free rank 0, torsion []\n",
            "EAbTwHom(KSix, KSix, -1, 0){(1, 0): [(1, [])]}\n",
            "EAbTwExt(KSix, KSix, 1, 0){t0=1}\n",
            "EAbTwHom(U, W, 0, 0){(0, 0): [(6, [])]}\n",
            "EAbTwHom(Line, Line, 2, 0){(0, 0): [(1, [2])]}\n",
        )
    );
}

#[test]
fn morphism_inputs_and_signed_degree_endpoints_are_checked() {
    let decl = r"
        eabTwisted U[]{(0,0)}{};
        eabTwisted V[]{(0,0),(0,0)}{};
        eabTwisted L[3]{(0,0)}{};
        let one = eabZTerm[[],0,1]{};
        eabTwisted K[]{(1,0),(0,0)}{(0,1,add(one,one))};
        let h = eabTwHomEntry[K,K,-1,0,1,0](one);
    ";
    for (source, expected) in [
        (
            "show eabTwHomCompose(eabTwHomId[U],eabTwHomId[V]);",
            "first target to be the second source",
        ),
        ("show zero[EAbTwHom(U,L,0,0)];", "identical variable labels"),
        ("show zero[EAbTwExt(L,L,1,2)];", "mask 2 exceeds 1"),
        (
            "show eabTwHomGet[1,0](eabTwHomId[U]);",
            "outside its 1 by 1 matrix",
        ),
        (
            "show eabTwHomGet[0,0](zero[EAbTwHom(U,U,-1,0)]);",
            "negative intrinsic degree",
        ),
        (
            "show eabTwHomEntry[L,L,1,0,0,0](eabEulerZ[[3]]{1});",
            "intrinsic degree and twist",
        ),
        (
            "show eabTwHomAct(h,eabTwEmbed[K,0,0,1](one));",
            "negative total cochain degree",
        ),
        ("show eabTwExtClass(h);", "class requires a cycle"),
        (
            "show eabTwHomPrimitive(eabTwExtRep(eabTwExtGen[K,K,1,0,0]));",
            "primitive requires a boundary",
        ),
        (
            "show eabTwExtGen[K,K,1,0,1];",
            "generator 1 is outside 0..1",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{decl} {source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    for degree in [i128::MIN, i128::MAX] {
        assert_eq!(
            stdout(interpret(&format!("{decl} eabTwExtDims[K,K,{degree},0];"))),
            format!("eabTwExtDims[K, K, {degree}, 0] = free rank 0, torsion []\n"),
        );
    }
    let overflow = format!(
        "{decl} show eabTwHomD(zero[EAbTwHom(K,K,{},0)]);",
        i128::MAX
    );
    let error = diagnostic(interpret(&overflow));
    assert!(error.contains("total degree is out of range"), "{error}");
}
