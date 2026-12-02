mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn integral_sphere_groups_projections_and_gysin_primitives() {
    let output = stdout(example("elementary-abelian-sphere"));
    for text in [
        "eabSphereDims[[7], [1, 1, 1, 1], 2, 0] = free rank 0, torsion [2]",
        "eabSphereDims[[7], [1, 1, 1, 1], 3, 0] = free rank 1, torsion []",
        "eabSphereDims[[7], [1, 1, 1], 2, 0] = free rank 0, torsion [2]",
        "eabSphereDims[[7], [1, 1, 1], 2, 1] = free rank 1, torsion []",
        "eabSphereDims[[2, 5], [3], 1, 2] = free rank 0, torsion [2]",
        "eabSphereDims[[2, 5], [3], 2, 3] = free rank 0, torsion [2]",
        "eabSphereDims[[2, 5], [0, 1], 2, 0] = free rank 0, torsion [2, 2, 2]",
        "eabSphereDims[[2, 5], [1, 2, 3], 2, 0] = free rank 1, torsion [2, 2]",
        "eabSphereDims[[2, 5], [1, 2, 3], 4, 0] = free rank 0, torsion [2, 2, 2]",
        "eabSphereDims[[2, 5, 7], [1, 2, 3, 4, 5, 6, 7], 6, 0] = free rank 1, torsion [2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]",
        "fiber degree negative, Euler-inclusion checks 0, inclusion-integration checks 1, integration-Euler checks 1, verified = yes",
        "fiber degree 0, Euler-inclusion checks 0, inclusion-integration checks 0, integration-Euler checks 1, verified = yes",
        "fiber degree 1, Euler-inclusion checks 1, inclusion-integration checks 1, integration-Euler checks 0, verified = yes",
    ] {
        assert!(output.contains(text), "missing {text}\n{output}");
    }
    assert!(output.contains("EAbH([7], 0, 0){f0=2}") || output.contains("EAbH([7], 0, 0){f0=-2}"));
}

#[test]
fn cone_rejects_bad_degrees_components_and_integral_ranges() {
    let highest = format!("eabSphereDims[[7],[1],{},0];", usize::MAX);
    for (source, expected) in [
        ("eabSphereDims[[7],[],2,0];", "requires a character line"),
        ("eabSphereDims[[7],[2],2,0];", "sphere character line 0"),
        ("eabSphereDims[[7],[1],2,2];", "exceeds 1 selected variables"),
        ("show eabSphereGen[[7],[1,1,1,1],2,0,1];", "generator 1 is outside 0..1"),
        ("show eabSphereIntegrate(eabSphereGen[[7],[1,1,1,1],2,0,0]);", "sphere fiber grade is negative and its group is zero"),
        ("show eabSpherePrimitive(zero[EAbSphereCochain([7],[1],0,0)]);", "requires positive cochain degree"),
        ("show eabSpherePack[[7],[1,1,1],1,0](eabZTerm[[7],0,1]{1},eabZTerm[[7],0,1]{0});", "requires nonnegative fiber degree"),
        ("show eabSpherePack[[7],[1],0,0](eabZTerm[[7],0,1]{0},eabZTerm[[7],0,1]{0});", "eabSpherePack fiber component"),
        ("show eabSphereClass(eabSphereBaseOnly[[1]](eabZTerm[[7],0,1]{1}));", "class requires a cycle"),
        ("show eabSpherePrimitive(eabSphereBaseOnly[[1,1,1,1]](eabZTerm[[7],0,1]{2}));", "primitive requires a boundary"),
        ("show eabSphereD(eabSphereBaseOnly[[1,1]](eabZTerm[[7],0,170141183460469231731687303715884105727]{1}));", "out of the signed i128 range"),
        ("show \\x : EAbSphereH([7],[1,1,1,1],3,0) => x;", "cannot enumerate a free integral sphere cohomology group"),
        (&highest, "degree is out of range"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}

#[test]
fn sphere_operations_accept_the_full_syntax_depth() {
    let nested = |depth| {
        let mut value = "x".to_owned();
        for i in 0..depth {
            value = if i % 2 == 0 {
                format!("eabSphereRep({value})")
            } else {
                format!("eabSphereClass({value})")
            };
        }
        format!("let x = eabSphereGen[[7],[1,1,1,1],2,0,0]; show {value};")
    };
    assert_eq!(
        stdout(interpret(&nested(64))),
        "EAbSphereH([7], [1, 1, 1, 1], 2, 0){t0=1}\n"
    );
    let error = diagnostic(interpret(&nested(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}

#[test]
fn finite_sphere_classes_use_mixed_torsion_order_in_functions_and_pairs() {
    let ty = "EAbSphereH([2,5],[0,1],2,0)";
    let mut source = format!(
        r"
        let z = zero[{ty}];
        let g0 = eabSphereGen[[2,5],[0,1],2,0,0];
        let g1 = eabSphereGen[[2,5],[0,1],2,0,1];
        let g2 = eabSphereGen[[2,5],[0,1],2,0,2];
        let id = \x : {ty} => x;
        let shift = \x : {ty} => add(x,g0);
        let pair = \x : {ty} => (x, S.lo);
        let project = \x : {ty} * S => fst(x);
        betti One -> {ty};
        "
    );
    for mask in 0..8 {
        let value = (0..3)
            .filter(|digit| (mask & (1 << digit)) != 0)
            .fold("z".to_owned(), |sum, digit| format!("add({sum},g{digit})"));
        source.push_str(&format!(
            r"
            let x{mask} = {value};
            assert id(x{mask}) == x{mask};
            assert shift(x{mask}) == add(x{mask},g0);
            assert project((x{mask},S.hi)) == x{mask};
            assert project(pair(x{mask})) == x{mask};
            "
        ));
    }
    let output = stdout(interpret(&source));
    assert!(output.ends_with(" = [8]\n"), "{output}");
}
