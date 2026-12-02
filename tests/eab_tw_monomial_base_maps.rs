mod common;

use common::{diagnostic, example, interpret, stdout};

const SETUP: &str = r"
    eabTwMonomialBase D{0,0}{{1,1}};
    eabTwMonomialBase E{0,0}{{1,1}};
    eabTwMonomialBase Dead{0}{{0}};
    let x = eabTwBaseVar[D,0];
    let y = eabTwBaseVar[D,1];
    let doubled = eabTwBaseMap[D,D](add(x,x),y);
";

#[test]
fn signed_monomial_maps_act_on_the_entire_polynomial_basis_and_actual_jets() {
    let output = stdout(example("elementary-abelian-monomial-base-maps"));
    for expected in [
        "eabTwBaseData[Square, Square] = rank 4, kernel rank 0, cokernel free rank 0, torsion [2, 2]",
        "eabTwBaseData[Line, Square] = rank 2, kernel rank 0, cokernel free rank 2, torsion []",
        "eabTwBaseData[Square, Line] = rank 2, kernel rank 2, cokernel free rank 0, torsion []",
        "[2, 1]: 2",
        "EAbTwHom(Sign, Sign, 1, 1){(0, 0): [(-4, [1])]}",
    ] {
        assert!(output.contains(expected), "missing {expected:?} in {output}");
    }
}

#[test]
fn invalid_maps_report_the_actual_relation_and_check_nominal_brands() {
    for (source, expected) in [
        (
            "show eabTwBaseMap[D,D](add(x,y),y);",
            "relation [2, 0] maps to nonzero coefficient 2 at [1, 1]",
        ),
        (
            "show eabTwBaseMap[D,D](eabTwBaseTerm[D,1]{0,0},y);",
            "zero constant coefficient",
        ),
        (
            "show eabTwBaseMap[Dead,D](x);",
            "relation [1] maps to nonzero coefficient 1 at [1, 0]",
        ),
        (
            "show eabTwBaseInverse(doubled);",
            "requires a unimodular integral substitution",
        ),
        (
            "show eabTwBaseCompose(doubled,eabTwBaseId[E]);",
            "same named middle base",
        ),
        (
            "show eabTwBaseMap[D,D](x);",
            "one image for each source parameter",
        ),
        (
            "show eabTwBaseSubstitute(doubled,eabTwBaseVar[E,0]);",
            "map's named source base",
        ),
        (
            "show eabTwBaseTerm[D,1]{2,0};",
            "does not survive in this base",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{SETUP}{source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}

#[test]
fn native_substitution_preserves_the_full_expression_depth() {
    let source = |depth| {
        format!(
            "{SETUP}let z=eabTwBaseId[D]; assert {}z{} == z;",
            "eabTwBaseInverse(".repeat(depth),
            ")".repeat(depth),
        )
    };
    assert_eq!(stdout(interpret(&source(64))), "");
    let error = diagnostic(interpret(&source(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
