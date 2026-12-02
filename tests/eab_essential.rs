mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn essential_classes_use_all_hyperplanes_and_recover_the_twisted_dickson_quotient() {
    let output = stdout(example("elementary-abelian-essential"));
    for line in [
        "eabEssential[[0, 1, 2], 7, 0] = ambient dimension 15, hyperplanes 7, restriction rank 14, essential dimension 1",
        "eabEssential[[0, 1, 2], 8, 0] = ambient dimension 21, hyperplanes 7, restriction rank 21, essential dimension 0",
        "eabEssential[[0, 1, 2], 8, 1] = ambient dimension 20, hyperplanes 7, restriction rank 19, essential dimension 1",
        "eabEssential[[0, 1, 2], 9, 0] = ambient dimension 24, hyperplanes 7, restriction rank 21, essential dimension 3",
        "eabEssential[[3, 8], 5, 0] = ambient dimension 2, hyperplanes 3, restriction rank 0, essential dimension 2",
        "eabEssential[[3, 8], 4, 0] = ambient dimension 3, hyperplanes 3, restriction rank 3, essential dimension 0",
        "eabEssential[[7], 1, 1] = ambient dimension 1, hyperplanes 1, restriction rank 0, essential dimension 1",
        "eabEssentialWitness = all 7 hyperplane restrictions are zero",
        "eabEssentialWitness = all 1 hyperplane restrictions are zero",
        "eabEssentialWitness = hyperplane character 2, rows [1, 0, 2], target EAbH([0, 2], 8, 0), Smith coordinate 4 = 1",
    ] {
        assert!(output.contains(line), "missing {line:?} in {output}");
    }
}

#[test]
fn essential_operations_check_types_degrees_indices_and_hyperplane_bounds() {
    let oversized = (0..13)
        .map(|index| index.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let oversized = format!("eabEssential[[{oversized}],1,0];");
    let overflow = format!("eabEssential[[4],{},0];", usize::MAX);
    for (input, error) in [
        ("eabEssential[[],1,0];", "requires positive rank and degree"),
        (
            "eabEssential[[4],0,0];",
            "requires positive rank and degree",
        ),
        (
            "eabEssential[[4],1,2];",
            "character mask 2 exceeds 1 selected variables",
        ),
        (&oversized, "Use rank at most 12"),
        (&overflow, "degree is out of range"),
        ("show eabEssentialGen[[0,1,2],8,0,0];", "outside 0..0"),
        ("show eabIsEssential(S.lo);", "an EAbH class"),
        ("eabEssentialWitness(S.lo);", "an EAbH class"),
        (
            "show eabIsEssential(zero[EAbH([0],0,0)]);",
            "requires positive rank and degree",
        ),
        (
            "show eabDicksonQuotient(zero[EAbH([0,1,2],6,0)]);",
            "requires degree at least 7",
        ),
        (
            "show eabDicksonQuotient(eabZClass(eabZTerm[[0,1,2],0,1]{8,0,0}));",
            "requires an essential class",
        ),
    ] {
        let actual = diagnostic(interpret(input));
        assert!(actual.contains(error), "{input}\n{actual}");
    }
}

#[test]
fn the_rank_four_dickson_class_uses_all_fifteen_restrictions() {
    let output = stdout(interpret(
        r#"
        eabEssential[[0,1,2,3],15,0];
        let x = eabEssentialGen[[0,1,2,3],15,0,0];
        assert x == eabZClass(eabEulerZ[[0,1,2,3]]{1,2,3,4,5,6,7,8,9,10,11,12,13,14,15});
        assert eabDicksonQuotient(x) == rvmon[[0,1,2,3]]{0,0,0,0};
        eabEssentialWitness(x);
        "#,
    ));
    assert_eq!(output, concat!(
        "eabEssential[[0, 1, 2, 3], 15, 0] = ambient dimension 371, hyperplanes 15, restriction rank 370, essential dimension 1\n",
        "eabEssentialWitness = all 15 hyperplane restrictions are zero\n",
    ));
}
