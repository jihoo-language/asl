mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn dynamically_selected_maps_act_on_signed_cochains_and_classes() {
    assert_eq!(
        stdout(example("elementary-abelian-maps")),
        concat!(
            "eabMapData[[0], [2], 0, 0] = free bits 1, cardinality 2\n",
            "EAbH([0], 2, 0){}\n",
            "EAbH([0], 2, 0){t0=1}\n",
            "EAbCochain([0, 1], 1, 0){(1, [1, 0])}\n",
            "eabMapData[[1], [], 1, 0] = empty, cardinality 0\n",
            "eabMapData[[], [], 0, 0] = free bits 0, cardinality 1\n",
        )
    );
}

#[test]
fn affine_fibers_are_native_extensional_spaces_in_full_row_order() {
    let source = r"
        eabMapData[[1,4],[2,5,9],1,3];
        let f = \m : EAbMap([1,4],[2,5,9],1,3) => m;
        let g = \m : EAbMap([1,4],[2,5,9],1,3) => eabMapCompose(m,eabMapId[[2,5,9],3]);
        assert f == g;
        assert f(eabMapAt[[1,4],[2,5,9],1,3,0]) == eabMap[[1,4],[2,5,9],3]{0,1,0};
        assert f(eabMapAt[[1,4],[2,5,9],1,3,3]) == eabMap[[1,4],[2,5,9],3]{0,1,3};
        assert f(eabMapAt[[1,4],[2,5,9],1,3,4]) == eabMap[[1,4],[2,5,9],3]{1,0,0};
        assert f(eabMapAt[[1,4],[2,5,9],1,3,15]) == eabMap[[1,4],[2,5,9],3]{3,2,3};
        assert eabMapAt[[],[2,5],0,3,0] == eabMap[[],[2,5],3]{0,0};
        assert eabMapAt[[1],[],0,0,0] == eabMap[[1],[],0]{};
        let first = \p : EAbMap([1],[2],0,0) * S => fst(p);
        let row = eabMap[[1],[2],0]{1};
        assert first((row,S.hi)) == row;
        let empty = \x : EAbMap([1],[],1,0) => S.lo;
        assert empty == (\x : EAbMap([1],[],1,0) => S.hi);
        betti EAbMap([1],[],1,0);
        betti EAbMap([1,4],[2,5,9],1,3);
        betti EAbMap([1],[],1,0) -> EAbMap([1],[],1,0);
    ";
    let output = stdout(interpret(source));
    assert!(output.contains("free bits 4, cardinality 16"), "{output}");
    let counts: Vec<_> = output
        .lines()
        .skip(1)
        .map(|line| line.split_once(" = ").unwrap().1)
        .collect();
    assert_eq!(counts, ["[]", "[16]", "[1]"]);
}

#[test]
fn large_fibers_allow_individual_ordinals_and_bound_native_enumeration() {
    let labels = "[0,1,2,3,4,5,6,7,8,9,10,11]";
    let source = format!(
        "eabMapData[{labels},{labels},0,0]; show eabMapAt[{labels},{labels},0,0,{}];",
        u128::MAX
    );
    let output = stdout(interpret(&source));
    assert!(
        output.contains("free bits 144, cardinality 2^144"),
        "{output}"
    );
    assert!(
        output
            .ends_with("{[0, 255, 4095, 4095, 4095, 4095, 4095, 4095, 4095, 4095, 4095, 4095]}\n"),
        "{output}"
    );
    let source = format!("let tooLarge = \\m : EAbMap({labels},{labels},0,0) => m;");
    assert!(diagnostic(interpret(&source)).contains("enumeration limit"));

    let mask = usize::MAX;
    let full_labels: Vec<_> = (0..usize::BITS).collect();
    let source = format!(
        "assert eabMapAt[{full_labels:?},[2],{mask},1,0] == eabMap[{full_labels:?},[2],1]{{{mask}}};"
    );
    assert!(stdout(interpret(&source)).is_empty());
}

#[test]
fn malformed_maps_and_pullbacks_fail_at_the_correct_boundary() {
    for (source, expected) in [
        ("eabMapData[[3,1],[],0,0];", "strictly increasing"),
        ("eabMapData[[1],[2],2,0];", "character mask 2 exceeds 1"),
        ("show eabMap[[1],[2],2]{0};", "character mask 2 exceeds 1"),
        ("show eabMap[[1],[2],0]{2};", "row 0 mask 2 exceeds 1"),
        ("show eabMap[[1],[2],0]{};", "one row per target variable"),
        ("show eabMapAt[[1],[],1,0,0];", "map fiber is empty"),
        ("show eabMapAt[[1],[2],0,0,2];", "ordinal 2 is outside 0..2"),
        (
            "show eabMapCompose(eabMapId[[0],0],eabMapId[[1],0]);",
            "matching middle labels and character",
        ),
        (
            "show eabMapCompose(eabMapId[[0],0],eabMapId[[0],1]);",
            "matching middle labels and character",
        ),
        (
            "show eabMapHeap(eabMapId[[0],0],eabMapId[[0],1],eabMapId[[0],0]);",
            "matching source and target labels and characters",
        ),
        (
            "show eabMapInv(eabMap[[],[2],0]{0});",
            "equal source and target ranks",
        ),
        (
            "show eabMapInv(eabMap[[1],[2],0]{0});",
            "invertible linear map",
        ),
        (
            "show eabHPullAlong(eabMapId[[0],0],eabHGen[[1],2,0,0]);",
            "matching target labels and character",
        ),
        (
            "show eabZPullAlong(eabMapId[[0],0],eabZTerm[[0],1,1]{1});",
            "matching target labels and character",
        ),
        ("show eabMapInv(S.lo);", "an EAbMap value"),
        ("show eabMapHeap(eabMapId[[],0]);", "requires 3 argument"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}

#[test]
fn nested_map_operations_respect_the_language_depth_limit() {
    let nested = |depth| {
        format!(
            "show {}eabMapId[[],0]{};",
            "eabMapInv(".repeat(depth),
            ")".repeat(depth),
        )
    };
    assert_eq!(stdout(interpret(&nested(64))), "EAbMap([], [], 0, 0){[]}\n");
    assert!(diagnostic(interpret(&nested(65))).contains("syntax nesting exceeds 64 levels"));
}
