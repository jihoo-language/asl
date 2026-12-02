mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn pullback_preserves_twisted_cohomology_and_certifies_raw_defects() {
    assert_eq!(
        stdout(example("elementary-abelian-pullback")),
        concat!(
            "EAbCochain([0, 1], 1, 0){(-1, [1, 0])}\n",
            "EAbCochain([0, 1], 1, 0){(1, [1, 0])}\n",
        )
    );
}

#[test]
fn pullback_uses_wide_coefficients_and_sparse_exponents() {
    let source = format!(
        r"
        let a = eabZTerm[[0,1],2,{min}]{{0,1}};
        let b = eabZTerm[[0,1],2,{min}]{{1,0}};
        assert eabZPull[[5]]{{1,1}}(add(a,b)) == zero[EAbCochain([5],1,1)];
        let high = eabZTerm[[2,5],3,-1]{{{max},0}};
        assert eabZPull[[0,4]]{{1,2}}(high) == eabZTerm[[0,4],3,-1]{{{max},0}};
        let p = rvmon[[2]]{{{power}}};
        let pulled = eabPolyPull[[0,4]]{{3}}(p);
        assert pulled == add(rvmon[[0,4]]{{{power},0}},rvmon[[0,4]]{{0,{power}}});
        assert eabPolyPull[[]]{{0}}(p) == zero[RVPoly([],{power})];
        assert eabPolyPull[[4]]{{}}(rvmon[[]]{{}}) == rvmon[[4]]{{0}};
        ",
        min = i128::MIN,
        max = usize::MAX,
        power = 1usize << (usize::BITS - 1),
    );
    assert_eq!(stdout(interpret(&source)), "");
}

#[test]
fn pullback_checks_matrix_shapes_and_operand_types() {
    for (source, expected) in [
        (
            "show eabZPull[[2]]{1,0}(eabEulerZ[[0]]{1});",
            "needs one row per target variable (expected 1, got 2)",
        ),
        (
            "show eabZPull[[]]{1}(eabEulerZ[[0]]{1});",
            "row 0 mask 1 exceeds 0 source variables",
        ),
        (
            "show eabPolyPull[[1]]{2}(rvmon[[2]]{1});",
            "row 0 mask 2 exceeds 1 source variables",
        ),
        (
            "show eabPolyPull[[2,0]]{1}(rvmon[[2]]{1});",
            "strictly increasing",
        ),
        (
            "show eabHPull[[2]]{1}(eabEulerZ[[0]]{1});",
            "requires an EAbH class",
        ),
        (
            "show eabPolyPull[[2]]{1}(eabEulerZ[[0]]{1});",
            "requires an RVPoly polynomial",
        ),
        (
            "show eabZPull[[2]]{1}(eabZClass(eabEulerZ[[0]]{1}));",
            "requires an EAbCochain cochain",
        ),
        (
            "show eabZPull[[0,1]]{3}(eabZTerm[[0],0,170141183460469231731687303715884105727]{4});",
            "coefficient is out of the signed i128 range",
        ),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}

#[test]
fn pullback_uses_the_full_syntax_depth() {
    let nested = |depth: usize| {
        format!(
            "let f = zero[EAbCochain([],0,0)]; show {}f{};",
            "eabZPull[[]]{}(".repeat(depth),
            ")".repeat(depth),
        )
    };
    assert_eq!(stdout(interpret(&nested(64))), "EAbCochain([], 0, 0){}\n");
    let error = diagnostic(interpret(&nested(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
