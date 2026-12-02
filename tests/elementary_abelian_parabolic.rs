mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn full_stabilizers_have_the_expected_fixed_smith_spaces() {
    let output = stdout(example("elementary-abelian-parabolic"));
    for line in [
        "eabParabolic[[3, 8], 5, 0] = essential dimension 2, stabilizer generators 2, constraint rank 2, fixed dimension 0",
        "eabParabolic[[3, 8], 7, 0] = essential dimension 3, stabilizer generators 2, constraint rank 2, fixed dimension 1",
        "eabParabolic[[3, 8], 6, 2] = essential dimension 2, stabilizer generators 1, constraint rank 1, fixed dimension 1",
        "eabParabolic[[0, 1, 2], 7, 0] = essential dimension 1, stabilizer generators 3, constraint rank 0, fixed dimension 1",
        "eabParabolic[[0, 1, 2], 9, 0] = essential dimension 3, stabilizer generators 3, constraint rank 3, fixed dimension 0",
        "eabParabolic[[0, 1, 2], 10, 5] = essential dimension 4, stabilizer generators 4, constraint rank 3, fixed dimension 1",
        "eabParabolic[[7], 1, 1] = essential dimension 1, stabilizer generators 0, constraint rank 0, fixed dimension 1",
        "eabParabolicWitness = all 7 hyperplane restrictions and 3 stabilizer generator differences are zero",
        "RVPoly([3, 8], 3){x8^3}",
        "eabParabolicWitness = moving stabilizer matrix rows [2, 1], Smith coordinate 0 = 1 in pullback(x) - x",
        "EAbH([3, 8], 5, 0){t0=1, t1=1}",
        "eabParabolicWitness = detected by hyperplane character 2, rows [1, 0], target EAbH([3], 2, 0), Smith coordinate 0 = 1",
        "eabParabolicWitness = all 1 hyperplane restrictions and 0 stabilizer generator differences are zero",
    ] {
        assert!(output.lines().any(|found| found == line), "missing '{line}'\n{output}");
    }
}

#[test]
fn higher_twisted_fixed_basis_has_two_independent_classes() {
    let source = r"
        eabParabolic[[0,1,2],11,0];
        eabParabolic[[0,1,2],12,1];
        let a = eabParabolicGen[[0,1,2],12,1,0];
        let b = eabParabolicGen[[0,1,2],12,1,1];
        assert eabIsParabolic(add(a,b)) == S.hi;
        assert eabDicksonQuotient(add(a,b)) == add(eabDicksonQuotient(a),eabDicksonQuotient(b));
        let q = eabDicksonQuotient(b);
        assert q == rvmon[[0,1,2]]{5,0,0};
        show eabDicksonQuotient(a);
        assert q == eabPolyPull[[0,1,2]]{1,3,4}(q);
        assert q == eabPolyPull[[0,1,2]]{1,2,5}(q);
        assert q == eabPolyPull[[0,1,2]]{1,4,2}(q);
        assert q == eabPolyPull[[0,1,2]]{1,6,4}(q);
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "eabParabolic[[0, 1, 2], 11, 0] = essential dimension 7, stabilizer generators 3, constraint rank 6, fixed dimension 1\n",
            "eabParabolic[[0, 1, 2], 12, 1] = essential dimension 9, stabilizer generators 4, constraint rank 7, fixed dimension 2\n",
            "RVPoly([0, 1, 2], 5){x0*x2^4 + x0*x1^2*x2^2 + x0*x1^4 + x0^2*x1*x2^2 + x0^2*x1^2*x2 + x0^3*x2^2 + x0^3*x1*x2 + x0^3*x1^2}\n",
        )
    );
}

#[test]
fn malformed_grades_and_generator_indices_are_diagnosed() {
    for (program, expected) in [
        ("eabParabolic[[],1,0];", "requires positive rank and degree"),
        (
            "eabParabolic[[0],0,1];",
            "requires positive rank and degree",
        ),
        (
            "eabParabolic[[0],1,2];",
            "character mask 2 exceeds 1 selected variables",
        ),
        (
            "eabParabolic[[0,1,2,3,4,5,6,7,8,9,10,11,12],1,0];",
            "rank at most 12",
        ),
        (
            "show eabParabolicGen[[3,8],5,0,0];",
            "generator 0 is outside 0..0",
        ),
        (
            "show eabIsParabolic(rvmon[[0]]{1});",
            "requires an EAbH class",
        ),
        (
            "eabParabolicWitness(eabZTerm[[0],1,1]{1});",
            "requires an EAbH class",
        ),
    ] {
        let error = diagnostic(interpret(program));
        assert!(error.contains(expected), "{program}\n{error}");
    }
}

#[test]
fn parabolic_check_accepts_finite_lambdas_and_full_syntax_depth() {
    let wrapped = |depth: usize| {
        let mut operators = String::new();
        for i in 1..depth {
            operators.push_str(if i % 2 == 1 { "eabZClass(" } else { "eabZRep(" });
        }
        let input = if depth % 2 == 1 { "a" } else { "cochain" };
        format!(
            "let a = eabParabolicGen[[7],1,1,0]; let cochain = eabZRep(a); assert eabIsParabolic({operators}{input}{}) == S.hi;",
            ")".repeat(depth - 1),
        )
    };
    assert_eq!(stdout(interpret(&wrapped(64))), "");
    let error = diagnostic(interpret(&wrapped(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
