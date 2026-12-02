mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn signed_euler_cochains_reduce_to_the_plumbing_dickson_polynomial() {
    assert_eq!(
        stdout(example("elementary-abelian-euler")),
        concat!(
            "EAbCochain([0, 1, 2], 7, 0){(1, [1, 2, 4]), (1, [1, 4, 2]), (-1, [2, 1, 4]), ",
            "(-2, [2, 3, 2]), (1, [2, 4, 1]), (-1, [4, 1, 2]), (1, [4, 2, 1])}\n",
            "RVCycloQ(1){[-2] / 1}\n",
            "RVPoly([0, 1, 2], 7){x0*x1^2*x2^4 + x0*x1^4*x2^2 + x0^2*x1*x2^4 + x0^2*x1^4*x2 + x0^4*x1*x2^2 + x0^4*x1^2*x2}\n",
        )
    );
}

#[test]
fn raw_terms_support_signed_addition_extraction_and_exact_cancellation() {
    let source = r"
        let x = eabZTerm[[2,5],2,-3]{2,1};
        let coeff = rvCycloRat[1](rvCycloScale[-3](rvCyclo[1,0]));
        assert eabZCoeff{2,1}(x) == coeff;
        assert eabZCoeff{1,2}(x) == zero[RVCycloQ(1)];
        assert add(x,neg(x)) == zero[EAbCochain([2,5],3,2)];
        assert eabZMod2(x) == rvmon[[2,5]]{2,1};
        assert eabEulerZ[[]]{} == eabZTerm[[],0,1]{};
        assert eabEulerDoubleNull[[]]{0} == eabZTerm[[],0,-1]{};
        assert eabZD(eabEulerDoubleNull[[]]{0}) == zero[EAbCochain([],1,0)];
        let a = eabZTerm[[0,1],0,170141183460469231731687303715884105727]{1,2};
        let b = eabZTerm[[0,1],0,-170141183460469231731687303715884105727]{2,1};
        assert eabZD(add(a,b)) == zero[EAbCochain([0,1],4,0)];
    ";
    assert_eq!(stdout(interpret(source)), "");
}

#[test]
fn integral_types_report_incompatible_grades_and_coefficient_overflow() {
    for (source, expected) in [
        (r"show \x : EAbCochain([0],1,0) => x;", "cannot enumerate"),
        ("show zero[EAbCochain([2],1,2)];", "character mask 2 exceeds 1 selected variables"),
        ("show eabEulerZ[[2,1]]{1};", "strictly increasing"),
        ("show eabEulerZ[[2,5]]{0,4};", "Euler factor 1"),
        ("show eabEulerDoubleNull[[0]]{};", "at least one character line"),
        ("show eabZTerm[[0],0,0]{1,0};", "one exponent per selected variable"),
        ("show eabZCoeff{0}(zero[EAbCochain([0],1,0)]);", "wrong degree"),
        ("show eabZD(rvmon[[0]]{1});", "requires an EAbCochain cochain"),
        ("show neg(eabZTerm[[0],0,-170141183460469231731687303715884105728]{1});", "coefficient is out of the signed i128 range"),
        ("show eabZD(eabZTerm[[0],0,170141183460469231731687303715884105727]{1});", "coefficient is out of the signed i128 range"),
        ("show add(eabZTerm[[0],0,170141183460469231731687303715884105727]{1},eabZTerm[[0],0,1]{1});", "coefficient is out of the signed i128 range"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let source = format!("show eabZD(zero[EAbCochain([0],{},0)]);", usize::MAX);
    assert!(diagnostic(interpret(&source)).contains("degree is out of range"));
}

#[test]
fn elementary_abelian_operations_respect_the_full_expression_depth() {
    for (op, expected) in [
        ("neg", "EAbCochain([0], 0, 0){(7, [0])}\n"),
        ("eabZD", "EAbCochain([0], 64, 0){}\n"),
    ] {
        let program = |depth| {
            format!(
                "show {}eabZTerm[[0],0,7]{{0}}{};",
                format!("{op}(").repeat(depth),
                ")".repeat(depth)
            )
        };
        assert_eq!(stdout(interpret(&program(64))), expected);
        assert!(diagnostic(interpret(&program(65))).contains("syntax nesting exceeds 64 levels"));
    }
}
