mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn signed_cup_integrates_with_integral_cochains_and_classes() {
    let output = stdout(example("elementary-abelian-cup"));
    let lines: Vec<_> = output.lines().collect();
    assert_eq!(lines.len(), 5, "{output}");
    assert!(lines[0].starts_with("EAbCochain([3, 8], 2, 3)"), "{output}");
    assert!(lines[1].starts_with("EAbCochain([3, 8], 2, 3)"), "{output}");
    assert_ne!(lines[0], lines[1], "{output}");
    assert!(lines[2].starts_with("EAbCochain([7], 1, 0)"), "{output}");
    assert!(lines[3].starts_with("EAbH([7], 2, 0)"), "{output}");
    assert!(lines[4].contains("-2"), "{output}");
}

#[test]
fn cup_exposes_degree_label_type_and_closure_errors() {
    let unit = "eabZTerm[[3],0,1]{0}";
    let other_unit = "eabZTerm[[4],0,1]{0}";
    let open = "eabZTerm[[3],0,1]{1}";
    let large = "eabZTerm[[3],0,170141183460469231731687303715884105727]{0}";
    let overflowing_degree = format!("eabZTerm[[3],0,1]{{{}}}", usize::MAX);
    for (statement, expected) in [
        (
            format!("show eabZCup({unit},{other_unit});"),
            "identical selected variable labels",
        ),
        (format!("show eabHCup({unit},{unit});"), "an EAbH class"),
        (
            "show eabZCup(eabHGen[[3],0,0,0],eabHGen[[3],0,0,0]);".to_string(),
            "an EAbCochain cochain",
        ),
        (
            format!("show eabCupSwapNull({open},{unit});"),
            "requires closed cochains",
        ),
        (
            format!("show eabCupSwapNull({unit},{unit});"),
            "requires positive total degree",
        ),
        (
            format!("show eabZCup({large},{large});"),
            "coefficient is out of the signed i128 range",
        ),
        (
            format!("show eabZCup({overflowing_degree},{open});"),
            "degree is out of range",
        ),
    ] {
        let error = diagnostic(interpret(&statement));
        assert!(error.contains(expected), "{statement}\n{error}");
    }
}

#[test]
fn signed_coefficients_use_the_whole_i128_range_and_cancel_before_narrowing() {
    let program = r"
        let maxZ = eabZTerm[[7],0,170141183460469231731687303715884105727]{0};
        let maxEven = eabZTerm[[7],0,170141183460469231731687303715884105727]{2};
        assert eabCupSwapNull(maxZ,maxEven) == zero[EAbCochain([7],1,0)];

        let minOdd = eabZTerm[[7],0,-170141183460469231731687303715884105728]{1};
        let twistedOdd = eabZTerm[[7],1,1]{1};
        assert eabZCup(minOdd,twistedOdd) == eabZTerm[[7],1,-170141183460469231731687303715884105728]{2};

        let two = eabZTerm[[],0,2]{};
        let three = eabZTerm[[],0,3]{};
        assert eabZCup(two,three) == eabZTerm[[],0,6]{};
        assert eabZRep(eabHCup(eabZClass(two),eabZClass(three))) == eabZTerm[[],0,6]{};
    ";
    assert_eq!(stdout(interpret(program)), "");
}
