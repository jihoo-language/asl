mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn relative_coordinates_and_orbit_coefficients_use_the_actual_dickson_basis() {
    let output = stdout(example("dickson-parabolic-resolvent"));
    assert_eq!(
        output.lines().collect::<Vec<_>>(),
        [
            "ParDickson([1, 4, 7], 5, 7){0}",
            "Dickson([1, 4, 7], 5){0}",
            "Dickson([1, 4, 7], 10){Q1*Q2}",
            "Dickson([1, 4, 7], 15){Q0*Q2^2}",
            "Dickson([1, 4, 7], 20){Q0^2*Q1}",
            "Dickson([1, 4, 7], 25){Q0*Q1^3}",
            "Dickson([1, 4, 7], 30){Q1^5}",
            "Dickson([1, 4, 7], 35){Q0*Q1^4*Q2 + Q0^5}",
        ],
    );
    let source = r"
        let a = parDicksonMon[[9],1]{42};
        let b = dicksonMon[[9]]{42};
        assert parDicksonBaseCoeff[0](a) == b;
        assert parDicksonTrace(a) == b;
        assert parDicksonNorm(a) == b;
        assert parDicksonOrbitCoeff[1](a) == b;
        assert parDicksonOrbitCoeff[0](a) == dicksonMon[[9]]{0};
        let e = parDicksonMon[[0,3],2]{0,0};
        assert parDicksonOrbitCoeff[2](e) == dicksonMon[[0,3]]{0,0};
        assert parDicksonTrace(zero[ParDickson([0,3],2,0)]) == zero[Dickson([0,3],0)];
    ";
    assert_eq!(stdout(interpret(source)), "");
}

#[test]
fn relative_operations_check_types_grades_and_orbit_work() {
    let overflow = format!(
        "show parDicksonNorm(parDicksonMon[[0,3],1]{{{},0}});",
        usize::MAX
    );
    for (source, expected) in [
        (
            "show parDicksonTrace(dicksonMon[[0]]{1});",
            "a ParDickson value",
        ),
        (
            "show parDicksonBaseCoeff[3](parDicksonMon[[0,3],3]{4,0});",
            "outside 0..3",
        ),
        (
            "show parDicksonBaseCoeff[2](parDicksonMon[[0,3],3]{1,0});",
            "negative degree",
        ),
        (
            "show parDicksonOrbitCoeff[4](parDicksonMon[[0,3],3]{1,0});",
            "outside 0..=3",
        ),
        (
            "show parDicksonNorm(parDicksonMon[[0,1,2,3,4,5,6,7,8],1]{1,0,0,0,0,0,0,0,0});",
            "orbit exceeds the work limit",
        ),
        (&overflow, "orbit coefficient degree is out of range"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}
