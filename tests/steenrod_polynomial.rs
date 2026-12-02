mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn plumbing_euler_feeds_the_steenrod_action() {
    assert_eq!(
        stdout(example("plumbing-steenrod")),
        concat!(
            "RVPoly([0, 1], 3){x0*x1^2 + x0^2*x1}\n",
            "RVPoly([0, 1], 5){x0*x1^4 + x0^4*x1}\n",
            "RVPoly([0, 1], 6){x0^2*x1^4 + x0^4*x1^2}\n",
        )
    );
}

#[test]
fn polynomial_action_checks_result_degree_even_when_the_result_is_zero() {
    for input in [
        format!("rvmon[[0]]{{{}}}", usize::MAX),
        format!("zero[RVPoly([0],{})]", usize::MAX),
    ] {
        let error = diagnostic(interpret(&format!("show act(sq[1], {input});")));
        assert!(error.contains("act degree is out of range"), "{error}");
    }
}
