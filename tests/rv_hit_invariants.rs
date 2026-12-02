mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn invariant_kameko_can_have_smaller_rank_than_kameko_on_the_whole_quotient() {
    assert_eq!(
        stdout(example("rv-hit-invariants")),
        concat!(
            "rvHitInvariants[[1, 5, 8],7] = quotient 10, invariants 1\n",
            "rvKamekoRank[[1, 5, 8],7] = source 10, target 3, rank 3, kernel 7\n",
            "rvHitInvariantKameko[[1, 5, 8],7] = source 1, target 0, rank 0, kernel 1\n",
            "rvHitInvariants[[1, 5, 8],9] = quotient 7, invariants 1\n",
            "rvHitInvariantKameko[[1, 5, 8],9] = source 1, target 1, rank 1, kernel 0\n",
            "rvHitInvariants[[1, 5, 8, 13],7] = quotient 35, invariants 1\n",
        )
    );
}

#[test]
fn one_variable_has_trivial_linear_action() {
    let source = r"
        rvHitInvariants[[12],1];
        rvHitInvariants[[12],3];
        rvHitInvariants[[12],7];
        assert rvHitInvariant[[12],7,0] == rvmon[[12]]{7};
        assert rvHitInvariantQ(rvmon[[12]]{7}) == S.hi;
        assert rvHitInvariantQ(rvmon[[12]]{8}) == S.hi;
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "rvHitInvariants[[12],1] = quotient 1, invariants 1\n",
            "rvHitInvariants[[12],3] = quotient 1, invariants 1\n",
            "rvHitInvariants[[12],7] = quotient 1, invariants 1\n",
        )
    );
}

#[test]
fn invalid_invariant_queries_report_index_degree_type_and_workspace_errors() {
    for (source, expected) in [
        (
            "show rvHitInvariant[[2,7],3,1];",
            "basis index 1 is outside 0..1",
        ),
        (
            "rvHitInvariantKameko[[2,7,9],2];",
            "at least the variable count",
        ),
        ("rvHitInvariantKameko[[2,7,9],8];", "even difference"),
        ("show rvHitInvariantQ(sq[1]);", "an RVPoly polynomial"),
        ("rvHitInvariants[[7,2],3];", "must be strictly increasing"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let source = format!("rvHitInvariants[[2,7,9],{}];", usize::MAX);
    assert!(diagnostic(interpret(&source)).contains("exceeds the enumeration limit"));
}
