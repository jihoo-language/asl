mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn hit_decompositions_and_kameko_ranks_are_exact() {
    assert_eq!(
        stdout(example("rv-hit-kameko")),
        concat!(
            "rvHitDimension[[0],3] = ordinary 1, hit 0, quotient 1\n",
            "rvHitDimension[[0, 2],3] = ordinary 4, hit 1, quotient 3\n",
            "rvHitDimension[[0, 1, 2],5] = ordinary 21, hit 18, quotient 3\n",
            "rvKamekoRank[[0],3] = source 1, target 1, rank 1, kernel 0\n",
            "rvKamekoRank[[0, 1],4] = source 2, target 2, rank 2, kernel 0\n",
            "rvKamekoRank[[0, 1, 2],3] = source 7, target 1, rank 1, kernel 6\n",
            "rvKamekoRank[[0, 1, 2],5] = source 3, target 3, rank 3, kernel 0\n",
        )
    );
}

#[test]
fn hit_and_kameko_handle_constants_and_empty_polynomials() {
    let program = r"
        rvHitDimension[[],0];
        rvHitDimension[[],2];
        rvKamekoRank[[],0];
        rvKamekoRank[[],2];
        let one = rvmon[[]]{};
        assert rvHitNormal(one) == one;
        assert rvKameko(one) == one;
        assert rvHitNormal(zero[RVPoly([],2)]) == zero[RVPoly([],2)];
        assert rvKameko(zero[RVPoly([],2)]) == zero[RVPoly([],1)];
        assert rvHitLift[1](zero[RVPoly([],2)]) == zero[RVPoly([],1)];
    ";
    assert_eq!(
        stdout(interpret(program)),
        concat!(
            "rvHitDimension[[],0] = ordinary 1, hit 0, quotient 1\n",
            "rvHitDimension[[],2] = ordinary 0, hit 0, quotient 0\n",
            "rvKamekoRank[[],0] = source 1, target 1, rank 1, kernel 0\n",
            "rvKamekoRank[[],2] = source 0, target 0, rank 0, kernel 0\n",
        )
    );
}

#[test]
fn hit_and_kameko_reject_invalid_bidegrees_and_bound_large_bases() {
    for (program, expected) in [
        ("show rvHitNormal(sq[1]);", "an RVPoly polynomial"),
        ("show rvHitLift[0](rvmon[[0]]{3});", "positive power of two"),
        ("show rvHitLift[3](rvmon[[0]]{3});", "positive power of two"),
        (
            "show rvHitLift[4](rvmon[[0]]{3});",
            "at most the polynomial degree",
        ),
        (
            "show rvKameko(zero[RVPoly([0,1],1)]);",
            "at least the variable count",
        ),
        ("rvKamekoRank[[0,1],3];", "even difference"),
        ("rvHitDimension[[1,0],3];", "must be strictly increasing"),
    ] {
        let error = diagnostic(interpret(program));
        assert!(error.contains(expected), "{program}\n{error}");
    }
    let enormous = format!("rvHitDimension[[0,1,2],{}];", usize::MAX);
    assert!(diagnostic(interpret(&enormous)).contains("exceeds the enumeration limit"));

    let spike = usize::MAX;
    let bounded = format!("rvHitDimension[[0],{spike}]; rvKamekoRank[[0],{spike}];");
    assert_eq!(
        stdout(interpret(&bounded)),
        format!(
            "rvHitDimension[[0],{spike}] = ordinary 1, hit 0, quotient 1\n\
             rvKamekoRank[[0],{spike}] = source 1, target 1, rank 1, kernel 0\n"
        )
    );
}
