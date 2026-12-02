mod common;

use common::{diagnostic, example, interpret, stdout};

const ELL: &str = "plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};";

#[test]
fn euler_transgressions_are_first_class_rank_polynomials() {
    assert_eq!(
        stdout(example("plumbing-euler")),
        concat!(
            "RVPoly([0, 1], 3){x0*x1^2 + x0^2*x1}\n",
            "RVPoly([0, 1, 2], 7){x0*x1^2*x2^4 + x0*x1^4*x2^2 + x0^2*x1*x2^4 + x0^2*x1^4*x2 + x0^4*x1*x2^2 + x0^4*x1^2*x2}\n",
            "RVPoly([7], 1){x7}\n",
            "RVPoly([2, 5], 3){x2*x5^2 + x2^2*x5}\n",
            "RVPoly([2, 5], 3){0}\n",
            "RVPoly([0, 1], 2){x1^2 + x0^2}\n",
        )
    );
}

#[test]
fn mask_bits_select_positions_and_unused_generators_do_not_contribute() {
    let source = format!(
        "{ELL}
        assert plumbEuler[Ell,[4,6,8],0]{{0,0,0,0,1}}{{5}}
            == add(rvmon[[4,6,8]]{{1,0,0}},rvmon[[4,6,8]]{{0,0,1}});
        assert plumbEuler[Ell,[4,6,8],0]{{0,0,0,0,1}}{{0}} == zero[RVPoly([4,6,8],1)];
        assert plumbEuler[Ell,[4,6,8],0]{{0,0,0,0,1}}{{1,1,1}} == rvmon[[4,6,8]]{{3,0,0}};"
    );
    assert_eq!(stdout(interpret(&source)), "");
}

#[test]
fn euler_rejects_empty_or_non_spherical_sublevels_and_invalid_lists() {
    for (expression, expected) in [
        (
            "plumbEuler[Ell,[0],-1]{0,0,0,0,1}{1}",
            "requires a nonempty F2 homology sphere",
        ),
        (
            "plumbEuler[Ell,[0],1]{0,0,0,0,1}{1}",
            "requires a nonempty F2 homology sphere",
        ),
        (
            "plumbEuler[Ell,[],0]{0,0,0,0,1}{0}",
            "requires one to three selected variables",
        ),
        (
            "plumbEuler[Ell,[0,1,2,3],0]{0,0,0,0,1}{0}",
            "selected variables exceed the limit of 3 entries",
        ),
        (
            "plumbEuler[Ell,[2,1],0]{0,0,0,0,1}{1}",
            "indices must be strictly increasing",
        ),
        (
            "plumbEuler[Ell,[0],0]{0,0,0,0,1}{}",
            "requires at least one character mask",
        ),
        (
            "plumbEuler[Ell,[0,1],0]{0,0,0,0,1}{1,4}",
            "mask 4 at factor 1 exceeds 2 selected variables",
        ),
        (
            "plumbEuler[Ell,[0],0]{0,0,0,0,1}{1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1}",
            "character masks exceed the limit of 18 entries",
        ),
        (
            "plumbEuler[Ell,[0],0]{0,0,0,0,1}{1,1,1,1,1,1,1,1,1,1,1}",
            "plumbing join exceeds the cellular storage limit",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{ELL} show {expression};")));
        assert!(error.contains(expected), "{expression}\n{error}");
    }

    let error = diagnostic(interpret(
        "plumbing A2{-2,-2}{{0,1}}; show plumbEuler[A2,[0],0]{2,0}{1};",
    ));
    assert!(error.contains("requires a self-conjugate characteristic class"));
}
