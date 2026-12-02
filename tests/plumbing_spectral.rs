mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn exchanged_minima_and_joined_stars_have_first_and_second_differentials() {
    assert_eq!(
        stdout(example("plumbing-spectral")),
        concat!(
            "plumbSpectral[Ell,3,0] = differentials [d1 (0,0) -> (1,0) rank 1, d1 (1,0) -> (2,0) rank 1], E_infty total dimensions [(-2, 1), (0, 1)]\n",
            "RVCycloQ(1){[2] / 1}\n",
            "RVCycloQ(1){[1] / 1}\n",
            "plumbSpectral[Joined,3,1] = differentials [d2 (0,0) -> (2,1) rank 1], E_infty total dimensions [(-2, 1), (-1, 1), (0, 1), (1, 1)]\n",
            "RVCycloQ(1){[1] / 1}\n",
            "RVCycloQ(1){[] / 1}\n",
        )
    );
}

#[test]
fn empty_and_single_layer_queries_have_no_differentials() {
    let source = r"
        plumbing P{-2}{};
        plumbSpectral[P,2,-1]{0};
        plumbSpectral[P,1,0]{0};
        show plumbPage[P,1,0,100,0,0]{0};
        show plumbDifferentialRank[P,1,0,100,0,0]{0};
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "plumbSpectral[P,2,-1] = differentials [], E_infty total dimensions []\n",
            "plumbSpectral[P,1,0] = differentials [], E_infty total dimensions [(0, 1)]\n",
            "RVCycloQ(1){[1] / 1}\n",
            "RVCycloQ(1){[] / 1}\n",
        )
    );
}

#[test]
fn invalid_page_parameters_report_diagnostics() {
    let declarations = "plumbing P{-2}{}; plumbing Odd{-3}{};";
    for (query, expected) in [
        ("plumbSpectral[P,0,0]{0};", "requires at least one u layer"),
        (
            "show plumbPage[P,0,0,1,0,0]{0};",
            "requires at least one u layer",
        ),
        (
            "show plumbPage[P,2,0,0,0,0]{0};",
            "spectral page must be at least one",
        ),
        (
            "show plumbDifferentialRank[P,2,0,1,2,0]{0};",
            "spectral layer must be in 0..2",
        ),
        (
            "show plumbPage[P,2,0,1,1,-1]{0};",
            "expected a nonnegative decimal integer",
        ),
        (
            "plumbSpectral[Odd,2,0]{1};",
            "requires a self-conjugate characteristic class",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{declarations} {query}")));
        assert!(error.contains(expected), "{query}\n{error}");
    }
}
