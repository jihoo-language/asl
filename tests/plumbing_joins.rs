mod common;

use common::{diagnostic, example, interpret, stdout};

const STAR: &str = "plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};";
const D7: &str = "plumbJoinDifferentialRank[Ell,7,8,0,7,0,0]{0,0,0,0,1}";

#[test]
fn the_antipodal_join_has_one_seventh_differential() {
    assert_eq!(
        stdout(example("plumbing-joins")),
        concat!(
            "plumbJoinSpectral[Ell,7,8,0] = differentials [d7 (0,0) -> (7,6) rank 1], ",
            "E_infty total dimensions [(-7, 1), (-6, 1), (-5, 1), (-4, 1), (-3, 1), (-2, 1), (-1, 1), (0, 1), (1, 1), (2, 1), (3, 1), (4, 1), (5, 1), (6, 1)]\n",
            "RVCycloQ(1){[1] / 1}\n",
            "plumbJoinSpectral[Interval,2,4,0] = differentials [], E_infty total dimensions [(-3, 1), (-2, 1), (-1, 1), (0, 1)]\n",
            "plumbJoinSpectral[Ell,2,3,-1] = differentials [], E_infty total dimensions []\n",
        )
    );
}

#[test]
fn invalid_grades_and_large_join_sizes_report_diagnostics() {
    for (query, message) in [
        (
            "plumbJoinSpectral[P,0,1,0]{0};",
            "requires at least one copy",
        ),
        (
            "plumbJoinSpectral[P,1,0,0]{0};",
            "requires at least one u layer",
        ),
        (
            "show plumbJoinPage[P,1,1,0,0,0,0]{0};",
            "spectral page must be at least one",
        ),
        (
            "show plumbJoinDifferentialRank[P,1,2,0,1,2,0]{0};",
            "spectral layer must be in 0..2",
        ),
        (
            "plumbJoinSpectral[P,1000000000,1,0]{0};",
            "exceeds the cellular storage limit",
        ),
        (
            "plumbJoinSpectral[P,1,1000000000,0]{0};",
            "exceeds the layered generator storage limit",
        ),
        (
            "plumbJoinSpectral[Ell,8,9,0]{0,0,0,0,1};",
            "barcode reduction exceeds the storage limit",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{STAR} plumbing P{{-2}}{{}}; {query}")));
        assert!(error.contains(message), "{query}\n{error}");
    }

    assert_eq!(
        stdout(interpret(
            "plumbing P{-2}{}; show plumbJoinPage[P,1000000000,1000000000,-1,1,0,0]{0};"
        )),
        "RVCycloQ(1){[] / 1}\n"
    );
}

#[test]
fn join_computation_uses_a_budget_per_statement() {
    let shows = format!("show {D7};\n").repeat(7);
    assert_eq!(
        stdout(interpret(&format!("{STAR}\n{shows}"))),
        "RVCycloQ(1){[1] / 1}\n".repeat(7)
    );

    let mut sum = D7.to_owned();
    for _ in 1..7 {
        sum = format!("add({D7}, {sum})");
    }
    let error = diagnostic(interpret(&format!("{STAR} show {sum};")));
    assert!(
        error.contains("statement exceeds the computation limit"),
        "{error}"
    );
}
