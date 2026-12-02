mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn the_tower_compares_the_page_and_connecting_maps_with_actual_cochains() {
    assert_eq!(
        stdout(example("rv-singer-hoch-tower")),
        concat!(
            "singerHochTowerData = window (2,8) -> (3,8), shift 0, partial arity 1 [3], shell arity 2 [0], d2 at (3,2) [0]\n",
            "singerHochTowerData = window (3,6) -> (4,6), shift 1, partial arity 2 [0], shell arity 3 [1, 2], d1 at (4,3) [1, 2]\n",
            "SingerHoch(4, 6, 1, 2){g11 + g18}\n",
            "singerHochTowerData = window (3,11) -> (4,11), shift 0, partial arity 2 [], shell arity 3 [], d1 at (4,3) []\n",
            "SingerHoch(4, 11, 0, 2){g16 + g48}\n",
        )
    );
}

#[test]
fn the_tower_rejects_page_zero_wrong_types_and_invalid_cutoffs() {
    let overflow = format!(
        "show singerHochTowerWitness(zero[SingerHochPage(4,8,0,2,1,{})]);",
        usize::MAX
    );
    for (query, message) in [
        (
            "singerHochTowerData(S.hi);",
            "a Singer Hochschild page class",
        ),
        (
            "show singerHochTowerPartial(zero[SingerHoch(4,8,0,1)]);",
            "a Singer Hochschild page class",
        ),
        (
            "show singerHochTowerBoundary(zero[SingerHochPage(4,8,0,0,1,1)]);",
            "requires a positive page",
        ),
        (
            "singerHochTowerData(zero[SingerHochPage(4,8,0,2,1,3)]);",
            "requires 1 <= p+r <= R",
        ),
        (&overflow, "differential filtration is out of range"),
    ] {
        let error = diagnostic(interpret(query));
        assert!(error.contains(message), "{query}\n{error}");
    }
}
