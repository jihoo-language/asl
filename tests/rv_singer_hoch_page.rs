mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn the_rank_filtration_has_genuine_second_differentials_and_checked_representatives() {
    assert_eq!(
        stdout(example("rv-singer-hoch-page")),
        concat!(
            "singerHochPageDims[4,8,0,0,1,2] = dimension 6, differential rank 6\n",
            "singerHochPageDims[4,8,0,1,1,1] = dimension 4, differential rank 0\n",
            "singerHochPageDims[4,8,0,2,1,1] = dimension 4, differential rank 1\n",
            "singerHochPageDims[4,11,0,2,1,1] = dimension 4, differential rank 2\n",
            "SingerHoch(4, 8, 0, 1){g1 + g9}\n",
            "SingerHochPage(4, 8, 0, 2, 2, 3){g0}\n",
        )
    );
}

#[test]
fn the_page_operations_check_inputs_filtration_and_overflow() {
    let overflow = format!(
        "show singerHochPageD(zero[SingerHochPage(4,8,0,2,1,{})]);",
        usize::MAX
    );
    for (query, message) in [
        (
            "show singerHochPageD(zero[SingerHoch(4,8,0,1)]);",
            "a Singer Hochschild page class",
        ),
        (
            "show singerHochPageClass[1,1](zero[SingerHochPage(4,8,0,1,1,1)]);",
            "a Singer Hochschild cochain",
        ),
        ("show singerHochPageGen[4,8,0,2,1,5,0];", "rank 0"),
        (&overflow, "differential filtration is out of range"),
        (
            "show singerHochPageClass[0,2](singerHochPageLift(singerHochPageGen[4,8,0,0,1,1,0]));",
            "below the requested",
        ),
        (
            "show singerHochPageClass[1,2](singerHochPageLift(singerHochPageGen[4,8,0,0,1,2,0]));",
            "page cycle condition",
        ),
    ] {
        let error = diagnostic(interpret(query));
        assert!(error.contains(message), "{query}\n{error}");
    }
    assert_eq!(
        stdout(interpret("singerHochPageDims[4,8,0,2,1,5];")),
        "singerHochPageDims[4,8,0,2,1,5] = dimension 0, differential rank 0\n"
    );
}
