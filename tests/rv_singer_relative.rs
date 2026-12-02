mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn nested_windows_certify_exactness_and_solve_explicit_extensions() {
    assert_eq!(
        stdout(example("rv-singer-relative")),
        concat!(
            "singerHHWindowData[1,3,2,3,0,1] = small 3, large 3, relative next 1, restriction 3, connecting 0, exact yes\n",
            "SingerHoch(2, 3, 0, 1){g0 + g5}\n",
            "singerHHWindowData[3,6,4,6,1,2] = small 1, large 0, relative next 3, restriction 0, connecting 1, exact yes\n",
            "SingerRelHH(3, 6, 4, 6, 1, 3){g1 + g2}\n",
            "singerHHWindowData[3,6,4,6,1,3] = small 3, large 4, relative next 2, restriction 2, connecting 1, exact yes\n",
            "singerHHWindowData[1,6,2,6,0,1] = small 3, large 3, relative next 1, restriction 3, connecting 0, exact yes\n",
            "singerHHWindowData[1,6,3,6,0,1] = small 3, large 2, relative next 2, restriction 2, connecting 1, exact yes\n",
            "singerHHWindowData[2,0,2,3,0,1] = small 1, large 3, relative next 1, restriction 1, connecting 0, exact yes\n",
            "singerHHWindowData[2,0,2,0,0,1] = small 1, large 1, relative next 0, restriction 1, connecting 0, exact yes\n",
            "singerHHWindowData[0,0,2,0,0,0] = small 1, large 1, relative next 1, restriction 1, connecting 0, exact yes\n",
        )
    );
}

#[test]
fn nested_windows_reject_nonextensions_and_bad_relative_inputs() {
    for (program, expected) in [
        (
            "show singerHHExtend[4,6](singerHHGen[3,6,1,2,0]);",
            "nonzero relative obstruction coordinates [1, 2]",
        ),
        (
            "show singerHHExtendCochain[4,6](singerHHGen[3,6,1,2,0]);",
            "nonzero relative obstruction coordinates [1, 2]",
        ),
        (
            "singerHHWindowData[4,6,3,6,1,2];",
            "Singer Hochschild windows must be nested in rank and stem",
        ),
        (
            "show singerHochRestrict[2,4](zero[SingerHoch(2,3,0,1)]);",
            "Singer Hochschild windows must be nested in rank and stem",
        ),
        (
            "show singerRelHHClass[1,0](singerHochGen[2,0,0,1,0]);",
            "singerRelHHClass requires support outside the smaller window",
        ),
        (
            "show singerRelHHClass[1,0](singerHochGen[2,0,0,1,1]);",
            "singerRelHHClass requires a relative Hochschild cocycle",
        ),
        (
            "show singerHHConnect[2,0](singerHochGen[1,0,0,1,0]);",
            "singerHHConnect requires a Singer Hochschild class",
        ),
        (
            "show singerHochZeroExtend[2,0](singerHHGen[1,0,0,1,0]);",
            "singerHochZeroExtend requires a Singer Hochschild cochain",
        ),
        (
            "show singerRelHHRep(singerHHGen[1,0,0,1,0]);",
            "singerRelHHRep requires a Singer relative Hochschild class",
        ),
    ] {
        let error = diagnostic(interpret(program));
        assert!(error.contains(expected), "{program}\n{error}");
    }
}
