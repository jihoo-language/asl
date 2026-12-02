mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn singer_transfer_produces_milnor_cocycles_and_ext_classes() {
    assert_eq!(
        stdout(example("rv-singer-transfer")),
        concat!(
            "rvSingerData[[12],7] = domain 1, image 1, kernel 0, Ext rank 1\n",
            "rvSingerData[[2, 7],1] = domain 0, image 0, kernel 0, Ext rank 0\n",
            "rvSingerData[[2, 7],2] = domain 1, image 1, kernel 0, Ext rank 1\n",
            "rvSingerData[[1, 5, 8],8] = domain 1, image 1, kernel 0, Ext rank 1\n",
            "Ext(3, 11){g0}\n",
        )
    );
}

#[test]
fn singer_transfer_has_the_expected_types_at_rank_zero() {
    let source = r"
        assert rvSingerCobar[[],0,0] == cword{};
        assert rvSingerExt[[],0,0] == extClass(cword{});
        rvSingerData[[],0];
        rvSingerData[[],1];
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "rvSingerData[[],0] = domain 1, image 1, kernel 0, Ext rank 1\n",
            "rvSingerData[[],1] = domain 0, image 0, kernel 0, Ext rank 0\n",
        )
    );
}

#[test]
fn singer_transfer_rejects_invalid_indices_and_grades() {
    for (source, expected) in [
        (
            "show rvSingerCobar[[2,7],1,0];",
            "basis index 0 is outside 0..0",
        ),
        (
            "show rvSingerExt[[2,7],2,1];",
            "basis index 1 is outside 0..1",
        ),
        ("rvSingerData[[7,2],2];", "must be strictly increasing"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let source = format!("rvSingerData[[2],{}];", usize::MAX);
    assert!(diagnostic(interpret(&source)).contains("Singer transfer degree is out of range"));
}
