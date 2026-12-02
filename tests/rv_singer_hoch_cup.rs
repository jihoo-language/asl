mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn singer_hoch_cups_have_nonzero_classes_and_page_differentials() {
    assert_eq!(
        stdout(example("rv-singer-hoch-cup")),
        concat!(
            "SingerHH(3, 5, 0, 2){g0}\n",
            "SingerHH(4, 2, 1, 4){g0}\n",
            "SingerHochPage(3, 0, 0, 0, 3, 3){g0}\n",
            "SingerHochPage(3, 5, 0, 2, 2, 2){g0}\n",
        )
    );
}

#[test]
fn singer_hoch_cups_have_units_and_truncate_at_the_window() {
    let source = r"
        let c = singerHochGen[1,0,0,1,0];
        let u = singerHochGen[1,0,0,0,0];
        assert singerHochCup(u,c) == c;
        assert singerHochCup(c,u) == c;
        assert singerHochCup(c,c) == zero[SingerHoch(1,0,0,2)];
        let x = singerHHClass(c);
        assert singerHHCup(x,singerHHClass(u)) == x;
        let p = singerHochPageClass[2,1](c);
        let unitPage = singerHochPageClass[2,0](u);
        assert singerHochPageCup(unitPage,p) == p;
        assert singerHochPageCup(p,p) == zero[SingerHochPage(1,0,0,2,2,2)];
        let e = singerHochGen[0,0,0,0,0];
        assert singerHochCup(e,e) == e;
        assert singerHHCup(singerHHClass(e),singerHHClass(e)) == singerHHClass(e);
    ";
    assert_eq!(stdout(interpret(source)), "");
}

#[test]
fn singer_hoch_cups_reject_incompatible_types_and_overflow() {
    for (source, expected) in [
        (
            "singerHochCup(zero[SingerHoch(1,0,0,1)],zero[SingerHoch(1,1,0,1)])",
            "common Hochschild window",
        ),
        (
            "singerHHCup(zero[SingerHoch(1,0,0,1)],zero[SingerHH(1,0,0,1)])",
            "requires two Singer Hochschild classes",
        ),
        (
            "singerHochPageCup(zero[SingerHochPage(1,0,0,0,1,1)],zero[SingerHochPage(1,0,0,1,1,1)])",
            "requires the same page index",
        ),
    ] {
        let error = diagnostic(interpret(&format!("show {source};")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let source = format!(
        "show singerHochPageCup(zero[SingerHochPage(1,0,0,0,1,{})],zero[SingerHochPage(1,0,0,0,1,1)]);",
        usize::MAX,
    );
    assert!(diagnostic(interpret(&source)).contains("cup filtration is out of range"));
}
