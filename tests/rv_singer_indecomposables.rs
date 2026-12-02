mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn reports_indecomposable_dimensions_and_certifies_a_nonzero_primitive() {
    assert_eq!(
        stdout(example("rv-singer-indecomposables")),
        concat!(
            "singerIndecomposables[2,0] = domain=1, decomposable=1, indecomposable=0, ext=1, ext_decomposable=1, ext_indecomposable=0, image=0, kernel=0\n",
            "Singer(2, 0){0}\n",
            "singerIndecomposables[3,8] = domain=1, decomposable=0, indecomposable=1, ext=1, ext_decomposable=0, ext_indecomposable=1, image=1, kernel=0\n",
            "Singer(3, 8){g0}\n",
            "Cobar(1, 3){cword{[0, 1]}}\n",
        )
    );
}

#[test]
fn normal_is_linear_in_a_two_dimensional_domain_and_nulls_respect_order() {
    assert_eq!(
        stdout(interpret(
            r"
            let a = singerGen[4,18,0];
            let b = singerGen[4,18,1];
            let normal = \x : Singer(4,18) => singerIndecomposable(x);
            assert normal(add(a,b)) == add(normal(a),normal(b));
            assert normal(normal(a)) == normal(a);
            assert normal(zero[Singer(4,18)]) == zero[Singer(4,18)];
            let h0 = singerGen[1,0,0];
            let h1 = singerGen[1,1,0];
            let h0h1 = singerProduct(h0,h1);
            assert h0h1 == zero[Singer(2,1)];
            assert cobarD(singerProductNull(h0,h1)) == concat(singerCobar(h0),singerCobar(h1));
            assert singerProductNull(h1,singerGen[0,0,0]) == zero[Cobar(0,2)];
            "
        )),
        ""
    );
}

#[test]
fn positive_rank_types_and_split_work_are_checked() {
    let overflow = format!("singerIndecomposables[2,{}];", usize::MAX);
    for (source, expected) in [
        ("singerIndecomposables[0,0];", "require positive rank"),
        (
            "show singerIndecomposable(singerGen[0,0,0]);",
            "require positive rank",
        ),
        (
            "show singerProductNull(singerGen[0,0,0],singerGen[0,0,0]);",
            "requires positive total rank",
        ),
        (
            "show singerProductNull(zero[Ext(1,1)],singerGen[1,0,0]);",
            "a Singer element",
        ),
        (&overflow, "Singer transfer degree is out of range"),
        ("singerIndecomposables[2,25000000];", "computation limit"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}
