mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn rank_one_classes_block_compatibility_and_frobenius_are_exact() {
    assert_eq!(
        stdout(example("rv-singer-domain")),
        concat!(
            "Singer(0, 0){g0}\n",
            "Singer(2, 3){g0}\n",
            "Ext(2, 5){g0}\n",
            "Singer(2, 8){g0}\n",
        )
    );
    let program = r"
        let h0 = singerGen[1,0,0];
        let h1 = singerGen[1,1,0];
        let h2 = singerGen[1,3,0];
        assert singerImage(h0) == extClass(cword{[1]});
        assert singerImage(h1) == extClass(cword{[2]});
        assert singerImage(h2) == extClass(cword{[4]});
        let triple = singerProduct(h0, singerProduct(h0,h2));
        assert triple == singerProduct(singerProduct(h0,h0), h2);
        assert triple == singerGen[3,3,0];
        assert singerImage(triple) == yoneda(singerImage(h0), yoneda(singerImage(h0), singerImage(h2)));
        assert singerProduct(h0,add(h2,h2)) == add(singerProduct(h0,h2),singerProduct(h0,h2));
        assert singerProduct(add(h2,h2),h0) == add(singerProduct(h2,h0),singerProduct(h2,h0));
    ";
    assert_eq!(stdout(interpret(program)), "");
}

#[test]
fn independent_basis_vectors_and_runtime_arguments_enumerate() {
    let program = r"
        let id = singerGen[0,0,0];
        let a = singerGen[4,18,0];
        let b = singerGen[4,18,1];
        let ab = add(a,b);
        assert neg(ab) == ab;
        assert singerProduct(ab,id) == add(singerProduct(a,id),singerProduct(b,id));
        assert singerProduct(id,ab) == ab;
        assert singerCobar(ab) == add(singerCobar(a),singerCobar(b));
        show ab;
        card (\x : Singer(4,18) => S.hi);
        card (\x : Singer(0,5) => S.hi);

        let h0 = singerGen[1,0,0];
        let z = zero[Singer(1,0)];
        let ah0 = singerProduct(a,h0);
        let bh0 = singerProduct(b,h0);
        assert ah0 == singerGen[5,18,0];
        assert bh0 == zero[Singer(5,18)];
        assert singerProduct(ab,h0) == add(ah0,bh0);
        assert singerProduct(h0,ab) == add(ah0,bh0);
        let cycle = \x : Singer(1,0) => singerCobar(x);
        let image = \x : Singer(1,0) => singerImage(x);
        let twist = \x : Singer(1,0) => singerSq0(x);
        assert cycle(h0) == cword{[1]};
        assert cycle(z) == zero[Cobar(1,1)];
        assert image(h0) == extClass(cword{[1]});
        assert image(z) == zero[Ext(1,1)];
        assert twist(h0) == singerGen[1,1,0];
        assert twist(z) == zero[Singer(1,1)];
        assert singerSq0(id) == id;
        assert singerSq0(zero[Singer(0,5)]) == zero[Singer(0,10)];
        assert singerImage(id) == extClass(cword{});
        assert singerCobar(zero[Singer(0,5)]) == zero[Cobar(0,5)];

        space Bits { low, high };
        let fromBits = tab Bits -> Singer(1,0) { low => z, high => h0 };
        assert fromBits(Bits.high) == h0;
        assert fromBits(Bits.low) == z;
    ";
    assert_eq!(
        stdout(interpret(program)),
        "Singer(4, 18){g0 + g1}\ncard = 4 / 4\ncard = 1 / 1\n"
    );
}

#[test]
fn invalid_singer_grades_indices_and_operand_types_are_diagnosed() {
    for (source, expected) in [
        ("show singerGen[0,1,0];", "Singer(0, 1) of rank 0"),
        ("show singerGen[1,3,1];", "Singer(1, 3) of rank 1"),
        (
            "show singerProduct(S.lo,singerGen[1,0,0]);",
            "singerProduct requires a Singer element",
        ),
        (
            "show singerCobar(zero[Ext(1,1)]);",
            "singerCobar requires a Singer element",
        ),
        (
            "show singerImage(cword{[1]});",
            "singerImage requires a Singer element",
        ),
        (
            "show singerSq0(S.hi);",
            "singerSq0 requires a Singer element",
        ),
        (
            "show add(singerGen[1,0,0],singerGen[1,1,0]);",
            "expected type Singer(1, 0)",
        ),
        ("show zero[Singer(65,0)];", "variable count is out of range"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let degree = usize::MAX;
    let source = format!("show zero[Singer(1,{degree})];");
    assert!(diagnostic(interpret(&source)).contains("degree is out of range"));
}
