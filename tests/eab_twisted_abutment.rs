mod common;

use common::{diagnostic, example, interpret, stdout};

const FIXTURE: &str = "
    let two = eabZTerm[[],0,2]{};
    let one = eabZTerm[[],0,1]{};
    eabTwisted C[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,two),(1,3,two),(0,3,one)};
    eabTwFiltration F(C){0,1,1,2};";

#[test]
fn filtered_pieces_recover_the_total_hidden_extensions_and_fills() {
    let output = stdout(example("elementary-abelian-filtration-abutment"));
    for text in [
        "eabTwAbutment[FS, 1, 0] = total free rank 0, torsion [2, 2]",
        "eabTwAbutment[FC, 1, 0] = total free rank 0, torsion [4]",
        "eabTwAbutment[FF, 1, 0] = total free rank 1, torsion []",
        "eabTwAbutment[FX, 1, 0] = total free rank 1, torsion [2]",
        "graded order 2, raw total order 4",
        "graded order 2, raw total order infinite",
        "graded order 8, raw total order 24",
        "residue moduli [4], residue {0: 2}, residue order 2",
        "corrected total order 8",
        "lift of graded order obstructed",
    ] {
        assert!(output.contains(text), "missing {text}\n{output}");
    }
    for line in output
        .lines()
        .filter(|line| line.starts_with("eabTwHiddenExtension"))
    {
        assert!(
            line.contains("comparison primitive") && line.ends_with("verified = yes"),
            "{line}"
        );
    }
}

#[test]
fn extreme_filtration_labels_and_maximal_page_use_saturated_cuts() {
    let source = format!(
        "{FIXTURE} eabTwFiltration Wide(C){{0,1,1,{}}}; eabTwAbutment[Wide,1,0];
         eabTwHiddenExtension(eabTwPageGen[Wide,{},1,1,0,0]);",
        usize::MAX,
        i128::MAX
    );
    let output = stdout(interpret(&source));
    assert!(
        output.contains(&format!("stable page E{}", usize::MAX as i128 + 1)),
        "{output}"
    );
    assert!(
        output.contains("graded order 2, raw total order 4"),
        "{output}"
    );
}

#[test]
fn only_certifiably_stable_classes_admit_extension_queries() {
    for (source, expected) in [
        (
            "eabTwHiddenExtension(eabTwPageGen[F,1,1,1,0,0]);",
            "requires a stabilized filtration page",
        ),
        (
            "show eabTwHiddenOrderNull(eabTwPageGen[F,3,1,1,0,0]);",
            "torsion class with zero residue",
        ),
        (
            "show eabTwHiddenExtension(one);",
            "requires an EAbTwPage class",
        ),
        ("eabTwAbutment[F,1,1];", "exceeds 0 selected variables"),
    ] {
        let err = diagnostic(interpret(&format!("{FIXTURE} {source}")));
        assert!(err.contains(expected), "{source}\n{err}");
    }
    let source = format!("{FIXTURE} eabTwHiddenExtension(zero[EAbTwPage(F,1,-1,1,0)]);");
    let output = stdout(interpret(&source));
    assert!(
        output.contains("graded order zero, raw total order zero"),
        "{output}"
    );
}

#[test]
fn named_hidden_lift_operations_preserve_the_64_level_limit() {
    let nested = |n| {
        let mut value = "x".to_owned();
        for i in 0..n {
            let name = if i % 2 == 0 {
                "eabTwHiddenLift"
            } else {
                "eabTwPageClass[F,3,1]"
            };
            value = format!("{name}({value})");
        }
        format!("{FIXTURE} let x = eabTwPageGen[F,3,1,1,0,0]; show {value};")
    };
    assert_eq!(
        stdout(interpret(&nested(64))),
        "EAbTwPage(F, 3, 1, 1, 0){t0=1}\n"
    );
    assert!(diagnostic(interpret(&nested(65))).contains("syntax nesting exceeds 64 levels"));
}

#[test]
fn typed_lifts_accept_all_mixed_digits_in_a_finite_page_domain() {
    let mut source = String::from(
        r"
        let two = eabZTerm[[],0,2]{};
        let four = eabZTerm[[],0,4]{};
        eabTwisted T[]{(1,0),(1,0),(0,0),(0,0),(0,0)}{(0,2,two),(1,3,four)};
        eabTwFiltration G(T){0,0,1,1,2};
        let z = zero[EAbTwPage(G,3,0,1,0)];
        let a = eabTwPageGen[G,3,0,1,0,0];
        let b = eabTwPageGen[G,3,0,1,0,1];
        let lift = \x : EAbTwPage(G,3,0,1,0) => eabTwHiddenExtension(x);
        let liftPair = \x : EAbTwPage(G,3,0,1,0) * S => (lift(fst(x)),snd(x));
        let b3 = add(b,add(b,b));
        assert lift(add(a,b3)) == add(lift(a),lift(b3));
        assert fst(liftPair((add(a,b3),S.hi))) == lift(add(a,b3));
        betti One -> EAbTwPage(G,3,0,1,0);
    ",
    );
    for a in ["z", "a"] {
        let mut value = a.to_owned();
        for _ in 0..4 {
            source.push_str(&format!(
                "assert fst(liftPair(({value},S.hi))) == eabTwHiddenExtension({value});\n",
            ));
            value = format!("add({value},b)");
        }
    }
    let result = stdout(interpret(&source));
    assert!(result.ends_with(" = [8]\n"), "{result}");
}
