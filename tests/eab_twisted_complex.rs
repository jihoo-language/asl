mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn the_cube_filler_and_nonbinary_torsion_are_native() {
    let output = stdout(example("elementary-abelian-twisted-complex"));
    for line in [
        "eabTwDims[CubeTwist, 0, 7] = free rank 1, torsion []",
        "eabTwDims[CubeTwist, 1, 7] = free rank 0, torsion []",
        "eabTwDims[CubeTwist, 2, 7] = free rank 0, torsion []",
        "eabTwDims[CubeTwist, 3, 7] = free rank 0, torsion []",
        "eabTwDims[FilledPair, 0, 1] = free rank 2, torsion []",
        "eabTwDims[FilledPair, 2, 1] = free rank 0, torsion []",
        "eabTwDims[Triple, 1, 0] = free rank 0, torsion [3]",
    ] {
        assert!(
            output.lines().any(|found| found == line),
            "missing {line}\n{output}"
        );
    }
    let sign = [-1, 1]
        .into_iter()
        .find(|&sign| {
            let terms: Vec<_> = [1, 2, 2, 4, 2, 4, 4, 8]
                .into_iter()
                .enumerate()
                .map(|(slot, i)| format!("{slot}: [({}, [0, 0, 0])]", sign * i))
                .collect();
            output.contains(&format!(
                "EAbTwCochain(CubeTwist, 0, 7){{{}}}",
                terms.join(", ")
            ))
        })
        .unwrap_or_else(|| panic!("missing cube generator\n{output}"));
    assert!(
        output.contains(&format!(
            "EAbCochain([0, 1, 2], 0, 0){{({}, [0, 0, 0])}}",
            sign * 8
        )),
        "{output}"
    );
    assert!(
        output.contains("eabTwWitness[Triple, 1, 0, 0] = order 3"),
        "{output}"
    );
    assert!(
        output.contains("D(primitive) = order * cocycle verified"),
        "{output}"
    );
}

#[test]
fn rejects_missing_curvature_and_invalid_entry_degrees_or_brands() {
    for (source, message) in [
        (
            r"let a = eabEulerZ[[0,1]]{1}; let b = eabEulerZ[[0,1]]{2};
            eabTwisted Broken[0,1]{(0,0),(0,1),(0,2),(0,3)}{(0,1,a),(0,2,b),(2,3,a)};",
            "Maurer–Cartan curvature at entry (0, 3), exponent [1, 1]",
        ),
        ("eabTwisted Fail[]{(1,0),(0,0)}{(1,0,eabZTerm[[],0,1]{})};", "row less than column"),
        ("eabTwisted Fail[]{(1,0),(0,0)}{(0,2,eabZTerm[[],0,1]{})};", "summand 2 is outside 0..2"),
        ("eabTwisted Fail[]{(2,0),(0,0)}{(0,1,eabZTerm[[],0,1]{})};", "negative cochain degree"),
        ("eabTwisted Fail[]{(-1,0)}{};", "expected"),
        ("eabTwisted Fail[0]{(0,2)}{};", "summand 0 has invalid character"),
        ("eabTwisted Fail[]{(1,0),(0,0)}{(0,1,eabZTerm[[2],0,1]{0})};", "requires EAbCochain([], 0, 0)"),
        ("eabTwisted Fail[1]{(0,0),(0,1)}{(0,1,eabZTerm[[1],0,1]{1})};", "requires EAbCochain([1], 1, 1)"),
        ("eabTwisted Fail[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,0]{}),(0,1,eabZTerm[[],0,0]{})};", "repeated twisted entry (0, 1)"),
        ("eabTwisted Same[]{}{}; eabTwisted Same[]{}{};", "already defined"),
        ("eabTwDims[Missing,0,0];", "unknown twisted complex"),
        ("eabTwisted Once[]{(1,0)}{}; show eabTwComponent[0](zero[EAbTwCochain(Once,0,0)]);", "negative internal degree"),
        ("eabTwisted Once[]{(0,0)}{}; show eabTwPrimitive(zero[EAbTwCochain(Once,0,0)]);", "requires positive total degree"),
        ("eabTwisted Once[]{(0,0)}{}; eabTwWitness[Once,0,0,0];", "witness requires a torsion generator"),
        ("eabTwisted First[]{}{}; eabTwisted Second[]{}{}; show add(zero[EAbTwH(First,0,0)],zero[EAbTwH(Second,0,0)]);", "EAbTwH"),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(message), "{source}\n{error}");
    }
    assert!(diagnostic(interpret(
        "eabTwisted Huge[0,1]{(0,0)}{}; eabTwDims[Huge,1000000,0];"
    ))
    .contains("exceeds the enumeration limit"));
    let overflow = format!(
        "eabTwisted Empty[]{{}}{{}}; eabTwDims[Empty,{},0];",
        usize::MAX,
    );
    assert!(diagnostic(interpret(&overflow)).contains("degree is out of range"));
    let slots = vec!["(0,0)"; 65].join(",");
    assert!(
        diagnostic(interpret(&format!("eabTwisted Huge[]{{{slots}}}{{}};")))
            .contains("at most 64 summands")
    );
}

#[test]
fn zero_cochains_and_finite_classes_enumerate_and_free_domains_are_rejected() {
    let source = r"
        eabTwisted Empty[]{}{};
        eabTwisted Shift[3]{(2,0)}{};
        assert (\x : EAbTwCochain(Shift,0,0) => x) == (\x : EAbTwCochain(Shift,0,0) => zero[EAbTwCochain(Shift,0,0)]);
        assert (\x : EAbTwH(Empty,0,0) => x) == (\x : EAbTwH(Empty,0,0) => zero[EAbTwH(Empty,0,0)]);
        eabTwDims[Shift,2,0];
        eabTwDims[Shift,3,1];
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "eabTwDims[Shift, 2, 0] = free rank 1, torsion []\n",
            "eabTwDims[Shift, 3, 1] = free rank 0, torsion [2]\n",
        )
    );
    for (source, error) in [
        (
            r"eabTwisted Once[]{(2,0)}{}; show \x : EAbTwH(Once,2,0) => x;",
            "with a free part",
        ),
        (
            r"eabTwisted Once[]{(0,0)}{}; show \x : EAbTwCochain(Once,0,0) => x;",
            "with a nonempty basis",
        ),
    ] {
        assert!(diagnostic(interpret(source)).contains(error));
    }
}

#[test]
fn differential_uses_the_full_syntax_depth() {
    let source = |depth: usize| {
        format!(
            "eabTwisted Empty[]{{}}{{}}; let seed = zero[EAbTwCochain(Empty,0,0)]; show {}seed{};",
            "eabTwD(".repeat(depth),
            ")".repeat(depth),
        )
    };
    assert_eq!(
        stdout(interpret(&source(64))),
        "EAbTwCochain(Empty, 64, 0){}\n"
    );
    assert!(diagnostic(interpret(&source(65))).contains("syntax nesting exceeds 64 levels"));
}

#[test]
fn mixed_radix_classes_are_found_in_nested_finite_domains() {
    let source = r"
        let two = eabZTerm[[],0,2]{};
        let four = eabZTerm[[],0,4]{};
        eabTwisted Digits[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,two),(1,3,four)};
        eabTwDims[Digits,1,0];
        let a = eabTwGen[Digits,1,0,0];
        let b = eabTwGen[Digits,1,0,1];
        let both = add(a,b);
        let id = \c : EAbTwH(Digits,1,0) => c;
        assert id(both) == both;
        let nested = \p : EAbTwH(Digits,1,0) * (EAbTwH(Digits,1,0) * S) => fst(snd(p));
        assert nested((b,(both,S.hi))) == both;
        assert nested((both,(add(a,add(b,b)),S.lo))) == add(a,add(b,b));
    ";
    assert_eq!(
        stdout(interpret(source)),
        "eabTwDims[Digits, 1, 0] = free rank 0, torsion [2, 4]\n"
    );
}
