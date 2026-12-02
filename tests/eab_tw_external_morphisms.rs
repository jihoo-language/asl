mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn native_matrices_verify_leibniz_naturality_interchange_and_coherence() {
    let output = stdout(example("elementary-abelian-external-morphisms"));
    for line in [
        "EAbTwHom(PairCx, PairCx, 2, 0){(0, 0): [(6, [1, 1])]}",
        "EAbTwHom(ShiftPairSource, ShiftPairTarget, -1, 1)",
        "EAbTwHom(ThreeBoth, ThreeBoth, 4, 0){(8, 0): [(-1, [0])]}",
    ] {
        assert!(output.contains(line), "{output}");
    }
}

#[test]
fn factor_identity_map_types_and_signed_grades_are_checked() {
    let setup = r#"
        eabTwisted Uno[2]{(0,0)}{};
        eabTwisted Alias[2]{(0,0)}{};
        eabTwisted Dos[7]{(0,0)}{};
        eabTwisted Tres[9]{(0,0)}{};
        eabTwExternal Main(Uno,Dos);
        eabTwExternal Wrong(Dos,Alias);
        eabTwExternal Inner(Uno,Tres);
        eabTwExternal LeftShape(Main,Tres);
        eabTwExternal BadShape(Dos,Inner);
    "#;
    for (query, expected) in [
        (
            "eabTwHomExternal[Main,Main](eabTwHomId[Alias],eabTwHomId[Dos])",
            "ordered factors of the declared products",
        ),
        (
            "eabTwHomExternal[Uno,Main](eabTwHomId[Uno],eabTwHomId[Dos])",
            "unknown external twisted complex",
        ),
        (
            "eabTwHomExternal[Main,Main](eabTwExtClass(eabTwHomId[Uno]),eabTwHomId[Dos])",
            "EAbTwHom cochain",
        ),
        (
            "eabTwHomExternal[Main,Main](zero[EAbTwHom(Uno,Uno,170141183460469231731687303715884105727,0)],zero[EAbTwHom(Dos,Dos,1,0)])",
            "total morphism degree overflow",
        ),
        (
            "eabTwHomBraid[Main,Wrong]",
            "same declared factors in reverse order",
        ),
        (
            "eabTwHomAssociate[LeftShape,BadShape]",
            "with the same declared factors",
        ),
        (
            "eabTwHomAssociateInverse[BadShape,LeftShape]",
            "with the same declared factors",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{setup} show {query};")));
        assert!(error.contains(expected), "{query}\n{error}");
    }
}

#[test]
fn wide_coefficients_and_actual_composition_cancellation() {
    let code = r#"
        let one = eabZTerm[[],0,1]{};
        let two = eabZTerm[[],0,2]{};
        let huge = eabZTerm[[],0,170141183460469231731687303715884105727]{};
        let minimum = eabZTerm[[],0,-170141183460469231731687303715884105728]{};
        eabTwisted Input[]{(0,0)}{};
        eabTwisted Middle[]{(0,0),(0,0)}{};
        eabTwisted Output[]{(0,0)}{};
        eabTwisted Factor[3]{(0,0)}{};
        eabTwExternal InputBoth(Input,Factor);
        eabTwExternal MiddleBoth(Middle,Factor);
        eabTwExternal OutputBoth(Output,Factor);
        let f = add(eabTwHomEntry[Input,Middle,0,0,0,0](huge),
            eabTwHomEntry[Input,Middle,0,0,1,0](huge));
        let p = add(eabTwHomEntry[Middle,Output,0,0,0,0](two),
            eabTwHomEntry[Middle,Output,0,0,0,1](neg(two)));
        let first = eabTwHomExternal[InputBoth,MiddleBoth](f,eabTwHomId[Factor]);
        let second = eabTwHomExternal[MiddleBoth,OutputBoth](p,eabTwHomId[Factor]);
        assert eabTwHomCompose(first,second) == zero[EAbTwHom(InputBoth,OutputBoth,0,0)];
        assert eabTwHomCompose(first,second) == eabTwHomExternal[InputBoth,OutputBoth](
            eabTwHomCompose(f,p),eabTwHomId[Factor]);

        eabTwisted Up[]{(1,0)}{};
        eabTwisted Down[]{(0,0)}{};
        eabTwExternal TwiceUp(Up,Up);
        eabTwExternal UpDown(Up,Down);
        let h = eabTwHomEntry[Up,Up,0,0,0,0](minimum);
        let g = eabTwHomEntry[Up,Down,-1,0,0,0](neg(one));
        assert eabTwHomGet[0,0](eabTwHomExternal[TwiceUp,UpDown](h,g)) == minimum;
    "#;
    assert!(stdout(interpret(code)).is_empty());
    let error = diagnostic(interpret(&format!(
        "{code} show eabTwHomExternal[TwiceUp,UpDown](h,neg(g));"
    )));
    assert!(error.contains("i128"), "{error}");
}

#[test]
fn native_fiber_maps_empty_factors_and_values_inside_lambdas() {
    let code = r#"
        let one = eabZTerm[[],0,1]{};
        eabTwisted X[]{(0,0)}{};
        eabTwisted Y[]{(0,0)}{};
        eabTwisted Empty[]{ }{};
        eabTwisted Factor[3]{(1,0)}{};
        let identityMap = eabTwHomEntry[X,Y,0,0,0,0](one);
        eabTwFiber FiberCx(identityMap);
        eabTwExternal YBoth(Y,Factor);
        eabTwExternal FiberBoth(FiberCx,Factor);
        eabTwExternal EmptyLeft(Empty,Factor);
        eabTwExternal EmptyRight(Factor,Empty);
        let at = \z : S => eabTwFiberInclusion[FiberCx];
        let tensorAt = \z : S => eabTwHomExternal[YBoth,FiberBoth](at(z),eabTwHomId[Factor]);
        let incl = tensorAt(S.hi);
        assert eabTwHomD(incl) == zero[EAbTwHom(YBoth,FiberBoth,2,0)];
        assert eabTwHomGet[0,0](incl) == eabZTerm[[3],0,1]{0};
        assert eabTwHomBraid[EmptyLeft,EmptyRight] == zero[EAbTwHom(EmptyLeft,EmptyRight,0,0)];
    "#;
    assert!(stdout(interpret(code)).is_empty());
}

#[test]
fn monoidal_operations_respect_the_language_depth_limit() {
    let setup = r#"
        eabTwisted First[2]{(0,0)}{};
        eabTwisted Second[7]{(0,0)}{};
        eabTwExternal ProductCx(First,Second);
        eabTwExternal SwapCx(Second,First);
        let f = eabTwHomId[First];
        let g = eabTwHomId[Second];
    "#;
    let wrap = |terms, count| format!("{}{terms}{}", "neg(".repeat(count), ")".repeat(count));
    for (terms, depth) in [
        ("eabTwHomBraid[ProductCx,SwapCx]", 64),
        ("eabTwHomExternal[ProductCx,ProductCx](f,g)", 63),
    ] {
        let maximum = stdout(interpret(&format!("{setup} show {};", wrap(terms, depth))));
        assert!(maximum.contains("EAbTwHom("));
        let error = diagnostic(interpret(&format!(
            "{setup} show {};",
            wrap(terms, depth + 1)
        )));
        assert!(
            error.contains("syntax nesting exceeds 64 levels"),
            "{error}"
        );
    }
}
