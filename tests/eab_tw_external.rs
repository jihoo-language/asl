mod common;

use common::{diagnostic, example, interpret, stdout};

const RANK_ZERO: &str = r"
    let one = eabZTerm[[],0,1]{};
    eabTwisted A[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,6]{})};
    eabTwisted B[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,10]{})};
    eabTwExternal T(A,B);
";

#[test]
fn native_external_products_and_tor_lifts_have_checked_signed_witnesses() {
    let output = stdout(example("elementary-abelian-twisted-external"));
    assert!(output.contains("eabTwKunneth[Tensor, 1, 0] = target twist 0, free rank 0, torsion [2], images [Tor (1, 1, 0, 0) order 2"));
    assert!(output.contains("eabTwKunneth[Tensor, 2, 0] = target twist 0, free rank 0, torsion [2], images [tensor (1, 1, 0, 0) order 2"));
    assert!(
        output.contains("eabTwKunneth[Mixed, 1, 0] = target twist 0, free rank 0, torsion [2, 10]")
    );
    assert!(output.contains("EAbTwCochain(Tensor, 1, 0){1: [(3, [])], 2: [(5, [])]}"));
    assert!(output.contains("EAbTwCochain(Tensor, 0, 0){3: [(1, [])]}"));
    assert!(output.contains("EAbTwCochain(Signed, 2, 0){0: [(-1, [0, 1])]}"));
    assert_eq!(output.matches("Smith map isomorphism verified").count(), 3);
}

#[test]
fn grades_indices_overlaps_and_incorrect_primitives_are_checked() {
    for (source, expected) in [
        ("eabTwExternal T(A,B);", "already defined"),
        ("eabTwKunneth[A,1,0];", "unknown external twisted complex"),
        ("eabTwKunneth[T,1,1];", "mask 1"),
        ("show eabTwCross[T](zero[EAbTwCochain(B,1,0)],zero[EAbTwCochain(A,1,0)]);",
            "expected factor 'A'"),
        ("show eabTwCross[T](zero[EAbTwCochain(A,1,0)],eabTwGen[B,1,0,0]);",
            "requires two twisted cochains or two twisted classes"),
        ("show eabTwTorClass[T,0,1,0,0,0];", "requires positive degrees"),
        ("show eabTwTorPrimitive[T,1,1,0,1,0];", "indices must be torsion generators"),
        ("show eabTwTorCycle[T,1,1,0,0,0](zero[EAbTwCochain(A,0,0)],zero[EAbTwCochain(B,0,0)]);",
            "supplied Tor primitive has the wrong differential"),
        ("show eabTwTorCycle[T,1,1,0,0,0](zero[EAbTwCochain(B,0,0)],zero[EAbTwCochain(A,0,0)]);",
            "eabTwTorCycle"),
        ("eabTwisted U[1,4]{(0,0)}{}; eabTwisted V[4,8]{(0,0)}{}; eabTwExternal W(U,V);",
            "disjoint selected variable labels"),
        ("eabTwisted U[1]{(0,0)}{}; eabTwisted V[2]{(0,0)}{}; eabTwExternal W(U,V); eabTwKunneth[W,256,0];",
            "Künneth degree splits exceed the work limit"),
    ] {
        let error = diagnostic(interpret(&format!("{RANK_ZERO} {source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let slots = vec!["(0,0)"; 9].join(",");
    let source = format!("eabTwisted Wide[]{{{slots}}}{{}}; eabTwExternal TooBig(Wide,Wide);");
    let error = diagnostic(interpret(&source));
    assert!(error.contains("at most 64 product summands"), "{error}");

    let zero = "zero[EAbTwCochain(A,1,0)]";
    let deep = format!(
        "{}{}{}",
        "eabTwCross[T](".repeat(300),
        zero,
        format!(",{zero})").repeat(300)
    );
    let error = diagnostic(interpret(&format!("{RANK_ZERO} show {deep};")));
    assert!(error.contains("nest") || error.contains("depth"), "{error}");
}

#[test]
fn coprime_and_free_mixed_groups_keep_native_generator_indices() {
    let output = stdout(interpret(
        r"
        let one = eabZTerm[[],0,1]{};
        eabTwisted A[]{(1,0),(0,0),(1,0)}{(0,1,eabZTerm[[],0,4]{})};
        eabTwisted B[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,9]{})};
        eabTwExternal T(A,B);
        eabTwKunneth[T,1,0];
        eabTwKunneth[T,2,0];
        let z = eabTwTorCycle[T,1,1,0,1,0];
        assert eabTwClass(z) == zero[EAbTwH(T,1,0)];
        assert eabTwD(eabTwTorPrimitive[T,1,1,0,1,0]) == z;
        show z;
    ",
    ));
    assert!(output.contains("eabTwKunneth[T, 1, 0] = target twist 0, free rank 0, torsion []"));
    assert!(output.contains("eabTwKunneth[T, 2, 0] = target twist 0, free rank 0, torsion [9], images [tensor (1, 1, 0, 0) order 9"));
}

#[test]
fn an_even_first_degree_sets_the_cycle_and_order_primitive_signs() {
    let output = stdout(interpret(
        r"
        eabTwisted A[]{(2,0),(1,0)}{(0,1,eabZTerm[[],0,6]{})};
        eabTwisted B[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,10]{})};
        eabTwExternal T(A,B);
        let z = eabTwTorCycle[T,2,1,0,0,0];
        let w = eabTwTorPrimitive[T,2,1,0,0,0];
        assert z == add(eabTwEmbed[T,2,0,1](eabZTerm[[],0,-3]{}),eabTwEmbed[T,2,0,2](eabZTerm[[],0,5]{}));
        assert w == eabTwEmbed[T,1,0,3](eabZTerm[[],0,-1]{});
        assert eabTwD(w) == add(z,z);
        eabTwKunneth[T,2,0];
    ",
    ));
    assert!(output.contains("Tor (2, 1, 0, 0) order 2"));
}

#[test]
fn fitting_tor_outputs_preserve_wide_order_and_primitive_difference_checks() {
    let min = i128::MIN;
    let step = min / 3 - 1;
    for (incidence, first, second) in [("", 1, min), (",(0,2,eabZTerm[[],0,-6]{})", min, step)] {
        let output = stdout(interpret(&format!(
            r"
            eabTwisted A[]{{(1,0),(0,0),(0,0)}}{{(0,1,eabZTerm[[],0,2]{{}}){incidence}}};
            eabTwisted B[]{{(1,0),(0,0)}}{{(0,1,eabZTerm[[],0,2]{{}})}};
            eabTwExternal T(A,B);
            let a = add(eabTwEmbed[A,0,0,1](eabZTerm[[],0,{first}]{{}}),eabTwEmbed[A,0,0,2](eabZTerm[[],0,{second}]{{}}));
            let b = eabTwEmbed[B,0,0,1](eabZTerm[[],0,1]{{}});
            let z = eabTwTorCycle[T,1,1,0,0,0](a,b);
            let w = eabTwTorPrimitive[T,1,1,0,0,0](a,b);
            let c = eabTwTorClass[T,1,1,0,0,0](a,b);
            assert z == add(eabTwEmbed[T,1,0,1](eabZTerm[[],0,1]{{}}),add(
                eabTwEmbed[T,1,0,2](eabZTerm[[],0,{first}]{{}}),eabTwEmbed[T,1,0,4](eabZTerm[[],0,{second}]{{}})));
            assert w == add(eabTwEmbed[T,0,0,3](eabZTerm[[],0,{first}]{{}}),eabTwEmbed[T,0,0,5](eabZTerm[[],0,{second}]{{}}));
            assert eabTwClass(z) == c;
            assert add(c,c) == zero[EAbTwH(T,1,0)];
            show c;
            "
        )));
        assert!(output.starts_with("EAbTwH(T, 1, 0)"));
        assert!(!output.trim_end().ends_with("{}"), "{output}");
    }

    let error = diagnostic(interpret(&format!(
        r"
        {RANK_ZERO}
        eabTwisted X[]{{(1,0),(0,0),(0,0)}}{{(0,1,eabZTerm[[],0,2]{{}})}};
        eabTwExternal Y(X,X);
        let a = add(eabTwEmbed[X,0,0,1](eabZTerm[[],0,1]{{}}),eabTwEmbed[X,0,0,2](eabZTerm[[],0,{}]{{}}));
        show eabTwTorPrimitive[Y,1,1,0,0,0](a,a);
        ",
        i128::MAX
    )));
    assert!(
        error.contains("range") || error.contains("arithmetic"),
        "{error}"
    );
}

#[test]
fn cross_leibniz_accepts_fitting_products_when_the_boundaries_are_wide() {
    let declarations = r"
        eabTwisted K[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,2]{})};
        eabTwisted Unit[]{(0,0)}{};
        eabTwisted Odd[]{(1,0)}{};
        eabTwExternal Left(K,Unit);
        eabTwExternal Right(Odd,K);
        let x = eabTwEmbed[K,0,0,1](eabZTerm[[],0,-170141183460469231731687303715884105728]{});
        let unit = eabTwEmbed[Unit,0,0,0](eabZTerm[[],0,1]{});
        let odd = eabTwEmbed[Odd,1,0,0](eabZTerm[[],0,1]{});
    ";
    let output = stdout(interpret(&format!(
        r"
        {declarations}
        assert eabTwCross[Left](x,unit) == eabTwEmbed[Left,0,0,1](eabZTerm[[],0,-170141183460469231731687303715884105728]{{}});
        assert eabTwCross[Right](odd,x) == eabTwEmbed[Right,1,0,1](eabZTerm[[],0,-170141183460469231731687303715884105728]{{}});
        assert eabTwCross[Left](x,zero[EAbTwCochain(Unit,0,0)]) == zero[EAbTwCochain(Left,0,0)];
        assert eabTwCross[Right](zero[EAbTwCochain(Odd,1,0)],x) == zero[EAbTwCochain(Right,1,0)];
        "
    )));
    assert!(output.is_empty());
    let failure = diagnostic(interpret(&format!(
        "{declarations} show eabTwCross[Left](x,neg(unit));"
    )));
    assert!(failure.contains("signed i128 range"), "{failure}");
}
