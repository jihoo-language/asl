mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn actual_integral_page_operations_handle_torsion_and_all_euler_cube_columns() {
    let output = stdout(example("elementary-abelian-filtration-pages"));
    for expected in [
        "eabTwPageDims[F, 1, 0, 1, 0] = free rank 1, torsion []",
        "eabTwPageDims[F, 2, 0, 1, 0] = free rank 0, torsion [6]",
        "eabTwPageDims[F, 3, 0, 1, 0] = free rank 0, torsion [2]",
        "D [(0, [([], 2)])], target representative [(0, [([], 2)])], denominator comparison verified",
        "eabTwPageDims[G, 2, 2, 0, 0] = free rank 0, torsion []",
        "eabTwPageDims[Cube, 1, 2, 1, 7] = free rank 0, torsion [2, 2, 2]",
        "eabTwPageDims[Cube, 2, 1, 1, 7] = free rank 0, torsion [2]",
        "eabTwPageDims[Cube, 3, 0, 1, 7] = free rank 0, torsion [2]",
        "EAbTwPage(Cube, 1, 2, 1, 7){t0=1, t1=1, t2=1}",
        "EAbTwPage(Cube, 2, 1, 1, 7){t0=1}",
        "EAbTwPage(Cube, 3, 0, 1, 7){t0=1}",
    ] {
        assert!(output.contains(expected), "missing {expected:?} in {output}");
    }
    assert_eq!(
        output.matches("denominator comparison verified").count(),
        2,
        "{output}"
    );
}

#[test]
fn page_addresses_and_selected_cochains_have_checked_types_and_grades() {
    let setup = r#"
        let two = eabZTerm[[],0,2]{};
        eabTwisted A[]{(1,0),(0,0)}{(0,1,two)};
        eabTwisted B[]{(1,0),(0,0)}{(0,1,two)};
        eabTwFiltration F(A){0,2};
        let x = eabTwEmbed[A,0,0,1](two);
        let b = eabTwEmbed[B,0,0,1](two);
    "#;
    for (input, expected) in [
        ("eabTwPageDims[F,0,2,0,0];", "start at E1"),
        ("eabTwPageDims[F,-1,2,0,0];", "start at E1"),
        (
            "show eabTwPageClass[F,1,1](x);",
            "input lies above its column",
        ),
        ("show eabTwPageClass[F,3,2](x);", "class requires a cycle"),
        (
            "show eabTwPageClass[F,1,2](b);",
            "filtration's ambient complex",
        ),
        ("show eabTwPageGen[F,1,1,0,0,0];", "generator 0 is outside"),
        ("show eabTwPageD(x);", "an EAbTwPage class"),
        (
            "show eabTwPageD(zero[EAbTwPage(F,1,-170141183460469231731687303715884105728,0,0)]);",
            "differential column is out of range",
        ),
    ] {
        let actual = diagnostic(interpret(&format!("{setup}{input}")));
        assert!(actual.contains(expected), "{input}\n{actual}");
    }
    let output = stdout(interpret(&format!(
        "{setup}eabTwPageDims[F,170141183460469231731687303715884105727,0,1,0];"
    )));
    assert!(output.contains("free rank 0, torsion [2]"), "{output}");
}

#[test]
fn nested_page_differentials_accept_the_full_syntax_depth() {
    let source = |depth| {
        format!(
            concat!(
                "eabTwisted A[]{{(0,0)}}{{}}; eabTwFiltration F(A){{0}}; ",
                "let a=zero[EAbTwPage(F,1,0,0,0)]; show {}a{};",
            ),
            "eabTwPageD(".repeat(depth),
            ")".repeat(depth),
        )
    };
    assert_eq!(
        stdout(interpret(&source(64))),
        "EAbTwPage(F, 1, -64, 64, 0){}\n",
    );
    let failure = diagnostic(interpret(&source(65)));
    assert!(
        failure.contains("syntax nesting exceeds 64 levels"),
        "{failure}"
    );
}
