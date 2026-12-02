mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn a2_and_odd_diagonal_have_exact_weights_and_discriminant_classes() {
    assert_eq!(
        stdout(example("plumbing-forms")),
        concat!(
            "plumbForm[A2] = rank 2, det 3\n",
            "plumbClass[A2] = [0, 0] / 3, self-conjugate = yes\n",
            "plumbClass[A2] = [2, 1] / 3, self-conjugate = no\n",
            "plumbClass[A2] = [1, 2] / 3, self-conjugate = no\n",
            "plumbClass[A2] = [2, 1] / 3, self-conjugate = no\n",
            "RVCycloQ(1){[2] / 1}\n",
            "RVCycloQ(1){[-8] / 3}\n",
            "plumbForm[Odd] = rank 1, det 3\n",
            "plumbClass[Odd] = [2] / 3, self-conjugate = no\n",
            "plumbClass[Odd] = [0] / 3, self-conjugate = yes\n",
            "RVCycloQ(1){[2] / 1}\n",
            "RVCycloQ(1){[-1] / 3}\n",
        )
    );
}

#[test]
fn conjugation_uses_the_characteristic_torsor_and_detects_two_torsion() {
    let program = r"
        plumbing Mixed{-3,-2}{{1,0}};
        plumbForm[Mixed];
        plumbClass[Mixed]{-3,-2};
        plumbClass[Mixed]{3,2};
        plumbClass[Mixed]{1,-2};
        plumbing D4{-2,-2,-2,-2}{{0,1},{0,2},{0,3}};
        plumbForm[D4];
        plumbClass[D4]{0,2,0,0};
        let square = plumbSquare[D4]{0,2,0,0};
        let weight = plumbWeight[D4]{0,2,0,0}{1,1,1,1};
        assert weight == zero[RVCycloQ(1)];
        assert add(neg(square), weight) == rvCycloRat[1](rvCycloScale[4](rvCyclo[1,0]));
    ";
    assert_eq!(
        stdout(interpret(program)),
        concat!(
            "plumbForm[Mixed] = rank 2, det 5\n",
            "plumbClass[Mixed] = [0, 0] / 5, self-conjugate = no\n",
            "plumbClass[Mixed] = [3, 4] / 5, self-conjugate = no\n",
            "plumbClass[Mixed] = [4, 2] / 5, self-conjugate = yes\n",
            "plumbForm[D4] = rank 4, det 4\n",
            "plumbClass[D4] = [0, 0, 2, 2] / 4, self-conjugate = yes\n",
        )
    );
}

#[test]
fn negative_definiteness_and_tree_structure_are_checked() {
    for (program, expected) in [
        ("plumbing P{}{};", "between 1 and 16 vertices"),
        ("plumbing P{-1,-1}{{0,1}};", "not negative definite"),
        (
            "plumbing P{-1,-1,-1}{{0,1},{1,2}};",
            "not negative definite",
        ),
        ("plumbing P{0}{};", "negative weight at vertex 0"),
        ("plumbing P{-2,-2}{{0,2}};", "outside 0..2"),
        ("plumbing P{-2,-2}{{0,0}};", "loop at vertex 0"),
        (
            "plumbing P{-2,-2,-2}{{0,1},{1,0}};",
            "duplicate edge between vertices 1 and 0",
        ),
        ("plumbing P{-2,-2}{};", "edges must form a connected tree"),
        (
            "plumbing P{-2,-2,-2}{{0,1},{1,2},{2,0}};",
            "edges must form a connected tree",
        ),
        (
            "plumbing P{-2,-2,-2,-2}{{0,1},{1,2},{2,0}};",
            "edges must form a connected tree",
        ),
        (
            "plumbing P{-2}{}; plumbing P{-3}{};",
            "plumbing 'P' is already defined",
        ),
        ("plumbForm[P];", "unknown plumbing 'P'"),
    ] {
        let error = diagnostic(interpret(program));
        assert!(error.contains(expected), "{program}\n{error}");
    }

    let weights = vec!["-2"; 16].join(",");
    let edges = (0..15)
        .map(|i| format!("{{{i},{}}}", i + 1))
        .collect::<Vec<_>>()
        .join(",");
    let program = format!("plumbing P{{{weights}}}{{{edges}}}; plumbForm[P];");
    assert_eq!(
        stdout(interpret(&program)),
        "plumbForm[P] = rank 16, det 17\n"
    );
    let program = format!("plumbing P{{{weights},-2}}{{}};");
    assert!(diagnostic(interpret(&program)).contains("limit of 16 entries"));
}

#[test]
fn characteristic_parity_lengths_and_integer_ranges_are_checked() {
    for (program, expected) in [
        ("plumbClass[P]{0};", "not characteristic at vertex 0"),
        ("show plumbSquare[P]{0};", "not characteristic at vertex 0"),
        (
            "show plumbWeight[P]{0}{1};",
            "not characteristic at vertex 0",
        ),
        (
            "plumbClass[P]{1,-1};",
            "characteristic vector has length 2, expected 1",
        ),
        (
            "show plumbWeight[P]{1}{};",
            "lattice vector has length 0, expected 1",
        ),
        (
            "show plumbSquare[P]{170141183460469231731687303715884105728};",
            "characteristic vector exceeds the signed i128 range",
        ),
        (
            "show plumbSquare[P]{170141183460469231731687303715884105727};",
            "arithmetic exceeds the signed i128 range",
        ),
        (
            "show plumbWeight[P]{1}{170141183460469231731687303715884105727};",
            "arithmetic exceeds the signed i128 range",
        ),
        (
            "plumbing Q{-170141183460469231731687303715884105728}{};",
            "arithmetic exceeds the signed i128 range",
        ),
        (
            "plumbing Q{-170141183460469231731687303715884105727,-2}{{0,1}};",
            "arithmetic exceeds the signed i128 range",
        ),
    ] {
        let error = diagnostic(interpret(&format!("plumbing P{{-3}}{{}}; {program}")));
        assert!(error.contains(expected), "{program}\n{error}");
    }
}

#[test]
fn wide_intermediates_allow_results_within_the_signed_range() {
    let program = r"
        plumbing W{-2}{};
        show plumbWeight[W]{0}{9223372036854775808};
        show plumbWeight[W]{-170141183460469231731687303715884105728}{-1};
        plumbClass[W]{-170141183460469231731687303715884105728};
        plumbing S{-170141183460469231731687303715884105727}{};
        show plumbSquare[S]{170141183460469231731687303715884105727};
        plumbing F{-170141183460469231731687303715884105727,-1}{{0,1}};
        plumbForm[F];
        show plumbSquare[F]{1,-1};
    ";
    assert_eq!(
        stdout(interpret(program)),
        concat!(
            "RVCycloQ(1){[85070591730234615865843651857942052864] / 1}\n",
            "RVCycloQ(1){[-85070591730234615865843651857942052863] / 1}\n",
            "plumbClass[W] = [1] / 2, self-conjugate = yes\n",
            "RVCycloQ(1){[-170141183460469231731687303715884105727] / 1}\n",
            "plumbForm[F] = rank 2, det 170141183460469231731687303715884105726\n",
            "RVCycloQ(1){[-1] / 1}\n",
        )
    );
}
