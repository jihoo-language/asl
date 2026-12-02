mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn exact_sublevels_include_boundary_vertices_and_all_minimizers() {
    assert_eq!(
        stdout(example("plumbing-sublevels")),
        concat!(
            "plumbSublevel[A2,1] = vertices 7, min 0, minimizers 1\n",
            "plumbSublevel[A2,0] = vertices 3, min 0, minimizers 3\n",
            "RVCycloQ(1){[-1] / 6}\n",
            "plumbSublevel[Odd,-4] = vertices 0, min none, minimizers 0\n",
            "plumbSublevel[Odd,-3] = vertices 2, min -3, minimizers 2\n",
            "RVCycloQ(1){[-1] / 2}\n",
            "plumbSublevel[E8,1] = vertices 241, min 0, minimizers 1\n",
            "RVCycloQ(1){[2] / 1}\n",
        )
    );
}

#[test]
fn continuous_sublevel_can_have_no_integer_vertices() {
    let source = r"
        plumbing P{-9}{};
        plumbSublevel[P,-1]{9};
        plumbSublevel[P,0]{9};
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "plumbSublevel[P,-1] = vertices 0, min none, minimizers 0\n",
            "plumbSublevel[P,0] = vertices 2, min 0, minimizers 2\n",
        )
    );
}

#[test]
fn correction_is_invariant_under_large_characteristic_translations() {
    let source = r"
        plumbing A2{-2,-2}{{0,1}};
        let base = plumbCorrection[A2]{2,0};
        assert base == plumbCorrection[A2]{-5192296858534827628530496329220094,2596148429267413814265248164610048};
        assert add(base, neg(base)) == zero[RVCycloQ(1)];
        show base;
        plumbing I2{-1,-2}{{0,1}};
        assert plumbCorrection[I2]{170141183460469231731687303715884105727,170141183460469231731687303715884105726} == zero[RVCycloQ(1)];
        plumbing Huge{-170141183460469231731687303715884105727}{};
        show plumbCorrection[Huge]{1};
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "RVCycloQ(1){[-1] / 6}\n",
            "RVCycloQ(1){[85070591730234615865843651857942052863] / 340282366920938463463374607431768211454}\n",
        )
    );
}

#[test]
fn exact_bounds_handle_large_signed_levels_and_coordinates() {
    let source = r"
        plumbing P{-2}{};
        plumbSublevel[P,-170141183460469231731687303715884105728]{0};
        plumbSublevel[P,-85070591730234615847396907784232501249]{36893488147419103228};
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "plumbSublevel[P,-170141183460469231731687303715884105728] = vertices 0, min none, minimizers 0\n",
            "plumbSublevel[P,-85070591730234615847396907784232501249] = vertices 1, min -85070591730234615847396907784232501249, minimizers 1\n",
        )
    );
}

#[test]
fn invalid_characteristics_and_unrepresentable_sublevels_report_errors() {
    for (statement, expected) in [
        ("plumbSublevel[P,0]{1};", "not characteristic at vertex 0"),
        (
            "show plumbCorrection[P]{};",
            "characteristic vector has length 0",
        ),
        (
            "plumbSublevel[P,170141183460469231731687303715884105728]{0};",
            "plumbing level exceeds the signed i128 range",
        ),
        (
            "plumbSublevel[P,-170141183460469231731687303715884105728]{73786976294838206464};",
            "plumbing sublevel arithmetic exceeds its exact coefficient range",
        ),
        (
            "plumbSublevel[P,170141183460469231731687303715884105727]{0};",
            "plumbing sublevel exceeds the vertex storage limit",
        ),
    ] {
        let error = diagnostic(interpret(&format!("plumbing P{{-2}}{{}}; {statement}")));
        assert!(error.contains(expected), "{statement}\n{error}");
    }
}
