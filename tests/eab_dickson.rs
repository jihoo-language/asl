mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn dickson_normal_form_and_integral_lifts_match_the_polynomial_actions() {
    assert_eq!(
        stdout(example("elementary-abelian-dickson")),
        concat!(
            "Dickson([0, 1, 2], 12){Q2^3 + Q1^2}\n",
            "card = 4 / 4\n",
            "card = 1 / 1\n",
            "card = 2 / 2\n",
            "card = 1 / 1\n",
        ),
    );
}

#[test]
fn dickson_rejects_noninvariants_bad_lifts_and_invalid_bidegrees() {
    for (source, expected) in [
        (
            "show dicksonDecompose(rvmon[[0,1]]{0,2});",
            "polynomial is not GL-invariant",
        ),
        (
            "show dicksonOfClass(eabBockstein[0](rvmon[[0,1]]{1,0}));",
            "polynomial is not GL-invariant",
        ),
        (
            "show dicksonIntegral(dicksonMon[[0,1,2]]{0,1,0});",
            "requires the Dickson polynomial to be Sq^1-closed",
        ),
        (
            "show dicksonIntegral(dicksonMon[[]]{});",
            "dicksonIntegral requires positive degree",
        ),
        (
            "show dicksonOfClass(eabZClass(eabEulerZ[[2,5]]{1}));",
            "requires a positive-degree class with trivial twist",
        ),
        ("show dicksonMon[[0,1]]{1};", "one exponent per generator"),
        ("show dicksonMon[[1,0]]{1,0};", "strictly increasing"),
        (
            "show dicksonMul(dicksonMon[[0]]{1},dicksonMon[[1]]{1});",
            "dicksonMul requires identical variable labels",
        ),
        (
            "show dicksonExpand(rvmon[[1]]{1});",
            "dicksonExpand requires a Dickson class",
        ),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let large = usize::MAX;
    for source in [
        format!("show dicksonMon[[0,1]]{{{large},0}};"),
        format!("show dicksonMul(dicksonMon[[0]]{{{large}}},dicksonMon[[0]]{{1}});"),
    ] {
        let error = diagnostic(interpret(&source));
        assert!(
            error.contains("Dickson weighted degree is out of range"),
            "{error}"
        );
    }
}

#[test]
fn sparse_dickson_values_do_not_require_enumerating_the_whole_grade() {
    let source = r"
        let a = dicksonMon[[0,1]]{0,5000};
        let b = dicksonMon[[0,1]]{2,4997};
        assert add(a,b) == add(b,a);
        assert add(a,a) == zero[Dickson([0,1],10000)];
        let q = zero[Dickson([],3)];
        assert dicksonIntegral(q) == zero[EAbH([],3,0)];
    ";
    assert_eq!(stdout(interpret(source)), "");
    let highest = usize::MAX;
    let source = format!(
        "let x = zero[Dickson([],{highest})]; assert dicksonOfClass(dicksonIntegral(x)) == x;"
    );
    assert_eq!(stdout(interpret(&source)), "");
    let oversized = diagnostic(interpret("card (\\x : Dickson([0,1],10000) => S.hi);"));
    assert!(oversized.contains("Dickson basis exceeds the enumeration limit"));
}

#[test]
fn dickson_named_operations_respect_the_full_syntax_depth() {
    let pairs = "dicksonDecompose(dicksonExpand(".repeat(32);
    let closes = ")".repeat(64);
    let valid = format!("let x = zero[Dickson([],5)]; show {pairs}x{closes};");
    assert_eq!(stdout(interpret(&valid)), "Dickson([], 5){0}\n");
    let invalid = format!("let x = zero[Dickson([],5)]; show dicksonExpand({pairs}x{closes});");
    let error = diagnostic(interpret(&invalid));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
