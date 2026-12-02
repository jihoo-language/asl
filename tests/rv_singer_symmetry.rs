mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn symmetry_returns_checked_cycles_and_actual_swap_homotopies() {
    assert_eq!(
        stdout(example("rv-singer-symmetry")),
        concat!(
            "Ext(1, 2){g0}\n",
            "Cobar(1, 3){cword{[3]}}\n",
            "Cobar(2, 6){cword{[3], [3]}}\n",
            "Ext(3, 10){g0}\n",
        )
    );
}

#[test]
fn symmetry_checks_types_ranks_and_nonboundaries() {
    let generator = "let h0 = singerGen[1,0,0];";
    for (query, message) in [
        ("singerSymmetryNull(h0,h0)", "nonzero Ext class in Ext(1,2)"),
        (
            "singerSwapHomotopy(h0,zero[Singer(0,0)])",
            "requires two positive input ranks",
        ),
        (
            "singerCommutator(cword{[1]},h0)",
            "singerCommutator requires a Singer element",
        ),
        (
            "singerSymmetryClass(h0,cword{[1]})",
            "singerSymmetryClass requires a Singer element",
        ),
        ("singerSymmetryClass(h0)", "expected ','"),
    ] {
        let error = diagnostic(interpret(&format!("{generator} show {query};")));
        assert!(error.contains(message), "{query}\n{error}");
    }

    let program = format!(
        "{generator}
         let z = zero[Singer(1,0)];
         assert singerCommutator(z,h0) == zero[Cobar(1,2)];
         assert singerSymmetryClass(h0,z) == zero[Ext(1,2)];
         assert singerSymmetryNull(h0,z) == zero[Cobar(0,2)];
         assert singerSwapHomotopy(h0,z) == zero[Cobar(0,2)];"
    );
    assert_eq!(stdout(interpret(&program)), "");
}
