mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn singer_coherence_checks_actual_cobars_and_exact_primitives() {
    assert_eq!(
        stdout(example("rv-singer-coherence")),
        concat!(
            "Ext(2, 4){g0}\n",
            "Cobar(1, 7){cword{[7]} + cword{[4, 1]} + cword{[1, 2]} + cword{[0, 0, 1]}}\n",
        )
    );
}

#[test]
fn singer_coherence_rejects_nonboundaries_and_invalid_signatures() {
    let generators = "let h0 = singerGen[1,0,0]; let h1 = singerGen[1,1,0];";
    for (query, expected) in [
        (
            "singerCoherenceNull(h0,h1,h0)",
            "Singer associator represents a nonzero Ext class",
        ),
        (
            "singerAssociator(cword{[1]},h1,h0)",
            "singerAssociator requires a Singer element",
        ),
        (
            "singerSecondary(h0,cword{[2]},h0)",
            "singerSecondary requires a Singer element",
        ),
        (
            "singerCoherenceNull(h0,h1,cword{[1]})",
            "singerCoherenceNull requires a Singer element",
        ),
        (
            "singerAssociator(zero[Singer(0,0)],h1,h0)",
            "Singer coherence requires three positive ranks",
        ),
        ("singerAssociator(h0,h1)", "expected ','"),
        ("singerAssociator(h0,h1,h0,h1)", "expected ')'"),
    ] {
        let error = diagnostic(interpret(&format!("{generators} show {query};")));
        assert!(error.contains(expected), "{query}\n{error}");
    }
    let degree = usize::MAX - 2;
    let error = diagnostic(interpret(&format!(
        "{generators} show singerAssociator(zero[Singer(1,{degree})],h0,h0);"
    )));
    assert!(
        error.contains("Singer transfer degree is out of range"),
        "{error}"
    );
}
