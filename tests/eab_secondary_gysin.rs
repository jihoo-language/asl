mod common;

use common::{diagnostic, example, interpret, stdout};

const AXES: &str = "eabKoszulPair Axes[2,9]{1}{2}(zero[EAbCochain([2,9],1,3)]);";

#[test]
fn secondary_gysin_reports_primary_secondary_and_adjusted_lifts() {
    let output = stdout(example("elementary-abelian-secondary-gysin"));
    assert!(output.contains("eabBiTransgression[Axes] = primary obstruction Fh {0: 1}, Eh {0: 1}"));
    assert!(output.contains("z [([0, 1], -1), ([1, 0], -1)]"));
    assert!(output.contains("coset [0], detector [0], pairing 1, lift = no"));
    assert!(output.contains("lift [[([0, 0], 1)], [([0, 0], 2)], [([0, 0], 2)], [([0, 0], 4)]]"));
    let filler = output
        .lines()
        .find(|line| line.starts_with("eabBiTransgression[EulerFill]"))
        .unwrap();
    assert!(filler.contains("primary zero, lower b [], c []"));
    assert!(filler.contains("lift = no"));
    let indeterminacy = output
        .lines()
        .find(|line| line.starts_with("eabBiTransgression[Ind]"))
        .unwrap();
    assert!(indeterminacy.contains("target rank 2, indeterminacy rank 1"));
    assert!(indeterminacy.contains("pairing 1, lift = no"));
    assert!(output
        .lines()
        .filter(|line| line.starts_with("eabBiTransgression[Adjust"))
        .any(|line| { line.contains("coset [], adjustments [(1, 0)], lift") }));
}

#[test]
fn mixed_lift_diagnostics_check_both_failures_and_native_grades() {
    let decl = format!("{AXES} let one = eabHGen[[2,9],0,0,0]; let two = add(one,one);");
    for (query, expected) in [
        (
            "show eabBiLift[Axes](one);",
            "lift has a nonzero primary obstruction",
        ),
        (
            "show eabBiLift[Axes](two);",
            "lift has a nonzero secondary obstruction",
        ),
        (
            "show eabBiObstruction[Axes](one);",
            "has a nonzero primary obstruction",
        ),
        (
            "show eabBiCanLift[Axes](zero[EAbH([0,9],0,0)]);",
            "requires the variable labels",
        ),
        (
            "show eabBiObstructionReduce[Axes](one);",
            "quotient requires a positive cohomology degree",
        ),
        (
            "show eabBiLift[Axes](zero[EAbCochain([2,9],0,0)]);",
            "an EAbH class",
        ),
        ("show eabBiLift[Unknown](one);", "unknown Euler–Koszul pair"),
    ] {
        let error = diagnostic(interpret(&format!("{decl} {query}")));
        assert!(error.contains(expected), "{query}\n{error}");
    }
    let nested = format!(
        "{decl} show {}zero[EAbH([2,9],1,3)]{};",
        "eabBiObstructionReduce[Axes](".repeat(65),
        ")".repeat(65),
    );
    let error = diagnostic(interpret(&nested));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );

    let labels: Vec<_> = (0..16).collect();
    let oversized = format!(
        "eabKoszulPair Large{labels:?}{{0}}{{0}}(zero[EAbCochain({labels:?},1,0)]); \
        show eabBiCanLift[Large](zero[EAbH({labels:?},40,0)]);"
    );
    let error = diagnostic(interpret(&oversized));
    assert!(error.contains("limit"), "{error}");
}
