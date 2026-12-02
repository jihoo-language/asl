mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn quartic_distributions_distinguish_trilinear_changes_and_binary_repairs() {
    let output = stdout(example("rv-singer-quartic"));
    let lines: Vec<_> = output.lines().collect();
    assert_eq!(lines.len(), 9);
    assert!(lines[0]
        .contains("target Ext(2,8) rank 1, admissible binary dimension 0, trilinear rank 1"));
    assert!(lines[0].ends_with("attainable cosets 1 [([], 1)]"));
    assert_eq!(&lines[1..3], ["RVCycloQ(1){[1] / 1}"; 2]);
    assert!(lines[3]
        .contains("target Ext(2,10) rank 1, admissible binary dimension 1, trilinear rank 1"));
    assert!(lines[3].ends_with("attainable cosets 1 [([], 2)]"));
    assert_eq!(lines[4], "RVCycloQ(1){[2] / 1}");
    assert!(lines[5]
        .contains("target Ext(2,10) rank 1, admissible binary dimension 3, trilinear rank 1"));
    let raw = lines[5].split_once("raw nonzero polar terms ").unwrap().1;
    let raw: usize = raw.split_once(',').unwrap().0.parse().unwrap();
    assert!(raw > 0);
    assert!(
        lines[5].ends_with("nonzero polarized coefficients 0 [], attainable cosets 1 [([], 8)]")
    );
    assert_eq!(lines[6], "RVCycloQ(1){[8] / 1}");
    assert!(lines[7].ends_with("admissible binary choices 0"));
    assert_eq!(lines[8], "RVCycloQ(1){[] / 1}");
}

#[test]
fn counts_accept_dynamic_targets_and_exclude_unreachable_classes() {
    let output = stdout(interpret(
        r"
        let h0 = singerGen[1,0,0];
        let h1 = singerGen[1,1,0];
        let h2 = singerGen[1,3,0];
        let count = \x : Ext(2,8) => singerQuarticCount(x,h0,h1,h2,h0);
        let one = rvCycloRat[1](rvCyclo[1,0]);
        assert count(zero[Ext(2,8)]) == one;
        assert count(extgen[2,8,0]) == one;
        let excluded = singerQuarticCount(extgen[2,8,0],zero[Singer(1,0)],h1,h2,h0);
        assert excluded == zero[RVCycloQ(1)];
    ",
    ));
    assert!(output.is_empty());
}

#[test]
fn quartic_syntax_checks_arity_and_candidate_bidegree() {
    let declaration = "let h0 = singerGen[1,0,0]; let unit = singerGen[0,0,0];";
    for (source, expected) in [
        (
            "show singerQuarticCount(zero[Ext(2,3)],h0,h0,h0,h0);",
            "requires a candidate in Ext(2,4)",
        ),
        (
            "singerQuarticDistribution(S.lo,h0,h0,h0);",
            "requires a Singer element",
        ),
        (
            "singerQuarticDistribution(unit,h0,h0,h0);",
            "requires positive input ranks",
        ),
        ("singerQuarticDistribution(h0,h0,h0);", "expected ','"),
    ] {
        let error = diagnostic(interpret(&format!("{declaration}{source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}
