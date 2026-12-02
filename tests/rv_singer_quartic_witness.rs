mod common;

use common::{diagnostic, example, interpret, stdout};

const INPUTS: &str =
    "let h0 = singerGen[1,0,0]; let h1 = singerGen[1,1,0]; let h2 = singerGen[1,3,0];";

#[test]
fn indices_select_certified_binary_lifts_and_actually_corrected_cobars() {
    let output = stdout(example("rv-singer-quartic-witness"));
    let lines: Vec<_> = output.lines().collect();
    assert_eq!(lines.len(), 3, "{output}");
    assert!(lines[0].contains("target Ext(2,8), index 0 of 1, free coordinates [], binary shifts 0, trilinear shifts [([(1, 0, 0), (1, 1, 0), (2, 3, 0)], 0)]"), "{output}");
    assert!(
        lines[1].contains("target Ext(2,10), index 0 of 2, free coordinates [], binary shifts [([(1, 3, 0), (2, 3, 0)], 0), ([(1, 3, 0), (3, 3, 0)], 0)]"),
        "{output}"
    );
    assert!(
        lines[2].contains("target Ext(2,10), index 1 of 2, free coordinates [0], binary shifts [([(2, 3, 0), (1, 3, 0)], 0), ([(2, 3, 0), (2, 3, 0)], 0)]"),
        "{output}"
    );
    assert!(lines[1..]
        .iter()
        .all(|line| line.contains("trilinear shifts [([(1, 3, 0), (1, 0, 0), (2, 3, 0)], 0)]")));
    assert!(lines.iter().all(|line| line.ends_with("verified = yes")));
}

#[test]
fn checked_indices_reject_wrong_grades_unavailable_and_oversized_choices() {
    let feasible =
        format!("{INPUTS} singerQuarticWitness[0](zero[Ext(2,4)],h0,h0,h0,zero[Singer(1,0)]);");
    assert!(stdout(interpret(&feasible)).contains("index 0 of 2"));
    for (statement, expected) in [
        ("show singerQuarticCobar[0](zero[Ext(2,9)],h0,h1,h2,h0);", "a candidate in Ext(2,8)"),
        ("singerQuarticWitness[0](zero[Ext(2,8)],h0,h1,h0,h2);", "outside 0..0"),
        ("singerQuarticWitness[0](extgen[2,4,0],h0,h0,h0,zero[Singer(1,0)]);", "outside 0..0"),
        ("singerQuarticWitness[1](zero[Ext(2,8)],h0,h1,h2,h0);", "outside 0..1"),
        ("show singerQuarticNull[-1](zero[Ext(2,8)],h0,h1,h2,h0);", "index must be nonnegative"),
        ("show singerQuarticNull[170141183460469231731687303715884105727](zero[Ext(2,8)],h0,h1,h2,h0);", "outside 0..1"),
        ("show singerQuarticNull[170141183460469231731687303715884105728](zero[Ext(2,8)],h0,h1,h2,h0);", "quartic choice index exceeds the signed i128 range"),
    ] {
        let error = diagnostic(interpret(&format!("{INPUTS} {statement}")));
        assert!(error.contains(expected), "{statement}\n{error}");
    }
}
