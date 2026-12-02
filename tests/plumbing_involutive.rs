mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn two_swapped_minima_give_distinct_signed_persistence() {
    assert_eq!(
        stdout(example("plumbing-involutive")),
        concat!(
            "plumbInvolutiveBarcode[Ell,1,1] = [H0 [0,1), H0 [0,1] (through cutoff)]\n",
            "plumbInvolutiveBarcode[Ell,2,-1] = []\n",
            "plumbInvolutiveBarcode[Ell,2,0] = [H-1 [0,0] (through cutoff), H0 [0,0] (through cutoff)]\n",
            "plumbInvolutiveBarcode[Ell,2,1] = [H-1 [0,1] (through cutoff), H0 [0,1), H0 [1,1] (through cutoff)]\n",
            "RVCycloQ(1){[] / 1}\n",
            "RVCycloQ(1){[1] / 1}\n",
        )
    );
}

#[test]
fn invalid_involutive_queries_report_diagnostics() {
    let cases = [
        (
            "plumbInvolutiveBarcode[P,0,0]{0};",
            "requires at least one u layer",
        ),
        (
            "show plumbInvolutiveRank[P,2,-1,0,-1]{0};",
            "requires source level at most target level",
        ),
        (
            "plumbInvolutiveBarcode[Odd,2,-1]{1};",
            "requires a self-conjugate characteristic class",
        ),
        (
            "show plumbInvolutiveRank[Odd,1,0,0,0]{1};",
            "requires a self-conjugate characteristic class",
        ),
        (
            "show plumbInvolutiveRank[P,2,-170141183460469231731687303715884105729,0,0]{0};",
            "plumbing involutive degree exceeds the signed i128 range",
        ),
    ];
    let declarations = "plumbing P{-2}{}; plumbing Odd{-3}{};";
    for (query, expected) in cases {
        let error = diagnostic(interpret(&format!("{declarations} {query}")));
        assert!(error.contains(expected), "{query}\n{error}");
    }
    let error = diagnostic(interpret(&format!(
        "{declarations} plumbInvolutiveBarcode[P,{},0]{{2}};",
        usize::MAX
    )));
    assert!(error.contains("exceeds the layered generator storage limit"));
}

#[test]
fn layered_workspace_is_reusable_across_statements() {
    let mut program = "plumbing Point{-2}{};\n".to_owned();
    program.push_str(&"show plumbInvolutiveRank[Point,40000,0,0,0]{0};\n".repeat(3));
    assert_eq!(
        stdout(interpret(&program)),
        "RVCycloQ(1){[1] / 1}\n".repeat(3),
    );
}
