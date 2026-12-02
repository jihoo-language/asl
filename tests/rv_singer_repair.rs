mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn simultaneous_repair_reports_the_correction_and_detector() {
    let output = stdout(example("rv-singer-repair"));
    let lines: Vec<_> = output.lines().collect();
    assert_eq!(lines.len(), 2);
    assert!(lines[0]
        .contains("parameters 2, rank 1, repairable no, detector [(0, (2, 4), 0)], pairing = 1"));
    assert!(lines[1].contains("parameters 4, rank 3, repairable yes"));
    assert!(lines[1].contains(
        "correction [([(1, 3, 0), (2, 3, 0)], 0), ([(1, 3, 0), (3, 3, 0)], 0)], verified = yes"
    ));
}

#[test]
fn repair_rejects_incompatible_lower_classes_and_invalid_operands() {
    let generators =
        "let h0 = singerGen[1,0,0]; let h1 = singerGen[1,1,0]; let h2 = singerGen[1,3,0];";
    for (source, expected) in [
        (
            "show singerRepairedCobar(h0,h1,h0,h0);",
            "incompatible lower obstruction equations",
        ),
        (
            "show singerRepairedClass(h0,h1,h0,h0);",
            "incompatible lower obstruction equations",
        ),
        (
            "singerRepairData(h0,h1,h2,zero[Singer(0,0)]);",
            "requires positive input ranks",
        ),
        (
            "show singerRepairedClass(h0,h1,h2,cword{[1]});",
            "singerRepairedClass requires a Singer element",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{generators} {source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}
