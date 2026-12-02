mod common;

use common::{diagnostic, example, interpret, stdout};

const FIXED: &str = "plumbing Fixed{-2}{};";

#[test]
fn signed_transfers_and_norm_witnesses_have_exact_coordinates() {
    let output = stdout(example("plumbing-borel-transfer"));
    let lines: Vec<_> = output.lines().collect();
    assert_eq!(lines.len(), 8, "{output}");
    for (line, sign) in [(lines[0], 1), (lines[1], -1)] {
        assert!(
            line.contains("fiber free rank 1, torsion [], Borel free rank 1, torsion []"),
            "{line}"
        );
        assert!(
            line.contains("inclusion [[2]], transfer [[1]]")
                || line.contains("inclusion [[-2]], transfer [[-1]]"),
            "{line}"
        );
        assert!(line.contains(&format!("J [[{sign}]]")), "{line}");
    }
    assert!(
        lines[2].contains("inclusion [[1, 1]], transfer [[1], [1]], J [[0, 1], [1, 0]]"),
        "{output}"
    );
    assert!(
        lines[3].contains("Borel free rank 0, torsion [2], inclusion [[]], transfer [], J []"),
        "{output}"
    );
    assert!(
        lines[4].contains("order 2, cycle [(1, 0, 1)], IT [], homotopy [(2, 0, 1)]"),
        "{output}"
    );
    assert!(
        lines[5]
            .contains("Borel free rank 0, torsion [2], inclusion [[1]], transfer [[0]], J [[1]]"),
        "{output}"
    );
    assert!(
        lines[6].contains("order 2, cycle [(0, 0, 1)], IT [], homotopy [(1, 0, 1)]"),
        "{output}"
    );
    assert!(lines[7].contains("fiber free rank 0, torsion [], Borel free rank 0, torsion [], inclusion [], transfer [], J []"), "{output}");
    assert!(
        lines.iter().all(|line| line.ends_with("verified = yes")),
        "{output}"
    );
}

#[test]
fn a_signed_degree_zero_entry_is_an_exact_scalar() {
    let program = r"
        plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
        let a = plumbBorelTransferEntry[Ell,1,0,0,-1,0,0]{0,0,0,0,1};
        let b = plumbBorelTransferEntry[Ell,1,0,0,-1,1,0]{0,0,0,0,1};
        let one = rvCycloRat[1](rvCyclo[1,0]);
        assert add(a,b) == zero[RVCycloQ(1)];
        assert rvCycloQMul(a,a) == one;
        assert rvCycloQMul(b,b) == one;
    ";
    assert_eq!(stdout(interpret(program)), "");
}

#[test]
fn invalid_coordinates_degrees_and_wide_parameters_are_checked() {
    let degree_overflow = format!("plumbBorelTransfer[Fixed,1,0,{},1]{{0}};", usize::MAX);
    let exact_low = format!(
        "{FIXED} plumbBorelTransfer[Fixed,1,{},0,1]{{0}};",
        i128::MIN
    );
    assert!(stdout(interpret(&exact_low)).contains("Borel free rank 0, torsion []"));
    let exact_high = format!(
        "{FIXED} plumbBorelNormWitness[Fixed,1,0,{},-1,0]{{0}};",
        usize::MAX - 1,
    );
    assert!(stdout(interpret(&exact_high)).contains(&format!("homotopy [({}, 0, 1)]", usize::MAX)));

    for (statement, expected) in [
        (
            "plumbBorelNormWitness[Fixed,1,0,1,1,1]{0};",
            "generator index 1 is outside 0..1",
        ),
        (
            "plumbBorelNormWitness[Fixed,1,0,1,1,-1]{0};",
            "expected a nonnegative decimal integer",
        ),
        (
            "show plumbBorelInclusionEntry[Fixed,1,0,0,-1,0,1]{0};",
            "matrix entry (0,1) is outside",
        ),
        (
            "show plumbBorelTransferEntry[Fixed,1,0,0,-1,1,0]{0};",
            "matrix entry (1,0) is outside",
        ),
        (
            "show plumbBorelTransferEntry[Fixed,1,0,0,-1,-1,0]{0};",
            "expected a nonnegative decimal integer",
        ),
        (
            "show plumbBorelTransferEntry[Fixed,1,0,0,-1,170141183460469231731687303715884105727,0]{0};",
            "decimal integer is out of range",
        ),
        (
            "plumbBorelTransfer[Fixed,1,0,-1,1]{0};",
            "expected a nonnegative decimal integer",
        ),
        (
            &degree_overflow,
            "plumbing Borel total degree is out of range",
        ),
        (
            "plumbBorelTransfer[Fixed,1,170141183460469231731687303715884105728,0,1]{0};",
            "plumbing level exceeds the signed i128 range",
        ),
        (
            "plumbBorelTransfer[Fixed,1,0,0,-170141183460469231731687303715884105729]{0};",
            "plumbing Borel coefficient sign exceeds the signed i128 range",
        ),
        (
            "plumbBorelTransfer[Fixed,1,0,0,0]{0};",
            "plumbing Borel coefficient sign must be 1 or -1",
        ),
        (
            "show plumbBorelInclusionEntry[Fixed,1,-1,0,1,0,0]{0};",
            "outside 0 rows by 0 columns",
        ),
        (
            "plumbBorelTransfer[Fixed,0,0,0,1]{0};",
            "plumbing join requires at least one copy",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{FIXED} {statement}")));
        assert!(error.contains(expected), "{statement}\n{error}");
    }
}
