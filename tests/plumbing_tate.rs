mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn tate_uses_signed_parity_and_clears_the_free_antipodal_sphere() {
    assert_eq!(
        stdout(example("plumbing-tate")),
        concat!(
            "plumbTateZ[Point,1,0,-1,1] = chains 1, free rank 0, torsion [2], period 2, contraction and sign shift verified = yes\n",
            "plumbTateWitness[Point,1,0,170141183460469231731687303715884105727,1,0] = order 2, cycle [(170141183460469231731687303715884105727, 0, 1)], shift [(170141183460469231731687303715884105728, 0, 1)], nonboundary and dS(z) = 2z verified = yes\n",
            "RVCycloQ(1){[] / 1}\n",
            "plumbTateZ[Point,1,0,-170141183460469231731687303715884105728,-1] = chains 3, free rank 0, torsion [2], period 2, contraction and sign shift verified = yes\n",
            "RVCycloQ(1){[1] / 1}\n",
            "plumbBorelZ[Ell,3,0,1,1] = chains 18, free rank 0, torsion [2]\n",
            "plumbTateZ[Ell,3,0,1,1] = chains 26, free rank 0, torsion [], period 2, contraction and sign shift verified = yes\n",
            "RVCycloQ(1){[] / 1}\n",
        )
    );
}

#[test]
fn tate_reports_empty_and_invalid_queries() {
    let decl = r"
        plumbing Point{-2}{};
        plumbing Odd{-3}{};
        plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
    ";
    assert_eq!(
        stdout(interpret(&format!("{decl} plumbTateZ[Point,1,-1,-2,1]{{0}};"))),
        "plumbTateZ[Point,1,-1,-2,1] = chains 0, free rank 0, torsion [], period 2, contraction and sign shift verified = yes\n"
    );
    for (source, expected) in [
        ("plumbTateZ[Point,0,0,0,1]{0};", "at least one copy"),
        (
            "plumbTateZ[Point,1,0,0,0]{0};",
            "Tate coefficient sign must be 1 or -1",
        ),
        (
            "plumbTateZ[Odd,1,0,0,1]{1};",
            "requires a self-conjugate characteristic class",
        ),
        ("plumbTateZ[Ell,12,0,0,1]{0,0,0,0,1};", "storage limit"),
        (
            "plumbTateWitness[Point,1,0,-2,1,0]{0};",
            "Tate torsion index 0 is outside 0..0",
        ),
        (
            "plumbTateZ[Point,1,0,-170141183460469231731687303715884105729,1]{0};",
            "Tate total degree exceeds the signed i128 range",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{decl} {source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}

#[test]
fn interval_witness_labels_the_resolution_column_below_i128_minimum() {
    let source = r"
        plumbing Point{-2}{};
        plumbTateWitness[Point,1,0,-170141183460469231731687303715884105728,-1,0]{2};
    ";
    let report = stdout(interpret(source));
    assert!(report.contains("(-170141183460469231731687303715884105729, 2, "));
    assert!(report.contains("(-170141183460469231731687303715884105728, 2, "));
    assert!(report.contains("nonboundary and dS(z) = 2z verified = yes"));
}
