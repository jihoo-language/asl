mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn the_rp3_fixture_reports_integral_groups_and_torsion_witnesses() {
    let output = stdout(example("plumbing-borel"));
    let lines: Vec<_> = output.lines().collect();
    assert_eq!(
        &lines[..4],
        [
            "plumbBorelZ[Ell,4,0,1,1] = chains 32, free rank 0, torsion [2]",
            "plumbBorelZ[Ell,4,0,3,1] = chains 80, free rank 1, torsion []",
            "plumbBorelZ[Ell,4,0,0,-1] = chains 8, free rank 0, torsion [2]",
            "plumbBorelZ[Ell,4,0,2,-1] = chains 64, free rank 0, torsion [2]",
        ]
    );
    assert!(lines[4].starts_with("plumbBorelWitness[Ell,4,0,2,-1,0] = order 2, cycle ["));
    assert!(lines[4].ends_with("verified = yes"));
    assert_eq!(&lines[5..], [
        "plumbBorelZ[Edge,1,0,1,1] = chains 1, free rank 0, torsion [2]",
        "plumbBorelZ[Edge,1,0,1,1] = chains 3, free rank 0, torsion [2]",
        "plumbBorelWitness[Edge,1,0,1,1,0] = order 2, cycle [(1, 0, 1)], bounding [(2, 0, 1)], verified = yes",
    ]);
}

#[test]
fn free_exchange_has_only_degree_zero_and_empty_sublevels_are_zero() {
    let source = r"
        plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
        plumbBorelZ[Ell,1,0,0,-1]{0,0,0,0,1};
        plumbBorelZ[Ell,1,0,8,-1]{0,0,0,0,1};
        plumbBorelZ[Ell,4,-1,1,1]{0,0,0,0,1};
    ";
    assert_eq!(
        stdout(interpret(source)),
        concat!(
            "plumbBorelZ[Ell,1,0,0,-1] = chains 2, free rank 1, torsion []\n",
            "plumbBorelZ[Ell,1,0,8,-1] = chains 2, free rank 0, torsion []\n",
            "plumbBorelZ[Ell,4,-1,1,1] = chains 0, free rank 0, torsion []\n",
        )
    );
}

#[test]
fn validates_local_coefficients_indices_and_geometric_inputs() {
    for (source, expected) in [
        ("plumbBorelZ[P,1,0,0,0]{0};", "sign must be 1 or -1"),
        ("plumbBorelZ[P,0,0,0,1]{0};", "at least one copy"),
        ("plumbBorelZ[P,1,0,0,1]{1};", "not characteristic"),
        ("plumbBorelZ[P,1,0,0,1]{0,0};", "length 2, expected 1"),
        (
            "plumbBorelWitness[P,1,0,0,1,0]{0};",
            "torsion index 0 is outside 0..0",
        ),
        (
            "show plumbBorelTorsionOrder[P,1,0,1,-1,0]{0};",
            "torsion index 0 is outside 0..0",
        ),
        (
            "plumbBorelZ[Odd,1,0,0,1]{1};",
            "requires a self-conjugate characteristic class",
        ),
    ] {
        let input = format!("plumbing P{{-2}}{{}}; plumbing Odd{{-3}}{{}}; {source}");
        let error = diagnostic(interpret(&input));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let input = format!(
        "plumbing P{{-2}}{{}}; plumbBorelZ[P,1,0,{},1]{{0}};",
        usize::MAX
    );
    assert!(diagnostic(interpret(&input)).contains("total degree is out of range"));
}
