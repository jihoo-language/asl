mod common;

use common::{diagnostic, example, interpret, stdout};

const PAIRS: &str = r"
    eabKoszulPair Orig[4]{0,0}{0,1}(zero[EAbCochain([4],3,1)]);
    eabKoszulPair Shifted[4]{0,0}{0,1}(eabZD(eabZTerm[[4],1,1]{2}));
    eabKoszulPair Reordered[4]{0,0}{1,0}(zero[EAbCochain([4],3,1)]);
";

#[test]
fn secondary_complexes_distinguish_fillers_and_certify_gauge_and_torsion() {
    let output = stdout(example("elementary-abelian-euler-koszul"));
    for line in [
        "eabBiDims[Repeated, 0, 0] = free rank 2, torsion []",
        "eabBiDims[Repeated, 1, 0] = free rank 0, torsion []",
        "eabBiDims[AxisPair, 0, 0] = free rank 1, torsion []",
        "eabBiDims[AxisPair, 2, 0] = free rank 0, torsion []",
        "eabBiDims[ZeroFill, 3, 0] = free rank 0, torsion [2, 2]",
        "eabBiDims[EulerFill, 3, 0] = free rank 0, torsion [2]",
        "eabBiWitness[EulerFill, 3, 0, 0] = order 2, cocycle ",
        "nonboundary and D(primitive) = order * cocycle verified = yes",
        "EAbBiCochain(ExactShift, 2, 1)",
    ] {
        assert!(output.contains(line), "missing {line:?} in {output}");
    }
}

#[test]
fn declarations_check_actual_filling_and_gauge_checks_the_named_endpoints() {
    for (source, expected) in [
        (
            "eabKoszulPair Empty[4]{}{1}(zero[EAbCochain([4],0,1)]);",
            "requires a character line in each family",
        ),
        (
            "eabKoszulPair Large[4]{2}{1}(zero[EAbCochain([4],1,0)]);",
            "character mask 2 exceeds 1",
        ),
        (
            "eabKoszulPair Scalar[4]{1}{1}(S.lo);",
            "filler must be an EAbCochain cochain",
        ),
        (
            "eabKoszulPair Bad[4]{1}{1}(zero[EAbCochain([4],1,0)]);",
            "filler differential must equal the signed Euler cup commutator",
        ),
        (
            "eabKoszulPair Bad[4]{1}{1}(zero[EAbCochain([4],2,0)]);",
            "filler must have labels [4], degree 1, and twist 0",
        ),
        (
            "eabKoszulPair Bad[4]{1}{1}(zero[EAbCochain([4],1,1)]);",
            "filler must have labels [4], degree 1, and twist 0",
        ),
        (
            "eabKoszulPair Bad[4]{1}{1}(zero[EAbCochain([5],1,0)]);",
            "filler must have labels [4], degree 1, and twist 0",
        ),
        (
            "eabKoszulPair Orig[4]{0,0}{0,1}(zero[EAbCochain([4],3,1)]);",
            "already defined",
        ),
        ("eabBiDims[Unknown,3,0];", "unknown Euler–Koszul pair"),
        ("eabBiDims[Orig,3,2];", "character mask 2 exceeds 1"),
        ("show eabBiGen[Orig,3,0,2];", "generator 2 is outside 0..2"),
        (
            "eabBiWitness[Orig,2,1,0];",
            "witness requires a torsion generator",
        ),
        ("show eabBiTerm[Orig,2,1,4,1]{0};", "slot 4 is outside 0..4"),
        (
            "show eabBiTerm[Orig,0,1,3,1]{0};",
            "slot 3 has negative base degree",
        ),
        ("show eabBiClass(eabBiTerm[Orig,2,1,0,1]{2});", "cycle"),
        (
            "show eabBiGauge[Shifted](eabBiGen[Orig,2,1,0],zero[EAbCochain([4],2,1)]);",
            "gauge requires P' = P + dW",
        ),
        (
            "show eabBiGauge[Shifted](eabBiGen[Orig,2,1,0],zero[EAbCochain([4],2,0)]);",
            "eabBiGauge cochain W",
        ),
        (
            "show eabBiGauge[Reordered](eabBiGen[Orig,2,1,0],zero[EAbCochain([4],2,1)]);",
            "requires identical labels and ordered character families",
        ),
        (
            "assert eabBiGen[Orig,3,0,0] == eabBiGen[Shifted,3,0,0];",
            "EAbBiH(Shifted, 3, 0)",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{PAIRS} {source}")));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}

#[test]
fn total_degree_and_workspace_limits_are_checked_before_matrix_growth() {
    let labels: Vec<_> = (0..20).collect();
    let prefix =
        format!("eabKoszulPair Wide{labels:?}{{0}}{{0}}(zero[EAbCochain({labels:?},1,0)]);");
    let error = diagnostic(interpret(&format!("{prefix} eabBiDims[Wide,30,0];")));
    assert!(
        error.contains("storage limit") || error.contains("enumeration limit"),
        "{error}"
    );
    let error = diagnostic(interpret(&format!(
        "{prefix} eabBiDims[Wide,{},0];",
        usize::MAX
    )));
    assert!(error.contains("degree is out of range"), "{error}");
}

#[test]
fn typed_cochain_class_round_trips_use_all_64_syntax_levels() {
    let nested = |depth| {
        let mut term = "eabBiGen[PointPair,0,0,0]".to_owned();
        for k in 0..depth {
            let operation = if k % 2 == 0 { "eabBiRep" } else { "eabBiClass" };
            term = format!("{operation}({term})");
        }
        format!("eabKoszulPair PointPair[]{{0}}{{0}}(zero[EAbCochain([],1,0)]); show {term};")
    };
    assert_eq!(
        stdout(interpret(&nested(64))),
        "EAbBiH(PointPair, 0, 0){f0=1}\n"
    );
    assert!(diagnostic(interpret(&nested(65))).contains("syntax nesting exceeds 64 levels"));
}

#[test]
fn native_sphere_lookup_agrees_with_sparse_smith_coordinates() {
    let output = stdout(interpret(
        r"
        let id = \x : EAbSphereH([2,5],[1,2],2,0) => x;
        let u = eabSphereGen[[2,5],[1,2],2,0,0];
        let v = eabSphereGen[[2,5],[1,2],2,0,1];
        assert id(u) == u;
        assert id(v) == v;
        assert id(add(u,v)) == add(u,v);
    ",
    ));
    assert!(output.is_empty());
}
