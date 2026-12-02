mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn integral_top_profiles_and_lifts_use_native_quotient_cycles() {
    let output = stdout(example("elementary-abelian-twisted-filtration"));
    for line in [
        "  level 3 image Z, index 1",
        "  level 2 image 2Z, index 2, successive index 2",
        "  level 1 image 4Z, index 4, successive index 2",
        "  level 0 image 8Z, index 8, successive index 2",
        "eabTwTopWitness[CubeLevels] = no top lift at level 1, top coordinate 2 has residue 2 modulo 4",
        "eabTwTopWitness[CubeLevels] = no top lift at level 0, top coordinate 4 has residue 4 modulo 8",
        "eabTwTopWitness[CubeLevels] = survives every threshold",
        "  level 10 image rank 1/1, basis [[0]]",
        "  level 2 image rank 0/1, basis [], successive rank 1",
        "eabTwTopWitness[TorsionLevels] = no top lift at level 2, F2 detector on Smith coordinates [0] evaluates to 1",
        "  level 0 image 0 in Z, successive quotient Z",
        "eabTwTopWitness[ZeroEdge] = no top lift at level 0, image zero in Z excludes 1",
    ] {
        assert!(output.lines().any(|actual| actual == line), "{line}\n{output}");
    }
}

#[test]
fn top_edge_reports_filtration_errors_and_missing_lifts() {
    let fixture = r"
        eabTwisted K[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,1]{})};
        let x = eabZClass(eabZTerm[[],0,1]{});
    ";
    let setup = "eabTwFiltration F(K){2,9};";
    for (source, expected) in [
        ("eabTwFiltration F(K){1};", "one level per summand"),
        ("eabTwFiltration F(K){1,1};", "unique top summand"),
        (
            "eabTwFiltration F(K){2,1};",
            "must strictly lower the filtration level",
        ),
        (
            "eabTwFiltration F(Unknown){0,1};",
            "unknown twisted complex",
        ),
        (
            "show eabTwTopLift[F,10](x);",
            "threshold 10 exceeds the top level 9",
        ),
        ("show eabTwTopLift[F,2](x);", "image zero in Z excludes 1"),
        ("show eabTwTotalLift[F](x);", "no top lift at level 2"),
        (
            "show eabTwSliceComponent[0](eabTwSliceRep(eabTwTopLift[F,9](x)));",
            "summand is absent from the filtration slice",
        ),
        (
            "show eabTwTopProject(zero[EAbTwH(K,0,0)]);",
            "requires an EAbTwSliceH class",
        ),
        (
            "eabTwTopProfile[F,0,1];",
            "character mask 1 exceeds 0 selected variables",
        ),
    ] {
        let program = if source.starts_with("eabTwFiltration") {
            format!("{fixture}{source}")
        } else {
            format!("{fixture}{setup}{source}")
        };
        let error = diagnostic(interpret(&program));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let shifted = "eabTwisted K[]{(2,0)}{}; eabTwFiltration F(K){100}; eabTwTopProfile[F,1,0];";
    assert!(diagnostic(interpret(shifted)).contains("negative internal degree"));
}

#[test]
fn equivalent_thresholds_have_one_type_and_syntax_depth_stays_bounded() {
    let prefix =
        "eabTwisted K[]{(0,0)}{}; eabTwFiltration F(K){9}; let z = zero[EAbTwSliceH(F,0,0,0)];";
    let pairs = "eabTwSliceClass(eabTwSliceRep(".repeat(32);
    let close = ")".repeat(64);
    let valid = format!("{prefix} show {pairs}z{close};");
    assert_eq!(stdout(interpret(&valid)), "EAbTwSliceH(F, 9, 0, 0){}\n");
    let invalid = format!("{prefix} show eabTwSliceRep({pairs}z{close});");
    assert!(diagnostic(interpret(&invalid)).contains("syntax nesting exceeds 64 levels"));
}
