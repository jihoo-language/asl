mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn chain_level_octahedra_and_induced_cyclic_maps_are_native() {
    let output = stdout(example("elementary-abelian-fiber-octahedron"));
    for line in [
        "eabTwDims[FiberF, 2, 0] = free rank 0, torsion [2]",
        "eabTwDims[CompositeFiber, 2, 0] = free rank 0, torsion [4]",
        "eabTwDims[FiberG, 2, 0] = free rank 0, torsion [2]",
        "eabTwDims[NestedFiber, 3, 0] = free rank 0, torsion [2]",
        "EAbTwH(CompositeFiber, 2, 0){t0=2}",
        "EAbTwH(FiberG, 2, 0){t0=1}",
    ] {
        assert!(
            output.lines().any(|got| got == line),
            "missing {line}\n{output}"
        );
    }
    assert_eq!(
        output
            .matches("R I = id, I R + ∂S = id, S² = R S = S I = 0 verified")
            .count(),
        2
    );
    assert!(output.contains("u SignedF -> SignedComposite (degree 0, twist 1)"));
    assert!(output.contains("H SignedF -> SignedG (degree -1, twist 1)"));
    assert!(output.contains("R SignedNested -> SignedG (degree -1, twist 0)"));
}

const DECLARATIONS: &str = r"
    eabTwisted OneA[]{(1,0)}{};
    eabTwisted OneB[]{(1,0)}{};
    eabTwisted OneC[]{(1,0)}{};
    eabTwFiber FiberF(eabTwHomEntry[OneA,OneB,0,0,0,0](eabZTerm[[],0,2]{}));
    eabTwFiber FiberG(eabTwHomEntry[OneB,OneC,0,0,0,0](eabZTerm[[],0,2]{}));
";

#[test]
fn bad_brands_and_names_are_reported() {
    for (tail, expected) in [
        (
            "eabTwOctahedron OctA[OneA,Unused](FiberF,FiberG);",
            "twisted complex 'OneA' is already defined",
        ),
        (
            "eabTwOctahedron OctA[Unused,FiberG](FiberF,FiberG);",
            "twisted complex 'FiberG' is already defined",
        ),
        (
            "eabTwOctahedron OctA[Unused,Unused](FiberF,FiberG);",
            "both new fiber names must be distinct",
        ),
        (
            "eabTwOctahedron OctA[Unused,Nested](FiberG,FiberF);",
            "requires composable defining morphisms",
        ),
        (
            "eabTwOctahedron OctA[Unused,Nested](OneA,FiberG);",
            "unknown homotopy fiber 'OneA'",
        ),
        (
            "show eabTwOctU[Absent];",
            "unknown fiber octahedron 'Absent'",
        ),
        (
            "eabTwOctahedron OctA[Unused,Nested](FiberF,FiberG); eabTwisted OctA[]{}{};",
            "octahedron 'OctA' is already defined",
        ),
    ] {
        let source = format!("{DECLARATIONS}{tail}");
        let diagnostic = diagnostic(interpret(&source));
        assert!(diagnostic.contains(expected), "{source}\n{diagnostic}");
    }
}

#[test]
fn a_nested_fiber_over_the_summand_limit_is_rejected() {
    let a = vec!["(0,0)"; 24].join(",");
    let b = vec!["(0,0)"; 16].join(",");
    let source = format!(
        "eabTwisted LargeA[]{{{a}}}{{}}; eabTwisted LargeB[]{{{b}}}{{}};
         eabTwisted LargeC[]{{{b}}}{{}};
         eabTwFiber FirstFiber(zero[EAbTwHom(LargeA,LargeB,0,0)]);
         eabTwFiber SecondFiber(zero[EAbTwHom(LargeB,LargeC,0,0)]);
         eabTwOctahedron TooLarge[NewComposite,NewNested](FirstFiber,SecondFiber);"
    );
    let error = diagnostic(interpret(&source));
    assert!(
        error.contains("nested fiber allows at most 64 summands"),
        "{error}"
    );
}

#[test]
fn the_typed_octahedron_accessors_preserve_full_syntax_depth() {
    let source = |depth: usize| {
        format!(
            "{DECLARATIONS} eabTwOctahedron OctA[Composite,Nested](FiberF,FiberG); show {}eabTwOctR[OctA]{};",
            "eabTwHomD(".repeat(depth), ")".repeat(depth),
        )
    };
    assert_eq!(
        stdout(interpret(&source(64))),
        "EAbTwHom(Nested, FiberG, 63, 0){}\n"
    );
    assert!(diagnostic(interpret(&source(65))).contains("syntax nesting exceeds 64 levels"));
}
