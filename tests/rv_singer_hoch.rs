mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn singer_hoch_checks_boundaries_and_the_nonzero_tertiary_class() {
    assert_eq!(
        stdout(example("rv-singer-hoch")),
        concat!(
            "singerHochDims[2,0,0,0] = cochains 1, cycles 1, boundaries 0, cohomology 1\n",
            "singerHochDims[2,0,0,1] = cochains 2, cycles 1, boundaries 0, cohomology 1\n",
            "singerHochDims[2,0,0,2] = cochains 1, cycles 1, boundaries 1, cohomology 0\n",
            "singerHochDims[3,0,1,3] = cochains 0, cycles 0, boundaries 0, cohomology 0\n",
            "singerHochDims[3,1,1,3] = cochains 3, cycles 3, boundaries 2, cohomology 1\n",
            "SingerHH(3, 1, 1, 3){g0}\n",
            "singerHochDims[4,6,1,3] = cochains 36, cycles 21, boundaries 17, cohomology 4\n",
        )
    );
}

#[test]
fn singer_hoch_checks_types_cocycles_boundaries_and_degrees() {
    for (program, expected) in [
        (
            "show singerHHClass(singerHochGen[2,0,0,1,1]);",
            "singerHHClass requires a Hochschild cocycle",
        ),
        (
            "show singerHochPrimitive(singerHochTertiary[3,1]);",
            "singerHochPrimitive requires a Hochschild boundary",
        ),
        (
            "show singerHochPrimitive(zero[SingerHoch(2,0,0,0)]);",
            "singerHochPrimitive requires positive Hochschild arity",
        ),
        (
            "show singerHochD(singerHHGen[2,0,0,1,0]);",
            "singerHochD requires a Singer Hochschild cochain",
        ),
        (
            "show singerHHRep(singerHochGen[2,0,0,1,0]);",
            "singerHHRep requires a Singer Hochschild class",
        ),
        (
            "singerHochDims[64,1000000,0,1];",
            "statement exceeds the computation limit",
        ),
    ] {
        let error = diagnostic(interpret(program));
        assert!(error.contains(expected), "{program}\n{error}");
    }
    let arity = usize::MAX;
    let program = format!("singerHochDims[1,{arity},0,{arity}];");
    assert_eq!(
        stdout(interpret(&program)),
        format!(
            "singerHochDims[1,{arity},0,{arity}] = cochains 0, cycles 0, boundaries 0, cohomology 0\n"
        )
    );
    let error = diagnostic(interpret(&format!(
        "show singerHochD(zero[SingerHoch(1,0,0,{arity})]);"
    )));
    assert!(
        error.contains("Singer Hochschild degree is out of range"),
        "{error}"
    );
    assert_eq!(
        stdout(interpret("singerHochDims[65,0,0,65];")),
        "singerHochDims[65,0,0,65] = cochains 1, cycles 1, boundaries 1, cohomology 0\n"
    );
}

#[test]
fn singer_hoch_operations_accept_the_full_syntax_depth() {
    let nested = |depth: usize| {
        format!(
            "let value = zero[SingerHoch(0,0,0,0)]; show {}value{};",
            "singerHochD(".repeat(depth),
            ")".repeat(depth),
        )
    };
    assert_eq!(
        stdout(interpret(&nested(64))),
        "SingerHoch(0, 0, 0, 64){0}\n"
    );
    let error = diagnostic(interpret(&nested(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
