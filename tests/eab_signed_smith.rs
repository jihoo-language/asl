#[allow(dead_code)]
mod common;

use common::{diagnostic, interpret, stdout};

#[test]
fn signed_smith_projection_and_filling_accept_the_negative_endpoint() {
    let source = format!(
        r"
        eabTwisted K[]{{(1,0),(0,0)}}{{(0,1,eabZTerm[[],0,-2]{{}})}};
        let z = eabTwEmbed[K,1,0,0](eabZTerm[[],0,{}]{{}});
        assert eabTwClass(z) == zero[EAbTwH(K,1,0)];
        let h = eabTwPrimitive(z);
        assert h == eabTwEmbed[K,0,0,1](eabZTerm[[],0,{}]{{}});
        assert eabTwD(h) == z;
        ",
        i128::MIN,
        -(i128::MIN / 2),
    );
    assert!(stdout(interpret(&source)).is_empty());
}

#[test]
fn endpoint_reduction_keeps_nonzero_free_and_torsion_coordinates() {
    let source = format!(
        r"
        eabTwisted K[]{{(1,0),(1,0),(0,0)}}{{(0,2,eabZTerm[[],0,-3]{{}})}};
        let free = eabTwEmbed[K,1,0,1](eabZTerm[[],0,17]{{}});
        let z = add(eabTwEmbed[K,1,0,0](eabZTerm[[],0,{}]{{}}),free);
        let reduced = add(eabTwEmbed[K,1,0,0](eabZTerm[[],0,{}]{{}}),free);
        assert eabTwClass(z) == eabTwClass(reduced);
        eabTwDims[K,1,0];
        show eabTwClass(z);
        ",
        i128::MIN,
        i128::MIN.rem_euclid(3)
    );
    let output = stdout(interpret(&source));
    assert!(output.contains("eabTwDims[K, 1, 0] = free rank 1, torsion [3]"));
    assert!(output.contains("f0=17, t0="), "{output}");
    let error = diagnostic(interpret(&format!("{source}\nshow eabTwPrimitive(z);")));
    assert!(error.contains("requires a boundary"), "{error}");
}

#[test]
fn sparse_high_rank_projection_and_large_singleton_lookup_keep_working() {
    let free = vec!["(0,0)"; 64].join(",");
    let shifts = format!(
        "{},{}",
        vec!["(1,0)"; 32].join(","),
        vec!["(0,0)"; 32].join(",")
    );
    let edges = (0..32)
        .map(|i| format!("({i},{},eabZTerm[[],0,-1]{{}})", 32 + i))
        .collect::<Vec<_>>()
        .join(",");
    let source = format!(
        r"
        eabTwisted Wide[]{{{free}}}{{}};
        eabTwExtDims[Wide,Wide,0,0];
        let g = eabTwExtGen[Wide,Wide,0,0,4095];
        assert eabTwExtClass(eabTwExtRep(g)) == g;
        eabTwisted Contractible[]{{{shifts}}}{{{edges}}};
        let same = \z : EAbTwH(Contractible,1,0) => z;
        assert same(zero[EAbTwH(Contractible,1,0)]) == zero[EAbTwH(Contractible,1,0)];
        eabTwDims[Contractible,1,0];
        "
    );
    assert_eq!(
        stdout(interpret(&source)),
        concat!(
            "eabTwExtDims[Wide, Wide, 0, 0] = free rank 4096, torsion []\n",
            "eabTwDims[Contractible, 1, 0] = free rank 0, torsion []\n"
        )
    );
}

#[test]
fn primitive_accumulation_keeps_opposite_endpoint_terms_until_they_cancel() {
    let source = format!(
        r"
        eabTwisted K[]{{(1,0),(1,0),(0,0),(0,0)}}{{
            (0,2,eabZTerm[[],0,1]{{}}),(0,3,eabZTerm[[],0,2]{{}}),(1,3,eabZTerm[[],0,1]{{}})
        }};
        let z = add(eabTwEmbed[K,1,0,0](eabZTerm[[],0,{}]{{}}),eabTwEmbed[K,1,0,1](eabZTerm[[],0,{}]{{}}));
        assert eabTwClass(z) == zero[EAbTwH(K,1,0)];
        let h = eabTwPrimitive(z);
        assert h == eabTwEmbed[K,0,0,3](eabZTerm[[],0,{}]{{}});
        assert eabTwD(h) == z;
        ",
        i128::MIN,
        i128::MIN / 2,
        i128::MIN / 2,
    );
    assert!(stdout(interpret(&source)).is_empty());
}
