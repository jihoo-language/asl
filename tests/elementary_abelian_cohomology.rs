mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn integral_euler_class_is_the_twisted_bockstein_of_the_last_six_lines() {
    let out = stdout(example("elementary-abelian-cohomology"));
    assert_eq!(out, concat!(
        "eabHDims[[7], 0, 0] = free rank 1, torsion []\n",
        "eabHDims[[7], 0, 1] = free rank 0, torsion []\n",
        "eabHDims[[7], 1, 1] = free rank 0, torsion [2]\n",
        "EAbH([7], 1, 1){t0=1}\n",
        "EAbCochain([7], 1, 1){(1, [1])}\n",
        "eabHDims[[0, 1, 2], 7, 0] = free rank 0, torsion [2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]\n",
        "EAbH([0, 1, 2], 7, 0){t4=1, t6=1, t7=1, t11=1}\n",
    ));
}

#[test]
fn classes_canonicalize_and_primitives_apply_to_runtime_values() {
    let source = r"
        let classify = \f : RVPoly([2,5],1) => eabZClass(eabBocksteinCochain[0](f));
        let lift = \a : EAbH([2,5],2,0) => eabZRep(a);
        let solve = \a : EAbH([2,5],2,0) => eabZPrimitive(add(eabZRep(a),eabZRep(a)));
        let beta = \f : RVPoly([2,5],1) => eabBockstein[0](f);
        let original = eabZTerm[[2,5],0,-3]{2,0};
        let class = eabZClass(original);
        let representative = lift(class);
        assert class == beta(rvmon[[2,5]]{1,0});
        assert class == classify(rvmon[[2,5]]{1,0});
        assert eabZClass(representative) == class;
        let defect = add(original,neg(representative));
        assert eabZD(eabZPrimitive(defect)) == defect;
        assert eabZD(solve(class)) == add(representative,representative);
        assert add(class,class) == zero[EAbH([2,5],2,0)];
        assert neg(class) == class;
        assert (\a : EAbH([2,5],2,0) => add(a,a))
            == (\a : EAbH([2,5],2,0) => zero[EAbH([2,5],2,0)]);
        assert eabHScale[-170141183460469231731687303715884105728](class) == zero[EAbH([2,5],2,0)];
        assert eabHScale[170141183460469231731687303715884105727](class) == class;
        let a = eabHGen[[],0,0,0];
        let b = eabHScale[-170141183460469231731687303715884105728](a);
        assert eabZRep(b) == eabZTerm[[],0,-170141183460469231731687303715884105728]{};
        let coefficient = rvmon[[2,5]]{2,1};
        let w = rvmon[[2,5]]{1,0};
        assert eabZMod2(eabBocksteinCochain[1](coefficient))
            == add(act(sq[1],coefficient),rvMul(w,coefficient));
        assert eabBockstein[3](zero[RVPoly([2,5],1)]) == zero[EAbH([2,5],2,3)];
        let u = eabZTerm[[2,5],3,-170141183460469231731687303715884105728]{0,1};
        let v = eabZTerm[[2,5],3,-170141183460469231731687303715884105728]{1,0};
        let cycle = add(u,v);
        assert eabZClass(cycle) == zero[EAbH([2,5],1,3)];
        assert eabZD(eabZPrimitive(cycle)) == cycle;
        eabHDims[[],8,0];
    ";
    assert_eq!(
        stdout(interpret(source)),
        "eabHDims[[], 8, 0] = free rank 0, torsion []\n"
    );
}

#[test]
fn rejects_bad_degrees_types_boundaries_and_coefficients() {
    for (source, expected) in [
        (
            "show eabZPrimitive(zero[EAbCochain([0],0,0)]);",
            "positive cochain degree",
        ),
        ("show eabHGen[[0],0,1,0];", "generator 0 is outside 0..0"),
        ("show eabZClass(eabZTerm[[0],0,1]{1});", "requires a cycle"),
        (
            "show eabZPrimitive(eabZTerm[[0],0,1]{2});",
            "requires a boundary",
        ),
        (
            "show eabZRep(eabZTerm[[0],0,1]{2});",
            "requires an EAbH class",
        ),
        (
            "show eabBockstein[0](eabZTerm[[0],0,1]{2});",
            "requires an RVPoly polynomial",
        ),
        (
            "show eabBockstein[2](rvmon[[0]]{0});",
            "character mask 2 exceeds 1 selected variables",
        ),
        (
            "show neg(eabHScale[-170141183460469231731687303715884105728](eabHGen[[],0,0,0]));",
            "signed 128-bit coefficient range",
        ),
        (
            "eabHDims[[0,1,2],1000000,0];",
            "exceeds the enumeration limit",
        ),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let source = format!(
        "show eabBocksteinCochain[0](zero[RVPoly([0],{0})]);",
        usize::MAX
    );
    assert!(diagnostic(interpret(&source)).contains("degree is out of range"));
}

#[test]
fn class_and_representative_operators_accept_the_full_syntax_depth() {
    let nested = |depth: usize| {
        let mut wrappers = String::new();
        for i in 0..depth {
            wrappers.push_str(if i % 2 == 0 { "eabZRep(" } else { "eabZClass(" });
        }
        let base = if depth % 2 == 0 { "c" } else { "a" };
        format!(
            "let c = eabZTerm[[],0,5]{{}}; let a = eabZClass(c); show {wrappers}{base}{};",
            ")".repeat(depth),
        )
    };
    assert_eq!(
        stdout(interpret(&nested(64))),
        "EAbCochain([], 0, 0){(5, [])}\n"
    );
    assert!(diagnostic(interpret(&nested(65))).contains("syntax nesting exceeds 64 levels"));
}
