mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn native_external_and_diagonal_jet_maps_act_on_actual_tor_cycles() {
    let output = stdout(example("elementary-abelian-external-deformations"));
    for (name, order) in [
        ("Grid", 9),
        ("Diagonal", 3),
        ("GridTwo", 4),
        ("DiagonalTwo", 4),
    ] {
        for degree in [1, 2] {
            let text = format!("eabTwDims[{name}, {degree}, 0] = free rank 0, torsion [{order}]");
            assert!(output.contains(&text), "missing {text}\n{output}");
        }
    }
    for (name, degree) in [
        ("Grid", 1),
        ("Diagonal", 1),
        ("GridTwo", 1),
        ("DiagonalTwo", 2),
    ] {
        let nonzero = format!("EAbTwH({name}, {degree}, 0){{t0=");
        assert!(output.contains(&nonzero), "{nonzero}\n{output}");
    }
    assert!(
        output.contains("EAbTwCochain(DiagonalTwo, 0, 0){3: [(-1, [])], 7: [(1, [])]}"),
        "{output}"
    );
}

#[test]
fn interlaced_characters_and_signed_maps_compose_on_concrete_cochains() {
    let output = stdout(interpret(
        r"
        eabTwisted L[5]{(1,0)}{};
        eabTwisted R[1,8]{(1,0)}{};
        eabTwExternal P(L,R);
        eabTwMonomialBase Line{1}{{1}};
        eabTwMonomialBase Square{2,1}{{1,1}};
        let leftTerm = eabTwHomEntry[L,L,1,1,0,0](eabZTerm[[5],1,-1]{1});
        let rightTerm = eabTwHomEntry[R,R,1,1,0,0](eabZTerm[[1,8],1,-1]{1,0});
        let a = eabTwMultiDef[L,Line]{({1},leftTerm)};
        let b = eabTwMultiDef[R,Line]{({1},rightTerm)};
        let c = eabTwMultiExternal[P,Square](a,b);
        assert eabTwHomGet[0,0](eabTwMultiCoeff{1,0}(c)) == eabZTerm[[1,5,8],2,1]{0,1,0};
        assert eabTwHomGet[0,0](eabTwMultiCoeff{0,1}(c)) == eabZTerm[[1,5,8],1,1]{1,0,0};
        assert eabTwMultiCoeff{1,1}(c) == zero[EAbTwHom(P,P,1,3)];

        eabTwMultiModel Grid(c);
        eabTwMultiModel LA(a);
        eabTwMultiModel RB(b);
        eabTwExternal Product(LA,RB);
        let iso = eabTwMultiExternalIso[Grid,Product];
        let inv = eabTwMultiExternalInverse[Grid,Product];
        assert eabTwHomCompose(iso,inv) == eabTwHomId[Grid];
        assert eabTwHomCompose(inv,iso) == eabTwHomId[Product];

        space Choice { identity, scale };
        let choose = tab Choice -> EAbTwBasePoly(Square,2) {
            identity => eabTwBaseVar[Square,0],
            scale => eabTwBaseTerm[Square,-3]{1,0}
        };
        let make = \p : Choice => eabTwBaseMap[Square,Square](choose(p),eabTwBaseVar[Square,1]);
        let f = make(Choice.scale);
        let g = eabTwBaseMap[Square,Square](eabTwBaseTerm[Square,2]{1,0},eabTwBaseVar[Square,1]);
        let fg = eabTwBaseCompose(f,g);
        eabTwMultiModel Mid(eabTwMultiBaseChange(f,c));
        eabTwMultiModel End(eabTwMultiBaseChange(fg,c));
        let fMap = eabTwMultiBaseMap[Grid,Mid](f);
        let map = eabTwMultiBaseMap[Grid,End](fg);
        assert eabTwMultiBaseMap[Grid,Grid](make(Choice.identity)) == eabTwHomId[Grid];
        eabTwMultiModel Constant(eabTwMultiDef[P,Square]{});
        let mapAt = \p : Choice => eabTwMultiBaseMap[Constant,Constant](make(p));
        assert mapAt(Choice.identity) == eabTwHomId[Constant];
        assert eabTwHomGet[1,1](mapAt(Choice.scale)) == eabZTerm[[1,5,8],0,-3]{0,0,0};
        assert eabTwHomCompose(fMap,eabTwMultiBaseMap[Mid,End](g)) == map;
        let x = eabTwEmbed[Grid,2,2,1](eabZTerm[[1,5,8],0,1]{0,0,0});
        let y = eabTwEmbed[End,2,2,1](eabZTerm[[1,5,8],0,-6]{0,0,0});
        assert eabTwHomAct(map,x) == y;
        assert eabTwHomAct(map,eabTwD(x)) == eabTwD(y);
        ",
    ));
    assert!(output.is_empty(), "{output}");
}

const SETUP: &str = r"
    eabTwisted A[]{(1,0),(0,0)}{};
    eabTwisted B[]{(1,0),(0,0)}{};
    eabTwExternal P(A,B);
    eabTwMonomialBase Line{0}{{1}};
    eabTwMonomialBase Square{0,0}{{1,1}};
    let a = eabTwMultiDef[A,Line]{({1},eabTwHomEntry[A,A,1,0,0,1](eabZTerm[[],0,1]{}))};
    let b = eabTwMultiDef[B,Line]{};
    let c = eabTwMultiExternal[P,Square](a,b);
";

#[test]
fn nominal_factors_realizations_shapes_and_caps_are_checked() {
    for (source, expected) in [
        ("show eabTwMultiExternal[P,Square](b,a);", "expected factor 'A'"),
        ("show eabTwMultiExternal[P,Line](a,b);", "concatenate"),
        ("eabTwMonomialBase Bad{0,0}{{3,0}}; show eabTwMultiExternal[P,Bad](a,b);", "lacks monomial"),
        ("eabTwMonomialBase Bad{0,0}{{1,0}}; show eabTwMultiExternal[P,Bad](a,b);", "with 4 monomials"),
        ("eabTwMultiModel Grid(c); show eabTwMultiExternalIso[Grid,P];", "unknown regular monomial realization 'A'"),
        ("eabTwMultiModel RealA(a); eabTwMultiModel RealB(b); eabTwExternal Product(RealA,RealB);
          eabTwMultiModel BadGrid(eabTwMultiDef[P,Square]{}); show eabTwMultiExternalInverse[BadGrid,Product];",
            "actual external jet"),
        ("eabTwMultiModel Grid(c); eabTwMultiModel Wrong(eabTwMultiDef[P,Square]{});
          show eabTwMultiBaseMap[Grid,Wrong](eabTwBaseId[Square]);", "actual base-changed jet"),
        ("eabTwMultiModel Grid(c); show eabTwMultiBaseMap[Grid,Grid](eabTwBaseId[Line]);", "declared source and target"),
        ("eabTwMonomialBase Wide{0}{{22}}; let l = eabTwMultiDef[A,Wide]{}; let r = eabTwMultiDef[B,Wide]{};
          show eabTwMultiExternal[P,Square](l,r);", "529 monomials, above the limit 512"),
        ("eabTwMonomialBase Big{0}{{32}}; let l = eabTwMultiDef[A,Big]{}; eabTwMultiModel Large(l);", "64"),
    ] {
        let err = diagnostic(interpret(&format!("{SETUP} {source}")));
        assert!(err.contains(expected), "{source}\n{err}");
    }
}

#[test]
fn empty_models_and_unrepresentable_signed_entries_are_exact() {
    let output = stdout(interpret(
        r"
        eabTwisted E[]{}{};
        eabTwisted U[]{(0,0)}{};
        eabTwExternal P(E,U);
        eabTwMonomialBase Point{}{{}};
        let e = eabTwMultiDef[E,Point]{};
        let u = eabTwMultiDef[U,Point]{};
        let c = eabTwMultiExternal[P,Point](e,u);
        eabTwMultiModel Grid(c);
        eabTwMultiModel Zero(e);
        eabTwMultiModel Unit(u);
        eabTwExternal Product(Zero,Unit);
        assert eabTwMultiExternalIso[Grid,Product] == zero[EAbTwHom(Grid,Product,0,0)];
        assert eabTwMultiExternalInverse[Grid,Product] == zero[EAbTwHom(Product,Grid,0,0)];
        assert eabTwMultiBaseMap[Grid,Grid](eabTwBaseId[Point]) == eabTwHomId[Grid];
        ",
    ));
    assert!(output.is_empty(), "{output}");
    let source = format!(
        "
        eabTwisted L[5]{{(0,0)}}{{}};
        eabTwisted R[]{{(1,0)}}{{}};
        eabTwExternal P(L,R);
        eabTwMonomialBase Line{{1}}{{{{1}}}};
        eabTwMonomialBase Point{{}}{{{{}}}};
        let term = eabTwHomEntry[L,L,1,1,0,0](eabZTerm[[5],1,{}]{{1}});
        let a = eabTwMultiDef[L,Line]{{({{1}},term)}};
        let b = eabTwMultiDef[R,Point]{{}};
        show eabTwMultiExternal[P,Line](a,b);
        ",
        i128::MIN
    );
    let err = diagnostic(interpret(&source));
    assert!(err.contains("signed i128 range"), "{err}");
}
