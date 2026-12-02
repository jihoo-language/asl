use std::io::Write;
use std::process::{Command, Stdio};

fn run(input: &str) -> (bool, String, String) {
    let mut child = Command::new(env!("CARGO_BIN_EXE_asl"))
        .arg("-")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    (
        output.status.success(),
        String::from_utf8(output.stdout).unwrap(),
        String::from_utf8(output.stderr).unwrap(),
    )
}

fn success(input: &str) -> String {
    let (ok, stdout, stderr) = run(input);
    assert!(ok, "{stderr}\n{stdout}");
    stdout
}

fn failure(input: &str, diagnostic: &str) {
    let (ok, stdout, stderr) = run(input);
    assert!(!ok, "{stdout}");
    assert!(stderr.contains(diagnostic), "{stderr}");
}

#[test]
fn certified_nilpotent_and_nonnilpotent_perturbations() {
    let output = success(include_str!(
        "../examples/elementary-abelian-perturbation.asl"
    ));
    for part in [
        "(Hδ)^3 = 0",
        "supplied two-sided inverse",
        "eabTwDims[NilNext, 1, 0] = free rank 0, torsion [30]",
        "eabTwDims[InvNext, 1, 0] = free rank 0, torsion [13]",
        "eabTwDims[Iterated, 1, 0] = free rank 0, torsion [7]",
    ] {
        assert!(output.contains(part), "{output}");
    }
}

#[test]
fn reindexing_uses_the_actual_sum_and_conjugates_maps() {
    let output = success(
        r#"
        let line = eabEulerZ[[3]]{1};
        eabTwisted Source[3]{(0,0),(0,1)}{(0,1,line)};
        eabTwMorse Reduced(Source){};
        let delta = add(eabTwHomEntry[Source,Source,1,0,0,1](neg(line)),
            eabTwHomEntry[Source,Source,1,0,1,0](line));
        eabTwPerturb Next[NewSource](Reduced,delta,1);
        eabTwPerturbData[Next];
        let unit = eabZTerm[[3],0,1]{0};
        let oldTarget = eabTwEmbed[NewSource,0,0,1](unit);
        assert eabTwComponent[0](eabTwD(oldTarget)) == line;
        assert eabTwHomAct(eabTwPerturbP[Next],oldTarget) == eabTwEmbed[Next,0,0,1](unit);
        assert eabTwHomGet[1,0](eabTwPerturbEpsilon[Next]) == line;
        assert eabTwHomCompose(eabTwPerturbI[Next],eabTwPerturbP[Next]) == eabTwHomId[Next];

        // The retained slots move to different positions in the two reordered carriers.
        eabTwisted Crossing[]{(1,0),(0,0),(1,0),(0,0)}{(0,3,eabZTerm[[],0,1]{})};
        eabTwMorse CrossReduced(Crossing){(0,3)};
        let move = eabTwHomEntry[Crossing,Crossing,1,0,2,1](eabZTerm[[],0,2]{});
        eabTwPerturb CrossNext[CrossSource](CrossReduced,move,1);
        eabTwPerturbData[CrossNext];
        assert eabTwHomGet[1,0](eabTwPerturbI[CrossNext]) == eabZTerm[[],0,1]{};
        assert eabTwHomGet[2,1](eabTwPerturbI[CrossNext]) == eabZTerm[[],0,1]{};
    "#,
    );
    assert!(
        output.contains("source original slots [1, 0], reduced original slots [1, 0]"),
        "{output}"
    );
    assert!(
        output.contains("source original slots [0, 2, 1, 3], reduced original slots [1, 0]"),
        "{output}"
    );
}

#[test]
fn bad_certificates_and_obstructions_have_coordinates() {
    let pivot = r#"
        let one = eabZTerm[[],0,1]{};
        let two = eabZTerm[[],0,2]{};
        eabTwisted Source[]{(1,0),(0,0)}{(0,1,one)};
        eabTwMorse Reduced(Source){(0,1)};
        let sign = eabTwHomEntry[Source,Source,1,0,0,1](neg(two));
        let double = eabTwHomEntry[Source,Source,1,0,0,1](one);
    "#;
    failure(
        &format!("{pivot} eabTwPerturb Next[NewSource](Reduced,sign,3);"),
        "(Hδ)^3 is nonzero at entry (1, 1)",
    );
    failure(
        &format!("{pivot} eabTwPerturb Next[NewSource](Reduced,sign,0);"),
        "positive nilpotence exponent",
    );
    failure(
        &format!("{pivot} eabTwPerturbInverse Next[NewSource](Reduced,double,eabTwHomId[Source]);"),
        "(1 + Hδ)U ≠ id at entry (1, 1)",
    );
    failure(
        &format!("{pivot} eabTwPerturbInverse Next[NewSource](Reduced,sign,one);"),
        "expected EAbTwHom(Source, Source, 0, 0) for the inverse",
    );
    failure(
        &format!("{pivot} eabTwPerturb Next[Next](Reduced,sign,1);"),
        "distinct fresh complex names",
    );
    failure(
        &format!("{pivot} eabTwPerturb Next[Source](Reduced,sign,1);"),
        "already defined",
    );
    failure(
        &format!("{pivot} eabTwPerturb Next[NewSource](Source,sign,1);"),
        "unknown twisted contraction",
    );
    failure(
        &format!("{pivot} eabTwPerturb Next[NewSource](Reduced,eabTwHomId[Source],1);"),
        "expected EAbTwHom(Source, Source, 1, 0) for the perturbation",
    );
    failure(
        r#"
        eabTwisted Source[]{(2,0),(1,0),(0,0)}{};
        eabTwMorse Reduced(Source){};
        let one = eabZTerm[[],0,1]{};
        let delta = add(eabTwHomEntry[Source,Source,1,0,0,1](one),
            eabTwHomEntry[Source,Source,1,0,1,2](one));
        eabTwPerturb Next[NewSource](Reduced,delta,1);
    "#,
        "source perturbation has nonzero Maurer–Cartan curvature at entry (0, 2)",
    );
    failure(
        r#"
        eabTwisted Source[3]{(0,0)}{};
        eabTwMorse Reduced(Source){};
        let delta = eabTwHomEntry[Source,Source,1,0,0,0](eabZTerm[[3],0,2]{1});
        eabTwPerturb Next[NewSource](Reduced,delta,1);
    "#,
        "nonzero entry cycle [0, 0] in original slots",
    );
}

#[test]
fn wide_cancellation_empty_carriers_and_limits() {
    let output = success(
        r#"
        let huge = eabZTerm[[],0,170141183460469231731687303715884105727]{};
        let two = eabZTerm[[],0,2]{};
        eabTwisted Source[]{(2,0),(1,0),(0,0)}{(0,1,huge)};
        eabTwMorse Reduced(Source){};
        let delta = add(eabTwHomEntry[Source,Source,1,0,0,1](neg(huge)),
            eabTwHomEntry[Source,Source,1,0,1,2](two));
        eabTwPerturb Next[NewSource](Reduced,delta,1);
        eabTwDims[Next,1,0];
        eabTwisted Empty[]{ }{};
        eabTwMorse EmptyReduced(Empty){};
        eabTwPerturb EmptyNext[EmptySource](EmptyReduced,zero[EAbTwHom(Empty,Empty,1,0)],1);
        assert eabTwPerturbU[EmptyNext] == eabTwHomId[Empty];
        card (\x : EAbTwH(EmptyNext,0,0) => S.hi);
    "#,
    );
    assert!(
        output.contains("eabTwDims[Next, 1, 0] = free rank 0, torsion [2]"),
        "{output}"
    );
    failure(
        r#"
        let one = eabZTerm[[],0,1]{};
        let huge = eabZTerm[[],0,170141183460469231731687303715884105727]{};
        eabTwisted Source[]{(1,0),(0,0)}{(0,1,huge)};
        eabTwMorse Reduced(Source){};
        eabTwPerturb Next[NewSource](Reduced,eabTwHomEntry[Source,Source,1,0,0,1](one),1);
    "#,
        "i128",
    );
    failure(
        r#"
        let one = eabZTerm[[],0,1]{};
        eabTwisted Source[]{(1,0),(0,0)}{(0,1,one)};
        eabTwMorse Reduced(Source){(0,1)};
        let delta = eabTwHomEntry[Source,Source,1,0,0,1](one);
        eabTwPerturb Next[NewSource](Reduced,delta,1000000000);
    "#,
        "computation limit",
    );
}

#[test]
fn supplied_inverse_audit_uses_wide_matrix_products() {
    success(
        r#"
        let one = eabZTerm[[],0,1]{};
        let huge = eabZTerm[[],0,170141183460469231731687303715884105726]{};
        let b = add(huge,neg(one));
        let c = add(b,neg(one));
        let d = add(c,neg(one));
        eabTwisted Source[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,one),(1,3,one)};
        eabTwMorse Reduced(Source){(0,2),(1,3)};
        let delta = add(
            add(eabTwHomEntry[Source,Source,1,0,0,2](b),eabTwHomEntry[Source,Source,1,0,0,3](b)),
            add(eabTwHomEntry[Source,Source,1,0,1,2](b),eabTwHomEntry[Source,Source,1,0,1,3](d)));
        let u = add(
            add(eabTwHomEntry[Source,Source,0,0,0,0](one),eabTwHomEntry[Source,Source,0,0,1,1](one)),
            add(add(eabTwHomEntry[Source,Source,0,0,2,2](neg(c)),eabTwHomEntry[Source,Source,0,0,2,3](b)),
                add(eabTwHomEntry[Source,Source,0,0,3,2](b),eabTwHomEntry[Source,Source,0,0,3,3](neg(huge)))));
        eabTwPerturbInverse Next[NewSource](Reduced,delta,u);
        assert eabTwHomGet[2,1](eabTwPerturbH[Next]) == b;
        assert eabTwHomGet[3,1](eabTwPerturbH[Next]) == neg(huge);
    "#,
    );
}

#[test]
fn declarations_and_registered_morphisms_respect_the_syntax_depth_limit() {
    let setup = r#"
        eabTwisted Source[]{(0,0)}{};
        eabTwMorse Reduced(Source){};
        let zeroDelta = zero[EAbTwHom(Source,Source,1,0)];
    "#;
    let nested = |name, depth| format!("{}{name}{}", "neg(".repeat(depth), ")".repeat(depth));
    let declaration = |depth| {
        let delta = nested("zeroDelta", depth);
        format!("{setup} eabTwPerturb Next[NewSource](Reduced,{delta},1);")
    };
    let assertion = |depth| {
        let setup = declaration(0);
        let expression = nested("eabTwPerturbI[Next]", depth);
        format!("{setup} assert {expression} == eabTwPerturbI[Next];")
    };
    success(&declaration(64));
    success(&assertion(64));
    failure(&declaration(65), "syntax nesting exceeds 64 levels");
    failure(&assertion(65), "syntax nesting exceeds 64 levels");
}
