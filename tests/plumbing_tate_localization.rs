mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn tate_localization_certifies_free_pairs_and_both_kinds_of_core() {
    assert_eq!(
        stdout(example("plumbing-tate-localization")),
        concat!(
            "plumbTateLocalization[Ell,2,0,0,1] = fixed cube none, ambient cells 8, core cells 0, free pairs 4, ambient rank 0, core rank 0, fixed-point rank 0, retraction [], augmentation [], perturbation depth 1, defect bound 0, verified = yes\n",
            "plumbTateContract[Ell,2,0,0,1,6] = r [], S [(1, 0, -1), (0, 4, 1)], perturbation depth 1, defect bound 0, verified = yes\n",
            "plumbTateContract[Ell,3,0,0,1,22] = r [], S [(1, 0, 1), (0, 4, -1), (-1, 15, -1)], perturbation depth 2, defect bound 0, verified = yes\n",
            "plumbTateLocalization[Line,1,1,1,1] = fixed cube 0 anchor [0] direction mask 0 faces 1, ambient cells 5, core cells 1, free pairs 2, ambient rank 1, core rank 1, fixed-point rank 1, retraction [{0: 1}], augmentation [{0: 1}], perturbation depth 0, defect bound 0, verified = yes\n",
            "plumbTateContract[Line,1,1,0,1,4] = r [(0, 0, 1)], S [(0, 3, -1)], perturbation depth 0, defect bound 0, verified = yes\n",
            "plumbTateLocalization[Line,1,0,0,-1] = fixed cube 2 anchor [0] direction mask 1 faces 3, ambient cells 3, core cells 3, free pairs 0, ambient rank 1, core rank 1, fixed-point rank 1, retraction [{0: 1}], augmentation [{0: 1}], perturbation depth 0, defect bound 0, verified = yes\n",
            "plumbTateContract[Line,1,0,-170141183460469231731687303715884105728,-1,2] = r [(-170141183460469231731687303715884105729, 2, 1)], S [], perturbation depth 0, defect bound 0, verified = yes\n",
        )
    );
}

#[test]
fn tate_localization_handles_empty_and_rejects_invalid_inputs() {
    let declarations = r"
        plumbing Line{-2}{};
        plumbing Odd{-3}{};
        plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
    ";
    assert_eq!(
        stdout(interpret(&format!(
            "{declarations} plumbTateLocalization[Line,1,-1,-3,1]{{0}};"
        ))),
        "plumbTateLocalization[Line,1,-1,-3,1] = fixed cube none, ambient cells 0, core cells 0, free pairs 0, ambient rank 0, core rank 0, fixed-point rank 0, retraction [], augmentation [], perturbation depth 0, defect bound 0, verified = yes\n"
    );
    for (query, expected) in [
        (
            "plumbTateLocalization[Line,0,0,0,1]{0};",
            "at least one copy",
        ),
        (
            "plumbTateLocalization[Line,1,0,0,0]{0};",
            "Tate coefficient sign must be 1 or -1",
        ),
        (
            "plumbTateLocalization[Odd,1,0,0,-1]{1};",
            "requires a self-conjugate characteristic class",
        ),
        (
            "plumbTateLocalization[Ell,12,0,0,1]{0,0,0,0,1};",
            "storage limit",
        ),
        (
            "plumbTateContract[Line,1,0,0,1,1]{0};",
            "Tate chain index is out of range",
        ),
        (
            "plumbTateContract[Line,1,-1,0,1,0]{0};",
            "Tate chain index is out of range",
        ),
        (
            "plumbTateContract[Line,1,0,0,1,0]{0,0};",
            "characteristic vector",
        ),
    ] {
        let error = diagnostic(interpret(&format!("{declarations} {query}")));
        assert!(error.contains(expected), "{query}\n{error}");
    }
}
