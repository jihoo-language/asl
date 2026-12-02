mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn distinguishes_marginal_and_joint_removability_and_labels_mixed_detectors() {
    assert_eq!(
        stdout(example("rv-singer-joint-gauge")),
        concat!(
            "singerJointGauge[3,6] = pairs 4, triples 3, parameters 5, symmetry (target 4, rank 2, removable yes), associativity (target 3, rank 3, removable yes), joint (target 7, rank 3, removable no)\n",
            "singerJointWitness[3,6] = detector symmetry [([(2, 3, 0), (1, 3, 0)], 0)], associativity [([(1, 3, 0), (1, 0, 0), (1, 3, 0)], 0)], pairing = 1\n",
            "singerJointGauge[4,2] = pairs 2, triples 6, parameters 8, symmetry (target 2, rank 1, removable yes), associativity (target 6, rank 5, removable yes), joint (target 8, rank 5, removable yes)\n",
            "singerJointWitness[4,2] = correction [], verified = yes\n",
            "singerJointGauge[2,0] = pairs 1, triples 0, parameters 1, symmetry (target 1, rank 0, removable no), associativity (target 0, rank 0, removable yes), joint (target 1, rank 0, removable no)\n",
            "singerJointWitness[2,0] = detector symmetry [([(1, 0, 0), (1, 0, 0)], 0)], associativity [], pairing = 1\n",
        )
    );
}

#[test]
fn checks_empty_invalid_and_zero_target_slices() {
    assert_eq!(
        stdout(interpret("singerJointGauge[2,5]; singerJointGauge[3,0]; singerJointWitness[2,5];")),
        concat!(
            "singerJointGauge[2,5] = pairs 0, triples 0, parameters 0, symmetry (target 0, rank 0, removable yes), associativity (target 0, rank 0, removable yes), joint (target 0, rank 0, removable yes)\n",
            "singerJointGauge[3,0] = pairs 2, triples 1, parameters 1, symmetry (target 0, rank 0, removable yes), associativity (target 0, rank 0, removable yes), joint (target 0, rank 0, removable yes)\n",
            "singerJointWitness[2,5] = correction [], verified = yes\n",
        )
    );
    for (source, expected) in [
        (
            "singerJointGauge[1,0];".to_owned(),
            "total rank at least two",
        ),
        (
            "singerJointWitness[2,-1];".to_owned(),
            "a nonnegative decimal integer",
        ),
        (
            format!("singerJointGauge[2,{}];", usize::MAX),
            "Singer transfer degree is out of range",
        ),
        (
            format!("singerJointWitness[{},0];", usize::BITS + 1),
            "Singer transfer variable count is out of range",
        ),
    ] {
        let error = diagnostic(interpret(&source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
}
