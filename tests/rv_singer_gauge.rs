mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn reports_a_shared_bilinear_correction_and_a_simultaneous_detector() {
    assert_eq!(
        stdout(example("rv-singer-gauge")),
        concat!(
            "singerGauge[3,1] = triples 3, target 3, parameters 3, rank 2, residual [([(1, 0, 0), (1, 1, 0), (1, 0, 0)], 0)], removable no\n",
            "singerGaugeWitness[3,1] = detector [([(1, 0, 0), (1, 1, 0), (1, 0, 0)], 0)], pairing = 1\n",
            "singerGauge[3,6] = triples 3, target 3, parameters 5, rank 3, residual [], removable yes\n",
            "singerGaugeWitness[3,6] = correction [((1, 0, 0), (2, 6, 0), 0), ((1, 3, 0), (1, 3, 0), 0), ((1, 3, 0), (2, 3, 0), 0)], verified = yes\n",
            "singerGauge[4,6] = triples 18, target 18, parameters 13, rank 9, residual [([(1, 0, 0), (1, 0, 0), (2, 6, 0)], 0), ",
            "([(1, 0, 0), (1, 3, 0), (2, 3, 0)], 0), ([(1, 3, 0), (1, 0, 0), (2, 3, 0)], 0), ([(1, 3, 0), (2, 0, 0), (1, 3, 0)], 0)], removable no\n",
            "singerGaugeWitness[4,6] = detector [([(1, 3, 0), (2, 0, 0), (1, 3, 0)], 0), ([(1, 3, 0), (2, 2, 0), (1, 1, 0)], 0), ([(2, 2, 0), (1, 1, 0), (1, 3, 0)], 0)], pairing = 1\n",
        )
    );
}

#[test]
fn handles_empty_slices_and_rejects_invalid_bidegrees() {
    assert_eq!(
        stdout(interpret("singerGauge[3,12]; singerGaugeWitness[3,0];")),
        concat!(
            "singerGauge[3,12] = triples 0, target 0, parameters 0, rank 0, residual [], removable yes\n",
            "singerGaugeWitness[3,0] = correction [], verified = yes\n",
        )
    );
    for (query, expected) in [
        ("singerGauge[2,0];".to_owned(), "total rank at least three"),
        (
            "singerGaugeWitness[3,-1];".to_owned(),
            "a nonnegative decimal integer",
        ),
        (
            format!("singerGauge[3,{}];", usize::MAX),
            "Singer transfer degree is out of range",
        ),
        (
            format!("singerGauge[{},0];", usize::BITS + 1),
            "Singer transfer variable count is out of range",
        ),
    ] {
        let error = diagnostic(interpret(&query));
        assert!(error.contains(expected), "{query}\n{error}");
    }
}
