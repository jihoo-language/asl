mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn star_barcodes_record_mergers_and_a_finite_one_cycle() {
    assert_eq!(
        stdout(example("plumbing-persistence")),
        concat!(
            "plumbBarcode[Ell,-1] = []\n",
            "plumbBarcode[Ell,0] = [H0 [0,0] (through cutoff), H0 [0,0] (through cutoff)]\n",
            "plumbBarcode[Ell,1] = [H0 [0,1), H0 [0,1] (through cutoff)]\n",
            "RVCycloQ(1){[1] / 1}\n",
            "plumbBarcode[Joined,1] = [H0 [0,1), H0 [0,1), H0 [0,1), H0 [0,1] (through cutoff), H1 [1,1] (through cutoff)]\n",
            "plumbBarcode[Joined,2] = [H0 [0,1), H0 [0,1), H0 [0,1), H0 [0,2] (through cutoff), H1 [1,2)]\n",
            "RVCycloQ(1){[1] / 1}\n",
            "RVCycloQ(1){[] / 1}\n",
        )
    );
}

#[test]
fn rank_handles_negative_levels_empty_sources_and_large_degrees() {
    let program = r"
        plumbing P{-2}{};
        plumbBarcode[P,0]{4};
        show plumbPersistentRank[P,0,-2,0]{4};
        show plumbPersistentRank[P,0,-1,0]{4};
        show plumbPersistentRank[P,2,-1,0]{4};
    ";
    assert_eq!(
        stdout(interpret(program)),
        concat!(
            "plumbBarcode[P,0] = [H0 [-1,0] (through cutoff)]\n",
            "RVCycloQ(1){[] / 1}\n",
            "RVCycloQ(1){[1] / 1}\n",
            "RVCycloQ(1){[] / 1}\n",
        )
    );
}

#[test]
fn malformed_barcode_and_rank_queries_report_diagnostics() {
    for (query, message) in [
        (
            "show plumbPersistentRank[P,0,170141183460469231731687303715884105727,170141183460469231731687303715884105726]{0};",
            "plumbing persistent rank requires source level at most target level",
        ),
        (
            "plumbBarcode[P,170141183460469231731687303715884105728]{0};",
            "plumbing level exceeds the signed i128 range",
        ),
        (
            "plumbBarcode[P,0]{1};",
            "not characteristic at vertex 0",
        ),
        (
            "show plumbPersistentRank[P,0,0,1]{};",
            "characteristic vector has length 0, expected 1",
        ),
    ] {
        let error = diagnostic(interpret(&format!("plumbing P{{-2}}{{}}; {query}")));
        assert!(error.contains(message), "{query}\n{error}");
    }
}
