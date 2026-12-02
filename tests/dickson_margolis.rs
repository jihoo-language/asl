mod common;

use common::{diagnostic, example, interpret, stdout};

#[test]
fn dickson_milnor_primitives_and_margolis_witnesses_recover_exact_coordinates() {
    assert_eq!(
        stdout(example("dickson-margolis")),
        concat!(
            "dicksonMargolis[[0, 1, 2],1,14] = ambient 2, outgoing 0, incoming 1, homology 1\n",
            "dicksonMargolis[[0, 1, 2],2,24] = ambient 4, outgoing 1, incoming 1, homology 2\n",
            "dicksonMargolis[[0, 1],2,6] = ambient 2, outgoing 1, incoming 0, homology 1\n",
            "dicksonMargolisWitness[1] = primitive [[1, 0, 1]], verified = yes\n",
            "dicksonMargolisWitness[1] = detector [[0, 1, 2]], pairing = 1\n",
        )
    );
}

#[test]
fn dickson_margolis_handles_rank_zero_and_checks_types_and_grades() {
    assert_eq!(
        stdout(interpret(
            r"
        let one = dicksonMon[[]]{};
        assert dicksonMilnor[0](one) == zero[Dickson([],1)];
        assert dicksonMargolisClass[2](one) == dicksonMargolisGen[[],2,0,0];
        assert dicksonMargolisRep(dicksonMargolisClass[2](one)) == one;
    "
        )),
        ""
    );
    for (source, expected) in [
        (
            "show dicksonMilnor[0](rvmon[[0]]{1});",
            "requires a Dickson class",
        ),
        (
            "show dicksonMargolisClass[0](dicksonMon[[0,1]]{0,1});",
            "requires a Milnor cycle",
        ),
        (
            "dicksonMargolisWitness[0](dicksonMon[[0,1]]{0,1});",
            "requires a Milnor cycle",
        ),
        (
            "show dicksonMargolisPrimitive[1](dicksonMon[[0,1,2]]{0,1,2});",
            "requires a Milnor boundary",
        ),
        (
            "show dicksonMargolisPrimitive[1](zero[Dickson([0],2)]);",
            "degree at least the Milnor shift",
        ),
    ] {
        let error = diagnostic(interpret(source));
        assert!(error.contains(expected), "{source}\n{error}");
    }
    let source = format!(
        "show dicksonMilnor[{}](dicksonMon[[0]]{{1}});",
        usize::BITS - 1
    );
    assert!(diagnostic(interpret(&source)).contains("Dickson Milnor degree is out of range"));
}

#[test]
fn milnor_primitives_accept_the_full_syntax_depth() {
    let nested = |depth| {
        format!(
            "show {}dicksonMon[[0]]{{0}}{};",
            "dicksonMilnor[0](".repeat(depth),
            ")".repeat(depth),
        )
    };
    assert_eq!(stdout(interpret(&nested(64))), "Dickson([0], 64){0}\n");
    let error = diagnostic(interpret(&nested(65)));
    assert!(
        error.contains("syntax nesting exceeds 64 levels"),
        "{error}"
    );
}
