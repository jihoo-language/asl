//! Chain-level compatibility of the Singer transfer with the Kameko dual.

use super::{
    canonical_cocycle, check_storage, cocycle, coinvariant_coordinates, odd_lift, pair, primitive,
    support_cells, Invariants,
};
use crate::cobar::{self, Word};
use crate::cobar_squares;
use crate::error::{Error, Result};
use crate::model::{Model, Value};
use crate::profile::Profile;
use crate::rv_poly::hit::{coordinates, kameko_monomials};
use crate::rv_poly::{cells, Monomial};

pub(crate) fn bidegree(width: usize, degree: usize) -> Result<(usize, usize)> {
    if width == 0 {
        return Err(Error::plain("Singer Sq0 requires at least one variable"));
    }
    let (s, t) = super::bidegree(width, degree)?;
    cobar_squares::square_bidegree(0, s, t)
}

pub(crate) struct Compatibility {
    degree: usize,
    rank: usize,
    support: Vec<usize>,
    low_words: usize,
    frobenius_words: usize,
    difference_words: usize,
    image: Vec<Word>,
    null: Vec<Word>,
}

impl Compatibility {
    pub(crate) fn report(&self) -> String {
        format!(
            "target degree {}, target rank {}, support {:?}, low words {}, Frobenius words {}, canonical words {}, difference words {}, null words {}, Kameko pairing verified, Frobenius equality verified, coboundary verified",
            self.degree,
            self.rank,
            self.support,
            self.low_words,
            self.frobenius_words,
            self.image.len(),
            self.difference_words,
            self.null.len()
        )
    }
}

pub(crate) fn cochain(
    model: &mut Model,
    width: usize,
    degree: usize,
    index: usize,
    null: bool,
) -> Result<Value> {
    let result = certify(model, width, degree, index)?;
    let words = if null { result.null } else { result.image };
    model.allocate(support_cells(&words))?;
    Ok(Value::Cobar(words.into()))
}

pub(crate) fn certify(
    model: &mut Model,
    width: usize,
    degree: usize,
    index: usize,
) -> Result<Compatibility> {
    let (s, twice_t) = bidegree(width, degree)?;
    let high_degree = twice_t - s;
    let low = Invariants::build(model, width, degree)?;
    let selected = primitive(model, &low, index)?;
    let words = cocycle(model, width, degree, &selected)?;
    let low_words = words.len();
    check_storage(low.storage() + cells(&selected) + 2 * support_cells(&words))?;
    let squared = cobar_squares::frobenius(model, Profile::Full, &words)?;
    drop(words);

    let lift = odd_lift(model, &selected)?;
    let high = Invariants::build(model, width, high_degree)?;
    let retained = low.storage() + high.storage() + cells(&selected) + support_cells(&squared);
    check_storage(retained + cells(&lift))?;
    let support = coinvariant_coordinates(model, &high, &lift)?;
    check_storage(retained + cells(&lift) + support.len())?;
    check_kameko(model, &low, &high, &selected, &support)?;
    drop(low);
    drop(selected);

    // If r(a,b) denotes the divided-power coaction coefficient, then
    // r(2a+1,2b)=0, r(2a+1,2b+1)=r(a,b)^2 and
    // r(2a+1,-1)=r(a,-1)^2. Verify their iterated consequence by computing
    // every connecting map again on the odd lift.
    let lifted_words = cocycle(model, width, high_degree, &lift)?;
    let frobenius_words = squared.len();
    check_storage(high.storage() + support_cells(&squared) + support_cells(&lifted_words))?;
    model.spend(support_cells(&squared) + support_cells(&lifted_words))?;
    if lifted_words != squared {
        return Err(Error::plain(
            "Singer Sq0 failed the cobar Frobenius equality",
        ));
    }
    drop(lift);
    drop(lifted_words);

    let image = canonical_cocycle(model, width, high_degree, &high, &support)?;
    let rank = high.rank();
    drop(high);
    let difference = cobar::add_support(model, &squared, &image)?;
    drop(squared);
    check_storage(support_cells(&image) + support_cells(&difference))?;
    let difference_words = difference.len();
    let null = if difference.is_empty() {
        Vec::new()
    } else {
        let ty = model.ext_type(s, twice_t)?;
        model
            .adams(ty)?
            .primitive(model, &difference)?
            .ok_or_else(|| Error::plain("Singer Sq0 difference has no cobar nullhomotopy"))?
    };
    let retained = support_cells(&image) + support_cells(&difference) + support_cells(&null);
    check_storage(retained)?;
    let boundary = cobar::differential_support(model, &null)?;
    check_storage(retained + support_cells(&boundary))?;
    model.spend(support_cells(&boundary) + support_cells(&difference))?;
    if boundary != difference {
        return Err(Error::plain(
            "Singer Sq0 nullhomotopy has incorrect cobar differential",
        ));
    }
    Ok(Compatibility {
        degree: high_degree,
        rank,
        support,
        low_words,
        frobenius_words,
        difference_words,
        image,
        null,
    })
}

fn check_kameko(
    model: &mut Model,
    low: &Invariants,
    high: &Invariants,
    primitive: &[Monomial],
    expected: &[usize],
) -> Result<()> {
    let low_support = coordinates(model, low.quotient().basis(), primitive)?;
    let mut expected = expected.iter().copied().peekable();
    for (index, row) in high.basis().enumerate() {
        model.spend(row.len())?;
        let representative = high.quotient().polynomial(row);
        let image = kameko_monomials(model, &representative)?;
        let normal = low.quotient().normal_coordinates(model, &image)?;
        let actual = pair(model, &normal, &low_support)?;
        if low.coordinates(model, normal)?.is_none() {
            return Err(Error::plain(
                "Singer Sq0 Kameko image is outside the invariant space",
            ));
        }
        let expected = expected.next_if_eq(&index).is_some();
        if actual != expected {
            return Err(Error::plain(
                "Singer Sq0 disagrees with the dual Kameko pairing",
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn word(exponents: &[usize]) -> Word {
        exponents
            .iter()
            .map(|&exponent| [exponent].into())
            .collect()
    }

    #[test]
    fn spikes_match_their_canonical_frobenius_representatives() {
        let mut model = Model::new();
        let rank_one = success(certify(&mut model, 1, 3, 0));
        assert_eq!(rank_one.support, [0]);
        assert_eq!(rank_one.image, [word(&[8])]);
        assert!(rank_one.null.is_empty());

        let rank_two = success(certify(&mut model, 2, 2, 0));
        assert_eq!(rank_two.support, [0]);
        assert_eq!(rank_two.image, [word(&[4, 4])]);
        assert!(rank_two.null.is_empty());
    }

    #[test]
    fn the_rank_three_canonical_word_changes_by_a_nonzero_boundary() {
        let mut model = Model::new();
        let data = success(certify(&mut model, 3, 0, 0));
        assert_eq!((data.degree, data.rank), (3, 1));
        assert_eq!(data.support, [0]);
        let canonical = word(&[4, 1, 1]);
        assert_eq!(data.image, [canonical.clone()]);
        assert!(!data.null.is_empty());
        assert!(data
            .null
            .iter()
            .all(|word| success(cobar::word_metadata(word)) == (2, 6)));
        assert_eq!(
            success(cobar::differential_support(&mut model, &data.null)),
            [word(&[2, 2, 2]), canonical]
        );
    }

    #[test]
    fn a_zero_target_coinvariant_can_have_a_nonzero_frobenius_word() {
        let mut model = Model::new();
        let data = success(certify(&mut model, 4, 0, 0));
        assert_eq!((data.degree, data.rank), (4, 0));
        assert!(data.support.is_empty());
        assert!(data.image.is_empty());
        assert!(!data.null.is_empty());
        assert_eq!(
            success(cobar::differential_support(&mut model, &data.null)),
            [word(&[2, 2, 2, 2])]
        );
    }

    #[test]
    fn validates_the_source_index_and_doubled_degree() {
        let mut model = Model::new();
        assert!(certify(&mut model, 0, 0, 0).is_err());
        assert!(certify(&mut model, 2, 1, 0).is_err());
        assert!(certify(&mut model, 1, usize::MAX / 2, 0).is_err());
    }
}
