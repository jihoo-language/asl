//! The mod-two Singer transfer as iterated connecting maps in the Milnor cobar.
//!
//! The dual of the hit quotient consists of Steenrod-annihilated divided
//! powers. Pairing with the GL-fixed part of the quotient identifies their
//! coinvariants. We lift each dual basis vector to a primitive and compute
//! its actual cobar representative before projecting to Ext.
//!
//! For the iterated extension construction see Chơn–Hà, "Lambda algebra
//! and the Singer transfer", §3 (doi:10.1016/j.crma.2010.11.008).

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use super::{coordinates, invariants::Invariants};
use crate::adams;
use crate::cobar::{self, Monomial as MilnorMonomial, Word};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::linear::Basis;
use crate::model::{Model, Value};
use crate::rv_poly::{self, Monomial as DividedMonomial};

pub(crate) mod domain;
pub(crate) mod frobenius;

pub(crate) fn bidegree(width: usize, degree: usize) -> Result<(usize, usize)> {
    if width > usize::BITS as usize {
        return Err(Error::plain(
            "Singer transfer variable count is out of range",
        ));
    }
    Ok((width, degree.checked_add(width).ok_or_else(degree_error)?))
}

pub(crate) fn cobar(model: &mut Model, width: usize, degree: usize, index: usize) -> Result<Value> {
    let words = selected_cocycle(model, width, degree, index)?;
    model.allocate(words.iter().map(cobar::word_cells).sum())?;
    Ok(Value::Cobar(words.into()))
}

pub(crate) fn ext(model: &mut Model, width: usize, degree: usize, index: usize) -> Result<Value> {
    let words = selected_cocycle(model, width, degree, index)?;
    let (s, t) = bidegree(width, degree)?;
    let ty = model.ext_type(s, t)?;
    adams::class(model, ty, &words)
}

fn selected_cocycle(
    model: &mut Model,
    width: usize,
    degree: usize,
    index: usize,
) -> Result<Vec<Word>> {
    bidegree(width, degree)?;
    let invariants = Invariants::build(model, width, degree)?;
    let lift = primitive(model, &invariants, index)?;
    drop(invariants);
    cocycle(model, width, degree, &lift)
}

#[derive(Debug, Eq, PartialEq)]
pub(crate) struct TransferData {
    pub(crate) domain: usize,
    pub(crate) image: usize,
    pub(crate) kernel: usize,
    pub(crate) ext_rank: usize,
}

pub(crate) fn data(model: &mut Model, width: usize, degree: usize) -> Result<TransferData> {
    let grade = bidegree(width, degree)?;
    let invariants = Invariants::build(model, width, degree)?;
    let retained = invariants.storage();
    let ty = model.ext_type(grade.0, grade.1)?;
    let ext = model.adams(ty)?;
    let mut images = Basis::default();
    let mut connecting = ConnectingMaps::default();
    let domain = invariants.rank();
    for index in 0..domain {
        let stored = retained + images.cells() + connecting.cells;
        let lift = primitive_lift(model, &invariants, &[index], stored)?;
        let words = connecting.compute(model, grade, &lift, retained + images.cells())?;
        let coordinates = ext.project(model, &words)?;
        drop(words);
        drop(lift);
        let stored = retained + connecting.cells + images.cells();
        images.insert_traced(model, coordinates, Vec::new(), |_, image, _| {
            check_storage(stored + 1 + image.len())
        })?;
    }
    let image = images.rank();
    Ok(TransferData {
        domain,
        image,
        kernel: domain - image,
        ext_rank: ext.rank(),
    })
}

pub(crate) fn primitive(
    model: &mut Model,
    invariants: &Invariants,
    index: usize,
) -> Result<Vec<DividedMonomial>> {
    primitive_lift(model, invariants, &[index], invariants.storage())
}

fn primitive_lift(
    model: &mut Model,
    invariants: &Invariants,
    support: &[usize],
    retained: usize,
) -> Result<Vec<DividedMonomial>> {
    let Some(&index) = support.last() else {
        return Ok(Vec::new());
    };
    if index >= invariants.rank() {
        return Err(Error::plain(format!(
            "Singer transfer basis index {index} is outside 0..{}",
            invariants.rank()
        )));
    }
    let quotient = invariants.quotient();
    let basis = quotient.basis();
    check_storage(retained + basis.len())?;
    model.spend(basis.len())?;
    let mut functional = vec![false; basis.len()];

    // Solve the invariant pairing equations in ascending pivot order,
    // setting the nonpivot free coordinates to zero.
    let mut desired = support.iter().copied().peekable();
    for (other, row) in invariants.basis().enumerate() {
        let (&pivot, tail) = row.split_last().expect("invariant basis row");
        functional[pivot] =
            pairing(model, tail, &functional)? ^ desired.next_if_eq(&other).is_some();
    }

    // Extend to all monomials through the quotient. Each normal expression
    // uses only free coordinates, so hit pivots can be assigned in place.
    let mut lift = Vec::new();
    let width = basis.first().map_or(0, |term| term.len());
    for (coordinate, monomial) in basis.iter().enumerate() {
        let row = quotient.normal_coordinates(model, std::slice::from_ref(monomial))?;
        let value = pairing(model, &row, &functional)?;
        functional[coordinate] = value;
        if value {
            check_storage(retained + basis.len() + (lift.len() + 1) * (1 + width))?;
            model.spend(1 + width)?;
            lift.push(monomial.clone());
        }
    }

    // The hit rows span all positive Steenrod images. Their vanishing
    // pairings and the prescribed invariant pairings certify the lift.
    for row in quotient.hits.vectors() {
        if pairing(model, row, &functional)? {
            return Err(Error::plain(
                "Singer transfer lift is not Steenrod-annihilated",
            ));
        }
    }
    let mut desired = support.iter().copied().peekable();
    for (other, row) in invariants.basis().enumerate() {
        if pairing(model, row, &functional)? != desired.next_if_eq(&other).is_some() {
            return Err(Error::plain(
                "Singer transfer lift has incorrect invariant pairings",
            ));
        }
    }
    Ok(lift)
}

fn pairing(model: &mut Model, row: &[usize], functional: &[bool]) -> Result<bool> {
    model.spend(1 + row.len())?;
    Ok(row
        .iter()
        .fold(false, |value, &coordinate| value ^ functional[coordinate]))
}

pub(crate) fn cocycle(
    model: &mut Model,
    width: usize,
    degree: usize,
    primitive: &[DividedMonomial],
) -> Result<Vec<Word>> {
    let grade = bidegree(width, degree)?;
    ConnectingMaps::default().compute(model, grade, primitive, 0)
}

pub(crate) fn odd_lift(
    model: &mut Model,
    support: &[DividedMonomial],
) -> Result<Vec<DividedMonomial>> {
    model.spend(rv_poly::cells(support))?;
    support
        .iter()
        .map(|term| {
            term.iter()
                .map(|&degree| {
                    degree
                        .checked_mul(2)
                        .and_then(|twice| twice.checked_add(1))
                        .ok_or_else(|| {
                            Error::plain("Singer Sq0 divided-power degree is out of range")
                        })
                })
                .collect()
        })
        .collect()
}

// The row is a polynomial in ambient monomial coordinates. Evaluating the
// divided powers on it means taking the parity of the common coordinates.
fn pair(model: &mut Model, row: &[usize], dual: &[usize]) -> Result<bool> {
    model.spend(1 + row.len() * (1 + dual.len().max(1).ilog2() as usize))?;
    Ok(row.iter().fold(false, |value, coordinate| {
        value ^ dual.binary_search(coordinate).is_ok()
    }))
}

pub(crate) fn coinvariant_coordinates(
    model: &mut Model,
    invariants: &Invariants,
    divided_powers: &[DividedMonomial],
) -> Result<Vec<usize>> {
    let quotient = invariants.quotient();
    let support = coordinates(model, quotient.basis(), divided_powers)?;
    model.spend(support.len())?;
    if support.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err(Error::plain(
            "Singer primitive requires a sorted divided-power support",
        ));
    }
    let retained = invariants.storage() + rv_poly::cells(divided_powers) + support.len();
    check_storage(retained)?;
    for row in quotient.hits.vectors() {
        if pair(model, row, &support)? {
            return Err(Error::plain(
                "Singer coinvariant lift is not Steenrod-annihilated",
            ));
        }
    }
    let mut result = Vec::new();
    for (index, row) in invariants.basis().enumerate() {
        if pair(model, row, &support)? {
            check_storage(retained + result.len() + 1)?;
            result.push(index);
        }
    }
    Ok(result)
}

pub(crate) fn canonical_cocycle(
    model: &mut Model,
    width: usize,
    degree: usize,
    invariants: &Invariants,
    support: &[usize],
) -> Result<Vec<Word>> {
    let grade = bidegree(width, degree)?;
    let retained = invariants.storage() + support.len();
    check_storage(retained)?;
    let mut sum = Vec::new();
    let mut connecting = ConnectingMaps::default();
    for &index in support {
        let working = retained + support_cells(&sum);
        let lift = primitive_lift(model, invariants, &[index], working + connecting.cells)?;
        let words = connecting.compute(model, grade, &lift, working)?;
        check_storage(working + connecting.cells + rv_poly::cells(&lift) + support_cells(&words))?;
        sum = cobar::add_support(model, &sum, &words)?;
    }
    Ok(sum)
}

fn support_cells(words: &[Word]) -> usize {
    words.iter().map(cobar::word_cells).sum()
}

#[derive(Default)]
struct ConnectingMaps {
    inverse: BTreeMap<usize, Rc<[MilnorMonomial]>>,
    coaction: BTreeMap<usize, Rc<[(usize, MilnorMonomial)]>>,
    cells: usize,
}

impl ConnectingMaps {
    fn compute(
        &mut self,
        model: &mut Model,
        (s, t): (usize, usize),
        primitive: &[DividedMonomial],
        retained: usize,
    ) -> Result<Vec<Word>> {
        let empty: Word = [].into();
        let mut source = Support::new();
        let retained = retained + rv_poly::cells(primitive);
        check_storage(retained + self.cells)?;
        for term in primitive {
            model.spend(1 + term.len())?;
            if term.len() != s || rv_poly::degree(term)? != t - s {
                return Err(Error::plain(
                    "Singer transfer primitive is outside its bidegree",
                ));
            }
            source.toggle(
                model,
                retained + self.cells,
                (empty.clone(), term.clone()),
                1 + s,
            )?;
        }

        for _ in 0..s {
            let mut target = Support::new();
            for (word, exponents) in &source.terms {
                let (&first, tail) = exponents
                    .split_first()
                    .expect("connecting map source factor");
                let live = retained + source.cells + target.cells;
                let coefficients = self.lift_tensor(model, first, tail, live)?;
                let live = retained + source.cells + coefficients.cells + self.cells;
                for (factor, remaining) in coefficients.terms {
                    let cells = cobar::word_cells(word) + 1 + factor.len() + remaining.len();
                    let next_word = word.iter().cloned().chain([factor]).collect();
                    target.toggle(model, live, (next_word, remaining.into()), cells)?;
                }
            }
            source = target;
        }

        let words: Vec<Word> = source.terms.into_iter().map(|(word, _)| word).collect();
        for word in &words {
            model.spend(cobar::word_cells(word))?;
            if cobar::word_metadata(word)? != (s, t) {
                return Err(Error::plain(
                    "Singer transfer returned an incorrect cobar bidegree",
                ));
            }
        }
        if !cobar::differential_support(model, &words)?.is_empty() {
            return Err(Error::plain(
                "Singer transfer returned a nonclosed cobar cochain",
            ));
        }
        Ok(words)
    }

    fn lift_tensor(
        &mut self,
        model: &mut Model,
        first: usize,
        tail: &[usize],
        retained: usize,
    ) -> Result<Support<(MilnorMonomial, Vec<usize>)>> {
        // The lift along the first tensor factor adjoins b_{-1}.
        // Project its coaction to b_{-1} and multiply by ordinary
        // coactions of the remaining factors in the same Milnor slot.
        let mut partial = Support::new();
        for factor in self.inverse(model, first, retained)?.iter() {
            partial.toggle(
                model,
                retained + self.cells,
                (factor.clone(), Vec::new()),
                1 + factor.len(),
            )?;
        }
        for &exponent in tail {
            if partial.terms.is_empty() {
                break;
            }
            let row = self.coaction(model, exponent, retained + partial.cells)?;
            let live = retained + partial.cells + self.cells;
            let mut next = Support::new();
            for (factor, powers) in partial.terms {
                for (target, coefficient) in row.iter() {
                    let product = multiply(model, &factor, coefficient)?;
                    let mut powers = powers.clone();
                    powers.push(*target);
                    let cells = 1 + product.len() + powers.len();
                    next.toggle(model, live, (product, powers), cells)?;
                }
            }
            partial = next;
        }
        Ok(partial)
    }

    fn inverse(
        &mut self,
        model: &mut Model,
        exponent: usize,
        retained: usize,
    ) -> Result<Rc<[MilnorMonomial]>> {
        model.spend(1 + self.inverse.len().max(1).ilog2() as usize)?;
        if let Some(row) = self.inverse.get(&exponent) {
            return Ok(row.clone());
        }
        let degree = exponent.checked_add(1).ok_or_else(degree_error)?;
        let (terms, cells) =
            series_coefficient(model, degree, usize::MAX, retained + self.cells + 1)?;
        self.cells += 1 + cells;
        let row = Rc::from(terms);
        self.inverse.insert(exponent, Rc::clone(&row));
        Ok(row)
    }

    fn coaction(
        &mut self,
        model: &mut Model,
        exponent: usize,
        retained: usize,
    ) -> Result<Rc<[(usize, MilnorMonomial)]>> {
        model.spend(1 + self.coaction.len().max(1).ilog2() as usize)?;
        if let Some(row) = self.coaction.get(&exponent) {
            return Ok(row.clone());
        }
        let mut cells = 1;
        let mut row = Vec::new();
        for target in 0..=exponent {
            let (terms, term_cells) = series_coefficient(
                model,
                exponent - target,
                target,
                retained + self.cells + cells,
            )?;
            cells += term_cells + terms.len();
            check_storage(retained + self.cells + cells)?;
            row.extend(terms.into_iter().map(|term| (target, term)));
        }
        self.cells += cells;
        let row = Rc::from(row);
        self.coaction.insert(exponent, Rc::clone(&row));
        Ok(row)
    }
}

fn multiply(model: &mut Model, left: &[usize], right: &[usize]) -> Result<MilnorMonomial> {
    let len = left.len().max(right.len());
    model.spend(1 + len)?;
    (0..len)
        .map(|index| {
            left.get(index)
                .copied()
                .unwrap_or(0)
                .checked_add(right.get(index).copied().unwrap_or(0))
                .ok_or_else(degree_error)
        })
        .collect()
}

// L(T) = 1 + xi_1 T + xi_2 T^3 + ... . The coaction coefficient from
// b_a to b_b is [T^(a-b)] L(T)^b. The right polynomial coaction on x
// uses x^(2^i) tensor xi_i, whose dual has the repo's Milnor coproduct
// orientation. Allowing b = -1 takes the coefficient of the inverse
// series. In our degree range L^usize::MAX agrees with L^(-1), since
// L^(2^usize::BITS) has no nonconstant term in that range.
fn series_coefficient(
    model: &mut Model,
    degree: usize,
    power: usize,
    retained: usize,
) -> Result<(Vec<MilnorMonomial>, usize)> {
    check_storage(retained)?;
    let mut coefficient = Coefficient {
        exponents: [0; usize::BITS as usize],
        retained,
        cells: 0,
        terms: Vec::new(),
    };
    coefficient.enumerate(model, degree, power, 0, 0)?;
    Ok((coefficient.terms, coefficient.cells))
}

struct Coefficient {
    exponents: [usize; usize::BITS as usize],
    retained: usize,
    cells: usize,
    terms: Vec<MilnorMonomial>,
}

impl Coefficient {
    fn enumerate(
        &mut self,
        model: &mut Model,
        degree: usize,
        power: usize,
        bit: u32,
        width: usize,
    ) -> Result<()> {
        model.spend(1)?;
        if degree == 0 {
            model.spend(width)?;
            self.cells += 1 + width;
            check_storage(self.retained + self.cells)?;
            self.terms.push(Rc::from(&self.exponents[..width]));
        } else if power == 0 {
            return Ok(());
        } else if degree % 2 == 0 {
            self.enumerate(model, degree / 2, power / 2, bit + 1, width)?;
        } else if power % 2 == 1 {
            // Frobenius factors of L use disjoint bits in each xi exponent.
            // All nonconstant terms of L have odd T-degree. The current
            // degree parity therefore forces a unit or one xi at this bit.
            for index in 0..self.exponents.len() {
                let weight = usize::MAX >> (usize::BITS as usize - 1 - index);
                if weight > degree {
                    break;
                }
                self.exponents[index] ^= 1usize << bit;
                self.enumerate(
                    model,
                    (degree - weight) / 2,
                    power / 2,
                    bit + 1,
                    width.max(index + 1),
                )?;
                self.exponents[index] ^= 1usize << bit;
            }
        }
        Ok(())
    }
}

// The cobar factors and unresolved divided powers are sparse supports over
// F2. Account for all live supports and cached coactions in the workspace.
struct Support<T> {
    terms: BTreeSet<T>,
    cells: usize,
}

impl<T: Ord> Support<T> {
    fn new() -> Self {
        Self {
            terms: BTreeSet::new(),
            cells: 0,
        }
    }

    fn toggle(&mut self, model: &mut Model, retained: usize, term: T, cells: usize) -> Result<()> {
        model.spend(cells * (1 + self.terms.len().max(1).ilog2() as usize))?;
        if self.terms.remove(&term) {
            self.cells -= cells;
        } else {
            check_storage(retained + self.cells + cells)?;
            self.cells += cells;
            self.terms.insert(term);
        }
        Ok(())
    }
}

fn check_storage(cells: usize) -> Result<()> {
    if cells > MAX_PIVOT_CELLS {
        return Err(Error::plain(
            "Singer transfer exceeds the workspace storage limit",
        ));
    }
    Ok(())
}

fn degree_error() -> Error {
    Error::plain("Singer transfer degree is out of range")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn rank_one_spikes_and_rank_two_products_give_milnor_words() {
        let mut model = Model::new();
        for exponent in [0, 1, 3, 7] {
            let expected: Word = [MilnorMonomial::from([exponent + 1])].into();
            let Value::Cobar(words) = success(cobar(&mut model, 1, exponent, 0)) else {
                panic!("expected a normalized Milnor cobar value");
            };
            assert_eq!(&*words, &[expected]);
            let Value::Class(class) = success(ext(&mut model, 1, exponent, 0)) else {
                panic!("expected an Ext value");
            };
            assert_eq!(&*class, &[0]);
        }
        let expected: Word = [MilnorMonomial::from([2]), MilnorMonomial::from([2])].into();
        let Value::Cobar(words) = success(cobar(&mut model, 2, 2, 0)) else {
            panic!("expected a normalized Milnor cobar value");
        };
        assert_eq!(&*words, &[expected]);
        assert_eq!(
            success(data(&mut model, 2, 2)),
            TransferData {
                domain: 1,
                image: 1,
                kernel: 0,
                ext_rank: 1
            },
        );
    }

    #[test]
    fn third_transfer_detects_c0_and_descends_under_permutations() {
        let mut model = Model::new();
        let invariants = success(Invariants::build(&mut model, 3, 8));
        let lift = success(primitive(&mut model, &invariants, 0));
        let words = success(cocycle(&mut model, 3, 8, &lift));
        let permuted: Vec<DividedMonomial> = lift
            .iter()
            .map(|powers| [powers[1], powers[0], powers[2]].into())
            .collect();
        let other_words = success(cocycle(&mut model, 3, 8, &permuted));
        let expected = [
            [&[0, 0, 1][..], &[2], &[2]],
            [&[0, 2][..], &[0, 1], &[2]],
            [&[0, 2][..], &[3], &[2]],
            [&[4][..], &[2, 1], &[2]],
            [&[4][..], &[4], &[0, 1]],
            [&[4][..], &[4], &[3]],
        ]
        .map(|factors| {
            factors
                .into_iter()
                .map(MilnorMonomial::from)
                .collect::<Word>()
        });
        assert_eq!(words, expected);
        assert_ne!(words, other_words);
        let ty = success(model.ext_type(3, 11));
        let ext = success(model.adams(ty));
        assert_eq!(ext.rank(), 1);
        assert_eq!(success(ext.project(&mut model, &words)), [0]);
        assert_eq!(success(ext.project(&mut model, &other_words)), [0]);
        assert_eq!(
            success(data(&mut model, 3, 8)),
            TransferData {
                domain: 1,
                image: 1,
                kernel: 0,
                ext_rank: 1
            },
        );
    }

    #[test]
    fn empty_domain_and_invalid_index_are_distinct() {
        let mut model = Model::new();
        assert_eq!(
            success(data(&mut model, 2, 1)),
            TransferData {
                domain: 0,
                image: 0,
                kernel: 0,
                ext_rank: 0
            },
        );
        assert!(cobar(&mut model, 2, 1, 0).is_err());
        assert!(ext(&mut model, 1, 1, 1).is_err());
        assert!(bidegree(3, usize::MAX).is_err());
        assert_eq!(
            success(data(&mut model, 0, 0)),
            TransferData {
                domain: 1,
                image: 1,
                kernel: 0,
                ext_rank: 1
            },
        );
    }
}
