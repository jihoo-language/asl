//! Milnor derivations on weighted Dickson coordinates and their homology.

use std::collections::{btree_map::Entry, BTreeMap, BTreeSet};

use super::{basis, check_storage, weighted_degree, Grade as DicksonGrade, Support};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::linear::{Basis, QuotientBasis};
use crate::model::Model;
use crate::rv_poly::{self, Monomial};

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) chain: DicksonGrade,
    pub(crate) k: usize,
}

impl Grade {
    pub(crate) fn new(chain: DicksonGrade, k: usize) -> Result<Self> {
        image_grade(&chain, k)?;
        Ok(Self { chain, k })
    }
}

fn exponent(k: usize) -> Result<usize> {
    k.checked_add(1)
        .filter(|&r| r <= usize::BITS as usize)
        .ok_or_else(degree_error)
}

pub(crate) fn shift(k: usize) -> Result<usize> {
    Ok(usize::MAX >> (usize::BITS as usize - exponent(k)?))
}

pub(crate) fn image_grade(grade: &DicksonGrade, k: usize) -> Result<DicksonGrade> {
    let degree = grade
        .degree
        .checked_add(shift(k)?)
        .ok_or_else(degree_error)?;
    Ok(DicksonGrade {
        degree,
        ..grade.clone()
    })
}

pub(crate) fn preimage_grade(grade: &DicksonGrade, k: usize) -> Result<DicksonGrade> {
    let delta = shift(k)?;
    let degree = grade.degree.checked_sub(delta).ok_or_else(|| {
        Error::plain("Dickson Margolis primitive requires degree at least the Milnor shift")
    })?;
    Ok(DicksonGrade {
        degree,
        ..grade.clone()
    })
}

struct Derivation {
    images: Vec<Support>,
    cells: usize,
}

impl Derivation {
    fn build(model: &mut Model, grade: &DicksonGrade, k: usize, retained: usize) -> Result<Self> {
        let r = exponent(k)?;
        let width = grade.width();
        if grade.degree == 0 || width == 0 {
            return Ok(Self {
                images: Vec::new(),
                cells: 0,
            });
        }
        let unit_generator = |axis| {
            let mut powers = vec![0; width];
            powers[axis] = 1;
            rv_poly::monomial(powers)
        };
        if r < width {
            // T^(2^r) already has degree below the leading term.
            check_storage(retained + 2 * width + 2)?;
            model.spend(width)?;
            let mut images = vec![Support::default(); width];
            images[r] = unit_generator(0);
            return Ok(Self {
                images,
                cells: 2 * width + 2,
            });
        }
        let mut cells = width * (width + 2);
        check_storage(retained + cells)?;
        model.spend(cells)?;
        // The initial remainder of T^(2^s) has coefficients c_i.
        let mut rows: Vec<_> = (0..width).map(unit_generator).collect();
        for _ in width..r {
            let leading = transform(model, &rows[width - 1], true, None, retained + cells)?;
            let live = retained + cells + rv_poly::cells(&leading);
            let mut next = Vec::with_capacity(width);
            let mut next_cells = width;
            for axis in 0..width {
                let live = live + next_cells;
                let reduced = transform(model, &leading, false, Some(axis), live)?;
                let live = live + rv_poly::cells(&reduced);
                let row = if axis == 0 {
                    reduced
                } else {
                    let lower = transform(model, &rows[axis - 1], true, None, live)?;
                    check_storage(live + 2 * rv_poly::cells(&lower) + rv_poly::cells(&reduced))?;
                    rv_poly::add(model, &lower, &reduced)?
                };
                next_cells += rv_poly::cells(&row);
                check_storage(retained + cells + rv_poly::cells(&leading) + next_cells)?;
                next.push(row);
            }
            rows = next;
            cells = next_cells;
        }

        // Multiplication by c_0 converts the remainder coefficients to Q_k(c_i).
        for row in &mut rows {
            let product = transform(model, row, false, Some(0), retained + cells)?;
            cells += rv_poly::cells(&product);
            cells -= rv_poly::cells(row);
            *row = product;
        }
        Ok(Self {
            images: rows,
            cells,
        })
    }

    fn apply(&self, model: &mut Model, input: &[Monomial], retained: usize) -> Result<Support> {
        let retained = retained + self.cells + rv_poly::cells(input);
        check_storage(retained)?;
        let mut support = BTreeSet::new();
        for term in input {
            model.spend(1 + term.len())?;
            for (axis, &power) in term.iter().enumerate().filter(|&(_, p)| p & 1 == 1) {
                for image in &*self.images[axis] {
                    let row_cells = 1 + term.len();
                    model.spend(row_cells * (1 + support.len().max(1).ilog2() as usize))?;
                    let mut powers = Vec::with_capacity(term.len());
                    for (j, (&a, &b)) in term.iter().zip(image.iter()).enumerate() {
                        let a = if j == axis { power - 1 } else { a };
                        powers.push(a.checked_add(b).ok_or_else(degree_error)?);
                    }
                    let term: Monomial = powers.into();
                    if !support.remove(&term) {
                        check_storage(retained + row_cells * (support.len() + 1))?;
                        support.insert(term);
                    }
                }
            }
        }
        Ok(support.into_iter().collect())
    }
}

// These transformations preserve lexicographic order and introduce no duplicates.
fn transform(
    model: &mut Model,
    support: &[Monomial],
    square: bool,
    variable: Option<usize>,
    retained: usize,
) -> Result<Support> {
    check_storage(retained + rv_poly::cells(support))?;
    model.spend(rv_poly::cells(support))?;
    support
        .iter()
        .map(|term| {
            let mut powers = term.to_vec();
            if square {
                for power in &mut powers {
                    *power = power.checked_mul(2).ok_or_else(degree_error)?;
                }
            }
            if let Some(i) = variable {
                powers[i] = powers[i].checked_add(1).ok_or_else(degree_error)?;
            }
            Ok(powers.into())
        })
        .collect()
}

fn check_terms(model: &mut Model, grade: &DicksonGrade, support: &[Monomial]) -> Result<()> {
    for term in support {
        model.spend(1 + term.len())?;
        if weighted_degree(grade.width(), term)? != grade.degree {
            return Err(Error::plain(
                "Dickson Margolis input has the wrong weighted degree",
            ));
        }
    }
    if support.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err(Error::plain(
            "Dickson Margolis input must have normalized support",
        ));
    }
    Ok(())
}

pub(crate) fn action(
    model: &mut Model,
    grade: &DicksonGrade,
    k: usize,
    support: &[Monomial],
) -> Result<Support> {
    let output = image_grade(grade, k)?;
    check_terms(model, grade, support)?;
    if support.is_empty() || grade.degree == 0 {
        return Ok([].into());
    }
    let derivation = Derivation::build(model, grade, k, rv_poly::cells(support))?;
    let result = derivation.apply(model, support, 0)?;
    check_terms(model, &output, &result)?;
    Ok(result)
}

#[derive(Debug, Eq, PartialEq)]
pub(crate) struct Dimensions {
    pub(crate) ambient: usize,
    pub(crate) outgoing: usize,
    pub(crate) incoming: usize,
    pub(crate) homology: usize,
}

pub(crate) struct Group {
    monomials: Vec<Monomial>,
    quotient: QuotientBasis,
    dimensions: Dimensions,
}

impl Group {
    pub(crate) fn build(model: &mut Model, grade: &Grade) -> Result<Self> {
        image_grade(&grade.chain, grade.k)?;
        let monomials = bounded_basis(model, &grade.chain, 0)?;
        let cells = rv_poly::cells(&monomials);
        if monomials.is_empty() {
            return Ok(Self {
                monomials,
                quotient: QuotientBasis::default(),
                dimensions: Dimensions {
                    ambient: 0,
                    outgoing: 0,
                    incoming: 0,
                    homology: 0,
                },
            });
        }
        let derivation = Derivation::build(model, &grade.chain, grade.k, cells)?;
        let incoming = Incoming::build(model, grade, &monomials, &derivation, false, 0)?;
        let incoming_rank = incoming.span.rank();
        let retained = cells + incoming.span.cells();
        let mut rows = Rows::default();
        let quotient = QuotientBasis::build(model, incoming.span, monomials.len(), |model, i| {
            let image = derivation.apply(
                model,
                std::slice::from_ref(&monomials[i]),
                retained + rows.cells,
            )?;
            rows.coordinates(model, &image, retained + derivation.cells)
        })?;
        let homology = quotient.rank();
        let ambient = monomials.len();
        let outgoing = ambient
            .checked_sub(incoming_rank + homology)
            .ok_or_else(|| {
                Error::plain("Dickson Margolis reduction produced incompatible dimensions")
            })?;
        model.allocate(cells)?;
        Ok(Self {
            monomials,
            quotient,
            dimensions: Dimensions {
                ambient,
                outgoing,
                incoming: incoming_rank,
                homology,
            },
        })
    }

    pub(crate) fn dimensions(&self) -> &Dimensions {
        &self.dimensions
    }

    pub(crate) fn project(&self, model: &mut Model, support: &[Monomial]) -> Result<Vec<usize>> {
        let input = coordinates(model, &self.monomials, support)?;
        self.quotient
            .project(model, input)?
            .ok_or_else(|| Error::plain("dicksonMargolisClass requires a Milnor cycle"))
    }

    pub(crate) fn representative(&self, model: &mut Model, support: &[usize]) -> Result<Support> {
        model.spend(1 + support.len())?;
        if support
            .last()
            .is_some_and(|&last| last >= self.quotient.rank())
            || support.windows(2).any(|pair| pair[0] >= pair[1])
        {
            return Err(Error::plain("invalid Dickson Margolis class coordinates"));
        }
        let support = self.quotient.representative(model, support)?;
        Ok(expand(&self.monomials, &support))
    }
}

struct Incoming {
    source: Vec<Monomial>,
    span: Basis,
}

impl Incoming {
    fn build(
        model: &mut Model,
        grade: &Grade,
        target: &[Monomial],
        derivation: &Derivation,
        track: bool,
        external: usize,
    ) -> Result<Self> {
        let mut span = Basis::default();
        let Some(degree) = grade.chain.degree.checked_sub(shift(grade.k)?) else {
            return Ok(Self {
                source: Vec::new(),
                span,
            });
        };
        let lower = DicksonGrade {
            degree,
            ..grade.chain.clone()
        };
        let retained = external + rv_poly::cells(target);
        let source = bounded_basis(model, &lower, retained + derivation.cells)?;
        let retained = retained + rv_poly::cells(&source);
        for (i, term) in source.iter().enumerate() {
            let live = retained + span.cells();
            let image = derivation.apply(model, std::slice::from_ref(term), live)?;
            if image.is_empty() {
                continue;
            }
            if !derivation.apply(model, &image, live)?.is_empty() {
                return Err(Error::plain(
                    "Dickson Milnor differential failed its square-zero identity",
                ));
            }
            let column = coordinates(model, target, &image)?;
            let lift = if track { vec![i] } else { Vec::new() };
            span.insert_traced(model, column, lift, |_, row, witness| {
                check_storage(
                    live + derivation.cells
                        + rv_poly::cells(&image)
                        + 1
                        + row.len()
                        + witness.len(),
                )
            })?;
        }
        Ok(Self {
            source: if track { source } else { Vec::new() },
            span,
        })
    }
}

fn bounded_basis(
    model: &mut Model,
    grade: &DicksonGrade,
    retained: usize,
) -> Result<Vec<Monomial>> {
    check_storage(retained + 1)?;
    let limit = (MAX_PIVOT_CELLS - retained - 1) / (1 + grade.width());
    basis(model, grade, limit)
}

fn coordinates(model: &mut Model, basis: &[Monomial], support: &[Monomial]) -> Result<Vec<usize>> {
    let steps = 1 + basis.len().max(1).ilog2() as usize;
    model.spend(steps * rv_poly::cells(support))?;
    if support.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err(Error::plain(
            "Dickson Margolis input must have normalized support",
        ));
    }
    support
        .iter()
        .map(|term| {
            basis.binary_search(term).map_err(|_| {
                Error::plain("Dickson Margolis input is outside its homogeneous basis")
            })
        })
        .collect()
}

fn expand(basis: &[Monomial], support: &[usize]) -> Support {
    support.iter().map(|&i| basis[i].clone()).collect()
}

// Sparse row numbering avoids enumerating the potentially very large
// target degree of a high Milnor primitive.
#[derive(Default)]
struct Rows {
    indices: BTreeMap<Monomial, usize>,
    cells: usize,
}

impl Rows {
    fn coordinates(
        &mut self,
        model: &mut Model,
        support: &[Monomial],
        retained: usize,
    ) -> Result<Vec<usize>> {
        let work = 1 + support.len().max(1).ilog2() as usize;
        model.spend(support.len() * work)?;
        check_storage(retained + self.cells + rv_poly::cells(support) + support.len())?;
        let mut column = Vec::with_capacity(support.len());
        for term in support {
            let cells = 2 + term.len();
            model.spend(cells * (1 + self.indices.len().max(1).ilog2() as usize))?;
            let next = self.indices.len();
            let id = match self.indices.entry(term.clone()) {
                Entry::Occupied(entry) => *entry.get(),
                Entry::Vacant(entry) => {
                    check_storage(
                        retained + self.cells + cells + rv_poly::cells(support) + support.len(),
                    )?;
                    self.cells += cells;
                    *entry.insert(next)
                }
            };
            column.push(id);
        }
        column.sort_unstable();
        Ok(column)
    }
}

pub(crate) enum Witness {
    Preimage(Support),
    Detector(Support),
}

impl Witness {
    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        match self {
            Self::Preimage(support) => {
                model.spend(rv_poly::cells(support))?;
                Ok(format!("primitive {support:?}, verified = yes"))
            }
            Self::Detector(support) => {
                model.spend(rv_poly::cells(support))?;
                Ok(format!("detector {support:?}, pairing = 1"))
            }
        }
    }
}

pub(crate) fn primitive(model: &mut Model, grade: &Grade, support: &[Monomial]) -> Result<Support> {
    preimage_grade(&grade.chain, grade.k)?;
    match witness(model, grade, support)? {
        Witness::Preimage(preimage) => Ok(preimage),
        Witness::Detector(_) => Err(Error::plain(
            "dicksonMargolisPrimitive requires a Milnor boundary",
        )),
    }
}

pub(crate) fn witness(model: &mut Model, grade: &Grade, support: &[Monomial]) -> Result<Witness> {
    image_grade(&grade.chain, grade.k)?;
    check_terms(model, &grade.chain, support)?;
    if support.is_empty() {
        return Ok(Witness::Preimage([].into()));
    }
    let external = rv_poly::cells(support);
    let derivation = Derivation::build(model, &grade.chain, grade.k, external)?;
    if !derivation.apply(model, support, 0)?.is_empty() {
        return Err(Error::plain(
            "Dickson Margolis witness requires a Milnor cycle",
        ));
    }
    let target = bounded_basis(model, &grade.chain, external + derivation.cells)?;
    let incoming = Incoming::build(model, grade, &target, &derivation, true, external)?;
    let column = coordinates(model, &target, support)?;
    let retained = external
        + rv_poly::cells(&target)
        + rv_poly::cells(&incoming.source)
        + incoming.span.cells();
    check_storage(retained + derivation.cells + column.len())?;
    let (residual, lift) = incoming
        .span
        .reduce_with_witness(model, column.clone(), Vec::new())?;
    check_storage(retained + derivation.cells + column.len() + residual.len() + lift.len())?;
    if let Some(&free) = residual.last() {
        let dual = separating_row(
            model,
            &incoming.span,
            free,
            retained + derivation.cells + column.len(),
        )?;
        if !pair(model, &column, &dual)? {
            return Err(Error::plain(
                "Dickson Margolis detector failed to detect the cycle",
            ));
        }
        for row in incoming.span.vectors() {
            if pair(model, row, &dual)? {
                return Err(Error::plain(
                    "Dickson Margolis detector failed to annihilate a boundary",
                ));
            }
        }
        return Ok(Witness::Detector(expand(&target, &dual)));
    }
    model.spend(lift.len())?;
    let preimage = expand(&incoming.source, &lift);
    if derivation.apply(model, &preimage, retained)?.as_ref() != support {
        return Err(Error::plain(
            "Dickson Margolis primitive failed its differential identity",
        ));
    }
    Ok(Witness::Preimage(preimage))
}

fn separating_row(
    model: &mut Model,
    span: &Basis,
    free: usize,
    retained: usize,
) -> Result<Vec<usize>> {
    check_storage(retained + 1)?;
    let mut dual = vec![free];
    // Set the other nonpivot dual coordinates to zero. Each row then
    // determines its pivot dual coordinate in increasing pivot order.
    for row in span.vectors() {
        model.spend(1)?;
        let (&pivot, tail) = row.split_last().expect("nonempty image row");
        if pair(model, tail, &dual)? {
            check_storage(retained + dual.len() + 1)?;
            dual.push(pivot);
        }
    }
    Ok(dual)
}

fn pair(model: &mut Model, row: &[usize], dual: &[usize]) -> Result<bool> {
    model.spend(row.len() * (1 + dual.len().max(1).ilog2() as usize))?;
    Ok(row
        .iter()
        .fold(false, |odd, index| odd ^ dual.binary_search(index).is_ok()))
}

fn degree_error() -> Error {
    Error::plain("Dickson Milnor degree is out of range")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::dickson;
    use crate::rv_poly::steenrod_action;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn grade(width: usize, degree: usize) -> DicksonGrade {
        success(DicksonGrade::new((0..width).collect(), degree))
    }

    fn monomial(powers: &[usize]) -> Support {
        [Monomial::from(powers)].into()
    }

    fn commutator(model: &mut Model, support: &[Monomial], k: usize) -> Result<Support> {
        if k == 0 {
            return steenrod_action::square(model, support, 1);
        }
        let degree = 1 << k;
        let square = steenrod_action::square(model, support, degree)?;
        let left = commutator(model, &square, k - 1)?;
        let lower = commutator(model, support, k - 1)?;
        let right = steenrod_action::square(model, &lower, degree)?;
        rv_poly::add(model, &left, &right)
    }

    #[test]
    fn symbolic_rules_cover_smaller_equal_and_larger_frobenius_exponents() {
        let mut model = Model::new();
        let c0 = monomial(&[1, 0]);
        let c1 = monomial(&[0, 1]);
        assert_eq!(success(action(&mut model, &grade(2, 2), 0, &c1)), c0);
        assert_eq!(
            success(action(&mut model, &grade(2, 2), 1, &c1)),
            monomial(&[1, 1])
        );
        let expected: Support = [[1, 3], [3, 0]].map(Monomial::from).into();
        assert_eq!(success(action(&mut model, &grade(2, 2), 2, &c1)), expected);
        assert_eq!(
            success(action(&mut model, &grade(2, 3), 2, &c0)),
            monomial(&[2, 2])
        );
    }

    #[test]
    fn expansion_intertwines_the_steenrod_commutator_and_milnor_squares_vanish() {
        let mut model = Model::new();
        let mut checked = 0;
        for width in 0..=3 {
            for degree in 0..=18 {
                let grade = grade(width, degree);
                for term in success(basis(&mut model, &grade, 100)) {
                    for k in 0..3 {
                        model.reset_work();
                        let input = std::slice::from_ref(&term);
                        let polynomial = success(dickson::expand(&mut model, &grade, input));
                        let formal = success(action(&mut model, &grade, k, input));
                        let target = success(image_grade(&grade, k));
                        assert_eq!(
                            success(dickson::expand(&mut model, &target, &formal)),
                            success(commutator(&mut model, &polynomial, k)),
                            "{grade:?}, Q{k} of {term:?}",
                        );
                        assert!(success(action(&mut model, &target, k, &formal)).is_empty());
                        checked += 1;
                    }
                }
            }
        }
        assert_eq!(checked, 228);
    }

    #[test]
    fn margolis_homology_and_exact_witnesses_agree_with_weighted_slices() {
        let mut model = Model::new();
        let grade14 = success(Grade::new(grade(3, 14), 1));
        let space = success(Group::build(&mut model, &grade14));
        assert_eq!(
            *space.dimensions(),
            Dimensions {
                ambient: 2,
                outgoing: 0,
                incoming: 1,
                homology: 1,
            }
        );
        let boundary = monomial(&[2, 0, 0]);
        let closed = monomial(&[0, 1, 2]);
        assert!(success(space.project(&mut model, &boundary)).is_empty());
        assert_eq!(success(space.project(&mut model, &closed)), [0]);
        assert_eq!(success(space.representative(&mut model, &[0])), closed);
        assert_eq!(
            success(primitive(&mut model, &grade14, &boundary)),
            monomial(&[1, 0, 1])
        );
        assert!(matches!(
            success(witness(&mut model, &grade14, &closed)),
            Witness::Detector(row) if row == closed
        ));
        assert!(primitive(&mut model, &grade14, &closed).is_err());
        let grade24 = success(Grade::new(grade(3, 24), 2));
        assert_eq!(
            *success(Group::build(&mut model, &grade24)).dimensions(),
            Dimensions {
                ambient: 4,
                outgoing: 1,
                incoming: 1,
                homology: 2
            }
        );
        let grade6 = success(Grade::new(grade(2, 6), 2));
        assert_eq!(
            *success(Group::build(&mut model, &grade6)).dimensions(),
            Dimensions {
                ambient: 2,
                outgoing: 1,
                incoming: 0,
                homology: 1
            }
        );
        for degree in 1..=14 {
            let rank_one = success(Grade::new(grade(1, degree), 2));
            assert_eq!(
                success(Group::build(&mut model, &rank_one))
                    .dimensions()
                    .homology,
                usize::from(matches!(degree, 2 | 4 | 6))
            );
        }
    }

    #[test]
    fn rank_zero_underflow_and_high_milnor_degrees_are_checked() {
        let mut model = Model::new();
        let rank_zero = success(Grade::new(grade(0, 0), 1));
        assert_eq!(
            success(Group::build(&mut model, &rank_zero))
                .dimensions()
                .homology,
            1
        );
        let absent = success(Grade::new(grade(0, 6), 1));
        assert_eq!(
            success(Group::build(&mut model, &absent))
                .dimensions()
                .ambient,
            0
        );
        let k = usize::BITS as usize - 2;
        assert_eq!(
            success(action(&mut model, &grade(1, 1), k, &monomial(&[1]))),
            monomial(&[1 << (k + 1)])
        );
        assert!(image_grade(&grade(1, 1), k + 1).is_err());
        assert!(image_grade(&grade(0, 0), k + 2).is_err());
        assert!(preimage_grade(&grade(1, 2), 1).is_err());
    }
}
