//! Integral cochains of the tensor product of the periodic C2 resolutions.

use std::cmp::Ordering;
use std::collections::{btree_map::Entry, BTreeMap};
use std::rc::Rc;

use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::model::Model;
use crate::q_koszul::Indices;
use crate::rv_poly::{self, Monomial, Polynomial};
use crate::rv_qp_quad::Wide;

pub(crate) mod cohomology;
pub(crate) mod dickson;
pub(crate) mod cup;
pub(crate) mod essential;
pub(crate) mod euler;
pub(crate) mod sphere;
pub(crate) mod twisted_complex;
pub(crate) mod parabolic;
pub(crate) mod pullback;
pub(crate) mod maps;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) indices: Indices,
    pub(crate) degree: usize,
    pub(crate) twist: usize,
}

impl Grade {
    pub(crate) fn new(indices: Indices, degree: usize, twist: usize) -> Result<Self> {
        check_mask(indices.len(), twist)?;
        Ok(Self {
            indices,
            degree,
            twist,
        })
    }

    pub(crate) fn width(&self) -> usize {
        self.indices.len()
    }

    pub(crate) fn is_zero(&self) -> bool {
        self.width() == 0 && self.degree > 0
    }

    pub(crate) fn next(&self) -> Result<Self> {
        let degree = self.degree.checked_add(1).ok_or_else(degree_error)?;
        Ok(Self {
            degree,
            ..self.clone()
        })
    }

    pub(crate) fn check_powers(&self, model: &mut Model, powers: &[usize]) -> Result<()> {
        model.spend(1 + powers.len())?;
        if powers.len() != self.width() {
            return Err(Error::plain(
                "elementary abelian cochain needs one exponent per selected variable",
            ));
        }
        if degree(powers)? != self.degree {
            return Err(Error::plain(
                "elementary abelian cochain exponent vector has the wrong degree",
            ));
        }
        Ok(())
    }
}

// Increasing lexicographic exponents, with zero coefficients omitted.
pub(crate) type Support = Rc<[(Monomial, i128)]>;

const COEFFICIENT_CELLS: usize = std::mem::size_of::<i128>().div_ceil(std::mem::size_of::<usize>());

// A target has at most one contribution from each axis. Five u32 limbs
// suffice for their exact sum even when the individual i128 terms double.
type CoefficientSum = Wide<5>;

pub(crate) fn check_mask(width: usize, mask: usize) -> Result<()> {
    if width > usize::BITS as usize {
        return Err(Error::plain(
            "elementary abelian cochain rank exceeds the mask width",
        ));
    }
    if mask.checked_shr(width as u32).unwrap_or(0) != 0 {
        return Err(Error::plain(format!(
            "character mask {mask} exceeds {width} selected variables"
        )));
    }
    Ok(())
}

pub(crate) fn degree(powers: &[usize]) -> Result<usize> {
    powers.iter().try_fold(0usize, |sum, &power| {
        sum.checked_add(power).ok_or_else(degree_error)
    })
}

/// Enumerate the homogeneous composition basis for exact reductions.
pub(crate) fn basis(
    model: &mut Model,
    width: usize,
    degree: usize,
    limit: usize,
) -> Result<Vec<Monomial>> {
    check_mask(width, 0)?;
    rv_poly::basis_workspace(
        model,
        width,
        degree,
        limit.min(MAX_PIVOT_CELLS / (width + 1)),
    )
}

pub(crate) fn literal(
    model: &mut Model,
    grade: &Grade,
    powers: Vec<usize>,
    coefficient: i128,
) -> Result<Support> {
    grade.check_powers(model, &powers)?;
    if coefficient == 0 {
        return Ok([].into());
    }
    Ok([(powers.into(), coefficient)].into())
}

pub(crate) fn coefficient(
    model: &mut Model,
    grade: &Grade,
    support: &[(Monomial, i128)],
    powers: &[usize],
) -> Result<i128> {
    grade.check_powers(model, powers)?;
    model.spend((1 + powers.len()) * (1 + support.len().max(1).ilog2() as usize))?;
    Ok(support
        .binary_search_by(|(term, _)| term.as_ref().cmp(powers))
        .map_or(0, |index| support[index].1))
}

pub(crate) fn compare(
    model: &mut Model,
    left: &[(Monomial, i128)],
    right: &[(Monomial, i128)],
) -> Result<Ordering> {
    for (a, b) in left.iter().zip(right) {
        model.spend(1 + a.0.len() + COEFFICIENT_CELLS)?;
        let order = a.cmp(b);
        if !order.is_eq() {
            return Ok(order);
        }
    }
    Ok(left.len().cmp(&right.len()))
}

pub(crate) fn cells(support: &[(Monomial, i128)]) -> usize {
    support.first().map_or(0, |(powers, _)| {
        (1 + powers.len() + COEFFICIENT_CELLS).saturating_mul(support.len())
    })
}

pub(crate) fn persist(model: &mut Model, support: Support) -> Result<Support> {
    let size = cells(&support);
    check_storage(size)?;
    model.allocate(size)?;
    Ok(support)
}

pub(crate) fn add(
    model: &mut Model,
    left: &[(Monomial, i128)],
    right: &[(Monomial, i128)],
) -> Result<Support> {
    let mut sum = Sum::new(cells(left).saturating_add(cells(right)))?;
    for (powers, value) in left.iter().chain(right) {
        sum.insert(model, powers.clone(), CoefficientSum::from_i128(*value))?;
    }
    sum.finish(model)
}

pub(crate) fn negate(model: &mut Model, input: &[(Monomial, i128)]) -> Result<Support> {
    scale(model, input, -1)
}

fn scale(model: &mut Model, input: &[(Monomial, i128)], factor: i128) -> Result<Support> {
    let size = cells(input);
    check_storage(size.saturating_mul(2))?;
    model.spend(size)?;
    input
        .iter()
        .map(|(powers, coefficient)| {
            let coefficient = coefficient
                .checked_mul(factor)
                .ok_or_else(coefficient_error)?;
            Ok((powers.clone(), coefficient))
        })
        .collect()
}

pub(crate) fn mod_two(model: &mut Model, support: &[(Monomial, i128)]) -> Result<Polynomial> {
    model.spend(cells(support))?;
    Ok(support
        .iter()
        .filter(|(_, coefficient)| coefficient & 1 != 0)
        .map(|(powers, _)| powers.clone())
        .collect())
}

/// Visit the sparse signed differential of one composition, in axis order.
pub(crate) fn differential_column(
    model: &mut Model,
    twist: usize,
    powers: &[usize],
    mut visit: impl FnMut(&mut Model, Monomial, i128) -> Result<()>,
) -> Result<()> {
    check_mask(powers.len(), twist)?;
    model.spend(1 + powers.len())?;
    let mut odd_prefix = false;
    for (axis, &power) in powers.iter().enumerate() {
        let odd = power & 1 != 0;
        let twisted = (twist >> axis) & 1 != 0;
        if odd != twisted {
            // The target exponent is p_i = power + 1, so
            // 1 + (-1)^(p_i + twist_i) is 2 exactly in this branch.
            model.spend(powers.len())?;
            let mut target = powers.to_vec();
            target[axis] = power.checked_add(1).ok_or_else(degree_error)?;
            visit(model, target.into(), if odd_prefix { -2 } else { 2 })?;
        }
        odd_prefix ^= odd;
    }
    Ok(())
}

pub(crate) fn differential(
    model: &mut Model,
    grade: &Grade,
    support: &[(Monomial, i128)],
) -> Result<Support> {
    differential_with_retained(model, grade, support, 0)
}

pub(crate) fn differential_with_retained(
    model: &mut Model,
    grade: &Grade,
    support: &[(Monomial, i128)],
    retained: usize,
) -> Result<Support> {
    grade.next()?;
    let mut sum = Sum::new(retained.saturating_add(cells(support)))?;
    for (powers, coefficient) in support {
        grade.check_powers(model, powers)?;
        differential_column(model, grade.twist, powers, |model, target, incidence| {
            let value = CoefficientSum::from_i128(*coefficient)
                .multiply(incidence)
                .map_err(|_| coefficient_error())?;
            sum.insert(model, target, value)
        })?;
    }
    sum.finish(model)
}

struct Sum<const N: usize = 5> {
    terms: BTreeMap<Monomial, Wide<N>>,
    cells: usize,
    retained: usize,
}

impl<const N: usize> Sum<N> {
    fn new(retained: usize) -> Result<Self> {
        check_storage(retained)?;
        Ok(Self {
            terms: BTreeMap::new(),
            cells: 0,
            retained,
        })
    }

    fn insert(&mut self, model: &mut Model, powers: Monomial, value: Wide<N>) -> Result<()> {
        if value.is_zero() {
            return Ok(());
        }
        let size = powers.len()
            + 1
            + std::mem::size_of::<Wide<N>>().div_ceil(std::mem::size_of::<usize>());
        model.spend(size * (1 + self.terms.len().max(1).ilog2() as usize))?;
        match self.terms.entry(powers) {
            Entry::Vacant(entry) => {
                check_storage(self.retained + self.cells + size)?;
                self.cells += size;
                entry.insert(value);
            }
            Entry::Occupied(mut entry) => {
                let total = entry.get().add(value).map_err(|_| coefficient_error())?;
                if total.is_zero() {
                    self.cells -= size;
                    entry.remove();
                } else {
                    *entry.get_mut() = total;
                }
            }
        }
        Ok(())
    }

    fn finish(self, model: &mut Model) -> Result<Support> {
        model.spend(self.cells)?;
        self.terms
            .into_iter()
            .map(|(powers, number)| Ok((powers, number.signed().ok_or_else(coefficient_error)?)))
            .collect()
    }
}

fn check_storage(cells: usize) -> Result<()> {
    if cells > MAX_PIVOT_CELLS {
        return Err(Error::plain(
            "elementary abelian cochain calculation exceeds the workspace storage limit",
        ));
    }
    Ok(())
}

fn coefficient_error() -> Error {
    Error::plain("elementary abelian cochain coefficient is out of the signed i128 range")
}

fn degree_error() -> Error {
    Error::plain("elementary abelian cochain degree is out of range")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn integral_signs_and_d_squared_match_the_tensor_resolution() {
        let mut model = Model::new();
        let grade = success(Grade::new([2, 5].into(), 2, 0));
        let x = success(literal(&mut model, &grade, vec![1, 1], 1));
        let dx = success(differential(&mut model, &grade, &x));
        let expected = [(Monomial::from([1, 2]), -2), (Monomial::from([2, 1]), 2)];
        assert_eq!(dx.as_ref(), expected.as_slice());
        assert!(success(differential(&mut model, &success(grade.next()), &dx)).is_empty());
        assert!(success(mod_two(&mut model, &dx)).is_empty());
        assert_eq!(
            success(basis(&mut model, 2, 3, 4)),
            [[0, 3], [1, 2], [2, 1], [3, 0]].map(Monomial::from)
        );
        assert!(basis(&mut model, 2, 3, 3).is_err());
        assert!(Grade::new([0].into(), 0, 2).is_err());
    }

    #[test]
    fn differential_cancels_exactly_before_checking_i128_range() {
        let mut model = Model::new();
        let grade = success(Grade::new([0, 1].into(), 3, 0));
        let x = success(literal(&mut model, &grade, vec![1, 2], i128::MAX));
        let y = success(literal(&mut model, &grade, vec![2, 1], -i128::MAX));
        assert!(differential(&mut model, &grade, &x).is_err());
        let sum = success(add(&mut model, &x, &y));
        assert!(success(differential(&mut model, &grade, &sum)).is_empty());
        let max = success(literal(&mut model, &grade, vec![2, 1], i128::MIN));
        assert!(negate(&mut model, &max).is_err());
    }

    #[test]
    fn highest_mask_bit_and_empty_rank_are_supported() {
        let mut model = Model::new();
        let width = usize::BITS as usize;
        let indices: Indices = (0..width).collect();
        let mask = 1 << (width - 1);
        let (grade, value) = success(euler::compute(&mut model, indices, &[mask], false));
        assert_eq!(grade.twist, mask);
        assert_eq!(value.len(), 1);
        assert_eq!(value[0].0[width - 1], 1);
        assert_eq!(value[0].1, -1);
        let (grade, unit) = success(euler::compute(&mut model, [].into(), &[], false));
        assert_eq!(grade.degree, 0);
        assert_eq!(unit.as_ref(), &[(Monomial::from([]), 1)]);
        let (grade, zero) = success(euler::compute(&mut model, [].into(), &[0], false));
        assert!(grade.is_zero());
        assert!(zero.is_empty());
        assert!(euler::compute(&mut model, [].into(), &[], true).is_err());
    }
}
