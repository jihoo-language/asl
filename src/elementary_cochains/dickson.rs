//! Weighted Dickson coordinates and the positive integral lift.

pub(crate) mod margolis;
pub(crate) mod parabolic;

use std::collections::BTreeSet;

use super::cohomology::{self, Class, Group};
use super::{check_mask, check_storage, mod_two, Grade as IntegralGrade};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::q_koszul::Indices;
use crate::rv_poly::steenrod_action;
use crate::rv_poly::{self, Monomial, Polynomial};

pub(crate) type Support = Polynomial;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) indices: Indices,
    pub(crate) degree: usize,
}

impl Grade {
    pub(crate) fn new(indices: Indices, degree: usize) -> Result<Self> {
        check_mask(indices.len(), 0)?;
        Ok(Self { indices, degree })
    }

    pub(crate) fn width(&self) -> usize {
        self.indices.len()
    }

    pub(crate) fn weights(&self) -> impl Iterator<Item = usize> + '_ {
        let width = self.width();
        (0..width).map(move |axis| weight(width, axis))
    }

    /// Larger components use the model's saturating size estimate.
    pub(crate) fn size_hint(&self) -> usize {
        match self.width() {
            _ if self.degree == 0 => 2,
            0 => 1,
            1 => 2,
            width if self.degree <= weight(width, 0) => {
                // Below twice the least weight, a monomial uses at most one generator.
                1 + usize::from(self.weights().any(|weight| weight == self.degree))
            }
            _ => usize::MAX,
        }
    }
}

fn weight(width: usize, axis: usize) -> usize {
    // Compute 2^width - 2^axis without representing 2^width itself.
    let all_bits = usize::MAX >> (usize::BITS as usize - width);
    all_bits - ((1usize << axis) - 1)
}

fn weighted_degree(width: usize, powers: &[usize]) -> Result<usize> {
    if powers.len() != width {
        return Err(Error::plain(
            "Dickson monomials need one exponent per generator",
        ));
    }
    powers
        .iter()
        .enumerate()
        .try_fold(0, |degree: usize, (i, &power)| {
            let term = weight(width, i)
                .checked_mul(power)
                .ok_or_else(degree_error)?;
            degree.checked_add(term).ok_or_else(degree_error)
        })
}

fn degree_error() -> Error {
    Error::plain("Dickson weighted degree is out of range")
}

pub(crate) fn monomial(
    model: &mut Model,
    indices: Indices,
    powers: Vec<usize>,
) -> Result<(Grade, Support)> {
    check_mask(indices.len(), 0)?;
    model.spend(1 + powers.len())?;
    let degree = weighted_degree(indices.len(), &powers)?;
    Ok((Grade::new(indices, degree)?, rv_poly::monomial(powers)))
}

pub(crate) fn product_grade(left: &Grade, right: &Grade) -> Result<Grade> {
    if left.indices != right.indices {
        return Err(Error::plain(
            "dicksonMul requires identical variable labels",
        ));
    }
    let degree = left
        .degree
        .checked_add(right.degree)
        .ok_or_else(degree_error)?;
    Grade::new(left.indices.clone(), degree)
}

pub(crate) fn basis(model: &mut Model, grade: &Grade, limit: usize) -> Result<Vec<Monomial>> {
    fn visit(
        model: &mut Model,
        weights: &[usize],
        powers: &mut [usize],
        axis: usize,
        remaining: usize,
        limit: usize,
        output: &mut Vec<Monomial>,
    ) -> Result<()> {
        model.spend(1)?;
        if axis == weights.len() {
            if remaining == 0 {
                if output.len() == limit {
                    return Err(Error::plain("Dickson basis exceeds the enumeration limit"));
                }
                check_storage(1 + (1 + powers.len()) * (output.len() + 1))?;
                model.spend(1 + powers.len())?;
                output.push(powers.to_vec().into());
            }
            return Ok(());
        }
        let weight = weights[axis];
        if axis + 1 == weights.len() {
            if remaining % weight == 0 {
                powers[axis] = remaining / weight;
                visit(model, weights, powers, axis + 1, 0, limit, output)?;
            }
            return Ok(());
        }
        // The residual is divisible by 2^axis. The current weight has
        // valuation axis, and all later weights have larger valuations.
        let parity = (remaining >> axis) & 1;
        for power in (parity..=remaining / weight).step_by(2) {
            powers[axis] = power;
            visit(
                model,
                weights,
                powers,
                axis + 1,
                remaining - weight * power,
                limit,
                output,
            )?;
        }
        Ok(())
    }

    let weights: Vec<_> = grade.weights().collect();
    let mut output = Vec::new();
    visit(
        model,
        &weights,
        &mut vec![0; grade.width()],
        0,
        grade.degree,
        limit,
        &mut output,
    )?;
    Ok(output)
}

pub(crate) fn check_support(model: &mut Model, grade: &Grade, support: &[Monomial]) -> Result<()> {
    let mut previous = None;
    for term in support {
        model.spend(1 + term.len())?;
        if weighted_degree(grade.width(), term)? != grade.degree {
            return Err(Error::plain(
                "Dickson monomial has the wrong weighted degree",
            ));
        }
        if previous.is_some_and(|previous| previous >= term) {
            return Err(Error::plain(
                "Dickson support must be sorted and contain distinct monomials",
            ));
        }
        previous = Some(term);
    }
    Ok(())
}

pub(crate) fn expand(model: &mut Model, grade: &Grade, support: &[Monomial]) -> Result<Polynomial> {
    check_support(model, grade, support)?;
    if support.is_empty() || grade.degree == 0 || grade.width() == 1 {
        return Ok(support.into());
    }
    let generators = Generators::build(model, grade.width(), rv_poly::cells(support))?;
    generators.expand(model, support, 0)
}

pub(crate) fn decompose(
    model: &mut Model,
    grade: &Grade,
    polynomial: &[Monomial],
) -> Result<Support> {
    for term in polynomial {
        model.spend(1 + term.len())?;
        if term.len() != grade.width() || rv_poly::degree(term)? != grade.degree {
            return Err(Error::plain(
                "Dickson decomposition needs a homogeneous polynomial of its grade",
            ));
        }
    }
    if polynomial.is_empty() || grade.degree == 0 || grade.width() == 1 {
        return Ok(polynomial.into());
    }
    let input_cells = rv_poly::cells(polynomial);
    let generators = Generators::build(model, grade.width(), input_cells)?;
    let mut remainder: Polynomial = polynomial.into();
    let mut support = BTreeSet::new();
    let term_cells = 1 + grade.width();
    while let Some(lead) = remainder.last() {
        model.spend(term_cells)?;
        let coords = leading_coordinates(lead).ok_or_else(|| {
            Error::plain(format!(
                "polynomial is not GL-invariant (unmatched leading exponents {lead:?})"
            ))
        })?;
        if weighted_degree(grade.width(), &coords)? != grade.degree {
            return Err(Error::plain(
                "Dickson leading exponents have the wrong weighted degree",
            ));
        }
        let retained = input_cells + rv_poly::cells(&remainder) + term_cells * (support.len() + 1);
        let expanded = generators.expand_term(model, &coords, retained)?;
        if expanded.last() != Some(lead) {
            return Err(Error::plain(
                "Dickson generator expansion failed its leading-term identity",
            ));
        }
        model.spend(term_cells * (1 + support.len().max(1).ilog2() as usize))?;
        check_storage(retained + generators.cells + rv_poly::cells(&expanded))?;
        if !support.insert(coords) {
            return Err(Error::plain(
                "Dickson triangular subtraction repeated a leading term",
            ));
        }
        remainder = sum(
            model,
            &remainder,
            &expanded,
            retained + generators.cells + rv_poly::cells(&expanded),
        )?;
    }
    let support: Support = support.into_iter().collect();
    let recomposed = generators.expand(model, &support, input_cells)?;
    if !rv_poly::compare(model, &recomposed, polynomial)?.is_eq() {
        return Err(Error::plain(
            "Dickson coefficients failed to recompose the input polynomial",
        ));
    }
    Ok(support)
}

fn leading_coordinates(powers: &[usize]) -> Option<Monomial> {
    let mut coordinates = Vec::with_capacity(powers.len());
    let mut previous = 0;
    for (i, &power) in powers.iter().rev().enumerate() {
        let divisor = 1usize << i;
        if power % divisor != 0 {
            return None;
        }
        let partial = power / divisor;
        coordinates.push(partial.checked_sub(previous)?);
        previous = partial;
    }
    Some(coordinates.into())
}

pub(crate) fn integral_grade(grade: &Grade) -> Result<IntegralGrade> {
    if grade.degree == 0 {
        return Err(Error::plain("dicksonIntegral requires positive degree"));
    }
    IntegralGrade::new(grade.indices.clone(), grade.degree, 0)
}

pub(crate) fn class_grade(grade: &IntegralGrade) -> Result<Grade> {
    if grade.degree == 0 || grade.twist != 0 {
        return Err(Error::plain(
            "dicksonOfClass requires a positive-degree class with trivial twist",
        ));
    }
    Grade::new(grade.indices.clone(), grade.degree)
}

pub(crate) fn integral(model: &mut Model, grade: &Grade, support: &[Monomial]) -> Result<Class> {
    let target = integral_grade(grade)?;
    let polynomial = expand(model, grade, support)?;
    if polynomial.is_empty() {
        return Ok(Class::default());
    }
    if !steenrod_action::square(model, &polynomial, 1)?.is_empty() {
        return Err(Error::plain(
            "dicksonIntegral requires the Dickson polynomial to be Sq^1-closed",
        ));
    }
    let antecedent = contract_sq_one(model, &polynomial)?;
    let square = steenrod_action::square(model, &antecedent, 1)?;
    if !rv_poly::compare(model, &polynomial, &square)?.is_eq() {
        return Err(Error::plain(
            "Dickson Sq^1 contraction failed the preimage identity",
        ));
    }
    drop(square);
    let source = IntegralGrade::new(grade.indices.clone(), grade.degree - 1, 0)?;
    let cocycle = cohomology::bockstein(model, &source, &antecedent)?;
    drop(antecedent);
    let reduction = mod_two(model, &cocycle)?;
    if !rv_poly::compare(model, &polynomial, &reduction)?.is_eq() {
        return Err(Error::plain(
            "integral Dickson lift has the wrong mod-two reduction",
        ));
    }
    Group::build(model, &target)?.project(model, &cocycle)
}

pub(crate) fn of_class(model: &mut Model, grade: &IntegralGrade, class: &Class) -> Result<Support> {
    let output = class_grade(grade)?;
    if class.free.is_empty() && class.torsion.is_empty() {
        return Ok([].into());
    }
    let representative = Group::build(model, grade)?.representative(model, class)?;
    let reduction = mod_two(model, &representative)?;
    drop(representative);
    decompose(model, &output, &reduction)
}

// Contract the first nonconstant one-variable factor in the tensor product
// of complexes F2[x_i], where Sq^1 pairs odd powers with the next even power.
fn contract_sq_one(model: &mut Model, input: &[Monomial]) -> Result<Polynomial> {
    let input_cells = rv_poly::cells(input);
    check_storage(2 * input_cells)?;
    model.spend(input_cells * (1 + input.len().max(1).ilog2() as usize))?;
    let mut output = BTreeSet::new();
    for term in input {
        let Some(i) = term.iter().position(|&power| power != 0) else {
            continue;
        };
        if term[i] & 1 == 0 {
            let mut term = term.to_vec();
            term[i] -= 1;
            let term = term.into();
            if !output.remove(&term) {
                output.insert(term);
            }
        }
    }
    Ok(output.into_iter().collect())
}

struct Generators {
    coefficients: Vec<Polynomial>,
    cells: usize,
}

impl Generators {
    fn build(model: &mut Model, width: usize, retained: usize) -> Result<Self> {
        let unit = rv_poly::monomial(vec![0; width]);
        let mut coefficients = vec![unit.clone()];
        for axis in 0..width {
            let retained = retained + list_cells(&coefficients);
            let evaluated = evaluate(model, &coefficients, axis, retained)?;
            let retained = retained + rv_poly::cells(&evaluated);
            let mut next_cells = axis + 2;
            check_storage(retained + next_cells)?;
            let mut next = Vec::with_capacity(axis + 2);
            for (i, coefficient) in coefficients.iter().enumerate() {
                let current = retained + next_cells;
                let cross =
                    rv_poly::multiply_with_retained(model, &evaluated, coefficient, current)?;
                let square: Polynomial = if i == 0 {
                    [].into()
                } else {
                    frobenius(
                        model,
                        &coefficients[i - 1],
                        1,
                        current + rv_poly::cells(&cross),
                    )?
                };
                let result = sum(
                    model,
                    &cross,
                    &square,
                    current + rv_poly::cells(&cross) + rv_poly::cells(&square),
                )?;
                next_cells += rv_poly::cells(&result);
                next.push(result);
            }
            next.push(unit.clone());
            coefficients = next;
        }
        coefficients.pop();
        let cells = list_cells(&coefficients);
        check_storage(retained + cells)?;
        Ok(Self {
            coefficients,
            cells,
        })
    }

    fn expand(
        &self,
        model: &mut Model,
        support: &[Monomial],
        retained: usize,
    ) -> Result<Polynomial> {
        let retained = retained + rv_poly::cells(support);
        let mut result: Polynomial = [].into();
        for term in support {
            let current = retained + rv_poly::cells(&result);
            let expanded = self.expand_term(model, term, current)?;
            result = sum(
                model,
                &result,
                &expanded,
                current + self.cells + rv_poly::cells(&expanded),
            )?;
        }
        Ok(result)
    }

    fn expand_term(
        &self,
        model: &mut Model,
        powers: &[usize],
        retained: usize,
    ) -> Result<Polynomial> {
        let retained = retained + self.cells;
        check_storage(retained + 2 + powers.len())?;
        let mut product = rv_poly::monomial(vec![0; powers.len()]);
        for (&power, coefficient) in powers.iter().zip(&self.coefficients) {
            let mut remaining = power;
            model.spend(1)?;
            while remaining != 0 {
                let bit = remaining.trailing_zeros();
                remaining &= remaining - 1;
                let current = retained + rv_poly::cells(&product);
                let factor = frobenius(model, coefficient, bit, current)?;
                product = rv_poly::multiply_with_retained(
                    model,
                    &product,
                    &factor,
                    current + rv_poly::cells(&factor),
                )?;
            }
        }
        Ok(product)
    }
}

fn list_cells(polynomials: &[Polynomial]) -> usize {
    polynomials.len() + polynomials.iter().map(|p| rv_poly::cells(p)).sum::<usize>()
}

fn evaluate(
    model: &mut Model,
    coefficients: &[Polynomial],
    axis: usize,
    retained: usize,
) -> Result<Polynomial> {
    let size = list_cells(coefficients);
    check_storage(retained + size)?;
    model.spend(size)?;
    let mut result: Vec<Monomial> = Vec::new();
    for (i, polynomial) in coefficients.iter().enumerate() {
        for term in polynomial.iter() {
            let mut term = term.to_vec();
            term[axis] = 1usize.checked_shl(i as u32).ok_or_else(degree_error)?;
            result.push(term.into());
        }
    }
    model.spend(size * (1 + result.len().max(1).ilog2() as usize))?;
    result.sort_unstable();
    Ok(result.into())
}

fn frobenius(
    model: &mut Model,
    input: &Polynomial,
    bit: u32,
    retained: usize,
) -> Result<Polynomial> {
    if bit == 0 {
        return Ok(input.clone());
    }
    let factor = 1usize.checked_shl(bit).ok_or_else(degree_error)?;
    let size = rv_poly::cells(input);
    check_storage(retained + size)?;
    model.spend(size)?;
    input
        .iter()
        .map(|term| {
            term.iter()
                .map(|power| power.checked_mul(factor).ok_or_else(degree_error))
                .collect::<Result<Monomial>>()
        })
        .collect()
}

fn sum(
    model: &mut Model,
    left: &[Monomial],
    right: &[Monomial],
    retained: usize,
) -> Result<Polynomial> {
    check_storage(retained + rv_poly::cells(left) + rv_poly::cells(right))?;
    rv_poly::add(model, left, right)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn recurrence_agrees_with_the_product_of_all_linear_forms() {
        let mut model = Model::new();
        for width in 0..=3 {
            let generators = ok(Generators::build(&mut model, width, 0));
            let mut product = rv_poly::monomial(vec![0; width + 1]);
            for mask in 0..1usize << width {
                let factor: Polynomial = (0..=width)
                    .rev()
                    .filter(|&axis| axis == width || mask & (1 << axis) != 0)
                    .map(|axis| {
                        let mut power = vec![0; width + 1];
                        power[axis] = 1;
                        power.into()
                    })
                    .collect();
                product = ok(rv_poly::multiply(&mut model, &product, &factor));
            }
            for i in 0..width {
                let coefficient: Polynomial = product
                    .iter()
                    .filter(|term| term[width] == 1 << i)
                    .map(|term| term[..width].into())
                    .collect();
                assert_eq!(generators.coefficients[i], coefficient);
            }
        }
    }

    #[test]
    fn leading_coefficients_and_sq_one_match_the_expected_generators() {
        let mut model = Model::new();
        for width in 1..=4 {
            let generators = ok(Generators::build(&mut model, width, 0));
            for (i, p) in generators.coefficients.iter().enumerate() {
                let mut expected = vec![0; width];
                expected[i] = 1;
                assert_eq!(
                    leading_coordinates(p.last().unwrap()).unwrap().as_ref(),
                    expected
                );
                let square = ok(steenrod_action::square(&mut model, p, 1));
                if width == 1 {
                    assert_eq!(square, rv_poly::monomial(vec![2]));
                } else if i == 1 {
                    assert_eq!(square, generators.coefficients[0]);
                } else {
                    assert!(square.is_empty());
                }
            }
        }
    }

    #[test]
    fn basis_and_recomposition_include_small_and_native_width_edges() {
        let mut model = Model::new();
        let labels: Indices = [1, 5, 8].into();
        let grade = ok(Grade::new(labels, 12));
        let basis = ok(basis(&mut model, &grade, 2));
        let expected: [Monomial; 2] = [[0, 0, 3].into(), [0, 2, 0].into()];
        assert_eq!(basis, expected);
        let reversed = [expected[1].clone(), expected[0].clone()];
        assert!(check_support(&mut model, &grade, &reversed).is_err());
        let expanded = ok(expand(&mut model, &grade, &basis));
        assert_eq!(ok(decompose(&mut model, &grade, &expanded)).as_ref(), basis);
        assert!(decompose(&mut model, &grade, &rv_poly::monomial(vec![0, 0, 12])).is_err());

        let labels: Indices = (0..usize::BITS as usize).collect();
        let mut powers = vec![0; labels.len()];
        powers[0] = 1;
        let (grade, word) = ok(monomial(&mut model, labels.clone(), powers.clone()));
        assert_eq!(grade.degree, usize::MAX);
        assert_eq!(ok(super::basis(&mut model, &grade, 1)), &*word);
        assert!(product_grade(&grade, &grade).is_err());
        powers[0] = 2;
        assert!(monomial(&mut model, labels, powers).is_err());
    }
}
