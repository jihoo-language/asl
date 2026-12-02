//! Invariants of the stabilizer of a nonzero binary character.

pub(crate) mod resolvent;

use std::collections::BTreeSet;

use super::{contract_sq_one, leading_coordinates, list_cells, sum, weight, Generators};
use super::{weighted_degree as dickson_degree, Grade as DicksonGrade, Support};
use crate::elementary_cochains::cohomology::{self, Class, Group};
use crate::elementary_cochains::pullback::Map;
use crate::elementary_cochains::{check_mask, check_storage, mod_two, Grade as IntegralGrade};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::q_koszul::Indices;
use crate::rv_poly::{self, steenrod_action, Monomial, Polynomial};

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) indices: Indices,
    pub(crate) chi: usize,
    pub(crate) degree: usize,
}

impl Grade {
    pub(crate) fn new(indices: Indices, chi: usize, degree: usize) -> Result<Self> {
        if chi == 0 {
            return Err(Error::plain(
                "parabolic Dickson invariants require a nonzero character",
            ));
        }
        check_mask(indices.len(), chi)?;
        Ok(Self {
            indices,
            chi,
            degree,
        })
    }

    pub(crate) fn width(&self) -> usize {
        self.indices.len()
    }

    pub(crate) fn weights(&self) -> impl Iterator<Item = usize> {
        let width = self.width();
        std::iter::once(1).chain((1..width).map(move |axis| weight(width, axis)))
    }

    pub(crate) fn size_hint(&self) -> usize {
        let width = self.width();
        if width == 1 || self.degree < weight(width, width - 1) {
            2
        } else {
            usize::MAX
        }
    }
}

fn degree_error() -> Error {
    Error::plain("parabolic Dickson degree is out of range")
}

fn weighted_degree(grade: &Grade, powers: &[usize]) -> Result<usize> {
    if powers.len() != grade.width() {
        return Err(Error::plain(
            "parabolic Dickson monomials need one exponent for u and each C generator",
        ));
    }
    grade
        .weights()
        .zip(powers)
        .try_fold(0usize, |degree, (weight, &exponent)| {
            let term = weight.checked_mul(exponent).ok_or_else(degree_error)?;
            degree.checked_add(term).ok_or_else(degree_error)
        })
}

pub(crate) fn monomial(
    model: &mut Model,
    indices: Indices,
    chi: usize,
    powers: Vec<usize>,
) -> Result<(Grade, Support)> {
    let mut grade = Grade::new(indices, chi, 0)?;
    model.spend(1 + powers.len())?;
    grade.degree = weighted_degree(&grade, &powers)?;
    Ok((grade, rv_poly::monomial(powers)))
}

pub(crate) fn product_grade(left: &Grade, right: &Grade) -> Result<Grade> {
    if left.indices != right.indices || left.chi != right.chi {
        return Err(Error::plain(
            "parDicksonMul requires identical variable labels and characters",
        ));
    }
    let degree = left
        .degree
        .checked_add(right.degree)
        .ok_or_else(degree_error)?;
    Ok(Grade {
        degree,
        ..left.clone()
    })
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
        if axis == powers.len() {
            if output.len() == limit {
                return Err(Error::plain(
                    "parabolic Dickson basis exceeds the enumeration limit",
                ));
            }
            check_storage(1 + (1 + powers.len()) * (output.len() + 1))?;
            model.spend(1 + powers.len())?;
            powers[0] = remaining;
            output.push(powers.to_vec().into());
            return Ok(());
        }
        let weight = weights[axis];
        for exponent in 0..=remaining / weight {
            powers[axis] = exponent;
            visit(
                model,
                weights,
                powers,
                axis + 1,
                remaining - weight * exponent,
                limit,
                output,
            )?;
        }
        Ok(())
    }

    let width = grade.width();
    let weights: Vec<_> = grade.weights().collect();
    let mut output = Vec::new();
    visit(
        model,
        &weights,
        &mut vec![0; width],
        1,
        grade.degree,
        limit,
        &mut output,
    )?;
    model.spend(rv_poly::cells(&output) * (1 + output.len().max(1).ilog2() as usize))?;
    output.sort_unstable();
    Ok(output)
}

// Adapted coordinates list the free axes v first and u last. Changing a
// basis uses the same binary polynomial substitution as a group pullback.
struct Coordinates {
    adapt: Map,
    restore: Map,
}

impl Coordinates {
    fn new(model: &mut Model, grade: &Grade) -> Result<Self> {
        let width = grade.width();
        model.spend(4 * width)?;
        let pivot = grade.chi.trailing_zeros() as usize;
        let mut adapt = vec![0; width];
        let mut restore = Vec::with_capacity(width);
        let mut pivot_mask = 1 << (width - 1);
        for (axis, row) in adapt.iter_mut().enumerate() {
            if axis == pivot {
                continue;
            }
            *row = 1 << restore.len();
            restore.push(1 << axis);
            if grade.chi & (1 << axis) != 0 {
                pivot_mask |= *row;
            }
        }
        adapt[pivot] = pivot_mask;
        restore.push(grade.chi);
        Ok(Self {
            adapt: Map::new(grade.indices.clone(), width, adapt)?,
            restore: Map::new(grade.indices.clone(), width, restore)?,
        })
    }
}

fn coordinate(width: usize, axis: usize, power: usize) -> Vec<usize> {
    let mut powers = vec![0; width];
    powers[axis] = power;
    powers
}

fn adapted_generators(
    model: &mut Model,
    width: usize,
    transverse: bool,
    retained: usize,
) -> Result<Generators> {
    let last = width - 1;
    let mut coefficients = vec![rv_poly::monomial(coordinate(width, last, 1))];
    if transverse {
        let smaller = Generators::build(model, last, retained + list_cells(&coefficients))?;
        let y: Vec<Polynomial> = (0..last)
            .map(|axis| {
                let mut mixed = coordinate(width, axis, 1);
                mixed[last] = 1;
                [mixed.into(), coordinate(width, axis, 2).into()].into()
            })
            .collect();
        let y = Generators {
            cells: list_cells(&y),
            coefficients: y,
        };
        let live = retained + smaller.cells + y.cells;
        check_storage(live + list_cells(&coefficients))?;
        for coefficient in smaller.coefficients {
            let size = 1 + (width + 1) * coefficient.len();
            let current = live + list_cells(&coefficients);
            check_storage(current + size)?;
            model.spend(size)?;
            // The smaller coefficients are in the y variables. The unused
            // last exponent makes the substitution live in rank s.
            let input: Polynomial = coefficient
                .iter()
                .map(|term| {
                    let mut padded = term.to_vec();
                    padded.push(0);
                    padded.into()
                })
                .collect();
            coefficients.push(y.expand(model, &input, current)?);
        }
    }
    let cells = list_cells(&coefficients);
    check_storage(retained + cells)?;
    Ok(Generators {
        coefficients,
        cells,
    })
}

fn validate(model: &mut Model, grade: &Grade, support: &[Monomial]) -> Result<()> {
    for term in support {
        model.spend(1 + term.len())?;
        if weighted_degree(grade, term)? != grade.degree {
            return Err(Error::plain(
                "parabolic Dickson monomial has the wrong weighted degree",
            ));
        }
    }
    Ok(())
}

pub(crate) fn expand(model: &mut Model, grade: &Grade, support: &[Monomial]) -> Result<Polynomial> {
    validate(model, grade, support)?;
    if support.is_empty() || grade.degree == 0 || grade.width() == 1 {
        return Ok(support.into());
    }
    let retained = rv_poly::cells(support);
    let transverse = support
        .iter()
        .any(|term| term[1..].iter().any(|&power| power != 0));
    let frame = adapted_generators(model, grade.width(), transverse, retained)?;
    let adapted = frame.expand(model, support, 0)?;
    drop(frame);
    Coordinates::new(model, grade)?
        .restore
        .polynomial(model, &adapted, grade.degree)
}

fn parabolic_leading(leading: &[usize]) -> Option<Monomial> {
    let (&power, transverse) = leading.split_last()?;
    let half: Vec<_> = transverse
        .iter()
        .map(|&exponent| (exponent & 1 == 0).then_some(exponent / 2))
        .collect::<Option<_>>()?;
    let transverse = leading_coordinates(&half)?;
    Some(
        std::iter::once(power)
            .chain(transverse.iter().copied())
            .collect(),
    )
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
                "parabolic Dickson decomposition needs a homogeneous polynomial of its grade",
            ));
        }
    }
    if polynomial.is_empty() || grade.degree == 0 || grade.width() == 1 {
        return Ok(polynomial.into());
    }
    let maps = Coordinates::new(model, grade)?;
    let mut remainder = maps.adapt.polynomial(model, polynomial, grade.degree)?;
    let width = grade.width();
    let input_cells = rv_poly::cells(polynomial);
    let transverse = grade.degree >= weight(width, width - 1)
        && remainder
            .iter()
            .any(|term| term[..width - 1].iter().any(|&power| power != 0));
    let frame = adapted_generators(
        model,
        width,
        transverse,
        input_cells + rv_poly::cells(&remainder),
    )?;
    let mut support = BTreeSet::new();
    let term_cells = 1 + width;
    while let Some(lead) = remainder.last() {
        model.spend(term_cells)?;
        let coordinates = parabolic_leading(lead)
            .filter(|powers| weighted_degree(grade, powers).is_ok_and(|degree| degree == grade.degree))
            .ok_or_else(|| Error::plain(format!(
                "polynomial is not invariant under the character stabilizer (unmatched adapted leading exponents {lead:?})"
            )))?;
        let retained = input_cells + rv_poly::cells(&remainder) + term_cells * (support.len() + 1);
        let expansion = frame.expand_term(model, &coordinates, retained)?;
        if expansion.last() != Some(lead) {
            return Err(Error::plain(
                "parabolic Dickson expansion failed its adapted leading-term identity",
            ));
        }
        model.spend(term_cells * (1 + support.len().max(1).ilog2() as usize))?;
        check_storage(retained + frame.cells + rv_poly::cells(&expansion))?;
        if !support.insert(coordinates) {
            return Err(Error::plain(
                "parabolic Dickson subtraction repeated a leading term",
            ));
        }
        remainder = sum(
            model,
            &remainder,
            &expansion,
            input_cells + frame.cells + term_cells * support.len(),
        )?;
    }
    let support: Support = support.into_iter().collect();
    let adapted = frame.expand(model, &support, input_cells)?;
    drop(frame);
    let recomposed = maps.restore.polynomial(model, &adapted, grade.degree)?;
    if !rv_poly::compare(model, &recomposed, polynomial)?.is_eq() {
        return Err(Error::plain(
            "parabolic Dickson coefficients failed to recompose the input polynomial",
        ));
    }
    Ok(support)
}

pub(crate) fn restrict_grade(grade: &DicksonGrade, chi: usize) -> Result<Grade> {
    Grade::new(grade.indices.clone(), chi, grade.degree)
}

pub(crate) fn restrict(
    model: &mut Model,
    grade: &DicksonGrade,
    support: &[Monomial],
    chi: usize,
) -> Result<Support> {
    let target = restrict_grade(grade, chi)?;
    for term in support {
        model.spend(1 + term.len())?;
        if dickson_degree(grade.width(), term)? != grade.degree {
            return Err(Error::plain(
                "Dickson restriction has the wrong weighted degree",
            ));
        }
    }
    if support.is_empty() || grade.degree == 0 || grade.width() == 1 {
        return Ok(support.into());
    }
    let width = grade.width();
    model.spend(3 * width * width)?;
    // Expand the coefficients of F_(s-1)^y(T^2 + uT), using C_(s-1) = 1.
    let mut c0 = coordinate(width, 0, 1);
    c0[1] = 1;
    let mut coefficients = vec![rv_poly::monomial(c0)];
    for axis in 1..width {
        let lower = coordinate(width, axis, 1);
        let mut upper = coordinate(width, 0, 1 << axis);
        if axis + 1 < width {
            upper[axis + 1] = 1;
        }
        coefficients.push([lower.into(), upper.into()].into());
    }
    let frame = Generators {
        cells: list_cells(&coefficients),
        coefficients,
    };
    let output = frame.expand(model, support, 0)?;
    validate(model, &target, &output)?;
    Ok(output)
}

pub(crate) fn integral_grade(grade: &Grade, tau: usize) -> Result<IntegralGrade> {
    if tau > 1 {
        return Err(Error::plain(
            "parDicksonIntegral twist selector must be 0 or 1",
        ));
    }
    if grade.degree == 0 {
        return Err(Error::plain("parDicksonIntegral requires positive degree"));
    }
    IntegralGrade::new(grade.indices.clone(), grade.degree, tau * grade.chi)
}

pub(crate) fn class_grade(grade: &IntegralGrade, chi: usize) -> Result<Grade> {
    let target = Grade::new(grade.indices.clone(), chi, grade.degree)?;
    if grade.degree == 0 || (grade.twist != 0 && grade.twist != chi) {
        return Err(Error::plain(
            "parDicksonOfClass requires positive degree and twist 0 or the selected character",
        ));
    }
    Ok(target)
}

fn active(term: &[usize], tau: usize) -> bool {
    // Sq^1(y_j) = u y_j. Among the Dickson coefficients in y, only
    // C0 has odd y-degree, so it contributes the same parity as u.
    (term[0] ^ term.get(1).copied().unwrap_or(0) ^ tau) & 1 != 0
}

fn twisted_square(
    model: &mut Model,
    polynomial: &[Monomial],
    width: usize,
    twist: usize,
) -> Result<Polynomial> {
    let square = steenrod_action::square(model, polynomial, 1)?;
    if twist == 0 || polynomial.is_empty() {
        return Ok(square);
    }
    let character: Polynomial = (0..width)
        .rev()
        .filter(|&axis| twist & (1 << axis) != 0)
        .map(|axis| coordinate(width, axis, 1).into())
        .collect();
    let product = rv_poly::multiply_with_retained(
        model,
        polynomial,
        &character,
        rv_poly::cells(&square) + rv_poly::cells(polynomial) + rv_poly::cells(&character),
    )?;
    sum(model, &square, &product, rv_poly::cells(polynomial))
}

fn contract_twisted(model: &mut Model, input: &[Monomial], pivot: usize) -> Result<Polynomial> {
    // The pivot twist pairs even powers with their odd successors.
    // Lowering an odd power in that axis contracts this tensor factor.
    let cells = rv_poly::cells(input);
    check_storage(2 * cells)?;
    model.spend(cells)?;
    Ok(input
        .iter()
        .filter(|term| term[pivot] & 1 != 0)
        .map(|term| {
            let mut term = term.to_vec();
            term[pivot] -= 1;
            term.into()
        })
        .collect())
}

pub(crate) fn integral(
    model: &mut Model,
    grade: &Grade,
    support: &[Monomial],
    tau: usize,
) -> Result<Class> {
    let target = integral_grade(grade, tau)?;
    let polynomial = expand(model, grade, support)?;
    if polynomial.is_empty() {
        return Ok(Class::default());
    }
    model.spend(support.len())?;
    let formal_witness = support.iter().find(|term| active(term, tau));
    let image = twisted_square(model, &polynomial, grade.width(), target.twist)?;
    match (formal_witness, image.last()) {
        (Some(formal), Some(actual)) => {
            return Err(Error::plain(format!(
                "parDicksonIntegral requires a twisted Sq^1-closed polynomial (formal monomial {formal:?}, nonzero differential exponent {actual:?})"
            )));
        }
        (None, None) => (),
        _ => {
            return Err(Error::plain(
                "formal and actual parabolic twisted Sq^1 closure disagree",
            ))
        }
    }
    let antecedent = if tau == 0 {
        contract_sq_one(model, &polynomial)?
    } else {
        contract_twisted(model, &polynomial, grade.chi.trailing_zeros() as usize)?
    };
    let image = twisted_square(model, &antecedent, grade.width(), target.twist)?;
    if !rv_poly::compare(model, &image, &polynomial)?.is_eq() {
        return Err(Error::plain(
            "parabolic twisted Sq^1 contraction failed the preimage identity",
        ));
    }
    drop(image);
    let source = IntegralGrade::new(target.indices.clone(), target.degree - 1, target.twist)?;
    let cocycle = cohomology::bockstein(model, &source, &antecedent)?;
    drop(antecedent);
    let group = Group::build(model, &target)?;
    let class = group.project(model, &cocycle)?;
    drop(cocycle);
    let canonical = group.representative(model, &class)?;
    let reduction = mod_two(model, &canonical)?;
    if !rv_poly::compare(model, &reduction, &polynomial)?.is_eq() {
        return Err(Error::plain(
            "integral parabolic Dickson lift has the wrong mod-two reduction",
        ));
    }
    Ok(class)
}

pub(crate) fn of_class(
    model: &mut Model,
    grade: &IntegralGrade,
    class: &Class,
    chi: usize,
) -> Result<Support> {
    let target = class_grade(grade, chi)?;
    let representative = Group::build(model, grade)?.representative(model, class)?;
    let reduction = mod_two(model, &representative)?;
    drop(representative);
    let support = decompose(model, &target, &reduction)?;
    let tau = usize::from(grade.twist != 0);
    model.spend(support.len())?;
    if support.iter().any(|term| active(term, tau)) {
        return Err(Error::plain(
            "parabolic coordinates of the integral class failed twisted Sq^1 closure",
        ));
    }
    Ok(support)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn labels(width: usize) -> Indices {
        (0..width).map(|axis| 2 * axis).collect()
    }

    #[test]
    fn a_mixed_character_stabilizer_contains_invariants_moved_by_gl() {
        let mut model = Model::new();
        let (grade, c) = ok(monomial(&mut model, labels(2), 3, vec![0, 1]));
        let expansion = ok(expand(&mut model, &grade, &c));
        assert_eq!(expansion, rv_poly::monomial(vec![1, 1]));
        assert_eq!(ok(decompose(&mut model, &grade, &expansion)), c);
        let swap = ok(Map::new(labels(2), 2, vec![2, 1]));
        let moved = ok(Map::new(labels(2), 2, vec![3, 2]));
        assert_eq!(ok(swap.polynomial(&mut model, &expansion, 2)), expansion);
        assert_ne!(ok(moved.polynomial(&mut model, &expansion, 2)), expansion);
        assert!(decompose(&mut model, &grade, &rv_poly::monomial(vec![0, 2])).is_err());
    }

    #[test]
    fn restriction_formulas_agree_with_actual_full_dickson_expansion() {
        let mut model = Model::new();
        for width in 1..=3 {
            for generator in 0..width {
                let mut powers = vec![0; width];
                powers[generator] = 1;
                let (grade, input) = ok(super::super::monomial(&mut model, labels(width), powers));
                let actual = ok(super::super::expand(&mut model, &grade, &input));
                for chi in 1..1usize << width {
                    model.reset_work();
                    let output_grade = ok(restrict_grade(&grade, chi));
                    let output = ok(restrict(&mut model, &grade, &input, chi));
                    assert_eq!(ok(expand(&mut model, &output_grade, &output)), actual);
                    assert_eq!(ok(decompose(&mut model, &output_grade, &actual)), output);
                }
            }
        }
    }

    #[test]
    fn both_twists_lift_by_actual_bocksteins_with_the_adapted_sq_one_rule() {
        let mut model = Model::new();
        for (width, chi, tau, powers) in [
            (1, 1, 1, vec![1]),
            (1, 1, 0, vec![2]),
            (2, 3, 0, vec![1, 1]),
            (2, 3, 1, vec![0, 1]),
            (3, 5, 1, vec![2, 1, 1]),
        ] {
            let (grade, support) = ok(monomial(&mut model, labels(width), chi, powers));
            let target = ok(integral_grade(&grade, tau));
            let class = ok(integral(&mut model, &grade, &support, tau));
            assert!(!class.torsion.is_empty());
            assert_eq!(ok(of_class(&mut model, &target, &class, chi)), support);
        }
        let (grade, support) = ok(monomial(&mut model, labels(3), 5, vec![0, 1, 0]));
        let error = integral(&mut model, &grade, &support, 0).err().unwrap();
        assert!(error.message.contains("nonzero differential exponent"));
        assert!(integral(&mut model, &grade, &support, 2).is_err());

        for width in 1..=3 {
            let chi = (1 << width) - 1;
            for axis in 0..width {
                for tau in 0..=1 {
                    let (grade, term) = ok(monomial(
                        &mut model,
                        labels(width),
                        chi,
                        coordinate(width, axis, 1),
                    ));
                    let p = ok(expand(&mut model, &grade, &term));
                    let image = ok(twisted_square(&mut model, &p, width, tau * chi));
                    if active(&term[0], tau) {
                        let mut powers = term[0].to_vec();
                        powers[0] += 1;
                        let (image_grade, formal) =
                            ok(monomial(&mut model, labels(width), chi, powers));
                        assert_eq!(image, ok(expand(&mut model, &image_grade, &formal)));
                    } else {
                        assert!(image.is_empty());
                    }
                }
            }
        }
    }

    #[test]
    fn high_frobenius_powers_and_finite_basis_limits_are_checked() {
        let mut model = Model::new();
        let (grade, term) = ok(monomial(&mut model, labels(3), 5, vec![64, 0, 0]));
        let p = ok(expand(&mut model, &grade, &term));
        let expected: Polynomial = [vec![0, 0, 64].into(), vec![64, 0, 0].into()].into();
        assert_eq!(p, expected);
        assert_eq!(ok(decompose(&mut model, &grade, &p)), term);
        assert!(basis(&mut model, &grade, 4).is_err());
        let small = ok(Grade::new(labels(2), 3, 4));
        assert_eq!(
            ok(basis(&mut model, &small, 4)),
            vec![vec![0, 2].into(), vec![2, 1].into(), vec![4, 0].into()]
        );
        assert!(Grade::new(labels(2), 0, 4).is_err());
        assert!(Grade::new(labels(2), 4, 4).is_err());
        assert!(monomial(&mut model, labels(2), 1, vec![0, usize::MAX]).is_err());
    }

    #[test]
    fn the_pivot_contracts_the_whole_mixed_twisted_polynomial_complex() {
        let mut model = Model::new();
        let twist = 6usize;
        let pivot = twist.trailing_zeros() as usize;
        for powers in [[0, 0, 0], [2, 1, 3], [3, 2, 0], [1, 5, 2]] {
            let polynomial = rv_poly::monomial(powers.into());
            let d = ok(twisted_square(&mut model, &polynomial, 3, twist));
            let hd = ok(contract_twisted(&mut model, &d, pivot));
            let h = ok(contract_twisted(&mut model, &polynomial, pivot));
            let dh = ok(twisted_square(&mut model, &h, 3, twist));
            assert_eq!(ok(rv_poly::add(&mut model, &hd, &dh)), polynomial);
        }
    }
}
