//! Integral substitutions of augmented monomial bases and their jets.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
use std::rc::Rc;

use super::{check_storage, total, Cochain, Exponent, Jet, Shape, MAX_MONOMIALS};
use crate::elementary_cochains::{self as eab, Sum};
use crate::error::{Error, Result};
use crate::integer_smith::{reduce_with_retained, Matrix, Smith, Track};
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_qp_quad::Wide;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct PolynomialGrade {
    pub(crate) base: Rc<str>,
    pub(crate) character: usize,
}

impl PolynomialGrade {
    pub(crate) fn is_zero(&self, shape: &Shape) -> bool {
        shape
            .monomials()
            .iter()
            .all(|powers| shape.character_at(powers).ok() != Some(self.character))
    }
}

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) source: Rc<str>,
    pub(crate) target: Rc<str>,
}

impl Grade {
    pub(crate) fn compose(&self, then: &Self) -> Result<Self> {
        if self.target != then.source {
            return Err(error("composition requires the same named middle base"));
        }
        Ok(Self {
            source: self.source.clone(),
            target: then.target.clone(),
        })
    }

    pub(crate) fn inverse(&self) -> Self {
        Self {
            source: self.target.clone(),
            target: self.source.clone(),
        }
    }
}

fn error(message: &str) -> Error {
    Error::plain(format!("monomial base {message}"))
}

fn range_error() -> Error {
    error("coefficient exceeds the signed 128-bit range")
}

#[derive(Default, Debug, Eq, PartialEq)]
pub(crate) struct Polynomial {
    terms: Vec<(usize, i128)>,
}

impl Polynomial {
    pub(crate) fn literal(shape: &Shape, powers: &[usize], coefficient: i128) -> Result<Self> {
        let index = shape.require_index(powers)?;
        let terms = if coefficient == 0 {
            Vec::new()
        } else {
            vec![(index, coefficient)]
        };
        Ok(Self { terms })
    }

    pub(crate) fn variable(shape: &Shape, axis: usize) -> Result<Self> {
        let mut powers = vec![0; shape.characters().len()];
        *powers
            .get_mut(axis)
            .ok_or_else(|| error("parameter index is out of range"))? = 1;
        Ok(Self {
            terms: shape.index(&powers).map_or_else(Vec::new, |i| vec![(i, 1)]),
        })
    }

    pub(crate) fn terms(&self) -> &[(usize, i128)] {
        &self.terms
    }

    pub(crate) fn cells(&self) -> usize {
        2 + 4 * self.terms.len()
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        model.allocate(self.cells())?;
        Ok(Rc::new(self))
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        model.spend(1 + self.terms.len().min(other.terms.len()))?;
        Ok(self.terms.cmp(&other.terms))
    }

    pub(crate) fn add(&self, model: &mut Model, other: &Self) -> Result<Self> {
        let live = self.cells() + other.cells();
        check_storage(3 * live)?;
        model.spend(live)?;
        let mut left = self.terms.iter().peekable();
        let mut right = other.terms.iter().peekable();
        let mut terms = Vec::new();
        while let (Some(a), Some(b)) = (left.peek(), right.peek()) {
            let entry = match a.0.cmp(&b.0) {
                Ordering::Less => *left.next().unwrap(),
                Ordering::Greater => *right.next().unwrap(),
                Ordering::Equal => {
                    let (i, c) = *left.next().unwrap();
                    let coefficient = c
                        .checked_add(right.next().unwrap().1)
                        .ok_or_else(range_error)?;
                    (i, coefficient)
                }
            };
            if entry.1 != 0 {
                terms.push(entry);
            }
        }
        terms.extend(left.copied());
        terms.extend(right.copied());
        Ok(Self { terms })
    }

    pub(crate) fn negate(&self, model: &mut Model) -> Result<Self> {
        check_storage(2 * self.cells())?;
        model.spend(self.cells())?;
        let terms = self
            .terms
            .iter()
            .map(|&(i, c)| Ok((i, c.checked_neg().ok_or_else(range_error)?)))
            .collect::<Result<_>>()?;
        Ok(Self { terms })
    }

    pub(crate) fn multiply(&self, model: &mut Model, shape: &Shape, other: &Self) -> Result<Self> {
        let live = shape.cells() + self.cells() + other.cells();
        check_storage(live + wide_cells::<10>(self.terms.len()))?;
        model.spend(self.terms.len())?;
        let left = self
            .terms
            .iter()
            .map(|&(i, c)| (i, Wide::from_i128(c)))
            .collect::<WidePolynomial<10>>();
        let result = multiply(model, shape, &left, other, live)?;
        narrow(model, result, live)
    }

    fn check_image(&self, model: &mut Model, shape: &Shape, character: usize) -> Result<()> {
        let mut previous = None;
        for &(i, coefficient) in &self.terms {
            let powers = shape
                .monomials()
                .get(i)
                .ok_or_else(|| error("polynomial index is outside its declared base"))?;
            model.spend(1 + powers.len())?;
            if i == 0 {
                return Err(error(
                    "parameter images must have zero constant coefficient",
                ));
            }
            if coefficient == 0 || previous.is_some_and(|last| last >= i) {
                return Err(error("polynomial support is not normalized"));
            }
            if shape.character_at(powers)? != character {
                return Err(error(&format!(
                    "image term {powers:?} has the wrong character"
                )));
            }
            previous = Some(i);
        }
        Ok(())
    }

    fn norm_bound(&self) -> usize {
        let max = self
            .terms
            .iter()
            .map(|(_, coefficient)| coefficient.unsigned_abs())
            .max()
            .unwrap_or(0);
        let exponent = u128::BITS - max.saturating_sub(1).leading_zeros();
        exponent as usize
            + (usize::BITS - self.terms.len().saturating_sub(1).leading_zeros()) as usize
    }
}

type WidePolynomial<const N: usize> = BTreeMap<usize, Wide<N>>;

// Every contributing substituted monomial uses at most MAX_MONOMIALS
// input factors. Each input polynomial has at most MAX_MONOMIALS terms.
const MAX_BITS: usize = (MAX_MONOMIALS + 1) * (128 + MAX_MONOMIALS.ilog2() as usize) + 3;
const MAX_LIMBS: usize = MAX_BITS.div_ceil(32);

macro_rules! wide {
    ($bound:expr, $operation:ident, $($arg:expr),+ $(,)?) => {
        match $bound {
            0..=320 => $operation::<10>($($arg),+),
            321..=1280 => $operation::<40>($($arg),+),
            1281..=5120 => $operation::<160>($($arg),+),
            _ => $operation::<MAX_LIMBS>($($arg),+),
        }
    };
}

fn wide_cells<const N: usize>(len: usize) -> usize {
    (6 + N) * len
}

fn accumulate<const N: usize>(
    model: &mut Model,
    output: &mut WidePolynomial<N>,
    index: usize,
    value: Wide<N>,
    retained: usize,
) -> Result<()> {
    model.spend(N + 1 + output.len().max(1).ilog2() as usize)?;
    let value = match output.get(&index) {
        Some(old) => old.add(value)?,
        None => value,
    };
    if value.is_zero() {
        output.remove(&index);
    } else {
        check_storage(retained + wide_cells::<N>(output.len() + 1))?;
        output.insert(index, value);
    }
    Ok(())
}

fn multiply<const N: usize>(
    model: &mut Model,
    shape: &Shape,
    left: &WidePolynomial<N>,
    right: &Polynomial,
    retained: usize,
) -> Result<WidePolynomial<N>> {
    let retained = retained + wide_cells::<N>(left.len());
    let mut output = WidePolynomial::new();
    for (&a, &coefficient) in left {
        for &(b, scalar) in &right.terms {
            if let Some(powers) =
                shape.product(model, &shape.monomials()[a], &shape.monomials()[b])?
            {
                let index = shape.require_index(&powers)?;
                model.spend(6 * N)?;
                accumulate(
                    model,
                    &mut output,
                    index,
                    coefficient.multiply(scalar)?,
                    retained,
                )?;
            }
        }
    }
    Ok(output)
}

fn narrow<const N: usize>(
    model: &mut Model,
    value: WidePolynomial<N>,
    retained: usize,
) -> Result<Polynomial> {
    let len = value.len();
    check_storage(retained + wide_cells::<N>(len) + 2 + 4 * len)?;
    model.spend(N * len)?;
    let terms = value
        .into_iter()
        .map(|(index, coefficient)| Ok((index, coefficient.signed().ok_or_else(range_error)?)))
        .collect::<Result<_>>()?;
    Ok(Polynomial { terms })
}

fn decimal<const N: usize>(model: &mut Model, value: Wide<N>) -> Result<String> {
    if let Some(coefficient) = value.signed() {
        return Ok(coefficient.to_string());
    }
    let mut magnitude = value.magnitude;
    let mut chunks = Vec::new();
    while !magnitude.is_zero() {
        model.spend(N)?;
        let (quotient, digit) = magnitude.divide_u32(1_000_000_000);
        magnitude = quotient;
        chunks.push(digit);
    }
    if 20 + 9 * chunks.len() > MAX_SHOWN_BYTES {
        return Err(error("relation coefficient exceeds the output limit"));
    }
    let mut text = if value.negative {
        "-".to_string()
    } else {
        String::new()
    };
    write!(text, "{}", chunks.pop().unwrap()).unwrap();
    for digit in chunks.into_iter().rev() {
        write!(text, "{digit:09}").unwrap();
    }
    Ok(text)
}

fn border(model: &mut Model, shape: &Shape, retained: usize) -> Result<BTreeSet<Exponent>> {
    let mut result = BTreeSet::new();
    let width = shape.characters().len();
    let work = 1 + (1 + width) * (1 + shape.monomials().len().max(1).ilog2() as usize);
    for powers in shape.monomials() {
        let mut candidate = powers.to_vec();
        for axis in 0..width {
            model.spend(work)?;
            candidate[axis] += 1;
            if shape.index(&candidate).is_none() && !result.contains(candidate.as_slice()) {
                let mut minimal = true;
                for previous in 0..width {
                    if candidate[previous] == 0 {
                        continue;
                    }
                    model.spend(work)?;
                    candidate[previous] -= 1;
                    minimal &= shape.index(&candidate).is_some();
                    candidate[previous] += 1;
                    if !minimal {
                        break;
                    }
                }
                if minimal {
                    check_storage(retained + (7 + width) * (result.len() + 1))?;
                    result.insert(Exponent::from(candidate.as_slice()));
                }
            }
            candidate[axis] -= 1;
        }
    }
    Ok(result)
}

pub(crate) struct BaseMap {
    grade: Grade,
    source: Rc<Shape>,
    target: Rc<Shape>,
    images: Vec<Rc<Polynomial>>,
    norm_bounds: Vec<usize>,
    target_degree: usize,
    cells: usize,
}

impl BaseMap {
    pub(crate) fn new(
        model: &mut Model,
        grade: Grade,
        source: Rc<Shape>,
        target: Rc<Shape>,
        images: Vec<Rc<Polynomial>>,
    ) -> Result<Self> {
        if source.characters().len() != images.len() {
            return Err(error("requires one image for each source parameter"));
        }
        let cells = source.cells()
            + target.cells()
            + 6
            + 2 * images.len()
            + images.iter().map(|image| image.cells()).sum::<usize>();
        check_storage(cells)?;
        let mut norm_bounds = Vec::with_capacity(images.len());
        for (&character, image) in source.characters().iter().zip(&images) {
            image.check_image(model, &target, character)?;
            norm_bounds.push(image.norm_bound());
        }
        let target_degree = total(target.monomials().last().unwrap());
        let map = Self {
            grade,
            source,
            target,
            images,
            norm_bounds,
            target_degree,
            cells,
        };
        let relations = border(model, &map.source, cells)?;
        let live = cells + (7 + map.source.characters().len()) * relations.len();
        for powers in relations {
            let bits = map.word_bound(&powers);
            wide!(bits, verify_relation, model, &map, &powers, live)?;
        }
        Ok(map)
    }

    pub(crate) fn identity(model: &mut Model, base: Rc<str>, shape: Rc<Shape>) -> Result<Self> {
        let images = (0..shape.characters().len())
            .map(|i| Polynomial::variable(&shape, i)?.persist(model))
            .collect::<Result<_>>()?;
        Self::new(
            model,
            Grade {
                source: base.clone(),
                target: base,
            },
            shape.clone(),
            shape,
            images,
        )
    }

    pub(crate) fn grade(&self) -> &Grade {
        &self.grade
    }
    pub(crate) fn source(&self) -> &Rc<Shape> {
        &self.source
    }
    pub(crate) fn target(&self) -> &Rc<Shape> {
        &self.target
    }
    pub(crate) fn images(&self) -> &[Rc<Polynomial>] {
        &self.images
    }

    pub(crate) fn image(&self, axis: usize) -> Result<&Rc<Polynomial>> {
        self.images
            .get(axis)
            .ok_or_else(|| error("parameter index is out of range"))
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        model.allocate(6 + 2 * self.images.len())?;
        Ok(Rc::new(self))
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        for (a, b) in self.images.iter().zip(&other.images) {
            let order = a.compare(model, b)?;
            if !order.is_eq() {
                return Ok(order);
            }
        }
        Ok(self.images.len().cmp(&other.images.len()))
    }

    fn word_bound(&self, powers: &[usize]) -> usize {
        if total(powers) > self.target_degree {
            return 1;
        }
        1 + powers
            .iter()
            .zip(&self.norm_bounds)
            .map(|(&power, &bits)| power * bits)
            .sum::<usize>()
    }

    fn word<const N: usize>(
        &self,
        model: &mut Model,
        powers: &[usize],
        retained: usize,
    ) -> Result<WidePolynomial<N>> {
        model.spend(1 + powers.len())?;
        if total(powers) > self.target_degree {
            return Ok(WidePolynomial::new());
        }
        check_storage(retained + wide_cells::<N>(1))?;
        let mut coefficient = [(0, Wide::from_i128(1))].into();
        for (&power, image) in powers.iter().zip(&self.images) {
            for _ in 0..power {
                coefficient = multiply(model, &self.target, &coefficient, image, retained)?;
                if coefficient.is_empty() {
                    return Ok(coefficient);
                }
            }
        }
        Ok(coefficient)
    }

    pub(super) fn substitute_retained(
        &self,
        model: &mut Model,
        input: &Polynomial,
        external: usize,
    ) -> Result<Polynomial> {
        let mut bound = 1;
        for &(i, _) in &input.terms {
            let powers = self
                .source
                .monomials()
                .get(i)
                .ok_or_else(|| error("polynomial index is outside its declared source"))?;
            bound = bound.max(self.word_bound(powers));
        }
        let bits = bound + 128 + MAX_MONOMIALS.ilog2() as usize;
        let live = self.cells + external + input.cells();
        wide!(bits, substitute, model, self, input, live)
    }

    pub(crate) fn substitute(&self, model: &mut Model, input: &Polynomial) -> Result<Polynomial> {
        self.substitute_retained(model, input, 0)
    }

    pub(crate) fn compose(&self, model: &mut Model, then: &Self) -> Result<Self> {
        let grade = self.grade.compose(&then.grade)?;
        if !Rc::ptr_eq(&self.target, &then.source) {
            return Err(error("composition requires the same declared middle base"));
        }
        let mut images = Vec::with_capacity(self.images.len());
        let mut live = self.cells;
        for image in &self.images {
            let output = then.substitute_retained(model, image, live)?;
            live += output.cells();
            check_storage(then.cells + live)?;
            images.push(output.persist(model)?);
        }
        Self::new(
            model,
            grade,
            self.source.clone(),
            then.target.clone(),
            images,
        )
    }

    fn smith(&self, model: &mut Model, rows: Track, columns: Track) -> Result<Smith> {
        check_storage(
            self.cells + 12 * (self.source.monomials().len() + self.target.monomials().len()),
        )?;
        let mut matrix = Matrix::new(
            model,
            self.target.monomials().len(),
            self.source.monomials().len(),
        )?;
        for (j, powers) in self.source.monomials().iter().enumerate() {
            let bits = self.word_bound(powers);
            let live = self.cells + matrix.cells();
            let column = wide!(bits, sparse_word, model, self, powers, live)?;
            for &(i, coefficient) in &column.terms {
                check_storage(self.cells + matrix.cells() + column.cells() + 12)?;
                matrix.write(model, i, j, coefficient)?;
            }
        }
        reduce_with_retained(model, matrix, rows, columns, self.cells)
    }

    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        let smith = self.smith(model, Track::None, Track::None)?;
        let rank = smith.factors.len();
        let kernel = self.source.monomials().len() - rank;
        let free = self.target.monomials().len() - rank;
        let first_torsion = smith.factors.partition_point(|&factor| factor == 1);
        let torsion = &smith.factors[first_torsion..];
        if 160 + 44 * torsion.len() > MAX_SHOWN_BYTES {
            return Err(error("Smith report exceeds the output limit"));
        }
        Ok(format!(
            "rank {rank}, kernel rank {kernel}, cokernel free rank {free}, torsion {torsion:?}"
        ))
    }

    pub(crate) fn inverse(&self, model: &mut Model) -> Result<Self> {
        let rank = self.source.monomials().len();
        if rank != self.target.monomials().len() {
            return Err(error("inverse requires equal monomial ranks"));
        }
        let smith = self.smith(model, Track::Coordinate, Track::Basis)?;
        if smith.factors.len() != rank || smith.factors.iter().any(|&factor| factor != 1) {
            return Err(error("inverse requires a unimodular integral substitution"));
        }
        let mut images = Vec::with_capacity(self.target.characters().len());
        let mut retained = self.cells + smith.rows.cells() + smith.columns.cells() + 2 * rank;
        for axis in 0..self.target.characters().len() {
            let variable = Polynomial::variable(&self.target, axis)?;
            let mut result = WidePolynomial::<10>::new();
            if let Some(&(j, _)) = variable.terms.first() {
                for row in 0..rank {
                    model.spend(1)?;
                    if let Some(&a) = smith.rows.coordinate(row).get(&j) {
                        for (&i, &b) in smith.columns.basis(row) {
                            model.spend(32)?;
                            accumulate(model, &mut result, i, Wide::product(a, b), retained)?;
                        }
                    }
                }
            }
            let image = narrow(model, result, retained)?;
            retained += image.cells();
            check_storage(retained)?;
            images.push(image.persist(model)?);
        }
        drop(smith);
        let inverse = Self::new(
            model,
            self.grade.inverse(),
            self.target.clone(),
            self.source.clone(),
            images,
        )?;
        for (first, then) in [(self, &inverse), (&inverse, self)] {
            let product = first.compose(model, then)?;
            for (axis, actual) in product.images.iter().enumerate() {
                let expected = Polynomial::variable(first.source(), axis)?;
                if !actual.compare(model, &expected)?.is_eq() {
                    return Err(error("failed to verify both inverse composites"));
                }
            }
        }
        Ok(inverse)
    }

    pub(crate) fn change_jet(&self, model: &mut Model, jet: &Jet) -> Result<Jet> {
        let result = self.change_jet_retained(model, jet, 0)?;
        model.allocate(
            result
                .coefficients()
                .values()
                .map(|matrix| matrix.cells())
                .sum(),
        )?;
        Ok(result)
    }

    pub(super) fn change_jet_retained(
        &self,
        model: &mut Model,
        jet: &Jet,
        retained: usize,
    ) -> Result<Jet> {
        if jet.grade().base != self.grade.source || !Rc::ptr_eq(jet.shape(), &self.source) {
            return Err(error(
                "change requires a jet on the map's declared source base",
            ));
        }
        self.target.check_object(jet.object())?;
        let bits = jet
            .coefficients()
            .keys()
            .map(|&i| self.word_bound(&self.source.monomials()[i]))
            .max()
            .unwrap_or(1)
            + 128
            + MAX_MONOMIALS.ilog2() as usize;
        wide!(bits, change_jet, model, self, jet, retained)
    }
}

fn verify_relation<const N: usize>(
    model: &mut Model,
    map: &BaseMap,
    powers: &[usize],
    live: usize,
) -> Result<()> {
    let relation = map.word::<N>(model, powers, live)?;
    if let Some((&index, &coefficient)) = relation.first_key_value() {
        return Err(error(&format!(
            "relation {powers:?} maps to nonzero coefficient {} at {:?}",
            decimal(model, coefficient)?,
            map.target.monomials()[index]
        )));
    }
    Ok(())
}

fn sparse_word<const N: usize>(
    model: &mut Model,
    map: &BaseMap,
    powers: &[usize],
    live: usize,
) -> Result<Polynomial> {
    let word = map.word::<N>(model, powers, live)?;
    narrow(model, word, live)
}

fn substitute<const N: usize>(
    model: &mut Model,
    map: &BaseMap,
    input: &Polynomial,
    live: usize,
) -> Result<Polynomial> {
    let mut output = WidePolynomial::new();
    for &(i, coefficient) in &input.terms {
        let image = map.word::<N>(
            model,
            &map.source.monomials()[i],
            live + wide_cells::<N>(output.len()),
        )?;
        let retained = live + wide_cells::<N>(image.len());
        for (j, value) in image {
            model.spend(6 * N)?;
            accumulate(
                model,
                &mut output,
                j,
                value.multiply(coefficient)?,
                retained,
            )?;
        }
    }
    narrow(model, output, live)
}

fn change_jet<const N: usize>(
    model: &mut Model,
    map: &BaseMap,
    jet: &Jet,
    external: usize,
) -> Result<Jet> {
    let live = map.cells + jet.cells + external;
    check_storage(live)?;
    let mut retained = live;
    let mut sums = BTreeMap::<(usize, usize), Sum<N>>::new();
    for (&input, matrix) in jet.coefficients() {
        let powers = &map.source.monomials()[input];
        let character = map.source.character_at(powers)?;
        let polynomial = map.word::<N>(model, powers, retained)?;
        let word = wide_cells::<N>(polynomial.len());
        for (target, weight) in polynomial {
            let powers = &map.target.monomials()[target];
            if target == 0 || map.target.character_at(powers)? != character {
                return Err(error(
                    "substitution produced a coefficient of the wrong character or order",
                ));
            }
            for (slot, support) in &matrix.slots {
                let sum = match sums.entry((target, *slot)) {
                    std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                    std::collections::btree_map::Entry::Vacant(entry) => {
                        retained += 14;
                        check_storage(retained + word)?;
                        entry.insert(Sum::new(0)?)
                    }
                };
                retained -= sum.cells;
                sum.retained = retained + word;
                for (exponents, coefficient) in support.iter() {
                    model.spend(6 * N)?;
                    sum.insert(model, exponents.clone(), weight.multiply(*coefficient)?)?;
                }
                retained += sum.cells;
            }
        }
    }
    let mut output = Vec::new();
    let mut active = 0;
    let mut matrix = Cochain::default();
    for ((target, slot), sum) in sums {
        retained -= 14 + sum.cells;
        if active != target {
            if !matrix.slots.is_empty() {
                output.push((map.target.monomials()[active].clone(), Rc::new(matrix)));
                matrix = Cochain::default();
            }
            active = target;
        }
        let support = sum.finish(model)?;
        if !support.is_empty() {
            retained += 2 + eab::cells(&support);
            check_storage(retained)?;
            matrix.slots.push((slot, support));
        }
    }
    if !matrix.slots.is_empty() {
        output.push((map.target.monomials()[active].clone(), Rc::new(matrix)));
    }
    let grade = super::Grade {
        object: jet.grade().object.clone(),
        base: map.grade.target.clone(),
    };
    Jet::new_retained(
        model,
        jet.object().clone(),
        map.target.clone(),
        grade,
        output,
        live,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::twisted_complex::Twist;
    use crate::q_koszul::Indices;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn shape(model: &mut Model, characters: &[usize], maxima: &[&[usize]]) -> Rc<Shape> {
        Rc::new(ok(Shape::new(
            model,
            characters.to_vec(),
            maxima
                .iter()
                .map(|&powers| Exponent::from(powers))
                .collect(),
        )))
    }

    fn term(shape: &Shape, powers: &[usize], coefficient: i128) -> Polynomial {
        ok(Polynomial::literal(shape, powers, coefficient))
    }

    fn map(
        model: &mut Model,
        source: &Rc<Shape>,
        target: &Rc<Shape>,
        [a, b]: [&str; 2],
        terms: Vec<Polynomial>,
    ) -> Result<BaseMap> {
        BaseMap::new(
            model,
            Grade {
                source: a.into(),
                target: b.into(),
            },
            source.clone(),
            target.clone(),
            terms.into_iter().map(Rc::new).collect(),
        )
    }

    fn object(model: &mut Model, indices: Indices, shifts: &[usize]) -> Rc<Twist> {
        Rc::new(ok(Twist::new(
            model,
            indices,
            shifts.iter().map(|&shift| (shift, 0)).collect(),
            Vec::new(),
        )))
    }

    fn jet(
        model: &mut Model,
        base: &Rc<Shape>,
        object: &Rc<Twist>,
        coefficients: &[(&[usize], Rc<Cochain>)],
    ) -> Jet {
        ok(Jet::new(
            model,
            object.clone(),
            base.clone(),
            super::super::Grade {
                object: "K".into(),
                base: "D".into(),
            },
            coefficients
                .iter()
                .map(|(exp, value)| (Exponent::from(*exp), value.clone()))
                .collect(),
        ))
    }

    fn chain(slot: usize, exponents: &[usize], coefficient: i128) -> Rc<Cochain> {
        Rc::new(Cochain::in_slot(
            slot,
            [(exponents.into(), coefficient)].into(),
        ))
    }

    #[test]
    fn relations_are_checked_on_actual_images_and_smith_uses_the_full_monomial_basis() {
        let mut model = Model::new();
        let square = shape(&mut model, &[0, 0], &[&[1, 1]]);
        let x = term(&square, &[1, 0], 1);
        let y = term(&square, &[0, 1], 1);
        let mixed = ok(x.add(&mut model, &y));
        let defect = map(&mut model, &square, &square, ["D", "D"], vec![mixed, y]);
        assert!(defect
            .err()
            .unwrap()
            .message
            .contains("relation [2, 0] maps to nonzero coefficient 2 at [1, 1]"));

        let double = ok(map(
            &mut model,
            &square,
            &square,
            ["D", "D"],
            vec![term(&square, &[1, 0], 2), term(&square, &[0, 1], 1)],
        ));
        assert_eq!(
            ok(double.report(&mut model)),
            "rank 4, kernel rank 0, cokernel free rank 0, torsion [2, 2]"
        );
        assert!(double.inverse(&mut model).is_err());

        let line = shape(&mut model, &[0], &[&[1]]);
        let include = ok(map(
            &mut model,
            &line,
            &square,
            ["I", "D"],
            vec![term(&square, &[1, 0], 1)],
        ));
        assert_eq!(
            ok(include.report(&mut model)),
            "rank 2, kernel rank 0, cokernel free rank 2, torsion []"
        );
        let project = ok(map(
            &mut model,
            &square,
            &line,
            ["D", "I"],
            vec![term(&line, &[1], 1), Polynomial::default()],
        ));
        assert_eq!(
            ok(project.report(&mut model)),
            "rank 2, kernel rank 2, cokernel free rank 0, torsion []"
        );
        assert!(include.compose(&mut model, &include).is_err());
    }

    #[test]
    fn cubic_composition_is_noncommutative_and_moves_the_actual_jet() {
        let mut model = Model::new();
        let base = shape(&mut model, &[0, 0], &[&[3, 0], &[2, 1], &[1, 2], &[0, 3]]);
        let x_y2 = ok(term(&base, &[1, 0], 1).add(&mut model, &term(&base, &[0, 2], 1)));
        let y_x2 = ok(term(&base, &[0, 1], 1).add(&mut model, &term(&base, &[2, 0], 1)));
        let f = ok(map(
            &mut model,
            &base,
            &base,
            ["D", "D"],
            vec![x_y2, term(&base, &[0, 1], 1)],
        ));
        let g = ok(map(
            &mut model,
            &base,
            &base,
            ["D", "D"],
            vec![term(&base, &[1, 0], 1), y_x2],
        ));
        let fg = ok(f.compose(&mut model, &g));
        let gf = ok(g.compose(&mut model, &f));
        assert!(!ok(fg.compare(&mut model, &gf)).is_eq());
        let image = ok(fg.image(0));
        let at = base.index(&[2, 1]).unwrap();
        assert!(image.terms().contains(&(at, 2)));
        assert!(!ok(gf.image(0)).terms().iter().any(|&(i, _)| i == at));
        let inverse = ok(fg.inverse(&mut model));
        let identity = ok(BaseMap::identity(&mut model, "D".into(), base.clone()));
        let product = ok(inverse.compose(&mut model, &fg));
        assert!(ok(product.compare(&mut model, &identity)).is_eq());
        let z = object(&mut model, [].into(), &[1, 0]);
        let old = jet(&mut model, &base, &z, &[(&[1, 0], chain(1, &[], 1))]);
        let new = ok(fg.change_jet(&mut model, &old));
        assert_eq!(
            ok(new.coefficient(&[2, 1])).unwrap().as_ref(),
            chain(1, &[], 2).as_ref()
        );
        let other = ok(gf.change_jet(&mut model, &old));
        assert!(ok(other.coefficient(&[2, 1])).is_none());
        let recovered = ok(inverse.change_jet(&mut model, &new));
        assert!(ok(recovered.compare(&mut model, &old)).is_eq());
    }

    #[test]
    fn signed_character_exact_cochains_and_augmentation_are_preserved() {
        let mut model = Model::new();
        let odd = shape(&mut model, &[1], &[&[1]]);
        let even = shape(&mut model, &[0], &[&[1]]);
        let scale = ok(map(
            &mut model,
            &odd,
            &odd,
            ["D", "E"],
            vec![term(&odd, &[1], -2)],
        ));
        assert!(map(
            &mut model,
            &odd,
            &even,
            ["D", "E"],
            vec![term(&even, &[1], 1)]
        )
        .is_err());
        assert!(map(
            &mut model,
            &even,
            &even,
            ["D", "E"],
            vec![term(&even, &[0], 1)]
        )
        .is_err());
        let z = object(&mut model, [4].into(), &[0]);
        let before = jet(&mut model, &odd, &z, &[(&[1], chain(0, &[1], 2))]);
        let after = ok(scale.change_jet(&mut model, &before));
        let value = ok(after.coefficient(&[1])).unwrap();
        assert_eq!(value.as_ref(), chain(0, &[1], -4).as_ref());
        let grade = ok(after.grade().hom_grade(&odd, &[1], 0));
        let hom = ok(super::super::Hom::new(&z, &z, &grade));
        assert_eq!(
            ok(hom.differential(&mut model, &chain(0, &[0], -2))),
            **value
        );
        let wrong = shape(&mut model, &[1], &[&[1]]);
        let different_base = jet(&mut model, &wrong, &z, &[]);
        assert!(scale.change_jet(&mut model, &different_base).is_err());
    }

    #[test]
    fn killed_parameters_and_empty_parameter_lists_have_canonical_zero_behavior() {
        let mut model = Model::new();
        let dead = shape(&mut model, &[0], &[&[0]]);
        let scalar = shape(&mut model, &[], &[&[]]);
        let line = shape(&mut model, &[0], &[&[1]]);
        assert!(ok(Polynomial::variable(&dead, 0)).terms().is_empty());
        let bad = map(
            &mut model,
            &dead,
            &line,
            ["D", "E"],
            vec![term(&line, &[1], 1)],
        );
        assert!(bad
            .err()
            .unwrap()
            .message
            .contains("relation [1] maps to nonzero coefficient 1 at [1]"));
        let from_scalar = ok(map(&mut model, &scalar, &dead, ["A", "B"], vec![]));
        let inverse = ok(from_scalar.inverse(&mut model));
        assert!(ok(inverse.image(0)).terms().is_empty());
        let product = ok(from_scalar.compose(&mut model, &inverse));
        let identity = ok(BaseMap::identity(&mut model, "A".into(), scalar.clone()));
        assert!(ok(product.compare(&mut model, &identity)).is_eq());
        assert_eq!(
            ok(from_scalar.substitute(&mut model, &term(&scalar, &[], -7))),
            term(&dead, &[0], -7)
        );
    }

    #[test]
    fn complete_substitution_and_jet_sums_cancel_before_narrowing() {
        let mut model = Model::new();
        let source = shape(&mut model, &[0, 0], &[&[2, 0], &[1, 1], &[0, 2]]);
        let target = shape(&mut model, &[0], &[&[2]]);
        let map = ok(map(
            &mut model,
            &source,
            &target,
            ["D", "E"],
            vec![
                term(&target, &[1], i128::MAX),
                term(&target, &[1], i128::MAX),
            ],
        ));
        let expression = ok(term(&source, &[2, 0], 1).add(&mut model, &term(&source, &[0, 2], -1)));
        assert_eq!(
            ok(map.substitute(&mut model, &expression)),
            Polynomial::default()
        );
        let z = object(&mut model, [].into(), &[1, 0]);
        let old = jet(
            &mut model,
            &source,
            &z,
            &[(&[2, 0], chain(1, &[], 1)), (&[0, 2], chain(1, &[], -1))],
        );
        assert!(ok(map.change_jet(&mut model, &old))
            .coefficients()
            .is_empty());
    }
}
