//! External monomial deformations and maps of their regular realizations.

use std::rc::Rc;

use super::super::super::{self as ordinary, Cochain, Hom, Twist};
use super::base::{BaseMap, Polynomial};
use super::{check_storage, Exponent, Grade, Jet, Shape, MAX_MONOMIALS};
use crate::elementary_cochains::{self as eab, twisted_complex::external::Product, Support};
use crate::error::{Error, Result};
use crate::model::Model;

const NAME: &str = "external monomial deformation";

#[derive(Clone, Copy)]
pub(crate) struct NamedProduct<'a> {
    pub(crate) name: &'a str,
    pub(crate) factors: [&'a str; 2],
    pub(crate) product: &'a Product,
}

/// Keeps the actual regular construction alongside its nominal complex.
/// A matching rank or an abstractly isomorphic complex cannot replace it.
pub(crate) struct Regular {
    name: Rc<str>,
    jet: Rc<Jet>,
    complex: Rc<Twist>,
}

impl Regular {
    pub(crate) fn build(model: &mut Model, name: Rc<str>, jet: Rc<Jet>) -> Result<Self> {
        let complex = Rc::new(jet.materialize(model)?);
        let result = Self { name, jet, complex };
        result.check_dimensions()?;
        Ok(result)
    }

    pub(crate) fn complex(&self) -> &Rc<Twist> {
        &self.complex
    }

    pub(crate) fn jet(&self) -> &Rc<Jet> {
        &self.jet
    }

    fn check_dimensions(&self) -> Result<()> {
        let layers = self.jet.shape().monomials().len();
        let rank = self.jet.object().summands().len();
        if self.jet.object().indices() != self.complex.indices()
            || self.complex.summands().len() != layers * rank
        {
            return Err(invalid("regular realization dimensions"));
        }
        Ok(())
    }

    fn slot(&self, monomial: usize, slot: usize) -> Result<usize> {
        let layers = self.jet.shape().monomials().len();
        let rank = self.jet.object().summands().len();
        if monomial >= layers || slot >= rank {
            return Err(invalid("regular realization slot"));
        }
        // Regular blocks are in decreasing graded-lexicographic order.
        Ok((layers - 1 - monomial) * rank + slot)
    }
}

fn concatenated(left: &[usize], right: &[usize]) -> Exponent {
    left.iter().chain(right).copied().collect()
}

fn cartesian_shape(
    model: &mut Model,
    product: &Product,
    left: &Shape,
    right: &Shape,
    target: &Shape,
) -> Result<()> {
    let axes = product.axes();
    let widths = [left.characters().len(), right.characters().len()];
    let count = left.monomials().len() * right.monomials().len();
    if count > MAX_MONOMIALS {
        return Err(Error::plain(format!(
            "{NAME} Cartesian base has {count} monomials, above the limit {MAX_MONOMIALS}"
        )));
    }
    if target.characters().len() != widths.into_iter().sum::<usize>() {
        return Err(Error::plain(format!(
            "{NAME} base must concatenate the ordered formal parameter lists"
        )));
    }
    let mut expected = Vec::with_capacity(target.characters().len());
    for &mask in left.characters() {
        expected.push(axes.inflate(mask, 0)?);
    }
    for &mask in right.characters() {
        expected.push(axes.inflate(0, mask)?);
    }
    if target.characters() != expected {
        return Err(Error::plain(format!(
            "{NAME} base must have the inflated parameter characters {expected:?}"
        )));
    }
    if target.monomials().len() != count {
        return Err(Error::plain(format!(
            "{NAME} requires the Cartesian monomial shape, with {count} monomials"
        )));
    }
    let step = (1 + expected.len()) * (1 + count.ilog2() as usize);
    for a in left.monomials() {
        for b in right.monomials() {
            model.spend(step)?;
            let monomial = concatenated(a, b);
            if target.index(&monomial).is_none() {
                return Err(Error::plain(format!(
                    "{NAME} Cartesian base lacks monomial {monomial:?}"
                )));
            }
        }
    }
    Ok(())
}

pub(crate) fn jet(
    model: &mut Model,
    named: NamedProduct<'_>,
    factors: [&Jet; 2],
    shape: Rc<Shape>,
    base: Rc<str>,
) -> Result<Jet> {
    jet_retained(model, named, factors, shape, base, 0)
}

fn jet_retained(
    model: &mut Model,
    named: NamedProduct<'_>,
    factors: [&Jet; 2],
    shape: Rc<Shape>,
    base: Rc<str>,
    external: usize,
) -> Result<Jet> {
    for ((jet, object), name) in factors
        .into_iter()
        .zip(named.product.factors())
        .zip(named.factors)
    {
        if jet.grade().object.as_ref() != name || !Rc::ptr_eq(jet.object(), object) {
            return Err(Error::plain(format!(
                "{NAME} expected the declared factor '{name}'"
            )));
        }
    }
    let [left, right] = factors;
    let [left_shape, right_shape] = [left.shape(), right.shape()];
    cartesian_shape(model, named.product, left_shape, right_shape, &shape)?;
    let grade = Grade {
        object: named.name.into(),
        base,
    };
    let live = external + left.cells + right.cells + named.product.cells();
    let mut retained = live + shape.cells() + named.product.target().cells();
    check_storage(retained)?;
    let empty = [
        vec![0; left_shape.characters().len()],
        vec![0; right_shape.characters().len()],
    ];
    let mut terms = Vec::new();
    for (side, jet) in factors.into_iter().enumerate() {
        for (&index, coefficient) in jet.coefficients() {
            let powers = &jet.shape().monomials()[index];
            let exponent = if side == 0 {
                concatenated(powers, &empty[1])
            } else {
                concatenated(&empty[0], powers)
            };
            let from = jet.grade().hom_grade(jet.shape(), powers, 1)?;
            let to = grade.hom_grade(&shape, &exponent, 1)?;
            let image = induce_coefficient(
                model,
                named.product,
                side,
                &from,
                &to,
                coefficient,
                retained,
            )?;
            if !image.slots.is_empty() {
                retained += 6 + exponent.len() + image.cells();
                check_storage(retained)?;
                terms.push((exponent, Rc::new(image)));
            }
        }
    }
    // Mixed exponents have zero entry. Jet::new checks all the actual
    // Maurer–Cartan coefficients, including the mixed anticommutators.
    Jet::new_retained(
        model,
        named.product.target().clone(),
        shape,
        grade,
        terms,
        live,
    )
}

pub(crate) fn persist(model: &mut Model, jet: Jet) -> Result<Rc<Jet>> {
    model.allocate(
        jet.coefficients()
            .values()
            .map(|matrix| matrix.cells())
            .sum::<usize>()
            + 4
            + 6 * jet.coefficients().len(),
    )?;
    Ok(Rc::new(jet))
}

fn induce_coefficient(
    model: &mut Model,
    product: &Product,
    side: usize,
    from: &ordinary::Grade,
    to: &ordinary::Grade,
    value: &Cochain,
    mut retained: usize,
) -> Result<Cochain> {
    let factors = product.factors();
    let old = Hom::new(factors[side], factors[side], from)?;
    let new = Hom::new(product.target(), product.target(), to)?;
    let other = factors[1 - side];
    retained += 8 * value.slots.len();
    check_storage(retained)?;
    let mut slots = Vec::new();
    for entry in old.active(model, value)? {
        for (j, &(shift, _)) in other.summands().iter().enumerate() {
            // Formal exponents have cochain degree zero, so the differential's
            // external signs still use only the intrinsic entry and shift.
            let (row, column, twist, negative) = if side == 0 {
                (
                    product.slot(entry.row, j)?,
                    product.slot(entry.column, j)?,
                    product.axes().inflate(entry.grade.twist, 0)?,
                    (entry.grade.degree & shift & 1) != 0,
                )
            } else {
                (
                    product.slot(j, entry.row)?,
                    product.slot(j, entry.column)?,
                    product.axes().inflate(0, entry.grade.twist)?,
                    shift & 1 != 0,
                )
            };
            let target = new.required_entry(row, column)?;
            if target.twist != twist || target.degree != entry.grade.degree {
                return Err(invalid("induced coefficient entry grade"));
            }
            let image = product
                .axes()
                .embed(model, side, entry.terms, negative, retained)?;
            retained += 2 + eab::cells(&image);
            check_storage(retained)?;
            slots.push((new.slot(row, column)?, image));
        }
    }
    sorted_matrix(model, slots)
}

fn sorted_matrix(model: &mut Model, mut slots: Vec<(usize, Support)>) -> Result<Cochain> {
    model.spend(1 + slots.len() * (1 + slots.len().max(1).ilog2() as usize))?;
    slots.sort_unstable_by_key(|&(index, _)| index);
    if slots.windows(2).any(|pair| pair[0].0 == pair[1].0) {
        return Err(invalid("distinct matrix entries"));
    }
    Ok(Cochain { slots })
}

fn require_jet(model: &mut Model, actual: &Jet, expected: &Jet, message: &str) -> Result<()> {
    if actual.grade() != expected.grade()
        || !Rc::ptr_eq(actual.object(), expected.object())
        || !Rc::ptr_eq(actual.shape(), expected.shape())
        || !actual.compare(model, expected)?.is_eq()
    {
        return Err(Error::plain(format!("{NAME} {message}")));
    }
    Ok(())
}

fn address(source: &str, target: &str) -> ordinary::Grade {
    ordinary::Grade {
        source: source.into(),
        target: target.into(),
        degree: 0,
        twist: 0,
    }
}

fn scalar_slot(hom: Hom<'_>, row: usize, column: usize) -> Result<usize> {
    let grade = hom.required_entry(row, column)?;
    if grade.degree != 0 || grade.twist != 0 {
        return Err(invalid("identity scalar entry grade"));
    }
    hom.slot(row, column)
}

pub(crate) fn realization_isomorphism(
    model: &mut Model,
    source: &Regular,
    bases: NamedProduct<'_>,
    target: NamedProduct<'_>,
    factors: [&Regular; 2],
) -> Result<[Cochain; 2]> {
    let [left, right] = factors;
    for ((regular, complex), name) in factors
        .into_iter()
        .zip(target.product.factors())
        .zip(target.factors)
    {
        regular.check_dimensions()?;
        if regular.name.as_ref() != name || !Rc::ptr_eq(regular.complex(), complex) {
            return Err(invalid("named regular product factors"));
        }
    }
    source.check_dimensions()?;
    let live = source.complex.cells()
        + target.product.target().cells()
        + source.jet.cells
        + left.complex.cells()
        + right.complex.cells()
        + target.product.cells();
    let expected = jet_retained(
        model,
        bases,
        [left.jet(), right.jet()],
        source.jet.shape().clone(),
        source.jet.grade().base.clone(),
        live,
    )?;
    require_jet(
        model,
        source.jet(),
        &expected,
        "requires the regular realization of the actual external jet of the two factors",
    )?;
    drop(expected);

    let target_complex = target.product.target();
    let rank = source.complex.summands().len();
    if target_complex.summands().len() != rank {
        return Err(invalid("external regular realization ranks"));
    }
    let forward_grade = address(&source.name, target.name);
    let reverse_grade = address(target.name, &source.name);
    let forward = Hom::new(&source.complex, target_complex, &forward_grade)?;
    let reverse = Hom::new(target_complex, &source.complex, &reverse_grade)?;
    let retained = live + 6 * rank;
    check_storage(retained)?;
    let unit: Support = [(vec![0; source.complex.indices().len()].into(), 1)].into();
    let mut seen = vec![false; rank];
    let mut to_product = Vec::with_capacity(rank);
    let mut from_product = Vec::with_capacity(rank);
    for (i, a) in left.jet.shape().monomials().iter().enumerate() {
        for (j, b) in right.jet.shape().monomials().iter().enumerate() {
            model.spend(1 + a.len() + b.len())?;
            let index = source
                .jet
                .shape()
                .index(&concatenated(a, b))
                .ok_or_else(|| invalid("Cartesian regular block coordinate"))?;
            for l in 0..left.jet.object().summands().len() {
                for r in 0..right.jet.object().summands().len() {
                    model.spend(1)?;
                    let x = source.slot(index, bases.product.slot(l, r)?)?;
                    let y = target.product.slot(left.slot(i, l)?, right.slot(j, r)?)?;
                    if std::mem::replace(&mut seen[y], true) {
                        return Err(invalid("bijective regular slot permutation"));
                    }
                    to_product.push((scalar_slot(forward, y, x)?, unit.clone()));
                    from_product.push((scalar_slot(reverse, x, y)?, unit.clone()));
                }
            }
        }
    }
    if seen.contains(&false) || to_product.len() != rank {
        return Err(invalid("complete regular slot permutation"));
    }
    let to_product = sorted_matrix(model, to_product)?;
    let from_product = sorted_matrix(model, from_product)?;
    let live = retained + to_product.cells() + from_product.cells();
    let f = (forward, &to_product);
    let g = (reverse, &from_product);
    if forward.differential_retained(model, &to_product, live)? != Cochain::default()
        || reverse.differential_retained(model, &from_product, live)? != Cochain::default()
        || ordinary::compose_retained(model, f, g, live)?
            != ordinary::identity(model, &source.complex)?
        || ordinary::compose_retained(model, g, f, live)?
            != ordinary::identity(model, target_complex)?
    {
        return Err(invalid("closed inverse regular realization maps"));
    }
    Ok([to_product, from_product])
}

pub(crate) fn base_change_map(
    model: &mut Model,
    map: &BaseMap,
    source: &Regular,
    target: &Regular,
) -> Result<Cochain> {
    source.check_dimensions()?;
    target.check_dimensions()?;
    if source.jet.grade().base != map.grade().source
        || target.jet.grade().base != map.grade().target
        || !Rc::ptr_eq(source.jet.shape(), map.source())
        || !Rc::ptr_eq(target.jet.shape(), map.target())
    {
        return Err(Error::plain(format!(
            "{NAME} base map requires the declared source and target regular shapes"
        )));
    }
    let complexes = source.complex.cells() + target.complex.cells();
    let expected = map.change_jet_retained(model, source.jet(), complexes + target.jet.cells)?;
    require_jet(
        model,
        target.jet(),
        &expected,
        "base map requires the regular realization of the actual base-changed jet",
    )?;
    drop(expected);
    let grade = address(&source.name, &target.name);
    let hom = Hom::new(&source.complex, &target.complex, &grade)?;
    let rank = source.jet.object().summands().len();
    let layers = source.jet.shape().monomials();
    let width = source.complex.indices().len();
    let mut retained = complexes + source.jet.cells + target.jet.cells;
    check_storage(retained)?;
    let powers: Exponent = vec![0; width].into();
    let mut slots = Vec::new();
    for (i, monomial) in layers.iter().enumerate().filter(|_| rank != 0) {
        let polynomial = Polynomial::literal(source.jet.shape(), monomial, 1)?;
        let image = map.substitute_retained(model, &polynomial, retained)?;
        check_storage(retained + image.cells())?;
        for &(j, coefficient) in image.terms() {
            let entry: Support = [(powers.clone(), coefficient)].into();
            for slot in 0..rank {
                model.spend(1)?;
                let row = target.slot(j, slot)?;
                let column = source.slot(i, slot)?;
                retained += 2 + eab::cells(&entry);
                check_storage(retained + image.cells())?;
                slots.push((scalar_slot(hom, row, column)?, entry.clone()));
            }
        }
    }
    let value = sorted_matrix(model, slots)?;
    if hom.differential_retained(model, &value, retained)? != Cochain::default() {
        return Err(invalid("closed regular base change map"));
    }
    Ok(value)
}

fn invalid(detail: &str) -> Error {
    Error::plain(format!("{NAME} failed to verify {detail}"))
}
