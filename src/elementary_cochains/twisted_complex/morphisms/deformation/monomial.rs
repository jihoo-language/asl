//! Monomial thickenings and signed multivariate Maurer–Cartan coefficients.

pub(crate) mod base;
pub(crate) mod external;

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use super::super::{
    accumulate_composition, check_storage, Accumulators, Cochain, Group, Hom, Twist,
};
use super::{check_report, detector, require_zero, Deformation, Toeplitz, MAX_ORDER};
use crate::elementary_cochains::{self as eab, cohomology::class_cells, Sum};
use crate::error::{Error, Result};
use crate::integer_smith::tracked::Class;
use crate::model::Model;
use crate::rv_qp_quad::Wide;

pub(crate) use crate::rv_poly::Monomial as Exponent;
pub(crate) const MAX_PARAMETERS: usize = 12;
pub(crate) const MAX_MAXIMA: usize = 128;
pub(crate) const MAX_MONOMIALS: usize = 512;

#[derive(Debug)]
pub(crate) struct Shape {
    characters: Vec<usize>,
    monomials: Vec<Exponent>,
    indices: BTreeMap<Exponent, usize>,
    cells: usize,
}

impl Shape {
    pub(crate) fn new(
        model: &mut Model,
        characters: Vec<usize>,
        maxima: Vec<Exponent>,
    ) -> Result<Self> {
        let width = characters.len();
        if width > MAX_PARAMETERS {
            return Err(Error::plain(format!(
                "a monomial base allows at most {MAX_PARAMETERS} parameters"
            )));
        }
        if maxima.is_empty() || maxima.len() > MAX_MAXIMA {
            return Err(Error::plain(format!(
                "a monomial base requires 1..={MAX_MAXIMA} maximal exponent vectors"
            )));
        }
        let mut monomials = BTreeSet::new();
        for (i, maximum) in maxima.iter().enumerate() {
            if maximum.len() != width {
                return Err(width_error(width, maximum.len()));
            }
            let mut count = 1;
            for &power in maximum.iter() {
                let extent = power.checked_add(1).ok_or_else(shape_limit)?;
                count = usize::checked_mul(count, extent)
                    .filter(|&size| size <= MAX_MONOMIALS)
                    .ok_or_else(shape_limit)?;
            }
            model.spend((1 + width) * (1 + i))?;
            for prior in &maxima[..i] {
                if divides(maximum, prior) || divides(prior, maximum) {
                    return Err(Error::plain(
                        "maximal exponent vectors must be a distinct antichain",
                    ));
                }
            }
            let mut powers = vec![0; width];
            loop {
                model.spend((1 + width) * (1 + monomials.len().max(1).ilog2() as usize))?;
                monomials.insert(Exponent::from(powers.as_slice()));
                if monomials.len() > MAX_MONOMIALS {
                    return Err(shape_limit());
                }
                let Some(axis) = (0..width).rev().find(|&axis| powers[axis] < maximum[axis]) else {
                    break;
                };
                powers[axis] += 1;
                powers[axis + 1..].fill(0);
            }
        }
        let mut monomials: Vec<_> = monomials.into_iter().collect();
        let cells = 2 + width + (9 + width) * monomials.len();
        check_storage(cells)?;
        model.spend(cells * (1 + monomials.len().max(1).ilog2() as usize))?;
        monomials.sort_unstable_by(|a, b| total(a).cmp(&total(b)).then_with(|| a.cmp(b)));
        let indices = monomials
            .iter()
            .cloned()
            .enumerate()
            .map(|(i, powers)| (powers, i))
            .collect();
        Ok(Self {
            characters,
            monomials,
            indices,
            cells,
        })
    }

    pub(crate) fn characters(&self) -> &[usize] {
        &self.characters
    }

    pub(crate) fn monomials(&self) -> &[Exponent] {
        &self.monomials
    }

    pub(crate) fn cells(&self) -> usize {
        self.cells
    }

    pub(crate) fn index(&self, powers: &[usize]) -> Option<usize> {
        self.indices.get(powers).copied()
    }

    fn check_width(&self, powers: &[usize]) -> Result<()> {
        if powers.len() != self.characters.len() {
            return Err(width_error(self.characters.len(), powers.len()));
        }
        Ok(())
    }

    pub(crate) fn character_at(&self, powers: &[usize]) -> Result<usize> {
        self.check_width(powers)?;
        Ok(powers
            .iter()
            .zip(&self.characters)
            .fold(
                0,
                |sum, (&power, &character)| {
                    if power & 1 == 0 {
                        sum
                    } else {
                        sum ^ character
                    }
                },
            ))
    }

    fn require_index(&self, powers: &[usize]) -> Result<usize> {
        self.check_width(powers)?;
        self.index(powers).ok_or_else(|| {
            Error::plain(format!("monomial {powers:?} does not survive in this base"))
        })
    }

    pub(crate) fn positive_index(&self, powers: &[usize]) -> Result<usize> {
        let index = self.require_index(powers)?;
        if index == 0 {
            return Err(Error::plain(
                "the constant monomial is the base differential, not a jet coefficient",
            ));
        }
        Ok(index)
    }

    pub(crate) fn product(
        &self,
        model: &mut Model,
        first: &[usize],
        second: &[usize],
    ) -> Result<Option<Exponent>> {
        self.require_index(first)?;
        self.require_index(second)?;
        model.spend((1 + self.characters.len()) * (1 + self.monomials.len().ilog2() as usize))?;
        let powers: Vec<_> = first.iter().zip(second).map(|(&x, &y)| x + y).collect();
        Ok(self
            .index(&powers)
            .map(|index| self.monomials[index].clone()))
    }

    pub(crate) fn check_border(&self, model: &mut Model, powers: &[usize]) -> Result<()> {
        self.check_width(powers)?;
        if self.index(powers).is_some() {
            return Err(Error::plain(format!(
                "border monomial {powers:?} already survives"
            )));
        }
        let mut predecessor = powers.to_vec();
        for (axis, &power) in powers.iter().enumerate() {
            if power == 0 {
                continue;
            }
            model
                .spend((1 + self.characters.len()) * (1 + self.monomials.len().ilog2() as usize))?;
            predecessor[axis] -= 1;
            if self.index(&predecessor).is_none() {
                return Err(Error::plain(format!(
                    "border monomial {powers:?} has missing predecessor {predecessor:?}"
                )));
            }
            predecessor[axis] += 1;
        }
        Ok(())
    }

    fn same_characters(&self, other: &Self) -> Result<()> {
        if self.characters != other.characters {
            return Err(Error::plain(
                "monomial bases require identical ordered parameter characters",
            ));
        }
        Ok(())
    }

    pub(crate) fn check_subshape(&self, model: &mut Model, smaller: &Self) -> Result<()> {
        self.same_characters(smaller)?;
        model.spend(smaller.cells * (1 + self.monomials.len().ilog2() as usize))?;
        for powers in &smaller.monomials {
            if self.index(powers).is_none() {
                return Err(Error::plain(format!(
                    "restricted base contains a new monomial {powers:?}"
                )));
            }
        }
        Ok(())
    }

    pub(crate) fn check_extension(
        &self,
        model: &mut Model,
        larger: &Self,
        powers: &[usize],
    ) -> Result<()> {
        self.check_border(model, powers)?;
        larger.check_subshape(model, self)?;
        if larger.monomials.len() != self.monomials.len() + 1 || larger.index(powers).is_none() {
            return Err(Error::plain(format!(
                "extension base must add exactly the border monomial {powers:?}"
            )));
        }
        Ok(())
    }

    pub(crate) fn check_object(&self, complex: &Twist) -> Result<()> {
        for (axis, &character) in self.characters.iter().enumerate() {
            complex.check_twist(character).map_err(|error| {
                Error::plain(format!(
                    "parameter {axis} has invalid character. {}",
                    error.message
                ))
            })?;
        }
        Ok(())
    }

    pub(crate) fn report(&self) -> Result<String> {
        Ok(format!(
            "characters {:?}, rank {}, monomials {:?}",
            self.characters(),
            self.monomials.len(),
            self.monomials
        ))
    }
}

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) object: Rc<str>,
    pub(crate) base: Rc<str>,
}

impl Grade {
    pub(crate) fn hom_grade(
        &self,
        shape: &Shape,
        powers: &[usize],
        degree: i128,
    ) -> Result<super::super::Grade> {
        Ok(super::super::Grade {
            source: self.object.clone(),
            target: self.object.clone(),
            degree,
            twist: shape.character_at(powers)?,
        })
    }
}

pub(crate) struct Jet {
    complex: Rc<Twist>,
    shape: Rc<Shape>,
    grade: Grade,
    coefficients: BTreeMap<usize, Rc<Cochain>>,
    cells: usize,
}

impl Jet {
    pub(crate) fn new(
        model: &mut Model,
        complex: Rc<Twist>,
        shape: Rc<Shape>,
        grade: Grade,
        coefficients: Vec<(Exponent, Rc<Cochain>)>,
    ) -> Result<Self> {
        Self::new_retained(model, complex, shape, grade, coefficients, 0)
    }

    fn new_retained(
        model: &mut Model,
        complex: Rc<Twist>,
        shape: Rc<Shape>,
        grade: Grade,
        coefficients: Vec<(Exponent, Rc<Cochain>)>,
        retained: usize,
    ) -> Result<Self> {
        shape.check_object(&complex)?;
        if coefficients.len() >= shape.monomials.len() {
            return Err(Error::plain(
                "too many deformation coefficients for the monomial base",
            ));
        }
        let mut slots = BTreeMap::new();
        for (powers, matrix) in coefficients {
            let index = shape.positive_index(&powers)?;
            model.spend(1 + powers.len())?;
            if slots.insert(index, matrix).is_some() {
                return Err(Error::plain(format!(
                    "repeated deformation coefficient {powers:?}"
                )));
            }
        }
        slots.retain(|_, cochain| !cochain.slots.is_empty());
        let jet = Self::from_slots(complex, shape, grade, slots)?;
        check_storage(retained + jet.cells)?;
        for powers in &jet.shape.monomials[1..] {
            jet.verify_retained(
                model,
                powers,
                jet.coefficient(powers)?.map(Rc::as_ref),
                retained,
            )?;
        }
        Ok(jet)
    }

    fn from_slots(
        complex: Rc<Twist>,
        shape: Rc<Shape>,
        grade: Grade,
        coefficients: BTreeMap<usize, Rc<Cochain>>,
    ) -> Result<Self> {
        let mut cells = 4 + shape.cells + complex.cells();
        check_storage(cells)?;
        for matrix in coefficients.values() {
            cells += 6 + matrix.cells();
            check_storage(cells)?;
        }
        Ok(Self {
            complex,
            shape,
            grade,
            coefficients,
            cells,
        })
    }

    pub(crate) fn grade(&self) -> &Grade {
        &self.grade
    }
    pub(crate) fn object(&self) -> &Rc<Twist> {
        &self.complex
    }
    pub(crate) fn shape(&self) -> &Rc<Shape> {
        &self.shape
    }
    pub(crate) fn coefficients(&self) -> &BTreeMap<usize, Rc<Cochain>> {
        &self.coefficients
    }

    pub(crate) fn coefficient(&self, powers: &[usize]) -> Result<Option<&Rc<Cochain>>> {
        Ok(self.coefficients.get(&self.shape.positive_index(powers)?))
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        model.allocate(4 + 6 * self.coefficients.len())?;
        Ok(Rc::new(self))
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        for ((left, a), (right, b)) in self.coefficients.iter().zip(&other.coefficients) {
            model.spend(1)?;
            let order = left.cmp(right);
            if !order.is_eq() {
                return Ok(order);
            }
            if !Rc::ptr_eq(a, b) {
                let order = a.compare(model, b)?;
                if !order.is_eq() {
                    return Ok(order);
                }
            }
        }
        Ok(self.coefficients.len().cmp(&other.coefficients.len()))
    }

    fn hom<'a>(&'a self, grade: &'a super::super::Grade) -> Result<Hom<'a>> {
        Hom::new(&self.complex, &self.complex, grade)
    }

    fn products(
        &self,
        model: &mut Model,
        powers: &[usize],
        output: Hom<'_>,
        sums: &mut Accumulators,
    ) -> Result<()> {
        let mut difference = vec![0; powers.len()];
        let cost = (1 + powers.len()) * (1 + self.shape.monomials.len().ilog2() as usize);
        model.spend(cost)?;
        // Both orders occur when the two exponents differ. The mapping
        // matrices can fail to commute even when their parameters commute.
        for (&index, first) in &self.coefficients {
            model.spend(cost)?;
            let first_powers = &self.shape.monomials[index];
            if powers == first_powers.as_ref() || !divides(first_powers, powers) {
                continue;
            }
            for (out, (&x, &y)) in difference
                .iter_mut()
                .zip(powers.iter().zip(first_powers.iter()))
            {
                *out = x - y;
            }
            let index = self
                .shape
                .index(&difference)
                .ok_or_else(|| identity("positive convolution exponent"))?;
            if let Some(second) = self.coefficients.get(&index) {
                let a = self.grade.hom_grade(&self.shape, first_powers, 1)?;
                let b = self.grade.hom_grade(&self.shape, &difference, 1)?;
                accumulate_composition(
                    model,
                    sums,
                    output,
                    (self.hom(&a)?, first),
                    (self.hom(&b)?, second),
                    false,
                )?;
            }
        }
        Ok(())
    }

    fn verify(
        &self,
        model: &mut Model,
        powers: &[usize],
        coefficient: Option<&Cochain>,
    ) -> Result<()> {
        self.verify_retained(model, powers, coefficient, 0)
    }

    fn verify_retained(
        &self,
        model: &mut Model,
        powers: &[usize],
        coefficient: Option<&Cochain>,
        retained: usize,
    ) -> Result<()> {
        let grade = self.grade.hom_grade(&self.shape, powers, 1)?;
        let output = grade.next()?;
        let output = self.hom(&output)?;
        let mut sums = Accumulators::new(retained + self.cells)?;
        if let Some(coefficient) = coefficient {
            self.hom(&grade)?
                .accumulate_differential(model, coefficient, &mut sums)?;
        }
        self.products(model, powers, output, &mut sums)?;
        if let Some((&slot, sum)) = sums.sums.first_key_value() {
            let (row, column) = output.coordinates(slot)?;
            let (exponent, value) = sum.terms.first_key_value().unwrap();
            let value = value.signed().map_or_else(
                || "a nonzero coefficient outside the signed i128 range".into(),
                |value| format!("coefficient {value}"),
            );
            return Err(Error::plain(format!("nonzero multi-parameter deformation curvature at monomial {powers:?}, entry ({row}, {column}), exponent {exponent:?}, {value}")));
        }
        Ok(())
    }

    pub(crate) fn restrict(
        &self,
        model: &mut Model,
        name: Rc<str>,
        shape: Rc<Shape>,
    ) -> Result<Self> {
        self.shape.check_subshape(model, &shape)?;
        let slots = self
            .coefficients
            .iter()
            .filter_map(|(&index, cochain)| {
                shape
                    .index(&self.shape.monomials[index])
                    .map(|j| (j, cochain.clone()))
            })
            .collect();
        Self::from_slots(
            self.complex.clone(),
            shape,
            Grade {
                base: name,
                ..self.grade.clone()
            },
            slots,
        )
    }

    pub(crate) fn extend(
        &self,
        model: &mut Model,
        name: Rc<str>,
        shape: Rc<Shape>,
        powers: &[usize],
        coefficient: Rc<Cochain>,
    ) -> Result<Self> {
        self.shape.check_extension(model, &shape, powers)?;
        let mut slots = BTreeMap::new();
        for (&index, matrix) in &self.coefficients {
            let target = shape.require_index(&self.shape.monomials[index])?;
            slots.insert(target, matrix.clone());
        }
        if !coefficient.slots.is_empty() {
            slots.insert(shape.positive_index(powers)?, coefficient.clone());
        }
        let jet = Self::from_slots(
            self.complex.clone(),
            shape,
            Grade {
                base: name,
                ..self.grade.clone()
            },
            slots,
        )?;
        jet.verify(
            model,
            powers,
            (!coefficient.slots.is_empty()).then_some(coefficient.as_ref()),
        )?;
        Ok(jet)
    }

    pub(crate) fn border_obstruction(
        &self,
        model: &mut Model,
        powers: &[usize],
    ) -> Result<Cochain> {
        self.obstruction_retained(model, powers, 0)
    }

    fn obstruction_retained(
        &self,
        model: &mut Model,
        powers: &[usize],
        retained: usize,
    ) -> Result<Cochain> {
        self.shape.check_border(model, powers)?;
        let grade = self.grade.hom_grade(&self.shape, powers, 2)?;
        let hom = self.hom(&grade)?;
        let live = self.cells + retained;
        let mut sums = Accumulators::new(live)?;
        self.products(model, powers, hom, &mut sums)?;
        let obstruction = sums.finish(model)?;
        if !hom
            .differential_retained(model, &obstruction, live)?
            .slots
            .is_empty()
        {
            return Err(identity("closed border obstruction"));
        }
        Ok(obstruction)
    }

    fn border_projection(
        &self,
        model: &mut Model,
        powers: &[usize],
        group: &Group,
    ) -> Result<(Class, Cochain)> {
        if *group.grade() != self.grade.hom_grade(&self.shape, powers, 2)?
            || !Rc::ptr_eq(&group.source, &self.complex)
            || !Rc::ptr_eq(&group.target, &self.complex)
        {
            return Err(identity("border Smith bidegree"));
        }
        let obstruction = self.obstruction_retained(model, powers, group.cells())?;
        Ok((group.project(model, &obstruction)?, obstruction))
    }

    pub(crate) fn border_class(
        &self,
        model: &mut Model,
        powers: &[usize],
        group: &Group,
    ) -> Result<Class> {
        Ok(self.border_projection(model, powers, group)?.0)
    }

    pub(crate) fn primitive(
        &self,
        model: &mut Model,
        powers: &[usize],
        group: &Group,
    ) -> Result<Cochain> {
        let (class, obstruction) = self.border_projection(model, powers, group)?;
        require_zero(&class, group, "multi-parameter border obstruction")?;
        group.primitive(model, &obstruction)
    }

    pub(crate) fn lift(
        &self,
        model: &mut Model,
        name: Rc<str>,
        shape: Rc<Shape>,
        powers: &[usize],
        group: &Group,
    ) -> Result<Self> {
        self.shape.check_extension(model, &shape, powers)?;
        let (class, obstruction) = self.border_projection(model, powers, group)?;
        require_zero(&class, group, "multi-parameter border obstruction")?;
        check_storage(self.cells + group.cells() + obstruction.cells())?;
        let coefficient = group
            .primitive_difference(model, &Cochain::default(), &obstruction, self.cells)?
            .persist(model)?;
        self.extend(model, name, shape, powers, coefficient)
    }

    pub(crate) fn report(
        &self,
        model: &mut Model,
        powers: &[usize],
        group: &Group,
    ) -> Result<String> {
        let (class, obstruction) = self.border_projection(model, powers, group)?;
        let cells = obstruction.cells() + class_cells(&class);
        check_report(cells)?;
        let report = if let Some(detector) = detector(&class, group)? {
            detector
        } else {
            let primitive = group.primitive(model, &obstruction)?;
            check_report(cells + primitive.cells())?;
            format!(
                "extendable, primitive {:?} with D(primitive) = obstruction",
                primitive.slots
            )
        };
        Ok(format!(
            "border {powers:?}, twist {}, obstruction {:?}, class {class:?}, {report}",
            group.grade().twist,
            obstruction.slots
        ))
    }
}

impl Jet {
    pub(crate) fn materialize(&self, model: &mut Model) -> Result<Twist> {
        let layers = self.shape.monomials.len();
        let mut realized = Toeplitz::new(model, &self.complex, layers, self.cells, |i| {
            self.shape
                .character_at(&self.shape.monomials[layers - 1 - i])
        })?;
        if !self.complex.summands().is_empty() {
            let cost = (1 + self.shape.characters.len()) * (1 + layers.ilog2() as usize);
            let mut product = vec![0; self.shape.characters.len()];
            for (source, powers) in self.shape.monomials.iter().enumerate() {
                realized.add_base(model, layers - 1 - source)?;
                for (&index, matrix) in &self.coefficients {
                    model.spend(cost)?;
                    let coefficient = &self.shape.monomials[index];
                    for (out, (&x, &y)) in product
                        .iter_mut()
                        .zip(powers.iter().zip(coefficient.iter()))
                    {
                        *out = x + y;
                    }
                    if let Some(target) = self.shape.index(&product) {
                        let grade = self.grade.hom_grade(&self.shape, coefficient, 1)?;
                        realized.add_block(
                            model,
                            layers - 1 - target,
                            layers - 1 - source,
                            self.hom(&grade)?,
                            matrix,
                        )?;
                    }
                }
            }
        }
        realized.finish(model)
    }

    pub(crate) fn specialize(
        &self,
        model: &mut Model,
        character: usize,
        order: usize,
        direction: &[i128],
    ) -> Result<Deformation> {
        let grade = super::Grade::new(self.grade.object.clone(), &self.complex, character, order)?;
        self.shape
            .check_specialization(model, character, order, direction)?;
        let bits = direction
            .iter()
            .filter_map(|v| v.unsigned_abs().checked_ilog2())
            .max()
            .map_or(0, |n| n + 1);
        // A native coefficient has at most 128 bits in magnitude. A sum
        // has at most one term from each surviving monomial per matrix term.
        let bound = order * bits as usize + 128 + MAX_MONOMIALS.ilog2() as usize + 1;
        const FULL: usize = (128 * (MAX_ORDER + 1) + 10).div_ceil(32);
        let coefficients = match bound {
            0..=320 => self.specialized_coefficients::<10>(model, order, direction)?,
            321..=1280 => self.specialized_coefficients::<40>(model, order, direction)?,
            _ => self.specialized_coefficients::<FULL>(model, order, direction)?,
        };
        Deformation::new(model, self.complex.clone(), grade, coefficients)
    }

    fn specialized_coefficients<const N: usize>(
        &self,
        model: &mut Model,
        order: usize,
        direction: &[i128],
    ) -> Result<Vec<Rc<Cochain>>> {
        let mut terms = self.coefficients.iter().peekable();
        let mut output = Vec::with_capacity(order);
        let mut live = self.cells + order;
        check_storage(live)?;
        for degree in 1..=order {
            model.spend(1)?;
            let mut sums = BTreeMap::<usize, Sum<N>>::new();
            let prior = live;
            let mut cells = live;
            while let Some((&index, matrix)) =
                terms.next_if(|(index, _)| total(&self.shape.monomials[**index]) == degree)
            {
                let powers = &self.shape.monomials[index];
                model.spend(1 + powers.len())?;
                if !inside_direction(powers, direction) {
                    continue;
                }
                let weight = evaluate_monomial::<N>(model, powers, direction)?;
                for (slot, support) in &matrix.slots {
                    let sum = match sums.entry(*slot) {
                        std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                        std::collections::btree_map::Entry::Vacant(entry) => {
                            cells += 12;
                            check_storage(cells)?;
                            entry.insert(Sum::new(0)?)
                        }
                    };
                    cells -= sum.cells;
                    sum.retained = cells;
                    for (exponent, coefficient) in support.iter() {
                        model.spend(N)?;
                        let scaled = weight.multiply(*coefficient)?;
                        sum.insert(model, exponent.clone(), scaled)?;
                    }
                    cells += sum.cells;
                }
            }
            let mut cochain = Cochain::default();
            for (slot, sum) in sums {
                let support = sum.finish(model)?;
                if !support.is_empty() {
                    live += 2 + eab::cells(&support);
                    check_storage(cells + live - prior)?;
                    cochain.slots.push((slot, support));
                }
            }
            output.push(Rc::new(cochain));
        }
        Ok(output)
    }
}

impl Shape {
    fn check_specialization(
        &self,
        model: &mut Model,
        character: usize,
        order: usize,
        direction: &[i128],
    ) -> Result<()> {
        if direction.len() != self.characters.len() {
            return Err(width_error(self.characters.len(), direction.len()));
        }
        let mut active = 0;
        for (axis, (&value, &mask)) in direction.iter().zip(self.characters()).enumerate() {
            if value == 0 {
                continue;
            }
            active += 1;
            if mask != character {
                return Err(Error::plain(format!("direction parameter {axis} has character {mask}, specialization requires {character}")));
            }
        }
        let incomplete = || {
            Error::plain(format!("specialization requires every active monomial through total degree {order} to survive"))
        };
        let mut expected = 1;
        for i in 1..=active {
            expected = expected * (order + i) / i;
            if expected > self.monomials.len() {
                return Err(incomplete());
            }
        }
        model.spend(self.monomials.len() * (1 + self.characters.len()))?;
        let count = self
            .monomials
            .iter()
            .filter(|m| total(m) <= order && inside_direction(m, direction))
            .count();
        if count != expected {
            return Err(incomplete());
        }
        Ok(())
    }
}

fn inside_direction(powers: &[usize], direction: &[i128]) -> bool {
    powers
        .iter()
        .zip(direction)
        .all(|(&power, &value)| power == 0 || value != 0)
}

fn evaluate_monomial<const N: usize>(
    model: &mut Model,
    powers: &[usize],
    direction: &[i128],
) -> Result<Wide<N>> {
    let mut weight = Wide::from_i128(1);
    for (&power, &value) in powers.iter().zip(direction) {
        match value {
            1 => (),
            -1 if power & 1 != 0 => weight = weight.negate(),
            -1 => (),
            _ => {
                for _ in 0..power {
                    model.spend(N)?;
                    weight = weight.multiply(value)?;
                }
            }
        }
    }
    Ok(weight)
}

fn divides(left: &[usize], right: &[usize]) -> bool {
    left.iter().zip(right).all(|(a, b)| a <= b)
}

// Surviving exponents have total degree below MAX_MONOMIALS.
fn total(powers: &[usize]) -> usize {
    powers.iter().sum()
}

fn width_error(expected: usize, actual: usize) -> Error {
    Error::plain(format!(
        "monomial base expects {expected} parameter coordinates, received {actual}"
    ))
}

fn shape_limit() -> Error {
    Error::plain(format!(
        "a monomial base allows at most {MAX_MONOMIALS} surviving monomials"
    ))
}

fn identity(name: &str) -> Error {
    Error::plain(format!(
        "multi-parameter deformation failed the {name} identity"
    ))
}
