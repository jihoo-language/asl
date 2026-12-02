//! Mapping complexes linear over a twisted truncated formal parameter.

use std::cmp::Ordering;
use std::collections::{btree_map::Entry, BTreeMap};
use std::rc::Rc;

use super::super::{self as ordinary, Accumulators, Basis, Cochain, Hom as BaseHom};
use super::{check_storage, Deformation};
use crate::error::{Error, Result};
use crate::integer_smith::{
    tracked::{Adjacent, Class, TrackedHomology},
    Vector,
};
use crate::model::{Model, MAX_SHOWN_BYTES};

const NAME: &str = "deformation mapping complex";

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) source: Rc<str>,
    pub(crate) target: Rc<str>,
    pub(crate) degree: i128,
    pub(crate) twist: usize,
}

impl Grade {
    pub(crate) fn next(&self) -> Result<Self> {
        let degree = self.degree.checked_add(1).ok_or_else(degree_error)?;
        Ok(Self {
            degree,
            ..self.clone()
        })
    }

    pub(crate) fn previous(&self) -> Result<Self> {
        let degree = self.degree.checked_sub(1).ok_or_else(degree_error)?;
        Ok(Self {
            degree,
            ..self.clone()
        })
    }

    pub(crate) fn compose(&self, then: &Self) -> Result<Self> {
        if self.target != then.source {
            return Err(Error::plain(format!(
                "{NAME} composition requires the same named middle deformation object"
            )));
        }
        let degree = self
            .degree
            .checked_add(then.degree)
            .ok_or_else(degree_error)?;
        Ok(Self {
            source: self.source.clone(),
            target: then.target.clone(),
            degree,
            twist: self.twist ^ then.twist,
        })
    }

    pub(crate) fn times_t(&self, character: usize) -> Self {
        Self {
            twist: self.twist ^ character,
            ..self.clone()
        }
    }
}

/// The coefficients are sparse in the formal exponent and each
/// matrix is the ordinary signed Hom matrix at that coefficient's twist.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub(crate) struct Series {
    pub(crate) coefficients: Vec<(usize, Rc<Cochain>)>,
}

impl Series {
    pub(crate) fn from_coefficients(
        model: &mut Model,
        hom: Hom<'_>,
        mut coefficients: Vec<(usize, Rc<Cochain>)>,
    ) -> Result<Self> {
        if coefficients.len() > hom.order() + 1 {
            return Err(Error::plain(format!(
                "{NAME} has too many formal coefficients"
            )));
        }
        model.spend(1 + coefficients.len() * (1 + coefficients.len().max(1).ilog2() as usize))?;
        coefficients.sort_unstable_by_key(|&(index, _)| index);
        if coefficients.windows(2).any(|pair| pair[0].0 == pair[1].0) {
            return Err(Error::plain(format!(
                "{NAME} has a repeated formal exponent"
            )));
        }
        for (index, matrix) in &coefficients {
            let grade = hom.coefficient_grade(*index)?;
            hom.base(&grade)?.active(model, matrix)?;
        }
        coefficients.retain(|(_, matrix)| !matrix.slots.is_empty());
        let series = Self { coefficients };
        check_storage(series.cells() + hom.cells())?;
        Ok(series)
    }

    fn singleton(index: usize, matrix: Cochain) -> Self {
        Self {
            coefficients: vec![(index, Rc::new(matrix))],
        }
    }

    pub(crate) fn cells(&self) -> usize {
        1 + self
            .coefficients
            .iter()
            .map(|(_, matrix)| 3 + matrix.cells())
            .sum::<usize>()
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        let cells = self.cells();
        check_storage(cells)?;
        model.allocate(cells)?;
        Ok(Rc::new(self))
    }

    pub(crate) fn coefficient(&self, index: usize) -> Rc<Cochain> {
        self.coefficients
            .binary_search_by_key(&index, |&(j, _)| j)
            .map_or_else(
                |_| Rc::default(),
                |position| self.coefficients[position].1.clone(),
            )
    }

    fn validate_indices(&self, model: &mut Model, order: usize) -> Result<()> {
        model.spend(1 + self.coefficients.len())?;
        if self
            .coefficients
            .last()
            .is_some_and(|&(index, _)| index > order)
            || self
                .coefficients
                .windows(2)
                .any(|pair| pair[0].0 >= pair[1].0)
            || self.coefficients.iter().any(|(_, f)| f.slots.is_empty())
        {
            return Err(invalid("canonical formal support"));
        }
        Ok(())
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        for ((i, x), (j, y)) in self.coefficients.iter().zip(&other.coefficients) {
            model.spend(1)?;
            let order = i.cmp(j);
            if !order.is_eq() {
                return Ok(order);
            }
            if !Rc::ptr_eq(x, y) {
                let order = x.compare(model, y)?;
                if !order.is_eq() {
                    return Ok(order);
                }
            }
        }
        Ok(self.coefficients.len().cmp(&other.coefficients.len()))
    }

    pub(crate) fn add(&self, model: &mut Model, other: &Self) -> Result<Series> {
        check_storage(3 * (self.cells() + other.cells()))?;
        let mut terms: BTreeMap<_, _> = self.coefficients.iter().cloned().collect();
        for (index, matrix) in &other.coefficients {
            model.spend(1 + terms.len().max(1).ilog2() as usize)?;
            match terms.entry(*index) {
                Entry::Vacant(entry) => {
                    entry.insert(matrix.clone());
                }
                Entry::Occupied(mut entry) => {
                    let sum = entry.get().add(model, matrix)?;
                    if sum.slots.is_empty() {
                        entry.remove();
                    } else {
                        entry.insert(Rc::new(sum));
                    }
                }
            }
        }
        Ok(Series {
            coefficients: terms.into_iter().collect(),
        })
    }

    pub(crate) fn negate(&self, model: &mut Model) -> Result<Series> {
        self.scale(model, -1)
    }

    fn scale(&self, model: &mut Model, factor: i128) -> Result<Series> {
        if factor == 0 {
            return Ok(Self::default());
        }
        check_storage(2 * self.cells())?;
        let coefficients = self
            .coefficients
            .iter()
            .map(|(index, matrix)| Ok((*index, Rc::new(matrix.scale(model, factor)?))))
            .collect::<Result<_>>()?;
        Ok(Series { coefficients })
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Hom<'a> {
    source: &'a Deformation,
    target: &'a Deformation,
    grade: &'a Grade,
}

impl<'a> Hom<'a> {
    pub(crate) fn new(
        source: &'a Deformation,
        target: &'a Deformation,
        grade: &'a Grade,
    ) -> Result<Self> {
        if source.object().indices() != target.object().indices() {
            return Err(Error::plain(format!(
                "{NAME} requires identical variable labels"
            )));
        }
        if source.grade().character != target.grade().character {
            return Err(Error::plain(format!(
                "{NAME} requires the same formal character"
            )));
        }
        if source.grade().order != target.grade().order {
            return Err(Error::plain(format!(
                "{NAME} requires the same truncation order"
            )));
        }
        source.object().check_twist(grade.twist)?;
        Ok(Self {
            source,
            target,
            grade,
        })
    }

    pub(crate) fn order(self) -> usize {
        self.source.grade().order
    }

    pub(crate) fn character(self) -> usize {
        self.source.grade().character
    }

    fn width(self) -> usize {
        self.source.object().indices().len()
    }

    fn cells(self) -> usize {
        self.source.cells
            + if std::ptr::eq(self.source, self.target) {
                0
            } else {
                self.target.cells
            }
    }

    fn coefficient(self, index: usize) -> ordinary::Grade {
        ordinary::Grade {
            source: self.source.grade().object.clone(),
            target: self.target.grade().object.clone(),
            twist: self.grade.twist ^ self.source.grade().character_at(index),
            degree: self.grade.degree,
        }
    }

    pub(crate) fn coefficient_grade(self, index: usize) -> Result<ordinary::Grade> {
        if index > self.order() {
            return Err(Error::plain(format!(
                "{NAME} formal coefficient {index} is outside 0..={}",
                self.order()
            )));
        }
        Ok(self.coefficient(index))
    }

    fn base<'b>(self, grade: &'b ordinary::Grade) -> Result<BaseHom<'b>>
    where
        'a: 'b,
    {
        BaseHom::new(self.source.object(), self.target.object(), grade)
    }

    pub(crate) fn is_zero(self) -> bool {
        // Changing the coefficient twist does not change its monomial basis.
        self.base(&self.coefficient(0)).is_ok_and(BaseHom::is_zero)
    }

    pub(crate) fn differential(self, model: &mut Model, input: &Series) -> Result<Series> {
        self.differential_retained(model, input, 0)
    }

    fn differential_retained(
        self,
        model: &mut Model,
        input: &Series,
        retained: usize,
    ) -> Result<Series> {
        let next = self.grade.next()?;
        let target = Hom::new(self.source, self.target, &next)?;
        input.validate_indices(model, self.order())?;
        let mut sums = Sums::new(retained + self.cells() + input.cells())?;
        for &(j, ref matrix) in &input.coefficients {
            let grade = self.coefficient(j);
            let ordinary = self.base(&grade)?;
            sums.update(j, |sum| {
                ordinary.accumulate_differential(model, matrix, sum)
            })?;
            let remaining = self.order() - j;
            model.spend(1 + 2 * remaining)?;
            for i in 1..=remaining {
                let a = &self.source.coefficients()[i - 1];
                let b = &self.target.coefficients()[i - 1];
                if !a.slots.is_empty() {
                    let grade = self.source.grade().hom_grade(i, 1);
                    let end = self.source.hom(&grade)?;
                    let out = target.coefficient(i + j);
                    sums.update(i + j, |sum| {
                        ordinary::accumulate_composition(
                            model,
                            sum,
                            target.base(&out)?,
                            (end, a),
                            (ordinary, matrix),
                            self.grade.degree & 1 == 0,
                        )
                    })?;
                }
                if !b.slots.is_empty() {
                    let grade = self.target.grade().hom_grade(i, 1);
                    let end = self.target.hom(&grade)?;
                    let out = target.coefficient(i + j);
                    sums.update(i + j, |sum| {
                        ordinary::accumulate_composition(
                            model,
                            sum,
                            target.base(&out)?,
                            (ordinary, matrix),
                            (end, b),
                            false,
                        )
                    })?;
                }
            }
        }
        sums.finish(model)
    }

    pub(crate) fn multiply_t(self, model: &mut Model, input: &Series) -> Result<Series> {
        input.validate_indices(model, self.order())?;
        check_storage(self.cells() + input.cells() + 3 * input.coefficients.len())?;
        // The formal parameter has cochain degree zero. Raising the power
        // and XORing the total character conserve the intrinsic twist.
        let coefficients = input
            .coefficients
            .iter()
            .filter(|&&(index, _)| index < self.order())
            .map(|(index, matrix)| (index + 1, matrix.clone()))
            .collect();
        Ok(Series { coefficients })
    }
}

pub(crate) fn identity(model: &mut Model, object: &Deformation) -> Result<Series> {
    let matrix = ordinary::identity(model, object.object())?;
    Ok(if matrix.slots.is_empty() {
        Series::default()
    } else {
        Series::singleton(0, matrix)
    })
}

pub(crate) fn compose(
    model: &mut Model,
    first: (Hom<'_>, &Series),
    then: (Hom<'_>, &Series),
) -> Result<Series> {
    compose_retained(model, first, then, 0)
}

fn compose_retained(
    model: &mut Model,
    (first, left): (Hom<'_>, &Series),
    (then, right): (Hom<'_>, &Series),
    retained: usize,
) -> Result<Series> {
    let grade = first.grade.compose(then.grade)?;
    if !std::ptr::eq(first.target, then.source) {
        return Err(invalid("composition of named middle deformation objects"));
    }
    let target = Hom::new(first.source, then.target, &grade)?;
    let order = target.order();
    left.validate_indices(model, order)?;
    right.validate_indices(model, order)?;
    let mut sums =
        Sums::new(retained + first.cells() + then.cells() + left.cells() + right.cells())?;
    for (i, a) in &left.coefficients {
        let a_grade = first.coefficient(*i);
        let a_hom = first.base(&a_grade)?;
        for (j, b) in &right.coefficients {
            model.spend(1)?;
            let exponent = i + j;
            if exponent > order {
                break;
            }
            let b_grade = then.coefficient(*j);
            let out = target.coefficient(exponent);
            sums.update(exponent, |sum| {
                ordinary::accumulate_composition(
                    model,
                    sum,
                    target.base(&out)?,
                    (a_hom, a),
                    (then.base(&b_grade)?, b),
                    false,
                )
            })?;
        }
    }
    sums.finish(model)
}

struct Sums {
    layers: BTreeMap<usize, Accumulators>,
    retained: usize,
    cells: usize,
}

impl Sums {
    const LAYER: usize = 12;

    fn new(retained: usize) -> Result<Self> {
        check_storage(retained)?;
        Ok(Self {
            layers: BTreeMap::new(),
            retained,
            cells: 0,
        })
    }

    fn update(
        &mut self,
        index: usize,
        update: impl FnOnce(&mut Accumulators) -> Result<()>,
    ) -> Result<()> {
        let layer = match self.layers.entry(index) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                self.cells += Self::LAYER;
                check_storage(self.retained + self.cells)?;
                entry.insert(Accumulators::new(0)?)
            }
        };
        self.cells -= layer.cells;
        layer.retained = self.retained + self.cells;
        update(layer)?;
        self.cells += layer.cells;
        if layer.sums.is_empty() {
            self.layers.remove(&index);
            self.cells -= Self::LAYER;
        }
        Ok(())
    }

    fn finish(self, model: &mut Model) -> Result<Series> {
        let mut pending = self.cells;
        let mut retained = self.retained;
        let mut coefficients = Vec::new();
        for (index, mut layer) in self.layers {
            pending -= Self::LAYER + layer.cells;
            layer.retained = retained + pending;
            let matrix = layer.finish(model)?;
            retained += 3 + matrix.cells();
            check_storage(retained + pending)?;
            coefficients.push((index, Rc::new(matrix)));
        }
        Ok(Series { coefficients })
    }
}

#[derive(Default)]
struct LayeredBasis {
    block: Basis,
    layers: usize,
}

impl LayeredBasis {
    fn build(model: &mut Model, hom: Hom<'_>, retained: &mut usize, frame: usize) -> Result<Self> {
        let layers = hom.order() + 1;
        let grade = hom.coefficient(0);
        // The periodic monomial shape is independent of the character. The
        // formal exponents require distinct Smith coordinates but can reuse
        // one copy of the ordinary Hom basis and its inverse index map.
        let block = ordinary::basis(model, hom.base(&grade)?, retained, frame * layers)?;
        Ok(Self { block, layers })
    }

    fn len(&self) -> usize {
        self.block.len() * self.layers
    }

    fn cells(&self, width: usize) -> usize {
        self.block.cells(width) + 1
    }

    fn unit(&self, index: usize) -> Result<Series> {
        if index >= self.len() {
            return Err(invalid("formal basis coordinate"));
        }
        let block = self.block.len();
        let (slot, term) = self.block.term(index % block)?;
        Ok(Series::singleton(
            index / block,
            Cochain::in_slot(slot, [(term.clone(), 1)].into()),
        ))
    }

    fn coordinates(&self, model: &mut Model, input: &Series, retained: usize) -> Result<Vector> {
        if input.coefficients.is_empty() {
            return Ok(Vector::new());
        }
        let order = self
            .layers
            .checked_sub(1)
            .ok_or_else(|| invalid("empty formal basis"))?;
        input.validate_indices(model, order)?;
        let retained = retained + input.cells();
        let mut coordinates = Vector::new();
        for (layer, block) in &input.coefficients {
            let terms = self
                .block
                .coordinates(model, block, retained + 6 * coordinates.len())?;
            let offset = layer * self.block.len();
            check_storage(retained + 6 * (coordinates.len() + 2 * terms.len()))?;
            coordinates.extend(terms.into_iter().map(|(i, value)| (offset + i, value)));
        }
        Ok(coordinates)
    }

    fn series(
        &self,
        model: &mut Model,
        vector: &Vector,
        retained: usize,
        width: usize,
    ) -> Result<Series> {
        if vector
            .last_key_value()
            .is_some_and(|(&index, _)| index >= self.len())
        {
            return Err(invalid("formal basis coordinate"));
        }
        let block = self.block.len();
        let mut retained = retained + 6 * vector.len();
        let mut series = Series::default();
        model.spend(1 + self.layers * (1 + vector.len().max(1).ilog2() as usize))?;
        for layer in 0..self.layers {
            let offset = layer * block;
            let active: Vector = vector
                .range(offset..offset + block)
                .map(|(&i, &value)| (i - offset, value))
                .collect();
            if !active.is_empty() {
                let matrix =
                    self.block
                        .cochain(model, &active, retained + 6 * active.len(), width)?;
                retained += 3 + matrix.cells();
                check_storage(retained)?;
                series.coefficients.push((layer, Rc::new(matrix)));
            }
        }
        Ok(series)
    }
}

pub(crate) struct Group {
    source: Rc<Deformation>,
    target: Rc<Deformation>,
    grade: Grade,
    previous: LayeredBasis,
    current: LayeredBasis,
    smith: TrackedHomology,
}

impl Group {
    pub(crate) fn build(
        model: &mut Model,
        source: Rc<Deformation>,
        target: Rc<Deformation>,
        grade: &Grade,
    ) -> Result<Self> {
        let hom = Hom::new(&source, &target, grade)?;
        let mut reservation = hom.cells();
        let current = LayeredBasis::build(model, hom, &mut reservation, 21)?;
        let next = match grade.next() {
            Ok(next) => LayeredBasis::build(
                model,
                Hom::new(&source, &target, &next)?,
                &mut reservation,
                3,
            )?,
            Err(_) if current.len() == 0 && hom.is_zero() => LayeredBasis::default(),
            Err(error) => return Err(error),
        };
        let former = grade.previous().ok();
        let previous_hom = former
            .as_ref()
            .map(|grade| Hom::new(&source, &target, grade))
            .transpose()?;
        let previous = match previous_hom {
            Some(old) => LayeredBasis::build(model, old, &mut reservation, 12)?,
            None => LayeredBasis::default(),
        };
        let retained = hom.cells()
            + [&current, &next, &previous]
                .iter()
                .map(|b| b.cells(hom.width()))
                .sum::<usize>();
        let smith = TrackedHomology::build(
            model,
            [next.len(), current.len(), previous.len()],
            retained,
            NAME,
            |model, side, index| {
                let (from, to, differential) = match side {
                    Adjacent::Outgoing => (&current, &next, hom),
                    Adjacent::Incoming => {
                        (&previous, &current, previous_hom.ok_or_else(degree_error)?)
                    }
                };
                let unit = from.unit(index)?;
                let image = differential.differential_retained(model, &unit, retained)?;
                to.coordinates(model, &image, retained)
            },
        )?;
        Ok(Self {
            source,
            target,
            grade: grade.clone(),
            previous,
            current,
            smith,
        })
    }

    pub(crate) fn hom(&self) -> Hom<'_> {
        Hom {
            source: &self.source,
            target: &self.target,
            grade: &self.grade,
        }
    }

    pub(crate) fn cells(&self) -> usize {
        self.smith.cells
    }

    pub(crate) fn free_rank(&self) -> usize {
        self.smith.free_rank()
    }

    pub(crate) fn torsion(&self) -> &[i128] {
        self.smith.torsion()
    }

    pub(crate) fn cardinality(&self) -> usize {
        self.smith.cardinality()
    }

    pub(crate) fn indexed_class(&self, model: &mut Model, index: usize) -> Result<Class> {
        self.smith.indexed_class(model, index)
    }

    pub(crate) fn generator(&self, index: usize) -> Result<Class> {
        self.smith.generator(index)
    }

    pub(crate) fn add(&self, model: &mut Model, left: &Class, right: &Class) -> Result<Class> {
        self.smith.add_classes(model, left, right)
    }

    pub(crate) fn negate(&self, model: &mut Model, value: &Class) -> Result<Class> {
        self.smith.negate_class(model, value)
    }

    pub(crate) fn summary(&self) -> Result<String> {
        if 128 + 42 * self.torsion().len() > MAX_SHOWN_BYTES {
            return Err(Error::plain(format!(
                "{NAME} report exceeds the output limit"
            )));
        }
        Ok(format!(
            "free rank {}, torsion {:?}",
            self.free_rank(),
            self.torsion()
        ))
    }

    pub(crate) fn project(&self, model: &mut Model, value: &Series) -> Result<Class> {
        let vector = self.current.coordinates(model, value, self.cells())?;
        self.smith.project(model, &vector)
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Series> {
        let vector = self.smith.representative(model, class)?;
        let hom = self.hom();
        let value = self
            .current
            .series(model, &vector, self.cells(), hom.width())?;
        if (!(value.coefficients.is_empty() && hom.is_zero())
            && !hom
                .differential_retained(model, &value, self.cells())?
                .coefficients
                .is_empty())
            || self.project(model, &value)? != *class
        {
            return Err(invalid("Smith representative"));
        }
        Ok(value)
    }

    pub(crate) fn primitive(&self, model: &mut Model, boundary: &Series) -> Result<Series> {
        let previous = self.grade.previous()?;
        let hom = Hom::new(&self.source, &self.target, &previous)?;
        let coordinates = self.current.coordinates(model, boundary, self.cells())?;
        let vector = self.smith.primitive(model, &coordinates)?;
        let retained = self.cells() + boundary.cells();
        let lift = self
            .previous
            .series(model, &vector, retained, hom.width())?;
        if !hom
            .differential_retained(model, &lift, retained)?
            .compare(model, boundary)?
            .is_eq()
        {
            return Err(invalid("Smith primitive"));
        }
        Ok(lift)
    }

    pub(crate) fn torsion_witness(&self, model: &mut Model, index: usize) -> Result<Witness> {
        let order = self.smith.torsion_order(index)?;
        let class = self.generator(self.free_rank() + index)?;
        let cycle = self.representative(model, &class)?;
        let previous = self.grade.previous()?;
        let hom = Hom::new(&self.source, &self.target, &previous)?;
        let primitive = self.previous.series(
            model,
            self.smith.torsion_preimage(index)?,
            self.cells() + cycle.cells(),
            hom.width(),
        )?;
        let multiple = cycle.scale(model, order)?;
        if hom.differential_retained(
            model,
            &primitive,
            self.cells() + cycle.cells() + multiple.cells(),
        )? != multiple
        {
            return Err(invalid("torsion relation primitive"));
        }
        Ok(Witness {
            order,
            cycle,
            primitive,
        })
    }

    pub(crate) fn multiply_t(
        &self,
        model: &mut Model,
        value: &Class,
        output: &Self,
    ) -> Result<Class> {
        if output.grade != self.grade.times_t(self.hom().character())
            || !Rc::ptr_eq(&self.source, &output.source)
            || !Rc::ptr_eq(&self.target, &output.target)
        {
            return Err(invalid("multiplication by t target grading"));
        }
        let retained = self.cells()
            + if std::ptr::eq(self, output) {
                0
            } else {
                output.cells()
            };
        check_storage(retained)?;
        let cycle = self.representative(model, value)?;
        let multiplied = self.hom().multiply_t(model, &cycle)?;
        check_storage(retained + cycle.cells() + multiplied.cells())?;
        output.project(model, &multiplied)
    }
}

pub(crate) fn compose_classes(
    model: &mut Model,
    (first, a): (&Group, &Class),
    (then, b): (&Group, &Class),
    output: &Group,
) -> Result<Class> {
    if first.grade.compose(&then.grade)? != output.grade
        || !Rc::ptr_eq(&first.source, &output.source)
        || !Rc::ptr_eq(&then.target, &output.target)
    {
        return Err(invalid("class composition target grading"));
    }
    let mut retained = first.cells();
    if !std::ptr::eq(first, then) {
        retained += then.cells();
    }
    if !std::ptr::eq(first, output) && !std::ptr::eq(then, output) {
        retained += output.cells();
    }
    check_storage(retained)?;
    let f = first.representative(model, a)?;
    let g = then.representative(model, b)?;
    let composed = compose_retained(model, (first.hom(), &f), (then.hom(), &g), retained)?;
    output.project(model, &composed)
}

pub(crate) struct Witness {
    order: i128,
    cycle: Series,
    primitive: Series,
}

impl Witness {
    pub(crate) fn report(&self) -> Result<String> {
        let bytes = |series: &Series| {
            series
                .coefficients
                .iter()
                .map(|(_, f)| {
                    48 + f
                        .slots
                        .iter()
                        .map(|(_, terms)| {
                            28 + terms
                                .iter()
                                .map(|(powers, _)| 50 + 22 * powers.len())
                                .sum::<usize>()
                        })
                        .sum::<usize>()
                })
                .sum::<usize>()
        };
        if 160 + bytes(&self.cycle) + bytes(&self.primitive) > MAX_SHOWN_BYTES {
            return Err(Error::plain(format!(
                "{NAME} witness exceeds the output limit"
            )));
        }
        Ok(format!(
            "order {}, cycle {:?}, primitive {:?}, D(primitive) = order * cycle verified",
            self.order, self.cycle.coefficients, self.primitive.coefficients
        ))
    }
}

fn invalid(detail: &str) -> Error {
    Error::plain(format!("{NAME} failed to verify {detail}"))
}

fn degree_error() -> Error {
    Error::plain(format!("{NAME} degree is out of range"))
}

#[cfg(test)]
mod tests {
    use super::super::Grade as JetGrade;
    use super::*;
    use crate::elementary_cochains::{
        self as eab,
        twisted_complex::{Entry as DifferentialEntry, Twist},
    };

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn grade(source: &str, target: &str, degree: i128, twist: usize) -> Grade {
        Grade {
            source: source.into(),
            target: target.into(),
            degree,
            twist,
        }
    }

    fn matrix(slot: usize, powers: Vec<usize>, coefficient: i128) -> Cochain {
        if coefficient == 0 {
            return Cochain::default();
        }
        Cochain::in_slot(slot, [(powers.into(), coefficient)].into())
    }

    fn scalar(series: &Series, exponent: usize, slot: usize) -> i128 {
        let power = series.coefficient(exponent);
        power.component(slot).first().map_or(0, |(_, c)| *c)
    }

    fn objects(
        model: &mut Model,
        m: i128,
        c: i128,
        n: usize,
    ) -> (Rc<Deformation>, Rc<Deformation>) {
        let unit = Rc::new(ok(Twist::new(model, [].into(), vec![(0, 0)], Vec::new())));
        let base_grade = ok(eab::Grade::new([].into(), 0, 0));
        let entries = if m == 0 {
            Vec::new()
        } else {
            vec![DifferentialEntry {
                row: 0,
                column: 1,
                grade: base_grade.clone(),
                cochain: ok(eab::literal(model, &base_grade, Vec::new(), m)),
            }]
        };
        let two = Rc::new(ok(Twist::new(
            model,
            [].into(),
            vec![(1, 0), (0, 0)],
            entries,
        )));
        let a_grade = ok(JetGrade::new("Unit".into(), &unit, 0, n));
        let b_grade = ok(JetGrade::new("Two".into(), &two, 0, n));
        let mut coefficients = vec![Rc::default(); n];
        if n != 0 {
            coefficients[0] = Rc::new(matrix(1, vec![], c));
        }
        (
            Rc::new(ok(Deformation::new(
                model,
                unit,
                a_grade,
                vec![Rc::default(); n],
            ))),
            Rc::new(ok(Deformation::new(model, two, b_grade, coefficients))),
        )
    }

    fn gcd(mut a: i128, mut b: i128) -> i128 {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    }

    #[test]
    fn truncated_mapping_groups_and_primitives_match_the_geometric_series_reference() {
        let mut model = Model::new();
        let to_two = grade("X", "K", 1, 0);
        let to_zero = to_two.previous().unwrap_or_else(|error| panic!("{error}"));
        for m in [0i128, 2, 3, 6] {
            for c in [-2i128, 0, 1, 3] {
                for n in 1..=4 {
                    model.reset_work();
                    let (x, k) = objects(&mut model, m, c, n);
                    let low = ok(Group::build(&mut model, x.clone(), k.clone(), &to_zero));
                    let high = ok(Group::build(&mut model, x.clone(), k.clone(), &to_two));
                    let expected = if m != 0 {
                        let g = gcd(m, c.abs());
                        let factors: Vec<_> = std::iter::repeat_n(g, n)
                            .chain([g * (m / g).pow(n as u32 + 1)])
                            .filter(|&factor| factor > 1)
                            .collect();
                        (0, factors)
                    } else if c != 0 {
                        (1, vec![c.abs(); if c.abs() == 1 { 0 } else { n }])
                    } else {
                        (n + 1, Vec::new())
                    };
                    assert_eq!(
                        (high.free_rank(), high.torsion()),
                        (expected.0, expected.1.as_slice()),
                        "m={m} c={c} n={n}"
                    );
                    assert_eq!(
                        (low.free_rank(), low.torsion()),
                        (if m != 0 { 0 } else { expected.0 }, &[][..])
                    );
                    if m == 0 {
                        continue;
                    }
                    for k_degree in [0, 1] {
                        let self_hom = ok(Group::build(
                            &mut model,
                            k.clone(),
                            k.clone(),
                            &grade("K", "K", k_degree, 0),
                        ));
                        assert_eq!(
                            (self_hom.free_rank(), self_hom.torsion()),
                            (expected.0, expected.1.as_slice())
                        );
                    }
                    let boundary = Series::singleton(0, matrix(0, vec![], m.pow(n as u32 + 1)));
                    let lift = ok(high.primitive(&mut model, &boundary));
                    for j in 0..=n {
                        assert_eq!(
                            scalar(&lift, j, 1),
                            (-c).pow(j as u32) * m.pow((n - j) as u32)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn t_action_and_composition_are_actual_class_operations() {
        let mut model = Model::new();
        let (x, k) = objects(&mut model, 6, 1, 3);
        let g = grade("X", "K", 1, 0);
        let group = ok(Group::build(&mut model, x.clone(), k, &g));
        let class = ok(group.project(&mut model, &Series::singleton(0, matrix(0, vec![], 1))));
        let negative_six =
            ok(group.project(&mut model, &Series::singleton(0, matrix(0, vec![], -6))));
        assert_eq!(
            ok(group.multiply_t(&mut model, &class, &group)),
            negative_six
        );
        let witness = ok(group.torsion_witness(&mut model, 0));
        assert_eq!(witness.order, 1296);
        assert!(ok(witness.report()).ends_with("verified"));
        let unit = ok(Group::build(
            &mut model,
            x.clone(),
            x.clone(),
            &grade("X", "X", 0, 0),
        ));
        let identity = ok(identity(&mut model, &x));
        let id_class = ok(unit.project(&mut model, &identity));
        assert_eq!(
            ok(compose_classes(
                &mut model,
                (&unit, &id_class),
                (&group, &class),
                &group
            )),
            class
        );

        let (x, k) = objects(&mut model, 6, 2, 1);
        let mixed = ok(Group::build(&mut model, x, k, &g));
        assert_eq!(mixed.torsion(), [2, 18]);
        assert_eq!(mixed.cardinality(), 36);
        let mut previous = None;
        for i in 0..36 {
            let class = ok(mixed.indexed_class(&mut model, i));
            let cycle = ok(mixed.representative(&mut model, &class));
            assert_eq!(ok(mixed.project(&mut model, &cycle)), class);
            if let Some(before) = &previous {
                assert!(ok(eab::cohomology::compare(&mut model, before, &class)).is_lt());
            }
            previous = Some(class);
        }

        let (x, k) = objects(&mut model, 0, 2, 2);
        let group = ok(Group::build(&mut model, x, k, &g));
        let constant = ok(group.project(&mut model, &Series::singleton(0, matrix(0, vec![], 1))));
        assert_eq!(group.free_rank(), 1);
        assert_eq!(group.torsion(), [2, 2]);
        let t = ok(group.multiply_t(&mut model, &constant, &group));
        assert_ne!(t, Class::default());
        assert_eq!(ok(group.add(&mut model, &t, &t)), Class::default());
        let t2 = ok(group.multiply_t(&mut model, &t, &group));
        assert_ne!(t2, Class::default());
        assert_eq!(
            ok(group.multiply_t(&mut model, &t2, &group)),
            Class::default()
        );
    }

    fn toeplitz(hom: Hom<'_>, series: &Series) -> Cochain {
        let n = hom.order();
        let columns = hom.source.object().summands().len();
        let rows = hom.target.object().summands().len();
        let stride = columns * (n + 1);
        let mut entries = BTreeMap::new();
        for (distance, coefficient) in &series.coefficients {
            let grade = hom.coefficient(*distance);
            let base = ok(hom.base(&grade));
            for (&(slot, ref powers), layer) in coefficient
                .slots
                .iter()
                .flat_map(|entry| (0..=n - distance).map(move |layer| (entry, layer)))
            {
                let (row, column) = ok(base.coordinates(slot));
                let i = (n - layer - distance) * rows + row;
                let j = (n - layer) * columns + column;
                assert!(entries.insert(i * stride + j, powers.clone()).is_none());
            }
        }
        Cochain {
            slots: entries.into_iter().collect(),
        }
    }

    #[test]
    fn nonzero_formal_character_and_negative_degree_match_toeplitz_maps() {
        let mut model = Model::new();
        let base = Rc::new(ok(Twist::new(
            &mut model,
            [3].into(),
            vec![(1, 1), (0, 0)],
            Vec::new(),
        )));
        let jet_grade = ok(JetGrade::new("Base".into(), &base, 1, 2));
        let jet = ok(Deformation::new(
            &mut model,
            base,
            jet_grade,
            vec![Rc::new(matrix(1, vec![0], 1)), Rc::default()],
        ));
        let negative = grade("J", "J", -1, 1);
        let hom = ok(Hom::new(&jet, &jet, &negative));
        let f = Series::singleton(0, matrix(2, vec![0], 1));
        let d = ok(hom.differential(&mut model, &f));
        assert_eq!(
            d.coefficient(1).as_ref(),
            &ok(ordinary::identity(&mut model, jet.object()))
        );
        let next = ok(negative.next());
        let after = ok(Hom::new(&jet, &jet, &next));
        assert_eq!(ok(after.differential(&mut model, &d)), Series::default());

        let times_t = negative.times_t(1);
        let t_hom = ok(Hom::new(&jet, &jet, &times_t));
        let tf = ok(hom.multiply_t(&mut model, &f));
        assert_eq!(
            ok(t_hom.differential(&mut model, &tf)),
            ok(after.multiply_t(&mut model, &d))
        );
        assert_eq!(
            ok(t_hom.coefficient_grade(1)).twist,
            ok(hom.coefficient_grade(0)).twist
        );

        let full = ok(jet.materialize(&mut model));
        let full_grade = ordinary::Grade {
            source: "Full".into(),
            target: "Full".into(),
            degree: -1,
            twist: 1,
        };
        let full_hom = ok(BaseHom::new(&full, &full, &full_grade));
        assert_eq!(
            ok(full_hom.differential(&mut model, &toeplitz(hom, &f))),
            toeplitz(after, &d)
        );
        let full_next = ok(full_grade.next());
        let full_after = ok(BaseHom::new(&full, &full, &full_next));
        let formal_product = ok(compose(&mut model, (hom, &f), (after, &d)));
        let product_grade = ok(negative.compose(&next));
        let product_hom = ok(Hom::new(&jet, &jet, &product_grade));
        assert!(!formal_product.coefficients.is_empty());
        assert_eq!(
            ok(ordinary::compose(
                &mut model,
                (full_hom, &toeplitz(hom, &f)),
                (full_after, &toeplitz(after, &d))
            )),
            toeplitz(product_hom, &formal_product)
        );
        let other = ok(compose(&mut model, (after, &d), (hom, &f)));
        // Both Leibniz terms are nonzero. Their odd-degree signs cancel.
        assert_eq!(formal_product, other);
        assert_eq!(
            ok(compose(&mut model, (hom, &f), (hom, &f))),
            Series::default()
        );
    }

    #[test]
    fn formal_operations_allow_exact_wide_cancellation_and_large_unexpanded_objects() {
        let mut model = Model::new();
        let (x, k) = objects(&mut model, 0, i128::MAX, 1);
        let x_grade = grade("X", "X", 0, 0);
        let k_grade = grade("K", "K", 0, 0);
        let x_hom = ok(Hom::new(&x, &x, &x_grade));
        let k_hom = ok(Hom::new(&k, &k, &k_grade));
        let left = Series {
            coefficients: vec![
                (0, Rc::new(matrix(0, vec![], 1))),
                (1, Rc::new(matrix(0, vec![], i128::MAX))),
            ],
        };
        let right = Series {
            coefficients: vec![
                (0, Rc::new(matrix(0, vec![], 2))),
                (1, Rc::new(matrix(0, vec![], -i128::MAX))),
            ],
        };
        let product = ok(compose(&mut model, (x_hom, &left), (x_hom, &right)));
        assert_eq!(
            (scalar(&product, 0, 0), scalar(&product, 1, 0)),
            (2, i128::MAX)
        );
        let series = |a, b| Series {
            coefficients: vec![
                (0, Rc::new(matrix(0, vec![], a))),
                (1, Rc::new(matrix(0, vec![], b))),
            ],
        };
        let (a, b, c) = (series(1, 2), series(3, -1), series(2, 1));
        let ab = ok(compose(&mut model, (x_hom, &a), (x_hom, &b)));
        let bc = ok(compose(&mut model, (x_hom, &b), (x_hom, &c)));
        assert_eq!(
            ok(compose(&mut model, (x_hom, &ab), (x_hom, &c))),
            ok(compose(&mut model, (x_hom, &a), (x_hom, &bc))),
        );
        let ta = ok(x_hom.multiply_t(&mut model, &a));
        assert_eq!(
            ok(compose(&mut model, (x_hom, &ta), (x_hom, &b))),
            ok(x_hom.multiply_t(&mut model, &ab)),
        );
        let twice_id = ok(ok(identity(&mut model, &k)).scale(&mut model, 2));
        assert_eq!(
            ok(k_hom.differential(&mut model, &twice_id)),
            Series::default()
        );

        let (large, _) = objects(&mut model, 0, 0, 64);
        assert!(large.materialize(&mut model).is_err());
        let ordinary = ok(Group::build(
            &mut model,
            large.clone(),
            large.clone(),
            &x_grade,
        ));
        assert_eq!(ordinary.free_rank(), 65);
        assert!(ordinary.torsion().is_empty());
        assert!(Hom::new(&x, &large, &x_grade).is_err());
        assert!(x_hom.coefficient_grade(2).is_err());
        assert!(Series::from_coefficients(
            &mut model,
            x_hom,
            vec![(0, Rc::default()), (0, Rc::default())]
        )
        .is_err());
    }
}
