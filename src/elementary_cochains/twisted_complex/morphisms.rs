//! The signed mapping complex of two named twisted complexes.

pub(crate) mod external;
pub(crate) mod fiber;
pub(crate) mod morse;
pub(crate) mod perturbation;
pub(crate) mod morse_transfer;
pub(crate) mod deformation;
pub(crate) mod gauge;
pub(crate) mod toda;

use std::collections::BTreeMap;
use std::rc::Rc;

use super::super::{self as eab, check_storage, cup, sphere, Sum, Support};
use super::{parity, validate_support, Basis, Grade as TwistedGrade, Group as TwistedGroup, Twist};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::integer_smith::tracked::{Adjacent, Class, TrackedHomology};
use crate::model::{Model, MAX_SHOWN_BYTES};


const NAME: &str = "elementary abelian twisted mapping complex";

// Reuse the ordinary sparse cochain container. A matrix slot is flattened
// in row order using the number of source summands as the stride.
pub(crate) use super::Cochain;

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
                "{NAME} composition requires the first target to be the second source"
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

    pub(crate) fn action_grade(&self, input: &TwistedGrade) -> Result<TwistedGrade> {
        if self.source != input.name {
            return Err(Error::plain(format!(
                "{NAME} action requires a cochain of the source complex"
            )));
        }
        let degree = self
            .degree
            .checked_add(input.degree as i128)
            .ok_or_else(degree_error)?;
        if degree < 0 {
            return Err(Error::plain(format!(
                "{NAME} action has negative total cochain degree"
            )));
        }
        let degree = usize::try_from(degree).map_err(|_| degree_error())?;
        Ok(TwistedGrade {
            name: self.target.clone(),
            degree,
            twist: self.twist ^ input.twist,
        })
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Hom<'a> {
    source: &'a Twist,
    target: &'a Twist,
    grade: &'a Grade,
}

impl<'a> Hom<'a> {
    pub(crate) fn new(source: &'a Twist, target: &'a Twist, grade: &'a Grade) -> Result<Self> {
        if source.indices() != target.indices() {
            return Err(Error::plain(format!(
                "{NAME} requires identical variable labels"
            )));
        }
        source.check_twist(grade.twist)?;
        Ok(Self {
            source,
            target,
            grade,
        })
    }

    pub(crate) fn grade(self) -> &'a Grade {
        self.grade
    }

    fn width(self) -> usize {
        self.source.indices().len()
    }

    fn rows(self) -> usize {
        self.target.summands().len()
    }

    fn columns(self) -> usize {
        self.source.summands().len()
    }

    fn pair_cells(self) -> usize {
        if std::ptr::eq(self.source, self.target) {
            self.source.cells()
        } else {
            self.source.cells() + self.target.cells()
        }
    }

    fn slot(self, row: usize, column: usize) -> Result<usize> {
        if row >= self.rows() || column >= self.columns() {
            return Err(Error::plain(format!(
                "{NAME} entry ({row}, {column}) is outside its {} by {} matrix",
                self.rows(),
                self.columns()
            )));
        }
        Ok(row * self.columns() + column)
    }

    pub(crate) fn coordinates(self, slot: usize) -> Result<(usize, usize)> {
        let width = self.columns();
        if slot >= self.rows() * width {
            return Err(invalid("matrix slot is out of range"));
        }
        Ok((slot / width, slot % width))
    }

    pub(crate) fn entry_grade(self, row: usize, column: usize) -> Result<Option<eab::Grade>> {
        self.slot(row, column)?;
        let (source_shift, eta) = self.source.summands()[column];
        let (target_shift, theta) = self.target.summands()[row];
        let shift = source_shift as i128 - target_shift as i128;
        let degree = match self.grade.degree.checked_add(shift) {
            Some(degree) if degree < 0 => return Ok(None),
            Some(degree) => usize::try_from(degree).map_err(|_| intrinsic_error(row, column))?,
            None if self.grade.degree < 0 => return Ok(None),
            None => return Err(intrinsic_error(row, column)),
        };
        Ok(Some(eab::Grade {
            indices: self.source.indices().clone(),
            degree,
            twist: eta ^ theta ^ self.grade.twist,
        }))
    }

    pub(crate) fn required_entry(self, row: usize, column: usize) -> Result<eab::Grade> {
        self.entry_grade(row, column)?.ok_or_else(|| {
            Error::plain(format!(
                "{NAME} entry ({row}, {column}) has negative intrinsic degree"
            ))
        })
    }

    pub(crate) fn is_zero(self) -> bool {
        self.target.summands().iter().all(|&(r, _)| {
            self.source.summands().iter().all(|&(c, _)| {
                let threshold = r as i128 - c as i128;
                self.grade.degree < threshold
                    || (self.width() == 0 && self.grade.degree != threshold)
            })
        })
    }

    pub(crate) fn in_entry(
        self,
        model: &mut Model,
        row: usize,
        column: usize,
        grade: &eab::Grade,
        support: Support,
    ) -> Result<Cochain> {
        let required = self.required_entry(row, column)?;
        if grade != &required {
            return Err(Error::plain(format!(
                "{NAME} entry ({row}, {column}) requires EAbCochain({:?}, {}, {})",
                required.indices, required.degree, required.twist
            )));
        }
        check_storage(self.pair_cells() + eab::cells(&support))?;
        validate_support(model, grade, &support)?;
        Ok(Cochain::in_slot(self.slot(row, column)?, support))
    }

    pub(crate) fn entry(self, matrix: &Cochain, row: usize, column: usize) -> Result<Support> {
        self.required_entry(row, column)?;
        Ok(matrix.component(self.slot(row, column)?))
    }

    fn active<'b>(self, model: &mut Model, matrix: &'b Cochain) -> Result<Vec<Active<'b>>> {
        check_storage(self.pair_cells() + matrix.cells() + 8 * matrix.slots.len())?;
        let mut result = Vec::with_capacity(matrix.slots.len());
        let mut previous = None;
        for &(slot, ref terms) in &matrix.slots {
            if terms.is_empty() || previous.is_some_and(|last| last >= slot) {
                return Err(invalid("matrix entry support is not normalized"));
            }
            let (row, column) = self.coordinates(slot)?;
            let grade = self.required_entry(row, column)?;
            validate_support(model, &grade, terms)?;
            model.spend(1)?;
            result.push(Active {
                row,
                column,
                grade,
                terms,
            });
            previous = Some(slot);
        }
        Ok(result)
    }

    pub(crate) fn differential(self, model: &mut Model, matrix: &Cochain) -> Result<Cochain> {
        self.differential_retained(model, matrix, 0)
    }

    pub(super) fn differential_retained(
        self,
        model: &mut Model,
        matrix: &Cochain,
        retained: usize,
    ) -> Result<Cochain> {
        let retained = retained + self.pair_cells() + matrix.cells();
        let mut sums = Accumulators::new(retained)?;
        self.accumulate_differential(model, matrix, &mut sums)?;
        sums.finish(model)
    }

    pub(super) fn differential_equals_difference(
        self,
        model: &mut Model,
        matrix: &Cochain,
        (left, right): (&Cochain, &Cochain),
        retained: usize,
    ) -> Result<bool> {
        let next = self.grade.next()?;
        let output = Hom::new(self.source, self.target, &next)?;
        let retained = retained
            + self.pair_cells()
            + matrix.cells()
            + left.cells()
            + right.cells()
            + 8 * (left.slots.len() + right.slots.len());
        let mut sums = Accumulators::new(retained)?;
        self.accumulate_differential(model, matrix, &mut sums)?;
        for (cochain, negative) in [(left, true), (right, false)] {
            for entry in output.active(model, cochain)? {
                let slot = output.slot(entry.row, entry.column)?;
                sums.add_support(model, slot, entry.terms, negative)?;
            }
        }
        Ok(sums.sums.is_empty())
    }

    fn accumulate_differential(
        self,
        model: &mut Model,
        matrix: &Cochain,
        sums: &mut Accumulators,
    ) -> Result<()> {
        let next = self.grade.next()?;
        let output = Hom::new(self.source, self.target, &next)?;
        let active_cells = 8 * matrix.slots.len();
        check_storage(sums.retained + sums.cells + active_cells)?;
        sums.retained += active_cells;
        for f in self.active(model, matrix)? {
            let Active {
                row,
                column,
                grade,
                terms,
            } = f;
            let (shift, _) = self.target.summands()[row];
            let slot = self.slot(row, column)?;
            model.spend(1 + row + self.columns() - column - 1)?;
            if grade.next()? != output.required_entry(row, column)? {
                return Err(invalid("intrinsic differential grade"));
            }
            sums.update(slot, |sum| {
                sphere::accumulate_d(model, &grade, terms, parity(shift), sum)
            })?;
            for i in 0..row {
                if let Some(b) = self.target.entry(i, row) {
                    sums.cup(
                        model,
                        output.slot(i, column)?,
                        &output.required_entry(i, column)?,
                        (&b.grade, &b.cochain),
                        (&grade, terms),
                        false,
                    )?;
                }
            }
            for j in column + 1..self.columns() {
                if let Some(a) = self.source.entry(column, j) {
                    sums.cup(
                        model,
                        output.slot(row, j)?,
                        &output.required_entry(row, j)?,
                        (&grade, terms),
                        (&a.grade, &a.cochain),
                        self.grade.degree & 1 == 0,
                    )?;
                }
            }
        }
        sums.retained -= active_cells;
        Ok(())
    }

    pub(crate) fn act(
        self,
        model: &mut Model,
        matrix: &Cochain,
        input: &TwistedGrade,
        value: &super::Cochain,
    ) -> Result<super::Cochain> {
        self.act_retained(model, matrix, input, value, 0)
    }

    pub(super) fn act_retained(
        self,
        model: &mut Model,
        matrix: &Cochain,
        input: &TwistedGrade,
        value: &super::Cochain,
        retained: usize,
    ) -> Result<super::Cochain> {
        let result = self.grade.action_grade(input)?;
        self.source.check_twist(input.twist)?;
        let retained =
            retained + self.pair_cells() + matrix.cells() + value.cells() + 8 * matrix.slots.len();
        let mut sums = Accumulators::new(retained)?;
        let mut previous = None;
        for (slot, support) in &value.slots {
            if support.is_empty() || previous.is_some_and(|p| p >= *slot) {
                return Err(invalid("source cochain support is not normalized"));
            }
            let grade = self
                .source
                .required_component(input.degree, input.twist, *slot)?;
            validate_support(model, &grade, support)?;
            previous = Some(*slot);
        }
        for f in self.active(model, matrix)? {
            model.spend(1 + value.slots.len().max(1).ilog2() as usize)?;
            if let Ok(index) = value
                .slots
                .binary_search_by_key(&f.column, |(slot, _)| *slot)
            {
                let grade = self
                    .source
                    .required_component(input.degree, input.twist, f.column)?;
                let expected =
                    self.target
                        .required_component(result.degree, result.twist, f.row)?;
                sums.cup(
                    model,
                    f.row,
                    &expected,
                    (&f.grade, f.terms),
                    (&grade, &value.slots[index].1),
                    false,
                )?;
            }
        }
        sums.finish(model)
    }
}

struct Active<'a> {
    row: usize,
    column: usize,
    grade: eab::Grade,
    terms: &'a Support,
}

pub(crate) fn identity(model: &mut Model, object: &Twist) -> Result<Cochain> {
    let width = object.indices().len();
    let count = object.summands().len();
    check_storage(object.cells() + (5 + width) * count)?;
    model.spend(1 + width + count)?;
    let unit: Support = [(vec![0; width].into(), 1)].into();
    Ok(Cochain {
        slots: (0..count).map(|i| (i * count + i, unit.clone())).collect(),
    })
}

pub(crate) fn compose(
    model: &mut Model,
    (first, f): (Hom<'_>, &Cochain),
    (then, g): (Hom<'_>, &Cochain),
) -> Result<Cochain> {
    compose_retained(model, (first, f), (then, g), 0)
}

fn compose_retained(
    model: &mut Model,
    (first, f): (Hom<'_>, &Cochain),
    (then, g): (Hom<'_>, &Cochain),
    retained: usize,
) -> Result<Cochain> {
    let grade = first.grade().compose(then.grade())?;
    let output = Hom::new(first.source, then.target, &grade)?;
    let extra_target =
        if std::ptr::eq(then.target, first.source) || std::ptr::eq(then.target, first.target) {
            0
        } else {
            then.target.cells()
        };
    let retained = retained + first.pair_cells() + extra_target + f.cells() + g.cells();
    let mut sums = Accumulators::new(retained)?;
    accumulate_composition(model, &mut sums, output, (first, f), (then, g), false)?;
    sums.finish(model)
}

fn accumulate_composition(
    model: &mut Model,
    sums: &mut Accumulators,
    output: Hom<'_>,
    (first, f): (Hom<'_>, &Cochain),
    (then, g): (Hom<'_>, &Cochain),
    negative: bool,
) -> Result<()> {
    if !std::ptr::eq(first.target, then.source) {
        return Err(invalid(
            "composition requires the same declared middle object",
        ));
    }
    if first.grade().compose(then.grade())? != *output.grade()
        || !std::ptr::eq(first.source, output.source)
        || !std::ptr::eq(then.target, output.target)
    {
        return Err(invalid("incompatible output composition grade"));
    }
    let active_cells = 8 * (f.slots.len() + g.slots.len());
    check_storage(sums.retained + sums.cells + active_cells)?;
    sums.retained += active_cells;
    let left = first.active(model, f)?;
    for b in then.active(model, g)? {
        model.spend(1 + 2 * left.len().max(1).ilog2() as usize)?;
        let lo = left.partition_point(|a| a.row < b.column);
        let hi = left.partition_point(|a| a.row <= b.column);
        for a in &left[lo..hi] {
            let expected = output.required_entry(b.row, a.column)?;
            sums.cup(
                model,
                output.slot(b.row, a.column)?,
                &expected,
                (&b.grade, b.terms),
                (&a.grade, a.terms),
                negative,
            )?;
        }
    }
    sums.retained -= active_cells;
    Ok(())
}

// Store each sum at wide precision until every matrix path has contributed.
// The live size is shared across all entries rather than capped per entry.
struct Accumulators {
    sums: BTreeMap<usize, Sum<10>>,
    retained: usize,
    cells: usize,
}

impl Accumulators {
    fn new(retained: usize) -> Result<Self> {
        check_storage(retained)?;
        Ok(Self {
            sums: BTreeMap::new(),
            retained,
            cells: 0,
        })
    }

    fn update(
        &mut self,
        slot: usize,
        update: impl FnOnce(&mut Sum<10>) -> Result<()>,
    ) -> Result<()> {
        const ENTRY: usize = 12;
        let sum = match self.sums.entry(slot) {
            std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
            std::collections::btree_map::Entry::Vacant(entry) => {
                self.cells += ENTRY;
                check_storage(self.retained + self.cells)?;
                entry.insert(Sum::new(0)?)
            }
        };
        self.cells -= sum.cells;
        sum.retained = self.retained + self.cells;
        update(sum)?;
        self.cells += sum.cells;
        if sum.terms.is_empty() {
            self.sums.remove(&slot);
            self.cells -= ENTRY;
        }
        Ok(())
    }

    fn add_support(
        &mut self,
        model: &mut Model,
        slot: usize,
        terms: &Support,
        negative: bool,
    ) -> Result<()> {
        self.update(slot, |sum| {
            for (powers, coefficient) in terms.iter() {
                let coefficient = crate::rv_qp_quad::Wide::from_i128(*coefficient);
                let signed = if negative {
                    coefficient.negate()
                } else {
                    coefficient
                };
                sum.insert(model, powers.clone(), signed)?;
            }
            Ok(())
        })
    }

    fn cup(
        &mut self,
        model: &mut Model,
        slot: usize,
        expected: &eab::Grade,
        left: (&eab::Grade, &Support),
        right: (&eab::Grade, &Support),
        negative: bool,
    ) -> Result<()> {
        if cup::grade(left.0, right.0)? != *expected {
            return Err(invalid("matrix cup product has the wrong degree or twist"));
        }
        model.spend(1 + self.sums.len().max(1).ilog2() as usize)?;
        self.update(slot, |sum| {
            cup::accumulate(model, sum, (left.0, left.1), (right.0, right.1), negative)
        })
    }

    fn finish(self, model: &mut Model) -> Result<Cochain> {
        let mut result = Cochain::default();
        let mut retained = self.retained + self.cells;
        for (slot, sum) in self.sums {
            let terms = sum.finish(model)?;
            retained += 2 + eab::cells(&terms);
            check_storage(retained)?;
            result.slots.push((slot, terms));
        }
        Ok(result)
    }
}

pub(super) fn signed_sum_is_zero(
    model: &mut Model,
    terms: &[(&Cochain, bool)],
    retained: usize,
) -> Result<bool> {
    let retained = retained + terms.iter().map(|(chain, _)| chain.cells()).sum::<usize>();
    let mut sums = Accumulators::new(retained)?;
    for &(chain, negative) in terms {
        for (slot, support) in &chain.slots {
            sums.add_support(model, *slot, support, negative)?;
        }
    }
    Ok(sums.sums.is_empty())
}

fn basis(model: &mut Model, hom: Hom<'_>, retained: &mut usize, frame: usize) -> Result<Basis> {
    let count = hom.rows() * hom.columns();
    *retained += 4 * count;
    check_storage(*retained)?;
    model.spend(1 + count)?;
    let mut result = Basis {
        components: Vec::with_capacity(count),
        ends: Vec::with_capacity(count),
    };
    let width = hom.width();
    let cost = 1 + width + frame;
    let mut end = 0;
    for row in 0..hom.rows() {
        for column in 0..hom.columns() {
            let (r, _) = hom.target.summands()[row];
            let (c, _) = hom.source.summands()[column];
            let grade = if width == 0 && hom.grade.degree != r as i128 - c as i128 {
                None
            } else {
                hom.entry_grade(row, column)?
            };
            let terms = match grade {
                None => Vec::new(),
                Some(grade) => eab::basis(
                    model,
                    width,
                    grade.degree,
                    (MAX_PIVOT_CELLS - *retained) / cost,
                )?,
            };
            *retained += cost * terms.len();
            end += terms.len();
            result.components.push(terms);
            result.ends.push(end);
        }
    }
    Ok(result)
}

pub(crate) struct Group {
    source: Rc<Twist>,
    target: Rc<Twist>,
    grade: Grade,
    previous: Basis,
    current: Basis,
    smith: TrackedHomology,
}

impl Group {
    pub(crate) fn build(
        model: &mut Model,
        source: Rc<Twist>,
        target: Rc<Twist>,
        grade: &Grade,
    ) -> Result<Self> {
        Self::build_with_retained(model, source, target, grade, 0)
    }

    pub(crate) fn build_with_retained(
        model: &mut Model,
        source: Rc<Twist>,
        target: Rc<Twist>,
        grade: &Grade,
        retained: usize,
    ) -> Result<Self> {
        let hom = Hom::new(&source, &target, grade)?;
        let retained = retained + hom.pair_cells();
        let mut preflight = retained;
        let current = basis(model, hom, &mut preflight, 21)?;
        let next = if let Ok(grade) = grade.next() {
            basis(
                model,
                Hom::new(&source, &target, &grade)?,
                &mut preflight,
                3,
            )?
        } else if current.len() == 0 && hom.is_zero() {
            // At i128::MAX a rank-zero or empty rectangle already vanishes.
            Basis::default()
        } else {
            return Err(degree_error());
        };
        let previous_grade = grade.previous().ok();
        let previous_hom = previous_grade
            .as_ref()
            .map(|g| Hom::new(&source, &target, g))
            .transpose()?;
        let previous = match previous_hom {
            Some(hom) => basis(model, hom, &mut preflight, 12)?,
            None => Basis::default(),
        };
        let bases = [next.len(), current.len(), previous.len()];
        let live = retained
            + [&next, &current, &previous]
                .iter()
                .map(|b| b.cells(hom.width()))
                .sum::<usize>();
        let smith = TrackedHomology::build(model, bases, live, NAME, |model, side, index| {
            let (from, to, operation) = match side {
                Adjacent::Outgoing => (&current, &next, hom),
                Adjacent::Incoming => (&previous, &current, previous_hom.ok_or_else(degree_error)?),
            };
            let (slot, term) = from.term(index)?;
            let value = Cochain::in_slot(slot, [(term.clone(), 1)].into());
            let delta = operation.differential_retained(model, &value, live)?;
            to.coordinates(model, &delta, live)
        })?;
        Ok(Self {
            source,
            target,
            grade: grade.clone(),
            previous,
            current,
            smith,
        })
    }

    pub(crate) fn grade(&self) -> &Grade {
        &self.grade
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

    pub(crate) fn add(&self, model: &mut Model, left: &Class, right: &Class) -> Result<Class> {
        self.smith.add_classes(model, left, right)
    }

    pub(crate) fn negate(&self, model: &mut Model, class: &Class) -> Result<Class> {
        self.smith.negate_class(model, class)
    }

    pub(crate) fn project(&self, model: &mut Model, matrix: &Cochain) -> Result<Class> {
        self.project_difference(model, matrix, &Cochain::default(), 0)
    }

    pub(crate) fn project_difference(
        &self,
        model: &mut Model,
        left: &Cochain,
        right: &Cochain,
        retained: usize,
    ) -> Result<Class> {
        let retained = self.cells() + retained + left.cells() + right.cells();
        let left = self.current.coordinates(model, left, retained)?;
        let right = self
            .current
            .coordinates(model, right, retained + 6 * left.len())?;
        self.smith.quotient_difference(model, &left, &right)
    }

    pub(crate) fn differential(&self, model: &mut Model, matrix: &Cochain) -> Result<Cochain> {
        if matrix.slots.is_empty() && self.hom().is_zero() {
            return Ok(Cochain::default());
        }
        self.hom()
            .differential_retained(model, matrix, self.cells())
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Cochain> {
        let coordinates = self.smith.representative(model, class)?;
        let value = self
            .current
            .cochain(model, &coordinates, self.cells(), self.hom().width())?;
        if !self.differential(model, &value)?.slots.is_empty()
            || self.project(model, &value)? != *class
        {
            return Err(invalid("Smith representative did not verify"));
        }
        Ok(value)
    }

    pub(crate) fn primitive(&self, model: &mut Model, boundary: &Cochain) -> Result<Cochain> {
        self.primitive_difference(model, boundary, &Cochain::default(), 0)
    }

    pub(crate) fn primitive_difference(
        &self,
        model: &mut Model,
        left: &Cochain,
        right: &Cochain,
        retained: usize,
    ) -> Result<Cochain> {
        let previous = self.grade.previous()?;
        let retained = self.cells() + retained + left.cells() + right.cells();
        let left_coordinates = self.current.coordinates(model, left, retained)?;
        let right_coordinates =
            self.current
                .coordinates(model, right, retained + 6 * left_coordinates.len())?;
        check_storage(retained + 6 * (left_coordinates.len() + right_coordinates.len()))?;
        let lift = self
            .smith
            .primitive_difference(model, &left_coordinates, &right_coordinates)?;
        let value = self
            .previous
            .cochain(model, &lift, retained, self.hom().width())?;
        let hom = Hom::new(&self.source, &self.target, &previous)?;
        if !hom.differential_equals_difference(model, &value, (left, right), retained)? {
            return Err(invalid("mapping primitive did not verify"));
        }
        Ok(value)
    }
}

pub(crate) fn compose_classes(
    model: &mut Model,
    (first, left): (&Group, &Class),
    (then, right): (&Group, &Class),
    output: &Group,
) -> Result<Class> {
    if first.grade().compose(then.grade())? != *output.grade()
        || !std::ptr::eq(first.source.as_ref(), output.source.as_ref())
        || !std::ptr::eq(then.target.as_ref(), output.target.as_ref())
    {
        return Err(invalid("incompatible output mapping group"));
    }
    let mut retained = first.cells();
    if !std::ptr::eq(then, first) {
        retained += then.cells();
    }
    if !std::ptr::eq(output, first) && !std::ptr::eq(output, then) {
        retained += output.cells();
    }
    check_storage(retained)?;
    let f = first.representative(model, left)?;
    let g = then.representative(model, right)?;
    let matrix = compose_retained(model, (first.hom(), &f), (then.hom(), &g), retained)?;
    output.project(model, &matrix)
}

pub(crate) fn act_on_classes(
    model: &mut Model,
    (map, map_class): (&Group, &Class),
    (source, source_grade, class): (&TwistedGroup, &TwistedGrade, &Class),
    target: &TwistedGroup,
) -> Result<Class> {
    let expected = map.grade().action_grade(source_grade)?;
    if (source.degree, source.alpha) != (source_grade.degree, source_grade.twist)
        || (target.degree, target.alpha) != (expected.degree, expected.twist)
        || !Rc::ptr_eq(&source.complex, &map.source)
        || !Rc::ptr_eq(&target.complex, &map.target)
    {
        return Err(invalid("incompatible groups for the induced action"));
    }
    let retained = map.cells()
        + source.cells()
        + if std::ptr::eq(source, target) {
            0
        } else {
            target.cells()
        };
    check_storage(retained)?;
    let f = map.representative(model, map_class)?;
    let value = source.representative(model, class)?;
    let image = map
        .hom()
        .act_retained(model, &f, source_grade, &value, retained)?;
    check_storage(retained + f.cells() + value.cells() + image.cells())?;
    target.project(model, &image)
}

fn intrinsic_error(row: usize, column: usize) -> Error {
    Error::plain(format!(
        "{NAME} entry ({row}, {column}) intrinsic degree is out of range"
    ))
}

fn degree_error() -> Error {
    Error::plain(format!("{NAME} total degree is out of range"))
}

fn invalid(identity: &str) -> Error {
    Error::plain(format!("{NAME}: {identity}"))
}

#[cfg(test)]
mod tests {
    use super::super::Entry;
    use super::*;
    use crate::q_koszul::Indices;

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

    fn two(model: &mut Model, labels: Indices, value: i128) -> Rc<Twist> {
        let grade = ok(eab::Grade::new(labels.clone(), 0, 0));
        let term = ok(eab::literal(model, &grade, vec![0; labels.len()], value));
        Rc::new(ok(Twist::new(
            model,
            labels,
            vec![(1, 0), (0, 0)],
            vec![Entry {
                row: 0,
                column: 1,
                grade,
                cochain: term,
            }],
        )))
    }

    fn entry(model: &mut Model, hom: Hom<'_>, row: usize, column: usize, a: i128) -> Cochain {
        let grade = ok(hom.required_entry(row, column));
        let mut term = vec![0; grade.width()];
        if let Some(power) = term.first_mut() {
            *power = grade.degree;
        }
        let term = ok(eab::literal(model, &grade, term, a));
        ok(hom.in_entry(model, row, column, &grade, term))
    }

    #[test]
    fn cyclic_two_term_mapping_groups_in_all_small_signed_degrees() {
        let mut model = Model::new();
        let objects: Vec<_> = (2..=6).map(|m| two(&mut model, [].into(), m)).collect();
        for (i, source) in objects.iter().enumerate() {
            for (j, target) in objects.iter().enumerate() {
                let mut a = (i + 2) as i128;
                let mut b = (j + 2) as i128;
                while b != 0 {
                    (a, b) = (b, a % b);
                }
                for degree in -2..=3 {
                    let grade = grade("C", "D", degree, 0);
                    let group = ok(Group::build(
                        &mut model,
                        source.clone(),
                        target.clone(),
                        &grade,
                    ));
                    let expected = if a > 1 && matches!(degree, 0 | 1) {
                        vec![a]
                    } else {
                        vec![]
                    };
                    assert_eq!(group.free_rank(), 0);
                    assert_eq!(group.torsion(), expected);
                }
            }
        }
    }

    #[test]
    fn nonzero_homotopy_kills_six_units_and_ext_one_acts_trivially() {
        let mut model = Model::new();
        let k = two(&mut model, [].into(), 6);
        let zero = grade("K", "K", 0, 0);
        let negative = ok(zero.previous());
        let negative = ok(Hom::new(&k, &k, &negative));
        let h = entry(&mut model, negative, 1, 0, 1);
        assert!(!h.slots.is_empty());
        let one = ok(identity(&mut model, &k));
        let six = ok(one.scale(&mut model, 6));
        assert_eq!(ok(negative.differential(&mut model, &h)), six);
        let h0 = ok(Group::build(&mut model, k.clone(), k.clone(), &zero));
        assert_eq!(ok(h0.primitive(&mut model, &six)), h);
        let h1 = ok(Group::build(
            &mut model,
            k.clone(),
            k.clone(),
            &ok(zero.next()),
        ));
        let generator = ok(h1.generator(0));
        let map = ok(h1.representative(&mut model, &generator));
        assert!(h1.primitive(&mut model, &map).is_err());
        let unit = ok(h0.project(&mut model, &one));
        assert_eq!(
            ok(compose_classes(
                &mut model,
                (&h1, &generator),
                (&h0, &unit),
                &h1
            )),
            generator
        );
        assert_eq!(
            ok(compose_classes(
                &mut model,
                (&h0, &unit),
                (&h1, &generator),
                &h1
            )),
            generator
        );
        let base = ok(TwistedGroup::build(&mut model, k.clone(), 1, 0));
        let next = ok(TwistedGroup::build(&mut model, k.clone(), 2, 0));
        let base_grade = TwistedGrade {
            name: "K".into(),
            degree: 1,
            twist: 0,
        };
        let class = ok(base.generator(0));
        assert_eq!(
            ok(act_on_classes(
                &mut model,
                (&h0, &unit),
                (&base, &base_grade, &class),
                &base
            )),
            class
        );
        assert_eq!(
            ok(act_on_classes(
                &mut model,
                (&h1, &generator),
                (&base, &base_grade, &class),
                &next
            )),
            Class::default()
        );
    }

    #[test]
    fn signed_composition_and_action_satisfy_both_leibniz_rules() {
        let mut model = Model::new();
        let k = two(&mut model, [3].into(), 2);
        let f_grade = grade("K", "K", 1, 1);
        let g_grade = grade("K", "K", -1, 1);
        let f = ok(Hom::new(&k, &k, &f_grade));
        let g = ok(Hom::new(&k, &k, &g_grade));
        let a1 = entry(&mut model, f, 0, 0, 1);
        let a2 = entry(&mut model, f, 1, 1, 1);
        let a = ok(a1.add(&mut model, &a2));
        let b = entry(&mut model, g, 1, 0, 1);
        let df = ok(f.differential(&mut model, &a));
        let dg = ok(g.differential(&mut model, &b));
        assert!(!df.slots.is_empty() && !dg.slots.is_empty());
        let df_grade = ok(f_grade.next());
        let df_hom = ok(Hom::new(&k, &k, &df_grade));
        let dg_grade = ok(g_grade.next());
        let dg_hom = ok(Hom::new(&k, &k, &dg_grade));
        assert!(ok(df_hom.differential(&mut model, &df)).slots.is_empty());
        assert!(ok(dg_hom.differential(&mut model, &dg)).slots.is_empty());
        let fg_grade = ok(f_grade.compose(&g_grade));
        let fg_hom = ok(Hom::new(&k, &k, &fg_grade));
        let product = ok(compose(&mut model, (f, &a), (g, &b)));
        let dp = ok(fg_hom.differential(&mut model, &product));
        let first = ok(compose(&mut model, (f, &a), (dg_hom, &dg)));
        let second = ok(compose(&mut model, (df_hom, &df), (g, &b)));
        let second = ok(second.scale(&mut model, -1));
        assert_eq!(dp, ok(first.add(&mut model, &second)));
        let id_grade = grade("K", "K", 0, 0);
        let id = ok(identity(&mut model, &k));
        let ids = ok(Hom::new(&k, &k, &id_grade));
        assert_eq!(ok(compose(&mut model, (f, &a), (ids, &id))), a);
        assert_eq!(ok(compose(&mut model, (ids, &id), (g, &b))), b);
        let gf_grade = ok(g_grade.compose(&f_grade));
        let gf_hom = ok(Hom::new(&k, &k, &gf_grade));
        let other = ok(compose(&mut model, (g, &b), (f, &a)));
        assert_ne!(other, product);
        assert_eq!(
            ok(compose(&mut model, (fg_hom, &product), (f, &a))),
            ok(compose(&mut model, (f, &a), (gf_hom, &other)))
        );
        let input = TwistedGrade {
            name: "K".into(),
            degree: 1,
            twist: 0,
        };
        let x: Support = [([1].into(), 1)].into();
        let vector = Cochain::in_slot(1, x);
        let image = ok(f.act(&mut model, &a, &input, &vector));
        let out = ok(f_grade.action_grade(&input));
        let lhs = ok(k.differential(&mut model, out.degree, out.twist, &image));
        let dx = ok(k.differential(&mut model, input.degree, input.twist, &vector));
        let first = ok(df_hom.act(&mut model, &df, &input, &vector));
        let right = ok(f.act(&mut model, &a, &ok(input.next()), &dx));
        let right = ok(right.scale(&mut model, -1));
        assert_eq!(lhs, ok(first.add(&mut model, &right)));
    }

    #[test]
    fn actual_twisted_cup_and_wide_matrix_cancellation() {
        let mut model = Model::new();
        let axes = [3].into();
        let l = ok(Twist::layout(axes, vec![(0, 0)]));
        let f = grade("L", "L", 1, 1);
        let f = ok(Hom::new(&l, &l, &f));
        let x = entry(&mut model, f, 0, 0, -1);
        let cup = ok(compose(&mut model, (f, &x), (f, &x)));
        let actual = grade("L", "L", 2, 0);
        assert_eq!(
            ok(ok(Hom::new(&l, &l, &actual)).entry(&cup, 0, 0)).as_ref(),
            &[([2].into(), 1)]
        );

        let one = Rc::new(ok(Twist::layout([].into(), vec![(0, 0)])));
        let two = ok(Twist::layout([].into(), vec![(0, 0), (0, 0)]));
        let first = grade("U", "V", 0, 0);
        let first = ok(Hom::new(&one, &two, &first));
        let then = grade("V", "U", 0, 0);
        let then = ok(Hom::new(&two, &one, &then));
        let a1 = entry(&mut model, first, 0, 0, i128::MAX);
        let a2 = entry(&mut model, first, 1, 0, i128::MAX);
        let a = ok(a1.add(&mut model, &a2));
        let b1 = entry(&mut model, then, 0, 0, i128::MAX);
        let b2 = entry(&mut model, then, 0, 1, -i128::MAX + 1);
        let b = ok(b1.add(&mut model, &b2));
        let positive = ok(compose(&mut model, (first, &a), (then, &b)));
        assert_eq!(positive.slots[0].1[0].1, i128::MAX);
        assert!(compose(&mut model, (first, &a), (then, &b1)).is_err());
        let wide = grade("U", "U", i128::MAX, 0);
        assert!(wide.next().is_err());
        assert!(ok(Hom::new(&one, &one, &wide)).entry_grade(0, 0).is_err());
        for extreme in [i128::MIN, i128::MAX] {
            let grade = grade("U", "U", extreme, 0);
            let group = ok(Group::build(&mut model, one.clone(), one.clone(), &grade));
            assert_eq!(group.cardinality(), 1);
            assert!(ok(group.representative(&mut model, &Class::default()))
                .slots
                .is_empty());
        }
        let bad = grade("U", "L", 0, 0);
        assert!(Hom::new(&one, &l, &bad).is_err());
        assert!(wide.compose(&ok(grade("U", "U", 0, 0).next())).is_err());
    }
}
