//! Finite upper-triangular twisted complexes in the signed periodic resolution.

use std::cmp::Ordering;

pub(crate) mod external;
pub(crate) mod morphisms;
use std::collections::BTreeMap;
use std::rc::Rc;

use super::{self as eab, check_storage, degree_error, Sum, Support};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::integer_smith::tracked::{Adjacent, Class, TrackedHomology};
use crate::integer_smith::Vector;
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::q_koszul::Indices;
use crate::rv_poly::Monomial;
use crate::rv_qp_quad::Wide;

pub(crate) mod filtration;

const NAME: &str = "elementary abelian twisted complex";
pub(crate) const MAX_SUMMANDS: usize = 64;
pub(crate) const MAX_ENTRIES: usize = MAX_SUMMANDS * (MAX_SUMMANDS - 1) / 2;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) name: Rc<str>,
    pub(crate) degree: usize,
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
        let degree = previous_degree(self.degree)?;
        Ok(Self {
            degree,
            ..self.clone()
        })
    }
}

pub(crate) struct Entry {
    pub(crate) row: usize,
    pub(crate) column: usize,
    pub(crate) grade: eab::Grade,
    pub(crate) cochain: Support,
}

pub(crate) struct Twist {
    indices: Indices,
    summands: Vec<(usize, usize)>,
    entries: BTreeMap<(usize, usize), Entry>,
    cells: usize,
}

impl Twist {
    pub(crate) fn layout(indices: Indices, summands: Vec<(usize, usize)>) -> Result<Self> {
        if summands.len() > MAX_SUMMANDS {
            return Err(Error::plain(format!(
                "{NAME} allows at most {MAX_SUMMANDS} summands"
            )));
        }
        eab::check_mask(indices.len(), 0)?;
        for (slot, &(_, mask)) in summands.iter().enumerate() {
            eab::check_mask(indices.len(), mask).map_err(|error| {
                Error::plain(format!(
                    "{NAME} summand {slot} has invalid character. {}",
                    error.message
                ))
            })?;
        }
        Ok(Self {
            cells: 1 + indices.len() + 2 * summands.len(),
            indices,
            summands,
            entries: BTreeMap::new(),
        })
    }

    #[allow(dead_code)]
    pub(crate) fn new(
        model: &mut Model,
        indices: Indices,
        summands: Vec<(usize, usize)>,
        entries: Vec<Entry>,
    ) -> Result<Self> {
        Self::layout(indices, summands)?.with_entries(model, entries)
    }

    pub(crate) fn with_entries(self, model: &mut Model, entries: Vec<Entry>) -> Result<Self> {
        self.with_entries_retained(model, entries, 0)
    }

    fn with_entries_retained(
        mut self,
        model: &mut Model,
        entries: Vec<Entry>,
        retained: usize,
    ) -> Result<Self> {
        let contents = entries
            .iter()
            .map(|entry| eab::cells(&entry.cochain))
            .sum::<usize>();
        check_storage(retained + self.cells + 8 * entries.len() + contents)?;
        if entries.len() > MAX_ENTRIES {
            return Err(Error::plain(format!(
                "{NAME} allows at most {MAX_ENTRIES} entries"
            )));
        }
        model.spend(self.cells + entries.len())?;
        for entry in entries {
            let expected = self.entry_grade(entry.row, entry.column)?;
            if entry.grade != expected {
                return Err(Error::plain(format!(
                    "twisted entry ({}, {}) requires EAbCochain({:?}, {}, {})",
                    entry.row, entry.column, expected.indices, expected.degree, expected.twist
                )));
            }
            validate_support(model, &entry.grade, &entry.cochain)?;
            let key = (entry.row, entry.column);
            self.cells += 8 + eab::cells(&entry.cochain);
            if self.entries.insert(key, entry).is_some() {
                return Err(Error::plain(format!(
                    "repeated twisted entry ({}, {})",
                    key.0, key.1
                )));
            }
        }
        self.entries.retain(|_, entry| !entry.cochain.is_empty());
        self.verify_curvature(model, retained)?;
        Ok(self)
    }

    pub(crate) fn indices(&self) -> &Indices {
        &self.indices
    }

    pub(crate) fn summands(&self) -> &[(usize, usize)] {
        &self.summands
    }

    #[allow(dead_code)]
    pub(crate) fn entries(&self) -> impl Iterator<Item = &Entry> {
        self.entries.values()
    }

    pub(crate) fn entry(&self, row: usize, column: usize) -> Option<&Entry> {
        self.entries.get(&(row, column))
    }

    pub(crate) fn cells(&self) -> usize {
        self.cells
    }

    pub(crate) fn check_twist(&self, alpha: usize) -> Result<()> {
        eab::check_mask(self.indices.len(), alpha)
    }

    pub(crate) fn is_zero(&self, degree: usize) -> bool {
        self.summands
            .iter()
            .all(|&(shift, _)| shift > degree || (self.indices.is_empty() && shift != degree))
    }

    fn summand(&self, slot: usize) -> Result<(usize, usize)> {
        self.summands.get(slot).copied().ok_or_else(|| {
            Error::plain(format!(
                "{NAME} summand {slot} is outside 0..{}",
                self.summands.len()
            ))
        })
    }

    pub(crate) fn entry_grade(&self, row: usize, column: usize) -> Result<eab::Grade> {
        let (r, eta) = self.summand(row)?;
        let (c, theta) = self.summand(column)?;
        if row >= column {
            return Err(Error::plain(format!(
                "twisted entry ({row}, {column}) must have row less than column"
            )));
        }
        let degree = match c.checked_sub(r) {
            Some(gap) => gap.checked_add(1).ok_or_else(degree_error)?,
            None if r - c == 1 => 0,
            None => {
                return Err(Error::plain(format!(
                    "twisted entry ({row}, {column}) has negative cochain degree"
                )))
            }
        };
        Ok(eab::Grade {
            indices: self.indices.clone(),
            degree,
            twist: eta ^ theta,
        })
    }

    pub(crate) fn component_grade(
        &self,
        degree: usize,
        alpha: usize,
        slot: usize,
    ) -> Result<Option<eab::Grade>> {
        self.check_twist(alpha)?;
        let (shift, eta) = self.summand(slot)?;
        Ok(degree.checked_sub(shift).map(|degree| eab::Grade {
            indices: self.indices.clone(),
            degree,
            twist: alpha ^ eta,
        }))
    }

    pub(crate) fn required_component(
        &self,
        degree: usize,
        alpha: usize,
        slot: usize,
    ) -> Result<eab::Grade> {
        self.component_grade(degree, alpha, slot)?.ok_or_else(|| {
            Error::plain(format!(
                "{NAME} summand {slot} has negative internal degree"
            ))
        })
    }

    fn verify_curvature(&self, model: &mut Model, retained: usize) -> Result<()> {
        // Scan every upper-triangular position, even if the direct entry
        // is absent. Products through intermediate slots can still survive.
        let n = self.summands.len();
        for row in 0..n {
            for col in row + 1..n {
                let mut sum = Sum::<10>::new(retained + self.cells)?;
                model.spend(1 + col - row)?;
                if let Some(entry) = self.entry(row, col) {
                    entry.grade.next()?;
                    super::sphere::accumulate_d(
                        model,
                        &entry.grade,
                        &entry.cochain,
                        parity(self.summands[row].0),
                        &mut sum,
                    )?;
                }
                for mid in row + 1..col {
                    if let (Some(a), Some(b)) = (self.entry(row, mid), self.entry(mid, col)) {
                        eab::cup::grade(&a.grade, &b.grade)?;
                        eab::cup::accumulate(
                            model,
                            &mut sum,
                            (&a.grade, &a.cochain),
                            (&b.grade, &b.cochain),
                            false,
                        )?;
                    }
                }
                if let Some((powers, coefficient)) = sum.terms.first_key_value() {
                    let coefficient = coefficient.signed().map_or_else(
                        || "nonzero coefficient outside the signed i128 range".to_owned(),
                        |x| format!("coefficient {x}"),
                    );
                    return Err(Error::plain(format!(
                        "nonzero Maurer–Cartan curvature at entry ({row}, {col}), exponent {powers:?}, {coefficient}"
                    )));
                }
            }
        }
        Ok(())
    }

    pub(crate) fn differential(
        &self,
        model: &mut Model,
        degree: usize,
        alpha: usize,
        input: &Cochain,
    ) -> Result<Cochain> {
        self.differential_retained(model, degree, alpha, input, 0)
    }

    pub(crate) fn differential_retained(
        &self,
        model: &mut Model,
        degree: usize,
        alpha: usize,
        input: &Cochain,
        retained: usize,
    ) -> Result<Cochain> {
        let mut result = Cochain::default();
        self.differential_rows(
            model,
            degree,
            alpha,
            input,
            retained,
            |model, row, output, kept| {
                let support = output.finish(model)?;
                if !support.is_empty() {
                    *kept += 2 + eab::cells(&support);
                    check_storage(*kept)?;
                    result.slots.push((row, support));
                }
                Ok(())
            },
        )?;
        Ok(result)
    }

    fn differential_matches_scaled(
        &self,
        model: &mut Model,
        degree: usize,
        alpha: usize,
        input: &Cochain,
        (expected, factor): (&Cochain, i128),
        retained: usize,
    ) -> Result<bool> {
        let mut expected_rows = expected.slots.iter().peekable();
        let mut matches = true;
        self.differential_rows(
            model,
            degree,
            alpha,
            input,
            retained + expected.cells(),
            |model, row, mut output, _| {
                if expected_rows.peek().is_some_and(|(slot, _)| *slot == row) {
                    let (_, support) = expected_rows.next().expect("known row");
                    for (powers, coefficient) in support.iter() {
                        output.insert(
                            model,
                            powers.clone(),
                            Wide::product(*coefficient, factor).negate(),
                        )?;
                    }
                }
                matches &= output.terms.is_empty();
                Ok(())
            },
        )?;
        Ok(matches && expected_rows.peek().is_none())
    }

    fn differential_rows(
        &self,
        model: &mut Model,
        degree: usize,
        alpha: usize,
        input: &Cochain,
        retained: usize,
        mut consume: impl FnMut(&mut Model, usize, Sum<10>, &mut usize) -> Result<()>,
    ) -> Result<()> {
        let next = degree.checked_add(1).ok_or_else(degree_error)?;
        self.check_twist(alpha)?;
        let mut retained = retained
            .saturating_add(self.cells)
            .saturating_add(input.cells())
            .saturating_add(5 * self.summands.len());
        check_storage(retained)?;
        model.spend(1 + self.summands.len())?;
        let mut active = Vec::with_capacity(input.slots.len());
        let mut last = None;
        for (slot, support) in &input.slots {
            if last.is_some_and(|i| i >= *slot) || support.is_empty() {
                return Err(identity_error("canonical cochain slot support"));
            }
            let grade = self.required_component(degree, alpha, *slot)?;
            validate_support(model, &grade, support)?;
            active.push((*slot, grade, support));
            last = Some(*slot);
        }

        for row in 0..self.summands.len() {
            let mut output = Sum::<10>::new(retained)?;
            model.spend(1 + active.len())?;
            for (col, grade, support) in &active {
                if row == *col {
                    super::sphere::accumulate_d(
                        model,
                        grade,
                        support,
                        parity(self.summands[row].0),
                        &mut output,
                    )?;
                } else if let Some(entry) = self.entry(row, *col) {
                    let expected = self.required_component(next, alpha, row)?;
                    if eab::cup::grade(&entry.grade, grade)? != expected {
                        return Err(identity_error("off-diagonal differential degree"));
                    }
                    eab::cup::accumulate(
                        model,
                        &mut output,
                        (&entry.grade, &entry.cochain),
                        (grade, support),
                        false,
                    )?;
                }
            }
            consume(model, row, output, &mut retained)?;
        }
        Ok(())
    }
}

fn parity(shift: usize) -> i128 {
    if shift.is_multiple_of(2) {
        1
    } else {
        -1
    }
}

fn validate_support(model: &mut Model, grade: &eab::Grade, support: &Support) -> Result<()> {
    let mut last = None;
    for (exponent, coefficient) in support.iter() {
        grade.check_powers(model, exponent)?;
        if *coefficient == 0 || last.is_some_and(|p| p >= exponent) {
            return Err(identity_error("canonical exponent support"));
        }
        last = Some(exponent);
    }
    Ok(())
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub(crate) struct Cochain {
    pub(crate) slots: Vec<(usize, Support)>,
}

impl Cochain {
    pub(crate) fn in_slot(slot: usize, terms: Support) -> Self {
        if terms.is_empty() {
            Self::default()
        } else {
            Self {
                slots: vec![(slot, terms)],
            }
        }
    }

    pub(crate) fn component(&self, slot: usize) -> Support {
        self.slots
            .binary_search_by_key(&slot, |(i, _)| *i)
            .ok()
            .map_or_else(Support::default, |i| self.slots[i].1.clone())
    }

    pub(crate) fn cells(&self) -> usize {
        1 + self
            .slots
            .iter()
            .map(|(_, terms)| 2 + eab::cells(terms))
            .sum::<usize>()
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        check_storage(self.cells())?;
        model.allocate(self.cells())?;
        Ok(Rc::new(self))
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        for ((left, a), (right, b)) in self.slots.iter().zip(&other.slots) {
            model.spend(1)?;
            let order = left.cmp(right);
            if !order.is_eq() {
                return Ok(order);
            }
            let order = eab::compare(model, a, b)?;
            if !order.is_eq() {
                return Ok(order);
            }
        }
        Ok(self.slots.len().cmp(&other.slots.len()))
    }

    pub(crate) fn add(&self, model: &mut Model, other: &Self) -> Result<Self> {
        check_storage(3 * (self.cells() + other.cells()))?;
        model.spend(self.slots.len() + other.slots.len())?;
        let mut terms: BTreeMap<_, _> = self.slots.iter().cloned().collect();
        for (slot, right) in &other.slots {
            if let Some(left) = terms.remove(slot) {
                let sum = eab::add(model, &left, right)?;
                if !sum.is_empty() {
                    terms.insert(*slot, sum);
                }
            } else {
                terms.insert(*slot, right.clone());
            }
        }
        Ok(Self {
            slots: terms.into_iter().collect(),
        })
    }

    pub(crate) fn scale(&self, model: &mut Model, factor: i128) -> Result<Self> {
        if factor == 0 {
            return Ok(Self::default());
        }
        check_storage(2 * self.cells())?;
        let slots = self
            .slots
            .iter()
            .map(|(i, terms)| Ok((*i, eab::scale(model, terms, factor)?)))
            .collect::<Result<_>>()?;
        Ok(Self { slots })
    }
}

#[derive(Default)]
struct Basis {
    components: Vec<Vec<Monomial>>,
    ends: Vec<usize>,
}

impl Basis {
    fn build(
        model: &mut Model,
        twist: &Twist,
        degree: usize,
        retained: &mut usize,
        frame: usize,
    ) -> Result<Self> {
        let count = twist.summands().len();
        *retained += 4 * count;
        check_storage(*retained)?;
        let mut result = Self {
            components: Vec::with_capacity(count),
            ends: Vec::with_capacity(count),
        };
        let width = twist.indices().len();
        let cost = 1 + width + frame;
        let mut end = 0;
        for &(shift, _) in twist.summands() {
            let terms = if let Some(base_degree) = degree.checked_sub(shift) {
                let available = (MAX_PIVOT_CELLS - *retained) / cost;
                eab::basis(model, width, base_degree, available)?
            } else {
                Vec::new()
            };
            *retained += cost * terms.len();
            end += terms.len();
            result.components.push(terms);
            result.ends.push(end);
        }
        Ok(result)
    }

    fn len(&self) -> usize {
        self.ends.last().copied().unwrap_or(0)
    }

    fn cells(&self, width: usize) -> usize {
        4 * self.ends.len() + (1 + width) * self.len()
    }

    fn offset(&self, slot: usize) -> usize {
        slot.checked_sub(1).map_or(0, |i| self.ends[i])
    }

    fn term(&self, index: usize) -> Result<(usize, &Monomial)> {
        let slot = self.ends.partition_point(|&end| end <= index);
        let terms = self
            .components
            .get(slot)
            .ok_or_else(|| identity_error("basis index"))?;
        Ok((slot, &terms[index - self.offset(slot)]))
    }

    fn coordinates(&self, model: &mut Model, input: &Cochain, retained: usize) -> Result<Vector> {
        let len = input
            .slots
            .iter()
            .map(|(_, terms)| terms.len())
            .sum::<usize>();
        check_storage(retained + input.cells() + 6 * len)?;
        let mut vector = Vector::new();
        let mut last = None;
        for (slot, terms) in &input.slots {
            if last.is_some_and(|i| i >= *slot) || terms.is_empty() {
                return Err(identity_error("canonical cochain slot support"));
            }
            let basis = self
                .components
                .get(*slot)
                .ok_or_else(|| identity_error("summand index"))?;
            let offset = self.offset(*slot);
            for (powers, coefficient) in terms.iter() {
                model.spend((1 + powers.len()) * (1 + basis.len().max(1).ilog2() as usize))?;
                let position = basis.binary_search(powers).map_err(|_| {
                    Error::plain(format!(
                        "{NAME} summand {slot} has an invalid exponent vector"
                    ))
                })?;
                if *coefficient == 0 || vector.insert(offset + position, *coefficient).is_some() {
                    return Err(identity_error("canonical exponent support"));
                }
            }
            last = Some(*slot);
        }
        Ok(vector)
    }

    fn cochain(
        &self,
        model: &mut Model,
        vector: &Vector,
        retained: usize,
        width: usize,
    ) -> Result<Cochain> {
        check_storage(retained + (9 + width) * vector.len() + 3 * self.ends.len())?;
        model.spend((1 + width) * vector.len() + self.ends.len())?;
        let mut terms = vec![Vec::new(); self.ends.len()];
        for (&position, &coefficient) in vector {
            let (slot, powers) = self.term(position)?;
            if coefficient != 0 {
                terms[slot].push((powers.clone(), coefficient));
            }
        }
        let slots = terms
            .into_iter()
            .enumerate()
            .filter(|(_, terms)| !terms.is_empty())
            .map(|(slot, terms)| (slot, terms.into()))
            .collect();
        Ok(Cochain { slots })
    }
}

pub(crate) struct Group {
    complex: Rc<Twist>,
    degree: usize,
    alpha: usize,
    previous: Basis,
    current: Basis,
    smith: TrackedHomology,
}

impl Group {
    pub(crate) fn build(
        model: &mut Model,
        complex: Rc<Twist>,
        degree: usize,
        alpha: usize,
    ) -> Result<Self> {
        Self::build_with_retained(model, complex, degree, alpha, 0)
    }

    pub(crate) fn build_with_retained(
        model: &mut Model,
        complex: Rc<Twist>,
        degree: usize,
        alpha: usize,
        external: usize,
    ) -> Result<Self> {
        complex.check_twist(alpha)?;
        let next_degree = degree.checked_add(1).ok_or_else(degree_error)?;
        let mut retained = external.saturating_add(complex.cells());
        check_storage(retained)?;
        let current = Basis::build(model, &complex, degree, &mut retained, 21)?;
        let next = Basis::build(model, &complex, next_degree, &mut retained, 3)?;
        let previous = match degree.checked_sub(1) {
            Some(q) => Basis::build(model, &complex, q, &mut retained, 12)?,
            None => Basis::default(),
        };
        let width = complex.indices.len();
        let basis_cells = current.cells(width) + previous.cells(width) + next.cells(width);
        let smith = TrackedHomology::build(
            model,
            [next.len(), current.len(), previous.len()],
            external + basis_cells + complex.cells(),
            NAME,
            |model, side, index| {
                let (source, target, q) = match side {
                    Adjacent::Outgoing => (&current, &next, degree),
                    Adjacent::Incoming => (&previous, &current, previous_degree(degree)?),
                };
                let (slot, powers) = source.term(index)?;
                let input = Cochain::in_slot(slot, [(powers.clone(), 1)].into());
                let image = complex.differential_retained(
                    model,
                    q,
                    alpha,
                    &input,
                    external + basis_cells,
                )?;
                // Tracked Smith reduction tests every incoming column in
                // the exact kernel of the outgoing differential.
                target.coordinates(model, &image, external + basis_cells + complex.cells())
            },
        )?;
        Ok(Self {
            complex,
            degree,
            alpha,
            previous,
            current,
            smith,
        })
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

    pub(crate) fn generator(&self, index: usize) -> Result<Class> {
        self.smith.generator(index)
    }

    pub(crate) fn cardinality(&self) -> Option<usize> {
        if self.free_rank() != 0 {
            return None;
        }
        self.torsion().iter().try_fold(1usize, |size, &order| {
            size.checked_mul(usize::try_from(order).ok()?)
        })
    }

    pub(crate) fn indexed_class(&self, model: &mut Model, ordinal: usize) -> Result<Class> {
        if !self.cardinality().is_some_and(|size| ordinal < size) {
            return Err(Error::plain(format!(
                "{NAME} class ordinal is out of range"
            )));
        }
        self.smith.indexed_class(model, ordinal)
    }

    pub(crate) fn coordinates(&self, model: &mut Model, cochain: &Cochain) -> Result<Vector> {
        self.current.coordinates(model, cochain, self.cells())
    }

    pub(crate) fn project(&self, model: &mut Model, cycle: &Cochain) -> Result<Class> {
        self.project_retained(model, cycle, 0)
    }

    fn project_retained(
        &self,
        model: &mut Model,
        cycle: &Cochain,
        retained: usize,
    ) -> Result<Class> {
        let vector = self
            .current
            .coordinates(model, cycle, self.cells() + retained)?;
        self.smith
            .project_retained(model, &vector, retained + cycle.cells())
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Cochain> {
        self.representative_retained(model, class, 0)
    }

    fn representative_retained(
        &self,
        model: &mut Model,
        class: &Class,
        retained: usize,
    ) -> Result<Cochain> {
        let cycle = {
            let vector = self.smith.representative_retained(model, class, retained)?;
            self.current.cochain(
                model,
                &vector,
                self.cells() + retained,
                self.complex.indices.len(),
            )?
        };
        let image = self.complex.differential_retained(
            model,
            self.degree,
            self.alpha,
            &cycle,
            self.cells() + retained,
        )?;
        if image != Cochain::default() || self.project_retained(model, &cycle, retained)? != *class
        {
            return Err(identity_error("representative"));
        }
        Ok(cycle)
    }

    pub(crate) fn primitive(&self, model: &mut Model, boundary: &Cochain) -> Result<Cochain> {
        let degree = previous_degree(self.degree)?;
        let vector = self.coordinates(model, boundary)?;
        let preimage = self.smith.primitive(model, &vector)?;
        let retained = self.cells() + boundary.cells();
        let primitive =
            self.previous
                .cochain(model, &preimage, retained, self.complex.indices.len())?;
        let image = self
            .complex
            .differential_retained(model, degree, self.alpha, &primitive, retained)?;
        if image != *boundary {
            return Err(identity_error("primitive"));
        }
        Ok(primitive)
    }

    pub(crate) fn add_classes(
        &self,
        model: &mut Model,
        left: &Class,
        right: &Class,
    ) -> Result<Class> {
        self.smith.add_classes(model, left, right)
    }

    pub(crate) fn negate_class(&self, model: &mut Model, class: &Class) -> Result<Class> {
        self.smith.negate_class(model, class)
    }

    pub(crate) fn witness(&self, model: &mut Model, index: usize) -> Result<Witness> {
        self.witness_retained(model, index, 0)
    }

    fn witness_retained(
        &self,
        model: &mut Model,
        index: usize,
        retained: usize,
    ) -> Result<Witness> {
        let class = self.generator(index)?;
        let torsion = index
            .checked_sub(self.free_rank())
            .ok_or_else(|| Error::plain(format!("{NAME} witness requires a torsion generator")))?;
        let order = self.smith.torsion_order(torsion)?;
        let representative = self.representative_retained(model, &class, retained)?;
        let retained = self.cells() + retained + representative.cells();
        let primitive = self.previous.cochain(
            model,
            self.smith.torsion_preimage(torsion)?,
            retained,
            self.complex.indices.len(),
        )?;
        if class == Class::default()
            || !self.complex.differential_matches_scaled(
                model,
                previous_degree(self.degree)?,
                self.alpha,
                &primitive,
                (&representative, order),
                retained,
            )?
        {
            return Err(identity_error("torsion witness"));
        }
        Ok(Witness {
            order,
            representative,
            primitive,
        })
    }
}

pub(crate) struct Witness {
    pub(crate) order: i128,
    pub(crate) representative: Cochain,
    pub(crate) primitive: Cochain,
}

impl Witness {
    pub(crate) fn report(&self) -> Result<String> {
        let bytes = |value: &Cochain| {
            value
                .slots
                .iter()
                .map(|(_, terms)| {
                    22 + terms
                        .iter()
                        .map(|(powers, _)| 48 + 22 * powers.len())
                        .sum::<usize>()
                })
                .sum::<usize>()
        };
        if 128 + bytes(&self.representative) + bytes(&self.primitive) > MAX_SHOWN_BYTES {
            return Err(Error::plain(format!(
                "{NAME} witness exceeds the output limit"
            )));
        }
        Ok(format!(
            "order {}, cocycle {:?}, primitive {:?}, D(primitive) = order * cocycle verified",
            self.order, self.representative.slots, self.primitive.slots,
        ))
    }
}

pub(crate) fn previous_degree(degree: usize) -> Result<usize> {
    degree
        .checked_sub(1)
        .ok_or_else(|| Error::plain(format!("{NAME} primitive requires positive total degree")))
}

fn identity_error(identity: &str) -> Error {
    Error::plain(format!("{NAME} failed verification of {identity}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use eab::{euler, sphere::bicone};

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn entry(row: usize, column: usize, grade: &eab::Grade, cochain: &Support) -> Entry {
        Entry {
            row,
            column,
            grade: grade.clone(),
            cochain: cochain.clone(),
        }
    }

    #[test]
    fn eight_summands_give_the_actual_mixed_top_eight_and_square_zero() {
        let mut model = Model::new();
        let indices: Indices = [0, 1, 2].into();
        let summands: Vec<_> = (0..8).map(|eta| (0, eta)).collect();
        let mut entries = Vec::new();
        for mask in [1, 2, 4] {
            let (grade, term) = ok(euler::compute(&mut model, indices.clone(), &[mask], false));
            for column in 0..8 {
                if column & mask != 0 {
                    entries.push(entry(column ^ mask, column, &grade, &term));
                }
            }
        }
        let omission = entries
            .iter()
            .filter(|edge| (edge.row, edge.column) != (1, 3))
            .map(|edge| entry(edge.row, edge.column, &edge.grade, &edge.cochain))
            .collect();
        let error = match Twist::new(&mut model, indices.clone(), summands.clone(), omission) {
            Ok(_) => panic!("an omitted square edge must produce curvature"),
            Err(error) => error,
        };
        assert!(
            error
                .message
                .contains("Maurer–Cartan curvature at entry (0, 3)"),
            "{error}"
        );
        assert!(error.message.contains("exponent [1, 1, 0]"), "{error}");
        let complex = Rc::new(ok(Twist::new(&mut model, indices, summands, entries)));
        assert_eq!(complex.entries().count(), 12);
        let group = ok(Group::build(&mut model, complex.clone(), 0, 7));
        assert_eq!((group.free_rank(), group.torsion()), (1, &[][..]));
        let class = ok(group.generator(0));
        let representative = ok(group.representative(&mut model, &class));
        let sign = representative.component(0)[0].1;
        assert!(sign == 1 || sign == -1);
        for (slot, coefficient) in [1, 2, 2, 4, 2, 4, 4, 8].into_iter().enumerate() {
            assert_eq!(
                representative.component(slot).as_ref(),
                &[(vec![0, 0, 0].into(), sign * coefficient)]
            );
        }
        assert_eq!(ok(group.project(&mut model, &representative)), class);
        let input = Cochain::in_slot(7, [(vec![0, 0, 0].into(), 1)].into());
        let output = ok(complex.differential(&mut model, 0, 7, &input));
        assert_ne!(output, Cochain::default());
        assert_eq!(
            ok(complex.differential(&mut model, 1, 7, &output)),
            Cochain::default()
        );
        for q in 1..=4 {
            model.reset_work();
            let group = ok(Group::build(&mut model, complex.clone(), q, 7));
            assert_eq!(
                (group.free_rank(), group.torsion()),
                (0, &[][..]),
                "degree {q}"
            );
        }
    }

    #[test]
    fn nonclosed_higher_filler_reproduces_the_repeated_sign_bicone() {
        let mut model = Model::new();
        let indices: Indices = [3].into();
        let (line_grade, line) = ok(euler::compute(&mut model, indices.clone(), &[1], false));
        let fill_grade = ok(eab::Grade::new(indices.clone(), 1, 0));
        let fill = ok(eab::literal(&mut model, &fill_grade, vec![1], 1));
        let summands = vec![(0, 0), (0, 1), (0, 1), (0, 0)];
        let base = || {
            [(0, 1), (0, 2), (1, 3), (2, 3)]
                .into_iter()
                .map(|(i, j)| entry(i, j, &line_grade, &line))
                .collect::<Vec<_>>()
        };
        let failure = Twist::new(&mut model, indices.clone(), summands.clone(), base());
        assert!(failure.is_err_and(|error| error
            .message
            .contains("entry (0, 3), exponent [2], coefficient 2")));
        let mut terms = base();
        terms.push(entry(
            0,
            3,
            &fill_grade,
            &ok(eab::negate(&mut model, &fill)),
        ));
        let complex = Rc::new(ok(Twist::new(&mut model, indices.clone(), summands, terms)));
        let pair = Rc::new(ok(bicone::Pair::build(
            &mut model,
            indices,
            [[1].into(), [1].into()],
            &fill_grade,
            fill,
        )));
        for alpha in 0..2 {
            for q in 0..=4 {
                model.reset_work();
                let generic = ok(Group::build(&mut model, complex.clone(), q, alpha));
                let fixed = ok(bicone::Group::build(&mut model, pair.clone(), q, alpha));
                assert_eq!(generic.free_rank(), fixed.free_rank());
                assert_eq!(generic.torsion(), fixed.torsion());
                assert_eq!(generic.free_rank(), if q == 0 { 2 } else { 0 });
                assert!(generic.torsion().is_empty());
            }
        }
    }

    #[test]
    fn degree_two_euler_entry_reproduces_the_shifted_cone() {
        let mut model = Model::new();
        let indices: Indices = [2, 5].into();
        let characters = [1, 2];
        let (grade, term) = ok(euler::compute(
            &mut model,
            indices.clone(),
            &characters,
            false,
        ));
        let complex = Rc::new(ok(Twist::new(
            &mut model,
            indices.clone(),
            vec![(0, 0), (1, 3)],
            vec![entry(0, 1, &grade, &term)],
        )));
        for alpha in 0..4 {
            for q in 0..=4 {
                model.reset_work();
                let base = ok(eab::Grade::new(indices.clone(), q, alpha));
                let sphere_grade = ok(eab::sphere::Grade::new(
                    &mut model,
                    base,
                    characters.as_slice().into(),
                ));
                let ordinary = ok(eab::sphere::Group::build(&mut model, &sphere_grade));
                let generic = ok(Group::build(&mut model, complex.clone(), q, alpha));
                assert_eq!(
                    (generic.free_rank(), generic.torsion()),
                    (ordinary.free_rank(), ordinary.torsion())
                );
            }
        }
    }

    #[test]
    fn mixed_shifts_produce_nonbinary_torsion_and_wide_curvature_cancels() {
        let mut model = Model::new();
        let indices: Indices = [].into();
        let grade = ok(eab::Grade::new(indices.clone(), 0, 0));
        let triple = ok(eab::literal(&mut model, &grade, vec![], 3));
        let moore = Rc::new(ok(Twist::new(
            &mut model,
            indices.clone(),
            vec![(1, 0), (0, 0)],
            vec![entry(0, 1, &grade, &triple)],
        )));
        let group = ok(Group::build(&mut model, moore.clone(), 1, 0));
        assert_eq!(group.torsion(), &[3]);
        let class = ok(group.generator(0));
        let twice = ok(group.add_classes(&mut model, &class, &class));
        assert_eq!(ok(group.indexed_class(&mut model, 2)), twice);
        assert_eq!(
            ok(group.add_classes(&mut model, &class, &twice)),
            Class::default()
        );
        let witness = ok(group.witness(&mut model, 0));
        assert_eq!(witness.order, 3);
        let boundary = ok(witness.representative.scale(&mut model, 3));
        assert_eq!(
            ok(moore.differential(&mut model, 0, 0, &witness.primitive)),
            boundary
        );
        let solved = ok(group.primitive(&mut model, &boundary));
        assert_eq!(ok(moore.differential(&mut model, 0, 0, &solved)), boundary);

        let p = ok(eab::literal(&mut model, &grade, vec![], i128::MAX));
        let n = ok(eab::negate(&mut model, &p));
        let summands = vec![(2, 0), (1, 0), (1, 0), (0, 0)];
        let entries = vec![
            entry(0, 1, &grade, &p),
            entry(1, 3, &grade, &p),
            entry(0, 2, &grade, &p),
            entry(2, 3, &grade, &n),
        ];
        let complex = ok(Twist::new(&mut model, indices, summands, entries));
        let initial = Cochain::in_slot(3, [(vec![].into(), 1)].into());
        let first = ok(complex.differential(&mut model, 0, 0, &initial));
        assert_eq!(
            ok(complex.differential(&mut model, 1, 0, &first)),
            Cochain::default()
        );
    }

    #[test]
    fn empty_and_single_summands_and_invalid_layouts() {
        let mut model = Model::new();
        let indices: Indices = [].into();
        for slots in [vec![], vec![(2, 0)]] {
            let expected = u8::from(!slots.is_empty());
            let complex = Rc::new(ok(Twist::new(&mut model, indices.clone(), slots, vec![])));
            assert!(complex.is_zero(1));
            let group = ok(Group::build(&mut model, complex, 2, 0));
            assert_eq!(group.free_rank(), usize::from(expected));
            assert!(group.torsion().is_empty());
        }
        let grade = ok(eab::Grade::new(indices.clone(), 0, 0));
        let zero = Support::default();
        assert!(Twist::new(
            &mut model,
            indices.clone(),
            vec![(2, 0), (0, 0)],
            vec![entry(0, 1, &grade, &zero)]
        )
        .is_err_and(|e| e.message.contains("negative cochain degree")));
        assert!(Twist::new(
            &mut model,
            indices,
            vec![(1, 0), (0, 0)],
            vec![entry(0, 1, &grade, &zero), entry(0, 1, &grade, &zero)]
        )
        .is_err_and(|e| e.message.contains("repeated twisted entry")));
    }
}
