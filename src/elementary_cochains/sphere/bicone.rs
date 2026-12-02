//! Integral secondary Euler–Koszul complexes with specified cup commutator fillers.

pub(crate) mod transgression;

use std::cmp::Ordering;
use std::rc::Rc;

use super::super::{
    self as eab, check_mask, check_storage, cohomology, cup, degree_error, euler, Sum, Support,
};
use super::accumulate_d;
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::integer_smith::tracked::{Adjacent, Class, TrackedHomology};
use crate::integer_smith::Vector;
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::q_koszul::Indices;
use crate::rv_poly::Monomial;
use crate::rv_qp_quad::Wide;

const NAME: &str = "elementary abelian secondary Euler–Koszul";
const MIXED: usize = 3;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) pair: Rc<str>,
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
}

pub(crate) struct Pair {
    families: [Rc<[usize]>; 2],
    grades: [eab::Grade; 3],
    cochains: [Support; 3],
}

impl Pair {
    pub(crate) fn build(
        model: &mut Model,
        indices: Indices,
        families: [Rc<[usize]>; 2],
        filler_grade: &eab::Grade,
        filler: Support,
    ) -> Result<Self> {
        let [left, right] = &families;
        if left.is_empty() || right.is_empty() {
            return Err(Error::plain(format!(
                "{NAME} complex requires a character line in each family"
            )));
        }
        let retained = left.len().saturating_add(right.len()) + eab::cells(&filler);
        check_storage(retained)?;
        let (e, left_euler) = euler::compute(model, indices.clone(), left, false)?;
        check_storage(retained + eab::cells(&left_euler))?;
        let (f, right_euler) = euler::compute(model, indices, right, false)?;
        let expected = cup::swap_grade(&f, &e)?;
        if filler_grade != &expected {
            return Err(Error::plain(format!(
                "{NAME} filler must have labels {:?}, degree {}, and twist {}. Found labels {:?}, degree {}, and twist {}",
                expected.indices, expected.degree, expected.twist,
                filler_grade.indices, filler_grade.degree, filler_grade.twist,
            )));
        }
        let pair = Self {
            families,
            grades: [e, f, expected],
            cochains: [left_euler, right_euler, filler],
        };
        let mut residual = Sum::<10>::new(pair.cells())?;
        accumulate_d(model, filler_grade, &pair.cochains[2], 1, &mut residual)?;
        cup::accumulate(model, &mut residual, pair.factor(1), pair.factor(0), true)?;
        cup::accumulate(
            model,
            &mut residual,
            pair.factor(0),
            pair.factor(1),
            pair.odd(0) && pair.odd(1),
        )?;
        if !residual.terms.is_empty() {
            return Err(Error::plain(format!(
                "{NAME} filler differential must equal the signed Euler cup commutator"
            )));
        }
        Ok(pair)
    }

    pub(crate) fn cells(&self) -> usize {
        self.families
            .iter()
            .map(|family| family.len())
            .sum::<usize>()
            + self.cochains.iter().map(|x| eab::cells(x)).sum::<usize>()
    }

    pub(crate) fn check_twist(&self, twist: usize) -> Result<()> {
        check_mask(self.grades[0].width(), twist)
    }

    pub(crate) fn is_zero_cochain(&self, degree: usize, twist: usize) -> bool {
        self.components(degree, twist)
            .iter()
            .flatten()
            .all(eab::Grade::is_zero)
    }

    pub(crate) fn gauge_grade(&self, target: &Self) -> Result<eab::Grade> {
        if self.grades[0].indices != target.grades[0].indices || self.families != target.families {
            return Err(Error::plain(format!(
                "{NAME} gauge requires identical labels and ordered character families"
            )));
        }
        Ok(eab::Grade {
            degree: self.grades[2].degree - 1,
            ..self.grades[2].clone()
        })
    }

    fn components(&self, degree: usize, twist: usize) -> [Option<eab::Grade>; 4] {
        let [e, f, p] = &self.grades;
        [
            (0, 0),
            (e.degree - 1, e.twist),
            (f.degree - 1, f.twist),
            (p.degree - 1, p.twist),
        ]
        .map(|(shift, character)| {
            degree.checked_sub(shift).map(|degree| eab::Grade {
                indices: e.indices.clone(),
                degree,
                twist: twist ^ character,
            })
        })
    }

    fn odd(&self, factor: usize) -> bool {
        self.grades[factor].degree % 2 != 0
    }

    fn factor(&self, index: usize) -> (&eab::Grade, &[(Monomial, i128)]) {
        (&self.grades[index], &self.cochains[index])
    }

    pub(crate) fn term(
        &self,
        model: &mut Model,
        degree: usize,
        twist: usize,
        slot: usize,
        powers: Vec<usize>,
        coefficient: i128,
    ) -> Result<Cochain> {
        self.check_twist(twist)?;
        let grades = self.components(degree, twist);
        let grade = grades
            .get(slot)
            .ok_or_else(|| Error::plain(format!("{NAME} slot {slot} is outside 0..4")))?
            .as_ref()
            .ok_or_else(|| Error::plain(format!("{NAME} slot {slot} has negative base degree")))?;
        let terms = eab::literal(model, grade, powers, coefficient)?;
        Ok(Cochain::in_slot(slot, terms))
    }

    pub(crate) fn differential(
        &self,
        model: &mut Model,
        degree: usize,
        twist: usize,
        input: &Cochain,
    ) -> Result<Cochain> {
        self.check_twist(twist)?;
        self.differential_retained(model, degree, twist, input, 0)
    }

    fn differential_retained(
        &self,
        model: &mut Model,
        degree: usize,
        twist: usize,
        input: &Cochain,
        retained: usize,
    ) -> Result<Cochain> {
        degree.checked_add(1).ok_or_else(degree_error)?;
        let grades = self.components(degree, twist);
        let n_odd = self.odd(0);
        let m_odd = self.odd(1);
        let diagonal_neg = [false, !n_odd, !m_odd, n_odd ^ m_odd];
        // For each output component: (source slot, left factor E/F/P, negative).
        let edges: [&[(usize, usize, bool)]; 4] = [
            &[(1, 0, false), (2, 1, false), (MIXED, 2, m_odd)],
            &[(MIXED, 1, m_odd && !n_odd)],
            &[(MIXED, 0, !m_odd)],
            &[],
        ];
        let mut result = Cochain::default();
        let mut retained = retained + self.cells() + input.cells();
        for slot in 0..4 {
            let mut output = Sum::<10>::new(retained)?;
            if let Some(grade) = &grades[slot] {
                let sign = if diagonal_neg[slot] { -1 } else { 1 };
                accumulate_d(model, grade, &input.slots[slot], sign, &mut output)?;
            } else if !input.slots[slot].is_empty() {
                return Err(Error::plain(format!(
                    "{NAME} slot {slot} has negative base degree"
                )));
            }
            for &(from, factor, negative) in edges[slot] {
                if let Some(grade) = grades[from]
                    .as_ref()
                    .filter(|_| !input.slots[from].is_empty())
                {
                    cup::accumulate(
                        model,
                        &mut output,
                        self.factor(factor),
                        (grade, &input.slots[from]),
                        negative,
                    )?;
                }
            }
            let terms = output.finish(model)?;
            retained += eab::cells(&terms);
            check_storage(retained)?;
            result.slots[slot] = terms;
        }
        Ok(result)
    }

    fn check_gauge(
        &self,
        model: &mut Model,
        target: &Self,
        filler: (&eab::Grade, &Support),
        retained: usize,
    ) -> Result<()> {
        if self.gauge_grade(target)? != *filler.0 {
            return Err(Error::plain(format!(
                "{NAME} gauge cochain has the wrong labels, degree, or twist"
            )));
        }
        let mut residual = Sum::<10>::new(retained)?;
        accumulate_d(model, filler.0, filler.1, -1, &mut residual)?;
        for (terms, negative) in [(&target.cochains[2], false), (&self.cochains[2], true)] {
            for (powers, coefficient) in terms.iter() {
                let coefficient = Wide::from_i128(*coefficient);
                let signed = if negative {
                    coefficient.negate()
                } else {
                    coefficient
                };
                residual.insert(model, powers.clone(), signed)?;
            }
        }
        if !residual.terms.is_empty() {
            return Err(Error::plain(format!("{NAME} gauge requires P' = P + dW")));
        }
        Ok(())
    }

    fn gauge_cochain(
        &self,
        model: &mut Model,
        degree: usize,
        twist: usize,
        input: &Cochain,
        filler: (&eab::Grade, &Support),
        reverse: bool,
        retained: usize,
    ) -> Result<Cochain> {
        let mut output = input.clone();
        if input.slots[MIXED].is_empty() || filler.1.is_empty() {
            return Ok(output);
        }
        let grades = self.components(degree, twist);
        let mixed = grades[MIXED]
            .as_ref()
            .ok_or_else(|| identity_error("gauge mixed degree"))?;
        let mut base = Sum::<10>::new(retained + input.cells())?;
        for (powers, coefficient) in input.slots[0].iter() {
            base.insert(model, powers.clone(), Wide::from_i128(*coefficient))?;
        }
        cup::accumulate(
            model,
            &mut base,
            (filler.0, filler.1),
            (mixed, &input.slots[MIXED]),
            !self.odd(1) ^ reverse,
        )?;
        output.slots[0] = base.finish(model)?;
        Ok(output)
    }
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub(crate) struct Cochain {
    pub(crate) slots: [Support; 4],
}

impl Cochain {
    fn in_slot(slot: usize, terms: Support) -> Self {
        let mut value = Self::default();
        value.slots[slot] = terms;
        value
    }

    fn cells(&self) -> usize {
        self.slots.iter().map(|terms| eab::cells(terms)).sum()
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        let cells = 4 + self.cells();
        check_storage(cells)?;
        model.allocate(cells)?;
        Ok(Rc::new(self))
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        for (left, right) in self.slots.iter().zip(&other.slots) {
            let ordering = eab::compare(model, left, right)?;
            if !ordering.is_eq() {
                return Ok(ordering);
            }
        }
        Ok(Ordering::Equal)
    }

    pub(crate) fn add(&self, model: &mut Model, other: &Self) -> Result<Self> {
        check_storage(3 * (self.cells() + other.cells()))?;
        let mut result = Self::default();
        for slot in 0..4 {
            result.slots[slot] = eab::add(model, &self.slots[slot], &other.slots[slot])?;
        }
        Ok(result)
    }

    pub(crate) fn scale(&self, model: &mut Model, factor: i128) -> Result<Self> {
        check_storage(2 * self.cells())?;
        let mut result = Self::default();
        for (out, input) in result.slots.iter_mut().zip(&self.slots) {
            *out = eab::scale(model, input, factor)?;
        }
        Ok(result)
    }
}

#[derive(Default)]
struct Basis {
    components: [Vec<Monomial>; 4],
    ends: [usize; 4],
}

impl Basis {
    fn build(
        model: &mut Model,
        grades: [Option<eab::Grade>; 4],
        retained: &mut usize,
        frame: usize,
    ) -> Result<Self> {
        let mut result = Self::default();
        let mut end = 0;
        for (slot, grade) in grades.into_iter().enumerate() {
            if let Some(grade) = grade {
                let cost = 1 + grade.width() + frame;
                let available = (MAX_PIVOT_CELLS - *retained) / cost;
                let basis = eab::basis(model, grade.width(), grade.degree, available)?;
                *retained += cost * basis.len();
                end += basis.len();
                result.components[slot] = basis;
            }
            result.ends[slot] = end;
        }
        Ok(result)
    }

    fn len(&self) -> usize {
        self.ends[3]
    }

    fn offset(&self, slot: usize) -> usize {
        slot.checked_sub(1).map_or(0, |i| self.ends[i])
    }

    fn term(&self, index: usize) -> Result<(usize, &Monomial)> {
        let slot = self.ends.partition_point(|&end| end <= index);
        let basis = self
            .components
            .get(slot)
            .ok_or_else(|| identity_error("cochain coordinate index"))?;
        Ok((slot, &basis[index - self.offset(slot)]))
    }

    fn coordinates(&self, model: &mut Model, input: &Cochain, retained: usize) -> Result<Vector> {
        let count = input.slots.iter().map(|terms| terms.len()).sum::<usize>();
        check_storage(retained + input.cells() + 6 * count)?;
        let mut output = Vector::new();
        for (slot, basis) in self.components.iter().enumerate() {
            let start = self.offset(slot);
            for (powers, coefficient) in input.slots[slot].iter() {
                model.spend((1 + powers.len()) * (1 + basis.len().max(1).ilog2() as usize))?;
                let i = basis.binary_search(powers).map_err(|_| {
                    Error::plain(format!("{NAME} slot {slot} has an invalid exponent vector"))
                })?;
                if *coefficient != 0 && output.insert(start + i, *coefficient).is_some() {
                    return Err(identity_error("distinct cochain coordinates"));
                }
            }
        }
        Ok(output)
    }

    fn cochain(
        &self,
        model: &mut Model,
        vector: &Vector,
        retained: usize,
        width: usize,
    ) -> Result<Cochain> {
        check_storage(retained + (9 + width) * vector.len())?;
        model.spend((1 + width) * vector.len())?;
        let mut terms: [Vec<_>; 4] = Default::default();
        for (&index, &coefficient) in vector {
            let (slot, powers) = self.term(index)?;
            terms[slot].push((powers.clone(), coefficient));
        }
        Ok(Cochain {
            slots: terms.map(Support::from),
        })
    }
}

pub(crate) struct Group {
    pair: Rc<Pair>,
    degree: usize,
    twist: usize,
    previous: Basis,
    current: Basis,
    smith: TrackedHomology,
}

impl Group {
    pub(crate) fn build(
        model: &mut Model,
        pair: Rc<Pair>,
        degree: usize,
        twist: usize,
    ) -> Result<Self> {
        pair.check_twist(twist)?;
        let next = degree.checked_add(1).ok_or_else(degree_error)?;
        let previous_degree = degree.checked_sub(1);
        let mut retained = pair.cells();
        check_storage(retained)?;
        let current = Basis::build(model, pair.components(degree, twist), &mut retained, 21)?;
        let next = Basis::build(model, pair.components(next, twist), &mut retained, 3)?;
        let previous = match previous_degree {
            Some(q) => Basis::build(model, pair.components(q, twist), &mut retained, 12)?,
            None => Basis::default(),
        };
        let sizes = [next.len(), current.len(), previous.len()];
        let basis_cells = (1 + pair.grades[0].width()) * sizes.iter().sum::<usize>();
        // The tracked reduction checks D_q D_{q-1} on every incoming
        // column while expressing it in the exact integer kernel of D_q.
        let smith = TrackedHomology::build(
            model,
            sizes,
            basis_cells + pair.cells(),
            NAME,
            |model, side, index| {
                let (source, target, degree) = match side {
                    Adjacent::Outgoing => (&current, &next, degree),
                    Adjacent::Incoming => (
                        &previous,
                        &current,
                        previous_degree.ok_or_else(|| identity_error("negative total degree"))?,
                    ),
                };
                let (slot, powers) = source.term(index)?;
                let value = Cochain::in_slot(slot, [(powers.clone(), 1)].into());
                let image =
                    pair.differential_retained(model, degree, twist, &value, basis_cells)?;
                target.coordinates(model, &image, basis_cells + pair.cells())
            },
        )?;
        Ok(Self {
            pair,
            degree,
            twist,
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

    pub(crate) fn cardinality(&self) -> usize {
        self.smith.cardinality()
    }

    pub(crate) fn indexed_class(&self, model: &mut Model, index: usize) -> Result<Class> {
        self.smith.indexed_class(model, index)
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

    pub(crate) fn project(&self, model: &mut Model, cycle: &Cochain) -> Result<Class> {
        let vector = self.current.coordinates(model, cycle, self.cells())?;
        self.smith.project(model, &vector)
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Cochain> {
        let coordinates = self.smith.representative(model, class)?;
        let cycle = self.current.cochain(
            model,
            &coordinates,
            self.cells(),
            self.pair.grades[0].width(),
        )?;
        drop(coordinates);
        let image = self.pair.differential_retained(
            model,
            self.degree,
            self.twist,
            &cycle,
            self.cells(),
        )?;
        if image != Cochain::default() || self.project(model, &cycle)? != *class {
            return Err(identity_error("representative"));
        }
        Ok(cycle)
    }

    pub(crate) fn add(&self, model: &mut Model, left: &Class, right: &Class) -> Result<Class> {
        let cells = cohomology::class_cells(left) + cohomology::class_cells(right);
        check_storage(self.smith.cells + 2 * cells)?;
        self.smith.add_classes(model, left, right)
    }

    pub(crate) fn negate(&self, model: &mut Model, input: &Class) -> Result<Class> {
        check_storage(self.smith.cells + 2 * cohomology::class_cells(input))?;
        self.smith.negate_class(model, input)
    }

    pub(crate) fn witness(&self, model: &mut Model, index: usize) -> Result<Witness> {
        let class = self.generator(index)?;
        let torsion = index
            .checked_sub(self.free_rank())
            .ok_or_else(|| Error::plain(format!("{NAME} witness requires a torsion generator")))?;
        let order = self.smith.torsion_order(torsion)?;
        let cycle = self.representative(model, &class)?;
        let null = self.previous.cochain(
            model,
            self.smith.torsion_preimage(torsion)?,
            self.cells() + cycle.cells(),
            self.pair.grades[0].width(),
        )?;
        let q = self
            .degree
            .checked_sub(1)
            .ok_or_else(|| identity_error("torsion in degree zero"))?;
        let image = self.pair.differential_retained(
            model,
            q,
            self.twist,
            &null,
            self.cells() + cycle.cells(),
        )?;
        if image != cycle.scale(model, order)? || class == Class::default() {
            return Err(identity_error("torsion witness"));
        }
        Ok(Witness { order, cycle, null })
    }

    pub(crate) fn gauge(
        &self,
        model: &mut Model,
        target: &Self,
        class: &Class,
        filler: (&eab::Grade, &Support),
    ) -> Result<Class> {
        if (self.degree, self.twist) != (target.degree, target.twist) {
            return Err(identity_error("matching gauge degrees"));
        }
        let retained = self.cells() + target.cells() + eab::cells(filler.1);
        self.pair
            .check_gauge(model, &target.pair, filler, retained)?;
        // The triangular map changes only a by a product with h.
        // Checking the h basis audits the entire change in both relevant degrees.
        for (degree, basis) in [
            (self.degree, &self.current),
            (self.degree.saturating_sub(1), &self.previous),
        ] {
            for powers in &basis.components[MIXED] {
                let value = Cochain::in_slot(MIXED, [(powers.clone(), 1)].into());
                let mapped = self
                    .pair
                    .gauge_cochain(model, degree, self.twist, &value, filler, false, retained)?;
                let d_mapped = target
                    .pair
                    .differential_retained(model, degree, self.twist, &mapped, retained)?;
                let d = self.pair.differential_retained(
                    model,
                    degree,
                    self.twist,
                    &value,
                    retained + d_mapped.cells(),
                )?;
                let mapped_d = self.pair.gauge_cochain(
                    model,
                    degree + 1,
                    self.twist,
                    &d,
                    filler,
                    false,
                    retained + d_mapped.cells(),
                )?;
                if d_mapped != mapped_d {
                    return Err(identity_error("gauge chain map"));
                }
            }
        }
        let original = self.representative(model, class)?;
        let image = self.pair.gauge_cochain(
            model,
            self.degree,
            self.twist,
            &original,
            filler,
            false,
            retained,
        )?;
        let returned = target.pair.gauge_cochain(
            model,
            self.degree,
            self.twist,
            &image,
            filler,
            true,
            retained + original.cells(),
        )?;
        if returned != original {
            return Err(identity_error("reverse gauge"));
        }
        target.project(model, &image)
    }
}

pub(crate) struct Witness {
    order: i128,
    cycle: Cochain,
    null: Cochain,
}

impl Witness {
    pub(crate) fn report(&self) -> Result<String> {
        let bytes: usize = [&self.cycle, &self.null]
            .into_iter()
            .flat_map(|chain| chain.slots.iter())
            .flat_map(|terms| terms.iter())
            .map(|(powers, _)| 48 + 22 * powers.len())
            .sum();
        if 160 + bytes > MAX_SHOWN_BYTES {
            return Err(Error::plain(format!(
                "{NAME} witness exceeds the output limit"
            )));
        }
        Ok(format!(
            "order {}, cocycle {:?}, primitive {:?}, nonboundary and D(primitive) = order * cocycle verified = yes",
            self.order, self.cycle.slots, self.null.slots
        ))
    }
}

fn identity_error(identity: &str) -> Error {
    Error::plain(format!("{NAME} failed verification of {identity}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn lines(left: &[usize], right: &[usize]) -> [Rc<[usize]>; 2] {
        [left.into(), right.into()]
    }

    fn grade(indices: &Indices, degree: usize, twist: usize) -> eab::Grade {
        ok(eab::Grade::new(indices.clone(), degree, twist))
    }

    #[test]
    fn actual_odd_commutator_and_independent_lines() {
        let mut model = Model::new();
        let axes: Indices = [4].into();
        let filler_grade = grade(&axes, 1, 0);
        let candidate = ok(eab::literal(&mut model, &filler_grade, vec![1], 1));
        let failure = Pair::build(
            &mut model,
            axes.clone(),
            lines(&[1], &[1]),
            &filler_grade,
            Support::default(),
        );
        assert!(failure.is_err_and(|error| error.message.contains("signed Euler cup commutator")));
        let pair = Rc::new(ok(Pair::build(
            &mut model,
            axes,
            lines(&[1], &[1]),
            &filler_grade,
            candidate,
        )));
        for twist in 0..2 {
            for degree in 0..6 {
                let group = ok(Group::build(&mut model, pair.clone(), degree, twist));
                assert_eq!(
                    (group.free_rank(), group.torsion()),
                    (if degree == 0 { 2 } else { 0 }, &[][..])
                );
            }
        }

        let axes: Indices = [3, 8].into();
        let pair = Rc::new(ok(Pair::build(
            &mut model,
            axes.clone(),
            lines(&[1], &[2]),
            &grade(&axes, 1, 3),
            Support::default(),
        )));
        for twist in 0..4 {
            for degree in 0..6 {
                let group = ok(Group::build(&mut model, pair.clone(), degree, twist));
                assert_eq!(
                    (group.free_rank(), group.torsion()),
                    (usize::from(degree == 0), &[][..])
                );
            }
        }
    }

    #[test]
    fn fillers_can_change_the_smith_group_and_a_torsion_witness_is_exact() {
        let mut model = Model::new();
        let axes: Indices = [7].into();
        let p = grade(&axes, 3, 1);
        let filler = ok(euler::compute(&mut model, axes.clone(), &[1; 3], false)).1;
        let [trivial_group, filled_group] = [Support::default(), filler].map(|value| {
            let pair = Rc::new(ok(Pair::build(
                &mut model,
                axes.clone(),
                lines(&[0, 0], &[0, 1]),
                &p,
                value,
            )));
            ok(Group::build(&mut model, pair, 3, 0))
        });
        assert_eq!(trivial_group.torsion(), [2, 2]);
        assert_eq!(filled_group.torsion(), [2]);
        let witness = ok(filled_group.witness(&mut model, 0));
        assert_eq!(witness.order, 2);
        assert_eq!(
            ok(filled_group.project(&mut model, &witness.cycle)),
            ok(filled_group.generator(0))
        );
        assert_eq!(
            ok(filled_group
                .pair
                .differential(&mut model, 2, 0, &witness.null)),
            ok(witness.cycle.scale(&mut model, 2)),
        );
    }

    #[test]
    fn an_actual_coboundary_shift_has_the_triangular_gauge_and_inverse() {
        let mut model = Model::new();
        let axes: Indices = [4].into();
        let p = grade(&axes, 3, 1);
        let w = grade(&axes, 2, 1);
        let shift = ok(eab::literal(&mut model, &w, vec![2], 1));
        let coboundary = ok(eab::differential(&mut model, &w, &shift));
        assert!(!coboundary.is_empty());
        let [old, new] = [Support::default(), coboundary].map(|value| {
            Rc::new(ok(Pair::build(
                &mut model,
                axes.clone(),
                lines(&[0, 0], &[0, 1]),
                &p,
                value,
            )))
        });
        let old = ok(Group::build(&mut model, old, 2, 1));
        let new = ok(Group::build(&mut model, new, 2, 1));
        let mixed = Cochain::in_slot(MIXED, [(vec![0].into(), 1)].into());
        let mut expected = mixed.clone();
        expected.slots[0] = ok(eab::negate(&mut model, &shift));
        let source = ok(old.project(&mut model, &mixed));
        let target = ok(new.project(&mut model, &expected));
        let inverse = ok(eab::negate(&mut model, &shift));
        assert_ne!(source, Class::default());
        assert_eq!(
            ok(old.gauge(&mut model, &new, &source, (&w, &shift))),
            target
        );
        assert_eq!(
            ok(new.gauge(&mut model, &old, &target, (&w, &inverse))),
            source
        );
        assert!(old
            .gauge(&mut model, &new, &source, (&w, &inverse))
            .is_err());
        assert!(old.gauge(&mut model, &new, &source, (&p, &shift)).is_err());
    }

    #[test]
    fn mixed_slot_differentials_check_both_other_parities_and_resource_limits() {
        let mut model = Model::new();
        let axes: Indices = [3, 8].into();
        for (left, right) in [
            (&[1][..], &[1, 2][..]),
            (&[1, 2][..], &[2][..]),
            (&[1, 2][..], &[2, 3][..]),
        ] {
            let (e, el) = ok(euler::compute(&mut model, axes.clone(), left, false));
            let (f, fl) = ok(euler::compute(&mut model, axes.clone(), right, false));
            let filler = ok(cup::swap_null(&mut model, (&f, &fl), (&e, &el)));
            let p = ok(cup::swap_grade(&f, &e));
            let pair = ok(Pair::build(
                &mut model,
                axes.clone(),
                lines(left, right),
                &p,
                filler,
            ));
            let degree = left.len() + right.len() - 2;
            for twist in 0..4 {
                let term = ok(pair.term(&mut model, degree, twist, MIXED, vec![0, 0], 1));
                let first = ok(pair.differential(&mut model, degree, twist, &term));
                assert_eq!(
                    ok(pair.differential(&mut model, degree + 1, twist, &first)),
                    Cochain::default()
                );
            }
        }
        let axes: Indices = (0..20).collect();
        let pair = Rc::new(ok(Pair::build(
            &mut model,
            axes.clone(),
            lines(&[0], &[0]),
            &grade(&axes, 1, 0),
            Support::default(),
        )));
        assert!(Group::build(&mut model, pair.clone(), usize::MAX, 0).is_err());
        assert!(Group::build(&mut model, pair, 30, 0).is_err());
    }
}
