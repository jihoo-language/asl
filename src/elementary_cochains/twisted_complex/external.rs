//! Signed external products and constructive integral Künneth lifts.

pub(crate) mod kunneth;

use std::collections::{btree_map::Entry as MapEntry, BTreeMap};
use std::rc::Rc;

use super::super::{self as eab, check_storage, degree_error, Sum, Support};
use super::{validate_support, Cochain, Entry, Group, Twist, MAX_SUMMANDS};
use crate::error::{Error, Result};
use crate::integer_smith::tracked::Class;
use crate::model::Model;
use crate::q_koszul::Indices;
use crate::rv_poly::Monomial;
use crate::rv_qp_quad::Wide;

const NAME: &str = "elementary abelian twisted external product";

type TypedCochain<'a> = (usize, usize, &'a Cochain);

pub(crate) struct AxisLayout {
    indices: Indices,
    positions: [Vec<usize>; 2],
    preceding_right: Vec<usize>,
}

impl AxisLayout {
    pub(crate) fn new(left: &Indices, right: &Indices) -> Result<Self> {
        let count = left
            .len()
            .checked_add(right.len())
            .ok_or_else(degree_error)?;
        eab::check_mask(count, 0)?;
        for indices in [left, right] {
            if indices.windows(2).any(|pair| pair[0] >= pair[1]) {
                return Err(Error::plain(format!(
                    "{NAME} requires increasing factor labels"
                )));
            }
        }
        let mut axes: Vec<_> = left
            .iter()
            .map(|&label| (label, 0))
            .chain(right.iter().map(|&label| (label, 1)))
            .collect();
        axes.sort_unstable();
        if axes.windows(2).any(|pair| pair[0].0 == pair[1].0) {
            return Err(Error::plain(format!(
                "{NAME} requires disjoint selected variable labels"
            )));
        }
        let mut positions = [
            Vec::with_capacity(left.len()),
            Vec::with_capacity(right.len()),
        ];
        let mut preceding_right = Vec::with_capacity(left.len());
        let mut seen_right = 0usize;
        for (index, &(_, side)) in axes.iter().enumerate() {
            if side == 0 {
                preceding_right.push(seen_right);
            } else {
                seen_right |= 1usize << positions[1].len();
            }
            positions[side].push(index);
        }
        Ok(Self {
            indices: axes.into_iter().map(|(label, _)| label).collect(),
            positions,
            preceding_right,
        })
    }

    pub(crate) fn indices(&self) -> &Indices {
        &self.indices
    }

    fn cells(&self) -> usize {
        8 + 2 * self.indices.len() + self.preceding_right.len()
    }

    pub(crate) fn inflate(&self, left: usize, right: usize) -> Result<usize> {
        let mut result = 0;
        for (source, positions) in [left, right].into_iter().zip(&self.positions) {
            eab::check_mask(positions.len(), source)?;
            for (axis, &position) in positions.iter().enumerate() {
                result |= ((source >> axis) & 1) << position;
            }
        }
        Ok(result)
    }

    pub(crate) fn split(&self, combined: usize) -> Result<[usize; 2]> {
        eab::check_mask(self.indices.len(), combined)?;
        Ok(self.positions.each_ref().map(|positions| {
            positions
                .iter()
                .enumerate()
                .fold(0, |mask, (axis, &position)| {
                    mask | (((combined >> position) & 1) << axis)
                })
        }))
    }

    pub(crate) fn embed(
        &self,
        model: &mut Model,
        side: usize,
        support: &Support,
        negative: bool,
        retained: usize,
    ) -> Result<Support> {
        let positions = self
            .positions
            .get(side)
            .ok_or_else(|| invalid("invalid factor index"))?;
        let size = (4 + self.indices.len()) * support.len();
        check_storage(retained.saturating_add(size))?;
        model.spend(size)?;
        support
            .iter()
            .map(|(powers, value)| {
                if powers.len() != positions.len() {
                    return Err(invalid("embedded exponents have the wrong rank"));
                }
                let mut exponents = vec![0; self.indices.len()];
                for (&position, &power) in positions.iter().zip(powers.iter()) {
                    exponents[position] = power;
                }
                let coefficient = if negative {
                    value.checked_neg().ok_or_else(eab::coefficient_error)?
                } else {
                    *value
                };
                Ok((exponents.into(), coefficient))
            })
            .collect()
    }

    pub(crate) fn product_term(
        &self,
        left: &[usize],
        right: &[usize],
        odd_right_shift: bool,
    ) -> Result<(Monomial, bool)> {
        let [i, j] = &self.positions;
        if left.len() != i.len() || right.len() != j.len() {
            return Err(invalid("product exponents have the wrong rank"));
        }
        let mut powers = vec![0; self.indices.len()];
        let mut parity = 0usize;
        for (axis, (&position, &power)) in j.iter().zip(right).enumerate() {
            powers[position] = power;
            parity |= (power & 1) << axis;
        }
        let mut odd = false;
        for (axis, (&position, &power)) in i.iter().zip(left).enumerate() {
            powers[position] = power;
            if power & 1 != 0 {
                odd ^=
                    odd_right_shift ^ ((parity & self.preceding_right[axis]).count_ones() & 1 != 0);
            }
        }
        Ok((powers.into(), odd))
    }
}

pub(crate) struct Product {
    factors: [Rc<Twist>; 2],
    target: Rc<Twist>,
    axes: AxisLayout,
}

impl Product {
    pub(crate) fn build(model: &mut Model, left: Rc<Twist>, right: Rc<Twist>) -> Result<Self> {
        let axes = AxisLayout::new(left.indices(), right.indices())?;
        let columns = right.summands().len();
        let count = left.summands().len() * columns;
        if count > MAX_SUMMANDS {
            return Err(Error::plain(format!(
                "{NAME} allows at most {MAX_SUMMANDS} product summands"
            )));
        }
        model.spend(1 + axes.cells() + count)?;
        let mut summands = Vec::with_capacity(count);
        for &(p, alpha) in left.summands() {
            for &(q, beta) in right.summands() {
                summands.push((sum_degrees(p, q)?, axes.inflate(alpha, beta)?));
            }
        }
        let layout = Twist::layout(axes.indices().clone(), summands)?;
        let edge_count =
            left.entries().count() * columns + right.entries().count() * left.summands().len();
        let mut retained =
            axes.cells() + left.cells() + right.cells() + layout.cells() + 8 * edge_count;
        check_storage(retained)?;
        let mut entries = Vec::with_capacity(edge_count);
        let slot = |i: usize, j: usize| i * columns + j;
        let mut push = |entry: &Entry, side, row, column, negative| -> Result<()> {
            let grade = layout.entry_grade(row, column)?;
            let expected = if side == 0 {
                axes.inflate(entry.grade.twist, 0)?
            } else {
                axes.inflate(0, entry.grade.twist)?
            };
            if grade.degree != entry.grade.degree || grade.twist != expected {
                return Err(invalid("the extended matrix entry has the wrong grade"));
            }
            let cochain = axes.embed(model, side, &entry.cochain, negative, retained)?;
            retained += eab::cells(&cochain);
            entries.push(Entry {
                row,
                column,
                grade,
                cochain,
            });
            Ok(())
        };
        for entry in left.entries() {
            for (j, &(shift, _)) in right.summands().iter().enumerate() {
                let negative = entry.grade.degree & shift & 1 != 0;
                push(
                    entry,
                    0,
                    slot(entry.row, j),
                    slot(entry.column, j),
                    negative,
                )?;
            }
        }
        for entry in right.entries() {
            for (i, &(shift, _)) in left.summands().iter().enumerate() {
                push(
                    entry,
                    1,
                    slot(i, entry.row),
                    slot(i, entry.column),
                    shift & 1 != 0,
                )?;
            }
        }
        let target = Rc::new(layout.with_entries_retained(
            model,
            entries,
            axes.cells() + left.cells() + right.cells(),
        )?);
        Ok(Self {
            factors: [left, right],
            target,
            axes,
        })
    }

    pub(crate) fn factors(&self) -> [&Rc<Twist>; 2] {
        self.factors.each_ref()
    }

    pub(crate) fn target(&self) -> &Rc<Twist> {
        &self.target
    }

    pub(crate) fn axes(&self) -> &AxisLayout {
        &self.axes
    }

    pub(crate) fn cells(&self) -> usize {
        self.axes.cells() + 3
    }

    fn storage(&self) -> usize {
        self.cells() + self.factors[0].cells() + self.factors[1].cells() + self.target.cells()
    }

    pub(crate) fn slot(&self, i: usize, j: usize) -> Result<usize> {
        let n = self.factors[0].summands().len();
        let m = self.factors[1].summands().len();
        if i >= n || j >= m {
            return Err(invalid("product summand coordinate is out of range"));
        }
        Ok(i * m + j)
    }

    pub(crate) fn grade(
        &self,
        [p, q]: [usize; 2],
        [alpha, beta]: [usize; 2],
    ) -> Result<(usize, usize)> {
        Ok((sum_degrees(p, q)?, self.axes.inflate(alpha, beta)?))
    }

    fn validate(
        model: &mut Model,
        object: &Twist,
        (degree, twist, value): TypedCochain<'_>,
    ) -> Result<()> {
        object.check_twist(twist)?;
        let mut previous = None;
        for (slot, support) in &value.slots {
            if support.is_empty() || previous.is_some_and(|p| p >= *slot) {
                return Err(invalid("a factor cochain is not normalized"));
            }
            let grade = object.required_component(degree, twist, *slot)?;
            validate_support(model, &grade, support)?;
            previous = Some(*slot);
        }
        Ok(())
    }

    fn accumulate(
        &self,
        model: &mut Model,
        output: &mut CrossSum,
        left: TypedCochain<'_>,
        right: TypedCochain<'_>,
        factor: i128,
    ) -> Result<()> {
        Self::validate(model, &self.factors[0], left)?;
        Self::validate(model, &self.factors[1], right)?;
        if self.grade([left.0, right.0], [left.1, right.1])? != output.grade {
            return Err(invalid("cross terms have different output grades"));
        }
        for (i, a) in &left.2.slots {
            for (j, b) in &right.2.slots {
                self.accumulate_slots(
                    model,
                    output,
                    (*i, a.iter().map(|(x, c)| (x, *c))),
                    (*j, b.iter().map(|(y, c)| (y, *c))),
                    |c, d| Wide::product(c, d).multiply(factor),
                )?;
            }
        }
        Ok(())
    }

    fn accumulate_slots<'a, 'b, A: Copy, B: Copy>(
        &self,
        model: &mut Model,
        output: &mut CrossSum,
        (i, left): (usize, impl Iterator<Item = (&'a Monomial, A)>),
        (j, right): (usize, impl Iterator<Item = (&'b Monomial, B)> + Clone),
        mut multiply: impl FnMut(A, B) -> Result<Wide<14>>,
    ) -> Result<()> {
        let slot = self.slot(i, j)?;
        let odd_shift = self.factors[1].summands()[j].0 & 1 != 0;
        let axes = self.axes.indices.len();
        model.spend(1 + output.slots.len().max(1).ilog2() as usize)?;
        output.update(slot, |sum| {
            for (x, coefficient) in left {
                for (y, other) in right.clone() {
                    model.spend(16 + axes)?;
                    let (powers, odd) = self.axes.product_term(x, y, odd_shift)?;
                    let value = multiply(coefficient, other)?;
                    sum.insert(model, powers, if odd { value.negate() } else { value })?;
                }
            }
            Ok(())
        })
    }

    pub(crate) fn cross(
        &self,
        model: &mut Model,
        left: TypedCochain<'_>,
        right: TypedCochain<'_>,
    ) -> Result<Cochain> {
        self.cross_retained(model, left, right, 0)
    }

    pub(crate) fn cross_retained(
        &self,
        model: &mut Model,
        left: TypedCochain<'_>,
        right: TypedCochain<'_>,
        external: usize,
    ) -> Result<Cochain> {
        let [x, y] = self.factors();
        let mut retained =
            external.saturating_add(self.storage() + left.2.cells() + right.2.cells());
        let grade = self.grade([left.0, right.0], [left.1, right.1])?;
        let mut cross = CrossSum::new(grade, retained)?;
        self.accumulate(model, &mut cross, left, right, 1)?;
        let value = cross.finish(model)?;
        let next = sum_degrees(grade.0, 1)?;
        if left.2.slots.is_empty() || right.2.slots.is_empty() {
            return Ok(value);
        }
        retained += value.cells();
        let mut defect = CrossSum::new((next, grade.1), retained)?;
        defect.on_differential(
            model,
            &self.target,
            (grade.0, grade.1, &value),
            |model, defect, row, boundary| {
                defect.update(row, |out| {
                    for (powers, coefficient) in boundary.terms {
                        out.insert(model, powers, coefficient.resize()?)?;
                    }
                    Ok(())
                })
            },
        )?;
        defect.on_differential(model, x, left, |model, defect, i, boundary| {
            for (j, b) in &right.2.slots {
                self.accumulate_slots(
                    model,
                    defect,
                    (i, boundary.terms.iter().map(|(x, c)| (x, *c))),
                    (*j, b.iter().map(|(y, c)| (y, *c))),
                    |c, d| Ok(c.resize::<14>()?.multiply(d)?.negate()),
                )?;
            }
            Ok(())
        })?;
        defect.on_differential(model, y, right, |model, defect, j, boundary| {
            for (i, a) in &left.2.slots {
                self.accumulate_slots(
                    model,
                    defect,
                    (*i, a.iter().map(|(x, c)| (x, *c))),
                    (j, boundary.terms.iter().map(|(y, c)| (y, *c))),
                    |c, d| {
                        let value = d.resize::<14>()?.multiply(c)?;
                        Ok(if left.0 & 1 == 0 {
                            value.negate()
                        } else {
                            value
                        })
                    },
                )?;
            }
            Ok(())
        })?;
        if !defect.slots.is_empty() {
            return Err(invalid(
                "the signed cross product failed the Leibniz identity",
            ));
        }
        Ok(value)
    }

    pub(crate) fn cross_classes(
        &self,
        model: &mut Model,
        (left, a): (&Group, &Class),
        (right, b): (&Group, &Class),
        target: &Group,
    ) -> Result<Class> {
        let grade = self.grade([left.degree, right.degree], [left.alpha, right.alpha])?;
        if !Rc::ptr_eq(&left.complex, &self.factors[0])
            || !Rc::ptr_eq(&right.complex, &self.factors[1])
            || !Rc::ptr_eq(&target.complex, &self.target)
            || (target.degree, target.alpha) != grade
        {
            return Err(invalid(
                "incompatible groups for the cohomology cross product",
            ));
        }
        let retained = left.cells() + right.cells() + target.cells();
        check_storage(retained)?;
        let a = left.representative_retained(model, a, retained - left.cells())?;
        let retained = retained + a.cells();
        let b = right.representative_retained(model, b, retained - right.cells())?;
        let retained = retained + b.cells();
        let mut z = CrossSum::new(grade, retained)?;
        self.accumulate(
            model,
            &mut z,
            (left.degree, left.alpha, &a),
            (right.degree, right.alpha, &b),
            1,
        )?;
        let cycle = z.finish(model)?;
        target.project_retained(model, &cycle, retained - target.cells())
    }
}

// Tor terms multiply two cochain coefficients and a torsion factor. Use
// enough signed limbs to sum those exact products before narrowing.
struct CrossSum {
    grade: (usize, usize),
    retained: usize,
    cells: usize,
    slots: BTreeMap<usize, Sum<14>>,
}

impl CrossSum {
    fn new(grade: (usize, usize), retained: usize) -> Result<Self> {
        check_storage(retained)?;
        Ok(Self {
            grade,
            retained,
            cells: 0,
            slots: BTreeMap::new(),
        })
    }

    fn update(&mut self, slot: usize, f: impl FnOnce(&mut Sum<14>) -> Result<()>) -> Result<()> {
        const SLOT_CELLS: usize = 12;
        let sum = match self.slots.entry(slot) {
            MapEntry::Occupied(entry) => entry.into_mut(),
            MapEntry::Vacant(entry) => {
                self.cells += SLOT_CELLS;
                check_storage(self.retained + self.cells)?;
                entry.insert(Sum::new(0)?)
            }
        };
        self.cells -= sum.cells;
        sum.retained = self.retained + self.cells;
        f(sum)?;
        self.cells += sum.cells;
        if sum.terms.is_empty() {
            self.slots.remove(&slot);
            self.cells -= SLOT_CELLS;
        }
        Ok(())
    }

    fn on_differential(
        &mut self,
        model: &mut Model,
        object: &Twist,
        (degree, twist, cochain): TypedCochain<'_>,
        mut visit: impl FnMut(&mut Model, &mut Self, usize, Sum<10>) -> Result<()>,
    ) -> Result<()> {
        // Retain accumulated cross terms while visiting each wide boundary
        // row, and also retain the current row through the tensor expansion.
        let retained = self.retained;
        object.differential_rows(
            model,
            degree,
            twist,
            cochain,
            retained + self.cells,
            |model, row, boundary, live| {
                if boundary.terms.is_empty() {
                    return Ok(());
                }
                let previous = self.cells;
                self.retained = *live - previous + boundary.cells;
                let result = visit(model, self, row, boundary);
                self.retained = retained;
                *live = *live - previous + self.cells;
                result
            },
        )
    }

    fn finish(self, model: &mut Model) -> Result<Cochain> {
        let mut kept = self.retained + self.cells;
        let mut slots = Vec::with_capacity(self.slots.len());
        for (slot, sum) in self.slots {
            let terms = sum.finish(model)?;
            kept += 2 + eab::cells(&terms);
            check_storage(kept)?;
            slots.push((slot, terms));
        }
        Ok(Cochain { slots })
    }
}

fn sum_degrees(p: usize, q: usize) -> Result<usize> {
    p.checked_add(q).ok_or_else(degree_error)
}

fn sign(degree: usize) -> i128 {
    if degree & 1 == 0 {
        1
    } else {
        -1
    }
}

fn invalid(message: &str) -> Error {
    Error::plain(format!("{NAME}: {message}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ok<T>(value: Result<T>) -> T {
        value.unwrap_or_else(|error| panic!("{error}"))
    }

    fn sign_complex(model: &mut Model, label: usize, shift: usize) -> Rc<Twist> {
        let indices: Indices = [label].into();
        let (grade, cochain) = ok(eab::euler::compute(model, indices.clone(), &[1], false));
        let slots = vec![(shift, 0), (shift, 1)];
        Rc::new(ok(Twist::new(
            model,
            indices,
            slots,
            vec![Entry {
                row: 0,
                column: 1,
                grade,
                cochain,
            }],
        )))
    }

    fn sample(model: &mut Model, complex: &Twist, degree: usize, alpha: usize) -> Cochain {
        let mut slots = Vec::new();
        for slot in 0..complex.summands().len() {
            if let Some(grade) = ok(complex.component_grade(degree, alpha, slot)) {
                let support = ok(eab::literal(
                    model,
                    &grade,
                    vec![grade.degree],
                    if slot == 0 { 1 } else { -1 },
                ));
                slots.push((slot, support));
            }
        }
        Cochain { slots }
    }

    #[test]
    fn interlaced_axes_and_nonzero_shifts_control_the_actual_chain_sign() {
        let mut model = Model::new();
        let left = sign_complex(&mut model, 7, 0);
        let right = sign_complex(&mut model, 2, 1);
        let product = ok(Product::build(&mut model, left.clone(), right.clone()));
        assert_eq!(&product.target().indices()[..], &[2, 7]);
        assert_eq!(ok(product.axes().split(2)), [1, 0]);
        assert_eq!(ok(product.axes().inflate(1, 0)), 2);
        let a = Cochain::in_slot(0, [([1].into(), 1)].into());
        let b = Cochain::in_slot(0, [([0].into(), 1)].into());
        let c = Cochain::in_slot(0, [([1].into(), 1)].into());
        assert_eq!(
            ok(product.cross(&mut model, (1, 0, &a), (1, 0, &b))).slots,
            vec![(0, [([0, 1].into(), -1)].into())]
        );
        assert_eq!(
            ok(product.cross(&mut model, (1, 0, &a), (2, 0, &c))).slots,
            vec![(0, [([1, 1].into(), 1)].into())]
        );
        assert_eq!(
            product.target().entry(0, 2).unwrap().cochain.as_ref(),
            &[([0, 1].into(), 1)]
        );
        let reverse = ok(Product::build(&mut model, right.clone(), left.clone()));
        assert_eq!(
            reverse.target().entry(0, 1).unwrap().cochain.as_ref(),
            &[([0, 1].into(), 1)]
        );
        for (product, x, y) in [(&product, &left, &right), (&reverse, &right, &left)] {
            for p in 0..=4 {
                for q in 0..=4 {
                    for alpha in 0..=1 {
                        for beta in 0..=1 {
                            let a = sample(&mut model, x, p, alpha);
                            let b = sample(&mut model, y, q, beta);
                            ok(product.cross(&mut model, (p, alpha, &a), (q, beta, &b)));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn product_budgets_and_zero_factors_use_the_ordinary_layout() {
        let mut model = Model::new();
        let s = |slots| Rc::new(ok(Twist::layout([].into(), slots)));
        assert!(Product::build(&mut model, s(vec![(0, 0); 9]), s(vec![(0, 0); 8])).is_err());
        assert!(Product::build(&mut model, s(vec![(usize::MAX, 0)]), s(vec![(1, 0)])).is_err());
        let a = Rc::new(ok(Twist::layout([5].into(), Vec::new())));
        assert!(Product::build(&mut model, a.clone(), a.clone()).is_err());
        let product = ok(Product::build(&mut model, a, s(vec![(0, 0)])));
        assert!(product.target().summands().is_empty());
        let summary = ok(kunneth::compute(&mut model, &product, 0, [0, 0]));
        assert!(ok(summary.report()).contains("torsion []"));
    }
}
