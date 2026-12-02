//! Finite-order Maurer–Cartan jets in signed integral endomorphism complexes.

pub(crate) mod hom;
pub(crate) mod monomial;
pub(crate) mod transfer;

use std::cmp::Ordering;
use std::rc::Rc;

use super::{accumulate_composition, check_storage, Accumulators, Cochain, Group, Hom, Twist};
use crate::elementary_cochains::{self as eab, cohomology::class_cells, twisted_complex::Entry};
use crate::error::{Error, Result};
use crate::integer_smith::tracked::Class;
use crate::model::{Model, MAX_SHOWN_BYTES};

// Jet computations work independently of the size of the ordinary complex
// used to realize them. Bound the number of convolution terms separately.
pub(crate) const MAX_ORDER: usize = 256;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) object: Rc<str>,
    pub(crate) character: usize,
    pub(crate) order: usize,
}

impl Grade {
    pub(crate) fn new(
        object: Rc<str>,
        complex: &Twist,
        character: usize,
        order: usize,
    ) -> Result<Self> {
        complex.check_twist(character)?;
        if order > MAX_ORDER {
            return Err(Error::plain(format!(
                "a deformation jet allows order at most {MAX_ORDER}"
            )));
        }
        Ok(Self {
            object,
            character,
            order,
        })
    }

    fn character_at(&self, index: usize) -> usize {
        if index & 1 == 0 {
            0
        } else {
            self.character
        }
    }

    pub(crate) fn hom_grade(&self, index: usize, degree: i128) -> super::Grade {
        super::Grade {
            source: self.object.clone(),
            target: self.object.clone(),
            degree,
            twist: self.character_at(index),
        }
    }

    pub(crate) fn extended(&self) -> Result<Self> {
        if self.order >= MAX_ORDER {
            return Err(Error::plain(format!(
                "a deformation jet allows order at most {MAX_ORDER}"
            )));
        }
        Ok(Self {
            order: self.order + 1,
            ..self.clone()
        })
    }

    pub(crate) fn truncated(&self, order: usize) -> Result<Self> {
        if order > self.order {
            return Err(Error::plain(format!(
                "cannot truncate a deformation of order {} to order {order}",
                self.order
            )));
        }
        Ok(Self {
            order,
            ..self.clone()
        })
    }

    pub(crate) fn coefficient_grade(&self, index: usize) -> Result<super::Grade> {
        if !(1..=self.order).contains(&index) {
            return Err(Error::plain(format!(
                "deformation coefficient {index} is outside 1..={}",
                self.order
            )));
        }
        Ok(self.hom_grade(index, 1))
    }

    pub(crate) fn is_singleton(&self, complex: &Twist) -> bool {
        // There are at most two coefficient types even if the jet is long.
        (1..=self.order.min(2))
            .all(|i| Hom::new(complex, complex, &self.hom_grade(i, 1)).is_ok_and(Hom::is_zero))
    }
}

pub(crate) struct Deformation {
    complex: Rc<Twist>,
    grade: Grade,
    coefficients: Vec<Rc<Cochain>>,
    cells: usize,
}

impl Deformation {
    pub(crate) fn new(
        model: &mut Model,
        complex: Rc<Twist>,
        grade: Grade,
        coefficients: Vec<Rc<Cochain>>,
    ) -> Result<Self> {
        Grade::new(grade.object.clone(), &complex, grade.character, grade.order)?;
        if grade.order != coefficients.len() {
            return Err(Error::plain(
                "deformation order and coefficient count disagree",
            ));
        }
        let cells = live_cells(&complex, &coefficients)?;
        let jet = Self {
            complex,
            grade,
            coefficients,
            cells,
        };
        for index in 1..=jet.grade.order {
            jet.verify_coefficient(model, index)?;
        }
        Ok(jet)
    }

    pub(crate) fn grade(&self) -> &Grade {
        &self.grade
    }

    pub(crate) fn object(&self) -> &Rc<Twist> {
        &self.complex
    }

    pub(crate) fn coefficients(&self) -> &[Rc<Cochain>] {
        &self.coefficients
    }

    pub(crate) fn coefficient(&self, index: usize) -> Result<&Rc<Cochain>> {
        self.grade.coefficient_grade(index)?;
        Ok(&self.coefficients[index - 1])
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        model.allocate(4 + self.coefficients.len())?;
        Ok(Rc::new(self))
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        for (left, right) in self.coefficients.iter().zip(&other.coefficients) {
            model.spend(1)?;
            if !Rc::ptr_eq(left, right) {
                let order = left.compare(model, right)?;
                if !order.is_eq() {
                    return Ok(order);
                }
            }
        }
        Ok(self.coefficients.len().cmp(&other.coefficients.len()))
    }

    pub(crate) fn truncate(&self, model: &mut Model, order: usize) -> Result<Self> {
        let grade = self.grade.truncated(order)?;
        model.spend(1 + order)?;
        let coefficients = self.coefficients[..order].to_vec();
        let cells = live_cells(&self.complex, &coefficients)?;
        Ok(Self {
            grade,
            complex: self.complex.clone(),
            coefficients,
            cells,
        })
    }

    pub(crate) fn extend(&self, model: &mut Model, coefficient: Rc<Cochain>) -> Result<Self> {
        let grade = self.grade.extended()?;
        model.spend(1 + grade.order)?;
        let cells = self.cells + 1 + coefficient.cells();
        check_storage(cells)?;
        let mut coefficients = self.coefficients.clone();
        coefficients.push(coefficient);
        let jet = Self {
            grade,
            complex: self.complex.clone(),
            coefficients,
            cells,
        };
        jet.verify_coefficient(model, jet.grade.order)?;
        Ok(jet)
    }

    fn hom<'a>(&'a self, grade: &'a super::Grade) -> Result<Hom<'a>> {
        Hom::new(&self.complex, &self.complex, grade)
    }

    fn accumulate_products(
        &self,
        model: &mut Model,
        index: usize,
        output: Hom<'_>,
        sums: &mut Accumulators,
    ) -> Result<()> {
        model.spend(index)?;
        for i in 1..index {
            let j = index - i;
            let first = &self.coefficients[i - 1];
            let then = &self.coefficients[j - 1];
            if first.slots.is_empty() || then.slots.is_empty() {
                continue;
            }
            let first_grade = self.grade.hom_grade(i, 1);
            let then_grade = self.grade.hom_grade(j, 1);
            accumulate_composition(
                model,
                sums,
                output,
                (self.hom(&first_grade)?, first),
                (self.hom(&then_grade)?, then),
                false,
            )?;
        }
        Ok(())
    }

    fn verify_coefficient(&self, model: &mut Model, index: usize) -> Result<()> {
        let grade = self.grade.hom_grade(index, 1);
        let next = grade.next()?;
        let output = self.hom(&next)?;
        let mut sums = Accumulators::new(self.cells)?;
        self.hom(&grade)?.accumulate_differential(
            model,
            &self.coefficients[index - 1],
            &mut sums,
        )?;
        self.accumulate_products(model, index, output, &mut sums)?;
        if let Some((&slot, sum)) = sums.sums.first_key_value() {
            let (row, column) = output.coordinates(slot)?;
            let (powers, value) = sum.terms.first_key_value().unwrap();
            let value = value.signed().map_or_else(
                || "a nonzero coefficient outside the signed i128 range".to_owned(),
                |value| format!("coefficient {value}"),
            );
            return Err(Error::plain(format!(
                "nonzero deformation curvature at order {index}, entry ({row}, {column}), exponent {powers:?}, {value}"
            )));
        }
        Ok(())
    }

    pub(crate) fn obstruction(&self, model: &mut Model) -> Result<Cochain> {
        self.obstruction_retained(model, 0)
    }

    fn obstruction_retained(&self, model: &mut Model, retained: usize) -> Result<Cochain> {
        let live = self.cells + retained;
        let index = self.grade.order + 1;
        let grade = self.grade.hom_grade(index, 2);
        let hom = self.hom(&grade)?;
        let mut sums = Accumulators::new(live)?;
        self.accumulate_products(model, index, hom, &mut sums)?;
        let obstruction = sums.finish(model)?;
        if !hom
            .differential_retained(model, &obstruction, live)?
            .slots
            .is_empty()
        {
            return Err(identity("closed next-order obstruction"));
        }
        Ok(obstruction)
    }

    fn check_group(&self, group: &Group, expected: &super::Grade) -> Result<()> {
        if group.grade() != expected
            || !Rc::ptr_eq(&group.source, &self.complex)
            || !Rc::ptr_eq(&group.target, &self.complex)
        {
            return Err(identity("obstruction and Smith bidegrees"));
        }
        check_storage(self.cells + group.cells())
    }

    fn next_class_and_cochain(&self, model: &mut Model, group: &Group) -> Result<(Class, Cochain)> {
        let grade = self.grade.hom_grade(self.grade.order + 1, 2);
        self.check_group(group, &grade)?;
        let obstruction = self.obstruction_retained(model, group.cells())?;
        check_storage(self.cells + group.cells() + obstruction.cells())?;
        Ok((group.project(model, &obstruction)?, obstruction))
    }

    pub(crate) fn obstruction_class(&self, model: &mut Model, group: &Group) -> Result<Class> {
        Ok(self.next_class_and_cochain(model, group)?.0)
    }

    pub(crate) fn primitive(&self, model: &mut Model, group: &Group) -> Result<Cochain> {
        let (class, obstruction) = self.next_class_and_cochain(model, group)?;
        require_zero(&class, group, "deformation obstruction")?;
        group.primitive(model, &obstruction)
    }

    pub(crate) fn lift(&self, model: &mut Model, group: &Group) -> Result<Self> {
        self.grade.extended()?;
        let (class, obstruction) = self.next_class_and_cochain(model, group)?;
        require_zero(&class, group, "deformation obstruction")?;
        check_storage(self.cells + group.cells() + obstruction.cells())?;
        let coefficient = group
            .primitive_difference(model, &Cochain::default(), &obstruction, self.cells)?
            .persist(model)?;
        self.extend(model, coefficient)
    }

    pub(crate) fn report(&self, model: &mut Model, group: &Group) -> Result<String> {
        let (class, obstruction) = self.next_class_and_cochain(model, group)?;
        let index = self.grade.order + 1;
        let twist = group.grade().twist;
        let cells = obstruction.cells() + class_cells(&class);
        check_report(cells)?;
        let status = if let Some(detector) = detector(&class, group)? {
            detector
        } else {
            let primitive = group.primitive(model, &obstruction)?;
            check_report(primitive.cells() + cells)?;
            format!(
                "extendable, primitive {:?} with D(primitive) = obstruction",
                primitive.slots
            )
        };
        Ok(format!(
            "order {index}, twist {twist}, obstruction {:?}, class {class:?}, {status}",
            obstruction.slots
        ))
    }

    fn top_coefficients<'a>(
        &'a self,
        model: &mut Model,
        second: &'a Self,
        retained: usize,
    ) -> Result<(&'a Cochain, &'a Cochain)> {
        if self.grade.order == 0 {
            return Err(Error::plain(
                "a top-coefficient comparison requires positive deformation order",
            ));
        }
        if self.grade != second.grade || !Rc::ptr_eq(&self.complex, &second.complex) {
            return Err(Error::plain(
                "a top-coefficient comparison requires the same deformation type",
            ));
        }
        let index = self.grade.order;
        for (first, second) in self.coefficients[..index - 1]
            .iter()
            .zip(&second.coefficients)
        {
            model.spend(1)?;
            if !Rc::ptr_eq(first, second) && !first.compare(model, second)?.is_eq() {
                return Err(Error::plain(
                    "a top-coefficient comparison requires identical lower coefficients",
                ));
            }
        }
        let first = self.coefficient(index)?;
        let second_cochain = second.coefficient(index)?;
        let retained = retained + self.cells + second.cells;
        let grade = self.grade.hom_grade(index, 1);
        let hom = self.hom(&grade)?;
        let mut difference = Accumulators::new(retained)?;
        hom.accumulate_differential(model, first, &mut difference)?;
        model.spend(difference.cells)?;
        for sum in difference.sums.values_mut() {
            for value in sum.terms.values_mut() {
                *value = value.negate();
            }
        }
        hom.accumulate_differential(model, second_cochain, &mut difference)?;
        if !difference.sums.is_empty() {
            return Err(identity("closed top-coefficient difference"));
        }
        Ok((first, second_cochain))
    }

    pub(crate) fn difference_class(
        &self,
        model: &mut Model,
        second: &Self,
        group: &Group,
    ) -> Result<Class> {
        self.check_group(group, &self.grade.hom_grade(self.grade.order, 1))?;
        let (left, right) = self.top_coefficients(model, second, group.cells())?;
        group.project_difference(model, left, right, self.cells + second.cells)
    }

    pub(crate) fn gauge(&self, model: &mut Model, second: &Self, group: &Group) -> Result<Cochain> {
        self.check_group(group, &self.grade.hom_grade(self.grade.order, 1))?;
        let (left, right) = self.top_coefficients(model, second, group.cells())?;
        let retained = self.cells + second.cells;
        let class = group.project_difference(model, left, right, retained)?;
        require_zero(&class, group, "deformation top-coefficient difference")?;
        // At the highest order, (D+a') (1+w t^m)=(1+w t^m)(D+a)
        // reduces to D_Hom(w)=a_m-a'_m, checked as a wide matrix identity.
        group.primitive_difference(model, left, right, retained)
    }

    pub(crate) fn materialize(&self, model: &mut Model) -> Result<Twist> {
        let layers = self.grade.order + 1;
        let mut realized = Toeplitz::new(model, &self.complex, layers, self.cells, |i| {
            Ok(self.grade.character_at(layers - 1 - i))
        })?;
        if !self.complex.summands().is_empty() {
            for column in 0..layers {
                model.spend(1 + column)?;
                realized.add_base(model, column)?;
                for (distance, cochain) in (1..=column).zip(&self.coefficients) {
                    if cochain.slots.is_empty() {
                        continue;
                    }
                    let grade = self.grade.hom_grade(distance, 1);
                    realized.add_block(
                        model,
                        column - distance,
                        column,
                        self.hom(&grade)?,
                        cochain,
                    )?;
                }
            }
        }
        realized.finish(model)
    }
}

struct Toeplitz<'a> {
    complex: &'a Twist,
    layout: Twist,
    entries: Vec<Entry>,
    retained: usize,
    stride: usize,
}

impl<'a> Toeplitz<'a> {
    fn new(
        model: &mut Model,
        complex: &'a Twist,
        layers: usize,
        retained: usize,
        character: impl Fn(usize) -> Result<usize>,
    ) -> Result<Self> {
        let stride = complex.summands().len();
        let count = stride * layers;
        if count > super::super::MAX_SUMMANDS {
            return Err(Error::plain(format!(
                "deformation model has {count} summands, above the twisted complex limit {}",
                super::super::MAX_SUMMANDS
            )));
        }
        model.spend(1 + count)?;
        let mut summands = Vec::with_capacity(count);
        if stride != 0 {
            for layer in 0..layers {
                let mask = character(layer)?;
                summands.extend(
                    complex
                        .summands()
                        .iter()
                        .map(|&(shift, eta)| (shift, eta ^ mask)),
                );
            }
        }
        let layout = Twist::layout(complex.indices().clone(), summands)?;
        let retained = retained + layout.cells();
        check_storage(retained)?;
        Ok(Self {
            complex,
            layout,
            entries: Vec::new(),
            retained,
            stride,
        })
    }

    fn add_entry(
        &mut self,
        model: &mut Model,
        row: usize,
        column: usize,
        grade: &eab::Grade,
        cochain: &eab::Support,
    ) -> Result<()> {
        if self.layout.entry_grade(row, column)? != *grade {
            return Err(identity("Toeplitz entry type"));
        }
        let cells = eab::cells(cochain);
        model.spend(1 + cells)?;
        self.retained += 8 + cells;
        check_storage(self.retained)?;
        self.entries.push(Entry {
            row,
            column,
            grade: grade.clone(),
            cochain: cochain.clone(),
        });
        Ok(())
    }

    fn add_base(&mut self, model: &mut Model, layer: usize) -> Result<()> {
        let offset = self.stride * layer;
        let complex = self.complex;
        for entry in complex.entries() {
            self.add_entry(
                model,
                offset + entry.row,
                offset + entry.column,
                &entry.grade,
                &entry.cochain,
            )?;
        }
        Ok(())
    }

    fn add_block(
        &mut self,
        model: &mut Model,
        row_layer: usize,
        column_layer: usize,
        hom: Hom<'_>,
        matrix: &Cochain,
    ) -> Result<()> {
        for (slot, support) in &matrix.slots {
            let (row, col) = hom.coordinates(*slot)?;
            self.add_entry(
                model,
                row_layer * self.stride + row,
                column_layer * self.stride + col,
                &hom.required_entry(row, col)?,
                support,
            )?;
        }
        Ok(())
    }

    fn finish(self, model: &mut Model) -> Result<Twist> {
        self.layout.with_entries(model, self.entries)
    }
}

fn live_cells(complex: &Twist, coefficients: &[Rc<Cochain>]) -> Result<usize> {
    let mut cells = 4 + complex.cells();
    check_storage(cells)?;
    for matrix in coefficients {
        cells += 1 + matrix.cells();
        check_storage(cells)?;
    }
    Ok(cells)
}

fn detector(class: &Class, group: &Group) -> Result<Option<String>> {
    if let Some((&index, &value)) = class.free.first_key_value() {
        return Ok(Some(format!(
            "detector Smith f{index} into Z, value {value}"
        )));
    }
    if let Some((&index, &value)) = class.torsion.first_key_value() {
        let order = group.torsion()[index];
        if !(1..order).contains(&value) {
            return Err(identity("canonical torsion detector"));
        }
        let mut gcd = order;
        let mut rest = value;
        while rest != 0 {
            (gcd, rest) = (rest, gcd % rest);
        }
        return Ok(Some(format!(
            "detector Smith t{index} into Z/{order}, value {value}, coordinate order {}",
            order / gcd
        )));
    }
    Ok(None)
}

fn require_zero(class: &Class, group: &Group, context: &str) -> Result<()> {
    if let Some(witness) = detector(class, group)? {
        return Err(Error::plain(format!("nonzero {context}, {witness}")));
    }
    Ok(())
}

fn check_report(cells: usize) -> Result<()> {
    if 512 + 48 * cells > MAX_SHOWN_BYTES {
        return Err(Error::plain(
            "deformation certificate exceeds the report output limit",
        ));
    }
    Ok(())
}

fn identity(detail: &str) -> Error {
    Error::plain(format!("deformation failed the {detail} identity"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::twisted_complex::Group as ModelGroup;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn matrix(entries: &[(usize, usize, i128)]) -> Rc<Cochain> {
        Rc::new(Cochain {
            slots: entries
                .iter()
                .map(|&(row, column, coefficient)| {
                    (4 * row + column, [(vec![].into(), coefficient)].into())
                })
                .collect(),
        })
    }

    fn base(model: &mut Model, modulus: i128) -> Rc<Twist> {
        let layout = ok(Twist::layout(
            [].into(),
            vec![(2, 0), (1, 0), (1, 0), (0, 0)],
        ));
        let entry = Entry {
            row: 0,
            column: 2,
            grade: ok(layout.entry_grade(0, 2)),
            cochain: [(vec![].into(), modulus)].into(),
        };
        Rc::new(ok(layout.with_entries(model, vec![entry])))
    }

    fn jet(
        model: &mut Model,
        complex: &Rc<Twist>,
        coefficients: Vec<Rc<Cochain>>,
    ) -> Result<Deformation> {
        let grade = Grade::new("K".into(), complex, 0, coefficients.len())?;
        Deformation::new(model, complex.clone(), grade, coefficients)
    }

    fn group(model: &mut Model, jet: &Deformation, index: usize, degree: i128) -> Group {
        ok(Group::build(
            model,
            jet.object().clone(),
            jet.object().clone(),
            &jet.grade().hom_grade(index, degree),
        ))
    }

    #[test]
    fn two_order_three_curvatures_give_torsion_obstruction_and_actual_lift() {
        let a1 = matrix(&[(0, 1, 6), (0, 2, 1), (1, 3, 1)]);
        let mut model = Model::new();
        let complex = base(&mut model, 6);
        for (coefficient, obstruction, order, smith) in [(3, 2, 3, 72), (7, 6, 1, 216)] {
            let a2 = matrix(&[(0, 1, coefficient), (2, 3, -1)]);
            let jet = ok(jet(&mut model, &complex, vec![a1.clone(), a2]));
            assert_eq!(
                ok(jet.obstruction(&mut model)),
                *matrix(&[(0, 3, obstruction)])
            );
            let grade = group(&mut model, &jet, 3, 2);
            let model_complex = Rc::new(ok(jet.materialize(&mut model)));
            for degree in [0, 1] {
                let group = ok(ModelGroup::build(
                    &mut model,
                    model_complex.clone(),
                    degree,
                    0,
                ));
                assert_eq!(group.free_rank(), 1);
                assert!(group.torsion().is_empty());
            }
            let h2 = ok(ModelGroup::build(&mut model, model_complex, 2, 0));
            assert_eq!(h2.free_rank(), 0);
            assert_eq!(h2.torsion(), [smith]);
            if order == 3 {
                let report = ok(jet.report(&mut model, &grade));
                assert!(
                    report.contains("Z/6") && report.contains("coordinate order 3"),
                    "{report}"
                );
                assert!(jet.lift(&mut model, &grade).is_err());
                assert!(jet.extend(&mut model, matrix(&[(2, 3, -1)])).is_err());
            } else {
                let next = ok(jet.lift(&mut model, &grade));
                assert_eq!(*ok(next.coefficient(3)).as_ref(), *matrix(&[(2, 3, -1)]));
                let primitive = ok(jet.primitive(&mut model, &grade));
                assert_eq!(primitive, *matrix(&[(2, 3, 1)]));
                assert_eq!(
                    ok(next.truncate(&mut model, 2))
                        .compare(&mut model, &jet)
                        .unwrap_or_else(|e| panic!("{e}")),
                    Ordering::Equal
                );

                let w = matrix(&[(0, 0, -1), (2, 1, 2)]);
                let hom_grade = jet.grade().hom_grade(3, 0);
                let diff = ok(ok(Hom::new(jet.object(), jet.object(), &hom_grade))
                    .differential(&mut model, &w));
                let negative = ok(diff.scale(&mut model, -1));
                let alternative = ok(ok(next.coefficient(3)).add(&mut model, &negative));
                let other = ok(jet.extend(&mut model, Rc::new(alternative)));
                let top = group(&mut model, &next, 3, 1);
                assert!(next.compare(&mut model, &other).is_ok_and(|o| !o.is_eq()));
                assert_eq!(
                    ok(next.difference_class(&mut model, &other, &top)),
                    Class::default()
                );
                let witness = ok(next.gauge(&mut model, &other, &top));
                assert_eq!(
                    ok(ok(Hom::new(jet.object(), jet.object(), &hom_grade))
                        .differential(&mut model, &witness)),
                    diff
                );
                let before = Rc::new(ok(next.materialize(&mut model)));
                let after = Rc::new(ok(other.materialize(&mut model)));
                for realization in [&before, &after] {
                    let h2 = ok(ModelGroup::build(&mut model, realization.clone(), 2, 0));
                    assert_eq!(h2.free_rank(), 0);
                    assert_eq!(h2.torsion(), [216]);
                }
                let mut realized_witness = ok(super::super::identity(&mut model, &before));
                for (slot, support) in &witness.slots {
                    let (row, column) = (slot / 4, slot % 4);
                    realized_witness
                        .slots
                        .push((row * 16 + 12 + column, support.clone()));
                }
                realized_witness.slots.sort_unstable_by_key(|entry| entry.0);
                let map_grade = super::super::Grade {
                    source: "Before".into(),
                    target: "After".into(),
                    degree: 0,
                    twist: 0,
                };
                let realized_map = ok(Hom::new(&before, &after, &map_grade));
                assert!(ok(realized_map.differential(&mut model, &realized_witness))
                    .slots
                    .is_empty());
            }
        }
    }

    #[test]
    fn the_first_nonzero_obstruction_can_occur_at_each_order_four_through_nine() {
        let mut model = Model::new();
        let complex = base(&mut model, 6);
        let a1 = matrix(&[(0, 1, 6), (1, 3, 1)]);
        let a2 = matrix(&[(2, 3, -1)]);
        for order in 4..=9 {
            let mut coefficients = vec![a1.clone(), a2.clone()];
            coefficients.resize_with(order - 2, || Rc::new(Cochain::default()));
            coefficients.push(matrix(&[(0, 1, 2)]));
            let jet = ok(jet(&mut model, &complex, coefficients));
            for k in 2..order - 1 {
                let truncated = ok(jet.truncate(&mut model, k));
                assert!(ok(truncated.obstruction(&mut model)).slots.is_empty());
            }
            assert_eq!(ok(jet.obstruction(&mut model)), *matrix(&[(0, 3, 2)]));
            let group = group(&mut model, &jet, order, 2);
            assert!(ok(jet.report(&mut model, &group)).contains("coordinate order 3"));
        }
    }

    #[test]
    fn odd_character_and_signed_compositions_survive_realization() {
        let mut model = Model::new();
        let complex = Rc::new(ok(Twist::layout([5].into(), vec![(0, 1)])));
        let a1 = Rc::new(Cochain::in_slot(0, [(vec![1].into(), 1)].into()));
        let grade = ok(Grade::new("L".into(), &complex, 1, 1));
        let jet = ok(Deformation::new(&mut model, complex, grade, vec![a1]));
        let group = group(&mut model, &jet, 2, 2);
        assert_eq!(jet.grade().hom_grade(1, 1).twist, 1);
        assert_eq!(jet.grade().hom_grade(2, 2).twist, 0);
        assert_eq!(
            ok(jet.obstruction(&mut model)),
            Cochain::in_slot(0, [(vec![2].into(), 1)].into())
        );
        let report = ok(jet.report(&mut model, &group));
        assert!(report.contains("Z/2"), "{report}");
        let material = ok(jet.materialize(&mut model));
        assert_eq!(material.summands(), [(0, 0), (0, 1)]);
        assert_eq!(material.entry(0, 1).unwrap().grade.twist, 1);
    }

    #[test]
    fn wide_curvature_cancels_before_narrowing_and_realization_is_separately_bounded() {
        let mut model = Model::new();
        let complex = base(&mut model, 2);
        let a1 = matrix(&[(0, 1, i128::MAX), (1, 3, 2)]);
        let a2 = matrix(&[(2, 3, -i128::MAX)]);
        let valid = ok(jet(&mut model, &complex, vec![a1, a2]));
        ok(valid.materialize(&mut model));
        let large = ok(jet(
            &mut model,
            &complex,
            vec![Rc::new(Cochain::default()); 17],
        ));
        assert!(large
            .materialize(&mut model)
            .err()
            .is_some_and(|e| e.message.contains("summands")));
        let group = group(&mut model, &large, 18, 2);
        assert_eq!(ok(large.lift(&mut model, &group)).grade().order, 18);
        assert!(Grade::new("K".into(), &complex, 0, MAX_ORDER + 1).is_err());
    }
}
