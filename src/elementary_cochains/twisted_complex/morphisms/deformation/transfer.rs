//! Coefficientwise transport of Maurer–Cartan jets along native contractions.

use std::rc::Rc;

use super::super::morse::{accumulate_matrix, verify_contraction};
use super::super::perturbation::Contraction;
use super::super::{
    accumulate_composition, check_storage, compose_retained, identity, Accumulators, Cochain,
    Grade, Group, Hom, Twist,
};
use super::{detector, Deformation, Grade as JetGrade};
use crate::error::{Error, Result};
use crate::model::Model;

pub(crate) mod gauges;

type Matrix<'a> = (Hom<'a>, &'a Cochain);
type Objects<'a> = (&'a Twist, &'a Twist);

#[derive(Clone, Copy)]
pub(crate) enum Arrow {
    Inclusion,
    Projection,
    Homotopy,
}

pub(crate) fn target_grade(contraction: &Contraction<'_>, source: &JetGrade) -> Result<JetGrade> {
    if source.object != *contraction.source_name() {
        return Err(Error::plain(
            "deformation transfer requires a jet of the contraction's source object",
        ));
    }
    JetGrade::new(
        contraction.reduced_name().clone(),
        contraction.reduced(),
        source.character,
        source.order,
    )
}

pub(crate) fn map_grade(
    source: &JetGrade,
    target: &JetGrade,
    arrow: Arrow,
    index: usize,
) -> Result<Grade> {
    if index > source.order {
        return Err(Error::plain(format!(
            "deformation transfer map coefficient {index} is outside 0..={}",
            source.order
        )));
    }
    let twist = source.hom_grade(index, 0).twist;
    let (from, to, degree) = match arrow {
        Arrow::Inclusion => (&target.object, &source.object, 0),
        Arrow::Projection => (&source.object, &target.object, 0),
        Arrow::Homotopy => (&source.object, &source.object, -1),
    };
    Ok(Grade {
        source: from.clone(),
        target: to.clone(),
        degree,
        twist,
    })
}

pub(crate) struct Transfer {
    source: Rc<Twist>,
    source_grade: JetGrade,
    reduced: Rc<Deformation>,
    inclusion: Vec<Rc<Cochain>>,
    projection: Vec<Rc<Cochain>>,
    homotopy: Vec<Rc<Cochain>>,
    correction: Cochain,
    source_obstruction: Cochain,
    reduced_obstruction: Cochain,
    obstruction_detector: Option<String>,
    raw_differs: bool,
}

impl Transfer {
    pub(crate) fn build(
        model: &mut Model,
        contraction: &Contraction<'_>,
        jet: &Deformation,
    ) -> Result<Self> {
        Self::build_with_retained(model, contraction, jet, 0)
    }

    fn build_with_retained(
        model: &mut Model,
        contraction: &Contraction<'_>,
        jet: &Deformation,
        other_cells: usize,
    ) -> Result<Self> {
        let input = jet.grade();
        let output = target_grade(contraction, input)?;
        let original = contraction.source();
        let reduced = contraction.reduced();
        if !Rc::ptr_eq(original, jet.object()) {
            return Err(Error::plain(
                "deformation transfer source must be the same declared twisted object",
            ));
        }
        let [i0, p0, h0] = contraction.maps();
        let map_cells = i0.1.cells() + p0.1.cells() + h0.1.cells();
        let fixed = other_cells + jet.cells + reduced.cells() + 2 * map_cells + 6 * (input.order + 1);
        let identity_bound = 1 + (7 + original.indices().len()) * original.summands().len();
        check_storage(fixed + identity_bound)?;
        verify_contraction(model, original, reduced, [i0, p0, h0])?;
        let i_hom = Hom::new(reduced, original, i0.0)?;
        let p_hom = Hom::new(original, reduced, p0.0)?;
        let h_hom = Hom::new(original, original, h0.0)?;
        let a = Family::jet(jet);

        let mut u = vec![Rc::new(identity(model, original)?)];
        let mut inclusion = vec![Rc::new(i0.1.clone())];
        let mut projection = vec![Rc::new(p0.1.clone())];
        let mut homotopy = vec![Rc::new(h0.1.clone())];
        let mut coefficients = Vec::with_capacity(input.order);
        let mut retained = fixed + u[0].cells();
        for index in 1..=input.order {
            let t_grade = input.hom_grade(index, 1);
            let t_hom = Hom::new(original, original, &t_grade)?;
            let term = transfer_term(model, &a, &u, input, t_hom, index, retained)?;
            let live = retained + term.cells();
            let eps =
                project_endomorphism(model, (t_hom, &term), (i_hom, i0.1), (p_hom, p0.1), live)?;
            let live = live + eps.cells();
            let u_grade = input.hom_grade(index, 0);
            let degree_zero = Hom::new(original, original, &u_grade)?;
            let u_m = signed_product(
                model,
                degree_zero,
                (t_hom, &term),
                (h_hom, h0.1),
                true,
                live,
            )?;
            let live = live + u_m.cells();
            let inc = compose_retained(model, (i_hom, i0.1), (degree_zero, &u_m), live)?;
            let live = live + inc.cells();
            let h = compose_retained(model, (h_hom, h0.1), (degree_zero, &u_m), live)?;
            let live = live + h.cells();
            let th = compose_retained(model, (h_hom, h0.1), (t_hom, &term), live)?;
            let p_grade = map_grade(input, &output, Arrow::Projection, index)?;
            let p_out = Hom::new(original, reduced, &p_grade)?;
            let p = signed_product(
                model,
                p_out,
                (degree_zero, &th),
                (p_hom, p0.1),
                true,
                live + th.cells(),
            )?;
            retained = live + p.cells() - term.cells();
            check_storage(retained)?;
            u.push(Rc::new(u_m));
            coefficients.push(Rc::new(eps));
            inclusion.push(Rc::new(inc));
            projection.push(Rc::new(p));
            homotopy.push(Rc::new(h));
        }

        // The source jet has no coefficient at N+1. Its correction term is
        // nevertheless computable from the already known inverse coefficients.
        let next = input.order + 1;
        let t_grade = input.hom_grade(next, 1);
        let t_hom = Hom::new(original, original, &t_grade)?;
        let term = transfer_term(model, &a, &u, input, t_hom, next, retained)?;
        let correction = project_endomorphism(
            model,
            (t_hom, &term),
            (i_hom, i0.1),
            (p_hom, p0.1),
            retained + term.cells(),
        )?;
        retained += correction.cells();
        retained -= u.iter().map(|value| value.cells()).sum::<usize>();
        drop((u, term));

        let reduced = Deformation::new(model, reduced.clone(), output, coefficients)?;
        let i = Family::new(
            (reduced.object(), original),
            i0.0.clone(),
            input.character,
            0,
            &inclusion,
        );
        let p = Family::new(
            (original, reduced.object()),
            p0.0.clone(),
            input.character,
            0,
            &projection,
        );
        let h = Family::new(
            (original, original),
            h0.0.clone(),
            input.character,
            0,
            &homotopy,
        );
        verify_perturbed(
            model,
            &a,
            &Family::jet(&reduced),
            &i,
            &p,
            &h,
            input.order,
            retained,
        )?;

        let source_obstruction = jet.obstruction(model)?;
        let reduced_obstruction = reduced.obstruction(model)?;
        retained += source_obstruction.cells() + reduced_obstruction.cells();
        check_storage(retained)?;
        let [source_deg2, reduced_deg2] =
            [input.hom_grade(next, 2), reduced.grade().hom_grade(next, 2)];
        let source_hom = Hom::new(original, original, &source_deg2)?;
        let projected = project_endomorphism(
            model,
            (source_hom, &source_obstruction),
            (i_hom, i0.1),
            (p_hom, p0.1),
            retained,
        )?;
        let raw_differs = !projected.compare(model, &reduced_obstruction)?.is_eq();
        let w_grade = reduced.grade().hom_grade(next, 1);
        let w_hom = Hom::new(reduced.object(), reduced.object(), &w_grade)?;
        let live = retained + projected.cells();
        let mut sums = Accumulators::new(live)?;
        w_hom.accumulate_differential(model, &correction, &mut sums)?;
        accumulate_matrix(model, &mut sums, &reduced_obstruction, false)?;
        accumulate_matrix(model, &mut sums, &projected, true)?;
        require_zero(&sums, next, "the raw next-obstruction comparison")?;
        drop(sums);

        let obstruction_detector =
            if source_obstruction.slots.is_empty() && reduced_obstruction.slots.is_empty() {
                // Two zero cocycles already give the zero class in each direction.
                None
            } else {
                let group = Group::build_with_retained(
                    model,
                    reduced.object().clone(),
                    reduced.object().clone(),
                    &reduced_deg2,
                    live,
                )?;
                let reduced_class = group.project(model, &reduced_obstruction)?;
                if group.project(model, &projected)? != reduced_class {
                    return Err(identity_error(next, "the reduced Ext² obstruction class"));
                }
                let witness = detector(&reduced_class, &group)?;
                drop((group, projected, reduced_class));
                let output_hom = Hom::new(reduced.object(), reduced.object(), &reduced_deg2)?;
                let lifted = project_endomorphism(
                    model,
                    (output_hom, &reduced_obstruction),
                    (p_hom, p0.1),
                    (i_hom, i0.1),
                    retained,
                )?;
                let group = Group::build_with_retained(
                    model,
                    original.clone(),
                    original.clone(),
                    &source_deg2,
                    retained + lifted.cells(),
                )?;
                if group.project(model, &lifted)? != group.project(model, &source_obstruction)? {
                    return Err(identity_error(next, "the source Ext² obstruction class"));
                }
                witness
            };
        Ok(Self {
            source: original.clone(),
            source_grade: input.clone(),
            reduced: Rc::new(reduced),
            inclusion,
            projection,
            homotopy,
            correction,
            source_obstruction,
            reduced_obstruction,
            obstruction_detector,
            raw_differs,
        })
    }

    pub(crate) fn reduced(&self) -> &Deformation {
        &self.reduced
    }

    pub(crate) fn into_jet(self, model: &mut Model) -> Result<Rc<Deformation>> {
        self.persisted_reduced(model)
    }

    fn persisted_reduced(&self, model: &mut Model) -> Result<Rc<Deformation>> {
        model.allocate(4 + self.reduced.coefficients().len()
            + self.reduced.coefficients().iter().map(|value| value.cells()).sum::<usize>())?;
        Ok(self.reduced.clone())
    }

    pub(crate) fn map(&self, arrow: Arrow, index: usize) -> Result<(Grade, &Rc<Cochain>)> {
        let grade = map_grade(&self.source_grade, self.reduced().grade(), arrow, index)?;
        let series = match arrow {
            Arrow::Inclusion => &self.inclusion,
            Arrow::Projection => &self.projection,
            Arrow::Homotopy => &self.homotopy,
        };
        Ok((grade, &series[index]))
    }

    pub(crate) fn correction(&self) -> &Cochain {
        &self.correction
    }

    pub(crate) fn next(&self, model: &mut Model, input: &Cochain) -> Result<Cochain> {
        let next = self.source_grade.order + 1;
        let source = &self.source;
        let reduced = self.reduced.object();
        let a_grade = self.source_grade.hom_grade(next, 1);
        let a = Hom::new(source, source, &a_grade)?;
        let (ig, i) = self.map(Arrow::Inclusion, 0)?;
        let (pg, p) = self.map(Arrow::Projection, 0)?;
        let retained = source.cells()
            + self.reduced.cells
            + input.cells()
            + self.correction.cells()
            + self.source_obstruction.cells()
            + self.reduced_obstruction.cells()
            + self
                .inclusion
                .iter()
                .chain(&self.projection)
                .chain(&self.homotopy)
                .map(|value| value.cells())
                .sum::<usize>();
        let mut sums = Accumulators::new(retained)?;
        a.accumulate_differential(model, input, &mut sums)?;
        accumulate_matrix(model, &mut sums, &self.source_obstruction, false)?;
        if !sums.sums.is_empty() {
            return Err(Error::plain(
                "next source coefficient does not solve the Maurer–Cartan obstruction",
            ));
        }
        let projected = project_endomorphism(
            model,
            (a, input),
            (Hom::new(reduced, source, &ig)?, i),
            (Hom::new(source, reduced, &pg)?, p),
            retained,
        )?;
        let mut sums = Accumulators::new(retained + projected.cells())?;
        accumulate_matrix(model, &mut sums, &self.correction, false)?;
        accumulate_matrix(model, &mut sums, &projected, false)?;
        let result = sums.finish(model)?;
        let output = self.reduced.grade().hom_grade(next, 1);
        let mut sums = Accumulators::new(retained + result.cells())?;
        Hom::new(reduced, reduced, &output)?.accumulate_differential(model, &result, &mut sums)?;
        accumulate_matrix(model, &mut sums, &self.reduced_obstruction, false)?;
        require_zero(&sums, next, "the transferred Maurer–Cartan extension")?;
        Ok(result)
    }

    pub(crate) fn report(&self) -> String {
        let order = self.source_grade.order + 1;
        let twist = self.source_grade.hom_grade(order, 2).twist;
        let class = self.obstruction_detector.as_ref().map_or_else(
            || "zero".to_owned(),
            |witness| format!("nonzero, {witness}"),
        );
        format!(
            "order {order}, twist {twist}, source raw {}, reduced raw {}, correction {}, raw obstructions {}, Ext² obstruction {class}, verified = yes",
            matrix_kind(&self.source_obstruction), matrix_kind(&self.reduced_obstruction),
            matrix_kind(&self.correction), if self.raw_differs { "differ" } else { "agree" },
        )
    }
}

fn matrix_kind(matrix: &Cochain) -> &str {
    if matrix.slots.is_empty() {
        "zero"
    } else {
        "nonzero"
    }
}

struct Family<'a, 'b> {
    objects: Objects<'a>,
    grade: Grade,
    character: usize,
    first: usize,
    values: &'b [Rc<Cochain>],
}

impl<'a, 'b> Family<'a, 'b> {
    fn new(
        objects: Objects<'a>,
        grade: Grade,
        character: usize,
        first: usize,
        values: &'b [Rc<Cochain>],
    ) -> Self {
        Self {
            objects,
            grade,
            character,
            first,
            values,
        }
    }

    fn jet(jet: &'a Deformation) -> Family<'a, 'a> {
        let object = jet.object().as_ref();
        let grade = jet.grade();
        Family::new(
            (object, object),
            grade.hom_grade(0, 1),
            grade.character,
            1,
            jet.coefficients(),
        )
    }

    fn grade(&self, index: usize) -> Grade {
        Grade {
            twist: if index & 1 != 0 { self.character } else { 0 },
            ..self.grade.clone()
        }
    }

    fn term(&self, index: usize) -> Option<(Grade, &'b Cochain)> {
        let value = self.values.get(index.checked_sub(self.first)?)?;
        Some((self.grade(index), value))
    }

    fn hom<'g>(&self, grade: &'g Grade) -> Result<Hom<'g>>
    where
        'a: 'g,
    {
        Hom::new(self.objects.0, self.objects.1, grade)
    }
}

fn convolve(
    model: &mut Model,
    sum: &mut Accumulators,
    output: Hom<'_>,
    first: &Family<'_, '_>,
    then: &Family<'_, '_>,
    index: usize,
    negative: bool,
) -> Result<()> {
    model.spend(1 + index)?;
    for i in 0..=index {
        let (Some((ag, a)), Some((bg, b))) = (first.term(i), then.term(index - i)) else {
            continue;
        };
        if a.slots.is_empty() || b.slots.is_empty() {
            continue;
        }
        accumulate_composition(
            model,
            sum,
            output,
            (first.hom(&ag)?, a),
            (then.hom(&bg)?, b),
            negative,
        )?;
    }
    Ok(())
}

fn transfer_term(
    model: &mut Model,
    a: &Family<'_, '_>,
    u: &[Rc<Cochain>],
    input: &JetGrade,
    output: Hom<'_>,
    index: usize,
    retained: usize,
) -> Result<Cochain> {
    let u = Family::new(a.objects, input.hom_grade(0, 0), input.character, 0, u);
    let mut sums = Accumulators::new(retained)?;
    convolve(model, &mut sums, output, &u, a, index, false)?;
    sums.finish(model)
}

fn signed_product(
    model: &mut Model,
    output: Hom<'_>,
    first: Matrix<'_>,
    then: Matrix<'_>,
    negative: bool,
    retained: usize,
) -> Result<Cochain> {
    let mut sums = Accumulators::new(retained)?;
    accumulate_composition(model, &mut sums, output, first, then, negative)?;
    sums.finish(model)
}

fn project_endomorphism(
    model: &mut Model,
    value: Matrix<'_>,
    inclusion: Matrix<'_>,
    projection: Matrix<'_>,
    retained: usize,
) -> Result<Cochain> {
    let grade = inclusion.0.grade().compose(value.0.grade())?;
    let hom = Hom::new(inclusion.0.source, value.0.target, &grade)?;
    let placed = compose_retained(model, inclusion, value, retained)?;
    compose_retained(model, (hom, &placed), projection, retained)
}

fn verify_perturbed(
    model: &mut Model,
    a: &Family<'_, '_>,
    e: &Family<'_, '_>,
    i: &Family<'_, '_>,
    p: &Family<'_, '_>,
    h: &Family<'_, '_>,
    order: usize,
    retained: usize,
) -> Result<()> {
    for m in 1..=order {
        verify_chain_map(model, i, e, a, m, retained, "the perturbed inclusion")?;
        verify_chain_map(model, p, a, e, m, retained, "the perturbed projection")?;
        verify_zero_product(model, i, p, m, retained, "PI = id")?;
        {
            let (grade, entry) = h
                .term(m)
                .ok_or_else(|| identity_error(m, "the homotopy index"))?;
            let output = grade.next()?;
            let output = h.hom(&output)?;
            let mut sums = Accumulators::new(retained)?;
            h.hom(&grade)?
                .accumulate_differential(model, entry, &mut sums)?;
            convolve(model, &mut sums, output, a, h, m, false)?;
            convolve(model, &mut sums, output, h, a, m, false)?;
            convolve(model, &mut sums, output, p, i, m, false)?;
            require_zero(&sums, m, "IP + dH = id")?;
        }
        verify_zero_product(model, h, h, m, retained, "H² = 0")?;
        verify_zero_product(model, h, p, m, retained, "PH = 0")?;
        verify_zero_product(model, i, h, m, retained, "HI = 0")?;
    }
    Ok(())
}

fn verify_chain_map(
    model: &mut Model,
    map: &Family<'_, '_>,
    source: &Family<'_, '_>,
    target: &Family<'_, '_>,
    index: usize,
    retained: usize,
    law: &str,
) -> Result<()> {
    let (grade, input) = map
        .term(index)
        .ok_or_else(|| identity_error(index, "a chain-map coefficient index"))?;
    let output = grade.next()?;
    let output = map.hom(&output)?;
    let mut sums = Accumulators::new(retained)?;
    map.hom(&grade)?
        .accumulate_differential(model, input, &mut sums)?;
    convolve(model, &mut sums, output, map, target, index, false)?;
    convolve(model, &mut sums, output, source, map, index, true)?;
    require_zero(&sums, index, law)
}

fn verify_zero_product(
    model: &mut Model,
    first: &Family<'_, '_>,
    then: &Family<'_, '_>,
    index: usize,
    retained: usize,
    law: &str,
) -> Result<()> {
    let grade = first.grade(0).compose(&then.grade(index))?;
    let output = Hom::new(first.objects.0, then.objects.1, &grade)?;
    let mut sums = Accumulators::new(retained)?;
    convolve(model, &mut sums, output, first, then, index, false)?;
    require_zero(&sums, index, law)
}

fn require_zero(sums: &Accumulators, index: usize, law: &str) -> Result<()> {
    if sums.sums.is_empty() {
        Ok(())
    } else {
        Err(identity_error(index, law))
    }
}

fn identity_error(index: usize, law: &str) -> Error {
    Error::plain(format!(
        "deformation transfer failed to verify {law} at order {index}"
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::twisted_complex::morphisms::morse::Morse;
    use crate::elementary_cochains::twisted_complex::{Entry, Group as ComplexGroup};

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn matrix(columns: usize, entries: &[(usize, usize, i128)]) -> Cochain {
        Cochain {
            slots: entries
                .iter()
                .map(|&(row, column, coefficient)| {
                    (columns * row + column, [([].into(), coefficient)].into())
                })
                .collect(),
        }
    }

    fn reduce(
        model: &mut Model,
        shifts: &[usize],
        entries: &[(usize, usize, i128)],
        matching: &[(usize, usize)],
    ) -> Morse {
        let layout = ok(Twist::layout(
            [].into(),
            shifts.iter().map(|&shift| (shift, 0)).collect(),
        ));
        let entries = entries
            .iter()
            .map(|&(row, column, coefficient)| Entry {
                row,
                column,
                grade: ok(layout.entry_grade(row, column)),
                cochain: [([].into(), coefficient)].into(),
            })
            .collect();
        let source = Rc::new(ok(layout.with_entries(model, entries)));
        ok(Morse::build(
            model,
            "R".into(),
            "K".into(),
            source,
            matching,
        ))
    }

    fn make_jet(
        model: &mut Model,
        object: &Rc<Twist>,
        name: &str,
        character: usize,
        coefficients: Vec<Cochain>,
    ) -> Deformation {
        let grade = ok(JetGrade::new(
            name.into(),
            object,
            character,
            coefficients.len(),
        ));
        ok(Deformation::new(
            model,
            object.clone(),
            grade,
            coefficients.into_iter().map(Rc::new).collect(),
        ))
    }

    #[test]
    fn transfer_compares_different_raw_obstructions_using_a_nonclosed_correction() {
        let mut model = Model::new();
        let reduction = reduce(
            &mut model,
            &[2, 1, 1, 0, 1, 0],
            &[(0, 2, 6), (4, 5, 1)],
            &[(4, 5)],
        );
        let contraction = Contraction::from(&reduction);
        for coefficient in [2, 6] {
            let first = matrix(
                6,
                &[
                    (0, 1, coefficient),
                    (0, 4, -6),
                    (1, 3, 1),
                    (2, 5, 1),
                    (4, 3, 1),
                ],
            );
            let jet = make_jet(&mut model, reduction.source(), "K", 0, vec![first]);
            let transfer = ok(Transfer::build(&mut model, &contraction, &jet));
            let output = transfer.reduced();
            assert_eq!(
                **ok(output.coefficient(1)),
                matrix(4, &[(0, 1, coefficient), (1, 3, 1)])
            );
            let source = if coefficient == 2 {
                matrix(6, &[(0, 3, -4)])
            } else {
                Cochain::default()
            };
            assert_eq!(transfer.source_obstruction, source);
            assert_eq!(
                transfer.reduced_obstruction,
                matrix(4, &[(0, 3, coefficient)])
            );
            assert_eq!(*transfer.correction(), matrix(4, &[(2, 3, -1)]));
            let w_grade = output.grade().hom_grade(2, 1);
            let method = ok(Hom::new(output.object(), output.object(), &w_grade));
            assert_eq!(
                ok(method.differential(&mut model, transfer.correction())),
                matrix(4, &[(0, 3, -6)])
            );
            let next = transfer.next(&mut model, &Cochain::default());
            if coefficient == 2 {
                assert!(transfer.report().contains("coordinate order 3"));
                assert!(next.is_err());
            } else {
                assert!(transfer.report().contains("Ext² obstruction zero"));
                assert_eq!(ok(next), *transfer.correction());
                let source_next = matrix(6, &[(0, 1, 1)]);
                let resulting_coefficient = ok(transfer.next(&mut model, &source_next));
                assert_eq!(resulting_coefficient, matrix(4, &[(0, 1, 1), (2, 3, -1)]));
                let extension = ok(jet.extend(&mut model, Rc::new(source_next)));
                let transferred_extension =
                    ok(Transfer::build(&mut model, &contraction, &extension));
                assert_eq!(
                    **ok(transferred_extension.reduced().coefficient(2)),
                    resulting_coefficient
                );
            }
        }
    }

    #[test]
    fn two_morse_pivots_give_a_cubic_transfer_with_signed_map_coefficients() {
        let mut model = Model::new();
        let reduction = reduce(
            &mut model,
            &[1, 1, 1, 0, 0, 0],
            &[(1, 4, 1), (2, 5, 1)],
            &[(1, 4), (2, 5)],
        );
        let contraction = Contraction::from(&reduction);
        let a = matrix(6, &[(0, 4, 2), (1, 5, 3), (2, 3, 5)]);
        let jet = make_jet(
            &mut model,
            reduction.source(),
            "K",
            0,
            vec![
                a,
                Cochain::default(),
                Cochain::default(),
                Cochain::default(),
            ],
        );
        let transfer = ok(Transfer::build(&mut model, &contraction, &jet));
        for order in 1..=4 {
            let expected = if order == 3 {
                matrix(2, &[(0, 1, 30)])
            } else {
                Cochain::default()
            };
            assert_eq!(**ok(transfer.reduced().coefficient(order)), expected);
        }
        for (arrow, order, expected) in [
            (Arrow::Inclusion, 1, matrix(2, &[(5, 1, -5)])),
            (Arrow::Inclusion, 2, matrix(2, &[(4, 1, 15)])),
            (Arrow::Homotopy, 1, matrix(6, &[(4, 2, -3)])),
            (Arrow::Projection, 1, matrix(6, &[(0, 1, -2)])),
            (Arrow::Projection, 2, matrix(6, &[(0, 2, 6)])),
        ] {
            assert_eq!(**ok(transfer.map(arrow, order)).1, expected);
        }
        let materialized = Rc::new(ok(transfer.reduced().materialize(&mut model)));
        let group = ok(ComplexGroup::build(&mut model, materialized, 1, 0));
        assert_eq!(group.free_rank(), 3);
        assert_eq!(group.torsion(), &[30, 30]);
    }

    #[test]
    fn full_mask_width_zero_jet_needs_no_obstruction_reduction() {
        let model = &mut Model::new();
        let indices = (0..usize::BITS as usize).collect::<Vec<_>>().into();
        let layout = ok(Twist::layout(indices, vec![(0, 0)]));
        let object = Rc::new(ok(layout.with_entries(model, vec![])));
        let reduction = ok(Morse::build(model, "R".into(), "K".into(), object, &[]));
        let contraction = Contraction::from(&reduction);
        let jet = make_jet(model, reduction.source(), "K", usize::MAX, vec![]);
        let transfer = ok(Transfer::build(model, &contraction, &jet));
        assert_eq!(transfer.reduced().grade().character, usize::MAX);
        assert!(transfer.report().contains("Ext² obstruction zero"));
    }

    #[test]
    fn transfer_preserves_nonzero_formal_character_and_the_empty_jet() {
        let model = &mut Model::new();
        let layout = ok(Twist::layout([7].into(), vec![(0, 0)]));
        let object = Rc::new(ok(layout.with_entries(model, vec![])));
        let reduction = ok(Morse::build(model, "R".into(), "K".into(), object, &[]));
        let contraction = Contraction::from(&reduction);
        let empty = make_jet(model, reduction.source(), "K", 1, vec![]);
        let transfer = ok(Transfer::build(model, &contraction, &empty));
        assert_eq!(transfer.reduced().grade().character, 1);
        assert_eq!(transfer.reduced().grade().order, 0);
        assert_eq!(ok(transfer.map(Arrow::Homotopy, 0)).0.twist, 0);
        assert!(transfer.map(Arrow::Inclusion, 1).is_err());
        assert!(transfer.report().contains("order 1, twist 1"));
        let euler = Cochain::in_slot(0, [([1].into(), 1)].into());
        let jet = make_jet(model, reduction.source(), "K", 1, vec![euler.clone()]);
        let transfer = ok(Transfer::build(model, &contraction, &jet));
        assert_eq!(**ok(transfer.reduced().coefficient(1)), euler);
        assert_eq!(ok(transfer.map(Arrow::Homotopy, 1)).0.twist, 1);
        assert!(transfer.report().contains("order 2, twist 0"));
        let other = make_jet(model, reduction.source(), "Other", 1, vec![]);
        assert!(Transfer::build(model, &contraction, &other).is_err());
    }
}
