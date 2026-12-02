//! Formal gauge transport and relative homotopies over a fixed contraction.

use super::super::super::gauge::{self, polynomial_cells, Differential, Gauge, LinearDecision};
use super::*;
use crate::model::MAX_SHOWN_BYTES;

fn invalid(detail: &str) -> Error {
    Error::plain(format!("formal gauge transport {detail}"))
}

fn input_cells(gauge: &Gauge) -> usize {
    gauge.source().cells + gauge.target().cells + polynomial_cells(gauge.coefficients())
}

pub(crate) fn homotopy_grade(grade: &JetGrade, index: usize) -> Result<Grade> {
    if index > grade.order {
        return Err(invalid(&format!(
            "homotopy coefficient {index} is outside 0..={}",
            grade.order
        )));
    }
    Ok(grade.hom_grade(index, -1))
}

struct Polynomial<'a> {
    objects: Objects<'a>,
    grade: Grade,
    character: usize,
    values: Vec<Rc<Cochain>>,
}

impl<'a> Polynomial<'a> {
    fn family(&self) -> Family<'a, '_> {
        Family::new(
            self.objects,
            self.grade.clone(),
            self.character,
            0,
            &self.values,
        )
    }

    fn positive(&self) -> &[Rc<Cochain>] {
        &self.values[1..]
    }
}

fn arrow(transfer: &Transfer, arrow: Arrow) -> Result<Family<'_, '_>> {
    let original = transfer.source.as_ref();
    let reduced = transfer.reduced.object().as_ref();
    let (objects, values) = match arrow {
        Arrow::Inclusion => ((reduced, original), &transfer.inclusion),
        Arrow::Projection => ((original, reduced), &transfer.projection),
        Arrow::Homotopy => ((original, original), &transfer.homotopy),
    };
    let grade = map_grade(&transfer.source_grade, transfer.reduced.grade(), arrow, 0)?;
    Ok(Family::new(
        objects,
        grade,
        transfer.source_grade.character,
        0,
        values,
    ))
}

struct Workspace<'a> {
    model: &'a mut Model,
    order: usize,
    retained: usize,
}

impl<'a> Workspace<'a> {
    fn new(model: &'a mut Model, grade: &JetGrade, retained: usize) -> Result<Self> {
        check_storage(retained)?;
        Ok(Self {
            model,
            order: grade.order,
            retained,
        })
    }

    fn retain(&mut self, cells: usize) -> Result<()> {
        self.retained += cells;
        check_storage(self.retained)
    }

    fn prepare<const N: usize>(
        &mut self,
        contraction: &Contraction<'_>,
        jets: [&Deformation; N],
    ) -> Result<[Rc<Transfer>; N]> {
        let mut transfers: Vec<Rc<Transfer>> = Vec::with_capacity(N);
        for (index, jet) in jets.iter().enumerate() {
            let mut prepared = None;
            for (earlier, value) in jets[..index].iter().zip(&transfers) {
                if gauge::jets_equal(self.model, jet, earlier)? {
                    prepared = Some(value.clone());
                    break;
                }
            }
            let transfer = match prepared {
                Some(transfer) => transfer,
                None => {
                    let transfer =
                        Transfer::build_with_retained(self.model, contraction, jet, self.retained)?;
                    self.retain(
                        transfer.reduced.cells
                            + polynomial_cells(&transfer.inclusion)
                            + polynomial_cells(&transfer.projection)
                            + polynomial_cells(&transfer.homotopy)
                            + transfer.correction.cells()
                            + transfer.source_obstruction.cells()
                            + transfer.reduced_obstruction.cells()
                            + transfer
                                .obstruction_detector
                                .as_ref()
                                .map_or(0, String::len),
                    )?;
                    Rc::new(transfer)
                }
            };
            transfers.push(transfer);
        }
        transfers
            .try_into()
            .map_err(|_| invalid("lost a prepared jet"))
    }

    fn gauge<'b>(&mut self, gauge: &'b Gauge) -> Result<Polynomial<'b>> {
        let object = gauge.source().object().as_ref();
        self.retain(2 + self.order + (7 + object.indices().len()) * object.summands().len())?;
        let constant = Rc::new(identity(self.model, object)?);
        let mut values = Vec::with_capacity(1 + self.order);
        values.push(constant);
        values.extend(gauge.coefficients().iter().cloned());
        Ok(Polynomial {
            objects: (object, object),
            grade: gauge.grade().hom_grade(0, 0),
            character: gauge.grade().character,
            values,
        })
    }

    fn coefficients(
        &mut self,
        mut compute: impl FnMut(&mut Model, &mut Accumulators, usize) -> Result<()>,
    ) -> Result<Vec<Rc<Cochain>>> {
        self.retain(self.order + 2)?;
        let mut coefficients = Vec::with_capacity(1 + self.order);
        for index in 0..=self.order {
            let mut sums = Accumulators::new(self.retained)?;
            compute(self.model, &mut sums, index)?;
            let value = sums.finish(self.model)?;
            self.retain(1 + value.cells())?;
            coefficients.push(Rc::new(value));
        }
        Ok(coefficients)
    }

    fn product<'b>(
        &mut self,
        first: &Family<'b, '_>,
        then: &Family<'b, '_>,
    ) -> Result<Polynomial<'b>> {
        self.product_with(first, then, |_, _, _| Ok(()))
    }

    fn product_with<'b>(
        &mut self,
        first: &Family<'b, '_>,
        then: &Family<'b, '_>,
        mut extra: impl FnMut(&mut Model, &mut Accumulators, usize) -> Result<()>,
    ) -> Result<Polynomial<'b>> {
        if first.grade.target != then.grade.source
            || !std::ptr::eq(first.objects.1, then.objects.0)
            || first.character != then.character
        {
            return Err(invalid("has incompatible formal factors"));
        }
        let objects = (first.objects.0, then.objects.1);
        let grade = Grade {
            source: first.grade.source.clone(),
            target: then.grade.target.clone(),
            degree: first
                .grade
                .degree
                .checked_add(then.grade.degree)
                .ok_or_else(|| invalid("degree is out of range"))?,
            twist: 0,
        };
        let character = first.character;
        let shape = Family::new(objects, grade.clone(), character, 0, &[]);
        let values = self.coefficients(|model, sums, index| {
            let grade = shape.grade(index);
            convolve(model, sums, shape.hom(&grade)?, first, then, index, false)?;
            extra(model, sums, index)
        })?;
        Ok(Polynomial {
            objects,
            grade,
            character,
            values,
        })
    }

    fn gauge_from(
        &mut self,
        series: &Polynomial<'_>,
        source: Rc<Deformation>,
        target: Rc<Deformation>,
    ) -> Result<Gauge> {
        let (name, object) = (&source.grade().object, source.object().as_ref());
        self.retain(1 + (7 + object.indices().len()) * object.summands().len())?;
        if series.grade.degree != 0
            || &series.grade.source != name
            || &series.grade.target != &target.grade().object
            || !std::ptr::eq(series.objects.0, object)
            || !std::ptr::eq(series.objects.1, target.object().as_ref())
            || series.character != source.grade().character
            || series.values[0].as_ref() != &identity(self.model, object)?
        {
            return Err(invalid(
                "failed to verify the identity constant coefficient",
            ));
        }
        self.model.allocate(polynomial_cells(series.positive()))?;
        let gauge = Gauge::new_with_retained(
            self.model,
            source,
            target,
            series.positive().to_vec(),
            self.retained,
        )?;
        gauge.inverse_with_retained(self.model, self.retained)?;
        Ok(gauge)
    }

    fn transport<'b>(
        &mut self,
        source: &'b Transfer,
        target: &'b Transfer,
        gauge: &Family<'b, '_>,
    ) -> Result<Polynomial<'b>> {
        let into = self.product(&arrow(source, Arrow::Inclusion)?, gauge)?;
        self.product(&into.family(), &arrow(target, Arrow::Projection)?)
    }

    fn lift<'b>(
        &mut self,
        source: (&Deformation, &'b Transfer),
        target: (&Deformation, &'b Transfer),
        gauge: &Family<'b, '_>,
    ) -> Result<Polynomial<'b>> {
        let into = self.product(&arrow(source.1, Arrow::Projection)?, gauge)?;
        let differential = Differential::new(source.0, target.0, -1)?;
        let constant = source.1.map(Arrow::Homotopy, 0)?.1;
        self.product_with(
            &into.family(),
            &arrow(target.1, Arrow::Inclusion)?,
            |model, sums, index| differential.block(model, sums, index, 0, constant),
        )
    }

    fn homotopy(
        &mut self,
        source: &Deformation,
        target: &Deformation,
        values: Vec<Rc<Cochain>>,
        positive: &Polynomial<'_>,
        negative: &Polynomial<'_>,
    ) -> Result<Homotopy> {
        if !values[0].slots.is_empty() || positive.values[0] != negative.values[0] {
            return Err(invalid(
                "failed to verify the relative constant coefficient",
            ));
        }
        Differential::new(source, target, -1)?.verify_with_retained(
            self.model,
            &values[1..],
            positive.positive(),
            negative.positive(),
            self.retained,
        )?;
        Ok(Homotopy { values })
    }
}

fn same_reduced_endpoints(
    model: &mut Model,
    source: &Transfer,
    target: &Transfer,
    gauge: &Gauge,
) -> Result<()> {
    if !gauge::jets_equal(model, source.reduced(), gauge.source())?
        || !gauge::jets_equal(model, target.reduced(), gauge.target())?
    {
        return Err(invalid("lift requires the reduced source and target jets"));
    }
    Ok(())
}

pub(crate) fn transfer(
    model: &mut Model,
    contraction: &Contraction<'_>,
    gauge: &Gauge,
) -> Result<Gauge> {
    let mut work = Workspace::new(model, gauge.grade(), input_cells(gauge))?;
    let [source, target] = work.prepare(contraction, [gauge.source(), gauge.target()])?;
    let original = work.gauge(gauge)?;
    let carried = work.transport(&source, &target, &original.family())?;
    let from = source.persisted_reduced(work.model)?;
    let to = target.persisted_reduced(work.model)?;
    work.gauge_from(&carried, from, to)
}

pub(crate) fn lift(
    model: &mut Model,
    contraction: &Contraction<'_>,
    source: Rc<Deformation>,
    target: Rc<Deformation>,
    gauge: &Gauge,
) -> Result<Gauge> {
    gauge::require_grade(&source, &target)?;
    let mut work = Workspace::new(
        model,
        source.grade(),
        source.cells + target.cells + input_cells(gauge),
    )?;
    let [a, b] = work.prepare(contraction, [&source, &target])?;
    same_reduced_endpoints(work.model, &a, &b, gauge)?;
    let reduced = work.gauge(gauge)?;
    let carried = work.lift((&source, &a), (&target, &b), &reduced.family())?;
    work.gauge_from(&carried, source, target)
}

pub(crate) fn composition(
    model: &mut Model,
    contraction: &Contraction<'_>,
    first: &Gauge,
    then: &Gauge,
) -> Result<Homotopy> {
    if !gauge::jets_equal(model, first.target(), then.source())? {
        return Err(invalid("composition requires equal middle jets"));
    }
    let mut work = Workspace::new(model, first.grade(), input_cells(first) + input_cells(then))?;
    let [a, b, c] = work.prepare(contraction, [first.source(), first.target(), then.target()])?;
    let x = work.gauge(first)?;
    let y = work.gauge(then)?;
    let yx = work.product(&x.family(), &y.family())?;
    let positive = work.transport(&a, &c, &yx.family())?;
    let tx = work.transport(&a, &b, &x.family())?;
    let ty = work.transport(&b, &c, &y.family())?;
    let negative = work.product(&tx.family(), &ty.family())?;

    let xi = work.product(&arrow(&a, Arrow::Inclusion)?, &x.family())?;
    let hxi = work.product(&xi.family(), &arrow(&b, Arrow::Homotopy)?)?;
    let yhxi = work.product(&hxi.family(), &y.family())?;
    let witness = work.product(&yhxi.family(), &arrow(&c, Arrow::Projection)?)?;
    work.homotopy(
        a.reduced(),
        c.reduced(),
        witness.values,
        &positive,
        &negative,
    )
}

pub(crate) fn transfer_lift(
    model: &mut Model,
    contraction: &Contraction<'_>,
    source: &Deformation,
    target: &Deformation,
    gauge: &Gauge,
) -> Result<Homotopy> {
    gauge::require_grade(source, target)?;
    let mut work = Workspace::new(
        model,
        source.grade(),
        source.cells + target.cells + input_cells(gauge),
    )?;
    let [a, b] = work.prepare(contraction, [source, target])?;
    same_reduced_endpoints(work.model, &a, &b, gauge)?;
    let v = work.gauge(gauge)?;
    let lv = work.lift((source, &a), (target, &b), &v.family())?;
    let positive = work.transport(&a, &b, &lv.family())?;
    let h = a.map(Arrow::Homotopy, 0)?;
    let object = source.object().as_ref();
    let constant = Family::new(
        (object, object),
        h.0,
        source.grade().character,
        0,
        std::slice::from_ref(h.1),
    );
    let hi = work.product(&arrow(&a, Arrow::Inclusion)?, &constant)?;
    let witness = work.product(&hi.family(), &arrow(&b, Arrow::Projection)?)?;
    work.homotopy(a.reduced(), b.reduced(), witness.values, &positive, &v)
}

pub(crate) fn lift_transfer(
    model: &mut Model,
    contraction: &Contraction<'_>,
    g: &Gauge,
) -> Result<Homotopy> {
    let mut work = Workspace::new(model, g.grade(), input_cells(g))?;
    let (source, target) = (g.source(), g.target());
    let [a, b] = work.prepare(contraction, [source, target])?;
    let u = work.gauge(g)?;
    let tu = work.transport(&a, &b, &u.family())?;
    let negative = work.lift((source, &a), (target, &b), &tu.family())?;

    let hb_u = work.product(&u.family(), &arrow(&b, Arrow::Homotopy)?)?;
    let u_ha = work.product(&arrow(&a, Arrow::Homotopy)?, &u.family())?;
    let pb_u_ha = work.product(&u_ha.family(), &arrow(&b, Arrow::Projection)?)?;
    let ib_pb_u_ha = work.product(&pb_u_ha.family(), &arrow(&b, Arrow::Inclusion)?)?;
    let h = a.map(Arrow::Homotopy, 0)?.1;
    let values = work.coefficients(|model, sums, index| {
        accumulate_matrix(model, sums, &hb_u.values[index], false)?;
        accumulate_matrix(model, sums, &ib_pb_u_ha.values[index], false)?;
        if index == 0 {
            accumulate_matrix(model, sums, h, true)?;
        }
        Ok(())
    })?;
    work.homotopy(source, target, values, &u, &negative)
}

pub(crate) struct Homotopy {
    values: Vec<Rc<Cochain>>,
}

impl Homotopy {
    pub(crate) fn coefficient(&self, model: &mut Model, index: usize) -> Result<Rc<Cochain>> {
        let value = self
            .values
            .get(index)
            .ok_or_else(|| invalid("homotopy coefficient is out of range"))?;
        model.allocate(1 + value.cells())?;
        Ok(value.clone())
    }

    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        let cells = polynomial_cells(&self.values);
        if 60 + 45 * cells > MAX_SHOWN_BYTES {
            return Err(invalid("homotopy witness exceeds the output limit"));
        }
        model.spend(cells)?;
        let coefficients: Vec<_> = self.values.iter().map(|value| &value.slots).collect();
        Ok(format!(
            "relative homotopy, coefficients [W0, W1, ...] = {coefficients:?}, verified = yes"
        ))
    }
}

pub(crate) enum RelativeDecision {
    Homotopy(Homotopy),
    Obstruction(gauge::Detector),
}

pub(crate) fn relative(
    model: &mut Model,
    first: &Gauge,
    second: &Gauge,
) -> Result<RelativeDecision> {
    if !gauge::jets_equal(model, first.source(), second.source())?
        || !gauge::jets_equal(model, first.target(), second.target())?
    {
        return Err(invalid(
            "relative homotopy requires equal source and target jets",
        ));
    }
    match gauge::solve_linear(
        model,
        first.source(),
        first.target(),
        -1,
        first.coefficients(),
        second.coefficients(),
    )? {
        LinearDecision::Solution(coefficients) => {
            model.spend(2 + coefficients.len())?;
            let mut values = Vec::with_capacity(1 + coefficients.len());
            values.push(Rc::default());
            values.extend(coefficients);
            Ok(RelativeDecision::Homotopy(Homotopy { values }))
        }
        LinearDecision::Obstruction(detector) => Ok(RelativeDecision::Obstruction(detector)),
    }
}
