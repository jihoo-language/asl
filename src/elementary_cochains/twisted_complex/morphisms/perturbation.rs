//! Integral Basic Perturbation Lemma for checked native contractions.

use std::collections::BTreeSet;
use std::rc::Rc;

use super::morse::{accumulate_matrix, verify_contraction, Morse};
use super::{
    accumulate_composition, compose_retained, identity, Accumulators, Cochain, Grade, Hom, Twist,
};
use crate::elementary_cochains::{check_storage, twisted_complex::Entry};
use crate::error::{Error, Result};
use crate::model::Model;

type Typed<'a> = (&'a Grade, &'a Cochain);
type Matrix<'a> = (Hom<'a>, &'a Cochain);
type Map = (Grade, Rc<Cochain>);

#[derive(Clone, Copy)]
pub(crate) enum Arrow {
    Inclusion,
    Projection,
    Homotopy,
    Inverse,
    Transfer,
    Correction,
}

pub(crate) struct Contraction<'a> {
    source: &'a Rc<Twist>,
    reduced: &'a Rc<Twist>,
    inclusion: Typed<'a>,
    projection: Typed<'a>,
    homotopy: Typed<'a>,
}

pub(crate) enum Input {
    Morse(Rc<Morse>),
    Perturbation(Rc<Perturbation>),
}

impl Input {
    pub(crate) fn contraction(&self) -> Contraction<'_> {
        match self {
            Self::Morse(morse) => morse.as_ref().into(),
            Self::Perturbation(perturbation) => perturbation.contraction(),
        }
    }
}

impl<'a> From<&'a Morse> for Contraction<'a> {
    fn from(morse: &'a Morse) -> Self {
        Self {
            source: morse.source(),
            reduced: morse.object(),
            inclusion: morse.inclusion(),
            projection: morse.projection(),
            homotopy: morse.homotopy(),
        }
    }
}

impl Contraction<'_> {
    pub(crate) fn source_name(&self) -> &Rc<str> {
        &self.homotopy.0.source
    }

    pub(crate) fn reduced_name(&self) -> &Rc<str> {
        &self.inclusion.0.source
    }

    pub(crate) fn source(&self) -> &Rc<Twist> {
        self.source
    }

    pub(crate) fn reduced(&self) -> &Rc<Twist> {
        self.reduced
    }

    pub(crate) fn maps(&self) -> [Typed<'_>; 3] {
        [self.inclusion, self.projection, self.homotopy]
    }

    fn cells(&self) -> usize {
        self.source.cells()
            + self.reduced.cells()
            + self.inclusion.1.cells()
            + self.projection.1.cells()
            + self.homotopy.1.cells()
    }
}

pub(crate) enum Certificate<'a> {
    Nilpotent(usize),
    Inverse((&'a Grade, &'a Rc<Cochain>)),
}

#[derive(Clone, Copy)]
enum Verified {
    Nilpotent(usize),
    Inverse,
}

pub(crate) struct Perturbation {
    source: Reindexed,
    reduced: Reindexed,
    certificate: Verified,
    inclusion: Map,
    projection: Map,
    homotopy: Map,
    inverse: Map,
    transfer: Map,
    correction: Map,
}

impl Perturbation {
    pub(crate) fn build(
        model: &mut Model,
        source_name: Rc<str>,
        reduced_name: Rc<str>,
        old: Contraction<'_>,
        delta: Typed<'_>,
        certificate: Certificate<'_>,
    ) -> Result<Self> {
        if source_name == reduced_name
            || [&source_name, &reduced_name]
                .iter()
                .any(|name| *name == old.source_name() || *name == old.reduced_name())
        {
            return Err(Error::plain(
                "perturbation requires two distinct fresh complex names",
            ));
        }
        if *delta.0 != grade(old.source_name(), old.source_name(), 1) {
            return Err(Error::plain(
                "perturbation requires a degree-one untwisted endomorphism of the source",
            ));
        }
        let retained = old.cells() + delta.1.cells();
        let d = (Hom::new(old.source, old.source, delta.0)?, delta.1);
        verify_mc(model, d, retained, "source perturbation")?;

        let i = (
            Hom::new(old.reduced, old.source, old.inclusion.0)?,
            old.inclusion.1,
        );
        let p = (
            Hom::new(old.source, old.reduced, old.projection.0)?,
            old.projection.1,
        );
        let h = (
            Hom::new(old.source, old.source, old.homotopy.0)?,
            old.homotopy.1,
        );
        let zero = grade(old.source_name(), old.source_name(), 0);
        let end = Hom::new(old.source, old.source, &zero)?;
        let id = identity(model, old.source)?;
        let inverse_retained = retained
            + id.cells()
            + match &certificate {
                Certificate::Nilpotent(_) => 0,
                Certificate::Inverse((_, value)) => value.cells(),
            };
        let hd = compose_retained(model, d, h, inverse_retained)?;
        let (u, certificate) = inverse(model, end, &id, &hd, certificate, inverse_retained)?;
        drop(hd);

        let u_arrow = (end, u.as_ref());
        let retained = retained + id.cells() + u.cells();
        let t = compose_retained(model, u_arrow, d, retained)?;
        let t_arrow = (d.0, &t);
        let retained = retained + t.cells();
        let mut v = Accumulators::new(retained)?;
        accumulate_matrix(model, &mut v, &id, false)?;
        accumulate_composition(model, &mut v, end, h, t_arrow, true)?;
        let v = v.finish(model)?;
        drop(id);

        let retained = retained + v.cells();
        let ti_grade = i.0.grade().compose(t_arrow.0.grade())?;
        let ti = compose_retained(model, i, t_arrow, retained)?;
        let ti_arrow = (Hom::new(old.reduced, old.source, &ti_grade)?, &ti);
        let epsilon_grade = grade(old.reduced_name(), old.reduced_name(), 1);
        let epsilon = compose_retained(model, ti_arrow, p, retained)?;
        drop(ti);
        let epsilon_arrow = (
            Hom::new(old.reduced, old.reduced, &epsilon_grade)?,
            &epsilon,
        );
        let retained = retained + epsilon.cells();
        verify_mc(model, epsilon_arrow, retained, "transferred perturbation")?;

        let next_i = compose_retained(model, i, u_arrow, retained)?;
        let retained = retained + next_i.cells();
        let next_p = compose_retained(model, (end, &v), p, retained)?;
        drop(v);
        let retained = retained + next_p.cells();
        let next_h = compose_retained(model, h, u_arrow, retained)?;
        let retained = retained + next_h.cells();

        let source = Reindexed::build(model, source_name, d, retained)?;
        let reduced = Reindexed::build(
            model,
            reduced_name,
            epsilon_arrow,
            retained + source.cells(),
        )?;
        let retained = retained + source.cells() + reduced.cells();
        let inclusion = reindex_map(model, &reduced, &source, 0, next_i, retained)?;
        let projection = reindex_map(model, &source, &reduced, 0, next_p, retained)?;
        let homotopy = reindex_map(model, &source, &source, -1, next_h, retained)?;
        let result = Self {
            source,
            reduced,
            certificate,
            inclusion,
            projection,
            homotopy,
            inverse: (zero, u),
            transfer: (delta.0.clone(), Rc::new(t)),
            correction: (epsilon_grade, Rc::new(epsilon)),
        };
        check_storage(retained)?;
        let updated = result.contraction();
        verify_contraction(model, updated.source(), updated.reduced(), updated.maps())?;
        Ok(result)
    }

    pub(crate) fn contraction(&self) -> Contraction<'_> {
        Contraction {
            source: &self.source.object,
            reduced: &self.reduced.object,
            inclusion: typed(&self.inclusion),
            projection: typed(&self.projection),
            homotopy: typed(&self.homotopy),
        }
    }

    pub(crate) fn carriers(&self) -> [(&Rc<str>, &Rc<Twist>); 2] {
        [
            (&self.reduced.name, &self.reduced.object),
            (&self.source.name, &self.source.object),
        ]
    }

    pub(crate) fn map(&self, kind: Arrow) -> (&Grade, &Rc<Cochain>) {
        let (grade, value) = match kind {
            Arrow::Inclusion => &self.inclusion,
            Arrow::Projection => &self.projection,
            Arrow::Homotopy => &self.homotopy,
            Arrow::Inverse => &self.inverse,
            Arrow::Transfer => &self.transfer,
            Arrow::Correction => &self.correction,
        };
        (grade, value)
    }

    pub(crate) fn registration_cells(&self) -> usize {
        22 + self.source.cells()
            + self.reduced.cells()
            + self.inclusion.1.cells()
            + self.projection.1.cells()
            + self.homotopy.1.cells()
            + self.inverse.1.cells()
            + self.transfer.1.cells()
            + self.correction.1.cells()
    }

    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        model.spend(1 + self.source.new_to_old.len() + self.reduced.new_to_old.len())?;
        let certificate = match self.certificate {
            Verified::Nilpotent(n) => format!("(Hδ)^{n} = 0"),
            Verified::Inverse => "supplied two-sided inverse".to_owned(),
        };
        Ok(format!(
            "{certificate}, source original slots {:?}, reduced original slots {:?}, verified = yes",
            self.source.new_to_old, self.reduced.new_to_old
        ))
    }
}

fn grade(source: &Rc<str>, target: &Rc<str>, degree: i128) -> Grade {
    Grade {
        source: source.clone(),
        target: target.clone(),
        degree,
        twist: 0,
    }
}

fn typed(map: &Map) -> Typed<'_> {
    (&map.0, &map.1)
}

fn verify_mc(
    model: &mut Model,
    (map, value): Matrix<'_>,
    retained: usize,
    label: &str,
) -> Result<()> {
    let grade = map.grade().next()?;
    let output = Hom::new(map.source, map.target, &grade)?;
    let mut sum = Accumulators::new(retained)?;
    map.accumulate_differential(model, value, &mut sum)?;
    accumulate_composition(model, &mut sum, output, (map, value), (map, value), false)?;
    require_zero(
        &sum,
        output,
        &format!("{label} has nonzero Maurer–Cartan curvature"),
    )
}

fn require_zero(sum: &Accumulators, hom: Hom<'_>, label: &str) -> Result<()> {
    if let Some((&slot, sum)) = sum.sums.first_key_value() {
        let (row, column) = hom.coordinates(slot)?;
        if let Some((powers, value)) = sum.terms.first_key_value() {
            let value = value.signed().map_or_else(
                || "nonzero coefficient outside the signed i128 range".to_owned(),
                |coefficient| coefficient.to_string(),
            );
            return Err(Error::plain(format!(
                "{label} at entry ({row}, {column}), exponent {powers:?}, coefficient {value}"
            )));
        }
    }
    Ok(())
}

fn inverse(
    model: &mut Model,
    end: Hom<'_>,
    id: &Cochain,
    hd: &Cochain,
    certificate: Certificate<'_>,
    retained: usize,
) -> Result<(Rc<Cochain>, Verified)> {
    let retained = retained + hd.cells();
    let (u, certificate) = match certificate {
        Certificate::Nilpotent(n) => {
            if n == 0 {
                return Err(Error::plain(
                    "perturbation requires a positive nilpotence exponent",
                ));
            }
            let mut series = Accumulators::new(retained)?;
            accumulate_matrix(model, &mut series, id, false)?;
            let mut power = None;
            for exponent in 1..n {
                let term = power.as_ref().unwrap_or(hd);
                if term.slots.is_empty() {
                    break;
                }
                series.retained = retained + term.cells();
                check_storage(series.retained + series.cells)?;
                accumulate_matrix(model, &mut series, term, exponent & 1 != 0)?;
                power = Some(compose_retained(
                    model,
                    (end, term),
                    (end, hd),
                    retained + series.cells,
                )?);
            }
            if let Some(&(slot, ref terms)) = power.as_ref().unwrap_or(hd).slots.first() {
                let (row, column) = end.coordinates(slot)?;
                let (powers, value) = &terms[0];
                return Err(Error::plain(format!(
                    "(Hδ)^{n} is nonzero at entry ({row}, {column}), exponent {powers:?}, coefficient {value}"
                )));
            }
            drop(power);
            series.retained = retained;
            (Rc::new(series.finish(model)?), Verified::Nilpotent(n))
        }
        Certificate::Inverse((actual, value)) => {
            if actual != end.grade() {
                return Err(Error::plain(
                    "supplied perturbation inverse must be a degree-zero untwisted endomorphism of the original source",
                ));
            }
            (value.clone(), Verified::Inverse)
        }
    };
    for (first, second, label) in [(&*u, hd, "(1 + Hδ)U ≠ id"), (hd, &*u, "U(1 + Hδ) ≠ id")] {
        let mut defect = Accumulators::new(retained + u.cells())?;
        accumulate_matrix(model, &mut defect, &u, false)?;
        accumulate_composition(model, &mut defect, end, (end, first), (end, second), false)?;
        accumulate_matrix(model, &mut defect, id, true)?;
        require_zero(&defect, end, label)?;
    }
    Ok((u, certificate))
}

struct Reindexed {
    name: Rc<str>,
    object: Rc<Twist>,
    new_to_old: Vec<usize>,
    old_to_new: Vec<usize>,
}

impl Reindexed {
    fn build(
        model: &mut Model,
        name: Rc<str>,
        (hom, delta): Matrix<'_>,
        retained: usize,
    ) -> Result<Self> {
        let old = hom.source;
        let n = old.summands().len();
        let mut entries = Accumulators::new(retained)?;
        for entry in old.entries() {
            let slot = hom.slot(entry.row, entry.column)?;
            entries.update(slot, |sum| {
                for (powers, coefficient) in entry.cochain.iter() {
                    sum.insert(
                        model,
                        powers.clone(),
                        crate::rv_qp_quad::Wide::from_i128(*coefficient),
                    )?;
                }
                Ok(())
            })?;
        }
        accumulate_matrix(model, &mut entries, delta, false)?;
        let combined = entries.finish(model)?;
        check_storage(retained + combined.cells() + 16 * n + 10 * combined.slots.len())?;
        let new_to_old = topological_order(model, &name, n, &combined)?;
        let mut old_to_new = vec![0; n];
        for (new, &old) in new_to_old.iter().enumerate() {
            old_to_new[old] = new;
        }
        let summands = new_to_old
            .iter()
            .map(|&slot| old.summands()[slot])
            .collect();
        let mut entries = Vec::with_capacity(combined.slots.len());
        for (slot, cochain) in combined.slots {
            let (row, column) = hom.coordinates(slot)?;
            entries.push(Entry {
                row: old_to_new[row],
                column: old_to_new[column],
                grade: hom.required_entry(row, column)?,
                cochain,
            });
        }
        let object = Rc::new(Twist::new(model, old.indices().clone(), summands, entries)?);
        let result = Self {
            name,
            object,
            new_to_old,
            old_to_new,
        };
        check_storage(retained + result.cells())?;
        Ok(result)
    }

    fn cells(&self) -> usize {
        self.object.cells() + self.new_to_old.len() + self.old_to_new.len()
    }
}

fn topological_order(
    model: &mut Model,
    name: &str,
    n: usize,
    entries: &Cochain,
) -> Result<Vec<usize>> {
    model.spend(1 + n + entries.slots.len())?;
    let mut successors = vec![Vec::new(); n];
    let mut predecessors = vec![Vec::new(); n];
    let mut remaining = vec![0; n];
    for &(slot, _) in &entries.slots {
        let (row, column) = (slot / n, slot % n);
        successors[row].push(column);
        predecessors[column].push(row);
        remaining[column] += 1;
    }
    let mut ready: BTreeSet<_> = (0..n).filter(|&slot| remaining[slot] == 0).collect();
    let mut order = Vec::with_capacity(n);
    while let Some(slot) = ready.pop_first() {
        model.spend(1 + successors[slot].len())?;
        order.push(slot);
        for &next in &successors[slot] {
            remaining[next] -= 1;
            if remaining[next] == 0 {
                ready.insert(next);
            }
        }
    }
    if order.len() == n {
        return Ok(order);
    }
    let mut slot = remaining.iter().position(|&count| count > 0).unwrap();
    let mut found = vec![None; n];
    let mut path = Vec::new();
    loop {
        model.spend(1 + predecessors[slot].len())?;
        if let Some(start) = found[slot] {
            let mut cycle: Vec<_> = path[start..].iter().rev().copied().collect();
            cycle.push(cycle[0]);
            return Err(Error::plain(format!(
                "perturbed complex '{name}' cannot be upper triangular: nonzero entry cycle {cycle:?} in original slots"
            )));
        }
        found[slot] = Some(path.len());
        path.push(slot);
        slot = *predecessors[slot]
            .iter()
            .find(|&&row| remaining[row] > 0)
            .unwrap();
    }
}

fn reindex_map(
    model: &mut Model,
    source: &Reindexed,
    target: &Reindexed,
    degree: i128,
    mut value: Cochain,
    retained: usize,
) -> Result<Map> {
    let n = source.old_to_new.len();
    let metadata = grade(&source.name, &target.name, degree);
    let hom = Hom::new(&source.object, &target.object, &metadata)?;
    model.spend(1 + value.slots.len() * (1 + value.slots.len().max(1).ilog2() as usize))?;
    for (slot, _) in &mut value.slots {
        *slot = hom.slot(target.old_to_new[*slot / n], source.old_to_new[*slot % n])?;
    }
    value.slots.sort_by_key(|(slot, _)| *slot);
    check_storage(retained + 8 * value.slots.len())?;
    hom.active(model, &value)?;
    Ok((metadata, Rc::new(value)))
}

#[cfg(test)]
mod tests {
    use crate::engine::Engine;
    use crate::error::Result;
    use crate::syntax::Parser;

    fn checked<T>(value: Result<T>) -> T {
        value.unwrap_or_else(|error| panic!("{}", error.message))
    }

    #[test]
    fn late_failure_leaves_both_carrier_names_available() {
        std::thread::Builder::new()
            .stack_size(crate::INTERPRETER_STACK_BYTES)
            .spawn(check_late_failure)
            .unwrap()
            .join()
            .unwrap();
    }

    fn check_late_failure() {
        let text = r#"
            eabTwisted Source[3]{(0,0)}{};
            eabTwMorse Reduced(Source){};
            let delta = eabTwHomEntry[Source,Source,1,0,0,0](eabZTerm[[3],0,2]{1});
            eabTwPerturb Next[NewSource](Reduced,delta,1);
            eabTwisted Next[]{(0,0)}{};
            eabTwisted NewSource[]{(0,0)}{};
            eabTwDims[Next,0,0];
            eabTwDims[NewSource,0,0];
        "#;
        let mut engine = Engine::new();
        let mut parser = checked(Parser::new(text));
        for _ in 0..3 {
            checked(engine.execute(checked(parser.statement()).unwrap()));
        }
        let error = engine
            .execute(checked(parser.statement()).unwrap())
            .unwrap_err();
        assert!(
            error.message.contains("nonzero entry cycle [0, 0]"),
            "{}",
            error.message
        );
        for _ in 0..2 {
            checked(engine.execute(checked(parser.statement()).unwrap()));
        }
        while let Some(statement) = checked(parser.statement()) {
            let output = checked(engine.execute(statement)).unwrap();
            assert!(output.contains("free rank 1, torsion []"), "{output}");
        }
    }
}
