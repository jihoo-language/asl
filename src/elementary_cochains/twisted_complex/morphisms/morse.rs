//! Signed contractions for acyclic matchings of unit twisted entries.

use std::collections::BTreeSet;
use std::rc::Rc;

use super::{
    accumulate_composition, compose_retained, identity, Accumulators, Cochain, Grade, Hom, Twist,
};
use crate::elementary_cochains::twisted_complex::Entry;
use crate::elementary_cochains::{self as eab, check_storage, Support};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_qp_quad::Wide;

#[derive(Clone, Copy)]
pub(crate) enum Canonical {
    Inclusion,
    Projection,
    Homotopy,
}

pub(crate) struct Morse {
    name: Rc<str>,
    object: Rc<Twist>,
    source: Rc<Twist>,
    critical: Vec<usize>,
    matching_count: usize,
    path_length: usize,
    inclusion: (Grade, Rc<Cochain>),
    projection: (Grade, Rc<Cochain>),
    homotopy: (Grade, Rc<Cochain>),
}

type Matrix<'a> = (Hom<'a>, &'a Cochain);

impl Morse {
    pub(crate) fn build(
        model: &mut Model,
        name: Rc<str>,
        source_name: Rc<str>,
        source: Rc<Twist>,
        matching: &[(usize, usize)],
    ) -> Result<Self> {
        if name == source_name {
            return Err(Error::plain(
                "Morse reduction requires a fresh twisted-complex name",
            ));
        }
        let (critical, delta, h) = split_matching(model, &source, matching)?;
        let delta_grade = grade(&source_name, &source_name, 1);
        let h_grade = grade(&source_name, &source_name, -1);
        let d = Hom::new(&source, &source, &delta_grade)?;
        let h_hom = Hom::new(&source, &source, &h_grade)?;
        let (transfer, path_length) =
            alternating_series(model, (d, &delta), (h_hom, &h), matching.len())?;
        drop(delta);

        let retained = source.cells() + transfer.cells() + h.cells();
        let object = Rc::new(reduced_twist(
            model, &source, &critical, &transfer, retained,
        )?);
        let p_grade = grade(&source_name, &name, 0);
        let i_grade = grade(&name, &source_name, 0);
        let p_hom = Hom::new(&source, &object, &p_grade)?;
        let i_hom = Hom::new(&object, &source, &i_grade)?;
        let (i0, p0) = coordinate_maps(model, &source, &critical, retained + object.cells())?;
        let base = object.cells()
            + source.cells()
            + transfer.cells()
            + h.cells()
            + i0.cells()
            + p0.cells();
        check_storage(base)?;
        let inclusion = subtract_path(
            model,
            &i0,
            [(i_hom, &i0), (d, &transfer), (h_hom, &h)],
            base,
        )?;
        let base = base + inclusion.cells();
        let projection = subtract_path(
            model,
            &p0,
            [(h_hom, &h), (d, &transfer), (p_hom, &p0)],
            base,
        )?;
        let homotopy = subtract_path(
            model,
            &h,
            [(h_hom, &h), (d, &transfer), (h_hom, &h)],
            base + projection.cells(),
        )?;
        let morse = Self {
            name,
            object,
            source,
            critical,
            matching_count: matching.len(),
            path_length,
            inclusion: (i_grade, Rc::new(inclusion)),
            projection: (p_grade, Rc::new(projection)),
            homotopy: (h_grade, Rc::new(homotopy)),
        };
        drop((h, transfer, i0, p0));
        verify_contraction(
            model,
            morse.source(),
            morse.object(),
            [morse.inclusion(), morse.projection(), morse.homotopy()],
        )?;
        Ok(morse)
    }

    pub(crate) fn name(&self) -> &Rc<str> {
        &self.name
    }

    pub(crate) fn object(&self) -> &Rc<Twist> {
        &self.object
    }

    pub(crate) fn source(&self) -> &Rc<Twist> {
        &self.source
    }

    pub(crate) fn inclusion(&self) -> (&Grade, &Cochain) {
        (&self.inclusion.0, &self.inclusion.1)
    }

    pub(crate) fn projection(&self) -> (&Grade, &Cochain) {
        (&self.projection.0, &self.projection.1)
    }

    pub(crate) fn homotopy(&self) -> (&Grade, &Cochain) {
        (&self.homotopy.0, &self.homotopy.1)
    }

    pub(crate) fn critical(&self) -> &[usize] {
        &self.critical
    }

    pub(crate) fn map(&self, kind: Canonical) -> (&Grade, &Rc<Cochain>) {
        let (grade, value) = match kind {
            Canonical::Inclusion => &self.inclusion,
            Canonical::Projection => &self.projection,
            Canonical::Homotopy => &self.homotopy,
        };
        (grade, value)
    }

    pub(crate) fn metadata_cells(&self) -> usize {
        16 + self.critical.len()
            + self.inclusion.1.cells()
            + self.projection.1.cells()
            + self.homotopy.1.cells()
    }

    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        model.spend(1 + self.critical.len())?;
        Ok(format!(
            "matched {}, critical original slots {:?}, longest nonzero alternating term {}, verified = yes",
            self.matching_count, self.critical(), self.path_length
        ))
    }
}

pub(crate) fn verify_contraction(
    model: &mut Model,
    source: &Twist,
    target: &Twist,
    [(ig, i), (pg, p), (hg, h)]: [(&Grade, &Cochain); 3],
) -> Result<()> {
    if ig.degree != 0
        || pg.degree != 0
        || hg.degree != -1
        || [ig, pg, hg].iter().any(|grade| grade.twist != 0)
        || ig.source != pg.target
        || ig.target != pg.source
        || hg.source != ig.target
        || hg.target != ig.target
    {
        return Err(identity_error(
            "the degrees and endpoints of the contraction",
        ));
    }
    let i = (Hom::new(target, source, ig)?, i);
    let p = (Hom::new(source, target, pg)?, p);
    let h = (Hom::new(source, source, hg)?, h);
    let retained = source.cells() + target.cells() + i.1.cells() + p.1.cells() + h.1.cells();
    check_storage(retained)?;

    require_zero(i.0.differential_retained(model, i.1, retained)?, "dI = 0")?;
    require_zero(p.0.differential_retained(model, p.1, retained)?, "dP = 0")?;
    let reduced_id = identity(model, target)?;
    if compose_retained(model, i, p, retained + reduced_id.cells())? != reduced_id {
        return Err(identity_error("PI = id"));
    }
    drop(reduced_id);

    let end = hg.next()?;
    let end = Hom::new(source, source, &end)?;
    let mut sum = Accumulators::new(retained)?;
    h.0.accumulate_differential(model, h.1, &mut sum)?;
    accumulate_composition(model, &mut sum, end, p, i, false)?;
    if sum.finish(model)? != identity(model, source)? {
        return Err(identity_error("IP + dH = id"));
    }

    require_zero(compose_retained(model, h, h, retained)?, "H² = 0")?;
    require_zero(compose_retained(model, h, p, retained)?, "PH = 0")?;
    require_zero(compose_retained(model, i, h, retained)?, "HI = 0")
}

fn grade(source: &Rc<str>, target: &Rc<str>, degree: i128) -> Grade {
    Grade {
        source: source.clone(),
        target: target.clone(),
        degree,
        twist: 0,
    }
}

fn split_matching(
    model: &mut Model,
    source: &Twist,
    matching: &[(usize, usize)],
) -> Result<(Vec<usize>, Cochain, Cochain)> {
    let count = source.summands().len();
    if matching.len() > count / 2 {
        return Err(Error::plain("Morse matching needs disjoint summand slots"));
    }
    let mut used = vec![false; count];
    let mut pivots = BTreeSet::new();
    let mut h = Cochain::default();
    for &(row, column) in matching {
        model.spend(1 + count.max(1).ilog2() as usize)?;
        if row >= count || column >= count || row == column {
            return Err(Error::plain(format!(
                "invalid Morse pivot ({row}, {column}) for {count} summands"
            )));
        }
        if used[row] || used[column] {
            return Err(Error::plain(format!(
                "Morse pivot ({row}, {column}) reuses a matched summand"
            )));
        }
        let entry = source.entry(row, column).ok_or_else(|| {
            Error::plain(format!("Morse pivot ({row}, {column}) has a zero entry"))
        })?;
        let (r_shift, r_eta) = source.summands()[row];
        let (c_shift, c_eta) = source.summands()[column];
        if c_shift.checked_add(1) != Some(r_shift)
            || r_eta != c_eta
            || entry.grade.degree != 0
            || entry.grade.twist != 0
            || !matches!(entry.cochain.as_ref(), [(powers, -1 | 1)] if powers.iter().all(|&p| p == 0))
        {
            return Err(Error::plain(format!(
                "Morse pivot ({row}, {column}) requires a signed unit of intrinsic degree zero and trivial twist"
            )));
        }
        used[row] = true;
        used[column] = true;
        pivots.insert((row, column));
        // A signed unit is its own inverse, so the reversed slot uses the same cochain.
        h.slots.push((column * count + row, entry.cochain.clone()));
    }
    h.slots.sort_unstable_by_key(|&(slot, _)| slot);

    let mut delta = Cochain::default();
    let mut forward = vec![Vec::new(); count];
    let mut incoming = vec![Vec::new(); count];
    let mut retained = source.cells() + h.cells() + 9 * count;
    for entry in source.entries() {
        let (row, column) = (entry.row, entry.column);
        model.spend(1 + count.max(1).ilog2() as usize)?;
        let (from, to) = if pivots.contains(&(row, column)) {
            (row, column)
        } else {
            retained += 2 + eab::cells(&entry.cochain);
            check_storage(retained)?;
            delta
                .slots
                .push((row * count + column, entry.cochain.clone()));
            (column, row)
        };
        retained += 2;
        check_storage(retained)?;
        forward[from].push(to);
        incoming[to].push(from);
    }
    let critical = ordered_critical(model, &forward, &incoming, &used)?;
    Ok((critical, delta, h))
}

fn ordered_critical(
    model: &mut Model,
    forward: &[Vec<usize>],
    incoming: &[Vec<usize>],
    matched: &[bool],
) -> Result<Vec<usize>> {
    let count = forward.len();
    let mut degree: Vec<_> = incoming.iter().map(Vec::len).collect();
    let mut ready: BTreeSet<_> = (0..count).filter(|&slot| degree[slot] == 0).collect();
    let mut critical = Vec::new();
    let mut visited = 0;
    let cost = 1 + count.max(1).ilog2() as usize;
    while let Some(slot) = ready.pop_last() {
        visited += 1;
        if !matched[slot] {
            critical.push(slot);
        }
        model.spend(cost * (1 + forward[slot].len()))?;
        for &after in &forward[slot] {
            degree[after] -= 1;
            if degree[after] == 0 {
                ready.insert(after);
            }
        }
    }
    if visited != count {
        return Err(cycle_error(model, incoming, &degree)?);
    }
    // Matrix rows must precede their columns. Directed paths go the other way.
    critical.reverse();
    Ok(critical)
}

fn cycle_error(model: &mut Model, incoming: &[Vec<usize>], degree: &[usize]) -> Result<Error> {
    let Some(mut slot) = degree.iter().position(|&d| d != 0) else {
        return Ok(identity_error("acyclic graph ordering"));
    };
    let mut positions: Vec<Option<usize>> = vec![None; degree.len()];
    let mut path = Vec::new();
    let first = loop {
        if let Some(first) = positions[slot] {
            break first;
        }
        model.spend(1 + incoming[slot].len())?;
        positions[slot] = Some(path.len());
        path.push(slot);
        slot = incoming[slot]
            .iter()
            .copied()
            .find(|&before| degree[before] != 0)
            .ok_or_else(|| identity_error("directed cycle witness"))?;
    };
    let mut cycle = Vec::with_capacity(path.len() - first + 1);
    cycle.push(slot.to_string());
    cycle.extend(path[first..].iter().rev().map(usize::to_string));
    Ok(Error::plain(format!(
        "Morse matching has a directed cycle after reversing its pivots ({})",
        cycle.join(" -> ")
    )))
}

fn alternating_series(
    model: &mut Model,
    delta: Matrix<'_>,
    h: Matrix<'_>,
    bound: usize,
) -> Result<(Cochain, usize)> {
    let power_grade = h.0.grade().compose(delta.0.grade())?;
    let power_hom = Hom::new(h.0.source, delta.0.target, &power_grade)?;
    let delta_h = compose_retained(model, h, delta, 0)?;
    let retained = delta.0.pair_cells() + delta.1.cells() + h.1.cells() + delta_h.cells();
    check_storage(retained + delta.1.cells())?;
    let mut term = delta.1.clone();
    let mut result = Accumulators::new(retained)?;
    let mut path_length = 0;
    for k in 0..=bound {
        if term.slots.is_empty() {
            break;
        }
        path_length = 2 * k + 1;
        result.retained += term.cells();
        accumulate_matrix(model, &mut result, &term, k & 1 != 0)?;
        result.retained -= term.cells();
        let extra = h.1.cells() + delta.1.cells() + result.cells;
        term = compose_retained(model, (delta.0, &term), (power_hom, &delta_h), extra)?;
    }
    if !term.slots.is_empty() {
        return Err(identity_error("termination of alternating paths"));
    }
    Ok((result.finish(model)?, path_length))
}

pub(super) fn accumulate_matrix(
    model: &mut Model,
    sum: &mut Accumulators,
    matrix: &Cochain,
    negative: bool,
) -> Result<()> {
    for (slot, terms) in &matrix.slots {
        model.spend(1)?;
        sum.update(*slot, |sum| {
            for (powers, coefficient) in terms.iter() {
                let value = Wide::<10>::from_i128(*coefficient);
                sum.insert(
                    model,
                    powers.clone(),
                    if negative { value.negate() } else { value },
                )?;
            }
            Ok(())
        })?;
    }
    Ok(())
}

fn reduced_twist(
    model: &mut Model,
    source: &Twist,
    critical: &[usize],
    transfer: &Cochain,
    retained: usize,
) -> Result<Twist> {
    let count = source.summands().len();
    let mut positions = vec![None; count];
    for (i, &slot) in critical.iter().enumerate() {
        positions[slot] = Some(i);
    }
    let summands = critical
        .iter()
        .map(|&slot| source.summands()[slot])
        .collect();
    let layout = Twist::layout(source.indices().clone(), summands)?;
    let mut entries = Vec::new();
    let mut live = retained + layout.cells() + positions.len();
    for (slot, terms) in &transfer.slots {
        model.spend(1)?;
        if let (Some(row), Some(column)) = (positions[slot / count], positions[slot % count]) {
            if row >= column {
                return Err(identity_error(
                    "strict upper-triangular order of the transfer",
                ));
            }
            live += 8 + eab::cells(terms);
            check_storage(live)?;
            entries.push(Entry {
                row,
                column,
                grade: layout.entry_grade(row, column)?,
                cochain: terms.clone(),
            });
        }
    }
    // The ordinary twisted-object constructor verifies the signed MC equation.
    layout.with_entries(model, entries)
}

fn coordinate_maps(
    model: &mut Model,
    source: &Twist,
    critical: &[usize],
    retained: usize,
) -> Result<(Cochain, Cochain)> {
    let source_count = source.summands().len();
    let reduced_count = critical.len();
    let width = source.indices().len();
    check_storage(retained + 2 * (6 + width) * reduced_count)?;
    model.spend(1 + width + 2 * reduced_count * (1 + reduced_count.max(1).ilog2() as usize))?;
    let unit: Support = [(vec![0; width].into(), 1)].into();
    let mut inclusion = Cochain::default();
    let mut projection = Cochain::default();
    for (i, &slot) in critical.iter().enumerate() {
        inclusion
            .slots
            .push((slot * reduced_count + i, unit.clone()));
        projection
            .slots
            .push((i * source_count + slot, unit.clone()));
    }
    inclusion.slots.sort_unstable_by_key(|&(slot, _)| slot);
    Ok((inclusion, projection))
}

fn subtract_path(
    model: &mut Model,
    base: &Cochain,
    [first, middle, last]: [Matrix<'_>; 3],
    retained: usize,
) -> Result<Cochain> {
    let partial_grade = first.0.grade().compose(middle.0.grade())?;
    let result_grade = partial_grade.compose(last.0.grade())?;
    let partial_hom = Hom::new(first.0.source, middle.0.target, &partial_grade)?;
    let result_hom = Hom::new(first.0.source, last.0.target, &result_grade)?;
    let partial = compose_retained(model, first, middle, retained)?;
    let mut sum = Accumulators::new(retained + partial.cells())?;
    accumulate_matrix(model, &mut sum, base, false)?;
    accumulate_composition(
        model,
        &mut sum,
        result_hom,
        (partial_hom, &partial),
        last,
        true,
    )?;
    sum.finish(model)
}

fn require_zero(value: Cochain, identity: &str) -> Result<()> {
    if value.slots.is_empty() {
        Ok(())
    } else {
        Err(identity_error(identity))
    }
}

fn identity_error(identity: &str) -> Error {
    Error::plain(format!("Morse reduction failed to verify {identity}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::twisted_complex::Group;
    use crate::q_koszul::Indices;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn scalar_twist(
        model: &mut Model,
        shifts: &[usize],
        entries: &[(usize, usize, i128)],
    ) -> Rc<Twist> {
        let layout = ok(Twist::layout(
            [].into(),
            shifts.iter().map(|&shift| (shift, 0)).collect(),
        ));
        let entries = entries
            .iter()
            .filter(|&&(_, _, coefficient)| coefficient != 0)
            .map(|&(row, column, coefficient)| Entry {
                row,
                column,
                grade: ok(layout.entry_grade(row, column)),
                cochain: [([].into(), coefficient)].into(),
            })
            .collect();
        Rc::new(ok(layout.with_entries(model, entries)))
    }

    fn reduce(model: &mut Model, source: Rc<Twist>, matching: &[(usize, usize)]) -> Result<Morse> {
        Morse::build(model, "Reduced".into(), "Original".into(), source, matching)
    }

    fn coefficient(matrix: &Cochain, columns: usize, row: usize, column: usize) -> i128 {
        matrix
            .component(row * columns + column)
            .first()
            .map_or(0, |(_, coefficient)| *coefficient)
    }

    #[test]
    fn two_reversed_units_give_the_length_five_transfer_and_native_maps() {
        let mut model = Model::new();
        for direct in [-30, -2, 0, 1] {
            for left_unit in [-1, 1] {
                for right_unit in [-1, 1] {
                    model.reset_work();
                    let original = scalar_twist(
                        &mut model,
                        &[1, 1, 1, 0, 0, 0],
                        &[
                            (0, 3, direct),
                            (0, 4, 2),
                            (1, 4, left_unit),
                            (1, 5, 3),
                            (2, 3, 5),
                            (2, 5, right_unit),
                        ],
                    );
                    let result = ok(reduce(&mut model, original.clone(), &[(1, 4), (2, 5)]));
                    assert!(Rc::ptr_eq(result.source(), &original));
                    assert_eq!(result.critical(), &[0, 3]);
                    assert_eq!(result.path_length, 5);
                    let expected = direct + 30 * left_unit * right_unit;
                    let value = result
                        .object()
                        .entry(0, 1)
                        .map_or(0, |entry| entry.cochain[0].1);
                    assert_eq!(value, expected);
                    let (_, i) = result.inclusion();
                    assert_eq!(coefficient(i, 2, 3, 1), 1);
                    assert_eq!(coefficient(i, 2, 4, 1), 15 * left_unit * right_unit);
                    assert_eq!(coefficient(i, 2, 5, 1), -5 * right_unit);
                    let (_, h) = result.homotopy();
                    assert_eq!(coefficient(h, 6, 4, 2), -3 * left_unit * right_unit);
                    assert_eq!(coefficient(h, 6, 5, 2), right_unit);
                    let group = ok(Group::build(&mut model, result.object().clone(), 1, 0));
                    assert_eq!(group.free_rank(), usize::from(expected == 0));
                    if expected == 0 {
                        assert!(group.torsion().is_empty());
                    } else {
                        assert_eq!(group.torsion(), &[expected.abs()]);
                    }
                }
            }
        }
    }

    #[test]
    fn signed_rank_three_transfer_keeps_the_ordered_euler_cup() {
        let mut model = Model::new();
        let indices: Indices = [0, 1, 2].into();
        let layout = ok(Twist::layout(
            indices.clone(),
            vec![(0, 7), (1, 6), (2, 4), (2, 0), (0, 6), (1, 4)],
        ));
        let mut entries = Vec::new();
        for (row, column, mask) in [(0, 4, 1), (1, 5, 2), (2, 3, 4)] {
            let (grade, cochain) = ok(eab::euler::compute(
                &mut model,
                indices.clone(),
                &[mask],
                false,
            ));
            entries.push(Entry {
                row,
                column,
                grade,
                cochain,
            });
        }
        for (row, column) in [(1, 4), (2, 5)] {
            let grade = ok(layout.entry_grade(row, column));
            entries.push(Entry {
                row,
                column,
                grade,
                cochain: [([0, 0, 0].into(), 1)].into(),
            });
        }
        let source = Rc::new(ok(layout.with_entries(&mut model, entries)));
        let result = ok(reduce(&mut model, source, &[(2, 5), (1, 4)]));
        let (grade, expected) = ok(eab::euler::compute(&mut model, indices, &[1, 2, 4], false));
        let edge = result.object().entry(0, 1).unwrap();
        assert_eq!(edge.grade, grade);
        assert_eq!(edge.cochain, expected);
    }

    #[test]
    fn topological_order_reindexes_critical_slots_and_supports_empty_reductions() {
        let mut model = Model::new();
        let source = scalar_twist(
            &mut model,
            &[1, 0, 1, 0],
            &[(0, 1, 2), (0, 3, 1), (2, 3, 3)],
        );
        let reordered = ok(reduce(&mut model, source.clone(), &[(0, 3)]));
        assert_eq!(reordered.critical(), &[2, 1]);
        assert_eq!(reordered.object().entry(0, 1).unwrap().cochain[0].1, -6);
        assert_eq!(reordered.path_length, 3);
        let unchanged = ok(reduce(&mut model, source, &[]));
        assert_eq!(unchanged.critical(), &[0, 1, 2, 3]);
        assert!(unchanged.homotopy().1.slots.is_empty());

        let source = scalar_twist(&mut model, &[1, 0], &[(0, 1, -1)]);
        let zero = ok(reduce(&mut model, source, &[(0, 1)]));
        assert!(zero.critical().is_empty());
        assert!(zero.object().summands().is_empty());
        assert_eq!(coefficient(zero.homotopy().1, 2, 1, 0), -1);
        assert_eq!(
            ok(Group::build(&mut model, zero.object().clone(), 0, 0)).free_rank(),
            0
        );
    }

    #[test]
    fn invalid_pivots_and_directed_cycles_are_rejected() {
        let mut model = Model::new();
        let source = scalar_twist(
            &mut model,
            &[1, 1, 0, 0],
            &[(0, 2, 1), (1, 3, 1), (0, 3, 2), (1, 2, 3)],
        );
        for (matching, diagnostic) in [
            (&[(0, 2), (1, 3)][..], "0 -> 2 -> 1 -> 3 -> 0"),
            (&[(0, 2), (0, 3)][..], "reuses a matched summand"),
            (&[(0, 3)][..], "requires a signed unit"),
            (&[(0, 1)][..], "has a zero entry"),
            (&[(0, 4)][..], "invalid Morse pivot"),
        ] {
            let error = reduce(&mut model, source.clone(), matching).err().unwrap();
            assert!(error.message.contains(diagnostic), "{}", error.message);
        }
    }
}
