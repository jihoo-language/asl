use std::collections::BTreeSet;
use std::rc::Rc;

use super::super::super::gauge::group;
use super::super::super::higher::locus::Choice;
use super::super::super::{
    append, check_grade, concatenate, null_bidegree, primitive, word_cells, Input,
};
use super::super::{Parameter, Repair, TRIPLES, W, X};
use super::{check_storage, compute, Calculator};
use crate::cobar::{self, Word};
use crate::error::{Error, Result};
use crate::linear::xor;
use crate::model::Model;

type TripleParameter = (Rc<[(usize, usize, usize)]>, usize);

pub(crate) struct Selection {
    pub(crate) cobar: Vec<Word>,
    pub(crate) null: Vec<Word>,
    grade: (usize, usize),
    index: i128,
    cardinality: i128,
    free: Vec<usize>,
    binary: Vec<Parameter>,
    trilinear: Vec<TripleParameter>,
}

impl Selection {
    pub(crate) fn report(&self) -> String {
        let (s, t) = self.grade;
        let binary = if self.binary.is_empty() {
            "0".into()
        } else {
            format!("{:?}", self.binary)
        };
        format!(
            "target Ext({s},{t}), index {} of {}, free coordinates {:?}, binary shifts {binary}, trilinear shifts {:?}, verified = yes",
            self.index, self.cardinality, self.free, self.trilinear
        )
    }
}

pub(crate) fn select(
    model: &mut Model,
    index: i128,
    candidate: &[usize],
    inputs: [Input<'_>; 4],
) -> Result<Selection> {
    if index < 0 {
        return Err(Error::plain(
            "Singer quartic witness index must be nonnegative",
        ));
    }
    compute(model, inputs)?.select(model, index, candidate)
}

impl Calculator {
    fn select(&self, model: &mut Model, index: i128, candidate: &[usize]) -> Result<Selection> {
        let cardinality = self.count_prefix(model, candidate, &[])?;
        if !(0..cardinality).contains(&index) {
            return Err(Error::plain(format!(
                "Singer quartic witness index {index} is outside 0..{cardinality}"
            )));
        }
        let solution = self.solution.as_ref().ok_or_else(invalid_selection)?;
        let retained = self.storage() + candidate.len();
        let free = unrank(
            model,
            solution.map.linear.len(),
            index,
            cardinality,
            retained,
            |model, prefix| self.count_prefix(model, candidate, prefix),
        )?;
        let raw = self.repair.expand(model, &free)?;
        let certificate_cells = free.capacity() + raw.capacity() + 7 * raw.len();
        check_storage(retained, certificate_cells)?;
        model.spend(raw.len())?;
        let binary = raw.iter().map(|&i| self.repair.parameters()[i]).collect();
        let retained = retained + certificate_cells;
        let external = retained - self.repair.storage() - raw.len();
        let mut cobar = self.repair.evaluate_with_retained(model, &raw, external)?;
        let grade = self.repair.grade();
        let target = group(model, grade)?;
        check_storage(retained, word_cells(&cobar))?;
        let normalized = target.project(model, &cobar)?;
        check_storage(
            retained,
            word_cells(&cobar) + 2 * (normalized.len() + candidate.len()),
        )?;
        let difference = xor(model, &normalized, candidate)?;
        let Choice::Correction(trilinear) = solution.trilinear.choice(model, &difference)? else {
            return Err(invalid_selection());
        };
        drop(difference);
        drop(normalized);
        let retained = retained + 4 * trilinear.len();

        apply_trilinear(model, &self.repair, &trilinear, &mut cobar, retained)?;
        check_grade(model, grade, &cobar)?;
        let differential = cobar::differential_support(model, &cobar)?;
        check_storage(retained, word_cells(&cobar) + word_cells(&differential))?;
        if !differential.is_empty() || target.project(model, &cobar)? != candidate {
            return Err(Error::plain(
                "Singer corrected quartic cochain failed its cycle or class identity",
            ));
        }
        let representative = target.representative(model, candidate)?;
        check_storage(
            retained,
            2 * word_cells(&cobar) + word_cells(&representative),
        )?;
        let mut difference = cobar.clone();
        append(
            model,
            &mut difference,
            representative,
            retained + word_cells(&cobar),
        )?;
        // The normalized Adams primitive checks both its bidegree and dH.
        let null = primitive(model, grade, &difference)?.ok_or_else(invalid_selection)?;
        check_storage(
            retained,
            word_cells(&cobar) + word_cells(&difference) + word_cells(&null),
        )?;

        Ok(Selection {
            cobar,
            null,
            grade,
            index,
            cardinality,
            free,
            binary,
            trilinear,
        })
    }
}

fn unrank(
    model: &mut Model,
    width: usize,
    mut index: i128,
    mut count: i128,
    retained: usize,
    mut conditional: impl FnMut(&mut Model, &[bool]) -> Result<i128>,
) -> Result<Vec<usize>> {
    check_storage(retained, 2 * width)?;
    let mut prefix = Vec::with_capacity(width);
    let mut selected = Vec::new();
    for coordinate in 0..width {
        model.spend(1)?;
        prefix.push(false);
        let off = conditional(model, &prefix)?;
        prefix[coordinate] = true;
        let on = conditional(model, &prefix)?;
        if off < 0 || on < 0 || off.checked_add(on) != Some(count) {
            return Err(invalid_selection());
        }
        if index < off {
            prefix[coordinate] = false;
            count = off;
        } else {
            index -= off;
            count = on;
            selected.push(coordinate);
        }
    }
    if index != 0 || count != 1 {
        return Err(invalid_selection());
    }
    Ok(selected)
}

fn apply_trilinear(
    model: &mut Model,
    repair: &Repair,
    trilinear: &[TripleParameter],
    result: &mut Vec<Word>,
    retained: usize,
) -> Result<()> {
    if trilinear.is_empty() {
        return Ok(());
    }
    // Evaluation already uses actual lower primitives. Adding these cycles
    // to the five triple fillers changes its quartic word by their cobar
    // Hochschild differential, while leaving the binary product term fixed.
    for (slot, intervals) in TRIPLES.into_iter().enumerate() {
        let inputs = intervals.map(|interval| repair.tensors.input(interval));
        let retained_result = retained + word_cells(result);
        let mut coordinates = BTreeSet::new();
        let lookup = 1 + inputs
            .iter()
            .map(|(_, support)| 1 + support.len().max(1).ilog2() as usize)
            .sum::<usize>();
        for (key, index) in trilinear {
            model.spend(lookup)?;
            if key.len() != inputs.len() {
                return Err(invalid_selection());
            }
            if key
                .iter()
                .zip(inputs)
                .all(|(&(s, n, i), (grade, support))| {
                    (s, n) == (grade.rank, grade.degree) && support.binary_search(&i).is_ok()
                })
            {
                model.spend(1 + coordinates.len().max(1).ilog2() as usize)?;
                if !coordinates.remove(index) {
                    check_storage(retained_result, 4 * (coordinates.len() + 1))?;
                    coordinates.insert(*index);
                }
            }
        }
        if coordinates.is_empty() {
            continue;
        }
        let (s, t) = null_bidegree(inputs.map(|(grade, _)| grade))?;
        let coordinates: Vec<_> = coordinates.into_iter().collect();
        let shift = group(model, (s, t))?.representative(model, &coordinates)?;
        let shift_cells = word_cells(&shift);
        check_storage(retained_result, coordinates.len() + shift_cells)?;
        let term = match slot {
            0 => {
                let end = repair.tensors.cobar(model, W)?;
                concatenate(
                    model,
                    &shift,
                    &end,
                    retained_result + shift_cells + word_cells(&end),
                )?
            }
            1 => {
                let start = repair.tensors.cobar(model, X)?;
                concatenate(
                    model,
                    &start,
                    &shift,
                    retained_result + shift_cells + word_cells(&start),
                )?
            }
            _ => shift,
        };
        append(model, result, term, retained)?;
    }
    Ok(())
}

fn invalid_selection() -> Error {
    Error::plain("Singer quartic conditional selection failed certification")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rv_poly::hit::transfer::domain::Grade;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn inputs(degrees: [usize; 4]) -> [Input<'static>; 4] {
        degrees.map(|degree| (Grade { rank: 1, degree }, &[0usize][..]))
    }

    fn verify(model: &mut Model, result: &Selection, candidate: &[usize]) {
        let ext = success(group(model, result.grade));
        assert!(success(cobar::differential_support(model, &result.cobar)).is_empty());
        assert_eq!(success(ext.project(model, &result.cobar)), candidate);
        let representative = success(ext.representative(model, candidate));
        assert_eq!(
            success(cobar::differential_support(model, &result.null)),
            success(cobar::add_support(model, &result.cobar, &representative)),
        );
    }

    #[test]
    fn selected_internal_triple_renormalizes_by_its_actual_cobar_cycle() {
        let mut model = Model::new();
        let quartet = inputs([0, 1, 3, 0]);
        let query = success(compute(&mut model, quartet));
        assert_eq!(query.repair.grade(), (2, 8));
        let base = success(query.repair.canonical(&mut model));
        let ext = success(group(&mut model, (2, 8)));
        assert_eq!(success(ext.project(&mut model, &base)), [0]);
        let selected = success(query.select(&mut model, 0, &[]));
        assert_eq!(selected.cardinality, 1);
        assert_eq!(selected.free, []);
        assert!(selected.binary.is_empty());
        assert_eq!(
            selected.trilinear,
            [(Rc::from([(1, 0, 0), (1, 1, 0), (2, 3, 0)]), 0)]
        );
        let cycle = success(ext.representative(&mut model, &[0]));
        assert_eq!(
            selected.cobar,
            success(cobar::add_support(&mut model, &base, &cycle))
        );
        assert_ne!(selected.cobar, base);
        verify(&mut model, &selected, &[]);
        assert!(selected.report().contains("binary shifts 0"));
        assert!(query.select(&mut model, 1, &[]).is_err());
    }

    #[test]
    fn actual_binary_repair_can_be_extended_to_a_nonzero_candidate() {
        let mut model = Model::new();
        let query = success(compute(&mut model, inputs([3, 0, 3, 0])));
        assert_eq!(query.repair.grade(), (2, 10));
        let raw_class = success(
            query
                .repair
                .project(&mut model, query.repair.affine().unwrap().0),
        );
        assert!(raw_class.is_empty());
        let selected = success(query.select(&mut model, 0, &[0]));
        let alternate = success(query.select(&mut model, 1, &[0]));
        for entry in [&selected, &alternate] {
            assert_eq!(entry.cardinality, 2);
            assert!(!entry.cobar.is_empty());
            assert!(!entry.binary.is_empty());
            verify(&mut model, entry, &[0]);
        }
        assert!(!selected.trilinear.is_empty());
        assert_eq!(selected.free, []);
        assert_eq!(alternate.free, [0]);
        assert_ne!(selected.binary, alternate.binary);
        assert!(query.select(&mut model, 2, &[0]).is_err());
        assert!(query.select(&mut model, 0, &[1]).is_err());
    }

    #[test]
    fn counted_unranking_matches_independent_lexicographic_filtering() {
        let mut model = Model::new();
        let query = success(compute(&mut model, inputs([0, 0, 3, 3])));
        let solution = query.solution.as_ref().unwrap();
        let width = solution.map.linear.len();
        assert_eq!(width, 3);
        let candidate = vec![0];
        let mut direct = Vec::new();
        for mask in 0..1usize << width {
            model.reset_work();
            let free: Vec<_> = (0..width)
                .filter(|&bit| mask & (1 << (width - bit - 1)) != 0)
                .collect();
            let raw = success(query.repair.expand(&mut model, &free));
            let class = success(query.repair.project(&mut model, &raw));
            let difference = success(xor(&mut model, &class, &candidate));
            if success(solution.trilinear.contains(&mut model, &difference)) {
                direct.push(free);
            }
        }
        assert_eq!(direct.len(), 8);
        for (index, expected) in direct.into_iter().enumerate() {
            model.reset_work();
            let selected = success(query.select(&mut model, index as i128, &candidate));
            assert_eq!(selected.free, expected);
            verify(&mut model, &selected, &candidate);
        }
    }

    #[test]
    fn rejected_indices_are_checked_and_a_branch_count_mismatch_is_detected() {
        let mut model = Model::new();
        assert!(select(&mut model, -1, &[], inputs([0, 1, 3, 0])).is_err());
        let Err(blocked) = select(&mut model, 0, &[], inputs([0, 1, 0, 3])) else {
            panic!("blocked repair admitted a witness");
        };
        assert!(blocked.message.contains("outside 0..0"));
        assert!(unrank(&mut model, 1, 0, 3, 0, |_, _| Ok(1)).is_err());
    }
}
