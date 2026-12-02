use std::collections::BTreeMap;
use std::rc::Rc;

use super::super::super::Grade;
use super::super::gauge::{detector, group, yoneda_column, Side};
use super::{check_storage, multiply, total_grade, word_cells, Input, MAX_ARITY};
use crate::adams::Adams;
use crate::cobar::Word;
use crate::error::{Error, Result};
use crate::linear::{xor, Basis};
use crate::model::Model;
use crate::rv_poly::hit::transfer::pair;

type ExtDegree = (usize, usize);
type Generator = (usize, usize, usize);
type Parameter = (Rc<[Generator]>, usize);

pub(crate) struct Locus {
    grade: ExtDegree,
    target_rank: usize,
    canonical: Vec<usize>,
    columns: Vec<(Parameter, Vec<usize>)>,
    span: Basis,
    cells: usize,
}

pub(crate) enum Choice {
    Correction(Vec<Parameter>),
    Detector(Vec<usize>),
}

impl Choice {
    pub(crate) fn report(&self) -> String {
        match self {
            Self::Correction(changes) => format!("correction {changes:?}, verified = yes"),
            Self::Detector(dual) => format!("detector {dual:?}, pairing = 1"),
        }
    }
}

impl Locus {
    pub(crate) fn image_basis(&self) -> &Basis {
        &self.span
    }

    pub(crate) fn storage(&self) -> usize {
        self.cells + self.span.cells()
    }

    pub(crate) fn summary(&self, model: &mut Model) -> Result<String> {
        let (s, t) = self.grade;
        let zero = if self.contains(model, &[])? {
            "yes"
        } else {
            "no"
        };
        Ok(format!(
            "target Ext({s},{t}) rank {}, canonical {:?}, indeterminacy dimension {}, zero attainable {zero}",
            self.target_rank,
            self.canonical,
            self.image_basis().rank(),
        ))
    }

    pub(crate) fn contains(&self, model: &mut Model, candidate: &[usize]) -> Result<bool> {
        let difference = self.difference(model, candidate)?;
        Ok(self.span.reduce(model, difference)?.is_empty())
    }

    pub(crate) fn choice(&self, model: &mut Model, candidate: &[usize]) -> Result<Choice> {
        let difference = self.difference(model, candidate)?;
        let (residual, witness) =
            self.span
                .reduce_with_witness(model, difference.clone(), Vec::new())?;
        let retained = self.storage() + difference.len();
        check_storage(retained + residual.len() + witness.len())?;
        if let Some(&free) = residual.last() {
            let dual = detector(
                model,
                &self.span,
                free,
                retained + residual.len() + witness.len(),
            )?;
            if !pair(model, &difference, &dual)? {
                return Err(Error::plain(
                    "Singer higher locus detector did not detect the difference",
                ));
            }
            for (_, column) in &self.columns {
                if pair(model, column, &dual)? {
                    return Err(Error::plain(
                        "Singer higher locus detector does not annihilate a choice column",
                    ));
                }
            }
            return Ok(Choice::Detector(dual));
        }

        let mut image = Vec::new();
        let mut parameters = Vec::new();
        let retained = retained + witness.len();
        for index in witness {
            let (parameter, column) = &self.columns[index];
            check_storage(
                retained + 2 * (image.len() + column.len()) + 3 * (parameters.len() + 1),
            )?;
            image = xor(model, &image, column)?;
            parameters.push(parameter.clone());
        }
        model.spend(image.len() + difference.len())?;
        if image != difference {
            return Err(Error::plain(
                "Singer higher locus correction did not reproduce the difference",
            ));
        }
        Ok(Choice::Correction(parameters))
    }

    fn difference(&self, model: &mut Model, candidate: &[usize]) -> Result<Vec<usize>> {
        model.spend(candidate.len())?;
        if candidate.windows(2).any(|p| p[0] >= p[1])
            || candidate
                .last()
                .is_some_and(|&index| index >= self.target_rank)
        {
            return Err(Error::plain(
                "Singer higher locus candidate has invalid Ext coordinates",
            ));
        }
        check_storage(self.storage() + 2 * (candidate.len() + self.canonical.len()))?;
        xor(model, candidate, &self.canonical)
    }
}

pub(crate) fn check_arity(arity: usize) -> Result<()> {
    if !(3..=MAX_ARITY).contains(&arity) {
        return Err(Error::plain(format!(
            "Singer higher locus requires between 3 and {MAX_ARITY} inputs"
        )));
    }
    Ok(())
}

pub(crate) fn bidegree(grades: &[Grade]) -> Result<(usize, usize)> {
    check_arity(grades.len())?;
    super::bidegree(grades)
}

pub(crate) fn compute(model: &mut Model, inputs: &[Input<'_>]) -> Result<Locus> {
    check_arity(inputs.len())?;
    let (grade, words) = super::evaluate(model, inputs)?;
    let canonical = group(model, grade)?.project(model, &words)?;
    drop(words);
    variation(model, inputs, canonical)
}

// A zero offset gives the pure linear correction image, independently of
// whether the canonical lower contractions exist for this tuple.
pub(crate) fn variation(
    model: &mut Model,
    inputs: &[Input<'_>],
    canonical: Vec<usize>,
) -> Result<Locus> {
    check_arity(inputs.len())?;
    let total = total_grade(inputs.len(), inputs.iter().map(|&(grade, _)| grade))?;
    let grade = super::obstruction_grade(total, inputs.len())?;
    let target = group(model, grade)?;
    let mut locus = Locus {
        grade,
        target_rank: target.rank(),
        cells: canonical.len(),
        canonical,
        columns: Vec::new(),
        span: Basis::default(),
    };
    if locus.target_rank != 0 && inputs.iter().all(|(_, support)| !support.is_empty()) {
        locus.build_columns(model, inputs, &target)?;
    }
    Ok(locus)
}

#[derive(Clone, Copy)]
enum Action {
    Left = 1,
    Right = 2,
    Internal = 4,
}

struct Slot {
    degree: ExtDegree,
    dimension: usize,
    actions: u8,
}

impl Slot {
    fn has(&self, action: Action) -> bool {
        self.actions & action as u8 != 0
    }
}

#[derive(Default)]
struct Events {
    slots: BTreeMap<Vec<Generator>, Slot>,
    cells: usize,
}

impl Events {
    fn record(
        &mut self,
        model: &mut Model,
        inputs: &[Input<'_>],
        degree: ExtDegree,
        dimension: usize,
        action: Action,
        retained: usize,
    ) -> Result<()> {
        if dimension == 0 || inputs.iter().any(|(_, support)| support.is_empty()) {
            return Ok(());
        }
        let key_cells = 3 * inputs.len();
        let count = inputs.iter().fold(1usize, |count, (_, support)| {
            count.saturating_mul(support.len())
        });
        check_storage(count.saturating_mul(key_cells))?;
        model.spend(count * key_cells)?;
        // A role contributes a tensor of the actual coordinate supports.
        // Equal ordered basis tuples index the same multilinear parameter.
        for mut index in 0..count {
            let key: Vec<_> = inputs
                .iter()
                .map(|(grade, support)| {
                    let generator = (grade.rank, grade.degree, support[index % support.len()]);
                    index /= support.len();
                    generator
                })
                .collect();
            model.spend(key_cells * (1 + self.slots.len().max(1).ilog2() as usize))?;
            if let Some(slot) = self.slots.get_mut(&key) {
                debug_assert_eq!((slot.degree, slot.dimension), (degree, dimension));
                slot.actions ^= action as u8;
            } else {
                check_storage(retained + self.cells + key_cells + 7)?;
                self.cells += key_cells + 7;
                self.slots.insert(
                    key,
                    Slot {
                        degree,
                        dimension,
                        actions: action as u8,
                    },
                );
            }
        }
        Ok(())
    }
}

struct Outer {
    side: Side,
    words: Vec<Word>,
    columns: BTreeMap<usize, Vec<usize>>,
    cells: usize,
}

impl Outer {
    fn new(side: Side, words: Vec<Word>) -> Self {
        Self {
            side,
            cells: word_cells(&words),
            words,
            columns: BTreeMap::new(),
        }
    }

    fn column(
        &mut self,
        model: &mut Model,
        target: &Adams,
        slot: &Slot,
        index: usize,
        retained: usize,
    ) -> Result<(&[usize], usize)> {
        model.spend(1 + self.columns.len().max(1).ilog2() as usize)?;
        if let std::collections::btree_map::Entry::Vacant(entry) = self.columns.entry(index) {
            // Every slot involving this outer action has the same grade.
            let column = yoneda_column(
                model,
                target,
                &self.words,
                slot.degree,
                index,
                self.side,
                retained + self.cells,
            )?;
            check_storage(retained + self.cells + column.len() + 4)?;
            self.cells += column.len() + 4;
            entry.insert(column);
        }
        Ok((&self.columns[&index], self.cells))
    }
}

impl Locus {
    fn build_columns(
        &mut self,
        model: &mut Model,
        inputs: &[Input<'_>],
        target: &Adams,
    ) -> Result<()> {
        let last = inputs.len() - 1;
        let (first_grade, first_support) = inputs[0];
        let (last_grade, last_support) = inputs[last];
        let first = model
            .singer_domain(first_grade)?
            .cobar(model, first_support)?;
        let end = model
            .singer_domain(last_grade)?
            .cobar(model, last_support)?;
        let mut outer = [Outer::new(Side::Left, first), Outer::new(Side::Right, end)];
        let outer_cells = self.cells + outer[0].cells + outer[1].cells;
        check_storage(outer_cells)?;

        let mut events = Events::default();
        for (action, slots, outer) in [
            (Action::Left, &inputs[1..], &outer[0]),
            (Action::Right, &inputs[..last], &outer[1]),
        ] {
            if outer.words.is_empty() {
                continue;
            }
            let total = total_grade(slots.len(), slots.iter().map(|&(grade, _)| grade))?;
            let (rank, degree) = total.ext_bidegree()?;
            let degree = (rank - slots.len() + 1, degree);
            let dimension = group(model, degree)?.rank();
            events.record(model, slots, degree, dimension, action, outer_cells)?;
        }
        for index in 0..last {
            let x = inputs[index];
            let y = inputs[index + 1];
            let grade = x.0.product(y.0)?;
            let product = multiply(model, x, y, grade)?;
            check_storage(outer_cells + events.cells + product.len())?;
            let merged: Vec<_> = inputs[..index]
                .iter()
                .copied()
                .chain([(grade, product.as_slice())])
                .chain(inputs[index + 2..].iter().copied())
                .collect();
            events.record(
                model,
                &merged,
                self.grade,
                self.target_rank,
                Action::Internal,
                outer_cells + product.len(),
            )?;
        }

        let mut event_cells = events.cells;
        for (key, slot) in events.slots {
            let key_cells = 3 * key.len();
            let slot_cells = key_cells + 7;
            event_cells -= slot_cells;
            if slot.actions == 0 {
                continue;
            }
            let key: Rc<[Generator]> = key.into();
            let initial = self.columns.len();
            for index in 0..slot.dimension {
                model.spend(1)?;
                let mut column = Vec::new();
                if slot.has(Action::Internal) {
                    column.push(index);
                }
                for (side, action) in [Action::Left, Action::Right].into_iter().enumerate() {
                    if slot.has(action) {
                        let live =
                            self.storage() + event_cells + slot_cells + outer[1 - side].cells;
                        let (image, cached) =
                            outer[side].column(model, target, &slot, index, live + column.len())?;
                        check_storage(live + cached + 2 * column.len() + image.len())?;
                        column = xor(model, &column, image)?;
                    }
                }
                // Zero columns impose no condition on the coset or its detectors.
                if column.is_empty() {
                    continue;
                }
                let column_cells = 6 + column.len();
                let retained = self.storage()
                    + event_cells
                    + slot_cells
                    + outer[0].cells
                    + outer[1].cells
                    + column_cells;
                check_storage(retained + column.len() + 1)?;
                let id = self.columns.len();
                self.span
                    .insert_traced(model, column.clone(), vec![id], |_, image, witness| {
                        check_storage(retained + 1 + image.len() + witness.len())
                    })?;
                self.cells += column_cells;
                self.columns.push(((key.clone(), index), column));
            }
            if self.columns.len() > initial {
                self.cells += key_cells + 2;
            }
        }
        check_storage(self.storage())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn generator(degree: usize) -> Input<'static> {
        (Grade { rank: 1, degree }, &[0])
    }

    #[test]
    fn the_middle_triple_has_a_separating_detector() {
        let mut model = Model::new();
        let h0 = generator(0);
        let h1 = generator(1);
        let locus = success(compute(&mut model, &[h0, h1, h0]));
        assert_eq!((locus.grade, locus.target_rank), ((2, 4), 1));
        assert_eq!(locus.canonical, [0]);
        assert_eq!(locus.span.rank(), 0);
        assert!(!success(locus.contains(&mut model, &[])));
        assert!(success(locus.contains(&mut model, &[0])));
        assert!(
            matches!(success(locus.choice(&mut model, &[])), Choice::Detector(dual) if dual == [0])
        );
    }

    #[test]
    fn the_fourth_obstruction_can_be_removed_by_the_last_internal_parameter() {
        let mut model = Model::new();
        let h0 = generator(0);
        let h1 = generator(1);
        let h2 = generator(3);
        let locus = success(compute(&mut model, &[h0, h1, h2, h0]));
        assert_eq!((locus.grade, locus.target_rank), ((2, 8), 1));
        assert_eq!(locus.canonical, [0]);
        assert_eq!(locus.span.rank(), 1);
        assert!(success(locus.contains(&mut model, &[])));
        let Choice::Correction(support) = success(locus.choice(&mut model, &[])) else {
            panic!("expected a correction");
        };
        assert_eq!(support, [(Rc::from([(1, 0, 0), (1, 1, 0), (2, 3, 0)]), 0)]);
    }

    #[test]
    fn the_two_nonzero_outer_actions_of_a_repeated_parameter_cancel() {
        let mut model = Model::new();
        let h0 = generator(0);
        let locus = success(compute(&mut model, &[h0; 5]));
        assert_eq!((locus.grade, locus.target_rank), ((2, 5), 1));
        let target = success(group(&mut model, locus.grade));
        let factor = success(success(model.singer_domain(h0.0)).cobar(&mut model, h0.1));
        for side in [Side::Left, Side::Right] {
            assert_eq!(
                success(yoneda_column(
                    &mut model,
                    &target,
                    &factor,
                    (1, 4),
                    0,
                    side,
                    0
                )),
                [0]
            );
        }
        assert_eq!(locus.columns.len(), 4);
        assert!(locus
            .columns
            .iter()
            .all(|((key, _), _)| key.iter().any(|generator| generator.0 == 2)));
        assert!(locus.canonical.is_empty());
        assert_eq!(locus.span.rank(), 1);
    }

    #[test]
    fn empty_inputs_are_linear_and_proper_lower_obstructions_propagate() {
        let mut model = Model::new();
        let h0 = generator(0);
        let h1 = generator(1);
        let zero: Input<'_> = (Grade { rank: 1, degree: 2 }, &[]);
        let locus = success(compute(&mut model, &[h0, zero, h0]));
        assert_eq!(locus.target_rank, 1);
        assert_eq!(locus.span.rank(), 0);
        assert!(success(locus.contains(&mut model, &[])));
        assert!(!success(locus.contains(&mut model, &[0])));
        assert!(locus.contains(&mut model, &[1]).is_err());

        let error = compute(&mut model, &[h0, h1, h0, zero])
            .err()
            .expect("proper triple obstruction");
        assert!(error.message.contains("proper arity 3 class in Ext(2,4)"));
        let pure = success(variation(&mut model, &[h0, h1, h0, zero], Vec::new()));
        assert_eq!(pure.image_basis().rank(), 0);
        assert!(compute(&mut model, &[h0; 2]).is_err());
        assert!(compute(&mut model, &[h0; MAX_ARITY + 1]).is_err());
    }
}
