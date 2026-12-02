use std::collections::BTreeMap;
use std::rc::Rc;

use super::super::super::pair;
use super::super::Grade;
use super::{concatenate, multiply, secondary, word_cells, Input};
use crate::adams::Adams;
use crate::cobar::Word;
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::linear::{xor, Basis};
use crate::model::{Model, Value};

pub(crate) mod joint;

type Generator = (usize, usize, usize);
type Pair = [Generator; 2];
type Triple = [Generator; 3];
type ExtDegree = (usize, usize);
type Row = (Triple, usize);
type Change = (Generator, Generator, usize);

const TRIPLE_CELLS: usize = 9;
const ROW_CELLS: usize = 1 + TRIPLE_CELLS;
const CHANGE_CELLS: usize = 7;

pub(crate) struct Gauge {
    triples: usize,
    target: usize,
    parameters: usize,
    rank: usize,
    residual: Vec<Row>,
    witness: Witness,
}

enum Witness {
    Correction(Vec<Change>),
    Detector(Vec<Row>),
}

impl Gauge {
    pub(crate) fn summary(&self) -> String {
        let removable = if self.residual.is_empty() {
            "yes"
        } else {
            "no"
        };
        format!(
            "triples {}, target {}, parameters {}, rank {}, residual {:?}, removable {removable}",
            self.triples, self.target, self.parameters, self.rank, self.residual
        )
    }

    pub(crate) fn witness(&self) -> String {
        match &self.witness {
            Witness::Correction(support) => format!("correction {support:?}, verified = yes"),
            Witness::Detector(support) => format!("detector {support:?}, pairing = 1"),
        }
    }
}

pub(crate) fn compute(model: &mut Model, rank: usize, degree: usize) -> Result<Gauge> {
    if rank < 3 {
        return Err(Error::plain(
            "Singer gauge requires total rank at least three",
        ));
    }
    let grade = Grade::new(rank, degree)?;
    let triples = triples(model, grade, 0)?;
    if triples.is_empty() {
        return Ok(Gauge {
            triples: 0,
            target: 0,
            parameters: 0,
            rank: 0,
            residual: Vec::new(),
            witness: Witness::Correction(Vec::new()),
        });
    }

    let slice = Slice::build(model, grade, triples, 0)?;
    let mut actions = Actions::default();
    let mut span = Basis::default();
    let parameters = slice.parameters;
    for (index, parameter) in slice.parameters().enumerate() {
        let retained = slice.cells + span.cells();
        let column = actions.column(model, &slice, parameter, retained)?;
        insert_column(
            model,
            &mut span,
            column,
            Some(index),
            slice.cells + actions.cells,
        )?;
    }

    let rank = span.rank();
    let (residual, certificate) =
        solve(model, span, &slice.obstruction, slice.cells + actions.cells)?;
    let witness = match certificate {
        Certificate::Detector(detector) => Witness::Detector(verify_detector(
            model,
            &slice,
            &mut actions,
            &residual,
            detector,
        )?),
        Certificate::Correction(correction) => {
            Witness::Correction(verify_correction(model, &slice, &mut actions, &correction)?)
        }
    };
    let witness_cells = match &witness {
        Witness::Correction(support) => CHANGE_CELLS * support.len(),
        Witness::Detector(support) => ROW_CELLS * support.len(),
    };
    drop(actions);
    let residual = slice.decode(model, &residual, slice.cells + witness_cells)?;
    Ok(Gauge {
        triples: slice.triples.len(),
        target: slice.target_dimension,
        parameters,
        rank,
        residual,
        witness,
    })
}

fn triples(model: &mut Model, total: Grade, external: usize) -> Result<Vec<Triple>> {
    let mut triples = Vec::new();
    for x in 1..total.rank - 1 {
        for y in 1..total.rank - x {
            let z = total.rank - x - y;
            for a in 0..=total.degree {
                let dx = dimension(model, x, a)?;
                if dx == 0 {
                    continue;
                }
                for b in 0..=total.degree - a {
                    let dy = dimension(model, y, b)?;
                    if dy == 0 {
                        continue;
                    }
                    let c = total.degree - a - b;
                    let dz = dimension(model, z, c)?;
                    if dz == 0 {
                        continue;
                    }
                    let count = dx.saturating_mul(dy).saturating_mul(dz);
                    check_storage(
                        external.saturating_add(
                            triples
                                .len()
                                .saturating_add(count)
                                .saturating_mul(TRIPLE_CELLS),
                        ),
                    )?;
                    model.spend(TRIPLE_CELLS * count)?;
                    for i in 0..dx {
                        for j in 0..dy {
                            for k in 0..dz {
                                triples.push([(x, a, i), (y, b, j), (z, c, k)]);
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(triples)
}

fn dimension(model: &mut Model, rank: usize, degree: usize) -> Result<usize> {
    model.spend(1)?;
    Ok(model.singer_domain(Grade { rank, degree })?.dimension())
}

#[derive(Clone, Copy)]
enum Action {
    Left,
    Right,
    Internal,
}

struct Event {
    triple: usize,
    action: Action,
}

struct Slot {
    degree: ExtDegree,
    dimension: usize,
    events: Vec<Event>,
}

#[derive(Clone, Copy)]
struct Parameter<'a> {
    pair: Pair,
    degree: ExtDegree,
    index: usize,
    events: &'a [Event],
}

struct Slice {
    triples: Vec<Triple>,
    target: Rc<Adams>,
    target_dimension: usize,
    parameters: usize,
    slots: BTreeMap<Pair, Slot>,
    obstruction: Vec<usize>,
    cells: usize,
}

impl Slice {
    fn build(
        model: &mut Model,
        grade: Grade,
        triples: Vec<Triple>,
        external: usize,
    ) -> Result<Self> {
        check_storage(external + TRIPLE_CELLS * triples.len())?;
        let (rank, total) = grade.ext_bidegree()?;
        let target = group(model, (rank - 1, total))?;
        let mut slice = Self {
            cells: TRIPLE_CELLS * triples.len(),
            target_dimension: triples
                .len()
                .checked_mul(target.rank())
                .ok_or_else(storage_error)?,
            triples,
            target,
            parameters: 0,
            slots: BTreeMap::new(),
            obstruction: Vec::new(),
        };
        let mut products: BTreeMap<Pair, Rc<[usize]>> = BTreeMap::new();
        let mut product_cells = 0;
        for index in 0..slice.triples.len() {
            let [x, y, z] = slice.triples[index];
            slice.record(model, [y, z], index, Action::Left, external + product_cells)?;
            slice.record(
                model,
                [x, y],
                index,
                Action::Right,
                external + product_cells,
            )?;
            // Both internal terms land in the target Ext bidegree. If it
            // vanishes, the proposed internal slots have no parameters.
            if slice.target.rank() == 0 {
                continue;
            }
            for pair in [[x, y], [y, z]] {
                if products.contains_key(&pair) {
                    continue;
                }
                let product_grade = input(&pair[0]).0.product(input(&pair[1]).0)?;
                let support = multiply(model, input(&pair[0]), input(&pair[1]), product_grade)?;
                product_cells += 8 + support.len();
                check_storage(external + slice.cells + product_cells)?;
                products.insert(pair, support.into());
            }
            for &i in products[&[x, y]].iter() {
                let xy = (x.0 + y.0, x.1 + y.1, i);
                slice.record(
                    model,
                    [xy, z],
                    index,
                    Action::Internal,
                    external + product_cells,
                )?;
            }
            for &i in products[&[y, z]].iter() {
                let yz = (y.0 + z.0, y.1 + z.1, i);
                slice.record(
                    model,
                    [x, yz],
                    index,
                    Action::Internal,
                    external + product_cells,
                )?;
            }

            let Value::Class(class) = secondary(model, [input(&x), input(&y), input(&z)])? else {
                unreachable!("Singer associator defines an Ext class")
            };
            check_storage(external + slice.cells + product_cells + class.len())?;
            slice.cells += class.len();
            let base = index * slice.target.rank();
            slice.obstruction.extend(class.iter().map(|&i| base + i));
        }
        Ok(slice)
    }

    fn record(
        &mut self,
        model: &mut Model,
        pair: Pair,
        triple: usize,
        action: Action,
        external: usize,
    ) -> Result<()> {
        self.ensure_slot(model, pair, external)?;
        if let Some(slot) = self.slots.get_mut(&pair) {
            check_storage(self.cells + external + 2)?;
            self.cells += 2;
            slot.events.push(Event { triple, action });
        }
        Ok(())
    }

    fn ensure_slot(&mut self, model: &mut Model, pair: Pair, external: usize) -> Result<()> {
        model.spend(1 + self.slots.len().max(1).ilog2() as usize)?;
        if self.slots.contains_key(&pair) {
            return Ok(());
        }
        let grade = input(&pair[0]).0.product(input(&pair[1]).0)?;
        let (rank, total) = grade.ext_bidegree()?;
        let degree = (rank - 1, total);
        let dimension = group(model, degree)?.rank();
        if dimension != 0 {
            check_storage(self.cells + external + 12)?;
            self.cells += 12;
            self.parameters = self
                .parameters
                .checked_add(dimension)
                .ok_or_else(storage_error)?;
            self.slots.insert(
                pair,
                Slot {
                    degree,
                    dimension,
                    events: Vec::new(),
                },
            );
        }
        Ok(())
    }

    fn parameters(&self) -> impl Iterator<Item = Parameter<'_>> {
        self.slots.iter().flat_map(|(&pair, slot)| {
            (0..slot.dimension).map(move |index| Parameter {
                pair,
                degree: slot.degree,
                index,
                events: &slot.events,
            })
        })
    }

    fn decode(&self, model: &mut Model, support: &[usize], retained: usize) -> Result<Vec<Row>> {
        check_storage(retained + ROW_CELLS * support.len())?;
        model.spend(ROW_CELLS * support.len())?;
        let width = self.target.rank();
        Ok(support
            .iter()
            .map(|&i| (self.triples[i / width], i % width))
            .collect())
    }
}

fn input(generator: &Generator) -> Input<'_> {
    (
        Grade {
            rank: generator.0,
            degree: generator.1,
        },
        std::slice::from_ref(&generator.2),
    )
}

pub(super) fn group(model: &mut Model, (s, t): ExtDegree) -> Result<Rc<Adams>> {
    let ty = model.ext_type(s, t)?;
    model.adams(ty)
}

#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
pub(super) enum Side {
    Left,
    Right,
}

#[derive(Default)]
struct Actions {
    transfers: BTreeMap<Generator, Rc<[Word]>>,
    yoneda: BTreeMap<(Generator, ExtDegree, usize, Side), Rc<[usize]>>,
    cells: usize,
}

impl Actions {
    fn column(
        &mut self,
        model: &mut Model,
        slice: &Slice,
        parameter: Parameter<'_>,
        retained: usize,
    ) -> Result<Vec<usize>> {
        model.spend(1)?;
        if slice.target.rank() == 0 {
            return Ok(Vec::new());
        }
        let mut column = Vec::new();
        for events in parameter.events.chunk_by(|a, b| a.triple == b.triple) {
            let triple = events[0].triple;
            let [x, _, z] = slice.triples[triple];
            let mut support = Vec::new();
            for event in events {
                let live = retained + column.len() + support.len();
                let product;
                let singleton = [parameter.index];
                let term: &[usize] = match event.action {
                    Action::Left => {
                        product = self.yoneda(model, slice, x, parameter, Side::Left, live)?;
                        &product
                    }
                    Action::Right => {
                        product = self.yoneda(model, slice, z, parameter, Side::Right, live)?;
                        &product
                    }
                    Action::Internal => &singleton,
                };
                check_storage(live + self.cells + support.len() + term.len())?;
                support = xor(model, &support, term)?;
            }
            check_storage(retained + self.cells + column.len() + support.len())?;
            let base = triple * slice.target.rank();
            column.extend(support.into_iter().map(|index| base + index));
        }
        Ok(column)
    }

    fn yoneda(
        &mut self,
        model: &mut Model,
        slice: &Slice,
        factor: Generator,
        parameter: Parameter<'_>,
        side: Side,
        retained: usize,
    ) -> Result<Rc<[usize]>> {
        model.spend(1 + self.yoneda.len().max(1).ilog2() as usize)?;
        let key = (factor, parameter.degree, parameter.index, side);
        if let Some(value) = self.yoneda.get(&key) {
            return Ok(value.clone());
        }
        if !self.transfers.contains_key(&factor) {
            let (grade, support) = input(&factor);
            let words = model.singer_domain(grade)?.cobar(model, support)?;
            self.cells += 5 + word_cells(&words);
            check_storage(retained + self.cells)?;
            self.transfers.insert(factor, words.into());
        }
        let image = yoneda_column(
            model,
            &slice.target,
            &self.transfers[&factor],
            parameter.degree,
            parameter.index,
            side,
            retained + self.cells,
        )?;
        self.cells += 9 + image.len();
        check_storage(retained + self.cells)?;
        let image: Rc<[usize]> = image.into();
        self.yoneda.insert(key, image.clone());
        Ok(image)
    }
}

pub(super) fn yoneda_column(
    model: &mut Model,
    target: &Adams,
    factor: &[Word],
    parameter_grade: ExtDegree,
    index: usize,
    side: Side,
    retained: usize,
) -> Result<Vec<usize>> {
    if factor.is_empty() {
        return Ok(Vec::new());
    }
    let basis_word = group(model, parameter_grade)?.representative(model, &[index])?;
    let (left, right): (&[Word], &[Word]) = match side {
        Side::Left => (factor, &basis_word),
        Side::Right => (&basis_word, factor),
    };
    let product = concatenate(model, left, right, retained + word_cells(&basis_word))?;
    target.project(model, &product)
}

pub(in crate::rv_poly::hit::transfer::domain) fn detector(
    model: &mut Model,
    span: &Basis,
    free: usize,
    retained: usize,
) -> Result<Vec<usize>> {
    check_storage(retained + 1)?;
    let mut detector = vec![free];
    // Extend the functional on the free rows to vanish on each pivot row.
    // A pivot below the chosen free row has zero pairing automatically.
    for row in span.vectors() {
        model.spend(1)?;
        let (&pivot, tail) = row.split_last().expect("nonempty pivot row");
        if pivot > free && pair(model, tail, &detector)? {
            check_storage(retained + detector.len() + 1)?;
            detector.push(pivot);
        }
    }
    Ok(detector)
}

enum Certificate {
    Correction(Vec<usize>),
    Detector(Vec<usize>),
}

fn insert_column(
    model: &mut Model,
    span: &mut Basis,
    column: Vec<usize>,
    parameter: Option<usize>,
    retained: usize,
) -> Result<()> {
    let retained = retained + span.cells();
    span.insert_traced(
        model,
        column,
        parameter.into_iter().collect(),
        |_, column, lift| check_storage(retained + 1 + column.len() + lift.len()),
    )?;
    Ok(())
}

fn solve(
    model: &mut Model,
    span: Basis,
    target: &[usize],
    retained: usize,
) -> Result<(Vec<usize>, Certificate)> {
    let retained = retained + span.cells();
    check_storage(retained + target.len())?;
    let (residual, correction) = span.reduce_with_witness(model, target.to_vec(), Vec::new())?;
    let retained = retained + residual.len() + correction.len();
    check_storage(retained)?;
    let certificate = if let Some(&free) = residual.last() {
        Certificate::Detector(detector(model, &span, free, retained)?)
    } else {
        Certificate::Correction(correction)
    };
    Ok((residual, certificate))
}

fn verify_detector(
    model: &mut Model,
    slice: &Slice,
    actions: &mut Actions,
    residual: &[usize],
    detector: Vec<usize>,
) -> Result<Vec<Row>> {
    if !pair(model, &slice.obstruction, &detector)? {
        return Err(Error::plain(
            "Singer gauge detector does not pair to one with the obstruction",
        ));
    }
    let retained = slice.cells + residual.len() + detector.len();
    for parameter in slice.parameters() {
        let column = actions.column(model, slice, parameter, retained)?;
        if pair(model, &column, &detector)? {
            return Err(Error::plain(
                "Singer gauge detector does not annihilate a gauge column",
            ));
        }
    }
    slice.decode(model, &detector, retained + actions.cells)
}

fn verify_correction(
    model: &mut Model,
    slice: &Slice,
    actions: &mut Actions,
    correction: &[usize],
) -> Result<Vec<Change>> {
    let mut image = Vec::new();
    let mut changes = Vec::new();
    let mut columns = slice.parameters();
    let mut next = 0;
    for &index in correction {
        model.spend(index - next + 1)?;
        let parameter = columns
            .nth(index - next)
            .expect("correction uses a gauge column");
        next = index + 1;
        let retained = slice.cells + correction.len() + CHANGE_CELLS * changes.len();
        let column = actions.column(model, slice, parameter, retained + image.len())?;
        check_storage(retained + actions.cells + 2 * (image.len() + column.len()) + CHANGE_CELLS)?;
        image = xor(model, &image, &column)?;
        changes.push((parameter.pair[0], parameter.pair[1], parameter.index));
    }
    model.spend(image.len() + slice.obstruction.len())?;
    if image != slice.obstruction {
        return Err(Error::plain(
            "Singer gauge correction failed to reproduce the obstruction",
        ));
    }
    Ok(changes)
}

fn check_storage(cells: usize) -> Result<()> {
    if cells > MAX_PIVOT_CELLS {
        return Err(storage_error());
    }
    Ok(())
}

fn storage_error() -> Error {
    Error::plain("Singer gauge exceeds the workspace storage limit")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn the_middle_h0_h1_h0_obstruction_has_a_dual_detector() {
        let mut model = Model::new();
        let gauge = success(compute(&mut model, 3, 1));
        assert_eq!(
            (gauge.triples, gauge.target, gauge.parameters, gauge.rank),
            (3, 3, 3, 2)
        );
        let middle = ([(1, 0, 0), (1, 1, 0), (1, 0, 0)], 0);
        assert_eq!(gauge.residual, [middle]);
        let Witness::Detector(detector) = gauge.witness else {
            panic!("expected a dual obstruction detector");
        };
        assert_eq!(detector, [middle]);
    }

    #[test]
    fn nonzero_obstruction_can_be_removed_by_shared_bilinear_changes() {
        let mut model = Model::new();
        let gauge = success(compute(&mut model, 3, 6));
        assert_eq!(
            (gauge.triples, gauge.target, gauge.parameters, gauge.rank),
            (3, 3, 5, 3)
        );
        assert!(gauge.residual.is_empty());
        let Witness::Correction(correction) = gauge.witness else {
            panic!("expected a correction");
        };
        assert_eq!(
            correction,
            [
                ((1, 0, 0), (2, 6, 0), 0),
                ((1, 3, 0), (1, 3, 0), 0),
                ((1, 3, 0), (2, 3, 0), 0),
            ]
        );
    }

    #[test]
    fn empty_slices_and_invalid_bidegrees() {
        let mut model = Model::new();
        let gauge = success(compute(&mut model, 3, 12));
        assert_eq!(
            (gauge.triples, gauge.target, gauge.parameters, gauge.rank),
            (0, 0, 0, 0)
        );
        assert!(matches!(gauge.witness, Witness::Correction(support) if support.is_empty()));
        let gauge = success(compute(&mut model, 3, 0));
        assert_eq!(
            (gauge.triples, gauge.target, gauge.parameters, gauge.rank),
            (1, 0, 1, 0)
        );
        assert!(compute(&mut model, 2, 0).is_err());
        assert!(compute(&mut model, 3, usize::MAX).is_err());
    }

    #[test]
    fn independent_triple_corrections_need_not_extend_to_one_bilinear_change() {
        let mut model = Model::new();
        let gauge = success(compute(&mut model, 4, 6));
        assert_eq!(
            (gauge.triples, gauge.target, gauge.parameters, gauge.rank),
            (18, 18, 13, 9)
        );
        assert_eq!(gauge.residual.len(), 4);
        let Witness::Detector(detector) = gauge.witness else {
            panic!("expected a simultaneous obstruction detector");
        };
        assert_eq!(
            detector,
            [
                ([(1, 3, 0), (2, 0, 0), (1, 3, 0)], 0),
                ([(1, 3, 0), (2, 2, 0), (1, 1, 0)], 0),
                ([(2, 2, 0), (1, 1, 0), (1, 3, 0)], 0),
            ]
        );

        model.reset_work();
        let grade = success(Grade::new(4, 6));
        let triples = success(triples(&mut model, grade, 0));
        let slice = success(Slice::build(&mut model, grade, triples, 0));
        assert_eq!(slice.obstruction, [1, 3, 7, 9]);
        let mut actions = Actions::default();
        let mut supported = [false; 18];
        for parameter in slice.parameters() {
            let column = success(actions.column(&mut model, &slice, parameter, slice.cells));
            for row in column {
                supported[row] = true;
            }
        }
        assert!(slice.obstruction.iter().all(|&i| supported[i]));
    }
}
