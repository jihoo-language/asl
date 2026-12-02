//! Simultaneous binary homotopy corrections for one ordered Singer quartet.

pub(crate) mod quadratic;

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use super::super::super::{check_storage, pair};
use super::super::{decomposition::product_null_from_cobars, Grade};
use super::gauge::{detector, group, yoneda_column, Side};
use super::{
    append, associator, check_grade, check_nonzero_supports, concatenate, higher, multiply,
    primitive, word_cells, Input,
};
use crate::adams::Adams;
use crate::cobar::{self, Word};
use crate::error::{Error, Result};
use crate::linear::{xor, Basis};
use crate::model::{Model, Value};

type ExtDegree = (usize, usize);
type Generator = (usize, usize, usize);
type Pair = [Generator; 2];
pub(crate) type Parameter = (Pair, usize);

#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
struct Interval(usize, usize);

const X: Interval = Interval(0, 1);
const Y: Interval = Interval(1, 2);
const Z: Interval = Interval(2, 3);
const W: Interval = Interval(3, 4);
const XY: Interval = Interval(0, 2);
const YZ: Interval = Interval(1, 3);
const ZW: Interval = Interval(2, 4);
const TRIPLES: [[Interval; 3]; 5] = [[X, Y, Z], [Y, Z, W], [XY, Z, W], [X, YZ, W], [X, Y, ZW]];

impl Interval {
    fn join(self, right: Self) -> Self {
        debug_assert_eq!(self.1, right.0);
        Self(self.0, right.1)
    }
}

struct Tensors {
    inputs: [[Option<(Grade, Vec<usize>)>; 5]; 4],
    cells: usize,
}

impl Tensors {
    fn new(model: &mut Model, inputs: [Input<'_>; 4]) -> Result<Self> {
        check_nonzero_supports(model, &inputs)?;
        let mut tensors = Self {
            inputs: Default::default(),
            cells: 4 * 5 * 5,
        };
        for (interval, input) in [X, Y, Z, W].into_iter().zip(inputs) {
            check_storage(tensors.cells + input.1.len())?;
            model.spend(input.1.len())?;
            tensors.store(interval, input.0, input.1.to_vec())?;
        }
        for size in 2..=4 {
            for start in 0..=4 - size {
                let end = start + size;
                let left = tensors.input(Interval(start, end - 1));
                let right = tensors.input(Interval(end - 1, end));
                let grade = left.0.product(right.0)?;
                let support = multiply(model, left, right, grade)?;
                tensors.store(Interval(start, end), grade, support)?;
            }
        }
        Ok(tensors)
    }

    fn store(&mut self, interval: Interval, grade: Grade, support: Vec<usize>) -> Result<()> {
        self.cells += support.len();
        check_storage(self.cells)?;
        self.inputs[interval.0][interval.1] = Some((grade, support));
        Ok(())
    }

    fn input(&self, interval: Interval) -> Input<'_> {
        let (grade, support) = self.inputs[interval.0][interval.1]
            .as_ref()
            .expect("nonempty contiguous interval");
        (*grade, support.as_slice())
    }

    fn cobar(&self, model: &mut Model, interval: Interval) -> Result<Vec<Word>> {
        let (grade, support) = self.input(interval);
        if support.is_empty() {
            return Ok(Vec::new());
        }
        model.singer_domain(grade)?.cobar(model, support)
    }

    // The two exterior corrections multiply by C(a) or C(c). The other
    // two evaluate a binary correction on a product and the remaining input.
    fn terms(triple: [Interval; 3]) -> [(Interval, Interval, Action); 4] {
        let [a, b, c] = triple;
        [
            (b, c, Action::Outer(a, Side::Left)),
            (a, b, Action::Outer(c, Side::Right)),
            (a.join(b), c, Action::Internal),
            (a, b.join(c), Action::Internal),
        ]
    }
}

#[derive(Clone, Copy)]
enum Action {
    Outer(Interval, Side),
    Internal,
}

struct Constraint {
    grade: ExtDegree,
    offset: usize,
    target: Rc<Adams>,
}

struct Slot {
    grade: ExtDegree,
    dimension: usize,
    events: Vec<(usize, Action)>,
}

fn record(
    model: &mut Model,
    slots: &mut BTreeMap<Pair, Slot>,
    (left, right): (Input<'_>, Input<'_>),
    event: (usize, Action),
    retained: usize,
    cells: &mut usize,
) -> Result<()> {
    if left.1.is_empty() || right.1.is_empty() {
        return Ok(());
    }
    let (rank, t) = left.0.product(right.0)?.ext_bidegree()?;
    let grade = (rank - 1, t);
    let dimension = group(model, grade)?.rank();
    if dimension == 0 {
        return Ok(());
    }
    for &a in left.1 {
        for &b in right.1 {
            model.spend(6 * (1 + slots.len().max(1).ilog2() as usize))?;
            let key = [
                (left.0.rank, left.0.degree, a),
                (right.0.rank, right.0.degree, b),
            ];
            let slot = match slots.entry(key) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    *cells += 12;
                    check_storage(retained + *cells)?;
                    entry.insert(Slot {
                        grade,
                        dimension,
                        events: Vec::new(),
                    })
                }
                std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
            };
            *cells += 4;
            check_storage(retained + *cells)?;
            slot.events.push(event);
        }
    }
    Ok(())
}

pub(crate) fn bidegree(grades: [Grade; 4]) -> Result<ExtDegree> {
    higher::bidegree(&grades)
}

enum Certificate {
    Repaired(Vec<usize>),
    Blocked(Vec<usize>),
}

pub(crate) struct Repair {
    tensors: Tensors,
    grade: ExtDegree,
    /// The row order is the five triples, followed by each Ext basis order.
    rows: Vec<(ExtDegree, usize, usize)>,
    rhs: Vec<usize>,
    parameters: Vec<Parameter>,
    columns: Vec<Vec<usize>>,
    span: Basis,
    free: Vec<usize>,
    certificate: Certificate,
    cells: usize,
}

pub(crate) fn prepare(model: &mut Model, inputs: [Input<'_>; 4]) -> Result<Repair> {
    let grade = bidegree(inputs.map(|(grade, _)| grade))?;
    let tensors = Tensors::new(model, inputs)?;
    let mut constraints = Vec::new();
    let mut rhs = Vec::new();
    let mut row_count = 0usize;
    for triple in TRIPLES {
        let inputs = triple.map(|interval| tensors.input(interval));
        let grade = super::bidegree(inputs.map(|(grade, _)| grade))?;
        let target = group(model, grade)?;
        let canonical = associator(model, inputs)?;
        let retained = tensors.cells + rhs.len() + word_cells(&canonical);
        check_storage(retained)?;
        let support = target.project(model, &canonical)?;
        check_storage(retained + support.len())?;
        rhs.extend(support.into_iter().map(|coordinate| row_count + coordinate));
        let width = target.rank();
        constraints.push(Constraint {
            grade,
            offset: row_count,
            target,
        });
        row_count += width;
    }

    let mut slots = BTreeMap::new();
    let mut event_cells = 0;
    let base = tensors.cells + rhs.len() + constraints.len() * 6;
    for (row, triple) in TRIPLES.into_iter().enumerate() {
        for (left, right, action) in Tensors::terms(triple) {
            record(
                model,
                &mut slots,
                (tensors.input(left), tensors.input(right)),
                (row, action),
                base,
                &mut event_cells,
            )?;
        }
    }

    let mut chains = ChainCache::new(&tensors, &[], &[]);
    let mut parameters = Vec::new();
    let mut columns = Vec::new();
    let mut free = Vec::new();
    let mut span = Basis::default();
    let mut matrix_cells = 0;
    for (key, slot) in slots {
        for generator in 0..slot.dimension {
            model.spend(1)?;
            let retained = base + event_cells + matrix_cells + span.cells();
            let mut column = Vec::new();
            for &(row, action) in &slot.events {
                let constraint = &constraints[row];
                if constraint.target.rank() == 0 {
                    continue;
                }
                let mut image = match action {
                    Action::Outer(factor, side) => {
                        let words = chains.cobar(model, factor, retained + column.len())?;
                        yoneda_column(
                            model,
                            &constraint.target,
                            &words,
                            slot.grade,
                            generator,
                            side,
                            retained + column.len() + chains.cells,
                        )?
                    }
                    Action::Internal => {
                        debug_assert_eq!(slot.grade, constraint.grade);
                        vec![generator]
                    }
                };
                model.spend(image.len())?;
                for coordinate in &mut image {
                    *coordinate += constraint.offset;
                }
                check_storage(retained + chains.cells + 2 * (column.len() + image.len()))?;
                column = xor(model, &column, &image)?;
            }

            let id = parameters.len();
            matrix_cells += 10 + column.len();
            let retained = base + event_cells + matrix_cells + span.cells() + chains.cells;
            check_storage(retained + column.len() + 1)?;
            let dependence =
                span.insert_traced(model, column.clone(), vec![id], |_, pivot, lift| {
                    check_storage(retained + 1 + pivot.len() + lift.len())
                })?;
            if dependence.is_some() {
                free.push(id);
            }
            parameters.push((key, generator));
            columns.push(column);
        }
    }

    let rows = constraints
        .iter()
        .map(|c| (c.grade, c.offset, c.target.rank()))
        .collect();
    drop(chains);
    let cells = base + matrix_cells + span.cells();
    let (residual, correction) = span.reduce_with_witness(model, rhs.clone(), Vec::new())?;
    let retained = cells + rhs.len() + residual.len() + correction.len();
    check_storage(retained)?;
    let certificate = if let Some(&row) = residual.last() {
        let support = detector(model, &span, row, retained)?;
        if !pair(model, &rhs, &support)? {
            return Err(Error::plain(
                "Singer repair detector did not detect the lower obstruction",
            ));
        }
        for column in &columns {
            if pair(model, column, &support)? {
                return Err(Error::plain(
                    "Singer repair detector did not annihilate a correction column",
                ));
            }
        }
        Certificate::Blocked(support)
    } else {
        if column_sum(model, &columns, &correction, retained)? != rhs {
            return Err(Error::plain(
                "Singer repair correction did not reproduce the lower obstruction",
            ));
        }
        Certificate::Repaired(correction)
    };
    let cells = cells
        + match &certificate {
            Certificate::Blocked(support) | Certificate::Repaired(support) => support.len(),
        };
    Ok(Repair {
        tensors,
        grade,
        rows,
        rhs,
        parameters,
        columns,
        span,
        free,
        certificate,
        cells,
    })
}

fn column_sum(
    model: &mut Model,
    columns: &[Vec<usize>],
    support: &[usize],
    retained: usize,
) -> Result<Vec<usize>> {
    model.spend(1 + support.len())?;
    if support.last().is_some_and(|&index| index >= columns.len())
        || support.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err(Error::plain(
            "Singer repair support has invalid parameter coordinates",
        ));
    }
    let mut result = Vec::new();
    for &index in support {
        let column = &columns[index];
        check_storage(retained + 2 * (result.len() + column.len()))?;
        result = xor(model, &result, column)?;
    }
    Ok(result)
}

impl Repair {
    pub(crate) fn grade(&self) -> ExtDegree {
        self.grade
    }

    pub(crate) fn storage(&self) -> usize {
        self.cells
    }

    pub(crate) fn parameters(&self) -> &[Parameter] {
        &self.parameters
    }

    /// The particular solution and the leading indices of a kernel basis.
    pub(crate) fn affine(&self) -> Option<(&[usize], &[usize])> {
        match &self.certificate {
            Certificate::Repaired(particular) => Some((particular, &self.free)),
            Certificate::Blocked(_) => None,
        }
    }

    pub(crate) fn direction(&self, model: &mut Model, free: usize) -> Result<Vec<usize>> {
        model.spend(1 + self.free.len().max(1).ilog2() as usize)?;
        if self.free.binary_search(&free).is_err() {
            return Err(Error::plain(
                "Singer repair parameter is not a free affine coordinate",
            ));
        }
        check_storage(self.cells + self.columns[free].len() + 1)?;
        let (residual, direction) =
            self.span
                .reduce_with_witness(model, self.columns[free].clone(), vec![free])?;
        if !residual.is_empty()
            || direction.last() != Some(&free)
            || !column_sum(
                model,
                &self.columns,
                &direction,
                self.cells + direction.len(),
            )?
            .is_empty()
        {
            return Err(Error::plain(
                "Singer repair affine kernel direction failed verification",
            ));
        }
        Ok(direction)
    }

    pub(crate) fn expand(&self, model: &mut Model, coordinates: &[usize]) -> Result<Vec<usize>> {
        let Some((particular, free)) = self.affine() else {
            return Err(Error::plain(
                "Singer repair has incompatible lower obstruction equations",
            ));
        };
        model.spend(coordinates.len())?;
        if coordinates.last().is_some_and(|&index| index >= free.len())
            || coordinates.windows(2).any(|pair| pair[0] >= pair[1])
        {
            return Err(Error::plain("Singer repair has invalid affine coordinates"));
        }
        check_storage(self.storage() + particular.len())?;
        let mut correction = particular.to_vec();
        for &coordinate in coordinates {
            let direction = self.direction(model, free[coordinate])?;
            check_storage(self.storage() + 2 * (correction.len() + direction.len()))?;
            correction = xor(model, &correction, &direction)?;
        }
        Ok(correction)
    }

    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        let lower: Vec<_> = self
            .rows
            .iter()
            .map(|&(grade, _, width)| (grade, width))
            .collect();
        let (s, t) = self.grade();
        let head = format!(
            "quartic Ext({s},{t}), lower grades and ranks {lower:?}, parameters {}, rank {}",
            self.parameters().len(),
            self.span.rank(),
        );
        match &self.certificate {
            Certificate::Repaired(support) => {
                check_storage(self.cells + 7 * support.len())?;
                model.spend(7 * support.len())?;
                let correction: Vec<_> = support.iter().map(|&id| self.parameters[id]).collect();
                Ok(format!(
                    "{head}, repairable yes, correction {correction:?}, verified = yes"
                ))
            }
            Certificate::Blocked(support) => {
                check_storage(self.cells + 4 * support.len())?;
                model.spend(4 * support.len())?;
                let dual: Vec<_> = support
                    .iter()
                    .map(|&id| {
                        let (slot, &(grade, offset, _)) = self
                            .rows
                            .iter()
                            .enumerate()
                            .find(|(_, (_, offset, width))| {
                                (*offset..*offset + *width).contains(&id)
                            })
                            .expect("dual index is a lower row");
                        (slot, grade, id - offset)
                    })
                    .collect();
                Ok(format!(
                    "{head}, repairable no, detector {dual:?}, pairing = 1"
                ))
            }
        }
    }

    pub(crate) fn canonical(&self, model: &mut Model) -> Result<Vec<Word>> {
        let correction = self.expand(model, &[])?;
        self.evaluate(model, &correction)
    }

    pub(crate) fn class(&self, model: &mut Model) -> Result<Value> {
        let correction = self.expand(model, &[])?;
        let coordinates = self.project(model, &correction)?;
        model.allocate(coordinates.len())?;
        Ok(Value::Class(coordinates.into()))
    }

    pub(crate) fn project(&self, model: &mut Model, correction: &[usize]) -> Result<Vec<usize>> {
        self.project_with_retained(model, correction, 0)
    }

    pub(crate) fn project_with_retained(
        &self,
        model: &mut Model,
        correction: &[usize],
        external: usize,
    ) -> Result<Vec<usize>> {
        let words = self.evaluate_with_retained(model, correction, external)?;
        let support = group(model, self.grade())?.project(model, &words)?;
        check_storage(
            external + self.storage() + correction.len() + word_cells(&words) + support.len(),
        )?;
        Ok(support)
    }

    pub(crate) fn evaluate(&self, model: &mut Model, correction: &[usize]) -> Result<Vec<Word>> {
        self.evaluate_with_retained(model, correction, 0)
    }

    fn evaluate_with_retained(
        &self,
        model: &mut Model,
        correction: &[usize],
        external: usize,
    ) -> Result<Vec<Word>> {
        let retained = self
            .storage()
            .saturating_add(correction.len())
            .saturating_add(external);
        check_storage(retained)?;
        if column_sum(model, &self.columns, correction, retained)? != self.rhs {
            return Err(Error::plain(
                "Singer repair correction does not satisfy the five lower equations",
            ));
        }
        let mut chains = ChainCache::new(&self.tensors, &self.parameters, correction);
        let mut lower = Vec::new();
        let mut retained = retained;
        for (i, triple) in TRIPLES.into_iter().enumerate() {
            let obstruction = chains.associator(model, triple, retained)?;
            let grade = self.rows[i].0;
            check_grade(model, grade, &obstruction)?;
            let Some(boundary) = primitive(model, grade, &obstruction)? else {
                return Err(Error::plain("Singer repaired lower cocycle is not exact"));
            };
            check_storage(
                retained + chains.cells + word_cells(&obstruction) + word_cells(&boundary),
            )?;
            retained += word_cells(&boundary);
            lower.push(boundary);
        }

        let cx = chains.cobar(model, X, retained)?;
        let cw = chains.cobar(model, W, retained)?;
        let hxy = chains.homotopy(model, X, Y, retained)?;
        let hzw = chains.homotopy(model, Z, W, retained)?;
        let retained = retained + chains.cells;
        let mut result = Vec::new();
        for (left, right) in [(&cx[..], &lower[1][..]), (&hxy, &hzw), (&lower[0], &cw)] {
            let term = concatenate(model, left, right, retained + word_cells(&result))?;
            append(model, &mut result, term, retained)?;
        }
        for boundary in lower.into_iter().skip(2) {
            append(model, &mut result, boundary, retained)?;
        }
        check_grade(model, self.grade, &result)?;
        let differential = cobar::differential_support(model, &result)?;
        check_storage(retained + word_cells(&result) + word_cells(&differential))?;
        if !differential.is_empty() {
            return Err(Error::plain(
                "Singer repaired quartic obstruction is not closed",
            ));
        }
        Ok(result)
    }
}

struct ChainCache<'a> {
    tensors: &'a Tensors,
    parameters: &'a [Parameter],
    correction: &'a [usize],
    cobars: BTreeMap<Interval, Rc<[Word]>>,
    homotopies: BTreeMap<(Interval, Interval), Rc<[Word]>>,
    cells: usize,
}

impl<'a> ChainCache<'a> {
    fn new(tensors: &'a Tensors, parameters: &'a [Parameter], correction: &'a [usize]) -> Self {
        Self {
            tensors,
            parameters,
            correction,
            cobars: BTreeMap::new(),
            homotopies: BTreeMap::new(),
            cells: 0,
        }
    }

    fn cobar(
        &mut self,
        model: &mut Model,
        interval: Interval,
        retained: usize,
    ) -> Result<Rc<[Word]>> {
        model.spend(1)?;
        if let Some(words) = self.cobars.get(&interval) {
            return Ok(words.clone());
        }
        let words = self.tensors.cobar(model, interval)?;
        self.cells += 4 + word_cells(&words);
        check_storage(retained + self.cells)?;
        let words: Rc<[Word]> = words.into();
        self.cobars.insert(interval, words.clone());
        Ok(words)
    }

    fn homotopy(
        &mut self,
        model: &mut Model,
        left: Interval,
        right: Interval,
        retained: usize,
    ) -> Result<Rc<[Word]>> {
        model.spend(1)?;
        if let Some(words) = self.homotopies.get(&(left, right)) {
            return Ok(words.clone());
        }
        let x = self.cobar(model, left, retained)?;
        let y = self.cobar(model, right, retained)?;
        let xy = self.cobar(model, left.join(right), retained)?;
        let (a, left_support) = self.tensors.input(left);
        let (b, right_support) = self.tensors.input(right);
        let grade = a.product(b)?;
        let mut words = product_null_from_cobars(model, grade, &xy, &x, &y)?;
        let mut adjustment = BTreeSet::new();
        let cost = 3
            + left_support.len().max(1).ilog2() as usize
            + right_support.len().max(1).ilog2() as usize;
        for &index in self.correction {
            model.spend(cost)?;
            let ([(s, n, i), (u, m, j)], ext) = self.parameters[index];
            if (s, n, u, m) == (a.rank, a.degree, b.rank, b.degree)
                && left_support.binary_search(&i).is_ok()
                && right_support.binary_search(&j).is_ok()
            {
                model.spend(1 + adjustment.len().max(1).ilog2() as usize)?;
                if !adjustment.remove(&ext) {
                    check_storage(
                        retained + self.cells + word_cells(&words) + adjustment.len() + 1,
                    )?;
                    adjustment.insert(ext);
                }
            }
        }
        let (s, t) = grade.ext_bidegree()?;
        if !adjustment.is_empty() {
            let coordinate: Vec<_> = adjustment.into_iter().collect();
            let cycles = group(model, (s - 1, t))?.representative(model, &coordinate)?;
            append(
                model,
                &mut words,
                cycles,
                retained + self.cells + coordinate.len(),
            )?;
        }
        self.cells += 6 + word_cells(&words);
        check_storage(retained + self.cells)?;
        let words: Rc<[Word]> = words.into();
        self.homotopies.insert((left, right), words.clone());
        Ok(words)
    }

    fn associator(
        &mut self,
        model: &mut Model,
        triple: [Interval; 3],
        retained: usize,
    ) -> Result<Vec<Word>> {
        let mut result = Vec::new();
        for (left, right, action) in Tensors::terms(triple) {
            let live = retained + word_cells(&result);
            let h = self.homotopy(model, left, right, live)?;
            let term = match action {
                Action::Outer(factor, side) => {
                    let factor = self.cobar(model, factor, live)?;
                    let (left, right) = match side {
                        Side::Left => (&factor, &h),
                        Side::Right => (&h, &factor),
                    };
                    concatenate(model, left, right, live + self.cells)?
                }
                Action::Internal => {
                    check_storage(live + self.cells + h.len())?;
                    model.spend(h.len())?;
                    h.to_vec()
                }
            };
            append(model, &mut result, term, retained + self.cells)?;
        }
        Ok(result)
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
    fn unchanged_quartet_uses_the_identical_canonical_obstruction() {
        let mut model = Model::new();
        let h0 = generator(0);
        let inputs = [h0, generator(1), generator(3), h0];
        let repair = success(prepare(&mut model, inputs));
        let (particular, free) = repair.affine().expect("feasible repair");
        assert!(particular.is_empty());
        assert_eq!(
            success(repair.canonical(&mut model)),
            success(higher::obstruction(&mut model, &inputs))
        );
        assert!(
            matches!(success(repair.class(&mut model)), Value::Class(index) if index.as_ref() == [0])
        );
        for &coordinate in free {
            let shift = success(repair.direction(&mut model, coordinate));
            assert!(success(repair.evaluate(&mut model, &shift))
                .iter()
                .all(|word| word.len() == 2));
        }
    }

    #[test]
    fn blocked_quartet_has_a_verified_dual_witness() {
        let mut model = Model::new();
        let h0 = generator(0);
        let inputs = [h0, generator(1), h0, h0];
        let repair = success(prepare(&mut model, inputs));
        assert!(repair.affine().is_none());
        assert_eq!(repair.parameters().len(), 2);
        assert_eq!(repair.span.rank(), 1);
        let report = success(repair.report(&mut model));
        assert!(report.contains("detector [(0, (2, 4), 0)]"));
        assert!(report.contains("pairing = 1"));
        assert!(repair.canonical(&mut model).is_err());
    }

    #[test]
    fn nonzero_lower_classes_can_be_repaired_with_one_shared_binary_map() {
        let mut model = Model::new();
        let h0 = generator(0);
        let h2 = generator(3);
        let inputs = [h2, h0, h2, h0];
        let original = higher::obstruction(&mut model, &inputs).err().unwrap();
        assert!(original.message.contains("nonzero proper arity 3 class"));
        let repair = success(prepare(&mut model, inputs));
        let (particular, free) = repair.affine().expect("feasible repair");
        assert_eq!(repair.parameters().len(), 4);
        assert_eq!(free.len(), 1);
        let choices: Vec<_> = particular
            .iter()
            .map(|&id| repair.parameters()[id])
            .collect();
        assert_eq!(
            choices,
            [([(1, 3, 0), (2, 3, 0)], 0), ([(1, 3, 0), (3, 3, 0)], 0),]
        );
        assert!(repair.evaluate(&mut model, &[]).is_err());
        let words = success(repair.canonical(&mut model));
        assert_eq!(words.len(), 30);
        assert!(success(cobar::differential_support(&mut model, &words)).is_empty());
        assert!(success(repair.project(&mut model, particular)).is_empty());
        assert!(repair
            .project_with_retained(&mut model, particular, usize::MAX)
            .is_err());

        let alternate = success(repair.expand(&mut model, &[0]));
        assert_ne!(alternate, particular);
        success(repair.project(&mut model, &alternate));
        assert!(repair.expand(&mut model, &[0, 0]).is_err());
        assert!(repair.expand(&mut model, &[1]).is_err());
    }

    #[test]
    fn pair_supports_expand_as_tensors_and_share_parameter_keys() {
        let mut model = Model::new();
        let input_grade = Grade { rank: 1, degree: 0 };
        let mut slots = BTreeMap::new();
        let mut cells = 0;
        success(record(
            &mut model,
            &mut slots,
            ((input_grade, &[0, 1]), (input_grade, &[0, 2])),
            (0, Action::Outer(X, Side::Left)),
            0,
            &mut cells,
        ));
        success(record(
            &mut model,
            &mut slots,
            ((input_grade, &[1]), (input_grade, &[0, 2])),
            (2, Action::Outer(W, Side::Right)),
            0,
            &mut cells,
        ));
        assert_eq!(slots.len(), 4);
        for ([x, y], slot) in slots {
            assert_eq!(slot.grade, (1, 2));
            assert_eq!(slot.dimension, 1);
            assert!(matches!(y.2, 0 | 2));
            assert_eq!(slot.events.len(), 1 + x.2);
            assert_eq!(slot.events[0].0, 0);
            if x.2 == 1 {
                assert_eq!(slot.events[1].0, 2);
            }
        }
    }
}
