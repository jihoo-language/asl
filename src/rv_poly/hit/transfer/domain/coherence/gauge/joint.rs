use std::collections::BTreeMap;
use std::rc::Rc;

use super::super::symmetry;
use super::{
    check_storage, dimension, input, insert_column, pair as dot, secondary, solve, storage_error,
    triples, Actions, Certificate, Change, Grade, Pair, Parameter, Row, Slice, Triple,
    CHANGE_CELLS, ROW_CELLS,
};
use crate::error::{Error, Result};
use crate::linear::{xor, Basis};
use crate::model::{Model, Value};

const PAIR_CELLS: usize = 6;
type SymmetryRow = (Pair, usize);

pub(crate) struct JointGauge {
    pairs: usize,
    triples: usize,
    parameters: usize,
    blocks: [Block; 3],
    witness: Witness,
}

#[derive(Clone, Copy)]
struct Block {
    dimension: usize,
    rank: usize,
    removable: bool,
}

impl Block {
    fn report(self) -> String {
        let removable = if self.removable { "yes" } else { "no" };
        format!(
            "target {}, rank {}, removable {removable}",
            self.dimension, self.rank
        )
    }
}

enum Witness {
    Correction(Vec<Change>),
    Detector {
        symmetry: Vec<SymmetryRow>,
        associativity: Vec<Row>,
    },
}

impl JointGauge {
    pub(crate) fn summary(&self) -> String {
        let [symmetry, associativity, joint] = self.blocks.map(Block::report);
        format!(
            "pairs {}, triples {}, parameters {}, symmetry ({symmetry}), associativity ({associativity}), joint ({joint})",
            self.pairs, self.triples, self.parameters
        )
    }

    pub(crate) fn witness(&self) -> String {
        match &self.witness {
            Witness::Correction(changes) => format!("correction {changes:?}, verified = yes"),
            Witness::Detector {
                symmetry,
                associativity,
            } => {
                format!(
                    "detector symmetry {symmetry:?}, associativity {associativity:?}, pairing = 1"
                )
            }
        }
    }
}

pub(crate) fn compute(model: &mut Model, rank: usize, degree: usize) -> Result<JointGauge> {
    if rank < 2 {
        return Err(Error::plain(
            "Singer joint gauge requires total rank at least two",
        ));
    }
    let grade = Grade::new(rank, degree)?;
    let pairs = ordered_pairs(model, grade)?;
    let pair_cells = pairs.len() * PAIR_CELLS;
    let triples = triples(model, grade, pair_cells)?;
    if pairs.is_empty() && triples.is_empty() {
        return Ok(JointGauge {
            pairs: 0,
            triples: 0,
            parameters: 0,
            blocks: [Block {
                dimension: 0,
                rank: 0,
                removable: true,
            }; 3],
            witness: Witness::Correction(Vec::new()),
        });
    }

    let matrix = JointSlice::build(model, grade, pairs, triples)?;
    let mut actions = Actions::default();
    let [mut symmetry, mut associativity, mut joint] = <[Basis; 3]>::default();
    for (index, parameter) in matrix.associator.parameters().enumerate() {
        let retained = matrix.cells() + symmetry.cells() + associativity.cells() + joint.cells();
        let sym = matrix.symmetry_column(model, parameter)?;
        let assoc = actions.column(model, &matrix.associator, parameter, retained + sym.len())?;
        check_storage(retained + actions.cells + 2 * (sym.len() + assoc.len()))?;
        model.spend(sym.len() + assoc.len())?;
        let combined = matrix.joined(&sym, &assoc);
        let retained = matrix.cells() + actions.cells;
        insert_column(
            model,
            &mut symmetry,
            sym,
            None,
            retained + associativity.cells() + joint.cells() + assoc.len() + combined.len(),
        )?;
        insert_column(
            model,
            &mut associativity,
            assoc,
            None,
            retained + symmetry.cells() + joint.cells() + combined.len(),
        )?;
        insert_column(
            model,
            &mut joint,
            combined,
            Some(index),
            retained + symmetry.cells() + associativity.cells(),
        )?;
    }
    drop(actions);

    let retained = matrix.cells() + joint.cells();
    let symmetry = marginal(
        model,
        matrix.pair_dimension,
        symmetry,
        &matrix.symmetry,
        retained + associativity.cells(),
    )?;
    let associativity = marginal(
        model,
        matrix.associator.target_dimension,
        associativity,
        &matrix.associator.obstruction,
        retained,
    )?;
    let rank = joint.rank();
    check_storage(retained + matrix.symmetry.len() + matrix.associator.obstruction.len())?;
    model.spend(matrix.symmetry.len() + matrix.associator.obstruction.len())?;
    let obstruction = matrix.joined(&matrix.symmetry, &matrix.associator.obstruction);
    let (residual, certificate) = solve(
        model,
        joint,
        &obstruction,
        matrix.cells() + obstruction.len(),
    )?;
    let total = Block {
        dimension: matrix.target_dimension,
        rank,
        removable: residual.is_empty(),
    };
    drop(residual);
    drop(obstruction);

    // Start with fresh action caches. Verification uses the ordinary
    // obstruction classes and checks the two blocks in their own bases.
    let witness = match certificate {
        Certificate::Correction(support) => {
            Witness::Correction(matrix.verify_correction(model, &support)?)
        }
        Certificate::Detector(support) => matrix.verify_detector(model, &support)?,
    };
    Ok(JointGauge {
        pairs: matrix.pairs.len(),
        triples: matrix.associator.triples.len(),
        parameters: matrix.associator.parameters,
        blocks: [symmetry, associativity, total],
        witness,
    })
}

fn marginal(
    model: &mut Model,
    dimension: usize,
    span: Basis,
    class: &[usize],
    retained: usize,
) -> Result<Block> {
    check_storage(retained + span.cells() + class.len())?;
    let rank = span.rank();
    let removable = span.reduce(model, class.to_vec())?.is_empty();
    Ok(Block {
        dimension,
        rank,
        removable,
    })
}

fn ordered_pairs(model: &mut Model, grade: Grade) -> Result<Vec<Pair>> {
    let mut pairs = Vec::new();
    for a in 1..grade.rank {
        let b = grade.rank - a;
        for m in 0..=grade.degree {
            let dx = dimension(model, a, m)?;
            if dx == 0 {
                continue;
            }
            let n = grade.degree - m;
            let dy = dimension(model, b, n)?;
            if dy == 0 {
                continue;
            }
            let count = dx.saturating_mul(dy);
            check_storage(PAIR_CELLS.saturating_mul(pairs.len().saturating_add(count)))?;
            model.spend(PAIR_CELLS * count)?;
            for i in 0..dx {
                for j in 0..dy {
                    pairs.push([(a, m, i), (b, n, j)]);
                }
            }
        }
    }
    Ok(pairs)
}

struct JointSlice {
    pairs: Vec<Pair>,
    symmetry: Vec<usize>,
    associator: Slice,
    pair_dimension: usize,
    target_dimension: usize,
}

impl JointSlice {
    fn build(
        model: &mut Model,
        grade: Grade,
        pairs: Vec<Pair>,
        triples: Vec<Triple>,
    ) -> Result<Self> {
        let pair_cells = PAIR_CELLS * pairs.len();
        let mut associator = Slice::build(model, grade, triples, pair_cells)?;
        let width = associator.target.rank();
        let pair_dimension = pairs.len().checked_mul(width).ok_or_else(storage_error)?;
        let target_dimension = pair_dimension
            .checked_add(associator.target_dimension)
            .ok_or_else(storage_error)?;
        let mut symmetry = Vec::new();
        if width != 0 {
            for (index, pair) in pairs.iter().enumerate() {
                // The reverse pair also occurs in this ordered enumeration.
                // The common map deduplicates both kinds of uses of a slot.
                associator.ensure_slot(model, *pair, pair_cells + symmetry.len())?;
                let class = symmetry_class(model, pair)?;
                check_storage(pair_cells + associator.cells + symmetry.len() + class.len())?;
                symmetry.extend(class.iter().map(|&i| index * width + i));
            }
        }
        Ok(Self {
            pairs,
            symmetry,
            associator,
            pair_dimension,
            target_dimension,
        })
    }

    fn cells(&self) -> usize {
        PAIR_CELLS * self.pairs.len() + self.symmetry.len() + self.associator.cells
    }

    fn width(&self) -> usize {
        self.associator.target.rank()
    }

    fn pair_row(&self, model: &mut Model, pair: Pair, index: usize) -> Result<Option<usize>> {
        model.spend(1 + self.pairs.len().max(1).ilog2() as usize)?;
        Ok(self
            .pairs
            .binary_search(&pair)
            .ok()
            .map(|row| row * self.width() + index))
    }

    fn symmetry_column(&self, model: &mut Model, parameter: Parameter<'_>) -> Result<Vec<usize>> {
        let [a, b] = parameter.pair;
        if a == b || self.width() == 0 {
            return Ok(Vec::new());
        }
        let mut pairs = [[a, b], [b, a]];
        pairs.sort_unstable();
        let mut rows = Vec::new();
        for pair in pairs {
            rows.extend(self.pair_row(model, pair, parameter.index)?);
        }
        Ok(rows)
    }

    fn joined(&self, symmetry: &[usize], associativity: &[usize]) -> Vec<usize> {
        symmetry
            .iter()
            .copied()
            .chain(associativity.iter().map(|&i| self.pair_dimension + i))
            .collect()
    }

    fn verify_correction(&self, model: &mut Model, support: &[usize]) -> Result<Vec<Change>> {
        let mut changes = Vec::new();
        let mut values: BTreeMap<Pair, Vec<usize>> = BTreeMap::new();
        let mut delta = Vec::new();
        let mut actions = Actions::default();
        let mut parameters = self.associator.parameters();
        let mut next = 0;
        let mut retained = self.cells() + support.len();
        for &index in support {
            model.spend(index - next + 1)?;
            let parameter = parameters
                .nth(index - next)
                .expect("correction uses a joint gauge column");
            next = index + 1;
            let column =
                actions.column(model, &self.associator, parameter, retained + delta.len())?;
            let [a, b] = parameter.pair;
            retained += CHANGE_CELLS + 1 + if values.contains_key(&[a, b]) { 0 } else { 9 };
            check_storage(retained + actions.cells + 2 * (delta.len() + column.len()))?;
            delta = xor(model, &delta, &column)?;
            values.entry([a, b]).or_default().push(parameter.index);
            changes.push((a, b, parameter.index));
        }
        drop(actions);
        if self.width() == 0 {
            return Ok(changes);
        }
        for &[a, b] in &self.pairs {
            let normal = symmetry_class(model, &[a, b])?;
            let ab = values.get(&[a, b]).map_or(&[][..], Vec::as_slice);
            let ba = values.get(&[b, a]).map_or(&[][..], Vec::as_slice);
            check_storage(retained + delta.len() + normal.len() + ab.len() + ba.len())?;
            if xor(model, ab, ba)? != normal.as_ref() {
                return Err(Error::plain(
                    "Singer joint gauge correction failed a symmetry constraint",
                ));
            }
        }
        drop(values);

        let width = self.width();
        let mut remaining = delta.as_slice();
        for (index, triple) in self.associator.triples.iter().enumerate() {
            let normal = associativity_class(model, triple)?;
            let base = index * width;
            let count = remaining.partition_point(|&i| i < base + width);
            model.spend(count + normal.len())?;
            if !remaining[..count]
                .iter()
                .copied()
                .eq(normal.iter().map(|i| base + i))
            {
                return Err(Error::plain(
                    "Singer joint gauge correction failed an associativity constraint",
                ));
            }
            remaining = &remaining[count..];
        }
        if !remaining.is_empty() {
            return Err(Error::plain(
                "Singer joint gauge correction leaves the associativity block",
            ));
        }
        Ok(changes)
    }

    fn verify_detector(&self, model: &mut Model, support: &[usize]) -> Result<Witness> {
        let width = self.width();
        let split = support.partition_point(|&i| i < self.pair_dimension);
        let (pairs, triples) = support.split_at(split);
        check_storage(self.cells() + support.len() + triples.len())?;
        model.spend(triples.len())?;
        let triples: Vec<_> = triples.iter().map(|&i| i - self.pair_dimension).collect();
        let pairing = normal_pairing(model, width, pairs, &self.pairs, symmetry_class)?
            ^ normal_pairing(
                model,
                width,
                &triples,
                &self.associator.triples,
                associativity_class,
            )?;
        if !pairing {
            return Err(Error::plain(
                "Singer joint gauge detector does not pair to one with the obstruction",
            ));
        }

        let retained = self.cells() + support.len() + triples.len();
        let mut actions = Actions::default();
        for parameter in self.associator.parameters() {
            let [a, b] = parameter.pair;
            let mut symmetric = false;
            for pair in [[a, b], [b, a]] {
                if let Some(row) = self.pair_row(model, pair, parameter.index)? {
                    model.spend(1 + pairs.len().max(1).ilog2() as usize)?;
                    symmetric ^= pairs.binary_search(&row).is_ok();
                }
            }
            let column = actions.column(model, &self.associator, parameter, retained)?;
            if symmetric ^ dot(model, &column, &triples)? {
                return Err(Error::plain(
                    "Singer joint gauge detector does not annihilate a common column",
                ));
            }
        }
        drop(actions);
        let pair_cells = (PAIR_CELLS + 1) * pairs.len();
        check_storage(retained + pair_cells + ROW_CELLS * triples.len())?;
        model.spend(pair_cells)?;
        let symmetry = pairs
            .iter()
            .map(|&i| (self.pairs[i / width], i % width))
            .collect();
        let associativity = self
            .associator
            .decode(model, &triples, retained + pair_cells)?;
        Ok(Witness::Detector {
            symmetry,
            associativity,
        })
    }
}

fn normal_pairing<T>(
    model: &mut Model,
    width: usize,
    support: &[usize],
    rows: &[T],
    normal: impl Fn(&mut Model, &T) -> Result<Rc<[usize]>>,
) -> Result<bool> {
    let mut value = false;
    for group in support.chunk_by(|&a, &b| a / width == b / width) {
        let class = normal(model, &rows[group[0] / width])?;
        model.spend(group.len() * (1 + class.len().max(1).ilog2() as usize))?;
        for &i in group {
            value ^= class.binary_search(&(i % width)).is_ok();
        }
    }
    Ok(value)
}

fn symmetry_class(model: &mut Model, [a, b]: &Pair) -> Result<Rc<[usize]>> {
    let Value::Class(support) = symmetry::class(model, input(a), input(b))? else {
        unreachable!("Singer symmetry defines an Ext class")
    };
    Ok(support)
}

fn associativity_class(model: &mut Model, triple: &Triple) -> Result<Rc<[usize]>> {
    let Value::Class(support) = secondary(model, triple.each_ref().map(input))? else {
        unreachable!("Singer associativity defines an Ext class")
    };
    Ok(support)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn blocks(gauge: &JointGauge) -> [(usize, usize, bool); 3] {
        gauge
            .blocks
            .map(|block| (block.dimension, block.rank, block.removable))
    }

    #[test]
    fn separate_solutions_can_require_incompatible_binary_shifts() {
        let mut model = Model::new();
        let gauge = success(compute(&mut model, 3, 6));
        assert_eq!((gauge.pairs, gauge.triples, gauge.parameters), (4, 3, 5));
        assert_eq!(blocks(&gauge), [(4, 2, true), (3, 3, true), (7, 3, false)]);
        let Witness::Detector {
            symmetry,
            associativity,
        } = gauge.witness
        else {
            panic!("expected a mixed detector");
        };
        assert_eq!(symmetry, [([(2, 3, 0), (1, 3, 0)], 0)]);
        assert_eq!(associativity, [([(1, 3, 0), (1, 0, 0), (1, 3, 0)], 0)]);

        model.reset_work();
        let grade = success(Grade::new(3, 6));
        let pairs = success(ordered_pairs(&mut model, grade));
        let triples = success(triples(&mut model, grade, pairs.len() * PAIR_CELLS));
        let matrix = success(JointSlice::build(&mut model, grade, pairs, triples));
        // Parameter 0 corrects only symmetry. The stage-18 associator
        // correction uses the first three parameters, including parameter 0.
        for (support, constraint) in [(&[0][..], "associativity"), (&[0, 1, 2], "symmetry")] {
            let error = matrix.verify_correction(&mut model, support).unwrap_err();
            assert!(error.message.contains(constraint));
        }
    }

    #[test]
    fn jointly_removable_slice_preserves_ordered_rows_and_deduplicates_parameters() {
        let mut model = Model::new();
        let gauge = success(compute(&mut model, 4, 2));
        assert_eq!((gauge.pairs, gauge.triples, gauge.parameters), (2, 6, 8));
        assert_eq!(blocks(&gauge), [(2, 1, true), (6, 5, true), (8, 5, true)]);
        assert!(matches!(gauge.witness, Witness::Correction(_)));
    }

    #[test]
    fn symmetry_rows_can_increase_the_rank_of_the_combined_map() {
        let mut model = Model::new();
        let gauge = success(compute(&mut model, 4, 8));
        assert_eq!((gauge.pairs, gauge.triples, gauge.parameters), (8, 21, 21));
        assert_eq!(
            blocks(&gauge),
            [(8, 4, true), (21, 14, false), (29, 15, false)]
        );
    }

    #[test]
    fn diagonal_contribution_cancels_and_empty_and_invalid_slices_are_checked() {
        let mut model = Model::new();
        let gauge = success(compute(&mut model, 2, 0));
        assert_eq!((gauge.pairs, gauge.triples, gauge.parameters), (1, 0, 1));
        assert_eq!(blocks(&gauge), [(1, 0, false), (0, 0, true), (1, 0, false)]);
        let Witness::Detector {
            symmetry,
            associativity,
        } = gauge.witness
        else {
            panic!("expected an intrinsic diagonal detector");
        };
        let unit = (1, 0, 0);
        assert_eq!(symmetry, [([unit, unit], 0)]);
        assert!(associativity.is_empty());

        let gauge = success(compute(&mut model, 2, 5));
        assert_eq!((gauge.pairs, gauge.triples, gauge.parameters), (0, 0, 0));
        assert_eq!(blocks(&gauge), [(0, 0, true); 3]);
        assert!(matches!(gauge.witness, Witness::Correction(support) if support.is_empty()));
        assert!(compute(&mut model, 1, 0).is_err());
        assert!(compute(&mut model, 2, usize::MAX).is_err());
    }
}
