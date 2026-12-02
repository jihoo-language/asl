use std::num::NonZeroUsize;

use super::{involution::EquivariantChains, join, pages, Plumbing};
use crate::complex::{xor_sorted, MAX_PIVOT_CELLS};
use crate::error::{Error, Result};
use crate::model::Model;

#[derive(Debug, Eq, PartialEq)]
pub(crate) struct Witness {
    pub(crate) lifts: Vec<Vec<usize>>,
    pub(crate) target: Vec<usize>,
    pub(crate) detector: Vec<(usize, usize)>,
}

impl Witness {
    pub(crate) fn report(&self) -> String {
        format!(
            "lifts = {:?}, target = {:?}, detector = {:?}, pairing = 1",
            self.lifts, self.target, self.detector
        )
    }
}

pub(crate) fn transgression(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    copies: usize,
    layers: usize,
    height: i128,
    grade: pages::PageGrade,
    index: usize,
) -> Result<Witness> {
    pages::validate_grade(layers, grade)?;
    let target_layer = grade
        .layer
        .checked_add(grade.page)
        .filter(|&target| target < layers)
        .ok_or_else(|| Error::plain("plumbing witness differential leaves the u truncation"))?;
    let chains = join::sublevel_chains(model, plumbing, k, copies, height)?;
    if chains.degrees.is_empty() {
        return Err(Error::plain(
            "plumbing witness requires a nonempty sublevel",
        ));
    }
    reduce_transgression(model, &chains, grade, target_layer, index)
}

fn reduce_transgression(
    model: &mut Model,
    chains: &EquivariantChains,
    grade: pages::PageGrade,
    target_layer: usize,
    index: usize,
) -> Result<Witness> {
    let missing = || {
        Error::plain(format!(
            "plumbing witness has no independent outgoing differential at index {index}"
        ))
    };
    model.spend(chains.degrees.len())?;
    if !grade
        .degree
        .checked_add(grade.page - 1)
        .is_some_and(|degree| chains.degrees.contains(&degree))
    {
        return Err(missing());
    }
    let window = Window::new(chains, grade, target_layer)?;
    let mut reduction = Reduction::new(&window)?;
    let mut remaining = index;
    let mut lower_pivots = 0;
    model.spend(window.slots)?;
    for source in 0..window.slots {
        if source == window.source_start {
            lower_pivots = reduction.pivots.len();
        }
        if !window.source_degree(source) {
            continue;
        }
        let capacity = window.boundary_capacity(source);
        reduction.check_storage(capacity)?;
        model.spend(capacity)?;
        let mut boundary = Vec::with_capacity(capacity);
        boundary.extend(window.boundary(source));
        let (boundary, history) = reduction.clear(model, boundary, reduction.pivots.len(), true)?;
        let Some(&pivot) = boundary.last() else {
            continue;
        };
        if source >= window.source_start && pivot < window.size() {
            if remaining == 0 {
                drop(boundary);
                return reduction.witness(model, &window, lower_pivots, source, history);
            }
            remaining -= 1;
        }
        reduction.insert(pivot, source, boundary, history)?;
    }
    Err(missing())
}

// The packed indices increase in filtration order, and increase in cell
// order within each layer. Columns outside this total degree cannot affect
// its pivots. Rows and columns deeper than the target layer are projected
// away: eliminating a pivot there leaves all retained coefficients fixed.
struct Window<'a> {
    chains: &'a EquivariantChains,
    grade: pages::PageGrade,
    target_layer: usize,
    slots: usize,
    source_start: usize,
}

impl<'a> Window<'a> {
    fn new(
        chains: &'a EquivariantChains,
        grade: pages::PageGrade,
        target_layer: usize,
    ) -> Result<Self> {
        let size = chains.degrees.len();
        let slots = (grade.page + 1)
            .checked_mul(size)
            .ok_or_else(storage_error)?;
        Ok(Self {
            chains,
            grade,
            target_layer,
            slots,
            source_start: slots - size,
        })
    }

    fn size(&self) -> usize {
        self.chains.degrees.len()
    }

    fn decode(&self, id: usize) -> (usize, usize) {
        (self.target_layer - id / self.size(), id % self.size())
    }

    fn source_degree(&self, id: usize) -> bool {
        let (layer, cell) = self.decode(id);
        self.grade.degree.checked_add(layer - self.grade.layer) == Some(self.chains.degrees[cell])
    }

    fn boundary_capacity(&self, id: usize) -> usize {
        self.chains.boundary[id % self.size()].len() + 2
    }

    fn boundary(&self, id: usize) -> impl Iterator<Item = usize> + '_ {
        let (layer, cell) = self.decode(id);
        let base = id - cell;
        let reflected = self.chains.reflection[cell];
        let twist = if layer < self.target_layer && cell != reflected {
            let next = base - self.size();
            Some([next + cell.min(reflected), next + cell.max(reflected)])
        } else {
            None
        };
        twist.into_iter().flatten().chain(
            self.chains.boundary[cell]
                .iter()
                .map(move |face| base + face),
        )
    }
}

struct Pivot {
    source: usize,
    boundary: Vec<usize>,
    history: Vec<usize>,
}

struct Reduction {
    pivot_at: Vec<Option<NonZeroUsize>>,
    pivots: Vec<Pivot>,
    support_words: usize,
    reserved_words: usize,
}

impl Reduction {
    fn new(window: &Window<'_>) -> Result<Self> {
        // Reserve space for the row index, replay flags, detector, chain
        // support and the transient arrays used to check the identities.
        let reserved_words = window
            .slots
            .checked_mul(5)
            .and_then(|words| words.checked_add(4 * window.grade.page))
            .ok_or_else(storage_error)?;
        if reserved_words > MAX_PIVOT_CELLS {
            return Err(storage_error());
        }
        Ok(Self {
            pivot_at: vec![None; window.slots],
            pivots: Vec::new(),
            support_words: 0,
            reserved_words,
        })
    }

    fn check_storage(&self, extra: usize) -> Result<()> {
        let words = self.reserved_words
            + self.support_words
            + self.pivots.capacity() * pivot_words()
            + extra;
        if words > MAX_PIVOT_CELLS {
            return Err(storage_error());
        }
        Ok(())
    }

    fn owner(&self, row: usize, limit: usize) -> Option<usize> {
        self.pivot_at[row]
            .map(|index| index.get() - 1)
            .filter(|&index| index < limit)
    }

    fn clear(
        &self,
        model: &mut Model,
        mut column: Vec<usize>,
        limit: usize,
        keep_history: bool,
    ) -> Result<(Vec<usize>, Vec<usize>)> {
        let mut history = Vec::new();
        while let Some(index) = column.last().and_then(|&row| self.owner(row, limit)) {
            if keep_history {
                if history.len() == history.capacity() {
                    let capacity = 2 * history.capacity().max(2);
                    self.check_storage(column.capacity() + history.capacity() + capacity)?;
                    history.reserve_exact(capacity - history.len());
                }
                history.push(index);
            }
            let pivot = &self.pivots[index].boundary;
            let terms = column.len() + pivot.len();
            self.check_storage(column.capacity() + history.capacity() + terms)?;
            model.spend(1 + terms)?;
            column = xor_sorted(&column, pivot);
        }
        Ok((column, history))
    }

    fn insert(
        &mut self,
        row: usize,
        source: usize,
        boundary: Vec<usize>,
        history: Vec<usize>,
    ) -> Result<()> {
        let extra = boundary.capacity() + history.capacity();
        if self.pivots.len() == self.pivots.capacity() {
            let capacity = 2 * self.pivots.capacity().max(2);
            self.check_storage(extra + pivot_words() * capacity)?;
            self.pivots.reserve_exact(capacity - self.pivots.len());
        } else {
            self.check_storage(extra)?;
        }
        self.pivot_at[row] = NonZeroUsize::new(self.pivots.len() + 1);
        self.support_words += extra;
        self.pivots.push(Pivot {
            source,
            boundary,
            history,
        });
        Ok(())
    }

    fn witness(
        &self,
        model: &mut Model,
        window: &Window<'_>,
        lower_pivots: usize,
        source: usize,
        history: Vec<usize>,
    ) -> Result<Witness> {
        let lifts = self.replay(model, window, source, &history)?;
        drop(history);
        let target = verify_lifts(model, window.chains, window.grade, &lifts)?;
        let (reduced, _) = self.clear(model, target.clone(), lower_pivots, false)?;
        let &free = reduced.last().ok_or_else(invalid_witness)?;
        let detector = self.detector(model, window, lower_pivots, free, &target)?;
        Ok(Witness {
            lifts,
            target,
            detector,
        })
    }

    fn replay(
        &self,
        model: &mut Model,
        window: &Window<'_>,
        source: usize,
        history: &[usize],
    ) -> Result<Vec<Vec<usize>>> {
        let page = window.grade.page;
        let mut used = vec![false; self.pivots.len()];
        let mut lengths = vec![0; page];
        lengths[0] = 1;
        model.spend(history.len() + 2 * used.len() + page)?;
        for &entry in history {
            used[entry] ^= true;
        }
        // Replay only the requested column. Every recorded dependency is an
        // earlier pivot, so descending death order collects each once mod 2.
        for (index, pivot) in self.pivots.iter().enumerate().rev() {
            if used[index] {
                let (layer, _) = window.decode(pivot.source);
                if layer < window.target_layer {
                    lengths[layer - window.grade.layer] += 1;
                }
                model.spend(pivot.history.len())?;
                for &entry in &pivot.history {
                    used[entry] ^= true;
                }
            }
        }
        let mut lifts: Vec<_> = lengths.into_iter().map(Vec::with_capacity).collect();
        for (pivot, used) in self.pivots.iter().zip(used) {
            let (layer, cell) = window.decode(pivot.source);
            if used && layer < window.target_layer {
                lifts[layer - window.grade.layer].push(cell);
            }
        }
        lifts[0].push(window.decode(source).1);
        Ok(lifts)
    }

    fn detector(
        &self,
        model: &mut Model,
        window: &Window<'_>,
        lower_pivots: usize,
        free: usize,
        target: &[usize],
    ) -> Result<Vec<(usize, usize)>> {
        let mut lambda = vec![false; window.source_start];
        lambda[free] = true;
        model.spend(3 * lambda.len() + target.len())?;
        // The largest row of a pivot is determined by its smaller rows if
        // lambda is to kill that column. All other free coordinates are zero.
        for row in 0..lambda.len() {
            if let Some(index) = self.owner(row, lower_pivots) {
                let boundary = &self.pivots[index].boundary;
                let prefix = &boundary[..boundary.len() - 1];
                model.spend(prefix.len())?;
                lambda[row] = parity(prefix.iter().map(|&entry| lambda[entry]));
            }
        }
        // Check against the original boundary of every source generator in
        // F_{p-1} that can meet the detector's support. Deeper layers project
        // to zero, and generators of other total degrees pair to zero.
        for source in 0..window.source_start {
            if window.source_degree(source) {
                model.spend(window.boundary_capacity(source))?;
                if parity(window.boundary(source).map(|row| lambda[row])) {
                    return Err(invalid_witness());
                }
            }
        }
        if !parity(target.iter().map(|&cell| lambda[cell])) {
            return Err(invalid_witness());
        }
        let count = lambda.iter().filter(|&&value| value).count();
        let mut detector = Vec::with_capacity(count);
        for base in (0..window.source_start).step_by(window.size()).rev() {
            for (cell, &value) in lambda[base..base + window.size()].iter().enumerate() {
                if value {
                    let (layer, cell) = window.decode(base + cell);
                    if window.chains.degrees[cell].checked_add(1)
                        != window.grade.degree.checked_add(layer - window.grade.layer)
                    {
                        return Err(invalid_witness());
                    }
                    detector.push((layer, cell));
                }
            }
        }
        Ok(detector)
    }
}

fn verify_lifts(
    model: &mut Model,
    chains: &EquivariantChains,
    grade: pages::PageGrade,
    lifts: &[Vec<usize>],
) -> Result<Vec<usize>> {
    let mut parity = vec![false; chains.degrees.len()];
    let mut previous: &[usize] = &[];
    for (offset, lift) in lifts.iter().enumerate() {
        let degree = grade.degree + offset;
        model.spend(parity.len() + lift.len() + 2 * previous.len())?;
        for &cell in lift {
            if chains.degrees[cell] != degree {
                return Err(invalid_witness());
            }
            let faces = &chains.boundary[cell];
            model.spend(faces.len())?;
            for &face in faces {
                parity[face] ^= true;
            }
        }
        add_twist(chains, &mut parity, previous);
        if parity.iter().any(|&entry| entry) {
            return Err(invalid_witness());
        }
        previous = lift;
    }
    model.spend(2 * (parity.len() + previous.len()))?;
    add_twist(chains, &mut parity, previous);
    let mut target = Vec::with_capacity(parity.iter().filter(|&&entry| entry).count());
    target.extend(
        parity
            .into_iter()
            .enumerate()
            .filter_map(|(cell, present)| present.then_some(cell)),
    );
    Ok(target)
}

fn add_twist(chains: &EquivariantChains, parity: &mut [bool], support: &[usize]) {
    for &cell in support {
        parity[cell] ^= true;
        parity[chains.reflection[cell]] ^= true;
    }
}

fn parity(values: impl Iterator<Item = bool>) -> bool {
    values.fold(false, |sum, value| sum ^ value)
}

fn pivot_words() -> usize {
    std::mem::size_of::<Pivot>().div_ceil(std::mem::size_of::<usize>())
}

fn storage_error() -> Error {
    Error::plain("plumbing witness reduction exceeds the storage limit")
}

fn invalid_witness() -> Error {
    Error::plain("plumbing transgression identities failed verification")
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use super::*;
    use pages::PageGrade;

    const STAR_K: [i128; 5] = [0, 0, 0, 0, 1];

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn star(model: &mut Model) -> Plumbing {
        success(Plumbing::new(
            model,
            &[-2, -2, -2, -2, -3],
            &[[0, 1], [0, 2], [0, 3], [0, 4]],
        ))
    }

    #[test]
    fn first_transgression_of_two_minima_has_single_vertex_lift() {
        let mut model = Model::new();
        let plumbing = star(&mut model);
        let grade = PageGrade {
            page: 1,
            layer: 0,
            degree: 0,
        };
        let result = success(transgression(
            &mut model, &plumbing, &STAR_K, 1, 3, 0, grade, 0,
        ));
        assert_eq!(
            result,
            Witness {
                lifts: vec![vec![0]],
                target: vec![0, 1],
                detector: vec![(1, 1)],
            }
        );
        assert_eq!(
            result.report(),
            "lifts = [[0]], target = [0, 1], detector = [(1, 1)], pairing = 1"
        );
    }

    #[test]
    fn independent_transgressions_follow_the_original_death_order() {
        let chains = EquivariantChains {
            degrees: vec![0; 4],
            boundary: vec![vec![]; 4],
            reflection: vec![3, 2, 1, 0],
        };
        let mut model = Model::new();
        let grade = PageGrade {
            page: 1,
            layer: 0,
            degree: 0,
        };
        for index in 0..2 {
            let result = success(reduce_transgression(&mut model, &chains, grade, 1, index));
            assert_eq!(result.lifts, [vec![index]]);
            assert_eq!(result.target, [index, 3 - index]);
        }
        assert!(reduce_transgression(&mut model, &chains, grade, 1, 2).is_err());
    }

    #[test]
    fn fourth_transgression_gives_verified_lifts_and_dual_on_a_shifted_layer() {
        let mut model = Model::new();
        let plumbing = star(&mut model);
        let grade = PageGrade {
            page: 4,
            layer: 1,
            degree: 0,
        };
        let layers = 7;
        let result = success(transgression(
            &mut model, &plumbing, &STAR_K, 4, layers, 0, grade, 0,
        ));
        let chains = success(join::sublevel_chains(&mut model, &plumbing, &STAR_K, 4, 0));
        assert_eq!(result.lifts.len(), 4);
        assert_eq!(result.target.len(), 16);
        assert!(result.lifts.iter().all(|lift| !lift.is_empty()));

        let boundary = |support: &[usize]| {
            let mut output = BTreeSet::new();
            for &cell in support {
                for &face in &chains.boundary[cell] {
                    toggle(&mut output, face);
                }
            }
            output
        };
        let twist = |support: &[usize]| {
            let mut output = BTreeSet::new();
            for &cell in support {
                toggle(&mut output, cell);
                toggle(&mut output, chains.reflection[cell]);
            }
            output
        };
        assert!(boundary(&result.lifts[0]).is_empty());
        for pair in result.lifts.windows(2) {
            let expected = twist(&pair[0]);
            assert!(!expected.is_empty());
            assert_eq!(boundary(&pair[1]), expected);
        }
        assert_eq!(
            twist(&result.lifts[3]),
            result.target.iter().copied().collect()
        );
        assert!(boundary(&result.target).is_empty());

        let lambda: BTreeSet<_> = result.detector.into_iter().collect();
        let top = grade.layer + grade.page;
        for &(layer, cell) in &lambda {
            assert!((grade.layer + 1..=top).contains(&layer));
            assert_eq!(chains.degrees[cell] + 1, grade.degree + layer - grade.layer);
        }
        for layer in grade.layer + 1..layers {
            for cell in 0..chains.degrees.len() {
                if chains.degrees[cell] != grade.degree + layer - grade.layer {
                    continue;
                }
                let mut terms: Vec<_> = chains.boundary[cell]
                    .iter()
                    .map(|&face| (layer, face))
                    .collect();
                if layer + 1 < layers {
                    terms.extend([(layer + 1, cell), (layer + 1, chains.reflection[cell])]);
                }
                assert_eq!(
                    terms.iter().filter(|term| lambda.contains(term)).count() % 2,
                    0
                );
            }
        }
        assert_eq!(
            result
                .target
                .iter()
                .filter(|&&cell| lambda.contains(&(top, cell)))
                .count()
                % 2,
            1
        );
    }

    fn toggle(set: &mut BTreeSet<usize>, index: usize) {
        if !set.insert(index) {
            set.remove(&index);
        }
    }

    #[test]
    fn requests_for_absent_witnesses_and_invalid_inputs_fail() {
        let mut model = Model::new();
        let plumbing = star(&mut model);
        let grade = PageGrade {
            page: 1,
            layer: 0,
            degree: 0,
        };
        let mut check = |k: &[i128], copies, layers, height, grade, index, expected: &str| {
            model.reset_work();
            let error = transgression(
                &mut model, &plumbing, k, copies, layers, height, grade, index,
            )
            .unwrap_err();
            assert!(error.message.contains(expected), "{error}");
        };
        check(&STAR_K, 1, 2, 0, grade, 1, "differential at index 1");
        check(&STAR_K, 1, 1, 0, grade, 0, "leaves the u truncation");
        check(&STAR_K, 1, 2, -1, grade, 0, "nonempty sublevel");
        check(
            &STAR_K,
            4,
            6,
            0,
            PageGrade { page: 5, ..grade },
            0,
            "differential at index 0",
        );
        check(
            &STAR_K,
            1,
            2,
            0,
            PageGrade {
                degree: usize::MAX,
                ..grade
            },
            0,
            "differential at index 0",
        );
        check(
            &STAR_K,
            1,
            2,
            0,
            PageGrade { page: 0, ..grade },
            0,
            "at least one",
        );
        check(&STAR_K, 0, 2, 0, grade, 0, "at least one copy");
        check(&STAR_K, usize::MAX, 2, 0, grade, 0, "join exceeds");
        check(&[0, 0, 0, 0], 1, 2, 0, grade, 0, "length 4, expected 5");
        check(&[0, 0, 0, 0, 0], 1, 2, 0, grade, 0, "not characteristic");

        let odd = success(Plumbing::new(&mut model, &[-3], &[]));
        let error = transgression(&mut model, &odd, &[1], 1, 2, 0, grade, 0).unwrap_err();
        assert!(error.message.contains("self-conjugate"), "{error}");
    }
}
