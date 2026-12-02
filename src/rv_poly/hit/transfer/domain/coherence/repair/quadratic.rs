pub(crate) mod unrank;

use super::super::gauge::group;
use super::super::higher::locus::{self, Locus};
use super::super::Input;
use super::{prepare, Repair};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::linear::{xor, Basis};
use crate::model::Model;
use crate::rv_qp_quad::Wide;
use crate::wide_integer::Natural;

const MAX_PARAMETERS: usize = 512;
const MAX_CHARACTERS: usize = 1 << 16;
const MAX_REPORT_ENTRIES: usize = 128;
const MAX_REPORT_SUPPORT: usize = 4_096;
const SMALL_LIMBS: usize = 6;
const LARGE_LIMBS: usize = (MAX_PARAMETERS + 17).div_ceil(32);

type Support = Vec<usize>;

struct Polar<T> {
    left: usize,
    right: usize,
    coefficient: T,
}

pub(crate) struct Calculator {
    repair: Repair,
    target_rank: usize,
    solution: Option<Solution>,
}

struct Solution {
    trilinear: Locus,
    map: Quadratic,
}

pub(crate) fn compute(model: &mut Model, inputs: [Input<'_>; 4]) -> Result<Calculator> {
    let repair = prepare(model, inputs)?;
    let target_rank = group(model, repair.grade())?.rank();
    let solution = if let Some((_, directions)) = repair.affine() {
        let trilinear = locus::variation(model, &inputs, Vec::new())?;
        let retained = repair.storage() + trilinear.storage();
        let map = Quadratic::interpolate(
            model,
            directions.len(),
            trilinear.image_basis(),
            retained,
            |model, directions, live| {
                let raw = repair.expand(model, directions)?;
                check_storage(live, raw.capacity())?;
                repair.project_with_retained(model, &raw, live - repair.storage())
            },
        )?;
        Some(Solution { trilinear, map })
    } else {
        None
    };
    Ok(Calculator {
        repair,
        target_rank,
        solution,
    })
}

impl Calculator {
    pub(crate) fn count(&self, model: &mut Model, candidate: &[usize]) -> Result<i128> {
        self.count_prefix(model, candidate, &[])
    }

    pub(crate) fn count_prefix(
        &self,
        model: &mut Model,
        candidate: &[usize],
        prefix: &[bool],
    ) -> Result<i128> {
        model.spend(candidate.len())?;
        if candidate.windows(2).any(|pair| pair[0] >= pair[1])
            || candidate.last().is_some_and(|&i| i >= self.target_rank)
        {
            return Err(Error::plain(
                "Singer quartic candidate has invalid Ext coordinates",
            ));
        }
        let Some(solution) = &self.solution else {
            return Ok(0);
        };
        let retained = self.storage();
        check_storage(retained, 2 * candidate.len())?;
        let candidate = solution
            .trilinear
            .image_basis()
            .reduce(model, candidate.to_vec())?;
        solution
            .map
            .count_prefix(model, &candidate, prefix, retained)
    }

    pub(crate) fn summary(&self, model: &mut Model) -> Result<String> {
        let (s, t) = self.repair.grade();
        let Some(solution) = &self.solution else {
            return Ok(format!(
                "target Ext({s},{t}) rank {}, admissible binary choices 0",
                self.target_rank
            ));
        };
        let map = &solution.map;
        let retained = self.storage();
        let (form, _) = map.conditioned(model, &[], retained)?;
        let counts = form.invert(model, None, retained)?;
        drop(form);
        let attainable = counts.iter().filter(|&&count| count != 0).count();
        model.spend(counts.len())?;
        let mut cosets = Vec::with_capacity(attainable.min(MAX_REPORT_ENTRIES));
        let mut report_cells = 4 * cosets.capacity();
        for (mask, count) in counts
            .iter()
            .copied()
            .enumerate()
            .filter(|&(_, count)| count != 0)
            .take(MAX_REPORT_ENTRIES)
        {
            let support =
                map.representative(model, mask, retained + report_cells + 2 * counts.len())?;
            if report_cells + support.len() > MAX_REPORT_SUPPORT {
                break;
            }
            report_cells += support.len();
            check_storage(retained + 2 * counts.len(), report_cells)?;
            cosets.push((support, count));
        }
        let basis: Vec<_> = map
            .pivots
            .iter()
            .map(|&pivot| map.span.vector(pivot).expect("quartic affine pivot"))
            .collect();
        let polarized: Vec<_> = map
            .polar
            .iter()
            .take(MAX_REPORT_ENTRIES)
            .map(|term| (term.left, term.right, &term.coefficient))
            .collect();
        let listing = if cosets.len() == attainable {
            String::new()
        } else {
            format!(", showing {} cosets", cosets.len())
        };
        Ok(format!(
            "target Ext({s},{t}) rank {}, admissible binary dimension {}, trilinear rank {}, offset {:?}, affine span rank {} basis {:?}, raw nonzero polar terms {}, nonzero polarized coefficients {} {:?}, attainable cosets {attainable} {:?}{listing}",
            self.target_rank,
            map.linear.len(),
            solution.trilinear.image_basis().rank(),
            map.base,
            basis.len(),
            basis,
            map.raw_polar_count,
            map.polar.len(),
            polarized,
            cosets,
        ))
    }

    fn storage(&self) -> usize {
        self.repair.storage()
            + self.solution.as_ref().map_or(0, |solution| {
                solution.trilinear.storage() + solution.map.storage()
            })
    }
}

struct Quadratic {
    base: Support,
    linear: Vec<Support>,
    polar: Vec<Polar<Support>>,
    raw_polar_count: usize,
    span: Basis,
    pivots: Vec<usize>,
    cells: usize,
}

impl Quadratic {
    fn interpolate(
        model: &mut Model,
        variables: usize,
        quotient: &Basis,
        retained: usize,
        mut evaluate: impl FnMut(&mut Model, &[usize], usize) -> Result<Support>,
    ) -> Result<Self> {
        if variables > MAX_PARAMETERS {
            return Err(Error::plain(format!("Singer quartic quadratic recovery exceeds the limit of {MAX_PARAMETERS} binary directions")));
        }
        check_storage(retained, 3 * variables)?;
        let base = evaluate(model, &[], retained)?;
        let mut map = Self {
            cells: 3 * variables + base.capacity(),
            base,
            linear: Vec::with_capacity(variables),
            polar: Vec::new(),
            raw_polar_count: 0,
            span: Basis::default(),
            pivots: Vec::new(),
        };
        check_storage(retained, map.cells)?;
        for i in 0..variables {
            let value = evaluate(model, &[i], retained + map.cells)?;
            let column = add(model, &map.base, &value, retained + map.cells)?;
            map.cells += column.capacity();
            map.linear.push(column);
        }
        for left in 0..variables {
            for right in left + 1..variables {
                model.spend(1)?;
                let live = retained + map.cells;
                let value = evaluate(model, &[left, right], live)?;
                let shift = add(
                    model,
                    &map.linear[left],
                    &map.linear[right],
                    live + value.len(),
                )?;
                let shift = add(model, &map.base, &shift, live + value.len())?;
                let coefficient = add(model, &value, &shift, live)?;
                if !coefficient.is_empty() {
                    if map.polar.len() == map.polar.capacity() {
                        let capacity = 2 * map.polar.capacity().max(2);
                        check_storage(live, 5 * capacity + coefficient.capacity())?;
                        map.polar.reserve_exact(capacity - map.polar.len());
                        map.cells += 5 * (capacity - map.polar.len());
                    }
                    check_storage(retained + map.cells, coefficient.capacity())?;
                    map.cells += coefficient.capacity();
                    map.polar.push(Polar {
                        left,
                        right,
                        coefficient,
                    });
                }
            }
        }
        map.raw_polar_count = map.polar.len();

        // The fixed Adams preimage is linear in the affine cubic input.
        // In the quartic expression only the product of two binary
        // homotopies can have quadratic dependence. Check evaluations
        // with at least three chosen directions independently of recovery.
        if variables <= 4 {
            for mask in 0..(1usize << variables) {
                if mask.count_ones() >= 3 {
                    let choice: Vec<_> = bits(mask).collect();
                    map.verify(model, &choice, retained, &mut evaluate)?;
                }
            }
        } else {
            let all: Vec<_> = (0..variables).collect();
            map.verify(model, &all, retained, &mut evaluate)?;
            let alternate: Vec<_> = (0..variables).step_by(2).collect();
            map.verify(model, &alternate, retained, &mut evaluate)?;
            map.verify(
                model,
                &[0, variables / 2, variables - 1],
                retained,
                &mut evaluate,
            )?;
        }

        map.base = quotient.reduce(model, map.base)?;
        for column in &mut map.linear {
            *column = quotient.reduce(model, std::mem::take(column))?;
        }
        for term in &mut map.polar {
            term.coefficient = quotient.reduce(model, std::mem::take(&mut term.coefficient))?;
        }
        map.polar.retain(|term| !term.coefficient.is_empty());
        map.cells = 3 * variables
            + map.base.capacity()
            + map.linear.iter().map(Vec::capacity).sum::<usize>()
            + 5 * map.polar.capacity()
            + map
                .polar
                .iter()
                .map(|term| term.coefficient.capacity())
                .sum::<usize>();
        check_storage(retained, map.cells)?;
        for column in map
            .linear
            .iter()
            .chain(map.polar.iter().map(|term| &term.coefficient))
        {
            check_storage(
                retained + map.cells + map.span.cells() + map.pivots.len(),
                column.len(),
            )?;
            let row = map.span.reduce(model, column.clone())?;
            if let Some(&pivot) = row.last() {
                let live = retained + map.cells + map.span.cells() + map.pivots.len();
                check_storage(live, row.len() + 3)?;
                let index = map.pivots.len();
                let independent = map.span.insert_with_witness(model, row, vec![index])?;
                if independent.is_some() {
                    return Err(invalid_form());
                }
                map.pivots.push(pivot);
            }
        }
        Ok(map)
    }

    fn verify(
        &self,
        model: &mut Model,
        choice: &[usize],
        retained: usize,
        evaluate: &mut impl FnMut(&mut Model, &[usize], usize) -> Result<Support>,
    ) -> Result<()> {
        let actual = evaluate(model, choice, retained + self.cells + choice.len())?;
        let live = retained + self.cells + actual.len() + choice.len() + self.linear.len();
        check_storage(live, self.base.len())?;
        let mut selected = vec![false; self.linear.len()];
        let mut expected = self.base.clone();
        for &i in choice {
            selected[i] = true;
            expected = add(model, &expected, &self.linear[i], live)?;
        }
        model.spend(self.polar.len() + self.linear.len() + choice.len() + actual.len())?;
        for term in &self.polar {
            if selected[term.left] && selected[term.right] {
                expected = add(model, &expected, &term.coefficient, live)?;
            }
        }
        if expected != actual {
            return Err(Error::plain(
                "Singer quartic obstruction failed independent quadratic evaluation",
            ));
        }
        Ok(())
    }

    fn storage(&self) -> usize {
        self.cells + self.span.cells() + self.pivots.capacity()
    }

    fn coordinates(&self, model: &mut Model, support: Support) -> Result<Option<Support>> {
        let (residue, coordinates) = self.span.reduce_with_witness(model, support, Vec::new())?;
        Ok(residue.is_empty().then_some(coordinates))
    }

    fn count_prefix(
        &self,
        model: &mut Model,
        candidate: &[usize],
        prefix: &[bool],
        retained: usize,
    ) -> Result<i128> {
        if prefix.len() > self.linear.len() {
            return Err(Error::plain(
                "Singer quartic conditioning exceeds its binary dimension",
            ));
        }
        let difference = add(model, &self.base, candidate, retained)?;
        let Some(coordinates) = self.coordinates(model, difference)? else {
            return Ok(0);
        };
        let (form, offset) = self.conditioned(model, prefix, retained + coordinates.len())?;
        let mask = to_mask(&coordinates) ^ offset;
        Ok(form.invert(model, Some(mask), retained)?[0])
    }

    fn conditioned(
        &self,
        model: &mut Model,
        prefix: &[bool],
        retained: usize,
    ) -> Result<(Form, usize)> {
        let rank = self.pivots.len();
        checked_characters(rank)?;
        let fixed = prefix.len();
        check_storage(retained, self.linear.len() + 3 * self.polar.len())?;
        let mut offset = 0;
        let mut linear = Vec::with_capacity(self.linear.len() - fixed);
        for (index, column) in self.linear.iter().enumerate() {
            let mask = self.coefficient_mask(model, column)?;
            if let Some(&selected) = prefix.get(index) {
                if selected {
                    offset ^= mask;
                }
            } else {
                linear.push(mask);
            }
        }
        let mut polar = Vec::new();
        for term in &self.polar {
            let mask = self.coefficient_mask(model, &term.coefficient)?;
            match (prefix.get(term.left), prefix.get(term.right)) {
                (Some(&true), Some(&true)) => offset ^= mask,
                (Some(&true), None) => linear[term.right - fixed] ^= mask,
                (None, None) => polar.push(Polar {
                    left: term.left - fixed,
                    right: term.right - fixed,
                    coefficient: mask,
                }),
                _ => (),
            }
        }
        Ok((
            Form {
                rank,
                linear,
                polar,
            },
            offset,
        ))
    }

    fn coefficient_mask(&self, model: &mut Model, column: &[usize]) -> Result<usize> {
        let coordinates = self
            .coordinates(model, column.to_vec())?
            .ok_or_else(invalid_form)?;
        model.spend(coordinates.len())?;
        Ok(to_mask(&coordinates))
    }

    fn representative(&self, model: &mut Model, mask: usize, retained: usize) -> Result<Support> {
        check_storage(retained, self.base.len())?;
        let mut value = self.base.clone();
        for index in bits(mask) {
            let row = self
                .span
                .vector(self.pivots[index])
                .expect("quartic affine pivot");
            value = add(model, &value, row, retained)?;
        }
        Ok(value)
    }
}

fn to_mask(coordinates: &[usize]) -> usize {
    coordinates
        .iter()
        .fold(0, |mask, &index| mask | (1 << index))
}

fn bits(mut mask: usize) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let index = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(index)
    })
}

fn checked_characters(rank: usize) -> Result<usize> {
    if rank > MAX_CHARACTERS.ilog2() as usize {
        return Err(Error::plain(
            "Singer quartic character sum exceeds the output rank limit",
        ));
    }
    Ok(1 << rank)
}

// The affine offset is handled by the caller. Coefficients are masks in
// the basis of the span of the first and second differences.
struct Form {
    rank: usize,
    linear: Vec<usize>,
    polar: Vec<Polar<usize>>,
}

impl Form {
    fn invert(&self, model: &mut Model, only: Option<usize>, retained: usize) -> Result<Vec<i128>> {
        let size = self.linear.len() + self.rank + 1;
        if size <= 32 * SMALL_LIMBS {
            self.invert_wide::<SMALL_LIMBS>(model, only, retained)
        } else {
            self.invert_wide::<LARGE_LIMBS>(model, only, retained)
        }
    }

    fn invert_wide<const N: usize>(
        &self,
        model: &mut Model,
        only: Option<usize>,
        retained: usize,
    ) -> Result<Vec<i128>> {
        let characters = checked_characters(self.rank)?;
        let variables = self.linear.len();
        let limbs = variables.div_ceil(64);
        let live = retained + self.linear.capacity() + 3 * self.polar.capacity();
        let scalar_storage = limbs * (variables + 4);
        let count = if only.is_some() { 1 } else { characters };
        check_storage(live, scalar_storage + (N + 4) * count)?;
        let mut scalar = Scalar::new(variables);
        if let Some(mask) = only {
            if mask >= characters {
                return Err(invalid_form());
            }
            let mut sum = Wide::from_i128(0);
            for character in 0..characters {
                model.spend(N)?;
                let mut value = scalar.walsh::<N>(model, self, character)?;
                value.negative ^= odd(character & mask);
                sum = sum.add(value)?;
            }
            return Ok(vec![normalize(model, sum, characters)?]);
        }

        let mut coefficients = Vec::with_capacity(characters);
        for character in 0..characters {
            coefficients.push(scalar.walsh::<N>(model, self, character)?);
        }
        let mut width = 1;
        while width < characters {
            model.spend(2 * N * characters)?;
            for block in coefficients.chunks_exact_mut(2 * width) {
                let (left, right) = block.split_at_mut(width);
                for (a, b) in left.iter_mut().zip(right) {
                    let sum = a.add(*b)?;
                    *b = a.add(b.negate())?;
                    *a = sum;
                }
            }
            width *= 2;
        }
        coefficients
            .into_iter()
            .map(|value| normalize(model, value, characters))
            .collect()
    }
}

struct Scalar {
    matrix: Vec<u64>,
    linear: Vec<u64>,
    live: Vec<u64>,
    first: Vec<u64>,
    second: Vec<u64>,
}

impl Scalar {
    fn new(variables: usize) -> Self {
        let limbs = variables.div_ceil(64);
        Self {
            matrix: vec![0; variables * limbs],
            linear: vec![0; limbs],
            live: vec![0; limbs],
            first: vec![0; limbs],
            second: vec![0; limbs],
        }
    }

    fn walsh<const N: usize>(
        &mut self,
        model: &mut Model,
        form: &Form,
        character: usize,
    ) -> Result<Wide<N>> {
        if character == 0 {
            return power(model, form.linear.len(), false);
        }
        let variables = form.linear.len();
        let limbs = self.linear.len();
        model.spend(self.matrix.len() + 2 * limbs + variables + form.polar.len())?;
        self.matrix.fill(0);
        self.linear.fill(0);
        self.live.fill(u64::MAX);
        if variables % 64 != 0 {
            self.live[limbs - 1] = (1 << (variables % 64)) - 1;
        }
        for (index, &coefficient) in form.linear.iter().enumerate() {
            if odd(coefficient & character) {
                toggle(&mut self.linear, index);
            }
        }
        for term in &form.polar {
            if odd(term.coefficient & character) {
                toggle(&mut self.matrix[term.left * limbs..][..limbs], term.right);
                toggle(&mut self.matrix[term.right * limbs..][..limbs], term.left);
            }
        }

        let mut pairs = 0;
        let mut negative = false;
        for index in 0..variables {
            if !get(&self.live, index) {
                continue;
            }
            toggle(&mut self.live, index);
            model.spend(1 + limbs)?;
            let row = &self.matrix[index * limbs..][..limbs];
            let mate = row
                .iter()
                .zip(&self.live)
                .enumerate()
                .find_map(|(limb, (&row, &live))| {
                    let active = row & live;
                    (active != 0).then_some(64 * limb + active.trailing_zeros() as usize)
                });
            let first = get(&self.linear, index);
            let Some(mate) = mate else {
                if first {
                    return Ok(Wide::from_i128(0));
                }
                continue;
            };
            let second = get(&self.linear, mate);
            pairs += 1;
            negative ^= first & second;
            toggle(&mut self.live, mate);
            self.eliminate(model, index, mate, first, second)?;
        }
        power(model, variables - pairs, negative)
    }

    fn eliminate(&mut self, model: &mut Model, i: usize, j: usize, a: bool, b: bool) -> Result<()> {
        let limbs = self.linear.len();
        model.spend(2 * limbs)?;
        // Summing over x and y replaces xy + x(a+A) + y(b+B)
        // by (a+A)(b+B) in the sign and contributes a factor of two.
        for k in 0..limbs {
            let first = self.matrix[i * limbs + k] & self.live[k];
            let second = self.matrix[j * limbs + k] & self.live[k];
            self.first[k] = first;
            self.second[k] = second;
            self.linear[k] ^=
                (first & second) ^ if a { second } else { 0 } ^ if b { first } else { 0 };
        }
        for limb in 0..limbs {
            let mut affected = self.first[limb] | self.second[limb];
            while affected != 0 {
                let index = 64 * limb + affected.trailing_zeros() as usize;
                affected &= affected - 1;
                model.spend(1 + limbs)?;
                let first = get(&self.first, index);
                let second = get(&self.second, index);
                let row = &mut self.matrix[index * limbs..][..limbs];
                for (k, entry) in row.iter_mut().enumerate() {
                    *entry ^= if first { self.second[k] } else { 0 }
                        ^ if second { self.first[k] } else { 0 };
                }
            }
        }
        Ok(())
    }
}

fn odd(mask: usize) -> bool {
    mask.count_ones() & 1 == 1
}

fn get(bits: &[u64], index: usize) -> bool {
    bits[index / 64] >> (index % 64) & 1 != 0
}

fn toggle(bits: &mut [u64], index: usize) {
    bits[index / 64] ^= 1 << (index % 64);
}

fn power<const N: usize>(model: &mut Model, exponent: usize, negative: bool) -> Result<Wide<N>> {
    let mut magnitude = Natural::from_small(1u128 << (exponent % 127));
    for _ in 0..exponent / 127 {
        model.spend(4 * N)?;
        magnitude = magnitude
            .multiply_u128(1u128 << 127)
            .ok_or_else(count_range)?;
    }
    Ok(Wide {
        magnitude,
        negative,
    })
}

fn normalize<const N: usize>(model: &mut Model, sum: Wide<N>, divisor: usize) -> Result<i128> {
    let (magnitude, residue) = sum.magnitude.divide(model, divisor as u128)?;
    if residue != 0 || (sum.negative && !magnitude.is_zero()) {
        return Err(invalid_form());
    }
    magnitude.signed(false).ok_or_else(count_range)
}

fn add(model: &mut Model, a: &[usize], b: &[usize], retained: usize) -> Result<Support> {
    check_storage(retained, 2 * (a.len() + b.len()))?;
    let mut result = xor(model, a, b)?;
    result.shrink_to_fit();
    Ok(result)
}

fn check_storage(retained: usize, additional: usize) -> Result<()> {
    if retained.saturating_add(additional) > MAX_PIVOT_CELLS {
        return Err(Error::plain(
            "Singer quartic distribution exceeds the workspace storage limit",
        ));
    }
    Ok(())
}

fn count_range() -> Error {
    Error::plain("Singer quartic exact count exceeds the signed i128 coefficient range")
}

fn invalid_form() -> Error {
    Error::plain("invalid Singer quartic quadratic form or character sum")
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::rv_poly::hit::transfer::domain::Grade;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn reference(form: &Form) -> Vec<i128> {
        let mut histogram = vec![0; 1 << form.rank];
        for mask in 0..1usize << form.linear.len() {
            let mut result = 0;
            for (index, &coefficient) in form.linear.iter().enumerate() {
                if mask & (1 << index) != 0 {
                    result ^= coefficient;
                }
            }
            for term in &form.polar {
                if mask & (1 << term.left) != 0 && mask & (1 << term.right) != 0 {
                    result ^= term.coefficient;
                }
            }
            histogram[result] += 1;
        }
        histogram
    }

    #[test]
    fn every_small_vector_valued_quadratic_matches_exhaustive_counts() {
        let mut model = Model::new();
        for mut coefficients in 0usize..4usize.pow(6) {
            model.reset_work();
            let mut next = || {
                let coefficient = coefficients % 4;
                coefficients /= 4;
                coefficient
            };
            let form = Form {
                rank: 2,
                linear: (0..3).map(|_| next()).collect(),
                polar: [(0, 1), (0, 2), (1, 2)]
                    .into_iter()
                    .map(|(left, right)| Polar {
                        left,
                        right,
                        coefficient: next(),
                    })
                    .collect(),
            };
            let expected = reference(&form);
            assert_eq!(success(form.invert(&mut model, None, 0)), expected);
            for (index, count) in expected.into_iter().enumerate() {
                assert_eq!(success(form.invert(&mut model, Some(index), 0)), [count]);
            }
        }
    }

    #[test]
    fn nonaffine_range_and_prefix_conditioning_use_actual_coordinates() {
        let mut model = Model::new();
        let mut evaluations = 0;
        let map = success(Quadratic::interpolate(
            &mut model,
            3,
            &Basis::default(),
            0,
            |_, chosen, _| {
                evaluations += 1;
                let x = chosen.contains(&0);
                let y = chosen.contains(&1);
                let mut value = Vec::new();
                if x ^ y {
                    value.push(0);
                }
                if x & y {
                    value.push(1);
                }
                value.push(3);
                Ok(value)
            },
        ));
        assert_eq!(evaluations, 8);
        assert_eq!(map.pivots.len(), 2);
        assert_eq!(map.polar.len(), 1);
        let mut count = |value: &[usize], prefix: &[bool]| {
            success(map.count_prefix(&mut model, value, prefix, map.storage()))
        };
        assert_eq!(count(&[3], &[]), 2);
        assert_eq!(count(&[0, 3], &[]), 4);
        assert_eq!(count(&[1, 3], &[]), 2);
        assert_eq!(count(&[0, 1, 3], &[]), 0); // in the affine span
        assert_eq!(count(&[], &[]), 0); // outside that span
        assert_eq!(count(&[0, 3], &[true]), 2);
        assert_eq!(count(&[0, 3], &[true, true]), 0);
        assert_eq!(count(&[0, 3], &[true, false]), 2);
        assert_eq!(count(&[0, 3], &[true, false, false]), 1);

        let invalid =
            Quadratic::interpolate(&mut model, 3, &Basis::default(), 0, |_, chosen, _| {
                Ok(if chosen.len() == 3 {
                    vec![0]
                } else {
                    Vec::new()
                })
            });
        let Err(error) = invalid else {
            panic!("cubic map was accepted")
        };
        assert!(error.message.contains("independent quadratic evaluation"));
    }

    #[test]
    fn normalized_counts_keep_cancellation_and_check_the_final_range() {
        let mut model = Model::new();
        let mut linear = vec![0; 127];
        linear[0] = 1;
        let uniform = Form {
            rank: 1,
            linear,
            polar: Vec::new(),
        };
        assert_eq!(success(uniform.invert(&mut model, None, 0)), [1 << 126; 2]);
        let mut linear = vec![0; 200];
        linear[0] = 1;
        linear[1] = 1;
        let nonaffine = Form {
            rank: 2,
            linear,
            polar: vec![Polar {
                left: 0,
                right: 1,
                coefficient: 2,
            }],
        };
        assert_eq!(success(nonaffine.invert(&mut model, Some(3), 0)), [0]);
        for index in [None, Some(0), Some(1), Some(2)] {
            let error = nonaffine.invert(&mut model, index, 0).unwrap_err();
            assert!(error.message.contains("signed i128 coefficient range"));
        }
    }

    #[test]
    fn scalar_elimination_crosses_machine_word_boundaries() {
        let mut model = Model::new();
        let active = [1, 2, 62, 63, 64, 65, 99];
        let small = Form {
            rank: 2,
            linear: vec![1, 0, 1, 2, 1, 0, 2],
            polar: [
                (0, 3, 1),
                (3, 4, 2),
                (4, 5, 1),
                (3, 5, 3),
                (4, 6, 2),
                (1, 5, 3),
            ]
            .into_iter()
            .map(|(left, right, coefficient)| Polar {
                left,
                right,
                coefficient,
            })
            .collect(),
        };
        let mut linear = vec![0; 100];
        for (&index, &coefficient) in active.iter().zip(&small.linear) {
            linear[index] = coefficient;
        }
        let large = Form {
            rank: small.rank,
            linear,
            polar: small
                .polar
                .iter()
                .map(|term| Polar {
                    left: active[term.left],
                    right: active[term.right],
                    coefficient: term.coefficient,
                })
                .collect(),
        };
        let expected: Vec<_> = reference(&small)
            .into_iter()
            .map(|count| count << 93)
            .collect();
        assert_eq!(success(large.invert(&mut model, None, 0)), expected);
    }

    fn real_quartet(degrees: [usize; 4], expected: (usize, usize)) -> (usize, usize) {
        let mut model = Model::new();
        let inputs = degrees.map(|degree| (Grade { rank: 1, degree }, &[0usize][..]));
        let calculator = success(compute(&mut model, inputs));
        let solution = calculator.solution.as_ref().expect("quartet admits repair");
        let variables = solution.map.linear.len();
        let last_rank = solution.trilinear.image_basis().rank();
        assert_eq!((variables, last_rank), expected);
        let mut direct = BTreeMap::new();
        for mask in 0..1usize << variables {
            model.reset_work();
            let affine: Vec<_> = bits(mask).collect();
            let raw = success(calculator.repair.expand(&mut model, &affine));
            let class = success(calculator.repair.project(&mut model, &raw));
            let reduced = success(solution.trilinear.image_basis().reduce(&mut model, class));
            *direct.entry(reduced).or_insert(0) += 1;
        }
        for mask in 0..1usize << calculator.target_rank {
            let candidate: Vec<_> = bits(mask).collect();
            let reduced = success(
                solution
                    .trilinear
                    .image_basis()
                    .reduce(&mut model, candidate.clone()),
            );
            let count = success(calculator.count(&mut model, &candidate));
            assert_eq!(count, *direct.get(&reduced).unwrap_or(&0));
        }
        let summary = success(calculator.summary(&mut model));
        assert!(summary.contains(&format!(
            "admissible binary dimension {variables}, trilinear rank {last_rank}"
        )));
        (solution.map.raw_polar_count, solution.map.polar.len())
    }

    #[test]
    fn real_singer_quartets_match_explicit_repair_evaluations() {
        real_quartet([0, 1, 3, 0], (0, 1));
        real_quartet([3, 0, 3, 0], (1, 1));
        let polar = real_quartet([0, 0, 3, 3], (3, 1));
        assert!(polar.0 > 0);
        assert_eq!(polar.1, 0);
    }

    #[test]
    fn the_incompatible_lower_system_has_no_count() {
        let mut model = Model::new();
        let inputs = [0, 1, 0, 0].map(|degree| (Grade { rank: 1, degree }, &[0usize][..]));
        let calculator = success(compute(&mut model, inputs));
        assert!(calculator.solution.is_none());
        assert_eq!(success(calculator.count(&mut model, &[])), 0);
        assert!(success(calculator.summary(&mut model)).contains("admissible binary choices 0"));
    }
}
