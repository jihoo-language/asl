//! Finite fibers of elementary abelian matrices with a prescribed character pullback.

use std::rc::Rc;

use super::{check_mask, pullback::Map, Grade as CochainGrade};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::q_koszul::Indices;

pub(crate) type Rows = Rc<[usize]>;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) source: Indices,
    pub(crate) target: Indices,
    pub(crate) alpha: usize,
    pub(crate) beta: usize,
}

impl Grade {
    pub(crate) fn new(source: Indices, target: Indices, alpha: usize, beta: usize) -> Result<Self> {
        check_mask(source.len(), alpha)?;
        check_mask(target.len(), beta)?;
        Ok(Self {
            source,
            target,
            alpha,
            beta,
        })
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.beta == 0 && self.alpha != 0
    }

    pub(crate) fn free_bits(&self) -> usize {
        let free_rows = self.target.len() - usize::from(self.beta != 0);
        self.source.len() * free_rows
    }

    pub(crate) fn cardinality_bound(&self) -> usize {
        if self.is_empty() {
            0
        } else {
            1usize
                .checked_shl(self.free_bits() as u32)
                .unwrap_or(usize::MAX)
        }
    }

    pub(crate) fn report(&self) -> String {
        if self.is_empty() {
            return "empty, cardinality 0".into();
        }
        let bits = self.free_bits();
        let cardinality = match 1u128.checked_shl(bits as u32) {
            Some(count) => count.to_string(),
            None => format!("2^{bits}"),
        };
        format!("free bits {bits}, cardinality {cardinality}")
    }

    fn pivot(&self) -> Option<usize> {
        // Every other constrained row is earlier than this pivot, so the
        // free-row lexicographic order is also the full-row order.
        (self.beta != 0).then(|| self.beta.ilog2() as usize)
    }

    pub(crate) fn at(&self, model: &mut Model, mut ordinal: u128) -> Result<Rows> {
        if self.is_empty() {
            return Err(Error::plain("elementary abelian map fiber is empty"));
        }
        if let Some(count) = 1u128.checked_shl(self.free_bits() as u32) {
            if ordinal >= count {
                return Err(Error::plain(format!(
                    "elementary abelian map ordinal {ordinal} is outside 0..{count}"
                )));
            }
        }
        let width = self.source.len();
        let mask = (1u128 << width) - 1;
        let pivot = self.pivot();
        let mut rows = vec![0; self.target.len()];
        model.spend(1 + rows.len() + self.beta.count_ones() as usize)?;
        for (index, row) in rows.iter_mut().enumerate().rev() {
            if Some(index) != pivot {
                *row = (ordinal & mask) as usize;
                ordinal >>= width;
            }
        }
        if let Some(index) = pivot {
            rows[index] = self.alpha ^ pull_mask(self.beta, &rows);
        }
        Ok(rows.into())
    }

    pub(crate) fn ordinal(&self, model: &mut Model, rows: &[usize]) -> Result<u128> {
        self.check_rows(model, rows)?;
        let radix = 1u128 << self.source.len();
        let pivot = self.pivot();
        rows.iter()
            .enumerate()
            .filter(|&(index, _)| Some(index) != pivot)
            .try_fold(0u128, |ordinal, (_, &row)| {
                ordinal
                    .checked_mul(radix)
                    .and_then(|ordinal| ordinal.checked_add(row as u128))
                    .ok_or_else(|| {
                        Error::plain("elementary abelian map ordinal exceeds the u128 range")
                    })
            })
    }

    pub(crate) fn elements(&self, model: &mut Model, limit: usize) -> Result<Vec<Rows>> {
        if self.is_empty() {
            return Ok(Vec::new());
        }
        let limit_error =
            || Error::plain("elementary abelian map type exceeds the enumeration limit");
        let count = 1usize
            .checked_shl(self.free_bits() as u32)
            .filter(|&count| count <= limit)
            .ok_or_else(limit_error)?;
        let cells = count
            .checked_mul(1 + self.target.len())
            .ok_or_else(limit_error)?;
        model.allocate(cells)?;
        (0..count)
            .map(|index| self.at(model, index as u128))
            .collect()
    }

    pub(crate) fn composition(&self, next: &Self) -> Result<Self> {
        if self.target != next.source || self.beta != next.alpha {
            return Err(Error::plain(
                "elementary abelian map composition requires matching middle labels and character",
            ));
        }
        Self::new(
            self.source.clone(),
            next.target.clone(),
            self.alpha,
            next.beta,
        )
    }

    pub(crate) fn inverse(&self) -> Result<Self> {
        if self.source.len() != self.target.len() {
            return Err(Error::plain(
                "elementary abelian map inverse requires equal source and target ranks",
            ));
        }
        Self::new(
            self.target.clone(),
            self.source.clone(),
            self.beta,
            self.alpha,
        )
    }

    pub(crate) fn pullback_grade(&self, input: &CochainGrade) -> Result<CochainGrade> {
        if self.target != input.indices || self.beta != input.twist {
            return Err(Error::plain(
                "elementary abelian pullback requires matching target labels and character",
            ));
        }
        CochainGrade::new(self.source.clone(), input.degree, self.alpha)
    }

    pub(crate) fn pullback(&self, model: &mut Model, rows: &[usize]) -> Result<Map> {
        self.check_rows(model, rows)?;
        Map::new(self.source.clone(), self.target.len(), rows.to_vec())
    }

    fn check_rows(&self, model: &mut Model, rows: &[usize]) -> Result<()> {
        check_dimensions(model, self.source.len(), self.target.len(), rows)?;
        model.spend(self.beta.count_ones() as usize)?;
        if pull_mask(self.beta, rows) != self.alpha {
            return Err(Error::plain(
                "elementary abelian map has the wrong pullback character",
            ));
        }
        Ok(())
    }
}

pub(crate) fn literal(
    model: &mut Model,
    source: Indices,
    target: Indices,
    beta: usize,
    rows: Vec<usize>,
) -> Result<(Grade, Rows)> {
    check_mask(target.len(), beta)?;
    check_dimensions(model, source.len(), target.len(), &rows)?;
    model.spend(beta.count_ones() as usize)?;
    let alpha = pull_mask(beta, &rows);
    Ok((Grade::new(source, target, alpha, beta)?, rows.into()))
}

pub(crate) fn identity(
    model: &mut Model,
    indices: Indices,
    character: usize,
) -> Result<(Grade, Rows)> {
    let grade = Grade::new(indices.clone(), indices, character, character)?;
    model.spend(1 + grade.source.len())?;
    let rows = identity_rows(grade.source.len()).into();
    Ok((grade, rows))
}

pub(crate) fn compose(
    model: &mut Model,
    (left_grade, left): (&Grade, &[usize]),
    (right_grade, right): (&Grade, &[usize]),
) -> Result<Rows> {
    let grade = left_grade.composition(right_grade)?;
    left_grade.check_rows(model, left)?;
    right_grade.check_rows(model, right)?;
    let rows: Rows = right
        .iter()
        .map(|&row| {
            model.spend(1 + row.count_ones() as usize)?;
            Ok(pull_mask(row, left))
        })
        .collect::<Result<_>>()?;
    grade.check_rows(model, &rows)?;
    Ok(rows)
}

pub(crate) fn heap(model: &mut Model, grade: &Grade, operands: [&[usize]; 3]) -> Result<Rows> {
    let [a, b, c] = operands;
    for rows in operands {
        grade.check_rows(model, rows)?;
    }
    model.spend(a.len())?;
    Ok(a.iter()
        .zip(b)
        .zip(c)
        .map(|((&x, &y), &z)| x ^ y ^ z)
        .collect())
}

pub(crate) fn inverse(model: &mut Model, grade: &Grade, rows: &[usize]) -> Result<Rows> {
    let result_grade = grade.inverse()?;
    grade.check_rows(model, rows)?;
    let width = rows.len();
    let mut left = rows.to_vec();
    let mut right = identity_rows(width);
    for index in 0..width {
        model.spend(1 + 2 * width)?;
        let bit = 1 << index;
        let pivot = (index..width)
            .find(|&row| left[row] & bit != 0)
            .ok_or_else(|| {
                Error::plain("elementary abelian map inverse requires an invertible linear map")
            })?;
        left.swap(index, pivot);
        right.swap(index, pivot);
        for row in 0..width {
            if row != index && left[row] & bit != 0 {
                left[row] ^= left[index];
                right[row] ^= right[index];
            }
        }
    }
    result_grade.check_rows(model, &right)?;
    Ok(right.into())
}

pub(crate) fn persist(model: &mut Model, rows: Rows) -> Result<Rows> {
    model.allocate(1 + rows.len())?;
    Ok(rows)
}

fn check_dimensions(model: &mut Model, width: usize, target: usize, rows: &[usize]) -> Result<()> {
    if rows.len() != target {
        return Err(Error::plain(format!(
            "elementary abelian map needs one row per target variable (expected {target}, got {})",
            rows.len()
        )));
    }
    model.spend(1 + rows.len())?;
    for (index, &row) in rows.iter().enumerate() {
        if check_mask(width, row).is_err() {
            return Err(Error::plain(format!(
                "elementary abelian map row {index} mask {row} exceeds {width} source variables"
            )));
        }
    }
    Ok(())
}

fn pull_mask(mut mask: usize, rows: &[usize]) -> usize {
    let mut pulled = 0;
    while mask != 0 {
        pulled ^= rows[mask.trailing_zeros() as usize];
        mask &= mask - 1;
    }
    pulled
}

fn identity_rows(width: usize) -> Vec<usize> {
    (0..width).map(|index| 1 << index).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn labels(width: usize) -> Indices {
        (0..width).collect()
    }

    #[test]
    fn affine_ordinals_agree_with_full_row_lexicographic_enumeration() {
        let mut model = Model::new();
        for width in 0..=2 {
            for target in 0..=3 {
                let radix = 1usize << width;
                for a in 0..radix {
                    for b in 0..(1 << target) {
                        let grade = success(Grade::new(labels(width), labels(target), a, b));
                        let expected: Vec<Vec<_>> = (0..radix.pow(target as u32))
                            .filter_map(|mut index| {
                                let mut rows = vec![0; target];
                                for row in rows.iter_mut().rev() {
                                    *row = index % radix;
                                    index /= radix;
                                }
                                let mut pulled = 0;
                                for (j, row) in rows.iter().enumerate() {
                                    if b & (1 << j) != 0 {
                                        pulled ^= row;
                                    }
                                }
                                (pulled == a).then_some(rows)
                            })
                            .collect();
                        let values = success(grade.elements(&mut model, 4096));
                        assert_eq!(grade.cardinality_bound(), expected.len());
                        assert_eq!(
                            values.iter().map(|v| v.to_vec()).collect::<Vec<_>>(),
                            expected
                        );
                        for (index, rows) in values.iter().enumerate() {
                            assert_eq!(success(grade.ordinal(&mut model, rows)), index as u128);
                        }
                        assert!(grade.at(&mut model, expected.len() as u128).is_err());
                    }
                }
            }
        }
    }

    #[test]
    fn checked_operations_preserve_the_character_fiber() {
        let mut model = Model::new();
        let source: Indices = [1, 4].into();
        let target: Indices = [7, 9].into();
        let (grade, f) = success(literal(
            &mut model,
            source.clone(),
            target.clone(),
            1,
            vec![2, 3],
        ));
        assert_eq!(grade.alpha, 2);
        let reverse = success(grade.inverse());
        let g = success(inverse(&mut model, &grade, &f));
        assert_eq!(g.as_ref(), [3, 1]);
        let (_, source_id) = success(identity(&mut model, source, 2));
        let (_, target_id) = success(identity(&mut model, target, 1));
        assert_eq!(
            success(compose(&mut model, (&grade, &f), (&reverse, &g))),
            source_id
        );
        assert_eq!(
            success(compose(&mut model, (&reverse, &g), (&grade, &f))),
            target_id
        );
        assert_eq!(
            success(heap(&mut model, &grade, [&f, &[2, 1], &[2, 0]])).as_ref(),
            [2, 2]
        );
        assert!(inverse(&mut model, &grade, &[2, 0]).is_err());
        assert!(grade.composition(&grade).is_err());
        let target_cochain = success(CochainGrade::new(grade.target.clone(), 7, 1));
        assert_eq!(success(grade.pullback_grade(&target_cochain)).twist, 2);
    }

    #[test]
    fn large_fibers_use_scalar_ordinals_without_materialization() {
        let mut model = Model::new();
        let width = usize::BITS as usize;
        let grade = success(Grade::new(labels(width), labels(width), 0, 0));
        assert_eq!(grade.cardinality_bound(), usize::MAX);
        assert!(grade
            .report()
            .ends_with(&format!("cardinality 2^{}", width * width)));
        assert!(grade.elements(&mut model, usize::MAX).is_err());
        let value = success(grade.at(&mut model, u128::MAX));
        assert_eq!(success(grade.ordinal(&mut model, &value)), u128::MAX);
    }
}
