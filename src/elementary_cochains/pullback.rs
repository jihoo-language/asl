//! Pullback in the tensor resolution via shuffle and Alexander–Whitney.

use std::collections::BTreeSet;

use super::cohomology::{Class, Group};
use super::{cells, check_mask, check_storage, degree_error, Grade, Sum, Support};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::q_koszul::Indices;
use crate::rv_poly::{self, Monomial, Polynomial};
use crate::rv_qp_quad::Wide;

type PullSum = Sum<16>;

/// Row j is the image of target coordinate j in source coordinates.
#[derive(Clone)]
pub(crate) struct Map {
    source: Indices,
    rows: Vec<usize>,
}

impl Map {
    pub(crate) fn new(source: Indices, target_width: usize, rows: Vec<usize>) -> Result<Self> {
        check_mask(source.len(), 0)?;
        check_mask(target_width, 0)?;
        if rows.len() != target_width {
            return Err(Error::plain(format!(
                "elementary abelian pullback needs one row per target variable (expected {target_width}, got {})",
                rows.len()
            )));
        }
        for (row, &mask) in rows.iter().enumerate() {
            if check_mask(source.len(), mask).is_err() {
                return Err(Error::plain(format!(
                    "elementary abelian pullback row {row} mask {mask} exceeds {} source variables",
                    source.len()
                )));
            }
        }
        Ok(Self { source, rows })
    }

    pub(crate) fn source(&self) -> &Indices {
        &self.source
    }

    pub(crate) fn rows(&self) -> &[usize] {
        &self.rows
    }

    pub(crate) fn grade(&self, input: &Grade) -> Result<Grade> {
        if input.width() != self.rows.len() {
            return Err(Error::plain(
                "elementary abelian pullback target rank mismatch",
            ));
        }
        check_mask(self.rows.len(), input.twist)?;
        let twist = bits(input.twist).fold(0, |mask, row| mask ^ self.rows[row]);
        Grade::new(self.source.clone(), input.degree, twist)
    }

    pub(crate) fn cochain(
        &self,
        model: &mut Model,
        input: &Grade,
        support: &[(Monomial, i128)],
    ) -> Result<Support> {
        let target = self.grade(input)?;
        let width = self.source.len();
        let reserve = self.rows.len() * 2 + width + 1;
        let mut output = PullSum::new(cells(support).saturating_add(reserve))?;
        model.spend(reserve)?;

        let mut transport = vec![0; self.rows.len()];
        let mut suffix = 0;
        for (row, later) in transport.iter_mut().enumerate().rev() {
            // A twisted block transports its character even in degree zero.
            *later = suffix;
            if (input.twist >> row) & 1 != 0 {
                suffix ^= self.rows[row];
            }
        }

        for (powers, coefficient) in support {
            input.check_powers(model, powers)?;
            if *coefficient == 0 || self.kills(powers) {
                continue;
            }
            let retained = output.retained + output.cells;
            let mut current = PullSum::new(retained)?;
            let value = signed(Wide::from_i128(*coefficient), rephase(powers));
            current.insert(model, vec![0; width].into(), value)?;
            for ((&power, &row), &later) in powers.iter().zip(&self.rows).zip(&transport) {
                if power == 0 {
                    continue;
                }
                if row.is_power_of_two() {
                    current = append(model, current, row, later, power)?;
                    continue;
                }
                // Within one row, two consecutive slots on distinct axes
                // cancel in opposite orders. Two on the same axis have sign +.
                for _ in 0..power / 2 {
                    if current.terms.is_empty() {
                        break;
                    }
                    current = append(model, current, row, later, 2)?;
                }
                if power & 1 != 0 {
                    current = append(model, current, row, later, 1)?;
                }
            }
            let retained = output.retained;
            output.retained += current.cells;
            for (powers, value) in current.terms {
                let value = signed(value, rephase(&powers));
                output.insert(model, powers, value)?;
            }
            output.retained = retained;
        }
        debug_assert_eq!(suffix, target.twist);
        output.finish(model)
    }

    pub(crate) fn class(&self, model: &mut Model, input: &Grade, value: &Class) -> Result<Class> {
        let target = self.grade(input)?;
        let representative = Group::build(model, input)?.representative(model, value)?;
        let pulled = self.cochain(model, input, &representative)?;
        drop(representative);
        Group::build(model, &target)?.project(model, &pulled)
    }

    pub(crate) fn polynomial(
        &self,
        model: &mut Model,
        polynomial: &[Monomial],
        degree: usize,
    ) -> Result<Polynomial> {
        let width = self.source.len();
        let cost = 1 + width;
        let input_cells = rv_poly::cells(polynomial).saturating_add(self.rows.len() + cost);
        check_storage(input_cells)?;
        let mut output = BTreeSet::new();
        for powers in polynomial {
            model.spend(1 + powers.len())?;
            if powers.len() != self.rows.len() || rv_poly::degree(powers)? != degree {
                return Err(Error::plain(
                    "elementary abelian pullback polynomial grade mismatch",
                ));
            }
            if self.kills(powers) {
                continue;
            }
            let retained = input_cells + cost * output.len();
            check_storage(retained + cost)?;
            let mut current = BTreeSet::from([vec![0; width].into()]);
            for (&power, &row) in powers.iter().zip(&self.rows) {
                if power == 0 {
                    continue;
                }
                if row.is_power_of_two() {
                    current = polynomial_step(model, current, row, power, retained, cost)?;
                    continue;
                }
                // Frobenius splits a binary exponent into sparse linear factors.
                for bit in bits(power) {
                    current = polynomial_step(model, current, row, 1 << bit, retained, cost)?;
                }
            }
            let retained = input_cells + cost * current.len();
            for term in current {
                toggle(model, &mut output, term, retained, cost)?;
            }
        }
        model.spend(cost * output.len())?;
        Ok(output.into_iter().collect())
    }

    fn kills(&self, powers: &[usize]) -> bool {
        powers
            .iter()
            .zip(&self.rows)
            .any(|(&power, &row)| power != 0 && row == 0)
    }
}

fn append(
    model: &mut Model,
    current: PullSum,
    row: usize,
    later: usize,
    power: usize,
) -> Result<PullSum> {
    let mut next = PullSum::new(current.retained + current.cells)?;
    for (powers, value) in current.terms {
        let parity = if power & 1 != 0 {
            model.spend(powers.len())?;
            powers
                .iter()
                .enumerate()
                .fold(0, |mask, (axis, &count)| mask | ((count & 1) << axis))
        } else {
            0
        };
        for axis in bits(row) {
            let negative = power & 1 != 0 && {
                let crossed = (parity >> axis >> 1).count_ones() as usize & 1;
                let transported = (later >> axis) & 1;
                crossed != transported
            };
            next.insert(
                model,
                add_power(&powers, axis, power)?,
                signed(value, negative),
            )?;
        }
    }
    next.retained = current.retained;
    Ok(next)
}

fn polynomial_step(
    model: &mut Model,
    current: BTreeSet<Monomial>,
    row: usize,
    power: usize,
    retained: usize,
    cost: usize,
) -> Result<BTreeSet<Monomial>> {
    let mut next = BTreeSet::new();
    let retained = retained + cost * current.len();
    for powers in current {
        for axis in bits(row) {
            toggle(
                model,
                &mut next,
                add_power(&powers, axis, power)?,
                retained,
                cost,
            )?;
        }
    }
    Ok(next)
}

fn toggle(
    model: &mut Model,
    terms: &mut BTreeSet<Monomial>,
    term: Monomial,
    retained: usize,
    cost: usize,
) -> Result<()> {
    model.spend(cost * (1 + terms.len().max(1).ilog2() as usize))?;
    if !terms.remove(&term) {
        check_storage(retained + cost * (terms.len() + 1))?;
        terms.insert(term);
    }
    Ok(())
}

fn add_power(powers: &[usize], axis: usize, power: usize) -> Result<Monomial> {
    let mut result = powers.to_vec();
    result[axis] = result[axis].checked_add(power).ok_or_else(degree_error)?;
    Ok(result.into())
}

fn bits(mut mask: usize) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let axis = mask.trailing_zeros();
        mask &= mask - 1;
        Some(axis as usize)
    })
}

fn signed<const N: usize>(value: Wide<N>, negative: bool) -> Wide<N> {
    if negative {
        value.negate()
    } else {
        value
    }
}

fn rephase(powers: &[usize]) -> bool {
    powers.iter().fold(false, |odd, &power| {
        odd ^ ((power / 2 + power % 2) & 1 != 0)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::{differential, literal, mod_two};

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn rank_two_binary_maps_commute_with_the_twisted_differential_and_mod_two() {
        let mut model = Model::new();
        let labels: Indices = [2, 5].into();
        for row0 in 0..4 {
            for row1 in 0..4 {
                let map = ok(Map::new(labels.clone(), 2, vec![row0, row1]));
                for twist in 0..4 {
                    for degree in 0..4 {
                        let grade = ok(Grade::new(labels.clone(), degree, twist));
                        let output_grade = ok(map.grade(&grade));
                        for b0 in 0..=degree {
                            let original =
                                ok(literal(&mut model, &grade, vec![b0, degree - b0], 1));
                            let pull = ok(map.cochain(&mut model, &grade, &original));
                            let delta = ok(differential(&mut model, &grade, &original));
                            assert_eq!(
                                ok(differential(&mut model, &output_grade, &pull)),
                                ok(map.cochain(&mut model, &ok(grade.next()), &delta))
                            );
                            let reduction = ok(mod_two(&mut model, &original));
                            assert_eq!(
                                ok(mod_two(&mut model, &pull)),
                                ok(map.polynomial(&mut model, &reduction, degree))
                            );
                            if (row0, row1) == (1, 2) {
                                assert_eq!(pull, original);
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn wide_cancellation_and_large_sparse_exponents() {
        let mut model = Model::new();
        let labels: Indices = [1, 8].into();
        let map = ok(Map::new(labels.clone(), 2, vec![1, 1]));
        let grade = ok(Grade::new(labels.clone(), 1, 2));
        let support = [([0, 1].into(), i128::MIN), ([1, 0].into(), i128::MIN)];
        assert!(ok(map.cochain(&mut model, &grade, &support)).is_empty());
        assert!(map.cochain(&mut model, &grade, &support[1..]).is_err());

        let identity = ok(Map::new(labels.clone(), 2, vec![1, 2]));
        let grade = ok(Grade::new(labels, usize::MAX, 3));
        let high = ok(literal(&mut model, &grade, vec![usize::MAX, 0], -1));
        assert_eq!(ok(identity.cochain(&mut model, &grade, &high)), high);

        let square = 1 << (usize::BITS - 1);
        let map = ok(Map::new([3, 9].into(), 1, vec![3]));
        let expected: Polynomial = [[0, square].into(), [square, 0].into()].into();
        assert_eq!(
            ok(map.polynomial(&mut model, &rv_poly::monomial(vec![square]), square)),
            expected,
        );
    }
}
