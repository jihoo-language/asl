use std::collections::BTreeSet;
use std::rc::Rc;

use super::{add, cells, check_storage, degree, degree_error, product_term, Monomial, Polynomial};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::steenrod::Word;

const WORD_BITS: usize = usize::BITS as usize;

pub(crate) fn act(
    model: &mut Model,
    words: &[Word],
    polynomial: &Polynomial,
) -> Result<Polynomial> {
    if polynomial.is_empty() || words.is_empty() {
        return Ok([].into());
    }
    let mut result: Polynomial = [].into();
    for word in words {
        model.spend(1)?;
        let mut summand = polynomial.clone();
        // Composition acts first by the rightmost square. The empty word is Sq^0.
        for &index in word.iter().rev() {
            summand = square(model, &summand, index)?;
            if summand.is_empty() {
                break;
            }
        }
        if result.is_empty() {
            result = summand;
        } else if !summand.is_empty() {
            result = add(model, &result, &summand)?;
        }
    }
    Ok(result)
}

// Accepts a sorted, homogeneous polynomial support.
pub(crate) fn square(model: &mut Model, terms: &[Monomial], index: usize) -> Result<Polynomial> {
    let Some(first) = terms.first() else {
        return Ok([].into());
    };
    model.spend(cells(terms))?;
    let source_degree = degree(first)?;
    source_degree.checked_add(index).ok_or_else(degree_error)?;
    if index > source_degree {
        return Ok([].into());
    }
    if index == 0 {
        check_storage(cells(terms))?;
        return Ok(terms.iter().cloned().collect());
    }
    if index == source_degree {
        // The top square is Frobenius. Doubling exponents preserves order.
        check_storage(cells(terms))?;
        return terms.iter().map(|term| product_term(term, term)).collect();
    }
    if first.len() > WORD_BITS {
        return Err(Error::plain(
            "too many variables for the Steenrod polynomial action",
        ));
    }

    let digits = source_degree.ilog2() as usize + 1;
    let mut support = BTreeSet::new();
    for powers in terms {
        let square = LucasSquare::new(model, powers, index, digits)?;
        if square.feasible[0] & 1 != 0 {
            square.expand(model, &mut powers.to_vec(), 0, 0, &mut support)?;
        }
    }
    Ok(support.into_iter().collect())
}

struct LucasSquare {
    index: usize,
    digits: usize,
    available: [usize; WORD_BITS],
    feasible: [u128; WORD_BITS + 1],
}

impl LucasSquare {
    fn new(model: &mut Model, powers: &[usize], index: usize, digits: usize) -> Result<Self> {
        let mut available = [0usize; WORD_BITS];
        for (variable, &power) in powers.iter().enumerate() {
            model.spend(power.count_ones() as usize)?;
            let mut bits = power;
            while bits != 0 {
                let bit = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                available[bit] |= 1 << variable;
            }
        }

        // A chosen bit of each exponent contributes to the same bit of the
        // index. An incoming carry c and t chosen bits satisfy c + t =
        // index_digit + 2 * outgoing_carry. Record the carries that permit
        // matching the remaining high bits before enumerating any choices.
        let mut feasible = [0u128; WORD_BITS + 1];
        feasible[digits] = 1;
        for bit in (0..digits).rev() {
            let count = available[bit].count_ones() as usize;
            let digit = (index >> bit) & 1;
            let mut higher = feasible[bit + 1];
            model.spend(1 + higher.count_ones() as usize)?;
            while higher != 0 {
                let carry = higher.trailing_zeros() as usize;
                higher &= higher - 1;
                let total = 2 * carry + digit;
                let least = total.saturating_sub(count);
                let greatest = total.min(powers.len());
                if least <= greatest {
                    feasible[bit] |= (1u128 << (greatest + 1)) - (1u128 << least);
                }
            }
        }
        Ok(Self {
            index,
            digits,
            available,
            feasible,
        })
    }

    fn expand(
        &self,
        model: &mut Model,
        powers: &mut [usize],
        bit: usize,
        carry: usize,
        support: &mut BTreeSet<Monomial>,
    ) -> Result<()> {
        if bit == self.digits {
            return emit(model, support, powers);
        }
        let mut available = self.available[bit];
        let width = available.count_ones() as usize;
        let mut higher = self.feasible[bit + 1];
        model.spend(1 + width + higher.count_ones() as usize)?;
        let mut positions = [0; WORD_BITS];
        for position in &mut positions[..width] {
            *position = available.trailing_zeros() as usize;
            available &= available - 1;
        }

        let digit = (self.index >> bit) & 1;
        let increment = 1 << bit;
        let mut selection = [0; WORD_BITS];
        while higher != 0 {
            let next = higher.trailing_zeros() as usize;
            higher &= higher - 1;
            let Some(count) = (2 * next + digit)
                .checked_sub(carry)
                .filter(|&count| count <= width)
            else {
                continue;
            };
            let selection = &mut selection[..count];
            for (slot, position) in selection.iter_mut().enumerate() {
                *position = slot;
            }
            loop {
                model.spend(1 + 4 * count)?;
                for &position in selection.iter() {
                    let variable = positions[position];
                    powers[variable] = powers[variable]
                        .checked_add(increment)
                        .ok_or_else(degree_error)?;
                }
                self.expand(model, powers, bit + 1, next, support)?;
                for &position in selection.iter() {
                    powers[positions[position]] -= increment;
                }
                if !advance_selection(selection, width) {
                    break;
                }
            }
        }
        Ok(())
    }
}

fn advance_selection(selection: &mut [usize], width: usize) -> bool {
    // Advance a fixed-size subset in lexicographic order.
    let spare = width - selection.len();
    for i in (0..selection.len()).rev() {
        if selection[i] < spare + i {
            let first = selection[i] + 1;
            for (offset, position) in selection[i..].iter_mut().enumerate() {
                *position = first + offset;
            }
            return true;
        }
    }
    false
}

fn emit(model: &mut Model, support: &mut BTreeSet<Monomial>, powers: &[usize]) -> Result<()> {
    let count = support.len();
    let size = 1 + powers.len();
    model.spend(size * (1 + (1 + count).ilog2() as usize))?;
    if !support.remove(powers) {
        check_storage(1 + size * (count + 1))?;
        support.insert(Rc::from(powers));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rv_poly::monomial;

    #[test]
    fn lucas_carries_match_direct_small_binomial_products() {
        fn choose(n: usize, k: usize) -> usize {
            (0..k).fold(1, |value, i| value * (n - i) / (i + 1))
        }

        let mut model = Model::new();
        for a in 0..=5 {
            for b in 0..=5 {
                for c in 0..=5 {
                    let source = monomial(vec![a, b, c]);
                    for index in 0..=a + b + c + 1 {
                        let mut expected = Vec::new();
                        for i in 0..=a {
                            for j in 0..=b {
                                for k in 0..=c {
                                    if i + j + k == index
                                        && choose(a, i) * choose(b, j) * choose(c, k) % 2 == 1
                                    {
                                        expected.push(vec![a + i, b + j, c + k]);
                                    }
                                }
                            }
                        }
                        let actual = square(&mut model, &source, index)
                            .unwrap_or_else(|error| panic!("{error}"));
                        assert_eq!(
                            actual.iter().map(|term| term.to_vec()).collect::<Vec<_>>(),
                            expected
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn square_handles_large_exponents_and_last_variable() {
        let mut model = Model::new();
        let bit = 1 << (WORD_BITS - 3);
        let dense = 2 * bit - 1;
        let result = square(&mut model, &monomial(vec![dense]), bit)
            .unwrap_or_else(|error| panic!("{error}"));
        assert_eq!(result, monomial(vec![dense + bit]));
        assert!(square(&mut model, &monomial(vec![usize::MAX]), 1).is_err());

        let mut widest = vec![0; WORD_BITS];
        widest[0] = 3;
        widest[WORD_BITS - 1] = 1;
        let result = square(&mut model, &monomial(widest.clone()), 1)
            .unwrap_or_else(|error| panic!("{error}"));
        widest[WORD_BITS - 1] = 2;
        assert_eq!(result[0].as_ref(), widest);
        widest[0] = 4;
        widest[WORD_BITS - 1] = 1;
        assert_eq!(result[1].as_ref(), widest);
    }
}
