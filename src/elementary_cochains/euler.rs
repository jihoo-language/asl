use super::{
    cells, check_mask, check_storage, compare, differential_with_retained, mod_two, scale,
};
use super::{CoefficientSum, Grade, Sum, Support};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::q_koszul::Indices;
use crate::rv_poly::{self, Polynomial};

pub(crate) fn compute(
    model: &mut Model,
    indices: Indices,
    masks: &[usize],
    witness: bool,
) -> Result<(Grade, Support)> {
    if witness && masks.is_empty() {
        return Err(Error::plain(
            "eabEulerDoubleNull requires at least one character line",
        ));
    }
    check_storage(masks.len())?;
    model.spend(masks.len())?;
    let width = indices.len();
    let mut twist = 0;
    for (factor, &mask) in masks.iter().enumerate() {
        check_mask(width, mask)
            .map_err(|error| Error::plain(format!("Euler factor {factor}: {}", error.message)))?;
        twist ^= mask;
    }
    let grade = Grade::new(indices, masks.len(), twist)?;
    let euler = shuffle(model, width, masks, masks.len())?;
    let retained = masks.len() + cells(&euler);
    check_storage(retained)?;
    if !differential_with_retained(model, &grade, &euler, masks.len())?.is_empty() {
        return Err(Error::plain(
            "integral Euler cochain failed the cocycle identity",
        ));
    }
    let expected = polynomial(model, width, masks, retained)?;
    let reduction = mod_two(model, &euler)?;
    check_storage(retained + rv_poly::cells(&expected) + rv_poly::cells(&reduction))?;
    model.spend(rv_poly::cells(&expected) + rv_poly::cells(&reduction))?;
    if reduction != expected {
        return Err(Error::plain(
            "integral Euler cochain failed the mod-two product identity",
        ));
    }
    drop(expected);
    drop(reduction);

    if !witness {
        return Ok((grade, euler));
    }
    let grade = Grade {
        degree: grade.degree - 1,
        ..grade
    };
    // In the first character's twist, the constant -1 has differential
    // twice its Euler class. Cup it with the remaining crossed cocycles
    // and use the total twist of the entire sum.
    let tail = shuffle(model, width, &masks[1..], retained)?;
    check_storage(retained + 2 * cells(&tail))?;
    let primitive = scale(model, &tail, -1)?;
    drop(tail);
    let double = scale(model, &euler, 2)?;
    let retained = masks.len() + cells(&double);
    check_storage(retained + cells(&euler) + cells(&primitive))?;
    drop(euler);
    let d = differential_with_retained(model, &grade, &primitive, retained)?;
    check_storage(retained + cells(&primitive) + cells(&d))?;
    if !compare(model, &d, &double)?.is_eq() {
        return Err(Error::plain(
            "integral Euler doubling primitive failed its differential identity",
        ));
    }
    Ok((grade, primitive))
}

fn shuffle(model: &mut Model, width: usize, masks: &[usize], retained: usize) -> Result<Support> {
    if masks.contains(&0) {
        return Ok([].into());
    }
    let mut terms: Support = [(vec![0; width].into(), 1)].into();
    for (index, &mask) in masks.iter().enumerate() {
        let last = index + 1 == masks.len();
        let mut next = Sum::new(retained + cells(&terms))?;
        for (a, coefficient) in terms.iter() {
            model.spend(1 + width)?;
            let odd_axes = a
                .iter()
                .enumerate()
                .fold(0usize, |bits, (axis, power)| bits | ((power & 1) << axis));
            // For the next crossed homomorphism, the earlier letters act
            // by the product character of their axes. Appending at axis i
            // also crosses the earlier letters whose axes are larger.
            let action_odd = (odd_axes & mask).count_ones() % 2 != 0;
            let mut active = mask;
            while active != 0 {
                let axis = active.trailing_zeros();
                active &= active - 1;
                model.spend(1 + width)?;
                let mut p = a.to_vec();
                p[axis as usize] += 1;
                let inversions_odd =
                    odd_axes.checked_shr(axis + 1).unwrap_or(0).count_ones() % 2 != 0;
                // Convert the normalized shuffle basis to the periodic
                // resolution with odd boundary 1-g, once on the final layer.
                let phase = last
                    && p.iter()
                        .fold(false, |parity, &power| parity ^ matches!(power & 3, 1 | 2));
                let term = CoefficientSum::from_i128(*coefficient);
                let term = if action_odd ^ inversions_odd ^ phase {
                    term.negate()
                } else {
                    term
                };
                next.insert(model, p.into(), term)?;
            }
        }
        terms = next.finish(model)?;
    }
    Ok(terms)
}

fn polynomial(
    model: &mut Model,
    width: usize,
    masks: &[usize],
    retained: usize,
) -> Result<Polynomial> {
    let mut product = rv_poly::monomial(vec![0; width]);
    // A zero linear form makes the product zero regardless of its position.
    if masks.contains(&0) {
        return rv_poly::multiply(model, &product, &[]);
    }
    for &mask in masks {
        let cells = (1 + width) * mask.count_ones() as usize;
        check_storage(retained + rv_poly::cells(&product) + cells)?;
        model.spend(1 + cells)?;
        let linear: Polynomial = (0..width)
            .rev()
            .filter(|&axis| mask & (1 << axis) != 0)
            .map(|axis| {
                let mut powers = vec![0; width];
                powers[axis] = 1;
                powers.into()
            })
            .collect();
        let next = rv_poly::multiply(model, &product, &linear)?;
        check_storage(
            retained + rv_poly::cells(&linear) + rv_poly::cells(&product) + rv_poly::cells(&next),
        )?;
        product = next;
        if product.is_empty() {
            break;
        }
    }
    Ok(product)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rv_poly::Monomial;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn the_rank_three_dickson_cochain_retains_an_even_coefficient() {
        let mut model = Model::new();
        let masks = [1, 2, 3, 4, 5, 6, 7];
        let (grade, value) = success(compute(&mut model, [0, 1, 2].into(), &masks, false));
        let expected = [
            ([1, 2, 4], 1),
            ([1, 4, 2], 1),
            ([2, 1, 4], -1),
            ([2, 3, 2], -2),
            ([2, 4, 1], 1),
            ([4, 1, 2], -1),
            ([4, 2, 1], 1),
        ]
        .map(|(powers, coefficient)| (Monomial::from(powers), coefficient));
        assert_eq!(grade.twist, 0);
        assert_eq!(value.as_ref(), expected.as_slice());
        let (lower, primitive) = success(compute(&mut model, grade.indices.clone(), &masks, true));
        let doubled = success(scale(&mut model, &value, 2));
        assert_eq!(
            success(super::super::differential(&mut model, &lower, &primitive)),
            doubled
        );
        assert_eq!(success(mod_two(&mut model, &value)).len(), 6);
    }

    #[test]
    fn crossed_shuffles_and_double_primitives_are_certified_in_small_degrees() {
        let mut model = Model::new();
        for (width, max_degree) in [(1usize, 4), (2, 4), (3, 3)] {
            let indices: Indices = (0..width).collect();
            let radix = 1usize << width;
            for degree in 1..=max_degree {
                for mut index in 0..radix.pow(degree) {
                    let masks: Vec<_> = (0..degree)
                        .map(|_| {
                            let mask = index % radix;
                            index /= radix;
                            mask
                        })
                        .collect();
                    model.reset_work();
                    let (grade, _) = success(compute(&mut model, indices.clone(), &masks, true));
                    assert_eq!(grade.degree, degree as usize - 1);
                    assert_eq!(grade.twist, masks.iter().fold(0, |sum, mask| sum ^ mask));
                }
            }
        }
    }
}
