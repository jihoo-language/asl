//! The signed cup product in the tensor of periodic C2 resolutions.

use super::cohomology::{Class, Group};
use super::{cells, degree_error, differential_with_retained, Grade, Sum, Support};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_poly::Monomial;
use crate::rv_qp_quad::Wide;

// Each coordinate sums fewer than usize::MAX products of signed i128
// coefficients, because pairs yielding that coordinate match one-to-one.
// The extra carry for a signed commutator also fits in ten u32 limbs.
type CupSum = Sum<10>;
type Cochain<'a> = (&'a Grade, &'a [(Monomial, i128)]);

pub(crate) fn grade(left: &Grade, right: &Grade) -> Result<Grade> {
    if left.indices != right.indices {
        return Err(Error::plain(
            "elementary abelian cup operands must have identical selected variable labels",
        ));
    }
    let degree = left
        .degree
        .checked_add(right.degree)
        .ok_or_else(degree_error)?;
    Grade::new(left.indices.clone(), degree, left.twist ^ right.twist)
}

pub(crate) fn swap_grade(left: &Grade, right: &Grade) -> Result<Grade> {
    let mut result = grade(left, right)?;
    result.degree = result
        .degree
        .checked_sub(1)
        .ok_or_else(|| Error::plain("eabCupSwapNull requires positive total degree"))?;
    Ok(result)
}

pub(crate) fn product(model: &mut Model, left: Cochain<'_>, right: Cochain<'_>) -> Result<Support> {
    grade(left.0, right.0)?;
    let mut output = CupSum::new(retained(left, right))?;
    accumulate(model, &mut output, left, right, false)?;
    output.finish(model)
}

pub(crate) fn class_product(
    model: &mut Model,
    (left, a): (&Grade, &Class),
    (right, b): (&Grade, &Class),
) -> Result<Class> {
    let result = grade(left, right)?;
    let a = Group::build(model, left)?.representative(model, a)?;
    let b = Group::build(model, right)?.representative(model, b)?;
    let cup = product(model, (left, &a), (right, &b))?;
    drop(a);
    drop(b);
    Group::build(model, &result)?.project(model, &cup)
}

pub(crate) fn swap_null(
    model: &mut Model,
    left: Cochain<'_>,
    right: Cochain<'_>,
) -> Result<Support> {
    let primitive_grade = swap_grade(left.0, right.0)?;
    let storage = retained(left, right);
    for ((grade, cochain), (_, other)) in [(left, right), (right, left)] {
        if !differential_with_retained(model, grade, cochain, cells(other))?.is_empty() {
            return Err(Error::plain("eabCupSwapNull requires closed cochains"));
        }
    }

    // Sum both products before narrowing the coefficients. The difference
    // can be representable even if the individual products are too large.
    let mut difference = CupSum::new(storage)?;
    accumulate(model, &mut difference, left, right, false)?;
    let odd_product = (left.0.degree & right.0.degree & 1) != 0;
    accumulate(model, &mut difference, right, left, !odd_product)?;
    let boundary = difference.finish(model)?;
    if boundary.is_empty() {
        return Ok(boundary);
    }
    // The degree-ordered Smith lift verifies its differential against
    // this actual signed difference, rather than its cohomology class.
    Group::build(model, &primitive_grade.next()?)?.primitive(model, &boundary)
}

fn retained(left: Cochain<'_>, right: Cochain<'_>) -> usize {
    cells(left.1).saturating_add(cells(right.1))
}

pub(super) fn accumulate(
    model: &mut Model,
    output: &mut CupSum,
    (left, a): Cochain<'_>,
    (right, b): Cochain<'_>,
    negative: bool,
) -> Result<()> {
    for (grade, cochain) in [(left, a), (right, b)] {
        for (powers, _) in cochain {
            grade.check_powers(model, powers)?;
        }
    }
    for (x, coefficient) in a {
        for (y, factor) in b {
            model.spend(10 + left.width())?;
            let (powers, odd) = monomial(x, y, right.twist)?;
            let value = Wide::product(*coefficient, *factor);
            output.insert(
                model,
                powers,
                if negative ^ odd {
                    value.negate()
                } else {
                    value
                },
            )?;
        }
    }
    Ok(())
}

fn monomial(a: &[usize], b: &[usize], right_twist: usize) -> Result<(Monomial, bool)> {
    let mut powers = vec![0; a.len()];
    let mut odd = false;
    let mut odd_suffix = false;
    for (axis, (&x, &y)) in a.iter().zip(b).enumerate().rev() {
        let odd_x = x & 1 != 0;
        odd_suffix ^= odd_x;
        // Sum_i b_i * Sum_{j>=i} a_j and the right character on a.
        odd ^= (y & 1 != 0 && odd_suffix) ^ (odd_x && ((right_twist >> axis) & 1 != 0));
        powers[axis] = x.checked_add(y).ok_or_else(degree_error)?;
    }
    Ok((powers.into(), odd))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::{add, differential, euler, literal, mod_two, negate};
    use crate::rv_poly;

    trait Checked<T> {
        fn checked(self) -> T;
    }

    impl<T> Checked<T> for Result<T> {
        fn checked(self) -> T {
            self.unwrap_or_else(|error| panic!("{}", error.message))
        }
    }

    #[test]
    fn signed_leibniz_and_mod_two_product_on_monomials() {
        let mut model = Model::new();
        for p in 0..4 {
            for q in 0..4 {
                for alpha in 0..4 {
                    for beta in 0..4 {
                        let left = Grade::new([3, 8].into(), p, alpha).checked();
                        let right = Grade::new([3, 8].into(), q, beta).checked();
                        let result = grade(&left, &right).checked();
                        let next_left = left.next().checked();
                        let next_right = right.next().checked();
                        for i in 0..=p {
                            for j in 0..=q {
                                model.reset_work();
                                let x = literal(&mut model, &left, vec![i, p - i], -3).checked();
                                let y = literal(&mut model, &right, vec![j, q - j], 1).checked();
                                let cup = product(&mut model, (&left, &x), (&right, &y)).checked();
                                let dx = differential(&mut model, &left, &x).checked();
                                let dy = differential(&mut model, &right, &y).checked();
                                let first =
                                    product(&mut model, (&next_left, &dx), (&right, &y)).checked();
                                let second =
                                    product(&mut model, (&left, &x), (&next_right, &dy)).checked();
                                let second = if p & 1 != 0 {
                                    negate(&mut model, &second).checked()
                                } else {
                                    second
                                };
                                assert_eq!(
                                    differential(&mut model, &result, &cup).checked(),
                                    add(&mut model, &first, &second).checked(),
                                );
                                let x2 = mod_two(&mut model, &x).checked();
                                let y2 = mod_two(&mut model, &y).checked();
                                assert_eq!(
                                    mod_two(&mut model, &cup).checked(),
                                    rv_poly::multiply(&mut model, &x2, &y2).checked(),
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn strict_products_agree_with_the_separate_euler_shuffle() {
        let mut model = Model::new();
        let indices = [2, 7, 11].into();
        let (unit, one) = euler::compute(&mut model, indices, &[], false).checked();
        for a in 0..8 {
            for b in 0..8 {
                model.reset_work();
                let (a_grade, ca) =
                    euler::compute(&mut model, unit.indices.clone(), &[a], false).checked();
                let (b_grade, cb) =
                    euler::compute(&mut model, unit.indices.clone(), &[b], false).checked();
                let (_, expected) =
                    euler::compute(&mut model, unit.indices.clone(), &[a, b], false).checked();
                assert_eq!(
                    product(&mut model, (&a_grade, &ca), (&b_grade, &cb)).checked(),
                    expected
                );
                assert_eq!(
                    product(&mut model, (&a_grade, &ca), (&unit, &one)).checked(),
                    ca
                );
                assert_eq!(
                    product(&mut model, (&unit, &one), (&b_grade, &cb)).checked(),
                    cb
                );
            }
        }
        let mut grade_ab = unit.clone();
        let mut ab = one;
        for mask in 1..=7 {
            let (line, cochain) =
                euler::compute(&mut model, unit.indices.clone(), &[mask], false).checked();
            ab = product(&mut model, (&grade_ab, &ab), (&line, &cochain)).checked();
            grade_ab = grade(&grade_ab, &line).checked();
        }
        let (expected_grade, expected) = euler::compute(
            &mut model,
            unit.indices.clone(),
            &[1, 2, 3, 4, 5, 6, 7],
            false,
        )
        .checked();
        assert_eq!(grade_ab, expected_grade);
        assert_eq!(ab, expected);
        assert!(ab
            .iter()
            .any(|(powers, c)| powers.as_ref() == [2, 3, 2] && *c == -2));
    }

    #[test]
    fn product_is_strictly_associative_and_directional() {
        let mut model = Model::new();
        for alpha in 0..4 {
            for beta in 0..4 {
                for gamma in 0..4 {
                    model.reset_work();
                    let a = Grade::new([0, 1].into(), 1, alpha).checked();
                    let b = Grade::new([0, 1].into(), 1, beta).checked();
                    let c = Grade::new([0, 1].into(), 3, gamma).checked();
                    let x = literal(&mut model, &a, vec![1, 0], 2).checked();
                    let y = literal(&mut model, &b, vec![0, 1], 3).checked();
                    let t = literal(&mut model, &c, vec![1, 2], -5).checked();
                    let xy = product(&mut model, (&a, &x), (&b, &y)).checked();
                    let yx = product(&mut model, (&b, &y), (&a, &x)).checked();
                    if (alpha, beta) == (1, 2) {
                        assert_eq!(xy[0].1, 6);
                        assert_eq!(yx[0].1, -6);
                    }
                    let yt = product(&mut model, (&b, &y), (&c, &t)).checked();
                    assert_eq!(
                        product(&mut model, (&grade(&a, &b).checked(), &xy), (&c, &t)).checked(),
                        product(&mut model, (&a, &x), (&grade(&b, &c).checked(), &yt)).checked(),
                    );
                }
            }
        }
    }

    #[test]
    fn nonzero_torsion_cup_has_an_actual_swap_primitive() {
        let mut model = Model::new();
        let (line, x) = euler::compute(&mut model, [3].into(), &[1], false).checked();
        let result = grade(&line, &line).checked();
        let xx = product(&mut model, (&line, &x), (&line, &x)).checked();
        let doubled = add(&mut model, &xx, &xx).checked();
        assert_eq!(doubled[0].1, 2);
        let primitive = swap_null(&mut model, (&line, &x), (&line, &x)).checked();
        assert_eq!(
            differential(&mut model, &swap_grade(&line, &line).checked(), &primitive).checked(),
            doubled
        );

        let h1 = Group::build(&mut model, &line)
            .checked()
            .project(&mut model, &x)
            .checked();
        let h2 = Group::build(&mut model, &result).checked();
        let square = class_product(&mut model, (&line, &h1), (&line, &h1)).checked();
        assert_eq!(square, h2.generator(0).checked());
        assert_eq!(square, h2.project(&mut model, &xx).checked());
        let reversed_with_sign = negate(&mut model, &xx).checked();
        assert_eq!(
            square,
            h2.project(&mut model, &reversed_with_sign).checked()
        );

        let (a, ca) = euler::compute(&mut model, [3, 5].into(), &[1], false).checked();
        let (b, cb) = euler::compute(&mut model, a.indices.clone(), &[2], false).checked();
        let x = Group::build(&mut model, &a)
            .checked()
            .project(&mut model, &ca)
            .checked();
        let y = Group::build(&mut model, &b)
            .checked()
            .project(&mut model, &cb)
            .checked();
        let xy = class_product(&mut model, (&a, &x), (&b, &y)).checked();
        let yx = class_product(&mut model, (&b, &y), (&a, &x)).checked();
        assert_eq!(xy, yx);
        assert_ne!(xy, Class::default());
    }

    #[test]
    fn signed_products_and_swap_check_their_coefficient_and_degree_ranges() {
        let mut model = Model::new();
        let indices = [3].into();
        let zero = Grade::new(indices, 0, 0).checked();
        let even = Grade::new(zero.indices.clone(), 2, 0).checked();
        let odd = Grade::new(zero.indices.clone(), 1, 0).checked();
        let odd_twisted = Grade::new(zero.indices.clone(), 1, 1).checked();
        let large_a = literal(&mut model, &zero, vec![0], i128::MAX).checked();
        let large_b = literal(&mut model, &even, vec![2], i128::MAX).checked();
        assert!(product(&mut model, (&zero, &large_a), (&even, &large_b)).is_err());
        assert!(swap_null(&mut model, (&zero, &large_a), (&even, &large_b))
            .checked()
            .is_empty());
        assert!(swap_null(&mut model, (&zero, &large_a), (&zero, &large_a)).is_err());

        let min = literal(&mut model, &odd, vec![1], i128::MIN).checked();
        let x = literal(&mut model, &odd, vec![1], 1).checked();
        let twist_x = literal(&mut model, &odd_twisted, vec![1], 1).checked();
        assert!(product(&mut model, (&odd, &min), (&odd, &x)).is_err());
        assert_eq!(
            product(&mut model, (&odd, &min), (&odd_twisted, &twist_x)).checked()[0].1,
            i128::MIN
        );
        assert!(swap_null(&mut model, (&odd, &x), (&odd, &x)).is_err());

        let huge = Grade::new(zero.indices.clone(), usize::MAX, 0).checked();
        assert!(grade(&huge, &odd).is_err());
        let other = Grade::new([4].into(), 0, 0).checked();
        assert!(grade(&zero, &other).is_err());
    }
}
