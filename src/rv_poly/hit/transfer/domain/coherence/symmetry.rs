use super::super::super::check_storage;
use super::super::decomposition::product_null_from_cobars;
use super::super::Grade;
use super::{append, check_grade, check_nonzero_supports, multiply, primitive, word_cells, Input};
use crate::adams;
use crate::cobar::{self, Word};
use crate::cobar_squares;
use crate::error::{Error, Result};
use crate::model::{Model, Value};
use crate::profile::Profile;

fn product_grade(left: Grade, right: Grade) -> Result<Grade> {
    if left.rank == 0 || right.rank == 0 {
        return Err(Error::plain(
            "Singer symmetry requires two positive input ranks",
        ));
    }
    left.product(right)
}

fn cycle_grade(product: Grade) -> Result<(usize, usize)> {
    let (rank, total) = product.ext_bidegree()?;
    Ok((rank - 1, total))
}

pub(crate) fn bidegree(left: Grade, right: Grade) -> Result<(usize, usize)> {
    cycle_grade(product_grade(left, right)?)
}

pub(crate) fn witness_bidegree(left: Grade, right: Grade) -> Result<(usize, usize)> {
    let (length, total) = bidegree(left, right)?;
    Ok((length - 1, total))
}

pub(crate) fn obstruction(
    model: &mut Model,
    left: Input<'_>,
    right: Input<'_>,
) -> Result<Vec<Word>> {
    let product = product_grade(left.0, right.0)?;
    let grade = cycle_grade(product)?;
    let comparison = Comparison::new(model, left, right, product)?;
    let words = comparison.cycle(model, grade, false, 0)?;
    if left == right && !comparison.left.is_empty() {
        check_diagonal(model, left.0, grade, &comparison.left, &words)?;
    }
    Ok(words)
}

pub(crate) fn class(model: &mut Model, left: Input<'_>, right: Input<'_>) -> Result<Value> {
    let (s, t) = bidegree(left.0, right.0)?;
    let words = obstruction(model, left, right)?;
    let ty = model.ext_type(s, t)?;
    adams::class(model, ty, &words)
}

pub(crate) fn null(model: &mut Model, left: Input<'_>, right: Input<'_>) -> Result<Vec<Word>> {
    let (s, t) = bidegree(left.0, right.0)?;
    let words = obstruction(model, left, right)?;
    primitive(model, (s, t), &words)?.ok_or_else(|| {
        Error::plain(format!(
            "Singer symmetry obstruction represents a nonzero Ext class in Ext({s},{t})"
        ))
    })
}

pub(crate) fn swap(model: &mut Model, left: Input<'_>, right: Input<'_>) -> Result<Vec<Word>> {
    let product = product_grade(left.0, right.0)?;
    let grade = cycle_grade(product)?;
    let comparison = Comparison::new(model, left, right, product)?;
    let mut difference = comparison.cycle(model, grade, false, 0)?;
    let reverse = comparison.cycle(model, grade, true, word_cells(&difference))?;
    append(model, &mut difference, reverse, comparison.cells())?;

    let words =
        cobar_squares::cup_support(model, Profile::Full, 2, &comparison.left, &comparison.right)?;
    let retained = comparison.cells() + word_cells(&difference) + word_cells(&words);
    check_storage(retained)?;
    check_grade(model, (grade.0 - 1, grade.1), &words)?;
    let differential = cobar::differential_support(model, &words)?;
    check_storage(retained + word_cells(&differential))?;
    if differential != difference {
        return Err(Error::plain(
            "Singer swap homotopy failed the cobar identity",
        ));
    }
    Ok(words)
}

#[derive(Default)]
struct Comparison {
    left: Vec<Word>,
    right: Vec<Word>,
    homotopies: Vec<Word>,
}

impl Comparison {
    fn new(model: &mut Model, left: Input<'_>, right: Input<'_>, grade: Grade) -> Result<Self> {
        if left.1.is_empty() || right.1.is_empty() {
            check_nonzero_supports(model, &[left, right])?;
            return Ok(Self::default());
        }
        let xy = multiply(model, left, right, grade)?;
        let yx = multiply(model, right, left, grade)?;
        check_storage(xy.len() + yx.len())?;
        model.spend(xy.len() + yx.len())?;
        if xy != yx {
            return Err(Error::plain("Singer products failed commutativity"));
        }
        drop(yx);

        let left = model.singer_domain(left.0)?.cobar(model, left.1)?;
        check_storage(xy.len() + word_cells(&left))?;
        let right = model.singer_domain(right.0)?.cobar(model, right.1)?;
        check_storage(xy.len() + word_cells(&left) + word_cells(&right))?;
        let product = if xy.is_empty() {
            Vec::new()
        } else {
            model.singer_domain(grade)?.cobar(model, &xy)?
        };
        drop(xy);
        let retained = word_cells(&left) + word_cells(&right) + word_cells(&product);
        check_storage(retained)?;
        let mut homotopies = product_null_from_cobars(model, grade, &product, &left, &right)?;
        check_storage(retained + word_cells(&homotopies))?;
        let reverse = product_null_from_cobars(model, grade, &product, &right, &left)?;
        append(model, &mut homotopies, reverse, retained)?;
        Ok(Self {
            left,
            right,
            homotopies,
        })
    }

    fn cells(&self) -> usize {
        word_cells(&self.left) + word_cells(&self.right) + word_cells(&self.homotopies)
    }

    fn cycle(
        &self,
        model: &mut Model,
        grade: (usize, usize),
        reversed: bool,
        retained: usize,
    ) -> Result<Vec<Word>> {
        let (left, right) = if reversed {
            (&self.right, &self.left)
        } else {
            (&self.left, &self.right)
        };
        let cup = cobar_squares::cup_support(model, Profile::Full, 1, left, right)?;
        let live = self.cells() + retained;
        // The XOR only allocates handles for existing words.
        check_storage(live + word_cells(&cup) + cup.len() + self.homotopies.len())?;
        let words = cobar::add_support(model, &self.homotopies, &cup)?;
        drop(cup);
        check_grade(model, grade, &words)?;
        let differential = cobar::differential_support(model, &words)?;
        check_storage(live + word_cells(&words) + word_cells(&differential))?;
        if !differential.is_empty() {
            return Err(Error::plain(
                "Singer symmetry obstruction failed the closed cobar identity",
            ));
        }
        Ok(words)
    }
}

fn check_diagonal(
    model: &mut Model,
    source: Grade,
    (s, t): (usize, usize),
    transfer: &[Word],
    words: &[Word],
) -> Result<()> {
    let (rank, total) = source.ext_bidegree()?;
    let source = model.ext_type(rank, total)?;
    let target = model.ext_type(s, t)?;
    let source_class = model.adams(source)?.project(model, transfer)?;
    let Value::Class(expected) =
        cobar_squares::square(model, source, target, rank - 1, &source_class)?
    else {
        unreachable!()
    };
    let actual = model.adams(target)?.project(model, words)?;
    model.spend(actual.len() + expected.len())?;
    if actual != expected.as_ref() {
        return Err(Error::plain(
            "Singer diagonal symmetry class disagrees with the Ext square",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::rc::Rc;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn generator(rank: usize, degree: usize) -> Input<'static> {
        (Grade { rank, degree }, &[0])
    }

    fn word(factors: &[&[usize]]) -> Word {
        factors.iter().map(|&factor| Rc::from(factor)).collect()
    }

    #[test]
    fn diagonal_agrees_with_the_ext_square() {
        let mut model = Model::new();
        for (degree, exponent) in [(0, 2), (1, 4)] {
            let x = generator(1, degree);
            assert_eq!(
                success(obstruction(&mut model, x, x)),
                [word(&[&[exponent]])]
            );
            assert!(null(&mut model, x, x)
                .err()
                .is_some_and(|error| error.message.contains("nonzero Ext class")));
        }
        let x = generator(2, 3);
        let class = success(class(&mut model, x, x));
        assert!(matches!(class, Value::Class(support) if support.as_ref() == [0]));
    }

    #[test]
    fn mixed_ranks_give_an_exact_nonzero_symmetry_obstruction() {
        let mut model = Model::new();
        let x = generator(1, 0);
        let y = generator(2, 0);
        let mut expected = vec![word(&[&[1], &[2]]), word(&[&[2], &[1]])];
        expected.sort_unstable();
        assert_eq!(success(obstruction(&mut model, x, y)), expected);
        assert_eq!(success(null(&mut model, x, y)), [word(&[&[3]])]);
        assert!(success(swap(&mut model, x, y)).is_empty());
    }

    #[test]
    fn rank_two_swap_fills_the_difference_of_distinct_cycles() {
        let mut model = Model::new();
        let x = generator(2, 0);
        let y = generator(2, 2);
        let xy = success(obstruction(&mut model, x, y));
        let yx = success(obstruction(&mut model, y, x));
        assert_ne!(xy, yx);
        let difference = success(cobar::add_support(&mut model, &xy, &yx));
        assert_eq!(difference.len(), 4);
        let swap = success(swap(&mut model, x, y));
        assert_eq!(swap, [word(&[&[3], &[3]])]);
        assert_eq!(
            success(cobar::differential_support(&mut model, &swap)),
            difference
        );
    }

    #[test]
    fn zero_operands_and_invalid_grades() {
        let mut model = Model::new();
        let x = generator(1, 0);
        let zero = (x.0, &[][..]);
        assert!(success(obstruction(&mut model, x, zero)).is_empty());
        assert!(success(null(&mut model, zero, x)).is_empty());
        assert!(success(swap(&mut model, zero, x)).is_empty());
        assert!(bidegree(generator(0, 0).0, x.0).is_err());
        assert!(bidegree(generator(1, usize::MAX).0, x.0).is_err());
        assert!(obstruction(&mut model, x, (x.0, &[1])).is_err());
    }
}
