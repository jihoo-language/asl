//! Cup products in the finite Singer Hochschild complexes and their rank pages.

use super::{check_storage, check_support, degree_error, page, word_cells, Grade, Space, Tensor};
use crate::cobar::{self, Word};
use crate::error::{Error, Result};
use crate::model::Model;

type Input<'a> = (Grade, &'a [usize]);
type PageInput<'a> = (page::Grade, &'a [usize]);

pub(crate) fn grade(left: Grade, right: Grade) -> Result<Grade> {
    if (left.rank, left.stem) != (right.rank, right.stem) {
        return Err(Error::plain(
            "Singer cup requires a common Hochschild window",
        ));
    }
    let shift = left
        .shift
        .checked_add(right.shift)
        .ok_or_else(degree_error)?;
    let arity = left
        .arity
        .checked_add(right.arity)
        .ok_or_else(degree_error)?;
    Ok(Grade {
        shift,
        arity,
        ..left
    })
}

pub(crate) fn page_grade(left: page::Grade, right: page::Grade) -> Result<page::Grade> {
    if left.r != right.r {
        return Err(Error::plain(
            "singerHochPageCup requires the same page index",
        ));
    }
    let chain = grade(left.chain, right.chain)?;
    let p = left
        .p
        .checked_add(right.p)
        .ok_or_else(|| Error::plain("Singer Hochschild cup filtration is out of range"))?;
    Ok(page::Grade { chain, p, ..left })
}

pub(crate) fn cochain(model: &mut Model, left: Input<'_>, right: Input<'_>) -> Result<Vec<usize>> {
    cochain_with_retained(model, left, right, 0)
}

pub(crate) fn cochain_with_retained(
    model: &mut Model,
    (left, a): Input<'_>,
    (right, b): Input<'_>,
    external: usize,
) -> Result<Vec<usize>> {
    let output = grade(left, right)?;
    let retained = external.saturating_add(a.len()).saturating_add(b.len());
    check_storage(retained)?;
    if a.is_empty() && b.is_empty() {
        return Ok(Vec::new());
    }
    let x = model.singer_hoch_space(left)?;
    let y = model.singer_hoch_space(right)?;
    check_support(model, a, x.len())?;
    check_support(model, b, y.len())?;
    if a.is_empty() || b.is_empty() || output.is_empty() {
        return Ok(Vec::new());
    }
    let target = model.singer_hoch_space(output)?;
    if target.len() == 0 {
        return Ok(Vec::new());
    }

    let mut retained = retained + x.storage();
    if right != left {
        retained += y.storage();
    }
    if output != left && output != right {
        retained += target.storage();
    }
    let retained = retained + 3 * output.arity;
    check_storage(retained)?;

    let (xs, x_cells) = blocks(model, &x, a, retained)?;
    let (ys, y_cells) = blocks(model, &y, b, retained + x_cells)?;
    let retained = retained + x_cells + y_cells;
    let mut letters = Vec::with_capacity(output.arity);
    let mut result = Vec::new();
    // Each target tensor has a unique split at the left arity. The
    // nested loop on the ordered nonzero blocks emits sorted coordinates.
    for a in &xs {
        let rank_room = output.rank - a.tensor.rank;
        let stem_room = output.stem - (a.tensor.internal - a.tensor.rank);
        for b in &ys {
            model.spend(1)?;
            if b.tensor.rank > rank_room || b.tensor.internal - b.tensor.rank > stem_room {
                continue;
            }
            model.spend(output.arity)?;
            letters.clear();
            letters.extend_from_slice(&a.tensor.letters);
            letters.extend_from_slice(&b.tensor.letters);
            let Some(tensor) = target.find(model, &letters)? else {
                // The target Ext group has dimension zero.
                continue;
            };
            let product = yoneda_support(model, a, b, tensor, retained + result.len())?;
            check_storage(retained + result.len() + 2 * product.len())?;
            model.spend(product.len())?;
            result.extend(product.into_iter().map(|i| tensor.offset + i));
        }
    }
    Ok(result)
}

struct Block<'a> {
    tensor: &'a Tensor,
    words: Vec<Word>,
    cells: usize,
}

fn blocks<'a>(
    model: &mut Model,
    space: &'a Space,
    mut support: &[usize],
    retained: usize,
) -> Result<(Vec<Block<'a>>, usize)> {
    let mut blocks = Vec::new();
    let mut cells = 0;
    let lookups = 2 + space.tensors().len().max(1).ilog2() as usize;
    while let Some(&start) = support.first() {
        let (tensor, _) = space
            .coordinate(start)
            .expect("validated Hochschild support");
        let end = support.partition_point(|&i| i < tensor.offset + tensor.dimension);
        let (indices, rest) = support.split_at(end);
        model.spend(lookups + support.len().ilog2() as usize + indices.len())?;
        check_storage(retained + cells + indices.len())?;
        let indices: Vec<_> = indices.iter().map(|&i| i - tensor.offset).collect();
        let words = model.adams(tensor.ty)?.representative(model, &indices)?;
        let size = word_cells(&words);
        cells += 5 + size;
        check_storage(retained + cells + indices.len())?;
        blocks.push(Block {
            tensor,
            words,
            cells: size,
        });
        support = rest;
    }
    Ok((blocks, cells))
}

fn yoneda_support(
    model: &mut Model,
    left: &Block<'_>,
    right: &Block<'_>,
    target: &Tensor,
    retained: usize,
) -> Result<Vec<usize>> {
    let size = left
        .cells
        .saturating_mul(right.words.len())
        .saturating_add(right.cells.saturating_mul(left.words.len()));
    check_storage(retained.saturating_add(size))?;
    let words = cobar::concat_temporary(model, &left.words, &right.words)?;
    let support = model.adams(target.ty)?.project(model, &words)?;
    check_storage(retained + word_cells(&words) + support.len())?;
    Ok(support)
}

pub(crate) fn cohomology(
    model: &mut Model,
    (left, a): Input<'_>,
    (right, b): Input<'_>,
) -> Result<Vec<usize>> {
    let output = grade(left, right)?;
    let a = model.singer_hoch_homology(left)?.representative(model, a)?;
    let b = model
        .singer_hoch_homology(right)?
        .representative(model, b)?;
    let product = cochain(model, (left, &a), (right, &b))?;
    if product.is_empty() {
        return Ok(product);
    }
    model.singer_hoch_homology(output)?.project(model, &product)
}

pub(crate) fn pages(
    model: &mut Model,
    (left, a): PageInput<'_>,
    (right, b): PageInput<'_>,
) -> Result<Vec<usize>> {
    let output = page_grade(left, right)?;
    let a = model.singer_hoch_page(left)?.representative(model, a)?;
    let b = model.singer_hoch_page(right)?.representative(model, b)?;
    let product = cochain(model, (left.chain, &a), (right.chain, &b))?;
    if product.is_empty() {
        return Ok(product);
    }
    model.singer_hoch_page(output)?.project(model, &product)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::xor;
    use crate::model::Value;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn chain(rank: usize, stem: usize, shift: usize, arity: usize) -> Grade {
        Grade {
            rank,
            stem,
            shift,
            arity,
        }
    }

    fn page_d(model: &mut Model, grade: page::Grade, support: &[usize]) -> Vec<usize> {
        let Value::Class(support) = success(page::differential(model, grade, support)) else {
            panic!("expected page coordinates");
        };
        support.to_vec()
    }

    #[test]
    fn cochains_are_associative_and_the_differential_is_a_derivation() {
        let mut model = Model::new();
        let a = chain(3, 0, 0, 1);
        let aa = success(grade(a, a));
        let da = success(model.singer_hoch_differential(a));
        let daa = success(model.singer_hoch_differential(aa));
        let product = success(cochain(&mut model, (a, &[1]), (a, &[0])));
        assert_eq!(product, [2]);
        let image = success(daa.apply(&mut model, &product));
        assert_eq!(image, [0]);
        let left = success(cochain(&mut model, (aa, &da.columns()[1]), (a, &[0])));
        let right = success(cochain(&mut model, (a, &[1]), (aa, &da.columns()[0])));
        assert_eq!(success(xor(&mut model, &left, &right)), image);

        let square = success(cochain(&mut model, (a, &[0]), (a, &[0])));
        let x = success(cochain(&mut model, (aa, &square), (a, &[0])));
        let y = success(cochain(&mut model, (a, &[0]), (aa, &square)));
        assert_eq!(x, [0]);
        assert_eq!(x, y);
    }

    #[test]
    fn genuine_cohomology_products_include_a_tertiary_factor() {
        let mut model = Model::new();
        let a = chain(3, 5, 0, 1);
        assert_eq!(success(cohomology(&mut model, (a, &[0]), (a, &[1]))), [0]);
        let a = chain(4, 2, 0, 1);
        let t = chain(4, 2, 1, 3);
        let space = success(model.singer_hoch_space(t));
        let differential = success(model.singer_hoch_differential(t));
        let tertiary = success(super::super::tertiary(&mut model, &space, &differential));
        let class = success(success(model.singer_hoch_homology(t)).project(&mut model, &tertiary));
        assert_eq!(class, [0]);
        assert_eq!(success(cohomology(&mut model, (a, &[0]), (t, &class))), [0]);
    }

    #[test]
    fn page_products_use_lifts_and_the_page_differential_is_a_derivation() {
        let mut model = Model::new();
        let b = page::Grade {
            chain: chain(3, 0, 0, 1),
            r: 0,
            p: 1,
        };
        let a = page::Grade { p: 2, ..b };
        let ab = success(page_grade(a, b));
        let prod = success(pages(&mut model, (a, &[0]), (b, &[0])));
        assert_eq!(prod, [1]);
        let image = page_d(&mut model, ab, &prod);
        assert_eq!(image, [0]);
        let da = page_d(&mut model, a, &[0]);
        let db = page_d(&mut model, b, &[0]);
        let left = success(pages(
            &mut model,
            (success(a.differential()), &da),
            (b, &[0]),
        ));
        let right = success(pages(
            &mut model,
            (a, &[0]),
            (success(b.differential()), &db),
        ));
        assert_eq!(success(xor(&mut model, &left, &right)), image);

        let a = page::Grade {
            chain: chain(3, 5, 0, 1),
            r: 2,
            p: 1,
        };
        let input = success(model.singer_hoch_page(a));
        let left = success(input.project(&mut model, &[0, 2]));
        let right = success(input.project(&mut model, &[0, 5]));
        let target = success(model.singer_hoch_page(success(page_grade(a, a))));
        let expected = success(target.project(&mut model, &[0, 3, 6]));
        assert!(!expected.is_empty());
        assert_eq!(
            success(pages(&mut model, (a, &left), (a, &right))),
            expected
        );
    }

    #[test]
    fn units_truncation_and_grade_checks() {
        let mut model = Model::new();
        let u = chain(0, 0, 0, 0);
        assert_eq!(success(cochain(&mut model, (u, &[0]), (u, &[0]))), [0]);
        assert_eq!(success(cohomology(&mut model, (u, &[0]), (u, &[0]))), [0]);
        let f = chain(1, 0, 0, 1);
        let unit = chain(1, 0, 0, 0);
        assert_eq!(success(cochain(&mut model, (unit, &[0]), (f, &[0]))), [0]);
        assert_eq!(
            success(cohomology(&mut model, (f, &[0]), (unit, &[0]))),
            [0]
        );
        assert!(success(cochain(&mut model, (f, &[0]), (f, &[0]))).is_empty());
        assert!(cochain(&mut model, (f, &[1]), (f, &[])).is_err());
        assert!(cochain_with_retained(&mut model, (f, &[]), (f, &[]), usize::MAX).is_err());
        assert!(grade(unit, u).is_err());
        assert!(grade(
            Grade {
                arity: usize::MAX,
                ..f
            },
            f
        )
        .is_err());
        assert!(grade(
            Grade {
                shift: usize::MAX,
                ..f
            },
            Grade { shift: 1, ..f }
        )
        .is_err());
        let p = page::Grade {
            chain: f,
            r: 2,
            p: 1,
        };
        assert!(page_grade(p, page::Grade { r: 1, ..p }).is_err());
        assert!(page_grade(p, page::Grade { p: usize::MAX, ..p }).is_err());
    }
}
