use std::rc::Rc;

use super::super::{check_storage, degree_error};
use super::{product, Domain, Grade};
use crate::adams::Adams;
use crate::cobar::{self, Word};
use crate::error::{Error, Result};
use crate::linear::Basis;
use crate::model::Model;

#[derive(Debug, Eq, PartialEq)]
pub(crate) struct Data {
    pub(crate) domain: usize,
    pub(crate) domain_decomposable: usize,
    pub(crate) domain_indecomposable: usize,
    pub(crate) target: usize,
    pub(crate) target_decomposable: usize,
    pub(crate) target_indecomposable: usize,
    pub(crate) image: usize,
    pub(crate) kernel: usize,
}

pub(crate) fn require_positive_rank(grade: Grade) -> Result<()> {
    grade.ext_bidegree()?;
    if grade.rank == 0 {
        return Err(Error::plain("Singer indecomposables require positive rank"));
    }
    Ok(())
}

pub(crate) fn normal(model: &mut Model, grade: Grade, support: &[usize]) -> Result<Vec<usize>> {
    require_positive_rank(grade)?;
    if support.is_empty() {
        return Ok(Vec::new());
    }
    reserve_splits(model, grade, 1)?;
    let domain = model.singer_domain(grade)?;
    domain.check_support(model, support)?;
    let decomposable = domain_products(model, grade, &domain, support.len())?;
    decomposable.reduce(model, support.to_vec())
}

pub(crate) fn data(model: &mut Model, grade: Grade) -> Result<Data> {
    require_positive_rank(grade)?;
    reserve_splits(model, grade, 2)?;
    let domain = model.singer_domain(grade)?;
    let target = ext(model, grade)?;
    let target_products = ext_products(model, grade, &target, domain.storage())?;
    let domain_products = domain_products(model, grade, &domain, target_products.cells())?;
    let retained = domain.storage() + domain_products.cells() + target_products.cells();

    // Each product is a sum of the echelon basis rows. Checking the transfer
    // on those rows certifies that it descends to the indecomposable quotient.
    for product in domain_products.vectors() {
        let words = domain.cobar(model, product)?;
        check_storage(retained + word_cells(&words))?;
        let class = target.project(model, &words)?;
        if !target_products.reduce(model, class)?.is_empty() {
            return Err(Error::plain(
                "Singer transfer sends a domain product outside the decomposable Ext span",
            ));
        }
    }

    model.spend(domain.dimension())?;
    let mut image = Basis::default();
    for index in 0..domain.dimension() {
        if domain_products.contains_pivot(index) {
            continue;
        }
        // Nonpivot coordinates give a basis of the domain quotient.
        let words = domain.cobar(model, &[index])?;
        check_storage(retained + image.cells() + word_cells(&words))?;
        let class = target.project(model, &words)?;
        let normal = target_products.reduce(model, class)?;
        insert(model, &mut image, normal, retained)?;
    }

    let domain_indecomposable = domain.dimension() - domain_products.rank();
    Ok(Data {
        domain: domain.dimension(),
        domain_decomposable: domain_products.rank(),
        domain_indecomposable,
        target: target.rank(),
        target_decomposable: target_products.rank(),
        target_indecomposable: target.rank() - target_products.rank(),
        image: image.rank(),
        kernel: domain_indecomposable - image.rank(),
    })
}

pub(crate) fn null_bidegree(left: Grade, right: Grade) -> Result<(usize, usize)> {
    primitive_bidegree(left.product(right)?)
}

pub(crate) fn product_null(
    model: &mut Model,
    (left_grade, a): (Grade, &[usize]),
    (right_grade, b): (Grade, &[usize]),
) -> Result<Vec<Word>> {
    let grade = left_grade.product(right_grade)?;
    primitive_bidegree(grade)?;
    let left = model.singer_domain(left_grade)?;
    let right = model.singer_domain(right_grade)?;
    if a.is_empty() || b.is_empty() {
        left.check_support(model, a)?;
        right.check_support(model, b)?;
        return Ok(Vec::new());
    }
    let target = model.singer_domain(grade)?;
    let support = product(model, (&left, a), (&right, b), &target)?;
    let transfer = target.cobar(model, &support)?;
    let cells = word_cells(&transfer);
    let a = left.cobar(model, a)?;
    check_storage(cells + word_cells(&a))?;
    let b = right.cobar(model, b)?;

    product_null_from_cobars(model, grade, &transfer, &a, &b)
}

// The inputs are the canonical transferred product and the two transferred
// factors. Callers with those supports already in hand can reuse them.
pub(crate) fn product_null_from_cobars(
    model: &mut Model,
    grade: Grade,
    transfer: &[Word],
    a: &[Word],
    b: &[Word],
) -> Result<Vec<Word>> {
    let primitive_grade = primitive_bidegree(grade)?;
    let cells = word_cells(transfer);
    let a_cells = word_cells(a);
    let b_cells = word_cells(b);
    let retained = cells + a_cells + b_cells;
    check_concat(retained, (a, a_cells), (b, b_cells))?;
    let concatenation = cobar::concat_temporary(model, a, b)?;
    check_storage(retained + cells + 2 * word_cells(&concatenation))?;
    let difference = cobar::add_support(model, transfer, &concatenation)?;
    drop(concatenation);
    if difference.is_empty() {
        return Ok(Vec::new());
    }

    let primitive = ext(model, grade)?
        .primitive(model, &difference)?
        .ok_or_else(|| Error::plain("Singer product representatives differ by a nonboundary"))?;
    check_storage(retained + 2 * (word_cells(&difference) + word_cells(&primitive)))?;
    for word in &primitive {
        model.spend(cobar::word_cells(word))?;
        if cobar::word_metadata(word)? != primitive_grade {
            return Err(Error::plain(
                "Singer product primitive has the wrong bidegree",
            ));
        }
    }
    let differential = cobar::differential_support(model, &primitive)?;
    if differential != difference {
        return Err(Error::plain(
            "Singer product primitive failed the cobar identity",
        ));
    }
    Ok(primitive)
}

fn primitive_bidegree(grade: Grade) -> Result<(usize, usize)> {
    let (rank, total) = grade.ext_bidegree()?;
    let length = rank
        .checked_sub(1)
        .ok_or_else(|| Error::plain("Singer product nullhomotopy requires positive total rank"))?;
    Ok((length, total))
}

fn domain_products(
    model: &mut Model,
    grade: Grade,
    target: &Domain,
    retained: usize,
) -> Result<Basis> {
    let mut basis = Basis::default();
    let retained = retained + target.storage();
    if target.dimension() == 0 {
        return Ok(basis);
    }
    for (left, right) in splits(grade) {
        let left = model.singer_domain(left)?;
        if left.dimension() == 0 {
            continue;
        }
        let right = model.singer_domain(right)?;
        if right.dimension() == 0 {
            continue;
        }
        reserve_pairs(model, left.dimension(), right.dimension())?;
        for i in 0..left.dimension() {
            for j in 0..right.dimension() {
                let coordinates = product(model, (&left, &[i]), (&right, &[j]), target)?;
                insert(model, &mut basis, coordinates, retained)?;
            }
        }
    }
    Ok(basis)
}

fn ext_products(model: &mut Model, grade: Grade, target: &Adams, retained: usize) -> Result<Basis> {
    let mut basis = Basis::default();
    if target.rank() == 0 {
        return Ok(basis);
    }
    // Enumerate the full Adams bases in each split independently of Singer's
    // image. As for Yoneda multiplication, concatenate representatives and
    // project the resulting closed cochain into the target Ext basis.
    for (left, right) in splits(grade) {
        let left = ext(model, left)?;
        if left.rank() == 0 {
            continue;
        }
        let right = ext(model, right)?;
        if right.rank() == 0 {
            continue;
        }
        reserve_pairs(model, left.rank(), right.rank())?;
        let mut right_cells = 4 * right.rank();
        check_storage(retained + basis.cells() + right_cells)?;
        let mut representatives = Vec::with_capacity(right.rank());
        for j in 0..right.rank() {
            let words = right.representative(model, &[j])?;
            let cells = word_cells(&words);
            right_cells += cells;
            check_storage(retained + basis.cells() + right_cells)?;
            representatives.push((words, cells));
        }
        for i in 0..left.rank() {
            let a = left.representative(model, &[i])?;
            let a_cells = word_cells(&a);
            for (b, b_cells) in &representatives {
                let live = retained + right_cells + basis.cells() + a_cells;
                check_concat(live, (&a, a_cells), (b, *b_cells))?;
                let words = cobar::concat_temporary(model, &a, b)?;
                let coordinates = target.project(model, &words)?;
                drop(words);
                insert(
                    model,
                    &mut basis,
                    coordinates,
                    retained + right_cells + a_cells,
                )?;
            }
        }
    }
    Ok(basis)
}

fn ext(model: &mut Model, grade: Grade) -> Result<Rc<Adams>> {
    let (s, t) = grade.ext_bidegree()?;
    let ty = model.ext_type(s, t)?;
    model.adams(ty)
}

fn splits(grade: Grade) -> impl Iterator<Item = (Grade, Grade)> {
    (1..grade.rank).flat_map(move |rank| {
        (0..=grade.degree).map(move |degree| {
            let left = Grade { rank, degree };
            let right = Grade {
                rank: grade.rank - rank,
                degree: grade.degree - degree,
            };
            (left, right)
        })
    })
}

fn reserve_splits(model: &mut Model, grade: Grade, passes: usize) -> Result<()> {
    let degrees = grade.degree.checked_add(1).ok_or_else(degree_error)?;
    let words = (grade.rank - 1)
        .checked_mul(degrees)
        .and_then(|count| count.checked_mul(passes))
        .ok_or_else(degree_error)?;
    model.spend(words)
}

fn reserve_pairs(model: &mut Model, left: usize, right: usize) -> Result<()> {
    model.spend(left.checked_mul(right).ok_or_else(degree_error)?)
}

fn insert(model: &mut Model, basis: &mut Basis, column: Vec<usize>, retained: usize) -> Result<()> {
    let live = retained + basis.cells();
    basis.insert_traced(model, column, Vec::new(), |_, row, _| {
        check_storage(live + 1 + row.len())
    })?;
    Ok(())
}

fn word_cells(words: &[Word]) -> usize {
    words.iter().map(cobar::word_cells).sum()
}

fn check_concat(
    retained: usize,
    (a, a_cells): (&[Word], usize),
    (b, b_cells): (&[Word], usize),
) -> Result<()> {
    let output = a_cells
        .saturating_mul(b.len())
        .saturating_add(b_cells.saturating_mul(a.len()));
    check_storage(retained.saturating_add(output))
}
