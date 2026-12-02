//! Signed tensor products and the symmetry and associativity maps of the DG category.

use std::rc::Rc;

use super::super::external::Product;
use super::{compose_retained, identity, Accumulators, Cochain, Grade, Hom};
use crate::elementary_cochains::{check_storage, Support};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_qp_quad::Wide;

#[derive(Clone, Copy)]
pub(crate) struct NamedProduct<'a> {
    pub(crate) name: &'a str,
    pub(crate) factors: &'a [Rc<str>; 2],
    pub(crate) object: &'a Product,
}

type Arrow<'a> = (Hom<'a>, &'a Cochain);

pub(crate) fn tensor_grade(
    [source, target]: [NamedProduct<'_>; 2],
    arrows: [&Grade; 2],
) -> Result<Grade> {
    for (index, grade) in arrows.iter().enumerate() {
        if grade.source != source.factors[index] || grade.target != target.factors[index] {
            return Err(invalid(
                "map endpoints must be the two ordered factors of the declared products",
            ));
        }
        if source.object.factors()[index].indices() != target.object.factors()[index].indices() {
            return Err(invalid("source and target have incompatible labeled axes"));
        }
    }
    let [left, right] = arrows;
    let degree = left
        .degree
        .checked_add(right.degree)
        .ok_or_else(|| invalid("total morphism degree overflow"))?;
    let twist = source.object.axes().inflate(left.twist, right.twist)?;
    if source.object.axes().indices() != target.object.axes().indices()
        || twist != target.object.axes().inflate(left.twist, right.twist)?
    {
        return Err(invalid("source and target have incompatible labeled axes"));
    }
    Ok(Grade {
        source: source.name.into(),
        target: target.name.into(),
        degree,
        twist,
    })
}

pub(crate) fn tensor(
    model: &mut Model,
    [source, target]: [NamedProduct<'_>; 2],
    [left, right]: [Arrow<'_>; 2],
) -> Result<(Grade, Cochain)> {
    let grade = tensor_grade([source, target], [left.0.grade(), right.0.grade()])?;
    for (index, (hom, _)) in [left, right].into_iter().enumerate() {
        if !std::ptr::eq(hom.source, source.object.factors()[index].as_ref())
            || !std::ptr::eq(hom.target, target.object.factors()[index].as_ref())
        {
            return Err(invalid(
                "map endpoints must be the same declared factor objects",
            ));
        }
    }
    let result = Hom::new(source.object.target(), target.object.target(), &grade)?;
    let retained = left.0.pair_cells()
        + right.0.pair_cells()
        + result.pair_cells()
        + source.object.cells()
        + target.object.cells()
        + left.1.cells()
        + right.1.cells()
        + 8 * (left.1.slots.len() + right.1.slots.len());
    let mut output = Accumulators::new(retained)?;
    let f = left.0.active(model, left.1)?;
    let g = right.0.active(model, right.1)?;
    let axes = source.object.axes();
    for a in &f {
        let source_shift = left.0.source.summands()[a.column].0;
        let odd_source = odd(right.0.grade().degree) && source_shift & 1 != 0;
        for b in &g {
            model.spend(1)?;
            let row = target.object.slot(a.row, b.row)?;
            let column = source.object.slot(a.column, b.column)?;
            let expected = result.required_entry(row, column)?;
            if a.grade.degree.checked_add(b.grade.degree) != Some(expected.degree)
                || axes.inflate(a.grade.twist, b.grade.twist)? != expected.twist
            {
                return Err(invalid(
                    "a tensor entry has an incompatible intrinsic grade",
                ));
            }
            let right_shift = right.0.target.summands()[b.row].0;
            output.update(result.slot(row, column)?, |sum| {
                for (u, x) in a.terms.iter() {
                    for (v, y) in b.terms.iter() {
                        model.spend(10 + expected.width())?;
                        let (powers, odd_shuffle_shift) =
                            axes.product_term(u, v, right_shift & 1 != 0)?;
                        let coefficient = Wide::<10>::product(*x, *y);
                        sum.insert(
                            model,
                            powers,
                            if odd_source ^ odd_shuffle_shift {
                                coefficient.negate()
                            } else {
                                coefficient
                            },
                        )?;
                    }
                }
                Ok(())
            })?;
        }
    }
    Ok((grade, output.finish(model)?))
}

pub(crate) fn braid(
    model: &mut Model,
    [source, target]: [NamedProduct<'_>; 2],
) -> Result<(Grade, Cochain)> {
    let [left, right] = source.object.factors();
    let [reverse_right, reverse_left] = target.object.factors();
    if source.factors[0] != target.factors[1]
        || source.factors[1] != target.factors[0]
        || !Rc::ptr_eq(left, reverse_left)
        || !Rc::ptr_eq(right, reverse_right)
    {
        return Err(invalid(
            "braid requires the same declared factors in reverse order",
        ));
    }
    let mut slots = Vec::with_capacity(source.object.target().summands().len());
    for (i, &(s, _)) in left.summands().iter().enumerate() {
        for (j, &(t, _)) in right.summands().iter().enumerate() {
            let from = source.object.slot(i, j)?;
            let to = target.object.slot(j, i)?;
            slots.push((from, to, s & t & 1 != 0));
        }
    }
    permutation(model, [source, target], slots, false)
}

pub(crate) fn associate(
    model: &mut Model,
    [left, right]: [NamedProduct<'_>; 2],
    [ab, bc]: [NamedProduct<'_>; 2],
    inverse: bool,
) -> Result<(Grade, Cochain)> {
    let [left_ab, left_c] = left.object.factors();
    let [right_a, right_bc] = right.object.factors();
    let [a, b] = ab.object.factors();
    let [other_b, c] = bc.object.factors();
    if left.factors[0].as_ref() != ab.name
        || left.factors[1] != bc.factors[1]
        || right.factors[0] != ab.factors[0]
        || right.factors[1].as_ref() != bc.name
        || ab.factors[1] != bc.factors[0]
        || !Rc::ptr_eq(left_ab, ab.object.target())
        || !Rc::ptr_eq(right_bc, bc.object.target())
        || !Rc::ptr_eq(left_c, c)
        || !Rc::ptr_eq(right_a, a)
        || !Rc::ptr_eq(b, other_b)
    {
        return Err(invalid(
            "associator requires (A ⊠ B) ⊠ C and A ⊠ (B ⊠ C) with the same declared factors",
        ));
    }

    let mut slots = Vec::with_capacity(left.object.target().summands().len());
    for i in 0..a.summands().len() {
        for j in 0..b.summands().len() {
            for k in 0..c.summands().len() {
                let from = left.object.slot(ab.object.slot(i, j)?, k)?;
                let to = right.object.slot(i, bc.object.slot(j, k)?)?;
                slots.push((from, to, false));
            }
        }
    }
    permutation(model, [left, right], slots, inverse)
}

fn permutation(
    model: &mut Model,
    [source, target]: [NamedProduct<'_>; 2],
    slots: Vec<(usize, usize, bool)>,
    inverse: bool,
) -> Result<(Grade, Cochain)> {
    let grade = |source: &str, target: &str| Grade {
        source: source.into(),
        target: target.into(),
        degree: 0,
        twist: 0,
    };
    let [source_name, target_name] = [source.name, target.name];
    let forward_grade = grade(source_name, target_name);
    let reverse_grade = grade(target_name, source_name);
    let source = source.object.target();
    let target = target.object.target();
    let forward = Hom::new(source, target, &forward_grade)?;
    let reverse = Hom::new(target, source, &reverse_grade)?;
    let width = source.indices().len();
    let retained = forward.pair_cells() + (16 + 2 * width) * slots.len();
    check_storage(retained)?;
    model.spend(1 + width + slots.len() * (2 + slots.len().max(1).ilog2() as usize))?;
    let plus: Support = [(vec![0; width].into(), 1)].into();
    let minus: Support = [(vec![0; width].into(), -1)].into();
    let mut matrix = Cochain::default();
    let mut back = Cochain::default();
    for (from, to, negative) in slots {
        let bidegree = forward.required_entry(to, from)?;
        if bidegree.degree != 0 || bidegree.twist != 0 {
            return Err(invalid(
                "permutation changes the shift or character of a summand",
            ));
        }
        let unit = if negative { &minus } else { &plus };
        matrix.slots.push((forward.slot(to, from)?, unit.clone()));
        back.slots.push((reverse.slot(from, to)?, unit.clone()));
    }
    matrix.slots.sort_by_key(|entry| entry.0);
    back.slots.sort_by_key(|entry| entry.0);
    let retained = forward.pair_cells() + matrix.cells() + back.cells();
    for (map, value) in [(forward, &matrix), (reverse, &back)] {
        if !map
            .differential_retained(model, value, retained)?
            .slots
            .is_empty()
        {
            return Err(invalid("signed permutation is not closed"));
        }
    }
    for (first, second, object) in [
        ((forward, &matrix), (reverse, &back), source),
        ((reverse, &back), (forward, &matrix), target),
    ] {
        let unit = identity(model, object)?;
        if compose_retained(model, first, second, retained + unit.cells())? != unit {
            return Err(invalid("signed permutation failed its inverse identity"));
        }
    }
    Ok(if inverse {
        (reverse_grade, back)
    } else {
        (forward_grade, matrix)
    })
}

fn odd(degree: i128) -> bool {
    degree & 1 != 0
}

fn invalid(message: &str) -> Error {
    Error::plain(format!("twisted external morphisms: {message}"))
}
