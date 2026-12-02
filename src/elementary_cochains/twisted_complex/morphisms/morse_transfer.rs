//! Signed higher compression along checked Morse contractions.

use super::morse::{accumulate_matrix, Morse};
use super::{check_storage, compose_retained, Accumulators, Cochain, Grade, Hom, Twist};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_qp_quad::Wide;

pub(crate) const MAX_ARITY: usize = 16;
pub(crate) type Arrow<'a> = (Hom<'a>, &'a Cochain);

fn error(message: &str) -> Error {
    Error::plain(format!("twisted Morse transfer {message}"))
}

pub(crate) fn grade<'a>(
    reductions: &[&Morse],
    input: impl ExactSizeIterator<Item = &'a Grade>,
) -> Result<Grade> {
    let arity = input.len();
    if arity == 0 || arity > MAX_ARITY {
        return Err(error("requires between 1 and 16 matrix operands"));
    }
    if reductions.len() != arity + 1 {
        return Err(error(
            "requires one reduction at each endpoint and each junction",
        ));
    }
    let mut degree = Wide::<5>::from_i128(1 - arity as i128);
    let mut twist = 0;
    for (pair, grade) in reductions.windows(2).zip(input) {
        if grade.source != pair[0].projection().0.source
            || grade.target != pair[1].projection().0.source
        {
            return Err(error(
                "requires matrices between the declared original objects in order",
            ));
        }
        degree = degree.add(Wide::from_i128(grade.degree))?;
        twist ^= grade.twist;
    }
    let last = reductions[arity];
    let output = Grade {
        source: reductions[0].name().clone(),
        target: last.name().clone(),
        degree: degree
            .signed()
            .ok_or_else(|| error("degree is out of range"))?,
        twist,
    };
    Hom::new(reductions[0].object(), last.object(), &output)?;
    Ok(output)
}

fn workspace(model: &mut Model, reductions: &[&Morse], arrows: &[Arrow<'_>]) -> Result<usize> {
    model.spend(1 + reductions.len() * reductions.len())?;
    let mut cells =
        5 * reductions.len() + arrows.iter().map(|(_, value)| value.cells()).sum::<usize>();
    for (i, &reduction) in reductions.iter().enumerate() {
        if !reductions[..i]
            .iter()
            .any(|&seen| std::ptr::eq(seen, reduction))
        {
            cells += reduction.metadata_cells();
        }
    }
    check_storage(cells)?;
    Ok(cells)
}

struct Image<'a> {
    source: &'a Twist,
    target: &'a Twist,
    grade: Grade,
    value: Cochain,
}

impl<'a> Image<'a> {
    fn hom(&self) -> Result<Hom<'_>> {
        Hom::new(self.source, self.target, &self.grade)
    }

    fn append(self, model: &mut Model, step: Arrow<'a>, retained: usize) -> Result<Self> {
        Ok(Self {
            source: self.source,
            target: step.0.target,
            grade: self.grade.compose(step.0.grade())?,
            value: compose_retained(model, (self.hom()?, &self.value), step, retained)?,
        })
    }
}

fn contains_zero(
    model: &mut Model,
    reductions: &[&Morse],
    arrows: &[Arrow<'_>],
    retained: usize,
) -> Result<bool> {
    let zero = arrows.iter().any(|(_, matrix)| matrix.slots.is_empty());
    for (pair, (hom, matrix)) in reductions.windows(2).zip(arrows) {
        if !std::ptr::eq(hom.source, pair[0].source().as_ref())
            || !std::ptr::eq(hom.target, pair[1].source().as_ref())
        {
            return Err(error("requires the same declared original objects"));
        }
        if zero {
            check_storage(retained + 8 * matrix.slots.len())?;
            hom.active(model, matrix)?;
        }
    }
    Ok(zero)
}

fn transfer_image<'a>(
    model: &mut Model,
    reductions: &[&'a Morse],
    arrows: &[Arrow<'a>],
    retained: usize,
) -> Result<Image<'a>> {
    let expected = grade(reductions, arrows.iter().map(|(hom, _)| hom.grade()))?;
    let first = reductions[0];
    let last = reductions[arrows.len()];
    if contains_zero(model, reductions, arrows, retained)? {
        return Ok(Image {
            source: first.object(),
            target: last.object(),
            grade: expected,
            value: Cochain::default(),
        });
    }
    let (i_grade, inclusion) = first.inclusion();
    let mut path = Image {
        source: first.object(),
        target: first.source(),
        grade: i_grade.clone(),
        value: inclusion.clone(),
    };
    for (at, &(arrow, value)) in arrows.iter().enumerate() {
        if at != 0 {
            let middle = reductions[at];
            let (h_grade, h) = middle.homotopy();
            path = path.append(
                model,
                (Hom::new(middle.source(), middle.source(), h_grade)?, h),
                retained,
            )?;
        }
        path = path.append(model, (arrow, value), retained)?;
    }
    let (p_grade, projection) = last.projection();
    path = path.append(
        model,
        (Hom::new(last.source(), last.object(), p_grade)?, projection),
        retained,
    )?;
    if path.grade != expected {
        return Err(error("failed to verify the composition grade"));
    }
    Ok(path)
}

pub(crate) fn transfer(
    model: &mut Model,
    reductions: &[&Morse],
    arrows: &[Arrow<'_>],
) -> Result<Cochain> {
    grade(reductions, arrows.iter().map(|(hom, _)| hom.grade()))?;
    let retained = workspace(model, reductions, arrows)?;
    Ok(transfer_image(model, reductions, arrows, retained)?.value)
}

fn add_matrix(
    model: &mut Model,
    sums: &mut Accumulators,
    expected: &Grade,
    actual: &Grade,
    matrix: &Cochain,
    negative: bool,
) -> Result<()> {
    if expected != actual {
        return Err(error("encountered a coherence term of the wrong grade"));
    }
    check_storage(sums.retained + sums.cells + matrix.cells())?;
    sums.retained += matrix.cells();
    accumulate_matrix(model, sums, matrix, negative)?;
    sums.retained -= matrix.cells();
    Ok(())
}

// The exponent of each sign can be calculated modulo two without summing
// potentially large signed degrees.
fn suffix_parities(arrows: &[Arrow<'_>]) -> Vec<bool> {
    let mut suffix = vec![false; arrows.len() + 1];
    for i in (0..arrows.len()).rev() {
        suffix[i] = suffix[i + 1] ^ (arrows[i].0.grade().degree & 1 != 0);
    }
    suffix
}

fn add_cut(
    model: &mut Model,
    reductions: &[&Morse],
    arrows: &[Arrow<'_>],
    at: usize,
    result: &mut Accumulators,
    expected: &Grade,
    negative: bool,
) -> Result<()> {
    let (first, second) = (arrows[at - 1], arrows[at]);
    let paired_degree = first.0.grade().compose(second.0.grade())?;
    let paired_value = compose_retained(model, first, second, result.retained + result.cells)?;
    let paired = (
        Hom::new(first.0.source, second.0.target, &paired_degree)?,
        &paired_value,
    );
    let mut collapsed_reductions = reductions.to_vec();
    collapsed_reductions.remove(at);
    let mut collapsed_arrows = arrows.to_vec();
    collapsed_arrows[at - 1] = paired;
    collapsed_arrows.remove(at);
    let collapsed = transfer_image(
        model,
        &collapsed_reductions,
        &collapsed_arrows,
        result.retained + result.cells + paired_value.cells(),
    )?;
    add_matrix(
        model,
        result,
        expected,
        &collapsed.grade,
        &collapsed.value,
        negative,
    )?;
    drop(collapsed);
    drop(paired_value);

    let prefix = transfer_image(
        model,
        &reductions[..=at],
        &arrows[..at],
        result.retained + result.cells,
    )?;
    let suffix = transfer_image(
        model,
        &reductions[at..],
        &arrows[at..],
        result.retained + result.cells + prefix.value.cells(),
    )?;
    let product_grade = prefix.grade.compose(&suffix.grade)?;
    let product = compose_retained(
        model,
        (prefix.hom()?, &prefix.value),
        (suffix.hom()?, &suffix.value),
        result.retained + result.cells,
    )?;
    drop(prefix);
    drop(suffix);
    add_matrix(model, result, expected, &product_grade, &product, !negative)
}

pub(crate) fn coherence(
    model: &mut Model,
    reductions: &[&Morse],
    arrows: &[Arrow<'_>],
) -> Result<Cochain> {
    let output = grade(reductions, arrows.iter().map(|(hom, _)| hom.grade()))?;
    let expected = output.next()?;
    let retained = workspace(model, reductions, arrows)?;
    let transfer = transfer_image(model, reductions, arrows, retained)?;
    let lhs = transfer
        .hom()?
        .differential_retained(model, &transfer.value, retained)?;
    drop(transfer);
    // Each term on the right contains this zero factor, its differential,
    // or a composition with it. This also handles extreme zero grades
    // without constructing an unrepresentable intermediate grade.
    if arrows.iter().any(|(_, matrix)| matrix.slots.is_empty()) {
        if lhs != Cochain::default() {
            return Err(error("failed to verify the signed coherence identity"));
        }
        return Ok(lhs);
    }
    let mut rhs = Accumulators::new(retained + lhs.cells())?;
    let arity = arrows.len();
    let suffix = suffix_parities(arrows);
    for (i, &(hom, matrix)) in arrows.iter().enumerate() {
        let differential_grade = hom.grade().next()?;
        let delta = hom.differential_retained(model, matrix, rhs.retained + rhs.cells)?;
        if delta.slots.is_empty() {
            continue;
        }
        let mut modified = arrows.to_vec();
        modified[i] = (
            Hom::new(hom.source, hom.target, &differential_grade)?,
            &delta,
        );
        let image = transfer_image(
            model,
            reductions,
            &modified,
            rhs.retained + rhs.cells + delta.cells(),
        )?;
        let negative = suffix[i + 1] ^ !(arity - i - 1).is_multiple_of(2);
        add_matrix(
            model,
            &mut rhs,
            &expected,
            &image.grade,
            &image.value,
            negative,
        )?;
    }
    for (at, &suffix_parity) in suffix.iter().enumerate().take(arity).skip(1) {
        let negative = suffix_parity ^ !(arity - at - 1).is_multiple_of(2);
        add_cut(model, reductions, arrows, at, &mut rhs, &expected, negative)?;
    }
    let rhs = rhs.finish(model)?;
    if lhs != rhs {
        return Err(error("failed to verify the signed coherence identity"));
    }
    Ok(rhs)
}

#[cfg(test)]
mod tests {
    use std::rc::Rc;

    use super::*;
    use crate::elementary_cochains::{self as eab, twisted_complex::Entry};

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn fixture(
        model: &mut Model,
        original: &str,
        reduced: &str,
        width: usize,
        shift: usize,
    ) -> Morse {
        let indices = (0..width).collect::<Vec<_>>().into();
        let grade = ok(eab::Grade::new(indices, 0, 0));
        let entries = [(0, 1, 6), (2, 3, 1)]
            .into_iter()
            .map(|(row, column, coefficient)| Entry {
                row,
                column,
                grade: grade.clone(),
                cochain: ok(eab::literal(model, &grade, vec![0; width], coefficient)),
            })
            .collect();
        // In this order the two pairs are (b,a) and (d,c).
        let summands = vec![(shift + 1, 0), (shift, 0), (shift + 1, 0), (shift, 0)];
        let source = Rc::new(ok(Twist::new(model, grade.indices, summands, entries)));
        ok(Morse::build(
            model,
            reduced.into(),
            original.into(),
            source,
            &[(2, 3)],
        ))
    }

    fn arrow_grade(source: &Morse, target: &Morse, degree: i128, twist: usize) -> Grade {
        Grade {
            source: source.projection().0.source.clone(),
            target: target.projection().0.source.clone(),
            degree,
            twist,
        }
    }

    fn matrix(model: &mut Model, hom: Hom<'_>, entries: &[(usize, usize, i128)]) -> Cochain {
        entries
            .iter()
            .fold(Cochain::default(), |result, &(row, col, coefficient)| {
                let grade = ok(hom.required_entry(row, col));
                let support = ok(eab::literal(
                    model,
                    &grade,
                    vec![0; grade.indices.len()],
                    coefficient,
                ));
                let entry = ok(hom.in_entry(model, row, col, &grade, support));
                ok(result.add(model, &entry))
            })
    }

    fn f(model: &mut Model, hom: Hom<'_>) -> Cochain {
        matrix(model, hom, &[(3, 1, 6), (2, 0, 1)])
    }

    fn g(model: &mut Model, hom: Hom<'_>) -> Cochain {
        matrix(model, hom, &[(1, 3, 1), (0, 2, 6)])
    }

    fn reduced_arrow<'a>(source: &'a Morse, target: &'a Morse, grade: &'a Grade) -> Hom<'a> {
        ok(Hom::new(source.object(), target.object(), grade))
    }

    #[test]
    fn arities_two_through_eight_have_the_same_nonzero_primitive() {
        let mut model = Model::new();
        let m = fixture(&mut model, "X", "R", 0, 0);
        let even_grade = arrow_grade(&m, &m, 0, 0);
        let odd_grade = arrow_grade(&m, &m, 1, 0);
        let even = ok(Hom::new(m.source(), m.source(), &even_grade));
        let odd = ok(Hom::new(m.source(), m.source(), &odd_grade));
        let f = f(&mut model, even);
        let g = g(&mut model, even);
        let s = matrix(&mut model, odd, &[(2, 3, 1)]);
        assert_eq!(
            ok(transfer(&mut model, &[&m, &m], &[(even, &f)])),
            Cochain::default()
        );
        assert_eq!(
            ok(transfer(&mut model, &[&m, &m], &[(even, &g)])),
            Cochain::default()
        );
        for middle in 0..=6 {
            model.reset_work();
            let mut arrows = vec![(even, &f)];
            arrows.extend(std::iter::repeat_n((odd, &s), middle));
            arrows.push((even, &g));
            let reductions = vec![&m; arrows.len() + 1];
            let grade = ok(grade(&reductions, arrows.iter().map(|(h, _)| h.grade())));
            assert_eq!(grade.degree, -1);
            let expected = matrix(&mut model, reduced_arrow(&m, &m, &grade), &[(1, 0, 1)]);
            let image = ok(transfer(&mut model, &reductions, &arrows));
            assert_eq!(image, expected);
            let next = ok(grade.next());
            let reduced = reduced_arrow(&m, &m, &next);
            let derivation = ok(coherence(&mut model, &reductions, &arrows));
            assert_eq!(
                derivation,
                matrix(&mut model, reduced, &[(0, 0, 6), (1, 1, 6)])
            );
            if middle == 1 {
                for at in 1..3 {
                    let mut component = ok(Accumulators::new(0));
                    ok(add_cut(
                        &mut model,
                        &reductions,
                        &arrows,
                        at,
                        &mut component,
                        &next,
                        false,
                    ));
                    let cut = ok(component.finish(&mut model));
                    let slot = 2 - at;
                    assert_eq!(cut, matrix(&mut model, reduced, &[(slot, slot, 6)]));
                }
            }
        }
    }

    #[test]
    fn signed_nonclosed_maps_between_different_shifts_use_both_differential_terms() {
        let mut model = Model::new();
        let base = fixture(&mut model, "X", "R", 0, 0);
        let shifted = fixture(&mut model, "Y", "S", 0, 1);
        let f_grade = arrow_grade(&base, &shifted, 1, 0);
        let g_grade = arrow_grade(&shifted, &base, -1, 0);
        let f_hom = ok(Hom::new(base.source(), shifted.source(), &f_grade));
        let g_hom = ok(Hom::new(shifted.source(), base.source(), &g_grade));
        let f = f(&mut model, f_hom);
        let g = g(&mut model, g_hom);
        let df = ok(f_hom.differential(&mut model, &f));
        let dg = ok(g_hom.differential(&mut model, &g));
        assert_eq!(
            df,
            matrix(
                &mut model,
                ok(Hom::new(
                    base.source(),
                    shifted.source(),
                    &ok(f_grade.next())
                )),
                &[(2, 1, 12)]
            )
        );
        assert_eq!(
            dg,
            matrix(
                &mut model,
                ok(Hom::new(
                    shifted.source(),
                    base.source(),
                    &ok(g_grade.next())
                )),
                &[(0, 3, 12)]
            )
        );
        let reductions = [&base, &shifted, &base];
        let arrows = [(f_hom, &f), (g_hom, &g)];
        let grade = ok(grade(
            &reductions,
            arrows.iter().map(|(hom, _)| hom.grade()),
        ));
        assert_eq!(grade.degree, -1);
        assert_eq!(
            ok(transfer(&mut model, &reductions, &arrows)),
            matrix(
                &mut model,
                reduced_arrow(&base, &base, &grade),
                &[(1, 0, 1)]
            )
        );
        let next = ok(grade.next());
        let output = reduced_arrow(&base, &base, &next);
        assert_eq!(
            ok(coherence(&mut model, &reductions, &arrows)),
            matrix(&mut model, output, &[(0, 0, 6), (1, 1, 6)])
        );
        let mut term = ok(Accumulators::new(0));
        ok(add_cut(
            &mut model,
            &reductions,
            &arrows,
            1,
            &mut term,
            &next,
            true,
        ));
        assert_eq!(
            ok(term.finish(&mut model)),
            matrix(&mut model, output, &[(0, 0, -6), (1, 1, -6)])
        );
    }

    #[test]
    fn twists_propagate_and_the_signed_coefficient_system_appears_in_coherence() {
        let mut model = Model::new();
        let m = fixture(&mut model, "X", "R", 1, 0);
        let a = arrow_grade(&m, &m, 0, 1);
        let b = arrow_grade(&m, &m, 0, 0);
        let a_hom = ok(Hom::new(m.source(), m.source(), &a));
        let b_hom = ok(Hom::new(m.source(), m.source(), &b));
        let f = f(&mut model, a_hom);
        let g = g(&mut model, b_hom);
        let reductions = [&m, &m, &m];
        let arrows = [(a_hom, &f), (b_hom, &g)];
        let grade = ok(grade(
            &reductions,
            arrows.iter().map(|(hom, _)| hom.grade()),
        ));
        assert_eq!((grade.degree, grade.twist), (-1, 1));
        assert_eq!(
            ok(transfer(&mut model, &reductions, &arrows)),
            matrix(&mut model, reduced_arrow(&m, &m, &grade), &[(1, 0, 1)])
        );
        let derivative = ok(coherence(&mut model, &reductions, &arrows));
        let next = ok(grade.next());
        let output = reduced_arrow(&m, &m, &next);
        assert_eq!(
            ok(output.entry(&derivative, 0, 0)).as_ref(),
            &[(vec![0].into(), 6)]
        );
        assert_eq!(
            ok(output.entry(&derivative, 1, 0)).as_ref(),
            &[(vec![1].into(), 2)]
        );
    }

    #[test]
    fn strict_units_require_the_chosen_reduction_and_extreme_zeros_keep_their_type() {
        let mut model = Model::new();
        let m = fixture(&mut model, "X", "R", 0, 0);
        let even_grade = arrow_grade(&m, &m, 0, 0);
        let odd_grade = arrow_grade(&m, &m, 1, 0);
        let even = ok(Hom::new(m.source(), m.source(), &even_grade));
        let odd = ok(Hom::new(m.source(), m.source(), &odd_grade));
        let f = f(&mut model, even);
        let s = matrix(&mut model, odd, &[(0, 3, 1)]);
        let id = ok(super::super::identity(&mut model, m.source()));
        let reduced_id = ok(super::super::identity(&mut model, m.object()));
        assert_eq!(
            ok(transfer(&mut model, &[&m, &m], &[(even, &id)])),
            reduced_id
        );
        let nontrivial = [(even, &f), (odd, &s)];
        let nontrivial_grade = ok(grade(
            &[&m; 3],
            nontrivial.iter().map(|(hom, _)| hom.grade()),
        ));
        assert_eq!(
            ok(transfer(&mut model, &[&m; 3], &nontrivial)),
            matrix(
                &mut model,
                reduced_arrow(&m, &m, &nontrivial_grade),
                &[(0, 0, 1)]
            )
        );
        for i in 0..=2 {
            let mut arrows = nontrivial.to_vec();
            arrows.insert(i, (even, &id));
            let reductions = [&m; 4];
            assert_eq!(
                ok(grade(
                    &reductions,
                    arrows.iter().map(|(hom, _)| hom.grade())
                ))
                .degree,
                -1
            );
            assert_eq!(
                ok(transfer(&mut model, &reductions, &arrows)),
                Cochain::default()
            );
            assert_eq!(
                ok(coherence(&mut model, &reductions, &arrows)),
                Cochain::default()
            );
        }

        let smallest = matrix(&mut model, odd, &[(0, 3, i128::MIN)]);
        let cancelling = [(even, &f), (even, &id), (odd, &smallest)];
        assert_eq!(
            ok(coherence(&mut model, &[&m; 4], &cancelling)),
            Cochain::default()
        );

        let extreme = arrow_grade(&m, &m, i128::MIN, 0);
        let zero = Cochain::default();
        let huge_hom = ok(Hom::new(m.source(), m.source(), &extreme));
        let args = [(huge_hom, &zero), (odd, &s)];
        let shape = [&m; 3];
        assert_eq!(
            ok(grade(&shape, args.iter().map(|(hom, _)| hom.grade()))).degree,
            i128::MIN
        );
        assert_eq!(ok(transfer(&mut model, &shape, &args)), Cochain::default());
        assert_eq!(ok(coherence(&mut model, &shape, &args)), Cochain::default());
        assert!(transfer(&mut model, &shape, &[]).is_err());
        let unrelated = fixture(&mut model, "X", "Other", 0, 0);
        let rogue = ok(Hom::new(unrelated.source(), m.source(), &even_grade));
        assert!(transfer(&mut model, &[&m, &m], &[(rogue, &zero)]).is_err());
    }
}
