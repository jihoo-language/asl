//! Integral cohomology and the connecting map for multiplication by two.

use std::cmp::Ordering;
use std::rc::Rc;

use super::{basis, check_storage, differential_column, differential_with_retained, mod_two};
use super::{cells, scale, Grade, Support};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::integer_smith::tracked::{Adjacent, TrackedHomology};
use crate::integer_smith::{add_scaled, arithmetic, Vector};
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_poly::{self, steenrod_action, Monomial, Polynomial};

pub(crate) use crate::integer_smith::tracked::Class;

const GROUP: &str = "elementary abelian integral cohomology";

pub(crate) struct Group {
    grade: Grade,
    previous: Vec<Monomial>,
    current: Vec<Monomial>,
    homology: TrackedHomology,
}

impl Group {
    pub(crate) fn build(model: &mut Model, grade: &Grade) -> Result<Self> {
        Self::build_with_retained(model, grade, 0)
    }

    pub(crate) fn build_with_retained(
        model: &mut Model,
        grade: &Grade,
        mut retained: usize,
    ) -> Result<Self> {
        check_storage(retained)?;
        let width = grade.width();
        let mut layer = |degree, frame_cells| {
            let available = MAX_PIVOT_CELLS - retained;
            let basis = basis(model, width, degree, available / (width + 1 + frame_cells))?;
            retained += (width + 1) * basis.len();
            Ok(basis)
        };

        // These are whole consecutive degrees of a resolution, including
        // the outgoing differential on the requested degree.
        let next_grade = grade.next()?;
        let current = layer(grade.degree, 21)?;
        let next = layer(next_grade.degree, 3)?;
        let previous = match grade.degree.checked_sub(1) {
            Some(degree) => layer(degree, 12)?,
            None => Vec::new(),
        };

        let dimensions = [next.len(), current.len(), previous.len()];
        let homology =
            TrackedHomology::build(model, dimensions, retained, GROUP, |model, side, index| {
                let (source, target) = match side {
                    Adjacent::Outgoing => (&current, &next),
                    Adjacent::Incoming => (&previous, &current),
                };
                let mut column = Vector::new();
                differential_column(model, grade.twist, &source[index], |model, term, value| {
                    let row = index_of(model, target, &term)?;
                    column.insert(row, value);
                    Ok(())
                })?;
                Ok(column)
            })?;

        // For d/2, each periodic factor splits into two-term identity
        // complexes and (only for the trivial character) Z in degree zero.
        // The tensor differential d/2 is thus split exact away from the
        // untwisted ground class. Restoring d leaves factors of order two.
        let expected_free = usize::from(grade.degree == 0 && grade.twist == 0);
        if homology.free_rank() != expected_free || homology.torsion().iter().any(|&n| n != 2) {
            return Err(Error::plain(
                "elementary abelian Smith presentation has unexpected factors",
            ));
        }

        Ok(Self {
            grade: grade.clone(),
            previous,
            current,
            homology,
        })
    }

    pub(super) fn storage(&self) -> usize {
        self.homology.cells
    }

    pub(crate) fn free_rank(&self) -> usize {
        self.homology.free_rank()
    }

    pub(crate) fn torsion(&self) -> &[i128] {
        self.homology.torsion()
    }

    pub(crate) fn summary(&self) -> Result<String> {
        if 128 + 3 * self.torsion().len() > MAX_SHOWN_BYTES {
            return Err(Error::plain(
                "elementary abelian cohomology report exceeds the output limit",
            ));
        }
        Ok(format!(
            "free rank {}, torsion {:?}",
            self.free_rank(),
            self.torsion()
        ))
    }

    pub(crate) fn generator(&self, index: usize) -> Result<Class> {
        let free = self.free_rank();
        let dimension = free + self.torsion().len();
        if index >= dimension {
            return Err(Error::plain(format!(
                "elementary abelian cohomology generator {index} is outside 0..{dimension}"
            )));
        }
        let mut class = Class::default();
        if index < free {
            class.free.insert(index, 1);
        } else {
            class.torsion.insert(index - free, 1);
        }
        Ok(class)
    }

    pub(crate) fn project(&self, model: &mut Model, cochain: &[(Monomial, i128)]) -> Result<Class> {
        let coordinates = self.coordinates(model, cochain)?;
        self.homology.project(model, &coordinates)
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Support> {
        let coordinates = self.homology.representative(model, class)?;
        let support = self.cochain(model, &self.current, coordinates)?;
        let retained = self.homology.cells + class_cells(class);
        let d = differential_with_retained(model, &self.grade, &support, retained)?;
        if !d.is_empty() || self.project(model, &support)? != *class {
            return Err(Error::plain(
                "elementary abelian cohomology representative failed verification",
            ));
        }
        Ok(support)
    }

    pub(crate) fn primitive(
        &self,
        model: &mut Model,
        boundary: &[(Monomial, i128)],
    ) -> Result<Support> {
        let grade = previous_grade(&self.grade)?;
        let coordinates = self.coordinates(model, boundary)?;
        let primitive = self.homology.primitive(model, &coordinates)?;
        let primitive = self.cochain(model, &self.previous, primitive)?;
        let retained = self.homology.cells + cells(boundary);
        let d = differential_with_retained(model, &grade, &primitive, retained)?;
        if super::compare(model, &d, boundary)? != Ordering::Equal {
            return Err(Error::plain(
                "elementary abelian cohomology primitive failed verification",
            ));
        }
        Ok(primitive)
    }

    fn coordinates(&self, model: &mut Model, support: &[(Monomial, i128)]) -> Result<Vector> {
        check_storage(self.homology.cells + cells(support) + 6 * support.len())?;
        support
            .iter()
            .map(|(powers, coefficient)| {
                let index = index_of(model, &self.current, powers)?;
                Ok((index, *coefficient))
            })
            .collect()
    }

    fn cochain(
        &self,
        model: &mut Model,
        basis: &[Monomial],
        coordinates: Vector,
    ) -> Result<Support> {
        let size = (7 + self.grade.width()) * coordinates.len();
        check_storage(self.homology.cells + size)?;
        model.spend(size)?;
        Ok(coordinates
            .into_iter()
            .map(|(index, coefficient)| (basis[index].clone(), coefficient))
            .collect())
    }
}

fn index_of(model: &mut Model, basis: &[Monomial], powers: &[usize]) -> Result<usize> {
    model.spend((1 + powers.len()) * (1 + basis.len().max(1).ilog2() as usize))?;
    basis
        .binary_search_by(|term| term.as_ref().cmp(powers))
        .map_err(|_| {
            Error::plain(
                "elementary abelian cochain exponent vector is absent from its homogeneous basis",
            )
        })
}

pub(crate) fn previous_grade(grade: &Grade) -> Result<Grade> {
    let degree = grade
        .degree
        .checked_sub(1)
        .ok_or_else(|| Error::plain("eabZPrimitive requires positive cochain degree"))?;
    Ok(Grade {
        degree,
        ..grade.clone()
    })
}

pub(crate) fn class_cells(class: &Class) -> usize {
    1 + 6 * (class.free.len() + class.torsion.len())
}

pub(crate) fn persist(model: &mut Model, class: Class) -> Result<Rc<Class>> {
    let cells = class_cells(&class);
    check_storage(cells)?;
    model.allocate(cells)?;
    Ok(Rc::new(class))
}

pub(crate) fn compare(model: &mut Model, left: &Class, right: &Class) -> Result<Ordering> {
    model.spend(class_cells(left).min(class_cells(right)))?;
    // Native enumeration treats torsion support as a binary mask with Smith
    // index zero as the low bit. Use the same order in maps and product values.
    Ok(left
        .free
        .cmp(&right.free)
        .then_with(|| left.torsion.iter().rev().cmp(right.torsion.iter().rev())))
}

pub(crate) fn add(model: &mut Model, left: &Class, right: &Class) -> Result<Class> {
    check_storage(2 * (class_cells(left) + class_cells(right)))?;
    model.spend(class_cells(left) + class_cells(right))?;
    let mut free = left.free.clone();
    add_scaled(model, &mut free, &right.free, 1)?;
    let torsion_len = left.torsion.len() + right.torsion.len();
    let lookup = 1 + torsion_len.max(1).ilog2() as usize;
    model.spend(lookup * right.torsion.len())?;
    let mut torsion = left.torsion.clone();
    for &index in right.torsion.keys() {
        if torsion.remove(&index).is_none() {
            torsion.insert(index, 1);
        }
    }
    Ok(Class { free, torsion })
}

pub(crate) fn scale_class(model: &mut Model, input: &Class, factor: i128) -> Result<Class> {
    check_storage(2 * class_cells(input))?;
    model.spend(class_cells(input))?;
    if factor == 0 {
        return Ok(Class::default());
    }
    let free = input
        .free
        .iter()
        .map(|(&i, &value)| {
            let value = factor.checked_mul(value).ok_or_else(arithmetic)?;
            Ok((i, value))
        })
        .collect::<Result<_>>()?;
    let torsion = if factor & 1 != 0 {
        input.torsion.clone()
    } else {
        Vector::new()
    };
    Ok(Class { free, torsion })
}

pub(crate) fn bockstein(
    model: &mut Model,
    source: &Grade,
    polynomial: &[Monomial],
) -> Result<Support> {
    let target = source.next()?;
    let input_cells = rv_poly::cells(polynomial);
    let lift_cells = (3 + source.width()).saturating_mul(polynomial.len());
    check_storage(input_cells.saturating_add(lift_cells))?;
    model.spend(lift_cells)?;
    let lift: Support = polynomial.iter().map(|term| (term.clone(), 1)).collect();
    let d = differential_with_retained(model, source, &lift, input_cells)?;
    drop(lift);
    check_storage(input_cells + 2 * cells(&d))?;
    model.spend(cells(&d))?;
    let half: Support = d
        .iter()
        .map(|(term, coefficient)| {
            if coefficient & 1 != 0 {
                return Err(Error::plain(
                    "Bockstein differential of the 0/1 lift is not entrywise even",
                ));
            }
            Ok((term.clone(), coefficient / 2))
        })
        .collect::<Result<_>>()?;
    let retained = input_cells + cells(&half);
    check_storage(retained + 2 * cells(&d))?;
    let double = scale(model, &half, 2)?;
    if super::compare(model, &double, &d)? != Ordering::Equal {
        return Err(Error::plain(
            "integral Bockstein failed its doubling identity",
        ));
    }
    drop(double);
    drop(d);

    if !differential_with_retained(model, &target, &half, input_cells)?.is_empty() {
        return Err(Error::plain(
            "integral Bockstein failed the cocycle identity",
        ));
    }
    let square = steenrod_action::square(model, polynomial, 1)?;
    let width = source.width();
    let mask_cells = 1 + (1 + width) * source.twist.count_ones() as usize;
    check_storage(retained + rv_poly::cells(&square) + mask_cells)?;
    model.spend(mask_cells)?;
    let character: Polynomial = (0..width)
        .rev()
        .filter(|&axis| (source.twist >> axis) & 1 != 0)
        .map(|axis| {
            let mut powers = vec![0; width];
            powers[axis] = 1;
            powers.into()
        })
        .collect();
    let product = rv_poly::multiply(model, &character, polynomial)?;
    drop(character);
    let budget = retained + 2 * (rv_poly::cells(&square) + rv_poly::cells(&product));
    check_storage(budget)?;
    let expected = rv_poly::add(model, &square, &product)?;
    drop(square);
    drop(product);
    let max_reduced_cells = 1 + (width + 1) * half.len();
    check_storage(retained + rv_poly::cells(&expected) + max_reduced_cells)?;
    let reduced = mod_two(model, &half)?;
    check_storage(retained + rv_poly::cells(&expected) + rv_poly::cells(&reduced))?;
    if rv_poly::compare(model, &reduced, &expected)? != Ordering::Equal {
        return Err(Error::plain(
            "integral Bockstein failed the twisted Steenrod-square identity",
        ));
    }
    Ok(half)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::{differential, euler};

    fn ok<T>(value: Result<T>) -> T {
        value.unwrap_or_else(|err| panic!("{err}"))
    }

    fn grade(width: usize, degree: usize, twist: usize) -> Grade {
        ok(Grade::new((0..width).collect(), degree, twist))
    }

    fn compositions(width: usize, degree: usize) -> Vec<Vec<usize>> {
        if width == 0 {
            return if degree == 0 {
                vec![Vec::new()]
            } else {
                Vec::new()
            };
        }
        (0..=degree)
            .flat_map(|last| {
                compositions(width - 1, degree - last)
                    .into_iter()
                    .map(move |mut term| {
                        term.push(last);
                        term
                    })
            })
            .collect()
    }

    // The test builds the matrix of d/2 modulo two by reading rows
    // (rather than the sparse signed columns used in production).
    fn divided_rank(width: usize, degree: usize, twist: usize) -> usize {
        let sources = compositions(width, degree);
        let mut rows = Vec::<u64>::new();
        for target in compositions(width, degree + 1) {
            let mut row = 0u64;
            for (i, source) in sources.iter().enumerate() {
                for axis in 0..width {
                    let character = (twist >> axis) & 1;
                    if target[axis] > 0
                        && target[axis] % 2 == character
                        && target
                            .iter()
                            .zip(source)
                            .enumerate()
                            .all(|(j, (t, s))| *t == s + usize::from(j == axis))
                    {
                        row |= 1 << i;
                    }
                }
            }
            for pivot in &rows {
                let leading = 1u64 << pivot.trailing_zeros();
                if row & leading != 0 {
                    row ^= pivot;
                }
            }
            if row != 0 {
                rows.push(row);
            }
        }
        rows.len()
    }

    #[test]
    fn presentations_agree_with_independent_small_matrices() {
        let mut model = Model::new();
        for width in 0..=3 {
            for twist in 0..1 << width {
                for degree in 0..=7 {
                    model.reset_work();
                    let group = ok(Group::build(&mut model, &grade(width, degree, twist)));
                    let incoming = degree
                        .checked_sub(1)
                        .map_or(0, |n| divided_rank(width, n, twist));
                    let outgoing = divided_rank(width, degree, twist);
                    let dimension = compositions(width, degree).len();
                    assert_eq!(
                        group.free_rank(),
                        dimension - incoming - outgoing,
                        "width {width} degree {degree} twist {twist}",
                    );
                    assert_eq!(group.torsion(), vec![2; incoming]);
                    for i in 0..group.free_rank() + group.torsion().len() {
                        let class = ok(group.generator(i));
                        let representative = ok(group.representative(&mut model, &class));
                        assert_eq!(ok(group.project(&mut model, &representative)), class);
                        if i >= group.free_rank() {
                            let doubled = ok(scale(&mut model, &representative, 2));
                            let primitive = ok(group.primitive(&mut model, &doubled));
                            let d = ok(differential(
                                &mut model,
                                &grade(width, degree - 1, twist),
                                &primitive,
                            ));
                            assert_eq!(d, doubled);
                            assert!(group.primitive(&mut model, &representative).is_err());
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn bockstein_detects_sign_and_all_rank_three_line_euler_class() {
        let mut model = Model::new();
        let unit = rv_poly::monomial(vec![0]);
        for twist in 0..=1 {
            let source = grade(1, 0, twist);
            let image = ok(bockstein(&mut model, &source, &unit));
            let group = ok(Group::build(&mut model, &ok(source.next())));
            let class = ok(group.project(&mut model, &image));
            if twist == 0 {
                assert_eq!(class, Class::default());
            } else {
                assert_eq!(image.as_ref(), &[(vec![1].into(), 1)]);
                assert_eq!(class, ok(group.generator(0)));
            }
        }

        let indices = grade(3, 0, 0).indices;
        let (target, full) = ok(euler::compute(
            &mut model,
            indices.clone(),
            &[1, 2, 3, 4, 5, 6, 7],
            false,
        ));
        let (tail_grade, tail) = ok(euler::compute(
            &mut model,
            indices,
            &[2, 3, 4, 5, 6, 7],
            false,
        ));
        assert_eq!(tail_grade.twist, 1);
        let tail_polynomial = ok(mod_two(&mut model, &tail));
        let beta = ok(bockstein(&mut model, &grade(3, 6, 0), &tail_polynomial));
        let group = ok(Group::build(&mut model, &target));
        assert_eq!(
            ok(group.project(&mut model, &full)),
            ok(group.project(&mut model, &beta))
        );
        assert_ne!(ok(group.project(&mut model, &full)), Class::default());
        assert_ne!(beta, full);
    }

    #[test]
    fn invalid_cochains_and_signed_scalars_are_checked() {
        let mut model = Model::new();
        let ground = ok(Group::build(&mut model, &grade(1, 0, 0)));
        assert!(ground
            .primitive(&mut model, &[])
            .unwrap_err()
            .message
            .contains("positive cochain degree"));
        let free = ok(ground.generator(0));
        let big = ok(scale_class(&mut model, &free, i128::MIN));
        assert_eq!(
            ok(ground.representative(&mut model, &big)).as_ref(),
            &[(vec![0].into(), i128::MIN)]
        );
        assert!(scale_class(&mut model, &big, -1).is_err());
        assert!(add(&mut model, &big, &big).is_err());

        let odd = ok(Group::build(&mut model, &grade(1, 1, 0)));
        assert!(odd
            .project(&mut model, &[(vec![1].into(), 1)])
            .unwrap_err()
            .message
            .contains("requires a cycle"));
        assert!(odd
            .primitive(&mut model, &[(vec![1].into(), 1)])
            .unwrap_err()
            .message
            .contains("requires a boundary"));
        let even = ok(Group::build(&mut model, &grade(1, 2, 0)));
        let torsion = ok(even.generator(0));
        assert_eq!(
            ok(scale_class(&mut model, &torsion, i128::MIN)),
            Class::default()
        );
        assert_eq!(ok(scale_class(&mut model, &torsion, i128::MAX)), torsion);
        let primitive = ok(even.primitive(&mut model, &[(vec![2].into(), i128::MIN)]));
        assert_eq!(primitive.as_ref(), &[(vec![1].into(), i128::MIN / 2)]);
        assert!(even.generator(1).is_err());
    }
}
