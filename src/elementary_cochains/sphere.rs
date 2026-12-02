//! Integral Euler–Gysin cochain cones for sums of real character lines.

use std::cmp::Ordering;
use std::rc::Rc;

use super::cohomology::{self, Class};
use super::{
    check_mask, check_storage, cup, degree_error, differential_column, euler, Sum, Support,
};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::integer_smith::tracked::{Adjacent, TrackedHomology};
use crate::integer_smith::{self, Vector};
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_poly::Monomial;
use crate::rv_qp_quad::Wide;

const NAME: &str = "elementary abelian sphere cohomology";

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) base: super::Grade,
    characters: Rc<[usize]>,
    orientation: usize,
}

impl Grade {
    pub(crate) fn new(
        model: &mut Model,
        base: super::Grade,
        characters: Rc<[usize]>,
    ) -> Result<Self> {
        if characters.is_empty() {
            return Err(Error::plain(
                "elementary abelian sphere requires a character line",
            ));
        }
        check_storage(characters.len())?;
        model.spend(characters.len())?;
        let mut orientation = 0;
        for (line, &character) in characters.iter().enumerate() {
            check_mask(base.width(), character).map_err(|error| {
                Error::plain(format!("sphere character line {line}: {}", error.message))
            })?;
            orientation ^= character;
        }
        Ok(Self {
            base,
            characters,
            orientation,
        })
    }

    pub(crate) fn characters(&self) -> &[usize] {
        &self.characters
    }

    pub(crate) fn orientation(&self) -> usize {
        self.orientation
    }

    pub(crate) fn in_degree(&self, degree: usize) -> Self {
        Self {
            base: super::Grade {
                degree,
                ..self.base.clone()
            },
            ..self.clone()
        }
    }

    pub(crate) fn next(&self) -> Result<Self> {
        let degree = self.base.degree.checked_add(1).ok_or_else(degree_error)?;
        Ok(self.in_degree(degree))
    }

    pub(crate) fn previous(&self) -> Result<Self> {
        self.base
            .degree
            .checked_sub(1)
            .map(|q| self.in_degree(q))
            .ok_or_else(|| {
                Error::plain("elementary abelian sphere primitive requires positive cochain degree")
            })
    }

    pub(crate) fn fiber_grade(&self) -> Option<super::Grade> {
        let degree = self.base.degree.checked_sub(self.characters.len() - 1)?;
        Some(super::Grade {
            degree,
            twist: self.base.twist ^ self.orientation,
            ..self.base.clone()
        })
    }

    pub(crate) fn cochain_is_zero(&self) -> bool {
        self.base.is_zero() && self.fiber_grade().is_none_or(|grade| grade.is_zero())
    }

    fn fiber_sign(&self) -> i128 {
        if self.characters.len() & 1 == 0 {
            -1
        } else {
            1
        }
    }
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub(crate) struct Cochain {
    pub(crate) base: Support,
    pub(crate) fiber: Support,
}

impl Cochain {
    fn cells(&self) -> usize {
        super::cells(&self.base).saturating_add(super::cells(&self.fiber))
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        let size = 2 + self.cells();
        check_storage(size)?;
        model.allocate(size)?;
        Ok(Rc::new(self))
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        let base = super::compare(model, &self.base, &other.base)?;
        if base.is_eq() {
            super::compare(model, &self.fiber, &other.fiber)
        } else {
            Ok(base)
        }
    }

    pub(crate) fn add(&self, model: &mut Model, other: &Self) -> Result<Self> {
        check_storage(self.cells().saturating_add(other.cells()).saturating_mul(3))?;
        Ok(Self {
            base: super::add(model, &self.base, &other.base)?,
            fiber: super::add(model, &self.fiber, &other.fiber)?,
        })
    }

    pub(crate) fn negate(&self, model: &mut Model) -> Result<Self> {
        check_storage(self.cells().saturating_mul(2))?;
        Ok(Self {
            base: super::negate(model, &self.base)?,
            fiber: super::negate(model, &self.fiber)?,
        })
    }
}

/// The compact cone uses the same ordered periodic resolution on both
/// summands. All degrees share a single signed, closed Euler cochain.
pub(crate) struct Cone {
    grade: Grade,
    euler_grade: super::Grade,
    euler: Support,
}

impl Cone {
    pub(crate) fn build(model: &mut Model, grade: &Grade) -> Result<Self> {
        let (euler_grade, euler) =
            euler::compute(model, grade.base.indices.clone(), grade.characters(), false)?;
        if euler_grade.twist != grade.orientation() {
            return Err(identity_error("Euler orientation character"));
        }
        Ok(Self {
            grade: grade.clone(),
            euler_grade,
            euler,
        })
    }

    pub(crate) fn differential(
        &self,
        model: &mut Model,
        q: usize,
        value: &Cochain,
    ) -> Result<Cochain> {
        self.differential_retained(model, &self.grade.in_degree(q), value, 0)
    }

    pub(crate) fn euler_product(
        &self,
        model: &mut Model,
        grade: &super::Grade,
        value: &Support,
    ) -> Result<Support> {
        cup::product(model, (&self.euler_grade, &self.euler), (grade, value))
    }

    fn cells(&self) -> usize {
        self.grade.characters.len() + super::cells(&self.euler)
    }

    fn differential_retained(
        &self,
        model: &mut Model,
        grade: &Grade,
        input: &Cochain,
        retained: usize,
    ) -> Result<Cochain> {
        grade.next()?;
        let retained = retained
            .saturating_add(self.cells())
            .saturating_add(input.cells());
        let fiber_grade = grade.fiber_grade();
        if fiber_grade.is_none() && !input.fiber.is_empty() {
            return Err(Error::plain(
                "negative sphere fiber grade has only the zero cochain",
            ));
        }
        // Compute the first component in one wide accumulator so d(a)
        // and E cup b can cancel before any coefficient has to fit in i128.
        let mut base = Sum::<10>::new(retained)?;
        accumulate_d(model, &grade.base, &input.base, 1, &mut base)?;
        if let Some(fiber_grade) = fiber_grade.as_ref().filter(|_| !input.fiber.is_empty()) {
            let left = (&self.euler_grade, self.euler.as_ref());
            let right = (fiber_grade, input.fiber.as_ref());
            cup::accumulate(model, &mut base, left, right, false)?;
        }
        let base = base.finish(model)?;
        let fiber = if let Some(fiber_grade) = fiber_grade.filter(|_| !input.fiber.is_empty()) {
            let mut fiber = Sum::<5>::new(retained + super::cells(&base))?;
            accumulate_d(
                model,
                &fiber_grade,
                &input.fiber,
                grade.fiber_sign(),
                &mut fiber,
            )?;
            fiber.finish(model)?
        } else {
            Support::default()
        };
        Ok(Cochain { base, fiber })
    }
}

pub(super) fn accumulate_d<const N: usize>(
    model: &mut Model,
    grade: &super::Grade,
    value: &[(Monomial, i128)],
    sign: i128,
    output: &mut Sum<N>,
) -> Result<()> {
    for (powers, coefficient) in value.iter() {
        grade.check_powers(model, powers)?;
        differential_column(model, grade.twist, powers, |model, target, incidence| {
            let scaled = Wide::from_i128(*coefficient)
                .multiply(sign * incidence)
                .map_err(|_| super::coefficient_error())?;
            output.insert(model, target, scaled)
        })?;
    }
    Ok(())
}

struct Basis {
    base: Vec<Monomial>,
    fiber: Vec<Monomial>,
}

impl Basis {
    fn build(
        model: &mut Model,
        grade: Option<&Grade>,
        retained: &mut usize,
        frame: usize,
    ) -> Result<Self> {
        let Some(grade) = grade else {
            return Ok(Self {
                base: Vec::new(),
                fiber: Vec::new(),
            });
        };
        let mut build = |degree| {
            let width = grade.base.width();
            let available = (MAX_PIVOT_CELLS - *retained) / (width + 1 + frame);
            let basis = super::basis(model, width, degree, available)?;
            *retained += (width + 1 + frame) * basis.len();
            Ok(basis)
        };
        let base = build(grade.base.degree)?;
        let fiber = match grade.fiber_grade() {
            Some(grade) => build(grade.degree)?,
            None => Vec::new(),
        };
        Ok(Self { base, fiber })
    }

    fn len(&self) -> usize {
        self.base.len() + self.fiber.len()
    }

    fn vector(&self, model: &mut Model, value: &Cochain) -> Result<Vector> {
        let mut vector = Vector::new();
        for (basis, cochain, offset) in [
            (&self.base, &value.base, 0),
            (&self.fiber, &value.fiber, self.base.len()),
        ] {
            for (powers, coefficient) in cochain.iter() {
                model.spend((1 + powers.len()) * (1 + basis.len().max(1).ilog2() as usize))?;
                let row = basis.binary_search(powers).map_err(|_| {
                    Error::plain("elementary abelian sphere cochain has an invalid exponent vector")
                })?;
                if *coefficient != 0 && vector.insert(offset + row, *coefficient).is_some() {
                    return Err(Error::plain(
                        "elementary abelian sphere cochain has a repeated exponent vector",
                    ));
                }
            }
        }
        Ok(vector)
    }

    fn cochain(&self, model: &mut Model, vector: &Vector, retained: usize) -> Result<Cochain> {
        let width = self
            .base
            .first()
            .or_else(|| self.fiber.first())
            .map_or(0, |m| m.len());
        check_storage(retained + (9 + width) * vector.len())?;
        model.spend((1 + width) * vector.len())?;
        let mut base = Vec::new();
        let mut fiber = Vec::new();
        for (&row, &coefficient) in vector {
            if let Some(powers) = self.base.get(row) {
                base.push((powers.clone(), coefficient));
            } else if let Some(powers) = row
                .checked_sub(self.base.len())
                .and_then(|i| self.fiber.get(i))
            {
                fiber.push((powers.clone(), coefficient));
            } else {
                return Err(Error::plain(
                    "elementary abelian sphere cochain coordinate is out of range",
                ));
            }
        }
        Ok(Cochain {
            base: base.into(),
            fiber: fiber.into(),
        })
    }
}

pub(crate) struct Group {
    cone: Cone,
    previous: Basis,
    current: Basis,
    smith: TrackedHomology,
}

impl Group {
    pub(crate) fn build(model: &mut Model, grade: &Grade) -> Result<Self> {
        let following = grade.next()?;
        let preceding = grade.base.degree.checked_sub(1).map(|q| grade.in_degree(q));
        let cone = Cone::build(model, grade)?;
        let mut preflight = cone.cells();
        check_storage(preflight)?;
        let current = Basis::build(model, Some(grade), &mut preflight, 21)?;
        let next = Basis::build(model, Some(&following), &mut preflight, 3)?;
        let previous = Basis::build(model, preceding.as_ref(), &mut preflight, 12)?;
        let dimensions = [next.len(), current.len(), previous.len()];
        let basis_cells = (1 + grade.base.width()) * dimensions.into_iter().sum::<usize>();
        let smith = TrackedHomology::build(
            model,
            dimensions,
            basis_cells + cone.cells(),
            NAME,
            |model, side, index| {
                let (source, target, source_grade) = match side {
                    Adjacent::Outgoing => (&current, &next, grade),
                    Adjacent::Incoming => (
                        &previous,
                        &current,
                        preceding
                            .as_ref()
                            .ok_or_else(|| identity_error("incoming edge of degree zero"))?,
                    ),
                };
                let cochain = source.cochain(model, &unit(index), basis_cells + cone.cells())?;
                let image =
                    cone.differential_retained(model, source_grade, &cochain, basis_cells)?;
                target.vector(model, &image)
            },
        )?;
        Ok(Self {
            cone,
            previous,
            current,
            smith,
        })
    }

    pub(crate) fn grade(&self) -> &Grade {
        &self.cone.grade
    }

    pub(crate) fn free_rank(&self) -> usize {
        self.smith.free_rank()
    }

    pub(crate) fn torsion(&self) -> &[i128] {
        self.smith.torsion()
    }

    pub(crate) fn cardinality(&self) -> usize {
        if self.free_rank() != 0 {
            return usize::MAX;
        }
        self.torsion().iter().fold(1usize, |size, &factor| {
            size.saturating_mul(usize::try_from(factor).unwrap_or(usize::MAX))
        })
    }

    pub(crate) fn indexed_class(&self, model: &mut Model, mut index: usize) -> Result<Class> {
        if self.free_rank() != 0 || index >= self.cardinality() {
            return Err(Error::plain(
                "elementary abelian sphere cohomology class index is out of range",
            ));
        }
        let mut class = Class::default();
        model.spend(self.torsion().len())?;
        for (i, &factor) in self.torsion().iter().enumerate() {
            let coefficient = (index as i128).rem_euclid(factor);
            if coefficient != 0 {
                class.torsion.insert(i, coefficient);
            }
            index = (index as i128 / factor) as usize;
        }
        Ok(class)
    }

    pub(crate) fn summary(&self) -> Result<String> {
        if 128 + 42 * self.torsion().len() > MAX_SHOWN_BYTES {
            return Err(Error::plain(
                "elementary abelian sphere cohomology report exceeds the output limit",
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
        let width = free + self.torsion().len();
        if index >= width {
            return Err(Error::plain(format!(
                "{NAME} generator {index} is outside 0..{width}"
            )));
        }
        Ok(if index < free {
            Class {
                free: unit(index),
                ..Class::default()
            }
        } else {
            Class {
                torsion: unit(index - free),
                ..Class::default()
            }
        })
    }

    pub(crate) fn add(&self, model: &mut Model, left: &Class, right: &Class) -> Result<Class> {
        check_storage(
            self.smith.cells + 2 * (cohomology::class_cells(left) + cohomology::class_cells(right)),
        )?;
        model.spend(cohomology::class_cells(left) + cohomology::class_cells(right))?;
        let mut free = left.free.clone();
        integer_smith::add_scaled(model, &mut free, &right.free, 1)?;
        let mut torsion = left.torsion.clone();
        for (&row, &value) in &right.torsion {
            let factor = self.smith.torsion_order(row)?;
            let old = torsion.get(&row).copied().unwrap_or(0).rem_euclid(factor) as u128;
            let value = (old + value.rem_euclid(factor) as u128) % factor as u128;
            if value == 0 {
                torsion.remove(&row);
            } else {
                torsion.insert(row, value as i128);
            }
        }
        Ok(Class { free, torsion })
    }

    pub(crate) fn negate(&self, model: &mut Model, input: &Class) -> Result<Class> {
        check_storage(self.smith.cells + 2 * cohomology::class_cells(input))?;
        model.spend(cohomology::class_cells(input))?;
        let mut free = Vector::new();
        integer_smith::add_scaled(model, &mut free, &input.free, -1)?;
        let mut torsion = Vector::new();
        for (&row, &value) in &input.torsion {
            let factor = self.smith.torsion_order(row)?;
            let value = (factor - value.rem_euclid(factor)).rem_euclid(factor);
            if value != 0 {
                torsion.insert(row, value);
            }
        }
        Ok(Class { free, torsion })
    }

    pub(crate) fn project(&self, model: &mut Model, value: &Cochain) -> Result<Class> {
        let cochain = self.coordinates(model, value)?;
        self.smith.project(model, &cochain)
    }

    fn coordinates(&self, model: &mut Model, value: &Cochain) -> Result<Vector> {
        check_storage(
            self.smith.cells + value.cells() + 6 * (value.base.len() + value.fiber.len()),
        )?;
        self.current.vector(model, value)
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Cochain> {
        let coordinates = self.smith.representative(model, class)?;
        let cochain = self
            .current
            .cochain(model, &coordinates, self.smith.cells)?;
        drop(coordinates);
        let d = self
            .cone
            .differential_retained(model, self.grade(), &cochain, self.smith.cells)?;
        if d != Cochain::default() || self.project(model, &cochain)? != *class {
            return Err(identity_error("representative"));
        }
        Ok(cochain)
    }

    pub(crate) fn primitive(&self, model: &mut Model, boundary: &Cochain) -> Result<Cochain> {
        let lower = self.grade().previous()?;
        let coordinates = self.coordinates(model, boundary)?;
        let lift = self.smith.primitive(model, &coordinates)?;
        drop(coordinates);
        let lift = self
            .previous
            .cochain(model, &lift, self.smith.cells + boundary.cells())?;
        let d = self.cone.differential_retained(
            model,
            &lower,
            &lift,
            self.smith.cells + boundary.cells(),
        )?;
        if !d.compare(model, boundary)?.is_eq() {
            return Err(identity_error("primitive"));
        }
        Ok(lift)
    }

    pub(crate) fn include(&self, model: &mut Model, base: &Class) -> Result<Class> {
        let source = cohomology::Group::build(model, &self.grade().base)?;
        let base = source.representative(model, base)?;
        self.project(
            model,
            &Cochain {
                base,
                ..Cochain::default()
            },
        )
    }

    pub(crate) fn integrate(&self, model: &mut Model, sphere: &Class) -> Result<Option<Class>> {
        let Some(target) = self.grade().fiber_grade() else {
            return Ok(None);
        };
        let cochain = self.representative(model, sphere)?;
        let group = cohomology::Group::build(model, &target)?;
        Ok(Some(group.project(model, &cochain.fiber)?))
    }

    pub(crate) fn integration_after_inclusion_null(
        &self,
        model: &mut Model,
        base: &Class,
    ) -> Result<Option<Support>> {
        let Some(fiber_grade) = self.grade().fiber_grade() else {
            return Ok(None);
        };
        let included = self.include(model, base)?;
        let cochain = self.representative(model, &included)?;
        let group = cohomology::Group::build(model, &fiber_grade)?;
        if group.project(model, &cochain.fiber)? != Class::default() {
            return Err(identity_error("inclusion followed by integration"));
        }
        if fiber_grade.degree == 0 {
            if !cochain.fiber.is_empty() {
                return Err(identity_error(
                    "degree-zero fiber component of an included class",
                ));
            }
            return Ok(None);
        }
        Ok(Some(group.primitive(model, &cochain.fiber)?))
    }

    pub(crate) fn euler_before_null(&self, model: &mut Model, class: &Class) -> Result<Cochain> {
        let grade = self.grade().previous()?;
        let source = grade
            .fiber_grade()
            .ok_or_else(|| Error::plain("Euler source has negative cochain degree"))?;
        let group = cohomology::Group::build(model, &source)?;
        let fiber = group.representative(model, class)?;
        let witness = Cochain {
            fiber,
            ..Cochain::default()
        };
        let d = self
            .cone
            .differential_retained(model, &grade, &witness, self.smith.cells)?;
        let product = self.cone.euler_product(model, &source, &witness.fiber)?;
        if !super::compare(model, &d.base, &product)?.is_eq()
            || !d.fiber.is_empty()
            || self.project(model, &d)? != Class::default()
        {
            return Err(identity_error("Euler followed by inclusion"));
        }
        Ok(witness)
    }

    pub(crate) fn euler_after_null(&self, model: &mut Model, class: &Class) -> Result<Support> {
        let cochain = self.representative(model, class)?;
        let witness = super::negate(model, &cochain.base)?;
        let d = super::differential_with_retained(
            model,
            &self.grade().base,
            &witness,
            self.smith.cells + cochain.cells(),
        )?;
        let product = match self.grade().fiber_grade() {
            Some(grade) => self.cone.euler_product(model, &grade, &cochain.fiber)?,
            None => Support::default(),
        };
        if !super::compare(model, &d, &product)?.is_eq() {
            return Err(identity_error("integration followed by Euler"));
        }
        Ok(witness)
    }

    pub(crate) fn gysin(&self, model: &mut Model) -> Result<[usize; 3]> {
        let grade = self.grade();
        let base_before = grade.base.degree.checked_sub(grade.characters().len());
        let mut before = 0;
        if let Some(q) = base_before {
            let source = super::Grade {
                degree: q,
                twist: grade.base.twist ^ grade.orientation(),
                ..grade.base.clone()
            };
            let group = cohomology::Group::build(model, &source)?;
            before = group.free_rank() + group.torsion().len();
            for i in 0..before {
                self.euler_before_null(model, &group.generator(i)?)?;
            }
        }

        let base = cohomology::Group::build(model, &grade.base)?;
        let between = base.free_rank() + base.torsion().len();
        for i in 0..between {
            self.integration_after_inclusion_null(model, &base.generator(i)?)?;
        }

        let after = self.free_rank() + self.torsion().len();
        for i in 0..after {
            self.euler_after_null(model, &self.generator(i)?)?;
        }
        Ok([before, between, after])
    }
}

fn unit(index: usize) -> Vector {
    [(index, 1)].into()
}

fn identity_error(identity: &str) -> Error {
    Error::plain(format!(
        "elementary abelian sphere failed verification of {identity}"
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn grade(model: &mut Model, width: usize, lines: &[usize], q: usize, twist: usize) -> Grade {
        let indices: Rc<[usize]> = (2..2 + width).collect();
        let base = ok(super::super::Grade::new(indices, q, twist));
        ok(Grade::new(model, base, lines.into()))
    }

    #[test]
    fn real_projective_space_groups_and_gysin_witnesses() {
        let mut model = Model::new();
        let rp3 = grade(&mut model, 1, &[1; 4], 2, 0);
        let group = ok(Group::build(&mut model, &rp3));
        assert_eq!((group.free_rank(), group.torsion()), (0, &[2][..]));
        let base = ok(cohomology::Group::build(&mut model, &rp3.base));
        let torsion = ok(base.generator(0));
        assert_eq!(
            ok(group.include(&mut model, &torsion)),
            ok(group.generator(0))
        );
        assert!(ok(group.integrate(&mut model, &ok(group.generator(0)))).is_none());
        assert_eq!(
            ok(group.indexed_class(&mut model, 1)),
            ok(group.generator(0))
        );
        assert_eq!(
            ok(group.add(&mut model, &torsion, &torsion)),
            Class::default()
        );
        assert_eq!(ok(group.negate(&mut model, &torsion)), torsion);

        let top = ok(Group::build(&mut model, &rp3.in_degree(3)));
        assert_eq!((top.free_rank(), top.torsion()), (1, &[][..]));
        let top_class = ok(top.generator(0));
        let integration = ok(top.integrate(&mut model, &top_class)).expect("nonnegative grade");
        assert_eq!(integration.free[&0].abs(), 2);
        let after = ok(top.euler_after_null(&mut model, &top_class));
        assert!(!after.is_empty());
        let d = ok(super::super::differential(
            &mut model,
            &top.grade().base,
            &after,
        ));
        assert_eq!(d[0].1.abs(), 2);
        assert_eq!(ok(top.gysin(&mut model)), [0, 0, 1]);

        let in_degree_four = ok(Group::build(&mut model, &rp3.in_degree(4)));
        let source = ok(cohomology::Group::build(&mut model, &rp3.in_degree(0).base));
        let before = ok(in_degree_four.euler_before_null(&mut model, &ok(source.generator(0))));
        let closed = ok(in_degree_four.cone.differential(&mut model, 3, &before));
        assert!(!closed.base.is_empty());
        assert!(closed.fiber.is_empty());
        let lift = ok(in_degree_four.primitive(&mut model, &closed));
        assert_eq!(
            ok(in_degree_four.cone.differential(&mut model, 3, &lift)),
            closed
        );
        assert_eq!(ok(in_degree_four.gysin(&mut model)), [1, 1, 0]);

        for (twist, free, torsion) in [(0, 0, &[2][..]), (1, 1, &[][..])] {
            model.reset_work();
            let spec = grade(&mut model, 1, &[1; 3], 2, twist);
            let group = ok(Group::build(&mut model, &spec));
            assert_eq!((group.free_rank(), group.torsion()), (free, torsion));
            if twist == 1 {
                let result = ok(group.integrate(&mut model, &ok(group.generator(0))))
                    .expect("top orientation twist cancels");
                assert_eq!(result.free[&0].abs(), 2);
            }
        }
    }

    #[test]
    fn sphere_dimensions_match_the_dense_integral_reference() {
        let mut model = Model::new();
        for (width, lines, q, twist, free, torsion) in [
            (1, &[1][..], 0, 0, 1, 0),
            (1, &[1][..], 2, 0, 0, 0),
            (2, &[3][..], 0, 2, 0, 0),
            (2, &[3][..], 1, 2, 0, 1),
            (2, &[3][..], 2, 2, 0, 0),
            (2, &[3][..], 0, 3, 1, 0),
            (2, &[3][..], 2, 3, 0, 1),
            (2, &[0, 1][..], 2, 0, 0, 3),
            (2, &[0, 1][..], 3, 0, 0, 2),
            (2, &[1, 2, 3][..], 2, 0, 1, 2),
            (2, &[1, 2, 3][..], 4, 0, 0, 3),
            (3, &[1, 2, 3, 4, 5, 6, 7][..], 6, 0, 1, 13),
            (0, &[0][..], 0, 0, 2, 0),
            (0, &[0; 4][..], 3, 0, 1, 0),
        ] {
            model.reset_work();
            let spec = grade(&mut model, width, lines, q, twist);
            let group = ok(Group::build(&mut model, &spec));
            assert_eq!(
                (group.free_rank(), group.torsion()),
                (free, vec![2; torsion].as_slice()),
                "{spec:?}"
            );
            for i in 0..free + torsion {
                let class = ok(group.generator(i));
                let cycle = ok(group.representative(&mut model, &class));
                assert_eq!(ok(group.project(&mut model, &cycle)), class);
            }
        }
    }

    #[test]
    fn exact_cone_differential_squares_to_zero_and_allows_wide_cancellation() {
        let mut model = Model::new();
        for (lines, twist) in [
            (&[3][..], 1),
            (&[1, 2][..], 0),
            (&[1, 2, 3][..], 3),
            (&[0, 2, 3][..], 1),
        ] {
            let spec = grade(&mut model, 2, lines, 0, twist);
            let cone = ok(Cone::build(&mut model, &spec));
            for q in 0..5 {
                let basis = ok(Basis::build(
                    &mut model,
                    Some(&spec.in_degree(q)),
                    &mut 0,
                    0,
                ));
                for i in 0..basis.len() {
                    model.reset_work();
                    let value = ok(basis.cochain(&mut model, &unit(i), 0));
                    let d = ok(cone.differential(&mut model, q, &value));
                    assert_eq!(
                        ok(cone.differential(&mut model, q + 1, &d)),
                        Cochain::default()
                    );
                }
            }
        }
        let spec = grade(&mut model, 1, &[1, 1], 1, 0);
        let cone = ok(Cone::build(&mut model, &spec));
        let input = Cochain {
            base: vec![(vec![1].into(), i128::MAX)].into(),
            fiber: vec![(vec![0].into(), -i128::MAX)].into(),
        };
        assert!(super::super::differential(&mut model, &spec.base, &input.base).is_err());
        let image = ok(cone.differential(&mut model, 1, &input));
        assert_eq!(image.base[0].1, i128::MAX);
        assert!(image.fiber.is_empty());
        assert!(cone.differential(&mut model, 0, &input).is_err());
        assert!(Group::build(&mut model, &spec.in_degree(usize::MAX)).is_err());
        assert!(Grade::new(&mut model, spec.base.clone(), [].into()).is_err());
        assert!(Grade::new(&mut model, spec.base.clone(), [2].into()).is_err());
    }
}
