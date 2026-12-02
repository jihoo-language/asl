//! The free Dickson module of the character stabilizer and its orbit polynomial.

use std::collections::BTreeSet;

use super::super::{self as dickson, frobenius, list_cells, sum, weight, Grade as DicksonGrade};
use super::{self as parabolic, Grade};
use crate::complex::MAX_PIVOT_CELLS;
use crate::elementary_cochains::check_storage;
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_poly::{self, Monomial, Polynomial};

#[derive(Debug, Clone, Copy)]
pub(crate) enum Operation {
    BaseCoefficient(usize),
    Trace,
    Norm,
    OrbitCoefficient(usize),
}

impl Operation {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::BaseCoefficient(_) => "parDicksonBaseCoeff",
            Self::Trace => "parDicksonTrace",
            Self::Norm => "parDicksonNorm",
            Self::OrbitCoefficient(_) => "parDicksonOrbitCoeff",
        }
    }

    pub(crate) fn target(self, grade: &Grade) -> Result<DicksonGrade> {
        let order = weight(grade.width(), 0);
        match self {
            Self::BaseCoefficient(power) => base_grade(grade, order, power),
            Self::Trace => base_grade(grade, order, 0),
            Self::Norm => orbit_grade(grade, order, order),
            Self::OrbitCoefficient(index) => orbit_grade(grade, order, index),
        }
    }

    pub(crate) fn apply(
        self,
        model: &mut Model,
        grade: &Grade,
        support: &[Monomial],
    ) -> Result<Polynomial> {
        self.target(grade)?;
        check_input(model, grade, support)?;
        let width = grade.width();
        let order = weight(width, 0);
        match self {
            Self::OrbitCoefficient(0) => Ok(unit(width)),
            _ if support.is_empty() => Ok([].into()),
            _ if width == 1 || grade.degree == 0 => Ok(support.into()),
            Self::BaseCoefficient(j) => base_coefficient(model, grade, support, j),
            Self::Trace | Self::OrbitCoefficient(1) => base_coefficient(model, grade, support, 0),
            Self::Norm => orbit_coefficient(model, grade, support, order),
            Self::OrbitCoefficient(j) => orbit_coefficient(model, grade, support, j),
        }
    }
}

fn base_grade(grade: &Grade, order: usize, power: usize) -> Result<DicksonGrade> {
    if power >= order {
        return Err(Error::plain(format!(
            "parabolic Dickson base coefficient index {power} is outside 0..{order}"
        )));
    }
    let degree = grade.degree.checked_sub(power).ok_or_else(|| {
        Error::plain("parabolic Dickson base coefficient would have negative degree")
    })?;
    DicksonGrade::new(grade.indices.clone(), degree)
}

fn orbit_grade(grade: &Grade, order: usize, index: usize) -> Result<DicksonGrade> {
    if index > order {
        return Err(Error::plain(format!(
            "parabolic Dickson orbit coefficient index {index} is outside 0..={order}"
        )));
    }
    let degree = grade.degree.checked_mul(index).ok_or_else(|| {
        Error::plain("parabolic Dickson orbit coefficient degree is out of range")
    })?;
    DicksonGrade::new(grade.indices.clone(), degree)
}

fn check_input(model: &mut Model, grade: &Grade, support: &[Monomial]) -> Result<()> {
    check_storage(rv_poly::cells(support))?;
    parabolic::validate(model, grade, support)?;
    model.spend(rv_poly::cells(support))?;
    if support.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err(Error::plain("parabolic Dickson support is not normalized"));
    }
    Ok(())
}

fn unit(width: usize) -> Polynomial {
    rv_poly::monomial(vec![0; width])
}

// The first exponent is that of z, followed by the s ordinary Dickson exponents.
struct Ring {
    width: usize,
    order: usize,
    tail: Polynomial,
    cells: usize,
}

impl Ring {
    fn new(model: &mut Model, grade: &Grade, retained: usize) -> Result<Self> {
        let width = grade.width();
        let order = weight(width, 0);
        let term_cells = width + 2;
        check_storage(retained + 2 * (width + 1) * term_cells)?;
        model.spend((width + 1) * term_cells)?;
        let mut terms = Vec::with_capacity(width + 1);
        for axis in 0..width {
            let mut p = vec![0; width + 1];
            p[0] = (1 << axis) - 1;
            p[axis + 1] = 1;
            terms.push(p.into());
        }
        let mut lead = vec![0; width + 1];
        lead[0] = order;
        terms.push(lead.into());
        let relation_grade = Grade {
            degree: order,
            ..grade.clone()
        };
        if !recompose(model, &relation_grade, &terms, retained)?.is_empty() {
            return Err(inconsistent("the monic relation did not vanish"));
        }
        terms.pop();
        let tail: Polynomial = terms.into();
        let cells = rv_poly::cells(&tail);
        Ok(Self {
            width,
            order,
            tail,
            cells,
        })
    }

    fn residue(&self, model: &mut Model, raw: Polynomial, retained: usize) -> Result<Polynomial> {
        if raw.last().is_none_or(|term| term[0] < self.order) {
            return Ok(raw);
        }
        let cost = self.width + 2;
        let retained = retained + self.cells + rv_poly::cells(&raw);
        check_storage(retained + cost * (raw.len() + 2))?;
        model.spend(cost * raw.len())?;
        let mut terms: BTreeSet<_> = raw.iter().cloned().collect();
        while terms.last().is_some_and(|term| term[0] >= self.order) {
            let mut quotient = terms.pop_last().unwrap().to_vec();
            quotient[0] -= self.order;
            // Each replacement has strictly smaller z exponent.
            for factor in self.tail.iter() {
                model.spend(cost * (1 + terms.len().max(1).ilog2() as usize))?;
                let term = rv_poly::product_term(&quotient, factor)?;
                if !terms.remove(&term) {
                    check_storage(retained + cost * (terms.len() + 3))?;
                    terms.insert(term);
                }
            }
        }
        Ok(terms.into_iter().collect())
    }

    fn multiply(
        &self,
        model: &mut Model,
        left: &[Monomial],
        right: &[Monomial],
        retained: usize,
    ) -> Result<Polynomial> {
        let retained = retained + rv_poly::cells(left) + rv_poly::cells(right);
        let raw = rv_poly::multiply_with_retained(model, left, right, retained + self.cells)?;
        self.residue(model, raw, retained)
    }

    fn power(
        &self,
        model: &mut Model,
        base: &Polynomial,
        mut exponent: usize,
        retained: usize,
    ) -> Result<Polynomial> {
        if exponent == 1 {
            return Ok(base.clone());
        }
        let mut result = unit(self.width + 1);
        let mut factor = base.clone();
        while exponent != 0 {
            if exponent & 1 != 0 {
                result = self.multiply(model, &result, &factor, retained)?;
            }
            exponent >>= 1;
            if exponent != 0 {
                let live = retained + rv_poly::cells(&result) + rv_poly::cells(&factor);
                let square = frobenius(model, &factor, 1, live + self.cells)?;
                factor = self.residue(model, square, live)?;
            }
        }
        Ok(result)
    }

    fn generator(&self, model: &mut Model, axis: usize, retained: usize) -> Result<Polynomial> {
        if axis == 0 {
            let mut powers = vec![0; self.width + 1];
            powers[0] = 1;
            return self.residue(model, rv_poly::monomial(powers), retained);
        }
        let count = self.width - axis + 1;
        let size = count * (self.width + 2);
        check_storage(retained + self.cells + size)?;
        model.spend(size)?;
        // Unroll C_(i-1) = c_i + z^(2^i) C_i starting at C_(s-1) = 1.
        let mut power = 0;
        let mut terms = Vec::with_capacity(count);
        for i in axis..self.width {
            let mut term = vec![0; self.width + 1];
            term[0] = power;
            term[i + 1] = 1;
            terms.push(term.into());
            power += 1 << i;
        }
        let mut top = vec![0; self.width + 1];
        top[0] = power;
        terms.push(top.into());
        Ok(terms.into())
    }

    fn translate(
        &self,
        model: &mut Model,
        grade: &Grade,
        support: &[Monomial],
        retained: usize,
    ) -> Result<Polynomial> {
        let retained = retained + rv_poly::cells(support) + self.width;
        let mut coordinates: Polynomial = [].into();
        let mut generators: Vec<Option<Polynomial>> = vec![None; self.width];
        let mut generator_cells = 0;
        for powers in support {
            let live = retained + rv_poly::cells(&coordinates);
            let mut term = unit(self.width + 1);
            for (axis, &power) in powers.iter().enumerate() {
                if power == 0 {
                    continue;
                }
                let buffer = live + rv_poly::cells(&term);
                if generators[axis].is_none() {
                    let generator = self.generator(model, axis, buffer + generator_cells)?;
                    generator_cells += rv_poly::cells(&generator);
                    generators[axis] = Some(generator);
                }
                let factor = self.power(
                    model,
                    generators[axis].as_ref().unwrap(),
                    power,
                    buffer + generator_cells,
                )?;
                term = self.multiply(model, &term, &factor, live + generator_cells)?;
            }
            coordinates = sum(
                model,
                &coordinates,
                &term,
                retained + self.cells + generator_cells,
            )?;
        }
        drop(generators);
        let expanded = recompose(model, grade, &coordinates, retained + self.cells)?;
        if !rv_poly::compare(model, &expanded, support)?.is_eq() {
            return Err(inconsistent(
                "the base coordinates did not recompose the input",
            ));
        }
        Ok(coordinates)
    }

    fn verify_characteristic(
        &self,
        model: &mut Model,
        value: &[Monomial],
        coefficients: &[Polynomial],
        retained: usize,
    ) -> Result<()> {
        let retained = retained + rv_poly::cells(value);
        let mut accumulation = unit(self.width + 1);
        for c in &coefficients[1..] {
            let product = self.multiply(model, &accumulation, value, retained)?;
            let live = retained + self.cells + rv_poly::cells(&product);
            check_storage(live + 1 + c.len() * (self.width + 2))?;
            model.spend(rv_poly::cells(c))?;
            let embedded: Polynomial = c
                .iter()
                .map(|term| std::iter::once(0).chain(term.iter().copied()).collect())
                .collect();
            accumulation = sum(model, &product, &embedded, retained + self.cells)?;
        }
        if !accumulation.is_empty() {
            return Err(inconsistent("the orbit polynomial failed Cayley–Hamilton"));
        }
        Ok(())
    }
}

fn degree_error() -> Error {
    Error::plain("parabolic Dickson relative degree is out of range")
}

fn coefficient(model: &mut Model, terms: &[Monomial], retained: usize) -> Result<Polynomial> {
    let cells = rv_poly::cells(terms);
    check_storage(retained + cells)?;
    model.spend(cells)?;
    Ok(terms.iter().map(|term| term[1..].into()).collect())
}

fn recompose(
    model: &mut Model,
    grade: &Grade,
    terms: &[Monomial],
    retained: usize,
) -> Result<Polynomial> {
    let retained = retained + rv_poly::cells(terms);
    let mut result: Polynomial = [].into();
    for bucket in terms.chunk_by(|a, b| a[0] == b[0]) {
        let power = bucket[0][0];
        let degree = grade.degree.checked_sub(power).ok_or_else(degree_error)?;
        let base = DicksonGrade::new(grade.indices.clone(), degree)?;
        let live = retained + rv_poly::cells(&result);
        let coeff = coefficient(model, bucket, live)?;
        let restriction = parabolic::restrict(model, &base, &coeff, grade.chi)?;
        let size = rv_poly::cells(&restriction);
        check_storage(live + 2 * size + rv_poly::cells(&coeff))?;
        model.spend(size)?;
        let shifted: Polynomial = restriction
            .iter()
            .map(|term| {
                let mut term = term.to_vec();
                term[0] = term[0].checked_add(power).ok_or_else(degree_error)?;
                Ok(term.into())
            })
            .collect::<Result<_>>()?;
        result = sum(model, &result, &shifted, retained)?;
    }
    Ok(result)
}

fn select_coefficient(model: &mut Model, value: &[Monomial], power: usize) -> Result<Polynomial> {
    model.spend(2 * (1 + value.len().max(1).ilog2() as usize))?;
    let start = value.partition_point(|term| term[0] < power);
    let end = value.partition_point(|term| term[0] <= power);
    coefficient(model, &value[start..end], rv_poly::cells(value))
}

fn base_coefficient(
    model: &mut Model,
    grade: &Grade,
    support: &[Monomial],
    power: usize,
) -> Result<Polynomial> {
    let ring = Ring::new(model, grade, rv_poly::cells(support))?;
    let value = ring.translate(model, grade, support, 0)?;
    select_coefficient(model, &value, power)
}

fn orbit_coefficient(
    model: &mut Model,
    grade: &Grade,
    support: &[Monomial],
    index: usize,
) -> Result<Polynomial> {
    let width = grade.width();
    let order = weight(width, 0);
    orbit_grade(grade, order, order)?;
    // Even an empty intermediate coefficient uses a slot in each update.
    // Bound that quadratic work before enumerating the nonzero characters.
    let minimum_work = order
        .checked_add(1)
        .and_then(|slots| order.checked_mul(slots))
        .and_then(|steps| (steps / 2).checked_mul(width + 1));
    if minimum_work.is_none_or(|work| work > MAX_PIVOT_CELLS) {
        return Err(Error::plain(
            "parabolic Dickson orbit exceeds the work limit",
        ));
    }
    let retained = rv_poly::cells(support);
    check_storage(retained + 3 * (order + 1))?;
    let orbit = orbit_in_polynomials(model, grade, support, order, retained)?;
    let mut ambient_cells = list_cells(&orbit);
    let mut base_cells = order + 1;
    let mut coefficients = Vec::with_capacity(order + 1);
    for (j, polynomial) in orbit.into_iter().enumerate() {
        let degree = orbit_grade(grade, order, j)?;
        let formal = dickson::decompose(model, &degree, &polynomial)?;
        base_cells += rv_poly::cells(&formal);
        check_storage(retained + ambient_cells + base_cells)?;
        ambient_cells -= 1 + rv_poly::cells(&polynomial);
        coefficients.push(formal);
    }
    let live = retained + base_cells;
    let ring = Ring::new(model, grade, live)?;
    let value = ring.translate(model, grade, support, base_cells)?;
    let trace = select_coefficient(model, &value, 0)?;
    if !rv_poly::compare(model, &trace, &coefficients[1])?.is_eq() {
        return Err(inconsistent(
            "the orbit trace disagrees with the base coordinate",
        ));
    }
    ring.verify_characteristic(model, &value, &coefficients, live)?;
    Ok(coefficients.swap_remove(index))
}

fn orbit_in_polynomials(
    model: &mut Model,
    grade: &Grade,
    support: &[Monomial],
    order: usize,
    retained: usize,
) -> Result<Vec<Polynomial>> {
    let mut coefficients: Vec<Polynomial> = vec![[].into(); order + 1];
    coefficients[0] = unit(grade.width());
    let mut cells = list_cells(&coefficients);
    for chi in 1..=order {
        let conjugate = Grade::new(grade.indices.clone(), chi, grade.degree)?;
        let image = parabolic::expand(model, &conjugate, support)?;
        let fixed = retained + rv_poly::cells(&image);
        check_storage(fixed + cells)?;
        for j in (1..=chi).rev() {
            let live = fixed + cells;
            let product =
                rv_poly::multiply_with_retained(model, &coefficients[j - 1], &image, live)?;
            let updated = sum(model, &coefficients[j], &product, live)?;
            cells = cells - rv_poly::cells(&coefficients[j]) + rv_poly::cells(&updated);
            coefficients[j] = updated;
        }
    }
    Ok(coefficients)
}

fn inconsistent(message: &str) -> Error {
    Error::plain(format!("parabolic Dickson resolvent: {message}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::q_koszul::Indices;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn terms<const WIDTH: usize>(rows: &[[usize; WIDTH]]) -> Polynomial {
        rows.iter().map(|row| row.as_slice().into()).collect()
    }

    fn indices(width: usize) -> Indices {
        (0..width).map(|i| 2 + 3 * i).collect()
    }

    #[test]
    fn base_coordinates_and_character_polynomial_of_u() {
        let mut model = Model::new();
        for width in [2, 3, 4] {
            let labels = indices(width);
            let mut z = vec![0; width];
            z[0] = 1;
            let order = weight(width, 0);
            let (grade, u) = ok(parabolic::monomial(
                &mut model,
                labels.clone(),
                3,
                z.clone(),
            ));
            let mut c0 = vec![0; width];
            c0[0] = 1;
            let c0 = rv_poly::monomial(c0);
            assert!(ok(Operation::Trace.apply(&mut model, &grade, &u)).is_empty());
            assert_eq!(ok(Operation::Norm.apply(&mut model, &grade, &u)), c0);
            z[0] = order;
            let (grade, power) = ok(parabolic::monomial(&mut model, labels, 3, z));
            assert_eq!(ok(Operation::Trace.apply(&mut model, &grade, &power)), c0);
        }
        let grade = ok(Grade::new(indices(3), 5, 1));
        let u = terms(&[[1, 0, 0]]);
        let expected = [
            terms(&[[0, 0, 0]]),
            terms::<3>(&[]),
            terms::<3>(&[]),
            terms::<3>(&[]),
            terms(&[[0, 0, 1]]),
            terms::<3>(&[]),
            terms(&[[0, 1, 0]]),
            terms(&[[1, 0, 0]]),
        ];
        for (j, target) in expected.into_iter().enumerate() {
            assert_eq!(
                ok(Operation::OrbitCoefficient(j).apply(&mut model, &grade, &u)),
                target
            );
        }
    }

    #[test]
    fn transverse_generators_have_true_base_coordinates_and_multiplicative_norm() {
        let mut model = Model::new();
        let labels = indices(3);
        let c0_grade = ok(Grade::new(labels.clone(), 5, 6));
        let c0 = terms(&[[0, 1, 0]]);
        for (j, expected) in [
            (0, terms(&[[0, 1, 0]])),
            (1, terms::<3>(&[])),
            (2, terms(&[[0, 0, 1]])),
            (6, terms(&[[0, 0, 0]])),
        ] {
            assert_eq!(
                ok(Operation::BaseCoefficient(j).apply(&mut model, &c0_grade, &c0)),
                expected
            );
        }
        assert_eq!(
            ok(Operation::Norm.apply(&mut model, &c0_grade, &c0)),
            terms(&[[6, 0, 0]])
        );
        let c1_grade = ok(Grade::new(labels.clone(), 6, 4));
        let c1 = terms(&[[0, 0, 1]]);
        let norm_c1 = ok(Operation::Norm.apply(&mut model, &c1_grade, &c1));
        assert_eq!(norm_c1, terms(&[[0, 4, 1], [4, 0, 0]]));
        let embedded = ok(parabolic::restrict(
            &mut model,
            &ok(DicksonGrade::new(labels.clone(), 4)),
            &c1,
            c1_grade.chi,
        ));
        assert_eq!(
            ok(Operation::Trace.apply(&mut model, &c1_grade, &embedded)),
            c1
        );
        assert_eq!(
            ok(Operation::Norm.apply(&mut model, &c1_grade, &embedded)),
            terms(&[[0, 0, 7]])
        );
        let mix = terms(&[[1, 0, 1]]);
        let mixed_grade = ok(Grade::new(labels.clone(), 1, 5));
        let other_character = ok(Grade::new(labels, 7, 5));
        let product = ok(rv_poly::multiply(
            &mut model,
            &terms(&[[1, 0, 0]]),
            &norm_c1,
        ));
        assert_eq!(
            ok(Operation::Norm.apply(&mut model, &mixed_grade, &mix)),
            product
        );
        let interior = [[0, 1, 1], [1, 0, 2], [2, 1, 0], [1, 3, 0], [0, 5, 0]];
        for (j, term) in interior.into_iter().enumerate() {
            let op = Operation::OrbitCoefficient(j + 2);
            let expected = terms(&[term]);
            assert_eq!(ok(op.apply(&mut model, &mixed_grade, &mix)), expected);
            assert_eq!(ok(op.apply(&mut model, &other_character, &mix)), expected);
        }
    }

    #[test]
    fn rank_one_zero_unit_and_invalid_queries() {
        let mut model = Model::new();
        let rank_one = ok(Grade::new(indices(1), 1, 42));
        let value = terms(&[[42]]);
        for op in [
            Operation::BaseCoefficient(0),
            Operation::Trace,
            Operation::Norm,
            Operation::OrbitCoefficient(1),
        ] {
            assert_eq!(ok(op.apply(&mut model, &rank_one, &value)), value);
        }
        assert!(Operation::BaseCoefficient(1).target(&rank_one).is_err());
        let grade = ok(Grade::new(indices(2), 2, 1));
        assert!(Operation::BaseCoefficient(2)
            .target(&grade)
            .unwrap_err()
            .to_string()
            .contains("negative degree"));
        assert!(Operation::OrbitCoefficient(4).target(&grade).is_err());
        assert!(Operation::Trace
            .apply(&mut model, &grade, &terms(&[[2, 0]]))
            .is_err());
        assert!(Operation::Trace
            .apply(&mut model, &grade, &terms(&[[1, 0], [1, 0]]))
            .is_err());
        assert!(ok(Operation::Norm.apply(&mut model, &grade, &[])).is_empty());
        assert_eq!(
            ok(Operation::OrbitCoefficient(0).apply(&mut model, &grade, &[])),
            unit(2)
        );
        let unit_grade = ok(Grade::new(indices(3), 7, 0));
        for j in 0..=7 {
            assert_eq!(
                ok(Operation::OrbitCoefficient(j).apply(&mut model, &unit_grade, &unit(3))),
                unit(3)
            );
        }
        let too_wide = ok(Grade::new(indices(9), 1, 1));
        let mut z = [0; 9];
        z[0] = 1;
        assert!(Operation::Norm
            .apply(&mut model, &too_wide, &terms(&[z]))
            .unwrap_err()
            .to_string()
            .contains("work limit"));
        assert!(ok(Operation::Trace.apply(&mut model, &too_wide, &terms(&[z]))).is_empty());
        let too_high = ok(Grade::new(indices(3), 3, usize::MAX));
        assert!(Operation::Norm
            .target(&too_high)
            .unwrap_err()
            .to_string()
            .contains("degree is out of range"));
    }
}
