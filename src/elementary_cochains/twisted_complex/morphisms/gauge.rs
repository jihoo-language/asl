//! Integral formal gauges and joint Smith witnesses for their coefficients.

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::rc::Rc;

use super::deformation::{Deformation, Grade};
use super::morse::accumulate_matrix;
use super::{accumulate_composition, basis, check_storage, Accumulators, Basis, Cochain, Hom};
use crate::error::{Error, Result};
use crate::integer_smith::{reduce_with_retained, Matrix, Smith, Track, Vector};
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_poly::Monomial;
use crate::rv_qp_quad::Wide;

// Smith frame entries and native coefficients are i128. These sums can
// contain three such factors, even when the final coefficient is small.
type Integer = Wide<16>;

fn error(detail: &str) -> Error {
    Error::plain(format!("formal gauge {detail}"))
}

pub(super) fn require_grade(source: &Deformation, target: &Deformation) -> Result<()> {
    if source.grade() != target.grade() || !Rc::ptr_eq(source.object(), target.object()) {
        return Err(error(
            "requires jets of the same declared object, character, and order",
        ));
    }
    Ok(())
}

pub(crate) fn jets_equal(
    model: &mut Model,
    left: &Deformation,
    right: &Deformation,
) -> Result<bool> {
    Ok(left.grade() == right.grade()
        && Rc::ptr_eq(left.object(), right.object())
        && (std::ptr::eq(left, right) || left.compare(model, right)?.is_eq()))
}

pub(super) fn polynomial_cells(coefficients: &[Rc<Cochain>]) -> usize {
    coefficients.len()
        + coefficients
            .iter()
            .map(|value| value.cells())
            .sum::<usize>()
}

fn accumulate(
    model: &mut Model,
    sums: &mut Accumulators,
    value: &Cochain,
    negative: bool,
) -> Result<()> {
    let cells = value.cells();
    check_storage(sums.retained + sums.cells + cells)?;
    sums.retained += cells;
    accumulate_matrix(model, sums, value, negative)?;
    sums.retained -= cells;
    Ok(())
}

pub(crate) struct Gauge {
    source: Rc<Deformation>,
    target: Rc<Deformation>,
    coefficients: Vec<Rc<Cochain>>,
}

impl Gauge {
    pub(crate) fn new(
        model: &mut Model,
        source: Rc<Deformation>,
        target: Rc<Deformation>,
        coefficients: Vec<Rc<Cochain>>,
    ) -> Result<Self> {
        Self::new_with_retained(model, source, target, coefficients, 0)
    }

    pub(super) fn new_with_retained(
        model: &mut Model,
        source: Rc<Deformation>,
        target: Rc<Deformation>,
        coefficients: Vec<Rc<Cochain>>,
        retained: usize,
    ) -> Result<Self> {
        let differential = Differential::new(&source, &target, 0)?;
        differential.verify_with_retained(
            model,
            &coefficients,
            source.coefficients(),
            target.coefficients(),
            retained,
        )?;
        Ok(Self {
            source,
            target,
            coefficients,
        })
    }

    pub(crate) fn identity(model: &mut Model, jet: Rc<Deformation>) -> Result<Self> {
        model.spend(1 + jet.grade().order)?;
        let coefficients = vec![Rc::default(); jet.grade().order];
        Ok(Self {
            source: jet.clone(),
            target: jet,
            coefficients,
        })
    }

    pub(crate) fn grade(&self) -> &Grade {
        self.source.grade()
    }

    pub(crate) fn source(&self) -> &Rc<Deformation> {
        &self.source
    }

    pub(crate) fn target(&self) -> &Rc<Deformation> {
        &self.target
    }

    pub(crate) fn coefficients(&self) -> &[Rc<Cochain>] {
        &self.coefficients
    }

    pub(crate) fn coefficient(&self, index: usize) -> Result<&Rc<Cochain>> {
        index
            .checked_sub(1)
            .and_then(|i| self.coefficients.get(i))
            .ok_or_else(|| {
                error(&format!(
                    "coefficient {index} is outside 1..={}",
                    self.grade().order
                ))
            })
    }

    pub(crate) fn persist(self, model: &mut Model) -> Result<Rc<Self>> {
        model.allocate(4 + self.coefficients.len())?;
        Ok(Rc::new(self))
    }

    pub(crate) fn compare(&self, model: &mut Model, other: &Self) -> Result<Ordering> {
        for (left, right) in [(&self.source, &other.source), (&self.target, &other.target)] {
            if !Rc::ptr_eq(left, right) {
                let ordering = left.compare(model, right)?;
                if !ordering.is_eq() {
                    return Ok(ordering);
                }
            }
        }
        for (left, right) in self.coefficients.iter().zip(&other.coefficients) {
            model.spend(1)?;
            if !Rc::ptr_eq(left, right) {
                let ordering = left.compare(model, right)?;
                if !ordering.is_eq() {
                    return Ok(ordering);
                }
            }
        }
        Ok(self.coefficients.len().cmp(&other.coefficients.len()))
    }

    pub(crate) fn compose(&self, model: &mut Model, then: &Self) -> Result<Self> {
        if !jets_equal(model, &self.target, &then.source)? {
            return Err(error("composition requires equal middle jets"));
        }
        let (grade, object) = (self.grade(), self.source.object());
        let retained = object.cells()
            + polynomial_cells(self.source.coefficients())
            + polynomial_cells(self.target.coefficients())
            + polynomial_cells(then.target.coefficients())
            + polynomial_cells(&self.coefficients)
            + polynomial_cells(&then.coefficients);
        let mut coefficients = Vec::with_capacity(grade.order);
        let mut live = retained;
        for m in 1..=grade.order {
            let output = product_coefficient(
                model,
                object,
                grade,
                m,
                &self.coefficients,
                &then.coefficients,
                live,
            )?;
            live += 1 + output.cells();
            check_storage(live)?;
            coefficients.push(output.persist(model)?);
        }
        Self::new(
            model,
            self.source.clone(),
            then.target.clone(),
            coefficients,
        )
    }

    pub(crate) fn inverse(&self, model: &mut Model) -> Result<Self> {
        self.inverse_with_retained(model, 0)
    }

    pub(super) fn inverse_with_retained(&self, model: &mut Model, other_cells: usize) -> Result<Self> {
        let (grade, object) = (self.grade(), self.source.object());
        let mut coefficients: Vec<Rc<Cochain>> = Vec::with_capacity(grade.order);
        let retained = other_cells + object.cells()
            + polynomial_cells(self.source.coefficients())
            + polynomial_cells(self.target.coefficients())
            + polynomial_cells(&self.coefficients);
        let mut live = retained;
        for m in 1..=grade.order {
            let output = grade.hom_grade(m, 0);
            let mut sums = Accumulators::new(live)?;
            accumulate(model, &mut sums, self.coefficient(m)?, true)?;
            for i in 1..m {
                product_term(
                    model,
                    object,
                    grade,
                    &output,
                    &mut sums,
                    (m - i, &self.coefficients[m - i - 1], 0),
                    (i, &coefficients[i - 1], 0),
                    true,
                )?;
            }
            let output = sums.finish(model)?;
            live += 1 + output.cells();
            check_storage(live)?;
            coefficients.push(output.persist(model)?);
        }
        for m in 1..=grade.order {
            for (first, then) in [
                (&self.coefficients, &coefficients),
                (&coefficients, &self.coefficients),
            ] {
                if !product_coefficient(model, object, grade, m, first, then, live)?
                    .slots
                    .is_empty()
                {
                    return Err(error("failed to verify both inverse products"));
                }
            }
        }
        Self::new_with_retained(
            model,
            self.target.clone(),
            self.source.clone(),
            coefficients,
            other_cells,
        )
    }

    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        let cells = polynomial_cells(&self.coefficients);
        if 60 + 45 * cells > MAX_SHOWN_BYTES {
            return Err(error("witness exceeds the output limit"));
        }
        model.spend(cells)?;
        let coefficients: Vec<_> = self.coefficients.iter().map(|value| &value.slots).collect();
        Ok(format!(
            "solvable, coefficients {coefficients:?}, verified = yes"
        ))
    }
}

fn product_term(
    model: &mut Model,
    object: &super::Twist,
    grade: &Grade,
    output: &super::Grade,
    sums: &mut Accumulators,
    first: (usize, &Cochain, i128),
    then: (usize, &Cochain, i128),
    negative: bool,
) -> Result<()> {
    model.spend(1)?;
    if first.1.slots.is_empty() || then.1.slots.is_empty() {
        return Ok(());
    }
    let a = grade.hom_grade(first.0, first.2);
    let b = grade.hom_grade(then.0, then.2);
    accumulate_composition(
        model,
        sums,
        Hom::new(object, object, output)?,
        (Hom::new(object, object, &a)?, first.1),
        (Hom::new(object, object, &b)?, then.1),
        negative,
    )
}

fn product_coefficient(
    model: &mut Model,
    object: &super::Twist,
    grade: &Grade,
    m: usize,
    first: &[Rc<Cochain>],
    then: &[Rc<Cochain>],
    retained: usize,
) -> Result<Cochain> {
    let output = grade.hom_grade(m, 0);
    let mut sums = Accumulators::new(retained)?;
    accumulate(model, &mut sums, &first[m - 1], false)?;
    accumulate(model, &mut sums, &then[m - 1], false)?;
    for i in 1..m {
        product_term(
            model,
            object,
            grade,
            &output,
            &mut sums,
            (m - i, &first[m - i - 1], 0),
            (i, &then[i - 1], 0),
            false,
        )?;
    }
    sums.finish(model)
}

#[derive(Clone, Copy)]
pub(super) struct Differential<'a> {
    source: &'a Deformation,
    target: &'a Deformation,
    degree: i128,
    output_degree: i128,
}

impl<'a> Differential<'a> {
    pub(super) fn new(source: &'a Deformation, target: &'a Deformation, degree: i128) -> Result<Self> {
        require_grade(source, target)?;
        let output_degree = degree
            .checked_add(1)
            .ok_or_else(|| error("homogeneous degree is out of range"))?;
        Ok(Self {
            source,
            target,
            degree,
            output_degree,
        })
    }

    fn grade(self) -> &'a Grade {
        self.source.grade()
    }

    fn object(self) -> &'a super::Twist {
        self.source.object()
    }

    fn cells(self) -> usize {
        self.object().cells()
            + polynomial_cells(self.source.coefficients())
            + if std::ptr::eq(self.source, self.target) {
                0
            } else {
                polynomial_cells(self.target.coefficients())
            }
    }

    // The (m,s) block of D_B W - (-1)^degree W D_A.
    pub(super) fn block(
        self,
        model: &mut Model,
        sums: &mut Accumulators,
        m: usize,
        s: usize,
        entry: &Cochain,
    ) -> Result<()> {
        let grade = self.grade();
        let object = self.object();
        if m == s {
            let input = grade.hom_grade(s, self.degree);
            return Hom::new(object, object, &input)?.accumulate_differential(model, entry, sums);
        }
        let i = m - s;
        let output = grade.hom_grade(m, self.output_degree);
        product_term(
            model,
            object,
            grade,
            &output,
            sums,
            (s, entry, self.degree),
            (i, self.target.coefficient(i)?, 1),
            false,
        )?;
        product_term(
            model,
            object,
            grade,
            &output,
            sums,
            (i, self.source.coefficient(i)?, 1),
            (s, entry, self.degree),
            self.degree & 1 == 0,
        )
    }

    fn verify(
        self,
        model: &mut Model,
        coefficients: &[Rc<Cochain>],
        positive: &[Rc<Cochain>],
        negative: &[Rc<Cochain>],
    ) -> Result<()> {
        self.verify_with_retained(model, coefficients, positive, negative, 0)
    }

    pub(super) fn verify_with_retained(
        self,
        model: &mut Model,
        coefficients: &[Rc<Cochain>],
        positive: &[Rc<Cochain>],
        negative: &[Rc<Cochain>],
        other_cells: usize,
    ) -> Result<()> {
        let order = self.grade().order;
        if coefficients.len() != order || positive.len() != order || negative.len() != order {
            return Err(error("order and coefficient count disagree"));
        }
        let retained = other_cells + self.cells()
            + polynomial_cells(coefficients)
            + polynomial_cells(positive)
            + polynomial_cells(negative);
        for m in 1..=order {
            let mut sums = Accumulators::new(retained)?;
            for (j, entry) in coefficients[..m].iter().enumerate() {
                self.block(model, &mut sums, m, j + 1, entry)?;
            }
            accumulate(model, &mut sums, &positive[m - 1], true)?;
            accumulate(model, &mut sums, &negative[m - 1], false)?;
            if !sums.finish(model)?.slots.is_empty() {
                return Err(error(&format!("equation fails at order {m}")));
            }
        }
        Ok(())
    }
}

struct System<'a> {
    differential: Differential<'a>,
    variables: Basis,
    equations: Basis,
    left: Vector,
    right: Vector,
    retained: usize,
}

impl<'a> System<'a> {
    fn build(
        model: &mut Model,
        differential: Differential<'a>,
        positive: &[Rc<Cochain>],
        negative: &[Rc<Cochain>],
    ) -> Result<Self> {
        let order = differential.grade().order;
        if positive.len() != order || negative.len() != order {
            return Err(error(
                "order and right-hand-side coefficient count disagree",
            ));
        }
        let object = differential.object();
        let variable_grade = differential.grade().hom_grade(1, differential.degree);
        let equation_grade = differential
            .grade()
            .hom_grade(1, differential.output_degree);
        let retained =
            differential.cells() + polynomial_cells(positive) + polynomial_cells(negative);
        let mut reserve = retained;
        // The rank, shifts and total degree determine the monomial basis.
        // Changing the character changes D, with the same coefficient positions.
        let variables = basis(
            model,
            Hom::new(object, object, &variable_grade)?,
            &mut reserve,
            1,
        )?;
        let equations = basis(
            model,
            Hom::new(object, object, &equation_grade)?,
            &mut reserve,
            1,
        )?;
        let stored = retained
            + variables.cells(object.indices().len())
            + equations.cells(object.indices().len());
        let rows = order * equations.len();
        let columns = order * variables.len();
        check_storage(stored + 12 * (rows + columns))?;
        let left = block_coordinates(model, &equations, positive, stored)?;
        let right = block_coordinates(model, &equations, negative, stored + 6 * left.len())?;
        let retained = stored + 6 * (left.len() + right.len());
        check_storage(retained)?;
        Ok(Self {
            differential,
            variables,
            equations,
            left,
            right,
            retained,
        })
    }

    fn rows(&self) -> usize {
        self.differential.grade().order * self.equations.len()
    }

    fn columns(&self) -> usize {
        self.differential.grade().order * self.variables.len()
    }

    fn column(&self, model: &mut Model, index: usize, external: usize) -> Result<Vector> {
        let n = self.variables.len();
        let s = index / n + 1;
        let (slot, powers) = self.variables.term(index % n)?;
        let entry = Cochain::in_slot(slot, [(powers.clone(), 1)].into());
        let base = self.retained + external + entry.cells();
        let mut column = Vector::new();
        for m in s..=self.differential.grade().order {
            let live = base + 6 * column.len();
            let mut sums = Accumulators::new(live)?;
            self.differential.block(model, &mut sums, m, s, &entry)?;
            let value = sums.finish(model)?;
            let block = self.equations.coordinates(model, &value, live)?;
            let offset = (m - 1) * self.equations.len();
            check_storage(live + 6 * block.len())?;
            column.extend(block.into_iter().map(|(row, value)| (offset + row, value)));
        }
        Ok(column)
    }

    fn smith(&self, model: &mut Model) -> Result<Smith> {
        let mut matrix = Matrix::new(model, self.rows(), self.columns())?;
        for j in 0..self.columns() {
            let column = self.column(model, j, matrix.cells())?;
            let temporary = self.retained + 6 * column.len();
            for (i, value) in column {
                check_storage(temporary + matrix.cells() + 12)?;
                matrix.write(model, i, j, value)?;
            }
        }
        reduce_with_retained(
            model,
            matrix,
            Track::Coordinate,
            Track::Basis,
            self.retained,
        )
    }

    fn obstruction(
        &self,
        model: &mut Model,
        row: &Vector,
        modulus: Option<i128>,
        pairing: Integer,
        external: usize,
    ) -> Result<Detector> {
        for j in 0..self.columns() {
            let column = self.column(model, j, external)?;
            let value = dot(model, row, &column)?;
            if separates(model, value, modulus)? {
                return Err(error(
                    "Smith detector failed to annihilate an original column",
                ));
            }
        }
        let verified = dot(model, row, &self.left)?.add(dot(model, row, &self.right)?.negate())?;
        if !separates(model, verified, modulus)? || !verified.add(pairing.negate())?.is_zero() {
            return Err(error(
                "Smith detector failed to pair with the right hand side",
            ));
        }
        let width = self.equations.len();
        let output = self
            .differential
            .grade()
            .hom_grade(1, self.differential.output_degree);
        let object = self.differential.object();
        let hom = Hom::new(object, object, &output)?;
        check_storage(self.retained + external + (7 + object.indices().len()) * row.len())?;
        let mut coordinates = Vec::with_capacity(row.len());
        for (&index, &coefficient) in row {
            let (slot, powers) = self.equations.term(index % width)?;
            let (i, j) = hom.coordinates(slot)?;
            model.spend(1 + powers.len())?;
            coordinates.push((1 + index / width, i, j, powers.clone(), coefficient));
        }
        Ok(Detector {
            modulus,
            pairing: decimal(model, pairing)?,
            coordinates,
        })
    }

    fn reconstruct(
        &self,
        model: &mut Model,
        smith: &Smith,
        input: Vec<(usize, Integer)>,
        live: usize,
    ) -> Result<Vec<Rc<Cochain>>> {
        let live = live + 20 * input.len();
        let mut wide: BTreeMap<usize, Integer> = BTreeMap::new();
        for (pivot, factor) in input {
            let column = smith.columns.basis(pivot);
            for (&index, &coefficient) in column {
                model.spend(32 + wide.len().max(1).ilog2() as usize)?;
                let term = factor.multiply(coefficient)?;
                let value = match wide.get(&index) {
                    Some(old) => old.add(term)?,
                    None => term,
                };
                if value.is_zero() {
                    wide.remove(&index);
                } else {
                    check_storage(live + 22 * (wide.len() + 1))?;
                    wide.insert(index, value);
                }
            }
        }
        let n = self.variables.len();
        let size = self.differential.object().indices().len();
        let mut live = live + 22 * wide.len();
        let mut result = Vec::with_capacity(self.differential.grade().order);
        for m in 0..self.differential.grade().order {
            let mut block = Vector::new();
            for (&index, &value) in wide.range(m * n..(m + 1) * n) {
                model.spend(1)?;
                check_storage(live + 6 * (block.len() + 1))?;
                block.insert(
                    index - m * n,
                    value.signed().ok_or_else(|| {
                        error("solution coefficient exceeds the signed 128-bit range")
                    })?,
                );
            }
            let value = self.variables.cochain(model, &block, live, size)?;
            live += 1 + value.cells();
            check_storage(live)?;
            result.push(value.persist(model)?);
        }
        Ok(result)
    }
}

fn block_coordinates(
    model: &mut Model,
    basis: &Basis,
    coefficients: &[Rc<Cochain>],
    retained: usize,
) -> Result<Vector> {
    let mut result = Vector::new();
    for (i, coefficient) in coefficients.iter().enumerate() {
        let live = retained + 6 * result.len();
        let block = basis.coordinates(model, coefficient, live)?;
        let start = i * basis.len();
        check_storage(live + 6 * block.len())?;
        result.extend(block.into_iter().map(|(j, value)| (start + j, value)));
    }
    Ok(result)
}

fn dot(model: &mut Model, left: &Vector, right: &Vector) -> Result<Integer> {
    let (left, right) = if left.len() <= right.len() {
        (left, right)
    } else {
        (right, left)
    };
    let mut result = Integer::from_i128(0);
    model.spend(left.len() * (1 + right.len().max(1).ilog2() as usize))?;
    for (index, &coefficient) in left {
        if let Some(&other) = right.get(index) {
            model.spend(32)?;
            result = result.add(Integer::product(coefficient, other))?;
        }
    }
    Ok(result)
}

fn separates(model: &mut Model, pairing: Integer, modulus: Option<i128>) -> Result<bool> {
    match modulus {
        None => Ok(!pairing.is_zero()),
        Some(modulus) => {
            let (_, remainder) = pairing.magnitude.divide(model, modulus as u128)?;
            Ok(remainder != 0)
        }
    }
}

fn decimal(model: &mut Model, value: Integer) -> Result<String> {
    if let Some(value) = value.signed() {
        return Ok(value.to_string());
    }
    let mut n = value.magnitude;
    let mut digits = Vec::new();
    while !n.is_zero() {
        model.spend(16)?;
        let (quotient, digit) = n.divide_u32(10);
        n = quotient;
        digits.push((b'0' + digit as u8) as char);
    }
    if value.negative {
        digits.push('-');
    }
    Ok(digits.into_iter().rev().collect())
}

pub(crate) struct Detector {
    modulus: Option<i128>,
    pairing: String,
    // Order, matrix row, matrix column, exponents, and dual coefficient.
    coordinates: Vec<(usize, usize, usize, Monomial, i128)>,
}

impl Detector {
    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        let cells = self
            .coordinates
            .iter()
            .map(|(_, _, _, powers, _)| 7 + powers.len())
            .sum::<usize>();
        if 180 + 26 * cells > MAX_SHOWN_BYTES {
            return Err(error("detector report exceeds the output limit"));
        }
        model.spend(cells)?;
        let ring = self
            .modulus
            .map_or_else(|| "over Z".into(), |d| format!("modulo {d}"));
        Ok(format!(
            "incompatible, detector {ring}, pairing {}, row {:?}, all columns verified",
            self.pairing, self.coordinates
        ))
    }
}

pub(crate) enum LinearDecision {
    Solution(Vec<Rc<Cochain>>),
    Obstruction(Detector),
}

// Solve all positive-order coefficients of a twisted Hom cochain at once.
// The right side is passed as a difference so its integral coordinates are
// paired in wide precision before any narrowing.
pub(crate) fn solve_linear(
    model: &mut Model,
    source: &Deformation,
    target: &Deformation,
    degree: i128,
    positive: &[Rc<Cochain>],
    negative: &[Rc<Cochain>],
) -> Result<LinearDecision> {
    let differential = Differential::new(source, target, degree)?;
    if differential.grade().order == 0 {
        differential.verify(model, &[], positive, negative)?;
        return Ok(LinearDecision::Solution(Vec::new()));
    }
    let system = System::build(model, differential, positive, negative)?;
    let smith = system.smith(model)?;
    let frame = smith.rows.cells() + smith.columns.cells() + 2 * smith.factors.len();
    let live = system.retained + frame;
    let mut coordinates = Vec::new();
    for i in 0..system.rows() {
        let row = smith.rows.coordinate(i);
        let pairing =
            dot(model, row, &system.left)?.add(dot(model, row, &system.right)?.negate())?;
        if pairing.is_zero() {
            continue;
        }
        let modulus = smith.factors.get(i).copied();
        if let Some(modulus) = modulus {
            let (quotient, residue) = pairing.magnitude.divide(model, modulus as u128)?;
            if residue == 0 {
                check_storage(live + 20 * (coordinates.len() + 1))?;
                coordinates.push((
                    i,
                    Integer {
                        magnitude: quotient,
                        negative: pairing.negative,
                    },
                ));
                continue;
            }
        }
        let detector =
            system.obstruction(model, row, modulus, pairing, frame + 20 * coordinates.len())?;
        return Ok(LinearDecision::Obstruction(detector));
    }
    let coefficients = system.reconstruct(model, &smith, coordinates, live)?;
    drop((system, smith));
    differential.verify(model, &coefficients, positive, negative)?;
    Ok(LinearDecision::Solution(coefficients))
}

pub(crate) enum Decision {
    Gauge(Gauge),
    Obstruction(Detector),
}

pub(crate) fn solve(
    model: &mut Model,
    source: Rc<Deformation>,
    target: Rc<Deformation>,
) -> Result<Decision> {
    if jets_equal(model, &source, &target)? {
        let mut gauge = Gauge::identity(model, source)?;
        gauge.target = target;
        return Ok(Decision::Gauge(gauge));
    }
    match solve_linear(
        model,
        &source,
        &target,
        0,
        source.coefficients(),
        target.coefficients(),
    )? {
        LinearDecision::Solution(coefficients) => Ok(Decision::Gauge(Gauge {
            source,
            target,
            coefficients,
        })),
        LinearDecision::Obstruction(detector) => Ok(Decision::Obstruction(detector)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::{self as eab, twisted_complex::Entry};

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn object(
        model: &mut Model,
        width: usize,
        shifts: &[usize],
        base: i128,
    ) -> Rc<super::super::Twist> {
        let indices = (0..width).collect::<Vec<_>>().into();
        let grade = ok(eab::Grade::new(indices, 0, 0));
        let entries = if base == 0 {
            Vec::new()
        } else {
            vec![Entry {
                row: 0,
                column: 1,
                grade: grade.clone(),
                cochain: ok(eab::literal(model, &grade, vec![0; width], base)),
            }]
        };
        Rc::new(ok(super::super::Twist::new(
            model,
            grade.indices,
            shifts.iter().map(|&shift| (shift, 0)).collect(),
            entries,
        )))
    }

    fn matrix(size: usize, entries: &[(usize, usize, i128, &[usize])]) -> Rc<Cochain> {
        let mut slots: Vec<_> = entries
            .iter()
            .filter(|&&(_, _, coefficient, _)| coefficient != 0)
            .map(|&(row, column, coefficient, powers)| {
                (row * size + column, [(powers.into(), coefficient)].into())
            })
            .collect();
        slots.sort_unstable_by_key(|(key, _)| *key);
        Rc::new(Cochain { slots })
    }

    fn jet(
        model: &mut Model,
        object: &Rc<super::super::Twist>,
        character: usize,
        values: Vec<Rc<Cochain>>,
    ) -> Rc<Deformation> {
        let grade = ok(Grade::new("K".into(), object, character, values.len()));
        Rc::new(ok(Deformation::new(model, object.clone(), grade, values)))
    }

    fn edge_jet(
        model: &mut Model,
        object: &Rc<super::super::Twist>,
        terms: &[i128],
    ) -> Rc<Deformation> {
        jet(
            model,
            object,
            0,
            terms
                .iter()
                .map(|&coefficient| matrix(2, &[(0, 1, coefficient, &[])]))
                .collect(),
        )
    }

    fn solved(result: Result<Decision>) -> Gauge {
        match ok(result) {
            Decision::Gauge(gauge) => gauge,
            Decision::Obstruction(_) => panic!("expected a gauge"),
        }
    }

    #[test]
    fn lower_coefficients_can_be_forced_by_higher_orders_and_detectors_are_integral() {
        let mut model = Model::new();
        let k = object(&mut model, 0, &[1, 0], 0);
        let a = edge_jet(&mut model, &k, &[6, 0]);
        let b = edge_jet(&mut model, &k, &[6, 6]);
        let bad = edge_jet(&mut model, &k, &[6, 2]);
        let zero = Rc::default();
        let failure = Gauge::new(&mut model, a.clone(), b.clone(), vec![zero; 2])
            .err()
            .unwrap();
        assert!(failure.message.contains("fails at order 2"));
        let manual = vec![matrix(2, &[(0, 0, 1, &[])]), Rc::default()];
        let explicit = ok(Gauge::new(&mut model, a.clone(), b.clone(), manual));
        let computed = solved(solve(&mut model, a.clone(), b.clone()));
        assert!(!ok(computed.coefficient(1)).slots.is_empty());
        let again = solved(solve(&mut model, a.clone(), b.clone()));
        assert!(ok(computed.compare(&mut model, &again)).is_eq());
        let inverse = ok(computed.inverse(&mut model));
        let identity = ok(Gauge::identity(&mut model, a.clone()));
        assert!(
            ok(ok(computed.compose(&mut model, &inverse)).compare(&mut model, &identity)).is_eq()
        );
        assert!(explicit.compose(&mut model, &identity).is_err());
        let b_copy = edge_jet(&mut model, &k, &[6, 6]);
        let identity_b = solved(solve(&mut model, b.clone(), b_copy.clone()));
        assert!(Rc::ptr_eq(identity_b.target(), &b_copy));
        let composed = ok(computed.compose(&mut model, &identity_b));
        assert!(ok(computed.compare(&mut model, &composed)).is_eq());

        let Decision::Obstruction(detector) = ok(solve(&mut model, a.clone(), bad)) else {
            panic!("expected the modulus-six obstruction")
        };
        assert_eq!(detector.modulus, Some(6));
        assert!(["2", "-2"].contains(&detector.pairing.as_str()));
        assert_eq!(detector.coordinates.len(), 1);
        let (order, row, column, powers, coefficient) = &detector.coordinates[0];
        assert_eq!(
            (*order, *row, *column, powers.len(), coefficient.abs()),
            (2, 0, 1, 0, 1)
        );
        let incompatible = edge_jet(&mut model, &k, &[5, 6]);
        let Decision::Obstruction(detector) = ok(solve(&mut model, a, incompatible)) else {
            panic!("expected a free detector")
        };
        assert_eq!(detector.modulus, None);
        assert!(["1", "-1"].contains(&detector.pairing.as_str()));
    }

    #[test]
    fn truncated_gauges_are_noncommutative_and_order_zero_has_only_identity() {
        let mut model = Model::new();
        let k = object(&mut model, 0, &[0, 0], 0);
        let a = jet(&mut model, &k, 0, vec![Rc::default(); 2]);
        let u = ok(Gauge::new(
            &mut model,
            a.clone(),
            a.clone(),
            vec![matrix(2, &[(0, 1, 1, &[])]), Rc::default()],
        ));
        let v = ok(Gauge::new(
            &mut model,
            a.clone(),
            a.clone(),
            vec![matrix(2, &[(1, 0, 1, &[])]), Rc::default()],
        ));
        let ui = ok(u.inverse(&mut model));
        let vi = ok(v.inverse(&mut model));
        let product = ok(vi.compose(&mut model, &ui));
        let product = ok(product.compose(&mut model, &v));
        let commutator = ok(product.compose(&mut model, &u));
        assert!(ok(commutator.coefficient(1)).slots.is_empty());
        assert_eq!(
            ok(commutator.coefficient(2)),
            &matrix(2, &[(0, 0, 1, &[]), (1, 1, -1, &[])])
        );
        let a = jet(&mut model, &k, 0, Vec::new());
        let empty = solved(solve(&mut model, a.clone(), a));
        assert!(empty.coefficients().is_empty());
        assert!(ok(ok(empty.inverse(&mut model)).compare(&mut model, &empty)).is_eq());
    }

    #[test]
    fn convolution_cancels_wide_products_before_narrowing() {
        let mut model = Model::new();
        let k = object(&mut model, 0, &[0], 0);
        let a = jet(&mut model, &k, 0, vec![Rc::default(); 2]);
        let large = matrix(1, &[(0, 0, i128::MAX, &[])]);
        let first = ok(Gauge::new(
            &mut model,
            a.clone(),
            a.clone(),
            vec![large.clone(); 2],
        ));
        let second = ok(Gauge::new(
            &mut model,
            a.clone(),
            a,
            vec![matrix(1, &[(0, 0, -2, &[])]), large],
        ));
        let product = ok(first.compose(&mut model, &second));
        assert_eq!(
            ok(product.coefficient(1)),
            &matrix(1, &[(0, 0, i128::MAX - 2, &[])])
        );
        assert!(ok(product.coefficient(2)).slots.is_empty());
    }

    #[test]
    fn nontrivial_character_and_wide_right_hand_side_remain_exact() {
        let mut model = Model::new();
        let k = object(&mut model, 1, &[0], 0);
        let a = jet(&mut model, &k, 1, vec![Rc::default()]);
        let b = jet(&mut model, &k, 1, vec![matrix(1, &[(0, 0, 2, &[1])])]);
        let computed = solved(solve(&mut model, a, b));
        assert_eq!(computed.grade().hom_grade(1, 0).twist, 1);
        assert_eq!(ok(computed.coefficient(1)), &matrix(1, &[(0, 0, -1, &[0])]));
        assert_eq!(
            ok(ok(computed.inverse(&mut model)).coefficient(1)),
            &matrix(1, &[(0, 0, 1, &[0])])
        );

        let large = i128::MAX;
        let k = object(&mut model, 0, &[1, 0], large);
        let a = edge_jet(&mut model, &k, &[large]);
        let b = edge_jet(&mut model, &k, &[-large]);
        let gauge = solved(solve(&mut model, a, b));
        let total: i128 = ok(gauge.coefficient(1))
            .slots
            .iter()
            .flat_map(|(_, terms)| terms.iter())
            .map(|(_, c)| c.abs())
            .sum();
        assert_eq!(total, 2);
    }

    #[test]
    fn the_same_affine_system_checks_odd_degree_homotopies() {
        let mut model = Model::new();
        let k = object(&mut model, 0, &[1, 0], 0);
        let a = edge_jet(&mut model, &k, &[6, 0]);
        let zero = vec![Rc::default(); 2];
        let rhs = vec![Rc::default(), matrix(2, &[(0, 0, 6, &[]), (1, 1, 6, &[])])];
        let LinearDecision::Solution(coefficients) =
            ok(solve_linear(&mut model, &a, &a, -1, &rhs, &zero))
        else {
            panic!("expected an odd relative Hom primitive")
        };
        assert_eq!(coefficients[0], matrix(2, &[(1, 0, 1, &[])]));
        assert!(coefficients[1].slots.is_empty());
    }
}
