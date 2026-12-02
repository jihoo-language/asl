//! Relative connecting obstructions modulo all integral changes of the antecedent.

use std::collections::BTreeMap;
use std::fmt::Write;
use std::rc::Rc;

use super::super::{Cochain, Group, Twist};
use super::{Filtration, Slice};
use crate::elementary_cochains::{check_storage, cohomology, degree_error, Grade as TopGrade};
use crate::error::{Error, Result};
use crate::integer_smith::{
    self as smith, arithmetic, tracked::Class, Matrix, Smith, Track, Vector,
};
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_qp_quad::{mul_mod, Wide};

type WideVector = BTreeMap<usize, Wide<9>>;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Transition {
    pub(crate) higher: usize,
    pub(crate) lower: usize,
    pub(crate) degree: usize,
    pub(crate) twist: usize,
}

pub(crate) fn transition(
    filtration: &Filtration,
    threshold: usize,
    top: &TopGrade,
) -> Result<Transition> {
    let lower = filtration.canonical_level(threshold)?;
    let index = filtration.levels().partition_point(|&level| level > lower);
    let higher = index
        .checked_sub(1)
        .map(|i| filtration.levels()[i])
        .ok_or_else(|| {
            Error::plain("twisted connecting obstruction requires a preceding higher threshold")
        })?;
    let (degree, twist) = filtration.degree_for(top)?;
    degree.checked_add(1).ok_or_else(degree_error)?;
    Ok(Transition {
        higher,
        lower,
        degree,
        twist,
    })
}

#[derive(Clone, Copy)]
struct Frame<'a> {
    free: usize,
    torsion: &'a [i128],
}

impl<'a> Frame<'a> {
    fn of(group: &'a Group) -> Self {
        Self {
            free: group.free_rank(),
            torsion: group.torsion(),
        }
    }

    fn width(self) -> usize {
        self.free + self.torsion.len()
    }

    fn coordinates(self, model: &mut Model, class: &Class) -> Result<Vector> {
        model.spend(1 + class.free.len() + class.torsion.len())?;
        if class.free.keys().any(|&index| index >= self.free)
            || class.torsion.iter().any(|(&index, &value)| {
                !self
                    .torsion
                    .get(index)
                    .is_some_and(|&order| (1..order).contains(&value))
            })
        {
            return Err(identity_error("canonical Smith coordinates"));
        }
        Ok(class
            .free
            .iter()
            .map(|(&i, &x)| (i, x))
            .chain(class.torsion.iter().map(|(&i, &x)| (self.free + i, x)))
            .collect())
    }

    fn class(self, model: &mut Model, vector: &Vector) -> Result<Class> {
        model.spend(1 + vector.len())?;
        let mut result = Class::default();
        for (&index, &value) in vector.range(..self.width()) {
            if index < self.free {
                if value != 0 {
                    result.free.insert(index, value);
                }
            } else {
                let index = index - self.free;
                let value = value.rem_euclid(self.torsion[index]);
                if value != 0 {
                    result.torsion.insert(index, value);
                }
            }
        }
        Ok(result)
    }

    fn relations(
        self,
        model: &mut Model,
        matrix: &mut Matrix,
        first: usize,
        sign: i128,
    ) -> Result<()> {
        for (index, &order) in self.torsion.iter().enumerate() {
            matrix.write(model, self.free + index, first + index, sign * order)?;
        }
        Ok(())
    }
}

struct Layer {
    twist: Rc<Twist>,
    slots: Vec<usize>,
}

impl Layer {
    fn build(model: &mut Model, higher: &Slice, lower: &Slice) -> Result<Self> {
        model
            .spend(1 + lower.slots().len() * (1 + higher.slots().len().max(1).ilog2() as usize))?;
        let slots: Vec<_> = lower
            .slots()
            .iter()
            .enumerate()
            .filter_map(|(i, slot)| higher.slots().binary_search(slot).is_err().then_some(i))
            .collect();
        if slots.is_empty() {
            return Err(identity_error("nonempty adjacent layer"));
        }
        let twist = Slice::induced(model, lower.twist(), &slots)?;
        Ok(Self { twist, slots })
    }

    fn project(&self, model: &mut Model, cochain: &Cochain) -> Result<Cochain> {
        model.spend(1 + cochain.slots.len() * (1 + self.slots.len().max(1).ilog2() as usize))?;
        let slots = cochain
            .slots
            .iter()
            .map(|(slot, support)| {
                let index = self.slots.binary_search(slot).map_err(|_| {
                    identity_error("connecting differential supported on the new layer")
                })?;
                Ok((index, support.clone()))
            })
            .collect::<Result<_>>()?;
        Ok(Cochain { slots })
    }

    fn embed(&self, model: &mut Model, cochain: &Cochain) -> Result<Cochain> {
        relabel(model, cochain, &self.slots)
    }
}

fn relabel(model: &mut Model, cochain: &Cochain, slots: &[usize]) -> Result<Cochain> {
    model.spend(1 + cochain.slots.len())?;
    check_storage(2 * cochain.cells())?;
    let slots = cochain
        .slots
        .iter()
        .map(|(slot, support)| {
            let index = *slots
                .get(*slot)
                .ok_or_else(|| identity_error("cochain slot reindexing"))?;
            Ok((index, support.clone()))
        })
        .collect::<Result<_>>()?;
    Ok(Cochain { slots })
}

struct Adjacent {
    transition: Transition,
    higher: Slice,
    lower: Slice,
    layer: Layer,
    previous_group: Group,
    layer_group: Group,
    native_group: cohomology::Group,
}

impl Adjacent {
    fn build(
        model: &mut Model,
        filtration: &Filtration,
        transition: Transition,
        top: &TopGrade,
    ) -> Result<Self> {
        let higher = filtration.slice(model, transition.higher)?;
        let lower = filtration.slice(model, transition.lower)?;
        let layer = Layer::build(model, &higher, &lower)?;
        let previous_group = Group::build(
            model,
            higher.twist().clone(),
            transition.degree,
            transition.twist,
        )?;
        let layer_group = Group::build(
            model,
            layer.twist.clone(),
            transition.degree + 1,
            transition.twist,
        )?;
        let native_group = cohomology::Group::build(model, top)?;
        let result = Self {
            transition,
            higher,
            lower,
            layer,
            previous_group,
            layer_group,
            native_group,
        };
        check_storage(result.cells())?;
        Ok(result)
    }

    fn cells(&self) -> usize {
        self.previous_group.cells()
            + self.layer_group.cells()
            + self.lower.twist().cells()
            + self.native_group.storage()
    }

    fn top(&self, model: &mut Model, higher_cochain: &Cochain) -> Result<Class> {
        self.native_group
            .project(model, &higher_cochain.component(self.higher.top()))
    }

    fn connect(
        &self,
        model: &mut Model,
        higher_cochain: &Cochain,
    ) -> Result<(Cochain, Cochain, Class)> {
        let lifted = self
            .lower
            .zero_extend_from(model, &self.higher, higher_cochain)?;
        let differential = self.lower.twist().differential_retained(
            model,
            self.transition.degree,
            self.transition.twist,
            &lifted,
            self.cells(),
        )?;
        let connecting = self.layer.project(model, &differential)?;
        let class = self.layer_group.project(model, &connecting)?;
        Ok((lifted, connecting, class))
    }

    fn kernel(&self, model: &mut Model) -> Result<Vec<Direction>> {
        let previous = Frame::of(&self.previous_group);
        let native = Frame {
            free: self.native_group.free_rank(),
            torsion: self.native_group.torsion(),
        };
        // Projection onto the first block of ker [pi | -relations] gives
        // precisely the integral representatives of the kernel in H(U).
        let width = previous.width() + native.torsion.len();
        let mut matrix = Matrix::new(model, native.width(), width)?;
        native.relations(model, &mut matrix, previous.width(), -1)?;
        for index in 0..previous.width() {
            let class = self.previous_group.generator(index)?;
            let representative = self.previous_group.representative(model, &class)?;
            let projection = self.top(model, &representative)?;
            for (row, value) in native.coordinates(model, &projection)? {
                check_storage(self.cells() + matrix.cells())?;
                matrix.write(model, row, index, value)?;
            }
        }
        check_storage(self.cells() + matrix.cells() + 9 * width)?;
        let kernel = smith::reduce(model, matrix, Track::None, Track::Basis)?;
        let retained = self.cells() + kernel.columns.cells() + kernel.factors.len();
        let layer = Frame::of(&self.layer_group);
        let mut directions = Vec::new();
        let mut cells = retained;
        for index in kernel.factors.len()..width {
            let adjustment = previous.class(model, kernel.columns.basis(index))?;
            if adjustment == Class::default() {
                continue;
            }
            let representative = self.previous_group.representative(model, &adjustment)?;
            if self.top(model, &representative)? != Class::default() {
                return Err(identity_error("Smith antecedent-kernel projection"));
            }
            let (_, _, class) = self.connect(model, &representative)?;
            let image = layer.coordinates(model, &class)?;
            cells += 4 + cohomology::class_cells(&adjustment) + 6 * image.len();
            check_storage(cells)?;
            directions.push(Direction { adjustment, image });
        }
        Ok(directions)
    }
}

struct Direction {
    adjustment: Class,
    image: Vector,
}

pub(crate) enum Analysis {
    NoPrior(Transition),
    Relative(Certificate),
}

pub(crate) struct Certificate {
    transition: Transition,
    antecedent: Class,
    representative: Cochain,
    connecting: Cochain,
    layer_class: Class,
    directions: usize,
    quotient_free: usize,
    quotient_torsion: Vec<i128>,
    residue: Class,
    residue_order: Option<i128>,
    outcome: Outcome,
}

enum Outcome {
    Blocked(Detector),
    Closed {
        adjusted: Class,
        primitive: Cochain,
        cochain: Cochain,
        original: Cochain,
    },
}

struct Detector {
    functional: Vector,
    modulus: Option<i128>,
    value: i128,
}

fn identity_error(name: &str) -> Error {
    Error::plain(format!(
        "twisted connecting obstruction failed the {name} identity"
    ))
}

fn dot(model: &mut Model, left: &Vector, right: &Vector) -> Result<Wide<9>> {
    let (small, large) = if left.len() <= right.len() {
        (left, right)
    } else {
        (right, left)
    };
    model.spend(1 + small.len() * (1 + large.len().max(1).ilog2() as usize))?;
    let mut value = Wide::from_i128(0);
    for (index, left) in small {
        if let Some(right) = large.get(index) {
            value = value.add(Wide::product(*left, *right))?;
        }
    }
    Ok(value)
}

fn product_mod(model: &mut Model, a: i128, b: i128, modulus: i128) -> Result<i128> {
    if let Some(product) = a.checked_mul(b) {
        return Ok(product.rem_euclid(modulus));
    }
    Ok(mul_mod(
        model,
        a.rem_euclid(modulus) as u128,
        b.rem_euclid(modulus) as u128,
        modulus as u128,
    )? as i128)
}

fn evaluated(
    model: &mut Model,
    form: &Vector,
    vector: &Vector,
    modulus: Option<i128>,
) -> Result<i128> {
    let value = dot(model, form, vector)?;
    match (value.signed(), modulus) {
        (Some(value), Some(modulus)) => Ok(value.rem_euclid(modulus)),
        (Some(value), None) => Ok(value),
        (None, None) => Err(arithmetic()),
        (None, Some(modulus)) => {
            let mut residue = 0u128;
            model.spend(1 + form.len() * (1 + vector.len().max(1).ilog2() as usize))?;
            for (index, left) in form {
                if let Some(right) = vector.get(index) {
                    residue = (residue + product_mod(model, *left, *right, modulus)? as u128)
                        % modulus as u128;
                }
            }
            Ok(residue as i128)
        }
    }
}

fn quotient(
    model: &mut Model,
    frame: Frame<'_>,
    directions: &[Direction],
    retained: usize,
) -> Result<Smith> {
    let width = frame.torsion.len() + directions.len();
    let mut matrix = Matrix::new(model, frame.width(), width)?;
    frame.relations(model, &mut matrix, 0, 1)?;
    for (column, direction) in directions.iter().enumerate() {
        for (&row, &value) in &direction.image {
            check_storage(retained + matrix.cells())?;
            matrix.write(model, row, frame.torsion.len() + column, value)?;
        }
    }
    check_storage(retained + matrix.cells() + 9 * (frame.width() + width))?;
    smith::reduce(model, matrix, Track::Coordinate, Track::Basis)
}

fn inspect_residue(
    model: &mut Model,
    frame: Frame<'_>,
    quotient: &Smith,
    vector: &Vector,
    directions: &[Direction],
) -> Result<(Class, Option<Detector>)> {
    let first = quotient.factors.partition_point(|&order| order == 1);
    let mut residue = Class::default();
    let mut detector = None;
    for index in first..frame.width() {
        let modulus = quotient.factors.get(index).copied();
        let row = quotient.rows.coordinate(index);
        let value = evaluated(model, row, vector, modulus)?;
        if value == 0 {
            continue;
        }
        if modulus.is_some() {
            residue.torsion.insert(index - first, value);
        } else {
            residue.free.insert(index - quotient.factors.len(), value);
        }
        if detector.is_none() {
            for (index, &order) in frame.torsion.iter().enumerate() {
                let relation = Vector::from([(frame.free + index, order)]);
                if evaluated(model, row, &relation, modulus)? != 0 {
                    return Err(identity_error(
                        "detector vanishes on layer torsion relations",
                    ));
                }
            }
            for direction in directions {
                if evaluated(model, row, &direction.image, modulus)? != 0 {
                    return Err(identity_error(
                        "detector vanishes on every connecting indeterminacy",
                    ));
                }
            }
            detector = Some(Detector {
                functional: row.clone(),
                modulus,
                value,
            });
        }
    }
    Ok((residue, detector))
}

fn class_order(model: &mut Model, residue: &Class, torsion: &[i128]) -> Result<Option<i128>> {
    fn gcd(model: &mut Model, mut left: i128, mut right: i128) -> Result<i128> {
        while right != 0 {
            model.spend(1)?;
            (left, right) = (right, left % right);
        }
        Ok(left)
    }

    if !residue.free.is_empty() {
        return Ok(None);
    }
    let mut order = 1i128;
    for (&index, &coefficient) in &residue.torsion {
        let modulus = torsion[index];
        let factor = modulus / gcd(model, modulus, coefficient)?;
        order = (order / gcd(model, order, factor)?)
            .checked_mul(factor)
            .ok_or_else(arithmetic)?;
    }
    Ok(Some(order))
}

fn add_wide(to: &mut WideVector, index: usize, value: Wide<9>) -> Result<()> {
    let updated = to
        .get(&index)
        .copied()
        .unwrap_or_else(|| Wide::from_i128(0))
        .add(value)?;
    if updated.is_zero() {
        to.remove(&index);
    } else {
        check_storage(16 * (to.len() + 1))?;
        to.insert(index, updated);
    }
    Ok(())
}

fn narrow(vector: WideVector) -> Result<Vector> {
    vector
        .into_iter()
        .map(|(i, x)| Ok((i, x.signed().ok_or_else(arithmetic)?)))
        .collect()
}

fn weights(
    model: &mut Model,
    quotient: &Smith,
    vector: &Vector,
    first_direction: usize,
) -> Result<Vector> {
    let mut weights = WideVector::new();
    for (index, &order) in quotient.factors.iter().enumerate() {
        let coefficient = dot(model, quotient.rows.coordinate(index), vector)?
            .divide_exact(model, Wide::from_i128(order))?
            .ok_or_else(|| identity_error("vanishing Smith residue"))?
            .signed()
            .ok_or_else(arithmetic)?;
        if coefficient == 0 {
            continue;
        }
        let column = quotient.columns.basis(index);
        model.spend(1 + column.len() * (1 + weights.len().max(1).ilog2() as usize))?;
        for (&i, &value) in column.range(first_direction..) {
            add_wide(
                &mut weights,
                i - first_direction,
                Wide::product(coefficient, value),
            )?;
        }
    }
    narrow(weights)
}

fn adjust(
    model: &mut Model,
    frame: Frame<'_>,
    antecedent: &Class,
    directions: &[Direction],
    weights: &Vector,
) -> Result<Class> {
    let mut free: WideVector = antecedent
        .free
        .iter()
        .map(|(&i, &x)| (i, Wide::from_i128(x)))
        .collect();
    let mut torsion = antecedent.torsion.clone();
    for (&index, &weight) in weights {
        let adjustment = &directions[index].adjustment;
        let cost = 1 + adjustment.free.len() + adjustment.torsion.len();
        model.spend(cost * (1 + (free.len() + torsion.len()).max(1).ilog2() as usize))?;
        for (&i, &value) in &adjustment.free {
            add_wide(&mut free, i, Wide::product(weight, value).negate())?;
        }
        for (&i, &value) in &adjustment.torsion {
            let order = frame.torsion[i];
            let change = product_mod(model, weight, value, order)?;
            let start = torsion.get(&i).copied().unwrap_or(0) as u128;
            let value = ((start + order as u128 - change as u128) % order as u128) as i128;
            if value == 0 {
                torsion.remove(&i);
            } else {
                torsion.insert(i, value);
            }
        }
        check_storage(16 * free.len() + 6 * torsion.len())?;
    }
    Ok(Class {
        free: narrow(free)?,
        torsion,
    })
}

pub(crate) fn compute(
    model: &mut Model,
    filtration: &Filtration,
    threshold: usize,
    top: &TopGrade,
    value: &Class,
) -> Result<Analysis> {
    let steps = transition(filtration, threshold, top)?;
    let antecedent = filtration.lift_if_survives(model, steps.higher, top, value)?;
    let survives = filtration.survives(model, steps.lower, top, value)?;
    let Some(antecedent) = antecedent else {
        if survives {
            return Err(identity_error("nested top survival"));
        }
        return Ok(Analysis::NoPrior(steps));
    };
    let adjacent = Adjacent::build(model, filtration, steps, top)?;
    let representative = adjacent.previous_group.representative(model, &antecedent)?;
    if adjacent.top(model, &representative)? != *value {
        return Err(identity_error("previous lift has the requested top class"));
    }
    let (_, connecting, layer_class) = adjacent.connect(model, &representative)?;
    let connecting = adjacent.layer.embed(model, &connecting)?;
    let connecting = relabel(model, &connecting, adjacent.lower.slots())?;
    let representative = relabel(model, &representative, adjacent.higher.slots())?;
    let directions = adjacent.kernel(model)?;
    let retained = adjacent.cells()
        + representative.cells()
        + connecting.cells()
        + directions
            .iter()
            .map(|d| cohomology::class_cells(&d.adjustment) + 6 * d.image.len())
            .sum::<usize>();
    let frame = Frame::of(&adjacent.layer_group);
    let vector = frame.coordinates(model, &layer_class)?;
    let quotient = quotient(model, frame, &directions, retained)?;
    check_storage(retained + quotient.rows.cells() + quotient.columns.cells())?;
    let (residue, detector) = inspect_residue(model, frame, &quotient, &vector, &directions)?;
    if survives != detector.is_none() {
        return Err(identity_error("obstruction agrees with the next top image"));
    }
    let outcome = if let Some(detector) = detector {
        Outcome::Blocked(detector)
    } else {
        let weights = weights(model, &quotient, &vector, frame.torsion.len())?;
        let adjusted = adjust(
            model,
            Frame::of(&adjacent.previous_group),
            &antecedent,
            &directions,
            &weights,
        )?;
        let previous = adjacent.previous_group.representative(model, &adjusted)?;
        if adjacent.top(model, &previous)? != *value {
            return Err(identity_error("kernel adjustment preserves the top class"));
        }
        let (lifted, connecting, layer_class) = adjacent.connect(model, &previous)?;
        if layer_class != Class::default() {
            return Err(identity_error(
                "kernel adjustment cancels the connecting class",
            ));
        }
        let primitive = adjacent.layer_group.primitive(model, &connecting)?;
        let primitive = adjacent.layer.embed(model, &primitive)?;
        let correction = primitive.scale(model, -1)?;
        let cochain = lifted.add(model, &correction)?;
        let image =
            adjacent
                .lower
                .twist()
                .differential(model, steps.degree, steps.twist, &cochain)?;
        let recovered = adjacent
            .higher
            .project_from(model, &adjacent.lower, &cochain)?;
        if image != Cochain::default()
            || recovered != previous
            || adjacent.top(model, &recovered)? != *value
        {
            return Err(identity_error("new closing cochain and top projection"));
        }
        let original = relabel(model, &cochain, adjacent.lower.slots())?;
        let primitive = relabel(model, &primitive, adjacent.lower.slots())?;
        Outcome::Closed {
            adjusted,
            primitive,
            cochain,
            original,
        }
    };
    let quotient_free = frame.width() - quotient.factors.len();
    let quotient_torsion: Vec<_> = quotient
        .factors
        .into_iter()
        .filter(|&order| order > 1)
        .collect();
    let residue_order = class_order(model, &residue, &quotient_torsion)?;
    Ok(Analysis::Relative(Certificate {
        transition: steps,
        antecedent,
        representative,
        connecting,
        layer_class,
        directions: directions.len(),
        quotient_free,
        quotient_torsion,
        residue,
        residue_order,
        outcome,
    }))
}

impl Analysis {
    pub(crate) fn lift(self) -> Result<Cochain> {
        match self {
            Self::NoPrior(steps) => Err(Error::plain(format!(
                "top class has no lift at previous threshold {}",
                steps.higher
            ))),
            Self::Relative(certificate) => match certificate.outcome {
                Outcome::Closed { cochain, .. } => Ok(cochain),
                Outcome::Blocked(detector) => Err(Error::plain(format!(
                    "top class has a nonzero relative obstruction. Verified detector into {}, value {}",
                    detector.target(), detector.value
                ))),
            },
        }
    }

    pub(crate) fn report(&self) -> Result<String> {
        let steps = match self {
            Self::NoPrior(steps) => *steps,
            Self::Relative(certificate) => certificate.transition,
        };
        let mut output = format!(
            "levels {} -> {}, degree {}, twist {}",
            steps.higher, steps.lower, steps.degree, steps.twist
        );
        let Self::Relative(certificate) = self else {
            output.push_str(", top class has no lift at the previous threshold");
            return Ok(output);
        };
        let outcome_cells = match &certificate.outcome {
            Outcome::Blocked(detector) => 6 * detector.functional.len(),
            Outcome::Closed {
                adjusted,
                primitive,
                original,
                ..
            } => cohomology::class_cells(adjusted) + primitive.cells() + original.cells(),
        };
        let cells = certificate.representative.cells()
            + certificate.connecting.cells()
            + cohomology::class_cells(&certificate.antecedent)
            + cohomology::class_cells(&certificate.layer_class)
            + cohomology::class_cells(&certificate.residue)
            + 2 * certificate.quotient_torsion.len()
            + outcome_cells;
        if 512 + 48 * cells > MAX_SHOWN_BYTES {
            return Err(Error::plain(
                "twisted connecting obstruction report exceeds the output limit",
            ));
        }
        write!(&mut output, ", antecedent {:?}, previous cochain {:?}, connecting chain {:?}, layer class {:?}, kernel generators {}, quotient free rank {}, torsion {:?}, residue {:?}",
            certificate.antecedent, certificate.representative.slots, certificate.connecting.slots, certificate.layer_class,
            certificate.directions, certificate.quotient_free, certificate.quotient_torsion, certificate.residue).unwrap();
        if let Some(order) = certificate.residue_order {
            write!(&mut output, ", residue order {order}").unwrap();
        } else {
            output.push_str(", residue order infinite");
        }
        match &certificate.outcome {
            Outcome::Blocked(detector) => write!(&mut output, ", {}", detector.report()).unwrap(),
            Outcome::Closed {
                adjusted,
                primitive,
                original,
                ..
            } => write!(
                &mut output,
                ", adjusted antecedent {adjusted:?}, layer primitive {:?}, closed lift {:?}",
                primitive.slots, original.slots
            )
            .unwrap(),
        }
        Ok(output)
    }
}

impl Detector {
    fn target(&self) -> String {
        self.modulus
            .map_or_else(|| "Z".to_owned(), |order| format!("Z/{order}"))
    }

    fn report(&self) -> String {
        format!(
            "verified detector {:?} into {}, value {}",
            self.functional,
            self.target(),
            self.value
        )
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::Entry;
    use super::*;
    use crate::q_koszul::Indices;
    use crate::rv_poly::Monomial;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn complex(
        model: &mut Model,
        indices: Indices,
        summands: Vec<(usize, usize)>,
        levels: Vec<usize>,
        entries: &[(usize, usize, &[usize], i128)],
    ) -> Filtration {
        let layout = ok(Twist::layout(indices, summands));
        let entries = entries
            .iter()
            .map(|&(row, column, monomial, coefficient)| Entry {
                row,
                column,
                grade: ok(layout.entry_grade(row, column)),
                cochain: [(Monomial::from(monomial), coefficient)].into(),
            })
            .collect();
        let twist = ok(layout.with_entries(model, entries));
        ok(Filtration::new(model, Rc::new(twist), levels))
    }

    fn free(value: i128) -> Class {
        Class {
            free: Vector::from([(0, value)]),
            ..Class::default()
        }
    }

    fn two() -> Class {
        Class {
            torsion: Vector::from([(0, 1)]),
            ..Class::default()
        }
    }

    fn relative(analysis: Analysis) -> Certificate {
        match analysis {
            Analysis::Relative(certificate) => certificate,
            Analysis::NoPrior(_) => panic!("expected a prior lift"),
        }
    }

    #[test]
    fn the_integral_indeterminacy_is_six_and_the_closing_cochain_is_signed() {
        let mut model = Model::new();
        let filtration = complex(
            &mut model,
            [].into(),
            vec![(1, 0), (0, 0), (0, 0)],
            vec![0, 1, 2],
            &[(0, 1, &[], 6), (0, 2, &[], 2)],
        );
        let top = ok(TopGrade::new([].into(), 0, 0));
        let obstruction = relative(ok(compute(&mut model, &filtration, 0, &top, &free(1))));
        assert_eq!(obstruction.quotient_torsion, [6]);
        assert_eq!(obstruction.residue.torsion, [(0, 2)].into());
        assert_eq!(obstruction.residue_order, Some(3));
        assert_eq!(
            obstruction.connecting.component(0).as_ref(),
            [(Monomial::from([]), 2)]
        );
        let Outcome::Blocked(detector) = obstruction.outcome else {
            panic!("expected an obstruction")
        };
        assert_eq!((detector.modulus, detector.value), (Some(6), 2));
        assert_eq!(detector.functional, [(0, 1)].into());

        model.reset_work();
        let outcome = relative(ok(compute(&mut model, &filtration, 0, &top, &free(3))));
        assert_eq!(outcome.residue, Class::default());
        let Outcome::Closed { cochain, .. } = outcome.outcome else {
            panic!("expected a closing cochain")
        };
        assert_eq!(
            cochain,
            Cochain {
                slots: vec![
                    (1, [(Monomial::from([]), -1)].into()),
                    (2, [(Monomial::from([]), 3)].into())
                ]
            }
        );
        assert_eq!(
            ok(filtration.slice_group(&mut model, 0, 1, 0)).torsion(),
            [2]
        );
    }

    #[test]
    fn multiple_receivers_produce_a_verified_free_detector() {
        let mut model = Model::new();
        let filtration = complex(
            &mut model,
            [].into(),
            vec![(1, 0), (1, 0), (0, 0), (0, 0)],
            vec![0, 0, 1, 2],
            &[(0, 2, &[], 6), (0, 3, &[], 2), (1, 3, &[], 1)],
        );
        let top = ok(TopGrade::new([].into(), 0, 0));
        let obstruction = relative(ok(compute(&mut model, &filtration, 0, &top, &free(3))));
        assert_eq!(obstruction.quotient_free, 1);
        assert_eq!(obstruction.quotient_torsion, [6]);
        assert!(obstruction.residue.torsion.is_empty());
        assert_eq!(obstruction.residue_order, None);
        let Outcome::Blocked(detector) = obstruction.outcome else {
            panic!("expected an obstruction")
        };
        assert_eq!((detector.modulus, detector.value), (None, 3));
        assert_eq!(detector.functional, [(1, 1)].into());
    }

    #[test]
    fn a_positive_local_torsion_class_is_detected_and_both_antecedent_types_cancel_it() {
        let mut model = Model::new();
        let inds: Indices = [5].into();
        let top = ok(TopGrade::new(inds.clone(), 1, 1));
        let basic = complex(
            &mut model,
            inds.clone(),
            vec![(0, 1), (0, 0)],
            vec![0, 1],
            &[(0, 1, &[1], 1)],
        );
        let obstruction = relative(ok(compute(&mut model, &basic, 0, &top, &two())));
        assert_eq!(obstruction.quotient_torsion, [2]);
        assert_eq!(obstruction.residue, two());
        let Outcome::Blocked(detector) = obstruction.outcome else {
            panic!("expected an obstruction")
        };
        assert_eq!((detector.modulus, detector.value), (Some(2), 1));
        assert_eq!(obstruction.connecting.component(0)[0].1.abs(), 1);

        model.reset_work();
        let example = complex(
            &mut model,
            inds,
            vec![(0, 1), (1, 1), (0, 0), (0, 0)],
            vec![0, 1, 1, 2],
            &[(0, 1, &[2], 1), (0, 2, &[1], 1), (0, 3, &[1], 1)],
        );
        let obstruction = relative(ok(compute(&mut model, &example, 0, &top, &two())));
        assert_eq!(obstruction.directions, 2);
        assert_eq!(obstruction.layer_class, two());
        assert!(obstruction.quotient_torsion.is_empty());
        assert!(matches!(obstruction.outcome, Outcome::Closed { .. }));
    }

    #[test]
    fn the_last_euler_cube_obstruction_detects_four_and_eight_closes() {
        let mut model = Model::new();
        let indices: Indices = [0, 1, 2].into();
        let summands = (0..8).map(|eta| (0, eta)).collect();
        let layout = ok(Twist::layout(indices.clone(), summands));
        let mut entries = Vec::new();
        for column in 0..8 {
            for axis in 0..3 {
                if column & (1 << axis) == 0 {
                    continue;
                }
                let row = column ^ (1 << axis);
                let (grade, cochain) = ok(crate::elementary_cochains::euler::compute(
                    &mut model,
                    indices.clone(),
                    &[1 << axis],
                    false,
                ));
                entries.push(Entry {
                    row,
                    column,
                    grade,
                    cochain,
                });
            }
        }
        let twist = Rc::new(ok(layout.with_entries(&mut model, entries)));
        let filtration = ok(Filtration::new(
            &mut model,
            twist,
            (0usize..8).map(|slot| slot.count_ones() as usize).collect(),
        ));
        let top = ok(TopGrade::new(indices, 0, 0));
        let nonzero = relative(ok(compute(&mut model, &filtration, 0, &top, &free(4))));
        assert_eq!(nonzero.quotient_torsion, [2]);
        assert_eq!(nonzero.residue, two());
        model.reset_work();
        let closed = ok(ok(compute(&mut model, &filtration, 0, &top, &free(8))).lift());
        let coefficients: Vec<_> = closed
            .slots
            .iter()
            .map(|(slot, terms)| (*slot, terms[0].1))
            .collect();
        assert_eq!(
            coefficients,
            [1, 2, 2, 4, 2, 4, 4, 8]
                .into_iter()
                .enumerate()
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn missing_prior_survival_and_negative_internal_degrees_are_distinguished() {
        let mut model = Model::new();
        let filtration = complex(
            &mut model,
            [].into(),
            vec![(2, 0), (1, 0), (0, 0)],
            vec![0, 2, 5],
            &[(1, 2, &[], 2)],
        );
        let top = ok(TopGrade::new([].into(), 0, 0));
        let unavailable = ok(compute(&mut model, &filtration, 0, &top, &free(1)));
        assert!(matches!(
            unavailable,
            Analysis::NoPrior(Transition {
                higher: 2,
                lower: 0,
                ..
            })
        ));
        assert_eq!(
            ok(ok(compute(&mut model, &filtration, 0, &top, &Class::default())).lift()),
            Cochain::default()
        );
        assert!(transition(&filtration, 5, &top).is_err());
        assert!(transition(&filtration, 6, &top).is_err());
    }

    #[test]
    fn detector_pairings_cancel_before_narrowing_and_reduce_large_products() {
        let mut model = Model::new();
        let large = i128::MAX;
        let row = Vector::from([(0, large), (1, large), (2, 1)]);
        let vector = Vector::from([(0, large), (1, -large), (2, 1)]);
        assert_eq!(ok(evaluated(&mut model, &row, &vector, None)), 1);

        let row = Vector::from([(0, large)]);
        assert_eq!(ok(evaluated(&mut model, &row, &vector, Some(7))), 1);
        assert!(evaluated(&mut model, &row, &vector, None).is_err());
    }
}
