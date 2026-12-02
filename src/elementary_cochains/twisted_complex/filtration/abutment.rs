//! Integral filtered images and the hidden extension of a stable page class.

use std::collections::BTreeMap;
use std::fmt::{self, Write};
use std::rc::Rc;

use super::{pages, Filtration, Slice};
use crate::elementary_cochains as eab;
use crate::elementary_cochains::twisted_complex::{check_storage, Cochain, Group};
use crate::error::{Error, Result};
use crate::integer_smith::tracked::{Class, TrackedHomology};
use crate::integer_smith::{self, Matrix, Smith, Track, Vector};
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_qp_quad::Wide;

const NAME: &str = "twisted filtration abutment";
type Number = Wide<10>;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum Order {
    Zero,
    Finite(i128),
    Infinite,
}

impl fmt::Display for Order {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Zero => out.write_str("zero"),
            Self::Finite(order) => write!(out, "{order}"),
            Self::Infinite => out.write_str("infinite"),
        }
    }
}

#[derive(Debug)]
struct Shape {
    free: usize,
    torsion: Vec<i128>,
}

impl Shape {
    fn new(free: usize, torsion: &[i128]) -> Self {
        Self {
            free,
            torsion: torsion.to_vec(),
        }
    }

    fn width(&self) -> usize {
        self.free + self.torsion.len()
    }

    fn modulus(&self, row: usize) -> Option<i128> {
        row.checked_sub(self.free)
            .and_then(|i| self.torsion.get(i))
            .copied()
    }

    fn vector(&self, value: &Class) -> Result<Vector> {
        if value
            .free
            .last_key_value()
            .is_some_and(|(&i, _)| i >= self.free)
            || value
                .torsion
                .last_key_value()
                .is_some_and(|(&i, _)| i >= self.torsion.len())
        {
            return Err(inconsistent("Smith coordinate range"));
        }
        let mut vector = value.free.clone();
        vector.extend(value.torsion.iter().map(|(&i, &c)| (self.free + i, c)));
        Ok(vector)
    }

    fn class(&self, vector: &Vector) -> Result<Class> {
        let mut value = Class::default();
        for (&row, &coefficient) in vector {
            if row < self.free {
                if coefficient != 0 {
                    value.free.insert(row, coefficient);
                }
            } else {
                let order = self
                    .modulus(row)
                    .ok_or_else(|| inconsistent("Smith coordinate range"))?;
                let residue = coefficient.rem_euclid(order);
                if residue != 0 {
                    value.torsion.insert(row - self.free, residue);
                }
            }
        }
        Ok(value)
    }

    fn order(&self, value: &Class) -> Result<Order> {
        if !value.free.is_empty() {
            return Ok(Order::Infinite);
        }
        let mut order = 1;
        for (&i, &digit) in &value.torsion {
            let modulus = *self
                .torsion
                .get(i)
                .ok_or_else(|| inconsistent("torsion digit"))?;
            let factor = modulus / gcd(modulus, digit.rem_euclid(modulus));
            order = (order / gcd(order, factor))
                .checked_mul(factor)
                .ok_or_else(integer_smith::arithmetic)?;
        }
        Ok(if order == 1 {
            Order::Zero
        } else {
            Order::Finite(order)
        })
    }

    fn multiple(&self, model: &mut Model, value: &Class, factor: i128) -> Result<Class> {
        let input = self.vector(value)?;
        let vector = sum_vectors(model, [(&input, factor)], Some(self), 0)?;
        self.class(&vector)
    }

    fn summary(&self) -> Result<String> {
        check_output(128 + 42 * self.torsion.len())?;
        Ok(format!(
            "free rank {}, torsion {:?}",
            self.free, self.torsion
        ))
    }
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn signed_residue(model: &mut Model, value: Number, modulus: i128) -> Result<i128> {
    let (_, residue) = value.magnitude.divide(model, modulus as u128)?;
    Ok(if value.negative && residue != 0 {
        modulus - residue as i128
    } else {
        residue as i128
    })
}

fn sum_vectors<'a>(
    model: &mut Model,
    values: impl IntoIterator<Item = (&'a Vector, i128)>,
    target: Option<&Shape>,
    retained: usize,
) -> Result<Vector> {
    let mut sums = BTreeMap::<usize, Number>::new();
    for (vector, factor) in values {
        for (&row, &coefficient) in vector {
            model.spend(10 * (1 + sums.len().max(1).ilog2() as usize))?;
            check_storage(retained + 20 * (1 + sums.len()))?;
            let total = sums.entry(row).or_insert_with(|| Number::from_i128(0));
            *total = total.add(Number::product(coefficient, factor))?;
        }
    }
    let mut result = Vector::new();
    for (row, value) in sums {
        let value = if let Some(modulus) = target.and_then(|shape| shape.modulus(row)) {
            signed_residue(model, value, modulus)?
        } else {
            value.signed().ok_or_else(integer_smith::arithmetic)?
        };
        if value != 0 {
            result.insert(row, value);
        }
    }
    Ok(result)
}

fn dot(model: &mut Model, a: &Vector, b: &Vector) -> Result<i128> {
    let (short, long) = if a.len() < b.len() { (a, b) } else { (b, a) };
    model.spend(1 + 10 * short.len() * (1 + long.len().max(1).ilog2() as usize))?;
    let mut sum = Number::from_i128(0);
    for (index, &coefficient) in short {
        if let Some(&other) = long.get(index) {
            sum = sum.add(Number::product(coefficient, other))?;
        }
    }
    sum.signed().ok_or_else(integer_smith::arithmetic)
}

fn sum_chains<'a>(
    model: &mut Model,
    slots: usize,
    values: impl IntoIterator<Item = (&'a Cochain, i128)>,
    retained: usize,
) -> Result<Cochain> {
    let values: Vec<_> = values
        .into_iter()
        .filter(|(chain, scalar)| *scalar != 0 && !chain.slots.is_empty())
        .collect();
    let mut retained = retained + 3 * values.len();
    check_storage(retained)?;
    let mut result = Cochain::default();
    for slot in 0..slots {
        let mut sum = eab::Sum::<10>::new(retained)?;
        model.spend(1 + values.len())?;
        for (chain, scalar) in &values {
            let support = chain.component(slot);
            for (powers, coefficient) in support.iter() {
                model.spend(10)?;
                sum.insert(
                    model,
                    powers.clone(),
                    Number::product(*coefficient, *scalar),
                )?;
            }
        }
        let support = sum.finish(model)?;
        if !support.is_empty() {
            retained += 2 + eab::cells(&support);
            check_storage(retained)?;
            result.slots.push((slot, support));
        }
    }
    Ok(result)
}

fn smith_cells(smith: &Smith) -> usize {
    2 * smith.factors.len() + smith.rows.cells() + smith.columns.cells()
}

fn presentation(
    model: &mut Model,
    width: usize,
    relations: usize,
    retained: usize,
    mut column: impl FnMut(&mut Model, usize) -> Result<Vector>,
) -> Result<TrackedHomology> {
    TrackedHomology::build(
        model,
        [0, width, relations],
        retained,
        NAME,
        |model, side, i| match side {
            integer_smith::tracked::Adjacent::Outgoing => Ok(Vector::new()),
            integer_smith::tracked::Adjacent::Incoming => column(model, i),
        },
    )
}

struct Generator {
    coordinates: Vector,
    cycle: Cochain,
}

struct Image {
    generators: Vec<Generator>,
    frame: Smith,
    group: TrackedHomology,
    shape: Shape,
    cells: usize,
}

impl Image {
    fn from_generators(
        model: &mut Model,
        ambient: &Shape,
        generators: Vec<Generator>,
        retained: usize,
    ) -> Result<Self> {
        let width = generators.len();
        let columns = width + ambient.torsion.len();
        let live = retained
            + 6 * width
            + generators
                .iter()
                .map(|g| g.cycle.cells() + 6 * g.coordinates.len())
                .sum::<usize>();
        check_storage(live + 12 * (ambient.width() + columns))?;
        let mut map = Matrix::new(model, ambient.width(), columns)?;
        for (column, generator) in generators.iter().enumerate() {
            for (&row, &coefficient) in &generator.coordinates {
                map.write(model, row, column, coefficient)?;
                check_storage(live + map.cells())?;
            }
        }
        for (i, &order) in ambient.torsion.iter().enumerate() {
            map.write(model, ambient.free + i, width + i, -order)?;
        }
        check_storage(live + map.cells() + 9 * (ambient.width() + columns))?;
        let frame = integer_smith::reduce(model, map, Track::Coordinate, Track::Basis)?;
        let rank = frame.factors.len();
        // For T=Z^a/R and a list of image columns M, ker[M|-R]
        // projects to all relations in the image presentation Z^width.
        let group = presentation(
            model,
            width,
            columns - rank,
            live + smith_cells(&frame),
            |model, index| {
                let kernel = frame.columns.basis(rank + index);
                model.spend(1 + kernel.len())?;
                Ok(kernel.range(..width).map(|(&i, &c)| (i, c)).collect())
            },
        )?;
        let shape = Shape::new(group.free_rank(), group.torsion());
        let cells = group.cells - retained + shape.torsion.len();
        check_storage(retained + cells)?;
        Ok(Self {
            generators,
            frame,
            group,
            shape,
            cells,
        })
    }

    fn coordinates(
        &self,
        model: &mut Model,
        ambient: &Shape,
        class: &Class,
        retained: usize,
    ) -> Result<Class> {
        let input = ambient.vector(class)?;
        let mut coefficients = Vec::new();
        let rank = self.frame.factors.len();
        for row in 0..ambient.width() {
            let x = dot(model, self.frame.rows.coordinate(row), &input)?;
            if x == 0 {
                continue;
            }
            let factor = self
                .frame
                .factors
                .get(row)
                .filter(|&&factor| x.rem_euclid(factor) == 0)
                .ok_or_else(|| inconsistent("membership in the filtered image"))?;
            coefficients.push((self.frame.columns.basis(row), x / factor));
        }
        check_storage(retained + 6 * input.len() + 3 * rank)?;
        let mut coords = sum_vectors(
            model,
            coefficients,
            None,
            retained + 6 * input.len() + 3 * rank,
        )?;
        coords.retain(|row, _| *row < self.generators.len());
        let verification = sum_vectors(
            model,
            coords
                .iter()
                .map(|(&j, &c)| (&self.generators[j].coordinates, c)),
            Some(ambient),
            retained + 6 * (input.len() + coords.len()),
        )?;
        if verification != input {
            return Err(inconsistent("filtered image membership lift"));
        }
        self.group.project(model, &coords)
    }

    fn cochain(
        &self,
        model: &mut Model,
        slots: usize,
        class: &Class,
        retained: usize,
    ) -> Result<Cochain> {
        let coords = self.group.representative(model, class)?;
        sum_chains(
            model,
            slots,
            coords.iter().map(|(&i, &c)| (&self.generators[i].cycle, c)),
            retained + 6 * coords.len(),
        )
    }

    fn cells(&self) -> usize {
        self.cells
    }
}

struct Workspace {
    filtration: Rc<Filtration>,
    degree: usize,
    twist: usize,
    total: Group,
    shape: Shape,
}

impl Workspace {
    fn new(
        model: &mut Model,
        filtration: Rc<Filtration>,
        degree: usize,
        twist: usize,
    ) -> Result<Self> {
        let total = Group::build(model, filtration.twist.clone(), degree, twist)?;
        let shape = Shape::new(total.free_rank(), total.torsion());
        Ok(Self {
            filtration,
            degree,
            twist,
            total,
            shape,
        })
    }

    fn cells(&self) -> usize {
        self.total.cells() + self.filtration.cells() + self.shape.torsion.len()
    }

    fn slot_count(&self) -> usize {
        self.filtration.slot_levels.len()
    }

    fn closed(&self, model: &mut Model, cycle: &Cochain, retained: usize) -> Result<Class> {
        let image = self.filtration.twist.differential_retained(
            model,
            self.degree,
            self.twist,
            cycle,
            retained,
        )?;
        if image != Cochain::default() {
            return Err(inconsistent("a closed stabilized representative"));
        }
        self.total.project(model, cycle)
    }

    fn image(&self, model: &mut Model, level: i128, kept: usize) -> Result<Image> {
        model.spend(1 + self.slot_count())?;
        let slots: Vec<_> = self
            .filtration
            .slot_levels
            .iter()
            .enumerate()
            .filter_map(|(i, &x)| (x as i128 <= level).then_some(i))
            .collect();
        let retained = self.cells() + kept;
        if slots.is_empty() {
            return Image::from_generators(model, &self.shape, Vec::new(), retained);
        }
        let induced = if slots.len() == self.slot_count() {
            None
        } else {
            let twist = Slice::induced(model, &self.filtration.twist, &slots)?;
            Some(Group::build(model, twist, self.degree, self.twist)?)
        };
        let source = induced.as_ref().unwrap_or(&self.total);
        let mut live = retained + induced.as_ref().map_or(0, Group::cells);
        check_storage(live)?;
        let mut generators = Vec::new();
        for i in 0..source.free_rank() + source.torsion().len() {
            let class = source.generator(i)?;
            let mut cycle = source.representative(model, &class)?;
            model.spend(cycle.slots.len())?;
            for (slot, _) in &mut cycle.slots {
                *slot = *slots
                    .get(*slot)
                    .ok_or_else(|| inconsistent("induced slot inclusion"))?;
            }
            let image = self.closed(model, &cycle, live)?;
            if let Some(index) = i.checked_sub(source.free_rank()) {
                if self
                    .shape
                    .multiple(model, &image, source.torsion()[index])?
                    != Class::default()
                {
                    return Err(inconsistent("inclusion of a filtered torsion relation"));
                }
            }
            let coordinates = self.shape.vector(&image)?;
            if !coordinates.is_empty() {
                live += 6 + 6 * coordinates.len() + cycle.cells();
                check_storage(live)?;
                generators.push(Generator { coordinates, cycle });
            }
        }
        drop(induced);
        Image::from_generators(model, &self.shape, generators, retained)
    }

    fn quotient(
        &self,
        model: &mut Model,
        upper: &Image,
        lower: &Image,
        kept: usize,
    ) -> Result<TrackedHomology> {
        let mods = upper.shape.torsion.len();
        let live = self.cells() + upper.cells() + lower.cells() + kept;
        let count = mods + lower.generators.len();
        presentation(model, upper.shape.width(), count, live, |model, column| {
            if column < mods {
                Ok([(upper.shape.free + column, upper.shape.torsion[column])].into())
            } else {
                let generator = &lower.generators[column - mods];
                let class = self.shape.class(&generator.coordinates)?;
                upper
                    .shape
                    .vector(&upper.coordinates(model, &self.shape, &class, live)?)
            }
        })
    }

    fn audit_page(
        &self,
        model: &mut Model,
        upper: &Image,
        quotient: &TrackedHomology,
        page: &pages::Page,
    ) -> Result<()> {
        if (quotient.free_rank(), quotient.torsion()) != (page.free_rank(), page.torsion()) {
            return Err(inconsistent(
                "stable page and filtered subquotient invariant factors",
            ));
        }
        let live = quotient.cells;
        check_storage(live)?;
        let forward = |model: &mut Model, value: &Class| {
            let page_cycle = page.representative(model, value)?;
            let class = self.closed(model, &page_cycle, live)?;
            let class = upper.coordinates(model, &self.shape, &class, live)?;
            quotient.project(model, &upper.shape.vector(&class)?)
        };
        let inverse = |model: &mut Model, value: &Class| {
            let preimage = quotient.representative(model, value)?;
            let class = upper.shape.class(&preimage)?;
            let cycle = upper.cochain(model, self.slot_count(), &class, live)?;
            page.project(model, &cycle)
        };
        let page_shape = Shape::new(page.free_rank(), page.torsion());
        let quotient_shape = Shape::new(quotient.free_rank(), quotient.torsion());
        for i in 0..page_shape.width() {
            let value = page.generator(i)?;
            let image = forward(model, &value)?;
            if quotient_shape.order(&image)? != page_shape.order(&value)?
                || inverse(model, &image)? != value
            {
                return Err(inconsistent("stable page to subquotient round trip"));
            }
        }
        for i in 0..quotient_shape.width() {
            let value = quotient.generator(i)?;
            let image = inverse(model, &value)?;
            if page_shape.order(&image)? != quotient_shape.order(&value)?
                || forward(model, &image)? != value
            {
                return Err(inconsistent("subquotient to stable page round trip"));
            }
        }
        Ok(())
    }

    fn primitive(&self, model: &mut Model, boundary: &Cochain) -> Result<Cochain> {
        if boundary.slots.is_empty() {
            Ok(Cochain::default())
        } else {
            self.total.primitive(model, boundary)
        }
    }
}

fn stable_page(filtration: &Filtration) -> i128 {
    filtration.levels()[0] as i128 - filtration.bottom() as i128 + 1
}

fn stable(filtration: &Filtration, grade: &pages::Grade) -> bool {
    let bottom = filtration.bottom() as i128;
    let top = filtration.levels()[0] as i128;
    let has_column = filtration
        .levels()
        .iter()
        .any(|&level| level as i128 == grade.p);
    grade.r > 0
        && (!has_column
            || (grade.p.saturating_sub(grade.r) < bottom
                && grade.p.saturating_add(grade.r - 1) >= top))
}

pub(crate) fn report(
    model: &mut Model,
    filtration: Rc<Filtration>,
    name: Rc<str>,
    degree: usize,
    twist: usize,
) -> Result<String> {
    let work = Workspace::new(model, filtration, degree, twist)?;
    let r = stable_page(&work.filtration);
    let mut output = format!("total {}, stable page E{r}", work.shape.summary()?);
    let mut lower = work.image(model, -1, 0)?;
    for &level in work.filtration.levels().iter().rev() {
        let upper = work.image(model, level as i128, lower.cells())?;
        let grade = pages::Grade::new(name.clone(), r, level as i128, degree, twist)?;
        let page = pages::Page::build(model, work.filtration.clone(), grade)?;
        let quotient = work.quotient(model, &upper, &lower, page.cells())?;
        work.audit_page(model, &upper, &quotient, &page)?;
        let subquotient = Shape::new(quotient.free_rank(), quotient.torsion());
        let image_text = upper.shape.summary()?;
        let quotient_text = subquotient.summary()?;
        check_output(output.len() + 90 + image_text.len() + quotient_text.len())?;
        let _ = write!(
            &mut output,
            ", p={level}: image ({image_text}), graded ({quotient_text}) verified"
        );
        lower = upper;
    }
    if (lower.shape.free, lower.shape.torsion.as_slice())
        != (work.shape.free, work.shape.torsion.as_slice())
    {
        return Err(inconsistent("exhaustive top filtered image"));
    }
    for i in 0..work.shape.width() {
        lower.coordinates(
            model,
            &work.shape,
            &work.total.generator(i)?,
            work.cells() + lower.cells(),
        )?;
    }
    Ok(output)
}

struct Adjustment {
    class: Class,
    chain: Cochain,
    primitive: Cochain,
}

struct Finite {
    beta: Vector,
    moduli: Vec<i128>,
    residue: Vector,
    residue_order: Order,
    lower: Cochain,
    comparison_null: Cochain,
    adjustment: Option<Adjustment>,
}

pub(crate) struct Certificate {
    graded_order: Order,
    raw_order: Order,
    raw_class: Class,
    raw_chain: Cochain,
    finite: Option<Finite>,
}

impl Certificate {
    pub(crate) fn into_class(self) -> Class {
        self.finite
            .and_then(|f| f.adjustment)
            .map_or(self.raw_class, |a| a.class)
    }

    pub(crate) fn into_lift(self) -> Cochain {
        self.finite
            .and_then(|f| f.adjustment)
            .map_or(self.raw_chain, |a| a.chain)
    }

    pub(crate) fn into_raw_lift(self) -> Cochain {
        self.raw_chain
    }

    pub(crate) fn into_lower(self) -> Result<Cochain> {
        self.finite.map(|f| f.lower).ok_or_else(finite_error)
    }

    pub(crate) fn into_comparison_null(self) -> Result<Cochain> {
        self.finite
            .map(|f| f.comparison_null)
            .ok_or_else(finite_error)
    }

    pub(crate) fn into_order_null(self) -> Result<Cochain> {
        self.finite
            .and_then(|f| f.adjustment)
            .map(|a| a.primitive)
            .ok_or_else(|| {
                Error::plain(format!(
                    "{NAME} order primitive requires a torsion class with zero residue"
                ))
            })
    }

    pub(crate) fn report(&self) -> Result<String> {
        let raw_size = chain_bytes(&self.raw_chain);
        check_output(160 + raw_size)?;
        let mut result = format!(
            "graded order {}, raw total order {}, raw lift {:?}",
            self.graded_order, self.raw_order, self.raw_chain.slots
        );
        let Some(finite) = &self.finite else {
            result.push_str(", verified = yes");
            return Ok(result);
        };
        check_output(
            result.len()
                + 280
                + chain_bytes(&finite.lower)
                + chain_bytes(&finite.comparison_null)
                + 43 * finite.moduli.len()
                + 68 * (finite.beta.len() + finite.residue.len()),
        )?;
        let _ = write!(result,
            ", lower multiple {:?}, residue moduli {:?}, residue {:?}, residue order {}, lower lift {:?}, comparison primitive {:?}",
            finite.beta, finite.moduli, finite.residue, finite.residue_order,
            finite.lower.slots, finite.comparison_null.slots);
        if let Some(adjusted) = &finite.adjustment {
            check_output(
                result.len()
                    + 160
                    + chain_bytes(&adjusted.chain)
                    + chain_bytes(&adjusted.primitive),
            )?;
            let _ = write!(
                result,
                ", corrected total order {}, corrected lift {:?}, order primitive {:?}",
                self.graded_order, adjusted.chain.slots, adjusted.primitive.slots
            );
        } else {
            result.push_str(", lift of graded order obstructed");
        }
        result.push_str(", verified = yes");
        Ok(result)
    }
}

fn chain_bytes(value: &Cochain) -> usize {
    value
        .slots
        .iter()
        .map(|(_, terms)| {
            28 + terms
                .iter()
                .map(|(powers, _)| 50 + 22 * powers.len())
                .sum::<usize>()
        })
        .sum()
}

fn finite_error() -> Error {
    Error::plain(format!(
        "{NAME} comparison requires a nonzero torsion class"
    ))
}

pub(crate) fn extension(
    model: &mut Model,
    filtration: Rc<Filtration>,
    grade: &pages::Grade,
    value: &Class,
) -> Result<Certificate> {
    if !stable(&filtration, grade) {
        return Err(Error::plain(format!(
            "hidden extension requires a stabilized filtration page; E{} suffices",
            stable_page(&filtration)
        )));
    }
    let work = Workspace::new(model, filtration.clone(), grade.degree, grade.twist)?;
    let page = pages::Page::build(model, filtration, grade.clone())?;
    let raw_chain = page.representative(model, value)?;
    let retained = work.cells() + page.cells() + raw_chain.cells();
    let raw_class = work.closed(model, &raw_chain, retained)?;
    let graded_order = Shape::new(page.free_rank(), page.torsion()).order(value)?;
    let raw_order = work.shape.order(&raw_class)?;
    let finite = if let Order::Finite(m) = graded_order {
        Some(compare_multiple(
            model, &work, &page, grade, value, m, &raw_chain, &raw_class,
        )?)
    } else {
        if graded_order != raw_order {
            return Err(inconsistent("zero or infinite-order lift"));
        }
        None
    };
    Ok(Certificate {
        graded_order,
        raw_order,
        raw_class,
        raw_chain,
        finite,
    })
}

fn compare_multiple(
    model: &mut Model,
    work: &Workspace,
    page: &pages::Page,
    grade: &pages::Grade,
    value: &Class,
    m: i128,
    raw: &Cochain,
    raw_class: &Class,
) -> Result<Finite> {
    let kept = page.cells() + raw.cells();
    let lower = work.image(model, grade.p.saturating_sub(1), kept)?;
    let upper = work.image(model, grade.p, kept + lower.cells())?;
    let quotient = work.quotient(model, &upper, &lower, kept)?;
    work.audit_page(model, &upper, &quotient, page)?;
    drop(quotient);
    drop(upper);

    let retained = kept + work.cells() + lower.cells();
    let beta_total = work.shape.multiple(model, raw_class, m)?;
    let beta_class = lower.coordinates(model, &work.shape, &beta_total, retained)?;
    let beta = lower.shape.vector(&beta_class)?;
    let lower_chain = lower.cochain(model, work.slot_count(), &beta_class, retained)?;
    let retained = retained + lower_chain.cells() + 6 * beta.len();
    if work.closed(model, &lower_chain, retained)? != beta_total {
        return Err(inconsistent("total multiple of the stable lift"));
    }
    let comparison = sum_chains(
        model,
        work.slot_count(),
        [(raw, m), (&lower_chain, -1)],
        retained,
    )?;
    let comparison_null = work.primitive(model, &comparison)?;
    let retained = retained + comparison_null.cells();
    check_storage(retained)?;

    let moduli: Vec<_> = (0..lower.shape.width())
        .map(|i| lower.shape.modulus(i).map_or(m, |t| gcd(m, t)))
        .collect();
    let residue: Vector = beta
        .iter()
        .filter_map(|(&i, &n)| {
            let n = n.rem_euclid(moduli[i]);
            (n != 0).then_some((i, n))
        })
        .collect();
    let residue_shape = Shape::new(0, &moduli);
    let residue_order = residue_shape.order(&residue_shape.class(&residue)?)?;
    let adjustment = if residue.is_empty() {
        let wanted = solve_multiple(model, &lower.shape, &beta, m)?;
        if lower.shape.multiple(model, &wanted, m)? != beta_class {
            return Err(inconsistent("multiple in the lower filtration group"));
        }
        let correction = lower.cochain(model, work.slot_count(), &wanted, retained)?;
        let corrected = sum_chains(
            model,
            work.slot_count(),
            [(raw, 1), (&correction, -1)],
            retained + correction.cells(),
        )?;
        let retained = retained + corrected.cells();
        let class = work.closed(model, &corrected, retained)?;
        if page.project(model, &corrected)? != *value
            || work.shape.order(&class)? != Order::Finite(m)
        {
            return Err(inconsistent("corrected lift of the graded order"));
        }
        let boundary = sum_chains(model, work.slot_count(), [(&corrected, m)], retained)?;
        let primitive = work.primitive(model, &boundary)?;
        check_storage(retained + primitive.cells())?;
        Some(Adjustment {
            class,
            chain: corrected,
            primitive,
        })
    } else {
        None
    };
    Ok(Finite {
        beta,
        moduli,
        residue,
        residue_order,
        lower: lower_chain,
        comparison_null,
        adjustment,
    })
}

fn solve_multiple(model: &mut Model, shape: &Shape, beta: &Vector, m: i128) -> Result<Class> {
    let mut output = Vector::new();
    for (&i, &b) in beta {
        model.spend(1)?;
        let value = if let Some(t) = shape.modulus(i) {
            let d = gcd(m, t);
            if b.rem_euclid(d) != 0 {
                return Err(inconsistent("divisibility in the lower torsion group"));
            }
            let modulus = t / d;
            if modulus == 1 {
                0
            } else {
                let inverse = inverse_mod(model, (m / d).rem_euclid(modulus), modulus)?;
                signed_residue(model, Number::product(b / d, inverse), modulus)?
            }
        } else {
            if b.rem_euclid(m) != 0 {
                return Err(inconsistent("divisibility in the lower free group"));
            }
            b / m
        };
        if value != 0 {
            output.insert(i, value);
        }
    }
    shape.class(&output)
}

fn inverse_mod(model: &mut Model, a: i128, modulus: i128) -> Result<i128> {
    let (mut old, mut new) = (modulus, a);
    let (mut c, mut d) = (0i128, 1i128);
    while new != 0 {
        model.spend(1)?;
        let quotient = old / new;
        (old, new) = (new, old % new);
        let change = quotient
            .checked_mul(d)
            .ok_or_else(integer_smith::arithmetic)?;
        (c, d) = (
            d,
            c.checked_sub(change)
                .ok_or_else(integer_smith::arithmetic)?,
        );
    }
    if old != 1 {
        return Err(inconsistent("invertible reduced torsion multiplier"));
    }
    Ok(c.rem_euclid(modulus))
}

fn inconsistent(identity: &str) -> Error {
    Error::plain(format!("{NAME} failed to verify {identity}"))
}

fn check_output(bytes: usize) -> Result<()> {
    if bytes > MAX_SHOWN_BYTES {
        return Err(Error::plain(format!(
            "{NAME} report exceeds the output limit"
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::twisted_complex::{Entry, Twist};
    use crate::q_koszul::Indices;

    fn ok<T>(value: Result<T>) -> T {
        value.unwrap_or_else(|error| panic!("{error}"))
    }

    fn fixture(model: &mut Model, a: i128, b: i128, c: i128, summit: usize) -> Rc<Filtration> {
        let indices: Indices = [].into();
        let grade = ok(eab::Grade::new(indices.clone(), 0, 0));
        let entries = [(0, 2, a), (1, 3, b), (0, 3, c)]
            .into_iter()
            .filter(|&(_, _, value)| value != 0)
            .map(|(row, column, value)| Entry {
                row,
                column,
                grade: grade.clone(),
                cochain: ok(eab::literal(model, &grade, vec![], value)),
            })
            .collect();
        let twist = Rc::new(ok(Twist::new(
            model,
            indices,
            vec![(1, 0), (1, 0), (0, 0), (0, 0)],
            entries,
        )));
        Rc::new(ok(Filtration::new(model, twist, vec![0, 1, 1, summit])))
    }

    fn grade(r: i128, p: i128) -> pages::Grade {
        ok(pages::Grade::new("F".into(), r, p, 1, 0))
    }

    fn upper(model: &mut Model, filtration: &Rc<Filtration>) -> (pages::Grade, Class) {
        let grade = grade(stable_page(filtration), 1);
        let page = ok(pages::Page::build(model, filtration.clone(), grade.clone()));
        (grade, ok(page.generator(0)))
    }

    #[test]
    fn both_grades_z2_can_abut_to_split_or_cyclic_four() {
        let mut model = Model::new();
        for (c, tor, raw) in [(0, "[2, 2]", 2), (1, "[4]", 4)] {
            model.reset_work();
            let f = fixture(&mut model, 2, 2, c, 2);
            let summary = ok(report(&mut model, f.clone(), "F".into(), 1, 0));
            assert!(
                summary.starts_with(&format!("total free rank 0, torsion {tor}, stable page E3")),
                "{summary}"
            );
            assert_eq!(
                summary
                    .matches("graded (free rank 0, torsion [2]) verified")
                    .count(),
                2,
                "{summary}"
            );

            model.reset_work();
            let (g, x) = upper(&mut model, &f);
            let w = ok(extension(&mut model, f.clone(), &g, &x));
            assert_eq!(
                (w.graded_order, w.raw_order),
                (Order::Finite(2), Order::Finite(raw))
            );
            let finite = w.finite.expect("torsion class");
            assert_eq!(finite.moduli, [2]);
            assert_eq!(
                finite.residue,
                if c == 0 {
                    Vector::new()
                } else {
                    [(0, 1)].into()
                }
            );
            let comparison = ok(sum_chains(
                &mut model,
                4,
                [(&w.raw_chain, 2), (&finite.lower, -1)],
                0,
            ));
            assert!(!comparison.slots.is_empty());
            assert_eq!(
                ok(f.twist
                    .differential(&mut model, 0, 0, &finite.comparison_null)),
                comparison
            );
            assert_eq!(finite.adjustment.is_some(), c == 0);
        }
    }

    #[test]
    fn actual_comparison_matches_the_dense_relation_reference() {
        let mut model = Model::new();
        for (a, b) in [(2, 2), (0, 2), (3, 6), (12, 8), (0, 6)] {
            for c in 0..=4 {
                model.reset_work();
                let filtration = fixture(&mut model, a, b, c, 2);
                let group = ok(Group::build(&mut model, filtration.twist.clone(), 1, 0));
                let d = gcd(gcd(a, b), c);
                let expected: Vec<_> = [d, if a == 0 { 1 } else { a * b / d }]
                    .into_iter()
                    .filter(|&order| order > 1)
                    .collect();
                assert_eq!(
                    (group.free_rank(), group.torsion()),
                    (usize::from(a == 0), expected.as_slice())
                );
                let (g, value) = upper(&mut model, &filtration);
                let result = ok(extension(&mut model, filtration.clone(), &g, &value));
                assert_eq!(result.graded_order, Order::Finite(b));
                let finite = result.finite.as_ref().expect("nonzero torsion");
                assert_eq!(finite.moduli, [gcd(a, b)]);
                assert_eq!(
                    finite.residue.is_empty(),
                    c % gcd(a, b) == 0,
                    "{a}, {b}, {c}"
                );
                if let Some(adjusted) = &finite.adjustment {
                    assert_eq!(
                        ok(filtration
                            .twist
                            .differential(&mut model, 0, 0, &adjusted.primitive)),
                        ok(adjusted.chain.scale(&mut model, b))
                    );
                    assert_eq!(
                        ok(group.project(&mut model, &adjusted.chain)),
                        adjusted.class
                    );
                }
                if (a, b, c) == (0, 2, 2) {
                    assert_eq!(result.raw_order, Order::Infinite);
                    assert!(finite.adjustment.is_some());
                }
                if (a, b, c) == (12, 8, 4) {
                    assert_eq!(result.raw_order, Order::Finite(24));
                    assert!(finite.adjustment.is_some());
                }
                if (a, b, c) == (12, 8, 2) {
                    assert_eq!(finite.residue_order, Order::Finite(2));
                }
            }
        }
    }

    #[test]
    fn stable_bound_extreme_levels_free_zero_and_unstable_input() {
        let mut model = Model::new();
        let huge = fixture(&mut model, 2, 2, 1, usize::MAX);
        let output = ok(report(&mut model, huge.clone(), "F".into(), 1, 0));
        assert!(output.contains(&format!("stable page E{}", usize::MAX as i128 + 1)));
        let (g, x) = upper(&mut model, &huge);
        assert!(extension(&mut model, huge.clone(), &grade(1, g.p), &x).is_err());
        let g = grade(i128::MAX, g.p);
        let answer = ok(extension(&mut model, huge.clone(), &g, &x));
        assert_eq!(answer.raw_order, Order::Finite(4));
        let gap = ok(extension(&mut model, huge, &grade(1, 2), &Class::default()));
        assert_eq!(gap.graded_order, Order::Zero);

        let free = fixture(&mut model, 0, 0, 0, 2);
        let (g, x) = upper(&mut model, &free);
        let result = ok(extension(&mut model, free.clone(), &g, &x));
        assert_eq!(result.graded_order, Order::Infinite);
        assert!(result.finite.is_none());
        let zero = ok(extension(
            &mut model,
            free,
            &grade(1, i128::MAX),
            &Class::default(),
        ));
        assert_eq!(zero.graded_order, Order::Zero);
        assert!(zero.into_lift().slots.is_empty());
    }

    #[test]
    fn lower_image_can_have_free_and_torsion_coordinates_simultaneously() {
        let mut model = Model::new();
        let indices: Indices = [].into();
        let base = ok(eab::Grade::new(indices.clone(), 0, 0));
        let entries = [(1, 3, 4), (0, 4, 2), (1, 4, 1), (2, 4, 6)]
            .into_iter()
            .map(|(row, column, coefficient)| Entry {
                row,
                column,
                grade: base.clone(),
                cochain: ok(eab::literal(&mut model, &base, vec![], coefficient)),
            })
            .collect();
        let twist = ok(Twist::new(
            &mut model,
            indices,
            vec![(1, 0), (1, 0), (1, 0), (0, 0), (0, 0)],
            entries,
        ));
        let filtration = Rc::new(ok(Filtration::new(
            &mut model,
            Rc::new(twist),
            vec![0, 0, 1, 1, 2],
        )));
        let summary = ok(report(&mut model, filtration.clone(), "Mixed".into(), 1, 0));
        assert!(
            summary.contains("total free rank 1, torsion [8]"),
            "{summary}"
        );
        assert!(
            summary.contains("p=0: image (free rank 1, torsion [4])"),
            "{summary}"
        );
        let (grade, value) = upper(&mut model, &filtration);
        let certificate = ok(extension(&mut model, filtration, &grade, &value));
        assert_eq!(certificate.graded_order, Order::Finite(6));
        assert_eq!(certificate.raw_order, Order::Infinite);
        let finite = certificate.finite.expect("torsion class");
        assert_eq!(finite.moduli, [6, 2]);
        assert_eq!(finite.residue_order, Order::Finite(6));
        assert!(finite.adjustment.is_none());
    }
}
