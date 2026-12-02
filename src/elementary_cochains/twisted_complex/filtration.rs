//! Integral top-edge images of quotients by a decreasing filtration.

pub(crate) mod obstruction;
pub(crate) mod pages;
pub(crate) mod abutment;

use std::collections::BTreeSet;
use std::fmt::Write;
use std::rc::Rc;

use super::{check_storage, Cochain, Entry, Group, Twist};
use crate::elementary_cochains::{self as eab, cohomology, Grade as TopGrade};
use crate::error::{Error, Result};
use crate::integer_smith::{tracked::Class, Vector};
use crate::linear::Basis;
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_qp_quad::Wide;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) name: Rc<str>,
    pub(crate) level: usize,
    pub(crate) degree: usize,
    pub(crate) twist: usize,
}

impl Grade {
    pub(crate) fn next(&self) -> Result<Self> {
        let degree = self
            .degree
            .checked_add(1)
            .ok_or_else(|| Error::plain("twisted filtration total degree is out of range"))?;
        Ok(Self {
            degree,
            ..self.clone()
        })
    }
}

pub(crate) struct Filtration {
    twist: Rc<Twist>,
    slot_levels: Vec<usize>,
    levels: Vec<usize>,
    top: usize,
}

pub(crate) struct Slice {
    parent: Rc<Twist>,
    twist: Rc<Twist>,
    slots: Vec<usize>,
    level: usize,
    top: usize,
}

impl Slice {
    pub(crate) fn induced(
        model: &mut Model,
        parent: &Rc<Twist>,
        slots: &[usize],
    ) -> Result<Rc<Twist>> {
        if slots.windows(2).any(|pair| pair[0] >= pair[1])
            || slots
                .last()
                .is_some_and(|&last| last >= parent.summands().len())
        {
            return Err(Error::plain(
                "filtered subset needs increasing original slots in range",
            ));
        }
        model.spend(1 + slots.len())?;
        if slots.len() == parent.summands().len() {
            return Ok(parent.clone());
        }
        let mut positions = vec![None; parent.summands().len()];
        let mut summands = Vec::with_capacity(slots.len());
        for (new, &old) in slots.iter().enumerate() {
            positions[old] = Some(new);
            summands.push(parent.summands()[old]);
        }
        let mut entries = Vec::new();
        let mut retained = parent.cells() + positions.len() + 2 * slots.len();
        for entry in parent.entries() {
            model.spend(1)?;
            if let (Some(row), Some(column)) = (positions[entry.row], positions[entry.column]) {
                retained += 8 + eab::cells(&entry.cochain);
                check_storage(retained)?;
                entries.push(Entry {
                    row,
                    column,
                    grade: entry.grade.clone(),
                    cochain: entry.cochain.clone(),
                });
            }
        }
        Ok(Rc::new(Twist::new(
            model,
            parent.indices().clone(),
            summands,
            entries,
        )?))
    }

    pub(crate) fn twist(&self) -> &Rc<Twist> {
        &self.twist
    }

    pub(crate) fn slots(&self) -> &[usize] {
        &self.slots
    }

    pub(crate) fn level(&self) -> usize {
        self.level
    }

    pub(crate) fn top(&self) -> usize {
        self.top
    }

    pub(crate) fn project_from(
        &self,
        model: &mut Model,
        source: &Slice,
        input: &Cochain,
    ) -> Result<Cochain> {
        if self.level < source.level {
            return Err(Error::plain(
                "filtered projection requires a weakly higher target threshold",
            ));
        }
        Self::check_subset(model, &self.slots, &source.slots)?;
        self.remap(model, source, input)
    }

    pub(crate) fn zero_extend_from(
        &self,
        model: &mut Model,
        source: &Slice,
        input: &Cochain,
    ) -> Result<Cochain> {
        if self.level > source.level {
            return Err(Error::plain(
                "filtered zero extension requires a weakly lower target threshold",
            ));
        }
        Self::check_subset(model, &source.slots, &self.slots)?;
        self.remap(model, source, input)
    }

    fn check_subset(model: &mut Model, subset: &[usize], superset: &[usize]) -> Result<()> {
        model.spend(1 + subset.len() * (1 + superset.len().max(1).ilog2() as usize))?;
        if subset
            .iter()
            .any(|slot| superset.binary_search(slot).is_err())
        {
            return Err(Error::plain(
                "filtered cochain comparison requires nested summand sets",
            ));
        }
        Ok(())
    }

    fn remap(&self, model: &mut Model, source: &Slice, input: &Cochain) -> Result<Cochain> {
        if !Rc::ptr_eq(&self.parent, &source.parent) {
            return Err(Error::plain(
                "filtered cochain comparison requires slices of the same twisted complex",
            ));
        }
        check_storage(2 * input.cells())?;
        let mut slots = Vec::new();
        for (slot, terms) in &input.slots {
            model.spend(1 + self.slots.len().max(1).ilog2() as usize)?;
            let original = *source
                .slots
                .get(*slot)
                .ok_or_else(|| Error::plain("filtered source cochain has an out-of-range slot"))?;
            if let Ok(index) = self.slots.binary_search(&original) {
                slots.push((index, terms.clone()));
            }
        }
        Ok(Cochain { slots })
    }
}

impl Filtration {
    pub(crate) fn new(
        model: &mut Model,
        twist: Rc<Twist>,
        slot_levels: Vec<usize>,
    ) -> Result<Self> {
        if slot_levels.len() != twist.summands().len() {
            return Err(Error::plain(format!(
                "twisted filtration needs one level per summand (expected {}, got {})",
                twist.summands().len(),
                slot_levels.len()
            )));
        }
        model.spend(1 + slot_levels.len() * (1 + slot_levels.len().max(1).ilog2() as usize))?;
        let maximum = slot_levels.iter().copied().max().ok_or_else(|| {
            Error::plain("twisted filtration requires a nonempty complex with a unique top summand")
        })?;
        let mut summit = slot_levels
            .iter()
            .enumerate()
            .filter(|&(_, &level)| level == maximum);
        let (top, _) = summit.next().unwrap();
        if summit.next().is_some() {
            return Err(Error::plain(
                "twisted filtration requires a unique top summand",
            ));
        }
        for entry in twist.entries() {
            model.spend(1)?;
            if slot_levels[entry.row] >= slot_levels[entry.column] {
                return Err(Error::plain(format!(
                    "twisted entry ({}, {}) must strictly lower the filtration level",
                    entry.row, entry.column
                )));
            }
        }
        let mut levels = slot_levels.clone();
        levels.sort_unstable_by(|x, y| y.cmp(x));
        levels.dedup();
        Ok(Self {
            twist,
            slot_levels,
            levels,
            top,
        })
    }

    pub(crate) fn cells(&self) -> usize {
        4 + self.slot_levels.len() + self.levels.len()
    }

    pub(crate) fn levels(&self) -> &[usize] {
        &self.levels
    }

    pub(crate) fn bottom(&self) -> usize {
        *self.levels.last().unwrap()
    }

    pub(crate) fn check_twist(&self, alpha: usize) -> Result<()> {
        self.twist.check_twist(alpha)
    }

    pub(crate) fn canonical_level(&self, threshold: usize) -> Result<usize> {
        let position = self.levels.partition_point(|&level| level >= threshold);
        let i = position.checked_sub(1).ok_or_else(|| {
            Error::plain(format!(
                "twisted filtration threshold {threshold} exceeds the top level {}",
                self.levels[0]
            ))
        })?;
        Ok(self.levels[i])
    }

    pub(crate) fn top_degree(&self, degree: usize, alpha: usize) -> Result<TopGrade> {
        self.twist
            .component_grade(degree, alpha, self.top)?
            .ok_or_else(|| {
                Error::plain("twisted filtration top summand has negative internal degree")
            })
    }

    pub(crate) fn degree_for(&self, target: &TopGrade) -> Result<(usize, usize)> {
        if target.indices != *self.twist.indices() {
            return Err(Error::plain(
                "top class must use the filtration's variable labels",
            ));
        }
        let (shift, eta) = self.twist.summands()[self.top];
        let degree = target
            .degree
            .checked_add(shift)
            .ok_or_else(|| Error::plain("twisted filtration total degree is out of range"))?;
        let alpha = target.twist ^ eta;
        self.twist.check_twist(alpha)?;
        Ok((degree, alpha))
    }

    pub(crate) fn slots_at(&self, threshold: usize) -> Result<Vec<usize>> {
        let level = self.canonical_level(threshold)?;
        Ok(self
            .slot_levels
            .iter()
            .enumerate()
            .filter_map(|(slot, &slot_level)| (slot_level >= level).then_some(slot))
            .collect())
    }

    pub(crate) fn slice(&self, model: &mut Model, threshold: usize) -> Result<Slice> {
        let level = self.canonical_level(threshold)?;
        model.spend(1 + self.slot_levels.len())?;
        let slots = self.slots_at(level)?;
        let top = slots
            .binary_search(&self.top)
            .map_err(|_| identity_error())?;
        let twist = Slice::induced(model, &self.twist, &slots)?;
        Ok(Slice {
            parent: self.twist.clone(),
            twist,
            slots,
            level,
            top,
        })
    }

    pub(crate) fn slice_group(
        &self,
        model: &mut Model,
        threshold: usize,
        degree: usize,
        alpha: usize,
    ) -> Result<Group> {
        let slice = self.slice(model, threshold)?;
        Group::build(model, slice.twist, degree, alpha)
    }

    pub(crate) fn project(
        &self,
        model: &mut Model,
        threshold: usize,
        degree: usize,
        alpha: usize,
        class: &Class,
    ) -> Result<Class> {
        let top = cohomology::Group::build(model, &self.top_degree(degree, alpha)?)?;
        let slice = self.slice(model, threshold)?;
        let group = Group::build(model, slice.twist.clone(), degree, alpha)?;
        project(model, &top, &slice, &group, class)
    }

    pub(crate) fn lift(
        &self,
        model: &mut Model,
        threshold: usize,
        target: &TopGrade,
        value: &Class,
    ) -> Result<Class> {
        match self.lift_verified(model, threshold, target, value)? {
            Ok(class) => Ok(class),
            Err((level, failure)) => Err(Error::plain(failure.report(level)?)),
        }
    }

    pub(crate) fn lift_if_survives(
        &self,
        model: &mut Model,
        threshold: usize,
        target: &TopGrade,
        value: &Class,
    ) -> Result<Option<Class>> {
        Ok(self.lift_verified(model, threshold, target, value)?.ok())
    }

    fn lift_verified(
        &self,
        model: &mut Model,
        threshold: usize,
        target: &TopGrade,
        value: &Class,
    ) -> Result<std::result::Result<Class, (usize, Failure)>> {
        let (degree, alpha) = self.degree_for(target)?;
        let top = cohomology::Group::build(model, target)?;
        let (slice, group, image) = self.analyze(model, threshold, degree, alpha, &top, 0)?;
        let origin = match image.origin(model, value)? {
            Ok(origin) => origin,
            Err(failure) => return Ok(Err((slice.level(), failure))),
        };
        let result = from_origin(model, &group, origin)?;
        if project(model, &top, &slice, &group, &result)? != *value {
            return Err(identity_error());
        }
        Ok(Ok(result))
    }

    pub(crate) fn survives(
        &self,
        model: &mut Model,
        threshold: usize,
        target: &TopGrade,
        value: &Class,
    ) -> Result<bool> {
        let (degree, alpha) = self.degree_for(target)?;
        let top = cohomology::Group::build(model, target)?;
        let (_, _, image) = self.analyze(model, threshold, degree, alpha, &top, 0)?;
        Ok(image.obstruction(model, value)?.is_none())
    }

    pub(crate) fn witness(
        &self,
        model: &mut Model,
        target: &TopGrade,
        value: &Class,
    ) -> Result<String> {
        let (degree, alpha) = self.degree_for(target)?;
        let top = cohomology::Group::build(model, target)?;
        let mut previous: Option<Image> = None;
        for &level in self.levels() {
            let (_, _, image) = self.analyze(
                model,
                level,
                degree,
                alpha,
                &top,
                previous.as_ref().map_or(0, Image::cells),
            )?;
            image.check_nested(model, previous.as_ref())?;
            if let Some(failure) = image.obstruction(model, value)? {
                return failure.report(level);
            }
            previous = Some(image);
        }
        Ok("survives every threshold".into())
    }

    pub(crate) fn profile(&self, model: &mut Model, degree: usize, alpha: usize) -> Result<String> {
        let top = cohomology::Group::build(model, &self.top_degree(degree, alpha)?)?;
        let mut previous: Option<Image> = None;
        let mut output = String::new();
        for &level in self.levels() {
            let (_, _, image) = self.analyze(
                model,
                level,
                degree,
                alpha,
                &top,
                previous.as_ref().map_or(0, Image::cells),
            )?;
            image.check_nested(model, previous.as_ref())?;
            image.write_report(&mut output, level, previous.as_ref())?;
            previous = Some(image);
        }
        Ok(output)
    }

    fn analyze(
        &self,
        model: &mut Model,
        threshold: usize,
        degree: usize,
        alpha: usize,
        top: &cohomology::Group,
        retained: usize,
    ) -> Result<(Slice, Group, Image)> {
        let slice = self.slice(model, threshold)?;
        let group = Group::build(model, slice.twist.clone(), degree, alpha)?;
        let retained = retained + top.storage() + group.cells();
        let dimension = group.free_rank() + group.torsion().len();
        check_storage(retained + dimension + top.torsion().len())?;
        let mut image = if top.free_rank() == 1 {
            Image::Free(FreeImage::default())
        } else {
            Image::Binary {
                dimension: top.torsion().len(),
                basis: Basis::default(),
            }
        };
        for index in 0..dimension {
            let generator = group.generator(index)?;
            let class = project(model, top, &slice, &group, &generator)?;
            match &mut image {
                Image::Free(free) => {
                    let coefficient = free_coefficient(&class)?;
                    if index >= group.free_rank() && coefficient != 0 {
                        return Err(identity_error());
                    }
                    free.insert(model, index, coefficient, retained)?;
                }
                Image::Binary { dimension, basis } => {
                    let support = binary_support(&class, *dimension)?;
                    let live = retained + basis.cells();
                    basis.insert_traced(model, support, vec![index], |_, support, origin| {
                        check_storage(live + 1 + support.len() + origin.len())
                    })?;
                }
            }
        }
        image.verify(model, top, &slice, &group)?;
        Ok((slice, group, image))
    }
}

fn project(
    model: &mut Model,
    top: &cohomology::Group,
    slice: &Slice,
    group: &Group,
    class: &Class,
) -> Result<Class> {
    check_storage(top.storage() + group.cells())?;
    let cycle = group.representative(model, class)?;
    check_storage(top.storage() + group.cells() + cycle.cells())?;
    top.project(model, &cycle.component(slice.top()))
}

enum Origin {
    Free(Vector),
    Binary(Vec<usize>),
}

fn from_origin(model: &mut Model, group: &Group, origin: Origin) -> Result<Class> {
    match origin {
        Origin::Free(free) => Ok(Class {
            free,
            torsion: Vector::new(),
        }),
        Origin::Binary(indices) => {
            check_storage(group.cells() + 7 * indices.len())?;
            model.spend(1 + indices.len() * (1 + indices.len().max(1).ilog2() as usize))?;
            let mut result = Class::default();
            let free = group.free_rank();
            for index in indices {
                if index < free {
                    result.free.insert(index, 1);
                } else {
                    if index - free >= group.torsion().len() {
                        return Err(identity_error());
                    }
                    result.torsion.insert(index - free, 1);
                }
            }
            Ok(result)
        }
    }
}

#[derive(Default)]
struct FreeImage {
    // The positive generator of the image ideal, except that 2^127 uses
    // its negative representative so every stored coefficient fits i128.
    generator: i128,
    origin: Vector,
}

impl FreeImage {
    fn index(&self) -> u128 {
        self.generator.unsigned_abs()
    }

    fn insert(
        &mut self,
        model: &mut Model,
        index: usize,
        value: i128,
        retained: usize,
    ) -> Result<()> {
        if value == 0 || (self.generator != 0 && remainder(value, self.index()) == 0) {
            return Ok(());
        }
        check_storage(retained + 12 * (self.origin.len() + 1))?;
        model.spend(1 + self.origin.len())?;
        if self.generator == 0 {
            let sign = if value < 0 && value != i128::MIN {
                -1
            } else {
                1
            };
            self.generator = value.checked_mul(sign).ok_or_else(range_error)?;
            self.origin.insert(index, sign);
            return Ok(());
        }
        let (generator, left, right) = bezout(model, self.generator, value)?;
        for coefficient in self.origin.values_mut() {
            *coefficient = coefficient.checked_mul(left).ok_or_else(range_error)?;
        }
        self.origin.retain(|_, coefficient| *coefficient != 0);
        if right != 0 {
            self.origin.insert(index, right);
        }
        self.generator = generator;
        Ok(())
    }

    fn failure(&self, value: i128) -> Option<Failure> {
        if value == 0 {
            return None;
        }
        let index = self.index();
        if index == 0 {
            return Some(Failure::ZeroFree(value));
        }
        let residue = remainder(value, index);
        (residue != 0).then_some(Failure::Congruence {
            value,
            index,
            residue,
        })
    }

    fn origin(
        &self,
        model: &mut Model,
        value: i128,
    ) -> Result<std::result::Result<Origin, Failure>> {
        if value == 0 {
            return Ok(Ok(Origin::Free(Vector::new())));
        }
        if let Some(failure) = self.failure(value) {
            return Ok(Err(failure));
        }
        model.spend(1 + self.origin.len())?;
        let factor = value.checked_div(self.generator).ok_or_else(range_error)?;
        let origin = self
            .origin
            .iter()
            .map(|(&i, &coefficient)| {
                let scaled = coefficient.checked_mul(factor).ok_or_else(range_error)?;
                Ok((i, scaled))
            })
            .collect::<Result<Vector>>()?;
        Ok(Ok(Origin::Free(origin)))
    }
}

fn remainder(value: i128, index: u128) -> u128 {
    let remainder = value.unsigned_abs() % index;
    if value < 0 && remainder != 0 {
        index - remainder
    } else {
        remainder
    }
}

fn bezout(model: &mut Model, a: i128, b: i128) -> Result<(i128, i128, i128)> {
    let (mut old, mut next) = (a.unsigned_abs(), b.unsigned_abs());
    let (mut left, mut right) = ([1, 0], [0, 1]);
    loop {
        model.spend(1)?;
        let remainder = old % next;
        if remainder == 0 {
            break;
        }
        // Skipping the update to the zero remainder avoids the one
        // quotient that can be 2^127 and need not fit a signed coefficient.
        let quotient = i128::try_from(old / next).map_err(|_| range_error())?;
        for (l, r) in left.iter_mut().zip(&mut right) {
            let value = Wide::<9>::from_i128(*l)
                .add(Wide::product(-quotient, *r))
                .map_err(|_| range_error())?
                .signed()
                .ok_or_else(range_error)?;
            (*l, *r) = (*r, value);
        }
        (old, next) = (next, remainder);
    }
    let negative = next > i128::MAX as u128;
    let gcd = if negative { i128::MIN } else { next as i128 };
    let [x, y] = right;
    let x = signed_coefficient(x, (a < 0) ^ negative)?;
    let y = signed_coefficient(y, (b < 0) ^ negative)?;
    let check = Wide::<9>::product(a, x)
        .add(Wide::product(b, y))
        .map_err(|_| range_error())?;
    if check.signed() != Some(gcd) {
        return Err(identity_error());
    }
    Ok((gcd, x, y))
}

fn signed_coefficient(value: i128, negative: bool) -> Result<i128> {
    if negative {
        value.checked_neg().ok_or_else(range_error)
    } else {
        Ok(value)
    }
}

fn free_coefficient(value: &Class) -> Result<i128> {
    if !value.torsion.is_empty() || value.free.keys().any(|&x| x != 0) {
        return Err(identity_error());
    }
    Ok(value.free.get(&0).copied().unwrap_or(0))
}

fn binary_support(value: &Class, dimension: usize) -> Result<Vec<usize>> {
    if !value.free.is_empty()
        || value
            .torsion
            .iter()
            .any(|(&i, &coefficient)| i >= dimension || coefficient != 1)
    {
        return Err(identity_error());
    }
    Ok(value.torsion.keys().copied().collect())
}

enum Image {
    Free(FreeImage),
    Binary { dimension: usize, basis: Basis },
}

impl Image {
    fn cells(&self) -> usize {
        2 + match self {
            Self::Free(free) => 6 * free.origin.len(),
            Self::Binary { basis, .. } => basis.cells(),
        }
    }

    fn origin(
        &self,
        model: &mut Model,
        value: &Class,
    ) -> Result<std::result::Result<Origin, Failure>> {
        match self {
            Self::Free(free) => free.origin(model, free_coefficient(value)?),
            Self::Binary { dimension, basis } => {
                let support = binary_support(value, *dimension)?;
                let (reduced, origin) =
                    basis.reduce_with_witness(model, support.clone(), Vec::new())?;
                if let Some(&coordinate) = reduced.first() {
                    let detector = binary_detector(model, basis, coordinate, &support)?;
                    Ok(Err(Failure::Binary(detector)))
                } else {
                    Ok(Ok(Origin::Binary(origin)))
                }
            }
        }
    }

    fn obstruction(&self, model: &mut Model, value: &Class) -> Result<Option<Failure>> {
        match self {
            Self::Free(free) => Ok(free.failure(free_coefficient(value)?)),
            Self::Binary { dimension, basis } => {
                let support = binary_support(value, *dimension)?;
                let reduced = basis.reduce(model, support.clone())?;
                reduced
                    .first()
                    .map(|&coordinate| {
                        Ok(Failure::Binary(binary_detector(
                            model, basis, coordinate, &support,
                        )?))
                    })
                    .transpose()
            }
        }
    }

    fn verify(
        &self,
        model: &mut Model,
        top: &cohomology::Group,
        slice: &Slice,
        group: &Group,
    ) -> Result<()> {
        check_storage(top.storage() + group.cells() + 2 * self.cells())?;
        match self {
            Self::Free(free) if free.generator != 0 => {
                let origin = Origin::Free(free.origin.clone());
                let class = from_origin(model, group, origin)?;
                let image = project(model, top, slice, group, &class)?;
                if free_coefficient(&image)? != free.generator {
                    return Err(identity_error());
                }
            }
            Self::Binary { dimension, basis } => {
                for row in basis.vectors() {
                    let (reduced, origin) =
                        basis.reduce_with_witness(model, row.to_vec(), Vec::new())?;
                    let class = from_origin(model, group, Origin::Binary(origin))?;
                    let image = project(model, top, slice, group, &class)?;
                    if !reduced.is_empty() || binary_support(&image, *dimension)? != row {
                        return Err(identity_error());
                    }
                }
            }
            Self::Free(_) => {}
        }
        Ok(())
    }

    fn check_nested(&self, model: &mut Model, previous: Option<&Self>) -> Result<()> {
        match (self, previous) {
            (Self::Free(free), None) if free.index() == 1 => {}
            (Self::Free(free), Some(Self::Free(previous))) => {
                let prior = previous.index();
                let current = free.index();
                if current != 0 && (prior == 0 || current % prior != 0) {
                    return Err(nesting_error());
                }
            }
            (Self::Binary { dimension, basis }, None) if basis.rank() == *dimension => {}
            (
                Self::Binary { basis, .. },
                Some(Self::Binary {
                    basis: previous, ..
                }),
            ) => {
                for row in basis.vectors() {
                    if !previous.reduce(model, row.to_vec())?.is_empty() {
                        return Err(nesting_error());
                    }
                }
            }
            _ => return Err(nesting_error()),
        }
        Ok(())
    }

    fn write_report(&self, out: &mut String, level: usize, previous: Option<&Self>) -> Result<()> {
        if out.len() + 140 > MAX_SHOWN_BYTES {
            return Err(output_error());
        }
        write!(out, "\n  level {level} ").unwrap();
        match self {
            Self::Free(free) => {
                let index = free.index();
                if index == 0 {
                    out.push_str("image 0 in Z");
                } else if index == 1 {
                    out.push_str("image Z, index 1");
                } else {
                    write!(out, "image {index}Z, index {index}").unwrap();
                }
                if let Some(Self::Free(prior)) = previous {
                    let prior = prior.index();
                    if index == 0 && prior != 0 {
                        out.push_str(", successive quotient Z");
                    } else {
                        let quotient = if index == 0 { 1 } else { index / prior };
                        write!(out, ", successive index {quotient}").unwrap();
                    }
                }
            }
            Self::Binary { dimension, basis } => {
                let rank = basis.rank();
                write!(out, "image rank {rank}/{dimension}, basis [").unwrap();
                for (i, row) in basis.vectors().enumerate() {
                    if out.len() + 24 * row.len() + 64 > MAX_SHOWN_BYTES {
                        return Err(output_error());
                    }
                    if i != 0 {
                        out.push_str(", ");
                    }
                    write!(out, "{row:?}").unwrap();
                }
                out.push(']');
                if let Some(Self::Binary { basis: prior, .. }) = previous {
                    write!(out, ", successive rank {}", prior.rank() - rank).unwrap();
                }
            }
        }
        if out.len() > MAX_SHOWN_BYTES {
            return Err(output_error());
        }
        Ok(())
    }
}

fn binary_detector(
    model: &mut Model,
    basis: &Basis,
    coordinate: usize,
    value: &[usize],
) -> Result<Vec<usize>> {
    let mut detector = BTreeSet::from([coordinate]);
    for row in basis.vectors() {
        let (&pivot, tail) = row.split_last().unwrap();
        if pairing(model, &detector, tail)? {
            detector.insert(pivot);
        }
    }
    for row in basis.vectors() {
        if pairing(model, &detector, row)? {
            return Err(identity_error());
        }
    }
    if !pairing(model, &detector, value)? {
        return Err(identity_error());
    }
    Ok(detector.into_iter().collect())
}

fn pairing(model: &mut Model, detector: &BTreeSet<usize>, support: &[usize]) -> Result<bool> {
    model.spend(support.len() * (1 + detector.len().max(1).ilog2() as usize))?;
    Ok(support
        .iter()
        .fold(false, |parity, index| parity ^ detector.contains(index)))
}

enum Failure {
    ZeroFree(i128),
    Congruence {
        value: i128,
        index: u128,
        residue: u128,
    },
    Binary(Vec<usize>),
}

impl Failure {
    fn report(self, level: usize) -> Result<String> {
        if let Self::Binary(detector) = &self {
            if 128 + 24 * detector.len() > MAX_SHOWN_BYTES {
                return Err(output_error());
            }
        }
        Ok(match self {
            Self::ZeroFree(value) => format!("no top lift at level {level}, image zero in Z excludes {value}"),
            Self::Congruence { value, index, residue } => format!(
                "no top lift at level {level}, top coordinate {value} has residue {residue} modulo {index}"
            ),
            Self::Binary(detector) => format!(
                "no top lift at level {level}, F2 detector on Smith coordinates {detector:?} evaluates to 1"
            ),
        })
    }
}

fn range_error() -> Error {
    Error::plain("twisted top lift coefficient exceeds the signed i128 range")
}

fn identity_error() -> Error {
    Error::plain("twisted filtration top projection failed its exact identity")
}

fn nesting_error() -> Error {
    Error::plain("twisted filtration top images failed the nesting identity")
}

fn output_error() -> Error {
    Error::plain("twisted filtration top profile exceeds the output limit")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::q_koszul::Indices;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn free(value: i128) -> Class {
        Class {
            free: if value == 0 {
                Vector::new()
            } else {
                Vector::from([(0, value)])
            },
            torsion: Vector::new(),
        }
    }

    fn cube(model: &mut Model, rank: usize) -> Rc<Twist> {
        let indices: Indices = (0..rank).collect();
        let mut entries = Vec::new();
        for column in 0..1usize << rank {
            for axis in 0..rank {
                let mask = 1 << axis;
                if column & mask != 0 {
                    let (grade, cochain) =
                        ok(eab::euler::compute(model, indices.clone(), &[mask], false));
                    entries.push(Entry {
                        row: column ^ mask,
                        column,
                        grade,
                        cochain,
                    });
                }
            }
        }
        Rc::new(ok(Twist::new(
            model,
            indices,
            (0..1usize << rank).map(|mask| (0, mask)).collect(),
            entries,
        )))
    }

    #[test]
    fn cube_image_indices_and_genuine_mixed_lifts() {
        let mut model = Model::new();
        let cube = cube(&mut model, 3);
        let levels = (0usize..8).map(|mask| mask.count_ones() as usize).collect();
        let filtration = ok(Filtration::new(&mut model, cube, levels));
        let top = ok(filtration.top_degree(0, 7));
        assert_eq!(
            ok(filtration.profile(&mut model, 0, 7)),
            concat!(
                "\n  level 3 image Z, index 1",
                "\n  level 2 image 2Z, index 2, successive index 2",
                "\n  level 1 image 4Z, index 4, successive index 2",
                "\n  level 0 image 8Z, index 8, successive index 2",
            )
        );
        assert!(ok(filtration.survives(&mut model, 2, &top, &free(2))));
        assert!(!ok(filtration.survives(&mut model, 1, &top, &free(2))));
        assert!(ok(filtration.lift_if_survives(&mut model, 1, &top, &free(2))).is_none());
        assert_eq!(
            ok(filtration.witness(&mut model, &top, &free(2))),
            "no top lift at level 1, top coordinate 2 has residue 2 modulo 4"
        );
        assert_eq!(
            ok(filtration.witness(&mut model, &top, &free(4))),
            "no top lift at level 0, top coordinate 4 has residue 4 modulo 8"
        );
        assert_eq!(
            ok(filtration.witness(&mut model, &top, &free(8))),
            "survives every threshold"
        );
        for &level in filtration.levels() {
            let class = ok(filtration.lift(&mut model, level, &top, &free(8)));
            assert_eq!(
                ok(filtration.project(&mut model, level, 0, 7, &class)),
                free(8)
            );
            let slice = ok(filtration.slice(&mut model, level));
            let group = ok(filtration.slice_group(&mut model, level, 0, 7));
            let mixed = ok(group.representative(&mut model, &class));
            assert_eq!(mixed.slots.len(), slice.slots().len());
            for (i, &original) in slice.slots().iter().enumerate() {
                let expected = 1 << (original.count_ones() as usize);
                let coefficient = mixed.component(i);
                assert_eq!(coefficient.as_ref(), &[([0, 0, 0].into(), expected)]);
            }
        }
    }

    #[test]
    fn torsion_and_free_obstructions_and_sparse_thresholds() {
        let mut model = Model::new();
        let indices: Indices = [5].into();
        let (grade, cochain) = ok(eab::euler::compute(
            &mut model,
            indices.clone(),
            &[1],
            false,
        ));
        let entry = Entry {
            row: 0,
            column: 1,
            grade,
            cochain,
        };
        let diagonal = Rc::new(ok(Twist::new(
            &mut model,
            indices.clone(),
            vec![(0, 1), (0, 0)],
            vec![entry],
        )));
        let stage = ok(Filtration::new(
            &mut model,
            diagonal.clone(),
            vec![2, usize::MAX],
        ));
        assert_eq!(ok(stage.canonical_level(3)), usize::MAX);
        assert_eq!(ok(stage.canonical_level(0)), 2);
        let top = ok(stage.top_degree(2, 0));
        let value = ok(ok(cohomology::Group::build(&mut model, &top)).generator(0));
        assert!(ok(stage.survives(&mut model, usize::MAX, &top, &value)));
        assert!(!ok(stage.survives(&mut model, 2, &top, &value)));
        assert_eq!(
            ok(stage.witness(&mut model, &top, &value)),
            "no top lift at level 2, F2 detector on Smith coordinates [0] evaluates to 1"
        );
        assert!(Filtration::new(&mut model, diagonal.clone(), vec![2, 2]).is_err());
        assert!(Filtration::new(&mut model, diagonal, vec![3, 2]).is_err());

        let grade = ok(TopGrade::new(indices.clone(), 0, 0));
        let cochain = ok(eab::literal(&mut model, &grade, vec![0], 1));
        let entry = Entry {
            row: 0,
            column: 1,
            grade,
            cochain,
        };
        let differential = Rc::new(ok(Twist::new(
            &mut model,
            indices,
            vec![(1, 0), (0, 0)],
            vec![entry],
        )));
        let stage = ok(Filtration::new(
            &mut model,
            differential,
            vec![0, usize::MAX],
        ));
        let top = ok(stage.top_degree(0, 0));
        assert_eq!(
            ok(stage.witness(&mut model, &top, &free(-1))),
            "no top lift at level 0, image zero in Z excludes -1"
        );
        assert!(ok(stage.survives(&mut model, 0, &top, &free(0))));
        assert!(ok(stage.lift_if_survives(&mut model, 0, &top, &free(1))).is_none());
    }

    #[test]
    fn quotient_commutes_with_differential_and_extension_preserves_coefficients() {
        let mut model = Model::new();
        let cube = cube(&mut model, 2);
        let filtration = ok(Filtration::new(&mut model, cube.clone(), vec![0, 1, 1, 2]));
        let upper = ok(filtration.slice(&mut model, 2));
        let lower = ok(filtration.slice(&mut model, 1));
        let value = Cochain::in_slot(upper.top(), [([0, 0].into(), -3)].into());
        let extension = ok(lower.zero_extend_from(&mut model, &upper, &value));
        assert_eq!(
            ok(upper.project_from(&mut model, &lower, &extension)),
            value
        );
        let image = ok(lower.twist().differential(&mut model, 0, 3, &extension));
        let dropped = ok(upper.project_from(&mut model, &lower, &image));
        assert_ne!(image, Cochain::default());
        assert_eq!(
            dropped,
            ok(upper.twist().differential(&mut model, 0, 3, &value))
        );

        let left = ok(Filtration::new(&mut model, cube.clone(), vec![0, 1, 2, 3]));
        let right = ok(Filtration::new(&mut model, cube, vec![0, 2, 1, 3]));
        let left = ok(left.slice(&mut model, 2));
        let right = ok(right.slice(&mut model, 2));
        assert!(left
            .project_from(&mut model, &right, &Cochain::default())
            .is_err());
        assert!(left
            .zero_extend_from(&mut model, &right, &Cochain::default())
            .is_err());
    }

    #[test]
    fn bezout_handles_endpoint_signs_and_detector_handles_nonempty_proper_span() {
        let mut model = Model::new();
        assert_eq!(ok(bezout(&mut model, i128::MIN, i128::MAX)), (1, -1, -1));
        let (gcd, _, _) = ok(bezout(&mut model, i128::MIN, i128::MIN));
        assert_eq!(gcd, i128::MIN);
        let mut image = FreeImage::default();
        ok(image.insert(&mut model, 0, i128::MIN, 0));
        assert_eq!(image.index(), 1 << 127);
        assert!(image.failure(i128::MIN).is_none());
        assert!(
            matches!(image.failure(-1), Some(Failure::Congruence { residue, .. }) if residue == (1 << 127) - 1)
        );
        ok(image.insert(&mut model, 1, i128::MAX, 0));
        assert_eq!(image.index(), 1);

        let mut basis = Basis::default();
        ok(basis.insert(&mut model, vec![0, 2]));
        ok(basis.insert(&mut model, vec![1, 2]));
        assert_eq!(
            ok(binary_detector(&mut model, &basis, 0, &[0])),
            vec![0, 1, 2]
        );
    }
}
