//! Tracked Smith coordinates for the quotient of cycles by boundaries.

use std::collections::BTreeMap;

use super::{arithmetic, storage, Matrix, Smith, Track, Vector};
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_qp_quad::Wide;

#[derive(Debug, Default, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct Class {
    pub(crate) free: Vector,
    pub(crate) torsion: Vector,
}

#[derive(Clone, Copy, Eq, PartialEq)]
pub(crate) enum Adjacent {
    Outgoing,
    Incoming,
}

// The cellular complexes choose their own consecutive bases. Smith reduction
// sees only their sizes and signed incidence columns.
pub(crate) struct TrackedHomology {
    pub(crate) width: usize,
    outgoing: Smith,
    incoming: Smith,
    first_torsion: usize,
    kernel: usize,
    pub(crate) cells: usize,
    name: &'static str,
}

impl TrackedHomology {
    pub(crate) fn build(
        model: &mut Model,
        [target_width, width, source_width]: [usize; 3],
        retained: usize,
        name: &'static str,
        mut column: impl FnMut(&mut Model, Adjacent, usize) -> Result<Vector>,
    ) -> Result<Self> {
        storage(retained + 3 * target_width + 21 * width)?;
        let mut outgoing = Matrix::new(model, target_width, width)?;
        for index in 0..width {
            let column = column(model, Adjacent::Outgoing, index)?;
            check_indices(&column, target_width, name)?;
            storage(retained + outgoing.cells() + 18 * width + 18 * column.len())?;
            for (row, value) in column {
                outgoing.write(model, row, index, value)?;
            }
        }
        let outgoing =
            super::reduce_with_retained(model, outgoing, Track::None, Track::Both, retained)?;
        let rank = outgoing.factors.len();
        let kernel = width - rank;
        let retained = retained + smith_cells(&outgoing);

        // In the outgoing Smith frame, the last columns are an integral
        // basis of the cycle lattice. Express the next boundary in that
        // lattice before reducing it to find the torsion and free parts.
        let frames = 18 * kernel + 9 * source_width;
        storage(retained + frames + 3 * (kernel + source_width))?;
        let mut incoming = Matrix::new(model, kernel, source_width)?;
        let noncycle = format!("{name} differential does not square to zero");
        for index in 0..source_width {
            let column = column(model, Adjacent::Incoming, index)?;
            let coordinates =
                kernel_coordinates(model, &outgoing, width, &column, name, &noncycle)?
                    .ok_or_else(arithmetic)?;
            storage(
                retained + frames + incoming.cells() + 6 * column.len() + 12 * coordinates.len(),
            )?;
            for (row, value) in coordinates {
                incoming.write(model, row, index, value)?;
            }
        }
        let incoming =
            super::reduce_with_retained(model, incoming, Track::Both, Track::Basis, retained)?;
        let first_torsion = incoming.factors.partition_point(|&factor| factor == 1);
        let cells = retained + smith_cells(&incoming);
        storage(cells)?;
        Ok(Self {
            width,
            outgoing,
            incoming,
            first_torsion,
            kernel,
            cells,
            name,
        })
    }

    pub(crate) fn free_rank(&self) -> usize {
        self.kernel - self.incoming.factors.len()
    }

    pub(crate) fn torsion(&self) -> &[i128] {
        &self.incoming.factors[self.first_torsion..]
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
            return Err(Error::plain(format!(
                "{} class index is out of range",
                self.name
            )));
        }
        model.spend(self.torsion().len())?;
        let mut class = Class::default();
        for (i, &factor) in self.torsion().iter().enumerate() {
            let coefficient = (index as i128).rem_euclid(factor);
            if coefficient != 0 {
                class.torsion.insert(i, coefficient);
            }
            index = (index as i128 / factor) as usize;
        }
        Ok(class)
    }

    pub(crate) fn generator(&self, index: usize) -> Result<Class> {
        let free = self.free_rank();
        let width = free + self.torsion().len();
        if index >= width {
            return Err(Error::plain(format!(
                "{} generator {index} is outside 0..{width}",
                self.name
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

    pub(crate) fn add_classes(
        &self,
        model: &mut Model,
        left: &Class,
        right: &Class,
    ) -> Result<Class> {
        self.combine_classes(model, Some(left), right)
    }

    pub(crate) fn negate_class(&self, model: &mut Model, class: &Class) -> Result<Class> {
        self.combine_classes(model, None, class)
    }

    fn combine_classes(
        &self,
        model: &mut Model,
        left: Option<&Class>,
        right: &Class,
    ) -> Result<Class> {
        let cells = |class: &Class| 1 + 6 * (class.free.len() + class.torsion.len());
        let retained = left.map_or(0, cells) + cells(right);
        storage(self.cells + 2 * retained)?;
        model.spend(retained)?;
        let negative = left.is_none();
        let sign = if negative { -1 } else { 1 };
        let mut free = left.map_or_else(Vector::new, |class| class.free.clone());
        super::add_scaled(model, &mut free, &right.free, sign)?;
        let mut torsion = left.map_or_else(Vector::new, |class| class.torsion.clone());
        for (&index, &coefficient) in &right.torsion {
            let order = self.torsion_order(index)?;
            let old = torsion.get(&index).copied().unwrap_or(0).rem_euclid(order);
            let coefficient = coefficient.rem_euclid(order);
            let adjust = if negative {
                order - coefficient
            } else {
                coefficient
            };
            let updated = (old as u128 + adjust as u128) % order as u128;
            if updated == 0 {
                torsion.remove(&index);
            } else {
                torsion.insert(index, updated as i128);
            }
        }
        Ok(Class { free, torsion })
    }

    pub(crate) fn torsion_order(&self, index: usize) -> Result<i128> {
        self.torsion().get(index).copied().ok_or_else(|| {
            Error::plain(format!(
                "{} torsion index {index} is outside 0..{}",
                self.name,
                self.torsion().len()
            ))
        })
    }

    pub(crate) fn project(&self, model: &mut Model, cycle: &Vector) -> Result<Class> {
        self.project_retained(model, cycle, 0)
    }

    pub(crate) fn project_retained(
        &self,
        model: &mut Model,
        cycle: &Vector,
        retained: usize,
    ) -> Result<Class> {
        if let Some(class) = self.project_signed(model, cycle, retained)? {
            return Ok(class);
        }
        self.quotient_difference_retained(model, cycle, &Vector::new(), retained)
    }

    fn project_signed(
        &self,
        model: &mut Model,
        cycle: &Vector,
        retained: usize,
    ) -> Result<Option<Class>> {
        storage(retained.saturating_add(self.cells + 6 * (cycle.len() + 2 * self.kernel)))?;
        let noncycle = format!("{} class requires a cycle", self.name);
        let Some(coordinates) = kernel_coordinates(
            model,
            &self.outgoing,
            self.width,
            cycle,
            self.name,
            &noncycle,
        )?
        else {
            return Ok(None);
        };
        let mut result = Class::default();
        let boundary_rank = self.incoming.factors.len();
        for i in self.first_torsion..self.kernel {
            let value = dot_wide(model, self.incoming.rows.coordinate(i), &coordinates)?;
            if i < boundary_rank {
                let residue = residue(model, value, self.incoming.factors[i])?;
                if residue != 0 {
                    result.torsion.insert(i - self.first_torsion, residue);
                }
            } else {
                let value = value.signed().ok_or_else(arithmetic)?;
                if value != 0 {
                    result.free.insert(i - boundary_rank, value);
                }
            }
        }
        Ok(Some(result))
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Vector> {
        self.representative_retained(model, class, 0)
    }

    pub(crate) fn representative_retained(
        &self,
        model: &mut Model,
        class: &Class,
        retained: usize,
    ) -> Result<Vector> {
        storage(self.cells.saturating_add(retained))?;
        let boundary_rank = self.incoming.factors.len();
        let mut coordinates = Vector::new();
        for (&index, &coefficient) in &class.torsion {
            let order = self.torsion_order(index)?;
            let row = self.incoming.rows.basis(self.first_torsion + index);
            self.add(
                model,
                &mut coordinates,
                row,
                coefficient.rem_euclid(order),
                retained,
            )?;
        }
        for (&index, &coefficient) in &class.free {
            if index >= self.free_rank() {
                return Err(Error::plain(format!(
                    "{} free class index is out of range",
                    self.name
                )));
            }
            let row = self.incoming.rows.basis(boundary_rank + index);
            self.add(model, &mut coordinates, row, coefficient, retained)?;
        }

        let mut cycle = Vector::new();
        let rank = self.outgoing.factors.len();
        let live = retained + 6 * coordinates.len();
        for (index, coefficient) in coordinates {
            let basis = self.outgoing.columns.basis(rank + index);
            self.add(model, &mut cycle, basis, coefficient, live)?;
        }
        Ok(cycle)
    }

    pub(crate) fn torsion_preimage(&self, index: usize) -> Result<&Vector> {
        self.torsion_order(index)?;
        Ok(self.incoming.columns.basis(self.first_torsion + index))
    }

    pub(crate) fn primitive(&self, model: &mut Model, cycle: &Vector) -> Result<Vector> {
        if let Some(primitive) = self.primitive_signed(model, cycle)? {
            return Ok(primitive);
        }
        self.primitive_difference(model, cycle, &Vector::new())
    }

    fn primitive_signed(&self, model: &mut Model, cycle: &Vector) -> Result<Option<Vector>> {
        storage(self.cells + 6 * (cycle.len() + self.kernel))?;
        let message = format!("{} primitive requires a boundary", self.name);
        let not_boundary = || Error::plain(&message);
        let Some(coordinates) = kernel_coordinates(
            model,
            &self.outgoing,
            self.width,
            cycle,
            self.name,
            &message,
        )?
        else {
            return Ok(None);
        };
        let mut primitive = Vector::new();
        let retained = 6 * coordinates.len();
        for i in 0..self.kernel {
            let value = dot_wide(model, self.incoming.rows.coordinate(i), &coordinates)?;
            if value.is_zero() {
                continue;
            }
            let &divisor = self.incoming.factors.get(i).ok_or_else(not_boundary)?;
            let multiple = if let Some(value) = value.signed() {
                if value.rem_euclid(divisor) != 0 {
                    return Err(not_boundary());
                }
                value / divisor
            } else {
                let quotient = value
                    .divide_exact(model, Wide::from_i128(divisor))?
                    .ok_or_else(not_boundary)?;
                let Some(quotient) = quotient.signed() else {
                    return Ok(None);
                };
                quotient
            };
            let basis = self.incoming.columns.basis(i);
            storage(self.cells + retained + 6 * (primitive.len() + basis.len()))?;
            if !super::try_add_scaled(model, &mut primitive, basis, multiple)? {
                return Ok(None);
            }
        }
        Ok(Some(primitive))
    }

    pub(crate) fn equal_mod_boundaries(
        &self,
        model: &mut Model,
        left: &Vector,
        right: &Vector,
    ) -> Result<bool> {
        self.visit_quotient_difference(model, left, right, 0, |_, _, value, _| Ok(value.is_zero()))
    }

    pub(crate) fn quotient_difference(
        &self,
        model: &mut Model,
        left: &Vector,
        right: &Vector,
    ) -> Result<Class> {
        self.quotient_difference_retained(model, left, right, 0)
    }

    fn quotient_difference_retained(
        &self,
        model: &mut Model,
        left: &Vector,
        right: &Vector,
        retained: usize,
    ) -> Result<Class> {
        let rank = self.incoming.factors.len();
        let mut result = Class::default();
        self.visit_quotient_difference(
            model,
            left,
            right,
            retained,
            |index, torsion, value, live| {
                if !value.is_zero() {
                    let cells = 6 * (result.free.len() + result.torsion.len() + 1);
                    storage(live + cells)?;
                    let coefficient = value.signed().ok_or_else(arithmetic)?;
                    if torsion {
                        result
                            .torsion
                            .insert(index - self.first_torsion, coefficient);
                    } else {
                        result.free.insert(index - rank, coefficient);
                    }
                }
                Ok(true)
            },
        )?;
        Ok(result)
    }

    fn visit_quotient_difference(
        &self,
        model: &mut Model,
        left: &Vector,
        right: &Vector,
        retained: usize,
        mut visit: impl FnMut(usize, bool, Wide<14>, usize) -> Result<bool>,
    ) -> Result<bool> {
        let message = format!("{} class requires a cycle", self.name);
        let (coordinates, live) =
            self.affine_coordinates(model, left, right, &message, retained)?;
        for i in self.first_torsion..self.kernel {
            let mut value = self.project_difference_row(model, i, &coordinates)?;
            let order = self.incoming.factors.get(i);
            if let Some(&order) = order {
                value = Wide::from_i128(residue(model, value, order)?);
            }
            if !visit(i, order.is_some(), value, live)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn affine_coordinates(
        &self,
        model: &mut Model,
        left: &Vector,
        right: &Vector,
        message: &str,
        external: usize,
    ) -> Result<(BTreeMap<usize, Wide<9>>, usize)> {
        check_indices(left, self.width, self.name)?;
        check_indices(right, self.width, self.name)?;
        let retained = external.saturating_add(self.cells + 6 * (left.len() + right.len()));
        storage(retained)?;
        let rank = self.outgoing.factors.len();
        let mut coordinates = BTreeMap::new();
        for i in 0..self.width {
            let row = self.outgoing.columns.coordinate(i);
            let value = dot_wide(model, row, left)?.add(dot_wide(model, row, right)?.negate())?;
            if value.is_zero() {
                continue;
            }
            if i < rank {
                return Err(Error::plain(message));
            }
            storage(retained + 14 * (coordinates.len() + 1))?;
            coordinates.insert(i - rank, value);
        }
        let live = retained + 14 * coordinates.len();
        Ok((coordinates, live))
    }

    fn project_difference_row(
        &self,
        model: &mut Model,
        index: usize,
        coordinates: &BTreeMap<usize, Wide<9>>,
    ) -> Result<Wide<14>> {
        let row = self.incoming.rows.coordinate(index);
        model.spend(1 + 14 * row.len() * (1 + coordinates.len().max(1).ilog2() as usize))?;
        let mut value = Wide::from_i128(0);
        for (&coordinate, &coefficient) in row {
            if let Some(input) = coordinates.get(&coordinate) {
                value = value.add(input.resize::<14>()?.multiply(coefficient)?)?;
            }
        }
        Ok(value)
    }

    pub(crate) fn primitive_difference(
        &self,
        model: &mut Model,
        candidate: &Vector,
        basepoint: &Vector,
    ) -> Result<Vector> {
        let message = format!("{} primitive requires a boundary", self.name);
        let (coordinates, live) =
            self.affine_coordinates(model, candidate, basepoint, &message, 0)?;
        // Top coefficients can have identical nonzero differentials. Their
        // difference lies in the kernel and stays wide through exact division.
        let mut weights = BTreeMap::<usize, Wide<19>>::new();
        for i in 0..self.kernel {
            let value = self.project_difference_row(model, i, &coordinates)?;
            if value.is_zero() {
                continue;
            }
            let divisor = self
                .incoming
                .factors
                .get(i)
                .ok_or_else(|| Error::plain(&message))?;
            let multiple = value
                .divide_exact(model, Wide::from_i128(*divisor))?
                .ok_or_else(|| Error::plain(&message))?
                .resize::<19>()?;
            let column = self.incoming.columns.basis(i);
            model.spend(1 + 19 * column.len() * (1 + weights.len().max(1).ilog2() as usize))?;
            for (&index, &coefficient) in column {
                let term = multiple.multiply(coefficient)?;
                let value = if let Some(previous) = weights.get(&index) {
                    previous.add(term)?
                } else {
                    storage(live + 24 * (weights.len() + 1))?;
                    term
                };
                if value.is_zero() {
                    weights.remove(&index);
                } else {
                    weights.insert(index, value);
                }
            }
        }
        storage(live + 30 * weights.len())?;
        model.spend(weights.len())?;
        weights
            .into_iter()
            .map(|(index, value)| Ok((index, value.signed().ok_or_else(arithmetic)?)))
            .collect()
    }

    pub(crate) fn add(
        &self,
        model: &mut Model,
        target: &mut Vector,
        source: &Vector,
        factor: i128,
        retained: usize,
    ) -> Result<()> {
        storage(self.cells + retained + 6 * (target.len() + source.len()))?;
        super::add_scaled(model, target, source, factor)
    }
}

fn smith_cells(smith: &Smith) -> usize {
    smith.rows.cells() + smith.columns.cells() + 2 * smith.factors.len()
}

// A wide coordinate may be a valid cycle even when its signed coordinate
// vector cannot be materialized. The ordinary callers then use the same wide
// reduction as a difference of cycles. Smith matrix construction needs an
// actual signed coordinate vector for each incoming column.
fn kernel_coordinates(
    model: &mut Model,
    smith: &Smith,
    width: usize,
    chain: &Vector,
    name: &str,
    noncycle: &str,
) -> Result<Option<Vector>> {
    check_indices(chain, width, name)?;
    let rank = smith.factors.len();
    let mut coordinates = Vector::new();
    for i in 0..width {
        let value = dot_wide(model, smith.columns.coordinate(i), chain)?;
        if value.is_zero() {
            continue;
        }
        if i < rank {
            return Err(Error::plain(noncycle));
        }
        let Some(value) = value.signed() else {
            return Ok(None);
        };
        storage(6 * (coordinates.len() + 1))?;
        coordinates.insert(i - rank, value);
    }
    Ok(Some(coordinates))
}

fn dot_wide(model: &mut Model, a: &Vector, b: &Vector) -> Result<Wide<9>> {
    let (shorter, longer) = if a.len() < b.len() { (a, b) } else { (b, a) };
    model.spend(1 + shorter.len() * (1 + longer.len().max(1).ilog2() as usize))?;
    // Nine 32-bit limbs hold the exact sum of the bounded frame's
    // 128-by-128-bit products, including cancelling endpoint terms.
    let mut sum = Wide::<9>::from_i128(0);
    for (index, &coefficient) in shorter {
        if let Some(&other) = longer.get(index) {
            sum = sum.add(Wide::product(coefficient, other))?;
        }
    }
    Ok(sum)
}

fn residue<const N: usize>(model: &mut Model, value: Wide<N>, order: i128) -> Result<i128> {
    if let Some(value) = value.signed() {
        return Ok(value.rem_euclid(order));
    }
    let (_, magnitude) = value
        .magnitude
        .div_rem(model, Wide::from_i128(order).magnitude)?;
    let residue = magnitude.small().ok_or_else(arithmetic)? as i128;
    Ok(if value.negative && residue != 0 {
        order - residue
    } else {
        residue
    })
}

fn check_indices(vector: &Vector, width: usize, name: &str) -> Result<()> {
    if vector
        .last_key_value()
        .is_some_and(|(&index, _)| index >= width)
    {
        return Err(Error::plain(format!("{name} chain index is out of range")));
    }
    Ok(())
}
