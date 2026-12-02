use std::collections::BTreeMap;

use super::Plumbing;
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_lens::{self, Rational};
use crate::rv_qp_quad::Wide;
use crate::wide_integer::Natural;

// Room and its discriminant may combine the determinant, two characteristic
// entries, and multiple leading minors. Keep them wide until producing a value.
const LIMBS: usize = 22;
type Integer = Wide<LIMBS>;
type Magnitude = Natural<LIMBS>;

struct Slice {
    previous: u128,
    pivot: u128,
    row: Vec<i128>,
    linear: Integer,
}

pub(crate) fn vertices(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    level: i128,
) -> Result<BTreeMap<Vec<i128>, i128>> {
    let slices = decompose(model, plumbing, k)?;
    let mut coordinates = vec![Integer::from_i128(0); slices.len()];
    let norm = radius(model, &slices, &coordinates)?;
    let room = Integer::product(level, plumbing.determinant())
        .multiply(8)?
        .add(positive(norm))?;
    let mut result = BTreeMap::new();
    if !room.negative || room.is_zero() {
        search(
            model,
            &slices,
            &mut coordinates,
            room.magnitude,
            &mut |model, coordinates, remaining| {
                let cells = coordinates.len() + 1;
                let count = result.len() + 1;
                if count * cells > MAX_PIVOT_CELLS {
                    return Err(Error::plain(
                        "plumbing sublevel exceeds the vertex storage limit",
                    ));
                }
                model.spend(cells * (1 + count.ilog2() as usize))?;
                let point = coordinates
                    .iter()
                    .map(|entry| entry.signed().ok_or_else(arithmetic))
                    .collect::<Result<Vec<_>>>()?;
                let (difference, remainder) = remaining.divide_u32(8);
                if remainder != 0 {
                    return Err(inexact());
                }
                let weight = Integer::from_i128(level)
                    .add(positive(difference).negate())?
                    .signed()
                    .ok_or_else(arithmetic)?;
                result.insert(point, weight);
                Ok(())
            },
        )?;
    }
    Ok(result)
}

pub(crate) fn extrema(vertices: &BTreeMap<Vec<i128>, i128>) -> Option<(i128, usize)> {
    let minimum = *vertices.values().min()?;
    Some((
        minimum,
        vertices.values().filter(|&&w| w == minimum).count(),
    ))
}

pub(crate) fn correction(model: &mut Model, plumbing: &Plumbing, k: &[i128]) -> Result<Rational> {
    let slices = decompose(model, plumbing, k)?;
    let mut coordinates = vec![Integer::from_i128(0); slices.len()];
    // Rounding from the last coordinate to the first gives a certified seed
    // whose radius is independent of the size of a lattice translation of k.
    for (j, slice) in slices.iter().enumerate().rev() {
        let center = slice.center(model, &coordinates[j + 1..])?;
        let step = slice.step();
        let (mut quotient, remainder) = center.magnitude.divide(model, step)?;
        if remainder > step / 2 || (remainder == step / 2 && center.negative) {
            increment(&mut quotient)?;
        }
        coordinates[j] = Integer {
            magnitude: quotient,
            negative: center.negative,
        };
    }
    let initial = radius(model, &slices, &coordinates)?;
    let mut gain = Magnitude::ZERO;
    search(
        model,
        &slices,
        &mut coordinates,
        initial,
        &mut |_, _, remaining| {
            if remaining.cmp(gain).is_gt() {
                gain = remaining;
            }
            Ok(())
        },
    )?;

    // The gain measures the drop in (k - 2*A*x)^T A^-1 (k - 2*A*x).
    // Scale it by det(A) before subtracting it from the exact seed numerator.
    let det = plumbing.determinant();
    let optimum = initial.difference(gain.multiply_u128(det as u128).ok_or_else(arithmetic)?);
    let numerator =
        Integer::product(plumbing.rank() as i128, det).add(positive(optimum).negate())?;
    let denominator = Magnitude::from_small(det as u128)
        .multiply_u128(4)
        .ok_or_else(arithmetic)?;
    let common = numerator.magnitude.gcd(model, denominator)?;
    let reduced = |model: &mut Model, value: Magnitude| {
        value.divide_exact(model, common)?.ok_or_else(inexact)
    };
    let a = reduced(model, numerator.magnitude)?
        .signed(numerator.negative)
        .ok_or_else(arithmetic)?;
    let b = reduced(model, denominator)?
        .small()
        .ok_or_else(arithmetic)?;
    rv_lens::fraction(model, &[a], b)
}

fn decompose(model: &mut Model, plumbing: &Plumbing, k: &[i128]) -> Result<Vec<Slice>> {
    plumbing.check_characteristic(k)?;
    let mut gram = plumbing.gram().to_vec();
    let mut linear: Vec<_> = k.iter().copied().map(Integer::from_i128).collect();
    let mut slices = Vec::with_capacity(gram.len());
    let mut previous = 1;
    for i in 0..gram.len() {
        let (pivot_row, rows) = gram[i..].split_first_mut().expect("pivot row exists");
        let pivot = pivot_row[i];
        if pivot <= 0 {
            return Err(inexact());
        }
        let slice = Slice {
            previous,
            pivot: pivot as u128,
            row: pivot_row[i + 1..].to_vec(),
            linear: linear[i],
        };
        for (offset, (row, &cross)) in rows.iter_mut().zip(&slice.row).enumerate() {
            model.spend(1 + slice.row.len())?;
            let b = &mut linear[i + 1 + offset];
            let value = b
                .multiply(pivot)?
                .add(slice.linear.multiply(cross)?.negate())?;
            *b = Integer {
                magnitude: exact_divide(model, value.magnitude, previous)?,
                negative: value.negative,
            };
            for (coefficient, &corner) in row[i + 1..].iter_mut().zip(&slice.row) {
                let value = Integer::product(pivot, *coefficient)
                    .add(Integer::product(cross, corner).negate())?;
                *coefficient = exact_divide(model, value.magnitude, previous)?
                    .signed(value.negative)
                    .ok_or_else(arithmetic)?;
            }
        }
        previous = slice.pivot;
        slices.push(slice);
    }
    Ok(slices)
}

impl Slice {
    fn step(&self) -> u128 {
        // Positive pivots come from the signed coefficient range of Plumbing.
        2 * self.pivot
    }

    fn center(&self, model: &mut Model, suffix: &[Integer]) -> Result<Integer> {
        model.spend(1 + suffix.len())?;
        let dot = self
            .row
            .iter()
            .zip(suffix)
            .try_fold(Integer::from_i128(0), |sum, (&coefficient, &coordinate)| {
                sum.add(coordinate.multiply(coefficient)?)
            })?;
        self.linear.add(dot.multiply(-2)?)
    }

    fn displacement(&self, coordinate: Integer, center: Integer) -> Result<Integer> {
        let scaled = Integer {
            magnitude: coordinate
                .magnitude
                .multiply_u128(self.step())
                .ok_or_else(arithmetic)?,
            negative: coordinate.negative,
        };
        scaled.add(center.negate())
    }
}

// Start with F = y^T A y - 2*k^T y - 8*h for y = 2*x. After eliminating j
// coordinates, scale the remaining quadratic by the j-th leading minor.
// If R is minus the next scaled quadratic at a fixed suffix, including x in
// that suffix gives room (previous*R - (2*pivot*x - center)^2)/pivot.
// At a leaf the room is eight times the gap in weights. Reversing the same
// recurrence starting from zero gives det(A) times the squared distance from
// the continuous minimizer in the coordinates 2*x, for any integer point.
fn radius(model: &mut Model, slices: &[Slice], point: &[Integer]) -> Result<Magnitude> {
    let mut room = Magnitude::ZERO;
    for (j, slice) in slices.iter().enumerate() {
        let center = slice.center(model, &point[j + 1..])?;
        let displacement = slice.displacement(point[j], center)?.magnitude;
        let mut scaled = room.multiply_u128(slice.pivot).ok_or_else(arithmetic)?;
        scaled
            .add_multiple(square(displacement)?, 1)
            .ok_or_else(arithmetic)?;
        room = exact_divide(model, scaled, slice.previous)?;
    }
    Ok(room)
}

fn search(
    model: &mut Model,
    slices: &[Slice],
    point: &mut [Integer],
    room: Magnitude,
    visit: &mut impl FnMut(&mut Model, &[Integer], Magnitude) -> Result<()>,
) -> Result<()> {
    let Some((slice, prefix)) = slices.split_last() else {
        return visit(model, point, room);
    };
    let j = prefix.len();
    let scaled = room.multiply_u128(slice.previous).ok_or_else(arithmetic)?;
    let radius = positive(scaled.integer_sqrt(model)?);
    let center = slice.center(model, &point[j + 1..])?;
    let step = slice.step();
    let mut first = bound(model, center.add(radius.negate())?, step, true)?;
    let last = bound(model, center.add(radius)?, step, false)?;
    let mut order = first.add(last.negate())?;
    let mut displacement = slice.displacement(first, center)?;
    let stride = positive(Magnitude::from_small(step));
    let one = Integer::from_i128(1);
    while order.negative || order.is_zero() {
        model.spend(1)?;
        let available = scaled.difference(square(displacement.magnitude)?);
        point[j] = first;
        let remaining = exact_divide(model, available, slice.pivot)?;
        search(model, prefix, point, remaining, visit)?;
        first = first.add(one)?;
        displacement = displacement.add(stride)?;
        order = order.add(one)?;
    }
    Ok(())
}

fn bound(model: &mut Model, value: Integer, step: u128, ceiling: bool) -> Result<Integer> {
    let (mut quotient, remainder) = value.magnitude.divide(model, step)?;
    if remainder != 0 && ceiling != value.negative {
        increment(&mut quotient)?;
    }
    Ok(Integer {
        magnitude: quotient,
        negative: value.negative,
    })
}

fn positive(magnitude: Magnitude) -> Integer {
    Integer {
        magnitude,
        negative: false,
    }
}

fn increment(value: &mut Magnitude) -> Result<()> {
    value
        .add_multiple(Magnitude::from_small(1), 1)
        .ok_or_else(arithmetic)
}

fn square(value: Magnitude) -> Result<Magnitude> {
    value.checked_product(value).ok_or_else(arithmetic)
}

fn exact_divide(model: &mut Model, value: Magnitude, divisor: u128) -> Result<Magnitude> {
    let (quotient, remainder) = value.divide(model, divisor)?;
    if remainder != 0 {
        return Err(inexact());
    }
    Ok(quotient)
}

fn arithmetic() -> Error {
    Error::plain("plumbing sublevel arithmetic exceeds its exact coefficient range")
}

fn inexact() -> Error {
    Error::plain("nonintegral plumbing sublevel elimination step")
}
