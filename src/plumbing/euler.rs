use super::involution::{self, EquivariantChains};
use super::{join, Plumbing};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::linear::{self, Basis};
use crate::model::Model;
use crate::rv_poly::{self, Monomial, Polynomial};

pub(crate) const MAX_VARIABLES: usize = 3;
// The augmented join of m nonempty factors already has at least 2^m cells.
pub(crate) const MAX_MASKS: usize = MAX_PIVOT_CELLS.ilog2() as usize;
type Lift = (Monomial, Box<[usize]>);

pub(crate) fn transgression(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    height: i128,
    width: usize,
    masks: &[usize],
) -> Result<(usize, Polynomial)> {
    if !(1..=MAX_VARIABLES).contains(&width) {
        return Err(Error::plain(
            "plumbing Euler transgression requires one to three selected variables",
        ));
    }
    if masks.is_empty() {
        return Err(Error::plain(
            "plumbing Euler transgression requires at least one character mask",
        ));
    }
    model.spend(masks.len())?;
    if let Some((factor, mask)) = masks
        .iter()
        .enumerate()
        .find(|&(_, &mask)| mask >= 1 << width)
    {
        return Err(Error::plain(format!(
            "plumbing Euler character mask {mask} at factor {factor} exceeds {width} selected variables"
        )));
    }

    let factor = involution::sublevel_chains(model, plumbing, k, height)?;
    if factor.degrees.is_empty() {
        return Err(sphere_error());
    }
    let joined = if masks.len() == 1 {
        None
    } else {
        Some(join::repeat(model, &factor, masks.len())?)
    };
    let chains = joined.as_ref().unwrap_or(&factor);
    let boundaries = Boundaries::build(model, chains, width)?;
    let actions = actions(model, chains, &factor.reflection, masks, width)?;
    polynomial(model, chains, &boundaries, &actions)
}

struct Boundaries {
    by_source_degree: Vec<Basis>,
    sphere_degree: usize,
    vertex: usize,
    storage: usize,
}

impl Boundaries {
    fn build(model: &mut Model, chains: &EquivariantChains, width: usize) -> Result<Self> {
        let size = chains.degrees.len();
        model.spend(size)?;
        let max_degree = *chains.degrees.iter().max().ok_or_else(sphere_error)?;
        let augmented = [size];
        // Reserve the generator permutations, augmented boundary check, and
        // scratch supports for sparse reduction, chain verification and twists.
        let mut storage = (width + 8) * (size + 1) + 8 * (max_degree + 2);
        check_storage(storage)?;
        let mut by_source_degree: Vec<_> = (0..=max_degree + 1).map(|_| Basis::default()).collect();
        let mut counts = vec![0usize; max_degree + 1];
        let mut vertex = None;
        for (cell, &degree) in chains.degrees.iter().enumerate() {
            if degree == 0 {
                vertex.get_or_insert(cell);
            }
            counts[degree] += 1;
            let basis = &mut by_source_degree[degree];
            let before = basis.cells();
            basis.insert_traced(
                model,
                faces(chains, &augmented, cell).to_vec(),
                vec![cell],
                |_, image, witness| {
                    if !image.is_empty() {
                        check_storage(storage + 1 + image.len() + witness.len())?;
                    }
                    Ok(())
                },
            )?;
            storage += basis.cells() - before;
        }
        let vertex = vertex.ok_or_else(sphere_error)?;
        let mut sphere_degree = None;
        for (degree, count) in counts.into_iter().enumerate() {
            let outgoing = by_source_degree[degree].rank();
            let incoming = by_source_degree[degree + 1].rank();
            match count.checked_sub(outgoing + incoming) {
                Some(0) => {}
                Some(1) if sphere_degree.is_none() => sphere_degree = Some(degree),
                Some(_) => return Err(sphere_error()),
                None => return Err(chain_error()),
            }
        }
        Ok(Self {
            by_source_degree,
            sphere_degree: sphere_degree.ok_or_else(sphere_error)?,
            vertex,
            storage,
        })
    }
}

fn polynomial(
    model: &mut Model,
    chains: &EquivariantChains,
    boundaries: &Boundaries,
    actions: &[Option<Vec<usize>>],
) -> Result<(usize, Polynomial)> {
    let width = actions.len();
    let top = boundaries.sphere_degree + 1;
    let mut verify = BoundaryCheck::new(chains.degrees.len());
    let unit = [boundaries.vertex];
    let augmentation = verify.augmented;
    verify.check(model, chains, &unit, &augmentation)?;
    let mut previous = vec![(vec![0; width].into(), (&unit[..]).into())];
    let row_words = 8 + width;
    let mut previous_words = row_words + 1;
    let mut polynomial = Vec::new();

    // In the tensor product of the standard C2 resolutions, the coefficient
    // at alpha is the sum of (1 + J_a) on the lifts at alpha - e_a. In a
    // homology sphere the first possible reduced obstruction is in top degree.
    for degree in 1..=top {
        let free = MAX_PIVOT_CELLS
            .checked_sub(boundaries.storage + previous_words)
            .ok_or_else(storage_error)?;
        let layer = rv_poly::basis(model, width, degree, free / row_words)?;
        let mut current = Vec::with_capacity(layer.len());
        let mut words = row_words * layer.len();
        let basis = &boundaries.by_source_degree[degree];
        for powers in layer {
            let obstruction = obstruction(model, &powers, &previous, actions)?;
            verify.check(model, chains, &obstruction, &[])?;
            if degree == top {
                // The reduced homology in this degree is one-dimensional.
                // A closed chain pairs to one with its nonzero dual exactly
                // when its boundary remainder is nonzero.
                if !basis.reduce(model, obstruction)?.is_empty() {
                    polynomial.push(powers);
                }
            } else {
                let (remainder, lift) =
                    basis.reduce_with_witness(model, obstruction.clone(), Vec::new())?;
                if !remainder.is_empty() {
                    return Err(chain_error());
                }
                verify.check(model, chains, &lift, &obstruction)?;
                words += lift.len();
                if words > free {
                    return Err(storage_error());
                }
                current.push((powers, lift.into_boxed_slice()));
            }
        }
        previous = current;
        previous_words = words;
    }
    Ok((top, polynomial.into()))
}

fn obstruction(
    model: &mut Model,
    powers: &[usize],
    previous: &[Lift],
    actions: &[Option<Vec<usize>>],
) -> Result<Vec<usize>> {
    let mut lower = [0; MAX_VARIABLES];
    let lower = &mut lower[..powers.len()];
    lower.copy_from_slice(powers);
    let mut result = Vec::new();
    for (axis, permutation) in actions.iter().enumerate() {
        let Some(permutation) = permutation else {
            continue;
        };
        if lower[axis] == 0 {
            continue;
        }
        lower[axis] -= 1;
        model.spend(powers.len() * (1 + previous.len().ilog2() as usize))?;
        let index = previous
            .binary_search_by(|(monomial, _)| monomial.as_ref().cmp(lower))
            .map_err(|_| chain_error())?;
        lower[axis] += 1;
        let (_, chain) = &previous[index];
        model.spend(sort_work(chain.len()))?;
        let mut reflected: Vec<_> = chain.iter().map(|&cell| permutation[cell]).collect();
        reflected.sort_unstable();
        let difference = linear::xor(model, chain, &reflected)?;
        result = linear::xor(model, &result, &difference)?;
    }
    Ok(result)
}

fn actions(
    model: &mut Model,
    chains: &EquivariantChains,
    factor_reflection: &[usize],
    masks: &[usize],
    width: usize,
) -> Result<Vec<Option<Vec<usize>>>> {
    let size = chains.degrees.len();
    let radix = factor_reflection.len() + 1;
    let mut places = Vec::with_capacity(masks.len());
    let mut next = 1usize;
    for &mask in masks {
        places.push((next, mask));
        next = next.checked_mul(radix).ok_or_else(storage_error)?;
    }
    if next != size + 1 {
        return Err(chain_error());
    }
    let mut all = Vec::with_capacity(width);
    let mut mapped = Vec::new();
    for axis in 0..width {
        let active: Vec<_> = places
            .iter()
            .filter_map(|&(place, mask)| (mask & (1 << axis) != 0).then_some(place))
            .collect();
        if active.is_empty() {
            all.push(None);
            continue;
        }
        model.spend(size * (2 + active.len()))?;
        let mut permutation = Vec::with_capacity(size);
        // Join codes store the empty face as zero and factor cell i as i+1.
        // Changing the selected digits gives commuting involutions because
        // each generator uses the same reflection on any shared factor.
        for code in 1..=size {
            let mut image = code;
            for &place in &active {
                let digit = (code / place) % radix;
                if digit != 0 {
                    image = image - digit * place + (factor_reflection[digit - 1] + 1) * place;
                }
            }
            permutation.push(image - 1);
        }
        for (cell, &image) in permutation.iter().enumerate() {
            if chains.degrees[image] != chains.degrees[cell] || permutation[image] != cell {
                return Err(chain_error());
            }
            let faces = &chains.boundary[cell];
            model.spend(1 + sort_work(faces.len()))?;
            mapped.clear();
            mapped.extend(faces.iter().map(|&face| permutation[face]));
            mapped.sort_unstable();
            if mapped != chains.boundary[image] {
                return Err(chain_error());
            }
        }
        all.push(Some(permutation));
    }
    Ok(all)
}

struct BoundaryCheck {
    augmented: [usize; 1],
    parity: Vec<bool>,
}

impl BoundaryCheck {
    fn new(size: usize) -> Self {
        Self {
            augmented: [size],
            parity: vec![false; size + 1],
        }
    }

    fn check(
        &mut self,
        model: &mut Model,
        chains: &EquivariantChains,
        chain: &[usize],
        expected: &[usize],
    ) -> Result<()> {
        model.spend(chain.len() + expected.len())?;
        let mut remaining = 0usize;
        let mut toggle = |row| {
            let bit = &mut self.parity[row];
            if *bit {
                remaining -= 1;
            } else {
                remaining += 1;
            }
            *bit ^= true;
        };
        for &cell in chain {
            let boundary = faces(chains, &self.augmented, cell);
            model.spend(boundary.len())?;
            for &face in boundary {
                toggle(face);
            }
        }
        for &row in expected {
            toggle(row);
        }
        // A successful check leaves the reusable parity buffer cleared.
        if remaining != 0 {
            return Err(chain_error());
        }
        Ok(())
    }
}

fn faces<'a>(chains: &'a EquivariantChains, augmented: &'a [usize; 1], cell: usize) -> &'a [usize] {
    if chains.degrees[cell] == 0 {
        augmented
    } else {
        &chains.boundary[cell]
    }
}

fn sort_work(size: usize) -> usize {
    size * (1 + size.max(1).ilog2() as usize)
}

fn check_storage(words: usize) -> Result<()> {
    if words > MAX_PIVOT_CELLS {
        return Err(storage_error());
    }
    Ok(())
}

fn storage_error() -> Error {
    Error::plain("plumbing Euler transgression exceeds the chain storage limit")
}

fn sphere_error() -> Error {
    Error::plain("plumbing Euler transgression requires a nonempty F2 homology sphere")
}

fn chain_error() -> Error {
    Error::plain("plumbing Euler transgression could not certify its chain identities")
}
