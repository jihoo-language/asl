use std::collections::HashMap;

use super::persistence::{self, Barcode, CubicalComplex};
use super::{dot, sublevel, Plumbing, MAX_RANK};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_qp_quad::Wide;

const MAX_LAYER_STORAGE: usize = 1_000_000;

// A cellular basis with nonnegative degrees, sorted boundary supports and a
// degree-preserving involution permuting the cells and commuting with d.
pub(crate) struct EquivariantChains {
    pub(crate) degrees: Vec<usize>,
    pub(crate) boundary: Vec<Vec<usize>>,
    pub(crate) reflection: Vec<usize>,
}

pub(crate) struct InvolutiveBarcode {
    barcode: Barcode,
    shift: usize,
}

impl InvolutiveBarcode {
    pub(crate) fn cutoff(&self) -> i128 {
        self.barcode.cutoff
    }

    pub(crate) fn bars(&self) -> impl ExactSizeIterator<Item = (i128, i128, Option<i128>)> + '_ {
        self.barcode.bars.iter().map(|bar| {
            (
                bar.degree as i128 - self.shift as i128,
                bar.birth,
                bar.death,
            )
        })
    }
}

pub(crate) fn barcode(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    layers: usize,
    cutoff: i128,
) -> Result<InvolutiveBarcode> {
    let shift = layer_shift(layers)?;
    let (complex, reflection) = cubical_sublevel(model, plumbing, k, cutoff)?;
    let barcode = if layers == 1 || complex.cells.is_empty() {
        persistence::reduce(model, &complex, cutoff)?
    } else {
        let (grades, boundary) = extend(
            model,
            &complex.boundary,
            &reflection,
            layers,
            |cell, column| {
                let cube = &complex.cells[cell];
                (cube.weight, cube.degree() + column)
            },
        )?;
        persistence::reduce_filtered(model, &grades, &boundary, cutoff)?
    };
    Ok(InvolutiveBarcode { barcode, shift })
}

pub(crate) fn column_barcode(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    layers: usize,
    height: i128,
) -> Result<InvolutiveBarcode> {
    layer_shift(layers)?;
    let chains = sublevel_chains(model, plumbing, k, height)?;
    chain_column_barcode(model, &chains, layers)
}

pub(crate) fn chain_column_barcode(
    model: &mut Model,
    chains: &EquivariantChains,
    layers: usize,
) -> Result<InvolutiveBarcode> {
    let shift = layer_shift(layers)?;
    let (grades, boundary) = extend(
        model,
        &chains.boundary,
        &chains.reflection,
        layers,
        |cell, column| (column as i128, chains.degrees[cell] + column),
    )?;
    let barcode = persistence::reduce_filtered(model, &grades, &boundary, shift as i128)?;
    Ok(InvolutiveBarcode { barcode, shift })
}

pub(crate) fn layer_shift(layers: usize) -> Result<usize> {
    layers.checked_sub(1).ok_or_else(|| {
        Error::plain("plumbing involutive persistence requires at least one u layer")
    })
}

pub(crate) fn sublevel_chains(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    height: i128,
) -> Result<EquivariantChains> {
    let (complex, reflection) = cubical_sublevel(model, plumbing, k, height)?;
    model.spend(complex.cells.len())?;
    Ok(EquivariantChains {
        degrees: complex.cells.iter().map(|cube| cube.degree()).collect(),
        boundary: complex.boundary,
        reflection,
    })
}

pub(super) fn cubical_sublevel(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    height: i128,
) -> Result<(CubicalComplex, Vec<usize>)> {
    let center = center(model, plumbing, k)?;
    let complex = {
        let vertices = sublevel::vertices(model, plumbing, k, height)?;
        persistence::build(model, &vertices)?
    };
    let reflection = permutation(model, &complex, &center[..plumbing.rank()])?;
    Ok((complex, reflection))
}

pub(crate) fn rank(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    layers: usize,
    degree: i128,
    source: i128,
    target: i128,
) -> Result<usize> {
    if source > target {
        return Err(Error::plain(
            "plumbing involutive rank requires source level at most target level",
        ));
    }
    let result = barcode(model, plumbing, k, layers, target)?;
    let shifted_degree = degree
        .checked_add(result.shift as i128)
        .and_then(|degree| usize::try_from(degree).ok());
    match shifted_degree {
        Some(degree) => result.barcode.rank(model, degree, source, target),
        None => Ok(0),
    }
}

// The reflection is x -> c - x for c = A^{-1}k. The center translation
// itself may exceed i128 even when each reflected coordinate fits.
type CenterCoordinate = Wide<9>;

fn center(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
) -> Result<[CenterCoordinate; MAX_RANK]> {
    plumbing.check_characteristic(k)?;
    let mut center = [Wide::from_i128(0); MAX_RANK];
    let determinant = Wide::from_i128(plumbing.determinant());
    model.spend(9 * plumbing.rank() * plumbing.rank())?;
    for (coordinate, row) in center.iter_mut().zip(plumbing.adjugate()) {
        *coordinate = dot::<9>(row, k)?
            .divide_exact(model, determinant)?
            .ok_or_else(|| {
                Error::plain("plumbing involutive persistence requires a self-conjugate characteristic class")
            })?;
    }
    Ok(center)
}

fn reflected_coordinate(center: CenterCoordinate, anchor: i128, direction: bool) -> Result<i128> {
    let mut reflected = center.add(Wide::from_i128(anchor).negate())?;
    if direction {
        reflected = reflected.add(Wide::from_i128(-1))?;
    }
    reflected.signed().ok_or_else(|| {
        Error::plain("plumbing conjugate cube coordinate exceeds the signed i128 range")
    })
}

fn permutation(
    model: &mut Model,
    complex: &CubicalComplex,
    center: &[CenterCoordinate],
) -> Result<Vec<usize>> {
    let size = complex.cells.len();
    if size == 0 {
        return Ok(Vec::new());
    }
    model.spend(size * (2 + 20 * center.len()))?;
    // The cubical builder already bounds the number of entries in this lookup.
    let indices: HashMap<_, _> = complex
        .cells
        .iter()
        .map(|cube| (cube.anchor.as_slice(), cube.mask))
        .zip(0..size)
        .collect();
    let mut reflected = [0; MAX_RANK];
    let reflected = &mut reflected[..center.len()];
    let mut conjugate = Vec::with_capacity(size);
    for cube in &complex.cells {
        for (axis, ((image, &coordinate), &anchor)) in reflected
            .iter_mut()
            .zip(center)
            .zip(&cube.anchor)
            .enumerate()
        {
            *image = reflected_coordinate(coordinate, anchor, cube.mask & (1 << axis) != 0)?;
        }
        let &image = indices
            .get(&(&*reflected, cube.mask))
            .ok_or_else(|| Error::plain("plumbing conjugation is missing a reflected cube"))?;
        if complex.cells[image].weight != cube.weight {
            return Err(Error::plain(
                "plumbing conjugation does not preserve cubical weights",
            ));
        }
        conjugate.push(image);
    }

    // Compare dJ and Jd on the cubical basis over F2.
    let mut image_faces = Vec::with_capacity(2 * center.len());
    for (index, &image) in conjugate.iter().enumerate() {
        if conjugate[image] != index {
            return Err(Error::plain(
                "plumbing conjugation does not square to the identity",
            ));
        }
        let faces = &complex.boundary[index];
        model.spend(1 + sort_work(faces.len()))?;
        image_faces.clear();
        image_faces.extend(faces.iter().map(|&face| conjugate[face]));
        image_faces.sort_unstable();
        if image_faces != complex.boundary[image] {
            return Err(Error::plain(
                "plumbing conjugation does not commute with the cubical boundary",
            ));
        }
    }
    Ok(conjugate)
}

type LayeredComplex = (Vec<(i128, usize)>, Vec<Vec<usize>>);

fn extend(
    model: &mut Model,
    faces: &[Vec<usize>],
    reflection: &[usize],
    layers: usize,
    grade_at: impl Fn(usize, usize) -> (i128, usize),
) -> Result<LayeredComplex> {
    let size = faces.len();
    if size == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let shift = layers - 1;
    let generators = size.checked_mul(layers).ok_or_else(layer_storage_error)?;
    if generators > MAX_PIVOT_CELLS / 4 {
        return Err(layer_storage_error());
    }
    model.spend(size + sort_work(generators))?;
    let moved = reflection
        .iter()
        .enumerate()
        .filter(|&(index, &image)| index != image)
        .count();
    let fixed_storage = 9 * generators + 2 * shift * moved;
    let storage = faces
        .iter()
        .map(Vec::len)
        .try_fold(0usize, usize::checked_add)
        .and_then(|entries| entries.checked_mul(layers))
        .and_then(|entries| entries.checked_add(fixed_storage));
    if storage.is_none_or(|storage| storage > MAX_LAYER_STORAGE) {
        return Err(layer_storage_error());
    }

    let grade = |index: usize| grade_at(index % size, shift - index / size);
    let mut order: Vec<_> = (0..generators).collect();
    // The base cell index breaks ties within each layer and total degree.
    order.sort_unstable_by_key(|&index| (grade(index), index));
    let mut positions = vec![0; generators];
    for (position, &index) in order.iter().enumerate() {
        positions[index] = position;
    }

    let mut grades = Vec::with_capacity(generators);
    let mut boundary = Vec::with_capacity(generators);
    // The checked identities imply D²=0: the mixed terms cancel in
    // characteristic two and (1 + J)²=0.
    for index in order {
        let layer = index / size;
        let cell = index % size;
        let faces = &faces[cell];
        let has_twist = layer < shift && reflection[cell] != cell;
        let terms = faces.len() + 2 * usize::from(has_twist);
        model.spend(1 + sort_work(terms))?;
        let mut column = Vec::with_capacity(terms);
        column.extend(faces.iter().map(|&face| positions[layer * size + face]));
        if has_twist {
            let next = (layer + 1) * size;
            column.push(positions[next + cell]);
            column.push(positions[next + reflection[cell]]);
        }
        column.sort_unstable();
        grades.push(grade(index));
        boundary.push(column);
    }
    Ok((grades, boundary))
}

fn sort_work(size: usize) -> usize {
    size * (1 + size.max(1).ilog2() as usize)
}

fn layer_storage_error() -> Error {
    Error::plain("plumbing involutive complex exceeds the layered generator storage limit")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::complex::xor_sorted;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn a_reflected_interval_has_a_fixed_edge() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(&mut model, &[-2], &[]));
        let k = [2];
        let center = success(center(&mut model, &plumbing, &k));
        let vertices = success(sublevel::vertices(&mut model, &plumbing, &k, 0));
        let complex = success(persistence::build(&mut model, &vertices));
        let conjugate = success(permutation(&mut model, &complex, &center[..1]));
        assert_eq!(conjugate, [1, 0, 2]);

        let bar = success(barcode(&mut model, &plumbing, &k, 3, 0));
        assert_eq!(bar.cutoff(), 0);
        assert_eq!(
            bar.bars().collect::<Vec<_>>(),
            [(-2, 0, None), (-1, 0, None), (0, 0, None)]
        );
    }

    #[test]
    fn layer_differential_and_persistence_for_the_star() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(
            &mut model,
            &[-2, -2, -2, -2, -3],
            &[[0, 1], [0, 2], [0, 3], [0, 4]],
        ));
        let k = [0, 0, 0, 0, 1];
        let center = success(center(&mut model, &plumbing, &k));
        let vertices = success(sublevel::vertices(&mut model, &plumbing, &k, 1));
        let complex = success(persistence::build(&mut model, &vertices));
        let conjugate = success(permutation(&mut model, &complex, &center[..5]));
        assert_eq!(complex.cells[0].anchor, [0, 0, 0, 0, 0]);
        assert_eq!(complex.cells[conjugate[0]].anchor, [2, 1, 1, 1, 1]);

        let (grades, boundary) = success(extend(
            &mut model,
            &complex.boundary,
            &conjugate,
            3,
            |cell, column| {
                let cube = &complex.cells[cell];
                (cube.weight, cube.degree() + column)
            },
        ));
        assert_eq!(grades.len(), 3 * complex.cells.len());
        for (index, faces) in boundary.iter().enumerate() {
            let mut second_boundary = Vec::new();
            for &face in faces {
                assert!(face < index);
                assert!(grades[face].0 <= grades[index].0);
                assert_eq!(grades[face].1 + 1, grades[index].1);
                second_boundary = xor_sorted(&second_boundary, &boundary[face]);
            }
            assert!(second_boundary.is_empty());
        }

        let ordinary = success(persistence::reduce(&mut model, &complex, 1));
        let one_layer = success(barcode(&mut model, &plumbing, &k, 1, 1));
        assert!(one_layer.bars().eq(ordinary.bars.iter().map(|bar| (
            bar.degree as i128,
            bar.birth,
            bar.death
        ))));
        let two_layers = success(barcode(&mut model, &plumbing, &k, 2, 1));
        assert_eq!(
            two_layers.bars().collect::<Vec<_>>(),
            [(-1, 0, None), (0, 0, Some(1)), (0, 1, None)]
        );
        assert_eq!(success(rank(&mut model, &plumbing, &k, 2, 0, 0, 1)), 0);
        assert_eq!(success(rank(&mut model, &plumbing, &k, 2, -1, 0, 1)), 1);
    }

    #[test]
    fn validation_and_empty_sublevel() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(&mut model, &[-2], &[]));
        assert!(barcode(&mut model, &plumbing, &[0], 0, 0).is_err());
        assert!(barcode(&mut model, &plumbing, &[2], usize::MAX, 0).is_err());
        assert!(rank(&mut model, &plumbing, &[0], 2, -1, 1, 0).is_err());
        let empty = success(barcode(&mut model, &plumbing, &[0], 2, -1));
        assert_eq!(empty.bars().len(), 0);
        assert_eq!(success(rank(&mut model, &plumbing, &[0], 2, -1, -2, -1)), 0);
        for degree in [i128::MIN, i128::MAX] {
            assert_eq!(
                success(rank(&mut model, &plumbing, &[0], 2, degree, 0, 0)),
                0
            );
        }

        let plumbing = success(Plumbing::new(&mut model, &[-3], &[]));
        let result = barcode(&mut model, &plumbing, &[1], 2, -1);
        let Err(error) = result else {
            panic!("non-self-conjugate class should be rejected");
        };
        assert!(error.message.contains("self-conjugate"));
    }

    #[test]
    fn reflected_coordinate_checks_only_the_exact_result() {
        let center = success(Wide::from_i128(i128::MAX).add(Wide::from_i128(1)));
        assert_eq!(success(reflected_coordinate(center, 1, false)), i128::MAX);
        assert_eq!(success(reflected_coordinate(center, 0, true)), i128::MAX);
        assert!(reflected_coordinate(center, 0, false).is_err());
    }
}
