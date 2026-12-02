use std::collections::{BTreeMap, HashMap};

use super::{sublevel, Plumbing, MAX_RANK};
use crate::complex::{xor_sorted, MAX_PIVOT_CELLS};
use crate::error::{Error, Result};
use crate::model::Model;

const MAX_CUBES: usize = 50_000;
const MAX_CUBE_STORAGE: usize = 1_000_000;

pub(crate) struct Cube {
    pub(crate) anchor: Vec<i128>,
    pub(crate) mask: u32,
    pub(crate) weight: i128,
}

impl Cube {
    pub(crate) fn degree(&self) -> usize {
        self.mask.count_ones() as usize
    }
}

pub(crate) struct CubicalComplex {
    pub(crate) cells: Vec<Cube>,
    pub(crate) boundary: Vec<Vec<usize>>,
}

pub(crate) fn build(
    model: &mut Model,
    vertices: &BTreeMap<Vec<i128>, i128>,
) -> Result<CubicalComplex> {
    let size = vertices.len();
    let rank = vertices
        .first_key_value()
        .map_or(0, |(anchor, _)| anchor.len());
    if rank > MAX_RANK {
        return Err(Error::plain(
            "plumbing cubical vertices have incompatible coordinates",
        ));
    }
    // Coordinates, weights, masks and incidences are query workspace.
    let cube_storage = rank + 4;
    let mut storage = size.saturating_mul(cube_storage);
    check_cube_limits(size, storage)?;
    model.spend(size * (rank + 1))?;
    if vertices.keys().any(|anchor| anchor.len() != rank) {
        return Err(Error::plain(
            "plumbing cubical vertices have incompatible coordinates",
        ));
    }

    // Integer anchor IDs preserve the lexicographic order and let face keys
    // share coordinates even when many cells have the same anchor.
    let anchors: Vec<_> = vertices.keys().map(Vec::as_slice).collect();
    let anchor_indices: HashMap<_, _> = anchors.iter().copied().zip(0..size).collect();
    let mut cubes: Vec<_> = vertices
        .values()
        .enumerate()
        .map(|(anchor, &weight)| ((anchor, 0u32), weight))
        .collect();
    let mut indices: HashMap<_, _> = cubes.iter().map(|&(key, _)| key).zip(0..size).collect();
    let mut above = vec![None; size];
    let mut coordinate = [0; MAX_RANK];
    let coordinate = &mut coordinate[..rank];

    // Before adding axis i, all cells use only earlier axes. Two opposite
    // faces are present exactly when every corner of their extrusion exists.
    for axis in 0..rank {
        model.spend(size * (rank + 1) + cubes.len())?;
        for (destination, anchor) in above.iter_mut().zip(&anchors) {
            coordinate.copy_from_slice(anchor);
            *destination = upper_anchor(&anchor_indices, coordinate, axis);
        }
        for i in 0..cubes.len() {
            let ((anchor, mask), weight) = cubes[i];
            let Some(upper) = above[anchor].and_then(|upper| indices.get(&(upper, mask))) else {
                continue;
            };
            let key = (anchor, mask | (1 << axis));
            let weight = weight.max(cubes[*upper].1);
            storage += cube_storage + 2 * key.1.count_ones() as usize;
            check_cube_limits(cubes.len() + 1, storage)?;
            indices.insert(key, cubes.len());
            cubes.push((key, weight));
        }
    }

    model.spend(sort_work(cubes.len()))?;
    cubes.sort_unstable_by_key(|&((anchor, mask), weight)| {
        (weight, mask.count_ones(), anchor, mask)
    });
    indices.clear();
    for (index, &(key, _)) in cubes.iter().enumerate() {
        indices.insert(key, index);
    }

    let mut cells = Vec::with_capacity(cubes.len());
    let mut boundary = Vec::with_capacity(cubes.len());
    for ((anchor, mask), weight) in cubes {
        let degree = mask.count_ones() as usize;
        model.spend(1 + rank * (degree + 1) + sort_work(2 * degree))?;
        let mut faces = Vec::with_capacity(2 * degree);
        coordinate.copy_from_slice(anchors[anchor]);
        let mut axes = mask;
        while axes != 0 {
            let axis = axes.trailing_zeros() as usize;
            axes &= axes - 1;
            let face = mask ^ (1 << axis);
            let upper = upper_anchor(&anchor_indices, coordinate, axis)
                .ok_or_else(|| Error::plain("missing upper vertex of a plumbing cube"))?;
            faces.push(indices[&(anchor, face)]);
            faces.push(indices[&(upper, face)]);
        }
        faces.sort_unstable();
        cells.push(Cube {
            anchor: anchors[anchor].to_vec(),
            mask,
            weight,
        });
        boundary.push(faces);
    }
    Ok(CubicalComplex { cells, boundary })
}

fn upper_anchor(
    indices: &HashMap<&[i128], usize>,
    anchor: &mut [i128],
    axis: usize,
) -> Option<usize> {
    let coordinate = anchor[axis];
    anchor[axis] = coordinate.checked_add(1)?;
    let upper = indices.get(&*anchor).copied();
    anchor[axis] = coordinate;
    upper
}

fn check_cube_limits(count: usize, storage: usize) -> Result<()> {
    if count > MAX_CUBES {
        return Err(Error::plain(
            "plumbing cubical complex exceeds the cell limit",
        ));
    }
    if storage > MAX_CUBE_STORAGE {
        return Err(Error::plain(
            "plumbing cubical complex exceeds the storage limit",
        ));
    }
    Ok(())
}

pub(crate) struct Bar {
    pub(crate) degree: usize,
    pub(crate) birth: i128,
    // None records survival through the inclusive barcode cutoff.
    pub(crate) death: Option<i128>,
}

impl Bar {
    pub(crate) fn interval(&self, cutoff: i128) -> String {
        match self.death {
            Some(death) => format!("[{},{death})", self.birth),
            None => format!("[{},{cutoff}] (through cutoff)", self.birth),
        }
    }
}

pub(crate) struct Barcode {
    pub(crate) cutoff: i128,
    pub(crate) bars: Vec<Bar>,
}

impl Barcode {
    pub(crate) fn rank(
        &self,
        model: &mut Model,
        degree: usize,
        source: i128,
        target: i128,
    ) -> Result<usize> {
        check_levels(source, target)?;
        if target > self.cutoff {
            return Err(Error::plain(
                "plumbing persistent rank target level exceeds the barcode cutoff",
            ));
        }
        model.spend(self.bars.len())?;
        Ok(self
            .bars
            .iter()
            .filter(|bar| {
                bar.degree == degree
                    && bar.birth <= source
                    && bar.death.is_none_or(|death| target < death)
            })
            .count())
    }

    fn push(&mut self, (birth, degree): (i128, usize), death: Option<i128>) {
        self.bars.push(Bar {
            degree,
            birth,
            death,
        });
    }
}

pub(crate) fn barcode(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    cutoff: i128,
) -> Result<Barcode> {
    let complex = {
        let vertices = sublevel::vertices(model, plumbing, k, cutoff)?;
        build(model, &vertices)?
    };
    reduce(model, &complex, cutoff)
}

pub(crate) fn persistent_rank(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    degree: usize,
    source: i128,
    target: i128,
) -> Result<usize> {
    check_levels(source, target)?;
    barcode(model, plumbing, k, target)?.rank(model, degree, source, target)
}

fn check_levels(source: i128, target: i128) -> Result<()> {
    if source > target {
        return Err(Error::plain(
            "plumbing persistent rank requires source level at most target level",
        ));
    }
    Ok(())
}

// The caller supplies a cubical complex complete through the requested cutoff.
pub(crate) fn reduce(model: &mut Model, complex: &CubicalComplex, cutoff: i128) -> Result<Barcode> {
    let size = complex.cells.partition_point(|cube| cube.weight <= cutoff);
    reduce_columns(model, &complex.boundary[..size], cutoff, |i| {
        let cube = &complex.cells[i];
        (cube.weight, cube.degree())
    })
}

// The boundary of each cell is a sorted support in earlier cells.
pub(crate) fn reduce_filtered(
    model: &mut Model,
    grades: &[(i128, usize)],
    boundary: &[Vec<usize>],
    cutoff: i128,
) -> Result<Barcode> {
    model.spend(grades.len())?;
    if grades.len() != boundary.len() || !grades.is_sorted() {
        return Err(Error::plain(
            "plumbing persistence requires a complex ordered by level and degree",
        ));
    }
    let size = grades.partition_point(|&(weight, _)| weight <= cutoff);
    reduce_columns(model, &boundary[..size], cutoff, |i| grades[i])
}

fn reduce_columns(
    model: &mut Model,
    boundary: &[Vec<usize>],
    cutoff: i128,
    grade: impl Fn(usize) -> (i128, usize),
) -> Result<Barcode> {
    let size = boundary.len();
    let mut retained = size.saturating_mul(4);
    check_pivot_storage(retained)?;
    model.spend(size)?;
    let mut births = vec![false; size];
    let mut pivots: Vec<Vec<usize>> = vec![Vec::new(); size];
    let mut barcode = Barcode {
        cutoff,
        bars: Vec::new(),
    };

    for (index, faces) in boundary.iter().enumerate() {
        let (weight, degree) = grade(index);
        model.spend(1 + faces.len())?;
        if faces
            .iter()
            .any(|&face| face >= index || grade(face).1.checked_add(1) != Some(degree))
            || !faces.windows(2).all(|pair| pair[0] < pair[1])
        {
            return Err(Error::plain("invalid plumbing persistence boundary column"));
        }
        check_pivot_storage(retained + faces.len())?;
        let mut column = faces.clone();
        while let Some(&last) = column.last() {
            let pivot = &pivots[last];
            if pivot.is_empty() {
                break;
            }
            let capacity = column.len() + pivot.len();
            check_pivot_storage(retained + column.capacity() + capacity)?;
            model.spend(capacity)?;
            column = xor_sorted(&column, pivot);
        }

        if let Some(&last) = column.last() {
            if !births[last] {
                return Err(Error::plain(
                    "plumbing persistence boundary does not square to zero",
                ));
            }
            births[last] = false;
            let birth = grade(last);
            if birth.0 < weight {
                barcode.push(birth, Some(weight));
            }
            retained += column.capacity();
            pivots[last] = column;
        } else {
            births[index] = true;
        }
    }

    model.spend(size)?;
    for (index, survives) in births.into_iter().enumerate() {
        if survives {
            barcode.push(grade(index), None);
        }
    }
    model.spend(sort_work(barcode.bars.len()))?;
    barcode
        .bars
        .sort_unstable_by_key(|bar| (bar.degree, bar.birth, bar.death.is_none(), bar.death));
    Ok(barcode)
}

fn check_pivot_storage(cells: usize) -> Result<()> {
    if cells > MAX_PIVOT_CELLS {
        return Err(Error::plain(
            "plumbing barcode reduction exceeds the storage limit",
        ));
    }
    Ok(())
}

fn sort_work(size: usize) -> usize {
    size * (1 + size.max(1).ilog2() as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn restricted_square_has_a_finite_hole() {
        let mut vertices = BTreeMap::new();
        for x in 0..=2 {
            for y in 0..=2 {
                let weight = match (x, y) {
                    (1, 1) => 2,
                    (2, 2) => 1,
                    _ => 0,
                };
                vertices.insert(vec![x, y], weight);
            }
        }
        let mut model = Model::new();
        let complex = success(build(&mut model, &vertices));
        assert_eq!(complex.cells.len(), 25);
        for (index, faces) in complex.boundary.iter().enumerate() {
            let cube = &complex.cells[index];
            assert_eq!(faces.len(), 2 * cube.degree());
            let mut second_boundary = Vec::new();
            for &face in faces {
                assert!(face < index);
                assert!(complex.cells[face].weight <= cube.weight);
                second_boundary = xor_sorted(&second_boundary, &complex.boundary[face]);
            }
            assert!(second_boundary.is_empty());
        }

        let through_one = success(reduce(&mut model, &complex, 1));
        assert_eq!(success(through_one.rank(&mut model, 1, 0, 1)), 0);
        assert_eq!(success(through_one.rank(&mut model, 1, 1, 1)), 1);
        assert!(through_one.rank(&mut model, 1, 1, 2).is_err());
        let cycle = &through_one.bars[1];
        assert_eq!((cycle.degree, cycle.birth, cycle.death), (1, 1, None));

        let grades: Vec<_> = complex
            .cells
            .iter()
            .map(|cube| (cube.weight, cube.degree()))
            .collect();
        let filled = success(reduce_filtered(&mut model, &grades, &complex.boundary, 2));
        let bars: Vec<_> = filled
            .bars
            .iter()
            .map(|bar| (bar.degree, bar.birth, bar.death))
            .collect();
        assert_eq!(bars, [(0, 0, None), (1, 1, Some(2))]);
        assert_eq!(success(filled.rank(&mut model, 1, 1, 2)), 0);
        assert!(filled.rank(&mut model, 1, 2, 1).is_err());
    }

    #[test]
    fn cubical_neighbors_do_not_wrap_at_i128_bounds() {
        let vertices = BTreeMap::from([
            (vec![i128::MIN], 0),
            (vec![i128::MAX - 1], 0),
            (vec![i128::MAX], 0),
        ]);
        let mut model = Model::new();
        let complex = success(build(&mut model, &vertices));
        assert_eq!(complex.cells.len(), 4);
        assert_eq!(complex.cells[3].anchor, [i128::MAX - 1]);
        assert_eq!(complex.boundary[3], [1, 2]);
        let barcode = success(reduce(&mut model, &complex, 0));
        assert_eq!(barcode.bars.len(), 2);
        assert_eq!(success(barcode.rank(&mut model, 0, 0, 0)), 2);
    }
}
