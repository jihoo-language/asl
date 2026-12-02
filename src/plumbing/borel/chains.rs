use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::integer_smith::{self, Vector};
use crate::model::Model;
use crate::plumbing::involution::{self, EquivariantChains};
use crate::plumbing::persistence::{Cube, CubicalComplex};
use crate::plumbing::{join, Plumbing};

// These indices agree with the underlying cubical or mixed-radix join basis.
pub(crate) struct OrientedChains {
    pub(crate) degrees: Vec<usize>,
    pub(crate) boundary: Vec<Vec<(usize, i8)>>,
    pub(crate) reflection: Vec<(usize, i8)>,
}

#[derive(Clone, Copy)]
pub(crate) enum Twist {
    Trivial,
    Sign,
}

impl Twist {
    pub(crate) fn new(epsilon: i128) -> Result<Self> {
        match epsilon {
            1 => Ok(Self::Trivial),
            -1 => Ok(Self::Sign),
            _ => Err(Error::plain(
                "plumbing Borel coefficient sign must be 1 or -1",
            )),
        }
    }

    pub(crate) fn sign(self) -> i128 {
        match self {
            Self::Trivial => 1,
            Self::Sign => -1,
        }
    }
}

pub(crate) fn sublevel_chains(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    copies: usize,
    height: i128,
) -> Result<OrientedChains> {
    if copies == 0 {
        return Err(Error::plain("plumbing join requires at least one copy"));
    }
    let (complex, reflection) = involution::cubical_sublevel(model, plumbing, k, height)?;
    orient_sublevel(model, complex, reflection, copies)
}

pub(super) fn orient_sublevel(
    model: &mut Model,
    complex: CubicalComplex,
    reflection: Vec<usize>,
    copies: usize,
) -> Result<OrientedChains> {
    let degrees = complex.cells.iter().map(Cube::degree).collect();
    let ordinary = EquivariantChains {
        degrees,
        boundary: complex.boundary,
        reflection,
    };
    let boundary = cubical_boundary(model, &complex.cells, &ordinary.boundary)?;
    drop(complex.cells);
    let factor = Factor { ordinary, boundary };
    let chains = if factor.ordinary.degrees.is_empty() || copies == 1 {
        let EquivariantChains {
            degrees,
            reflection,
            ..
        } = factor.ordinary;
        let reflection = reflection
            .into_iter()
            .zip(degrees.iter().copied().map(parity_sign))
            .collect();
        OrientedChains {
            degrees,
            boundary: factor.boundary,
            reflection,
        }
    } else {
        factor.join(model, copies)?
    };
    chains.verify(model)?;
    Ok(chains)
}

fn cubical_boundary(
    model: &mut Model,
    cubes: &[Cube],
    unsigned: &[Vec<usize>],
) -> Result<Vec<Vec<(usize, i8)>>> {
    let entries: usize = unsigned.iter().map(Vec::len).sum();
    check_storage(6 * cubes.len() + 2 * entries)?;
    cubes
        .iter()
        .zip(unsigned)
        .map(|(cube, boundary)| {
            model.spend(1 + boundary.len())?;
            boundary
                .iter()
                .map(|&index| {
                    let face = &cubes[index];
                    let removed = cube.mask ^ face.mask;
                    if !removed.is_power_of_two() || cube.mask & removed == 0 {
                        return Err(invalid_chains("invalid oriented cubical face mask"));
                    }
                    let axis = removed.trailing_zeros() as usize;
                    let position = (cube.mask & (removed - 1)).count_ones() as usize;
                    let anchor = cube.anchor[axis];
                    let side = if face.anchor[axis] == anchor {
                        -1
                    } else if anchor.checked_add(1) == Some(face.anchor[axis]) {
                        1
                    } else {
                        return Err(invalid_chains("invalid oriented cubical face anchor"));
                    };
                    Ok((index, side * parity_sign(position)))
                })
                .collect()
        })
        .collect()
}

struct Factor {
    ordinary: EquivariantChains,
    boundary: Vec<Vec<(usize, i8)>>,
}

impl Factor {
    fn join(self, model: &mut Model, copies: usize) -> Result<OrientedChains> {
        let EquivariantChains {
            degrees,
            boundary,
            reflection,
        } = join::repeat(model, &self.ordinary, copies)?;
        let entries: usize = boundary.iter().map(Vec::len).sum();
        let factor_entries: usize = self.boundary.iter().map(Vec::len).sum();
        check_storage(
            10 * degrees.len() + 3 * entries + 8 * self.boundary.len() + 3 * factor_entries,
        )?;
        let mut oriented_boundary = Vec::with_capacity(degrees.len());
        let mut oriented_action = Vec::with_capacity(degrees.len());
        let radix = self.boundary.len() + 1;
        for (id, (faces, image)) in boundary.into_iter().zip(reflection).enumerate() {
            let code = id + 1;
            model.spend(copies * (1 + faces.len()))?;
            let mut sign = 1;
            let mut digits = code;
            while digits != 0 {
                let digit = digits % radix;
                if digit != 0 {
                    sign *= parity_sign(self.ordinary.degrees[digit - 1]);
                }
                digits /= radix;
            }
            oriented_action.push((image, sign));
            let column = faces
                .into_iter()
                .map(|face| self.face_sign(code, face + 1).map(|sign| (face, sign)))
                .collect::<Result<_>>()?;
            oriented_boundary.push(column);
        }
        Ok(OrientedChains {
            degrees,
            boundary: oriented_boundary,
            reflection: oriented_action,
        })
    }

    fn face_sign(&self, mut source: usize, mut target: usize) -> Result<i8> {
        let radix = self.boundary.len() + 1;
        let mut prefix = 0;
        while source != 0 {
            let (cell, face) = (source % radix, target % radix);
            source /= radix;
            target /= radix;
            if cell != face {
                if cell == 0 || source != target {
                    return Err(invalid_chains("invalid oriented join face code"));
                }
                if face == 0 && self.ordinary.degrees[cell - 1] == 0 {
                    return Ok(parity_sign(prefix));
                }
                if face > 0 {
                    let faces = &self.boundary[cell - 1];
                    if let Ok(i) = faces.binary_search_by_key(&(face - 1), |&(index, _)| index) {
                        return Ok(faces[i].1 * parity_sign(prefix));
                    }
                }
                return Err(invalid_chains("invalid oriented join factor incidence"));
            }
            if cell != 0 {
                prefix += self.ordinary.degrees[cell - 1] + 1;
            }
        }
        Err(invalid_chains("unchanged oriented join face code"))
    }
}

impl OrientedChains {
    pub(crate) fn storage(&self) -> usize {
        6 * self.degrees.len() + 2 * self.boundary.iter().map(Vec::len).sum::<usize>()
    }

    fn verify(&self, model: &mut Model) -> Result<()> {
        check_storage(self.storage())?;
        let size = self.degrees.len();
        if self.boundary.len() != size || self.reflection.len() != size {
            return Err(invalid_chains("incompatible oriented chain basis sizes"));
        }
        // Check all indices and signs before using them to compose maps.
        for (index, (&degree, faces)) in self.degrees.iter().zip(&self.boundary).enumerate() {
            model.spend(1 + faces.len())?;
            let (image, sign) = self.reflection[index];
            if self.degrees.get(image) != Some(&degree)
                || !matches!(sign, -1 | 1)
                || !faces.windows(2).all(|pair| pair[0].0 < pair[1].0)
                || faces.iter().any(|&(face, coefficient)| {
                    self.degrees.get(face).and_then(|q| q.checked_add(1)) != Some(degree)
                        || !matches!(coefficient, -1 | 1)
                })
            {
                return Err(invalid_chains("invalid signed face or action"));
            }
        }
        let mut image_faces = Vec::new();
        for (index, &(image, sign)) in self.reflection.iter().enumerate() {
            if self.reflection[image] != (index, sign) {
                return Err(invalid_chains("signed reflection does not square to one"));
            }
            let faces = &self.boundary[index];
            model.spend(1 + sort_work(faces.len()))?;
            image_faces.clear();
            image_faces.extend(faces.iter().map(|&(face, coefficient)| {
                let (row, face_sign) = self.reflection[face];
                (row, coefficient * face_sign)
            }));
            image_faces.sort_unstable();
            if !image_faces.iter().copied().eq(self.boundary[image]
                .iter()
                .map(|&(face, coefficient)| (face, sign * coefficient)))
            {
                return Err(invalid_chains(
                    "signed reflection does not commute with the boundary",
                ));
            }
            let mut square = Vector::new();
            for &(face, coefficient) in faces {
                for &(row, entry) in &self.boundary[face] {
                    accumulate(model, &mut square, row, i128::from(coefficient * entry))?;
                }
            }
            if !square.is_empty() {
                return Err(invalid_chains("oriented boundary does not square to zero"));
            }
        }
        Ok(())
    }

    pub(crate) fn group(&self, model: &mut Model, total: usize) -> Result<TotalGroup> {
        TotalGroup::build(model, &self.degrees, Some(total), |_| true)
    }

    pub(super) fn lower_group(&self, model: &mut Model, total: usize) -> Result<TotalGroup> {
        TotalGroup::build(model, &self.degrees, total.checked_sub(1), |_| true)
    }

    pub(crate) fn column(
        &self,
        model: &mut Model,
        source: &TotalGroup,
        target: &TotalGroup,
        twist: Twist,
        index: usize,
    ) -> Result<Vector> {
        if target.degree != source.degree.and_then(|d| d.checked_sub(1)) {
            return Err(invalid_chains(
                "Borel boundary requires consecutive total degrees",
            ));
        }
        let &(p, cell) = source.cells.get(index).ok_or_else(invalid_coordinate)?;
        let mut boundary = Vector::new();
        let sign = i128::from(parity_sign(p));
        for &(face, coefficient) in self.boundary.get(cell).ok_or_else(invalid_coordinate)? {
            let row = target.coordinate(p, face).ok_or_else(invalid_coordinate)?;
            accumulate(model, &mut boundary, row, sign * i128::from(coefficient))?;
        }
        if p != 0 {
            let (image, reflected_sign) = self.reflection[cell];
            let row = target
                .coordinate(p - 1, cell)
                .ok_or_else(invalid_coordinate)?;
            let image_row = target
                .coordinate(p - 1, image)
                .ok_or_else(invalid_coordinate)?;
            accumulate(model, &mut boundary, row, 1)?;
            accumulate(
                model,
                &mut boundary,
                image_row,
                sign * twist.sign() * i128::from(reflected_sign),
            )?;
        }
        Ok(boundary)
    }

    pub(crate) fn differential(
        &self,
        model: &mut Model,
        source: &TotalGroup,
        target: &TotalGroup,
        twist: Twist,
        chain: &Vector,
    ) -> Result<Vector> {
        let mut boundary = Vector::new();
        for (&index, &coefficient) in chain {
            let column = self.column(model, source, target, twist, index)?;
            integer_smith::add_scaled(model, &mut boundary, &column, coefficient)?;
        }
        Ok(boundary)
    }
}

pub(crate) struct TotalGroup {
    degree: Option<usize>,
    cells: Vec<(usize, usize)>,
    indices: Vec<usize>,
}

impl TotalGroup {
    pub(super) fn build(
        model: &mut Model,
        degrees: &[usize],
        degree: Option<usize>,
        include_resolution_degree: impl Fn(usize) -> bool,
    ) -> Result<Self> {
        model.spend(degrees.len())?;
        let Some(total) = degree else {
            return Ok(Self {
                degree,
                cells: Vec::new(),
                indices: Vec::new(),
            });
        };
        check_storage(4 * degrees.len())?;
        let mut cells: Vec<_> = degrees
            .iter()
            .enumerate()
            .filter_map(|(cell, &q)| {
                total
                    .checked_sub(q)
                    .filter(|&p| include_resolution_degree(p))
                    .map(|p| (p, cell))
            })
            .collect();
        model.spend(sort_work(cells.len()))?;
        cells.sort_unstable();
        let mut indices = vec![usize::MAX; degrees.len()];
        for (index, &(_, cell)) in cells.iter().enumerate() {
            indices[cell] = index;
        }
        Ok(Self {
            degree,
            cells,
            indices,
        })
    }

    pub(crate) fn cells(&self) -> &[(usize, usize)] {
        &self.cells
    }

    pub(crate) fn coordinate(&self, p: usize, cell: usize) -> Option<usize> {
        let index = *self.indices.get(cell)?;
        (self.cells.get(index) == Some(&(p, cell))).then_some(index)
    }

    pub(super) fn storage(&self) -> usize {
        2 * self.cells.len() + self.indices.len()
    }
}

fn accumulate(model: &mut Model, target: &mut Vector, cell: usize, value: i128) -> Result<()> {
    model.spend(1 + (target.len() + 1).ilog2() as usize)?;
    let sum = target
        .get(&cell)
        .copied()
        .unwrap_or(0)
        .checked_add(value)
        .ok_or_else(integer_smith::arithmetic)?;
    if sum == 0 {
        target.remove(&cell);
    } else {
        check_storage(6 * (target.len() + 1))?;
        target.insert(cell, sum);
    }
    Ok(())
}

fn parity_sign(degree: usize) -> i8 {
    if degree % 2 == 0 {
        1
    } else {
        -1
    }
}

fn sort_work(size: usize) -> usize {
    size * (1 + size.max(1).ilog2() as usize)
}

pub(super) fn check_storage(words: usize) -> Result<()> {
    if words > MAX_PIVOT_CELLS {
        return Err(Error::plain(
            "plumbing integral Borel chains exceed the workspace storage limit",
        ));
    }
    Ok(())
}

fn invalid_coordinate() -> Error {
    invalid_chains("invalid total Borel chain coordinate")
}

fn invalid_chains(message: &str) -> Error {
    Error::plain(format!("plumbing integral Borel chains: {message}"))
}
