//! Essential integral classes fixed by the stabilizer of their coefficient character.

use super::cohomology::{class_cells, Class, Group};
use super::essential::{self, Essential};
use super::maps;
use super::pullback::Map;
use super::{cells, check_storage, mod_two, Grade};
use crate::error::{Error, Result};
use crate::linear::{self, Basis};
use crate::model::Model;
use crate::rv_poly::{self, Monomial};

pub(crate) struct Parabolic {
    essential_dimension: usize,
    map_count: usize,
    constraint_rank: usize,
    fixed: Vec<Vec<usize>>,
}

impl Parabolic {
    pub(crate) fn build(model: &mut Model, grade: &Grade) -> Result<Self> {
        let maps = stabilizer(model, grade)?;
        let essential = Essential::build(model, grade)?;
        let essential_basis = essential.basis();
        let dimension = essential_basis.len();
        let mut space = Self {
            essential_dimension: dimension,
            map_count: maps.len(),
            constraint_rank: 0,
            fixed: Vec::new(),
        };
        if dimension == 0 {
            return Ok(space);
        }

        let group = Group::build(model, grade)?;
        let basis_cells = essential_basis
            .iter()
            .map(|support| 3 + support.len())
            .sum::<usize>();
        let action_cells = group.storage() + maps.len() * (3 + grade.width());
        let retained = action_cells + basis_cells;
        check_storage(retained)?;
        let mut coordinates = Basis::default();
        for (index, support) in essential_basis.iter().enumerate() {
            let hold = retained + coordinates.cells();
            check_storage(hold + 1 + support.len())?;
            let dependence = coordinates.insert_traced(
                model,
                support.clone(),
                vec![index],
                |_, image, witness| check_storage(hold + 1 + image.len() + witness.len()),
            )?;
            if dependence.is_some() {
                return Err(inconsistent());
            }
            check_storage(retained + coordinates.cells())?;
        }
        let retained = retained + coordinates.cells();

        let mut constraints = Basis::default();
        let mut fixed_cells = 0;
        for (index, support) in essential_basis.iter().enumerate() {
            let hold = retained + fixed_cells + constraints.cells();
            check_storage(hold + 6 * support.len())?;
            model.spend(1 + support.len())?;
            let representative = group.representative(model, &class_from_support(support))?;
            check_storage(hold + cells(&representative))?;
            let mut column = Vec::new();
            for (g, map) in maps.iter().enumerate() {
                let live = hold + cells(&representative) + column.len();
                let pulled = pull(model, grade, &representative, map, &group, live)?;
                check_storage(live + support.len() + 2 * pulled.len())?;
                let difference = linear::xor(model, support, &pulled)?;
                let (remainder, image) =
                    coordinates.reduce_with_witness(model, difference, Vec::new())?;
                if !remainder.is_empty() {
                    return Err(Error::plain(
                        "elementary abelian stabilizer failed to preserve the essential subspace",
                    ));
                }
                check_storage(live + pulled.len() + image.len())?;
                // Each map contributes its own block of essential coordinates.
                column.extend(image.into_iter().map(|row| g * dimension + row));
            }
            drop(representative);
            let dependence =
                constraints.insert_traced(model, column, vec![index], |_, image, witness| {
                    check_storage(hold + image.len() + witness.len())
                })?;
            if let Some(kernel) = dependence {
                let mut ambient = Vec::new();
                for &row in &kernel {
                    let basis = &essential_basis[row];
                    check_storage(hold + kernel.len() + 2 * (ambient.len() + basis.len()))?;
                    ambient = linear::xor(model, &ambient, basis)?;
                }
                fixed_cells += 3 + ambient.len();
                check_storage(retained + constraints.cells() + fixed_cells)?;
                space.fixed.push(ambient);
            }
        }
        space.constraint_rank = constraints.rank();
        drop(constraints);
        drop(coordinates);
        drop(essential);
        if space.fixed.len() + space.constraint_rank != dimension {
            return Err(inconsistent());
        }
        let retained = action_cells + fixed_cells;
        for support in &space.fixed {
            verify_fixed(model, grade, &maps, &group, support, retained)?;
        }
        Ok(space)
    }

    pub(crate) fn dimension(&self) -> usize {
        self.fixed.len()
    }

    pub(crate) fn generator(&self, model: &mut Model, index: usize) -> Result<Class> {
        let support = self.fixed.get(index).ok_or_else(|| {
            Error::plain(format!(
                "elementary abelian parabolic generator {index} is outside 0..{}",
                self.dimension()
            ))
        })?;
        check_storage(6 * support.len())?;
        model.spend(1 + support.len())?;
        Ok(class_from_support(support))
    }

    pub(crate) fn report(&self) -> String {
        format!(
            "essential dimension {}, stabilizer generators {}, constraint rank {}, fixed dimension {}",
            self.essential_dimension, self.map_count, self.constraint_rank, self.dimension()
        )
    }
}

fn verify_fixed(
    model: &mut Model,
    grade: &Grade,
    maps: &[Map],
    group: &Group,
    support: &[usize],
    retained: usize,
) -> Result<()> {
    check_storage(retained + 1 + 6 * support.len())?;
    model.spend(1 + support.len())?;
    let class = class_from_support(support);
    let representative = group.representative(model, &class)?;
    drop(class);
    let retained = retained + cells(&representative);
    let reduction = mod_two(model, &representative)?;
    check_storage(retained + rv_poly::cells(&reduction))?;
    let quotient = essential::quotient_from_reduction(model, grade, &reduction)?;
    let retained = retained + rv_poly::cells(&reduction) + rv_poly::cells(&quotient);
    check_storage(retained)?;
    let degree = essential::quotient_degree(grade)?;
    for map in maps {
        if pull(model, grade, &representative, map, group, retained)? != support {
            return Err(inconsistent());
        }
        let image = map.polynomial(model, &quotient, degree)?;
        check_storage(retained + rv_poly::cells(&image))?;
        if !rv_poly::compare(model, &image, &quotient)?.is_eq() {
            return Err(Error::plain(
                "parabolic fixed Smith class has a noninvariant Dickson quotient",
            ));
        }
    }
    Ok(())
}

pub(crate) enum Witness {
    Fixed { hyperplanes: usize, maps: usize },
    Nonessential(essential::Witness),
    Moved { rows: Vec<usize>, coordinate: usize },
}

impl Witness {
    pub(crate) fn is_fixed(&self) -> bool {
        matches!(self, Self::Fixed { .. })
    }

    pub(crate) fn report(&self) -> String {
        match self {
            Self::Fixed { hyperplanes, maps } => format!(
                "all {hyperplanes} hyperplane restrictions and {maps} stabilizer generator differences are zero"
            ),
            Self::Nonessential(detector) => format!("detected by {}", detector.report()),
            Self::Moved { rows, coordinate } => format!(
                "moving stabilizer matrix rows {rows:?}, Smith coordinate {coordinate} = 1 in pullback(x) - x"
            ),
        }
    }
}

pub(crate) fn witness(model: &mut Model, grade: &Grade, class: &Class) -> Result<Witness> {
    let hyperplanes = essential::hyperplane_count(grade)?;
    let group = Group::build(model, grade)?;
    let representative = group.representative(model, class)?;
    let detector = essential::detect(model, grade, &representative, hyperplanes)?;
    if !detector.is_essential() {
        return Ok(Witness::Nonessential(detector));
    }
    let maps = stabilizer(model, grade)?;
    let hold = group.storage() + cells(&representative) + maps.len() * (3 + grade.width());
    check_storage(hold + class.torsion.len())?;
    model.spend(class.torsion.len())?;
    let support: Vec<_> = class.torsion.keys().copied().collect();
    for map in &maps {
        let image = pull(
            model,
            grade,
            &representative,
            map,
            &group,
            hold + support.len(),
        )?;
        let difference = linear::xor(model, &support, &image)?;
        if let Some(&coordinate) = difference.first() {
            return Ok(Witness::Moved {
                rows: map.rows().to_vec(),
                coordinate,
            });
        }
    }
    Ok(Witness::Fixed {
        hyperplanes,
        maps: maps.len(),
    })
}

fn pull(
    model: &mut Model,
    grade: &Grade,
    representative: &[(Monomial, i128)],
    map: &Map,
    group: &Group,
    retained: usize,
) -> Result<Vec<usize>> {
    let pulled = map.cochain(model, grade, representative)?;
    check_storage(retained + cells(&pulled))?;
    let class = group.project(model, &pulled)?;
    drop(pulled);
    check_storage(retained + class_cells(&class) + class.torsion.len())?;
    model.spend(1 + class.torsion.len())?;
    if !class.free.is_empty()
        || class
            .torsion
            .iter()
            .any(|(&i, &value)| i >= group.torsion().len() || value != 1)
    {
        return Err(inconsistent());
    }
    Ok(class.torsion.into_keys().collect())
}

fn class_from_support(support: &[usize]) -> Class {
    Class {
        free: Default::default(),
        torsion: support.iter().map(|&i| (i, 1)).collect(),
    }
}

fn stabilizer(model: &mut Model, grade: &Grade) -> Result<Vec<Map>> {
    // The rank bound for the full hyperplane calculation also makes
    // the packed binary matrix operations here safe.
    essential::hyperplane_count(grade)?;
    let width = grade.width();
    let (stabilizing, standard) = maps::identity(model, grade.indices.clone(), grade.twist)?;
    let offset = usize::from(grade.twist != 0);
    let lower_width = width - offset;
    let mut candidates = Vec::new();
    for row in offset..width - 1 {
        let mut permutation = standard.to_vec();
        permutation.swap(row, row + 1);
        candidates.push(permutation);
    }
    // Permutations conjugate this transvection to every elementary
    // transvection in the lower block, or in all of GL for twist zero.
    if lower_width >= 2 {
        let mut transvection = standard.to_vec();
        transvection[offset] ^= standard[offset + 1];
        candidates.push(transvection);
    }
    if offset == 1 {
        for row in 1..width {
            let mut shear = standard.to_vec();
            shear[row] ^= 1;
            candidates.push(shear);
        }
        // In this basis e_0 C = chi. The stabilizer of e_0 consists
        // of [1 0; v A], generated by the lower GL and these shears.
        let pivot = grade.twist.trailing_zeros() as usize;
        let mut change = vec![grade.twist];
        change.extend(
            standard
                .iter()
                .enumerate()
                .filter_map(|(i, &row)| (i != pivot).then_some(row)),
        );
        let indices = grade.indices.clone();
        let frame = maps::Grade::new(indices.clone(), indices.clone(), grade.twist, 1)?;
        let reverse_frame = frame.inverse()?;
        let standard_stabilizer = maps::Grade::new(indices.clone(), indices, 1, 1)?;
        let inverse = maps::inverse(model, &frame, &change)?;
        for rows in &mut candidates {
            let transformed =
                maps::compose(model, (&frame, &change), (&standard_stabilizer, rows))?;
            *rows =
                maps::compose(model, (&frame, &transformed), (&reverse_frame, &inverse))?.to_vec();
        }
    }

    candidates
        .into_iter()
        .map(|rows| {
            maps::inverse(model, &stabilizing, &rows)?;
            let map = stabilizing.pullback(model, &rows)?;
            if map.grade(grade)? != *grade {
                return Err(inconsistent());
            }
            Ok(map)
        })
        .collect()
}

fn inconsistent() -> Error {
    Error::plain("elementary abelian parabolic Smith calculation failed verification")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::{BTreeSet, VecDeque};

    fn success<T>(value: Result<T>) -> T {
        value.unwrap_or_else(|error| panic!("{error}"))
    }

    fn grade(width: usize, degree: usize, twist: usize) -> Grade {
        success(Grade::new((0..width).collect(), degree, twist))
    }

    #[test]
    fn packed_generators_give_the_entire_stabilizer_in_small_ranks() {
        let mut model = Model::new();
        for width in 1..=3 {
            let order = (0..width)
                .map(|i| (1 << width) - (1 << i))
                .product::<usize>();
            for twist in 0..(1 << width) {
                let grade = grade(width, 1, twist);
                let maps = success(stabilizer(&mut model, &grade));
                let identity: Vec<_> = (0..width).map(|axis| 1 << axis).collect();
                let mut known = BTreeSet::from([identity.clone()]);
                let mut queue = VecDeque::from([identity]);
                while let Some(rows) = queue.pop_front() {
                    for g in &maps {
                        let next: Vec<_> = rows
                            .iter()
                            .map(|&row| {
                                g.rows()
                                    .iter()
                                    .enumerate()
                                    .filter(|(i, _)| row & (1 << i) != 0)
                                    .fold(0, |value, (_, &next)| value ^ next)
                            })
                            .collect();
                        if known.insert(next.clone()) {
                            queue.push_back(next);
                        }
                    }
                }
                let expected = if twist == 0 {
                    order
                } else {
                    order / ((1 << width) - 1)
                };
                assert_eq!(known.len(), expected);
                for rows in known {
                    // Check the character on the whole group, independent
                    // of the matrix change of basis used to generate it.
                    let mut outputs = BTreeSet::new();
                    for input in 0..(1 << width) {
                        let output = rows.iter().enumerate().fold(0, |v, (i, row)| {
                            v | (((row & input).count_ones() as usize & 1) << i)
                        });
                        assert_eq!(((output ^ input) & twist).count_ones() & 1, 0);
                        outputs.insert(output);
                    }
                    assert_eq!(outputs.len(), 1 << width);
                }
            }
        }
    }

    #[test]
    fn integral_results_match_independent_exhaustive_substitution() {
        let mut model = Model::new();
        for (width, degree, twist, expected) in [
            (1, 2, 0, (1, 1)),
            (1, 3, 1, (1, 1)),
            (2, 5, 0, (2, 0)),
            (2, 7, 0, (3, 1)),
            (2, 6, 1, (2, 1)),
            (2, 6, 3, (2, 1)),
            (3, 7, 0, (1, 1)),
            (3, 9, 0, (3, 0)),
            (3, 10, 5, (4, 1)),
            (3, 11, 0, (7, 1)),
            (3, 12, 1, (9, 2)),
        ] {
            model.reset_work();
            let grade = grade(width, degree, twist);
            let space = success(Parabolic::build(&mut model, &grade));
            assert_eq!((space.essential_dimension, space.fixed.len()), expected);
            for index in 0..space.fixed.len() {
                model.reset_work();
                let class = success(space.generator(&mut model, index));
                assert!(success(witness(&mut model, &grade, &class)).is_fixed());
            }
        }
    }

    #[test]
    fn both_negative_witnesses_use_actual_integral_classes() {
        let mut model = Model::new();
        let nonessential = grade(2, 2, 0);
        let group = success(Group::build(&mut model, &nonessential));
        let class = success(group.generator(0));
        let negative = success(witness(&mut model, &nonessential, &class));
        let Witness::Nonessential(essential::Witness::Detected {
            rows,
            target,
            coordinate,
            ..
        }) = negative
        else {
            panic!("expected detecting hyperplane")
        };
        let map = success(Map::new(target.indices.clone(), nonessential.width(), rows));
        let restricted = success(map.class(&mut model, &nonessential, &class));
        assert_eq!(restricted.torsion.get(&coordinate), Some(&1));

        let moved = grade(2, 5, 0);
        let essential = success(Essential::build(&mut model, &moved));
        let class = success(essential.generator(&mut model, 0));
        let Witness::Moved { rows, coordinate } = success(witness(&mut model, &moved, &class))
        else {
            panic!("expected a moving automorphism")
        };
        let map = success(Map::new(moved.indices.clone(), moved.width(), rows));
        assert_eq!(success(map.grade(&moved)), moved);
        let image = success(map.class(&mut model, &moved, &class));
        assert_eq!(
            success(super::super::cohomology::add(&mut model, &class, &image))
                .torsion
                .get(&coordinate),
            Some(&1)
        );
    }
}
