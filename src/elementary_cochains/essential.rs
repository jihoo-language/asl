//! Essential cohomology from restrictions to every index-two subgroup.

use super::cohomology::{class_cells, Class, Group};
use super::pullback::Map;
use super::{basis, cells, check_mask, check_storage, degree_error, mod_two, Grade, Support};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::linear::Basis;
use crate::model::Model;
use crate::rv_poly::{self, steenrod_action, Polynomial};

// The number of actual maps doubles with each additional factor.
const MAX_HYPERPLANE_RANK: u32 = 12;
const MAX_HYPERPLANES: usize = (1 << MAX_HYPERPLANE_RANK) - 1;

pub(crate) fn hyperplane_count(grade: &Grade) -> Result<usize> {
    let width = grade.width();
    if width == 0 || grade.degree == 0 {
        return Err(Error::plain(
            "essential elementary abelian cohomology requires positive rank and degree",
        ));
    }
    check_mask(width, grade.twist)?;
    let count = 1usize.checked_shl(width as u32).map(|order| order - 1);
    count.filter(|&count| count <= MAX_HYPERPLANES).ok_or_else(|| {
        Error::plain(format!(
            "essential elementary abelian cohomology is limited to {MAX_HYPERPLANES} hyperplanes. Use rank at most {MAX_HYPERPLANE_RANK}"
        ))
    })
}

fn spend_hyperplanes(model: &mut Model, grade: &Grade, count: usize) -> Result<()> {
    // Reserve the work to visit every form and parameterize its inclusion.
    model.spend(count * (1 + 2 * grade.width()))
}

fn hyperplane(grade: &Grade, character: usize) -> Result<Map> {
    let pivot = character.trailing_zeros() as usize;
    let mut free_labels = Vec::with_capacity(grade.width() - 1);
    let mut rows = vec![0; grade.width()];
    let mut pivot_row = 0;
    for (axis, &label) in grade.indices.iter().enumerate() {
        if axis == pivot {
            continue;
        }
        let coordinate = 1 << free_labels.len();
        free_labels.push(label);
        rows[axis] = coordinate;
        if character & (1 << axis) != 0 {
            pivot_row |= coordinate;
        }
    }
    rows[pivot] = pivot_row;
    Map::new(free_labels.into(), grade.width(), rows)
}

fn dimension(group: &Group) -> Result<usize> {
    if group.free_rank() != 0 || group.torsion().iter().any(|&order| order != 2) {
        return Err(Error::plain(
            "essential elementary abelian cohomology requires order-two Smith coordinates",
        ));
    }
    Ok(group.torsion().len())
}

fn restrict(
    model: &mut Model,
    grade: &Grade,
    representative: &Support,
    map: &Map,
    target: &Group,
    target_dimension: usize,
    retained: usize,
) -> Result<Class> {
    // This is the pullback of the actual Smith representative in the
    // tensor resolution. The target group is reused for each matrix column.
    let pulled = map.cochain(model, grade, representative)?;
    check_storage(retained + cells(&pulled))?;
    let image = target.project(model, &pulled)?;
    check_storage(retained + cells(&pulled) + class_cells(&image))?;
    model.spend(1 + image.torsion.len())?;
    if !image.free.is_empty()
        || image
            .torsion
            .iter()
            .any(|(&row, &coefficient)| row >= target_dimension || coefficient != 1)
    {
        return Err(Error::plain(
            "elementary abelian restriction has invalid Smith coordinates",
        ));
    }
    Ok(image)
}

pub(crate) struct Essential {
    ambient: usize,
    hyperplanes: usize,
    restriction_rank: usize,
    generators: Vec<Vec<usize>>,
}

impl Essential {
    pub(crate) fn build(model: &mut Model, grade: &Grade) -> Result<Self> {
        let hyperplanes = hyperplane_count(grade)?;
        spend_hyperplanes(model, grade, hyperplanes)?;
        let source = Group::build(model, grade)?;
        let ambient = dimension(&source)?;
        let mut retained = 4 * ambient;
        check_storage(retained)?;
        let mut representatives = Vec::with_capacity(ambient);
        for index in 0..ambient {
            let representative = source.representative(model, &source.generator(index)?)?;
            retained += cells(&representative);
            check_storage(retained)?;
            representatives.push(representative);
        }
        drop(source);

        let mut columns = vec![Vec::new(); ambient];
        let mut column_cells = 3 * ambient;
        let mut offset = 0usize;
        let mut omega = 0;
        for character in 1..=hyperplanes {
            omega ^= character;
            let map = hyperplane(grade, character)?;
            let target = Group::build(model, &map.grade(grade)?)?;
            let target_dimension = dimension(&target)?;
            let next_offset = offset.checked_add(target_dimension).ok_or_else(|| {
                Error::plain("elementary abelian essential restriction row count is out of range")
            })?;
            for (representative, column) in representatives.iter().zip(&mut columns) {
                let image = restrict(
                    model,
                    grade,
                    representative,
                    &map,
                    &target,
                    target_dimension,
                    retained,
                )?;
                retained += image.torsion.len();
                column_cells += image.torsion.len();
                check_storage(retained)?;
                column.extend(image.torsion.keys().map(|&index| offset + index));
            }
            offset = next_offset;
        }
        drop(representatives);

        let mut restrictions = Basis::default();
        let mut generators = Vec::new();
        let mut generator_cells = 0;
        for (index, column) in columns.into_iter().enumerate() {
            column_cells -= column.len();
            if let Some(kernel) = restrictions.insert_with_witness(model, column, vec![index])? {
                generator_cells += 3 + kernel.len();
                check_storage(column_cells + restrictions.cells() + generator_cells)?;
                generators.push(kernel);
            }
            check_storage(column_cells + restrictions.cells() + generator_cells)?;
        }
        let restriction_rank = restrictions.rank();
        drop(restrictions);
        let ordinary_dimension = closed_dimension(model, grade.width(), grade.degree, grade.twist)?;
        let dickson_dimension = match grade.degree.checked_sub(hyperplanes) {
            Some(degree) => closed_dimension(model, grade.width(), degree, grade.twist ^ omega)?,
            None => 0,
        };
        if ordinary_dimension != ambient || dickson_dimension != generators.len() {
            return Err(Error::plain(format!(
                "essential restrictions disagree with the twisted Sq1 comparison (ambient {ambient} vs {ordinary_dimension}, essential {} vs {dickson_dimension})",
                generators.len()
            )));
        }
        Ok(Self {
            ambient,
            hyperplanes,
            restriction_rank,
            generators,
        })
    }

    pub(crate) fn report(&self) -> String {
        format!(
            "ambient dimension {}, hyperplanes {}, restriction rank {}, essential dimension {}",
            self.ambient,
            self.hyperplanes,
            self.restriction_rank,
            self.basis().len()
        )
    }

    pub(crate) fn basis(&self) -> &[Vec<usize>] {
        &self.generators
    }

    pub(crate) fn generator(&self, model: &mut Model, index: usize) -> Result<Class> {
        let support = self.generators.get(index).ok_or_else(|| {
            Error::plain(format!(
                "essential elementary abelian generator {index} is outside 0..{}",
                self.generators.len()
            ))
        })?;
        model.spend(support.len())?;
        Ok(Class {
            free: Default::default(),
            torsion: support.iter().map(|&index| (index, 1)).collect(),
        })
    }
}

pub(crate) enum Witness {
    Essential {
        hyperplanes: usize,
    },
    Detected {
        character: usize,
        rows: Vec<usize>,
        target: Grade,
        coordinate: usize,
    },
}

impl Witness {
    pub(crate) fn is_essential(&self) -> bool {
        matches!(self, Self::Essential { .. })
    }

    pub(crate) fn report(&self) -> String {
        match self {
            Self::Essential { hyperplanes } => format!("all {hyperplanes} hyperplane restrictions are zero"),
            Self::Detected { character, rows, target, coordinate } => format!(
                "hyperplane character {character}, rows {rows:?}, target EAbH({:?}, {}, {}), Smith coordinate {coordinate} = 1",
                target.indices, target.degree, target.twist
            ),
        }
    }
}

pub(crate) fn witness(model: &mut Model, grade: &Grade, class: &Class) -> Result<Witness> {
    let count = hyperplane_count(grade)?;
    let representative = Group::build(model, grade)?.representative(model, class)?;
    detect(model, grade, &representative, count)
}

pub(super) fn detect(
    model: &mut Model,
    grade: &Grade,
    representative: &Support,
    count: usize,
) -> Result<Witness> {
    spend_hyperplanes(model, grade, count)?;
    for character in 1..=count {
        let map = hyperplane(grade, character)?;
        let target = map.grade(grade)?;
        let group = Group::build(model, &target)?;
        let image = restrict(
            model,
            grade,
            representative,
            &map,
            &group,
            dimension(&group)?,
            cells(representative),
        )?;
        if let Some((&coordinate, _)) = image.torsion.first_key_value() {
            return Ok(Witness::Detected {
                character,
                rows: map.rows().to_vec(),
                target,
                coordinate,
            });
        }
    }
    Ok(Witness::Essential { hyperplanes: count })
}

pub(crate) fn quotient_degree(grade: &Grade) -> Result<usize> {
    let dickson_degree = hyperplane_count(grade)?;
    grade.degree.checked_sub(dickson_degree).ok_or_else(|| {
        Error::plain(format!(
            "eabDicksonQuotient requires degree at least {dickson_degree}"
        ))
    })
}

pub(crate) fn dickson_quotient(
    model: &mut Model,
    grade: &Grade,
    class: &Class,
) -> Result<Polynomial> {
    let degree = quotient_degree(grade)?;
    let count = grade.degree - degree;
    let representative = Group::build(model, grade)?.representative(model, class)?;
    let inspection = detect(model, grade, &representative, count)?;
    if !inspection.is_essential() {
        return Err(Error::plain(format!(
            "eabDicksonQuotient requires an essential class. {}",
            inspection.report()
        )));
    }
    let reduction = mod_two(model, &representative)?;
    drop(representative);
    quotient_from_reduction(model, grade, &reduction)
}

pub(super) fn quotient_from_reduction(
    model: &mut Model,
    grade: &Grade,
    reduction: &Polynomial,
) -> Result<Polynomial> {
    let count = grade.degree - quotient_degree(grade)?;
    let width = grade.width();
    let mut dickson = rv_poly::monomial(vec![0; width]);
    let mut omega = 0;
    for character in 1..=count {
        omega ^= character;
        let factor = line(width, character);
        check_storage(
            rv_poly::cells(reduction) + rv_poly::cells(&dickson) + rv_poly::cells(&factor),
        )?;
        dickson = rv_poly::multiply(model, &dickson, &factor)?;
    }
    if dickson.is_empty() || !twisted_square(model, width, omega, &dickson)?.is_empty() {
        return Err(Error::plain(
            "Dickson polynomial failed the Sq1 character identity",
        ));
    }
    let quotient = rv_poly::exact_divide(model, reduction, &dickson)?;
    check_storage(
        rv_poly::cells(reduction) + rv_poly::cells(&dickson) + rv_poly::cells(&quotient),
    )?;
    if rv_poly::multiply(model, &dickson, &quotient)? != *reduction
        || !twisted_square(model, width, grade.twist ^ omega, &quotient)?.is_empty()
    {
        return Err(Error::plain(
            "elementary abelian Dickson quotient failed verification",
        ));
    }
    Ok(quotient)
}

fn line(width: usize, character: usize) -> Polynomial {
    (0..width)
        .rev()
        .filter(|&axis| character & (1 << axis) != 0)
        .map(|axis| {
            let mut powers = vec![0; width];
            powers[axis] = 1;
            powers.into()
        })
        .collect()
}

fn twisted_square(
    model: &mut Model,
    width: usize,
    twist: usize,
    polynomial: &Polynomial,
) -> Result<Polynomial> {
    let square = steenrod_action::square(model, polynomial, 1)?;
    let character_product = rv_poly::multiply(model, polynomial, &line(width, twist))?;
    rv_poly::add(model, &square, &character_product)
}

// An independent polynomial calculation of the kernel of Sq^1 + chi.
// It does not use integral differentials, Smith presentations, or pullbacks.
fn closed_dimension(model: &mut Model, width: usize, degree: usize, twist: usize) -> Result<usize> {
    let next = degree.checked_add(1).ok_or_else(degree_error)?;
    let target = basis(model, width, next, MAX_PIVOT_CELLS / (width + 1))?;
    let storage = rv_poly::cells(&target);
    let available = MAX_PIVOT_CELLS.saturating_sub(storage);
    let source = basis(model, width, degree, available / (width + 1))?;
    let storage = storage + rv_poly::cells(&source);
    let mut image = Basis::default();
    let search = 1 + target.len().max(1).ilog2() as usize;
    for term in &source {
        let mut column = Vec::new();
        model.spend(1 + width)?;
        for axis in (0..width).rev() {
            if (term[axis] & 1) == ((twist >> axis) & 1) {
                continue;
            }
            let mut powers = term.to_vec();
            powers[axis] += 1;
            model.spend((1 + width) * search)?;
            let row = target
                .binary_search_by(|term| term.as_ref().cmp(&powers))
                .map_err(|_| {
                    Error::plain("twisted Sq1 monomial is absent from the next polynomial degree")
                })?;
            column.push(row);
        }
        image.insert(model, column)?;
        check_storage(storage + image.cells())?;
    }
    Ok(source.len() - image.rank())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::euler;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn grade(width: usize, degree: usize, twist: usize) -> Grade {
        success(Grade::new(
            (1..=width).map(|axis| 3 * axis - 2).collect(),
            degree,
            twist,
        ))
    }

    #[test]
    fn exact_hyperplane_ranks_match_the_independent_dickson_dimensions() {
        let mut model = Model::new();
        for (width, degree, twist, ambient, essential) in [
            (3, 7, 0, 15, 1),
            (3, 8, 0, 21, 0),
            (3, 8, 1, 20, 1),
            (3, 9, 0, 24, 3),
            (2, 5, 0, 2, 2),
            (2, 4, 0, 3, 0),
            (1, 1, 0, 0, 0),
            (1, 1, 1, 1, 1),
            (1, 2, 0, 1, 1),
        ] {
            model.reset_work();
            let grade = grade(width, degree, twist);
            let space = success(Essential::build(&mut model, &grade));
            assert_eq!(
                (space.ambient, space.generators.len()),
                (ambient, essential),
                "{grade:?}"
            );
            assert_eq!(space.restriction_rank, ambient - essential);
            for index in 0..essential {
                model.reset_work();
                let class = success(space.generator(&mut model, index));
                assert!(success(witness(&mut model, &grade, &class)).is_essential());
            }
        }
    }

    #[test]
    fn the_euler_product_and_a_nontrivial_twist_have_exact_dickson_quotients() {
        let mut model = Model::new();
        let input = grade(3, 7, 0);
        let (euler_grade, euler) = success(euler::compute(
            &mut model,
            input.indices.clone(),
            &[1, 2, 3, 4, 5, 6, 7],
            false,
        ));
        assert_eq!(euler_grade, input);
        let group = success(Group::build(&mut model, &input));
        let product = success(group.project(&mut model, &euler));
        let essential = success(Essential::build(&mut model, &input));
        assert_eq!(product, success(essential.generator(&mut model, 0)));
        assert_eq!(
            success(dickson_quotient(&mut model, &input, &product)),
            rv_poly::monomial(vec![0, 0, 0])
        );

        model.reset_work();
        let input = grade(3, 8, 1);
        let essential = success(Essential::build(&mut model, &input));
        let class = success(essential.generator(&mut model, 0));
        assert_eq!(
            success(dickson_quotient(&mut model, &input, &class)),
            rv_poly::monomial(vec![1, 0, 0])
        );
        assert!(success(dickson_quotient(&mut model, &input, &Class::default())).is_empty());

        model.reset_work();
        let input = grade(1, 2, 0);
        let group = success(Group::build(&mut model, &input));
        let class = success(group.generator(0));
        assert_eq!(
            success(dickson_quotient(&mut model, &input, &class)),
            rv_poly::monomial(vec![1])
        );
    }

    #[test]
    fn a_reported_detector_comes_from_the_actual_subgroup_and_induced_twist() {
        let mut model = Model::new();
        let grade = grade(3, 8, 1);
        let group = success(Group::build(&mut model, &grade));
        let value = success(group.generator(0));
        let Witness::Detected {
            character,
            rows,
            target,
            coordinate,
        } = success(witness(&mut model, &grade, &value))
        else {
            panic!("expected a nonzero restriction");
        };
        let map = success(Map::new(target.indices.clone(), 3, rows));
        let image = success(map.class(&mut model, &grade, &value));
        assert_eq!(image.torsion[&coordinate], 1);
        assert_eq!(success(map.grade(&grade)), target);
        assert!(
            map.rows()
                .iter()
                .enumerate()
                .filter(|(axis, _)| character & (1 << axis) != 0)
                .fold(0, |sum, (_, row)| sum ^ row)
                == 0
        );
        assert!(dickson_quotient(&mut model, &grade, &value).is_err());
    }

    #[test]
    fn rank_degree_and_hyperplane_limits_are_checked_before_enumeration() {
        let mut model = Model::new();
        for input in [
            grade(0, 1, 0),
            grade(2, 0, 0),
            grade(13, 1, 0),
            grade(usize::BITS as usize, 1, 0),
        ] {
            assert!(Essential::build(&mut model, &input).is_err());
        }
        assert!(quotient_degree(&grade(3, 6, 0)).is_err());
        let space = success(Essential::build(&mut model, &grade(2, 4, 0)));
        assert!(space.generator(&mut model, 0).is_err());
    }
}
