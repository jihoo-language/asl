use super::involution::{self, EquivariantChains};
use super::pages::{self, PageGrade, PageRanks, SpectralReport};
use super::Plumbing;
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::model::Model;

const MAX_JOIN_CELLS: usize = MAX_PIVOT_CELLS / 4;
const MAX_JOIN_STORAGE: usize = 1_000_000;

pub(crate) fn sublevel_chains(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    copies: usize,
    height: i128,
) -> Result<EquivariantChains> {
    if copies == 0 {
        return Err(Error::plain("plumbing join requires at least one copy"));
    }
    let factor = involution::sublevel_chains(model, plumbing, k, height)?;
    if copies == 1 || factor.degrees.is_empty() {
        return Ok(factor);
    }
    repeat(model, &factor, copies)
}

pub(crate) fn ranks(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    copies: usize,
    layers: usize,
    height: i128,
    grade: PageGrade,
) -> Result<PageRanks> {
    pages::validate_grade(layers, grade)?;
    let chains = sublevel_chains(model, plumbing, k, copies, height)?;
    let barcode = involution::chain_column_barcode(model, &chains, layers)?;
    pages::barcode_ranks(model, &barcode, grade)
}

pub(crate) fn spectral(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    copies: usize,
    layers: usize,
    height: i128,
) -> Result<SpectralReport> {
    involution::layer_shift(layers)?;
    let chains = sublevel_chains(model, plumbing, k, copies, height)?;
    let barcode = involution::chain_column_barcode(model, &chains, layers)?;
    pages::barcode_spectral(model, &barcode)
}

// An empty factor makes the join empty. Callers handle that case and one
// copy directly so the original basis can be reused.
pub(super) fn repeat(
    model: &mut Model,
    factor: &EquivariantChains,
    copies: usize,
) -> Result<EquivariantChains> {
    debug_assert!(copies > 1 && !factor.degrees.is_empty());
    let radix = factor.degrees.len() + 1;
    let mut augmented_count = 1usize;
    for _ in 0..copies {
        augmented_count = augmented_count
            .checked_mul(radix)
            .ok_or_else(storage_error)?;
        if augmented_count - 1 > MAX_JOIN_CELLS {
            return Err(storage_error());
        }
    }
    let count = augmented_count - 1;
    model.spend(2 * factor.degrees.len())?;
    let vertices = factor.degrees.iter().filter(|&&degree| degree == 0).count();
    let factor_faces = factor.boundary.iter().fold(vertices, |entries, column| {
        entries.saturating_add(column.len())
    });
    // Each factor incidence occurs once for each choice in the other factors.
    // Omit the augmented boundary of vertices with every other factor empty.
    let faces_per_factor = (augmented_count / radix).saturating_mul(factor_faces) - vertices;
    let storage = (5 * count).saturating_add(copies.saturating_mul(faces_per_factor));
    if storage > MAX_JOIN_STORAGE {
        return Err(storage_error());
    }
    model.spend((copies + 1) * count)?;

    let mut joined = EquivariantChains {
        degrees: Vec::with_capacity(count),
        boundary: Vec::with_capacity(count),
        reflection: Vec::with_capacity(count),
    };
    let mut column = Vec::new();
    // In the mixed-radix code, digit 0 is the empty face and digit c+1
    // is factor cell c. Codes 1..=count give the joined basis in order.
    for code in 1..=count {
        let mut degree = 0;
        let mut reflected = 0;
        let mut digits = code;
        let mut place = 1;
        column.clear();
        while digits != 0 {
            let digit = digits % radix;
            if digit != 0 {
                let cell = digit - 1;
                let cell_degree = factor.degrees[cell];
                degree += cell_degree + 1;
                reflected += (factor.reflection[cell] + 1) * place;
                let rest = code - digit * place;
                if cell_degree == 0 {
                    if rest != 0 {
                        column.push(rest - 1);
                    }
                } else {
                    column.extend(
                        factor.boundary[cell]
                            .iter()
                            .map(|&face| rest + (face + 1) * place - 1),
                    );
                }
            }
            digits /= radix;
            place *= radix;
        }
        let terms = column.len();
        model.spend(terms * (1 + terms.max(1).ilog2() as usize))?;
        column.sort_unstable();
        joined.degrees.push(degree - 1);
        joined.reflection.push(reflected - 1);
        joined.boundary.push(column.clone());
    }
    Ok(joined)
}

fn storage_error() -> Error {
    Error::plain("plumbing join exceeds the cellular storage limit")
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::complex::xor_sorted;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn joined_intervals_have_the_augmented_boundary_and_diagonal_action() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(&mut model, &[-2], &[]));
        let one = success(sublevel_chains(&mut model, &plumbing, &[2], 1, 0));
        assert_eq!(one.degrees, [0, 0, 1]);
        assert_eq!(one.reflection, [1, 0, 2]);
        assert_eq!(one.boundary, [vec![], vec![], vec![0, 1]]);

        let two = success(sublevel_chains(&mut model, &plumbing, &[2], 2, 0));
        let mut counts = [0; 4];
        let mut fixed = 0;
        for (cell, faces) in two.boundary.iter().enumerate() {
            let degree = two.degrees[cell];
            counts[degree] += 1;
            assert_eq!(faces.len(), if degree == 0 { 0 } else { degree + 1 });
            let image = two.reflection[cell];
            fixed += usize::from(image == cell);
            assert_eq!(two.degrees[image], degree);
            assert_eq!(two.reflection[image], cell);

            let mut mapped: Vec<_> = faces.iter().map(|&face| two.reflection[face]).collect();
            mapped.sort_unstable();
            assert_eq!(mapped, two.boundary[image]);

            let mut second_boundary = Vec::new();
            for &face in faces {
                assert!(face < cell);
                assert_eq!(two.degrees[face] + 1, degree);
                second_boundary = xor_sorted(&second_boundary, &two.boundary[face]);
            }
            assert!(second_boundary.is_empty());
        }
        assert_eq!(counts, [4, 6, 4, 1]);
        assert_eq!(fixed, 3);

        model.reset_work();
        let report = success(spectral(&mut model, &plumbing, &[2], 2, 4, 0));
        assert!(report.differentials.is_empty());
        assert_eq!(
            report.limit_dimensions,
            BTreeMap::from([(-3, 1), (-2, 1), (-1, 1), (0, 1)])
        );
    }

    #[test]
    fn seven_joined_star_minima_have_a_seventh_transgression() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(
            &mut model,
            &[-2, -2, -2, -2, -3],
            &[[0, 1], [0, 2], [0, 3], [0, 4]],
        ));
        let k = [0, 0, 0, 0, 1];
        let source = PageGrade {
            page: 7,
            layer: 0,
            degree: 0,
        };
        let target = PageGrade {
            page: 7,
            layer: 7,
            degree: 6,
        };
        let report = success(spectral(&mut model, &plumbing, &k, 7, 8, 0));
        assert_eq!(report.differentials, BTreeMap::from([(source, 1)]));
        assert_eq!(
            report.limit_dimensions,
            (-7..=6).map(|degree| (degree, 1)).collect()
        );

        let mut at = |grade| {
            model.reset_work();
            success(ranks(&mut model, &plumbing, &k, 7, 8, 0, grade))
        };
        assert_eq!(
            at(source),
            PageRanks {
                dimension: 1,
                differential: 1
            }
        );
        assert_eq!(
            at(target),
            PageRanks {
                dimension: 1,
                differential: 0
            }
        );
        for grade in [source, target] {
            assert_eq!(at(PageGrade { page: 8, ..grade }), PageRanks::default());
        }
    }

    #[test]
    fn empty_and_over_limit_joins_are_handled_before_enumeration() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(&mut model, &[-2], &[]));
        assert!(spectral(&mut model, &plumbing, &[0], 0, 1, 0).is_err());
        assert!(spectral(&mut model, &plumbing, &[0], 1, 0, 0).is_err());
        assert!(spectral(&mut model, &plumbing, &[0], usize::MAX, 1, 0).is_err());
        assert!(spectral(&mut model, &plumbing, &[0], 1, usize::MAX, 0).is_err());
        let empty = success(spectral(
            &mut model,
            &plumbing,
            &[0],
            usize::MAX,
            usize::MAX,
            -1,
        ));
        assert!(empty.differentials.is_empty());
        assert!(empty.limit_dimensions.is_empty());
    }
}
