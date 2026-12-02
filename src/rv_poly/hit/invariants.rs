use super::{kameko_degree, kameko_monomials, KamekoRank, Quotient};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::linear::{xor, Basis};
use crate::model::Model;
use crate::rv_poly::{cells, degree_error, Monomial, Polynomial};

pub(crate) struct Invariants {
    quotient: Quotient,
    fixed: Basis,
}

impl Invariants {
    pub(crate) fn build(model: &mut Model, width: usize, degree: usize) -> Result<Self> {
        let quotient = Quotient::build(model, width, degree)?;
        let mut images = Basis::default();
        let mut fixed = Basis::default();
        let ambient = quotient.basis().len();
        let quotient_cells = quotient_storage(&quotient);
        for &coordinate in quotient.free() {
            let retained = quotient_cells + images.cells() + fixed.cells();
            let mut image = Vec::new();
            for (block, generator) in generators(width).enumerate() {
                let column = generator.difference(model, &quotient, coordinate)?;
                check_storage(retained + image.len() + column.len())?;
                // Tag each nonzero row by its generator without allocating
                // any of the zero rows of the stacked system.
                image.extend(column.into_iter().map(|row| block * ambient + row));
            }
            let dependence =
                images.insert_traced(model, image, vec![coordinate], |_, image, row| {
                    check_storage(retained + 1 + image.len() + row.len())
                })?;
            if let Some(row) = dependence {
                // Earlier dependent columns were discarded by the image
                // reducer. The new row has this coordinate as its pivot
                // and has zero entries at all other invariant pivots.
                let index = fixed.rank();
                let dependence =
                    fixed.insert_traced(model, row, vec![index], |_, row, coordinates| {
                        check_storage(retained + 1 + row.len() + coordinates.len())
                    })?;
                debug_assert!(dependence.is_none());
            }
        }
        Ok(Self { quotient, fixed })
    }

    pub(crate) fn quotient(&self) -> &Quotient {
        &self.quotient
    }

    pub(crate) fn rank(&self) -> usize {
        self.fixed.rank()
    }

    // Rows are normal quotient supports in ascending order of their pivots.
    pub(crate) fn basis(&self) -> impl Iterator<Item = &[usize]> {
        self.fixed.vectors()
    }

    pub(crate) fn representative(&self, model: &mut Model, index: usize) -> Result<Polynomial> {
        if index >= self.rank() {
            return Err(Error::plain(format!(
                "hit invariant basis index {index} is outside 0..{}",
                self.rank()
            )));
        }
        model.spend(1 + index)?;
        let support = self.basis().nth(index).expect("invariant index checked");
        model.spend(support.len())?;
        Ok(self.quotient.polynomial(support))
    }

    pub(crate) fn coordinates(
        &self,
        model: &mut Model,
        normal_support: Vec<usize>,
    ) -> Result<Option<Vec<usize>>> {
        let (remainder, coordinates) =
            self.fixed
                .reduce_with_witness(model, normal_support, Vec::new())?;
        Ok(remainder.is_empty().then_some(coordinates))
    }

    pub(super) fn storage(&self) -> usize {
        quotient_storage(&self.quotient) + self.fixed.cells()
    }
}

pub(crate) fn is_invariant(
    model: &mut Model,
    width: usize,
    degree: usize,
    polynomial: &[Monomial],
) -> Result<bool> {
    if width < 2 || polynomial.is_empty() {
        return Ok(true);
    }
    let quotient = Quotient::build(model, width, degree)?;
    let support = quotient.normal_coordinates(model, polynomial)?;
    for generator in generators(width) {
        let mut image = Vec::new();
        for &coordinate in &support {
            let column = generator.difference(model, &quotient, coordinate)?;
            image = xor(model, &image, &column)?;
        }
        if !image.is_empty() {
            return Ok(false);
        }
    }
    Ok(true)
}

pub(crate) fn kameko_rank(model: &mut Model, width: usize, degree: usize) -> Result<KamekoRank> {
    let target_degree = kameko_degree(width, degree)?;
    let source = Invariants::build(model, width, degree)?;
    let target = Invariants::build(model, width, target_degree)?;
    let retained = source.storage() + target.storage();
    check_storage(retained)?;
    let mut images = Basis::default();
    for row in source.basis() {
        model.spend(row.len())?;
        let representative = source.quotient.polynomial(row);
        let raw = kameko_monomials(model, &representative)?;
        let normal = target.quotient.normal_coordinates(model, &raw)?;
        let image = target.coordinates(model, normal)?.ok_or_else(|| {
            Error::plain("Kameko image of a hit invariant is outside the invariant space")
        })?;
        let stored = retained + images.cells();
        images.insert_traced(model, image, Vec::new(), |_, image, _| {
            check_storage(stored + 1 + image.len())
        })?;
    }
    let rank = images.rank();
    Ok(KamekoRank {
        source: source.rank(),
        target: target.rank(),
        rank,
        kernel: source.rank() - rank,
    })
}

#[derive(Clone, Copy)]
enum Generator {
    Swap(usize),
    Transvection,
}

fn generators(width: usize) -> impl Iterator<Item = Generator> {
    // Permutations conjugate the first transvection to every elementary
    // transvection. Together they generate GL over F2.
    (0..width.saturating_sub(1))
        .map(Generator::Swap)
        .chain((width > 1).then_some(Generator::Transvection))
}

impl Generator {
    fn difference(
        self,
        model: &mut Model,
        quotient: &Quotient,
        index: usize,
    ) -> Result<Vec<usize>> {
        let term = &quotient.basis()[index];
        model.spend(1)?;
        match self {
            Self::Swap(first) => {
                if term[first] == term[first + 1] {
                    return Ok(Vec::new());
                }
                model.spend(term.len())?;
                let mut moved = term.to_vec();
                moved.swap(first, first + 1);
                let image = quotient.normal_coordinates(model, &[moved.into()])?;
                xor(model, &image, &[index])
            }
            Self::Transvection => {
                let polynomial = transvection_difference(model, term)?;
                quotient.normal_coordinates(model, &polynomial)
            }
        }
    }
}

fn transvection_difference(model: &mut Model, term: &[usize]) -> Result<Vec<Monomial>> {
    let power = term[0];
    let count = 1usize
        .checked_shl(power.count_ones())
        .ok_or_else(storage_error)?
        - 1;
    let storage = count.saturating_mul(1 + term.len());
    check_storage(storage)?;
    model.spend(storage)?;
    let mut polynomial = Vec::with_capacity(count);
    // In (x0+x1)^power, the exponent transferred to x1 is a binary
    // submask of power. Omit the unchanged term and take submasks in
    // decreasing order to emit increasing lexicographic monomials.
    let mut transferred = power;
    while transferred != 0 {
        let mut moved = term.to_vec();
        moved[0] -= transferred;
        moved[1] = moved[1].checked_add(transferred).ok_or_else(degree_error)?;
        polynomial.push(moved.into());
        transferred = (transferred - 1) & power;
    }
    Ok(polynomial)
}

fn quotient_storage(quotient: &Quotient) -> usize {
    cells(quotient.basis()) + quotient.hits.cells() + quotient.free().len()
}

fn check_storage(cells: usize) -> Result<()> {
    if cells > MAX_PIVOT_CELLS {
        return Err(storage_error());
    }
    Ok(())
}

fn storage_error() -> Error {
    Error::plain("hit invariant calculation exceeds the storage limit")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rv_poly::{hit, monomial};

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn invariant_dimensions_and_kameko_ranks_match_small_hit_quotients() {
        for (width, degree, quotient, fixed) in [
            (1, 1, 1, 1),
            (1, 3, 1, 1),
            (1, 7, 1, 1),
            (2, 1, 2, 0),
            (3, 7, 10, 1),
            (3, 9, 7, 1),
            (3, 31, 14, 2),
            (4, 7, 35, 1),
        ] {
            let mut model = Model::new();
            let space = success(Invariants::build(&mut model, width, degree));
            assert_eq!(space.quotient().dimensions().quotient, quotient);
            assert_eq!(space.rank(), fixed);
            for (index, support) in space.basis().enumerate() {
                for (other, row) in space.basis().enumerate() {
                    assert_eq!(
                        support.binary_search(row.last().unwrap()).is_ok(),
                        index == other
                    );
                }
                assert_eq!(
                    success(space.coordinates(&mut model, support.to_vec())),
                    Some(vec![index])
                );
                let p = success(space.representative(&mut model, index));
                assert!(success(is_invariant(&mut model, width, degree, &p)));
            }
            assert!(space.representative(&mut model, fixed).is_err());
        }

        let mut model = Model::new();
        assert_eq!(success(hit::kameko_rank(&mut model, 3, 7)).rank, 3);
        assert_eq!(
            success(kameko_rank(&mut model, 3, 7)),
            KamekoRank {
                source: 1,
                target: 0,
                rank: 0,
                kernel: 1
            }
        );
        assert_eq!(
            success(kameko_rank(&mut model, 3, 9)),
            KamekoRank {
                source: 1,
                target: 1,
                rank: 1,
                kernel: 0
            }
        );
    }

    #[test]
    fn a_fixed_quotient_class_can_have_a_nonfixed_normal_polynomial() {
        let mut model = Model::new();
        let space = success(Invariants::build(&mut model, 2, 3));
        let basis = success(space.representative(&mut model, 0));
        let exponents: Vec<_> = basis.iter().map(|term| term.as_ref()).collect();
        assert_eq!(exponents, [&[0, 3], &[1, 2], &[3, 0]]);

        // The transposition changes its normal polynomial by Sq^1(x0*x1).
        let change = [vec![1, 2].into(), vec![2, 1].into()];
        assert!(success(space.quotient().normal_coordinates(&mut model, &change)).is_empty());
        assert!(success(is_invariant(&mut model, 2, 3, &basis)));
        assert!(!success(is_invariant(
            &mut model,
            2,
            3,
            &monomial(vec![3, 0])
        )));
    }

    #[test]
    fn rejects_invalid_kameko_degrees_and_bounds_temporary_expansions() {
        let mut model = Model::new();
        assert!(kameko_rank(&mut model, 3, 2).is_err());
        assert!(kameko_rank(&mut model, 3, 8).is_err());
        assert!(transvection_difference(&mut model, &[usize::MAX, 0]).is_err());
        assert!(Invariants::build(&mut model, 32, 20).is_err());
    }
}
