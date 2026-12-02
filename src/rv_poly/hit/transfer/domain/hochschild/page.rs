use std::ops::RangeInclusive;

use super::{check_storage, check_support, Grade as ChainGrade};
use crate::error::{Error, Result};
use crate::linear::Basis;
use crate::may::{FilteredComplex, FilteredPage};
use crate::model::{Model, Value};

pub(crate) mod tower;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) chain: ChainGrade,
    pub(crate) r: usize,
    pub(crate) p: usize,
}

impl Grade {
    pub(crate) fn differential(self) -> Result<Self> {
        let p = self.p.checked_add(self.r).ok_or_else(|| {
            Error::plain("Singer Hochschild page differential filtration is out of range")
        })?;
        Ok(Self {
            chain: self.chain.next()?,
            p,
            ..self
        })
    }

    fn cutoff(self) -> u128 {
        self.p as u128 + self.r as u128
    }
}

#[derive(Clone, Copy, Eq, Hash, Ord, PartialEq, PartialOrd)]
struct Term {
    arity: usize,
    index: usize,
    rank: usize,
}

struct Complex {
    chain: ChainGrade,
    basis_cells: usize,
}

impl Complex {
    fn new(chain: ChainGrade) -> Self {
        Self {
            chain,
            basis_cells: 0,
        }
    }

    fn terms(model: &mut Model, grade: ChainGrade, support: &[usize]) -> Result<Vec<Term>> {
        if support.is_empty() {
            return Ok(Vec::new());
        }
        let space = model.singer_hoch_space(grade)?;
        check_support(model, support, space.len())?;
        check_storage(Self::TERM_CELLS * support.len())?;
        model.spend(support.len() * (1 + space.tensors().len().max(1).ilog2() as usize))?;
        Ok(support
            .iter()
            .map(|&index| {
                let (tensor, _) = space
                    .coordinate(index)
                    .expect("checked Hochschild coordinate");
                Term {
                    arity: grade.arity,
                    index,
                    rank: tensor.rank,
                }
            })
            .collect())
    }

    const TERM_CELLS: usize = 3;
}

impl FilteredComplex for Complex {
    type Term = Term;
    const NAME: &'static str = "Singer Hochschild rank";
    const ELEMENT_NAME: &'static str = "Hochschild";

    fn basis(&mut self, model: &mut Model, arity: usize, f: usize) -> Result<Vec<Term>> {
        self.basis_window(model, arity, f..=usize::MAX)
    }

    fn basis_window(
        &mut self,
        model: &mut Model,
        arity: usize,
        window: RangeInclusive<usize>,
    ) -> Result<Vec<Term>> {
        if *window.start() > self.chain.rank || *window.end() < arity {
            return Ok(Vec::new());
        }
        let space = model.singer_hoch_space(ChainGrade {
            arity,
            ..self.chain
        })?;
        model.spend(space.tensors().len())?;
        let mut terms = Vec::new();
        for tensor in space.tensors() {
            let rank = tensor.rank;
            if window.contains(&rank) {
                check_storage(Self::TERM_CELLS * (terms.len() + tensor.dimension))?;
                model.spend(tensor.dimension)?;
                terms.extend(
                    (tensor.offset..tensor.offset + tensor.dimension).map(|index| Term {
                        arity,
                        index,
                        rank,
                    }),
                );
            }
        }
        // Only the current-degree terms can persist in the page object.
        if arity == self.chain.arity {
            self.basis_cells = Self::TERM_CELLS * terms.len();
        }
        Ok(terms)
    }

    fn differential(&mut self, model: &mut Model, term: &Term) -> Result<Vec<Term>> {
        self.differential_support(model, std::slice::from_ref(term))
    }

    fn differential_support(&mut self, model: &mut Model, terms: &[Term]) -> Result<Vec<Term>> {
        let Some(first) = terms.first() else {
            return Ok(Vec::new());
        };
        debug_assert!(terms.iter().all(|term| term.arity == first.arity));
        let grade = ChainGrade {
            arity: first.arity,
            ..self.chain
        };
        check_storage(terms.len())?;
        model.spend(terms.len())?;
        let support: Vec<_> = terms.iter().map(|term| term.index).collect();
        let image = model
            .singer_hoch_differential(grade)?
            .apply(model, &support)?;
        Self::terms(model, grade.next()?, &image)
    }

    fn filtration(&self, term: &Term) -> Result<usize> {
        Ok(term.rank)
    }

    fn cells(_: &Term) -> usize {
        Self::TERM_CELLS
    }
}

pub(crate) struct Page {
    grade: Grade,
    page: FilteredPage<Complex>,
}

impl Page {
    pub(crate) fn build(model: &mut Model, grade: Grade) -> Result<Self> {
        let Grade { chain, r, p } = grade;
        let mut complex = Complex::new(chain);
        let page = if (chain.arity.max(chain.shift)..=chain.rank).contains(&p) {
            FilteredPage::build(model, &mut complex, r, chain.arity, p)?
        } else {
            FilteredPage::empty(r, p)
        };
        model.allocate(complex.basis_cells)?;
        Ok(Self { grade, page })
    }

    pub(crate) fn rank(&self) -> usize {
        self.page.rank()
    }

    pub(crate) fn representative(
        &self,
        model: &mut Model,
        support: &[usize],
    ) -> Result<Vec<usize>> {
        check_support(model, support, self.rank())?;
        let terms = self.page.representative(model, support)?;
        model.spend(terms.len())?;
        Ok(terms.into_iter().map(|term| term.index).collect())
    }

    pub(crate) fn project(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        let terms = Complex::terms(model, self.grade.chain, support)?;
        self.page
            .project(model, &mut Complex::new(self.grade.chain), &terms)
    }

    fn image(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        let cochain = self.representative(model, support)?;
        model
            .singer_hoch_differential(self.grade.chain)?
            .apply(model, &cochain)
    }
}

fn value(model: &mut Model, support: Vec<usize>) -> Result<Value> {
    model.allocate(support.len())?;
    Ok(Value::Class(support.into()))
}

pub(crate) fn class(model: &mut Model, grade: Grade, support: &[usize]) -> Result<Value> {
    let coordinates = model.singer_hoch_page(grade)?.project(model, support)?;
    value(model, coordinates)
}

pub(crate) fn lift(model: &mut Model, grade: Grade, support: &[usize]) -> Result<Value> {
    let page = model.singer_hoch_page(grade)?;
    let cochain = page.representative(model, support)?;
    if !cochain.is_empty() {
        let image = model
            .singer_hoch_differential(grade.chain)?
            .apply(model, &cochain)?;
        let terms = Complex::terms(model, grade.chain.next()?, &image)?;
        if terms
            .iter()
            .any(|term| (term.rank as u128) < grade.cutoff())
        {
            return Err(Error::plain(
                "Singer Hochschild page lift failed the rank-filtration identity",
            ));
        }
    }
    value(model, cochain)
}

pub(crate) fn differential(model: &mut Model, grade: Grade, support: &[usize]) -> Result<Value> {
    let coordinates = differential_coordinates(model, grade, support)?;
    value(model, coordinates)
}

fn differential_coordinates(
    model: &mut Model,
    grade: Grade,
    support: &[usize],
) -> Result<Vec<usize>> {
    let target = grade.differential()?;
    if support.is_empty() {
        return Ok(Vec::new());
    }
    let image = model.singer_hoch_page(grade)?.image(model, support)?;
    model.singer_hoch_page(target)?.project(model, &image)
}

pub(crate) fn dimensions(model: &mut Model, grade: Grade) -> Result<(usize, usize)> {
    let page = model.singer_hoch_page(grade)?;
    if page.rank() == 0 || grade.cutoff() > grade.chain.rank as u128 {
        return Ok((page.rank(), 0));
    }
    let target = model.singer_hoch_page(grade.differential()?)?;
    let mut span = Basis::default();
    for index in 0..page.rank() {
        let image = page.image(model, &[index])?;
        let coordinates = target.project(model, &image)?;
        span.insert(model, coordinates)?;
    }
    Ok((page.rank(), span.rank()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn cycles(model: &mut Model, grade: Grade) -> Vec<Vec<usize>> {
        let source = success(model.singer_hoch_space(grade.chain));
        let target = success(model.singer_hoch_space(success(grade.chain.next())));
        let differential = success(model.singer_hoch_differential(grade.chain));
        let mut kernel = Vec::new();
        let mut lower = Basis::default();
        for (index, column) in differential.columns().iter().enumerate() {
            if source.coordinate(index).unwrap().0.rank < grade.p {
                continue;
            }
            let rows = column
                .iter()
                .copied()
                .filter(|&row| (target.coordinate(row).unwrap().0.rank as u128) < grade.cutoff())
                .collect();
            if let Some(cycle) = success(lower.insert_with_witness(model, rows, vec![index])) {
                kernel.push(cycle);
            }
        }
        kernel
    }

    fn denominator(model: &mut Model, grade: Grade) -> Basis {
        let mut span = Basis::default();
        let r = grade.r.saturating_sub(1);
        for cycle in cycles(
            model,
            Grade {
                r,
                p: grade.p + 1,
                ..grade
            },
        ) {
            success(span.insert(model, cycle));
        }
        if grade.r != 0 && grade.chain.arity != 0 {
            let chain = success(grade.chain.previous());
            let incoming = success(model.singer_hoch_differential(chain));
            let p = grade.p.saturating_sub(r);
            // F^p is the full space for negative p. Clamp the source
            // filtration while keeping the required image cutoff at grade.p.
            let r = grade.p - p;
            for cycle in cycles(model, Grade { chain, r, p }) {
                let boundary = success(incoming.apply(model, &cycle));
                success(span.insert(model, boundary));
            }
        }
        span
    }

    // Reduce the untruncated Z_r and B_r directly, independently of the
    // generic page reducer's projection to the leading filtration slice.
    fn direct_rank(model: &mut Model, grade: Grade) -> (usize, usize) {
        let cycles = cycles(model, grade);
        let dimension = cycles.len() - denominator(model, grade).rank();
        let mut target = denominator(model, success(grade.differential()));
        let old_rank = target.rank();
        let differential = success(model.singer_hoch_differential(grade.chain));
        for cycle in cycles {
            let image = success(differential.apply(model, &cycle));
            success(target.insert(model, image));
        }
        (dimension, target.rank() - old_rank)
    }

    #[test]
    fn pages_match_full_subquotients_and_stabilize_to_hochschild_cohomology() {
        let mut model = Model::new();
        for arity in 0..=3 {
            let chain = ChainGrade {
                rank: 3,
                stem: 3,
                shift: 1,
                arity,
            };
            let mut stable = 0;
            for r in 0..=4 {
                for p in 0..=3 {
                    model.reset_work();
                    let grade = Grade { chain, r, p };
                    let actual = success(dimensions(&mut model, grade));
                    assert_eq!(actual, direct_rank(&mut model, grade), "{grade:?}");
                    if r == 4 {
                        stable += actual.0;
                        assert_eq!(actual.1, 0);
                    }
                }
            }
            let ordinary = success(model.singer_hoch_homology(chain));
            assert_eq!(stable, ordinary.dimensions().cohomology);
        }
    }

    #[test]
    fn second_differentials_use_verified_lifts_in_the_actual_hochschild_complex() {
        let mut model = Model::new();
        for (stem, rank) in [(8, 1), (11, 2)] {
            model.reset_work();
            let chain = ChainGrade {
                rank: 4,
                stem,
                shift: 0,
                arity: 1,
            };
            let grade = Grade { chain, r: 2, p: 1 };
            let dimensions = success(dimensions(&mut model, grade));
            assert_eq!(dimensions.1, rank);
            assert_eq!(dimensions, direct_rank(&mut model, grade));
            let outgoing = success(model.singer_hoch_differential(chain));
            let target = success(grade.differential());
            let source_page = success(model.singer_hoch_page(grade));
            let target_page = success(model.singer_hoch_page(target));
            for index in 0..dimensions.0 {
                let Value::Class(cochain) = success(lift(&mut model, grade, &[index])) else {
                    panic!("expected Hochschild cochain coordinates");
                };
                assert_eq!(success(source_page.project(&mut model, &cochain)), [index]);
                let image = success(outgoing.apply(&mut model, &cochain));
                let Value::Class(d) = success(differential(&mut model, grade, &[index])) else {
                    panic!("expected Hochschild page coordinates");
                };
                assert_eq!(d.as_ref(), success(target_page.project(&mut model, &image)));
                let Value::Class(square) = success(differential(&mut model, target, &d)) else {
                    panic!("expected Hochschild page coordinates");
                };
                assert!(square.is_empty());
            }
        }
    }

    #[test]
    fn projection_requires_the_requested_filtration_and_cycle_condition() {
        let mut model = Model::new();
        let chain = ChainGrade {
            rank: 4,
            stem: 8,
            shift: 0,
            arity: 1,
        };
        let source = success(model.singer_hoch_space(chain));
        let target = success(model.singer_hoch_space(success(chain.next())));
        let outgoing = success(model.singer_hoch_differential(chain));
        let (index, rank) = outgoing
            .columns()
            .iter()
            .enumerate()
            .find_map(|(index, column)| {
                let rank = source.coordinate(index).unwrap().0.rank;
                column
                    .iter()
                    .any(|&row| target.coordinate(row).unwrap().0.rank == rank)
                    .then_some((index, rank))
            })
            .expect("fixture has a filtration-preserving differential");
        let zero = success(model.singer_hoch_page(Grade {
            chain,
            r: 0,
            p: rank,
        }));
        assert_eq!(success(zero.project(&mut model, &[index])).len(), 1);
        let error = class(
            &mut model,
            Grade {
                chain,
                r: 1,
                p: rank,
            },
            &[index],
        )
        .err()
        .unwrap();
        assert!(error.message.contains("page cycle condition"));
        let error = class(
            &mut model,
            Grade {
                chain,
                r: 0,
                p: rank + 1,
            },
            &[index],
        )
        .err()
        .unwrap();
        assert!(error.message.contains("below the requested"));
        assert_eq!(
            success(dimensions(
                &mut model,
                Grade {
                    chain,
                    r: 2,
                    p: usize::MAX
                }
            )),
            (0, 0)
        );
        assert!(Grade {
            chain,
            r: 2,
            p: usize::MAX
        }
        .differential()
        .is_err());
    }
}
