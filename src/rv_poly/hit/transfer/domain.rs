use super::{canonical_cocycle, check_storage, coinvariant_coordinates, odd_lift, primitive_lift};
use crate::cobar::Word;
use crate::cobar_squares;
use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_poly::{cells, Monomial};

use super::Invariants;

pub(crate) mod coherence;
pub(crate) mod decomposition;
pub(crate) mod hochschild;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) rank: usize,
    pub(crate) degree: usize,
}

impl Grade {
    pub(crate) fn new(rank: usize, degree: usize) -> Result<Self> {
        super::bidegree(rank, degree)?;
        Ok(Self { rank, degree })
    }

    pub(crate) fn ext_bidegree(self) -> Result<(usize, usize)> {
        super::bidegree(self.rank, self.degree)
    }

    pub(crate) fn product(self, other: Self) -> Result<Self> {
        Self::new(
            self.rank
                .checked_add(other.rank)
                .ok_or_else(super::degree_error)?,
            self.degree
                .checked_add(other.degree)
                .ok_or_else(super::degree_error)?,
        )
    }

    pub(crate) fn sq0(self) -> Result<Self> {
        let (rank, total) = self.ext_bidegree()?;
        let (_, doubled) = cobar_squares::square_bidegree(0, rank, total)?;
        Self::new(rank, doubled - rank)
    }
}

pub(crate) struct Domain {
    grade: Grade,
    invariants: Invariants,
}

impl Domain {
    pub(crate) fn build(model: &mut Model, grade: Grade) -> Result<Self> {
        grade.ext_bidegree()?;
        let invariants = Invariants::build(model, grade.rank, grade.degree)?;
        Ok(Self { grade, invariants })
    }

    pub(crate) fn dimension(&self) -> usize {
        self.invariants.rank()
    }

    pub(crate) fn storage(&self) -> usize {
        self.invariants.storage() + 2
    }

    fn check_support(&self, model: &mut Model, support: &[usize]) -> Result<()> {
        model.spend(1 + support.len())?;
        if support.windows(2).any(|pair| pair[0] >= pair[1])
            || support
                .last()
                .is_some_and(|&index| index >= self.dimension())
        {
            return Err(Error::plain("Singer element has invalid basis coordinates"));
        }
        Ok(())
    }

    pub(crate) fn primitive(&self, model: &mut Model, support: &[usize]) -> Result<Vec<Monomial>> {
        self.check_support(model, support)?;
        self.lift(model, support, 0)
    }

    fn lift(&self, model: &mut Model, support: &[usize], other: usize) -> Result<Vec<Monomial>> {
        let retained = self.storage() + support.len() + other;
        primitive_lift(model, &self.invariants, support, retained)
    }

    pub(crate) fn cobar(&self, model: &mut Model, support: &[usize]) -> Result<Vec<Word>> {
        self.check_support(model, support)?;
        canonical_cocycle(
            model,
            self.grade.rank,
            self.grade.degree,
            &self.invariants,
            support,
        )
    }
}

pub(crate) fn product(
    model: &mut Model,
    (left, a): (&Domain, &[usize]),
    (right, b): (&Domain, &[usize]),
    target: &Domain,
) -> Result<Vec<usize>> {
    if target.grade != left.grade.product(right.grade)? {
        return Err(Error::plain("Singer product target has the wrong bidegree"));
    }
    left.check_support(model, a)?;
    right.check_support(model, b)?;
    if a.is_empty() || b.is_empty() {
        return Ok(Vec::new());
    }

    let a = left.lift(model, a, 0)?;
    let b = right.lift(model, b, cells(&a))?;
    let count = a.len().checked_mul(b.len()).ok_or_else(tensor_storage)?;
    let tensor_cells = count
        .checked_mul(1 + target.grade.rank)
        .ok_or_else(tensor_storage)?;
    let workspace = tensor_cells
        .checked_add(1 + count + cells(&a) + cells(&b) + target.storage())
        .ok_or_else(tensor_storage)?;
    check_storage(workspace)?;
    model.spend(tensor_cells)?;

    // Both primitive supports are sorted. A fixed split into coordinate
    // blocks makes exponent concatenation injective and order preserving.
    let mut tensor = Vec::with_capacity(count);
    for left in &a {
        for right in &b {
            let term: Monomial = left.iter().chain(right.iter()).copied().collect();
            tensor.push(term);
        }
    }
    drop(a);
    drop(b);
    coinvariant_coordinates(model, &target.invariants, &tensor)
}

pub(crate) fn sq0(
    model: &mut Model,
    (source, support): (&Domain, &[usize]),
    target: &Domain,
) -> Result<Vec<usize>> {
    if target.grade != source.grade.sq0()? {
        return Err(Error::plain("Singer Sq0 target has the wrong bidegree"));
    }
    let primitive = source.primitive(model, support)?;
    if primitive.is_empty() {
        return Ok(Vec::new());
    }
    check_storage(target.storage() + 2 * cells(&primitive))?;
    let lift = odd_lift(model, &primitive)?;
    drop(primitive);
    coinvariant_coordinates(model, &target.invariants, &lift)
}

fn tensor_storage() -> Error {
    Error::plain("Singer divided-power tensor exceeds the workspace storage limit")
}
