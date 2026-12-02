use std::rc::Rc;

use super::{check_storage, check_support, primitive, Differential, Grade as HochGrade, Space};
use crate::error::{Error, Result};
use crate::linear::{self, Basis, QuotientBasis};
use crate::model::Model;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Window {
    pub(crate) rank: usize,
    pub(crate) stem: usize,
}

impl From<HochGrade> for Window {
    fn from(grade: HochGrade) -> Self {
        Self {
            rank: grade.rank,
            stem: grade.stem,
        }
    }
}

impl Window {
    fn grade(self, shift: usize, arity: usize) -> HochGrade {
        HochGrade {
            rank: self.rank,
            stem: self.stem,
            shift,
            arity,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) small: Window,
    pub(crate) large: Window,
    pub(crate) shift: usize,
    pub(crate) arity: usize,
}

impl Grade {
    pub(crate) fn new(small: Window, large: Window, shift: usize, arity: usize) -> Result<Self> {
        if small.rank > large.rank || small.stem > large.stem {
            return Err(Error::plain(
                "Singer Hochschild windows must be nested in rank and stem",
            ));
        }
        Ok(Self {
            small,
            large,
            shift,
            arity,
        })
    }

    pub(crate) fn from_small(small: HochGrade, large: Window) -> Result<Self> {
        Self::new(small.into(), large, small.shift, small.arity)
    }

    pub(crate) fn from_large(small: Window, large: HochGrade) -> Result<Self> {
        Self::new(small, large.into(), large.shift, large.arity)
    }

    pub(crate) fn smaller(self) -> HochGrade {
        self.small.grade(self.shift, self.arity)
    }

    pub(crate) fn larger(self) -> HochGrade {
        self.large.grade(self.shift, self.arity)
    }

    pub(crate) fn next(self) -> Result<Self> {
        Ok(Self {
            arity: self.larger().next()?.arity,
            ..self
        })
    }

    pub(crate) fn previous(self) -> Result<Self> {
        Ok(Self {
            arity: self.larger().previous()?.arity,
            ..self
        })
    }
}

#[derive(Clone, Copy)]
enum Region {
    Interior(usize),
    Shell(usize),
}

struct Embedding {
    interior: Vec<usize>,
    shell: Vec<usize>,
    regions: Vec<Region>,
}

impl Embedding {
    fn build(model: &mut Model, small: &Space, large: &Space) -> Result<Self> {
        if small.len() > large.len() {
            return Err(map_error());
        }
        check_storage(3 * large.len() + small.storage() + large.storage())?;
        let mut interior = Vec::with_capacity(small.len());
        let mut shell = Vec::with_capacity(large.len() - small.len());
        let mut regions = Vec::with_capacity(large.len());
        let cutoff: Window = small.grade.into();
        model.spend(large.len())?;
        for tensor in large.tensors() {
            let stem = tensor
                .internal
                .checked_sub(tensor.rank)
                .ok_or_else(map_error)?;
            if tensor.rank <= cutoff.rank && stem <= cutoff.stem {
                let matching = small.find(model, &tensor.letters)?.ok_or_else(map_error)?;
                if matching.ty != tensor.ty
                    || matching.dimension != tensor.dimension
                    || matching.offset != interior.len()
                {
                    return Err(map_error());
                }
                for i in 0..tensor.dimension {
                    regions.push(Region::Interior(interior.len()));
                    interior.push(tensor.offset + i);
                }
            } else {
                for i in 0..tensor.dimension {
                    regions.push(Region::Shell(shell.len()));
                    shell.push(tensor.offset + i);
                }
            }
        }
        if interior.len() != small.len() || regions.len() != large.len() {
            return Err(map_error());
        }
        Ok(Self {
            interior,
            shell,
            regions,
        })
    }

    fn storage(&self) -> usize {
        3 * self.regions.len()
    }

    fn restrict(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        check_support(model, support, self.regions.len())?;
        Ok(support
            .iter()
            .filter_map(|&i| match self.regions[i] {
                Region::Interior(j) => Some(j),
                Region::Shell(_) => None,
            })
            .collect())
    }

    fn zero_extend(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        check_support(model, support, self.interior.len())?;
        Ok(support.iter().map(|&i| self.interior[i]).collect())
    }

    fn shell_support(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        check_support(model, support, self.regions.len())?;
        support
            .iter()
            .map(|&i| match self.regions[i] {
                Region::Shell(j) => Ok(j),
                Region::Interior(_) => Err(Error::plain(
                    "singerRelHHClass requires support outside the smaller window",
                )),
            })
            .collect()
    }

    fn embed_shell(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        check_support(model, support, self.shell.len())?;
        Ok(support.iter().map(|&i| self.shell[i]).collect())
    }
}

pub(crate) struct Restriction {
    pub(crate) grade: Grade,
    embedding: Embedding,
    shell_differential: Option<Differential>,
}

impl Restriction {
    pub(crate) fn build(model: &mut Model, grade: Grade) -> Result<Self> {
        Grade::new(grade.small, grade.large, grade.shift, grade.arity)?;
        let small = model.singer_hoch_space(grade.smaller())?;
        let large = model.singer_hoch_space(grade.larger())?;
        let embedding = Embedding::build(model, &small, &large)?;
        if large.len() == 0 {
            return Ok(Self {
                grade,
                embedding,
                shell_differential: None,
            });
        }

        let next = grade.next()?;
        let small_next = model.singer_hoch_space(next.smaller())?;
        let large_next = model.singer_hoch_space(next.larger())?;
        let target = Embedding::build(model, &small_next, &large_next)?;
        let small_d = model.singer_hoch_differential(grade.smaller())?;
        let large_d = model.singer_hoch_differential(grade.larger())?;
        let shell_differential = Some(shell_differential(
            model, &embedding, &target, &small_d, &large_d,
        )?);
        Ok(Self {
            grade,
            embedding,
            shell_differential,
        })
    }

    pub(crate) fn storage(&self) -> usize {
        6 + self.embedding.storage()
            + self
                .shell_differential
                .as_ref()
                .map_or(0, Differential::storage)
    }

    pub(crate) fn restrict(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        self.embedding.restrict(model, support)
    }

    pub(crate) fn zero_extend(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        self.embedding.zero_extend(model, support)
    }

    pub(crate) fn shell_support(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        self.embedding.shell_support(model, support)
    }

    pub(crate) fn embed_shell(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        self.embedding.embed_shell(model, support)
    }

    pub(crate) fn shell_differential(&self) -> Option<&Differential> {
        self.shell_differential.as_ref()
    }
}

fn shell_differential(
    model: &mut Model,
    source: &Embedding,
    target: &Embedding,
    small: &Differential,
    large: &Differential,
) -> Result<Differential> {
    if small.columns().len() != source.interior.len()
        || small.target_len != target.interior.len()
        || large.columns().len() != source.regions.len()
        || large.target_len != target.regions.len()
    {
        return Err(map_error());
    }
    let mut storage = 3 * source.shell.len();
    let retained = source.storage() + target.storage();
    check_storage(retained + storage)?;
    let mut columns = Vec::with_capacity(source.shell.len());
    for (&region, column) in source.regions.iter().zip(large.columns()) {
        // Compare rho d_B with d_A rho on this actual B coordinate.
        model.spend(1 + column.len())?;
        check_storage(retained + storage + column.len())?;
        let mut interior = Vec::new();
        let mut shell = Vec::new();
        for &row in column {
            match target.regions[row] {
                Region::Interior(i) => interior.push(i),
                Region::Shell(i) => {
                    if matches!(region, Region::Shell(_)) {
                        shell.push(i);
                    }
                }
            }
        }
        let expected = match region {
            Region::Interior(i) => small.columns()[i].as_slice(),
            Region::Shell(_) => &[],
        };
        model.spend(expected.len())?;
        if interior != expected {
            return Err(Error::plain(
                "Singer Hochschild restriction failed the chain map identity",
            ));
        }
        if matches!(region, Region::Shell(_)) {
            storage += shell.len();
            columns.push(shell);
        }
    }
    Ok(Differential {
        source: large.source,
        target: large.target,
        columns,
        target_len: target.shell.len(),
        storage,
    })
}

pub(crate) struct Relative {
    map: Rc<Restriction>,
    quotient: QuotientBasis,
}

impl Relative {
    pub(crate) fn build(model: &mut Model, map: Rc<Restriction>) -> Result<Self> {
        let size = map.embedding.shell.len();
        if size == 0 {
            return Ok(Self {
                map,
                quotient: QuotientBasis::default(),
            });
        }
        let outgoing = map.shell_differential().ok_or_else(map_error)?;
        let mut boundaries = Basis::default();
        if map.grade.arity != 0 {
            let previous = model.singer_window_map(map.grade.previous()?)?;
            if let Some(incoming) = previous.shell_differential() {
                if incoming.target_len != size {
                    return Err(map_error());
                }
                let retained = map.storage() + previous.storage();
                for column in incoming.columns() {
                    if !outgoing.apply(model, column)?.is_empty() {
                        return Err(Error::plain(
                            "Singer relative Hochschild differential does not square to zero",
                        ));
                    }
                    insert(model, &mut boundaries, column.clone(), retained)?;
                }
            }
        }
        let quotient = QuotientBasis::build(model, boundaries, size, |model, index| {
            let column = &outgoing.columns()[index];
            model.spend(column.len())?;
            Ok(column.clone())
        })?;
        Ok(Self { map, quotient })
    }

    pub(crate) fn dimension(&self) -> usize {
        self.quotient.rank()
    }

    pub(crate) fn project(&self, model: &mut Model, cochain: &[usize]) -> Result<Vec<usize>> {
        let shell = self.map.shell_support(model, cochain)?;
        self.quotient
            .project(model, shell)?
            .ok_or_else(|| Error::plain("singerRelHHClass requires a relative Hochschild cocycle"))
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &[usize]) -> Result<Vec<usize>> {
        check_support(model, class, self.dimension())?;
        let shell = self.quotient.representative(model, class)?;
        self.map.embed_shell(model, &shell)
    }
}

pub(crate) fn restrict_class(
    model: &mut Model,
    grade: Grade,
    class: &[usize],
) -> Result<Vec<usize>> {
    let map = model.singer_window_map(grade)?;
    let source = model.singer_hoch_homology(grade.larger())?;
    let representative = source.representative(model, class)?;
    let restricted = map.restrict(model, &representative)?;
    model
        .singer_hoch_homology(grade.smaller())?
        .project(model, &restricted)
}

pub(crate) fn connect(model: &mut Model, grade: Grade, class: &[usize]) -> Result<Vec<usize>> {
    let map = model.singer_window_map(grade)?;
    let (_, _, differential) = start_lift(model, &map, class)?;
    model
        .singer_relative(grade.next()?)?
        .project(model, &differential)
}

pub(crate) fn extend_cochain(
    model: &mut Model,
    grade: Grade,
    class: &[usize],
) -> Result<Vec<usize>> {
    let map = model.singer_window_map(grade)?;
    let (representative, mut lift, differential) = start_lift(model, &map, class)?;
    if !differential.is_empty() {
        let target = model.singer_relative(grade.next()?)?;
        let obstruction = target.project(model, &differential)?;
        if !obstruction.is_empty() {
            return Err(Error::plain(format!(
                "Singer Hochschild extension has nonzero relative obstruction coordinates {obstruction:?}"
            )));
        }
        let shell = target.map.shell_support(model, &differential)?;
        let outgoing = map.shell_differential().ok_or_else(map_error)?;
        let correction = primitive(model, outgoing, &shell)?;
        let correction = map.embed_shell(model, &correction)?;
        check_storage(lift.len() + correction.len())?;
        lift = linear::xor(model, &lift, &correction)?;
    }
    if (!lift.is_empty()
        && !model
            .singer_hoch_differential(grade.larger())?
            .apply(model, &lift)?
            .is_empty())
        || map.restrict(model, &lift)? != representative
    {
        return Err(Error::plain(
            "Singer Hochschild extension failed closure or exact restriction",
        ));
    }
    Ok(lift)
}

fn start_lift(
    model: &mut Model,
    map: &Restriction,
    class: &[usize],
) -> Result<(Vec<usize>, Vec<usize>, Vec<usize>)> {
    let representative = model
        .singer_hoch_homology(map.grade.smaller())?
        .representative(model, class)?;
    let lift = map.zero_extend(model, &representative)?;
    let differential = if lift.is_empty() {
        Vec::new()
    } else {
        model
            .singer_hoch_differential(map.grade.larger())?
            .apply(model, &lift)?
    };
    Ok((representative, lift, differential))
}

#[derive(Debug, Eq, PartialEq)]
pub(crate) struct Data {
    pub(crate) small: usize,
    pub(crate) large: usize,
    pub(crate) relative_next: usize,
    pub(crate) restriction: usize,
    pub(crate) connecting: usize,
}

pub(crate) fn data(model: &mut Model, grade: Grade) -> Result<Data> {
    let small = model
        .singer_hoch_homology(grade.smaller())?
        .dimensions()
        .cohomology;
    let large = model
        .singer_hoch_homology(grade.larger())?
        .dimensions()
        .cohomology;
    let relative_next = model.singer_relative(grade.next()?)?.dimension();
    let mut restriction = Basis::default();
    for index in 0..large {
        let image = restrict_class(model, grade, &[index])?;
        insert(model, &mut restriction, image, 0)?;
    }
    let mut connecting = Basis::default();
    for index in 0..small {
        let image = connect(model, grade, &[index])?;
        insert(model, &mut connecting, image, restriction.cells())?;
    }
    for image in restriction.vectors() {
        if !connect(model, grade, image)?.is_empty() {
            return Err(exactness_error());
        }
    }
    if restriction.rank() + connecting.rank() != small {
        return Err(exactness_error());
    }
    Ok(Data {
        small,
        large,
        relative_next,
        restriction: restriction.rank(),
        connecting: connecting.rank(),
    })
}

fn insert(
    model: &mut Model,
    basis: &mut Basis,
    support: Vec<usize>,
    retained: usize,
) -> Result<()> {
    let cells = basis.cells() + retained;
    basis.insert_traced(model, support, Vec::new(), |_, column, _| {
        check_storage(cells + 1 + column.len())
    })?;
    Ok(())
}

fn map_error() -> Error {
    Error::plain("Singer Hochschild window coordinates are incompatible")
}

fn exactness_error() -> Error {
    Error::plain("Singer Hochschild restriction and connecting maps failed exactness")
}
