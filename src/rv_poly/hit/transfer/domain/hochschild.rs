use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use super::{coherence, product, Grade as SingerGrade};
use crate::cobar::{self, Word};
use crate::complex::MAX_PIVOT_CELLS;
use crate::error::{Error, Result};
use crate::linear::{self, Basis, QuotientBasis};
use crate::model::{Model, TypeId};

pub(crate) mod cup;
pub(crate) mod massey;
pub(crate) mod page;
pub(crate) mod relative;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) rank: usize,
    pub(crate) stem: usize,
    pub(crate) shift: usize,
    pub(crate) arity: usize,
}

impl Grade {
    pub(crate) fn next(self) -> Result<Self> {
        let arity = self.arity.checked_add(1).ok_or_else(degree_error)?;
        Ok(Self { arity, ..self })
    }

    pub(crate) fn previous(self) -> Result<Self> {
        let arity = self.arity.checked_sub(1).ok_or_else(|| {
            Error::plain("singerHochPrimitive requires positive Hochschild arity")
        })?;
        Ok(Self { arity, ..self })
    }

    fn is_empty(self) -> bool {
        if self.arity == 0 {
            self.shift != 0
        } else {
            self.arity > self.rank || self.shift >= self.rank
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct Letter {
    pub(crate) rank: usize,
    pub(crate) stem: usize,
    pub(crate) index: usize,
}

impl Letter {
    fn grade(self) -> Result<SingerGrade> {
        SingerGrade::new(self.rank, self.stem)
    }
}

pub(crate) struct Tensor {
    pub(crate) letters: Box<[Letter]>,
    pub(crate) rank: usize,
    pub(crate) internal: usize,
    pub(crate) offset: usize,
    pub(crate) dimension: usize,
    ty: TypeId,
}

pub(crate) struct Space {
    pub(crate) grade: Grade,
    tensors: Vec<Tensor>,
    size: usize,
    storage: usize,
}

impl Space {
    pub(crate) fn build(model: &mut Model, grade: Grade) -> Result<Self> {
        let mut space = Self {
            grade,
            tensors: Vec::new(),
            size: 0,
            storage: 0,
        };
        if grade.is_empty() {
            return Ok(space);
        }
        if grade.arity == 0 {
            space.record(model, &[], 0, 0, 0)?;
            return Ok(space);
        }
        let rank = grade.rank - grade.arity + 1;
        if rank > usize::BITS as usize {
            return Err(Error::plain(
                "Singer Hochschild factor rank exceeds the Singer algebra rank limit",
            ));
        }
        grade
            .rank
            .checked_add(grade.stem)
            .ok_or_else(degree_error)?;
        check_storage(6usize.saturating_mul(grade.arity).saturating_add(3))?;
        let stems = grade.stem.checked_add(1).ok_or_else(degree_error)?;
        model.spend(rank.saturating_mul(stems))?;
        let mut alphabet = Vec::new();
        for rank in 1..=rank {
            for stem in 0..stems {
                let dimension = model
                    .singer_domain(SingerGrade::new(rank, stem)?)?
                    .dimension();
                check_storage(3 * (alphabet.len() + dimension))?;
                model.spend(dimension)?;
                alphabet.extend((0..dimension).map(|index| Letter { rank, stem, index }));
            }
        }
        space.enumerate(model, &alphabet)?;
        Ok(space)
    }

    pub(crate) fn len(&self) -> usize {
        self.size
    }

    pub(crate) fn storage(&self) -> usize {
        self.storage
    }

    pub(crate) fn tensors(&self) -> &[Tensor] {
        &self.tensors
    }

    pub(crate) fn coordinate(&self, index: usize) -> Option<(&Tensor, usize)> {
        if index >= self.size {
            return None;
        }
        let block = self
            .tensors
            .partition_point(|tensor| tensor.offset <= index)
            - 1;
        let tensor = &self.tensors[block];
        Some((tensor, index - tensor.offset))
    }

    fn enumerate(&mut self, model: &mut Model, alphabet: &[Letter]) -> Result<()> {
        // Each frame records the next letter and the remaining rank and stem.
        // The explicit stack keeps even long normalized tensors bounded.
        let retained = 3 * alphabet.len() + 6 * self.grade.arity + 3;
        check_storage(retained)?;
        let mut letters = Vec::with_capacity(self.grade.arity);
        let mut frames = Vec::with_capacity(self.grade.arity + 1);
        frames.push((0, self.grade.rank, self.grade.stem));
        while let Some((next, rank, stem)) = frames.last_mut() {
            model.spend(1)?;
            let remaining = self.grade.arity - letters.len();
            if remaining == 0 {
                self.record(
                    model,
                    &letters,
                    self.grade.rank - *rank,
                    self.grade.stem - *stem,
                    retained,
                )?;
            } else if let Some(&letter) = alphabet
                .get(*next)
                .filter(|letter| letter.rank <= *rank - (remaining - 1))
            {
                *next += 1;
                if letter.stem > *stem {
                    continue;
                }
                let child = (0, *rank - letter.rank, *stem - letter.stem);
                letters.push(letter);
                frames.push(child);
                continue;
            }
            frames.pop();
            letters.pop();
        }
        Ok(())
    }

    fn record(
        &mut self,
        model: &mut Model,
        letters: &[Letter],
        rank: usize,
        stem: usize,
        retained: usize,
    ) -> Result<()> {
        let Some(filtration) = rank.checked_sub(self.grade.shift) else {
            return Ok(());
        };
        if filtration == 0 && rank != 0 {
            return Ok(());
        }
        let internal = rank.checked_add(stem).ok_or_else(degree_error)?;
        let ty = model.ext_type(filtration, internal)?;
        let dimension = model.adams(ty)?.rank();
        if dimension == 0 {
            return Ok(());
        }
        let words = 7 + 3 * letters.len();
        check_storage(retained + self.storage + words + self.size + dimension)?;
        model.spend(words)?;
        self.tensors.push(Tensor {
            letters: letters.into(),
            rank,
            internal,
            offset: self.size,
            dimension,
            ty,
        });
        self.size += dimension;
        self.storage += words;
        Ok(())
    }

    fn find(&self, model: &mut Model, letters: &[Letter]) -> Result<Option<&Tensor>> {
        model.spend((1 + letters.len()) * (1 + self.tensors.len().max(1).ilog2() as usize))?;
        Ok(self
            .tensors
            .binary_search_by(|tensor| tensor.letters.as_ref().cmp(letters))
            .ok()
            .map(|i| &self.tensors[i]))
    }
}

pub(crate) struct Differential {
    pub(crate) source: Grade,
    pub(crate) target: Grade,
    columns: Vec<Vec<usize>>,
    target_len: usize,
    storage: usize,
}

impl Differential {
    pub(crate) fn build(model: &mut Model, source: &Space, target: &Space) -> Result<Self> {
        if source.grade.next()? != target.grade {
            return Err(Error::plain(
                "Singer Hochschild differential has incompatible spaces",
            ));
        }
        let mut build = Assembly::new(model, source, target)?;
        if source.len() != 0 && target.len() != 0 {
            for tensor in target.tensors() {
                let letters = tensor.letters.as_ref();
                let (first, tail) = letters.split_first().expect("positive target arity");
                let (last, head) = letters.split_last().expect("positive target arity");
                if let Some(argument) = source.find(model, tail)? {
                    build.outer(model, *first, argument, tensor, true)?;
                }
                for (i, pair) in letters.windows(2).enumerate() {
                    build.middle(model, source, tensor, i, pair[0], pair[1])?;
                }
                if let Some(argument) = source.find(model, head)? {
                    build.outer(model, *last, argument, tensor, false)?;
                }
            }
        }
        let columns: Vec<Vec<usize>> = build
            .columns
            .into_iter()
            .map(|column| column.into_iter().collect())
            .collect();
        let storage = 3 * columns.len() + columns.iter().map(Vec::len).sum::<usize>();
        Ok(Self {
            source: source.grade,
            target: target.grade,
            columns,
            target_len: target.len(),
            storage,
        })
    }

    pub(crate) fn columns(&self) -> &[Vec<usize>] {
        &self.columns
    }

    pub(crate) fn storage(&self) -> usize {
        self.storage
    }

    pub(crate) fn apply(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        check_support(model, support, self.columns.len())?;
        let mut output = Vec::new();
        for &i in support {
            let column = &self.columns[i];
            check_storage(output.len() + column.len())?;
            output = linear::xor(model, &output, column)?;
        }
        Ok(output)
    }
}

struct Assembly {
    columns: Vec<BTreeSet<usize>>,
    transfers: BTreeMap<Letter, Rc<[Word]>>,
    products: BTreeMap<(Letter, Letter), Rc<[usize]>>,
    cells: usize,
}

impl Assembly {
    fn new(model: &mut Model, source: &Space, target: &Space) -> Result<Self> {
        let cells = source.storage() + target.storage() + 4 * source.len();
        check_storage(cells)?;
        model.spend(source.len())?;
        Ok(Self {
            columns: vec![BTreeSet::new(); source.len()],
            transfers: BTreeMap::new(),
            products: BTreeMap::new(),
            cells,
        })
    }

    fn outer(
        &mut self,
        model: &mut Model,
        actor: Letter,
        argument: &Tensor,
        target: &Tensor,
        left: bool,
    ) -> Result<()> {
        let transfer = self.transfer(model, actor)?;
        if transfer.is_empty() {
            return Ok(());
        }
        let source = model.adams(argument.ty)?;
        let target_ext = model.adams(target.ty)?;
        for generator in 0..argument.dimension {
            let representative = source.representative(model, &[generator])?;
            let (a, b) = if left {
                (transfer.as_ref(), representative.as_slice())
            } else {
                (representative.as_slice(), transfer.as_ref())
            };
            let size = word_cells(a)
                .saturating_mul(b.len())
                .saturating_add(word_cells(b).saturating_mul(a.len()));
            check_storage(
                self.cells
                    .saturating_add(word_cells(&representative))
                    .saturating_add(size),
            )?;
            let concatenation = cobar::concat_temporary(model, a, b)?;
            for i in target_ext.project(model, &concatenation)? {
                self.toggle(model, argument.offset + generator, target.offset + i)?;
            }
        }
        Ok(())
    }

    fn middle(
        &mut self,
        model: &mut Model,
        source: &Space,
        target: &Tensor,
        position: usize,
        a: Letter,
        b: Letter,
    ) -> Result<()> {
        let grade = a.grade()?.product(b.grade()?)?;
        let product = self.product(model, a, b, grade)?;
        if product.is_empty() {
            return Ok(());
        }
        let letters = target.letters.as_ref();
        model.spend(letters.len())?;
        let mut merged = Vec::with_capacity(letters.len() - 1);
        merged.extend_from_slice(&letters[..position]);
        merged.push(Letter {
            rank: grade.rank,
            stem: grade.degree,
            index: 0,
        });
        merged.extend_from_slice(&letters[position + 2..]);
        for &index in product.iter() {
            merged[position].index = index;
            let argument = source.find(model, &merged)?.ok_or_else(|| {
                Error::plain("Singer Hochschild adjacent product lies outside its tensor space")
            })?;
            if argument.ty != target.ty {
                return Err(Error::plain(
                    "Singer Hochschild adjacent product changed the Ext bidegree",
                ));
            }
            for i in 0..argument.dimension {
                self.toggle(model, argument.offset + i, target.offset + i)?;
            }
        }
        Ok(())
    }

    fn transfer(&mut self, model: &mut Model, letter: Letter) -> Result<Rc<[Word]>> {
        if let Some(words) = self.transfers.get(&letter) {
            return Ok(words.clone());
        }
        let words = model
            .singer_domain(letter.grade()?)?
            .cobar(model, &[letter.index])?;
        self.cells += 5 + word_cells(&words);
        check_storage(self.cells)?;
        let words: Rc<[Word]> = words.into();
        self.transfers.insert(letter, words.clone());
        Ok(words)
    }

    fn product(
        &mut self,
        model: &mut Model,
        a: Letter,
        b: Letter,
        grade: SingerGrade,
    ) -> Result<Rc<[usize]>> {
        if let Some(product) = self.products.get(&(a, b)) {
            return Ok(product.clone());
        }
        let left = model.singer_domain(a.grade()?)?;
        let right = model.singer_domain(b.grade()?)?;
        let target = model.singer_domain(grade)?;
        let coordinates = product(model, (&left, &[a.index]), (&right, &[b.index]), &target)?;
        self.cells += 8 + coordinates.len();
        check_storage(self.cells)?;
        let result: Rc<[usize]> = coordinates.into();
        self.products.insert((a, b), result.clone());
        Ok(result)
    }

    fn toggle(&mut self, model: &mut Model, column: usize, row: usize) -> Result<()> {
        let support = &mut self.columns[column];
        model.spend(1 + support.len().max(1).ilog2() as usize)?;
        if support.remove(&row) {
            self.cells -= 1;
        } else {
            check_storage(self.cells + 1)?;
            self.cells += 1;
            support.insert(row);
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct Dimensions {
    pub(crate) cochains: usize,
    pub(crate) cycles: usize,
    pub(crate) boundaries: usize,
    pub(crate) cohomology: usize,
}

#[derive(Default)]
pub(crate) struct Cohomology {
    dimensions: Dimensions,
    quotient: QuotientBasis,
}

impl Cohomology {
    pub(crate) fn build(
        model: &mut Model,
        space: &Space,
        incoming: Option<&Differential>,
        outgoing: Option<&Differential>,
    ) -> Result<Self> {
        if space.len() == 0 {
            return Ok(Self::default());
        }
        let outgoing = outgoing
            .filter(|d| d.source == space.grade && d.columns.len() == space.len())
            .ok_or_else(matrix_error)?;
        let mut boundaries = Basis::default();
        if let Some(incoming) = incoming {
            if incoming.target != space.grade || incoming.target_len != space.len() {
                return Err(matrix_error());
            }
            for column in incoming.columns() {
                if !outgoing.apply(model, column)?.is_empty() {
                    return Err(Error::plain(
                        "Singer Hochschild differential does not square to zero",
                    ));
                }
                boundaries.insert(model, column.clone())?;
            }
        }
        let boundary_rank = boundaries.rank();
        let quotient = QuotientBasis::build(model, boundaries, space.len(), |model, i| {
            model.spend(outgoing.columns[i].len())?;
            Ok(outgoing.columns[i].clone())
        })?;
        let rank = quotient.rank();
        let dimensions = Dimensions {
            cochains: space.len(),
            cycles: rank + boundary_rank,
            boundaries: boundary_rank,
            cohomology: rank,
        };
        Ok(Self {
            dimensions,
            quotient,
        })
    }

    pub(crate) fn dimensions(&self) -> Dimensions {
        self.dimensions
    }

    pub(crate) fn project(&self, model: &mut Model, support: &[usize]) -> Result<Vec<usize>> {
        check_support(model, support, self.dimensions.cochains)?;
        self.quotient
            .project(model, support.to_vec())?
            .ok_or_else(|| Error::plain("singerHHClass requires a Hochschild cocycle"))
    }

    pub(crate) fn representative(
        &self,
        model: &mut Model,
        support: &[usize],
    ) -> Result<Vec<usize>> {
        check_support(model, support, self.dimensions.cohomology)?;
        self.quotient.representative(model, support)
    }
}

pub(crate) fn primitive(
    model: &mut Model,
    incoming: &Differential,
    support: &[usize],
) -> Result<Vec<usize>> {
    check_support(model, support, incoming.target_len)?;
    if support.is_empty() {
        return Ok(Vec::new());
    }
    let mut images = Basis::default();
    for (i, column) in incoming.columns().iter().enumerate() {
        images.insert_with_witness(model, column.clone(), vec![i])?;
    }
    let (remainder, antecedent) =
        images.reduce_with_witness(model, support.to_vec(), Vec::new())?;
    if !remainder.is_empty() {
        return Err(Error::plain(
            "singerHochPrimitive requires a Hochschild boundary",
        ));
    }
    if incoming.apply(model, &antecedent)? != support {
        return Err(Error::plain(
            "Singer Hochschild primitive failed its differential identity",
        ));
    }
    Ok(antecedent)
}

pub(crate) fn tertiary(
    model: &mut Model,
    space: &Space,
    differential: &Differential,
) -> Result<Vec<usize>> {
    if space.grade.shift != 1 || space.grade.arity != 3 || differential.source != space.grade {
        return Err(matrix_error());
    }
    let mut support = Vec::new();
    for tensor in space.tensors() {
        let [a, b, c] = tensor.letters.as_ref() else {
            return Err(matrix_error());
        };
        let words = coherence::associator(
            model,
            [
                (a.grade()?, &[a.index]),
                (b.grade()?, &[b.index]),
                (c.grade()?, &[c.index]),
            ],
        )?;
        if !words.is_empty() {
            let coordinates = model.adams(tensor.ty)?.project(model, &words)?;
            check_storage(space.storage() + support.len() + coordinates.len())?;
            support.extend(coordinates.into_iter().map(|i| tensor.offset + i));
        }
    }
    if !differential.apply(model, &support)?.is_empty() {
        return Err(Error::plain(
            "Singer tertiary Hochschild cochain is not closed in this window",
        ));
    }
    Ok(support)
}

fn check_support(model: &mut Model, support: &[usize], size: usize) -> Result<()> {
    model.spend(1 + support.len())?;
    if support.last().is_some_and(|&last| last >= size)
        || support.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err(Error::plain("invalid Singer Hochschild coordinates"));
    }
    Ok(())
}

fn word_cells(words: &[Word]) -> usize {
    words.iter().map(cobar::word_cells).sum()
}

fn check_storage(cells: usize) -> Result<()> {
    if cells > MAX_PIVOT_CELLS {
        return Err(Error::plain(
            "Singer Hochschild computation exceeds the workspace storage limit",
        ));
    }
    Ok(())
}

fn degree_error() -> Error {
    Error::plain("Singer Hochschild degree is out of range")
}

fn matrix_error() -> Error {
    Error::plain("Singer Hochschild computation has incompatible grades")
}
