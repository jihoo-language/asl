use std::rc::Rc;

use super::super::super::pair;
use super::super::coherence::gauge::detector;
use super::{check_storage, check_support, cup, primitive, Cohomology, Grade};
use crate::error::{Error, Result};
use crate::linear::{self, Basis};
use crate::model::Model;

pub(crate) type Input<'a> = (Grade, &'a [usize]);

struct Layout {
    inputs: [Grade; 3],
    left: Grade,
    right: Grade,
    output: Grade,
}

impl Layout {
    fn new([x, y, z]: [Grade; 3]) -> Result<Self> {
        if [x, y, z].iter().any(|grade| grade.arity == 0) {
            return Err(Error::plain(
                "Singer Hochschild Massey product requires positive input arities",
            ));
        }
        if [y, z].iter().any(|g| (g.rank, g.stem) != (x.rank, x.stem)) {
            return Err(Error::plain(
                "Singer Hochschild Massey product requires a common Hochschild window",
            ));
        }
        let left = cup::grade(x, y)?.previous()?;
        let right = cup::grade(y, z)?.previous()?;
        let output = cup::grade(x, right)?;
        Ok(Self {
            inputs: [x, y, z],
            left,
            right,
            output,
        })
    }
}

pub(crate) fn grade(inputs: [Grade; 3]) -> Result<Grade> {
    Ok(Layout::new(inputs)?.output)
}

pub(crate) fn cochain(model: &mut Model, inputs: [Input<'_>; 3]) -> Result<Vec<usize>> {
    Ok(DefiningSystem::new(model, inputs)?.origin)
}

pub(crate) fn cohomology(model: &mut Model, inputs: [Input<'_>; 3]) -> Result<Vec<usize>> {
    let system = DefiningSystem::new(model, inputs)?;
    model
        .singer_hoch_homology(system.layout.output)?
        .project(model, &system.origin)
}

struct DefiningSystem {
    layout: Layout,
    a: Vec<usize>,
    c: Vec<usize>,
    origin: Vec<usize>,
}

impl DefiningSystem {
    fn new(model: &mut Model, inputs: [Input<'_>; 3]) -> Result<Self> {
        let layout = Layout::new(inputs.map(|(grade, _)| grade))?;
        let mut representatives = [Vec::new(), Vec::new(), Vec::new()];
        let mut retained = 0;
        for (slot, (grade, support)) in representatives.iter_mut().zip(inputs) {
            *slot = model
                .singer_hoch_homology(grade)?
                .representative(model, support)?;
            retained += slot.len();
            check_storage(retained)?;
        }
        let [a, b, c] = representatives;
        let [x, y, z] = layout.inputs;
        let ab = cup::cochain_with_retained(model, (x, &a), (y, &b), c.len())?;
        let u = filler(model, layout.left, &ab, "first", retained)?;
        drop(ab);
        let bc = cup::cochain_with_retained(model, (y, &b), (z, &c), a.len() + u.len())?;
        let v = filler(model, layout.right, &bc, "second", retained + u.len())?;
        drop(bc);
        drop(b);

        let mut system = Self {
            layout,
            a,
            c,
            origin: Vec::new(),
        };
        system.origin = system.cochain(model, &u, &v, 0)?;
        verify_closed(
            model,
            system.layout.output,
            &system.origin,
            system.a.len() + system.c.len() + u.len() + v.len(),
        )?;
        Ok(system)
    }

    fn cells(&self) -> usize {
        self.a.len() + self.c.len() + self.origin.len()
    }

    fn cochain(
        &self,
        model: &mut Model,
        left: &[usize],
        right: &[usize],
        retained: usize,
    ) -> Result<Vec<usize>> {
        let [x, _, z] = self.layout.inputs;
        let retained = retained + self.origin.len();
        let av = cup::cochain_with_retained(
            model,
            (x, &self.a),
            (self.layout.right, right),
            retained + left.len() + self.c.len(),
        )?;
        let uc = cup::cochain_with_retained(
            model,
            (self.layout.left, left),
            (z, &self.c),
            retained + self.a.len() + right.len() + av.len(),
        )?;
        add(
            model,
            &av,
            &uc,
            retained + self.a.len() + self.c.len() + left.len() + right.len(),
        )
    }
}

fn filler(
    model: &mut Model,
    grade: Grade,
    product: &[usize],
    position: &str,
    retained: usize,
) -> Result<Vec<usize>> {
    if product.is_empty() {
        return Ok(Vec::new());
    }
    let next = grade.next()?;
    let class = model.singer_hoch_homology(next)?.project(model, product)?;
    if !class.is_empty() {
        return Err(Error::plain(format!(
            "Singer Hochschild Massey {position} adjacent product is nonzero in {} with support {class:?}",
            display_grade("SingerHH", next)
        )));
    }
    let differential = model.singer_hoch_differential(grade)?;
    let result = primitive(model, &differential, product)?;
    check_storage(retained + product.len() + result.len())?;
    Ok(result)
}

fn verify_closed(
    model: &mut Model,
    grade: Grade,
    support: &[usize],
    retained: usize,
) -> Result<()> {
    if !support.is_empty() {
        let differential = model
            .singer_hoch_differential(grade)?
            .apply(model, support)?;
        check_storage(retained + support.len() + differential.len())?;
        if !differential.is_empty() {
            return Err(Error::plain(
                "Singer Hochschild Massey cochain is not closed",
            ));
        }
    }
    Ok(())
}

fn add(model: &mut Model, left: &[usize], right: &[usize], retained: usize) -> Result<Vec<usize>> {
    check_storage(retained + 2 * (left.len() + right.len()))?;
    linear::xor(model, left, right)
}

struct Locus {
    system: DefiningSystem,
    target: Rc<Cohomology>,
    origin: Vec<usize>,
    left_dimension: usize,
    span: Basis,
}

impl Locus {
    fn new(model: &mut Model, inputs: [Input<'_>; 3]) -> Result<Self> {
        let system = DefiningSystem::new(model, inputs)?;
        let target = model.singer_hoch_homology(system.layout.output)?;
        let origin = target.project(model, &system.origin)?;
        check_storage(system.cells() + origin.len())?;
        let mut locus = Self {
            system,
            target,
            origin,
            left_dimension: 0,
            span: Basis::default(),
        };
        if locus.target.dimensions().cohomology != 0 {
            locus.left_dimension = locus.build_columns(model, true, 0)?;
            locus.build_columns(model, false, locus.left_dimension)?;
        }
        Ok(locus)
    }

    fn cells(&self) -> usize {
        self.system.cells() + self.origin.len() + self.span.cells()
    }

    fn build_columns(&mut self, model: &mut Model, left: bool, offset: usize) -> Result<usize> {
        let [x, _, z] = self.system.layout.inputs;
        let (grade, factor) = if left {
            (self.system.layout.left, (z, self.system.c.as_slice()))
        } else {
            (self.system.layout.right, (x, self.system.a.as_slice()))
        };
        if factor.1.is_empty() {
            return Ok(0);
        }
        let group = model.singer_hoch_homology(grade)?;
        let dimension = group.dimensions().cohomology;
        model.spend(dimension)?;
        for index in 0..dimension {
            let cycle = group.representative(model, &[index])?;
            let variable = (grade, cycle.as_slice());
            let (a, b) = if left {
                (variable, factor)
            } else {
                (factor, variable)
            };
            let retained = self.cells() - factor.1.len();
            let product = cup::cochain_with_retained(model, a, b, retained)?;
            let image = self.target.project(model, &product)?;
            check_storage(self.cells() + cycle.len() + product.len() + image.len())?;
            let retained = self.cells();
            self.span
                .insert_traced(model, image, vec![offset + index], |_, image, witness| {
                    check_storage(retained + 1 + image.len() + witness.len())
                })?;
        }
        Ok(dimension)
    }

    fn difference(&self, model: &mut Model, candidate: Input<'_>) -> Result<Vec<usize>> {
        if candidate.0 != self.system.layout.output {
            return Err(Error::plain(
                "Singer Hochschild Massey candidate has the wrong bidegree",
            ));
        }
        check_support(model, candidate.1, self.target.dimensions().cohomology)?;
        add(
            model,
            candidate.1,
            &self.origin,
            self.cells() - self.origin.len(),
        )
    }

    fn choice(&self, model: &mut Model, candidate: Input<'_>) -> Result<Choice> {
        let difference = self.difference(model, candidate)?;
        let retained = self.cells() + difference.len();
        check_storage(retained + difference.len())?;
        let (residual, witness) =
            self.span
                .reduce_with_witness(model, difference.clone(), Vec::new())?;
        let retained = retained + residual.len() + witness.len();
        check_storage(retained)?;

        if let Some(&free) = residual.last() {
            let dual = detector(model, &self.span, free, retained)?;
            if !pair(model, &difference, &dual)? {
                return Err(Error::plain(
                    "Singer Hochschild Massey detector has zero pairing",
                ));
            }
            for row in self.span.vectors() {
                if pair(model, row, &dual)? {
                    return Err(Error::plain(
                        "Singer Hochschild Massey detector does not annihilate the indeterminacy",
                    ));
                }
            }
            return Ok(Choice::Detector(dual));
        }

        let split = witness.partition_point(|&index| index < self.left_dimension);
        let (left_indices, right_indices) = witness.split_at(split);
        check_storage(retained + right_indices.len())?;
        model.spend(right_indices.len())?;
        let right_indices: Vec<_> = right_indices
            .iter()
            .map(|i| i - self.left_dimension)
            .collect();
        let left = correction(model, self.system.layout.left, left_indices)?;
        let right = correction(model, self.system.layout.right, &right_indices)?;
        let retained = right_indices.len() + retained;
        verify_closed(
            model,
            left.grade,
            &left.support,
            retained + right.support.len(),
        )?;
        verify_closed(
            model,
            right.grade,
            &right.support,
            retained + left.support.len(),
        )?;
        let change = self.system.cochain(
            model,
            &left.support,
            &right.support,
            retained - self.system.cells(),
        )?;
        let retained = retained + left.support.len() + right.support.len();
        let lift = add(
            model,
            &self.system.origin,
            &change,
            retained - self.system.origin.len(),
        )?;
        drop(change);
        let represented = self.target.project(model, &lift)?;
        check_storage(retained + lift.len() + represented.len())?;
        model.spend(represented.len() + candidate.1.len())?;
        if represented != candidate.1 {
            return Err(Error::plain(
                "Singer Hochschild Massey corrections did not realize the candidate",
            ));
        }
        Ok(Choice::Correction { left, right, lift })
    }
}

pub(crate) fn contains(
    model: &mut Model,
    candidate: Input<'_>,
    inputs: [Input<'_>; 3],
) -> Result<bool> {
    let locus = Locus::new(model, inputs)?;
    let difference = locus.difference(model, candidate)?;
    Ok(locus.span.reduce(model, difference)?.is_empty())
}

pub(crate) fn choice(
    model: &mut Model,
    candidate: Input<'_>,
    inputs: [Input<'_>; 3],
) -> Result<Choice> {
    Locus::new(model, inputs)?.choice(model, candidate)
}

pub(crate) fn lift(
    model: &mut Model,
    candidate: Input<'_>,
    inputs: [Input<'_>; 3],
) -> Result<Vec<usize>> {
    match choice(model, candidate, inputs)? {
        Choice::Correction { lift, .. } => Ok(lift),
        Choice::Detector(_) => Err(Error::plain(
            "candidate lies outside the Singer Hochschild Massey product",
        )),
    }
}

pub(crate) enum Choice {
    Correction {
        left: Correction,
        right: Correction,
        lift: Vec<usize>,
    },
    Detector(Vec<usize>),
}

impl Choice {
    pub(crate) fn report(&self) -> String {
        match self {
            Self::Correction { left, right, .. } => format!(
                "left correction {} {:?}, right correction {} {:?}, verified = yes",
                display_grade("SingerHoch", left.grade),
                left.support,
                display_grade("SingerHoch", right.grade),
                right.support
            ),
            Self::Detector(dual) => format!("detector {dual:?}, pairing = 1"),
        }
    }
}

pub(crate) struct Correction {
    grade: Grade,
    support: Vec<usize>,
}

fn correction(model: &mut Model, grade: Grade, indices: &[usize]) -> Result<Correction> {
    let support = if indices.is_empty() {
        Vec::new()
    } else {
        model
            .singer_hoch_homology(grade)?
            .representative(model, indices)?
    };
    Ok(Correction { grade, support })
}

fn display_grade(name: &str, grade: Grade) -> String {
    let Grade {
        rank,
        stem,
        shift,
        arity,
    } = grade;
    format!("{name}({rank}, {stem}, {shift}, {arity})")
}
