//! Integral pages and differentials of a finite filtered twisted complex.

pub(crate) mod maps;

use std::rc::Rc;

use super::Filtration;
use crate::complex::MAX_PIVOT_CELLS;
use crate::elementary_cochains::twisted_complex::{check_storage, eab, Basis, Cochain};
use crate::error::{Error, Result};
use crate::integer_smith::{
    tracked::{Adjacent, Class, TrackedHomology},
    Vector,
};
use crate::model::{Model, MAX_SHOWN_BYTES};

const NAME: &str = "twisted filtration page";

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct Grade {
    pub(crate) name: Rc<str>,
    pub(crate) r: i128,
    pub(crate) p: i128,
    pub(crate) degree: usize,
    pub(crate) twist: usize,
}

impl Grade {
    pub(crate) fn new(
        name: Rc<str>,
        r: i128,
        p: i128,
        degree: usize,
        twist: usize,
    ) -> Result<Self> {
        if r <= 0 {
            return Err(Error::plain("twisted filtration pages start at E1"));
        }
        Ok(Self {
            name,
            r,
            p,
            degree,
            twist,
        })
    }

    pub(crate) fn differential(&self) -> Result<Self> {
        Ok(Self {
            p: self.p.checked_sub(self.r).ok_or_else(|| {
                Error::plain("twisted filtration differential column is out of range")
            })?,
            degree: next_degree(self.degree)?,
            ..self.clone()
        })
    }

    // Saturated cuts are only used to select existing unsigned levels. The
    // public differential grade above must retain the exact signed column.
    fn cutoff(&self) -> i128 {
        self.p.saturating_sub(self.r)
    }
}

fn next_degree(degree: usize) -> Result<usize> {
    degree
        .checked_add(1)
        .ok_or_else(|| Error::plain("twisted filtration page total degree is out of range"))
}

fn inconsistent(operation: &str) -> Error {
    Error::plain(format!("{NAME} failed to verify {operation}"))
}

#[derive(Clone, Copy)]
struct Band {
    above: i128,
    through: i128,
}

impl Band {
    fn through(through: i128) -> Self {
        Self {
            above: i128::MIN,
            through,
        }
    }

    fn includes(self, level: usize) -> bool {
        let level = level as i128;
        self.above < level && level <= self.through
    }
}

// Bases retain original summand indices, so every block can be evaluated
// by the same full signed differential, including its within-level terms.
fn basis(
    model: &mut Model,
    filtration: &Filtration,
    degree: usize,
    band: Band,
    retained: &mut usize,
    frame: usize,
) -> Result<Basis> {
    let count = filtration.slot_levels.len();
    *retained += 4 * count;
    check_storage(*retained)?;
    model.spend(1 + count)?;
    let mut result = Basis {
        components: Vec::with_capacity(count),
        ends: Vec::with_capacity(count),
    };
    let cost = 1 + filtration.twist.indices().len() + frame;
    let mut end = 0;
    for (slot, &(shift, _)) in filtration.twist.summands().iter().enumerate() {
        let base_degree = degree
            .checked_sub(shift)
            .filter(|_| band.includes(filtration.slot_levels[slot]));
        let terms = match base_degree {
            Some(q) => eab::basis(
                model,
                filtration.twist.indices().len(),
                q,
                (MAX_PIVOT_CELLS - *retained) / cost,
            )?,
            None => Vec::new(),
        };
        *retained += cost * terms.len();
        end += terms.len();
        result.components.push(terms);
        result.ends.push(end);
    }
    Ok(result)
}

fn singleton(basis: &Basis, index: usize) -> Result<Cochain> {
    let (slot, powers) = basis.term(index)?;
    Ok(Cochain::in_slot(slot, [(powers.clone(), 1)].into()))
}

fn d(
    model: &mut Model,
    filtration: &Filtration,
    degree: usize,
    twist: usize,
    input: &Cochain,
    retained: usize,
) -> Result<Cochain> {
    if input.slots.is_empty() {
        return Ok(Cochain::default());
    }
    filtration
        .twist
        .differential_retained(model, degree, twist, input, retained)
}

fn outgoing_column(
    model: &mut Model,
    filtration: &Filtration,
    window: CycleWindow,
    source: &Basis,
    forbidden: &Basis,
    index: usize,
    retained: usize,
) -> Result<Vector> {
    if forbidden.len() == 0 {
        return Ok(Vector::new());
    }
    let chain = singleton(source, index)?;
    let mut output = d(
        model,
        filtration,
        window.degree,
        window.twist,
        &chain,
        retained,
    )?;
    // Keep only the obstruction to lowering the filtration far enough.
    output
        .slots
        .retain(|(slot, _)| filtration.slot_levels[*slot] as i128 > window.target_cut);
    forbidden.coordinates(model, &output, retained)
}

#[derive(Clone, Copy)]
struct CycleWindow {
    degree: usize,
    twist: usize,
    source_cut: i128,
    target_cut: i128,
}

impl CycleWindow {
    fn numerator(grade: &Grade) -> Self {
        Self {
            degree: grade.degree,
            twist: grade.twist,
            source_cut: grade.p,
            target_cut: grade.cutoff(),
        }
    }

    fn forbidden(self) -> Band {
        Band {
            above: self.target_cut,
            through: self.source_cut,
        }
    }
}

struct Kernel {
    basis: Basis,
    smith: Option<TrackedHomology>,
}

impl Kernel {
    fn build(
        model: &mut Model,
        filtration: &Filtration,
        window: CycleWindow,
        retained: usize,
    ) -> Result<Self> {
        let width = filtration.twist.indices().len();
        let mut reservation = retained;
        let source = basis(
            model,
            filtration,
            window.degree,
            Band::through(window.source_cut),
            &mut reservation,
            21,
        )?;
        let blocked = window.forbidden();
        let forbidden = if source.len() == 0 || blocked.above == blocked.through {
            Basis::default()
        } else {
            basis(
                model,
                filtration,
                next_degree(window.degree)?,
                blocked,
                &mut reservation,
                3,
            )?
        };
        if forbidden.len() == 0 {
            return Ok(Self {
                basis: source,
                smith: None,
            });
        }
        let cells = source.cells(width) + forbidden.cells(width);
        let mut smith = TrackedHomology::build(
            model,
            [forbidden.len(), source.len(), 0],
            retained + cells,
            NAME,
            |model, _, index| {
                outgoing_column(
                    model,
                    filtration,
                    window,
                    &source,
                    &forbidden,
                    index,
                    retained + cells,
                )
            },
        )?;
        // The caller's workspace and the forbidden-band basis were
        // included during reduction. Only this kernel and its source remain.
        smith.cells -= retained + forbidden.cells(width);
        Ok(Self {
            basis: source,
            smith: Some(smith),
        })
    }

    fn rank(&self) -> usize {
        self.smith
            .as_ref()
            .map_or(self.basis.len(), TrackedHomology::free_rank)
    }

    fn cells(&self, width: usize) -> usize {
        self.smith
            .as_ref()
            .map_or_else(|| self.basis.cells(width), |smith| smith.cells)
    }

    fn column(
        &self,
        model: &mut Model,
        index: usize,
        retained: usize,
        width: usize,
    ) -> Result<Cochain> {
        match &self.smith {
            Some(smith) => {
                check_storage(retained + 18 * self.basis.len())?;
                let class = Class {
                    free: [(index, 1)].into(),
                    torsion: Vector::new(),
                };
                let vector = smith.representative(model, &class)?;
                self.basis.cochain(model, &vector, retained, width)
            }
            None => singleton(&self.basis, index),
        }
    }
}

struct Relations {
    lower: Kernel,
    upper: Option<Kernel>,
}

impl Relations {
    fn build(
        model: &mut Model,
        filtration: &Filtration,
        grade: &Grade,
        retained: usize,
    ) -> Result<Self> {
        let width = filtration.twist.indices().len();
        let numerator = CycleWindow::numerator(grade);
        let lower = Kernel::build(
            model,
            filtration,
            CycleWindow {
                source_cut: grade.p.saturating_sub(1),
                ..numerator
            },
            retained,
        )?;
        let upper = if let Some(degree) = grade.degree.checked_sub(1) {
            Some(Kernel::build(
                model,
                filtration,
                CycleWindow {
                    degree,
                    source_cut: grade.p.saturating_add(grade.r - 1),
                    target_cut: grade.p,
                    ..numerator
                },
                retained + lower.cells(width),
            )?)
        } else {
            None
        };
        Ok(Self { lower, upper })
    }

    fn rank(&self) -> usize {
        self.lower.rank() + self.upper.as_ref().map_or(0, Kernel::rank)
    }

    fn cells(&self, width: usize) -> usize {
        self.lower.cells(width) + self.upper.as_ref().map_or(0, |upper| upper.cells(width))
    }

    fn column(
        &self,
        model: &mut Model,
        filtration: &Filtration,
        grade: &Grade,
        index: usize,
        retained: usize,
    ) -> Result<Cochain> {
        let width = filtration.twist.indices().len();
        if let Some(index) = index.checked_sub(self.lower.rank()) {
            let upper = self
                .upper
                .as_ref()
                .ok_or_else(|| inconsistent("upper boundary index"))?;
            let chain = upper.column(model, index, retained, width)?;
            let degree = grade
                .degree
                .checked_sub(1)
                .ok_or_else(|| inconsistent("upper boundary degree"))?;
            d(model, filtration, degree, grade.twist, &chain, retained)
        } else {
            self.lower.column(model, index, retained, width)
        }
    }
}

pub(crate) struct Page {
    filtration: Rc<Filtration>,
    grade: Grade,
    current: Basis,
    smith: Option<TrackedHomology>,
}

impl Page {
    pub(crate) fn build(
        model: &mut Model,
        filtration: Rc<Filtration>,
        grade: Grade,
    ) -> Result<Self> {
        Self::build_with_retained(model, filtration, grade, 0)
    }

    fn build_with_retained(
        model: &mut Model,
        filtration: Rc<Filtration>,
        grade: Grade,
        retained: usize,
    ) -> Result<Self> {
        filtration.check_twist(grade.twist)?;
        if grade.r <= 0 {
            return Err(Error::plain("twisted filtration pages start at E1"));
        }
        // If this column contributes no degree-n cochains then
        // F_p C^n=F_(p-1) C^n and the lower relation contains all cycles.
        let width = filtration.twist.indices().len();
        model.spend(1 + filtration.slot_levels.len())?;
        let active_column = filtration
            .slot_levels
            .iter()
            .zip(filtration.twist.summands())
            .any(|(&level, &(shift, _))| {
                level as i128 == grade.p
                    && (shift == grade.degree || (width != 0 && shift < grade.degree))
            });
        if !active_column {
            check_storage(retained + filtration.cells())?;
            return Ok(Self {
                filtration,
                grade,
                current: Basis::default(),
                smith: None,
            });
        }
        let following = next_degree(grade.degree)?;
        let base = retained + filtration.cells() + filtration.twist.cells();
        let mut reservation = base;
        let current = basis(
            model,
            &filtration,
            grade.degree,
            Band::through(grade.p),
            &mut reservation,
            21,
        )?;
        let window = CycleWindow::numerator(&grade);
        let forbidden = basis(
            model,
            &filtration,
            following,
            window.forbidden(),
            &mut reservation,
            3,
        )?;
        let live = base + current.cells(width);
        let forbidden_cells = forbidden.cells(width);
        let relations = Relations::build(model, &filtration, &grade, live + forbidden_cells)?;
        let temporary = forbidden_cells + relations.cells(width);
        let workspace = live + temporary;
        let mut smith = TrackedHomology::build(
            model,
            [forbidden.len(), current.len(), relations.rank()],
            workspace,
            NAME,
            |model, side, index| match side {
                Adjacent::Outgoing => outgoing_column(
                    model,
                    &filtration,
                    window,
                    &current,
                    &forbidden,
                    index,
                    workspace,
                ),
                Adjacent::Incoming => {
                    // Smith reduction checks that every denominator generator
                    // has integral coordinates in the numerator kernel.
                    let chain = relations.column(model, &filtration, &grade, index, workspace)?;
                    current.coordinates(model, &chain, workspace)
                }
            },
        )?;
        smith.cells -= temporary + retained;
        Ok(Self {
            filtration,
            grade,
            current,
            smith: Some(smith),
        })
    }

    pub(crate) fn cells(&self) -> usize {
        self.smith
            .as_ref()
            .map_or(self.filtration.cells(), |smith| smith.cells)
    }

    pub(crate) fn free_rank(&self) -> usize {
        self.smith.as_ref().map_or(0, TrackedHomology::free_rank)
    }

    pub(crate) fn torsion(&self) -> &[i128] {
        self.smith.as_ref().map_or(&[], TrackedHomology::torsion)
    }

    pub(crate) fn summary(&self) -> Result<String> {
        if 128 + 42 * self.torsion().len() > MAX_SHOWN_BYTES {
            return Err(Error::plain(format!(
                "{NAME} report exceeds the output limit"
            )));
        }
        Ok(format!(
            "free rank {}, torsion {:?}",
            self.free_rank(),
            self.torsion()
        ))
    }

    pub(crate) fn generator(&self, index: usize) -> Result<Class> {
        self.smith.as_ref().map_or_else(
            || {
                Err(Error::plain(format!(
                    "{NAME} generator {index} is outside 0..0"
                )))
            },
            |smith| smith.generator(index),
        )
    }

    pub(crate) fn cardinality(&self) -> Option<usize> {
        if self.free_rank() != 0 {
            None
        } else {
            Some(self.smith.as_ref().map_or(1, TrackedHomology::cardinality))
        }
    }

    pub(crate) fn indexed_class(&self, model: &mut Model, index: usize) -> Result<Class> {
        match &self.smith {
            Some(smith) => smith.indexed_class(model, index),
            None if index == 0 => Ok(Class::default()),
            None => Err(Error::plain(format!("{NAME} class index is out of range"))),
        }
    }

    pub(crate) fn add_classes(
        &self,
        model: &mut Model,
        left: &Class,
        right: &Class,
    ) -> Result<Class> {
        match &self.smith {
            Some(smith) => smith.add_classes(model, left, right),
            None => Ok(Class::default()),
        }
    }

    pub(crate) fn negate_class(&self, model: &mut Model, class: &Class) -> Result<Class> {
        match &self.smith {
            Some(smith) => smith.negate_class(model, class),
            None => Ok(Class::default()),
        }
    }

    fn verify_filtration(&self, chain: &Cochain, cutoff: i128, message: &str) -> Result<()> {
        for (slot, _) in &chain.slots {
            if !self
                .filtration
                .slot_levels
                .get(*slot)
                .is_some_and(|&level| level as i128 <= cutoff)
            {
                return Err(Error::plain(format!("{NAME} {message}")));
            }
        }
        Ok(())
    }

    fn image(&self, model: &mut Model, chain: &Cochain, retained: usize) -> Result<Cochain> {
        self.verify_filtration(chain, self.grade.p, "input lies above its column")?;
        let image = d(
            model,
            &self.filtration,
            self.grade.degree,
            self.grade.twist,
            chain,
            self.cells() + retained,
        )?;
        self.verify_filtration(
            &image,
            self.grade.cutoff(),
            "class requires a cycle to this page",
        )?;
        Ok(image)
    }

    pub(crate) fn project(&self, model: &mut Model, chain: &Cochain) -> Result<Class> {
        if let Some(smith) = &self.smith {
            self.verify_filtration(chain, self.grade.p, "input lies above its column")?;
            let vector = self.current.coordinates(model, chain, self.cells())?;
            smith.project(model, &vector)
        } else {
            self.image(model, chain, 0)?;
            Ok(Class::default())
        }
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Cochain> {
        let chain = if let Some(smith) = &self.smith {
            let vector = smith.representative(model, class)?;
            self.current.cochain(
                model,
                &vector,
                self.cells(),
                self.filtration.twist.indices().len(),
            )?
        } else {
            Cochain::default()
        };
        if self.project(model, &chain)? != *class {
            return Err(inconsistent("class representative"));
        }
        Ok(chain)
    }

    fn differential_chains(
        &self,
        model: &mut Model,
        target: &Self,
        class: &Class,
    ) -> Result<(Cochain, Cochain)> {
        if !Rc::ptr_eq(&self.filtration, &target.filtration)
            || self.grade.differential()? != target.grade
        {
            return Err(inconsistent("differential target"));
        }
        let chain = self.representative(model, class)?;
        let retained = target.cells() + chain.cells();
        check_storage(self.cells() + retained)?;
        let image = self.image(model, &chain, retained)?;
        // A change by Z_(r-1)(p-1,n) maps to the target's upper
        // relation, from the identical lattice. A change by an upper
        // relation maps to zero because it is already a differential.
        let square = d(
            model,
            &self.filtration,
            target.grade.degree,
            target.grade.twist,
            &image,
            self.cells() + retained,
        )?;
        if square != Cochain::default() {
            return Err(inconsistent("differential squared"));
        }
        Ok((chain, image))
    }

    pub(crate) fn differential(
        &self,
        model: &mut Model,
        target: &Self,
        class: &Class,
    ) -> Result<Class> {
        let (_, image) = self.differential_chains(model, target, class)?;
        target.project(model, &image)
    }

    pub(crate) fn witness(
        &self,
        model: &mut Model,
        target: &Self,
        class: &Class,
    ) -> Result<String> {
        let (chain, image) = self.differential_chains(model, target, class)?;
        let image_class = target.project(model, &image)?;
        let target_chain = target.representative(model, &image_class)?;

        // The residues agree exactly in the tracked integral quotient.
        // This checks membership of the difference in the whole denominator,
        // including its finite-index sublattices.
        if target.project(model, &target_chain)? != image_class {
            return Err(inconsistent("target representative"));
        }
        let terms = |value: &Cochain| {
            value
                .slots
                .iter()
                .map(|(_, support)| {
                    28 + support
                        .iter()
                        .map(|(powers, _)| 50 + 22 * powers.len())
                        .sum::<usize>()
                })
                .sum::<usize>()
        };
        if 180 + terms(&chain) + terms(&image) + terms(&target_chain) > MAX_SHOWN_BYTES {
            return Err(Error::plain(format!(
                "{NAME} witness exceeds the output limit"
            )));
        }
        Ok(format!(
            "representative {:?}, D {:?}, target representative {:?}, denominator comparison verified",
            chain.slots, image.slots, target_chain.slots,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::twisted_complex::{Entry, Twist};
    use crate::q_koszul::Indices;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn page(
        model: &mut Model,
        filtration: &Rc<Filtration>,
        r: i128,
        p: i128,
        degree: usize,
        alpha: usize,
    ) -> Page {
        model.reset_work();
        ok(Page::build(
            model,
            filtration.clone(),
            ok(Grade::new("F".into(), r, p, degree, alpha)),
        ))
    }

    fn mixed(model: &mut Model, summit: usize) -> Rc<Filtration> {
        let indices: Indices = [].into();
        let grade = ok(eab::Grade::new(indices.clone(), 0, 0));
        let entries = [(1, 6), (2, 2)]
            .into_iter()
            .map(|(column, coefficient)| Entry {
                row: 0,
                column,
                grade: grade.clone(),
                cochain: ok(eab::literal(model, &grade, vec![], coefficient)),
            })
            .collect();
        let twist = Rc::new(ok(Twist::new(
            model,
            indices,
            vec![(1, 0), (0, 0), (0, 0)],
            entries,
        )));
        Rc::new(ok(Filtration::new(model, twist, vec![0, 1, summit])))
    }

    #[test]
    fn signed_integral_pages_detect_order_three_and_filter_gaps() {
        let mut model = Model::new();
        for summit in [2, 3] {
            let fixture = mixed(&mut model, summit as usize);
            let first = page(&mut model, &fixture, 1, 1, 0, 0);
            let first_target = page(&mut model, &fixture, 1, 0, 1, 0);
            let image = ok(first.differential(&mut model, &first_target, &ok(first.generator(0))));
            assert_eq!(image.free[&0].abs(), 6);
            let top = Cochain::in_slot(2, [(vec![].into(), 1)].into());
            for r in 1..summit {
                let source = page(&mut model, &fixture, r, summit, 0, 0);
                let target = page(&mut model, &fixture, r, summit - r, 1, 0);
                assert_eq!(
                    ok(source.differential(&mut model, &target, &ok(source.generator(0)))),
                    Class::default()
                );
            }
            let source = page(&mut model, &fixture, summit, summit, 0, 0);
            let target = page(&mut model, &fixture, summit, 0, 1, 0);
            assert_eq!(target.torsion(), &[6]);
            assert_eq!(target.cardinality(), Some(6));
            let image = ok(source.differential(&mut model, &target, &ok(source.generator(0))));
            assert!([2, 4].contains(&image.torsion[&0]));
            let twice = ok(target.add_classes(&mut model, &image, &image));
            assert_ne!(twice, Class::default());
            assert_eq!(
                ok(target.add_classes(&mut model, &twice, &image)),
                Class::default()
            );
            assert_eq!(
                ok(target.indexed_class(&mut model, image.torsion[&0] as usize)),
                image
            );
            let next_target = page(&mut model, &fixture, summit + 1, 0, 1, 0);
            assert_eq!(next_target.torsion(), &[2]);
            let survivor = page(&mut model, &fixture, summit + 1, summit, 0, 0);
            assert!(survivor.project(&mut model, &top).is_err());
            let representative =
                ok(survivor.representative(&mut model, &ok(survivor.generator(0))));
            assert_eq!(representative.component(2)[0].1.abs(), 3);
            assert_eq!(
                ok(fixture
                    .twist
                    .differential(&mut model, 0, 0, &representative)),
                Cochain::default()
            );

            // The actual cochains differing by the lower generator agree in
            // E_r, and their differentials agree after target projection.
            let shifted = ok(top.add(
                &mut model,
                &Cochain::in_slot(1, [(vec![].into(), 1)].into()),
            ));
            assert_eq!(
                ok(source.project(&mut model, &top)),
                ok(source.project(&mut model, &shifted))
            );
            let shift_image = ok(source.image(&mut model, &shifted, 0));
            let top_image = ok(source.image(&mut model, &top, 0));
            assert_ne!(shift_image, top_image);
            assert_eq!(
                ok(target.project(&mut model, &shift_image)),
                ok(target.project(&mut model, &top_image))
            );
        }
    }

    #[test]
    fn euler_cube_exhibits_three_nonzero_higher_differentials() {
        let mut model = Model::new();
        let indices: Indices = [0, 1, 2].into();
        let summands = (0..8).map(|eta| (0, eta)).collect();
        let mut entries = Vec::new();
        for mask in [1, 2, 4] {
            let (grade, term) = ok(eab::euler::compute(
                &mut model,
                indices.clone(),
                &[mask],
                false,
            ));
            for column in 0..8 {
                if column & mask != 0 {
                    entries.push(Entry {
                        row: column ^ mask,
                        column,
                        grade: grade.clone(),
                        cochain: term.clone(),
                    });
                }
            }
        }
        let twist = Rc::new(ok(Twist::new(&mut model, indices, summands, entries)));
        let levels = (0u32..8).map(|mask| mask.count_ones() as usize).collect();
        let fixture = Rc::new(ok(Filtration::new(&mut model, twist, levels)));
        for r in 1..=4 {
            let source = page(&mut model, &fixture, r, 3, 0, 7);
            assert_eq!((source.free_rank(), source.torsion()), (1, &[][..]));
            let class = ok(source.generator(0));
            let representative = ok(source.representative(&mut model, &class));
            assert_eq!(representative.component(7)[0].1.abs(), 1i128 << (r - 1));
            let target = page(&mut model, &fixture, r, 3 - r, 1, 7);
            let image = ok(source.differential(&mut model, &target, &class));
            let torsion: &[i128] = match r {
                1 => &[2, 2, 2],
                2 | 3 => &[2],
                _ => &[],
            };
            assert_eq!(target.torsion(), torsion);
            assert_eq!(image.torsion.len(), target.torsion().len());
            let further = page(&mut model, &fixture, r, 3 - 2 * r, 2, 7);
            assert_eq!(
                ok(target.differential(&mut model, &further, &image)),
                Class::default()
            );
        }
    }

    #[test]
    fn extreme_and_empty_columns_are_typed_without_iterating_levels() {
        let mut model = Model::new();
        let fixture = mixed(&mut model, usize::MAX);
        let enormous = page(
            &mut model,
            &fixture,
            usize::MAX as i128,
            usize::MAX as i128,
            0,
            0,
        );
        let bottom = page(&mut model, &fixture, usize::MAX as i128, 0, 1, 0);
        assert_eq!(bottom.torsion(), &[6]);
        let image = ok(enormous.differential(&mut model, &bottom, &ok(enormous.generator(0))));
        assert!([2, 4].contains(&image.torsion[&0]));
        let stable = page(&mut model, &fixture, (usize::MAX as i128) + 1, 0, 1, 0);
        assert_eq!(stable.torsion(), &[2]);
        let shifted = Rc::new(ok(Filtration::new(
            &mut model,
            fixture.twist.clone(),
            vec![5, 6, usize::MAX],
        )));
        let farther = page(&mut model, &shifted, i128::MAX, 5, 1, 0);
        assert_eq!(farther.torsion(), &[2]);
        for p in [i128::MIN, -1, 2, i128::MAX] {
            let absent = page(&mut model, &fixture, usize::MAX as i128, p, 0, 0);
            assert_eq!(absent.cardinality(), Some(1));
            assert!(absent.generator(0).is_err());
            assert_eq!(
                ok(absent.project(&mut model, &Cochain::default())),
                Class::default()
            );
        }
        assert!(Grade::new("F".into(), 0, 0, 0, 0).is_err());
        assert!(ok(Grade::new("F".into(), 1, i128::MIN, 0, 0))
            .differential()
            .is_err());
        assert!(ok(Grade::new("F".into(), 1, 0, usize::MAX, 0))
            .differential()
            .is_err());
    }
}
