//! Secondary Gysin obstructions and verified lifts of the mixed corner.

use std::collections::BTreeSet;
use std::rc::Rc;

use super::super::super::{self as eab, check_storage, cohomology, degree_error, Sum, Support};
use super::{Cochain, Grade, Group, Pair, MIXED};
use crate::error::{Error, Result};
use crate::linear;
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_qp_quad::Wide;

const NAME: &str = "elementary abelian secondary Gysin transgression";
const SIDES: [usize; 2] = [1, 2];

#[derive(Clone, Copy)]
struct Layout {
    degree: usize,
    twist: usize,
}

impl Layout {
    fn from_source(pair: &Pair, source: &eab::Grade) -> Result<Self> {
        check_base(pair, source)?;
        let [e, f, p] = &pair.grades;
        let degree = source
            .degree
            .checked_add(e.degree - 1)
            .and_then(|q| q.checked_add(f.degree - 1))
            .filter(|&q| q != usize::MAX)
            .ok_or_else(degree_error)?;
        Ok(Self {
            degree,
            twist: source.twist ^ p.twist,
        })
    }

    fn from_target(pair: &Pair, target: &eab::Grade) -> Result<Self> {
        check_base(pair, target)?;
        let degree = target.degree.checked_sub(1).ok_or_else(|| {
            Error::plain(format!(
                "{NAME} quotient requires a positive cohomology degree"
            ))
        })?;
        if degree < pair.grades[2].degree - 1 {
            return Err(Error::plain(format!(
                "{NAME} quotient has negative mixed degree"
            )));
        }
        Ok(Self {
            degree,
            twist: target.twist,
        })
    }

    fn target(self, pair: &Pair) -> eab::Grade {
        eab::Grade {
            indices: pair.grades[0].indices.clone(),
            degree: self.degree + 1,
            twist: self.twist,
        }
    }

    fn differential(
        self,
        model: &mut Model,
        pair: &Pair,
        value: &Cochain,
        retained: usize,
    ) -> Result<Cochain> {
        pair.differential_retained(model, self.degree, self.twist, value, retained)
    }
}

fn check_base(pair: &Pair, grade: &eab::Grade) -> Result<()> {
    if grade.indices != pair.grades[0].indices {
        return Err(Error::plain(format!(
            "{NAME} requires the variable labels of the declared pair"
        )));
    }
    pair.check_twist(grade.twist)
}

pub(crate) fn lift_grade(pair: &Pair, name: Rc<str>, source: &eab::Grade) -> Result<Grade> {
    let Layout { degree, twist } = Layout::from_source(pair, source)?;
    Ok(Grade {
        pair: name,
        degree,
        twist,
    })
}

pub(crate) fn obstruction_grade(pair: &Pair, source: &eab::Grade) -> Result<eab::Grade> {
    Ok(Layout::from_source(pair, source)?.target(pair))
}

pub(crate) fn quotient_grade(pair: &Pair, target: &eab::Grade) -> Result<()> {
    Layout::from_target(pair, target).map(|_| ())
}

pub(crate) struct Analysis {
    layout: Layout,
    outcome: Outcome,
}

enum Outcome {
    Primary([cohomology::Class; 2]),
    Secondary(Secondary),
}

struct Secondary {
    draft: Cochain,
    representative: Support,
    coordinates: Vec<usize>,
    remainder: Vec<usize>,
    rank: usize,
    dimension: usize,
    certificate: Certificate,
}

enum Certificate {
    Excluded(Vec<usize>),
    Lift {
        cochain: Cochain,
        adjustments: Vec<(usize, usize)>,
    },
}

pub(crate) fn analyze(
    model: &mut Model,
    pair: &Pair,
    source: &eab::Grade,
    class: &cohomology::Class,
) -> Result<Analysis> {
    let layout = Layout::from_source(pair, source)?;
    let external = pair.cells() + cohomology::class_cells(class);
    let mixed = cohomology::Group::build_with_retained(model, source, external)?
        .representative(model, class)?;
    let mut draft = Cochain::in_slot(MIXED, mixed);
    let unfilled = layout.differential(model, pair, &draft, 0)?;
    if !unfilled.slots[MIXED].is_empty() {
        return Err(invalid("the mixed representative is not closed"));
    }
    let grades = pair.components(layout.degree + 1, layout.twist);
    let lower = SIDES.map(|slot| grades[slot].as_ref().unwrap());
    let mut frames = [None, None];
    let mut primary = std::array::from_fn(|_| cohomology::Class::default());
    let mut retained = external + draft.cells() + unfilled.cells();
    for (side, slot) in SIDES.into_iter().enumerate() {
        let terms = &unfilled.slots[slot];
        if !terms.is_empty() {
            let group = cohomology::Group::build_with_retained(model, lower[side], retained)?;
            primary[side] = group.project(model, terms)?;
            retained = group.storage() + cohomology::class_cells(&primary[side]);
            frames[side] = Some(group);
        }
    }
    if primary
        .iter()
        .any(|class| *class != cohomology::Class::default())
    {
        return Ok(Analysis {
            layout,
            outcome: Outcome::Primary(primary),
        });
    }
    // Dispose of the frames in reverse order, matching their retained workspace.
    for (side, slot) in SIDES.into_iter().enumerate().rev() {
        if let Some(group) = frames[side].take() {
            check_storage(group.storage() + eab::cells(&draft.slots[2]))?;
            let primitive = group.primitive(model, &unfilled.slots[slot])?;
            // Cancel the mixed column using the inverse signed side differential.
            draft.slots[slot] = if pair.odd(side) {
                eab::negate(model, &primitive)?
            } else {
                primitive
            };
        }
    }
    drop(unfilled);
    let representative = residual(model, pair, layout, &draft, 0)?;
    let target_grade = layout.target(pair);
    let retained = external + draft.cells() + eab::cells(&representative);
    let target = cohomology::Group::build_with_retained(model, &target_grade, retained)?;
    let dimension = target_dimension(&target)?;
    let projected = target.project(model, &representative)?;
    let coordinates = binary_coordinates(model, &projected, dimension)?;
    drop(projected);
    let retained = target.storage() + coordinates.len();
    let indeterminacy = Indeterminacy::build(model, pair, layout, &target, dimension, retained)?;
    let (remainder, chosen) =
        indeterminacy
            .span
            .reduce_with_witness(model, coordinates.clone(), Vec::new())?;
    let live = retained + indeterminacy.cells() + remainder.len() + chosen.len();
    check_storage(live)?;
    let certificate = if remainder.is_empty() {
        let adjustments: Vec<_> = chosen
            .iter()
            .map(|&index| indeterminacy.source(index))
            .collect();
        let cochain = finish_lift(model, pair, layout, &target, &draft, &adjustments, live)?;
        Certificate::Lift {
            cochain,
            adjustments,
        }
    } else {
        let detector = indeterminacy.detector(model, &coordinates, &remainder, live)?;
        Certificate::Excluded(detector)
    };
    let rank = indeterminacy.span.rank();
    Ok(Analysis {
        layout,
        outcome: Outcome::Secondary(Secondary {
            draft,
            representative,
            coordinates,
            remainder,
            rank,
            dimension,
            certificate,
        }),
    })
}

fn residual(
    model: &mut Model,
    pair: &Pair,
    layout: Layout,
    draft: &Cochain,
    retained: usize,
) -> Result<Support> {
    let [base, b, c, mixed] = layout.differential(model, pair, draft, retained)?.slots;
    if !(b.is_empty() && c.is_empty() && mixed.is_empty()) {
        return Err(invalid(
            "the lower primitives did not cancel the two primary columns",
        ));
    }
    Ok(base)
}

fn finish_lift(
    model: &mut Model,
    pair: &Pair,
    layout: Layout,
    target: &cohomology::Group,
    draft: &Cochain,
    adjustments: &[(usize, usize)],
    retained: usize,
) -> Result<Cochain> {
    let mut lift = draft.clone();
    let grades = pair.components(layout.degree, layout.twist);
    for slot in SIDES {
        let choices = adjustments.iter().filter(|&&(side, _)| side == slot);
        if choices.clone().next().is_none() {
            continue;
        }
        let group = cohomology::Group::build_with_retained(
            model,
            grades[slot].as_ref().unwrap(),
            retained + lift.cells(),
        )?;
        let mut sum = Sum::<10>::new(group.storage())?;
        insert_terms(model, &mut sum, &lift.slots[slot])?;
        for &(_, index) in choices {
            let correction = group.representative(model, &group.generator(index)?)?;
            insert_terms(model, &mut sum, &correction)?;
        }
        lift.slots[slot] = sum.finish(model)?;
    }
    let obstruction = residual(model, pair, layout, &lift, retained)?;
    if !obstruction.is_empty() {
        if target.project(model, &obstruction)? != cohomology::Class::default() {
            return Err(invalid(
                "the tracked corrections did not cancel the obstruction",
            ));
        }
        let primitive = target.primitive(model, &obstruction)?;
        lift.slots[0] = eab::negate(model, &primitive)?;
    }
    if layout.differential(model, pair, &lift, retained)? != Cochain::default() {
        return Err(invalid("the mixed-corner lift is not a cycle"));
    }
    Ok(lift)
}

fn insert_terms(model: &mut Model, sum: &mut Sum<10>, terms: &Support) -> Result<()> {
    for (powers, coefficient) in terms.iter() {
        sum.insert(model, powers.clone(), Wide::from_i128(*coefficient))?;
    }
    Ok(())
}

struct Indeterminacy {
    span: linear::Basis,
    images: Vec<Vec<usize>>,
    left_count: usize,
    image_cells: usize,
}

impl Indeterminacy {
    fn build(
        model: &mut Model,
        pair: &Pair,
        layout: Layout,
        target: &cohomology::Group,
        dimension: usize,
        retained: usize,
    ) -> Result<Self> {
        let mut result = Self {
            span: linear::Basis::default(),
            images: Vec::new(),
            left_count: 0,
            image_cells: 0,
        };
        let grades = pair.components(layout.degree, layout.twist);
        for slot in SIDES {
            let initial_cells = result.cells();
            let group = cohomology::Group::build_with_retained(
                model,
                grades[slot].as_ref().unwrap(),
                retained + initial_cells,
            )?;
            let count = group.free_rank() + group.torsion().len();
            if slot == 1 {
                result.left_count = count;
            }
            check_storage(group.storage() + 6 * count)?;
            for index in 0..count {
                let cycle = group.representative(model, &group.generator(index)?)?;
                let source = Cochain::in_slot(slot, cycle);
                let current = group.storage() + result.cells() - initial_cells;
                let cup = residual(model, pair, layout, &source, current)?;
                let projected = target.project(model, &cup)?;
                let image = binary_coordinates(model, &projected, dimension)?;
                check_storage(current + 6 * image.len() + 4)?;
                let column = result.images.len();
                result.span.insert_traced(
                    model,
                    image.clone(),
                    vec![column],
                    |_, row, witness| {
                        check_storage(current + 2 * image.len() + row.len() + witness.len() + 4)
                    },
                )?;
                result.image_cells += 6 + image.capacity();
                result.images.push(image);
                check_storage(group.storage() + result.cells() - initial_cells)?;
            }
        }
        Ok(result)
    }

    fn cells(&self) -> usize {
        self.image_cells + self.span.cells()
    }

    fn source(&self, index: usize) -> (usize, usize) {
        if index < self.left_count {
            (1, index)
        } else {
            (2, index - self.left_count)
        }
    }

    fn detector(
        &self,
        model: &mut Model,
        value: &[usize],
        remainder: &[usize],
        retained: usize,
    ) -> Result<Vec<usize>> {
        // A free coordinate of the reduced class determines the functional.
        // Fill the pivot coordinates in increasing order to kill each row.
        let mut detector = BTreeSet::from([remainder[0]]);
        for row in self.span.vectors() {
            let (&pivot, tail) = row.split_last().unwrap();
            if pairing(model, tail, &detector)? {
                check_storage(retained + 8 * (detector.len() + 1))?;
                detector.insert(pivot);
            }
        }
        for image in &self.images {
            if pairing(model, image, &detector)? {
                return Err(invalid(
                    "the detector did not annihilate an indeterminacy column",
                ));
            }
        }
        if !pairing(model, value, &detector)? {
            return Err(invalid(
                "the detector did not pair to one with the obstruction",
            ));
        }
        Ok(detector.into_iter().collect())
    }
}

fn pairing(model: &mut Model, coordinates: &[usize], detector: &BTreeSet<usize>) -> Result<bool> {
    model.spend(1 + coordinates.len() * (1 + detector.len().max(1).ilog2() as usize))?;
    Ok(coordinates.iter().filter(|i| detector.contains(i)).count() & 1 != 0)
}

fn target_dimension(group: &cohomology::Group) -> Result<usize> {
    if group.free_rank() != 0 || group.torsion().iter().any(|&order| order != 2) {
        return Err(invalid(
            "the positive-degree target did not have exponent two",
        ));
    }
    Ok(group.torsion().len())
}

fn binary_coordinates(
    model: &mut Model,
    class: &cohomology::Class,
    dimension: usize,
) -> Result<Vec<usize>> {
    model.spend(cohomology::class_cells(class))?;
    if !class.free.is_empty()
        || class
            .torsion
            .iter()
            .any(|(&i, &a)| i >= dimension || a != 1)
    {
        return Err(invalid("invalid positive-degree target Smith coordinates"));
    }
    Ok(class.torsion.keys().copied().collect())
}

fn binary_class(model: &mut Model, coordinates: &[usize]) -> Result<cohomology::Class> {
    check_storage(8 * coordinates.len())?;
    model.spend(coordinates.len())?;
    Ok(cohomology::Class {
        torsion: coordinates.iter().map(|&i| (i, 1)).collect(),
        ..cohomology::Class::default()
    })
}

pub(crate) fn reduce(
    model: &mut Model,
    pair: &Pair,
    grade: &eab::Grade,
    class: &cohomology::Class,
) -> Result<cohomology::Class> {
    let layout = Layout::from_target(pair, grade)?;
    let target = cohomology::Group::build_with_retained(
        model,
        grade,
        pair.cells() + cohomology::class_cells(class),
    )?;
    let dimension = target_dimension(&target)?;
    let coordinates = binary_coordinates(model, class, dimension)?;
    let image = Indeterminacy::build(
        model,
        pair,
        layout,
        &target,
        dimension,
        target.storage() + coordinates.len(),
    )?;
    let remainder = image.span.reduce(model, coordinates)?;
    binary_class(model, &remainder)
}

impl Analysis {
    pub(crate) fn can_lift(&self) -> bool {
        matches!(
            &self.outcome,
            Outcome::Secondary(Secondary {
                certificate: Certificate::Lift { .. },
                ..
            })
        )
    }

    pub(crate) fn obstruction(&self, model: &mut Model) -> Result<cohomology::Class> {
        let Outcome::Secondary(secondary) = &self.outcome else {
            return Err(Error::plain(format!(
                "{NAME} has a nonzero primary obstruction"
            )));
        };
        binary_class(model, &secondary.remainder)
    }

    pub(crate) fn lift(
        &self,
        model: &mut Model,
        group: &Group,
        source: &eab::Grade,
        original: &cohomology::Class,
    ) -> Result<cohomology::Class> {
        let cochain = self.lift_cochain()?;
        if (group.degree, group.twist) != (self.layout.degree, self.layout.twist) {
            return Err(invalid("the lift group has the wrong degree or twist"));
        }
        let class = group.project(model, cochain)?;
        let representative = group.representative(model, &class)?;
        let mixed = cohomology::Group::build_with_retained(
            model,
            source,
            group.cells()
                + cochain.cells()
                + representative.cells()
                + cohomology::class_cells(&class),
        )?;
        if mixed.project(model, &representative.slots[MIXED])? != *original {
            return Err(invalid(
                "the native lift did not recover the supplied mixed class",
            ));
        }
        Ok(class)
    }

    pub(crate) fn lift_cochain(&self) -> Result<&Cochain> {
        match &self.outcome {
            Outcome::Primary(_) => Err(Error::plain(format!(
                "{NAME} lift has a nonzero primary obstruction"
            ))),
            Outcome::Secondary(Secondary {
                certificate: Certificate::Lift { cochain, .. },
                ..
            }) => Ok(cochain),
            Outcome::Secondary(_) => Err(Error::plain(format!(
                "{NAME} lift has a nonzero secondary obstruction"
            ))),
        }
    }

    pub(crate) fn report(&self, model: &mut Model, width: usize) -> Result<String> {
        let secondary = match &self.outcome {
            Outcome::Primary([left, right]) => {
                let terms = left.torsion.len() + right.torsion.len();
                check_report(256 + 64 * terms)?;
                model.spend(terms)?;
                return Ok(format!(
                    "primary obstruction Fh {:?}, Eh {:?}, verified = yes",
                    left.torsion, right.torsion
                ));
            }
            Outcome::Secondary(secondary) => secondary,
        };
        let size = |terms: &Support| terms.len() * (52 + 24 * width);
        let retained = 512
            + size(&secondary.draft.slots[1])
            + size(&secondary.draft.slots[2])
            + size(&secondary.representative)
            + 24 * (secondary.coordinates.len() + secondary.remainder.len());
        let tail = match &secondary.certificate {
            Certificate::Excluded(detector) => {
                check_report(retained + 24 * detector.len())?;
                format!("detector {detector:?}, pairing 1, lift = no")
            }
            Certificate::Lift {
                cochain,
                adjustments,
            } => {
                check_report(
                    retained
                        + cochain.slots.iter().map(size).sum::<usize>()
                        + 56 * adjustments.len(),
                )?;
                format!("adjustments {adjustments:?}, lift {:?}", cochain.slots)
            }
        };
        model.spend(retained / 24)?;
        Ok(format!("primary zero, lower b {:?}, c {:?}, z {:?}, target rank {}, indeterminacy rank {}, raw {:?}, coset {:?}, {tail}, verified = yes",
            secondary.draft.slots[1], secondary.draft.slots[2], secondary.representative, secondary.dimension, secondary.rank, secondary.coordinates, secondary.remainder))
    }
}

fn check_report(bytes: usize) -> Result<()> {
    if bytes > MAX_SHOWN_BYTES {
        return Err(Error::plain(format!(
            "{NAME} report exceeds the output limit"
        )));
    }
    Ok(())
}

fn invalid(message: &str) -> Error {
    Error::plain(format!("{NAME}: {message}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::{cup, euler};
    use crate::q_koszul::Indices;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn constant(value: i128) -> cohomology::Class {
        cohomology::Class {
            free: [(0, value)].into(),
            ..cohomology::Class::default()
        }
    }

    fn grade(width: usize) -> eab::Grade {
        ok(eab::Grade::new((0..width).collect(), 0, 0))
    }

    fn pair(model: &mut Model, indices: Indices, left: &[usize], right: &[usize]) -> Rc<Pair> {
        let (e, euler) = ok(euler::compute(model, indices.clone(), left, false));
        let (f, other) = ok(euler::compute(model, indices.clone(), right, false));
        let filler_grade = ok(cup::swap_grade(&f, &e));
        let filler = ok(cup::swap_null(model, (&f, &other), (&e, &euler)));
        Rc::new(ok(Pair::build(
            model,
            indices,
            [left.into(), right.into()],
            &filler_grade,
            filler,
        )))
    }

    fn secondary(analysis: &Analysis) -> &Secondary {
        let Outcome::Secondary(result) = &analysis.outcome else {
            panic!("expected the primary products to vanish")
        };
        result
    }

    #[test]
    fn the_two_independent_lines_have_minimal_positive_mixed_coordinate_four() {
        let mut model = Model::new();
        let source = grade(2);
        let pair = pair(&mut model, source.indices.clone(), &[1], &[2]);
        for input in [1, 3] {
            let result = ok(analyze(&mut model, &pair, &source, &constant(input)));
            let Outcome::Primary(obstructions) = result.outcome else {
                panic!("expected a primary obstruction")
            };
            assert!(obstructions.iter().all(|x| !x.torsion.is_empty()));
        }
        let two = constant(2);
        let result = ok(analyze(&mut model, &pair, &source, &two));
        let failure = secondary(&result);
        assert_eq!(failure.rank, 0);
        assert_eq!(failure.coordinates, vec![0]);
        assert_eq!(failure.remainder, vec![0]);
        assert_eq!(failure.draft.slots[1][0].1, 1);
        assert_eq!(failure.draft.slots[2][0].1, 1);
        assert_eq!(
            failure.representative.as_ref(),
            &[([0, 1].into(), -1), ([1, 0].into(), -1)]
        );
        assert!(
            matches!(&failure.certificate, Certificate::Excluded(detector) if detector == &[0])
        );
        assert!(!result.can_lift());
        let four = constant(4);
        let result = ok(analyze(&mut model, &pair, &source, &four));
        let Certificate::Lift {
            cochain,
            adjustments,
        } = &secondary(&result).certificate
        else {
            panic!("expected a lift")
        };
        assert!(adjustments.is_empty());
        assert_eq!(cochain.slots.each_ref().map(|slot| slot[0].1), [1, 2, 2, 4]);
        let group = ok(Group::build(&mut model, pair, 0, 3));
        assert!(result.can_lift());
        let actual = ok(result.lift(&mut model, &group, &source, &four));
        assert_eq!(actual, ok(group.project(&mut model, cochain)));
    }

    #[test]
    fn the_declared_filler_can_produce_a_secondary_obstruction_with_zero_primary_eulers() {
        let mut model = Model::new();
        let source = grade(1);
        let (filler_grade, filler) = ok(euler::compute(
            &mut model,
            source.indices.clone(),
            &[1, 1, 1],
            false,
        ));
        let pair = Rc::new(ok(Pair::build(
            &mut model,
            source.indices.clone(),
            [[0, 0].into(), [0, 1].into()],
            &filler_grade,
            filler,
        )));
        let result = ok(analyze(&mut model, &pair, &source, &constant(1)));
        let failure = secondary(&result);
        assert_eq!((failure.dimension, failure.rank), (1, 0));
        assert_eq!(failure.remainder, vec![0]);
        assert!(failure.draft.slots[1..=2]
            .iter()
            .all(|side| side.is_empty()));
        let two = constant(2);
        let result = ok(analyze(&mut model, &pair, &source, &two));
        let group = ok(Group::build(&mut model, pair, 2, 1));
        assert!(result.can_lift());
        ok(result.lift(&mut model, &group, &source, &two));
    }

    #[test]
    fn nonzero_indeterminacy_changes_the_raw_class_and_preserves_the_detector() {
        let mut model = Model::new();
        let source = grade(2);
        let pair = pair(&mut model, source.indices.clone(), &[1], &[2, 3]);
        let result = ok(analyze(&mut model, &pair, &source, &constant(2)));
        let failure = secondary(&result);
        assert_eq!((failure.dimension, failure.rank), (2, 1));
        let Certificate::Excluded(detector) = &failure.certificate else {
            panic!("expected a nonzero coset")
        };
        let layout = result.layout;
        let side = &pair.components(layout.degree, layout.twist)[1]
            .clone()
            .unwrap();
        let group = ok(cohomology::Group::build(&mut model, side));
        let correction = ok(group.representative(&mut model, &ok(group.generator(0))));
        let mut changed = failure.draft.clone();
        changed.slots[1] = ok(eab::add(&mut model, &changed.slots[1], &correction));
        let raw = ok(residual(&mut model, &pair, layout, &changed, 0));
        let target = layout.target(&pair);
        let raw = ok(ok(cohomology::Group::build(&mut model, &target)).project(&mut model, &raw));
        let original = ok(binary_class(&mut model, &failure.coordinates));
        assert_ne!(raw, original);
        let coset = ok(result.obstruction(&mut model));
        assert_eq!(ok(reduce(&mut model, &pair, &target, &raw)), coset);
        assert_eq!(ok(reduce(&mut model, &pair, &target, &original)), coset);
        let detector = detector.iter().copied().collect();
        let changed_coordinates = raw.torsion.keys().copied().collect::<Vec<_>>();
        assert!(ok(pairing(&mut model, &changed_coordinates, &detector)));
    }

    #[test]
    fn the_tracked_indeterminacy_uses_an_actual_closed_adjustment() {
        let mut model = Model::new();
        let source = grade(2);
        let mut adjusted = false;
        for e in [1, 2] {
            let pair = pair(&mut model, source.indices.clone(), &[e], &[1, 2]);
            let h = constant(2);
            let result = ok(analyze(&mut model, &pair, &source, &h));
            let secondary = secondary(&result);
            assert_eq!(secondary.rank, 1);
            let Certificate::Lift {
                adjustments,
                cochain,
            } = &secondary.certificate
            else {
                panic!("expected a lift")
            };
            if !adjustments.is_empty() {
                assert!(!secondary.coordinates.is_empty());
                assert_ne!(cochain.slots[1], secondary.draft.slots[1]);
                adjusted = true;
            }
            let grade = ok(lift_grade(&pair, "Q".into(), &source));
            let group = ok(Group::build(&mut model, pair, grade.degree, grade.twist));
            ok(result.lift(&mut model, &group, &source, &h));
        }
        assert!(adjusted);
    }
}
