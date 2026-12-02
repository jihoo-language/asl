//! Named homotopy fibers of closed degree-zero twisted morphisms.

use std::ops::Range;
use std::rc::Rc;

pub(crate) mod octahedron;

use super::{compose_retained, identity, Cochain, Grade, Hom, Twist, TwistedGrade, TwistedGroup};
use crate::elementary_cochains::twisted_complex::{Entry, MAX_SUMMANDS};
use crate::elementary_cochains::{self as eab, check_storage, Support};
use crate::error::{Error, Result};
use crate::integer_smith::tracked::{Adjacent, Class, TrackedHomology};
use crate::integer_smith::{self, Vector};
use crate::model::{Model, MAX_SHOWN_BYTES};

const NAME: &str = "elementary abelian homotopy fiber";

#[derive(Clone, Copy)]
pub(crate) enum Canonical {
    Projection,
    Inclusion,
    Homotopy,
    Lift,
}

pub(crate) struct Fiber {
    name: Rc<str>,
    object: Rc<Twist>,
    source: Rc<Twist>,
    target: Rc<Twist>,
    grade: Grade,
    defining: Rc<Cochain>,
}

impl Fiber {
    pub(crate) fn build(
        model: &mut Model,
        name: Rc<str>,
        source: Rc<Twist>,
        target: Rc<Twist>,
        grade: Grade,
        value: Rc<Cochain>,
    ) -> Result<Self> {
        if grade.degree != 0 {
            return Err(invalid("requires a degree-zero defining morphism"));
        }
        if name == grade.source || name == grade.target {
            return Err(invalid("requires a fresh name distinct from its endpoints"));
        }
        let source_count = source.summands().len();
        let target_count = target.summands().len();
        let count = source_count + target_count;
        if count > MAX_SUMMANDS {
            return Err(invalid(&format!("allows at most {MAX_SUMMANDS} summands")));
        }
        let mut summands = Vec::with_capacity(count);
        for (slot, &(shift, twist)) in target.summands().iter().enumerate() {
            let shift = shift
                .checked_add(1)
                .ok_or_else(|| invalid(&format!("shift of target slot {slot} is out of range")))?;
            summands.push((shift, twist));
        }
        summands.extend(
            source
                .summands()
                .iter()
                .map(|&(shift, twist)| (shift, twist ^ grade.twist)),
        );
        let hom = Hom::new(&source, &target, &grade)?;
        let retained = hom.pair_cells() + value.cells();
        check_storage(retained)?;
        if !hom.differential(model, &value)?.slots.is_empty() {
            return Err(invalid("defining morphism is not closed"));
        }
        let mut entries = Vec::new();
        let mut cells = retained + 1 + source.indices().len() + 2 * count;
        for from in target.entries() {
            cells += 8 + eab::cells(&from.cochain);
            check_storage(cells)?;
            entries.push(Entry {
                row: from.row,
                column: from.column,
                grade: from.grade.clone(),
                cochain: eab::scale(model, &from.cochain, -1)?,
            });
        }
        for from in source.entries() {
            cells += 8 + eab::cells(&from.cochain);
            check_storage(cells)?;
            entries.push(Entry {
                row: target_count + from.row,
                column: target_count + from.column,
                grade: from.grade.clone(),
                cochain: from.cochain.clone(),
            });
        }
        for from in hom.active(model, &value)? {
            cells += 8 + eab::cells(from.terms);
            check_storage(cells)?;
            entries.push(Entry {
                row: from.row,
                column: target_count + from.column,
                grade: from.grade,
                cochain: from.terms.clone(),
            });
        }
        let object = Twist::new(model, source.indices().clone(), summands, entries)?;
        let fiber = Self {
            name,
            object: Rc::new(object),
            source,
            target,
            grade,
            defining: value,
        };
        fiber.verify_canonical(model)?;
        Ok(fiber)
    }

    pub(crate) fn name(&self) -> &Rc<str> {
        &self.name
    }

    pub(crate) fn object(&self) -> &Rc<Twist> {
        &self.object
    }

    pub(crate) fn source(&self) -> &Rc<Twist> {
        &self.source
    }

    pub(crate) fn target(&self) -> &Rc<Twist> {
        &self.target
    }

    pub(crate) fn defining_map(&self) -> (&Grade, &Cochain) {
        (&self.grade, &self.defining)
    }

    pub(crate) fn target_slots(&self) -> Range<usize> {
        0..self.target.summands().len()
    }

    pub(crate) fn source_slots(&self) -> Range<usize> {
        self.target_slots().end..self.object.summands().len()
    }

    pub(crate) fn metadata_cells(&self) -> usize {
        7 + self.defining.cells()
    }

    pub(crate) fn canonical_grade(&self, kind: Canonical) -> Grade {
        use Canonical::{Homotopy, Inclusion, Lift, Projection};
        let (source, target, degree, twist) = match kind {
            Projection => (self.name(), &self.grade.source, 0, self.grade.twist),
            Inclusion => (&self.grade.target, self.name(), 1, 0),
            Homotopy => (self.name(), &self.grade.target, -1, 0),
            Lift => (&self.grade.source, self.name(), 0, self.grade.twist),
        };
        Grade {
            source: source.clone(),
            target: target.clone(),
            degree,
            twist,
        }
    }

    pub(crate) fn canonical(&self, model: &mut Model, kind: Canonical) -> Result<(Grade, Cochain)> {
        use Canonical::{Homotopy, Inclusion, Lift, Projection};
        let shifted = self.target_slots().len();
        let count = self.object.summands().len();
        let width = self.object.indices().len();
        let (rows, stride, first) = match kind {
            Projection => (self.source_slots().len(), count, shifted),
            Inclusion => (shifted, shifted, 0),
            Homotopy => (shifted, count, 0),
            Lift => {
                let columns = self.source_slots().len();
                (columns, columns, shifted * columns)
            }
        };
        check_storage(self.cells() + 1 + (5 + width) * rows)?;
        model.spend(1 + width + rows)?;
        let unit: Support = [(vec![0; width].into(), 1)].into();
        let map = Cochain {
            slots: (0..rows)
                .map(|i| (first + i * (stride + 1), unit.clone()))
                .collect(),
        };
        Ok((self.canonical_grade(kind), map))
    }

    fn cells(&self) -> usize {
        let target_cells = if Rc::ptr_eq(&self.source, &self.target) {
            0
        } else {
            self.target.cells()
        };
        self.object.cells() + self.metadata_cells() + self.source.cells() + target_cells
    }

    fn verify_canonical(&self, model: &mut Model) -> Result<()> {
        let (p, projection) = self.canonical(model, Canonical::Projection)?;
        let (i, inclusion) = self.canonical(model, Canonical::Inclusion)?;
        let (h, homotopy) = self.canonical(model, Canonical::Homotopy)?;
        let (j, lift) = self.canonical(model, Canonical::Lift)?;
        let p = Hom::new(&self.object, &self.source, &p)?;
        let i = Hom::new(&self.target, &self.object, &i)?;
        let h = Hom::new(&self.object, &self.target, &h)?;
        let j = Hom::new(&self.source, &self.object, &j)?;
        let (grade, defining) = self.defining_map();
        let f = Hom::new(&self.source, &self.target, grade)?;
        let retained =
            self.cells() + projection.cells() + inclusion.cells() + homotopy.cells() + lift.cells();
        check_storage(retained)?;
        for (closed, map) in [(p, &projection), (i, &inclusion)] {
            if !closed
                .differential_retained(model, map, retained)?
                .slots
                .is_empty()
            {
                return Err(invalid("canonical projection or inclusion is not closed"));
            }
        }
        for (null, witness, source, target) in [
            (h, &homotopy, (p, &projection), (f, defining)),
            (j, &lift, (f, defining), (i, &inclusion)),
        ] {
            let product = compose_retained(model, source, target, retained)?;
            if null.differential_retained(model, witness, retained + product.cells())? != product {
                return Err(invalid("canonical nullhomotopy did not verify"));
            }
        }
        if !compose_retained(model, (i, &inclusion), (p, &projection), retained)?
            .slots
            .is_empty()
        {
            return Err(invalid("projection after inclusion did not vanish"));
        }
        Ok(())
    }

    pub(crate) fn gauge_input_grade(&self, target: &Self) -> Result<Grade> {
        if self.grade != target.grade
            || !Rc::ptr_eq(self.source(), target.source())
            || !Rc::ptr_eq(self.target(), target.target())
        {
            return Err(invalid(
                "gauge requires the same named source, target, and defining character",
            ));
        }
        self.grade.previous()
    }

    pub(crate) fn gauge_output_grade(&self, target: &Self) -> Grade {
        Grade {
            source: self.name().clone(),
            target: target.name().clone(),
            degree: 0,
            twist: 0,
        }
    }

    pub(crate) fn gauge(
        &self,
        model: &mut Model,
        target: &Self,
        (grade, change): (&Grade, &Cochain),
    ) -> Result<Cochain> {
        if self.gauge_input_grade(target)? != *grade {
            return Err(invalid(
                "gauge cochain must have degree -1 and the defining endpoints and character",
            ));
        }
        let retained = self.cells() + target.cells() + change.cells();
        check_storage(retained)?;
        let old = Hom::new(self.source(), self.target(), grade)?;
        let terms = old.active(model, change)?;
        let count = self.object.summands().len();
        let start = self.source_slots().start;
        let upper = Cochain {
            slots: terms
                .into_iter()
                .map(|term| (term.row * count + start + term.column, term.terms.clone()))
                .collect(),
        };
        let id = identity(model, self.object())?;
        let forward = id.add(model, &upper)?;
        let forward_grade = self.gauge_output_grade(target);
        let t = Hom::new(self.object(), target.object(), &forward_grade)?;
        // The upper block of ∂T is f'−f−∂W. Evaluate the whole
        // differential so these terms cancel before narrowing.
        if !t
            .differential_retained(model, &forward, retained + id.cells() + upper.cells())?
            .slots
            .is_empty()
        {
            return Err(invalid("gauge requires f' = f + ∂W"));
        }
        let negative = upper.scale(model, -1)?;
        drop(upper);
        let reverse = id.add(model, &negative)?;
        drop(negative);
        let reverse_grade = target.gauge_output_grade(self);
        let u = Hom::new(target.object(), self.object(), &reverse_grade)?;
        let retained = retained + id.cells() + forward.cells() + reverse.cells();
        if !u
            .differential_retained(model, &reverse, retained)?
            .slots
            .is_empty()
            || compose_retained(model, (t, &forward), (u, &reverse), retained)? != id
            || compose_retained(model, (u, &reverse), (t, &forward), retained)? != id
        {
            return Err(invalid("reverse gauge did not verify"));
        }
        Ok(forward)
    }

    pub(crate) fn triangle_report(
        &self,
        model: &mut Model,
        degree: usize,
        twist: usize,
    ) -> Result<String> {
        let next = degree
            .checked_add(1)
            .ok_or_else(|| invalid("total degree is out of range"))?;
        let queries = [
            degree.checked_sub(1).map(|q| (&self.target, q, twist)),
            Some((&self.object, degree, twist)),
            Some((&self.source, degree, twist ^ self.grade.twist)),
            Some((&self.target, degree, twist)),
            Some((&self.object, next, twist)),
        ];
        let mut retained = self.cells();
        let mut groups = Vec::with_capacity(queries.len());
        for query in queries {
            if let Some((object, q, alpha)) = query {
                let group = TwistedGroup::build(model, object.clone(), q, alpha)?;
                retained += group.cells();
                check_storage(retained)?;
                groups.push(Some(group));
            } else {
                groups.push(None);
            }
        }
        let (p, projection) = self.canonical(model, Canonical::Projection)?;
        let (i, inclusion) = self.canonical(model, Canonical::Inclusion)?;
        let p = Hom::new(&self.object, &self.source, &p)?;
        let i = Hom::new(&self.target, &self.object, &i)?;
        let (grade, defining) = self.defining_map();
        let f = Hom::new(&self.source, &self.target, grade)?;
        retained += projection.cells() + inclusion.cells();
        let mut columns = Vec::with_capacity(4);
        for (slot, (hom, map)) in [
            (i, &inclusion),
            (p, &projection),
            (f, defining),
            (i, &inclusion),
        ]
        .into_iter()
        .enumerate()
        {
            let source = groups[slot].as_ref();
            let target = groups[slot + 1].as_ref().expect("specified triangle grade");
            columns.push(cohomology_columns(
                model,
                hom,
                map,
                source,
                target,
                &mut retained,
            )?);
        }
        for mid in 1..=3 {
            let middle = groups[mid].as_ref().expect("specified middle grade");
            let target = groups[mid + 1].as_ref().expect("specified target grade");
            verify_exact(
                model,
                middle,
                target,
                &columns[mid - 1],
                &columns[mid],
                retained,
            )?;
        }
        let bytes = 512
            + 44 * columns
                .iter()
                .map(|matrix| matrix.len() + 2 * matrix.iter().map(Vector::len).sum::<usize>())
                .sum::<usize>();
        if bytes > MAX_SHOWN_BYTES {
            return Err(invalid("triangle report exceeds the output limit"));
        }
        let summaries = groups
            .iter()
            .map(|group| {
                group.as_ref().map_or_else(
                    || Ok("free rank 0, torsion []".into()),
                    TwistedGroup::summary,
                )
            })
            .collect::<Result<Vec<_>>>()?;
        let summary = format!(
            "L previous ({}), F ({}), K ({}), L ({}), F next ({}), inclusion previous {:?}, projection {:?}, defining {:?}, inclusion next {:?}, exact at F, K, and L = yes",
            summaries[0],
            summaries[1],
            summaries[2],
            summaries[3],
            summaries[4],
            columns[0],
            columns[1],
            columns[2],
            columns[3],
        );
        if summary.len() > MAX_SHOWN_BYTES {
            return Err(invalid("triangle report exceeds the output limit"));
        }
        Ok(summary)
    }
}

fn cohomology_columns(
    model: &mut Model,
    hom: Hom<'_>,
    map: &Cochain,
    source: Option<&TwistedGroup>,
    target: &TwistedGroup,
    retained: &mut usize,
) -> Result<Vec<Vector>> {
    let Some(source) = source else {
        return Ok(Vec::new());
    };
    let count = source.free_rank() + source.torsion().len();
    let grade = TwistedGrade {
        name: hom.grade().source.clone(),
        degree: source.degree,
        twist: source.alpha,
    };
    let expected = hom.grade().action_grade(&grade)?;
    if (expected.degree, expected.twist) != (target.degree, target.alpha) {
        return Err(invalid("triangle action has the wrong grade"));
    }
    *retained += 3 * count;
    check_storage(*retained)?;
    let mut columns = Vec::with_capacity(count);
    for j in 0..count {
        let value = source.representative(model, &source.generator(j)?)?;
        let image = hom.act(model, map, &grade, &value)?;
        check_storage(*retained + value.cells() + image.cells())?;
        let Class { mut free, torsion } = target.project(model, &image)?;
        let offset = target.free_rank();
        free.extend(
            torsion
                .into_iter()
                .map(|(i, coefficient)| (offset + i, coefficient)),
        );
        *retained += 6 * free.len();
        check_storage(*retained)?;
        columns.push(free);
    }
    Ok(columns)
}

fn verify_exact(
    model: &mut Model,
    middle: &TwistedGroup,
    target: &TwistedGroup,
    incoming: &[Vector],
    outgoing: &[Vector],
    retained: usize,
) -> Result<()> {
    let width = middle.free_rank() + middle.torsion().len();
    let target_free = target.free_rank();
    let target_relations = target.torsion();
    // A class in the kernel has an integral lift u with B u = R v.
    // R has one nonzero diagonal per torsion generator, so v is unique.
    // Kill the lifted incoming columns and the middle group's relations.
    let dims = [
        target_free + target_relations.len(),
        width + target_relations.len(),
        incoming.len() + middle.torsion().len(),
    ];
    let quotient =
        TrackedHomology::build(
            model,
            dims,
            retained,
            NAME,
            |model, side, index| match side {
                Adjacent::Outgoing => {
                    if index < width {
                        return Ok(outgoing[index].clone());
                    }
                    let i = index - width;
                    Ok([(target_free + i, -target_relations[i])].into())
                }
                Adjacent::Incoming => {
                    let mut u = if let Some(column) = incoming.get(index) {
                        column.clone()
                    } else {
                        let i = index - incoming.len();
                        [(middle.free_rank() + i, middle.torsion()[i])].into()
                    };
                    let mut image = Vector::new();
                    for (&i, &coefficient) in &u {
                        check_storage(retained + 6 * (u.len() + image.len() + outgoing[i].len()))?;
                        integer_smith::add_scaled(model, &mut image, &outgoing[i], coefficient)?;
                    }
                    for (j, coefficient) in image {
                        let relation = j
                            .checked_sub(target_free)
                            .and_then(|j| target_relations.get(j).map(|&order| (j, order)))
                            .filter(|&(_, order)| coefficient.rem_euclid(order) == 0)
                            .ok_or_else(|| {
                                invalid("triangle composition or relation did not vanish")
                            })?;
                        u.insert(width + relation.0, coefficient / relation.1);
                    }
                    Ok(u)
                }
            },
        )?;
    if quotient.free_rank() != 0 || !quotient.torsion().is_empty() {
        return Err(invalid("triangle exactness did not verify"));
    }
    Ok(())
}

fn invalid(message: &str) -> Error {
    Error::plain(format!("{NAME} {message}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::q_koszul::Indices;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn grade(source: &str, target: &str, degree: i128, twist: usize) -> Grade {
        Grade {
            source: source.into(),
            target: target.into(),
            degree,
            twist,
        }
    }

    fn scalar(power: &[usize], value: i128) -> Support {
        [(power.into(), value)].into()
    }

    fn object(model: &mut Model, indices: Indices, slots: &[(usize, usize)]) -> Rc<Twist> {
        Rc::new(ok(Twist::new(model, indices, slots.to_vec(), Vec::new())))
    }

    #[test]
    fn multiplication_by_six_has_a_quotient_map_and_an_exact_triangle() {
        let mut model = Model::new();
        let point = object(&mut model, [].into(), &[(1, 0)]);
        let f = Rc::new(Cochain::in_slot(0, scalar(&[], 6)));
        let fiber = ok(Fiber::build(
            &mut model,
            "F".into(),
            point.clone(),
            point.clone(),
            grade("U", "U", 0, 0),
            f,
        ));
        assert_eq!(fiber.object().summands(), [(2, 0), (1, 0)]);
        assert_eq!(fiber.target_slots(), 0..1);
        assert_eq!(fiber.source_slots(), 1..2);
        let group = ok(TwistedGroup::build(
            &mut model,
            fiber.object().clone(),
            2,
            0,
        ));
        assert_eq!((group.free_rank(), group.torsion()), (0, &[6][..]));
        let (i, inclusion) = ok(fiber.canonical(&mut model, Canonical::Inclusion));
        let hom = ok(Hom::new(&point, fiber.object(), &i));
        let u = TwistedGrade {
            name: "U".into(),
            degree: 1,
            twist: 0,
        };
        let cycles = Cochain::in_slot(0, scalar(&[], 7));
        let image = ok(hom.act(&mut model, &inclusion, &u, &cycles));
        assert_eq!(
            ok(group.project(&mut model, &image)),
            ok(group.generator(0))
        );
        let report = ok(fiber.triangle_report(&mut model, 1, 0));
        assert!(report
            .contains("defining [{0: 6}], inclusion next [{0: 1}], exact at F, K, and L = yes"));
        assert!(ok(fiber.triangle_report(&mut model, 2, 0)).contains("inclusion previous [{0: 1}]"));
    }

    #[test]
    fn a_nonzero_homotopy_shears_the_fiber_and_has_a_verified_inverse() {
        let mut model = Model::new();
        let one = object(&mut model, [].into(), &[(1, 0)]);
        let layout = ok(Twist::layout([].into(), vec![(1, 0), (0, 0)]));
        let six = Rc::new(ok(layout.with_entries(
            &mut model,
            vec![Entry {
                row: 0,
                column: 1,
                grade: ok(eab::Grade::new([].into(), 0, 0)),
                cochain: scalar(&[], 6),
            }],
        )));
        let w_grade = grade("U", "Six", -1, 0);
        let w = Cochain::in_slot(1, scalar(&[], 1));
        let f = ok(Hom::new(&one, &six, &w_grade));
        let changed = ok(f.differential(&mut model, &w));
        assert_eq!(changed, Cochain::in_slot(0, scalar(&[], 6)));
        let old = ok(Fiber::build(
            &mut model,
            "Old".into(),
            one.clone(),
            six.clone(),
            ok(w_grade.next()),
            Rc::default(),
        ));
        let new = ok(Fiber::build(
            &mut model,
            "New".into(),
            one,
            six,
            ok(w_grade.next()),
            Rc::new(changed),
        ));
        let t = ok(old.gauge(&mut model, &new, (&w_grade, &w)));
        let output_grade = old.gauge_output_grade(&new);
        let change = ok(Hom::new(old.object(), new.object(), &output_grade));
        let source = TwistedGrade {
            name: old.name().clone(),
            degree: 1,
            twist: 0,
        };
        let cycle = Cochain::in_slot(2, scalar(&[], 1));
        let moved = ok(change.act(&mut model, &t, &source, &cycle));
        assert_eq!(
            moved,
            Cochain {
                slots: vec![(1, scalar(&[], 1)), (2, scalar(&[], 1))]
            }
        );
        assert_eq!(
            ok(new.object().differential(&mut model, 1, 0, &moved)),
            Cochain::default()
        );
        assert!(old
            .gauge(&mut model, &new, (&w_grade, &Cochain::default()))
            .is_err());
        assert!(new.gauge(&mut model, &old, (&w_grade, &w)).is_err());
        let negative = ok(w.scale(&mut model, -1));
        let inverse = ok(new.gauge(&mut model, &old, (&w_grade, &negative)));
        let inverse_grade = new.gauge_output_grade(&old);
        let inverse_map = ok(Hom::new(new.object(), old.object(), &inverse_grade));
        let source_new = ok(output_grade.action_grade(&source));
        assert_eq!(
            ok(inverse_map.act(&mut model, &inverse, &source_new, &moved)),
            cycle
        );
    }

    #[test]
    fn nontrivial_defining_character_shifts_only_the_source_block() {
        let mut model = Model::new();
        let u = object(&mut model, [5].into(), &[(0, 0)]);
        let v = object(&mut model, [5].into(), &[(0, 1)]);
        let grade = grade("U", "V", 0, 1);
        let matrix = Rc::new(Cochain::in_slot(0, scalar(&[0], 1)));
        let fiber = ok(Fiber::build(
            &mut model,
            "Fiber".into(),
            u,
            v,
            grade.clone(),
            matrix.clone(),
        ));
        assert_eq!(fiber.object().summands(), [(1, 1), (0, 1)]);
        assert_eq!(fiber.defining_map(), (&grade, matrix.as_ref()));
        assert_eq!(fiber.canonical_grade(Canonical::Projection).twist, 1);
        assert_eq!(fiber.canonical_grade(Canonical::Inclusion).twist, 0);
        for alpha in 0..=1 {
            for q in 0..4 {
                let group = ok(TwistedGroup::build(
                    &mut model,
                    fiber.object().clone(),
                    q,
                    alpha,
                ));
                assert_eq!((group.free_rank(), group.torsion()), (0, &[][..]));
                assert!(ok(fiber.triangle_report(&mut model, q, alpha))
                    .ends_with("exact at F, K, and L = yes"));
            }
        }
    }

    #[test]
    fn empty_carriers_and_invalid_morphisms_are_checked() {
        let mut model = Model::new();
        let empty = object(&mut model, [].into(), &[]);
        let end = grade("Empty", "Empty", 0, 0);
        let fiber = ok(Fiber::build(
            &mut model,
            "EmptyFiber".into(),
            empty.clone(),
            empty.clone(),
            end,
            Rc::default(),
        ));
        assert!(fiber.object().summands().is_empty());
        assert!(ok(fiber.triangle_report(&mut model, 0, 0)).ends_with("exact at F, K, and L = yes"));
        let extreme = object(&mut model, [].into(), &[(usize::MAX, 0)]);
        assert!(Fiber::build(
            &mut model,
            "Extreme".into(),
            empty.clone(),
            extreme,
            grade("Empty", "Huge", 0, 0),
            Rc::default()
        )
        .is_err_and(|error| error.message.contains("shift of target slot")));
        let many = object(&mut model, [].into(), &[(0, 0); 33]);
        assert!(Fiber::build(
            &mut model,
            "Many".into(),
            many.clone(),
            many,
            grade("Wide", "Wide", 0, 0),
            Rc::default()
        )
        .is_err_and(|error| error.message.contains("at most 64 summands")));
        let nonclosed = object(&mut model, [0].into(), &[(0, 0)]);
        let odd = Rc::new(Cochain::in_slot(0, scalar(&[0], 1)));
        assert!(Fiber::build(
            &mut model,
            "Bad".into(),
            nonclosed.clone(),
            nonclosed.clone(),
            grade("Trivial", "Trivial", 0, 1),
            odd
        )
        .is_err_and(|error| error.message.contains("not closed")));
        assert!(Fiber::build(
            &mut model,
            "Bad".into(),
            empty.clone(),
            empty,
            grade("Empty", "Empty", -1, 0),
            Rc::default()
        )
        .is_err_and(|error| error.message.contains("degree-zero")));
    }
}
