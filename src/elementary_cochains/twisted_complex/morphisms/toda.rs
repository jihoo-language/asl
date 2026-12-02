//! Triple Toda brackets in the integral mapping complexes.

use super::{accumulate_composition, compose_retained, Accumulators, Cochain, Grade, Group, Hom};
use crate::elementary_cochains::{check_storage, cohomology::class_cells};
use crate::error::{Error, Result};
use crate::integer_smith::{
    arithmetic,
    tracked::{Adjacent, Class, TrackedHomology},
    Vector,
};
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_qp_quad::{mul_mod, Wide};

const NAME: &str = "integral Toda indeterminacy";

pub(crate) struct Grades {
    pub(crate) target: Grade,
    pub(crate) u: Grade,
    pub(crate) v: Grade,
    gf: Grade,
    hg: Grade,
}

pub(crate) fn grades([f, g, h]: [&Grade; 3]) -> Result<Grades> {
    if f.target != g.source || g.target != h.source {
        return Err(Error::plain(
            "Toda bracket requires three composable morphisms in the order f, g, h",
        ));
    }
    let gf = f.compose(g)?;
    let hg = g.compose(h)?;
    let u = gf.previous()?;
    let v = hg.previous()?;
    // Subtract the filler shift before the last addition. a+b+c can
    // overflow even when all actual degrees, including a+b+c−1, exist.
    let target = u.compose(h)?;
    if target != f.compose(&v)? {
        return Err(identity("matching degrees of the two bracket terms"));
    }
    Ok(Grades {
        target,
        u,
        v,
        gf,
        hg,
    })
}

pub(crate) struct Bracket<'a> {
    f: (Hom<'a>, Cochain),
    h: (Hom<'a>, Cochain),
    gf: Cochain,
    hg: Cochain,
    u: Cochain,
    v: Cochain,
    left: Group,
    right: Group,
    target: Group,
    z: Cochain,
    quotient: TrackedHomology,
    indeterminacy: Vec<Vector>,
    pub(crate) base: Class,
}

pub(crate) enum Certificate {
    Member {
        u: Cochain,
        v: Cochain,
        z: Cochain,
        w: Cochain,
    },
    Excluded {
        residue: Class,
        detector: Detector,
    },
}

pub(crate) struct Detector {
    functional: Vector,
    modulus: Option<i128>,
    value: i128,
}

fn identity(detail: &str) -> Error {
    Error::plain(format!("Toda certificate failed the {detail} identity"))
}

fn dimension(group: &Group) -> usize {
    group.free_rank() + group.torsion().len()
}

fn encode(model: &mut Model, group: &Group, class: &Class) -> Result<Vector> {
    let free = group.free_rank();
    let torsion = group.torsion();
    model.spend(1 + class.free.len() + class.torsion.len())?;
    if class
        .free
        .iter()
        .any(|(&i, &value)| i >= free || value == 0)
        || class.torsion.iter().any(|(&i, &value)| {
            !torsion
                .get(i)
                .is_some_and(|&order| (1..order).contains(&value))
        })
    {
        return Err(identity("canonical class coordinates"));
    }
    Ok(class
        .free
        .iter()
        .map(|(&i, &v)| (i, v))
        .chain(class.torsion.iter().map(|(&i, &v)| (free + i, v)))
        .collect())
}

fn variation(model: &mut Model, group: &Group, weights: &Vector, offset: usize) -> Result<Class> {
    let mut class = Class::default();
    let start = group.free_rank();
    for (&index, &coefficient) in weights.range(offset..offset + dimension(group)) {
        model.spend(1)?;
        let i = index - offset;
        if i < start {
            class.free.insert(i, coefficient);
        } else {
            let i = i - start;
            let residue = coefficient.rem_euclid(group.torsion()[i]);
            if residue != 0 {
                class.torsion.insert(i, residue);
            }
        }
    }
    Ok(class)
}

fn null_product(
    model: &mut Model,
    (first, f): (&Group, &Cochain),
    (then, g): (&Group, &Cochain),
    grade: &Grade,
    label: &str,
    retained: usize,
) -> Result<(Cochain, Cochain)> {
    let product = compose_retained(model, (first.hom(), f), (then.hom(), g), retained)?;
    if product.slots.is_empty() {
        return Ok((product, Cochain::default()));
    }
    let group = Group::build_with_retained(
        model,
        first.source.clone(),
        then.target.clone(),
        grade,
        retained + product.cells(),
    )?;
    if group.project(model, &product)? != Class::default() {
        return Err(Error::plain(format!(
            "Toda bracket requires {label} to vanish in cohomology"
        )));
    }
    let primitive = group.primitive(model, &product)?;
    Ok((product, primitive))
}

fn bracket_cycle(
    model: &mut Model,
    f: (Hom<'_>, &Cochain),
    h: (Hom<'_>, &Cochain),
    u: (Hom<'_>, &Cochain),
    v: (Hom<'_>, &Cochain),
    target: Hom<'_>,
    retained: usize,
) -> Result<Cochain> {
    let mut sums = Accumulators::new(retained + u.1.cells() + v.1.cells())?;
    accumulate_composition(model, &mut sums, target, u, h, false)?;
    accumulate_composition(model, &mut sums, target, f, v, h.0.grade().degree & 1 == 0)?;
    sums.finish(model)
}

fn signed_difference(
    model: &mut Model,
    first: &Cochain,
    second: &Cochain,
    retained: usize,
) -> Result<Cochain> {
    let mut sums = Accumulators::new(retained + first.cells() + second.cells())?;
    for (matrix, negative) in [(first, false), (second, true)] {
        for (slot, terms) in &matrix.slots {
            sums.update(*slot, |sum| {
                for (powers, coefficient) in terms.iter() {
                    let value = Wide::from_i128(*coefficient);
                    sum.insert(
                        model,
                        powers.clone(),
                        if negative { value.negate() } else { value },
                    )?;
                }
                Ok(())
            })?;
        }
    }
    sums.finish(model)
}

fn relation(torsion: &[i128], free: usize, index: usize) -> Vector {
    Vector::from([(free + index, torsion[index])])
}

impl<'a> Bracket<'a> {
    pub(crate) fn build(
        model: &mut Model,
        [(f, f_class), (g, g_class), (h, h_class)]: [(&'a Group, &Class); 3],
    ) -> Result<Self> {
        let grades = grades([f.grade(), g.grade(), h.grade()])?;
        let retained = f.cells() + g.cells() + h.cells();
        check_storage(retained)?;
        let f_rep = f.representative(model, f_class)?;
        let g_rep = g.representative(model, g_class)?;
        let h_rep = h.representative(model, h_class)?;
        let retained = retained + f_rep.cells() + g_rep.cells() + h_rep.cells();
        let (gf, u) = null_product(model, (f, &f_rep), (g, &g_rep), &grades.gf, "g∘f", retained)?;
        let retained = retained + gf.cells() + u.cells();
        let (hg, v) = null_product(model, (g, &g_rep), (h, &h_rep), &grades.hg, "h∘g", retained)?;
        let retained = retained - g_rep.cells() + hg.cells() + v.cells();
        drop(g_rep);
        let left = Group::build_with_retained(
            model,
            f.source.clone(),
            g.target.clone(),
            &grades.u,
            retained,
        )?;
        let right = Group::build_with_retained(
            model,
            g.source.clone(),
            h.target.clone(),
            &grades.v,
            left.cells(),
        )?;
        let target = Group::build_with_retained(
            model,
            f.source.clone(),
            h.target.clone(),
            &grades.target,
            right.cells(),
        )?;
        if left.differential(model, &u)? != gf || right.differential(model, &v)? != hg {
            return Err(identity("base null-homotopies"));
        }
        let f = (f.hom(), f_rep);
        let h = (h.hom(), h_rep);
        let z = bracket_cycle(
            model,
            (f.0, &f.1),
            (h.0, &h.1),
            (left.hom(), &u),
            (right.hom(), &v),
            target.hom(),
            target.cells(),
        )?;
        if !target.differential(model, &z)?.slots.is_empty() {
            return Err(identity("closed base bracket cochain"));
        }
        let base = target.project(model, &z)?;
        let direction_count = dimension(&left) + dimension(&right);
        let mut retained = target.cells() + z.cells() + class_cells(&base) + 3 * direction_count;
        check_storage(retained)?;
        let mut indeterminacy = Vec::with_capacity(direction_count);
        for (from_left, group) in [(true, &left), (false, &right)] {
            for index in 0..dimension(group) {
                let representative = group.representative(model, &group.generator(index)?)?;
                let variable = (group.hom(), &representative);
                let product = if from_left {
                    compose_retained(model, variable, (h.0, &h.1), retained)?
                } else {
                    compose_retained(model, (f.0, &f.1), variable, retained)?
                };
                let mut class = target.project(model, &product)?;
                if !from_left && h.0.grade().degree & 1 == 0 {
                    class = target.negate(model, &class)?;
                }
                let column = encode(model, &target, &class)?;
                retained += 6 * column.len();
                check_storage(retained)?;
                indeterminacy.push(column);
            }
        }
        // The quotient is the homology of the relation matrix with no outgoing
        // differential. Its tracked primitive records coefficients in the
        // actual indeterminacy columns as well as target torsion relations.
        let relation_count = target.torsion().len();
        let quotient = TrackedHomology::build(
            model,
            [0, dimension(&target), relation_count + direction_count],
            retained,
            NAME,
            |model, side, index| {
                if side != Adjacent::Incoming {
                    return Ok(Vector::new());
                }
                if index < relation_count {
                    return Ok(relation(target.torsion(), target.free_rank(), index));
                }
                let column = &indeterminacy[index - relation_count];
                model.spend(1 + column.len())?;
                Ok(column.clone())
            },
        )?;
        Ok(Self {
            f,
            h,
            gf,
            hg,
            u,
            v,
            left,
            right,
            target,
            z,
            quotient,
            indeterminacy,
            base,
        })
    }

    pub(crate) fn contains(&self, model: &mut Model, candidate: &Class) -> Result<bool> {
        let vector = encode(model, &self.target, candidate)?;
        let basepoint = encode(model, &self.target, &self.base)?;
        self.quotient
            .equal_mod_boundaries(model, &vector, &basepoint)
    }

    pub(crate) fn certify(&self, model: &mut Model, candidate: &Class) -> Result<Certificate> {
        let vector = encode(model, &self.target, candidate)?;
        let basepoint = encode(model, &self.target, &self.base)?;
        let residue = self
            .quotient
            .quotient_difference(model, &vector, &basepoint)?;
        if residue != Class::default() {
            let detector = self.detector(model, &residue, &vector, &basepoint)?;
            return Ok(Certificate::Excluded { residue, detector });
        }
        let weights = self
            .quotient
            .primitive_difference(model, &vector, &basepoint)?;
        drop((vector, basepoint));
        let offset = self.target.torsion().len();
        let du = variation(model, &self.left, &weights, offset)?;
        let dv = variation(model, &self.right, &weights, offset + dimension(&self.left))?;
        let du = self.left.representative(model, &du)?;
        check_storage(self.quotient.cells + du.cells())?;
        let u = self.u.add(model, &du)?;
        drop(du);
        let dv = self.right.representative(model, &dv)?;
        check_storage(self.quotient.cells + u.cells() + dv.cells())?;
        let v = self.v.add(model, &dv)?;
        drop(dv);
        if self.left.differential(model, &u)? != self.gf
            || self.right.differential(model, &v)? != self.hg
        {
            return Err(identity("adjusted null-homotopies"));
        }
        let z = bracket_cycle(
            model,
            (self.f.0, &self.f.1),
            (self.h.0, &self.h.1),
            (self.left.hom(), &u),
            (self.right.hom(), &v),
            self.target.hom(),
            self.quotient.cells,
        )?;
        if !self.target.differential(model, &z)?.slots.is_empty()
            || self.target.project(model, &z)? != *candidate
        {
            return Err(identity("adjusted closed cochain represents the candidate"));
        }
        let representative = self.target.representative(model, candidate)?;
        let boundary = signed_difference(
            model,
            &z,
            &representative,
            self.quotient.cells + u.cells() + v.cells(),
        )?;
        let w = if boundary.slots.is_empty() {
            Cochain::default()
        } else {
            self.target.primitive(model, &boundary)?
        };
        if !boundary.slots.is_empty() {
            let grade = self.target.grade().previous()?;
            let hom = Hom::new(&self.target.source, &self.target.target, &grade)?;
            if hom.differential(model, &w)? != boundary {
                return Err(identity(
                    "D(w) equals the adjusted bracket minus the candidate representative",
                ));
            }
        }
        Ok(Certificate::Member { u, v, z, w })
    }

    fn detector(
        &self,
        model: &mut Model,
        residue: &Class,
        candidate: &Vector,
        basepoint: &Vector,
    ) -> Result<Detector> {
        let (index, value, modulus) = if let Some((&index, &value)) = residue.free.first_key_value()
        {
            (index, value, None)
        } else if let Some((&index, &value)) = residue.torsion.first_key_value() {
            (index, value, Some(self.quotient.torsion()[index]))
        } else {
            return Err(identity("nonzero quotient residue"));
        };
        // Pull the chosen Smith coordinate back to each native target
        // generator. This gives an explicit functional in the native frame.
        let mut functional = Vector::new();
        for generator in 0..dimension(&self.target) {
            let image = self
                .quotient
                .project(model, &Vector::from([(generator, 1)]))?;
            let coordinates = if modulus.is_some() {
                &image.torsion
            } else {
                &image.free
            };
            if let Some(&coefficient) = coordinates.get(&index) {
                check_storage(self.quotient.cells + 6 * (functional.len() + 1))?;
                functional.insert(generator, coefficient);
            }
        }
        let detector = Detector {
            functional,
            modulus,
            value,
        };
        for index in 0..self.target.torsion().len() {
            let column = relation(self.target.torsion(), self.target.free_rank(), index);
            if detector.evaluate(model, &column)? != 0 {
                return Err(identity("detector kills all native target relations"));
            }
        }
        for column in &self.indeterminacy {
            if detector.evaluate(model, column)? != 0 {
                return Err(identity("detector kills all actual indeterminacy columns"));
            }
        }
        if value == 0 || detector.evaluate_difference(model, candidate, basepoint)? != value {
            return Err(identity("detector evaluates to the candidate residue"));
        }
        Ok(detector)
    }

    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        let vector = encode(model, &self.target, &self.base)?;
        let affine_residue = self
            .quotient
            .quotient_difference(model, &vector, &Vector::new())?;
        let cells = self.z.cells()
            + class_cells(&self.base)
            + class_cells(&affine_residue)
            + 3 * self.indeterminacy.len()
            + 6 * self.indeterminacy.iter().map(Vector::len).sum::<usize>()
            + self.quotient.torsion().len();
        check_report(cells)?;
        let grade = self.target.grade();
        Ok(format!("{} -> {}, degree {}, twist {}, basepoint {:?}, base cochain {:?}, indeterminacy columns {:?}, quotient free rank {}, torsion {:?}, affine residue {:?}",
            grade.source, grade.target, grade.degree, grade.twist, self.base, self.z.slots,
            self.indeterminacy, self.quotient.free_rank(), self.quotient.torsion(), affine_residue))
    }
}

fn check_report(cells: usize) -> Result<()> {
    if 512 + 48 * cells > MAX_SHOWN_BYTES {
        return Err(Error::plain(
            "Toda certificate exceeds the report output limit",
        ));
    }
    Ok(())
}

impl Detector {
    fn evaluate_difference(&self, model: &mut Model, a: &Vector, b: &Vector) -> Result<i128> {
        if let Some(modulus) = self.modulus {
            Ok((self.evaluate(model, a)? - self.evaluate(model, b)?).rem_euclid(modulus))
        } else {
            self.integral_pairing(model, a)?
                .add(self.integral_pairing(model, b)?.negate())?
                .signed()
                .ok_or_else(arithmetic)
        }
    }

    fn evaluate(&self, model: &mut Model, vector: &Vector) -> Result<i128> {
        if let Some(modulus) = self.modulus {
            model.spend(1 + self.functional.len() * (1 + vector.len().max(1).ilog2() as usize))?;
            let mut sum = 0u128;
            for (index, &left) in &self.functional {
                if let Some(&right) = vector.get(index) {
                    let product = if let Some(product) = left.checked_mul(right) {
                        product.rem_euclid(modulus) as u128
                    } else {
                        mul_mod(
                            model,
                            left.rem_euclid(modulus) as u128,
                            right.rem_euclid(modulus) as u128,
                            modulus as u128,
                        )?
                    };
                    sum = (sum + product) % modulus as u128;
                }
            }
            Ok(sum as i128)
        } else {
            self.integral_pairing(model, vector)?
                .signed()
                .ok_or_else(arithmetic)
        }
    }

    fn integral_pairing(&self, model: &mut Model, vector: &Vector) -> Result<Wide<9>> {
        model.spend(1 + self.functional.len() * (1 + vector.len().max(1).ilog2() as usize))?;
        self.functional
            .iter()
            .try_fold(Wide::from_i128(0), |sum, (index, &left)| {
                if let Some(&right) = vector.get(index) {
                    sum.add(Wide::product(left, right))
                } else {
                    Ok(sum)
                }
            })
    }

    fn target(&self) -> String {
        self.modulus
            .map_or_else(|| "Z".into(), |modulus| format!("Z/{modulus}"))
    }
}

impl Certificate {
    pub(crate) fn report(&self) -> Result<String> {
        match self {
            Self::Member { u, v, z, w } => {
                check_report(u.cells() + v.cells() + z.cells() + w.cells())?;
                Ok(format!("admitted, u' {:?}, v' {:?}, z' {:?}, w {:?}, both null-homotopies and D(w) verified", u.slots, v.slots, z.slots, w.slots))
            }
            Self::Excluded { residue, detector } => {
                check_report(class_cells(residue) + 6 * detector.functional.len())?;
                Ok(format!(
                    "excluded, residue {residue:?}, verified detector {:?} into {}, value {}",
                    detector.functional,
                    detector.target(),
                    detector.value
                ))
            }
        }
    }

    pub(crate) fn fillers(self) -> Result<[Cochain; 3]> {
        match self {
            Self::Member { u, v, w, .. } => Ok([u, v, w]),
            Self::Excluded { detector, .. } => Err(Error::plain(format!(
                "candidate is outside the Toda bracket. Verified detector into {}, value {}",
                detector.target(),
                detector.value
            ))),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::{Entry, Twist};
    use super::*;
    use std::rc::Rc;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn object(shift: usize) -> Rc<Twist> {
        Rc::new(ok(Twist::layout([].into(), vec![(shift, 0)])))
    }

    fn cone(model: &mut Model, m: i128) -> Rc<Twist> {
        let complex = ok(Twist::layout([].into(), vec![(1, 0), (0, 0)]));
        let grade = ok(complex.entry_grade(0, 1));
        Rc::new(ok(complex.with_entries(
            model,
            vec![Entry {
                row: 0,
                column: 1,
                grade,
                cochain: [(vec![].into(), m)].into(),
            }],
        )))
    }

    fn grade(source: &str, target: &str, degree: i128) -> Grade {
        Grade {
            source: source.into(),
            target: target.into(),
            degree,
            twist: 0,
        }
    }

    fn group(
        model: &mut Model,
        source: (&str, &Rc<Twist>),
        target: (&str, &Rc<Twist>),
        degree: i128,
    ) -> Group {
        ok(Group::build(
            model,
            source.1.clone(),
            target.1.clone(),
            &grade(source.0, target.0, degree),
        ))
    }

    fn entry(model: &mut Model, group: &Group, row: usize, column: usize, value: i128) -> Class {
        let hom = group.hom();
        let grade = ok(hom.required_entry(row, column));
        let cochain = ok(hom.in_entry(model, row, column, &grade, [(vec![].into(), value)].into()));
        ok(group.project(model, &cochain))
    }

    fn coefficient(matrix: &Cochain, slot: usize) -> i128 {
        matrix
            .component(slot)
            .first()
            .map_or(0, |(_, value)| *value)
    }

    #[test]
    fn the_integral_triangle_has_coset_one_mod_six_and_actual_fillers_for_seven() {
        let mut model = Model::new();
        let unit = object(1);
        let quotient = cone(&mut model, 6);
        let u = ("U", &unit);
        let c = ("C", &quotient);
        let f = group(&mut model, u, u, 0);
        let g = group(&mut model, u, c, 0);
        let h = group(&mut model, c, u, 1);
        let f_value = entry(&mut model, &f, 0, 0, 6);
        let g_value = entry(&mut model, &g, 0, 0, 1);
        let h_value = entry(&mut model, &h, 0, 1, 1);
        let bracket = ok(Bracket::build(
            &mut model,
            [(&f, &f_value), (&g, &g_value), (&h, &h_value)],
        ));
        assert_eq!(bracket.quotient.torsion(), [6]);
        assert_eq!(bracket.quotient.free_rank(), 0);
        assert_eq!(bracket.base.free[&0].rem_euclid(6), 1);
        let zero = Class::default();
        let Certificate::Excluded { detector, .. } = ok(bracket.certify(&mut model, &zero)) else {
            panic!("zero must be excluded");
        };
        assert_eq!(detector.modulus, Some(6));
        assert_eq!(detector.value, 5);
        assert_eq!(detector.functional, [(0, 1)].into());
        assert!(ok(
            bracket.contains(&mut model, &entry_for(&bracket.target, 1))
        ));
        let seven = entry_for(&bracket.target, 7);
        let Certificate::Member { u, v, z, w } = ok(bracket.certify(&mut model, &seven)) else {
            panic!("seven must be admitted");
        };
        assert_eq!(coefficient(&u, 1), 1);
        assert_eq!(coefficient(&v, 0) * 6 + bracket.base.free[&0], 7);
        assert_eq!(coefficient(&z, 0), 7);
        assert!(w.slots.is_empty());
    }

    fn entry_for(group: &Group, value: i128) -> Class {
        if group.free_rank() == 1 {
            return Class {
                free: [(0, value)].into(),
                ..Class::default()
            };
        }
        Class {
            torsion: [(0, value)].into(),
            ..Class::default()
        }
    }

    #[test]
    fn a_torsion_target_uses_native_relations_and_a_nonzero_final_primitive() {
        let mut model = Model::new();
        let unit = object(1);
        let first = cone(&mut model, 18);
        let last = cone(&mut model, 12);
        let u = ("U", &unit);
        let first = ("K18", &first);
        let last = ("K12", &last);
        let f = group(&mut model, u, u, 0);
        let g = group(&mut model, u, first, 0);
        let h = group(&mut model, first, last, 1);
        let f_value = entry(&mut model, &f, 0, 0, 18);
        let g_value = entry(&mut model, &g, 0, 0, 1);
        let h_value = entry(&mut model, &h, 0, 1, 1);
        let bracket = ok(Bracket::build(
            &mut model,
            [(&f, &f_value), (&g, &g_value), (&h, &h_value)],
        ));
        assert_eq!(bracket.target.torsion(), [12]);
        assert_eq!(bracket.quotient.torsion(), [6]);
        assert_eq!(bracket.base.torsion[&0].rem_euclid(6), 1);
        let candidate = if bracket.base.torsion[&0] == 1 { 7 } else { 1 };
        let candidate = entry_for(&bracket.target, candidate);
        let Certificate::Member { v, z, w, .. } = ok(bracket.certify(&mut model, &candidate))
        else {
            panic!("the other torsion representative must be admitted");
        };
        assert_eq!(coefficient(&v, 0), 1);
        assert_eq!(coefficient(&w, 1), 1);
        assert_eq!(coefficient(&z, 0) - candidate.torsion[&0], 12);
        let Certificate::Excluded { detector, .. } =
            ok(bracket.certify(&mut model, &Class::default()))
        else {
            panic!("zero must be excluded");
        };
        assert_eq!(detector.modulus, Some(6));
        assert_eq!(ok(detector.evaluate(&mut model, &[(0, 12)].into())), 0);
    }

    #[test]
    fn even_third_degree_subtracts_the_adjusted_right_filler() {
        let mut model = Model::new();
        let unit = object(1);
        let output = object(0);
        let first = cone(&mut model, 6);
        let u = ("U", &unit);
        let c = ("C", &first);
        let w = ("W", &output);
        let f = group(&mut model, u, u, 0);
        let g = group(&mut model, u, c, 0);
        let h = group(&mut model, c, w, 0);
        let f_value = entry(&mut model, &f, 0, 0, 6);
        let g_value = entry(&mut model, &g, 0, 0, 1);
        let h_value = entry(&mut model, &h, 0, 1, 1);
        let bracket = ok(Bracket::build(
            &mut model,
            [(&f, &f_value), (&g, &g_value), (&h, &h_value)],
        ));
        assert_eq!(bracket.target.grade().degree, -1);
        assert_eq!(bracket.indeterminacy, [Vector::from([(0, -6)])]);
        let seven = entry_for(&bracket.target, 7);
        let Certificate::Member { v, z, .. } = ok(bracket.certify(&mut model, &seven)) else {
            panic!("seven must be admitted");
        };
        assert_eq!(coefficient(&v, 0), -1);
        assert_eq!(coefficient(&z, 0), 7);
    }

    #[test]
    fn a_nonzero_second_composite_uses_the_other_indeterminacy_summand() {
        let mut model = Model::new();
        let unit = object(0);
        let complex = cone(&mut model, 6);
        let u = ("U", &unit);
        let c = ("C", &complex);
        let f = group(&mut model, u, c, 1);
        let g = group(&mut model, c, u, 0);
        let h = group(&mut model, u, u, 0);
        let f_value = entry(&mut model, &f, 0, 0, 1);
        let g_value = entry(&mut model, &g, 0, 1, 1);
        let h_value = entry(&mut model, &h, 0, 0, 6);
        let bracket = ok(Bracket::build(
            &mut model,
            [(&f, &f_value), (&g, &g_value), (&h, &h_value)],
        ));
        assert!(bracket.gf.slots.is_empty());
        assert!(bracket.u.slots.is_empty());
        assert_eq!(coefficient(&bracket.hg, 1), 6);
        assert_eq!(bracket.base.free[&0], -1);
        assert_eq!(bracket.indeterminacy, [Vector::from([(0, 6)])]);
        let Certificate::Member { u, v, z, .. } =
            ok(bracket.certify(&mut model, &entry_for(&bracket.target, 5)))
        else {
            panic!("five must be admitted");
        };
        assert_eq!(coefficient(&v, 0), 1);
        assert_eq!(coefficient(&u, 0), 1);
        assert_eq!(coefficient(&z, 0), 5);
    }

    #[test]
    fn zero_boundaries_free_detectors_and_each_nonzero_prior_are_distinguished() {
        let mut model = Model::new();
        let unit = object(1);
        let u = ("U", &unit);
        let f = group(&mut model, u, u, 0);
        let high = group(&mut model, u, u, 1);
        let zero = Class::default();
        let one = entry(&mut model, &f, 0, 0, 1);
        let bracket = ok(Bracket::build(
            &mut model,
            [(&f, &zero), (&f, &zero), (&high, &zero)],
        ));
        assert_eq!(bracket.quotient.free_rank(), 1);
        let Certificate::Excluded { detector, .. } = ok(bracket.certify(&mut model, &one)) else {
            panic!("one must be excluded from the zero bracket");
        };
        assert_eq!((detector.modulus, detector.value), (None, 1));
        let fillers = ok(ok(bracket.certify(&mut model, &zero)).fillers());
        assert!(fillers.iter().all(|cochain| cochain.slots.is_empty()));
        let error = Bracket::build(&mut model, [(&f, &one), (&f, &one), (&high, &zero)])
            .err()
            .unwrap();
        assert!(error.message.contains("g∘f"));
        let error = Bracket::build(&mut model, [(&high, &zero), (&f, &one), (&f, &one)])
            .err()
            .unwrap();
        assert!(error.message.contains("h∘g"));
    }

    #[test]
    fn degrees_use_the_actual_filler_shift_and_signed_subtraction_cancels_endpoints() {
        let mut model = Model::new();
        let a = Grade {
            twist: 1,
            ..grade("A", "B", i128::MAX - 1)
        };
        let b = Grade {
            twist: 2,
            ..grade("B", "C", 1)
        };
        let c = Grade {
            twist: 4,
            ..grade("C", "D", 1)
        };
        let output = ok(grades([&a, &b, &c]));
        assert_eq!(output.target.degree, i128::MAX);
        assert_eq!(output.target.twist, 7);
        assert!(grades([&b, &a, &c]).is_err());
        let c = Grade { degree: 2, ..c };
        assert!(grades([&a, &b, &c]).is_err());
        let extreme = Cochain::in_slot(0, [(vec![].into(), i128::MIN)].into());
        assert!(ok(signed_difference(&mut model, &extreme, &extreme, 0))
            .slots
            .is_empty());
    }
    #[test]
    fn genuinely_out_of_range_affine_weights_return_a_checked_error() {
        let mut model = Model::new();
        let quotient = ok(TrackedHomology::build(
            &mut model,
            [0, 1, 1],
            0,
            NAME,
            |_, side, _| {
                Ok(if side == Adjacent::Incoming {
                    [(0, 1)].into()
                } else {
                    Vector::new()
                })
            },
        ));
        let error = quotient
            .primitive_difference(
                &mut model,
                &[(0, i128::MAX)].into(),
                &[(0, i128::MIN)].into(),
            )
            .unwrap_err();
        assert!(
            error.message.contains("signed 128-bit coefficient range"),
            "{error}"
        );
    }
    #[test]
    fn paired_smith_readings_cancel_even_when_the_individual_readings_do_not_fit() {
        let mut model = Model::new();
        let quotient = ok(TrackedHomology::build(
            &mut model,
            [0, 2, 1],
            0,
            NAME,
            |_, side, _| {
                Ok(if side == Adjacent::Incoming {
                    [(0, 3), (1, -2)].into()
                } else {
                    Vector::new()
                })
            },
        ));
        let candidate = [(0, i128::MAX), (1, i128::MAX - 2)].into();
        let basepoint = [(0, i128::MAX - 3), (1, i128::MAX)].into();
        assert!(quotient.project(&mut model, &candidate).is_err());
        assert!(ok(
            quotient.equal_mod_boundaries(&mut model, &candidate, &basepoint)
        ));
        assert_eq!(
            ok(quotient.quotient_difference(&mut model, &candidate, &basepoint)),
            Class::default()
        );
        assert_eq!(
            ok(quotient.primitive_difference(&mut model, &candidate, &basepoint)),
            [(0, 1)].into()
        );
    }
}
