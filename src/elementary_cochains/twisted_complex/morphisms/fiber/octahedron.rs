//! Chain-level octahedra of composable twisted homotopy fibers.

use std::rc::Rc;

use super::{check_storage, eab, Cochain, Fiber, Grade, Hom, Twist};
use crate::elementary_cochains::twisted_complex::morphisms::{
    accumulate_composition, compose_retained, identity, Accumulators,
};
use crate::elementary_cochains::twisted_complex::MAX_SUMMANDS;
use crate::elementary_cochains::Support;
use crate::error::{Error, Result};
use crate::model::Model;

#[derive(Clone, Copy)]
pub(crate) enum Arrow {
    U,
    V,
    H,
    R,
    I,
    S,
}

impl Arrow {
    const ALL: [Self; 6] = [Self::U, Self::V, Self::H, Self::R, Self::I, Self::S];
    const NAMES: [&'static str; 6] = ["u", "v", "H", "R", "I", "S"];
}

struct Map {
    grade: Grade,
    value: Rc<Cochain>,
}

pub(crate) struct Octahedron {
    first: Rc<Fiber>,
    second: Rc<Fiber>,
    composite: Rc<Fiber>,
    nested: Rc<Fiber>,
    maps: [Map; 6],
}

impl Octahedron {
    pub(crate) fn build(
        model: &mut Model,
        first: Rc<Fiber>,
        second: Rc<Fiber>,
        composite_name: Rc<str>,
        nested_name: Rc<str>,
    ) -> Result<Self> {
        let (f_grade, f) = first.defining_map();
        let (g_grade, g) = second.defining_map();
        if f_grade.target != g_grade.source || !Rc::ptr_eq(first.target(), second.source()) {
            return Err(invalid(
                "requires composable defining morphisms with the same declared middle object",
            ));
        }
        if composite_name == nested_name
            || [&composite_name, &nested_name].into_iter().any(|name| {
                [
                    first.name(),
                    second.name(),
                    &f_grade.source,
                    &f_grade.target,
                    &g_grade.target,
                ]
                .contains(&name)
            })
        {
            return Err(invalid(
                "requires distinct fresh composite and nested fiber names",
            ));
        }

        let (a, b, c) = (
            first.source().summands().len(),
            first.target().summands().len(),
            second.target().summands().len(),
        );
        let n = c + b + 2 * a;
        if n > MAX_SUMMANDS {
            return Err(invalid(&format!(
                "nested fiber allows at most {MAX_SUMMANDS} summands"
            )));
        }

        let mut retained = first.cells() + second.cells();
        check_storage(retained)?;
        let f_hom = Hom::new(first.source(), first.target(), f_grade)?;
        let g_hom = Hom::new(second.source(), second.target(), g_grade)?;
        let gf = compose_retained(model, (f_hom, f), (g_hom, g), retained)?;
        check_storage(retained + gf.cells())?;
        let composite = Rc::new(Fiber::build(
            model,
            composite_name,
            first.source().clone(),
            second.target().clone(),
            f_grade.compose(g_grade)?,
            Rc::new(gf),
        )?);
        retained += composite.cells();
        check_storage(retained)?;

        let mut u = Matrix::new(first.object(), composite.object(), retained);
        u.block(model, (g_hom, g), 0, 0)?;
        u.diagonal(model, c, b, a, 1)?;
        let u = u.map(first.name(), composite.name(), 0, g_grade.twist, model)?;
        retained += u.value.cells();
        check_storage(retained)?;
        let nested = Rc::new(Fiber::build(
            model,
            nested_name,
            first.object().clone(),
            composite.object().clone(),
            u.grade.clone(),
            u.value.clone(),
        )?);
        retained += nested.cells();
        check_storage(retained)?;

        let mut v = Matrix::new(composite.object(), second.object(), retained);
        v.diagonal(model, 0, 0, c, 1)?;
        v.block(model, (f_hom, f), c, c)?;
        let v = v.map(composite.name(), second.name(), 0, 0, model)?;
        retained += v.value.cells();

        let mut h = Matrix::new(first.object(), second.object(), retained);
        h.diagonal(model, c, 0, b, 1)?;
        let h = h.map(first.name(), second.name(), -1, g_grade.twist, model)?;
        retained += h.value.cells();

        // N has its shifted composite-fiber slots (c,a), followed by
        // the source-fiber slots (b,a'). Preserve that actual ordering.
        let mut r = Matrix::new(nested.object(), second.object(), retained);
        r.diagonal(model, 0, 0, c, 1)?;
        r.block(model, (f_hom, f), c, c)?;
        r.diagonal(model, c, c + a, b, -1)?;
        let r = r.map(nested.name(), second.name(), -1, 0, model)?;
        retained += r.value.cells();

        let mut i = Matrix::new(second.object(), nested.object(), retained);
        i.diagonal(model, 0, 0, c, 1)?;
        i.diagonal(model, c + a, c, b, -1)?;
        let i = i.map(second.name(), nested.name(), 1, 0, model)?;
        retained += i.value.cells();

        let mut s = Matrix::new(nested.object(), nested.object(), retained);
        s.diagonal(model, c + a + b, c, a, 1)?;
        let s = s.map(nested.name(), nested.name(), -1, 0, model)?;
        retained += s.value.cells();

        let octahedron = Self {
            first,
            second,
            composite,
            nested,
            maps: [u, v, h, r, i, s],
        };
        octahedron.verify(model, retained)?;
        Ok(octahedron)
    }

    pub(crate) fn composite(&self) -> &Rc<Fiber> {
        &self.composite
    }

    pub(crate) fn nested(&self) -> &Rc<Fiber> {
        &self.nested
    }

    pub(crate) fn map(&self, arrow: Arrow) -> (&Grade, &Rc<Cochain>) {
        let map = &self.maps[arrow as usize];
        (&map.grade, &map.value)
    }

    pub(crate) fn registration_cells(&self) -> usize {
        let composite = self.composite();
        let nested = self.nested();
        // The nested fiber owns u already.
        43 + composite.object().cells()
            + composite.metadata_cells()
            + nested.object().cells()
            + nested.metadata_cells()
            + self.maps[1..]
                .iter()
                .map(|map| map.value.cells())
                .sum::<usize>()
    }

    fn hom(&self, arrow: Arrow) -> Result<(Hom<'_>, &Cochain)> {
        let (source, target) = match arrow {
            Arrow::U => (&self.first, &self.composite),
            Arrow::V => (&self.composite, &self.second),
            Arrow::H => (&self.first, &self.second),
            Arrow::R => (&self.nested, &self.second),
            Arrow::I => (&self.second, &self.nested),
            Arrow::S => (&self.nested, &self.nested),
        };
        let (grade, value) = self.map(arrow);
        let hom = Hom::new(source.object(), target.object(), grade)?;
        Ok((hom, value))
    }

    fn verify(&self, model: &mut Model, retained: usize) -> Result<()> {
        use Arrow::{H, I, R, S, U, V};
        let u = self.hom(U)?;
        let v = self.hom(V)?;
        let h = self.hom(H)?;
        let r = self.hom(R)?;
        let i = self.hom(I)?;
        let s = self.hom(S)?;
        for (name, map) in [("u", u), ("v", v), ("R", r), ("I", i)] {
            if !map
                .0
                .differential_retained(model, map.1, retained)?
                .slots
                .is_empty()
            {
                return Err(invalid(&format!("{name} is not closed")));
            }
        }
        if u.0.grade().compose(v.0.grade())? != h.0.grade().next()? {
            return Err(invalid("nullhomotopy has the wrong degree or character"));
        }
        let vu = compose_retained(model, u, v, retained)?;
        if h.0
            .differential_retained(model, h.1, retained + vu.cells())?
            != vu
        {
            return Err(invalid("∂H = v u failed on the actual matrices"));
        }
        drop(vu);

        let id_right = identity(model, self.second.object())?;
        if i.0.grade().compose(r.0.grade())? != identity_grade(self.second.name())
            || compose_retained(model, i, r, retained + id_right.cells())? != id_right
        {
            return Err(invalid("R I = id failed on the actual matrices"));
        }
        drop(id_right);

        let id_nested_grade = identity_grade(self.nested.name());
        if s.0.grade().next()? != id_nested_grade {
            return Err(invalid(
                "contraction homotopy has the wrong degree or character",
            ));
        }
        let id_nested = identity(model, self.nested.object())?;
        let output = Hom::new(self.nested.object(), self.nested.object(), &id_nested_grade)?;
        // I R and ∂S can contain opposite unrepresentable i128 terms.
        // Accumulate both in the same wide matrix before comparing to id.
        let mut sum = Accumulators::new(retained + id_nested.cells())?;
        accumulate_composition(model, &mut sum, output, r, i, false)?;
        s.0.accumulate_differential(model, s.1, &mut sum)?;
        if sum.finish(model)? != id_nested {
            return Err(invalid("I R + ∂S = id failed on the actual matrices"));
        }
        drop(id_nested);

        for (name, first, then) in [("S²", s, s), ("R S", s, r), ("S I", i, s)] {
            if !compose_retained(model, first, then, retained)?
                .slots
                .is_empty()
            {
                return Err(invalid(&format!(
                    "{name} did not vanish on the actual matrices"
                )));
            }
        }
        Ok(())
    }

    pub(crate) fn report(&self) -> String {
        let mut details = Vec::with_capacity(Arrow::ALL.len());
        for (arrow, name) in Arrow::ALL.into_iter().zip(Arrow::NAMES) {
            let (grade, _) = self.map(arrow);
            details.push(format!(
                "{name} {} -> {} (degree {}, twist {})",
                grade.source, grade.target, grade.degree, grade.twist
            ));
        }
        format!(
            "composite fiber {}, nested fiber {}, {}, ∂u = ∂v = ∂R = ∂I = 0, ∂H = v u, R I = id, I R + ∂S = id, S² = R S = S I = 0 verified",
            self.composite.name(),
            self.nested.name(),
            details.join(", ")
        )
    }
}

struct Matrix {
    terms: Vec<(usize, Support)>,
    columns: usize,
    rows: usize,
    width: usize,
    retained: usize,
}

impl Matrix {
    fn new(source: &Twist, target: &Twist, retained: usize) -> Self {
        Self {
            terms: Vec::new(),
            columns: source.summands().len(),
            rows: target.summands().len(),
            width: source.indices().len(),
            retained,
        }
    }

    fn push(
        &mut self,
        model: &mut Model,
        row: usize,
        column: usize,
        support: &Support,
    ) -> Result<()> {
        if row >= self.rows || column >= self.columns {
            return Err(invalid("matrix block position is out of range"));
        }
        self.retained += 2 + eab::cells(support);
        check_storage(self.retained)?;
        model.spend(1)?;
        self.terms
            .push((row * self.columns + column, support.clone()));
        Ok(())
    }

    fn block(
        &mut self,
        model: &mut Model,
        (hom, value): (Hom<'_>, &Cochain),
        row: usize,
        column: usize,
    ) -> Result<()> {
        for (slot, terms) in &value.slots {
            let (i, j) = hom.coordinates(*slot)?;
            self.push(model, row + i, column + j, terms)?;
        }
        Ok(())
    }

    fn diagonal(
        &mut self,
        model: &mut Model,
        row: usize,
        column: usize,
        size: usize,
        sign: i128,
    ) -> Result<()> {
        check_storage(self.retained + 2 + self.width)?;
        model.spend(1 + self.width)?;
        let unit: Support = [(vec![0; self.width].into(), sign)].into();
        for i in 0..size {
            self.push(model, row + i, column + i, &unit)?;
        }
        Ok(())
    }

    fn map(
        mut self,
        source: &Rc<str>,
        target: &Rc<str>,
        degree: i128,
        twist: usize,
        model: &mut Model,
    ) -> Result<Map> {
        model.spend(self.terms.len() * (1 + self.terms.len().max(1).ilog2() as usize))?;
        self.terms.sort_unstable_by_key(|(slot, _)| *slot);
        if self.terms.windows(2).any(|pair| pair[0].0 == pair[1].0) {
            return Err(invalid("matrix blocks overlap"));
        }
        Ok(Map {
            grade: Grade {
                source: source.clone(),
                target: target.clone(),
                degree,
                twist,
            },
            value: Rc::new(Cochain { slots: self.terms }),
        })
    }
}

fn identity_grade(name: &Rc<str>) -> Grade {
    Grade {
        source: name.clone(),
        target: name.clone(),
        degree: 0,
        twist: 0,
    }
}

fn invalid(reason: &str) -> Error {
    Error::plain(format!("elementary abelian fiber octahedron {reason}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::twisted_complex::{Entry, Grade as TwistedGrade, Group};
    use crate::integer_smith::tracked::Class;
    use crate::q_koszul::Indices;

    fn ok<T>(value: Result<T>) -> T {
        value.unwrap_or_else(|error| panic!("{error}"))
    }

    fn differentials(model: &mut Model, indices: &Indices, coefficient: i128) -> Rc<Twist> {
        let grade = ok(eab::Grade::new(indices.clone(), 0, 0));
        let entries = vec![Entry {
            row: 0,
            column: 1,
            grade,
            cochain: [(vec![0; indices.len()].into(), coefficient)].into(),
        }];
        Rc::new(ok(Twist::new(
            model,
            indices.clone(),
            vec![(1, 0), (0, 0)],
            entries,
        )))
    }

    fn make_fiber(
        model: &mut Model,
        name: &str,
        source: (&str, &Rc<Twist>),
        target: (&str, &Rc<Twist>),
        twist: usize,
        map: Cochain,
    ) -> Rc<Fiber> {
        let grade = Grade {
            source: source.0.into(),
            target: target.0.into(),
            degree: 0,
            twist,
        };
        Rc::new(ok(Fiber::build(
            model,
            name.into(),
            source.1.clone(),
            target.1.clone(),
            grade,
            Rc::new(map),
        )))
    }

    fn diagonal(values: &[i128]) -> Cochain {
        let stride = values.len();
        Cochain {
            slots: values
                .iter()
                .enumerate()
                .filter(|(_, c)| **c != 0)
                .map(|(i, &c)| (i * (stride + 1), [(vec![].into(), c)].into()))
                .collect(),
        }
    }

    fn gcd(mut x: i128, mut y: i128) -> i128 {
        while y != 0 {
            (x, y) = (y, x % y);
        }
        x
    }

    #[test]
    fn actual_matrices_verify_all_sixty_four_two_term_octahedra() {
        let mut model = Model::new();
        let widths: Indices = [].into();
        for a in [2, 3, 4, 6] {
            for b in [2, 3, 4, 6] {
                for c in [2, 3, 4, 6] {
                    model.reset_work();
                    let [x, y, z] = [a, b, c].map(|n| differentials(&mut model, &widths, n));
                    let ab = gcd(a, b);
                    let bc = gcd(b, c);
                    let f = make_fiber(
                        &mut model,
                        "Ff",
                        ("A", &x),
                        ("B", &y),
                        0,
                        diagonal(&[b / ab, a / ab]),
                    );
                    let g = make_fiber(
                        &mut model,
                        "Fg",
                        ("B", &y),
                        ("C", &z),
                        0,
                        diagonal(&[c / bc, b / bc]),
                    );
                    let result = ok(Octahedron::build(&mut model, f, g, "Fc".into(), "N".into()));
                    assert_eq!(result.nested().object().summands().len(), 8);
                }
            }
        }
    }

    #[test]
    fn both_defining_characters_can_be_nonzero_with_intrinsic_degree_one_terms() {
        let mut model = Model::new();
        let indices: Indices = [3].into();
        let [x, y, z] = [2, 6, 4].map(|n| differentials(&mut model, &indices, n));
        let twisted = |high, low| Cochain {
            slots: vec![
                (0, [(vec![0].into(), high)].into()),
                (2, [(vec![1].into(), 1)].into()),
                (3, [(vec![0].into(), low)].into()),
            ],
        };
        let f = make_fiber(&mut model, "Ff", ("A", &x), ("B", &y), 1, twisted(3, 1));
        let g = make_fiber(&mut model, "Fg", ("B", &y), ("C", &z), 1, twisted(2, 3));
        let result = ok(Octahedron::build(&mut model, f, g, "Fc".into(), "N".into()));
        assert_eq!(result.map(Arrow::H).0.twist, 1);
        assert_eq!(result.composite().defining_map().0.twist, 0);
        assert_eq!(result.composite().defining_map().1.slots.len(), 2);
        assert_eq!(
            result.nested().object().summands(),
            &[
                (3, 0),
                (2, 0),
                (2, 0),
                (1, 0),
                (2, 1),
                (1, 1),
                (1, 0),
                (0, 0)
            ],
        );
    }

    #[test]
    fn actual_induced_maps_give_the_nonsplit_z2_z4_z2_sequence() {
        let mut model = Model::new();
        let x = Rc::new(ok(Twist::new(&mut model, [].into(), vec![(1, 0)], vec![])));
        let f = make_fiber(&mut model, "Ff", ("A", &x), ("B", &x), 0, diagonal(&[2]));
        let g = make_fiber(&mut model, "Fg", ("B", &x), ("C", &x), 0, diagonal(&[2]));
        let result = ok(Octahedron::build(
            &mut model,
            f.clone(),
            g.clone(),
            "Fc".into(),
            "N".into(),
        ));
        let groups = [&f, result.composite(), &g]
            .map(|fiber| ok(Group::build(&mut model, fiber.object().clone(), 2, 0)));
        assert_eq!(groups[0].torsion(), &[2]);
        assert_eq!(groups[1].torsion(), &[4]);
        assert_eq!(groups[2].torsion(), &[2]);
        let expected_double = Class {
            free: Default::default(),
            torsion: [(0, 2)].into(),
        };
        let mut induce = |arrow, i: usize, j: usize, class: &Class| {
            let (hom, map) = ok(result.hom(arrow));
            let input_grade = TwistedGrade {
                name: hom.grade().source.clone(),
                degree: 2,
                twist: 0,
            };
            let input = ok(groups[i].representative(&mut model, class));
            let image = ok(hom.act(&mut model, map, &input_grade, &input));
            ok(groups[j].project(&mut model, &image))
        };
        assert_eq!(
            induce(Arrow::U, 0, 1, &ok(groups[0].generator(0))),
            expected_double
        );
        assert_eq!(
            induce(Arrow::V, 1, 2, &ok(groups[1].generator(0))),
            ok(groups[2].generator(0))
        );
        assert_eq!(induce(Arrow::V, 1, 2, &expected_double), Class::default());
    }

    #[test]
    fn contraction_audit_cancels_wide_terms_before_narrowing() {
        let mut model = Model::new();
        let x = Rc::new(ok(Twist::new(&mut model, [].into(), vec![(1, 0)], vec![])));
        let f = make_fiber(
            &mut model,
            "Ff",
            ("A", &x),
            ("B", &x),
            0,
            diagonal(&[i128::MIN]),
        );
        let g = make_fiber(&mut model, "Fg", ("B", &x), ("C", &x), 0, diagonal(&[0]));
        let result = ok(Octahedron::build(&mut model, f, g, "Fc".into(), "N".into()));
        let r = ok(result.hom(Arrow::R));
        let i = ok(result.hom(Arrow::I));
        assert!(compose_retained(&mut model, r, i, 0)
            .is_err_and(|error| { error.message.contains("signed i128 range") }));
    }

    #[test]
    fn names_and_endpoints_are_checked_separately_from_shapes() {
        let mut model = Model::new();
        let x = Rc::new(ok(Twist::new(&mut model, [].into(), vec![], vec![])));
        let f = make_fiber(
            &mut model,
            "Ff",
            ("A", &x),
            ("B", &x),
            0,
            Cochain::default(),
        );
        let wrong = make_fiber(
            &mut model,
            "Fg",
            ("D", &x),
            ("C", &x),
            0,
            Cochain::default(),
        );
        assert!(
            Octahedron::build(&mut model, f.clone(), wrong, "Fc".into(), "N".into())
                .is_err_and(|error| { error.message.contains("same declared middle object") })
        );
        let g = make_fiber(
            &mut model,
            "Fg",
            ("B", &x),
            ("C", &x),
            0,
            Cochain::default(),
        );
        assert!(
            Octahedron::build(&mut model, f.clone(), g.clone(), "Fg".into(), "N".into())
                .is_err_and(|error| { error.message.contains("fresh composite") })
        );
        let result = ok(Octahedron::build(&mut model, f, g, "Fc".into(), "N".into()));
        assert!(result.nested().object().summands().is_empty());
    }

    #[test]
    fn rejected_registration_does_not_publish_either_new_fiber() {
        use crate::error::Span;
        use crate::syntax::Label;

        let label = |text: &str| Label {
            text: text.to_owned(),
            span: Span { line: 1, column: 1 },
        };
        let mut model = Model::new();
        let x = Rc::new(ok(Twist::new(&mut model, [].into(), vec![], vec![])));
        let f = make_fiber(
            &mut model,
            "Ff",
            ("A", &x),
            ("B", &x),
            0,
            Cochain::default(),
        );
        let g = make_fiber(
            &mut model,
            "Fg",
            ("B", &x),
            ("C", &x),
            0,
            Cochain::default(),
        );
        let first = ok(Octahedron::build(
            &mut model,
            f.clone(),
            g.clone(),
            "Composite".into(),
            "Nested".into(),
        ));
        let existing = ok(Twist::new(&mut model, [].into(), vec![], vec![]));
        ok(model.define_eab_twist(label("Nested"), existing));
        assert!(model
            .define_eab_tw_octahedron(label("OctA"), &label("Composite"), &label("Nested"), first)
            .is_err());
        assert!(model.eab_twist(&label("Composite")).is_err());
        assert!(model.eab_tw_fiber(&label("Composite")).is_err());
        assert!(model.eab_tw_octahedron(&label("OctA")).is_err());

        let second = ok(Octahedron::build(
            &mut model,
            f,
            g,
            "Composite".into(),
            "FreshNested".into(),
        ));
        ok(model.define_eab_tw_octahedron(
            label("OctA"),
            &label("Composite"),
            &label("FreshNested"),
            second,
        ));
        let octahedron = ok(model.eab_tw_octahedron(&label("OctA")));
        let composite = ok(model.eab_twist(&label("Composite")));
        let nested = ok(model.eab_tw_fiber(&label("FreshNested")));
        assert!(Rc::ptr_eq(&composite, octahedron.composite().object()));
        assert!(Rc::ptr_eq(&nested, octahedron.nested()));
    }
}
