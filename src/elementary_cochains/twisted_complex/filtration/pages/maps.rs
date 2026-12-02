//! Filtered maps of integral pages, with signed differential and homotopy certificates.

use std::rc::Rc;

use super::{d, Cochain, Filtration, Grade, Page};
use crate::elementary_cochains::twisted_complex::{
    check_storage,
    morphisms::{signed_sum_is_zero, Grade as HomGrade, Hom},
    Grade as TwistedGrade,
};
use crate::error::{Error, Result};
use crate::integer_smith::tracked::Class;
use crate::model::{Model, MAX_SHOWN_BYTES};

const NAME: &str = "twisted filtration page map";

pub(crate) struct Endpoint {
    pub(crate) name: Rc<str>,
    pub(crate) object: Rc<str>,
    pub(crate) filtration: Rc<Filtration>,
}

pub(crate) struct Geometry {
    pub(crate) source: Endpoint,
    pub(crate) target: Endpoint,
    pub(crate) shift: i128,
}

impl Geometry {
    fn hom<'a>(&'a self, grade: &'a HomGrade) -> Result<Hom<'a>> {
        if grade.source != self.source.object || grade.target != self.target.object {
            return Err(invalid(
                "requires the named underlying filtration endpoints",
            ));
        }
        Hom::new(
            &self.source.filtration.twist,
            &self.target.filtration.twist,
            grade,
        )
    }

    pub(crate) fn map_grade(&self, map: &HomGrade, input: &Grade) -> Result<Grade> {
        self.hom(map)?;
        if input.name != self.source.name {
            return Err(invalid(
                "input page uses a different named source filtration",
            ));
        }
        let total = map.action_grade(&self.total_grade(input))?;
        let column = input
            .p
            .checked_add(self.shift)
            .ok_or_else(|| invalid("shifted column is out of range"))?;
        Grade::new(
            self.target.name.clone(),
            input.r,
            column,
            total.degree,
            total.twist,
        )
    }

    fn total_grade(&self, page: &Grade) -> TwistedGrade {
        TwistedGrade {
            name: self.source.object.clone(),
            degree: page.degree,
            twist: page.twist,
        }
    }

    fn validate_pages(&self, map: &HomGrade, source: &Page, target: &Page) -> Result<()> {
        if !Rc::ptr_eq(&source.filtration, &self.source.filtration)
            || !Rc::ptr_eq(&target.filtration, &self.target.filtration)
            || self.map_grade(map, &source.grade)? != target.grade
        {
            return Err(invalid("source or target page grade is incompatible"));
        }
        Ok(())
    }

    fn check_shift(
        &self,
        model: &mut Model,
        hom: Hom<'_>,
        value: &Cochain,
        bound: i128,
        label: &str,
    ) -> Result<()> {
        let source = &self.source.filtration.slot_levels;
        let target = &self.target.filtration.slot_levels;
        model.spend(1 + value.slots.len())?;
        for &(slot, _) in &value.slots {
            let (row, column) = hom.coordinates(slot)?;
            let shift = target[row] as i128 - source[column] as i128;
            if shift > bound {
                return Err(invalid(&format!(
                    "{label} entry ({row}, {column}) has filtration shift {shift} above bound {bound}"
                )));
            }
        }
        Ok(())
    }

    fn closed<'a>(
        &'a self,
        model: &mut Model,
        (grade, value): (&'a HomGrade, &Cochain),
        retained: usize,
    ) -> Result<Hom<'a>> {
        let hom = self.hom(grade)?;
        self.check_shift(model, hom, value, self.shift, "map")?;
        if !hom
            .differential_retained(model, value, retained)?
            .slots
            .is_empty()
        {
            return Err(invalid("requires a closed raw morphism"));
        }
        Ok(hom)
    }

    pub(crate) fn act(
        &self,
        model: &mut Model,
        (grade, map): (&HomGrade, &Cochain),
        source: &Page,
        target: &Page,
        class: &Class,
    ) -> Result<Class> {
        self.validate_pages(grade, source, target)?;
        let retained = source.cells() + target.cells();
        let hom = self.closed(model, (grade, map), retained)?;
        let chain = source.representative(model, class)?;
        let total = self.total_grade(&source.grade);
        let image = hom.act_retained(model, map, &total, &chain, retained)?;
        check_storage(retained + map.cells() + chain.cells() + image.cells())?;
        // A closed map with the support bound takes numerator cycles and
        // lower relations to their shifted windows. On upper boundaries,
        // moving it past D adds only the homogeneous degree sign.
        target.project(model, &image)
    }

    pub(crate) fn witness(
        &self,
        model: &mut Model,
        (grade, map): (&HomGrade, &Cochain),
        source: &Page,
        target: &Page,
        class: &Class,
    ) -> Result<String> {
        self.validate_pages(grade, source, target)?;
        let mut retained = source.cells() + target.cells() + map.cells();
        let hom = self.closed(model, (grade, map), retained)?;
        let source_d = Page::build_with_retained(
            model,
            source.filtration.clone(),
            source.grade.differential()?,
            retained,
        )?;
        retained += source_d.cells();
        check_storage(retained)?;
        let target_d = Page::build_with_retained(
            model,
            target.filtration.clone(),
            target.grade.differential()?,
            retained,
        )?;
        retained += target_d.cells();
        check_storage(retained)?;
        self.validate_pages(grade, &source_d, &target_d)?;
        let chain = source.representative(model, class)?;
        let dx = source.image(model, &chain, retained + chain.cells())?;
        let image = hom.act_retained(
            model,
            map,
            &self.total_grade(&source.grade),
            &chain,
            retained + dx.cells(),
        )?;
        retained += chain.cells() + dx.cells() + image.cells();
        let d_image = target.image(model, &image, retained)?;
        let image_d = hom.act_retained(
            model,
            map,
            &self.total_grade(&source_d.grade),
            &dx,
            retained + d_image.cells(),
        )?;
        let odd = grade.degree & 1 != 0;
        if !signed_sum_is_zero(model, &[(&d_image, false), (&image_d, !odd)], retained)? {
            return Err(invalid("signed raw differential identity did not verify"));
        }
        retained += d_image.cells() + image_d.cells();
        let image_class = target.project(model, &image)?;
        let left = target.differential(model, &target_d, &image_class)?;
        let dx_class = source_d.project(model, &dx)?;
        let right_chain = source_d.representative(model, &dx_class)?;
        let right_image = hom.act_retained(
            model,
            map,
            &self.total_grade(&source_d.grade),
            &right_chain,
            retained,
        )?;
        let right = target_d.project(model, &right_image)?;
        let signed_matches = if odd {
            left == target_d.negate_class(model, &right)?
        } else {
            left == right
        };
        if !signed_matches
            || target_d.project(model, &d_image)? != left
            || target_d.project(model, &image_d)? != right
        {
            return Err(invalid("signed page differential identity did not verify"));
        }
        let sign = if odd { -1 } else { 1 };
        report(&[&chain, &dx, &image, &d_image, &image_d], || {
            format!(
                "z {:?}, Dz {:?}, f(z) {:?}, D(f(z)) {:?}, f(Dz) {:?}, sign {sign}, d_r f class {left:?}, f d_r class {right:?}, signed identities verified = yes",
                chain.slots, dx.slots, image.slots, d_image.slots, image_d.slots,
            )
        })
    }

    pub(crate) fn homotopy(
        &self,
        model: &mut Model,
        [(f_grade, f), (g_grade, g), (w_grade, w)]: [(&HomGrade, &Cochain); 3],
        source: &Page,
        target: &Page,
        chain: &Cochain,
    ) -> Result<String> {
        self.validate_pages(f_grade, source, target)?;
        if f_grade != g_grade || f_grade.previous()? != *w_grade {
            return Err(invalid(
                "homotopy requires identical map grades and a cochain of degree k−1",
            ));
        }
        let mut retained =
            source.cells() + target.cells() + f.cells() + g.cells() + w.cells() + chain.cells();
        check_storage(retained)?;
        let f_hom = self.closed(model, (f_grade, f), retained)?;
        let g_hom = self.closed(model, (g_grade, g), retained)?;
        let w_hom = self.hom(w_grade)?;
        let lag = source.grade.r - 1;
        // Auxiliary cuts only select finite unsigned levels, so saturation
        // preserves the comparison at the extremes of signed columns.
        self.check_shift(model, w_hom, w, self.shift.saturating_add(lag), "homotopy")?;
        if !w_hom.differential_equals_difference(model, w, (f, g), retained)? {
            return Err(invalid("homotopy differential must equal f−g"));
        }
        let dx = source.image(model, chain, retained)?;
        let source_total = self.total_grade(&source.grade);
        let next = source_total.next()?;
        retained += dx.cells();
        let upper = act_formal(model, w_hom, w, &source_total, chain, retained)?;
        retained += upper.cells();
        let lower = w_hom.act_retained(model, w, &next, &dx, retained)?;
        retained += lower.cells();
        let q = target.grade.degree;
        let p = target.grade.p;
        let target_twist = target.grade.twist;
        // These are exactly the two denominator windows of E_r.
        let upper_cut = p.saturating_add(lag);
        let lower_cut = p.saturating_sub(1);
        let upper_d = check_window(
            model,
            target,
            &upper,
            q.checked_sub(1),
            [upper_cut, p],
            retained,
        )?;
        retained += upper_d.cells();
        let lower_d = check_window(
            model,
            target,
            &lower,
            Some(q),
            [lower_cut, target.grade.cutoff()],
            retained,
        )?;
        retained += lower_d.cells();
        let f_image = f_hom.act_retained(model, f, &source_total, chain, retained)?;
        retained += f_image.cells();
        let g_image = g_hom.act_retained(model, g, &source_total, chain, retained)?;
        let odd = f_grade.degree & 1 != 0;
        if !signed_sum_is_zero(
            model,
            &[
                (&f_image, false),
                (&g_image, true),
                (&upper_d, true),
                (&lower, !odd),
            ],
            retained,
        )? {
            return Err(invalid(
                "raw homotopy denominator decomposition did not verify",
            ));
        }
        let f_class = target.project(model, &f_image)?;
        if f_class != target.project(model, &g_image)? {
            return Err(invalid("induced page classes did not agree"));
        }
        let sign = if odd { -1 } else { 1 };
        report(
            &[
                chain, &dx, &upper, &upper_d, &lower, &lower_d, &f_image, &g_image,
            ],
            || {
                format!(
                "z {:?}, Dz {:?}, f(z) {:?}, g(z) {:?}, Wz {:?}, D(Wz) {:?}, W(Dz) {:?}, D(W(Dz)) {:?}, sign {sign}, upper column {upper_cut}, lower column {lower_cut}, target twist {target_twist}, class {f_class:?}, denominator and equality verified = yes",
                chain.slots, dx.slots, f_image.slots, g_image.slots, upper.slots, upper_d.slots, lower.slots, lower_d.slots,
            )
            },
        )
    }
}

fn act_formal(
    model: &mut Model,
    hom: Hom<'_>,
    map: &Cochain,
    source: &TwistedGrade,
    chain: &Cochain,
    retained: usize,
) -> Result<Cochain> {
    let degree = hom
        .grade()
        .degree
        .checked_add(source.degree as i128)
        .ok_or_else(|| invalid("formal homotopy degree is out of range"))?;
    if degree >= 0 {
        return hom.act_retained(model, map, source, chain, retained);
    }
    // Each summand shift and every intrinsic degree is nonnegative.
    // In a negative total degree no matrix term can meet an input term.
    model.spend(1 + map.slots.len() * (1 + chain.slots.len().max(1).ilog2() as usize))?;
    for &(slot, _) in &map.slots {
        let (_, column) = hom.coordinates(slot)?;
        if chain
            .slots
            .binary_search_by_key(&column, |(slot, _)| *slot)
            .is_ok()
        {
            return Err(invalid("nonzero action in a negative formal degree"));
        }
    }
    Ok(Cochain::default())
}

fn check_window(
    model: &mut Model,
    page: &Page,
    value: &Cochain,
    degree: Option<usize>,
    [cut, derivative_cut]: [i128; 2],
    retained: usize,
) -> Result<Cochain> {
    page.verify_filtration(
        value,
        cut,
        "homotopy term lies above its denominator column",
    )?;
    let output = if let Some(degree) = degree {
        d(
            model,
            &page.filtration,
            degree,
            page.grade.twist,
            value,
            retained,
        )?
    } else if value.slots.is_empty() {
        Cochain::default()
    } else {
        return Err(invalid("nonzero homotopy term in a negative formal degree"));
    };
    page.verify_filtration(
        &output,
        derivative_cut,
        "homotopy derivative lies above its denominator bound",
    )?;
    Ok(output)
}

fn report(chains: &[&Cochain], format: impl FnOnce() -> String) -> Result<String> {
    let cells: usize = chains.iter().map(|value| value.cells()).sum();
    if 512 + 44 * cells > MAX_SHOWN_BYTES {
        return Err(invalid("certificate exceeds the output limit"));
    }
    let text = format();
    if text.len() > MAX_SHOWN_BYTES {
        return Err(invalid("certificate exceeds the output limit"));
    }
    Ok(text)
}

fn invalid(message: &str) -> Error {
    Error::plain(format!("{NAME} {message}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains::twisted_complex::{eab, morphisms, Entry, Twist};
    use crate::q_koszul::Indices;

    fn ok<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn scalar(slot: usize, value: i128) -> Cochain {
        Cochain::in_slot(slot, [(vec![].into(), value)].into())
    }

    fn endpoint(
        model: &mut Model,
        [name, object]: [&str; 2],
        layout: &[(usize, usize)],
        levels: &[usize],
        entries: &[(usize, usize, i128)],
    ) -> Endpoint {
        let indices: Indices = [].into();
        let entries = entries
            .iter()
            .map(|&(row, column, coefficient)| Entry {
                row,
                column,
                grade: ok(eab::Grade::new(indices.clone(), 0, 0)),
                cochain: [(vec![].into(), coefficient)].into(),
            })
            .collect();
        let twist = Rc::new(ok(Twist::new(model, indices, layout.to_vec(), entries)));
        let filtration = Rc::new(ok(Filtration::new(model, twist, levels.to_vec())));
        Endpoint {
            name: name.into(),
            object: object.into(),
            filtration,
        }
    }

    fn duplicate(endpoint: &Endpoint, name: &str) -> Endpoint {
        Endpoint {
            name: name.into(),
            object: endpoint.object.clone(),
            filtration: endpoint.filtration.clone(),
        }
    }

    fn page(
        model: &mut Model,
        endpoint: &Endpoint,
        r: i128,
        p: i128,
        degree: usize,
        twist: usize,
    ) -> Page {
        let grade = ok(Grade::new(endpoint.name.clone(), r, p, degree, twist));
        ok(Page::build(model, endpoint.filtration.clone(), grade))
    }

    fn grade(geometry: &Geometry, degree: i128, twist: usize) -> HomGrade {
        HomGrade {
            source: geometry.source.object.clone(),
            target: geometry.target.object.clone(),
            degree,
            twist,
        }
    }

    #[test]
    fn delayed_homotopy_has_real_upper_and_lower_antecedents() {
        let mut model = Model::new();
        let source = endpoint(
            &mut model,
            ["F", "X"],
            &[(1, 0), (0, 0), (1, 0), (0, 0)],
            &[0, 3, 1, 5],
            &[(0, 1, 6), (2, 3, 1)],
        );
        let mut geometry = Geometry {
            target: duplicate(&source, "F"),
            source,
            shift: 0,
        };
        let map = grade(&geometry, 0, 0);
        let w_grade = grade(&geometry, -1, 0);
        let identity = ok(morphisms::identity(
            &mut model,
            &geometry.source.filtration.twist,
        ));
        let projection = ok(scalar(0, 1).add(&mut model, &scalar(5, 1)));
        let w = scalar(14, 1);
        let maps = [(&map, &identity), (&map, &projection), (&w_grade, &w)];
        let early = page(&mut model, &geometry.source, 4, 1, 1, 0);
        let class = ok(early.project(&mut model, &scalar(2, 1)));
        assert_ne!(class, Class::default());
        assert_eq!(
            ok(geometry.act(&mut model, (&map, &identity), &early, &early, &class)),
            class
        );
        assert_eq!(
            ok(geometry.act(&mut model, (&map, &projection), &early, &early, &class)),
            Class::default()
        );
        assert!(geometry
            .homotopy(&mut model, maps, &early, &early, &scalar(2, 1))
            .is_err_and(|error| error.message.contains("shift 4 above bound 3")));
        let late = page(&mut model, &geometry.source, 5, 1, 1, 0);
        let report = ok(geometry.homotopy(&mut model, maps, &late, &late, &scalar(2, 1)));
        assert!(
            report.contains("Wz [(3, [([], 1)])], D(Wz) [(2, [([], 1)])]"),
            "{report}"
        );
        assert!(
            report.contains("upper column 5, lower column 0"),
            "{report}"
        );
        assert!(geometry
            .homotopy(
                &mut model,
                [maps[0], maps[1], (&w_grade, &Cochain::default())],
                &late,
                &late,
                &scalar(2, 1)
            )
            .is_err_and(|error| error.message.contains("must equal f−g")));
        geometry.shift = 1;
        let source = page(&mut model, &geometry.source, 4, 5, 0, 0);
        let target = page(&mut model, &geometry.target, 4, 6, 0, 0);
        let report = ok(geometry.homotopy(&mut model, maps, &source, &target, &scalar(3, 1)));
        assert!(
            report.contains("Wz [], D(Wz) [], W(Dz) [(3, [([], 1)])]"),
            "{report}"
        );
        assert!(report.contains("lower column 5"), "{report}");
    }

    #[test]
    fn odd_map_sign_is_visible_before_the_integral_smith_target() {
        let mut model = Model::new();
        let source = endpoint(
            &mut model,
            ["F", "K"],
            &[(1, 0), (0, 0)],
            &[0, 3],
            &[(0, 1, 6)],
        );
        let target = endpoint(
            &mut model,
            ["G", "L"],
            &[(2, 0), (1, 0)],
            &[2, 5],
            &[(0, 1, 6)],
        );
        let mut geometry = Geometry {
            source,
            target,
            shift: 2,
        };
        let source_page = page(&mut model, &geometry.source, 3, 3, 0, 0);
        let target_page = page(&mut model, &geometry.target, 3, 5, 1, 0);
        let map = grade(&geometry, 1, 0);
        let f = ok(scalar(0, -1).add(&mut model, &scalar(3, 1)));
        let report = ok(geometry.witness(
            &mut model,
            (&map, &f),
            &source_page,
            &target_page,
            &ok(source_page.generator(0)),
        ));
        assert!(
            report.contains("D(f(z)) [(0, [([], 6)])], f(Dz) [(0, [([], -6)])], sign -1"),
            "{report}"
        );
        let b = page(&mut model, &geometry.source, 4, 0, 1, 0);
        assert_eq!(b.torsion(), &[6]);
        assert_eq!(ok(b.indexed_class(&mut model, 5)).torsion[&0], 5);
        geometry.shift = 1;
        let wrong = page(&mut model, &geometry.target, 3, 4, 1, 0);
        assert!(geometry
            .act(
                &mut model,
                (&map, &f),
                &source_page,
                &wrong,
                &ok(source_page.generator(0))
            )
            .is_err_and(|error| error.message.contains("shift 2 above bound 1")));
    }

    #[test]
    fn signed_shifts_and_character_are_checked_from_active_entries() {
        let mut model = Model::new();
        let indices: Indices = [4].into();
        let mut endpoint = |name: &str, object: &str, level, twist| {
            let twist = Rc::new(ok(Twist::new(
                &mut model,
                indices.clone(),
                vec![(0, twist)],
                Vec::new(),
            )));
            let filtration = Rc::new(ok(Filtration::new(&mut model, twist, vec![level])));
            Endpoint {
                name: name.into(),
                object: object.into(),
                filtration,
            }
        };
        let source = endpoint("F", "K", 4, 0);
        let target = endpoint("G", "L", 1, 1);
        let mut geometry = Geometry {
            source,
            target,
            shift: -3,
        };
        let source_page = page(&mut model, &geometry.source, 1, 4, 0, 0);
        let target_page = page(&mut model, &geometry.target, 1, 1, 0, 1);
        let chi = grade(&geometry, 0, 1);
        let f = Cochain::in_slot(0, [(vec![0].into(), 1)].into());
        assert_eq!(
            ok(geometry.act(
                &mut model,
                (&chi, &f),
                &source_page,
                &target_page,
                &ok(source_page.generator(0))
            )),
            ok(target_page.generator(0))
        );
        let mut other = chi.clone();
        other.target = "AnotherNamedCarrier".into();
        assert!(geometry.map_grade(&other, &source_page.grade).is_err());
        geometry.shift = i128::MIN;
        let empty_grade = ok(geometry.map_grade(&chi, &source_page.grade));
        let empty = ok(Page::build(
            &mut model,
            geometry.target.filtration.clone(),
            empty_grade,
        ));
        assert_eq!(
            ok(geometry.act(
                &mut model,
                (&chi, &Cochain::default()),
                &source_page,
                &empty,
                &ok(source_page.generator(0))
            )),
            Class::default()
        );
        assert!(geometry
            .act(
                &mut model,
                (&chi, &f),
                &source_page,
                &empty,
                &ok(source_page.generator(0))
            )
            .is_err());
        geometry.shift = i128::MAX;
        assert!(geometry.map_grade(&chi, &source_page.grade).is_err());
        geometry.shift = -3;
        let nonclosed = grade(&geometry, 0, 0);
        let wrong = page(&mut model, &geometry.target, 1, 1, 0, 0);
        assert!(geometry
            .act(
                &mut model,
                (&nonclosed, &f),
                &source_page,
                &wrong,
                &ok(source_page.generator(0))
            )
            .is_err_and(|error| error.message.contains("closed raw morphism")));
    }
}
