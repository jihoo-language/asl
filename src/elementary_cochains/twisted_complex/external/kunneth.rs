//! Integral tensor and Tor classes in the actual external cochain complex.

use std::collections::BTreeSet;

use super::{invalid, sign, sum_degrees, CrossSum, Product, NAME};
use crate::elementary_cochains::{check_storage, cohomology};
use crate::error::{Error, Result};
use crate::integer_smith::tracked::{Adjacent, Class, TrackedHomology};
use crate::integer_smith::Vector;
use crate::model::{Model, MAX_SHOWN_BYTES};
use crate::rv_qp_quad::Wide;

use super::super::{Cochain, Group, Witness};

const MAX_DEGREE_SPLITS: usize = 256;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct Address {
    pub(crate) degrees: [usize; 2],
    pub(crate) indices: [usize; 2],
}

impl Address {
    pub(crate) fn tor_degree(self) -> Result<usize> {
        let [p, q] = self.degrees;
        if p == 0 || q == 0 {
            return Err(Error::plain(format!(
                "{NAME} Tor requires positive degrees in both factors"
            )));
        }
        sum_degrees(p - 1, q)
    }
}

pub(crate) struct TorLift {
    pub(crate) cycle: Cochain,
    pub(crate) primitive: Cochain,
    pub(crate) class: Class,
    pub(crate) order: i128,
}

impl TorLift {
    fn cells(&self) -> usize {
        self.cycle.cells() + self.primitive.cells() + cohomology::class_cells(&self.class)
    }
}

struct Choice<'a> {
    address: Address,
    replacements: [Option<&'a Cochain>; 2],
}

#[derive(Clone, Copy, Eq, PartialEq)]
enum Kind {
    Tensor,
    Tor,
}

struct Image {
    kind: Kind,
    address: Address,
    order: Option<i128>,
    class: Class,
}

pub(crate) struct Kunneth {
    twist: usize,
    free_rank: usize,
    factors: Vec<i128>,
    images: Vec<Image>,
}

impl Kunneth {
    pub(crate) fn report(&self) -> Result<String> {
        let bytes = 256
            + 48 * self.factors.len()
            + self
                .images
                .iter()
                .map(|image| 256 + 64 * (image.class.free.len() + image.class.torsion.len()))
                .sum::<usize>();
        if bytes > MAX_SHOWN_BYTES {
            return Err(Error::plain(format!(
                "{NAME} Künneth report exceeds the output limit"
            )));
        }
        let images = self
            .images
            .iter()
            .map(|image| {
                let kind = if image.kind == Kind::Tensor {
                    "tensor"
                } else {
                    "Tor"
                };
                let [p, q] = image.address.degrees;
                let [i, j] = image.address.indices;
                let order = image
                    .order
                    .map_or_else(|| "free".to_owned(), |n| format!("order {n}"));
                format!(
                    "{kind} ({p}, {q}, {i}, {j}) {order} -> (free {:?}, torsion {:?})",
                    image.class.free, image.class.torsion
                )
            })
            .collect::<Vec<_>>();
        Ok(format!("target twist {}, free rank {}, torsion {:?}, images [{}], Smith map isomorphism verified",
            self.twist, self.free_rank, self.factors, images.join(", ")))
    }
}

pub(crate) fn compute(
    model: &mut Model,
    product: &Product,
    degree: usize,
    twists: [usize; 2],
) -> Result<Kunneth> {
    Ok(build(model, product, degree, twists, None)?.0)
}

pub(crate) fn tor(
    model: &mut Model,
    product: &Product,
    address: Address,
    twists: [usize; 2],
    replacements: [Option<&Cochain>; 2],
) -> Result<TorLift> {
    let degree = address.tor_degree()?;
    let choice = Choice {
        address,
        replacements,
    };
    let (_, selected) = build(model, product, degree, twists, Some(choice))?;
    selected.ok_or_else(|| {
        Error::plain(format!(
            "{NAME} selected indices must be torsion generators"
        ))
    })
}

fn splits(product: &Product, total: usize) -> Result<Vec<[usize; 2]>> {
    let [a, b] = product.factors();
    let Some(low) = a.summands().iter().map(|x| x.0).min() else {
        return Ok(Vec::new());
    };
    let Some(right_low) = b.summands().iter().map(|x| x.0).min() else {
        return Ok(Vec::new());
    };
    let Some(high) = total.checked_sub(right_low).filter(|&high| high >= low) else {
        return Ok(Vec::new());
    };
    if a.indices().is_empty() || b.indices().is_empty() {
        let degrees: BTreeSet<_> = if a.indices().is_empty() {
            a.summands()
                .iter()
                .map(|x| x.0)
                .filter(|&p| p <= total && !b.is_zero(total - p))
                .collect()
        } else {
            b.summands()
                .iter()
                .filter_map(|&(q, _)| total.checked_sub(q))
                .filter(|&p| !a.is_zero(p))
                .collect()
        };
        return Ok(degrees.into_iter().map(|p| [p, total - p]).collect());
    }
    if high - low >= MAX_DEGREE_SPLITS {
        return Err(Error::plain(format!(
            "{NAME} Künneth degree splits exceed the work limit"
        )));
    }
    Ok((low..=high).map(|p| [p, total - p]).collect())
}

fn build(
    model: &mut Model,
    product: &Product,
    degree: usize,
    twists: [usize; 2],
    choice: Option<Choice<'_>>,
) -> Result<(Kunneth, Option<TorLift>)> {
    let twist = product.axes().inflate(twists[0], twists[1])?;
    let tensor = splits(product, degree)?;
    let tor = splits(product, sum_degrees(degree, 1)?)?;
    let bases = tensor.capacity() + tor.capacity();
    model.spend(1 + bases)?;
    let external = product.storage()
        + 2 * bases
        + choice.as_ref().map_or(0, |choice| {
            choice
                .replacements
                .iter()
                .flatten()
                .map(|c| c.cells())
                .sum()
        });
    let target =
        Group::build_with_retained(model, product.target().clone(), degree, twist, external)?;
    let mut result = Kunneth {
        twist,
        free_rank: target.free_rank(),
        factors: target.torsion().to_vec(),
        images: Vec::new(),
    };
    let mut accumulated = result.factors.len();
    let mut selected: Option<TorLift> = None;
    for (kind, polys) in [(Kind::Tensor, tensor), (Kind::Tor, tor)] {
        for degrees in polys {
            if kind == Kind::Tor && degrees.contains(&0) {
                // Every degree-zero source cohomology is free.
                continue;
            }
            let original_cells = accumulated;
            let [a, b] = product.factors();
            let a = Group::build_with_retained(
                model,
                a.clone(),
                degrees[0],
                twists[0],
                target.cells() + accumulated,
            )?;
            let b = Group::build_with_retained(model, b.clone(), degrees[1], twists[1], a.cells())?;
            let lower = |group: &Group| {
                if kind == Kind::Tor {
                    group.free_rank()
                } else {
                    0
                }
            };
            for i in lower(&a)..count(&a) {
                for j in lower(&b)..count(&b) {
                    model.spend(1)?;
                    let order = pair_order(order(&a, i), order(&b, j));
                    let address = Address {
                        degrees,
                        indices: [i, j],
                    };
                    let supplied = choice
                        .as_ref()
                        .filter(|request| kind == Kind::Tor && request.address == address);
                    if order == Some(1) && supplied.is_none() {
                        continue;
                    }
                    let retained = b.cells() + accumulated - original_cells;
                    let class = if kind == Kind::Tensor {
                        tensor_class(model, product, &a, &b, &target, i, j, retained)?
                    } else {
                        let witness = tor_class(
                            model,
                            product,
                            &target,
                            &a,
                            &b,
                            address,
                            supplied.map_or([None, None], |request| request.replacements),
                            retained,
                        )?;
                        if Some(witness.order) != order {
                            return Err(invalid("the Tor class has the wrong divisor"));
                        }
                        if supplied.is_some() {
                            let class =
                                copy_class(model, &witness.class, retained + witness.cells())?;
                            accumulated += witness.cells();
                            selected = Some(witness);
                            class
                        } else {
                            witness.class
                        }
                    };
                    if class_order(&class, &result.factors)? != order {
                        return Err(invalid("a Künneth generator has the wrong exact order"));
                    }
                    if order == Some(1) {
                        continue;
                    }
                    accumulated += 10 + cohomology::class_cells(&class);
                    check_storage(b.cells() + accumulated - original_cells)?;
                    result.images.push(Image {
                        kind,
                        address,
                        order,
                        class,
                    });
                }
            }
        }
    }
    drop(target);
    if choice.is_some() && selected.is_none() {
        return Err(Error::plain(format!(
            "{NAME} selected indices must be torsion generators"
        )));
    }
    result.verify(model, external + accumulated)?;
    Ok((result, selected))
}

fn count(group: &Group) -> usize {
    group.free_rank() + group.torsion().len()
}

fn order(group: &Group, index: usize) -> Option<i128> {
    index
        .checked_sub(group.free_rank())
        .map(|i| group.torsion()[i])
}

fn gcd(mut x: i128, mut y: i128) -> i128 {
    while y != 0 {
        (x, y) = (y, x % y);
    }
    x
}

fn pair_order(left: Option<i128>, right: Option<i128>) -> Option<i128> {
    match (left, right) {
        (Some(a), Some(b)) => Some(gcd(a, b)),
        (left, right) => left.or(right),
    }
}

fn class_order(class: &Class, factors: &[i128]) -> Result<Option<i128>> {
    if !class.free.is_empty() {
        return Ok(None);
    }
    let mut result = 1;
    for (&i, &value) in &class.torsion {
        let factor = factors
            .get(i)
            .ok_or_else(|| invalid("invalid target torsion coordinate"))?;
        if !(1..*factor).contains(&value) {
            return Err(invalid("invalid target coefficient residue"));
        }
        let order = factor / gcd(*factor, value);
        result = (result / gcd(result, order))
            .checked_mul(order)
            .ok_or_else(crate::integer_smith::arithmetic)?;
    }
    Ok(Some(result))
}

fn copy_class(model: &mut Model, class: &Class, retained: usize) -> Result<Class> {
    let size = cohomology::class_cells(class);
    check_storage(retained + size)?;
    model.spend(size)?;
    Ok(Class {
        free: class.free.clone(),
        torsion: class.torsion.clone(),
    })
}

fn tensor_class(
    model: &mut Model,
    product: &Product,
    a: &Group,
    b: &Group,
    target: &Group,
    i: usize,
    j: usize,
    retained: usize,
) -> Result<Class> {
    let u = a.representative_retained(model, &a.generator(i)?, retained - a.cells())?;
    let retained = retained + u.cells();
    let v = b.representative_retained(model, &b.generator(j)?, retained - b.cells())?;
    let retained = retained + v.cells();
    let mut terms = CrossSum::new((target.degree, target.alpha), retained)?;
    product.accumulate(
        model,
        &mut terms,
        (a.degree, a.alpha, &u),
        (b.degree, b.alpha, &v),
        1,
    )?;
    let cycle = terms.finish(model)?;
    target.project_retained(model, &cycle, retained - target.cells())
}

struct TorInput<'a> {
    degree: usize,
    twist: usize,
    witness: Witness,
    replacement: Option<&'a Cochain>,
}

impl TorInput<'_> {
    fn primitive(&self) -> &Cochain {
        self.replacement.unwrap_or(&self.witness.primitive)
    }

    fn cells(&self) -> usize {
        self.witness.representative.cells() + self.witness.primitive.cells()
    }
}

fn tor_class(
    model: &mut Model,
    product: &Product,
    target: &Group,
    a: &Group,
    b: &Group,
    address: Address,
    replacements: [Option<&Cochain>; 2],
    retained: usize,
) -> Result<TorLift> {
    if address.tor_degree()? != target.degree {
        return Err(invalid("intrinsic Tor degree"));
    }
    let [i, j] = address.indices;
    let x = TorInput {
        degree: a.degree,
        twist: a.alpha,
        witness: a.witness_retained(model, i, retained - a.cells())?,
        replacement: replacements[0],
    };
    let y = TorInput {
        degree: b.degree,
        twist: b.alpha,
        witness: b.witness_retained(model, j, retained + x.cells() - b.cells())?,
        replacement: replacements[1],
    };
    let retained = retained + x.cells() + y.cells();
    check_storage(retained)?;
    for (terms, complex) in [(&x, &a.complex), (&y, &b.complex)] {
        if let Some(alternative) = terms.replacement {
            if !complex.differential_matches_scaled(
                model,
                terms.degree - 1,
                terms.twist,
                alternative,
                (&terms.witness.representative, terms.witness.order),
                retained,
            )? {
                return Err(Error::plain(format!(
                    "{NAME} supplied Tor primitive has the wrong differential"
                )));
            }
        }
    }
    let order = gcd(x.witness.order, y.witness.order);
    let grade = (target.degree, target.alpha);
    let cycle = tor_cycle(
        model,
        product,
        grade,
        [&x, &y],
        [x.primitive(), y.primitive()],
        order,
        retained,
    )?;
    let mut sum = CrossSum::new((grade.0 - 1, grade.1), retained + cycle.cells())?;
    product.accumulate(
        model,
        &mut sum,
        (x.degree - 1, x.twist, x.primitive()),
        (y.degree - 1, y.twist, y.primitive()),
        sign(x.degree - 1),
    )?;
    let primitive = sum.finish(model)?;
    let live = retained + cycle.cells() + primitive.cells();
    if !product.target().differential_matches_scaled(
        model,
        grade.0 - 1,
        grade.1,
        &primitive,
        (&cycle, order),
        live,
    )? {
        return Err(invalid(
            "the Tor order primitive failed its differential identity",
        ));
    }
    let class =
        target.project_retained(model, &cycle, retained + primitive.cells() - target.cells())?;
    if replacements.iter().any(Option::is_some) {
        verify_shift(
            model,
            product,
            target,
            [&x, &y],
            order,
            &cycle,
            live + cohomology::class_cells(&class),
        )?;
    }
    Ok(TorLift {
        cycle,
        primitive,
        class,
        order,
    })
}

fn tor_cycle(
    model: &mut Model,
    product: &Product,
    grade: (usize, usize),
    [x, y]: [&TorInput<'_>; 2],
    [left, right]: [&Cochain; 2],
    order: i128,
    retained: usize,
) -> Result<Cochain> {
    let mut sum = CrossSum::new(grade, retained)?;
    accumulate_left(
        model,
        product,
        &mut sum,
        x,
        y,
        left,
        y.witness.order / order,
    )?;
    accumulate_right(
        model,
        product,
        &mut sum,
        x,
        y,
        right,
        x.witness.order / order,
    )?;
    sum.finish(model)
}

fn accumulate_left(
    model: &mut Model,
    product: &Product,
    sum: &mut CrossSum,
    x: &TorInput<'_>,
    y: &TorInput<'_>,
    primitive: &Cochain,
    factor: i128,
) -> Result<()> {
    product.accumulate(
        model,
        sum,
        (x.degree - 1, x.twist, primitive),
        (y.degree, y.twist, &y.witness.representative),
        factor,
    )
}

fn accumulate_right(
    model: &mut Model,
    product: &Product,
    sum: &mut CrossSum,
    x: &TorInput<'_>,
    y: &TorInput<'_>,
    primitive: &Cochain,
    factor: i128,
) -> Result<()> {
    product.accumulate(
        model,
        sum,
        (x.degree, x.twist, &x.witness.representative),
        (y.degree - 1, y.twist, primitive),
        sign(x.degree - 1) * factor,
    )
}

fn verify_shift(
    model: &mut Model,
    product: &Product,
    target: &Group,
    [x, y]: [&TorInput<'_>; 2],
    order: i128,
    changed: &Cochain,
    retained: usize,
) -> Result<()> {
    let grade = (target.degree, target.alpha);
    let factors = [y.witness.order / order, x.witness.order / order];
    let original = [&x.witness.primitive, &y.witness.primitive];
    let mut observed = CrossSum::new(grade, retained)?;
    for (slot, support) in &changed.slots {
        observed.update(*slot, |sum| {
            for (powers, coefficient) in support.iter() {
                sum.insert(model, powers.clone(), Wide::from_i128(*coefficient))?;
            }
            Ok(())
        })?;
    }
    // Compare the actual cycle difference and its tensor expression directly
    // in the wide support. Neither difference is a requested cochain value.
    accumulate_left(
        model,
        product,
        &mut observed,
        x,
        y,
        original[0],
        -factors[0],
    )?;
    accumulate_right(
        model,
        product,
        &mut observed,
        x,
        y,
        original[1],
        -factors[1],
    )?;

    let mut expected = CrossSum::new(grade, retained + observed.cells)?;
    // Each replacement and its canonical primitive have already been checked
    // with the same differential; their difference is therefore closed.
    if let Some(replacement) = x.replacement {
        accumulate_left(model, product, &mut expected, x, y, replacement, factors[0])?;
        accumulate_left(
            model,
            product,
            &mut expected,
            x,
            y,
            original[0],
            -factors[0],
        )?;
    }
    if let Some(replacement) = y.replacement {
        accumulate_right(model, product, &mut expected, x, y, replacement, factors[1])?;
        accumulate_right(
            model,
            product,
            &mut expected,
            x,
            y,
            original[1],
            -factors[1],
        )?;
    }
    model.spend(observed.cells + expected.cells)?;
    if observed.slots.len() != expected.slots.len()
        || !observed
            .slots
            .iter()
            .zip(&expected.slots)
            .all(|((i, a), (j, b))| {
                i == j
                    && a.terms.len() == b.terms.len()
                    && a.terms.iter().zip(&b.terms).all(|((x, c), (y, d))| {
                        x == y && c.negative == d.negative && c.magnitude == d.magnitude
                    })
            })
    {
        return Err(invalid(
            "changing Tor primitives did not change the cycle by its tensor class",
        ));
    }
    Ok(())
}

impl Kunneth {
    fn verify(&self, model: &mut Model, retained: usize) -> Result<()> {
        let relations: Vec<_> = self
            .images
            .iter()
            .enumerate()
            .filter_map(|(i, image)| image.order.map(|order| (i, order)))
            .collect();
        let live = retained + 2 * relations.len();
        check_storage(live)?;
        // Compute the abstract source presentation's invariant factors.
        let domain = TrackedHomology::build(
            model,
            [0, self.images.len(), relations.len()],
            live,
            NAME,
            |_, side, i| {
                Ok(match side {
                    Adjacent::Outgoing => Vector::new(),
                    Adjacent::Incoming => [relations[i]].into(),
                })
            },
        )?;
        if domain.free_rank() != self.free_rank || domain.torsion() != self.factors {
            return Err(invalid(
                "the tensor and Tor presentation has the wrong invariant factors",
            ));
        }
        drop(domain);
        // In the target Smith coordinates, quotient by its old diagonal
        // relations and the actual image columns. Trivial cokernel proves
        // surjectivity. Equal invariant factors then prove injectivity too.
        let count = self.free_rank + self.factors.len();
        let cols = self.factors.len() + self.images.len();
        let cokernel =
            TrackedHomology::build(model, [0, count, cols], live, NAME, |model, side, j| {
                if side == Adjacent::Outgoing {
                    return Ok(Vector::new());
                }
                if let Some(&order) = self.factors.get(j) {
                    return Ok([(self.free_rank + j, order)].into());
                }
                let class = &self.images[j - self.factors.len()].class;
                model.spend(cohomology::class_cells(class))?;
                Ok(class
                    .free
                    .iter()
                    .map(|(&i, &x)| (i, x))
                    .chain(class.torsion.iter().map(|(&i, &x)| (self.free_rank + i, x)))
                    .collect())
            })?;
        if cokernel.free_rank() != 0 || !cokernel.torsion().is_empty() {
            return Err(invalid("the Künneth coordinate map is not surjective"));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elementary_cochains as eab;
    use crate::elementary_cochains::twisted_complex::{Entry, Twist};
    use std::rc::Rc;

    fn ok<T>(value: Result<T>) -> T {
        value.unwrap_or_else(|error| panic!("{error}"))
    }

    fn two(model: &mut Model, n: i128, free: bool) -> Rc<Twist> {
        let mut slots = vec![(1, 0), (0, 0)];
        if free {
            slots.push((0, 0));
        }
        let grade = ok(eab::Grade::new([].into(), 0, 0));
        let cochain = ok(eab::literal(model, &grade, vec![], n));
        Rc::new(ok(Twist::new(
            model,
            [].into(),
            slots,
            vec![Entry {
                row: 0,
                column: 1,
                grade,
                cochain,
            }],
        )))
    }

    fn address() -> Address {
        Address {
            degrees: [1, 1],
            indices: [0, 0],
        }
    }

    #[test]
    fn rank_zero_tensor_and_tor_match_all_small_gcds_and_actual_primitives() {
        let mut model = Model::new();
        for m in 2..=7 {
            for n in 2..=7 {
                let a = two(&mut model, m, false);
                let b = two(&mut model, n, false);
                let product = ok(Product::build(&mut model, a, b));
                let g = gcd(m, n);
                let expected = if g == 1 { Vec::new() } else { vec![g] };
                let first = ok(compute(&mut model, &product, 1, [0, 0]));
                let second = ok(compute(&mut model, &product, 2, [0, 0]));
                assert_eq!(first.factors, expected);
                assert_eq!(second.factors, expected);
                let witness = ok(tor(&mut model, &product, address(), [0, 0], [None, None]));
                assert_eq!(witness.order, g);
                assert_eq!(
                    witness.cycle.slots,
                    vec![
                        (1, [(vec![].into(), m / g)].into()),
                        (2, [(vec![].into(), n / g)].into())
                    ]
                );
                assert_eq!(
                    witness.primitive.slots,
                    vec![(3, [(vec![].into(), 1)].into())]
                );
            }
        }
    }

    #[test]
    fn a_changed_primitive_shifts_the_tor_class_by_a_nonzero_tensor_element() {
        let mut model = Model::new();
        let x = two(&mut model, 6, true);
        let y = two(&mut model, 10, false);
        let product = ok(Product::build(&mut model, x.clone(), y.clone()));
        let report = ok(compute(&mut model, &product, 1, [0, 0]));
        assert_eq!(report.factors, vec![2, 10]);
        assert!(ok(report.report()).contains("Smith map isomorphism verified"));
        let original = ok(tor(&mut model, &product, address(), [0, 0], [None, None]));
        let h = ok(Group::build(&mut model, x, 1, 0));
        let b = ok(Group::build(&mut model, y, 1, 0));
        let x_witness = ok(h.witness(&mut model, 0));
        let b_witness = ok(b.witness(&mut model, 0));
        let free = Cochain::in_slot(2, [(vec![].into(), 1)].into());
        let replacement = ok(x_witness.primitive.add(&mut model, &free));
        let other = ok(tor(
            &mut model,
            &product,
            address(),
            [0, 0],
            [Some(&replacement), None],
        ));
        let z = ok(Group::build(&mut model, product.target().clone(), 1, 0));
        let original = ok(z.negate_class(&mut model, &original.class));
        let delta = ok(z.add_classes(&mut model, &other.class, &original));
        assert_ne!(delta, Class::default());
        let actual_tensor =
            ok(product.cross(&mut model, (0, 0, &free), (1, 0, &b_witness.representative)));
        let expected = ok(actual_tensor.scale(&mut model, 5));
        assert_eq!(ok(z.project(&mut model, &expected)), delta);
        assert!(tor(&mut model, &product, address(), [0, 0], [Some(&free), None]).is_err());
    }
}
