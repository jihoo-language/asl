use std::collections::BTreeMap;
use std::rc::Rc;

use super::{check_output, check_storage, sublevel_chains, successor, Class, Group};
use super::{OrientedChains, TotalGroup, Twist};
use crate::error::{Error, Result};
use crate::integer_smith::{self, Vector};
use crate::model::Model;
use crate::plumbing::Plumbing;
use crate::rv_qp_quad::Wide;

#[derive(Clone, Copy)]
pub(crate) enum Direction {
    Inclusion,
    Transfer,
}

pub(crate) struct Maps {
    fiber: Coordinates,
    borel: Coordinates,
    inclusion: Homomorphism,
    transfer: Homomorphism,
    reflection: Homomorphism,
}

pub(crate) fn compute(
    model: &mut Model,
    plumbing: &Plumbing,
    characteristic: &[i128],
    copies: usize,
    height: i128,
    degree: usize,
    twist: Twist,
) -> Result<Maps> {
    let next = successor(degree)?;
    let chains = Rc::new(sublevel_chains(
        model,
        plumbing,
        characteristic,
        copies,
        height,
    )?);
    let borel = Group::build(model, chains.clone(), degree, twist)?;
    let ordinary = [
        ordinary_basis(model, &chains, degree.checked_sub(1))?,
        ordinary_basis(model, &chains, Some(degree))?,
        ordinary_basis(model, &chains, Some(next))?,
    ];
    let fiber = Group::from_bases(model, chains.clone(), ordinary, Twist::Trivial)?;
    let live = fiber.storage() + borel.storage() - chains.storage();
    check_storage(live)?;
    let operator = Operators {
        chains: &chains,
        twist,
        live,
    };
    operator.audit_level(
        model,
        &fiber.middle,
        &fiber.lower,
        &borel.middle,
        &borel.lower,
        Some(&borel.upper),
    )?;
    operator.audit_level(
        model,
        &fiber.upper,
        &fiber.middle,
        &borel.upper,
        &borel.middle,
        None,
    )?;

    let inclusion = homology_map(model, &fiber, &borel, live, |model, chain| {
        operator.inclusion(model, &fiber.middle, &borel.middle, chain)
    })?;
    let live = live + inclusion.storage();
    let transfer = homology_map(model, &borel, &fiber, live, |model, chain| {
        operator.transfer(model, &borel.middle, &fiber.middle, chain)
    })?;
    let live = live + transfer.storage();
    let reflection = homology_map(model, &fiber, &fiber, live, |model, chain| {
        operator.reflect(model, &fiber.middle, &fiber.middle, chain)
    })?;
    let live = live + reflection.storage();
    let result = Maps {
        fiber: Coordinates::new(&fiber),
        borel: Coordinates::new(&borel),
        inclusion,
        transfer,
        reflection,
    };
    result.audit(model, twist, live)?;
    Ok(result)
}

impl Maps {
    pub(crate) fn entry(&self, direction: Direction, row: usize, column: usize) -> Result<i128> {
        match direction {
            Direction::Inclusion => self.inclusion.entry(row, column),
            Direction::Transfer => self.transfer.entry(row, column),
        }
    }

    pub(crate) fn report(&self, model: &mut Model) -> Result<String> {
        let entries = [&self.inclusion, &self.transfer, &self.reflection]
            .into_iter()
            .map(|map| map.rows.saturating_mul(map.columns.len().saturating_add(1)))
            .fold(0usize, usize::saturating_add);
        let moduli = self.fiber.torsion.len() + self.borel.torsion.len();
        check_output(
            240usize.saturating_add(48usize.saturating_mul(entries.saturating_add(moduli))),
        )?;
        model.spend(entries + moduli)?;
        Ok(format!(
            "fiber free rank {}, torsion {:?}, Borel free rank {}, torsion {:?}, inclusion {:?}, transfer {:?}, J {:?}, verified = yes",
            self.fiber.free,
            self.fiber.torsion,
            self.borel.free,
            self.borel.torsion,
            self.inclusion.dense(),
            self.transfer.dense(),
            self.reflection.dense(),
        ))
    }

    fn audit(&self, model: &mut Model, twist: Twist, live: usize) -> Result<()> {
        for (i, column) in self.transfer.columns.iter().enumerate() {
            let actual = self.inclusion.apply(model, &self.borel, column, live)?;
            let expected = combine(model, &self.borel, [(&unit(i), 2)], live)?;
            if actual != expected {
                return Err(identity_error("I T = 2 on Borel homology"));
            }
        }
        for (i, column) in self.inclusion.columns.iter().enumerate() {
            let actual = self.transfer.apply(model, &self.fiber, column, live)?;
            let expected = combine(
                model,
                &self.fiber,
                [(&unit(i), 1), (&self.reflection.columns[i], twist.sign())],
                live,
            )?;
            if actual != expected {
                return Err(identity_error("T I = 1 + epsilon J on ordinary homology"));
            }
        }
        Ok(())
    }
}

pub(crate) struct Witness {
    generator: usize,
    order: Option<i128>,
    cycle: Vec<(usize, usize, i128)>,
    norm: Vec<(usize, usize, i128)>,
    lift: Vec<(usize, usize, i128)>,
}

impl Witness {
    pub(crate) fn report(&self) -> String {
        let order = self.order.map_or_else(|| "free".into(), |n| n.to_string());
        format!(
            "generator {}, order {order}, cycle {:?}, IT {:?}, homotopy {:?}, dH = 2z - ITz verified = yes",
            self.generator, self.cycle, self.norm, self.lift,
        )
    }
}

pub(crate) fn witness(
    model: &mut Model,
    plumbing: &Plumbing,
    characteristic: &[i128],
    copies: usize,
    height: i128,
    degree: usize,
    twist: Twist,
    generator: usize,
) -> Result<Witness> {
    successor(degree)?;
    let chains = Rc::new(sublevel_chains(
        model,
        plumbing,
        characteristic,
        copies,
        height,
    )?);
    let group = Group::build(model, chains.clone(), degree, twist)?;
    let coordinates = Coordinates::new(&group);
    let class = coordinates.generator(generator, "Borel homology")?;
    let fiber = ordinary_basis(model, &chains, Some(degree))?;
    let live = group.storage() + fiber.storage();
    check_storage(live)?;
    let operator = Operators {
        chains: &chains,
        twist,
        live,
    };
    let cycle = group.representative(model, &class)?;
    let boundary = operator.boundary(model, &group.middle, &group.lower, &cycle)?;
    if !boundary.is_empty() || group.project(model, &cycle)? != class {
        return Err(identity_error("selected Borel generator"));
    }
    let ordinary = operator.transfer(model, &group.middle, &fiber, &cycle)?;
    let norm = operator.inclusion(model, &fiber, &group.middle, &ordinary)?;
    let lift = operator.shift(model, &group.middle, &group.upper, &cycle)?;
    let actual = operator.boundary(model, &group.upper, &group.middle, &lift)?;
    operator.verify_homotopy(model, &cycle, &norm, actual)?;
    let terms = cycle.len() + norm.len() + lift.len();
    check_storage(live + 12 * terms)?;
    check_output(140 + 96 * terms)?;
    model.spend(terms)?;
    Ok(Witness {
        generator,
        order: coordinates.modulus(generator),
        cycle: label(&group.middle, &cycle),
        norm: label(&group.middle, &norm),
        lift: label(&group.upper, &lift),
    })
}

fn ordinary_basis(
    model: &mut Model,
    chains: &OrientedChains,
    degree: Option<usize>,
) -> Result<TotalGroup> {
    TotalGroup::build(model, &chains.degrees, degree, |p| p == 0)
}

fn label(basis: &TotalGroup, chain: &Vector) -> Vec<(usize, usize, i128)> {
    chain
        .iter()
        .map(|(&index, &coefficient)| {
            let (p, cell) = basis.cells()[index];
            (p, cell, coefficient)
        })
        .collect()
}

struct Operators<'a> {
    chains: &'a OrientedChains,
    twist: Twist,
    live: usize,
}

impl Operators<'_> {
    fn boundary(
        &self,
        model: &mut Model,
        source: &TotalGroup,
        target: &TotalGroup,
        chain: &Vector,
    ) -> Result<Vector> {
        self.chains
            .differential(model, source, target, self.twist, chain)
    }

    fn inclusion(
        &self,
        model: &mut Model,
        source: &TotalGroup,
        target: &TotalGroup,
        chain: &Vector,
    ) -> Result<Vector> {
        self.reindex(model, source, target, chain, |p, cell| {
            Ok((p == 0).then_some((0, cell, 1)))
        })
    }

    fn reflect(
        &self,
        model: &mut Model,
        source: &TotalGroup,
        target: &TotalGroup,
        chain: &Vector,
    ) -> Result<Vector> {
        self.reindex(model, source, target, chain, |p, cell| {
            let (image, sign) = self.chains.reflection[cell];
            Ok((p == 0).then_some((0, image, i128::from(sign))))
        })
    }

    fn transfer(
        &self,
        model: &mut Model,
        source: &TotalGroup,
        target: &TotalGroup,
        chain: &Vector,
    ) -> Result<Vector> {
        let mut result = self.inclusion(model, source, target, chain)?;
        let reflected = self.reflect(model, source, target, chain)?;
        check_storage(self.live + 6 * (chain.len() + 2 * (result.len() + reflected.len())))?;
        integer_smith::add_scaled(model, &mut result, &reflected, self.twist.sign())?;
        Ok(result)
    }

    fn shift(
        &self,
        model: &mut Model,
        source: &TotalGroup,
        target: &TotalGroup,
        chain: &Vector,
    ) -> Result<Vector> {
        self.reindex(model, source, target, chain, |p, cell| {
            Ok(Some((successor(p)?, cell, 1)))
        })
    }

    fn reindex(
        &self,
        model: &mut Model,
        source: &TotalGroup,
        target: &TotalGroup,
        chain: &Vector,
        mut image: impl FnMut(usize, usize) -> Result<Option<(usize, usize, i128)>>,
    ) -> Result<Vector> {
        check_storage(self.live + 12 * chain.len())?;
        model.spend(chain.len() * (1 + chain.len().max(1).ilog2() as usize))?;
        let mut result = Vector::new();
        for (&index, &coefficient) in chain {
            let (p, cell) = *source.cells().get(index).ok_or_else(coordinate_error)?;
            if let Some((p, cell, sign)) = image(p, cell)? {
                let row = target.coordinate(p, cell).ok_or_else(coordinate_error)?;
                let value = coefficient
                    .checked_mul(sign)
                    .ok_or_else(integer_smith::arithmetic)?;
                if value != 0 && result.insert(row, value).is_some() {
                    return Err(coordinate_error());
                }
            }
        }
        Ok(result)
    }

    fn verify_homotopy(
        &self,
        model: &mut Model,
        source: &Vector,
        norm: &Vector,
        mut boundary: Vector,
    ) -> Result<()> {
        check_storage(self.live + 12 * (source.len() + norm.len() + boundary.len()))?;
        integer_smith::add_scaled(model, &mut boundary, norm, 1)?;
        integer_smith::add_scaled(model, &mut boundary, source, -2)?;
        if !boundary.is_empty() {
            return Err(identity_error("d H + H d = 2 - I T"));
        }
        Ok(())
    }

    fn audit_level(
        &self,
        model: &mut Model,
        fiber: &TotalGroup,
        fiber_lower: &TotalGroup,
        borel: &TotalGroup,
        borel_lower: &TotalGroup,
        borel_upper: Option<&TotalGroup>,
    ) -> Result<()> {
        for i in 0..fiber.cells().len() {
            let cell = unit(i);
            let included = self.inclusion(model, fiber, borel, &cell)?;
            let differential = self.boundary(model, fiber, fiber_lower, &cell)?;
            if self.boundary(model, borel, borel_lower, &included)?
                != self.inclusion(model, fiber_lower, borel_lower, &differential)?
            {
                return Err(identity_error("d I = I d"));
            }
            let mut expected = cell.clone();
            let reflected = self.reflect(model, fiber, fiber, &cell)?;
            integer_smith::add_scaled(model, &mut expected, &reflected, self.twist.sign())?;
            if self.transfer(model, borel, fiber, &included)? != expected {
                return Err(identity_error("T I = 1 + epsilon J on chains"));
            }
        }
        for i in 0..borel.cells().len() {
            let cell = unit(i);
            let transferred = self.transfer(model, borel, fiber, &cell)?;
            let differential = self.boundary(model, borel, borel_lower, &cell)?;
            if self.boundary(model, fiber, fiber_lower, &transferred)?
                != self.transfer(model, borel_lower, fiber_lower, &differential)?
            {
                return Err(identity_error("d T = T d"));
            }
            if let Some(upper) = borel_upper {
                // The vertical signs at p and p+1 cancel. On the resolution
                // direction opposite parities sum to two, except at p=0.
                let h = self.shift(model, borel, upper, &cell)?;
                let hd = self.shift(model, borel_lower, borel, &differential)?;
                let mut boundary = self.boundary(model, upper, borel, &h)?;
                integer_smith::add_scaled(model, &mut boundary, &hd, 1)?;
                let norm = self.inclusion(model, fiber, borel, &transferred)?;
                self.verify_homotopy(model, &cell, &norm, boundary)?;
            }
        }
        Ok(())
    }
}

struct Coordinates {
    free: usize,
    torsion: Vec<i128>,
}

impl Coordinates {
    fn new(group: &Group) -> Self {
        Self {
            free: group.free_rank(),
            torsion: group.torsion().to_vec(),
        }
    }

    fn len(&self) -> usize {
        self.free + self.torsion.len()
    }

    fn modulus(&self, row: usize) -> Option<i128> {
        row.checked_sub(self.free)
            .and_then(|i| self.torsion.get(i))
            .copied()
    }

    fn generator(&self, index: usize, domain: &str) -> Result<Class> {
        let mut class = Class::default();
        if index < self.free {
            class.free = unit(index);
        } else if index < self.len() {
            class.torsion = unit(index - self.free);
        } else {
            return Err(Error::plain(format!(
                "plumbing {domain} generator index {index} is outside 0..{}",
                self.len()
            )));
        }
        Ok(class)
    }

    fn flatten(&self, class: Class) -> Vector {
        let mut coordinates = class.free;
        coordinates.extend(
            class
                .torsion
                .into_iter()
                .map(|(i, value)| (i + self.free, value)),
        );
        coordinates
    }
}

struct Homomorphism {
    rows: usize,
    columns: Vec<Vector>,
    storage: usize,
}

impl Homomorphism {
    fn entry(&self, row: usize, column: usize) -> Result<i128> {
        if row >= self.rows || column >= self.columns.len() {
            return Err(Error::plain(format!(
                "plumbing Borel matrix entry ({row},{column}) is outside {} rows by {} columns",
                self.rows,
                self.columns.len(),
            )));
        }
        Ok(self.columns[column].get(&row).copied().unwrap_or(0))
    }

    fn storage(&self) -> usize {
        self.storage
    }

    fn dense(&self) -> Vec<Vec<i128>> {
        let mut rows = vec![vec![0; self.columns.len()]; self.rows];
        for (column, vector) in self.columns.iter().enumerate() {
            for (&row, &value) in vector {
                rows[row][column] = value;
            }
        }
        rows
    }

    fn apply(
        &self,
        model: &mut Model,
        target: &Coordinates,
        chain: &Vector,
        live: usize,
    ) -> Result<Vector> {
        combine(
            model,
            target,
            chain.iter().map(|(&i, &factor)| (&self.columns[i], factor)),
            live,
        )
    }
}

fn homology_map(
    model: &mut Model,
    source: &Group,
    target: &Group,
    live: usize,
    mut map: impl FnMut(&mut Model, &Vector) -> Result<Vector>,
) -> Result<Homomorphism> {
    let coordinates = Coordinates::new(source);
    let image = Coordinates::new(target);
    let mut storage = 4 * coordinates.len();
    check_storage(live + storage + coordinates.torsion.len() + image.torsion.len())?;
    let mut columns = Vec::with_capacity(coordinates.len());
    for i in 0..coordinates.len() {
        let class = coordinates.generator(i, "homology")?;
        let cycle = source.representative(model, &class)?;
        if source.project(model, &cycle)? != class {
            return Err(identity_error("source Smith generator"));
        }
        let mapped = map(model, &cycle)?;
        check_storage(live + storage + 6 * (cycle.len() + mapped.len()))?;
        let column = image.flatten(target.project(model, &mapped)?);
        storage += 6 * column.len();
        check_storage(live + storage)?;
        if let Some(order) = coordinates.modulus(i) {
            if !combine(model, &image, [(&column, order)], live + storage)?.is_empty() {
                return Err(identity_error(
                    "torsion relation in the induced homomorphism",
                ));
            }
        }
        columns.push(column);
    }
    Ok(Homomorphism {
        rows: image.len(),
        columns,
        storage,
    })
}

fn combine<'a>(
    model: &mut Model,
    coordinates: &Coordinates,
    terms: impl IntoIterator<Item = (&'a Vector, i128)>,
    live: usize,
) -> Result<Vector> {
    // A sum of signed products of i128 coefficients fits in nine limbs at
    // the storage-limited matrix widths. Reduce torsion only after summing.
    let mut sums = BTreeMap::<usize, Wide<9>>::new();
    for (column, factor) in terms {
        for (&row, &value) in column {
            model.spend(9 * (1 + sums.len().max(1).ilog2() as usize))?;
            check_storage(live + 20 * (sums.len() + 1))?;
            let sum = sums.entry(row).or_insert_with(|| Wide::from_i128(0));
            *sum = sum.add(Wide::product(value, factor))?;
        }
    }
    let mut result = Vector::new();
    for (row, sum) in sums {
        let value = if let Some(order) = coordinates.modulus(row) {
            let (_, residue) = sum.magnitude.divide(model, order as u128)?;
            if sum.negative && residue != 0 {
                order - residue as i128
            } else {
                residue as i128
            }
        } else {
            sum.signed().ok_or_else(integer_smith::arithmetic)?
        };
        if value != 0 {
            result.insert(row, value);
        }
    }
    Ok(result)
}

fn unit(index: usize) -> Vector {
    [(index, 1)].into()
}

fn identity_error(identity: &str) -> Error {
    Error::plain(format!(
        "plumbing Borel transfer failed verification of {identity}"
    ))
}

fn coordinate_error() -> Error {
    Error::plain("plumbing Borel transfer has an invalid chain coordinate")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn ell(model: &mut Model) -> Plumbing {
        success(Plumbing::new(
            model,
            &[-2, -2, -2, -2, -3],
            &[[0, 1], [0, 2], [0, 3], [0, 4]],
        ))
    }

    #[test]
    fn antipodal_rp3_and_twisted_rp2_have_signed_top_transfer() {
        let mut model = Model::new();
        let plumbing = ell(&mut model);
        let k = [0, 0, 0, 0, 1];
        for (copies, degree, twist, reflection) in
            [(4, 3, Twist::Trivial, 1), (3, 2, Twist::Sign, -1)]
        {
            model.reset_work();
            let maps = success(compute(&mut model, &plumbing, &k, copies, 0, degree, twist));
            assert_eq!((maps.fiber.free, maps.borel.free), (1, 1));
            assert!(maps.fiber.torsion.is_empty() && maps.borel.torsion.is_empty());
            let i = success(maps.entry(Direction::Inclusion, 0, 0));
            let t = success(maps.entry(Direction::Transfer, 0, 0));
            assert_eq!((i.abs(), t.abs(), i * t), (2, 1, 2));
            assert_eq!(maps.reflection.dense(), vec![vec![reflection]]);
            model.reset_work();
            let cert = success(witness(
                &mut model, &plumbing, &k, copies, 0, degree, twist, 0,
            ));
            assert!(cert.order.is_none());
            assert!(!cert.cycle.is_empty() && !cert.norm.is_empty() && !cert.lift.is_empty());
        }
    }

    #[test]
    fn free_orbit_and_torsion_retain_distinct_smith_coordinates() {
        let mut model = Model::new();
        let plumbing = ell(&mut model);
        let k = [0, 0, 0, 0, 1];
        let maps = success(compute(&mut model, &plumbing, &k, 1, 0, 0, Twist::Trivial));
        assert_eq!((maps.fiber.free, maps.borel.free), (2, 1));
        assert_eq!(maps.transfer.dense(), vec![vec![1], vec![1]]);
        assert_eq!(maps.reflection.dense(), vec![vec![0, 1], vec![1, 0]]);
        let signed = success(compute(&mut model, &plumbing, &k, 1, 0, 0, Twist::Sign));
        let rows = signed.transfer.dense();
        assert_eq!(rows[0][0].abs(), 1);
        assert_eq!(rows[0][0], -rows[1][0]);

        let fixed = success(Plumbing::new(&mut model, &[-2], &[]));
        for (degree, twist) in [(1, Twist::Trivial), (0, Twist::Sign)] {
            let maps = success(compute(&mut model, &fixed, &[0], 1, 0, degree, twist));
            assert_eq!(maps.borel.torsion, [2]);
            assert!(maps.transfer.columns[0].is_empty());
            let cert = success(witness(&mut model, &fixed, &[0], 1, 0, degree, twist, 0));
            assert_eq!(cert.order, Some(2));
            assert_eq!(cert.cycle, [(degree, 0, 1)]);
            assert_eq!(cert.lift, [(degree + 1, 0, 1)]);
            assert!(cert.norm.is_empty());
        }
    }

    #[test]
    fn empty_groups_and_large_modular_products_are_exact() {
        let mut model = Model::new();
        let point = success(Plumbing::new(&mut model, &[-2], &[]));
        let maps = success(compute(&mut model, &point, &[0], 1, -1, 0, Twist::Trivial));
        assert_eq!((maps.fiber.len(), maps.borel.len()), (0, 0));
        assert!(maps.entry(Direction::Inclusion, 0, 0).is_err());
        assert!(witness(&mut model, &point, &[0], 1, -1, 0, Twist::Trivial, 0).is_err());
        assert!(compute(&mut model, &point, &[0], 1, 0, usize::MAX, Twist::Trivial).is_err());
        assert!(Twist::new(0).is_err());
        let order = i128::MAX;
        let coordinates = Coordinates {
            free: 0,
            torsion: vec![order],
        };
        let residue = [(0, order - 1)].into();
        assert_eq!(
            success(combine(
                &mut model,
                &coordinates,
                [(&residue, order - 1)],
                0
            )),
            unit(0)
        );
        let free = Coordinates {
            free: 1,
            torsion: Vec::new(),
        };
        let maximum = [(0, i128::MAX)].into();
        let minimum = [(0, i128::MIN)].into();
        assert_eq!(
            success(combine(
                &mut model,
                &free,
                [(&maximum, i128::MAX), (&maximum, -i128::MAX), (&minimum, 1)],
                0,
            )),
            minimum
        );
        assert!(combine(&mut model, &free, [(&maximum, 2)], 0).is_err());
    }
}
