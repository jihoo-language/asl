//! Integral Borel homology from the signed cellular chains and the periodic resolution.

use std::rc::Rc;

use super::Plumbing;
use crate::error::{Error, Result};
use crate::integer_smith::{self, Matrix, Smith, Track, Vector};
use crate::model::{Model, MAX_SHOWN_BYTES};

mod chains;
pub(crate) mod tate;
pub(crate) mod transfer;
use chains::check_storage;
pub(crate) use chains::{sublevel_chains, OrientedChains, TotalGroup, Twist};

#[derive(Debug, Default, Eq, PartialEq)]
pub(crate) struct Class {
    pub(crate) free: Vector,
    pub(crate) torsion: Vector,
}

pub(crate) struct Witness {
    pub(crate) order: i128,
    pub(crate) cycle: Vector,
    pub(crate) bounding: Vector,
}

pub(crate) struct Group {
    chains: Rc<OrientedChains>,
    twist: Twist,
    lower: TotalGroup,
    middle: TotalGroup,
    upper: TotalGroup,
    homology: TrackedHomology,
}

pub(crate) fn compute(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    copies: usize,
    height: i128,
    degree: usize,
    twist: Twist,
) -> Result<Group> {
    successor(degree)?;
    let chains = Rc::new(sublevel_chains(model, plumbing, k, copies, height)?);
    Group::build(model, chains, degree, twist)
}

impl Group {
    pub(crate) fn build(
        model: &mut Model,
        chains: Rc<OrientedChains>,
        degree: usize,
        twist: Twist,
    ) -> Result<Self> {
        let next_degree = successor(degree)?;
        let lower = chains.lower_group(model, degree)?;
        let middle = chains.group(model, degree)?;
        let upper = chains.group(model, next_degree)?;
        Self::from_bases(model, chains, [lower, middle, upper], twist)
    }

    fn from_bases(
        model: &mut Model,
        chains: Rc<OrientedChains>,
        [lower, middle, upper]: [TotalGroup; 3],
        twist: Twist,
    ) -> Result<Self> {
        let retained = chains.storage() + lower.storage() + middle.storage() + upper.storage();
        let dimensions = [
            lower.cells().len(),
            middle.cells().len(),
            upper.cells().len(),
        ];
        let homology = TrackedHomology::build(
            model,
            dimensions,
            retained,
            "Borel",
            |model, side, index| {
                let (source, target) = match side {
                    Adjacent::Outgoing => (&middle, &lower),
                    Adjacent::Incoming => (&upper, &middle),
                };
                chains.column(model, source, target, twist, index)
            },
        )?;
        Ok(Self {
            chains,
            twist,
            lower,
            middle,
            upper,
            homology,
        })
    }

    pub(crate) fn free_rank(&self) -> usize {
        self.homology.free_rank()
    }

    pub(crate) fn torsion(&self) -> &[i128] {
        self.homology.torsion()
    }

    fn storage(&self) -> usize {
        self.homology.cells
    }

    pub(crate) fn basis(&self) -> &TotalGroup {
        &self.middle
    }

    pub(crate) fn bounding_basis(&self) -> &TotalGroup {
        &self.upper
    }

    pub(crate) fn torsion_order(&self, index: usize) -> Result<i128> {
        self.homology.torsion_order(index)
    }

    pub(crate) fn project(&self, model: &mut Model, cycle: &Vector) -> Result<Class> {
        self.homology.project(model, cycle)
    }

    pub(crate) fn representative(&self, model: &mut Model, class: &Class) -> Result<Vector> {
        self.homology.representative(model, class)
    }

    pub(crate) fn torsion_witness(&self, model: &mut Model, index: usize) -> Result<Witness> {
        let order = self.torsion_order(index)?;
        let class = Class {
            free: Vector::new(),
            torsion: [(index, 1)].into(),
        };
        let cycle = self.representative(model, &class)?;
        let source = self
            .homology
            .incoming
            .columns
            .basis(self.homology.first_torsion + index);
        check_storage(self.storage() + 24 * (cycle.len() + source.len()))?;
        model.spend(source.len())?;
        let bounding = source.clone();

        if !self
            .chains
            .differential(model, &self.middle, &self.lower, self.twist, &cycle)?
            .is_empty()
        {
            return Err(witness_error());
        }
        // Unit coordinate in Z/n is an exact order certificate. Checking
        // it in the tracked Smith frame also detects a bad orientation
        // sign in the transport back to the cellular cycle.
        if self.project(model, &cycle)? != class {
            return Err(witness_error());
        }
        let mut boundary =
            self.chains
                .differential(model, &self.upper, &self.middle, self.twist, &bounding)?;
        self.homology.add(
            model,
            &mut boundary,
            &cycle,
            -order,
            6 * (cycle.len() + bounding.len()),
        )?;
        if !boundary.is_empty() {
            return Err(witness_error());
        }
        Ok(Witness {
            order,
            cycle,
            bounding,
        })
    }

    pub(crate) fn summary(&self) -> Result<String> {
        check_output(512 + 48 * self.torsion().len())?;
        Ok(format!(
            "chains {}, free rank {}, torsion {:?}",
            self.basis().cells().len(),
            self.free_rank(),
            self.torsion()
        ))
    }

    pub(crate) fn witness_report(&self, model: &mut Model, witness: &Witness) -> Result<String> {
        let count = witness.cycle.len() + witness.bounding.len();
        check_output(512 + 96 * count)?;
        model.spend(count)?;
        let format_chain = |basis: &TotalGroup, chain: &Vector| -> Vec<_> {
            chain
                .iter()
                .map(|(&index, &coefficient)| {
                    let (p, cell) = basis.cells()[index];
                    (p, cell, coefficient)
                })
                .collect()
        };
        let cycle = format_chain(self.basis(), &witness.cycle);
        let bounding = format_chain(self.bounding_basis(), &witness.bounding);
        Ok(format!(
            "order {}, cycle {cycle:?}, bounding {bounding:?}, verified = yes",
            witness.order
        ))
    }
}

#[derive(Clone, Copy, Eq, PartialEq)]
enum Adjacent {
    Outgoing,
    Incoming,
}

// The cellular complexes choose their own consecutive bases. Smith reduction
// sees only their sizes and signed incidence columns.
struct TrackedHomology {
    width: usize,
    outgoing: Smith,
    incoming: Smith,
    first_torsion: usize,
    kernel: usize,
    cells: usize,
    name: &'static str,
}

impl TrackedHomology {
    fn build(
        model: &mut Model,
        [lower_width, width, upper_width]: [usize; 3],
        retained: usize,
        name: &'static str,
        mut column: impl FnMut(&mut Model, Adjacent, usize) -> Result<Vector>,
    ) -> Result<Self> {
        check_storage(retained + 3 * lower_width + 21 * width)?;
        let mut outgoing = Matrix::new(model, lower_width, width)?;
        for index in 0..width {
            let column = column(model, Adjacent::Outgoing, index)?;
            check_storage(retained + outgoing.cells() + 18 * width + 18 * column.len())?;
            for (row, value) in column {
                outgoing.write(model, row, index, value)?;
            }
        }
        let outgoing = integer_smith::reduce(model, outgoing, Track::None, Track::Both)?;
        let rank = outgoing.factors.len();
        let kernel = width - rank;
        let retained = retained + smith_cells(&outgoing);

        // In the outgoing Smith frame, the last columns are an integral
        // basis of the cycle lattice. Express the next boundary in that
        // lattice before reducing it to find the torsion and free parts.
        let frames = 18 * kernel + 9 * upper_width;
        check_storage(retained + frames + 3 * (kernel + upper_width))?;
        let mut incoming = Matrix::new(model, kernel, upper_width)?;
        let noncycle = format!("plumbing total {name} boundary does not square to zero");
        for index in 0..upper_width {
            let column = column(model, Adjacent::Incoming, index)?;
            let coordinates =
                kernel_coordinates(model, &outgoing, width, &column, name, &noncycle)?;
            check_storage(
                retained + frames + incoming.cells() + 6 * column.len() + 12 * coordinates.len(),
            )?;
            for (row, value) in coordinates {
                incoming.write(model, row, index, value)?;
            }
        }
        let incoming = integer_smith::reduce(model, incoming, Track::Both, Track::Basis)?;
        let first_torsion = incoming.factors.partition_point(|&factor| factor == 1);
        let cells = retained + smith_cells(&incoming);
        check_storage(cells)?;
        Ok(Self {
            width,
            outgoing,
            incoming,
            first_torsion,
            kernel,
            cells,
            name,
        })
    }

    fn free_rank(&self) -> usize {
        self.kernel - self.incoming.factors.len()
    }

    fn torsion(&self) -> &[i128] {
        &self.incoming.factors[self.first_torsion..]
    }

    fn torsion_order(&self, index: usize) -> Result<i128> {
        self.torsion().get(index).copied().ok_or_else(|| {
            Error::plain(format!(
                "plumbing {} torsion index {index} is outside 0..{}",
                self.name,
                self.torsion().len()
            ))
        })
    }

    fn project(&self, model: &mut Model, cycle: &Vector) -> Result<Class> {
        check_storage(self.cells + 6 * (cycle.len() + 2 * self.kernel))?;
        let noncycle = format!("plumbing integral {} class requires a cycle", self.name);
        let coordinates = kernel_coordinates(
            model,
            &self.outgoing,
            self.width,
            cycle,
            self.name,
            &noncycle,
        )?;
        let mut result = Class::default();
        let boundary_rank = self.incoming.factors.len();
        for i in self.first_torsion..self.kernel {
            let value = dot(model, self.incoming.rows.coordinate(i), &coordinates)?;
            if i < boundary_rank {
                let residue = value.rem_euclid(self.incoming.factors[i]);
                if residue != 0 {
                    result.torsion.insert(i - self.first_torsion, residue);
                }
            } else if value != 0 {
                result.free.insert(i - boundary_rank, value);
            }
        }
        Ok(result)
    }

    fn representative(&self, model: &mut Model, class: &Class) -> Result<Vector> {
        let boundary_rank = self.incoming.factors.len();
        let mut coordinates = Vector::new();
        for (&index, &coefficient) in &class.torsion {
            let order = self.torsion_order(index)?;
            let row = self.incoming.rows.basis(self.first_torsion + index);
            self.add(
                model,
                &mut coordinates,
                row,
                coefficient.rem_euclid(order),
                0,
            )?;
        }
        for (&index, &coefficient) in &class.free {
            if index >= self.free_rank() {
                return Err(Error::plain(format!(
                    "plumbing {} free class index is out of range",
                    self.name
                )));
            }
            let row = self.incoming.rows.basis(boundary_rank + index);
            self.add(model, &mut coordinates, row, coefficient, 0)?;
        }

        let mut cycle = Vector::new();
        let rank = self.outgoing.factors.len();
        let live = 6 * coordinates.len();
        for (index, coefficient) in coordinates {
            let basis = self.outgoing.columns.basis(rank + index);
            self.add(model, &mut cycle, basis, coefficient, live)?;
        }
        Ok(cycle)
    }

    fn add(
        &self,
        model: &mut Model,
        target: &mut Vector,
        source: &Vector,
        factor: i128,
        retained: usize,
    ) -> Result<()> {
        check_storage(self.cells + retained + 6 * (target.len() + source.len()))?;
        integer_smith::add_scaled(model, target, source, factor)
    }
}

fn successor(degree: usize) -> Result<usize> {
    degree
        .checked_add(1)
        .ok_or_else(|| Error::plain("plumbing Borel total degree is out of range"))
}

fn smith_cells(smith: &Smith) -> usize {
    smith.rows.cells() + smith.columns.cells() + 2 * smith.factors.len()
}

#[cfg(test)]
const NONCYCLE: &str = "plumbing integral Borel class requires a cycle";

fn kernel_coordinates(
    model: &mut Model,
    smith: &Smith,
    width: usize,
    chain: &Vector,
    name: &str,
    noncycle: &str,
) -> Result<Vector> {
    if chain
        .last_key_value()
        .is_some_and(|(&index, _)| index >= width)
    {
        return Err(Error::plain(format!(
            "plumbing {name} chain index is out of range"
        )));
    }
    let rank = smith.factors.len();
    let mut coordinates = Vector::new();
    for i in 0..width {
        let value = dot(model, smith.columns.coordinate(i), chain)?;
        if value != 0 {
            if i < rank {
                return Err(Error::plain(noncycle));
            }
            check_storage(6 * (coordinates.len() + 1))?;
            coordinates.insert(i - rank, value);
        }
    }
    Ok(coordinates)
}

fn dot(model: &mut Model, a: &Vector, b: &Vector) -> Result<i128> {
    let (shorter, longer) = if a.len() < b.len() { (a, b) } else { (b, a) };
    model.spend(1 + shorter.len() * (1 + longer.len().max(1).ilog2() as usize))?;
    let mut sum = 0i128;
    for (index, &coefficient) in shorter {
        if let Some(&other) = longer.get(index) {
            let value = coefficient
                .checked_mul(other)
                .ok_or_else(integer_smith::arithmetic)?;
            sum = sum
                .checked_add(value)
                .ok_or_else(integer_smith::arithmetic)?;
        }
    }
    Ok(sum)
}

fn check_output(bytes: usize) -> Result<()> {
    check_report_size("Borel", bytes)
}

fn check_report_size(name: &str, bytes: usize) -> Result<()> {
    if bytes > MAX_SHOWN_BYTES {
        return Err(Error::plain(format!(
            "plumbing {name} report exceeds the output limit"
        )));
    }
    Ok(())
}

fn witness_error() -> Error {
    Error::plain("plumbing Borel torsion certificate failed verification")
}

#[cfg(test)]
mod tests {
    use super::*;

    const ELL_K: [i128; 5] = [0, 0, 0, 0, 1];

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

    fn prove_torsion(model: &mut Model, group: &Group) {
        for (index, &order) in group.torsion().iter().enumerate() {
            let witness = success(group.torsion_witness(model, index));
            assert_eq!(witness.order, order);
            let ds = success(group.chains.differential(
                model,
                &group.middle,
                &group.lower,
                group.twist,
                &witness.cycle,
            ));
            assert!(ds.is_empty());
            let boundary = success(group.chains.differential(
                model,
                &group.upper,
                &group.middle,
                group.twist,
                &witness.bounding,
            ));
            assert_eq!(
                boundary,
                witness
                    .cycle
                    .iter()
                    .map(|(&i, &a)| (i, order * a))
                    .collect()
            );
            assert_eq!(
                success(group.project(model, &witness.cycle)).torsion,
                [(index, 1)].into()
            );
            assert!(success(group.witness_report(model, &witness)).contains("verified = yes"));
        }
    }

    #[test]
    fn antipodal_fourfold_join_recovers_both_local_systems_on_rp3() {
        let mut model = Model::new();
        let plumbing = ell(&mut model);
        let chains = Rc::new(success(sublevel_chains(
            &mut model, &plumbing, &ELL_K, 4, 0,
        )));
        assert_eq!(chains.degrees.len(), 80);
        assert!(chains
            .reflection
            .iter()
            .enumerate()
            .all(|(index, &(image, _))| index != image));
        assert_eq!(chains.boundary[3], [(0, -1), (2, 1)]);
        for (twist, expected) in [
            (
                Twist::Trivial,
                [(1, false), (0, true), (0, false), (1, false), (0, false)],
            ),
            (
                Twist::Sign,
                [(0, true), (0, false), (0, true), (0, false), (0, false)],
            ),
        ] {
            for (degree, (free, torsion)) in expected.into_iter().enumerate() {
                model.reset_work();
                let group = success(Group::build(&mut model, chains.clone(), degree, twist));
                assert_eq!(group.free_rank(), free, "degree {degree}");
                assert_eq!(
                    group.torsion(),
                    if torsion { &[2i128][..] } else { &[] },
                    "degree {degree}"
                );
                prove_torsion(&mut model, &group);
                if free != 0 {
                    let class = Class {
                        free: [(0, -4)].into(),
                        torsion: Vector::new(),
                    };
                    let cycle = success(group.representative(&mut model, &class));
                    assert_eq!(success(group.project(&mut model, &cycle)), class);
                }
            }
            model.reset_work();
            let above = success(Group::build(&mut model, chains.clone(), 12, twist));
            assert_eq!(above.free_rank(), 0);
            assert!(above.torsion().is_empty());
        }
        for degree in 0usize..=4 {
            model.reset_work();
            let [lower, middle, upper] = [degree.checked_sub(1), Some(degree), Some(degree + 1)]
                .map(|total| {
                    success(TotalGroup::build(&mut model, &chains.degrees, total, |p| {
                        p == 0
                    }))
                });
            let ordinary = success(Group::from_bases(
                &mut model,
                chains.clone(),
                [lower, middle, upper],
                Twist::Trivial,
            ));
            assert_eq!(ordinary.free_rank(), usize::from(matches!(degree, 0 | 3)));
            assert!(ordinary.torsion().is_empty());
        }
    }

    #[test]
    fn fixed_point_and_reflected_interval_have_the_same_borel_homology() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(&mut model, &[-2], &[]));
        let point = Rc::new(success(sublevel_chains(&mut model, &plumbing, &[0], 1, 0)));
        let interval = Rc::new(success(sublevel_chains(&mut model, &plumbing, &[2], 1, 0)));
        assert_eq!(interval.degrees, [0, 0, 1]);
        assert_eq!(interval.boundary[2], [(0, -1), (1, 1)]);
        assert_eq!(interval.reflection, [(1, 1), (0, 1), (2, -1)]);
        let joined = success(sublevel_chains(&mut model, &plumbing, &[2], 2, 0));
        assert_eq!(joined.degrees[6], 2);
        assert_eq!(joined.reflection[6], (10, -1));
        assert_eq!(joined.boundary[6], [(2, 1), (4, -1), (5, 1)]);

        let degree_two = success(interval.group(&mut model, 2));
        let degree_one = success(interval.group(&mut model, 1));
        let column = success(interval.column(
            &mut model,
            &degree_two,
            &degree_one,
            Twist::Trivial,
            degree_two.coordinate(1, 2).unwrap(),
        ));
        assert_eq!(
            column,
            [
                (degree_one.coordinate(0, 2).unwrap(), 2),
                (degree_one.coordinate(1, 0).unwrap(), 1),
                (degree_one.coordinate(1, 1).unwrap(), -1),
            ]
            .into()
        );

        for (twist, sign) in [(Twist::Trivial, 1), (Twist::Sign, -1)] {
            assert_eq!(success(Twist::new(sign)).sign(), sign);
            for degree in [0, 1, 2, 3, 8, 9, usize::MAX - 1] {
                model.reset_work();
                let a = success(Group::build(&mut model, point.clone(), degree, twist));
                let b = success(Group::build(&mut model, interval.clone(), degree, twist));
                let torsion = (degree % 2 == 0) == (sign == -1);
                assert_eq!(a.free_rank(), usize::from(degree == 0 && sign == 1));
                assert_eq!(a.torsion(), if torsion { &[2i128][..] } else { &[] });
                assert_eq!((b.free_rank(), b.torsion()), (a.free_rank(), a.torsion()));
                prove_torsion(&mut model, &b);
                assert!(success(a.summary()).contains("free rank"));
            }
        }
        let group = success(Group::build(&mut model, interval, 1, Twist::Trivial));
        let edge = group.basis().coordinate(0, 2).unwrap();
        let error = group.project(&mut model, &[(edge, 1)].into()).unwrap_err();
        assert!(error.message.contains(NONCYCLE));
    }

    #[test]
    fn exchanged_points_are_rp0_and_empty_or_invalid_inputs_are_distinct() {
        let mut model = Model::new();
        let plumbing = ell(&mut model);
        let points = Rc::new(success(sublevel_chains(
            &mut model, &plumbing, &ELL_K, 1, 0,
        )));
        for twist in [Twist::Trivial, Twist::Sign] {
            for degree in 0..=4 {
                let group = success(Group::build(&mut model, points.clone(), degree, twist));
                assert_eq!(group.free_rank(), usize::from(degree == 0));
                assert!(group.torsion().is_empty());
                assert!(group.torsion_order(0).is_err());
            }
            let group = success(compute(
                &mut model,
                &plumbing,
                &ELL_K,
                usize::MAX,
                -1,
                2,
                twist,
            ));
            assert_eq!(group.free_rank(), 0);
            assert!(group.torsion().is_empty());
        }
        let odd = success(Plumbing::new(&mut model, &[-3], &[]));
        assert!(sublevel_chains(&mut model, &odd, &[1], 1, 0).is_err());
        assert!(sublevel_chains(&mut model, &plumbing, &ELL_K, 0, 0).is_err());
        assert!(sublevel_chains(&mut model, &plumbing, &[0; 5], 1, 0).is_err());
        assert!(compute(
            &mut model,
            &plumbing,
            &ELL_K,
            1,
            0,
            usize::MAX,
            Twist::Trivial
        )
        .is_err());
        assert!(Twist::new(0).is_err());
    }
}
