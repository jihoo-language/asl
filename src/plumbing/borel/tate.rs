//! Complete integral C2 resolution on the same oriented plumbing chains.

use std::rc::Rc;

use super::{
    check_report_size, check_storage, sublevel_chains, Adjacent, Class, OrientedChains,
    TrackedHomology, Twist,
};
use crate::error::{Error, Result};
use crate::integer_smith::{self, Vector};
use crate::model::Model;
use crate::plumbing::Plumbing;

pub(crate) mod localization;

pub(crate) struct Group {
    chains: Rc<OrientedChains>,
    homology: TrackedHomology,
    degree: i128,
    twist: Twist,
}

pub(crate) fn compute(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    copies: usize,
    height: i128,
    degree: i128,
    twist: Twist,
) -> Result<Group> {
    let chains = Rc::new(sublevel_chains(model, plumbing, k, copies, height)?);
    Group::build(model, chains, degree, twist)
}

impl Group {
    fn build(
        model: &mut Model,
        chains: Rc<OrientedChains>,
        degree: i128,
        twist: Twist,
    ) -> Result<Self> {
        let count = chains.degrees.len();
        let retained = chains.storage();
        check_storage(retained + 24 * count)?;
        let periodic = Periodic {
            chains: &chains,
            twist,
            retained,
        };
        periodic.audit(model)?;

        // Each of C_(n-1), C_n and C_(n+1) has one coordinate per cell.
        // Neither adjoining integer needs to be representable as an i128.
        let odd = degree % 2 != 0;
        let homology =
            TrackedHomology::build(model, [count; 3], retained, "Tate", |model, side, index| {
                periodic.column(
                    model,
                    if side == Adjacent::Outgoing {
                        odd
                    } else {
                        !odd
                    },
                    index,
                )
            })?;
        if homology.free_rank() != 0 || homology.torsion().iter().any(|&factor| factor != 2) {
            return Err(Error::plain(
                "plumbing Tate Smith groups failed the verified two-torsion identity",
            ));
        }
        Ok(Self {
            chains,
            homology,
            degree,
            twist,
        })
    }

    pub(crate) fn rank(&self) -> usize {
        self.homology.torsion().len()
    }

    pub(crate) fn summary(&self) -> Result<String> {
        check_report_size("Tate", 256 + 4 * self.rank())?;
        Ok(format!(
            "chains {}, free rank 0, torsion {:?}, period 2, contraction and sign shift verified = yes",
            self.chains.degrees.len(), self.homology.torsion()
        ))
    }

    pub(crate) fn witness_report(&self, model: &mut Model, index: usize) -> Result<String> {
        let cycle = self.cycle(model, index)?;
        check_report_size("Tate", 256 + 240 * cycle.len())?;
        model.spend(2 * cycle.len())?;
        let label = |shift| {
            let terms: Vec<_> = cycle
                .iter()
                .map(|(&cell, &coefficient)| {
                    let p = resolution_degree(self.degree, self.chains.degrees[cell], shift);
                    format!("({p}, {cell}, {coefficient})")
                })
                .collect();
            format!("[{}]", terms.join(", "))
        };
        Ok(format!(
            "order 2, cycle {}, shift {}, nonboundary and dS(z) = 2z verified = yes",
            label(false),
            label(true)
        ))
    }

    fn cycle(&self, model: &mut Model, index: usize) -> Result<Vector> {
        self.homology.torsion_order(index)?;
        let class = Class {
            free: Vector::new(),
            torsion: [(index, 1)].into(),
        };
        let cycle = self.homology.representative(model, &class)?;
        let periodic = Periodic {
            chains: &self.chains,
            twist: self.twist,
            retained: self.homology.cells,
        };
        let odd = self.degree % 2 != 0;
        if !periodic.differential(model, odd, &cycle)?.is_empty()
            || self.homology.project(model, &cycle)? != class
        {
            return Err(witness_error());
        }
        // The shift sends (p,c) to (p+1,c), with the same cell coordinate
        // and sign. Its differential uses the opposite total parity.
        let mut boundary = periodic.differential(model, !odd, &cycle)?;
        check_storage(periodic.retained + 12 * (cycle.len() + boundary.len()))?;
        integer_smith::add_scaled(model, &mut boundary, &cycle, -2)?;
        if !boundary.is_empty() {
            return Err(witness_error());
        }
        Ok(cycle)
    }
}

struct Periodic<'a> {
    chains: &'a OrientedChains,
    twist: Twist,
    retained: usize,
}

impl Periodic<'_> {
    fn column(&self, model: &mut Model, odd: bool, index: usize) -> Result<Vector> {
        let &q = self
            .chains
            .degrees
            .get(index)
            .ok_or_else(coordinate_error)?;
        let faces = &self.chains.boundary[index];
        let terms = faces.len() + 2;
        check_storage(self.retained + 6 * terms)?;
        model.spend(terms * (1 + terms.ilog2() as usize))?;
        let sign = if odd { -parity_sign(q) } else { parity_sign(q) };
        let mut boundary: Vector = faces
            .iter()
            .map(|&(face, coefficient)| (face, sign * i128::from(coefficient)))
            .collect();

        // The vertical faces have dimension q-1. The two horizontal terms
        // have dimension q and can coincide only at a fixed cell.
        let (image, orientation) = self.chains.reflection[index];
        let reflected = sign * self.twist.sign() * i128::from(orientation);
        if index != image {
            boundary.insert(index, 1);
            boundary.insert(image, reflected);
        } else if reflected == 1 {
            boundary.insert(index, 2);
        }
        Ok(boundary)
    }

    fn differential(&self, model: &mut Model, odd: bool, chain: &Vector) -> Result<Vector> {
        let mut boundary = Vector::new();
        for (&cell, &coefficient) in chain {
            let column = self.column(model, odd, cell)?;
            check_storage(self.retained + 6 * (chain.len() + column.len() + 2 * boundary.len()))?;
            integer_smith::add_scaled(model, &mut boundary, &column, coefficient)?;
        }
        Ok(boundary)
    }

    fn audit(&self, model: &mut Model) -> Result<()> {
        let opposite = match self.twist {
            Twist::Trivial => Twist::Sign,
            Twist::Sign => Twist::Trivial,
        };
        let reindexed = Self {
            chains: self.chains,
            twist: opposite,
            retained: self.retained,
        };
        for (index, &q) in self.chains.degrees.iter().enumerate() {
            let mut even = self.column(model, false, index)?;
            let odd = self.column(model, true, index)?;
            let retained = self.retained + 6 * (even.len() + odd.len());
            for (parity, column) in [(false, &even), (true, &odd)] {
                let image = reindexed.column(model, !parity, index)?;
                check_storage(retained + 6 * image.len())?;
                model.spend(column.len() + image.len())?;
                let equals = column.len() == image.len()
                    && column.iter().zip(&image).all(|((&row, &a), (&other, &b))| {
                        row == other
                            && a * parity_sign(self.chains.degrees[row]) == b * parity_sign(q)
                    });
                if !equals {
                    return Err(Error::plain(
                        "plumbing Tate sign shift failed the chain identity",
                    ));
                }
            }
            // With unchanged cell coordinates, dS + Sd is D_even + D_odd
            // for either parity. Period two uses the same coordinates and
            // the same differential, since p and p+2 have equal parity.
            check_storage(retained + 6 * (even.len() + odd.len()))?;
            integer_smith::add_scaled(model, &mut even, &odd, 1)?;
            if even.len() != 1 || even.get(&index) != Some(&2) {
                return Err(Error::plain(
                    "plumbing Tate shift failed the contraction identity",
                ));
            }
        }
        Ok(())
    }
}

fn parity_sign(q: usize) -> i128 {
    if q % 2 == 0 {
        1
    } else {
        -1
    }
}

fn resolution_degree(total: i128, q: usize, shifted: bool) -> String {
    let offset = q as i128 - i128::from(shifted);
    if let Some(p) = total.checked_sub(offset) {
        return p.to_string();
    }
    // This label is an integer outside i128. The sign is already determined
    // by the overflow direction, and its magnitude still fits in u128.
    if offset > 0 {
        format!("-{}", total.unsigned_abs() + offset as u128)
    } else {
        (total.unsigned_abs() + offset.unsigned_abs()).to_string()
    }
}

fn coordinate_error() -> Error {
    Error::plain("plumbing Tate chain index is out of range")
}

fn witness_error() -> Error {
    Error::plain("plumbing Tate torsion certificate failed verification")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plumbing::borel;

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

    #[test]
    fn fixed_point_and_interval_follow_signed_parity_at_both_extremes() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(&mut model, &[-2], &[]));
        for k in [[0], [2]] {
            let chains = Rc::new(success(sublevel_chains(&mut model, &plumbing, &k, 1, 0)));
            for twist in [Twist::Trivial, Twist::Sign] {
                for degree in [
                    i128::MIN,
                    i128::MIN + 1,
                    -5,
                    -4,
                    -1,
                    0,
                    1,
                    2,
                    i128::MAX - 1,
                    i128::MAX,
                ] {
                    model.reset_work();
                    let group = success(Group::build(&mut model, chains.clone(), degree, twist));
                    let nonzero = (degree % 2 != 0) == (twist.sign() == 1);
                    assert_eq!(group.rank(), usize::from(nonzero), "degree {degree}");
                    if nonzero {
                        assert!(success(group.witness_report(&mut model, 0))
                            .contains("dS(z) = 2z verified = yes"));
                    } else {
                        assert!(group.witness_report(&mut model, 0).is_err());
                    }
                }
            }
        }
        assert_eq!(
            resolution_degree(i128::MIN, 1, false),
            "-170141183460469231731687303715884105729"
        );
        assert_eq!(resolution_degree(i128::MIN, 1, true), i128::MIN.to_string());
        assert_eq!(
            resolution_degree(i128::MAX, 0, true),
            "170141183460469231731687303715884105728"
        );
    }

    #[test]
    fn interval_orientations_and_reindexings_hold_on_smith_classes() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(&mut model, &[-2], &[]));
        let chains = Rc::new(success(sublevel_chains(&mut model, &plumbing, &[2], 1, 0)));
        assert_eq!(chains.reflection[2], (2, -1));
        let periodic = Periodic {
            chains: &chains,
            twist: Twist::Sign,
            retained: chains.storage(),
        };
        assert_eq!(
            success(periodic.column(&mut model, false, 2)),
            [(0, 1), (1, -1)].into()
        );
        assert_eq!(
            success(periodic.column(&mut model, true, 2)),
            [(0, -1), (1, 1), (2, 2)].into()
        );

        let a = success(Group::build(&mut model, chains.clone(), -3, Twist::Trivial));
        let b = success(Group::build(&mut model, chains.clone(), -1, Twist::Trivial));
        let c = success(Group::build(&mut model, chains.clone(), -2, Twist::Sign));
        let cycle = success(a.cycle(&mut model, 0));
        assert_eq!(cycle, success(b.cycle(&mut model, 0)));
        let signed = cycle
            .into_iter()
            .map(|(cell, coefficient)| (cell, coefficient * parity_sign(chains.degrees[cell])))
            .collect();
        let class = success(c.homology.project(&mut model, &signed));
        assert_eq!(class.torsion, [(0, 1)].into());
    }

    #[test]
    fn finite_antipodal_spheres_have_zero_tate_despite_borel_torsion() {
        let mut model = Model::new();
        let plumbing = ell(&mut model);
        for (copies, count) in [(3, 26), (4, 80)] {
            let chains = Rc::new(success(sublevel_chains(
                &mut model, &plumbing, &ELL_K, copies, 0,
            )));
            assert_eq!(chains.degrees.len(), count);
            assert!(chains
                .reflection
                .iter()
                .enumerate()
                .all(|(cell, &(image, _))| cell != image));
            assert!(chains.reflection.iter().all(|&(_, sign)| sign == 1));
            let ordinary_borel = success(borel::Group::build(
                &mut model,
                chains.clone(),
                1,
                Twist::Trivial,
            ));
            assert_eq!(ordinary_borel.torsion(), &[2]);
            for twist in [Twist::Trivial, Twist::Sign] {
                for degree in [i128::MIN, -3, 0, 1, 2, i128::MAX] {
                    model.reset_work();
                    let tate = success(Group::build(&mut model, chains.clone(), degree, twist));
                    assert_eq!(tate.rank(), 0);
                }
            }
        }
    }

    #[test]
    fn empty_queries_and_workspace_limits() {
        let mut model = Model::new();
        let plumbing = ell(&mut model);
        let empty = success(compute(
            &mut model,
            &plumbing,
            &ELL_K,
            4,
            -1,
            i128::MIN,
            Twist::Sign,
        ));
        assert_eq!(empty.rank(), 0);
        let error = compute(&mut model, &plumbing, &ELL_K, 12, 0, -1, Twist::Trivial)
            .err()
            .expect("large join must be rejected");
        assert!(error.message.contains("storage limit"));
        assert!(compute(&mut model, &plumbing, &ELL_K, 0, 0, 0, Twist::Trivial).is_err());

        let chains = Rc::new(success(sublevel_chains(
            &mut model, &plumbing, &ELL_K, 1, 0,
        )));
        // Exhaust the remaining budget without relying on its configured size.
        for bit in (0..usize::BITS).rev() {
            let _ = model.spend(1usize << bit);
        }
        let error = Group::build(&mut model, chains, i128::MAX, Twist::Trivial)
            .err()
            .expect("the periodic column audit must charge work");
        assert!(error.message.contains("computation limit"));
    }
}
