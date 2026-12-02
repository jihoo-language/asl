//! The signed free-pair contraction and localization to the fixed cubical core.

use super::super::{check_report_size, check_storage, Class, TrackedHomology};
use super::{parity_sign, resolution_degree, Adjacent, OrientedChains, Periodic, Twist};
use crate::error::{Error, Result};
use crate::integer_smith::{self, Vector};
use crate::model::Model;
use crate::plumbing::{involution, Plumbing};

const ABSENT: usize = usize::MAX;

pub(crate) struct Localization {
    ambient: OrientedChains,
    core: Core,
    twist: Twist,
    degree: i128,
    free_pairs: usize,
    max_cell_degree: usize,
    retained: usize,
}

struct FixedCube {
    index: usize,
    anchor: Vec<i128>,
    mask: u32,
    closure_cells: usize,
}

struct Core {
    fixed: Option<FixedCube>,
    chains: OrientedChains,
    to_core: Vec<usize>,
    to_ambient: Vec<usize>,
}

struct Certificate {
    retraction: Vector,
    correction: Vector,
    depth: usize,
}

pub(crate) fn compute(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    copies: usize,
    height: i128,
    degree: i128,
    twist: Twist,
) -> Result<Localization> {
    if copies == 0 {
        return Err(Error::plain("plumbing join requires at least one copy"));
    }
    let (fixed, closure) = fixed_closure(model, plumbing, k, height)?;
    let ambient = super::sublevel_chains(model, plumbing, k, copies, height)?;
    let core = Core::build(model, &ambient, copies, fixed, &closure)?;
    let retained = ambient.storage() + core.storage();
    check_storage(retained)?;
    let free_pairs = core.check_pairs(model, &ambient)?;
    let max_cell_degree = ambient.degrees.iter().copied().max().unwrap_or(0);
    Ok(Localization {
        ambient,
        core,
        twist,
        degree,
        free_pairs,
        max_cell_degree,
        retained,
    })
}

fn fixed_closure(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    height: i128,
) -> Result<(Option<FixedCube>, Vec<bool>)> {
    let (complex, reflection) = involution::cubical_sublevel(model, plumbing, k, height)?;
    let mut fixed = None;
    model.spend(reflection.len())?;
    for (index, &image) in reflection.iter().enumerate() {
        if index == image && fixed.replace(index).is_some() {
            return Err(invalid(
                "the base sublevel contains more than one fixed cube",
            ));
        }
    }
    let mut closure = vec![false; complex.cells.len()];
    let geometry = if let Some(index) = fixed {
        let mut stack = vec![index];
        closure[index] = true;
        let mut count = 0;
        while let Some(cell) = stack.pop() {
            count += 1;
            let faces = &complex.boundary[cell];
            model.spend(1 + faces.len())?;
            for &face in faces {
                if !closure[face] {
                    closure[face] = true;
                    stack.push(face);
                }
            }
        }
        let cube = &complex.cells[index];
        if 3usize.checked_pow(cube.degree() as u32) != Some(count) {
            return Err(invalid(
                "the fixed cubical closure has the wrong number of faces",
            ));
        }
        Some(FixedCube {
            index,
            anchor: cube.anchor.clone(),
            mask: cube.mask,
            closure_cells: count,
        })
    } else {
        None
    };
    Ok((geometry, closure))
}

impl Core {
    fn build(
        model: &mut Model,
        ambient: &OrientedChains,
        copies: usize,
        fixed: Option<FixedCube>,
        closure: &[bool],
    ) -> Result<Self> {
        let count = ambient.degrees.len();
        let ambient_storage = ambient.storage();
        check_storage(ambient_storage + count + closure.len())?;
        model.spend(count)?;
        let mut to_core = vec![ABSENT; count];
        let mut to_ambient = Vec::new();
        let mut core_faces = 0;
        if let Some(cube) = &fixed {
            let radix = closure.len() + 1;
            let work = copies
                .checked_mul(count)
                .ok_or_else(integer_smith::arithmetic)?;
            model.spend(work)?;
            for (id, to_core) in to_core.iter_mut().enumerate() {
                let mut code = id + 1;
                let mut inside = true;
                while code != 0 {
                    let digit = code % radix;
                    if digit != 0 && !closure[digit - 1] {
                        inside = false;
                        break;
                    }
                    code /= radix;
                }
                if inside {
                    core_faces += ambient.boundary[id].len();
                    check_storage(
                        ambient_storage
                            + count
                            + closure.len()
                            + 8 * (to_ambient.len() + 1)
                            + 2 * core_faces,
                    )?;
                    *to_core = to_ambient.len();
                    to_ambient.push(id);
                }
            }
            let power = u32::try_from(copies).map_err(|_| integer_smith::arithmetic())?;
            let expected = (cube.closure_cells + 1)
                .checked_pow(power)
                .and_then(|size| size.checked_sub(1));
            if expected != Some(to_ambient.len()) {
                return Err(invalid("the fixed join core has the wrong number of cells"));
            }
        }

        let width = to_ambient.len();
        model.spend(width + core_faces)?;
        let mut chains = OrientedChains {
            degrees: Vec::with_capacity(width),
            boundary: Vec::with_capacity(width),
            reflection: Vec::with_capacity(width),
        };
        for &cell in &to_ambient {
            chains.degrees.push(ambient.degrees[cell]);
            let column = ambient.boundary[cell]
                .iter()
                .map(|&(face, sign)| require_core(&to_core, face).map(|index| (index, sign)))
                .collect::<Result<_>>()?;
            chains.boundary.push(column);
            let (image, sign) = ambient.reflection[cell];
            chains
                .reflection
                .push((require_core(&to_core, image)?, sign));
        }
        Ok(Self {
            fixed,
            chains,
            to_core,
            to_ambient,
        })
    }

    fn contains(&self, cell: usize) -> bool {
        self.to_core[cell] != ABSENT
    }

    fn check_pairs(&self, model: &mut Model, ambient: &OrientedChains) -> Result<usize> {
        model.spend(ambient.reflection.len())?;
        let mut pairs = 0;
        for (cell, &(image, sign)) in ambient.reflection.iter().enumerate() {
            if !self.contains(cell) {
                if cell == image
                    || self.contains(image)
                    || ambient.reflection[image] != (cell, sign)
                {
                    return Err(invalid(
                        "a cell outside the fixed core is not freely paired",
                    ));
                }
                pairs += usize::from(cell < image);
            }
        }
        if 2 * pairs + self.to_ambient.len() != ambient.degrees.len() {
            return Err(invalid(
                "the fixed core and the free pairs do not partition the sublevel",
            ));
        }
        Ok(pairs)
    }

    fn storage(&self) -> usize {
        self.chains.storage()
            + self.to_core.capacity()
            + self.to_ambient.capacity()
            + self
                .fixed
                .as_ref()
                .map_or(0, |cube| 3 + 2 * cube.anchor.len())
    }

    fn restrict(
        &self,
        model: &mut Model,
        chain: &Vector,
        inside: bool,
        retained: usize,
    ) -> Result<Vector> {
        check_storage(retained + 6 * chain.len())?;
        model.spend(chain.len())?;
        Ok(chain
            .iter()
            .filter(|&(&cell, _)| self.contains(cell) == inside)
            .map(|(&cell, &value)| (cell, value))
            .collect())
    }

    fn compress(&self, model: &mut Model, chain: &Vector, retained: usize) -> Result<Vector> {
        check_storage(retained + 6 * chain.len())?;
        model.spend(chain.len())?;
        chain
            .iter()
            .map(|(&cell, &value)| require_core(&self.to_core, cell).map(|index| (index, value)))
            .collect()
    }

    fn include(&self, model: &mut Model, chain: &Vector, retained: usize) -> Result<Vector> {
        check_storage(retained + 6 * chain.len())?;
        model.spend(chain.len())?;
        Ok(chain
            .iter()
            .map(|(&cell, &value)| (self.to_ambient[cell], value))
            .collect())
    }

    fn augment(&self, model: &mut Model, chain: &Vector) -> Result<i128> {
        model.spend(chain.len())?;
        chain
            .iter()
            .filter(|&(&cell, _)| self.chains.degrees[cell] == 0)
            .try_fold(0i128, |sum, (_, &value)| {
                sum.checked_add(value).ok_or_else(integer_smith::arithmetic)
            })
    }
}

impl Localization {
    // The horizontal contraction uses the least cell in each free pair as e.
    // If g is its partner in the cellular basis and epsilon J e = sigma g,
    // then s(g) = -(-1)^p sigma e. No degree integer need be shifted here.
    fn horizontal(
        &self,
        model: &mut Model,
        odd: bool,
        chain: &Vector,
        retained: usize,
    ) -> Result<Vector> {
        check_storage(retained + 6 * chain.len())?;
        model.spend(chain.len())?;
        let mut output = Vector::new();
        for (&cell, &value) in chain {
            let (partner, orientation) = self.ambient.reflection[cell];
            if partner < cell {
                let q = self.ambient.degrees[cell];
                let sign = -total_sign(odd, q) * self.twist.sign() * i128::from(orientation);
                output.insert(partner, scaled(value, sign)?);
            }
        }
        Ok(output)
    }

    fn vertical(
        &self,
        model: &mut Model,
        odd: bool,
        chain: &Vector,
        retained: usize,
    ) -> Result<Vector> {
        let mut output = Vector::new();
        for (&cell, &value) in chain {
            let sign = total_sign(odd, self.ambient.degrees[cell]);
            let faces = &self.ambient.boundary[cell];
            check_storage(retained + 6 * (2 * faces.len() + output.len()))?;
            model.spend(faces.len())?;
            let column = faces
                .iter()
                .filter(|&&(face, _)| !self.core.contains(face))
                .map(|&(face, coefficient)| (face, i128::from(coefficient) * sign))
                .collect();
            integer_smith::add_scaled(model, &mut output, &column, value)?;
        }
        Ok(output)
    }

    fn homotopy(
        &self,
        model: &mut Model,
        odd: bool,
        chain: &Vector,
        retained: usize,
    ) -> Result<(Vector, usize)> {
        let mut term = self.core.restrict(model, chain, false, retained)?;
        let mut correction = Vector::new();
        let mut highest = 0;
        for depth in 0..=self.max_cell_degree {
            let live = retained + 6 * (term.len() + correction.len());
            let lift = self.horizontal(model, odd, &term, live)?;
            if lift.is_empty() {
                return Ok((correction, highest));
            }
            highest = depth;
            bounded_add(
                model,
                &mut correction,
                &lift,
                parity_sign(depth),
                retained + 6 * term.len(),
            )?;
            term = self.vertical(
                model,
                !odd,
                &lift,
                retained + 6 * (term.len() + lift.len() + correction.len()),
            )?;
            if term.is_empty() {
                return Ok((correction, highest));
            }
        }
        Err(invalid(
            "the vertical perturbation did not lower cell degree",
        ))
    }

    fn periodic(&self, retained: usize) -> Periodic<'_> {
        Periodic {
            chains: &self.ambient,
            twist: self.twist,
            retained,
        }
    }

    fn retract_from_boundary(
        &self,
        model: &mut Model,
        chain: &Vector,
        boundary_of_correction: &Vector,
        retained: usize,
    ) -> Result<Vector> {
        let mut core = self.core.restrict(model, chain, true, retained)?;
        let coupled = self.core.restrict(
            model,
            boundary_of_correction,
            true,
            retained + 6 * core.len(),
        )?;
        bounded_add(model, &mut core, &coupled, -1, retained)?;
        Ok(core)
    }

    fn retract(
        &self,
        model: &mut Model,
        odd: bool,
        chain: &Vector,
        retained: usize,
    ) -> Result<Vector> {
        let live = retained + 6 * chain.len();
        let (correction, _) = self.homotopy(model, odd, chain, live)?;
        let boundary =
            self.periodic(live + 6 * correction.len())
                .differential(model, !odd, &correction)?;
        self.retract_from_boundary(
            model,
            chain,
            &boundary,
            live + 6 * (correction.len() + boundary.len()),
        )
    }

    fn certificate(&self, model: &mut Model, odd: bool, index: usize) -> Result<Certificate> {
        let input: Vector = [(index, 1)].into();
        let retained = self.retained + 6;
        let down = self.periodic(retained).column(model, odd, index)?;
        let retained = retained + 6 * down.len();
        let (correction, depth) = self.homotopy(model, odd, &input, retained)?;
        let retained = retained + 6 * correction.len();
        let mut left = self
            .periodic(retained)
            .differential(model, !odd, &correction)?;
        let retained = retained + 6 * left.len();
        let retraction = self.retract_from_boundary(model, &input, &left, retained)?;
        let retained = retained + 6 * retraction.len();
        let (second, _) = self.homotopy(model, !odd, &down, retained)?;
        let retained = retained + 6 * second.len();

        // Projecting this identity to the complement checks dF KF + KF dF;
        // the core part checks the off-diagonal term of the retraction.
        bounded_add(model, &mut left, &second, 1, retained)?;
        bounded_add(model, &mut left, &input, -1, retained)?;
        bounded_add(model, &mut left, &retraction, 1, retained)?;
        if !left.is_empty() || (self.core.contains(index) && retraction != input) {
            return Err(invalid(
                "the contraction or retraction chain identity failed",
            ));
        }

        let dr = self
            .periodic(retained)
            .differential(model, odd, &retraction)?;
        let retained = retained + 6 * dr.len();
        let boundary = self.periodic(retained).differential(model, odd, &second)?;
        let rd =
            self.retract_from_boundary(model, &down, &boundary, retained + 6 * boundary.len())?;
        if dr != rd {
            return Err(invalid("retraction does not commute with the differential"));
        }
        Ok(Certificate {
            retraction,
            correction,
            depth,
        })
    }

    pub(crate) fn contract_report(&self, model: &mut Model, index: usize) -> Result<String> {
        let certificate = self.certificate(model, self.degree % 2 != 0, index)?;
        let terms = certificate.retraction.len() + certificate.correction.len();
        check_report_size("Tate localization", 512 + 120 * terms)?;
        model.spend(2 * terms)?;
        let label = |chain: &Vector, shifted| {
            let entries: Vec<_> = chain
                .iter()
                .map(|(&cell, &value)| {
                    let p = resolution_degree(self.degree, self.ambient.degrees[cell], shifted);
                    format!("({p}, {cell}, {value})")
                })
                .collect();
            format!("[{}]", entries.join(", "))
        };
        Ok(format!(
            "r {}, S {}, perturbation depth {}, defect bound 0, verified = yes",
            label(&certificate.retraction, false),
            label(&certificate.correction, true),
            certificate.depth
        ))
    }

    pub(crate) fn summary(&self, model: &mut Model) -> Result<String> {
        let mut max_depth = 0;
        for parity in [false, true] {
            for index in 0..self.ambient.degrees.len() {
                let certificate = self.certificate(model, parity, index)?;
                max_depth = max_depth.max(certificate.depth);
            }
            self.check_augmentation(model, parity)?;
        }
        let (rank, retraction, augmentation) = self.homology_maps(model)?;
        let fixed = match &self.core.fixed {
            None => "none".into(),
            Some(cube) => format!(
                "{} anchor {:?} direction mask {} faces {}",
                cube.index, cube.anchor, cube.mask, cube.closure_cells
            ),
        };
        Ok(format!("fixed cube {fixed}, ambient cells {}, core cells {}, free pairs {}, ambient rank {rank}, core rank {rank}, fixed-point rank {rank}, retraction {:?}, augmentation {:?}, perturbation depth {max_depth}, defect bound 0, verified = yes",
            self.ambient.degrees.len(), self.core.to_ambient.len(), self.free_pairs, retraction, augmentation))
    }

    fn check_augmentation(&self, model: &mut Model, odd: bool) -> Result<()> {
        let periodic = Periodic {
            chains: &self.core.chains,
            twist: self.twist,
            retained: self.retained,
        };
        for (cell, &degree) in self.core.chains.degrees.iter().enumerate() {
            let column = periodic.column(model, odd, cell)?;
            let image = self.core.augment(model, &column)?;
            let expected = if degree == 0 {
                1 + total_sign(odd, 0) * self.twist.sign()
            } else {
                0
            };
            if image != expected {
                return Err(invalid("the core augmentation failed the chain identity"));
            }
        }
        Ok(())
    }

    fn homology_maps(&self, model: &mut Model) -> Result<(usize, Vec<Vector>, Vec<Vector>)> {
        let odd = self.degree % 2 != 0;
        let present = self.core.fixed.is_some();
        let expected = usize::from(present && total_sign(odd, 0) * self.twist.sign() == -1);
        let point = OrientedChains {
            degrees: if present { vec![0] } else { Vec::new() },
            boundary: if present {
                vec![Vec::new()]
            } else {
                Vec::new()
            },
            reflection: if present { vec![(0, 1)] } else { Vec::new() },
        };
        let retained = self.retained + point.storage();
        let ambient = self.smith(model, &self.ambient, odd, retained)?;
        let core = self.smith(model, &self.core.chains, odd, ambient.cells)?;
        let point = self.smith(model, &point, odd, core.cells)?;
        for group in [&ambient, &core, &point] {
            if group.free_rank() != 0
                || group.torsion().len() != expected
                || group.torsion().iter().any(|&order| order != 2)
            {
                return Err(invalid(
                    "the Tate Smith groups disagree with the fixed-point parity",
                ));
            }
        }
        if expected == 0 {
            return Ok((0, Vec::new(), Vec::new()));
        }
        // All three Smith frames are live while applying the class maps.
        let retained = point.cells;
        check_storage(retained + 24 * (ambient.width + core.width + point.width))?;
        let unit = Class {
            free: Vector::new(),
            torsion: [(0, 1)].into(),
        };
        let retraction = {
            let cycle = ambient.representative(model, &unit)?;
            let live = retained + 6 * cycle.len();
            let image = self.retract(model, odd, &cycle, live)?;
            let compressed = self.core.compress(model, &image, live + 6 * image.len())?;
            let projected = core.project(model, &compressed)?;
            if projected != unit {
                return Err(invalid(
                    "the retraction is not an isomorphism in the Tate Smith coordinates",
                ));
            }
            projected.torsion
        };
        let cycle = core.representative(model, &unit)?;
        let included = self
            .core
            .include(model, &cycle, retained + 6 * cycle.len())?;
        if ambient.project(model, &included)? != unit {
            return Err(invalid(
                "inclusion is not inverse to the retraction on Tate homology",
            ));
        }
        let value = self.core.augment(model, &cycle)?;
        let point_chain = if value == 0 {
            Vector::new()
        } else {
            [(0, value)].into()
        };
        let augmentation = point.project(model, &point_chain)?;
        if augmentation != unit {
            return Err(invalid(
                "the augmentation is not an isomorphism in the Tate Smith coordinates",
            ));
        }
        Ok((expected, vec![retraction], vec![augmentation.torsion]))
    }

    fn smith(
        &self,
        model: &mut Model,
        chains: &OrientedChains,
        odd: bool,
        retained: usize,
    ) -> Result<TrackedHomology> {
        let periodic = Periodic {
            chains,
            twist: self.twist,
            retained,
        };
        let count = chains.degrees.len();
        TrackedHomology::build(
            model,
            [count; 3],
            retained,
            "Tate localization",
            |model, side, index| {
                periodic.column(
                    model,
                    if side == Adjacent::Outgoing {
                        odd
                    } else {
                        !odd
                    },
                    index,
                )
            },
        )
    }
}

fn total_sign(odd: bool, q: usize) -> i128 {
    if odd {
        -parity_sign(q)
    } else {
        parity_sign(q)
    }
}

fn require_core(to_core: &[usize], cell: usize) -> Result<usize> {
    let index = to_core[cell];
    if index == ABSENT {
        return Err(invalid(
            "the fixed join core is not closed under faces and reflection",
        ));
    }
    Ok(index)
}

fn scaled(value: i128, sign: i128) -> Result<i128> {
    value
        .checked_mul(sign)
        .ok_or_else(integer_smith::arithmetic)
}

fn bounded_add(
    model: &mut Model,
    target: &mut Vector,
    source: &Vector,
    scale: i128,
    retained: usize,
) -> Result<()> {
    check_storage(retained + 6 * (target.len() + 2 * source.len()))?;
    integer_smith::add_scaled(model, target, source, scale)
}

fn invalid(message: &str) -> Error {
    Error::plain(format!("plumbing Tate localization: {message}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn the_free_two_fold_join_has_a_higher_perturbation_term() {
        let mut model = Model::new();
        let ell = success(Plumbing::new(
            &mut model,
            &[-2, -2, -2, -2, -3],
            &[[0, 1], [0, 2], [0, 3], [0, 4]],
        ));
        let loc = success(compute(
            &mut model,
            &ell,
            &[0, 0, 0, 0, 1],
            2,
            0,
            0,
            Twist::Trivial,
        ));
        let proof = success(loc.certificate(&mut model, false, 6));
        assert!(proof.retraction.is_empty());
        assert_eq!(proof.depth, 1);
        assert_eq!(proof.correction, [(0, -1), (4, 1)].into());
        assert_eq!(loc.free_pairs, 4);
        assert_eq!(success(loc.homology_maps(&mut model)).0, 0);
    }

    #[test]
    fn retraction_uses_the_boundary_into_a_proper_core() {
        let mut model = Model::new();
        let interval = success(Plumbing::new(&mut model, &[-2], &[]));
        let loc = success(compute(
            &mut model,
            &interval,
            &[0],
            1,
            1,
            0,
            Twist::Trivial,
        ));
        let proof = success(loc.certificate(&mut model, false, 4));
        assert_eq!(proof.retraction, [(0, 1)].into());
        assert_eq!(proof.correction, [(3, -1)].into());
        assert_eq!(loc.core.to_ambient, vec![0]);
        assert_eq!(loc.free_pairs, 2);
    }

    #[test]
    fn the_full_fixed_edge_closure_augments_to_signed_point_homology() {
        let mut model = Model::new();
        let interval = success(Plumbing::new(&mut model, &[-2], &[]));
        let loc = success(compute(
            &mut model,
            &interval,
            &[2],
            2,
            0,
            i128::MIN,
            Twist::Sign,
        ));
        let cube = loc.core.fixed.as_ref().unwrap();
        assert_eq!(
            (&cube.anchor[..], cube.mask, cube.closure_cells),
            (&[0][..], 1, 3)
        );
        assert_eq!(loc.core.to_ambient.len(), 15);
        assert_eq!(loc.free_pairs, 0);
        let unit: Vector = [(0, 1)].into();
        assert_eq!(
            success(loc.homology_maps(&mut model)),
            (1, vec![unit.clone()], vec![unit]),
        );
        assert!(success(loc.contract_report(&mut model, 2))
            .contains("(-170141183460469231731687303715884105729, 2, 1)"));
    }
}
