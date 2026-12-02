use crate::error::{Error, Result};
use crate::model::Model;
use crate::rv_lens::{self, Rational};
use crate::rv_qp_quad::Wide;

pub(crate) mod borel;
pub(crate) mod euler;
pub(crate) mod involution;
pub(crate) mod join;
pub(crate) mod pages;
pub(crate) mod persistence;
pub(crate) mod sublevel;
pub(crate) mod witness;

pub(crate) const MAX_RANK: usize = 16;

pub(crate) struct Plumbing {
    gram: Vec<Vec<i128>>,
    determinant: i128,
    adjugate: Vec<Vec<i128>>,
}

fn arithmetic() -> Error {
    Error::plain("plumbing arithmetic exceeds the signed i128 range")
}

impl Plumbing {
    pub(crate) fn new(model: &mut Model, weights: &[i128], edges: &[[usize; 2]]) -> Result<Self> {
        let rank = weights.len();
        if !(1..=MAX_RANK).contains(&rank) {
            return Err(Error::plain(format!(
                "plumbing requires between 1 and {MAX_RANK} vertices"
            )));
        }
        model.spend(rank * rank + edges.len())?;
        let mut gram = vec![vec![0; rank]; rank];
        for (i, &weight) in weights.iter().enumerate() {
            if weight >= 0 {
                return Err(Error::plain(format!(
                    "negative-definite plumbing requires a negative weight at vertex {i}"
                )));
            }
            gram[i][i] = weight.checked_neg().ok_or_else(arithmetic)?;
        }
        for &[i, j] in edges {
            if i >= rank || j >= rank {
                return Err(Error::plain(format!(
                    "plumbing edge {{{i},{j}}} has a vertex outside 0..{rank}"
                )));
            }
            if i == j {
                return Err(Error::plain(format!("plumbing has a loop at vertex {i}")));
            }
            if gram[i][j] != 0 {
                return Err(Error::plain(format!(
                    "plumbing has a duplicate edge between vertices {i} and {j}"
                )));
            }
            gram[i][j] = -1;
            gram[j][i] = -1;
        }
        if edges.len() != rank - 1 || !connected(&gram) {
            return Err(Error::plain("plumbing edges must form a connected tree"));
        }

        let (determinant, adjugate) = invert(model, &gram)?;
        model.allocate(4 * rank * rank + 6 * rank + 2)?;
        Ok(Self {
            gram,
            determinant,
            adjugate,
        })
    }

    pub(crate) fn rank(&self) -> usize {
        self.gram.len()
    }

    pub(crate) fn gram(&self) -> &[Vec<i128>] {
        &self.gram
    }

    pub(crate) fn determinant(&self) -> i128 {
        self.determinant
    }

    pub(crate) fn adjugate(&self) -> &[Vec<i128>] {
        &self.adjugate
    }

    pub(crate) fn check_characteristic(&self, k: &[i128]) -> Result<()> {
        self.check_length(k, "characteristic vector")?;
        for (i, (row, &entry)) in self.gram().iter().zip(k).enumerate() {
            if entry & 1 != row[i] & 1 {
                return Err(Error::plain(format!(
                    "plumbing vector is not characteristic at vertex {i}"
                )));
            }
        }
        Ok(())
    }

    fn check_length(&self, vector: &[i128], name: &str) -> Result<()> {
        if vector.len() != self.rank() {
            return Err(Error::plain(format!(
                "plumbing {name} has length {}, expected {}",
                vector.len(),
                self.rank()
            )));
        }
        Ok(())
    }

    pub(crate) fn class(&self, model: &mut Model, k: &[i128]) -> Result<(Vec<i128>, bool)> {
        self.check_characteristic(k)?;
        // These parities agree, so halving before the subtraction is exact.
        let translated: Vec<_> = k
            .iter()
            .enumerate()
            .map(|(i, &entry)| entry.div_euclid(2) - (-self.gram()[i][i]).div_euclid(2))
            .collect();
        let modulus = self.determinant() as u128;
        let mut self_conjugate = true;
        let mut residues = Vec::with_capacity(self.rank());
        model.spend(18 * self.rank() * self.rank())?;
        for row in self.adjugate() {
            let entry = dot::<9>(row, &translated)?;
            let (_, residue) = entry.magnitude.divide(model, modulus)?;
            residues.push(if entry.negative && residue != 0 {
                (modulus - residue) as i128
            } else {
                residue as i128
            });
            // The difference between the translated vectors of k and -k is k.
            if self_conjugate {
                let (_, residue) = dot::<9>(row, k)?.magnitude.divide(model, modulus)?;
                self_conjugate = residue == 0;
            }
        }
        Ok((residues, self_conjugate))
    }

    pub(crate) fn weight(&self, k: &[i128], x: &[i128]) -> Result<i128> {
        self.check_characteristic(k)?;
        self.check_length(x, "lattice vector")?;
        let numerator = self.gram().iter().zip(k.iter().zip(x)).try_fold(
            0i128,
            |sum, (row, (&characteristic, &entry))| {
                let coefficient = row
                    .iter()
                    .zip(x)
                    .try_fold(0i128, |dot, (&a, &b)| dot.checked_add(a.checked_mul(b)?))?;
                sum.checked_add(entry.checked_mul(coefficient.checked_sub(characteristic)?)?)
            },
        );
        if let Some(numerator) = numerator {
            return Ok(numerator / 2);
        }

        // Characteristic parity makes the numerator even.
        let numerator = quadratic(self.gram(), x)?.add(dot::<13>(k, x)?.negate())?;
        let (half, _) = numerator.magnitude.divide_u32(2);
        half.signed(numerator.negative).ok_or_else(arithmetic)
    }

    pub(crate) fn square(&self, model: &mut Model, k: &[i128]) -> Result<Rational> {
        self.check_characteristic(k)?;
        model.spend(13 * self.rank() * self.rank())?;
        let numerator = quadratic(self.adjugate(), k)?.negate();
        let denominator = self.determinant() as u128;
        if let Some(numerator) = numerator.signed() {
            return rv_lens::fraction(model, &[numerator], denominator);
        }
        let (_, remainder) = numerator.magnitude.divide(model, denominator)?;
        let factor = rv_lens::gcd(remainder, denominator);
        let (reduced, _) = numerator.magnitude.divide(model, factor)?;
        let reduced = reduced.signed(numerator.negative).ok_or_else(arithmetic)?;
        rv_lens::fraction(model, &[reduced], denominator / factor)
    }
}

fn connected(gram: &[Vec<i128>]) -> bool {
    let mut reached = vec![false; gram.len()];
    let mut stack = vec![0];
    reached[0] = true;
    while let Some(i) = stack.pop() {
        for (j, &entry) in gram[i].iter().enumerate() {
            if entry == -1 && !reached[j] {
                reached[j] = true;
                stack.push(j);
            }
        }
    }
    reached.into_iter().all(|seen| seen)
}

fn invert(model: &mut Model, gram: &[Vec<i128>]) -> Result<(i128, Vec<Vec<i128>>)> {
    let rank = gram.len();
    let mut rows: Vec<_> = gram
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut row = row.clone();
            row.resize(2 * rank, 0);
            row[rank + i] = 1;
            row
        })
        .collect();
    let mut previous = 1;
    for i in 0..rank {
        let (before, tail) = rows.split_at_mut(i);
        let (pivot_row, after) = tail.split_first_mut().expect("pivot row exists");
        let pivot = pivot_row[i];
        if pivot <= 0 {
            return Err(Error::plain(
                "plumbing intersection form is not negative definite",
            ));
        }
        // Each pivot is a leading principal minor, so positivity is Sylvester's
        // criterion. Fraction-free Gauss–Jordan sends [A | I] to [det(A) I | adj(A)].
        let divisor = Wide::<8>::from_i128(previous);
        for row in before.iter_mut().chain(after) {
            let cross = row[i];
            model.spend(row.len())?;
            for (j, entry) in row.iter_mut().enumerate() {
                if j == i {
                    *entry = 0;
                    continue;
                }
                let leading = Wide::<8>::product(pivot, *entry);
                let corner = Wide::<8>::product(cross, pivot_row[j]);
                let numerator = leading.add(corner.negate())?;
                *entry = numerator
                    .divide_exact(model, divisor)?
                    .ok_or_else(|| Error::plain("nonintegral plumbing elimination step"))?
                    .signed()
                    .ok_or_else(arithmetic)?;
            }
        }
        previous = pivot;
    }
    let adjugate = rows
        .into_iter()
        .map(|mut row| row.split_off(rank))
        .collect();
    Ok((previous, adjugate))
}

fn dot<const N: usize>(left: &[i128], right: &[i128]) -> Result<Wide<N>> {
    left.iter()
        .zip(right)
        .try_fold(Wide::from_i128(0), |sum, (&a, &b)| {
            sum.add(Wide::product(a, b))
        })
}

// At rank 16, the sum of up to 256 triple products fits in 13 limbs.
fn quadratic(matrix: &[Vec<i128>], x: &[i128]) -> Result<Wide<13>> {
    matrix
        .iter()
        .zip(x)
        .try_fold(Wide::from_i128(0), |sum, (row, &entry)| {
            sum.add(dot::<13>(row, x)?.multiply(entry)?)
        })
}
