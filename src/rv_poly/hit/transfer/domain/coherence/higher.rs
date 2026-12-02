use std::rc::Rc;

use super::super::super::check_storage;
use super::super::Grade;
use super::{append, check_grade, concatenate, multiply, primitive, word_cells, Input};
use crate::adams;
use crate::cobar::{self, Word};
use crate::error::{Error, Result};
use crate::model::{Model, Value};

pub(crate) mod locus;

pub(crate) const MAX_ARITY: usize = 8;
const UNIT_GRADE: Grade = Grade { rank: 0, degree: 0 };

pub(crate) fn check_arity(arity: usize) -> Result<()> {
    if !(2..=MAX_ARITY).contains(&arity) {
        return Err(Error::plain(format!(
            "Singer higher coherence requires between 2 and {MAX_ARITY} inputs"
        )));
    }
    Ok(())
}

fn total_grade(arity: usize, grades: impl IntoIterator<Item = Grade>) -> Result<Grade> {
    check_arity(arity)?;
    grades.into_iter().try_fold(UNIT_GRADE, |total, grade| {
        if grade.rank == 0 {
            return Err(Error::plain(
                "Singer higher coherence requires positive input ranks",
            ));
        }
        total.product(grade)
    })
}

pub(crate) fn bidegree(grades: &[Grade]) -> Result<(usize, usize)> {
    let grade = total_grade(grades.len(), grades.iter().copied())?;
    obstruction_grade(grade, grades.len())
}

pub(crate) fn null_bidegree(grades: &[Grade]) -> Result<(usize, usize)> {
    let (s, t) = bidegree(grades)?;
    Ok((s - 1, t))
}

fn obstruction_grade(grade: Grade, arity: usize) -> Result<(usize, usize)> {
    let (rank, total) = grade.ext_bidegree()?;
    Ok((rank - arity + 2, total))
}

pub(crate) fn obstruction(model: &mut Model, inputs: &[Input<'_>]) -> Result<Vec<Word>> {
    let (_, words) = evaluate(model, inputs)?;
    Ok(words)
}

pub(crate) fn class(model: &mut Model, inputs: &[Input<'_>]) -> Result<Value> {
    let ((s, t), words) = evaluate(model, inputs)?;
    let ty = model.ext_type(s, t)?;
    adams::class(model, ty, &words)
}

pub(crate) fn null(model: &mut Model, inputs: &[Input<'_>]) -> Result<Vec<Word>> {
    let (grade, words) = evaluate(model, inputs)?;
    solve(model, Partition::full(inputs.len()), grade, &words, false)
}

fn evaluate(model: &mut Model, inputs: &[Input<'_>]) -> Result<((usize, usize), Vec<Word>)> {
    let total = total_grade(inputs.len(), inputs.iter().map(|&(grade, _)| grade))?;
    let root = Partition::full(inputs.len());
    let mut query = Query::new(model, inputs)?;
    let words = query.obstruction(model, root, 0)?;
    Ok((obstruction_grade(total, inputs.len())?, words))
}

// The first and last set bits are the endpoints of the original interval.
// Other bits separate arguments, each a product over the intervening inputs.
#[derive(Clone, Copy)]
struct Partition(usize);

impl Partition {
    fn full(arity: usize) -> Self {
        Self((1 << (arity + 1)) - 1)
    }

    fn start(self) -> usize {
        self.0.trailing_zeros() as usize
    }

    fn end(self) -> usize {
        self.0.ilog2() as usize
    }

    fn arity(self) -> usize {
        self.0.count_ones() as usize - 1
    }

    fn cuts(self) -> impl DoubleEndedIterator<Item = usize> {
        (self.start() + 1..self.end()).filter(move |&cut| self.0 & (1 << cut) != 0)
    }

    fn split(self, cut: usize) -> (Self, Self) {
        let lower = (1 << cut) - 1;
        (Self(self.0 & (lower | (1 << cut))), Self(self.0 & !lower))
    }

    fn merge(self, cut: usize) -> Self {
        Self(self.0 ^ (1 << cut))
    }
}

struct Query {
    grades: [[Grade; MAX_ARITY + 1]; MAX_ARITY],
    products: [[Option<Rc<[usize]>>; MAX_ARITY + 1]; MAX_ARITY],
    components: Vec<Option<Rc<[Word]>>>,
    retained: usize,
}

impl Query {
    fn new(model: &mut Model, inputs: &[Input<'_>]) -> Result<Self> {
        let slots = 1 << (inputs.len() + 1);
        let mut retained = 2 * slots + 4 * MAX_ARITY * (MAX_ARITY + 1);
        check_storage(retained)?;
        model.spend(retained)?;
        let mut query = Self {
            grades: [[UNIT_GRADE; MAX_ARITY + 1]; MAX_ARITY],
            products: Default::default(),
            components: vec![None; slots],
            retained,
        };
        for (start, &(grade, support)) in inputs.iter().enumerate() {
            retained += support.len();
            check_storage(retained)?;
            model.spend(1 + support.len())?;
            query.products[start][start + 1] = Some(Rc::from(support));
            query.grades[start][start + 1] = grade;
            let mut total = grade;
            for (index, &(next, _)) in inputs.iter().enumerate().skip(start + 1) {
                model.spend(1)?;
                total = total.product(next)?;
                query.grades[start][index + 1] = total;
            }
        }
        query.retained = retained;
        Ok(query)
    }

    fn grade(&self, state: Partition) -> Grade {
        self.grades[state.start()][state.end()]
    }

    fn retain(&mut self, cells: usize, external: usize) -> Result<()> {
        let next = self.retained + cells;
        check_storage(next + external)?;
        self.retained = next;
        Ok(())
    }

    fn interval_product(
        &mut self,
        model: &mut Model,
        start: usize,
        end: usize,
        external: usize,
    ) -> Result<Rc<[usize]>> {
        model.spend(1)?;
        if let Some(value) = &self.products[start][end] {
            return Ok(value.clone());
        }
        let last = end - 1;
        let left = self.interval_product(model, start, last, external)?;
        let right = self.products[last][end]
            .as_ref()
            .expect("original input interval");
        // Associativity identifies the products of an interval at all cuts.
        let value = multiply(
            model,
            (self.grades[start][last], &left),
            (self.grades[last][end], right),
            self.grades[start][end],
        )?;
        self.retain(value.len(), external)?;
        let value: Rc<[usize]> = value.into();
        self.products[start][end] = Some(value.clone());
        Ok(value)
    }

    fn component(
        &mut self,
        model: &mut Model,
        state: Partition,
        external: usize,
    ) -> Result<Rc<[Word]>> {
        model.spend(1)?;
        if let Some(words) = &self.components[state.0] {
            return Ok(words.clone());
        }
        let grade = self.grade(state);
        let arity = state.arity();
        let words = if arity == 1 {
            let value = self.interval_product(model, state.start(), state.end(), external)?;
            model.singer_domain(grade)?.cobar(model, &value)?
        } else {
            let obstruction = self.obstruction(model, state, external)?;
            let grade = obstruction_grade(grade, arity)?;
            // For arity two the defect is the stage-15 defect. The shared
            // checked Adams solver uses exactly its canonical primitive.
            let words = solve(model, state, grade, &obstruction, true)?;
            check_storage(
                self.retained + external + word_cells(&obstruction) + word_cells(&words),
            )?;
            words
        };
        self.retain(word_cells(&words), external)?;
        let words: Rc<[Word]> = words.into();
        self.components[state.0] = Some(words.clone());
        Ok(words)
    }

    fn obstruction(
        &mut self,
        model: &mut Model,
        state: Partition,
        external: usize,
    ) -> Result<Vec<Word>> {
        let mut result = Vec::new();
        // Resolve longer prefixes first so the left proper interval is
        // checked first when both ends give obstructions.
        for cut in state.cuts().rev() {
            let live = external + word_cells(&result);
            let (left, right) = state.split(cut);
            let left = self.component(model, left, live)?;
            let right = self.component(model, right, live)?;
            let term = concatenate(model, &left, &right, self.retained + live)?;
            append(model, &mut result, term, self.retained + external)?;
        }
        for cut in state.cuts() {
            let live = external + word_cells(&result);
            let term = self.component(model, state.merge(cut), live)?;
            check_storage(self.retained + live + term.len())?;
            model.spend(term.len())?;
            append(model, &mut result, term.to_vec(), self.retained + external)?;
        }
        let grade = obstruction_grade(self.grade(state), state.arity())?;
        check_grade(model, grade, &result)?;
        let differential = cobar::differential_support(model, &result)?;
        check_storage(self.retained + external + word_cells(&result) + word_cells(&differential))?;
        if !differential.is_empty() {
            return Err(Error::plain(format!(
                "Singer arity {} obstruction failed the closed cobar identity in Cobar({},{})",
                state.arity(),
                grade.0,
                grade.1
            )));
        }
        Ok(result)
    }
}

fn solve(
    model: &mut Model,
    state: Partition,
    grade: (usize, usize),
    words: &[Word],
    proper: bool,
) -> Result<Vec<Word>> {
    if let Some(words) = primitive(model, grade, words)? {
        return Ok(words);
    }
    let (s, t) = grade;
    let ty = model.ext_type(s, t)?;
    let support = model.adams(ty)?.project(model, words)?;
    let cuts: Vec<_> = std::iter::once(state.start())
        .chain(state.cuts())
        .chain(std::iter::once(state.end()))
        .collect();
    let scope = if proper { "proper " } else { "" };
    Err(Error::plain(format!(
        "Singer higher obstruction has a nonzero {scope}arity {} class in Ext({s},{t}) on cuts {cuts:?} with support {support:?}",
        state.arity()
    )))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rv_poly::hit::transfer::domain::{coherence, decomposition};

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    fn generator(degree: usize) -> Input<'static> {
        (Grade { rank: 1, degree }, &[0])
    }

    #[test]
    fn low_arities_use_the_existing_contractions_exactly() {
        let mut model = Model::new();
        let x = generator(0);
        let y = generator(1);
        let z = generator(3);
        let binary = success(decomposition::product_null(&mut model, x, y));
        assert!(!binary.is_empty());
        assert_eq!(success(null(&mut model, &[x, y])), binary);
        assert_eq!(
            success(obstruction(&mut model, &[x, y])),
            success(cobar::differential_support(&mut model, &binary))
        );
        let triple = [x, y, z];
        let associator = success(coherence::associator(&mut model, triple));
        assert!(!associator.is_empty());
        assert_eq!(success(obstruction(&mut model, &triple)), associator);
        let primitive = success(coherence::null(&mut model, triple));
        assert_eq!(success(null(&mut model, &triple)), primitive);
    }

    #[test]
    fn arity_four_detects_an_obstruction_and_reports_a_proper_failure() {
        let mut model = Model::new();
        let x = generator(0);
        let y = generator(1);
        let z = generator(3);
        let four = [x, y, z, x];
        let value = success(class(&mut model, &four));
        assert!(matches!(value, Value::Class(support) if support.as_ref() == [0]));
        let failure = null(&mut model, &four).err().expect("nonzero arity four");
        assert!(failure
            .message
            .contains("nonzero arity 4 class in Ext(2,8)"));

        let failure = obstruction(&mut model, &[x, y, x, y])
            .err()
            .expect("nonzero proper triple");
        assert!(failure
            .message
            .contains("nonzero proper arity 3 class in Ext(2,4)"));
        assert!(failure.message.contains("on cuts [0, 1, 2, 3]"));
    }

    #[test]
    fn arity_five_has_a_nonzero_exact_obstruction() {
        let mut model = Model::new();
        let inputs = [
            generator(0),
            generator(3),
            generator(0),
            generator(0),
            generator(1),
        ];
        let words = success(obstruction(&mut model, &inputs));
        assert_eq!(words.len(), 9);
        let primitive = success(null(&mut model, &inputs));
        let mut expected: Vec<Word> = [vec![2, 0, 1], vec![0, 3]]
            .into_iter()
            .map(|powers| [Rc::from(powers)].into())
            .collect();
        expected.sort_unstable();
        assert_eq!(primitive, expected);
        assert_eq!(
            words,
            success(cobar::differential_support(&mut model, &primitive))
        );
    }

    #[test]
    fn arity_limit_and_grade_validation() {
        let mut model = Model::new();
        let x = generator(0);
        assert!(obstruction(&mut model, &[x; MAX_ARITY + 1]).is_err());
        assert!(obstruction(&mut model, &[x]).is_err());
        assert!(bidegree(&[x.0, UNIT_GRADE]).is_err());
        assert!(bidegree(&[x.0, generator(usize::MAX).0]).is_err());
        assert!(success(obstruction(&mut model, &[x; MAX_ARITY])).is_empty());
    }
}
