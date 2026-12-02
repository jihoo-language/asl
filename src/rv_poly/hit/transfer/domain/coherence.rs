use super::super::check_storage;
use super::decomposition::product_null_from_cobars;
use super::{product, Grade};
use crate::adams;
use crate::cobar::{self, Word};
use crate::error::{Error, Result};
use crate::model::{Model, Value};

pub(crate) mod gauge;
pub(crate) mod higher;
pub(crate) mod repair;
pub(crate) mod symmetry;

pub(crate) type Input<'a> = (Grade, &'a [usize]);

struct Layout {
    xy: Grade,
    yz: Grade,
    xyz: Grade,
    cobar: (usize, usize),
}

impl Layout {
    fn new([x, y, z]: [Grade; 3]) -> Result<Self> {
        if [x, y, z].iter().any(|grade| grade.rank == 0) {
            return Err(Error::plain(
                "Singer coherence requires three positive ranks",
            ));
        }
        let xy = x.product(y)?;
        let yz = y.product(z)?;
        let xyz = xy.product(z)?;
        let (rank, total) = xyz.ext_bidegree()?;
        Ok(Self {
            xy,
            yz,
            xyz,
            cobar: (rank - 1, total),
        })
    }
}

pub(crate) fn bidegree(grades: [Grade; 3]) -> Result<(usize, usize)> {
    Ok(Layout::new(grades)?.cobar)
}

pub(crate) fn null_bidegree(grades: [Grade; 3]) -> Result<(usize, usize)> {
    let (s, t) = bidegree(grades)?;
    Ok((s - 1, t))
}

pub(crate) fn associator(model: &mut Model, inputs: [Input<'_>; 3]) -> Result<Vec<Word>> {
    let layout = Layout::new(inputs.map(|(grade, _)| grade))?;
    if inputs.iter().any(|(_, support)| support.is_empty()) {
        check_nonzero_supports(model, &inputs)?;
        return Ok(Vec::new());
    }

    let [x, y, z] = inputs;
    let xy = multiply(model, x, y, layout.xy)?;
    let yz = multiply(model, y, z, layout.yz)?;
    let xy = (layout.xy, xy.as_slice());
    let yz = (layout.yz, yz.as_slice());
    let xyz = multiply(model, xy, z, layout.xyz)?;
    let other = multiply(model, x, yz, layout.xyz)?;
    model.spend(xyz.len() + other.len())?;
    if xyz != other {
        return Err(Error::plain("Singer products failed associativity"));
    }
    drop(other);

    let mut representatives: [Vec<Word>; 6] = Default::default();
    let mut retained = xy.1.len() + yz.1.len() + xyz.len();
    for (words, (grade, support)) in
        representatives
            .iter_mut()
            .zip([x, y, z, xy, yz, (layout.xyz, &xyz)])
    {
        if support.is_empty() {
            continue;
        }
        *words = model.singer_domain(grade)?.cobar(model, support)?;
        retained += word_cells(words);
        check_storage(retained)?;
    }
    let [cx, cy, cz, cxy, cyz, cxyz] = representatives;

    // Each H is the checked stage-15 contraction. The two copies of
    // C(xyz) cancel because the domain products agree.
    let mut result = product_null_from_cobars(model, layout.xyz, &cxyz, &cxy, &cz)?;
    check_storage(retained + word_cells(&result))?;
    let term = product_null_from_cobars(model, layout.xyz, &cxyz, &cx, &cyz)?;
    append(model, &mut result, term, retained)?;

    let hxy = product_null_from_cobars(model, layout.xy, &cxy, &cx, &cy)?;
    let term = concatenate(
        model,
        &hxy,
        &cz,
        retained + word_cells(&result) + word_cells(&hxy),
    )?;
    drop(hxy);
    append(model, &mut result, term, retained)?;

    let hyz = product_null_from_cobars(model, layout.yz, &cyz, &cy, &cz)?;
    let term = concatenate(
        model,
        &cx,
        &hyz,
        retained + word_cells(&result) + word_cells(&hyz),
    )?;
    drop(hyz);
    append(model, &mut result, term, retained)?;

    check_grade(model, layout.cobar, &result)?;
    if !cobar::differential_support(model, &result)?.is_empty() {
        return Err(Error::plain(
            "Singer associator failed the closed cobar identity",
        ));
    }
    Ok(result)
}

pub(crate) fn secondary(model: &mut Model, inputs: [Input<'_>; 3]) -> Result<Value> {
    let (s, t) = bidegree(inputs.map(|(grade, _)| grade))?;
    let ty = model.ext_type(s, t)?;
    let words = associator(model, inputs)?;
    adams::class(model, ty, &words)
}

pub(crate) fn null(model: &mut Model, inputs: [Input<'_>; 3]) -> Result<Vec<Word>> {
    let grade = bidegree(inputs.map(|(grade, _)| grade))?;
    let words = associator(model, inputs)?;
    primitive(model, grade, &words)?
        .ok_or_else(|| Error::plain("Singer associator represents a nonzero Ext class"))
}

// Use the same echelon contraction for higher associativity obstructions.
pub(crate) fn primitive(
    model: &mut Model,
    (s, t): (usize, usize),
    words: &[Word],
) -> Result<Option<Vec<Word>>> {
    let length = s
        .checked_sub(1)
        .ok_or_else(|| Error::plain("Singer coherence requires positive cobar length"))?;
    if words.is_empty() {
        return Ok(Some(Vec::new()));
    }
    let ty = model.ext_type(s, t)?;
    let Some(primitive) = model.adams(ty)?.primitive(model, words)? else {
        return Ok(None);
    };
    check_storage(2 * (word_cells(words) + word_cells(&primitive)))?;
    check_grade(model, (length, t), &primitive)?;
    if cobar::differential_support(model, &primitive)? != words {
        return Err(Error::plain(
            "Singer coherence primitive failed the cobar identity",
        ));
    }
    Ok(Some(primitive))
}

fn multiply(model: &mut Model, a: Input<'_>, b: Input<'_>, grade: Grade) -> Result<Vec<usize>> {
    if a.1.is_empty() || b.1.is_empty() {
        check_nonzero_supports(model, &[a, b])?;
        return Ok(Vec::new());
    }
    let left = model.singer_domain(a.0)?;
    let right = model.singer_domain(b.0)?;
    let target = model.singer_domain(grade)?;
    product(model, (&left, a.1), (&right, b.1), &target)
}

fn check_nonzero_supports(model: &mut Model, inputs: &[Input<'_>]) -> Result<()> {
    for &(grade, support) in inputs {
        if !support.is_empty() {
            model.singer_domain(grade)?.check_support(model, support)?;
        }
    }
    Ok(())
}

fn concatenate(model: &mut Model, a: &[Word], b: &[Word], retained: usize) -> Result<Vec<Word>> {
    let output = word_cells(a)
        .saturating_mul(b.len())
        .saturating_add(word_cells(b).saturating_mul(a.len()));
    check_storage(retained.saturating_add(output))?;
    cobar::concat_temporary(model, a, b)
}

fn append(
    model: &mut Model,
    result: &mut Vec<Word>,
    term: Vec<Word>,
    retained: usize,
) -> Result<()> {
    if term.is_empty() {
        return Ok(());
    }
    if result.is_empty() {
        check_storage(retained + word_cells(&term))?;
        *result = term;
        return Ok(());
    }
    // The sparse XOR allocates a new vector of reference-counted word handles.
    check_storage(retained + word_cells(result) + word_cells(&term) + result.len() + term.len())?;
    *result = cobar::add_support(model, result, &term)?;
    Ok(())
}

fn check_grade(model: &mut Model, grade: (usize, usize), words: &[Word]) -> Result<()> {
    for word in words {
        model.spend(cobar::word_cells(word))?;
        if cobar::word_metadata(word)? != grade {
            return Err(Error::plain(
                "Singer coherence cochain has the wrong bidegree",
            ));
        }
    }
    Ok(())
}

fn word_cells(words: &[Word]) -> usize {
    words.iter().map(cobar::word_cells).sum()
}
