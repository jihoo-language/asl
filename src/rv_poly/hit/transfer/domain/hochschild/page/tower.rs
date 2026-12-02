use super::super::{check_storage, primitive, relative};
use super::{differential_coordinates, Complex, Grade};
use crate::error::{Error, Result};
use crate::linear::xor;
use crate::model::Model;

pub(crate) fn window(source: Grade) -> Result<relative::Grade> {
    if source.r == 0 {
        return Err(Error::plain(
            "Singer Hochschild tower requires a positive page",
        ));
    }
    let target = source.differential()?;
    if target.p > source.chain.rank {
        return Err(Error::plain(
            "Singer Hochschild tower requires 1 <= p+r <= R",
        ));
    }
    let large = relative::Window {
        rank: target.p,
        stem: source.chain.stem,
    };
    let small = relative::Window {
        rank: target.p - 1,
        ..large
    };
    relative::Grade::new(small, large, source.chain.shift, source.chain.arity)
}

pub(crate) struct Data {
    window: relative::Grade,
    target: Grade,
    pub(crate) partial: Vec<usize>,
    pub(crate) shell: Vec<usize>,
    pub(crate) witness: Vec<usize>,
    page_d: Vec<usize>,
}

impl Data {
    pub(crate) fn report(&self) -> String {
        let relative::Grade {
            small,
            large,
            shift,
            arity,
        } = self.window;
        let Grade { r, p, chain } = self.target;
        format!(
            "window ({},{}) -> ({},{}), shift {shift}, partial arity {arity} {:?}, shell arity {} {:?}, d{r} at ({p},{}) {:?}",
            small.rank, small.stem, large.rank, large.stem, self.partial, chain.arity, self.shell,
            chain.arity, self.page_d,
        )
    }
}

pub(crate) fn compute(model: &mut Model, source: Grade, support: &[usize]) -> Result<Data> {
    let window = window(source)?;
    let target = source.differential()?;
    let mut data = Data {
        window,
        target,
        partial: Vec::new(),
        shell: Vec::new(),
        witness: Vec::new(),
        page_d: Vec::new(),
    };
    if support.is_empty() {
        return Ok(data);
    }
    let a = model
        .singer_hoch_page(source)?
        .representative(model, support)?;
    let da = model
        .singer_hoch_differential(source.chain)?
        .apply(model, &a)?;
    let image = Complex::terms(model, target.chain, &da)?;
    if image.iter().any(|term| term.rank < target.p) {
        return Err(Error::plain(
            "Singer Hochschild tower differential lies below the shell rank",
        ));
    }
    drop(image);
    data.page_d = model.singer_hoch_page(target)?.project(model, &da)?;
    let page_d = differential_coordinates(model, source, support)?;
    model.spend(data.page_d.len() + page_d.len())?;
    if data.page_d != page_d {
        return Err(Error::plain(
            "Singer Hochschild tower failed the page differential comparison",
        ));
    }
    drop(page_d);

    let to_large = relative::Grade::from_large(window.large, source.chain)?;
    let restricted = model.singer_window_map(to_large)?.restrict(model, &a)?;
    drop(a);
    let c = model
        .singer_window_map(to_large.next()?)?
        .restrict(model, &da)?;
    drop(da);
    let d_large = model.singer_hoch_differential(window.larger())?;
    if d_large.apply(model, &restricted)? != c {
        return Err(Error::plain(
            "Singer Hochschild tower failed to restrict the differential",
        ));
    }

    let to_small = model.singer_window_map(window)?;
    let b = to_small.restrict(model, &restricted)?;
    if !model
        .singer_hoch_differential(window.smaller())?
        .apply(model, &b)?
        .is_empty()
    {
        return Err(Error::plain(
            "Singer Hochschild tower restriction is not closed",
        ));
    }
    let homology = model.singer_hoch_homology(window.smaller())?;
    data.partial = homology.project(model, &b)?;
    let b0 = homology.representative(model, &data.partial)?;
    let retained = c.len() + data.page_d.len() + data.partial.len();
    check_storage(retained + restricted.len() + 2 * (b.len() + b0.len()))?;
    let difference = xor(model, &b, &b0)?;
    drop(b);
    let b0_hat = to_small.zero_extend(model, &b0)?;
    drop(b0);
    check_storage(retained + difference.len() + 2 * (restricted.len() + b0_hat.len()))?;
    let mut witness = xor(model, &restricted, &b0_hat)?;
    drop(restricted);

    // The canonical primitive on the smaller window corrects the difference
    // between its two representatives. Extend it by zero before applying d.
    if !difference.is_empty() {
        if window.arity == 0 {
            return Err(Error::plain(
                "Singer Hochschild tower arity-zero representatives disagree",
            ));
        }
        let previous = window.previous()?;
        let incoming = model.singer_hoch_differential(previous.smaller())?;
        let primitive = primitive(model, &incoming, &difference)?;
        let map = model.singer_window_map(previous)?;
        let extended = map.zero_extend(model, &primitive)?;
        let correction = model
            .singer_hoch_differential(previous.larger())?
            .apply(model, &extended)?;
        check_storage(retained + b0_hat.len() + 2 * (witness.len() + correction.len()))?;
        witness = xor(model, &witness, &correction)?;
    }
    drop(difference);
    if !to_small.restrict(model, &witness)?.is_empty() {
        return Err(Error::plain(
            "Singer Hochschild tower witness is not supported on the shell",
        ));
    }
    let image = d_large.apply(model, &witness)?;
    let other_boundary = d_large.apply(model, &b0_hat)?;
    drop(b0_hat);
    check_storage(retained + witness.len() + image.len() + other_boundary.len() + c.len())?;
    if image != xor(model, &c, &other_boundary)? {
        return Err(Error::plain(
            "Singer Hochschild tower witness failed its Hochschild differential identity",
        ));
    }
    data.witness = witness;
    data.shell = model.singer_relative(window.next()?)?.project(model, &c)?;
    let connecting = relative::connect(model, window, &data.partial)?;
    model.spend(data.shell.len() + connecting.len())?;
    if data.shell != connecting {
        return Err(Error::plain(
            "Singer Hochschild tower shell disagrees with the relative connecting map",
        ));
    }
    Ok(data)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rv_poly::hit::transfer::domain::hochschild::Grade as Chain;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn the_second_differential_has_a_nonextendable_partial_class() {
        let mut model = Model::new();
        let source = Grade {
            chain: Chain {
                rank: 4,
                stem: 8,
                shift: 0,
                arity: 1,
            },
            r: 2,
            p: 1,
        };
        let result = success(compute(&mut model, source, &[1]));
        assert_eq!((result.window.small.rank, result.window.large.rank), (2, 3));
        assert_eq!(result.partial, [3]);
        assert_eq!(result.shell, [0]);
        assert_eq!(result.page_d, [0]);
        assert!(result.witness.is_empty());

        let outgoing = success(model.singer_hoch_differential(result.window.larger()));
        let b = success(model.singer_hoch_homology(result.window.smaller()));
        let b0 = success(b.representative(&mut model, &result.partial));
        let map = success(model.singer_window_map(result.window));
        let lifted = success(map.zero_extend(&mut model, &b0));
        assert_eq!(success(outgoing.apply(&mut model, &lifted)), [9, 21]);
        let error = relative::extend_cochain(&mut model, result.window, &result.partial)
            .err()
            .unwrap();
        assert!(error.message.contains("nonzero relative obstruction"));
    }

    #[test]
    fn a_closed_page_lift_can_give_a_nonzero_shell_witness() {
        let mut model = Model::new();
        let source = Grade {
            chain: Chain {
                rank: 4,
                stem: 11,
                shift: 0,
                arity: 2,
            },
            r: 1,
            p: 3,
        };
        let page = success(model.singer_hoch_page(source));
        let actual = success(page.representative(&mut model, &[0]));
        assert!(!actual.is_empty());
        let d = success(model.singer_hoch_differential(source.chain));
        assert!(success(d.apply(&mut model, &actual)).is_empty());
        let result = success(compute(&mut model, source, &[0]));
        assert!(result.page_d.is_empty());
        assert!(result.shell.is_empty());
        assert!(result.partial.is_empty());
        assert_eq!(result.witness, [16, 48]);
        assert!(success(d.apply(&mut model, &result.witness)).is_empty());
        let map = success(model.singer_window_map(result.window));
        assert!(success(map.restrict(&mut model, &result.witness)).is_empty());
    }

    #[test]
    fn the_unit_and_cutoff_validation_use_the_correct_types() {
        let source = Grade {
            chain: Chain {
                rank: 2,
                stem: 0,
                shift: 0,
                arity: 0,
            },
            r: 1,
            p: 0,
        };
        let mut model = Model::new();
        let unit = success(compute(&mut model, source, &[0]));
        assert_eq!(unit.partial, [0]);
        assert!(unit.shell.is_empty() && unit.page_d.is_empty() && unit.witness.is_empty());
        let zero = success(compute(&mut model, source, &[]));
        assert!(zero.partial.is_empty() && zero.shell.is_empty() && zero.witness.is_empty());
        for invalid in [
            Grade { r: 0, ..source },
            Grade {
                p: usize::MAX,
                ..source
            },
            Grade { r: 3, ..source },
        ] {
            assert!(compute(&mut model, invalid, &[]).is_err());
        }
    }
}
