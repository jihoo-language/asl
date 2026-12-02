use std::collections::BTreeMap;

use super::involution::{self, InvolutiveBarcode};
use super::Plumbing;
use crate::error::{Error, Result};
use crate::model::Model;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct PageGrade {
    pub(crate) page: usize,
    pub(crate) layer: usize,
    pub(crate) degree: usize,
}

#[derive(Debug, Default, Eq, PartialEq)]
pub(crate) struct PageRanks {
    pub(crate) dimension: usize,
    pub(crate) differential: usize,
}

pub(crate) fn ranks(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    layers: usize,
    height: i128,
    grade: PageGrade,
) -> Result<PageRanks> {
    validate_grade(layers, grade)?;
    let barcode = involution::column_barcode(model, plumbing, k, layers, height)?;
    barcode_ranks(model, &barcode, grade)
}

pub(crate) fn validate_grade(layers: usize, grade: PageGrade) -> Result<()> {
    if grade.page == 0 {
        return Err(Error::plain("plumbing spectral page must be at least one"));
    }
    if layers == 0 {
        return Err(Error::plain(
            "plumbing spectral sequence requires at least one u layer",
        ));
    }
    if grade.layer >= layers {
        return Err(Error::plain(format!(
            "plumbing spectral layer must be in 0..{layers}"
        )));
    }

    Ok(())
}

pub(crate) fn barcode_ranks(
    model: &mut Model,
    barcode: &InvolutiveBarcode,
    grade: PageGrade,
) -> Result<PageRanks> {
    let bars = barcode.bars();
    model.spend(bars.len())?;
    let column = barcode.cutoff() - grade.layer as i128;
    let total = grade.degree as i128 - grade.layer as i128;
    let page = grade.page as i128;
    let mut ranks = PageRanks::default();
    // A finite bar gives a target at birth and a source at death, both
    // present through the page that pairs them. A surviving bar only gives
    // a class at birth. The source has total degree one higher than the bar.
    for (degree, birth, death) in bars {
        let length = death.map(|death| death - birth);
        if length.is_some_and(|length| length < page) {
            continue;
        }
        if (birth, degree) == (column, total) {
            ranks.dimension += 1;
        }
        if death == Some(column) && degree + 1 == total {
            ranks.dimension += 1;
            if length == Some(page) {
                ranks.differential += 1;
            }
        }
    }
    Ok(ranks)
}

pub(crate) struct SpectralReport {
    pub(crate) differentials: BTreeMap<PageGrade, usize>,
    pub(crate) limit_dimensions: BTreeMap<i128, usize>,
}

impl SpectralReport {
    pub(crate) fn report(&self) -> String {
        let differentials: Vec<_> = self
            .differentials
            .iter()
            .map(|(source, rank)| {
                let PageGrade {
                    page,
                    layer,
                    degree,
                } = *source;
                let target_layer = layer + page;
                let target_degree = degree + page - 1;
                format!(
                    "d{page} ({layer},{degree}) -> ({target_layer},{target_degree}) rank {rank}"
                )
            })
            .collect();
        let limit: Vec<_> = self.limit_dimensions.iter().collect();
        format!(
            "differentials [{}], E_infty total dimensions {limit:?}",
            differentials.join(", ")
        )
    }
}

pub(crate) fn spectral(
    model: &mut Model,
    plumbing: &Plumbing,
    k: &[i128],
    layers: usize,
    height: i128,
) -> Result<SpectralReport> {
    let barcode = involution::column_barcode(model, plumbing, k, layers, height)?;
    barcode_spectral(model, &barcode)
}

pub(crate) fn barcode_spectral(
    model: &mut Model,
    barcode: &InvolutiveBarcode,
) -> Result<SpectralReport> {
    let bars = barcode.bars();
    let count = bars.len();
    model.spend(count * (1 + count.max(1).ilog2() as usize))?;
    let last_column = barcode.cutoff();
    let mut report = SpectralReport {
        differentials: BTreeMap::new(),
        limit_dimensions: BTreeMap::new(),
    };
    for (degree, birth, death) in bars {
        let rank = if let Some(death) = death {
            // At the death column, the killing cell has total degree
            // degree + 1 and cell degree degree + 1 + layer.
            let layer = last_column - death;
            let source = PageGrade {
                page: (death - birth) as usize,
                layer: layer as usize,
                degree: (degree + 1 + layer) as usize,
            };
            report.differentials.entry(source).or_default()
        } else {
            report.limit_dimensions.entry(degree).or_default()
        };
        *rank += 1;
    }
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plumbing::sublevel;

    fn success<T>(result: Result<T>) -> T {
        result.unwrap_or_else(|error| panic!("{error}"))
    }

    #[test]
    fn paired_stars_have_a_second_differential() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(
            &mut model,
            &[-2, -2, -2, -2, -3, -2, -2, -2, -2, -3, -22],
            &[
                [0, 1],
                [0, 2],
                [0, 3],
                [0, 4],
                [5, 6],
                [5, 7],
                [5, 8],
                [5, 9],
                [0, 10],
                [5, 10],
            ],
        ));
        let k = [0, 0, 0, 0, 1, 0, 0, 0, 0, 1, -4];
        let vertices = success(sublevel::vertices(&mut model, &plumbing, &k, 1));
        assert_eq!(vertices.len(), 204);
        assert!(vertices.keys().all(|vertex| vertex[10] == 0));
        let mut at = |page, layer, degree| {
            model.reset_work();
            success(ranks(
                &mut model,
                &plumbing,
                &k,
                3,
                1,
                PageGrade {
                    page,
                    layer,
                    degree,
                },
            ))
        };
        assert_eq!(
            at(1, 0, 0),
            PageRanks {
                dimension: 1,
                differential: 0
            }
        );
        assert_eq!(
            at(2, 0, 0),
            PageRanks {
                dimension: 1,
                differential: 1
            }
        );
        assert_eq!(
            at(2, 2, 1),
            PageRanks {
                dimension: 1,
                differential: 0
            }
        );
        assert_eq!(at(3, 0, 0), PageRanks::default());
        assert_eq!(at(3, 2, 1), PageRanks::default());
        for (layer, degree) in [(1, 0), (2, 0), (0, 1), (1, 1)] {
            assert_eq!(
                at(usize::MAX, layer, degree),
                PageRanks {
                    dimension: 1,
                    differential: 0
                }
            );
        }

        model.reset_work();
        let report = success(spectral(&mut model, &plumbing, &k, 3, 1));
        assert_eq!(
            report.differentials,
            BTreeMap::from([(
                PageGrade {
                    page: 2,
                    layer: 0,
                    degree: 0
                },
                1
            )])
        );
        assert_eq!(
            report.limit_dimensions,
            BTreeMap::from([(-2, 1), (-1, 1), (0, 1), (1, 1)])
        );

        model.reset_work();
        assert_eq!(
            success(ranks(
                &mut model,
                &plumbing,
                &k,
                1,
                1,
                PageGrade {
                    page: 1,
                    layer: 0,
                    degree: 1,
                },
            )),
            PageRanks {
                dimension: 1,
                differential: 0
            }
        );
    }

    #[test]
    fn first_page_and_validation() {
        let mut model = Model::new();
        let plumbing = success(Plumbing::new(
            &mut model,
            &[-2, -2, -2, -2, -3],
            &[[0, 1], [0, 2], [0, 3], [0, 4]],
        ));
        let k = [0, 0, 0, 0, 1];
        let grade = PageGrade {
            page: 1,
            layer: 0,
            degree: 0,
        };
        assert_eq!(
            success(ranks(&mut model, &plumbing, &k, 3, 0, grade)),
            PageRanks {
                dimension: 2,
                differential: 1
            }
        );
        assert_eq!(
            success(ranks(&mut model, &plumbing, &k, 1, 0, grade)),
            PageRanks {
                dimension: 2,
                differential: 0
            }
        );
        assert_eq!(
            success(ranks(&mut model, &plumbing, &k, 3, -1, grade)),
            PageRanks::default()
        );
        assert_eq!(
            success(ranks(
                &mut model,
                &plumbing,
                &k,
                3,
                0,
                PageGrade {
                    degree: usize::MAX,
                    ..grade
                }
            )),
            PageRanks::default()
        );
        for (layers, grade) in [
            (0, grade),
            (3, PageGrade { page: 0, ..grade }),
            (3, PageGrade { layer: 3, ..grade }),
            (usize::MAX, grade),
        ] {
            assert!(ranks(&mut model, &plumbing, &k, layers, 0, grade).is_err());
        }
        let empty = success(spectral(&mut model, &plumbing, &k, 3, -1));
        assert!(empty.differentials.is_empty());
        assert!(empty.limit_dimensions.is_empty());
    }
}
