//! Fitting mixture experiments: Scheffé canonical polynomials.
//!
//! In a mixture the factors are proportions and add to 1 in every run. The
//! ordinary polynomials cannot be fitted to that: the intercept equals the sum
//! of the linear columns, and each square is a combination of the linear terms
//! and the products (`x₁² = x₁ − x₁x₂ − x₁x₃ − …`). Substituting those
//! identities leaves the canonical forms, which have neither an intercept nor
//! squares:
//!
//! - linear: `Σ βᵢxᵢ`
//! - quadratic: `… + Σᵢ<ⱼ βᵢⱼxᵢxⱼ`
//! - special cubic: `… + Σᵢ<ⱼ<ₖ βᵢⱼₖxᵢxⱼxₖ`
//!
//! `βᵢ` is the response of component `i` alone; `βᵢⱼ` is the departure of the
//! blend of `i` and `j` from the straight line between them -- positive when
//! they blend better than that, if a larger response is better.
//!
//! Reference: Scheffé, H. (1958). "Experiments with mixtures", *JRSS B* 20(2),
//! 344–360; Cornell, J.A. (2002). *Experiments with Mixtures*, 3rd ed., Ch. 2
//! and 5.

use u_numflow::matrix::Matrix;

use crate::analysis::anova::{f_pvalue, pure_error, PureError};
use crate::analysis::{error_sum_of_squares, has_no_variation};
use crate::{design::DesignMatrix, error::DoeError};

/// How far the proportions of a run may add up from 1: enough for proportions
/// written with six decimals, not for percentages.
const TOTAL_TOLERANCE: f64 = 1e-5;

/// Which canonical polynomial to fit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MixtureModel {
    /// One term per component: the components do not interact.
    Linear,
    /// Adds a term for every pair of components.
    Quadratic,
    /// Adds a term for every three components as well.
    SpecialCubic,
}

impl MixtureModel {
    /// The components of each term, in the order of the coefficients: the
    /// single components, then the pairs, then the triples, each in
    /// lexicographic order.
    fn terms(self, components: usize) -> Vec<Vec<usize>> {
        let q = components;
        let mut terms: Vec<Vec<usize>> = (0..q).map(|i| vec![i]).collect();
        if self != MixtureModel::Linear {
            terms.extend((0..q).flat_map(|i| (i + 1..q).map(move |j| vec![i, j])));
        }
        if self == MixtureModel::SpecialCubic {
            for i in 0..q {
                for j in i + 1..q {
                    terms.extend((j + 1..q).map(|k| vec![i, j, k]));
                }
            }
        }
        terms
    }
}

/// One term of a fitted mixture model.
#[derive(Debug, Clone, PartialEq)]
pub struct MixtureTerm {
    /// The component names joined with `":"`, e.g. `"A"` or `"A:B"`.
    pub name: String,
    /// The coefficient. For a single component, its fitted response alone; for
    /// several, how far their blend departs from the lower-order terms.
    pub coefficient: f64,
    /// Standard error of the coefficient; `None` with no residual degrees of
    /// freedom.
    pub std_error: Option<f64>,
    /// `coefficient / std_error`, for the blending terms (two components or
    /// more). `None` for a single component, whose coefficient is a response
    /// level: that it is not zero says nothing about the component's effect.
    /// Also `None` when `std_error` is `None` or 0.
    pub t_statistic: Option<f64>,
    /// Two-sided p-value of `t_statistic`; `None` whenever that is.
    pub p_value: Option<f64>,
}

/// An F test of a fit: a sum of squares against an error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MixtureTest {
    /// Sum of squares of what is tested.
    pub sum_of_squares: f64,
    /// Its degrees of freedom.
    pub df: usize,
    /// The F statistic; `None` when there is no error to test against.
    pub f_statistic: Option<f64>,
    /// Its p-value; `None` whenever `f_statistic` is.
    pub p_value: Option<f64>,
}

/// A fitted mixture model.
#[derive(Debug, Clone)]
pub struct MixtureFit {
    /// The polynomial fitted.
    pub model: MixtureModel,
    /// Number of components.
    pub component_count: usize,
    /// One entry per term: the components, then the pairs, then the triples.
    pub terms: Vec<MixtureTerm>,
    /// The model against the mean of the responses -- does the response depend
    /// on the composition at all? -- on `terms − 1` degrees of freedom (the
    /// linear terms contain the mean, as the proportions add to 1).
    pub regression: MixtureTest,
    /// Residual sum of squares; exactly 0 when it is no larger than the
    /// rounding error of the fit.
    pub residual_ss: f64,
    /// Residual degrees of freedom: `runs − terms`.
    pub residual_df: usize,
    /// Total sum of squares about the mean.
    pub total_ss: f64,
    /// `1 − residual_ss / total_ss`.
    pub r_squared: f64,
    /// Adjusted R².
    pub r_squared_adj: f64,
    /// Fitted values, one per run.
    pub fitted: Vec<f64>,
    /// Residuals `y − fitted`, one per run.
    pub residuals: Vec<f64>,
    /// Pure error, when some composition was run more than once.
    pub pure_error: Option<PureError>,
    /// Lack of fit, tested against the pure error: a small p-value says the
    /// polynomial is too simple. `None` without pure error or when the
    /// compositions leave no degrees of freedom for it.
    pub lack_of_fit: Option<MixtureTest>,
}

impl MixtureFit {
    /// The predicted response at `composition`.
    ///
    /// # Errors
    /// As [`predict_mixture`].
    pub fn predict(&self, composition: &[f64]) -> Result<f64, DoeError> {
        let coefficients: Vec<f64> = self.terms.iter().map(|t| t.coefficient).collect();
        predict_mixture(
            &coefficients,
            self.component_count,
            self.model,
            &[composition],
        )
        .map(|y| y[0])
    }
}

/// Fits a Scheffé canonical polynomial to a mixture experiment.
///
/// `design` holds the proportions of the components in each run -- from
/// [`simplex_lattice`](crate::design::mixture::simplex_lattice),
/// [`simplex_centroid`](crate::design::mixture::simplex_centroid) or any other
/// set of compositions -- and `responses` one response per run.
///
/// # Complexity
/// `O(n p² + p³)` for `n` runs and `p` terms.
///
/// # Errors
///
/// [`DoeError::DimensionMismatch`] if there is not one response per run or a
/// run is of the wrong length; [`DoeError::EmptyInput`] for a design with no
/// runs or components; [`DoeError::NotAComposition`] for a run with a negative
/// proportion or whose proportions do not add to 1 (divide percentages by
/// 100); [`DoeError::OverSpecifiedModel`]
/// if the model has more terms than there are runs;
/// [`DoeError::SingularModel`] if the runs cannot tell its terms apart (a
/// quadratic model of compositions that never blend some pair).
///
/// # Examples
///
/// The elongation of yarn spun from three polymers (Cornell 2002, Ch. 2),
/// replicated runs of a {3, 2} lattice:
///
/// ```
/// use u_doe::analysis::mixture::{fit_mixture, MixtureModel};
/// use u_doe::design::DesignMatrix;
///
/// let runs = [
///     ([1.0, 0.0, 0.0], vec![11.0, 12.4]),
///     ([0.5, 0.5, 0.0], vec![15.0, 14.8, 16.1]),
///     ([0.0, 1.0, 0.0], vec![8.8, 10.0]),
///     ([0.0, 0.5, 0.5], vec![10.0, 9.7, 11.8]),
///     ([0.0, 0.0, 1.0], vec![16.8, 16.0]),
///     ([0.5, 0.0, 0.5], vec![17.7, 16.4, 16.6]),
/// ];
/// let mut data = Vec::new();
/// let mut elongation = Vec::new();
/// for (blend, values) in runs {
///     for y in values {
///         data.push(blend.to_vec());
///         elongation.push(y);
///     }
/// }
/// let design = DesignMatrix {
///     data,
///     factor_names: vec!["PE".into(), "PS".into(), "PP".into()],
/// };
/// let fit = fit_mixture(&design, &elongation, MixtureModel::Quadratic).unwrap();
/// // PE and PS stretch further together than either does alone.
/// assert_eq!(fit.terms[3].name, "PE:PS");
/// assert!((fit.terms[3].coefficient - 19.0).abs() < 1e-9);
/// assert!(fit.terms[3].p_value.unwrap() < 0.001);
/// ```
pub fn fit_mixture(
    design: &DesignMatrix,
    responses: &[f64],
    model: MixtureModel,
) -> Result<MixtureFit, DoeError> {
    let n = design.run_count();
    if responses.len() != n {
        return Err(DoeError::DimensionMismatch {
            parameter: "responses",
            index: None,
            expected: n,
            got: responses.len(),
            counted: "one response per run",
        });
    }
    design.check_not_empty()?;
    design.check_shape()?;
    for (run, blend) in design.data.iter().enumerate() {
        check_composition(blend, "design", run)?;
    }

    let q = design.factor_count();
    let terms = model.terms(q);
    let p = terms.len();
    if p > n {
        // The mean is one of the linear terms here, not one term more.
        return Err(DoeError::OverSpecifiedModel {
            terms: p - 1,
            runs: n,
        });
    }

    let rows: Vec<Vec<f64>> = design.data.iter().map(|x| model_row(&terms, x)).collect();
    let refs: Vec<&[f64]> = rows.iter().map(Vec::as_slice).collect();
    let x = Matrix::from_rows(&refs);
    let xt = x.transpose();
    let xtx = xt
        .mul_mat(&x)
        .expect("X' is p x n and X is n x p by construction");
    let xtx_inv = xtx.inverse().map_err(|_| DoeError::SingularModel)?;
    let xty = xt
        .mul_vec(responses)
        .expect("X' has n columns and there are n responses, checked above");
    let beta = xtx_inv
        .mul_vec(&xty)
        .expect("(X'X)^-1 is p x p and X'y has p entries by construction");

    let fitted: Vec<f64> = rows.iter().map(|row| dot(row, &beta)).collect();
    let residuals: Vec<f64> = responses.iter().zip(&fitted).map(|(y, f)| y - f).collect();
    let residual_ss = error_sum_of_squares(residuals.iter().map(|r| r * r).sum(), responses);
    let residual_df = n - p;
    let mean = responses.iter().sum::<f64>() / n as f64;
    let total_ss: f64 = responses.iter().map(|y| (y - mean).powi(2)).sum();
    let ms_residual = (residual_df > 0).then_some(residual_ss / residual_df as f64);

    let (r_squared, r_squared_adj) = if has_no_variation(total_ss, responses) {
        (1.0, 1.0)
    } else {
        let r2 = 1.0 - residual_ss / total_ss;
        let adjusted = ms_residual.map_or(r2, |ms| 1.0 - ms / (total_ss / (n - 1) as f64));
        (r2, adjusted)
    };

    let fit_terms = terms
        .iter()
        .enumerate()
        .map(|(j, components)| {
            let std_error = ms_residual.map(|ms| (ms * xtx_inv.get(j, j)).sqrt());
            let t_statistic = std_error
                .filter(|&se| se > 0.0 && components.len() > 1)
                .map(|se| beta[j] / se);
            MixtureTerm {
                name: components
                    .iter()
                    .map(|&c| design.factor_names[c].as_str())
                    .collect::<Vec<_>>()
                    .join(":"),
                coefficient: beta[j],
                std_error,
                t_statistic,
                // t² on df degrees of freedom is F on (1, df).
                p_value: t_statistic.map(|t| f_pvalue(t * t, 1, residual_df)),
            }
        })
        .collect();

    let regression = test(
        (total_ss - residual_ss).max(0.0),
        p - 1,
        ms_residual.map(|ms| (ms, residual_df)),
    );
    let pure = pure_error(design, responses, &vec![0; n]);
    let lack_of_fit = pure
        .as_ref()
        .filter(|pure| residual_df > pure.df)
        .map(|pure| {
            test(
                error_sum_of_squares((residual_ss - pure.sum_of_squares).max(0.0), responses),
                residual_df - pure.df,
                Some((pure.sum_of_squares / pure.df as f64, pure.df)),
            )
        });

    Ok(MixtureFit {
        model,
        component_count: q,
        terms: fit_terms,
        regression,
        residual_ss,
        residual_df,
        total_ss,
        r_squared,
        r_squared_adj,
        fitted,
        residuals,
        pure_error: pure,
        lack_of_fit,
    })
}

/// The response a mixture model predicts at each of `compositions`.
///
/// `coefficients` are those of [`MixtureFit::terms`], in that order. To find
/// the best blend, predict over a fine lattice
/// ([`simplex_lattice`](crate::design::mixture::simplex_lattice)) and take the
/// best row, or pass the predictions of several responses to
/// [`optimize_desirability`](crate::optimization::desirability::optimize_desirability).
///
/// # Errors
/// [`DoeError::ParameterOutOfRange`] for `component_count` 0;
/// [`DoeError::DimensionMismatch`] if `coefficients` is not the length of
/// `model` in that many components, or a composition does not have one
/// proportion per component; [`DoeError::NotAComposition`] if one has a
/// negative proportion or does not add to 1.
pub fn predict_mixture(
    coefficients: &[f64],
    component_count: usize,
    model: MixtureModel,
    compositions: &[&[f64]],
) -> Result<Vec<f64>, DoeError> {
    if component_count == 0 {
        return Err(DoeError::count_out_of_range("component_count", 1.., 0));
    }
    // Count the terms before listing them: the count comes from the caller.
    let q = component_count as u128;
    let mut expected = q;
    if model != MixtureModel::Linear {
        expected = expected.saturating_add(q.saturating_mul(q - 1) / 2);
    }
    if model == MixtureModel::SpecialCubic {
        let pairs = q.saturating_mul(q - 1) / 2;
        expected = expected.saturating_add(pairs.saturating_mul(q.saturating_sub(2)) / 3);
    }
    if coefficients.len() as u128 != expected {
        return Err(DoeError::DimensionMismatch {
            parameter: "coefficients",
            index: None,
            expected: usize::try_from(expected).unwrap_or(usize::MAX),
            got: coefficients.len(),
            counted: "the terms of the model in that many components",
        });
    }
    let terms = model.terms(component_count);
    compositions
        .iter()
        .enumerate()
        .map(|(point, x)| {
            if x.len() != component_count {
                return Err(DoeError::DimensionMismatch {
                    parameter: "compositions",
                    index: Some(point),
                    expected: component_count,
                    got: x.len(),
                    counted: "one proportion per component",
                });
            }
            check_composition(x, "compositions", point)?;
            Ok(dot(&model_row(&terms, x), coefficients))
        })
        .collect()
}

/// Refuses proportions that are negative, not finite, or do not add to 1.
fn check_composition(x: &[f64], parameter: &'static str, index: usize) -> Result<(), DoeError> {
    if x.iter().any(|v| !v.is_finite()) {
        return Err(DoeError::ValueNotFinite {
            parameter,
            index: Some(index),
        });
    }
    let total: f64 = x.iter().sum();
    let lowest = x.iter().copied().fold(f64::INFINITY, f64::min);
    if lowest < -TOTAL_TOLERANCE || (total - 1.0).abs() > TOTAL_TOLERANCE {
        return Err(DoeError::NotAComposition {
            parameter,
            index,
            total,
            lowest,
        });
    }
    Ok(())
}

fn model_row(terms: &[Vec<usize>], x: &[f64]) -> Vec<f64> {
    terms
        .iter()
        .map(|components| components.iter().map(|&c| x[c]).product())
        .collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// An F test of `sum_of_squares` on `df` against an error mean square and its
/// degrees of freedom; no statistic without degrees of freedom on both sides
/// or with an error of exactly 0.
fn test(sum_of_squares: f64, df: usize, error: Option<(f64, usize)>) -> MixtureTest {
    let error = error.filter(|&(ms, _)| ms > 0.0 && df > 0);
    let f_statistic = error.map(|(ms, _)| sum_of_squares / df as f64 / ms);
    MixtureTest {
        sum_of_squares,
        df,
        f_statistic,
        p_value: f_statistic
            .zip(error)
            .map(|(f, (_, error_df))| f_pvalue(f, df, error_df)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::design::mixture::{simplex_centroid, simplex_lattice};

    /// Yarn elongation, Cornell (2002), Ch. 2: a replicated {3, 2} lattice.
    fn yarn() -> (DesignMatrix, Vec<f64>) {
        let runs: [([f64; 3], &[f64]); 6] = [
            ([1.0, 0.0, 0.0], &[11.0, 12.4]),
            ([0.5, 0.5, 0.0], &[15.0, 14.8, 16.1]),
            ([0.0, 1.0, 0.0], &[8.8, 10.0]),
            ([0.0, 0.5, 0.5], &[10.0, 9.7, 11.8]),
            ([0.0, 0.0, 1.0], &[16.8, 16.0]),
            ([0.5, 0.0, 0.5], &[17.7, 16.4, 16.6]),
        ];
        let mut data = Vec::new();
        let mut y = Vec::new();
        for (blend, values) in runs {
            for &v in values {
                data.push(blend.to_vec());
                y.push(v);
            }
        }
        let factor_names = ["A", "B", "C"].map(String::from).to_vec();
        (DesignMatrix { data, factor_names }, y)
    }

    fn close(got: f64, want: f64, tolerance: f64) {
        assert!((got - want).abs() <= tolerance, "{got} vs {want}");
    }

    #[test]
    fn reproduces_the_published_yarn_analysis() {
        let (design, y) = yarn();
        let fit = fit_mixture(&design, &y, MixtureModel::Quadratic).expect("fitted");
        let names: Vec<&str> = fit.terms.iter().map(|t| t.name.as_str()).collect();
        assert_eq!(names, ["A", "B", "C", "A:B", "A:C", "B:C"]);
        for (term, (coefficient, std_error)) in fit.terms.iter().zip([
            (11.7, 0.604),
            (9.4, 0.604),
            (16.4, 0.604),
            (19.0, 2.608),
            (11.4, 2.608),
            (-9.6, 2.608),
        ]) {
            close(term.coefficient, coefficient, 1e-9);
            close(term.std_error.expect("df left"), std_error, 6e-4);
        }
        assert_eq!(fit.residual_df, 9);
        close(fit.residual_ss, 6.56, 1e-9);
        close(fit.total_ss, 134.856, 1e-9);
        close(fit.regression.sum_of_squares, 128.296, 1e-9);
        assert_eq!(fit.regression.df, 5);
        close(fit.regression.f_statistic.expect("tested"), 35.20, 5e-3);
        close(fit.r_squared, 0.9514, 5e-5);
        close(fit.r_squared_adj, 0.9243, 1e-4);
        // Saturated in the six blends: all error is pure, nothing lacks fit.
        assert_eq!(fit.pure_error.expect("replicated").df, 9);
        assert!(fit.lack_of_fit.is_none());
    }

    #[test]
    fn a_component_alone_has_no_significance_test() {
        let (design, y) = yarn();
        let fit = fit_mixture(&design, &y, MixtureModel::Quadratic).expect("fitted");
        for term in &fit.terms {
            assert_eq!(term.t_statistic.is_some(), term.name.contains(':'));
            assert_eq!(term.p_value.is_some(), term.name.contains(':'));
        }
    }

    /// The straight-line blend cannot follow the yarn's midpoints.
    #[test]
    fn lack_of_fit_rejects_the_linear_model() {
        let (design, y) = yarn();
        let fit = fit_mixture(&design, &y, MixtureModel::Linear).expect("fitted");
        let lack = fit.lack_of_fit.expect("three blends more than terms");
        assert_eq!((lack.df, fit.residual_df), (3, 12));
        assert!(lack.p_value.expect("tested") < 1e-3);
        let pure = fit.pure_error.expect("replicated");
        close(
            lack.sum_of_squares + pure.sum_of_squares,
            fit.residual_ss,
            1e-9,
        );
    }

    /// The canonical quadratic and the ordinary one with a component left out
    /// span the same functions, so they fit the same surface.
    #[test]
    fn agrees_with_the_quadratic_in_all_but_one_component() {
        let (design, y) = yarn();
        let fit = fit_mixture(&design, &y, MixtureModel::Quadratic).expect("fitted");
        let slack = DesignMatrix {
            data: design.data.iter().map(|r| r[..2].to_vec()).collect(),
            factor_names: vec!["A".into(), "B".into()],
        };
        let rsm = crate::analysis::rsm::fit_rsm(&slack, &y).expect("fitted");
        close(fit.r_squared, rsm.r_squared, 1e-12);
        for blend in simplex_lattice(3, 5).expect("a lattice").data {
            close(
                fit.predict(&blend).expect("a blend"),
                rsm.predict(&blend[..2]).expect("a point"),
                1e-9,
            );
        }
    }

    /// A surface of the model's own form comes back exactly, whatever the
    /// number of components.
    #[test]
    fn recovers_the_coefficients_of_each_model() {
        for model in [
            MixtureModel::Linear,
            MixtureModel::Quadratic,
            MixtureModel::SpecialCubic,
        ] {
            for q in 2..=6 {
                let design = simplex_centroid(q).expect("a centroid design");
                let truth: Vec<f64> = (0..model.terms(q).len())
                    .map(|i| 3.0 + ((i * 7) % 11) as f64 - 5.0 * (i % 2) as f64)
                    .collect();
                let blends: Vec<&[f64]> = design.data.iter().map(Vec::as_slice).collect();
                let y = predict_mixture(&truth, q, model, &blends).expect("predicted");
                let fit = fit_mixture(&design, &y, model).expect("fitted");
                for (term, want) in fit.terms.iter().zip(&truth) {
                    close(term.coefficient, *want, 1e-7);
                }
                // No error left, so nothing is tested against rounding.
                assert_eq!(fit.residual_ss, 0.0, "{model:?} q = {q}");
                assert!(fit.terms.iter().all(|t| t.p_value.is_none()));
            }
        }
    }

    #[test]
    fn refuses_what_is_not_a_mixture_and_says_where() {
        let (mut design, y) = yarn();
        for run in &mut design.data {
            run.iter_mut().for_each(|x| *x *= 100.0);
        }
        assert_eq!(
            fit_mixture(&design, &y, MixtureModel::Linear).expect_err("percentages"),
            DoeError::NotAComposition {
                parameter: "design",
                index: 0,
                total: 100.0,
                lowest: 0.0,
            }
        );
        let (mut design, y) = yarn();
        design.data[4] = vec![1.5, -0.5, 0.0];
        let refused = fit_mixture(&design, &y, MixtureModel::Linear).expect_err("negative");
        assert_eq!(
            refused,
            DoeError::NotAComposition {
                parameter: "design",
                index: 4,
                total: 1.0,
                lowest: -0.5,
            }
        );
    }

    #[test]
    fn refuses_models_the_runs_cannot_carry() {
        // Seven terms, six blends without replication.
        let lattice = simplex_lattice(3, 2).expect("a lattice");
        assert_eq!(
            fit_mixture(&lattice, &[1.0; 6], MixtureModel::SpecialCubic).expect_err("too many"),
            DoeError::OverSpecifiedModel { terms: 6, runs: 6 }
        );
        // Enough runs, but the three components never meet.
        let (design, y) = yarn();
        assert_eq!(
            fit_mixture(&design, &y, MixtureModel::SpecialCubic).expect_err("no triple blend"),
            DoeError::SingularModel
        );
    }

    #[test]
    fn prediction_checks_the_model_and_the_points() {
        let coefficients = [1.0, 2.0, 3.0];
        let refused = predict_mixture(&coefficients, 3, MixtureModel::Quadratic, &[]);
        assert!(matches!(
            refused,
            Err(DoeError::DimensionMismatch {
                parameter: "coefficients",
                expected: 6,
                got: 3,
                ..
            })
        ));
        let refused = predict_mixture(&coefficients, usize::MAX, MixtureModel::SpecialCubic, &[]);
        assert!(matches!(refused, Err(DoeError::DimensionMismatch { .. })));
        let refused = predict_mixture(&coefficients, 3, MixtureModel::Linear, &[&[0.5, 0.5]]);
        assert!(matches!(
            refused,
            Err(DoeError::DimensionMismatch {
                parameter: "compositions",
                index: Some(0),
                ..
            })
        ));
    }
}
