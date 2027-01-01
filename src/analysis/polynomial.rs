//! The least-squares fit shared by the polynomial models of a response --
//! the surfaces of [`rsm`](crate::analysis::rsm) and the blends of
//! [`mixture`](crate::analysis::mixture) -- and the tests read from it.

use u_numflow::matrix::Matrix;

use crate::analysis::anova::{f_pvalue, pure_error, PureError};
use crate::analysis::{error_sum_of_squares, has_no_variation};
use crate::{design::DesignMatrix, error::DoeError};

/// One term of a fitted polynomial.
#[derive(Debug, Clone, PartialEq)]
pub struct FitTerm {
    /// What the coefficient multiplies, in factor names: `"A"`, `"A^2"`,
    /// `"A:B"`, or `"Intercept"`.
    pub name: String,
    /// The fitted coefficient.
    pub coefficient: f64,
    /// Standard error of the coefficient; `None` with no residual degrees of
    /// freedom.
    pub std_error: Option<f64>,
    /// `coefficient / std_error`. `None` when `std_error` is `None` or 0, and
    /// for a single component of a mixture, whose coefficient is a response
    /// level: that it is not zero says nothing about the component's effect.
    pub t_statistic: Option<f64>,
    /// Two-sided p-value of `t_statistic`; `None` whenever that is.
    pub p_value: Option<f64>,
}

/// An F test of a fit: a sum of squares against an error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitTest {
    /// Sum of squares of what is tested.
    pub sum_of_squares: f64,
    /// Its degrees of freedom.
    pub df: usize,
    /// The F statistic; `None` when there is no error to test against.
    pub f_statistic: Option<f64>,
    /// Its p-value; `None` whenever `f_statistic` is.
    pub p_value: Option<f64>,
}

/// One column of the model matrix.
pub(crate) struct Column {
    pub name: String,
    /// Whether a t test of the coefficient says anything.
    pub tested: bool,
}

pub(crate) struct PolynomialFit {
    pub terms: Vec<FitTerm>,
    pub regression: FitTest,
    pub residual_ss: f64,
    pub residual_df: usize,
    pub total_ss: f64,
    pub r_squared: f64,
    pub r_squared_adj: f64,
    pub r_squared_pred: Option<f64>,
    pub fitted: Vec<f64>,
    pub residuals: Vec<f64>,
    pub pure_error: Option<PureError>,
    pub lack_of_fit: Option<FitTest>,
}

/// Fits `responses` to the model matrix `rows` (one row per run, one entry per
/// column), whose columns span the mean.
///
/// The caller has checked the shapes, that there is a column, and that there
/// are no more columns than runs.
///
/// # Errors
/// [`DoeError::SingularModel`] if the runs cannot tell the columns apart.
pub(crate) fn fit(
    design: &DesignMatrix,
    responses: &[f64],
    rows: &[Vec<f64>],
    columns: Vec<Column>,
) -> Result<PolynomialFit, DoeError> {
    let (n, p) = (rows.len(), columns.len());
    let refs: Vec<&[f64]> = rows.iter().map(Vec::as_slice).collect();
    let x = Matrix::from_rows(&refs);
    let xt = x.transpose();
    let xtx = xt
        .mul_mat(&x)
        .expect("X' is p x n and X is n x p by construction");
    let xtx_inv = xtx.inverse().map_err(|_| DoeError::SingularModel)?;
    let xty = xt
        .mul_vec(responses)
        .expect("X' has n columns and there are n responses, by the caller's check");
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

    // The error of predicting each run from the others, without refitting:
    // the residual over one minus the run's leverage.
    let left_out: Option<f64> = rows
        .iter()
        .zip(&residuals)
        .map(|(row, residual)| {
            let spread = xtx_inv
                .mul_vec(row)
                .expect("(X'X)^-1 is p x p and a row has p entries by construction");
            let rest = 1.0 - dot(row, &spread);
            // A run with all the leverage is the only one to tell of some term.
            (rest > 1e-9).then(|| (residual / rest).powi(2))
        })
        .sum();

    let (r_squared, r_squared_adj, r_squared_pred) = if has_no_variation(total_ss, responses) {
        (1.0, 1.0, left_out.map(|_| 1.0))
    } else {
        let r2 = 1.0 - residual_ss / total_ss;
        let adjusted = ms_residual.map_or(r2, |ms| 1.0 - ms / (total_ss / (n - 1) as f64));
        let predicted = left_out.map(|ss| {
            if residual_ss > 0.0 {
                1.0 - ss / total_ss
            } else {
                1.0
            }
        });
        (r2, adjusted, predicted)
    };

    let terms = columns
        .into_iter()
        .enumerate()
        .map(|(j, column)| {
            let std_error = ms_residual.map(|ms| (ms * xtx_inv.get(j, j)).sqrt());
            let t_statistic = std_error
                .filter(|&se| se > 0.0 && column.tested)
                .map(|se| beta[j] / se);
            FitTerm {
                name: column.name,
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

    Ok(PolynomialFit {
        terms,
        regression,
        residual_ss,
        residual_df,
        total_ss,
        r_squared,
        r_squared_adj,
        r_squared_pred,
        fitted,
        residuals,
        pure_error: pure,
        lack_of_fit,
    })
}

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// An F test of `sum_of_squares` on `df` against an error mean square and its
/// degrees of freedom; no statistic without degrees of freedom on both sides
/// or with an error of exactly 0.
fn test(sum_of_squares: f64, df: usize, error: Option<(f64, usize)>) -> FitTest {
    let error = error.filter(|&(ms, _)| ms > 0.0 && df > 0);
    let f_statistic = error.map(|(ms, _)| sum_of_squares / df as f64 / ms);
    FitTest {
        sum_of_squares,
        df,
        f_statistic,
        p_value: f_statistic
            .zip(error)
            .map(|(f, (_, error_df))| f_pvalue(f, df, error_df)),
    }
}
