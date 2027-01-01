//! Response Surface Methodology (RSM) — polynomial models of a response.
//!
//! Fits a polynomial of up to second order to experimental data by ordinary
//! least squares, tests its terms and whether it is enough, and follows it:
//! prediction and the path of steepest ascent.
//!
//! # Model
//!
//! `ŷ = β₀ + Σ βᵢxᵢ + Σ βᵢᵢxᵢ² + Σᵢ<ⱼ βᵢⱼxᵢxⱼ`, or the part of it that
//! [`RsmModel`] names.
//!
//! Coefficients are estimated as β = (X'X)⁻¹ X'y.
//!
//! Reference: Montgomery, D.C. (2019). *Introduction to Statistical Quality
//! Control*, 8th ed., Sections 11.2–11.3. Wiley.

use std::ops::Bound;

use crate::analysis::anova::PureError;
use crate::analysis::polynomial::{self, dot, Column};
pub use crate::analysis::polynomial::{FitTerm, FitTest};
use crate::{design::DesignMatrix, error::DoeError};

/// Which terms of the second-order polynomial to fit. The intercept is always
/// one of them.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum RsmModel {
    /// The factors themselves.
    Linear,
    /// Adds the product of every two factors.
    Interaction,
    /// Adds the square of every factor: the full second-order model.
    #[default]
    Quadratic,
    /// The terms named, as [`FitTerm::name`] writes them: `"A"`, `"A^2"`,
    /// `"A:B"` (or `"B:A"`). `"Intercept"` may be named and changes nothing.
    /// Their order does not matter: a fit lists them in the order of the full
    /// model.
    ///
    /// A term is fitted as named, without the lower-order terms it is usually
    /// kept with (`"A:B"` without `"A"`).
    Terms(Vec<String>),
}

/// A term of the polynomial, by factor; the order is that of the full model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Term {
    Intercept,
    Linear(usize),
    Square(usize),
    Product(usize, usize),
}

impl Term {
    fn at(self, x: &[f64]) -> f64 {
        match self {
            Term::Intercept => 1.0,
            Term::Linear(i) => x[i],
            Term::Square(i) => x[i] * x[i],
            Term::Product(i, j) => x[i] * x[j],
        }
    }

    fn name(self, factors: &[String]) -> String {
        match self {
            Term::Intercept => "Intercept".to_string(),
            Term::Linear(i) => factors[i].clone(),
            Term::Square(i) => format!("{}^2", factors[i]),
            Term::Product(i, j) => format!("{}:{}", factors[i], factors[j]),
        }
    }

    /// The term `name` stands for, or `None`.
    fn named(name: &str, factors: &[String]) -> Option<Self> {
        let factor = |s: &str| factors.iter().position(|f| f == s);
        if let Some(i) = factor(name) {
            return Some(Term::Linear(i));
        }
        if name == "Intercept" {
            return Some(Term::Intercept);
        }
        if let Some(i) = name.strip_suffix("^2").and_then(factor) {
            return Some(Term::Square(i));
        }
        // A factor's own name may hold a colon, so every one is tried.
        name.match_indices(':').find_map(|(at, _)| {
            let (i, j) = (factor(&name[..at])?, factor(&name[at + 1..])?);
            (i != j).then(|| Term::Product(i.min(j), i.max(j)))
        })
    }
}

impl RsmModel {
    /// How many terms the model has in `k` factors, the intercept included,
    /// without listing them: the full model grows with the square of `k`.
    fn size(&self, factors: &[String]) -> Result<usize, DoeError> {
        let k = factors.len();
        let products = k.saturating_mul(k.saturating_sub(1)) / 2;
        Ok(match self {
            RsmModel::Linear => k + 1,
            RsmModel::Interaction => products.saturating_add(k + 1),
            RsmModel::Quadratic => products.saturating_add(2 * k + 1),
            RsmModel::Terms(_) => self.terms(factors)?.len(),
        })
    }

    /// The terms of the model, the intercept first.
    fn terms(&self, factors: &[String]) -> Result<Vec<Term>, DoeError> {
        let k = factors.len();
        let mut terms = vec![Term::Intercept];
        if let RsmModel::Terms(names) = self {
            for name in names {
                let term = Term::named(name, factors).ok_or_else(|| DoeError::UnknownEffect {
                    effect: name.clone(),
                })?;
                if term == Term::Intercept {
                    continue;
                }
                if terms.contains(&term) {
                    return Err(DoeError::AliasedEffects {
                        first: term.name(factors),
                        second: name.clone(),
                    });
                }
                terms.push(term);
            }
            if terms.len() == 1 {
                return Err(DoeError::EmptyInput { parameter: "model" });
            }
            terms.sort();
            return Ok(terms);
        }
        terms.extend((0..k).map(Term::Linear));
        if *self == RsmModel::Quadratic {
            terms.extend((0..k).map(Term::Square));
        }
        if *self != RsmModel::Linear {
            terms.extend((0..k).flat_map(|i| (i + 1..k).map(move |j| Term::Product(i, j))));
        }
        Ok(terms)
    }

    /// The terms of the model when `coefficients` holds one for each.
    fn terms_of(&self, coefficients: &[f64], factors: &[String]) -> Result<Vec<Term>, DoeError> {
        if factors.is_empty() {
            return Err(DoeError::EmptyInput {
                parameter: "factor_names",
            });
        }
        let expected = self.size(factors)?;
        if coefficients.len() != expected {
            return Err(DoeError::DimensionMismatch {
                parameter: "coefficients",
                index: None,
                expected,
                got: coefficients.len(),
                counted: "the terms of the model in those factors, the intercept included",
            });
        }
        self.terms(factors)
    }
}

/// A fitted response surface.
#[derive(Debug, Clone)]
pub struct RsmFit {
    /// The model fitted.
    pub model: RsmModel,
    /// The factors, in the order of a point's coordinates.
    pub factor_names: Vec<String>,
    /// One entry per term: the intercept, the factors, their squares, their
    /// products -- those of them the model has.
    pub terms: Vec<FitTerm>,
    /// The model against the mean of the responses, on `terms − 1` degrees of
    /// freedom: does the response depend on the factors at all?
    pub regression: FitTest,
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
    /// Predicted R²: each run predicted from a fit to the others. Far below
    /// `r_squared_adj`, the model follows the runs rather than the response.
    /// `None` when a term rests on one run alone.
    pub r_squared_pred: Option<f64>,
    /// Fitted values, one per run.
    pub fitted: Vec<f64>,
    /// Residuals `y − fitted`, one per run.
    pub residuals: Vec<f64>,
    /// Pure error, when some point of the design was run more than once --
    /// centre points, usually. Points are told apart by every factor of the
    /// design, whether or not the model has a term in it.
    pub pure_error: Option<PureError>,
    /// Lack of fit, tested against the pure error: a small p-value says the
    /// model is too simple. `None` without pure error or when the points leave
    /// no degrees of freedom for it.
    pub lack_of_fit: Option<FitTest>,
}

impl RsmFit {
    /// The coefficients, one per term.
    pub fn coefficients(&self) -> Vec<f64> {
        self.terms.iter().map(|t| t.coefficient).collect()
    }

    /// The predicted response at the coded factor levels `x`.
    ///
    /// # Errors
    /// As [`predict_rsm`].
    pub fn predict(&self, x: &[f64]) -> Result<f64, DoeError> {
        predict_rsm(&self.coefficients(), &self.factor_names, &self.model, &[x]).map(|y| y[0])
    }

    /// The path of steepest ascent from the centre of the design.
    ///
    /// # Errors
    /// As [`steepest_ascent`].
    pub fn steepest_ascent(
        &self,
        n_steps: usize,
        step_size: f64,
    ) -> Result<Vec<AscentStep>, DoeError> {
        steepest_ascent(
            &self.coefficients(),
            &self.factor_names,
            &self.model,
            n_steps,
            step_size,
        )
    }
}

/// One step along the steepest ascent path.
#[derive(Debug, Clone)]
pub struct AscentStep {
    /// Coded factor values at this step.
    pub coded: Vec<f64>,
    /// Step number (1-indexed).
    pub step_number: usize,
}

/// Fits a response surface by ordinary least squares.
///
/// `design` holds the coded factor levels of each run -- a central composite
/// or Box-Behnken design for a quadratic model -- and `responses` one response
/// per run.
///
/// # Complexity
/// `O(n p² + p³)` for `n` runs and `p` terms.
///
/// # Errors
///
/// [`DoeError::DimensionMismatch`] if there is not one response per run or a
/// run is of the wrong length; [`DoeError::EmptyInput`] for a design with no
/// runs or factors, or a [`RsmModel::Terms`] with none but the intercept;
/// [`DoeError::UnknownEffect`] for a name that is no term of the quadratic
/// model and [`DoeError::AliasedEffects`] for a term named twice;
/// [`DoeError::OverSpecifiedModel`] if the model has more terms than there are
/// runs; [`DoeError::SingularModel`] if the runs cannot tell its terms apart
/// (squares in a two-level design).
///
/// # Examples
///
/// The yield of a chemical process over time and temperature (Montgomery,
/// *Design and Analysis of Experiments*, ch. 11), a central composite design
/// with five centre points:
///
/// ```
/// use u_doe::analysis::rsm::{fit_rsm, RsmModel};
/// use u_doe::design::DesignMatrix;
///
/// let a = 1.414;
/// let design = DesignMatrix {
///     data: [
///         [-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0],
///         [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0],
///         [a, 0.0], [-a, 0.0], [0.0, a], [0.0, -a],
///     ].map(Vec::from).to_vec(),
///     factor_names: vec!["Time".into(), "Temp".into()],
/// };
/// let y = [76.5, 77.0, 78.0, 79.5, 79.9, 80.3, 80.0, 79.7, 79.8, 78.4, 75.6, 78.5, 77.0];
///
/// // A plane misses the curvature, and the centre points say so.
/// let plane = fit_rsm(&design, &y, &RsmModel::Linear).unwrap();
/// assert!(plane.lack_of_fit.unwrap().p_value.unwrap() < 0.001);
///
/// let full = fit_rsm(&design, &y, &RsmModel::Quadratic).unwrap();
/// assert!(full.lack_of_fit.unwrap().p_value.unwrap() > 0.2);
/// // The interaction is not distinguishable from noise; fit without it.
/// assert!(full.terms.iter().any(|t| t.name == "Time:Temp" && t.p_value.unwrap() > 0.1));
/// let kept = ["Time", "Temp", "Time^2", "Temp^2"].map(String::from).to_vec();
/// let reduced = fit_rsm(&design, &y, &RsmModel::Terms(kept)).unwrap();
/// assert_eq!(reduced.terms.len(), 5);
/// ```
pub fn fit_rsm(
    design: &DesignMatrix,
    responses: &[f64],
    model: &RsmModel,
) -> Result<RsmFit, DoeError> {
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
    let factors = &design.factor_names;
    let size = model.size(factors)?;
    if size > n {
        return Err(DoeError::OverSpecifiedModel {
            terms: size - 1,
            runs: n,
        });
    }

    let terms = model.terms(factors)?;
    let rows: Vec<Vec<f64>> = design.data.iter().map(|x| model_row(&terms, x)).collect();
    let columns = terms
        .iter()
        .map(|term| Column {
            name: term.name(factors),
            tested: true,
        })
        .collect();
    let fit = polynomial::fit(design, responses, &rows, columns)?;

    Ok(RsmFit {
        model: model.clone(),
        factor_names: factors.clone(),
        terms: fit.terms,
        regression: fit.regression,
        residual_ss: fit.residual_ss,
        residual_df: fit.residual_df,
        total_ss: fit.total_ss,
        r_squared: fit.r_squared,
        r_squared_adj: fit.r_squared_adj,
        r_squared_pred: fit.r_squared_pred,
        fitted: fit.fitted,
        residuals: fit.residuals,
        pure_error: fit.pure_error,
        lack_of_fit: fit.lack_of_fit,
    })
}

/// The response a model predicts at each of `points`, in coded factor levels.
///
/// `coefficients` are those of [`RsmFit::terms`], in that order, for the same
/// `factor_names` and `model`.
///
/// # Errors
/// [`DoeError::EmptyInput`] for no `factor_names`;
/// [`DoeError::DimensionMismatch`] if `coefficients` does not hold one per
/// term of `model`, or a point (`parameter` `"coded"`) one coordinate per
/// factor; those of [`fit_rsm`] for a [`RsmModel::Terms`] it would refuse.
pub fn predict_rsm(
    coefficients: &[f64],
    factor_names: &[String],
    model: &RsmModel,
    points: &[&[f64]],
) -> Result<Vec<f64>, DoeError> {
    let terms = model.terms_of(coefficients, factor_names)?;
    points
        .iter()
        .enumerate()
        .map(|(point, x)| {
            if x.len() != factor_names.len() {
                return Err(DoeError::DimensionMismatch {
                    parameter: "coded",
                    index: Some(point),
                    expected: factor_names.len(),
                    got: x.len(),
                    counted: "one coordinate per factor",
                });
            }
            Ok(dot(&model_row(&terms, x), coefficients))
        })
        .collect()
}

/// The path of steepest ascent of a model, from the centre of the design.
///
/// Uses the linear terms of the model to determine the ascent direction; a
/// factor without one stays at 0. Each step moves `step_size` coded units in
/// the direction of the gradient normalised by the largest absolute linear
/// coefficient.
///
/// Returns an empty `Vec` when `n_steps == 0` or all linear coefficients
/// are essentially zero.
///
/// # Errors
/// As [`predict_rsm`] for the model, and [`DoeError::ParameterOutOfRange`] or
/// [`DoeError::ValueNotFinite`] for a `step_size` that is not a positive
/// number.
pub fn steepest_ascent(
    coefficients: &[f64],
    factor_names: &[String],
    model: &RsmModel,
    n_steps: usize,
    step_size: f64,
) -> Result<Vec<AscentStep>, DoeError> {
    let terms = model.terms_of(coefficients, factor_names)?;
    DoeError::check_real(
        "step_size",
        step_size,
        (Bound::Excluded(0.0), Bound::Unbounded),
    )?;
    let mut direction = vec![0.0; factor_names.len()];
    for (term, b) in terms.iter().zip(coefficients) {
        if let Term::Linear(i) = term {
            direction[*i] = *b;
        }
    }

    // Normalise by largest absolute coefficient
    let largest = |values: &[f64]| values.iter().map(|b| b.abs()).fold(0.0_f64, f64::max);
    let max_abs = largest(&direction);
    // "Essentially zero" is judged against the model's own size, not an absolute
    // number: a response measured in small units has small coefficients all over.
    if max_abs <= 1e-12 * largest(coefficients) || n_steps == 0 {
        return Ok(Vec::new());
    }

    Ok((1..=n_steps)
        .map(|step| {
            let t = step as f64 * step_size;
            AscentStep {
                coded: direction.iter().map(|b| b / max_abs * t).collect(),
                step_number: step,
            }
        })
        .collect())
}

fn model_row(terms: &[Term], x: &[f64]) -> Vec<f64> {
    terms.iter().map(|term| term.at(x)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::design::ccd::{ccd, AlphaType};

    fn names(list: &[&str]) -> Vec<String> {
        list.iter().map(|s| s.to_string()).collect()
    }

    fn listed(model: &RsmModel, factors: &[&str]) -> Result<Vec<String>, DoeError> {
        let factors = names(factors);
        let terms = model.terms(&factors)?;
        Ok(terms.iter().map(|t| t.name(&factors)).collect())
    }

    #[test]
    fn terms_are_named_in_the_order_of_the_row() {
        let factors = ["A", "B", "C"];
        let x = [2.0, 3.0, 5.0];
        for (model, want, row) in [
            (
                RsmModel::Linear,
                vec!["Intercept", "A", "B", "C"],
                vec![1.0, 2.0, 3.0, 5.0],
            ),
            (
                RsmModel::Interaction,
                vec!["Intercept", "A", "B", "C", "A:B", "A:C", "B:C"],
                vec![1.0, 2.0, 3.0, 5.0, 6.0, 10.0, 15.0],
            ),
            (
                RsmModel::Quadratic,
                vec![
                    "Intercept",
                    "A",
                    "B",
                    "C",
                    "A^2",
                    "B^2",
                    "C^2",
                    "A:B",
                    "A:C",
                    "B:C",
                ],
                vec![1.0, 2.0, 3.0, 5.0, 4.0, 9.0, 25.0, 6.0, 10.0, 15.0],
            ),
            (
                RsmModel::Terms(names(&["C:A", "B^2", "Intercept", "A"])),
                vec!["Intercept", "A", "B^2", "A:C"],
                vec![1.0, 2.0, 9.0, 10.0],
            ),
        ] {
            assert_eq!(listed(&model, &factors).expect("valid"), want);
            let terms = model.terms(&names(&factors)).expect("valid");
            assert_eq!(model_row(&terms, &x), row);
            // The names of a fit's terms are a model of their own.
            assert_eq!(
                listed(&RsmModel::Terms(names(&want)), &factors).expect("valid"),
                want
            );
        }
        for k in 1..=6 {
            let factors: Vec<String> = (0..k).map(|i| format!("F{i}")).collect();
            for model in [RsmModel::Linear, RsmModel::Interaction, RsmModel::Quadratic] {
                assert_eq!(
                    model.size(&factors).expect("valid"),
                    model.terms(&factors).expect("valid").len()
                );
            }
        }
    }

    #[test]
    fn a_factor_may_be_named_with_the_signs_of_a_term() {
        let factors = ["a:b", "c", "d^2"];
        let all = listed(&RsmModel::Quadratic, &factors).expect("valid");
        assert_eq!(
            listed(&RsmModel::Terms(all.clone()), &factors).expect("valid"),
            all
        );
    }

    #[test]
    fn a_list_of_terms_refuses_what_it_cannot_fit() {
        let refused = |list: &[&str]| {
            listed(&RsmModel::Terms(names(list)), &["A", "B"]).expect_err("refused")
        };
        for unknown in ["C", "A^3", "A:A", "A:C", "A:B:A", "", "^2", ":"] {
            assert_eq!(
                refused(&["A", unknown]),
                DoeError::UnknownEffect {
                    effect: unknown.into()
                }
            );
        }
        assert_eq!(
            refused(&["A:B", "B:A"]),
            DoeError::AliasedEffects {
                first: "A:B".into(),
                second: "B:A".into()
            }
        );
        for empty in [&[][..], &["Intercept"][..]] {
            assert_eq!(refused(empty), DoeError::EmptyInput { parameter: "model" });
        }
    }

    /// Worked by hand: k = 2, coefficients [10, 2, -3, -1.5, 0.5, 4], coded
    /// (0.5, -1)
    /// row = [1, 0.5, -1, 0.25, 1, -0.5]
    /// y   = 10 + 1 + 3 - 0.375 + 0.5 - 2 = 12.125
    #[test]
    fn predict_matches_a_hand_worked_point() {
        let factors = names(&["A", "B"]);
        let b = [10.0, 2.0, -3.0, -1.5, 0.5, 4.0];
        let y = predict_rsm(&b, &factors, &RsmModel::Quadratic, &[&[0.5, -1.0]]).expect("valid");
        assert!((y[0] - 12.125).abs() < 1e-12, "{y:?}");
        // 10 + 2 (0.5) + 4 (0.5)(-1)
        let some = RsmModel::Terms(names(&["A", "A:B"]));
        let y = predict_rsm(&[10.0, 2.0, 4.0], &factors, &some, &[&[0.5, -1.0]]).expect("valid");
        assert!((y[0] - 9.0).abs() < 1e-12, "{y:?}");
    }

    #[test]
    fn a_model_of_the_wrong_size_is_refused() {
        let factors = names(&["A", "B"]);
        let wrong = Err(DoeError::DimensionMismatch {
            parameter: "coefficients",
            index: None,
            expected: 6,
            got: 2,
            counted: "the terms of the model in those factors, the intercept included",
        });
        let b = [1.0, 2.0];
        assert_eq!(
            predict_rsm(&b, &factors, &RsmModel::Quadratic, &[]).map(|_| ()),
            wrong
        );
        assert_eq!(
            steepest_ascent(&b, &factors, &RsmModel::Quadratic, 3, 0.5).map(|_| ()),
            wrong
        );
        assert_eq!(
            predict_rsm(&b, &[], &RsmModel::Linear, &[]).map(|_| ()),
            Err(DoeError::EmptyInput {
                parameter: "factor_names"
            })
        );
        assert_eq!(
            predict_rsm(
                &[1.0, 2.0, 3.0],
                &factors,
                &RsmModel::Linear,
                &[&[0.0, 0.0], &[0.5]]
            ),
            Err(DoeError::DimensionMismatch {
                parameter: "coded",
                index: Some(1),
                expected: 2,
                got: 1,
                counted: "one coordinate per factor",
            })
        );
    }

    #[test]
    fn fit_rsm_refuses_empty_ragged_and_underdetermined_designs() {
        let quadratic = |design: &DesignMatrix, y: &[f64]| {
            fit_rsm(design, y, &RsmModel::Quadratic).expect_err("refused")
        };
        let empty = DesignMatrix {
            data: vec![],
            factor_names: vec![],
        };
        assert_eq!(
            quadratic(&empty, &[]),
            DoeError::EmptyInput {
                parameter: "design"
            }
        );
        let ragged = DesignMatrix {
            data: vec![vec![1.0, 1.0], vec![1.0]],
            factor_names: vec!["A".into(), "B".into()],
        };
        assert_eq!(
            quadratic(&ragged, &[1.0, 2.0]),
            DoeError::DimensionMismatch {
                parameter: "design",
                index: Some(1),
                expected: 2,
                got: 1,
                counted: "one entry per factor",
            }
        );
        // Two factors need 6 coefficients; 4 runs cannot give them.
        let mut design = crate::design::factorial::full_factorial(2).expect("2^2");
        assert_eq!(
            quadratic(&design, &[1.0, 2.0, 3.0, 4.0]),
            DoeError::OverSpecifiedModel { terms: 5, runs: 4 }
        );
        assert!(matches!(
            quadratic(&design, &[1.0, 2.0]),
            DoeError::DimensionMismatch {
                parameter: "responses",
                ..
            }
        ));
        // Enough runs, but a two-level design has no curvature to fit: the
        // squares equal the intercept. The model without them fits.
        let copy = design.data.clone();
        design.data.extend(copy);
        let y = [1.0, 2.0, 3.0, 4.0, 1.5, 2.5, 3.5, 4.5];
        assert_eq!(quadratic(&design, &y), DoeError::SingularModel);
        assert!(fit_rsm(&design, &y, &RsmModel::Interaction).is_ok());
    }

    /// The short way to the predicted R² against the long one: each run
    /// predicted from a fit to the others.
    #[test]
    fn predicted_r_squared_is_that_of_leaving_each_run_out() {
        let design = ccd(2, AlphaType::Rotatable, 3).expect("a design");
        let y: Vec<f64> = (0..design.run_count())
            .map(|i| 10.0 + ((i * 7) % 11) as f64 + 3.0 * design.get(i, 0))
            .collect();
        for model in [RsmModel::Linear, RsmModel::Interaction, RsmModel::Quadratic] {
            let fit = fit_rsm(&design, &y, &model).expect("fitted");
            let mut left_out = 0.0;
            for run in 0..y.len() {
                let (mut others, mut rest) = (design.clone(), y.clone());
                others.data.remove(run);
                rest.remove(run);
                let without = fit_rsm(&others, &rest, &model).expect("fitted");
                left_out += (y[run] - without.predict(&design.data[run]).expect("valid")).powi(2);
            }
            let got = fit.r_squared_pred.expect("no run stands alone");
            let want = 1.0 - left_out / fit.total_ss;
            assert!((got - want).abs() < 1e-9, "{model:?}: {got} vs {want}");
        }
    }

    #[test]
    fn what_the_runs_cannot_tell_is_absent() {
        // As many terms as runs: no error to test against, and every run has
        // all the leverage.
        let design = crate::design::factorial::full_factorial(2).expect("2^2");
        let fit = fit_rsm(&design, &[1.0, 2.0, 3.0, 5.0], &RsmModel::Interaction).expect("fitted");
        assert_eq!(fit.residual_df, 0);
        assert!(fit
            .terms
            .iter()
            .all(|t| t.std_error.is_none() && t.p_value.is_none()));
        assert!(fit.regression.p_value.is_none());
        assert!(fit.r_squared_pred.is_none());
        assert!(fit.pure_error.is_none() && fit.lack_of_fit.is_none());
    }

    #[test]
    fn an_exact_surface_is_recovered_and_not_tested_against_rounding() {
        let design = ccd(3, AlphaType::FaceCentered, 3).expect("a design");
        let model = RsmModel::Terms(names(&["A", "C", "A^2", "A:C"]));
        let truth = [50.0, 4.0, 2.0, -3.0, 0.5];
        let points: Vec<&[f64]> = design.data.iter().map(Vec::as_slice).collect();
        let y = predict_rsm(&truth, &design.factor_names, &model, &points).expect("valid");
        let fit = fit_rsm(&design, &y, &model).expect("fitted");
        for (got, want) in fit.coefficients().iter().zip(truth) {
            assert!((got - want).abs() < 1e-9, "{got} vs {want}");
        }
        assert_eq!(fit.residual_ss, 0.0);
        assert_eq!(fit.r_squared_pred, Some(1.0));
        assert!(fit.terms.iter().all(|t| t.p_value.is_none()));
        // B has no term, so the path leaves it alone.
        let path = fit.steepest_ascent(2, 0.5).expect("valid");
        for (got, want) in path[1].coded.iter().zip([1.0, 0.0, 0.5]) {
            assert!((got - want).abs() < 1e-9, "{:?}", path[1].coded);
        }
    }

    #[test]
    fn steepest_ascent_refuses_a_step_size_that_is_not_positive() {
        let ascent = |step| {
            steepest_ascent(&[1.0, 2.0], &names(&["A"]), &RsmModel::Linear, 3, step).map(|_| ())
        };
        for bad in [0.0, -0.5] {
            assert_eq!(
                ascent(bad),
                Err(DoeError::ParameterOutOfRange {
                    parameter: "step_size",
                    index: None,
                    min: None,
                    max: None,
                    exclusive_min: Some(0.0),
                    exclusive_max: None,
                    got: bad,
                })
            );
        }
        for bad in [f64::NAN, f64::INFINITY] {
            assert_eq!(
                ascent(bad),
                Err(DoeError::ValueNotFinite {
                    parameter: "step_size",
                    index: None,
                })
            );
        }
    }
}

/// The fits against statsmodels' OLS on the same model matrix.
///
/// `model()`: a rotatable central composite design of three factors with three
/// centre points (17 runs), responses drawn from a known quadratic with a
/// seeded NumPy generator. The steepest-ascent path is the documented one --
/// the linear coefficients divided by the largest of them, times the step
/// number and the step size.
///
/// `process()`: the chemical process of Montgomery, *Design and Analysis of
/// Experiments*, ch. 11, whose tests are also published.
#[cfg(test)]
mod statsmodels_reference {
    use super::*;

    fn close(got: f64, want: f64) -> bool {
        (got - want).abs() <= 1e-9 * want.abs().max(1.0)
    }

    fn process() -> (DesignMatrix, Vec<f64>) {
        let a = 1.414;
        let data = [
            [-1.0, -1.0],
            [-1.0, 1.0],
            [1.0, -1.0],
            [1.0, 1.0],
            [0.0, 0.0],
            [0.0, 0.0],
            [0.0, 0.0],
            [0.0, 0.0],
            [0.0, 0.0],
            [a, 0.0],
            [-a, 0.0],
            [0.0, a],
            [0.0, -a],
        ];
        let y = vec![
            76.5, 77.0, 78.0, 79.5, 79.9, 80.3, 80.0, 79.7, 79.8, 78.4, 75.6, 78.5, 77.0,
        ];
        let design = DesignMatrix {
            data: data.map(Vec::from).to_vec(),
            factor_names: vec!["A".into(), "B".into()],
        };
        (design, y)
    }

    /// A p-value agrees to a share of itself, however small.
    fn same_p(got: Option<f64>, want: f64) {
        let got = got.expect("tested");
        assert!((got - want).abs() <= 1e-6 * want, "p {got} vs {want}");
    }

    fn agrees(got: f64, want: f64) {
        assert!(
            (got - want).abs() <= 1e-8 * want.abs().max(1.0),
            "{got} vs {want}"
        );
    }

    /// `(name, coefficient, standard error, t, p)` of each term.
    fn check_terms(fit: &RsmFit, want: &[(&str, f64, f64, f64, f64)]) {
        assert_eq!(fit.terms.len(), want.len());
        for (term, &(name, b, se, t, p)) in fit.terms.iter().zip(want) {
            assert_eq!(term.name, name);
            agrees(term.coefficient, b);
            agrees(term.std_error.expect("df left"), se);
            agrees(term.t_statistic.expect("tested"), t);
            same_p(term.p_value, p);
        }
    }

    #[test]
    fn the_tests_of_a_quadratic_model_reproduce_statsmodels() {
        let (design, y) = process();
        let fit = fit_rsm(&design, &y, &RsmModel::Quadratic).expect("fitted");
        check_terms(
            &fit,
            &[
                (
                    "Intercept",
                    79.9399546064002,
                    0.11908861952488,
                    671.264432532104,
                    4.30030002861792e-18,
                ),
                (
                    "A",
                    0.995050252588131,
                    0.0941549309594663,
                    10.5682224228543,
                    1.48448600789076e-05,
                ),
                (
                    "B",
                    0.515202795622136,
                    0.0941549309594663,
                    5.47186207214077,
                    0.000934010534733289,
                ),
                (
                    "A^2",
                    -1.37644928259474,
                    0.100984168795644,
                    -13.630347202047,
                    2.69299707798096e-06,
                ),
                (
                    "B^2",
                    -1.00133599838291,
                    0.100984168795643,
                    -9.91577204947104,
                    2.26204409808089e-05,
                ),
                (
                    "A:B",
                    0.250000000000021,
                    0.133145126731527,
                    1.87765039650395,
                    0.102519190765425,
                ),
            ],
        );
        agrees(fit.regression.sum_of_squares, 28.246703429451);
        assert_eq!((fit.regression.df, fit.residual_df), (5, 7));
        agrees(
            fit.regression.f_statistic.expect("tested"),
            79.6686070248414,
        );
        same_p(fit.regression.p_value, 5.14703043138986e-06);
        agrees(fit.residual_ss, 0.496373493625925);
        agrees(fit.total_ss, 28.743076923077);
        agrees(fit.r_squared, 0.982730676505013);
        agrees(fit.r_squared_adj, 0.970395445437164);
        agrees(fit.r_squared_pred.expect("defined"), 0.918120752924324);
        let pure = fit.pure_error.expect("five centre points");
        agrees(pure.sum_of_squares, 0.212);
        assert_eq!(pure.df, 4);
        let lack = fit.lack_of_fit.expect("nine points, six terms");
        agrees(lack.sum_of_squares, 0.284373493625928);
        assert_eq!(lack.df, 3);
        agrees(lack.f_statistic.expect("tested"), 1.78851253852787);
        same_p(lack.p_value, 0.288563988233617);
    }

    #[test]
    fn the_tests_of_a_model_with_terms_left_out_reproduce_statsmodels() {
        let (design, y) = process();
        let kept = ["A", "B", "A^2", "B^2"].map(String::from).to_vec();
        let fit = fit_rsm(&design, &y, &RsmModel::Terms(kept)).expect("fitted");
        check_terms(
            &fit,
            &[
                (
                    "Intercept",
                    79.9399546064002,
                    0.13659918250019,
                    585.215468667166,
                    8.14057581557773e-20,
                ),
                (
                    "A",
                    0.995050252588127,
                    0.107999292029226,
                    9.21348866174841,
                    1.55923327478422e-05,
                ),
                (
                    "B",
                    0.515202795622131,
                    0.107999292029226,
                    4.77042752727223,
                    0.00140783908842235,
                ),
                (
                    "A^2",
                    -1.37644928259474,
                    0.115832687942647,
                    -11.8830815984886,
                    2.30986845103761e-06,
                ),
                (
                    "B^2",
                    -1.00133599838291,
                    0.115832687942647,
                    -8.64467548986433,
                    2.48936191069369e-05,
                ),
            ],
        );
        agrees(fit.r_squared_pred.expect("defined"), 0.918366986029153);
        let lack = fit.lack_of_fit.expect("nine points, five terms");
        agrees(lack.f_statistic.expect("tested"), 2.5206296869148);
        same_p(lack.p_value, 0.196204315761796);

        let plane = fit_rsm(&design, &y, &RsmModel::Linear).expect("fitted");
        agrees(plane.r_squared_pred.expect("defined"), -0.0435105853185573);
        let lack = plane.lack_of_fit.expect("nine points, three terms");
        assert_eq!(lack.df, 6);
        agrees(lack.f_statistic.expect("tested"), 58.1387491569775);
        same_p(lack.p_value, 0.000759534670821787);
    }

    fn model() -> RsmFit {
        let design = DesignMatrix {
            data: vec![
                vec![-1.0, -1.0, -1.0],
                vec![-1.0, -1.0, 1.0],
                vec![-1.0, 1.0, -1.0],
                vec![-1.0, 1.0, 1.0],
                vec![1.0, -1.0, -1.0],
                vec![1.0, -1.0, 1.0],
                vec![1.0, 1.0, -1.0],
                vec![1.0, 1.0, 1.0],
                vec![1.682, 0.0, 0.0],
                vec![-1.682, 0.0, 0.0],
                vec![0.0, 1.682, 0.0],
                vec![0.0, -1.682, 0.0],
                vec![0.0, 0.0, 1.682],
                vec![0.0, 0.0, -1.682],
                vec![0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0],
            ],
            factor_names: vec!["A".into(), "B".into(), "C".into()],
        };
        let responses = [
            39.694, 45.495, 31.816, 39.661, 47.861, 49.429, 43.12, 46.533, 50.517, 35.992, 39.784,
            51.207, 44.884, 38.84, 50.37, 50.007, 49.694,
        ];
        fit_rsm(&design, &responses, &RsmModel::Quadratic).expect("a valid fit")
    }

    #[test]
    fn coefficients_and_r_squared_reproduce_statsmodels() {
        let fit = model();
        let want = [
            50.0361487366269,
            4.00549543396781,
            -2.96981618725916,
            2.10810405551283,
            -2.43581406597687,
            -1.64369608175278,
            -2.92801589240795,
            0.759375000000004,
            -1.083125,
            0.486125000000011,
        ];
        assert_eq!(fit.terms.len(), want.len());
        for (i, (got, want)) in fit.coefficients().iter().zip(want).enumerate() {
            assert!(
                close(*got, want),
                "coefficient {i}: got {got}, statsmodels {want}"
            );
        }
        assert!(close(fit.r_squared, 0.992749199726259));
    }

    #[test]
    fn predictions_are_the_model_row_times_the_coefficients() {
        let fit = model();
        let cases: [([f64; 3], f64); 3] = [
            ([0.3, -0.4, 0.9], 50.9105362298137),
            ([-1.0, 1.0, 0.0], 38.2219519676703),
            ([1.682, 0.0, -0.5], 49.0070241471096),
        ];
        for (x, want) in cases {
            let got = fit.predict(&x).expect("three coordinates");
            assert!(close(got, want), "{x:?}: got {got}, statsmodels {want}");
        }
    }

    #[test]
    fn the_ascent_path_follows_the_linear_coefficients() {
        let path = model().steepest_ascent(3, 0.5).expect("a valid model");
        let want: [[f64; 3]; 3] = [
            [0.5, -0.37071770973376, 0.263151474051808],
            [1.0, -0.74143541946752, 0.526302948103616],
            [1.5, -1.11215312920128, 0.789454422155424],
        ];
        assert_eq!(path.len(), 3);
        for (step, want) in path.iter().zip(want) {
            for (got, want) in step.coded.iter().zip(want) {
                assert!(
                    close(*got, want),
                    "step {}: got {got}, want {want}",
                    step.step_number
                );
            }
        }
    }

    #[test]
    fn the_ascent_path_does_not_depend_on_the_unit_of_the_response() {
        let fit = model();
        let tiny: Vec<f64> = fit.coefficients().iter().map(|b| b * 1e-14).collect();
        let want = fit.steepest_ascent(3, 0.5).expect("a valid model");
        let got = steepest_ascent(&tiny, &fit.factor_names, &fit.model, 3, 0.5).expect("valid");
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want) {
            for (g, w) in g.coded.iter().zip(&w.coded) {
                assert!(close(*g, *w), "got {g}, want {w}");
            }
        }
    }
}
