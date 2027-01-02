# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.29.0] - 2027-01-02

### Changed

- **Breaking:** `fit_rsm` takes the model to fit -- `RsmModel::{Linear, Interaction, Quadratic, Terms(names)}`, in JavaScript an
  optional fourth argument (`"Linear"`, `"Interaction"`, `"Quadratic"`, or an array of term names; absent, `"Quadratic"` as
  before) -- and returns `RsmFit` with what `fit_mixture` returns: for each term its name, coefficient, standard error, t and p;
  the regression F test, residual and total sums of squares, adjusted R², fitted values and residuals, pure error and the
  lack-of-fit test. In JavaScript `coefficients[i]` is now `terms[i].coefficient` and `terms[i]` is `terms[i].name`; in Rust
  `RsmFit::coefficients()` gives the list, and `model_terms` is gone.
- **Breaking:** `rsm_predict(coefficients, factor_names, coded, model?)` and `steepest_ascent(coefficients, factor_names, n_steps,
  step_size, model?)` take the factor names where they took `factor_count`, and the model the coefficients belong to. In Rust
  `steepest_ascent` takes the same, `predict_rsm` is new, and `RsmFit` has both as methods.
- **Breaking (Rust):** `mixture::MixtureTerm` and `MixtureTest` are `FitTerm` and `FitTest`, shared with `rsm`.

### Added

- `r_squared_pred` in the results of `fit_rsm` and `fit_mixture`: R² with each run predicted from a fit to the others (PRESS).
- The npm package carries `LICENSE` and `THIRD-PARTY-NOTICES`: the crates compiled into the WebAssembly module, with their
  licence texts, taken from the build being packed.

### Fixed

- WebAssembly: an array where an object belongs (`specs: [["Maximize", …]]`) was read as the object's fields in order; it is refused
  (`malformed_input`, at its position).

## [0.28.0] - 2026-12-28

### Added

- `analysis::mixture`: `fit_mixture` fits a mixture experiment -- factors that are proportions and add to 1, as in
  `simplex_lattice` and `simplex_centroid` -- by a Scheffé canonical polynomial (`Linear`, `Quadratic`,
  `SpecialCubic`), with standard errors, tests of the blending terms, the regression test and a lack-of-fit test
  against replicated runs; `predict_mixture` evaluates it. WebAssembly: `fit_mixture`, `mixture_predict`.
- `DoeError::NotAComposition` (`not_a_composition`) refuses a run whose proportions are negative or do not add to 1.

### Changed

- **Breaking** `DoeError` has the new variant `NotAComposition`.
- The messages of `NotTwoLevelCoded` and `SingularModel` point the proportions of a mixture to `fit_mixture`.

### Documentation

- The README names the source of its 2^4 example (Montgomery, Example 6.2), gives interactions the names the output has
  (`A:C`, not `AC`), and lists the published and computed values the tests check against.

## [0.27.1] - 2026-12-20

### Fixed

- `fit_least_squares` and `doe_anova` no longer test effects against rounding error when the model reproduces the
  responses exactly: `residual_ss` is 0 and F, t and p are absent (`null`), where they reported p-values around 1e-16.
  The same holds for `pure_error` and the curvature test. The limit scales with the responses and the number of runs
  (16 √n · ε relative to the root sum of squares of the responses); an error above it is tested as before.
- `doe_anova` sums `residual_ss` from the residuals instead of subtracting the other terms from the total, which lost
  the small residuals of a close fit to cancellation.

## [0.27.0] - 2026-12-17

### Added

- `fit_least_squares` takes centre points (runs with every factor at 0), balanced or not: one curvature column, so the
  effects still come from the corner runs, and `LeastSquaresFit::curvature` -- a Type III sum of squares, adjusted for
  the terms and the blocks and tested against `LeastSquaresFit::pure_error`. With blocks this separates curvature from
  the shift between two sessions when some block holds both centre points and corner runs; when none does, the two are
  one contrast and it is refused as `AliasedEffects { first: "curvature", second: "Block" }`. WebAssembly: `curvature`
  and `pure_error` in the result.

### Changed

- **Breaking** `LeastSquaresFit` has two new fields, `curvature` and `pure_error`.
- **Breaking** `fit_least_squares` no longer refuses a design with centre points as `NotTwoLevelCoded`; a design of
  centre points alone is `EmptyInput`. A term that only the blocks and the curvature together account for is refused as
  `AliasedEffects` with `Block`.
- Requires u-numflow 0.17, whose F and t tail functions keep their digits at large degrees of freedom (the p-values behind the ANOVA and effect tests).

## [0.26.0] - 2026-11-09

### Added

- `DesignMatrix::randomized(seed)` puts the runs of a design in a random order, the same for the same seed, and returns
  where each run came from (`RandomizedDesign::run_order`) -- the order to perform a generated design in. WebAssembly:
  `randomize_runs(design, factor_names, seed)`.
- `blocked_factorial(k, n_blocks)` runs a 2^k full factorial in 2 or 4 blocks, confounding the interactions of the
  standard blocking arrangements (Montgomery, ch. 7) -- the highest-order interaction for two blocks; two high-order
  interactions and their product for four -- and no main effect or other interaction. It returns the block of each run
  and the confounded interactions (`confounded_names()`); `standard_blockings()` lists the `(k, n_blocks)` it makes.
  WebAssembly: `blocked_factorial(k, n_blocks)`, `standard_blockings()`.
- `DesignMatrix::randomized_in_blocks(blocks, seed)` orders a design run in blocks: the blocks in a random order, and
  the runs of each block in a random order within it (restricted randomization). Each block's runs stay together,
  because they share its batch, shift or day. `BlockedDesign::randomized(seed)` does the same for a blocked factorial.
  WebAssembly: an optional fourth argument `blocks` of `randomize_runs`, and `blocks` (in the order performed) in its
  result.
- `doe_anova` analyses a blocked experiment: given the block of each run, it takes the block differences out of the
  residual as a fixed effect (`DoeAnovaResult::blocks` — sum of squares, degrees of freedom, mean square; no F test,
  the runs being randomized only within blocks), moves each run's fitted value by its block mean, and takes pure error
  within blocks. An effect confounded with the blocks is refused as `AliasedEffects` with `Block`, one the blocks cut
  across as `PartiallyAliasedEffects` with `Block`, and centre points spread unevenly over the blocks as
  `PartiallyAliasedEffects { first: "curvature", second: "Block" }`. WebAssembly: an optional fifth argument
  `blocks`, and `blocks` in the result.
- `fit_least_squares` fits blocks too, where they need not be orthogonal to the terms (blocks of unequal size, a run
  lost from one): sum-to-zero block columns, every term's Type III sum of squares adjusted for them, and the blocks'
  own Type III sum of squares on `blocks − 1` degrees of freedom (`LeastSquaresFit::blocks`). A term constant within
  every block is refused as `AliasedEffects` with `Block`. WebAssembly: an optional fifth argument `blocks`.

### Changed

- **Breaking** `doe_anova` and `fit_least_squares` take a fourth argument, `blocks: Option<&[usize]>`; pass `None`
  for the analysis they made before.
- **Breaking** `DoeError` has a new variant, `UnsupportedBlocking { k, n_blocks, supported }` (code
  `unsupported_blocking`).
- Depends on u-numflow 0.16.

## [0.25.3] - 2026-10-28

### Added

- `VERSION`: the crate's own version (`CARGO_PKG_VERSION`) as a constant at the
  crate root, so a consumer can report what it was built against without
  reading a lock file -- which names the wrong version once the crate is linked
  from another package.

### Fixed

- `ccd` / `box_behnken` took any `n_center` and `power_curve` /
  `required_replicates` any `max_replicates`: a large count is rows or curve
  points to build, or powers to evaluate, so it exhausted memory or ran without
  end before anything refused it. `n_center` is now `1..=1000`
  (`design::MAX_CENTER_POINTS`) and `max_replicates` `1..=10000`
  (`power::MAX_REPLICATES`), refused as `parameter_out_of_range` with those
  bounds -- the WebAssembly binding reports the same `max` for a negative count.


## [0.25.2] - 2026-10-20

Depends on u-numflow 0.15.

### Fixed

- `taguchi_array` returned arrays that were not orthogonal for `L12`, `L18` and
  `L27`: 16 of the 55 column pairs of `L12`, 16 of the 28 of `L18` and 9 of the
  78 of `L27` did not hold every level combination equally often (two `L27`
  columns were the same factor relabelled), so effects estimated from them were
  confounded. The three tables are replaced by orthogonal arrays of strength two
  (`L27` columns are the linear forms `u*a + v*b + w*c` mod 3 of the run digits,
  one per point of the projective plane over GF(3)); `L4`, `L8`, `L9` and `L16`
  were already orthogonal. The leading columns of `L27` and the first two of
  `L12` keep their values; every other changed column changes the runs, so a
  design built from the old tables should be rebuilt.
- `definitive_screening` for odd `k` (3, 5, 7, 9, 11) returned `2k+1` runs whose
  main-effect columns were correlated (up to 0.75 for `k = 5`), so it was not a
  definitive screening design: the construction needs a conference matrix, and an
  odd order has none. Odd `k` now takes the conference matrix of order `k+1` and
  drops its last column (the fake-factor construction of Jones & Nachtsheim,
  2011), which keeps every main effect orthogonal to the others and to every
  quadratic and two-factor-interaction column. The run count for odd `k` is
  `2k+3`; even `k` is unchanged.

## [0.25.1] - 2026-10-20

Depends on u-numflow 0.15.

### Fixed

- The nominal-is-best signal-to-noise ratio (`signal_to_noise`) and the
  steepest-ascent path (`steepest_ascent`) no longer depend on the unit of the
  response. Both compared against a fixed number: a run whose variance was below
  1e-15 was reported as 0 dB (replicates near 1e-8 with a 10 % spread, whose
  true ratio is about 29 dB), and a model whose linear coefficients were all
  below 1e-12 gave an empty path. The variance is now judged against the square
  of the mean, and the coefficients against the model's largest.
- R-squared, adjusted R-squared and each effect's share of the total no longer
  depend on the unit of the response (`doe_anova`, `fit_least_squares`,
  `fit_rsm`, `estimate_effects`): a total sum of squares under 1e-12 was read as
  no variation, so a response in units near 1e-9 got an exact fit (or none)
  whatever the data said. It is now judged against the size of the responses.
- A target `ResponseSpec` no longer scores every value within 1e-12 of the
  target as exactly on target; with limits in units of 1e-13 that was every
  value in range. The ramps already give 1 at the target.

## [0.25.0] - 2026-10-17

Depends on u-numflow 0.14.

### Added

- `ccd` and `box_behnken` return `point_types`, one per row: `factorial`, `axial`
  or `center` for a central composite design, `edge` or `center` for Box-Behnken
  — the block each run was built in, so a run sheet or plot no longer infers it
  by counting zero coordinates. Rust: `ccd::ccd_design`,
  `box_behnken::box_behnken_design` (`ClassifiedDesign`, `PointType`); `ccd` and
  `box_behnken` still return the matrix.
- `two_level_factorial_power` returns `{ power, runs, model_terms, error_df }`
  and takes the model by name — `"main_effects"`, `"two_factor"` or `"full"` —
  as well as by term count; a name is capped at the effects the fraction can
  estimate and the returned `model_terms` is the capped count. Rust:
  `power::two_level_factorial_analysis` (`PowerAnalysis`, `PowerModel`) and
  `power::model_terms`; `two_level_factorial_power` keeps returning the power.

### Changed

- **Breaking** the WebAssembly `two_level_factorial_power` returns an object
  where it returned a number: read `.power`.

## [0.24.0] - 2026-10-16

Depends on u-numflow 0.14.

### Changed

- **Breaking** A desirability spec takes the fields its goal's curve has:
  `Maximize` — `lower`, `target`, `s1`; `Minimize` — `target`, `upper`, `s1`;
  `Target` — all five. A field the goal does not read (`s2` or `upper` for
  `Maximize`, …) is refused as `invalid_option` (`parameter`, `index`); it
  was required and then silently ignored. A missing one is
  `malformed_input`. Rust: `ResponseSpec::maximize(lower, target, s)` and
  `ResponseSpec::minimize(target, upper, s)` drop the limit they never read;
  `lower()`, `upper()` and `s2()` are `Option` — `None` for a goal without
  that end or ramp.

## [0.23.1] - 2026-10-16

### Fixed

- A result the package fails to hand back to JavaScript is refused as
  `internal`, not as `malformed_input` with `parameter: "result"` — the fault
  is the package's, not the caller's input. `internal` joins the refusal codes
  (`codes()`, the README table).

## [0.23.0] - 2026-10-16

### Added

- `codes()` (WebAssembly): every refusal `code` the package throws, with the
  fields that can come with it -- `{ refusals: [{ code, fields }], violations:
  [] }`, the shape every engine package shares -- read off one value of each
  `DoeError` through the conversion a refusal takes, so a caller that
  translates codes can check its list against the package's.

### Fixed

- The README lists `effect_outside_design` and `invalid_coding_range`, which the
  package throws, and the `index` a `malformed_input` carries inside an array;
  a test keeps the table and `codes()` equal.

## [0.22.0] - 2026-10-14

### Changed

- **Breaking:** every refusal of two lengths that do not agree is
  `dimension_mismatch` — `DoeError::DimensionMismatch { parameter, index,
  expected, got, .. }` replaces `DesignShapeMismatch`, `ResponseCountMismatch`,
  `CoefficientCountMismatch` and `PointDimensionMismatch`, and the WebAssembly
  `code` is `dimension_mismatch` where it was `design_shape_mismatch`,
  `response_count_mismatch`, `coefficient_count_mismatch` or
  `point_dimension_mismatch`. `parameter` names the argument (`design`,
  `responses`, `sn_values`, `candidates`, `coded`, `x`, `coefficients`) and
  `index` the element that is short or long. The `run` field of the design
  refusal is `index`; the `factors` field of the coefficient refusal is gone
  (it is the model's `factor_count`).

### Fixed

- `optimize_desirability` reports a candidate with another number of responses
  than there are specifications by its position (`parameter: "candidates"`,
  `index`); it named `responses` with no position.

## [0.21.0] - 2026-10-13

### Changed

- **Breaking:** an empty input and too little data are refused under the
  shared reasons `empty_input` and `insufficient_data`, like every other
  refusal of that kind, instead of names of their own.
  - A design with no runs or no factors is `empty_input` with `parameter`
    `"design"` (no runs) or `"factor_names"` (no factors). It was
    `empty_design` with `runs` and `factors`; the `parameter` now says which of
    the two is empty. `DesignMatrix::check_not_empty` makes the check.
  - No runs for `signal_to_noise` is `empty_input` (`parameter: "responses"`);
    no specs for `desirability` / `optimize_desirability` is `empty_input`
    (`"specs"`), and no candidates `empty_input` (`"candidates"`). They were
    `empty_responses` with no field, one code for all three.
  - A run with fewer replicate measurements than `signal_to_noise` needs is
    `insufficient_data` with `parameter: "responses"`, `index` (the run),
    `min` and `got`. It was `too_few_replicates` with `run`, `needed` and `got`.
  - Fewer than three distinct contrasts for Lenth's method is
    `DoeError::InsufficientData` with `parameter: "effects"`, `min: 3` and
    `got`; it was `TooFewContrasts`.
  - `DoeError::EmptyDesign`, `EmptyResponses`, `TooFewContrasts` and
    `TooFewReplicates` are replaced by `DoeError::EmptyInput { parameter }` and
    `DoeError::InsufficientData { parameter, index, min, got, counted }`.

## [0.20.0] - 2026-10-13

Depends on u-numflow 0.11.

### Changed

- **Breaking:** WebAssembly count arguments (`k`, `p`, `q`, `m`, `n_center`,
  `max_order`, `factor_count`, `n_steps`, `n_replicates`, `model_terms`) tell a value
  out of range from one that is not a count. A negative count is
  `parameter_out_of_range` with `parameter`, `got` and the bounds the function checks
  that count against — the refusal a too-small count gets (`n_center: -1` reports
  `min: 1`, as `n_center: 0` does; `min: 0` for a count with no lower check) — and a
  count above 2³² − 1 is `parameter_out_of_range` with that `max`; both were
  `malformed_input`. A NaN or ±Infinity count is `value_not_finite`, previously
  `malformed_input`. A fraction stays `malformed_input` ("must be a whole number").
- **Breaking:** a factor count outside a design generator's range is
  `parameter_out_of_range` with `parameter` (`"k"`, or `"q"` for the mixture
  designs), `min`, `max` and `got` — the code every other count out of range has.
  It was `invalid_factor_count` with no `parameter`, so `k: 0` and `k: -1` were
  refused under two codes with two different minimums; both now report the
  generator's own bounds (`full_factorial`: `min: 2`, `max: 7`). The
  WebAssembly binding states the same bounds for a negative count.
  `DoeError::InvalidFactorCount` is removed.
- **Breaking:** a real-valued setting outside its range is
  `parameter_out_of_range` with its bounds and `got`: `s1`/`s2`, `effect_size`,
  `sigma` and `step_size` report `exclusive_min: 0`, `importance` `min: 0`,
  `alpha` and `target_power` `exclusive_min: 0` and `exclusive_max: 1`; a spec's
  setting carries the spec's position as `index`. A NaN or ±Infinity there is
  `value_not_finite` (`parameter`, `index`). Both were `value_out_of_domain`
  with the range only as text (`domain`); `DoeError::ValueOutOfDomain` is
  removed, and a non-finite response passed to `optimize_desirability` is
  `DoeError::ValueNotFinite` with `parameter: "candidates"` and its position in
  the candidates laid end to end.
- **Breaking:** `DoeError::ParameterOutOfRange` carries real bounds:
  `min`, `max`, `exclusive_min`, `exclusive_max` as `Option<f64>`, `got` as
  `f64`, and `index: Option<usize>`. In the WebAssembly error `min` and `max`
  are always present (`null` on an open or unbounded side) and
  `exclusive_min` / `exclusive_max` / `index` only when they apply. Messages
  state the range checked (`k must be in [2, 7], got 0`, `alpha must be in
  (0, 1), got 1.5`).

### Added

- `design::taguchi::max_factors(name)`: the most factors a Taguchi array holds,
  the bound `taguchi_array` checks `k` against.

## [0.19.3] - 2026-10-07

Depends on u-numflow 0.10.

### Changed

- WebAssembly refusals about one argument name it as `parameter`:
  `empty_design` and `design_shape_mismatch` (`"design"`, with the run as
  `index`), `response_count_mismatch` (`"responses"`, or `"candidates"` from
  `optimize_desirability`), `point_dimension_mismatch` (`"coded"`),
  `invalid_desirability_limits` (`"specs"`). The fields that were there are
  unchanged.

## [0.19.2] - 2026-10-07

### Fixed

- WebAssembly: a value of the wrong type inside an argument -- a `null` or a
  string where a number belongs (a cell of `design`), or a missing field -- is refused as
  `malformed_input` with `parameter` naming the field and `index` its position in
  its array. It named only the argument ("invalid type: null, expected f64"),
  so a caller could not say which row was wrong.

## [0.19.1] - 2026-10-07

Depends on u-numflow 0.9. No other change.

## [0.19.0] - 2026-10-04

Depends on u-numflow 0.8.

### Changed

- **Breaking (WASM):** the number arrays — `responses` (`doe_anova`,
  `fit_least_squares`, `estimate_effects`, `fit_rsm`, `desirability`),
  `coded` (`rsm_predict`) and `candidates` (`optimize_desirability`) — are
  read as sent. Before, the generated glue copied a plain array into a typed
  array, so `null` became `0` and a string `NaN`, and the analysis ran on a
  value nobody measured. An element that is not a number now throws
  `malformed_input` and a NaN or ±Infinity `value_not_finite`, both with
  `parameter` and `index`; the arrays are declared `number[] | Float64Array`.
  A NaN candidate in `optimize_desirability` was `value_out_of_domain`
  (`parameter: "response"`) and is now `value_not_finite` like every other
  non-finite argument.

## [0.18.0] - 2026-10-03

### Fixed

- **Breaking (WASM):** a count (`k`, `p`, `n_center`, `q`, `m`, `max_order`,
  `factor_count`, `n_steps`, `n_replicates`, `model_terms`) that is not a whole
  number ≥ 0 is refused with `malformed_input`. wasm-bindgen converted the JS
  number with ToInt32, so `full_factorial(2.9)` built a 2-factor design and
  `-1` arrived as 4294967295.
- `steepest_ascent` refuses a `step_size` that is not finite and > 0
  (`value_out_of_domain`); 0, negative and NaN were accepted.

## [0.17.3] - 2026-10-03

### Fixed

- WASM: a NaN or ±Infinity anywhere in an argument is refused with
  `value_not_finite`, with `parameter` the path to it and `index` its position
  in that array. JSON has no such numbers, so it used to reach the wire schema
  as `null` and be refused as `malformed_input` ("invalid type: null, expected
  f64") — the wrong reason, and the library's own non-finite checks behind the
  binding could not be reached.

## [0.17.2] - 2026-09-30

### Changed

- Depends on u-numflow 0.7 (no change to this crate's API).

- The README says a browser without a bundler is not supported (the package
  loads its `.wasm` through an ES module import, which browsers refuse), instead
  of listing only the environments that work.

## [0.17.1] - 2026-09-30

### Changed

- The publishing workflow runs the README's JavaScript examples against the
  built package before it publishes, so an example that throws is caught
  before a reader copies it.

### Fixed

- The README's JavaScript example imported a default `init` and called
  `await init()`. This package has no default export -- it initialises when it
  is imported, in Node and in bundlers alike -- so the example threw
  `init is not a function` on its first line. It now imports the functions
  directly.
- The README's response-surface example did nothing: its responses were an
  empty list and every call was commented out. It now fits a model to
  responses computed at the design points and follows the path of steepest
  ascent.
  The README's Rust examples are now compiled and run with the doc-tests,
  so an example that stops matching the API fails CI.

## [0.17.0] - 2026-09-29

### Changed

- **Every exported WASM function declares its parameter types.** Inputs were
  typed `any`, so under strict TypeScript
  `estimate_effects(full_factorial(3), ...)` compiled -- the generator's result
  object where its `data` matrix belongs -- and failed only at run time with
  `malformed_input`. Design matrices are now `number[][]`, name lists
  `string[]`, coefficients `number[]`, desirability specifications
  `ResponseSpecInput[]` (with `importance` optional), and the string options of
  `ccd`, `taguchi_array`, `signal_to_noise` and a specification's `goal` are
  unions of the values they accept. **TypeScript code that passed a wrong shape
  or a misspelt option now fails to compile**; the runtime path is unchanged,
  and every input is still validated at the boundary.
- The publishing workflow now also fails if an exported function takes a
  parameter typed `any` (`check-typed-dts.sh`).

## [0.16.0] - 2026-09-25

Requires `u-numflow` 0.6.3 (`noncentral_t_cdf`).

### Changed

- **Power is computed from the noncentral t distribution with the error
  degrees of freedom of the fitted model**, the calculation standard DOE
  references and packages use. It used a normal approximation, which ignores
  the error degrees of freedom and is always optimistic -- most for small
  designs, where power is asked about: a 2^3 run twice (8 error df) now
  reports 0.648 for an effect of 2 with σ = 1.5, where it reported 0.760, and
  one factor with δ = σ needs 17 replicates for 80 % power, not 16. **Power
  values drop; required replicate counts can rise.** This applies to
  `two_level_factorial_power`, `required_replicates` and `power_curve`.
- **Breaking:** the three functions take a final `model_terms: Option<usize>`
  -- the fitted model's terms besides the mean, which set its error degrees
  of freedom. `None` is the full model. In WebAssembly the argument is
  optional, so existing calls keep working.
- An unreplicated full model leaves no error degrees of freedom, so no effect
  can be tested: `two_level_factorial_power` refuses it with the new
  `DoeError::NoErrorDegreesOfFreedom` (`no_error_degrees_of_freedom`, with
  `terms` and `runs`), and `required_replicates` / `power_curve` pass over that
  replicate count. It used to return a normal-approximation number.

### Fixed

- The README power example did not compile (`{n}` on an `Option`) and quoted a
  power of about 0.95 where the design has 0.937.

## [0.15.0] - 2026-09-20

### Added

- **Every exported WASM function declares its return type.** They were typed
  `(...) => any`, with the output's field *names* in the doc comment and the
  element types only in the README -- so a consumer's wrong assumption about a
  result's shape compiled and shipped. `as` is the only thing that can be
  written against `any`, and it is exactly the construct that silences this.

  The declarations are derived from the structs the binding already
  serialises, so there is no second copy to drift: `tsify` emits the interface
  and `unchecked_return_type` names it in the signature. The runtime path is
  unchanged -- same serializer, same bytes. An optional field is declared
  `T | null`, which is what this crate's serializer sends.

  A publish-path check (`scripts/check-typed-dts.sh`) fails the release if any
  exported function returns `any`, or if a declaration names a type the file
  does not declare. It runs before publishing rather than beside it in CI,
  because the two run on the same push.

  Inputs remain `any`; they are validated at the boundary.

### Changed

- **`Resolution` carries the word length instead of a fixed set of names.** It
  was an enum stopping at `V`, which is why VI and VII had nowhere to go. It is
  now a comparable value with `III` through `VII` as named constants, an
  `order()` accessor for the word length, and no ceiling -- so `resolution >
  Resolution::V` is a question that can be asked, and a longer relation reports
  what it is. `Display` and the JSON `resolution` field are unchanged in shape:
  a Roman numeral string.

### Fixed

- **`fractional_factorial_info` / `standard_fractions` reported a resolution
  that contradicted the defining relation shipped in the same record.** The
  half fractions of six and seven factors have one word of length six and
  seven, so they are Resolution VI and VII; both were reported as `"V"`.

  Resolution is the length of the shortest word in the defining relation, and
  the two were stored side by side, so they could disagree -- and did, for two
  of the nine standard fractions. The value is now read off the relation
  itself, which makes the disagreement unrepresentable rather than merely
  corrected. Understating a resolution is the conservative direction for a
  warning but the wrong one for choosing a design: a VI presented as V looks
  weaker than it is and argues for more runs than the design needs.

## [0.14.0] - 2026-09-16

### Added

- **`optimize_desirability(specs, candidates)`** (WASM and Rust) -- the search
  over candidate settings that Derringer & Suich's method ends in. The crate
  scored one response vector and stopped there, so every consumer wrote the loop
  itself, and the loop has a trap the scores do not point out.

  **An overall desirability of 0 is not an optimum.** D is a weighted geometric
  mean, so one response that misses its limits at every candidate makes every
  candidate score exactly 0; a loop keeping the maximum then returns whichever
  candidate it scored first -- a setting that satisfies no specification,
  presented as the recommended one. The result is therefore two shapes rather
  than one with a sentinel:

  ```js
  { kind: "best", index, overall, individual }
  { kind: "infeasible", unreachable: [number] }
  ```

  `unreachable` names the responses that score 0 everywhere, and is empty when
  each response is met somewhere but never all at once -- the distinction
  between moving a limit and relaxing the trade-off. Ties go to the first
  strictly best candidate; a response that is not finite is refused rather than
  scored as 0.

- **`rsm_predict(coefficients, factor_count, coded)`** (WASM) -- evaluates a
  fitted response surface at coded factor levels, batched: `coded` is a flat
  `n x factor_count` row-major array and the result is `n` responses. The crate
  has always had `RsmModel::predict`; only the binding was missing, so a JS
  consumer wanting a contour, an optimum or a confirmation-run estimate had to
  rebuild the polynomial and copy a term order that is private to the crate.

- **`fit_rsm`'s result carries `terms`** -- what each coefficient is, in the
  same order: `["Intercept", "A", "B", "A^2", "B^2", "A:B"]`. Without it the
  order was knowable only from the crate's source, so a caller displaying
  coefficients copied a layout it could not check against the value it was
  handed.

- **`analysis::rsm::model_terms`** (Rust) -- the same list, built beside the
  function that builds the model row so the labels and the order they describe
  cannot drift apart.

### Fixed

- **`doe_anova` takes every effect name `estimate_effects` returns.** It
  estimated contrasts up to order 2 whatever was asked for, so a caller who
  requested three-factor interactions got `A:B:C` back from `estimate_effects`
  and had it refused here as `unknown_effect` -- with a message naming
  `:`-joined factor names as exactly the accepted form. Every `2^3` and larger
  full factorial has such a term, so the natural pipeline (estimate effects at
  an order, then ANOVA on those effects) ended in an error at order 3.

  The order is now read off the requested names. An over-long or misspelled
  name is still `unknown_effect`; `fit_least_squares` already accepted any
  order and is unchanged.

## [0.13.0] - 2026-09-15

### Changed

- **Breaking:** every WASM function throws an `Error` carrying `code` and the
  values behind the refusal (`err.terms`, `err.runs`, `err.first`,
  `err.supported`, ...) instead of a bare string; `err.message` keeps the
  readable text. The codes and fields are listed in the README.
- **Breaking:** `DoeError` carries fields instead of text. The catch-all
  `UnsupportedDesign(String)`, `InvalidSpecification(String)` and
  `MatrixError(String)` are gone, replaced by `UnsupportedFraction`,
  `UnknownArray`, `EmptyDesign`, `ParameterOutOfRange`, `TooFewContrasts`,
  `EffectOutsideDesign`, `InvalidCodingRange`, `EmptyResponses`,
  `TooFewReplicates`, `NonPositiveResponse` and `SingularModel`.
  `InsufficientResponses` is renamed `ResponseCountMismatch` (too many
  responses are refused too), and `UnknownEffect { name }` is
  `UnknownEffect { effect }`. `DoeError::code()` returns the same `code` the
  WASM error carries.
- **Breaking:** `analysis::rsm::steepest_ascent` and `RsmModel::predict` return
  a `Result`.
- **Breaking:** `power::two_level_factorial_power` returns `Result<f64, _>`,
  `power_curve` returns `Result<Vec<_>, _>`, and `required_replicates` returns
  `Result<Option<usize>, _>` -- `None` when no replicate count up to
  `max_replicates` reaches the target.
- **Breaking:** `ResponseSpec` can only be built valid. Its fields are private
  (read them with `goal()`, `lower()`, `target_value()`, `upper()`, `s1()`,
  `s2()`, `importance()`); `ResponseSpec::new`, `maximize`, `minimize`,
  `target` and `with_importance` return a `Result`, and
  `overall_desirability` returns `Result<f64, DoeError>`.
- **Breaking:** `EffectRow::f_statistic` and `LeastSquaresTerm`'s
  `f_statistic`, `std_error` and `t_statistic` are `Option<f64>`, `None`
  where they used to be `NaN`: with no residual degrees of freedom, or (for
  the F and t statistics) a residual of exactly zero -- the same convention
  `CurvatureTest::f_statistic` and every `p_value` already followed. Over WASM
  they are `null` instead of `NaN`.
- **Breaking:** WASM results carry `null` for an absent value (`curvature`,
  `pure_error`, `lenth`, `p_value`), as documented, instead of `undefined`.
  Test with `== null`.

### Added

- `design::factorial::standard_fractions()` and the WASM function
  `standard_fractions()`: every 2^(k-p) fraction the crate can build, with its
  resolution, defining relation and generators.
- `DesignMatrix::check_shape()`.

### Fixed

- `desirability` accepted a specification whose ramp has no width or runs
  backwards and scored it anyway: `Maximize` with `target <= lower` gave a
  step at `lower` or a constant 1, `Target` with its limits reversed gave 0
  everywhere -- scores that look valid and rank every candidate the same. The
  limits a goal uses must now be finite with `lower < target` (Maximize),
  `target < upper` (Minimize) or `lower < target < upper` (Target), the
  exponents it uses finite and positive, and `importance` finite and not
  negative; otherwise `InvalidDesirabilityLimits` or `ValueOutOfDomain`
  (WASM: `invalid_desirability_limits` / `value_out_of_domain` with the spec's
  `index`).
- `overall_desirability` returned 0.0 for no specifications, a response count
  that did not match, or weights summing to zero -- indistinguishable from a
  design with a response out of range. These are now `EmptyResponses`,
  `ResponseCountMismatch` and `NoWeightedResponse`.
- `power::two_level_factorial_power` returned 0.0 for inputs that have no power
  to report (`k = 0`, `p >= k`, no replicates, a non-positive effect size or
  sigma) and did not check `alpha` at all (`alpha = 2` gave power 1). It now
  refuses them with `ParameterOutOfRange` or `ValueOutOfDomain`; the WASM
  function throws instead of returning a number. Valid inputs give the same
  values as before.
- `2^(k-p)` in the power calculation was an integer shift, which overflows once
  `k - p` reaches the width of `usize` -- 32 bits in WebAssembly, where the
  shift was silently masked and the power computed for the wrong run count.
- `power::required_replicates` returned `max_replicates` both when the target
  power was first reached there and when it was not reached at all.
- `RsmModel::predict` predicted from part of the model when the point or the
  coefficient list had the wrong length. It now refuses both.
- A run whose length differs from the number of factor names is refused
  (`DesignShapeMismatch`). It used to index past the row -- a panic, which a
  WASM caller receives as `RuntimeError: unreachable` -- or, for a short row of
  zeros in `doe_anova`, pass for a centre point.
- `fit_rsm` refuses an empty design and a design with fewer runs than the
  quadratic model has coefficients, instead of panicking or reporting a
  matrix error; `steepest_ascent` refuses a coefficient list of the wrong
  length instead of panicking.
- `fit_least_squares` reported `OverSpecifiedModel` with the mean counted as a
  term ("model has 8 terms but the design has only 6 degrees of freedom" for
  seven terms on seven runs). `terms` now counts the terms, as `doe_anova`
  always did.
- `fit_least_squares` named a term constant over the runs as
  `effects 'I' and 'C'` rather than "effect 'C' is aliased with the overall
  mean": the mean now goes second, as everywhere else in the crate.

## [0.12.1] - 2026-09-15

### Fixed

- Power and sample-size calculations use `u-numflow` 0.6's normal quantile and
  CDF: the quantile was accurate only to 4.5e-4 (Abramowitz & Stegun 26.2.23)
  and is now exact to double precision (Wichura AS 241), so computed power
  changes in its trailing digits.

## [0.12.0] - 2026-09-13

### Added

- `analysis::least_squares::fit_least_squares` -- ordinary least squares on
  two-level coded data with Type III (partial) sums of squares, for the runs
  the contrast formula cannot analyse: a run left out, corners replicated
  unequally, terms that are correlated. Each term reports its coefficient,
  effect (twice the coefficient), standard error, t and F statistics and
  p-value; the fit reports residual, R², fitted values and residuals. On
  balanced data it returns the same values as `doe_anova` and
  `estimate_effects`. Requested columns that coincide over the runs kept, or a
  term constant over them, are refused as aliased with each other or with the
  mean. Also exposed as the WASM function `fit_least_squares`.

## [0.11.0] - 2026-09-12

### Added

- `analysis::lenth::lenth` -- Lenth's (1989) pseudo standard error and margin
  of error for unreplicated and saturated designs, where there are no residual
  degrees of freedom to test against. Terms that share a contrast column are
  counted once: in a 2^(5-2), `A`, `B:D` and `C:E` are one contrast, and
  counting each would repeat the same magnitude and inflate the degrees of
  freedom. Only the individual margin is reported; the simultaneous margin is
  quoted with different quantiles by different sources.
- `DoeAnovaResult::fitted` and `DoeAnovaResult::residuals`, per run, for
  residuals-versus-fitted and normal probability plots. With orthogonal
  contrasts each coefficient is half its effect, so no matrix solve is needed.
- WebAssembly: `doe_anova` returns `fitted` and `residuals`; `estimate_effects`
  returns `lenth: { pse, margin_of_error, df, distinct_contrasts }` (or `null`
  with fewer than 3 distinct contrasts) -- the line a half-normal plot is read
  against.
- `doe_anova` accepts centre points -- runs with every factor at 0. The effects
  come from the factorial runs alone, and `DoeAnovaResult::curvature` reports
  the curvature test the centre points exist for: a one-degree-of-freedom sum of
  squares, `n_F · n_C · (ȳ_F − ȳ_C)² / (n_F + n_C)`, tested against the pure
  error. 0.10.0 refused such designs, and `analysis::rsm::fit_rsm`, which its
  error message pointed to, cannot fit them either: with only three levels the
  pure quadratic columns coincide.
- `DoeAnovaResult::pure_error`, from every group of identical design rows --
  centre points and replicated factorial runs alike.
- WebAssembly: `doe_anova` returns `curvature` and `pure_error` (or `null`).

### Changed

- **Breaking:** `doe_anova` refuses effects whose contrasts are correlated
  without being identical, with `DoeError::PartiallyAliasedEffects`. It built
  the model sum of squares by adding per-term sums of squares, which is exact
  only for orthogonal contrasts; a Plackett-Burman two-factor interaction is
  correlated with other main effects, so the table was not an ANOVA of the data
  and the residual could be clamped to zero without notice.
- **Breaking:** `estimate_effects` applies the same check, to every term up to
  `max_order`: a contrast that does not sum to zero is refused as partially
  aliased with the mean (`I`), and two that are correlated without coinciding
  are refused as partially aliased with each other. The contrast formula it
  uses is exact only for balanced, orthogonal columns, and a design with a run
  left out or unequal replication breaks both -- the effects, sums of squares
  and percent contributions it returned looked plausible and were not. For a
  replicated 2^3 with one run removed, the sums of squares added up to 3.6
  times the total. Terms whose columns coincide exactly, as aliases in a regular
  fraction do, are still returned and `lenth` counts them once; a 12-run
  Plackett-Burman is refused at `max_order` 2 and accepted at 1. `lenth` checks
  the effects it is given the same way.
- **Breaking:** `DoeAnovaResult` has four new public fields (`fitted`,
  `residuals`, `curvature`, `pure_error`). With centre points, `r_squared`
  counts the curvature term as part of the model.

### Fixed

- Several error messages contained runs of spaces in mid-sentence, left by line
  continuations that had lost their backslash. `NotTwoLevelCoded` now also
  tells a caller with centre points to use `doe_anova` rather than `fit_rsm`.

### Removed

- The dependency on `u-analytics`. It was declared, and kept current through
  several version bumps, but nothing in the crate used it; it only added a
  crate to every build and tied this crate's releases to that one's.

## [0.10.0] - 2026-09-10

### Changed

- **Breaking:** `analysis::effects::estimate_effects` and `analysis::anova::doe_anova`
  now reject a design that is not two-level coded, with the new
  `DoeError::NotTwoLevelCoded`. Both build the contrast for a term as the product
  of its factor columns, which estimates an effect only when every column is
  `-1` or `+1`. A centre point zeroes that product for every term it touches and
  an axial point scales it, so the `2/n` divisor stops matching the runs that
  contributed — the functions returned numbers that looked like effects and were
  not. Designs carrying centre or axial points (central composite, Box-Behnken,
  definitive screening, three-level Taguchi arrays such as L9/L18/L27) belong in
  `analysis::rsm::fit_rsm`; two-level arrays (L4/L8/L12/L16), full and fractional
  factorials and Plackett-Burman designs are unaffected.
- **Breaking:** `doe_anova` rejects two requested effects that share a contrast
  column, with the new `DoeError::AliasedEffects`. In a fractional design this is
  the ordinary case rather than an exotic one — in a 2^(5-2), `A`, `B:D` and
  `C:E` are one column — and admitting both counted the same sum of squares
  twice, which previously surfaced only as a residual silently clamped to zero.
- **Breaking:** `doe_anova` rejects a model with more terms than the design has
  degrees of freedom, with the new `DoeError::OverSpecifiedModel`. An exactly
  saturated model stays legal: its residual degrees of freedom are zero, which is
  the normal outcome for a screening design.
- `doe_anova` computes residual degrees of freedom by subtraction rather than
  saturating subtraction. With the three guards above in place the value can no
  longer go negative, so saturating the result would only hide a bug.

### Added

- `design::DesignMatrix::two_level_violation` reports the first entry that is
  neither `-1` nor `+1`, as `(run, factor, value)`, so a caller can test a design
  before handing it to effect estimation.

## [0.9.0] - 2026-09-07

### Changed

- **Breaking:** `design::mixture::simplex_lattice` and `simplex_centroid` now
  return `Result<DesignMatrix, DoeError>` instead of `DesignMatrix`, matching
  every other design generator in the crate. Their doc comments already stated
  the contract (`q >= 2`, `m >= 1`); nothing enforced it.
  - `simplex_lattice(0, 2)` used to abort — reaching WebAssembly callers as a
    raw `unreachable` trap rather than a domain error.
  - `simplex_lattice(q, 0)` used to divide by zero and return a design matrix of
    `NaN`, which serialises to `null` and reached the caller looking
    structurally valid. This was the more dangerous of the two.
  - `simplex_centroid(q)` computes `2^q - 1` runs by shifting, which overflowed
    for large `q`.
- Component count is now bounded to `2..=12` and lattice degree to `1..=10`,
  reported through the existing `InvalidFactorCount` and `UnsupportedDesign`
  errors.

### Added

- Documentation for both mixture designs in the README, including the
  WebAssembly signatures and returned JSON shape.
- Boundary regression tests, plus an invariant that accepted designs never
  contain non-finite values.

## [0.8.1] - 2026-09-07

### Changed

- **`rand` is now 0.10** and **`getrandom` 0.4** on WebAssembly targets. This
  crate does not name `rand` types in its public signatures, so the change is
  internal and the API is unaffected. The
  `RUSTFLAGS --cfg getrandom_backend="wasm_js"` that `getrandom` 0.3 required is
  no longer needed.
- **`u-numflow` is now required at 0.4 and `u-analytics` at 0.7** (previously 0.3
  and 0.6), following those crates' own releases.
- **The minimum supported Rust version is now declared as 1.85** and is verified
  by building on that exact toolchain; 1.84 and below fail. The crate previously
  declared no `rust-version` at all.

## [0.8.0] - 2026-07-17

### Changed

- **BREAKING: `fractional_factorial(7, 3)` now emits the published standard
  fraction.** The 2^(7-3) generators change from the non-standard
  `E=ABD, F=ACD, G=BCD` to the textbook `E=ABC, F=BCD, G=ACD`
  (Montgomery 2019, Table 8.14; NIST/SEMATECH e-Handbook §5.3.3.4.7),
  matching every other supported (k, p). Both fractions are valid
  resolution IV designs, but the previous one silently diverged from the
  published alias tables consumers pair these designs with. Runs stored
  from an earlier 7-3 design do not match the new matrix.

### Fixed

- **`fractional_factorial_info(7, 3)` returned a mathematically invalid
  defining relation.** The stored string
  `I=ABDE=ACDF=AEFG=BCFG=BDEG=CDEF=ABCG` was not closed under word
  products (e.g. ABDE·ACDF = BCEF, absent), so it described *no*
  2^(7-3) fraction — neither the emitted one nor the standard one. The
  relation is now `I=ABCE=BCDF=ACDG=ADEF=BDEG=ABFG=CEFG`, and new
  table-wide invariant tests pin every entry's defining relation to the
  emitted design matrix (each word's column product is +1 on every run,
  2^p−1 distinct words, resolution = shortest word length), so a
  generators ↔ relation mismatch can no longer pass CI.

### Added

- **`FractionalInfo.generators`** — generator equations of the emitted
  fraction (e.g. `["E=ABC", "F=BCD", "G=ACD"]`), derived from the same
  numeric table that builds the design matrix so the strings cannot
  drift. Consumers can now derive the alias structure of the design they
  actually received instead of pairing it with an external published
  table.
- **WASM `fractional_factorial_info(k, p)`** — exposes the metadata to
  npm consumers: `{ k, p, resolution: "III"|"IV"|"V", defining_relation,
  generators: [str] }`.
- **`fractional_factorial(6, 3)`** — the standard 8-run resolution III
  fraction (`D=AB, E=AC, F=BC`, Montgomery Table 8.14) was missing from
  the generator table and rejected as unsupported.
- `Resolution` now implements `Display` (`"III"` / `"IV"` / `"V"`).

## [0.7.0] - 2026-07-15

### Added

- **`desirability` — response importance weights.** `ResponseSpec` gains an
  `importance` field (default `1.0`) and a `with_importance()` builder, and
  `overall_desirability` now computes the canonical Derringer-Suich
  importance-weighted geometric mean D = (∏ dᵢ^rᵢ)^(1/Σrᵢ). With all weights at
  the default this is identical to the previous unweighted geometric mean. The
  WASM `desirability` spec accepts an optional `importance` field. This separates
  the response weight from the curve-shape exponents `s1`/`s2`, which were
  previously the only per-response knob and were easy to mistake for importance.

### Changed

- **`half_normal_plot_data` / WASM `estimate_effects` — term identity.**
  `half_normal_plot_data` now returns `Vec<HalfNormalPoint>` (`term_index`,
  `abs_effect`, `quantile`) instead of bare `(f64, f64)` tuples, and the WASM
  `half_normal` output is now `[{ term_index, abs_effect, quantile }]`. The points
  are sorted by `|effect|`, a different order from `effects` (model-term order);
  the new `term_index` lets callers label each point correctly instead of pairing
  positionally, which mislabelled every point.

## [0.6.2] - 2026-07-05

### Fixed

- npm: expose the `./package.json` subpath in the `exports` map so tools
  that `require('<pkg>/package.json')` (license scanners, version
  reporters) keep working alongside the conditional exports introduced in
  the previous release (`ERR_PACKAGE_PATH_NOT_EXPORTED`).

## [0.6.1] - 2026-07-05

### Fixed

- **npm packaging — Node-compatible entry.** The npm package previously
  shipped only the wasm-bindgen *bundler*-target output, whose static
  `.wasm` import fails on Node's CJS path (`tsx`/`ts-node` in non-ESM
  packages) with an opaque `SyntaxError: Invalid or unexpected token`.
  The package now additionally ships the *nodejs*-target CJS glue under
  `node/` and routes Node consumers to it via a conditional `exports`
  map (`node` → CJS with filesystem wasm loading, `default` → bundler
  ESM). `require()`, native ESM `import`, and CJS TS runners all work
  without loader hooks. A pre-publish smoke test (CJS `require` + ESM
  `import`) now guards this path in CI. Rust API unchanged.

### Changed

- `u-numflow` dependency `^0.2` → `^0.3` (compatible; 0.3.0 publishes the
  previously-unreleased `wasm` feature and input-validation hardening —
  no API used by this crate changed).

## [0.6.0] - 2026-06-12

### Changed — BREAKING (WASM)

- WASM `desirability` response specs now **reject unknown keys** with an
  explicit `unknown field` error instead of silently ignoring them
  (`serde(deny_unknown_fields)`). Other exports take positional arrays/strings
  and are unaffected.

### Changed

- Dependency: `u-analytics` `^0.5` → `^0.6`.

## [0.5.1] - 2026-06-11

### Changed

- Dependency refresh: `u-analytics` `^0.4` → `^0.5` (upstream adds
  `BinMethod::Fixed`; no u-doe API or behavior change).

## [0.5.0] - 2026-06-10

### Changed — BREAKING

- **Interaction effect names now join factor names with `":"`** (R/JMP convention):
  `estimate_effects` and `doe_anova` emit `"A:B"` instead of the bare concatenation
  `"AB"`. Bare concatenation is ambiguous for multi-character factor names
  (`"Injection pressure" + "Hold pressure"` → unsplittable token).
- **`doe_anova` errors on unknown effect names** (`DoeError::UnknownEffect`) instead
  of silently skipping them. Silently dropping a term produced a structurally
  different model with no signal to the caller. Callers using the old `"AB"`-style
  names get an actionable error instead of an empty/smaller model.
- **`EffectEstimate` gains a `columns: Vec<usize>` field** (design-matrix column
  indices of the term's factors). Code constructing `EffectEstimate` literally must
  add the field. The WASM `estimate_effects` response includes `columns` per effect —
  consumers can format display labels (e.g. `"A × B"`) without parsing `name`.

### Changed — WASM / npm

- Analysis exports (`doe_anova`, `estimate_effects`, `signal_to_noise`, `fit_rsm`,
  `steepest_ascent`, `desirability`) drop the legacy `_json` parameter-name suffix
  in the generated `.d.ts` — they have taken native JS arrays/objects (not JSON
  strings) since 0.4.0, matching the mixture exports.
- Passing a JSON **string** to an analysis export now fails fast with a descriptive
  error naming the parameter (`"design: expected a native JS array/object, got a
  string — pass the value directly, not JSON.stringify(...)"`) instead of an opaque
  `TypeError: Reflect.get called on non-object` from deep inside serde.

## [0.4.0] - 2026-05

- Mixture designs (Simplex Lattice + Centroid) + WASM bindings.
- Analysis exports migrated from JSON-string to native-value (serde-wasm-bindgen)
  convention.
