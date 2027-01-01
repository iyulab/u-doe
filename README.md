# u-doe

Design of Experiments (DOE) library for Rust — classical design generation, effect estimation, RSM, and multi-response optimization.

## Features

- **Design Generation**: Full factorial (2^k), fractional factorial (2^(k-p)), Plackett-Burman screening, Central Composite Design (CCD), Box-Behnken, Taguchi orthogonal arrays, Definitive Screening Design (DSD), mixture designs (simplex lattice, simplex centroid)
- **Analysis**: Effect estimation (main effects + 2FI), half-normal plot data, DOE ANOVA with F-statistics and p-values, least-squares fit with Type III sums of squares for unbalanced runs, Taguchi S/N ratio analysis
- **Response Surface Methodology**: Second-order OLS model fitting, steepest ascent path
- **Mixture Experiments**: Scheffé canonical polynomials (linear, quadratic, special cubic) with lack-of-fit test
- **Power & Sample Size**: Two-level factorial power, required replicates, power curves
- **Multi-response Optimization**: Derringer-Suich desirability functions
- **Coding**: Actual ↔ coded value transformation (Encoder)

## Quick Start

```toml
[dependencies]
u-doe = "0.28"
```

## Examples

### 2^4 Full Factorial Design

The filtration-rate experiment of Montgomery, *Design and Analysis of
Experiments*, Example 6.2, so the output can be checked against the book:

```rust
use u_doe::design::factorial::full_factorial;
use u_doe::analysis::effects::estimate_effects;

let design = full_factorial(4).unwrap(); // 16 runs, Yates order
let responses = vec![
    45.0, 71.0, 48.0, 65.0, 68.0, 60.0, 80.0, 65.0,
    43.0, 100.0, 45.0, 104.0, 75.0, 86.0, 70.0, 96.0,
];

let effects = estimate_effects(&design, &responses, 2).unwrap();
// Prints A: 21.625, ... A:C: -18.125, ... -- an interaction's name joins its factors with ":".
for e in &effects {
    println!("{}: {:.3}", e.name, e.estimate);
}
let ac = effects.iter().find(|e| e.name == "A:C").unwrap();
assert!((ac.estimate + 18.125).abs() < 1e-9);
```

### Response Surface Methodology

```rust
use u_doe::design::ccd::{ccd, AlphaType};
use u_doe::analysis::rsm::{fit_rsm, RsmModel};

let design = ccd(2, AlphaType::Rotatable, 3).unwrap(); // 4 factorial + 4 axial + 3 center runs
// Measured responses, one per run -- here generated from y = 50 + 4·x1 + 2·x2 - 3·x1²
let responses: Vec<f64> = design
    .data
    .iter()
    .map(|x| 50.0 + 4.0 * x[0] + 2.0 * x[1] - 3.0 * x[0] * x[0])
    .collect();

let fit = fit_rsm(&design, &responses, &RsmModel::Quadratic).unwrap();
assert!(fit.r_squared > 0.999);
assert!((fit.predict(&[0.0, 0.0]).unwrap() - 50.0).abs() < 1e-9);

// Five steps of 0.5 (coded units) along the path of steepest ascent
let path = fit.steepest_ascent(5, 0.5).unwrap();
assert_eq!(path.len(), 5);
```

`fit.terms` holds each coefficient with its standard error and t test, and
`fit.lack_of_fit` tests whether the model is too simple when some point was run
more than once. To leave out what does not matter, fit `RsmModel::Linear`,
`RsmModel::Interaction`, or the terms by name:
`RsmModel::Terms(vec!["A".into(), "A^2".into()])`.

### Multi-response Desirability

```rust
use u_doe::optimization::desirability::{ResponseSpec, overall_desirability};

let specs = vec![
    ResponseSpec::maximize(50.0, 100.0, 1.0).unwrap(),
    ResponseSpec::minimize(0.0, 30.0, 1.0).unwrap(),
];
let d = overall_desirability(&specs, &[80.0, 10.0]).unwrap();
println!("Overall desirability: {d:.3}");
```

### Taguchi S/N Ratio

```rust
use u_doe::analysis::taguchi_sn::{signal_to_noise, sn_factor_effects, SnGoal};
use u_doe::design::factorial::full_factorial;

// Replicated responses per run (e.g., 3 replicates each)
let responses = vec![
    vec![10.0, 11.0, 10.5],  // run 1
    vec![20.0, 21.0, 19.5],  // run 2
    vec![15.0, 14.5, 15.5],  // run 3
    vec![25.0, 26.0, 24.5],  // run 4
];
let sn_values = signal_to_noise(&responses, SnGoal::LargerIsBetter).unwrap();

let design = full_factorial(2).unwrap();
let effects = sn_factor_effects(&design, &sn_values).unwrap();
for e in &effects {
    println!("Factor {}: optimal level {}, Δ = {:.2} dB",
             e.factor_index, e.optimal_level, e.delta);
}
```

### Mixture Experiments

The factors of a mixture are proportions that add to 1, so a response surface
with an intercept and squares cannot be fitted to them (`singular_model`).
`fit_mixture` fits the canonical polynomials made for that case:

```rust
use u_doe::analysis::mixture::{fit_mixture, predict_mixture, MixtureModel};
use u_doe::design::mixture::simplex_lattice;

let design = simplex_lattice(3, 2).unwrap(); // three components, blends of two
let y = [16.4, 10.5, 9.4, 16.9, 15.3, 11.7];
let fit = fit_mixture(&design, &y, MixtureModel::Quadratic).unwrap();
for term in &fit.terms {
    println!("{} = {:.1}", term.name, term.coefficient); // X1 = 11.7, ...
}

// The best blend on a grid of 10 % steps
let coefficients: Vec<f64> = fit.terms.iter().map(|t| t.coefficient).collect();
let grid = simplex_lattice(3, 10).unwrap();
let blends: Vec<&[f64]> = grid.data.iter().map(Vec::as_slice).collect();
let predicted = predict_mixture(&coefficients, 3, MixtureModel::Quadratic, &blends).unwrap();
let best = (0..predicted.len()).max_by(|&a, &b| predicted[a].total_cmp(&predicted[b])).unwrap();
println!("{:?} -> {:.2}", grid.data[best], predicted[best]);
```

A single component's coefficient is its response alone, so it has no
significance test; a blending term's coefficient (`X1:X2`) is how far the blend
departs from the straight line between its components. With replicated runs,
`lack_of_fit` tests whether the polynomial is too simple.

### Power & Sample Size

```rust
use u_doe::power::{two_level_factorial_power, required_replicates};

// Power of the t test of one effect in a 2^3 run twice (full model, 8 error df),
// for an effect of 2 with σ = 1 at α = 0.05
let power = two_level_factorial_power(3, 0, 2, 2.0, 1.0, 0.05, None).unwrap();
println!("Power = {power:.3}");  // 0.937

// The same design unreplicated, fitting main effects only (8 − 1 − 3 = 4 error df)
let screening = two_level_factorial_power(3, 0, 1, 2.0, 1.0, 0.05, Some(3)).unwrap();

// Minimum replicates to achieve 80% power (None if 10 is not enough)
let n = required_replicates(3, 0, 2.0, 1.0, 0.05, 0.80, 10, None).unwrap();
println!("Required replicates: {n:?}");
```

## Design Types

| Design | Function | Use Case |
|--------|----------|----------|
| Full Factorial | `full_factorial(k)` | k = 2..7, all factor combinations |
| Fractional Factorial | `fractional_factorial(k, p)` | Screening, k=4..7, p=1..3 |
| Plackett-Burman | `plackett_burman(k)` | Screening, k ≤ 19, N = 8/12/16/20 |
| CCD | `ccd(k, alpha, n_center)` | RSM, k = 2..6 |
| Box-Behnken | `box_behnken(k, n_center)` | RSM, k = 3/4/5 |
| Taguchi | `taguchi_array(name, k)` | Robust design, L4–L27 |
| DSD | `definitive_screening(k)` | Screening + quadratic, k = 2..12, 2k+1 runs (2k+3 for odd k) |
| Simplex Lattice | `simplex_lattice(q, m)` | Mixture, q = 2..12, degree m = 1..10 |
| Simplex Centroid | `simplex_centroid(q)` | Mixture, q = 2..12, 2^q − 1 subset centroids |

## Running in Random Order

A generated design lists its runs in standard order. Performing them in that
order would confound a time-ordered disturbance (a drifting instrument, a
warming furnace) with the factors, so run them in random order
(Montgomery 2019, ch. 1). `randomized(seed)` puts the runs in an order that is
the same for the same seed and says where each came from:

```rust
use u_doe::design::factorial::full_factorial;

let design = full_factorial(3).unwrap();
let planned = design.randomized(42);
// `planned.design` is the design in the order to perform it; the run done i-th
// is the standard-order run `planned.run_order[i]`.
assert_eq!(planned.run_order.len(), 8);
// Responses recorded in run order go back against the original design:
let mut standard = vec![0.0; 8];
for (i, &at) in planned.run_order.iter().enumerate() {
    standard[at] = 10.0 + i as f64; // the i-th response recorded
}
```

From JavaScript, `randomize_runs(design, factor_names, seed)` takes the design
matrix and returns `{ data, factor_names, run_order, run_count, factor_count }`.

## Blocking

When the runs cannot all be made under the same conditions — a batch of
material, a shift, a day holds only some — run them in blocks.
`blocked_factorial(k, n_blocks)` (2 or 4 blocks) assigns the runs so the block
differences fall on chosen high-order interactions (Montgomery, ch. 7), and no
main effect or other interaction. `randomized_in_blocks(blocks, seed)` keeps
each block's runs together, in a random order within it, and `doe_anova` /
`fit_least_squares` take the blocks out of the residual:

```rust
use u_doe::analysis::anova::doe_anova;
use u_doe::design::factorial::blocked_factorial;

let blocked = blocked_factorial(4, 2).unwrap();
assert_eq!(blocked.confounded_names(), ["A:B:C:D"]);
let planned = blocked.design.randomized_in_blocks(&blocked.blocks, 7).unwrap();
// The second day runs 3 higher; the analysis takes that out of the error.
let y: Vec<f64> = blocked.design.data.iter().zip(&blocked.blocks)
    .map(|(r, &b)| 50.0 + 4.0 * r[0] - 2.0 * r[1] + 3.0 * b as f64)
    .collect();
let r = doe_anova(&blocked.design, &y, &["A", "B"], Some(&blocked.blocks)).unwrap();
assert_eq!(r.blocks.unwrap().df, 1);
assert!(r.residual_ss < 1e-9);
assert_eq!(planned.run_order.len(), 16);
```

From JavaScript: `blocked_factorial(k, n_blocks)`, `randomize_runs(design,
factor_names, seed, blocks)` and the `blocks` argument of `doe_anova` and
`fit_least_squares`.

## Checked against

The tests compare results with values published elsewhere or computed by other
software. Within the tolerance given, they agree:

| What | Against | Tolerance |
|---|---|---|
| Effects of a 2^4 (`A` = 21.625, `C` = 9.875, `D` = 14.625, `A:C` = −18.125) | Montgomery, *Design and Analysis of Experiments*, Example 6.2 (filtration rate) | 0.01 (`A`: 1e-9) |
| Lenth's pseudo standard error 2.625 and margin of error 6.75 | The same example | 1e-9, 0.01 |
| Resolution of the nine standard two-level fractions, k = 4 to 7 | NIST/SEMATECH e-Handbook §5.3.3.4.4; Montgomery, Table 8.14 | exact |
| ANOVA, with and without blocks; least squares with Type III sums of squares; the response-surface fit | statsmodels, on the same data | 1e-9, relative |
| Power of a two-level factorial, seven cases | SciPy's noncentral t | 1e-9 |

## References

- Montgomery, D.C. (2017). *Design and Analysis of Experiments*, 9th ed. Wiley.
- Montgomery, D.C. (2019). *Introduction to Statistical Quality Control*, 8th ed. Wiley.
- Derringer, G. & Suich, R. (1980). Simultaneous Optimization of Several Response Variables. *Journal of Quality Technology* 12(4), 214–219.
- Plackett, R.L. & Burman, J.P. (1946). The Design of Optimum Multifactorial Experiments. *Biometrika* 33(4), 305–325.
- Jones, B. & Nachtsheim, C.J. (2011). A Class of Three-Level Designs for Definitive Screening in the Presence of Second-Order Effects. *Journal of Quality Technology* 43(1), 1–15.
- Taguchi, G. (1986). *Introduction to Quality Engineering*. Asian Productivity Organization.

## WebAssembly / npm

Available as an npm package via [wasm-pack](https://rustwasm.github.io/wasm-pack/).

```bash
npm install @iyulab/u-doe
```

### TypeScript

Every exported function declares its parameter and return types, and the
declarations are generated from the same structs the binding reads and
serialises, so they cannot drift from what it actually accepts and returns:

```ts
export function estimate_effects(design: number[][], responses: number[] | Float64Array,
  factor_names: string[], max_order: number): EstimateEffectsResultDto;
export function desirability(specs: ResponseSpecInput[],
  responses: number[] | Float64Array): DesirabilityResultDto;
export function ccd(k: number, design_type: "FaceCentered" | "Rotatable" | "Inscribed",
  n_center: number): ClassifiedDesignDto;
```

An absent optional value is declared `T | null`, which is what the binding
sends. Nothing needs an `as` cast, and a wrong assumption is a compile error
rather than something that fails at run time -- on the way in as well as on
the way out. Passing a generator's whole result where its matrix belongs, or
misspelling a goal, no longer compiles:

```ts
const d = full_factorial(3);
estimate_effects(d, y, d.factor_names, 2);       // error: DesignMatrixDto is not number[][]
estimate_effects(d.data, y, d.factor_names, 2);  // ok
```

A number array (`responses`, `coded`, `candidates`) is read as sent: an element
that is not a number (`null`, a string) throws `malformed_input` and a NaN or
±Infinity `value_not_finite`, each with `parameter` and `index` — `null` is not
analysed as 0.

The binding still validates every input at the boundary, for JavaScript
callers and for values that reach it through a cast.

### Quick Start

```javascript
import { full_factorial, doe_anova } from '@iyulab/u-doe';

const design = full_factorial(3); // 2^3 = 8 runs
```

> **Note:** All analysis functions take **native JS arrays/objects** — pass values
> directly, not `JSON.stringify(...)` strings. A string argument is rejected with a
> descriptive error naming the offending parameter.

`codes()` returns every refusal `code` the functions throw, with the fields that
can come with it — `{ refusals: [{ code, fields }], violations: [] }` — read off
the crate's refusal type; the table under **Errors** explains each.

### Errors

Every function throws an `Error` whose `message` is readable text and which
carries a `code` naming the reason, next to the values behind it — so a program
can explain a refusal in its own words and point at what to change, without
parsing the message:

```javascript
try {
  fit_least_squares(design, responses, names, ['A', 'B', 'C', 'D', 'E', 'F', 'G']);
} catch (err) {
  if (err.code === 'over_specified_model') {
    // err.terms === 7, err.runs === 7: seven terms need seven degrees of
    // freedom, and seven runs leave six after the mean.
  } else if (err.code === 'aliased_effects' && err.second === 'I') {
    // err.first has one level left over the runs kept.
  }
}
```

| `code` | Fields | Meaning |
|---|---|---|
| `parameter_out_of_range` | `parameter`, `min`, `max`, `exclusive_min`, `exclusive_max`, `index`, `got` | A numeric argument outside the range the function takes. `min` / `max` are closed bounds (`null` on a side that is open or unbounded); `exclusive_min` / `exclusive_max` appear only for an open end (`s1: 0` → `exclusive_min: 0`). Counts: a design's factor count `k` (or `q`) outside its generator's range — `full_factorial` 2–7, `ccd` 2–6, `box_behnken` 3–5, `definitive_screening` 2–12, `plackett_burman` 1–19, `taguchi_array` 1 to the array's columns, mixtures 2–12 — `n_center` (1–1000), `max_order`, the lattice degree `m`, `factor_count`, power's `k`, `p`, `n_replicates`, `model_terms`; a negative count has the bounds of a too-small one (`k: -1` and `k: 0` both report `min: 2` for `full_factorial`; `min: 0` for a count with no lower check), and one above 2³² − 1 that `max`. Real settings: `s1`/`s2` and `effect_size`/`sigma` and `step_size` greater than 0, `importance` at least 0, `alpha` strictly between 0 and 1. `index` is present only for a setting of one spec — its position in `specs` |
| `unsupported_fraction` | `k`, `p`, `supported` (`[[k, p], ...]`) | 2^(k-p) not in the standard table — see `standard_fractions()` |
| `unsupported_blocking` | `k`, `n_blocks`, `supported` (`[[k, n_blocks], ...]`) | the 2^k factorial in that many blocks is not in the standard blocking table |
| `unknown_array` | `array`, `supported` | No Taguchi array of that name |
| `unknown_option` | `parameter`, `got`, `expected` | A string argument (`goal`, `design_type`) that names no option |
| `invalid_option` | `parameter`, `index` | A desirability spec field its `goal` does not read (`s2` or `upper` for `Maximize`, `s2` or `lower` for `Minimize`) — `index` is the spec's position |
| `value_not_finite` | `parameter`, `index` | A NaN or ±Infinity anywhere in an argument, a count argument or a real setting (`alpha`, `step_size`) included — `parameter` is the path to it (`design[1]`), `index` its position in that array, or `null` |
| `malformed_input` | `parameter`, `index` (inside an array) | An argument of the wrong shape or type, a JSON string, a count argument with a fraction (`k = 2.5`, "must be a whole number"), or a desirability spec without a field its `goal` needs (`index` is the spec's position) |
| `empty_input` | `parameter` | An input with nothing in it: `"design"` (no runs), `"factor_names"` (no factors), `"model"` (`fit_rsm` with an array of no terms), `"responses"` (`signal_to_noise` with no runs), `"specs"` (`desirability` / `optimize_desirability` with no specs), `"candidates"` (`optimize_desirability` with no candidates) |
| `insufficient_data` | `parameter`, `min`, `got`, `index` | Fewer values than the calculation needs: `signal_to_noise` with a run of `responses` holding fewer replicate measurements than the goal needs (1, or 2 for `NominalIsBest`) — `index` is that run |
| `dimension_mismatch` | `parameter`, `expected`, `got`, `index` | Two lengths that must agree do not — `parameter` holds `got` items where `expected` belong: `"design"` (a run with another number of entries than there are factor names; `index` is the run), `"responses"` (not one response per run, or per spec for `desirability`), `"candidates"` (`optimize_desirability`; `index` is the short candidate), `"coded"` (`rsm_predict`; `index` is the short point), `"coefficients"` (`steepest_ascent` / `rsm_predict`: not one per term of `model`, the intercept included) |
| `unknown_effect` | `effect` | An effect name that is not factor names joined with `":"`, or for `fit_rsm`'s `model` (`rsm_predict`, `steepest_ascent`) not a term of the quadratic model (`"A"`, `"A^2"`, `"A:B"`) |
| `effect_outside_design` | `effect`, `factors` | An effect that names a factor column the design does not have (`factors` is how many it has) |
| `invalid_coding_range` | `low`, `high` | A coding range whose low end is not below its high end |
| `not_two_level_coded` | `run`, `factor`, `value` | An entry other than `-1`/`+1` where the analysis needs two levels |
| `aliased_effects` | `first`, `second` | Two terms share a contrast column, or `fit_rsm`'s `model` names one twice; `second` is `"I"` when `first` is constant (one level left) |
| `partially_aliased_effects` | `first`, `second` | Two terms' contrasts are correlated; `second` is `"I"` when the runs are unbalanced |
| `over_specified_model` | `terms`, `runs` | More terms than the `runs - 1` degrees of freedom (`terms` excludes the mean) |
| `no_error_degrees_of_freedom` | `terms`, `runs` | Power: the model uses all `runs - 1` degrees of freedom, leaving none to test an effect against |
| `singular_model` | — | The runs do not support the model (e.g. a quadratic fit on a two-level design, or `fit_rsm` on a mixture) |
| `not_a_composition` | `parameter`, `index`, `total`, `lowest` | Row `index` of `"design"` (`fit_mixture`) or `"compositions"` (`mixture_predict`) is not the proportions of a mixture: they must be at least 0 (`lowest` is the smallest) and add to 1 (`total`; percentages add to 100) |
| `non_positive_response` | `run`, `value` | `signal_to_noise` `LargerIsBetter`: a response ≤ 0 |
| `invalid_desirability_limits` | `index`, `goal`, `lower`, `target`, `upper`, `parameter` (`"specs"`) | A spec whose ramp has no width or runs backwards (see `desirability`) |
| `no_weighted_response` | — | Every spec has `importance` 0 |
| `internal` | — | A result the package could not hand back — a fault in the package, not in the input; please report it |

A field that has no value is `null` in results too (`curvature`, `pure_error`,
`lenth`, `p_value`), never a missing key.

### Functions

#### `full_factorial(k) -> DesignMatrix`

Generate a 2^k full factorial design (k = 2..7).

**Output:**
```json
{ "data": [[...]], "factor_names": ["X1","X2"], "run_count": 4, "factor_count": 2 }
```

#### `blocked_factorial(k, n_blocks) -> BlockedDesign`

A 2^k full factorial (k = 2..7) in 2 or 4 blocks, confounding the interactions of the standard blocking arrangements (Montgomery, ch. 7): the highest-order interaction for two blocks, two high-order interactions and their product for four. A `(k, n_blocks)` not in `standard_blockings()` is refused with `code: "unsupported_blocking"` and `supported`.

```js
import { blocked_factorial, randomize_runs, doe_anova } from '@iyulab/u-doe';

const b = blocked_factorial(3, 2);
console.log(b.confounded); // ["A:B:C"]
// Perform each block's runs together, in a random order within it.
const plan = randomize_runs(b.data, b.factor_names, 11, b.blocks);
// Record responses in that order, then analyse with the blocks.
const y = plan.data.map((r, i) => 50 + 4 * r[0] - 2 * r[1] + 3 * plan.blocks[i] + (i % 2) * 0.1);
const r = doe_anova(plan.data, y, plan.factor_names, ['A', 'B'], plan.blocks);
console.log(r.blocks.df); // 1
```

**Output:**
```json
{ "data": [[...]], "factor_names": ["A","B","C"], "run_count": 8, "factor_count": 3,
  "blocks": [0, 1, 1, 0, 1, 0, 0, 1], "n_blocks": 2, "confounded": ["A:B:C"] }
```

#### `standard_blockings() -> [{ k, n_blocks }]`

Every `(k, n_blocks)` `blocked_factorial` makes, ascending.

#### `randomize_runs(design, factor_names, seed, blocks?) -> RandomizedDesign`

The runs in a random order, the same for the same `seed` (a whole number 0..4294967295): `{ data, factor_names, run_order, run_count, factor_count, blocks }`. `run_order[i]` is the standard-order position of the run performed `i`-th. With `blocks` (the block of each run), each block's runs stay together — the blocks in a random order, the runs of each in a random order within it — and `blocks` in the result is the block of each run in the order performed (`null` without).

#### `fractional_factorial(k, p) -> DesignMatrix`

Generate a 2^(k-p) fractional factorial design (k = 4..7, p = 1..3).

#### `standard_fractions() -> [FractionalInfo]`

Every fraction `fractional_factorial` can build, in ascending `(k, p)` order, each in the `fractional_factorial_info` shape below. Offer these instead of copying the table or trying each `(k, p)`.

#### `fractional_factorial_info(k, p) -> FractionalInfo`

Metadata for the fraction `fractional_factorial(k, p)` emits: resolution, defining relation, and generator equations. Use it to derive the alias structure of the design you actually received instead of pairing the matrix with an external published table.

`resolution` is the Roman numeral for the length of the shortest word in `defining_relation`, read off that relation rather than stored beside it, so the two cannot disagree. Across the standard table it runs `"III"` to `"VII"` — the half fractions of six and seven factors are `"VI"` and `"VII"`.

**Output:**
```json
{
  "k": 7,
  "p": 3,
  "resolution": "IV",
  "defining_relation": "I=ABCE=BCDF=ACDG=ADEF=BDEG=ABFG=CEFG",
  "generators": ["E=ABC", "F=BCD", "G=ACD"]
}
```

#### `plackett_burman(k) -> DesignMatrix`

Generate a Plackett-Burman screening design (k = 1..19).

#### `ccd(k, design_type, n_center) -> ClassifiedDesign`

Generate a Central Composite Design. `design_type`: `"FaceCentered"` | `"Rotatable"` | `"Inscribed"`. k = 2..6. `n_center` = 1..1000.
The result is a design matrix plus `point_types`, one per row — `"factorial"`, `"axial"` or `"center"` —
so a run sheet or a plot tells the blocks apart without guessing from the coordinates (an inscribed
design's factorial level is not an integer). Rust: `ccd_design`.

#### `box_behnken(k, n_center) -> ClassifiedDesign`

Generate a Box-Behnken design (k = 3, 4, or 5). `n_center` = 1..1000. `point_types` is `"edge"` (an edge midpoint) or
`"center"` for each row. Rust: `box_behnken_design`.

#### `taguchi_array(name, k) -> DesignMatrix`

Get a Taguchi orthogonal array. `name`: `"L4"` | `"L8"` | `"L9"` | `"L12"` | `"L16"` | `"L18"` | `"L27"`.

#### `definitive_screening(k) -> DesignMatrix`

Generate a Definitive Screening Design (k = 2..12): `2k+1` runs for even `k`, `2k+3` for odd `k`. Main effects are orthogonal to each other and to every quadratic and two-factor-interaction column.


#### `simplex_lattice(q, m) -> DesignMatrix`

Simplex lattice design for a `q`-component mixture, degree `m`. Rows are the
compositions whose components are multiples of `1/m` and sum to 1.

`q` must be in `2..=12` and `m` in `1..=10`; anything else is rejected with an
error rather than returning a degenerate design.

```js
simplex_lattice(3, 2)
// { data: [[0,0,1],[0,0.5,0.5],[0,1,0],[0.5,0,0.5],[0.5,0.5,0],[1,0,0]],
//   factor_names: ["X1","X2","X3"], run_count: 6, factor_count: 3 }
```

#### `simplex_centroid(q) -> DesignMatrix`

Simplex centroid design: the centroid of every non-empty subset of the `q`
components, giving `2^q − 1` runs (q=3 → 7, q=4 → 15). `q` must be in `2..=12` —
the run count doubles with every additional component.

#### `doe_anova(design, responses, factor_names, effect_names, blocks?) -> AnovaResult`

Perform DOE ANOVA on a coded design matrix.

**Input:** `design`: `[[f64]]`, `responses`: `number[]` or `Float64Array`, `factor_names`: `["A","B"]`, `effect_names`: `["A","B","A:B"]`, `blocks` (optional): `number[]` — the block of each run, a whole number (runs with the same number share a block)

Interaction effect names join factor names with `":"` (e.g. `"A:B"`). An unknown entry in `effect_names` is an error (since 0.5.0; previously silently skipped).

Since 0.10.0 three further inputs are errors rather than misleading numbers:

- the design is not two-level coded (any value other than `-1`/`+1`) — use `fit_rsm` for designs with centre or axial points;
- two requested effects share a contrast column, so they are aliased and would contribute the same sum of squares twice;
- the model asks for more terms than the design has degrees of freedom. An exactly saturated model stays legal, with `residual_df: 0`.
- two requested effects are partially aliased — their contrasts are correlated without being identical, as a Plackett-Burman two-factor interaction is with other main effects. Their sums of squares would overlap, so the table would not be an ANOVA of the data.

**Output:**
```json
{ "effects": [{ "name": "A", "sum_of_squares": 10.0, "df": 1, "mean_square": 10.0, "f_statistic": 5.0, "p_value": 0.03 }], "residual_ss": 4.0, "residual_df": 2, "total_ss": 14.0, "r_squared": 0.71, "r_squared_adj": 0.57, "fitted": [12.1, 14.3, ...], "residuals": [0.4, -0.3, ...], "curvature": null, "pure_error": null, "blocks": null }
```

**Blocks.** With `blocks`, the block differences (a batch, a shift, a day) are a fixed effect: `blocks: { sum_of_squares, df, mean_square }` is taken out of the residual, every run's `fitted` value moves by its block mean, and pure error is taken among replicates within one block. No F test is reported for the blocks — the runs were randomized only within them. An effect has to sum to zero within every block to be analysed: one confounded with the blocks is refused with `code: "aliased_effects"`, `second: "Block"`; one the blocks cut across with `code: "partially_aliased_effects"`, `second: "Block"`; centre points must be spread over the blocks in the same proportion (otherwise `partially_aliased_effects`, `first: "curvature"`).

#### `fit_least_squares(design, responses, factor_names, effect_names, blocks?) -> LeastSquaresFit`

Fit the requested terms by ordinary least squares and report **Type III (partial) sums of squares**. Same arguments as `doe_anova`, but the runs need not be balanced: a run may be left out and corners may be replicated unequally — exactly the inputs `doe_anova` and `estimate_effects` refuse, because their contrast formula is only exact on balanced, orthogonal data. Terms of any order are accepted (`"A:B:C"`).

Each term's `sum_of_squares` is the increase in the residual sum of squares when that term alone is dropped from the model. On balanced data it equals `doe_anova`'s, and `effect` (twice the `coefficient`) equals `estimate_effects`'s estimate; on unbalanced data the partial sums of squares of correlated terms do not add up to the model sum of squares — that is what makes them Type III.

`blocks` (optional) is the block of each run, as in `doe_anova` — but here the terms need not be orthogonal to the blocks (blocks of unequal size, a run lost from one): every term's Type III sum of squares is adjusted for the blocks, and the result's `blocks` is `{ sum_of_squares, df, mean_square }`, the rise in the residual when the blocks are dropped (`null` without `blocks`). The intercept is then the average of the block means at the centre of the design.

Centre points (runs with every factor at 0) are accepted, balanced or not: `curvature: { sum_of_squares, df: 1, f_statistic, p_value }` is the departure of the centre from the plane through the corner runs, adjusted for the terms and the blocks, tested against `pure_error: { sum_of_squares, df }` as in `doe_anova`. **Extending an experiment in a second session**: centre points alone cannot tell curvature from the shift between the sessions, and with `blocks` that is refused (`aliased_effects`, `first: "curvature"`, `second: "Block"`). Repeat some corner runs in the second session with them, and the two are estimated apart:

```js
import { fit_least_squares } from '@iyulab/u-doe';

const corners = [[-1, -1], [1, -1], [-1, 1], [1, 1]];
const runs = [...corners, ...corners, [0, 0], [0, 0], [0, 0], [-1, -1], [1, 1]];
const session = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1];
const noise = [0.3, -0.3, 0.2, -0.2, -0.1, 0.1, 0.25, -0.25, 0.1, -0.1, 0, 0.15, -0.05];
// A flat response; everything in the second session reads 4 higher.
const yield_ = runs.map(([a, b], i) => 50 + 3 * a + 2 * b + 4 * session[i] + noise[i]);
const fit = fit_least_squares(runs, yield_, ['A', 'B'], ['A', 'B'], session);
console.log(fit.curvature.p_value > 0.05, fit.blocks.sum_of_squares > 10); // true true
```

Errors: a run that is neither coded `-1`/`+1` nor a centre point (axial points belong in `fit_rsm`); requested terms whose columns coincide over the corner runs kept, or a term that is constant over them (aliased with the mean), or one the blocks account for entirely, such as a term constant within every block (`aliased_effects` with `second: "Block"`); more terms plus curvature plus blocks plus intercept than runs.

**Output:**
```json
{ "intercept": 51.2,
  "terms": [{ "name": "A", "coefficient": 5.1, "effect": 10.2, "std_error": 0.14, "t_statistic": 36.4,
              "sum_of_squares": 398.1, "df": 1, "mean_square": 398.1, "f_statistic": 1325.0, "p_value": 0.0 }],
  "residual_ss": 3.0, "residual_df": 10, "total_ss": 1210.4, "r_squared": 0.997, "r_squared_adj": 0.996,
  "fitted": [40.9, 51.1, ...], "residuals": [0.2, -0.1, ...], "blocks": null, "curvature": null, "pure_error": null }
```

#### `signal_to_noise(responses, goal) -> [f64]`

Compute Taguchi S/N ratios. `responses`: `[[f64]]` (replicates per run). `goal`: `"LargerIsBetter"` | `"SmallerIsBetter"` | `"NominalIsBest"`.

#### `estimate_effects(design, responses, factor_names, max_order) -> EffectsResult`

Estimate main effects and interactions for a 2-level factorial design.

**Input:** `design`: `[[f64]]` (runs x factors, coded -1/+1), `responses`: `number[]` or `Float64Array`,
`factor_names`: `["A","B","C"]`, `max_order`: highest interaction order. A generated design
is an object; pass its `data`, not the object itself:

```js
const d = full_factorial(3)
estimate_effects(d.data, responses, d.factor_names, 2)
```

Since 0.11.0 the runs must be balanced and the contrasts orthogonal, as the
contrast formula assumes. A design with a run left out or unequal replication
is an error rather than a set of plausible-looking effects, and so is a term
correlated with another -- a 12-run Plackett-Burman's two-factor interactions
are, so it is analysed at `max_order` 1. Terms that coincide exactly (aliases
in a regular fraction) are still returned.

**Output:**
```json
{ "effects": [
    { "name": "A",   "columns": [0],    "estimate": 21.6,  "sum_of_squares": 1870.6, "percent_contribution": 45.2 },
    { "name": "A:C", "columns": [0, 2], "estimate": -18.1, "sum_of_squares": 1314.1, "percent_contribution": 31.7 }
  ],
  "half_normal": [{ "term_index": 1, "abs_effect": 18.1, "quantile": 0.57 },
                  { "term_index": 0, "abs_effect": 21.6, "quantile": 1.15 }] }
```

Interaction names join factor names with `":"` (since 0.5.0; previously bare concatenation `"AC"`). `columns` holds the design-matrix column indices of the term's factors — use it for display formatting (e.g. `"A × C"`) instead of parsing `name`.

Since 0.10.0 a design that is not two-level coded is an error. The contrast for a term is the product of its factor columns, which estimates an effect only when every column is `-1` or `+1`: a centre point zeroes that product and an axial point scales it. Central composite, Box-Behnken, definitive screening and three-level Taguchi arrays (L9/L18/L27) therefore belong in `fit_rsm`; two-level arrays (L4/L8/L12/L16), full and fractional factorials and Plackett-Burman designs are unaffected.

Each `half_normal` point carries `term_index` — an index into `effects` — so a point can be labelled directly (e.g. `effects[point.term_index].name`). The points are sorted by `|effect|`, a **different order** from `effects` (model-term order), so pairing them positionally (`effects[i]` ↔ `half_normal[i]`) mislabels every point; always use `term_index`.

The result also carries `lenth: { pse, margin_of_error, df, distinct_contrasts }` — Lenth's (1989) pseudo standard error and margin of error, the line to draw on the half-normal plot: effects beyond `margin_of_error` are judged active. It needs no replication, which is the point of it for saturated screening designs. Terms that share a contrast column (in a 2^(5-2), `A`, `B:D` and `C:E`) are counted once. `lenth` is `null` when there are fewer than 3 distinct contrasts.

`max_order` goes up to the factor count (`4` on a 2^4 includes `A:B:C:D`); a higher order adds nothing, and `0` is an error.

`doe_anova` returns per-run `fitted` and `residuals`, in run order, for residuals-versus-fitted and normal probability plots.

In `doe_anova` rows, `f_statistic` and `p_value` are `null` when there is no residual mean square to test against — a saturated model (no residual degrees of freedom) or a residual of zero. A residual no larger than the rounding error of the fit is reported as zero, so a model that reproduces the responses exactly is not tested against rounding error; `pure_error` follows the same rule. The same holds for `fit_least_squares` terms, whose `std_error` is also `null` without residual degrees of freedom.

`doe_anova` accepts **centre points** — runs with every factor at 0. They carry no information about the effects, which come from the factorial runs alone; what they measure is curvature. The result then carries `curvature: { sum_of_squares, df: 1, f_statistic, p_value }`, tested against `pure_error: { sum_of_squares, df }` — the spread among runs made at the same design point, centre replicates and repeated factorial runs alike. Both are `null` when the design gives nothing to compute them from. Axial and three-level designs still belong in `fit_rsm`.

#### `fit_rsm(design, responses, factor_names, model?) -> RsmFit`

Fit a response surface by ordinary least squares, and test it. `model` is
`"Linear"` (the factors), `"Interaction"` (and the products of two),
`"Quadratic"` (and the squares; the default), or the terms to fit as an array of
names. The intercept is always fitted.

```js
import { fit_rsm, rsm_predict, steepest_ascent } from '@iyulab/u-doe';

// Yield over time and temperature: a central composite design, five centre runs
const a = 1.414;
const design = [[-1, -1], [-1, 1], [1, -1], [1, 1], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0],
  [a, 0], [-a, 0], [0, a], [0, -a]];
const y = [76.5, 77, 78, 79.5, 79.9, 80.3, 80, 79.7, 79.8, 78.4, 75.6, 78.5, 77];
const factors = ['Time', 'Temp'];

const full = fit_rsm(design, y, factors);
console.log(full.lack_of_fit.p_value.toFixed(2)); // "0.29": the model is enough
console.log(full.terms.at(-1).name, full.terms.at(-1).p_value.toFixed(2)); // "Time:Temp" "0.10"

// Without the interaction, and what follows from it
const fit = fit_rsm(design, y, factors, ['Time', 'Temp', 'Time^2', 'Temp^2']);
const model = fit.terms.map((t) => t.name);
const b = fit.terms.map((t) => t.coefficient);
console.log(rsm_predict(b, factors, [0.4, 0.25], model)[0].toFixed(1)); // "80.2"
console.log(steepest_ascent(b, factors, 1, 1, model).steps[0].coded); // [1, 0.5177...]
```

**Output:**
```json
{
  "terms": [{ "name": "Intercept", "coefficient": 79.94, "std_error": 0.119, "t_statistic": 671.3, "p_value": 4e-18 },
            { "name": "Time:Temp", "coefficient": 0.25, "std_error": 0.133, "t_statistic": 1.88, "p_value": 0.103 }],
  "regression": { "sum_of_squares": 28.25, "df": 5, "f_statistic": 79.7, "p_value": 0.000005 },
  "residual_ss": 0.496, "residual_df": 7, "total_ss": 28.74,
  "r_squared": 0.983, "r_squared_adj": 0.970, "r_squared_pred": 0.918,
  "fitted": [76.3], "residuals": [0.2],
  "pure_error": { "sum_of_squares": 0.212, "df": 4 },
  "lack_of_fit": { "sum_of_squares": 0.284, "df": 3, "f_statistic": 1.79, "p_value": 0.289 }
}
```

The terms come in the order intercept, factors, squares, products (`["Intercept",
"A", "B", "A^2", "B^2", "A:B"]`), whatever the order of `model`; `"B:A"` is
`"A:B"`. A term is fitted as named: nothing adds `"A"` to a model that names only
`"A:B"`.

`r_squared_pred` predicts each run from a fit to the others: far below
`r_squared_adj`, the model follows the runs rather than the response. It is
`null` when a term rests on one run alone. `pure_error` needs some point run more
than once (told apart by every factor of `design`, with a term or not) and
`lack_of_fit` more distinct points than terms; `null` otherwise. With as many
terms as runs there is no error to test against, and the tests are `null`.

Errors: `unknown_option` for another name of a model, `unknown_effect` for a name
that is no term of the quadratic model, `aliased_effects` for a term named twice,
`empty_input` (`parameter: "model"`) for no terms, `over_specified_model` and
`singular_model` when the runs do not carry the model.

#### `rsm_predict(coefficients, factor_names, coded, model?) -> Float64Array`

Evaluate a fitted surface at coded factor levels. `coefficients`, `factor_names`
and `model` are those of `fit_rsm` (`terms`' `coefficient`, in order); `coded` is
a flat `n x factor_names.length` row-major array; the result is `n` predicted
responses, one per row. A single prediction is one row.

Batched rather than one point at a time on purpose: a contour or a grid search
evaluates thousands of points, and a scalar entry point invites a loop across
the WebAssembly boundary.

```js
// y = 10 + 2*x1 - 3*x2 - 1.5*x1^2 + 0.5*x2^2 + 4*x1*x2
rsm_predict([10, 2, -3, -1.5, 0.5, 4], ['x1', 'x2'], [0.5, -1])
// -> Float64Array [12.125]
```

Errors: `dimension_mismatch` when `coded.length` is not a multiple of the number
of factors (`parameter: "coded"`, `index` the short point) or when `coefficients`
does not hold one per term of `model` (`parameter: "coefficients"`),
`empty_input` for no `factor_names`.

#### `fit_mixture(design, responses, factor_names, model) -> MixtureFit`

Fit a mixture experiment: `design` holds the proportions of the components in
each run (at least 0, adding to 1), `model` is `"Linear"`, `"Quadratic"` or
`"SpecialCubic"`.

```js
import { simplex_lattice, fit_mixture, mixture_predict, optimize_desirability } from '@iyulab/u-doe';

const d = simplex_lattice(3, 2);
const y = [16.4, 10.5, 9.4, 16.9, 15.3, 11.7];
const fit = fit_mixture(d.data, y, d.factor_names, 'Quadratic');
console.log(fit.terms[3].name, fit.terms[3].coefficient); // "X1:X2", about 19

// The best blend on a grid of 10 % steps.
const grid = simplex_lattice(3, 10).data;
const predicted = mixture_predict(fit.terms.map((t) => t.coefficient), 3, 'Quadratic', grid.flat());
const best = optimize_desirability(
  [{ goal: 'Maximize', lower: 10, target: 20, s1: 1 }],
  predicted,
);
if (best.kind === 'best') console.log(grid[best.index], predicted[best.index]);
```

**Output:**
```json
{
  "terms": [{ "name": "A", "coefficient": 11.7, "std_error": 0.60, "t_statistic": null, "p_value": null },
            { "name": "A:B", "coefficient": 19.0, "std_error": 2.61, "t_statistic": 7.3, "p_value": 0.00005 }],
  "component_count": 3,
  "regression": { "sum_of_squares": 128.3, "df": 5, "f_statistic": 35.2, "p_value": 0.00001 },
  "residual_ss": 6.56, "residual_df": 9, "total_ss": 134.86,
  "r_squared": 0.951, "r_squared_adj": 0.924, "r_squared_pred": 0.864,
  "fitted": [11.7], "residuals": [-0.7],
  "pure_error": { "sum_of_squares": 6.56, "df": 9 },
  "lack_of_fit": null
}
```

The terms are the components, then the pairs, then (`"SpecialCubic"`) the
triples. A single component's coefficient is its response alone and has no
test. `pure_error` needs replicated runs and `lack_of_fit` more distinct
compositions than terms; `null` otherwise.

#### `mixture_predict(coefficients, component_count, model, compositions) -> Float64Array`

Evaluate a fitted mixture model. `compositions` is a flat
`n x component_count` row-major array of proportions; the result is `n`
predicted responses.

#### `steepest_ascent(coefficients, factor_names, n_steps, step_size, model?) -> AscentResult`

Compute the steepest ascent path from a fitted surface: `coefficients`,
`factor_names` and `model` as for `rsm_predict`. A factor without a linear term
stays at 0.

**Output:**
```json
{ "steps": [{ "coded": [0.5, 0.3], "step_number": 1 }] }
```

#### `desirability(specs, responses) -> DesirabilityResult`

Compute Derringer-Suich desirability for multiple responses.

**Input:** `specs`: `[{ "goal": "Maximize"|"Minimize"|"Target", "lower": 0, "target": 100, "s1": 1, "importance": 1 }]`, `responses`: `number[]` or `Float64Array`

Each goal takes the limits and exponents its curve has: `Maximize` — `lower`,
`target`, `s1`; `Minimize` — `target`, `upper`, `s1`; `Target` — `lower`,
`target`, `upper`, `s1` (left ramp), `s2` (right ramp). A field the goal does
not read is refused (`invalid_option`, with `parameter` and `index`) rather than
ignored, and a missing one is `malformed_input`.

`s1`/`s2` are curve-shape exponents (`s = 1` linear, `> 1` convex/stricter, `< 1` concave). `importance` (optional, default `1`) is the Derringer-Suich response weight rᵢ — it is **distinct from** the shape exponents: raise `importance` to make a response count more in the aggregate, not to reshape its curve.

**Output:**
```json
{ "individual": [0.8, 0.6], "overall": 0.69 }
```

`overall` is the importance-weighted geometric mean D = (∏ dᵢ^rᵢ)^(1/Σrᵢ); with all weights at the default `1` this is the plain geometric mean.

#### `optimize_desirability(specs, candidates) -> { kind: "best" | "infeasible", ... }`

Find the candidate setting with the highest overall desirability. `candidates`
is a flat `n x specs.length` row-major array -- one response vector per
candidate, each in specification order.

```js
// Yield to maximise over [0, 100]; the third candidate wins.
optimize_desirability(
  [{ goal: "Maximize", lower: 0, target: 100, s1: 1 }],
  Float64Array.from([10, 50, 90]),
)
// -> { kind: "best", index: 2, overall: 0.9, individual: [0.9] }

// The same candidates against a target none of them reaches.
optimize_desirability(
  [{ goal: "Maximize", lower: 200, target: 300, s1: 1 }],
  Float64Array.from([10, 50, 90]),
)
// -> { kind: "infeasible", unreachable: [0] }
```

**An overall desirability of 0 is not an optimum.** D is a weighted geometric
mean, so a single response that misses its limits at every candidate makes every
candidate score exactly 0; a loop keeping the maximum then returns whichever
candidate it scored first -- a setting that satisfies no specification,
presented as the recommended one. The two result shapes make that
unrepresentable.

`unreachable` names the responses that score 0 at every candidate. It is **empty
when each response is met somewhere but never all at once**, which is what tells
a user to relax the trade-off rather than move a limit. A specification with
importance 0 is left out of D and is never listed.

Ties go to the first strictly best candidate. Errors: everything `desirability`
throws, plus `empty_input` (`parameter: "candidates"`) for no candidates, `dimension_mismatch`
(`parameter: "candidates"`, `index` the short candidate) when
`candidates.length` is not a multiple of `specs.length`, and
`value_not_finite` (`parameter: "candidates"`, `index`) for a response that is
not finite.

#### `two_level_factorial_power(k, p, n_replicates, effect_size, sigma, alpha, model_terms?) -> PowerResult`

Power of the two-sided t test of one effect in a 2^(k-p) factorial design, with what it was
made from: `{ power, runs, model_terms, error_df }` — `power` in [0, 1], `runs = n_replicates ·
2^(k-p)`, and the model's term count and error degrees of freedom as resolved
(`error_df = runs − 1 − model_terms`).
It is computed from the noncentral t distribution with the fitted model's error degrees of
freedom — the calculation standard DOE references and packages use. `model_terms` is the
model's number of terms besides the mean, or a name for it: `"main_effects"` (the `k` main
effects), `"two_factor"` (main effects and two-factor interactions) or `"full"` (every effect the
fraction can estimate, `2^(k-p) − 1` terms). A name asking for more terms than the fraction can
estimate is capped at that number — a resolution III fraction aliases its interactions — and
the returned `model_terms` is the capped one. Omit it (or pass `null`) for the full model.
Rust: `two_level_factorial_analysis` (the `f64` `two_level_factorial_power` is its `power`) and
`model_terms(k, p, model)`.

```js
two_level_factorial_power(3, 0, 2, 2.0, 1.5, 0.05)
// { power: 0.648, runs: 16, model_terms: 7, error_df: 8 }
two_level_factorial_power(3, 0, 1, 2.0, 1.5, 0.05, 3)
// { power: 0.306, runs: 8, model_terms: 3, error_df: 4 }  (main effects)
two_level_factorial_power(3, 0, 1, 2.0, 1.5, 0.05, "main_effects")   // the same
two_level_factorial_power(3, 0, 1, 2.0, 1.5, 0.05)     // throws no_error_degrees_of_freedom
```

Throws `parameter_out_of_range` (`k = 0`, `p >= k`, no replicates, `model_terms` outside
`1..=2^(k-p) − 1`, a non-positive effect or σ, `alpha` outside (0, 1)), `unknown_option`
(`model_terms` a name other than the three, with the names it knows), `malformed_input`
(`model_terms` neither a number nor a name), `value_not_finite`
(a NaN or ±Infinity effect, σ or `alpha`), or `no_error_degrees_of_freedom` when the model uses every degree of freedom — an
unreplicated full model, where no effect can be tested. Until 0.15.0 this function used a
normal approximation, which ignores the error degrees of freedom and overstates power most
for small designs (0.760 instead of 0.648 in the first example).

## npm (WebAssembly)

```bash
npm install @iyulab/u-doe
```

The package resolves per environment via a conditional `exports` map:

| Environment | Entry |
|---|---|
| Bundlers (webpack, Vite, …) | ESM + WebAssembly ESM-integration (`default` condition) |
| Node.js — `require()`, ESM `import`, CJS TS runners (`tsx`, `ts-node`) | CJS glue loading the wasm from the filesystem (`node` condition) — no loader hooks or flags |

A browser **without** a bundler is not supported: the package loads its `.wasm`
file with an ES module import, which browsers refuse (`application/wasm` is not a
module script type), so `<script type="module">` from a CDN fails, and CDN
re-bundling services fail on the same import. Use a bundler or Node.

## Related

- [`u-analytics`](https://crates.io/crates/u-analytics) — SPC, process capability, statistical analysis
- [`u-numflow`](https://crates.io/crates/u-numflow) — Math primitives (used internally)
