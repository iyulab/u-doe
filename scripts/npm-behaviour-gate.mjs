// Binding behaviour gate: errors and absent values as a JS caller sees them.
//
// An import-only smoke test proves the package loads, not that any binding
// answers with the documented shape. The host-target tests never build a JS
// `Error` and serialize with serde_json, so what is only observable against
// the built package is whether a refusal arrives as an `Error` carrying
// `code` and its fields, and an absent value as `null` rather than
// `undefined` or `NaN`.
//
//   PKG_NAME=<package-name> node scripts/npm-behaviour-gate.mjs
//
// Run it from a directory where the package is installed -- the publish
// workflow's smoke directory, or any directory with a local build under
// node_modules. The package is resolved from the working directory, not from
// this file. The publish workflow runs it after the README examples and before
// `npm publish`; keeping the assertions in a file rather than in the workflow
// means the same checks can run against a local build before the push that
// publishes, so an assertion the engine no longer satisfies is found there.

import { createRequire } from 'node:module'
import { join } from 'node:path'
import { pathToFileURL } from 'node:url'

const pkg = process.env.PKG_NAME
if (!pkg) {
  console.error('usage: PKG_NAME=<package-name> node npm-behaviour-gate.mjs')
  process.exit(2)
}
const requireFromCwd = createRequire(join(process.cwd(), 'noop.js'))
const m = await import(pathToFileURL(requireFromCwd.resolve(pkg)).href)
let checks = 0
const ok = (c, msg) => { checks++; if (!c) throw new Error(msg) }
const refusal = (f) => { try { f() } catch (e) { return e } return null }

// A refusal is an Error with a stable code and the values behind it.
const pb = m.plackett_burman(7)
let e = refusal(() => m.fit_least_squares(pb.data.slice(1), [1, 2, 3, 4, 5, 6, 7], pb.factor_names, pb.factor_names))
ok(e instanceof Error, 'a refusal must be an Error')
ok(e.code === 'over_specified_model' && e.terms === 7 && e.runs === 7, `code=${e.code} terms=${e.terms} runs=${e.runs}`)
ok(typeof e.message === 'string' && e.message.includes('degrees of freedom'), `message=${e.message}`)

const f3 = m.full_factorial(3)
e = refusal(() => m.fit_least_squares(f3.data.filter((r) => r[2] > 0), [1, 2, 3, 5], f3.factor_names, f3.factor_names))
ok(e.code === 'aliased_effects' && e.first === 'C' && e.second === 'I', `code=${e.code} first=${e.first} second=${e.second}`)

// Centre points in a second session: curvature apart from the session shift when
// the session repeats some corners, refused by name when it does not.
const cr = [[-1, -1], [1, -1], [-1, 1], [1, 1]]
const ext = [...cr, ...cr, [0, 0], [0, 0], [0, 0], cr[0], cr[3]]
const extY = [45.31, 50.72, 49.18, 54.83, 44.87, 51.14, 49.26, 54.71, 58.35, 57.92, 58.11, 49.02, 58.97]
const extB = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1]
// an exact fit has no error to test against: rounding error is not one
for (const fn of ['fit_least_squares', 'doe_anova']) {
  const exact = m[fn](f3.data, f3.data.map(([a, b, c]) => 0.31 + 0.07 * a + 0.023 * b - 0.011 * c + 0.013 * a * b), f3.factor_names, ['A', 'B', 'C', 'A:B', 'A:C', 'B:C'])
  ok(exact.residual_ss === 0 && exact.residual_df === 1, `${fn} exact fit: residual_ss ${exact.residual_ss}`)
  ok((exact.terms ?? exact.effects).every((t) => t.f_statistic === null && t.p_value === null), `${fn} exact fit: F and p must be null`)
}
const ef = m.fit_least_squares(ext, extY, ['A', 'B'], ['A', 'B', 'A:B'], extB)
ok(Math.abs(ef.curvature.sum_of_squares - 17.19321811594203) < 1e-9 && ef.pure_error.df === 6, `curvature=${JSON.stringify(ef.curvature)}`)
e = refusal(() => m.fit_least_squares(ext.slice(0, 11), extY.slice(0, 11), ['A', 'B'], ['A', 'B'], extB.slice(0, 11)))
ok(e.code === 'aliased_effects' && e.first === 'curvature' && e.second === 'Block', `code=${e.code} first=${e.first} second=${e.second}`)

// Blocks: generate, randomize within blocks, analyse; a confounded effect is
// refused naming the block, and an absent block term is null.
const bl = m.blocked_factorial(3, 2)
ok(JSON.stringify(bl.confounded) === '["A:B:C"]' && bl.blocks.length === 8, `blocked_factorial: ${JSON.stringify(bl.confounded)}`)
const plan = m.randomize_runs(bl.data, bl.factor_names, 5, bl.blocks)
ok(plan.blocks.slice(0, 4).every((b) => b === plan.blocks[0]) && plan.blocks.slice(4).every((b) => b !== plan.blocks[0]),
  `randomize_runs keeps blocks together: ${plan.blocks}`)
ok(m.randomize_runs(bl.data, bl.factor_names, 5).blocks === null, 'randomize_runs without blocks: blocks must be null')
const by = plan.data.map((r, i) => 10 + r[0] + 2 * plan.blocks[i])
ok(m.doe_anova(plan.data, by, plan.factor_names, ['A'], plan.blocks).blocks.df === 1, 'doe_anova blocks.df')
ok(m.doe_anova(plan.data, by, plan.factor_names, ['A']).blocks === null, 'doe_anova without blocks: blocks must be null')
e = refusal(() => m.doe_anova(bl.data, by, bl.factor_names, ['A:B:C'], bl.blocks))
ok(e.code === 'aliased_effects' && e.first === 'A:B:C' && e.second === 'Block', `confounded: ${e.code} ${e.first}/${e.second}`)
e = refusal(() => m.doe_anova(bl.data, by, bl.factor_names, ['A'], [0, 1, 0, 1, 0, 1, 0, 1.5]))
ok(e.code === 'malformed_input' && e.parameter === 'blocks' && e.index === 7, `fractional block: ${e.code} ${e.parameter}@${e.index}`)
e = refusal(() => m.blocked_factorial(2, 4))
ok(e.code === 'unsupported_blocking' && JSON.stringify(e.supported) === JSON.stringify(m.standard_blockings().map((t) => [t.k, t.n_blocks])),
  'unsupported_blocking must list the table standard_blockings() returns')

e = refusal(() => m.fractional_factorial(4, 2))
const table = m.standard_fractions()
ok(e.code === 'unsupported_fraction' && JSON.stringify(e.supported) === JSON.stringify(table.map((t) => [t.k, t.p])),
  'unsupported_fraction must list the table standard_fractions() returns')

e = refusal(() => m.desirability([{ goal: 'Maximize', lower: 0, target: 10, s1: 1 },
  { goal: 'Target', lower: 10, target: 5, upper: 0, s1: 1, s2: 1 }], [5, 5]))
ok(e.code === 'invalid_desirability_limits' && e.index === 1 && e.goal === 'Target', `code=${e.code} index=${e.index}`)
// Each goal takes the fields its curve has: one it does not read is refused, not ignored.
e = refusal(() => m.desirability([{ goal: 'Maximize', lower: 0, target: 10, s1: 1, s2: 3 }], [5]))
ok(e.code === 'invalid_option' && e.parameter === 's2' && e.index === 0, `unread s2: ${e.code} ${e.parameter}@${e.index}`)
e = refusal(() => m.desirability([{ goal: 'Minimize', target: 0, s1: 1 }], [5]))
ok(e.code === 'malformed_input' && e.parameter === 'upper' && e.index === 0, `missing upper: ${e.code} ${e.parameter}@${e.index}`)

e = refusal(() => m.two_level_factorial_power(3, 0, 2, 1, 1, 2))
ok(e.code === 'parameter_out_of_range' && e.parameter === 'alpha' && e.exclusive_min === 0 && e.exclusive_max === 1 && e.got === 2,
  `code=${e.code} parameter=${e.parameter} exclusive_min=${e.exclusive_min} exclusive_max=${e.exclusive_max} got=${e.got}`)

// Power is the noncentral t test with the model's error df (0.648 here;
// the normal approximation said 0.760), and an unreplicated full model
// has no error df to test against.
const pw = m.two_level_factorial_power(3, 0, 2, 2.0, 1.5, 0.05)
ok(Math.abs(pw.power - 0.6480) < 1e-3, `two_level_factorial_power 2^3 x 2 = ${pw.power}, want 0.648`)
ok(pw.runs === 16 && pw.model_terms === 7 && pw.error_df === 8,
  `the quantities behind the power: runs=${pw.runs} model_terms=${pw.model_terms} error_df=${pw.error_df}`)
e = refusal(() => m.two_level_factorial_power(3, 0, 1, 2.0, 1.5, 0.05))
ok(e.code === 'no_error_degrees_of_freedom' && e.terms === 7 && e.runs === 8, `code=${e.code}`)
// A model by name resolves to its term count, capped at what the fraction estimates.
const main = m.two_level_factorial_power(3, 0, 1, 2.0, 1.5, 0.05, 'main_effects')
ok(main.model_terms === 3 && main.error_df === 4 && Math.abs(main.power - m.two_level_factorial_power(3, 0, 1, 2.0, 1.5, 0.05, 3).power) < 1e-12,
  `main_effects: model_terms=${main.model_terms} error_df=${main.error_df}`)
const capped = m.two_level_factorial_power(5, 2, 4, 2.0, 1.5, 0.05, 'two_factor')
ok(capped.model_terms === 7, `two_factor on 2^(5-2) is capped at the 7 estimable effects, got ${capped.model_terms}`)
e = refusal(() => m.two_level_factorial_power(3, 0, 2, 2.0, 1.5, 0.05, 'quadratic'))
ok(e.code === 'unknown_option' && e.parameter === 'model_terms' && e.got === 'quadratic' && Array.isArray(e.expected),
  `unknown model name: ${e.code} ${e.parameter}`)

// A response-surface design says which block each run belongs to.
const cc = m.ccd(2, 'FaceCentered', 3)
const count = (d, t) => d.point_types.filter(x => x === t).length
ok(cc.point_types.length === cc.run_count && count(cc, 'factorial') === 4 && count(cc, 'axial') === 4 && count(cc, 'center') === 3,
  `ccd point_types: ${cc.point_types.join(',')}`)
const bb = m.box_behnken(3, 3)
ok(count(bb, 'edge') === 12 && count(bb, 'center') === 3, `box_behnken point_types: ${bb.point_types.join(',')}`)

// Inputs that once trapped the module are refused like any other.
e = refusal(() => m.fit_rsm([], [], []))
ok(e instanceof Error && e.code === 'empty_input' && e.parameter === 'design', `fit_rsm([]): ${e.code} ${e.parameter}`)
ok(typeof m.full_factorial(2).run_count === 'number', 'the module must still answer after a refusal')

// Too few values is the shared reason, at the element that falls short.
e = refusal(() => m.signal_to_noise([[1, 2], [3]], 'NominalIsBest'))
ok(e.code === 'insufficient_data' && e.parameter === 'responses' && e.index === 1 && e.min === 2 && e.got === 1,
  `signal_to_noise short run: ${e.code} ${e.parameter}@${e.index} min=${e.min} got=${e.got}`)

// A fitted surface can be evaluated, and says what its coefficients are.
// The oracle is worked by hand: k=2, coded (0.5, -1),
// row [1, 0.5, -1, 0.25, 1, -0.5] . [10, 2, -3, -1.5, 0.5, 4] = 12.125
const rsmC = [10, 2, -3, -1.5, 0.5, 4]
const p1 = m.rsm_predict(rsmC, ['A', 'B'], Float64Array.from([0.5, -1]))
ok(p1.length === 1 && Math.abs(p1[0] - 12.125) < 1e-12, `rsm_predict: ${p1}`)
const pN = m.rsm_predict(rsmC, ['A', 'B'], Float64Array.from([0.5, -1, 0, 0, 1, 1]))
ok(pN.length === 3 && Math.abs(pN[1] - 10) < 1e-12, `rsm_predict batched: ${pN}`)
e = refusal(() => m.rsm_predict(rsmC, ['A', 'B'], Float64Array.from([0.5])))
ok(e.code === 'dimension_mismatch' && e.parameter === 'coded' && e.index === 0 && e.expected === 2 && e.got === 1,
   `ragged coded: ${e.code} ${e.parameter} ${e.index}`)
e = refusal(() => m.rsm_predict([1, 2, 3], ['A', 'B'], Float64Array.from([0, 0])))
ok(e.code === 'dimension_mismatch' && e.parameter === 'coefficients' && e.expected === 6 && e.got === 3,
   `wrong coefficient count: ${e.code} ${e.parameter}`)

// A fitted surface is tested, and can be fitted again without some terms --
// whose names say what the coefficients are to the functions that take them.
const sA = 1.414
const surface = [[-1, -1], [-1, 1], [1, -1], [1, 1], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0], [sA, 0], [-sA, 0], [0, sA], [0, -sA]]
const yields = [76.5, 77, 78, 79.5, 79.9, 80.3, 80, 79.7, 79.8, 78.4, 75.6, 78.5, 77]
const full = m.fit_rsm(surface, yields, ['A', 'B'])
ok(full.terms.map(t => t.name).join() === 'Intercept,A,B,A^2,B^2,A:B' && Math.abs(full.terms[5].p_value - 0.10251919) < 1e-7,
  `fit_rsm terms: ${JSON.stringify(full.terms[5])}`)
ok(full.residual_df === 7 && full.pure_error.df === 4 && full.lack_of_fit.df === 3 && Math.abs(full.r_squared_pred - 0.91812075) < 1e-7,
  `fit_rsm tests: ${full.r_squared_pred}`)
const kept = m.fit_rsm(surface, yields, ['A', 'B'], ['B^2', 'A', 'B', 'A^2'])
const keptNames = kept.terms.map(t => t.name)
ok(keptNames.join() === 'Intercept,A,B,A^2,B^2', `fit_rsm with chosen terms: ${keptNames}`)
const keptC = kept.terms.map(t => t.coefficient)
const again = m.rsm_predict(keptC, ['A', 'B'], surface.flat(), keptNames)
ok(again.length === 13 && again.every((v, i) => Math.abs(v - kept.fitted[i]) < 1e-9), 'rsm_predict repeats the fitted values')
ok(m.steepest_ascent(keptC, ['A', 'B'], 2, 0.5, keptNames).steps[1].coded[0] === 1, 'steepest_ascent takes the chosen terms')
ok(m.fit_rsm([[-1], [0], [1], [1]], [1, 2, 3, 4], ['A'], 'Linear').terms.length === 2, 'fit_rsm Linear')
// An array is not read as an object whose fields come in order.
e = refusal(() => m.desirability([['Maximize', 0, 1, 1]], [0.5]))
ok(e instanceof Error && e.code === 'malformed_input' && e.parameter === 'specs' && e.index === 0, `an array as a spec: ${e && e.code} ${e && e.parameter}@${e && e.index}`)
e = refusal(() => m.fit_rsm(surface, yields, ['A', 'B'], 'Cubic'))
ok(e.code === 'unknown_option' && e.parameter === 'model' && e.expected.length === 3, `unknown model: ${e.code} ${e.parameter}`)
e = refusal(() => m.fit_rsm(surface, yields, ['A', 'B'], ['A', 'A^3']))
ok(e.code === 'unknown_effect' && e.effect === 'A^3', `unknown term: ${e.code} ${e.effect}`)
e = refusal(() => m.fit_rsm(surface, yields, ['A', 'B'], ['A', 3]))
ok(e.code === 'malformed_input' && e.parameter === 'model' && e.index === 1, `model with a number: ${e.code} ${e.parameter}@${e.index}`)

// A mixture has its own polynomial: the published yarn analysis (Cornell 2002).
const yarn = [[[1, 0, 0], 11.0, 12.4], [[0.5, 0.5, 0], 15.0, 14.8, 16.1], [[0, 1, 0], 8.8, 10.0],
  [[0, 0.5, 0.5], 10.0, 9.7, 11.8], [[0, 0, 1], 16.8, 16.0], [[0.5, 0, 0.5], 17.7, 16.4, 16.6]]
const blends = yarn.flatMap(([x, ...ys]) => ys.map(() => x))
const stretch = yarn.flatMap(([, ...ys]) => ys)
const mix = m.fit_mixture(blends, stretch, ['A', 'B', 'C'], 'Quadratic')
ok(mix.terms.map((t) => t.name).join() === 'A,B,C,A:B,A:C,B:C', `mixture terms: ${mix.terms.map((t) => t.name)}`)
ok(mix.terms.every((t, i) => Math.abs(t.coefficient - [11.7, 9.4, 16.4, 19, 11.4, -9.6][i]) < 1e-9), 'mixture coefficients')
ok(mix.terms[0].p_value === null && mix.terms[3].p_value < 0.001, 'only blending terms are tested')
ok(mix.lack_of_fit === null && mix.pure_error.df === 9 && mix.regression.df === 5, 'mixture tests')
ok(m.fit_mixture(blends, stretch, ['A', 'B', 'C'], 'Linear').lack_of_fit.p_value < 0.001, 'the linear blend lacks fit')
const mp = m.mixture_predict(mix.terms.map((t) => t.coefficient), 3, 'Quadratic', [1, 0, 0, 0.5, 0.5, 0])
ok(mp.length === 2 && Math.abs(mp[0] - 11.7) < 1e-9 && Math.abs(mp[1] - 15.3) < 1e-9, `mixture_predict: ${mp}`)
e = refusal(() => m.fit_mixture([[60, 40], [40, 60]], [1, 2], ['A', 'B'], 'Linear'))
ok(e.code === 'not_a_composition' && e.parameter === 'design' && e.index === 0 && e.total === 100, `percentages: ${e.code} ${e.total}`)
e = refusal(() => m.fit_mixture(blends, stretch, ['A', 'B', 'C'], 'Cubic'))
ok(e.code === 'unknown_option' && e.parameter === 'model' && e.expected.length === 3, `model name: ${e.code}`)
e = refusal(() => m.mixture_predict([1, 2], 2, 'Linear', [1, 0, 1]))
ok(e.code === 'dimension_mismatch' && e.parameter === 'compositions' && e.index === 1, `short row: ${e.code}@${e.index}`)

// A search that cannot report a 0 as an optimum.
const maxSpec = (lower, target) => [{ goal: 'Maximize', lower, target, s1: 1 }]
let opt = m.optimize_desirability(maxSpec(0, 100), Float64Array.from([10, 50, 90]))
ok(opt.kind === 'best' && opt.index === 2 && Math.abs(opt.overall - 0.9) < 1e-12, `optimum: ${JSON.stringify(opt)}`)
opt = m.optimize_desirability(maxSpec(200, 300), Float64Array.from([10, 50, 90]))
ok(opt.kind === 'infeasible' && JSON.stringify(opt.unreachable) === '[0]', `infeasible: ${JSON.stringify(opt)}`)
e = refusal(() => m.optimize_desirability(maxSpec(0, 100), Float64Array.from([10, NaN])))
ok(e.code === 'value_not_finite' && e.index === 1, `a NaN is not a score: ${e.code}@${e.index}`)
// A number array is read as sent: null is refused at its index, not
// scored as 0 by the glue's typed-array copy.
e = refusal(() => m.optimize_desirability(maxSpec(0, 100), [10, null]))
ok(e.code === 'malformed_input' && e.index === 1 && e.parameter === 'candidates', `null candidate: ${e.code}@${e.index}`)

// An absent value is null, with its key present.
const f2 = m.full_factorial(2)
const sat = m.doe_anova(f2.data, [1, 2, 3, 5], f2.factor_names, ['A', 'B', 'A:B'])
ok('curvature' in sat && sat.curvature === null, 'curvature must be null')
ok(sat.effects.every((r) => r.f_statistic === null && r.p_value === null), 'a saturated F and p must be null, not NaN')
const fx = m.estimate_effects(f2.data, [1, 2, 3, 5], f2.factor_names, 1)
ok('lenth' in fx && fx.lenth === null, 'lenth must be null with two contrasts')

console.log(`binding behaviour gate: ok (${checks} checks)`)
