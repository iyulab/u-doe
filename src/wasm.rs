//! WASM bindings for u-doe.
//!
//! Exposes DOE design generation and analysis functions to JavaScript/TypeScript
//! via `wasm-bindgen`. Only enabled when the `wasm` feature is active.
//!
//! # Feature
//!
//! Only compiled when the `wasm` feature is enabled:
//! ```toml
//! [dependencies]
//! u-doe = { version = "...", features = ["wasm"] }
//! ```

use std::ops::Bound;

use serde::Serialize;
use serde_json::json;
use wasm_bindgen::prelude::*;

use crate::error::DoeError;
use crate::objects_only::ObjectsOnly;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// The reasons this binding refuses with besides the crate's own
/// ([`DoeError`]): ones about the shape of a JavaScript argument.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum WireCode {
    MalformedInput,
    ValueNotFinite,
    UnknownOption,
    /// A setting the request's other choices do not read.
    InvalidOption,
    /// The package failed, not the input.
    Internal,
}

impl WireCode {
    const ALL: [WireCode; 5] = [
        WireCode::MalformedInput,
        WireCode::ValueNotFinite,
        WireCode::UnknownOption,
        WireCode::InvalidOption,
        WireCode::Internal,
    ];

    fn name(self) -> &'static str {
        match self {
            WireCode::MalformedInput => "malformed_input",
            WireCode::ValueNotFinite => "value_not_finite",
            WireCode::UnknownOption => "unknown_option",
            WireCode::InvalidOption => "invalid_option",
            WireCode::Internal => "internal",
        }
    }

    /// The fields a refusal with this code can carry besides `code`.
    fn fields(self) -> &'static [&'static str] {
        match self {
            WireCode::MalformedInput | WireCode::ValueNotFinite => &["parameter", "index"],
            WireCode::UnknownOption => &["parameter", "got", "expected"],
            WireCode::InvalidOption => &["parameter", "index"],
            WireCode::Internal => &[],
        }
    }
}

/// A refusal reason: the `code` an `Error` carries and the fields that can
/// stand beside it.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
struct RefusalCode {
    code: String,
    fields: Vec<String>,
}

/// A violation a checker reports. This package has no checker; the type is
/// here so every engine's [`Codes`] has one shape.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
struct ViolationCode {
    code: String,
    fields: Vec<String>,
    checkers: Vec<String>,
}

/// What this package can answer with besides a result: every refusal
/// `code`, and no violations -- it has no checker.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
struct Codes {
    refusals: Vec<RefusalCode>,
    violations: Vec<ViolationCode>,
}

/// The vocabulary: each [`DoeError`] as the binding throws it (read off one
/// of each, through the same conversion a refusal takes) and the binding's
/// own [`WireCode`]s. A code from both lists once, with the fields of both.
fn code_catalog() -> Codes {
    let mut refusals: Vec<RefusalCode> = Vec::new();
    let mut add =
        |code: &str, fields: Vec<String>| match refusals.iter_mut().find(|r| r.code == code) {
            Some(known) => {
                for f in fields {
                    if !known.fields.contains(&f) {
                        known.fields.push(f);
                    }
                }
            }
            None => refusals.push(RefusalCode {
                code: code.to_string(),
                fields,
            }),
        };
    for e in DoeError::examples() {
        let wire = WireError::from(e);
        let object = wire.fields.as_object().expect("a refusal is an object");
        let code = object["code"].as_str().expect("every refusal has a code");
        add(
            code,
            object.keys().filter(|k| *k != "code").cloned().collect(),
        );
    }
    for c in WireCode::ALL {
        add(c.name(), c.fields().iter().map(|f| f.to_string()).collect());
    }
    Codes {
        refusals,
        violations: vec![],
    }
}

/// Every refusal `code` the functions of this package throw, with the fields
/// that can come with it: `{ refusals: [{ code, fields }], violations: [] }`.
///
/// It is read off the crate's refusal type and the binding's own reasons, so
/// a caller that translates codes can check its list against the package's.
#[wasm_bindgen(unchecked_return_type = "Codes")]
pub fn codes() -> Result<JsValue, JsValue> {
    serde_wasm_bindgen::to_value(&code_catalog())
        .map_err(|e| js_err(WireError::internal(e.to_string())))
}

/// A refusal on its way to JavaScript: the text for `Error.message`, and the
/// fields -- `code` first among them -- copied onto the `Error`.
#[derive(Debug)]
struct WireError {
    message: String,
    fields: serde_json::Value,
}

impl From<DoeError> for WireError {
    fn from(e: DoeError) -> Self {
        // `DoeError` serializes as `{ code, ...fields }` (see its docs). A
        // variant that does not carry the argument it is about gets it here, so
        // every refusal about one argument says which one.
        let mut fields = serde_json::to_value(&e).expect("DoeError serializes to JSON");
        if let DoeError::InvalidDesirabilityLimits { .. } = &e {
            if fields.get("parameter").is_none() {
                fields["parameter"] = json!("specs");
            }
        }
        WireError {
            message: e.to_string(),
            fields,
        }
    }
}

impl WireError {
    /// An argument that is not the shape the function takes: a JSON string
    /// instead of a value, a wrong type, a missing or unknown key.
    fn malformed_input(parameter: &str, message: String) -> Self {
        WireError {
            message,
            fields: json!({ "code": WireCode::MalformedInput.name(), "parameter": parameter }),
        }
    }

    /// A desirability spec's field, refused at `parameter` and the spec's
    /// position: one its goal needs and lacks (`malformed_input`), or one its
    /// goal does not read (`invalid_option`).
    fn spec_field(code: WireCode, parameter: &str, index: usize, message: String) -> Self {
        WireError {
            message,
            fields: json!({ "code": code.name(), "parameter": parameter, "index": index }),
        }
    }

    /// The package failed, not the input: a result it could not hand back.
    fn internal(message: String) -> Self {
        WireError {
            message,
            fields: json!({ "code": WireCode::Internal.name() }),
        }
    }

    /// A NaN or ±Infinity where a finite number belongs.
    fn value_not_finite(found: &NonFinite) -> Self {
        let mut fields = found.fields();
        fields["code"] = json!(WireCode::ValueNotFinite.name());
        WireError {
            message: found.message(),
            fields,
        }
    }

    /// A string argument that names none of the options the function knows.
    fn unknown_option(parameter: &str, got: &str, expected: &[&str]) -> Self {
        WireError {
            message: format!(
                "unknown {parameter} '{got}'; expected {}",
                expected.join(", ")
            ),
            fields: json!({
                "code": WireCode::UnknownOption.name(),
                "parameter": parameter,
                "got": got,
                "expected": expected,
            }),
        }
    }
}

/// Every refusal crosses into JavaScript as an `Error` whose `message` is the
/// readable text and which carries `code` -- a stable reason -- and the values
/// behind it as further properties (`runs`, `terms`, `supported`, ...). A
/// program branches on `err.code` and reads the fields; `err.message` reads as
/// it always did.
fn js_err(error: impl Into<WireError>) -> JsValue {
    let error = error.into();
    let js = js_sys::Error::new(&error.message);
    // `json_compatible` turns the map into a plain object; the default would
    // produce a JavaScript `Map`, which `Object.assign` does not read.
    if let Ok(fields) = error
        .fields
        .serialize(&serde_wasm_bindgen::Serializer::json_compatible())
    {
        js_sys::Object::assign(&js, &fields.into());
    }
    js.into()
}

/// Serializes a response. An absent value (`None`) crosses as `null`, not as a
/// missing key: `null` is what this crate documents for `curvature`,
/// `pure_error`, `lenth` and `p_value`, and serde-wasm-bindgen's default of
/// leaving the key out made every such field `undefined` instead.
fn to_js<T: Serialize>(value: &T) -> Result<JsValue, JsValue> {
    value
        .serialize(&serde_wasm_bindgen::Serializer::new().serialize_missing_as_null(true))
        .map_err(|e| js_err(WireError::internal(e.to_string())))
}

/// A NaN or ±Infinity found in a JS argument, and where it sits.
///
/// JSON has no non-finite numbers, so on the way to the wire schema
/// `serde_json` turns one into `null` and the caller would be told a value has
/// the wrong type. [`find_non_finite`] looks before that happens, so the
/// refusal names the real reason and the place.
struct NonFinite {
    /// The argument's name, then `.key` and `[i]` steps down to the array or
    /// field that holds the number.
    parameter: String,
    /// The number's position, when it is an array element.
    index: Option<usize>,
    value: f64,
}

impl NonFinite {
    fn message(&self) -> String {
        let at = match self.index {
            Some(i) => format!("{}[{i}]", self.parameter),
            None => self.parameter.clone(),
        };
        let got = if self.value.is_nan() {
            "NaN"
        } else if self.value > 0.0 {
            "Infinity"
        } else {
            "-Infinity"
        };
        format!("{at}: expected a finite number, got {got}")
    }

    /// `parameter` and `index` (`null` when the number is not an array element).
    fn fields(&self) -> serde_json::Value {
        serde_json::json!({ "parameter": self.parameter, "index": self.index })
    }
}

/// The first NaN or ±Infinity in `value`, searching arrays, iterables and
/// plain objects. `allow_nan` lets NaN through for an input that reads it as a
/// missing value; it then arrives as `null`.
fn find_non_finite(value: &JsValue, parameter: &str, allow_nan: bool) -> Option<NonFinite> {
    let refused = |n: f64| !n.is_finite() && !(allow_nan && n.is_nan());
    let found = |index: Option<usize>, value: f64| NonFinite {
        parameter: parameter.to_string(),
        index,
        value,
    };
    if let Some(n) = value.as_f64() {
        return refused(n).then(|| found(None, n));
    }
    if !value.is_object() {
        return None;
    }
    if let Ok(Some(items)) = js_sys::try_iter(value) {
        for (i, item) in items.enumerate() {
            // An iterator that throws is left for serde to report.
            let item = item.ok()?;
            match item.as_f64() {
                Some(n) if refused(n) => return Some(found(Some(i), n)),
                Some(_) => {}
                None => {
                    let inner = find_non_finite(&item, &format!("{parameter}[{i}]"), allow_nan);
                    if inner.is_some() {
                        return inner;
                    }
                }
            }
        }
        return None;
    }
    let object: &js_sys::Object = wasm_bindgen::JsCast::unchecked_ref(value);
    for entry in js_sys::Object::entries(object).iter() {
        let pair: js_sys::Array = wasm_bindgen::JsCast::unchecked_into(entry);
        let key = pair.get(0).as_string().unwrap_or_default();
        let inner = find_non_finite(&pair.get(1), &format!("{parameter}.{key}"), allow_nan);
        if inner.is_some() {
            return inner;
        }
    }
    None
}

/// Deserialize a native JS value, rejecting JSON strings with an actionable
/// message and prefixing the offending parameter name to any serde error.
///
/// Guards against the legacy JSON-string convention: passing
/// `JSON.stringify(...)` used to fail deep inside serde-wasm-bindgen with an
/// opaque `TypeError: Reflect.get called on non-object`.
fn from_js<T: serde::de::DeserializeOwned>(value: JsValue, param: &str) -> Result<T, JsValue> {
    if value.as_string().is_some() {
        return Err(js_err(WireError::malformed_input(
            param,
            format!(
                "{param}: expected a native JS array/object, got a string — \
                 pass the value directly, not JSON.stringify(...)"
            ),
        )));
    }
    if let Some(found) = find_non_finite(&value, param, false) {
        return Err(js_err(WireError::value_not_finite(&found)));
    }
    // serde-wasm-bindgen reads only a struct's declared fields from a JS
    // object, so `deny_unknown_fields` never sees extra keys. Round-trip
    // through serde_json::Value so the strict wire schema is enforced.
    let json: serde_json::Value = serde_wasm_bindgen::from_value(value)
        .map_err(|e| js_err(WireError::malformed_input(param, format!("{param}: {e}"))))?;
    from_json(json, param).map_err(js_err)
}

/// The half of [`from_js`] that enforces the wire schema, apart from the
/// `JsValue` (which cannot be built off `wasm32`) so tests walk the same path a
/// JS caller does. A refusal names where it stopped: see [`failure_site`].
fn from_json<T: serde::de::DeserializeOwned>(
    json: serde_json::Value,
    param: &str,
) -> Result<T, WireError> {
    serde_path_to_error::deserialize(ObjectsOnly(json)).map_err(|e| {
        let (parameter, index) = failure_site(param, e.path());
        let mut err =
            WireError::malformed_input(&parameter, format!("{param}: {}: {}", e.path(), e.inner()));
        if let Some(i) = index {
            err.fields["index"] = serde_json::json!(i);
        }
        err
    })
}

/// Where in the argument `param` a request stopped deserializing, as the
/// refusal reports it: the path from the argument (`design[1]`, `points[0].y`)
/// -- the name [`find_non_finite`] gives the same place -- and, when the
/// failure sits in an array, its position there -- the same `parameter` /
/// `index` a number array read element by element reports. Without it a
/// `null` three levels down was "invalid type: null, expected f64" with no
/// way to say which row (the gap `read_numbers` closed for bare arrays).
fn failure_site(param: &str, path: &serde_path_to_error::Path) -> (String, Option<usize>) {
    use serde_path_to_error::Segment;
    let segments: Vec<&Segment> = path.iter().collect();
    let index = segments.iter().rev().find_map(|s| match s {
        Segment::Seq { index } => Some(*index),
        _ => None,
    });
    // A trailing `[i]` is the index, not part of the name.
    let named = match segments.last() {
        Some(Segment::Seq { .. }) => &segments[..segments.len() - 1],
        _ => &segments[..],
    };
    let mut name = param.to_string();
    for segment in named {
        match segment {
            Segment::Seq { index } => name.push_str(&format!("[{index}]")),
            Segment::Map { key } | Segment::Enum { variant: key } => {
                name.push('.');
                name.push_str(key);
            }
            Segment::Unknown => name.push_str(".?"),
        }
    }
    (name, index)
}

/// One element of a JS number array, as found.
#[derive(Debug, Clone, PartialEq)]
enum Element {
    Number(f64),
    /// Anything else, by its JS type name (`"null"`, `"string"`, …).
    Other(String),
}

/// The values of a number array, refusing the first element that is not a
/// finite number at its index. Kept apart from the `JsValue` walk so it runs
/// off `wasm32`.
fn numbers_from(
    parameter: &str,
    elements: impl IntoIterator<Item = Element>,
) -> Result<Vec<f64>, WireError> {
    let mut out = Vec::new();
    for (i, element) in elements.into_iter().enumerate() {
        match element {
            Element::Number(x) if x.is_finite() => out.push(x),
            Element::Number(value) => {
                return Err(WireError::value_not_finite(&NonFinite {
                    parameter: parameter.to_string(),
                    index: Some(i),
                    value,
                }))
            }
            Element::Other(kind) => {
                return Err(WireError {
                    message: format!("{parameter}[{i}]: expected a number, got {kind}"),
                    fields: json!({ "code": WireCode::MalformedInput.name(), "parameter": parameter, "index": i }),
                })
            }
        }
    }
    Ok(out)
}

/// Reads a `number[]` or `Float64Array` argument as sent.
///
/// A `&[f64]` parameter would let the generated glue copy a plain array into a
/// typed array first, so `null` would arrive as 0 and a string as NaN -- and
/// the call would answer a question the caller never asked.
fn read_numbers(value: &JsValue, parameter: &str) -> Result<Vec<f64>, JsValue> {
    use wasm_bindgen::JsCast;
    if let Some(typed) = value.dyn_ref::<js_sys::Float64Array>() {
        return numbers_from(parameter, typed.to_vec().into_iter().map(Element::Number))
            .map_err(js_err);
    }
    if !js_sys::Array::is_array(value) {
        return Err(js_err(WireError::malformed_input(
            parameter,
            format!("{parameter}: expected an array of numbers or a Float64Array"),
        )));
    }
    let array: &js_sys::Array = value.unchecked_ref();
    numbers_from(
        parameter,
        array.iter().map(|item| match item.as_f64() {
            Some(x) => Element::Number(x),
            None if item.is_null() => Element::Other("null".to_string()),
            None => Element::Other(item.js_typeof().as_string().unwrap_or_default()),
        }),
    )
    .map_err(js_err)
}

/// A count passed as a JS number. wasm-bindgen would convert it with ToInt32
/// -- 2.9 to 2, NaN to 0, -1 to 4294967295 -- and the call would run on a
/// value the caller never gave.
///
/// Whether the value is a whole number is a matter of its type, whether it is
/// in range a matter of its value: NaN or ±Infinity is `value_not_finite`, a
/// fraction `malformed_input`, and a whole number the count cannot be
/// `parameter_out_of_range`. `min` and `max` are the bounds the function
/// checks the count against (`0` and `None` when it checks none), so a
/// negative count -- which never reaches that check, the function taking a
/// `usize` -- is refused with the same bounds as one too small.
fn whole(
    value: f64,
    parameter: &'static str,
    min: usize,
    max: Option<usize>,
) -> Result<usize, WireError> {
    if !value.is_finite() {
        return Err(WireError::value_not_finite(&NonFinite {
            parameter: parameter.to_string(),
            index: None,
            value,
        }));
    }
    if value.fract() != 0.0 {
        return Err(WireError::malformed_input(
            parameter,
            format!("{parameter} must be a whole number, got {value}"),
        ));
    }
    // A `usize` is 32 bits on wasm32: a larger count is past the type's range.
    let cap = u32::MAX as usize;
    if value < 0.0 || value > cap as f64 {
        let max = if value < 0.0 { max } else { max.or(Some(cap)) };
        let high = max.map_or(Bound::Unbounded, |max| Bound::Included(max as f64));
        return Err(WireError::from(DoeError::out_of_range(
            parameter,
            (Bound::Included(min as f64), high),
            value,
        )));
    }
    Ok(value as usize)
}

// ---------------------------------------------------------------------------
// DTO types
// ---------------------------------------------------------------------------

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct DesignMatrixDto {
    data: Vec<Vec<f64>>,
    factor_names: Vec<String>,
    run_count: usize,
    factor_count: usize,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct RandomizedDesignDto {
    data: Vec<Vec<f64>>,
    factor_names: Vec<String>,
    run_order: Vec<usize>,
    run_count: usize,
    factor_count: usize,
    /// The block of each run, in the order to perform them; `null` when no
    /// `blocks` were given.
    blocks: Option<Vec<usize>>,
}

/// A 2^k factorial in blocks.
#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct BlockedDesignDto {
    data: Vec<Vec<f64>>,
    factor_names: Vec<String>,
    run_count: usize,
    factor_count: usize,
    /// The block of each run, `0..n_blocks`.
    blocks: Vec<usize>,
    n_blocks: usize,
    /// The interactions confounded with the blocks, factor names joined with
    /// `":"`.
    confounded: Vec<String>,
}

/// One `(k, n_blocks)` that `blocked_factorial` makes.
#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct BlockingDto {
    k: usize,
    n_blocks: usize,
}

impl From<crate::design::DesignMatrix> for DesignMatrixDto {
    fn from(d: crate::design::DesignMatrix) -> Self {
        let run_count = d.run_count();
        let factor_count = d.factor_count();
        DesignMatrixDto {
            data: d.data,
            factor_names: d.factor_names,
            run_count,
            factor_count,
        }
    }
}

/// A design with the block each run was built in.
#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct ClassifiedDesignDto {
    data: Vec<Vec<f64>>,
    factor_names: Vec<String>,
    run_count: usize,
    factor_count: usize,
    /// One per row of `data`: `"factorial"`, `"axial"` or `"center"` for a
    /// central composite design, `"edge"` or `"center"` for Box-Behnken.
    #[tsify(type = "(\"factorial\" | \"axial\" | \"center\" | \"edge\")[]")]
    #[cfg_attr(test, schemars(schema_with = "card_schema::point_types"))]
    point_types: Vec<String>,
}

impl From<crate::design::ClassifiedDesign> for ClassifiedDesignDto {
    fn from(d: crate::design::ClassifiedDesign) -> Self {
        let matrix = DesignMatrixDto::from(d.matrix);
        ClassifiedDesignDto {
            data: matrix.data,
            factor_names: matrix.factor_names,
            run_count: matrix.run_count,
            factor_count: matrix.factor_count,
            point_types: d
                .point_types
                .into_iter()
                .map(|t| t.name().to_string())
                .collect(),
        }
    }
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct FractionalInfoDto {
    k: usize,
    p: usize,
    resolution: String,
    defining_relation: String,
    generators: Vec<String>,
}

impl From<crate::design::factorial::FractionalInfo> for FractionalInfoDto {
    fn from(info: crate::design::factorial::FractionalInfo) -> Self {
        FractionalInfoDto {
            k: info.k,
            p: info.p,
            resolution: info.resolution.to_string(),
            defining_relation: info.defining_relation,
            generators: info.generators,
        }
    }
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct EffectRowDto {
    name: String,
    sum_of_squares: f64,
    df: usize,
    mean_square: f64,
    f_statistic: Option<f64>,
    p_value: Option<f64>,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct DoeAnovaResultDto {
    effects: Vec<EffectRowDto>,
    residual_ss: f64,
    residual_df: usize,
    total_ss: f64,
    r_squared: f64,
    r_squared_adj: f64,
    fitted: Vec<f64>,
    residuals: Vec<f64>,
    curvature: Option<CurvatureDto>,
    pure_error: Option<PureErrorDto>,
    blocks: Option<BlockTermDto>,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct LeastSquaresTermDto {
    name: String,
    coefficient: f64,
    effect: f64,
    std_error: Option<f64>,
    t_statistic: Option<f64>,
    sum_of_squares: f64,
    df: usize,
    mean_square: f64,
    f_statistic: Option<f64>,
    p_value: Option<f64>,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct LeastSquaresFitDto {
    intercept: f64,
    terms: Vec<LeastSquaresTermDto>,
    residual_ss: f64,
    residual_df: usize,
    total_ss: f64,
    r_squared: f64,
    r_squared_adj: f64,
    fitted: Vec<f64>,
    residuals: Vec<f64>,
    blocks: Option<BlockTermDto>,
    curvature: Option<CurvatureDto>,
    pure_error: Option<PureErrorDto>,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct CurvatureDto {
    sum_of_squares: f64,
    df: usize,
    f_statistic: Option<f64>,
    p_value: Option<f64>,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct PureErrorDto {
    sum_of_squares: f64,
    df: usize,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct BlockTermDto {
    sum_of_squares: f64,
    df: usize,
    mean_square: f64,
}

// ---------------------------------------------------------------------------
// Design generation
// ---------------------------------------------------------------------------

/// `ccd`'s `design_type` names.
const ALPHA_TYPES: [(&str, crate::design::ccd::AlphaType); 3] = [
    ("FaceCentered", crate::design::ccd::AlphaType::FaceCentered),
    ("Rotatable", crate::design::ccd::AlphaType::Rotatable),
    ("Inscribed", crate::design::ccd::AlphaType::Inscribed),
];

/// `signal_to_noise`'s `goal` names.
const SN_GOALS: [(&str, crate::analysis::taguchi_sn::SnGoal); 3] = [
    (
        "LargerIsBetter",
        crate::analysis::taguchi_sn::SnGoal::LargerIsBetter,
    ),
    (
        "SmallerIsBetter",
        crate::analysis::taguchi_sn::SnGoal::SmallerIsBetter,
    ),
    (
        "NominalIsBest",
        crate::analysis::taguchi_sn::SnGoal::NominalIsBest,
    ),
];

/// The names of `fit_rsm`'s, `rsm_predict`'s and `steepest_ascent`'s `model`;
/// the alternative to a name is a list of terms.
const RSM_MODELS: [(&str, crate::analysis::rsm::RsmModel); 3] = [
    ("Linear", crate::analysis::rsm::RsmModel::Linear),
    ("Interaction", crate::analysis::rsm::RsmModel::Interaction),
    ("Quadratic", crate::analysis::rsm::RsmModel::Quadratic),
];

/// `fit_mixture`'s and `mixture_predict`'s `model` names.
const MIXTURE_MODELS: [(&str, crate::analysis::mixture::MixtureModel); 3] = [
    ("Linear", crate::analysis::mixture::MixtureModel::Linear),
    (
        "Quadratic",
        crate::analysis::mixture::MixtureModel::Quadratic,
    ),
    (
        "SpecialCubic",
        crate::analysis::mixture::MixtureModel::SpecialCubic,
    ),
];

/// A desirability `goal` names.
const GOALS: [(&str, crate::optimization::desirability::GoalType); 3] = [
    (
        "Maximize",
        crate::optimization::desirability::GoalType::Maximize,
    ),
    (
        "Minimize",
        crate::optimization::desirability::GoalType::Minimize,
    ),
    (
        "Target",
        crate::optimization::desirability::GoalType::Target,
    ),
];

/// `two_level_factorial_power`'s named `model_terms`.
const POWER_MODELS: [(&str, crate::power::PowerModel); 3] = [
    ("main_effects", crate::power::PowerModel::MainEffects),
    ("two_factor", crate::power::PowerModel::TwoFactor),
    ("full", crate::power::PowerModel::Full),
];

/// The value `table` gives `name`, or `unknown_option` at `parameter` listing
/// the table's names -- the parser and its refusal read one list.
fn named<T: Clone>(parameter: &str, name: &str, table: &[(&str, T)]) -> Result<T, WireError> {
    table
        .iter()
        .find(|(n, _)| *n == name)
        .map(|(_, v)| v.clone())
        .ok_or_else(|| {
            let expected: Vec<&str> = table.iter().map(|(n, _)| *n).collect();
            WireError::unknown_option(parameter, name, &expected)
        })
}

/// Generate a 2^k full factorial design.
///
/// Returns `{ data: [[f64]], factor_names: [str], run_count: usize, factor_count: usize }`.
///
/// # Errors
/// Throws an `Error` carrying `code`: `parameter_out_of_range` (`parameter`
/// `"k"`, `min` 2, `max` 7) for any other `k`, negative included.
#[wasm_bindgen(unchecked_return_type = "DesignMatrixDto")]
pub fn full_factorial(k: f64) -> Result<JsValue, JsValue> {
    let k = whole(k, "k", 2, Some(7)).map_err(js_err)?;
    let design = crate::design::factorial::full_factorial(k).map_err(js_err)?;
    to_js(&DesignMatrixDto::from(design))
}

/// Put the runs of a design in a random order, the same for the same `seed`.
///
/// A generated design lists its runs in standard order; performing them in that
/// order would confound time-ordered disturbances (a drifting instrument, a
/// warming furnace) with the factors. `design` is the coded design matrix
/// (`data[run][factor]`), `factor_names` one name per factor, `seed` a whole
/// number from 0 to 4294967295.
///
/// Returns `{ data, factor_names, run_order, run_count, factor_count, blocks }`:
/// `data` is the design in the order to perform it, and `run_order[i]` is the
/// position in the standard-order design of the run performed `i`-th (0-based)
/// -- put a response recorded `i`-th at `run_order[i]` to analyse it against
/// the original design.
///
/// `blocks` (optional): the block of each run, a whole number (a batch, a
/// shift, a day -- `blocked_factorial`'s `blocks`). The runs of a block are
/// then kept together (restricted randomization): the blocks in a random
/// order, the runs of each in a random order within it. The result's `blocks`
/// is the block of each run in the order to perform them (`null` without).
///
/// # Errors
/// Throws an `Error` carrying `code`: `empty_input` (`parameter` `"design"`) for
/// a design with no runs, `dimension_mismatch` for a run that does not have one
/// entry per factor or a `blocks` that does not hold one block per run,
/// `parameter_out_of_range` for a `seed` that is negative or past 4294967295
/// (or a block, with `index`), `malformed_input` for a fractional one.
#[wasm_bindgen(unchecked_return_type = "RandomizedDesignDto")]
pub fn randomize_runs(
    #[wasm_bindgen(unchecked_param_type = "number[][]")] design: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] factor_names: JsValue,
    seed: f64,
    #[wasm_bindgen(unchecked_optional_param_type = "number[] | null")] blocks: Option<JsValue>,
) -> Result<JsValue, JsValue> {
    let data: Vec<Vec<f64>> = from_js(design, "design")?;
    let factor_names: Vec<String> = from_js(factor_names, "factor_names")?;
    let seed = whole(seed, "seed", 0, None).map_err(js_err)?;
    let blocks = read_blocks(blocks)?;
    if data.is_empty() {
        return Err(js_err(crate::error::DoeError::EmptyInput {
            parameter: "design",
        }));
    }
    let design = crate::design::DesignMatrix { data, factor_names };
    design.check_shape().map_err(js_err)?;
    let planned = match &blocks {
        Some(blocks) => design
            .randomized_in_blocks(blocks, seed as u64)
            .map_err(js_err)?,
        None => design.randomized(seed as u64),
    };
    let run_count = planned.design.run_count();
    let factor_count = planned.design.factor_count();
    let blocks = blocks.map(|b| planned.run_order.iter().map(|&i| b[i]).collect());
    to_js(&RandomizedDesignDto {
        data: planned.design.data,
        factor_names: planned.design.factor_names,
        run_order: planned.run_order,
        run_count,
        factor_count,
        blocks,
    })
}

/// A 2^k full factorial in `n_blocks` blocks, confounding the interactions of
/// the standard blocking arrangements (Montgomery, *Design and Analysis of
/// Experiments*, ch. 7): the highest-order interaction for two blocks, two
/// high-order interactions and their product for four -- no main effect and
/// no other interaction.
///
/// Returns `{ data, factor_names, run_count, factor_count, blocks, n_blocks,
/// confounded }`: the runs in standard order, the block of each (`0` to
/// `n_blocks - 1`), and the confounded interactions by name. Pass `blocks` on
/// to `randomize_runs` to order the runs, and to `doe_anova` to analyse them.
///
/// # Errors
/// Throws an `Error` carrying `code`: `parameter_out_of_range` (`parameter`
/// `"k"`, `min` 2, `max` 7) for any other `k`; `unsupported_blocking` (`k`,
/// `n_blocks`, `supported`) for a `(k, n_blocks)` that `standard_blockings()`
/// does not list.
#[wasm_bindgen(unchecked_return_type = "BlockedDesignDto")]
pub fn blocked_factorial(k: f64, n_blocks: f64) -> Result<JsValue, JsValue> {
    let k = whole(k, "k", 2, Some(7)).map_err(js_err)?;
    let n_blocks = whole(n_blocks, "n_blocks", 0, None).map_err(js_err)?;
    let blocked = crate::design::factorial::blocked_factorial(k, n_blocks).map_err(js_err)?;
    let confounded = blocked.confounded_names();
    let run_count = blocked.design.run_count();
    let factor_count = blocked.design.factor_count();
    to_js(&BlockedDesignDto {
        data: blocked.design.data,
        factor_names: blocked.design.factor_names,
        run_count,
        factor_count,
        blocks: blocked.blocks,
        n_blocks: blocked.n_blocks,
        confounded,
    })
}

/// Every `{ k, n_blocks }` `blocked_factorial` makes, ascending.
#[wasm_bindgen(unchecked_return_type = "BlockingDto[]")]
pub fn standard_blockings() -> Result<JsValue, JsValue> {
    let table: Vec<BlockingDto> = crate::design::factorial::standard_blockings()
        .into_iter()
        .map(|(k, n_blocks)| BlockingDto { k, n_blocks })
        .collect();
    to_js(&table)
}

/// Generate a Central Composite Design (CCD).
///
/// `design_type`: `"FaceCentered"` | `"Rotatable"` | `"Inscribed"`
///
/// `n_center`: number of center point replicates (≥ 1, default 3 if 0 is passed is rejected).
///
/// Returns `{ data, factor_names, run_count, factor_count, point_types }`;
/// `point_types` names the block of each row: `"factorial"`, `"axial"` or
/// `"center"`.
///
/// # Errors
/// Throws an `Error` carrying `code` if `k` is out of range (2..=6) or `n_center == 0`
/// (`parameter_out_of_range`),
/// or `design_type` is unrecognised.
#[wasm_bindgen(unchecked_return_type = "ClassifiedDesignDto")]
pub fn ccd(
    k: f64,
    #[wasm_bindgen(unchecked_param_type = "\"FaceCentered\" | \"Rotatable\" | \"Inscribed\"")]
    design_type: &str,
    n_center: f64,
) -> Result<JsValue, JsValue> {
    let k = whole(k, "k", 2, Some(6)).map_err(js_err)?;
    let n_center = whole(
        n_center,
        "n_center",
        1,
        Some(crate::design::MAX_CENTER_POINTS),
    )
    .map_err(js_err)?;
    let alpha_type = named("design_type", design_type, &ALPHA_TYPES).map_err(js_err)?;
    let design = crate::design::ccd::ccd_design(k, alpha_type, n_center).map_err(js_err)?;
    to_js(&ClassifiedDesignDto::from(design))
}

/// Generate a Box-Behnken Design (BBD).
///
/// Supported: k = 3, 4, or 5.
///
/// Returns `{ data, factor_names, run_count, factor_count, point_types }`;
/// `point_types` names the block of each row: `"edge"` or `"center"`.
///
/// # Errors
/// Throws an `Error` carrying `code` if `k` is not 3, 4, or 5, or `n_center == 0`.
#[wasm_bindgen(unchecked_return_type = "ClassifiedDesignDto")]
pub fn box_behnken(k: f64, n_center: f64) -> Result<JsValue, JsValue> {
    let k = whole(k, "k", 3, Some(5)).map_err(js_err)?;
    let n_center = whole(
        n_center,
        "n_center",
        1,
        Some(crate::design::MAX_CENTER_POINTS),
    )
    .map_err(js_err)?;
    let design = crate::design::box_behnken::box_behnken_design(k, n_center).map_err(js_err)?;
    to_js(&ClassifiedDesignDto::from(design))
}

/// Get a Taguchi orthogonal array.
///
/// `name`: `"L4"` | `"L8"` | `"L9"` | `"L12"` | `"L16"` | `"L18"` | `"L27"`
///
/// `k`: number of factors to use (must be ≤ max columns for the array).
///
/// Returns `{ data: [[f64]], factor_names: [str], run_count: usize, factor_count: usize }`.
///
/// # Errors
/// Throws an `Error` carrying `code` if the array name is unknown or `k` exceeds capacity.
#[wasm_bindgen(unchecked_return_type = "DesignMatrixDto")]
pub fn taguchi_array(
    #[wasm_bindgen(
        unchecked_param_type = "\"L4\" | \"L8\" | \"L9\" | \"L12\" | \"L16\" | \"L18\" | \"L27\""
    )]
    name: &str,
    k: f64,
) -> Result<JsValue, JsValue> {
    let max = crate::design::taguchi::max_factors(name).map_err(js_err)?;
    let k = whole(k, "k", 1, Some(max)).map_err(js_err)?;
    let design = crate::design::taguchi::taguchi_array(name, k).map_err(js_err)?;
    to_js(&DesignMatrixDto::from(design))
}

/// Generate a Definitive Screening Design (DSD): `2k+1` runs for even `k`, `2k+3` for odd `k`.
///
/// Returns `{ data: [[f64]], factor_names: [str], run_count: usize, factor_count: usize }`.
///
/// # Errors
/// Throws an `Error` carrying `code`: `parameter_out_of_range` (`parameter`
/// `"k"`, `min` 2, `max` 12) for any other `k`.
#[wasm_bindgen(unchecked_return_type = "DesignMatrixDto")]
pub fn definitive_screening(k: f64) -> Result<JsValue, JsValue> {
    let k = whole(k, "k", 2, Some(12)).map_err(js_err)?;
    let design = crate::design::definitive_screening(k).map_err(js_err)?;
    to_js(&DesignMatrixDto::from(design))
}

// ---------------------------------------------------------------------------
// Analysis
// ---------------------------------------------------------------------------

/// Perform DOE ANOVA.
///
/// `design`: native array-of-arrays `[[f64]]` — the coded design matrix (rows = runs).
/// `responses`: flat array of response values, one per run.
/// `factor_names`: native array of factor name strings used as column labels.
/// `effect_names`: native array of effect names to include (e.g. `["A","B","A:B"]`).
///
/// Returns an ANOVA result object with `effects`, `residual_ss`, `residual_df`,
/// `total_ss`, `r_squared`, `r_squared_adj`, per-run `fitted` and `residuals`
/// (in run order) for residual plots, `curvature` (`{ sum_of_squares, df,
/// f_statistic, p_value }`, or `null` without centre points) and `pure_error`
/// (`{ sum_of_squares, df }`, or `null` when no design point was repeated)
/// and `blocks` (`{ sum_of_squares, df, mean_square }`, or `null` without
/// `blocks`).
///
/// Centre points -- rows with every factor at 0 -- are accepted: the effects
/// come from the factorial rows, and the centre points are tested for
/// curvature against the pure error.
///
/// `blocks` (optional): the block of each run, a whole number from 0 to
/// 4294967295 (runs with the same number share a block). The block
/// differences are a fixed effect taken out of the residual; pure error is
/// taken within blocks.
///
/// # Errors
/// Throws an `Error` carrying `code` if dimensions do not match or an argument has the
/// wrong shape (arguments are native JS values, not JSON strings);
/// `aliased_effects` with `second: "Block"` for an effect confounded with the
/// blocks, `partially_aliased_effects` with `second: "Block"` for one the
/// blocks cut across (or `first: "curvature"` for centre points spread
/// unevenly over the blocks); `malformed_input` / `parameter_out_of_range`
/// (`parameter: "blocks"`, `index`) for a block that is not a whole number in
/// range.
#[wasm_bindgen(unchecked_return_type = "DoeAnovaResultDto")]
pub fn doe_anova(
    #[wasm_bindgen(unchecked_param_type = "number[][]")] design: JsValue,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] responses: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] factor_names: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] effect_names: JsValue,
    #[wasm_bindgen(unchecked_optional_param_type = "number[] | null")] blocks: Option<JsValue>,
) -> Result<JsValue, JsValue> {
    let data: Vec<Vec<f64>> = from_js(design, "design")?;
    let responses = read_numbers(&responses, "responses")?;
    let factor_names: Vec<String> = from_js(factor_names, "factor_names")?;
    let effect_names: Vec<String> = from_js(effect_names, "effect_names")?;
    let blocks = read_blocks(blocks)?;

    let design = crate::design::DesignMatrix { data, factor_names };
    let effect_refs: Vec<&str> = effect_names.iter().map(|s| s.as_str()).collect();

    let result =
        crate::analysis::anova::doe_anova(&design, &responses, &effect_refs, blocks.as_deref())
            .map_err(js_err)?;

    let dto = DoeAnovaResultDto {
        effects: result
            .effects
            .into_iter()
            .map(|e| EffectRowDto {
                name: e.name,
                sum_of_squares: e.sum_of_squares,
                df: e.df,
                mean_square: e.mean_square,
                f_statistic: e.f_statistic,
                p_value: e.p_value,
            })
            .collect(),
        residual_ss: result.residual_ss,
        residual_df: result.residual_df,
        total_ss: result.total_ss,
        r_squared: result.r_squared,
        r_squared_adj: result.r_squared_adj,
        fitted: result.fitted,
        residuals: result.residuals,
        curvature: result.curvature.map(|c| CurvatureDto {
            sum_of_squares: c.sum_of_squares,
            df: c.df,
            f_statistic: c.f_statistic,
            p_value: c.p_value,
        }),
        pure_error: result.pure_error.map(|p| PureErrorDto {
            sum_of_squares: p.sum_of_squares,
            df: p.df,
        }),
        blocks: result.blocks.map(|b| BlockTermDto {
            sum_of_squares: b.sum_of_squares,
            df: b.df,
            mean_square: b.mean_square,
        }),
    };
    to_js(&dto)
}

/// An optional list of block labels: absent (`undefined` or `null`) is no
/// blocks; otherwise each entry a whole number from 0 to 4294967295, refused
/// at its position.
fn read_blocks(value: Option<JsValue>) -> Result<Option<Vec<usize>>, JsValue> {
    let Some(value) = value.filter(|v| !v.is_null() && !v.is_undefined()) else {
        return Ok(None);
    };
    read_numbers(&value, "blocks")?
        .into_iter()
        .enumerate()
        .map(|(index, x)| block_label(x, index).map_err(js_err))
        .collect::<Result<Vec<_>, _>>()
        .map(Some)
}

fn block_label(x: f64, index: usize) -> Result<usize, WireError> {
    if x.fract() != 0.0 {
        return Err(WireError::spec_field(
            WireCode::MalformedInput,
            "blocks",
            index,
            format!("blocks[{index}] must be a whole number, got {x}"),
        ));
    }
    let cap = u32::MAX as f64;
    if !(0.0..=cap).contains(&x) {
        return Err(WireError::from(DoeError::ParameterOutOfRange {
            parameter: "blocks",
            index: Some(index),
            min: Some(0.0),
            max: Some(cap),
            exclusive_min: None,
            exclusive_max: None,
            got: x,
        }));
    }
    Ok(x as usize)
}

/// Fit two-level data by least squares and report Type III sums of squares.
///
/// Same arguments as [`doe_anova`], but the runs need not be balanced: a run
/// may be left out and corners may be replicated unequally -- the inputs the
/// contrast formula behind `doe_anova` and `estimate_effects` refuses.
///
/// Returns `{ intercept, terms, residual_ss, residual_df, total_ss, r_squared,
/// r_squared_adj, fitted, residuals, blocks, curvature, pure_error }`. Each term carries `name`,
/// `coefficient`, `effect` (twice the coefficient), `std_error`,
/// `t_statistic`, and a Type III `sum_of_squares` with `df`, `mean_square`,
/// `f_statistic` and `p_value`. `std_error`, `t_statistic`, `f_statistic` and
/// `p_value` are `null` with no residual degrees of freedom; `t_statistic`,
/// `f_statistic` and `p_value` are also `null` when the residual is exactly 0.
/// On balanced data the effects and sums of squares equal `doe_anova`'s.
///
/// `blocks` (optional): the block of each run, as in `doe_anova`. The terms
/// need not be orthogonal to the blocks here (unequal blocks, a run lost);
/// each Type III sum of squares is adjusted for them, and `blocks` in the
/// result is `{ sum_of_squares, df, mean_square }` (`null` without blocks).
///
/// Centre points (runs with every factor at 0) are accepted: `curvature` is
/// `{ sum_of_squares, df, f_statistic, p_value }`, adjusted for the terms and
/// the blocks and tested against `pure_error` `{ sum_of_squares, df }`; both
/// `null` when the design gives nothing to compute them from.
///
/// # Errors
/// Throws an `Error` carrying `code` if dimensions do not match, a run is
/// neither coded ±1 nor a centre point (axial points belong in `fit_rsm`), the
/// requested terms are aliased with each other or with the mean over the corner
/// runs kept (`aliased_effects`, with `second: "Block"` for a term the blocks
/// account for, and `first: "curvature"` when no block holds both centre points
/// and corners), or the terms, curvature, blocks and intercept outnumber the runs.
#[wasm_bindgen(unchecked_return_type = "LeastSquaresFitDto")]
pub fn fit_least_squares(
    #[wasm_bindgen(unchecked_param_type = "number[][]")] design: JsValue,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] responses: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] factor_names: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] effect_names: JsValue,
    #[wasm_bindgen(unchecked_optional_param_type = "number[] | null")] blocks: Option<JsValue>,
) -> Result<JsValue, JsValue> {
    let data: Vec<Vec<f64>> = from_js(design, "design")?;
    let responses = read_numbers(&responses, "responses")?;
    let factor_names: Vec<String> = from_js(factor_names, "factor_names")?;
    let effect_names: Vec<String> = from_js(effect_names, "effect_names")?;
    let blocks = read_blocks(blocks)?;

    let design = crate::design::DesignMatrix { data, factor_names };
    let effect_refs: Vec<&str> = effect_names.iter().map(|s| s.as_str()).collect();

    let fit = crate::analysis::least_squares::fit_least_squares(
        &design,
        &responses,
        &effect_refs,
        blocks.as_deref(),
    )
    .map_err(js_err)?;

    let dto = LeastSquaresFitDto {
        intercept: fit.intercept,
        terms: fit
            .terms
            .into_iter()
            .map(|t| LeastSquaresTermDto {
                name: t.name,
                coefficient: t.coefficient,
                effect: t.effect,
                std_error: t.std_error,
                t_statistic: t.t_statistic,
                sum_of_squares: t.sum_of_squares,
                df: t.df,
                mean_square: t.mean_square,
                f_statistic: t.f_statistic,
                p_value: t.p_value,
            })
            .collect(),
        residual_ss: fit.residual_ss,
        residual_df: fit.residual_df,
        total_ss: fit.total_ss,
        r_squared: fit.r_squared,
        r_squared_adj: fit.r_squared_adj,
        fitted: fit.fitted,
        residuals: fit.residuals,
        blocks: fit.blocks.map(|b| BlockTermDto {
            sum_of_squares: b.sum_of_squares,
            df: b.df,
            mean_square: b.mean_square,
        }),
        curvature: fit.curvature.map(|c| CurvatureDto {
            sum_of_squares: c.sum_of_squares,
            df: c.df,
            f_statistic: c.f_statistic,
            p_value: c.p_value,
        }),
        pure_error: fit.pure_error.map(|p| PureErrorDto {
            sum_of_squares: p.sum_of_squares,
            df: p.df,
        }),
    };
    to_js(&dto)
}

/// Compute Taguchi Signal-to-Noise ratios.
///
/// `responses`: native array-of-arrays `[[f64]]` — one inner array per run,
///   containing the replicate measurements for that run.
/// `goal`: `"LargerIsBetter"` | `"SmallerIsBetter"` | `"NominalIsBest"`
///
/// Returns a flat `[f64]` of SN values in dB, one per run.
///
/// # Errors
/// Throws an `Error` carrying `code` if the goal string is unrecognised, or if the
/// response data violates the requirements for the chosen goal.
#[wasm_bindgen(unchecked_return_type = "number[]")]
pub fn signal_to_noise(
    #[wasm_bindgen(unchecked_param_type = "number[][]")] responses: JsValue,
    #[wasm_bindgen(
        unchecked_param_type = "\"LargerIsBetter\" | \"SmallerIsBetter\" | \"NominalIsBest\""
    )]
    goal: &str,
) -> Result<JsValue, JsValue> {
    let responses: Vec<Vec<f64>> = from_js(responses, "responses")?;

    let sn_goal = named("goal", goal, &SN_GOALS).map_err(js_err)?;

    let sn_values =
        crate::analysis::taguchi_sn::signal_to_noise(&responses, sn_goal).map_err(js_err)?;
    to_js(&sn_values)
}

// ---------------------------------------------------------------------------
// P1: Additional design generation
// ---------------------------------------------------------------------------

/// Generate a 2^(k-p) fractional factorial design.
///
/// Uses standard generators from Montgomery (2019) Table 8.14.
/// Supported: k=4..7, p=1..3 (standard combinations only).
///
/// Returns `{ data: [[f64]], factor_names: [str], run_count: usize, factor_count: usize }`.
///
/// # Errors
/// Throws an `Error` carrying `code` if the (k, p) combination is not in the standard table.
#[wasm_bindgen(unchecked_return_type = "DesignMatrixDto")]
pub fn fractional_factorial(k: f64, p: f64) -> Result<JsValue, JsValue> {
    let k = whole(k, "k", 0, None).map_err(js_err)?;
    let p = whole(p, "p", 0, None).map_err(js_err)?;
    let design = crate::design::factorial::fractional_factorial(k, p).map_err(js_err)?;
    to_js(&DesignMatrixDto::from(design))
}

/// Metadata for a 2^(k-p) fractional factorial design: resolution, defining
/// relation, and generator equations of the fraction `fractional_factorial(k, p)`
/// actually emits — lets consumers derive the alias structure without pairing
/// the design with an external published table.
///
/// Returns `{ k: usize, p: usize, resolution: str, defining_relation: str,
/// generators: [str] }`, where `resolution` is the Roman numeral for the length
/// of the shortest word in `defining_relation` — `"III"` through `"VII"` across
/// the standard table, so the two never disagree —
/// e.g. `{ k: 7, p: 3, resolution: "IV",
/// defining_relation: "I=ABCE=BCDF=ACDG=ADEF=BDEG=ABFG=CEFG",
/// generators: ["E=ABC", "F=BCD", "G=ACD"] }`.
///
/// # Errors
/// Throws an `Error` carrying `code` if the (k, p) combination is not in the standard table.
#[wasm_bindgen(unchecked_return_type = "FractionalInfoDto")]
pub fn fractional_factorial_info(k: f64, p: f64) -> Result<JsValue, JsValue> {
    let k = whole(k, "k", 0, None).map_err(js_err)?;
    let p = whole(p, "p", 0, None).map_err(js_err)?;
    let info = crate::design::factorial::fractional_factorial_info(k, p).map_err(js_err)?;
    to_js(&FractionalInfoDto::from(info))
}

/// Every 2^(k-p) fraction `fractional_factorial` can build, in ascending
/// `(k, p)` order, each with the metadata `fractional_factorial_info` returns:
/// `[{ k, p, resolution, defining_relation, generators }]`.
///
/// Lets a caller offer exactly the buildable fractions without copying the
/// table or trying each `(k, p)` and catching the refusal.
#[wasm_bindgen(unchecked_return_type = "FractionalInfoDto[]")]
pub fn standard_fractions() -> Result<JsValue, JsValue> {
    let table: Vec<FractionalInfoDto> = crate::design::factorial::standard_fractions()
        .into_iter()
        .map(FractionalInfoDto::from)
        .collect();
    to_js(&table)
}

/// Generate a Plackett-Burman screening design for `k` factors (1 ≤ k ≤ 19).
///
/// Automatically selects the smallest N (multiple of 4) such that N − 1 ≥ k.
///
/// Returns `{ data: [[f64]], factor_names: [str], run_count: usize, factor_count: usize }`.
///
/// # Errors
/// Throws an `Error` carrying `code` if `k == 0` or `k > 19`.
#[wasm_bindgen(unchecked_return_type = "DesignMatrixDto")]
pub fn plackett_burman(k: f64) -> Result<JsValue, JsValue> {
    let k = whole(k, "k", 1, Some(19)).map_err(js_err)?;
    let design = crate::design::plackett_burman::plackett_burman(k).map_err(js_err)?;
    to_js(&DesignMatrixDto::from(design))
}

/// Generate a Simplex Lattice Design {q, m} for mixture experiments.
///
/// Each of the `q` components takes values in {0, 1/m, 2/m, ..., 1} subject
/// to the constraint that all components sum to 1.0 for every run.
///
/// Run count: C(q + m − 1, m)  (e.g. {3,2} → 6 runs, {3,3} → 10 runs).
///
/// Returns `{ data: [[f64]], factor_names: [str], run_count: usize, factor_count: usize }`.
/// Factor names are "X1", "X2", ..., "Xq".
#[wasm_bindgen(unchecked_return_type = "DesignMatrixDto")]
pub fn simplex_lattice(q: f64, m: f64) -> Result<JsValue, JsValue> {
    let q = whole(q, "q", 2, Some(crate::design::mixture::MAX_COMPONENTS)).map_err(js_err)?;
    let m = whole(m, "m", 1, Some(crate::design::mixture::MAX_DEGREE)).map_err(js_err)?;
    let design = crate::design::mixture::simplex_lattice(q, m).map_err(js_err)?;
    to_js(&DesignMatrixDto::from(design))
}

/// Generate a Simplex Centroid Design for `q`-component mixture experiments.
///
/// Produces 2^q − 1 points: the centroid of every non-empty subset of the
/// q components.  Example: q=3 → 7 points (3 vertices + 3 edge midpoints +
/// 1 overall centroid), q=4 → 15 points.
///
/// Returns `{ data: [[f64]], factor_names: [str], run_count: usize, factor_count: usize }`.
/// Factor names are "X1", "X2", ..., "Xq".
#[wasm_bindgen(unchecked_return_type = "DesignMatrixDto")]
pub fn simplex_centroid(q: f64) -> Result<JsValue, JsValue> {
    let q = whole(q, "q", 2, Some(crate::design::mixture::MAX_COMPONENTS)).map_err(js_err)?;
    let design = crate::design::mixture::simplex_centroid(q).map_err(js_err)?;
    to_js(&DesignMatrixDto::from(design))
}

// ---------------------------------------------------------------------------
// P2: Effects estimation
// ---------------------------------------------------------------------------

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct EffectEstimateDto {
    name: String,
    columns: Vec<usize>,
    estimate: f64,
    sum_of_squares: f64,
    percent_contribution: f64,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct HalfNormalPointDto {
    term_index: usize,
    abs_effect: f64,
    quantile: f64,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct LenthDto {
    pse: f64,
    margin_of_error: f64,
    df: f64,
    distinct_contrasts: usize,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct EstimateEffectsResultDto {
    effects: Vec<EffectEstimateDto>,
    half_normal: Vec<HalfNormalPointDto>,
    /// Lenth's margin of error -- the line a half-normal plot is read against.
    /// `null` when there are fewer than 3 distinct contrasts.
    lenth: Option<LenthDto>,
}

/// Estimate main effects and interactions for a 2-level factorial design,
/// plus half-normal plot data for identifying active effects.
///
/// `design`: native array-of-arrays `[[f64]]` — the coded design matrix (rows = runs).
/// `responses`: flat array of response values, one per run.
/// `factor_names`: native array of factor name strings.
/// `max_order`: maximum interaction order (1 = main effects only, 2 = + 2FI, and so on up to
///   the factor count; 0 is an error).
///
/// Returns `{ effects: [{ name, columns, estimate, sum_of_squares, percent_contribution }],
///            half_normal: [{ term_index, abs_effect, quantile }],
///            lenth: { pse, margin_of_error, df, distinct_contrasts } | null }`.
/// `lenth.margin_of_error` is the line to draw on the half-normal plot: effects
/// beyond it are judged active (Lenth 1989). Aliased terms are counted once.
/// `lenth` is `null` when the design has fewer than 3 distinct contrasts.
/// Each `half_normal` point carries `term_index` (an index into `effects`) so the
/// point can be labelled directly — the points are sorted by `|effect|`, a
/// different order from `effects`, so positional pairing would mislabel them.
///
/// # Errors
/// Throws an `Error` carrying `code` if dimensions do not match or an argument has the
/// wrong shape (arguments are native JS values, not JSON strings), or if the
/// runs are unbalanced or two terms are partially aliased -- a run left out,
/// unequal replication, or a 12-run Plackett-Burman at `max_order` 2. The
/// contrast formula gives plausible-looking and wrong numbers for those.
#[wasm_bindgen(unchecked_return_type = "EstimateEffectsResultDto")]
pub fn estimate_effects(
    #[wasm_bindgen(unchecked_param_type = "number[][]")] design: JsValue,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] responses: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] factor_names: JsValue,
    max_order: f64,
) -> Result<JsValue, JsValue> {
    let max_order = whole(max_order, "max_order", 1, None).map_err(js_err)?;
    let data: Vec<Vec<f64>> = from_js(design, "design")?;
    let responses = read_numbers(&responses, "responses")?;
    let factor_names: Vec<String> = from_js(factor_names, "factor_names")?;

    let design = crate::design::DesignMatrix { data, factor_names };
    let effects = crate::analysis::effects::estimate_effects(&design, &responses, max_order)
        .map_err(js_err)?;

    // The only failure reachable here is "fewer than 3 distinct contrasts":
    // the design was already validated by `estimate_effects`.
    let lenth = crate::analysis::lenth::lenth(&design, &effects)
        .ok()
        .map(|r| LenthDto {
            pse: r.pse,
            margin_of_error: r.margin_of_error,
            df: r.df,
            distinct_contrasts: r.distinct_contrasts,
        });

    let half_normal = crate::analysis::effects::half_normal_plot_data(&effects)
        .into_iter()
        .map(|p| HalfNormalPointDto {
            term_index: p.term_index,
            abs_effect: p.abs_effect,
            quantile: p.quantile,
        })
        .collect();

    let dto = EstimateEffectsResultDto {
        effects: effects
            .into_iter()
            .map(|e| EffectEstimateDto {
                name: e.name,
                columns: e.columns,
                estimate: e.estimate,
                sum_of_squares: e.sum_of_squares,
                percent_contribution: e.percent_contribution,
            })
            .collect(),
        half_normal,
        lenth,
    };
    to_js(&dto)
}

// ---------------------------------------------------------------------------
// P2: RSM
// ---------------------------------------------------------------------------

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct FitTermDto {
    /// What the coefficient multiplies, in factor names: `"A"`, `"A^2"`,
    /// `"A:B"`, or `"Intercept"`.
    name: String,
    coefficient: f64,
    std_error: Option<f64>,
    /// `null` for a single component of a mixture, whose coefficient is a
    /// response level.
    t_statistic: Option<f64>,
    p_value: Option<f64>,
}

impl From<crate::analysis::rsm::FitTerm> for FitTermDto {
    fn from(t: crate::analysis::rsm::FitTerm) -> Self {
        Self {
            name: t.name,
            coefficient: t.coefficient,
            std_error: t.std_error,
            t_statistic: t.t_statistic,
            p_value: t.p_value,
        }
    }
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct FitTestDto {
    sum_of_squares: f64,
    df: usize,
    f_statistic: Option<f64>,
    p_value: Option<f64>,
}

impl From<crate::analysis::rsm::FitTest> for FitTestDto {
    fn from(t: crate::analysis::rsm::FitTest) -> Self {
        Self {
            sum_of_squares: t.sum_of_squares,
            df: t.df,
            f_statistic: t.f_statistic,
            p_value: t.p_value,
        }
    }
}

impl From<crate::analysis::anova::PureError> for PureErrorDto {
    fn from(p: crate::analysis::anova::PureError) -> Self {
        Self {
            sum_of_squares: p.sum_of_squares,
            df: p.df,
        }
    }
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct RsmFitDto {
    /// One per term the model has: the intercept, the factors, their squares,
    /// their products.
    terms: Vec<FitTermDto>,
    regression: FitTestDto,
    residual_ss: f64,
    residual_df: usize,
    total_ss: f64,
    r_squared: f64,
    r_squared_adj: f64,
    /// Each run predicted from a fit to the others; `null` when a term rests
    /// on one run alone.
    r_squared_pred: Option<f64>,
    fitted: Vec<f64>,
    residuals: Vec<f64>,
    pure_error: Option<PureErrorDto>,
    lack_of_fit: Option<FitTestDto>,
}

/// An optional response-surface model: absent (`undefined` or `null`) is the
/// full quadratic one, a string one of [`RSM_MODELS`], an array the terms.
fn read_rsm_model(value: Option<JsValue>) -> Result<crate::analysis::rsm::RsmModel, JsValue> {
    let Some(value) = value.filter(|v| !v.is_null() && !v.is_undefined()) else {
        return Ok(crate::analysis::rsm::RsmModel::default());
    };
    match value.as_string() {
        Some(name) => named("model", &name, &RSM_MODELS).map_err(js_err),
        None => from_js(value, "model").map(crate::analysis::rsm::RsmModel::Terms),
    }
}

/// Fit a response surface by ordinary least squares, and test it.
///
/// `design`: native array-of-arrays `[[f64]]` — the coded design matrix.
/// `responses`: flat array of response values, one per run.
/// `factor_names`: native array of factor name strings.
/// `model` (optional): `"Linear"` (the factors), `"Interaction"` (and the
/// products of two) or `"Quadratic"` (and the squares; the default), or the
/// terms to fit as an array of names — `["A", "B", "A^2", "A:B"]`, as the
/// result's `terms` name them. The intercept is always fitted.
///
/// Returns `{ terms, regression, residual_ss, residual_df, total_ss,
/// r_squared, r_squared_adj, r_squared_pred, fitted, residuals, pure_error,
/// lack_of_fit }`. `terms[i]` is `{ name, coefficient, std_error,
/// t_statistic, p_value }`, in the order `["Intercept", "A", "B", "A^2",
/// "B^2", "A:B"]` whatever the order of `model`.
///
/// # Errors
/// Throws an `Error` carrying `code`: `over_specified_model` for more terms
/// than runs, `singular_model` if the runs cannot tell the terms apart (squares
/// in a two-level design), `unknown_option` for another name of a model,
/// `unknown_effect` for a name that is no term of the quadratic model,
/// `aliased_effects` for a term named twice, `empty_input` for no terms, or if
/// dimensions do not match or an argument has the wrong shape (arguments are
/// native JS values, not JSON strings).
#[wasm_bindgen(unchecked_return_type = "RsmFitDto")]
pub fn fit_rsm(
    #[wasm_bindgen(unchecked_param_type = "number[][]")] design: JsValue,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] responses: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] factor_names: JsValue,
    #[wasm_bindgen(
        unchecked_optional_param_type = "\"Linear\" | \"Interaction\" | \"Quadratic\" | string[] | null"
    )]
    model: Option<JsValue>,
) -> Result<JsValue, JsValue> {
    let data: Vec<Vec<f64>> = from_js(design, "design")?;
    let responses = read_numbers(&responses, "responses")?;
    let factor_names: Vec<String> = from_js(factor_names, "factor_names")?;
    let model = read_rsm_model(model)?;

    let design = crate::design::DesignMatrix { data, factor_names };
    let fit = crate::analysis::rsm::fit_rsm(&design, &responses, &model).map_err(js_err)?;

    to_js(&RsmFitDto {
        terms: fit.terms.into_iter().map(Into::into).collect(),
        regression: fit.regression.into(),
        residual_ss: fit.residual_ss,
        residual_df: fit.residual_df,
        total_ss: fit.total_ss,
        r_squared: fit.r_squared,
        r_squared_adj: fit.r_squared_adj,
        r_squared_pred: fit.r_squared_pred,
        fitted: fit.fitted,
        residuals: fit.residuals,
        pure_error: fit.pure_error.map(Into::into),
        lack_of_fit: fit.lack_of_fit.map(Into::into),
    })
}

/// Evaluate a fitted response surface at coded factor levels.
///
/// `coefficients`: native array of coefficients (`terms[i].coefficient` of
/// `fit_rsm`, in that order).
/// `factor_names`: the factors, as given to `fit_rsm`.
/// `coded`: flat `n x factor_names.length` row-major array of coded points.
/// `model` (optional): the model fitted, as given to `fit_rsm`.
///
/// Returns a `Float64Array` of `n` predicted responses, one per row.
///
/// Batched rather than one point at a time on purpose: a contour or a grid
/// search evaluates thousands of points, and a scalar entry point invites a
/// loop across the WebAssembly boundary. A single prediction is one row.
///
/// # Errors
/// Throws an `Error` carrying `code`: `dimension_mismatch` if `coded`'s length
/// is not a multiple of the number of factors or `coefficients` does not hold
/// one per term of `model`, `empty_input` for no factors, or what `fit_rsm`
/// throws for `model`.
#[wasm_bindgen]
pub fn rsm_predict(
    #[wasm_bindgen(unchecked_param_type = "number[]")] coefficients: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] factor_names: JsValue,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] coded: JsValue,
    #[wasm_bindgen(
        unchecked_optional_param_type = "\"Linear\" | \"Interaction\" | \"Quadratic\" | string[] | null"
    )]
    model: Option<JsValue>,
) -> Result<Vec<f64>, JsValue> {
    let coefficients: Vec<f64> = from_js(coefficients, "coefficients")?;
    let factor_names: Vec<String> = from_js(factor_names, "factor_names")?;
    let coded = read_numbers(&coded, "coded")?;
    let model = read_rsm_model(model)?;

    // A short last point is refused as the point it is.
    let points: Vec<&[f64]> = coded.chunks(factor_names.len().max(1)).collect();
    crate::analysis::rsm::predict_rsm(&coefficients, &factor_names, &model, &points).map_err(js_err)
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct MixtureFitDto {
    /// One per term: the components, then the pairs, then the triples.
    terms: Vec<FitTermDto>,
    component_count: usize,
    regression: FitTestDto,
    residual_ss: f64,
    residual_df: usize,
    total_ss: f64,
    r_squared: f64,
    r_squared_adj: f64,
    /// Each run predicted from a fit to the others; `null` when a term rests
    /// on one run alone.
    r_squared_pred: Option<f64>,
    fitted: Vec<f64>,
    residuals: Vec<f64>,
    pure_error: Option<PureErrorDto>,
    lack_of_fit: Option<FitTestDto>,
}

/// Fit a Scheffé canonical polynomial to a mixture experiment.
///
/// `design`: native array-of-arrays `[[f64]]` — the proportions of the
/// components in each run, at least 0 and adding to 1.
/// `responses`: flat array of response values, one per run.
/// `factor_names`: native array of component name strings.
/// `model`: `"Linear"` | `"Quadratic"` | `"SpecialCubic"`.
///
/// Returns `{ terms, component_count, regression, residual_ss, residual_df,
/// total_ss, r_squared, r_squared_adj, r_squared_pred, fitted, residuals,
/// pure_error, lack_of_fit }`.
///
/// # Errors
/// Throws an `Error` carrying `code`: `not_a_composition` for a run that is not
/// a mixture, `over_specified_model` for more terms than runs, `singular_model`
/// if the runs cannot tell the terms apart, `unknown_option` for another
/// `model`, or if dimensions do not match or an argument has the wrong shape.
#[wasm_bindgen(unchecked_return_type = "MixtureFitDto")]
pub fn fit_mixture(
    #[wasm_bindgen(unchecked_param_type = "number[][]")] design: JsValue,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] responses: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] factor_names: JsValue,
    #[wasm_bindgen(unchecked_param_type = "\"Linear\" | \"Quadratic\" | \"SpecialCubic\"")]
    model: &str,
) -> Result<JsValue, JsValue> {
    let data: Vec<Vec<f64>> = from_js(design, "design")?;
    let responses = read_numbers(&responses, "responses")?;
    let factor_names: Vec<String> = from_js(factor_names, "factor_names")?;
    let model = named("model", model, &MIXTURE_MODELS).map_err(js_err)?;

    let design = crate::design::DesignMatrix { data, factor_names };
    let fit = crate::analysis::mixture::fit_mixture(&design, &responses, model).map_err(js_err)?;

    let dto = MixtureFitDto {
        terms: fit.terms.into_iter().map(Into::into).collect(),
        component_count: fit.component_count,
        regression: fit.regression.into(),
        residual_ss: fit.residual_ss,
        residual_df: fit.residual_df,
        total_ss: fit.total_ss,
        r_squared: fit.r_squared,
        r_squared_adj: fit.r_squared_adj,
        r_squared_pred: fit.r_squared_pred,
        fitted: fit.fitted,
        residuals: fit.residuals,
        pure_error: fit.pure_error.map(Into::into),
        lack_of_fit: fit.lack_of_fit.map(Into::into),
    };
    to_js(&dto)
}

/// Evaluate a fitted mixture model at a batch of compositions.
///
/// `coefficients`: native array of coefficients (`terms[i].coefficient` of
/// `fit_mixture`, in that order).
/// `component_count`: number of components in the mixture.
/// `model`: the model fitted.
/// `compositions`: flat `n x component_count` row-major array of proportions.
///
/// Returns a `Float64Array` of `n` predicted responses, one per row.
///
/// # Errors
/// Throws an `Error` carrying `code`: `dimension_mismatch` if `compositions`'
/// length is not a multiple of `component_count` or `coefficients` is not the
/// model's in that many components, `not_a_composition` for a row that is not a
/// mixture, `parameter_out_of_range` if `component_count` is 0.
#[wasm_bindgen]
pub fn mixture_predict(
    #[wasm_bindgen(unchecked_param_type = "number[]")] coefficients: JsValue,
    component_count: f64,
    #[wasm_bindgen(unchecked_param_type = "\"Linear\" | \"Quadratic\" | \"SpecialCubic\"")]
    model: &str,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] compositions: JsValue,
) -> Result<Vec<f64>, JsValue> {
    let component_count = whole(component_count, "component_count", 1, None).map_err(js_err)?;
    let coefficients: Vec<f64> = from_js(coefficients, "coefficients")?;
    let compositions = read_numbers(&compositions, "compositions")?;
    let model = named("model", model, &MIXTURE_MODELS).map_err(js_err)?;

    // A short last row is refused as the row it is.
    let rows: Vec<&[f64]> = compositions.chunks(component_count.max(1)).collect();
    crate::analysis::mixture::predict_mixture(&coefficients, component_count, model, &rows)
        .map_err(js_err)
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct AscentStepDto {
    coded: Vec<f64>,
    step_number: usize,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct SteepestAscentResultDto {
    steps: Vec<AscentStepDto>,
}

/// Compute the steepest ascent path from a fitted response surface.
///
/// `coefficients`: native array of coefficients (`terms[i].coefficient` of
/// `fit_rsm`, in that order).
/// `factor_names`: the factors, as given to `fit_rsm`.
/// `n_steps`: number of steps along the ascent path.
/// `step_size`: step size in coded units.
/// `model` (optional): the model fitted, as given to `fit_rsm`. A factor
/// without a linear term stays at 0.
///
/// Returns `{ steps: [{ coded: [f64], step_number: usize }] }`.
#[wasm_bindgen(unchecked_return_type = "SteepestAscentResultDto")]
pub fn steepest_ascent(
    #[wasm_bindgen(unchecked_param_type = "number[]")] coefficients: JsValue,
    #[wasm_bindgen(unchecked_param_type = "string[]")] factor_names: JsValue,
    n_steps: f64,
    step_size: f64,
    #[wasm_bindgen(
        unchecked_optional_param_type = "\"Linear\" | \"Interaction\" | \"Quadratic\" | string[] | null"
    )]
    model: Option<JsValue>,
) -> Result<JsValue, JsValue> {
    let n_steps = whole(n_steps, "n_steps", 0, None).map_err(js_err)?;
    let coefficients: Vec<f64> = from_js(coefficients, "coefficients")?;
    let factor_names: Vec<String> = from_js(factor_names, "factor_names")?;
    let model = read_rsm_model(model)?;

    let steps = crate::analysis::rsm::steepest_ascent(
        &coefficients,
        &factor_names,
        &model,
        n_steps,
        step_size,
    )
    .map_err(js_err)?;

    let dto = SteepestAscentResultDto {
        steps: steps
            .into_iter()
            .map(|s| AscentStepDto {
                coded: s.coded,
                step_number: s.step_number,
            })
            .collect(),
    };
    to_js(&dto)
}

// ---------------------------------------------------------------------------
// P2: Desirability
// ---------------------------------------------------------------------------

fn default_importance() -> f64 {
    1.0
}

/// One response's desirability specification, as `desirability` and
/// `optimize_desirability` read it. Declared for TypeScript so a misspelt
/// field or goal fails to compile rather than at the boundary.
///
/// Each goal takes the limits and exponents its curve has: `Maximize`
/// `lower`, `target`, `s1`; `Minimize` `target`, `upper`, `s1`; `Target` all
/// five. A field the goal does not read is refused (`invalid_option`), not
/// ignored -- it used to be required and then ignored.
#[derive(serde::Deserialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
struct ResponseSpecInput {
    #[tsify(type = "\"Maximize\" | \"Minimize\" | \"Target\"")]
    #[cfg_attr(test, schemars(schema_with = "card_schema::goal"))]
    goal: String,
    #[serde(default)]
    #[tsify(optional, type = "number")]
    lower: Option<f64>,
    target: f64,
    #[serde(default)]
    #[tsify(optional, type = "number")]
    upper: Option<f64>,
    s1: f64,
    #[serde(default)]
    #[tsify(optional, type = "number")]
    s2: Option<f64>,
    /// Relative importance weight rᵢ (Derringer-Suich). Optional; defaults to 1.0.
    #[serde(default = "default_importance")]
    #[tsify(optional)]
    importance: f64,
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct DesirabilityResultDto {
    individual: Vec<f64>,
    overall: f64,
}

/// Parses the `specs` argument every desirability entry point takes.
///
/// One parser so the two exports cannot disagree about what a specification is
/// or where a refusal points.
fn parse_response_specs(
    specs: JsValue,
) -> Result<Vec<crate::optimization::desirability::ResponseSpec>, JsValue> {
    use crate::optimization::desirability::{GoalType, ResponseSpec};

    let inputs: Vec<ResponseSpecInput> = from_js(specs, "specs")?;
    inputs
        .into_iter()
        .enumerate()
        .map(|(index, input)| {
            let goal = named("goal", &input.goal, &GOALS).map_err(js_err)?;
            // The fields this goal's curve has: each one present, every
            // other one absent.
            let (lower, upper, s2) = (input.lower, input.upper, input.s2);
            let reads = |field: &str| match goal {
                GoalType::Maximize => field == "lower",
                GoalType::Minimize => field == "upper",
                GoalType::Target => true,
            };
            for (field, value) in [("lower", lower), ("upper", upper), ("s2", s2)] {
                let wanted = reads(field) || (field == "s2" && goal == GoalType::Target);
                match (wanted, value) {
                    (true, None) => {
                        return Err(js_err(WireError::spec_field(
                            WireCode::MalformedInput,
                            field,
                            index,
                            format!("specs[{index}]: {} needs `{field}`", input.goal),
                        )))
                    }
                    (false, Some(_)) => {
                        return Err(js_err(WireError::spec_field(
                            WireCode::InvalidOption,
                            field,
                            index,
                            format!(
                                "specs[{index}]: {} does not read `{field}` -- leave it out",
                                input.goal
                            ),
                        )))
                    }
                    _ => {}
                }
            }
            let spec = match goal {
                GoalType::Maximize => {
                    ResponseSpec::maximize(lower.unwrap_or_default(), input.target, input.s1)
                }
                GoalType::Minimize => {
                    ResponseSpec::minimize(input.target, upper.unwrap_or_default(), input.s1)
                }
                GoalType::Target => ResponseSpec::target(
                    lower.unwrap_or_default(),
                    input.target,
                    upper.unwrap_or_default(),
                    input.s1,
                    s2.unwrap_or_default(),
                ),
            };
            spec.and_then(|spec| spec.with_importance(input.importance))
                .map_err(|e| js_err(e.at_index(index)))
        })
        .collect()
}

/// Compute Derringer-Suich desirability for multiple responses.
///
/// `specs`: native array of response specification objects, each:
///   `{ goal: "Maximize"|"Minimize"|"Target", lower, target, upper, s1, s2, importance? }`
///   where `s1`/`s2` are curve-shape exponents and the optional `importance`
///   (default 1.0) is the Derringer-Suich weight rᵢ for the overall aggregation.
/// `responses`: flat array of observed response values (one per spec).
///
/// Returns `{ individual: [f64], overall: f64 }` where `overall` is the
/// importance-weighted geometric mean (∏ dᵢ^rᵢ)^(1/Σrᵢ).
///
/// # Errors
/// Throws an `Error` carrying `code`: `malformed_input` if `specs` has the
/// wrong shape (native JS values, not JSON strings); `unknown_option` for an
/// unrecognised goal; `invalid_desirability_limits` (with `index`, `goal`,
/// `lower`, `target`, `upper`) if a spec's limits are not finite and ordered
/// `lower < target` (Maximize), `target < upper` (Minimize) or
/// `lower < target < upper` (Target); `parameter_out_of_range` (with
/// `parameter`, `index`, `got` and the bounds) if `s1` -- or `s2` for Target --
/// is not positive (`exclusive_min` 0), or `importance` is negative (`min` 0);
/// `response_count_mismatch`,
/// `empty_input` (`parameter: "specs"`) or `no_weighted_response` for the
/// lists as a whole.
#[wasm_bindgen(unchecked_return_type = "DesirabilityResultDto")]
pub fn desirability(
    #[wasm_bindgen(unchecked_param_type = "ResponseSpecInput[]")] specs: JsValue,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] responses: JsValue,
) -> Result<JsValue, JsValue> {
    use crate::optimization::desirability::overall_desirability;

    let specs = parse_response_specs(specs)?;
    let responses = read_numbers(&responses, "responses")?;

    // Checks the list as a whole -- empty, one response per spec, some weight
    // -- before any individual value is computed.
    let overall = overall_desirability(&specs, &responses).map_err(js_err)?;
    let individual: Vec<f64> = specs
        .iter()
        .zip(responses.iter())
        .map(|(spec, &y)| spec.desirability(y))
        .collect();

    let dto = DesirabilityResultDto {
        individual,
        overall,
    };
    to_js(&dto)
}

#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
#[serde(tag = "kind", rename_all = "lowercase")]
enum DesirabilityOptimumDto {
    Best {
        index: usize,
        overall: f64,
        individual: Vec<f64>,
    },
    Infeasible {
        unreachable: Vec<usize>,
    },
}

/// Find the candidate setting with the highest overall desirability.
///
/// `specs`: native array of response specifications, as `desirability` takes.
/// `candidates`: flat `n x specs.length` row-major array -- one response vector
/// per candidate, each in specification order.
///
/// Returns either
/// `{ kind: "best", index, overall, individual }` or
/// `{ kind: "infeasible", unreachable: [number] }`.
///
/// Two shapes rather than one with a sentinel, because **an overall
/// desirability of 0 is not an optimum**: D is a weighted geometric mean, so a
/// single response that misses its limits at every candidate makes every
/// candidate score exactly 0. A loop keeping the maximum then returns whichever
/// candidate it scored first -- a setting that satisfies no specification,
/// presented as the recommended one.
///
/// `unreachable` names the responses that score 0 at every candidate. It is
/// empty when each response is met somewhere but never all at once, which is
/// what tells a user to relax the trade-off rather than move a limit. A
/// specification with importance 0 is left out of D and is never listed.
///
/// Ties go to the first strictly best candidate.
///
/// # Errors
/// Throws an `Error` carrying `code`: everything `desirability` throws for the
/// specifications themselves, plus `empty_input` (`parameter: "candidates"`)
/// for no candidates,
/// `response_count_mismatch` if `candidates.length` is not a multiple of
/// `specs.length`, and `value_not_finite` (`parameter: "candidates"`, `index`)
/// for a response that is not finite -- a NaN is not a score, and letting it
/// through as 0 would report a reachable response as unreachable.
#[wasm_bindgen(unchecked_return_type = "DesirabilityOptimumDto")]
pub fn optimize_desirability(
    #[wasm_bindgen(unchecked_param_type = "ResponseSpecInput[]")] specs: JsValue,
    #[wasm_bindgen(unchecked_param_type = "number[] | Float64Array")] candidates: JsValue,
) -> Result<JsValue, JsValue> {
    use crate::optimization::desirability::{optimize_desirability, DesirabilityOptimum};

    let specs = parse_response_specs(specs)?;
    let candidates = read_numbers(&candidates, "candidates")?;
    // `optimize_desirability` refuses these too; here they come first, since
    // the flat list cannot be split into rows of `specs.len()` without them.
    if specs.is_empty() {
        return Err(js_err(crate::error::DoeError::EmptyInput {
            parameter: "specs",
        }));
    }
    if candidates.is_empty() {
        return Err(js_err(crate::error::DoeError::EmptyInput {
            parameter: "candidates",
        }));
    }
    if candidates.len() % specs.len() != 0 {
        // The last candidate is the short one: `index` is its position.
        return Err(js_err(DoeError::DimensionMismatch {
            parameter: "candidates",
            index: Some(candidates.len() / specs.len()),
            expected: specs.len(),
            got: candidates.len() % specs.len(),
            counted: "one response per specification",
        }));
    }

    let rows: Vec<Vec<f64>> = candidates
        .chunks(specs.len())
        .map(<[f64]>::to_vec)
        .collect();
    let dto = match optimize_desirability(&specs, &rows).map_err(js_err)? {
        DesirabilityOptimum::Best {
            index,
            overall,
            individual,
        } => DesirabilityOptimumDto::Best {
            index,
            overall,
            individual,
        },
        DesirabilityOptimum::Infeasible { unreachable } => {
            DesirabilityOptimumDto::Infeasible { unreachable }
        }
    };
    to_js(&dto)
}

// ---------------------------------------------------------------------------
// Power analysis
// ---------------------------------------------------------------------------

/// The power calculation and what it was made from.
#[derive(Serialize, tsify::Tsify)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[tsify(missing_as_null)]
struct PowerDto {
    /// The power of the two-sided t test of one effect, in `[0, 1]`.
    power: f64,
    /// The runs in all: `n_replicates · 2^(k-p)`.
    runs: usize,
    /// The model's terms besides the mean, as resolved (a named model is
    /// capped at the effects the fraction can estimate).
    model_terms: usize,
    /// The error degrees of freedom: `runs − 1 − model_terms`.
    error_df: usize,
}

/// Power of the two-sided t test of one effect in a 2^(k-p) factorial design.
///
/// Computed from the noncentral t distribution with the error degrees of
/// freedom of the fitted model, `N − 1 − model_terms` for `N` runs -- the
/// standard DOE calculation. `model_terms` is the model's number of terms
/// besides the mean, or a name for it: `"main_effects"` (the `k` main
/// effects), `"two_factor"` (main effects and two-factor interactions) or
/// `"full"` (every effect the fraction can estimate); a name asking for more
/// terms than the fraction can estimate is capped at that number. Leave it out
/// (`undefined` or `null`) for the full model. Returns `{ power, runs,
/// model_terms, error_df }`, the last two as resolved.
///
/// # Errors
/// Throws an `Error` carrying `code`: `parameter_out_of_range` (with
/// `parameter` `"k"`, `"p"`, `"n_replicates"` or `"model_terms"`) for `k = 0`,
/// `p >= k`, no replicates, or a term count outside `1..=2^(k-p) − 1`;
/// `parameter_out_of_range` too unless `effect_size` and `sigma` are positive
/// (`exclusive_min` 0) and `alpha` is strictly between 0 and 1
/// (`exclusive_min` 0, `exclusive_max` 1); `value_not_finite` if one of those
/// three is NaN or ±Infinity; `no_error_degrees_of_freedom` (with `terms`, `runs`) when the model
/// uses every degree of freedom -- an unreplicated full model -- so no effect
/// can be tested.
///
/// # Arguments
/// * `k` — total number of factors
/// * `p` — number of generators (p=0 = full factorial)
/// * `n_replicates` — number of replicates
/// * `effect_size` — detectable effect δ (in response units)
/// * `sigma` — process standard deviation σ
/// * `alpha` — type-I error rate (e.g. 0.05)
/// * `model_terms` — terms in the fitted model besides the mean, or its name (optional)
#[wasm_bindgen(unchecked_return_type = "PowerDto")]
pub fn two_level_factorial_power(
    k: f64,
    p: f64,
    n_replicates: f64,
    effect_size: f64,
    sigma: f64,
    alpha: f64,
    #[wasm_bindgen(
        unchecked_optional_param_type = "number | \"main_effects\" | \"two_factor\" | \"full\" | null"
    )]
    model_terms: Option<JsValue>,
) -> Result<JsValue, JsValue> {
    // The bounds `power::two_level_factorial_power` checks these against.
    let k = whole(k, "k", 1, None).map_err(js_err)?;
    let p = whole(p, "p", 0, k.checked_sub(1)).map_err(js_err)?;
    let n_replicates = whole(n_replicates, "n_replicates", 1, None).map_err(js_err)?;
    let model = power_model(model_terms).map_err(js_err)?;
    let analysis = crate::power::two_level_factorial_analysis(
        k,
        p,
        n_replicates,
        effect_size,
        sigma,
        alpha,
        model,
    )
    .map_err(js_err)?;
    to_js(&PowerDto {
        power: analysis.power,
        runs: analysis.runs,
        model_terms: analysis.model_terms,
        error_df: analysis.error_df,
    })
}

/// What a power request's `model_terms` held.
enum ModelArg {
    /// Left out, `undefined` or `null`.
    Absent,
    Number(f64),
    Text(String),
    /// Anything else (a boolean, an object, ...).
    Other,
}

impl ModelArg {
    fn of(value: Option<JsValue>) -> Self {
        match value.filter(|v| !v.is_null() && !v.is_undefined()) {
            None => Self::Absent,
            Some(v) => match (v.as_f64(), v.as_string()) {
                (Some(n), _) => Self::Number(n),
                (None, Some(text)) => Self::Text(text),
                (None, None) => Self::Other,
            },
        }
    }
}

/// The model a power request names: a term count, a name, or (absent) the
/// full model.
fn power_model(value: Option<JsValue>) -> Result<crate::power::PowerModel, WireError> {
    power_model_of(ModelArg::of(value))
}

fn power_model_of(arg: ModelArg) -> Result<crate::power::PowerModel, WireError> {
    use crate::power::PowerModel;
    match arg {
        ModelArg::Absent => Ok(PowerModel::Full),
        ModelArg::Number(count) => whole(count, "model_terms", 1, None).map(PowerModel::Terms),
        ModelArg::Text(name) => named("model_terms", &name, &POWER_MODELS),
        ModelArg::Other => Err(WireError::malformed_input(
            "model_terms",
            "model_terms must be a number of terms or one of \"main_effects\", \
             \"two_factor\", \"full\""
                .to_string(),
        )),
    }
}

// ── Wire-schema strictness tests ─────────────────────────────────────

#[cfg(test)]
mod dto_strictness_tests {
    use serde_json::json;

    #[test]
    fn response_spec_rejects_unknown_keys() {
        match serde_json::from_value::<super::ResponseSpecInput>(json!({
            "goal": "maximize", "lower": 0.0, "target": 1.0, "upper": 2.0,
            "s1": 1.0, "s2": 1.0, "weight": 2.0
        })) {
            Ok(_) => panic!("unknown key must be rejected"),
            Err(e) => assert!(e.to_string().contains("unknown field"), "{e}"),
        }
    }

    #[test]
    fn fractional_info_dto_wire_shape() {
        // Pin the JSON wire shape documented in the npm README.
        let info = crate::design::factorial::fractional_factorial_info(7, 3).expect("supported");
        let dto = super::FractionalInfoDto::from(info);
        assert_eq!(
            serde_json::to_value(&dto).expect("serializable"),
            json!({
                "k": 7,
                "p": 3,
                "resolution": "IV",
                "defining_relation": "I=ABCE=BCDF=ACDG=ADEF=BDEG=ABFG=CEFG",
                "generators": ["E=ABC", "F=BCD", "G=ACD"]
            })
        );
    }

    #[test]
    fn fractional_info_dto_resolution_agrees_with_its_own_relation() {
        // The wire record carries both the resolution and the relation it is
        // read from, so a consumer can see them disagree. It must not: the
        // half fractions of six and seven factors are VI and VII, not V.
        let wire: Vec<(usize, usize, String, String)> =
            crate::design::factorial::standard_fractions()
                .into_iter()
                .map(super::FractionalInfoDto::from)
                .map(|dto| (dto.k, dto.p, dto.resolution, dto.defining_relation))
                .collect();
        for (k, p, resolution, relation) in &wire {
            let shortest = relation
                .split('=')
                .skip(1)
                .map(str::len)
                .min()
                .expect("a relation names at least one word");
            let numeral = ["", "I", "II", "III", "IV", "V", "VI", "VII"][shortest];
            assert_eq!(
                resolution, numeral,
                "2^({k}-{p}) sends {resolution} beside {relation}"
            );
        }
        assert!(wire
            .iter()
            .any(|(k, p, r, _)| (*k, *p) == (6, 1) && r == "VI"));
        assert!(wire
            .iter()
            .any(|(k, p, r, _)| (*k, *p) == (7, 1) && r == "VII"));
    }

    /// `model_terms` takes a count or a name; anything else is refused at its
    /// name, an unknown name with the names it knows.
    #[test]
    fn a_power_model_is_a_count_a_name_or_absent() {
        use super::{power_model_of, ModelArg};
        use crate::power::PowerModel::{Full, MainEffects, Terms, TwoFactor};
        assert_eq!(power_model_of(ModelArg::Absent).expect("absent"), Full);
        assert_eq!(
            power_model_of(ModelArg::Number(3.0)).expect("count"),
            Terms(3)
        );
        for (name, model) in [
            ("main_effects", MainEffects),
            ("two_factor", TwoFactor),
            ("full", Full),
        ] {
            assert_eq!(
                power_model_of(ModelArg::Text(name.into())).expect(name),
                model
            );
        }
        let unknown = power_model_of(ModelArg::Text("quadratic".into())).expect_err("unknown");
        assert_eq!(unknown.fields["code"], "unknown_option");
        assert_eq!(unknown.fields["parameter"], "model_terms");
        assert_eq!(unknown.fields["got"], "quadratic");
        assert_eq!(
            unknown.fields["expected"],
            serde_json::json!(["main_effects", "two_factor", "full"])
        );
        let other = power_model_of(ModelArg::Other).expect_err("a boolean");
        assert_eq!(other.fields["code"], "malformed_input");
        assert_eq!(other.fields["parameter"], "model_terms");
        let fraction = power_model_of(ModelArg::Number(2.5)).expect_err("a fraction");
        assert_eq!(fraction.fields["code"], "malformed_input");
    }

    /// A count arriving as a JS number is taken only when it is one.
    #[test]
    fn a_count_must_be_a_whole_number() {
        assert_eq!(super::whole(3.0, "k", 0, None).expect("whole"), 3);
        assert_eq!(super::whole(0.0, "k", 0, None).expect("whole"), 0);
        for bad in [2.9, -0.5] {
            let err = super::whole(bad, "k", 0, None).expect_err("a fraction");
            assert_eq!(
                err.fields,
                serde_json::json!({ "code": "malformed_input", "parameter": "k" })
            );
            assert_eq!(err.message, format!("k must be a whole number, got {bad}"));
        }
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let err = super::whole(bad, "k", 0, None).expect_err("not finite");
            assert_eq!(
                err.fields,
                serde_json::json!({ "code": "value_not_finite", "parameter": "k", "index": null })
            );
        }
    }

    /// A block label is a whole number in range, refused at its position.
    #[test]
    fn a_block_label_is_a_whole_number_refused_at_its_index() {
        assert_eq!(super::block_label(3.0, 0).expect("whole"), 3);
        let fraction = super::block_label(1.5, 4).expect_err("a fraction");
        assert_eq!(
            fraction.fields,
            serde_json::json!({ "code": "malformed_input", "parameter": "blocks", "index": 4 })
        );
        let negative = super::block_label(-1.0, 2).expect_err("negative");
        assert_eq!(negative.fields["code"], "parameter_out_of_range");
        assert_eq!(negative.fields["parameter"], "blocks");
        assert_eq!(negative.fields["index"], 2);
        assert_eq!(negative.fields["min"], 0.0);
    }

    /// A negative count is a value out of range, not a malformed one.
    #[test]
    fn a_negative_count_is_out_of_range() {
        let err = super::whole(-1.0, "k", 2, Some(7)).expect_err("negative");
        assert_eq!(
            err.fields,
            serde_json::json!({
                "code": "parameter_out_of_range",
                "parameter": "k",
                "min": 2.0,
                "max": 7.0,
                "got": -1.0,
            })
        );
        assert_eq!(err.message, "k must be in [2, 7], got -1");
        // Past what a wasm32 `usize` holds: the type's own bound.
        let err = super::whole(5e9, "n_steps", 0, None).expect_err("too large");
        assert_eq!(err.fields["code"], "parameter_out_of_range");
        assert_eq!(err.fields["max"], f64::from(u32::MAX));
        assert_eq!(err.fields["got"], 5e9);
    }

    /// The bounds a binding states for a negative count are the bounds the
    /// function refuses a too-small one with -- read off the function here, so
    /// the two cannot drift apart.
    #[test]
    fn a_negative_count_has_the_bounds_of_the_functions_own_check() {
        use crate::design::ccd::AlphaType;
        use crate::error::DoeError;
        let same = |binding: super::WireError, function: DoeError| {
            let mut expected = super::WireError::from(function).fields;
            assert_eq!(expected["code"], "parameter_out_of_range");
            expected["got"] = serde_json::json!(-1.0);
            assert_eq!(binding.fields, expected);
        };
        let neg = |parameter, min, max| super::whole(-1.0, parameter, min, max).unwrap_err();
        // Every design's factor count: `k: -1` and `k: 0` are one mistake,
        // refused with one code and one range.
        use crate::design::{
            box_behnken::box_behnken,
            ccd::ccd,
            definitive_screening,
            factorial::full_factorial,
            mixture::{simplex_centroid, simplex_lattice, MAX_COMPONENTS},
            plackett_burman::plackett_burman,
            taguchi::taguchi_array,
        };
        same(neg("k", 2, Some(7)), full_factorial(0).unwrap_err());
        same(neg("k", 2, Some(7)), full_factorial(8).unwrap_err());
        same(
            neg("k", 2, Some(6)),
            ccd(0, AlphaType::FaceCentered, 1).unwrap_err(),
        );
        same(neg("k", 3, Some(5)), box_behnken(0, 1).unwrap_err());
        same(neg("k", 2, Some(12)), definitive_screening(0).unwrap_err());
        same(neg("k", 1, Some(19)), plackett_burman(0).unwrap_err());
        same(
            neg("q", 2, Some(MAX_COMPONENTS)),
            simplex_lattice(0, 1).unwrap_err(),
        );
        same(
            neg("q", 2, Some(MAX_COMPONENTS)),
            simplex_centroid(0).unwrap_err(),
        );
        for name in ["L4", "L8", "L9", "L12", "L16", "L18", "L27"] {
            let max = crate::design::taguchi::max_factors(name).expect("a known array");
            same(neg("k", 1, Some(max)), taguchi_array(name, 0).unwrap_err());
        }
        same(
            neg("n_center", 1, Some(crate::design::MAX_CENTER_POINTS)),
            crate::design::ccd::ccd(2, AlphaType::FaceCentered, 0).unwrap_err(),
        );
        same(
            neg("n_center", 1, Some(crate::design::MAX_CENTER_POINTS)),
            crate::design::box_behnken::box_behnken(3, 0).unwrap_err(),
        );
        same(
            neg("m", 1, Some(crate::design::mixture::MAX_DEGREE)),
            crate::design::mixture::simplex_lattice(3, 0).unwrap_err(),
        );
        let design = crate::design::factorial::full_factorial(2).expect("2^2");
        same(
            neg("max_order", 1, None),
            crate::analysis::effects::estimate_effects(&design, &[1.0, 2.0, 3.0, 4.0], 0)
                .unwrap_err(),
        );
        let power =
            |k, p, n| crate::power::two_level_factorial_power(k, p, n, 1.0, 1.0, 0.05, None);
        same(neg("k", 1, None), power(0, 0, 1).unwrap_err());
        same(neg("n_replicates", 1, None), power(3, 0, 0).unwrap_err());
        same(neg("p", 0, Some(2)), power(3, 3, 1).unwrap_err());
    }
}

#[cfg(test)]
mod number_array_tests {
    use super::{numbers_from, Element};

    #[test]
    fn null_in_responses_is_refused_at_its_index_not_read_as_zero() {
        let e = numbers_from(
            "responses",
            [Element::Number(1.0), Element::Other("null".into())],
        )
        .unwrap_err();
        assert_eq!(e.fields["code"], "malformed_input");
        assert_eq!(e.fields["parameter"], "responses");
        assert_eq!(e.fields["index"], 1);
    }

    #[test]
    fn a_non_finite_response_is_value_not_finite_with_its_index() {
        let e = numbers_from("candidates", [3.0, f64::NAN].map(Element::Number)).unwrap_err();
        assert_eq!(e.fields["code"], "value_not_finite");
        assert_eq!(e.fields["index"], 1);
        assert_eq!(
            numbers_from("coded", [0.5, -1.0].map(Element::Number)).unwrap(),
            vec![0.5, -1.0]
        );
    }
}

#[cfg(test)]
mod path_tests {
    //! A value of the wrong type deep inside an argument is refused where it
    //! sits: `parameter` names the field, `index` its array position.

    #[test]
    fn a_bad_cell_in_the_design_is_refused_at_its_row() {
        let err = super::from_json::<Vec<Vec<f64>>>(
            serde_json::json!([[-1.0, -1.0], [1.0, null]]),
            "design",
        )
        .expect_err("null is not a number");
        assert_eq!(err.fields["code"], "malformed_input");
        assert_eq!(err.fields["parameter"], "design[1]");
        assert_eq!(err.fields["index"], 1);
    }

    /// A refusal about one argument names it, beside the values the library
    /// reports: the library cannot know the argument's name, the binding can.
    #[test]
    fn a_shape_refusal_names_its_argument() {
        use crate::error::DoeError;
        let e = super::WireError::from(DoeError::DimensionMismatch {
            parameter: "design",
            index: Some(2),
            expected: 3,
            got: 2,
            counted: "one entry per factor",
        });
        assert_eq!(e.fields["code"], "dimension_mismatch");
        assert_eq!(
            (e.fields["parameter"].as_str(), e.fields["index"].as_u64()),
            (Some("design"), Some(2))
        );
        assert_eq!(
            (e.fields["expected"].as_u64(), e.fields["got"].as_u64()),
            (Some(3), Some(2))
        );
        assert!(e.fields.get("counted").is_none(), "{}", e.fields);
        assert_eq!(
            e.message,
            "design[2]: got 2, expected 3 (one entry per factor)"
        );
        // A variant that names its own parameter keeps it.
        let e = super::WireError::from(DoeError::count_out_of_range("n_center", 1.., 0));
        assert_eq!(e.fields["parameter"], "n_center");
    }

    /// An empty design and a run short of replicates reach JavaScript under the
    /// shared reasons, naming the argument -- and, for the run, its position.
    #[test]
    fn empty_and_short_inputs_use_the_shared_reasons() {
        use crate::analysis::taguchi_sn::{signal_to_noise, SnGoal};
        use crate::design::DesignMatrix;
        let no_factors = DesignMatrix {
            data: vec![vec![], vec![]],
            factor_names: vec![],
        };
        let e = super::WireError::from(
            crate::analysis::rsm::fit_rsm(
                &no_factors,
                &[1.0, 2.0],
                &crate::analysis::rsm::RsmModel::Linear,
            )
            .expect_err("no factors"),
        );
        assert_eq!(
            e.fields,
            serde_json::json!({ "code": "empty_input", "parameter": "factor_names" })
        );
        let e = super::WireError::from(
            signal_to_noise(&[vec![1.0, 2.0], vec![3.0]], SnGoal::NominalIsBest)
                .expect_err("run 1 has one replicate"),
        );
        assert_eq!(
            e.fields,
            serde_json::json!({
                "code": "insufficient_data",
                "parameter": "responses",
                "index": 1,
                "min": 2,
                "got": 1,
            })
        );
    }
}

#[cfg(test)]
mod code_catalog_tests {
    use super::*;

    /// Every reason has its example: a new variant fails to compile here
    /// until it has one, so the catalog cannot leave it out.
    #[test]
    fn every_reason_has_an_example() {
        let mut seen = [false; 21];
        for e in DoeError::examples() {
            let i = match e {
                DoeError::ParameterOutOfRange { .. } => 0,
                DoeError::ValueNotFinite { .. } => 1,
                DoeError::EmptyInput { .. } => 2,
                DoeError::InsufficientData { .. } => 3,
                DoeError::UnsupportedFraction { .. } => 4,
                DoeError::UnknownArray { .. } => 5,
                DoeError::DimensionMismatch { .. } => 6,
                DoeError::UnknownEffect { .. } => 7,
                DoeError::EffectOutsideDesign { .. } => 8,
                DoeError::NotTwoLevelCoded { .. } => 9,
                DoeError::AliasedEffects { .. } => 10,
                DoeError::PartiallyAliasedEffects { .. } => 11,
                DoeError::OverSpecifiedModel { .. } => 12,
                DoeError::NoErrorDegreesOfFreedom { .. } => 13,
                DoeError::SingularModel => 14,
                DoeError::InvalidCodingRange { .. } => 15,
                DoeError::NonPositiveResponse { .. } => 16,
                DoeError::InvalidDesirabilityLimits { .. } => 17,
                DoeError::NoWeightedResponse => 18,
                DoeError::UnsupportedBlocking { .. } => 19,
                DoeError::NotAComposition { .. } => 20,
            };
            assert!(!seen[i], "two examples of reason {i}");
            seen[i] = true;
        }
        assert!(seen.iter().all(|s| *s), "a reason without an example");
        let catalog = code_catalog();
        // `value_not_finite` comes from both lists, once.
        assert_eq!(
            catalog
                .refusals
                .iter()
                .filter(|r| r.code == "value_not_finite")
                .count(),
            1
        );
        let limits = catalog
            .refusals
            .iter()
            .find(|r| r.code == "invalid_desirability_limits")
            .expect("listed");
        assert!(
            limits.fields.contains(&"parameter".to_string()),
            "{limits:?}"
        );
    }

    /// The README's code tables list exactly the published vocabulary, so the
    /// tables and `codes()` cannot drift apart.
    #[test]
    fn the_readme_documents_every_code_and_no_other() {
        let readme = include_str!("../README.md");
        let mut documented = std::collections::BTreeSet::new();
        let mut in_table = false;
        for line in readme.lines() {
            if line.starts_with("| `code` |") {
                in_table = true;
                continue;
            }
            if !line.starts_with('|') {
                in_table = false;
                continue;
            }
            if in_table && !line.starts_with("|---") {
                let first = line.split('|').nth(1).expect("a cell");
                for code in first.split('·') {
                    documented.insert(code.trim().trim_matches('`').to_string());
                }
            }
        }
        let catalog = code_catalog();
        let published: std::collections::BTreeSet<String> = catalog
            .refusals
            .iter()
            .map(|r| r.code.clone())
            .chain(catalog.violations.iter().map(|v| v.code.clone()))
            .collect();
        assert_eq!(documented, published);
    }
}

/// The closed string vocabularies of the binding, as JSON Schema built from
/// the tables it parses and prints them from (the engine card's schemas;
/// tests only).
#[cfg(test)]
mod card_schema {
    use schemars::{Schema, SchemaGenerator};

    use crate::design::PointType;
    use crate::engine_card::string_enum;

    pub(super) fn names<T>(table: &[(&'static str, T)]) -> Schema {
        string_enum(table.iter().map(|(n, _)| *n))
    }

    pub(super) fn point_types(_: &mut SchemaGenerator) -> Schema {
        let all = [
            PointType::Factorial,
            PointType::Axial,
            PointType::Center,
            PointType::Edge,
        ];
        // A new variant fails to compile here until the list above has it.
        for t in all {
            match t {
                PointType::Factorial | PointType::Axial | PointType::Center | PointType::Edge => {}
            }
        }
        let item = string_enum(all.iter().map(|t| t.name())).to_value();
        Schema::try_from(serde_json::json!({ "type": "array", "items": item }))
            .expect("an object is a schema")
    }

    /// A name of a model, the names of its terms, or nothing.
    pub(super) fn rsm_model() -> Schema {
        let terms = serde_json::json!({ "type": "array", "items": { "type": "string" } });
        Schema::try_from(serde_json::json!({
            "anyOf": [names(&super::RSM_MODELS).to_value(), terms, { "type": "null" }]
        }))
        .expect("an object is a schema")
    }

    pub(super) fn goal(_: &mut SchemaGenerator) -> Schema {
        names(&super::GOALS)
    }
}

#[cfg(test)]
mod engine_card_tests {
    //! The engine card's operations are this binding's exports, and the
    //! schemas it points at are generated from the types they read and return.

    use super::*;
    use crate::engine_card::{arg, optional, string_enum, Schemas};

    fn schemas() -> Schemas {
        let s = Schemas::new();
        let num = || s.of::<f64>();
        let numbers = || s.of::<Vec<f64>>();
        let matrix = || s.of::<Vec<Vec<f64>>>();
        let names = || s.of::<Vec<String>>();
        let design = || s.of::<DesignMatrixDto>();
        for id in ["full_factorial", "definitive_screening", "plackett_burman"] {
            s.op(id, vec![arg("k", num())], design());
        }
        s.op(
            "randomize_runs",
            vec![
                arg("design", matrix()),
                arg("factor_names", names()),
                arg("seed", num()),
                optional("blocks", s.of::<Option<Vec<u32>>>()),
            ],
            s.of::<RandomizedDesignDto>(),
        );
        s.op(
            "blocked_factorial",
            vec![arg("k", num()), arg("n_blocks", num())],
            s.of::<BlockedDesignDto>(),
        );
        s.op("standard_blockings", vec![], s.of::<Vec<BlockingDto>>());
        s.op(
            "ccd",
            vec![
                arg("k", num()),
                arg("design_type", card_schema::names(&ALPHA_TYPES)),
                arg("n_center", num()),
            ],
            s.of::<ClassifiedDesignDto>(),
        );
        s.op(
            "box_behnken",
            vec![arg("k", num()), arg("n_center", num())],
            s.of::<ClassifiedDesignDto>(),
        );
        s.op(
            "taguchi_array",
            vec![
                arg(
                    "name",
                    string_enum(crate::design::taguchi::ARRAY_NAMES.iter().copied()),
                ),
                arg("k", num()),
            ],
            design(),
        );
        s.op(
            "fractional_factorial",
            vec![arg("k", num()), arg("p", num())],
            design(),
        );
        s.op(
            "fractional_factorial_info",
            vec![arg("k", num()), arg("p", num())],
            s.of::<FractionalInfoDto>(),
        );
        s.op(
            "standard_fractions",
            vec![],
            s.of::<Vec<FractionalInfoDto>>(),
        );
        s.op(
            "simplex_lattice",
            vec![arg("q", num()), arg("m", num())],
            design(),
        );
        s.op("simplex_centroid", vec![arg("q", num())], design());
        let data = || {
            vec![
                arg("design", matrix()),
                arg("responses", numbers()),
                arg("factor_names", names()),
            ]
        };
        let mut anova = data();
        anova.push(arg("effect_names", names()));
        anova.push(optional("blocks", s.of::<Option<Vec<u32>>>()));
        s.op("doe_anova", anova, s.of::<DoeAnovaResultDto>());
        let mut fit = data();
        fit.push(arg("effect_names", names()));
        fit.push(optional("blocks", s.of::<Option<Vec<u32>>>()));
        s.op("fit_least_squares", fit, s.of::<LeastSquaresFitDto>());
        s.op(
            "signal_to_noise",
            vec![
                arg("responses", matrix()),
                arg("goal", card_schema::names(&SN_GOALS)),
            ],
            numbers(),
        );
        let mut effects = data();
        effects.push(arg("max_order", num()));
        s.op(
            "estimate_effects",
            effects,
            s.of::<EstimateEffectsResultDto>(),
        );
        let rsm_model = || optional("model", card_schema::rsm_model());
        let mut rsm = data();
        rsm.push(rsm_model());
        s.op("fit_rsm", rsm, s.of::<RsmFitDto>());
        s.op(
            "rsm_predict",
            vec![
                arg("coefficients", numbers()),
                arg("factor_names", names()),
                arg("coded", numbers()),
                rsm_model(),
            ],
            numbers(),
        );
        let mut mixture = data();
        mixture.push(arg("model", card_schema::names(&MIXTURE_MODELS)));
        s.op("fit_mixture", mixture, s.of::<MixtureFitDto>());
        s.op(
            "mixture_predict",
            vec![
                arg("coefficients", numbers()),
                arg("component_count", num()),
                arg("model", card_schema::names(&MIXTURE_MODELS)),
                arg("compositions", numbers()),
            ],
            numbers(),
        );
        s.op(
            "steepest_ascent",
            vec![
                arg("coefficients", numbers()),
                arg("factor_names", names()),
                arg("n_steps", num()),
                arg("step_size", num()),
                rsm_model(),
            ],
            s.of::<SteepestAscentResultDto>(),
        );
        s.op(
            "desirability",
            vec![
                arg("specs", s.of::<Vec<ResponseSpecInput>>()),
                arg("responses", numbers()),
            ],
            s.of::<DesirabilityResultDto>(),
        );
        s.op(
            "optimize_desirability",
            vec![
                arg("specs", s.of::<Vec<ResponseSpecInput>>()),
                arg("candidates", numbers()),
            ],
            s.of::<DesirabilityOptimumDto>(),
        );
        let model = schemars::Schema::try_from(serde_json::json!({
            "description": "A number of model terms, a named model, or absent for the full model.",
            "anyOf": [
                { "type": "integer", "minimum": 1 },
                card_schema::names(&POWER_MODELS).to_value(),
                { "type": "null" }
            ]
        }))
        .expect("an object is a schema");
        s.op(
            "two_level_factorial_power",
            vec![
                arg("k", num()),
                arg("p", num()),
                arg("n_replicates", num()),
                arg("effect_size", num()),
                arg("sigma", num()),
                arg("alpha", num()),
                optional("model_terms", model),
            ],
            s.of::<PowerDto>(),
        );
        s
    }

    #[test]
    fn the_schemas_are_generated_from_the_binding_types() {
        schemas().check("u-doe WebAssembly operations");
    }

    #[test]
    fn every_export_is_a_card_operation_with_its_arguments() {
        let s = schemas();
        s.check_exports(include_str!("wasm.rs"));
        s.check_card();
    }

    /// No operation reads a clock or draws a random number, so each returns
    /// the same result for the same arguments.
    #[test]
    fn the_crate_reads_no_clock_and_no_randomness() {
        assert_eq!(
            crate::engine_card::clock_and_entropy_uses(),
            Vec::<(String, &str)>::new()
        );
    }
}
