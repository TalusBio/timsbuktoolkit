//! `#[derive(ScoreBlock)]` -- projects a "score block" struct's fields into its
//! Parquet surface (the `ScoreBlock` trait's `column_schema`/`columns`), the
//! set-level ML feature-name walks (also on the trait), and the two ML feature
//! *value* lanes, which are INHERENT `[f64; N]` methods sized by inherent
//! `LINEAR_LEN`/`NONLINEAR_LEN` consts. All of it is walked off the one field
//! list, so the projections cannot desync the way a hand-maintained
//! `macro_rules!` invocation could.
//!
//! The lane values are inherent, not trait methods, on purpose: `fn f(&self) ->
//! [f64; Self::LEN]` in a trait needs unstable `generic_const_exprs`, while the
//! same signature on a concrete type is stable -- and inherent consts compose
//! (`Fields::LINEAR_LEN = A::LINEAR_LEN + B::LINEAR_LEN`), which is what lets
//! each block retain a compile-time width while the run selects operations.
//!
//! The same derive covers LEAF blocks (fields are scalars/arrays annotated
//! `#[feat(...)]`) and COMPOSITIONS of blocks (fields annotated `#[block]`,
//! which delegate every walk to the nested type and sum its width consts), so
//! there is one mechanism, not two.
//!
//! See [`macro@ScoreBlock`] for the `#[feat(...)]` / `#[block]` field grammar.

use proc_macro2::TokenStream;
use quote::{
    format_ident,
    quote,
};
use syn::spanned::Spanned;
use syn::{
    Data,
    DeriveInput,
    Error,
    Expr,
    Fields,
    Ident,
    Result,
    Type,
};

/// The scalar generators a `#[feat(...)]` field list may name.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Generator {
    Raw,
    Log2,
    Ln1p,
    Abs,
    Round,
    Isna,
}

impl Generator {
    fn parse(ident: &Ident) -> Result<Self> {
        match ident.to_string().as_str() {
            "raw" => Ok(Generator::Raw),
            "log2" => Ok(Generator::Log2),
            "ln1p" => Ok(Generator::Ln1p),
            "abs" => Ok(Generator::Abs),
            "round" => Ok(Generator::Round),
            "isna" => Ok(Generator::Isna),
            other => Err(Error::new(
                ident.span(),
                format!(
                    "unknown `#[feat(...)]` generator `{other}`; expected one of raw, log2, ln1p, abs, round, isna"
                ),
            )),
        }
    }

    /// Suffix appended to the bare field name to form the emitted feature name.
    ///
    /// This is the ONLY suffix table, and [`Generator::apply`] is the only
    /// arithmetic table; the two are read together at each generator site, so
    /// a name and the value under it are emitted from one match arm apiece.
    fn name_suffix(self) -> &'static str {
        match self {
            Generator::Raw => "",
            Generator::Log2 => "_log2",
            Generator::Ln1p => "_ln1p",
            Generator::Abs => "_abs",
            Generator::Round => "_round",
            Generator::Isna => "_isna",
        }
    }

    /// This generator's arithmetic, applied to an already-`f64` expression.
    /// `isna` is the only non-arithmetic one: a missingness indicator, so it is
    /// BY CONSTRUCTION never NaN, unlike `abs` which passes non-finites through.
    fn apply(self, x: TokenStream) -> TokenStream {
        match self {
            Generator::Raw => x,
            Generator::Log2 => quote! { (#x).log2() },
            Generator::Ln1p => quote! { (#x).ln_1p() },
            Generator::Abs => quote! { (#x).abs() },
            Generator::Round => quote! { (#x).round() },
            Generator::Isna => quote! { if (#x).is_finite() { 0.0 } else { 1.0 } },
        }
    }
}

/// Which feature lane a `#[feat(...)]` field's generators are routed into.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Lane {
    Linear,
    Nonlinear,
}

impl Lane {
    /// The lane's three member names, in the order the emitted code needs
    /// them: the width const, the inherent value-array method, and the
    /// `ScoreBlock` name walk. Kept as one table so a `#[block]` field's
    /// delegation cannot mix a lane's const with the other lane's method.
    fn members(self) -> (Ident, Ident, Ident) {
        let (len, array, names) = match self {
            Lane::Linear => ("LINEAR_LEN", "linear_feature_array", "linear_feature_names"),
            Lane::Nonlinear => (
                "NONLINEAR_LEN",
                "nonlinear_feature_array",
                "nonlinear_feature_names",
            ),
        };
        (
            format_ident!("{len}"),
            format_ident!("{array}"),
            format_ident!("{names}"),
        )
    }

    /// The positional range const of a `#[block]` field in this lane:
    /// `{FIELD}_LINEAR` or `{FIELD}_NONLINEAR`.
    fn range_const(self, field: &Ident) -> Ident {
        let lane = match self {
            Lane::Linear => "LINEAR",
            Lane::Nonlinear => "NONLINEAR",
        };
        format_ident!("{}_{lane}", field.to_string().to_uppercase())
    }
}

/// The scalar element types a field may declare.
#[derive(Clone, Copy)]
enum Scalar {
    F32,
    F64,
    U8,
    U32,
    Bool,
}

impl Scalar {
    fn from_type(ty: &Type) -> Option<Self> {
        let Type::Path(tp) = ty else { return None };
        let ident = tp.path.get_ident()?;
        match ident.to_string().as_str() {
            "f32" => Some(Scalar::F32),
            "f64" => Some(Scalar::F64),
            "u8" => Some(Scalar::U8),
            "u32" => Some(Scalar::U32),
            "bool" => Some(Scalar::Bool),
            _ => None,
        }
    }

    /// Method name shared by `SchemaSink`/`ColSink` for this scalar type
    /// (e.g. `SchemaSink::f32`, `ColSink::f32`).
    fn sink_method(self) -> Ident {
        let name = match self {
            Scalar::F32 => "f32",
            Scalar::F64 => "f64",
            Scalar::U8 => "u8",
            Scalar::U32 => "u32",
            Scalar::Bool => "bool",
        };
        format_ident!("{name}")
    }

    /// The scalar's own type, as tokens (e.g. `f32`) -- used to reconstruct a
    /// field's type for the generated `sample()`'s `BlockFixture` turbofish.
    fn type_tokens(self) -> TokenStream {
        match self {
            Scalar::F32 => quote! { f32 },
            Scalar::F64 => quote! { f64 },
            Scalar::U8 => quote! { u8 },
            Scalar::U32 => quote! { u32 },
            Scalar::Bool => quote! { bool },
        }
    }

    /// `self.#ident` widened to the `f64` every feature-array slot holds.
    /// `bool` has no direct `as f64` cast (`error[E0606]`), so it goes through
    /// `u8` and lands as the usual 0.0/1.0 indicator.
    fn to_f64_expr(self, ident: &Ident) -> TokenStream {
        match self {
            Scalar::Bool => quote! { self.#ident as u8 as f64 },
            _ => quote! { self.#ident as f64 },
        }
    }
}

/// A field's shape: scalar, or a fixed-size `[f32; N]` array (`N` is an
/// arbitrary expression, emitted verbatim).
enum FieldShape {
    Scalar(Scalar),
    Array { len: Expr, element: Scalar },
}

impl FieldShape {
    /// The field's type, as tokens -- `f32`/`f64`/... for a scalar,
    /// `[f32; N]` for an array (reassembled from the parsed `len`).
    fn type_tokens(&self) -> TokenStream {
        match self {
            FieldShape::Scalar(scalar) => scalar.type_tokens(),
            FieldShape::Array { len, element } => {
                let ty = element.type_tokens();
                quote! { [#ty; #len] }
            }
        }
    }

    fn from_type(ty: &Type) -> Result<Self> {
        if let Some(scalar) = Scalar::from_type(ty) {
            return Ok(FieldShape::Scalar(scalar));
        }
        if let Type::Array(arr) = ty {
            let element = Scalar::from_type(&arr.elem)
                .filter(|s| matches!(s, Scalar::F32 | Scalar::F64))
                .ok_or_else(|| {
                    Error::new(ty.span(), "array fields must have element type f32 or f64")
                })?;
            return Ok(FieldShape::Array {
                len: arr.len.clone(),
                element,
            });
        }
        Err(Error::new(
            ty.span(),
            "unsupported field type; expected one of f32, f64, u8, u32, bool, or [f32; N]",
        ))
    }
}

/// One generator as written in a `#[feat(...)]` list: the parsed variant plus
/// the token it came from, kept so diagnostics can echo the user's own
/// spelling and point at the offending token instead of the field name.
struct GeneratorSpec {
    generator: Generator,
    ident: Ident,
}

/// Parsed `#[feat(...)]` attribute contents: the requested generators plus
/// the optional `linear = <bool>` lane override.
struct FeatureAttr {
    optional: bool,
    generators: Vec<GeneratorSpec>,
    linear: bool,
    names: Option<syn::Path>,
    indices: Option<syn::Path>,
}

/// Parses `#[feat(gen, gen, ..., linear = <bool>)]`: a comma-separated
/// list of distinct generator names plus an optional `linear = <bool>` item,
/// which may appear anywhere in the list.
fn parse_feature_attr(attr: &syn::Attribute) -> Result<FeatureAttr> {
    let mut optional = false;
    let mut generators: Vec<GeneratorSpec> = Vec::new();
    let mut linear: Option<bool> = None;
    let mut names = None;
    let mut indices = None;

    attr.parse_nested_meta(|meta| {
        if meta.path.is_ident("optional") {
            if optional {
                return Err(meta.error("duplicate optional"));
            }
            optional = true;
            return Ok(());
        }
        if meta.path.is_ident("indices") {
            if indices.is_some() {
                return Err(meta.error("duplicate indices"));
            }
            indices = Some(meta.value()?.parse()?);
            return Ok(());
        }
        if meta.path.is_ident("names") {
            if names.is_some() {
                return Err(meta.error("duplicate names"));
            }
            names = Some(meta.value()?.parse()?);
            return Ok(());
        }
        if meta.path.is_ident("linear") {
            if linear.is_some() {
                return Err(meta.error("duplicate `linear = ...` in #[feat(...)]"));
            }
            let value = meta.value()?;
            let lit: syn::LitBool = value.parse()?;
            linear = Some(lit.value);
            return Ok(());
        }
        let Some(ident) = meta.path.get_ident() else {
            return Err(meta.error("expected a generator name or `linear = <bool>`"));
        };
        let generator = Generator::parse(ident)?;
        // A repeat would emit the same feature name twice; the sinks would
        // happily accept the duplicate column.
        if generators.iter().any(|g| g.generator == generator) {
            return Err(Error::new(
                ident.span(),
                format!("duplicate `#[feat(...)]` generator `{ident}`"),
            ));
        }
        generators.push(GeneratorSpec {
            generator,
            ident: ident.clone(),
        });
        Ok(())
    })?;

    if optional && generators.is_empty() {
        return Err(syn::Error::new(
            attr.span(),
            "optional requires a feature generator",
        ));
    }
    Ok(FeatureAttr {
        optional: optional || generators.iter().any(|g| g.generator == Generator::Isna),
        generators,
        linear: linear.unwrap_or(true),
        names,
        indices,
    })
}

/// What a field contributes to the six generated walks.
enum FieldKind {
    /// A scalar/array the struct owns outright: this struct emits its Parquet
    /// column and (if `#[feat(...)]`) projects its lane values itself.
    Leaf {
        shape: FieldShape,
        /// `None` => column-only field (no `#[feat(...)]`).
        feature: Option<FeatureAttr>,
    },
    /// `#[block]`: the field's own type is a `ScoreBlock`, so every walk
    /// DELEGATES to it -- widths sum its consts, lane arrays splice its arrays
    /// in, and the column/name walks call straight through.
    Block { ty: Type },
}

/// One named field of the derived struct, with its parsed contribution.
struct Field {
    ident: Ident,
    kind: FieldKind,
}

fn collect_fields(input: &DeriveInput) -> Result<Vec<Field>> {
    let Data::Struct(data) = &input.data else {
        return Err(Error::new(
            input.span(),
            "#[derive(ScoreBlock)] only supports structs with named fields",
        ));
    };
    let Fields::Named(named) = &data.fields else {
        return Err(Error::new(
            input.span(),
            "#[derive(ScoreBlock)] only supports structs with named fields",
        ));
    };

    let mut fields = Vec::with_capacity(named.named.len());
    for f in &named.named {
        let ident = f
            .ident
            .clone()
            .ok_or_else(|| Error::new(f.span(), "tuple struct fields are not supported"))?;

        let feature_attrs: Vec<&syn::Attribute> = f
            .attrs
            .iter()
            .filter(|a| a.path().is_ident("feat"))
            .collect();

        if let Some(block_attr) = f.attrs.iter().find(|a| a.path().is_ident("block")) {
            block_attr
                .meta
                .require_path_only()
                .map_err(|_| Error::new(block_attr.span(), "`#[block]` takes no arguments"))?;
            if let Some(feat) = feature_attrs.first() {
                return Err(Error::new(
                    feat.span(),
                    "a `#[block]` field delegates every projection to its own type; \
                     `#[feat(...)]` belongs on that type's fields instead",
                ));
            }
            fields.push(Field {
                ident,
                kind: FieldKind::Block { ty: f.ty.clone() },
            });
            continue;
        }

        let shape = FieldShape::from_type(&f.ty)?;

        let feature = match feature_attrs.as_slice() {
            [] => None,
            [attr] => {
                let parsed = parse_feature_attr(attr)?;
                if parsed.generators.is_empty() {
                    return Err(Error::new(
                        attr.span(),
                        "#[feat(...)] requires at least one generator",
                    ));
                }
                if (parsed.names.is_some() || parsed.indices.is_some())
                    && !matches!(shape, FieldShape::Array { .. })
                {
                    return Err(Error::new(
                        attr.span(),
                        "names/indices require an array field",
                    ));
                }
                Some(parsed)
            }
            [_, dup, ..] => {
                return Err(Error::new(
                    dup.span(),
                    "duplicate #[feat(...)] attribute on field",
                ));
            }
        };

        fields.push(Field {
            ident,
            kind: FieldKind::Leaf { shape, feature },
        });
    }
    Ok(fields)
}

/// Emits the `SchemaSink`/`ColSink` calls shared by `column_schema` and
/// `columns` (every field is a parquet column -- or, for `#[block]`, a whole
/// run of them -- feature-routed or not).
fn schema_and_column_calls(fields: &[Field]) -> (Vec<TokenStream>, Vec<TokenStream>) {
    let mut schema_calls = Vec::with_capacity(fields.len());
    let mut column_calls = Vec::with_capacity(fields.len());

    for field in fields {
        let ident = &field.ident;
        let name = ident.to_string();
        match &field.kind {
            FieldKind::Leaf {
                shape: FieldShape::Scalar(scalar),
                ..
            } => {
                let method = scalar.sink_method();
                schema_calls.push(quote! { out.#method(#name); });
                column_calls.push(quote! { out.#method(#name, self.#ident); });
            }
            FieldKind::Leaf {
                shape: FieldShape::Array { len, element },
                ..
            } => {
                let method = format_ident!("{}_array", element.type_tokens().to_string());
                schema_calls.push(quote! { out.#method(#name, #len); });
                column_calls.push(quote! { out.#method(#name, &self.#ident); });
            }
            FieldKind::Block { ty } => {
                schema_calls.push(quote! {
                    <#ty as crate::scoring::blocks::ScoreBlock>::column_schema(out);
                });
                column_calls.push(quote! {
                    crate::scoring::blocks::ScoreBlock::columns(&self.#ident, out);
                });
            }
        }
    }

    (schema_calls, column_calls)
}

/// One feature lane's codegen: the width const's terms, the statements that
/// fill the `[f64; LEN]` value array, and the set-level name pushes.
struct LaneCode {
    /// Summands of the lane's `LEN` const -- `1usize` per scalar generator,
    /// the selected array width (or its symbolic storage length when unselected)
    /// per array generator, and the nested
    /// block's own `LEN` const per `#[block]` field.
    len_terms: Vec<TokenStream>,
    /// Writes into `out` at the running `at` cursor; each advances `at` by
    /// exactly the term it contributed to `len_terms`, in the same order.
    fills: Vec<TokenStream>,
    /// `NameSink` pushes, in the same order as `fills`.
    name_calls: Vec<TokenStream>,
    /// One positional range per `#[block]` field: its const name and the
    /// range expression over this lane's value array.
    block_ranges: Vec<(Ident, TokenStream)>,
}

/// Emits the value-array fills, the width terms, and the `NameSink` calls for
/// one feature lane. All three walk the field list once, in one loop, so they
/// are index-for-index aligned by construction.
fn lane_code(fields: &[Field], lane: Lane) -> Result<LaneCode> {
    let mut code = LaneCode {
        len_terms: Vec::new(),
        fills: Vec::new(),
        name_calls: Vec::new(),
        block_ranges: Vec::new(),
    };

    for field in fields {
        let ident = &field.ident;
        let name = ident.to_string();

        // A `#[block]` field contributes to BOTH lanes (its own type decides
        // what lands in each), so it is handled before the lane filter.
        let (shape, generators, names, indices, optional) = match &field.kind {
            FieldKind::Block { ty } => {
                let (len_const, array_method, names_method) = lane.members();
                let prior = &code.len_terms;
                let start = quote! { 0usize #( + #prior )* };
                code.block_ranges.push((
                    lane.range_const(ident),
                    quote! { #start..#start + <#ty>::#len_const },
                ));
                code.len_terms.push(quote! { <#ty>::#len_const });
                code.fills.push(quote! {
                    {
                        let block = self.#ident.#array_method();
                        out[at..at + block.len()].copy_from_slice(&block);
                        at += block.len();
                    }
                });
                code.name_calls.push(quote! {
                    <#ty as crate::scoring::blocks::ScoreBlock>::#names_method(out);
                });
                continue;
            }
            FieldKind::Leaf { shape, feature } => {
                let Some(feature) = feature else {
                    continue;
                };
                if feature.linear != (lane == Lane::Linear) {
                    continue;
                }
                (
                    shape,
                    &feature.generators,
                    &feature.names,
                    &feature.indices,
                    feature.optional,
                )
            }
        };

        for spec in generators {
            let generator = spec.generator;
            match shape {
                FieldShape::Scalar(scalar) => {
                    let value = generator.apply(scalar.to_f64_expr(ident));
                    if generator == Generator::Isna && generators.len() == 1 {
                        let source = scalar.to_f64_expr(ident);
                        code.fills.push(quote! {
                            assert!(!(#source).is_infinite(), "infinite observation {}", #name);
                        });
                    }
                    // One name, computed once here, used by the name walk; the
                    // value walk is positional, so it cannot name anything
                    // differently -- there is nothing to name.
                    let feat_name = format!("{name}{}", generator.name_suffix());
                    code.len_terms.push(quote! { 1usize });
                    code.fills.push(quote! {
                        out[at] = #value;
                        at += 1;
                    });
                    // NaN can only propagate from a deliberately absent observation.
                    // A finite source producing NaN (e.g. a negative logarithm) is a bug.
                    if matches!(scalar, Scalar::F32 | Scalar::F64) {
                        code.fills.push(quote! {
                            assert!(
                                out[at - 1].is_finite() || (#optional && self.#ident.is_nan()),
                                "invalid feature {} from {}", #feat_name, self.#ident
                            );
                        });
                    }
                    code.name_calls.push(quote! { out.push(#feat_name); });
                }
                FieldShape::Array { len, .. } => {
                    let (elem, suffix) = match generator {
                        Generator::Raw => (quote! { *v as f64 }, ""),
                        Generator::Isna => {
                            let check = (generators.len() == 1).then(|| {
                                quote! {
                                    assert!(!v.is_infinite(), "infinite observation {}", #name);
                                }
                            });
                            (quote! { { #check f64::from(v.is_nan()) } }, "_isna")
                        }
                        _ => {
                            let written = &spec.ident;
                            return Err(Error::new(
                                written.span(),
                                format!(
                                    "generator `{written}` is not supported on array fields; only raw and isna apply"
                                ),
                            ));
                        }
                    };
                    // Field names are identifiers, so the only brace in this
                    // format string is the `{i}` the generated loop fills in.
                    let name_fmt = format!("{name}_{{i}}{suffix}");
                    let width = indices
                        .as_ref()
                        .map_or_else(|| quote! { #len }, |indices| quote! { #indices.len() });
                    let bounds = indices.as_ref().map(|indices| {
                        quote! {
                            let mut i = 0;
                            while i < #indices.len() {
                                assert!(#indices[i] < #len, "feature index exceeds array storage");
                                let mut j = 0;
                                while j < i {
                                    assert!(#indices[i] != #indices[j], "duplicate feature index");
                                    j += 1;
                                }
                                i += 1;
                            }
                        }
                    });
                    let name_check = names.as_ref().map(|names| quote! {
                        assert!(#names.len() == #width, "feature names must match selected width");
                    });
                    code.len_terms
                        .push(quote! { { #bounds #name_check #width } });
                    code.fills.push(if let Some(indices) = indices {
                        quote! { for &i in #indices.iter() {
                            let v = &self.#ident[i]; out[at] = #elem; at += 1;
                        } }
                    } else {
                        quote! {
                            for (k, v) in self.#ident.iter().enumerate() { out[at + k] = #elem; }
                            at += #len;
                        }
                    });
                    if generator == Generator::Raw {
                        code.fills.push(quote! {
                            for (slot, value) in out[at - #width..at].iter().enumerate() {
                                assert!(
                                    value.is_finite() || (#optional && value.is_nan()),
                                    "invalid feature {} slot {}: {}", #name, slot, value
                                );
                            }
                        });
                    }
                    code.name_calls.push(if let Some(names) = names {
                        quote! { for name in #names { out.push(&format!("{}{}", name, #suffix)); } }
                    } else if let Some(indices) = indices {
                        quote! { for &i in #indices.iter() { out.push(&format!(#name_fmt)); } }
                    } else {
                        quote! { for i in 0..#len { out.push(&format!(#name_fmt)); } }
                    });
                }
            }
        }
    }

    Ok(code)
}

/// The inherent `pub const #len_const: usize` + `pub fn #method(&self) ->
/// [f64; Self::#len_const]` pair for one lane. An empty lane skips the cursor
/// entirely (a `let mut at` no statement ever touches is an `unused_mut`).
fn lane_methods(code: &LaneCode, len_const: Ident, method: Ident) -> TokenStream {
    let LaneCode {
        len_terms,
        fills,
        block_ranges,
        ..
    } = code;
    let ranges = block_ranges.iter().map(|(const_name, range)| {
        quote! {
            /// This `#[block]` field's positions in the lane value array, so a
            /// run can select or drop the block without matching names.
            pub const #const_name: ::core::ops::Range<usize> = #range;
        }
    });
    let body = if fills.is_empty() {
        quote! { [0.0f64; Self::#len_const] }
    } else {
        quote! {
            let mut out = [0.0f64; Self::#len_const];
            let mut at = 0usize;
            #(#fills)*
            debug_assert_eq!(at, Self::#len_const);
            out
        }
    };
    quote! {
        /// This lane's feature count -- the sum of one per scalar generator and
        /// the selected array width per array generator, so the lane's width is a compile-time
        /// constant that composes into the whole matrix's width.
        pub const #len_const: usize = 0usize #( + #len_terms )*;

        /// This lane's feature *values*, positionally aligned with the
        /// corresponding `*_feature_names` walk.
        pub fn #method(&self) -> [f64; Self::#len_const] {
            #body
        }

        #(#ranges)*
    }
}

/// Emits one initializer per field for the generated `sample_default()`:
/// `BlockFixture::fixture()` for a leaf, the nested block's own
/// `sample_default()` for a `#[block]`.
fn sample_field_calls(fields: &[Field]) -> Vec<TokenStream> {
    fields
        .iter()
        .map(|field| {
            let ident = &field.ident;
            match &field.kind {
                FieldKind::Leaf { shape, .. } => {
                    let ty = shape.type_tokens();
                    quote! {
                        #ident: <#ty as crate::scoring::blocks::BlockFixture>::fixture()
                    }
                }
                FieldKind::Block { ty } => quote! { #ident: <#ty>::sample_default() },
            }
        })
        .collect()
}

/// Pure codegen entry point: parses the `#[feat(...)]`/`#[block]` grammar off
/// each named field of `input` and emits an `impl ScoreBlock for $Name`
/// (Parquet schema + columns, and the two set-level name walks) plus an
/// inherent impl carrying the two lane width consts, the two `[f64; N]` lane
/// value methods, and `sample_default()`. `sample_default()` stays un-gated
/// (not `#[cfg(test)]`): it is reachable in a normal (non-test) build because
/// `ScoringFields::sample` is used from another crate's test module
/// (`timsseek_cli`), compiled against timsseek's normal build. Unit-testable
/// without a proc-macro context -- see `tests` below.
pub(crate) fn derive_score_block(input: DeriveInput) -> Result<TokenStream> {
    let mut requirement = quote! { None };
    let mut has_requirement = false;
    for attr in input.attrs.iter().filter(|a| a.path().is_ident("score")) {
        attr.parse_nested_meta(|meta| {
            if !meta.path.is_ident("requires") || has_requirement {
                return Err(meta.error("expected one requires(Requirement)"));
            }
            let content;
            syn::parenthesized!(content in meta.input);
            let name: Ident = content.parse()?;
            if !content.is_empty() {
                return Err(content.error("expected one requirement"));
            }
            requirement = quote! { Some(crate::scoring::plan::Requirement::#name) };
            has_requirement = true;
            Ok(())
        })?;
    }
    let fields = collect_fields(&input)?;
    let name = &input.ident;
    let (generics_impl, generics_ty, generics_where) = input.generics.split_for_impl();

    let (schema_calls, column_calls) = schema_and_column_calls(&fields);
    let linear = lane_code(&fields, Lane::Linear)?;
    let nonlinear = lane_code(&fields, Lane::Nonlinear)?;
    let linear_name_calls = &linear.name_calls;
    let nonlinear_name_calls = &nonlinear.name_calls;
    let (linear_len, linear_array, _) = Lane::Linear.members();
    let (nonlinear_len, nonlinear_array, _) = Lane::Nonlinear.members();
    let linear_methods = lane_methods(&linear, linear_len, linear_array);
    let nonlinear_methods = lane_methods(&nonlinear, nonlinear_len, nonlinear_array);
    let sample_calls = sample_field_calls(&fields);
    let columns_ty = format_ident!("{}Columns", name);
    let columns_doc = format!(
        "The Parquet columns of [`{name}`]'s own fields. An array's is the prefix of its elements'."
    );
    let vis = &input.vis;
    let leaves = fields.iter().filter(|field| match &field.kind {
        FieldKind::Leaf { .. } => true,
        FieldKind::Block { .. } => false,
    });
    let leaves: Vec<_> = leaves.map(|field| &field.ident).collect();
    let leaf_names = leaves.iter().map(|ident| ident.to_string());

    Ok(quote! {
        #[doc = #columns_doc]
        #[allow(dead_code)]
        #vis struct #columns_ty {
            #(pub #leaves: &'static str,)*
        }

        impl #generics_impl crate::scoring::blocks::ScoreBlock for #name #generics_ty #generics_where {
            fn requirement() -> Option<crate::scoring::plan::Requirement> {
                #requirement
            }
            fn column_schema(out: &mut crate::scoring::blocks::SchemaSink) {
                #(#schema_calls)*
            }

            fn columns(&self, out: &mut crate::scoring::blocks::ColSink) {
                #(#column_calls)*
            }

            fn linear_feature_names(out: &mut crate::scoring::blocks::NameSink) {
                #(#linear_name_calls)*
            }

            fn nonlinear_feature_names(out: &mut crate::scoring::blocks::NameSink) {
                #(#nonlinear_name_calls)*
            }
        }

        impl #generics_impl #name #generics_ty #generics_where {
            #[allow(dead_code)]
            pub const COLUMNS: #columns_ty = #columns_ty {
                #(#leaves: #leaf_names,)*
            };

            #linear_methods
            #nonlinear_methods

            /// Fixture with every leaf field a fixed constant (see
            /// [`crate::scoring::blocks::BlockFixture`]) and every `#[block]`
            /// field its own `sample_default()`. Transition scaffolding:
            /// un-gated because it is reachable from production code today; a
            /// later task moves this behind `cfg(test)` once that dependency
            /// is gone.
            pub fn sample_default() -> Self {
                Self {
                    #(#sample_calls),*
                }
            }
        }
    })
}

/// Derives `timsseek`'s `ScoreBlock` trait for a struct of named fields, so a
/// score family's Parquet projection and its ML feature projections are all
/// generated from the one field list that defines the struct.
///
/// # Fields and names
///
/// A field's **name is its name**: field `apex_lazyscore` becomes Parquet
/// column `apex_lazyscore` and (if featurized) feature `apex_lazyscore`, with
/// a per-generator suffix appended. Array features may supply explicit names.
///
/// Every field becomes a Parquet column. Fields *without* `#[feat(...)]` are
/// Parquet-column-only: they are emitted by `column_schema`/`columns` and
/// never reach a feature lane. `#[feat(...)]` is what additionally routes a
/// field into the ML matrix.
///
/// Supported LEAF field types: `f32`, `f64`, `u8`, `u32`, `bool`, and
/// `[f32; N]` and `[f64; N]` (`N` may be any const expression; it is emitted verbatim). A
/// field of any other type must be a `#[block]`.
///
/// # `#[block]` -- delegation
///
/// A field marked `#[block]` is itself a `ScoreBlock`, and every walk
/// DELEGATES to it rather than projecting the field: the width consts sum
/// `<FieldTy>::LINEAR_LEN` / `NONLINEAR_LEN`, the lane arrays `copy_from_slice`
/// the field's own arrays in, the Parquet and name walks call straight
/// through, and `sample_default()` fills the field with `<FieldTy>::
/// sample_default()`. That is what lets a *composition* of blocks
/// (`ScoringFields`) be derived from the same one field list as a leaf block,
/// with parquet column order and ML lane order both following the declaration
/// order.
///
/// A `#[block]` field is in BOTH lanes -- which of its own features land in
/// which lane is its own type's business -- so `#[feat(...)]` on a `#[block]`
/// field is rejected. Leaf, `#[block]`, and un-annotated fields may be freely
/// mixed in one struct; each contributes its run of columns/features at its
/// declaration position.
///
/// # `#[feat(...)]` grammar
///
/// ```text
/// #[feat(<generator>, <generator>, ..., linear = <bool>)]
/// ```
///
/// At least one generator is required; repeats are rejected (they would emit
/// the same feature name twice), as is a second `#[feat(...)]` on one field.
/// The generators, and the suffix each appends to the field name:
///
/// | generator | feature name      | value                                  |
/// |-----------|-------------------|----------------------------------------|
/// | `raw`     | `{field}`         | the value itself                       |
/// | `log2`    | `{field}_log2`    | `x.log2()`                             |
/// | `ln1p`    | `{field}_ln1p`    | `x.ln_1p()`                            |
/// | `abs`     | `{field}_abs`     | `x.abs()` (NaN preserved)              |
/// | `round`   | `{field}_round`   | `x.round()`                            |
/// | `isna`    | `{field}_isna`    | `1.0` if absent, else `0.0`        |
///
/// Values are pushed as `f64`. A `bool` field is widened through `u8`, so it
/// lands as the usual 0.0/1.0 indicator.
///
/// A feature must be finite. `optional` allows an absent observation (NaN)
/// to propagate. Requesting an `isna` indicator also declares the field
/// optional. Neither declaration allows infinities or invalid arithmetic.
///
/// The network sees a missing value as the feature's mean, so something must
/// tell the two apart. Fields that are always missing together need one `isna`
/// between them: put it on the first, and `optional` on the rest.
///
/// ## Lanes
///
/// `linear = true` is the **default**: a plain `#[feat(raw)]` field goes to the
/// LINEAR lane (the monotone-transform lane LDA reads). The LDA lane is
/// therefore **opt-out**, not opt-in -- write `linear = false` to route a field
/// to the NONLINEAR lane instead (the tree/GBM lane, which needs no monotone
/// transforms). A field is in exactly one lane; all of its generators go there
/// together.
///
/// ## Array fields
///
/// Array fields accept only `raw` and `isna` -- any other generator is a
/// compile error pointing at the generator token. They fan out to one feature
/// per element, `{field}_0 .. {field}_{N-1}` (and `{field}_{i}_isna` for
/// `isna`), matching the `{field}_{i}` naming their Parquet columns already
/// use.
///
/// `indices = CONST_PATH` selects storage slots in the declared order;
/// `names = CONST_PATH` supplies their feature names (generator suffixes still
/// apply). Indices must be unique and in bounds, and the names must match the
/// selected width; these constraints are checked at compile time. Without
/// indices, all slots are selected. These options affect ML projection only;
/// Parquet still emits every storage slot under its ordinal name.
/// Lane widths count selected slots per generator in their declared lane,
/// independently of the array's storage size.
///
/// # What is generated
///
/// Four `ScoreBlock` trait methods:
///
/// - `column_schema(&mut SchemaSink)` -- Parquet field dtypes/nullability
/// - `columns(&self, &mut ColSink)` -- Parquet values
/// - `linear_feature_names(&mut NameSink)` / `nonlinear_feature_names(&mut NameSink)`
///
/// and, on an INHERENT impl, the lane value surface:
///
/// - `pub const LINEAR_LEN: usize` / `pub const NONLINEAR_LEN: usize`
/// - `pub fn linear_feature_array(&self) -> [f64; Self::LINEAR_LEN]`
/// - `pub fn nonlinear_feature_array(&self) -> [f64; Self::NONLINEAR_LEN]`
/// - per `#[block]` field, `pub const {FIELD}_LINEAR` / `{FIELD}_NONLINEAR`:
///   `Range<usize>`, the field's positions in each lane array. Nested blocks
///   compose by offset; a run drops a block by range, never by name.
///
/// The lane values are inherent because `-> [f64; Self::LEN]` in a *trait*
/// needs unstable `generic_const_exprs`. Inherent, the width is a plain
/// compile-time constant that composes: a set of blocks sums their consts to
/// get the whole feature matrix's width, with no runtime length bookkeeping.
///
/// The name walk stays dynamic (`NameSink`) -- an array field's `{field}_{i}`
/// fan-out is a loop over a const *path*, which no macro can unroll.
///
/// A lane's value array and its name walk are emitted from the same single
/// pass over the field list, so entry `j` of the array is always the feature
/// named `j` -- they cannot desync.
///
/// Plus a public inherent `fn sample_default() -> Self` on the struct, filling
/// every leaf field from `BlockFixture::fixture()` -- a fixed, finite, non-zero
/// constant per type -- and every `#[block]` field from its own
/// `sample_default()`. It is deliberately not `#[cfg(test)]`; see
/// `derive_score_block`.
///
/// # Example
///
/// ```ignore
/// #[derive(Debug, Clone, Copy, ScoreBlock)]
/// pub struct MyScores {
///     /// LINEAR lane (default), feature `intensity_log2`.
///     #[feat(log2)]
///     pub intensity: f32,
///     /// NONLINEAR lane, features `charge` and `charge_isna`.
///     #[feat(raw, isna, linear = false)]
///     pub charge: f32,
///     /// LINEAR lane, features `ion_err_0 .. ion_err_5`.
///     #[feat(raw)]
///     pub ion_err: [f32; 6],
///     /// Parquet column only -- no feature.
///     pub n_cycles: u32,
/// }
/// ```
///
/// gives `MyScores::LINEAR_LEN == 1usize + (6)` and `MyScores::NONLINEAR_LEN ==
/// 1usize + 1usize`. Composing it with another block:
///
/// ```ignore
/// #[derive(Debug, Clone, ScoreBlock)]
/// pub struct AllScores {
///     #[block] pub mine: MyScores,
///     #[block] pub theirs: OtherScores,
/// }
/// ```
///
/// gives `AllScores::LINEAR_LEN == <MyScores>::LINEAR_LEN +
/// <OtherScores>::LINEAR_LEN`, and every walk visits `mine` then `theirs`.
/// A leaf operation may declare `#[score(requires(ResidueSequence))]` or
/// `#[score(requires(ModificationCount))]`. This emits `ScoreBlock::requirement()`;
/// the run's dispatcher must gate the computation and all its projections together.
#[proc_macro_derive(ScoreBlock, attributes(feat, block, score))]
pub fn score_block_derive(input: proc_macro::TokenStream) -> proc_macro::TokenStream {
    let di = syn::parse_macro_input!(input as DeriveInput);
    derive_score_block(di)
        .unwrap_or_else(|e| e.to_compile_error())
        .into()
}

#[cfg(test)]
mod tests {
    #[test]
    fn requirement_applies_to_all_operation_projections() {
        let input = syn::parse_quote! {
            #[score(requires(ResidueSequence))]
            struct Counts { #[feat(raw, isna, linear = false)] count: f64 }
        };
        let output = super::derive_score_block(input).unwrap().to_string();
        assert!(output.contains("Requirement :: ResidueSequence"));
        assert!(output.contains("count_isna"));
        for input in [
            syn::parse_quote! { #[score(requires(ResidueSequence), requires(ModificationCount))] struct Bad { count: f64 } },
            syn::parse_quote! { #[score(requires(ResidueSequence, ModificationCount))] struct Bad { count: f64 } },
        ] {
            assert!(super::derive_score_block(input).is_err());
        }
    }

    use super::derive_score_block;
    use quote::quote;

    #[test]
    fn emits_the_trait_and_inherent_lane_surface() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T {
                #[feat(log2)] pub a: f32,
                #[feat(raw, linear = false)] pub b: f32,
                pub c: f32,
            }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        assert!(ts.contains("fn column_schema"));
        assert!(ts.contains("fn columns"));
        assert!(ts.contains("fn linear_feature_names"));
        assert!(ts.contains("fn nonlinear_feature_names"));
        // The lane VALUES are inherent const-sized arrays, not trait methods.
        assert!(!ts.contains("fn linear_features"), "{ts}");
        assert!(!ts.contains("fn nonlinear_features"), "{ts}");
        let f = flat(&ts);
        assert!(
            f.contains("pubconstLINEAR_LEN:usize=0usize+1usize;"),
            "{ts}"
        );
        assert!(
            f.contains("pubconstNONLINEAR_LEN:usize=0usize+1usize;"),
            "{ts}"
        );
        assert!(
            f.contains("pubfnlinear_feature_array(&self)->[f64;Self::LINEAR_LEN]"),
            "{ts}"
        );
        // a (log2) -> linear lane; b (raw) -> nonlinear lane; c -> column-only
        assert!(ts.contains("log2"));
        // all three fields appear in column_schema
        assert!(ts.contains("\"c\""));
    }

    /// `TokenStream::to_string` spaces tokens out; the emitted *shape* is what
    /// matters, so compare whitespace-stripped.
    fn flat(ts: &str) -> String {
        ts.chars().filter(|c| !c.is_whitespace()).collect()
    }

    /// A lane with no fields must still emit its (zero) const and a method
    /// returning `[f64; 0]`, and must NOT open a cursor no statement touches
    /// (that is an `unused_mut` at the expansion site).
    #[test]
    fn empty_lane_emits_a_zero_length_array_without_a_cursor() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(raw)] pub a: f32 }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        let f = flat(&ts);
        assert!(f.contains("pubconstNONLINEAR_LEN:usize=0usize;"), "{ts}");
        assert!(
            f.contains(
                "pubfnnonlinear_feature_array(&self)->[f64;Self::NONLINEAR_LEN]\
                 {[0.0f64;Self::NONLINEAR_LEN]}"
            ),
            "{ts}"
        );
    }

    /// The name walk owns the only copy of a feature's name; the value walk is
    /// positional. `Generator::name_suffix` is still the only suffix table, and
    /// `Generator::apply` the only arithmetic table.
    #[test]
    fn scalar_name_is_suffixed_and_the_value_is_positional() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(log2)] pub a: f32 }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        let f = flat(&ts);
        assert!(f.contains(r#"out[at]=(self.aasf64).log2();at+=1;"#), "{ts}");
        assert!(f.contains(r#"out.push("a_log2");"#), "{ts}");
        // The bare `"a"` is only the Parquet column: schema, value, `COLUMNS`.
        // The name walk pushes the suffix once. Diagnostics also use it.
        assert_eq!(f.matches(r#""a""#).count(), 3, "{ts}");
        assert_eq!(f.matches(r#"out.push("a_log2");"#).count(), 1, "{ts}");
    }

    /// `Generator::Raw`'s empty suffix must still yield the bare name, and a
    /// multi-generator field must emit one slot per generator, in written
    /// order, with the array width counting both.
    #[test]
    fn raw_keeps_bare_name_and_generators_keep_order() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(raw, isna)] pub x: f32 }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        let f = flat(&ts);
        assert!(
            f.find("out[at]=self.xasf64;at+=1;").unwrap()
                < f.find("out[at]=if(self.xasf64).is_finite(){0.0}else{1.0};at+=1;")
                    .unwrap(),
            "{ts}"
        );
        assert!(f.contains(r#"out.push("x");out.push("x_isna");"#), "{ts}");
        assert!(
            f.contains("pubconstLINEAR_LEN:usize=0usize+1usize+1usize;"),
            "{ts}"
        );
    }

    #[test]
    fn emits_sample_default() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T {
                #[feat(raw)] pub a: f32,
                pub arr: [f32; 3],
            }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        assert!(ts.contains("fn sample_default"));
        assert!(ts.contains("BlockFixture"));
        assert!(ts.contains("fixture"));
    }

    /// `#[block]` DELEGATION: a composed struct's widths are the sum of its
    /// blocks' own consts, its lane arrays splice the blocks' arrays in at a
    /// running cursor, and its column/name/fixture walks call straight
    /// through -- the six walks a composition of blocks needs, all off the one
    /// declaration order.
    #[test]
    fn block_fields_delegate_every_walk() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct Composed {
                #[block] pub first: Identity,
                #[block] pub second: Rt,
            }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        let f = flat(&ts);
        // Widths SUM the blocks' own consts -- no literal count.
        assert!(
            f.contains("pubconstLINEAR_LEN:usize=0usize+<Identity>::LINEAR_LEN+<Rt>::LINEAR_LEN;"),
            "{ts}"
        );
        assert!(
            f.contains(
                "pubconstNONLINEAR_LEN:usize=0usize+<Identity>::NONLINEAR_LEN+<Rt>::NONLINEAR_LEN;"
            ),
            "{ts}"
        );
        // Lane values are spliced in at the running cursor, in field order.
        assert!(
            f.contains(
                "{letblock=self.first.linear_feature_array();\
                 out[at..at+block.len()].copy_from_slice(&block);at+=block.len();}\
                 {letblock=self.second.linear_feature_array();"
            ),
            "{ts}"
        );
        // Parquet + names + fixture all delegate, in the same order.
        assert!(
            f.contains(
                "<Identityascrate::scoring::blocks::ScoreBlock>::column_schema(out);\
                 <Rtascrate::scoring::blocks::ScoreBlock>::column_schema(out);"
            ),
            "{ts}"
        );
        assert!(
            f.contains(
                "crate::scoring::blocks::ScoreBlock::columns(&self.first,out);\
                 crate::scoring::blocks::ScoreBlock::columns(&self.second,out);"
            ),
            "{ts}"
        );
        assert!(
            f.contains(
                "<Identityascrate::scoring::blocks::ScoreBlock>::nonlinear_feature_names(out);"
            ),
            "{ts}"
        );
        assert!(
            f.contains("first:<Identity>::sample_default(),second:<Rt>::sample_default()"),
            "{ts}"
        );
        // A delegated field is never a Parquet column under its own name.
        assert!(!ts.contains("\"first\""), "{ts}");
    }

    /// Leaf, `#[block]` and column-only fields coexist, each contributing its
    /// run at its declaration position.
    #[test]
    fn leaf_and_block_fields_may_be_mixed_in_declaration_order() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct Mixed {
                #[feat(raw)] pub before: f32,
                #[block] pub mid: Rt,
                pub plain: u32,
                #[feat(raw)] pub after: f32,
            }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        let f = flat(&ts);
        assert!(
            f.contains("pubconstLINEAR_LEN:usize=0usize+1usize+<Rt>::LINEAR_LEN+1usize;"),
            "{ts}"
        );
        // Column walk: leaf, then the delegated run, then the column-only field.
        assert!(
            f.contains(concat!(
                r#"out.f32("before",self.before);"#,
                "crate::scoring::blocks::ScoreBlock::columns(&self.mid,out);",
                r#"out.u32("plain",self.plain);"#,
            )),
            "{ts}"
        );
        // Name walk: same order -- leaf name, delegated walk, leaf name.
        assert!(
            f.contains(concat!(
                r#"out.push("before");"#,
                "<Rtascrate::scoring::blocks::ScoreBlock>::linear_feature_names(out);",
                r#"out.push("after");"#,
            )),
            "{ts}"
        );
    }

    #[test]
    fn rejects_feat_on_a_block_field() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[block] #[feat(raw)] pub a: Rt }
        })
        .unwrap();
        let err = derive_score_block(di).unwrap_err();
        assert!(err.to_string().contains("#[feat(...)]"), "{err}");
    }

    #[test]
    fn rejects_unknown_generator() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(bogus)] pub a: f32 }
        })
        .unwrap();
        assert!(derive_score_block(di).is_err());
    }

    /// An array field's length is a const PATH, so it must reach the width
    /// const verbatim (never a resolved literal, which the macro cannot know)
    /// and the fill must advance the cursor by that same path.
    #[test]
    fn array_field_width_is_the_const_path_verbatim() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(raw)] pub arr: [f32; NUM_MS2_IONS] }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        let f = flat(&ts);
        assert!(ts.contains("f32_array"));
        assert!(
            f.contains("pubconstLINEAR_LEN:usize=0usize+{NUM_MS2_IONS};"),
            "{ts}"
        );
        assert!(
            f.contains(
                "for(k,v)inself.arr.iter().enumerate(){out[at+k]=*vasf64;}at+=NUM_MS2_IONS;"
            ),
            "{ts}"
        );
        // The `{field}_{i}` name fan-out stays a runtime loop -- no macro can
        // unroll a const path -- but the format string itself is a literal.
        assert!(
            f.contains(r#"foriin0..NUM_MS2_IONS{out.push(&format!("arr_{i}"));}"#),
            "{ts}"
        );
    }

    /// The array `isna` companion suffixes the INDEX, not the field: the
    /// columns are `{field}_{i}_isna`, matching what the Parquet fan-out and
    /// the pre-array-derive name table both used.
    #[test]
    fn array_isna_names_suffix_the_index() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(isna)] pub arr: [f32; NUM_MS2_IONS] }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        assert!(
            flat(&ts).contains(r#"out.push(&format!("arr_{i}_isna"));"#),
            "{ts}"
        );
    }

    #[test]
    fn rejects_non_raw_generator_on_array() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(log2)] pub arr: [f32; NUM_MS2_IONS] }
        })
        .unwrap();
        let err = derive_score_block(di).unwrap_err();
        // Echoes the spelling the user wrote, not the `Generator` variant.
        let msg = err.to_string();
        assert!(msg.contains("`log2`"), "{msg}");
        assert!(!msg.contains("Log2"), "{msg}");
    }

    /// `bool as f64` is not a legal cast (E0606); the widening must go through
    /// `u8` or the expansion fails to compile at the *use* site.
    #[test]
    fn bool_field_widens_through_u8() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(raw)] pub flag: bool }
        })
        .unwrap();
        let ts = derive_score_block(di).unwrap().to_string();
        assert!(ts.contains("as u8 as f64"), "{ts}");
    }

    #[test]
    fn rejects_duplicate_generator() {
        let di: syn::DeriveInput = syn::parse2(quote! {
            pub struct T { #[feat(raw, raw)] pub a: f32 }
        })
        .unwrap();
        let err = derive_score_block(di).unwrap_err();
        assert!(err.to_string().contains("duplicate"), "{err}");
    }
}
