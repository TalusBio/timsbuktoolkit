//! Which library rows a run reads, from the raw inputs' isolation schemes.
//!
//! Before the library is read, the first raw input's fragmented range is
//! probed ([`tims_stage::Resolved::fragmented_range`]), padded by the
//! configured quad tolerance, widened by the farthest a scored variant reaches
//! from its mono ([`PrecursorFilter::padded`]), and pushed into the library
//! reader as a [`PrecursorFilter`] on monoisotopic precursor m/z. Each later input is probed before its index is loaded:
//! if the filter already covers it, the library is reused; otherwise the
//! library is read again under the union ([`coverage`]). An input whose range
//! cannot be read cheaply turns the filter off rather than failing the run.

use timsquery::models::tolerance::QuadTolerance;
use timsquery::models::{
    IsotopeStrategy,
    PrecursorFilter,
    TargetCapabilities,
};
use timsquery::utils::TupleRange;
use tracing::info;

/// The isotope count every library reader seals its arena with
/// ([`TargetCapabilities::default_diann`]), which the filter widens by.
fn library_isotopes() -> u8 {
    let IsotopeStrategy::FromComposition { n_isotopes } =
        TargetCapabilities::default_diann().isotopes;
    n_isotopes
}

/// How far past the fragmented range a library row may reach and still be
/// read, below and above, in m/z.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Padding {
    lower_mz: f64,
    upper_mz: f64,
}

impl Padding {
    /// The quad tolerance the search extracts with. Always configured
    /// (`analysis.tolerance.quad`, default 0.1 m/z each side); a negative side
    /// is read as zero, since a negative pad would drop scored entries.
    pub(crate) fn from_quad_tolerance(quad: &QuadTolerance) -> Self {
        let QuadTolerance::Absolute((lower, upper)) = quad;
        let padding = Self {
            lower_mz: f64::from(*lower).max(0.0),
            upper_mz: f64::from(*upper).max(0.0),
        };
        assert!(padding.lower_mz.is_finite(), "{padding:?}");
        assert!(padding.upper_mz.is_finite(), "{padding:?}");
        padding
    }

    fn filter(self, fragmented: TupleRange<f64>) -> PrecursorFilter {
        PrecursorFilter::padded(fragmented, self.lower_mz, self.upper_mz, library_isotopes())
    }
}

/// An input probed for its fragmented range before its index loads.
pub(crate) struct Probed {
    /// The fragmented range, or `None` (logged) when it cannot be read without
    /// loading the index.
    pub(crate) range: Option<TupleRange<f64>>,
    /// The resolved input, holding whatever the probe staged; load it with
    /// [`timsquery::load_resolved`] so nothing is fetched twice. `None` when
    /// it did not resolve: the index load reports that.
    pub(crate) input: Option<tims_stage::Resolved>,
}

/// Resolve `raw` and read its fragmented range. Never an error: a failure
/// leaves the range unknown and the run goes on unfiltered.
pub(crate) fn probe_input(
    raw: &tims_stage::Location,
    backend: &dyn tims_stage::StagingBackend,
) -> Probed {
    let step = timsseek::scoring::timings::TimedStep::begin("Reading isolation windows");
    let mut input = match tims_stage::resolve(&raw.canonical()) {
        Ok(input) => input,
        Err(error) => {
            step.finish_with(format_args!("unavailable"));
            log_unfiltered(raw, &error);
            return Probed {
                range: None,
                input: None,
            };
        }
    };
    let range = match input.fragmented_range(backend) {
        Ok(range) => {
            step.finish_with(format_args!("{:.3}-{:.3} m/z", range.start(), range.end()));
            Some(range)
        }
        Err(error) => {
            step.finish_with(format_args!("unavailable"));
            log_unfiltered(raw, &error);
            None
        }
    };
    Probed {
        range,
        input: Some(input),
    }
}

fn log_unfiltered(raw: &tims_stage::Location, error: &dyn std::fmt::Display) {
    info!(
        "No metadata-only isolation scheme for {raw} ({error}); the library is read without a \
         precursor filter"
    );
}

/// The filter the library is first read with: the first input's range,
/// padded, or no filter when it is unknown.
pub(crate) fn initial_filter(probed: Option<TupleRange<f64>>, padding: Padding) -> PrecursorFilter {
    match probed {
        Some(range) => padding.filter(range),
        None => PrecursorFilter::Unrestricted,
    }
}

/// Whether the library read under `current` serves one more input.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Coverage {
    /// Every row the input's search gate could score was read: reuse.
    Covered,
    /// Read the library again under this wider filter.
    Reload(PrecursorFilter),
}

/// Decide whether the library read under `current` covers an input whose
/// probed range is `probed`.
///
/// Covered when `current` reads everything, or encloses the input's padded
/// range. Otherwise the library is reloaded under the union of both, so it
/// still serves every input before this one; an input with an unknown range
/// reloads it unfiltered.
pub(crate) fn coverage(
    current: PrecursorFilter,
    probed: Option<TupleRange<f64>>,
    padding: Padding,
) -> Coverage {
    let read = match current {
        PrecursorFilter::Unrestricted => return Coverage::Covered,
        PrecursorFilter::Within(read) => read,
    };
    let Some(probed) = probed else {
        return Coverage::Reload(PrecursorFilter::Unrestricted);
    };
    let PrecursorFilter::Within(needed) = padding.filter(probed) else {
        unreachable!("a padded range is always Within");
    };
    if read.encloses(needed) {
        return Coverage::Covered;
    }
    let union = TupleRange::try_new(
        read.start().min(needed.start()),
        read.end().max(needed.end()),
    )
    .expect("hull of ordered ranges is ordered");
    assert!(union.encloses(read));
    assert!(union.encloses(needed));
    Coverage::Reload(PrecursorFilter::Within(union))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn range(lower: f64, upper: f64) -> TupleRange<f64> {
        TupleRange::try_new(lower, upper).unwrap()
    }

    fn within(filter: PrecursorFilter) -> TupleRange<f64> {
        let PrecursorFilter::Within(range) = filter else {
            panic!("{filter:?} is not a range");
        };
        range
    }

    fn padding() -> Padding {
        Padding::from_quad_tolerance(&QuadTolerance::Absolute((0.5, 1.0)))
    }

    #[test]
    fn the_first_input_sets_a_padded_filter_or_none() {
        assert_eq!(
            initial_filter(Some(range(400.0, 1200.0)), padding()),
            padding().filter(range(400.0, 1200.0))
        );
        assert_eq!(
            initial_filter(None, padding()),
            PrecursorFilter::Unrestricted
        );
    }

    /// A second file inside the first file's windows reuses the library.
    #[test]
    fn an_input_inside_the_filtered_range_reuses_the_library() {
        let current = initial_filter(Some(range(400.0, 1200.0)), padding());
        assert_eq!(
            coverage(current, Some(range(450.0, 1100.0)), padding()),
            Coverage::Covered
        );
        assert_eq!(
            coverage(current, Some(range(400.0, 1200.0)), padding()),
            Coverage::Covered
        );
        assert_eq!(
            coverage(PrecursorFilter::Unrestricted, None, padding()),
            Coverage::Covered
        );
    }

    /// A second file reaching past the first file's windows reloads the
    /// library under the union, which still covers the first file.
    #[test]
    fn an_input_outside_the_filtered_range_reloads_under_the_union() {
        let current = initial_filter(Some(range(400.0, 1200.0)), padding());
        assert_eq!(
            coverage(current, Some(range(380.0, 1000.0)), padding()),
            Coverage::Reload(PrecursorFilter::Within(range(
                within(padding().filter(range(380.0, 1000.0))).start(),
                within(current).end(),
            )))
        );
        assert_eq!(
            coverage(current, None, padding()),
            Coverage::Reload(PrecursorFilter::Unrestricted)
        );
    }

    #[test]
    fn a_negative_quad_tolerance_pads_by_zero() {
        let padding = Padding::from_quad_tolerance(&QuadTolerance::Absolute((-1.0, 2.0)));
        assert_eq!(
            initial_filter(Some(range(400.0, 1200.0)), padding),
            PrecursorFilter::padded(range(400.0, 1200.0), 0.0, 2.0, library_isotopes())
        );
    }
}
