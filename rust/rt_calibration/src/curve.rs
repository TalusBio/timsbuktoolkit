//! The curve from library to observed retention time, and the window around it.

use crate::{
    LibraryRT,
    ObservedRTSeconds,
    RtCalibrationError,
};
use serde::{
    Deserialize,
    Serialize,
};

/// Smallest library-RT step a slope divides by.
const MIN_STEP: f64 = 1e-9;

/// Where to search for a library RT.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RtWindow {
    pub center_seconds: f64,
    pub half_width_seconds: f64,
}

/// The library RT is past an end of the curve. How far is too far is the
/// caller's decision.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutsideCurve {
    /// The window the curve's last segment extrapolates to, as wide as at the end.
    pub window: RtWindow,
    /// From the curve's end to the window's center.
    pub seconds_past_end: f64,
}

/// Observed RT and search window by library RT, as columns of equal length.
/// Straight lines join the points.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "Columns")]
pub struct RtCurve {
    library_rt: Vec<f64>,
    center_seconds: Vec<f64>,
    half_width_seconds: Vec<f64>,
}

/// An [`RtCurve`] as read from a file, not yet checked.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Columns {
    library_rt: Vec<f64>,
    center_seconds: Vec<f64>,
    half_width_seconds: Vec<f64>,
}

impl TryFrom<Columns> for RtCurve {
    type Error = RtCalibrationError;

    fn try_from(columns: Columns) -> Result<Self, Self::Error> {
        Self::new(
            columns.library_rt,
            columns.center_seconds,
            columns.half_width_seconds,
        )
    }
}

impl RtCurve {
    /// # Errors
    ///
    /// [`RtCalibrationError::InvalidCurve`] unless the columns have the same
    /// length of at least two, library and observed RT rise strictly, and every
    /// width is positive and finite.
    pub fn new(
        library_rt: Vec<f64>,
        center_seconds: Vec<f64>,
        half_width_seconds: Vec<f64>,
    ) -> Result<Self, RtCalibrationError> {
        let invalid = |why| Err(RtCalibrationError::InvalidCurve(why));
        let len = library_rt.len();
        if len < 2 || center_seconds.len() != len || half_width_seconds.len() != len {
            return invalid("its columns must have the same length, at least two");
        }
        let finite = |column: &[f64]| column.iter().all(|value| value.is_finite());
        if !(finite(&library_rt) && finite(&center_seconds) && finite(&half_width_seconds)) {
            return invalid("a value is not finite");
        }
        if !(is_rising(&library_rt) && is_rising(&center_seconds)) {
            return invalid("retention time does not rise along it");
        }
        if half_width_seconds.iter().any(|&width| width <= 0.0) {
            return invalid("a window has no width");
        }
        Ok(Self {
            library_rt,
            center_seconds,
            half_width_seconds,
        })
    }

    /// Where to search for `library_rt`.
    ///
    /// # Errors
    ///
    /// [`OutsideCurve`], with the extrapolated window, past either end.
    pub fn window(&self, library_rt: LibraryRT<f64>) -> Result<RtWindow, OutsideCurve> {
        let at = library_rt.0;
        let (first, last) = ends(&self.library_rt);
        let window = RtWindow {
            center_seconds: interpolate(&self.library_rt, &self.center_seconds, at),
            half_width_seconds: interpolate(
                &self.library_rt,
                &self.half_width_seconds,
                at.clamp(first, last),
            ),
        };
        let (start, end) = ends(&self.center_seconds);
        let seconds_past_end = if at < first {
            start - window.center_seconds
        } else if at > last {
            window.center_seconds - end
        } else {
            return Ok(window);
        };
        Err(OutsideCurve {
            window,
            seconds_past_end,
        })
    }

    /// The library RT whose window is centered on `observed`: the inverse of
    /// [`Self::window`], extrapolated past the ends like it.
    pub fn library_rt_at(&self, observed: ObservedRTSeconds<f64>) -> LibraryRT<f64> {
        LibraryRT(interpolate(
            &self.center_seconds,
            &self.library_rt,
            observed.0,
        ))
    }

    pub fn library_rt(&self) -> &[f64] {
        &self.library_rt
    }

    pub fn center_seconds(&self) -> &[f64] {
        &self.center_seconds
    }

    pub fn half_width_seconds(&self) -> &[f64] {
        &self.half_width_seconds
    }
}

/// What a search knows about retention time.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum RtFit {
    Curve(RtCurve),
    /// Every library entry is searched over the whole run.
    WholeRun {
        reason: NoCurve,
    },
}

impl RtFit {
    pub fn curve(&self) -> Option<&RtCurve> {
        match self {
            Self::Curve(curve) => Some(curve),
            Self::WholeRun { reason: _ } => None,
        }
    }
}

/// Why there is no curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NoCurve {
    /// Nothing tried to fit one.
    NotCalibrated,
    /// Too few calibrants, or no path through them to start from.
    NoFit,
    /// The fit falls somewhere: later in the library was earlier in the run.
    NotRising,
}

impl std::fmt::Display for NoCurve {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::NotCalibrated => "retention time was not calibrated",
            Self::NoFit => "the calibrants gave no curve",
            Self::NotRising => "the fitted curve does not rise everywhere",
        })
    }
}

pub(crate) fn is_rising(values: &[f64]) -> bool {
    values.windows(2).all(|pair| pair[1] > pair[0])
}

fn ends(values: &[f64]) -> (f64, f64) {
    (values[0], values[values.len() - 1])
}

/// The value at `at` of the line through `(x, y)`; its end segments extrapolate.
pub(crate) fn interpolate(x: &[f64], y: &[f64], at: f64) -> f64 {
    assert!(x.len() >= 2 && x.len() == y.len());
    let right = x.partition_point(|&x| x < at).clamp(1, x.len() - 1);
    let left = right - 1;
    let slope = (y[right] - y[left]) / (x[right] - x[left]).max(MIN_STEP);
    y[left] + (at - x[left]) * slope
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 10 s per library unit, then 20; the window widens along it.
    fn curve() -> RtCurve {
        RtCurve::new(
            vec![0.0, 10.0, 20.0],
            vec![100.0, 200.0, 400.0],
            vec![30.0, 40.0, 60.0],
        )
        .unwrap()
    }

    #[test]
    fn a_window_is_interpolated_inside_and_extrapolated_outside() {
        let window = |center_seconds, half_width_seconds| RtWindow {
            center_seconds,
            half_width_seconds,
        };
        let at = |library| curve().window(LibraryRT(library));
        assert_eq!(at(0.0), Ok(window(100.0, 30.0)));
        assert_eq!(at(15.0), Ok(window(300.0, 50.0)));
        assert_eq!(at(20.0), Ok(window(400.0, 60.0)));
        assert_eq!(
            at(-2.0),
            Err(OutsideCurve {
                window: window(80.0, 30.0),
                seconds_past_end: 20.0
            })
        );
        assert_eq!(
            at(25.0),
            Err(OutsideCurve {
                window: window(500.0, 60.0),
                seconds_past_end: 100.0
            })
        );
    }

    #[test]
    fn an_observed_time_maps_back_to_the_library() {
        for (observed, library) in [(80.0, -2.0), (100.0, 0.0), (300.0, 15.0), (500.0, 25.0)] {
            let back = curve().library_rt_at(ObservedRTSeconds(observed));
            assert_eq!(back, LibraryRT(library));
        }
    }

    #[test]
    fn a_curve_that_no_fit_gives_is_refused() {
        let new = |x: &[f64], y: &[f64], w: &[f64]| RtCurve::new(x.into(), y.into(), w.into());
        assert!(new(&[0.0, 1.0], &[5.0, 6.0], &[1.0, 1.0]).is_ok());
        assert!(new(&[0.0], &[5.0], &[1.0]).is_err());
        assert!(new(&[0.0, 1.0], &[5.0, 6.0], &[1.0]).is_err());
        assert!(new(&[0.0, 0.0], &[5.0, 6.0], &[1.0, 1.0]).is_err());
        assert!(new(&[0.0, 1.0], &[6.0, 5.0], &[1.0, 1.0]).is_err());
        assert!(new(&[0.0, 1.0], &[5.0, 6.0], &[1.0, 0.0]).is_err());
        assert!(new(&[0.0, 1.0], &[5.0, f64::NAN], &[1.0, 1.0]).is_err());
    }

    #[test]
    fn a_fit_survives_its_file_form_and_a_bad_one_does_not_load() {
        let whole_run = RtFit::WholeRun {
            reason: NoCurve::NotRising,
        };
        for fit in [RtFit::Curve(curve()), whole_run] {
            let json = serde_json::to_string(&fit).unwrap();
            assert_eq!(serde_json::from_str::<RtFit>(&json).unwrap(), fit);
        }
        for bad in [
            r#"{"kind":"curve","library_rt":[0,1],"center_seconds":[2,1],"half_width_seconds":[1,1]}"#,
            r#"{"kind":"curve","library_rt":[0,1],"center_seconds":[1,2]}"#,
            r#"{"kind":"whole_run","reason":"no_fit","extra":1}"#,
        ] {
            assert!(serde_json::from_str::<RtFit>(bad).is_err(), "{bad}");
        }
    }
}
