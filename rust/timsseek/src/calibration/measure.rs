//! What the calibrants' peaks say about the run: m/z errors, mobility, and MS2
//! intensity per count.

use serde::Serialize;
use timscentroid::MobilityAxis;
use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
};
use timsquery::models::FlatIdx;
use timsquery::models::aggregators::spectrum_agg::{
    MsLevel,
    ObservedSpectrum,
};
use timsquery::models::tolerance::RtTolerance;
use timsquery::{
    ExtractionQuery,
    MzMobilityStatsCollector,
    PeakTolerance,
    ResolvedMobility,
    ResolvedRt,
    RtSelection,
    SpectralCollector,
    Tolerance,
};
use tracing::{
    info,
    warn,
};

use rt_calibration::RtFit;

use super::CalibrationConfig;
use super::intensity_scale::measure_ms2_intensity_per_count;
use super::link::RtLink;
use super::mobility::{
    MobilityCalibration,
    MobilityFit,
};
use super::mobility_peak::MobilityPeak;
use super::mz::{
    MzCalibration,
    MzErrorSamples,
};
use super::selection::Calibrants;
use super::table::CalibrantTable;
use crate::data_sources::reference_library::ReferenceLibrary;
use crate::scoring::offsets::MzMobilityOffsets;
use crate::scoring::query_bounds::QueryBounds;
use crate::{
    IonAnnot,
    ScorerQueriable,
};

/// The calibration of one run, as `calibration.json` records it.
#[derive(Debug, Clone, Serialize)]
pub struct Calibration {
    pub calibrants: CalibrantTable,
    pub rt: RtCalibration,
    pub ms1_mz: MzCalibration,
    pub ms2_mz: MzCalibration,
    pub mobility: MobilityCalibration,
    /// `None` when too few calibrants show it.
    pub ms2_intensity_per_count: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, serde::Deserialize)]
pub struct RtCalibration {
    pub fit: RtFit,
}

impl Calibration {
    /// What scoring reads. `searched` gives the quadrupole tolerance, which is
    /// not calibrated.
    pub fn scoring(
        &self,
        searched: &Tolerance,
        cycles: &CycleToRTMapping<MS1CycleIndex>,
    ) -> ScoringCalibration {
        let peak = PeakTolerance {
            ms1: self.ms1_mz.fit.window(),
            ms2: self.ms2_mz.fit.window(),
            ..searched.peak_tolerance()
        };
        ScoringCalibration {
            bounds: QueryBounds::new(self.rt.fit.clone(), self.mobility.fit.clone(), peak, cycles),
            ms2_intensity_per_count: self.ms2_intensity_per_count,
        }
    }
}

/// Where scoring looks for each query, and the intensity scale there.
pub struct ScoringCalibration {
    bounds: QueryBounds,
    ms2_intensity_per_count: Option<f64>,
}

impl ScoringCalibration {
    /// Without a calibration: the whole run within `tolerance`.
    pub fn broad(
        tolerance: &Tolerance,
        run_mobility: MobilityAxis,
        cycles: &CycleToRTMapping<MS1CycleIndex>,
    ) -> Self {
        Self {
            bounds: QueryBounds::broad(tolerance, run_mobility, cycles),
            ms2_intensity_per_count: None,
        }
    }

    pub fn bounds(&self) -> &QueryBounds {
        &self.bounds
    }

    pub(crate) fn ms2_intensity_per_count(&self) -> Option<f64> {
        self.ms2_intensity_per_count
    }
}

/// Reads the spectrum at each calibrant's apex, twice:
///
/// 1. Every calibrant in its RT window, where the search looked. Their
///    m/z errors set the m/z windows. Chance matches are needed here: they show
///    where the real ones stop.
/// 2. The likely real ones, within those m/z windows, for mobility and MS2
///    intensity per count.
///
/// Without an RT curve nothing tells which are real, and both read them all.
pub fn measure_calibrants<I>(
    index: &I,
    library: &ReferenceLibrary,
    link: &RtLink,
    calibrants: &Calibrants,
    searched: &QueryBounds,
    config: &CalibrationConfig,
) -> Calibration
where
    I: ScorerQueriable + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>,
{
    let Calibrants {
        picks,
        fit,
        timings: _,
    } = calibrants;
    let mut table = CalibrantTable::new(library, link, picks, fit.as_ref().ok());
    let half_width = config.calibration_query_rt_window_minutes;
    let around_apex = RtTolerance::Minutes((half_width, half_width));
    let apexes: Vec<CalibrantApex> = picks
        .iter()
        .map(|pick| {
            let apex = RtSelection::Centered(pick.apex_rt);
            CalibrantApex {
                flat: pick.flat,
                rt: ResolvedRt::from_mapping(apex, &around_apex, index.ms1_cycle_mapping())
                    .expect("calibrant apex inside acquisition"),
                mobility: searched.primary_mobility(&library.item_at(pick.flat)),
            }
        })
        .collect();

    let searched_peak = searched.peak();
    let mut peak = searched_peak.clone();
    let samples = read_mz_errors(index, library, &apexes, &peak, &mut table);
    let [ms1_ppm, ms2_ppm] = samples.samples();
    let mz = |level, ppm, searched| {
        MzCalibration::from_errors(level, ppm, searched, config.fallback_mz_ppm)
    };
    let ms1_mz = mz(MsLevel::Ms1, ms1_ppm, searched_peak.ms1);
    let ms2_mz = mz(MsLevel::Ms2, ms2_ppm, searched_peak.ms2);

    peak.ms1 = ms1_mz.fit.window();
    peak.ms2 = ms2_mz.fit.window();
    let real: Vec<usize> = (0..table.len())
        .filter(|&row| table.in_rt_window[row] && (fit.is_err() || table.likely_real[row]))
        .collect();
    let ms1_mobility_pct = if searched.mobility().run_has_mobility() {
        read_mobility(index, library, &apexes, &real, &peak, &mut table)
    } else {
        Vec::new()
    };
    let mobility = MobilityCalibration::from_calibrants(
        &table,
        &ms1_mobility_pct,
        searched.mobility(),
        config.mobility_sigma,
    );
    let real_apexes: Vec<CalibrantApex> = real.iter().map(|&row| apexes[row]).collect();
    let ms2_intensity_per_count =
        measure_ms2_intensity_per_count(index, library, &real_apexes, &peak);

    let n_ms2_mobility = table.ms2_mobility.iter().flatten().count();
    let in_window = table.in_rt_window.iter().filter(|&&inside| inside).count();
    info!(
        "Calibration measurements: MS1 m/z={}, MS2 m/z={}, MS2 mobility={}, MS1 mobility (fallback)={}; calibrants={}, in RT window={}, likely real={}",
        ms1_ppm.len(),
        ms2_ppm.len(),
        n_ms2_mobility,
        ms1_mobility_pct.len(),
        table.len(),
        in_window,
        real.len(),
    );
    match &mobility.fit {
        MobilityFit::Absent => {}
        MobilityFit::Fitted { model, window: _ } => {
            info!(?model, "Mobility is fitted to the calibrants");
        }
        MobilityFit::RunWide { window } | MobilityFit::Configured { window } => {
            if n_ms2_mobility > 0 {
                warn!(
                    ?window,
                    "Mobility could not be fitted; one window for the run"
                );
            }
        }
    }
    Calibration {
        calibrants: table,
        rt: RtCalibration {
            fit: match fit {
                Ok(fit) => RtFit::Curve(fit.curve.clone()),
                Err(reason) => RtFit::WholeRun { reason: *reason },
            },
        },
        ms1_mz,
        ms2_mz,
        mobility,
        ms2_intensity_per_count,
    }
}

/// Where a calibrant is read.
#[derive(Debug, Clone, Copy)]
pub(super) struct CalibrantApex {
    pub(super) flat: FlatIdx,
    /// A few seconds around the picked apex.
    pub(super) rt: ResolvedRt,
    /// Around the library's mobility: nothing is calibrated yet.
    pub(super) mobility: ResolvedMobility,
}

/// Fewest fragments whose shared mobility is trusted.
const MIN_FRAGMENTS_WITH_MOBILITY: usize = 3;

type ApexSpectrum = SpectralCollector<IonAnnot, MzMobilityStatsCollector>;

/// The m/z errors of the peaks of every calibrant in its RT window; their means
/// go to `table`.
fn read_mz_errors<I>(
    index: &I,
    library: &ReferenceLibrary,
    apexes: &[CalibrantApex],
    tolerance: &PeakTolerance,
    table: &mut CalibrantTable,
) -> MzErrorSamples
where
    I: ScorerQueriable + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>,
{
    let mut samples = MzErrorSamples::default();
    let mut spectrum = ApexSpectrum::with_capacity(library.ion_limits());
    for (row, apex) in apexes.iter().enumerate() {
        if !table.in_rt_window[row] {
            continue;
        }
        let item = library.item_at(apex.flat);
        let query = ExtractionQuery::new(&item, apex.rt, apex.mobility);
        spectrum.reset_with(&query);
        index.add_query(
            &mut ObservedSpectrum {
                spectrum: &mut spectrum,
                observe_peak: &mut |peak| {
                    samples.observe_peak(peak.level, peak.reference_mz, peak.mz);
                },
            },
            tolerance,
        );
        samples.finish_calibrant();
        let offsets = MzMobilityOffsets::new(&spectrum);
        table.ms1_mz_error_ppm[row] = offsets.mean_ms1().mz_error_ppm;
        table.ms2_mz_error_ppm[row] = offsets.mean_ms2().mz_error_ppm;
    }
    samples
}

/// The mobility of the calibrants in `rows`, into `table`. Returns the MS1 errors
/// relative to the library, in percent: none when it has no mobility.
fn read_mobility<I>(
    index: &I,
    library: &ReferenceLibrary,
    apexes: &[CalibrantApex],
    rows: &[usize],
    tolerance: &PeakTolerance,
    table: &mut CalibrantTable,
) -> Vec<f32>
where
    I: ScorerQueriable + for<'a> timsquery::QueriableData<ObservedSpectrum<'a, IonAnnot>>,
{
    let mut ms1_errors_pct = Vec::with_capacity(rows.len());
    let mut precursor = MobilityPeak::default();
    let mut fragments = MobilityPeak::default();
    let mut spectrum = ApexSpectrum::with_capacity(library.ion_limits());
    for &row in rows {
        let library_mobility = table.library_mobility[row];
        let apex = &apexes[row];
        let item = library.item_at(apex.flat);
        let query = ExtractionQuery::new(&item, apex.rt, apex.mobility);
        spectrum.reset_with(&query);
        precursor.clear();
        fragments.clear();
        index.add_query(
            &mut ObservedSpectrum {
                spectrum: &mut spectrum,
                observe_peak: &mut |peak| match peak.level {
                    MsLevel::Ms1 => precursor.add(peak),
                    MsLevel::Ms2 => fragments.add(peak),
                },
            },
            tolerance,
        );
        let ms1_mobility = precursor.center(1);
        ms1_errors_pct.extend(
            ms1_mobility
                .zip(library_mobility)
                .map(|(observed, library)| (observed as f32 - library) / library * 100.),
        );
        table.ms1_mobility[row] = ms1_mobility;
        // MS2 is measured independently of precursor visibility.
        table.ms2_mobility[row] = fragments.center(MIN_FRAGMENTS_WITH_MOBILITY);
    }
    ms1_errors_pct
}

#[cfg(test)]
pub(super) mod tests;
