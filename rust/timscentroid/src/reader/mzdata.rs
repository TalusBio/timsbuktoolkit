//! mzML / mzdata ingest → `IndexedTimstofPeaks`.
//!
//! mzML has no ion-mobility axis, so the built index carries a non-`Ook0`
//! [`MobilityKind`] (`Absent`, or `Unsupported` for FAIMS/drift) and the query
//! engine takes the mobility-less path. See `.plans/mzml-support-design.md` §3.
//!
//! A metadata pass, then one decode pass per peak group (see [`from_mzml_file`]).
//! Centroided input only (profile is error-logged and the file skipped).
//! MS1↔MS2 are reconciled on a shared integer cycle: each MS1 and the MS2
//! window-sweep that follows it (until the next MS1) share one cycle index,
//! whose RT is the MS1 scan start time.

use std::collections::HashMap;
use std::io::BufReader;
use std::path::Path;

use http::Uri;
use mzdata::io::DetailLevel;
use mzdata::io::mzml::MzMLReader;
use mzdata::prelude::*;
use tracing::warn;

use super::{
    Manifest,
    RangeInputs,
    RawReader,
    ReadError,
    ResolvedSource,
    Sniff,
    path_ends_with,
};
use crate::centroiding::IndexingCentroidingConfig;
use crate::dimension::MobilityKind;
use crate::geometry::{
    QuadrupoleIsolationScheme,
    fragmented_range_of,
};
use crate::indexing::{
    IndexedPeakGroup,
    IndexedTimstofPeaks,
    MobilityLayout,
    PeakColumns,
    mobility_sentinel,
};
use crate::rt_mapping::{
    CycleToRTMapping,
    MAX_CYCLE_COUNT,
    MS1CycleIndex,
    RTIndex,
    WindowCycleIndex,
};
use crate::utils::TupleRange;

/// CV accessions for the ion-mobility-type scan param.
const ACC_INVERSE_REDUCED_IM: u32 = 1002815; // 1/K0 -- searchable
const ACC_FAIMS_CV: u32 = 1001581; // FAIMS compensation voltage
const ACC_DRIFT_TIME: u32 = 1002476; // drift time (not 1/K0)

/// Bucket size for peak groups, matching the TDF path.
const BUCKET_SIZE: usize = 4096;

/// Reader for open mzML. (Native Thermo `.raw` via mzdata's `thermo` feature is
/// deferred -- it needs `MZReader::open_path`, not the mzML-only `MzMLReader`
/// used here, and would extend `sniff` to claim `.raw`.)
pub struct MzdataReader;

impl RawReader for MzdataReader {
    fn name(&self) -> &'static str {
        "mzdata"
    }

    fn sniff(&self, uri: &Uri) -> Sniff {
        // `.mzML.gz` is out of scope: it ends with `.gz`, not `.mzml`, so it is
        // correctly NOT claimed here (registry → UnknownFormat, loud).
        if path_ends_with(uri, ".mzml") {
            Sniff::Yes
        } else {
            Sniff::No
        }
    }

    fn manifest(&self, uri: &Uri) -> Manifest {
        Manifest {
            entry: uri.clone(),
            required: vec![uri.clone()],
            optional: vec![],
            placeholders: vec![],
        }
    }

    /// mzML interleaves spectrum headers with their peak arrays, so the
    /// headers cannot be fetched apart from the peaks.
    fn range_inputs(&self, _uri: &Uri) -> RangeInputs {
        RangeInputs::Artifact
    }

    fn caches_to_idx(&self) -> bool {
        false
    }

    fn file_extensions(&self) -> &'static [&'static str] {
        &["mzML", "mzml"]
    }

    fn read(
        &self,
        src: &ResolvedSource,
        cfg: &IndexingCentroidingConfig,
    ) -> Result<IndexedTimstofPeaks, ReadError> {
        from_mzml_file(&src.entry_path(), cfg)
    }

    /// A metadata-only pass over every spectrum header (see
    /// [`read_mzml_fragmented_range`]). Gzipped mzML is not claimed by
    /// [`Self::sniff`] at all, so it never reaches here.
    fn read_fragmented_range(&self, src: &ResolvedSource) -> Result<TupleRange<f64>, ReadError> {
        read_mzml_fragmented_range(&src.entry_path())
    }
}

/// Detect the mobility axis from a scan's `ion_mobility_type` param accession.
/// Keys on the ACCESSION, not `has_ion_mobility()`: a real Astral file carries
/// `FAIMS compensation voltage` (value 0), so `has_ion_mobility()` returns true
/// and `ion_mobility()` returns 0.0 -- both would mislead.
///
/// Returns `None` if the spectrum carries no scan yet (defer to a later
/// spectrum); `Some(Absent)` when a scan exists but declares no IM-type param.
fn detect_mobility_kind(spec: &impl SpectrumLike) -> Option<MobilityKind> {
    let scan = spec.acquisition().first_scan()?;
    Some(match scan.ion_mobility_type().and_then(|p| p.accession) {
        Some(ACC_INVERSE_REDUCED_IM) => MobilityKind::Ook0,
        Some(ACC_FAIMS_CV) => {
            MobilityKind::Unsupported(crate::dimension::FAIMS_CV_LABEL.to_string())
        }
        Some(ACC_DRIFT_TIME) => MobilityKind::Unsupported("drift time".to_string()),
        _ => MobilityKind::Absent,
    })
}

/// Absolute `(mz_start, mz_end)` isolation bounds for an MS2 spectrum, or `None`
/// if the window is unusable (skip + warn at the call site).
fn window_bounds(win: &mzdata::spectrum::IsolationWindow) -> Option<(f32, f32)> {
    use mzdata::spectrum::IsolationWindowState as S;
    let (lo, hi) = match win.flags {
        // Complete/Explicit → lower/upper are ABSOLUTE m/z (do NOT do target±).
        S::Complete | S::Explicit => (win.lower_bound, win.upper_bound),
        // Offset → bounds are relative to target.
        S::Offset => (win.target - win.lower_bound, win.target + win.upper_bound),
        S::Unknown => return None,
    };
    // Guard non-finite bounds: `(NaN * 1000).round() as i64 == 0` would collapse
    // every malformed window onto the key `(0, 0)` and merge unrelated peaks.
    if !lo.is_finite() || !hi.is_finite() {
        return None;
    }
    Some((lo, hi))
}

/// One spectrum the build pass decodes: its position in the file's spectrum
/// index and the cycle it belongs to.
#[derive(Debug, Clone, Copy)]
struct SpectrumRef {
    position: u32,
    cycle: u32,
}

/// One distinct isolation window: the spectra that sampled it, in file order.
struct WindowLayout {
    mz_start: f32,
    mz_end: f32,
    spectra: Vec<SpectrumRef>,
    frame_present: Vec<bool>,
}

/// Everything the metadata pass learns about a run before any peak is decoded.
struct MzmlLayout {
    /// `None` when no spectrum carried a scan.
    mobility_kind: Option<MobilityKind>,
    cycle_rts_ms: Vec<u32>,
    ms1_spectra: Vec<SpectrumRef>,
    windows: Vec<WindowLayout>,
}

/// Build an `IndexedTimstofPeaks` from an mzML file. Peer to
/// `IndexedTimstofPeaks::from_timstof_file`.
///
/// Two passes, so that only one peak group is ever held in build form:
/// 1. `scan_layout` reads spectrum metadata only (no binary arrays decoded)
///    and assigns every spectrum to MS1 or an isolation window, with its cycle.
/// 2. Each group's spectra are then re-read through the file's spectrum index,
///    decoded into a scratch buffer reused across groups, and sorted into an
///    exactly sized group. Spectra of different windows interleave in the file,
///    so a single pass would have to hold every group's peaks at once.
pub fn from_mzml_file(
    path: &Path,
    _cfg: &IndexingCentroidingConfig,
) -> Result<IndexedTimstofPeaks, ReadError> {
    let MzmlLayout {
        mobility_kind,
        cycle_rts_ms,
        ms1_spectra,
        windows,
    } = scan_layout(path)?;

    let mobility_kind = mobility_kind.unwrap_or(MobilityKind::Absent);
    if !matches!(mobility_kind, MobilityKind::Ook0) {
        warn!(
            "mzML mobility axis is not TIMS 1/K0 ({mobility_kind:?}); \
             the mobility filter and score feature are disabled for this run"
        );
    }

    if cycle_rts_ms.is_empty() {
        return Err(ReadError::Build(format!(
            "{path:?} yielded no MS1 cycles/peaks; nothing to index"
        )));
    }
    // `CycleToRTMapping` binary-searches the RT array, so non-monotonic RTs
    // would silently return wrong cycle indices. Refuse loudly instead.
    if let Some(w) = cycle_rts_ms.windows(2).find(|w| w[1] < w[0]) {
        return Err(ReadError::Build(format!(
            "{path:?}: cycle RTs are not monotonically increasing ({} ms then {} ms); \
             spectra are out of acquisition order",
            w[0], w[1]
        )));
    }
    warn_on_overlapping_windows(&windows);

    // Only a 1/K0 axis is searchable; other runs store no mobility column.
    let layout = MobilityLayout::for_kind(&mobility_kind);
    // The spectrum index comes from the `indexedmzML` footer, or mzdata scans
    // the file for it when the footer is missing.
    let mut reader = MzMLReader::new_indexed(std::fs::File::open(path)?);
    let ms1_group = {
        let mut scratch = PeakColumns::<MS1CycleIndex>::with_capacity(0, layout);
        decode_spectra(&mut reader, &ms1_spectra, &mut scratch, path)?;
        if scratch.is_empty() {
            return Err(ReadError::Build(format!(
                "{path:?} yielded no MS1 cycles/peaks; nothing to index"
            )));
        }
        let (group, _stats) = IndexedPeakGroup::new_from_scratch(
            &scratch,
            CycleToRTMapping::new(cycle_rts_ms.clone()),
            BUCKET_SIZE,
        );
        group
    };

    let ms2_window_groups = build_window_groups(&mut reader, windows, &cycle_rts_ms, layout, path)?;
    if ms2_window_groups.is_empty() {
        warn!(
            "mzML {path:?} produced no MS2 window groups; only MS1 will be queryable \
             (is this a DIA file?)"
        );
    }

    Ok(IndexedTimstofPeaks {
        ms2_window_groups,
        ms1_peaks: ms1_group,
        mobility_kind,
        // mzML cycles are not validated (see crate::cycles); nothing is dropped.
        dropped_cycles: Vec::new(),
        raw_checksum: None,
    })
}

/// Decode and sort one window group at a time. The scratch buffer grows to the
/// largest group and is reused, so build memory beyond the finished groups is
/// one group's peaks plus its sort permutation.
fn build_window_groups(
    reader: &mut MzMLReader<std::fs::File>,
    windows: Vec<WindowLayout>,
    cycle_rts_ms: &[u32],
    layout: MobilityLayout,
    path: &Path,
) -> Result<
    Vec<(
        QuadrupoleIsolationScheme,
        IndexedPeakGroup<WindowCycleIndex>,
    )>,
    ReadError,
> {
    let mut ms2_window_groups = Vec::with_capacity(windows.len());
    let mut scratch = PeakColumns::<WindowCycleIndex>::with_capacity(0, layout);
    for window in windows {
        let WindowLayout {
            mz_start,
            mz_end,
            spectra,
            mut frame_present,
        } = window;
        decode_spectra(reader, &spectra, &mut scratch, path)?;
        if scratch.is_empty() {
            continue; // a window whose spectra carry no peaks indexes nothing
        }
        let scheme = window_scheme(mz_start, mz_end);
        frame_present.resize(cycle_rts_ms.len(), false);
        let (group, _stats) = IndexedPeakGroup::new_from_scratch(
            &scratch,
            CycleToRTMapping::new(cycle_rts_ms.to_vec()),
            BUCKET_SIZE,
        );
        ms2_window_groups.push((scheme, group.with_frame_presence(frame_present)));
    }
    assert!(ms2_window_groups.len() <= ms2_window_groups.capacity());
    Ok(ms2_window_groups)
}

/// Metadata-only pass: which spectra form MS1 and each isolation window, and
/// the cycle → RT axis. Peak arrays are skipped, not decoded.
///
/// A cycle starts at each MS1; the MS2 window sweep that follows it (until the
/// next MS1) shares its cycle index, whose RT is the MS1 scan start time.
fn scan_layout(path: &Path) -> Result<MzmlLayout, ReadError> {
    let file = std::fs::File::open(path)?;
    let mut reader = MzMLReader::new(file);
    reader.set_detail_level(DetailLevel::MetadataOnly);

    let mut layout = MzmlLayout {
        mobility_kind: None,
        cycle_rts_ms: Vec::new(),
        ms1_spectra: Vec::new(),
        windows: Vec::new(),
    };
    // window key (rounded lower,upper) → slot in `layout.windows`
    let mut window_index: HashMap<(i64, i64), usize> = HashMap::new();
    let mut cycle: Option<u32> = None;
    let mut warned_ms2_before_ms1 = false;
    let mut warned_unknown_window = false;

    for spec in reader {
        if spec.signal_continuity().is_profile() {
            return Err(ReadError::Build(format!(
                "profile-mode spectrum in {path:?}; only centroided mzML is supported \
                 (on-the-fly centroiding is not implemented)"
            )));
        }
        if layout.mobility_kind.is_none() {
            // Latch on the first spectrum that actually carries a scan, so a
            // scanless leading spectrum can't wrongly lock in `Absent`.
            layout.mobility_kind = detect_mobility_kind(&spec);
        }
        let position = u32::try_from(spec.index()).map_err(|_| {
            ReadError::Build(format!(
                "{path:?}: spectrum index {} exceeds u32",
                spec.index()
            ))
        })?;

        if spec.ms_level() == 1 {
            let rt_min = spec.start_time();
            if !rt_min.is_finite() {
                return Err(ReadError::Build(format!(
                    "{path:?}: MS1 scan has a non-finite start time ({rt_min}); cannot build a \
                     cycle→RT mapping"
                )));
            }
            if layout.cycle_rts_ms.len() == MAX_CYCLE_COUNT {
                return Err(ReadError::Build(format!(
                    "{path:?} has more than {MAX_CYCLE_COUNT} MS1 cycles, the limit of the \
                     index layout (cycle indices are stored as u16)"
                )));
            }
            let c = cycle.map_or(0, |c| c + 1);
            cycle = Some(c);
            let rt_ms = (rt_min * 60_000.0).round().max(0.0) as u32;
            layout.cycle_rts_ms.push(rt_ms);
            layout.ms1_spectra.push(SpectrumRef { position, cycle: c });
        } else {
            let Some(c) = cycle else {
                if !warned_ms2_before_ms1 {
                    warn!("mzML: MS2 scan before any MS1; skipping (warm-up/calibration?)");
                    warned_ms2_before_ms1 = true;
                }
                continue;
            };
            let Some(prec) = spec.precursor() else {
                continue;
            };
            let Some((mz_start, mz_end)) = window_bounds(prec.isolation_window()) else {
                if !warned_unknown_window {
                    warn!("mzML: isolation window with Unknown bounds; skipping spectrum");
                    warned_unknown_window = true;
                }
                continue;
            };
            let windows = &mut layout.windows;
            let cycle_count = layout.cycle_rts_ms.len();
            let slot = *window_index
                .entry(window_key(mz_start, mz_end))
                .or_insert_with(|| {
                    windows.push(WindowLayout {
                        mz_start,
                        mz_end,
                        spectra: Vec::new(),
                        frame_present: Vec::with_capacity(cycle_count),
                    });
                    windows.len() - 1
                });
            let window = &mut windows[slot];
            let cycle_idx = c as usize;
            if window.frame_present.len() <= cycle_idx {
                window.frame_present.resize(cycle_idx + 1, false);
            }
            window.frame_present[cycle_idx] = true;
            window.spectra.push(SpectrumRef { position, cycle: c });
        }
    }
    Ok(layout)
}

/// Dedup windows by their bounds at millidalton (1e-3 m/z) precision -- fine
/// enough to keep genuinely distinct DIA windows apart, coarse enough that float
/// jitter maps a recurring window to one bin.
fn window_key(mz_start: f32, mz_end: f32) -> (i64, i64) {
    (
        (mz_start as f64 * 1000.0).round() as i64,
        (mz_end as f64 * 1000.0).round() as i64,
    )
}

/// A single isolation window → one ring, with a non-degenerate IM AABB strictly
/// enclosing the sentinel so `simplify_vw_preserve` cannot collapse coincident
/// IM corners.
fn window_scheme(mz_start: f32, mz_end: f32) -> QuadrupoleIsolationScheme {
    QuadrupoleIsolationScheme::from_xxyy(std::iter::once((
        mz_start as f64,
        mz_end as f64,
        0.0,
        2.0,
    )))
}

/// The fragmented m/z range of an mzML file from spectrum metadata alone.
///
/// mzML has no run-level window table, so this walks every spectrum header with
/// the binary arrays left undecoded (`DetailLevel::MetadataOnly`). It keeps the
/// windows [`from_mzml_file`] would index and more: MS2 spectra before the
/// first MS1 and windows whose spectra carry no peaks are counted here and
/// dropped there, so the result is the index's hull or a superset of it.
pub fn read_mzml_fragmented_range(path: &Path) -> Result<TupleRange<f64>, ReadError> {
    let file = std::fs::File::open(path)?;
    let mut reader = MzMLReader::new(BufReader::new(file));
    reader.set_detail_level(DetailLevel::MetadataOnly);

    // Distinct DIA schemes are a few hundred windows at most.
    let mut windows: HashMap<(i64, i64), (f32, f32)> = HashMap::with_capacity(1024);
    for spec in reader {
        if spec.ms_level() == 1 {
            continue;
        }
        let Some(prec) = spec.precursor() else {
            continue;
        };
        let Some((mz_start, mz_end)) = window_bounds(prec.isolation_window()) else {
            continue;
        };
        windows
            .entry(window_key(mz_start, mz_end))
            .or_insert((mz_start, mz_end));
    }
    let schemes: Vec<QuadrupoleIsolationScheme> = windows
        .values()
        .map(|&(mz_start, mz_end)| window_scheme(mz_start, mz_end))
        .collect();
    assert_eq!(schemes.len(), windows.len());
    fragmented_range_of(&schemes)
        .ok_or_else(|| ReadError::Build(format!("{path:?} has no MS2 isolation window")))
}

/// Re-read `spectra` through the spectrum index and decode their peaks into
/// `scratch` (cleared first), in the given order.
fn decode_spectra<T: RTIndex>(
    reader: &mut MzMLReader<std::fs::File>,
    spectra: &[SpectrumRef],
    scratch: &mut PeakColumns<T>,
    path: &Path,
) -> Result<(), ReadError> {
    scratch.clear();
    for spectrum in spectra {
        let position = usize::try_from(spectrum.position).expect("u32 fits usize");
        let spec = reader.get_spectrum_by_index(position).ok_or_else(|| {
            ReadError::Build(format!(
                "{path:?}: spectrum {position} could not be read back through the spectrum \
                 index"
            ))
        })?;
        // Pass 1 numbered spectra by their `index` attribute; the offset index
        // must point at the same spectrum or peaks would land in the wrong group.
        if spec.index() != position {
            return Err(ReadError::Build(format!(
                "{path:?}: the spectrum index entry {position} holds spectrum index {}; \
                 the mzML index does not match the spectrum list",
                spec.index()
            )));
        }
        push_peaks(&spec, T::new(spectrum.cycle), scratch);
    }
    Ok(())
}

/// Push a spectrum's centroid peaks into `out`, dropping non-finite m/z and
/// clamping negative intensities (both would trip `IndexedPeakGroup::new`).
///
/// mzML carries no per-peak mobility. A run that declares a 1/K0 axis still
/// gets a mobility column, filled with the sentinel; every other run gets none.
fn push_peaks<T: RTIndex>(spec: &impl SpectrumLike, cycle_index: T, out: &mut PeakColumns<T>) {
    let peaks = spec.peaks();
    out.reserve(peaks.len());
    let finite = peaks.iter().filter(|p| p.mz.is_finite());
    match out.mobility_layout() {
        MobilityLayout::PerPeak => {
            let mobility = mobility_sentinel();
            for p in finite {
                out.push(p.mz as f32, p.intensity.max(0.0), mobility, cycle_index);
            }
        }
        MobilityLayout::Absent => {
            for p in finite {
                out.push_without_mobility(p.mz as f32, p.intensity.max(0.0), cycle_index);
            }
        }
    }
}

/// First strictly-overlapping window pair, if any. Half-open: adjacent DIA
/// windows SHARE an edge (`upper == next.lower`), which is NOT an overlap -- only
/// a strict interior intersection (`a.lo < b.hi && b.lo < a.hi`) counts, so a
/// normal contiguous DIA scheme does not trip it.
fn first_overlapping_pair(windows: &[WindowLayout]) -> Option<(usize, usize)> {
    for (i, a) in windows.iter().enumerate() {
        for (j, b) in windows.iter().enumerate().skip(i + 1) {
            if a.mz_start < b.mz_end && b.mz_start < a.mz_end {
                return Some((i, j));
            }
        }
    }
    None
}

fn warn_on_overlapping_windows(windows: &[WindowLayout]) {
    if let Some((i, j)) = first_overlapping_pair(windows) {
        let (a, b) = (&windows[i], &windows[j]);
        warn!(
            "mzML: overlapping isolation windows ([{:.3},{:.3}] vs [{:.3},{:.3}]); \
             staggered/demux acquisition is out of scope -- results may be approximate",
            a.mz_start, a.mz_end, b.mz_start, b.mz_end
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mzdata::spectrum::{
        IsolationWindow,
        IsolationWindowState,
    };

    fn win(mz_start: f32, mz_end: f32) -> WindowLayout {
        WindowLayout {
            mz_start,
            mz_end,
            spectra: Vec::new(),
            frame_present: Vec::new(),
        }
    }

    #[test]
    fn window_bounds_complete_and_explicit_are_absolute() {
        // Thermo DIA lands `Complete`: lower/upper are ABSOLUTE m/z.
        let w = IsolationWindow {
            target: 401.43,
            lower_bound: 400.43,
            upper_bound: 402.43,
            flags: IsolationWindowState::Complete,
        };
        assert_eq!(window_bounds(&w), Some((400.43, 402.43)));
        let w2 = IsolationWindow {
            flags: IsolationWindowState::Explicit,
            ..w
        };
        assert_eq!(window_bounds(&w2), Some((400.43, 402.43)));
    }

    #[test]
    fn window_bounds_offset_is_relative_to_target() {
        let w = IsolationWindow {
            target: 500.0,
            lower_bound: 1.0,
            upper_bound: 1.5,
            flags: IsolationWindowState::Offset,
        };
        assert_eq!(window_bounds(&w), Some((499.0, 501.5)));
    }

    #[test]
    fn window_bounds_unknown_is_none() {
        let w = IsolationWindow {
            target: 500.0,
            lower_bound: 0.0,
            upper_bound: 0.0,
            flags: IsolationWindowState::Unknown,
        };
        assert_eq!(window_bounds(&w), None);
    }

    #[test]
    fn edge_touching_windows_do_not_overlap() {
        // Contiguous DIA: win N upper == win N+1 lower. Must NOT be flagged.
        let ws = vec![win(400.0, 402.0), win(402.0, 404.0), win(404.0, 406.0)];
        assert_eq!(first_overlapping_pair(&ws), None);
    }

    #[test]
    fn interior_overlap_is_detected() {
        let ws = vec![win(400.0, 403.0), win(402.0, 405.0)];
        assert_eq!(first_overlapping_pair(&ws), Some((0, 1)));
    }
}
