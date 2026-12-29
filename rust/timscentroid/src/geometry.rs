use geo::algorithm::line_intersection::{
    LineIntersection,
    line_intersection,
};
use geo::{
    Coord,
    Intersects,
    MultiPolygon,
    Polygon,
    Rect,
    SimplifyVwPreserve,
    coord,
};
use serde::{
    Deserialize,
    Serialize,
};

/// Utilities to convert quad windows to geometries.
use timsrust::core::QuadrupoleSettings;

use crate::utils::TupleRange;

/// The m/z span covered by every scheme of an acquisition: the hull of each
/// scheme's [`QuadrupoleIsolationScheme::fragmented_range`].
///
/// The one definition of "the acquisition's fragmented range". The built index
/// and the metadata-only probes ([`crate::reader::RawReader::read_fragmented_range`],
/// [`crate::IndexedTimstofPeaks::read_fragmented_range`]) all go through it, so
/// a library filtered by a probed range and a Phase 3 gate built from the index
/// measure the same windows the same way. Returns `None` if there are no
/// groups or any group lacks valid m/z coverage.
pub fn fragmented_range_of<'a>(
    schemes: impl IntoIterator<Item = &'a QuadrupoleIsolationScheme>,
) -> Option<TupleRange<f64>> {
    let mut hull: Option<(f64, f64)> = None;
    for scheme in schemes {
        let (start, end) = scheme.fragmented_range()?;
        hull = Some(match hull {
            None => (start, end),
            Some((lower, upper)) => (lower.min(start), upper.max(end)),
        });
    }
    hull.map(|(lower, upper)| {
        TupleRange::try_new(lower, upper).expect("hull of ordered ranges is ordered")
    })
}

/// Holds the information of the quadrupole isolation windows.
/// Internally stored as a list of pre-classified `RingShape` entries so
/// the hot-path `intersects` / `intersects_ranges` calls stay alloc-free
/// on the common rectangle and ramped-trapezoid cases and only fall back
/// to the general polygon path when a ring is something exotic.
///
/// # On-disk format
///
/// Serialization emits a bare JSON array of `RingShape` (the v2 format).
/// Deserialization tolerates both v2 (array) and the legacy v1
/// (`{"inner": <MultiPolygon>}`) shape: v1 caches load with a
/// `tracing::warn!` and a one-time reclassification pass.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(into = "Vec<RingShape>", from = "QuadWire")]
pub struct QuadrupoleIsolationScheme {
    ring_shapes: Vec<RingShape>,
}

/// Ring classification. Cheap-to-intersect shapes (AABB, Trapezoid) are
/// handled inline with pure scalar math; anything else falls through to
/// the `Polygon` fallback which replays the legacy `geo` path.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub enum RingShape {
    /// Axis-aligned rectangle. Matches static DIA isolation windows.
    Aabb { mz: (f64, f64), im: (f64, f64) },
    /// Quadrilateral with two horizontal edges (at `im.0` and `im.1`)
    /// and two slanted sides. Matches diagonal scans (see `straight_ramp`).
    /// - `mz_lo = (mz at im.0, mz at im.1)` for the left slanted side.
    /// - `mz_hi = (mz at im.0, mz at im.1)` for the right slanted side.
    Trapezoid {
        im: (f64, f64),
        mz_lo: (f64, f64),
        mz_hi: (f64, f64),
    },
    /// Generic polygon fallback. Not expected on current instruments --
    /// loading one fires a single-shot `tracing::warn!` asking the user
    /// to report the ring shape so we can extend the classifier.
    Polygon(Polygon<f64>),
}

// ---------------------------------------------------------------------------
// Serde wire: v2-then-v1 fallback
// ---------------------------------------------------------------------------

#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum QuadWire {
    /// v2 on-disk shape: bare JSON array of `RingShape`.
    V2(Vec<RingShape>),
    /// v1 legacy shape: `{"inner": <MultiPolygon>}`. Kept only for
    /// backwards-compatibility with caches written before the fast-path
    /// refactor. Upgraded on the fly with a `tracing::warn!`.
    V1(QuadrupoleIsolationSchemeV1),
}

#[derive(Debug, Clone, Deserialize)]
struct QuadrupoleIsolationSchemeV1 {
    inner: MultiPolygon<f64>,
}

impl From<QuadrupoleIsolationScheme> for Vec<RingShape> {
    fn from(q: QuadrupoleIsolationScheme) -> Self {
        q.ring_shapes
    }
}

impl From<QuadWire> for QuadrupoleIsolationScheme {
    fn from(w: QuadWire) -> Self {
        match w {
            QuadWire::V2(ring_shapes) => Self { ring_shapes },
            QuadWire::V1(v1) => {
                tracing::warn!(
                    "Loaded v1 QuadrupoleIsolationScheme (raw MultiPolygon). \
                     Upgrading to v2 in memory by classifying rings. Rebuild \
                     the cache to skip this at every load."
                );
                Self {
                    ring_shapes: classify_rings(&v1.inner),
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Ring classification
// ---------------------------------------------------------------------------

fn classify_rings(mp: &MultiPolygon<f64>) -> Vec<RingShape> {
    mp.0.iter().map(classify_ring).collect()
}

/// One-shot warning when a ring lands on the generic polygon fallback.
/// Fires at most once per process; subsequent fallbacks are silent to
/// avoid spamming the log. Includes the offending ring's coords so users
/// have something concrete to paste into an issue.
static POLYGON_FALLBACK_WARNED: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);

fn warn_polygon_fallback_once(poly: &Polygon<f64>) {
    use std::sync::atomic::Ordering;
    if POLYGON_FALLBACK_WARNED
        .compare_exchange(false, true, Ordering::Relaxed, Ordering::Relaxed)
        .is_ok()
    {
        let coords: Vec<(f64, f64)> = poly.exterior().coords().map(|c| (c.x, c.y)).collect();
        let interiors_n = poly.interiors().len();
        tracing::warn!(
            exterior = ?coords,
            interiors = interiors_n,
            "QuadrupoleIsolationScheme ring did not match AABB or Trapezoid fast-paths \
             and fell back to full polygon intersect. This hurts hot-loop performance. \
             Please report the ring at https://github.com/TalusBio/timsbuktoolkit/issues \
             so we can add a fast-path variant."
        );
    }
}

fn classify_ring(poly: &Polygon<f64>) -> RingShape {
    if !poly.interiors().is_empty() {
        warn_polygon_fallback_once(poly);
        return RingShape::Polygon(poly.clone());
    }
    let coords: Vec<Coord<f64>> = poly.exterior().coords().copied().collect();
    // Expect a closed ring: 5 coords with coords[0] == coords[4].
    if coords.len() != 5 || coords[0] != coords[4] {
        warn_polygon_fallback_once(poly);
        return RingShape::Polygon(poly.clone());
    }
    let pts = &coords[..4];

    // AABB: exactly 2 distinct x, 2 distinct y, 2 vertices at each extreme.
    let xs = [pts[0].x, pts[1].x, pts[2].x, pts[3].x];
    let ys = [pts[0].y, pts[1].y, pts[2].y, pts[3].y];
    let (x_min, x_max) = minmax(&xs);
    let (y_min, y_max) = minmax(&ys);
    let x_pair_only = xs.iter().all(|&x| x == x_min || x == x_max);
    let y_pair_only = ys.iter().all(|&y| y == y_min || y == y_max);
    if x_pair_only && y_pair_only && x_min != x_max && y_min != y_max {
        let n_at_xmin = xs.iter().filter(|&&x| x == x_min).count();
        let n_at_ymin = ys.iter().filter(|&&y| y == y_min).count();
        if n_at_xmin == 2 && n_at_ymin == 2 {
            return RingShape::Aabb {
                mz: (x_min, x_max),
                im: (y_min, y_max),
            };
        }
    }

    // Trapezoid: exactly 2 distinct y values (horizontal top + bottom),
    // 2 vertices at each.
    let ys_unique = unique_sorted(&ys);
    if ys_unique.len() == 2 {
        let im_lo = ys_unique[0];
        let im_hi = ys_unique[1];
        let mut mz_at_lo: Vec<f64> = pts.iter().filter(|p| p.y == im_lo).map(|p| p.x).collect();
        let mut mz_at_hi: Vec<f64> = pts.iter().filter(|p| p.y == im_hi).map(|p| p.x).collect();
        if mz_at_lo.len() == 2 && mz_at_hi.len() == 2 {
            mz_at_lo.sort_by(|a, b| a.partial_cmp(b).unwrap());
            mz_at_hi.sort_by(|a, b| a.partial_cmp(b).unwrap());
            return RingShape::Trapezoid {
                im: (im_lo, im_hi),
                mz_lo: (mz_at_lo[0], mz_at_hi[0]),
                mz_hi: (mz_at_lo[1], mz_at_hi[1]),
            };
        }
    }

    warn_polygon_fallback_once(poly);
    RingShape::Polygon(poly.clone())
}

fn minmax(xs: &[f64]) -> (f64, f64) {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for &x in xs {
        if x < lo {
            lo = x;
        }
        if x > hi {
            hi = x;
        }
    }
    (lo, hi)
}

fn unique_sorted(xs: &[f64]) -> Vec<f64> {
    let mut v: Vec<f64> = xs.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v.dedup();
    v
}

/// How far an edge of an isolation step may lie from the [`straight_ramp`] that
/// stands in for it, as a share of the isolation width.
const RAMP_TOLERANCE: f64 = 0.1;

// ---------------------------------------------------------------------------
// Intersection primitives
// ---------------------------------------------------------------------------

#[inline]
fn overlap(a: (f64, f64), b: (f64, f64)) -> bool {
    !(a.1 < b.0 || b.1 < a.0)
}

/// The mobilities at which a ramp lets any of `mz` through.
///
/// ```text
///   im.1 ┌─────────┐ mz_hi.1        `t` runs from 0 at im.0 to 1 at im.1.
///         \      ▒▒▒\                A query reaches the ramp where the left
///          \    ▒▒▒▒▒\               edge is at or below its upper m/z and the
///           \   ▒▒▒▒▒ \              right edge at or above its lower m/z.
///   im.0     └─────────┘ mz_hi.0
///         mz_lo.0
/// ```
pub fn ramp_mobility_span(
    im: (f64, f64),
    mz_lo: (f64, f64),
    mz_hi: (f64, f64),
    mz: (f64, f64),
) -> Option<(f64, f64)> {
    let t = clip_upper((0.0, 1.0), mz_lo, mz.1)?;
    let t = clip_upper(t, (-mz_hi.0, -mz_hi.1), -mz.0)?;
    Some((lerp(im, t.0), lerp(im, t.1)))
}

/// The part of `t` where the line from `x.0` at 0 to `x.1` at 1 is at most `upper`.
fn clip_upper(t: (f64, f64), x: (f64, f64), upper: f64) -> Option<(f64, f64)> {
    match (x.0 <= upper, x.1 <= upper) {
        (true, true) => Some(t),
        (false, false) => None,
        (true, false) => intersection(t, (0.0, (upper - x.0) / (x.1 - x.0))),
        (false, true) => intersection(t, ((upper - x.0) / (x.1 - x.0), 1.0)),
    }
}

fn intersection(a: (f64, f64), b: (f64, f64)) -> Option<(f64, f64)> {
    let span = (a.0.max(b.0), a.1.min(b.1));
    (span.0 <= span.1).then_some(span)
}

fn lerp(values: (f64, f64), t: f64) -> f64 {
    if t == 1.0 {
        values.1
    } else {
        values.0 + (values.1 - values.0) * t
    }
}

/// `geo` finds no intersection when a coordinate is so large that its product
/// with another overflows, as with a query over every mobility.
fn query_rect(mz: (f64, f64), im: (f64, f64)) -> Rect<f64> {
    // Far beyond any m/z or mobility.
    const LIMIT: f64 = 1e6;
    let clamp = |v: f64| v.clamp(-LIMIT, LIMIT);
    Rect::new(
        coord! { x: clamp(mz.0), y: clamp(im.0) },
        coord! { x: clamp(mz.1), y: clamp(im.1) },
    )
}

struct MinMax {
    inner: Option<(f64, f64)>,
}

impl MinMax {
    fn update(&mut self, v: f64) {
        if let Some((min, max)) = self.inner {
            if v < min {
                self.inner = Some((v, max));
            }
            if v > max {
                self.inner = Some((min, v));
            }
        } else {
            self.inner = Some((v, v));
        }
    }
}

impl RingShape {
    /// Projection of one connected isolation shape on the m/z axis.
    /// An empty or invalid shape cannot define a search window.
    pub fn mz_range(&self) -> Option<(f64, f64)> {
        let valid = |(lo, hi): (f64, f64)| {
            (lo.is_finite() && hi.is_finite() && lo <= hi).then_some((lo, hi))
        };
        match self {
            Self::Aabb { mz, .. } => valid(*mz),
            Self::Trapezoid { mz_lo, mz_hi, .. } => {
                let a = valid((mz_lo.0, mz_hi.0))?;
                let b = valid((mz_lo.1, mz_hi.1))?;
                Some((a.0.min(b.0), a.1.max(b.1)))
            }
            Self::Polygon(poly) => {
                let mut bounds = MinMax { inner: None };
                for coord in poly.exterior().coords() {
                    if !coord.x.is_finite() {
                        return None;
                    }
                    bounds.update(coord.x);
                }
                bounds.inner
            }
        }
    }

    /// The 1/K0 this shape spans, lowest first.
    pub fn ook0_range(&self) -> (f64, f64) {
        match self {
            Self::Aabb { mz: _, im }
            | Self::Trapezoid {
                im,
                mz_lo: _,
                mz_hi: _,
            } => (im.0.min(im.1), im.0.max(im.1)),
            Self::Polygon(poly) => {
                let mut bounds = MinMax { inner: None };
                for coord in poly.exterior().coords() {
                    bounds.update(coord.y);
                }
                bounds.inner.expect("a polygon has corners")
            }
        }
    }
}

impl QuadrupoleIsolationScheme {
    /// Indexed isolation geometry in stable shape order.
    pub fn shapes(&self) -> &[RingShape] {
        &self.ring_shapes
    }

    /// Returns true if the given mz and im ranges intersect any of the
    /// isolation rings.
    pub fn intersects(&self, mz_range: (f64, f64), im_range: (f64, f64)) -> bool {
        for shape in &self.ring_shapes {
            let hit = match shape {
                RingShape::Aabb { mz, im } => overlap(*mz, mz_range) && overlap(*im, im_range),
                RingShape::Trapezoid { im, mz_lo, mz_hi } => {
                    ramp_mobility_span(*im, *mz_lo, *mz_hi, mz_range)
                        .is_some_and(|span| overlap(span, im_range))
                }
                RingShape::Polygon(poly) => poly.intersects(&query_rect(mz_range, im_range)),
            };
            if hit {
                return true;
            }
        }
        false
    }

    /// Mobility bounds covering the intersection with all rings. This can
    /// include gaps between rings.
    pub fn intersects_ranges(
        &self,
        mz_range: (f64, f64),
        im_range: (f64, f64),
    ) -> Option<(f64, f64)> {
        let mut out = MinMax { inner: None };
        for shape in &self.ring_shapes {
            match shape {
                RingShape::Aabb { mz, im } => {
                    if overlap(*mz, mz_range) && overlap(*im, im_range) {
                        out.update(im.0.max(im_range.0));
                        out.update(im.1.min(im_range.1));
                    }
                }
                RingShape::Trapezoid { im, mz_lo, mz_hi } => {
                    if let Some(span) = ramp_mobility_span(*im, *mz_lo, *mz_hi, mz_range)
                        .and_then(|span| intersection(span, im_range))
                    {
                        out.update(span.0);
                        out.update(span.1);
                    }
                }
                RingShape::Polygon(poly) => {
                    let rect = query_rect(mz_range, im_range);
                    if !poly.intersects(&rect) {
                        continue;
                    }
                    // Extrema of the clipped polygon come from query corners,
                    // enclosed polygon vertices and edge crossings. A fully
                    // enclosed polygon has no crossings.
                    let edges = rect.to_lines();
                    for box_line in edges {
                        if poly.intersects(&box_line.start_point()) {
                            out.update(box_line.start.y);
                        }
                    }
                    let rings = std::iter::once(poly.exterior()).chain(poly.interiors());
                    for poly_line in rings.flat_map(|ring| ring.lines()) {
                        if rect.intersects(&poly_line.start_point()) {
                            out.update(poly_line.start.y);
                        }
                        for box_line in edges {
                            match line_intersection(poly_line, box_line) {
                                None => continue,
                                Some(LineIntersection::Collinear { intersection }) => {
                                    out.update(intersection.start.y);
                                    out.update(intersection.end.y);
                                }
                                Some(LineIntersection::SinglePoint {
                                    intersection,
                                    is_proper: _,
                                }) => {
                                    out.update(intersection.y);
                                }
                            }
                        }
                    }
                }
            }
        }
        out.inner
    }

    /// Returns the overall mz span covered by all rings. Used once at
    /// index-load time by the scorer to clip precursor queries to the
    /// fragmented m/z range.
    pub fn fragmented_range(&self) -> Option<(f64, f64)> {
        let mut bounds = MinMax { inner: None };
        for shape in &self.ring_shapes {
            let (lo, hi) = shape.mz_range()?;
            bounds.update(lo);
            bounds.update(hi);
        }
        bounds.inner
    }

    pub(crate) fn from_quad(quad: &QuadrupoleSettings, ims_converter: impl Fn(f64) -> f64) -> Self {
        let xxyys = quad_to_xxyy(quad, ims_converter);
        Self {
            ring_shapes: steps_to_shapes(&xxyys),
        }
    }

    /// Creates a QuadrupoleIsolationScheme from an iterator of
    /// (mz_start, mz_end, im_start, im_end) tuples. Each tuple represents
    /// a quadrupole window.
    pub fn from_xxyy<T: Iterator<Item = (f64, f64, f64, f64)>>(iter: T) -> Self {
        let xxyys: Vec<(f64, f64, f64, f64)> = iter.collect();
        Self {
            ring_shapes: steps_to_shapes(&xxyys),
        }
    }
}

fn quad_to_xxyy(
    quad: &QuadrupoleSettings,
    ims_converter: impl Fn(f64) -> f64,
) -> Vec<(f64, f64, f64, f64)> {
    assert!(quad.scan_starts.len() == quad.scan_ends.len());
    assert!(quad.scan_starts.len() == quad.isolation_windows.len());
    let mut result = Vec::new();
    for i in 0..quad.scan_starts.len() {
        let scan_start = quad.scan_starts[i];
        let scan_end = quad.scan_ends[i];
        let im_start = ims_converter(scan_start as f64);
        let im_end = ims_converter(scan_end as f64);
        let mz_start = f64::from(quad.isolation_windows[i].lower());
        let mz_end = f64::from(quad.isolation_windows[i].upper());
        result.push((mz_start, mz_end, im_start, im_end));
    }
    result
}

/// Steps that touch in mobility and overlap in m/z become one shape.
fn steps_to_shapes(steps: &[(f64, f64, f64, f64)]) -> Vec<RingShape> {
    steps
        .chunk_by(|a, b| a.3 == b.2 && overlap((a.0, a.1), (b.0, b.1)))
        .map(|joined| straight_ramp(joined).unwrap_or_else(|| classify_ring(&outline(joined))))
        .collect()
}

/// A diagonal scan moves its window by a small, constant amount per step, so a
/// straight ramp through the middle of its first and last step describes all of
/// them:
///
/// ```text
///   ┌───────┐
///   └\┐    └\┐
///     \───────\      The ramp crosses every step near its middle.
///     └\┐    └\┐
///       └───────┘
/// ```
///
/// `None` when the window does not move, or when an edge of a step lies further
/// from the ramp than [`RAMP_TOLERANCE`].
fn straight_ramp(steps: &[(f64, f64, f64, f64)]) -> Option<RingShape> {
    let (first, last) = (steps.first()?, steps.last()?);
    if first.0 == last.0 && first.1 == last.1 {
        return None;
    }
    let middle = |step: &(f64, f64, f64, f64)| (step.2 + step.3) / 2.0;
    let along = |im: f64| (im - middle(first)) / (middle(last) - middle(first));
    let lo = |im: f64| lerp((first.0, last.0), along(im));
    let hi = |im: f64| lerp((first.1, last.1), along(im));
    let straight = steps.iter().all(|&(mz_lo, mz_hi, im_start, im_end)| {
        let tolerance = RAMP_TOLERANCE * (mz_hi - mz_lo);
        [im_start, im_end]
            .into_iter()
            .all(|im| (lo(im) - mz_lo).abs() <= tolerance && (hi(im) - mz_hi).abs() <= tolerance)
    });
    let im = (first.2.min(last.3), first.2.max(last.3));
    straight.then(|| RingShape::Trapezoid {
        im,
        mz_lo: (lo(im.0), lo(im.1)),
        mz_hi: (hi(im.0), hi(im.1)),
    })
}

fn outline(steps: &[(f64, f64, f64, f64)]) -> Polygon<f64> {
    let left = steps.iter().flat_map(|s| [(s.0, s.2), (s.0, s.3)]);
    let right = steps.iter().flat_map(|s| [(s.1, s.2), (s.1, s.3)]);
    let ring = Polygon::new(left.chain(right.rev()).collect(), vec![]);
    // A single isolation rectangle is already exact. An area threshold can
    // delete a corner when either dimension is narrow.
    if steps.len() == 1 {
        ring
    } else {
        ring.simplify_vw_preserve(0.01)
    }
}

/// Counts the shape buffer only. A `Polygon` ring's `geo` vertex buffers are
/// skipped: a few per window group, against an index of millions of peaks.
impl alloc_track::HeapSize for QuadrupoleIsolationScheme {
    fn heap_bytes(&self) -> usize {
        let Self { ring_shapes } = self;
        ring_shapes.capacity() * size_of::<RingShape>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use timsrust::core::{
        IsolationWindow,
        Mz,
    };

    /// A query box for intersection tests: `((mz_low, mz_high), (im_low, im_high))`.
    type MzImQuery = ((f64, f64), (f64, f64));

    fn dummy_ims_converter(x: f64) -> f64 {
        // They go in inverted order from 0 == 1.5
        // to 708 == 0.5
        1.5 - (x / 708.0)
    }

    fn isolation(center: f64, width: f64, collision_energy: f64) -> IsolationWindow {
        IsolationWindow::new_from_center(Mz::from(center), Mz::from(width), collision_energy)
    }

    #[test]
    fn narrow_windows_keep_all_four_corners() {
        // The area of a corner triangle is below the ramp simplification threshold.
        let scheme = QuadrupoleIsolationScheme::from_xxyy(
            [(499.9, 500.1, 0.98, 1.01), (501.9, 502.1, 1.03, 1.01)].into_iter(),
        );
        assert_eq!(
            scheme.shapes(),
            &[
                RingShape::Aabb {
                    mz: (499.9, 500.1),
                    im: (0.98, 1.01)
                },
                RingShape::Aabb {
                    mz: (501.9, 502.1),
                    im: (1.01, 1.03)
                },
            ]
        );
        assert!(scheme.intersects((499.91, 499.92), (1.00, 1.01)));
    }

    #[test]
    fn cached_polygon_projects_enclosed_and_partly_clipped_vertices() {
        let json = r#"[{"Polygon":{"exterior":[
            {"x":499.9,"y":0.98},{"x":500.1,"y":1.01},
            {"x":500.1,"y":0.98},{"x":499.9,"y":0.98}
        ],"interiors":[]}}]"#;
        let scheme: QuadrupoleIsolationScheme = serde_json::from_str(json).unwrap();
        for (im, expected) in [
            ((0.97, 1.02), (0.98, 1.01)),
            ((0.99, 1.02), (0.99, 1.01)),
            ((0.97, 1.00), (0.98, 1.00)),
        ] {
            let mz = (499.8, 500.2);
            assert!(scheme.intersects(mz, im));
            assert_eq!(scheme.intersects_ranges(mz, im), Some(expected));
        }
        assert_eq!(scheme.intersects_ranges((502.0, 503.0), (0.97, 1.02)), None);
    }

    #[test]
    fn test_quad_to_geometry_diapasef() {
        let dia_pasef_window = QuadrupoleSettings {
            index: 0,
            // Note scan starts and ends are always in increasing order
            // AND never contain overlaps.
            // (if window 1 is 1-100, window 2 cannot start before 101)
            scan_starts: vec![0, 220],
            scan_ends: vec![200, 300],
            isolation_windows: vec![isolation(900.0, 40.0, 20.0), isolation(500.0, 40.0, 22.0)],
        };
        let quad = QuadrupoleIsolationScheme::from_quad(&dia_pasef_window, dummy_ims_converter);
        assert_eq!(quad.ring_shapes.len(), 2);
    }

    #[test]
    fn test_quad_to_geometry_diagonalpasef_classifies_as_trapezoid() {
        let dia_pasef_window = QuadrupoleSettings {
            index: 0,
            scan_starts: vec![0, 1, 2, 3, 4, 5],
            scan_ends: vec![1, 2, 3, 4, 5, 6],
            // We start isolating the 90-110mz window ar 1.5 ims
            // end in the 85-105mz window a bit under that
            isolation_windows: [100., 99., 98., 97., 96., 95.]
                .into_iter()
                .zip([20.0, 22.0, 24.0, 26.0, 28.0, 30.0])
                .map(|(center, ce)| isolation(center, 20.0, ce))
                .collect(),
        };
        let quad = QuadrupoleIsolationScheme::from_quad(&dia_pasef_window, dummy_ims_converter);
        assert_eq!(quad.ring_shapes.len(), 1);
        let max_ims = dummy_ims_converter(0.0);
        let min_ims = dummy_ims_converter(6.0);
        match &quad.ring_shapes[0] {
            RingShape::Trapezoid { im, mz_lo, mz_hi } => {
                assert!((im.0 - min_ims).abs() < 1e-9);
                assert!((im.1 - max_ims).abs() < 1e-9);
                // Half a step past the centres of the outer steps.
                assert!((mz_lo.0 - 84.5).abs() < 1e-9);
                assert!((mz_lo.1 - 90.5).abs() < 1e-9);
                assert!((mz_hi.0 - 104.5).abs() < 1e-9);
                assert!((mz_hi.1 - 110.5).abs() < 1e-9);
            }
            other => panic!("expected Trapezoid, got {:?}", other),
        }
        // The window's lower edge passes m/z 88 in the middle of scan 2.
        let (low, high) = quad
            .intersects_ranges((87.9, 88.0), (f64::MIN, f64::MAX))
            .unwrap();
        assert!((low - dummy_ims_converter(6.0)).abs() < 1e-9);
        assert!((high - dummy_ims_converter(2.5)).abs() < 1e-9);
        assert!(!quad.intersects((87.9, 88.0), (dummy_ims_converter(2.4), max_ims)));
    }

    #[test]
    fn uneven_steps_answer_a_query_over_every_mobility() {
        // Too far from a straight line, and nearly adjoining boxes are no ramp.
        for steps in [
            [
                (400.0, 500.0, 1.2, 1.1),
                (480.0, 560.0, 1.1, 1.0),
                (490.0, 600.0, 1.0, 0.8),
            ],
            [
                (400.0, 426.0, 1.2, 1.1),
                (425.0, 451.0, 1.1, 1.0),
                (450.0, 476.0, 1.0, 0.9),
            ],
        ] {
            let scheme = QuadrupoleIsolationScheme::from_xxyy(steps.into_iter());
            assert!(matches!(scheme.shapes(), [RingShape::Polygon(_)]));
            for (mz_start, mz_end, ..) in steps {
                let mz = (
                    (mz_start + mz_end) / 2.0 - 0.01,
                    (mz_start + mz_end) / 2.0 + 0.01,
                );
                assert!(scheme.intersects(mz, (f64::MIN, f64::MAX)));
                assert_eq!(
                    scheme.intersects_ranges(mz, (f64::MIN, f64::MAX)),
                    scheme.intersects_ranges(mz, (0.0, 2.0)),
                );
            }
        }
    }

    #[test]
    fn test_intresection_diapasef() {
        let dia_pasef_window = QuadrupoleSettings {
            index: 0,
            scan_starts: vec![0, 220],
            scan_ends: vec![200, 300],
            isolation_windows: vec![isolation(900.0, 40.0, 20.0), isolation(500.0, 40.0, 22.0)],
        };
        let quad_polys =
            QuadrupoleIsolationScheme::from_quad(&dia_pasef_window, dummy_ims_converter);
        // This range should intersect with the first window
        // mz: 880-920, im: 1.0-1.4...ish
        assert!(quad_polys.intersects((880.0, 920.0), (1.0, 1.4)));
    }

    #[test]
    fn test_v1_json_upgrade_classifies_as_aabb() {
        // One of the MS2 window groups from the Hela bench.
        let v1_json = r#"
        {
          "inner": [
            {
              "exterior": [
                {"x": 975.0, "y": 1.3710553037445032},
                {"x": 975.0, "y": 1.1806094858619247},
                {"x": 1000.0, "y": 1.1806094858619247},
                {"x": 1000.0, "y": 1.3710553037445032},
                {"x": 975.0, "y": 1.3710553037445032}
              ],
              "interiors": []
            },
            {
              "exterior": [
                {"x": 775.0, "y": 1.1806094858619247},
                {"x": 775.0, "y": 0.9908424397939822},
                {"x": 800.0, "y": 0.9908424397939822},
                {"x": 800.0, "y": 1.1806094858619247},
                {"x": 775.0, "y": 1.1806094858619247}
              ],
              "interiors": []
            }
          ]
        }
        "#;
        let quad: QuadrupoleIsolationScheme = serde_json::from_str(v1_json).unwrap();
        assert_eq!(quad.ring_shapes.len(), 2);
        for shape in &quad.ring_shapes {
            assert!(matches!(shape, RingShape::Aabb { .. }), "got {:?}", shape);
        }
    }

    #[test]
    fn acquisition_range_rejects_a_group_with_missing_or_invalid_coverage() {
        let valid = QuadrupoleIsolationScheme::from_xxyy([(500.0, 510.0, 0.8, 1.0)].into_iter());
        let empty = QuadrupoleIsolationScheme {
            ring_shapes: vec![],
        };
        assert!(fragmented_range_of([&valid, &empty]).is_none());
        for mz in [(550.0, 540.0), (f64::NAN, 550.0), (540.0, f64::INFINITY)] {
            let invalid = QuadrupoleIsolationScheme {
                ring_shapes: vec![RingShape::Aabb { mz, im: (0.8, 1.0) }],
            };
            assert!(fragmented_range_of([&valid, &invalid]).is_none());
        }
    }

    #[test]
    fn test_v2_json_roundtrip_is_bare_array() {
        let quad = QuadrupoleIsolationScheme {
            ring_shapes: vec![
                RingShape::Aabb {
                    mz: (500.0, 520.0),
                    im: (0.5, 1.5),
                },
                RingShape::Aabb {
                    mz: (520.0, 540.0),
                    im: (0.5, 1.5),
                },
            ],
        };
        let json = serde_json::to_string(&quad).unwrap();
        assert!(json.starts_with('['), "v2 should be a bare array: {json}");
        let reparsed: QuadrupoleIsolationScheme = serde_json::from_str(&json).unwrap();
        assert_eq!(reparsed.ring_shapes, quad.ring_shapes);
    }

    #[test]
    fn test_aabb_intersects_parity_vs_geo() {
        // Same Hela fixture as the v1 upgrade test.
        let v1_json = r#"
        {
          "inner": [
            {"exterior": [
              {"x": 975.0, "y": 1.3710553037445032},
              {"x": 975.0, "y": 1.1806094858619247},
              {"x": 1000.0, "y": 1.1806094858619247},
              {"x": 1000.0, "y": 1.3710553037445032},
              {"x": 975.0, "y": 1.3710553037445032}
            ], "interiors": []}
          ]
        }
        "#;
        let quad: QuadrupoleIsolationScheme = serde_json::from_str(v1_json).unwrap();
        let v1: QuadrupoleIsolationSchemeV1 = serde_json::from_str(v1_json).unwrap();
        let mp = &v1.inner;
        let cases: &[MzImQuery] = &[
            ((980.0, 990.0), (1.2, 1.3)),
            ((970.0, 980.0), (1.18, 1.19)),
            ((850.0, 900.0), (1.2, 1.3)),
            ((700.0, 700.0), (0.5, 0.55)),
        ];
        for (mz, im) in cases {
            let fast = quad.intersects(*mz, *im);
            let rect = Rect::new(coord! { x: mz.0, y: im.0 }, coord! { x: mz.1, y: im.1 });
            let slow = mp.intersects(&rect);
            assert_eq!(fast, slow, "mz={:?} im={:?}", mz, im);
        }
    }
}
