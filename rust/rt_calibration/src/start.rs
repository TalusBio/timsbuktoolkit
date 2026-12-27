//! Curves for the fit to start from: the heaviest rising path through a grid of
//! calibrants.

use crate::Point;
use crate::curve::interpolate;
use crate::grid::{
    Grid,
    Node,
};
use crate::path::{
    PathfindingScratch,
    find_optimal_path,
};

/// A rising line through the grid, as columns of equal length of at least two.
pub(crate) struct StartPath {
    library: Vec<f64>,
    observed: Vec<f64>,
}

impl StartPath {
    /// `None` below two points.
    fn new(path: &[Point]) -> Option<Self> {
        (path.len() >= 2).then(|| Self {
            library: path.iter().map(|point| point.library).collect(),
            observed: path.iter().map(|point| point.observed).collect(),
        })
    }

    pub(crate) fn library_ends(&self) -> (f64, f64) {
        (self.library[0], self.library[self.library.len() - 1])
    }

    /// The observed RT at `library`, held at the path's ends.
    pub(crate) fn at(&self, library: f64) -> f64 {
        let (first, last) = self.library_ends();
        interpolate(&self.library, &self.observed, library.clamp(first, last))
    }
}

/// Finds paths, reusing one grid.
pub(crate) struct StartFinder {
    grid: Grid,
    /// What suppression left of the grid. Ties can make it longer than a side.
    filtered: Vec<Node>,
    scratch: PathfindingScratch,
    points: Vec<Point>,
    lookback: usize,
}

impl StartFinder {
    /// `bins` must be positive.
    pub(crate) fn new(bins: usize, lookback: usize) -> Self {
        Self {
            // A placeholder range: every path sets its own.
            grid: Grid::new(bins, (0.0, 1.0), (0.0, 1.0)),
            filtered: Vec::with_capacity(bins),
            scratch: PathfindingScratch::default(),
            points: Vec::new(),
            lookback,
        }
    }

    /// The path through `points`, pairs of library and observed RT. `None` when
    /// they span no range, one is not finite, or nothing rises through them.
    ///
    /// A path that misses over 5% of the points at either end is tried once more
    /// with each observed time's votes capped, and kept if it misses fewer.
    pub(crate) fn path(&mut self, points: impl Iterator<Item = (f64, f64)>) -> Option<StartPath> {
        self.points.clear();
        self.points.extend(points.map(|(library, observed)| Point {
            library,
            observed,
            weight: 1.0,
        }));
        let (x_range, y_range) = ranges(&self.points)?;
        self.grid.reconfigure(x_range, y_range);
        for point in &self.points {
            self.grid.add(point);
        }
        if !self.grid.suppress_nonmax() {
            return None;
        }
        let path = self.heaviest_path();
        let missed = self.missed_tail(&path);
        if missed <= self.points.len() / 20 {
            return StartPath::new(&path);
        }
        self.cap_cycles();
        self.grid.suppress_below_second();
        let retry = self.heaviest_path();
        let remaining = self.missed_tail(&retry);
        StartPath::new(if remaining < missed { &retry } else { &path })
    }

    fn heaviest_path(&mut self) -> Vec<Point> {
        self.filtered.clear();
        self.filtered.extend(
            self.grid
                .nodes()
                .iter()
                .filter(|n| !n.suppressed && n.center.weight > 0.0)
                .copied(),
        );
        find_optimal_path(&mut self.filtered, self.lookback, &mut self.scratch)
    }

    /// The points before the path begins or after it ends, whichever is more.
    /// One cycle can hold many calibrants, so the ends themselves count as covered.
    fn missed_tail(&self, path: &[Point]) -> usize {
        let [first, .., last] = path else {
            return self.points.len();
        };
        let mut before = 0;
        let mut after = 0;
        for point in &self.points {
            before += usize::from(point.observed < first.observed);
            after += usize::from(point.observed > last.observed);
        }
        before.max(after)
    }

    /// Votes again, with each observed time limited to twice the mean number of
    /// calibrants per time.
    fn cap_cycles(&mut self) {
        self.points.sort_unstable_by(|a, b| {
            (a.observed.total_cmp(&b.observed)).then_with(|| a.library.total_cmp(&b.library))
        });
        let cycles = self.points.chunk_by(|a, b| a.observed == b.observed);
        let budget = 2.0 * self.points.len() as f64 / cycles.clone().count() as f64;
        self.grid.reset();
        for cycle in cycles {
            let weight = (budget / cycle.len() as f64).min(1.0);
            for point in cycle {
                self.grid.add(&Point { weight, ..*point });
            }
        }
    }
}

type Range = (f64, f64);

/// The library and observed RT ranges of `points`. `None` if either is empty or
/// a value is not finite.
fn ranges(points: &[Point]) -> Option<(Range, Range)> {
    let empty = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut x, mut y) = (empty, empty);
    for point in points {
        if !(point.library.is_finite() && point.observed.is_finite()) {
            return None;
        }
        x = (x.0.min(point.library), x.1.max(point.library));
        y = (y.0.min(point.observed), y.1.max(point.observed));
    }
    (x.0 < x.1 && y.0 < y.1).then_some((x, y))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_crowded_apex_cannot_hide_the_late_gradient() {
        // Four observations per diagonal cell. One cycle wins every later
        // column, with its strongest cell at the far end of the library.
        let ridge = (0..20)
            .flat_map(|i| (0..4).map(move |j| (i as f64 + 0.5, i as f64 + 0.2 + 0.2 * j as f64)));
        let stripe = (10..20).flat_map(|i| std::iter::repeat_n((i as f64 + 0.5, 9.5), i));
        let mut finder = StartFinder::new(20, 30);
        let path = finder.path(ridge.chain(stripe)).unwrap();
        let late = path.at(18.5);
        assert!((late - 18.5).abs() < 0.5, "got {late}");

        // The capped votes do not leak into the next path.
        let line = (0..20).map(|i| (i as f64, i as f64));
        let path = finder
            .path(line.chain(std::iter::repeat_n((10.0, 10.0), 50)))
            .unwrap();
        assert_eq!(path.library.len(), 20);
        assert_eq!(path.at(10.0), 10.0);
    }

    #[test]
    fn nothing_to_follow_gives_no_path() {
        let falling = (0..10)
            .map(|i| (i as f64, 9.0 - i as f64))
            .chain(std::iter::repeat_n((5.0, 4.0), 30));
        let mut finder = StartFinder::new(10, 30);
        assert!(finder.path(falling).is_none());
        for points in [
            vec![],
            vec![(1.0, 1.0), (1.0, 2.0)],
            vec![(1.0, 1.0), (2.0, 1.0)],
            vec![(0.0, 0.0), (f64::NAN, 1.0), (2.0, 2.0)],
        ] {
            assert!(finder.path(points.into_iter()).is_none());
        }
    }

    #[test]
    fn a_path_is_held_at_its_ends() {
        let path = StartFinder::new(30, 30)
            .path((0..50).map(|i| (i as f64, i as f64)))
            .unwrap();
        assert!((path.at(25.0) - 25.0).abs() < 1.0);
        assert_eq!(path.at(100.0), path.at(path.library_ends().1));
    }
}
