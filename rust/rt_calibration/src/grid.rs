//! Votes for each region of library and observed RT.

use crate::Point;

pub(crate) struct Grid {
    nodes: Vec<Node>,
    x_range: (f64, f64),
    y_range: (f64, f64),
    x_span: f64,
    y_span: f64,
    bins: usize,
}

impl Grid {
    /// An empty grid of `bins` by `bins` nodes over the two ranges.
    pub(crate) fn new(bins: usize, x_range: (f64, f64), y_range: (f64, f64)) -> Self {
        assert!(bins > 0);
        let mut grid = Self {
            nodes: vec![Node::default(); bins * bins],
            x_range,
            y_range,
            x_span: 0.0,
            y_span: 0.0,
            bins,
        };
        grid.reconfigure(x_range, y_range);
        grid
    }

    /// Row-major index of the node holding `(library, observed)`, clamped to the grid.
    fn cell_of(&self, library: f64, observed: f64) -> usize {
        let gx = (((library - self.x_range.0) / self.x_span) * self.bins as f64) as usize;
        let gy = (((observed - self.y_range.0) / self.y_span) * self.bins as f64) as usize;
        gy.min(self.bins - 1) * self.bins + gx.min(self.bins - 1)
    }

    /// Adds the point's weight to its node.
    pub(crate) fn add(&mut self, point: &Point) {
        let Point {
            library,
            observed,
            weight,
        } = *point;
        let index = self.cell_of(library, observed);
        let node = &mut self.nodes[index];
        node.center.weight += weight;
        node.sum_wx += library * weight;
        node.sum_wy += observed * weight;
        node.sum_w += weight;
    }

    /// Applies nonmaximal suppression to the grid nodes.
    ///
    /// A node is marked as non-suppressed only if it is the maximum weight
    /// in BOTH its row AND its column. This ensures we keep only the most
    /// significant alignment points in each dimension.
    ///
    /// `false` when the grid is empty.
    pub(crate) fn suppress_nonmax(&mut self) -> bool {
        // Initialize with 1.0 to handle empty grids gracefully
        let mut max_in_row = vec![1.; self.bins];
        let mut max_in_col = vec![1.; self.bins];

        for (r, mrow_elem) in max_in_row.iter_mut().enumerate() {
            for (c, mcol_elem) in max_in_col.iter_mut().enumerate() {
                let index = r * self.bins + c;
                let weight = self.nodes[index].center.weight;
                if &weight > mrow_elem {
                    *mrow_elem = weight;
                }
                if &weight > mcol_elem {
                    *mcol_elem = weight;
                }
            }
        }

        for (index, node) in self.nodes.iter_mut().enumerate() {
            let r = index / self.bins;
            let c = index % self.bins;
            node.suppressed = true;
            if node.center.weight == max_in_row[r] && node.center.weight == max_in_col[c] {
                node.suppressed = false;
            }
        }

        let votes = |node: &Node| !node.suppressed && node.center.weight != 0.0;
        if !self.nodes.iter().any(votes) {
            return false;
        }
        self.center_survivors();
        true
    }

    /// Rank within observed rows first. A cell eliminated here cannot veto
    /// a weaker ridge in the same library column. Keep ties at the cutoff.
    pub(crate) fn suppress_below_second(&mut self) {
        fn cutoff(weights: impl Iterator<Item = f64>) -> f64 {
            let mut first = 1.0_f64;
            let mut second = 1.0_f64;
            for weight in weights {
                second = second.max(first.min(weight));
                first = first.max(weight);
            }
            second
        }
        for row in self.nodes.chunks_exact_mut(self.bins) {
            let threshold = cutoff(row.iter().map(|n| n.center.weight));
            for node in row {
                node.suppressed = node.center.weight < threshold;
            }
        }
        for col in 0..self.bins {
            let threshold = cutoff(
                self.nodes[col..]
                    .iter()
                    .step_by(self.bins)
                    .filter(|n| !n.suppressed)
                    .map(|n| n.center.weight),
            );
            for node in self.nodes[col..].iter_mut().step_by(self.bins) {
                node.suppressed |= node.center.weight < threshold;
            }
        }
        self.center_survivors();
    }

    fn center_survivors(&mut self) {
        // Replace bin centers with weighted centroids for non-suppressed nodes.
        // Clamp to grid range to avoid interpolation boundary issues.
        for node in self.nodes.iter_mut() {
            if !node.suppressed && node.sum_w > 0.0 {
                let cx = (node.sum_wx / node.sum_w).clamp(self.x_range.0, self.x_range.1);
                let cy = (node.sum_wy / node.sum_w).clamp(self.y_range.0, self.y_range.1);
                node.center.library = cx;
                node.center.observed = cy;
            }
        }
    }

    /// Zero all node weights and suppression flags, preserving bin geometry.
    /// Restores each node center to the midpoint of its bin.
    pub(crate) fn reset(&mut self) {
        for (i, node) in self.nodes.iter_mut().enumerate() {
            let r = i / self.bins;
            let c = i % self.bins;
            node.center = Point {
                library: self.x_range.0 + (c as f64 + 0.5) * (self.x_span / self.bins as f64),
                observed: self.y_range.0 + (r as f64 + 0.5) * (self.y_span / self.bins as f64),
                weight: 0.0,
            };
            node.suppressed = false;
            node.sum_wx = 0.0;
            node.sum_wy = 0.0;
            node.sum_w = 0.0;
        }
    }

    /// Clears the grid and moves it to new ranges.
    pub(crate) fn reconfigure(&mut self, x_range: (f64, f64), y_range: (f64, f64)) {
        assert!(x_range.0 < x_range.1 && y_range.0 < y_range.1);
        self.x_range = x_range;
        self.y_range = y_range;
        self.x_span = x_range.1 - x_range.0;
        self.y_span = y_range.1 - y_range.0;
        self.reset();
    }

    pub(crate) fn nodes(&self) -> &[Node] {
        &self.nodes
    }
}

/// Represents a node (cell) in the grid.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Node {
    pub(crate) center: Point,
    pub(crate) suppressed: bool,
    pub(crate) sum_wx: f64,
    pub(crate) sum_wy: f64,
    pub(crate) sum_w: f64,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_moved_grid_is_empty_and_recentered() {
        let mut grid = Grid::new(10, (0.0, 100.0), (0.0, 100.0));
        grid.add(&Point {
            library: 50.0,
            observed: 50.0,
            weight: 1.0,
        });
        grid.reconfigure((5.0, 200.0), (7.0, 300.0));
        assert!(grid.nodes.iter().all(|n| n.sum_w == 0.0 && !n.suppressed));

        // Ten columns of 19.5 over 5..200 and ten rows of 29.3 over 7..300.
        let first = grid.nodes[0].center;
        assert!((first.library - 14.75).abs() < 1e-9, "{first:?}");
        assert!((first.observed - 21.65).abs() < 1e-9, "{first:?}");
        let last_col = grid.nodes[9].center;
        assert!((last_col.library - 190.25).abs() < 1e-9, "{last_col:?}");
        assert!(
            (last_col.observed - 21.65).abs() < 1e-9,
            "row 0 throughout: {last_col:?}"
        );
    }

    /// Helper function to print grid state and return non-suppressed nodes
    fn print_grid_state(grid: &Grid) -> Vec<(usize, usize, f64)> {
        println!("\nGrid state (S=suppressed, N=not suppressed):");
        for r in 0..grid.bins {
            for c in 0..grid.bins {
                let idx = r * grid.bins + c;
                let marker = if grid.nodes[idx].suppressed { "S" } else { "N" };
                print!("{:4.0}{} ", grid.nodes[idx].center.weight, marker);
            }
            println!();
        }

        let non_suppressed: Vec<_> = grid
            .nodes
            .iter()
            .enumerate()
            .filter(|(_, n)| !n.suppressed)
            .map(|(i, n)| {
                let r = i / grid.bins;
                let c = i % grid.bins;
                (r, c, n.center.weight)
            })
            .collect();

        println!(
            "Non-suppressed nodes (row, col, weight): {:?}",
            non_suppressed
        );
        non_suppressed
    }

    #[test]
    fn rejected_row_cells_cannot_veto_a_column_and_second_place_ties_survive() {
        let mut grid = Grid::new(4, (0., 4.), (0., 4.));
        for (node, weight) in grid.nodes.iter_mut().zip([
            9., 8., 7., 0., 9., 8., 6., 0., 1., 1., 2., 1., 0., 0., 3., 0.,
        ]) {
            node.center.weight = weight;
        }
        grid.suppress_below_second();
        // The 7 and 6 lost their rows. The 2 and 3 win column two.
        assert!(grid.nodes[2].suppressed && grid.nodes[6].suppressed);
        assert!(!grid.nodes[10].suppressed && !grid.nodes[14].suppressed);
        assert!(grid.nodes[8].suppressed && grid.nodes[9].suppressed);
        assert!(!grid.nodes[11].suppressed);
        assert!(grid.nodes[15].suppressed);
    }

    #[test]
    fn test_suppress_nonmax_simple_3x3() {
        // Create a 3x3 grid with known values
        // Grid layout (row, col):
        //   0   1   2
        // 0 [1] [2] [9]  <- max in row 0 is 9
        // 1 [4] [5] [6]  <- max in row 1 is 6
        // 2 [7] [8] [3]  <- max in row 2 is 8
        //   ^   ^   ^
        //   |   |   max in col 2 is 9
        //   |   max in col 1 is 8
        //   max in col 0 is 7

        let mut grid = Grid::new(3, (0.0, 3.0), (0.0, 3.0));

        let test_data = [
            (0.5, 0.5, 1.0), // bin (0,0) = 1
            (1.5, 0.5, 2.0), // bin (0,1) = 2
            (2.5, 0.5, 9.0), // bin (0,2) = 9
            (0.5, 1.5, 4.0), // bin (1,0) = 4
            (1.5, 1.5, 5.0), // bin (1,1) = 5
            (2.5, 1.5, 6.0), // bin (1,2) = 6
            (0.5, 2.5, 7.0), // bin (2,0) = 7
            (1.5, 2.5, 8.0), // bin (2,1) = 8
            (2.5, 2.5, 3.0), // bin (2,2) = 3
        ];

        for (x, y, weight) in test_data.iter() {
            grid.add(&Point {
                library: *x,
                observed: *y,
                weight: *weight,
            });
        }

        assert!(grid.suppress_nonmax());

        let non_suppressed = print_grid_state(&grid);

        // Only nodes that are BOTH row max AND column max should be non-suppressed
        // - (0,2) = 9: max_in_row[0]=9 ✓, max_in_col[2]=9 ✓ → NOT suppressed
        // - (2,1) = 8: max_in_row[2]=8 ✓, max_in_col[1]=8 ✓ → NOT suppressed

        assert_eq!(
            non_suppressed.len(),
            2,
            "Expected 2 non-suppressed nodes, found {}",
            non_suppressed.len()
        );

        assert!(non_suppressed.contains(&(0, 2, 9.0)));
        assert!(non_suppressed.contains(&(2, 1, 8.0)));
    }
}
