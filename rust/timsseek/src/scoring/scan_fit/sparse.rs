//! Non-negative sparse fit of a scan by its candidates' predicted spectra.
//!
//! Solves `min 0.5 |y - A b|^2 + lambda * sum(b)`, `b >= 0`, by coordinate
//! descent down a log-spaced lambda path, takes the peptides of the lowest
//! AICc and refits them without the penalty, so coefficients are not shrunk.
//! Works on `A'A` and `A'y`, whose size does not depend on the row count.

/// Most peptides in one fit.
pub(super) const MAX_COLUMNS: usize = 20;
const PATH_STEPS: u32 = 16;
/// The smallest lambda on the path, as a fraction of the largest.
const PATH_MIN_RATIO: f64 = 1e-3;
const MAX_SWEEPS: u32 = 200;
const SWEEP_TOLERANCE: f64 = 1e-7;
/// A smaller coefficient is rounding residue, not a peptide. `y` sums to 1.
const MIN_COEFFICIENT: f64 = 1e-4;

pub(super) type Coefficients = [f64; MAX_COLUMNS];

/// `A'A`, `A'y` and `y'y` of one scan. Columns of `A` and `y` sum to 1.
pub(super) struct Normal {
    pub(super) gram: [[f64; MAX_COLUMNS]; MAX_COLUMNS],
    pub(super) correlation: Coefficients,
    pub(super) y_squared: f64,
    pub(super) rows: usize,
    pub(super) columns: usize,
}

impl Normal {
    pub(super) fn new(columns: usize, rows: usize) -> Self {
        assert!(columns <= MAX_COLUMNS);
        Self {
            gram: [[0.0; MAX_COLUMNS]; MAX_COLUMNS],
            correlation: [0.0; MAX_COLUMNS],
            y_squared: 0.0,
            rows,
            columns,
        }
    }

    fn squared_error(&self, beta: &Coefficients) -> f64 {
        let mut error = self.y_squared;
        for (j, &value) in beta[..self.columns].iter().enumerate() {
            error += value * (self.fitted(beta, j) - 2.0 * self.correlation[j]);
        }
        error.max(0.0)
    }

    fn fitted(&self, beta: &Coefficients, column: usize) -> f64 {
        self.gram[column][..self.columns]
            .iter()
            .zip(beta)
            .map(|(g, b)| g * b)
            .sum()
    }

    fn descend(&self, lambda: f64, free: &[bool; MAX_COLUMNS], beta: &mut Coefficients) {
        for _ in 0..MAX_SWEEPS {
            let mut largest_move = 0.0f64;
            for column in 0..self.columns {
                let norm = self.gram[column][column];
                if !free[column] || norm <= 0.0 {
                    continue;
                }
                let gradient =
                    self.correlation[column] - self.fitted(beta, column) + beta[column] * norm;
                let updated = ((gradient - lambda) / norm).max(0.0);
                largest_move = largest_move.max((updated - beta[column]).abs());
                beta[column] = updated;
            }
            if largest_move < SWEEP_TOLERANCE {
                break;
            }
        }
    }

    /// One coefficient per column, all at least 0.
    pub(super) fn fit(&self) -> Coefficients {
        let mut beta = [0.0; MAX_COLUMNS];
        let lambda_max = self.correlation[..self.columns]
            .iter()
            .copied()
            .fold(0.0, f64::max);
        if lambda_max <= 0.0 {
            return beta;
        }
        let all = [true; MAX_COLUMNS];
        let mut support = [false; MAX_COLUMNS];
        let mut lowest = f64::INFINITY;
        for step in 1..=PATH_STEPS {
            let lambda = lambda_max * PATH_MIN_RATIO.powf(f64::from(step) / f64::from(PATH_STEPS));
            self.descend(lambda, &all, &mut beta);
            let active = beta.iter().filter(|&&value| value > 0.0).count();
            let aicc = self.aicc(self.squared_error(&beta), active);
            if aicc < lowest {
                lowest = aicc;
                support = beta.map(|value| value > 0.0);
            }
        }
        self.refit(&mut support, &mut beta);
        // Once more without the residue the first pass dropped.
        self.refit(&mut support, &mut beta);
        assert!(beta.iter().all(|&value| value.is_finite() && value >= 0.0));
        beta
    }

    /// Least squares on the chosen columns; the others get 0.
    fn refit(&self, support: &mut [bool; MAX_COLUMNS], beta: &mut Coefficients) {
        for (value, chosen) in beta.iter_mut().zip(&*support) {
            if !chosen {
                *value = 0.0;
            }
        }
        self.descend(0.0, support, beta);
        for (chosen, value) in support.iter_mut().zip(beta) {
            if *value < MIN_COEFFICIENT {
                *value = 0.0;
                *chosen = false;
            }
        }
    }

    fn aicc(&self, squared_error: f64, active: usize) -> f64 {
        let n = self.rows as f64;
        let k = active as f64;
        let free = n - k - 1.0;
        if free <= 0.0 {
            return f64::INFINITY;
        }
        // An exact fit would otherwise win at any size.
        let floor = self.y_squared * 1e-9;
        n * (squared_error.max(floor) / n).ln() + 2.0 * k + 2.0 * k * (k + 1.0) / free
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const COLUMNS: [[f64; 8]; 3] = [
        [0.5, 0.3, 0.2, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.4, 0.4, 0.2, 0.0, 0.0, 0.0],
        // Shares rows with both and predicts one that the scan lacks.
        [0.25, 0.0, 0.0, 0.25, 0.0, 0.5, 0.0, 0.0],
    ];

    fn normal(y: [f64; 8]) -> Normal {
        let mut normal = Normal::new(3, 8);
        for i in 0..3 {
            for j in 0..3 {
                normal.gram[i][j] = COLUMNS[i].iter().zip(COLUMNS[j]).map(|(a, b)| a * b).sum();
            }
            normal.correlation[i] = COLUMNS[i].iter().zip(y).map(|(a, b)| a * b).sum();
        }
        normal.y_squared = y.iter().map(|v| v * v).sum();
        normal
    }

    #[test]
    fn a_mixture_of_two_leaves_nothing_for_the_lookalike() {
        let y = std::array::from_fn(|row| 0.7 * COLUMNS[0][row] + 0.3 * COLUMNS[1][row]);
        let beta = normal(y).fit();
        assert!((beta[0] - 0.7).abs() < 1e-4, "{beta:?}");
        assert!((beta[1] - 0.3).abs() < 1e-4, "{beta:?}");
        assert_eq!(beta[2], 0.0, "{beta:?}");
    }

    #[test]
    fn an_empty_scan_gives_zeros() {
        assert_eq!(normal([0.0; 8]).fit(), [0.0; MAX_COLUMNS]);
    }
}
