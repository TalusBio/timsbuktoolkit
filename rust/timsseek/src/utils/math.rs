/// Stirling's approximation for log factorial
// Code shamelessly stolen from
// https://github.com/lazear/sage/blob/445f5ab156c24f5c8f21098717692077e3b1d1ee/crates/sage/src/scoring.rs#L149C1-L157C2
//
pub fn lnfact(n: u16) -> f64 {
    if n == 0 {
        1.0
    } else {
        let n = n as f64;
        n * n.ln() - n + 0.5 * n.ln() + 0.5 * (std::f64::consts::PI * 2.0 * n).ln()
    }
}

pub fn lnfact_f64(n: f64) -> f64 {
    if n < 1.0 {
        0.0
    } else {
        n * n.ln() - n + 0.5 * n.ln() + 0.5 * (std::f64::consts::PI * 2.0 * n).ln()
    }
}

pub fn lnfact_f32(n: f32) -> f32 {
    if n < 1.0 {
        0.0
    } else {
        n * n.ln() - n + 0.5 * n.ln() + 0.5 * (std::f32::consts::PI * 2.0 * n).ln()
    }
}

/// Logarigthmic mean of a slice of values.
pub fn lnmean(vals: &[f64]) -> f64 {
    let mut sum = 0.0;
    for val in vals {
        sum += val.ln();
    }
    (sum / vals.len() as f64).exp()
}

/// Sums of a weighted least-squares fit of `N` coefficients.
///
/// The rows of `gram` are separate arrays because LLVM 23 miscompiles these sums
/// on Apple Silicon when they go into one flat `Vec`
/// (<https://github.com/llvm/llvm-project/issues/237380>).
pub(crate) struct NormalEquations<const N: usize> {
    gram: [[f64; N]; N],
    rhs: [f64; N],
}

impl<const N: usize> NormalEquations<N> {
    pub(crate) fn new() -> Self {
        Self {
            gram: [[0.; N]; N],
            rhs: [0.; N],
        }
    }

    pub(crate) fn add(&mut self, inputs: &[f64; N], measured: f64, weight: f64) {
        for i in 0..N {
            self.rhs[i] += weight * inputs[i] * measured;
            for j in 0..N {
                self.gram[i][j] += weight * inputs[i] * inputs[j];
            }
        }
    }

    /// The coefficients, or `None` if the rows do not determine them.
    pub(crate) fn solve(self) -> Option<[f64; N]> {
        solve_gauss(self.gram.concat(), self.rhs.to_vec(), N)?
            .try_into()
            .ok()
    }
}

/// Solve `A x = b` for a row-major `n x n` matrix `A` via Gaussian elimination
/// with partial pivoting. Returns `None` if `A` is singular. `A` and `b` are
/// consumed (used as scratch).
pub(crate) fn solve_gauss(mut a: Vec<f64>, mut b: Vec<f64>, n: usize) -> Option<Vec<f64>> {
    for col in 0..n {
        // Partial pivot: largest magnitude in this column at/below the diagonal.
        let mut pivot = col;
        let mut best = a[col * n + col].abs();
        for r in (col + 1)..n {
            let v = a[r * n + col].abs();
            if v > best {
                best = v;
                pivot = r;
            }
        }
        if best < 1e-12 {
            return None;
        }
        if pivot != col {
            for k in 0..n {
                a.swap(col * n + k, pivot * n + k);
            }
            b.swap(col, pivot);
        }
        // Eliminate below.
        let diag = a[col * n + col];
        for r in (col + 1)..n {
            let factor = a[r * n + col] / diag;
            if factor == 0.0 {
                continue;
            }
            for k in col..n {
                a[r * n + k] -= factor * a[col * n + k];
            }
            b[r] -= factor * b[col];
        }
    }
    // Back-substitution.
    let mut x = vec![0.0f64; n];
    for col in (0..n).rev() {
        let mut acc = b[col];
        for k in (col + 1)..n {
            acc -= a[col * n + k] * x[k];
        }
        x[col] = acc / a[col * n + col];
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::{
        NormalEquations,
        solve_gauss,
    };
    use std::hint::black_box;

    const ROW: [f64; 5] = [1., 2., 3., 4., 5.];

    #[inline(never)]
    fn sums(rows: &[[f64; 5]], weight: f64) -> NormalEquations<5> {
        let mut sums = NormalEquations::new();
        for row in rows {
            sums.add(row, 1., weight);
        }
        sums
    }

    #[test]
    fn normal_equations_sum_the_right_products() {
        let sums = sums(black_box(&[ROW]), black_box(1.));
        assert_eq!(sums.rhs, ROW);
        assert_eq!(sums.gram, ROW.map(|a| ROW.map(|b| a * b)));
    }

    #[cfg(all(
        target_arch = "aarch64",
        target_vendor = "apple",
        not(debug_assertions)
    ))]
    #[inline(never)]
    fn sums_in_flat_vecs(rows: &[[f64; 5]], weight: f64) -> (Vec<f64>, Vec<f64>) {
        let mut gram = vec![0.; 25];
        let mut rhs = vec![0.; 5];
        for row in rows {
            for i in 0..5 {
                rhs[i] += weight * row[i];
                for j in 0..5 {
                    gram[5 * i + j] += weight * row[i] * row[j];
                }
            }
        }
        (gram, rhs)
    }

    /// Fails once the compiler gets the flat version right.
    #[cfg(all(
        target_arch = "aarch64",
        target_vendor = "apple",
        not(debug_assertions)
    ))]
    #[test]
    fn llvm_237380_still_miscompiles_flat_sums() {
        let sums = sums_in_flat_vecs(black_box(&[ROW]), black_box(1.));
        let right = (ROW.map(|a| ROW.map(|b| a * b)).concat(), ROW.to_vec());
        assert_ne!(
            sums, right,
            "LLVM #237380 no longer shows. If the fix is in this Rust, drop the note on \
             `NormalEquations` and turn this into an `assert_eq!`"
        );
    }

    #[test]
    fn solve_gauss_matches_hand_solved_2x2() {
        // [2 1; 1 3] x = [3; 5]  =>  x = [0.8; 1.4] (det 5).
        let a = vec![2.0, 1.0, 1.0, 3.0];
        let b = vec![3.0, 5.0];
        let x = solve_gauss(a, b, 2).unwrap();
        assert!((x[0] - 0.8).abs() < 1e-9, "{x:?}");
        assert!((x[1] - 1.4).abs() < 1e-9, "{x:?}");
    }

    #[test]
    fn singular_returns_none() {
        let a = vec![1.0, 2.0, 2.0, 4.0];
        let b = vec![1.0, 2.0];
        assert!(solve_gauss(a, b, 2).is_none());
    }
}
