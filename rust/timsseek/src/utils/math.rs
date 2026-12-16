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
    use super::solve_gauss;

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
