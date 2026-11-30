//! Small dense linear algebra (column-major p x p matrices).

/// Inverse of a symmetric positive-definite matrix by Cholesky; None if not positive definite.
pub fn inverse_spd(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let mut s = a[j + j * n];
        for k in 0..j {
            s -= l[j + k * n] * l[j + k * n];
        }
        if !(s > 0.0) {
            return None;
        }
        let d = s.sqrt();
        l[j + j * n] = d;
        for i in (j + 1)..n {
            let mut s = a[i + j * n];
            for k in 0..j {
                s -= l[i + k * n] * l[j + k * n];
            }
            l[i + j * n] = s / d;
        }
    }
    let mut inv = vec![0.0; n * n];
    for c in 0..n {
        let mut e = vec![0.0; n];
        e[c] = 1.0;
        for i in 0..n {
            let mut s = e[i];
            for k in 0..i {
                s -= l[i + k * n] * e[k];
            }
            e[i] = s / l[i + i * n];
        }
        for i in (0..n).rev() {
            let mut s = e[i];
            for k in (i + 1)..n {
                s -= l[k + i * n] * e[k];
            }
            e[i] = s / l[i + i * n];
        }
        for r in 0..n {
            inv[r + c * n] = e[r];
        }
    }
    Some(inv)
}

pub fn matvec(a: &[f64], x: &[f64], n: usize) -> Vec<f64> {
    (0..n).map(|r| (0..n).map(|c| a[r + c * n] * x[c]).sum()).collect()
}

/// A M A for symmetric A
pub fn sandwich(a: &[f64], m: &[f64], n: usize) -> Vec<f64> {
    let mut am = vec![0.0; n * n];
    for r in 0..n {
        for c in 0..n {
            am[r + c * n] = (0..n).map(|k| a[r + k * n] * m[k + c * n]).sum();
        }
    }
    let mut out = vec![0.0; n * n];
    for r in 0..n {
        for c in 0..n {
            out[r + c * n] = (0..n).map(|k| am[r + k * n] * a[k + c * n]).sum();
        }
    }
    out
}
