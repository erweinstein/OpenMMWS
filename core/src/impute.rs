//! Multiple imputation of missing values (MMWS's "Impute" step), and the MMWS analysis repeated
//! on each completed data set, pooled by Rubin's rules. The same method as `mmwsteps`'
//! `mmws_impute()`: a multivariate normal model for the outcome, the treatment and the
//! covariates, estimated by EM; each imputation draws the mean and covariance from their
//! approximate posterior (inverse Wishart, then normal) and the missing values from their
//! conditional normal distribution (data augmentation; Schafer, 1997). Imputed values are not
//! rounded, as in MMWS. Cases missing the outcome or the treatment are dropped first.

use crate::dist::p_t2;
use crate::la::inverse_spd;
use crate::{Estimand, Estimate, Mmws, SupportMethod};

/// A small, fast generator (xoshiro256++ seeded through splitmix64), with normal, gamma and
/// chi-square draws. Reproducible from its seed on every platform.
pub struct Rng {
    s: [u64; 4],
    spare: Option<f64>,
}

impl Rng {
    pub fn new(seed: u64) -> Rng {
        let mut x = seed;
        let mut next = || {
            x = x.wrapping_add(0x9E3779B97F4A7C15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
            z ^ (z >> 31)
        };
        Rng { s: [next(), next(), next(), next()], spare: None }
    }
    fn next_u64(&mut self) -> u64 {
        let s = &mut self.s;
        let r = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        r
    }
    /// uniform on (0, 1)
    pub fn unif(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    /// standard normal (Marsaglia's polar method)
    pub fn norm(&mut self) -> f64 {
        if let Some(v) = self.spare.take() {
            return v;
        }
        loop {
            let (u, v) = (2.0 * self.unif() - 1.0, 2.0 * self.unif() - 1.0);
            let s = u * u + v * v;
            if s > 0.0 && s < 1.0 {
                let f = (-2.0 * s.ln() / s).sqrt();
                self.spare = Some(v * f);
                return u * f;
            }
        }
    }
    /// Gamma(shape, 1) (Marsaglia & Tsang, 2000)
    pub fn gamma(&mut self, a: f64) -> f64 {
        if a < 1.0 {
            return self.gamma(a + 1.0) * self.unif().powf(1.0 / a);
        }
        let d = a - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.norm();
            let v = (1.0 + c * x).powi(3);
            if v <= 0.0 {
                continue;
            }
            let u = self.unif();
            if u.ln() < 0.5 * x * x + d - d * v + d * v.ln() {
                return d * v;
            }
        }
    }
    pub fn chisq(&mut self, df: f64) -> f64 {
        2.0 * self.gamma(df / 2.0)
    }
}

/// lower Cholesky factor of a column-major p x p matrix (None if not positive definite)
fn chol(a: &[f64], n: usize) -> Option<Vec<f64>> {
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
    Some(l)
}

fn sub(a: &[f64], n: usize, rows: &[usize], cols: &[usize]) -> Vec<f64> {
    let mut o = vec![0.0; rows.len() * cols.len()];
    for (c, &j) in cols.iter().enumerate() {
        for (r, &i) in rows.iter().enumerate() {
            o[r + c * rows.len()] = a[i + j * n];
        }
    }
    o
}

/// (r x k) times (k x c), column-major
fn mul(a: &[f64], b: &[f64], r: usize, k: usize, c: usize) -> Vec<f64> {
    let mut o = vec![0.0; r * c];
    for j in 0..c {
        for t in 0..k {
            let bv = b[t + j * k];
            if bv != 0.0 {
                for i in 0..r {
                    o[i + j * r] += a[i + t * r] * bv;
                }
            }
        }
    }
    o
}

/// the regression of the missing on the observed variables: B = S_mo S_oo^-1 and the
/// conditional covariance S_mm - B S_om
fn conditional(s: &[f64], p: usize, m: &[usize], o: &[usize]) -> Result<(Vec<f64>, Vec<f64>), String> {
    let soo = sub(s, p, o, o);
    let inv = inverse_spd(&soo, o.len()).ok_or("the imputation model's covariance matrix isn't positive definite")?;
    let smo = sub(s, p, m, o);
    let b = mul(&smo, &inv, m.len(), o.len(), o.len());
    let som = sub(s, p, o, m);
    let bs = mul(&b, &som, m.len(), o.len(), m.len());
    let smm = sub(s, p, m, m);
    let cm: Vec<f64> = smm.iter().zip(&bs).map(|(a, b)| a - b).collect();
    Ok((b, cm))
}

/// EM estimates of a multivariate normal's mean and covariance from data with missing values
/// (NaN). `y` holds the p variables as columns. Returns (mean, covariance column-major,
/// iterations). Starts at the observed means and the pairwise-complete covariances, and stops
/// when no estimate changes by more than `tol` (as `mmwsteps`).
pub fn em_mvn(y: &[Vec<f64>], maxit: usize, tol: f64) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
    let p = y.len();
    let n = y.first().map(|c| c.len()).unwrap_or(0);
    let mut mu: Vec<f64> = y.iter().map(|c| {
        let v: Vec<f64> = c.iter().copied().filter(|x| !x.is_nan()).collect();
        v.iter().sum::<f64>() / v.len() as f64
    }).collect();
    let mut s = vec![0.0; p * p];
    for a in 0..p {
        for b in 0..=a {
            let rows: Vec<usize> = (0..n).filter(|&i| !y[a][i].is_nan() && !y[b][i].is_nan()).collect();
            let k = rows.len() as f64;
            let v = if k > 1.0 {
                let (ma, mb) = (rows.iter().map(|&i| y[a][i]).sum::<f64>() / k, rows.iter().map(|&i| y[b][i]).sum::<f64>() / k);
                rows.iter().map(|&i| (y[a][i] - ma) * (y[b][i] - mb)).sum::<f64>() / (k - 1.0)
            } else {
                0.0
            };
            let v = if v.is_finite() { v } else { 0.0 };
            s[a + b * p] = v;
            s[b + a * p] = v;
        }
        s[a + a * p] = s[a + a * p].max(1e-8);
    }
    // the missing-data patterns
    let mut pats: Vec<(Vec<bool>, Vec<usize>)> = Vec::new();
    for i in 0..n {
        let m: Vec<bool> = (0..p).map(|j| y[j][i].is_nan()).collect();
        match pats.iter_mut().find(|(q, _)| *q == m) {
            Some(g) => g.1.push(i),
            None => pats.push((m, vec![i])),
        }
    }
    let mut it = 0;
    while it < maxit {
        it += 1;
        let mut t1 = vec![0.0; p];
        let mut t2 = vec![0.0; p * p];
        for (miss, rows) in &pats {
            let m: Vec<usize> = (0..p).filter(|&j| miss[j]).collect();
            let o: Vec<usize> = (0..p).filter(|&j| !miss[j]).collect();
            let (b, cm) = if m.is_empty() || o.is_empty() { (vec![], vec![]) } else { conditional(&s, p, &m, &o)? };
            let mut yh = vec![0.0; p];
            for &i in rows {
                for &j in &o {
                    yh[j] = y[j][i];
                }
                for (r, &j) in m.iter().enumerate() {
                    yh[j] = if o.is_empty() { mu[j] } else { mu[j] + o.iter().enumerate().map(|(c, &k)| b[r + c * m.len()] * (y[k][i] - mu[k])).sum::<f64>() };
                }
                for a in 0..p {
                    t1[a] += yh[a];
                    for c in 0..p {
                        t2[a + c * p] += yh[a] * yh[c];
                    }
                }
            }
            if !m.is_empty() {
                let cmm = if o.is_empty() { sub(&s, p, &m, &m) } else { cm };
                for (r, &a) in m.iter().enumerate() {
                    for (c, &bb) in m.iter().enumerate() {
                        t2[a + bb * p] += rows.len() as f64 * cmm[r + c * m.len()];
                    }
                }
            }
        }
        let mun: Vec<f64> = t1.iter().map(|v| v / n as f64).collect();
        let mut sn = vec![0.0; p * p];
        for a in 0..p {
            for c in 0..p {
                sn[a + c * p] = t2[a + c * p] / n as f64 - mun[a] * mun[c];
            }
        }
        let ch = mun.iter().zip(&mu).map(|(a, b)| (a - b).abs()).chain(sn.iter().zip(&s).map(|(a, b)| (a - b).abs())).fold(0.0, f64::max);
        mu = mun;
        s = sn;
        if ch < tol {
            break;
        }
    }
    Ok((mu, s, it))
}

/// One completed data set: the parameters drawn from their approximate posterior
/// (S ~ inverse Wishart(n - 1, n S), mu | S ~ N(mu, S / n)), then each case's missing values
/// from their conditional normal distribution.
pub fn impute_once(y: &[Vec<f64>], mu: &[f64], s: &[f64], rng: &mut Rng) -> Result<Vec<Vec<f64>>, String> {
    let p = y.len();
    let n = y.first().map(|c| c.len()).unwrap_or(0);
    let nf = n as f64;
    // W ~ Wishart(n - 1, (n S)^-1) by Bartlett's decomposition; Sd = W^-1
    let ns: Vec<f64> = s.iter().map(|v| v * nf).collect();
    let scale = inverse_spd(&ns, p).ok_or("the imputation model's covariance matrix isn't positive definite")?;
    let l = chol(&scale, p).ok_or("the imputation model's covariance matrix isn't positive definite")?;
    let mut a = vec![0.0; p * p];
    for i in 0..p {
        a[i + i * p] = rng.chisq(nf - 1.0 - i as f64).sqrt();
        for j in 0..i {
            a[i + j * p] = rng.norm();
        }
    }
    let la = mul(&l, &a, p, p, p);
    let mut w = vec![0.0; p * p];
    for r in 0..p {
        for c in 0..p {
            w[r + c * p] = (0..p).map(|k| la[r + k * p] * la[c + k * p]).sum();
        }
    }
    let sd = inverse_spd(&w, p).ok_or("a drawn covariance matrix isn't positive definite")?;
    let ln = chol(&sd.iter().map(|v| v / nf).collect::<Vec<_>>(), p).ok_or("a drawn covariance matrix isn't positive definite")?;
    let z: Vec<f64> = (0..p).map(|_| rng.norm()).collect();
    let mud: Vec<f64> = (0..p).map(|r| mu[r] + (0..=r).map(|k| ln[r + k * p] * z[k]).sum::<f64>()).collect();
    let mut out: Vec<Vec<f64>> = y.to_vec();
    for i in 0..n {
        let m: Vec<usize> = (0..p).filter(|&j| y[j][i].is_nan()).collect();
        if m.is_empty() {
            continue;
        }
        let o: Vec<usize> = (0..p).filter(|&j| !y[j][i].is_nan()).collect();
        let (cmean, cov): (Vec<f64>, Vec<f64>) = if o.is_empty() {
            (mud.clone(), sd.clone())
        } else {
            let (b, cm) = conditional(&sd, p, &m, &o)?;
            ((0..m.len()).map(|r| mud[m[r]] + o.iter().enumerate().map(|(c, &k)| b[r + c * m.len()] * (y[k][i] - mud[k])).sum::<f64>()).collect(), cm)
        };
        let k = m.len();
        let mut cj = cov.clone();
        for d in 0..k {
            cj[d + d * k] += 1e-12;
        }
        let lc = chol(&cj, k).ok_or("a conditional covariance matrix isn't positive definite")?;
        let e: Vec<f64> = (0..k).map(|_| rng.norm()).collect();
        for r in 0..k {
            out[m[r]][i] = cmean[r] + (0..=r).map(|t| lc[r + t * k] * e[t]).sum::<f64>();
        }
    }
    Ok(out)
}

/// The steps of an MMWS analysis, as run on each completed data set.
#[derive(Clone, Debug)]
pub struct Steps {
    /// covariates in the propensity model (indices); empty means all
    pub propensity: Vec<usize>,
    pub mmws_propensity: bool,
    pub support: SupportMethod,
    pub strata: usize,
    pub estimand: Estimand,
    /// covariates for covariance adjustment in the outcome model
    pub adjust: Vec<usize>,
    pub compat: bool,
}

pub fn run_steps(y: &[f64], z: &[f64], names: &[String], covs: Vec<Vec<f64>>, st: &Steps) -> Result<Estimate, String> {
    let mut m = Mmws::new(y, z, names.to_vec(), covs)?;
    let pc: Vec<usize> = if st.propensity.is_empty() { (0..names.len()).collect() } else { st.propensity.clone() };
    m.propensity(&pc, st.mmws_propensity)?;
    m.common_support(st.support.clone(), st.compat)?;
    m.stratify(st.strata, None)?;
    m.weights(st.estimand, true)?;
    m.estimate(&st.adjust, st.compat)
}

/// Rubin's rules for one coefficient: (estimate, SE, t, d.f., p, fraction of missing information)
pub fn rubin(est: &[f64], se: &[f64]) -> [f64; 6] {
    let m = est.len() as f64;
    let q = est.iter().sum::<f64>() / m;
    let u = se.iter().map(|s| s * s).sum::<f64>() / m;
    let b = est.iter().map(|e| (e - q).powi(2)).sum::<f64>() / (m - 1.0);
    let t = u + (1.0 + 1.0 / m) * b;
    let r = (1.0 + 1.0 / m) * b / u;
    let df = (m - 1.0) * (1.0 + 1.0 / r).powi(2);
    let tv = q / t.sqrt();
    [q, t.sqrt(), tv, df, p_t2(tv, df), (r + 2.0 / (df + 3.0)) / (r + 1.0)]
}

pub struct MiResult {
    pub names: Vec<String>,
    /// pooled rows with the model-based and with the robust SEs: [estimate, SE, t, df, p, FMI]
    pub model_based: Vec<[f64; 6]>,
    pub robust: Vec<[f64; 6]>,
    /// each imputation's estimates
    pub estimates: Vec<Vec<f64>>,
    /// missing values imputed, by variable (outcome, treatment, covariates)
    pub missing: Vec<(String, usize)>,
    pub em_iterations: usize,
    pub dropped: usize,
    pub completed: Vec<Vec<Vec<f64>>>,
}

/// Impute `m` times (seeded), run the steps on each completed data set, pool by Rubin's rules.
pub fn mmws_impute(y: &[f64], z: &[f64], names: &[String], covs: &[Vec<f64>], m: usize, st: &Steps, seed: u64) -> Result<MiResult, String> {
    if m < 2 {
        return Err("multiple imputation needs at least 2 imputations".into());
    }
    let keep: Vec<usize> = (0..y.len()).filter(|&i| !y[i].is_nan() && !z[i].is_nan()).collect();
    let pick = |v: &[f64]| -> Vec<f64> { keep.iter().map(|&i| v[i]).collect() };
    let mut cols = vec![pick(y), pick(z)];
    cols.extend(covs.iter().map(|c| pick(c)));
    let mut vn = vec!["outcome".to_string(), "treatment".to_string()];
    vn.extend(names.iter().cloned());
    let missing: Vec<(String, usize)> = cols.iter().zip(&vn).map(|(c, n)| (n.clone(), c.iter().filter(|v| v.is_nan()).count())).filter(|x| x.1 > 0).collect();
    let (mu, s, iters) = em_mvn(&cols, 1000, 1e-8)?;
    let mut rng = Rng::new(seed);
    let mut ests = Vec::new();
    let mut ses = Vec::new();
    let mut sers = Vec::new();
    let mut comp = Vec::new();
    let mut enames = Vec::new();
    for _ in 0..m {
        let c = impute_once(&cols, &mu, &s, &mut rng)?;
        let e = run_steps(&c[0], &c[1], names, c[2..].to_vec(), st)?;
        enames = e.names.clone();
        ests.push(e.coef.clone());
        ses.push(e.se.clone());
        sers.push(e.se_robust.clone());
        comp.push(c);
    }
    let k = enames.len();
    let col = |v: &Vec<Vec<f64>>, j: usize| -> Vec<f64> { v.iter().map(|r| r[j]).collect() };
    let model_based = (0..k).map(|j| rubin(&col(&ests, j), &col(&ses, j))).collect();
    let robust = (0..k).map(|j| rubin(&col(&ests, j), &col(&sers, j))).collect();
    Ok(MiResult { names: enames, model_based, robust, estimates: ests, missing, em_iterations: iters, dropped: y.len() - keep.len(), completed: comp })
}

/// Multiple imputation with a multivalued treatment, as `mmwsteps::mmws_multi_impute`: the
/// outcome, indicators of the treatment's categories (after the first) and the covariates are
/// modelled as multivariate normal; the missing outcome and covariate values are imputed `m`
/// times, `multi::mmws_multi` runs on each completed data set, and each coefficient is pooled by
/// Rubin's rules. Cases missing the outcome or the treatment are set aside.
#[allow(clippy::too_many_arguments)]
pub fn mmws_multi_impute(y: &[f64], t: &[f64], names: &[String], covs: &[Vec<f64>], m: usize, k: usize, support: crate::multi::MultiSupport, adjust: &[usize], seed: u64) -> Result<MiResult, String> {
    if m < 2 {
        return Err("multiple imputation needs at least 2 imputations".into());
    }
    let keep: Vec<usize> = (0..y.len()).filter(|&i| !y[i].is_nan() && !t[i].is_nan()).collect();
    let pick = |v: &[f64]| -> Vec<f64> { keep.iter().map(|&i| v[i]).collect() };
    let tk = pick(t);
    let mut levels = tk.clone();
    levels.sort_by(|a, b| a.partial_cmp(b).unwrap());
    levels.dedup();
    if levels.len() < 3 {
        return Err(format!("the treatment has {} categories; use mmws_impute for two", levels.len()));
    }
    let mut cols = vec![pick(y)];
    for l in &levels[1..] {
        cols.push(tk.iter().map(|v| if v == l { 1.0 } else { 0.0 }).collect());
    }
    let nd = levels.len() - 1;
    cols.extend(covs.iter().map(|c| pick(c)));
    let mut vn = vec!["outcome".to_string()];
    vn.extend(levels[1..].iter().map(|l| format!("treatment={}", crate::multi::fmt_level(*l))));
    vn.extend(names.iter().cloned());
    let missing: Vec<(String, usize)> = cols.iter().zip(&vn).map(|(c, n)| (n.clone(), c.iter().filter(|v| v.is_nan()).count())).filter(|x| x.1 > 0).collect();
    let (mu, s, iters) = em_mvn(&cols, 1000, 1e-8)?;
    let mut rng = Rng::new(seed);
    let (mut ests, mut ses, mut sers, mut comp) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut enames = Vec::new();
    for _ in 0..m {
        let c = impute_once(&cols, &mu, &s, &mut rng)?;
        let cv: Vec<Vec<f64>> = c[1 + nd..].to_vec();
        let r = crate::multi::mmws_multi(&c[0], &tk, names, &cv, k, support, adjust)?;
        let e = r.estimate;
        enames = e.names.clone();
        ests.push(e.coef.clone());
        ses.push(e.se.clone());
        sers.push(e.se_robust.clone());
        comp.push(c);
    }
    let kk = enames.len();
    let col = |v: &Vec<Vec<f64>>, j: usize| -> Vec<f64> { v.iter().map(|r| r[j]).collect() };
    let model_based = (0..kk).map(|j| rubin(&col(&ests, j), &col(&ses, j))).collect();
    let robust = (0..kk).map(|j| rubin(&col(&ests, j), &col(&sers, j))).collect();
    Ok(MiResult { names: enames, model_based, robust, estimates: ests, missing, em_iterations: iters, dropped: y.len() - keep.len(), completed: comp })
}
