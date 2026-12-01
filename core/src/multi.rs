//! MMWS for a multivalued treatment (Hong, 2012), as `mmwsteps::mmws_multi` does it.
//!
//! A multinomial logistic regression gives each case a propensity score for every treatment
//! category. For each category z the cases are stratified on the logit of their score for z
//! (blocks of ceiling(n/k), as MMWS forms them), and a case that received z gets the weight
//! n_s Pr(Z = z) / n_zs from its stratum on that score. Each weighted group then has the
//! composition of the whole sample.
//!
//! Hong, G. (2012). Marginal mean weighting through stratification: A generalized method for
//! evaluating multivalued and multiple treatments with nonexperimental data. Psychological
//! Methods, 17(1), 44-60. https://doi.org/10.1037/a0024918

use crate::dist::{p_f, p_norm2, p_t2};
use crate::{la, mean, rank_first, sd, wls, Estimate};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MultiSupport {
    Full,
    /// keep the cases whose score for each category lies within every group's range of it
    Overlap,
}

/// One row of the multinomial propensity model.
#[derive(Clone, Debug)]
pub struct MultiCoef {
    pub category: f64,
    pub name: String,
    pub estimate: f64,
    pub se: f64,
    pub z: f64,
    pub p: f64,
}

#[derive(Clone, Debug)]
pub struct CategoryBalance {
    pub category: f64,
    pub f: f64,
    pub df: (usize, usize),
    pub p: f64,
}

/// A covariate after weighting: its mean and SD in the analysis sample, the largest distance of a
/// group's mean from the sample mean (in SDs) before and after weighting, and the weighted means.
#[derive(Clone, Debug)]
pub struct MultiCovBalance {
    pub name: String,
    pub mean: f64,
    pub sd: f64,
    pub max_before: f64,
    pub max_after: f64,
    pub weighted: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct MultiResult {
    /// the input rows used (cases with every variable observed); the per-case vectors below
    /// (score, keep, strata, weights) follow these rows
    pub rows: Vec<usize>,
    pub levels: Vec<f64>,
    pub propensity: Vec<MultiCoef>,
    pub iterations: usize,
    pub loglik: f64,
    /// logit of each case's score for each category: score[j][i]
    pub score: Vec<Vec<f64>>,
    pub keep: Vec<bool>,
    /// for overlap: (lower, upper) of each category's score
    pub bounds: Option<Vec<(f64, f64)>>,
    pub k: usize,
    /// stratum (1-based) of each case on each category's score: strata[j][i]
    pub strata: Vec<Vec<Option<usize>>>,
    pub weights: Vec<f64>,
    /// for each category, each stratum's (n, n_z, weight)
    pub weight_table: Vec<Vec<(usize, usize, f64)>>,
    pub balance: Vec<CategoryBalance>,
    /// strata that hold nobody who received their category
    pub empty_cells: usize,
    pub covariate_balance: Vec<MultiCovBalance>,
    pub estimate: Estimate,
}

/// Multinomial logit by Newton-Raphson. `z` holds category indices 0..K (0 is the reference) and
/// `x` the columns of the design (with the intercept). Returns (coefficients b[j][r] for
/// categories 1..K, their covariance (blocks by category), probabilities p[i][j], iterations, log-likelihood).
#[allow(clippy::type_complexity)]
pub fn multinom(x: &[Vec<f64>], z: &[usize], kk: usize) -> Result<(Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>, usize, f64), String> {
    let (p, n, j) = (x.len(), z.len(), kk - 1);
    let q = p * j;
    let mut b = vec![vec![0.0; p]; j];
    let probs = |b: &[Vec<f64>]| -> Vec<Vec<f64>> {
        (0..n)
            .map(|i| {
                let e: Vec<f64> = b.iter().map(|bj| (0..p).map(|r| x[r][i] * bj[r]).sum::<f64>().exp()).collect();
                let s = 1.0 + e.iter().sum::<f64>();
                std::iter::once(1.0 / s).chain(e.iter().map(|v| v / s)).collect()
            })
            .collect()
    };
    let hess = |pr: &[Vec<f64>]| -> Vec<f64> {
        let mut h = vec![0.0; q * q];
        for i in 0..n {
            for a in 0..j {
                for c in 0..j {
                    let w = pr[i][a + 1] * (if a == c { 1.0 } else { 0.0 } - pr[i][c + 1]);
                    for r in 0..p {
                        for s in 0..p {
                            h[(a * p + r) + (c * p + s) * q] += w * x[r][i] * x[s][i];
                        }
                    }
                }
            }
        }
        h
    };
    let loglik = |pr: &[Vec<f64>]| -> f64 { (0..n).map(|i| pr[i][z[i]].ln()).sum() };
    let mut pr = probs(&b);
    let (mut ll_old, mut ll, mut it) = (f64::NEG_INFINITY, 0.0, 0);
    while it < 100 {
        it += 1;
        let mut g = vec![0.0; q];
        for i in 0..n {
            for a in 0..j {
                let r_ = (if z[i] == a + 1 { 1.0 } else { 0.0 }) - pr[i][a + 1];
                for r in 0..p {
                    g[a * p + r] += x[r][i] * r_;
                }
            }
        }
        let hi = la::inverse_spd(&hess(&pr), q).ok_or("the propensity model's information matrix is singular")?;
        let step = la::matvec(&hi, &g, q);
        for a in 0..j {
            for r in 0..p {
                b[a][r] += step[a * p + r];
            }
        }
        pr = probs(&b);
        ll = loglik(&pr);
        if (ll - ll_old).abs() <= 1e-10 * (ll.abs() + 1e-10) {
            break;
        }
        ll_old = ll;
    }
    let v = la::inverse_spd(&hess(&pr), q).ok_or("the propensity model's information matrix is singular")?;
    Ok((b, v, pr, it, ll))
}

/// Runs the steps: propensity model, support, strata and weights for each category, balance,
/// and the outcome model (WLS on indicators of categories 2..K, optionally with covariates).
pub fn mmws_multi(y: &[f64], t: &[f64], names: &[String], covs: &[Vec<f64>], k: usize, support: MultiSupport, adjust: &[usize]) -> Result<MultiResult, String> {
    let all = (0..y.len()).filter(|&i| !y[i].is_nan() && !t[i].is_nan() && covs.iter().all(|c| !c[i].is_nan()));
    let rows: Vec<usize> = all.collect();
    let pick = |v: &[f64]| -> Vec<f64> { rows.iter().map(|&i| v[i]).collect() };
    let (y, t) = (pick(y), pick(t));
    let covs: Vec<Vec<f64>> = covs.iter().map(|c| pick(c)).collect();
    let n_all = y.len();
    let mut levels: Vec<f64> = t.clone();
    levels.sort_by(|a, b| a.partial_cmp(b).unwrap());
    levels.dedup();
    let kk = levels.len();
    if kk < 3 {
        return Err(format!("the treatment has {kk} categories; use the binary steps for two"));
    }
    if k < 1 {
        return Err("the number of strata must be at least 1".into());
    }
    let z: Vec<usize> = t.iter().map(|v| levels.iter().position(|l| l == v).unwrap()).collect();
    let mut x = vec![vec![1.0; n_all]];
    x.extend(covs.iter().cloned());
    let p = x.len();
    let (b, v, pr, iterations, loglik) = multinom(&x, &z, kk)?;
    let mut cn = vec!["Intercept".to_string()];
    cn.extend(names.iter().cloned());
    let q = p * (kk - 1);
    let propensity = (1..kk)
        .flat_map(|a| {
            let (cn, b, v, levels) = (&cn, &b, &v, &levels);
            (0..p).map(move |r| {
                let idx = (a - 1) * p + r;
                let (est, se) = (b[a - 1][r], v[idx + idx * q].sqrt());
                MultiCoef { category: levels[a], name: cn[r].clone(), estimate: est, se, z: est / se, p: p_norm2(est / se) }
            })
        })
        .collect();
    let score: Vec<Vec<f64>> = (0..kk).map(|j| pr.iter().map(|r| (r[j] / (1.0 - r[j])).ln()).collect()).collect();
    let mut keep = vec![true; n_all];
    let bounds = match support {
        MultiSupport::Full => None,
        MultiSupport::Overlap => {
            let bd: Vec<(f64, f64)> = score
                .iter()
                .map(|s| {
                    let ext = |g: usize, f: fn(f64, f64) -> f64, init: f64| (0..n_all).filter(|&i| z[i] == g).map(|i| s[i]).fold(init, f);
                    let lo = (0..kk).map(|g| ext(g, f64::min, f64::INFINITY)).fold(f64::NEG_INFINITY, f64::max);
                    let hi = (0..kk).map(|g| ext(g, f64::max, f64::NEG_INFINITY)).fold(f64::INFINITY, f64::min);
                    (lo, hi)
                })
                .collect();
            for (i, kp) in keep.iter_mut().enumerate() {
                *kp = score.iter().zip(&bd).all(|(s, (lo, hi))| s[i] >= *lo && s[i] <= *hi);
            }
            Some(bd)
        }
    };
    let idx: Vec<usize> = (0..n_all).filter(|&i| keep[i]).collect();
    let n = idx.len();
    if n < 2 * k {
        return Err("too few cases in the region of common support for the strata".into());
    }
    let pz: Vec<f64> = (0..kk).map(|g| idx.iter().filter(|&&i| z[i] == g).count() as f64 / n as f64).collect();
    let size = n.div_ceil(k);
    let mut strata = vec![vec![None; n_all]; kk];
    let mut weights = vec![0.0; n_all];
    let mut weight_table = Vec::new();
    let mut balance = Vec::new();
    let mut empty_cells = 0;
    for j in 0..kk {
        let r = rank_first(&idx.iter().map(|&i| score[j][i]).collect::<Vec<_>>());
        for (pos, &i) in idx.iter().enumerate() {
            strata[j][i] = Some(r[pos] / size + 1);
        }
        let mut ns = vec![0usize; k + 1];
        let mut nzs = vec![0usize; k + 1];
        for &i in &idx {
            let s = strata[j][i].unwrap();
            ns[s] += 1;
            if z[i] == j {
                nzs[s] += 1;
            }
        }
        for &i in idx.iter().filter(|&&i| z[i] == j) {
            let s = strata[j][i].unwrap();
            weights[i] = ns[s] as f64 * pz[j] / nzs[s] as f64;
        }
        empty_cells += (1..=k).filter(|&s| ns[s] > 0 && nzs[s] == 0).count();
        weight_table.push((1..=k).map(|s| (ns[s], nzs[s], if nzs[s] > 0 { ns[s] as f64 * pz[j] / nzs[s] as f64 } else { f64::NAN })).collect());
        // MMWS's F-test of this category's score: those who received it against the others
        let (mut ssb, mut ssw) = (0.0, 0.0);
        for s in 1..=k {
            let grp = |rec: bool| -> Vec<f64> { idx.iter().filter(|&&i| strata[j][i] == Some(s) && (z[i] == j) == rec).map(|&i| score[j][i]).collect() };
            let (a, c) = (grp(false), grp(true));
            if !a.is_empty() && !c.is_empty() {
                let (na, nc) = (a.len() as f64, c.len() as f64);
                ssb += na * nc / (na + nc) * (mean(&c) - mean(&a)).powi(2);
            }
            for g in [&a, &c] {
                if !g.is_empty() {
                    let m = mean(g);
                    ssw += g.iter().map(|v| (v - m).powi(2)).sum::<f64>();
                }
            }
        }
        let df2 = n as f64 - 2.0 * k as f64;
        let f = (ssb / k as f64) / (ssw / df2);
        balance.push(CategoryBalance { category: levels[j], f, df: (k, df2.max(0.0) as usize), p: p_f(f, k as f64, df2) });
    }
    let covariate_balance = names
        .iter()
        .zip(&covs)
        .map(|(nm, c)| {
            let xv: Vec<f64> = idx.iter().map(|&i| c[i]).collect();
            let (m, s) = (mean(&xv), sd(&xv));
            let zr = &z;
            let grp = |g: usize| -> Vec<usize> { idx.iter().copied().filter(|&i| zr[i] == g).collect() };
            let wm: Vec<f64> = (0..kk).map(|g| { let ig = grp(g); ig.iter().map(|&i| weights[i] * c[i]).sum::<f64>() / ig.iter().map(|&i| weights[i]).sum::<f64>() }).collect();
            let um: Vec<f64> = (0..kk).map(|g| mean(&grp(g).iter().map(|&i| c[i]).collect::<Vec<_>>())).collect();
            let far = |v: &[f64]| v.iter().map(|u| (u - m).abs()).fold(0.0, f64::max) / s;
            MultiCovBalance { name: nm.clone(), mean: m, sd: s, max_before: far(&um), max_after: far(&wm), weighted: wm }
        })
        .collect();
    // the outcome model
    let use_: Vec<usize> = (0..n_all).filter(|&i| weights[i] > 0.0).collect();
    let mut xo = vec![vec![1.0; use_.len()]];
    let mut en = vec!["Intercept".to_string()];
    for (g, l) in levels.iter().enumerate().skip(1) {
        xo.push(use_.iter().map(|&i| if z[i] == g { 1.0 } else { 0.0 }).collect());
        en.push(format!("Treatment={}", fmt_level(*l)));
    }
    for &a in adjust {
        xo.push(use_.iter().map(|&i| covs[a][i]).collect());
        en.push(names[a].clone());
    }
    let yo: Vec<f64> = use_.iter().map(|&i| y[i]).collect();
    let wo: Vec<f64> = use_.iter().map(|&i| weights[i]).collect();
    let (bo, vm, vr, _) = wls(&xo, &yo, &wo, 0.0)?;
    let po = xo.len();
    let df = use_.len() - po;
    let se: Vec<f64> = (0..po).map(|r| vm[r + r * po].sqrt()).collect();
    let ser: Vec<f64> = (0..po).map(|r| vr[r + r * po].sqrt()).collect();
    let tt: Vec<f64> = (0..po).map(|r| bo[r] / se[r]).collect();
    let tr: Vec<f64> = (0..po).map(|r| bo[r] / ser[r]).collect();
    let estimate = Estimate {
        names: en,
        p: tt.iter().map(|&v| p_t2(v, df as f64)).collect(),
        p_robust: tr.iter().map(|&v| p_t2(v, df as f64)).collect(),
        coef: bo,
        se,
        t: tt,
        se_robust: ser,
        t_robust: tr,
        n: use_.len(),
        df,
    };
    Ok(MultiResult {
        rows,
        levels,
        propensity,
        iterations,
        loglik,
        score,
        keep,
        bounds,
        k,
        strata,
        weights,
        weight_table,
        balance,
        empty_cells,
        covariate_balance,
        estimate,
    })
}

/// A category's label: whole numbers without decimals.
pub fn fmt_level(v: f64) -> String {
    if v == v.round() && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        format!("{v}")
    }
}
