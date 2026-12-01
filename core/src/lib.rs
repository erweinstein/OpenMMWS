//! OpenMMWS core: marginal mean weighting through stratification (Hong, 2010) step by step, as
//! the MMWS program does it, with MMWS 2.4's own conventions available as a compatibility mode
//! (`compat`). The steps mirror the R package mmwsteps: data, propensity model, common support,
//! strata, balance by stratum, weights, balance after weighting, the effect estimate and the
//! sensitivity analysis.

pub mod dist;
pub mod la;
pub mod data;
pub mod check;
pub mod describe;
pub mod io;
pub mod impute;
pub mod multi;

use dist::{p_chisq, p_f, p_norm2, p_norm_as, p_t2, qnorm};

/// The analysis sample and the roles of its variables.
#[derive(Clone, Debug)]
pub struct Mmws {
    pub outcome: Vec<f64>,
    pub treatment: Vec<f64>,
    pub covariate_names: Vec<String>,
    /// covariates, one vector per covariate
    pub covariates: Vec<Vec<f64>>,
    /// cases set aside because of missing values
    pub n_missing: usize,
    pub score: Option<Vec<f64>>,
    pub propensity: Option<Propensity>,
    pub support: Option<Support>,
    pub strata: Option<Strata>,
    pub weights: Option<Weights>,
}

#[derive(Clone, Debug)]
pub struct Coef {
    pub name: String,
    pub estimate: f64,
    pub se: f64,
    pub stat: f64,
    pub p: f64,
}

#[derive(Clone, Debug)]
pub struct Propensity {
    pub table: Vec<Coef>,
    pub converged: bool,
    pub iterations: usize,
    pub mmws_algorithm: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SupportMethod {
    Full,
    Overlap,
    Caliper(f64),
}

#[derive(Clone, Debug)]
pub struct Support {
    pub method: SupportMethod,
    pub keep: Vec<bool>,
    pub lower: f64,
    pub upper: f64,
}

#[derive(Clone, Debug)]
pub struct Strata {
    /// stratum of each case (1-based), None outside the region of common support
    pub stratum: Vec<Option<usize>>,
    pub k: usize,
    pub cuts: Option<Vec<f64>>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Estimand {
    /// the average treatment effect (MMWS 2.4's only choice)
    Ate,
    /// on the treated: controls reweighted to the treated cases' distribution over strata
    Att,
    /// on the controls: treated cases reweighted to the controls' distribution over strata
    Atc,
}

impl Estimand {
    pub fn label(self) -> &'static str {
        match self {
            Estimand::Ate => "ATE",
            Estimand::Att => "ATT",
            Estimand::Atc => "ATC",
        }
    }
    /// 0 ATE, 1 ATT, 2 ATC (the order of the interfaces' choices)
    pub fn from_index(i: u8) -> Estimand {
        match i {
            1 => Estimand::Att,
            2 => Estimand::Atc,
            _ => Estimand::Ate,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Weights {
    pub w: Vec<f64>,
    pub estimand: Estimand,
    /// per stratum: (n0, weight0, n1, weight1)
    pub table: Vec<(usize, f64, usize, f64)>,
}

#[derive(Clone, Debug)]
pub struct StratumRow {
    pub stratum: usize,
    pub n0: usize,
    pub mean0: f64,
    pub sd0: f64,
    pub n1: usize,
    pub mean1: f64,
    pub sd1: f64,
    pub diff: Option<f64>,
    pub se: Option<f64>,
    pub t: Option<f64>,
    pub p: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct Balance {
    pub rows: Vec<StratumRow>,
    pub f: f64,
    pub df: (usize, usize),
    pub p: f64,
    pub empty: Vec<usize>,
}

#[derive(Clone, Debug)]
pub struct Estimate {
    pub names: Vec<String>,
    pub coef: Vec<f64>,
    pub se: Vec<f64>,
    pub t: Vec<f64>,
    pub p: Vec<f64>,
    pub se_robust: Vec<f64>,
    pub t_robust: Vec<f64>,
    pub p_robust: Vec<f64>,
    pub n: usize,
    pub df: usize,
}

pub(crate) fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}
pub(crate) fn sd(v: &[f64]) -> f64 {
    let m = mean(v);
    (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (v.len() as f64 - 1.0)).sqrt()
}

/// Rank positions (0-based) with ties broken by order, as R's rank(ties.method = "first") - 1
pub(crate) fn rank_first(v: &[f64]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    idx.sort_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap_or(std::cmp::Ordering::Equal).then(a.cmp(&b)));
    let mut r = vec![0; v.len()];
    for (pos, &i) in idx.iter().enumerate() {
        r[i] = pos;
    }
    r
}

/// Weighted least squares with model-based (MMWS's) and robust (sandwich) covariance matrices.
/// Returns (b, Vmodel, Vrobust, residuals). `extra_df` is subtracted from n - p for the error
/// variance (MMWS 2.4 subtracts 2 more).
pub(crate) fn wls(x: &[Vec<f64>], y: &[f64], w: &[f64], extra_df: f64) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String> {
    let p = x.len();
    let n = y.len();
    let mut a = vec![0.0; p * p];
    let mut xy = vec![0.0; p];
    for i in 0..n {
        for r in 0..p {
            xy[r] += w[i] * x[r][i] * y[i];
            for c in 0..p {
                a[r + c * p] += w[i] * x[r][i] * x[c][i];
            }
        }
    }
    let ai = la::inverse_spd(&a, p).ok_or("the weighted design matrix is singular")?;
    let b = la::matvec(&ai, &xy, p);
    let e: Vec<f64> = (0..n).map(|i| y[i] - (0..p).map(|r| x[r][i] * b[r]).sum::<f64>()).collect();
    let s2 = e.iter().map(|v| v * v).sum::<f64>() / (n as f64 - p as f64 - extra_df);
    let mut m1 = vec![0.0; p * p];
    let mut m2 = vec![0.0; p * p];
    for i in 0..n {
        for r in 0..p {
            for c in 0..p {
                let xx = x[r][i] * x[c][i];
                m1[r + c * p] += w[i] * w[i] * xx;
                m2[r + c * p] += w[i] * w[i] * e[i] * e[i] * xx;
            }
        }
    }
    let vm: Vec<f64> = la::sandwich(&ai, &m1, p).iter().map(|v| v * s2).collect();
    let vr = la::sandwich(&ai, &m2, p);
    Ok((b, vm, vr, e))
}

impl Mmws {
    /// Step 1: the variables. Cases missing any of them are set aside.
    pub fn new(outcome: &[f64], treatment: &[f64], covariate_names: Vec<String>, covariates: Vec<Vec<f64>>) -> Result<Mmws, String> {
        let n = outcome.len();
        if treatment.len() != n || covariates.iter().any(|c| c.len() != n) {
            return Err("all variables must have the same number of cases".into());
        }
        if treatment.iter().any(|&z| !z.is_nan() && z != 0.0 && z != 1.0) {
            return Err("the treatment must be coded 0/1; a treatment with three or more categories has its own analysis (openmmws::multi)".into());
        }
        let ok: Vec<bool> = (0..n).map(|i| !outcome[i].is_nan() && !treatment[i].is_nan() && covariates.iter().all(|c| !c[i].is_nan())).collect();
        let pick = |v: &[f64]| -> Vec<f64> { v.iter().zip(&ok).filter(|(_, &k)| k).map(|(x, _)| *x).collect() };
        Ok(Mmws {
            outcome: pick(outcome),
            treatment: pick(treatment),
            covariate_names,
            covariates: covariates.iter().map(|c| pick(c)).collect(),
            n_missing: ok.iter().filter(|k| !**k).count(),
            score: None,
            propensity: None,
            support: None,
            strata: None,
            weights: None,
        })
    }

    pub fn n(&self) -> usize {
        self.outcome.len()
    }

    /// Step 2: logistic regression of the treatment on the covariates (indices into the
    /// covariate list); the balancing score is its linear predictor. `mmws_algorithm` uses MMWS
    /// 2.4's IRLS, which clips fitted probabilities to [0.01, 0.99] on every iteration.
    pub fn propensity(&mut self, use_cov: &[usize], mmws_algorithm: bool) -> Result<(), String> {
        let n = self.n();
        let mut x: Vec<Vec<f64>> = vec![vec![1.0; n]];
        let mut names = vec!["Intercept".to_string()];
        for &j in use_cov {
            x.push(self.covariates[j].clone());
            names.push(self.covariate_names[j].clone());
        }
        let p = x.len();
        let y = &self.treatment;
        // start: least squares
        let ones = vec![1.0; n];
        let (mut b, _, _, _) = wls(&x, y, &ones, 0.0)?;
        let mut w = vec![0.0; n];
        let mut converged = false;
        let mut iterations = 0;
        if mmws_algorithm {
            let mut prev: Option<f64> = None;
            for k in 0..=1000usize {
                let mut z = vec![0.0; n];
                let mut ll = 0.0;
                for i in 0..n {
                    let mut eta: f64 = (0..p).map(|r| x[r][i] * b[r]).sum();
                    if k < 8 {
                        if eta < -30.0 {
                            eta = -2.0;
                        } else if eta > 30.0 {
                            eta = 2.0;
                        }
                    }
                    let mut pr = 1.0 / (1.0 + (-eta).exp());
                    if pr < 0.01 {
                        pr = 0.01;
                        eta = -3.0;
                    } else if pr > 0.99 {
                        pr = 0.99;
                        eta = 3.0;
                    }
                    w[i] = pr * (1.0 - pr);
                    z[i] = eta + (y[i] - pr) / w[i];
                    ll += y[i] * pr.ln() + (1.0 - y[i]) * (1.0 - pr).ln();
                }
                if let Some(pv) = prev {
                    if k != 1 && ((ll - pv) * 100.0 / pv).abs() <= 1e-5 {
                        converged = true;
                        break;
                    }
                }
                prev = Some(ll);
                iterations = k;
                b = wls(&x, &z, &w, 0.0)?.0;
            }
        } else {
            b = vec![0.0; p];
            let mut dev_old = f64::INFINITY;
            for it in 1..=50 {
                let mut z = vec![0.0; n];
                let mut dev = 0.0;
                for i in 0..n {
                    let eta: f64 = (0..p).map(|r| x[r][i] * b[r]).sum();
                    let pr = 1.0 / (1.0 + (-eta).exp());
                    w[i] = (pr * (1.0 - pr)).max(1e-12);
                    z[i] = eta + (y[i] - pr) / w[i];
                    dev -= 2.0 * (y[i] * pr.max(1e-300).ln() + (1.0 - y[i]) * (1.0 - pr).max(1e-300).ln());
                }
                iterations = it;
                if (dev - dev_old).abs() / (dev.abs() + 0.1) < 1e-10 {
                    converged = true;
                    break;
                }
                dev_old = dev;
                b = wls(&x, &z, &w, 0.0)?.0;
            }
            // weights at the final estimates
            for i in 0..n {
                let eta: f64 = (0..p).map(|r| x[r][i] * b[r]).sum();
                let pr = 1.0 / (1.0 + (-eta).exp());
                w[i] = pr * (1.0 - pr);
            }
        }
        let mut info = vec![0.0; p * p];
        for i in 0..n {
            for r in 0..p {
                for c in 0..p {
                    info[r + c * p] += w[i] * x[r][i] * x[c][i];
                }
            }
        }
        let v = la::inverse_spd(&info, p).ok_or("the propensity model's information matrix is singular")?;
        let table = (0..p)
            .map(|r| {
                let se = v[r + r * p].sqrt();
                let z = b[r] / se;
                Coef { name: names[r].clone(), estimate: b[r], se, stat: z, p: p_norm2(z) }
            })
            .collect();
        self.score = Some((0..n).map(|i| (0..p).map(|r| x[r][i] * b[r]).sum()).collect());
        self.propensity = Some(Propensity { table, converged, iterations, mmws_algorithm });
        Ok(())
    }

    /// Use a balancing score computed elsewhere.
    pub fn set_score(&mut self, score: Vec<f64>) -> Result<(), String> {
        if score.len() != self.n() {
            return Err("the score needs one value per case".into());
        }
        self.score = Some(score);
        self.propensity = None;
        Ok(())
    }

    /// Step 3: region of common support. `compat` uses MMWS 2.4's rule (the treated group's range).
    pub fn common_support(&mut self, method: SupportMethod, compat: bool) -> Result<(), String> {
        let s = self.score.as_ref().ok_or("fit the propensity model first")?;
        let z = &self.treatment;
        let (mut lo, mut hi);
        if compat {
            lo = f64::INFINITY;
            hi = f64::NEG_INFINITY;
            for i in 0..s.len() {
                if z[i] == 1.0 {
                    lo = lo.min(s[i]);
                    hi = hi.max(s[i]);
                }
            }
        } else {
            let (mut mn, mut mx) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            for i in 0..s.len() {
                let g = z[i] as usize;
                mn[g] = mn[g].min(s[i]);
                mx[g] = mx[g].max(s[i]);
            }
            lo = mn[0].max(mn[1]);
            hi = mx[0].min(mx[1]);
        }
        let m = if let SupportMethod::Caliper(c) = method { c * sd(s) } else { 0.0 };
        lo -= m;
        hi += m;
        let keep = s.iter().map(|&v| method == SupportMethod::Full || (v >= lo && v <= hi)).collect();
        self.support = Some(Support { method, keep, lower: lo, upper: hi });
        Ok(())
    }

    fn keep(&self) -> Vec<bool> {
        match &self.support {
            Some(s) => s.keep.clone(),
            None => vec![true; self.n()],
        }
    }

    /// Step 4: strata of ceiling(n / k) cases in score order (the last one gets the rest), or
    /// strata between the given cut points.
    pub fn stratify(&mut self, k: usize, cuts: Option<Vec<f64>>) -> Result<(), String> {
        let s = self.score.as_ref().ok_or("fit the propensity model first")?;
        let keep = self.keep();
        let mut st = vec![None; s.len()];
        let mut k = k;
        match &cuts {
            None => {
                let idx: Vec<usize> = (0..s.len()).filter(|&i| keep[i]).collect();
                let sv: Vec<f64> = idx.iter().map(|&i| s[i]).collect();
                let r = rank_first(&sv);
                let size = idx.len().div_ceil(k);
                for (pos, &i) in idx.iter().enumerate() {
                    st[i] = Some(r[pos] / size + 1);
                }
            }
            Some(c) => {
                let mut c = c.clone();
                c.sort_by(|a, b| a.partial_cmp(b).unwrap());
                for i in 0..s.len() {
                    if keep[i] {
                        st[i] = Some(c.iter().filter(|&&v| v <= s[i]).count() + 1);
                    }
                }
                k = c.len() + 1;
            }
        }
        self.strata = Some(Strata { stratum: st, k, cuts });
        self.weights = None;
        Ok(())
    }

    /// Balance of a variable (the score when `var` is None) within strata, and the F test of
    /// the strata-by-treatment means.
    pub fn balance(&self, var: Option<&[f64]>, compat: bool) -> Result<Balance, String> {
        let st = &self.strata.as_ref().ok_or("form the strata first")?.stratum;
        let k = self.strata.as_ref().unwrap().k;
        let v = match var {
            Some(v) => v,
            None => self.score.as_ref().unwrap().as_slice(),
        };
        let z = &self.treatment;
        let (mut ssb, mut ssw) = (0.0, 0.0);
        let mut rows = Vec::new();
        for s in 1..=k {
            let a: Vec<f64> = (0..v.len()).filter(|&i| st[i] == Some(s) && z[i] == 0.0).map(|i| v[i]).collect();
            let b: Vec<f64> = (0..v.len()).filter(|&i| st[i] == Some(s) && z[i] == 1.0).map(|i| v[i]).collect();
            let (n0, n1) = (a.len(), b.len());
            let m0 = if n0 > 0 { mean(&a) } else { 0.0 };
            let m1 = if n1 > 0 { mean(&b) } else { 0.0 };
            let s0 = if n0 > 1 { sd(&a) } else { 0.0 };
            let s1 = if n1 > 1 { sd(&b) } else { 0.0 };
            ssw += a.iter().map(|x| (x - m0) * (x - m0)).sum::<f64>() + b.iter().map(|x| (x - m1) * (x - m1)).sum::<f64>();
            let mut row = StratumRow { stratum: s, n0, mean0: m0, sd0: s0, n1, mean1: m1, sd1: s1, diff: None, se: None, t: None, p: None };
            if n0 > 0 && n1 > 0 {
                ssb += (n0 * n1) as f64 / (n0 + n1) as f64 * (m1 - m0) * (m1 - m0);
                let diff = m1 - m0;
                row.diff = Some(diff);
                if compat {
                    // MMWS 2.4: deviations of each group about the *other* group's mean, and
                    // SE 0, t 0, p 1 when a group has a single case
                    let se2 = if n0 > 1 && n1 > 1 {
                        b.iter().map(|x| (x - m0) * (x - m0)).sum::<f64>() / ((n1 - 1) * n1) as f64 + a.iter().map(|x| (x - m1) * (x - m1)).sum::<f64>() / ((n0 - 1) * n0) as f64
                    } else {
                        0.0
                    };
                    let se = se2.sqrt();
                    row.se = Some(se);
                    row.t = Some(if se2 > 0.0 { diff / se } else { 0.0 });
                    row.p = Some(if se2 > 0.0 { p_norm_as(diff / se) } else { 1.0 });
                } else if n0 > 1 && n1 > 1 {
                    let se = (s0 * s0 / n0 as f64 + s1 * s1 / n1 as f64).sqrt();
                    row.se = Some(se);
                    row.t = Some(diff / se);
                    row.p = Some(p_t2(diff / se, (n0 + n1 - 2) as f64));
                }
            }
            rows.push(row);
        }
        let nn = st.iter().filter(|s| s.is_some()).count();
        let df2 = nn as i64 - 2 * k as i64;
        let f = (ssb / k as f64) / (ssw / df2 as f64);
        let empty = rows.iter().filter(|r| r.n0 == 0 || r.n1 == 0).map(|r| r.stratum).collect();
        Ok(Balance { rows, f, df: (k, df2.max(0) as usize), p: p_f(f, k as f64, df2 as f64), empty })
    }

    /// Step 5: the MMW weights. Strata missing a treatment group are dropped (`drop_empty`).
    pub fn weights(&mut self, estimand: Estimand, drop_empty: bool) -> Result<(), String> {
        let strata = self.strata.as_ref().ok_or("form the strata first")?;
        let (st, k) = (&strata.stratum, strata.k);
        let z = &self.treatment;
        let n_in = st.iter().filter(|s| s.is_some()).count() as f64;
        let n1_in = (0..z.len()).filter(|&i| st[i].is_some() && z[i] == 1.0).count() as f64;
        let pz = [(n_in - n1_in) / n_in, n1_in / n_in];
        let mut ns = vec![0usize; k + 1];
        let mut nzs = vec![[0usize; 2]; k + 1];
        for i in 0..z.len() {
            if let Some(s) = st[i] {
                ns[s] += 1;
                nzs[s][z[i] as usize] += 1;
            }
        }
        let mut w = vec![0.0; z.len()];
        for i in 0..z.len() {
            let Some(s) = st[i] else { continue };
            if (nzs[s][0] == 0 || nzs[s][1] == 0) && drop_empty {
                continue;
            }
            let g = z[i] as usize;
            w[i] = match estimand {
                Estimand::Ate => ns[s] as f64 * pz[g] / nzs[s][g] as f64,
                Estimand::Att if g == 1 => 1.0,
                Estimand::Att => nzs[s][1] as f64 * pz[0] / (nzs[s][0] as f64 * pz[1]),
                Estimand::Atc if g == 0 => 1.0,
                Estimand::Atc => nzs[s][0] as f64 * pz[1] / (nzs[s][1] as f64 * pz[0]),
            };
        }
        let table = (1..=k)
            .map(|s| {
                let first = |g: f64| (0..z.len()).find(|&i| st[i] == Some(s) && z[i] == g).map(|i| w[i]).unwrap_or(0.0);
                (nzs[s][0], first(0.0), nzs[s][1], first(1.0))
            })
            .collect();
        self.weights = Some(Weights { w, estimand, table });
        Ok(())
    }

    /// Step 6: weighted regression of the outcome on the treatment (and optional covariates,
    /// indices into the covariate list), with model-based and robust standard errors.
    pub fn estimate(&self, adjust: &[usize], compat: bool) -> Result<Estimate, String> {
        let w = &self.weights.as_ref().ok_or("compute the weights first")?.w;
        let use_: Vec<usize> = (0..w.len()).filter(|&i| w[i] > 0.0).collect();
        let pick = |v: &[f64]| -> Vec<f64> { use_.iter().map(|&i| v[i]).collect() };
        let mut x = vec![vec![1.0; use_.len()], pick(&self.treatment)];
        let mut names = vec!["Intercept".to_string(), "Treatment".to_string()];
        for &j in adjust {
            x.push(pick(&self.covariates[j]));
            names.push(self.covariate_names[j].clone());
        }
        let (n, p) = (use_.len(), x.len());
        let (b, vm, vr, _) = wls(&x, &pick(&self.outcome), &pick(w), if compat { 2.0 } else { 0.0 })?;
        let df = n - p;
        let pv = |t: f64| if compat { p_norm_as(t) } else { p_t2(t, df as f64) };
        let se: Vec<f64> = (0..p).map(|r| vm[r + r * p].sqrt()).collect();
        let ser: Vec<f64> = (0..p).map(|r| vr[r + r * p].sqrt()).collect();
        let t: Vec<f64> = (0..p).map(|r| b[r] / se[r]).collect();
        let tr: Vec<f64> = (0..p).map(|r| b[r] / ser[r]).collect();
        Ok(Estimate { names, p: t.iter().map(|&v| pv(v)).collect(), p_robust: tr.iter().map(|&v| pv(v)).collect(), coef: b, se, t, se_robust: ser, t_robust: tr, n, df })
    }

    /// Step 7: sensitivity analysis - each covariate in turn treated as if it had been omitted:
    /// zeta (its coefficient in the outcome model with the treatment and all covariates), lambda
    /// (treated minus control mean), the implied bias zeta * lambda, and the adjusted effect with
    /// 95% intervals from the model-based and robust SEs.
    pub fn sensitivity(&self, est: &Estimate) -> Result<Vec<[f64; 8]>, String> {
        let keep = self.keep();
        let idx: Vec<usize> = (0..self.n()).filter(|&i| keep[i]).collect();
        let pick = |v: &[f64]| -> Vec<f64> { idx.iter().map(|&i| v[i]).collect() };
        let z = pick(&self.treatment);
        let mut x = vec![vec![1.0; idx.len()], z.clone()];
        for c in &self.covariates {
            x.push(pick(c));
        }
        let ones = vec![1.0; idx.len()];
        let (b, _, _, _) = wls(&x, &pick(&self.outcome), &ones, 0.0)?;
        let q = qnorm(0.975);
        let (eff, se, ser) = (est.coef[1], est.se[1], est.se_robust[1]);
        Ok((0..self.covariates.len())
            .map(|j| {
                let c = &x[j + 2];
                let m = |g: f64| {
                    let v: Vec<f64> = (0..c.len()).filter(|&i| z[i] == g).map(|i| c[i]).collect();
                    mean(&v)
                };
                let zeta = b[j + 2];
                let lambda = m(1.0) - m(0.0);
                let adj = eff - zeta * lambda;
                [zeta, lambda, zeta * lambda, adj, adj - q * se, adj + q * se, adj - q * ser, adj + q * ser]
            })
            .collect())
    }

    /// Balance after weighting for one continuous variable: weighted treated-minus-control
    /// difference, standardized bias, and t tests (model-based and robust) from a weighted
    /// regression of the variable on the treatment.
    pub fn weighted_balance(&self, v: &[f64], compat: bool) -> Result<[f64; 6], String> {
        let w = &self.weights.as_ref().ok_or("compute the weights first")?.w;
        let z = &self.treatment;
        let keep: Vec<usize> = (0..w.len()).filter(|&i| w[i] > 0.0).collect();
        let (mut s1, mut sw1, mut s0, mut sw0) = (0.0, 0.0, 0.0, 0.0);
        for &i in &keep {
            if z[i] == 1.0 {
                s1 += w[i] * v[i];
                sw1 += w[i];
            } else {
                s0 += w[i] * v[i];
                sw0 += w[i];
            }
        }
        let diff = s1 / sw1 - s0 / sw0;
        let ctrl: Vec<f64> = keep.iter().filter(|&&i| z[i] == 0.0).map(|&i| v[i]).collect();
        let sdc = if compat {
            let m = ctrl.iter().sum::<f64>() / (sw0 - 1.0);
            (ctrl.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (sw0 - 1.0)).sqrt()
        } else {
            sd(&ctrl)
        };
        let x = vec![vec![1.0; keep.len()], keep.iter().map(|&i| z[i]).collect::<Vec<f64>>()];
        let y: Vec<f64> = keep.iter().map(|&i| v[i]).collect();
        let ww: Vec<f64> = keep.iter().map(|&i| w[i]).collect();
        let (b, vm, vr, _) = wls(&x, &y, &ww, 0.0)?;
        let tm = b[1] / vm[3].sqrt();
        let tr = b[1] / vr[3].sqrt();
        let pf = |t: f64| if compat { p_norm_as(t) } else { p_norm2(t) };
        Ok([diff, diff / sdc, tm, pf(tm), tr, pf(tr)])
    }

    /// Balance after weighting for one discrete variable: per category, the weighted difference
    /// in proportions and standardized bias; the weighted chi-square test of independence.
    pub fn weighted_balance_discrete(&self, v: &[f64], compat: bool) -> Result<(Vec<(f64, f64, f64)>, f64, f64), String> {
        let w = &self.weights.as_ref().ok_or("compute the weights first")?.w;
        let z = &self.treatment;
        let keep: Vec<usize> = (0..w.len()).filter(|&i| w[i] > 0.0).collect();
        let mut cats: Vec<f64> = keep.iter().map(|&i| v[i]).collect();
        cats.sort_by(|a, b| a.partial_cmp(b).unwrap());
        cats.dedup();
        let nc = cats.len();
        let mut o = vec![[0.0f64; 2]; nc];
        let mut cnt0 = vec![0usize; nc];
        for &i in &keep {
            let c = cats.iter().position(|&k| k == v[i]).unwrap();
            o[c][z[i] as usize] += w[i];
            if z[i] == 0.0 {
                cnt0[c] += 1;
            }
        }
        let tot: f64 = o.iter().map(|r| r[0] + r[1]).sum();
        let row = [o.iter().map(|r| r[0]).sum::<f64>(), o.iter().map(|r| r[1]).sum::<f64>()];
        let mut chi = 0.0;
        for c in 0..nc {
            for g in 0..2 {
                let e = row[g] * (o[c][0] + o[c][1]) / tot;
                if !(compat && nc > 2 && c == nc - 1) {
                    chi += (o[c][g] - e) * (o[c][g] - e) / e;
                }
            }
        }
        let p = if compat { p_norm_as(chi) } else { p_chisq(chi, (nc - 1) as f64) };
        let n0 = cnt0.iter().sum::<usize>() as f64;
        let rows = (0..nc)
            .map(|c| {
                let mut diff = o[c][1] / row[1] - o[c][0] / row[0];
                let kk = if compat && nc == 2 { 1 } else { c };
                if compat && nc > 2 {
                    diff = -diff;
                }
                let pc = if compat { cnt0[kk] as f64 / (row[0] - 1.0) } else { cnt0[c] as f64 / n0 };
                (cats[c], diff, diff / (pc * (1.0 - pc)).abs().sqrt())
            })
            .collect();
        Ok((rows, chi, p))
    }
}
