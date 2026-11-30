//! MMWS's descriptive tables and backward removal of covariates, as in the R package mmwsteps
//! (descriptives(), bivariate(), tolerance(), relative_descriptives(), backward_removal()).

use crate::dist::{p_chisq, p_norm_as, p_t2};
use crate::{mean, sd, wls, Mmws};

/// One row of "Original Descriptive Statistics" (missing values skipped).
#[derive(Clone, Debug)]
pub struct DescRow {
    pub name: String,
    pub n: usize,
    pub min: f64,
    pub max: f64,
    pub mean: f64,
    pub sd: f64,
}

/// N, minimum, maximum, mean and SD (n - 1) of each column, skipping missing values (NaN).
pub fn descriptives(names: &[String], cols: &[Vec<f64>]) -> Vec<DescRow> {
    names
        .iter()
        .zip(cols)
        .map(|(nm, c)| {
            let u: Vec<f64> = c.iter().copied().filter(|v| !v.is_nan()).collect();
            DescRow {
                name: nm.clone(),
                n: u.len(),
                min: u.iter().copied().fold(f64::INFINITY, f64::min),
                max: u.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                mean: mean(&u),
                sd: sd(&u),
            }
        })
        .collect()
}

/// A continuous covariate's treated-control comparison before weighting.
#[derive(Clone, Debug)]
pub struct BivCont {
    pub name: String,
    pub mean_t: f64,
    pub sd_t: f64,
    pub mean_c: f64,
    pub sd_c: f64,
    pub diff: f64,
    pub se: f64,
    pub t: f64,
    pub p: f64,
}

/// A discrete covariate's categories: the share of each category's cases that are treated and
/// that are controls, with Pearson's chi-square for the covariate-by-treatment table.
#[derive(Clone, Debug)]
pub struct BivDisc {
    pub name: String,
    pub categories: Vec<f64>,
    pub prop_treated: Vec<f64>,
    pub prop_control: Vec<f64>,
    pub chisq: f64,
    pub df: usize,
    pub p: f64,
}

/// MMWS's chi-square p-value: Wilson-Hilferty with the A&S 26.2.18 normal tail.
pub fn p_chisq_wh(x: f64, k: f64) -> f64 {
    let zz = ((x / k).powf(1.0 / 3.0) - (1.0 - 2.0 / (9.0 * k))) / (2.0 / (9.0 * k)).sqrt();
    let p2 = p_norm_as(zz);
    if zz >= 0.0 {
        p2 / 2.0
    } else {
        1.0 - p2 / 2.0
    }
}

/// Whether a covariate looks discrete: integer values, at most 10 distinct ones.
pub fn is_discrete(v: &[f64]) -> bool {
    let mut u: Vec<f64> = v.iter().copied().filter(|x| !x.is_nan()).collect();
    u.sort_by(|a, b| a.partial_cmp(b).unwrap());
    u.dedup();
    u.iter().all(|x| x.fract() == 0.0) && u.len() <= 10
}

impl Mmws {
    /// "Show Bivariate Stats". `discrete` lists covariate indices taken as discrete. MMWS takes the
    /// t test's p on n1 + n0 - 2 d.f. with Welch's SE, and the chi-square's p by Wilson-Hilferty
    /// (`compat`); otherwise Welch's d.f. and the exact chi-square p.
    pub fn bivariate(&self, discrete: &[usize], compat: bool) -> (Vec<BivCont>, Vec<BivDisc>) {
        let z = &self.treatment;
        let mut cont = Vec::new();
        let mut disc = Vec::new();
        for (j, x) in self.covariates.iter().enumerate() {
            let name = self.covariate_names[j].clone();
            if !discrete.contains(&j) {
                let a: Vec<f64> = (0..x.len()).filter(|&i| z[i] == 1.0).map(|i| x[i]).collect();
                let b: Vec<f64> = (0..x.len()).filter(|&i| z[i] == 0.0).map(|i| x[i]).collect();
                let (n1, n0) = (a.len() as f64, b.len() as f64);
                let (sa, sb) = (sd(&a), sd(&b));
                let (v1, v0) = (sa * sa / n1, sb * sb / n0);
                let se = (v1 + v0).sqrt();
                let diff = mean(&a) - mean(&b);
                let df = if compat { n1 + n0 - 2.0 } else { (v1 + v0).powi(2) / (v1 * v1 / (n1 - 1.0) + v0 * v0 / (n0 - 1.0)) };
                let t = diff / se;
                cont.push(BivCont { name, mean_t: mean(&a), sd_t: sa, mean_c: mean(&b), sd_c: sb, diff, se, t, p: p_t2(t, df) });
            } else {
                let mut cats: Vec<f64> = x.clone();
                cats.sort_by(|a, b| a.partial_cmp(b).unwrap());
                cats.dedup();
                let k = cats.len();
                let mut o = vec![[0.0f64; 2]; k];
                for i in 0..x.len() {
                    let c = cats.iter().position(|&v| v == x[i]).unwrap();
                    o[c][if z[i] == 1.0 { 1 } else { 0 }] += 1.0;
                }
                let tot: f64 = o.iter().map(|r| r[0] + r[1]).sum();
                let col = [o.iter().map(|r| r[0]).sum::<f64>(), o.iter().map(|r| r[1]).sum::<f64>()];
                let mut chi = 0.0;
                for r in &o {
                    let rs = r[0] + r[1];
                    for c in 0..2 {
                        let e = rs * col[c] / tot;
                        chi += (r[c] - e).powi(2) / e;
                    }
                }
                let df = k - 1;
                let p = if compat { p_chisq_wh(chi, df as f64) } else { p_chisq(chi, df as f64) };
                disc.push(BivDisc {
                    name,
                    categories: cats,
                    prop_treated: o.iter().map(|r| r[1] / (r[0] + r[1])).collect(),
                    prop_control: o.iter().map(|r| r[0] / (r[0] + r[1])).collect(),
                    chisq: chi,
                    df,
                    p,
                });
            }
        }
        (cont, disc)
    }

    /// "Tolerance Table": R^2 of each covariate regressed (with an intercept) on the others, and 1 - R^2.
    pub fn tolerance(&self) -> Result<Vec<(String, f64, f64)>, String> {
        let n = self.n();
        let ones = vec![1.0; n];
        let mut out = Vec::new();
        for (j, y) in self.covariates.iter().enumerate() {
            let mut x = vec![ones.clone()];
            for (k, c) in self.covariates.iter().enumerate() {
                if k != j {
                    x.push(c.clone());
                }
            }
            let (_, _, _, e) = wls(&x, y, &ones, 0.0)?;
            let m = mean(y);
            let r2 = 1.0 - e.iter().map(|v| v * v).sum::<f64>() / y.iter().map(|v| (v - m) * (v - m)).sum::<f64>();
            out.push((self.covariate_names[j].clone(), r2, 1.0 - r2));
        }
        Ok(out)
    }

    /// "Relative Descriptives": n, mean and SD of each covariate for all cases and for the cases in
    /// common support. MMWS divides the kept cases' sum of squares by the full sample's n - 1
    /// (`compat`). Rows: (name, n, mean, sd, n_cs, mean_cs, sd_cs).
    pub fn relative_descriptives(&self, compat: bool) -> Vec<(String, usize, f64, f64, usize, f64, f64)> {
        let n = self.n();
        let keep: Vec<bool> = match &self.support {
            Some(s) => s.keep.clone(),
            None => vec![true; n],
        };
        self.covariates
            .iter()
            .enumerate()
            .map(|(j, u)| {
                let k: Vec<f64> = (0..n).filter(|&i| keep[i]).map(|i| u[i]).collect();
                let mk = mean(&k);
                let ss: f64 = k.iter().map(|v| (v - mk) * (v - mk)).sum();
                let den = if compat { n } else { k.len() } as f64 - 1.0;
                (self.covariate_names[j].clone(), n, mean(u), sd(u), k.len(), mk, (ss / den).sqrt())
            })
            .collect()
    }

    /// Backward removal of "other" covariates from the outcome model (least squares of the outcome
    /// on the treatment, the important covariates and the remaining others): the other covariate
    /// with the largest p-value is dropped while that p-value is at least `threshold`. MMWS's
    /// p-values use the normal approximation (`compat`). Returns the kept covariates (important,
    /// then the remaining others) and the steps (covariate removed, its p-value).
    pub fn backward_removal(&self, other: &[usize], important: &[usize], threshold: f64, compat: bool) -> Result<(Vec<usize>, Vec<(usize, f64)>), String> {
        let n = self.n();
        let ones = vec![1.0; n];
        let mut keep: Vec<usize> = other.to_vec();
        let mut steps = Vec::new();
        while !keep.is_empty() {
            let mut x = vec![ones.clone(), self.treatment.clone()];
            for &j in important.iter().chain(keep.iter()) {
                x.push(self.covariates[j].clone());
            }
            let p = x.len();
            let (b, vm, _, _) = wls(&x, &self.outcome, &ones, 0.0)?;
            let df = (n - p) as f64;
            let off = 2 + important.len();
            let (mut jmax, mut pmax) = (0usize, -1.0f64);
            for (m, _) in keep.iter().enumerate() {
                let r = off + m;
                let t = b[r] / vm[r + r * p].sqrt();
                let pv = if compat { p_norm_as(t) } else { p_t2(t, df) };
                if pv > pmax {
                    pmax = pv;
                    jmax = m;
                }
            }
            if pmax < threshold {
                break;
            }
            steps.push((keep[jmax], pmax));
            keep.remove(jmax);
        }
        let mut kept = important.to_vec();
        kept.extend(keep);
        Ok((kept, steps))
    }
}
