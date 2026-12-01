//! MMWS's "Balance Checking Tables" after weighting, with the summary counts behind its second
//! status light (mmwsteps' balance_check()).

use crate::Mmws;

#[derive(Clone, Debug)]
pub struct CheckRow {
    pub name: String,
    pub diff: f64,
    pub bias: f64,
    pub t_model: f64,
    pub p_model: f64,
    pub t_robust: f64,
    pub p_robust: f64,
}

#[derive(Clone, Debug)]
pub struct CheckDiscrete {
    pub name: String,
    /// (category, weighted proportion difference, standardized bias)
    pub rows: Vec<(f64, f64, f64)>,
    pub chisq: f64,
    pub p: f64,
}

#[derive(Clone, Debug)]
pub struct BalanceCheck {
    pub score: CheckRow,
    pub continuous: Vec<CheckRow>,
    pub discrete: Vec<CheckDiscrete>,
    /// counts: standardized bias > 0.2, imbalanced by the model-based test, by the robust test
    pub counts: [usize; 3],
    pub n_covariates: usize,
    /// MMWS's second light: green when every count is zero
    pub green: bool,
}

impl Mmws {
    /// Balance after weighting for the score and every covariate (`discrete` lists the covariate
    /// indices taken as discrete). `compat` reproduces MMWS 2.4's tables and counts: continuous
    /// covariates counted twice in each test row, discrete covariates counted for the bias only
    /// when the first category's bias exceeds +0.2 and never in the robust row, and the discrete
    /// chi-squares' p taken as if the chi-square were z.
    pub fn balance_check(&self, discrete: &[usize], compat: bool) -> Result<BalanceCheck, String> {
        let s = self.score.as_ref().ok_or("fit the propensity model first")?.clone();
        let row = |name: &str, v: &[f64]| -> Result<CheckRow, String> {
            let r = self.weighted_balance(v, compat)?;
            Ok(CheckRow { name: name.to_string(), diff: r[0], bias: r[1], t_model: r[2], p_model: r[3], t_robust: r[4], p_robust: r[5] })
        };
        let score = row("Logit Propensity", &s)?;
        let mut continuous = Vec::new();
        let mut disc = Vec::new();
        for (j, c) in self.covariates.iter().enumerate() {
            if discrete.contains(&j) {
                let (rows, chisq, p) = self.weighted_balance_discrete(c, compat)?;
                disc.push(CheckDiscrete { name: self.covariate_names[j].clone(), rows, chisq, p });
            } else {
                continuous.push(row(&self.covariate_names[j], c)?);
            }
        }
        let mult = if compat { 2 } else { 1 };
        let mut nb = (score.bias > 0.2) as usize + continuous.iter().filter(|r| r.bias.abs() > 0.2).count();
        let mut nm = (score.p_model < 0.05) as usize + mult * continuous.iter().filter(|r| r.p_model < 0.05).count();
        let mut nr = (score.p_robust < 0.05) as usize + mult * continuous.iter().filter(|r| r.p_robust < 0.05).count();
        for d in &disc {
            nb += if compat { (d.rows[0].2 > 0.2) as usize } else { d.rows.iter().any(|r| r.2.abs() > 0.2) as usize };
            nm += (d.p < 0.05) as usize;
            if !compat {
                nr += (d.p < 0.05) as usize;
            }
        }
        Ok(BalanceCheck { score, continuous, discrete: disc, counts: [nb, nm, nr], n_covariates: self.covariates.len(), green: nb + nm + nr == 0 })
    }
}
