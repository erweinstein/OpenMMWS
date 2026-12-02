//! openmmws: run an MMWS analysis from the command line.
//!   openmmws DATA.csv --outcome Y --treatment Z --covariates X1,X2,... [--strata 5]
//!            [--support full|overlap|caliper] [--att | --atc] [--compat] [--mmws-propensity] [--describe]
//!            [--impute M [--seed S]]
//! A treatment with three or more categories gets MMWS for a multivalued treatment (Hong, 2012):
//! strata and weights for each category, with --support full|overlap and --adjust X1,X2.
use openmmws::impute::{mmws_impute, mmws_multi_impute, MiResult, Steps};
use openmmws::multi::{fmt_level, mmws_multi, MultiSupport};
use openmmws::{data, describe, Estimand, Mmws, SupportMethod};

fn main() {
    if let Err(e) = run() {
        eprintln!("openmmws: {e}");
        std::process::exit(1);
    }
}

fn arg(args: &[String], k: &str) -> Option<String> {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned()
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).ok_or("usage: openmmws DATA --outcome Y --treatment Z --covariates X1,X2,...")?;
    let t = data::read_delimited(&std::fs::read_to_string(path).map_err(|e| e.to_string())?)?;
    let get = |n: &str| t.col(n).map(|c| c.to_vec()).ok_or(format!("no variable {n}"));
    let y = get(&arg(&args, "--outcome").ok_or("--outcome is needed")?)?;
    let z = get(&arg(&args, "--treatment").ok_or("--treatment is needed")?)?;
    let cn: Vec<String> = arg(&args, "--covariates").ok_or("--covariates is needed")?.split(',').map(|s| s.to_string()).collect();
    let cv = cn.iter().map(|n| get(n)).collect::<Result<Vec<_>, _>>()?;
    let compat = args.iter().any(|a| a == "--compat");
    let support = match arg(&args, "--support").as_deref() {
        Some("overlap") => SupportMethod::Overlap,
        Some("caliper") => SupportMethod::Caliper(0.2),
        _ => SupportMethod::Full,
    };
    let strata = arg(&args, "--strata").and_then(|s| s.parse().ok()).unwrap_or(5);
    let estimand = if args.iter().any(|a| a == "--att") {
        Estimand::Att
    } else if args.iter().any(|a| a == "--atc") {
        Estimand::Atc
    } else {
        Estimand::Ate
    };
    let mut cats: Vec<f64> = z.iter().copied().filter(|v| !v.is_nan()).collect();
    cats.sort_by(|a, b| a.partial_cmp(b).unwrap());
    cats.dedup();
    if cats.len() > 2 {
        let adjust: Vec<usize> = arg(&args, "--adjust").map(|a| a.split(',').filter_map(|n| cn.iter().position(|c| c == n)).collect()).unwrap_or_default();
        let sup = if arg(&args, "--support").as_deref() == Some("overlap") { MultiSupport::Overlap } else { MultiSupport::Full };
        if let Some(mi) = arg(&args, "--impute") {
            let mi: usize = mi.parse().map_err(|_| "--impute needs the number of imputations")?;
            let seed: u64 = arg(&args, "--seed").and_then(|s| s.parse().ok()).unwrap_or(1);
            let r = mmws_multi_impute(&y, &z, &cn, &cv, mi, strata, sup, &adjust, seed)?;
            print_mi(&r, mi, seed, "Treatment effects against the first category");
            return Ok(());
        }
        let r = mmws_multi(&y, &z, &cn, &cv, strata, sup, &adjust)?;
        let lv: Vec<String> = r.levels.iter().map(|v| fmt_level(*v)).collect();
        println!("MMWS for a multivalued treatment: categories {} (reference {})", lv.join(", "), lv[0]);
        println!("cases: {} of {} in the analysis\n\nMultinomial propensity model ({} iterations)", r.keep.iter().filter(|&&b| b).count(), r.rows.len(), r.iterations);
        for c in &r.propensity {
            println!("  {:<6} {:<16} {:>12.4} {:>10.4} {:>10.4} {:>8.4}", fmt_level(c.category), c.name, c.estimate, c.se, c.z, c.p);
        }
        println!("\nBalance of each category's score within its strata");
        for b in &r.balance {
            println!("  {:<6} F = {:.6} on ({}, {}) d.f., p = {:.6}", fmt_level(b.category), b.f, b.df.0, b.df.1, b.p);
        }
        if r.empty_cells > 0 {
            println!("  {} strata have nobody who received their category", r.empty_cells);
        }
        println!("\nWeights (stratum: n, n receiving the category, weight)");
        for (l, tab) in lv.iter().zip(&r.weight_table) {
            let cells: Vec<String> = tab.iter().enumerate().map(|(s, (n, nz, w))| format!("{}: {} {} {:.4}", s + 1, n, nz, w)).collect();
            println!("  {:<6} {}", l, cells.join("   "));
        }
        println!("\nCovariate balance: largest distance of a group mean from the sample mean (SDs), before and after weighting");
        for c in &r.covariate_balance {
            println!("  {:<16} {:>8.4} {:>8.4}", c.name, c.max_before, c.max_after);
        }
        let e = &r.estimate;
        println!("\nTreatment effects against category {} (t on {} d.f.; robust SEs: HC0)", lv[0], e.df);
        for i in 0..e.coef.len() {
            println!("  {:<16} {:>10.4}  SE {:>8.4}  t {:>8.4}  p {:>7.4}   robust SE {:>8.4}  t {:>8.4}  p {:>7.4}", e.names[i], e.coef[i], e.se[i], e.t[i], e.p[i], e.se_robust[i], e.t_robust[i], e.p_robust[i]);
        }
        return Ok(());
    }
    if let Some(mi) = arg(&args, "--impute") {
        let mi: usize = mi.parse().map_err(|_| "--impute needs the number of imputations")?;
        let seed: u64 = arg(&args, "--seed").and_then(|s| s.parse().ok()).unwrap_or(1);
        let st = Steps { propensity: vec![], mmws_propensity: args.iter().any(|a| a == "--mmws-propensity"), support, strata, estimand, adjust: vec![], compat };
        let r = mmws_impute(&y, &z, &cn, &cv, mi, &st, seed)?;
        print_mi(&r, mi, seed, &format!("Treatment effect ({})", estimand.label()));
        return Ok(());
    }
    let mut m = Mmws::new(&y, &z, cn.clone(), cv)?;
    if args.iter().any(|a| a == "--describe") {
        let mut names = vec!["outcome".to_string(), "treatment".to_string()];
        names.extend(cn.clone());
        let mut cols = vec![m.outcome.clone(), m.treatment.clone()];
        cols.extend(m.covariates.clone());
        println!("Descriptive statistics\n  {:<16} {:>6} {:>12} {:>12} {:>12} {:>12}", "Variable", "N", "Minimum", "Maximum", "Mean", "SD");
        for r in describe::descriptives(&names, &cols) {
            println!("  {:<16} {:>6} {:>12.4} {:>12.4} {:>12.4} {:>12.4}", r.name, r.n, r.min, r.max, r.mean, r.sd);
        }
        let disc: Vec<usize> = (0..cn.len()).filter(|&j| describe::is_discrete(&m.covariates[j])).collect();
        let (c, d) = m.bivariate(&disc, compat);
        println!("\nTreated-control differences before weighting (continuous covariates)");
        for r in &c {
            println!("  {:<16} treated {:>10.4} ({:.4})  control {:>10.4} ({:.4})  diff {:>10.4}  SE {:>8.4}  t {:>7.3}  p {:.4}", r.name, r.mean_t, r.sd_t, r.mean_c, r.sd_c, r.diff, r.se, r.t, r.p);
        }
        println!("\nDiscrete covariates: share of each category's cases treated");
        for r in &d {
            let cats: Vec<String> = r.categories.iter().zip(&r.prop_treated).map(|(k, p)| format!("{k}: {p:.4}")).collect();
            println!("  {:<16} {}  chi-square {:.4} on {} d.f., p {:.4}", r.name, cats.join("  "), r.chisq, r.df, r.p);
        }
        println!("\nTolerance (1 - R^2 on the other covariates)");
        for (n, r2, tol) in m.tolerance()? {
            println!("  {:<16} R^2 {:.4}  tolerance {:.4}", n, r2, tol);
        }
        println!();
    }
    m.propensity(&(0..cn.len()).collect::<Vec<_>>(), args.iter().any(|a| a == "--mmws-propensity"))?;
    m.common_support(support, compat)?;
    m.stratify(strata, None)?;
    let b = m.balance(None, compat)?;
    m.weights(estimand, true)?;
    let e = m.estimate(&[], compat)?;
    println!("cases: {} ({} set aside for missing values)", m.n(), m.n_missing);
    if let Some(p) = &m.propensity {
        println!("\nPropensity model");
        for c in &p.table {
            println!("  {:<16} {:>12.4} {:>10.4} {:>10.4} {:>8.4}", c.name, c.estimate, c.se, c.stat, c.p);
        }
    }
    println!("\nBalance of the score within strata: F = {:.6} on ({}, {}) d.f., p = {:.6}", b.f, b.df.0, b.df.1, b.p);
    for r in &b.rows {
        println!("  stratum {}: n0 {:>5} mean {:>9.4}   n1 {:>5} mean {:>9.4}", r.stratum, r.n0, r.mean0, r.n1, r.mean1);
    }
    println!("\nTreatment effect ({})", m.weights.as_ref().unwrap().estimand.label());
    for i in 0..e.coef.len() {
        println!("  {:<12} {:>10.4}  SE {:>8.4}  t {:>8.4}  p {:>7.4}   robust SE {:>8.4}  t {:>8.4}  p {:>7.4}", e.names[i], e.coef[i], e.se[i], e.t[i], e.p[i], e.se_robust[i], e.t_robust[i], e.p_robust[i]);
    }
    Ok(())
}

fn print_mi(r: &MiResult, mi: usize, seed: u64, title: &str) {
    println!("Multiple imputation: {mi} imputations from a multivariate normal model (EM converged in {} iterations; seed {seed})", r.em_iterations);
    if r.dropped > 0 {
        println!("{} cases set aside for a missing outcome or treatment", r.dropped);
    }
    for (n, k) in &r.missing {
        println!("  {:<16} {:>6} values imputed", n, k);
    }
    println!("\n{title}, pooled by Rubin's rules");
    for (label, rows) in [("model-based SEs", &r.model_based), ("robust SEs", &r.robust)] {
        println!("  with {label}");
        for (n, q) in r.names.iter().zip(rows.iter()) {
            println!("    {:<12} {:>10.4}  SE {:>8.4}  t {:>8.4}  df {:>10.1}  p {:>7.4}  FMI {:.4}", n, q[0], q[1], q[2], q[3], q[4], q[5]);
        }
    }
}
