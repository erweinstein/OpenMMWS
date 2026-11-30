//! openmmws: run an MMWS analysis from the command line.
//!   openmmws DATA.csv --outcome Y --treatment Z --covariates X1,X2,... [--strata 5]
//!            [--support full|overlap|caliper] [--att] [--compat] [--mmws-propensity] [--describe]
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
    let sup = match arg(&args, "--support").as_deref() {
        Some("overlap") => SupportMethod::Overlap,
        Some("caliper") => SupportMethod::Caliper(0.2),
        _ => SupportMethod::Full,
    };
    m.common_support(sup, compat)?;
    m.stratify(arg(&args, "--strata").and_then(|s| s.parse().ok()).unwrap_or(5), None)?;
    let b = m.balance(None, compat)?;
    m.weights(if args.iter().any(|a| a == "--att") { Estimand::Att } else { Estimand::Ate }, true)?;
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
    println!("\nTreatment effect ({})", if m.weights.as_ref().unwrap().estimand == Estimand::Att { "ATT" } else { "ATE" });
    for i in 0..e.coef.len() {
        println!("  {:<12} {:>10.4}  SE {:>8.4}  t {:>8.4}  p {:>7.4}   robust SE {:>8.4}  t {:>8.4}  p {:>7.4}", e.names[i], e.coef[i], e.se[i], e.t[i], e.p[i], e.se_robust[i], e.t_robust[i], e.p_robust[i]);
    }
    Ok(())
}
