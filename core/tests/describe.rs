// Descriptive tables and backward removal against mmwsteps on the nsw_cps data
// (golden_describe.csv is written by tests/make_golden.R).
use openmmws::{data, describe, Mmws, SupportMethod};
use std::collections::HashMap;

fn golden() -> HashMap<String, Vec<f64>> {
    let t = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/golden_describe.csv")).unwrap();
    let mut m: HashMap<String, Vec<f64>> = HashMap::new();
    for l in t.lines().skip(1) {
        let f: Vec<&str> = l.split(',').map(|s| s.trim_matches('"')).collect();
        m.entry(f[1].to_string()).or_default().push(f[3].parse().unwrap());
    }
    m
}

fn close(key: &str, got: &[f64], want: &[f64], tol: f64) {
    assert_eq!(got.len(), want.len(), "{key}: length");
    for (i, (a, b)) in got.iter().zip(want).enumerate() {
        let d = (a - b).abs() / b.abs().max(1.0);
        assert!(d < tol, "{key}[{i}]: rust {a} vs R {b}");
    }
}

#[test]
fn descriptive_tables_and_backward_removal_match_mmwsteps() {
    let g = golden();
    let t = data::read_delimited(&std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../mmwsteps/inst/extdata/nsw_mmws.csv")).unwrap()).unwrap();
    let cn: Vec<String> = ["age", "education", "black", "hispanic", "married", "nodegree", "re75", "re74"].iter().map(|s| s.to_string()).collect();
    let cv: Vec<Vec<f64>> = cn.iter().map(|n| t.col(n).unwrap().to_vec()).collect();
    let mut all_names = vec!["re78".to_string(), "treat".to_string()];
    all_names.extend(cn.clone());
    let mut all_cols = vec![t.col("re78").unwrap().to_vec(), t.col("treat").unwrap().to_vec()];
    all_cols.extend(cv.clone());
    let d: Vec<f64> = describe::descriptives(&all_names, &all_cols).iter().flat_map(|r| [r.n as f64, r.min, r.max, r.mean, r.sd]).collect();
    close("desc", &d, &g["desc"], 1e-12);

    let mut m = Mmws::new(t.col("re78").unwrap(), t.col("treat").unwrap(), cn.clone(), cv.clone()).unwrap();
    m.propensity(&(0..8).collect::<Vec<_>>(), false).unwrap();
    m.common_support(SupportMethod::Caliper(0.2), false).unwrap();
    let disc: Vec<usize> = (0..8).filter(|&j| describe::is_discrete(&m.covariates[j])).collect();
    assert_eq!(disc, vec![2, 3, 4, 5]);
    for (compat, tag) in [(false, "d"), (true, "c")] {
        let (c, dd) = m.bivariate(&disc, compat);
        close(&format!("biv_cont_{tag}"), &c.iter().flat_map(|r| [r.mean_t, r.sd_t, r.mean_c, r.sd_c, r.diff, r.se, r.t, r.p]).collect::<Vec<_>>(), &g[&format!("biv_cont_{tag}")], 1e-8);
        close(&format!("biv_disc_{tag}"), &dd.iter().flat_map(|r| r.prop_treated.iter().zip(&r.prop_control).flat_map(|(a, b)| [*a, *b]).collect::<Vec<_>>()).collect::<Vec<_>>(), &g[&format!("biv_disc_{tag}")], 1e-12);
        close(&format!("biv_chi_{tag}"), &dd.iter().flat_map(|r| [r.chisq, r.p]).collect::<Vec<_>>(), &g[&format!("biv_chi_{tag}")], 1e-8);
        let rel: Vec<f64> = m.relative_descriptives(compat).iter().flat_map(|r| [r.1 as f64, r.2, r.3, r.4 as f64, r.5, r.6]).collect();
        close(&format!("rel_{tag}"), &rel, &g[&format!("rel_{tag}")], 1e-10);
        let (_, steps) = m.backward_removal(&[7, 6, 4, 5, 3], &[0, 1, 2], 0.05, compat).unwrap();
        let br: Vec<f64> = steps.iter().map(|s| s.0 as f64).chain(steps.iter().map(|s| s.1)).collect();
        close(&format!("br_{tag}"), &br, &g[&format!("br_{tag}")], 1e-8);
    }
    let tol: Vec<f64> = m.tolerance().unwrap().iter().flat_map(|r| [r.1, r.2]).collect();
    close("tol", &tol, &g["tol"], 1e-8);
}
