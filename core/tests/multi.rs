//! MMWS for a multivalued treatment against mmwsteps::mmws_multi (tests/make_golden_multi.R) on
//! the made-up three-category data, with the full range and with overlap and an adjusted model.
use openmmws::data;
use openmmws::multi::{mmws_multi, MultiSupport};
use std::collections::HashMap;

fn golden() -> HashMap<(String, String), Vec<f64>> {
    let t = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/golden_multi.csv")).unwrap();
    let mut m: HashMap<(String, String), Vec<f64>> = HashMap::new();
    for l in t.lines().skip(1) {
        let f: Vec<&str> = l.split(',').map(|s| s.trim_matches('"')).collect();
        m.entry((f[0].to_string(), f[1].to_string())).or_default().push(f[3].parse().unwrap());
    }
    m
}

fn close(case: &str, key: &str, got: &[f64], want: &[f64], tol: f64) {
    assert_eq!(got.len(), want.len(), "{case} {key}: length");
    for (i, (a, b)) in got.iter().zip(want).enumerate() {
        let d = (a - b).abs() / b.abs().max(1.0);
        assert!(d < tol, "{case} {key}[{i}]: rust {a} vs R {b}");
    }
}

#[test]
fn matches_mmwsteps_multi() {
    let g = golden();
    let t = data::read_delimited(&std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../mmwsteps/inst/extdata/multi/multi_sim.csv")).unwrap()).unwrap();
    let names: Vec<String> = ["pretest", "ses", "female"].iter().map(|s| s.to_string()).collect();
    let covs: Vec<Vec<f64>> = names.iter().map(|n| t.col(n).unwrap().to_vec()).collect();
    for (case, sup, k, adj) in [("F", MultiSupport::Full, 5, vec![]), ("O", MultiSupport::Overlap, 6, vec![0])] {
        let w = |key: &str| g[&(case.to_string(), key.to_string())].clone();
        let r = mmws_multi(t.col("score").unwrap(), t.col("program").unwrap(), &names, &covs, k, sup, &adj).unwrap();
        let ps: Vec<f64> = r.propensity.iter().map(|c| c.estimate).chain(r.propensity.iter().map(|c| c.se)).collect();
        close(case, "ps", &ps, &w("ps"), 1e-7);
        close(case, "score", &r.score.concat(), &w("score"), 1e-7);
        assert_eq!(r.keep.iter().filter(|&&b| b).count() as f64, w("keep")[0]);
        close(case, "weights", &r.weights, &w("weights"), 1e-9);
        let f: Vec<f64> = r.balance.iter().map(|b| b.f).chain(r.balance.iter().map(|b| b.p)).collect();
        close(case, "F", &f, &w("F"), 1e-6);
        let cb: Vec<f64> = r.covariate_balance.iter().flat_map(|c| [c.mean, c.sd, c.max_before, c.max_after].into_iter().chain(c.weighted.iter().copied())).collect();
        close(case, "covbal", &cb, &w("covbal"), 1e-8);
        let e = &r.estimate;
        let est: Vec<f64> = [&e.coef, &e.se, &e.p, &e.se_robust, &e.p_robust].iter().flat_map(|v| v.iter().copied()).collect();
        close(case, "est", &est, &w("est"), 1e-7);
    }
}
