//! Multiple imputation against mmwsteps (tests/make_golden_mi.R): the EM estimates exactly, and
//! the pooled treatment effect from 200 imputations within Monte Carlo error of R's.
use openmmws::impute::{em_mvn, mmws_impute, Steps};
use openmmws::{data, Estimand, SupportMethod};

fn golden() -> Vec<(String, f64)> {
    let t = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/golden_mi.csv")).unwrap();
    t.lines().skip(1).map(|l| {
        let f: Vec<&str> = l.split(',').map(|s| s.trim_matches('"')).collect();
        (f[0].to_string(), f[1].parse().unwrap())
    }).collect()
}

#[test]
fn em_and_pooled_effect_match_mmwsteps() {
    let t = data::read_delimited(&std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/nsw_mi.csv")).unwrap()).unwrap();
    let names: Vec<String> = ["age", "education", "black", "hispanic", "married", "nodegree", "re75", "re74"].iter().map(|s| s.to_string()).collect();
    let y = t.col("re78").unwrap().to_vec();
    let z = t.col("treat").unwrap().to_vec();
    let covs: Vec<Vec<f64>> = names.iter().map(|n| t.col(n).unwrap().to_vec()).collect();
    assert!(covs[1].iter().any(|v| v.is_nan()), "the test data should have missing values");
    let g = golden();
    let get = |k: &str| -> Vec<f64> { g.iter().filter(|x| x.0 == k).map(|x| x.1).collect() };
    let mut cols = vec![y.clone(), z.clone()];
    cols.extend(covs.iter().cloned());
    let (mu, s, it) = em_mvn(&cols, 1000, 1e-8).unwrap();
    // R stops after 19 iterations; with an absolute tolerance on earnings-scale covariances the last
    // few iterations only move rounding error, so the count is not compared exactly.
    assert!((it as f64 - get("iter")[0]).abs() <= 6.0, "{it} EM iterations, R took {}", get("iter")[0]);
    for (a, b) in mu.iter().zip(get("mu")) {
        assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "mean {a} vs R {b}");
    }
    for (a, b) in s.iter().zip(get("S")) {
        assert!((a - b).abs() <= 1e-7 * b.abs().max(1.0), "covariance {a} vs R {b}");
    }
    let st = Steps { propensity: vec![], mmws_propensity: false, support: SupportMethod::Full, strata: 5, estimand: Estimand::Ate, adjust: vec![], compat: false };
    let r = mmws_impute(&y, &z, &names, &covs, 200, &st, 1).unwrap();
    let (pooled, sd) = (get("pooled"), get("between_sd")[0]);
    let mc = sd / 200f64.sqrt();
    assert!((r.model_based[1][0] - pooled[0]).abs() < 5.0 * mc * 2f64.sqrt(), "pooled effect {} vs R {} (MC SE {mc})", r.model_based[1][0], pooled[0]);
    assert!((r.model_based[1][1] / pooled[1] - 1.0).abs() < 0.05, "pooled SE {} vs R {}", r.model_based[1][1], pooled[1]);
    assert!((r.robust[1][1] / get("pooled_robust")[1] - 1.0).abs() < 0.05);
    // reproducible from the seed
    let r2 = mmws_impute(&y, &z, &names, &covs, 3, &st, 7).unwrap();
    let r3 = mmws_impute(&y, &z, &names, &covs, 3, &st, 7).unwrap();
    assert_eq!(r2.estimates, r3.estimates);
}
