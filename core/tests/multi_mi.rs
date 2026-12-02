//! Multiple imputation with a multivalued treatment against mmwsteps::mmws_multi_impute
//! (tests/make_golden_multi_mi.R): the EM estimates exactly, the pooled effects from 200
//! imputations within Monte Carlo error.
use openmmws::data;
use openmmws::impute::{em_mvn, mmws_multi_impute};
use openmmws::multi::MultiSupport;

#[test]
fn multi_mi_matches_mmwsteps() {
    let g: Vec<(String, f64)> = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/golden_multi_mi.csv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').map(|s| s.trim_matches('"')).collect();
            (f[0].to_string(), f[1].parse().unwrap())
        })
        .collect();
    let get = |k: &str| -> Vec<f64> { g.iter().filter(|x| x.0 == k).map(|x| x.1).collect() };
    let t = data::read_delimited(&std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/multi_mi.csv")).unwrap()).unwrap();
    let names: Vec<String> = ["pretest", "ses", "female"].iter().map(|s| s.to_string()).collect();
    let covs: Vec<Vec<f64>> = names.iter().map(|n| t.col(n).unwrap().to_vec()).collect();
    let (y, z) = (t.col("score").unwrap().to_vec(), t.col("program").unwrap().to_vec());
    let mut cols = vec![y.clone()];
    for l in [1.0, 2.0] {
        cols.push(z.iter().map(|v| if *v == l { 1.0 } else { 0.0 }).collect());
    }
    cols.extend(covs.iter().cloned());
    let (mu, s, _) = em_mvn(&cols, 1000, 1e-8).unwrap();
    for (a, b) in mu.iter().zip(get("mu")).chain(s.iter().zip(get("S"))) {
        assert!((a - b).abs() <= 1e-7 * b.abs().max(1.0), "EM {a} vs R {b}");
    }
    let r = mmws_multi_impute(&y, &z, &names, &covs, 200, 5, MultiSupport::Full, &[0], 1).unwrap();
    let (pooled, sd) = (get("pooled"), get("between_sd"));
    let p = r.names.len();
    for j in 0..p {
        let mc = sd[j] / 200f64.sqrt() * 2f64.sqrt();
        assert!((r.model_based[j][0] - pooled[j]).abs() < 5.0 * mc, "{}: {} vs R {} (MC SE {mc})", r.names[j], r.model_based[j][0], pooled[j]);
        assert!((r.model_based[j][1] / pooled[p + j] - 1.0).abs() < 0.05, "{}: SE {} vs R {}", r.names[j], r.model_based[j][1], pooled[p + j]);
        assert!((r.robust[j][1] / get("pooled_robust")[j] - 1.0).abs() < 0.05);
    }
}
