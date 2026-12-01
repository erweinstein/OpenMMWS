// Compares the Rust core with the R package mmwsteps on the nsw_cps data (golden_nsw.csv is
// written by tests/make_golden.R).
use openmmws::{data, Estimand, Mmws, SupportMethod};
use std::collections::HashMap;

fn golden() -> HashMap<(String, String), Vec<f64>> {
    let t = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/golden_nsw.csv")).unwrap();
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
fn matches_mmwsteps_on_nsw_cps() {
    let g = golden();
    let t = data::read_delimited(&std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../mmwsteps/inst/extdata/nsw_mmws.csv")).unwrap()).unwrap();
    let cn: Vec<String> = ["age", "education", "black", "hispanic", "married", "nodegree", "re75", "re74"].iter().map(|s| s.to_string()).collect();
    let cv: Vec<Vec<f64>> = cn.iter().map(|n| t.col(n).unwrap().to_vec()).collect();
    let cases = [("A", false, SupportMethod::Full, 5, Estimand::Ate, false), ("B", true, SupportMethod::Caliper(0.2), 10, Estimand::Att, true), ("C", false, SupportMethod::Overlap, 6, Estimand::Ate, true), ("E", false, SupportMethod::Full, 5, Estimand::Atc, false)];
    for (name, mmws_alg, sup, k, est, compat) in cases {
        let w = |key: &str| g[&(name.to_string(), key.to_string())].clone();
        let mut m = Mmws::new(t.col("re78").unwrap(), t.col("treat").unwrap(), cn.clone(), cv.clone()).unwrap();
        m.propensity(&(0..8).collect::<Vec<_>>(), mmws_alg).unwrap();
        let p = m.propensity.as_ref().unwrap();
        close(name, "ps_coef", &p.table.iter().map(|c| c.estimate).collect::<Vec<_>>(), &w("ps_coef"), 1e-6);
        // mmwsteps takes glm.fit()'s weights, from the step before the last (relative difference ~1e-5)
        close(name, "ps_se", &p.table.iter().map(|c| c.se).collect::<Vec<_>>(), &w("ps_se"), 1e-4);
        m.common_support(sup, compat).unwrap();
        let s = m.support.as_ref().unwrap();
        close(name, "support", &[s.keep.iter().filter(|k| **k).count() as f64, s.lower, s.upper], &w("support"), 1e-6);
        m.stratify(k, None).unwrap();
        let st = &m.strata.as_ref().unwrap().stratum;
        let counts: Vec<f64> = (1..=k).map(|j| st.iter().filter(|s| **s == Some(j)).count() as f64).collect();
        close(name, "strata", &counts, &w("strata"), 1e-12);
        let b = m.balance(None, compat).unwrap();
        close(name, "F", &[b.f, b.p], &w("F"), 1e-6);
        close(name, "bal_se", &b.rows.iter().map(|r| r.se.unwrap_or(-1.0)).collect::<Vec<_>>(), &w("bal_se"), 1e-6);
        close(name, "bal_p", &b.rows.iter().map(|r| r.p.unwrap_or(-1.0)).collect::<Vec<_>>(), &w("bal_p"), 1e-6);
        m.weights(est, true).unwrap();
        let wt: Vec<f64> = m.weights.as_ref().unwrap().table.iter().flat_map(|r| [r.1, r.3]).collect();
        close(name, "weights", &wt, &w("weights"), 1e-10);
        let e = m.estimate(&[], compat).unwrap();
        let ev: Vec<f64> = [e.coef.clone(), e.se.clone(), e.p.clone(), e.se_robust.clone(), e.p_robust.clone()].concat();
        close(name, "est", &ev, &w("est"), 1e-6);
        let sens: Vec<f64> = m.sensitivity(&e).unwrap().iter().flat_map(|r| r.to_vec()).collect();
        close(name, "sens", &sens, &w("sens"), 1e-6);
        let sc = m.score.clone().unwrap();
        close(name, "wbal_score", &m.weighted_balance(&sc, compat).unwrap(), &w("wbal_score"), 1e-6);
        let mut cont = Vec::new();
        for j in [0usize, 1, 6, 7] {
            cont.extend(m.weighted_balance(&m.covariates[j].clone(), compat).unwrap());
        }
        close(name, "wbal_cont", &cont, &w("wbal_cont"), 1e-6);
        let (mut disc, mut chi) = (Vec::new(), Vec::new());
        for j in [2usize, 3, 4, 5] {
            let (rows, c, p) = m.weighted_balance_discrete(&m.covariates[j].clone(), compat).unwrap();
            for r in rows {
                disc.extend([r.1, r.2]);
            }
            chi.extend([c, p]);
        }
        close(name, "wbal_disc", &disc, &w("wbal_disc"), 1e-6);
        close(name, "wbal_chi", &chi, &w("wbal_chi"), 1e-6);
        let bc = m.balance_check(&[2, 3, 4, 5], compat).unwrap();
        let counts: Vec<f64> = bc.counts.iter().map(|&c| c as f64).chain([bc.green as u8 as f64]).collect();
        assert_eq!(counts, w("wbal_counts"), "{name}: balance-check counts and light");
    }
}
