//! OpenMMWS: marginal mean weighting through stratification (Hong, 2010), step by step, as in
//! the MMWS 2.4 program. The interface is Rust (Dioxus, compiled to WebAssembly) and every
//! computation is done by the `openmmws-core` crate in the browser, so the web version needs no
//! server beyond one that serves its files.

use dioxus::prelude::*;
use openmmws::check::BalanceCheck;
use openmmws::data::Table;
use openmmws::dist::p_norm_as;
use openmmws::impute::{mmws_impute, Steps};
use openmmws::impute::mmws_multi_impute;
use openmmws::multi::{fmt_level, mmws_multi, MultiResult, MultiSupport};
use openmmws::{describe, io, Estimand, Estimate, Mmws, SupportMethod};
use std::rc::Rc;

const CSS: Asset = asset!("/assets/main.css");
const NSW: &str = include_str!("../../mmwsteps/inst/extdata/nsw_mmws.csv");
const TUTORING: &str = include_str!("../../mmwsteps/inst/extdata/tutoring/tutoring_practice.csv");
const MULTI: &str = include_str!("../../mmwsteps/inst/extdata/multi/multi_sim.csv");

fn main() {
    dioxus::launch(App);
}

// ---------------------------------------------------------------------------------------------
// state

#[derive(Clone, Copy, PartialEq, Debug)]
enum Role {
    Unused,
    Id,
    Outcome,
    Treatment,
    Important,
    Other,
    Score,
}

const ROLES: [(Role, &str); 7] = [
    (Role::Unused, "Unused"),
    (Role::Id, "ID"),
    (Role::Outcome, "Outcome"),
    (Role::Treatment, "Treatment"),
    (Role::Important, "Covariate: important"),
    (Role::Other, "Covariate: other"),
    (Role::Score, "Bal. score (own logit)"),
];

#[derive(Clone, PartialEq)]
struct Out {
    step: u8,
    title: String,
    html: String,
}

const STEPS: [&str; 7] = ["Data and variables", "Propensity score", "Common support", "Strata", "Weights and balance", "Treatment effect", "Sensitivity analysis"];

/// Every signal of the app, passed by value (signals are Copy).
#[derive(Clone, Copy, PartialEq)]
struct S {
    table: Signal<Option<Rc<Table>>>,
    fname: Signal<String>,
    roles: Signal<Vec<Role>>,
    disc: Signal<Vec<bool>>,
    compat: Signal<bool>,
    alg: Signal<bool>,
    step: Signal<u8>,
    mm: Signal<Option<Mmws>>,
    rows: Signal<Vec<usize>>,
    outs: Signal<Vec<Out>>,
    support: Signal<u8>,
    cal: Signal<f64>,
    k: Signal<usize>,
    cuts: Signal<String>,
    balvar: Signal<usize>,
    estimand: Signal<u8>,
    adjust: Signal<Vec<bool>>,
    light1: Signal<Option<bool>>,
    light2: Signal<Option<bool>>,
    status: Signal<String>,
    thr: Signal<f64>,
    est: Signal<Option<Estimate>>,
    dialog: Signal<u8>,
    mi_m: Signal<usize>,
    mi_seed: Signal<u64>,
    msup: Signal<bool>,
    /// covariates chosen for covariance adjustment in the multivalued outcome model (names)
    madj: Signal<Vec<String>>,
    multi: Signal<Option<(Vec<String>, MultiResult)>>,
}

// ---------------------------------------------------------------------------------------------
// formatting

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}
fn f4(x: f64) -> String {
    if x.is_nan() { String::new() } else { format!("{x:.4}") }
}
fn f6(x: f64) -> String {
    if x.is_nan() { "not a number".into() } else { format!("{x:.6}") }
}
/// An HTML table: `head` is the header row; the first column is left-aligned.
fn tbl(head: &[&str], rows: &[Vec<String>]) -> String {
    let mut h = String::from("<table class=\"tbl\"><thead><tr>");
    for c in head {
        h += &format!("<th>{c}</th>");
    }
    h += "</tr></thead><tbody>";
    for r in rows {
        h += "<tr>";
        for (j, c) in r.iter().enumerate() {
            if j == 0 { h += &format!("<td class=\"lbl\">{c}</td>") } else { h += &format!("<td>{c}</td>") }
        }
        h += "</tr>";
    }
    h + "</tbody></table>"
}
fn note(s: &str) -> String {
    format!("<p class=\"note\">{s}</p>")
}

// ---------------------------------------------------------------------------------------------
// files

fn download_text(name: &str, mime: &str, text: &str) {
    use base64::Engine;
    download_b64(name, mime, &base64::engine::general_purpose::STANDARD.encode(text.as_bytes()));
}
fn download_b64(name: &str, mime: &str, b64: &str) {
    let js = format!(
        "const s = atob({b}); const u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); const bl = new Blob([u], {{type: {m}}}); const a = document.createElement('a'); a.href = URL.createObjectURL(bl); a.download = {n}; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000);",
        b = js_str(b64),
        m = js_str(mime),
        n = js_str(name)
    );
    let _ = document::eval(&js);
}
fn js_str(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o += "\\\"",
            '\\' => o += "\\\\",
            '\n' => o += "\\n",
            '\r' => o += "\\r",
            c if (c as u32) < 0x20 => o += &format!("\\u{:04x}", c as u32),
            c => o.push(c),
        }
    }
    o + "\""
}

// ---------------------------------------------------------------------------------------------
// the analysis

fn add_out(mut s: S, step: u8, title: &str, html: String) {
    s.outs.write().push(Out { step, title: title.to_string(), html });
}

fn say(mut s: S, msg: impl Into<String>) {
    s.status.set(msg.into());
}

/// Columns in each role (indices into the data table).
fn role_cols(s: S, r: Role) -> Vec<usize> {
    s.roles.read().iter().enumerate().filter(|(_, x)| **x == r).map(|(i, _)| i).collect()
}
fn cov_cols(s: S) -> Vec<usize> {
    s.roles.read().iter().enumerate().filter(|(_, x)| matches!(x, Role::Important | Role::Other)).map(|(i, _)| i).collect()
}
/// Positions in the covariate list of the discrete, important and other covariates.
fn cov_pos(s: S, pick: impl Fn(usize) -> bool) -> Vec<usize> {
    cov_cols(s).iter().enumerate().filter(|(_, &c)| pick(c)).map(|(p, _)| p).collect()
}
fn disc_pos(s: S) -> Vec<usize> {
    let d = s.disc.read().clone();
    cov_pos(s, |c| d[c])
}

/// The analysis sample: cases with the outcome, treatment, covariates (and own score) observed.
fn sample(s: S) -> Result<(Mmws, Vec<usize>, Option<Vec<f64>>), String> {
    let t = s.table.read().clone().ok_or("Open a data file first (File menu).")?;
    let y = role_cols(s, Role::Outcome);
    let z = role_cols(s, Role::Treatment);
    let sc = role_cols(s, Role::Score);
    let cv = cov_cols(s);
    if y.len() != 1 || z.len() != 1 {
        return Err("Choose one outcome and one treatment (Data and variables).".into());
    }
    if cv.is_empty() {
        return Err("Choose at least one covariate.".into());
    }
    if sc.len() > 1 {
        return Err("Choose at most one balancing score.".into());
    }
    let ncat = treatment_levels(s).len();
    if ncat > 2 {
        return Err(format!("The treatment has {ncat} categories: use \u{201c}Run MMWS for a multivalued treatment\u{201d} in step 1 (Data and variables)."));
    }
    let need: Vec<usize> = [y[0], z[0]].into_iter().chain(cv.iter().copied()).chain(sc.iter().copied()).collect();
    let n = t.cols[0].len();
    let rows: Vec<usize> = (0..n).filter(|&i| need.iter().all(|&c| !t.cols[c][i].is_nan())).collect();
    if rows.len() < 10 {
        return Err("Fewer than 10 cases have every variable observed.".into());
    }
    let pick = |c: usize| -> Vec<f64> { rows.iter().map(|&i| t.cols[c][i]).collect() };
    let m = Mmws::new(&pick(y[0]), &pick(z[0]), cv.iter().map(|&c| t.names[c].clone()).collect(), cv.iter().map(|&c| pick(c)).collect())?;
    let score = sc.first().map(|&c| pick(c));
    Ok((m, rows, score))
}

fn reset_analysis(mut s: S) {
    s.mm.set(None);
    s.est.set(None);
    s.light1.set(None);
    s.light2.set(None);
    s.multi.set(None);
}

fn load_table(mut s: S, name: &str, t: Table, preset: &[(&str, Role)]) {
    let n = t.cols.first().map(|c| c.len()).unwrap_or(0);
    let k = t.names.len();
    let mut roles = vec![Role::Unused; k];
    for (nm, r) in preset {
        if let Some(j) = t.names.iter().position(|x| x == nm) {
            roles[j] = *r;
        }
    }
    let disc = t.cols.iter().map(|c| describe::is_discrete(c) && c.iter().any(|v| !v.is_nan())).collect();
    s.roles.set(roles);
    s.disc.set(disc);
    s.fname.set(name.to_string());
    s.table.set(Some(Rc::new(t)));
    s.outs.set(vec![]);
    s.step.set(1);
    s.cuts.set(String::new());
    reset_analysis(s);
    say(s, format!("Opened {name}: {n} cases, {k} variables. Give each variable its role."));
}

fn open_example(s: S, which: &str) {
    let (name, text, preset): (&str, &str, Vec<(&str, Role)>) = if which == "nsw" {
        (
            "nsw_cps (NSW treated and CPS comparison group)",
            NSW,
            vec![
                ("re78", Role::Outcome),
                ("treat", Role::Treatment),
                ("age", Role::Important),
                ("education", Role::Important),
                ("black", Role::Important),
                ("hispanic", Role::Important),
                ("married", Role::Important),
                ("nodegree", Role::Important),
                ("re75", Role::Important),
                ("re74", Role::Important),
            ],
        )
    } else if which == "multi" {
        (
            "multi_sim (made-up data, three programs)",
            MULTI,
            vec![("id", Role::Id), ("score", Role::Outcome), ("program", Role::Treatment), ("pretest", Role::Important), ("ses", Role::Important), ("female", Role::Important)],
        )
    } else {
        (
            "tutoring_practice (made-up data)",
            TUTORING,
            vec![("id", Role::Id), ("posttest", Role::Outcome), ("tutor", Role::Treatment), ("pretest", Role::Important), ("female", Role::Important), ("urban", Role::Important), ("age", Role::Important)],
        )
    };
    match openmmws::data::read_delimited(text) {
        Ok(t) => load_table(s, name, t, &preset),
        Err(e) => say(s, e),
    }
}

fn need_mm(s: S) -> Option<Mmws> {
    let m = s.mm.read().clone();
    if m.is_none() {
        say(s, "Estimate the propensity score first (step 2).");
    }
    m
}

// step 1 ---------------------------------------------------------------------------------------

fn show_descriptives(s: S) {
    let Some(t) = s.table.read().clone() else { return };
    let used: Vec<usize> = s.roles.read().iter().enumerate().filter(|(_, r)| !matches!(r, Role::Unused | Role::Id)).map(|(i, _)| i).collect();
    if used.is_empty() {
        return say(s, "Give the variables their roles first.");
    }
    let names: Vec<String> = used.iter().map(|&c| t.names[c].clone()).collect();
    let cols: Vec<Vec<f64>> = used.iter().map(|&c| t.cols[c].clone()).collect();
    let rows: Vec<Vec<String>> = describe::descriptives(&names, &cols).iter().map(|r| vec![esc(&r.name), r.n.to_string(), f4(r.min), f4(r.max), f4(r.mean), f4(r.sd)]).collect();
    add_out(s, 1, "Original descriptive statistics", tbl(&["Variable", "N", "Minimum", "Maximum", "Mean", "Std. Deviation"], &rows));
}

fn show_bivariate(s: S) {
    let (m, rows, _) = match sample(s) {
        Ok(x) => x,
        Err(e) => return say(s, e),
    };
    let compat = *s.compat.read();
    let (c, d) = m.bivariate(&disc_pos(s), compat);
    let mut h = String::from("<h4>Between-treatment group difference in continuous covariates</h4>");
    let r: Vec<Vec<String>> = c.iter().map(|r| vec![esc(&r.name), f4(r.mean_t), f4(r.sd_t), f4(r.mean_c), f4(r.sd_c), f4(r.diff), f4(r.se), f4(r.t), f4(r.p)]).collect();
    h += &tbl(&["Covariate", "Treated mean", "Treated SD", "Control mean", "Control SD", "Mean difference", "Standard error", "t", "p"], &r);
    if !d.is_empty() {
        h += "<h4>Between-treatment group difference in discrete covariates</h4>";
        let mut r = Vec::new();
        for v in &d {
            for (i, cat) in v.categories.iter().enumerate() {
                r.push(vec![if i == 0 { esc(&v.name) } else { String::new() }, format!("{cat}"), f4(v.prop_treated[i]), f4(v.prop_control[i]), if i == 0 { f4(v.chisq) } else { String::new() }, if i == 0 { f4(v.p) } else { String::new() }]);
            }
        }
        h += &tbl(&["Covariate", "Category", "Proportion treated", "Proportion control", "&chi;<sup>2</sup>", "p"], &r);
    }
    h += &note(&format!(
        "{} cases with every variable observed. {}",
        rows.len(),
        if compat { "MMWS 2.4: t on n<sub>1</sub> + n<sub>0</sub> &minus; 2 d.f. with Welch's SE; chi-square p by the Wilson&ndash;Hilferty approximation." } else { "Welch's t test; Pearson's chi-square (exact p)." }
    ));
    add_out(s, 1, "Bivariate statistics (before weighting)", h);
}

fn show_tolerance(s: S) {
    let (m, _, _) = match sample(s) {
        Ok(x) => x,
        Err(e) => return say(s, e),
    };
    match m.tolerance() {
        Ok(t) => {
            let r: Vec<Vec<String>> = t.iter().map(|(n, r2, tol)| vec![esc(n), f4(*r2), f4(*tol)]).collect();
            add_out(s, 1, "Tolerance table", tbl(&["Covariate", "R<sup>2</sup> on the other covariates", "Tolerance (1 &minus; R<sup>2</sup>)"], &r) + &note("A tolerance near 0 means the covariate is nearly a combination of the others."));
        }
        Err(e) => say(s, e),
    }
}

fn do_backward(mut s: S) {
    let (m, _, _) = match sample(s) {
        Ok(x) => x,
        Err(e) => return say(s, e),
    };
    let cols = cov_cols(s);
    let roles = s.roles.read().clone();
    let imp: Vec<usize> = (0..cols.len()).filter(|&p| roles[cols[p]] == Role::Important).collect();
    let oth: Vec<usize> = (0..cols.len()).filter(|&p| roles[cols[p]] == Role::Other).collect();
    if oth.is_empty() {
        return say(s, "Mark the candidates for removal as \u{201c}Covariate: other\u{201d} first.");
    }
    let thr = *s.thr.read();
    match m.backward_removal(&oth, &imp, thr, *s.compat.read()) {
        Ok((_, steps)) => {
            let r: Vec<Vec<String>> = steps.iter().enumerate().map(|(i, (p, pv))| vec![(i + 1).to_string(), esc(&m.covariate_names[*p]), f4(*pv)]).collect();
            let mut h = if r.is_empty() { note("No covariate was removed: every \u{201c}other\u{201d} covariate has p below the threshold.") } else { tbl(&["Step", "Removed", "p"], &r) };
            h += &note(&format!(
                "Least squares of the outcome on the treatment, the important covariates and the remaining other covariates; the other covariate with the largest p is removed while p &ge; {thr}. This selects covariates by their association with the <em>outcome</em> (as MMWS 2.4 does), not with the treatment. Removed covariates are set to Unused."
            ));
            add_out(s, 1, "Backward removal of other covariates", h);
            let mut rl = s.roles.write();
            for (p, _) in &steps {
                rl[cols[*p]] = Role::Unused;
            }
            drop(rl);
            reset_analysis(s);
            say(s, format!("Backward removal: {} covariate(s) removed.", steps.len()));
        }
        Err(e) => say(s, e),
    }
}

/// The treatment's categories, when one treatment is chosen.
fn treatment_levels(s: S) -> Vec<f64> {
    let z = role_cols(s, Role::Treatment);
    let Some(t) = s.table.read().clone() else { return vec![] };
    if z.len() != 1 {
        return vec![];
    }
    let mut v: Vec<f64> = t.cols[z[0]].iter().copied().filter(|x| !x.is_nan()).collect();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v.dedup();
    v
}

/// MMWS for a multivalued treatment (Hong, 2012): every step at once, with strata and weights for
/// each treatment category.
fn run_multi(s: S) {
    let Some(t) = s.table.read().clone() else { return say(s, "Open a data file first (File menu).") };
    let (y, z, cv) = (role_cols(s, Role::Outcome), role_cols(s, Role::Treatment), cov_cols(s));
    if y.len() != 1 || z.len() != 1 || cv.is_empty() {
        return say(s, "Choose one outcome, one treatment and at least one covariate.");
    }
    let names: Vec<String> = cv.iter().map(|&c| t.names[c].clone()).collect();
    let covs: Vec<Vec<f64>> = cv.iter().map(|&c| t.cols[c].clone()).collect();
    let k = (*s.k.read()).max(1);
    let sup = if *s.msup.read() { MultiSupport::Overlap } else { MultiSupport::Full };
    let adj: Vec<usize> = s.madj.read().iter().filter_map(|a| names.iter().position(|n| n == a)).collect();
    let r = match mmws_multi(&t.cols[y[0]], &t.cols[z[0]], &names, &covs, k, sup, &adj) {
        Ok(r) => r,
        Err(e) => return say(s, format!("Not computable: {e}.")),
    };
    let lv: Vec<String> = r.levels.iter().map(|v| fmt_level(*v)).collect();
    let ps: Vec<Vec<String>> = r.propensity.iter().map(|c| vec![esc(&fmt_level(c.category)), esc(&c.name), f4(c.estimate), f4(c.se), f4(c.z), f4(c.p)]).collect();
    let mut h = String::from("<h3>Multinomial propensity model</h3>");
    h += &tbl(&["Category", "Variable", "Coefficient", "SE", "z", "p"], &ps);
    h += &note(&format!("Multinomial logistic regression of the treatment on the covariates (maximum likelihood, {} iterations); category {} is the reference.", r.iterations, esc(&lv[0])));
    let nk = r.keep.iter().filter(|&&b| b).count();
    if let Some(bd) = &r.bounds {
        let rows: Vec<Vec<String>> = lv.iter().zip(bd).map(|(l, (lo, hi))| vec![esc(l), f4(*lo), f4(*hi)]).collect();
        h += "<h3>Common support</h3>";
        h += &tbl(&["Score for category", "Lower", "Upper"], &rows);
        h += &note(&format!("{nk} of {} cases have every category\u{2019}s score within every group\u{2019}s range of it.", r.rows.len()));
    }
    h += "<h3>Balance of each category\u{2019}s score within its strata</h3>";
    let br: Vec<Vec<String>> = r.balance.iter().map(|b| vec![esc(&fmt_level(b.category)), f6(b.f), format!("({}, {})", b.df.0, b.df.1), f6(b.p)]).collect();
    h += &tbl(&["Category", "F", "d.f.", "p"], &br);
    h += &note(&format!(
        "For each category, the {nk} cases are cut into {k} strata of the logit of their score for that category, and MMWS\u{2019}s F-test compares the score of those who received the category with the others\u{2019} within strata.{}",
        if r.empty_cells > 0 { format!(" <b>{} strata have nobody who received their category</b>; fewer strata may help.", r.empty_cells) } else { String::new() }
    ));
    h += "<h3>Weights</h3>";
    let mut wr = Vec::new();
    for (l, tab) in lv.iter().zip(&r.weight_table) {
        for (st, (n, nz, w)) in tab.iter().enumerate() {
            wr.push(vec![esc(l), (st + 1).to_string(), n.to_string(), nz.to_string(), if *nz > 0 { f4(*w) } else { String::new() }]);
        }
    }
    h += &tbl(&["Category", "Stratum", "n", "n (category)", "Weight"], &wr);
    h += &note("A case that received category z gets the weight n<sub>s</sub> &middot; Pr(Z = z) / n<sub>z,s</sub> from its stratum s on the score for z, so each weighted group has the composition of the whole sample (Hong, 2012).");
    h += "<h3>Covariate balance</h3>";
    let mut head: Vec<String> = vec!["Covariate".into(), "Mean".into(), "SD".into(), "Largest difference before".into(), "after".into()];
    head.extend(lv.iter().map(|l| format!("Weighted mean ({})", esc(l))));
    let cr: Vec<Vec<String>> = r.covariate_balance.iter().map(|c| [esc(&c.name), f4(c.mean), f4(c.sd), f4(c.max_before), f4(c.max_after)].into_iter().chain(c.weighted.iter().map(|v| f4(*v))).collect()).collect();
    h += &tbl(&head.iter().map(|x| x.as_str()).collect::<Vec<_>>(), &cr);
    h += &note("The largest distance of a group\u{2019}s mean from the mean of the analysis sample, in SDs of the sample, before and after weighting.");
    h += "<h3>Treatment effects</h3>";
    let e = &r.estimate;
    let er: Vec<Vec<String>> = (0..e.names.len()).map(|i| vec![esc(&e.names[i]), f4(e.coef[i]), f4(e.se[i]), f4(e.t[i]), f4(e.p[i]), f4(e.se_robust[i]), f4(e.t_robust[i]), f4(e.p_robust[i])]).collect();
    h += &tbl(&["Variable", "Coefficient", "SE (model-based)", "t", "p", "SE (robust)", "t", "p"], &er);
    h += &note(&format!("Weighted least squares of the outcome on indicators of the categories other than {}{}, {} cases; t on {} d.f.; robust SEs: the sandwich (HC0). Each coefficient estimates the average effect of that category against {}.", esc(&lv[0]), if adj.is_empty() { String::new() } else { format!(", adjusted for {}", esc(&adj.iter().map(|&a| names[a].as_str()).collect::<Vec<_>>().join(", "))) }, e.n, e.df, esc(&lv[0])));
    add_out(s, 1, "MMWS for a multivalued treatment", h);
    let mut sm = s;
    sm.multi.set(Some((names.clone(), r)));
    say(s, "MMWS for a multivalued treatment done.");
}

/// Multiple imputation with a multivalued treatment: impute, run the multivalued analysis on each
/// completed data set with the current settings, pool by Rubin's rules.
fn run_multi_impute(s: S) {
    let Some(t) = s.table.read().clone() else { return say(s, "Open a data file first (File menu).") };
    let (y, z, cv) = (role_cols(s, Role::Outcome), role_cols(s, Role::Treatment), cov_cols(s));
    if y.len() != 1 || z.len() != 1 || cv.is_empty() {
        return say(s, "Choose one outcome, one treatment and at least one covariate.");
    }
    let names: Vec<String> = cv.iter().map(|&c| t.names[c].clone()).collect();
    let covs: Vec<Vec<f64>> = cv.iter().map(|&c| t.cols[c].clone()).collect();
    let k = (*s.k.read()).max(1);
    let sup = if *s.msup.read() { MultiSupport::Overlap } else { MultiSupport::Full };
    let adj: Vec<usize> = s.madj.read().iter().filter_map(|a| names.iter().position(|n| n == a)).collect();
    let (m, seed) = (*s.mi_m.read(), *s.mi_seed.read());
    match mmws_multi_impute(&t.cols[y[0]], &t.cols[z[0]], &names, &covs, m, k, sup, &adj, seed) {
        Ok(r) => {
            let row = |n: &str, q: &[f64; 6]| vec![esc(n), f4(q[0]), f4(q[1]), f4(q[2]), format!("{:.1}", q[3]), f4(q[4]), f4(q[5])];
            let head = ["Variable", "Coefficient", "SE", "t", "d.f.", "p", "FMI"];
            let mut h = String::from("<h3>With model-based SEs</h3>");
            h += &tbl(&head, &r.names.iter().zip(&r.model_based).map(|(n, q)| row(n, q)).collect::<Vec<_>>());
            h += "<h3>With robust SEs</h3>";
            h += &tbl(&head, &r.names.iter().zip(&r.robust).map(|(n, q)| row(n, q)).collect::<Vec<_>>());
            let imp: Vec<Vec<String>> = r.missing.iter().map(|(n, k)| vec![esc(n), k.to_string()]).collect();
            h += &tbl(&["Variable", "Values imputed"], &imp);
            h += &note(&format!(
                "{m} imputations (seed {seed}) from a multivariate normal model of the outcome, indicators of the treatment categories and the covariates, fitted by EM ({} iterations); each draws the mean and covariance matrix from their approximate posterior, then the missing values. The multivalued analysis ({k} strata per category, {}) was run on each completed data set and the results pooled by Rubin\u{2019}s rules. FMI: fraction of missing information.{}",
                r.em_iterations,
                if sup == MultiSupport::Overlap { "common support" } else { "full range" },
                if r.dropped > 0 { format!(" {} cases missing the outcome or treatment were set aside.", r.dropped) } else { String::new() }
            ));
            add_out(s, 1, "Multivalued treatment: effects pooled over multiple imputations", h);
            say(s, format!("Pooled over {m} imputations."));
        }
        Err(e) => say(s, format!("Multiple imputation not computable: {e}.")),
    }
}

/// The data with, for each treatment category z, the stratum and logit score on z's score, and
/// the weight (cases outside the analysis blank).
fn save_multi(s: S, sav: bool) {
    let Some(t) = s.table.read().clone() else { return say(s, "Open a data file first.") };
    let Some((_, r)) = s.multi.read().clone() else { return say(s, "Run MMWS for a multivalued treatment first.") };
    let n = t.cols[0].len();
    let mut names = t.names.clone();
    let mut cols = t.cols.clone();
    let mut add = |base: String, v: Vec<f64>| {
        let mut nm = base.clone();
        let mut k = 1;
        while names.contains(&nm) {
            nm = format!("{base}_{k}");
            k += 1;
        }
        names.push(nm);
        cols.push(v);
    };
    let spread = |f: &dyn Fn(usize) -> f64| -> Vec<f64> {
        let mut v = vec![f64::NAN; n];
        for (pos, &i) in r.rows.iter().enumerate() {
            v[i] = f(pos);
        }
        v
    };
    for (j, l) in r.levels.iter().enumerate() {
        let lab = fmt_level(*l);
        add(format!("stratum_{lab}"), spread(&|p| r.strata[j][p].map_or(f64::NAN, |x| x as f64)));
        add(format!("eta_{lab}"), spread(&|p| r.score[j][p]));
    }
    add("mmws_wgt".into(), spread(&|p| if r.weights[p] > 0.0 { r.weights[p] } else { f64::NAN }));
    let out = Table { names, cols };
    let stem = s.fname.read().split([' ', '.']).next().unwrap_or("data").to_string();
    if sav {
        use base64::Engine;
        download_b64(&format!("{stem}_mmws_multi.sav"), "application/octet-stream", &base64::engine::general_purpose::STANDARD.encode(io::write_sav(&out)));
    } else {
        download_text(&format!("{stem}_mmws_multi.csv"), "text/csv", &io::write_csv(&out));
    }
    say(s, "Saved the data with, for each category z, stratum_z and eta_z (its stratum on z\u{2019}s score, and that score\u{2019}s logit), and mmws_wgt (the weight); cases outside the analysis are blank.");
}

// step 2 ---------------------------------------------------------------------------------------

fn run_propensity(mut s: S) {
    let (mut m, rows, score) = match sample(s) {
        Ok(x) => x,
        Err(e) => return say(s, e),
    };
    let compat = *s.compat.read();
    let mut h = String::new();
    if let Some(sc) = score {
        if let Err(e) = m.set_score(sc) {
            return say(s, e);
        }
        h += &note("The balancing score is the variable with the role \u{201c}Bal. score\u{201d}; no propensity model was fitted.");
    } else {
        let all: Vec<usize> = (0..m.covariates.len()).collect();
        if let Err(e) = m.propensity(&all, *s.alg.read()) {
            return say(s, e);
        }
        let p = m.propensity.as_ref().unwrap();
        let r: Vec<Vec<String>> = p
            .table
            .iter()
            .enumerate()
            .map(|(i, c)| {
                // MMWS 2.4 prints z (z\u{b2} for the intercept) and p from z\u{b2} taken as z
                let (wald, pv) = if compat { (if i == 0 { c.stat * c.stat } else { c.stat }, p_norm_as(c.stat * c.stat)) } else { (c.stat, c.p) };
                vec![esc(&c.name), f4(c.estimate), f4(c.se), f4(wald), f4(pv)]
            })
            .collect();
        h += &tbl(&["Variable", "Coefficient", "Standard error", if compat { "Wald" } else { "z" }, "p"], &r);
        h += &note(&if p.mmws_algorithm {
            if p.converged {
                format!("MMWS 2.4's algorithm (fitted probabilities clipped to [0.01, 0.99] on every iteration) converged after {} iterations.", p.iterations)
            } else {
                "MMWS 2.4's algorithm did 1000 iterations without converging (\u{201c}Did 1000 iterations. Stopping\u{201d}): with many extreme probabilities the clipping keeps it from settling. Use maximum likelihood (Options) for the correct estimates.".to_string()
            }
        } else {
            format!("Logistic regression by maximum likelihood (converged: {}, {} iterations).", if p.converged { "yes" } else { "no" }, p.iterations)
        });
        if compat {
            h += &note("MMWS 2.4 compatibility: the p column takes z\u{b2} as if it were z (so p is too small when |z| &gt; 1), as MMWS 2.4 prints it; compute p from z for the correct value.");
        }
    }
    let total = s.table.read().as_ref().map(|t| t.cols[0].len()).unwrap_or(0);
    h += &note(&format!("{} cases with every variable observed ({} set aside for missing values). Balancing score: the logit of the propensity score.", rows.len(), total - rows.len()));
    s.mm.set(Some(m));
    s.rows.set(rows);
    s.est.set(None);
    s.light1.set(None);
    s.light2.set(None);
    s.cuts.set(String::new());
    add_out(s, 2, "Propensity score model", h);
    say(s, "Propensity score estimated. Next: common support.");
}

// step 3 ---------------------------------------------------------------------------------------

/// Histograms of the score for the two groups (treated above the axis, controls below, each
/// scaled to its own total), with vertical lines at `lines` (class `cls`).
fn hist_svg(score: &[f64], z: &[f64], keep: &[bool], lines: &[f64], cls: &str) -> String {
    let (w, h, ml, mb) = (620.0, 240.0, 40.0, 28.0);
    let idx: Vec<usize> = (0..score.len()).filter(|&i| keep[i]).collect();
    if idx.is_empty() {
        return String::new();
    }
    let mut lo = idx.iter().map(|&i| score[i]).fold(f64::INFINITY, f64::min);
    let mut hi = idx.iter().map(|&i| score[i]).fold(f64::NEG_INFINITY, f64::max);
    for &l in lines {
        if l.is_finite() {
            lo = lo.min(l);
            hi = hi.max(l);
        }
    }
    let pad = (hi - lo).max(1e-9) * 0.03;
    lo -= pad;
    hi += pad;
    let nb = 40usize;
    let bw = (hi - lo) / nb as f64;
    let mut cnt = [vec![0f64; nb], vec![0f64; nb]];
    let mut tot = [0f64; 2];
    for &i in &idx {
        let b = (((score[i] - lo) / bw) as usize).min(nb - 1);
        let g = (z[i] == 1.0) as usize;
        cnt[g][b] += 1.0;
        tot[g] += 1.0;
    }
    let share = |g: usize, b: usize| if tot[g] > 0.0 { cnt[g][b] / tot[g] } else { 0.0 };
    let mx = (0..nb).map(|b| share(0, b).max(share(1, b))).fold(0.0, f64::max).max(1e-9);
    let mid = (h - mb) / 2.0 + 6.0;
    let half = (h - mb) / 2.0 - 8.0;
    let xs = |v: f64| ml + (v - lo) / (hi - lo) * (w - ml - 10.0);
    let mut o = format!("<svg class=\"chart hist\" viewBox=\"0 0 {w} {h}\" role=\"img\" aria-label=\"Histogram of the balancing score by treatment group\">");
    for b in 0..nb {
        let x0 = xs(lo + b as f64 * bw);
        let x1 = xs(lo + (b + 1) as f64 * bw);
        let h1 = share(1, b) / mx * half;
        let h0 = share(0, b) / mx * half;
        if h1 > 0.0 {
            o += &format!("<rect class=\"bar1\" x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\"><title>treated: {} cases</title></rect>", x0 + 0.5, mid - h1, (x1 - x0 - 1.0).max(0.5), h1, cnt[1][b]);
        }
        if h0 > 0.0 {
            o += &format!("<rect class=\"bar0\" x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\"><title>control: {} cases</title></rect>", x0 + 0.5, mid, (x1 - x0 - 1.0).max(0.5), h0, cnt[0][b]);
        }
    }
    o += &format!("<line class=\"axis\" x1=\"{ml}\" x2=\"{}\" y1=\"{mid}\" y2=\"{mid}\"/>", w - 10.0);
    for &l in lines {
        if l.is_finite() {
            let x = xs(l);
            o += &format!("<line class=\"{cls}\" x1=\"{x:.1}\" x2=\"{x:.1}\" y1=\"6\" y2=\"{}\"/>", h - mb + 4.0);
        }
    }
    // axis ticks
    let step = nice_step((hi - lo) / 6.0);
    let mut t = (lo / step).ceil() * step;
    while t <= hi {
        let x = xs(t);
        o += &format!("<line class=\"grid\" x1=\"{x:.1}\" x2=\"{x:.1}\" y1=\"{}\" y2=\"{}\"/><text class=\"tick\" x=\"{x:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text>", h - mb + 4.0, h - mb + 8.0, h - 8.0, trim_num(t));
        t += step;
    }
    o += &format!("<text class=\"lab\" x=\"4\" y=\"16\">treated</text><text class=\"lab\" x=\"4\" y=\"{}\">control</text>", h - mb - 2.0);
    o + "</svg>"
}
fn nice_step(x: f64) -> f64 {
    let p = 10f64.powf(x.log10().floor());
    let f = x / p;
    p * if f < 1.5 { 1.0 } else if f < 3.5 { 2.0 } else if f < 7.5 { 5.0 } else { 10.0 }
}
fn trim_num(x: f64) -> String {
    let s = format!("{:.2}", x);
    let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
    if s == "-0" { "0".into() } else { s }
}
fn legend() -> String {
    "<div class=\"legend\"><span><i style=\"background:var(--s2)\"></i>treated</span><span><i style=\"background:var(--s1)\"></i>control</span><span>bars: share of each group</span></div>".into()
}

fn run_support(mut s: S) {
    let Some(mut m) = need_mm(s) else { return };
    let compat = *s.compat.read();
    let method = match *s.support.read() {
        0 => SupportMethod::Full,
        1 => SupportMethod::Overlap,
        _ => SupportMethod::Caliper(*s.cal.read()),
    };
    if let Err(e) = m.common_support(method.clone(), compat) {
        return say(s, e);
    }
    m.strata = None;
    m.weights = None;
    let sp = m.support.clone().unwrap();
    let z = &m.treatment;
    let count = |g: f64, kept: bool| (0..z.len()).filter(|&i| z[i] == g && (!kept || sp.keep[i])).count();
    let r = vec![
        vec!["Control".into(), count(0.0, false).to_string(), count(0.0, true).to_string(), (count(0.0, false) - count(0.0, true)).to_string()],
        vec!["Treated".into(), count(1.0, false).to_string(), count(1.0, true).to_string(), (count(1.0, false) - count(1.0, true)).to_string()],
    ];
    let mut h = tbl(&["Group", "Cases", "Kept", "Trimmed"], &r);
    let rule = match method {
        SupportMethod::Full => "Full range: every case is kept.".to_string(),
        _ => {
            let base = if compat { "the treated group's range of the score (MMWS 2.4's rule: every treated case is kept, only controls are trimmed)" } else { "the overlap of the two groups' ranges (from the larger minimum to the smaller maximum)" };
            let cal = if let SupportMethod::Caliper(c) = method { format!(", widened by {c} standard deviations of the score") } else { String::new() };
            format!("Cases kept: score from {} to {}, {base}{cal}.", f4(sp.lower), f4(sp.upper))
        }
    };
    h += &note(&rule);
    let lines = if method == SupportMethod::Full { vec![] } else { vec![sp.lower, sp.upper] };
    let all = vec![true; z.len()];
    h += &legend();
    h += &hist_svg(m.score.as_ref().unwrap(), z, &all, &lines, "bound");
    s.mm.set(Some(m));
    s.est.set(None);
    s.light1.set(None);
    s.light2.set(None);
    s.cuts.set(String::new());
    add_out(s, 3, "Common support", h);
    say(s, "Region of common support set. Next: strata.");
}

fn show_relative(s: S) {
    let Some(m) = need_mm(s) else { return };
    let compat = *s.compat.read();
    let r: Vec<Vec<String>> = m.relative_descriptives(compat).iter().map(|r| vec![esc(&r.0), r.1.to_string(), f4(r.2), f4(r.3), r.4.to_string(), f4(r.5), f4(r.6)]).collect();
    let mut h = tbl(&["Covariate", "n", "Mean", "SD", "n (kept)", "Mean (kept)", "SD (kept)"], &r);
    if compat {
        h += &note("MMWS 2.4 compatibility: the kept cases' SD divides by the full sample's n &minus; 1, as MMWS 2.4 does (it is understated).");
    }
    add_out(s, 3, "Relative descriptives (all cases and the region of common support)", h);
}

// step 4 ---------------------------------------------------------------------------------------

/// Cut points between the strata: the smallest score of each stratum after the first.
fn cuts_of(m: &Mmws) -> Vec<f64> {
    let st = m.strata.as_ref().unwrap();
    let sc = m.score.as_ref().unwrap();
    (2..=st.k).filter_map(|k| (0..sc.len()).filter(|&i| st.stratum[i] == Some(k)).map(|i| sc[i]).reduce(f64::min)).collect()
}

fn run_strata(mut s: S, use_cuts: bool) {
    let Some(mut m) = need_mm(s) else { return };
    let compat = *s.compat.read();
    if m.support.is_none() {
        let _ = m.common_support(SupportMethod::Full, compat);
    }
    let r = if use_cuts {
        let txt = s.cuts.read().clone();
        let cuts: Result<Vec<f64>, _> = txt.split([',', ' ', ';']).filter(|x| !x.trim().is_empty()).map(|x| x.trim().parse::<f64>()).collect();
        match cuts {
            Ok(c) if !c.is_empty() => m.stratify(c.len() + 1, Some(c)),
            _ => return say(s, "Type the cut points as numbers separated by commas."),
        }
    } else {
        m.stratify((*s.k.read()).max(1), None)
    };
    if let Err(e) = r {
        return say(s, e);
    }
    if !use_cuts {
        let c = cuts_of(&m);
        s.cuts.set(c.iter().map(|v| format!("{v:.4}")).collect::<Vec<_>>().join(", "));
    }
    s.mm.set(Some(m));
    s.est.set(None);
    s.light2.set(None);
    show_strata(s);
}

fn show_strata(mut s: S) {
    let Some(m) = need_mm(s) else { return };
    if m.strata.is_none() {
        return say(s, "Form the strata first.");
    }
    let compat = *s.compat.read();
    let bv = *s.balvar.read();
    let (vname, var): (String, Option<Vec<f64>>) = if bv == 0 { ("the logit of propensity score".into(), None) } else { (m.covariate_names[bv - 1].clone(), Some(m.covariates[bv - 1].clone())) };
    let b = match m.balance(var.as_deref(), compat) {
        Ok(b) => b,
        Err(e) => return say(s, e),
    };
    let mut r: Vec<Vec<String>> = b
        .rows
        .iter()
        .map(|x| vec![x.stratum.to_string(), x.n0.to_string(), f4(x.mean0), f4(x.sd0), x.n1.to_string(), f4(x.mean1), f4(x.sd1), x.diff.map(f4).unwrap_or_default(), x.se.map(f4).unwrap_or_default(), x.t.map(f4).unwrap_or_default(), x.p.map(f4).unwrap_or_default()])
        .collect();
    // totals over the strata
    let st = &m.strata.as_ref().unwrap().stratum;
    let v = var.clone().unwrap_or_else(|| m.score.clone().unwrap());
    let grp = |g: f64| -> Vec<f64> { (0..v.len()).filter(|&i| st[i].is_some() && m.treatment[i] == g).map(|i| v[i]).collect() };
    let (a, c) = (grp(0.0), grp(1.0));
    let ms = |x: &[f64]| {
        let n = x.len() as f64;
        let mu = x.iter().sum::<f64>() / n;
        (mu, (x.iter().map(|y| (y - mu) * (y - mu)).sum::<f64>() / (n - 1.0)).sqrt())
    };
    let (m0, s0) = ms(&a);
    let (m1, s1) = ms(&c);
    r.push(vec!["Total".into(), a.len().to_string(), f4(m0), f4(s0), c.len().to_string(), f4(m1), f4(s1), String::new(), String::new(), String::new(), String::new()]);
    let mut h = tbl(&["Stratum", "n (control)", "Mean", "SD", "n (treated)", "Mean", "SD", "Mean difference", "SE", "t", "p"], &r);
    h += &note(&format!("Within-stratum mean difference between treatment groups in {}. F-statistic: {} on ({}, {}) d.f., p = {}.", esc(&vname), f6(b.f), b.df.0, b.df.1, f6(b.p)));
    if bv == 0 {
        h += &note("It is advisable to adjust the strata so that this F-statistic is non-significant (p &gt; 0.05).");
    }
    if !b.empty.is_empty() {
        h += &format!("<p class=\"note error\">Strata {} have no one in one treatment group. {}</p>", b.empty.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(", "), if compat { "MMWS 2.4 gives no warning; the F test counts them (its p is not a number), so the first light is red." } else { "Change the number of strata or the cut points; the weights leave these strata out." });
    }
    if compat {
        h += &note("MMWS 2.4 compatibility: each group's spread about the <em>other</em> group's mean in the SE, normal p-values; the F-statistic counts empty strata.");
    }
    let cuts = cuts_of(&m);
    let keep: Vec<bool> = st.iter().map(|x| x.is_some()).collect();
    h += &legend();
    h += &hist_svg(m.score.as_ref().unwrap(), &m.treatment, &keep, &cuts, "cut");
    if bv == 0 {
        s.light1.set(Some(b.p > 0.05));
    }
    add_out(s, 4, &format!("Strata: balance of {vname}"), h);
    say(s, format!("{} strata. {}", m.strata.as_ref().unwrap().k, if b.p > 0.05 { "The F test doesn't reject balance." } else { "The F test rejects balance: try other strata." }));
}

// step 5 ---------------------------------------------------------------------------------------

fn run_weights(mut s: S) {
    let Some(mut m) = need_mm(s) else { return };
    if m.strata.is_none() {
        return say(s, "Form the strata first (step 4).");
    }
    let compat = *s.compat.read();
    let est = Estimand::from_index(*s.estimand.read());
    if let Err(e) = m.weights(est, !compat) {
        return say(s, e);
    }
    let w = m.weights.clone().unwrap();
    let mut r: Vec<Vec<String>> = w.table.iter().enumerate().map(|(i, (n0, w0, n1, w1))| vec![(i + 1).to_string(), n0.to_string(), if *n0 > 0 { f4(*w0) } else { String::new() }, n1.to_string(), if *n1 > 0 { f4(*w1) } else { String::new() }]).collect();
    let t0: usize = w.table.iter().map(|x| x.0).sum();
    let t1: usize = w.table.iter().map(|x| x.2).sum();
    r.push(vec!["Total".into(), t0.to_string(), String::new(), t1.to_string(), String::new()]);
    let mut h = tbl(&["Stratum", "n (control)", "Weight", "n (treated)", "Weight"], &r);
    h += &note(match est {
        Estimand::Ate => "Marginal mean weights for the average treatment effect (ATE): w = n<sub>s</sub> &middot; Pr(Z = z) / n<sub>z,s</sub>.",
        Estimand::Att => "Weights for the average treatment effect on the treated (ATT): treated cases 1, controls n<sub>1,s</sub> &middot; Pr(Z = 0) / (n<sub>0,s</sub> &middot; Pr(Z = 1)). MMWS 2.4 offers the ATE only.",
        Estimand::Atc => "Weights for the average treatment effect on the controls (ATC): controls 1, treated cases n<sub>0,s</sub> &middot; Pr(Z = 1) / (n<sub>1,s</sub> &middot; Pr(Z = 0)). MMWS 2.4 offers the ATE only.",
    });
    s.mm.set(Some(m));
    s.est.set(None);
    s.light2.set(None);
    add_out(s, 5, "MMWS table (weights)", h);
    say(s, "Weights computed. Check balance with the balance-checking tables.");
}

fn check_html(b: &BalanceCheck, compat: bool) -> String {
    let row = |r: &openmmws::check::CheckRow| {
        let flag = |p: f64| if p < 0.05 { format!("<span class=\"flag\">{}</span>", f4(p)) } else { f4(p) };
        vec![esc(&r.name), f4(r.diff), if r.bias.abs() > 0.2 { format!("<span class=\"flag\">{}</span>", f4(r.bias)) } else { f4(r.bias) }, f4(r.t_model), flag(r.p_model), f4(r.t_robust), flag(r.p_robust)]
    };
    let head = ["", "Weighted mean difference", "Standardized bias", "t (model-based SE)", "p", "t (robust SE)", "p"];
    let mut h = String::from("<h4>Logit of propensity score</h4>");
    h += &tbl(&head, &[row(&b.score)]);
    if !b.continuous.is_empty() {
        h += "<h4>Continuous covariates</h4>";
        h += &tbl(&head, &b.continuous.iter().map(row).collect::<Vec<_>>());
    }
    if !b.discrete.is_empty() {
        h += "<h4>Discrete covariates</h4>";
        let mut r = Vec::new();
        for d in &b.discrete {
            for (i, (cat, diff, bias)) in d.rows.iter().enumerate() {
                let fb = if bias.abs() > 0.2 { format!("<span class=\"flag\">{}</span>", f4(*bias)) } else { f4(*bias) };
                let fp = if d.p < 0.05 { format!("<span class=\"flag\">{}</span>", f4(d.p)) } else { f4(d.p) };
                r.push(vec![if i == 0 { esc(&d.name) } else { String::new() }, format!("{cat}"), f4(*diff), fb, if i == 0 { f4(d.chisq) } else { String::new() }, if i == 0 { fp } else { String::new() }]);
            }
        }
        h += &tbl(&["Covariate", "Category", "Weighted proportion difference", "Standardized bias", "&chi;<sup>2</sup>", "p"], &r);
    }
    h += "<h4>Summary of covariate balance after weighting</h4>";
    let k = b.n_covariates as f64;
    let names = ["Standardized bias &gt; 0.2", "Imbalanced (model-based SE)", "Imbalanced (robust SE)"];
    let mut r = vec![vec!["Total".to_string(), b.n_covariates.to_string(), String::new()]];
    for i in 0..3 {
        r.push(vec![names[i].to_string(), b.counts[i].to_string(), f4(b.counts[i] as f64 / k)]);
    }
    h += &tbl(&["", "Number of covariates", "Proportion"], &r);
    h += &note(if compat {
        "MMWS 2.4 compatibility: the control SD is centred at &Sigma;x/(n<sub>0</sub> &minus; 1); the discrete chi-squares' p takes the chi-square as z (far too small) and leaves out the last category when there are more than two; the counts include the logit, count continuous covariates twice in the test rows and discrete ones only for a positive first-category bias. Judge balance by the standardized biases."
    } else {
        "Standardized bias: the weighted difference divided by the control group's SD. t tests from a weighted regression on the treatment; discrete covariates: Pearson's chi-square on the weighted counts. The counts include the logit row, as in MMWS."
    });
    h
}

fn run_check(mut s: S) {
    let Some(m) = need_mm(s) else { return };
    if m.weights.is_none() {
        return say(s, "Compute the weights first.");
    }
    let compat = *s.compat.read();
    match m.balance_check(&disc_pos(s), compat) {
        Ok(b) => {
            s.light2.set(Some(b.green));
            add_out(s, 5, "Balance checking tables (after weighting)", check_html(&b, compat));
            say(s, if b.green { "Balance after weighting: nothing flagged." } else { "Balance after weighting: at least one covariate flagged." });
        }
        Err(e) => say(s, e),
    }
}

// step 6 ---------------------------------------------------------------------------------------

fn run_estimate(mut s: S) {
    let Some(m) = need_mm(s) else { return };
    if m.weights.is_none() {
        return say(s, "Compute the weights first (step 5).");
    }
    let compat = *s.compat.read();
    let adj: Vec<usize> = s.adjust.read().iter().enumerate().filter(|(i, &b)| b && *i < m.covariates.len()).map(|(i, _)| i).collect();
    match m.estimate(&adj, compat) {
        Ok(e) => {
            let r: Vec<Vec<String>> = (0..e.names.len()).map(|i| vec![esc(&e.names[i]), f4(e.coef[i]), f4(e.se[i]), f4(e.t[i]), f4(e.p[i]), f4(e.se_robust[i]), f4(e.t_robust[i]), f4(e.p_robust[i])]).collect();
            let mut h = tbl(&["Variable", "Coefficient", "SE (model-based)", "t", "p", "SE (robust)", "t", "p"], &r);
            h += &note(&format!(
                "Weighted least squares of the outcome on the treatment{}, {} cases. {}",
                if adj.is_empty() { String::new() } else { format!(" and {}", adj.iter().map(|&j| esc(&m.covariate_names[j])).collect::<Vec<_>>().join(", ")) },
                e.n,
                if compat { "MMWS 2.4 compatibility: s\u{b2} divides by n &minus; p &minus; 2; normal p-values.".to_string() } else { format!("t on {} d.f.; robust SEs: the sandwich (HC0).", e.df) }
            ));
            s.est.set(Some(e));
            add_out(s, 6, "Weighted estimate of the treatment effect", h);
            say(s, "Treatment effect estimated.");
        }
        Err(e) => say(s, format!("Weighted estimation not computable: {e}. Try other strata.")),
    }
}

/// Multiple imputation: impute the missing values m times from a multivariate normal model,
/// run steps 2 to 6 with the current settings on each completed data set, and pool by Rubin's rules.
fn run_impute(s: S) {
    let Some(t) = s.table.read().clone() else { return say(s, "Open a data file first (File menu).") };
    let (y, z, cv) = (role_cols(s, Role::Outcome), role_cols(s, Role::Treatment), cov_cols(s));
    if y.len() != 1 || z.len() != 1 || cv.is_empty() {
        return say(s, "Choose one outcome, one treatment and at least one covariate (Data and variables).");
    }
    let used: Vec<usize> = [y[0], z[0]].into_iter().chain(cv.iter().copied()).collect();
    if !used.iter().any(|&c| t.cols[c].iter().any(|v| v.is_nan())) {
        return say(s, "No values are missing in the variables used, so there is nothing to impute.");
    }
    let names: Vec<String> = cv.iter().map(|&c| t.names[c].clone()).collect();
    let covs: Vec<Vec<f64>> = cv.iter().map(|&c| t.cols[c].clone()).collect();
    let compat = *s.compat.read();
    let strata = s.mm.read().as_ref().and_then(|m| m.strata.as_ref().map(|x| x.k)).unwrap_or(*s.k.read());
    let st = Steps {
        propensity: vec![],
        mmws_propensity: *s.alg.read(),
        support: match *s.support.read() {
            0 => SupportMethod::Full,
            1 => SupportMethod::Overlap,
            _ => SupportMethod::Caliper(*s.cal.read()),
        },
        strata,
        estimand: Estimand::from_index(*s.estimand.read()),
        adjust: s.adjust.read().iter().enumerate().filter(|(i, &b)| b && *i < names.len()).map(|(i, _)| i).collect(),
        compat,
    };
    let (m, seed) = (*s.mi_m.read(), *s.mi_seed.read());
    match mmws_impute(&t.cols[y[0]], &t.cols[z[0]], &names, &covs, m, &st, seed) {
        Ok(r) => {
            let row = |n: &str, q: &[f64; 6]| vec![esc(n), f4(q[0]), f4(q[1]), f4(q[2]), format!("{:.1}", q[3]), f4(q[4]), f4(q[5])];
            let head = ["Variable", "Coefficient", "SE", "t", "d.f.", "p", "FMI"];
            let mut h = String::from("<h3>With model-based SEs</h3>");
            h += &tbl(&head, &r.names.iter().zip(&r.model_based).map(|(n, q)| row(n, q)).collect::<Vec<_>>());
            h += "<h3>With robust SEs</h3>";
            h += &tbl(&head, &r.names.iter().zip(&r.robust).map(|(n, q)| row(n, q)).collect::<Vec<_>>());
            let imp: Vec<Vec<String>> = r.missing.iter().map(|(n, k)| vec![esc(n), k.to_string()]).collect();
            h += &tbl(&["Variable", "Values imputed"], &imp);
            h += &note(&format!(
                "{m} imputations (seed {seed}) from a multivariate normal model of the outcome, treatment and covariates, fitted by EM ({} iterations); each draws the mean and covariance matrix from their approximate posterior, then the missing values. Steps 2 to 6 were run on each completed data set with the current settings ({} strata, {}), and the results pooled by Rubin\u{2019}s rules. FMI: fraction of missing information.{}{}",
                r.em_iterations,
                strata,
                st.estimand.label(),
                if r.dropped > 0 { format!(" {} cases missing the outcome or treatment were set aside.", r.dropped) } else { String::new() },
                if role_cols(s, Role::Score).is_empty() && !s.mm.read().as_ref().is_some_and(|m| m.strata.as_ref().is_some_and(|x| x.cuts.is_some())) { String::new() } else { " The propensity model is refitted and the strata are equal-frequency in every imputation; your own balancing score and cut points are not used.".to_string() }
            ));
            add_out(s, 6, "Treatment effect pooled over multiple imputations", h);
            say(s, format!("Pooled over {m} imputations."));
        }
        Err(e) => say(s, format!("Multiple imputation not computable: {e}.")),
    }
}

// step 7 ---------------------------------------------------------------------------------------

fn run_sensitivity(s: S) {
    let Some(m) = need_mm(s) else { return };
    let Some(e) = s.est.read().clone() else { return say(s, "Estimate the treatment effect first (step 6).") };
    match m.sensitivity(&e) {
        Ok(rows) => {
            let ret = |lo: f64, hi: f64| if lo <= 0.0 && hi >= 0.0 { "Retain the null" } else { "Reject the null" };
            let r: Vec<Vec<String>> = rows
                .iter()
                .enumerate()
                .map(|(j, v)| vec![esc(&m.covariate_names[j]), f4(v[0]), f4(v[1]), f4(v[2]), f4(v[3]), format!("({}, {})", f4(v[4]), f4(v[5])), ret(v[4], v[5]).into(), format!("({}, {})", f4(v[6]), f4(v[7])), ret(v[6], v[7]).into()])
                .collect();
            let mut h = tbl(&["Covariate", "&zeta;", "&lambda;", "Bias &zeta;&lambda;", "Adjusted effect &delta;*", "95% CI (model-based)", "", "95% CI (robust)", ""], &r);
            h += &note("Each covariate in turn treated as if it had been omitted: &zeta; is its coefficient in an unweighted regression of the outcome on the treatment and all covariates, &lambda; the treated-minus-control mean difference, and &delta;* = the estimate &minus; &zeta;&lambda;. An omitted confounder like this one would change the conclusion where the interval contains 0.");
            add_out(s, 7, "Sensitivity analysis", h);
        }
        Err(e) => say(s, e),
    }
}

// saving ---------------------------------------------------------------------------------------

fn save_data(s: S, sav: bool) {
    let Some(t) = s.table.read().clone() else { return say(s, "Open a data file first.") };
    let Some(m) = s.mm.read().clone() else { return say(s, "Estimate the propensity score first; the file adds the strata, weights and scores.") };
    let rows = s.rows.read().clone();
    let n = t.cols[0].len();
    let add = |base: &str| -> String {
        let mut nm = base.to_string();
        let mut k = 1;
        while t.names.contains(&nm) {
            nm = format!("{base}_{k}");
            k += 1;
        }
        nm
    };
    let (n_st, n_w, n_eta, n_phi) = (add("stratum"), add("mmws_wgt"), add("eta"), add("phi"));
    let mut cols = t.cols.clone();
    let mut names = t.names.clone();
    let mut st = vec![f64::NAN; n];
    let mut w = vec![f64::NAN; n];
    let mut eta = vec![f64::NAN; n];
    let sc = m.score.clone().unwrap_or_default();
    for (k, &i) in rows.iter().enumerate() {
        if let Some(x) = sc.get(k) {
            eta[i] = *x;
        }
        if let Some(stt) = &m.strata {
            if let Some(v) = stt.stratum[k] {
                st[i] = v as f64;
            }
        }
        if let Some(ww) = &m.weights {
            if ww.w[k] > 0.0 {
                w[i] = ww.w[k];
            }
        }
    }
    let phi: Vec<f64> = eta.iter().map(|e| 1.0 / (1.0 + (-e).exp())).collect();
    for (nm, c) in [(n_st, st), (n_w, w), (n_eta, eta), (n_phi, phi)] {
        names.push(nm);
        cols.push(c);
    }
    let out = Table { names, cols };
    let stem = s.fname.read().split([' ', '.']).next().unwrap_or("data").to_string();
    if sav {
        use base64::Engine;
        download_b64(&format!("{stem}_mmws.sav"), "application/octet-stream", &base64::engine::general_purpose::STANDARD.encode(io::write_sav(&out)));
    } else {
        download_text(&format!("{stem}_mmws.csv"), "text/csv", &io::write_csv(&out));
    }
    say(s, "Saved the data with stratum, mmws_wgt (weight), eta (logit of the propensity score) and phi (propensity score); cases outside the analysis are blank.");
}

fn report_html(s: S) -> String {
    let mut h = String::from("<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\"><title>OpenMMWS results</title><style>body{font:14px/1.45 \"Helvetica Neue\",Helvetica,\"Segoe UI\",Arial,sans-serif;max-width:1000px;margin:24px auto;padding:0 16px;color:#1f2328} h1{font-size:20px} h2{font-size:15px;border-bottom:3px solid #0019a8;padding-bottom:3px;margin-top:28px} h4{margin:10px 0 4px} .tbl{border-collapse:collapse;font-variant-numeric:tabular-nums;margin:6px 0 10px} .tbl th,.tbl td{padding:3px 8px;border-bottom:1px solid #d9d9d6;text-align:right;white-space:nowrap} .tbl th{color:#5f6368;font-weight:600;font-size:12px} .tbl td.lbl,.tbl th:first-child{text-align:left} .note{color:#5f6368;font-size:12px} .flag,.error{color:#d0021b} svg{max-width:620px} .bar0{fill:#2a78d6} .bar1{fill:#eb6834} .cut{stroke:#1f2328;stroke-dasharray:4 3} .bound{stroke:#d0021b;stroke-width:1.5} .axis{stroke:#5f6368} .grid{stroke:#d9d9d6} .tick{fill:#5f6368;font-size:11px} .lab{font-size:11px} .legend span{margin-right:12px;font-size:12px;color:#5f6368} .legend i{display:inline-block;width:10px;height:10px;margin-right:4px}</style></head><body>");
    h += &format!("<h1>OpenMMWS results: {}</h1>", esc(&s.fname.read()));
    if *s.compat.read() {
        h += "<p class=\"note\">Computed with MMWS 2.4 compatibility on.</p>";
    }
    for o in s.outs.read().iter() {
        h += &format!("<h2>{}. {}: {}</h2>{}", o.step, STEPS[(o.step - 1) as usize], esc(&o.title), o.html);
    }
    h + "</body></html>"
}

// ---------------------------------------------------------------------------------------------
// the interface

const A11Y_JS: &str = r#"
document.documentElement.lang = 'en';
if (!window.__mmwsA11y) {
  window.__mmwsA11y = true;
  const first = d => d.querySelector('input:not([type=hidden]):not([disabled]), select:not([disabled]), textarea, button:not([disabled]), [tabindex]:not([tabindex="-1"])');
  new MutationObserver(() => {
    const ds = document.querySelectorAll('.dialog[role=dialog]');
    const d = ds[ds.length - 1];
    if (d && !d.contains(document.activeElement)) { const f = first(d); if (f) f.focus(); }
  }).observe(document.body, { childList: true, subtree: true });
  document.addEventListener('keydown', e => {
    if (e.key !== 'Escape') return;
    const b = [...document.querySelectorAll('.dialog button')].find(b => /^(Close)$/.test(b.textContent.trim()));
    if (b) { b.click(); return; }
    if (document.activeElement && document.activeElement.closest('.menubar')) document.activeElement.blur();
  });
  document.addEventListener('keydown', e => {
    const t = e.target;
    if (!t || !t.closest || !t.closest('[role=menubar]')) return;
    const titles = [...document.querySelectorAll('.menubar .menu-title')];
    const menu = t.closest('.menu');
    const items = menu ? [...menu.querySelectorAll('.menu-items button:not([disabled])')] : [];
    const ti = titles.indexOf(menu ? menu.querySelector('.menu-title') : null);
    const ii = items.indexOf(t);
    const go = el => { if (el) { e.preventDefault(); el.focus(); } };
    if (e.key === 'ArrowRight' && ti >= 0) go(titles[(ti + 1) % titles.length]);
    else if (e.key === 'ArrowLeft' && ti >= 0) go(titles[(ti - 1 + titles.length) % titles.length]);
    else if (e.key === 'ArrowDown') go(ii < 0 ? items[0] : items[(ii + 1) % items.length]);
    else if (e.key === 'ArrowUp') go(ii < 0 ? items[items.length - 1] : items[(ii - 1 + items.length) % items.length]);
    else if ((e.key === 'Enter' || e.key === ' ') && ii < 0 && t.classList.contains('menu-title')) go(items[0]);
  });
}
"#;

#[component]
fn App() -> Element {
    let mut s = S {
        table: use_signal(|| None),
        fname: use_signal(String::new),
        roles: use_signal(Vec::new),
        disc: use_signal(Vec::new),
        compat: use_signal(|| false),
        alg: use_signal(|| false),
        step: use_signal(|| 1),
        mm: use_signal(|| None),
        rows: use_signal(Vec::new),
        outs: use_signal(Vec::new),
        support: use_signal(|| 0),
        cal: use_signal(|| 0.2),
        k: use_signal(|| 5),
        cuts: use_signal(String::new),
        balvar: use_signal(|| 0),
        estimand: use_signal(|| 0),
        adjust: use_signal(Vec::new),
        light1: use_signal(|| None),
        light2: use_signal(|| None),
        status: use_signal(|| "Open a data file or an example to start (File menu).".to_string()),
        thr: use_signal(|| 0.05),
        est: use_signal(|| None),
        dialog: use_signal(|| 0),
        mi_m: use_signal(|| 20),
        mi_seed: use_signal(|| 1),
        msup: use_signal(|| false),
        madj: use_signal(Vec::new),
        multi: use_signal(|| None),
    };
    use_effect(|| {
        let _ = document::eval(A11Y_JS);
    });
    let mut menu_off = use_signal(|| false);
    let close_menus = move |_| {
        menu_off.set(true);
        let _ = document::eval("document.activeElement && document.activeElement.blur()");
    };

    let open_file = move |e: FormEvent| {
        let files = e.files();
        if let Some(fd) = files.into_iter().next() {
            spawn(async move {
                let name = fd.name();
                say(s, format!("Reading {name}\u{2026}"));
                match fd.read_bytes().await {
                    Ok(b) => match io::read_any(&name, &b[..]) {
                        Ok(t) if !t.names.is_empty() && !t.cols[0].is_empty() => load_table(s, &name, t, &[]),
                        Ok(_) => say(s, format!("{name} has no cases.")),
                        Err(err) => say(s, format!("Couldn't read {name}: {err}")),
                    },
                    Err(err) => say(s, format!("Couldn't read {name}: {err}")),
                }
            });
        }
    };

    let have_data = s.table.read().is_some();
    let have_mm = s.mm.read().is_some();
    let mm = s.mm.read().clone();
    let have_support = mm.as_ref().is_some_and(|m| m.support.is_some());
    let have_strata = mm.as_ref().is_some_and(|m| m.strata.is_some());
    let have_w = mm.as_ref().is_some_and(|m| m.weights.is_some());
    let have_est = s.est.read().is_some();
    let n_incomplete = {
        let used: Vec<usize> = role_cols(s, Role::Outcome).into_iter().chain(role_cols(s, Role::Treatment)).chain(cov_cols(s)).collect();
        s.table.read().as_ref().map_or(0, |t| (0..t.cols.first().map_or(0, |c| c.len())).filter(|&i| used.iter().any(|&c| t.cols[c][i].is_nan())).count())
    };
    let have_missing = n_incomplete > 0;
    let done = [have_data, have_mm, have_support, have_strata, have_w, have_est, s.outs.read().iter().any(|o| o.step == 7)];
    let reach = [true, have_data, have_mm, have_mm, have_strata, have_w, have_est];
    let step = *s.step.read();
    let compat = *s.compat.read();
    let light = |v: Option<bool>| match v {
        Some(true) => "light green",
        Some(false) => "light red",
        None => "light",
    };
    let cov_names: Vec<String> = mm.as_ref().map(|m| m.covariate_names.clone()).unwrap_or_default();
    if s.adjust.read().len() != cov_names.len() {
        let n = cov_names.len();
        spawn(async move { s.adjust.set(vec![false; n]) });
    }
    let outs_here: Vec<Out> = s.outs.read().iter().filter(|o| o.step == step).cloned().rev().collect();

    rsx! {
        document::Link { rel: "stylesheet", href: CSS }
        document::Title { "OpenMMWS" }
        div { class: "window",
            header { class: if menu_off() { "menubar closed" } else { "menubar" },
                onmouseleave: move |_| menu_off.set(false),
                onmouseenter: move |_| menu_off.set(false),
                onfocusin: move |_| menu_off.set(false),
                h1 { class: "sr-only", "OpenMMWS" }
                span { class: "brand", span { class: "mark", "aria-hidden": "true" } "OpenMMWS" }
                nav { class: "menus", role: "menubar", "aria-label": "Menus",
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "File" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            button { role: "menuitem", onclick: move |_| open_example(s, "nsw"), "Open example: nsw_cps (job training, 16,177 cases)" }
                            button { role: "menuitem", onclick: move |_| open_example(s, "tutoring"), "Open example: tutoring (made-up, 500 students)" }
                            button { role: "menuitem", onclick: move |_| open_example(s, "multi"), "Open example: three programs (made-up, 1,500 students)" }
                            button { role: "menuitem", onclick: move |_| { let _ = document::eval("document.getElementById('openfile').click()"); }, "Open data file (.csv, .dta, .sav)\u{2026}" }
                            hr {}
                            button { role: "menuitem", disabled: !have_mm, onclick: move |_| save_data(s, false), "Save data with strata and weights (.csv)" }
                            button { role: "menuitem", disabled: !have_mm, onclick: move |_| save_data(s, true), "Save data with strata and weights (SPSS .sav)" }
                            button { role: "menuitem", disabled: s.outs.read().is_empty(), onclick: move |_| { let h = report_html(s); download_text("openmmws_results.html", "text/html", &h); }, "Save results (.html, opens in Word)" }
                        }
                    }
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "Options" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            button { role: "menuitemcheckbox", "aria-checked": "{compat}",
                                onclick: move |_| { let c = !*s.compat.read(); s.compat.set(c); s.alg.set(c); say(s, if c { "MMWS 2.4 compatibility on: results follow MMWS 2.4's computations, including its mistakes." } else { "MMWS 2.4 compatibility off: correct methods." }); },
                                if compat { "\u{2713} " } else { "" } "MMWS 2.4 compatibility (reproduce its output)" }
                            button { role: "menuitemcheckbox", "aria-checked": "{s.alg}",
                                onclick: move |_| { let a = !*s.alg.read(); s.alg.set(a); },
                                if *s.alg.read() { "\u{2713} " } else { "" } "Propensity model: MMWS 2.4's clipped algorithm" }
                        }
                    }
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "Help" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            button { role: "menuitem", onclick: move |_| s.dialog.set(1), "How OpenMMWS differs from MMWS 2.4" }
                            button { role: "menuitem", onclick: move |_| s.dialog.set(2), "About OpenMMWS" }
                        }
                    }
                }
                div { class: "spacer" }
                if compat { span { class: "compat-on", "MMWS 2.4 compatibility" } }
            }
            input { id: "openfile", r#type: "file", accept: ".csv,.txt,.dat,.dta,.sav", style: "display:none", onchange: open_file }
            main { class: "panes mmws",
                // the steps
                nav { class: "pane side", "aria-label": "Steps",
                    h2 { "Steps" }
                    ol { class: "rail",
                        for (i , name) in STEPS.iter().enumerate() {
                            li { class: if step as usize == i + 1 { "on" } else if done[i] { "done" } else { "" },
                                button { disabled: !reach[i], "aria-current": if step as usize == i + 1 { "step" } else { "false" },
                                    onclick: move |_| s.step.set(i as u8 + 1),
                                    span { class: "stn", "aria-hidden": "true" }
                                    span { class: "num", "{i + 1}" }
                                    span { "{name}" }
                                }
                            }
                        }
                    }
                    if have_data {
                        p { class: "note", "Data: {s.fname}" }
                    }
                }
                // the choices for the step
                section { class: "pane choices", "aria-label": "Choices",
                    h2 { "Step {step}" }
                    h3 { "{STEPS[(step - 1) as usize]}" }
                    match step {
                        1 => rsx! { StepVars { s } },
                        2 => rsx! {
                            p { class: "hint", "The balancing score is the logit of the propensity score, from a logistic regression of the treatment on every covariate (important and other). To use a score computed elsewhere, give that variable the role \u{201c}Bal. score\u{201d}." }
                            div { class: "radios",
                                label { class: "radio", input { r#type: "radio", name: "alg", checked: !*s.alg.read(), onchange: move |_| s.alg.set(false) } "Maximum likelihood (correct)" }
                                label { class: "radio", input { r#type: "radio", name: "alg", checked: *s.alg.read(), onchange: move |_| s.alg.set(true) } "MMWS 2.4's algorithm (clips probabilities to [0.01, 0.99]; may not converge)" }
                            }
                            div { class: "btns", button { class: "act primary", disabled: !have_data, onclick: move |_| run_propensity(s), "Estimate propensity score" } }
                        },
                        3 => rsx! {
                            p { class: "hint", "Keep the cases whose balancing score lies in the region of common support." }
                            div { class: "radios",
                                label { class: "radio", input { r#type: "radio", name: "cs", checked: *s.support.read() == 0, onchange: move |_| s.support.set(0) } "Full range (keep everyone)" }
                                label { class: "radio", input { r#type: "radio", name: "cs", checked: *s.support.read() == 1, onchange: move |_| s.support.set(1) }
                                    if compat { "Common support (the treated group's range, as MMWS 2.4)" } else { "Common support (overlap of the two groups' ranges)" } }
                                label { class: "radio", input { r#type: "radio", name: "cs", checked: *s.support.read() == 2, onchange: move |_| s.support.set(2) } "Common support with calipers" }
                            }
                            if *s.support.read() == 2 {
                                label { class: "inline", "Caliper (SDs of the score)"
                                    input { class: "num", r#type: "number", step: "0.05", min: "0", value: "{s.cal}", oninput: move |e| { if let Ok(v) = e.value().parse::<f64>() { s.cal.set(v) } } } }
                            }
                            div { class: "btns",
                                button { class: "act primary", disabled: !have_mm, onclick: move |_| run_support(s), "Apply" }
                                button { class: "act", disabled: !have_support, onclick: move |_| show_relative(s), "Relative descriptives" }
                            }
                        },
                        4 => rsx! {
                            p { class: "hint", "Strata of equal size along the balancing score (blocks of \u{2308}n/k\u{2309} cases); then check that the treated and control cases have similar scores within each stratum." }
                            label { class: "inline", "Number of strata"
                                input { class: "num", r#type: "number", min: "1", max: "50", value: "{s.k}", oninput: move |e| { if let Ok(v) = e.value().parse::<usize>() { s.k.set(v.clamp(1, 50)) } } } }
                            div { class: "btns",
                                button { class: "act primary", disabled: !have_mm, onclick: move |_| run_strata(s, false), "Display stratum and F statistics" }
                            }
                            label { r#for: "cuts", "Cut points (edit, then use them)" }
                            input { id: "cuts", class: "wide", value: "{s.cuts}", oninput: move |e| s.cuts.set(e.value()) }
                            div { class: "btns",
                                button { class: "act", disabled: !have_mm || s.cuts.read().trim().is_empty(), onclick: move |_| run_strata(s, true), "Use these cut points" }
                                button { class: "act", disabled: !have_mm, onclick: move |_| run_strata(s, false), "Reset to default" }
                            }
                            label { r#for: "balvar", "Balance within strata of" }
                            select { id: "balvar", onchange: move |e| { if let Ok(v) = e.value().parse::<usize>() { s.balvar.set(v); show_strata(s); } },
                                option { value: "0", selected: *s.balvar.read() == 0, "the logit of propensity score" }
                                for (j , n) in cov_names.iter().enumerate() {
                                    option { value: "{j + 1}", selected: *s.balvar.read() == j + 1, "{n}" }
                                }
                            }
                        },
                        5 => rsx! {
                            p { class: "hint", "The marginal mean weights from the strata, then the balance of every covariate after weighting." }
                            div { class: "radios",
                                label { class: "radio", input { r#type: "radio", name: "est", checked: *s.estimand.read() == 0, onchange: move |_| s.estimand.set(0) } "Average treatment effect (ATE; MMWS 2.4)" }
                                label { class: "radio", input { r#type: "radio", name: "est", checked: *s.estimand.read() == 1, onchange: move |_| s.estimand.set(1) } "Average treatment effect on the treated (ATT)" }
                                label { class: "radio", input { r#type: "radio", name: "est", checked: *s.estimand.read() == 2, onchange: move |_| s.estimand.set(2) } "Average treatment effect on the controls (ATC)" }
                            }
                            div { class: "btns",
                                button { class: "act primary", disabled: !have_strata, onclick: move |_| run_weights(s), "Compute weights (MMWS table)" }
                                button { class: "act", disabled: !have_w, onclick: move |_| run_check(s), "Balance checking tables" }
                            }
                        },
                        6 => rsx! {
                            p { class: "hint", "Weighted regression of the outcome on the treatment. Covariates added here adjust for any remaining imbalance (covariance adjustment)." }
                            div { class: "checklist",
                                for (j , n) in cov_names.iter().enumerate() {
                                    label { class: "radio",
                                        input { r#type: "checkbox", checked: s.adjust.read().get(j).copied().unwrap_or(false),
                                            onchange: move |e| { let v = e.checked(); if let Some(x) = s.adjust.write().get_mut(j) { *x = v; } } }
                                        "{n}"
                                    }
                                }
                            }
                            div { class: "btns", button { class: "act primary", disabled: !have_w, onclick: move |_| run_estimate(s), "Estimate the treatment effect" } }
                            if have_missing {
                                fieldset { class: "group",
                                    legend { "Multiple imputation" }
                                    p { class: "hint", "{n_incomplete} cases are missing a value of a variable used. Impute them, rerun steps 2 to 6 on each completed data set, and pool the estimates." }
                                    div { class: "btns",
                                        label { class: "inline", "Imputations"
                                            input { class: "num", r#type: "number", min: "2", max: "1000", step: "1", value: "{s.mi_m}", oninput: move |e| { if let Ok(v) = e.value().parse::<usize>() { s.mi_m.set(v.clamp(2, 1000)) } } } }
                                        label { class: "inline", "Seed"
                                            input { class: "num", r#type: "number", min: "1", step: "1", value: "{s.mi_seed}", oninput: move |e| { if let Ok(v) = e.value().parse::<u64>() { s.mi_seed.set(v) } } } }
                                        button { class: "act", onclick: move |_| run_impute(s), "Impute and pool" }
                                    }
                                }
                            }
                        },
                        _ => rsx! {
                            p { class: "hint", "How much would the estimate change if a confounder like each observed covariate had been left out?" }
                            div { class: "btns", button { class: "act primary", disabled: !have_est, onclick: move |_| run_sensitivity(s), "Run the sensitivity analysis" } }
                        },
                    }
                    div { class: "btns",
                        if step > 1 { button { class: "act", onclick: move |_| s.step.set(step - 1), "\u{2190} Back" } }
                        if step < 7 { button { class: "act", disabled: !reach[step as usize], onclick: move |_| s.step.set(step + 1), "Next \u{2192}" } }
                    }
                }
                // the results
                section { class: "pane out output", "aria-label": "Results",
                    h2 { "Results" }
                    if outs_here.is_empty() {
                        p { class: "hint", "Results for this step appear here. File \u{2192} Save results writes every step's results to one file." }
                    }
                    for o in outs_here {
                        div { class: "block",
                            h4 { "{o.title}" }
                            div { dangerous_inner_html: "{o.html}" }
                        }
                    }
                }
            }
            footer { class: "statusbar",
                span { role: "status", "{s.status}" }
                span { class: "lights",
                    span { class: light(*s.light1.read()), title: "Green when the F test of the logit within strata has p > 0.05", i {} "Status of critical criterion" }
                    span { class: light(*s.light2.read()), title: "Green when the balance-checking tables flag no covariate", i {} "Status of critical criteria" }
                }
            }
            if *s.dialog.read() > 0 {
                div { class: "modal-back", onclick: move |_| s.dialog.set(0),
                    div { class: "dialog wide", role: "dialog", "aria-modal": "true", onclick: move |e| e.stop_propagation(),
                        if *s.dialog.read() == 1 { Differences {} } else { About {} }
                        div { class: "buttons", button { class: "primary", onclick: move |_| s.dialog.set(0), "Close" } }
                    }
                }
            }
        }
    }
}

#[component]
fn StepVars(s: S) -> Element {
    let mut s = s;
    let Some(t) = s.table.read().clone() else {
        return rsx! {
            div { class: "empty",
                p { "Open a data file (File \u{2192} Open data file): comma- or tab-separated text with the variable names in the first row, a Stata .dta file or an SPSS .sav file." }
                p { "Or open an example from the File menu." }
            }
        };
    };
    let roles = s.roles.read().clone();
    let disc = s.disc.read().clone();
    let ncase = t.cols[0].len();
    let ncat = treatment_levels(s).len();
    let mcov: Vec<String> = cov_cols(s).iter().map(|&c| t.names[c].clone()).collect();
    let have_multi = s.multi.read().is_some();
    let m_incomplete = if ncat > 2 {
        let used: Vec<usize> = role_cols(s, Role::Outcome).into_iter().chain(role_cols(s, Role::Treatment)).chain(cov_cols(s)).collect();
        (0..ncase).filter(|&i| used.iter().any(|&c| t.cols[c][i].is_nan())).count()
    } else {
        0
    };
    rsx! {
        p { class: "hint", "Give each variable its role. Covariates marked \u{201c}other\u{201d} are candidates for backward removal; MMWS treats a covariate with whole-number values and at most 10 categories as discrete." }
        table { class: "vartable",
            thead { tr { th { "Variable" } th { "Role" } th { "Discrete" } th { "Missing" } } }
            tbody {
                for (j , nm) in t.names.iter().enumerate() {
                    tr {
                        td { class: "vname", "{nm}" }
                        td {
                            select { "aria-label": "Role of {nm}",
                                onchange: move |e| {
                                    let v: usize = e.value().parse().unwrap_or(0);
                                    let r = ROLES[v].0;
                                    let mut rl = s.roles.write();
                                    // one outcome, treatment and score at a time
                                    if matches!(r, Role::Outcome | Role::Treatment | Role::Score) {
                                        for x in rl.iter_mut() { if *x == r { *x = Role::Unused; } }
                                    }
                                    rl[j] = r;
                                    drop(rl);
                                    reset_analysis(s);
                                },
                                for (k , (r , lab)) in ROLES.iter().enumerate() {
                                    option { value: "{k}", selected: roles[j] == *r, "{lab}" }
                                }
                            }
                        }
                        td { class: "c",
                            input { r#type: "checkbox", "aria-label": "{nm} is discrete", checked: disc[j], disabled: !matches!(roles[j], Role::Important | Role::Other),
                                onchange: move |e| { let v = e.checked(); s.disc.write()[j] = v; } }
                        }
                        td { class: "c", "{t.cols[j].iter().filter(|v| v.is_nan()).count()}" }
                    }
                }
            }
        }
        p { class: "note", "{ncase} cases. Cases missing any variable used are set aside; step 6 can impute them instead." }
        div { class: "btns",
            button { class: "act", onclick: move |_| show_descriptives(s), "Show descriptives" }
            button { class: "act", onclick: move |_| show_bivariate(s), "Show bivariate stats" }
            button { class: "act", onclick: move |_| show_tolerance(s), "Tolerance table" }
        }
        div { class: "btns",
            label { class: "inline", "Remove other covariates while p \u{2265}"
                input { class: "num", r#type: "number", step: "0.01", min: "0", max: "1", value: "{s.thr}", oninput: move |e| { if let Ok(v) = e.value().parse::<f64>() { s.thr.set(v) } } } }
            button { class: "act", onclick: move |_| do_backward(s), "Do regression (backward removal)" }
        }
        if ncat > 2 {
            fieldset { class: "group",
                legend { "Multivalued treatment" }
                p { class: "hint", "The treatment has {ncat} categories. Steps 2 to 7 are for a treatment coded 0/1; for {ncat} categories, OpenMMWS fits a multinomial propensity model, forms strata and weights for each category (Hong, 2012), checks balance and estimates each category\u{2019}s effect against the first, all at once." }
                div { class: "btns",
                    label { class: "inline", "Strata"
                        input { class: "num", r#type: "number", min: "1", max: "50", step: "1", value: "{s.k}", oninput: move |e| { if let Ok(v) = e.value().parse::<usize>() { s.k.set(v.clamp(1, 50)) } } } }
                    label { class: "radio", input { r#type: "radio", name: "msup", checked: !*s.msup.read(), onchange: move |_| s.msup.set(false) } "Full range" }
                    label { class: "radio", input { r#type: "radio", name: "msup", checked: *s.msup.read(), onchange: move |_| s.msup.set(true) } "Common support" }
                    button { class: "act primary", onclick: move |_| run_multi(s), "Run MMWS for a multivalued treatment" }
                }
                p { class: "hint", "Adjust the outcome model for (optional):" }
                div { class: "checklist",
                    for n in mcov.iter().cloned() {
                        label { class: "radio",
                            input { r#type: "checkbox", checked: s.madj.read().contains(&n),
                                onchange: { let n = n.clone(); move |e: Event<FormData>| { let v = e.checked(); let mut a = s.madj.write(); a.retain(|x| x != &n); if v { a.push(n.clone()); } } } }
                            "{n}"
                        }
                    }
                }
                div { class: "btns",
                    button { class: "act", disabled: !have_multi, onclick: move |_| save_multi(s, false), "Save data with strata and weights (.csv)" }
                    button { class: "act", disabled: !have_multi, onclick: move |_| save_multi(s, true), "Save data with strata and weights (SPSS .sav)" }
                }
                if m_incomplete > 0 {
                    p { class: "hint", "{m_incomplete} cases are missing a value of a variable used. Impute them, run the analysis on each completed data set, and pool the estimates:" }
                    div { class: "btns",
                        label { class: "inline", "Imputations"
                            input { class: "num", r#type: "number", min: "2", max: "1000", step: "1", value: "{s.mi_m}", oninput: move |e| { if let Ok(v) = e.value().parse::<usize>() { s.mi_m.set(v.clamp(2, 1000)) } } } }
                        label { class: "inline", "Seed"
                            input { class: "num", r#type: "number", min: "1", step: "1", value: "{s.mi_seed}", oninput: move |e| { if let Ok(v) = e.value().parse::<u64>() { s.mi_seed.set(v) } } } }
                        button { class: "act", onclick: move |_| run_multi_impute(s), "Impute and pool" }
                    }
                }
            }
        }
    }
}

#[component]
fn Differences() -> Element {
    rsx! {
        div { class: "prose",
            h3 { "How OpenMMWS differs from MMWS 2.4" }
            p { "OpenMMWS follows MMWS 2.4's steps and tables. Where MMWS 2.4 computes something incorrectly, OpenMMWS uses the correct method; Options \u{2192} MMWS 2.4 compatibility reproduces MMWS 2.4's numbers instead." }
            ul {
                li { "Propensity model: maximum likelihood. MMWS 2.4 clips fitted probabilities to [0.01, 0.99] on every iteration, so with many extreme probabilities it never converges (it stops after 1000 iterations). Its p column is computed from z\u{b2} as if it were z." }
                li { "Common support: the overlap of the two groups' ranges. MMWS 2.4 keeps the treated group's range, so treated cases without comparable controls are kept." }
                li { "After common support, MMWS 2.4 reads the covariates (and the treatment) of the k-th kept case from row k of the untrimmed file; OpenMMWS pairs them correctly, with or without compatibility." }
                li { "Balance within strata: Welch's t test. MMWS 2.4 measures each group's spread about the other group's mean, which understates imbalance." }
                li { "Strata with no one in one group are reported, and left out of the weights." }
                li { "Balance-checking tables: the control group's SD, the discrete covariates' chi-square p-values and the summary counts are computed correctly; MMWS 2.4's counts double-count continuous covariates and its chi-square p-values are far too small." }
                li { "Outcome model: s\u{b2} on n \u{2212} p d.f. and t-based p-values (MMWS 2.4: n \u{2212} p \u{2212} 2, normal p)." }
                li { "The status lights are repainted as soon as a table changes." }
                li { "Also: ATT and ATC weights, treatments with three or more categories (Hong, 2012; Data and variables), multiple imputation of missing values (step 6), Stata and SPSS files of any recent version, and results saved as one HTML file." }
            }
            p { class: "note", "Not yet in OpenMMWS: MMWS's imputation of missing covariates and its mediator option." }
        }
    }
}

#[component]
fn About() -> Element {
    rsx! {
        div { class: "prose",
            h3 { "About OpenMMWS" }
            p { "Marginal mean weighting through stratification (Hong, 2010), step by step, as in the MMWS 2.4 program. Open-source (GPL-3.0-or-later), written in Rust; every computation runs on this computer, in the browser." }
            p { "Hong, G. (2010). Marginal mean weighting through stratification: Adjustment for selection bias in multilevel data. ", em { "Journal of Educational and Behavioral Statistics, 35" } "(5), 499\u{2013}531. https://doi.org/10.3102/1076998609359785" }
            p { class: "note", "Version {env!(\"CARGO_PKG_VERSION\")}. Source: https://github.com/erweinstein/OpenMMWS" }
        }
    }
}
