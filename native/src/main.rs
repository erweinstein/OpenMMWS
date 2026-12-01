//! OpenMMWS with each platform's own controls: an experiment with libui-ng (the `libui` crate),
//! on the same computations as the web app (`openmmws-core`). Win32 on Windows, Cocoa on macOS,
//! GTK 3 on Linux.
//!
//! One window, MMWS's steps in order: open a data file, choose the outcome, treatment and
//! covariates, the strata, common support and estimand, then Run. The results are in tabs.
//!
//!   openmmws-native [DATA] [--outcome Y] [--treatment Z] [--covariates X1,X2] [--run]
//!
//! The optional arguments fill in the window (for testing and screenshots).

#![cfg_attr(not(test), windows_subsystem = "windows")]

use libui::controls::*;
use libui::prelude::*;
use openmmws::{describe, io, Estimand, Mmws, SupportMethod};
use std::cell::RefCell;
use std::rc::Rc;

// ------------------------------------------------------------------ tables

/// Rows of text for a read-only native table, with a fixed number of columns.
struct Rows {
    cols: i32,
    rows: Vec<Vec<String>>,
}

impl TableDataSource for Rows {
    fn num_columns(&mut self) -> i32 {
        self.cols
    }
    fn num_rows(&mut self) -> i32 {
        self.rows.len() as i32
    }
    fn column_type(&mut self, _c: i32) -> TableValueType {
        TableValueType::String
    }
    fn cell(&mut self, c: i32, r: i32) -> TableValue {
        TableValue::String(self.rows.get(r as usize).and_then(|x| x.get(c as usize)).cloned().unwrap_or_default())
    }
    fn set_cell(&mut self, _c: i32, _r: i32, _v: TableValue) {}
}

/// A table and its rows, replaced as a whole after each run.
#[derive(Clone)]
struct TextTable {
    data: Rc<RefCell<Rows>>,
    model: Rc<RefCell<TableModel>>,
    table: Table,
}

impl TextTable {
    fn new(headers: &[&str]) -> TextTable {
        let data = Rc::new(RefCell::new(Rows { cols: headers.len() as i32, rows: vec![] }));
        let model = Rc::new(RefCell::new(TableModel::new(data.clone())));
        let mut table = Table::new(TableParameters::new(model.clone()));
        for (i, h) in headers.iter().enumerate() {
            table.append_text_column(h, i as i32, Table::COLUMN_READONLY);
        }
        TextTable { data, model, table }
    }

    fn set(&self, rows: Vec<Vec<String>>) {
        let n = self.data.borrow().rows.len();
        for i in (0..n).rev() {
            self.data.borrow_mut().rows.pop();
            self.model.borrow().notify_row_deleted(i as i32);
        }
        for (i, r) in rows.into_iter().enumerate() {
            self.data.borrow_mut().rows.push(r);
            self.model.borrow().notify_row_inserted(i as i32);
        }
    }
}

/// The covariate list: a check box and the name on each row (the user ticks the covariates).
struct CovList {
    names: Vec<String>,
    on: Vec<bool>,
}

impl TableDataSource for CovList {
    fn num_columns(&mut self) -> i32 {
        2
    }
    fn num_rows(&mut self) -> i32 {
        self.names.len() as i32
    }
    fn column_type(&mut self, c: i32) -> TableValueType {
        if c == 0 { TableValueType::Int } else { TableValueType::String }
    }
    fn cell(&mut self, c: i32, r: i32) -> TableValue {
        let r = r as usize;
        if c == 0 { TableValue::Int(self.on.get(r).copied().unwrap_or(false) as i32) } else { TableValue::String(self.names.get(r).cloned().unwrap_or_default()) }
    }
    fn set_cell(&mut self, c: i32, r: i32, v: TableValue) {
        if let (0, TableValue::Int(x)) = (c, v) {
            if let Some(o) = self.on.get_mut(r as usize) {
                *o = x != 0;
            }
        }
    }
}

// ------------------------------------------------------------------ formatting

fn f(x: f64, d: usize) -> String {
    if x.is_finite() { format!("{x:.d$}") } else { "".into() }
}

/// Coefficients: 4 decimals, or 4 significant digits when that would show 0.0000.
fn g(x: f64) -> String {
    if !x.is_finite() { "".into() } else if x != 0.0 && x.abs() < 0.001 { format!("{x:.3e}") } else { format!("{x:.4}") }
}

fn p(x: f64) -> String {
    if !x.is_finite() { "".into() } else if x < 0.001 { "<0.001".into() } else { format!("{x:.3}") }
}

// ------------------------------------------------------------------ the analysis

struct Choices {
    outcome: String,
    treatment: String,
    covariates: Vec<String>,
    strata: usize,
    support: SupportMethod,
    estimand: Estimand,
    compat: bool,
    mmws_algorithm: bool,
}

struct Results {
    propensity: Vec<Vec<String>>,
    balance_note: String,
    strata: Vec<Vec<String>>,
    weights: Vec<Vec<String>>,
    after: Vec<Vec<String>>,
    effect: Vec<Vec<String>>,
    effect_note: String,
    report: String,
}

fn analyse(t: &openmmws::data::Table, c: &Choices) -> Result<Results, String> {
    let get = |n: &str| t.col(n).map(|v| v.to_vec()).ok_or(format!("no variable {n}"));
    if c.covariates.is_empty() {
        return Err("Tick at least one covariate.".into());
    }
    let cv = c.covariates.iter().map(|n| get(n)).collect::<Result<Vec<_>, _>>()?;
    let mut m = Mmws::new(&get(&c.outcome)?, &get(&c.treatment)?, c.covariates.clone(), cv)?;
    m.propensity(&(0..c.covariates.len()).collect::<Vec<_>>(), c.mmws_algorithm)?;
    m.common_support(c.support.clone(), c.compat)?;
    m.stratify(c.strata, None)?;
    let b = m.balance(None, c.compat)?;
    m.weights(c.estimand, true)?;
    let e = m.estimate(&[], c.compat)?;

    let pr = m.propensity.as_ref().unwrap();
    let propensity = pr.table.iter().map(|k| vec![k.name.clone(), g(k.estimate), g(k.se), f(k.stat, 3), p(k.p)]).collect();
    let sup = m.support.as_ref().unwrap();
    let kept = sup.keep.iter().filter(|k| **k).count();
    let balance_note = format!(
        "{} of {} cases in the region of common support (logit score {} to {}).\nBalance of the score within strata: F = {} on ({}, {}) d.f., p = {}.",
        kept, m.n(), f(sup.lower, 3), f(sup.upper, 3), f(b.f, 4), b.df.0, b.df.1, p(b.p)
    );
    let strata = b
        .rows
        .iter()
        .map(|r| vec![r.stratum.to_string(), r.n0.to_string(), f(r.mean0, 4), r.n1.to_string(), f(r.mean1, 4), r.diff.map(|x| f(x, 4)).unwrap_or_default(), r.t.map(|x| f(x, 3)).unwrap_or_default(), r.p.map(p).unwrap_or_default()])
        .collect();
    let wt = m.weights.as_ref().unwrap();
    let weights = wt.table.iter().enumerate().map(|(i, r)| vec![(i + 1).to_string(), r.0.to_string(), f(r.1, 4), r.2.to_string(), f(r.3, 4)]).collect();
    let mut after = vec![];
    let score = m.score.clone().unwrap_or_default();
    let mut add = |name: &str, v: &[f64]| -> Result<(), String> {
        let x = m.weighted_balance(v, c.compat)?;
        after.push(vec![name.to_string(), f(x[0], 4), f(x[1], 3), f(x[2], 3), p(x[3]), f(x[4], 3), p(x[5])]);
        Ok(())
    };
    add("logit score", &score)?;
    for (j, n) in c.covariates.iter().enumerate() {
        if !describe::is_discrete(&m.covariates[j]) || m.covariates[j].iter().all(|v| *v == 0.0 || *v == 1.0) {
            add(n, &m.covariates[j].clone())?;
        }
    }
    let effect = (0..e.coef.len()).map(|i| vec![e.names[i].clone(), f(e.coef[i], 4), f(e.se[i], 4), f(e.t[i], 3), p(e.p[i]), f(e.se_robust[i], 4), p(e.p_robust[i])]).collect();
    let est = wt.estimand.label();
    let effect_note = format!("{est}: weighted regression of {} on {}\n({} cases, {} d.f.).", c.outcome, c.treatment, e.n, e.df);

    let mut report = format!("OpenMMWS (native experiment)\nOutcome {}; treatment {}; covariates {}\n", c.outcome, c.treatment, c.covariates.join(", "));
    report += &format!("{} cases ({} set aside for missing values)\n\n{balance_note}\n\n", m.n(), m.n_missing);
    for i in 0..e.coef.len() {
        report += &format!("{:<12} {:>10.4}  SE {:>8.4}  t {:>8.3}  p {:>7.4}   robust SE {:>8.4}  p {:>7.4}\n", e.names[i], e.coef[i], e.se[i], e.t[i], e.p[i], e.se_robust[i], e.p_robust[i]);
    }
    Ok(Results { propensity, balance_note, strata, weights, after, effect, effect_note, report })
}

// ------------------------------------------------------------------ the window

fn arg(args: &[String], k: &str) -> Option<String> {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let ui = UI::init().expect("couldn't start the user interface");
    let mut win = Window::new(&ui, "OpenMMWS (native controls, experiment)", 1100, 760, WindowType::NoMenubar);

    let data: Rc<RefCell<Option<openmmws::data::Table>>> = Rc::new(RefCell::new(None));

    // --- the steps (left)
    let mut steps = VerticalBox::new();
    steps.set_padded(true);

    let mut open_btn = Button::new("Open data file\u{2026}");
    let file_label = Label::new("No data yet: CSV, Stata (.dta) or SPSS (.sav).");
    let mut open_row = HorizontalBox::new();
    open_row.set_padded(true);
    open_row.append(open_btn.clone(), LayoutStrategy::Compact);
    open_row.append(file_label.clone(), LayoutStrategy::Stretchy);
    let mut g1 = Group::new("1  Data");
    g1.set_margined(true);
    g1.set_child(open_row);
    steps.append(g1, LayoutStrategy::Compact);

    let mut outcome = Combobox::new();
    let mut treatment = Combobox::new();
    let mut roles = Form::new();
    roles.set_padded(true);
    roles.append("Outcome", outcome.clone(), LayoutStrategy::Compact);
    roles.append("Treatment (0/1)", treatment.clone(), LayoutStrategy::Compact);
    let mut g2 = Group::new("2  Outcome and treatment");
    g2.set_margined(true);
    g2.set_child(roles);
    steps.append(g2, LayoutStrategy::Compact);

    let covs = Rc::new(RefCell::new(CovList { names: vec![], on: vec![] }));
    let cov_model = Rc::new(RefCell::new(TableModel::new(covs.clone())));
    let mut cov_table = Table::new(TableParameters::new(cov_model.clone()));
    cov_table.append_checkbox_column("Use", 0, Table::COLUMN_EDITABLE);
    cov_table.append_text_column("Covariate", 1, Table::COLUMN_READONLY);
    let mut g3 = Group::new("3  Covariates for the propensity model");
    g3.set_margined(true);
    g3.set_child(cov_table.clone());
    steps.append(g3, LayoutStrategy::Stretchy);

    let mut strata = Spinbox::new(2, 20);
    strata.set_value(5);
    let mut support = Combobox::new();
    for s in ["Full range of the other group", "Overlap of the two groups", "Caliper (0.2 SD of the logit)"] {
        support.append(s);
    }
    support.set_selected(0);
    let mut estimand = RadioButtons::new();
    estimand.append("ATE: average treatment effect");
    estimand.append("ATT: effect on the treated");
    estimand.append("ATC: effect on the controls");
    estimand.set_selected(0);
    let mut compat = Checkbox::new("Follow MMWS 2.4's own conventions (its p-values and SDs)");
    compat.set_checked(false);
    let mut mmws_alg = Checkbox::new("MMWS 2.4's propensity algorithm (stops at 1,000 iterations)");
    mmws_alg.set_checked(false);
    let mut opts = Form::new();
    opts.set_padded(true);
    opts.append("Strata", strata.clone(), LayoutStrategy::Compact);
    opts.append("Common support", support.clone(), LayoutStrategy::Compact);
    opts.append("Estimand", estimand.clone(), LayoutStrategy::Compact);
    opts.append("", compat.clone(), LayoutStrategy::Compact);
    opts.append("", mmws_alg.clone(), LayoutStrategy::Compact);
    let mut g4 = Group::new("4  Stratification and weights");
    g4.set_margined(true);
    g4.set_child(opts);
    steps.append(g4, LayoutStrategy::Compact);

    let mut run_btn = Button::new("Run analysis");
    let mut status = Label::new("");
    let mut run_row = HorizontalBox::new();
    run_row.set_padded(true);
    run_row.append(run_btn.clone(), LayoutStrategy::Compact);
    run_row.append(status.clone(), LayoutStrategy::Stretchy);
    steps.append(run_row, LayoutStrategy::Compact);

    // --- the results (right)
    let t_prop = TextTable::new(&["Term", "Coefficient", "SE", "z", "p"]);
    let t_strata = TextTable::new(&["Stratum", "n control", "Mean score", "n treated", "Mean score", "Difference", "t", "p"]);
    let t_wt = TextTable::new(&["Stratum", "n control", "Weight", "n treated", "Weight"]);
    let t_after = TextTable::new(&["Variable", "Difference", "Std. bias", "t", "p", "Robust t", "Robust p"]);
    let t_eff = TextTable::new(&["Term", "Estimate", "SE", "t", "p", "Robust SE", "Robust p"]);
    let bal_note = Label::new("");
    let eff_note = Label::new("");
    let mut report = MultilineEntry::new_nonwrapping();
    report.set_readonly(true);

    let page = |note: Option<Label>, t: &TextTable| -> VerticalBox {
        let mut v = VerticalBox::new();
        v.set_padded(true);
        if let Some(n) = note {
            v.append(n, LayoutStrategy::Compact);
        }
        v.append(t.table.clone(), LayoutStrategy::Stretchy);
        v
    };
    let mut tabs = TabGroup::new();
    tabs.append("Propensity model", page(None, &t_prop));
    tabs.append("Strata and balance", page(Some(bal_note.clone()), &t_strata));
    tabs.append("Weights", page(None, &t_wt));
    tabs.append("Balance after weighting", page(None, &t_after));
    tabs.append("Treatment effect", page(Some(eff_note.clone()), &t_eff));
    tabs.append("Report", report.clone());
    for i in 0..6 {
        tabs.set_margined(i, true);
    }

    let mut main_box = HorizontalBox::new();
    main_box.set_padded(true);
    main_box.append(steps, LayoutStrategy::Compact);
    main_box.append(tabs, LayoutStrategy::Stretchy);
    win.set_child(main_box);
    win.set_margined(true);

    // --- loading a file fills the choices
    let load = {
        let (data, covs, cov_model) = (data.clone(), covs.clone(), cov_model.clone());
        let (outcome, treatment, mut file_label) = (outcome.clone(), treatment.clone(), file_label.clone());
        move |path: &std::path::Path| -> Result<(), String> {
            let bytes = std::fs::read(path).map_err(|e| e.to_string())?;
            let name = path.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
            let t = io::read_any(&name, &bytes)?;
            outcome.clear();
            treatment.clear();
            for n in &t.names {
                outcome.append(n);
                treatment.append(n);
            }
            let old = covs.borrow().names.len();
            for i in (0..old).rev() {
                covs.borrow_mut().names.pop();
                covs.borrow_mut().on.pop();
                cov_model.borrow().notify_row_deleted(i as i32);
            }
            for (i, n) in t.names.iter().enumerate() {
                covs.borrow_mut().names.push(n.clone());
                covs.borrow_mut().on.push(false);
                cov_model.borrow().notify_row_inserted(i as i32);
            }
            file_label.set_text(&format!("{name}: {} cases, {} variables", t.cols.first().map(|c| c.len()).unwrap_or(0), t.names.len()));
            *data.borrow_mut() = Some(t);
            Ok(())
        }
    };
    let load = Rc::new(RefCell::new(load));

    open_btn.on_clicked({
        let (win, load, mut status) = (win.clone(), load.clone(), status.clone());
        move |_| {
            if let Some(path) = win.open_file() {
                if let Err(e) = (load.borrow_mut())(&path) {
                    status.set_text("");
                    win.modal_err("Couldn't open the file", &e);
                }
            }
        }
    });

    let run = {
        let (data, covs) = (data.clone(), covs.clone());
        let (outcome, treatment, strata, support, estimand, compat, mmws_alg) =
            (outcome.clone(), treatment.clone(), strata.clone(), support.clone(), estimand.clone(), compat.clone(), mmws_alg.clone());
        let (t_prop, t_strata, t_wt, t_after, t_eff) = (t_prop.clone(), t_strata.clone(), t_wt.clone(), t_after.clone(), t_eff.clone());
        let (mut bal_note, mut eff_note, mut report, mut status) = (bal_note.clone(), eff_note.clone(), report.clone(), status.clone());
        move || {
            let d = data.borrow();
            let Some(t) = d.as_ref() else {
                status.set_text("Open a data file first.");
                return;
            };
            let pick = |c: &Combobox| t.names.get(c.selected().max(-1) as usize).cloned();
            let (Some(y), Some(z)) = (pick(&outcome), pick(&treatment)) else {
                status.set_text("Choose the outcome and the treatment.");
                return;
            };
            let cl = covs.borrow();
            let covariates: Vec<String> = cl.names.iter().zip(&cl.on).filter(|(n, on)| **on && **n != y && **n != z).map(|(n, _)| n.clone()).collect();
            let ch = Choices {
                outcome: y,
                treatment: z,
                covariates,
                strata: strata.value().max(2) as usize,
                support: match support.selected() {
                    1 => SupportMethod::Overlap,
                    2 => SupportMethod::Caliper(0.2),
                    _ => SupportMethod::Full,
                },
                estimand: Estimand::from_index(estimand.selected().clamp(0, 2) as u8),
                compat: compat.checked(),
                mmws_algorithm: mmws_alg.checked(),
            };
            match analyse(t, &ch) {
                Ok(r) => {
                    t_prop.set(r.propensity);
                    t_strata.set(r.strata);
                    t_wt.set(r.weights);
                    t_after.set(r.after);
                    t_eff.set(r.effect);
                    bal_note.set_text(&r.balance_note);
                    eff_note.set_text(&r.effect_note);
                    report.set_value(&r.report);
                    status.set_text("Done.");
                }
                Err(e) => status.set_text(&format!("Couldn't run: {e}")),
            }
        }
    };
    let run = Rc::new(RefCell::new(run));
    run_btn.on_clicked({
        let run = run.clone();
        move |_| (run.borrow_mut())()
    });

    // --- arguments (for testing): DATA --outcome Y --treatment Z --covariates X1,X2 --run
    if let Some(path) = args.get(1).filter(|a| !a.starts_with("--")) {
        if let Err(e) = (load.borrow_mut())(std::path::Path::new(path)) {
            status.set_text(&format!("Couldn't open {path}: {e}"));
        }
        let names = data.borrow().as_ref().map(|t| t.names.clone()).unwrap_or_default();
        let idx = |n: &str| names.iter().position(|x| x == n).map(|i| i as i32);
        if let Some(i) = arg(&args, "--outcome").and_then(|n| idx(&n)) {
            outcome.set_selected(i);
        }
        if let Some(i) = arg(&args, "--treatment").and_then(|n| idx(&n)) {
            treatment.set_selected(i);
        }
        if let Some(cs) = arg(&args, "--covariates") {
            for n in cs.split(',') {
                if let Some(i) = idx(n) {
                    covs.borrow_mut().on[i as usize] = true;
                    cov_model.borrow().notify_row_changed(i);
                }
            }
        }
        if args.iter().any(|a| a == "--run") {
            (run.borrow_mut())();
        }
    }

    win.show();
    ui.main();
}
