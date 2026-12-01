// The Stata and SPSS readers against the same data written by haven (tests/make_golden.R).
use openmmws::{data, io};

fn read(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

#[test]
fn stata_and_spss_files_read_like_the_csv() {
    let csv = data::read_delimited(&String::from_utf8(read("tut.csv")).unwrap()).unwrap();
    // the .dta files aren't kept in the repository (no .dta files in public repositories);
    // tests/make_golden.R writes them, and those not present are skipped
    for f in ["tut_v8.dta", "tut_v10.dta", "tut_v12.dta", "tut_v13.dta", "tut_v14.dta", "tut_v15.dta", "tut_none.sav", "tut_byte.sav"] {
        if !std::path::Path::new(&format!("{}/tests/data/{f}", env!("CARGO_MANIFEST_DIR"))).exists() {
            eprintln!("skipped {f} (run tests/make_golden.R to write it)");
            continue;
        }
        let t = io::read_any(f, &read(f)).unwrap();
        assert_eq!(t.names, csv.names, "{f}: names");
        for (j, nm) in csv.names.iter().enumerate() {
            let (a, b) = (&t.cols[j], &csv.cols[j]);
            assert_eq!(a.len(), b.len(), "{f}: {nm} length");
            for i in 0..a.len() {
                let same = (a[i].is_nan() && b[i].is_nan()) || (a[i] - b[i]).abs() <= 1e-6 * b[i].abs().max(1.0);
                assert!(same, "{f}: {nm}[{i}] {} vs {}", a[i], b[i]);
            }
        }
    }
    // and an SPSS file written here reads back
    let back = io::read_sav(&io::write_sav(&csv)).unwrap();
    assert_eq!(back.names, csv.names);
    for j in 0..csv.cols.len() {
        for i in 0..csv.cols[j].len() {
            let (a, b) = (back.cols[j][i], csv.cols[j][i]);
            assert!((a.is_nan() && b.is_nan()) || a == b);
        }
    }
}
