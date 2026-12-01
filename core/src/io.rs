//! Reading Stata (.dta) and SPSS (.sav) data files, as MMWS 2.4 does, with no dependencies.
//! Numeric variables are read; string variables come back as missing (NaN), as MMWS can't use
//! them either. Missing values (Stata's . to .z, SPSS's system- and user-missing values) are NaN.
//!
//! Stata: releases 113 to 115 (Stata 8 to 12) and 117 to 119 (Stata 13 and later).
//! SPSS: uncompressed and bytecode-compressed .sav files; ZLIB-compressed .zsav files are not read.

use crate::data::Table;

struct Rd<'a> {
    b: &'a [u8],
    pos: usize,
    le: bool,
}

impl<'a> Rd<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], String> {
        if self.pos + n > self.b.len() {
            return Err("the file ends early".into());
        }
        let s = &self.b[self.pos..self.pos + n];
        self.pos += n;
        Ok(s)
    }
    fn arr<const N: usize>(&mut self) -> Result<[u8; N], String> {
        let mut a = [0u8; N];
        a.copy_from_slice(self.take(N)?);
        if !self.le {
            a.reverse();
        }
        Ok(a)
    }
    fn u8(&mut self) -> Result<u8, String> {
        Ok(self.take(1)?[0])
    }
    fn u16(&mut self) -> Result<u16, String> {
        Ok(u16::from_le_bytes(self.arr::<2>()?))
    }
    fn i32(&mut self) -> Result<i32, String> {
        Ok(i32::from_le_bytes(self.arr::<4>()?))
    }
    fn u32(&mut self) -> Result<u32, String> {
        Ok(u32::from_le_bytes(self.arr::<4>()?))
    }
    fn u64(&mut self) -> Result<u64, String> {
        Ok(u64::from_le_bytes(self.arr::<8>()?))
    }
    fn f64(&mut self) -> Result<f64, String> {
        Ok(f64::from_le_bytes(self.arr::<8>()?))
    }
    fn expect(&mut self, tag: &str) -> Result<(), String> {
        let t = self.take(tag.len())?;
        if t != tag.as_bytes() {
            return Err(format!("expected {tag} in the Stata file"));
        }
        Ok(())
    }
}

fn cstr(b: &[u8]) -> String {
    let end = b.iter().position(|&c| c == 0).unwrap_or(b.len());
    String::from_utf8_lossy(&b[..end]).trim().to_string()
}

/// Read a data file by its contents: Stata (.dta), SPSS (.sav) or delimited text.
pub fn read_any(name: &str, bytes: &[u8]) -> Result<Table, String> {
    let lower = name.to_lowercase();
    if lower.ends_with(".dta") || bytes.starts_with(b"<stata_dta>") || (bytes.len() > 4 && (113..=115).contains(&bytes[0]) && bytes[2] == 1) {
        read_dta(bytes)
    } else if lower.ends_with(".sav") || lower.ends_with(".zsav") || bytes.starts_with(b"$FL2") || bytes.starts_with(b"$FL3") {
        read_sav(bytes)
    } else {
        crate::data::read_delimited(&String::from_utf8_lossy(bytes))
    }
}

/// Stata .dta, releases 113-115 and 117-119.
pub fn read_dta(b: &[u8]) -> Result<Table, String> {
    if b.starts_with(b"<stata_dta>") {
        return read_dta_new(b);
    }
    if b.len() < 109 {
        return Err("not a Stata file".into());
    }
    let release = b[0];
    if !(113..=115).contains(&release) {
        return Err(format!("Stata release {release} isn't supported (113-115 and 117-119 are)"));
    }
    let le = b[1] == 2;
    let mut r = Rd { b, pos: 4, le };
    let k = r.u16()? as usize;
    let n = r.u32()? as usize;
    r.take(81 + 18)?;
    let types: Vec<u16> = r.take(k)?.iter().map(|&t| t as u16).collect();
    let names: Vec<String> = (0..k).map(|_| r.take(33).map(cstr)).collect::<Result<_, _>>()?;
    r.take(2 * (k + 1))?;
    r.take(k * if release == 113 { 12 } else { 49 })?;
    r.take(k * 33)?;
    r.take(k * 81)?;
    loop {
        let t = r.u8()?;
        let len = r.i32()? as usize;
        if t == 0 && len == 0 {
            break;
        }
        r.take(len)?;
    }
    // old type codes: 251 byte, 252 int, 253 long, 254 float, 255 double, 1-244 str#
    let ty: Vec<u16> = types
        .iter()
        .map(|&t| match t {
            251 => 65530,
            252 => 65529,
            253 => 65528,
            254 => 65527,
            255 => 65526,
            s => s,
        })
        .collect();
    dta_data(&mut r, &names, &ty, n)
}

fn read_dta_new(b: &[u8]) -> Result<Table, String> {
    let mut r = Rd { b, pos: 0, le: true };
    r.expect("<stata_dta><header><release>")?;
    let rel: u32 = String::from_utf8_lossy(r.take(3)?).parse().map_err(|_| "unreadable Stata release")?;
    if !(117..=119).contains(&rel) {
        return Err(format!("Stata release {rel} isn't supported"));
    }
    r.expect("</release><byteorder>")?;
    r.le = r.take(3)? == b"LSF";
    r.expect("</byteorder><K>")?;
    let k = if rel == 119 { r.u32()? as usize } else { r.u16()? as usize };
    r.expect("</K><N>")?;
    let n = if rel == 117 { r.u32()? as usize } else { r.u64()? as usize };
    r.expect("</N><label>")?;
    let ll = if rel == 117 { r.u8()? as usize } else { r.u16()? as usize };
    r.take(ll)?;
    r.expect("</label><timestamp>")?;
    let tl = r.u8()? as usize;
    r.take(tl)?;
    r.expect("</timestamp></header><map>")?;
    let map: Vec<u64> = (0..14).map(|_| r.u64()).collect::<Result<_, _>>()?;
    r.expect("</map><variable_types>")?;
    let types: Vec<u16> = (0..k).map(|_| r.u16()).collect::<Result<_, _>>()?;
    r.expect("</variable_types><varnames>")?;
    let w = if rel == 117 { 33 } else { 129 };
    let names: Vec<String> = (0..k).map(|_| r.take(w).map(cstr)).collect::<Result<_, _>>()?;
    r.pos = map[9] as usize;
    r.expect("<data>")?;
    dta_data(&mut r, &names, &types, n)
}

fn dta_data(r: &mut Rd, names: &[String], ty: &[u16], n: usize) -> Result<Table, String> {
    let k = names.len();
    let mut cols = vec![Vec::with_capacity(n); k];
    for _ in 0..n {
        for j in 0..k {
            let v = match ty[j] {
                65530 => {
                    let v = r.u8()? as i8;
                    if v > 100 { f64::NAN } else { v as f64 }
                }
                65529 => {
                    let v = r.u16()? as i16;
                    if v > 32740 { f64::NAN } else { v as f64 }
                }
                65528 => {
                    let v = r.i32()?;
                    if v > 2_147_483_620 { f64::NAN } else { v as f64 }
                }
                65527 => {
                    let v = f32::from_bits(r.u32()?);
                    if !(v <= 1.701e38) { f64::NAN } else { v as f64 }
                }
                65526 => {
                    let v = r.f64()?;
                    if !(v <= 8.988e307) { f64::NAN } else { v }
                }
                32768 => {
                    r.take(8)?;
                    f64::NAN
                }
                s if (1..=2045).contains(&s) => {
                    r.take(s as usize)?;
                    f64::NAN
                }
                t => return Err(format!("unknown Stata variable type {t}")),
            };
            cols[j].push(v);
        }
    }
    Ok(Table { names: names.to_vec(), cols })
}

/// SPSS .sav (uncompressed or bytecode-compressed).
pub fn read_sav(b: &[u8]) -> Result<Table, String> {
    if b.starts_with(b"$FL3") {
        return Err("ZLIB-compressed SPSS files (.zsav) can't be read; save the file uncompressed or as .sav".into());
    }
    if !b.starts_with(b"$FL2") || b.len() < 176 {
        return Err("not an SPSS file".into());
    }
    let layout_le = i32::from_le_bytes([b[64], b[65], b[66], b[67]]);
    let le = layout_le == 2 || layout_le == 3;
    let mut r = Rd { b, pos: 64, le };
    r.i32()?;
    r.i32()?; // nominal case size
    let compression = r.i32()?;
    if compression == 2 {
        return Err("ZLIB-compressed SPSS files can't be read".into());
    }
    r.i32()?; // weight index
    let ncases = r.i32()?;
    let bias = r.f64()?;
    r.pos = 176;
    // variable records: one per 8-byte element of a case
    struct V {
        width: i32,
        name: String,
        miss: Vec<f64>,
        range: Option<(f64, f64)>,
    }
    let mut elems: Vec<V> = Vec::new();
    let mut long_names: Vec<(String, String)> = Vec::new();
    loop {
        let rt = r.i32()?;
        match rt {
            2 => {
                let width = r.i32()?;
                let has_label = r.i32()?;
                let nmiss = r.i32()?;
                r.i32()?;
                r.i32()?;
                let name = String::from_utf8_lossy(r.take(8)?).trim().to_string();
                if has_label == 1 {
                    let len = r.i32()? as usize;
                    r.take(len.div_ceil(4) * 4)?;
                }
                let vals: Vec<f64> = (0..nmiss.unsigned_abs()).map(|_| r.f64()).collect::<Result<_, _>>()?;
                let (miss, range) = match nmiss {
                    -2 => (vec![], Some((vals[0], vals[1]))),
                    -3 => (vec![vals[2]], Some((vals[0], vals[1]))),
                    _ => (vals, None),
                };
                elems.push(V { width, name, miss, range });
            }
            3 => {
                let cnt = r.i32()?;
                for _ in 0..cnt {
                    r.take(8)?;
                    let len = r.u8()? as usize;
                    r.take((len + 1).div_ceil(8) * 8 - 1)?;
                }
            }
            4 => {
                let cnt = r.i32()? as usize;
                r.take(4 * cnt)?;
            }
            6 => {
                let cnt = r.i32()? as usize;
                r.take(80 * cnt)?;
            }
            7 => {
                let sub = r.i32()?;
                let size = r.i32()? as usize;
                let count = r.i32()? as usize;
                let data = r.take(size * count)?;
                if sub == 13 {
                    for pair in String::from_utf8_lossy(data).split('\t') {
                        if let Some((s, l)) = pair.split_once('=') {
                            long_names.push((s.trim().to_string(), l.trim().to_string()));
                        }
                    }
                }
            }
            999 => {
                r.i32()?;
                break;
            }
            t => return Err(format!("unknown SPSS record type {t}")),
        }
    }
    // the variables (numeric, or the first element of a string)
    let vars: Vec<usize> = (0..elems.len()).filter(|&i| elems[i].width >= 0).collect();
    let names: Vec<String> = vars
        .iter()
        .map(|&i| {
            let s = &elems[i].name;
            long_names.iter().find(|(a, _)| a.eq_ignore_ascii_case(s)).map(|(_, l)| l.clone()).unwrap_or_else(|| s.clone())
        })
        .collect();
    let ne = elems.len();
    let sysmis = -f64::MAX;
    let mut cols: Vec<Vec<f64>> = vec![Vec::new(); vars.len()];
    let col_of: Vec<Option<usize>> = (0..ne).map(|i| vars.iter().position(|&v| v == i)).collect();
    let push = |e: usize, v: f64, cols: &mut Vec<Vec<f64>>| {
        if let Some(c) = col_of[e] {
            let var = &elems[e];
            let x = if var.width != 0 || v == sysmis || v.is_nan() || var.miss.contains(&v) || var.range.is_some_and(|(lo, hi)| v >= lo && v <= hi) { f64::NAN } else { v };
            cols[c].push(x);
        }
    };
    if compression == 0 {
        let mut c = 0usize;
        while r.pos + 8 * ne <= b.len() && (ncases < 0 || c < ncases as usize) {
            for e in 0..ne {
                let v = r.f64()?;
                push(e, v, &mut cols);
            }
            c += 1;
        }
    } else {
        // bytecode: blocks of 8 codes, each 253 followed (after the block) by its 8-byte value
        let mut e = 0usize;
        let mut c = 0usize;
        'outer: while r.pos + 8 <= b.len() {
            let codes = r.take(8)?;
            for &code in codes {
                let v = match code {
                    0 => continue,
                    252 => break 'outer,
                    253 => r.f64()?,
                    254 => 0.0,
                    255 => sysmis,
                    k => k as f64 - bias,
                };
                push(e, v, &mut cols);
                e += 1;
                if e == ne {
                    e = 0;
                    c += 1;
                    if ncases >= 0 && c == ncases as usize {
                        break 'outer;
                    }
                }
            }
        }
    }
    let n = cols.iter().map(|c| c.len()).min().unwrap_or(0);
    for c in cols.iter_mut() {
        c.truncate(n);
    }
    Ok(Table { names, cols })
}

/// Write a table as comma-separated text (missing values as empty cells).
pub fn write_csv(t: &Table) -> String {
    let mut s = t.names.join(",");
    s.push('\n');
    let n = t.cols.first().map(|c| c.len()).unwrap_or(0);
    for i in 0..n {
        let row: Vec<String> = t.cols.iter().map(|c| if c[i].is_nan() { String::new() } else { format!("{}", c[i]) }).collect();
        s.push_str(&row.join(","));
        s.push('\n');
    }
    s
}

/// Write an uncompressed SPSS .sav file (numeric variables), the form HLM and MMWS read.
pub fn write_sav(t: &Table) -> Vec<u8> {
    let mut o: Vec<u8> = Vec::new();
    let n = t.cols.first().map(|c| c.len()).unwrap_or(0);
    let k = t.names.len();
    let pad = |s: &str, w: usize| -> Vec<u8> {
        let mut v: Vec<u8> = s.bytes().take(w).collect();
        v.resize(w, b' ');
        v
    };
    o.extend(b"$FL2");
    o.extend(pad("@(#) SPSS DATA FILE OpenMMWS", 60));
    for v in [2i32, k as i32, 0, 0, n as i32] {
        o.extend(v.to_le_bytes());
    }
    o.extend(100f64.to_le_bytes());
    o.extend(pad("01 Jan 26", 9));
    o.extend(pad("00:00:00", 8));
    o.extend(pad("", 64));
    o.extend([0u8; 3]);
    // short names: V1..Vk unless the name is a valid 8-character name; long names in record 7.13
    let mut shorts = Vec::new();
    for (j, nm) in t.names.iter().enumerate() {
        let up = nm.to_uppercase();
        let ok = up.len() <= 8 && up.chars().next().is_some_and(|c| c.is_ascii_alphabetic() || c == '@') && up.chars().all(|c| c.is_ascii_alphanumeric() || "_.@#$".contains(c));
        let s = if ok && !shorts.contains(&up) { up } else { format!("V{}", j + 1) };
        shorts.push(s);
    }
    for s in &shorts {
        for v in [2i32, 0, 0, 0, 0x050802, 0x050802] {
            o.extend(v.to_le_bytes());
        }
        o.extend(pad(s, 8));
    }
    // machine integer info (7.3) and floating point info (7.4)
    for v in [7i32, 3, 4, 8, 1, 0, 0, 1, 1, 2, 2, 1252] {
        o.extend(v.to_le_bytes());
    }
    for v in [7i32, 4, 8, 3] {
        o.extend(v.to_le_bytes());
    }
    for v in [-f64::MAX, f64::MAX, -f64::MAX * 0.9999999999999999] {
        o.extend(v.to_le_bytes());
    }
    let long: Vec<String> = shorts.iter().zip(&t.names).map(|(s, l)| format!("{s}={l}")).collect();
    let lb = long.join("\t").into_bytes();
    for v in [7i32, 13, 1, lb.len() as i32] {
        o.extend(v.to_le_bytes());
    }
    o.extend(&lb);
    for v in [999i32, 0] {
        o.extend(v.to_le_bytes());
    }
    for i in 0..n {
        for c in &t.cols {
            let v = if c[i].is_nan() { -f64::MAX } else { c[i] };
            o.extend(v.to_le_bytes());
        }
    }
    o
}
