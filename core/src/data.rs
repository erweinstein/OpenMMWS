//! Reading a data table: comma-, tab- or whitespace-separated text with a header row.
//! Empty cells, ".", "NA" and non-numeric cells are missing (NaN).

pub struct Table {
    pub names: Vec<String>,
    pub cols: Vec<Vec<f64>>,
}

impl Table {
    pub fn col(&self, name: &str) -> Option<&[f64]> {
        self.names.iter().position(|n| n == name).map(|i| self.cols[i].as_slice())
    }
}

pub fn read_delimited(text: &str) -> Result<Table, String> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let head = lines.next().ok_or("the file is empty")?;
    let sep: Option<char> = if head.contains('\t') { Some('\t') } else if head.contains(',') { Some(',') } else { None };
    let split = |l: &str| -> Vec<String> {
        let parts: Vec<&str> = match sep {
            Some(c) => l.split(c).collect(),
            None => l.split_whitespace().collect(),
        };
        parts.iter().map(|s| s.trim().trim_matches('"').to_string()).collect()
    };
    let names = split(head);
    let mut cols = vec![Vec::new(); names.len()];
    for (ln, l) in lines.enumerate() {
        let f = split(l);
        if f.len() != names.len() {
            return Err(format!("line {} has {} fields, the header has {}", ln + 2, f.len(), names.len()));
        }
        for (j, v) in f.iter().enumerate() {
            cols[j].push(v.parse::<f64>().unwrap_or(f64::NAN));
        }
    }
    Ok(Table { names, cols })
}
