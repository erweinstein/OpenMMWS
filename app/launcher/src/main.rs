//! OpenMMWS on this computer: serves the web app's files (the `public` folder next to this
//! program) on 127.0.0.1 with a free port and opens the browser. Nothing is sent anywhere else;
//! every computation runs in the browser. Standard library only.
//!
//! `OpenMMWS [--no-browser] [--port N] [folder]`

use std::io::{BufRead, BufReader, Read, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};

fn mime(p: &Path) -> &'static str {
    match p.extension().and_then(|e| e.to_str()).unwrap_or("") {
        "html" => "text/html; charset=utf-8",
        "js" => "text/javascript",
        "css" => "text/css",
        "wasm" => "application/wasm",
        "svg" => "image/svg+xml",
        "png" => "image/png",
        "ico" => "image/x-icon",
        "json" => "application/json",
        _ => "application/octet-stream",
    }
}

fn handle(mut s: TcpStream, root: &Path) {
    let mut r = BufReader::new(match s.try_clone() {
        Ok(c) => c,
        Err(_) => return,
    });
    let mut line = String::new();
    if r.read_line(&mut line).is_err() {
        return;
    }
    // drain the headers
    loop {
        let mut h = String::new();
        if r.read_line(&mut h).is_err() || h == "\r\n" || h.is_empty() {
            break;
        }
    }
    let path = line.split_whitespace().nth(1).unwrap_or("/");
    let path = path.split('?').next().unwrap_or("/");
    let rel: PathBuf = path.trim_start_matches('/').split('/').filter(|c| !c.is_empty() && *c != "." && *c != "..").collect();
    let mut f = root.join(&rel);
    if rel.as_os_str().is_empty() || !f.is_file() {
        f = root.join("index.html"); // the app's single page
    }
    let mut body = Vec::new();
    let ok = std::fs::File::open(&f).and_then(|mut h| h.read_to_end(&mut body)).is_ok();
    let head = if ok {
        format!("HTTP/1.1 200 OK\r\nContent-Type: {}\r\nContent-Length: {}\r\nCache-Control: no-cache\r\nConnection: close\r\n\r\n", mime(&f), body.len())
    } else {
        body = b"not found".to_vec();
        "HTTP/1.1 404 Not Found\r\nContent-Length: 9\r\nConnection: close\r\n\r\n".to_string()
    };
    let _ = s.write_all(head.as_bytes());
    let _ = s.write_all(&body);
}

fn open_browser(url: &str) {
    #[cfg(target_os = "windows")]
    let _ = std::process::Command::new("cmd").args(["/C", "start", "", url]).spawn();
    #[cfg(target_os = "macos")]
    let _ = std::process::Command::new("open").arg(url).spawn();
    #[cfg(all(unix, not(target_os = "macos")))]
    let _ = std::process::Command::new("xdg-open").arg(url).spawn();
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let no_browser = args.iter().any(|a| a == "--no-browser");
    let port: u16 = args.iter().position(|a| a == "--port").and_then(|i| args.get(i + 1)).and_then(|p| p.parse().ok()).unwrap_or(0);
    let root = args
        .iter()
        .enumerate()
        .filter(|(i, a)| !a.starts_with("--") && (*i == 0 || args[i - 1] != "--port"))
        .map(|(_, a)| PathBuf::from(a))
        .next()
        .unwrap_or_else(|| std::env::current_exe().ok().and_then(|e| e.parent().map(|p| p.join("public"))).unwrap_or_else(|| PathBuf::from("public")));
    if !root.join("index.html").is_file() {
        eprintln!("OpenMMWS: can't find the app's files ({}); keep the public folder next to this program.", root.display());
        std::process::exit(1);
    }
    let l = TcpListener::bind(("127.0.0.1", port)).expect("couldn't open a port on 127.0.0.1");
    let url = format!("http://127.0.0.1:{}/", l.local_addr().unwrap().port());
    println!("OpenMMWS is running at {url}\nKeep this window open while you use it; close it to stop.");
    if !no_browser {
        open_browser(&url);
    }
    for s in l.incoming().flatten() {
        let root = root.clone();
        std::thread::spawn(move || handle(s, &root));
    }
}
