# OpenMMWS with native controls (experiment)

An experiment, Nov 30, 2026: the OpenMMWS steps in one window built from each platform's own
controls, through [libui-ng](https://github.com/libui-ng/libui-ng) and the Rust crate
[`libui`](https://crates.io/crates/libui) (0.5). Win32 on Windows, Cocoa on macOS, GTK 3 on
Linux. The computations are `openmmws-core`, the same as the web app's. The main route stays the
Dioxus web app (`../app`): this folder is kept out of the workspace so the web builds don't need
GTK.

![Linux (GTK 3)](screenshots/linux-gtk-propensity.png)

## What it does

1. Open a data file (CSV, Stata or SPSS; the system's own file dialog).
2. Choose the outcome and the treatment, and tick the covariates (a native table with check boxes).
3. Strata, common support, ATE, ATT or ATC, MMWS 2.4's conventions and its propensity algorithm.
4. Run: tabs for the propensity model, the strata and the balance of the score within them, the
   weights, the balance after weighting, the treatment effect and a text report.

On the nsw_cps data (re78 on treat, eight covariates, 5 strata, full support, ATE) every number
matches the R package mmwsteps: ATE −182.3199 (SE 2073.3922, robust SE 1272.3942), as in
`core/tests/golden_nsw.csv`.

## Build

```
# Linux: GTK 3 headers and libclang
sudo apt install libgtk-3-dev libclang-dev
cargo build --release                                   # target/release/openmmws-native (0.9 MB)
# Windows, from Linux with MinGW (static C++ runtime; .cargo/config.toml)
cargo build --release --target x86_64-pc-windows-gnu    # openmmws-native.exe (4.3 MB, Windows DLLs only)
# macOS: cargo build --release on a Mac (Cocoa); not tried yet
```

`openmmws-native DATA --outcome Y --treatment Z --covariates X1,X2 --run` fills in the window
(used for the screenshots).

## What we learned

- **Small and self-contained.** 0.9 MB on Linux (GTK comes with the system), 4.3 MB for Windows
  with nothing to install; the web app's WebAssembly alone is larger.
- **Native behaviour for free:** the system's file dialogs, keyboard navigation, the platform's
  look and its accessibility support (screen readers see real controls).
- **Limits met in this window:**
  - Labels don't wrap, and a window grows to fit its widest label: long notes need line breaks.
  - A table's columns are fixed when it is made; its rows change through the model's row
    notifications (fine for results tables).
  - No way to choose a tab from code in this crate; no rich text.
  - No equation display: the web app shows the models as MathML. A native version would draw
    them itself (e.g. with a Rust TeX-layout crate rendering to a drawing area or an image).
  - Graphs would have to be drawn on libui's drawing area (`Area`) by hand.
  - On Windows, libui-ng's look is the classic Win32 one (Wine shown here); macOS not built yet.
- **Verdict:** good for small tools whose screens are forms and tables (OpenMMWS's are), weak for
  HLMSteps' equations and graphs. The Dioxus web app stays the main route; Dioxus's own native
  renderer (Blitz, pre-alpha) may later give a native window from the same code.

![Windows build under Wine](screenshots/windows-wine-propensity.png)
