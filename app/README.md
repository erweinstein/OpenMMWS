# OpenMMWS app

The step-by-step interface of OpenMMWS, in the same design as the HLMSteps app: a menu bar, the
steps on the left (drawn as a line with stations), the current step's choices in the middle, its
results on the right, and MMWS's two status lights in the status bar. Written in Rust with Dioxus
0.7.9 and compiled to WebAssembly; every computation is done in the browser by `openmmws-core`
(`../core`), so the web version needs only a server for its files, and nothing the user opens
leaves the computer.

## The steps (MMWS 2.4's screens)

1. **Data and variables.** File → Open data file (comma- or tab-separated text, Stata .dta of
   Stata 8 and later, SPSS .sav, uncompressed or compressed) or an example (the nsw_cps data; the
   made-up tutoring data; made-up data on three programs). Each variable gets a role: ID,
   outcome, treatment, important covariate, other covariate (a candidate for backward removal)
   or Bal. score (a logit computed elsewhere); discrete covariates are marked (whole numbers, at most 10 values, by default).
   Buttons: Show descriptives, Show bivariate stats (before weighting), Tolerance table, and Do
   regression (backward removal of other covariates). When the treatment has three or more
   categories, **Run MMWS for a multivalued treatment** (with the number of strata and full range
   or common support) fits a multinomial propensity model, forms strata and weights for each
   category (Hong, 2012), checks balance and estimates each category's effect against the first,
   optionally adjusted for chosen covariates. The data can then be saved with each case's stratum
   and score for every category and its weight (.csv or .sav), and when values are missing,
   **Impute and pool** imputes them (indicators of the treatment categories are in the
   imputation model), runs the analysis on each completed data set and pools the effects by
   Rubin's rules. Steps 2 to 7 are for a 0/1 treatment. File → Open example: three programs (made-up data,
   `mmwsteps/inst/extdata/multi/`) shows it.
2. **Propensity score.** Logistic regression of the treatment on every covariate, by maximum
   likelihood or MMWS 2.4's clipped algorithm; or the user's own balancing score.
3. **Common support.** Full range, common support (the overlap of the two groups' ranges; with
   compatibility on, the treated group's range as in MMWS 2.4) or common support with calipers
   (0.2 SD by default), with a histogram of the score by group and the bounds; Relative
   descriptives.
4. **Strata.** The number of strata (blocks of ceiling(n/k) cases, as MMWS forms them), the
   stratum table with the F test (first status light), a histogram with the cut points, editable
   cut points and Reset to default, and the balance within strata of any covariate.
5. **Weights and balance.** The MMWS table (ATE weights, or ATT or ATC), then the balance-checking
   tables after weighting with the summary counts (second status light).
6. **Treatment effect.** Weighted least squares of the outcome on the treatment, optionally with
   covariates, with model-based and robust SEs. When cases are missing values of the variables
   used, **Multiple imputation** imputes them (the number of imputations and the seed can be
   set), runs steps 2 to 6 on each completed data set with the current settings, and pools the
   estimates by Rubin's rules (with the d.f. and the fraction of missing information).
7. **Sensitivity analysis.** MMWS's table of ζ, λ, the bias ζλ and the adjusted effect with 95%
   intervals.

File → Save data with strata and weights (.csv or SPSS .sav; adds stratum, mmws_wgt, eta and phi,
as MMWS does, renamed if the data already have such names) and Save results (.html, every step's
tables and graphs in one file, which Word opens).

Options → **MMWS 2.4 compatibility** reproduces MMWS 2.4's output, including what it computes
incorrectly (see Help → How OpenMMWS differs from MMWS 2.4 and `docs/MMWS-program-internals.md`).
It doesn't reproduce MMWS 2.4's row-pairing bug after common support.

Screenshots (nsw_cps data): `screenshots/` (`6-multiple-imputation.png`: the nsw_cps data with
10% of education, married, re74 and re75 deleted at random, `core/tests/data/nsw_mi.csv`).

## Checks

- The core's tests (`cargo test -p openmmws-core`) compare every step with the R package
  `mmwsteps` on the nsw_cps data, default and MMWS-compatible, and the Stata and SPSS readers with
  the same data written by haven (Stata 8 to 15; SPSS uncompressed and compressed).
- The app was driven in headless Chrome (Playwright) through every step on the nsw_cps data, with
  compatibility off and on; every number shown matched `mmwsteps` (for example the treatment
  effect 736.7680, SEs 2015.4771 and 1439.7050, and with compatibility 295.7926). On the made-up
  tutoring data with compatibility on, the stratum table, the weights and the balance-checking
  tables (2 and 5 strata) match MMWS 2.4's own output on Windows 11
  (`mmwsteps/inst/extdata/tutoring/`) to every printed digit.
- Saved .sav files read back in R (haven) with the same values as the .csv.
- The multivalued analysis of the three-programs example gives in the app the same numbers as
  `mmwsteps::mmws_multi` (effects 2.3910 and 3.5528, SEs 0.6391 and 0.7857); the core's test
  checks every table against it, with the full range and with common support.
- The multivalued analysis adjusted for pretest, and the saved weights and scores, equal
  `mmws_multi()`'s; with values missing (`core/tests/data/multi_mi.csv`, 200 imputations, seed
  1) the app gives the command line's pooled numbers (program 1: 1.6765, SE 0.4947; program 2:
  2.8103, SE 0.6423), within Monte Carlo error of `mmws_multi_impute()`'s (1.6856 and 2.8131).
- Multiple imputation on `core/tests/data/nsw_mi.csv` (200 imputations, seed 1) gives in the app
  the same pooled numbers as the command line (treatment effect 20.8488, SE 2124.6950, robust SE
  1525.0878); `mmwsteps::mmws_impute` (its own random numbers) gives 30.75, 2137.29 and 1511.31,
  within Monte Carlo error.

## Build

```
rustup target add wasm32-unknown-unknown x86_64-pc-windows-gnu
cargo install dioxus-cli --version 0.7.9
cd app && dx build --platform web --release --features web
# the files: ../target/dx/openmmws-app/release/web/public
cargo build --release -p openmmws-local                                   # Linux/macOS launcher
cargo build --release -p openmmws-local --target x86_64-pc-windows-gnu    # Windows (MinGW linker)
```

`OpenMMWS` (the launcher, `launcher/`) serves the `public` folder next to it on 127.0.0.1 with a
free port and opens the browser; `OpenMMWS --no-browser --port 8090 PATH` serves PATH on a fixed
port. The Windows download is `OpenMMWS.exe` with the `public` folder beside it (checked under
Wine).

## On the Lightsail server

The app is a set of static files, so any web server can serve it; no R, no sign-in. On the course
server, beside HLMSteps:

1. Copy the zip up and unpack it (as for the other zips):
   `cd ~ && unzip -oq openmmws-app.zip` (it unpacks into `~/openmmws-app`).
2. Put the files where Caddy can read them, e.g. `sudo mkdir -p /srv/openmmws && sudo cp -r
   ~/openmmws-app/web/public/. /srv/openmmws/` (mount `/srv/openmmws` into the Caddy container
   if Caddy runs in Docker).
3. Add a site to the Caddyfile and reload Caddy:

   ```
   openmmws.3-19-25-47.sslip.io {
       root * /srv/openmmws
       try_files {path} /index.html
       file_server
   }
   ```

   Caddy gets the certificate itself, as for the other addresses, and serves `.wasm` files with
   the right type.

Alternatively run the launcher on the server (`OpenMMWS --no-browser --port 8091
~/openmmws-app/web/public`, it listens on 127.0.0.1 only) and point Caddy at it with
`reverse_proxy 127.0.0.1:8091`. Since nothing is computed or stored on the server, the address
can be open to anyone, or put behind the desktops' login like HLMSteps if preferred.

## Not yet

MMWS's imputation of missing covariates (cases with missing values are set aside; impute
elsewhere first) and its mediator option; saving and reopening an analysis; a desktop build with
its own window (the launcher uses the browser instead, as HLMSteps' Windows build does).
