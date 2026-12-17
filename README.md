# ProteinBatcher App — local patch (pr-2026-009179)

Local, unpushed candidate for the JPR Technical Note revision. This patch
modifies the **frozen app snapshot** `ProteinBatcher-App` at commit
`0e45b69809843f8b3c4132ae1df1e85520a80073` (from `baseline/checkouts/`).
**Nothing here has been pushed, released, deployed, or published anywhere;
the app repo is changed locally only.**

The patch integrates the corrected local package candidate
**ProteinBatcher 1.1.2** (`package-corrected/ProteinBatcher_1.1.2.tar.gz` — a
local candidate built on Bioconductor devel 1.1.0, **not** a published version)
into the app as a **distinct, primary estimand**, keeps the legacy workflow
untouched as a sensitivity/display estimand, and freezes all settings at run
completion so later control changes cannot alter saved results or exports.

## What changed (patch summary)

Base commit `b117a0f` = the frozen snapshot verbatim; patch commit `eaa34da`
and later on branch `local-patch-1.1.2`. Full diff: `app.patch` (also
`git diff master..local-patch-1.1.2`).

1. **Revised measured-intensity estimand (primary).** Every run now also fits
   `test_limma_measured()` (ProteinBatcher 1.1.2) on the imported,
   reference-relevelled matrix **before** the legacy 50% prefilter — i.e. on
   **all measured rows**, with no imputation anywhere. Per contrast, only the
   two involved arms enter the design, residual variance, estimability,
   eBayes and BH. Fixed rule: **strict BH `p.adj < 0.05` AND the literal
   predicate `abs(log2FC) >= log2(1.5)`** (no tolerance). Detection counts
   (`detection_counts()`) and per-contrast testability with explicit reasons
   (`estimability_measured()`) are computed and downloadable.
2. **Settings freeze.** All sidebar settings — including both thresholds — are
   captured in a settings snapshot (`pb_app_settings()`) the moment a run
   completes. Saved results, the DE summary counts, the analysis log, the
   exported R script and the run-settings JSON are functions of that snapshot
   only (`pb_app_run()`, `pb_app_log_text()`, `pb_app_script_text()`).
   **Changing the controls afterwards cannot change any saved result, count,
   log or export.** This removes the live-input behaviour of the original
   `repro_info()` (documented in the baseline audit: the File S1 log could
   print one threshold while computing at another).
3. **Distinct estimands, clearly labelled.** The DE tab shows the legacy
   summary (imputed; sensitivity/display; legacy `p.adj <= alpha`,
   `|log2FC| >= lfc` with frozen sidebar values) and a separate
   "Revised estimand" card (measured-only; fixed strict/literal rule), each
   with its own CSV exports. The Methods tab explains both and why their
   counts must never be mixed.
4. **Three distinguishable point types** in the Protein Abundance Explorer:
   **Measured** (filled circle), **Mean-filled** (filled triangle), **LDV**
   (filled diamond, R shape 18), with legend and hover text. Bars are defined explicitly:
   **solid dash = mean of completed values (measured + imputed)**,
   **dashed dash = mean of measured values only**. The full-results CSV now
   carries both (`Mean_completed_<cond>`, `Mean_measured_<cond>`).
5. **Methods tab extended** with: two estimands; significance threshold
   (strict + literal, frozen); point types and bar semantics; display
   convention; reproducibility & replay.
6. **Display convention.** Code, data and exports always carry `NoTreated`;
   on-screen prose/labels show **"unstimulated"** (`pb_app_disp_cond()`).
7. **Replay bundle.** New "Run settings, frozen (JSON)" download; the log and
   script embed the frozen-settings timestamp and both estimands' summaries.
8. **Testable core.** All pipeline/estimand/export logic moved to
   `app-functions.R` (pure functions); the qmd sources it. The testthat suite
   and the app exercise the **same code path**.
9. **RDS save/load** now travels with the frozen settings, counts and revised
   results, so a restored session exports byte-identical artifacts.
10. **`.Rprofile`** renv activation made conditional (see limitations).

Legacy tabs, plots, exports and the legacy pipeline itself are unchanged.

## How to run

Restore dependencies with `renv::restore()` before starting the App. The
lockfile pins ProteinBatcher to an exact source commit. Until that commit is
available in the package repository, a GitHub restore cannot work. The App
checks the installed version and commit; it does not install packages at
startup.

```sh
# environment used for validation (see limitations)
#   R 4.4.2 / Bioc 3.20, ProteinBatcher 1.1.2 (local tarball), DT, testthat
#   quarto 1.8.24

quarto serve ProteinBatcher_App.qmd --port 4444
# open http://localhost:4444/
```

Tests: `Rscript --vanilla -e 'source("app-functions.R"); testthat::test_dir("tests/testthat")'`

For full-data HaCaT replay (24 samples, 9,733 rows), use the standalone
script and frozen exports in `Reproducibility/app-export/` from the v5
author-review bundle. These files are separate from this repository.

## Verification evidence (this environment)

- **Tests**: 7 test files' worth of expectations in `tests/testthat/test-app-core.R`,
  **0 failures / 0 errors**, ~12 s runtime (400-protein deterministic subsample).
- **Full HaCaT run vs independent reference**: all **15 contrast x model
  families** match `validation-audit/results/corrected_package_vs_reference.csv`
  exactly — 9,733 rows, eligible/tested counts, and significant calls
  (IL13: 13/59/27/5/2; IL22: 0/1/2/0/0; COMBO: 134/225/170/180/21).
  `replay/replay_vs_reference_counts.csv`.
- **Replay equality**: rerunning from the exported frozen settings JSON gives
  **bit-identical** log2FC, p-values, significance calls and eligibility for
  all 15 families; legacy counts and revised summary identical.
- **Controls-change invariance**: log and R script regenerated after the run
  are byte-identical; they are functions of the frozen snapshot by construction.
- **Actual runtimes (this machine, 16 CPU)**: full HaCaT pipeline
  (import + legacy imputation + both estimands) **~10 s**; replay **~9 s**;
  testthat **~12 s**; `quarto serve` cold start including render
  **~1 min 35 s** to first HTTP 200.

## Runtime / environment gaps (disclosed, not forced)

1. **R/Bioc mismatch with the manuscript target.** Everything here ran on
   **R 4.4.2 / Bioc 3.20** with limma 3.62.1. The app's `renv.lock` targets
   **R 4.6.0 / Bioc 3.23** and was **not** used to build the environment (the
   lockfile's package set is not installed in this sandbox). Re-verify under
   the target runtime before submission.
2. **renv auto-activation disabled conditionally.** The shipped renv library
   contains only the renv bootstrap, so activating it shadowed the system
   library and hid knitr/rmarkdown (two failed `quarto serve` attempts are in
   `tests/raw-logs/`). `.Rprofile` now activates renv only when the project
   library actually provides knitr/rmarkdown; with a complete renv library the
   original behaviour is unchanged.
3. **Browser evidence is version-specific.** The archived local App has
   a completed Chromium check. That does not test this release candidate’s
   new startup pin, a clean lockfile restore, or the hosted build.
4. **The pinned package commit must be available before users restore the
   App environment.** Do not install from a moving branch or treat a
   successful local launch as proof that the hosted App uses the pin.
5. **Boundary precision.** The revised rule is the literal predicate; limma's
   QR solver can differ from `log2(1.5)` by ~1e-15 for an estimate computed
   exactly at the cutoff. Disclosed in the log, Methods tab and provenance;
   no tolerance applied.
6. **Legacy `p.adj <= alpha` semantics kept** in the legacy estimand (frozen
   at run time) for backward compatibility; the revised estimand uses strict
   `< 0.05`. The manuscript's unified rule is the revised one.

## Layout

```
app-functions.R            pure, testable core (settings freeze, runs, exports)
ProteinBatcher_App.qmd     patched app
tests/testthat/            app-core test suite
tests/raw-logs/            testthat.log, replay.log, quarto_launch.log (+ serve jsonl)
replay/run_hacat_replay.R  full-data run + replay + invariance script
replay/exports/            frozen settings JSON, log, R script, revised CSVs
replay/replay_report.json  replay + invariance + reference comparison results
replay/replay_vs_reference_counts.csv
sample-run-settings/       frozen sample settings for the HaCaT run + how to replay
app.patch                  code diff vs the frozen snapshot (replay outputs excluded)
```

## Provenance

- Base: `baseline/checkouts/ProteinBatcher-App_0e45b69` (frozen app commit
  `0e45b69809843f8b3c4132ae1df1e85520a80073`).
- Package: `package-corrected/ProteinBatcher_1.1.2.tar.gz` (local candidate).
- Reference for the revised estimand: `validation-audit/results/`
  (`corrected_package_vs_reference.csv` and companion tables).
- No remote pushes/releases/deployments; no ACS uploads; no credentials; no
  raw-data reprocessing. Only this local app repo was changed.
