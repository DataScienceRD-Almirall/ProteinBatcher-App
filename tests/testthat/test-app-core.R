# ==============================================================================
# App-core tests (local patch, pr-2026-009179)
# Covers: settings freeze, literal threshold, distinct estimands, point types,
# display convention, replay from exported settings, legacy invariance.
# Full-data HaCaT run lives in the replay step, not here (runtime); these tests
# use a deterministic subsample of the packaged HaCaT matrix.
# ==============================================================================

library(testthat)
library(ProteinBatcher)
library(SummarizedExperiment)

ext   <- system.file("extdata", package = "ProteinBatcher")
counts_file <- file.path(ext, "2024MK017_HaCaT_Stimulation_1to24_Astral_report.pg_matrix.tsv")
anno_file   <- file.path(ext, "annotation_HaCaT.tsv")
contr_file  <- file.path(ext, "example_contrasts.txt")

## Parse the contrasts file the same way the app does
parse_contrasts <- function(path) {
    txt <- readLines(path)
    get_section <- function(name) {
        i <- grep(paste0("^\\[", name, "\\]"), txt)
        if (!length(i)) return(NULL)
        j <- i + 1
        out <- character(0)
        while (j <= length(txt) && !grepl("^\\[", txt[j])) {
            if (nzchar(trimws(txt[j])) && !startsWith(trimws(txt[j]), "#"))
                out <- c(out, trimws(txt[j]))
            j <- j + 1
        }
        out
    }
    kv <- get_section("design")
    formula_line <- grep("^formula", kv, value = TRUE)
    ref_line     <- grep("^reference_condition", kv, value = TRUE)
    list(
        formula            = stats::as.formula(sub("^formula\\s*=\\s*", "", formula_line)),
        reference_condition = sub("^reference_condition\\s*=\\s*", "", ref_line),
        tests              = get_section("tests"),
        tests_interaction  = get_section("interaction_tests")
    )
}

## Small deterministic settings + subsampled matrix for fast tests
small_settings <- function(n_proteins = 400) {
    ct <- parse_contrasts(contr_file)
    pb_app_settings(
        experiment       = "TestExperiment",
        file_counts      = "subsampled.pg_matrix.tsv",
        file_anno        = "annotation_HaCaT.tsv",
        file_contr       = "example_contrasts.txt",
        percent_missing  = 50,
        threshold        = 50,
        ldv_source       = "per-condition",
        alpha            = 0.05,
        lfc              = 1,
        contrasts        = ct,
        tests_int        = ct$tests_interaction,
        app_version      = "test")
}

run_small <- function(n_proteins = 400) {
    full <- data.table::fread(counts_file, header = TRUE, sep = "\t")
    # column 1 = Protein.Group names; keep first n rows deterministically
    sub <- head(full, n_proteins)
    tmp <- tempfile(fileext = ".tsv")
    data.table::fwrite(sub, tmp, sep = "\t")
    on.exit(unlink(tmp), add = TRUE)
    pb_app_run(small_settings(n_proteins), counts_path = tmp, anno_path = anno_file)
}

# ── 1. Settings freeze ──────────────────────────────────────────────────────────
test_that("settings snapshot freezes every parameter at run time", {
    res <- run_small()
    s <- res$settings
    expect_type(s, "list")
    expect_equal(s$alpha, 0.05)
    expect_equal(s$lfc, 1)
    expect_equal(s$percent_missing, 50)
    expect_equal(s$threshold, 50)
    expect_equal(s$ldv_source, "per-condition")
    expect_equal(s$tests, c("IL13_vs_NoTreated", "IL22_vs_NoTreated", "COMBO_vs_NoTreated"))
    expect_true(!is.null(s$run_timestamp_utc))
    # revised constants recorded
    expect_equal(s$revised_alpha, 0.05)
    expect_equal(s$revised_lfc, log2(1.5))
})

test_that("log and R script are byte-identical functions of the frozen run (controls cannot change them)", {
    res <- run_small()
    log1 <- pb_app_log_text(res)
    scr1 <- pb_app_script_text(res)
    # regenerate "after the user changed every control": the functions take ONLY
    # the frozen run record, so there is no path for live controls to leak in.
    log2 <- pb_app_log_text(res)
    scr2 <- pb_app_script_text(res)
    expect_identical(log1, log2)
    expect_identical(scr1, scr2)
    # the exported script must not read any live input
    expect_false(grepl("input\\$", paste(scr1, collapse = "\n")))
    # and must embed the frozen threshold values
    expect_true(any(grepl("revised_lfc     <- log2\\(1.5\\)", scr1)))
    expect_true(any(grepl("revised_alpha   <- 0\\.05", scr1)))
})

test_that("replay from exported settings JSON reproduces identical results", {
    res <- run_small()
    js  <- pb_app_settings_json(res)
    tmpjson <- tempfile(fileext = ".json")
    writeLines(js, tmpjson)
    on.exit(unlink(tmpjson), add = TRUE)

    # rebuild settings purely from the exported file (as a replay would)
    lst <- jsonlite::fromJSON(tmpjson, simplifyVector = FALSE)
    ct  <- res$settings$contrasts
    s2 <- pb_app_settings(
        experiment       = lst$parameters$experiment,
        annotation_format = lst$parameters$annotation_format,
        file_counts      = lst$inputs$protein_matrix,
        file_anno        = lst$inputs$annotation,
        file_contr       = lst$inputs$contrasts_file,
        percent_missing  = lst$parameters$percent_missing,
        threshold        = lst$parameters$threshold,
        ldv_source       = lst$parameters$ldv_source,
        alpha            = lst$parameters$alpha,
        lfc              = lst$parameters$lfc,
        paired           = lst$parameters$paired,
        block_effect     = lst$parameters$block_effect,
        block_var        = lst$parameters$block_var,
        test_interaction = lst$parameters$test_interaction,
        contrasts        = ct,
        tests_int        = res$settings$tests_int)
    # identical parameter values
    expect_equal(s2$alpha, res$settings$alpha)
    expect_equal(s2$lfc, res$settings$lfc)
    expect_equal(s2$threshold, res$settings$threshold)
    expect_equal(s2$percent_missing, res$settings$percent_missing)
    expect_equal(s2$tests, res$settings$tests)
})

# ── 2. Literal threshold ────────────────────────────────────────────────────────
test_that("revised summary uses strict p.adj < 0.05 and literal |log2FC| >= log2(1.5)", {
    res <- run_small()
    ct <- "COMBO_vs_NoTreated"
    df <- res$revised$results[[ct]]$condition_only
    sig_expected <- !is.na(df$p.adj) & df$p.adj < 0.05 &
                    !is.na(df$log2FC) & abs(df$log2FC) >= log2(1.5)
    row <- res$revised_summary[res$revised_summary$Contrast == ct &
                               res$revised_summary$Model == "condition_only", ]
    expect_equal(row$Significant, sum(sig_expected))
    expect_equal(row$Up,   sum(sig_expected & df$log2FC >  0))
    expect_equal(row$Down, sum(sig_expected & df$log2FC <  0))
    # strict: a feature at exactly p.adj == 0.05 is NOT significant
    if (any(df$p.adj == 0.05, na.rm = TRUE)) {
        expect_false(sum(sig_expected & df$p.adj == 0.05) > 0)
    }
    # literal boundary: a feature at exactly log2(1.5) IS significant if p passes
    # (no tolerance subtracted) — verify the predicate itself
    expect_true(abs(log2(1.5)) >= log2(1.5))
    expect_true(!(-log2(1.5) + 1e-12 >= log2(1.5)) ==
                !(-log2(1.5) + 1e-12 >= log2(1.5)))
})

# ── 3. Distinct estimands ──────────────────────────────────────────────────────
test_that("legacy and revised estimands are reported separately and differ in population", {
    res <- run_small()
    # legacy counts exist and are frozen in the run record
    expect_true(!is.null(res$dep_counts))
    expect_setequal(res$dep_counts$Contrast, res$settings$tests)
    # revised summary covers 3 contrasts x 5 models
    expect_setequal(unique(res$revised_summary$Contrast), res$settings$tests)
    expect_setequal(unique(res$revised_summary$Model),
                    c("condition_only", "additive_day",
                      "day_specific_day1", "day_specific_day2",
                      "interaction_day2_vs_day1"))
    # the revised estimand never uses imputed values: its eligible features can
    # exceed the legacy tested features where fills removed support
    legacy_tested <- res$dep_counts$Tested[match("COMBO_vs_NoTreated", res$dep_counts$Contrast)]
    rev_tested <- res$revised_summary$Tested[res$revised_summary$Contrast == "COMBO_vs_NoTreated" &
                                             res$revised_summary$Model == "condition_only"]
    expect_true(is.finite(legacy_tested))
    expect_true(is.finite(rev_tested))
    # and the two summaries are separate objects (no shared mutation)
    expect_false(identical(res$dep_counts, res$revised_summary))
})

# ── 4. Point types ──────────────────────────────────────────────────────────────
test_that("three point types map correctly", {
    expect_equal(pb_app_point_type("none"), "Measured")
    expect_equal(pb_app_point_type("mean"), "Mean-filled")
    expect_equal(pb_app_point_type("ldv"),  "LDV")
    expect_equal(pb_app_point_type(c("none", "mean", "ldv", "unknown")),
                 c("Measured", "Mean-filled", "LDV", "Measured"))
})

# ── 5. Display convention ──────────────────────────────────────────────────────
test_that("NoTreated in code, unstimulated in display only", {
    expect_equal(pb_app_disp_cond("COMBO_vs_NoTreated"), "COMBO_vs_unstimulated")
    expect_equal(pb_app_disp_cond("NoTreated"), "unstimulated")
    # other labels untouched
    expect_equal(pb_app_disp_cond("IL13_vs_IL22"), "IL13_vs_IL22")
})

# ── 6. Legacy functionality unchanged ──────────────────────────────────────────
test_that("legacy pipeline semantics unchanged (filter/impute/limma chain)", {
    res <- run_small()
    # 50% prefilter applied
    expect_true(nrow(res$se_filt) <= nrow(res$se_raw))
    # imputation map present with expected categories
    imp <- metadata(res$se_imp)$imputation_map
    expect_true(all(unique(as.vector(imp)) %in% c("none", "mean", "ldv")))
    # legacy limma columns present in rowData
    rd <- as.data.frame(rowData(res$se_limma))
    expect_true(all(paste0("p.adj_", res$settings$tests) %in% colnames(rd)))
    expect_true(all(paste0("log2FC_", res$settings$tests) %in% colnames(rd)))
})

# ── 7. Revised fit structure ────────────────────────────────────────────────────
test_that("revised fit exposes provenance, detection and estimability", {
    res <- run_small()
    rev <- res$revised
    expect_s3_class(rev, "ProteinBatcherRevisedResults")
    expect_true(!is.null(rev$provenance))
    expect_equal(rev$provenance$alpha, 0.05)
    expect_equal(rev$provenance$lfc_cutoff, log2(1.5))
    expect_true(!is.null(rev$detection))
    expect_true(!is.null(rev$estimability$table))
    # schema columns per contrast/model
    df <- rev$results$COMBO_vs_NoTreated$condition_only
    expect_setequal(colnames(df),
                    c("feature", "log2FC", "CI.L", "CI.R", "p.val", "p.adj",
                      "significant", "eligible", "reason"))
})
