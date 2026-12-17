# ==============================================================================
# app-functions.R — pure, testable core of the ProteinBatcher App patch
# (local candidate for pr-2026-009179; no remote actions)
#
# Everything the app does that must be testable headlessly lives here:
#   - pb_app_settings()      : freeze ALL sidebar settings at run time
#   - pb_app_run()           : run legacy + revised pipelines from frozen settings
#   - pb_app_dep_counts()    : per-contrast legacy counts (frozen at run time)
#   - pb_app_revised_summary(): per-contrast revised-estimand counts
#   - pb_app_log_text()      : analysis log, derived ONLY from the frozen run
#   - pb_app_script_text()   : exported R script, derived ONLY from the frozen run
#   - pb_app_point_type()    : measured / mean-filled / LDV classification
#   - pb_app_disp_cond()     : display-only relabelling (code: NoTreated,
#                              display: "unstimulated")
#
# Estimands (kept strictly distinct; see Methods tab):
#   REVISED (primary)  : pairwise measured-intensity limma with day
#                        (ProteinBatcher::test_limma_measured, package 1.1.2
#                        local candidate — NOT a published version). Fit uses
#                        ALL measured rows; no imputation anywhere; fixed rule
#                        strict p.adj < 0.05 (BH within each contrast-model
#                        family) AND literal abs(log2FC) >= log2(1.5).
#   LEGACY (sensitivity/display, unchanged from 0e45b69 semantics): 50%
#                        prefilter + mean/LDV imputation + test_limma_customized
#                        with the sidebar alpha/lfc FROZEN AT RUN TIME.
#
# Settings freeze: every exported artifact (results, counts, log, R script)
# is a function of the settings snapshot taken when the run completed.
# Changing sidebar controls afterwards cannot change any of them.
# ==============================================================================

## -- Fixed constants of the revised estimand -----------------------------------
PB_APP_REVISED_ALPHA <- 0.05          # strict, after BH
PB_APP_REVISED_LFC   <- log2(1.5)     # literal inclusive predicate, no tolerance

## -- Display-only relabelling ---------------------------------------------------
## Code and exported files always carry the literal condition level "NoTreated";
## only prose/labels shown on screen say "unstimulated".
pb_app_disp_cond <- function(x) {
    x <- as.character(x)
    gsub("NoTreated", "unstimulated", x, fixed = TRUE)
}

## -- Three point types ----------------------------------------------------------
## imp_map values follow the package convention: "none" = measured,
## "mean" = mean-imputed, "ldv" = LDV-imputed.
pb_app_point_type <- function(imp_value) {
    unname(vapply(imp_value,
        function(v) switch(as.character(v),
            none = "Measured",
            mean = "Mean-filled",
            ldv  = "LDV",
            "Measured"),
        character(1)))
}

## -- Settings snapshot ----------------------------------------------------------
## Captures every sidebar setting that can influence results or exports.
## Called at the moment the user clicks Run; stored verbatim with the results.
pb_app_settings <- function(experiment,
                            annotation_format = "standard",
                            sdrf_map          = NULL,
                            file_counts       = NA_character_,
                            file_anno         = NA_character_,
                            file_contr        = NA_character_,
                            percent_missing   = 50,
                            threshold         = 50,
                            ldv_source        = "per-condition",
                            alpha             = 0.05,
                            lfc               = 1,
                            paired            = FALSE,
                            block_effect      = FALSE,
                            block_var         = "donor_id",
                            test_interaction  = TRUE,
                            contrasts         = NULL,
                            tests_int         = "NA",
                            app_version       = NULL) {
    list(
        contrasts       = contrasts,
        # parameters that drive the legacy pipeline
        percent_missing = percent_missing,
        threshold       = threshold,
        ldv_source      = ldv_source,
        alpha           = alpha,
        lfc             = lfc,
        paired          = paired,
        block_effect    = block_effect,
        block_var       = if (isTRUE(block_effect) && !is.null(block_var))
                              block_var else "donor_id",
        test_interaction = test_interaction,
        # design and contrasts (from the parsed contrasts file)
        formula         = if (!is.null(contrasts) && !is.null(contrasts$formula))
                              paste(deparse(contrasts$formula), collapse = " ")
                          else NA_character_,
        ref_cond        = if (!is.null(contrasts)) contrasts$reference_condition
                          else NA_character_,
        ref_levels      = if (!is.null(contrasts)) contrasts$reference_levels
                          else list(),
        tests           = if (!is.null(contrasts)) contrasts$tests else character(0),
        tests_int       = tests_int,
        # provenance of the inputs
        experiment       = experiment,
        annotation_format = annotation_format,
        sdrf_map         = sdrf_map,
        file_counts      = file_counts,
        file_anno        = file_anno,
        file_contr       = file_contr,
        # revised-estimand constants, recorded for transparency
        revised_alpha    = PB_APP_REVISED_ALPHA,
        revised_lfc      = PB_APP_REVISED_LFC,
        app_version      = app_version,
        # when the snapshot was taken (UTC)
        run_timestamp_utc = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z",
                                   tz = "UTC")
    )
}

## -- Full pipeline (legacy + revised), driven only by the frozen settings ------
pb_app_run <- function(settings, counts_path, anno_path) {
    stopifnot(is.list(settings), !is.null(settings$tests))

    ct        <- settings$contrasts
    contrasts <- if (!is.null(ct)) ct else list(
        formula            = NULL,
        reference_condition = settings$ref_cond,
        reference_levels    = settings$ref_levels,
        tests               = settings$tests)

    tests_int <- settings$tests_int

    ## -- import ------------------------------------------------------------------
    se_raw <- ProteinBatcher:::make_se_from_files(
        quant_table_path  = counts_path,
        exp_anno_path     = anno_path,
        type              = "DIA",
        level             = "protein",
        annotation_format = settings$annotation_format,
        sdrf_map          = settings$sdrf_map)

    ## Apply user-specified reference levels (unchanged legacy behaviour)
    if (length(settings$ref_levels)) {
        cd_raw <- SummarizedExperiment::colData(se_raw)
        for (var in names(settings$ref_levels)) {
            if (identical(var, "condition")) next
            if (!var %in% colnames(cd_raw)) next
            ref_val  <- settings$ref_levels[[var]]
            cur_vals <- as.character(cd_raw[[var]])
            if (!ref_val %in% cur_vals) {
                stop(sprintf(
                    "reference_%s = '%s' not found in colData column '%s'. Available levels: %s",
                    var, ref_val, var,
                    paste(unique(cur_vals), collapse = ", ")))
            }
            cd_raw[[var]] <- factor(cur_vals,
                                    levels = c(ref_val, setdiff(unique(cur_vals), ref_val)))
        }
        SummarizedExperiment::colData(se_raw) <- cd_raw
    }

    ## -- legacy pipeline (unchanged semantics; settings frozen) -------------------
    filt <- ProteinBatcher::filter_se_missing(se_raw,
                                              percentage = settings$percent_missing)

    set.seed(123)  # fixed seed: LDV imputation draws from rnorm
    se_imp <- ProteinBatcher::impute_se(filt$se_filt,
                                        threshold  = settings$threshold / 100,
                                        ldv_source = settings$ldv_source)

    se_limma <- ProteinBatcher::test_limma_customized(
        se               = se_imp,
        test             = settings$tests,
        test_interaction = tests_int,
        design_formula   = contrasts$formula,
        ref_condition    = settings$ref_cond,
        paired           = settings$paired,
        block_effect     = settings$block_effect,
        block_var        = settings$block_var)

    effects <- ProteinBatcher:::.pp_organize_effects(
        se_limma          = se_limma,
        tests             = settings$tests,
        tests_interaction = tests_int,
        alpha             = settings$alpha)

    dep_counts <- pb_app_dep_counts(se_limma_rowData =
                                        as.data.frame(SummarizedExperiment::rowData(se_limma)),
                                    tests      = settings$tests,
                                    alpha      = settings$alpha,
                                    lfc        = settings$lfc,
                                    imputation_map = metadata(se_imp)$imputation_map,
                                    coldata    = as.data.frame(SummarizedExperiment::colData(se_imp)))

    ## -- revised measured-intensity estimand (distinct; uses ALL measured rows) ---
    ## Base: the imported, reference-relevelled matrix BEFORE the legacy 50%
    ## prefilter — the revised fit uses all measured rows and no imputation, so
    ## the legacy filter (a legacy-path parameter) must not restrict it.
    ## day column: the app's "batch" colData column holds the preparation day.
    ## If a dataset has no batch column, a single-level placeholder is used
    ## (supported: one shared day reduces the additive model to within-day fit).
    se_for_revised <- se_raw
    cd_rev <- SummarizedExperiment::colData(se_for_revised)
    if (!"batch" %in% colnames(cd_rev)) {
        cd_rev$batch <- factor(rep("day1", ncol(se_for_revised)))
        SummarizedExperiment::colData(se_for_revised) <- cd_rev
    }
    revised <- ProteinBatcher::test_limma_measured(
        se            = se_for_revised,
        contrasts     = settings$tests,
        ref_condition = settings$ref_cond,
        condition     = "condition",
        day           = "batch",
        min_per_arm   = 2,
        min_per_cell  = 2,
        alpha         = settings$revised_alpha,   # 0.05, strict
        lfc_cutoff    = settings$revised_lfc)     # log2(1.5), literal

    revised_detection <- ProteinBatcher::detection_counts(
        se        = se_for_revised,
        condition = "condition",
        day       = "batch")
    revised_estimability <- ProteinBatcher::estimability_measured(
        se            = se_for_revised,
        contrasts     = settings$tests,
        ref_condition = settings$ref_cond,
        condition     = "condition",
        day           = "batch",
        min_per_arm   = 2,
        min_per_cell  = 2)

    revised_summary <- pb_app_revised_summary(revised, settings$tests)

    list(
        settings       = settings,
        se_raw         = se_raw,
        se_filt        = filt$se_filt,
        removed        = filt$removed,
        se_imp         = se_imp,
        se_limma       = se_limma,
        effects        = effects,
        tests          = settings$tests,
        tests_interaction = tests_int,
        contrasts      = contrasts,
        dep_counts     = dep_counts,
        revised        = revised,
        revised_detection     = revised_detection,
        revised_estimability  = revised_estimability,
        revised_summary       = revised_summary
    )
}

## -- Legacy per-contrast counts (legacy semantics, frozen alpha/lfc) -----------
pb_app_dep_counts <- function(se_limma_rowData, tests, alpha, lfc,
                              imputation_map = NULL, coldata = NULL) {
    rd <- se_limma_rowData
    do.call(rbind, lapply(tests, function(ct) {
        padj_c <- paste0("p.adj_",  ct)
        lfc_c  <- paste0("log2FC_", ct)
        if (!(padj_c %in% colnames(rd) && lfc_c %in% colnames(rd)))
            return(data.frame(Contrast = ct, Tested = NA_integer_,
                              Up = NA_integer_, Down = NA_integer_,
                              stringsAsFactors = FALSE))
        n_tested <- sum(!is.na(rd[[padj_c]]))
        n_up     <- sum(rd[[padj_c]] <= alpha & rd[[lfc_c]] >=  lfc, na.rm = TRUE)
        n_down   <- sum(rd[[padj_c]] <= alpha & rd[[lfc_c]] <= -lfc, na.rm = TRUE)

        n_imp_any <- NA_integer_
        if (!is.null(imputation_map) && !is.null(coldata)) {
            parts <- strsplit(ct, "_vs_")[[1]]
            g1 <- parts[1]; g2 <- parts[2]
            imp_g1 <- if (g1 %in% coldata$condition)
                apply(imputation_map[, coldata$condition == g1, drop = FALSE], 1,
                      function(x) any(x != "none"))
            else rep(FALSE, nrow(imputation_map))
            imp_g2 <- if (g2 %in% coldata$condition)
                apply(imputation_map[, coldata$condition == g2, drop = FALSE], 1,
                      function(x) any(x != "none"))
            else rep(FALSE, nrow(imputation_map))
            n_imp_any <- sum(imp_g1 | imp_g2, na.rm = TRUE)
        }
        data.frame(Contrast = ct, Tested = n_tested, Up = n_up, Down = n_down,
                   Imputed = n_imp_any, stringsAsFactors = FALSE)
    }))
}

## -- Revised-estimand summary (strict p.adj < 0.05 AND literal |log2FC|) -------
pb_app_revised_summary <- function(revised, tests) {
    do.call(rbind, lapply(tests, function(ct) {
        if (!ct %in% names(revised$results)) return(NULL)
        do.call(rbind, lapply(names(revised$results[[ct]]), function(model) {
            df <- revised$results[[ct]][[model]]
            sig <- !is.na(df$p.adj) & df$p.adj < revised$provenance$alpha &
                   !is.na(df$log2FC) & abs(df$log2FC) >= revised$provenance$lfc_cutoff
            elig <- !is.na(df$eligible) & df$eligible
            tested <- !is.na(df$p.adj)
            data.frame(
                Contrast = ct,
                Model    = model,
                Eligible = sum(elig),
                Tested   = sum(tested),
                Significant = sum(sig),
                Up       = sum(sig & df$log2FC >  0, na.rm = TRUE),
                Down     = sum(sig & df$log2FC <  0, na.rm = TRUE),
                stringsAsFactors = FALSE)
        }))
    }))
}

## -- Analysis log (frozen-settings only) ----------------------------------------
pb_app_log_text <- function(res) {
    s    <- res$settings
    imp  <- metadata(res$se_imp)$imputation_map
    rd   <- as.data.frame(SummarizedExperiment::rowData(res$se_limma))
    pkg_ver <- function(p)
        tryCatch(as.character(utils::packageVersion(p)), error = function(e) "n/a")

    fname <- function(x) if (!is.null(x) && !is.na(x)) x else "(results loaded from .rds)"

    n_ldv  <- if (!is.null(imp)) sum(imp == "ldv",  na.rm = TRUE) else NA_integer_
    n_mean <- if (!is.null(imp)) sum(imp == "mean", na.rm = TRUE) else NA_integer_
    n_imp_total <- if (!is.na(n_ldv) && !is.na(n_mean)) n_ldv + n_mean else NA_integer_

    ref_lvl_txt <- if (length(s$ref_levels))
        paste(sprintf("%s = %s", names(s$ref_levels),
                      vapply(s$ref_levels, as.character, character(1))),
              collapse = "; ")
    else "(none)"
    tests_int_txt <- if (identical(s$tests_int, "NA")) "NA"
        else paste(s$tests_int, collapse = "; ")
    sdrf_lines <- if (!is.null(s$sdrf_map)) {
        extra <- paste0(
            if (!is.null(s$sdrf_map$batch) && nzchar(s$sdrf_map$batch))
                sprintf("; batch = %s", s$sdrf_map$batch) else "",
            if (!is.null(s$sdrf_map$donor_id) && nzchar(s$sdrf_map$donor_id))
                sprintf("; donor_id = %s", s$sdrf_map$donor_id) else "")
        sprintf("SDRF mapping:        condition = %s%s",
                if (!is.null(s$sdrf_map$condition)) s$sdrf_map$condition else "", extra)
    } else character(0)

    ## Revised-estimand summary lines
    rev_lines <- if (!is.null(res$revised_summary) && nrow(res$revised_summary)) {
        apply(res$revised_summary, 1, function(r)
            sprintf("    %-28s %-24s eligible %5d | tested %5d | significant %4d (up %4d / down %4d)",
                    r[["Contrast"]], r[["Model"]], as.integer(r[["Eligible"]]),
                    as.integer(r[["Tested"]]), as.integer(r[["Significant"]]),
                    as.integer(r[["Up"]]), as.integer(r[["Down"]])))
    } else "    (revised estimand not available)"

    dep_lines <- apply(res$dep_counts, 1, function(r) {
        if (is.na(r[["Tested"]]))
            return(sprintf("    %-28s not available", r[["Contrast"]]))
        sprintf("    %-28s tested %5d | up %4d | down %4d",
                r[["Contrast"]], as.integer(r[["Tested"]]),
                as.integer(r[["Up"]]), as.integer(r[["Down"]]))
    })

    c(
        "================================================================================",
        "ProteinBatcher App - Analysis log (reproducibility record)",
        "================================================================================",
        sprintf("Generated:           %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
        sprintf("Settings frozen at:  %s (all results/exports below reflect these)", s$run_timestamp_utc),
        sprintf("App version:         %s", if (!is.null(s$app_version)) s$app_version else "n/a"),
        sprintf("ProteinBatcher:      %s", pkg_ver("ProteinBatcher")),
        sprintf("R:                   %s", R.version.string),
        sprintf("Key packages:        limma %s | SummarizedExperiment %s | shiny %s",
                pkg_ver("limma"), pkg_ver("SummarizedExperiment"), pkg_ver("shiny")),
        "",
        "INPUT DATA",
        "--------------------------------------------------------------------------------",
        sprintf("Experiment name:     %s", s$experiment),
        sprintf("Protein matrix:      %s", fname(s$file_counts)),
        sprintf("Annotation file:     %s", fname(s$file_anno)),
        sprintf("Annotation format:   %s", s$annotation_format),
        sdrf_lines,
        sprintf("Contrasts file:      %s", fname(s$file_contr)),
        sprintf("Samples:             %d", ncol(res$se_imp)),
        sprintf("Proteins imported:   %d", nrow(res$se_raw)),
        "",
        "PARAMETERS (frozen when the run completed)",
        "--------------------------------------------------------------------------------",
        sprintf("Filtering:           min. detection rate per condition = %s%%",
                s$percent_missing),
        sprintf("                     -> %d proteins kept (%s removed)",
                nrow(res$se_filt),
                if (is.null(res$removed)) "?" else as.character(nrow(res$removed))),
        sprintf("Imputation:          mean-imputation threshold per condition = %s%%",
                s$threshold),
        sprintf("                     LDV source = %s", s$ldv_source),
        "                     random seed = 123 (fixed)",
        sprintf("                     -> %s values imputed (%s LDV, %s mean)",
                if (is.na(n_imp_total)) "?" else as.character(n_imp_total),
                if (is.na(n_ldv))  "?" else as.character(n_ldv),
                if (is.na(n_mean)) "?" else as.character(n_mean)),
        "",
        "DESIGN AND CONTRASTS",
        "--------------------------------------------------------------------------------",
        sprintf("Design formula:      %s", s$formula),
        sprintf("Reference condition: %s", s$ref_cond),
        sprintf("Reference levels:    %s", ref_lvl_txt),
        sprintf("Tests:               %s", paste(s$tests, collapse = "; ")),
        sprintf("Interaction tests:   %s", tests_int_txt),
        sprintf("Paired design:       %s", s$paired),
        sprintf("Block effect:        %s%s",
                s$block_effect,
                if (isTRUE(s$block_effect))
                    sprintf(" (limma::duplicateCorrelation, block variable = %s)",
                            s$block_var)
                else ""),
        "",
        "SIGNIFICANCE THRESHOLDS",
        "--------------------------------------------------------------------------------",
        sprintf("Legacy estimand:     BH adjusted p-value <= %s AND |log2FC| >= %s",
                s$alpha, s$lfc),
        sprintf("Revised estimand:    BH adjusted p-value <  %s (strict) AND |log2FC| >= %s (literal, log2(1.5))",
                s$revised_alpha, s$revised_lfc),
        "                     No tolerance is subtracted at the boundary; floating-point",
        "                     precision of the QR solver (~1e-15) is disclosed rather",
        "                     than absorbed by a tolerance.",
        "                     Note: condition level 'NoTreated' in code/files is shown",
        "                     as 'unstimulated' in on-screen prose/labels only.",
        "",
        "RESULTS SUMMARY - LEGACY ESTIMAND (imputed data; sensitivity/display)",
        "--------------------------------------------------------------------------------",
        dep_lines,
        "",
        "RESULTS SUMMARY - REVISED MEASURED-INTENSITY ESTIMAND (all measured rows, no imputation)",
        "--------------------------------------------------------------------------------",
        rev_lines,
        "",
        "ESTIMANDS (distinct by construction)",
        "--------------------------------------------------------------------------------",
        "- REVISED (primary): pairwise measured-intensity limma with day. For every",
        "  contrast only the treatment and control samples enter the design, residual",
        "  variance, estimability, eBayes moderation and BH. Fits use ALL measured",
        "  rows; nothing is imputed. Models: condition_only, additive_day,",
        "  day_specific_<day>, interaction_<day2>_vs_<day1>. Ineligible features are",
        "  reported with an explicit reason and excluded from BH.",
        "- LEGACY (sensitivity/display, unchanged semantics): 50% prefilter +",
        "  mean/LDV imputation + test_limma_customized on the completed matrix.",
        "- Detection counts are a measurement statement only; biological or clinical",
        "  absence is never inferred from non-detection.",
        "",
        "REPRODUCIBILITY",
        "--------------------------------------------------------------------------------",
        "- Re-run the app with the frozen parameters above, or use the replay bundle",
        "  (run settings JSON + exported R script), to obtain identical results",
        "  (LDV imputation uses a fixed random seed; the revised fit is deterministic).",
        "- Changing sidebar controls after a completed run does NOT change saved",
        "  results, this log, or the exported R script: they are properties of the",
        "  frozen settings snapshot.",
        "- Use 'Download reproducible R script (.R)' in the sidebar to re-run this",
        "  exact pipeline from the command line.",
        "",
        "SESSION INFO",
        "--------------------------------------------------------------------------------",
        capture.output(utils::sessionInfo())
    )
}

## -- Exported R script (frozen-settings only) -----------------------------------
pb_app_script_text <- function(res) {
    s <- res$settings
    q   <- function(x) sprintf('"%s"', x)
    vec <- function(x) if (length(x) > 1)
        sprintf("c(%s)", paste(q(x), collapse = ", ")) else q(x)
    tests_txt     <- vec(s$tests)
    tests_int_txt <- if (identical(s$tests_int, "NA")) '"NA"' else vec(s$tests_int)
    ref_lvl_txt <- if (length(s$ref_levels))
        sprintf("list(%s)",
                paste(sprintf("%s = %s", names(s$ref_levels),
                              q(vapply(s$ref_levels, as.character, character(1)))),
                      collapse = ", "))
    else "list()"

    make_se_lines <- if (identical(s$annotation_format, "sdrf")) {
        map_lines <- sprintf('        condition = "%s"', s$sdrf_map$condition)
        if (!is.null(s$sdrf_map$batch) && nzchar(s$sdrf_map$batch))
            map_lines <- c(map_lines,
                sprintf('        batch     = "%s"', s$sdrf_map$batch))
        if (!is.null(s$sdrf_map$donor_id) && nzchar(s$sdrf_map$donor_id))
            map_lines <- c(map_lines,
                sprintf('        donor_id  = "%s"', s$sdrf_map$donor_id))
        c('    annotation_format = "sdrf",',
          "    sdrf_map = list(",
          paste(map_lines, collapse = ",\n"),
          "    ))")
    } else
        '    annotation_format = "standard")'

    c(
        "#!/usr/bin/env Rscript",
        "## =============================================================================",
        "## ProteinBatcher - reproducible analysis script",
        sprintf("## Generated by the ProteinBatcher App on %s", Sys.Date()),
        sprintf("## ProteinBatcher %s | %s",
                tryCatch(as.character(utils::packageVersion("ProteinBatcher")),
                         error = function(e) "n/a"),
                R.version.string),
        sprintf("## Settings frozen when the app run completed: %s", s$run_timestamp_utc),
        "##",
        "## Runs BOTH estimands:",
        "##   1. Legacy (sensitivity/display): 50% prefilter + mean/LDV imputation +",
        "##      test_limma_customized() — unchanged semantics.",
        "##   2. Revised (primary): pairwise measured-intensity limma with day via",
        "##      test_limma_measured() — ALL measured rows, no imputation, strict",
        "##      p.adj < 0.05 AND literal |log2FC| >= log2(1.5).",
        "##",
        "## How to run:",
        "##   1. Place the input files next to this script (or edit the paths below).",
        sprintf("##   2. Rscript reproduce_%s_%s.R", s$experiment, Sys.Date()),
        "##",
        "## The example dataset used in the manuscript ships with the package:",
        "##   system.file('extdata', package = 'ProteinBatcher')",
        "## =============================================================================",
        "",
        "suppressPackageStartupMessages({",
        "    library(ProteinBatcher)",
        "    library(SummarizedExperiment)",
        "})",
        "",
        "## -- Input files ---------------------------------------------------------------",
        sprintf("quant_file <- %s", q(s$file_counts)),
        sprintf("anno_file  <- %s", q(s$file_anno)),
        sprintf("## (design and contrasts below were parsed from: %s)", s$file_contr),
        "",
        "## -- Parameters (frozen when the app run completed) -----------------------------",
        sprintf("percent_missing <- %s    # min. detection rate per condition (%%)",
                s$percent_missing),
        sprintf("threshold       <- %.2f  # mean-imputation threshold per condition (fraction)",
                s$threshold / 100),
        sprintf("ldv_source      <- %s", q(s$ldv_source)),
        sprintf("alpha           <- %s    # legacy estimand: BH adjusted p-value threshold",
                s$alpha),
        sprintf("lfc             <- %s    # legacy estimand: absolute log2 fold-change threshold",
                s$lfc),
        sprintf("revised_alpha   <- %s    # revised estimand: strict BH threshold",
                s$revised_alpha),
        sprintf("revised_lfc     <- log2(1.5)  # revised estimand: literal |log2FC| cutoff = %s",
                format(s$revised_lfc, digits = 16)),
        sprintf("paired          <- %s", toupper(as.character(s$paired))),
        sprintf("block_effect    <- %s", toupper(as.character(s$block_effect))),
        sprintf("block_var       <- %s", q(s$block_var)),
        "seed            <- 123   # fixed seed used by the app (LDV draws from rnorm)",
        "",
        "## -- Design and contrasts ------------------------------------------------------",
        sprintf("design_formula      <- %s", s$formula),
        sprintf("reference_condition <- %s", q(s$ref_cond)),
        sprintf("reference_levels    <- %s", ref_lvl_txt),
        sprintf("tests               <- %s", tests_txt),
        sprintf("tests_interaction   <- %s", tests_int_txt),
        "",
        "## -- Pipeline (identical to the app) --------------------------------------------",
        "## Note: make_se_from_files() and .pp_organize_effects() are internal package",
        "## helpers; the app calls them exactly this way.",
        "se_raw <- ProteinBatcher:::make_se_from_files(",
        "    quant_table_path = quant_file,",
        "    exp_anno_path    = anno_file,",
        '    type = "DIA", level = "protein",',
        make_se_lines,
        "",
        "## Apply user-specified reference levels (same as the app)",
        "if (length(reference_levels)) {",
        "    cd_raw <- SummarizedExperiment::colData(se_raw)",
        "    for (var in names(reference_levels)) {",
        '        if (identical(var, "condition")) next',
        "        if (!var %in% colnames(cd_raw)) next",
        "        ref_val  <- reference_levels[[var]]",
        "        cur_vals <- as.character(cd_raw[[var]])",
        "        if (!ref_val %in% cur_vals)",
        "            stop(sprintf(\"reference_%s = '%s' not found in colData column '%s'.\",",
        "                         var, ref_val, var))",
        "        cd_raw[[var]] <- factor(cur_vals,",
        "                                levels = c(ref_val, setdiff(unique(cur_vals), ref_val)))",
        "    }",
        "    SummarizedExperiment::colData(se_raw) <- cd_raw",
        "}",
        "",
        "filt <- filter_se_missing(se_raw, percentage = percent_missing)",
        "",
        "set.seed(seed)",
        "se_imp <- impute_se(filt$se_filt, threshold = threshold, ldv_source = ldv_source)",
        "",
        "se_limma <- test_limma_customized(",
        "    se               = se_imp,",
        "    test             = tests,",
        "    test_interaction = tests_interaction,",
        "    design_formula   = design_formula,",
        "    ref_condition    = reference_condition,",
        "    paired           = paired,",
        "    block_effect     = block_effect,",
        "    block_var        = block_var)",
        "",
        "effects <- ProteinBatcher:::.pp_organize_effects(",
        "    se_limma          = se_limma,",
        "    tests             = tests,",
        "    tests_interaction = tests_interaction,",
        "    alpha             = alpha)",
        "",
        "## Revised measured-intensity estimand (distinct; all measured rows) ----------",
        "## Only treatment and control samples enter each contrast's design and BH",
        "## family; nothing is imputed. Base = imported, reference-relevelled matrix",
        "## BEFORE the legacy 50% prefilter. 'batch' holds the preparation day; a",
        "## dataset without a batch column is supported via a single-level placeholder.",
        "se_for_revised <- se_raw",
        "cd_rev <- SummarizedExperiment::colData(se_for_revised)",
        "if (!\"batch\" %in% colnames(cd_rev)) {",
        "    cd_rev$batch <- factor(rep(\"day1\", ncol(se_for_revised)))",
        "    SummarizedExperiment::colData(se_for_revised) <- cd_rev",
        "}",
        "",
        "revised <- test_limma_measured(",
        "    se            = se_for_revised,",
        "    contrasts     = tests,",
        "    ref_condition = reference_condition,",
        '    condition     = "condition",',
        '    day           = "batch",',
        "    min_per_arm   = 2,",
        "    min_per_cell  = 2,",
        "    alpha         = revised_alpha,",
        "    lfc_cutoff    = revised_lfc)",
        "",
        "revised_detection <- detection_counts(se_for_revised,",
        '                                      condition = "condition", day = "batch")',
        "revised_estimability <- estimability_measured(se_for_revised,",
        "                                              contrasts = tests,",
        "                                              ref_condition = reference_condition,",
        '                                              condition = "condition", day = "batch",',
        "                                              min_per_arm = 2, min_per_cell = 2)",
        "",
        "saveRDS(list(se_raw = se_raw, se_filt = filt$se_filt, removed = filt$removed,",
        "             se_imp = se_imp, se_limma = se_limma, effects = effects,",
        "             tests = tests, tests_interaction = tests_interaction,",
        "             revised = revised, revised_detection = revised_detection,",
        "             revised_estimability = revised_estimability),",
        sprintf("        %s)", q(paste0(s$experiment, "_results_", Sys.Date(), ".rds"))),
        "",
        "## -- Legacy significant proteins per contrast (legacy rule, frozen) -------------",
        "rd <- as.data.frame(rowData(se_limma))",
        "for (t in tests) {",
        '    padj_c <- paste0("p.adj_", t)',
        '    lfc_c  <- paste0("log2FC_", t)',
        "    n_up   <- sum(rd[[padj_c]] <= alpha & rd[[lfc_c]] >=  lfc, na.rm = TRUE)",
        "    n_down <- sum(rd[[padj_c]] <= alpha & rd[[lfc_c]] <= -lfc, na.rm = TRUE)",
        '    cat(sprintf("LEGACY  %-28s tested %5d | up %4d | down %4d\\n",',
        "                t, sum(!is.na(rd[[padj_c]])), n_up, n_down))",
        "}",
        "",
        "## -- Revised significant features per contrast x model (strict + literal rule) --",
        "for (t in tests) {",
        "    for (m in names(revised$results[[t]])) {",
        "        df <- revised$results[[t]][[m]]",
        "        sig <- !is.na(df$p.adj) & df$p.adj < revised_alpha &",
        "               !is.na(df$log2FC) & abs(df$log2FC) >= revised_lfc",
        '        cat(sprintf("REVISED %-28s %-24s eligible %5d | tested %5d | sig %4d (up %4d / down %4d)\\n",',
        "                    t, m, sum(df$eligible, na.rm = TRUE), sum(!is.na(df$p.adj)),",
        "                    sum(sig), sum(sig & df$log2FC > 0, na.rm = TRUE),",
        "                    sum(sig & df$log2FC < 0, na.rm = TRUE)))",
        "    }",
        "}",
        "",
        "sessionInfo()"
    )
}

## -- Run-settings export (replay bundle component) ------------------------------
pb_app_settings_json <- function(res) {
    s <- res$settings
    jsonlite::toJSON(
        list(
            description = paste("ProteinBatcher App run settings, frozen at",
                                "run completion. Replaying with this file must",
                                "reproduce identical results (see README)."),
            frozen_at_utc = s$run_timestamp_utc,
            app_version   = s$app_version,
            parameters = list(
                experiment        = s$experiment,
                annotation_format = s$annotation_format,
                percent_missing   = s$percent_missing,
                threshold         = s$threshold,
                ldv_source        = s$ldv_source,
                alpha             = s$alpha,
                lfc               = s$lfc,
                revised_alpha     = s$revised_alpha,
                revised_lfc       = s$revised_lfc,
                paired            = s$paired,
                block_effect      = s$block_effect,
                block_var         = s$block_var,
                test_interaction  = s$test_interaction),
            design = list(
                formula            = s$formula,
                reference_condition = s$ref_cond,
                reference_levels   = s$ref_levels,
                tests              = s$tests,
                tests_interaction  = s$tests_int),
            inputs = list(
                protein_matrix = s$file_counts,
                annotation     = s$file_anno,
                contrasts_file = s$file_contr)
        ),
        auto_unbox = TRUE, pretty = TRUE, null = "null")
}
