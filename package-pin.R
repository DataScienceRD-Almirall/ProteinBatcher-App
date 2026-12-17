pb_assert_package_pin <- function(lockfile = "renv.lock", description = NULL) {
    pin <- jsonlite::read_json(lockfile)$Packages$ProteinBatcher
    stopifnot(length(pin$Version) == 1L, length(pin$RemoteSha) == 1L,
              grepl("^[0-9a-f]{40}$", pin$RemoteSha))
    if (is.null(description)) {
        description <- suppressWarnings(utils::packageDescription("ProteinBatcher"))
    }
    if (!is.list(description) ||
        !identical(description$Version, pin$Version) ||
        !identical(description$RemoteSha, pin$RemoteSha)) {
        stop(sprintf("Restore ProteinBatcher %s (%s) from renv.lock before launching the App.",
                     pin$Version, pin$RemoteSha), call. = FALSE)
    }
    invisible(TRUE)
}
