## Local patch (pr-2026-009179): activate renv ONLY when the project library
## actually provides the packages this app needs. The shipped renv.lock targets
## R 4.6.0 / Bioc 3.23; on other runtimes the renv library may hold nothing but
## the renv bootstrap package, and activating it shadows the system library and
## hides knitr/rmarkdown/ProteinBatcher, breaking `quarto serve`. When the
## project library is complete, activation behaves exactly as before.
renv_lib <- file.path(getwd(), "renv", "library")
renv_pkgs <- if (dir.exists(renv_lib)) list.dirs(renv_lib, recursive = TRUE, full.names = FALSE) else character(0)
renv_pkgs <- basename(setdiff(renv_pkgs, renv_lib))
if (all(c("renv", "knitr", "rmarkdown") %in% renv_pkgs)) {
    source("renv/activate.R")
} else {
    message("renv project library incomplete for this runtime (lockfile targets R 4.6.0 / Bioc 3.23); ",
            "skipping renv activation and using the site/user library. ",
            "See README 'Runtime / environment gaps'.")
}
