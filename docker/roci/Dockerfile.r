# syntax=docker/dockerfile:1

# Preserve the validated R, system and reticulate runtime from Rocinante 0.2.0.
FROM ghcr.io/ml4bm-lab/functional-cart-atlas-r-roci:0.2.0@sha256:b8d9f0861f758f13e7e3b07ee66edb07899c89a1e1d5fba204e21f4162d25e25

LABEL org.opencontainers.image.version="0.2.1"

# The 316-package runtime lock adds three pure-R packages to the existing 313.
# Install only these sources, in dependency order, without resolving updates.
RUN --mount=type=bind,source=environments/roci/Docker/renv.runtime.lock,target=/tmp/roci-renv.lock,readonly \
    Rscript --vanilla - <<'RS'
install_exact_ci_packages <- function() {
  records <- jsonlite::fromJSON("/tmp/roci-renv.lock", simplifyVector = FALSE)$Packages
  versions <- c(ssanv = "1.1", exactci = "1.4-5", exact2x2 = "1.7.0")
  checksums <- c(
    ssanv = "4dea3fefe2d9da6a3020d19dea2ebc6634df38cbce0415fb16b0d4fe5551449d",
    exactci = "c907d51559acc3b8df72b2b568dcf102dac81640a20602e38453e8e75820fc14",
    exact2x2 = "d35c01e4d27bda346a3e23cb2f589cef47b758a5fd742486fd59133550b05058"
  )
  stopifnot(length(records) == 316L, getRversion() == "4.5.1",
            utils::packageDescription("testthat", fields = "Version") == "3.2.3",
            !any(vapply(names(versions), function(p) {
              length(find.package(p, quiet = TRUE)) > 0L
            }, logical(1))))

  lib <- "/usr/local/lib/R/site-library"
  source_dir <- tempfile("exact-ci-sources-")
  dir.create(source_dir)
  on.exit(unlink(source_dir, recursive = TRUE), add = TRUE)
  cran <- "https://cran.r-project.org/src/contrib"
  for (package in names(versions)) {
    record <- records[[package]]
    stopifnot(identical(record$Version, versions[[package]]),
              identical(record$Repository, "CRAN"), identical(record$NeedsCompilation, "no"))
    name <- paste0(package, "_", record$Version, ".tar.gz")
    archive <- file.path(source_dir, name)
    urls <- c(paste(cran, name, sep = "/"), paste(cran, "Archive", package, name, sep = "/"))
    downloaded <- FALSE
    for (url in urls) {
      status <- tryCatch(utils::download.file(url, archive, mode = "wb", method = "libcurl"),
                         error = function(e) { message(conditionMessage(e)); 1L })
      if (isTRUE(status == 0L)) {
        downloaded <- TRUE
        break
      }
    }
    if (!downloaded) stop("Could not retrieve pinned source: ", name, call. = FALSE)
    checksum <- system2("sha256sum", shQuote(archive), stdout = TRUE)
    stopifnot(length(checksum) == 1L, identical(sub(" .*", "", checksum), checksums[[package]]))
    status <- system2(file.path(R.home("bin"), "R"),
                      c("CMD", "INSTALL", "--no-multiarch", shQuote(paste0("--library=", lib)),
                        shQuote(archive)))
    if (status != 0L) stop("Installation failed: ", name, call. = FALSE)
  }

  for (package in names(records)) {
    actual <- utils::packageDescription(package, fields = "Version")
    if (!identical(actual, records[[package]]$Version)) {
      stop("Installed version does not match the runtime lock: ", package, call. = FALSE)
    }
  }
}
install_exact_ci_packages()
RS
