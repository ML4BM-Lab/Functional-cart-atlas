# syntax=docker/dockerfile:1

# Preserve the R, system and reticulate runtime from Rocinante 0.2.1.
FROM ghcr.io/ml4bm-lab/functional-cart-atlas-r-roci:0.2.1@sha256:1bb5ad5e187b8362ea6289b79457f0ec50b5d92135f2cbe5398545314e3ae918

LABEL org.opencontainers.image.version="0.2.2"

# The 325-package runtime lock adds nine Note 2 packages to the existing 316.
# Install only these sources, in dependency order, without resolving updates.
RUN --mount=type=bind,source=environments/roci/Docker/renv.runtime.lock,target=/tmp/roci-renv.lock,readonly \
    MAKEFLAGS=-j4 Rscript --vanilla - <<'RS'
install_note2_packages <- function() {
  records <- jsonlite::fromJSON("/tmp/roci-renv.lock", simplifyVector = FALSE)$Packages
  versions <- c(
    foreach = "1.5.2", shape = "1.4.6.1", ucminf = "1.2.3",
    ordinal = "2025.12-29", jomo = "2.7-6", pan = "2.0",
    mitml = "0.4-5", glmnet = "5.0", mice = "3.19.0"
  )
  checksums <- c(
    foreach = "56338d8753f9f68f262cf532fd8a6d0fe25a71a2ff0107f3ce378feb926bafe4",
    shape = "43f9bd0f997fd6cf1838efd8b2509c9a6396513f4e54a20360481634affd22a4",
    ucminf = "4dcfc0e97a9e66f640d8f7a2c22a59e608d04dc49dadbf23aad5fb4e425a9015",
    ordinal = "b3bf7795dfc0a2d105eddef5f1c0dcee7dbf645f37b49d9b18fb0cb672aec42f",
    jomo = "3ffa2a5521d4969fe77b23cd3ab201afdf8db3f8f708b1276c33083c01d7e2da",
    pan = "da501a2d4083aef8a8771f96d7de874a7236ee5e94a23ba9bbdc7cb3b1002722",
    mitml = "056aec823187cc3793640d8a5e74d74093bae74260a975ceb098a83a52e2eeeb",
    glmnet = "f0b23da6383a45d502cd138b64da6300422d9b8d7b2c4f14627d412cde79d2a0",
    mice = "b87e57d1834043f41afe9e30bba572e4c7227d5bb1973eb477297f298919d221"
  )
  stopifnot(length(records) == 325L, getRversion() == "4.5.1",
            utils::packageDescription("broom", fields = "Version") == "1.0.8",
            !any(vapply(names(versions), function(p) {
              length(find.package(p, quiet = TRUE)) > 0L
            }, logical(1))))

  verify_versions <- function(packages) {
    for (package in packages) {
      actual <- utils::packageDescription(package, fields = "Version")
      if (!identical(actual, records[[package]]$Version)) {
        stop("Installed version does not match the runtime lock: ", package, call. = FALSE)
      }
    }
  }
  verify_versions(setdiff(names(records), names(versions)))

  lib <- "/usr/local/lib/R/site-library"
  source_dir <- tempfile("note2-sources-")
  dir.create(source_dir)
  on.exit(unlink(source_dir, recursive = TRUE), add = TRUE)
  cran <- "https://cran.r-project.org/src/contrib"
  for (package in names(versions)) {
    record <- records[[package]]
    stopifnot(identical(record$Version, versions[[package]]),
              identical(record$Source, "Repository"), identical(record$Repository, "CRAN"))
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
    message("Verified SHA-256: ", name, " ", checksums[[package]])
    status <- system2(file.path(R.home("bin"), "R"),
                      c("CMD", "INSTALL", "--no-multiarch", shQuote(paste0("--library=", lib)),
                        shQuote(archive)))
    if (status != 0L) stop("Installation failed: ", name, call. = FALSE)
  }

  verify_versions(names(records))
}
install_note2_packages()
RS
