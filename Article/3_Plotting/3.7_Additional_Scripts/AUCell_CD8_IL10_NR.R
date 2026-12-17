###############################################################################
###############################################################################

# Program: AUCell_CD8_IL10_NR.R
# Author: Sergio Cámara Peña
# Date: 20/03/2025
# Version: FINAL
# Additional info: This entry point runs the same joint AUCell producer as AUCell_CD8_IL10_CR.R.
# Machine: Rocinante

###############################################################################
###############################################################################

## Command-line and environment path configuration

.path_script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.path_script_dir <- if (length(.path_script_arg) > 0) {
    dirname(normalizePath(sub("^--file=", "", .path_script_arg[[1]]), mustWork = FALSE))
} else {
    getwd()
}
.find_article_dir <- function(path) {
    current <- normalizePath(path, mustWork = FALSE)
    repeat {
        if (basename(current) == "Article") {
            return(current)
        }
        article_child <- file.path(current, "Article")
        if (dir.exists(article_child)) {
            return(normalizePath(article_child, mustWork = FALSE))
        }
        parent <- dirname(current)
        if (identical(parent, current)) {
            return(normalizePath(path, mustWork = FALSE))
        }
        current <- parent
    }
}
.article_dir <- .find_article_dir(.path_script_dir)
source(file.path(.article_dir, "3_Plotting", "3.7_Additional_Scripts", "AUCell_CD8_IL10_CR.R"))

##### END OF SCRIPT #####
