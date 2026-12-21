#!/usr/bin/env Rscript
# install_deps.R - installs the R packages used by the DESeq2 and annotation scripts.

cran_pkgs <- c("ggplot2", "pheatmap", "RColorBrewer", "ggrepel",
               "openxlsx", "data.table", "BiocManager")
bioc_pkgs <- c("tximport", "DESeq2")

for (p in cran_pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
        cat("Installing CRAN package:", p, "\n")
        install.packages(p, repos = "https://cloud.r-project.org")
    } else {
        cat("Already installed (CRAN): ", p, "\n")
    }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
for (p in bioc_pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
        cat("Installing Bioconductor package:", p, "\n")
        BiocManager::install(p, ask = FALSE, update = FALSE)
    } else {
        cat("Already installed (Bioc):", p, "\n")
    }
}

cat("\nAll packages installed. Versions:\n")
all_pkgs <- c(cran_pkgs, bioc_pkgs)
for (p in setdiff(all_pkgs, "BiocManager")) {
    v <- tryCatch(packageVersion(p), error = function(e) "FAILED TO LOAD")
    cat(sprintf("  %-15s  %s\n", p, v))
}
