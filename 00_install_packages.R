#!/usr/bin/env Rscript
# Install R dependencies for R >= 4.4. Run interactively in a dedicated library.
# CRAN/Bioconductor dependencies are separated to avoid install.packages() failures.

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_pkgs <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table", "ggplot2",
  "harmony", "patchwork", "dplyr", "yaml", "future", "remotes"
)
install.packages(setdiff(cran_pkgs, rownames(installed.packages())))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc_pkgs <- c("SingleR", "celldex", "AnnotationDbi", "org.Hs.eg.db", "org.Mm.eg.db")
BiocManager::install(setdiff(bioc_pkgs, rownames(installed.packages())), ask = FALSE, update = FALSE)

# DoubletFinder is not on CRAN; pin the release used by this project.
if (!requireNamespace("DoubletFinder", quietly = TRUE) ||
    packageVersion("DoubletFinder") != "2.0.3") {
  remotes::install_github("chris-mcginnis-ucsf/DoubletFinder", ref = "v2.0.3")
}

cat("== Installed versions ==\n")
print(packageVersion("Seurat"))
print(packageVersion("SeuratObject"))
print(packageVersion("SingleR"))
print(packageVersion("DoubletFinder"))
cat("Record the complete sessionInfo() with each regenerated result set.\n")
