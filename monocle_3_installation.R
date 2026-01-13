
# Monocle 3 Installation

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = "3.21")

BiocManager::install(c("GenomicFeatures", "AnnotationDbi"))

BiocManager::install(c('BiocGenerics', 'DelayedArray', 'DelayedMatrixStats',
                       'limma', 'lme4', 'S4Vectors', 'SingleCellExperiment',
                       'SummarizedExperiment', 'batchelor', 'HDF5Array',
                       'ggrastr'))

install.packages("devtools")
remotes::install_github("bnprks/BPCells/r")

devtools::install_github('cole-trapnell-lab/monocle3')

# Testing the installation

library(monocle3)

