# Software environment

The original analysis and checkpoint verification used R 4.5.2 on Windows 11 x64 with Bioconductor 3.22. See the [Bioconductor release table](https://bioconductor.org/about/release-announcements/) for the R version pairing. The acquisition and launch helpers use Python 3.9 or later. The supplied figure scripts use Arial and Cairo/ragg output devices.

## Install R packages

Start with a clean R 4.5.2 library. Obtain R from [CRAN](https://cran.r-project.org/bin/windows/base/old/4.5.2/). When compiling source packages on Windows, install [Rtools45](https://cran.r-project.org/bin/windows/Rtools/rtools45/rtools.html). Run the R commands below from the extracted project directory. `required_packages.tsv` lists the versions and repositories observed for the directly used packages. `installed_packages.tsv` records the package versions available for the checkpoint checks. `package_versions.tsv`, `extension_package_versions.tsv`, and the session reports record the original runs.

```r
options(repos = c(CRAN = 'https://cloud.r-project.org'))
install.packages(c('BiocManager', 'remotes'))
BiocManager::install(version = '3.22', ask = FALSE, update = FALSE)
BiocManager::install(c('Biobase', 'BiocParallel', 'ComplexHeatmap', 'GEOquery',
    'SingleCellExperiment', 'SummarizedExperiment', 'UCell', 'clusterProfiler',
    'edgeR', 'enrichplot', 'limma', 'monocle', 'org.Hs.eg.db'),
    version = '3.22', ask = FALSE, update = FALSE)
install.packages(c('Cairo', 'DDRTree', 'Matrix', 'Seurat', 'SeuratObject', 'WGCNA',
    'circlize', 'data.table', 'dcurves', 'doParallel', 'future', 'ggVennDiagram',
    'ggplot2', 'ggraph', 'ggrastr', 'ggrepel', 'glmnet', 'harmony', 'igraph',
    'jsonlite', 'pdftools', 'ragg', 'scales', 'survival', 'survminer', 'timeROC'))
remotes::install_github('immunogenomics/presto', ref = '7636b3d0465c468c35853f82f1717d3a64b3c8f6', upgrade = 'never')
remotes::install_github('bnprks/BPCells', ref = '814226d2c2b491e0137ae25b73a8ce42f5eedb44', subdir = 'r', upgrade = 'never')
remotes::install_github('sqjin/CellChat', ref = 'e4f68625b074247d619c2e488d33970cc531e17c', upgrade = 'never')
remotes::install_github('cole-trapnell-lab/monocle3', ref = '4f4239a0afb0dd1941a0359ba6bec95eb0ccf628', upgrade = 'never')
remotes::install_github('ebecht/MCPcounter', ref = 'b6eac73e91c246fcff0bb1a5c68a816cd588fc48', subdir = 'Source', upgrade = 'never')
```

Run the check below before loading the analysis objects. It reports missing packages and version differences. The installation commands use the R 4.5-compatible repository releases and the recorded GitHub commits. Repository defaults can differ from the captured package versions. Where a CRAN version differs, use `remotes::install_version()` with the version in `required_packages.tsv` or install the matching archived binary or source release. For Bioconductor packages use the 3.22 repository and compare versions against the recorded reference. Close other R sessions before changing a package library in use.

```text
Rscript --vanilla environment/check_environment.R
```

The recorded environment captures the installed packages and session settings. The release verification reused that environment and did not build a new library from scratch. Some packages in the recorded library were built with R 4.5.3 and produced a build-version warning when loaded under R 4.5.2. The checkpoint tests completed under that combination.
