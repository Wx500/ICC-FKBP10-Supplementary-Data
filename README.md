# Supplementary Data S14

> **Data availability.** This GitHub repository contains the lightweight portion — analysis scripts, published source tables, software/environment records, and inventories (~120 MB). The full archive `Supplementary_Data_S14.zip` (2.87 GB; 285 files, including the 52 RDS checkpoints — ~10.7 GB uncompressed, see `RDS_inventory.tsv`) is available from the [v1.0 Release](https://github.com/Wx500/ICC-FKBP10-Supplementary-Data/releases/tag/v1.0) as 3 split parts (~1 GB each). Reassemble with `cat Supplementary_Data_S14.zip.00* > Supplementary_Data_S14.zip` (Linux/macOS), `copy /b` (Windows), or open part `.001` with 7-Zip. SHA-256 of the reassembled archive: `d5cf2989ca9694c983991d27ce098b8a7529f7e1894d565eb1b1b65b8d4c5b6a`. Place the RDS files under `result/` and `data/raw/GSE26566/` following `RDS_inventory.tsv` to reproduce downstream analyses.

This archive supports the study *FKBP10 Expression Is Associated with a Collagen-Processing Transcriptional Signature in Intrahepatic Cholangiocarcinoma Fibroblasts*. It includes the analysis scripts, the published source tables, software records, and the RDS checkpoints needed to start downstream analyses. The supplied tables from the revision are in `revision/source_data/`.

## Contents

| Path | Role |
| --- | --- |
| `scripts/` | Public input preparation, original analysis, revision, and figure scripts |
| `result/` | Original numerical results, figure source tables, and RDS checkpoints |
| `revision/source_data/` | Archived donor analyses, model checks, and the 500-permutation preservation results |
| `data/metadata/` | Public sample metadata, platform mapping, and fixed gene sets used by the scripts |
| `data/raw/GSE26566/*.rds` | GEOquery objects derived from the public GSE26566 and GPL6104 records |
| `environment/` | Installation instructions, versions, and session information |
| `RDS_inventory.tsv` | Relative paths, sizes, and the origin or producing script for each RDS |
| `raw_input_inventory.tsv` | Expected public inputs, source URLs, sizes, and SHA-256 hashes |
| `SHA256SUMS.tsv` | SHA-256 for all other files inside this ZIP |

Extract the whole ZIP with a ZIP64-capable extractor to a directory with enough space for the approximately 10 GiB of RDS files and extra outputs. Run the commands from the extracted directory that contains `scripts/`. On Windows, a short path is helpful for software compilation and file handling.

## Software

The reference environment uses R 4.5.2 on 64-bit Windows with Bioconductor 3.22. The Python helpers use only the standard library and require Python 3.9 or later. See [environment/INSTALL.md](environment/INSTALL.md) for package installation, source references, and the environment check. The historical package reports and session records are included alongside the package inventory captured for this release.

## Run the revision from the included checkpoints

Run the following command with Rscript on the path. On Windows use `--rscript "C:/Program Files/R/R-4.5.2/bin/Rscript.exe"` if needed.

```text
python run_revision.py --output reproduced_revision
```

The runner points the scripts to the extracted project and writes the regenerated outputs into `reproduced_revision/`. The complete revision uses 500 preservation permutations with four PSOCK workers. To reproduce the other analyses and revised panels using the archived 500-permutation result, use this command.

```text
python run_revision.py --output reproduced_revision --use-archived-preservation
```

| Order | Script | Inputs and expected outputs |
| --- | --- | --- |
| 1 | `19_preservation.R` | Reads `result/14_extension_inputs/14_extension_inputs.rds` and the WGCNA membership and eligibility tables. Uses fixed discovery labels, seed 20261114, and 500 permutations to write `preservation_500.tsv` and `preservation_500.rds`. |
| 2 | `20_reviewer_sensitivity.R` | Reads the CAF pseudobulk, CAF scores, enriched-library Seurat object, WGCNA and clinical inputs, and archived tables. Writes paired-donor expression, leave-one-donor-out edgeR results, marker and score sensitivity, prefilter/postfilter QC, sparse fibroblast recovery checks, fibroblast-adjusted correlations, and exploratory survival diagnostics. |
| 3 | `21_root_sensitivity.R` | Reads `result/08_CAF_pseudotime/08_monocle3_CAF_continuum.rds` and writes the root comparisons and cell-level orderings for the fixed graph. |
| 4 | `22_revised_figures.R` | Reads the result tables, generated revision tables, and `result/07_cellchat/07_CellChat_tumor.rds`. Exports the redrawn and donor-level panels, CellChat panels, and supplementary Fig. S12. |
| 5 | `24_preservation_figure.R` | Reads `preservation_500.tsv` and renders Fig. 5C. It follows step 4, which creates the figure directories. |

For individual R scripts, set `ICCA_PROJECT_ROOT` to this extracted directory, `ICCA_REVISION_DIR` to a writable output directory, and `ICCA_PRES_PERMUTATIONS` to `500` for the reported preservation result. Entering a lower permutation count is useful for a smoke test only. The reproduction starts from the recorded objects and preserves the original donor labels and model inputs.

## Run the original workflow from public inputs

For a fresh analysis, create a separate directory and copy `scripts/`, `data/metadata/`, `environment/`, `run_analysis.ps1`, and `run_revision.py` into it with the same relative paths. With a fresh `result/` directory, the original scripts generate new intermediate objects. Several scripts reuse pre-existing results or exit early when their checkpoints are already present, so a run inside the archived directory can reuse the study snapshot. Clear `ICCA_PROJECT_ROOT` or set it to the fresh run directory before running individual scripts.

### Public inputs

The workflow uses processed matrices, supplementary count files, and associated sample metadata from GEO and ArrayExpress/BioStudies. `raw_input_inventory.tsv` gives the exact expected filenames, source links, sizes, and hashes. The frozen platform mapping and gene sets used downstream are supplied under `data/metadata/`.

| Dataset | Input and preparation | Official record |
| --- | --- | --- |
| GSE107943 | Download the counts and RPKM files, and use the supplied or regenerated clinical table. Inputs go in `data/raw/GSE107943/`. | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107943) |
| GSE26566 | Run the GEOquery preparation script to retrieve the series matrix and GPL6104 annotation and save them as RDS. The two archived RDS are also available for checkpoint-assisted runs. | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26566), [GPL6104](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6104) |
| GSE138709 | Download `GSE138709_RAW.tar` and extract the eight `.csv.gz` count files into `data/raw/GSE138709/counts/`. | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138709) |
| GSE142784 | Download `GSE142784_RAW.tar` and extract the two `.csv.gz` count files into `data/raw/GSE142784/counts/`. | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142784) |
| GSE125449 | Download the matrix, genes, barcodes, and sample files for Set1 and Set2. Use the included iCCA donor inventory with the author-provided cell labels. | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125449) |
| E-MTAB-6389 | Download `E-MTAB-6389.processed.1.zip` and extract `data_exp_icc.txt` under `data/raw/E-MTAB-6389/`. The SDRF and HTA2 exon-to-gene mapping are included under `data/metadata/`. The script uses the frozen mapping when aggregating the processed matrix. | [BioStudies](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6389), [GPL17585](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17585) |

Run these preparatory commands in order. The GEO and ArrayExpress download steps can also be done manually using the official records above and the target paths in the inventory.

```text
python scripts/00_download_public.py
python scripts/00_extract_public_counts.py
Rscript --vanilla scripts/00_prepare_GSE26566.R
python scripts/00_download_emtab_ranges.py
python scripts/00_prepare_clinical_metadata.py
```

The E-MTAB-6389 helper expects the server to support HTTP range requests and the recorded archive size. If the server or network does not support that route, download the complete processed ZIP from the official record, check its expected size and checksum, and extract `data_exp_icc.txt` to the target directory. The GSE107943 metadata helper rebuilds its clinical TSV from the supplied GEO SOFT record. Preserve the frozen iCCA donor inventory and the platform and gene-set inputs in the archive.

### Script order and intermediate files

On Windows, execute `./run_analysis.ps1` in PowerShell after preparing the inputs. It runs the stages below in the listed order. On another system, run each listed R script with `Rscript --vanilla scripts/<filename>` from the project directory. Script `00_setup.R` is sourced by the analysis scripts and `08B` is called by `08`. The label maps for the original and CAF atlases are set within `03B` and `05C`. Inspect the cluster and marker evidence before interpreting a fresh refit because cluster labels depend on the fitted objects and software versions.

| Order | Script | Intermediate and downstream use |
| --- | --- | --- |
| 01 | `01_bulk_expression_enrichment.R` | Generates bulk expression RDS and differential-expression and enrichment outputs. GSE107943 expression is reused in 09 and 14. |
| 02 | `02_singlecell_qc.R` | Generates eight primary-atlas count RDS and QC tables for 03. |
| 03 | `03_singlecell_atlas.R` | Generates clustered and marker-scored Seurat RDS. |
| 03B | `03B_annotate_and_plot_atlas.R` | Generates `03_atlas_annotated.rds` for CAF reclustering and CellChat. |
| 04 | `04_singlecell_validation.R` | Generates the independent annotated Seurat RDS and donor-level results for projection and recovery checks. |
| 05 | `05_sorted_CAF_preparation.R` | Generates the two enriched counts RDS and `05_sorted_clustered.rds` for reclustering and revision QC. |
| 05B | `05B_CAF_recluster.R` | Combines primary and enriched populations and generates `05_CAF_reclustered.rds`. |
| 05C | `05C_CAF_annotation_figures.R` | Generates `05_CAF_annotated.rds` and the CAF state evidence. |
| 06 | `06_CAF_functional_programs.R` | Generates `06_CAF_program_scores.rds` and `CAF_pseudobulk.rds` for the reviewer sensitivity analyses. |
| 07 | `07_cellchat_networks.R` | Generates `07_CellChat_tumor.rds` and the communication results. |
| 08 | `08_CAF_pseudotime.R` | Generates `08_monocle3_CAF_continuum.rds` for the alternate-root test. Calls `08B_monocle2_trajectory.R`, which generates the Monocle 2 checkpoints. |
| 09 | `09_bulk_clinical.R` | Generates `EMTAB_gene_expression.rds` and the baseline survival-model objects. |
| 10 | `10_polish_bulk_panels.R` | Renders bulk discovery and enrichment panels. |
| 10B | `10B_polish_network_bubble.R` | Refines the CellChat ECM bubble panel. |
| 10C | `10C_polish_venn.R` | Renders the candidate-overlap panel. |
| 11 | `11_collect_results.R` | Collects original descriptive and clinical results. |
| 12 | `12_export_source_and_audit.R` | Exports source tables for the cell and trajectory plots, plus the figure audit and software records. |
| 14 | `14_extension_prepare.R` | Assembles `14_extension_inputs.rds` from expression and survival data for WGCNA, prediction, and the revision. |
| 15 | `15_WGCNA_modules.R` | Generates discovery module labels, external preservation eligibility, and the original 100-permutation analysis. |
| 15B | `15B_module_enrichment_projection.R` | Generates GO statistics and the independent module-score object. |
| 16 | `16_survival_ML_DCA.R` | Generates model-prediction, time-dependent ROC, and DCA objects and tables. |
| 17 | `17_extension_audit.R` | Checks the extension figures and locked model predictions. |

Once these steps finish, run `python run_revision.py --output reproduced_revision` to produce the revision statistics and panels. Consult `RDS_inventory.tsv` for the exact archived paths and generating scripts.

## Verification

See [revision/VALIDATION.md](revision/VALIDATION.md) for the checks performed during packaging. The archive records which analyses were rerun from checkpoints. Use the official accession pages and the input inventory when validating a fresh download. After public deposit, verify that the landing page and download work in a signed-out browser, then compare the downloaded ZIP hash with the release checksum.
