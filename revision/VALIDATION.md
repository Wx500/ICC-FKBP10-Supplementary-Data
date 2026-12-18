# Checkpoint verification

The archive contains 52 RDS files at the project-relative paths used by the analysis scripts. `RDS_inventory.tsv` gives their locations and producers. The two GEOquery RDS files are derived from GSE26566 and GPL6104.

The following checks were performed in the recorded Windows R 4.5.2 environment.

- The revision runner executed `20_reviewer_sensitivity.R` and `21_root_sensitivity.R` from the included checkpoints. Nineteen regenerated TSVs matched their archived files byte for byte. The donor-by-source marker table matched by column name, row, and numeric value within tolerance after accounting for row and column ordering and floating-point rounding.
- The figure scripts `22_revised_figures.R` and `24_preservation_figure.R` exported 18 PDF/PNG panel pairs. Fig. 5C used the archived 500-permutation statistics. The archived preservation table also matched the table the runner staged for this check.
- The preservation script `19_preservation.R` completed an independent eight-permutation smoke test. It read the included module eligibility and expression inputs and generated the expected RDS and TSV in a separate test directory. The report uses the original 500-permutation output, which is included in this archive.
- The package check found the directly used R packages in the recorded library. All ZIP members other than the checksum manifest are listed in `SHA256SUMS.tsv` with their size and SHA-256 hash.

A clean rebuild from newly downloaded public inputs and a fresh package installation remains to be validated. The public accession and acquisition inventory records the input sources. The archive is supplied as a local release for deposit. Access permissions and the public release URL can be checked after a repository location is assigned.
