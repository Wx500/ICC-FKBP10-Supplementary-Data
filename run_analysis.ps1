param([string]$Rscript = 'C:\Program Files\R\R-4.5.2\bin\Rscript.exe')
$ErrorActionPreference = 'Stop'
$projectDirectory = $PSScriptRoot
if (-not (Test-Path -LiteralPath $Rscript)) { $Rscript = (Get-Command Rscript -ErrorAction Stop).Source }
Push-Location -LiteralPath $projectDirectory
try {
  $env:ICCA_PROJECT_ROOT = $projectDirectory
  $scriptFiles = @(
    '01_bulk_expression_enrichment.R', '02_singlecell_qc.R', '03_singlecell_atlas.R',
    '03B_annotate_and_plot_atlas.R', '04_singlecell_validation.R',
    '05_sorted_CAF_preparation.R', '05B_CAF_recluster.R', '05C_CAF_annotation_figures.R',
    '06_CAF_functional_programs.R', '07_cellchat_networks.R', '08_CAF_pseudotime.R',
    '09_bulk_clinical.R', '10_polish_bulk_panels.R', '10B_polish_network_bubble.R',
    '10C_polish_venn.R', '11_collect_results.R', '12_export_source_and_audit.R',
    '14_extension_prepare.R', '15_WGCNA_modules.R', '15B_module_enrichment_projection.R',
    '16_survival_ML_DCA.R', '17_extension_audit.R'
  )
  foreach ($scriptFile in $scriptFiles) {
    Write-Host "Running $scriptFile"
    & $Rscript (Join-Path 'scripts' $scriptFile)
    if ($LASTEXITCODE -ne 0) { throw "Analysis stopped at $scriptFile (exit $LASTEXITCODE)" }
  }
} finally { Pop-Location }
