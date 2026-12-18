
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(WGCNA); library(data.table)})
output <- Sys.getenv('ICCA_REVISION_DIR', 'submission/20261214_revision')
dir.create(file.path(output,'source_data'), recursive=TRUE, showWarnings=FALSE)
input <- readRDS('result/14_extension_inputs/14_extension_inputs.rds')
modules <- fread('result/15_WGCNA/gene_modules.tsv')
eligibility <- fread('result/15_WGCNA/preservation_gene_eligibility.tsv')
genes <- eligibility[retained_for_preservation == TRUE, gene]
colors <- setNames(modules$module, modules$gene)
discovery <- t(input$train_expr[genes,,drop=FALSE])
validation <- t(input$test_expr[genes,,drop=FALSE])
stopifnot(nrow(discovery)==78,nrow(validation)==30,sum(colors[genes]=='brown')==491)
n_permutations <- as.integer(Sys.getenv('ICCA_PRES_PERMUTATIONS','500'))
workers <- parallel::makePSOCKcluster(4, outfile=file.path(output,'preservation_workers.log'))
doParallel::registerDoParallel(workers)
preservation <- modulePreservation(list(EMTAB=list(data=discovery), GSE107943=list(data=validation)),
   multiColor=list(EMTAB=colors[genes]), referenceNetworks=1, nPermutations=n_permutations,
   networkType='signed', corFnc='bicor', corOptions='use="p", maxPOutliers=0.05',
   randomSeed=20261114, maxModuleSize=500, maxGoldModuleSize=500,
   savePermutedStatistics=FALSE, parallelCalculation=TRUE, verbose=3)
parallel::stopCluster(workers)
saveRDS(preservation,file.path(output,'source_data',paste0('preservation_',n_permutations,'.rds')))
z <- as.data.table(preservation$preservation$Z[[1]][[2]],keep.rownames='module')
observed <- as.data.table(preservation$preservation$observed[[1]][[2]],keep.rownames='module')
stats <- merge(z, observed[,c('module',grep('medianRank',names(observed),value=TRUE)),with=FALSE],by='module')
stats[,permutations:=n_permutations]
fwrite(stats,file.path(output,'source_data',paste0('preservation_',n_permutations,'.tsv')),sep='\t')
print(stats[module=='brown'])
