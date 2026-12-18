
options(stringsAsFactors = FALSE, timeout = 1200, bitmapType = 'cairo')
Sys.setenv(OMP_NUM_THREADS = '4', OPENBLAS_NUM_THREADS = '4')
set.seed(20261113)
ROOT <- normalizePath(Sys.getenv('ICCA_PROJECT_ROOT',unset=getwd()),winslash='/',mustWork=TRUE)
setwd(ROOT)
FONT <- 'Arial'; BASE_SIZE <- 8
PAL <- c('Tumor epithelial'='#D96B67','Cholangiocytes'='#E9B44C',
         'Hepatocytes'='#93B77B','Fibroblasts'='#B074B6','Endothelial'='#4FA6A0',
         'Macrophages'='#527FB6','Dendritic'='#9CADD1','T cells'='#8DC7C1',
         'NK cells'='#7F86B3','B cells'='#D7A4C7','Other'='#B7BDC8')
CAF_PAL <- c('vCAF'='#548DBA','mCAF'='#CF7064','iCAF'='#E0AC4D',
             'apCAF'='#8D7FB5','eCAF'='#64A99C','Lipofibroblast'='#9DBF75','Lipid-associated'='#9DBF75')
GROUP_PAL <- c('Adjacent'='#4B8BBE','Tumor'='#D66C63')
suppressPackageStartupMessages(library(ggplot2))
PAPER_THEME <- theme_classic(base_size=BASE_SIZE,base_family=FONT) +
            theme(plot.title=element_text(face='bold',size=9),
                  axis.title=element_text(size=8),legend.title=element_text(size=8),
                  legend.text=element_text(size=7),plot.margin=margin(6,7,6,6))
theme_set(PAPER_THEME)


AUTHOR_MARKERS <- list(
  'Tumor epithelial'=c('EPCAM','KRT19','KRT7'),
  'Cholangiocytes'=c('FXYD2','TM4SF4','ANXA4'),
  'Hepatocytes'=c('APOC3','FABP1','APOA1'),
  'B cells'=c('MS4A1','CD79A'),
  'T cells'=c('CD2','CD3D','CD3E'),
  'NK cells'=c('CD7','FGFBP2','KLRF1'),
  'Macrophages'=c('CD14','LYZ','C1QA'),
  'Dendritic'=c('CLEC9A','CD1C','FCER1A'),
  'Fibroblasts'=c('ACTA2','COL1A2','PDGFRB','DCN','LUM'),
  'Endothelial'=c('ENG','VWF','PECAM1'))
AUTHOR_CAF_MARKERS <- list(
  vCAF=c('MCAM','MYH11','GJA4','RGS5','IL6','CCL8'),
  mCAF=c('POSTN','COL5A1','COL5A2','COL6A3','FN1','LUM','DCN','VCAN','CTHRC1'),
  iCAF=c('FBLN1','IGF1','CXCL1','IGFBP6','SLPI','C3','C7','CXCL12'),
  apCAF=c('CD74','HLA-DRA','HLA-DRB1'),
  eCAF=c('KRT19','KRT8','SAA1'),
  Lipofibroblast=c('APOA2','FABP1','FABP4','FRZB','GPX3'))
