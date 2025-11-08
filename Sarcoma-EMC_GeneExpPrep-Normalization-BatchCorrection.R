#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### GENE EXPRESSION DATA NORMALIZATION: DATA NORMALIZATION AND BATCH EFFECT CORRECTION PARTS ####
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(magrittr)
library(tibble)
library(stringr)
library(edgeR)

library(sva)
library(ComplexHeatmap)

#### READ DATA PRE-PROCESSED ####
geneExp.emc <- read.csv("EMC_Gene-expression_Raw-count_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names]_Method 2.csv", check.names = FALSE, row.names = 1)
voom(geneExp.emc, design = NULL, plot = TRUE)

#### DATA NORMALIZATION: UPPER QUARTILE ####
# REF: https://bio-protocol.org/exchange/protocoldetail?id=4462&type=1
# CREATE DEGLIST OBJECT
geneExp.emc_obj <- DGEList(counts = geneExp.emc)
# COUNT NORMALIZATION BY USING UPPER QUARTILE (edgeR LIBRARY) ==> CALCULATE SCALING FACTORS
geneExp.emc_uq <- calcNormFactors(geneExp.emc_obj, method = "upperquartile")
# CALCILATE THE CPM WITH THE UPPER QUARTILE NORMALIZED LIBRARY
geneExp.emc_uq.log <- cpm(geneExp.emc_uq, log = TRUE, normalized.lib.sizes = TRUE)
boxplot(geneExp.emc_uq.log, main = "log2 CPM with UQ")

#### BATCH REMOVAL: OLD VS NEW ####
batch.fac <- c(rep('Old', 2), rep('Older', 3), rep('New', 7))
geneExp.emc_rm.batch <- ComBat(dat = geneExp.emc_uq.log, batch = batch.fac, 
                               mod = NULL, par.prior = FALSE, prior.plots = FALSE)
boxplot(geneExp.emc_rm.batch, main = "log2 CPM with batch removals")
write.csv(geneExp.emc_rm.batch, "EMC_Gene-expression_Log2CPM-Combat_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names].csv")

#### LOG2 MEDIAN CONSTANT ACROSS ALL SAMPLES IN EACH GENE ####
geneExp.emc_gene.med <- apply(geneExp.emc_rm.batch, 1, median)
geneExp.emc_med.center <- geneExp.emc_rm.batch - geneExp.emc_gene.med
boxplot(geneExp.emc_med.center, main = "After median-centered normalization")
write.csv(geneExp.emc_med.center, "EMC_Gene-expression_Med-centered-Log2CPM-Combat_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names].csv")
