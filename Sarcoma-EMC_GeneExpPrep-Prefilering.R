#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### GENE EXPRESSION DATA PREPARATION: PRE-FILTERING PART ####
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(magrittr)
library(tibble)
library(stringr)
library(edgeR)

#### CLINICAL DATA PREPARATION ####
# LOAD CLINICAL DATA SET OF EMC
clinical.emc <- 
  read.csv("EMC_Clinical-data_Updated 2.csv", header = TRUE, check.names = FALSE)

#### GENE EXPRESSION DATA SET PREPARATION ####
# LOAD GENE EXPRESSION DATA SET OF EMC
geneExp.emc <- 
  read.csv("EMC_Gene-expression_Raw-count [Mapped names].csv", 
           header = TRUE, check.names = FALSE, row.names = 1)
# SELECT GENE EXPRESSION FOLOWING EMC SAMPLES
geneExp.emc <- geneExp.emc %>%
  dplyr::select(clinical.emc$Name) %>%
  dplyr::mutate("HUGOsymbols" = str_replace(rownames(geneExp.emc), "\\_.*", ""), 
                .before = 1) 

#### DATA PRE-PROCESSING ####
# 1. REMOVE GENES WITH DUPLICATED GENE SYMBOLS
sym.dup  <- geneExp.emc$HUGOsymbols[which(duplicated(geneExp.emc$HUGOsymbols))]
geneEXP.emc_nodup <- geneExp.emc[-which(geneExp.emc$HUGOsymbols %in% sym.dup), ]

# CHECK IMMUNE RELATED GENES IN THE DATA SET WITH NO DUPLICATED GENES
#geneEXP.emc_nodup$HUGOsymbols[which(geneEXP.emc_nodup$HUGOsymbols %in% c("PDCD1", "CD274", "PDCD1LG2", "CTLA4", "HAVCR2", "LAG3", "CD276"))]

# CHANGE ROW NAMES OF THE GENE EXPRESSION DATA SET
geneEXP.emc_nodup <- geneEXP.emc_nodup %>% 
  tibble::remove_rownames() %>%
  tibble::column_to_rownames(var = "HUGOsymbols")

# 2. REMOVE GENES WITH NO EXPRESSION FOR ALL SAMPLES
geneExp.emc_rm <- geneEXP.emc_nodup[-which(apply(geneEXP.emc_nodup, 1, sum) == 0), ]

# 2.5 CHECK SAMPLES WITH 3RD QUARTILE = 0  OR MEAN ≈ 0 --> THERE ARE LOTS OF ZERO VALUE OF GENES
geneExp.emc_rev <- geneExp.emc_rm[, which(colnames(geneExp.emc_rm) %in% 
                                            c("5JC",  "6MP",  "8EJC", 
                                              "9SBG", "10PM", "14JY", "15LN"))]

for (i in 1:ncol(geneExp.emc_rev)) {
  dat <- as.numeric(log2(geneExp.emc_rev[, i] + 1))
  #dat <- dat[-which(dat %in% -2)]
  hist(dat, main = colnames(geneExp.emc_rev)[i])
  print(colnames(geneExp.emc_rev)[i])
  print(summary(dat))
}

# 3. REMOVE SAMPLES LACKING GENE EXPRESSION LEVELS, OUTLIER AND NO DAPI.
potsamp.pos <- which(clinical.emc$Name %in% c("1AI", "3ROK", "7RL", 
                                              "11RT", "13JJ"))
newsamp.pos <- which(clinical.emc$Block_age == "New" & 
                       clinical.emc$FISH != "No DAPI" & 
                       !is.na(clinical.emc$Prognosis))
clinical.emc_combine <- clinical.emc[c(potsamp.pos, newsamp.pos), ]
clinical.emc_combine <- clinical.emc_combine[-which(clinical.emc_combine$Name == "28KP"), ]
#write.csv(clinical.emc_combine, "EMC_Clinical-data_Updated-Combined.csv", row.names = FALSE)

geneExp.emc_combine <- geneExp.emc_rm %>%
  dplyr::select(clinical.emc_combine$Name)
boxplot(t(scale(t(log2(geneExp.emc_combine + .25)))), main = "After combining EMC samples")

# 4. FILTER SOME GENES WITH LOW EXPRESSION
# METHOD 2
# REF: https://doi.org/10.3389/fgene.2021.632620
qt.cutoff <- 0.25 # DEFINE THE PERCENTILE CUT-OFF VALUE
num.collect <- vector() # CREATE A VECTOR FOR COLLECTING THE NUMBER OF SAMPLES WHICH HIT THE CONDITION --> EXPRESSION VALUE > QUANTILE VALUE IN EACH GENE ACROSS ALL SAMPLES
# THIS FOR LOOP WILL BE PROCESSING FOR A WHILE
for (gene.name in rownames(geneExp.emc_combine)) {
  tmp <- as.numeric(geneExp.emc_combine[gene.name, ])
  num.collect <- append(num.collect, length(which(tmp > quantile(tmp, qt.cutoff))))
}
table(num.collect) # CHECK THE DISTRIBUTION OF SAMPLES

## A SCORE WAS CONSTRUCTED FOR EACH GENE BY COUNTING THE NUMBER OF SAMPLES WITH EXPRESSION VALUES BELOW THE 25TH GENE PERCENTILE 
samp.cutoff <- round(ncol(geneExp.emc_combine)*.5) # 50% OF NUMBER OF SAMPLES
geneExp.emc_cutlow <- geneExp.emc_combine[which(num.collect >= samp.cutoff), ]
boxplot(t(scale(t(log2(geneExp.emc_cutlow + 0.25)))))

write.csv(geneExp.emc_cutlow, "EMC_Gene-expression_Raw-count_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names]_Method 2.csv")
