#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### UNIVARIATE COX REGRESSION ANALYSIS WITH PERMUTION (N=5000) BASED ON PROGNOSTIC INFORMATION (BAD VS GOOD) ####
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(dplyr)
library(magrittr)
library(survival)
library(survminer)

#### PROGNOSTIC DATA PREPARATION ####
# LOAD SURVIVAL DATA OF EMC
survDat.emc <- read.csv("EMC_Translocation-Prognosis_Survival-Progression-free_Updated-Prog.csv")
rownames(survDat.emc) <- survDat.emc$SiName
survDat.emc <- survDat.emc %>%
  dplyr::select(Name, SiName, Prognosis_2.fac, Year_OV, OV)

#### DIFFERENTIAL EXPRESSED GENES ####
topDGE.emc <- read.csv("EMC_DEG-Prognosis.csv", header = TRUE, 
                       check.names = FALSE, row.names = 1) %>% 
  dplyr::filter(Regulation != "No sig.")

#### GENE EXPRESSION DATA SET PREPARATION ####
# LOG2 COUNTS PER MILLION WITH BATCH EFFECT REMOVALS
cpmExp.emc <- read.csv(
  "EMC_Gene-expression_Log2CPM-Combat_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names].csv", 
  header = TRUE, check.names = FALSE, row.names = 1)
cpmExp.emc <- cpmExp.emc[, survDat.emc$Name]
colnames(cpmExp.emc) <- survDat.emc$SiName
cpmExp.emc <- cpmExp.emc[rownames(topDGE.emc), ]

# COMBINE OUTCOME AND GENE EXPRESSION DATA
survDEG.emc <- cbind(survDat.emc, t(cpmExp.emc)) %>% 
  dplyr::select(-Name, -SiName, -Prognosis_2.fac)
colnames(survDEG.emc) <-stringr::str_replace(colnames(survDEG.emc), "-", "_")

marker <- c("ZSCAN21", "RPTN",    "PTCH2",   "PXN",    
            "COL16A1", "TYMS",    "PXDN",    "H1FX",   
            "CCDC97",  "TRIM11",  "IFIT2",   "MCM2",   
            "CD300E",  "NUF2",    "PCDHGA10")

survDEG.emc <- survDEG.emc[, c("Year_OV", "OV", marker)]

#### PERMUTION TEST ####
# CREATE PERMUTATION DATA GENERATOR FUNCTION
gen.perm <- function(.data, control = "time_surv", nperm = 5000){
  perm.dat <- list()
  for (i in 1:nperm) {
    #.data <- survDEG.emc
    #control <-  "Year_OV"
    ctrl.index <- runif(length(.data[, control]), min = 0, max = 1)
    uniform.dat <- .data
    uniform.dat[, control] <- .data[, control][order(ctrl.index)]
    perm.dat[[i]] <- uniform.dat
  }
  return(perm.dat)
}

# GENERATE PERMUTATION DATA
set.seed(123)
perm.dat_OV <- gen.perm(survDEG.emc, control = "Year_OV", nperm = 5000)

#### UNIVARIATE ANALYSIS FOR PERMUTION DATA ####
uni.coxph <- function(.data, formula.par = c("Year_OV", "OV"), 
                      formula.cox = "Surv(Year_OV, OV)~"){
  #.data <- perm.dat_OV
  #formula.par <- c("Year_OV", "OV")
  #formula.cox <- "Surv(Year_OV, OV)~"
  uni.dat <- data.frame()
  for (n in 1:length(.data)) {
    # DEFINE COVARIATES
    #n <- 1
    covariates <- colnames(.data[[n]])[-which(colnames(.data[[n]]) %in% formula.par)]
    # DEFINE THE FORMULAS FOR ALL COVARIATES
    uni.formula <- sapply(covariates,
                          function(x) as.formula(paste(formula.cox, x)))
    # COMPUTE THE COX REGRESSION MODEL
    uni.model <- lapply(uni.formula, function(x){coxph(x, data = .data[[n]])})
    # EXTRACT DATA 
    uni.result <- lapply(uni.model, 
                         function(x){ 
                           x <- summary(x) 
                           p.value <- signif(x$wald["pvalue"], digits = 2)
                           return(p.value)
                         })
    uni.dat <- rbind(uni.dat, data.frame((as.data.frame(uni.result, check.names = FALSE))))
  }
  return(uni.dat)
}
uni.dat_OV <- uni.coxph(perm.dat_OV, formula.par = c("Year_OV", "OV"), 
                        formula.cox = "Surv(Year_OV, OV)~")
write.csv(uni.dat_OV, "EMC_Permutation-Pval_Univariate-COXPH.csv", row.names = TRUE)

#### EMPIRICAL P VALUE CALCULATION ####
# FUNCTION FOR CALCULATE EMPIRICAL P VALUES
# AJ.BHOOM'S PAPER
empp <- function(.x,.p) {
  return((sum(.x<.p)+1)/(length(.x)+1))
}
# CREATE NUMERIC VECTOR FOR EMPRICAL P VALUES
empirical_p <- numeric(length(marker))
names(empirical_p) <- marker
# DEFINE EMPIRICAL P VALUES OF THE MARKERS
#global.p <- read.csv("EMC_Data-Result_Univariate-COXPH.csv", header = TRUE) %>% 
 # dplyr::select(p.value)
global.p <- c(0.026, 0.037, 0.048, 0.013, 0.044, 0.022, 0.040, 0.045,
              0.048, 0.039, 0.045, 0.037, 0.045, 0.042, 0.051)
# CALCULATE EMPIRICAL P VALUES FROM 5000 PERMUATION
for (i in 1:length(global.p)) {
  empirical_p[i] <- empp(uni.dat_OV[, i], global.p[i])
}
empirical_p[empirical_p < 0.05]
univ.result_OV.top <- cbind(empirical_p, global.p)
write.csv(univ.result_OV.top, "EMC_Empirical-Global-Pval_Univariate-COXPH.csv")
