#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### LASSO REGRESSION BASED ON PROGNOSTIC INFORMATION (BAD VS GOOD) ####
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(dplyr)
library(magrittr)
library(survival)
library(glmnet)
library(reshape2)
library(ggplot2)

#### PROGNOSTIC DATA PREPARATION ####
# LOAD SURVIVAL DATA OF EMC
survDat.emc <- read.csv("EMC_Translocation-Prognosis-Met_Survival_Updated-Prog.csv")
rownames(survDat.emc) <- survDat.emc$SiName
survDat.emc <- survDat.emc %>%
  dplyr::select(Name, SiName, Prognosis_2.fac, Year_OV, OV)

#### DIFFERENTIAL EXPRESSED GENES ####
topDGE.emc <- read.csv("EMC_DEG-Prognosis.csv", header = TRUE, 
                       check.names = FALSE, row.names = 1) %>% 
  dplyr::filter(Regulation != "No sig.")

#### GENE EXPRESSION DATA SET PREPARATION ####
# LOG2 COUNTS PER MILLION WITH BATCH EFFECT REMOVALS
#cpmExp.emc <- read.csv(
#  "EMC_Gene-expression_Log2CPM-Combat_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names].csv", 
#  header = TRUE, check.names = FALSE, row.names = 1)
cpmExp.emc <- read.csv(
  "EMC_Gene-expression_Med-centered-Log2CPM-Combat_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names].csv", 
  header = TRUE, check.names = FALSE, row.names = 1)
cpmExp.emc <- cpmExp.emc[, survDat.emc$Name]
colnames(cpmExp.emc) <- survDat.emc$SiName
cpmExp.emc <- cpmExp.emc[rownames(topDGE.emc), ]

# COMBINE OUTCOME AND GENE EXPRESSION DATA
survDEG.emc <- cbind(survDat.emc, t(cpmExp.emc)) %>% 
  dplyr::select(-Name, -SiName, -Prognosis_2.fac)
colnames(survDEG.emc) <-stringr::str_replace(colnames(survDEG.emc), "-", "_")

#marker <- c("ZSCAN21", "RPTN",    "PTCH2",   "PXN",    
 #           "COL16A1", "TYMS",    "PXDN",    "H1FX",   
  #          "CCDC97",  "TRIM11",  "IFIT2",   "MCM2",   
   #         "CD300E",  "NUF2")

marker <- c("PXN", "TYMS", "ZSCAN21", "RPTN",  "MCM2",  
            "TRIM11", "PXDN", "NUF2", "COL16A1",  "CD300E",      
            "IFIT2", "H1FX", "PTCH2", "CCDC97")

marker.1 <- c("ZSCAN21", "PXN",    
             "COL16A1", "TYMS",
             "PXDN", "TRIM11")

survDEG.emc <- survDEG.emc[, c("Year_OV", "OV", marker)]

#### LASSO REGRESSION ####
# SOURCE: https://cran.r-project.org/web/packages/glmnet/vignettes/Coxnet.pdf
# REGULIZED COX REGRESSION
x <- survDEG.emc[, -c(1, 2)] %>% 
  tibble::remove_rownames() %>% 
  as.matrix()
#colnames(x) <- NULL
y <- survDEG.emc[, c(1, 2)] %>% 
  tibble::remove_rownames() %>%
  as.matrix()
colnames(y) <- c("time", "status")

fit <-  glmnet(x, y, family = "cox")
plot(fit)
plot(fit, xvar = "lambda", label = TRUE)

# CROSS-VALIDATION (K-FOLD)
set.seed(1)
cvfit <- cv.glmnet(x, y, family = "cox", nfolds = 12)
plot(cvfit)
cvfit$lambda.min
cvfit$lambda.1se

# CREDIT: https://stackoverflow.com/questions/27801130/extracting-coefficient-variable-names-from-glmnet-into-a-data-frame
tmp_coeffs <- coef(cvfit, s = "lambda.min")
marker.lasso <- data.frame(name = tmp_coeffs@Dimnames[[1]][tmp_coeffs@i + 1], 
                           coefficient = tmp_coeffs@x)
write.csv(marker.lasso, "EMC_Data-Result_LASSO.csv", row.names = FALSE)

#### PLOT: LOG LAMBDA VS COEFFICIENT ####
## CREDIT: https://stackoverflow.com/questions/48978179/plotting-lasso-beta-coefficients
beta <- coef(fit)
tmp <- as.data.frame(as.matrix(beta))
tmp$coef <- row.names(tmp)
tmp <- reshape2::melt(tmp, id = "coef")
tmp$variable <- as.numeric(gsub("s", "", tmp$variable))
tmp$lambda <- fit$lambda[tmp$variable+1] # extract the lambda values
tmp$norm <- apply(abs(beta[-1,]), 2, sum)[tmp$variable+1] # compute L1 norm

tmp <- tmp %>%
  dplyr::mutate("candidate" = case_match(
    coef, c("PXN", "TYMS", "H1FX") ~ "canidates",
    .default = "not"
  )) %>%
  dplyr::mutate("line" = case_match(
    coef, c("PXN", "TYMS", "H1FX") ~ "solid",
    .default = "dashed"
  ))

candidate.gene <- data.frame(x.pos = rep(log(min(tmp$lambda))+0.05, 3), 
                            y.pos = c(2.9, 0.5, 0.1), 
                            gene = c("H1FX", "PXN", "TYMS"))
candidate.line <- rep("solid", 14)

candidate.plot <- 
  ggplot(data = NULL) + 
  geom_line(data = tmp, aes(x = log(lambda), y = value, color = candidate, linetype = coef), 
            linewidth = 1) + 
  scale_color_manual(values = c("black", "gray80"), 
                     labels = c("Potential", "Not potential")) + 
  scale_linetype_manual(values = candidate.line) + 
  geom_label(data = candidate.gene, aes(x = x.pos, y = y.pos, label = gene), 
             fontface = "bold", size = 5) + 
  xlab("Log Lambda") + 
  ylab("Coefficients") +
  guides(color = guide_legend(title = "Predictor variables"), 
         linetype = "none") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 14, color = "black"),
        axis.text.x = element_text(size = 14, color = "black"),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.line = element_line(size = 1),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"),
        legend.position = "bottom"
  )
candidate.plot
tiff("EMC_LASSO_Candidate-genes.tiff", 
     width = 20, height = 15, units = "cm", res = 300)
candidate.plot
dev.off()

#### PLOT: LOG LAMBDA VS PARTIAL LIKELIHOOD DEVIANCE ####
tmp.minLambda <- data.frame("lambda" = cvfit$lambda, 
                            "cvm" = cvfit[["cvm"]], 
                            "cvsd" = cvfit[["cvsd"]], 
                            "no.feature" = cvfit[["nzero"]]) %>%
  dplyr::mutate("no.feature1" = dplyr::case_when(
    lambda == cvfit$lambda.min ~ no.feature,
    .default = NA
  ))

minLambda.plot <- 
  ggplot(data = tmp.minLambda, aes(x = log(lambda), y = cvm)) + 
  geom_vline(xintercept = log(cvfit$lambda.min), linetype = "dashed", linewidth = .75) + 
  geom_errorbar(aes(ymin = cvm - cvsd, ymax = cvm + cvsd), width = .05,
                position = position_dodge(.9), color = "gray50") + 
  geom_point() + 
  geom_text(aes(y = 13, label = no.feature), size = 3) +
  geom_label(aes(y = 13, label = no.feature1), fontface = "bold", size = 5) +
  xlab("Log Lambda") + 
  ylab("Patial likelihood deviance") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 14, color = "black"),
        axis.text.x = element_text(size = 14, color = "black"),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.line = element_line(size = 1),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"),
        legend.position = "bottom"
  )
tiff("EMC_LASSO_Cross-validation.tiff", 
     width = 20, height = 15, units = "cm", res = 300)
minLambda.plot
dev.off()
