#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### MULTIVARIABLE REGRESSION FROM LASSO REGRESSION BASED ON PROGNOSTIC INFORMATION (BAD VS GOOD) ####
#### 3 CANIDATE GENES ####
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(dplyr)
library(magrittr)
library(survival)
library(survminer)
library(glmnet)
library(ComplexHeatmap)
library(circlize)
library(timeROC)
library(colorspace)
library(gridExtra)

#### PROGNOSTIC DATA PREPARATION ####
# LOAD SURVIVAL DATA OF EMC
survDat.emc <- read.csv("EMC_Translocation-Prognosis-Met_Survival_Updated-Prog.csv")
rownames(survDat.emc) <- survDat.emc$SiName
survDat.emc <- survDat.emc %>%
  dplyr::select(Name, SiName, Prognosis_2, Prognosis_2.fac, Year_OV, OV)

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
survDEG.emc <- cbind(survDat.emc, t(cpmExp.emc))
colnames(survDEG.emc) <-stringr::str_replace(colnames(survDEG.emc), "-", "_")

marker <- c("ZSCAN21", "PXN",    
            "COL16A1", "TYMS",
            "PXDN", "TRIM11", "H1FX")

marker <- c("PXN", "TYMS", "ZSCAN21", "RPTN",  "MCM2",  
            "TRIM11", "PXDN", "NUF2", "COL16A1",  "CD300E",      
            "IFIT2", "H1FX", "PTCH2", "CCDC97")

survDEG.emc <- survDEG.emc[, c("Name", "SiName", "Prognosis_2", "Prognosis_2.fac", 
                               "Year_OV", "OV", marker)]

## OVERALL SURVIVAL
# OS: COMPUTE MULTIVARIATE COX REGRESSION MODEL WITH LASSO CRITETIA
multi.result_m1 <- coxph(Surv(Year_OV, OV) ~ PXN, data =  survDEG.emc)
summary(multi.result_m1)

multi.result_m2 <- coxph(Surv(Year_OV, OV) ~ TYMS, data =  survDEG.emc)
summary(multi.result_m2)

multi.result_m3 <- coxph(Surv(Year_OV, OV) ~ H1FX, data =  survDEG.emc)
summary(multi.result_m3)

multi.result_m4 <- coxph(Surv(Year_OV, OV) ~ PXN + TYMS, data =  survDEG.emc)
summary(multi.result_m4)

multi.result_m5 <- coxph(Surv(Year_OV, OV) ~ PXN + H1FX, data =  survDEG.emc)
summary(multi.result_m5)

multi.result_m6 <- coxph(Surv(Year_OV, OV) ~ TYMS + H1FX, data =  survDEG.emc)
summary(multi.result_m6)

multi.result_m0 <- coxph(Surv(Year_OV, OV) ~ PXN + H1FX + TYMS, data =  survDEG.emc)
summary(multi.result_m0)

# AIC & BIC
AIC(multi.result_m1, multi.result_m2, multi.result_m3, 
    multi.result_m4, multi.result_m5, multi.result_m6, multi.result_m0)
BIC(multi.result_m1, multi.result_m2, multi.result_m3, 
    multi.result_m4, multi.result_m5, multi.result_m6, multi.result_m0)

# CONCORDANCE: C-INDEX
summary(multi.result_m1)$concordance[1]
summary(multi.result_m2)$concordance[1]
summary(multi.result_m3)$concordance[1]
summary(multi.result_m4)$concordance[1]
summary(multi.result_m5)$concordance[1]
summary(multi.result_m6)$concordance[1]
summary(multi.result_m0)$concordance[1]

# DEVIANCE OF COX MODEL: LIKELIHOOD RATIO TEST
anova(multi.result_m1, multi.result_m4, test = "LRT") # REF. MODEL: PXN
anova(multi.result_m1, multi.result_m5, test = "LRT") # REF. MODEL: PXN

anova(multi.result_m2, multi.result_m4, test = "LRT") # REF. MODEL: TYMS
anova(multi.result_m2, multi.result_m6, test = "LRT") # REF. MODEL: TYMS

anova(multi.result_m1, multi.result_m0, test = "LRT") # REF. MODEL: PXN
anova(multi.result_m2, multi.result_m0, test = "LRT") # REF. MODEL: TYMS
anova(multi.result_m3, multi.result_m0, test = "LRT") # REF. MODEL: H1FX

anova(multi.result_m4, multi.result_m0, test = "LRT") # REF. MODEL: PXN + TYMS
anova(multi.result_m5, multi.result_m0, test = "LRT") # REF. MODEL: PXN + H1FX
anova(multi.result_m6, multi.result_m0, test = "LRT") # REF. MODEL: TYMS + H1FX

# RISK SCORE CONSTRUCTION
m4.coef <- multi.result_m4$coefficients
m4.val <- predict(multi.result_m4, type = "lp")
m4.med_riskscore <- median(m4.val)

m4.dat <- data.frame(survDEG.emc[, c("Name", "SiName", "Prognosis_2", "Prognosis_2.fac",
                                              "Year_OV", "OV", names(m4.coef))],
                              "RiskScore" = m4.val) %>% 
  dplyr::mutate("EventType" = dplyr::case_when(OV == 1 ~ "Dead", OV == 0 ~ "Alive")) %>%
  #dplyr::mutate("EventType.num" = dplyr::case_when(OV == 1 ~ 1, OV == 0 ~ 2)) %>%
  dplyr::mutate("PrognosisType" = dplyr::case_when(Prognosis_2 == "G" ~ "Good", 
                                                   Prognosis_2 == "B" ~ "Poor")) %>% 
  dplyr::mutate("RiskType" = dplyr::case_when(RiskScore > m4.med_riskscore ~ "High", 
                                              RiskScore < m4.med_riskscore ~ "Low")) %>%
  dplyr::mutate("RiskType.num" = dplyr::case_when(RiskScore > m4.med_riskscore ~ 1, 
                                                  RiskScore < m4.med_riskscore ~ 2)) %>%
  dplyr::arrange(RiskScore) %>%
  dplyr::mutate("RiskOrder" = seq(1:nrow(survDEG.emc)))

m4.surv_risktype <- survfit(Surv(Year_OV, OV) ~ RiskType, data = m4.dat)
ggsurvplot(m4.surv_risktype, conf.int = FALSE, 
           pval = TRUE, risk.table = TRUE, 
           legend.title = "Risk", legend.labs = c("High", "Low"),
           palette = c("firebrick", "darkslateblue"),
           ggtheme = theme_bw())

ggplot(data = m4.dat, mapping = aes(x = RiskOrder, y = RiskScore, color = RiskType)) + 
  geom_hline(yintercept = m4.med_riskscore, linetype = 2) + 
  geom_point(size = 3) + 
  scale_color_manual(values = c("High" = "firebrick", "Low" = "darkslateblue")) +
  theme_bw()

ggplot(data = m4.dat, mapping = aes(x = RiskScore, y = Year_OV, color = EventType)) +
  geom_vline(xintercept = m4.med_riskscore, linetype = 2) +
  geom_point(size = 3)  + 
  scale_color_manual(values = c("Dead" = "black", "Alive" = "ivory3")) +
  theme_bw()

ggplot(data = m4.roc_df, mapping = aes(x = fp, y = tp, color = time, linetype = time)) +
  geom_line(size = 1) +
  theme_bw()

m4.heatmapPlot <- 
  Heatmap(t(m4.dat[, c(names(m4.coef))]), 
          name = "Median centered GEP",
          col = colorRamp2(c(-4, -2, 0, 2, 4),
                           rev(c('#f07167','#fed9b7',
                                 '#fdfcdc',
                                 '#00afb9','#0081a7'))),
          
          cluster_rows = TRUE,
          clustering_distance_rows = "euclidean",
          clustering_method_rows = "ward.D2",
          cluster_columns = FALSE,
          cluster_column_slices = FALSE,
          clustering_distance_columns = "euclidean",
          clustering_method_columns = "ward.D2",
          show_row_names = TRUE,
          show_column_names = TRUE,
          row_title = "Gene",
          row_title_gp = gpar(fontsize = 12, fontface = "bold"),
          column_title = "EMC samples",
          column_title_gp = gpar(fontsize = 12, fontface = "bold"),
          column_split = m4.dat$RiskType,
          
          heatmap_legend_param = list(legend_direction = "horizontal",
                                      legend_width = unit(5, "cm"),
                                      grid_height = unit(2, "mm"),
                                      labels_gp = gpar(fontsize = 12), 
                                      title_position = "topcenter"),
          
          top_annotation = HeatmapAnnotation(
            "Risk" = m4.dat$RiskType,
            "Event" = m4.dat$EventType, 
            "Prognosis" = m4.dat$PrognosisType,
            col = list(
              "Risk" = c("High" = "firebrick", "Low" = "darkslateblue"),
              "Event" = c("Dead" = "black", "Alive" = "ivory3"), 
              "Prognosis" = c("Poor" = "#f7a072", "Good" = "#809bce")),
            annotation_legend_param = list(
              "Risk" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                            grid_width = unit(2, "mm"),
                            legend_direction = "horizontal",
                            labels_gp = gpar(fontsize = 11)),
              "Event" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                             grid_width = unit(2, "mm"),
                             legend_direction = "horizontal",
                             labels_gp = gpar(fontsize = 11)),
              "Prognosis" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                                 grid_width = unit(2, "mm"),
                                 legend_direction = "horizontal",
                                 labels_gp = gpar(fontsize = 11))
            ),
            gp = gpar(col = "white", lwd = 1)
          ),
          rect_gp = gpar(col = "white", lwd = 1)
  )
draw(m4.heatmapPlot, heatmap_legend_side = "bottom")

m5.coef <- multi.result_m5$coefficients
m5.val <- predict(multi.result_m5, type = "lp")
m5.med_riskscore <- median(m5.val)

m5.dat <- data.frame(survDEG.emc[, c("Name", "SiName", "Prognosis_2", "Prognosis_2.fac",
                                                 "Year_OV", "OV", names(m5.coef))],
                                 "RiskScore" = m5.val) %>% 
  dplyr::mutate("EventType" = dplyr::case_when(OV == 1 ~ "Dead", OV == 0 ~ "Alive")) %>%
  dplyr::mutate("PrognosisType" = dplyr::case_when(Prognosis_2 == "G" ~ "Good", 
                                                   Prognosis_2 == "B" ~ "Poor")) %>% 
  dplyr::mutate("RiskType" = dplyr::case_when(RiskScore > m5.med_riskscore ~ "High", 
                                              RiskScore < m5.med_riskscore ~ "Low")) %>%
  dplyr::arrange(RiskScore) %>%
  dplyr::mutate("RiskOrder" = seq(1:nrow(survDEG.emc)))
write.csv(m5.dat, "EMC_Risk-score-M5.csv", row.names = FALSE)

m5.surv_risktype <- survfit(Surv(Year_OV, OV) ~ RiskType, data = m5.dat)
ggsurvplot(m5.surv_risktype, conf.int = FALSE, 
           pval = TRUE, risk.table = TRUE, 
           legend.title = "Risk", legend.labs = c("High", "Low"),
           palette = c("firebrick", "darkslateblue"),
           ggtheme = theme_bw())

timePoints <- c(3, 5, 10)
m5.roc <- timeROC(T = m5.dat$Year_OV, delta = m5.dat$OV, 
                  marker = m5.dat$RiskScore, cause = 1, 
                  times = timePoints, iid = TRUE, weighting = "marginal")
timeYears.1 <- "t=3"
timeYears.2 <- "t=5"
timeYears.3 <- "t=10"
m5.roc_t1 <- data.frame("tp" = m5.roc$TP[, timeYears.1], "fp" = m5.roc$FP[, timeYears.1], 
                         "time" = rep(m5.roc$times[1], length(m5.roc$TP[, timeYears.1])), 
                         "AUC" = rep(m5.roc$AUC[timeYears.1], length(m5.roc$TP[, timeYears.1])))
m5.roc_t2 <- data.frame("tp" = m5.roc$TP[, timeYears.2], "fp" = m5.roc$FP[, timeYears.2], 
                        "time" = rep(m5.roc$times[2], length(m5.roc$TP[, timeYears.2])), 
                        "AUC" = rep(m5.roc$AUC[timeYears.2], length(m5.roc$TP[, timeYears.2])))
m5.roc_t3 <- data.frame("tp" = m5.roc$TP[, timeYears.3], "fp" = m5.roc$FP[, timeYears.3], 
                        "time" = rep(m5.roc$times[3], length(m5.roc$TP[, timeYears.3])), 
                        "AUC" = rep(m5.roc$AUC[timeYears.3], length(m5.roc$TP[, timeYears.3])))
ggplot(data = m5.roc_t1, mapping = aes(x = fp, y = tp)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey80") + 
  geom_line(size = 1) +
  labs(x = "False positive rate", y = "True positive rate", 
       title = paste("AUC at 3 years", unique(m5.roc_t1$AUC), sep = ": ")) +
  theme_bw() 
ggplot(data = m5.roc_t2, mapping = aes(x = fp, y = tp)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey80") + 
  geom_line(size = 1) +
  labs(x = "False positive rate", y = "True positive rate", 
       title = paste("AUC at 5 years", unique(m5.roc_t2$AUC), sep = ": ")) +
  theme_bw() 
ggplot(data = m5.roc_t3, mapping = aes(x = fp, y = tp)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey80") + 
  geom_line(size = 1) +
  labs(x = "False positive rate", y = "True positive rate", 
       title = paste("AUC at 10 years", unique(m5.roc_t3$AUC), sep = ": ")) +
  theme_bw() 

ggplot(data = m5.dat, mapping = aes(x = RiskOrder, y = RiskScore, color = RiskType)) + 
  geom_hline(yintercept = m5.med_riskscore, linetype = 2) + 
  geom_point(size = 3) + 
  scale_color_manual(values = c("High" = "firebrick", "Low" = "darkslateblue")) +
  theme_bw()

ggplot(data = m5.dat, mapping = aes(x = RiskOrder, y = Year_OV, color = EventType)) +
  #geom_vline(xintercept = m5.med_riskscore, linetype = 2) +
  geom_point(size = 3)  + 
  scale_color_manual(values = c("Dead" = "black", "Alive" = "ivory3")) +
  theme_bw()

m5.dat$RiskType <- factor(m5.dat$RiskType, levels = c("Low" , "High"))
m5.heatmapPlot <- 
  Heatmap(t(m5.dat[, c(names(m5.coef))]), 
          name = "Median centered GEP",
          col = colorRamp2(c(-4, -2, 0, 2, 4),
                           rev(c('#f07167','#fed9b7',
                                 '#fdfcdc',
                                 '#00afb9','#0081a7'))),
          
          cluster_rows = TRUE,
          clustering_distance_rows = "euclidean",
          clustering_method_rows = "ward.D2",
          cluster_columns = FALSE,
          cluster_column_slices = FALSE,
          clustering_distance_columns = "euclidean",
          clustering_method_columns = "ward.D2",
          show_row_names = TRUE,
          show_column_names = TRUE,
          row_title = "Gene",
          row_title_gp = gpar(fontsize = 12, fontface = "bold"),
          column_title = "EMC samples",
          column_title_gp = gpar(fontsize = 12, fontface = "bold"),
          column_split = m5.dat$RiskType,
          
          heatmap_legend_param = list(legend_direction = "horizontal",
                                      legend_width = unit(5, "cm"),
                                      grid_height = unit(2, "mm"),
                                      labels_gp = gpar(fontsize = 12), 
                                      title_position = "topcenter"),
          
          top_annotation = HeatmapAnnotation(
            "Risk" = m5.dat$RiskType,
            "Event" = m5.dat$EventType, 
            "Prognosis" = m5.dat$PrognosisType,
            col = list(
              "Risk" = c("High" = "firebrick", "Low" = "darkslateblue"),
              "Event" = c("Dead" = "black", "Alive" = "ivory3"), 
              "Prognosis" = c("Poor" = "#f7a072", "Good" = "#809bce")),
            annotation_legend_param = list(
              "Risk" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                            grid_width = unit(2, "mm"),
                            legend_direction = "horizontal",
                            labels_gp = gpar(fontsize = 11)),
              "Event" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                             grid_width = unit(2, "mm"),
                             legend_direction = "horizontal",
                             labels_gp = gpar(fontsize = 11)),
              "Prognosis" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                                 grid_width = unit(2, "mm"),
                                 legend_direction = "horizontal",
                                 labels_gp = gpar(fontsize = 11))
            ),
            gp = gpar(col = "white", lwd = 1)
          ),
          rect_gp = gpar(col = "white", lwd = 1)
  )
draw(m5.heatmapPlot, heatmap_legend_side = "bottom")

m6.coef <- multi.result_m6$coefficients
m6.val <- predict(multi.result_m6, type = "lp")
m6.med_riskscore <- median(m6.val)

m6.dat <- data.frame(survDEG.emc[, c("Name", "SiName", "Prognosis_2", "Prognosis_2.fac",
                                     "Year_OV", "OV", names(m6.coef))],
                     "RiskScore" = m6.val) %>% 
  dplyr::mutate("EventType" = dplyr::case_when(OV == 1 ~ "Dead", OV == 0 ~ "Alive")) %>%
  dplyr::mutate("PrognosisType" = dplyr::case_when(Prognosis_2 == "G" ~ "Good", 
                                                   Prognosis_2 == "B" ~ "Poor")) %>% 
  dplyr::mutate("RiskType" = dplyr::case_when(RiskScore > m6.med_riskscore ~ "High", 
                                              RiskScore < m6.med_riskscore ~ "Low")) %>%
  dplyr::arrange(RiskScore) %>%
  dplyr::mutate("RiskOrder" = seq(1:nrow(survDEG.emc)))

m6.surv_risktype <- survfit(Surv(Year_OV, OV) ~ RiskType, data = m6.dat)
ggsurvplot(m6.surv_risktype, conf.int = FALSE, 
           pval = TRUE, risk.table = TRUE, 
           legend.title = "Risk", legend.labs = c("High", "Low"),
           palette = c("firebrick", "darkslateblue"),
           ggtheme = theme_bw())

ggplot(data = m6.dat, mapping = aes(x = RiskOrder, y = RiskScore, color = RiskType)) + 
  geom_hline(yintercept = m6.med_riskscore, linetype = 2) + 
  geom_point(size = 3) + 
  scale_color_manual(values = c("High" = "firebrick", "Low" = "darkslateblue")) +
  theme_bw()

ggplot(data = m6.dat, mapping = aes(x = RiskScore, y = Year_OV, color = EventType)) +
  geom_vline(xintercept = m6.med_riskscore, linetype = 2) +
  geom_point(size = 3)  + 
  scale_color_manual(values = c("Dead" = "black", "Alive" = "ivory3")) +
  theme_bw()

m6.heatmapPlot <- 
  Heatmap(t(m6.dat[, c(names(m6.coef))]), 
          name = "Median centered GEP",
          col = colorRamp2(c(-4, -2, 0, 2, 4),
                           rev(c('#f07167','#fed9b7',
                                 '#fdfcdc',
                                 '#00afb9','#0081a7'))),
          
          cluster_rows = TRUE,
          clustering_distance_rows = "euclidean",
          clustering_method_rows = "ward.D2",
          cluster_columns = FALSE,
          cluster_column_slices = FALSE,
          clustering_distance_columns = "euclidean",
          clustering_method_columns = "ward.D2",
          show_row_names = TRUE,
          show_column_names = TRUE,
          row_title = "Gene",
          row_title_gp = gpar(fontsize = 12, fontface = "bold"),
          column_title = "EMC samples",
          column_title_gp = gpar(fontsize = 12, fontface = "bold"),
          column_split = m6.dat$RiskType,
          
          heatmap_legend_param = list(legend_direction = "horizontal",
                                      legend_width = unit(5, "cm"),
                                      grid_height = unit(2, "mm"),
                                      labels_gp = gpar(fontsize = 12), 
                                      title_position = "topcenter"),
          
          top_annotation = HeatmapAnnotation(
            "Risk" = m6.dat$RiskType,
            "Event" = m6.dat$EventType, 
            "Prognosis" = m6.dat$PrognosisType,
            col = list(
              "Risk" = c("High" = "firebrick", "Low" = "darkslateblue"),
              "Event" = c("Dead" = "black", "Alive" = "ivory3"), 
              "Prognosis" = c("Poor" = "#f7a072", "Good" = "#809bce")),
            annotation_legend_param = list(
              "Risk" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                            grid_width = unit(2, "mm"),
                            legend_direction = "horizontal",
                            labels_gp = gpar(fontsize = 11)),
              "Event" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                             grid_width = unit(2, "mm"),
                             legend_direction = "horizontal",
                             labels_gp = gpar(fontsize = 11)),
              "Prognosis" = list(title_gp = gpar(fontsize = 11, fontface = "bold"),
                                 grid_width = unit(2, "mm"),
                                 legend_direction = "horizontal",
                                 labels_gp = gpar(fontsize = 11))
            ),
            gp = gpar(col = "white", lwd = 1)
          ),
          rect_gp = gpar(col = "white", lwd = 1)
  )
draw(m6.heatmapPlot, heatmap_legend_side = "bottom")

m0.coef <- multi.result_m0$coefficients #<- c(0.20555077, 0.03818047, 0.11935144) # coeff from lasso
#names(multi.result_m0$coefficients) <-  c("PXN", "H1FX", "TYMS")
#names(m0.coef) <-  c("PXN", "H1FX", "TYMS")
m0.val <- predict(multi.result_m0, type = "lp")
m0.med_riskscore <- median(m0.val)

#m0.exp <- survDEG.emc[, names(m0.coef)]
#m0.val <- apply(t(m0.coef*t(m0.exp)), 1, sum)
#m0.med_riskscore <- median(m4.pxn.tyms_val)

m0.dat <- data.frame(survDEG.emc[, c("Name", "SiName", "Prognosis_2", "Prognosis_2.fac",
                                     "Year_OV", "OV", names(m0.coef))],
                     "RiskScore" = m0.val) %>% 
  dplyr::mutate("EventType" = dplyr::case_when(OV == 1 ~ "Dead", OV == 0 ~ "Alive")) %>%
  dplyr::mutate("PrognosisType" = dplyr::case_when(Prognosis_2 == "G" ~ "Good", 
                                                   Prognosis_2 == "B" ~ "Poor")) %>% 
  dplyr::mutate("RiskType" = dplyr::case_when(RiskScore > m0.med_riskscore ~ "High", 
                                              RiskScore < m0.med_riskscore ~ "Low")) %>%
  dplyr::arrange(RiskScore) %>%
  dplyr::mutate("RiskOrder" = seq(1:nrow(survDEG.emc)))
write.csv(m0.dat, "EMC_Risk-score-M0.csv", row.names = FALSE)

m0.dat$RiskType <- factor(m0.dat$RiskType, levels = c("Low", "High"))

m0.surv_risktype <- survfit(Surv(Year_OV, OV) ~ RiskType, data = m0.dat)
surv.risk <- ggsurvplot(m0.surv_risktype, conf.int = FALSE, pval = TRUE, pval.method = TRUE,
                        palette = c("firebrick", "darkslateblue"),
                        size = 2,
                        censor.size = 10,
                        xlab = "Time (Years)",
                        ylab = "Overall survival (Probability)",
                        legend.title = "Risk",
                        legend.labs = c("High", "Low"),
                        ggtheme = theme_bw(), 
                        legend = "bottom",
                        font.x = c(16, "bold"),
                        font.y = c(16, "bold"),
                        font.tickslab = c(14, "plain"))
surv.risk$plot <-  surv.risk$plot + 
  theme(axis.line = element_line(linewidth = 1),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"))

tiff(filename = "EMC_Survival-analysis_Risk.tiff", 
     width = 20, height = 15, units = "cm", res = 300)
surv.risk
dev.off()

timePoints <- c(3, 5, 10)
m0.roc <- timeROC(T = m0.dat$Year_OV, delta = m0.dat$OV, 
                  marker = m0.dat$RiskScore, cause = 1, 
                  times = timePoints, iid = TRUE, weighting = "marginal")
timeYears.1 <- "t=3"
timeYears.2 <- "t=5"
timeYears.3 <- "t=10"
m0.roc_t1 <- data.frame("tp" = m0.roc$TP[, timeYears.1], "fp" = m0.roc$FP[, timeYears.1], 
                        "time" = rep(m0.roc$times[1], length(m0.roc$TP[, timeYears.1])), 
                        "AUC" = rep(m0.roc$AUC[timeYears.1], length(m0.roc$TP[, timeYears.1])))
m0.roc_t2 <- data.frame("tp" = m0.roc$TP[, timeYears.2], "fp" = m0.roc$FP[, timeYears.2], 
                        "time" = rep(m0.roc$times[2], length(m0.roc$TP[, timeYears.2])), 
                        "AUC" = rep(m0.roc$AUC[timeYears.2], length(m0.roc$TP[, timeYears.2])))
m0.roc_t3 <- data.frame("tp" = m0.roc$TP[, timeYears.3], "fp" = m0.roc$FP[, timeYears.3], 
                        "time" = rep(m0.roc$times[3], length(m0.roc$TP[, timeYears.3])), 
                        "AUC" = rep(m0.roc$AUC[timeYears.3], length(m0.roc$TP[, timeYears.3])))
ggplot(data = m0.roc_t1, mapping = aes(x = fp, y = tp)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey80") + 
  geom_line(size = 1) +
  labs(x = "False positive rate", y = "True positive rate", 
       title = paste("AUC at 3 years", unique(m0.roc_t1$AUC), sep = ": ")) +
  theme_bw() 
ggplot(data = m0.roc_t2, mapping = aes(x = fp, y = tp)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey80") + 
  geom_line(size = 1) +
  labs(x = "False positive rate", y = "True positive rate", 
       title = paste("AUC at 5 years", unique(m0.roc_t2$AUC), sep = ": ")) +
  theme_bw() 
ggplot(data = m0.roc_t3, mapping = aes(x = fp, y = tp)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey80") + 
  geom_line(size = 1) +
  labs(x = "False positive rate", y = "True positive rate", 
       title = paste("AUC at 10 years", unique(m0.roc_t3$AUC), sep = ": ")) +
  theme_bw() 

surv.risk <- 
  ggplot(data = m0.dat, mapping = aes(x = RiskOrder, y = RiskScore, color = RiskType)) + 
  #geom_label(aes(y = RiskScore + 1)) +
  geom_hline(yintercept = m0.med_riskscore, linetype = 2) + 
  geom_vline(xintercept = 6.25, linetype = 2) + 
  geom_point(size = 3) + 
  scale_color_manual(values = c("High" = "firebrick", "Low" = "darkslateblue")) +
  labs(y = "Risk score") +
  theme_bw() +
  theme(
    #plot.title = element_text(size = 16, face = "bold"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 16, face = "bold"),
    #axis.line.y = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 14),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    strip.text = element_text(size = 14, color = "white", face = "bold"),
    axis.line = element_line(size = 1)
  )

event.risk <- 
  ggplot(data = m0.dat, mapping = aes(x = RiskOrder, y = Year_OV, color = EventType)) +
  geom_vline(xintercept = 6.25, linetype = 2) + 
  geom_point(size = 3)  + 
  scale_color_manual(values = c("Dead" = "black", "Alive" = "ivory3")) +
  labs(y = "Survival time (Years)") +
  theme_bw() +
  theme(
    #plot.title = element_text(size = 16, face = "bold"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 16, face = "bold"),
    #axis.line.y = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 14),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    strip.text = element_text(size = 14, color = "white", face = "bold"),
    axis.line = element_line(size = 1)
  )

#barplot(1:5, col = colorspace::deutan(c('#f07167','#fed9b7',
 #                                       '#fdfcdc',
  #                                      '#00afb9','#0081a7')))
#barplot(1:5, col = colorspace::protan(c('#f07167','#fed9b7',
 #                                       '#fdfcdc',
  #                                      '#00afb9','#0081a7')))

m0.heatmapPlot <- 
  Heatmap(t(m0.dat[, c(names(m0.coef))]), 
          name = "Median centered GEP",
          col = colorRamp2(c(-4, -2, 0, 2, 4),
                           rev(c('#f07167','#fed9b7',
                                 '#fdfcdc',
                                 '#00afb9','#0081a7'))),
          
          cluster_rows = TRUE,
          clustering_distance_rows = "euclidean",
          clustering_method_rows = "ward.D2",
          cluster_columns = FALSE,
          cluster_column_slices = FALSE,
          clustering_distance_columns = "euclidean",
          clustering_method_columns = "ward.D2",
          show_row_names = TRUE,
          show_column_names = TRUE,
          row_title = "\nSignature genes",
          row_title_gp = gpar(fontsize = 16, fontface = "bold"),
          column_title = NULL,
          #column_title_gp = gpar(fontsize = 12, fontface = "bold"),
          column_split = m0.dat$RiskType,
          show_row_dend = FALSE,
          
          heatmap_legend_param = list(legend_direction = "horizontal",
                                      legend_width = unit(5, "cm"),
                                      grid_height = unit(2, "mm"),
                                      labels_gp = gpar(fontsize = 12), 
                                      title_position = "topcenter", 
                                      title_gp = gpar(fontsize = 12, fontface = "bold")),
          
          top_annotation = HeatmapAnnotation(
            "Risk" = m0.dat$RiskType,
            "Event" = m0.dat$EventType, 
            "Prognosis" = m0.dat$PrognosisType,
            col = list(
              "Risk" = c("High" = "firebrick", "Low" = "darkslateblue"),
              "Event" = c("Dead" = "black", "Alive" = "ivory3"), 
              "Prognosis" = c("Poor" = "#f7a072", "Good" = "#809bce")),
            annotation_name_gp = gpar(size = 14, fontface = "bold"),
            annotation_legend_param = list(
              "Risk" = list(title_gp = gpar(fontsize = 12, fontface = "bold"),
                            grid_width = unit(3, "mm"),
                            legend_direction = "horizontal",
                            labels_gp = gpar(fontsize = 12)),
              "Event" = list(title_gp = gpar(fontsize = 12, fontface = "bold"),
                             grid_width = unit(3, "mm"),
                             legend_direction = "horizontal",
                             labels_gp = gpar(fontsize = 12)),
              "Prognosis" = list(title_gp = gpar(fontsize = 12, fontface = "bold"),
                                 grid_width = unit(3, "mm"),
                                 legend_direction = "horizontal",
                                 labels_gp = gpar(fontsize = 12))
            ),
            gp = gpar(col = "white", lwd = 1)
          ),
          rect_gp = gpar(col = "white", lwd = 1)
  )
draw(m0.heatmapPlot, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")

tiff(filename = "EMC_Risk-score_Survival-event_Heatmap.tiff", 
     width = 15, height = 30, units = "cm", res = 300)
grid.arrange(grid.arrange(surv.risk, NULL, event.risk, NULL, widths = c(2, 0.31),
                          ncol = 2, nrow = 2), 
             grid.grabExpr(draw(m0.heatmapPlot, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")),
             ncol = 1, nrow = 2)
dev.off()
