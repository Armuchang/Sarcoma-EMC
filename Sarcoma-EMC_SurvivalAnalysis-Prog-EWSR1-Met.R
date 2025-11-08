#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### SURVIVAL ANALYSIS FOR 3 PARTS: PROGNOSIS (BAD VS GOOD), TRANSLOCATION (EWSR1-NEG VS EWSR1-POS), METASTASIS STATUS (METASTASIS VS NON-METASTASIS) ####
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(survival)
library(survminer)
library(ggplot2)

#### DO SURVIVAL ANALYSIS FOR EMC ####
# LOAD SURVIVAL DATA OF EMC
survDat.emc <- read.csv("EMC_Translocation-Prognosis-Met_Survival_Updated-Prog.csv")
rownames(survDat.emc) <- survDat.emc$SiName

# PROGNOSIS 
# fit.OV_prog <- survfit(Surv(Year_OV, OV) ~ Prognosis_2.fac, data = survDat.emc)
# surv.prog <- ggsurvplot(fit.OV_prog, conf.int = FALSE, pval = TRUE, pval.method = TRUE,
#                         palette = c("#f7a072", "#809bce"),
#                         size = 2,
#                         censor.size = 10,
#                         xlab = "Time (Years)",
#                         ylab = "Overall survival (Probability)",
#                         legend.title = "Prognosis",
#                         legend.labs = c("Poor", "Good"),
#                         ggtheme = theme_bw(), 
#                         legend = "bottom",
#                         font.x = c(16, "bold"),
#                         font.y = c(16, "bold"),
#                         font.tickslab = c(14, "plain"))
# surv.prog$plot <-  surv.prog$plot + 
#   theme(axis.line = element_line(linewidth = 1),
#         legend.text = element_text(size = 14),
#         legend.title = element_text(size = 14, face = "bold"))

# tiff(filename = "EMC_Survival-analysis_Prognosis.tiff", 
#      width = 20, height = 15, units = "cm", res = 300)
# surv.prog
# dev.off()

fit.OV_fish <- survfit(Surv(Year_OV, OV) ~ FISH.fac, data = survDat.emc)
surv.fish <- ggsurvplot(fit.OV_fish, conf.int = FALSE, pval = TRUE, pval.method = TRUE,
                        palette = c("black", "ivory3"),
                        size = 2,
                        censor.size = 10,
                        xlab = "Time (Years)",
                        ylab = "Overall survival (Probability)",
                        legend.title = "Traslocation",
                        legend.labs = c("EWSR1-neg", "EWSR1-pos"),
                        ggtheme = theme_bw(), 
                        legend = "bottom",
                        font.x = c(16, "bold"),
                        font.y = c(16, "bold"),
                        font.tickslab = c(14, "plain"))
surv.fish$plot <-  surv.fish$plot + 
  theme(axis.line = element_line(linewidth = 1),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"))
tiff(filename = "EMC_Survival-analysis_EWSR1.tiff", 
     width = 20, height = 15, units = "cm", res = 300)
surv.fish
dev.off()

fit.OV_met <- survfit(Surv(Year_OV, OV) ~ Metastasis.fac, data = survDat.emc)
surv.met <- ggsurvplot(fit.OV_met, conf.int = FALSE, pval = TRUE, pval.method = TRUE,
                        palette = c("ivory3", "black"),
                        size = 2,
                        censor.size = 10,
                        xlab = "Time (Years)",
                        ylab = "Overall survival (Probability)",
                        legend.title = "Metastasis status",
                        legend.labs = c("Non-metastasis", "Metastasis"),
                        ggtheme = theme_bw(), 
                        legend = "bottom",
                        font.x = c(16, "bold"),
                        font.y = c(16, "bold"),
                        font.tickslab = c(14, "plain"))
surv.met$plot <-  surv.met$plot + 
  theme(axis.line = element_line(linewidth = 1),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"))
tiff(filename = "EMC_Survival-analysis_Metastasis.tiff", 
     width = 20, height = 15, units = "cm", res = 300)
surv.met
dev.off()
