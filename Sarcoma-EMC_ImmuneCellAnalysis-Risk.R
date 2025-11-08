#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### IMMUNE CELL INFILTRATIONN ANALYSIS STRATIFIED BY RISK TYPE (HIGH VS LOW) ####
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(DGEobj)
library(DGEobj.utils)

library(dplyr)
library(magrittr)
library(ComplexHeatmap)
library(circlize)
library(tibble)
library(ggpubr)
library(reshape2)
library(ggrepel)

#### GENE EXPRESSION DATA SET PREPARATION ####
# LOAD GENE EXPRESSION DATA SET OF EMC
geneExp.emc <- 
  read.csv("EMC_Gene-expression_Raw-count_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names]_Method 2.csv", 
           header = TRUE, check.names = FALSE, row.names = 1)

geneExp.emc.tpm <- convertCounts(countsMatrix = as.matrix(geneExp.emc),
                                 unit = "TPM", 
                                 geneLength = rowMeans(geneExp.emc),
                                 log = FALSE,
                                 normalize = "upperquartile", 
                                 prior.count = NULL)

write.csv(geneExp.emc.tpm, 
          "EMC_Gene-expression_TPM_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names]_Method 2.csv")

#### SURVIVAL AND CLINICAL DATA PREPARATION ####
# LOAD SURVIVAL DATA SET OF EMC
survDat.emc <- read.csv("EMC_Risk-score-M0.csv", header = TRUE, check.names = FALSE)
rownames(survDat.emc) <- survDat.emc$Name
# LOAD CLINICAL DATA SET OF EMC
clinical.emc <- 
  read.csv("EMC_Clinical-data_Updated 3.csv", header = TRUE, check.names = FALSE) %>% 
  dplyr::mutate("Location.part" = dplyr::case_when(
    Location %in% c("Buttock", "Chest wall", "Groin") ~ "Buttock & Trunk", 
    Location %in% c("Forearm", "Hand") ~ "Upper extremity", 
    Location %in% c("Thigh") ~ "Thigh", 
    .default = "Leg & Foot"), 
    .after = "Location") %>%
  dplyr::filter(!is.na(Prognosis))
write.csv(clinical.emc, "EMC_Clinical-data_Updated-Prognosis.csv", row.names = FALSE)

# PREPARE FEATURES OF CLINICAL DATA
feature.emc <- data.frame("Name" = clinical.emc$Name, "SiName" = clinical.emc$SiName,
                          "Sex" = clinical.emc$Sex,
                          "Age" = clinical.emc$Age,
                          "Ethnic" = factor(clinical.emc$Ethnic,
                                            label = c("Asian", "Caucasian")), 
                          "Cellularity" = factor(clinical.emc$Cellularity, 
                                                 levels = c("Classical", "HG-solid-cellular",
                                                            "HG-spindle")), 
                          "Location" = factor(clinical.emc$Location.part, 
                                              levels = c("Buttock & Trunk", 
                                                         "Thigh", "Upper extremity", 
                                                         "Leg & Foot")),  
                          "Size" = clinical.emc$`Size (cm)`,
                          "Prognosis" = clinical.emc$Prognosis, 
                          "Metastasis" = factor(clinical.emc$Metastasis, 
                                                levels = c("No_Met", "Met"), 
                                                labels = c("No Metastasis", "Metastasis")), 
                          "FISH" = factor(clinical.emc$FISH, 
                                          levels = c("EWSR1neg", "EWSR1pos"), 
                                          labels = c("EWSR1-", "EWSR1+")), 
                          "Margins" = clinical.emc$Margin,
                          "Name_check" = clinical.emc$SiName, 
                          "Block" = factor(clinical.emc$Block_age))
rownames(feature.emc) <- feature.emc$Name

median(feature.emc$Age)
range(feature.emc$Age)
table(feature.emc$Sex)
table(feature.emc$Location)
length(which(feature.emc$Size < 5))
length(which(feature.emc$Size > 5 & feature.emc$Size < 10))
length(which(feature.emc$Size > 10))
table(feature.emc$Cellularity)
table(feature.emc$FISH)
table(feature.emc$Margins)
table(feature.emc$Prognosis)

feature.emc <- feature.emc[rownames(survDat.emc), ]
# COMBINE FEATURES OF CLINICAL DATA AND SURVIVAL DATA
feature.emc <- cbind(feature.emc, survDat.emc)



#### IMMUNE CELL INFLITRATION ####
# TIMER WEBSITE: http://timer.comp-genomics.org/timer/
immEst.emc <- read.csv("EMC_ICI-TPM-data_Timer.csv", check.names = FALSE, row.names = 1)
rownames(immEst.emc) <- c("B cell", "T cell CD4+", "T cell CD8+", 
                          "Neutrophil", "Macrophage", "mDC")
immEst.emc <- scale(t(immEst.emc[, rownames(feature.emc)]))

altWilcox.name <- c("two.sided", "less", "greater")
statTest.alt <- data.frame()
statTest.wcx <- data.frame()
for (immCell in colnames(immEst.emc)) {
  for (alt in altWilcox.name) {
    dat.comp <- data.frame("cell" = immEst.emc[, immCell], 
                           "risk" = feature.emc$RiskType)
    statTest.df <- data.frame("immCell" = immCell, 
                              compare_means(cell ~ risk, dat.comp, 
                                            method = "wilcox.test", 
                                            alternative = alt, exact = TRUE), 
                              "alt" = alt)
    #print(alt)
    statTest.alt <- rbind(statTest.alt, statTest.df)
  }
  pos.alt <- which(statTest.alt$p.adj == min(statTest.alt$p.adj))
  statTest.wcx <- rbind(statTest.wcx, statTest.alt[pos.alt, ])
  statTest.alt <- data.frame()
}

#Heatmap(t(immEst.emc), 
 #       column_split = feature.emc$RiskType)

#### BOXPLOT WITH SIGNIFICANT VALUE FOR ALL IMMUNE CELLS ####
immEst.emc_melt <- reshape2::melt(immEst.emc) 
colnames(immEst.emc_melt) <- c("Samp", "Cell", "Val")
immEst.emc_plot <- immEst.emc_melt %>%
  dplyr::mutate(RiskType = rep(feature.emc$RiskType, ncol(immEst.emc)))

statTest.wcx_plot <- statTest.wcx %>% 
  dplyr::select(immCell, p.format, p.signif) %>%
  dplyr::mutate(Cell = factor(colnames(immEst.emc), 
                              levels = colnames(immEst.emc))) %>%
  dplyr::mutate(RiskType = 1.5) %>% 
  dplyr::mutate(Val = -2.75) %>% 
  dplyr::mutate(p.format_char = paste("p-val =", p.format, sep = " "))

risk.col <- c("firebrick", "darkslateblue")

immFeat.Boxplot <- 
  ggplot(data = NULL) + 
  geom_boxplot(data = immEst.emc_plot, aes(x = RiskType, y = Val, fill = RiskType), 
               size = 1, alpha = 0.9, width = 0.25) +
  #geom_dotplot(binaxis = 'y', stackdir = 'center', dotsize = 1) +
  scale_fill_manual(labels = c("High-risk (N = 6)", "Low-risk (N = 6)"), 
                    values = c("firebrick", "darkslateblue")) +
  #stat_compare_means(method = "wilcox.test", 
  #                  method.args = list(alternative = "less", exact = TRUE),
  #                 label.y = 3.5, size = 4, 
  #                aes(label = paste0("p = ", ..p.format..))) +
  facet_wrap(~Cell, nrow = 1) +
  geom_label(data = statTest.wcx_plot, aes(x = RiskType, y = Val, label = p.format_char), 
             color = "white", fill = "gray8", alpha = 0.7, size = 5) + 
  #gghighlight(PASS == TRUE) +
  #scale_x_discrete(breaks = c("EWSR1-", "EWSR1+")) +
  labs(y = "Scaled ICI",
       #x = "Risk type",
       #title = unique(infilMCP.emc_plot$Cell),
       fill = "Risk type") +
  ylim(-3, 3) +
  theme_bw() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 16, face = "bold"),
        title = element_text(size = 16, face = "bold"),
        axis.text.y = element_text(size = 14),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), 
        strip.background = element_rect(fill = "gray40"),
        strip.text = element_text(size = 14, color = "white", face = "bold"),
        legend.position = "bottom",
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"),
        #legend.background = element_rect(fill = "white", linetype = "solid", 
        #                                color = "black"),
        axis.line = element_line(size = 1))
tiff(filename = "EMC_ICI_TIMER_RiskType.tiff", 
     width = 25, height = 15, units = "cm", res = 300)
plot(immFeat.Boxplot)
dev.off()
