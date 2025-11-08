#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### GENE EXPRESSION DATA PREPARATION ####
## PRE-FILTERED GENES WITH LOW EXPRESSION, ZERO EXPRESSION FOR ALL EMC SAMPLES, AND DUPLICATED GENE NAMES
## NORMALIZED GENE EXPRSSION VALUES USING UPPER QUANTILE NORMALIZATION
## PLOT PCA AND UNSUPERVISED CLUSTERING TO INVESTIGATE BATCH EFFECT AMONG SAMPLES
## REMOVE BATCH EFFECT USING COMBAT ALGORITHM
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(magrittr)
library(tibble)
library(edgeR)
library(factoextra)
library(sva)
library(stringr)

library(ggplot2)
library(ggforce)
library(ggrepel)
library(gridExtra)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(colorspace)

#### CLINICAL DATA PREPARATION ####
# LOAD CLINICAL DATA SET OF EMC
clinical.emc <- 
  read.csv("EMC_Clinical-data_Updated 2.csv", header = TRUE, check.names = FALSE)
# MAKE Block_age TO BE FACTOR
clinical.emc$Block_age <- factor(clinical.emc$Block_age)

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
geneEXP.emc_dup <- geneExp.emc[which(geneExp.emc$HUGOsymbols %in% sym.dup), ]
geneEXP.emc_nodup <- geneExp.emc[-which(geneExp.emc$HUGOsymbols %in% sym.dup), ]

# CHECK IMMUNE RELATED GENES IN THE DATA SET WITH NO DUPLICATED GENES
geneEXP.emc_nodup$HUGOsymbols[which(geneEXP.emc_nodup$HUGOsymbols %in% c("PDCD1", "CD274", "PDCD1LG2", "CTLA4", "HAVCR2", "LAG3"))]

# CHANGE ROW NAMES OF THE GENE EXPRESSION DATA SET
rownames(geneEXP.emc_nodup) <- geneEXP.emc_nodup$HUGOsymbols
geneEXP.emc_nodup <- geneEXP.emc_nodup[, -1]
boxplot(log2(geneEXP.emc_nodup + .25), main = "After removing genes with duplicated")

# CREATE AND SAVE GENE EXPRESSION DATA WITH NEW BLOCK AGE SAMPLES
geneExp.emc_New <- geneEXP.emc_nodup[, which(clinical.emc$Block_age == "New")]
boxplot(log2(geneExp.emc_New + .25), main = "New samples")
write.csv(geneExp.emc_New, "EMC_Gene-expression_Raw-count_New-tissue-IncludeOutlier [Mapped names].csv")

# 2. REMOVE GENES WITH NO EXPRESSION FOR ALL SAMPLES
geneExp.emc_rm <- geneEXP.emc_nodup[-which(apply(geneEXP.emc_nodup, 1, sum) == 0), ]
boxplot(log2(geneExp.emc_rm + .25), main = "After removing genes with zero expression")

# 3. FILTER SOME GENES WITH LOW EXPRESSION
geneExp.emc_fil <- gene.prefilter(geneExp.emc_rm, method = "quantile.count")
boxplot(log2(geneExp.emc_fil + .25), main = "After removing genes with low expression")
#write.csv(geneExp.emc.fil, "~/R_Sisyspharm/data/AjMod/EMC_Rawcount-Prefilter_Clinical-data.csv")

#### DATA NORMALIZATION: UPPER QUARTILE ####
# COUNT NORMALIZATION BY USING UPPER QUARTILE (edgeR LIBRARY) ==> CALCULATE SCALING FACTORS
geneExp.emc_uq.fac <- calcNormFactors(geneExp.emc_fil, method = "upperquartile")
# 
geneExp.emc_uq <- as.data.frame(mapply('/', geneExp.emc_fil, geneExp.emc_uq.fac))
rownames(geneExp.emc_uq) <- rownames(geneExp.emc_fil)
geneExp.emc_uq.log <- log2(geneExp.emc_uq + .25)
boxplot(geneExp.emc_uq.log, main = "After normalization")

#### BATCH EFFECT CORRECTION ####
#geneExp.emc_combat <- ComBat(geneExp.emc_uq.log, batch = clinical.emc$Block_age, 
 #                            mod = NULL, par.prior = F, prior.plots = F)
#write.csv(geneExp.emc_combat, "EMC_Gene-expression_Combat-count [Mapped names].csv")

geneExp.emc_combat <- read.csv("EMC_Gene-expression_Combat-count [Mapped names].csv", 
                               check.names = FALSE, row.names = 1)
boxplot(geneExp.emc_combat, main = "After batch effect removal")
# REMOVE SAMPLE(S) WITH OUTLIER EXPRESSION (SO THE SAVED FILES WILL BE NAMED AS ExcludeOutlier)
clinical.emc <- clinical.emc[-which(clinical.emc$Name == "28KP"), ]
rownames(clinical.emc) <- seq(1:nrow(clinical.emc))

# SELECT GENE EXPRESSION FOLOWING EMC SAMPLES
geneExp.emc_uq.log <- geneExp.emc_uq.log %>% 
  dplyr::select(clinical.emc$Name)
geneExp.emc_combat <- geneExp.emc_combat %>% 
  dplyr::select(clinical.emc$Name)

#### COMPARISON BETWEEN 2 CONDITIONS: "BEFORE" VS "AFTER" BATCH EFFECT CORRECTION ####
col.blockage <- c("#2a9d8f", "#e76f51")
#### [BEFORE BATCH CORRECTION] ####
# [BEFORE BATCH CORRECTION] PCA 
pca.emc_bf.bc <- cbind(clinical.emc, prcomp(t((geneExp.emc_uq.log)))$x)
eigen.emc_bf.bc <- get_eigenvalue(prcomp(t((geneExp.emc_uq.log))))
pca.emc_bf.bc$Block_age <- factor(pca.emc_bf.bc$Block_age)

# [BEFORE BATCH CORRECTION] PLOT SAMPLE DENSITY REGARDING BLOCK_AGE OF SAMPLES ON A PCA PLANE
blankPlot <- ggplot() + 
  geom_blank(aes(1, 1))+
  theme_classic() +
  theme(plot.background = element_blank(), panel.border = element_blank(),
        axis.title = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.line = element_blank())
scatter.nocombat <- 
  ggplot(data = pca.emc_bf.bc, aes(x = PC1, y = PC2, fill = Block_age, label = SiName)) +
  geom_point(aes(x = 75.09221, y = -78.12089), size = 24, shape = 21, stroke = 1,
              fill = "white", color = col.blockage[1]) +
  geom_point(size = 3, shape = 21) +
  scale_fill_manual(values = col.blockage) +
  labs(x = paste("PC1", 
                 round(eigen.emc_bf.bc$variance.percent[1], digits = 2), "%", sep = " "),
       y = paste("PC2", 
                 round(eigen.emc_bf.bc$variance.percent[2], digits = 2), "%", sep = " "), 
       fill = "Tissue block") +
  geom_text_repel(max.overlaps = 30, min.segment.length = 0, 
                  seed = 42, box.padding = 0.5, nudge_x = .15, nudge_y = 1,
                  show.legend = FALSE)+ 
  theme_classic() + 
  theme(axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.text = element_text(size = 14),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"),
        legend.position = c(0.05, 0.05),
        #legend.position = "none",
        panel.background = element_rect(fill = "white"),
        legend.justification = c(0.05, 0.05),
        legend.background = element_rect(fill = "white", linetype = "solid", color = "black"),
        axis.line = element_line(size = 1))
dens.x.nocombat <- 
  ggplot(data = pca.emc_bf.bc, aes(x = PC1, fill = Block_age)) + 
  geom_density(alpha = 0.5, size = 0.3) + 
  scale_fill_manual(values = col.blockage) + 
  labs(x = "", y = "Density") +
  theme_classic() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 16),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14, color = "white"),
        axis.ticks.y = element_blank(),
        axis.line.y = element_line(size = 1, color = "white"),
        legend.position = "none",
        axis.line.x = element_line(size = 1))
dens.y.nocombat <- 
  ggplot(data = pca.emc_bf.bc, aes(y = PC2, fill = Block_age)) + 
  geom_density(alpha = 0.5, size = 0.3) + 
  scale_fill_manual(values = col.blockage) + 
  labs(y = "", x = "Density") +
  theme_classic() +
  theme(axis.title.x = element_text(size = 16),
        axis.title.y = element_blank(),
        axis.text.y = element_text(size = 14),
        axis.text.x = element_text(size = 14, color = "white"),
        axis.ticks.x = element_blank(),
        axis.line.x = element_line(size = 1, color = "white"),
        legend.position = "none",
        axis.line.y = element_line(size = 1))
tiff(filename = "EMC_GeneExp-NoCombat-IncludeOutlier_PCA-Density_2.tiff", 
     width = 20, height = 15, units = "cm", res = 300)
grid.arrange(dens.x.nocombat, blankPlot, scatter.nocombat, dens.y.nocombat, 
             ncol=2, nrow=2, widths=c(4, 1.4), heights=c(1.4, 4))
dev.off()

# [BEFORE BATCH CORRECTION] CLUSTERING ANALYSIS
colnames(geneExp.emc_uq.log) <- pca.emc_bf.bc$SiName
hm.nocombat <- 
  Heatmap(t(scale(t(geneExp.emc_uq.log))), 
          name = "Normalized gene expression", 
          col = colorRamp2(breaks = c(-2, -1, 0, 1, 2), 
                           colors = rev(brewer.pal(n = 5, name = "RdBu"))),
          cluster_rows = TRUE,
          #clustering_distance_rows = "manhattan",
          clustering_method_rows = "ward.D2",
          cluster_columns = TRUE,
          cluster_column_slices = TRUE,
          #clustering_distance_columns = "manhattan",
          clustering_method_columns = "ward.D2",
          show_row_names = FALSE,
          show_column_names = TRUE,
          heatmap_legend_param = list(title_position = "topcenter", 
                                      legend_direction = "horizontal",
                                      legend_width = unit(5, "cm"),
                                      grid_height = unit(2, "mm"),
                                      labels_gp = gpar(fontsize = 12)),
          top_annotation = HeatmapAnnotation(
            "Tissue block" = clinical.emc$Block_age,
            col = list("Tissue block" = c("New" = col.blockage[1], 
                                          "Old" = col.blockage[2])),
            simple_anno_size = unit(4, "mm"),
            annotation_name_gp = gpar(fontface = "bold", fontsize = 11),
            na_col = "white"
          )
  )
tiff(filename = "EMC_GeneExp-NoCombat-IncludeOutlier_HC_2.tiff", width = 20, 
     height = 15, units = "cm", res = 300)
draw(hm.nocombat, heatmap_legend_side = "bottom")
dev.off()

#### [AFTER BATCH CORRECTION] ####
# [AFTER BATCH CORRECTION] PCA
pca.emc_af.bc <- cbind(clinical.emc, prcomp(t((geneExp.emc_combat)))$x)
eigen.emc_af.bc <- get_eigenvalue(prcomp(t((geneExp.emc_combat))))

# [AFTER BATCH CORRECTION] PLOT SAMPLE DENSITY REGARDING BLOCK_AGE OF SAMPLES ON A PCA PLANE
blankPlot <- ggplot() + 
  geom_blank(aes(1, 1))+
  theme_classic() +
  theme(plot.background = element_blank(), panel.border = element_blank(),
        axis.title = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.line = element_blank())
scatter.combat <- 
  ggplot(data = pca.emc_af.bc, aes(x = PC1, y = PC2, fill = Block_age, label = SiName)) +
  geom_point(aes(x = 378.7992, y = -117.1126), size = 24, shape = 21, stroke = 1,
             fill = "white", color = col.blockage[1]) +
  geom_point(size = 3, shape = 21) +
  scale_fill_manual(values = col.blockage) +
  labs(x = paste("PC1", 
                 round(eigen.emc_af.bc$variance.percent[1], digits = 2), "%", sep = " "),
       y = paste("PC2", 
                 round(eigen.emc_af.bc$variance.percent[2], digits = 2), "%", sep = " "), 
       fill = "Tissue block") +
  geom_text_repel(max.overlaps = 30, min.segment.length = 0, 
                  seed = 42, box.padding = 0.5, nudge_x = .15, nudge_y = 1,
                  show.legend = FALSE)+ 
  xlim(-200, 450) + 
  ylim(-150, 150) +
  theme_classic() + 
  theme(axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.text = element_text(size = 14),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"),
        legend.position = c(1, 1),
        #legend.position = "none",
        panel.background = element_rect(fill = "white"),
        legend.justification = c(1, 1),
        #legend.direction = "horizontal",
        legend.background = element_rect(fill = "white", linetype = "solid", color = "black"),
        axis.line = element_line(size = 1))
dens.x.combat <- 
  ggplot(data = pca.emc_af.bc, aes(x = PC1, fill = Block_age)) + 
  geom_density(alpha = 0.5, size = 0.3) + 
  scale_fill_manual(values = col.blockage) + 
  labs(x = "", y = "Density") +
  xlim(-200, 450) + 
  theme_classic() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 16),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14, color = "white"),
        axis.ticks.y = element_blank(),
        axis.line.y = element_line(size = 1, color = "white"),
        legend.position = "none",
        axis.line.x = element_line(size = 1))
dens.y.combat <- 
  ggplot(data = pca.emc_af.bc, aes(y = PC2, fill = Block_age)) + 
  geom_density(alpha = 0.5, size = 0.3) + 
  scale_fill_manual(values = col.blockage) + 
  labs(y = "", x = "Density") +
  ylim(-150, 150) +
  theme_classic() +
  theme(axis.title.x = element_text(size = 16),
        axis.title.y = element_blank(),
        axis.text.y = element_text(size = 14),
        axis.text.x = element_text(size = 14, color = "white"),
        axis.ticks.x = element_blank(),
        axis.line.x = element_line(size = 1, color = "white"),
        legend.position = "none",
        axis.line.y = element_line(size = 1))
tiff(filename = "EMC_GeneExp-Combat-IncludeOutlier_PCA-Density_2.tiff", 
     width = 20, height = 15, units = "cm", res = 300)
grid.arrange(dens.x.combat, blankPlot, scatter.combat, dens.y.combat, 
             ncol=2, nrow=2, widths=c(4, 1.4), heights=c(1.4, 4))
dev.off()

# [AFTER BATCH CORRECTION] CLUSTERING ANALYSIS
colnames(geneExp.emc_combat) <- pca.emc_af.bc$SiName
hm.combat <- 
  Heatmap(t(scale(t(geneExp.emc_combat))), 
          name = "Normalized gene expression", 
          col = colorRamp2(breaks = c(-2, -1, 0, 1, 2), 
                           colors = rev(brewer.pal(n = 5, name = "RdBu"))),
          cluster_rows = TRUE,
          #clustering_distance_rows = "manhattan",
          clustering_method_rows = "ward.D2",
          cluster_columns = TRUE,
          cluster_column_slices = TRUE,
          #clustering_distance_columns = "manhattan",
          clustering_method_columns = "ward.D2",
          show_row_names = FALSE,
          show_column_names = TRUE,
          heatmap_legend_param = list(title_position = "topcenter", 
                                      legend_direction = "horizontal",
                                      legend_width = unit(5, "cm"),
                                      grid_height = unit(2, "mm"),
                                      labels_gp = gpar(fontsize = 12)),
          top_annotation = HeatmapAnnotation(
            "Tissue block" = clinical.emc$Block_age,
            col = list("Tissue block" = c("New" = col.blockage[1], 
                                          "Old" = col.blockage[2])),
            simple_anno_size = unit(4, "mm"),
            annotation_name_gp = gpar(fontface = "bold", fontsize = 11),
            na_col = "white"
          )
  )
tiff(filename = "EMC_GeneExp-Combat-IncludeOutlier_HC_2.tiff", width = 20, 
     height = 15, units = "cm", res = 300)
draw(hm.combat, heatmap_legend_side = "bottom")
dev.off()
