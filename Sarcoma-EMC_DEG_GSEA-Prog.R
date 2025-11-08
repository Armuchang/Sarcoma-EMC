#### EMC ANALYSIS (SARCOMA PROJECT) ####
#### 1. DIFFERENTAL GENE EXPRESSION ANALYSIS BASED ON PROGNOSTIC INFORMATION (BAD VS GOOD) ####
#### 2. GENE SET ENRICHMENT ANALYSIS FROM THE DEG ANALYSIS ####
## AUTHOR: JANTAPPAPA CHANTHERCROB, M.E.

#### CALL INVOLVING LIBRARIES ####
library(dplyr)
library(magrittr)
library(tibble)
library(edgeR)
library(ggplot2)
library(ggrepel)

library(fgsea)
library(msigdbr)
library(org.Hs.eg.db)

library(ComplexHeatmap)
library(circlize)

#### PROGNOSTIC DATA PREPARATION ####
# LOAD SURVIVAL DATA OF EMC
survDat.emc <- read.csv("EMC_Translocation-Prognosis-Met_Survival_Updated-Prog.csv")
rownames(survDat.emc) <- survDat.emc$SiName

#### CLINICAL DATA PREPARATION ####
# LOAD CLINICAL DATA SET OF EMC
clinical.emc <- 
  read.csv("EMC_Clinical-data_Updated-Combined.csv", 
           header = TRUE, check.names = FALSE)
rownames(clinical.emc) <- clinical.emc$SiName
clinical.emc_1 <- clinical.emc[rownames(survDat.emc), ] %>% 
  dplyr::select("Name", "SiName", "Sex", "Age", "Ethnic", "Location", 
                "Size (cm)", "Cellularity", "Margin", "Metastasis") %>% 
  dplyr::mutate("Prognosis" = survDat.emc$Prognosis_2) %>% 
  dplyr::mutate("FISH" = survDat.emc$FISH)

#### GENE EXPRESSION DATA SET PREPARATION ####
# LOG2 COUNTS PER MILLION WITH BATCH EFFECT REMOVALS
cpmExp.emc <- read.csv(
  "EMC_Gene-expression_Log2CPM-Combat_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names].csv", 
  header = TRUE, check.names = FALSE, row.names = 1)
#cpmExp.emc <- read.csv(
 # "EMC_Gene-expression_Med-centered-Log2CPM-Combat_Pre-processing_Combined-tissue_ExcludeOutlier [Mapped names].csv", 
  #header = TRUE, check.names = FALSE, row.names = 1)
cpmExp.emc <- cpmExp.emc[, clinical.emc_1$Name]
colnames(cpmExp.emc) <- clinical.emc_1$SiName

#cpmExp.emc_anti <- exp(cpmExp.emc)

#### DEG ####
# DESIGN MODEL MATRIX WITH 2 TYPES (1 FACTOR WITH 2 PARAMETERS)
param <- factor(clinical.emc_1$Prognosis)
model <- model.matrix(~0 + param)
plotMDS(cpmExp.emc, col = as.numeric(clinical.emc_1$Prognosis))

#y <- voom(cpmExp.emc_anti, model, plot = TRUE)

# FITTING LINEAR MODEL IN LIMMA
# fit <- lmFit(y, model)
fit <- lmFit(cpmExp.emc, model)
head(coef(fit))

# COMPARISON BETWEEN BAD AND GOOD PROGNOSIS
# REF: https://diytranscriptomics.com/project/lecture-08
# REF: https://ucdavis-bioinformatics-training.github.io/2018-June-RNA-Seq-Workshop/thursday/DE.html
# ****** THIS TIME, I DID NOT USE VOOM TO WEIGHT BUT THE RESULTS NOT DIFFERENT MUCH. USE ONLY LIMMA NOT VOOM
# GENE EXPRESSED VALUES OF BOTH paramB AND paramG ARE LOG2 FORM
# LOG(A/B) = LOG(A) - LOG(B)
# paramB - paramG = LOG2(NOTLOG2 paramB / NOT LOG2 paramG) = BAD PROG VS GOOD PROG
contr <- makeContrasts(paramB - paramG, levels = colnames(coef(fit)))
# ESTIMATE CONSTRAST FOR GENE
tmp <- contrasts.fit(fit, contr)
# EMPIRICAL BAYES SMOOTHING FOR STANDARD ERRORS
ebay <- eBayes(tmp)
# COLLECT DGE RESULTS SORTED BY P-VALUE
top.table <- topTable(ebay, sort.by = "P", n = Inf)
head(top.table, 20)

#### VIZ: DIFFERENTAIL GENE EXPRESSION ANALYSIS ####
## Volcano plot
# Define criteria of up and down expression and their gene names
top.table <- top.table %>%
  dplyr::mutate(
    Regulation = dplyr::case_when(
      logFC > 1 & P.Value < 0.05 ~ "Up",
      logFC < -1 & P.Value < 0.05 ~ "Down"
    ),
    Gene_reg = dplyr::case_when(
      Regulation == "Up" ~ rownames(top.table),
      Regulation == "Down" ~ rownames(top.table)
    )
  )

top <- top.table[-which(is.na(top.table$Gene_reg)), ] 
top.down <- top[which(top$Regulation == "Down"), ]
top.down <- top.down[order(abs(top.down$logFC), decreasing = TRUE), ]
top.up <- top[which(top$Regulation == "Up"), ]
top.up <- top.up[order(top.up$logFC, decreasing = TRUE), ]

top.table <- top.table %>%
  dplyr::mutate(
    Gene_top = dplyr::case_when(
      rownames(top.table) %in% rownames(top.up)[1:10] ~ rownames(top.table),
      rownames(top.table) %in% rownames(top.down)[1:10] ~ rownames(top.table)
    )
  )

# Define NA value to No sig
top.table$Regulation[which(is.na(top.table$Regulation))] <-  "No sig."
#write.csv(top.table, file = "EMC_DEG-Prognosis_Med.csv")

# Plot volcano figure
tiff(filename = "EMC_DEG_Volcano_Prognosis.tiff", 
    width = 20, height = 15, units = "cm", res = 300)
ggplot(data = top.table, aes(x = logFC, y = -log10(P.Value), 
                             col = Regulation, label = Gene_top, alpha = Regulation)) +
  annotate("rect", xmin = -10, xmax = -1, ymin = -log10(0.05), ymax = Inf, 
           fill = "#809bce", alpha = 0.2) +
  annotate("rect", xmin = 1, xmax = 10, ymin = -log10(0.05), ymax = Inf, 
           fill = "#f7a072", alpha = 0.2) +
  annotate("text", x = -5, y = 6, label = "Up-regulated in Good", size = 5) + 
  annotate("text", x = 5, y = 6, label = "Up-regulated in Poor", size = 5) + 
  geom_vline(xintercept = c(-1, 1), col = "black", linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), col = "black", linetype = "dashed") +
  geom_point(size = 3) +
  labs(x = "Log2 fold chage", y = "-Log10(P-value)", 
       title = "Prognosis: Poor VS Good", 
       fill = "") +
  scale_color_manual(values = c("#809bce", "gray", "#f7a072")) +
  scale_alpha_manual(values = c(0.5, 0.1, 0.5)) +
  geom_text_repel(show.legend = FALSE, max.overlaps = 50, size = 4, alpha = 1) +
  xlim(-10, 10) +
  theme_classic() +
  theme(plot.title = element_text(size = 16, face = "bold"),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.line.y = element_blank(),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 14, color = "white", face = "bold"),
        axis.line = element_line(size = 1)) 
dev.off()

#### EXPRESSION PLOT OF DIFFERENTLY EXPRESSED GENES ####
top.table <- read.csv("EMC_DEG-Prognosis.csv", header = TRUE, 
                       check.names = FALSE, row.names = 1)
regExp.emc <- cpmExp.emc[rownames(top.table)[
  which(top.table$Regulation != "No sig.")], ]

heatmapPlot <- 
  Heatmap(t(scale(t(regExp.emc))),
          name = "Scaled gene expression value",
          col = colorRamp2(c(-2, -1, 0, 1, 2),
                           rev(c('#b2182b','#f4a582',
                                 '#f7f7f7',
                                 '#92c5de','#2166ac'))),
          cluster_rows = TRUE,
          clustering_distance_rows = "euclidean",
          clustering_method_rows = "ward.D2",
          cluster_columns = TRUE,
          cluster_column_slices = FALSE,
          clustering_distance_columns = "euclidean",
          clustering_method_columns = "ward.D2",
          show_row_names = FALSE,
          show_column_names = TRUE,
          #row_title = "Gene",
          row_title_gp = gpar(fontsize = 12, fontface = "bold"),
          #column_title = "EMC samples",
          column_title_gp = gpar(fontsize = 12, fontface = "bold"),
          row_split = 7,
          column_split = clinical.emc_1$Prognosis,
          heatmap_legend_param = list(legend_direction = "horizontal",
                                      legend_width = unit(5, "cm"),
                                      grid_height = unit(2, "mm"),
                                      labels_gp = gpar(fontsize = 12), 
                                       title_position = "topcenter")
          )
#tiff(filename = "EMC_DEG_HM_Translocation_Preprocess_3.tiff", 
#    width = 15, height = 20, units = "cm", res = 300)
draw(heatmapPlot, heatmap_legend_side = "bottom")
#dev.off()

heatmapOrder <- row_order(heatmapPlot)
heatmapOrder.C1 <- as.data.frame(rownames(regExp.emc)[heatmapOrder[[1]]])
write.csv(heatmapOrder.C1, "EMC_C1-Prognosis_Med.csv", quote = FALSE, row.names = FALSE)
heatmapOrder.C7 <- as.data.frame(rownames(regExp.emc)[heatmapOrder[[7]]])
write.csv(heatmapOrder.C7, "EMC_C7-Prognosis_Med.csv", quote = FALSE, row.names = FALSE)

#### GENE SET ENRICHMENT ANALYSIS ####
# SET SEEED
set.seed(123)
# READ HALLMARK DATA SET FOR MSIGDB
Hallmark.dat <- as.data.frame(msigdbr(species = "Homo sapiens", 
                                       category = "H"))
write.csv(Hallmark.dat, "Hallmark-gene-set_Table.csv", row.names = FALSE)

# MAP GENE SYMBOL AS GENE SET
Hallmark.dat <- Hallmark.dat %>%
  dplyr::select(gs_name, gene_symbol) %>%
  dplyr::group_by(gs_name) %>%
  dplyr::summarise(all.genes = list(gene_symbol)) %>%
  deframe()

# RANK LOG2 FOLD CHANGE VALUES (DECREASING == TRUE)
FC.dat <- top.table$logFC[order(top.table$logFC, decreasing = TRUE)]
names(FC.dat) <- rownames(top.table)[order(top.table$logFC, decreasing = TRUE)]
#FC.dat <- FC.dat[-c(which(is.na(FC.dat)))]

# RUN GENE SET ENRICHMENT ANALYSIS
GSEA.res <- fgseaSimple(pathways = Hallmark.dat, 
                        stats = FC.dat, 
                        scoreType = "std", 
                        #maxSize = 500,
                        nperm = 10000)
GSEA.res <- GSEA.res[order(GSEA.res$pval), ]

GSEA.res <- GSEA.res %>%
  dplyr::mutate(desc = gsub("HALLMARK_","", pathway),
                desc = gsub("_"," ", desc))
#saveRDS(GSEA.res, file = "EMC_GSEA-Translocation_New-tissue-Pre-processing_ExcludeOutlier_2.rds")
write.csv(GSEA.res[, -c("leadingEdge")], "EMC_GSEA-Prognosis.csv", row.names = FALSE)

GSEA.le <- data.frame()
for (gs in 1:length(GSEA.res$pathway)) {
  dat <- data.frame("gs.name" = rep(GSEA.res$pathway[gs], length(GSEA.res$leadingEdge[gs])), 
                    "leadingEdge" = GSEA.res$leadingEdge[[gs]])
  GSEA.le <- rbind(GSEA.le, dat)
}
write.csv(GSEA.le, "EMC_LeadingEdge-Prognosis.csv", row.names = FALSE)

#### DATA PREPARATION ####
GSEA.top <- GSEA.res[c(1:5), ] %>% 
  dplyr::mutate("regulation" = dplyr::case_when(
    NES > 0 ~ "Up", 
    NES < 0 ~ "Down"
  ))
GSEA.top$regulation <- factor(GSEA.top$regulation)

prog.col.in <- c("#809bce", "#f7a072")
prog.col.out <- c("#0d3b66", "#eb5e28")
pval.label <- data.frame(pval = c("P < 0.005", "P = 0.09", "P = 0.14"), 
                         x.pos = c(2.55, 1.55, 0.45),
                         y.pos = c(-2.4, -2.4, -2.4))
pathway.top <-
  ggplot(data = GSEA.top, aes(x = forcats::fct_reorder(desc, -log10(pval)), 
                              y = NES, fill = regulation, color = regulation,
                              size = -log10(pval))) +
  geom_segment(aes(x = forcats::fct_reorder(desc, -log10(pval)), 
                   xend = forcats::fct_reorder(desc, -log10(pval)),
                   y = 0, yend = NES),
               linetype = "solid", size = 1, alpha = 0.3) +
  geom_segment(aes(x = forcats::fct_reorder(desc, -log10(pval)), 
                   xend = forcats::fct_reorder(desc, -log10(pval)),
                   y = 0, yend = NES),
               linetype = "dotted", size = 1) +
  geom_hline(yintercept = 0, size = 1) +
  geom_vline(xintercept = c(1.5, 2.5), size = 0.5, linetype = "dashed") + 
  geom_point(shape = 21, stroke = 2) +
  #geom_point(shape = 1, alpha = 0.7) +
  #scale_fill_manual(values = c("#90AACB", "#F3BABC")) +
  scale_fill_manual(values = prog.col.in) +
  #scale_color_manual(values = c("#003049", "#780000")) +
  scale_color_manual(values = prog.col.out) +
  scale_x_discrete(position = "top") +
  #coord_flip() +
  labs(y = "NES", x = "Term", size = "-log10(P-value)") + 
  guides(color = "none", fill = "none") + 
  geom_label(data = pval.label, aes(x = x.pos, y = y.pos, label = pval), 
             color = "white", fill = "gray8", alpha = 0.5, size = 4,
             hjust = 0, vjust = 1, label.size = 0, fontface = "bold") + 
  ylim(-2.5, 2.5) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 14, color = "black"),
        axis.text.x = element_text(size = 14, face = c(rep("plain", 2), 
                                                       rep("bold", 3)), 
                                   angle = -90, hjust = 1, vjust = 0.2, color = "black"),
        axis.title.x.top = element_blank(),
        axis.title.y = element_text(size = 16, face = "bold"),
        #plot.title = element_text(size = 16, face = "bold"),
        axis.line = element_line(size = 0.5),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14, face = "bold"),
        legend.position = "bottom"
  )
pathway.top

tiff("EMC_GSEA_Bubbleplot_Prognosis_Top5.tiff", 
     width = 15, height = 20, units = "cm", res = 300)
pathway.top
dev.off()
