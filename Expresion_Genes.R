## ===========================================================
## Gene Expression Analysis - QC
## Dataset: GSE83148
## Author: Clase Bioinformática
## Date: 22.10.2025
## ===========================================================

## ==== Step 1: Clean environment and load GEO dataset ====
rm(list = ls()); gc()

library(GEOquery)
library(ggplot2)
library(ggrepel)
library(reshape2)
library(ggpubr)
library(dplyr)


# --- Load dataset from GEO ---
gse <- getGEO("GSE83148", GSEMatrix = TRUE)[[1]]
expr  <- Biobase::exprs(gse)
pheno <- Biobase::pData(gse)

# --- Create Group variable from title column ---
pheno$Group <- ifelse(grepl("Human_HBV_sample", pheno$title), 
                      "Chronic Hepatitis B", "Healthy control")
pheno$Group <- factor(pheno$Group, levels = c("Healthy control", "Chronic Hepatitis B"))

# --- Expression dataframe for QC plots ---
expr_df <- as.data.frame(expr)
expr_df_long <- melt(expr_df)
colnames(expr_df_long) <- c("Sample", "Expression")
expr_df_long$Group <- pheno$Group[match(expr_df_long$Sample, rownames(pheno))]

## ==== Custom colors ====
group_colors <- c("Healthy control" = "#0072B2",   # Azul
                  "Chronic Hepatitis B" = "#D55E00")  # Rojo

# ================================
# A) Boxplot by group
# ================================
p1 <- ggplot(expr_df_long, aes(x = Sample, y = Expression, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.9) +
  scale_fill_manual(values = group_colors) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, size = 5),
        plot.title = element_text(face = "bold")) +
  labs(title = "A) Expression Distribution by Sample", x = "Samples", y = "Expression Level",
       fill = "Group")

# ================================
# B) Density plot by group
# ================================
p2 <- ggplot(expr_df_long, aes(x = Expression, color = Group)) +
  geom_density(size = 1.2) +
  scale_color_manual(values = group_colors) +
  theme_bw(base_size = 12) +
  labs(title = "B) Expression Density Distribution", x = "Expression Level", y = "Density",
       color = "Group") +
  theme(plot.title = element_text(face = "bold"))

# ================================
# C) PCA plot by group
# ================================
expr_t <- t(expr)
pca <- prcomp(expr_t, scale. = TRUE)
pca_df <- as.data.frame(pca$x)
pca_df$Sample <- rownames(pca_df)
pca_df$Group <- pheno$Group[match(pca_df$Sample, rownames(pheno))]

p3 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group, label = Sample)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_text_repel(size = 2.7, max.overlaps = 18) +
  scale_color_manual(values = group_colors) +
  theme_bw(base_size = 12) +
  labs(
    title = "C) Principal Component Analysis",
    x = paste0("PC1 (", round(summary(pca)$importance[2,1]*100,1), "% variance)"),
    y = paste0("PC2 (", round(summary(pca)$importance[2,2]*100,1), "% variance)"),
    color = "Group"
  ) +
  theme(plot.title = element_text(face = "bold"))

# ================================
# Combine and Export
# ================================
combined_plot <- ggarrange(
  ggarrange(p1, p2, ncol = 2),
  p3,
  nrow = 2,
  heights = c(1, 1.2)
)

ggsave("QC_Panel_GSE83148.png", combined_plot, width = 14, height = 10, dpi = 450)

### EJECUTAR PARA OBSERVAR VARIABLES EN CASO DE NECESIDAD PARA CHAT GPT
#feat <- Biobase::fData(gse)
#colnames(feat)


############################################################################
### DEA TABLA PARA ANALISIS DIFERENCIA DE EXPRESION DE GENES ###############
### 22.10.2025 ###############################################33333333333333
## ===========================================================
## Step 3: Differential Expression Analysis (DEA) with limma
## Contrast: CHB vs Healthy control
## ===========================================================

# ---- Load libraries ----
library(GEOquery)
library(limma)
library(dplyr)

# ---- Load dataset again (ensure fresh environment) ----
gse <- getGEO("GSE83148", GSEMatrix = TRUE)[[1]]
expr  <- Biobase::exprs(gse)
pheno <- Biobase::pData(gse)
feat  <- Biobase::fData(gse)

# ---- Define groups ----
pheno$Group <- ifelse(grepl("Human_HBV_sample", pheno$title),
                      "CHB", "Control")
pheno$Group <- factor(pheno$Group, levels = c("Control", "CHB"))

# ---- Design matrix ----
design <- model.matrix(~ Group, data = pheno)
colnames(design) <- c("Intercept", "CHB_vs_Control")
design

# ---- Fit linear model ----
fit <- lmFit(expr, design)
fit <- eBayes(fit)

# ---- Add Gene Symbols ----
results <- topTable(fit, coef = "CHB_vs_Control", number = Inf) %>%
  tibble::rownames_to_column(var = "ProbeID") %>%
  left_join(feat[, c("ID", "Gene Symbol")], by = c("ProbeID" = "ID"))

# ---- Clean result table ----
results <- results %>%
  rename(Gene = `Gene Symbol`,
         log2FC = logFC,
         p_value = P.Value,
         adj_FDR = adj.P.Val) %>%
  mutate(Regulation = ifelse(log2FC > 1 & adj_FDR < 0.05, "Up",
                             ifelse(log2FC < -1 & adj_FDR < 0.05, "Down", "NS"))) %>%
  arrange(desc(abs(log2FC)))

# ---- Filter significant DEGs ----
DEG_final <- results %>%
  filter(adj_FDR < 0.05 & abs(log2FC) > 1 & !is.na(Gene))

# ---- Export ----
write.csv(DEG_final, "DEA_GSE83148_CHB_vs_Control.csv", row.names = FALSE)

# ---- Preview of results ----
head(DEG_final, 10)


###############################################################
## Step 4: Volcano Plot (CHB vs Control)
## Publication-ready | Top 10 Up & Down labeled
###############################################################

###############################################################
# Step 4: Volcano Plot - GSE83148 (CHB vs Control)
###############################################################

rm(list = ls()); gc()

library(ggplot2)
library(dplyr)
library(ggrepel)
library(readr)

# ---- Load DEA results ----
deg <- read_csv("DEA_GSE83148_CHB_vs_Control.csv")

# ---- Create Volcano data ----
volcano_data <- deg %>%
  mutate(significance = case_when(
    log2FC > 1 & adj_FDR < 0.05  ~ "Upregulated",
    log2FC < -1 & adj_FDR < 0.05 ~ "Downregulated",
    TRUE                         ~ "Not significant"
  ))

# ---- Select genes to label ----
top_up <- volcano_data %>% filter(significance == "Upregulated") %>% top_n(10, log2FC)
top_down <- volcano_data %>% filter(significance == "Downregulated") %>% top_n(10, -log2FC)
genes_to_label <- bind_rows(top_up, top_down)

# ---- Volcano Plot ----
volcano <- ggplot(volcano_data, aes(x = log2FC, y = -log10(adj_FDR), color = significance)) +
  geom_point(alpha = 0.8, size = 2) +
  scale_color_manual(values = c(
    "Upregulated" = "red",
    "Downregulated" = "blue",
    "Not significant" = "grey"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  theme_classic(base_size = 14) +
  labs(title = "Volcano Plot - CHB vs Healthy Control",
       x = "log2 Fold Change",
       y = "-log10 Adjusted FDR",
       color = "Expression") +
  geom_text_repel(data = genes_to_label,
                  aes(label = Gene),
                  size = 3,
                  max.overlaps = 15)

# ---- Show plot in R console ----
print(volcano)

# ---- Export high-resolution PNG ----
ggsave("Volcano_GSE83148.png", plot = volcano, width = 8, height = 7, dpi = 450)


###############################################################
# Step 5: MA Plot - GSE83148 (CHB vs Control)
# Uses DEA table saved in CSV from Step 3
# Style: Up=red, Down=blue, NS=grey; labels Top10 Up + Top10 Down
# Shows in R console first, then exports PNG at 450 DPI
###############################################################

rm(list = ls()); gc()

# --- Packages ---
library(readr)
library(dplyr)
library(ggplot2)
library(ggrepel)

# --- Load DEA results (must include: Gene, log2FC, adj_FDR, AveExpr) ---
deg <- read_csv("DEA_GSE83148_CHB_vs_Control.csv")

# --- Safety check for required columns ---
req_cols <- c("Gene","log2FC","adj_FDR","AveExpr")
stopifnot(all(req_cols %in% names(deg)))

# --- Define significance and coloring (same thresholds used in Volcano) ---
ma_data <- deg %>%
  mutate(significance = case_when(
    log2FC >  1 & adj_FDR < 0.05 ~ "Upregulated",
    log2FC < -1 & adj_FDR < 0.05 ~ "Downregulated",
    TRUE                         ~ "Not significant"
  ))

# --- Select top labels: Top 10 Up (highest log2FC) + Top 10 Down (lowest log2FC) ---
top_up   <- ma_data %>% filter(significance == "Upregulated")   %>% slice_max(log2FC, n = 10, with_ties = FALSE)
top_down <- ma_data %>% filter(significance == "Downregulated") %>% slice_min(log2FC, n = 10, with_ties = FALSE)
genes_to_label <- bind_rows(top_up, top_down)

# --- Colors (match Volcano plot) ---
cols <- c("Upregulated" = "red", "Downregulated" = "blue", "Not significant" = "grey")

# --- MA Plot ---
ma_plot <- ggplot(ma_data, aes(x = AveExpr, y = log2FC, color = significance)) +
  geom_point(alpha = 0.8, size = 1.8) +
  scale_color_manual(values = cols) +
  geom_hline(yintercept = c(-1, 1), linetype = "dashed", color = "black") +   # reference lines for |log2FC|=1
  theme_classic(base_size = 14) +
  labs(title = "MA Plot - CHB vs Healthy Control",
       x = "Mean Expression (AveExpr)",
       y = "log2 Fold Change",
       color = "Expression") +
  geom_text_repel(
    data = genes_to_label,
    aes(label = Gene),
    size = 3,
    max.overlaps = 20
  )

# --- Show in R console (Plots pane) ---
print(ma_plot)

# --- Export high-resolution PNG ---
ggsave("MAplot_GSE83148.png", plot = ma_plot, width = 8, height = 6.5, dpi = 450)


###############################################################
# Step 6: Heatmap of DEGs - GSE83148 (CHB vs Control)
# Input: DEA_GSE83148_CHB_vs_Control.csv  (from Step 3)
# Output: Heatmap_DEGs_GSE83148.png (450 DPI)
###############################################################

###############################################################
# Step 6 (refined): Publication-ready Heatmap for GSE83148
# Fixes: multi-symbol probes, column ordering, row labels
###############################################################

rm(list = ls()); gc()

# -- Packages --
library(GEOquery)
library(limma)
library(dplyr)
library(readr)
library(pheatmap)
library(stringr)

# -- Load GEO and DEA CSV --
gse   <- getGEO("GSE83148", GSEMatrix = TRUE)[[1]]
expr  <- Biobase::exprs(gse)       # probes x samples
pheno <- Biobase::pData(gse)
feat  <- Biobase::fData(gse)
deg   <- read_csv("DEA_GSE83148_CHB_vs_Control.csv", show_col_types = FALSE)

# -- Group from title (Control vs CHB) --
pheno$Group <- ifelse(grepl("Human_HBV_sample", pheno$title), "CHB", "Control")
pheno$Group <- factor(pheno$Group, levels = c("Control","CHB"))

# -- Clean Gene Symbols from feature data: keep first token before ' /// '
sym_raw <- feat$`Gene Symbol`
sym_clean <- ifelse(is.na(sym_raw) | sym_raw == "", NA_character_,
                    trimws(sub("\\s*///.*$", "", sym_raw)))
names(sym_clean) <- rownames(feat)  # map ProbeID -> GeneSymbol

# -- Collapse probes to gene-level using cleaned symbols
expr_gene <- avereps(expr, ID = sym_clean)                 # rows = GeneSymbol
expr_gene <- expr_gene[!(rownames(expr_gene) %in% c("", NA)), , drop = FALSE]
rownames(expr_gene) <- make.unique(rownames(expr_gene))    # ensure unique rownames

# -- Choose top DEGs: FDR<0.05 & |log2FC|>1, then Top 15 Up + Top 15 Down
deg_sig <- deg %>%
  filter(adj_FDR < 0.05, abs(log2FC) > 1, !is.na(Gene), Gene != "") %>%
  mutate(Gene = trimws(sub("\\s*///.*$", "", Gene)))

top_up   <- deg_sig %>% arrange(desc(log2FC)) %>% slice_head(n = 15)
top_down <- deg_sig %>% arrange(     log2FC) %>% slice_head(n = 15)
genes_keep <- unique(c(top_up$Gene, top_down$Gene))

# -- Subset expression to selected genes (present in expr_gene)
genes_keep <- intersect(genes_keep, rownames(expr_gene))
mat <- expr_gene[genes_keep, , drop = FALSE]

# -- Reorder columns by Group and add annotation + gaps
ord <- order(pheno$Group)                 # Control first, then CHB
mat <- mat[, ord]
ph_sub <- pheno[ord, , drop = FALSE]

ann_col <- data.frame(Group = ph_sub$Group)
rownames(ann_col) <- rownames(ph_sub)

ann_colors <- list(
  Group = c("Control" = "#0072B2",  # Azul
            "CHB"     = "#D55E00")  # Rojo
)

# -- Where to draw the group gap between Control and CHB columns
gap_pos <- sum(ph_sub$Group == "Control")

# -- Heatmap palette (blue-white-red)
pal <- colorRampPalette(c("#1f4e79", "white", "#b22222"))(256)

# ===== Preview in R console =====
pheatmap(
  mat,
  scale = "row",
  color = pal,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  gaps_col = gap_pos,
  show_colnames = FALSE,
  border_color = NA,
  fontsize_row = 7.5,
  main = "Top DEGs (CHB vs Healthy Control)\nRow-scaled expression (z-score)"
)

# ===== Export high-resolution PNG (450 DPI) =====
png("Heatmap_DEGs_GSE83148_refined.png", width = 3500, height = 3000, res = 450)
pheatmap(
  mat,
  scale = "row",
  color = pal,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  gaps_col = gap_pos,
  show_colnames = FALSE,
  border_color = NA,
  fontsize_row = 7.5,
  main = "Top DEGs (CHB vs Healthy Control)\nRow-scaled expression (z-score)"
)
dev.off()



###############################################################
# Step 6b: Split Heatmap (Up vs Down) - GSE83148 (CHB vs Control)
# - Limpia símbolos ("A /// B" -> "A"), colapsa sondas a Gene
# - Top N por dirección (Up/Down) por |log2FC|
# - Columnas ordenadas Control -> CHB, gap visual
# - Exporta PNG 450 DPI con ambos paneles (Up arriba, Down abajo)
###############################################################

rm(list = ls()); gc()

# ---- Paquetes ----
library(GEOquery)
library(limma)
library(dplyr)
library(readr)
library(pheatmap)
library(stringr)
library(gridExtra)   # para combinar pheatmap en una sola figura
library(grid)

# ---- Parámetros editables ----
TOP_PER_DIRECTION <- 25   # número de genes por dirección (Up/Down)
OUTFILE <- "Heatmap_DEGs_GSE83148_split.png"

# ---- Cargar GEO + DEA ----
gse   <- getGEO("GSE83148", GSEMatrix = TRUE)[[1]]
expr  <- Biobase::exprs(gse)       # probes x samples
pheno <- Biobase::pData(gse)
feat  <- Biobase::fData(gse)
deg   <- read_csv("DEA_GSE83148_CHB_vs_Control.csv", show_col_types = FALSE)

# ---- Definir grupos desde 'title' ----
pheno$Group <- ifelse(grepl("Human_HBV_sample", pheno$title), "CHB", "Control")
pheno$Group <- factor(pheno$Group, levels = c("Control","CHB"))

# ---- Limpiar símbolos y colapsar a nivel gen ----
sym_raw <- feat$`Gene Symbol`
sym_clean <- ifelse(is.na(sym_raw) | sym_raw == "", NA_character_,
                    trimws(sub("\\s*///.*$", "", sym_raw)))
names(sym_clean) <- rownames(feat)  # map ProbeID -> GeneSymbol

expr_gene <- avereps(expr, ID = sym_clean)                 # filas = Gene Symbol
expr_gene <- expr_gene[!(rownames(expr_gene) %in% c("", NA)), , drop = FALSE]
rownames(expr_gene) <- make.unique(rownames(expr_gene))    # asegurar nombres únicos

# ---- Seleccionar Top Up/Down desde la tabla DEA ----
deg_sig <- deg %>%
  filter(adj_FDR < 0.05, abs(log2FC) > 1, !is.na(Gene), Gene != "") %>%
  mutate(Gene = trimws(sub("\\s*///.*$", "", Gene)))

top_up_genes   <- deg_sig %>% arrange(desc(log2FC)) %>% slice_head(n = TOP_PER_DIRECTION) %>% pull(Gene)
top_down_genes <- deg_sig %>% arrange(     log2FC) %>% slice_head(n = TOP_PER_DIRECTION) %>% pull(Gene)

# ---- Subconjuntos de expresión (Up y Down) ----
genes_up   <- intersect(top_up_genes,   rownames(expr_gene))
genes_down <- intersect(top_down_genes, rownames(expr_gene))

mat_up   <- expr_gene[genes_up,   , drop = FALSE]
mat_down <- expr_gene[genes_down, , drop = FALSE]

# ---- Ordenar columnas por grupo y definir anotaciones + gap ----
ord <- order(pheno$Group)  # Control primero, luego CHB
mat_up   <- mat_up[, ord, drop = FALSE]
mat_down <- mat_down[, ord, drop = FALSE]
ph_sub <- pheno[ord, , drop = FALSE]

ann_col <- data.frame(Group = ph_sub$Group)
rownames(ann_col) <- rownames(ph_sub)
ann_colors <- list(Group = c("Control" = "#0072B2", "CHB" = "#D55E00"))
gap_pos <- sum(ph_sub$Group == "Control")

# ---- Paleta y opciones comunes ----
pal <- colorRampPalette(c("#1f4e79","white","#b22222"))(256)

# ---- Generar pheatmap (en silencio) ----
ph_up <- pheatmap(
  mat_up,
  scale = "row",
  color = pal,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  gaps_col = gap_pos,
  show_colnames = FALSE,
  border_color = NA,
  fontsize_row = 7.5,
  main = paste0("UP-regulated DEGs (Top ", length(genes_up), ") – CHB vs Healthy Control\nRow-scaled expression (z-score)"),
  silent = TRUE
)

ph_down <- pheatmap(
  mat_down,
  scale = "row",
  color = pal,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  gaps_col = gap_pos,
  show_colnames = FALSE,
  border_color = NA,
  fontsize_row = 7.5,
  main = paste0("DOWN-regulated DEGs (Top ", length(genes_down), ") – CHB vs Healthy Control\nRow-scaled expression (z-score)"),
  silent = TRUE
)

# ---- Previsualizar en la consola (apilados) ----
grid.newpage()
grid.arrange(ph_up$gtable, ph_down$gtable, ncol = 1, heights = c(1, 1))

# ---- Exportar PNG 450 DPI con ambos paneles ----
png(OUTFILE, width = 2400, height = 3200, res = 450)
grid.arrange(ph_up$gtable, ph_down$gtable, ncol = 1, heights = c(1, 1))
dev.off()








