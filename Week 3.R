# Tugas Week 3 
# Transcriptomic Analysis of GSE48018

## Objective
To identify differentially expressed genes between control and treatment groups.

## Dataset
GEO Accession: GSE48018

## Platform
Microarray (Illumina HumanHT-12 V4.0 - GPL10558)

## Methods
- Data downloaded using GEOquery
- Differential expression analysis using limma
- Visualization with ggplot2

## How to Run
Open analysis.R in RStudio and run all lines.

## Install BiocManager
if (!require("BiocManager", quietly = TRUE)) {
install.packages("BiocManager")
}

## Install paket Bioconductor (GEOquery & limma)
BiocManager::install(c("GEOquery", "limma"), ask = FALSE, update =
FALSE)
BiocManager::install("illuminaHumanv4.db", ask = FALSE, update =
FALSE)

## Install paket CRAN untuk visualisasi dan manipulasi data
install.packages(c("pheatmap", "ggplot2", "dplyr"))
 if (!requireNamespace("umap", quietly = TRUE)) {
install.packages("umap")
}

## Load library
library(GEOquery)
library(limma)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(illuminaHumanv4.db)
library(AnnotationDbi)
library(umap)

## Retrieve Data from GEO (Gene Expression Omnibus)
gset <- getGEO("GSE48018", GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]

## Pre-Processing Expression Data
ex <- exprs(gset)
qx <- as.numeric(quantile(ex, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm =
TRUE))
LogTransform <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
ex[ex <= 0] <- NA
ex <- log2(ex)

## Sample Group Definition
group_info <- pData(gset)[["treatment:ch1"]]
groups <- make.names(group_info)
gset$group <- factor(groups)
nama_grup <- levels(gset$group)
print(nama_grup)

## Design Matrix
design <- model.matrix(~0 + gset$group)
colnames(design) <- levels(gset$group)
grup_vaksin <- "trivalent.influenza.vaccination"
grup_baseline <- "baseline"
contrast_formula <- paste(grup_vaksin, "-", grup_baseline)
print(paste("Kontras yang dianalisis:", contrast_formula))

## Differential Expression Analysis
fit <- lmFit(ex, design)
contrast_matrix <- makeContrasts(contrasts = contrast_formula, levels
= design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)
topTableResults <- topTable(
fit2,
adjust = "fdr",
sort.by = "B",
number = Inf,
p.value = 0.05
)
head(topTableResults)

## Gene Name Annotation
probe_ids <- rownames(topTableResults)
gene_annotation <- AnnotationDbi::select(
illuminaHumanv4.db,
keys = probe_ids,
columns = c("SYMBOL", "GENENAME"),
keytype = "PROBEID"
)
topTableResults$PROBEID <- rownames(topTableResults)
topTableResults <- merge(
topTableResults,
gene_annotation,
by = "PROBEID",
all.x = TRUE
)
head(topTableResults[, c("PROBEID", "SYMBOL", "GENENAME")])

## BoxPlot OF Expression Value Distribution
group_colors <- as.numeric(gset$group)
boxplot(
ex,
col = group_colors,
las = 2,
outline = FALSE,
main = "Boxplot Distribusi Nilai Ekspresi per Sampel",
ylab = "Expression Value (log2)"
)
legend(
"topright",
legend = levels(gset$group),
fill = unique(group_colors),
cex = 0.8
)

## Distribution of Expression Values (Density Plot)
expr_long <- data.frame( 
Expression = as.vector(ex), 
Group = rep(gset$group, each = nrow(ex)) 
)
ggplot(expr_long, aes(x = Expression, color = Group)) + geom_density(linewidth = 1) + 
theme_minimal() + 
labs(
title = "Distribusi Nilai Ekspresi Gen (Vaksin Flu)", x = "Expression Value (log2)", 
y = "Density" 
) 

## UMAP (Low Dimensional Visualization)
umap_input <- t(ex)
umap_result <- umap(umap_input)
umap_df <- data.frame( 
UMAP1 = umap_result$layout[, 1], 
UMAP2 = umap_result$layout[, 2], 
Group = gset$group 
) 
## Plot UMAP 
ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Group)) + geom_point(size = 3, alpha = 0.8) + 
theme_minimal() + 
labs( 
title = "UMAP Plot: Baseline vs Vaccinated", 
x = "UMAP 1", 
y = "UMAP 2" 
)

## Volcano Plot Visualization
volcano_data <- data.frame(
  logFC = topTableResults$logFC,
  adj.P.Val = topTableResults$adj.P.Val,
  Gene = topTableResults$SYMBOL
)

# Klasifikasi status gen
volcano_data$status <- "NO"
volcano_data$status[volcano_data$logFC > 0.02 & volcano_data$adj.P.Val < 0.05] <- "UP"
volcano_data$status[volcano_data$logFC < -0.02 & volcano_data$adj.P.Val < 0.05] <- "DOWN"

## Visualization
ggplot(volcano_data, aes(x = logFC, y = -log10(adj.P.Val), color = status)) +
geom_point(alpha = 0.6) +
scale_color_manual(values = c("DOWN" = "blue", "NO" = "grey", "UP" = "red")) +
geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed") +
geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
theme_minimal() +
ggtitle("Volcano Plot DEG Vaksin Flu")

## Heat Map
topTableResults <- topTableResults[
order(topTableResults$adj.P.Val),
]
top50 <- head(topTableResults, 50)
mat_heatmap <- ex[top50$PROBEID, ]
gene_label <- ifelse(
is.na(top50$SYMBOL) | top50$SYMBOL == "",
top50$PROBEID, # jika SYMBOL kosong → probe ID
top50$SYMBOL # jika ada → gene symbol
)
rownames(mat_heatmap) <- gene_label
mat_heatmap <- mat_heatmap[
rowSums(is.na(mat_heatmap)) == 0,
]
gene_variance <- apply(mat_heatmap, 1, var)
mat_heatmap <- mat_heatmap[gene_variance > 0, ]
annotation_col <- data.frame(
Group = gset$group
)
rownames(annotation_col) <- colnames(mat_heatmap)
## heatmap Vizualization
pheatmap(
mat_heatmap,
scale = "row", # Z-score per gen
annotation_col = annotation_col,
show_colnames = FALSE, # nama sampel dimatikan
show_rownames = TRUE,
fontsize_row = 7,

clustering_distance_rows = "euclidean",
clustering_distance_cols = "euclidean",
clustering_method = "complete",
main = "Top 50 Differentially Expressed Genes"
)

## Saving
write.csv(topTableResults, "Hasil_GSE48018_DEG.csv")
message("Analisis selesai. File hasil telah disimpan.")

## Enrichment Analysis