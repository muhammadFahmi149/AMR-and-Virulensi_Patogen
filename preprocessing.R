library(GEOquery)
library(DESeq2)
library(EnhancedVolcano)
library(pheatmap)
library(ggplot2)


# 1. Gabung kolom ke-2 (raw readcount) dari 33 file, urutkan berdasarkan GSM ID
files <- list.files("data/raw/GSE220559/extracted", pattern = "\\.txt\\.gz$", full.names = TRUE)
gsms  <- sub("_.*", "", basename(files))
gene_ids <- read.delim(files[1], check.names = FALSE)[[1]]

count_mat <- sapply(files, function(f) {
  d <- read.delim(f, check.names = FALSE)
  stopifnot(identical(d[[1]], gene_ids)) # cegah urutan gen meleset antar sampel
  as.integer(round(d[[2]]))
})
rownames(count_mat) <- gene_ids
colnames(count_mat) <- gsms

# 2. Ambil metadata & ekstrak nama kondisi (tahan terhadap spasi hilang di GSM6806892)
meta <- pData(getGEO("GSE220559", GSEMatrix = TRUE)[[1]])[, c("geo_accession", "title")]
meta <- meta[match(colnames(count_mat), meta$geo_accession), ]
raw_cond <- trimws(sapply(strsplit(meta$title, ","), `[`, 2))
meta$condition <- gsub(" ", "_", sub("^treated with ", "", raw_cond))

# 3. Ambil 7 antibiotik larut air + water_control (24 sampel) agar pelarut seragam
# shortcut: chloramphenicol & erythromycin (pelarut etanol) dilewati, tambah model terpisah jika perlu
keep_samples <- !meta$condition %in% c("chloramphenicol", "erythromycin", "ethanol_control")
count_sub <- count_mat[, keep_samples]
col_data  <- data.frame(
  condition = relevel(factor(meta$condition[keep_samples]), ref = "water_control"),
  row.names = colnames(count_sub)
)

# 4. Pemodelan DESeq2 (Binomial Negatif + Uji Wald + koreksi FDR)
dds <- DESeqDataSetFromMatrix(countData = count_sub, colData = col_data, design = ~ condition)
dds <- DESeq(dds[rowSums(counts(dds) >= 10) >= 3, ])

# Ekstrak tabel DEG untuk ketujuh antibiotik sekaligus (siap dipilih dinamis di R Shiny)
abx_list <- setdiff(levels(col_data$condition), "water_control")
deg_list <- setNames(lapply(abx_list, function(abx) {
  df <- as.data.frame(results(dds, contrast = c("condition", abx, "water_control"), alpha = 0.05))
  df$gene_id <- rownames(df)
  df[!is.na(df$padj), ]
}), abx_list)

# 5. Transformasi VST untuk PCA & Clustered Heatmap
vsd      <- vst(dds, blind = FALSE)
vst_mat  <- assay(vsd)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"))

# 6. Simpan 3 visualisasi wajib (contoh utama: ciprofloxacin vs water_control)
p_pca <- ggplot(pca_data, aes(PC1, PC2, color = condition)) +
  geom_point(size = 3.5) +
  labs(title = "PCA Transkriptomik E. coli K-12 (GSE220559)",
       x = paste0("PC1: ", pct_var[1], "% variansi"),
       y = paste0("PC2: ", pct_var[2], "% variansi")) +
  theme_minimal(base_size = 13)
ggsave("figures/pca_plot.png", p_pca, width = 8, height = 6, dpi = 300)

res_cip <- deg_list[["ciprofloxacin"]]
p_vol <- EnhancedVolcano(
  res_cip, lab = res_cip$gene_id, x = "log2FoldChange", y = "padj",
  pCutoff = 0.05, FCcutoff = 1.0,
  title = "Volcano Plot: Ciprofloxacin vs Kontrol Air",
  subtitle = "Ambang |log2FC| >= 1 dan padj < 0.05"
)
ggsave("figures/volcano_plot.png", p_vol, width = 9, height = 7, dpi = 300)

top30 <- head(res_cip[order(res_cip$padj), "gene_id"], 30)
hm_cols <- rownames(col_data)[col_data$condition %in% c("water_control", "ciprofloxacin")]
pheatmap(
  vst_mat[top30, hm_cols], scale = "row",
  annotation_col = col_data[hm_cols, , drop = FALSE],
  main = "Top 30 DEGs: Ciprofloxacin vs Kontrol Air",
  filename = "figures/clustered_heatmap.png", width = 7, height = 9
)

# 7. Simpan objek ringan .rds untuk R Shiny (hanya 200 gen teratas agar hemat RAM)
top_genes <- unique(unlist(lapply(deg_list, function(d) head(d[order(d$padj), "gene_id"], 50))))
saveRDS(list(
  deg_list = deg_list,
  pca_data = pca_data,
  pct_var  = pct_var,
  vst_mat  = vst_mat[top_genes, ],
  col_data = col_data
), "data/processed/deseq2_results.rds")

# Self-check akhir
stopifnot(
  length(deg_list) == 7,
  file.exists("data/processed/deseq2_results.rds"),
  all(file.exists(c("figures/pca_plot.png", "figures/volcano_plot.png", "figures/clustered_heatmap.png")))
)
cat("SELESAI! Jumlah DEG signifikan (padj<0.05, |log2FC|>=1) per antibiotik:\n")
print(sapply(deg_list, function(d) sum(d$padj < 0.05 & abs(d$log2FoldChange) >= 1)))