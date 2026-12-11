# 1. Buat struktur folder proyek
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

# 2. Muat paket GEOquery
library(GEOquery)

# 3. Unduh file suplemen GSE220559_RAW.tar (~1.4 MB)
# Jika unduhan otomatis lambat/gagal, unduh manual dari halaman NCBI GEO GSE220559
# lalu simpan file GSE220559_RAW.tar ke folder data/raw/GSE220559/
getGEOSuppFiles("GSE220559", baseDir = "data/raw", makeDirectory = TRUE)

# 4. Ekstrak isi file .tar
untar("data/raw/GSE220559/GSE220559_RAW.tar", exdir = "data/raw/GSE220559/extracted")

# 5. Lihat daftar file hasil ekstrak
files <- list.files("data/raw/GSE220559/extracted", full.names = TRUE)
cat("Total file:", length(files), "\n")
print(head(basename(files), 10))

# 6. Intip 6 baris pertama dari file sampel pertama
first_sample <- read.delim(files[1], header = TRUE, check.names = FALSE)
cat("\nDimensi file pertama:", dim(first_sample), "\n")
print(head(first_sample, 6))

# 7. Ambil metadata resmi 33 sampel dari NCBI GEO
gse <- getGEO("GSE220559", GSEMatrix = TRUE)[[1]]
meta <- pData(gse)[, c("geo_accession", "title")]
print(meta)