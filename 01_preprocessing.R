# Proyek UAS Bioinformatika Kelompok 6 (Topik 2: Respons Imun Inang pada Demam Berdarah Dengue)
# Bagian A: RNA-Seq DESeq2, pemetaan HGNC, 3 berkas .rds, dan 3 grafik 300 DPI (Anggota 1)

required_pkgs <- c(
  "DESeq2", "apeglm", "org.Hs.eg.db", "AnnotationDbi",
  "dplyr", "tibble", "readr", "ggplot2", "ggrepel", "pheatmap"
)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0L) {
  stop(
    "Paket R belum terpasang: ", paste(missing_pkgs, collapse = ", "),
    ". Pasang paket CRAN dengan install.packages() dan Bioconductor dengan BiocManager::install()."
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})

set.seed(2026)
options(timeout = max(300, getOption("timeout")))

# Jalur relatif terhadap akar repositori agar kompatibel di Windows dan Linux.
dir.create("data_raw", recursive = TRUE, showWarnings = FALSE)
dir.create("data_processed", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

download_if_missing <- function(url, dest) {
  if (file.exists(dest) && isTRUE(file.info(dest)$size > 0)) {
    return(invisible(dest))
  }
  # Unduh ke berkas sementara agar unduhan terputus tidak dianggap selesai pada run berikutnya.
  tmp <- paste0(dest, ".part")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  status <- utils::download.file(url = url, destfile = tmp, mode = "wb", quiet = FALSE)
  if (status != 0L || !file.exists(tmp) || file.info(tmp)$size <= 0) {
    stop("Gagal mengunduh berkas dari: ", url)
  }
  if (!file.rename(tmp, dest)) {
    stop("Gagal memindahkan berkas unduhan ke: ", dest)
  }
  invisible(dest)
}

counts_url <- paste0(
  "https://www.ncbi.nlm.nih.gov/geo/download/",
  "?type=rnaseq_counts&acc=GSE94892&format=file",
  "&file=GSE94892_raw_counts_GRCh38.p13_NCBI.tsv.gz"
)
matrix_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE94nnn/GSE94892/matrix/GSE94892_series_matrix.txt.gz"

counts_file <- file.path("data_raw", "GSE94892_raw_counts_GRCh38.p13_NCBI.tsv.gz")
matrix_file <- file.path("data_raw", "GSE94892_series_matrix.txt.gz")

download_if_missing(counts_url, counts_file)
download_if_missing(matrix_url, matrix_file)

# Baca sebagai double terlebih dahulu agar asersi dapat membedakan nilai desimal sebelum koersi integer.
counts_tbl <- readr::read_tsv(
  counts_file,
  col_types = readr::cols(GeneID = readr::col_character(), .default = readr::col_double()),
  progress = FALSE
)

if (!identical(names(counts_tbl)[1], "GeneID")) {
  stop("Kolom pertama matriks cacah harus 'GeneID', ditemukan: ", names(counts_tbl)[1])
}
if (anyNA(counts_tbl$GeneID) || any(!nzchar(counts_tbl$GeneID)) || anyDuplicated(counts_tbl$GeneID)) {
  stop("Kolom GeneID mengandung nilai kosong atau duplikat.")
}

sample_cols <- names(counts_tbl)[-1]
if (length(sample_cols) == 0L || !all(grepl("^GSM[0-9]+$", sample_cols))) {
  stop("Nama kolom sampel pada GSE94892 harus berpola GSM...")
}

raw_mat <- as.matrix(counts_tbl[, -1, drop = FALSE])
rownames(raw_mat) <- counts_tbl$GeneID

if (anyNA(raw_mat) || any(!is.finite(raw_mat))) {
  stop("Matriks cacah mengandung NA, NaN, atau Inf.")
}
if (any(raw_mat < 0)) {
  stop("Matriks cacah mengandung nilai negatif.")
}
if (any(raw_mat != floor(raw_mat))) {
  stop("Matriks cacah mengandung nilai desimal; DESeq2 mewajibkan cacah bilangan bulat.")
}
if (any(raw_mat > .Machine$integer.max)) {
  stop("Nilai cacah melebihi batas integer 32-bit R.")
}

storage.mode(raw_mat) <- "integer"
stopifnot(is.integer(raw_mat))

lib_sizes <- colSums(raw_mat)
if (any(lib_sizes <= 0)) {
  stop("Ditemukan sampel dengan total pembacaan nol: ", paste(names(lib_sizes)[lib_sizes <= 0], collapse = ", "))
}
cat(sprintf(
  "QC Matriks Mentah GSE94892: %d gen x %d sampel | Library size (juta reads) min=%.2f, median=%.2f, max=%.2f\n",
  nrow(raw_mat), ncol(raw_mat),
  min(lib_sizes) / 1e6, stats::median(lib_sizes) / 1e6, max(lib_sizes) / 1e6
))

# Ekstrak metadata klinis dari header series_matrix tanpa bergantung pada paket GEOquery.
parse_series_matrix_metadata <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  header_lines <- character()
  repeat {
    chunk <- readLines(con, n = 200L, warn = FALSE)
    if (length(chunk) == 0L) break
    stop_idx <- which(startsWith(chunk, "!series_matrix_table_begin"))
    if (length(stop_idx) > 0L) {
      header_lines <- c(header_lines, chunk[seq_len(stop_idx[1] - 1L)])
      break
    }
    header_lines <- c(header_lines, chunk)
  }

  split_fields <- function(line) {
    vals <- trimws(strsplit(line, "\t", fixed = TRUE)[[1]][-1])
    trimws(gsub('^"|"$', "", vals))
  }

  acc_lines <- header_lines[startsWith(header_lines, "!Sample_geo_accession\t")]
  if (length(acc_lines) != 1L) {
    stop("Baris !Sample_geo_accession tidak ditemukan secara unik di series_matrix.")
  }
  sample_ids <- split_fields(acc_lines[1])

  char_lines <- header_lines[startsWith(header_lines, "!Sample_characteristics_ch1\t")]
  disease_idx <- which(vapply(char_lines, function(ln) {
    vals <- split_fields(ln)
    length(vals) == length(sample_ids) && all(grepl("^disease[^:]*:", vals, ignore.case = TRUE))
  }, logical(1)))

  if (length(disease_idx) != 1L) {
    prefixes <- unique(vapply(char_lines, function(ln) {
      sub(":.*$", "", split_fields(ln)[1])
    }, character(1)))
    stop(
      "Baris karakteristik 'disease:' tidak ditemukan secara unik. Kunci tersedia: ",
      paste(prefixes, collapse = ", ")
    )
  }

  disease_raw <- trimws(sub("^[^:]+:\\s*", "", split_fields(char_lines[disease_idx[1]])))
  disease_norm <- tolower(gsub("[[:space:]_-]+", " ", disease_raw))

  clinical_subtype <- rep(NA_character_, length(disease_norm))
  clinical_subtype[grepl("^(df|dengue fever(\\s*\\(df\\))?)$", disease_norm)] <- "DF"
  clinical_subtype[grepl("^(dhf|dengue ha?emorrhagic fever(\\s*\\(dhf\\))?)$", disease_norm)] <- "DHF"
  clinical_subtype[grepl("^(dss|dengue shock syndrome(\\s*\\(dss\\))?)$", disease_norm)] <- "DSS"
  clinical_subtype[grepl("^(ofi|other febrile illness(\\s*\\(ofi\\))?)$", disease_norm)] <- "OFI"

  if (anyNA(clinical_subtype)) {
    stop(
      "Label penyakit belum dikenali pada series_matrix: ",
      paste(unique(disease_raw[is.na(clinical_subtype)]), collapse = ", ")
    )
  }

  data.frame(
    sample_id = sample_ids,
    disease_raw = disease_raw,
    clinical_subtype = clinical_subtype,
    stringsAsFactors = FALSE
  )
}

coldata_all <- parse_series_matrix_metadata(matrix_file)
subtype_counts <- as.integer(table(factor(coldata_all$clinical_subtype, levels = c("DF", "DHF", "DSS", "OFI"))))
names(subtype_counts) <- c("DF", "DHF", "DSS", "OFI")
cat("Distribusi kohort GSE94892 (n =", nrow(coldata_all), "):",
    paste(names(subtype_counts), subtype_counts, sep = "=", collapse = ", "), "\n")

if (!identical(unname(subtype_counts), c(7L, 9L, 15L, 8L))) {
  stop(
    "Distribusi subtipe klinis tidak sesuai verifikasi GSE94892 (harapan DF=7, DHF=9, DSS=15, OFI=8): ",
    paste(names(subtype_counts), subtype_counts, sep = "=", collapse = ", ")
  )
}

# Keluarkan kontrol non-dengue (OFI) agar kontras utama hanya membandingkan keparahan dengue.
coldata <- coldata_all[coldata_all$clinical_subtype != "OFI", c("sample_id", "clinical_subtype"), drop = FALSE]
coldata$clinical_subtype <- factor(coldata$clinical_subtype, levels = c("DF", "DHF", "DSS"))
coldata$severity_group <- factor(
  ifelse(coldata$clinical_subtype == "DF", "Mild_Dengue", "Severe_Dengue"),
  levels = c("Mild_Dengue", "Severe_Dengue")
)
rownames(coldata) <- coldata$sample_id

if (!all(rownames(coldata) %in% colnames(raw_mat))) {
  missing_gsm <- setdiff(rownames(coldata), colnames(raw_mat))
  stop("Sampel metadata tidak ditemukan pada matriks cacah: ", paste(missing_gsm, collapse = ", "))
}

count_mat <- raw_mat[, rownames(coldata), drop = FALSE]
stopifnot(
  identical(colnames(count_mat), rownames(coldata)),
  ncol(count_mat) == 31L,
  sum(coldata$severity_group == "Severe_Dengue") == 24L,
  sum(coldata$severity_group == "Mild_Dengue") == 7L
)

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = coldata,
  design = ~ severity_group
)
dds$severity_group <- stats::relevel(dds$severity_group, ref = "Mild_Dengue")

# Ikuti ukuran kelompok terkecil (DF, n = 7) untuk pra-penyaringan gen bercacah sangat rendah.
min_group_n <- min(as.integer(table(coldata$severity_group)))
keep_genes <- rowSums(counts(dds) >= 10L) >= min_group_n
dds <- dds[keep_genes, ]
cat(sprintf("Pra-penyaringan (count >= 10 pada >= %d sampel): %d dari %d gen lolos\n",
            min_group_n, nrow(dds), nrow(count_mat)))

dds <- DESeq(dds)

coef_name <- "severity_group_Severe_Dengue_vs_Mild_Dengue"
if (!(coef_name %in% resultsNames(dds))) {
  stop("Koefisien DESeq2 yang diharapkan tidak ditemukan: ", paste(resultsNames(dds), collapse = ", "))
}

# Kirim res_raw ke lfcShrink agar independent filtering alpha = 0.05 tetap terjaga.
res_raw <- results(
  dds,
  contrast = c("severity_group", "Severe_Dengue", "Mild_Dengue"),
  alpha = 0.05
)
res_shrunk <- lfcShrink(dds, coef = coef_name, res = res_raw, type = "apeglm")
stopifnot(identical(rownames(res_shrunk), rownames(res_raw)))

entrez_ids <- rownames(res_shrunk)
mapped_symbol <- unname(as.character(AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = entrez_ids,
  column = "SYMBOL",
  keytype = "ENTREZID",
  multiVals = "first"
)))
mapped_name <- unname(as.character(AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = entrez_ids,
  column = "GENENAME",
  keytype = "ENTREZID",
  multiVals = "first"
)))
stopifnot(length(mapped_symbol) == length(entrez_ids), length(mapped_name) == length(entrez_ids))

# shortcut: pemetaan mengandalkan org.Hs.eg.db lokal; jika banyak Entrez GRCh38.p13 tidak terpetakan, tambahkan fallback Human.GRCh38.p13.annot.tsv.gz.
deseq_full <- data.frame(
  gene_id = entrez_ids,
  gene_symbol = trimws(mapped_symbol),
  gene_name = trimws(mapped_name),
  baseMean = as.numeric(res_shrunk$baseMean),
  log2FoldChange = as.numeric(res_shrunk$log2FoldChange),
  log2FoldChange_raw = as.numeric(res_raw$log2FoldChange),
  lfcSE = as.numeric(res_shrunk$lfcSE),
  stat_wald = as.numeric(res_raw$stat),
  pvalue = as.numeric(res_shrunk$pvalue),
  padj = as.numeric(res_shrunk$padj),
  stringsAsFactors = FALSE
)

# Pengaman batas bawah 1e-300 mencegah -log10(0) menghasilkan Inf pada Volcano Plot.
deseq_full$neg_log10_padj <- -log10(pmax(deseq_full$padj, 1e-300))

valid_row <- !is.na(deseq_full$padj) &
  !is.na(deseq_full$log2FoldChange) &
  !is.na(deseq_full$gene_symbol) &
  nzchar(deseq_full$gene_symbol) &
  !grepl("^[0-9]+$", deseq_full$gene_symbol)

deseq_valid <- deseq_full[valid_row, , drop = FALSE]

# Deduplikasi simbol HGNC secara deterministik: padj terkecil, lalu baseMean terbesar, lalu gene_id.
ord_idx <- order(deseq_valid$padj, -deseq_valid$baseMean, deseq_valid$gene_id)
deseq_valid <- deseq_valid[ord_idx, , drop = FALSE]
n_dup_hgnc <- sum(duplicated(deseq_valid$gene_symbol))
deseq_results <- deseq_valid[!duplicated(deseq_valid$gene_symbol), , drop = FALSE]
rownames(deseq_results) <- NULL

n_up <- sum(deseq_results$padj < 0.05 & deseq_results$log2FoldChange >= 1)
n_down <- sum(deseq_results$padj < 0.05 & deseq_results$log2FoldChange <= -1)
n_deg <- n_up + n_down
cat(sprintf(
  "Pemetaan HGNC & DEG: %d gen teruji -> %d simbol HGNC unik (duplikat dibuang: %d) | DEG (|log2FC|>=1, padj<0.05): %d total (Up=%d, Down=%d)\n",
  nrow(deseq_full), nrow(deseq_results), n_dup_hgnc, n_deg, n_up, n_down
))
if (n_deg < 25L) {
  warning("Jumlah DEG signifikan di bawah 25; pertimbangkan strategi fallback Bab 7.3 untuk masukan PPI.")
}

# Gunakan blind = FALSE agar transformasi VST memperhitungkan desain eksperimen keparahan dengue.
vsd <- vst(dds, blind = FALSE)
vst_all <- as.matrix(SummarizedExperiment::assay(vsd))
storage.mode(vst_all) <- "double"

gene_vars <- apply(vst_all, 1, stats::var)
pos_var_idx <- which(is.finite(gene_vars) & gene_vars > 0)
ntop_pca <- min(500L, length(pos_var_idx))
top_var_idx <- pos_var_idx[order(gene_vars[pos_var_idx], decreasing = TRUE)[seq_len(ntop_pca)]]

# Gunakan scale. = FALSE sesuai DESeq2::plotPCA karena variansi telah distabilkan oleh VST.
pca_fit <- stats::prcomp(t(vst_all[top_var_idx, rownames(coldata), drop = FALSE]), center = TRUE, scale. = FALSE)
percent_var <- as.numeric(round(100 * (pca_fit$sdev^2 / sum(pca_fit$sdev^2))[1:2], 1))

pca_df <- data.frame(
  sample_id = rownames(coldata),
  PC1 = as.numeric(pca_fit$x[, 1]),
  PC2 = as.numeric(pca_fit$x[, 2]),
  severity_group = coldata$severity_group,
  clinical_subtype = coldata$clinical_subtype,
  stringsAsFactors = FALSE
)
pca_data <- list(pca_df = pca_df, percent_var = percent_var)
cat(sprintf("PCA VST (ntop=%d): PC1=%.1f%%, PC2=%.1f%%\n", ntop_pca, percent_var[1], percent_var[2]))

top100_n <- min(100L, nrow(deseq_results))
top100_genes <- deseq_results[seq_len(top100_n), , drop = FALSE]
vst_mat <- vst_all[top100_genes$gene_id, rownames(coldata), drop = FALSE]
rownames(vst_mat) <- top100_genes$gene_symbol

# Pastikan coldata berupa data.frame dasar R (bukan S4Vectors::DataFrame) agar bebas Bioconductor di app.R.
coldata_plain <- data.frame(
  sample_id = as.character(coldata$sample_id),
  severity_group = coldata$severity_group,
  clinical_subtype = coldata$clinical_subtype,
  row.names = rownames(coldata),
  stringsAsFactors = FALSE
)
heatmap_bundle <- list(vst_mat = vst_mat, coldata = coldata_plain)

rds_deseq <- file.path("data_processed", "deseq_results.rds")
rds_pca <- file.path("data_processed", "pca_data.rds")
rds_heatmap <- file.path("data_processed", "heatmap_bundle.rds")

saveRDS(deseq_results, rds_deseq, compress = "xz")
saveRDS(pca_data, rds_pca, compress = "xz")
saveRDS(heatmap_bundle, rds_heatmap, compress = "xz")

# Verifikasi kontrak skema 3 berkas .rds (Bab 6.2) dari disk sebelum ekspor grafik.
verify_bagian_a_rds <- function(deseq_path, pca_path, hm_path) {
  d <- readRDS(deseq_path)
  p <- readRDS(pca_path)
  h <- readRDS(hm_path)

  req_deseq_cols <- c(
    "gene_id", "gene_symbol", "gene_name", "baseMean",
    "log2FoldChange", "log2FoldChange_raw", "lfcSE",
    "stat_wald", "pvalue", "padj", "neg_log10_padj"
  )
  req_pca_cols <- c("sample_id", "PC1", "PC2", "severity_group", "clinical_subtype")

  stopifnot(
    identical(class(d), "data.frame"),
    !isS4(d),
    identical(names(d), req_deseq_cols),
    nrow(d) > 0L,
    !anyNA(d$gene_symbol),
    !anyDuplicated(d$gene_symbol),
    !any(grepl("^[0-9]+$", d$gene_symbol)),
    all(is.finite(d$neg_log10_padj)),
    all(is.finite(d$log2FoldChange)),
    all(is.finite(d$padj)),
    file.info(deseq_path)$size < 4 * 1024^2,

    is.list(p),
    !isS4(p),
    identical(names(p), c("pca_df", "percent_var")),
    identical(class(p$pca_df), "data.frame"),
    identical(names(p$pca_df), req_pca_cols),
    nrow(p$pca_df) == 31L,
    is.numeric(p$percent_var),
    length(p$percent_var) == 2L,
    all(is.finite(p$percent_var)),
    file.info(pca_path)$size < 50 * 1024,

    is.list(h),
    !isS4(h),
    identical(names(h), c("vst_mat", "coldata")),
    is.matrix(h$vst_mat),
    is.numeric(h$vst_mat),
    nrow(h$vst_mat) == 100L,
    ncol(h$vst_mat) == 31L,
    !anyDuplicated(rownames(h$vst_mat)),
    all(is.finite(h$vst_mat)),
    identical(class(h$coldata), "data.frame"),
    !isS4(h$coldata),
    identical(colnames(h$vst_mat), rownames(h$coldata)),
    file.info(hm_path)$size < 150 * 1024
  )

  cat(sprintf(
    "Kontrak 3 berkas .rds lulus: deseq=%.1f KB, pca=%.1f KB, heatmap=%.1f KB\n",
    file.info(deseq_path)$size / 1024,
    file.info(pca_path)$size / 1024,
    file.info(hm_path)$size / 1024
  ))
}

verify_bagian_a_rds(rds_deseq, rds_pca, rds_heatmap)

col_navy <- "#142B44"
col_crimson <- "#9B2226"
col_grey <- "#8B96A0"
col_amber <- "#D97706"

fig01_path <- file.path("figures", "fig01_pca_vst.png")
p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = severity_group, shape = clinical_subtype)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.4) +
  geom_point(size = 3.4, alpha = 0.9) +
  scale_color_manual(
    name = "Kelompok Keparahan",
    values = c(Mild_Dengue = col_navy, Severe_Dengue = col_crimson),
    labels = c(Mild_Dengue = "Dengue Ringan (DF)", Severe_Dengue = "Dengue Berat (DHF/DSS)")
  ) +
  scale_shape_manual(
    name = "Subtipe Klinis",
    values = c(DF = 16, DHF = 17, DSS = 15)
  ) +
  labs(
    title = "Plot PCA Profil Transkriptomik PBMC Pasien Dengue",
    subtitle = sprintf(
      "GSE94892 | Transformasi VST (Top %d gen bervariansi tertinggi) | n = 31 (24 Berat: 9 DHF, 15 DSS; 7 Ringan: DF)",
      ntop_pca
    ),
    x = sprintf("PC1 (%.1f%% Variansi)", percent_var[1]),
    y = sprintf("PC2 (%.1f%% Variansi)", percent_var[2])
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", color = col_navy),
    plot.subtitle = element_text(size = 9, color = "#475569"),
    legend.position = "bottom",
    legend.box = "vertical",
    panel.grid.minor = element_blank()
  )

ggsave(fig01_path, plot = p_pca, width = 7.5, height = 5.8, dpi = 300, bg = "white")

fig02_path <- file.path("figures", "fig02_volcano_deseq2.png")
volcano_df <- deseq_results
volcano_df$regulasi <- ifelse(
  volcano_df$padj < 0.05 & volcano_df$log2FoldChange >= 1, "Up-regulated",
  ifelse(volcano_df$padj < 0.05 & volcano_df$log2FoldChange <= -1, "Down-regulated", "Tidak Signifikan")
)
volcano_df$regulasi <- factor(
  volcano_df$regulasi,
  levels = c("Up-regulated", "Down-regulated", "Tidak Signifikan")
)

# Pilih 10 sampai 14 gen imun ekstrem (berimbang Up dan Down bila tersedia) untuk label ggrepel.
up_sig <- volcano_df[volcano_df$regulasi == "Up-regulated", , drop = FALSE]
down_sig <- volcano_df[volcano_df$regulasi == "Down-regulated", , drop = FALSE]
label_df <- rbind(utils::head(up_sig, 7L), utils::head(down_sig, 7L))
if (nrow(label_df) < 10L && n_deg > nrow(label_df)) {
  sig_all <- volcano_df[volcano_df$regulasi != "Tidak Signifikan", , drop = FALSE]
  rem <- sig_all[!(sig_all$gene_symbol %in% label_df$gene_symbol), , drop = FALSE]
  label_df <- rbind(label_df, utils::head(rem, min(12L - nrow(label_df), nrow(rem))))
}

p_volcano <- ggplot() +
  geom_point(
    data = volcano_df[volcano_df$regulasi == "Tidak Signifikan", , drop = FALSE],
    aes(x = log2FoldChange, y = neg_log10_padj, color = regulasi),
    size = 1.2, alpha = 0.45
  ) +
  geom_point(
    data = volcano_df[volcano_df$regulasi != "Tidak Signifikan", , drop = FALSE],
    aes(x = log2FoldChange, y = neg_log10_padj, color = regulasi),
    size = 1.8, alpha = 0.85
  ) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "#475569", linewidth = 0.45) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#475569", linewidth = 0.45) +
  scale_color_manual(
    name = "Status Regulasi",
    values = c(
      "Up-regulated" = col_crimson,
      "Down-regulated" = col_navy,
      "Tidak Signifikan" = col_grey
    )
  ) +
  labs(
    title = "Volcano Plot Ekspresi Gen Diferensial Dengue Berat vs Ringan",
    subtitle = sprintf(
      "GSE94892 (N = %d gen HGNC unik) | Ambang: |log2FC| >= 1, padj < 0,05 | Up = %d, Down = %d",
      nrow(volcano_df), n_up, n_down
    ),
    x = "log2 Fold Change (Severe_Dengue vs Mild_Dengue, apeglm)",
    y = "-log10(padj)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", color = col_navy),
    plot.subtitle = element_text(size = 9, color = "#475569"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

if (nrow(label_df) > 0L) {
  p_volcano <- p_volcano + ggrepel::geom_text_repel(
    data = label_df,
    aes(x = log2FoldChange, y = neg_log10_padj, label = gene_symbol, color = regulasi),
    size = 3.0,
    fontface = "italic",
    box.padding = 0.35,
    point.padding = 0.2,
    max.overlaps = Inf,
    show.legend = FALSE,
    seed = 2026
  )
}

ggsave(fig02_path, plot = p_volcano, width = 8.0, height = 6.0, dpi = 300, bg = "white")

fig03_path <- file.path("figures", "fig03_heatmap_top30.png")
hm_n <- min(30L, nrow(vst_mat))
hm_mat <- vst_mat[seq_len(hm_n), , drop = FALSE]

# Saring baris bervariansi nol agar penskalaan Z-score per baris tidak menghasilkan NaN.
hm_sd <- apply(hm_mat, 1, stats::sd)
hm_mat <- hm_mat[is.finite(hm_sd) & hm_sd > 0, , drop = FALSE]
stopifnot(nrow(hm_mat) >= 2L)

hm_ann_col <- data.frame(
  Subtipe = coldata_plain$clinical_subtype,
  Keparahan = coldata_plain$severity_group,
  row.names = rownames(coldata_plain),
  stringsAsFactors = FALSE
)
hm_ann_colors <- list(
  Keparahan = c(Mild_Dengue = col_navy, Severe_Dengue = col_crimson),
  Subtipe = c(DF = col_navy, DHF = col_amber, DSS = col_crimson)
)

# Batas breaks simetris mencakup nilai ekstrem aktual agar Z = 0 tepat di putih tanpa sel abu-abu NA.
hm_palette <- grDevices::colorRampPalette(c(col_navy, "#F7F7F7", col_crimson))(101)
hm_z_check <- t(scale(t(hm_mat)))
z_lim <- max(2.5, ceiling(max(abs(hm_z_check), na.rm = TRUE) * 2) / 2)
hm_breaks <- seq(-z_lim, z_lim, length.out = 102)

grDevices::png(fig03_path, width = 2850, height = 2400, res = 300)
tryCatch(
  pheatmap::pheatmap(
    mat = hm_mat,
    scale = "row",
    color = hm_palette,
    breaks = hm_breaks,
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    clustering_method = "ward.D2",
    annotation_col = hm_ann_col,
    annotation_colors = hm_ann_colors,
    border_color = NA,
    fontsize = 9,
    fontsize_row = 8,
    fontsize_col = 7,
    angle_col = 45,
    main = sprintf("Clustered Heatmap Top-%d DEG PBMC Pasien Dengue (Row Z-Score VST)", nrow(hm_mat))
  ),
  finally = grDevices::dev.off()
)

fig_paths <- c(fig01_path, fig02_path, fig03_path)
stopifnot(all(file.exists(fig_paths)), all(file.info(fig_paths)$size > 0))
cat("Bagian A selesai. Grafik 300 DPI tersimpan di:", paste(fig_paths, collapse = ", "), "\n")

# Bagian B: Jaringan PPI STRINGdb v12.0 & igraph (Anggota 2)
# Diisi pada cabang feat/ppi-network setelah Bagian A dan data_processed/deseq_results.rds ter-merge ke main.
