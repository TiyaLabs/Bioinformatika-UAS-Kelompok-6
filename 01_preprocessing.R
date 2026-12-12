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

required_pkgs_b <- c("STRINGdb", "igraph", "dplyr", "tidyr", "ggplot2", "ggrepel", "gridExtra")
missing_pkgs_b <- required_pkgs_b[!vapply(required_pkgs_b, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs_b) > 0L) {
  stop(
    "Paket R Bagian B belum terpasang: ", paste(missing_pkgs_b, collapse = ", "),
    ". Pasang paket CRAN dengan install.packages() dan Bioconductor dengan BiocManager::install()."
  )
}

suppressPackageStartupMessages({
  library(STRINGdb)
  library(igraph)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(gridExtra)
})

set.seed(2026)
options(timeout = max(600, getOption("timeout")))

string_cache_dir <- file.path("data_raw", "string_cache")
dir.create(string_cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("data_processed", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

# Pra-unduh berkas cache STRING v12.0 secara biner agar STRINGdb::downloadAbsentFile tidak korup di Windows.
download_string_cache_if_missing <- function(url, dest, max_tries = 3L) {
  if (file.exists(dest) && isTRUE(file.info(dest)$size > 0)) {
    return(invisible(dest))
  }
  tmp <- paste0(dest, ".part")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  for (attempt in seq_len(max_tries)) {
    ok <- tryCatch({
      st <- utils::download.file(url = url, destfile = tmp, mode = "wb", quiet = FALSE)
      st == 0L && file.exists(tmp) && isTRUE(file.info(tmp)$size > 0)
    }, error = function(e) {
      message("Percobaan unduh STRING ke-", attempt, " gagal: ", conditionMessage(e))
      FALSE
    })
    if (ok) {
      if (!file.rename(tmp, dest)) stop("Gagal memindahkan berkas cache STRING ke: ", dest)
      return(invisible(dest))
    }
    Sys.sleep(2 * attempt)
  }
  stop("Gagal mengunduh berkas cache STRING dari: ", url)
}

# Baca langsung keluaran Bagian A dari disk agar kontrak antarmuka Bagian A -> Bagian B selalu eksplisit.
deseq_path_b <- file.path("data_processed", "deseq_results.rds")
if (!file.exists(deseq_path_b)) {
  stop("Berkas data_processed/deseq_results.rds tidak ditemukan; jalankan Bagian A terlebih dahulu.")
}
deseq_for_ppi <- readRDS(deseq_path_b)

req_cols_in <- c("gene_symbol", "gene_name", "baseMean", "log2FoldChange", "padj")
if (!all(req_cols_in %in% names(deseq_for_ppi))) {
  stop("Kolom wajib tidak lengkap di deseq_results.rds: ",
       paste(setdiff(req_cols_in, names(deseq_for_ppi)), collapse = ", "))
}

deg_sig_all <- deseq_for_ppi[
  !is.na(deseq_for_ppi$padj) &
    !is.na(deseq_for_ppi$log2FoldChange) &
    deseq_for_ppi$padj < 0.05 &
    abs(deseq_for_ppi$log2FoldChange) >= 1 &
    !is.na(deseq_for_ppi$gene_symbol) &
    nzchar(deseq_for_ppi$gene_symbol) &
    !grepl("^[0-9]+$", deseq_for_ppi$gene_symbol),
  ,
  drop = FALSE
]
deg_sig_all <- deg_sig_all[order(deg_sig_all$padj, -deg_sig_all$baseMean, deg_sig_all$gene_symbol), , drop = FALSE]
deg_sig_all <- deg_sig_all[!duplicated(deg_sig_all$gene_symbol), , drop = FALSE]
n_deg_total_ppi <- nrow(deg_sig_all)

# Batasi masukan PPI pada Top 300 DEG ber-padj terkecil saat DEG > 300 agar graf tidak menjadi hairball.
max_ppi_genes <- 300L
deg_ppi_input <- if (n_deg_total_ppi > max_ppi_genes) {
  utils::head(deg_sig_all, max_ppi_genes)
} else {
  deg_sig_all
}
deg_ppi_input$direction <- ifelse(deg_ppi_input$log2FoldChange >= 1, "Up-regulated", "Down-regulated")
rownames(deg_ppi_input) <- NULL

n_input_up <- sum(deg_ppi_input$direction == "Up-regulated")
n_input_down <- sum(deg_ppi_input$direction == "Down-regulated")
cat(sprintf(
  "Seleksi Masukan PPI (B1): %d dari %d DEG signifikan dipilih (Up=%d, Down=%d, padj maks=%.3e)\n",
  nrow(deg_ppi_input), n_deg_total_ppi, n_input_up, n_input_down, max(deg_ppi_input$padj)
))

string_cache_urls <- c(
  "https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz",
  "https://stringdb-downloads.org/download/protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz",
  "https://stringdb-downloads.org/download/stream/protein.links.v12.0/9606.protein.links.v12.0.min400.txt.gz"
)
for (u in string_cache_urls) {
  download_string_cache_if_missing(u, file.path(string_cache_dir, basename(u)))
}

string_db <- STRINGdb::STRINGdb$new(
  version = "12.0",
  species = 9606,
  score_threshold = 400,
  network_type = "full",
  input_directory = string_cache_dir
)

mapped_raw <- string_db$map(deg_ppi_input, "gene_symbol", removeUnmappedRows = TRUE, quiet = TRUE)
mapped_raw <- mapped_raw[!is.na(mapped_raw$STRING_id) & nzchar(mapped_raw$STRING_id), , drop = FALSE]
mapped_raw <- mapped_raw[order(mapped_raw$padj, -mapped_raw$baseMean, mapped_raw$gene_symbol, mapped_raw$STRING_id), , drop = FALSE]
mapped_df <- mapped_raw[!duplicated(mapped_raw$gene_symbol) & !duplicated(mapped_raw$STRING_id), , drop = FALSE]
rownames(mapped_df) <- NULL

mapping_rate_pct <- round(100 * nrow(mapped_df) / nrow(deg_ppi_input), 1)
unmapped_syms <- setdiff(deg_ppi_input$gene_symbol, mapped_df$gene_symbol)
n_unmapped_ig <- sum(grepl("^IG[HKL][VDJCGAME]", unmapped_syms))
n_unmapped_loc <- sum(grepl("^LOC[0-9]", unmapped_syms))
cat(sprintf(
  "Pemetaan STRING v12.0 (B2): %d/%d simbol HGNC terpetakan unik 1-ke-1 (%.1f%%) | Tak terpetakan: %d (segmen IG=%d, LOC=%d)\n",
  nrow(mapped_df), nrow(deg_ppi_input), mapping_rate_pct, length(unmapped_syms), n_unmapped_ig, n_unmapped_loc
))

interactions_raw <- string_db$get_interactions(mapped_df$STRING_id)
interactions_raw <- interactions_raw[
  !is.na(interactions_raw$combined_score) &
    interactions_raw$combined_score >= 400 &
    interactions_raw$from %in% mapped_df$STRING_id &
    interactions_raw$to %in% mapped_df$STRING_id,
  ,
  drop = FALSE
]

id_to_symbol <- stats::setNames(mapped_df$gene_symbol, mapped_df$STRING_id)
edges_raw_df <- data.frame(
  a = unname(id_to_symbol[interactions_raw$from]),
  b = unname(id_to_symbol[interactions_raw$to]),
  combined_score = as.numeric(interactions_raw$combined_score),
  stringsAsFactors = FALSE
)
# Hapus self-loop dan satukan sisi bolak-balik (A-B / B-A) dengan skor maksimum.
edges_raw_df <- edges_raw_df[!is.na(edges_raw_df$a) & !is.na(edges_raw_df$b) & edges_raw_df$a != edges_raw_df$b, , drop = FALSE]
edges_raw_df$from_symbol <- pmin(edges_raw_df$a, edges_raw_df$b)
edges_raw_df$to_symbol <- pmax(edges_raw_df$a, edges_raw_df$b)

edges_full_df <- edges_raw_df %>%
  dplyr::group_by(from_symbol, to_symbol) %>%
  dplyr::summarise(combined_score = max(combined_score), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(combined_score), from_symbol, to_symbol) %>%
  as.data.frame(stringsAsFactors = FALSE)

# Pertahankan nama kolom skor sebagai combined_score (bukan weight) agar igraph tidak menafsirkannya sebagai jarak.
vertex_meta <- data.frame(
  gene_symbol = mapped_df$gene_symbol,
  string_id = mapped_df$STRING_id,
  gene_name = mapped_df$gene_name,
  log2FoldChange = as.numeric(mapped_df$log2FoldChange),
  padj = as.numeric(mapped_df$padj),
  direction = mapped_df$direction,
  stringsAsFactors = FALSE
)

g_full <- igraph::graph_from_data_frame(d = edges_full_df, directed = FALSE, vertices = vertex_meta)
stopifnot(igraph::is_simple(g_full))

comp_full <- igraph::components(g_full)
lcc_id <- which.max(comp_full$csize)
g_lcc <- igraph::induced_subgraph(g_full, which(comp_full$membership == lcc_id))
stopifnot(igraph::is_simple(g_lcc), igraph::is_connected(g_lcc))

n_nodes_full <- igraph::vcount(g_full)
n_edges_full <- igraph::ecount(g_full)
n_isolated_full <- sum(igraph::degree(g_full) == 0L)
n_connected_full <- n_nodes_full - n_isolated_full
n_nodes_lcc <- igraph::vcount(g_lcc)
n_edges_lcc <- igraph::ecount(g_lcc)
density_lcc <- as.numeric(igraph::edge_density(g_lcc, loops = FALSE))
lcc_coverage_mapped_pct <- round(100 * n_nodes_lcc / n_nodes_full, 1)
lcc_coverage_connected_pct <- round(100 * n_nodes_lcc / max(1L, n_connected_full), 1)
lcc_edge_coverage_pct <- round(100 * n_edges_lcc / max(1L, n_edges_full), 1)

# Pakai weights = NA karena combined_score adalah kemiripan (makin tinggi makin kuat), bukan jarak lintasan.
deg_lcc <- as.integer(igraph::degree(g_lcc))
bet_raw <- as.numeric(igraph::betweenness(g_lcc, directed = FALSE, weights = NA, normalized = FALSE))
bet_norm <- as.numeric(igraph::betweenness(g_lcc, directed = FALSE, weights = NA, normalized = TRUE))
clo_lcc <- as.numeric(igraph::closeness(g_lcc, weights = NA, normalized = TRUE))

q75_degree <- as.numeric(stats::quantile(deg_lcc, probs = 0.75, names = FALSE))
q75_betweenness <- as.numeric(stats::quantile(bet_raw, probs = 0.75, names = FALSE))

node_role_lcc <- ifelse(
  deg_lcc >= q75_degree & bet_raw >= q75_betweenness, "Hub & Bottleneck",
  ifelse(
    deg_lcc >= q75_degree, "Hub",
    ifelse(bet_raw >= q75_betweenness, "Bottleneck", "Perifer")
  )
)

# Kunci seed tepat sebelum Fruchterman-Reingold agar koordinat PDF dan R Shiny identik.
set.seed(2026)
fr_coords <- igraph::layout_with_fr(g_lcc, weights = NA)

nodes_df <- data.frame(
  string_id = as.character(igraph::V(g_lcc)$string_id),
  gene_symbol = as.character(igraph::V(g_lcc)$name),
  gene_name = as.character(igraph::V(g_lcc)$gene_name),
  log2FoldChange = as.numeric(igraph::V(g_lcc)$log2FoldChange),
  padj = as.numeric(igraph::V(g_lcc)$padj),
  direction = as.character(igraph::V(g_lcc)$direction),
  degree = deg_lcc,
  betweenness = bet_raw,
  betweenness_norm = bet_norm,
  closeness = clo_lcc,
  node_role = as.character(node_role_lcc),
  layout_x = as.numeric(fr_coords[, 1]),
  layout_y = as.numeric(fr_coords[, 2]),
  stringsAsFactors = FALSE
)
nodes_df <- nodes_df[order(-nodes_df$degree, -nodes_df$betweenness, nodes_df$padj, nodes_df$gene_symbol), , drop = FALSE]
rownames(nodes_df) <- NULL

edges_lcc_raw <- igraph::as_data_frame(g_lcc, what = "edges")
edges_df <- data.frame(
  from_symbol = pmin(as.character(edges_lcc_raw$from), as.character(edges_lcc_raw$to)),
  to_symbol = pmax(as.character(edges_lcc_raw$from), as.character(edges_lcc_raw$to)),
  combined_score = as.numeric(edges_lcc_raw$combined_score),
  stringsAsFactors = FALSE
)
edges_df <- edges_df[order(-edges_df$combined_score, edges_df$from_symbol, edges_df$to_symbol), , drop = FALSE]
rownames(edges_df) <- NULL

n_edges_high_conf_700 <- sum(edges_df$combined_score >= 700)
n_hub_bottleneck <- sum(nodes_df$node_role == "Hub & Bottleneck")
n_hub_only <- sum(nodes_df$node_role == "Hub")
n_bottleneck_only <- sum(nodes_df$node_role == "Bottleneck")
n_perifer <- sum(nodes_df$node_role == "Perifer")

cat(sprintf(
  "Topologi LCC (B3-B4): V=%d (%.1f%% terpetakan, %.1f%% terhubung), E=%d (E>=700: %d), D=%.4f | Q75 deg=%.2f, bet=%.2f | Peran: Core=%d, Hub=%d, Bottleneck=%d, Perifer=%d\n",
  n_nodes_lcc, lcc_coverage_mapped_pct, lcc_coverage_connected_pct,
  n_edges_lcc, n_edges_high_conf_700, density_lcc, q75_degree, q75_betweenness,
  n_hub_bottleneck, n_hub_only, n_bottleneck_only, n_perifer
))

# Kurasi pemetaan 4 sumbu imunopatologi dengue (Bab 4.4) berbasis anotasi fungsional HGNC pada LCC.
axis_lookup <- list(
  "Aktivasi Neutrofil & NETs" = c(
    "CEACAM8", "LTF", "CTSG", "LCN2", "ELANE", "MMP8", "PGLYRP1", "DEFA4",
    "OLFM4", "AZU1", "DEFA1", "DEFA1B", "DEFA3", "PRTN3", "CEACAM6",
    "CXCR1", "CXCR2", "MS4A3", "ORM1", "MPO", "S100A8", "S100A9"
  ),
  "Pensinyalan Interferon (ISG)" = c(
    "IRF1", "SLC15A4", "STAT1", "ISG15", "MX1", "MX2", "IFI44L",
    "OAS1", "OAS2", "OAS3", "IFIT1", "IFIT3", "IRF7"
  ),
  "Badai Sitokin & Inflamasi" = c(
    "ITGAX", "CEBPB", "ZFP36", "NOD2", "HBEGF", "MAFB", "FOSL1",
    "CCR1", "NFKBIE", "OSM", "TNFRSF12A", "TNFRSF10C", "DUSP6",
    "IL6", "TNF", "IL1B", "CCL2", "CXCL10", "CD163"
  ),
  "Plasmablas & Memori Sel T" = c(
    "BCL6", "CD27", "SDC1", "CD79A", "MZB1", "TNFRSF17", "CD79B",
    "POU2AF1", "CD24", "TCF3", "TXNDC5", "LCP2", "IGLL5", "TNFRSF13B",
    "ITGAE", "S1PR1", "IGHV3-11", "DERL3", "BHLHA15", "BCL7A", "ITM2C",
    "JCHAIN", "IGHG1", "CDK1", "MKI67"
  )
)

assign_immune_axis <- function(symbols) {
  out <- rep("Lainnya / Sinyal Transkripsi", length(symbols))
  for (ax in names(axis_lookup)) {
    out[symbols %in% axis_lookup[[ax]]] <- ax
  }
  out
}

nodes_annotated <- nodes_df
nodes_annotated$immune_axis <- assign_immune_axis(nodes_annotated$gene_symbol)

top_hubs_df <- nodes_annotated %>%
  dplyr::arrange(dplyr::desc(degree), dplyr::desc(betweenness), padj, gene_symbol) %>%
  dplyr::slice_head(n = min(15L, nrow(nodes_annotated))) %>%
  dplyr::mutate(rank_hub = dplyr::row_number()) %>%
  dplyr::select(
    rank_hub, gene_symbol, gene_name, log2FoldChange, padj, direction,
    degree, betweenness, betweenness_norm, closeness, node_role, immune_axis
  ) %>%
  as.data.frame(stringsAsFactors = FALSE)

top_bottlenecks_df <- nodes_annotated %>%
  dplyr::arrange(dplyr::desc(betweenness), dplyr::desc(degree), padj, gene_symbol) %>%
  dplyr::slice_head(n = min(15L, nrow(nodes_annotated))) %>%
  dplyr::mutate(rank_bottleneck = dplyr::row_number()) %>%
  dplyr::select(
    rank_bottleneck, gene_symbol, gene_name, log2FoldChange, padj, direction,
    degree, betweenness, betweenness_norm, closeness, node_role, immune_axis
  ) %>%
  as.data.frame(stringsAsFactors = FALSE)

hub_rank_map <- stats::setNames(
  seq_len(nrow(nodes_annotated)),
  nodes_annotated$gene_symbol[order(-nodes_annotated$degree, -nodes_annotated$betweenness, nodes_annotated$padj, nodes_annotated$gene_symbol)]
)
bet_rank_map <- stats::setNames(
  seq_len(nrow(nodes_annotated)),
  nodes_annotated$gene_symbol[order(-nodes_annotated$betweenness, -nodes_annotated$degree, nodes_annotated$padj, nodes_annotated$gene_symbol)]
)

core_hub_bottleneck_df <- nodes_annotated %>%
  dplyr::filter(node_role == "Hub & Bottleneck") %>%
  dplyr::mutate(
    rank_hub = unname(hub_rank_map[gene_symbol]),
    rank_bottleneck = unname(bet_rank_map[gene_symbol])
  ) %>%
  dplyr::arrange(dplyr::desc(degree), dplyr::desc(betweenness), padj, gene_symbol) %>%
  dplyr::mutate(rank_core = dplyr::row_number()) %>%
  dplyr::select(
    rank_core, rank_hub, rank_bottleneck, gene_symbol, gene_name,
    log2FoldChange, padj, direction, degree, betweenness,
    betweenness_norm, closeness, node_role, immune_axis
  ) %>%
  as.data.frame(stringsAsFactors = FALSE)

axis_relevance <- c(
  "Aktivasi Neutrofil & NETs" = "Klaster hub padat granula neutrofil/NETs naik kuat pada DHF/DSS; relevan sebagai kandidat penanda risiko kerusakan endotel dan kebocoran plasma (SDG 3).",
  "Pensinyalan Interferon (ISG)" = "Regulator interferon IRF1 turun di DHF/DSS (lebih tinggi di DF) dan menduduki peran pure bottleneck jembatan antar-jalur; efektor ISG hilir (IFIT3, MX2, OAS3, ISG15) signifikan di luar potongan Top 300.",
  "Badai Sitokin & Inflamasi" = "Regulator mieloid dan pengendali inflamasi (ITGAX, CEBPB, ZFP36, NOD2, NFKBIE) turun di DHF/DSS dan mendominasi simpul bottleneck penghubung modul imun bawaan ke adaptif.",
  "Plasmablas & Memori Sel T" = "Penurunan represor BCL6 (bottleneck tertinggi) beriringan dengan lonjakan hub-bottleneck plasmablas (CD27, SDC1, CD79A, MZB1, TNFRSF17), konsisten dengan ekspansi sel plasma pada infeksi dengue berat."
)

axis_order <- names(axis_lookup)
axis_stats <- nodes_annotated %>%
  dplyr::filter(immune_axis %in% axis_order) %>%
  dplyr::group_by(immune_axis) %>%
  dplyr::summarise(
    n_lcc_genes = dplyr::n(),
    n_core_hub_bottleneck = sum(node_role == "Hub & Bottleneck"),
    n_hub_only = sum(node_role == "Hub"),
    n_bottleneck_only = sum(node_role == "Bottleneck"),
    n_up_lcc = sum(direction == "Up-regulated"),
    n_down_lcc = sum(direction == "Down-regulated"),
    core_genes = paste(gene_symbol[node_role == "Hub & Bottleneck"], collapse = ", "),
    key_lcc_genes = paste(gene_symbol[node_role != "Perifer"], collapse = ", "),
    .groups = "drop"
  )

pathway_summary_df <- data.frame(immune_axis = axis_order, stringsAsFactors = FALSE) %>%
  dplyr::left_join(axis_stats, by = "immune_axis") %>%
  tidyr::replace_na(list(
    n_lcc_genes = 0L, n_core_hub_bottleneck = 0L, n_hub_only = 0L,
    n_bottleneck_only = 0L, n_up_lcc = 0L, n_down_lcc = 0L,
    core_genes = "", key_lcc_genes = ""
  )) %>%
  dplyr::mutate(
    core_genes = ifelse(nzchar(core_genes), core_genes, "Tidak ada di irisan Core"),
    key_lcc_genes = ifelse(nzchar(key_lcc_genes), key_lcc_genes, "Tidak ada non-perifer"),
    dominant_direction = ifelse(
      n_up_lcc > n_down_lcc, "Up-regulated di DHF/DSS",
      ifelse(n_down_lcc > n_up_lcc, "Down-regulated di DHF/DSS (lebih tinggi di DF)", "Campuran")
    ),
    clinical_relevance = unname(axis_relevance[immune_axis])
  ) %>%
  as.data.frame(stringsAsFactors = FALSE)

graph_stats <- list(
  string_version = "12.0",
  species_taxon = 9606L,
  network_type = "full",
  score_threshold = 400L,
  n_deg_total = as.integer(n_deg_total_ppi),
  n_deg_input = as.integer(nrow(deg_ppi_input)),
  n_deg_input_up = as.integer(n_input_up),
  n_deg_input_down = as.integer(n_input_down),
  n_mapped = as.integer(nrow(mapped_df)),
  n_unmapped = as.integer(length(unmapped_syms)),
  mapping_rate_pct = mapping_rate_pct,
  n_nodes_full = as.integer(n_nodes_full),
  n_edges_full = as.integer(n_edges_full),
  n_components = as.integer(comp_full$no),
  n_isolated_full = as.integer(n_isolated_full),
  n_nodes_lcc = as.integer(n_nodes_lcc),
  n_edges_lcc = as.integer(n_edges_lcc),
  n_edges_high_conf_700 = as.integer(n_edges_high_conf_700),
  lcc_coverage_mapped_pct = lcc_coverage_mapped_pct,
  lcc_coverage_connected_pct = lcc_coverage_connected_pct,
  lcc_edge_coverage_pct = lcc_edge_coverage_pct,
  density_lcc = round(density_lcc, 4),
  q75_degree = q75_degree,
  q75_betweenness = round(q75_betweenness, 2),
  n_hub_bottleneck = as.integer(n_hub_bottleneck),
  n_hub_only = as.integer(n_hub_only),
  n_bottleneck_only = as.integer(n_bottleneck_only),
  n_perifer = as.integer(n_perifer),
  top_hub_symbol = top_hubs_df$gene_symbol[1],
  top_bottleneck_symbol = top_bottlenecks_df$gene_symbol[1]
)

ppi_network <- list(
  nodes_df = nodes_df,
  edges_df = edges_df,
  graph_stats = graph_stats
)
ppi_hub_summary <- list(
  top_hubs_df = top_hubs_df,
  top_bottlenecks_df = top_bottlenecks_df,
  core_hub_bottleneck_df = core_hub_bottleneck_df,
  pathway_summary_df = pathway_summary_df
)

rds_ppi_net <- file.path("data_processed", "ppi_network.rds")
rds_ppi_hub <- file.path("data_processed", "ppi_hub_summary.rds")
saveRDS(ppi_network, rds_ppi_net, compress = "xz")
saveRDS(ppi_hub_summary, rds_ppi_hub, compress = "xz")

# Verifikasi kontrak skema 2 berkas .rds Bagian B (Bab 6.2) dari disk sebelum ekspor grafik.
verify_bagian_b_rds <- function(net_path, hub_path) {
  net <- readRDS(net_path)
  hub <- readRDS(hub_path)

  req_node_cols <- c(
    "string_id", "gene_symbol", "gene_name", "log2FoldChange", "padj", "direction",
    "degree", "betweenness", "betweenness_norm", "closeness", "node_role",
    "layout_x", "layout_y"
  )
  req_edge_cols <- c("from_symbol", "to_symbol", "combined_score")
  req_hub_names <- c("top_hubs_df", "top_bottlenecks_df", "core_hub_bottleneck_df", "pathway_summary_df")

  no_forbidden_class <- function(x) {
    !isS4(x) && !inherits(x, c("igraph", "STRINGdb", "DESeqDataSet", "DESeqTransform"))
  }

  stopifnot(
    is.list(net),
    no_forbidden_class(net),
    identical(names(net), c("nodes_df", "edges_df", "graph_stats")),
    identical(class(net$nodes_df), "data.frame"),
    identical(names(net$nodes_df), req_node_cols),
    nrow(net$nodes_df) > 0L,
    !anyNA(net$nodes_df),
    !anyDuplicated(net$nodes_df$gene_symbol),
    !anyDuplicated(net$nodes_df$string_id),
    all(is.finite(net$nodes_df$degree)),
    all(is.finite(net$nodes_df$betweenness)),
    all(is.finite(net$nodes_df$betweenness_norm)),
    all(is.finite(net$nodes_df$closeness)),
    all(is.finite(net$nodes_df$layout_x)),
    all(is.finite(net$nodes_df$layout_y)),

    identical(class(net$edges_df), "data.frame"),
    identical(names(net$edges_df), req_edge_cols),
    nrow(net$edges_df) > 0L,
    !anyNA(net$edges_df),
    all(net$edges_df$from_symbol != net$edges_df$to_symbol),
    all(net$edges_df$from_symbol %in% net$nodes_df$gene_symbol),
    all(net$edges_df$to_symbol %in% net$nodes_df$gene_symbol),
    all(net$edges_df$combined_score >= 400),
    is.list(net$graph_stats),
    no_forbidden_class(net$graph_stats),

    is.list(hub),
    no_forbidden_class(hub),
    identical(names(hub), req_hub_names),
    all(vapply(hub, function(df) identical(class(df), "data.frame") && no_forbidden_class(df), logical(1))),
    nrow(hub$top_hubs_df) == 15L,
    nrow(hub$top_bottlenecks_df) == 15L,
    nrow(hub$core_hub_bottleneck_df) == sum(net$nodes_df$node_role == "Hub & Bottleneck"),
    nrow(hub$pathway_summary_df) == 4L,
    !anyNA(hub$top_hubs_df),
    !anyNA(hub$top_bottlenecks_df),
    !anyNA(hub$core_hub_bottleneck_df),
    !anyNA(hub$pathway_summary_df),

    file.info(net_path)$size < 400 * 1024,
    file.info(hub_path)$size < 150 * 1024,
    sum(file.info(list.files("data_processed", pattern = "\\.rds$", full.names = TRUE))$size) < 15 * 1024^2
  )

  cat(sprintf(
    "Kontrak 2 berkas .rds Bagian B lulus: ppi_network=%.1f KB, ppi_hub_summary=%.1f KB (total data_processed=%.1f KB)\n",
    file.info(net_path)$size / 1024,
    file.info(hub_path)$size / 1024,
    sum(file.info(list.files("data_processed", pattern = "\\.rds$", full.names = TRUE))$size) / 1024
  ))
}

verify_bagian_b_rds(rds_ppi_net, rds_ppi_hub)

col_navy_b <- "#142B44"
col_crimson_b <- "#9B2226"
col_grey_b <- "#8B96A0"
col_amber_b <- "#D97706"

# Bangun segmen sisi untuk fig04 memakai koordinat Fruchterman-Reingold deterministik.
coord_map <- nodes_df[, c("gene_symbol", "layout_x", "layout_y"), drop = FALSE]
edge_plot_df <- edges_df %>%
  dplyr::left_join(coord_map, by = c("from_symbol" = "gene_symbol")) %>%
  dplyr::rename(x = layout_x, y = layout_y) %>%
  dplyr::left_join(coord_map, by = c("to_symbol" = "gene_symbol")) %>%
  dplyr::rename(xend = layout_x, yend = layout_y) %>%
  dplyr::mutate(
    conf_tier = factor(
      ifelse(combined_score >= 700, "Keyakinan Tinggi (>= 700)", "Keyakinan Sedang (400-699)"),
      levels = c("Keyakinan Sedang (400-699)", "Keyakinan Tinggi (>= 700)")
    )
  )

role_levels <- c("Hub & Bottleneck", "Hub", "Bottleneck", "Perifer")
node_plot_df <- nodes_df %>%
  dplyr::mutate(
    direction = factor(direction, levels = c("Up-regulated", "Down-regulated")),
    node_role = factor(node_role, levels = role_levels),
    role_border = ifelse(node_role == "Hub & Bottleneck", col_amber_b, "#FFFFFF"),
    role_stroke = ifelse(node_role == "Hub & Bottleneck", 1.4, 0.65)
  )

# Gambar simpul non-core dulu lalu core di atas agar simpul kunci selalu tampak paling depan.
node_draw_order <- node_plot_df[order(node_plot_df$node_role == "Hub & Bottleneck", node_plot_df$degree), , drop = FALSE]
core_label_df <- node_plot_df[node_plot_df$node_role == "Hub & Bottleneck", , drop = FALSE]

fig04_path <- file.path("figures", "fig04_ppi_network_hubs.png")
p_ppi_net <- ggplot2::ggplot() +
  ggplot2::geom_segment(
    data = edge_plot_df[edge_plot_df$conf_tier == "Keyakinan Sedang (400-699)", , drop = FALSE],
    ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
    color = "#CBD5E1", linewidth = 0.35, alpha = 0.55
  ) +
  ggplot2::geom_segment(
    data = edge_plot_df[edge_plot_df$conf_tier == "Keyakinan Tinggi (>= 700)", , drop = FALSE],
    ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
    color = "#64748B", linewidth = 0.55, alpha = 0.72
  ) +
  ggplot2::geom_point(
    data = node_draw_order,
    ggplot2::aes(x = layout_x, y = layout_y, fill = direction, size = degree, shape = node_role),
    color = node_draw_order$role_border,
    stroke = node_draw_order$role_stroke,
    alpha = 0.94
  ) +
  ggrepel::geom_label_repel(
    data = core_label_df,
    ggplot2::aes(x = layout_x, y = layout_y, label = gene_symbol, color = direction),
    size = 3.2,
    fontface = "bold.italic",
    fill = grDevices::adjustcolor("#FFFFFF", alpha.f = 0.9),
    label.size = 0.25,
    label.padding = grid::unit(0.16, "lines"),
    box.padding = 0.5,
    point.padding = 0.4,
    force = 2.5,
    min.segment.length = 0.05,
    segment.color = "#475569",
    segment.size = 0.35,
    max.overlaps = Inf,
    show.legend = FALSE,
    seed = 2026
  ) +
  ggplot2::scale_fill_manual(
    name = "Arah Regulasi (DHF/DSS vs DF)",
    values = c("Up-regulated" = col_crimson_b, "Down-regulated" = col_navy_b),
    guide = ggplot2::guide_legend(
      order = 1,
      override.aes = list(shape = 21, size = 4.2, color = "#FFFFFF", stroke = 0.6)
    )
  ) +
  ggplot2::scale_color_manual(
    values = c("Up-regulated" = col_crimson_b, "Down-regulated" = col_navy_b),
    guide = "none"
  ) +
  ggplot2::scale_shape_manual(
    name = "Peran Topologi (Q75)",
    limits = role_levels,
    values = c("Hub & Bottleneck" = 21, "Hub" = 24, "Bottleneck" = 22, "Perifer" = 21),
    guide = ggplot2::guide_legend(
      order = 2,
      override.aes = list(
        size = c(4.6, 3.8, 3.8, 3.0),
        fill = c("#64748B", "#64748B", "#64748B", "#CBD5E1"),
        color = c(col_amber_b, "#1E293B", "#1E293B", "#475569"),
        stroke = c(1.4, 0.7, 0.7, 0.6)
      )
    )
  ) +
  ggplot2::scale_size_continuous(
    name = "Derajat (Degree)",
    range = c(2.4, 9.2),
    breaks = c(2, 6, 12, 18),
    guide = ggplot2::guide_legend(
      order = 3,
      override.aes = list(shape = 21, fill = "#64748B", color = "#FFFFFF", stroke = 0.6)
    )
  ) +
  ggplot2::labs(
    title = "Jaringan Interaksi Protein (PPI) Largest Connected Component Dengue Berat",
    subtitle = sprintf(
      "STRING v12.0 (Homo sapiens, skor >= 400) | LCC: %d simpul, %d sisi (%d skor >= 700), D = %s\nLabel kotak miring: %d gen Core Hub & Bottleneck (lingkar emas)",
      n_nodes_lcc, n_edges_lcc, n_edges_high_conf_700,
      gsub("\\.", ",", sprintf("%.4f", density_lcc)),
      nrow(core_label_df)
    ),
    caption = "Tata letak Fruchterman-Reingold (set.seed = 2026). Garis gelap: skor STRING >= 700; garis terang: skor 400-699."
  ) +
  ggplot2::coord_equal(clip = "off") +
  ggplot2::theme_void(base_size = 11) +
  ggplot2::theme(
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.title = ggplot2::element_text(face = "bold", color = col_navy_b, size = 13, margin = ggplot2::margin(b = 4)),
    plot.subtitle = ggplot2::element_text(size = 9.2, color = "#475569", lineheight = 1.2, margin = ggplot2::margin(b = 8)),
    plot.caption = ggplot2::element_text(size = 8.4, color = "#64748B", hjust = 0, margin = ggplot2::margin(t = 8)),
    plot.margin = ggplot2::margin(14, 18, 12, 18),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = ggplot2::element_text(size = 9, face = "bold", color = col_navy_b),
    legend.text = ggplot2::element_text(size = 8.6, color = "#334155")
  )

ggplot2::ggsave(fig04_path, plot = p_ppi_net, width = 9.2, height = 7.8, dpi = 300, bg = "white")

# Panel fig05: kuadran Degree vs Betweenness (kiri) + Top-10 Hub dan Top-10 Bottleneck (kanan).
fig05_path <- file.path("figures", "fig05_centrality_hub_bottleneck.png")

quad_label_syms <- unique(c(
  core_hub_bottleneck_df$gene_symbol,
  "IRF1", "CEBPB", "SNAI1", "ELANE", "LCN2"
))
quad_label_df <- node_plot_df[node_plot_df$gene_symbol %in% quad_label_syms, , drop = FALSE]

x_max_q <- max(node_plot_df$degree) + 2.2
y_max_q <- max(node_plot_df$betweenness) * 1.14

p_quadrant <- ggplot2::ggplot(node_draw_order, ggplot2::aes(x = degree, y = betweenness)) +
  ggplot2::annotate(
    "rect",
    xmin = q75_degree, xmax = Inf, ymin = q75_betweenness, ymax = Inf,
    fill = "#FEF3C7", alpha = 0.45
  ) +
  ggplot2::geom_vline(xintercept = q75_degree, linetype = "dashed", color = "#475569", linewidth = 0.45) +
  ggplot2::geom_hline(yintercept = q75_betweenness, linetype = "dashed", color = "#475569", linewidth = 0.45) +
  ggplot2::annotate(
    "text",
    x = x_max_q - 0.3, y = y_max_q * 0.98,
    label = sprintf("Core Hub & Bottleneck\n(n = %d)", n_hub_bottleneck),
    hjust = 1, vjust = 1, size = 3.0, fontface = "bold", color = "#92400E"
  ) +
  ggplot2::geom_point(
    ggplot2::aes(fill = direction, shape = node_role),
    size = ifelse(node_draw_order$node_role == "Hub & Bottleneck", 3.9, 2.9),
    color = node_draw_order$role_border,
    stroke = ifelse(node_draw_order$node_role == "Hub & Bottleneck", 1.2, 0.55),
    alpha = 0.92
  ) +
  ggrepel::geom_label_repel(
    data = quad_label_df,
    ggplot2::aes(label = gene_symbol, color = direction),
    size = 2.85,
    fontface = ifelse(quad_label_df$node_role == "Hub & Bottleneck", "bold.italic", "italic"),
    fill = grDevices::adjustcolor("#FFFFFF", alpha.f = 0.78),
    label.size = NA,
    label.padding = grid::unit(0.08, "lines"),
    box.padding = 0.48,
    point.padding = 0.35,
    force = 3.5,
    force_pull = 0.35,
    min.segment.length = 0.05,
    segment.color = "#64748B",
    segment.alpha = 0.7,
    segment.size = 0.3,
    max.overlaps = Inf,
    show.legend = FALSE,
    seed = 2026
  ) +
  ggplot2::scale_fill_manual(
    name = "Regulasi",
    values = c("Up-regulated" = col_crimson_b, "Down-regulated" = col_navy_b),
    guide = ggplot2::guide_legend(
      order = 1,
      override.aes = list(shape = 21, size = 3.6, color = "#FFFFFF", stroke = 0.5)
    )
  ) +
  ggplot2::scale_color_manual(
    values = c("Up-regulated" = col_crimson_b, "Down-regulated" = col_navy_b),
    guide = "none"
  ) +
  ggplot2::scale_shape_manual(
    name = "Peran",
    limits = role_levels,
    values = c("Hub & Bottleneck" = 21, "Hub" = 24, "Bottleneck" = 22, "Perifer" = 21),
    guide = ggplot2::guide_legend(
      order = 2,
      override.aes = list(
        size = c(3.9, 3.2, 3.2, 2.8),
        fill = c("#64748B", "#64748B", "#64748B", "#CBD5E1"),
        color = c(col_amber_b, "#1E293B", "#1E293B", "#475569"),
        stroke = c(1.2, 0.65, 0.65, 0.55)
      )
    )
  ) +
  ggplot2::scale_x_continuous(limits = c(0, x_max_q), breaks = seq(0, 20, by = 5)) +
  ggplot2::scale_y_continuous(limits = c(-25, y_max_q)) +
  ggplot2::labs(
    title = "A. Kuadran Sentralitas Degree vs Betweenness (LCC)",
    subtitle = sprintf(
      "Garis putus-putus: Q75 Degree = %s | Q75 Betweenness = %s (graf tak berbobot)",
      gsub("\\.", ",", sprintf("%.2f", q75_degree)),
      gsub("\\.", ",", sprintf("%.2f", q75_betweenness))
    ),
    x = "Sentralitas Derajat (Degree)",
    y = "Sentralitas Keantaraan (Betweenness)"
  ) +
  ggplot2::theme_minimal(base_size = 10.5) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", color = col_navy_b, size = 11),
    plot.subtitle = ggplot2::element_text(size = 8.4, color = "#475569"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.margin = ggplot2::margin(t = 2),
    panel.grid.minor = ggplot2::element_blank()
  )

top10_hubs <- utils::head(top_hubs_df, 10L)
top10_hubs$gene_symbol <- factor(top10_hubs$gene_symbol, levels = rev(top10_hubs$gene_symbol))
top10_hubs$direction <- factor(top10_hubs$direction, levels = c("Up-regulated", "Down-regulated"))

p_bar_hub <- ggplot2::ggplot(top10_hubs, ggplot2::aes(x = gene_symbol, y = degree, fill = direction)) +
  ggplot2::geom_col(width = 0.72, alpha = 0.92) +
  ggplot2::geom_text(ggplot2::aes(label = degree), hjust = -0.25, size = 2.9, color = "#1E293B", fontface = "bold") +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c("Up-regulated" = col_crimson_b, "Down-regulated" = col_navy_b), guide = "none") +
  ggplot2::scale_y_continuous(limits = c(0, max(top10_hubs$degree) * 1.18), expand = c(0, 0)) +
  ggplot2::labs(
    title = "B. Top-10 Gen Hub (Degree Tertinggi)",
    subtitle = "Merah = Up-regulated, Biru = Down-regulated pada DHF/DSS",
    x = NULL,
    y = "Degree"
  ) +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", color = col_navy_b, size = 10.5),
    plot.subtitle = ggplot2::element_text(size = 8.0, color = "#475569"),
    axis.text.y = ggplot2::element_text(face = "italic", color = "#1E293B", size = 8.8),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank()
  )

top10_bet <- utils::head(top_bottlenecks_df, 10L)
top10_bet$gene_symbol <- factor(top10_bet$gene_symbol, levels = rev(top10_bet$gene_symbol))
top10_bet$direction <- factor(top10_bet$direction, levels = c("Up-regulated", "Down-regulated"))

p_bar_bet <- ggplot2::ggplot(top10_bet, ggplot2::aes(x = gene_symbol, y = betweenness, fill = direction)) +
  ggplot2::geom_col(width = 0.72, alpha = 0.92) +
  ggplot2::geom_text(
    ggplot2::aes(label = gsub("\\.", ",", sprintf("%.1f", betweenness))),
    hjust = -0.15, size = 2.8, color = "#1E293B", fontface = "bold"
  ) +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c("Up-regulated" = col_crimson_b, "Down-regulated" = col_navy_b), guide = "none") +
  ggplot2::scale_y_continuous(limits = c(0, max(top10_bet$betweenness) * 1.22), expand = c(0, 0)) +
  ggplot2::labs(
    title = "C. Top-10 Gen Bottleneck (Betweenness Tertinggi)",
    x = NULL,
    y = "Betweenness Centrality"
  ) +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", color = col_navy_b, size = 10.5),
    axis.text.y = ggplot2::element_text(face = "italic", color = "#1E293B", size = 8.8),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank()
  )

# Buka perangkat PNG sebelum arrangeGrob agar Rscript non-interaktif tidak membuat Rplots.pdf liar.
grDevices::png(fig05_path, width = 3780, height = 2100, res = 300, bg = "white")
tryCatch(
  {
    fig05_grob <- gridExtra::arrangeGrob(
      p_quadrant,
      gridExtra::arrangeGrob(p_bar_hub, p_bar_bet, ncol = 1),
      ncol = 2,
      widths = c(1.32, 1.0),
      top = grid::textGrob(
        "Identifikasi Gen Kunci Hub dan Bottleneck pada Jaringan PPI Dengue Berat (GSE94892)",
        gp = grid::gpar(fontsize = 13, fontface = "bold", col = col_navy_b),
        x = 0.02, hjust = 0
      )
    )
    grid::grid.newpage()
    grid::grid.draw(fig05_grob)
  },
  finally = grDevices::dev.off()
)

fig_paths_b <- c(fig04_path, fig05_path)
stopifnot(all(file.exists(fig_paths_b)), all(file.info(fig_paths_b)$size > 0))
cat("Bagian B selesai. Grafik 300 DPI tersimpan di:", paste(fig_paths_b, collapse = ", "), "\n")
