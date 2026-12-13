# DengueNet Explorer - Kelompok 6 (Topik Respons Imun Dengue)
# Hanya paket CRAN. Semua komputasi berat ada di 01_preprocessing.R
library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(plotly)
library(pheatmap)
library(DT)
library(visNetwork)

baca <- function(f) readRDS(file.path("data_processed", f))
deg  <- baca("deseq_results.rds")
pca  <- baca("pca_data.rds")
hm   <- baca("heatmap_bundle.rds")
ppi  <- baca("ppi_network.rds")
hub  <- baca("ppi_hub_summary.rds")

NAVY <- "#142B44"; MERAH <- "#9B2226"; ABU <- "#8B96A0"
WARNA <- c("Naik" = MERAH, "Turun" = NAVY, "Tidak signifikan" = ABU)
core  <- hub$core_hub_bottleneck_df$gene_symbol
jalur <- hub$pathway_summary_df
link  <- function(teks, url) tags$a(teks, href = url, target = "_blank")

# ---- Pembantu tampilan ------------------------------------------------------
NAMA_KOLOM <- c(gene_symbol = "Simbol gen", gene_name = "Nama gen",
                log2FoldChange = "Besar perubahan (log2FC)",
                padj = "Tingkat keyakinan (padj)", status = "Arah perubahan",
                degree = "Jumlah koneksi", betweenness = "Skor jembatan",
                node_role = "Peran di jaringan")
PERAN <- c("Hub & Bottleneck" = "Hub & bottleneck",
           "Hub" = "Hub (banyak koneksi)",
           "Bottleneck" = "Bottleneck (jembatan)")

tabel <- function(d) {
  d <- as.data.frame(d)
  if ("node_role" %in% names(d)) {
    r <- as.character(d$node_role)
    d$node_role <- ifelse(r %in% names(PERAN), unname(PERAN[r]), r)
  }
  ada <- names(d) %in% names(NAMA_KOLOM)
  names(d)[ada] <- unname(NAMA_KOLOM[names(d)[ada]])
  angka <- names(d)[vapply(d, is.numeric, logical(1))]
  out <- datatable(d, rownames = FALSE, filter = "top",
    options = list(pageLength = 10, scrollX = TRUE,
      language = list(search = "Cari:", lengthMenu = "Tampilkan _MENU_ baris",
        info = "Baris _START_ sampai _END_ dari _TOTAL_",
        infoEmpty = "Tidak ada data", zeroRecords = "Tidak ada data yang cocok",
        paginate = list(previous = "Sebelumnya", `next` = "Berikutnya"))))
  if (length(angka)) out <- formatSignif(out, angka, 3)
  out
}

# Kartu grafik: judul, isi, dan kotak "Cara membaca" (boleh berisi poin-poin)
kartu <- function(judul, isi, baca = NULL, kesimpulan = NULL) card(
  card_header(judul),
  if (!is.null(baca)) div(class = "baca", strong("Cara membaca grafik ini"), baca),
  isi,
  if (!is.null(kesimpulan)) div(class = "kesimpulan", div(class = "kl", "KESIMPULAN"), kesimpulan),
  full_screen = TRUE)

pengantar <- function(judul, teks) div(h3(judul), p(class = "intro", teks))
callout   <- function(...) div(class = "callout", ...)
langkah   <- function(no, judul, ...) div(class = "langkah",
  div(class = "no", no), div(h4(judul), p(...)))

# Angka temuan utama dihitung dari data, ambang baku |log2FC| >= 1 dan padj < 0,05
n_naik  <- sum(deg$padj < 0.05 & deg$log2FoldChange >= 1, na.rm = TRUE)
n_turun <- sum(deg$padj < 0.05 & deg$log2FoldChange <= -1, na.rm = TRUE)
n_berat  <- sum(pca$pca_df$severity_group == "Severe_Dengue")
n_ringan <- sum(pca$pca_df$severity_group == "Mild_Dengue")

total_deg <- n_naik + n_turun
pct_naik  <- if (total_deg > 0) round(100 * n_naik / total_deg) else 50
kalimat_arah <- if (n_naik >= n_turun) {
  "Lebih banyak gen yang menjadi lebih aktif pada dengue berat daripada yang menurun."
} else {
  "Lebih banyak gen yang menurun aktivitasnya pada dengue berat daripada yang meningkat."
}

# Tiga protein paling berpengaruh untuk bagian "Bintang jaringan"
bintang <- ppi$nodes_df |>
  filter(gene_symbol %in% core) |>
  arrange(desc(degree), desc(betweenness)) |>
  head(3)
kartu_bintang <- lapply(seq_len(nrow(bintang)), function(i) {
  b  <- bintang[i, ]
  nm <- deg$gene_name[match(b$gene_symbol, deg$gene_symbol)]
  naik <- identical(as.character(b$direction), "Up-regulated")
  div(class = paste("bintang", if (i == 1) "juara"),
    div(class = "peringkat", i),
    div(class = "simbol", b$gene_symbol),
    div(class = "namagen", if (length(nm) && !is.na(nm)) nm else ""),
    div(class = "stat", strong(b$degree), " koneksi dengan protein lain"),
    div(class = paste("arah", if (naik) "naik" else "turun"),
        if (naik) "\u25B2 lebih aktif pada dengue berat" else "\u25BC kurang aktif pada dengue berat"))
})

GAYA <- "
@import url('https://fonts.googleapis.com/css2?family=Source+Sans+3:wght@400;600&family=Source+Serif+4:wght@600;700&display=swap');
body { font-family: 'Source Sans 3', sans-serif; background: #F3F5F9; color: #1E293B; font-size: 1.05rem; line-height: 1.6; }
h1, h3, h4, .navbar-brand, .card-header { font-family: 'Source Serif 4', Georgia, serif; }
.navbar { background: #142B44 !important; border-bottom: 4px solid #9B2226; }
.navbar .navbar-brand, .navbar .nav-link { color: #fff !important; }
.navbar .nav-link { opacity: .75; }
.navbar .nav-link.active, .navbar .nav-link:hover { opacity: 1; box-shadow: inset 0 -3px 0 #F2A7A9; }
.navbar-toggler { background-color: #fff; }
.hero { background: linear-gradient(120deg, #142B44 0%, #5B2038 55%, #9B2226 100%);
        color: #fff; padding: 2.5rem; border-radius: 18px; margin-bottom: 1.25rem; }
.hero h1 { font-size: clamp(1.6rem, 3.5vw, 2.6rem); max-width: 26ch; }
.hero p { max-width: 70ch; margin: .6rem 0 0; font-size: 1.12rem; }
.intro { max-width: 80ch; font-size: 1.08rem; }
.bagian { margin: 2rem 0 .3rem; }
.sub { color: #475569; max-width: 80ch; margin-bottom: 1rem; }

/* Kotak temuan utama */
.temuan { background: #fff; border-radius: 14px; padding: 1.2rem 1.3rem; height: 100%;
          box-shadow: 0 2px 12px rgba(20,43,68,.10); border-top: 6px solid #9B2226; }
.temuan.biru { border-top-color: #142B44; }
.temuan.teal { border-top-color: #285E7A; }
.temuan .angka { font-family: 'Source Serif 4', Georgia, serif; font-size: 2.6rem; font-weight: 700;
                 color: #9B2226; line-height: 1.1; }
.temuan.biru .angka { color: #142B44; }
.temuan.teal .angka { color: #285E7A; font-size: 1.5rem; }
.temuan .label { font-weight: 600; margin: .2rem 0 .4rem; }
.temuan .arti { color: #475569; font-size: .98rem; margin: 0; }

/* Langkah cara membaca */
.langkah { display: flex; gap: 1rem; background: #fff; border-radius: 14px; padding: 1rem 1.2rem;
           margin-bottom: .8rem; box-shadow: 0 2px 12px rgba(20,43,68,.08); align-items: flex-start; }
.langkah .no { flex: 0 0 2.6rem; height: 2.6rem; border-radius: 50%; background: #142B44; color: #fff;
               display: flex; align-items: center; justify-content: center; font-weight: 700; font-size: 1.2rem; }
.langkah h4 { margin: 0 0 .2rem; font-size: 1.15rem; }
.langkah p { margin: 0; color: #334155; }
.tabnama { background: #FBF1F1; color: #9B2226; padding: 0 .4rem; border-radius: 6px; font-weight: 600; }

.callout { background: #FFF8E6; border-left: 5px solid #D97706; border-radius: 8px;
           padding: .8rem 1rem; margin: 1rem 0; max-width: 90ch; }
.baca { background: #FBF1F1; border-left: 4px solid #9B2226; padding: .7rem 1rem; margin: 0; }
.baca ul { margin: .3rem 0 0; padding-left: 1.2rem; }
.kesimpulan { background: linear-gradient(120deg, #142B44, #285E7A); color: #fff;
              padding: .9rem 1.2rem; margin: 0; font-weight: 600; font-size: 1.05rem; }
.kesimpulan .kl { font-size: .72rem; letter-spacing: .14em; color: #F2A7A9; margin-bottom: .2rem; }
.legenda span { display: inline-block; margin-right: 1rem; }
.titik { display: inline-block; width: .8rem; height: .8rem; border-radius: 50%; margin-right: .3rem; }
.ringkas-live { background: #fff; border-radius: 10px; padding: .6rem .8rem; margin: .6rem 0;
                border: 1px solid #E2E8F0; font-size: .98rem; }


/* Animasi dan hero */
@keyframes naik { from { opacity: 0; transform: translateY(14px); } to { opacity: 1; transform: none; } }
@keyframes geser { 0% { background-position: 0% 50%; } 50% { background-position: 100% 50%; } 100% { background-position: 0% 50%; } }
.hero { background-size: 200% 200%; animation: geser 14s ease infinite; position: relative; overflow: hidden; }
.hero::after { content: ''; position: absolute; right: -60px; top: -60px; width: 260px; height: 260px;
               border-radius: 50%; background: rgba(255,255,255,.07); }
.temuan, .langkah, .bintang { animation: naik .6s ease both; transition: transform .2s, box-shadow .2s; }
.temuan:hover, .langkah:hover, .bintang:hover { transform: translateY(-4px); box-shadow: 0 8px 22px rgba(20,43,68,.18); }

/* Bar perbandingan naik vs turun */
.proporsi { background: #fff; border-radius: 14px; padding: 1.2rem 1.4rem; margin-top: 1rem;
            box-shadow: 0 2px 12px rgba(20,43,68,.10); }
.proporsi h4 { margin: 0 0 .8rem; }
.proporsi .bar { display: flex; height: 3rem; border-radius: 999px; overflow: hidden; font-weight: 600; color: #fff; }
.proporsi .bar div { display: flex; align-items: center; justify-content: center; white-space: nowrap;
                     padding: 0 .8rem; min-width: 3rem; }
.proporsi .naik { background: #9B2226; }
.proporsi .turun { background: #142B44; }
.proporsi p { margin: .7rem 0 0; color: #475569; }

/* Bintang jaringan */
.bintang { background: #fff; border-radius: 16px; padding: 1.3rem; text-align: center; position: relative;
           box-shadow: 0 2px 12px rgba(20,43,68,.10); border-bottom: 6px solid #285E7A; }
.bintang.juara { background: linear-gradient(160deg, #fff 55%, #FFF3D6); border-bottom-color: #D97706; }
.bintang .peringkat { position: absolute; top: -14px; left: 50%; transform: translateX(-50%); width: 2.4rem; height: 2.4rem;
                      border-radius: 50%; background: #142B44; color: #fff; font-weight: 700; display: flex;
                      align-items: center; justify-content: center; border: 3px solid #F3F5F9; }
.bintang.juara .peringkat { background: #D97706; }
.bintang .simbol { font-family: 'Source Serif 4', Georgia, serif; font-size: 2.2rem; font-weight: 700;
                   color: #142B44; margin-top: .8rem; }
.bintang .namagen { color: #64748B; font-size: .9rem; min-height: 2.6em; }
.bintang .stat { margin: .5rem 0; }
.bintang .arah { display: inline-block; padding: .25rem .8rem; border-radius: 999px; font-size: .88rem; font-weight: 600; }
.bintang .arah.naik { background: #FBE9EA; color: #9B2226; }
.bintang .arah.turun { background: #E3EAF2; color: #142B44; }

/* Banner kesimpulan */
.banner { background: linear-gradient(120deg, #142B44, #285E7A); color: #fff; border-radius: 18px;
          padding: 1.8rem 2rem; margin: 1.5rem 0; position: relative; overflow: hidden; }
.banner::before { content: '\\201C'; position: absolute; right: 1.2rem; top: -1.5rem; font-size: 9rem;
                  font-family: 'Source Serif 4', Georgia, serif; color: rgba(255,255,255,.1); }
.banner .bl { font-size: .78rem; letter-spacing: .16em; color: #F2A7A9; font-weight: 600; margin-bottom: .5rem; }
.banner p { font-family: 'Source Serif 4', Georgia, serif; font-size: 1.3rem; line-height: 1.5; margin: 0; max-width: 62ch; }
.banner strong { color: #FFD7D8; }

.card { border: 0; border-radius: 12px; box-shadow: 0 2px 12px rgba(20,43,68,.10); margin-bottom: 1rem; }
.card-header { background: #fff; color: #142B44; font-size: 1.15rem; border-bottom: 2px solid #9B2226; }
.bslib-value-box { border: 0; border-radius: 12px; }
.table { background: #fff; border-radius: 12px; overflow: hidden; }
.accordion-button { font-weight: 600; }
h3, h4 { color: #142B44; margin-top: 1rem; }
.btn { background: #9B2226; border-color: #9B2226; color: #fff; }
.btn:hover { background: #7A1B1E; color: #fff; }
"

ui <- page_navbar(
  title = "DengueNet Explorer",
  theme = bs_theme(version = 5, primary = NAVY),
  fillable = FALSE,
  header = tags$head(tags$style(HTML(GAYA))),

  # ============================ 1. RINGKASAN =================================
  nav_panel("Ringkasan & SDG 3",
    div(class = "hero",
      h1("Apa bedanya dengue berat dan dengue ringan di dalam tubuh pasien?"),
      p("Sebagian besar pasien demam berdarah dengue sembuh dengan ringan, tetapi pada sebagian lain",
        "penyakitnya memburuk: pembuluh darah bocor dan pasien bisa mengalami syok.",
        "Aplikasi ini membandingkan aktivitas gen di sel darah pasien berat dan ringan",
        "untuk mencari petunjuk tentang apa yang membedakan keduanya.")),

    layout_column_wrap(width = "220px",
      value_box("Pasien yang dibandingkan", nrow(pca$pca_df),
                paste(n_berat, "dengue berat dan", n_ringan, "dengue ringan"),
                theme = value_box_theme(bg = NAVY, fg = "#FFFFFF")),
      value_box("Gen yang diperiksa", format(nrow(deg), big.mark = ".", decimal.mark = ","),
                "Gen adalah 'resep' tubuh untuk membuat protein",
                theme = value_box_theme(bg = "#285E7A", fg = "#FFFFFF")),
      value_box("Protein di jaringan", ppi$nodes_df |> nrow(),
                paste(nrow(ppi$edges_df), "hubungan antarprotein"),
                theme = value_box_theme(bg = "#6B3454", fg = "#FFFFFF")),
      value_box("Protein paling berpengaruh", length(core),
                paste(head(core, 4), collapse = ", "),
                theme = value_box_theme(bg = MERAH, fg = "#FFFFFF"))
    ),

    h3(class = "bagian", "Temuan utama"),
    p(class = "sub", "Tiga hal terpenting yang ditemukan dari data ini."),
    layout_column_wrap(width = "260px",
      div(class = "temuan",
        div(class = "angka", n_naik),
        div(class = "label", "gen lebih aktif pada dengue berat"),
        p(class = "arti", "Gen-gen ini bekerja jauh lebih giat pada pasien berat daripada pasien ringan",
          "(minimal 2 kali lipat dan hasilnya cukup meyakinkan secara statistik).")),
      div(class = "temuan biru",
        div(class = "angka", n_turun),
        div(class = "label", "gen kurang aktif pada dengue berat"),
        p(class = "arti", "Sebaliknya, gen-gen ini bekerja jauh lebih pelan pada pasien berat",
          "dibanding pasien ringan.")),
      div(class = "temuan teal",
        div(class = "angka", paste(head(core, 5), collapse = ", ")),
        div(class = "label", "protein paling berpengaruh"),
        p(class = "arti", "Protein ini punya paling banyak 'teman' dan sering menjadi jembatan di jaringan,",
          "sehingga layak diteliti lebih lanjut sebagai kandidat penanda keparahan."))
    ),
    div(class = "proporsi",
      h4("Seimbangkah gen yang naik dan yang turun?"),
      div(class = "bar",
        div(class = "naik", style = paste0("width:", pct_naik, "%"),
            paste0(n_naik, " naik (", pct_naik, "%)")),
        div(class = "turun", style = paste0("width:", 100 - pct_naik, "%"),
            paste0(n_turun, " turun (", 100 - pct_naik, "%)"))),
      p(kalimat_arah)),

    h3(class = "bagian", "Bintang jaringan"),
    p(class = "sub", "Tiga protein dengan koneksi terbanyak sekaligus penghubung utama di jaringan."),
    do.call(layout_column_wrap, c(list(width = "240px"), kartu_bintang)),

    div(class = "banner",
      div(class = "bl", "KESIMPULAN"),
      p("Dari ", strong(format(nrow(deg), big.mark = ".", decimal.mark = ",")), " gen yang diperiksa, ",
        strong(total_deg), " berubah bermakna pada dengue berat. Protein ",
        strong(paste(head(core, 3), collapse = ", ")),
        " paling sentral di jaringan, sehingga layak diteliti sebagai kandidat penanda keparahan.")),

    callout(strong("Perlu diingat: "),
      "ini hasil penyaringan menggunakan komputer. Gen-gen ini baru ",
      strong("kandidat"), " dan belum terbukti sebagai tanda peringatan dini.",
      " Hasil ini ", strong("bukan"), " alat untuk mendiagnosis pasien."),

    h3(class = "bagian", "Keselarasan dengan SDGs (SDG 3 dan SDG 12)"),
    p(class = "sub", "Keterkaitan teknis analisis transkriptomik dan jaringan PPI terhadap target pembangunan berkelanjutan."),
    tags$table(class = "table table-bordered align-middle",
      tags$thead(
        tags$tr(
          tags$th("Target SDGs"),
          tags$th("Keterkaitan Teknis"),
          tags$th("Implementasi di DengueNet Explorer")
        )
      ),
      tags$tbody(
        tags$tr(
          tags$td(strong("SDG 3"), br(), "Kehidupan Sehat & Sejahtera (Target 3.3 & 3.d)"),
          tags$td("Memprioritaskan kandidat penanda molekuler dan protein pengendali imun pembeda dengue berat (DHF/DSS) dari dengue ringan (DF) untuk riset kewaspadaan dini."),
          tags$td("Eksplorasi interaktif DEG (Tab 2), peringkat hub & bottleneck PPI (Tab 3), serta sintesis 4 sumbu imun dan batasan skrining in silico (Tab 4).")
        ),
        tags$tr(
          tags$td(strong("SDG 12"), br(), "Konsumsi & Produksi Bertanggung Jawab (Sains Terbuka)"),
          tags$td("Memanfaatkan ulang data publik terverifikasi secara transparan dan reprodusibel tanpa pengulangan biaya sekuensing."),
          tags$td("Atribusi aksesi final GSE94892, STRING v12.0 (takson 9606), sitasi DOI/PMID asli, lisensi CC BY 4.0 & MIT, serta kode terbuka GitHub (Tab 5).")
        )
      )
    ),

    h3(class = "bagian", "Cara membaca analisis ini"),
    p(class = "sub", "Ikuti empat langkah berikut, dari kiri ke kanan pada menu di atas."),
    langkah("1", "Pahami pertanyaannya",
      "Pasien dibagi dua kelompok: dengue berat dan dengue ringan. Kita bertanya: ",
      strong("gen mana yang aktivitasnya berbeda di antara kedua kelompok itu?")),
    langkah("2", tagList("Lihat gen yang berubah di menu ", span(class = "tabnama", "Transkriptomik DESeq2")),
      "Tiga grafik di sana menjawab hal yang berbeda. ",
      strong("Volcano plot"), " menunjukkan gen mana yang berubah. ",
      strong("PCA"), " menunjukkan apakah pasien berat dan ringan terlihat berbeda secara keseluruhan. ",
      strong("Heatmap"), " memperlihatkan pola aktivitas gen di setiap pasien."),
    langkah("3", tagList("Lihat hubungan antarprotein di menu ", span(class = "tabnama", "Jaringan PPI & Hub")),
      "Gen jarang bekerja sendirian. Di sini kita melihat protein mana yang paling banyak",
      "terhubung dengan protein lain, karena protein seperti itu kemungkinan berperan penting."),
    langkah("4", tagList("Baca artinya di menu ", span(class = "tabnama", "Translasi Klinis")),
      "Gen-gen penting dikelompokkan menurut jalur kekebalan tubuh agar lebih mudah dipahami",
      "kaitannya dengan penyakit, lengkap dengan batas-batas kesimpulannya."),

    h3(class = "bagian", "Arti istilah yang sering muncul"),
    accordion(open = FALSE,
      accordion_panel("Gen, ekspresi gen, 'naik' dan 'turun'",
        p("Gen adalah petunjuk di dalam sel untuk membuat protein. 'Ekspresi' berarti seberapa aktif",
          "gen itu bekerja. Gen yang ", strong("naik"), " berarti lebih aktif pada dengue berat;",
          "gen yang ", strong("turun"), " berarti kurang aktif.")),
      accordion_panel("PBMC dan RNA-Seq",
        p("PBMC adalah sel-sel kekebalan di dalam darah. RNA-Seq adalah teknik laboratorium untuk",
          "mengukur seberapa aktif ribuan gen sekaligus pada sampel darah.")),
      accordion_panel("Dengue berat (DHF/DSS)",
        p("DHF adalah demam berdarah dengue dan DSS adalah sindrom syok dengue. Keduanya ditandai",
          "kebocoran plasma darah yang dapat berujung pada syok.")),
      accordion_panel("Log2 fold change (log2FC)",
        p("Ukuran seberapa besar perubahan aktivitas gen. Nilai 1 berarti naik 2 kali lipat,",
          "nilai 2 berarti naik 4 kali lipat. Nilai negatif berarti turun.")),
      accordion_panel("padj (tingkat keyakinan)",
        p("Peluang bahwa perubahan itu hanya kebetulan. ", strong("Makin kecil makin meyakinkan."),
          "Batas yang umum dipakai adalah di bawah 0,05, artinya peluang kebetulannya kurang dari 5%.")),
      accordion_panel("Hub, bottleneck, degree, betweenness",
        p(strong("Hub"), " adalah protein dengan banyak koneksi, seperti orang yang punya banyak teman.",
          strong("Bottleneck"), " adalah protein yang menjadi jembatan antarkelompok, seperti penghubung antar dua kota.",
          "Jumlah koneksi disebut ", em("degree"), ", sedangkan seberapa sering menjadi jembatan disebut ", em("betweenness"), ".")),
      accordion_panel("Jaringan PPI dan skor STRING",
        p("PPI (protein-protein interaction) adalah jaringan yang menunjukkan protein mana yang saling bekerja sama.",
          "STRING adalah basis data publik penyedia informasi ini. Skor STRING berkisar 0 sampai 1000;",
          "makin tinggi makin kuat bukti kerja sama kedua protein."))
    )
  ),

  # ======================== 2. GEN YANG BERUBAH ==============================
  nav_panel("Transkriptomik DESeq2",
    layout_sidebar(
      sidebar = sidebar(width = 320,
        h4("Atur seleksi gen"),
        sliderInput("lfc", "Seberapa besar perubahan minimal?", 0, 4, 1, 0.25),
        helpText("1 = minimal 2 kali lipat, 2 = minimal 4 kali lipat. Makin besar, makin sedikit gen yang lolos."),
        sliderInput("padj", "Seberapa ketat tingkat keyakinan?", 0, 0.10, 0.05, 0.005),
        helpText("Makin kecil angkanya, makin ketat dan makin meyakinkan."),
        sliderInput("topn", "Jumlah gen yang ditampilkan di heatmap", 15, 50, 30, 5),
        radioButtons("warna", "Warnai titik pasien (grafik PCA) menurut",
                     c("Tingkat keparahan" = "severity_group", "Subtipe klinis" = "clinical_subtype")),
        uiOutput("hitung"),
        downloadButton("unduh_deg", "Unduh daftar gen (CSV)")
      ),
      pengantar("Gen mana yang berubah saat dengue menjadi berat?",
        "Setiap gen dibandingkan antara pasien berat dan ringan. Anda bisa menggeser pengaturan di samping untuk memperketat atau melonggarkan seleksi, lalu lihat bagaimana grafik berubah."),
      kartu("1. Peta perubahan gen (volcano plot)", plotlyOutput("volcano", height = 450),
        baca = tags$ul(
          tags$li("Satu titik adalah satu gen. Arahkan kursor ke titik untuk melihat namanya."),
          tags$li(strong("Merah, sisi kanan:"), " gen lebih aktif pada dengue berat."),
          tags$li(strong("Biru, sisi kiri:"), " gen kurang aktif pada dengue berat."),
          tags$li(strong("Abu-abu:"), " tidak cukup berbeda atau kurang meyakinkan."),
          tags$li("Makin ke atas, makin meyakinkan. Makin ke pinggir, makin besar perubahannya.")),
        kesimpulan = "Titik berwarna di pojok kanan atas dan kiri atas adalah gen yang paling jelas membedakan dengue berat dari dengue ringan. Merekalah kandidat utama."),
      kartu("2. Apakah pasien berat dan ringan tampak berbeda? (PCA)", plotlyOutput("pcaplot", height = 420),
        baca = tags$ul(
          tags$li("Satu titik adalah satu pasien."),
          tags$li("Pasien yang letaknya berdekatan punya pola aktivitas gen yang mirip."),
          tags$li("Jika titik merah dan biru mengelompok terpisah, berarti kedua kelompok punya pola gen yang berbeda."),
          tags$li("Persen pada nama sumbu menunjukkan seberapa banyak perbedaan antarpasien yang terwakili sumbu itu.")),
        kesimpulan = "Jika titik merah dan biru mengelompok terpisah, itu bukti kuat bahwa dengue berat punya 'sidik jari' gen yang berbeda dari dengue ringan."),
      kartu("3. Pola aktivitas gen di setiap pasien (heatmap)", plotOutput("heat", height = 650),
        baca = tags$ul(
          tags$li("Setiap baris adalah satu gen, setiap kolom adalah satu pasien."),
          tags$li(strong("Merah:"), " gen lebih aktif dari rata-ratanya. ", strong("Biru:"), " lebih rendah dari rata-ratanya."),
          tags$li("Gen dan pasien yang polanya mirip dikelompokkan berdekatan (garis cabang di pinggir)."),
          tags$li("Pita warna di atas menunjukkan kelompok pasien (keparahan dan subtipe).")),
        kesimpulan = "Blok merah dan biru yang tampak berbeda antara pasien berat dan ringan menandakan gen-gen tersebut benar-benar berpotensi menjadi pembeda."),
      kartu("Daftar gen yang lolos seleksi", DTOutput("tab_deg"),
        baca = "Tabel ini mengikuti pengaturan di samping. Klik judul kolom untuk mengurutkan, atau ketik di kotak bawah judul untuk menyaring.")
    )
  ),

  # ========================= 3. JARINGAN PROTEIN =============================
  nav_panel("Jaringan PPI & Hub",
    layout_sidebar(
      sidebar = sidebar(width = 320,
        h4("Atur tampilan jaringan"),
        sliderInput("skor", "Seberapa kuat hubungan yang ditampilkan?", 400, 900, 700, 50),
        helpText("Skor STRING. Makin tinggi, makin sedikit hubungan tetapi makin kuat buktinya."),
        selectInput("peran", "Protein yang ditampilkan",
                    c("Semua protein" = "Semua",
                      "Hub dan bottleneck (paling berpengaruh)" = "Hub & Bottleneck",
                      "Hub saja (banyak koneksi)" = "Hub",
                      "Bottleneck saja (jembatan)" = "Bottleneck")),
        sliderInput("topk", "Jumlah protein di tabel peringkat", 5, 20, 10),
        downloadButton("unduh_ppi", "Unduh peringkat (CSV)"),
        helpText("Jumlah koneksi dan skor jembatan dihitung sekali pada skor 400.",
                 "Slider skor hanya menyaring hubungan yang digambar.")
      ),
      pengantar("Protein mana yang berperan sentral?",
        "Gen yang berubah jarang bekerja sendirian. Jaringan ini menunjukkan protein mana yang saling berhubungan. Protein yang terhubung dengan banyak protein lain kemungkinan berperan penting."),
      uiOutput("topologi"),
      kartu("Peta hubungan antarprotein", tagList(
              visNetworkOutput("graf", height = 600),
              div(class = "legenda p-2",
                  span(span(class = "titik", style = paste0("background:", MERAH)), "lebih aktif pada dengue berat"),
                  span(span(class = "titik", style = paste0("background:", NAVY)), "kurang aktif pada dengue berat"))),
        baca = tags$ul(
          tags$li("Lingkaran adalah protein, garis adalah hubungan antarprotein."),
          tags$li("Makin besar lingkaran, makin banyak 'teman' proteinnya."),
          tags$li("Klik satu lingkaran untuk menyorot protein yang terhubung langsung dengannya."),
          tags$li("Arahkan kursor ke lingkaran untuk melihat rinciannya.")),
        kesimpulan = "Lingkaran besar dengan banyak garis adalah protein kunci. Jika jaringan ini sebuah kota, merekalah pusat keramaiannya."),
      kartu("Siapa yang paling berpengaruh? (koneksi vs jembatan)", plotlyOutput("kuadran", height = 420),
        baca = tags$ul(
          tags$li("Satu titik adalah satu protein."),
          tags$li(strong("Makin ke kanan:"), " makin banyak koneksi (hub)."),
          tags$li(strong("Makin ke atas:"), " makin sering menjadi jembatan antarkelompok (bottleneck)."),
          tags$li("Pojok kanan atas berarti protein itu unggul di keduanya.")),
        kesimpulan = "Protein di pojok kanan atas paling unggul: banyak koneksi sekaligus menjadi penghubung utama. Inilah kandidat terkuat protein kunci pada dengue berat."),
      kartu("Peringkat protein berdasarkan jumlah koneksi", DTOutput("tab_ppi"),
        baca = "Protein diurutkan dari yang paling banyak koneksinya. Kolom 'Besar perubahan (log2FC)' positif berarti lebih aktif pada dengue berat, negatif berarti kurang aktif.")
    )
  ),

  # ======================== 4. ARTI UNTUK PENYAKIT ===========================
  nav_panel("Translasi Klinis",
    pengantar("Apa artinya bagi penyakit dengue?",
      "Gen-gen kunci dikelompokkan menurut jalur kekebalan tubuh, yaitu kelompok gen yang mengatur satu jenis tugas dalam melawan infeksi. Pilih satu kelompok untuk melihat gen-gennya dan apakah gen itu naik atau turun pada dengue berat."),
    selectInput("sumbu", "Pilih kelompok jalur kekebalan", jalur$immune_axis, width = "360px"),
    uiOutput("ringkas_jalur"),
    card(card_header("Gen-gen pada kelompok ini"),
      div(class = "baca", strong("Cara membaca tabel ini"),
        "Kolom 'Besar perubahan (log2FC)' positif berarti gen lebih aktif pada dengue berat, negatif berarti kurang aktif.",
        "Kolom 'Peran di jaringan' menunjukkan apakah protein itu hub atau bottleneck."),
      DTOutput("tab_jalur"), full_screen = TRUE),
    h4("Apa yang boleh dan tidak boleh disimpulkan?"),
    layout_column_wrap(width = "300px",
      div(class = "temuan teal",
        div(class = "label", "Yang bisa disimpulkan"),
        p(class = "arti", "Ada gen-gen tertentu yang aktivitasnya berbeda antara dengue berat dan ringan,",
          "dan beberapa di antaranya berperan sentral dalam jaringan protein.",
          "Ini bisa menjadi titik awal penelitian lanjutan.")),
      div(class = "temuan",
        div(class = "label", "Yang belum bisa disimpulkan"),
        p(class = "arti", "Gen-gen ini belum terbukti sebagai penanda peringatan dini dan bukan alat diagnosis.",
          "Masih diperlukan validasi laboratorium (qRT-PCR) dan pengujian pada kelompok pasien lain yang independen."))),
    h4("Manfaat untuk pembelajaran"),
    p(class = "intro",
      "Aplikasi ini dapat dipakai mahasiswa untuk memahami hubungan antara aktivitas gen dan jaringan protein,",
      "sekaligus sebagai purwarupa penyaringan kandidat penanda biologis (biomarker) berbasis perangkat lunak terbuka.")
  ),

  # =========================== 5. SUMBER DATA ================================
  nav_panel("Sains Terbuka",
    h4("Dari mana data berasal?"),
    p(class = "sub", "Semua data yang dipakai bersifat publik sehingga siapa pun dapat memeriksa ulang hasilnya."),
    tags$ul(
      tags$li(link("NCBI GEO GSE94892",
                   "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94892"),
              ": data aktivitas gen dari sel darah pasien dengue."),
      tags$li(link("STRING v12.0", "https://string-db.org"),
              ": basis data hubungan antarprotein (takson 9606 atau manusia, lisensi CC BY 4.0)."),
      tags$li(link("Repositori GitHub Kelompok 6",
                   "https://github.com/TiyaLabs/Bioinformatika-UAS-Kelompok-6"),
              ": kode program terbuka berlisensi MIT.")
    ),
    h4("Rujukan ilmiah"),
    p("Banerjee, A., et al. (2017). RNA-Seq analysis of peripheral blood mononuclear cells",
      "reveals unique transcriptional signatures associated with disease progression in",
      "dengue patients. Translational Research, 186, 62-78.e9.",
      link("doi:10.1016/j.trsl.2017.06.007", "https://doi.org/10.1016/j.trsl.2017.06.007"),
      "PMID: 28683259."),
    p("Szklarczyk, D., et al. (2023). The STRING database in 2023.",
      "Nucleic Acids Research, 51(D1), D638-D646.",
      link("doi:10.1093/nar/gkac1000", "https://doi.org/10.1093/nar/gkac1000"),
      "PMID: 36370105."),
    p(class = "text-muted", paste(R.version.string, "| shiny, bslib, plotly, pheatmap, DT, visNetwork"))
  )
)

server <- function(input, output, session) {
  # Satu sumber klasifikasi agar semua panel Tab 2 konsisten
  kelas <- reactive({
    deg |> mutate(status = case_when(
      padj < input$padj & log2FoldChange >= input$lfc & log2FoldChange > 0 ~ "Naik",
      padj < input$padj & log2FoldChange <= -input$lfc & log2FoldChange < 0 ~ "Turun",
      TRUE ~ "Tidak signifikan"))
  })
  sig <- reactive(kelas() |> filter(status != "Tidak signifikan") |> arrange(padj))

  output$hitung <- renderUI({
    div(class = "ringkas-live",
        strong("Hasil seleksi saat ini"), br(),
        sum(sig()$status == "Naik"), " gen lebih aktif (merah)", br(),
        sum(sig()$status == "Turun"), " gen kurang aktif (biru)")
  })

  output$volcano <- renderPlotly({
    plot_ly(kelas(), x = ~log2FoldChange, y = ~neg_log10_padj, color = ~status,
            colors = WARNA, type = "scattergl", mode = "markers",
            text = ~paste0(gene_symbol, "<br>", gene_name,
                           "<br>Besar perubahan (log2FC): ", round(log2FoldChange, 2),
                           "<br>Tingkat keyakinan (padj): ", signif(padj, 3)),
            hoverinfo = "text") |>
      layout(xaxis = list(title = "Besar perubahan (kiri: turun, kanan: naik pada dengue berat)"),
             yaxis = list(title = "Tingkat keyakinan (makin tinggi makin meyakinkan)"),
             legend = list(title = list(text = "Status gen")),
             shapes = c(
               lapply(c(-input$lfc, input$lfc), function(v) list(
                 type = "line", x0 = v, x1 = v, y0 = 0, y1 = 1, yref = "paper",
                 line = list(dash = "dash", width = 1))),
               list(list(type = "line", x0 = 0, x1 = 1, xref = "paper",
                         y0 = -log10(max(input$padj, 1e-300)),
                         y1 = -log10(max(input$padj, 1e-300)),
                         line = list(dash = "dash", width = 1)))))
  })

  output$pcaplot <- renderPlotly({
    d <- pca$pca_df
    if (input$warna == "severity_group") {
      d$grup <- ifelse(d$severity_group == "Severe_Dengue", "Dengue berat", "Dengue ringan")
      cols <- c("Dengue ringan" = NAVY, "Dengue berat" = MERAH)
    } else {
      d$grup <- as.character(d$clinical_subtype)
      cols <- unname(c(NAVY, "#D97706", MERAH))
    }
    plot_ly(d, x = ~PC1, y = ~PC2, color = ~grup, colors = cols,
            type = "scatter", mode = "markers", marker = list(size = 10),
            text = ~paste0("Pasien: ", sample_id, "<br>Subtipe: ", clinical_subtype),
            hoverinfo = "text") |>
      layout(xaxis = list(title = paste0("Sumbu utama 1 (", pca$percent_var[1], "% perbedaan)")),
             yaxis = list(title = paste0("Sumbu utama 2 (", pca$percent_var[2], "% perbedaan)")),
             legend = list(title = list(text = "Kelompok")))
  })

  output$heat <- renderPlot({
    gen <- head(intersect(sig()$gene_symbol, rownames(hm$vst_mat)), input$topn)
    validate(need(length(gen) >= 2,
                  "Kurang dari 2 gen lolos seleksi. Longgarkan pengaturan: turunkan besar perubahan minimal atau naikkan batas keyakinan."))
    ann <- as.data.frame(hm$coldata[, c("clinical_subtype", "severity_group")])
    ann$severity_group <- ifelse(as.character(ann$severity_group) == "Severe_Dengue",
                                 "Berat", "Ringan")
    names(ann) <- c("Subtipe", "Keparahan")
    pheatmap(hm$vst_mat[gen, ], scale = "row", clustering_method = "ward.D2",
             color = colorRampPalette(c(NAVY, "#F7F7F7", MERAH))(100),
             annotation_col = ann,
             show_colnames = FALSE, border_color = NA)
  })

  kolom_deg <- c("gene_symbol", "gene_name", "log2FoldChange", "padj", "status")
  output$tab_deg <- renderDT(tabel(sig()[, kolom_deg]))
  output$unduh_deg <- downloadHandler(
    function() paste0("DEG_lfc", input$lfc, "_padj", input$padj, ".csv"),
    function(file) write.csv(sig(), file, row.names = FALSE))

  simpul <- reactive({
    d <- ppi$nodes_df
    if (input$peran != "Semua") d <- d[d$node_role == input$peran, ]
    d
  })
  sisi <- reactive({
    n <- simpul()$gene_symbol
    ppi$edges_df |>
      filter(combined_score >= input$skor, from_symbol %in% n, to_symbol %in% n)
  })
  aktif <- reactive(simpul() |>
    filter(gene_symbol %in% c(sisi()$from_symbol, sisi()$to_symbol)))

  output$topologi <- renderUI({
    nv <- nrow(aktif())
    ne <- nrow(sisi())
    dens <- if (nv >= 2L) 2 * ne / (nv * (nv - 1)) else 0
    dens_txt <- gsub("\\.", ",", sprintf("%.4f", dens))
    div(class = "ringkas-live",
        "Yang sedang ditampilkan: ", strong(nv), " protein, ",
        strong(ne), " hubungan antarprotein, dan densitas graf ",
        strong(dens_txt), ".")
  })

  output$graf <- renderVisNetwork({
    validate(need(nrow(sisi()) > 0,
                  "Tidak ada hubungan yang cocok. Turunkan skor hubungan atau pilih 'Semua protein'."))
    nodes <- aktif() |> transmute(
      id = gene_symbol, label = gene_symbol,
      x = layout_x * 120, y = layout_y * 120,
      value = degree,
      color = ifelse(direction == "Up-regulated", MERAH, NAVY),
      title = paste0("<b>", gene_symbol, "</b><br>", node_role,
                     "<br>Jumlah koneksi: ", degree,
                     "<br>Skor jembatan: ", round(betweenness, 1),
                     "<br>Besar perubahan (log2FC): ", round(log2FoldChange, 2)))
    edges <- sisi() |> transmute(from = from_symbol, to = to_symbol)
    visNetwork(nodes, edges) |>
      visNodes(shape = "dot", physics = FALSE) |>
      visEdges(color = list(color = "#CBD5E1"), smooth = FALSE) |>
      visOptions(highlightNearest = TRUE) |>
      visPhysics(enabled = FALSE)
  })

  output$kuadran <- renderPlotly({
    validate(need(nrow(simpul()) > 0, "Tidak ada protein dengan peran ini."))
    q_deg <- ppi$graph_stats$q75_degree
    q_bet <- ppi$graph_stats$q75_betweenness
    plot_ly(simpul(), x = ~degree, y = ~betweenness, color = ~node_role,
            type = "scatter", mode = "markers",
            text = ~paste0(gene_symbol, "<br>Koneksi: ", degree,
                           "<br>Skor jembatan: ", round(betweenness, 1)),
            hoverinfo = "text") |>
      layout(xaxis = list(title = "Jumlah koneksi (makin ke kanan makin banyak)"),
             yaxis = list(title = "Peran sebagai jembatan (makin ke atas makin sering)"),
             legend = list(title = list(text = "Peran")),
             shapes = list(
               list(type = "line", x0 = q_deg, x1 = q_deg, y0 = 0, y1 = 1, yref = "paper",
                    line = list(dash = "dash", width = 1, color = "#475569")),
               list(type = "line", x0 = 0, x1 = 1, xref = "paper", y0 = q_bet, y1 = q_bet,
                    line = list(dash = "dash", width = 1, color = "#475569"))
             ),
             annotations = list(
               list(x = q_deg, y = 1, yref = "paper", text = paste0("Q75 Degree = ", gsub("\\.", ",", sprintf("%.2f", q_deg))),
                    showarrow = FALSE, xanchor = "left", yanchor = "top", xshift = 4,
                    font = list(size = 10, color = "#475569")),
               list(x = 1, xref = "paper", y = q_bet, text = paste0("Q75 Betweenness = ", gsub("\\.", ",", sprintf("%.2f", q_bet))),
                    showarrow = FALSE, xanchor = "right", yanchor = "bottom", yshift = 4,
                    font = list(size = 10, color = "#475569"))
             ))
  })

  kolom_ppi <- c("gene_symbol", "degree", "betweenness", "node_role", "log2FoldChange")
  peringkat <- reactive(simpul() |> arrange(desc(degree), desc(betweenness)))
  output$tab_ppi <- renderDT(tabel(head(peringkat()[, kolom_ppi], input$topk)))
  output$unduh_ppi <- downloadHandler(
    "sentralitas_ppi.csv",
    function(file) write.csv(peringkat()[, kolom_ppi], file, row.names = FALSE))

  baris <- reactive(jalur[jalur$immune_axis == input$sumbu, ])
  output$ringkas_jalur <- renderUI({
    b <- baris()
    div(class = "ringkas-live",
        "Pada kelompok ini ada ", strong(b$n_lcc_genes), " gen di jaringan protein: ",
        strong(b$n_up_lcc), " lebih aktif dan ", strong(b$n_down_lcc),
        " kurang aktif pada dengue berat.", br(),
        "Protein paling berpengaruh (hub & bottleneck): ", strong(b$core_genes), ".")
  })
  output$tab_jalur <- renderDT({
    gen <- strsplit(baris()$key_lcc_genes, ", ")[[1]]
    tabel(ppi$nodes_df[ppi$nodes_df$gene_symbol %in% gen, kolom_ppi])
  })
}

shinyApp(ui, server)
