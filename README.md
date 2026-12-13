# Respons Imun Inang pada Demam Berdarah Dengue

Purwarupa analitik transkriptomik dan jaringan interaksi protein (PPI) **DengueNet Explorer** oleh Kelompok 6 untuk Proyek Ujian Akhir Semester (UAS) Mata Kuliah Bioinformatika, Program Studi S1 Sains Data, FMIPA, Universitas Negeri Surabaya (TA 2026/2027).

Proyek ini membandingkan profil ekspresi gen sel mononuklear darah tepi (PBMC) pasien dengue berat (DHF dan DSS) terhadap dengue ringan (DF) dari NCBI GEO (`GSE94892`), lalu memetakan gen diferensial teratas ke jejaring interaksi protein `STRING v12.0` untuk mengidentifikasi protein pengendali utama (*hub* dan *bottleneck*) sebagai kandidat penanda biologis dalam mendukung **SDG 3** (Kehidupan Sehat dan Sejahtera) dan **SDG 12** (Sains Terbuka).

## Identitas Proyek dan Tim (Kelompok 6)

| Peran | Nama | NIM | Cabang Git | Fokus Kontribusi |
|---|---|---|---|---|
| Ketua & Anggota 1 (Bioinformatika) | Aufatir Diaul Haq | 23031554127 | `feat/rnaseq` | Kurasi `GSE94892`, pemodelan `DESeq2`, pemetaan HGNC, 3 `.rds`, `fig01` sampai `fig03` |
| Anggota 2 (Graf & Jaringan) | Achmad Baharuddin Al Anshory | 23031554008 | `feat/ppi-network` | Jejaring PPI `STRINGdb v12.0` + `igraph`, sentralitas *hub*/*bottleneck*, 2 `.rds`, `fig04` sampai `fig05` |
| Anggota 3 (R Shiny & Integrasi) | Nurus Shobah Hidayati | 23031554163 | `main` | Aplikasi web interaktif 5 tab (`app.R`), publikasi `shinyapps.io`, lisensi, integrasi laporan |

- **Topik proyek:** Respons Imun Inang pada Demam Berdarah Dengue
- **Aplikasi daring (`shinyapps.io`):** <https://kelompok6-bioinfo.shinyapps.io/denguenet-kelompok6/>

## Pertanyaan Riset

1. Pada skala transkriptomik (RNA-Seq), gen apa pada PBMC pasien dengue berat (DHF/DSS) yang berubah ekspresinya secara signifikan (`|log2FC| >= 1`, `padj < 0,05`) dibandingkan pasien dengue ringan (DF)?
2. Pada skala jaringan interaksi protein (PPI), protein mana yang menduduki peringkat tertinggi sebagai simpul *hub* (*degree*) sekaligus *bottleneck* (*betweenness centrality*) di jejaring `STRING v12.0`?
3. Pada skala translasi kesehatan (SDG 3), bagaimana penyajian hasil `DESeq2` dan sentralitas PPI di aplikasi R Shiny mendukung eksplorasi kandidat penanda keparahan dengue secara terbuka dan interaktif?

## Ringkasan Metodologi dan Hasil Terverifikasi

Seluruh komputasi berat dipisahkan ke skrip lokal [01_preprocessing.R](01_preprocessing.R) dan hasilnya disimpan sebagai lima objek dasar R terkompresi `xz` di `data_processed/` (total `1.283,4 KB` / `1,25 MB`, bebas objek Bioconductor/S4), sehingga [app.R](app.R) memuat cepat di `shinyapps.io`.

1. **Transkriptomik RNA-Seq (`DESeq2`, Bagian A):** dari 39 sampel `GSE94892` (39.376 `GeneID`), 8 kontrol *Other Febrile Illness* (OFI) dikeluarkan dari kontras utama agar kelompok referensi murni mewakili DF. Pada 31 sampel dengue (`24 Severe_Dengue` [9 DHF, 15 DSS] vs `7 Mild_Dengue` [DF]), sebanyak 20.577 gen lolos pra-penyaringan (`count >= 10` pada minimal 7 sampel) dan 19.913 gen terpetakan ke simbol HGNC unik. Pemodelan Binomial Negatif, uji Wald, penyusutan `apeglm`, dan koreksi FDR menghasilkan **2.174 DEG signifikan** (`1.032` *up-regulated*, `1.142` *down-regulated*). PCA berbasis VST (`ntop = 500`) menjelaskan **45,2%** variansi pada PC1 dan **15,6%** pada PC2.
2. **Jaringan PPI (`STRING v12.0` dan `igraph`, Bagian B):** untuk mencegah graf *hairball*, masukan dibatasi pada **Top 300 DEG** ber-`padj` terkecil (205 naik, 95 turun). Sebanyak **181/300** simbol terpetakan unik 1-ke-1 ke `STRING v12.0` (`60,3%`). *Largest Connected Component* (LCC) pada graf tak berarah bersih (`is_simple = TRUE`, `weights = NA`) mencakup **88 simpul** dan **287 sisi** (97 sisi skor `>= 700`, densitas `0,0750`), dengan **10 gen *Core Hub & Bottleneck*** pada irisan kuartil atas (`Q75 Degree = 10,25`, `Q75 Betweenness = 171,20`): *CEACAM8*, *LTF*, *CTSG*, *ITGAX*, *BCL6*, *CD27*, *SDC1*, *CD79A*, *MZB1*, dan *TNFRSF17*.

## Arsitektur Aplikasi R Shiny (5 Tab)

| Tab Navigasi | Fungsi Utama | Sumber Data `.rds` |
|---|---|---|
| `Ringkasan & SDG 3` | Ringkasan metrik kohort, proporsi gen naik/turun, 3 protein paling sentral, tabel keselarasan SDG 3 & SDG 12, panduan baca, glosarium istilah | `deseq_results.rds`, `pca_data.rds`, `ppi_network.rds`, `ppi_hub_summary.rds` |
| `Transkriptomik DESeq2` | Slider `|log2FC|`, `padj`, dan Top-N Heatmap; pemilih warna PCA; Volcano Plot (`plotly`); PCA (`plotly`); Clustered Heatmap (`pheatmap`); tabel `DT` + unduh CSV | `deseq_results.rds`, `pca_data.rds`, `heatmap_bundle.rds` |
| `Jaringan PPI & Hub` | Slider skor `STRING` (400 sampai 900, baku 700), filter peran simpul, slider Top-K, ringkasan simpul/sisi/densitas, graf interaktif (`visNetwork`) dengan tata letak pra-komputasi, kuadran sentralitas (`plotly`) bergaris Q75, tabel `DT` + unduh CSV | `ppi_network.rds`, `ppi_hub_summary.rds` |
| `Translasi Klinis` | Pemilih 4 sumbu jalur imun dengue, tabel gen kunci per jalur, batas kesimpulan klinis, nilai guna pembelajaran | `ppi_network.rds`, `ppi_hub_summary.rds` |
| `Sains Terbuka` | Tautan sumber data publik (`GSE94892`, `STRING v12.0`, GitHub), sitasi publikasi asli, pernyataan lisensi, versi R/paket | Statis dan metadata sesi R |

## Tangkapan Layar Aplikasi (`shinyapps.io`)

Tangkapan layar antarmuka **DengueNet Explorer** yang berjalan langsung di `https://kelompok6-bioinfo.shinyapps.io/denguenet-kelompok6/`:

### Tab 1: Ringkasan & SDG 3
![Tab 1 Ringkasan dan SDG 3](figures/shiny_tab1_ringkasan.png)

### Tab 2: Transkriptomik DESeq2
![Tab 2 Transkriptomik DESeq2](figures/shiny_tab2_deseq2.png)

### Tab 3: Jaringan PPI & Hub
![Tab 3 Jaringan PPI dan Hub](figures/shiny_tab3_ppi.png)

### Tab 4: Translasi Klinis
![Tab 4 Translasi Klinis](figures/shiny_tab4_translasi.png)

## Struktur Repositori

```text
bioinformatika-uas-kelompok-06/
├── README.md                                  # Dokumentasi proyek dan panduan reprodusibilitas
├── LICENSE                                    # Lisensi MIT
├── .gitignore                                 # Mengecualikan data_raw/, report/, berkas R lokal
├── .rscignore                                 # Mengecualikan 01_preprocessing.R, data_raw/, figures/, report/ saat deploy Shiny
├── 01_preprocessing.R                         # Skrip tunggal prapemrosesan (Bagian A: DESeq2, Bagian B: PPI)
├── app.R                                      # Aplikasi R Shiny 5 tab (hanya paket CRAN)
├── data_processed/                            # 5 berkas .rds terkompresi xz (total 1.283,4 KB)
│   ├── deseq_results.rds                      # Hasil DESeq2 + simbol HGNC unik (19.913 gen)
│   ├── pca_data.rds                           # Koordinat PCA VST Top-500 & persentase variansi
│   ├── heatmap_bundle.rds                     # Matriks VST Top-100 DEG & metadata klinis
│   ├── ppi_network.rds                        # Simpul LCC, sisi STRING >= 400, metrik & layout FR
│   └── ppi_hub_summary.rds                    # Peringkat Top-15 hub/bottleneck, 10 core, 4 sumbu imun
└── figures/                                   # 5 grafik cetak 300 DPI + 4 tangkapan layar UI Shiny
    ├── fig01_pca_vst.png                      # Plot PCA VST (PC1 45,2%, PC2 15,6%)
    ├── fig02_volcano_deseq2.png               # Volcano Plot (1.032 Up, 1.142 Down)
    ├── fig03_heatmap_top30.png                # Clustered Heatmap Top-30 DEG (Row Z-Score, ward.D2)
    ├── fig04_ppi_network_hubs.png             # Graf PPI LCC (88 simpul, 287 sisi, 10 Core)
    ├── fig05_centrality_hub_bottleneck.png    # Kuadran Degree vs Betweenness & Top-10 Hub/Bottleneck
    ├── shiny_tab1_ringkasan.png               # Tangkapan layar Tab 1 di shinyapps.io
    ├── shiny_tab2_deseq2.png                  # Tangkapan layar Tab 2 di shinyapps.io
    ├── shiny_tab3_ppi.png                     # Tangkapan layar Tab 3 di shinyapps.io
    └── shiny_tab4_translasi.png               # Tangkapan layar Tab 4 di shinyapps.io
```

Berkas mentah unduhan GEO/STRING (`data_raw/`) dan draf laporan internal (`report/`) dikecualikan melalui [.gitignore](.gitignore), sedangkan publikasi `shinyapps.io` dibatasi ke [app.R](app.R) dan `data_processed/` melalui [.rscignore](.rscignore).

## Lingkungan R dan Daftar Paket

Eksekusi penuh [01_preprocessing.R](01_preprocessing.R) terverifikasi pada **R 4.6.1** (`x86_64-w64-mingw32`) dengan versi paket berikut:

- **Paket Bioconductor (`01_preprocessing.R`):** `DESeq2` (`1.52.0`), `apeglm` (`1.34.0`), `org.Hs.eg.db` (`3.23.1`), `AnnotationDbi` (`1.74.0`), `STRINGdb` (`2.24.3`).
- **Paket CRAN (`01_preprocessing.R`):** `igraph` (`2.3.4`), `dplyr` (`1.2.1`), `tidyr` (`1.3.2`), `tibble` (`3.3.1`), `readr` (`2.2.0`), `ggplot2` (`4.0.5`), `ggrepel` (`0.9.8`), `pheatmap` (`1.0.13`), `gridExtra` (`2.3.1`).
- **Paket CRAN (`app.R`, nol ketergantungan Bioconductor):** `shiny` (`1.16.0`), `bslib` (`0.12.0`), `dplyr` (`1.2.1`), `ggplot2` (`4.0.5`), `plotly` (`4.12.1`), `pheatmap` (`1.0.13`), `DT` (`0.34.0`), `visNetwork` (`2.1.4`).

### Instalasi Paket

```r
# 1. Paket CRAN untuk aplikasi R Shiny (app.R)
install.packages(c(
  "shiny", "bslib", "dplyr", "ggplot2",
  "plotly", "pheatmap", "DT", "visNetwork"
))

# 2. Tambahan paket CRAN & Bioconductor untuk meregenerasi data dari awal (01_preprocessing.R)
install.packages(c(
  "igraph", "tidyr", "tibble", "readr",
  "ggrepel", "gridExtra", "BiocManager"
))
BiocManager::install(c("DESeq2", "apeglm", "org.Hs.eg.db", "AnnotationDbi", "STRINGdb"))
```

## Langkah Reprodusibilitas (Dua Tahap)

Jalankan perintah berikut dari folder akar repositori (`bioinformatika-uas-kelompok-06/`):

1. **Tahap 1, regenerasi berkas `.rds` dan grafik 300 DPI (opsional jika ingin mengulang dari data mentah):**
   ```r
   source("01_preprocessing.R")
   ```
   Atau melalui terminal: `Rscript 01_preprocessing.R`. Skrip akan mengunduh `GSE94892` dan berkas referensi `STRING v12.0` ke `data_raw/` secara idempoten, memverifikasi integritas matriks dan kontrak 5 berkas `.rds` di `data_processed/`, serta menulis 5 grafik ke `figures/`.

2. **Tahap 2, menjalankan aplikasi R Shiny secara lokal:**
   ```r
   shiny::runApp()
   ```
   Untuk publikasi selektif ke `shinyapps.io` tanpa menyertakan `data_raw/`, `figures/`, atau `report/`:
   ```r
   rsconnect::deployApp(
     appName = "denguenet-kelompok6",
     appFiles = c("app.R", list.files("data_processed", full.names = TRUE))
   )
   ```

## Sumber Data Publik, Sitasi, dan Lisensi (SDG 12)

| Sumber / Metode | Pengenal / Versi | Lisensi | Tautan Resmi |
|---|---|---|---|
| Dataset RNA-Seq PBMC Dengue | `GSE94892` (`GRCh38.p13` raw integer counts + `series_matrix`) | Domain publik NCBI GEO | [NCBI GEO GSE94892](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94892) |
| Jejaring Interaksi Protein | `STRING v12.0` (`Homo sapiens`, takson `9606`, `network_type = "full"`) | CC BY 4.0 | [STRING-db](https://string-db.org) |
| Kode Sumber Proyek | Repositori Kelompok 6 | MIT License | [LICENSE](LICENSE) |

**Sitasi rujukan ilmiah:**

- Banerjee, A., Shukla, S., Pandey, A. D., Goswami, S., Bandyopadhyay, B., Ramachandran, V., et al. (2017). RNA-Seq analysis of peripheral blood mononuclear cells reveals unique transcriptional signatures associated with disease progression in dengue patients. *Translational Research*, 186, 62-78.e9. <https://doi.org/10.1016/j.trsl.2017.06.007> (PMID: `28683259`)
- Csardi, G., & Nepusz, T. (2006). The igraph software package for complex network research. *InterJournal*, Complex Systems, 1695. <https://igraph.org>
- Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550. <https://doi.org/10.1186/s13059-014-0550-8> (PMID: `25516281`)
- Szklarczyk, D., Kirsch, R., Koutrouli, M., Nastou, K., Mehryary, F., Hachilif, R., et al. (2023). The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. *Nucleic Acids Research*, 51(D1), D638-D646. <https://doi.org/10.1093/nar/gkac1000> (PMID: `36370105`)
- Zhu, A., Ibrahim, J. G., & Love, M. I. (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics*, 35(12), 2084-2092. <https://doi.org/10.1093/bioinformatics/bty895>

## Batasan Penelitian

Seluruh gen diferensial dan protein pengendali jaringan pada proyek ini merupakan kandidat hasil penyaringan komputasi (*in silico*) dari data PBMC campuran tanpa dekonvolusi sel tunggal, bukan alat diagnosis klinis siap pakai. Validasi laboratorium (seperti qRT-PCR) pada kohort pasien independen masih diperlukan sebelum penerapan klinis.
