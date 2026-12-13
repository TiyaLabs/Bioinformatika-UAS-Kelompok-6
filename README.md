# 🦟 Respons Imun Inang pada Demam Berdarah Dengue

**Proyek UAS Bioinformatika, Kelompok 6** · Aplikasi web: **DengueNet Explorer**

Proyek ini membandingkan aktivitas gen pada sel darah pasien **dengue berat vs dengue ringan**, lalu mencari protein yang paling sentral dalam jaringan interaksinya sebagai kandidat penanda keparahan penyakit.

## 🎓 Informasi proyek

| | |
|---|---|
| **Mata kuliah** | Bioinformatika |
| **Program studi** | S1 Sains Data, FMIPA, Universitas Negeri Surabaya |
| **Tahun akademik** | 2026/2027 |
| **Kelompok** | 6 |
| **Topik** | Respons Imun Inang pada Demam Berdarah Dengue (topik Kelompok 2 pada panduan UAS) |
| **Target SDGs** | SDG 3 (Kehidupan Sehat dan Sejahtera) dan SDG 12 (sains terbuka) |
| **Dataset** | NCBI GEO [GSE94892](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94892) |
| **Aplikasi daring** | 🚀 <https://kelompok6-bioinfo.shinyapps.io/denguenet-kelompok6/> |

## 🎯 Pertanyaan penelitian

1. **Gen mana** yang ekspresinya berbeda antara pasien dengue berat dan ringan?
2. **Protein mana** dari gen-gen tersebut yang menjadi *hub* dan *bottleneck* dalam jaringan interaksi protein (PPI)?

## ✅ Cakupan sesuai panduan UAS

| Komponen wajib | Implementasi di proyek ini | Lokasi |
|---|---|---|
| Analisis ekspresi diferensial | DESeq2 (Binomial Negatif, uji Wald, koreksi FDR), dengue berat vs ringan | `01_preprocessing.R` |
| Plot PCA | Pengelompokan pasien dan variansi data, bisa diwarnai menurut keparahan atau subtipe klinis | Menu *Transkriptomik DESeq2* |
| Volcano plot | Gen signifikan (padj terhadap log2 fold change), ambang bisa diatur | Menu *Transkriptomik DESeq2* |
| Clustered heatmap | Gen teratas yang terekspresi diferensial | Menu *Transkriptomik DESeq2* |
| Ekstensi sains data (Pertemuan 13) | Jaringan PPI dengan STRINGdb dan igraph, hub dan bottleneck lewat metrik *degree* dan *betweenness centrality* | `01_preprocessing.R`, menu *Jaringan PPI & Hub* |
| Aplikasi web interaktif (Pertemuan 14-15) | R Shiny di shinyapps.io, dengan penjelasan yang dibuat mudah dipahami orang awam sebagai media belajar | `app.R` |
| Etika sains terbuka (SDG 12) | Nomor aksesi, sitasi publikasi asli, dan lisensi data dicantumkan di aplikasi | Menu *Sains Terbuka* |
| Laporan teknis (PDF) | Pendahuluan, metodologi, interpretasi visual, arsitektur Shiny, simpulan | Folder `laporan/` |

## 🔬 Alur analisis

Data RNA-Seq GEO GSE94892 ➡️ DESeq2 (gen berubah) ➡️ PCA, volcano plot, heatmap ➡️ jaringan STRING v12.0 ➡️ hub & bottleneck ➡️ aplikasi Shiny.

Komputasi berat dijalankan sekali di `01_preprocessing.R` dan disimpan sebagai `.rds` di `data_processed/`, sehingga aplikasi ringan dan tidak mengalami *timeout* di shinyapps.io.

## 🌐 Isi aplikasi

| Menu | Isi |
|---|---|
| 🏠 Ringkasan & SDG 3 | Temuan utama, protein paling berpengaruh, dan panduan cara membaca analisis |
| 🧬 Transkriptomik DESeq2 | Volcano plot, PCA, heatmap, dan tabel gen yang berubah |
| 🕸️ Jaringan PPI & Hub | Peta interaksi protein serta peringkat hub dan bottleneck |
| 🩺 Translasi Klinis | Gen kunci per jalur kekebalan tubuh dan batas kesimpulannya |
| 🔓 Sains Terbuka | Sumber data, lisensi, dan sitasi |

## 📁 Struktur repositori

```text
├── app.R                # aplikasi Shiny
├── 01_preprocessing.R   # DESeq2, PCA, jaringan STRING, hub/bottleneck
├── data_processed/      # hasil olahan (.rds) yang dibaca aplikasi
├── figures/             # gambar hasil analisis
├── laporan/             # laporan akhir: kode knit (.Rmd) dan hasil PDF
│   ├── laporan.Rmd
│   └── laporan.pdf
└── LICENSE
```

## 📄 Laporan

Laporan teknis lengkap ada di folder [`laporan/`](laporan/):

- 📕 [`laporan.pdf`](laporan/laporan.pdf): hasil akhir yang siap dibaca
- 📝 [`laporan.Rmd`](laporan/laporan.Rmd): kode R Markdown untuk membuat ulang PDF dengan *knit* di RStudio

## 💻 Menjalankan ulang

```r
install.packages(c("shiny", "bslib", "dplyr", "ggplot2",
                   "plotly", "pheatmap", "DT", "visNetwork"))
shiny::runApp()   # jalankan dari folder proyek
```

☁️ Deploy: `rsconnect::deployApp(appName = "denguenet-kelompok6", appFiles = c("app.R", list.files("data_processed", full.names = TRUE)))`

## ⚠️ Batasan

Hasilnya penyaringan komputasi (*in silico*): gen dan protein yang muncul hanyalah **kandidat**, belum tervalidasi, dan **bukan alat diagnosis**.

## 📚 Sumber data dan sitasi

- 🧪 NCBI GEO [GSE94892](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94892)
- 🔗 [STRING v12.0](https://string-db.org) (CC BY 4.0)
- 📖 Banerjee, A., et al. (2017). *Translational Research*, 186, 62-78.e9. [doi:10.1016/j.trsl.2017.06.007](https://doi.org/10.1016/j.trsl.2017.06.007)
- 📖 Szklarczyk, D., et al. (2023). *Nucleic Acids Research*, 51(D1), D638-D646. [doi:10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000)

## 👥 Anggota Kelompok 6

| Nama | NIM |
|---|---|
| 👩‍🔬 Nurus Shobah Hidayati | 23031554163 |
| 👨‍🏫 Achmad Baharuddin A | 23031554008 |
| 👨‍💻 Aufatir Diaul Haq | 23031554127 |

## 📜 Lisensi

Kode dirilis di bawah [Lisensi MIT](LICENSE).
