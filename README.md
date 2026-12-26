# REVIEW ANALISIS PENERAPAN MODEL SURVIVAL SPASIAL BERBASIS INFERENSI BAYESIAN MENGGUNAKAN COX PROPORTIONAL HAZARDS DAN ACCELERATED FAILURE TIME PADA KASUS DEFORESTASI DI INDONESIA SERTA PENAMBAHAN PENGEMBANGAN VARIABEL BARU LUAS HUTAN TERBAKAR

Program R untuk proyek UAS Mathematical Modelling, Group D, Universitas Katolik Parahyangan, 2026/2027.

Program ini mengembangkan skripsi Nathanael Filio Enrico (2026) dengan menambahkan **satu variabel baru, yaitu luas kebakaran hutan dan lahan**. Struktur model, prior, dan definisi deforestasi tetap mengikuti skripsi. Model asli dan model pengembangan dibandingkan dengan Deviance Information Criterion (DIC).

**Kode program: [Program_R_UAS.R](Program_R_UAS.R)**

## Anggota kelompok

- Grace Natasha Ivana
- I Gede Putu Oka Pramana Putra
- Vione Cheneva Sinando
- Timothy Rusman

## Isi repository

| File atau folder | Isi |
|---|---|
| `Program_R_UAS.R` | Seluruh kode program dalam satu file |
| `data/dataset.csv` | Data 497 kabupaten/kota: status kejadian, waktu survival, dan variabel bebas |
| `data/W34_usulan.csv` | Matriks ketetanggaan 34 provinsi |
| `data/luas-karhutla-provinsi.xlsx` | Luas kebakaran hutan dan lahan per provinsi (SiPongi) |
| `hasil/` | Tabel, gambar, dan trace plot yang dihasilkan program |

## Data

- **Kejadian:** kehilangan kumulatif paling sedikit 15% dari luas hutan awal tahun 2004.
- **Periode:** 2004-2024. Daerah yang tidak mencapai batas 15% tersensor kanan pada waktu 20 tahun.
- **Variabel baru (`terbakar`):** luas kebakaran hutan dan lahan tingkat provinsi tahun 2004, dalam hektare. Semua kabupaten/kota dalam satu provinsi mendapat nilai provinsinya, lalu nilainya distandardisasi.

## Model

Setiap model dijalankan dua kali, yaitu tanpa dan dengan variabel `terbakar`.

| Model | Variabel bebas pada model asli |
|---|---|
| CPH 1 | tambang, perkebunan, hutan, sawit, pulau |
| CPH 2 | PDRB, tambang, sawit |
| Weibull AFT | tambang, penduduk, perkebunan, hutan, sawit, pulau |
| Exponential AFT | tambang, penduduk, perkebunan, hutan, sawit, pulau |

Semua model memuat efek spasial terstruktur (ICAR) dan tidak terstruktur antarprovinsi. Parameter diestimasi dengan MCMC (Metropolis-Hastings dan Gibbs): 10.000 iterasi, burn-in 5.000, dan 4 rantai untuk tiap model.

## Hasil DIC

| Model | Skripsi | Model asli (dihitung ulang) | Dengan luas kebakaran |
|---|---:|---:|---:|
| CPH 1 | 1659 | 1663,9 | 1664,2 |
| CPH 2 | 1752 | 1739,8 | 1739,4 |
| Weibull AFT | 1157 | 1158,0 | 1158,3 |
| Exponential AFT | 1393 | 1396,1 | 1395,4 |

DIC yang lebih kecil menunjukkan model yang lebih baik. Perubahan DIC pada keempat model kurang dari 1 dan interval kredibel 95% koefisien `terbakar` memuat nol. Jadi, penambahan luas kebakaran tidak memperbaiki model secara berarti.

## Cara menjalankan

Yang dibutuhkan: R versi 4.0 atau lebih baru dan RStudio.

1. Klik **Code > Download ZIP** di halaman ini, lalu ekstrak.
2. Di RStudio, pilih **Session > Set Working Directory > Choose Directory**, lalu pilih folder yang berisi `Program_R_UAS.R`.
3. Pasang paket (cukup sekali):

   ```r
   install.packages(c("readxl", "coda"))
   ```

4. Jalankan program:

   ```r
   source("Program_R_UAS.R")
   ```

5. Tunggu sampai muncul tulisan "Selesai. Semua tabel dan gambar ada di folder hasil". Prosesnya sekitar 10-20 menit, tergantung komputer.

## Keluaran di folder `hasil`

| File | Isi |
|---|---|
| `Tabel_1_standardisasi.csv`, `Tabel_1b_Z_provinsi.csv` | Rerata, simpangan baku, dan nilai Z luas kebakaran |
| `Tabel_2_logrank.csv` | Uji log-rank |
| `Tabel_3_uji_PH.csv` | Uji asumsi proportional hazards |
| `Tabel_4` sampai `Tabel_7` | Estimasi parameter CPH 1, CPH 2, Weibull AFT, dan Exponential AFT |
| `Tabel_8_efek_spasial.csv` | Efek spasial tiap provinsi |
| **`Tabel_9_DIC.csv`** | **Perbandingan DIC** |
| `Tabel_10_uji_tambahan.csv` | Informasi tambahan: uji tanpa sawit dan tanpa Papua |
| `rincian_DIC.csv`, `rincian_posterior.csv` | Rincian perhitungan DIC dan posterior semua model |
| `Gambar_1` sampai `Gambar_4` | Kurva Kaplan-Meier, DIC, koefisien luas kebakaran, dan efek spasial |
| `jejak_*.pdf` | Trace plot MCMC |

## Referensi

N. F. Enrico, "Analisis Penerapan Model Survival Spasial Berbasis Inferensi Bayesian Menggunakan Cox Proportional Hazards dan Accelerated Failure Time pada Kasus Deforestasi di Indonesia," Skripsi, Program Studi Matematika, Universitas Katolik Parahyangan, 2026.
