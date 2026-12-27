# Program R UAS - Pemodelan Matematis - Group D

Program ini dibuat untuk tugas UAS Mathematical Modelling, Universitas Katolik Parahyangan, 2026/2027.

Kami melanjutkan skripsi N. F. Enrico (2026) tentang model survival spasial deforestasi di Indonesia. Yang kami tambahkan hanya satu variabel, yaitu luas kebakaran hutan dan lahan. Modelnya tetap sama seperti di skripsi, lalu nilai DIC sebelum dan sesudah ditambah variabel ini dibandingkan.

Kode programnya ada di [Program_R_UAS.R](Program_R_UAS.R).

## Anggota

- Grace Natasha Ivana (6162301020)
- I Gede Putu Oka Pramana Putra (6162301052) 
- Vione Cheneva Sinando (6162401010)
- Timothy Rusman (6162401014)

## Data

Semua data ada di folder `data`.

- `dataset.csv`: data 497 kabupaten/kota dari tahun 2004 sampai 2024
- `W34_usulan.csv`: matriks ketetanggaan 34 provinsi
- `luas-karhutla-provinsi.xlsx`: luas kebakaran tiap provinsi dari SiPongi

Data kebakaran yang dipakai adalah data provinsi tahun 2004 (hektare). Setiap kabupaten/kota memakai nilai provinsinya, lalu distandardisasi.

## Cara menjalankan

1. Download repository ini (Code > Download ZIP), lalu ekstrak.
2. Buka RStudio, pilih Session > Set Working Directory > Choose Directory, lalu pilih folder tempat `Program_R_UAS.R`.
3. Kalau belum punya paketnya, jalankan:

```r
install.packages(c("readxl", "coda"))
```

4. Jalankan programnya:

```r
source("Program_R_UAS.R")
```

Prosesnya sekitar 10-20 menit. Kalau sudah muncul tulisan "Selesai", tabel dan gambarnya ada di folder `hasil`. Tabel DIC ada di `hasil/Tabel_9_DIC.csv`.

## Hasil DIC

| Model | Skripsi | Tanpa luas kebakaran | Dengan luas kebakaran |
|---|---|---|---|
| CPH 1 | 1659 | 1663,9 | 1664,2 |
| CPH 2 | 1752 | 1739,8 | 1739,4 |
| Weibull AFT | 1157 | 1158,0 | 1158,3 |
| Exponential AFT | 1393 | 1396,1 | 1395,4 |

Perubahan DIC di semua model kurang dari 1 dan koefisien luas kebakaran tidak signifikan. Jadi, menambahkan luas kebakaran tidak banyak mengubah model.

Di bagian akhir program ada uji tambahan (tanpa sawit dan tanpa Papua) untuk melihat kenapa luas kebakaran tidak signifikan.

## Referensi

N. F. Enrico, "Analisis Penerapan Model Survival Spasial Berbasis Inferensi Bayesian Menggunakan Cox Proportional Hazards dan Accelerated Failure Time pada Kasus Deforestasi di Indonesia", Skripsi, Universitas Katolik Parahyangan, 2026.
