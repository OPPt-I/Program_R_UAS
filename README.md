#  Program R UAS - Pemodelan Matematis - Group D

Program ini dibuat untuk tugas UAS Pemodelan Matematis, Universitas Katolik Parahyangan, 2026/2027.

Kami melakukan review pada skripsi N. F. Enrico (2026) tentang model survival spasial deforestasi di Indonesia. Kami melakukan penambahan satu variabel baru pada setiap model, yaitu luas kebakaran hutan dan lahan. Modelnya tetap sama seperti di skripsi, lalu nilai DIC sebelum dan sesudah ditambah variabel ini dibandingkan.

Kode programnya ada di [Program_R_UAS_Revisi.R](Program_R_UAS_Revisi.R).

## Anggota

- Grace Natasha Ivana (6162301020)
- I Gede Putu Oka Pramana Putra (6162301052) 
- Vione Cheneva Sinando (6162401010)
- Timothy Rusman (6162401014)

## Yang mengikuti skripsi dan yang ditambahkan

Yang mengikuti skripsi (tidak diubah):

- data 497 kabupaten/kota dan matriks ketetanggaan 34 provinsi
- standardisasi, kategori acuan, dan variabel di keempat model
- model CPH dan AFT dengan efek spasial, prior, 10.000 iterasi, dan burn-in 5.000
- uji log-rank, cara uji asumsi PH, rumus DIC, dan aturan signifikan (interval 95% tidak memuat nol)
- rumus prediksi untuk peta

Yang kami tambahkan:

- variabel luas kebakaran di keempat model
- model skripsi dihitung ulang sebagai pembanding, nilai dari skripsi tetap ditulis di kolom `Thesis`
- kode MCMC (Metropolis-Hastings dan Gibbs, seperti di skripsi) disusun dengan bantuan Claude AI, karena skripsi tidak memuat kodenya
- 4 chain, Rhat, dan ESS untuk cek konvergensi
- uji PH dengan efek spasial, uji tanpa sawit, dan uji tanpa Papua

## Data

Semua data ada di folder `data`.

- `dataset.csv`: data 497 kabupaten/kota dari tahun 2004 sampai 2024
- `W34_usulan.csv`: matriks ketetanggaan 34 provinsi
- `luas-karhutla-provinsi.xlsx`: luas kebakaran tiap provinsi dari SiPongi
- `batas_kabkota.csv`: batas kabupaten/kota untuk peta, dari BPS 2020 lewat [geoBoundaries](https://www.geoboundaries.org) (CC BY 3.0 IGO), sudah disederhanakan

Data kebakaran yang dipakai adalah data provinsi tahun 2004 (hektare). Setiap kabupaten/kota memakai nilai provinsinya, lalu distandardisasi.

Data dan nilai dari skripsi dipakai apa adanya. Untuk memastikan datanya sama, program menghitung ulang uji PH di Tabel 4.3 skripsi. Hasilnya ada di `hasil/Tabel_3a_cek_data_dengan_skripsi.csv`.

## Pengecekan dataset

Dataset 497 kabupaten/kota kami peroleh dari teman, yang mengunduhnya dari sumber yang disebut di skripsi. Sebelum dipakai, dataset ini dicocokkan dengan angka di skripsi.

| Yang dicek | Hasil | Kesimpulan |
|---|---|---|
| Rata-rata dan simpangan baku (Tabel 4.2) | Sama | Cocok |
| Uji PH 7 variabel (Tabel 4.3) | Sama, lihat `Tabel_3a` | Cocok |
| Jumlah daerah di kurva Kaplan-Meier (keseluruhan, perkebunan, tambang, pulau) | Sama | Cocok |
| Urutan data di Tabel A.2 | Waktu dan status sama, tetapi urutan variabel bebasnya terbalik di dalam provinsi | Yang dipakai urutan di `dataset.csv` |
| Kalau urutannya disamakan dengan Tabel A.2 | Tabel 4.3 tidak lagi cocok, dan DIC Weibull menjadi 1264,9 (skripsi 1157, `dataset.csv` 1157,9) | Dataset tidak dibalik |
| Rata-rata waktu kejadian | 11,27 (skripsi 11,47) | Belum sama, penyebabnya belum diketahui |
| Indeks Moran | Belum sama dengan skripsi (0,5851) | Laporan memakai nilai dari skripsi |

Tidak semua nilai bisa dicek ke sumber aslinya. Matriks ketetanggaan di `W34_usulan.csv` disusun ulang dari Tabel A.1 skripsi.

## Cara menjalankan

1. Download repository ini (Code > Download ZIP), lalu ekstrak.
2. Buka RStudio, pilih Session > Set Working Directory > Choose Directory, lalu pilih folder tempat `Program_R_UAS_Revisi.R`.
3. Kalau belum punya paketnya, jalankan:

```r
install.packages(c("readxl", "survival", "coda"))
```

4. Jalankan programnya:

```r
source("Program_R_UAS_Revisi.R")
```

Prosesnya sekitar 10-20 menit. Kalau sudah muncul tulisan "Selesai", tabel dan gambarnya ada di folder `hasil`. Tabel DIC ada di `hasil/Tabel_9_DIC.csv`.

## Versi R dan paket

Program dijalankan dengan R 4.6.1 dan paket readxl, survival, dan coda. Versi lengkapnya ada di `hasil/versi_R.txt`. Di komputer lain angka DIC bisa berbeda sedikit karena MCMC memakai bilangan acak.

## Isi folder hasil

| File | Isi |
|---|---|
| `Tabel_1`, `Tabel_1b` | Rata-rata, simpangan baku, dan nilai standardisasi luas kebakaran |
| `Tabel_2` | Uji log-rank luas kebakaran |
| `Tabel_3` | Uji asumsi PH dengan cara yang sama seperti skripsi (tanpa efek spasial) |
| `Tabel_3a` | Cek dataset dengan Tabel 4.3 skripsi |
| `Tabel_3b` | Uji PH tambahan dengan efek spasial |
| `Tabel_4` sampai `Tabel_7` | Estimasi parameter CPH 1, CPH 2, Weibull AFT, dan Eksponensial AFT |
| `Tabel_8` | Efek spasial u dan v tiap provinsi |
| `Tabel_9` | Perbandingan DIC |
| `Tabel_10` | Uji tambahan tanpa sawit dan tanpa Papua |
| `Tabel_11`, `Tabel_11b` | Rhat dan ESS semua parameter, dan ringkasannya |
| `Tabel_12`, `Tabel_13` | Prediksi tiap kabupaten/kota dan rata-rata tiap provinsi |
| `Tabel_14` | Median HR dan T tiap kelompok pulau |
| `Tabel_15` | Hazard ratio dan time ratio dengan interval 95% |
| `Gambar_1` sampai `Gambar_4` | Kaplan-Meier, DIC, koefisien luas kebakaran, dan efek spasial |
| `Gambar_5` sampai `Gambar_8` | Peta prediksi model dengan luas kebakaran (skala ln) |
| `Gambar_9` sampai `Gambar_12` | Peta model awal dan model dengan luas kebakaran berdampingan |
| `Gambar_13` sampai `Gambar_16` | Peta HR dan T dalam skala asli |
| `jejak_*.pdf` | Trace plot |
| `rincian_*.csv` | Rincian DIC, posterior, dan hiperparameter |
| `versi_R.txt` | Versi R dan paket yang dipakai |

Pulau Papua tidak punya kejadian deforestasi di data. Arah koefisiennya jelas (risiko paling rendah), tetapi besarnya tidak bisa dipastikan, jadi diberi keterangan di kolom `Note`.

## Hasil DIC

Perbandingan DIC keempat model ada di [Tabel_9_DIC.csv](hasil/Tabel_9_DIC.csv). Kolom `Thesis` adalah nilai dari skripsi, `Original` model yang sama dihitung ulang dengan program ini, dan `Extended` model yang ditambah luas kebakaran. Nilai `Original` bisa sedikit berbeda dari `Thesis` karena MCMC memakai bilangan acak.

Perubahan DIC di semua model sangat kecil (lihat kolom `Change`) dan koefisien luas kebakaran tidak signifikan. Jadi, menambahkan luas kebakaran tidak banyak mengubah model.

Di bagian akhir program ada uji tambahan (tanpa sawit dan tanpa Papua) untuk melihat kenapa luas kebakaran tidak signifikan.

## Referensi

N. F. Enrico, "Analisis Penerapan Model Survival Spasial Berbasis Inferensi Bayesian Menggunakan Cox Proportional Hazards dan Accelerated Failure Time pada Kasus Deforestasi di Indonesia", Skripsi, Universitas Katolik Parahyangan, 2026.
