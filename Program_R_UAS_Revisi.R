# Tugas UAS - Pemodelan Matematis - Group D
# Grace Natasha Ivana (6162301020) 
# I Gede Putu Oka Pramana Putra (6162301052) 
# Vione Cheneva Sinando (6162401010) 
# Timothy Rusman (6162401014)
#
# Model survival spasial deforestasi (skripsi N. F. Enrico, 2026)
# ditambah variabel luas kebakaran
#
# Cara menjalankan:
# 1. Simpan file ini satu tempat dengan folder data. Isi folder data:
#    dataset.csv, W34_usulan.csv, luas-karhutla-provinsi.xlsx
# 2. Di RStudio pilih Session > Set Working Directory > Choose Directory,
#    lalu pilih folder tempat file ini
# 3. Kalau belum punya paketnya, ketik di Console:
#    install.packages(c("readxl", "coda"))
# 4. Ketik di Console:
#    source("Program_R_UAS.R")
# 5. Tunggu sekitar 10-20 menit sampai muncul tulisan "Selesai"
#
# Hasilnya masuk ke folder hasil, tabel DIC ada di hasil/Tabel_9_DIC.csv
# Kalau muncul error "cannot open file", cek lagi langkah 2

library(readxl)
library(survival)
library(coda)
library(parallel)


# 1. Pengaturan
ITER <- 10000 # jumlah iterasi, sama seperti skripsi
BURN <- 5000 # burn-in, sama seperti skripsi
RANTAI <- 4 # jumlah chain
SEED <- 1249 # supaya hasilnya sama kalau dijalankan ulang
INTI <- max(1, detectCores() - 1) # jumlah core yang dipakai
UJI_TAMBAHAN <- TRUE # ganti FALSE kalau tidak mau menjalankan bagian 11
dir.create("hasil", showWarnings = FALSE)


# 2. Data
# d = data 497 kabupaten/kota, W = matriks ketetanggaan 34 provinsi
d <- read.csv("data/dataset.csv", check.names = FALSE, stringsAsFactors = FALSE)
W <- read.csv("data/W34_usulan.csv", check.names = FALSE)
stopifnot(nrow(d) == 497, !anyNA(d))

# samakan nama provinsi di kedua data
kunci <- function(x) gsub("[^A-Z]", "", toupper(x))
nama_w <- sub("DKI Jakarta", "Jakarta Raya", W$nama)
d$prov <- W$prov[match(kunci(d$provinsi), kunci(nama_w))]
stopifnot(!anyNA(d$prov))

# ubah format angka Indonesia, contoh "22.559,00" jadi 22559
angka <- function(x) {
  k <- grepl(",", x)
  x[k] <- gsub(",", ".", gsub(".", "", x[k], fixed = TRUE), fixed = TRUE)
  as.numeric(x)
}

# data luas kebakaran per provinsi, yang dipakai tahun 2004 (hektare)
s <- as.data.frame(read_excel("data/luas-karhutla-provinsi.xlsx", col_types = "text"))
s <- s[!is.na(s[["Kode Wilayah"]]), ] # hapus baris total
s$kode <- as.numeric(s[["Kode Wilayah"]])
s$B2004 <- angka(s[["2004"]])
# kode 93-96 provinsi baru di Papua, tahun 2004 belum ada jadi dihapus
stopifnot(all(s$B2004[s$kode %in% 93:96] == 0))
s <- s[!(s$kode %in% 93:96), ]
stopifnot(nrow(s) == 34, setequal(s$kode, W$prov), !anyNA(s$B2004))

# tiap kabupaten/kota dapat nilai dari provinsinya
d$luas_terbakar <- s$B2004[match(d$prov, s$kode)]
stopifnot(!anyNA(d$luas_terbakar))


# 3. Eksplorasi data
x <- d$luas_terbakar

TETAPAN <- data.frame(Variable = "terbakar (ha)", Mean = mean(x), SD = sd(x), Median = median(x), Max = max(x))
write.csv(TETAPAN, "hasil/Tabel_1_standardisasi.csv", row.names = FALSE)
cat("\nMean dan SD luas kebakaran\n")
print(TETAPAN, row.names = FALSE, digits = 5)

# nilai Z tiap provinsi, mean dan SD dihitung dari 497 daerah
B <- x[match(W$prov, d$prov)]
Z <- data.frame(Province = W$nama, B = B, Z_B = (B - mean(x)) / sd(x))
write.csv(Z[order(Z$Province), ], "hasil/Tabel_1b_Z_provinsi.csv", row.names = FALSE)

# dibagi 3 kelompok untuk uji log-rank dan kurva Kaplan-Meier
# (di model tetap pakai nilai aslinya, bukan kelompok)
kelompok <- cut(x, quantile(x, c(0, 1/3, 2/3, 1)), include.lowest = TRUE,
                labels = c("Low", "Middle", "High"))
uji <- survdiff(Surv(d$waktu, d$status) ~ kelompok)
p_logrank <- pchisq(uji$chisq, df = 2, lower.tail = FALSE)
LOGRANK <- data.frame(Variable = "terbakar (3 groups)", Chisq = uji$chisq, df = 2, p_value = p_logrank,
                      Decision = ifelse(p_logrank < 0.05, "Reject H0", "Do not reject H0"))
write.csv(LOGRANK, "hasil/Tabel_2_logrank.csv", row.names = FALSE)
cat("\nUji log-rank\n")
print(LOGRANK, row.names = FALSE, digits = 4)

png("hasil/Gambar_1_Kaplan_Meier.png", width = 7, height = 5, units = "in", res = 200)
warna <- c("#1f6f54", "#c9a227", "#c2571a")
par(mar = c(4.5, 4.5, 1, 1), las = 1)
plot(survfit(Surv(d$waktu, d$status) ~ kelompok), col = warna, lwd = 2, ylim = c(0, 1),
     xlab = "Survival time (years since 2004)", ylab = "Survival probability")
legend("bottomleft", paste(levels(kelompok), "burned area"), col = warna, lwd = 2, bty = "n")
dev.off()


# 4. Model dan MCMC
# CPH : h(t) = h0(t) exp(xb + u + v)
# AFT : log(T) = alpha + xb + u + v + sigma*e, untuk Eksponensial sigma = 1
# u = efek spasial terstruktur (ICAR), v = efek spasial tidak terstruktur
# prior: beta ~ N(0, 1000), sigma ~ Gamma(1, 0.001), tau ~ Gamma(0.25, 0.005)
VAR_BETA <- 1000
RATE_SIGMA <- 0.001
A_TAU <- 0.25
B_TAU <- 0.005

PUNYA_SIGMA <- "Weibull" # hanya Weibull yang sigmanya diestimasi
KATEGORIK <- c("tambang", "perkebunan", "pulau") # tidak distandardisasi

# menyiapkan matriks X dan data untuk satu model
siapkan_model <- function(data, W, keluarga, vars) {
  d <- data.frame(
    PDRB = data$PDRB, tambang = data$pertambangan,
    penduduk = data$pdd, hutan = data$luas_awal,
    sawit = data$luas_sawit,
    terbakar = data$luas_terbakar, # variabel yang ditambahkan
    perkebunan = factor(data$perkebunan, levels = c("Tidak ada", "Sawit", "Karet", "Lain-lain")),
    pulau = factor(data$pulau, levels = c("Sumatera", "Bali&NT", "Jawa", "Kalimantan",
                                          "Maluku", "Papua", "Sulawesi")))
  stopifnot(all(vars %in% names(d)), !anyNA(d))
  # standardisasi variabel numerik
  for (v in setdiff(names(d), KATEGORIK)) d[[v]] <- as.numeric(scale(d[[v]]))
  X <- model.matrix(reformulate(vars), d)
  if (keluarga == "CPH") X <- X[, -1, drop = FALSE] # Cox tidak pakai intersep
  X <- X[, colSums(X != 0) > 0, drop = FALSE] # kategori yang kosong dibuang
  list(X = X, t = data$waktu, delta = data$status, prov = match(data$prov, W$prov),
       keluarga = keluarga, d = d, vars = vars)
}

# efek u ditulis sebagai U*a dari eigen matriks (D - W), supaya jumlahnya nol
basis_icar <- function(A) {
  e <- eigen(diag(rowSums(A)) - A, symmetric = TRUE)
  k <- e$values > 1e-8
  list(U = e$vectors[, k, drop = FALSE], lambda = e$values[k])
}

# fungsi log-likelihood
buat_loglik <- function(M) {
  t <- M$t
  delta <- M$delta
  logt <- log(t)
  if (M$keluarga == "CPH") {
    # partial likelihood Cox (Breslow)
    urut <- order(t, decreasing = TRUE)
    waktu <- sort(unique(t[delta == 1]))
    n_risiko <- vapply(waktu, function(s) sum(t >= s), numeric(1))
    n_kejadian <- vapply(waktu, function(s) sum(t == s & delta == 1), numeric(1))
    ev <- delta == 1
    function(eta, sigma = 1) {
      m <- max(eta) # supaya exp tidak terlalu besar
      S <- cumsum(exp(eta[urut] - m))
      sum(eta[ev]) - sum(n_kejadian * (log(S[n_risiko]) + m))
    }
  } else {
    # Weibull dan Eksponensial
    function(eta, sigma = 1) {
      w <- (logt - eta) / sigma
      delta * (w - log(sigma) - logt) - exp(w)
    }
  }
}

# MCMC untuk satu chain
rantai_mcmc <- function(M, A, seed, iter = 10000, burn = 5000, thin = 1) {
  set.seed(seed)
  X <- M$X
  p <- ncol(X)
  prov <- M$prov
  J <- nrow(A)
  n <- nrow(X)
  cox <- M$keluarga == "CPH"
  ada_sigma <- M$keluarga %in% PUNYA_SIGMA
  B <- basis_icar(A)
  U <- B$U
  lam <- B$lambda
  r <- length(lam)
  Uo <- U[prov, , drop = FALSE]
  ll_obs <- buat_loglik(M)
  ll <- function(eta, sigma) sum(ll_obs(eta, sigma))
  # th berisi beta, dan log(sigma) kalau Weibull
  nth <- p + ada_sigma
  # log prior
  lp_theta <- function(th) {
    s <- -sum(th[1:p]^2) / (2 * VAR_BETA)
    if (ada_sigma) s <- s - RATE_SIGMA * exp(th[nth]) + th[nth]
    s
  }
  sig <- function(th) if (ada_sigma) exp(th[nth]) else 1

  # cari nilai awal pakai optim
  f <- function(q) {
    th <- q[1:nth]
    a <- q[nth + 1:r]
    v <- q[nth + r + 1:J]
    val <- -(ll(drop(X %*% th[1:p]) + drop(Uo %*% a) + v[prov], sig(th)) +
               lp_theta(th) - sum(lam * a^2) / 2 - sum(v^2) / 2)
    if (is.finite(val)) val else 1e10
  }
  q0 <- numeric(nth + r + J)
  if (!cox) q0[1] <- log(20)
  op <- optim(q0, f, method = "BFGS", control = list(maxit = 500))
  H <- optimHess(op$par[1:nth], function(th) f(c(th, op$par[-(1:nth)])))
  e <- eigen((H + t(H)) / 2, symmetric = TRUE)
  Sig <- e$vectors %*% (t(e$vectors) / pmin(pmax(e$values, 0.25), 1e8))

  q <- op$par + rnorm(length(op$par), 0, 0.05)
  th <- q[1:nth]
  a <- q[nth + 1:r]
  v <- q[nth + r + 1:J]
  tu <- tv <- 1
  eta_x <- drop(X %*% th[1:p])
  L <- chol(Sig)
  skala <- 2.4 / sqrt(nth)
  s_th <- 2 * sqrt(diag(Sig))
  s_a <- rep(0.3, r)
  s_v <- rep(0.3, J)

  # variabel yang nilainya sama dalam satu provinsi (pulau dan terbakar)
  X_prov <- X[match(seq_len(J), prov), , drop = FALSE]
  X_prov[is.na(X_prov)] <- 0
  tingkat_prov <- which(colnames(X) != "(Intercept)" & colSums(X != X_prov[prov, , drop = FALSE]) == 0)

  # tempat menyimpan sampel
  keep <- seq(burn + thin, iter, by = thin)
  nama <- c(colnames(X), if (ada_sigma) "sigma", paste0("u_", seq_len(J)), paste0("v_", seq_len(J)),
            "tau_u", "tau_v", "devians")
  hasil <- matrix(NA_real_, length(keep), length(nama), dimnames = list(NULL, nama))
  riwayat <- matrix(NA_real_, burn, nth)
  terima <- c(blok = 0, beta = 0, u = 0, v = 0)
  k_simpan <- 0
  # ukuran langkah disesuaikan selama burn-in
  gamma_t <- function(i) min(0.5, 5 / (i + 10)^0.6)

  for (i in seq_len(iter)) {
    sp <- drop(Uo %*% a) + v[prov]
    cur <- ll(eta_x + sp, sig(th))

    # Metropolis-Hastings untuk semua beta sekaligus
    th2 <- th + skala * drop(crossprod(L, rnorm(nth)))
    ex2 <- drop(X %*% th2[1:p])
    new <- ll(ex2 + sp, sig(th2))
    logr <- new - cur + lp_theta(th2) - lp_theta(th)
    if (is.finite(logr) && log(runif(1)) < logr) {
      th <- th2
      eta_x <- ex2
      cur <- new
      if (i > burn) terima["blok"] <- terima["blok"] + 1
    }
    if (i <= burn) skala <- skala * exp(gamma_t(i) * (min(1, exp(min(0, logr)), na.rm = TRUE) - 0.234))

    # Metropolis-Hastings untuk beta satu per satu
    for (j in seq_len(nth)) {
      th2 <- th
      th2[j] <- th[j] + s_th[j] * rnorm(1)
      ex2 <- if (j <= p) eta_x + X[, j] * (th2[j] - th[j]) else eta_x
      new <- ll(ex2 + sp, sig(th2))
      logr <- new - cur + lp_theta(th2) - lp_theta(th)
      ok <- is.finite(logr) && log(runif(1)) < logr
      if (ok) {
        th <- th2
        eta_x <- ex2
        cur <- new
        if (i > burn) terima["beta"] <- terima["beta"] + 1 / nth
      }
      if (i <= burn) s_th[j] <- min(50, s_th[j] * exp(gamma_t(i) * (ok - 0.44)))
    }

    # Metropolis-Hastings untuk u
    for (k in seq_len(r)) {
      step <- s_a[k] * rnorm(1)
      sp2 <- sp + Uo[, k] * step
      new <- ll(eta_x + sp2, sig(th))
      logr <- new - cur - tu * lam[k] * ((a[k] + step)^2 - a[k]^2) / 2
      ok <- is.finite(logr) && log(runif(1)) < logr
      if (ok) {
        a[k] <- a[k] + step
        sp <- sp2
        cur <- new
        if (i > burn) terima["u"] <- terima["u"] + 1 / r
      }
      if (i <= burn) s_a[k] <- s_a[k] * exp(gamma_t(i) * (ok - 0.44))
    }

    # Metropolis-Hastings untuk v
    if (cox) {
      for (g in seq_len(J)) {
        step <- s_v[g] * rnorm(1)
        sp2 <- sp
        sp2[prov == g] <- sp2[prov == g] + step
        new <- ll(eta_x + sp2, 1)
        logr <- new - cur - tv * ((v[g] + step)^2 - v[g]^2) / 2
        ok <- is.finite(logr) && log(runif(1)) < logr
        if (ok) {
          v[g] <- v[g] + step
          sp <- sp2
          cur <- new
          if (i > burn) terima["v"] <- terima["v"] + 1 / J
        }
        if (i <= burn) s_v[g] <- s_v[g] * exp(gamma_t(i) * (ok - 0.44))
      }
    } else {
      step <- s_v * rnorm(J)
      lama <- ll_obs(eta_x + sp, sig(th))
      baru <- ll_obs(eta_x + sp + step[prov], sig(th))
      jml <- rowsum(baru - lama, prov)
      selisih <- numeric(J)
      selisih[as.integer(rownames(jml))] <- jml[, 1]
      logr <- selisih - tv * ((v + step)^2 - v^2) / 2
      ok <- is.finite(logr) & log(runif(J)) < logr
      v[ok] <- v[ok] + step[ok]
      if (i <= burn) s_v <- s_v * exp(gamma_t(i) * (ok - 0.44))
      if (i > burn) terima["v"] <- terima["v"] + mean(ok)
    }

    # Gibbs untuk menggeser intersep dan v, supaya lebih cepat konvergen
    if (cox) {
      v <- v - rnorm(1, mean(v), sqrt(1 / (J * tv)))
    } else {
      pr <- J * tv + 1 / VAR_BETA
      g <- rnorm(1, (tv * sum(v) - th[1] / VAR_BETA) / pr, sqrt(1 / pr))
      th[1] <- th[1] + g
      v <- v - g
    }

    # sama, untuk variabel tingkat provinsi
    for (k in tingkat_prov) {
      xk <- X_prov[, k]
      pr <- sum(xk^2) * tv + 1 / VAR_BETA
      g <- rnorm(1, (tv * sum(xk * v) - th[k] / VAR_BETA) / pr, sqrt(1 / pr))
      th[k] <- th[k] + g
      v <- v - g * xk
    }

    # sama, untuk u dan v
    for (k in seq_len(r)) {
      pr <- tu * lam[k] + tv
      g <- rnorm(1, (tv * sum(U[, k] * v) - tu * lam[k] * a[k]) / pr, sqrt(1 / pr))
      a[k] <- a[k] + g
      v <- v - g * U[, k]
    }
    eta_x <- drop(X %*% th[1:p])

    # Gibbs untuk tau
    tu <- rgamma(1, A_TAU + r / 2, rate = B_TAU + sum(lam * a^2) / 2)
    tv <- rgamma(1, A_TAU + J / 2, rate = B_TAU + sum(v^2) / 2)

    if (i <= burn) {
      riwayat[i, ] <- th
      if (i %% 500 == 0 && i >= 1000) {
        # perbarui matriks proposal
        C <- cov(riwayat[(i / 2):i, , drop = FALSE])
        L <- chol(C + diag(1e-6, nth))
      }
    } else if ((i - burn) %% thin == 0) {
      k_simpan <- k_simpan + 1
      u <- drop(U %*% a)
      dev <- -2 * ll(eta_x + drop(Uo %*% a) + v[prov], sig(th))
      hasil[k_simpan, ] <- c(th[1:p], if (ada_sigma) exp(th[nth]), u, v, tu, tv, dev)
    }
  }
  list(samp = hasil, terima = terima / (iter - burn))
}

# DIC = 2*Dbar - Dhat
hitung_dic <- function(S, M, J) {
  m <- colMeans(S)
  eta <- drop(M$X %*% m[colnames(M$X)]) +
    (m[paste0("u_", seq_len(J))] + m[paste0("v_", seq_len(J))])[M$prov]
  sigma <- if (M$keluarga %in% PUNYA_SIGMA) m[["sigma"]] else 1
  Dhat <- -2 * sum(buat_loglik(M)(unname(eta), sigma))
  Dbar <- m[["devians"]]
  c(Dbar = Dbar, Dhat = Dhat, pD = Dbar - Dhat, DIC = 2 * Dbar - Dhat)
}

# ringkasan hasil satu model
ringkas <- function(z, R) {
  M <- siapkan_model(z$data, W, z$keluarga, z$vars)
  S <- do.call(rbind, lapply(R, `[[`, "samp"))
  par_utama <- c(colnames(M$X), if (z$keluarga %in% PUNYA_SIGMA) "sigma")
  # Rhat untuk cek konvergensi
  rhat <- sapply(par_utama, function(k) {
    x <- sapply(R, function(r) r$samp[, k])
    N <- nrow(x)
    if (ncol(x) < 2) return(NA_real_)
    Wv <- mean(apply(x, 2, var))
    sqrt((Wv * (N - 1) / N + var(colMeans(x))) / Wv)
  })
  ess <- as.numeric(coda::effectiveSize(coda::mcmc.list(lapply(R, function(r)
    coda::mcmc(r$samp[, par_utama, drop = FALSE])))))
  # interval kredibel 95%
  q <- apply(S[, par_utama, drop = FALSE], 2, quantile, c(0.025, 0.975))
  rerata <- colMeans(S[, par_utama, drop = FALSE])
  bukan_koef <- par_utama %in% c("(Intercept)", "sigma")
  post <- data.frame(id = z$id, parameter = par_utama, rerata = rerata, bawah95 = q[1, ], atas95 = q[2, ],
                     signifikan = ifelse(q[1, ] > 0 | q[2, ] < 0, "Ya", "Tidak"),
                     rasio = ifelse(bukan_koef, NA, exp(rerata)), # hazard ratio (CPH) atau time ratio (AFT)
                     rasio_bawah = ifelse(bukan_koef, NA, exp(q[1, ])),
                     rasio_atas = ifelse(bukan_koef, NA, exp(q[2, ])),
                     Rhat = rhat, ESS = ess, row.names = NULL)
  J <- nrow(A)
  u <- colMeans(S[, paste0("u_", seq_len(J))])
  v <- colMeans(S[, paste0("v_", seq_len(J))])
  list(dic = data.frame(id = z$id, keluarga = z$keluarga, variabel = paste(z$vars, collapse = " + "),
                        t(hitung_dic(S, M, J))),
       post = post,
       spasial = data.frame(id = z$id, provinsi = W$nama, u = u, v = v, total = u + v, row.names = NULL))
}


# 5. Menjalankan model
A <- as.matrix(W[, -(1:2)])
A <- A[, match(W$prov, colnames(A))]
stopifnot(isSymmetric(unname(A)), nrow(A) == 34)

# variabel tiap model, sama seperti skripsi
VARIABEL <- list(
  "CPH 1" = c("tambang", "perkebunan", "hutan", "sawit", "pulau"),
  "CPH 2" = c("PDRB", "tambang", "sawit"),
  "Weibull AFT" = c("tambang", "penduduk", "perkebunan", "hutan", "sawit", "pulau"),
  "Exponential AFT" = c("tambang", "penduduk", "perkebunan", "hutan", "sawit", "pulau"))
KELUARGA <- c("CPH 1" = "CPH", "CPH 2" = "CPH", "Weibull AFT" = "Weibull",
              "Exponential AFT" = "Eksponensial")
TAMBAHAN <- list(awal = NULL, terbakar = "terbakar")

# tiap model dijalankan 2 kali, tanpa dan dengan luas kebakaran
daftar <- list()
for (m in names(VARIABEL)) for (v in names(TAMBAHAN))
  daftar[[length(daftar) + 1]] <- list(
    id = paste(m, v, sep = " | "), model = m, versi = v, keluarga = KELUARGA[[m]],
    vars = c(VARIABEL[[m]], TAMBAHAN[[v]]), data = d, seed = SEED + 100 * match(m, names(VARIABEL)))

# dijalankan paralel supaya lebih cepat
jalankan_semua <- function(daftar) {
  tugas <- expand.grid(rantai = seq_len(RANTAI), m = seq_along(daftar))
  satu_rantai <- function(i) {
    z <- daftar[[tugas$m[i]]]
    M <- siapkan_model(z$data, W, z$keluarga, z$vars)
    rantai_mcmc(M, A, z$seed + tugas$rantai[i], ITER, BURN)
  }
  environment(satu_rantai) <- globalenv()
  cat("\nMenjalankan", nrow(tugas), "rantai dengan", INTI, "core, tunggu sampai selesai\n")
  klaster <- makeCluster(INTI)
  on.exit(stopCluster(klaster))
  clusterExport(klaster, c("W", "A", "ITER", "BURN", "VAR_BETA", "RATE_SIGMA", "A_TAU", "B_TAU",
                           "PUNYA_SIGMA", "KATEGORIK", "siapkan_model", "basis_icar",
                           "buat_loglik", "rantai_mcmc"), envir = globalenv())
  clusterExport(klaster, c("daftar", "tugas"), envir = environment())
  semua <- parLapplyLB(klaster, seq_len(nrow(tugas)), satu_rantai, chunk.size = 1)
  lapply(seq_along(daftar), function(m) semua[tugas$m == m])
}
keluaran <- jalankan_semua(daftar)

# gabungkan hasil semua model
R <- Map(ringkas, daftar, keluaran)
gabung <- function(bagian) do.call(rbind, Map(function(z, r)
  data.frame(model = z$model, versi = z$versi, r[[bagian]][-1], row.names = NULL), daftar, R))
DIC <- gabung("dic")
POST <- gabung("post")
SPASIAL <- gabung("spasial")
write.csv(DIC, "hasil/rincian_DIC.csv", row.names = FALSE)
write.csv(POST, "hasil/rincian_posterior.csv", row.names = FALSE)


# 6. DIC
ambil <- function(v) {
  z <- DIC[DIC$versi == v, ]
  z$DIC[match(names(VARIABEL), z$model)]
}
# kolom Thesis diambil dari skripsi
UTAMA <- data.frame(Model = names(VARIABEL), Thesis = c(1659, 1752, 1157, 1393), Original = ambil("awal"),
                    Extended = ambil("terbakar"), Change = ambil("terbakar") - ambil("awal"))
UTAMA[-1] <- round(UTAMA[-1], 1)
write.csv(UTAMA, "hasil/Tabel_9_DIC.csv", row.names = FALSE)
cat("\nPerbandingan DIC\n")
print(UTAMA, row.names = FALSE)


# 7. Koefisien
tabel_posterior <- function(m) {
  P <- POST[POST$model == m & POST$versi == "terbakar", ]
  A <- POST[POST$model == m & POST$versi == "awal", ]
  bukan_beta <- P$parameter %in% c("(Intercept)", "sigma")
  simbol <- character(nrow(P))
  simbol[!bukan_beta] <- paste0("beta", seq_len(sum(!bukan_beta)))
  simbol[P$parameter == "(Intercept)"] <- "alpha"
  simbol[P$parameter == "sigma"] <- "sigma"
  data.frame(Parameter = simbol, Variable = P$parameter,
             Original_mean = A$rerata[match(P$parameter, A$parameter)],
             Mean = P$rerata, CI_2.5 = P$bawah95, CI_97.5 = P$atas95,
             Sig = ifelse(P$signifikan == "Ya", "Yes", "No"),
             Ratio = P$rasio, Rhat = P$Rhat)
}
nomor <- 4
for (m in names(VARIABEL)) {
  write.csv(tabel_posterior(m), paste0("hasil/Tabel_", nomor, "_", gsub(" ", "_", m), ".csv"), row.names = FALSE)
  nomor <- nomor + 1
}
cat("\nKoefisien luas kebakaran\n")
print(POST[POST$parameter == "terbakar",
           c("model", "parameter", "rerata", "bawah95", "atas95", "signifikan", "rasio")],
      row.names = FALSE, digits = 3)
cat("\nRhat terbesar (tanpa koefisien Papua):", round(max(POST$Rhat[POST$parameter != "pulauPapua"]), 3), "\n")


# 8. Uji asumsi PH (Schoenfeld), hanya untuk CPH
uji_ph <- function(z) {
  M <- siapkan_model(d, W, z$keluarga, z$vars)
  dd <- cbind(M$d, waktu_ = M$t, status_ = M$delta)
  do.call(rbind, lapply(c("efron", "breslow"), function(ties) {
    rumus <- reformulate(z$vars, "Surv(waktu_, status_)")
    fit <- suppressWarnings(coxph(rumus, data = dd, ties = ties, model = TRUE))
    h <- cox.zph(fit)$table
    data.frame(model = z$model, versi = z$versi, ties = ties, Variable = rownames(h),
               chisq = h[, "chisq"], df = h[, "df"], p_value = h[, "p"],
               PH_met = ifelse(h[, "p"] > 0.05, "Yes", "No"), row.names = NULL)
  }))
}
PH <- do.call(rbind, lapply(Filter(function(z) z$keluarga == "CPH", daftar), uji_ph))
write.csv(PH, "hasil/Tabel_3_uji_PH.csv", row.names = FALSE)
cat("\nUji PH\n")
print(PH[PH$Variable %in% c("GLOBAL", "terbakar"), c("model", "versi", "ties", "Variable", "p_value", "PH_met")],
      row.names = FALSE, digits = 3)


# 9. Efek spasial tiap provinsi
SP <- data.frame(Province = W$nama)
for (m in names(VARIABEL)) for (v in c("awal", "terbakar")) {
  s <- SPASIAL[SPASIAL$model == m & SPASIAL$versi == v, ]
  s <- s[match(SP$Province, s$provinsi), ]
  nm <- paste(gsub(" ", "_", m), ifelse(v == "awal", "original", "extended"), sep = "_")
  SP[[paste0("u_", nm)]] <- s$u
  SP[[paste0("v_", nm)]] <- s$v
}
write.csv(SP, "hasil/Tabel_8_efek_spasial.csv", row.names = FALSE)


# 10. Trace plot dan gambar
for (k in seq_along(daftar)) {
  pdf(paste0("hasil/jejak_", gsub("[^A-Za-z0-9]+", "_", daftar[[k]]$id), ".pdf"), width = 9, height = 7)
  par(mfrow = c(3, 2), mar = c(2.5, 2.5, 2, 1))
  for (nm in c(R[[k]]$post$parameter, "devians"))
    matplot(sapply(keluaran[[k]], function(r) r$samp[, nm]), type = "l", lty = 1, main = nm, xlab = "", ylab = "")
  dev.off()
}

oranye <- "#c2571a"

# perbandingan DIC
png("hasil/Gambar_2_DIC.png", width = 8, height = 5, units = "in", res = 200)
par(mfrow = c(2, 2), mar = c(4, 6, 2.5, 2), las = 1)
for (i in seq_len(nrow(UTAMA))) {
  x <- c(UTAMA$Extended[i], UTAMA$Original[i])
  plot(x, 1:2, pch = 19, cex = 1.5, col = c(oranye, "grey40"), xlim = range(x) + c(-3, 3),
       ylim = c(0.5, 2.5), yaxt = "n", ylab = "", xlab = "DIC (lower is better)", main = UTAMA$Model[i])
  axis(2, at = 1:2, labels = c("Extended", "Original"))
  text(x, 1:2, sprintf("%.1f", x), pos = 3)
}
dev.off()

# koefisien luas kebakaran
P <- POST[POST$parameter == "terbakar", ]
y <- rev(seq_len(nrow(P)))
png("hasil/Gambar_3_koefisien.png", width = 7, height = 3.2, units = "in", res = 200)
par(mar = c(4.5, 9, 1, 1), las = 1)
plot(P$rerata, y, pch = 19, col = oranye, xlim = range(P$bawah95, P$atas95, 0), ylim = c(0.5, 4.5), yaxt = "n",
     ylab = "", xlab = "Coefficient of terbakar (95% credible interval)")
segments(P$bawah95, y, P$atas95, y, lwd = 2, col = oranye)
abline(v = 0, lty = 2)
axis(2, at = y, labels = P$model)
dev.off()

# efek spasial model Weibull
a <- SP$u_Weibull_AFT_original + SP$v_Weibull_AFT_original
b <- SP$u_Weibull_AFT_extended + SP$v_Weibull_AFT_extended
o <- order(a)
png("hasil/Gambar_4_efek_spasial_Weibull.png", width = 7, height = 8, units = "in", res = 200)
par(mar = c(4.5, 10, 2.5, 1), las = 1)
plot(a[o], 1:34, pch = 1, xlim = range(a, b), yaxt = "n", ylab = "",
     xlab = "Spatial effect u + v (negative = shorter survival time)")
segments(a[o], 1:34, b[o], 1:34, col = "grey70")
points(b[o], 1:34, pch = 19, col = oranye)
abline(v = 0, lty = 2)
axis(2, at = 1:34, labels = SP$Province[o], cex.axis = 0.75)
legend("top", c("Original", "Extended"), pch = c(1, 19), col = c("black", oranye), horiz = TRUE,
       inset = c(0, -0.06), xpd = NA, bty = "n")
dev.off()

cat("\nHasil utama selesai, tabel dan gambar ada di folder hasil\n")

# ==============================================================
# INFORMASI TAMBAHAN
# Hasil utama sudah selesai di atas. Bagian ini hanya untuk melihat
# kenapa luas kebakaran tidak signifikan, tidak mengubah nilai DIC.
# ==============================================================


# 11. Uji tanpa sawit dan tanpa Papua
if (UJI_TAMBAHAN) {
  cat("\n==================== INFORMASI TAMBAHAN ====================\n")

  # cek korelasi dan VIF dengan sawit
  cat("\nKorelasi luas sawit dan luas kebakaran:", round(cor(d$luas_sawit, d$luas_terbakar), 2), "\n")
  vif <- function(X, k) 1 / (1 - summary(lm(X[, k] ~ X[, colnames(X) != k]))$r.squared)
  X1 <- siapkan_model(d, W, "CPH", c(VARIABEL[["CPH 1"]], "terbakar"))$X
  cat("VIF pada CPH 1: terbakar =", round(vif(X1, "terbakar"), 2),
      ", sawit =", round(vif(X1, "sawit"), 2), "\n")

  # kode 91 = Papua, 92 = Papua Barat
  d_tanpa_papua <- d[!(d$prov %in% c(91, 92)), ]
  daftar2 <- list()
  for (m in names(VARIABEL)) {
    v <- c(VARIABEL[[m]], "terbakar")
    sd2 <- SEED + 1000 + 100 * match(m, names(VARIABEL))
    daftar2[[length(daftar2) + 1]] <- list(id = paste(m, "tanpa sawit"), model = m, uji = "tanpa sawit",
      keluarga = KELUARGA[[m]], vars = setdiff(v, "sawit"), data = d, seed = sd2)
    daftar2[[length(daftar2) + 1]] <- list(id = paste(m, "tanpa Papua"), model = m, uji = "tanpa Papua",
      keluarga = KELUARGA[[m]], vars = v, data = d_tanpa_papua, seed = sd2)
  }

  # CPH 2 tanpa Papua dan tanpa kebakaran, untuk pembanding DIC
  daftar2[[length(daftar2) + 1]] <- list(id = "CPH 2 awal tanpa Papua", model = "CPH 2",
    uji = "tanpa Papua, tanpa kebakaran", keluarga = "CPH", vars = VARIABEL[["CPH 2"]],
    data = d_tanpa_papua, seed = SEED + 1200)
  R2 <- Map(ringkas, daftar2, jalankan_semua(daftar2))

  # koefisien disamakan skalanya supaya bisa dibandingkan
  baris <- function(model, uji, r, data) {
    p <- r$post[r$post$parameter == "terbakar", ]
    f <- sd(d$luas_terbakar) / sd(data$luas_terbakar)
    if (nrow(p) == 0) p <- data.frame(rerata = NA, bawah95 = NA, atas95 = NA)
    data.frame(Model = model, Test = uji, Mean = p$rerata * f, CI_2.5 = p$bawah95 * f,
               CI_97.5 = p$atas95 * f, DIC = r$dic$DIC,
               Rhat_max = max(r$post$Rhat[r$post$parameter != "pulauPapua"]))
  }
  utama <- which(sapply(daftar, function(z) z$versi == "terbakar"))
  UJI <- rbind(do.call(rbind, lapply(utama, function(k) baris(daftar[[k]]$model, "lengkap", R[[k]], d))),
               do.call(rbind, Map(function(z, r) baris(z$model, z$uji, r, z$data), daftar2, R2)))
  UJI <- UJI[order(match(UJI$Model, names(VARIABEL))), ]
  write.csv(UJI, "hasil/Tabel_10_uji_tambahan.csv", row.names = FALSE)

  cat("\nUji A: dengan sawit dan tanpa sawit\n")
  print(UJI[UJI$Test %in% c("lengkap", "tanpa sawit"), ], row.names = FALSE, digits = 4)

  cat("\nUji B: dengan Papua dan tanpa Papua\n")
  print(UJI[UJI$Test %in% c("lengkap", "tanpa Papua", "tanpa Papua, tanpa kebakaran"), ],
        row.names = FALSE, digits = 4)
}
cat("\nSelesai. Semua tabel dan gambar ada di folder hasil\n")
