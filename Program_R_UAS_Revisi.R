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
#    dataset.csv, W34_usulan.csv, luas-karhutla-provinsi.xlsx, batas_kabkota.csv
# 2. Di RStudio pilih Session > Set Working Directory > Choose Directory,
#    lalu pilih folder tempat file ini
# 3. Kalau belum punya paketnya, ketik di Console:
#    install.packages(c("readxl", "survival", "coda"))
# 4. Ketik di Console:
#    source("Program_R_UAS_Revisi.R")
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
# CPH : h(t) = h0(t) exp(X beta + u + v)
# AFT : log(T) = alpha + X beta + u + v + sigma*epsilon; Eksponensial: sigma = 1
# u = efek spasial terstruktur (ICAR), v = efek spasial tidak terstruktur
# Subbab 3.4: beta_k dan alpha berdistribusi N(0, 1000), dengan variansi 1000.
# Gamma(alpha, mu) menggunakan shape = alpha dan scale = mu (Subbab 2.3.1).
# tau_u2 dan tau_v2 adalah presisi, bukan variansi atau simpangan baku.
# Pers. (3.17)-(3.18) dibaca sebagai prior dengan variansi 1/tau_v2
# dan 1/(tau_u2 * jumlah tetangga) untuk bentuk kondisional ICAR.
sigma_k2 <- 1000
sigma_alpha2 <- 1000
alpha_sigma <- 1
mu_sigma <- 1000
alpha_u <- alpha_v <- 0.25
mu_u <- mu_v <- 200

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
  # Nama parameter mengikuti urutan koefisien pada skripsi.
  kolom <- colnames(X)
  parameter <- character(length(kolom))
  intersep <- kolom == "(Intercept)"
  parameter[intersep] <- "alpha"
  parameter[!intersep] <- paste0("beta", seq_len(sum(!intersep)))
  list(X = X, parameter = parameter, t = data$waktu, delta = data$status,
       prov = match(data$prov, W$prov), keluarga = keluarga, d = d, vars = vars)
}

# Efek u = U*a; a hanya koordinat bantu, bukan parameter tambahan pada skripsi.
# Eigenvektor D-W dengan nilai eigen positif memenuhi jumlah nol per komponen.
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
    function(pred, sigma = 1) {
      m <- max(pred) # supaya exp tidak terlalu besar
      S <- cumsum(exp(pred[urut] - m))
      sum(pred[ev]) - sum(n_kejadian * (log(S[n_risiko]) + m))
    }
  } else {
    # Weibull: gamma = 1/sigma, eta = exp(-pred/sigma),
    # sehingga w = log(eta * t^gamma). Eksponensial: sigma = 1,
    # mu = exp(-pred). Bentuk log-likelihood sama dengan (3.10) dan (3.15).
    function(pred, sigma = 1) {
      w <- (logt - pred) / sigma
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
  ll <- function(pred, sigma) sum(ll_obs(pred, sigma))
  # theta berisi alpha (khusus AFT), beta, dan log(sigma) (khusus Weibull).
  ntheta <- p + ada_sigma
  var_theta <- rep(sigma_k2, p)
  if (!cox) var_theta[1] <- sigma_alpha2
  # Log prior theta. Untuk log(sigma), faktor Jacobian memberikan
  # tambahan log(sigma) pada log prior Gamma shape-scale asal.
  lp_theta <- function(theta) {
    s <- -sum(theta[1:p]^2) / (2 * sigma_k2)
    if (!cox && sigma_alpha2 != sigma_k2) {
      s <- s + theta[1]^2 / (2 * sigma_k2) - theta[1]^2 / (2 * sigma_alpha2)
    }
    if (ada_sigma) {
      log_sigma <- theta[ntheta]
      s <- s - (1 / mu_sigma) * exp(log_sigma) + alpha_sigma * log_sigma
    }
    s
  }
  sigma_dari_theta <- function(theta) if (ada_sigma) exp(theta[ntheta]) else 1

  # cari nilai awal pakai optim
  f <- function(q) {
    theta <- q[1:ntheta]
    a <- q[ntheta + 1:r]
    v <- q[ntheta + r + 1:J]
    val <- -(ll(drop(X %*% theta[1:p]) + drop(Uo %*% a) + v[prov], sigma_dari_theta(theta)) +
               lp_theta(theta) - sum(lam * a^2) / 2 - sum(v^2) / 2)
    if (is.finite(val)) val else 1e10
  }
  q0 <- numeric(ntheta + r + J)
  if (!cox) q0[1] <- log(20)
  op <- optim(q0, f, method = "BFGS", control = list(maxit = 500))
  H <- optimHess(op$par[1:ntheta], function(theta) f(c(theta, op$par[-(1:ntheta)])))
  e <- eigen((H + t(H)) / 2, symmetric = TRUE)
  kov_proposal <- e$vectors %*% (t(e$vectors) / pmin(pmax(e$values, 0.25), 1e8))

  q <- op$par + rnorm(length(op$par), 0, 0.05)
  theta <- q[1:ntheta]
  a <- q[ntheta + 1:r]
  v <- q[ntheta + r + 1:J]
  tau_u2 <- tau_v2 <- 1 # nilai awal presisi
  pred_x <- drop(X %*% theta[1:p])
  L <- chol(kov_proposal)
  skala <- 2.4 / sqrt(ntheta)
  s_th <- 2 * sqrt(diag(kov_proposal))
  s_a <- rep(0.3, r)
  s_v <- rep(0.3, J)

  # variabel yang nilainya sama dalam satu provinsi (pulau dan terbakar)
  X_prov <- X[match(seq_len(J), prov), , drop = FALSE]
  X_prov[is.na(X_prov)] <- 0
  tingkat_prov <- which(colnames(X) != "(Intercept)" & colSums(X != X_prov[prov, , drop = FALSE]) == 0)

  # tempat menyimpan sampel
  keep <- seq(burn + thin, iter, by = thin)
  nama <- c(M$parameter, if (ada_sigma) "sigma", paste0("u_", seq_len(J)), paste0("v_", seq_len(J)),
            "tau_u2", "tau_v2", "devians")
  hasil <- matrix(NA_real_, length(keep), length(nama), dimnames = list(NULL, nama))
  riwayat <- matrix(NA_real_, burn, ntheta)
  terima <- c(blok = 0, theta = 0, u = 0, v = 0)
  k_simpan <- 0
  # ukuran langkah disesuaikan selama burn-in
  langkah_adaptasi <- function(i) min(0.5, 5 / (i + 10)^0.6)

  for (i in seq_len(iter)) {
    sp <- drop(Uo %*% a) + v[prov]
    cur <- ll(pred_x + sp, sigma_dari_theta(theta))

    # Metropolis-Hastings untuk theta sekaligus
    theta2 <- theta + skala * drop(crossprod(L, rnorm(ntheta)))
    ex2 <- drop(X %*% theta2[1:p])
    new <- ll(ex2 + sp, sigma_dari_theta(theta2))
    logr <- new - cur + lp_theta(theta2) - lp_theta(theta)
    if (is.finite(logr) && log(runif(1)) < logr) {
      theta <- theta2
      pred_x <- ex2
      cur <- new
      if (i > burn) terima["blok"] <- terima["blok"] + 1
    }
    if (i <= burn) skala <- skala * exp(langkah_adaptasi(i) * (min(1, exp(min(0, logr)), na.rm = TRUE) - 0.234))

    # Metropolis-Hastings untuk komponen theta satu per satu
    for (j in seq_len(ntheta)) {
      theta2 <- theta
      theta2[j] <- theta[j] + s_th[j] * rnorm(1)
      ex2 <- if (j <= p) pred_x + X[, j] * (theta2[j] - theta[j]) else pred_x
      new <- ll(ex2 + sp, sigma_dari_theta(theta2))
      logr <- new - cur + lp_theta(theta2) - lp_theta(theta)
      ok <- is.finite(logr) && log(runif(1)) < logr
      if (ok) {
        theta <- theta2
        pred_x <- ex2
        cur <- new
        if (i > burn) terima["theta"] <- terima["theta"] + 1 / ntheta
      }
      if (i <= burn) s_th[j] <- min(50, s_th[j] * exp(langkah_adaptasi(i) * (ok - 0.44)))
    }

    # Metropolis-Hastings untuk u
    for (k in seq_len(r)) {
      step <- s_a[k] * rnorm(1)
      sp2 <- sp + Uo[, k] * step
      new <- ll(pred_x + sp2, sigma_dari_theta(theta))
      logr <- new - cur - tau_u2 * lam[k] * ((a[k] + step)^2 - a[k]^2) / 2
      ok <- is.finite(logr) && log(runif(1)) < logr
      if (ok) {
        a[k] <- a[k] + step
        sp <- sp2
        cur <- new
        if (i > burn) terima["u"] <- terima["u"] + 1 / r
      }
      if (i <= burn) s_a[k] <- s_a[k] * exp(langkah_adaptasi(i) * (ok - 0.44))
    }

    # Metropolis-Hastings untuk v
    if (cox) {
      for (g in seq_len(J)) {
        step <- s_v[g] * rnorm(1)
        sp2 <- sp
        sp2[prov == g] <- sp2[prov == g] + step
        new <- ll(pred_x + sp2, 1)
        logr <- new - cur - tau_v2 * ((v[g] + step)^2 - v[g]^2) / 2
        ok <- is.finite(logr) && log(runif(1)) < logr
        if (ok) {
          v[g] <- v[g] + step
          sp <- sp2
          cur <- new
          if (i > burn) terima["v"] <- terima["v"] + 1 / J
        }
        if (i <= burn) s_v[g] <- s_v[g] * exp(langkah_adaptasi(i) * (ok - 0.44))
      }
    } else {
      step <- s_v * rnorm(J)
      lama <- ll_obs(pred_x + sp, sigma_dari_theta(theta))
      baru <- ll_obs(pred_x + sp + step[prov], sigma_dari_theta(theta))
      jml <- rowsum(baru - lama, prov)
      selisih <- numeric(J)
      selisih[as.integer(rownames(jml))] <- jml[, 1]
      logr <- selisih - tau_v2 * ((v + step)^2 - v^2) / 2
      ok <- is.finite(logr) & log(runif(J)) < logr
      v[ok] <- v[ok] + step[ok]
      if (i <= burn) s_v <- s_v * exp(langkah_adaptasi(i) * (ok - 0.44))
      if (i > burn) terima["v"] <- terima["v"] + mean(ok)
    }

    # Gibbs untuk menggeser intersep dan v, supaya lebih cepat konvergen
    if (cox) {
      v <- v - rnorm(1, mean(v), sqrt(1 / (J * tau_v2)))
    } else {
      pr <- J * tau_v2 + 1 / sigma_alpha2
      g <- rnorm(1, (tau_v2 * sum(v) - theta[1] / sigma_alpha2) / pr, sqrt(1 / pr))
      theta[1] <- theta[1] + g
      v <- v - g
    }

    # sama, untuk variabel tingkat provinsi
    for (k in tingkat_prov) {
      xk <- X_prov[, k]
      pr <- sum(xk^2) * tau_v2 + 1 / var_theta[k]
      g <- rnorm(1, (tau_v2 * sum(xk * v) - theta[k] / var_theta[k]) / pr, sqrt(1 / pr))
      theta[k] <- theta[k] + g
      v <- v - g * xk
    }

    # sama, untuk u dan v
    for (k in seq_len(r)) {
      pr <- tau_u2 * lam[k] + tau_v2
      g <- rnorm(1, (tau_v2 * sum(U[, k] * v) - tau_u2 * lam[k] * a[k]) / pr, sqrt(1 / pr))
      a[k] <- a[k] + g
      v <- v - g * U[, k]
    }
    pred_x <- drop(X %*% theta[1:p])

    # Gibbs untuk presisi tau_u2 dan tau_v2.
    # # Urutan indeks hyperprior mengikuti (3.19) skripsi dan (49) laporan:
    # tau_u2 ~ Gamma(alpha_v, mu_v), tau_v2 ~ Gamma(alpha_u, mu_u), shape-scale.
    # r adalah rank D-W, setelah kendala jumlah nol tiap komponen terhubung.
    tau_u2 <- rgamma(1, shape = alpha_v + r / 2, scale = 1 / (1 / mu_v + sum(lam * a^2) / 2))
    tau_v2 <- rgamma(1, shape = alpha_u + J / 2, scale = 1 / (1 / mu_u + sum(v^2) / 2))

    if (i <= burn) {
      riwayat[i, ] <- theta
      if (i %% 500 == 0 && i >= 1000) {
        # perbarui matriks proposal
        C <- cov(riwayat[(i / 2):i, , drop = FALSE])
        L <- chol(C + diag(1e-6, ntheta))
      }
    } else if ((i - burn) %% thin == 0) {
      k_simpan <- k_simpan + 1
      u <- drop(U %*% a)
      dev <- -2 * ll(pred_x + drop(Uo %*% a) + v[prov], sigma_dari_theta(theta))
      hasil[k_simpan, ] <- c(theta[1:p], if (ada_sigma) exp(theta[ntheta]), u, v, tau_u2, tau_v2, dev)
    }
  }
  list(samp = hasil, terima = terima / (iter - burn))
}

# DIC = 2*Dbar - Dhat
hitung_dic <- function(S, M, J) {
  m <- colMeans(S)
  pred <- drop(M$X %*% m[M$parameter]) +
    (m[paste0("u_", seq_len(J))] + m[paste0("v_", seq_len(J))])[M$prov]
  sigma <- if (M$keluarga %in% PUNYA_SIGMA) m[["sigma"]] else 1
  Dhat <- -2 * sum(buat_loglik(M)(unname(pred), sigma))
  Dbar <- m[["devians"]]
  c(Dbar = Dbar, Dhat = Dhat, pD = Dbar - Dhat, DIC = 2 * Dbar - Dhat)
}

# ringkasan hasil satu model
ringkas <- function(z, R) {
  M <- siapkan_model(z$data, W, z$keluarga, z$vars)
  S <- do.call(rbind, lapply(R, `[[`, "samp"))
  par_utama <- c(M$parameter, if (z$keluarga %in% PUNYA_SIGMA) "sigma")
  variabel <- c(colnames(M$X), if (z$keluarga %in% PUNYA_SIGMA) "sigma")
  par_hiper <- c("tau_u2", "tau_v2")
  par_diagnostik <- c(par_utama, par_hiper)
  # Rhat untuk cek konvergensi
  rhat <- sapply(par_diagnostik, function(k) {
    x <- sapply(R, function(r) r$samp[, k])
    N <- nrow(x)
    if (ncol(x) < 2) return(NA_real_)
    Wv <- mean(apply(x, 2, var))
    sqrt((Wv * (N - 1) / N + var(colMeans(x))) / Wv)
  })
  ess <- coda::effectiveSize(coda::mcmc.list(lapply(R, function(r)
    coda::mcmc(r$samp[, par_diagnostik, drop = FALSE]))))
  # interval kredibel 95%
  q <- apply(S[, par_utama, drop = FALSE], 2, quantile, c(0.025, 0.975))
  rerata <- colMeans(S[, par_utama, drop = FALSE])
  bukan_koef <- par_utama %in% c("alpha", "sigma")
  post <- data.frame(id = z$id, parameter = par_utama, variabel = variabel,
                     rerata = rerata, bawah95 = q[1, ], atas95 = q[2, ],
                     signifikan = ifelse(
  par_utama == "sigma",
  NA_character_,
  ifelse(q[1, ] > 0 | q[2, ] < 0, "Ya", "Tidak")
),
                     rasio = ifelse(bukan_koef, NA, exp(rerata)), # hazard ratio (CPH) atau time ratio (AFT)
                     rasio_bawah = ifelse(bukan_koef, NA, exp(q[1, ])),
                     rasio_atas = ifelse(bukan_koef, NA, exp(q[2, ])),
                     Rhat = rhat[par_utama], ESS = ess[par_utama], row.names = NULL)
  q_hiper <- apply(S[, par_hiper, drop = FALSE], 2, quantile, c(0.025, 0.975))
  hiper <- data.frame(id = z$id, parameter = par_hiper,
                      definisi = "presisi", rerata = colMeans(S[, par_hiper, drop = FALSE]),
                      bawah95 = q_hiper[1, ], atas95 = q_hiper[2, ],
                      Rhat = rhat[par_hiper], ESS = ess[par_hiper], row.names = NULL)
  J <- nrow(A)
  u <- colMeans(S[, paste0("u_", seq_len(J))])
  v <- colMeans(S[, paste0("v_", seq_len(J))])
  list(dic = data.frame(id = z$id, keluarga = z$keluarga, variabel = paste(z$vars, collapse = " + "),
                        t(hitung_dic(S, M, J))),
       post = post,
       hiper = hiper,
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
  clusterExport(klaster, c("W", "A", "ITER", "BURN", "sigma_k2", "sigma_alpha2", "alpha_sigma", "mu_sigma",
                           "alpha_u", "mu_u", "alpha_v", "mu_v",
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
HIPER <- gabung("hiper")
SPASIAL <- gabung("spasial")
write.csv(DIC, "hasil/rincian_DIC.csv", row.names = FALSE)
write.csv(POST, "hasil/rincian_posterior.csv", row.names = FALSE)
write.csv(HIPER, "hasil/rincian_hiperparameter.csv", row.names = FALSE)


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
  data.frame(Parameter = P$parameter, Variable = P$variabel,
             Original_mean = A$rerata[match(P$variabel, A$variabel)],
             Mean = P$rerata, CI_2.5 = P$bawah95, CI_97.5 = P$atas95,
             Sig = ifelse(
    P$variabel == "pulauPapua",
    "Limited data",
    ifelse(P$signifikan == "Ya", "Yes", "No")
),
             Ratio = P$rasio, Rhat = P$Rhat)
}
nomor <- 4
for (m in names(VARIABEL)) {
  write.csv(tabel_posterior(m), paste0("hasil/Tabel_", nomor, "_", gsub(" ", "_", m), ".csv"), row.names = FALSE)
  nomor <- nomor + 1
}
cat("\nKoefisien luas kebakaran\n")
print(POST[POST$variabel == "terbakar",
           c("model", "parameter", "variabel", "rerata", "bawah95", "atas95", "signifikan", "rasio")],
      row.names = FALSE, digits = 3)
cat("\nRhat terbesar (tanpa koefisien Papua):", round(max(POST$Rhat[POST$variabel != "pulauPapua"]), 3), "\n")


# 8. Uji asumsi PH (Schoenfeld), hanya untuk CPH
uji_ph <- function(z) {
  M <- siapkan_model(d, W, z$keluarga, z$vars)
  dd <- cbind(M$d, waktu_ = M$t, status_ = M$delta)
  do.call(rbind, lapply(c("efron", "breslow"), function(ties) {
    rumus <- reformulate(z$vars, "Surv(waktu_, status_)")
    fit <- coxph(
  rumus,
  data = dd,
  ties = ties,
  model = TRUE
)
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
  for (nm in c(R[[k]]$post$parameter, R[[k]]$hiper$parameter, "devians"))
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
P <- POST[POST$variabel == "terbakar", ]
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


# 10a. Cek data dengan skripsi
# dengan 7 variabel, p-value harus sama dengan Tabel 4.3 skripsi
CEK <- uji_ph(list(model = "7 variabel", versi = "awal", keluarga = "CPH",
                   vars = c("PDRB", "tambang", "penduduk", "perkebunan", "hutan", "sawit", "pulau")))
CEK <- CEK[CEK$ties == "efron", c("Variable", "df", "p_value")]
CEK$Thesis <- c(0.4609, 0.2720, 0.6027, 0.0655, 0.0014, 0.0340, 5e-7, 7.5e-6)
write.csv(CEK, "hasil/Tabel_3a_cek_data_dengan_skripsi.csv", row.names = FALSE)
cat("\nCek data dengan Tabel 4.3 skripsi\n")
print(CEK, row.names = FALSE, digits = 4)


# 10b. Uji PH dengan efek spasial, hanya pemeriksaan tambahan
# Tabel_3 tetap hasil utama karena caranya sama seperti skripsi (tanpa efek spasial)
uji_ph_spasial <- function(z) {
  M <- siapkan_model(d, W, z$keluarga, z$vars)
  s <- SPASIAL[SPASIAL$model == z$model & SPASIAL$versi == z$versi, ]
  dd <- cbind(M$d, waktu_ = M$t, status_ = M$delta, spasial_ = s$total[M$prov])
  do.call(rbind, lapply(c("efron", "breslow"), function(ties) {
    rumus <- reformulate(c(z$vars, "offset(spasial_)"), "Surv(waktu_, status_)")
    fit <- coxph(rumus, data = dd, ties = ties, model = TRUE)
    h <- cox.zph(fit)$table
    data.frame(model = z$model, versi = z$versi, ties = ties, Variable = rownames(h),
               chisq = h[, "chisq"], df = h[, "df"], p_value = h[, "p"],
               PH_met = ifelse(h[, "p"] > 0.05, "Yes", "No"), row.names = NULL)
  }))
}
PH_SPASIAL <- do.call(rbind, lapply(Filter(function(z) z$keluarga == "CPH", daftar), uji_ph_spasial))
write.csv(PH_SPASIAL, "hasil/Tabel_3b_uji_PH_offset_spasial.csv", row.names = FALSE)


# 10c. Prediksi dan peta
# rata-rata posterior, data, dan efek spasial dimasukkan ke model, seperti skripsi subbab 4.5
# CPH: HR = exp(xb + u + v), AFT: T = exp(alpha + xb + u + v) dalam tahun sejak 2004
tanpa_kejadian <- names(which(tapply(d$status, d$pulau, sum) == 0)) # hasilnya Papua
PRED <- data.frame(Province = d$provinsi, Regency = d[["kota/kab"]], Island = d$pulau,
                   Status = d$status, Time = d$waktu)
for (k in seq_along(daftar)) {
  z <- daftar[[k]]
  M <- siapkan_model(z$data, W, z$keluarga, z$vars)
  b <- setNames(R[[k]]$post$rerata, R[[k]]$post$variabel)
  ln_prediksi <- drop(M$X %*% b[colnames(M$X)]) + R[[k]]$spasial$total[M$prov]
  nm <- paste(gsub(" ", "_", z$model), ifelse(z$versi == "awal", "original", "extended"), sep = "_")
  hasil_prediksi <- ifelse(z$keluarga == "CPH", "HR", "T")
  PRED[[paste0("ln", hasil_prediksi, "_", nm)]] <- ln_prediksi
  PRED[[paste0(hasil_prediksi, "_", nm)]] <- exp(ln_prediksi)
  # median waktu survival AFT: T * (log 2)^sigma, untuk Eksponensial sigma = 1
  if (z$keluarga != "CPH") {
    sigma <- if ("sigma" %in% names(b)) b[["sigma"]] else 1
    PRED[[paste0("medianT_", nm)]] <- exp(ln_prediksi) * log(2)^sigma
  }
}
# Tidak terdapat kejadian deforestasi yang teramati di Papua selama periode pengamatan.
# Prediksi berbasis model perlu diinterpretasikan dengan hati-hati.
PRED$Note <- ifelse(
  d$pulau %in% tanpa_kejadian,
  "No observed events during the study period; interpret model-based predictions with caution",
  ""
)
write.csv(PRED, "hasil/Tabel_12_prediksi_kabkota.csv", row.names = FALSE)

# rata-rata ln prediksi tiap provinsi
kolom_ln <- grep("^ln", names(PRED), value = TRUE)
PRED_PROV <- aggregate(PRED[kolom_ln], PRED["Province"], mean)
PRED_PROV <- cbind(PRED_PROV[1], n = as.vector(table(PRED$Province)[PRED_PROV$Province]), PRED_PROV[-1])
PRED_PROV$Note <- PRED$Note[match(PRED_PROV$Province, PRED$Province)]
write.csv(PRED_PROV, "hasil/Tabel_13_prediksi_provinsi.csv", row.names = FALSE)

# median HR dan T tiap kelompok pulau, Papua di CPH 1 dan AFT tidak bisa dipastikan (lihat Note)
kolom_asli <- grep("^(HR|T)_", names(PRED), value = TRUE)
PRED_PULAU <- aggregate(PRED[kolom_asli], PRED["Island"], median)
PRED_PULAU$Note <- ifelse(
  PRED_PULAU$Island %in% tanpa_kejadian,
  "No observed events during the study period; interpret model-based predictions with caution",
  ""
)
write.csv(PRED_PULAU, "hasil/Tabel_14_median_pulau.csv", row.names = FALSE)

# hazard ratio (CPH) dan time ratio (AFT) dengan interval 95%, untuk model dengan luas kebakaran
RASIO <- POST[POST$versi == "terbakar" & !is.na(POST$rasio), ]
RASIO <- data.frame(Model = RASIO$model, Variable = RASIO$variabel, Ratio = RASIO$rasio,
                    CI_2.5 = RASIO$rasio_bawah, CI_97.5 = RASIO$rasio_atas,
                    Sig = ifelse(
  RASIO$variabel == "pulauPapua",
  "Limited data",
  ifelse(RASIO$signifikan == "Ya", "Yes", "No")
),
                    Note = ifelse(RASIO$variabel %in% paste0("pulau", tanpa_kejadian),
                                  "No events in Papua, exact size not determined by the data", ""))
write.csv(RASIO, "hasil/Tabel_15_HR_dan_TR.csv", row.names = FALSE)
cat("\nHR dan TR luas kebakaran, tiap naik 10.000 ha\n")
beta_kebakaran <- POST[POST$variabel == "terbakar", ]
print(data.frame(model = beta_kebakaran$model, rasio = exp(beta_kebakaran$rerata * 10000 / TETAPAN$SD)),
      row.names = FALSE, digits = 4)

# peta tiap kabupaten/kota, warna lebih gelap = lebih rawan
# batas wilayah: BPS 2020 dari geoBoundaries (CC BY 3.0 IGO), sudah disederhanakan
batas <- read.csv("data/batas_kabkota.csv", check.names = FALSE)
# Pada model yang memuat variabel pulau, Papua dikecualikan dari penentuan rentang skala warna.
# Warna paling terang tidak membuktikan bahwa Papua memiliki risiko deforestasi paling rendah.
# nilai berisi satu peta atau dua peta berdampingan dengan skala warna yang sama
gambar_peta <- function(nilai, file, judul, gelap_besar, ada_pulau) {
  papua <- ada_pulau & d$pulau %in% tanpa_kejadian
  palet <- hcl.colors(100, "YlOrRd", rev = gelap_besar)
  terang <- palet[ifelse(gelap_besar, 1, 100)]
  rentang <- range(sapply(nilai, function(x) range(x[!papua])))
  baris_d <- match(paste(batas$provinsi, batas[["kota/kab"]]), paste(d$provinsi, d[["kota/kab"]]))
  n_peta <- length(nilai)
  png(file, width = 1 + 8 * n_peta, height = 4, units = "in", res = 200)
  layout(matrix(1:(n_peta + 1), 1), widths = c(rep(8, n_peta), 1.2))
  for (k in 1:n_peta) {
    x <- pmin(pmax(nilai[[k]], rentang[1]), rentang[2])
    warna_daerah <- palet[1 + round(99 * (x - rentang[1]) / diff(rentang))]
    par(mar = c(1, 0.5, 2, 0))
    plot(NA, xlim = c(95, 141), ylim = c(-11, 6), asp = 1, axes = FALSE, xlab = "", ylab = "",
         main = judul[k], font.main = 1, cex.main = 1)
    for (i in split(seq_len(nrow(batas)), batas$bagian)) {
      w <- warna_daerah[baris_d[i[1]]]
      polygon(batas$lon[i], batas$lat[i], col = ifelse(is.na(w), "grey85", w), border = "grey40", lwd = 0.2)
    }
    legend("bottomleft", c(if (ada_pulau) "Papua: no events, beyond the lightest colour", "Not in the data"),
           fill = c(if (ada_pulau) terang, "grey85"), bty = "n", cex = 0.85)
  }
  par(mar = c(4, 0.5, 4, 3.2), las = 1)
  image(1, seq(rentang[1], rentang[2], length.out = 100), t(1:100), col = palet, axes = FALSE, xlab = "", ylab = "")
  axis(4)
  box()
  dev.off()
}
# Gambar 5-8: model dengan luas kebakaran, Gambar 9-12: model awal dan model dengan luas kebakaran
# Gambar 13-16: model dengan luas kebakaran dalam skala asli (HR dan T dalam tahun)
nomor <- 5
for (m in names(VARIABEL)) {
  cph <- KELUARGA[[m]] == "CPH"
  nm <- gsub(" ", "_", m)
  awal <- PRED[[paste0(ifelse(cph, "lnHR_", "lnT_"), nm, "_original")]]
  baru <- PRED[[paste0(ifelse(cph, "lnHR_", "lnT_"), nm, "_extended")]]
  judul <- paste0(ifelse(cph, "Predicted ln(HR), ", "Predicted ln(T), "), m, c(" original", " with burned area"))
  ada_pulau <- "pulau" %in% VARIABEL[[m]]
  gambar_peta(list(baru), paste0("hasil/Gambar_", nomor, "_peta_", nm, ".png"), judul[2], cph, ada_pulau)
  gambar_peta(list(awal, baru), paste0("hasil/Gambar_", nomor + 4, "_perbandingan_peta_", nm, ".png"),
              judul, cph, ada_pulau)
  gambar_peta(list(exp(baru)), paste0("hasil/Gambar_", nomor + 8, "_peta_skala_asli_", nm, ".png"),
              sub("ln\\((HR|T)\\)", "\\1", judul[2]), cph, ada_pulau)
  nomor <- nomor + 1
}


# 10d. Diagnostik MCMC semua parameter, termasuk u dan v
diagnostik <- function(z, rantai) {
  semua <- lapply(rantai, function(r) {
    uv <- r$samp[, paste0("u_", 1:34)] + r$samp[, paste0("v_", 1:34)]
    colnames(uv) <- paste0("u+v_", 1:34)
    cbind(r$samp[, colnames(r$samp) != "devians"], uv)
  })
  par <- colnames(semua[[1]])

u_isolasi <- paste0("u_", which(rowSums(A) == 0))

par <- setdiff(par, u_isolasi)

Rhat <- sapply(par, function(k) {
    x <- sapply(semua, function(s) s[, k])
    N <- nrow(x)

    Wv <- mean(apply(x, 2, var))

    if (!is.finite(Wv) || Wv <= 0) {
        return(NA_real_)
    }

    sqrt((Wv * (N - 1) / N + var(colMeans(x))) / Wv)
})
  ESS <- coda::effectiveSize(coda::mcmc.list(lapply(semua, function(s) coda::mcmc(s[, par]))))
  jenis <- ifelse(grepl("^(alpha|beta|sigma)", par), "alpha/beta/sigma", sub("_[0-9]+$", "", par))
  nomor_prov <- suppressWarnings(as.integer(sub("^.*_", "", par)))
  data.frame(model = z$model, versi = z$versi, jenis = jenis, parameter = par,
             provinsi = W$nama[nomor_prov], Rhat = Rhat, ESS = as.numeric(ESS), row.names = NULL)
}
DIAG <- do.call(rbind, Map(diagnostik, daftar, keluaran))
write.csv(DIAG, "hasil/Tabel_11_diagnostik_MCMC.csv", row.names = FALSE)
RINGKAS_DIAG <- do.call(rbind, lapply(split(DIAG, list(DIAG$jenis, DIAG$versi, DIAG$model), drop = TRUE), function(x)
  data.frame(model = x$model[1], versi = x$versi[1], jenis = x$jenis[1], banyak = nrow(x),
             Rhat_max = round(max(x$Rhat), 3), ESS_min = round(min(x$ESS)))))
write.csv(RINGKAS_DIAG, "hasil/Tabel_11b_ringkasan_diagnostik.csv", row.names = FALSE)
cat("\nDiagnostik MCMC\n")
print(RINGKAS_DIAG, row.names = FALSE)


# 10e. Versi R dan paket
writeLines(capture.output(sessionInfo()), "hasil/versi_R.txt")


# 10f. Keterangan Papua dan ESS di Tabel 4 sampai 7
# Papua tidak punya kejadian, jadi besar koefisiennya tidak bisa dipastikan dari data
nomor <- 4
for (m in names(VARIABEL)) {
  tabel <- tabel_posterior(m)
  tabel$ESS <- POST$ESS[POST$model == m & POST$versi == "terbakar"]
  tabel$Note <- ifelse(tabel$Variable %in% paste0("pulau", tanpa_kejadian),
                       "No events in Papua, exact size not determined by the data", "")
  write.csv(tabel, paste0("hasil/Tabel_", nomor, "_", gsub(" ", "_", m), ".csv"), row.names = FALSE)
  nomor <- nomor + 1
}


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
    p <- r$post[r$post$variabel == "terbakar", ]
    f <- sd(d$luas_terbakar) / sd(data$luas_terbakar)
    if (nrow(p) == 0) p <- data.frame(rerata = NA, bawah95 = NA, atas95 = NA)
    data.frame(Model = model, Test = uji, Mean = p$rerata * f, CI_2.5 = p$bawah95 * f,
               CI_97.5 = p$atas95 * f, DIC = r$dic$DIC,
               Rhat_max = max(r$post$Rhat[r$post$variabel != "pulauPapua"]))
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
