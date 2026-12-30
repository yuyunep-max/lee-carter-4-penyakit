# =========================================================================
# POISSON LOG-BILINEAR LEE-CARTER MODEL FOR CAUSE-SPECIFIC MORTALITY
# West Kalimantan, 2016-2025 (heart disease, stroke, cancer, kidney failure)
# Code of: Pratiwi, Rahmawati, and Febrisutisyanto, "Cause-Specific Mortality
# Projection in West Kalimantan Using a Poisson Log-Bilinear Lee-Carter Model".
#
# Base R only (R >= 4.0), no additional packages. Runtime about 3 minutes.
# Input : data_simulated.csv (SIMULATED deaths with the structure of the BPJS Kesehatan data; see README.md)
#         To reproduce the paper, replace it by the BPJS Kesehatan file with the same columns
#         (Penyebab, JK, Umur, Tahun, Jumlah_Kematian_D, Populasi_E), available on request subject to BPJS Kesehatan permission.
# Output: CSV tables and PNG figures in the folder hasil_R/ (file names are in Indonesian, see README.md).
# Sections (comments below are in Indonesian):
#   R1  data, exposure correction (male 16-60), official BPS population projection 2026-2030
#   R2  Poisson log-bilinear estimation (Brouhns et al. 2002)
#   R3  parameters, kappa, deviance residuals
#   R4  scenarios: base = random walk without drift, RWD = sensitivity, return to the 2016-2019 mean = illustrative
#   R5  out-of-sample validation (MAPE, sMAPE, MAE, RMSE, MASE; split and rolling origin)
#   R6  AICc random walk with versus without drift
#   R7  negative binomial comparison
#   R8  prediction intervals by simulation (bootstrap parameters, drift, overdispersion, joint simulation)
#   R9  empirical coverage of the intervals
#   R10 sensitivity analyses and plausibility check against national death rates
#   R13 checks of the male 16-60 exposure correction and of the insurance coverage path
#   R11 figures
# =========================================================================
options(stringsAsFactors = FALSE, width = 140)
set.seed(20261128)
dir.create("hasil_R", showWarnings = FALSE)
pesan <- function(...) { cat(sprintf(...), "\n"); flush.console() }

# ------------------------------- SETTINGS -------------------------------
file_excel <- "GG.xlsx"                          # original Excel workbook (not shared); used only if present and readxl is installed
sheet_data <- "Gagal ginjal"
file_csv   <- "data_simulated.csv"               # simulated data (default), or the BPJS Kesehatan file with the same columns
penyebab_dipakai <- c("Gagal Ginjal", "Jantung", "Kanker", "Stroke")
umur_order <- c("1-15 Tahun", "16-60 Tahun", ">60 Tahun")
tahun <- 2016:2025; nT <- length(tahun); n_ramal <- 5; thn_proyeksi <- 2026:2030
if (!exists("N_SIM")) N_SIM <- 20000; if (!exists("N_BOOT")) N_BOOT <- 1000; if (!exists("N_SIM_COV")) N_SIM_COV <- 4000   # may be reduced for a quick test
EN <- c("Gagal Ginjal" = "Kidney failure", "Jantung" = "Heart disease", "Kanker" = "Cancer", "Stroke" = "Stroke")

# =========================================================================
# R1: DATA DAN EKSPOSUR
# =========================================================================
if (file.exists(file_excel) && requireNamespace("readxl", quietly = TRUE)) {
  data <- readxl::read_excel(file_excel, sheet = sheet_data)
  nb <- tolower(trimws(gsub("[[:space:]_\u00a0]+", " ", names(data))))
  ck <- function(p) which(grepl(p, nb))[1]
  df <- data.frame(Tahun = as.integer(data[[ck("^tahun")]]), Umur = trimws(gsub("\u00a0", " ", as.character(data[[ck("^umur")]]))),
                   JK = trimws(as.character(data[[ck("^(jk|jenis kelamin)")]])), Penyebab = trimws(gsub("\u00a0", " ", as.character(data[[ck("^penyebab")]]))),
                   D = as.numeric(data[[ck("^jumlah")]]), E = as.numeric(data[[ck("^populasi")]]))
  df <- df[!is.na(df$Tahun) & df$Penyebab %in% penyebab_dipakai & df$Tahun %in% tahun, ]
  pesan("Data dibaca dari Excel: %s", file_excel)
} else {
  d0 <- read.csv(file_csv)
  df <- data.frame(Tahun = d0$Tahun, Umur = d0$Umur, JK = d0$JK, Penyebab = d0$Penyebab, D = d0$Jumlah_Kematian_D, E = d0$Populasi_E)
  pesan("Data dibaca dari CSV: %s", file_csv)
}
kombinasi <- unique(df[, c("Penyebab", "JK")]); kombinasi <- kombinasi[order(kombinasi$Penyebab, kombinasi$JK), ]
kunci <- paste(kombinasi$Penyebab, kombinasi$JK, sep = " - "); nK <- nrow(kombinasi)
LAB <- paste0(EN[kombinasi$Penyebab], " (", ifelse(kombinasi$JK == "L", "M", "F"), ")")
mat_of <- function(pen, jk, v) { m <- matrix(NA, 3, nT, dimnames = list(umur_order, tahun))
  for (u in umur_order) for (t in tahun) m[u, as.character(t)] <- df[[v]][df$Penyebab == pen & df$JK == jk & df$Umur == u & df$Tahun == t]; m }
RAW <- lapply(seq_len(nK), function(i) list(D = mat_of(kombinasi$Penyebab[i], kombinasi$JK[i], "D"), E = mat_of(kombinasi$Penyebab[i], kombinasi$JK[i], "E")))
names(RAW) <- kunci

# --- Proyeksi penduduk resmi BPS (Proyeksi Penduduk Indonesia 2020-2050 hasil SP2020, Kalimantan Barat), ribu jiwa, 2020..2030
G <- c("0-4","5-9","10-14","15-19","20-24","25-29","30-34","35-39","40-44","45-49","50-54","55-59","60-64","65-69","70-74","75-79","80+")
BPS_M <- rbind(
 c(240.94,245.14,248.71,251.69,254.23,256.68,255.17,253.68,252.18,250.69,249.23), c(236.87,236.60,237.04,238.04,239.24,240.03,244.22,247.80,250.77,253.31,255.77),
 c(243.58,242.33,240.71,238.96,237.44,236.48,236.21,236.65,237.67,238.86,239.66), c(244.57,244.12,243.96,243.87,243.56,242.81,241.58,239.96,238.22,236.71,235.76),
 c(247.15,246.91,246.20,245.21,244.22,243.44,242.99,242.83,242.75,242.44,241.71), c(241.79,242.95,244.20,245.37,246.20,246.53,246.29,245.58,244.60,243.61,242.84),
 c(235.80,237.48,238.68,239.56,240.40,241.36,242.52,243.77,244.93,245.77,246.10), c(220.58,223.74,226.96,230.07,232.84,235.09,236.77,237.96,238.84,239.68,240.64),
 c(203.50,207.06,210.24,213.19,216.10,219.09,222.24,225.44,228.54,231.28,233.53), c(177.82,182.91,187.79,192.39,196.67,200.59,204.11,207.26,210.17,213.05,216.01),
 c(146.72,151.90,157.27,162.74,168.13,173.32,178.31,183.08,187.58,191.77,195.60), c(118.04,122.43,126.74,131.06,135.54,140.27,145.25,150.43,155.68,160.86,165.86),
 c(88.33,92.32,96.56,100.94,105.31,109.57,113.69,117.72,121.77,125.97,130.39), c(62.63,66.06,69.14,72.07,75.10,78.40,82.00,85.82,89.75,93.66,97.48),
 c(34.31,37.48,41.06,44.78,48.35,51.59,54.45,57.03,59.49,62.03,64.81), c(19.82,20.10,20.70,21.70,23.16,25.08,27.46,30.12,32.87,35.51,37.89),
 c(13.43,14.27,14.98,15.59,16.16,16.74,17.33,18.03,18.92,20.06,21.48))
BPS_F <- rbind(
 c(229.75,233.88,237.53,240.72,243.52,246.15,244.75,243.36,241.95,240.55,239.18), c(226.35,226.42,226.88,227.66,228.51,229.10,233.24,236.90,240.08,242.90,245.52),
 c(229.01,228.47,227.76,226.98,226.35,226.04,226.11,226.58,227.37,228.23,228.82), c(229.59,229.08,228.88,228.85,228.77,228.49,227.96,227.26,226.49,225.88,225.57),
 c(233.12,232.82,232.00,230.89,229.79,228.93,228.43,228.25,228.23,228.16,227.88), c(227.68,228.90,230.21,231.45,232.32,232.66,232.38,231.57,230.47,229.39,228.54),
 c(221.10,222.75,223.98,224.93,225.85,226.89,228.12,229.45,230.69,231.57,231.92), c(206.01,208.99,212.00,214.91,217.50,219.67,221.33,222.57,223.54,224.47,225.52),
 c(188.66,192.14,195.32,198.30,201.20,204.11,207.10,210.11,213.01,215.61,217.77), c(164.76,169.50,174.03,178.33,182.38,186.17,189.64,192.82,195.79,198.69,201.59),
 c(136.33,141.30,146.45,151.65,156.77,161.69,166.40,170.89,175.16,179.18,182.93), c(110.55,114.86,119.11,123.38,127.81,132.46,137.36,142.43,147.55,152.58,157.42),
 c(84.27,88.28,92.51,96.87,101.25,105.56,109.76,113.90,118.06,122.36,126.89), c(61.16,64.73,68.02,71.20,74.48,78.03,81.85,85.88,90.03,94.19,98.27),
 c(35.39,38.58,42.22,46.06,49.86,53.40,56.64,59.64,62.56,65.56,68.80), c(21.75,22.12,22.86,24.03,25.71,27.90,30.57,33.59,36.77,39.90,42.84),
 c(17.05,18.10,19.04,19.92,20.79,21.71,22.72,23.89,25.31,27.04,29.14))
rownames(BPS_M) <- rownames(BPS_F) <- G
# pemetaan kelompok 5-tahunan BPS ke 3 kelompok umur artikel (pembagian pecahan di batas umur 15/16 dan 60/61)
group3 <- function(B, j) {   # j = indeks tahun (1 = 2020)
  v <- B[, j]
  c(0.8*v["0-4"] + v["5-9"] + v["10-14"] + 0.2*v["15-19"],
    0.8*v["15-19"] + sum(v[c("20-24","25-29","30-34","35-39","40-44","45-49","50-54","55-59")]) + 0.2*v["60-64"],
    0.8*v["60-64"] + sum(v[c("65-69","70-74","75-79","80+")])) * 1000
}
# KOREKSI eksposur: populasi laki-laki 16-60 pada berkas (2020-2025) ~2,66x angka BPS -> diganti BPS;
# nilai 2016-2019 kelompok ini dibagi rasio rata-rata yang sama (sumbernya tidak dapat ditelusuri).
rs <- sapply(1:6, function(j) RAW[["Gagal Ginjal - L"]]$E["16-60 Tahun", as.character(2019 + j)] / group3(BPS_M, j)[2])
RBAR <- mean(rs); pesan("Rasio rata-rata populasi berkas / BPS untuk laki-laki 16-60 (2020-2025): %.4f", RBAR)
DATA <- RAW
for (i in seq_len(nK)) if (kombinasi$JK[i] == "L") {
  E2 <- DATA[[i]]$E
  for (j in 1:6) E2["16-60 Tahun", as.character(2019 + j)] <- group3(BPS_M, j)[2]
  E2["16-60 Tahun", as.character(2016:2019)] <- RAW[[i]]$E["16-60 Tahun", as.character(2016:2019)] / RBAR
  DATA[[i]]$E <- E2 }
EPROJ <- list(L = sapply(7:11, function(j) group3(BPS_M, j)), P = sapply(7:11, function(j) group3(BPS_F, j)))   # 3 x 5
write.csv(data.frame(Tahun = rep(tahun, each = 3), Umur = rep(umur_order, nT),
  E_laki_koreksi = as.vector(DATA[["Jantung - L"]]$E), E_perempuan = as.vector(DATA[["Jantung - P"]]$E)), "hasil_R/eksposur_terkoreksi.csv", row.names = FALSE)

# =========================================================================
# R2: ESTIMASI MLE (Brouhns dkk. 2002; sama dengan skrip lama, ditambah bobot W)
# =========================================================================
fit_lc <- function(D, E, W = NULL, max_iter = 300, tol = 1e-8) {
  nA <- nrow(D); nTT <- ncol(D); if (is.null(W)) W <- matrix(1, nA, nTT)
  a <- log((rowSums(W * D) + 0.1) / rowSums(W * E)); b <- rep(1 / nA, nA); k <- seq(-1, 1, length.out = nTT)
  act <- colSums(W) > 0; ll <- numeric(0)
  for (it in 1:max_iter) {
    Dh <- E * exp(outer(a, rep(1, nTT)) + outer(b, k)); a <- a + rowSums(W * (D - Dh)) / rowSums(W * Dh)
    Dh <- E * exp(outer(a, rep(1, nTT)) + outer(b, k)); K1 <- matrix(k, nA, nTT, byrow = TRUE)
    b <- b + rowSums(W * (D - Dh) * K1) / rowSums(W * Dh * K1^2)
    Dh <- E * exp(outer(a, rep(1, nTT)) + outer(b, k)); B1 <- matrix(b, nA, nTT)
    kn <- k; kn[act] <- (k + colSums(W * (D - Dh) * B1) / colSums(W * Dh * B1^2))[act]; k <- kn
    km <- mean(k[act]); a <- a + b * km; k[act] <- k[act] - km; bs <- sum(b); b <- b / bs; k <- k * bs
    eta <- outer(a, rep(1, nTT)) + outer(b, k); ll <- c(ll, sum(W * (D * eta - E * exp(eta))))
    if (it > 1 && abs(ll[it] - ll[it - 1]) < tol) break
  }
  Dh <- E * exp(outer(a, rep(1, nTT)) + outer(b, k))
  rt <- ifelse(D == 0, 1, D / Dh); dr <- sign(D - Dh) * sqrt(pmax(0, 2 * (D * log(rt) - (D - Dh))))
  dev <- sum(W * dr^2); npar <- 2 * nA + sum(act) - 2; dfr <- sum(W) - npar
  list(a = a, b = b, k = k, Dhat = Dh, dev = dev, df = dfr, phi = dev / dfr, conv = it < max_iter, ll = ll[it], dr = dr, act = act)
}

# =========================================================================
# R3: ESTIMASI UTAMA, PARAMETER, DIAGNOSTIK
# =========================================================================
FITS <- lapply(DATA, function(x) fit_lc(x$D, x$E)); names(FITS) <- kunci
pesan("Konvergen: %s", paste(sapply(FITS, function(f) f$conv), collapse = " "))
par_tab <- do.call(rbind, lapply(seq_len(nK), function(i) { f <- FITS[[i]]; d <- diff(f$k); se <- sd(d) / sqrt(length(d))
  data.frame(combo = LAB[i], a0 = f$a[1], a1 = f$a[2], a2 = f$a[3], b0 = f$b[1], b1 = f$b[2], b2 = f$b[3], drift = mean(d), sigma = sd(d),
             rms = sqrt(mean(d^2)), se = se, lo = mean(d) - 1.96 * se, hi = mean(d) + 1.96 * se, t = mean(d) / se, phi = f$phi, dev = f$dev,
             conv = f$conv, corr = max(abs(cor(t(DATA[[i]]$D)) - diag(3)))) }))
print(round(par_tab[, -1], 3)); write.csv(par_tab, "hasil_R/parameter.csv", row.names = FALSE)
kap <- t(sapply(FITS, function(f) f$k)); rownames(kap) <- LAB; colnames(kap) <- tahun; print(round(kap, 2)); write.csv(kap, "hasil_R/kappa.csv")
rl <- do.call(rbind, lapply(seq_len(nK), function(i) data.frame(c = i, age = rep(1:3, nT), year = rep(tahun, each = 3), r = as.vector(FITS[[i]]$dr))))
cat("\n|residual|>2:", sum(abs(rl$r) > 2), "dari", nrow(rl), sprintf("(%.1f%%)", 100 * mean(abs(rl$r) > 2)), "; maks:", round(max(abs(rl$r)), 2), "\n")
rms_th <- tapply(rl$r, rl$year, function(x) sqrt(mean(x^2))); cat("RMS residual per tahun:\n"); print(round(rms_th, 2))
big <- rl[abs(rl$r) > 2, ]; cat("Sel besar per kelompok umur:", table(big$age), "| pada 2025:", sum(big$year == 2025), "\n")
cat("Umur 1-15 positif 2020-22:", sum(rl$r[rl$age == 1 & rl$year %in% 2020:2022] > 0), "dari", sum(rl$age == 1 & rl$year %in% 2020:2022),
    "| negatif 2025:", sum(rl$r[rl$age == 1 & rl$year == 2025] < 0), "dari", sum(rl$age == 1 & rl$year == 2025),
    "| rerata >60 2020-21:", round(mean(rl$r[rl$age == 3 & rl$year %in% 2020:2021]), 2), "\n")
ac1 <- function(x) { x <- x - mean(x); sum(x[-1] * x[-length(x)]) / sum(x^2) }
cat("Autokorelasi lag-1 (rerata per umur):", round(sapply(FITS, function(f) mean(apply(f$dr, 1, ac1))), 2), "\n")
write.csv(rl, "hasil_R/residual_detail.csv", row.names = FALSE)

# =========================================================================
# R4: SKENARIO (DASAR = tanpa drift; RWD; kembali ke pra-2020) dengan eksposur BPS
# =========================================================================
H <- 1:n_ramal
kpath <- function(f, scn) { kT <- tail(f$k, 1); d <- mean(diff(f$k))
  switch(scn, base = rep(kT, 5), rwd = kT + d * H, ret = kT + (mean(f$k[1:4]) - kT) * H / 5) }
proj_cell <- function(i, scn, fixedE = FALSE, Eover = NULL) { f <- FITS[[i]]; kp <- kpath(f, scn)
  E <- if (!is.null(Eover)) Eover[[i]] else if (fixedE) matrix(DATA[[i]]$E[, nT], 3, 5) else EPROJ[[kombinasi$JK[i]]]
  sapply(1:5, function(j) E[, j] * exp(f$a + f$b * kp[j])) }
SC <- list(); for (fx in c(FALSE, TRUE)) for (s in c("base", "rwd", "ret")) SC[[paste(s, fx)]] <- t(sapply(seq_len(nK), function(i) colSums(proj_cell(i, s, fx))))
akt25 <- sapply(DATA, function(x) sum(x$D[, nT]))
cat("\nTotal proyeksi 2026-2030 (eksposur BPS):\n"); for (s in c("base", "rwd", "ret")) cat(s, round(colSums(SC[[paste(s, FALSE)]]), 1), "\n")
cat("Populasi tetap 2025:"); for (s in c("base", "rwd")) cat(" ", s, round(colSums(SC[[paste(s, TRUE)]])[5], 0)); cat("\n")
sk <- data.frame(combo = LAB, aktual2025 = akt25, SC[["base FALSE"]]); names(sk)[3:7] <- paste0("base", thn_proyeksi)
sk$rwd2030 <- SC[["rwd FALSE"]][, 5]; sk$ret2030 <- SC[["ret FALSE"]][, 5]; sk$perubahan_base <- 100 * (sk$base2030 / sk$aktual2025 - 1)
print(round(sk[, -1], 1)); write.csv(sk, "hasil_R/skenario_per_kombinasi.csv", row.names = FALSE)
tot_th <- sapply(tahun, function(t) sum(sapply(DATA, function(x) x$D[, as.character(t)]))); names(tot_th) <- tahun
write.csv(data.frame(Tahun = c(tahun, thn_proyeksi), Aktual = c(tot_th, rep(NA, 5)),
  Dasar = c(rep(NA, 10), colSums(SC[["base FALSE"]])), RWD = c(rep(NA, 10), colSums(SC[["rwd FALSE"]])), Kembali = c(rep(NA, 10), colSums(SC[["ret FALSE"]]))),
  "hasil_R/skenario_total.csv", row.names = FALSE)
isHS <- kombinasi$Penyebab %in% c("Jantung", "Stroke")
for (s in c("base", "rwd", "ret")) cat("Porsi jantung+stroke 2030", s, round(100 * sum(SC[[paste(s, FALSE)]][isHS, 5]) / sum(SC[[paste(s, FALSE)]][, 5]), 1), "\n")
cat("Perubahan 2030 vs 2025 (%) RWD:", round(100 * (SC[["rwd FALSE"]][, 5] / akt25 - 1)), " | return:", round(100 * (SC[["ret FALSE"]][, 5] / akt25 - 1)), "\n")
cat("Laju model 2025 laki-laki gagal ginjal >60 per 100.000:", round(1e5 * exp(FITS[[1]]$a[3] + FITS[[1]]$b[3] * tail(FITS[[1]]$k, 1)), 1),
    "| teramati:", round(1e5 * DATA[[1]]$D[3, nT] / DATA[[1]]$E[3, nT], 1), "\n")
cat("Rasio penduduk 2030/2025 (L, P):", round(EPROJ$L[, 5] / DATA[["Jantung - L"]]$E[, nT], 3), "|", round(EPROJ$P[, 5] / DATA[["Jantung - P"]]$E[, nT], 3), "\n")
cat("Rerata kematian 2016-2019:", mean(tot_th[1:4]), "\n")

# =========================================================================
# R5: VALIDASI OUT-OF-SAMPLE: RWD, tanpa drift, naif; MAPE, sMAPE, MAE, RMSE, MASE
# =========================================================================
METODE <- c("RWD", "TD", "Naive")
ramal <- function(D, E, akhir) {
  thn <- tahun; tr <- thn <= akhir; te <- !tr; f <- fit_lc(D[, tr, drop = FALSE], E[, tr, drop = FALSE]); k <- f$k; h <- seq_len(sum(te)); d <- mean(diff(k))
  Ete <- E[, te, drop = FALSE]
  cellP <- function(kf) sapply(h, function(j) Ete[, j] * exp(f$a + f$b * kf[j]))     # 3 x h
  y <- colSums(D[, tr, drop = FALSE])
  list(A = colSums(D[, te, drop = FALSE]), Acell = D[, te, drop = FALSE], h = h, scale = mean(abs(diff(y))),
       cell = list(RWD = cellP(tail(k, 1) + d * h), TD = cellP(rep(tail(k, 1), length(h))), Naive = matrix(D[, max(which(tr))], 3, length(h))))
}
meas <- function(A, P, scale) { ae <- abs(A - P); c(MAPE = mean(ae / A * 100), sMAPE = mean(200 * ae / (abs(A) + abs(P))), MAE = mean(ae), RMSE = sqrt(mean(ae^2)), MASE = mean(ae) / scale) }
SPL <- do.call(rbind, lapply(2021:2024, function(end) do.call(rbind, lapply(seq_len(nK), function(i) { r <- ramal(DATA[[i]]$D, DATA[[i]]$E, end)
  do.call(rbind, lapply(METODE, function(m) { P <- colSums(r$cell[[m]]); data.frame(end = end, combo = LAB[i], metode = m, Aktual = sum(r$A), Pred = sum(P), t(meas(r$A, P, r$scale))) })) }))))
write.csv(SPL, "hasil_R/validasi_split_detail.csv", row.names = FALSE)
SPR <- do.call(rbind, lapply(2021:2024, function(end) do.call(rbind, lapply(METODE, function(m) { s <- SPL[SPL$end == end & SPL$metode == m, ]
  data.frame(end = end, metode = m, Aktual = sum(s$Aktual), Pred = round(sum(s$Pred)), MAPE = median(s$MAPE), sMAPE = median(s$sMAPE), MAE = median(s$MAE), RMSE = median(s$RMSE), MASE = median(s$MASE)) }))))
cat("\n=== VALIDASI: median 8 kombinasi per pembagian ===\n"); print(SPR, digits = 4, row.names = FALSE); write.csv(SPR, "hasil_R/validasi_split_ringkas.csv", row.names = FALSE)
T4 <- SPL[SPL$end == 2022, ]; cat("\n=== Tabel 4 (latih 2016-2022), per kombinasi ===\n"); print(T4[, c("combo", "metode", "Aktual", "Pred", "MAPE", "sMAPE", "MASE")], digits = 4, row.names = FALSE)
write.csv(T4, "hasil_R/validasi_tabel4.csv", row.names = FALSE)
# rolling-origin
ROL <- do.call(rbind, lapply(2020:2024, function(T0) do.call(rbind, lapply(seq_len(nK), function(i) { r <- ramal(DATA[[i]]$D, DATA[[i]]$E, T0)
  do.call(rbind, lapply(METODE, function(m) { P <- colSums(r$cell[[m]]); data.frame(origin = T0, combo = i, metode = m, h = r$h, APE = abs(r$A - P) / r$A * 100,
     sAPE = 200 * abs(r$A - P) / (r$A + P), SE = abs(r$A - P) / r$scale) })) }))))
pc <- aggregate(cbind(APE, sAPE, SE) ~ combo + metode + h, ROL, mean)
RO <- do.call(rbind, lapply(1:5, function(hh) do.call(rbind, lapply(METODE, function(m) { s <- pc[pc$h == hh & pc$metode == m, ]
  data.frame(h = hh, n = length(unique(ROL$origin[ROL$h == hh])), metode = m, APE = median(s$APE), sAPE = median(s$sAPE), MASE = median(s$SE)) }))))
cat("\n=== ROLLING-ORIGIN: median 8 kombinasi ===\n"); print(RO, digits = 4, row.names = FALSE); write.csv(RO, "hasil_R/rolling_ringkas.csv", row.names = FALSE)
# WAPE menurut kelompok umur (latih 2016-2022)
WP <- do.call(rbind, lapply(seq_len(nK), function(i) { r <- ramal(DATA[[i]]$D, DATA[[i]]$E, 2022)
  do.call(rbind, lapply(1:3, function(a) data.frame(age = a, A = sum(r$Acell[a, ]), RWD = sum(abs(r$Acell[a, ] - r$cell$RWD[a, ])), TD = sum(abs(r$Acell[a, ] - r$cell$TD[a, ])), Naive = sum(abs(r$Acell[a, ] - r$cell$Naive[a, ])))) ) }))
WPA <- aggregate(. ~ age, WP, sum); WPA <- rbind(WPA, data.frame(age = 0, t(colSums(WPA[, -1]))))
WPA[, c("RWD", "TD", "Naive")] <- 100 * WPA[, c("RWD", "TD", "Naive")] / WPA$A
cat("\n=== WAPE menurut umur (0 = semua) ===\n"); print(round(WPA, 1), row.names = FALSE); write.csv(WPA, "hasil_R/wape_umur.csv", row.names = FALSE)

# =========================================================================
# R6: AICc random walk tanpa vs dengan drift (setara Arima(0,1,0) tanpa/dengan drift)
# =========================================================================
aicc <- function(inc, drift) { n <- length(inc); if (drift) { s2 <- mean((inc - mean(inc))^2); k <- 2 } else { s2 <- mean(inc^2); k <- 1 }
  -2 * (-n / 2 * (log(2 * pi * s2) + 1)) + 2 * k + 2 * k * (k + 1) / (n - k - 1) }
dAICc <- sapply(FITS, function(f) aicc(diff(f$k), FALSE) - aicc(diff(f$k), TRUE))
cat("\nAICc(tanpa drift) - AICc(drift):", round(dAICc, 2), "\n"); write.csv(data.frame(combo = LAB, selisih_AICc = dAICc), "hasil_R/aicc.csv", row.names = FALSE)

# =========================================================================
# R7: NEGATIVE BINOMIAL (sensitivitas): AIC dan dispersi Pearson
# =========================================================================
nll_nb <- function(p, D, E) { a <- p[1:3]; b <- p[4:6]; k <- p[7:16]; th <- exp(p[17]); mu <- E * exp(outer(a, rep(1, 10)) + outer(b, k))
  -sum(lgamma(D + th) - lgamma(th) - lgamma(D + 1) + th * log(th / (th + mu)) + D * log(mu / (th + mu))) }
NB <- do.call(rbind, lapply(seq_len(nK), function(i) { D <- DATA[[i]]$D; E <- DATA[[i]]$E; f <- FITS[[i]]; mu <- f$Dhat
  llp <- sum(D * log(mu) - mu - lgamma(D + 1)); best <- NULL
  for (lth in log(c(0.5, 1, 2, 5, 10, 20, 50, 100, 1e3, 1e5))) {
    r <- try(optim(c(f$a, f$b, f$k, lth), nll_nb, D = D, E = E, method = "L-BFGS-B", control = list(maxit = 3000)), silent = TRUE)
    if (!inherits(r, "try-error") && is.finite(r$value) && (is.null(best) || r$value < best$value)) best <- r }
  p <- best$par; th <- exp(p[17]); a <- p[1:3]; b <- p[4:6]; k <- p[7:16]; km <- mean(k); a <- a + b * km; k <- k - km; bs <- sum(b); b <- b / bs; k <- k * bs
  mu2 <- E * exp(outer(a, rep(1, 10)) + outer(b, k))
  data.frame(combo = LAB[i], dAIC_P_minus_NB = (-2 * llp + 28) - (2 * best$value + 30), theta = th, pearson_P = sum((D - mu)^2 / mu) / 16, pearson_NB = sum((D - mu2)^2 / (mu2 + mu2^2 / th)) / 15) }))
cat("\n=== NEGATIVE BINOMIAL vs POISSON ===\n"); print(NB, digits = 3, row.names = FALSE); write.csv(NB, "hasil_R/negbin_vs_poisson.csv", row.names = FALSE)

# =========================================================================
# R8: SIMULASI INTERVAL PREDIKSI
#   sumber: parameter (bootstrap parametrik NB, varians phi*mu), drift, inovasi kappa, kematian NB;
#   8 kombinasi disimulasikan BERSAMA dengan kovarians perubahan kappa yang dishrink ke diagonal
# =========================================================================
lambda_ss <- function(inc) { p <- nrow(inc); n <- ncol(inc); z <- (inc - rowMeans(inc)) / apply(inc, 1, sd); r <- z %*% t(z) / (n - 1); num <- 0; den <- 0
  for (i in 1:p) for (j in 1:p) if (i != j) { w <- z[i, ] * z[j, ]; num <- num + n / ((n - 1)^3) * sum((w - mean(w))^2); den <- den + r[i, j]^2 }
  min(1, max(0, num / den)) }
mvn <- function(n, S) { e <- eigen(S, symmetric = TRUE); A <- e$vectors %*% diag(sqrt(pmax(e$values, 0))); matrix(rnorm(n * nrow(S)), n) %*% t(A) }
draw_deaths <- function(mu, phi, od) { if (od && phi > 1) { lam <- rgamma(length(mu), shape = as.vector(mu) / (phi - 1), scale = phi - 1); array(rpois(length(mu), lam), dim(mu)) } else array(rpois(length(mu), as.vector(mu)), dim(mu)) }
boot_params <- function(fits, data, B) lapply(seq_along(fits), function(i) { f <- fits[[i]]; Dh <- f$Dhat; phi <- max(f$phi, 1); E <- data[[i]]$E
  A <- matrix(NA, B, 3); Bt <- matrix(NA, B, 3); kT <- numeric(B); n <- 0
  while (n < B) { Db <- if (phi > 1) matrix(rpois(length(Dh), rgamma(length(Dh), shape = as.vector(Dh) / (phi - 1), scale = phi - 1)), 3) else matrix(rpois(length(Dh), as.vector(Dh)), 3)
    fb <- try(fit_lc(Db, E), silent = TRUE); if (inherits(fb, "try-error") || !fb$conv || any(!is.finite(c(fb$a, fb$b, fb$k)))) next
    n <- n + 1; A[n, ] <- fb$a; Bt[n, ] <- fb$b; kT[n] <- tail(fb$k, 1) }
  list(a = A, b = Bt, kT = kT) })
# hasil: array nsim x nK x 3 x hz
simulate <- function(fits, Eproj, nsim, scen = "base", od = FALSE, dunc = FALSE, lam = 1, boot = NULL, hz = 5, infl = 1) {
  inc <- t(sapply(fits, function(f) diff(f$k))); n_inc <- ncol(inc); S <- cov(t(inc)); Sig <- infl * ((1 - lam) * S + lam * diag(diag(S)))
  d0 <- if (scen == "rwd") rowMeans(inc) else rep(0, nrow(inc)); h <- 1:hz
  cum <- array(0, c(nsim, hz, nrow(inc))); acc <- matrix(0, nsim, nrow(inc)); for (j in h) { acc <- acc + mvn(nsim, Sig); cum[, j, ] <- acc }
  dd <- if (dunc) matrix(d0, nsim, nrow(inc), byrow = TRUE) + mvn(nsim, Sig / n_inc) else matrix(d0, nsim, nrow(inc), byrow = TRUE)
  out <- array(0, c(nsim, nrow(inc), 3, hz))
  for (i in seq_along(fits)) { f <- fits[[i]]
    if (!is.null(boot)) { idx <- sample.int(nrow(boot[[i]]$a), nsim, replace = TRUE); a <- boot[[i]]$a[idx, , drop = FALSE]; b <- boot[[i]]$b[idx, , drop = FALSE]; kT <- boot[[i]]$kT[idx]
    } else { a <- matrix(f$a, nsim, 3, byrow = TRUE); b <- matrix(f$b, nsim, 3, byrow = TRUE); kT <- rep(tail(f$k, 1), nsim) }
    kp <- kT + outer(dd[, i], h) + cum[, , i]                       # nsim x hz
    mu <- array(0, c(nsim, 3, hz)); for (x in 1:3) for (j in h) mu[, x, j] <- Eproj[[i]][x, j] * exp(a[, x] + b[, x] * kp[, j])
    out[, i, , ] <- draw_deaths(mu, f$phi, od) }
  out }
qs <- function(x) quantile(x, c(0.025, 0.5, 0.975), names = FALSE)
Ep <- lapply(seq_len(nK), function(i) EPROJ[[kombinasi$JK[i]]])
inc_full <- t(sapply(FITS, function(f) diff(f$k))); LAM <- lambda_ss(inc_full); pesan("Intensitas shrinkage (Schafer-Strimmer), data penuh: %.4f", LAM)
pesan("Korelasi rata-rata antar-kombinasi dari perubahan kappa: %.3f", mean(cor(t(inc_full))[upper.tri(diag(nK))]))
t0 <- Sys.time(); BOOT <- boot_params(FITS, DATA, N_BOOT); pesan("Bootstrap selesai (%.0f detik)", as.numeric(difftime(Sys.time(), t0, units = "secs")))
hw <- t(sapply(BOOT, function(x) (apply(x$b, 2, quantile, 0.975) - apply(x$b, 2, quantile, 0.025)) / 2))
cat("Setengah lebar selang bootstrap beta (rerata per umur):", round(colMeans(hw), 3), "| min-maks:", round(range(hw), 3), "\n")
write.csv(data.frame(combo = LAB, hw_1_15 = hw[, 1], hw_16_60 = hw[, 2], hw_gt60 = hw[, 3]), "hasil_R/bootstrap_beta.csv", row.names = FALSE)
SET <- list(list("1 kappa+Poisson (independen)", list(scen = "base")),
            list("2 + overdispersi", list(scen = "base", od = TRUE)),
            list("3 + ketidakpastian drift", list(scen = "base", dunc = TRUE)),
            list("4 + parameter (bootstrap)", list(scen = "base", boot = BOOT)),
            list("5 semua sumber, independen", list(scen = "base", od = TRUE, dunc = TRUE, boot = BOOT)),
            list("6 semua sumber, bersama (shrinkage SS) [UTAMA]", list(scen = "base", od = TRUE, dunc = TRUE, boot = BOOT, lam = LAM)),
            list("7 semua sumber, bersama (kovarians penuh)", list(scen = "base", od = TRUE, dunc = TRUE, boot = BOOT, lam = 0)),
            list("8 skenario RWD, semua sumber, bersama", list(scen = "rwd", od = TRUE, dunc = TRUE, boot = BOOT, lam = LAM)))
SIMR <- NULL; X6 <- NULL
for (s in SET) { X <- do.call(simulate, c(list(FITS, Ep, N_SIM), s[[2]])); tot <- apply(X, c(1, 4), sum)   # nsim x hz
  q <- apply(tot, 2, qs); SIMR <- rbind(SIMR, data.frame(setting = s[[1]], tahun = thn_proyeksi, bawah = q[1, ], median = q[2, ], atas = q[3, ]))
  cat(sprintf("%-52s 2026: %6.0f (%6.0f-%6.0f) | 2030: %7.0f (%6.0f-%7.0f)\n", s[[1]], q[2, 1], q[1, 1], q[3, 1], q[2, 5], q[1, 5], q[3, 5]))
  if (grepl("UTAMA", s[[1]])) X6 <- X }
write.csv(SIMR, "hasil_R/simulasi_sumber_ketidakpastian.csv", row.names = FALSE)
# contoh: gagal ginjal laki-laki per umur (skenario dasar, semua sumber, bersama)
ex <- do.call(rbind, lapply(1:3, function(a) { q <- apply(X6[, 1, a, ], 2, qs); data.frame(umur = umur_order[a], tahun = thn_proyeksi, titik = proj_cell(1, "base")[a, ], bawah = q[1, ], median = q[2, ], atas = q[3, ]) }))
print(ex, digits = 4, row.names = FALSE); write.csv(ex, "hasil_R/contoh_interval_gagal_ginjal_L.csv", row.names = FALSE)
q8 <- do.call(rbind, lapply(seq_len(nK), function(i) { q <- apply(apply(X6[, i, , ], c(1, 3), sum), 2, qs); data.frame(combo = LAB[i], tahun = thn_proyeksi, bawah = q[1, ], median = q[2, ], atas = q[3, ]) }))
write.csv(q8, "hasil_R/interval_per_kombinasi_dasar.csv", row.names = FALSE); rm(X6)

# =========================================================================
# R9: CAKUPAN EMPIRIS INTERVAL 95% PADA DATA UJI
# =========================================================================
cakupan <- function(end) {
  tr <- tahun <= end; te <- !tr; hz <- sum(te)
  fs <- lapply(seq_len(nK), function(i) fit_lc(DATA[[i]]$D[, tr, drop = FALSE], DATA[[i]]$E[, tr, drop = FALSE]))
  Ete <- lapply(seq_len(nK), function(i) DATA[[i]]$E[, te, drop = FALSE]); A <- array(0, c(nK, 3, hz)); for (i in 1:nK) A[i, , ] <- DATA[[i]]$D[, te, drop = FALSE]
  lam <- lambda_ss(t(sapply(fs, function(f) diff(f$k))))
  V <- list(list("A: kappa+Poisson (indep) [dasar]", list(scen = "base")), list("B: + overdispersi + drift (indep) [dasar]", list(scen = "base", od = TRUE, dunc = TRUE)),
            list("C: B + bersama [dasar]", list(scen = "base", od = TRUE, dunc = TRUE, lam = lam)), list("D: RWD kappa+Poisson (indep)", list(scen = "rwd")),
            list("E: RWD semua sumber, bersama", list(scen = "rwd", od = TRUE, dunc = TRUE, lam = lam)))
  do.call(rbind, lapply(V, function(v) { X <- do.call(simulate, c(list(fs, Ete, N_SIM_COV), v[[2]], list(hz = hz)))   # nsim x nK x 3 x hz
    lo <- apply(X, c(2, 3, 4), quantile, 0.025); hi <- apply(X, c(2, 3, 4), quantile, 0.975); cell <- (A >= lo & A <= hi)
    totc <- apply(X, c(1, 2, 4), sum); loc <- apply(totc, c(2, 3), quantile, 0.025); hic <- apply(totc, c(2, 3), quantile, 0.975); Ac <- apply(A, c(1, 3), sum)
    tg <- apply(X, c(1, 4), sum); log_ <- apply(tg, 2, quantile, 0.025); hig <- apply(tg, 2, quantile, 0.975); Ag <- apply(A, 3, sum)
    data.frame(latih = end, lambda = lam, interval = v[[1]], sel = 100 * mean(cell), n_sel = length(cell), kombinasi = 100 * mean(Ac >= loc & Ac <= hic), n_komb = length(Ac),
               total = sum(Ag >= log_ & Ag <= hig), n_tahun = hz, lebar_median = median(hig - log_)) })) }
COV <- rbind(cakupan(2021), cakupan(2022)); cat("\n=== CAKUPAN INTERVAL 95% ===\n"); print(COV, digits = 4, row.names = FALSE); write.csv(COV, "hasil_R/cakupan_interval.csv", row.names = FALSE)
# Sensitivitas: varians inovasi kappa dikalikan faktor (infl) untuk melihat berapa besar pelebaran yang dibutuhkan agar cakupan mendekati 95%
cov_inf <- function(end, infl) {
  tr <- tahun <= end; te <- !tr; hz <- sum(te)
  fs <- lapply(seq_len(nK), function(i) fit_lc(DATA[[i]]$D[, tr, drop = FALSE], DATA[[i]]$E[, tr, drop = FALSE]))
  Ete <- lapply(seq_len(nK), function(i) DATA[[i]]$E[, te, drop = FALSE]); A <- array(0, c(nK, 3, hz)); for (i in 1:nK) A[i, , ] <- DATA[[i]]$D[, te, drop = FALSE]
  lam <- lambda_ss(t(sapply(fs, function(f) diff(f$k))))
  X <- simulate(fs, Ete, N_SIM_COV, scen = "base", od = TRUE, dunc = TRUE, lam = lam, hz = hz, infl = infl)
  lo <- apply(X, c(2, 3, 4), quantile, 0.025); hi <- apply(X, c(2, 3, 4), quantile, 0.975); cell <- (A >= lo & A <= hi)
  totc <- apply(X, c(1, 2, 4), sum); loc <- apply(totc, c(2, 3), quantile, 0.025); hic <- apply(totc, c(2, 3), quantile, 0.975); Ac <- apply(A, c(1, 3), sum)
  tg <- apply(X, c(1, 4), sum); Ag <- apply(A, 3, sum); g1 <- apply(tg, 2, quantile, 0.025); g2 <- apply(tg, 2, quantile, 0.975)
  data.frame(latih = end, faktor_varians = infl, sel = 100 * mean(cell), kombinasi = 100 * mean(Ac >= loc & Ac <= hic), total = sum(Ag >= g1 & Ag <= g2), n_tahun = hz, lebar_median = median(g2 - g1)) }
COVI <- do.call(rbind, lapply(c(2, 4, 8), function(f) rbind(cov_inf(2021, f), cov_inf(2022, f)))); cat("\n=== CAKUPAN DENGAN PELEBARAN VARIANS KAPPA ===\n"); print(COVI, digits = 4, row.names = FALSE); write.csv(COVI, "hasil_R/cakupan_inflasi.csv", row.names = FALSE)

# =========================================================================
# R10: SENSITIVITAS DAN PEMERIKSAAN KEWAJARAN
# =========================================================================
total_proj <- function(fs, scn, years_use, Eover = NULL) { tot <- rep(0, 5)
  for (i in seq_len(nK)) { f <- fs[[i]]; kk <- f$k[f$act]; kT <- tail(kk, 1); d <- if (scn == "rwd") mean(diff(kk)) else 0; gap <- 2025 - max(years_use)
    kp <- kT + d * (H + gap); E <- if (is.null(Eover)) Ep[[i]] else Eover[[i]]
    tot <- tot + colSums(sapply(1:5, function(j) E[, j] * exp(f$a + f$b * kp[j]))) }
  tot }
run_years <- function(years_use, data = DATA) lapply(seq_len(nK), function(i) { W <- matrix(as.numeric(tahun %in% years_use), 3, nT, byrow = TRUE); fit_lc(data[[i]]$D, data[[i]]$E, W) })
SENS <- list(); add_s <- function(nm, fs, years_use = tahun, Eover = NULL) { b <- total_proj(fs, "base", years_use, Eover); r <- total_proj(fs, "rwd", years_use, Eover); ph <- sapply(fs, function(f) f$phi)
  SENS[[nm]] <<- data.frame(analisis = nm, base2030 = b[5], rwd2030 = r[5], phi_min = min(ph), phi_maks = max(ph)); cat(sprintf("%-50s base 2030 %8.0f | RWD 2030 %9.0f | phi %.2f-%.2f\n", nm, b[5], r[5], min(ph), max(ph))) }
cat("\n=== SENSITIVITAS: total proyeksi 2030 ===\n")
add_s("A. utama (2016-2025, populasi proyeksi BPS)", run_years(tahun))
add_s("B. tanpa 2025 (latih 2016-2024)", run_years(2016:2024), 2016:2024)
add_s("C. tanpa 2020-2024 (bobot nol)", run_years(c(2016:2019, 2025)), c(2016:2019, 2025))
add_s("D. hanya 2020-2025", run_years(2020:2025), 2020:2025)
add_s("E. hanya pra-lonjakan 2016-2019", run_years(2016:2019), 2016:2019)
fsw <- lapply(seq_len(nK), function(i) { D <- DATA[[i]]$D; f <- fit_lc(D, DATA[[i]]$E, ifelse(D == 0 | D == 12, 0, 1) * 1); f$act <- rep(TRUE, nT); f }); add_s("F. sel bernilai 0 atau 12 bobot nol", fsw)
Efix <- lapply(seq_len(nK), function(i) matrix(DATA[[i]]$E[, nT], 3, 5)); add_s("G. populasi tetap pada tingkat 2025", run_years(tahun), tahun, Efix)
cov_path <- c(0.43 + (0.8488 - 0.43) * (2016:2024 - 2015) / 9, 0.8488); names(cov_path) <- tahun   # ASUMSI cakupan JKN (bukan data)
Eprox <- lapply(seq_len(nK), function(i) DATA[[i]]$E * matrix(cov_path, 3, nT, byrow = TRUE))
fsp <- lapply(seq_len(nK), function(i) { f <- fit_lc(DATA[[i]]$D, Eprox[[i]]); f$act <- rep(TRUE, nT); f })
add_s("H. eksposur dikalikan cakupan JKN (asumsi)", fsp, tahun, lapply(Ep, function(E) E * 0.8488))
SENS <- do.call(rbind, SENS); write.csv(SENS, "hasil_R/sensitivitas_2030.csv", row.names = FALSE)
cat("Kematian total 2024/2016:", round(tot_th["2024"] / tot_th["2016"], 2), "| rasio cakupan 2024/2016:", round(cov_path["2024"] / cov_path["2016"], 2), "\n")
# kewajaran: kematian tercatat vs harapan pada laju nasional (GBD 2019 lewat Muharram et al. 2024: stroke 331 ribu + penyakit jantung iskemik 245 ribu = 576 ribu kematian; GLOBOCAN 2022: 242.099 kematian kanker)
pop_wk <- sapply(tahun, function(t) sum(DATA[["Jantung - L"]]$E[, as.character(t)]) + sum(DATA[["Jantung - P"]]$E[, as.character(t)]))
hs <- sapply(tahun, function(t) sum(sapply(which(isHS), function(i) sum(DATA[[i]]$D[, as.character(t)]))))
ca <- sapply(tahun, function(t) sum(sapply(which(kombinasi$Penyebab == "Kanker"), function(i) sum(DATA[[i]]$D[, as.character(t)]))))
PL <- data.frame(tahun = tahun, pop_juta = pop_wk / 1e6, jantung_stroke = hs, harapan_kv = pop_wk * 576e3 / 270e6, rasio_hs = hs / (pop_wk * 576e3 / 270e6),
                 kanker = ca, harapan_kanker = pop_wk * 242099 / 275.5e6, rasio_kanker = ca / (pop_wk * 242099 / 275.5e6), per100k_hs = 1e5 * hs / pop_wk, per100k_kanker = 1e5 * ca / pop_wk)
cat("\n=== KEWAJARAN: kematian tercatat vs harapan pada laju nasional ===\n"); print(round(PL, 2), row.names = FALSE); write.csv(PL, "hasil_R/kewajaran.csv", row.names = FALSE)
write.csv(data.frame(Tahun = tahun, Total = tot_th), "hasil_R/total_per_tahun.csv", row.names = FALSE)

# =========================================================================
# R13: PEMERIKSAAN KOREKSI EKSPOSUR LAKI-LAKI 16-60 DAN AWAL JALUR CAKUPAN JKN (tanggapan reviewer, putaran 2)
#   (a) pembagi nilai 2016-2019 kelompok laki-laki 16-60: 1 (tanpa pembagian), 2, rasio rata-rata (utama), 3,5, dan bobot nol
#   (b) nilai awal (2015) jalur cakupan JKN pada analisis sensitivitas: 0,43 (utama) dan 0,61
# =========================================================================
cat("\n=== R13a: sensitivitas terhadap pembagi eksposur laki-laki 16-60 pada 2016-2019 ===\n")
isM <- kombinasi$JK == "L"
fit_div <- function(cdiv = NULL, zero_w = FALSE) lapply(seq_len(nK), function(i) {
  D <- DATA[[i]]$D; E <- DATA[[i]]$E; W <- NULL
  if (isM[i]) {
    if (!is.null(cdiv)) E["16-60 Tahun", as.character(2016:2019)] <- RAW[[i]]$E["16-60 Tahun", as.character(2016:2019)] / cdiv
    if (zero_w) { W <- matrix(1, 3, nT); W[2, 1:4] <- 0 } }
  f <- fit_lc(D, E, W); f$act <- rep(TRUE, nT); f })
VAR <- list("Tanpa pembagian (pembagi 1)" = fit_div(1), "Pembagi 2,0" = fit_div(2), "Pembagi rasio rata-rata (utama)" = fit_div(RBAR),
            "Pembagi 3,5" = fit_div(3.5), "Sel laki-laki 16-60 pada 2016-2019 diberi bobot nol" = fit_div(NULL, TRUE))
CORR <- do.call(rbind, lapply(names(VAR), function(nm) { fs <- VAR[[nm]]
  b <- total_proj(fs, "base", tahun); r <- total_proj(fs, "rwd", tahun)
  kc <- mean(sapply(which(isM), function(i) cor(fs[[i]]$k, FITS[[i]]$k)))
  dr <- mean(sapply(which(isM), function(i) mean(diff(fs[[i]]$k)))); a2 <- mean(sapply(which(isM), function(i) fs[[i]]$a[2]))
  m2030 <- sum(sapply(which(isM), function(i) Ep[[i]][2, 5] * exp(fs[[i]]$a[2] + fs[[i]]$b[2] * tail(fs[[i]]$k, 1))))   # laki-laki 16-60, skenario dasar 2030
  ph <- sapply(fs, function(f) f$phi)
  data.frame(variant = nm, base2030 = b[5], rwd2030 = r[5], base2030_laki_16_60 = m2030, korelasi_kappa_laki = kc, drift_laki_rerata = dr, alfa_16_60_laki_rerata = a2, phi_min = min(ph), phi_maks = max(ph)) }))
print(CORR, digits = 4, row.names = FALSE); write.csv(CORR, "hasil_R/koreksi_eksposur.csv", row.names = FALSE)
cat("\n=== R13b: sensitivitas nilai awal jalur cakupan JKN ===\n")
cov_alt <- function(start) { cp <- c(start + (0.8488 - start) * (2016:2024 - 2015) / 9, 0.8488)
  Epx <- lapply(seq_len(nK), function(i) DATA[[i]]$E * matrix(cp, 3, nT, byrow = TRUE))
  fs <- lapply(seq_len(nK), function(i) { f <- fit_lc(DATA[[i]]$D, Epx[[i]]); f$act <- rep(TRUE, nT); f })
  Ea <- lapply(Ep, function(E) E * 0.8488)
  data.frame(awal_2015 = start, base2030 = total_proj(fs, "base", tahun, Ea)[5], rwd2030 = total_proj(fs, "rwd", tahun, Ea)[5], rasio_cakupan_2024_2016 = cp[9] / cp[1]) }
CAWAL <- do.call(rbind, lapply(c(0.43, 0.61), cov_alt)); print(CAWAL, digits = 4, row.names = FALSE); write.csv(CAWAL, "hasil_R/sensitivitas_cakupan_awal.csv", row.names = FALSE)

# =========================================================================
# R11: GRAFIK (base R). Ukuran huruf disesuaikan agar terbaca pada ukuran cetak (tanggapan reviewer, putaran 2)
# =========================================================================
warna <- c(L = "#1f77b4", P = "#d62728"); png_ok <- isTRUE(capabilities("png")) || isTRUE(capabilities("cairo"))
if (png_ok) {
  # Gambar 1: kematian menurut penyebab, 2016-2025
  png("hasil_R/fig1_kematian_penyebab.png", width = 1300, height = 850, res = 150); par(mfrow = c(2, 2), mar = c(4.1, 5, 2.2, 0.8), mgp = c(2.6, 0.8, 0))
  for (pen in penyebab_dipakai) { y <- sapply(tahun, function(t) sum(sapply(DATA[which(kombinasi$Penyebab == pen)], function(x) sum(x$D[, as.character(t)])))); yl <- c(0, max(y) * 1.12)
    plot(tahun, y, type = "n", ylim = yl, xlab = "Year", ylab = "Number of deaths", main = EN[pen], cex.main = 1.5, cex.lab = 1.35, cex.axis = 1.25, xaxt = "n")
    rect(2019.5, -1e6, 2024.5, 1e6, col = rgb(1, 0.9, 0.75, 0.6), border = NA); grid(); axis(1, c(2016, 2018, 2020, 2022, 2024), cex.axis = 1.25)
    lines(tahun, y, type = "b", pch = 19, lwd = 2, col = "#1f77b4", cex = 1.2); points(2024, y[9], pch = 21, bg = "#d62728", cex = 1.9)
    text(2023.7, y[9], paste0("peak 2024: ", y[9]), pos = 2, col = "#d62728", cex = 1.2); box() }
  dev.off()
  # Gambar 2: residual deviance dengan skala warna (ukuran cetak 5,4 x 3,5 inci, 300 dpi)
  png("hasil_R/fig2_residual.png", width = 5.4, height = 3.5, units = "in", res = 300, pointsize = 9)
  layout(matrix(1:2, 1), widths = c(4.3, 1.1)); par(mai = c(0.45, 2.0, 0.05, 0.04), mgp = c(1.7, 0.5, 0), tcl = -0.3)
  M <- do.call(rbind, lapply(FITS, function(f) f$dr)); nm_ <- as.vector(t(outer(LAB, c("1-15 years", "16-60 years", "above 60 years"), paste, sep = ", ")))
  M <- pmax(pmin(M, 4), -4); pal <- colorRampPalette(c("#2166ac", "white", "#b2182b"))(41)
  image(tahun, seq_len(nrow(M)), t(M[nrow(M):1, ]), col = pal, zlim = c(-4, 4), axes = FALSE, xlab = "Year", ylab = "", cex.lab = 1.0)
  axis(1, tahun, cex.axis = 0.9); axis(2, seq_len(nrow(M)), rev(nm_), las = 1, cex.axis = 0.88); abline(h = seq(3.5, nrow(M), by = 3), col = "grey60", lwd = 0.6); box()
  par(mai = c(0.45, 0.04, 0.05, 0.96)); zz <- seq(-4, 4, length.out = 41)
  image(1, zz, matrix(zz, 1), col = pal, axes = FALSE, xlab = "", ylab = ""); axis(4, at = c(-4, -2, 0, 2, 4), labels = c("-4 or less", "-2", "0", "2", "4 or more"), las = 1, cex.axis = 0.85)
  mtext("Deviance residual", side = 4, line = 4.5, cex = 0.9); box(); dev.off()
  # Gambar 3: kappa dan ramalan (4,92 x 2,6 inci, lebar sama dengan tampilan di naskah)
  png("hasil_R/fig3_kappa_forecast.png", width = 4.92, height = 2.6, units = "in", res = 300, pointsize = 5.8)
  par(mfrow = c(2, 4), cex = 1, mai = c(0.35, 0.4, 0.23, 0.04), omi = c(0.26, 0, 0, 0), mgp = c(3, 0.55, 0), tcl = -0.3)
  for (i in seq_len(nK)) { f <- FITS[[i]]; kt <- f$k; inc <- diff(kt); sg <- sd(inc); dr <- mean(inc); jk <- kombinasi$JK[i]; sd_h <- sg * sqrt(H + H^2 / length(inc))
    plot(NA, xlim = c(2016, 2030), ylim = range(c(kt, kt[nT] - 1.96 * sd_h, kt[nT] + 1.96 * sd_h, kt[nT] + dr * H)), xlab = "", ylab = "", axes = FALSE); box(lwd = 0.6, col = "grey35")
    title(main = LAB[i], cex.main = 1.18, line = 0.4)
    axis(1, c(2016, 2020, 2024, 2028), labels = FALSE, lwd = 0.6, col = "grey35"); mtext(c("2016", "2020", "2024", "2028"), side = 1, at = c(2016, 2020, 2024, 2028), line = 0.65, cex = 0.9)
    axis(2, las = 1, cex.axis = 1.0, lwd = 0.6, col = "grey35"); mtext("Year", side = 1, line = 1.9, cex = 1.15); lh <- par("mai")[2] / par("mar")[2]; wy <- max(strwidth(axTicks(2), cex = 1.0, units = "inches")) / lh; mtext(expression(kappa[t]), side = 2, line = 0.55 + wy + 0.45, cex = 1.5)
    polygon(c(thn_proyeksi, rev(thn_proyeksi)), c(kt[nT] - 1.96 * sd_h, rev(kt[nT] + 1.96 * sd_h)), col = adjustcolor(warna[jk], 0.18), border = NA)
    abline(v = 2025.5, lty = 3, col = "grey55"); abline(h = 0, lty = 3, col = "grey75")
    lines(tahun, kt, type = "o", pch = 19, lwd = 1.3, col = warna[jk], cex = 0.75); lines(2025:2030, rep(kt[nT], 6), lwd = 1.7, col = warna[jk]); lines(2025:2030, c(kt[nT], kt[nT] + dr * H), lty = 2, lwd = 1.3, col = "grey45") }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "", xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  lg <- c("Males, base (no drift)", "Females, base (no drift)", "RWD (sensitivity)", "95% interval, base"); lc <- c(warna["L"], warna["P"], "grey45", adjustcolor("grey50", 0.4)); lw <- c(2.2, 2.2, 1.8, 6); lt <- c(1, 1, 2, 1)
  par(lend = "butt"); sm <- 0.04; gp <- 0.008; eg <- 0.03; cx <- 1.25   # legenda satu baris, huruf diturunkan hanya bila tidak muat
  totw <- function(cx) sum(sm + gp + strwidth(lg, cex = cx, units = "user")) + eg * 3
  while (totw(cx) > 0.985) cx <- cx - 0.01
  tw <- strwidth(lg, cex = cx, units = "user"); x0 <- 0.5 - totw(cx) / 2
  for (k in 1:4) { segments(x0, 0.04, x0 + sm, 0.04, col = lc[k], lwd = lw[k], lty = lt[k]); text(x0 + sm + gp, 0.04, lg[k], adj = c(0, 0.5), cex = cx); x0 <- x0 + sm + gp + tw[k] + eg }
  dev.off()
  # Gambar 4: skenario (lebar 3,15 inci = ukuran tampilan di naskah)
  png("hasil_R/fig4_scenarios.png", width = 3.15, height = 2.3, units = "in", res = 300, pointsize = 6.0)
  par(mai = c(0.38, 0.68, 0.03, 0.05), mgp = c(1.6, 0.4, 0), tcl = -0.25)
  tb <- colSums(SC[["base FALSE"]]); tr_ <- colSums(SC[["rwd FALSE"]]); tt <- colSums(SC[["ret FALSE"]]); yl <- range(0, tot_th, tb, tr_, tt); yl[2] <- yl[2] * 1.42
  plot(tahun, tot_th, type = "n", xlim = c(2016, 2030), ylim = yl, xlab = "", ylab = "", axes = FALSE)
  axis(1, seq(2016, 2030, 2), labels = FALSE, lwd = 0.6, col = "grey35"); mtext(seq(2016, 2030, 2), side = 1, at = seq(2016, 2030, 2), line = 0.5, cex = 0.9)
  axis(2, las = 1, cex.axis = 1.0, lwd = 0.6, col = "grey35"); box(lwd = 0.6, col = "grey35")
  mtext("Year", side = 1, line = 1.7, cex = 1.3); mtext("Total recorded deaths\n(four causes, all ages)", side = 2, line = 3.5, cex = 1.2)
  rect(2019.5, -1e6, 2024.5, 1e6, col = rgb(0.9, 0.6, 0.55, 0.25), border = NA); text(2021.3, yl[2] * 0.55, "2020-2024\nsurge", col = "#7b241c", cex = 1.0); grid(); abline(v = 2025.5, lty = 3, col = "grey55")
  lines(tahun, tot_th, type = "b", pch = 19, lwd = 1.3, cex = 0.75)
  lines(2025:2030, c(tot_th[10], tb), type = "b", pch = 18, lty = 1, lwd = 1.3, col = "#1f77b4", cex = 0.75); lines(2025:2030, c(tot_th[10], tr_), type = "b", pch = 17, lty = 2, lwd = 1.3, col = "#d62728", cex = 0.75)
  lines(2025:2030, c(tot_th[10], tt), type = "b", pch = 19, lty = 2, lwd = 1.3, col = "#2ca02c", cex = 0.75)
  legend("topleft", c("Actual", "Base (no drift)", "RWD (sensitivity)", "Return to pre-2020 (illustrative)"), col = c("black", "#1f77b4", "#d62728", "#2ca02c"), pch = c(19, 18, 17, 19), lty = c(1, 1, 2, 2), lwd = 1.3, bty = "n", cex = 0.95, y.intersp = 0.95); dev.off()
  pesan("Grafik disimpan di hasil_R/")
}
