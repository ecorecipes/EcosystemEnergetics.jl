#!/usr/bin/env Rscript
# Independent R cross-validation script for EcosystemEnergetics.jl.
#
# Uses ONLY public APIs of:
#   - NetIndices (1.4.4.1): GenInd, UncInd, AscInd, PathInd, TrophInd
#   - deSolve (1.42): ode (LSODA, rtol = 1e-11, atol = 1e-13)
#   - jsonlite (2.0.0): write_json
#
# Licence boundary: NetIndices and deSolve are GPL; EcosystemEnergetics.jl is MIT.
# Zero R source code is copied or translated; only public numerical outputs are
# recorded into test/fixtures/validation/r_energetics_reference.json.

suppressPackageStartupMessages({
  library(NetIndices)
  library(deSolve)
  library(jsonlite)
})

# ------------------------------------------------------------------------------
# Helper: run NetIndices suite on a flow network (Flow[i, j] = flow FROM i TO j)
# ------------------------------------------------------------------------------
compute_netindices_suite <- function(F_mat, inputs, exports, respirations, names_vec,
                                     dead_names) {
  n <- length(names_vec)
  # NetIndices Tij convention: Tij[to, from] (rows = recipients, cols = donors).
  # Inflows is column 1; internal nodes are rows 1..n and cols 2..(n+1);
  # Export and Dissipation are rows (n+1) and (n+2).
  Tij <- matrix(0.0, nrow = n + 2, ncol = n + 1)
  rownames(Tij) <- c(names_vec, "Export", "Dissipation")
  colnames(Tij) <- c("Inflows", names_vec)
  Tij[1:n, 1] <- inputs
  Tij[1:n, 2:(n + 1)] <- t(F_mat)
  Tij[n + 1, 2:(n + 1)] <- exports
  Tij[n + 2, 2:(n + 1)] <- respirations

  gen <- GenInd(Tij = Tij, Import = "Inflows", Export = c("Export", "Dissipation"))
  unc <- UncInd(Tij = Tij, Import = "Inflows", Export = c("Export", "Dissipation"))
  asc <- AscInd(Tij = Tij, Import = "Inflows", Export = c("Export", "Dissipation"),
                Dissipation = "Dissipation")
  pth <- PathInd(Tij = Tij, Import = "Inflows", Export = c("Export", "Dissipation"))
  trp <- TrophInd(Tij = Tij, Import = "Inflows", Export = c("Export", "Dissipation"),
                  Dead = dead_names)

  list(
    names = names_vec,
    N = as.integer(gen$N),
    Tdot = as.numeric(gen$`T..`),
    TST = as.numeric(gen$TST),
    Lint = as.integer(gen$Lint),
    Ltot = as.integer(gen$Ltot),
    LD = as.numeric(gen$LD),
    C = as.numeric(gen$C),
    AMI = as.numeric(unc$AMI),
    ascendency_total = as.numeric(asc["Total", "Ascendency"]),
    overhead_total = as.numeric(asc["Total", "Overhead"]),
    capacity_total = as.numeric(asc["Total", "Capacity"]),
    ac_ratio_total = as.numeric(asc["Total", "ACratio"]),
    ascendency_internal = as.numeric(asc["Internal", "Ascendency"]),
    overhead_internal = as.numeric(asc["Internal", "Overhead"]),
    capacity_internal = as.numeric(asc["Internal", "Capacity"]),
    ascendency_import = as.numeric(asc["Import", "Ascendency"]),
    ascendency_export_plus_diss = as.numeric(asc["Export", "Ascendency"]),
    ascendency_dissipation = as.numeric(asc["Dissipation", "Ascendency"]),
    TSTC = as.numeric(pth$TSTC),
    TSTS = as.numeric(pth$TSTS),
    FCI = as.numeric(pth$FCI),
    FCIb = as.numeric(pth$FCIb),
    APL = as.numeric(pth$APL),
    TL = as.numeric(trp$TL),
    OI = as.numeric(trp$OI)
  )
}

# ------------------------------------------------------------------------------
# 1. Tilly (1968) / Ulanowicz (1986) Cone Spring ENA Benchmark (NetIndices data)
# ------------------------------------------------------------------------------
data(Conesprings)
cs_names <- c("Plants", "Detritus", "Bacteria", "Det.Feeders", "Carnivores")
cs_F <- t(Conesprings[1:5, 2:6])
cs_IN <- as.numeric(Conesprings[1:5, "Inflows"])
cs_EX <- as.numeric(Conesprings["Export", 2:6])
cs_R  <- as.numeric(Conesprings["Dissipation", 2:6])
cone_spring_ref <- compute_netindices_suite(cs_F, cs_IN, cs_EX, cs_R, cs_names, "Detritus")

# ------------------------------------------------------------------------------
# 2. Six-group Coastal Marine Food Web (Ecopath balanced flows -> NetIndices)
# ------------------------------------------------------------------------------
cm_names <- c("phytoplankton", "zooplankton", "forage_fish",
              "demersal_fish", "apex_predators", "detritus")
cm_B  <- c(12.0, 5.0, 6.0, 3.5, 0.6, 40.0)
cm_pb <- c(90.0, 25.0, 2.4, 0.85, 0.35, 0.0)
cm_qb <- c(0.0, 90.0, 10.0, 4.0, 2.0, 0.0)
cm_gs <- c(0.0, 0.2, 0.2, 0.2, 0.2, 0.0)
cm_DC <- matrix(c(
  0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
  0.88, 0.00, 0.00, 0.00, 0.00, 0.12,
  0.15, 0.77, 0.00, 0.00, 0.00, 0.08,
  0.00, 0.22, 0.58, 0.00, 0.00, 0.20,
  0.00, 0.00, 0.48, 0.52, 0.00, 0.00,
  0.00, 0.00, 0.00, 0.00, 0.00, 0.00
), nrow = 6, ncol = 6, byrow = TRUE)
cm_landings <- matrix(c(
  0.00, 0.00,
  0.00, 0.00,
  2.40, 0.10,
  0.05, 0.85,
  0.02, 0.04,
  0.00, 0.00
), nrow = 6, ncol = 2, byrow = TRUE)
cm_discards <- matrix(c(
  0.00, 0.00,
  0.00, 0.00,
  0.15, 0.05,
  0.02, 0.08,
  0.01, 0.01,
  0.00, 0.00
), nrow = 6, ncol = 2, byrow = TRUE)

cm_P <- cm_B * cm_pb
cm_Q <- cm_B * cm_qb
cm_Y_land <- rowSums(cm_landings)
cm_Y_disc <- rowSums(cm_discards)
cm_Y_tot  <- cm_Y_land + cm_Y_disc
cm_F <- matrix(0.0, 6, 6)
for (j in 2:5) {
  for (i in 1:6) {
    cm_F[i, j] <- cm_Q[j] * cm_DC[j, i]
  }
}
cm_EE <- numeric(6)
for (i in 1:5) {
  cm_EE[i] <- (sum(cm_F[i, 1:5]) + cm_Y_tot[i]) / cm_P[i]
}
cm_R <- numeric(6)
for (i in 2:5) {
  cm_R[i] <- cm_Q[i] * (1.0 - cm_gs[i]) - cm_P[i]
}
for (i in 1:5) {
  cm_F[i, 6] <- cm_P[i] * (1.0 - cm_EE[i]) + cm_gs[i] * cm_Q[i] + cm_Y_disc[i]
}
det_in <- sum(cm_F[1:5, 6])
det_cons <- sum(cm_F[6, 1:5])
cm_EE[6] <- det_cons / det_in
cm_IN <- c(cm_P[1], 0.0, 0.0, 0.0, 0.0, 0.0)
cm_EX <- cm_Y_land
cm_EX[6] <- det_in - det_cons

coastal_ena_ref <- compute_netindices_suite(cm_F, cm_IN, cm_EX, cm_R, cm_names, "detritus")

# Record the NetIndices::TrophInd self-loop/cannibalism behaviour (20% cannibalism -> TL = 1.8
# vs exact Levine (1980) solution (I - P) TL = 1 -> TL = 2.25) for validation/README.md.
cann_Tij <- matrix(c(10, 0, 0, 0,
                     0, 8, 0, 2,
                     0, 2, 0, 8), nrow = 4, ncol = 3, byrow = FALSE)
rownames(cann_Tij) <- c("P", "Z", "Exp", "Diss")
colnames(cann_Tij) <- c("In", "P", "Z")
cann_trp <- TrophInd(Tij = cann_Tij, Import = "In", Export = c("Exp", "Diss"))
cannibalism_check <- list(
  netindices_TL = as.numeric(cann_trp$TL),
  exact_levine_TL = c(1.0, 2.25)
)

# ------------------------------------------------------------------------------
# 3. deSolve ODE Benchmarks (LSODA, rtol = 1e-11, atol = 1e-13)
# ------------------------------------------------------------------------------

# 3a. Closed NPZD Model
npzd_ode <- function(t, u, p) {
  N <- u[1]; P <- u[2]; Z <- u[3]; D <- u[4]
  uptake  <- p$v_max * (N / (p$k_n + N)) * P
  grazing <- p$g_max * (P / (p$k_p + P)) * Z
  zmort   <- p$m_z * Z + p$m_z_quad * Z * Z
  dN <- p$I - uptake + p$e_z * Z + p$remin * D
  dP <- uptake - grazing - p$m_p * P
  dZ <- p$beta * grazing - p$e_z * Z - zmort
  dD <- (1.0 - p$beta) * grazing + p$m_p * P + zmort - (p$remin + p$L_D) * D
  list(c(dN, dP, dZ, dD))
}
npzd_p <- list(v_max = 1.5, k_n = 0.5, g_max = 1.0, k_p = 0.5, beta = 0.7,
               m_p = 0.1, e_z = 0.15, m_z = 0.1, m_z_quad = 0.05, remin = 0.2,
               I = 0.0, L_D = 0.0)
npzd_t <- c(0.0, 5.0, 15.0, 40.0, 100.0)
npzd_sol <- ode(y = c(2.0, 0.5, 0.3, 0.2), times = npzd_t, func = npzd_ode,
                parms = npzd_p, method = "lsoda", rtol = 1e-11, atol = 1e-13)

# 3b. Loladze, Kuang & Elser (2000) Stoichiometric Producer-Grazer ODE
lke_ode <- function(t, u, p) {
  x <- max(u[1], 1e-12); y <- u[2]
  p_avail <- max(p$P_total - p$theta * y, 1e-12)
  k_eff <- min(p$K, p_avail / p$q)
  fx <- p$c * x / (p$a + x)
  eff <- p$e_hat * min(1.0, p_avail / (p$theta * x))
  dx <- p$b * u[1] * (1.0 - u[1] / k_eff) - fx * y
  dy <- eff * fx * y - p$d * y
  list(c(dx, dy))
}
lke_times <- c(0.0, 10.0, 30.0, 80.0, 150.0, 300.0)
lke_results <- list()
for (Kv in c(0.4, 0.6, 1.25, 2.0)) {
  lp <- list(b = 1.2, K = Kv, P_total = 0.025, q = 0.0038, theta = 0.03,
             c = 0.8, a = 0.25, e_hat = 0.8, d = 0.25)
  sol <- ode(y = c(0.2, 0.1), times = lke_times, func = lke_ode, parms = lp,
             method = "lsoda", rtol = 1e-11, atol = 1e-13)
  lke_results[[sprintf("K_%.2f", Kv)]] <- list(
    K = Kv,
    times = as.numeric(sol[, 1]),
    x = as.numeric(sol[, 2]),
    y = as.numeric(sol[, 3])
  )
}

# 3c. Standard DEB (Kooijman 2010)
deb_ode <- function(t, u, p) {
  E <- u[1]; L <- max(u[2], 1e-12); EH <- u[3]; ER <- u[4]
  L2 <- L * L; L3 <- L2 * L
  p_A <- if (EH >= p$E_Hb) p$f * p$p_Am * L2 else 0.0
  p_C <- E * (p$E_G * p$v * L2 + p$p_M * L3) / (p$E_G * L3 + p$kappa * E)
  p_S <- p$p_M * L3
  p_G <- max(0.0, p$kappa * p_C - p_S)
  EH_eff <- min(EH, p$E_Hp)
  p_J <- p$k_J * EH_eff
  p_R <- max(0.0, (1.0 - p$kappa) * p_C - p_J)
  dE <- p_A - p_C
  dL <- p_G / (3.0 * p$E_G * L2)
  dEH <- if (EH < p$E_Hp) p_R else 0.0
  dER <- if (EH < p$E_Hp) 0.0 else p_R
  list(c(dE, dL, dEH, dER))
}
deb_times <- c(0.0, 20.0, 60.0, 120.0, 250.0)
deb_f1_p <- list(p_Am = 22.5, v = 0.02, kappa = 0.8, p_M = 18.0, E_G = 2800.0,
                 k_J = 0.002, E_Hb = 0.275, E_Hp = 50.0, f = 1.0)
E_m <- deb_f1_p$p_Am / deb_f1_p$v
L_m <- deb_f1_p$kappa * deb_f1_p$p_Am / deb_f1_p$p_M
L0 <- 0.1 * L_m
deb_f1_sol <- ode(y = c(1.0 * E_m * L0^3, L0, 0.275, 0.0), times = deb_times,
                  func = deb_ode, parms = deb_f1_p, method = "lsoda",
                  rtol = 1e-11, atol = 1e-13)
deb_f06_p <- deb_f1_p; deb_f06_p$f <- 0.6
deb_f06_sol <- ode(y = c(0.6 * E_m * L0^3, L0, 0.275, 0.0), times = deb_times,
                   func = deb_ode, parms = deb_f06_p, method = "lsoda",
                   rtol = 1e-11, atol = 1e-13)

# 3d. GUTS-RED-SD & GUTS-RED-IT (constant & pulsed exposure)
guts_sd_ode <- function(t, u, p) {
  cw <- p$conc_fn(t)
  dDw <- p$kd * (cw - u[1])
  dH <- p$hb + p$bw * max(0.0, u[1] - p$zw)
  list(c(dDw, dH))
}
guts_times <- c(0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0)
guts_sd_const_sol <- ode(
  y = c(0.0, 0.0), times = guts_times, func = guts_sd_ode,
  parms = list(kd = 0.5, hb = 0.01, bw = 0.4, zw = 1.0, conc_fn = function(t) 3.0),
  method = "lsoda", rtol = 1e-11, atol = 1e-13
)
# Smooth-ish / exact pulsed exposure evaluated on fine grid for IT max tracking
pulse_fn <- function(t) if ((t >= 0.0 && t <= 2.0) || (t >= 5.0 && t <= 7.0)) 4.0 else 0.0
guts_fine_t <- seq(0.0, 10.0, by = 0.01)
guts_sd_pulse_sol <- ode(
  y = c(0.0, 0.0), times = guts_fine_t, func = guts_sd_ode,
  parms = list(kd = 0.5, hb = 0.01, bw = 0.4, zw = 1.0, conc_fn = pulse_fn),
  method = "rk4"
)
idx_sample <- match(guts_times, round(guts_fine_t, 6))
guts_it_mw <- 2.0; guts_it_beta <- 3.0; guts_it_hb <- 0.01
dw_pulse <- guts_sd_pulse_sol[, 2]
max_dw_pulse <- cummax(dw_pulse)
surv_it_pulse <- exp(-guts_it_hb * guts_fine_t) /
  (1.0 + (max_dw_pulse / guts_it_mw)^guts_it_beta)

# 3e. Ecosim Foraging-Arena ODE on the 6-group Coastal Marine Food Web
M0_vec <- c(cm_pb[1:5] * (1.0 - cm_EE[1:5]), 0.0)
F_mat_fish <- (cm_landings + cm_discards) / cm_B
disc_rate <- cm_discards / cm_B
det_exp_rate <- cm_EX[6] / cm_B[6]
GE_vec <- c(0.0, cm_P[2:5] / cm_Q[2:5], 0.0)

ecosim_ode <- function(t, B, p) {
  B_pos <- pmax(B, 0.0)
  Q_tot <- numeric(6)
  pred_loss <- numeric(6)
  v <- p$v
  for (j in 2:5) {
    rj <- B_pos[j] / cm_B[j]
    q_sum <- 0.0
    for (i in 1:6) {
      q0 <- cm_F[i, j]
      if (q0 > 0.0) {
        ri <- B_pos[i] / cm_B[i]
        qij <- q0 * v * ri * rj / ((v - 1.0) + rj)
        q_sum <- q_sum + qij
        pred_loss[i] <- pred_loss[i] + qij
      }
    }
    Q_tot[j] <- q_sum
  }
  dB <- numeric(6)
  # Producer 1
  r1 <- B_pos[1] / cm_B[1]
  rmax <- 2.0
  prod1 <- rmax * cm_pb[1] * B_pos[1] / (1.0 + (rmax - 1.0) * r1)
  dB[1] <- prod1 - pred_loss[1] - M0_vec[1] * B_pos[1]
  # Consumers 2..5
  for (i in 2:5) {
    Ft <- sum(p$fe * F_mat_fish[i, ])
    dB[i] <- GE_vec[i] * Q_tot[i] - pred_loss[i] - (M0_vec[i] + Ft) * B_pos[i]
  }
  # Detritus 6
  in_d <- sum(M0_vec[1:5] * B_pos[1:5] + cm_gs[1:5] * Q_tot[1:5]) +
    sum(sweep(disc_rate, 2, p$fe, "*") * B_pos)
  out_d <- pred_loss[6] + det_exp_rate * B_pos[6]
  dB[6] <- in_d - out_d
  list(dB)
}

ecosim_times <- c(0.0, 2.0, 5.0, 10.0, 20.0, 30.0)
ecosim_v12 <- ode(y = cm_B, times = ecosim_times, func = ecosim_ode,
                  parms = list(v = 1.2, fe = c(2.0, 1.5)),
                  method = "lsoda", rtol = 1e-11, atol = 1e-13)
ecosim_v10 <- ode(y = cm_B, times = ecosim_times, func = ecosim_ode,
                  parms = list(v = 10.0, fe = c(2.0, 1.5)),
                  method = "lsoda", rtol = 1e-11, atol = 1e-13)

# ------------------------------------------------------------------------------
# Write JSON fixture with provenance
# ------------------------------------------------------------------------------
out <- list(
  provenance = list(
    r_version = R.version.string,
    NetIndices_version = as.character(packageVersion("NetIndices")),
    deSolve_version = as.character(packageVersion("deSolve")),
    jsonlite_version = as.character(packageVersion("jsonlite")),
    script = "validation/energetics_reference.R"
  ),
  cone_spring_ena = cone_spring_ref,
  coastal_marine_ena = coastal_ena_ref,
  cannibalism_trophind_check = cannibalism_check,
  npzd_closed = list(
    times = as.numeric(npzd_sol[, 1]),
    N = as.numeric(npzd_sol[, 2]),
    P = as.numeric(npzd_sol[, 3]),
    Z = as.numeric(npzd_sol[, 4]),
    D = as.numeric(npzd_sol[, 5])
  ),
  loladze_2000 = lke_results,
  standard_deb = list(
    f_1_0 = list(
      times = as.numeric(deb_f1_sol[, 1]),
      E = as.numeric(deb_f1_sol[, 2]),
      L = as.numeric(deb_f1_sol[, 3]),
      E_H = as.numeric(deb_f1_sol[, 4]),
      E_R = as.numeric(deb_f1_sol[, 5])
    ),
    f_0_6 = list(
      times = as.numeric(deb_f06_sol[, 1]),
      E = as.numeric(deb_f06_sol[, 2]),
      L = as.numeric(deb_f06_sol[, 3]),
      E_H = as.numeric(deb_f06_sol[, 4]),
      E_R = as.numeric(deb_f06_sol[, 5])
    )
  ),
  guts_red = list(
    sd_constant = list(
      times = as.numeric(guts_sd_const_sol[, 1]),
      damage = as.numeric(guts_sd_const_sol[, 2]),
      hazard = as.numeric(guts_sd_const_sol[, 3]),
      survival = as.numeric(exp(-guts_sd_const_sol[, 3]))
    ),
    sd_pulse = list(
      times = guts_times,
      damage = as.numeric(guts_sd_pulse_sol[idx_sample, 2]),
      survival = as.numeric(exp(-guts_sd_pulse_sol[idx_sample, 3]))
    ),
    it_pulse = list(
      times = guts_times,
      max_damage = as.numeric(max_dw_pulse[idx_sample]),
      survival = as.numeric(surv_it_pulse[idx_sample])
    )
  ),
  ecosim = list(
    times = ecosim_times,
    v_1_2 = unname(lapply(seq_len(nrow(ecosim_v12)), function(r) as.numeric(ecosim_v12[r, 2:7]))),
    v_10_0 = unname(lapply(seq_len(nrow(ecosim_v10)), function(r) as.numeric(ecosim_v10[r, 2:7])))
  )
)

dir.create("test/fixtures/validation", recursive = TRUE, showWarnings = FALSE)
write_json(out, "test/fixtures/validation/r_energetics_reference.json",
           auto_unbox = TRUE, digits = 14, pretty = TRUE)
cat("Wrote test/fixtures/validation/r_energetics_reference.json successfully.\n")
