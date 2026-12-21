#!/usr/bin/env Rscript
# 03b_Reform_INLA_SpatialPlus_Worker.R
# Unified R-INLA Spatiotemporal Reform Engine (num.threads="1:1", safe=TRUE)
# Runs on clean rebuilt 공용공변량_v2.csv + verified outcome panel for each rejected paper.
# Models:
#   M0: Null BYM2 + RW1 + iid_year (baseline phi, spatial variance, WAIC)
#   M1: Main Adjusted BYM2 + RW1 + iid_year (clean VIF<=10 covariates, PCV spatial variance explained, district RR & exceedance)
#   M2: Knorr-Held Space-Time Interaction (BYM2 + RW1 + region-year iid / Type I-II stability)
#   M3: Spatial+ Deconfounded Model (Dupont et al. 2022: residualize covariates against top spatial graph eigenvectors)
#   M4: Within-Between (Mundlak/REWB) Hybrid BYM2 Model (between-district vs within-district separation)
#   M5: Negative-Control Exposure Falsification (fires_per10000 + hit_and_run_rate) + Pre/Post-COVID + Census-Year sensitivity
# Supports both Count (nbinomial with offset log(E)) and KCHS Fay-Herriot (gaussian logit(SR) with known sampling precision 1/v_logit).

suppressPackageStartupMessages({
  library(INLA)
  library(jsonlite)
})

inla.setOption(num.threads = "1:1")
inla.setOption(safe = TRUE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript 03b_Reform_INLA_SpatialPlus_Worker.R <panel_csv> <graph_file> <config_json> <out_dir>")
}
panel_csv   <- args[1]
graph_file  <- args[2]
config_json <- args[3]
out_dir     <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- fromJSON(config_json)
df  <- read.csv(panel_csv, stringsAsFactors = FALSE)
mode_type <- cfg$mode  # "COUNT" or "FH_LOGIT"
covs <- cfg$covariates
nc_covs <- cfg$negative_controls

# Ensure integer region_id (1..229 matching graph) and year_id (1..T)
df$region_id  <- as.integer(df$region_id)
df$year_id    <- as.integer(df$year_id)
df$year_id2   <- df$year_id
df$st_id      <- as.integer(seq_len(nrow(df)))
if (mode_type == "COUNT") {
  stopifnot(all(is.finite(df$E_offset) & df$E_offset > 0))
  df$log_E <- log(df$E_offset)
}

# Helper: E-value (VanderWeele & Ding 2017, Ann Intern Med)
calc_evalue <- function(rr) {
  if (is.na(rr) || rr <= 0) return(NA_real_)
  r <- ifelse(rr < 1, 1 / rr, rr)
  r + sqrt(r * (r - 1))
}

# Helper: extract fixed effects table
extract_fe <- function(fit, model_name) {
  if (is.null(fit) || is.null(fit$summary.fixed)) return(data.frame())
  fe <- fit$summary.fixed
  out <- data.frame(
    model = model_name,
    term = rownames(fe),
    beta = fe[, "mean"],
    sd = fe[, "sd"],
    lcl = fe[, "0.025quant"],
    ucl = fe[, "0.975quant"],
    rr = exp(fe[, "mean"]),
    rr_lcl = exp(fe[, "0.025quant"]),
    rr_ucl = exp(fe[, "0.975quant"]),
    credible = (fe[, "0.025quant"] > 0) | (fe[, "0.975quant"] < 0),
    stringsAsFactors = FALSE
  )
  out$evalue_pt <- sapply(out$rr, calc_evalue)
  out$evalue_ci <- mapply(function(l, u, cr) {
    if (!cr) return(1.0)
    b <- ifelse(l > 1, l, u)
    calc_evalue(b)
  }, out$rr_lcl, out$rr_ucl, out$credible)
  out
}

# Build graph Laplacian eigenvectors for Spatial+ (Dupont et al. 2022)
g_obj <- inla.read.graph(graph_file)
N_reg <- g_obj$n
A <- matrix(0, N_reg, N_reg)
for (i in seq_len(N_reg)) {
  if (g_obj$nnbs[i] > 0) {
    A[i, g_obj$nbs[[i]]] <- 1
  }
}
D_mat <- diag(rowSums(A))
L_mat <- D_mat - A
eig <- eigen(L_mat, symmetric = TRUE)
# Smallest eigenvalues (excluding constant null eigenvector) represent smoothest spatial modes
# Take top K=25 smoothest non-constant spatial eigenvectors (~11% of 229 districts)
K_sp <- min(25L, N_reg - 2L)
smooth_idx <- rev(seq_len(N_reg - 1L))[seq_len(K_sp)]
V_smooth <- eig$vectors[, smooth_idx, drop = FALSE]

# Create Spatial+ residualized covariates (orthogonally projected out of smooth spatial subspace)
for (cv in covs) {
  if (!(cv %in% names(df))) next
  sp_col <- paste0("splus_", cv)
  # Residualize region-year covariate against smooth spatial basis within each year
  vals <- df[[cv]]
  res_vals <- vals
  for (yr in unique(df$year_id)) {
    idx <- which(df$year_id == yr & !is.na(vals))
    if (length(idx) > K_sp + 5) {
      X_sp <- cbind(1, V_smooth[df$region_id[idx], , drop = FALSE])
      y_v <- vals[idx]
      b_hat <- qr.solve(X_sp, y_v)
      r_v <- as.numeric(y_v - X_sp %*% b_hat)
      # Preserve scale (standardize to unit SD of original if sd>0)
      s_orig <- sd(y_v, na.rm = TRUE)
      s_res  <- sd(r_v, na.rm = TRUE)
      if (!is.na(s_res) && s_res > 1e-8 && !is.na(s_orig)) {
        res_vals[idx] <- r_v / s_res  # standardized residual (per 1 SD of non-spatial variation)
      }
    }
  }
  df[[sp_col]] <- res_vals
}

# Create Within-Between (Mundlak) decomposition for each covariate
wb_terms <- c()
for (cv in covs) {
  if (!(cv %in% names(df))) next
  b_col <- paste0("btw_", cv)
  w_col <- paste0("wth_", cv)
  reg_means <- ave(df[[cv]], df$region_id, FUN = function(x) mean(x, na.rm = TRUE))
  btw_v <- reg_means
  wth_v <- df[[cv]] - reg_means
  # Keep original SD scale (1 SD of total x) so between & within coefficients are directly comparable!
  df[[b_col]] <- btw_v
  df[[w_col]] <- wth_v
  if (sd(btw_v, na.rm = TRUE) > 0.05) wb_terms <- c(wb_terms, b_col)
  if (sd(wth_v, na.rm = TRUE) > 0.05) wb_terms <- c(wb_terms, w_col)
}

# Priors (PC priors per Simpson et al. 2017; tighter 0.5 scale for logit Fay-Herriot per Playbook 81fh)
pc_u <- ifelse(mode_type == "FH_LOGIT", 0.5, 1.0)
bym2_prior <- list(
  prec = list(prior = "pc.prec", param = c(pc_u, 0.01)),
  phi  = list(prior = "pc", param = c(0.5, 0.5))
)
rw1_prior <- list(prec = list(prior = "pc.prec", param = c(pc_u, 0.01)))
iid_prior <- list(prec = list(prior = "pc.prec", param = c(pc_u, 0.01)))

fit_inla_model <- function(formula_obj, data_df, mode_t) {
  tryCatch({
    if (mode_t == "COUNT") {
      # CRITICAL: offset(log_E) is embedded directly in formula_obj (never E = data_df$col which fails INLA NSE!)
      fit <- inla(
        formula_obj,
        family = "nbinomial",
        data = data_df,
        control.compute = list(dic = TRUE, waic = TRUE, cpo = FALSE, config = FALSE),
        control.predictor = list(compute = TRUE),
        control.inla = list(strategy = "simplified.laplace", int.strategy = "eb"),
        verbose = FALSE
      )
      # HARD GATE ASSERT: exp(Intercept) MUST be near 1.0 (proves offset(log_E) was genuinely applied!)
      ic_rr <- exp(fit$summary.fixed[1, "mean"])
      if (!is.finite(ic_rr) || ic_rr > 2.5 || ic_rr < 0.25) {
        stop(sprintf("OFFSET GATE FAILED: exp(Intercept)=%.4f (expected ~1.0)!", ic_rr))
      }
      fit
    } else {
      # Exact Spatiotemporal Fay-Herriot Gaussian on logit(SR) with fixed known sampling precision 1/v_logit
      # CRITICAL: pass unqualified column name `scale = fh_prec` so INLA evaluates it inside `data_df`!
      inla(
        formula_obj,
        family = "gaussian",
        data = data_df,
        scale = fh_prec,
        control.family = list(hyper = list(prec = list(initial = 0, fixed = TRUE))),
        control.fixed = list(mean = 0, prec = 4, mean.intercept = 0, prec.intercept = 0.001),
        control.compute = list(dic = TRUE, waic = TRUE, cpo = FALSE, config = FALSE),
        control.predictor = list(compute = TRUE),
        control.inla = list(strategy = "simplified.laplace", int.strategy = "eb"),
        verbose = FALSE
      )
    }
  }, error = function(e) {
    message("[INLA ERROR] ", conditionMessage(e))
    NULL
  })
}

# Formula strings (embed offset(log_E) directly for COUNT models!)
off_str <- ifelse(mode_type == "COUNT", " + offset(log_E)", "")
base_re_core <- paste0(
  "f(region_id, model='bym2', graph='", graph_file, "', scale.model=TRUE, constr=TRUE, hyper=bym2_prior) + ",
  "f(year_id, model='rw1', scale.model=TRUE, hyper=rw1_prior) + ",
  "f(year_id2, model='iid', hyper=iid_prior)",
  off_str
)
if (mode_type == "FH_LOGIT") {
  base_re <- paste0(base_re_core, " + f(st_id, model='iid', hyper=iid_prior)")
  df$year_sc <- as.numeric(scale(df$year_id))
  df$region_id_slope <- df$region_id
  kh_re <- paste0(base_re, " + f(region_id_slope, year_sc, model='iid', hyper=iid_prior)")
} else {
  base_re <- base_re_core
  kh_re <- paste0(base_re, " + f(st_id, model='iid', hyper=iid_prior)")
}

f_m0 <- as.formula(paste("y_resp ~ 1 +", base_re))
f_m1 <- as.formula(paste("y_resp ~ 1 +", paste(covs, collapse = " + "), "+", base_re))
f_m2 <- as.formula(paste("y_resp ~ 1 +", paste(covs, collapse = " + "), "+", kh_re))
splus_covs <- paste0("splus_", covs)
f_m3 <- as.formula(paste("y_resp ~ 1 +", paste(splus_covs, collapse = " + "), "+", base_re))
f_m4 <- as.formula(paste("y_resp ~ 1 +", paste(wb_terms, collapse = " + "), "+", base_re))

# Negative control model (M1 + negative controls)
valid_nc <- nc_covs[nc_covs %in% names(df)]
f_m5_nc <- if (length(valid_nc) > 0) {
  as.formula(paste("y_resp ~ 1 +", paste(c(covs, valid_nc), collapse = " + "), "+", base_re))
} else NULL

cat(sprintf("[%s] Fitting M0 (Null BYM2)...\n", cfg$tag))
m0 <- fit_inla_model(f_m0, df, mode_type)

cat(sprintf("[%s] Fitting M1 (Main Adjusted BYM2)...\n", cfg$tag))
m1 <- fit_inla_model(f_m1, df, mode_type)

cat(sprintf("[%s] Fitting M2 (Knorr-Held Space-Time Interaction)...\n", cfg$tag))
m2 <- fit_inla_model(f_m2, df, mode_type)

cat(sprintf("[%s] Fitting M3 (Spatial+ Deconfounded)...\n", cfg$tag))
m3 <- fit_inla_model(f_m3, df, mode_type)

cat(sprintf("[%s] Fitting M4 (Within-Between Mundlak Hybrid BYM2)...\n", cfg$tag))
m4 <- fit_inla_model(f_m4, df, mode_type)

m5_nc <- NULL
if (!is.null(f_m5_nc)) {
  cat(sprintf("[%s] Fitting M5 (Negative-Control Falsification)...\n", cfg$tag))
  m5_nc <- fit_inla_model(f_m5_nc, df, mode_type)
}

# Pre-COVID (<=2019) vs Post-COVID (>=2020) sensitivity if span covers both
m6_pre <- NULL; m6_post <- NULL; m6_census <- NULL
yrs_uniq <- sort(unique(df$year))
if (min(yrs_uniq) <= 2018 && max(yrs_uniq) >= 2021) {
  df_pre <- df[df$year <= 2019, ]
  df_pre$year_id <- as.integer(factor(df_pre$year))
  df_pre$year_id2 <- df_pre$year_id
  m6_pre <- fit_inla_model(f_m1, df_pre, mode_type)
  
  df_post <- df[df$year >= 2020, ]
  df_post$year_id <- as.integer(factor(df_post$year))
  df_post$year_id2 <- df_post$year_id
  if (length(unique(df_post$year)) >= 3) {
    m6_post <- fit_inla_model(f_m1, df_post, mode_type)
  }
}

# Census-year sensitivity (2015 & 2020 only — eliminates education linear interpolation!)
if (all(c(2015, 2020) %in% yrs_uniq)) {
  df_cen <- df[df$year %in% c(2015, 2020), ]
  df_cen$year_id <- as.integer(factor(df_cen$year))
  f_cen <- as.formula(paste0(
    "y_resp ~ 1 + factor(year_id) + ", paste(covs, collapse = " + "),
    " + f(region_id, model='bym2', graph='", graph_file, "', scale.model=TRUE, constr=TRUE, hyper=bym2_prior)",
    off_str,
    ifelse(mode_type == "FH_LOGIT", " + f(st_id, model='iid', hyper=iid_prior)", "")
  ))
  m6_census <- fit_inla_model(f_cen, df_cen, mode_type)
}

# Collect all fixed effects
fe_all <- do.call(rbind, Filter(function(x) nrow(x) > 0, list(
  extract_fe(m1, "M1_Main_BYM2"),
  extract_fe(m2, "M2_KnorrHeld_ST"),
  extract_fe(m3, "M3_SpatialPlus"),
  extract_fe(m4, "M4_WithinBetween_Mundlak"),
  extract_fe(m5_nc, "M5_NegativeControl"),
  extract_fe(m6_pre, "M6a_PreCOVID_2011_2019"),
  extract_fe(m6_post, "M6b_PostCOVID_2020_2024"),
  extract_fe(m6_census, "M6c_CensusYears_2015_2020")
)))
write.csv(fe_all, file.path(out_dir, "INLA_AllModels_FixedEffects.csv"), row.names = FALSE)

# Extract spatial variance & PCV (Proportional Change in Spatial Variance, M0 -> M1)
get_sp_stats <- function(fit) {
  if (is.null(fit) || is.null(fit$summary.hyperpar)) return(list(waic=NA, dic=NA, prec=NA, var=NA, phi=NA, phi_lcl=NA, phi_ucl=NA))
  hp <- fit$summary.hyperpar
  p_row <- grep("Precision for region_id", rownames(hp))
  phi_row <- grep("Phi for region_id", rownames(hp))
  prec_m <- if (length(p_row) > 0) hp[p_row[1], "mean"] else NA_real_
  # Also compute empirical variance of posterior spatial random effect (first N_reg rows of BYM2)
  re_tot <- fit$summary.random$region_id$mean[seq_len(N_reg)]
  emp_var <- var(re_tot, na.rm = TRUE)
  list(
    waic = fit$waic$waic,
    dic  = fit$dic$dic,
    prec = prec_m,
    var_hyper = ifelse(!is.na(prec_m) && prec_m > 0, 1 / prec_m, NA_real_),
    var_emp   = emp_var,
    phi  = if (length(phi_row) > 0) hp[phi_row[1], "mean"] else NA_real_,
    phi_lcl = if (length(phi_row) > 0) hp[phi_row[1], "0.025quant"] else NA_real_,
    phi_ucl = if (length(phi_row) > 0) hp[phi_row[1], "0.975quant"] else NA_real_
  )
}

s0 <- get_sp_stats(m0)
s1 <- get_sp_stats(m1)
s2 <- get_sp_stats(m2)
s3 <- get_sp_stats(m3)
s4 <- get_sp_stats(m4)

pcv_emp   <- if (!is.na(s0$var_emp) && s0$var_emp > 0 && !is.na(s1$var_emp)) 100 * (1 - s1$var_emp / s0$var_emp) else NA_real_
pcv_hyper <- if (!is.na(s0$var_hyper) && s0$var_hyper > 0 && !is.na(s1$var_hyper)) 100 * (1 - s1$var_hyper / s0$var_hyper) else NA_real_

# Extract district-level posterior spatial RR and exceedance probability P(RR > 1) from M0 & M1
dist_rr <- data.frame(region_id = seq_len(N_reg))
if (!is.null(m0) && !is.null(m0$marginals.random$region_id)) {
  re0 <- m0$summary.random$region_id[seq_len(N_reg), ]
  dist_rr$null_logRR <- re0$mean
  dist_rr$null_RR <- exp(re0$mean)
  dist_rr$null_RR_lcl <- exp(re0$`0.025quant`)
  dist_rr$null_RR_ucl <- exp(re0$`0.975quant`)
  dist_rr$null_exc_prob <- sapply(seq_len(N_reg), function(i) {
    1 - inla.pmarginal(0, m0$marginals.random$region_id[[i]])
  })
}
if (!is.null(m1) && !is.null(m1$marginals.random$region_id)) {
  re1 <- m1$summary.random$region_id[seq_len(N_reg), ]
  dist_rr$adj_logRR <- re1$mean
  dist_rr$adj_RR <- exp(re1$mean)
  dist_rr$adj_RR_lcl <- exp(re1$`0.025quant`)
  dist_rr$adj_RR_ucl <- exp(re1$`0.975quant`)
  dist_rr$adj_exc_prob <- sapply(seq_len(N_reg), function(i) {
    1 - inla.pmarginal(0, m1$marginals.random$region_id[[i]])
  })
}
write.csv(dist_rr, file.path(out_dir, "INLA_District_SpatialRR.csv"), row.names = FALSE)

# Write model summary JSON
summary_out <- list(
  tag = cfg$tag,
  ho = cfg$ho,
  mode = mode_type,
  n_obs = nrow(df),
  n_regions = length(unique(df$region_id)),
  n_years = length(unique(df$year)),
  year_min = min(df$year),
  year_max = max(df$year),
  inla_threads = inla.getOption("num.threads"),
  M0 = s0,
  M1 = s1,
  M2 = s2,
  M3 = s3,
  M4 = s4,
  PCV_empirical_pct = round(pcv_emp, 2),
  PCV_hyper_pct = round(pcv_hyper, 2),
  dWAIC_M1_vs_M0 = if (!is.na(s1$waic) && !is.na(s0$waic)) round(s1$waic - s0$waic, 2) else NA,
  dWAIC_M2_vs_M1 = if (!is.na(s2$waic) && !is.na(s1$waic)) round(s2$waic - s1$waic, 2) else NA,
  n_hotspots_null_p95 = if ("null_exc_prob" %in% names(dist_rr)) sum(dist_rr$null_exc_prob >= 0.95, na.rm = TRUE) else NA,
  n_coldspots_null_p05 = if ("null_exc_prob" %in% names(dist_rr)) sum(dist_rr$null_exc_prob <= 0.05, na.rm = TRUE) else NA,
  n_hotspots_adj_p95 = if ("adj_exc_prob" %in% names(dist_rr)) sum(dist_rr$adj_exc_prob >= 0.95, na.rm = TRUE) else NA,
  n_coldspots_adj_p05 = if ("adj_exc_prob" %in% names(dist_rr)) sum(dist_rr$adj_exc_prob <= 0.05, na.rm = TRUE) else NA
)
write_json(summary_out, file.path(out_dir, "INLA_Model_Summary.json"), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("[%s] DONE! PCV=%.1f%%, M0_phi=%.3f, M1_phi=%.3f, WAIC(M0=%.1f, M1=%.1f, M2=%.1f)\n",
            cfg$tag, ifelse(is.na(pcv_emp), -999, pcv_emp),
            ifelse(is.na(s0$phi), -1, s0$phi), ifelse(is.na(s1$phi), -1, s1$phi),
            ifelse(is.na(s0$waic), -1, s0$waic), ifelse(is.na(s1$waic), -1, s1$waic),
            ifelse(is.na(s2$waic), -1, s2$waic)))
