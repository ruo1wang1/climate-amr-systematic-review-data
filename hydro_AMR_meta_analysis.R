script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "config.R"), local = TRUE)
args     <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- if (length(args) >= 1) args[1] else CONFIG$hydro_data_dir
OUT_DIR  <- if (length(args) >= 2) args[2] else CONFIG$hydro_results_dir
RHO_MAIN <- 0.5; RHO_SENS <- c(0, 0.3, 0.8); MIN_K <- 3; PHI_SENS <- c(0.5, 0.7)

need <- c("metafor", "dplyr", "readr", "openxlsx")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Missing R packages: ", paste(miss, collapse = ", "))
suppressPackageStartupMessages({ library(metafor); library(dplyr); library(readr); library(openxlsx) })
if (packageVersion("metafor") < "3.0") stop("metafor >= 3.0 is required (test = 'adhoc').")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT_DIR, "run_log.txt"), split = TRUE)
cat("Run time:", format(Sys.time()), "\nmetafor", as.character(packageVersion("metafor")), "\nData:", basename(DATA_DIR),
    "\nOutput:", basename(OUT_DIR), "\n\n")

rd <- function(f) read_csv(file.path(DATA_DIR, f), show_col_types = FALSE, col_types = cols(.default = col_character()))
cb  <- rd("analysis_data_hydro_clinical_beta.csv") %>% mutate(across(c(beta, CI_L, CI_U, sei, Round_Lo, Round_Hi), as.numeric))
env <- rd("analysis_data_hydro_environment_r.csv") %>% mutate(r = as.numeric(r), n = as.numeric(n))
stopifnot(!any(duplicated(cb$Result_ID)), !any(duplicated(env$Result_ID)), all(cb$sei > 0),
          all(abs(env$r) < 1), all(env$n > 3), all(env$Corr_Type %in% c("Pearson", "Spearman")))

# ---------------------------------------------------------------------------
# 1. Effect sizes
# ---------------------------------------------------------------------------
# var_type "main": Pearson 1/(n-3), Spearman (1 + r^2/2)/(n-3).
# var_type "pearsonised": Spearman converted with r_p = 2 sin(pi r_s / 6), variance 1/(n-3).
# phi: lag-1 autocorrelation assumed for both series; variance multiplied by (1 + phi^2)/(1 - phi^2).
zprep <- function(df, var_type = "main", phi = 0) {
  df %>% mutate(
    r_use = if (var_type == "pearsonised") ifelse(Corr_Type == "Spearman", 2 * sin(pi * r / 6), r) else r,
    yi    = atanh(r_use),
    vi    = if (var_type == "pearsonised") 1 / (n - 3) else ifelse(Corr_Type == "Spearman", (1 + r^2 / 2) / (n - 3), 1 / (n - 3)),
    vi    = vi * (1 + phi^2) / (1 - phi^2),
    sei   = sqrt(vi), Data_System = Study_ID)
}
bprep <- function(df) df %>% mutate(yi = beta)

# ---------------------------------------------------------------------------
# 2. Two-stage random-effects model
# ---------------------------------------------------------------------------
stage1 <- function(df, rho = RHO_MAIN, cluster = "Study_ID") {
  df %>% group_by(cl = .data[[cluster]]) %>% group_modify(function(g, ...) {
    m <- nrow(g); V <- rho * outer(g$sei, g$sei); diag(V) <- g$sei^2; a <- rep(1 / m, m)
    tibble(n_estimates = m, theta = sum(a * g$yi), se = sqrt(as.numeric(t(a) %*% V %*% a)))
  }) %>% ungroup() %>% rename(Cluster = cl)
}
pool <- function(s1, test = "adhoc", min_k = MIN_K) {
  k <- nrow(s1); if (k < min_k) return(list(fit = NULL, k = k))
  list(fit = rma.uni(yi = theta, sei = se, data = s1, method = "REML", test = test, slab = Cluster,
                     control = list(stepadj = 0.5, maxiter = 1000)), k = k)
}
out <- list(); s1_all <- list()
run <- function(name, set, df, scale, rho = RHO_MAIN, cluster = "Study_ID", test = "adhoc", note = "", min_k = MIN_K, role = "Sensitivity") {
  tf <- if (scale == "r") tanh else identity
  s1 <- stage1(df, rho, cluster); res <- pool(s1, test, min_k)
  base <- data.frame(Set = set, Analysis = name, Role = role, Scale = scale, k_studies = res$k, n_estimates = nrow(df),
                     n_studies = n_distinct(df$Study_ID), n_sources = n_distinct(df$Data_System),
                     studies = paste(sort(as.numeric(unique(df$Study_ID))), collapse = ","))
  if (is.null(res$fit)) {
    sm <- cbind(base, Estimate = NA, CI_L = NA, CI_U = NA, PI_L = NA, PI_U = NA, tau2 = NA, I2 = NA, Q = NA, Q_df = NA, Q_p = NA,
                stat = NA, stat_df = NA, p = NA, Note = paste("Not pooled: fewer than", MIN_K, "independent clusters.", note))
    w <- rep(NA_real_, nrow(s1))
  } else {
    f <- res$fit; pr <- predict(f)
    sm <- cbind(base, Estimate = tf(pr$pred), CI_L = tf(pr$ci.lb), CI_U = tf(pr$ci.ub), PI_L = tf(pr$pi.lb), PI_U = tf(pr$pi.ub),
                tau2 = f$tau2, I2 = f$I2, Q = f$QE, Q_df = f$k - f$p, Q_p = f$QEp, stat = f$zval,
                stat_df = if (test == "z") NA else f$k - f$p, p = f$pval,
                Note = paste0(if (res$k < 5) "Few studies: tau2, I2, Q and PI are imprecise. " else "", note))
    w <- as.numeric(weights(f))
  }
  out[[length(out) + 1]] <<- sm
  s1_all[[length(s1_all) + 1]] <<- s1 %>% mutate(Set = set, Analysis = name, Scale = scale, rho = rho, weight_pct = w,
    est = tf(theta), lo = tf(theta - qnorm(0.975) * se), hi = tf(theta + qnorm(0.975) * se))
  invisible(sm)
}
# one estimate per study: the estimate with the (lower) median value within each study
one_per_study <- function(df) df %>% group_by(Study_ID) %>% arrange(yi, .by_group = TRUE) %>% slice(ceiling(n() / 2)) %>% ungroup()

# ---------------------------------------------------------------------------
# 3. H1: clinical isolates, annual precipitation (beta, percentage points per 100 mm)
# ---------------------------------------------------------------------------
stopifnot(all(cb$Variable_Role %in% c("Determinant", "Covariate")))
H1d <- cb %>% filter(Set == "H1", grepl("MAIN", Flags), Variable_Role == "Determinant") %>% bprep()
run("H1 determinants only (not pooled)", "H1", H1d, "beta", min_k = Inf, role = "Display",
    note = "Primary rule: determinant coefficients only; two studies of one surveillance system.")
# Sensitivity analysis: pooling that adds covariate coefficients; the remaining H1 analyses vary this model
H1  <- cb %>% filter(Set == "H1", grepl("MAIN", Flags)) %>% bprep()
H1i <- cb %>% filter(Set == "H1") %>% bprep()
run("H1 including covariate coefficients", "H1", H1, "beta", role = "Sensitivity (reference)",
    note = "Adds coefficients of precipitation entered as a covariate (Variable_Role = Covariate).")
run("H1 Wald-type CI", "H1", H1, "beta", test = "z")
for (rh in RHO_SENS) run(paste0("H1 rho = ", rh), "H1", H1, "beta", rho = rh)
for (s in unique(H1$Study_ID)) run(paste0("H1 leave out study ", s), "H1", H1 %>% filter(Study_ID != s), "beta")
run("H1 one estimate per study", "H1", one_per_study(H1), "beta")
rb <- function(df, dir) {
  toward <- ifelse(df$Round_Lo <= 0 & df$Round_Hi >= 0, 0, ifelse(abs(df$Round_Lo) < abs(df$Round_Hi), df$Round_Lo, df$Round_Hi))
  away   <- ifelse(abs(df$Round_Lo) > abs(df$Round_Hi), df$Round_Lo, df$Round_Hi)
  b_new  <- ifelse(is.na(df$Round_Lo), df$yi, if (dir == "toward") toward else away)
  from_t <- grepl("SE = |B|/|t|", df$SE_Source, fixed = TRUE)          # SE derived from t: scales with the coefficient
  df %>% mutate(yi = b_new, sei = ifelse(from_t, abs(b_new) / 2.542, sei))
}
run("H1 rounding bounds toward the null", "H1", rb(H1, "toward"), "beta")
run("H1 rounding bounds away from the null", "H1", rb(H1, "away"), "beta")
run("H1 adding the estimate with a bounded SE", "H1", H1i, "beta")
run("H1 clustered by surveillance system", "H1", H1, "beta", cluster = "Data_System",
    note = "Two clusters: CARSS and the ResistanceMap network.")

# ---------------------------------------------------------------------------
# 4. E1 and E2: environmental water, correlations with ARG absolute abundance
# ---------------------------------------------------------------------------
E <- list(E1 = env %>% filter(Set == "E1", Flags == "MAIN"), E2 = env %>% filter(Set == "E2", Flags == "MAIN"))
for (S in names(E)) {
  M <- E[[S]]
  run(paste(S, "PRIMARY"), S, zprep(M), "r", role = "Primary")
  run(paste(S, "Wald-type CI"), S, zprep(M), "r", test = "z")
  for (rh in RHO_SENS) run(paste0(S, " rho = ", rh), S, zprep(M), "r", rho = rh)
  for (s in unique(M$Study_ID)) run(paste0(S, " leave out study ", s), S, zprep(M %>% filter(Study_ID != s)), "r")
  run(paste(S, "one estimate per study"), S, one_per_study(zprep(M)), "r")
  for (ph in PHI_SENS) run(paste0(S, " serial correlation phi = ", ph), S, zprep(M, phi = ph), "r")
  run(paste(S, "Spearman converted to Pearson"), S, zprep(M, "pearsonised"), "r")
  run(paste(S, "excluding aeration-tank mixed liquor"), S, zprep(M %>% filter(!grepl("Aeration", Matrix))), "r")
  run(paste(S, "adding approximate estimates"), S, zprep(env %>% filter(Set == S, Flags %in% c("MAIN", "SA_ADD"))), "r")
}
run("E1 longer antecedent rainfall window", "E1",
    zprep(bind_rows(E$E1 %>% filter(!Study_ID %in% c("25", "160")), env %>% filter(Set == "E1", Flags == "SA_WINDOW"))), "r")

# ---------------------------------------------------------------------------
# 5. Study composites shown without pooling (relative humidity, absolute scale)
# ---------------------------------------------------------------------------
run("H2 relative humidity, determinants only (not pooled)", "H2", cb %>% filter(Set == "H2", Variable_Role == "Determinant") %>% bprep(), "beta",
    min_k = Inf, role = "Display")

res <- bind_rows(out); s1t <- bind_rows(s1_all)
cat("\n==== Meta-analyses ====\n")
print(res %>% transmute(Analysis, k = k_studies, n = n_estimates, src = n_sources, Est = round(Estimate, 3),
                        CI = paste(round(CI_L, 3), round(CI_U, 3)), PI = paste(round(PI_L, 3), round(PI_U, 3)), I2 = round(I2, 1)), row.names = FALSE)

# ---------------------------------------------------------------------------
# 6. Output
# ---------------------------------------------------------------------------
est_out <- bind_rows(
  cb %>% transmute(Set, Result_ID, Study_ID, Exposure, Exposure_Unit, Outcome = Phenotype, Flags, Variable_Role, Effect_measure = "beta",
                   Estimate = beta, CI_L, CI_U, SE = sei, SE_Source, Data_Source),
  bind_rows(zprep(env %>% filter(Set == "E1")), zprep(env %>% filter(Set == "E2"))) %>%
    transmute(Set, Result_ID, Study_ID, Exposure, Outcome = Gene_EN, Matrix = Matrix_EN, Window, Flags, Effect_measure = Corr_Type,
              Estimate = r, n, Fisher_z = yi, Var_z = vi, CI_L = tanh(yi - qnorm(0.975) * sei), CI_U = tanh(yi + qnorm(0.975) * sei), Note))
wb <- createWorkbook()
for (sh in list(list("Results", res), list("Stage1_composites", s1t), list("Estimates", est_out))) {
  addWorksheet(wb, sh[[1]]); writeData(wb, sh[[1]], sh[[2]]); freezePane(wb, sh[[1]], firstRow = TRUE)
}
saveWorkbook(wb, file.path(OUT_DIR, "01_hydro_meta_results.xlsx"), overwrite = TRUE)
cat("\nSaved:", file.path(OUT_DIR, "01_hydro_meta_results.xlsx"), "\n")
sink()
