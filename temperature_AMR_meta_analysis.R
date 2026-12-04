script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "config.R"), local = TRUE)
args        <- commandArgs(trailingOnly = TRUE)
DATA_FILE   <- if (length(args) >= 1) args[1] else CONFIG$temperature_data
OUT_DIR     <- if (length(args) >= 2) args[2] else CONFIG$temperature_results_dir
RUN_RESULTS <- if (length(args) >= 3) toupper(args[3]) == "TRUE" else CONFIG$run_temperature_results
RHO_MAIN    <- 0.5                  # assumed within-study sampling correlation
RHO_SENS    <- c(0, 0.3, 0.5, 0.8)  # sensitivity values
# REML (Fisher scoring) settings for all rma.uni fits. tau2 on the log-ratio scale is ~1e-4, so the default
# convergence threshold (1e-5, absolute change in tau2) is too coarse; 1e-10 gives the REML maximum.
REML_CONTROL <- list(stepadj = 0.5, maxiter = 1000, threshold = 1e-10)

need <- c("metafor", "dplyr", "readr", "openxlsx", "clubSandwich")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Missing R packages: ", paste(miss, collapse = ", "),
                       "\nInstall with: install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))")
suppressPackageStartupMessages({
  library(metafor); library(dplyr); library(readr); library(openxlsx); library(clubSandwich)
})
if (packageVersion("metafor") < "3.0") stop("metafor >= 3.0 is required (test = 'adhoc').")
if (!file.exists(DATA_FILE)) stop("Data file not found: ", DATA_FILE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT_DIR, "run_log.txt"), split = TRUE)
cat("Run time:", format(Sys.time()), "\nData:", basename(DATA_FILE), "\nOutput:", basename(OUT_DIR),
    "\nRUN_RESULTS:", RUN_RESULTS, "\n\n")

dat <- read_csv(DATA_FILE, show_col_types = FALSE,
                col_types = cols(.default = col_character()))
num <- function(x) suppressWarnings(as.numeric(ifelse(x == "", NA, x)))   # blank cells (e.g. Ratio on absolute-scale rows) -> NA
dat <- dat %>% mutate(yi = num(yi), sei = num(sei), Ratio = num(Ratio), CI_L = num(CI_L), CI_U = num(CI_U))
stopifnot(all(!is.na(dat$yi)), all(dat$sei > 0))

# ---------------------------------------------------------------------------
# 1. Input checks
# ---------------------------------------------------------------------------
check_set <- function(df, name) {
  stopifnot(!any(duplicated(df$Result_ID)))
  dup <- df %>% count(Study_ID, Phenotype, Exposure, Lag) %>% filter(n > 1)
  data.frame(Analysis = name, n_estimates = nrow(df), n_studies = n_distinct(df$Study_ID),
             studies = paste(sort(unique(df$Study_ID)), collapse = ","),
             missing_yi_or_sei = sum(is.na(df$yi) | is.na(df$sei) | df$sei <= 0),
             duplicate_study_phenotype_exposure_lag = nrow(dup),
             imputed_SE = sum(df$SE_Imputed == "Yes"),
             uncertain_CI = sum(df$CI_Uncertain == "Yes"))
}

# ---------------------------------------------------------------------------
# 2. Analysis sets (all defined from flags fixed in the selection table)
# ---------------------------------------------------------------------------
main21  <- dat %>% filter(MAIN == "Yes")   # primary: 6 studies (33, 35, 39, 55, 210, 56), 20 estimates (authors' main models)
sets <- list(
  MAIN            = main21,
  PHENO14         = main21 %>% filter(SixPhenotype == "Yes"),
  ALT_CARSS       = bind_rows(main21 %>% filter(Result_ID != "55-1"), dat %>% filter(ALT_CARSS == "Yes")),
  M35_SAME4_FULL  = bind_rows(main21 %>% filter(Study_ID != "35"), dat %>% filter(M35_FULL_SAME4 == "Yes")),
  M35_FULL_ALL    = bind_rows(main21 %>% filter(Study_ID != "35"), dat %>% filter(M35_FULL_ALL == "Yes")),
  EXP19           = bind_rows(main21, dat %>% filter(EXP19 == "Yes", Study_ID == "19")),   # any temperature metric
  WITHIN          = dat %>% filter(WITHIN == "Yes"),
  DROP_UNCERTAIN_CI = main21 %>% filter(CI_Uncertain != "Yes"),
  SUMMER          = dat %>% filter(SUMMER == "Yes", SE_Imputed != "Yes"),
  WINTER          = dat %>% filter(WINTER == "Yes", SE_Imputed != "Yes"),
  SUMMER_WITH_IMPUTED = dat %>% filter(SUMMER == "Yes"),
  WINTER_WITH_IMPUTED = dat %>% filter(WINTER == "Yes"),
  # descriptive only (fewer than 2 independent studies or single data system)
  DESC_MOVAVG     = dat %>% filter(MOVAVG == "Yes"),
  DESC_OR56_LAG0  = dat %>% filter(OR56_LAG0 == "Yes"),
  DESC_OR56_AUTHOR= dat %>% filter(OR56_AUTHOR == "Yes"),
  DESC_EXCL_CHINA = main21 %>% filter(!Data_Source %in% c("CHINET", "CARSS"))
)
# Absolute-scale sets (percentage points per 1 degree C)
abs_dat <- dat %>% filter(Scale == "Absolute")
sets$ABS_MIN          <- abs_dat %>% filter(ABS_MIN == "Yes")              # 8, 53, 21 (21 conditional; flagged)
sets$ABS_MIN_STRICT   <- abs_dat %>% filter(ABS_MIN_STRICT == "Yes")       # 8, 53
sets$ABS_MIN_SAUR_ALT <- abs_dat %>% filter(ABS_MIN_SAUREUS_ALT == "Yes")
sets$ABS_MAX          <- abs_dat %>% filter(ABS_MAX == "Yes")              # 46
sets$ABS_MEAN         <- abs_dat %>% filter(ABS_MEAN == "Yes")             # 224 (spatial error model): one study, not pooled (41 = covariate only, excluded)
sets$ABS_ALL          <- abs_dat %>% filter(ABS_ALL == "Yes")              # one composite per study, all metrics
sets$ABS_ALL_STRICT   <- abs_dat %>% filter(ABS_ALL_STRICT == "Yes")       # 8, 53, 46
sets$SUMMER_PLUS19    <- dat %>% filter(SUMMER_PLUS19 == "Yes")
# Revision-stage sets
sets$EXCL56      <- main21 %>% filter(Study_ID != "56")                                         # SA8: original five studies
sets$P0_MED      <- bind_rows(sets$EXCL56, dat %>% filter(P0_MED == "Yes"))                       # SA11: alternative baseline p0 for study 56
sets$AUTHOR_LAG  <- bind_rows(sets$EXCL56, dat %>% filter(AUTHOR_LAG56 == "Yes"))                 # SA12: author-presented lag (study 56)
sets$SUB_CHINA   <- main21 %>% filter(Data_Source %in% c("CHINET", "CARSS"))                      # upper-middle income; East Asia & Pacific
sets$SUB_EUROPE  <- dat %>% filter(SUB_EUROPE == "Yes")
# SA4c (updated search): Kou et al. 2025 and Li W et al. 2023 report the same CARSS E. coli phenotypes for overlapping years
#   (2014-2023 and 2014-2020). Kou et al. report significance levels only, so a standard error can be derived only for the
#   CREC direct effect (P<0.001; upper bound, conservative) and not for the non-significant 3GCREC and QREC estimates.
#   Li W et al. 2023, with reported CIs for all three phenotypes, is kept in the primary analysis, because replacing
#   only the statistically significant phenotype would make inclusion depend on significance. SA4c applies the
#   longer-period rule phenotype by phenotype: Kou et al. 2025 replaces the CREC estimate of Li W et al. 2023.
sets$ALT_222     <- bind_rows(main21 %>% filter(Result_ID != "210-2"), dat %>% filter(ALT_222 == "Yes"))
# Confounder adjustment and study quality (Reviewer 6, R4-19); study-level attributes are columns of the data file
sets$AMC_ADJ     <- main21 %>% filter(AMC_Adjusted == "Yes")     # SA14a: adjusted for antimicrobial consumption (33, 35, 56)
sets$AMC_NOADJ   <- main21 %>% filter(AMC_Adjusted == "No")      # SA14b: not adjusted (39, 55, 210)
sets$NO_LOWQ     <- main21 %>% filter(Quality != "Low")          # SA15: excluding studies rated low quality (39, 210)
stopifnot(all(sets$MAIN$Scale == "Ratio"), n_distinct(sets$MAIN$Study_ID) == 6)

# SA7b: alternative value for 55-1 (Table 1 reports 1.097; text 1.093). Same SE.
alt551 <- main21; i <- alt551$Result_ID == "55-1"; alt551$yi[i] <- log(1.097)
sets$ALT_VALUE_55_1 <- alt551

qc <- bind_rows(lapply(names(sets), function(n) check_set(sets[[n]], n)))
write.xlsx(list(QC_analysis_sets = qc), file.path(OUT_DIR, "00_QC_analysis_sets.xlsx"), overwrite = TRUE)
print(qc, row.names = FALSE)
stopifnot(all(qc$missing_yi_or_sei == 0), all(qc$duplicate_study_phenotype_exposure_lag == 0))

if (!RUN_RESULTS) {
  message("RUN_RESULTS = FALSE: data checks passed; no estimates produced. ",
          "Re-run with the third argument TRUE after the selection table is frozen.")
  sink(); quit(save = "no")
}

# ---------------------------------------------------------------------------
# 3. Two-stage model
#    Stage 1: equal-weight composite within cluster, covariance from rho
#    Stage 2: REML random effects with modified Hartung-Knapp (test = "adhoc")
# ---------------------------------------------------------------------------
stage1 <- function(df, rho = RHO_MAIN, cluster = "Study_ID", weights = c("equal", "iv")) {
  weights <- match.arg(weights)
  df %>% group_by(cl = .data[[cluster]]) %>% group_modify(function(g, ...) {
    m <- nrow(g)
    V <- rho * outer(g$sei, g$sei); diag(V) <- g$sei^2
    # "iv": inverse-variance weights 1/se^2 (always positive); variance still uses V with rho.
    # (Full GLS weights were not used because they become negative when SEs differ widely.)
    a <- if (weights == "equal" || m == 1) rep(1 / m, m) else (1 / g$sei^2) / sum(1 / g$sei^2)
    tibble(n_estimates = m, phenotypes = paste(g$Phenotype, collapse = "; "),
           theta = sum(a * g$yi), se = sqrt(as.numeric(t(a) %*% V %*% a)))
  }) %>% ungroup() %>% rename(Cluster = cl)
}

# Minimum number of independent studies for pooling (pre-specified in the manuscript and SAP):
#   main analyses and their sensitivity variants >= 3 studies; subgroup analyses >= 2 studies.
MIN_K_MAIN <- 3; MIN_K_SUBGROUP <- 2
pool <- function(s1, test = "adhoc", min_k = MIN_K_MAIN) {
  k <- nrow(s1)
  if (k < max(2, min_k)) return(list(fit = NULL, k = k))
  fit <- rma.uni(yi = theta, sei = se, data = s1, method = "REML", test = test,
                 slab = Cluster, control = REML_CONTROL)
  list(fit = fit, k = k)
}

summ <- function(name, s1, res, note = "", scale = "ratio") {
  # scale = "ratio": estimates are log ratios (back-transformed with exp; column PR holds the RR)
  # scale = "absolute": estimates are percentage-point coefficients (no transformation; PR column holds beta)
  tf <- if (scale == "ratio") exp else function(x) x
  if (is.null(res$fit) && res$k > 1) {
    return(data.frame(Analysis = name, Scale = scale, k_clusters = res$k, PR = NA, CI_L = NA, CI_U = NA,
                      PI_L = NA, PI_U = NA, tau2 = NA, I2 = NA, p = NA, Q = NA, Q_df = NA, Q_p = NA,
                      Note = paste("Not pooled: fewer studies than the pre-specified minimum", note)))
  }
  if (is.null(res$fit)) {
    return(data.frame(Analysis = name, Scale = scale, k_clusters = res$k, PR = tf(s1$theta[1]),
                      CI_L = tf(s1$theta[1] - 1.96 * s1$se[1]), CI_U = tf(s1$theta[1] + 1.96 * s1$se[1]),
                      PI_L = NA, PI_U = NA, tau2 = NA, I2 = NA, p = NA, Q = NA, Q_df = NA, Q_p = NA,
                      Note = paste("Single cluster: within-study composite only", note)))
  }
  f <- res$fit; pr <- if (scale == "ratio") predict(f, transf = exp) else predict(f)
  data.frame(Analysis = name, Scale = scale, k_clusters = res$k, PR = pr$pred, CI_L = pr$ci.lb, CI_U = pr$ci.ub,
             PI_L = if (res$k >= 3) pr$pi.lb else NA, PI_U = if (res$k >= 3) pr$pi.ub else NA,
             tau2 = f$tau2, I2 = f$I2, p = f$pval,
             Q = f$QE, Q_df = f$k - f$p, Q_p = f$QEp,     # Cochran's Q test of homogeneity (H0: tau2 = 0)
             Note = paste0(if (res$k < 5) "Few clusters: tau2/I2/PI and Q test have low precision/power. " else "", note))
}

run_two_stage <- function(name, df, rho = RHO_MAIN, cluster = "Study_ID", note = "", weights = "equal", scale = "ratio",
                          min_k = MIN_K_MAIN) {
  s1 <- stage1(df, rho, cluster, weights); res <- pool(s1, min_k = min_k)
  sm <- summ(name, s1, res, note, scale) %>%
    mutate(n_estimates = nrow(df), n_studies = n_distinct(df$Study_ID), n_sources = n_distinct(df$Data_System),
           studies = paste(sort(unique(df$Study_ID)), collapse = ","), .after = k_clusters)
  list(summary = sm, stage1 = s1 %>% mutate(Analysis = name, rho = rho), fit = res$fit)
}

out <- list(); s1_all <- list()
add <- function(r) { out[[length(out) + 1]] <<- r$summary; s1_all[[length(s1_all) + 1]] <<- r$stage1; invisible(r) }

# Primary
prim <- add(run_two_stage("PRIMARY, rho=0.5", sets$MAIN))
# Wald comparison
s1p <- stage1(sets$MAIN); wald <- rma.uni(yi = theta, sei = se, data = s1p, method = "REML",
                                             control = REML_CONTROL)
out[[length(out) + 1]] <- summ("PRIMARY with Wald inference", s1p, list(fit = wald, k = nrow(s1p))) %>%
  mutate(n_estimates = nrow(sets$MAIN), n_studies = n_distinct(sets$MAIN$Study_ID), n_sources = n_distinct(sets$MAIN$Data_System),
         studies = paste(sort(unique(sets$MAIN$Study_ID)), collapse = ","), .after = k_clusters)

# SA1: rho (study composites saved for every rho)
for (r in RHO_SENS) add(run_two_stage(paste0("SA1 rho=", r), sets$MAIN, rho = r))

# SA2: estimate-level model instead of study composites (correlated and hierarchical effects, CHE).
#   Random effects for study and for estimate within study; within-study sampling covariance with the same
#   rho as the primary analysis (vcalc); REML; t distribution with "contain" degrees of freedom (number of
#   studies - 1 = 5), so that inference rests on the number of studies, as in the primary analysis
#   (modified Hartung-Knapp, 5 df). The cluster-robust CR2 interval (Satterthwaite df) is reported alongside.
#   SA2b: the same model with rho = 0 (standard three-level model).
#   In this model a study's weight increases with the number of estimates it reports; study weights of both
#   models are saved in sheet SA2_study_weights.
fit_3l <- function(df, rho) {
  V <- vcalc(vi = df$sei^2, cluster = df$Study_ID, obs = df$Result_ID, rho = rho)
  rma.mv(yi, V, random = ~ 1 | Study_ID / Result_ID, data = df, method = "REML", test = "t", dfs = "contain")
}
row_3l <- function(name, f, df) {
  rb <- clubSandwich::conf_int(f, vcov = "CR2"); rt <- clubSandwich::coef_test(f, vcov = "CR2")
  pr <- predict(f, transf = exp)
  data.frame(Analysis = name, Scale = "ratio", k_clusters = n_distinct(df$Study_ID),
    n_estimates = nrow(df), n_studies = n_distinct(df$Study_ID), n_sources = n_distinct(df$Data_System), studies = paste(sort(unique(df$Study_ID)), collapse = ","),
    PR = pr$pred, CI_L = pr$ci.lb, CI_U = pr$ci.ub, PI_L = pr$pi.lb, PI_U = pr$pi.ub,
    tau2 = sum(f$sigma2), I2 = NA, p = f$pval, Q = f$QE, Q_df = f$k - f$p, Q_p = f$QEp,
    CR2_CI_L = exp(rb$CI_L[1]), CR2_CI_U = exp(rb$CI_U[1]), CR2_df = rt$df_Satt[1], CR2_p = rt$p_Satt[1],
    Note = sprintf("t test with %d df (contain); sigma2 study = %.5f, estimate = %.5f; CR2 robust 95%% CI %.3f-%.3f (df = %.2f, p = %.3f)",
                   as.integer(f$ddf[1]), f$sigma2[1], f$sigma2[2], exp(rb$CI_L[1]), exp(rb$CI_U[1]), rt$df_Satt[1], rt$p_Satt[1]))
}
m3  <- fit_3l(sets$MAIN, RHO_MAIN); m3b <- fit_3l(sets$MAIN, 0)
out[[length(out) + 1]] <- row_3l("SA2 three-level CHE model (rho=0.5)", m3, sets$MAIN)
out[[length(out) + 1]] <- row_3l("SA2b three-level model (rho=0)", m3b, sets$MAIN)
w3 <- tapply(weights(m3, type = "rowsum"), sets$MAIN$Study_ID, sum)
sa2_w <- data.frame(Study_ID = names(w3), n_estimates = as.vector(table(sets$MAIN$Study_ID)[names(w3)]),
                    Weight_three_level_CHE = round(as.vector(w3), 2))

# SA3: leave one study out
for (s in unique(sets$MAIN$Study_ID))
  add(run_two_stage(paste0("SA3 leave out study ", s), sets$MAIN %>% filter(Study_ID != s)))

# SA4: CARSS overlap
add(run_two_stage("SA4a CARSS alternative (39-2 replaces 55-1)", sets$ALT_CARSS))
carss <- sets$MAIN %>% mutate(Cluster2 = ifelse(Data_Source == "CARSS", "CARSS", Study_ID))
add(run_two_stage("SA4b CARSS studies treated as one cluster", carss, cluster = "Cluster2"))
add(run_two_stage("SA4c Kou 2025 replaces the CREC estimate of Li W 2023 (CARSS; updated search)", sets$ALT_222,
                  note = "Longer-period rule applied phenotype by phenotype; Kou et al. 2025 CREC direct effect, SE derived from P<0.001 (conservative)"))

# SA5: full model of study 35 instead of the authors' main (final) model
add(run_two_stage("SA5a study 35 full model M_full, same 4 phenotypes", sets$M35_SAME4_FULL))
add(run_two_stage("SA5b study 35 full model M_full, all 11 phenotypes", sets$M35_FULL_ALL))

# SA6: six predefined phenotypes
add(run_two_stage("SA6 six phenotypes (14 estimates)", sets$PHENO14))
# SA7: extraction uncertainty
add(run_two_stage("SA7a drop uncertain CIs (33-1, 55-2)", sets$DROP_UNCERTAIN_CI))
add(run_two_stage("SA7b 55-1 alternative value 1.097", sets$ALT_VALUE_55_1))
# Any temperature metric (one estimate per study; adds warm-season study 19)
add(run_two_stage("ANY temperature metric (+19 warm season)", sets$EXP19))
# SA8: excluding Li 2025 (original five studies with directly reported ratios of proportions)
add(run_two_stage("SA8 excluding study 56 (five studies)", sets$EXCL56))
# SA11: alternative baseline prevalence for the OR-to-PR conversion of study 56
add(run_two_stage("SA11 study 56 converted with median p0", sets$P0_MED))
# SA12: author-presented lag instead of the common lag 0
add(run_two_stage("SA12 author-presented lag", sets$AUTHOR_LAG,
                  note = "Only study 56 used a non-zero lag (Fig. 3a); all other studies reported lag 0 as their main model"))
# SA14: antimicrobial consumption adjustment (R4-19). Surveillance-related, time-invariant differences between
#       locations and national secular changes (e.g. breakpoint revisions) are addressed by SA9 (location and year fixed effects).
add(run_two_stage("SA14a adjusted for antimicrobial consumption", sets$AMC_ADJ))
add(run_two_stage("SA14b not adjusted for antimicrobial consumption", sets$AMC_NOADJ))
# SA15: excluding studies rated low quality
add(run_two_stage("SA15 excluding low-quality studies", sets$NO_LOWQ))
# SA13: DerSimonian-Laird with Wald CI (method of the original submission)
s1dl <- stage1(sets$MAIN); fdl <- rma.uni(yi = theta, sei = se, data = s1dl, method = "DL")
out[[length(out) + 1]] <- summ("SA13 DerSimonian-Laird, Wald CI", s1dl, list(fit = fdl, k = nrow(s1dl))) %>%
  mutate(n_estimates = nrow(sets$MAIN), n_studies = n_distinct(sets$MAIN$Study_ID), n_sources = n_distinct(sets$MAIN$Data_System),
         studies = paste(sort(unique(sets$MAIN$Study_ID)), collapse = ","), .after = k_clusters)
# SA9: within-location temporal models
add(run_two_stage("SA9 within-location models only", sets$WITHIN))

# SA10 (post hoc, labelled as such): within-study inverse-variance weights instead of equal weights
add(run_two_stage("SA10 within-study inverse-variance weights (post hoc)", sets$MAIN, weights = "iv"))

# Cumulative meta-analysis by publication year (descriptive)
pub_year <- c("33" = 2023, "39" = 2023, "210" = 2023, "35" = 2023, "55" = 2025, "56" = 2025)
s1c <- stage1(sets$MAIN) %>% mutate(year = pub_year[Cluster]) %>% arrange(year, as.numeric(Cluster))
cumu <- bind_rows(lapply(2:nrow(s1c), function(i) {
  f <- rma.uni(yi = theta, sei = se, data = s1c[1:i, ], method = "REML", test = "adhoc",
               control = REML_CONTROL)
  data.frame(step = i, added = s1c$Cluster[i], year = s1c$year[i], studies = paste(s1c$Cluster[1:i], collapse = ","),
             PR = exp(f$b[1]), CI_L = exp(f$ci.lb), CI_U = exp(f$ci.ub), I2 = f$I2, Q_p = f$QEp)
}))

# Subgroups by pathogen (within the primary set)
# pathogens with >= 2 studies (pooled and tested); others shown in the appendix only
pg_names <- sets$MAIN %>% group_by(Pathogen_Group) %>% summarise(k = n_distinct(Study_ID)) %>% filter(k >= MIN_K_SUBGROUP) %>% pull(Pathogen_Group) %>% sort()
for (g in sort(unique(sets$MAIN$Pathogen_Group)))
  add(run_two_stage(paste0("SUBGROUP ", g), sets$MAIN %>% filter(Pathogen_Group == g), min_k = MIN_K_SUBGROUP))

# Income group (World Bank FY2026: HICs vs LMICs) / World Bank region (identical partition: China = LMIC (upper-middle income), East Asia & Pacific;
# Europe = high income). The two multinational studies (35, ATLAS, 51 countries; 56, global, 101 countries) cover
# countries of all income groups and report no income-specific temperature estimates (Li et al. 2025 adjusted for
# income group as a covariate), so they cannot be assigned; they are shown descriptively in appendix Figure S8.
sg_china  <- add(run_two_stage("INCOME/REGION LMICs, East Asia & Pacific", sets$SUB_CHINA, min_k = MIN_K_SUBGROUP))
sg_europe <- add(run_two_stage("INCOME/REGION HICs, Europe & Central Asia", sets$SUB_EUROPE, min_k = MIN_K_SUBGROUP))
eu1 <- sets$SUB_EUROPE %>% mutate(Cluster2 = "EARS-Net")
sg_europe1 <- add(run_two_stage("INCOME/REGION HICs, Europe & Central Asia (EARS-Net as one cluster)", eu1, cluster = "Cluster2", min_k = MIN_K_SUBGROUP))
# Test for subgroup differences (Cochrane approach): fixed-effect Q across the random-effects subgroup estimates.
# Subgroup SEs are taken from the modified Hartung-Knapp fits (conservative). No meta-regression (<10 studies).
sgd <- function(a, b, lab) {
  if (is.null(b$fit)) { est_b <- b$stage1$theta[1]; se_b <- b$stage1$se[1] } else { est_b <- b$fit$b[1]; se_b <- b$fit$se }
  q <- rma.uni(yi = c(a$fit$b[1], est_b), sei = c(a$fit$se, se_b), method = "FE")
  data.frame(Comparison = lab, Test = "Q-between", Statistic = q$QE, df = 1, p = q$QEp,
             Note = paste("Low power; income group, region and surveillance system coincide (LMICs: China only, CHINET and CARSS;",
                          "HICs: EARS-Net only); interpret as exploratory"))
}
# Pathogen subgroups share studies, so a two-stage Q-between is invalid. Differences between pathogens are tested in a
# multilevel model on the estimate level (random effects for study and estimate within study; within-study sampling
# covariance with rho = 0.5), F-test with "contain" degrees of freedom; cluster-robust CR2/HTZ test where estimable.
pg_dat <- sets$MAIN %>% filter(Pathogen_Group %in% pg_names)
V_pg <- vcalc(vi = pg_dat$sei^2, cluster = pg_dat$Study_ID, obs = pg_dat$Result_ID, rho = RHO_MAIN)
f_pg <- rma.mv(yi, V_pg, mods = ~ factor(Pathogen_Group), random = ~ 1 | Study_ID / Result_ID, data = pg_dat,
               method = "REML", test = "t", dfs = "contain")
an_pg <- anova(f_pg, btt = 2:length(pg_names))
rob_p <- tryCatch({ w <- clubSandwich::Wald_test(f_pg, constraints = clubSandwich::constrain_zero(2:length(pg_names)),
                                                 vcov = "CR2", test = "HTZ"); w$p_val }, error = function(e) NA_real_)
pg_diff <- data.frame(Comparison = paste0("Between pathogens (", paste(pg_names, collapse = ", "), ")"), Test = "F (multilevel model)",
                      Statistic = an_pg$QM, df = an_pg$QMdf[1], p = an_pg$QMp,
                      Note = paste0("Multilevel model, F(", an_pg$QMdf[1], ", ", round(an_pg$QMdf[2], 1), "); cluster-robust (CR2, HTZ) p = ",
                                    ifelse(is.na(rob_p), "not estimable", formatC(rob_p, format = "f", digits = 3)),
                                    "; exploratory, <10 studies"))
subgroup_diff <- bind_rows(pg_diff, sgd(sg_china, sg_europe, "LMICs/East Asia & Pacific vs HICs/Europe & Central Asia"),
                           sgd(sg_china, sg_europe1, "Same, Europe as one EARS-Net cluster"))

# Composition of the income and region subgroups (number of studies, estimates, countries and surveillance systems)
comp_one <- function(df, grp, note) {
  st <- df %>% distinct(Study_ID, .keep_all = TRUE)
  data.frame(Group = grp, Studies = paste(st$Study_Label, collapse = "; "), n_studies = nrow(st), n_estimates = nrow(df),
             Countries = paste(st$Setting, collapse = "; "), Surveillance_systems = paste(unique(st$Data_System), collapse = "; "),
             Note = note, stringsAsFactors = FALSE)
}
subgroup_comp <- bind_rows(
  comp_one(sets$SUB_CHINA, "LMICs, East Asia & Pacific", "All studies from China (an upper-middle-income country within the World Bank LMIC group); two surveillance systems"),
  comp_one(sets$SUB_EUROPE, "HICs, Europe & Central Asia", "Both studies use EARS-Net data (EU/EEA countries)"),
  comp_one(sets$MAIN %>% filter(Study_ID %in% c("35", "56")), "Not assigned (multinational, mixed income)",
           "ATLAS: 51 countries in total (35-41 per drug-bacterium pair); Li et al. 2025: 101 countries; no income-specific estimates"))

# R4-32: the LMIC subgroup contains only studies from China, so an analysis of this subgroup excluding China is not
# possible. In the primary analysis, only the two multinational studies are not based solely on Chinese data, which is
# below the minimum of three studies for pooling; their study estimates are listed in sheet Studies_by_income and shown
# without pooling in appendix Figure S8 (Descriptive: DESC_EXCL_CHINA).

# ---------------------------------------------------------------------------
# Absolute scale: percentage-point change in resistance per 1 degree C (beta)
# Pooled within the same temperature metric (>= 3 studies; exploratory). Coefficients for different temperature metrics
# are not pooled; study composites for all absolute-scale studies are computed for display only (min_k = Inf).
# ---------------------------------------------------------------------------
abs_sets <- list(
  "ABS min temperature"                                 = sets$ABS_MIN,
  "ABS min temperature, excluding McGough 2020"         = sets$ABS_MIN_STRICT,
  "ABS min temperature, S. aureus excluding penicillin" = sets$ABS_MIN_SAUR_ALT,
  "ABS max temperature"                                 = sets$ABS_MAX,
  "ABS mean temperature"                                = sets$ABS_MEAN)
for (n in names(abs_sets)) add(run_two_stage(n, abs_sets[[n]], scale = "absolute"))
add(run_two_stage("ABS study composites, all metrics (not pooled)", sets$ABS_ALL, scale = "absolute", min_k = Inf))
out[[length(out)]]$Note <- "Not pooled by design: different temperature metrics; study composites for display only"

# Studies by World Bank income group (R4-31): every study in this meta-analysis with its income group, countries,
# surveillance system and study-level estimate (equal-weight composite of the study's estimates, rho = 0.5).
s1_df <- bind_rows(s1_all)
by_inc_src <- bind_rows(
  s1_df %>% filter(Analysis == "ANY temperature metric (+19 warm season)") %>% mutate(Scale = "Ratio", src = list(sets$EXP19)),
  s1_df %>% filter(Analysis == "INCOME/REGION HICs, Europe & Central Asia", Cluster == "56E") %>% mutate(Scale = "Ratio", src = list(sets$SUB_EUROPE)),
  s1_df %>% filter(Analysis == "ABS study composites, all metrics (not pooled)") %>% mutate(Scale = "Absolute", src = list(sets$ABS_ALL)))
stopifnot(nrow(by_inc_src) == 13)   # 7 ratio-scale studies + EARS-Net subset of 56 + 5 absolute-scale studies (Zhou 2023 [39] excluded: covariate only)
studies_by_income <- bind_rows(lapply(seq_len(nrow(by_inc_src)), function(i) {
  r <- by_inc_src[i, ]; id <- as.character(r$Cluster); d0 <- r$src[[1]] %>% filter(Study_ID == id); si <- d0[1, ]
  tf <- if (r$Scale == "Ratio") exp else identity; dg <- if (r$Scale == "Ratio") 3 else 2
  use <- if (r$Scale == "Absolute") "Absolute scale: not compared by income group (fewer than two studies in at least one income group for every metric)" else
         if (id %in% sets$SUB_CHINA$Study_ID) "LMIC subgroup" else if (id %in% sets$SUB_EUROPE$Study_ID) "HIC subgroup" else "Not assigned (mixed income; shown without pooling)"
  data.frame(Income_group = si$Income_Group, WB_region = si$WB_Region, Study = si$Study_Label, Ref_No = si$Ref_No,
             Countries = si$Setting, Surveillance_system = si$Data_System, Scale = r$Scale,
             Temperature_metric = paste(unique(d0$Metric), collapse = "; "), n_estimates = r$n_estimates,
             Estimate = round(tf(r$theta), dg), CI_L = round(tf(r$theta - 1.96 * r$se), dg), CI_U = round(tf(r$theta + 1.96 * r$se), dg),
             Use = use, stringsAsFactors = FALSE)
})) %>% arrange(Scale != "Ratio", match(Income_group, c("LMICs", "HICs", "Mixed")), as.numeric(Ref_No))


# Seasonal strata
add(run_two_stage("SEASON summer (imputed SE excluded)", sets$SUMMER))
add(run_two_stage("SEASON winter (imputed SE excluded)", sets$WINTER))
add(run_two_stage("SEASON summer (with imputed SE 55-5)", sets$SUMMER_WITH_IMPUTED))
add(run_two_stage("SEASON summer adding warm-season study 19", sets$SUMMER_PLUS19))
add(run_two_stage("SEASON winter (with imputed SE 55-8)", sets$WINTER_WITH_IMPUTED))

# Descriptive (no between-study pooling)
desc_one <- function(df, n) stage1(df) %>% mutate(Analysis = n, Ratio = exp(theta), CI_L = exp(theta - 1.96 * se), CI_U = exp(theta + 1.96 * se))
mov <- sets$DESC_MOVAVG
desc <- bind_rows(
  desc_one(mov %>% filter(grepl("0-1|0–1", Lag) | grepl("0-1", Exposure)), "DESC_MOVAVG lag 0-1"),
  desc_one(mov %>% filter(!(grepl("0-1|0–1", Lag) | grepl("0-1", Exposure))), "DESC_MOVAVG lag 0-2"),
  desc_one(sets$DESC_OR56_LAG0, "DESC_OR56_LAG0"), desc_one(sets$DESC_OR56_AUTHOR, "DESC_OR56_AUTHOR"),
  desc_one(sets$DESC_EXCL_CHINA, "DESC_EXCL_CHINA"))

res_tab <- bind_rows(out)
# ---------------------------------------------------------------------------
# Small-study effects.
# Pre-specified (original manuscript): Egger's test only for strata with >= 10 independent studies. No stratum meets
# this criterion, so no formal test is pre-specified here. Small-study effects are assessed descriptively with
# contour-enhanced funnel plots (estimates coloured by study) and qualitatively (risk of bias due to missing results, Table S10).
# Trim-and-fill is not used. For transparency, a POST HOC multilevel Egger regression (standard error as moderator;
# random effects for study and estimate within study; within-study covariance rho = 0.5; cluster-robust CR2 test with
# Satterthwaite df as the main result, model-based t test alongside) is computed for strata with >= 10 estimates from
# >= 3 studies. It is not pre-specified, has very few degrees of freedom and is reported in the appendix only.
# ---------------------------------------------------------------------------
egger_ml <- function(df, name, scale = "ratio") {
  n <- nrow(df); k <- n_distinct(df$Study_ID)
  base <- data.frame(Analysis = name, Scale = scale, k_studies = k, n_estimates = n)
  if (n < 10 || k < 3) return(cbind(base, Egger_slope = NA, Egger_p_model = NA, Egger_p_CR2 = NA, CR2_df = NA,
                                    Prespecified_test = "No (<10 independent studies)",
                                    Decision = "Not computed (<10 effect estimates or <3 studies)"))
  V <- vcalc(vi = df$sei^2, cluster = df$Study_ID, obs = df$Result_ID, rho = RHO_MAIN)
  f <- rma.mv(yi, V, mods = ~ sei, random = ~ 1 | Study_ID / Result_ID, data = df, method = "REML", test = "t", dfs = "contain")
  rob <- tryCatch(clubSandwich::coef_test(f, vcov = "CR2", test = "Satterthwaite")[2, ], error = function(e) NULL)
  cbind(base, Egger_slope = unname(f$b[2]), Egger_p_model = f$pval[2],
        Egger_p_CR2 = if (is.null(rob)) NA else rob$p_Satt, CR2_df = if (is.null(rob)) NA else rob$df_Satt,
        Prespecified_test = "No (<10 independent studies)",
        Decision = "Post hoc multilevel Egger regression (not pre-specified; exploratory; appendix only)")
}
eg_sets <- list("PRIMARY annual mean temperature"   = list(sets$MAIN, "ratio"),
                "SEASON summer"                     = list(sets$SUMMER, "ratio"),
                "SEASON winter"                     = list(sets$WINTER, "ratio"),
                "ANY temperature metric"            = list(sets$EXP19, "ratio"),
                "ABS min temperature"               = list(sets$ABS_MIN, "absolute"),
                "INCOME/REGION LMICs"               = list(sets$SUB_CHINA, "ratio"),
                "INCOME/REGION HICs"                = list(sets$SUB_EUROPE, "ratio"))
for (g in pg_names) eg_sets[[paste0("SUBGROUP ", g)]] <- list(sets$MAIN %>% filter(Pathogen_Group == g), "ratio")
small_study <- bind_rows(lapply(names(eg_sets), function(nm) egger_ml(eg_sets[[nm]][[1]], nm, eg_sets[[nm]][[2]])))
w2s <- weights(prim$fit); sa2_w$Weight_two_stage <- round(as.vector(w2s[match(sa2_w$Study_ID, prim$fit$slab)]), 2)
sa2_w <- sa2_w[order(-sa2_w$n_estimates), c("Study_ID", "n_estimates", "Weight_two_stage", "Weight_three_level_CHE")]
write.xlsx(list(Results = res_tab, Subgroup_difference = subgroup_diff, Subgroup_composition = subgroup_comp, Studies_by_income = studies_by_income,
                Small_study_effects = small_study, SA2_study_weights = sa2_w,
                Stage1_composites = bind_rows(s1_all), Cumulative = cumu, Descriptive = desc,
                QC_analysis_sets = qc, Input_estimates = dat),
           file.path(OUT_DIR, "01_meta_results.xlsx"), overwrite = TRUE)

# ---------------------------------------------------------------------------
# 4. Figures
# ---------------------------------------------------------------------------
# Table S9: included estimates (one row per Result_ID, with the analyses each estimate enters)
use_flags <- c(MAIN = "Primary", SUMMER = "Summer", WINTER = "Winter", EXP19 = "Any metric", SUB_EUROPE = "HICs subgroup",
               ALT_CARSS = "SA4a", ALT_222 = "SA4c", M35_FULL_SAME4 = "SA5a", M35_FULL_ALL = "SA5b", WITHIN = "SA9", P0_MED = "SA11", AUTHOR_LAG56 = "SA12",
               ABS_MIN = "Absolute: minimum", ABS_MAX = "Absolute: maximum", ABS_MEAN = "Absolute: mean", MOVAVG = "Descriptive: moving average",
               SUMMER_PLUS19 = "Summer + warm season (sensitivity)", ABS_MIN_STRICT = "Absolute: minimum excluding [20] (sensitivity)",
               ABS_MIN_SAUREUS_ALT = "Absolute: minimum, S. aureus alternative (sensitivity)",
               COVARIATE_ONLY = "Not analysed: temperature only an adjustment covariate")
tab_s9 <- dat %>% rowwise() %>%
  mutate(Analyses = paste(use_flags[names(use_flags)[vapply(names(use_flags), function(f) isTRUE(get(f) == "Yes"), logical(1))]], collapse = "; ")) %>%
  ungroup() %>% filter(Analyses != "") %>%
  transmute(`Ref. No.` = Ref_No, `Internal ID` = Study_ID, `Result ID` = Result_ID, Study = Study_Label, `Data source` = Data_System, Setting, `World Bank region` = WB_Region,
            `Income group` = Income_Group, Period, Phenotype, `Temperature metric` = Metric, `Role of temperature in the model` = Temp_Role, Lag, Scale,
            `Estimate used (per 1 C)` = ifelse(Scale == "Ratio", sprintf("%.3f (%.3f-%.3f)", exp(yi), exp(yi - 1.96 * sei), exp(yi + 1.96 * sei)),
                                               sprintf("%.3f (%.3f to %.3f)", yi, yi - 1.96 * sei, yi + 1.96 * sei)),
            `Conversion / basis` = Effect_Basis, `CI source` = CI_Source, `Source in article` = Source, `Adjusted for AMC` = AMC_Adjusted, Analyses)
write.xlsx(tab_s9, file.path(OUT_DIR, "TableS9_included_estimates.xlsx"), overwrite = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
message("Done: results written to ", OUT_DIR)
sink()
