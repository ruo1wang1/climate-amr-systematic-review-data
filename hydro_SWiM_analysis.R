if (!isTRUE(l10n_info()[["UTF-8"]])) for (lc in c("en_US.UTF-8", "C.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", lc)))) break  # symbols ▲ ▼ ◄► need a UTF-8 locale
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "config.R"), local = TRUE)
args     <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- if (length(args) >= 1) args[1] else CONFIG$hydro_data_dir
OUT_DIR  <- if (length(args) >= 2) args[2] else CONFIG$hydro_results_dir
MIN_SIGN <- 6   # two-sided exact P can only fall below 0.05 with at least 6 votes (2 x 0.5^6 = 0.031; 2 x 0.5^5 = 0.0625)
suppressPackageStartupMessages({ library(dplyr); library(openxlsx) })
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT_DIR, "run_log_SWiM.txt"), split = TRUE)
cand <- list.files(DATA_DIR, "^swim_coding_v[0-9]+\\.xlsx$", full.names = TRUE)
stopifnot(length(cand) > 0)
XL  <- cand[order(as.integer(sub(".*_v([0-9]+)\\.xlsx$", "\\1", cand)), decreasing = TRUE)][1]
cat("Run time:", format(Sys.time()), "\nCoding workbook:", basename(XL), "\n\n")

SHEET <- grep("^coding_v[0-9]+$", getSheetNames(XL), value = TRUE)[1]   # the coding sheet (its version may lag the file name)
stopifnot(!is.na(SHEET))
cat("Sheet:", SHEET, "\n")
cd <- read.xlsx(XL, SHEET, na.strings = c("", "NA"))
# openxlsx may return non-ASCII characters as numeric character references (e.g. "&#9650;"); decode them
unent <- function(x) { ok <- !is.na(x) & grepl("&#[0-9]+;", x); if (!any(ok)) return(x); y <- x[ok]; m <- gregexpr("&#[0-9]+;", y)
  regmatches(y, m) <- lapply(regmatches(y, m), function(v) vapply(v, function(e) intToUtf8(as.integer(gsub("[&#;]", "", e))), "")); x[ok] <- y; x }
cd[] <- lapply(cd, function(x) if (is.character(x)) trimws(unent(x)) else x)
ch <- function(x) ifelse(is.na(x), "", as.character(x))
for (v in c("Row_ID", "Stratum_v16", "Dataset_ID", "Direction_v16", "Mixed_subtype", "Outcome_tier_v16", "Role_Class", "Eligible_primary",
            "Vote_override", "Reliability", "Adjusted_model", "Temp_season_adjusted", "Coder_verified", "Direction_verifier", "Counts_in_vote",
            "Author_confirmed", "RoB_hydro"))
  cd[[v]] <- ch(cd[[v]])
cd$Ref_No <- as.numeric(cd$Ref_No)
stopifnot(!any(duplicated(cd$Row_ID)), !any(is.na(cd$Ref_No)))

STRATA <- data.frame(   # order = order of Figure 3A, Table S-H4 and Figure S-H1 (environmental samples, water temperature, clinical isolates)
  Stratum = c("E1a", "E1b", "E3-water", "E3-sediment", "E2", "C1", "C2", "C4a", "C3-surface", "C3-subsurface", "C4b-wet", "C4b-drought", "A1", "R1", "S1"),
  Setting = c(rep("Environmental samples", 5), rep("Clinical isolates", 7), "Animals and food", "Air", "Soil"),
  Exposure = c("Rain events or wet weather", "Precipitation amount", "Wet season or high flow, water", "Wet season or high flow, sediment", "Water temperature",
               "Annual or seasonal precipitation", "Relative humidity", "Wet season", "Surface runoff", "Sub-surface runoff", "Extreme wet events",
               "Drought (direction reversed)", "Precipitation, humidity or wet season", "Humidity or precipitation", "Precipitation or soil moisture"),
  Timescale = c("Event", "Days to months", "Season or flow", "Season or flow", "Days to months", "Interannual", "Interannual", "Season", "Interannual",
                "Interannual", "Extreme events", "Extreme events", "Mixed", "Mixed", "Mixed"),
  Main_figure = c(rep(TRUE, 12), FALSE, FALSE, FALSE), stringsAsFactors = FALSE)

# ---------------------------------------------------------------------------
# 1. Eligibility rule (recomputed) and consistency checks
# ---------------------------------------------------------------------------
rule_vote <- function(d) {
  with(d, ifelse(Vote_override %in% c("Yes", "No"), Vote_override,
       ifelse(Eligible_primary != "Yes" | !Role_Class %in% c("Exposure", "Determinant") | !Stratum_v16 %in% STRATA$Stratum |
              Outcome_tier_v16 %in% c("5", "") | !Direction_v16 %in% c("▲", "▼", "◄►"), "No", "Yes")))
}
cd$Vote_rule <- rule_vote(cd)
share <- suppressWarnings(as.numeric(cd$Outcomes_supporting) / as.numeric(cd$Outcomes_total))
chk <- list()
add <- function(id, rows, rule, hard) if (length(rows)) chk[[length(chk) + 1]] <<- data.frame(Check = id, Row_ID = rows, Rule = rule, Hard = hard)
add("C01 direction value", cd$Row_ID[!cd$Direction_v16 %in% c("", "▲", "▼", "◄►", "NR")], "Direction must be ▲, ▼, ◄► or NR", TRUE)
add("C02 mixed subtype", cd$Row_ID[cd$Direction_v16 == "◄►" & !cd$Mixed_subtype %in% c("Mixed", "Null", "Nonlinear")], "◄► needs subtype Mixed, Null or Nonlinear", TRUE)
add("C03 subtype without ◄►", cd$Row_ID[cd$Direction_v16 != "◄►" & cd$Mixed_subtype != ""], "Subtype given for a row that is not ◄►", TRUE)
add("C04 70% rule, directional", cd$Row_ID[cd$Direction_v16 %in% c("▲", "▼") & !is.na(share) & share < 0.7], "▲ or ▼ with < 70% of outcomes in that direction", TRUE)
add("C05 70% rule, mixed", cd$Row_ID[cd$Direction_v16 == "◄►" & cd$Mixed_subtype == "Mixed" & !is.na(share) & share >= 0.7], "Mixed with >= 70% in one direction", TRUE)
add("C06 workbook vote = rule", cd$Row_ID[cd$Counts_in_vote != "" & cd$Counts_in_vote != cd$Vote_rule], "Counts_in_vote in the workbook differs from the rule", FALSE)
V <- cd %>% filter(Vote_rule == "Yes")
dup <- V %>% count(Stratum_v16, Dataset_ID, Ref_No) %>% filter(n > 1)
add("C07 one vote per study x dataset x stratum", V$Row_ID[paste(V$Stratum_v16, V$Dataset_ID, V$Ref_No) %in% paste(dup$Stratum_v16, dup$Dataset_ID, dup$Ref_No)],
    "More than one counted row for the same study, dataset and stratum", TRUE)
add("C08 tier", V$Row_ID[!V$Outcome_tier_v16 %in% c("1a", "1b", "2", "3", "4")], "Counted rows must be tier 1a, 1b, 2, 3 or 4", TRUE)
add("C09 verifier disagreement", cd$Row_ID[cd$Direction_verifier != "" & cd$Direction_verifier != cd$Direction_v16], "Coder and verifier directions differ", FALSE)
for (f in c("Matrix_class", "RoB_hydro"))
  add(paste("C10 missing", f), V$Row_ID[is.na(V[[f]]) | V[[f]] == ""], paste(f, "missing for a counted row"), FALSE)
V$Checked <- V$Coder_verified == "Yes" | V$Author_confirmed == "Yes"
add("C11 not verified or confirmed", V$Row_ID[!V$Checked], "Direction neither re-checked row by row nor confirmed by the author", FALSE)
add("C12 tier by setting", V$Row_ID[(grepl("^C", V$Stratum_v16) & !V$Outcome_tier_v16 %in% c("1a", "1b")) |
                                    (grepl("^E", V$Stratum_v16) & V$Outcome_tier_v16 %in% c("1a", "1b"))], "Clinical strata need tier 1a or 1b; environmental strata tiers 2 to 4", TRUE)
checks <- if (length(chk)) bind_rows(chk) else data.frame(Check = character(), Row_ID = character(), Rule = character(), Hard = logical())
cat("==== Consistency checks ====\n"); print(checks %>% count(Check, Hard), row.names = FALSE)
if (any(checks$Hard)) stop("Hard rule broken; see the checks above.")
DRAFT <- any(!V$Checked)
cat("\nCounted rows:", nrow(V), "| re-checked row by row:", sum(V$Coder_verified == "Yes"), "| author-confirmed:", sum(V$Author_confirmed == "Yes"),
    "| neither:", sum(!V$Checked), "| draft coding:", DRAFT, "\n")

# ---------------------------------------------------------------------------
# 2. Votes per dataset and per stratum
# ---------------------------------------------------------------------------
dataset_votes <- function(v, unit = c("dataset", "study")) {
  unit <- match.arg(unit)
  v$Unit <- if (unit == "dataset") v$Dataset_ID else paste(v$Dataset_ID, v$Ref_No, sep = "|")
  v %>% group_by(Stratum = Stratum_v16, Unit) %>% summarise(
    Dataset_ID = first(Dataset_ID), n_rows = n(), Refs = paste(sort(unique(Ref_No)), collapse = ", "),
    Studies = paste(unique(Study), collapse = "; "),
    Direction = if (n_distinct(Direction_v16) == 1) first(Direction_v16) else "◄►",
    Subtype = if (n_distinct(Direction_v16) == 1) first(Mixed_subtype) else "Mixed",
    Combined = n_distinct(Direction_v16) > 1,
    Reliability = if (all(Reliability == "标准")) "Standard" else "Low",
    Tier = paste(sort(unique(Outcome_tier_v16)), collapse = "/"),
    Adjusted = paste(unique(Adjusted_model[Adjusted_model != ""]), collapse = "/"),
    RoB = if (any(RoB_hydro == "High")) "High" else if (any(RoB_hydro == "Moderate")) "Moderate" else "Low",
    Effective_n = suppressWarnings(max(as.numeric(Effective_n), na.rm = TRUE)), .groups = "drop") %>%
    mutate(Effective_n = ifelse(is.finite(Effective_n), Effective_n, NA))
}
wilson <- function(k, n, z = qnorm(0.975)) { p <- k / n; d <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / d; hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d; c(max(0, ctr - hw), min(1, ctr + hw)) }
summ <- function(dv, label) {
  s <- dv %>% group_by(Stratum) %>% summarise(Datasets = n(), Studies = length(unique(unlist(strsplit(Refs, ", ")))),
    Up = sum(Direction == "▲"), Down = sum(Direction == "▼"), Mixed_any = sum(Direction == "◄►"),
    Mixed = sum(Direction == "◄►" & Subtype == "Mixed"), Null = sum(Direction == "◄►" & Subtype == "Null"),
    Nonlinear = sum(Direction == "◄►" & Subtype == "Nonlinear"),
    Standard_reliability = sum(Reliability == "Standard"), High_RoB = sum(RoB == "High"), Refs = paste(sort(unique(as.numeric(unlist(strsplit(Refs, ", "))))), collapse = ", "), .groups = "drop")
  bt <- lapply(seq_len(nrow(s)), function(i) { k <- s$Up[i]; m <- s$Up[i] + s$Down[i]
    if (m == 0) return(c(NA, NA, NA, NA)); w <- wilson(k, m)
    c(k / m, w[1], w[2], if (m >= MIN_SIGN) binom.test(k, m, 0.5)$p.value else NA) })
  bt <- do.call(rbind, bt)
  s$Prop_up <- bt[, 1]; s$Prop_up_L <- bt[, 2]; s$Prop_up_U <- bt[, 3]; s$Sign_test_P <- bt[, 4]
  s$Analysis <- label
  STRATA %>% left_join(s, by = "Stratum") %>% mutate(across(c(Datasets, Studies, Up, Down, Mixed_any, Mixed, Null, Nonlinear, Standard_reliability, High_RoB), ~ ifelse(is.na(.), 0, .)),
                                                     Analysis = label)
}
dv_main <- dataset_votes(V, "dataset")
main <- summ(dv_main, "Primary: dataset as the unit")
# strata with a pooled meta-analysis (shown in Figure 3B)
main$In_meta <- main$Stratum %in% c("E1b", "E2")

# ---------------------------------------------------------------------------
# 3. Sensitivity analyses
# ---------------------------------------------------------------------------
sens <- bind_rows(
  main,
  summ(dataset_votes(V, "study"), "Study as the unit (datasets shared by several studies not combined)"),
  summ(dataset_votes(V %>% filter(Reliability == "标准")), "Standard reliability only"),
  summ(dataset_votes(V %>% filter(!grepl("^E", Stratum_v16) | Outcome_tier_v16 == "3")), "Environmental strata: ARG absolute abundance only (tier 3)"),
  # adjustment is classified for clinical results only (environmental results are mostly bivariate correlations or group comparisons);
  # the analysis is therefore restricted to clinical strata, and other strata are marked not applicable (Datasets = NA)
  summ(dataset_votes(V %>% filter(grepl("^C", Stratum_v16), !is.na(Adjusted_model), !grepl("^Unadjusted", Adjusted_model))), "Clinical strata: excluding unadjusted estimates") %>%
    mutate(across(c(Datasets, Studies, Up, Down, Mixed_any, Mixed, Null, Nonlinear, Standard_reliability, High_RoB), ~ ifelse(grepl("^C", Stratum), ., NA))),
  summ(dataset_votes(V %>% filter(RoB_hydro != "High")), "Excluding studies at high risk of bias"),
  summ(dataset_votes(V %>% filter(Direction_v16 != "◄►" | Mixed_subtype == "Mixed")), "Excluding Null and Nonlinear results"),
  summ(dataset_votes(V %>% filter(Coder_verified == "Yes")), "Rows verified against the full text only"))
cat("\n==== Primary vote count (DRAFT coding:", DRAFT, ") ====\n")
print(main %>% transmute(Stratum, Datasets, Studies, Up, Down, Mixed = Mixed_any, Prop_up = round(Prop_up, 2),
                         CI = ifelse(is.na(Prop_up_L), "", paste(round(Prop_up_L, 2), round(Prop_up_U, 2))), P = signif(Sign_test_P, 3)), row.names = FALSE)

# ---------------------------------------------------------------------------
# 4. Output
# ---------------------------------------------------------------------------
wb <- createWorkbook()
info <- data.frame(Item = c("Coding workbook", "Run time", "Counted rows", "Rows verified against the paper", "Status", "Sign test", "Proportion CI"),
                   Value = c(basename(XL), format(Sys.time()), nrow(V), sum(V$Coder_verified == "Yes"),
                             if (DRAFT) "DRAFT: some counted rows neither re-checked nor confirmed" else "All counted rows re-checked or confirmed by the author",
                             paste("Two-sided exact binomial test of up vs down votes (H0: pi = 0.5), shown when up + down >=", MIN_SIGN),
                             "Wilson 95% CI"))
for (sh in list(list("Info", info), list("Stratum_summary", main), list("Dataset_votes", dv_main),
                list("Sensitivity", sens), list("Checks", checks),
                list("Counted_rows", V %>% select(Row_ID, Ref_No, Study, Stratum_v16, Dataset_ID, Outcome_tier_v16, Direction_v16, Mixed_subtype,
                                                  Outcomes_supporting, Outcomes_total, Reliability, RoB_hydro, Adjusted_model, Coder_verified, Author_confirmed)))) {
  addWorksheet(wb, sh[[1]]); writeData(wb, sh[[1]], sh[[2]]); freezePane(wb, sh[[1]], firstRow = TRUE) }
saveWorkbook(wb, file.path(OUT_DIR, "02_SWiM_results.xlsx"), overwrite = TRUE)
cat("\nSaved:", file.path(OUT_DIR, "02_SWiM_results.xlsx"), "\n")
sink()
