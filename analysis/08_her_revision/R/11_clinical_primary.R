#!/usr/bin/env Rscript
# HER revision -- primary clinical analysis (revised design; see her_core.R).
# Reports, for the first-class initiator cohort with time zero at first dispensing:
#   cohort flow; baseline balance (unweighted / stabilized IPTW); weight diagnostics;
#   12- and 24-month cumulative incidence and risk differences (stabilized IPTW x
#   interval IPCW, composite weight truncated at the 1st/99th percentiles) with
#   percentile bootstrap CIs (PS and IPCW models re-estimated in every replicate;
#   env HER_CLIN_B, default 1000); secondary IPTW x IPCW Cox hazard ratios.
# Usage (worktree root): Rscript analysis/08_her_revision/R/11_clinical_primary.R
# Env: HER_COHORT (first_class|single_class), HER_CLEAN (days), HER_DESIGN (A|D), HER_TAG.

source("analysis/08_her_revision/R/her_core.R")
B <- as.integer(Sys.getenv("HER_CLIN_B", "1000"))
COHORT <- Sys.getenv("HER_COHORT", "first_class")
CLEAN <- as.integer(Sys.getenv("HER_CLEAN", "7"))
DESIGN <- Sys.getenv("HER_DESIGN", "A")
TAG <- Sys.getenv("HER_TAG", "primary")
out <- function(x, f) write_utf8_csv(x, file.path(REV_TAB, paste0("clin_", TAG, "_", f, ".csv")))

S <- her_setup()
co <- build_cohort(S$pl_all, S$epi, CLEAN, COHORT, DESIGN)
pat <- co$pat
message(sprintf("Cohort %s / design %s / clean %d: GLP-1RA %d, SGLT2i %d",
                COHORT, DESIGN, CLEAN, sum(pat$exposure == 1L), sum(pat$exposure == 0L)))
out(co$flow, "flow")

# ---- weights and balance -----------------------------------------------------
iptw <- fit_iptw(pat)
w <- iptw$raw
bal <- balance_table(pat, iptw)
out(bal, "balance")
desc_vars <- c(baseline_covariates()[!baseline_covariates() %in% c("ins_f", "hosp_f")])
desc <- dplyr::bind_rows(lapply(desc_vars, function(v) {
  x <- as.numeric(pat[[v]]); g1 <- pat$exposure == 1L; g0 <- !g1
  bin <- all(x %in% c(0, 1), na.rm = TRUE)
  tibble::tibble(variable = v, type = ifelse(bin, "binary", "continuous"),
                 glp_n = sum(x[g1], na.rm = TRUE), sglt_n = sum(x[g0], na.rm = TRUE),
                 glp_mean = mean(x[g1], na.rm = TRUE), sglt_mean = mean(x[g0], na.rm = TRUE),
                 glp_sd = stats::sd(x[g1], na.rm = TRUE), sglt_sd = stats::sd(x[g0], na.rm = TRUE),
                 glp_median = stats::median(x[g1], na.rm = TRUE), sglt_median = stats::median(x[g0], na.rm = TRUE),
                 glp_q1 = stats::quantile(x[g1], .25, na.rm = TRUE), glp_q3 = stats::quantile(x[g1], .75, na.rm = TRUE),
                 sglt_q1 = stats::quantile(x[g0], .25, na.rm = TRUE), sglt_q3 = stats::quantile(x[g0], .75, na.rm = TRUE),
                 glp_mean_w = weighted.mean(x[g1], w[g1], na.rm = TRUE), sglt_mean_w = weighted.mean(x[g0], w[g0], na.rm = TRUE),
                 smd_unweighted = compute_smd(x, pat$exposure), smd_weighted = compute_smd(x, pat$exposure, w))
}))
# Factor levels are written as codes (ins_f: ins_1/ins_2 follow factor() order of the
# insurance-type labels; hosp_f: hospital level 1/2/3) to avoid non-ASCII labels in CSV.
fac <- dplyr::bind_rows(lapply(c("ins_f", "hosp_f"), function(v) {
  lv <- sort(unique(as.character(pat[[v]])))
  dplyr::bind_rows(lapply(lv, function(l) {
    x <- as.numeric(as.character(pat[[v]]) == l); g1 <- pat$exposure == 1L
    tibble::tibble(variable = paste0(v, "=", l), type = "level", glp_n = sum(x[g1]), sglt_n = sum(x[!g1]),
                   glp_mean = mean(x[g1]), sglt_mean = mean(x[!g1]),
                   glp_mean_w = weighted.mean(x[g1], w[g1]), sglt_mean_w = weighted.mean(x[!g1], w[!g1]),
                   smd_unweighted = compute_smd(x, pat$exposure), smd_weighted = compute_smd(x, pat$exposure, w))
  }))
}))
mii_cat <- cut(pat$mii_score, c(-Inf, 0, 9, Inf), labels = c("mild_0", "moderate_1_9", "severe_ge10"))
mii <- dplyr::bind_rows(lapply(levels(mii_cat), function(l) {
  x <- as.numeric(mii_cat == l); g1 <- pat$exposure == 1L
  tibble::tibble(variable = paste0("mii_category=", l), type = "level", glp_n = sum(x[g1]), sglt_n = sum(x[!g1]),
                 glp_mean = mean(x[g1]), sglt_mean = mean(x[!g1]),
                 glp_mean_w = weighted.mean(x[g1], w[g1]), sglt_mean_w = weighted.mean(x[!g1], w[!g1]),
                 smd_unweighted = compute_smd(x, pat$exposure), smd_weighted = compute_smd(x, pat$exposure, w))
}))
extra <- dplyr::bind_rows(lapply(c("idx_n_claims", "drug_claim_inpatient"), function(v) {
  x <- as.numeric(if (v == "idx_n_claims") pat[[v]] > 1 else pat[[v]] == 1); g1 <- pat$exposure == 1L
  tibble::tibble(variable = ifelse(v == "idx_n_claims", "index_episode_extended_by_contiguous_stay",
                                   "first_dispensing_in_inpatient_claim"), type = "descriptive",
                 glp_n = sum(x[g1], na.rm = TRUE), sglt_n = sum(x[!g1], na.rm = TRUE),
                 glp_mean = mean(x[g1], na.rm = TRUE), sglt_mean = mean(x[!g1], na.rm = TRUE),
                 glp_mean_w = weighted.mean(x[g1], w[g1], na.rm = TRUE), sglt_mean_w = weighted.mean(x[!g1], w[!g1], na.rm = TRUE),
                 smd_unweighted = compute_smd(x, pat$exposure), smd_weighted = compute_smd(x, pat$exposure, w))
}))
out(dplyr::bind_rows(desc, fac, mii, extra), "baseline_table")
wd <- tibble::tibble(n_glp = sum(pat$exposure == 1L), n_sglt = sum(pat$exposure == 0L),
                     w_min = min(w), w_p1 = stats::quantile(w, .01), w_p99 = stats::quantile(w, .99), w_max = max(w),
                     ess_total = ess(w), ess_glp = ess(w[pat$exposure == 1L]), ess_sglt = ess(w[pat$exposure == 0L]),
                     max_abs_smd_weighted = max(abs(bal$smd_iptw_raw), na.rm = TRUE),
                     n_abs_smd_gt_010 = sum(abs(bal$smd_iptw_raw) > 0.10, na.rm = TRUE))
out(wd, "weight_diagnostics")

# ---- hazard ratios (secondary) ----------------------------------------------
hr <- dplyr::bind_rows(lapply(seq_len(nrow(HORIZON_SPECS)), function(i)
  dplyr::bind_rows(lapply(seq_len(nrow(OUTCOMES)), function(j)
    fit_hr_delayed(pat, OUTCOMES$outcome[j], OUTCOMES$day_var[j], HORIZON_SPECS[i, ], iptw)))))
out(hr, "hazard_ratios")

# ---- cumulative incidence and risk differences --------------------------------
ci_fun <- function(dat, ww) {
  dplyr::bind_rows(lapply(seq_len(nrow(OUTCOMES)), function(j)
    weighted_cuminc(dat, ww, OUTCOMES$day_var[j]) %>% dplyr::mutate(outcome = OUTCOMES$outcome[j])))
}
pt <- ci_fun(pat, w) %>% tidyr::pivot_wider(names_from = arm, values_from = cuminc) %>%
  dplyr::mutate(rd = GLP1RA - SGLT2I)
reps <- NULL
if (B > 0L) {
  set.seed(20261130)
  reps <- dplyr::bind_rows(lapply(seq_len(B), function(b) {
    if (b %% 200 == 0) message("clinical bootstrap ", b)
    bs <- bootstrap_patient_level(pat)
    tryCatch(ci_fun(bs, fit_iptw(bs)$raw) %>% dplyr::mutate(b = b), error = function(e) NULL)
  })) %>% tidyr::pivot_wider(names_from = arm, values_from = cuminc) %>% dplyr::mutate(rd = GLP1RA - SGLT2I)
  out(reps, "cuminc_bootstrap_replicates")
  pt <- pt %>% dplyr::left_join(reps %>% dplyr::group_by(outcome, horizon_days) %>% dplyr::summarise(
    n_rep = dplyr::n(),
    glp_lcl = stats::quantile(GLP1RA, .025), glp_ucl = stats::quantile(GLP1RA, .975),
    sglt_lcl = stats::quantile(SGLT2I, .025), sglt_ucl = stats::quantile(SGLT2I, .975),
    rd_lcl = stats::quantile(rd, .025), rd_ucl = stats::quantile(rd, .975), .groups = "drop"),
    by = c("outcome", "horizon_days"))
}
out(pt, "cuminc")

# crude counts within 12 months
crude <- dplyr::bind_rows(lapply(seq_len(nrow(OUTCOMES)), function(j) {
  v <- OUTCOMES$day_var[j]
  ev <- !is.na(pat[[v]]) & pat[[v]] <= pmin(365, pat$follow_end_day) & pat[[v]] > pat$entry_day
  tibble::tibble(outcome = OUTCOMES$outcome[j], events_glp_12m = sum(ev & pat$exposure == 1L),
                 events_sglt_12m = sum(ev & pat$exposure == 0L))
}))
out(crude, "crude_events_12m")

options(width = 200)
print(as.data.frame(co$flow)); print(as.data.frame(wd))
print(as.data.frame(hr %>% dplyr::select(outcome, horizon_months, n_glp, n_sglt, events_glp, events_sglt, hr, ci_low, ci_high, p_value)))
print(as.data.frame(pt %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4)))))
