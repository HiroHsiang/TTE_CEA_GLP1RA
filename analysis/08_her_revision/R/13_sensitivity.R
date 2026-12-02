#!/usr/bin/env Rscript
# HER revision -- sensitivity analyses for the revised design (point estimates).
# Each variant reports: sample size, balance, 12-month IPTW-weighted risk differences,
# 12-month IPTW x IPCW Cox HRs (robust CI) and the 12-month joint CEA point estimate.
# Variants change one element relative to the primary analysis (her_core.R):
#   weighting/model : IPTW only (no IPCW); composite truncation 2.5/97.5; entropy balancing on all covariates; 1:1 PS matching
#                     (caliper 0.2 SD of logit PS); hdPS (42 covariates + 60 empirical codes)
#   design/outcome  : single-class cohort; 30-day clean period; discharge time zero;
#                     per-protocol (censor at opposite-class initiation, IPCW; clinical only);
#                     MACE-4 with a claims-inactivity death proxy
#   severity proxy  : MII without billing components; + flexible (spline) index LOS and cost
#   economic        : utility decrement -/+10%; time-since-stroke utility structure;
#                     proxy death as an absorbing zero-utility state (structural CEA)
# Usage: Rscript analysis/08_her_revision/R/13_sensitivity.R

source("analysis/08_her_revision/R/her_core.R")
S <- her_setup(horizon_quarters = "8,4", discount_rates = "0,0.045,0.05")
BASE42 <- baseline_covariates()

sev <- rd_csv("index_severity.csv") %>%
  dplyr::transmute(pid, index_los_n = as.numeric(index_los), log_idx_cost = log1p(pmax(as.numeric(index_total_cost), 0)),
                   mii_nobill = as.numeric(mii_score) - as.integer(as.numeric(index_los) >= 14) - as.integer(as.numeric(cost_q4) == 4))
disp <- rd_csv("target_dispensing_post_discharge.csv") %>% dplyr::mutate(disp_date = ymd(claim_dt))
hdps_long <- utils::read.csv(file.path(PIPE07, "input", "t1_hdps_same_cohort_candidates_long.csv"),
                             stringsAsFactors = FALSE, na.strings = c("", "NA", "\\N")) %>%
  dplyr::filter(!is.na(code)) %>%
  dplyr::transmute(pid, var = paste0("hd_", source, "_", gsub("[^A-Za-z0-9]", "_", code))) %>% dplyr::distinct()

ORIG <- mget(c("fit_iptw", "fit_ipcw", "fit_common_ipcw", "baseline_covariates", "TRIM_PROBS",
               "add_qaly_health_state_days", "UTILITY_STABLE", "UTILITY_ACUTE_RECURRENT",
               "UTILITY_CHRONIC_RECURRENT", "CONFIRMED_DEATH_DAY_COL"), envir = globalenv())
restore <- function() for (n in names(ORIG)) assign(n, ORIG[[n]], envir = globalenv())
setg <- function(...) { a <- list(...); for (n in names(a)) assign(n, a[[n]], envir = globalenv()) }

ps_weights <- function(dat, covs, method = "glm") {
  f <- stats::as.formula(paste("exposure ~", paste(covs, collapse = " + ")))
  if (method == "ebal") {
    w <- WeightIt::weightit(f, data = dat, method = "ebal", estimand = "ATE", maxit = 5000)$weights
    w <- w / mean(w)
  } else {
    w <- WeightIt::weightit(f, data = dat, method = "glm", estimand = "ATE", stabilize = TRUE)$weights
  }
  tw <- trim_weights(w)
  list(raw = w, effectiveness_trimmed = tw$weights, effectiveness_trim_lo = tw$trim_lo, effectiveness_trim_hi = tw$trim_hi)
}
varying <- function(dat, covs) covs[vapply(covs, function(v) {
  x <- dat[[v]]; if (is.null(x)) return(TRUE); if (is.factor(x)) return(TRUE)
  stats::var(x[dat$exposure == 1L]) > 0 && stats::var(x[dat$exposure == 0L]) > 0
}, logical(1))]

greedy_match <- function(dat, covs, caliper_sd = 0.2) {
  fit <- stats::glm(stats::as.formula(paste("exposure ~", paste(covs, collapse = " + "))),
                    data = dat, family = stats::binomial())
  lp <- stats::predict(fit, type = "link"); cal <- caliper_sd * stats::sd(lp)
  tr <- which(dat$exposure == 1L); ct <- which(dat$exposure == 0L)
  tr <- tr[order(-lp[tr])]; used <- rep(FALSE, length(ct)); keep <- integer(0)
  for (i in tr) {
    d <- abs(lp[ct] - lp[i]); d[used] <- Inf; j <- which.min(d)
    if (length(j) && d[j] <= cal) { used[j] <- TRUE; keep <- c(keep, i, ct[j]) }
  }
  dat[sort(keep), , drop = FALSE]
}

add_hdps <- function(dat, k = 60L) {
  cand <- hdps_long %>% dplyr::filter(pid %in% dat$pid)
  wide <- cand %>% dplyr::mutate(x = 1L) %>% tidyr::pivot_wider(names_from = var, values_from = x, values_fill = 0L)
  d <- dat %>% dplyr::select(pid, exposure, event_maceh_day, follow_end_day) %>% dplyr::left_join(wide, by = "pid")
  vars <- setdiff(names(wide), "pid")
  for (v in vars) d[[v]] <- dplyr::coalesce(d[[v]], 0L)
  ev <- as.integer(!is.na(d$event_maceh_day) & d$event_maceh_day <= pmin(365, d$follow_end_day))
  or2 <- function(x, y) ((sum(x & y) + .5) * (sum(!x & !y) + .5)) / ((sum(x & !y) + .5) * (sum(!x & y) + .5))
  sc <- dplyr::bind_rows(lapply(vars, function(v) {
    x <- d[[v]] == 1L
    if (sum(x) < 10 || sum(x & d$exposure == 1L) < 3 || sum(x & d$exposure == 0L) < 3) return(NULL)
    p <- mean(x)
    tibble::tibble(var = v, score = abs(log(or2(x, d$exposure == 1L))) * abs(log(or2(x, ev == 1L))) * p * (1 - p))
  })) %>% dplyr::arrange(dplyr::desc(score)) %>% dplyr::slice_head(n = k)
  list(data = dat %>% dplyr::left_join(d[, c("pid", sc$var)], by = "pid"), vars = sc$var)
}

proxy_death_day <- function(pat) {
  # Claims-inactivity proxy: last claim within 365 days after time zero followed by
  # >= 180 days without any claim (all within data coverage); proxy day = last claim + 1.
  cl <- S$ci$claims %>% dplyr::select(pid, claim_date) %>%
    dplyr::inner_join(pat %>% dplyr::select(pid, anchor_offset) %>%
                        dplyr::left_join(S$ci$dates, by = "pid"), by = "pid") %>%
    dplyr::mutate(t0 = discharge + anchor_offset, d = as.numeric(claim_date - t0)) %>% dplyr::filter(d > 0)
  last12 <- cl %>% dplyr::filter(d <= 365) %>% dplyr::group_by(pid) %>% dplyr::summarise(last = max(d), .groups = "drop")
  nxt <- cl %>% dplyr::inner_join(last12, by = "pid") %>% dplyr::filter(d > last) %>%
    dplyr::group_by(pid) %>% dplyr::summarise(next_d = min(d), .groups = "drop")
  pat %>% dplyr::select(pid, follow_end_day) %>% dplyr::left_join(last12, by = "pid") %>%
    dplyr::left_join(nxt, by = "pid") %>%
    dplyr::mutate(last = dplyr::coalesce(last, 0),
                  gap_ok = (is.na(next_d) | next_d - last >= 180) & (last + 180 <= follow_end_day),
                  proxy_death_day = dplyr::if_else(gap_ok, last + 1, NA_real_)) %>%
    dplyr::select(pid, proxy_death_day)
}

# Alternative utility structure (Zhou 2023 pooled values by time since most recent stroke).
UBANDS <- tibble::tibble(lo = c(0, 30, 90, 365.25, 730.5), hi = c(30, 90, 365.25, 730.5, Inf),
                         u = c(0.42, 0.55, 0.65, 0.60, 0.67))
u_int <- function(a, b) {  # integral of utility over clock days [a, b), vectorised
  out <- 0
  for (k in seq_len(nrow(UBANDS))) out <- out + pmax(0, pmin(b, UBANDS$hi[k]) - pmax(a, UBANDS$lo[k])) * UBANDS$u[k]
  out
}
qaly_time_since_stroke <- function(panel) {
  p <- ORIG$add_qaly_health_state_days(panel)
  s <- p$interval_start_day; e <- p$state_end_day; sd <- p$stroke_day; off <- p$stroke_offset
  pre_e <- pmin(e, sd); post_s <- pmax(s, sd)
  q <- u_int(s + off, pmax(pre_e, s) + off) + dplyr::if_else(e > post_s, u_int(post_s - sd, e - sd), 0)
  p$qaly_observed <- q / 365.25
  p$qaly_prorated <- p$qaly_observed / p$observed_fraction_safe
  p
}

run_variant <- function(id, label, cohort = "first_class", clean = 7L, design = "A", ps = "glm",
                        covs = BASE42, ipcw_covs = BASE42, ipcw = TRUE, trim = c(0.01, 0.99),
                        pp = FALSE, mace4 = FALSE, cea = TRUE, util = NULL, util_time = FALSE,
                        death_absorbing = FALSE) {
  message("== ", id, " ", label)
  on.exit(restore(), add = TRUE)
  co <- build_cohort(S$pl_all, S$epi, clean, cohort, design)
  pat <- co$pat %>% dplyr::left_join(sev, by = "pid")
  setg(TRIM_PROBS = trim, baseline_covariates = function() ipcw_covs)
  if (ps == "hdps") { h <- add_hdps(pat); pat <- h$data; covs <- c(covs, h$vars) }
  if (ps == "psm") pat <- greedy_match(pat, covs)
  # Logistic PS uses the covariate set exactly as specified (as in the primary analysis);
  # entropy balancing drops binaries with zero prevalence in either arm (cannot be balanced).
  wfun <- switch(ps,
    psm = function(dat) list(raw = rep(1, nrow(dat)), effectiveness_trimmed = rep(1, nrow(dat)),
                             effectiveness_trim_lo = 1, effectiveness_trim_hi = 1),
    ebal = function(dat) ps_weights(dat, varying(dat, covs), "ebal"),
    function(dat) ps_weights(dat, covs, "glm"))
  setg(fit_iptw = wfun)
  if (!ipcw) {
    setg(fit_ipcw = function(panel) panel %>% dplyr::mutate(ipcw_for_cox = 1),
         fit_common_ipcw = function(panel) panel %>% dplyr::mutate(ipcw_for_cea = 1, composite_raw = iptw_raw))
  }
  if (pp) {
    sw <- disp %>% dplyr::inner_join(pat %>% dplyr::select(pid, exposure, anchor_offset) %>%
                                       dplyr::left_join(S$ci$dates, by = "pid"), by = "pid") %>%
      dplyr::mutate(opp = (exposure == 1L & drug_class == "SGLT2I") | (exposure == 0L & drug_class == "GLP1RA"),
                    d = as.numeric(disp_date - (discharge + anchor_offset))) %>%
      dplyr::filter(opp, d > 0) %>% dplyr::group_by(pid) %>% dplyr::summarise(switch_day = min(d), .groups = "drop")
    pat <- pat %>% dplyr::left_join(sw, by = "pid") %>%
      dplyr::mutate(n_switch = !is.na(switch_day) & switch_day < follow_end_day,
                    follow_end_day = pmin(follow_end_day, dplyr::coalesce(switch_day, Inf)))
  }
  if (mace4 || death_absorbing) {
    pat <- pat %>% dplyr::left_join(proxy_death_day(pat), by = "pid")
    if (mace4) pat <- pat %>% dplyr::mutate(event_maceh_day = suppressWarnings(pmin(event_maceh_day, proxy_death_day, na.rm = TRUE)))
  }
  pat <- pat %>% dplyr::filter(follow_end_day > entry_day)
  iptw <- fit_iptw(pat); w <- iptw$raw
  bal <- balance_table(pat, list(raw = w))
  res <- tibble::tibble(id = id, label = label, n_glp = sum(pat$exposure == 1L), n_sglt = sum(pat$exposure == 0L),
                        ess_glp = ess(w[pat$exposure == 1L]),
                        max_abs_smd = max(abs(bal$smd_iptw_raw), na.rm = TRUE),
                        n_switch_censored = if (pp) sum(pat$n_switch) else NA_integer_)
  hs <- HORIZON_SPECS[1, ]
  for (o in list(c("stroke", "event_stroke_recur_day"), c("maceh", "event_maceh_day"))) {
    h <- fit_hr_delayed(pat, o[1], o[2], hs, iptw)
    res[[paste0("hr_", o[1])]] <- h$hr; res[[paste0("hr_", o[1], "_lcl")]] <- h$ci_low; res[[paste0("hr_", o[1], "_ucl")]] <- h$ci_high
    if (!pp) {
      ci <- weighted_cuminc(pat, w, o[2], 365)
      res[[paste0("risk_", o[1], "_glp")]] <- ci$cuminc[ci$arm == "GLP1RA"]
      res[[paste0("risk_", o[1], "_sglt")]] <- ci$cuminc[ci$arm == "SGLT2I"]
    }
  }
  if (cea) {
    if (!is.null(util)) setg(UTILITY_ACUTE_RECURRENT = util[1], UTILITY_CHRONIC_RECURRENT = util[2])
    co2 <- co; co2$pat <- pat
    panel <- build_cost_panel(co2, S$ci, S$epi$lsh_class, 730L)
    if (util_time) {
      off <- pat %>% dplyr::left_join(S$epi$dates %>% dplyr::select(pid, index_adm, discharge), by = "pid") %>%
        dplyr::transmute(pid, stroke_offset = as.numeric(discharge - index_adm) + 1 + anchor_offset)
      panel <- panel %>% dplyr::left_join(off, by = "pid")
      setg(add_qaly_health_state_days = qaly_time_since_stroke)
    }
    if (death_absorbing) {
      dd <- pat %>% dplyr::filter(!is.na(proxy_death_day)) %>% dplyr::pull(pid)
      # proxy deaths are followed to the horizon in the absorbing (zero-utility) state
      panel <- panel %>% dplyr::mutate(
        observed_days_in_interval = dplyr::if_else(pid %in% dd, planned_days_in_interval, observed_days_in_interval),
        observed_fraction_in_interval = dplyr::if_else(pid %in% dd, 1, observed_fraction_in_interval),
        is_observed_interval = dplyr::if_else(pid %in% dd, 1L, is_observed_interval),
        censored_interval = dplyr::if_else(pid %in% dd, 0L, censored_interval))
      pat <- pat %>% dplyr::mutate(confirmed_death_day = proxy_death_day)
      setg(CONFIRMED_DEATH_DAY_COL = "confirmed_death_day")
    }
    p <- prepare_cea_panel(panel, pat, iptw) %>% coerce_cost_columns() %>% fit_common_ipcw()
    pt <- combine_cost_qaly(estimate_all_costs_joint(p), estimate_all_qaly(p)$results)
    g <- function(cn, col) pt[[col]][pt$cost_name == cn & pt$horizon_quarters == 4 & abs(pt$discount_rate) < 1e-9][1]
    res <- res %>% dplyr::mutate(
      cost_glp = g("primary_disease_relevant_total", "glp1ra_cumulative_mean_cost"),
      cost_sglt = g("primary_disease_relevant_total", "sglt2i_cumulative_mean_cost"),
      d_cost = g("primary_disease_relevant_total", "incremental_cost_glp1ra_minus_sglt2i"),
      d_cost_payer = g("primary_payer_proxy", "incremental_cost_glp1ra_minus_sglt2i"),
      d_cost_allcause = g("all_cause_total", "incremental_cost_glp1ra_minus_sglt2i"),
      qaly_glp = g("primary_disease_relevant_total", "glp1ra_cumulative_mean_qaly"),
      qaly_sglt = g("primary_disease_relevant_total", "sglt2i_cumulative_mean_qaly"),
      d_qaly = g("primary_disease_relevant_total", "incremental_qaly_glp1ra_minus_sglt2i"),
      nmb = g("primary_disease_relevant_total", "incremental_net_benefit"),
      quadrant = g("primary_disease_relevant_total", "quadrant"))
  }
  res
}

V <- list(
  list("S00", "Primary analysis"),
  list("S01", "IPTW only (no IPCW)", ipcw = FALSE),
  list("S02", "Composite weight truncation 2.5th/97.5th percentiles", trim = c(0.025, 0.975)),
  list("S04", "Entropy balancing on all covariates", ps = "ebal"),
  list("S05", "1:1 propensity-score matching (caliper 0.2 SD)", ps = "psm"),
  list("S06", "High-dimensional PS (42 + 60 empirical codes)", ps = "hdps"),
  list("S07", "MII without billing components", covs = c(setdiff(BASE42, "mii_score"), "mii_nobill")),
  list("S08", "MII without billing + spline index LOS and cost",
       covs = c(setdiff(BASE42, "mii_score"), "mii_nobill", "splines::ns(index_los_n, df = 3)", "splines::ns(log_idx_cost, df = 3)")),
  list("S09", "Single-class initiator cohort", cohort = "single_class"),
  list("S10", "30-day clean period", clean = 30L),
  list("S11", "Discharge time zero (original design, revised outcomes)", design = "D"),
  list("S12", "Per-protocol: censor at opposite-class initiation (IPCW)", pp = TRUE, cea = FALSE),
  list("S13", "MACE-4 incl. claims-inactivity death proxy", mace4 = TRUE, cea = FALSE),
  list("E01", "Utility decrement -10%", util = c(0.65 - 0.9 * 0.23, 0.65 - 0.9 * 0.10)),
  list("E02", "Utility decrement +10%", util = c(0.65 - 1.1 * 0.23, 0.65 - 1.1 * 0.10)),
  list("E03", "Time-since-stroke utility structure (Zhou 2023)", util_time = TRUE),
  list("E04", "Proxy death as absorbing zero-utility state", death_absorbing = TRUE)
)
res <- dplyr::bind_rows(lapply(V, function(v) do.call(run_variant, c(list(id = v[[1]], label = v[[2]]), v[-(1:2)]))))
write_utf8_csv(res, file.path(REV_TAB, "sens_summary.csv"))
options(width = 250)
print(as.data.frame(res %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4)))))
