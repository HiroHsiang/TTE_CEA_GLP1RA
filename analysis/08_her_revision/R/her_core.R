# HER revision -- shared core for the revised target trial emulation.
#
# Revised design (response to Reviewer 1, comments 1-2 and second comment 8):
#   * Eligible: index acute ischaemic stroke with T2DM, no GLP-1RA/SGLT2i in the
#     prior 12 months, first GLP-1RA or SGLT2i dispensing within 30 days after
#     discharge (cohort table t1_ccw_cohort, n = 1,394).
#   * Time zero = first target-class dispensing. Arm = first dispensed class;
#     later add-on/switch = treatment policy. Same-day dual initiators excluded
#     (first class undefined at time zero).
#   * Eligibility at time zero: no qualifying outcome event on or before time
#     zero and still observable.
#   * Inpatient settlements whose admission is <= 1 day after the previous
#     discharge are merged into one episode. The episode containing the index
#     stroke claim is the index episode (continuations are not outcomes).
#   * Outcome episode: starts after the index episode end + CLEAN_DAYS (7);
#     event date = episode admission date. Patients enter the risk set at the
#     end of the clean period if that is later than time zero (delayed entry).
#   * Administrative end 2024-12-31 (the clinical input truncated follow-up at
#     the old first MACE-H event; follow-up is rebuilt here).
#
# This file sources the published pipeline functions:
#   07/25_t1_single_class_initiator_iptw_ipcw.R  (clinical IPTW x IPCW Cox)
#   07/28 -> 14 -> 13                            (joint CEA estimator, QALY, bootstrap)
# Call her_setup() once; it returns the analysis cohort, panels and helpers.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "tibble", "survival", "WeightIt")) library(pkg, character.only = TRUE)
})

PIPE07 <- "analysis/07_t1_glp1ra_vs_sglt2i"
REV_DIR <- "analysis/08_her_revision"
REV_DATA <- file.path(REV_DIR, "data")
REV_TAB <- file.path(REV_DIR, "outputs", "tables")
dir.create(REV_TAB, recursive = TRUE, showWarnings = FALSE)

MERGE_GAP_DAYS <- 1L
ADMIN_END <- as.Date("2024-12-31")
EVENT_VARS <- c("event_maceh_day", "event_stroke_recur_day", "event_mi_day",
                "event_hhf_day", "event_hemorrhagic_stroke_day")

ymd <- function(x) as.Date(as.character(x), format = "%Y%m%d")
write_utf8_csv <- function(df, path) {
  utils::write.table(df, file = path, sep = ",", row.names = FALSE, col.names = TRUE,
                     quote = TRUE, qmethod = "double", fileEncoding = "UTF-8")
}
rd_csv <- function(f) utils::read.csv(file.path(REV_DATA, f), stringsAsFactors = FALSE, encoding = "UTF-8")

# ---------------------------------------------------------------------------
# Inpatient episodes
# ---------------------------------------------------------------------------
build_episodes <- function() {
  cl <- rd_csv("inpatient_claims.csv") %>%
    dplyr::mutate(
      settle = ymd(settle_dt),
      los_n = suppressWarnings(as.numeric(los)),
      los_n = dplyr::if_else(is.na(los_n) | los_n < 1, 1, los_n),
      adm = settle - los_n + 1
    ) %>%
    dplyr::arrange(pid, adm, settle) %>%
    dplyr::group_by(pid) %>%
    dplyr::mutate(run_end = cummax(as.numeric(settle)), prev_end = dplyr::lag(run_end),
                  ep_id = cumsum(is.na(prev_end) | as.numeric(adm) > prev_end + MERGE_GAP_DAYS)) %>%
    dplyr::ungroup()

  ep <- cl %>%
    dplyr::group_by(pid, ep_id) %>%
    dplyr::summarise(ep_start = min(adm), ep_end = max(settle), has_index = max(is_index),
                     n_claims = dplyr::n(), n_hosp = dplyr::n_distinct(hosp_code),
                     f_stroke = max(f_stroke), f_mi = max(f_mi), f_hhf = max(f_hhf), f_hem = max(f_hem),
                     .groups = "drop")
  idx <- ep %>% dplyr::filter(has_index == 1L) %>%
    dplyr::select(pid, idx_ep_id = ep_id, idx_end = ep_end, idx_n_claims = n_claims, idx_n_hosp = n_hosp)
  stopifnot(!anyDuplicated(idx$pid))

  dates <- rd_csv("cohort_dates.csv") %>%
    dplyr::mutate(index_adm = ymd(index_dt), discharge = ymd(index_discharge_dt),
                  glp_init = ymd(glp1ra_init_dt), sglt_init = ymd(sglt2i_init_dt),
                  first_init = ymd(actual_drug_dt)) %>%
    dplyr::left_join(idx, by = "pid") %>%
    dplyr::mutate(idx_end_day = as.numeric(idx_end - discharge),
                  admin_end_day = as.numeric(ADMIN_END - discharge),
                  same_day_dual = !is.na(glp_init) & !is.na(sglt_init) & glp_init == sglt_init)

  out_eps <- ep %>%
    dplyr::inner_join(idx %>% dplyr::select(pid, idx_ep_id, idx_end), by = "pid") %>%
    dplyr::filter(ep_id > idx_ep_id, ep_start > idx_end) %>%
    dplyr::left_join(dates %>% dplyr::select(pid, discharge), by = "pid") %>%
    dplyr::mutate(day = as.numeric(ep_start - discharge), gap_after_idx = as.numeric(ep_start - idx_end))

  # lsh -> outcome-aligned cost class
  lsh_class <- cl %>%
    dplyr::left_join(ep %>% dplyr::select(pid, ep_id, ep_start, has_index, f_stroke, f_mi, f_hhf, f_hem),
                     by = c("pid", "ep_id"), suffix = c("", "_ep")) %>%
    dplyr::left_join(idx %>% dplyr::select(pid, idx_end), by = "pid") %>%
    dplyr::mutate(gap = as.numeric(ep_start - idx_end)) %>%
    dplyr::select(lsh, has_index, f_stroke_ep, f_mi_ep, f_hhf_ep, f_hem_ep, gap)

  list(dates = dates, outcome_eps = out_eps, lsh_class = lsh_class)
}

classify_lsh <- function(lsh_class, clean) {
  lsh_class %>%
    dplyr::mutate(class_aligned = dplyr::case_when(
      has_index == 1L ~ "index_continuation",
      f_stroke_ep == 1L & gap > clean ~ "recurrent_stroke",
      f_stroke_ep == 1L ~ "early_stroke_readmission",
      f_hem_ep == 1L ~ "hemorrhagic_stroke",
      f_mi_ep == 1L ~ "mi",
      f_hhf_ep == 1L ~ "hhf",
      TRUE ~ "noncv_hosp")) %>%
    dplyr::distinct(lsh, class_aligned)
}

event_days <- function(eps, clean) {
  first_day <- function(flag, nm) {
    eps %>% dplyr::filter(.data[[flag]] == 1L, gap_after_idx > clean) %>%
      dplyr::group_by(pid) %>% dplyr::summarise(!!nm := min(day), .groups = "drop")
  }
  Reduce(function(a, b) dplyr::full_join(a, b, by = "pid"), list(
    first_day("f_stroke", "event_stroke_recur_day"), first_day("f_mi", "event_mi_day"),
    first_day("f_hhf", "event_hhf_day"), first_day("f_hem", "event_hemorrhagic_stroke_day"))) %>%
    dplyr::mutate(event_maceh_day = suppressWarnings(pmin(event_stroke_recur_day, event_mi_day,
                                                          event_hhf_day, na.rm = TRUE)))
}

# ---------------------------------------------------------------------------
# Cohort construction (design A = initiation time zero; design D = discharge)
# ---------------------------------------------------------------------------
build_cohort <- function(pl_all, epi, clean = 7L, cohort = c("first_class", "single_class"),
                         design = c("A", "D")) {
  cohort <- match.arg(cohort); design <- match.arg(design)
  d <- pl_all %>% dplyr::left_join(epi$dates %>% dplyr::select(pid, same_day_dual, idx_end_day, admin_end_day,
                                                               idx_n_claims, idx_n_hosp, drug_claim_inpatient),
                                   by = "pid")
  flow <- list(start = c(sum(d$exposure == 1L), sum(d$exposure == 0L)))
  if (cohort == "first_class") {
    flow$excl_same_day_dual <- c(sum(d$same_day_dual & d$exposure == 1L), sum(d$same_day_dual & d$exposure == 0L))
    d <- d %>% dplyr::filter(!same_day_dual)
  } else {
    keep <- d$initiator_class %in% c("GLP1RA_only", "SGLT2I_only")
    flow$excl_30d_dual <- c(sum(!keep & d$exposure == 1L), sum(!keep & d$exposure == 0L))
    d <- d[keep, ] %>% dplyr::mutate(exposure = dplyr::if_else(initiator_class == "GLP1RA_only", 1L, 0L))
  }
  ev <- event_days(epi$outcome_eps, clean)
  d <- d %>% dplyr::select(-dplyr::any_of(c(EVENT_VARS, "event_stroke_any_day"))) %>%
    dplyr::left_join(ev, by = "pid") %>%
    dplyr::mutate(follow_end_day = admin_end_day, entry_day = idx_end_day + clean,
                  actual_drug = dplyr::if_else(exposure == 1L, "GLP1RA", "SGLT2I"),
                  # Post-discharge care-process indicators, measured before time zero
                  # under design A (eligible as baseline covariates; see her_ps_covariates()).
                  idx_extended = as.integer(dplyr::coalesce(idx_n_claims, 1) > 1),
                  init_inpatient = as.integer(dplyr::coalesce(drug_claim_inpatient, 0) == 1))
  if (design == "A") {
    init <- d$discharge_to_t0_days
    pre <- Reduce(`|`, lapply(EVENT_VARS, function(v) !is.na(d[[v]]) & d[[v]] <= init))
    for (v in c(EVENT_VARS, "follow_end_day", "entry_day")) d[[v]] <- d[[v]] - init
    d$entry_day <- pmax(d$entry_day, 0)
    flow$excl_event_on_or_before_t0 <- c(sum(pre & d$exposure == 1L), sum(pre & d$exposure == 0L))
    d$anchor_offset <- init
  } else {
    pre <- rep(FALSE, nrow(d))
    d$anchor_offset <- 0
  }
  nr <- !pre & d$follow_end_day <= d$entry_day
  flow$excl_not_at_risk <- c(sum(nr & d$exposure == 1L), sum(nr & d$exposure == 0L))
  d <- d[!pre & !nr, , drop = FALSE]
  flow$final <- c(sum(d$exposure == 1L), sum(d$exposure == 0L))
  flow_tbl <- tibble::tibble(step = names(flow), glp1ra = vapply(flow, `[`, 0, 1), sglt2i = vapply(flow, `[`, 0, 2))
  list(pat = d, flow = flow_tbl, cohort = cohort, design = design, clean = clean)
}

# ---------------------------------------------------------------------------
# Quarterly cost panel in the published CEA format
# ---------------------------------------------------------------------------
load_cost_inputs <- function(epi) {
  # Staging-window claims (discharge, discharge + 730] plus the extension export
  # (discharge + 730, discharge + 760] needed for a 24-month horizon from first dispensing.
  claims <- dplyr::bind_rows(
    rd_csv("claim_costs.csv") %>% dplyr::mutate(claim_dt = as.character(claim_dt)),
    rd_csv("claim_costs_extension.csv") %>% dplyr::mutate(claim_dt = as.character(claim_dt))
  ) %>% dplyr::mutate(claim_date = ymd(claim_dt))
  stopifnot(!anyDuplicated(claims$lsh))
  num <- setdiff(names(claims), c("pid", "lsh", "claim_dt", "event_hosp_class", "claim_date"))
  for (nm in num) claims[[nm]] <- suppressWarnings(as.numeric(claims[[nm]]))
  loss <- utils::read.csv(file.path(PIPE07, "input", "t1_cea_cost_panel.csv"), stringsAsFactors = FALSE) %>%
    dplyr::distinct(pid, loss_to_followup_dt) %>%
    dplyr::mutate(loss_date = ymd(loss_to_followup_dt)) %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(loss_date = suppressWarnings(min(loss_date, na.rm = TRUE)), .groups = "drop") %>%
    dplyr::mutate(loss_date = dplyr::if_else(is.finite(loss_date), loss_date, as.Date(NA)))
  list(claims = claims, loss = loss, dates = epi$dates %>% dplyr::select(pid, discharge))
}

HOSP_DR <- c("recurrent_stroke", "hemorrhagic_stroke", "mi", "hhf")

build_cost_panel <- function(co, ci, lsh_class, horizon_days = 365L) {
  cuts <- c(0, 91, 183, 274, 365, 456, 548, 639, 730)
  cuts <- cuts[cuts <= horizon_days]
  qgrid <- tibble::tibble(quarter = seq_len(length(cuts) - 1L), interval_start_day = head(cuts, -1),
                          interval_end_day = cuts[-1])
  pat <- co$pat
  cls <- classify_lsh(lsh_class, co$clean)
  claims <- ci$claims %>% dplyr::left_join(cls, by = "lsh") %>%
    dplyr::mutate(cls = dplyr::case_when(is_inpatient != 1 ~ "non_inpatient",
                                         !is.na(class_aligned) ~ class_aligned,
                                         TRUE ~ event_hosp_class))
  base <- pat %>% dplyr::select(pid, actual_drug, anchor_offset) %>%
    dplyr::left_join(ci$dates, by = "pid") %>% dplyr::left_join(ci$loss, by = "pid") %>%
    dplyr::mutate(anchor = discharge + anchor_offset,
                  cea_end = pmin(anchor + horizon_days, ADMIN_END, loss_date, na.rm = TRUE))
  grid <- tidyr::crossing(base, qgrid) %>%
    dplyr::mutate(q_start = anchor + interval_start_day, q_end = anchor + interval_end_day,
                  planned_days_in_interval = interval_end_day - interval_start_day,
                  observed_days_in_interval = pmax(as.numeric(pmin(q_end, cea_end) - q_start), 0),
                  observed_fraction_in_interval = observed_days_in_interval / planned_days_in_interval,
                  is_observed_interval = as.integer(q_start < pmin(q_end, cea_end)),
                  censored_interval = as.integer(!is.na(loss_date) & loss_date < q_end & loss_date > q_start))
  agg <- claims %>%
    dplyr::inner_join(base %>% dplyr::select(pid, anchor, cea_end), by = "pid") %>%
    dplyr::mutate(d = as.numeric(claim_date - anchor)) %>%
    dplyr::filter(d > 0, d <= horizon_days, claim_date <= cea_end) %>%
    dplyr::mutate(quarter = findInterval(d, cuts, left.open = TRUE)) %>%
    dplyr::group_by(pid, quarter) %>%
    dplyr::summarise(
      study_drug_total_cost = sum(study_drug_total_cost),
      other_antidiabetic_total_cost = sum(other_antidiabetic_total_cost),
      cv_prevention_drug_total_cost = sum(cv_prevention_drug_total_cost),
      drug_self = sum(study_drug_self_paid_cost + other_antidiabetic_self_paid_cost + cv_prevention_drug_self_paid_cost),
      drug_txn = sum(study_drug_transaction_cost + other_antidiabetic_transaction_cost + cv_prevention_drug_transaction_cost),
      recurrent_stroke_hosp_total_cost = sum(all_cause_total_cost[cls == "recurrent_stroke"]),
      hemorrhagic_stroke_hosp_total_cost = sum(all_cause_total_cost[cls == "hemorrhagic_stroke"]),
      mi_hosp_total_cost = sum(all_cause_total_cost[cls == "mi"]),
      hhf_hosp_total_cost = sum(all_cause_total_cost[cls == "hhf"]),
      early_stroke_readmission_total_cost = sum(all_cause_total_cost[cls == "early_stroke_readmission"]),
      index_continuation_total_cost = sum(all_cause_total_cost[cls == "index_continuation"]),
      hosp_dr_payer = sum(all_cause_payer_cost[cls %in% HOSP_DR]),
      hosp_dr_self = sum(all_cause_self_paid_cost[cls %in% HOSP_DR]),
      noncv_hosp_total_cost = sum(all_cause_total_cost[cls == "noncv_hosp"]),
      all_cause_outpatient_total_cost = sum(all_cause_total_cost[is_outpatient == 1]),
      all_cause_total_cost = sum(all_cause_total_cost),
      all_cause_payer_cost = sum(all_cause_payer_cost),
      all_cause_self_paid_cost = sum(all_cause_self_paid_cost),
      .groups = "drop")
  grid %>% dplyr::left_join(agg, by = c("pid", "quarter")) %>%
    dplyr::mutate(dplyr::across(study_drug_total_cost:all_cause_self_paid_cost, ~ dplyr::coalesce(.x, 0))) %>%
    dplyr::mutate(
      # Primary disease-relevant cost (E1-E7): study drug, other antidiabetic and CV
      # secondary-prevention drugs, and hospitalizations for recurrent ischaemic
      # stroke, haemorrhagic stroke, MI and HF. Stroke readmissions inside the clean
      # window and index-episode continuations belong to the index event and are
      # excluded (both are retained in all-cause cost).
      cea_primary_total_cost = study_drug_total_cost + other_antidiabetic_total_cost +
        cv_prevention_drug_total_cost + recurrent_stroke_hosp_total_cost +
        hemorrhagic_stroke_hosp_total_cost + mi_hosp_total_cost + hhf_hosp_total_cost,
      cea_primary_self_paid_cost = drug_self + hosp_dr_self,
      cea_primary_payer_proxy_cost = drug_txn + hosp_dr_payer
    )
}

# ---------------------------------------------------------------------------
# Setup: source published functions in the order that keeps both sets usable
# ---------------------------------------------------------------------------
her_setup <- function(bootstrap_b = 0L, horizon_quarters = "4", discount_rates = "0") {
  Sys.setenv(T1_SINGLE_CLASS_INITIATOR_AUTORUN = "0")
  source(file.path(PIPE07, "25_t1_single_class_initiator_iptw_ipcw.R"), local = globalenv())
  pl_all <- build_patient_level(read_main_input())   # script-25 patient builder
  Sys.setenv(T1_SINGLE_CLASS_CEA_AUTORUN = "0", T1_CEA_QALY_HORIZON_QUARTERS = horizon_quarters,
             T1_CEA_QALY_DISCOUNT_RATES = discount_rates,
             T1_CEA_JOINT_BOOTSTRAP_B = as.character(bootstrap_b),
             T1_CEA_JOINT_BOOTSTRAP_SEED = "20261130", T1_CEA_JOINT_BOOTSTRAP_PROGRESS_EVERY = "100")
  source(file.path(PIPE07, "28_t1_single_class_cea_bootstrap.R"), local = globalenv())
  assign("cost_definitions", dplyr::bind_rows(get("cost_definitions", globalenv()), tibble::tibble(
    cost_name = c("early_stroke_readmission_total", "index_continuation_total"),
    cost_col = c("early_stroke_readmission_total_cost", "index_continuation_total_cost"),
    role = "component")), envir = globalenv())
  # Optional PS/IPCW covariate extension (env HER_PS_EXTRA = "1"): post-discharge
  # care-process indicators measured before time zero under design A.
  base42 <- get("baseline_covariates", globalenv())()
  ps_covs <- if (identical(Sys.getenv("HER_PS_EXTRA", "0"), "1")) c(base42, "idx_extended", "init_inpatient") else base42
  assign("baseline_covariates", function() ps_covs, envir = globalenv())
  message("PS/IPCW covariates: ", length(ps_covs), if (length(ps_covs) > length(base42)) " (incl. care-process indicators)" else "")
  epi <- build_episodes()
  list(pl_all = pl_all, epi = epi, ci = load_cost_inputs(epi))
}

# Weighted Cox with delayed entry (IPTW x interval IPCW, composite truncation).
fit_hr_delayed <- function(dat, outcome_name, day_var, hs, iptw) {
  panel <- build_interval_panel(dat, outcome_name, day_var, hs$horizon_days, hs$horizon_months,
                                hs$horizon_quarters, iptw)
  panel <- fit_ipcw(panel) %>% dplyr::mutate(composite_raw = iptw_raw * ipcw_for_cox)
  cw <- trim_weights(panel$composite_raw)
  panel <- panel %>% dplyr::mutate(composite_trimmed = cw$weights, tstart = pmax(tstart, entry_day)) %>%
    dplyr::filter(tstop > tstart)
  dplyr::bind_cols(
    tibble::tibble(outcome = outcome_name, horizon_months = hs$horizon_months,
                   n_glp = dplyr::n_distinct(panel$pid[panel$exposure == 1L]),
                   n_sglt = dplyr::n_distinct(panel$pid[panel$exposure == 0L]),
                   events_glp = sum(panel$event_interval[panel$exposure == 1L]),
                   events_sglt = sum(panel$event_interval[panel$exposure == 0L])),
    fit_cox(panel))
}

# Weighted Kaplan-Meier fit for cumulative incidence with delayed entry (end of the clean period).
# ipcw = TRUE (primary since 2026-12-17, so that risks, hazard ratios, costs and QALYs use the same weights):
#   stabilized IPTW x time-varying interval IPCW in the 3-month counting-process panel used for the hazard
#   ratios (build_interval_panel + fit_ipcw), composite weight truncated at TRIM_PROBS within the horizon.
# ipcw = FALSE: person-level IPTW only (the estimator used before 2026-12-17; IPTW-only sensitivity analysis).
cuminc_survfit <- function(dat, w, day_var, h, ipcw = TRUE) {
  if (!ipcw) {
    d <- dat %>% dplyr::mutate(
      w = w,
      ev = as.integer(!is.na(.data[[day_var]]) & .data[[day_var]] <= follow_end_day & .data[[day_var]] <= h),
      tt = pmin(dplyr::if_else(ev == 1L, .data[[day_var]], follow_end_day), h)) %>%
      dplyr::filter(tt > entry_day)
    return(survival::survfit(survival::Surv(entry_day, tt, ev) ~ exposure, data = d, weights = w))
  }
  hs <- HORIZON_SPECS[HORIZON_SPECS$horizon_days == h, ]
  stopifnot(nrow(hs) == 1L)
  panel <- build_interval_panel(dat, day_var, day_var, hs$horizon_days, hs$horizon_months, hs$horizon_quarters,
                                list(raw = w))
  panel <- fit_ipcw(panel) %>% dplyr::mutate(composite_raw = iptw_raw * ipcw_for_cox)
  cw <- trim_weights(panel$composite_raw)
  panel <- panel %>% dplyr::mutate(cw = cw$weights, tstart = pmax(tstart, entry_day)) %>% dplyr::filter(tstop > tstart)
  survival::survfit(survival::Surv(tstart, tstop, event_interval) ~ exposure, data = panel, weights = cw)
}

weighted_cuminc <- function(dat, w, day_var, horizons = c(365, 730), ipcw = TRUE) {
  out <- list()
  for (h in horizons) {
    fit <- cuminc_survfit(dat, w, day_var, h, ipcw)
    s <- summary(fit, times = h, extend = TRUE)
    ar <- ifelse(grepl("=1", as.character(s$strata)), "GLP1RA", "SGLT2I")
    out[[length(out) + 1L]] <- tibble::tibble(horizon_days = h, arm = ar, cuminc = 1 - s$surv)
  }
  dplyr::bind_rows(out)
}

OUTCOMES <- tibble::tribble(
  ~outcome, ~day_var,
  "Recurrent ischaemic stroke", "event_stroke_recur_day",
  "MACE-H", "event_maceh_day",
  "Acute myocardial infarction", "event_mi_day",
  "Hospitalization for heart failure", "event_hhf_day",
  "Haemorrhagic stroke", "event_hemorrhagic_stroke_day"
)
