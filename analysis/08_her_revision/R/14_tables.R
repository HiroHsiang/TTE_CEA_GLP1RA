#!/usr/bin/env Rscript
# HER revision -- formatted tables for the manuscript and Additional file 1.
# Reads analysis/08_her_revision/outputs/tables/*.csv (from scripts 11-13) and writes
# analysis/08_her_revision/outputs/tables/tab_*.csv (one row per table line, ready for Word).
# Costs: USD (CNY), 1 USD = 7.1874 CNY; intervals are bootstrap percentile 95% CIs.

source("analysis/08_her_revision/R/her_core.R")
USD <- 7.1874
rd <- function(f) utils::read.csv(file.path(REV_TAB, f), stringsAsFactors = FALSE)
neg <- function(s) gsub("(^|[ (])-", "\\1\u2212", s)
money <- function(cny, digits = 0) neg(sprintf("%s (%s)", formatC(cny / USD, format = "f", digits = digits, big.mark = ","),
                                               formatC(cny, format = "f", digits = digits, big.mark = ",")))
ci_money <- function(lo, hi) neg(sprintf("%s to %s (%s to %s)", formatC(lo / USD, format = "f", digits = 0, big.mark = ","),
                                         formatC(hi / USD, format = "f", digits = 0, big.mark = ","),
                                         formatC(lo, format = "f", digits = 0, big.mark = ","),
                                         formatC(hi, format = "f", digits = 0, big.mark = ",")))
amer <- function(x) { for (p in list(c("ischaemic","ischemic"), c("Ischaemic","Ischemic"), c("haemorrhagic","hemorrhagic"), c("Haemorrhagic","Hemorrhagic"))) x <- gsub(p[1], p[2], x, fixed = TRUE); x }
pct <- function(x, d = 1) neg(formatC(100 * x, format = "f", digits = d))

summ <- rd("cea_primary_bootstrap_summary.csv")
get_s <- function(cn, hq, dr) summ %>% dplyr::filter(cost_name == cn, horizon_quarters == hq, abs(discount_rate - dr) < 1e-9)
cuminc <- rd("clin_primary_cuminc.csv")
hr <- rd("clin_primary_hazard_ratios.csv")
crude <- rd("clin_primary_crude_events_12m.csv")

# ---- Table 1: cost-consequence (12 months) ---------------------------------------
COMP <- c(study_drug_total = "Study drug", other_antidiabetic_total = "Other antidiabetic drugs",
          cv_prevention_drug_total = "Cardiovascular secondary-prevention drugs",
          recurrent_stroke_hosp_total = "Recurrent ischaemic stroke hospitalization",
          hemorrhagic_stroke_hosp_total = "Haemorrhagic stroke hospitalization",
          mi_hosp_total = "Acute myocardial infarction hospitalization",
          hhf_hosp_total = "Hospitalization for heart failure",
          primary_disease_relevant_total = "Disease-relevant direct medical cost (primary)",
          primary_payer_proxy = "  of which paid by insurance funds",
          primary_patient_borne_self_paid = "  of which paid by patients",
          all_cause_total = "All-cause direct medical cost (secondary)")
t1 <- dplyr::bind_rows(lapply(names(COMP), function(cn) {
  s <- get_s(cn, 4, 0)
  tibble::tibble(section = "Costs, USD (CNY)", measure = COMP[[cn]], glp1ra = money(s$point_glp1ra_cost),
                 sglt2i = money(s$point_sglt2i_cost), difference = money(s$point_incremental_cost),
                 ci95 = ci_money(s$incremental_cost_ci_low, s$incremental_cost_ci_high))
}))
s0 <- get_s("primary_disease_relevant_total", 4, 0)
cons <- dplyr::bind_rows(lapply(c("Recurrent ischaemic stroke", "MACE-H"), function(o) {
  r <- cuminc %>% dplyr::filter(outcome == o, horizon_days == 365)
  tibble::tibble(section = "Consequences", measure = paste0(o, ", 12-month risk, %"), glp1ra = pct(r$GLP1RA),
                 sglt2i = pct(r$SGLT2I), difference = pct(r$rd), ci95 = neg(sprintf("%s to %s", pct(r$rd_lcl), pct(r$rd_ucl))))
}))
q <- tibble::tibble(section = "Consequences", measure = "QALYs",
                    glp1ra = sprintf("%.4f", s0$point_glp1ra_qaly), sglt2i = sprintf("%.4f", s0$point_sglt2i_qaly),
                    difference = neg(sprintf("%.4f", s0$point_incremental_qaly)),
                    ci95 = neg(sprintf("%.4f to %.4f", s0$incremental_qaly_ci_low, s0$incremental_qaly_ci_high)))
nmb <- tibble::tibble(section = "Net monetary benefit", measure = "Incremental NMB at 199,330 CNY per QALY, USD (CNY)",
                      glp1ra = "", sglt2i = "", difference = money(s0$point_inb),
                      ci95 = ci_money(s0$inb_ci_low, s0$inb_ci_high))
pce <- tibble::tibble(section = "Net monetary benefit", measure = "Probability GLP-1RA is cost-effective / cost-saving",
                      glp1ra = "", sglt2i = "", difference = sprintf("%.3f / %.3f", s0$prob_cost_effective_at_wtp, s0$prob_cost_saving),
                      ci95 = "")
write_utf8_csv(dplyr::bind_rows(t1, cons, q, nmb, pce) %>% dplyr::mutate(measure = amer(measure)), file.path(REV_TAB, "tab1_cost_consequence_12m.csv"))

# ---- Table 2: clinical outcomes --------------------------------------------------
t2 <- dplyr::bind_rows(lapply(c(365, 730), function(h) dplyr::bind_rows(lapply(OUTCOMES$outcome, function(o) {
  r <- cuminc %>% dplyr::filter(outcome == o, horizon_days == h)
  hh <- hr %>% dplyr::filter(outcome == o, horizon_months == h / 30.4167 | horizon_months == round(h / 30.4167))
  tibble::tibble(horizon = paste0(round(h / 30.4167), " months"), outcome = o,
                 events = sprintf("%d / %d", hh$events_glp, hh$events_sglt),
                 risk_glp1ra = pct(r$GLP1RA), risk_sglt2i = pct(r$SGLT2I),
                 risk_difference = neg(sprintf("%s (%s to %s)", pct(r$rd), pct(r$rd_lcl), pct(r$rd_ucl))),
                 hazard_ratio = ifelse(is.na(hh$hr), "Not estimable", sprintf("%.2f (%.2f\u2013%.2f)", hh$hr, hh$ci_low, hh$ci_high)))
}))))
write_utf8_csv(t2 %>% dplyr::mutate(outcome = amer(outcome)), file.path(REV_TAB, "tab2_clinical_outcomes.csv"))

# ---- Supplementary: CEA by horizon, discount and cost perspective -------------------
sc <- dplyr::bind_rows(lapply(list(c(4, 0), c(8, 0), c(8, 0.045), c(8, 0.05)), function(hd)
  dplyr::bind_rows(lapply(c("primary_disease_relevant_total", "primary_payer_proxy", "primary_patient_borne_self_paid",
                            "all_cause_total", "all_cause_payer", "all_cause_patient_borne_self_paid"), function(cn) {
    s <- get_s(cn, hd[1], hd[2])
    tibble::tibble(horizon = paste0(hd[1] * 3, " months"), discount = sprintf("%.1f%%", 100 * hd[2]), cost_measure = cn,
                   cost_glp1ra = money(s$point_glp1ra_cost), cost_sglt2i = money(s$point_sglt2i_cost),
                   incremental_cost = money(s$point_incremental_cost),
                   incremental_cost_ci = ci_money(s$incremental_cost_ci_low, s$incremental_cost_ci_high),
                   incremental_qaly = neg(sprintf("%.4f (%.4f to %.4f)", s$point_incremental_qaly, s$incremental_qaly_ci_low, s$incremental_qaly_ci_high)),
                   nmb = money(s$point_inb), nmb_ci = ci_money(s$inb_ci_low, s$inb_ci_high),
                   p_cost_effective = sprintf("%.3f", s$prob_cost_effective_at_wtp))
  }))))
write_utf8_csv(sc, file.path(REV_TAB, "tabS_cea_horizon_perspective.csv"))

# ---- Supplementary: sensitivity analyses -------------------------------------------
sens <- rd("sens_summary.csv") %>% dplyr::transmute(
  id, analysis = label, n = sprintf("%d / %d", n_glp, n_sglt), max_abs_smd = sprintf("%.3f", max_abs_smd),
  rd_stroke = ifelse(is.na(risk_stroke_glp), "\u2014", pct(risk_stroke_glp - risk_stroke_sglt)),
  hr_stroke = sprintf("%.2f (%.2f\u2013%.2f)", hr_stroke, hr_stroke_lcl, hr_stroke_ucl),
  rd_maceh = ifelse(is.na(risk_maceh_glp), "\u2014", pct(risk_maceh_glp - risk_maceh_sglt)),
  hr_maceh = sprintf("%.2f (%.2f\u2013%.2f)", hr_maceh, hr_maceh_lcl, hr_maceh_ucl),
  d_cost = ifelse(is.na(d_cost), "\u2014", money(d_cost)),
  d_qaly = ifelse(is.na(d_qaly), "\u2014", neg(sprintf("%.4f", d_qaly))),
  nmb = ifelse(is.na(nmb), "\u2014", money(nmb)))
# WTP 1x and 3x GDP per capita from the primary point estimate
pt <- rd("cea_primary_point.csv") %>% dplyr::filter(cost_name == "primary_disease_relevant_total", horizon_quarters == 4, discount_rate == 0)
wtp_rows <- tibble::tibble(id = c("E05", "E06"), analysis = c("WTP 1\u00d7 GDP per capita (99,665 CNY/QALY)", "WTP 3\u00d7 GDP per capita (298,995 CNY/QALY)"),
                           nmb = money(c(99665, 298995) * pt$incremental_qaly_glp1ra_minus_sglt2i - pt$incremental_cost_glp1ra_minus_sglt2i))
write_utf8_csv(dplyr::bind_rows(sens, wtp_rows), file.path(REV_TAB, "tabS_sensitivity.csv"))

# ---- Supplementary: molecules at time zero ----------------------------------------
S <- her_setup()
pat <- build_cohort(S$pl_all, S$epi, 7L, "first_class", "A")$pat
mol <- rd_csv("t0_molecules.csv") %>%
  dplyr::inner_join(pat %>% dplyr::transmute(pid, drug_class = ifelse(exposure == 1L, "GLP1RA", "SGLT2I")), by = c("pid", "drug_class")) %>%
  dplyr::group_by(pid, drug_class) %>%
  dplyr::summarise(molecule = ifelse(dplyr::n_distinct(molecule) > 1, "More than one molecule on day 0", dplyr::first(molecule)), .groups = "drop")
stopifnot(dplyr::n_distinct(mol$pid) == nrow(pat))
tm <- mol %>% dplyr::count(drug_class, molecule) %>% dplyr::group_by(drug_class) %>%
  dplyr::mutate(pct = 100 * n / sum(n), n_shown = ifelse(n < 5, "<5", as.character(n)),
                pct_shown = ifelse(n < 5, "\u2014", sprintf("%.1f", pct))) %>% dplyr::arrange(drug_class, dplyr::desc(n))
write_utf8_csv(tm, file.path(REV_TAB, "tabS_molecules_t0.csv"))
message("Tables written")
