#!/usr/bin/env Rscript
# HER revision -- descriptive treatment patterns after time zero (Reviewer 1, comment 3).
# Days' supply is not recorded (the dispensing detail table holds item, unit, unit price,
# quantity and cost only), so coverage is approximated by refill intervals: each dispensing
# of the assigned class covers the days until the next dispensing of that class, capped at
# 90 days; the last dispensing covers 30 days. Window: day 0 to min(365, end of observation).
# Unweighted, by arm. Not used for weighting, censoring or outcome models.

source("analysis/08_her_revision/R/her_core.R")
S <- her_setup()
pat <- build_cohort(S$pl_all, S$epi, 7L, "first_class", "A")$pat
CAP <- 90; LAST <- 30; H <- 365

base <- pat %>% dplyr::select(pid, exposure, anchor_offset) %>%
  dplyr::left_join(S$ci$dates, by = "pid") %>% dplyr::left_join(S$ci$loss, by = "pid") %>%
  dplyr::mutate(t0 = discharge + anchor_offset,
                obs_days = pmax(0, as.numeric(pmin(t0 + H, ADMIN_END, loss_date, na.rm = TRUE) - t0)),
                assigned = ifelse(exposure == 1L, "GLP1RA", "SGLT2I"), other = ifelse(exposure == 1L, "SGLT2I", "GLP1RA"))
disp <- rd_csv("target_dispensing_post_discharge.csv") %>% dplyr::mutate(date = ymd(claim_dt)) %>%
  dplyr::distinct(pid, drug_class, date) %>%
  dplyr::inner_join(base %>% dplyr::select(pid, t0, obs_days, assigned, other), by = "pid") %>%
  dplyr::mutate(day = as.numeric(date - t0)) %>% dplyr::filter(day >= 0, day < obs_days)

own <- disp %>% dplyr::filter(drug_class == assigned) %>% dplyr::arrange(pid, day) %>% dplyr::group_by(pid) %>%
  dplyr::mutate(nxt = dplyr::lead(day), cover_end = pmin(dplyr::if_else(is.na(nxt), day + LAST, pmin(nxt, day + CAP)), obs_days),
                gap_after = dplyr::if_else(is.na(nxt), NA_real_, nxt - (day + CAP))) %>%
  dplyr::summarise(n_disp = dplyr::n(), covered = sum(pmax(0, cover_end - day)), last_day = max(day),
                   disc_day = suppressWarnings(min(c(day[!is.na(gap_after) & gap_after > 0] + CAP,
                                                     if (max(day) + LAST < dplyr::first(obs_days) - CAP) max(day) + LAST else Inf))),
                   .groups = "drop")
oth <- disp %>% dplyr::filter(drug_class == other) %>% dplyr::group_by(pid) %>% dplyr::summarise(other_first = min(day), .groups = "drop")

pp <- base %>% dplyr::left_join(own, by = "pid") %>% dplyr::left_join(oth, by = "pid") %>%
  dplyr::mutate(n_disp = dplyr::coalesce(n_disp, 0L), covered = dplyr::coalesce(covered, 0),
                pdc = dplyr::if_else(obs_days > 0, covered / obs_days, NA_real_),
                refill = n_disp >= 2, active_m10_12 = !is.na(last_day) & last_day >= 274 & obs_days >= 274,
                discontinued = is.finite(disc_day),
                other_init = !is.na(other_first),
                switched = other_init & (is.na(last_day) | last_day < other_first),
                added = other_init & !switched)

fmt_n <- function(x, n) sprintf("%d (%.1f%%)", sum(x, na.rm = TRUE), 100 * sum(x, na.rm = TRUE) / n)
med <- function(x) sprintf("%.0f (%.0f–%.0f)", stats::median(x, na.rm = TRUE), stats::quantile(x, .25, na.rm = TRUE), stats::quantile(x, .75, na.rm = TRUE))
tab <- dplyr::bind_rows(lapply(c(1L, 0L), function(e) {
  d <- pp %>% dplyr::filter(exposure == e); n <- nrow(d); d10 <- d %>% dplyr::filter(obs_days >= 274)
  tibble::tibble(
    arm = ifelse(e == 1L, "GLP-1RA", "SGLT2i"), n = n,
    dispensings_assigned_12m_median_iqr = med(d$n_disp),
    at_least_one_refill = fmt_n(d$refill, n),
    pdc_mean = sprintf("%.2f", mean(d$pdc, na.rm = TRUE)), pdc_median_iqr = sprintf("%.2f (%.2f–%.2f)",
      stats::median(d$pdc, na.rm = TRUE), stats::quantile(d$pdc, .25, na.rm = TRUE), stats::quantile(d$pdc, .75, na.rm = TRUE)),
    pdc_ge_080 = fmt_n(d$pdc >= 0.8, n),
    discontinued_gap_gt90d = fmt_n(d$discontinued, n),
    dispensed_in_months_10_12 = sprintf("%d / %d (%.1f%%)", sum(d10$active_m10_12), nrow(d10), 100 * mean(d10$active_m10_12)),
    other_class_initiated_12m = fmt_n(d$other_init, n),
    of_which_add_on = fmt_n(d$added, n), of_which_switch = fmt_n(d$switched, n),
    days_to_other_class_median_iqr = med(d$other_first[d$other_init]))
}))
write_utf8_csv(tab, file.path(REV_TAB, "tabS_treatment_patterns_12m.csv"))
print(as.data.frame(t(tab)))
