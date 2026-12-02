#!/usr/bin/env Rscript
# HER revision -- Figure 4: IPTW-weighted cumulative incidence over 12 months from time zero
# (first GLP-1RA or SGLT2i dispensing), recurrent ischaemic stroke (A) and MACE-H (B).
# Curves: 1 - weighted Kaplan-Meier (stabilized IPTW; delayed entry at the end of the 7-day
# clean period; administrative censoring 31 Dec 2024; death not modelled). Bands: pointwise
# percentile 95% CIs from 1,000 patient-level bootstrap replicates with the PS re-estimated.
# Numbers at risk: unweighted. Output: analysis/08_her_revision/outputs/figures/Figure4.{png,pdf}

source("analysis/08_her_revision/R/her_core.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
B <- as.integer(Sys.getenv("HER_FIG_B", "1000"))
FIG_DIR <- file.path(REV_DIR, "outputs", "figures"); dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

S <- her_setup()
pat <- build_cohort(S$pl_all, S$epi, 7L, "first_class", "A")$pat
GRID <- 0:365
COL <- c("GLP-1RA" = "#D55E00", "SGLT2i" = "#0072B2")

curve_fun <- function(dat, w, day_var) {
  d <- dat %>% dplyr::mutate(w = w,
    ev = as.integer(!is.na(.data[[day_var]]) & .data[[day_var]] <= follow_end_day & .data[[day_var]] <= 365),
    tt = pmin(dplyr::if_else(ev == 1L, .data[[day_var]], follow_end_day), 365)) %>% dplyr::filter(tt > entry_day)
  fit <- survival::survfit(survival::Surv(entry_day, tt, ev) ~ exposure, data = d, weights = w)
  s <- summary(fit, times = GRID, extend = TRUE)
  tibble::tibble(day = s$time, arm = ifelse(grepl("=1", as.character(s$strata)), "GLP-1RA", "SGLT2i"), ci = 1 - s$surv)
}
at_risk <- function(dat, day_var, times = c(0, 91, 183, 274, 365)) {
  d <- dat %>% dplyr::mutate(
    ev = as.integer(!is.na(.data[[day_var]]) & .data[[day_var]] <= follow_end_day & .data[[day_var]] <= 365),
    tt = pmin(dplyr::if_else(ev == 1L, .data[[day_var]], follow_end_day), 365))
  dplyr::bind_rows(lapply(times, function(t) tibble::tibble(
    day = t, arm = c("GLP-1RA", "SGLT2i"),
    n = c(sum(d$exposure == 1L & d$entry_day <= t & d$tt >= t), sum(d$exposure == 0L & d$entry_day <= t & d$tt >= t)))))
}

OUTC <- list(c("event_stroke_recur_day", "A  Recurrent ischemic stroke"), c("event_maceh_day", "B  MACE-H"))
w0 <- fit_iptw(pat)$raw
pts <- lapply(OUTC, function(o) curve_fun(pat, w0, o[1]))
set.seed(20261130)
boots <- lapply(OUTC, function(o) list())
for (b in seq_len(B)) {
  if (b %% 200 == 0) message("figure bootstrap ", b)
  bs <- bootstrap_patient_level(pat); wb <- fit_iptw(bs)$raw
  for (k in seq_along(OUTC)) boots[[k]][[b]] <- curve_fun(bs, wb, OUTC[[k]][1]) %>% dplyr::mutate(b = b)
}
ci_rd <- utils::read.csv(file.path(REV_TAB, "clin_primary_cuminc.csv"), stringsAsFactors = FALSE)

panel_plot <- function(k) {
  band <- dplyr::bind_rows(boots[[k]]) %>% dplyr::group_by(day, arm) %>%
    dplyr::summarise(lcl = stats::quantile(ci, .025), ucl = stats::quantile(ci, .975), .groups = "drop")
  d <- pts[[k]] %>% dplyr::left_join(band, by = c("day", "arm")) %>% dplyr::mutate(month = day / 30.4375)
  nm <- c("event_stroke_recur_day" = "Recurrent ischaemic stroke", "event_maceh_day" = "MACE-H")[OUTC[[k]][1]]
  r <- ci_rd %>% dplyr::filter(outcome == ifelse(nm == "MACE-H", "MACE-H", "Recurrent ischaemic stroke"), horizon_days == 365)
  fm <- function(x) sub("^-", "−", sprintf("%.1f", x))
  lab <- sprintf("12-month risk: GLP-1RA %s%%, SGLT2i %s%%\nRisk difference %s (95%% CI %s to %s) percentage points",
                 fm(100 * r$GLP1RA), fm(100 * r$SGLT2I), fm(100 * r$rd), fm(100 * r$rd_lcl), fm(100 * r$rd_ucl))
  ymax <- max(d$ucl, na.rm = TRUE) * 1.12
  p <- ggplot(d, aes(month, ci, colour = arm, fill = arm)) +
    geom_ribbon(aes(ymin = lcl, ymax = ucl), alpha = 0.15, colour = NA) +
    geom_step(linewidth = 0.8) +
    annotate("text", x = 0.2, y = ymax * 0.97, label = lab, hjust = 0, vjust = 1, size = 2.9) +
    scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
    scale_x_continuous(breaks = c(0, 3, 6, 9, 12), limits = c(0, 12.05), expand = c(0.04, 0)) +
    scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), limits = c(0, ymax), expand = c(0, 0)) +
    labs(title = OUTC[[k]][2], x = "Months since time zero (first GLP-1RA or SGLT2i dispensing)",
         y = "Weighted cumulative incidence", colour = NULL, fill = NULL) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(legend.position = c(0.85, 0.2), plot.title = element_text(face = "bold", size = 10))
  nr <- at_risk(pat, OUTC[[k]][1]) %>% dplyr::mutate(month = day / 30.4375)
  tab <- ggplot(nr, aes(month, factor(arm, levels = c("SGLT2i", "GLP-1RA")), label = format(n, big.mark = ","))) +
    geom_text(size = 2.9, aes(colour = arm)) + scale_colour_manual(values = COL, guide = "none") +
    scale_x_continuous(breaks = c(0, 3, 6, 9, 12), limits = c(0, 12.05), expand = c(0.04, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = NULL, title = "Number at risk") + theme_classic(base_size = 9) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
          plot.title = element_text(size = 8.5))
  p / tab + plot_layout(heights = c(4, 1))
}
fig <- panel_plot(1) | panel_plot(2)
ggsave(file.path(FIG_DIR, "Figure4.png"), fig, width = 10, height = 4.8, dpi = 300)
ggsave(file.path(FIG_DIR, "Figure4.pdf"), fig, width = 10, height = 4.8)
write_utf8_csv(dplyr::bind_rows(lapply(seq_along(OUTC), function(k) pts[[k]] %>% dplyr::mutate(outcome = OUTC[[k]][1]))),
               file.path(REV_TAB, "fig4_curve_points.csv"))
message("Saved Figure 4")
