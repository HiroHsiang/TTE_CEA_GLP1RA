#!/usr/bin/env Rscript
# HER revision -- Figure 3 (12-month cost-effectiveness plane) and supplementary figures.
#   Figure3            : 12-month CE plane, primary disease-relevant cost, 1,000 joint bootstrap replicates,
#                        point estimate, 95% confidence ellipse (bivariate normal fitted to the replicates),
#                        WTP lines at 1x/2x/3x China's 2025 GDP per capita.
#   FigureS_CEplane_allcause_12m, FigureS_CEplane_24m : same layout for all-cause cost (12 m) and
#                        disease-relevant cost (24 m, 4.5% discount).
#   FigureS_CEAC       : probability cost-effective vs WTP (12 m, disease-relevant and all-cause).
#   FigureS_loveplot   : absolute SMD before/after stabilized IPTW (42 prespecified covariates).
#   FigureS_ps         : propensity-score distribution by arm (mirrored density).
# Inputs: analysis/08_her_revision/outputs/tables/cea_primary_{point,bootstrap_replicates}.csv,
#         clin_primary_balance.csv; cohort rebuilt with her_core.R for the PS plot.

source("analysis/08_her_revision/R/her_core.R")
suppressPackageStartupMessages({ library(ggplot2) })
FIG_DIR <- file.path(REV_DIR, "outputs", "figures"); dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
USD <- 7.1874; GDP <- 99665
WTP <- tibble::tibble(lab = c("1× GDP per capita", "2× GDP per capita (reference)", "3× GDP per capita"),
                      cny = GDP * 1:3, lt = c("dotted", "solid", "dashed"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p, width = w, height = h)
}

reps <- utils::read.csv(file.path(REV_TAB, "cea_primary_bootstrap_replicates.csv"), stringsAsFactors = FALSE) %>%
  dplyr::filter(is.na(error) | error == "")
point <- utils::read.csv(file.path(REV_TAB, "cea_primary_point.csv"), stringsAsFactors = FALSE)
pick <- function(d, cost, hq, dr) d %>% dplyr::filter(cost_name == cost, horizon_quarters == hq, abs(discount_rate - dr) < 1e-9)

ce_plane <- function(cost, hq, dr, ylab_suffix) {
  r <- pick(reps, cost, hq, dr) %>% dplyr::mutate(dq = incremental_qaly_glp1ra_minus_sglt2i,
                                                 dc = incremental_cost_glp1ra_minus_sglt2i / USD)
  pt <- pick(point, cost, hq, dr) %>% dplyr::mutate(dq = incremental_qaly_glp1ra_minus_sglt2i,
                                                   dc = incremental_cost_glp1ra_minus_sglt2i / USD)
  xr <- range(c(r$dq, 0)) * 1.15; yr <- range(c(r$dc, 0)) * 1.15
  xs <- seq(xr[1], xr[2], length.out = 50)
  lines <- dplyr::bind_rows(lapply(seq_len(nrow(WTP)), function(i)
    tibble::tibble(dq = xs, dc = xs * WTP$cny[i] / USD, lab = WTP$lab[i])))
  q <- c(SE = mean(r$dc < 0 & r$dq > 0), NE = mean(r$dc >= 0 & r$dq > 0),
         SW = mean(r$dc < 0 & r$dq <= 0), NW = mean(r$dc >= 0 & r$dq <= 0))
  qlab <- tibble::tibble(dq = c(xr[2], xr[2], xr[1], xr[1]) * 0.97, dc = c(yr[1], yr[2], yr[1], yr[2]) * 0.95,
                         h = c(1, 1, 0, 0), v = c(0, 1, 0, 1),
                         lab = sprintf("%.1f%%", 100 * q[c("SE", "NE", "SW", "NW")]))
  ggplot(r, aes(dq, dc)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_point(colour = "#0072B2", alpha = 0.28, size = 0.9) +
    stat_ellipse(type = "norm", level = 0.95, colour = "#0072B2", linewidth = 0.7) +
    geom_line(data = lines, aes(dq, dc, linetype = lab), colour = "grey25", linewidth = 0.5) +
    geom_point(data = pt, aes(dq, dc), colour = "#D55E00", fill = "#D55E00", shape = 23, size = 3.4) +
    geom_text(data = qlab, aes(dq, dc, label = lab, hjust = h, vjust = v), size = 3, colour = "grey30") +
    scale_linetype_manual(values = setNames(WTP$lt, WTP$lab), name = "Willingness to pay per QALY") +
    scale_y_continuous(labels = scales::comma, sec.axis = sec_axis(~ . * USD, name = "Incremental cost (CNY)",
                                                                    labels = scales::comma)) +
    scale_x_continuous(breaks = seq(-0.04, 0.04, by = 0.005),
                       labels = function(x) sub("^-", "−", sprintf("%.3f", x))) +
    coord_cartesian(xlim = xr, ylim = yr) +
    labs(x = "Incremental QALYs (GLP-1RA − SGLT2i)", y = paste0("Incremental cost (USD)", ylab_suffix)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(legend.position = "bottom", legend.direction = "vertical")
}
save_fig(ce_plane("primary_disease_relevant_total", 4, 0, ""), "Figure3", 6.4, 6.0)
save_fig(ce_plane("all_cause_total", 4, 0, ", all-cause"), "FigureS_CEplane_allcause_12m", 6.4, 6.0)
save_fig(ce_plane("primary_disease_relevant_total", 8, 0.045, ", 24 months, discounted"), "FigureS_CEplane_24m", 6.4, 6.0)

# CEAC (12 months)
grid <- seq(0, 4 * GDP, length.out = 161)
ceac <- dplyr::bind_rows(lapply(c("primary_disease_relevant_total", "all_cause_total"), function(cn) {
  r <- pick(reps, cn, 4, 0)
  tibble::tibble(wtp = grid, p = vapply(grid, function(l) mean(l * r$incremental_qaly_glp1ra_minus_sglt2i -
                                                                  r$incremental_cost_glp1ra_minus_sglt2i > 0), 0),
                 cost = ifelse(cn == "all_cause_total", "All-cause direct medical cost", "Disease-relevant direct medical cost (primary)"))
}))
write_utf8_csv(ceac, file.path(REV_TAB, "cea_primary_ceac_12m.csv"))
p_ceac <- ggplot(ceac, aes(wtp / USD, p, colour = cost)) +
  geom_vline(data = WTP, aes(xintercept = cny / USD), colour = "grey70", linetype = "dashed") +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c("#0072B2", "#D55E00"), name = NULL) +
  scale_x_continuous(labels = scales::comma, sec.axis = sec_axis(~ . * USD, name = "Willingness to pay per QALY (CNY)",
                                                                  labels = scales::comma)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = "Willingness to pay per QALY (USD)", y = "Probability GLP-1RA is cost-effective") +
  theme_classic(base_size = 10) + theme(legend.position = "bottom", legend.direction = "vertical")
save_fig(p_ceac, "FigureS_CEAC", 6.4, 4.8)

# Love plot
LAB <- c(age_at_t0 = "Age", female = "Female sex", mii_score = "Medical Intensity Index", t2dm_dur_yr = "Diabetes duration",
         discharge_to_t0_days = "Days from discharge to first dispensing", cmb_hf = "Heart failure", cmb_cad = "Coronary artery disease",
         cmb_hypertension = "Hypertension", cmb_pad = "Peripheral arterial disease", cmb_ckd_any = "CKD (any stage)",
         cmb_ckd_moderate = "CKD stage 3", cmb_ckd_severe = "CKD stage 4 (N18.4)", cmb_dyslipidemia = "Dyslipidemia",
         cmb_obesity = "Obesity", cmb_diabetic_nephropathy = "Diabetic nephropathy", cmb_diabetic_neuropathy = "Diabetic neuropathy",
         cmb_pancreatitis_hx = "Pancreatitis (history)", cmb_hypoglycemia_hx = "Hypoglycemia (history)", cmb_prior_stroke = "Prior stroke",
         cmb_prior_mi = "Prior myocardial infarction", cmb_cancer = "Cancer", cmb_af_baseline = "Atrial fibrillation",
         cmb_gi_disease = "Gastrointestinal disease", cmb_copd = "COPD", cmb_diabetic_retinopathy = "Diabetic retinopathy",
         med_insulin_prior = "Insulin", med_metformin_prior = "Metformin", med_su_prior = "Sulfonylurea", med_dpp4i_prior = "DPP-4 inhibitor",
         med_statin_prior = "Statin", med_acei_arb_prior = "ACE inhibitor or ARB", med_ccb_prior = "Calcium channel blocker",
         med_diuretic_prior = "Diuretic", med_antiplatelet_prior = "Antiplatelet agent", med_anticoag_prior = "Oral anticoagulant",
         med_acarbose_prior = "Alpha-glucosidase inhibitor", med_betablocker_prior = "Beta-blocker", med_glitazone_prior = "Thiazolidinedione",
         med_glinide_prior = "Glinide", n_hosp_prior_12m = "Prior health-care contacts (12 months)",
         ins_fins_2 = "Insurance type", hosp_fhosp_2 = "Index hospital level 2", hosp_fhosp_3 = "Index hospital level 3")
bal <- utils::read.csv(file.path(REV_TAB, "clin_primary_balance.csv"), stringsAsFactors = FALSE) %>%
  dplyr::filter(!is.na(smd_iptw_raw)) %>%
  dplyr::mutate(label = dplyr::coalesce(unname(LAB[covariate]), covariate)) %>%
  tidyr::pivot_longer(c(abs_smd_unweighted, abs_smd_iptw_raw), names_to = "w", values_to = "smd") %>%
  dplyr::mutate(w = ifelse(w == "abs_smd_unweighted", "Unweighted", "Stabilized IPTW"))
ord <- bal %>% dplyr::filter(w == "Unweighted") %>% dplyr::arrange(smd) %>% dplyr::pull(label)
p_love <- ggplot(bal, aes(smd, factor(label, levels = ord), colour = w, shape = w)) +
  geom_vline(xintercept = 0.1, linetype = "dashed", colour = "grey50") + geom_point(size = 2) +
  scale_colour_manual(values = c("Unweighted" = "grey45", "Stabilized IPTW" = "#0072B2"), name = NULL) +
  scale_shape_manual(values = c("Unweighted" = 1, "Stabilized IPTW" = 16), name = NULL) +
  labs(x = "Absolute standardized mean difference", y = NULL) + theme_classic(base_size = 9) + theme(legend.position = "bottom")
save_fig(p_love, "FigureS_loveplot", 6.4, 8.0)

# PS distribution
S <- her_setup()
pat <- build_cohort(S$pl_all, S$epi, 7L, "first_class", "A")$pat
ps <- stats::glm(stats::as.formula(paste("exposure ~", paste(baseline_covariates(), collapse = " + "))),
                 data = pat, family = stats::binomial())
d <- tibble::tibble(ps = stats::fitted(ps), arm = ifelse(pat$exposure == 1L, "GLP-1RA", "SGLT2i"))
dens <- dplyr::bind_rows(lapply(c("GLP-1RA", "SGLT2i"), function(a) {
  k <- stats::density(d$ps[d$arm == a], from = 0, to = 1, n = 256)
  tibble::tibble(ps = k$x, y = if (a == "SGLT2i") -k$y else k$y, arm = a)
}))
p_ps <- ggplot(dens, aes(ps, y, fill = arm)) + geom_area(alpha = 0.6, colour = NA) + geom_hline(yintercept = 0, colour = "grey40") +
  scale_fill_manual(values = c("GLP-1RA" = "#D55E00", "SGLT2i" = "#0072B2"), name = NULL) +
  scale_y_continuous(labels = function(x) abs(x)) +
  labs(x = "Propensity score (probability of GLP-1RA initiation)", y = "Density (SGLT2i mirrored)") +
  theme_classic(base_size = 10) + theme(legend.position = "bottom")
save_fig(p_ps, "FigureS_ps", 6.4, 4.4)
message("Saved Figure 3 and supplementary figures")
