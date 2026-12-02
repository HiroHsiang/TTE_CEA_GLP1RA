# T1 high-dimensional PS matching sensitivity analysis
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_hdps_candidates_long.csv
#     OR analysis/07_t1_glp1ra_vs_sglt2i/input/t1_hdps_matrix.csv
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdpsm_results_12m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdpsm_results_24m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdpsm_balance_12m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdpsm_balance_24m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdpsm_selected_vars.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_loveplot_hdpsm_12m.png
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_loveplot_hdpsm_24m.png
# Notes:
#   This is the hdPSM version of the PSM sensitivity analysis.
#   It keeps the same patient-level treatment-policy cohort and 12/24-month
#   outcome windows, but replaces
#   the regular PS with a high-dimensional PS that adds empirically selected
#   code indicators. Per project decision, mii_score is excluded from the hdPS
#   route to keep it methodologically independent from the regular PS.

suppressPackageStartupMessages({
  proj_lib <- normalizePath(".R-lib", winslash = "/", mustWork = FALSE)
  if (!dir.exists(proj_lib)) {
    dir.create(proj_lib, recursive = TRUE, showWarnings = FALSE)
  }
  .libPaths(c(proj_lib, .libPaths()))

  for (pkg in c("dplyr", "ggplot2", "survival", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_DIR <- file.path(PIPELINE_DIR, "input")
TABLE_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
FIGURE_DIR <- file.path(PIPELINE_DIR, "outputs", "figures")
INPUT_MAIN <- file.path(INPUT_DIR, "t1_same_cohort_main_analysis_input.csv")
HDPS_MATRIX <- file.path(INPUT_DIR, "t1_hdps_same_cohort_matrix.csv")
HDPS_LONG <- file.path(INPUT_DIR, "t1_hdps_same_cohort_candidates_long.csv")

HORIZONS <- list(
  list(label = "12m", days = 365L),
  list(label = "24m", days = 730L)
)

MAX_HDPS_ADDED <- as.integer(Sys.getenv("T1_HDPSM_MAX_HDPS_ADDED", "60"))
MIN_HDPS_PATIENTS <- as.integer(Sys.getenv("T1_HDPSM_MIN_HDPS_PATIENTS", "10"))

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

expected_header <- c(
  "clone_id", "pid", "strategy", "assign", "boot_freq", "interval",
  "interval_start_day", "interval_end_day", "grace_interval",
  "interval_end_capped_day", "in_grace", "deviation_day",
  "deviation_within_follow", "glp1ra_in_window", "sglt2i_in_window",
  "actual_drug", "follow_end_day", "follow_end_excl", "event_maceh_day",
  "event_stroke_recur_day", "event_stroke_any_day", "event_mi_day",
  "event_hhf_day", "event_hemorrhagic_stroke_day", "age_at_t0", "sex",
  "female", "insurance_type", "index_hospital_level", "mii_score",
  "t2dm_dur_yr", "discharge_to_t0_days", "cmb_hf", "cmb_cad",
  "cmb_hypertension", "cmb_pad", "cmb_ckd_any", "cmb_ckd_moderate",
  "cmb_ckd_severe", "cmb_dyslipidemia", "cmb_obesity",
  "cmb_diabetic_nephropathy", "cmb_diabetic_neuropathy",
  "cmb_pancreatitis_hx", "cmb_hypoglycemia_hx", "cmb_prior_stroke",
  "cmb_prior_mi", "cmb_cancer", "cmb_af_baseline", "cmb_gi_disease",
  "cmb_copd", "cmb_diabetic_retinopathy", "med_insulin_prior",
  "med_metformin_prior", "med_su_prior", "med_dpp4i_prior",
  "med_statin_prior", "med_acei_arb_prior", "med_ccb_prior",
  "med_diuretic_prior", "med_antiplatelet_prior", "med_anticoag_prior",
  "med_acarbose_prior", "med_betablocker_prior", "med_glitazone_prior",
  "med_glinide_prior", "n_hosp_prior_12m", "n_healthcare_contacts_to_date"
)

numeric_cols <- setdiff(expected_header, c(
  "clone_id", "pid", "strategy", "actual_drug", "sex", "insurance_type"
))

read_lines_with_fallback <- function(path) {
  encodings <- c("UTF-8", "GB18030", "unknown")
  for (enc in encodings) {
    out <- tryCatch(readLines(path, encoding = enc, warn = FALSE), error = function(e) NULL)
    if (!is.null(out) && length(out) > 0L) return(out)
  }
  stop("Failed to read input file: ", path)
}

read_main_input <- function(path = INPUT_MAIN) {
  if (!file.exists(path)) stop("Input CSV not found: ", path)
  lines <- read_lines_with_fallback(path)
  first_fields <- strsplit(lines[[1]], ",", fixed = TRUE)[[1]]
  has_header <- identical(gsub('^"|"$', "", first_fields), expected_header)
  tc <- textConnection(lines)
  on.exit(close(tc), add = TRUE)
  dat <- utils::read.csv(
    tc,
    header = has_header,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = "character",
    na.strings = c("", "NA", "\\N", "NULL", "null")
  )
  if (!has_header) names(dat) <- expected_header
  missing_cols <- setdiff(expected_header, names(dat))
  if (length(missing_cols) > 0L) {
    stop("Missing columns: ", paste(missing_cols, collapse = ", "))
  }
  for (nm in intersect(numeric_cols, names(dat))) {
    dat[[nm]] <- suppressWarnings(as.numeric(dat[[nm]]))
  }
  dat %>%
    dplyr::mutate(
      pid = as.character(pid),
      clone_id = as.character(clone_id),
      strategy = as.character(strategy),
      actual_drug = toupper(trimws(as.character(actual_drug))),
      sex = as.character(sex),
      female = dplyr::case_when(
        sex == "女" ~ 1,
        sex == "男" ~ 0,
        TRUE ~ female
      )
    ) %>%
    dplyr::arrange(pid, clone_id, interval)
}

first_non_missing <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA)
  x[[1]]
}

check_invariant <- function(df, var_names) {
  bad <- c()
  for (nm in var_names) {
    nvals <- df %>%
      dplyr::group_by(pid) %>%
      dplyr::summarise(n = dplyr::n_distinct(.data[[nm]], na.rm = TRUE), .groups = "drop")
    if (any(nvals$n > 1L, na.rm = TRUE)) bad <- c(bad, nm)
  }
  bad
}

build_patient_level <- function(dat) {
  invariant_vars <- setdiff(expected_header, c(
    "clone_id", "strategy", "assign", "interval",
    "interval_start_day", "interval_end_day",
    "grace_interval", "interval_end_capped_day",
    "in_grace", "boot_freq", "n_healthcare_contacts_to_date",
    "glp1ra_in_window", "sglt2i_in_window",
    "deviation_day", "deviation_within_follow"
  ))
  bad <- check_invariant(dat, invariant_vars)
  if (length(bad) > 0L) {
    stop("Variables vary within pid and cannot be collapsed safely: ", paste(bad, collapse = ", "))
  }

  dat %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      dplyr::across(dplyr::all_of(invariant_vars[invariant_vars != "pid"]), first_non_missing),
      glp1ra_in_30d = as.integer(max(glp1ra_in_window, na.rm = TRUE) > 0),
      sglt2i_in_30d = as.integer(max(sglt2i_in_window, na.rm = TRUE) > 0),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      initiator_class = dplyr::case_when(
        glp1ra_in_30d == 1L & sglt2i_in_30d == 0L ~ "GLP1RA",
        glp1ra_in_30d == 0L & sglt2i_in_30d == 1L ~ "SGLT2I",
        glp1ra_in_30d == 1L & sglt2i_in_30d == 1L ~ "dual_overlap",
        TRUE ~ "neither_or_unknown"
      ),
      exposure = dplyr::case_when(
        initiator_class == "GLP1RA" ~ 1L,
        initiator_class == "SGLT2I" ~ 0L,
        TRUE ~ NA_integer_
      ),
      ins_code = as.integer(factor(dplyr::coalesce(as.character(insurance_type), "missing"))),
      hosp_code = as.integer(factor(dplyr::coalesce(as.character(index_hospital_level), "missing"))),
      ins_f = factor(paste0("ins_", ins_code)),
      hosp_f = factor(paste0("hosp_", hosp_code))
    ) %>%
    dplyr::filter(initiator_class %in% c("GLP1RA", "SGLT2I"),
                  !is.na(exposure), !is.na(follow_end_day), follow_end_day > 0)
}

baseline_covariates <- function() {
  c(
    "age_at_t0", "female", "ins_f", "hosp_f", "mii_score", "t2dm_dur_yr",
    "discharge_to_t0_days", "cmb_hf", "cmb_cad", "cmb_hypertension", "cmb_pad",
    "cmb_ckd_any", "cmb_ckd_moderate", "cmb_ckd_severe", "cmb_dyslipidemia",
    "cmb_obesity", "cmb_diabetic_nephropathy", "cmb_diabetic_neuropathy",
    "cmb_pancreatitis_hx", "cmb_hypoglycemia_hx", "cmb_prior_stroke",
    "cmb_prior_mi", "cmb_cancer", "cmb_af_baseline", "cmb_gi_disease",
    "cmb_copd", "cmb_diabetic_retinopathy", "med_insulin_prior",
    "med_metformin_prior", "med_su_prior", "med_dpp4i_prior", "med_statin_prior",
    "med_acei_arb_prior", "med_ccb_prior", "med_diuretic_prior",
    "med_antiplatelet_prior", "med_anticoag_prior", "med_acarbose_prior",
    "med_betablocker_prior", "med_glitazone_prior", "med_glinide_prior",
    "n_hosp_prior_12m"
  )
}

hdps_base_covariates <- function() {
  setdiff(baseline_covariates(), "mii_score")
}

or_2x2 <- function(x, y) {
  x <- as.integer(x > 0)
  y <- as.integer(y > 0)
  n11 <- sum(x == 1 & y == 1, na.rm = TRUE)
  n10 <- sum(x == 1 & y == 0, na.rm = TRUE)
  n01 <- sum(x == 0 & y == 1, na.rm = TRUE)
  n00 <- sum(x == 0 & y == 0, na.rm = TRUE)
  ((n11 + 0.5) * (n00 + 0.5)) / ((n10 + 0.5) * (n01 + 0.5))
}

sanitize_hdps_var <- function(source, code) {
  source <- gsub("[^A-Za-z0-9]", "", as.character(source))
  code <- gsub("[^A-Za-z0-9]", "", as.character(code))
  out <- paste(source, code, sep = "_")
  out <- ifelse(nchar(source) == 0 | nchar(code) == 0, NA_character_, out)
  make.names(out, unique = FALSE)
}

read_hdps_wide_matrix <- function(path = HDPS_MATRIX) {
  if (!file.exists(path)) {
    return(NULL)
  }
  mat <- utils::read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = TRUE,
    na.strings = c("", "NA", "\\N", "NULL", "null")
  )
  if (!"pid" %in% names(mat)) stop("hdPS matrix must contain a pid column.")
  mat$pid <- as.character(mat$pid)
  indicator_cols <- setdiff(names(mat), "pid")
  if (length(indicator_cols) == 0L) stop("hdPS matrix contains no empirical indicator columns.")
  for (nm in indicator_cols) {
    mat[[nm]] <- as.integer(dplyr::coalesce(suppressWarnings(as.numeric(mat[[nm]])), 0) > 0)
  }
  mat %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(indicator_cols), max, na.rm = TRUE), .groups = "drop")
}

read_hdps_long_candidates <- function(path = HDPS_LONG) {
  if (!file.exists(path)) {
    return(NULL)
  }
  long <- utils::read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "\\N", "NULL", "null")
  )
  required <- c("pid", "source", "code")
  missing_cols <- setdiff(required, names(long))
  if (length(missing_cols) > 0L) {
    stop("Long hdPS candidate CSV is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  long <- long %>%
    dplyr::transmute(
      pid = as.character(pid),
      var = sanitize_hdps_var(source, code)
    ) %>%
    dplyr::filter(!is.na(pid), !is.na(var)) %>%
    dplyr::distinct(pid, var)
  if (nrow(long) == 0L) stop("Long hdPS candidate CSV contains no usable pid/code rows.")

  long$present <- 1L
  wide_mat <- stats::xtabs(present ~ pid + var, data = long)
  wide <- as.data.frame.matrix(wide_mat)
  wide$pid <- rownames(wide)
  rownames(wide) <- NULL
  wide <- wide[, c("pid", setdiff(names(wide), "pid")), drop = FALSE]
  for (nm in setdiff(names(wide), "pid")) {
    wide[[nm]] <- as.integer(wide[[nm]] > 0)
  }
  wide
}

read_hdps_matrix <- function() {
  mat <- read_hdps_wide_matrix(HDPS_MATRIX)
  if (!is.null(mat)) return(mat)
  mat <- read_hdps_long_candidates(HDPS_LONG)
  if (!is.null(mat)) return(mat)
  stop(
    "No hdPS candidate input found.\n",
    "Expected either:\n",
    "  ", HDPS_MATRIX, "\n",
    "  ", HDPS_LONG, "\n",
    "Run analysis/07_t1_glp1ra_vs_sglt2i/19_export_t1_hdps_candidates.sql ",
    "and place the exported long CSV at the second path."
  )
}

rank_hdps_candidates <- function(df, hdps_cols) {
  candidate_scores <- lapply(hdps_cols, function(v) {
    x <- as.integer(df[[v]] > 0)
    n_patients <- sum(x, na.rm = TRUE)
    n_glp1ra <- sum(x == 1 & df$exposure == 1L, na.rm = TRUE)
    n_sglt2i <- sum(x == 1 & df$exposure == 0L, na.rm = TRUE)
    if (n_patients < MIN_HDPS_PATIENTS || n_glp1ra < 3L || n_sglt2i < 3L) return(NULL)

    event_maceh <- as.integer(!is.na(df$event_maceh_day) & df$event_maceh_day <= df$follow_end_day)
    prevalence <- mean(x, na.rm = TRUE)
    or_treatment <- or_2x2(x, df$exposure)
    or_outcome <- or_2x2(x, event_maceh)
    score <- abs(log(or_treatment)) * abs(log(or_outcome)) * prevalence * (1 - prevalence)

    tibble::tibble(
      var = v,
      n_patients = n_patients,
      n_glp1ra = n_glp1ra,
      n_sglt2i = n_sglt2i,
      prevalence = prevalence,
      or_treatment = or_treatment,
      or_outcome = or_outcome,
      score = score
    )
  })

  dplyr::bind_rows(candidate_scores) %>%
    dplyr::arrange(dplyr::desc(score), dplyr::desc(n_patients))
}

compute_smd <- function(x, exposure) {
  x1 <- x[exposure == 1L]
  x0 <- x[exposure == 0L]
  m1 <- mean(x1, na.rm = TRUE)
  m0 <- mean(x0, na.rm = TRUE)
  v1 <- stats::var(x1, na.rm = TRUE)
  v0 <- stats::var(x0, na.rm = TRUE)
  sd_pool <- sqrt((v1 + v0) / 2)
  if (is.na(sd_pool) || sd_pool == 0) return(0)
  (m1 - m0) / sd_pool
}

build_covariate_matrix <- function(data, vars) {
  cov_formula <- stats::as.formula(paste("~", paste(vars, collapse = " + ")))
  mm <- stats::model.matrix(cov_formula, data = data)
  mm[, colnames(mm) != "(Intercept)", drop = FALSE]
}

balance_table <- function(data, vars) {
  mm <- build_covariate_matrix(data, vars)
  smd <- apply(mm, 2, compute_smd, exposure = data$exposure)
  tibble::tibble(
    covariate = names(smd),
    smd = as.numeric(smd),
    abs_smd = abs(as.numeric(smd))
  )
}

greedy_match <- function(data, caliper) {
  controls <- data[data$exposure == 0L, , drop = FALSE]
  treated <- data[data$exposure == 1L, , drop = FALSE]
  controls <- controls[order(controls$logit_ps), , drop = FALSE]
  treated <- treated[order(treated$logit_ps), , drop = FALSE]

  available <- rep(TRUE, nrow(controls))
  matched_rows <- vector("list", length = nrow(treated) * 2L)
  out_idx <- 1L
  pair_id <- 1L

  for (i in seq_len(nrow(treated))) {
    if (!any(available)) break
    dist <- abs(controls$logit_ps - treated$logit_ps[i])
    dist[!available] <- Inf
    best <- which.min(dist)
    if (length(best) == 0L || is.infinite(dist[best]) || dist[best] > caliper) next

    control_row <- controls[best, , drop = FALSE]
    treat_row <- treated[i, , drop = FALSE]
    control_row$subclass <- pair_id
    treat_row$subclass <- pair_id

    matched_rows[[out_idx]] <- control_row
    matched_rows[[out_idx + 1L]] <- treat_row
    out_idx <- out_idx + 2L
    pair_id <- pair_id + 1L
    available[best] <- FALSE
  }

  matched_rows <- matched_rows[seq_len(out_idx - 1L)]
  if (length(matched_rows) == 0L) return(data.frame())
  dplyr::bind_rows(matched_rows)
}

build_outcome_dataset <- function(dat, outcome_day_var, cap_day) {
  out_day <- dat[[outcome_day_var]]
  effective_end <- pmin(dat$follow_end_day, cap_day)
  tibble::tibble(
    pid = dat$pid,
    exposure = dat$exposure,
    subclass = dat$subclass,
    time = ifelse(is.na(out_day), effective_end, pmin(out_day, effective_end)),
    event = ifelse(!is.na(out_day) & out_day <= effective_end, 1L, 0L)
  )
}

fit_one_outcome <- function(dat, outcome_name, outcome_day_var, horizon, n_pairs, n_hdps_added) {
  d <- build_outcome_dataset(dat, outcome_day_var, horizon$days)
  events_glp1ra <- sum(d$event[d$exposure == 1L], na.rm = TRUE)
  events_sglt2i <- sum(d$event[d$exposure == 0L], na.rm = TRUE)
  total_events <- events_glp1ra + events_sglt2i

  empty_row <- function(note) {
    tibble::tibble(
      horizon = horizon$label,
      outcome = outcome_name,
      n_matched_pairs = n_pairs,
      n_glp1ra = sum(d$exposure == 1L, na.rm = TRUE),
      n_sglt2i = sum(d$exposure == 0L, na.rm = TRUE),
      events_glp1ra = events_glp1ra,
      events_sglt2i = events_sglt2i,
      hr = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      note = note,
      n_hdps_vars_added = n_hdps_added
    )
  }

  if (total_events < 5L) return(empty_row("too_few_events"))

  fit <- tryCatch(
    survival::coxph(
      survival::Surv(time, event) ~ exposure + cluster(subclass),
      data = d
    ),
    error = function(e) e
  )
  if (inherits(fit, "error")) return(empty_row(paste0("cox_error: ", conditionMessage(fit))))

  fit_sum <- summary(fit)
  coef_tab <- fit_sum$coefficients
  ci_tab <- fit_sum$conf.int

  tibble::tibble(
    horizon = horizon$label,
    outcome = outcome_name,
    n_matched_pairs = n_pairs,
    n_glp1ra = sum(d$exposure == 1L, na.rm = TRUE),
    n_sglt2i = sum(d$exposure == 0L, na.rm = TRUE),
    events_glp1ra = events_glp1ra,
    events_sglt2i = events_sglt2i,
    hr = unname(ci_tab["exposure", "exp(coef)"]),
    ci_low = unname(ci_tab["exposure", "lower .95"]),
    ci_high = unname(ci_tab["exposure", "upper .95"]),
    p_value = unname(coef_tab["exposure", "Pr(>|z|)"]),
    note = NA_character_,
    n_hdps_vars_added = n_hdps_added
  )
}

make_love_plot <- function(balance_df, outpath) {
  plot_df <- dplyr::bind_rows(
    balance_df %>%
      dplyr::transmute(covariate, stage = "Before matching", abs_smd = abs(smd_before)),
    balance_df %>%
      dplyr::transmute(covariate, stage = "After matching", abs_smd = abs(smd_after))
  ) %>%
    dplyr::arrange(abs_smd) %>%
    dplyr::mutate(covariate = factor(covariate, levels = unique(covariate)))

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = abs_smd, y = covariate, color = stage, shape = stage)) +
    ggplot2::geom_vline(xintercept = 0.10, linetype = "dashed", color = "grey50") +
    ggplot2::geom_point(size = 2.2, alpha = 0.9) +
    ggplot2::scale_color_manual(values = c("Before matching" = "#AAAAAA", "After matching" = "#1B6CA8")) +
    ggplot2::labs(
      title = "hdPSM Balance:",
      x = "Absolute Standardized Mean Difference",
      y = NULL,
      color = NULL,
      shape = NULL
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      text = ggplot2::element_text(family = "sans"),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top"
    )

  height <- max(5.5, 0.14 * length(unique(plot_df$covariate)) + 1.8)
  ggplot2::ggsave(outpath, p, width = 7.09, height = height, units = "in", dpi = 300, bg = "white")
}

result_outfile <- function(horizon_label) {
  file.path(TABLE_DIR, paste0("t1_hdpsm_results_", horizon_label, ".csv"))
}

balance_outfile <- function(horizon_label) {
  file.path(TABLE_DIR, paste0("t1_hdpsm_balance_", horizon_label, ".csv"))
}

loveplot_outfile <- function(horizon_label) {
  file.path(FIGURE_DIR, paste0("t1_loveplot_hdpsm_", horizon_label, ".png"))
}

write_utf8_csv <- function(df, path) {
  utils::write.table(
    df,
    file = path,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE,
    quote = TRUE,
    qmethod = "double",
    fileEncoding = "UTF-8"
  )
}

main <- function() {
  message("Reading T1 main-analysis input from CSV ...")
  dat <- read_main_input()
  message(
    "  rows = ", nrow(dat),
    " | clones = ", dplyr::n_distinct(dat$clone_id),
    " | patients = ", dplyr::n_distinct(dat$pid)
  )

  df <- build_patient_level(dat)
  message(
    "Collapsed to patient level ... ",
    "n = ", nrow(df),
    " | GLP1RA = ", sum(df$exposure == 1L, na.rm = TRUE),
    " | SGLT2I = ", sum(df$exposure == 0L, na.rm = TRUE)
  )

  message("Reading hdPS empirical indicator matrix ...")
  hdps_matrix <- read_hdps_matrix()
  df_hdps <- df %>%
    dplyr::left_join(hdps_matrix, by = "pid")

  hdps_cols <- setdiff(names(hdps_matrix), "pid")
  df_hdps <- df_hdps %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(hdps_cols), ~ dplyr::coalesce(., 0L)))

  candidate_scores <- rank_hdps_candidates(df_hdps, hdps_cols)
  if (nrow(candidate_scores) == 0L) {
    stop("No empirical hdPS candidates passed the minimum frequency screen.")
  }

  selected_hdps_vars <- candidate_scores %>%
    dplyr::slice_head(n = MAX_HDPS_ADDED) %>%
    dplyr::pull(var)
  n_hdps_added <- length(selected_hdps_vars)
  selected_outfile <- file.path(TABLE_DIR, "t1_hdpsm_selected_vars.csv")
  write_utf8_csv(candidate_scores %>% dplyr::mutate(selected = var %in% selected_hdps_vars), selected_outfile)
  message("  Selected ", n_hdps_added, " empirical hdPS variables.")

  selected_vars <- c(hdps_base_covariates(), selected_hdps_vars)
  missing_covariates <- setdiff(selected_vars, names(df_hdps))
  if (length(missing_covariates) > 0L) {
    stop("Missing hdPS model variables: ", paste(missing_covariates, collapse = ", "))
  }

  message("Fitting high-dimensional propensity score model ...")
  ps_formula <- stats::as.formula(paste("exposure ~", paste(selected_vars, collapse = " + ")))
  ps_fit <- stats::glm(ps_formula, data = df_hdps, family = stats::binomial(), control = list(maxit = 50))
  df_hdps$ps <- pmin(pmax(stats::predict(ps_fit, type = "response"), 0.01), 0.99)
  df_hdps$logit_ps <- stats::qlogis(df_hdps$ps)
  caliper <- 0.2 * stats::sd(df_hdps$logit_ps, na.rm = TRUE)
  message(sprintf("  Caliper on logit(hdPS) scale = %.4f", caliper))

  message("Running 1:1 greedy nearest-neighbour hdPS matching without replacement ...")
  df_matched <- greedy_match(df_hdps, caliper = caliper)
  if (nrow(df_matched) == 0L) {
    stop("No matched pairs found within the specified caliper.")
  }
  n_pairs <- dplyr::n_distinct(df_matched$subclass)
  message("  Matched: ", n_pairs, " pairs (", nrow(df_matched), " total)")

  bal_before <- balance_table(df_hdps, selected_vars) %>%
    dplyr::select(covariate, smd_before = smd, abs_smd_before = abs_smd)
  bal_after <- balance_table(df_matched, selected_vars) %>%
    dplyr::select(covariate, smd_after = smd, abs_smd_after = abs_smd)
  balance_base <- dplyr::inner_join(bal_before, bal_after, by = "covariate") %>%
    dplyr::mutate(is_hdps_empirical = covariate %in% selected_hdps_vars) %>%
    dplyr::arrange(dplyr::desc(abs_smd_after))
  n_imbalanced <- sum(balance_base$abs_smd_after > 0.10, na.rm = TRUE)
  message("  Covariates |SMD| > 0.10 after hdPS matching: ", n_imbalanced)

  outcomes <- list(
    c("Recurrent ischemic stroke", "event_stroke_recur_day"),
    c("MACE-H composite", "event_maceh_day"),
    c("Any stroke", "event_stroke_any_day"),
    c("Acute MI", "event_mi_day"),
    c("HHF", "event_hhf_day"),
    c("Hemorrhagic stroke", "event_hemorrhagic_stroke_day")
  )

  all_results <- list()
  for (horizon in HORIZONS) {
    message("Fitting outcome models for horizon ", horizon$label, " (", horizon$days, " days) ...")
    results <- dplyr::bind_rows(lapply(
      outcomes,
      function(x) fit_one_outcome(df_matched, x[[1]], x[[2]], horizon, n_pairs, n_hdps_added)
    ))
    balance <- balance_base %>% dplyr::mutate(horizon = horizon$label, .before = 1)

    res_file <- result_outfile(horizon$label)
    bal_file <- balance_outfile(horizon$label)
    fig_file <- loveplot_outfile(horizon$label)

    write_utf8_csv(results, res_file)
    write_utf8_csv(balance, bal_file)
    make_love_plot(balance, fig_file)

    all_results[[horizon$label]] <- results
    message("Outputs written for ", horizon$label, ":")
    message("  ", res_file)
    message("  ", bal_file)
    message("  ", fig_file)
  }

  message("Selected hdPS variables written:")
  message("  ", selected_outfile)
  print(dplyr::bind_rows(all_results))
}

if (!identical(Sys.getenv("T1_HDPSM_AUTORUN", "1"), "0")) {
  main()
}

