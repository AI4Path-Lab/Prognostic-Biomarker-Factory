#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(glmnet)
  library(randomForestSRC)
  library(ggplot2)
})

can_umap <- requireNamespace("uwot", quietly = TRUE)

args <- commandArgs(trailingOnly = TRUE)
kv <- list()
for (a in args) {
  sp <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(sp) >= 2) kv[[sp[1]]] <- paste(sp[-1], collapse = "=")
}
get_arg <- function(x, default = NULL) if (!is.null(kv[[x]])) kv[[x]] else default

cfg <- list(
  expr_dir = get_arg("expr_dir", "."),
  clinical_file = get_arg("clinical_file", "panclinical.tsv"),
  output_dir = get_arg("output_dir", "biomarkerfactory_redone_output"),
  resamples = as.integer(get_arg("resamples", "10")),
  seed = as.integer(get_arg("seed", "1")),

  min_n = as.integer(get_arg("min_n", "30")),
  min_events = as.integer(get_arg("min_events", "10")),
  min_response_total = as.integer(get_arg("min_response_total", "60")),
  min_response_minority = as.integer(get_arg("min_response_minority", "8")),

  expr_mean_cut = as.numeric(get_arg("expr_mean_cut", "0.1")),
  expr_detect_cut = as.numeric(get_arg("expr_detect_cut", "0")),
  expr_detect_frac = as.numeric(get_arg("expr_detect_frac", "0.2")),
  variance_mode = get_arg("variance_mode", "mad"),
  variance_top_frac = as.numeric(get_arg("variance_top_frac", "0.25")),
  zscore = tolower(get_arg("zscore", "true")) == "true",
  log1p = tolower(get_arg("log1p", "true")) == "true",

  candidate_top_n = as.integer(get_arg("candidate_top_n", "300")),
  adjusted_top_n = as.integer(get_arg("adjusted_top_n", "1000")),
  response_top_n = as.integer(get_arg("response_top_n", "300")),

  train_frac = as.numeric(get_arg("train_frac", "0.6")),
  valid_frac = as.numeric(get_arg("valid_frac", "0.2")),
  horizons_years = as.numeric(strsplit(get_arg("horizons_years", "1,3,5"), ",")[[1]]),

  elastic_alpha = as.numeric(get_arg("elastic_alpha", "0.5")),
  max_rsf_genes = as.integer(get_arg("max_rsf_genes", "300")),
  max_umap_genes = as.integer(get_arg("max_umap_genes", "300"))
)

set.seed(cfg$seed)
dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

`%chin0%` <- function(x, table) x[x %chin% table]

safe_path <- function(x) gsub("[^A-Za-z0-9_.-]", "_", x)

read_delim_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") data.table::fread(path) else data.table::fread(path, sep = "\t")
}

find_expr_files <- function(expr_dir, clinical_file) {
  files <- list.files(expr_dir, full.names = TRUE)
  files <- files[file.info(files)$isdir == FALSE]
  files <- files[basename(files) != basename(clinical_file)]
  files <- files[grepl("_expression_matrix\\.(tsv|txt|csv)$", basename(files), ignore.case = TRUE)]
  files
}

read_expr_matrix <- function(path) {
  x <- read_delim_auto(path)
  if (ncol(x) < 3) stop(sprintf("Expression file %s has <3 columns", path))
  gene_col <- names(x)[1]
  genes <- as.character(x[[gene_col]])
  x[[gene_col]] <- NULL
  mat <- as.matrix(x)
  suppressWarnings(mode(mat) <- "numeric")
  rownames(mat) <- genes
  mat
}

clean_text <- function(x) {
  y <- trimws(as.character(x))
  y <- gsub("^'+", "", y)
  y <- trimws(y)
  bad <- c(
    "", "NA", "N/A", "na", "n/a",
    "not reported", "Not Reported",
    "unknown", "Unknown",
    "--", "[Not Available]", "[Unknown]",
    "not available", "Not Available",
    "not applicable", "Not Applicable"
  )
  y[y %chin% bad] <- NA_character_
  y
}

as_num_clean <- function(x) {
  y <- clean_text(x)
  suppressWarnings(as.numeric(y))
}

mode_nonmissing <- function(x) {
  y <- x[!is.na(x) & nzchar(as.character(x))]
  if (!length(y)) return(NA_character_)
  names(sort(table(y), decreasing = TRUE))[1]
}

sanitize_gene_names <- function(genes) {
  gene_raw <- as.character(genes)
  gene_safe <- gene_raw
  gene_safe <- gsub("-", "", gene_safe)
  gene_safe <- gsub("[^A-Za-z0-9_.]", "", gene_safe)

  starts_bad <- grepl("^[0-9]", gene_safe)
  gene_safe[starts_bad] <- paste0("G", gene_safe[starts_bad])

  empty <- is.na(gene_safe) | !nzchar(gene_safe)
  gene_safe[empty] <- paste0("GENE_EMPTY_", which(empty))

  dup <- duplicated(gene_safe) | duplicated(gene_safe, fromLast = TRUE)
  if (any(dup)) {
    groups <- split(seq_along(gene_safe), gene_safe)
    for (idx in groups) {
      if (length(idx) > 1) gene_safe[idx] <- paste0(gene_safe[idx], "_dup", seq_along(idx))
    }
  }

  data.table(gene_raw = gene_raw, gene_safe = gene_safe)
}

restore_gene_vector <- function(x, gene_map) {
  x <- as.character(x)
  m <- match(x, gene_map$gene_safe)
  ifelse(!is.na(m), gene_map$gene_raw[m], x)
}

restore_gene_string <- function(x, gene_map) {
  if (is.na(x) || !nzchar(as.character(x))) return(x)
  gs <- trimws(strsplit(as.character(x), ";", fixed = TRUE)[[1]])
  paste(restore_gene_vector(gs, gene_map), collapse = ";")
}

restore_gene_table <- function(dt, gene_map, gene_col = "gene", subset_col = "genes") {
  dt <- as.data.table(copy(dt))
  if (nrow(dt) == 0) return(dt)

  if (gene_col %chin% names(dt)) {
    safe_col <- paste0(gene_col, "_safe")
    dt[, (safe_col) := get(gene_col)]
    dt[, (gene_col) := restore_gene_vector(get(gene_col), gene_map)]
  }

  if (subset_col %chin% names(dt)) {
    safe_col <- paste0(subset_col, "_safe")
    dt[, (safe_col) := get(subset_col)]
    dt[, (subset_col) := vapply(get(subset_col), restore_gene_string, character(1), gene_map = gene_map)]
  }

  dt
}

standardize_stage <- function(x) {
  y <- clean_text(x)
  y <- toupper(y)
  y <- gsub("STAGE", "", y)
  y <- gsub("[ABC ]", "", y)
  y <- trimws(y)
  y[y %chin% c("I", "II", "III", "IV")] <- paste0("Stage_", y[y %chin% c("I", "II", "III", "IV")])
  y[!grepl("^Stage_", y)] <- NA_character_
  y
}

standardize_grade <- function(x) {
  y <- clean_text(x)
  y <- toupper(y)
  y <- gsub("GRADE", "", y)
  y <- gsub("G", "", y)
  y <- trimws(y)
  y[y %chin% c("1", "2", "3", "4")] <- paste0("Grade_", y[y %chin% c("1", "2", "3", "4")])
  y[!grepl("^Grade_", y)] <- NA_character_
  y
}

collapse_response_binary <- function(x) {
  y <- clean_text(x)
  out <- rep(NA_character_, length(y))
  out[y %chin% c("Complete Response", "Partial Response", "CR", "PR")] <- "Responder"
  out[y %chin% c("Stable Disease", "Progressive Disease", "SD", "PD")] <- "NonResponder"
  out
}

prepare_clinical_and_treatment <- function(clin_raw) {
  clin <- copy(as.data.table(clin_raw))

  req <- c(
    "project.project_id",
    "cases.case_id",
    "cases.submitter_id",
    "demographic.vital_status",
    "demographic.days_to_death"
  )

  miss <- setdiff(req, names(clin))
  if (length(miss)) {
    stop(sprintf(
      "Clinical file missing required columns: %s",
      paste(miss, collapse = ", ")
    ))
  }

  for (nm in names(clin)) {
    if (is.character(clin[[nm]]) || is.factor(clin[[nm]])) {
      set(clin, j = nm, value = clean_text(clin[[nm]]))
    }
  }

  clin[, cohort := clean_text(project.project_id)]
  clin[, case_id := clean_text(cases.submitter_id)]
  clin[, gdc_case_id := clean_text(cases.case_id)]

  clin[, age := NA_real_]

  if ("demographic.age_at_index" %chin% names(clin)) {
    clin[, age := as_num_clean(demographic.age_at_index)]
  }

  if ("diagnoses.age_at_diagnosis" %chin% names(clin)) {
    aad <- as_num_clean(clin[["diagnoses.age_at_diagnosis"]]) / 365.25
    idx <- which(is.na(clin$age) & is.finite(aad))

    if (length(idx)) {
      clin[idx, age := aad[idx]]
    }
  }

  clin[!is.finite(age) | age <= 0 | age > 120, age := NA_real_]

  clin[, sex := NA_character_]

  if ("demographic.gender" %chin% names(clin)) {
    clin[, sex := clean_text(demographic.gender)]
  }

  if ("demographic.sex_at_birth" %chin% names(clin)) {
    sx2 <- clean_text(clin[["demographic.sex_at_birth"]])
    idx <- which(is.na(clin$sex) & !is.na(sx2))

    if (length(idx)) {
      clin[idx, sex := sx2[idx]]
    }
  }

  clin[, sex := tolower(sex)]
  clin[!(sex %chin% c("male", "female")), sex := NA_character_]

  clin[, stage := NA_character_]

  stage_cols <- intersect(
    c(
      "diagnoses.ajcc_pathologic_stage",
      "diagnoses.ajcc_clinical_stage",
      "diagnoses.figo_stage"
    ),
    names(clin)
  )

  for (nm in stage_cols) {
    st <- standardize_stage(clin[[nm]])
    idx <- which(is.na(clin$stage) & !is.na(st))

    if (length(idx)) {
      clin[idx, stage := st[idx]]
    }
  }

  clin[, grade := NA_character_]

  grade_cols <- intersect(
    c("diagnoses.tumor_grade", "diagnoses.grade"),
    names(clin)
  )

  for (nm in grade_cols) {
    gr <- standardize_grade(clin[[nm]])
    idx <- which(is.na(clin$grade) & !is.na(gr))

    if (length(idx)) {
      clin[idx, grade := gr[idx]]
    }
  }

  clin[, death_days := as_num_clean(demographic.days_to_death)]

  if ("diagnoses.days_to_last_follow_up" %chin% names(clin)) {
    clin[, followup_days := as_num_clean(diagnoses.days_to_last_follow_up)]
  } else {
    clin[, followup_days := NA_real_]
  }

  if ("cases.days_to_lost_to_followup" %chin% names(clin)) {
    lost <- as_num_clean(clin[["cases.days_to_lost_to_followup"]])
    idx <- which(is.na(clin$followup_days) & is.finite(lost))

    if (length(idx)) {
      clin[idx, followup_days := lost[idx]]
    }
  }

  clin[, OS_event := fifelse(
    tolower(clean_text(demographic.vital_status)) == "dead",
    1L,
    0L
  )]

  clin[, OS_time := fifelse(
    OS_event == 1L,
    death_days,
    followup_days
  )]

  clin[!is.finite(OS_time) | OS_time <= 0, OS_time := NA_real_]

  clin <- clin[
    !is.na(cohort) &
      !is.na(case_id) &
      nzchar(case_id)
  ]

  clin[, has_survival := (
    !is.na(OS_time) &
      is.finite(OS_time) &
      OS_time > 0 &
      !is.na(OS_event)
  )]

  setorder(
    clin,
    case_id,
    -has_survival,
    -OS_event,
    -OS_time
  )

  clin_unique <- clin[!duplicated(case_id)]

  treatment <- data.table()

  tcols <- c(
    "treatments.therapeutic_agents",
    "treatments.treatment_type",
    "treatments.treatment_outcome"
  )

  if (all(tcols %chin% names(clin))) {
    treatment <- copy(clin[
      !is.na(case_id) &
        !is.na(cohort) &
        !is.na(treatments.therapeutic_agents) &
        !is.na(treatments.treatment_outcome),
      .(
        cohort,
        case_id,
        therapeutic_agent = clean_text(treatments.therapeutic_agents),
        treatment_type = clean_text(treatments.treatment_type),
        treatment_outcome = clean_text(treatments.treatment_outcome)
      )
    ])

    treatment[, response_binary := collapse_response_binary(treatment_outcome)]

    treatment <- treatment[
      !is.na(therapeutic_agent) &
        !is.na(response_binary),
      .(
        cohort = mode_nonmissing(cohort),
        case_id = mode_nonmissing(case_id),
        therapeutic_agent = mode_nonmissing(therapeutic_agent),
        treatment_type = mode_nonmissing(treatment_type),
        treatment_outcome = mode_nonmissing(treatment_outcome),
        response_binary = mode_nonmissing(response_binary)
      ),
      by = .(cohort, case_id, therapeutic_agent)
    ]
  }

  model_clin <- clin_unique[, .(
    cohort,
    case_id,
    gdc_case_id,
    OS_time,
    OS_event,
    age,
    sex,
    stage,
    grade
  )]

  list(
    clin = model_clin,
    treatment = treatment
  )
}

align_expr_clin <- function(expr, clin) {
  expr_case_raw <- colnames(expr)
  expr_case_norm <- trimws(sub("_[xy]$", "", expr_case_raw))
  clin_ids <- trimws(as.character(clin$case_id))
  m <- match(expr_case_norm, clin_ids)
  keep <- !is.na(m)

  if (!any(keep)) {
    return(list(expr = expr[, 0, drop = FALSE], clin = clin[0], n_missing_clinical = sum(!keep)))
  }

  expr2 <- expr[, keep, drop = FALSE]
  clin2 <- copy(clin[m[keep]])
  colnames(expr2) <- clin2$case_id
  stopifnot(ncol(expr2) == nrow(clin2))

  list(expr = expr2, clin = clin2, n_missing_clinical = sum(!keep))
}

preprocess_cohort_data <- function(expr_raw, clin_all, treatment_all, cohort, cdir) {
  cohort_name <- cohort
  clin <- copy(clin_all[cohort == cohort_name])
  aln <- align_expr_clin(expr_raw, clin)
  expr <- aln$expr
  clin <- aln$clin

  if (cfg$log1p) {
    if (max(expr, na.rm = TRUE) > 50) expr <- log1p(expr)
  }

  gene_map <- sanitize_gene_names(rownames(expr))
  rownames(expr) <- gene_map$gene_safe

  fwrite(gene_map, file.path(cdir, "gene_name_map.csv"))

  # Initial expression-level cleaning happens here once.
  ok_cases <- !is.na(clin$OS_time) & is.finite(clin$OS_time) & clin$OS_time > 0 & !is.na(clin$OS_event)
  expr <- expr[, ok_cases, drop = FALSE]
  clin <- clin[ok_cases]

  mean_expr <- rowMeans(expr, na.rm = TRUE)
  det_frac <- rowMeans(expr > cfg$expr_detect_cut, na.rm = TRUE)
  keep_expr <- (mean_expr > cfg$expr_mean_cut) | (det_frac > cfg$expr_detect_frac)
  expr <- expr[keep_expr, , drop = FALSE]

  spread <- if (cfg$variance_mode == "var") apply(expr, 1, var, na.rm = TRUE) else apply(expr, 1, mad, na.rm = TRUE)
  spread[!is.finite(spread)] <- 0
  cutoff <- quantile(spread, probs = max(0, 1 - cfg$variance_top_frac), na.rm = TRUE)
  expr <- expr[spread >= cutoff, , drop = FALSE]

  if (cfg$zscore && nrow(expr) > 0) {
    expr <- t(scale(t(expr)))
    expr[!is.finite(expr)] <- 0
  }

  treat <- treatment_all[cohort == cohort_name & case_id %chin% clin$case_id]

  fwrite(data.table(
    cohort = cohort_name,
    n_cases_raw = nrow(aln$clin),
    n_cases_survival = nrow(clin),
    n_events = sum(clin$OS_event, na.rm = TRUE),
    n_genes_after_filter = nrow(expr),
    n_missing_clinical = aln$n_missing_clinical
  ), file.path(cdir, "preprocess_summary.csv"))

  list(
    cohort = cohort_name,
    expr = expr,
    clin = clin,
    treatment = treat,
    gene_map = gene_map
  )
}

cox_power_events <- function(hr = 1.5, alpha = 0.05, power = 0.8, prop = 0.5) {
  za <- qnorm(1 - alpha / 2)
  zb <- qnorm(power)
  ((za + zb)^2) / ((log(hr)^2) * prop * (1 - prop))
}

run_power_tests <- function(obj) {
  clin <- obj$clin
  tr <- obj$treatment

  survival_events <- sum(clin$OS_event, na.rm = TRUE)
  n_cases <- nrow(clin)

  resp_power <- data.table()
  if (nrow(tr)) {
    resp_power <- tr[, .(
      n_response_total = .N,
      n_response_positive = sum(response_binary == "Responder", na.rm = TRUE),
      n_response_negative = sum(response_binary == "NonResponder", na.rm = TRUE)
    ), by = .(cohort, therapeutic_agent, treatment_type)]
    resp_power[, n_response_minority := pmin(n_response_positive, n_response_negative)]
    resp_power[, response_eligible := n_response_total >= cfg$min_response_total & n_response_minority >= cfg$min_response_minority]
  }

  power <- data.table(
    cohort = obj$cohort,
    n_cases = n_cases,
    n_survival_events = survival_events,
    required_events_hr_1_5 = cox_power_events(1.5),
    required_events_hr_2_0 = cox_power_events(2.0),
    eligible_survival_univariate = n_cases >= cfg$min_n & survival_events >= cfg$min_events,
    eligible_survival_adjusted = n_cases >= cfg$min_n & survival_events >= cfg$min_events,
    eligible_elastic_net = survival_events >= cfg$min_events,
    eligible_rsf = survival_events >= cfg$min_events
  )

  list(survival = power, response = resp_power)
}

drop_bad_covariates <- function(dt, vars, outcome_col = "OS_event", min_nonmissing = 10, min_level_n = 3) {
  vars <- unique(vars[vars %chin% names(dt)])
  keep_vars <- character()

  for (nm in vars) {
    v <- dt[[nm]]

    if (is.numeric(v) || is.integer(v)) {
      vv <- v[is.finite(v) & !is.na(v)]
      if (length(vv) < min_nonmissing) next
      if (length(unique(vv)) < 2) next
      if (stats::sd(vv, na.rm = TRUE) <= 0) next
      keep_vars <- c(keep_vars, nm)
    } else {
      f <- droplevels(factor(v))
      ok <- !is.na(f)
      tab <- table(f[ok])
      if (sum(ok) < min_nonmissing) next
      if (length(tab) < 2) next
      if (any(tab < min_level_n)) next

      if (outcome_col %chin% names(dt)) {
        bad_sep <- FALSE
        for (lv in names(tab)) {
          idx <- ok & f == lv
          yy <- dt[[outcome_col]][idx]
          yy <- yy[!is.na(yy)]
          if (length(yy) > 0 && length(unique(yy)) < 2 && sum(idx) < 10) bad_sep <- TRUE
        }
        if (bad_sep) next
      }

      keep_vars <- c(keep_vars, nm)
    }
  }

  unique(keep_vars)
}

safe_formula <- function(lhs, rhs) {
  rhs <- rhs[nzchar(rhs)]
  if (!length(rhs)) as.formula(paste(lhs, "~ 1")) else as.formula(paste(lhs, "~", paste(rhs, collapse = " + ")))
}

safe_coxph <- function(form, data, ties = "efron", x = TRUE) {
  fit <- try(suppressWarnings(coxph(form, data = data, ties = ties, x = x)), silent = TRUE)
  if (inherits(fit, "try-error") || is.null(fit)) return(NULL)

  cf <- try(coef(fit), silent = TRUE)
  if (!inherits(cf, "try-error") && length(cf) > 0 && any(!is.finite(cf))) return(NULL)

  vv <- try(vcov(fit), silent = TRUE)
  if (!inherits(vv, "try-error") && length(vv) > 0 && any(!is.finite(vv))) return(NULL)

  fit
}

surv_cindex <- function(time, event, lp) {
  ok <- is.finite(lp) & !is.na(time) & !is.na(event)
  if (sum(ok) < 5 || length(unique(lp[ok])) < 2) return(NA_real_)
  s <- try(summary(coxph(Surv(time[ok], event[ok]) ~ lp[ok])), silent = TRUE)
  if (inherits(s, "try-error")) return(NA_real_)
  unname(s$concordance[1])
}

time_auc_simple <- function(time, event, lp, horizon_days) {
  y <- as.integer(event == 1 & time <= horizon_days)
  keep <- !is.na(y) & is.finite(lp) & time > 0
  if (sum(keep) < 5 || length(unique(y[keep])) < 2) return(NA_real_)
  ord <- order(lp[keep], decreasing = TRUE)
  y <- y[keep][ord]
  pos <- sum(y == 1)
  neg <- sum(y == 0)
  if (pos == 0 || neg == 0) return(NA_real_)
  tpr <- cumsum(y == 1) / pos
  fpr <- cumsum(y == 0) / neg
  sum(diff(c(0, fpr)) * (head(c(0, tpr), -1) + tail(c(0, tpr), -1)) / 2, na.rm = TRUE)
}

calibration_slope_binary <- function(y, score) {
  keep <- !is.na(y) & is.finite(score)
  if (sum(keep) < 20 || length(unique(y[keep])) < 2) return(c(intercept = NA_real_, slope = NA_real_))
  fit <- try(glm(y[keep] ~ score[keep], family = binomial()), silent = TRUE)
  if (inherits(fit, "try-error")) return(c(intercept = NA_real_, slope = NA_real_))
  c(intercept = unname(coef(fit)[1]), slope = unname(coef(fit)[2]))
}

auc_binary <- function(y, p) {
  keep <- !is.na(y) & is.finite(p)
  y <- as.integer(y[keep])
  p <- p[keep]
  if (length(y) < 5 || length(unique(y)) < 2) return(NA_real_)
  ord <- order(p, decreasing = TRUE)
  y <- y[ord]
  pos <- sum(y == 1)
  neg <- sum(y == 0)
  if (pos == 0 || neg == 0) return(NA_real_)
  tpr <- cumsum(y == 1) / pos
  fpr <- cumsum(y == 0) / neg
  sum(diff(c(0, fpr)) * (head(c(0, tpr), -1) + tail(c(0, tpr), -1)) / 2, na.rm = TRUE)
}

clinical_tiers <- list(
  tier0 = character(),
  tier1 = c("age"),
  tier2 = c("age", "sex"),
  tier3 = c("age", "sex", "stage"),
  tier4 = c("age", "sex", "stage", "grade")
)

fit_clinical_cox <- function(clin) {
  dt0 <- copy(clin)
  dt0 <- dt0[!is.na(OS_time) & is.finite(OS_time) & OS_time > 0 & !is.na(OS_event)]
  empty <- list(
    fit = NULL,
    formula = as.formula("Surv(OS_time, OS_event) ~ 1"),
    tier = "tier0",
    lp = rep(0, nrow(dt0)),
    data = dt0,
    cindex = NA_real_,
    status = "null_baseline",
    reason = NA_character_
  )

  if (nrow(dt0) < cfg$min_n || sum(dt0$OS_event, na.rm = TRUE) < cfg$min_events) {
    empty$status <- "skipped"
    empty$reason <- "too_few_cases_or_events"
    return(empty)
  }

  best <- NULL

  for (tn in names(clinical_tiers)) {
    vars <- clinical_tiers[[tn]]
    vars <- drop_bad_covariates(dt0, vars, outcome_col = "OS_event")
    form <- safe_formula("Surv(OS_time, OS_event)", vars)
    ccvars <- intersect(all.vars(form), names(dt0))
    dt <- dt0[complete.cases(dt0[, ..ccvars])]
    if (nrow(dt) < cfg$min_n || sum(dt$OS_event, na.rm = TRUE) < cfg$min_events) next

    fit <- safe_coxph(form, dt, ties = "efron", x = TRUE)
    if (is.null(fit)) next

    lp <- try(as.numeric(predict(fit, newdata = dt, type = "lp")), silent = TRUE)
    if (inherits(lp, "try-error") || any(!is.finite(lp))) lp <- rep(0, nrow(dt))

    best <- list(
      fit = fit,
      formula = form,
      tier = tn,
      lp = lp,
      data = dt,
      cindex = surv_cindex(dt$OS_time, dt$OS_event, lp),
      status = "ok",
      reason = NA_character_
    )
  }

  if (is.null(best)) {
    empty$status <- "null_baseline"
    empty$reason <- "no_working_clinical_cox"
    empty$cindex <- surv_cindex(dt0$OS_time, dt0$OS_event, empty$lp)
    return(empty)
  }

  best
}

run_univariate_cox <- function(obj) {
  expr <- obj$expr
  clin <- obj$clin
  cohort <- obj$cohort
  genes <- rownames(expr)
  out <- vector("list", length(genes))

  time <- clin$OS_time
  event <- clin$OS_event

  for (i in seq_along(genes)) {
    g <- genes[i]
    x <- as.numeric(expr[g, ])
    dt <- data.table(time = time, event = event, x = x)
    dt <- dt[!is.na(time) & is.finite(time) & time > 0 & !is.na(event) & is.finite(x)]

    if (nrow(dt) < cfg$min_n || sum(dt$event, na.rm = TRUE) < cfg$min_events || length(unique(dt$x)) < 2) {
      out[[i]] <- data.table(
        cohort = cohort, gene = g, beta = NA_real_, HR = NA_real_,
        lower_CI = NA_real_, upper_CI = NA_real_,
        p_wald = NA_real_, q_bh = NA_real_,
        concordance = NA_real_, status = "skipped", reason = "too_few_or_constant"
      )
      next
    }

    fit <- safe_coxph(Surv(time, event) ~ x, dt, ties = "efron", x = TRUE)
    if (is.null(fit)) {
      out[[i]] <- data.table(
        cohort = cohort, gene = g, beta = NA_real_, HR = NA_real_,
        lower_CI = NA_real_, upper_CI = NA_real_,
        p_wald = NA_real_, q_bh = NA_real_,
        concordance = NA_real_, status = "failed", reason = "cox_failed"
      )
      next
    }

    s <- summary(fit)
    ci <- try(suppressWarnings(confint.default(fit)), silent = TRUE)
    if (inherits(ci, "try-error")) ci <- matrix(c(NA_real_, NA_real_), nrow = 1)

    out[[i]] <- data.table(
      cohort = cohort,
      gene = g,
      beta = unname(coef(fit)[1]),
      HR = unname(exp(coef(fit)[1])),
      lower_CI = unname(exp(ci[1])),
      upper_CI = unname(exp(ci[2])),
      p_wald = unname(s$coefficients[1, "Pr(>|z|)"]),
      q_bh = NA_real_,
      concordance = unname(s$concordance[1]),
      status = "ok",
      reason = NA_character_
    )
  }

  res <- rbindlist(out, fill = TRUE)
  if (nrow(res)) res[, q_bh := p.adjust(p_wald, method = "BH")]
  res
}

run_augmented_gene_cox <- function(obj, uv, clinical) {
  expr <- obj$expr
  clin <- obj$clin
  cohort <- obj$cohort

  uv2 <- copy(uv)
  uv2[, abs_log_hr := suppressWarnings(abs(log(HR)))]
  uv2[!is.finite(abs_log_hr), abs_log_hr := 0]

  genes <- uv2[status == "ok"][order(q_bh, p_wald, -abs_log_hr)][1:min(cfg$adjusted_top_n, .N), gene]
  genes <- intersect(unique(genes), rownames(expr))

  empty <- data.table(
    cohort = character(), gene = character(), clinical_tier = character(),
    HR_univ = numeric(), q_univ = numeric(),
    HR_adj = numeric(), lower_CI_adj = numeric(), upper_CI_adj = numeric(),
    p_adj = numeric(), q_adj = numeric(),
    clinical_cindex = numeric(), augmented_cindex = numeric(),
    delta_cindex = numeric(), lrt_p_vs_clinical = numeric(),
    AIC_clinical = numeric(), AIC_augmented = numeric(),
    status = character(), reason = character()
  )

  if (!length(genes)) return(empty)

  base_fit <- clinical$fit
  base_dt <- clinical$data
  base_form <- clinical$formula
  base_c <- clinical$cindex

  out <- list()
  k <- 1L

  for (g in genes) {
    dt <- copy(clin)
    dt[, gene_x := as.numeric(expr[g, ])]
    dt[!is.finite(gene_x), gene_x := NA_real_]

    if (nrow(dt) < cfg$min_n || sum(dt$OS_event, na.rm = TRUE) < cfg$min_events || length(unique(na.omit(dt$gene_x))) < 2) {
      out[[k]] <- data.table(cohort = cohort, gene = g, clinical_tier = clinical$tier,
                             HR_univ = uv[gene == g]$HR[1], q_univ = uv[gene == g]$q_bh[1],
                             HR_adj = NA_real_, lower_CI_adj = NA_real_, upper_CI_adj = NA_real_,
                             p_adj = NA_real_, q_adj = NA_real_, clinical_cindex = base_c,
                             augmented_cindex = NA_real_, delta_cindex = NA_real_,
                             lrt_p_vs_clinical = NA_real_, AIC_clinical = NA_real_,
                             AIC_augmented = NA_real_, status = "skipped", reason = "too_few_or_constant")
      k <- k + 1L
      next
    }

    rhs <- setdiff(all.vars(base_form), c("Surv", "OS_time", "OS_event"))
    rhs <- unique(c(rhs, "gene_x"))
    form <- safe_formula("Surv(OS_time, OS_event)", rhs)
    ccvars <- intersect(all.vars(form), names(dt))
    dt_cc <- dt[complete.cases(dt[, ..ccvars])]

    if (nrow(dt_cc) < cfg$min_n || sum(dt_cc$OS_event, na.rm = TRUE) < cfg$min_events || length(unique(dt_cc$gene_x)) < 2) {
      out[[k]] <- data.table(cohort = cohort, gene = g, clinical_tier = clinical$tier,
                             HR_univ = uv[gene == g]$HR[1], q_univ = uv[gene == g]$q_bh[1],
                             HR_adj = NA_real_, lower_CI_adj = NA_real_, upper_CI_adj = NA_real_,
                             p_adj = NA_real_, q_adj = NA_real_, clinical_cindex = base_c,
                             augmented_cindex = NA_real_, delta_cindex = NA_real_,
                             lrt_p_vs_clinical = NA_real_, AIC_clinical = NA_real_,
                             AIC_augmented = NA_real_, status = "skipped", reason = "complete_case_too_small")
      k <- k + 1L
      next
    }

    fit <- safe_coxph(form, dt_cc, ties = "efron", x = TRUE)
    if (is.null(fit)) {
      out[[k]] <- data.table(cohort = cohort, gene = g, clinical_tier = clinical$tier,
                             HR_univ = uv[gene == g]$HR[1], q_univ = uv[gene == g]$q_bh[1],
                             HR_adj = NA_real_, lower_CI_adj = NA_real_, upper_CI_adj = NA_real_,
                             p_adj = NA_real_, q_adj = NA_real_, clinical_cindex = base_c,
                             augmented_cindex = NA_real_, delta_cindex = NA_real_,
                             lrt_p_vs_clinical = NA_real_, AIC_clinical = NA_real_,
                             AIC_augmented = NA_real_, status = "failed", reason = "cox_failed")
      k <- k + 1L
      next
    }

    s <- summary(fit)
    cr <- which(rownames(s$coefficients) == "gene_x")
    ci <- try(suppressWarnings(confint.default(fit)), silent = TRUE)
    if (inherits(ci, "try-error")) {
      ci <- matrix(NA_real_, nrow = length(coef(fit)), ncol = 2, dimnames = list(names(coef(fit)), c("2.5 %", "97.5 %")))
    }

    lp <- try(as.numeric(predict(fit, newdata = dt_cc, type = "lp")), silent = TRUE)
    if (inherits(lp, "try-error") || any(!is.finite(lp))) lp <- rep(0, nrow(dt_cc))
    aug_c <- surv_cindex(dt_cc$OS_time, dt_cc$OS_event, lp)

    lrt_p <- NA_real_
    aic_base <- NA_real_
    if (!is.null(base_fit)) {
      base_rhs <- setdiff(all.vars(base_form), c("Surv", "OS_time", "OS_event"))
      base_refit <- safe_coxph(safe_formula("Surv(OS_time, OS_event)", base_rhs), dt_cc, ties = "efron", x = TRUE)
      if (!is.null(base_refit)) {
        lrt <- try(anova(base_refit, fit, test = "LRT"), silent = TRUE)
        if (!inherits(lrt, "try-error")) {
          ldf <- as.data.frame(lrt)
          pcol <- intersect(c("P(>|Chi|)", "Pr(>|Chi|)", "Pr(>Chi)"), names(ldf))
          if (length(pcol) && nrow(ldf) >= 2) lrt_p <- ldf[2, pcol[1]]
        }
        aic_base <- AIC(base_refit)
      }
    }

    out[[k]] <- data.table(
      cohort = cohort,
      gene = g,
      clinical_tier = clinical$tier,
      HR_univ = uv[gene == g]$HR[1],
      q_univ = uv[gene == g]$q_bh[1],
      HR_adj = if (length(cr)) exp(s$coefficients[cr, "coef"]) else NA_real_,
      lower_CI_adj = if (length(cr) && "gene_x" %chin% rownames(ci)) exp(ci["gene_x", 1]) else NA_real_,
      upper_CI_adj = if (length(cr) && "gene_x" %chin% rownames(ci)) exp(ci["gene_x", 2]) else NA_real_,
      p_adj = if (length(cr)) s$coefficients[cr, "Pr(>|z|)"] else NA_real_,
      q_adj = NA_real_,
      clinical_cindex = base_c,
      augmented_cindex = aug_c,
      delta_cindex = if (is.finite(base_c) && is.finite(aug_c)) aug_c - base_c else NA_real_,
      lrt_p_vs_clinical = lrt_p,
      AIC_clinical = aic_base,
      AIC_augmented = AIC(fit),
      status = "ok",
      reason = NA_character_
    )
    k <- k + 1L
  }

  ans <- rbindlist(out, fill = TRUE)
  if (nrow(ans)) ans[, q_adj := p.adjust(p_adj, method = "BH")]
  ans
}

make_candidate_pool <- function(adj) {
  if (is.null(adj) || !nrow(adj)) return(character())
  x <- copy(adj[status == "ok"])
  if (!nrow(x)) return(character())

  x[, lrt_sort := fifelse(is.finite(lrt_p_vs_clinical), lrt_p_vs_clinical, Inf)]
  x[, q_sort := fifelse(is.finite(q_adj), q_adj, Inf)]
  x[, delta_sort := fifelse(is.finite(delta_cindex), delta_cindex, -Inf)]

  pool <- x[
    (is.finite(delta_cindex) & delta_cindex > 0) |
      (is.finite(lrt_p_vs_clinical) & lrt_p_vs_clinical <= 0.10) |
      (is.finite(q_adj) & q_adj <= 0.25)
  ][order(lrt_sort, q_sort, -delta_sort)]

  if (!nrow(pool)) pool <- x[order(lrt_sort, q_sort, -delta_sort)]

  unique(pool[1:min(cfg$candidate_top_n, .N), gene])
}

make_case_splits <- function(clin, resample_id) {
  set.seed(cfg$seed + resample_id)
  n <- nrow(clin)
  idx_event <- which(clin$OS_event == 1)
  idx_cens <- which(clin$OS_event == 0)

  split_one <- function(idx) {
    idx <- sample(idx)
    nidx <- length(idx)
    if (nidx == 0L) {
      return(list(train = integer(), valid = integer(), test = integer()))
    }

    ntr <- floor(nidx * cfg$train_frac)
    nva <- floor(nidx * cfg$valid_frac)

    train <- if (ntr > 0L) idx[seq_len(ntr)] else integer()

    v_start <- ntr + 1L
    v_end <- min(ntr + nva, nidx)
    valid <- if (v_start <= v_end) idx[v_start:v_end] else integer()

    t_start <- v_end + 1L
    test <- if (t_start <= nidx) idx[t_start:nidx] else integer()

    list(train = train, valid = valid, test = test)
  }

  se <- split_one(idx_event)
  sc <- split_one(idx_cens)

  list(
    train = sort(c(se$train, sc$train)),
    valid = sort(c(se$valid, sc$valid)),
    test = sort(c(se$test, sc$test))
  )
}

fit_gene_augmented_on_data <- function(expr, clin, gene, clinical_terms = NULL) {
  if (!(gene %chin% rownames(expr))) return(NULL)
  dt <- copy(clin)
  dt[, gene_x := as.numeric(expr[gene, ])]
  dt[!is.finite(gene_x), gene_x := NA_real_]

  if (is.null(clinical_terms)) {
    cf <- fit_clinical_cox(dt)
    clinical_terms <- setdiff(all.vars(cf$formula), c("Surv", "OS_time", "OS_event"))
  } else {
    clinical_terms <- drop_bad_covariates(dt, clinical_terms, outcome_col = "OS_event")
  }

  form <- safe_formula("Surv(OS_time, OS_event)", c(clinical_terms, "gene_x"))
  ccvars <- intersect(all.vars(form), names(dt))
  dt <- dt[complete.cases(dt[, ..ccvars])]

  if (nrow(dt) < cfg$min_n || sum(dt$OS_event, na.rm = TRUE) < cfg$min_events || length(unique(dt$gene_x)) < 2) return(NULL)

  fit <- safe_coxph(form, dt, ties = "efron", x = TRUE)
  if (is.null(fit)) return(NULL)

  list(fit = fit, form = form, data = dt, clinical_terms = clinical_terms)
}

eval_survival_model <- function(fit, newdata) {
  lp <- try(as.numeric(predict(fit, newdata = newdata, type = "lp")), silent = TRUE)
  if (inherits(lp, "try-error") || any(!is.finite(lp))) lp <- rep(0, nrow(newdata))
  cidx <- surv_cindex(newdata$OS_time, newdata$OS_event, lp)
  aucs <- sapply(cfg$horizons_years * 365.25, function(h) time_auc_simple(newdata$OS_time, newdata$OS_event, lp, h))
  cal <- calibration_slope_binary(as.integer(newdata$OS_event == 1 & newdata$OS_time <= max(cfg$horizons_years) * 365.25), lp)
  list(lp = lp, cindex = cidx, aucs = aucs, calibration = cal)
}

run_resampling <- function(obj, candidate_genes) {
  expr <- obj$expr
  clin <- obj$clin
  cohort <- obj$cohort
  candidate_genes <- intersect(candidate_genes, rownames(expr))

  run_metrics <- list()
  gene_hits <- list()
  k1 <- 1L
  k2 <- 1L

  if (!length(candidate_genes)) {
    return(list(
      run_metrics = data.table(),
      gene_stability = data.table()
    ))
  }

  for (r in seq_len(cfg$resamples)) {
    sp <- make_case_splits(clin, r)
    tr <- sp$train
    va <- sp$valid
    te <- sp$test

    if (length(tr) < cfg$min_n || sum(clin$OS_event[tr], na.rm = TRUE) < cfg$min_events) next

    obj_tr <- list(cohort = cohort, expr = expr[, tr, drop = FALSE], clin = clin[tr])
    clinical_tr <- fit_clinical_cox(obj_tr$clin)
    clinical_terms <- setdiff(all.vars(clinical_tr$formula), c("Surv", "OS_time", "OS_event"))

    best_gene <- NA_character_
    best_p <- Inf
    best_delta <- -Inf

    for (g in candidate_genes) {
      fitg <- fit_gene_augmented_on_data(obj_tr$expr, obj_tr$clin, g, clinical_terms)
      if (is.null(fitg)) next

      s <- summary(fitg$fit)
      cr <- which(rownames(s$coefficients) == "gene_x")
      pval <- if (length(cr)) s$coefficients[cr, "Pr(>|z|)"] else NA_real_

      ev <- eval_survival_model(fitg$fit, fitg$data)
      delta <- if (is.finite(clinical_tr$cindex) && is.finite(ev$cindex)) ev$cindex - clinical_tr$cindex else NA_real_

      gene_hits[[k2]] <- data.table(
        cohort = cohort,
        resample = r,
        gene = g,
        train_p = pval,
        train_delta_cindex = delta,
        HR = if (length(cr)) exp(s$coefficients[cr, "coef"]) else NA_real_,
        selected_candidate = 1L
      )
      k2 <- k2 + 1L

      if ((is.finite(pval) && pval < best_p) || (!is.finite(best_p) && is.finite(delta) && delta > best_delta)) {
        best_p <- pval
        best_delta <- delta
        best_gene <- g
      }
    }

    val_cindex <- NA_real_
    test_cindex <- NA_real_

    if (!is.na(best_gene)) {
      full_idx <- c(tr, va)
      obj_full <- list(cohort = cohort, expr = expr[, full_idx, drop = FALSE], clin = clin[full_idx])
      fit_best <- fit_gene_augmented_on_data(obj_full$expr, obj_full$clin, best_gene, clinical_terms)

      if (!is.null(fit_best) && length(te) >= 5) {
        dt_test <- copy(clin[te])
        dt_test[, gene_x := as.numeric(expr[best_gene, te])]
        need <- intersect(all.vars(fit_best$form), names(dt_test))
        dt_test <- dt_test[complete.cases(dt_test[, ..need])]
        if (nrow(dt_test) >= 5) {
          ev_te <- eval_survival_model(fit_best$fit, dt_test)
          test_cindex <- ev_te$cindex
        }
      }
    }

    run_metrics[[k1]] <- data.table(
      cohort = cohort,
      resample = r,
      n_train = length(tr),
      n_valid = length(va),
      n_test = length(te),
      events_train = sum(clin$OS_event[tr], na.rm = TRUE),
      selected_gene = best_gene,
      selected_gene_train_p = best_p,
      selected_gene_train_delta_cindex = best_delta,
      test_cindex = test_cindex
    )
    k1 <- k1 + 1L
  }

  gh <- if (length(gene_hits)) rbindlist(gene_hits, fill = TRUE) else data.table()
  rm <- if (length(run_metrics)) rbindlist(run_metrics, fill = TRUE) else data.table()

  stability <- data.table()
  if (nrow(gh)) {
    stability <- gh[, .(
      selection_frequency = .N / max(1, cfg$resamples),
      median_train_p = median(train_p, na.rm = TRUE),
      median_delta_cindex = median(train_delta_cindex, na.rm = TRUE),
      median_HR = median(HR, na.rm = TRUE),
      direction_consistency = max(mean(HR > 1, na.rm = TRUE), mean(HR < 1, na.rm = TRUE))
    ), by = .(cohort, gene)][order(-selection_frequency, median_train_p, -median_delta_cindex)]
  }

  list(run_metrics = rm, gene_stability = stability)
}

run_elastic_net_cox <- function(obj, candidate_genes) {
  expr <- obj$expr
  clin <- obj$clin
  cohort <- obj$cohort
  genes <- intersect(candidate_genes, rownames(expr))

  empty <- data.table(
    cohort = cohort,
    model = "elastic_net_cox",
    n_genes = length(genes),
    n_nonzero = NA_integer_,
    cv_cindex = NA_real_,
    lambda_min = NA_real_,
    lambda_1se = NA_real_,
    status = "skipped",
    reason = NA_character_
  )

  if (
    length(genes) < 2 ||
      nrow(clin) < cfg$min_n ||
      sum(clin$OS_event, na.rm = TRUE) < cfg$min_events
  ) {
    empty$reason <- "too_few_genes_or_events"
    return(list(summary = empty, coefficients = data.table()))
  }

  dt <- copy(clin)
  dt[, row_id := seq_len(.N)]

  clin_vars <- c("age", "sex", "stage", "grade")
  clin_vars <- clin_vars[clin_vars %chin% names(dt)]
  clin_vars <- drop_bad_covariates(dt, clin_vars, outcome_col = "OS_event")

  vars_needed <- c("OS_time", "OS_event", clin_vars)
  cc <- complete.cases(dt[, ..vars_needed])

  dt_cc <- copy(dt[cc])

  if (
    nrow(dt_cc) < cfg$min_n ||
      sum(dt_cc$OS_event, na.rm = TRUE) < cfg$min_events
  ) {
    empty$reason <- "complete_case_too_small"
    return(list(summary = empty, coefficients = data.table()))
  }

  Xg <- t(expr[genes, dt_cc$row_id, drop = FALSE])

  if (length(clin_vars)) {
    cd <- copy(dt_cc[, ..clin_vars])

    for (nm in names(cd)) {
      if (!is.numeric(cd[[nm]]) && !is.integer(cd[[nm]])) {
        cd[[nm]] <- factor(cd[[nm]])
      }
    }

    Xc <- try(model.matrix(~ ., data = cd)[, -1, drop = FALSE], silent = TRUE)

    if (inherits(Xc, "try-error")) {
      Xc <- matrix(nrow = nrow(dt_cc), ncol = 0)
    }
  } else {
    Xc <- matrix(nrow = nrow(dt_cc), ncol = 0)
  }

  if (nrow(Xc) != nrow(Xg)) {
    empty$status <- "failed"
    empty$reason <- sprintf(
      "row_mismatch_after_model_matrix_Xc_%d_Xg_%d",
      nrow(Xc),
      nrow(Xg)
    )
    return(list(summary = empty, coefficients = data.table()))
  }

  X <- cbind(Xc, Xg)
  X <- as.matrix(X)
  X[!is.finite(X)] <- 0

  y <- Surv(dt_cc$OS_time, dt_cc$OS_event)

  nfolds <- min(5, sum(dt_cc$OS_event, na.rm = TRUE))
  if (!is.finite(nfolds) || nfolds < 3) {
    empty$reason <- "too_few_events_for_cv"
    return(list(summary = empty, coefficients = data.table()))
  }

  fit <- try(
    cv.glmnet(
      X,
      y,
      family = "cox",
      alpha = cfg$elastic_alpha,
      nfolds = nfolds
    ),
    silent = TRUE
  )

  if (inherits(fit, "try-error")) {
    empty$status <- "failed"
    empty$reason <- "glmnet_failed"
    return(list(summary = empty, coefficients = data.table()))
  }

  beta <- as.matrix(coef(fit, s = "lambda.min"))

  coefs <- data.table(
    feature = rownames(beta),
    coefficient = as.numeric(beta[, 1])
  )

  coefs <- coefs[coefficient != 0]
  coefs[, feature_type := fifelse(feature %chin% genes, "gene", "clinical")]
  coefs[, gene := fifelse(feature_type == "gene", feature, NA_character_)]

  pred <- as.numeric(predict(fit, newx = X, s = "lambda.min", type = "link"))

  sm <- data.table(
    cohort = cohort,
    model = "elastic_net_cox",
    n_genes = length(genes),
    n_nonzero = nrow(coefs),
    cv_cindex = surv_cindex(dt_cc$OS_time, dt_cc$OS_event, pred),
    lambda_min = fit$lambda.min,
    lambda_1se = fit$lambda.1se,
    status = "ok",
    reason = NA_character_
  )

  list(
    summary = sm,
    coefficients = coefs
  )
}

run_random_survival_forest <- function(obj, candidate_genes) {
  expr <- obj$expr
  clin <- obj$clin
  cohort <- obj$cohort
  genes <- intersect(candidate_genes, rownames(expr))
  if (length(genes) > cfg$max_rsf_genes) genes <- genes[seq_len(cfg$max_rsf_genes)]

  empty <- data.table(
    cohort = cohort, model = "random_survival_forest", n_genes = length(genes),
    cindex = NA_real_, status = "skipped", reason = NA_character_
  )

  if (length(genes) < 2 || nrow(clin) < cfg$min_n || sum(clin$OS_event, na.rm = TRUE) < cfg$min_events) {
    empty$reason <- "too_few_genes_or_events"
    return(list(summary = empty, importance = data.table()))
  }

  dt <- copy(clin[, .(OS_time, OS_event, age, sex, stage, grade)])
  Xg <- as.data.table(t(expr[genes, , drop = FALSE]))
  setnames(Xg, genes)
  dt <- cbind(dt, Xg)
  dt <- dt[complete.cases(dt[, .(OS_time, OS_event)])]

  fit <- try(rfsrc(Surv(OS_time, OS_event) ~ ., data = dt, ntree = 500, importance = TRUE), silent = TRUE)
  if (inherits(fit, "try-error")) {
    empty$status <- "failed"
    empty$reason <- "rsf_failed"
    return(list(summary = empty, importance = data.table()))
  }

  lp <- -as.numeric(fit$predicted)
  sm <- data.table(
    cohort = cohort,
    model = "random_survival_forest",
    n_genes = length(genes),
    cindex = surv_cindex(dt$OS_time, dt$OS_event, lp),
    status = "ok",
    reason = NA_character_
  )

  imp <- data.table()
  if (!is.null(fit$importance)) {
    imp <- data.table(feature = names(fit$importance), importance = as.numeric(fit$importance))
    imp[, feature_type := fifelse(feature %chin% genes, "gene", "clinical")]
    imp[, gene := fifelse(feature_type == "gene", feature, NA_character_)]
    imp <- imp[order(-importance)]
  }

  list(summary = sm, importance = imp)
}

run_umap_gene_embedding <- function(obj, candidate_genes, cdir) {
  if (!can_umap) {
    return(data.table(cohort = obj$cohort, status = "skipped", reason = "uwot_not_installed"))
  }

  expr <- obj$expr
  clin <- obj$clin
  genes <- intersect(candidate_genes, rownames(expr))
  if (length(genes) < 5) {
    return(data.table(cohort = obj$cohort, status = "skipped", reason = "too_few_candidate_genes"))
  }
  if (length(genes) > cfg$max_umap_genes) genes <- genes[seq_len(cfg$max_umap_genes)]

  X <- t(expr[genes, , drop = FALSE])
  X <- scale(X)
  X[!is.finite(X)] <- 0

  um <- try(uwot::umap(X, n_neighbors = min(15, nrow(X) - 1), min_dist = 0.1, metric = "euclidean", verbose = FALSE), silent = TRUE)
  if (inherits(um, "try-error")) {
    return(data.table(cohort = obj$cohort, status = "failed", reason = "umap_failed"))
  }

  dt <- data.table(
    cohort = obj$cohort,
    case_id = clin$case_id,
    UMAP1 = um[, 1],
    UMAP2 = um[, 2],
    OS_event = clin$OS_event,
    OS_time = clin$OS_time
  )

  p <- ggplot(dt, aes(UMAP1, UMAP2, color = factor(OS_event))) +
    geom_point(size = 1.8, alpha = 0.85) +
    theme_bw() +
    ggtitle(sprintf("%s candidate-gene UMAP", obj$cohort))

  ggsave(file.path(cdir, "candidate_gene_umap.png"), p, width = 6, height = 5)
  dt
}

fit_response_baseline <- function(dt) {
  covs <- drop_bad_covariates(dt, c("age", "sex", "stage", "grade"), outcome_col = "response_y")
  form <- safe_formula("response_y", covs)
  vars <- intersect(all.vars(form), names(dt))
  d <- dt[complete.cases(dt[, ..vars])]
  if (nrow(d) < cfg$min_response_total || length(unique(d$response_y)) < 2) {
    return(list(fit = NULL, formula = form, covs = character(), data = d, auc = NA_real_, status = "skipped"))
  }

  fit <- try(suppressWarnings(glm(form, data = d, family = binomial())), silent = TRUE)
  if (inherits(fit, "try-error")) {
    return(list(fit = NULL, formula = form, covs = character(), data = d, auc = NA_real_, status = "failed"))
  }

  p <- try(as.numeric(predict(fit, newdata = d, type = "response")), silent = TRUE)
  if (inherits(p, "try-error") || any(!is.finite(p))) p <- rep(mean(d$response_y), nrow(d))

  list(fit = fit, formula = form, covs = covs, data = d, auc = auc_binary(d$response_y, p), status = "ok")
}

run_treatment_response_models <- function(obj, candidate_genes) {
  tr <- obj$treatment
  expr <- obj$expr
  clin <- obj$clin
  cohort <- obj$cohort
  candidate_genes <- intersect(candidate_genes, rownames(expr))

  if (!nrow(tr)) {
    return(list(
      eligibility = data.table(),
      univariate = data.table(),
      adjusted = data.table(),
      elastic_net = data.table()
    ))
  }

  elig <- tr[, .(
    n_total = .N,
    n_positive = sum(response_binary == "Responder"),
    n_negative = sum(response_binary == "NonResponder")
  ), by = .(cohort, therapeutic_agent, treatment_type)]

  elig[, n_minority := pmin(n_positive, n_negative)]
  elig[, eligible := (
    n_total >= cfg$min_response_total &
      n_minority >= cfg$min_response_minority
  )]

  univ_all <- list()
  adj_all <- list()
  enet_all <- list()

  k1 <- 1L
  k2 <- 1L
  k3 <- 1L

  eligible_agents <- elig[eligible == TRUE]

  if (!nrow(eligible_agents)) {
    return(list(
      eligibility = elig,
      univariate = data.table(),
      adjusted = data.table(),
      elastic_net = data.table()
    ))
  }

  for (i in seq_len(nrow(eligible_agents))) {
    row <- eligible_agents[i]
    agent <- row$therapeutic_agent

    tt <- tr[therapeutic_agent == agent]

    ids <- clin$case_id
    m <- match(ids, tt$case_id)
    keep <- !is.na(m)

    if (sum(keep) < cfg$min_response_total) next

    d <- copy(clin[keep])
    d[, expr_col_id := which(keep)]

    y <- tt$response_binary[m[keep]]
    d[, response_y := as.integer(y == "Responder")]

    if (length(unique(d$response_y)) < 2) next

    base <- fit_response_baseline(d)
    base_auc <- base$auc
    covs <- base$covs

    genes <- if (length(candidate_genes)) candidate_genes else rownames(expr)
    genes <- intersect(genes, rownames(expr))

    if (length(genes) > cfg$response_top_n) {
      genes <- genes[seq_len(cfg$response_top_n)]
    }

    for (g in genes) {
      dd <- copy(d)
      dd[, gene_x := as.numeric(expr[g, expr_col_id])]
      dd[!is.finite(gene_x), gene_x := NA_real_]

      if (length(unique(na.omit(dd$gene_x))) < 2) next

      form_g <- response_y ~ gene_x

      fit_g <- try(
        suppressWarnings(glm(form_g, data = dd, family = binomial())),
        silent = TRUE
      )

      if (!inherits(fit_g, "try-error")) {
        p <- try(
          as.numeric(predict(fit_g, newdata = dd, type = "response")),
          silent = TRUE
        )

        if (!inherits(p, "try-error") && all(is.finite(p))) {
          s <- summary(fit_g)

          if ("gene_x" %chin% rownames(s$coefficients)) {
            univ_all[[k1]] <- data.table(
              cohort = cohort,
              therapeutic_agent = agent,
              treatment_type = row$treatment_type,
              gene = g,
              OR = exp(coef(fit_g)["gene_x"]),
              p_wald = s$coefficients["gene_x", "Pr(>|z|)"],
              q_bh = NA_real_,
              auc = auc_binary(dd$response_y, p),
              status = "ok",
              reason = NA_character_
            )

            k1 <- k1 + 1L
          }
        }
      }

      form_a <- safe_formula("response_y", c(covs, "gene_x"))
      vars <- intersect(all.vars(form_a), names(dd))
      dcc <- dd[complete.cases(dd[, ..vars])]

      if (
        nrow(dcc) < cfg$min_response_total ||
          length(unique(dcc$response_y)) < 2
      ) {
        next
      }

      fit_a <- try(
        suppressWarnings(glm(form_a, data = dcc, family = binomial())),
        silent = TRUE
      )

      if (inherits(fit_a, "try-error")) next

      p <- try(
        as.numeric(predict(fit_a, newdata = dcc, type = "response")),
        silent = TRUE
      )

      if (inherits(p, "try-error") || any(!is.finite(p))) next

      s <- summary(fit_a)

      if (!("gene_x" %chin% rownames(s$coefficients))) next

      lrt_p <- NA_real_

      if (!is.null(base$fit)) {
        base_refit <- try(
          suppressWarnings(
            glm(
              safe_formula("response_y", covs),
              data = dcc,
              family = binomial()
            )
          ),
          silent = TRUE
        )

        if (!inherits(base_refit, "try-error")) {
          lrt <- try(
            anova(base_refit, fit_a, test = "LRT"),
            silent = TRUE
          )

          if (!inherits(lrt, "try-error")) {
            lrt_df <- as.data.frame(lrt)

            if ("Pr(>Chi)" %chin% names(lrt_df) && nrow(lrt_df) >= 2) {
              lrt_p <- lrt_df[2, "Pr(>Chi)"]
            }
          }
        }
      }

      aug_auc <- auc_binary(dcc$response_y, p)

      adj_all[[k2]] <- data.table(
        cohort = cohort,
        therapeutic_agent = agent,
        treatment_type = row$treatment_type,
        gene = g,
        OR_adj = exp(coef(fit_a)["gene_x"]),
        p_adj = s$coefficients["gene_x", "Pr(>|z|)"],
        q_adj = NA_real_,
        baseline_auc = base_auc,
        augmented_auc = aug_auc,
        delta_auc = if (is.finite(base_auc) && is.finite(aug_auc)) {
          aug_auc - base_auc
        } else {
          NA_real_
        },
        lrt_p_vs_clinical = lrt_p,
        status = "ok",
        reason = NA_character_
      )

      k2 <- k2 + 1L
    }

    # Elastic net response on candidate pool.
    genes_en <- intersect(candidate_genes, rownames(expr))

    if (length(genes_en) >= 2) {
      d_en <- copy(d)

      clin_vars <- c("age", "sex", "stage", "grade")
      clin_vars <- clin_vars[clin_vars %chin% names(d_en)]

      clin_vars <- drop_bad_covariates(
        d_en,
        clin_vars,
        outcome_col = "response_y"
      )

      vars_needed <- c("response_y", clin_vars)
      vars_needed <- intersect(vars_needed, names(d_en))

      cc <- complete.cases(d_en[, ..vars_needed])
      d_cc <- copy(d_en[cc])

      if (
        nrow(d_cc) >= cfg$min_response_total &&
          length(unique(d_cc$response_y)) == 2
      ) {
        Xg <- t(expr[genes_en, d_cc$expr_col_id, drop = FALSE])

        if (length(clin_vars)) {
          cd <- copy(d_cc[, ..clin_vars])

          for (nm in names(cd)) {
            if (!is.numeric(cd[[nm]]) && !is.integer(cd[[nm]])) {
              cd[[nm]] <- factor(cd[[nm]])
            }
          }

          Xc <- try(
            model.matrix(~ ., data = cd)[, -1, drop = FALSE],
            silent = TRUE
          )

          if (inherits(Xc, "try-error")) {
            Xc <- matrix(nrow = nrow(d_cc), ncol = 0)
          }
        } else {
          Xc <- matrix(nrow = nrow(d_cc), ncol = 0)
        }

        if (nrow(Xc) == nrow(Xg)) {
          X <- cbind(Xc, Xg)
          X <- as.matrix(X)
          X[!is.finite(X)] <- 0

          yy <- d_cc$response_y
          nfolds <- min(5, min(table(yy)))

          if (is.finite(nfolds) && nfolds >= 3) {
            fit <- try(
              cv.glmnet(
                X,
                yy,
                family = "binomial",
                alpha = cfg$elastic_alpha,
                nfolds = nfolds
              ),
              silent = TRUE
            )

            if (!inherits(fit, "try-error")) {
              pp <- try(
                as.numeric(
                  predict(
                    fit,
                    newx = X,
                    s = "lambda.min",
                    type = "response"
                  )
                ),
                silent = TRUE
              )

              if (!inherits(pp, "try-error") && all(is.finite(pp))) {
                enet_all[[k3]] <- data.table(
                  cohort = cohort,
                  therapeutic_agent = agent,
                  treatment_type = row$treatment_type,
                  model = "elastic_net_response",
                  n_genes = length(genes_en),
                  n_cases = nrow(d_cc),
                  n_positive = sum(yy == 1, na.rm = TRUE),
                  n_negative = sum(yy == 0, na.rm = TRUE),
                  auc = auc_binary(yy, pp),
                  lambda_min = fit$lambda.min,
                  lambda_1se = fit$lambda.1se,
                  status = "ok",
                  reason = NA_character_
                )

                k3 <- k3 + 1L
              } else {
                enet_all[[k3]] <- data.table(
                  cohort = cohort,
                  therapeutic_agent = agent,
                  treatment_type = row$treatment_type,
                  model = "elastic_net_response",
                  n_genes = length(genes_en),
                  n_cases = nrow(d_cc),
                  n_positive = sum(yy == 1, na.rm = TRUE),
                  n_negative = sum(yy == 0, na.rm = TRUE),
                  auc = NA_real_,
                  lambda_min = NA_real_,
                  lambda_1se = NA_real_,
                  status = "failed",
                  reason = "predict_failed"
                )

                k3 <- k3 + 1L
              }
            } else {
              enet_all[[k3]] <- data.table(
                cohort = cohort,
                therapeutic_agent = agent,
                treatment_type = row$treatment_type,
                model = "elastic_net_response",
                n_genes = length(genes_en),
                n_cases = nrow(d_cc),
                n_positive = sum(yy == 1, na.rm = TRUE),
                n_negative = sum(yy == 0, na.rm = TRUE),
                auc = NA_real_,
                lambda_min = NA_real_,
                lambda_1se = NA_real_,
                status = "failed",
                reason = "glmnet_failed"
              )

              k3 <- k3 + 1L
            }
          } else {
            enet_all[[k3]] <- data.table(
              cohort = cohort,
              therapeutic_agent = agent,
              treatment_type = row$treatment_type,
              model = "elastic_net_response",
              n_genes = length(genes_en),
              n_cases = nrow(d_cc),
              n_positive = sum(yy == 1, na.rm = TRUE),
              n_negative = sum(yy == 0, na.rm = TRUE),
              auc = NA_real_,
              lambda_min = NA_real_,
              lambda_1se = NA_real_,
              status = "skipped",
              reason = "too_few_cases_per_cv_fold"
            )

            k3 <- k3 + 1L
          }
        } else {
          enet_all[[k3]] <- data.table(
            cohort = cohort,
            therapeutic_agent = agent,
            treatment_type = row$treatment_type,
            model = "elastic_net_response",
            n_genes = length(genes_en),
            n_cases = nrow(d_cc),
            n_positive = sum(d_cc$response_y == 1, na.rm = TRUE),
            n_negative = sum(d_cc$response_y == 0, na.rm = TRUE),
            auc = NA_real_,
            lambda_min = NA_real_,
            lambda_1se = NA_real_,
            status = "failed",
            reason = sprintf(
              "row_mismatch_Xc_%d_Xg_%d",
              nrow(Xc),
              nrow(Xg)
            )
          )

          k3 <- k3 + 1L
        }
      } else {
        enet_all[[k3]] <- data.table(
          cohort = cohort,
          therapeutic_agent = agent,
          treatment_type = row$treatment_type,
          model = "elastic_net_response",
          n_genes = length(genes_en),
          n_cases = nrow(d_cc),
          n_positive = if (nrow(d_cc)) sum(d_cc$response_y == 1, na.rm = TRUE) else 0L,
          n_negative = if (nrow(d_cc)) sum(d_cc$response_y == 0, na.rm = TRUE) else 0L,
          auc = NA_real_,
          lambda_min = NA_real_,
          lambda_1se = NA_real_,
          status = "skipped",
          reason = "complete_case_too_small_or_single_class"
        )

        k3 <- k3 + 1L
      }
    }
  }

  uv <- if (length(univ_all)) {
    rbindlist(univ_all, fill = TRUE)
  } else {
    data.table()
  }

  adj <- if (length(adj_all)) {
    rbindlist(adj_all, fill = TRUE)
  } else {
    data.table()
  }

  enet <- if (length(enet_all)) {
    rbindlist(enet_all, fill = TRUE)
  } else {
    data.table()
  }

  if (nrow(uv)) {
    uv[, q_bh := p.adjust(p_wald, method = "BH"), by = .(cohort, therapeutic_agent)]
  }

  if (nrow(adj)) {
    adj[, q_adj := p.adjust(p_adj, method = "BH"), by = .(cohort, therapeutic_agent)]
  }

  list(
    eligibility = elig,
    univariate = uv,
    adjusted = adj,
    elastic_net = enet
  )
}

run_statistical_tests <- function(clinical, uv, adj, resampling, enet, rsf, response) {
  data.table(
    test = c(
      "clinical_cindex",
      "n_univariate_significant_q05",
      "n_augmented_lrt_p05",
      "n_candidate_stable_freq50",
      "elastic_net_status",
      "rsf_status",
      "n_response_augmented_lrt_p05"
    ),
    value = c(
      as.character(clinical$cindex),
      as.character(sum(uv$q_bh < 0.05, na.rm = TRUE)),
      as.character(sum(adj$lrt_p_vs_clinical < 0.05, na.rm = TRUE)),
      as.character(if (!is.null(resampling$gene_stability) && nrow(resampling$gene_stability)) sum(resampling$gene_stability$selection_frequency >= 0.5, na.rm = TRUE) else 0),
      as.character(enet$summary$status[1]),
      as.character(rsf$summary$status[1]),
      as.character(if (!is.null(response$adjusted) && nrow(response$adjusted)) sum(response$adjusted$lrt_p_vs_clinical < 0.05, na.rm = TRUE) else 0)
    )
  )
}

write_outputs <- function(obj, cdir, power, clinical, uv, adj, candidates, resampling, enet, rsf, umap, response, stats) {
  gm <- obj$gene_map

  fwrite(power$survival, file.path(cdir, "power_survival.csv"))
  fwrite(power$response, file.path(cdir, "power_response.csv"))

  clinical_out <- data.table(
    cohort = obj$cohort,
    formula = paste(deparse(clinical$formula), collapse = ""),
    tier = clinical$tier,
    status = clinical$status,
    reason = clinical$reason,
    cindex = clinical$cindex,
    n_model_cases = nrow(clinical$data),
    n_model_events = sum(clinical$data$OS_event, na.rm = TRUE)
  )
  fwrite(clinical_out, file.path(cdir, "survival_clinical_baseline.csv"))

  fwrite(restore_gene_table(uv, gm), file.path(cdir, "survival_univariate_cox.csv"))
  fwrite(restore_gene_table(adj, gm), file.path(cdir, "survival_augmented_gene_cox.csv"))
  fwrite(data.table(gene = restore_gene_vector(candidates, gm), gene_safe = candidates), file.path(cdir, "candidate_gene_pool.csv"))

  if (!is.null(resampling$run_metrics)) fwrite(restore_gene_table(resampling$run_metrics, gm, gene_col = "selected_gene"), file.path(cdir, "survival_resampling_run_metrics.csv"))
  if (!is.null(resampling$gene_stability)) fwrite(restore_gene_table(resampling$gene_stability, gm), file.path(cdir, "survival_resampling_gene_stability.csv"))

  fwrite(enet$summary, file.path(cdir, "survival_elastic_net_summary.csv"))
  fwrite(restore_gene_table(enet$coefficients, gm), file.path(cdir, "survival_elastic_net_coefficients.csv"))

  fwrite(rsf$summary, file.path(cdir, "survival_random_forest_summary.csv"))
  fwrite(restore_gene_table(rsf$importance, gm), file.path(cdir, "survival_random_forest_importance.csv"))

  fwrite(umap, file.path(cdir, "candidate_gene_umap_coordinates.csv"))

  fwrite(response$eligibility, file.path(cdir, "response_eligibility.csv"))
  fwrite(restore_gene_table(response$univariate, gm), file.path(cdir, "response_univariate_logistic.csv"))
  fwrite(restore_gene_table(response$adjusted, gm), file.path(cdir, "response_augmented_gene_logistic.csv"))
  fwrite(response$elastic_net, file.path(cdir, "response_elastic_net_summary.csv"))

  fwrite(stats, file.path(cdir, "statistical_tests_summary.csv"))
}

run_cohort_pipeline <- function(expr_raw, clin_all, treatment_all, cohort) {
  cdir <- file.path(cfg$output_dir, cohort)
  dir.create(cdir, recursive = TRUE, showWarnings = FALSE)

  message(sprintf("[INFO] %s preprocessing", cohort))
  obj <- preprocess_cohort_data(expr_raw, clin_all, treatment_all, cohort, cdir)

  power <- run_power_tests(obj)

  message(sprintf("[INFO] %s clinical Cox baseline", cohort))
  clinical <- fit_clinical_cox(obj$clin)

  message(sprintf("[INFO] %s univariate Cox", cohort))
  uv <- run_univariate_cox(obj)

  message(sprintf("[INFO] %s augmented gene Cox", cohort))
  adj <- run_augmented_gene_cox(obj, uv, clinical)

  candidates <- make_candidate_pool(adj)

  message(sprintf("[INFO] %s resampling candidate pool n=%d", cohort, length(candidates)))
  resampling <- run_resampling(obj, candidates)

  message(sprintf("[INFO] %s elastic net Cox", cohort))
  enet <- run_elastic_net_cox(obj, candidates)

  message(sprintf("[INFO] %s random survival forest", cohort))
  rsf <- run_random_survival_forest(obj, candidates)

  message(sprintf("[INFO] %s UMAP", cohort))
  umap <- run_umap_gene_embedding(obj, candidates, cdir)

  message(sprintf("[INFO] %s treatment response models", cohort))
  response <- run_treatment_response_models(obj, candidates)

  stats <- run_statistical_tests(clinical, uv, adj, resampling, enet, rsf, response)

  write_outputs(obj, cdir, power, clinical, uv, adj, candidates, resampling, enet, rsf, umap, response, stats)

  invisible(list(
    obj = obj,
    power = power,
    clinical = clinical,
    uv = uv,
    adj = adj,
    candidates = candidates,
    resampling = resampling,
    enet = enet,
    rsf = rsf,
    response = response,
    stats = stats
  ))
}

main <- function() {
  message("[INFO] reading clinical")
  clin_raw <- read_delim_auto(file.path(cfg$expr_dir, cfg$clinical_file))
  prep <- prepare_clinical_and_treatment(clin_raw)
  clin_all <- prep$clin
  treatment_all <- prep$treatment

  fwrite(clin_all, file.path(cfg$output_dir, "clinical_model_table.csv"))
  fwrite(treatment_all, file.path(cfg$output_dir, "treatment_response_table.csv"))

  expr_files <- find_expr_files(cfg$expr_dir, cfg$clinical_file)
  if (!length(expr_files)) stop("No expression matrix files found. Expected *_expression_matrix.tsv/txt/csv")

  all_stats <- list()
  all_candidates <- list()
  k1 <- 1L
  k2 <- 1L

  for (path in expr_files) {
    cohort <- sub("_expression_matrix\\.(tsv|txt|csv)$", "", basename(path), ignore.case = TRUE)
    message(sprintf("[INFO] reading expression %s", basename(path)))

    expr_raw <- read_expr_matrix(path)

    res <- try(run_cohort_pipeline(expr_raw, clin_all, treatment_all, cohort), silent = TRUE)

    if (inherits(res, "try-error")) {
      message(sprintf("[ERROR] %s failed: %s", cohort, as.character(res)))
      fail_dir <- file.path(cfg$output_dir, cohort)
      dir.create(fail_dir, recursive = TRUE, showWarnings = FALSE)
      fwrite(data.table(cohort = cohort, status = "failed", error = as.character(res)), file.path(fail_dir, "pipeline_error.csv"))
      next
    }

    all_stats[[k1]] <- data.table(cohort = cohort, res$stats)
    k1 <- k1 + 1L

    if (length(res$candidates)) {
      all_candidates[[k2]] <- data.table(cohort = cohort, gene_safe = res$candidates)
      k2 <- k2 + 1L
    }
  }

  if (length(all_stats)) fwrite(rbindlist(all_stats, fill = TRUE), file.path(cfg$output_dir, "pan_statistical_tests_summary.csv"))
  if (length(all_candidates)) fwrite(rbindlist(all_candidates, fill = TRUE), file.path(cfg$output_dir, "pan_candidate_gene_pool_safe_names.csv"))

  message(sprintf("[OK] pipeline complete: %s", cfg$output_dir))
}

if (sys.nframe() == 0) main()
