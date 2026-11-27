# ============================================================
# Sugar rationing and CKM outcomes: Cox models and FPSM
# ============================================================
# Analyses included:
#   A. Cox proportional hazards models (Models 1-3):
#      - CKM and all-cause mortality
#      - two-category and four-category exposure definitions
#   B. Penalised flexible parametric survival models (FPSM; PH link):
#      - CKM and all-cause mortality only
#      - two-category and four-category exposure definitions
#
# Time scale: age from birth to event/censoring.
# Delayed entry / left truncation is NOT used, as specified in the
# study analysis plan. This should be described transparently in the
# manuscript and interpreted in light of the cohort recruitment design.
#
# Input data are not included in this public repository.
# Place the authorised analysis dataset at:
#   data/CKM_final_data.csv
#
# Do not upload participant-level UK Biobank data, IDs, or other
# restricted information to GitHub.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(rstpm2)
  library(ggplot2)
  library(openxlsx)
  library(grid)
})

# -----------------------------
# 0. Paths and analysis settings
# -----------------------------
input_file <- file.path("data", "CKM_final_data.csv")
output_dir <- "output"
cox_dir <- file.path(output_dir, "cox_models")
fpsm_dir <- file.path(output_dir, "fpsm_model4")

dir.create(cox_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fpsm_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input data not found: ", input_file,
       "\nPlace the authorised dataset in data/CKM_final_data.csv")
}

# Cox analyses requested in the accompanying Cox script.
cox_outcomes <- c("CKM", "Death")

# FPSM outcomes and exposure definitions.
fpsm_outcomes <- c("CKM", "Death")
exposures <- c("sugar_group4", "sugar_group2")

# Set TRUE only when saved models were fitted using the exact same
# input data, preprocessing, covariates, exposure coding and package version.
reuse_saved_fpsm_models <- FALSE

# -----------------------------
# 1. Common helper functions
# -----------------------------
num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

as_cat_cox <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == ""] <- "Missing"
  factor(x)
}

clean_str_fpsm <- function(x) {
  s <- trimws(as.character(x))
  s[s %in% c("", ".", "NA", "N/A", "NaN",
             "<NA>", "NULL", "-1", "-3")] <- NA_character_
  s
}

as_cat_fpsm <- function(x) {
  s <- clean_str_fpsm(x)
  s[is.na(s)] <- "Missing"
  factor(s)
}

as_ethnic3 <- function(x) {
  v <- tolower(clean_str_fpsm(x))

  white <- !is.na(v) & v %in% c(
    "1", "1001", "1002", "1003", "white", "british", "irish",
    "any other white background", "white british", "white irish"
  )

  nonwhite <- !is.na(v) & v %in% c(
    "2", "3", "4", "5", "6", "2001", "2002", "2003", "2004",
    "3001", "3002", "3003", "3004", "4001", "4002", "4003",
    "non-white", "non white", "nonwhite", "mixed", "mixed background",
    "asian", "asian or asian british", "black", "black or black british",
    "chinese", "other ethnic group", "other", "indian", "pakistani",
    "bangladeshi", "african", "caribbean"
  )

  missing <- is.na(v) | v %in% c(
    "0", "missing", "unknown", "prefer not to answer", "do not know"
  )

  unknown <- !(white | nonwhite | missing)
  if (any(unknown)) {
    stop("Unrecognised ethnic codes: ",
         paste(unique(v[unknown]), collapse = ", "))
  }

  ans <- rep("Missing", length(v))
  ans[white] <- "White"
  ans[nonwhite] <- "Non-White"
  factor(ans, levels = c("White", "Non-White", "Missing"))
}

make_season <- function(month) {
  mo <- num(month)
  fcase(
    mo %in% 3:5, "Spring",
    mo %in% 6:8, "Summer",
    mo %in% 9:11, "Autumn",
    mo %in% c(12, 1, 2), "Winter",
    default = NA_character_
  )
}

parse_baseline_date <- function(x) {
  z <- trimws(as.character(x))
  z[z %in% c("", ".", "NA", "N/A", "NaN", "<NA>", "NULL")] <- NA_character_
  z <- substr(gsub("/", "-", z, fixed = TRUE), 1, 10)
  as.Date(z, format = "%Y-%m-%d")
}

impute_median_with_indicator <- function(x, variable_name) {
  x <- num(x)
  missing <- !is.finite(x)

  if (all(missing)) {
    stop(variable_name, " has no finite observations; median imputation is impossible.")
  }

  med <- median(x[!missing], na.rm = TRUE)
  x[missing] <- med

  list(value = x, missing = as.integer(missing))
}

check_columns <- function(data, vars, data_name = "input data") {
  missing <- setdiff(unique(vars), names(data))
  if (length(missing)) {
    stop("Missing columns in ", data_name, ": ",
         paste(missing, collapse = ", "))
  }
}

# -----------------------------
# 2. Read the authorised dataset
# -----------------------------
raw <- fread(input_file, encoding = "UTF-8", showProgress = TRUE)

if ("P_heart/stroke/HP" %in% names(raw)) {
  if ("P_heart_stroke_HP" %in% names(raw)) {
    stop("Both P_heart/stroke/HP and P_heart_stroke_HP are present.")
  }
  setnames(raw, "P_heart/stroke/HP", "P_heart_stroke_HP")
}

if ("ID" %in% names(raw) && anyDuplicated(raw$ID)) {
  stop("Duplicate participant IDs detected.")
}

# ============================================================
# A. Cox proportional hazards models: Models 1-3
# ============================================================

# -----------------------------
# A1. Cox variables and models
# -----------------------------
cox_endpoint <- list(
  CKM = c(event = "CKMfu_new", age = "CKMage_new"),
  Death = c(event = "all_deathfu", age = "all_deathage")
)

cox_covariates <- list(
  Model1 = character(0),
  Model2 = c(
    "sex", "season", "Ethnic", "country",
    "maternal_smoking", "breastfed",
    "TDI", "TDI_missing",
    "baseline_year", "baseline_year_missing"
  ),
  Model3 = c(
    "sex", "season", "Ethnic", "country",
    "maternal_smoking", "breastfed",
    "TDI", "TDI_missing",
    "baseline_year", "baseline_year_missing",
    "smoke", "drink", "PA"
  )
)

cox_required <- c(
  "birth_mon", "baseline", "sex", "Ethnic", "country",
  "maternal_smoking", "breastfed", "TDI", "smoke", "drink", "PA",
  "sugar_group2", "sugar_group4",
  unlist(cox_endpoint, use.names = FALSE),
  "T2Dfu11", "CVD0099fu", "CKDfu_new"
)
check_columns(raw, cox_required, "input data for Cox models")

cox_raw <- copy(raw)

cox_raw[, season := make_season(birth_mon)]
cox_raw[, baseline_year := as.integer(format(
  parse_baseline_date(baseline), "%Y"
))]
cox_raw[!baseline_year %in% 2006:2010, baseline_year := NA_integer_]

if (all(is.na(cox_raw$baseline_year))) {
  stop("No valid baseline years (2006-2010) were identified for Cox models.")
}

cox_raw[, baseline_year_missing := as.integer(is.na(baseline_year))]
median_baseline_year <- median(cox_raw$baseline_year, na.rm = TRUE)
cox_raw[is.na(baseline_year),
        baseline_year := as.integer(median_baseline_year)]

cox_cat_vars <- c(
  "sex", "season", "Ethnic", "country",
  "maternal_smoking", "breastfed", "smoke", "drink", "PA"
)
cox_raw[, (cox_cat_vars) := lapply(.SD, as_cat_cox),
        .SDcols = cox_cat_vars]

tdi_cox <- impute_median_with_indicator(cox_raw$TDI, "TDI")
cox_raw[, `:=`(
  TDI = tdi_cox$value,
  TDI_missing = tdi_cox$missing
)]

# Keep the reference categories specified in the original Cox script.
cox_raw[, sugar_group2 := relevel(factor(sugar_group2), ref = "0")]
cox_raw[, sugar_group4 := relevel(factor(sugar_group4), ref = "1")]

if (!"0" %in% levels(cox_raw$sugar_group2)) {
  stop("Reference category '0' is absent from sugar_group2.")
}
if (!"1" %in% levels(cox_raw$sugar_group4)) {
  stop("Reference category '1' is absent from sugar_group4.")
}

cox_results <- list()
cox_qc <- list()
cox_i <- 0L

for (outcome in cox_outcomes) {
  event_var <- cox_endpoint[[outcome]][["event"]]
  age_var <- cox_endpoint[[outcome]][["age"]]

  for (exposure in exposures) {
    d0 <- copy(cox_raw)
    d0[, event := num(get(event_var))]
    d0[, exit_age := num(get(age_var))]

    # This reproduces the age-origin Cox analysis specified by the study team.
    # No delayed entry / left truncation is applied.
    d <- d0[
      event %in% 0:1 &
        is.finite(exit_age) &
        exit_age >= 0 &
        !is.na(get(exposure))
    ]

    for (model_name in names(cox_covariates)) {
      covs <- cox_covariates[[model_name]]
      model_data <- d[, c("event", "exit_age", exposure, covs), with = FALSE]
      model_data <- model_data[complete.cases(model_data)]

      for (v in names(model_data)) {
        if (is.factor(model_data[[v]])) {
          model_data[[v]] <- droplevels(model_data[[v]])
        }
      }

      # Do not silently omit constant covariates in Cox models.
      constant_covs <- covs[
        vapply(covs, function(v) uniqueN(model_data[[v]]) < 2L, logical(1))
      ]
      if (length(constant_covs)) {
        stop(
          "Constant covariate(s) in Cox model: ", outcome, " / ",
          exposure, " / ", model_name, ": ",
          paste(constant_covs, collapse = ", "),
          ". Check the data and intended adjustment set."
        )
      }

      if (uniqueN(model_data[[exposure]]) < 2L) {
        stop("Exposure has fewer than two observed levels: ",
             outcome, " / ", exposure)
      }

      f <- reformulate(
        c(exposure, covs),
        response = "Surv(exit_age, event)"
      )

      fit <- coxph(f, data = model_data, ties = "efron")
      sm <- summary(fit)

      coef_names <- rownames(sm$coefficients)
      idx <- startsWith(coef_names, exposure)
      cf <- sm$coefficients[idx, , drop = FALSE]

      if (!nrow(cf)) {
        stop("No exposure coefficients extracted: ",
             outcome, " / ", exposure, " / ", model_name)
      }

      global_test <- drop1(fit, test = "Chisq")
      global_p <- global_test[exposure, "Pr(>Chi)"]

      cox_i <- cox_i + 1L
      cox_results[[cox_i]] <- data.table(
        Outcome = outcome,
        Exposure = exposure,
        Model = model_name,
        Reference = levels(model_data[[exposure]])[1],
        Comparison = sub(paste0("^", exposure), "", rownames(cf)),
        N = fit$n,
        Events = fit$nevent,
        HR = exp(cf[, "coef"]),
        Lower95 = exp(cf[, "coef"] - 1.96 * cf[, "se(coef)"]),
        Upper95 = exp(cf[, "coef"] + 1.96 * cf[, "se(coef)"]),
        P = cf[, "Pr(>|z|)"],
        P_global = as.numeric(global_p)
      )

      cox_qc[[cox_i]] <- data.table(
        Outcome = outcome,
        Exposure = exposure,
        Model = model_name,
        N = fit$n,
        Events = fit$nevent,
        N_before_model_complete_cases = nrow(d),
        N_excluded_for_model_missingness = nrow(d) - nrow(model_data)
      )
    }
  }
}

cox_result <- rbindlist(cox_results)
cox_result[, HR_95CI := sprintf(
  "%.3f (%.3f-%.3f)", HR, Lower95, Upper95
)]
cox_result[, `:=`(
  P = signif(P, 4),
  P_global = signif(P_global, 4)
)]
setcolorder(cox_result, c(
  "Outcome", "Exposure", "Model", "Reference", "Comparison",
  "N", "Events", "HR", "Lower95", "Upper95", "HR_95CI",
  "P", "P_global"
))

fwrite(cox_result, file.path(cox_dir, "Cox_Model1-3_results.csv"), bom = TRUE)
fwrite(rbindlist(cox_qc), file.path(cox_dir, "Cox_sample_QC.csv"), bom = TRUE)

# Descriptive event counts in the full imported cohort.
# These are not the same as the endpoint-specific Cox model samples.
count_vars <- c("T2Dfu11", "CVD0099fu", "CKDfu_new",
                "CKMfu_new", "all_deathfu")
check_columns(raw, count_vars, "full cohort event counts")

full_counts <- data.table(
  Population = "Full imported cohort",
  N = nrow(raw),
  T2D = sum(num(raw$T2Dfu11) == 1, na.rm = TRUE),
  CVD = sum(num(raw$CVD0099fu) == 1, na.rm = TRUE),
  CKD = sum(num(raw$CKDfu_new) == 1, na.rm = TRUE),
  CKM = sum(num(raw$CKMfu_new) == 1, na.rm = TRUE),
  Death = sum(num(raw$all_deathfu) == 1, na.rm = TRUE)
)
fwrite(full_counts, file.path(cox_dir, "Full_cohort_event_counts.csv"), bom = TRUE)

# ============================================================
# B. Penalised flexible parametric survival models (FPSM)
#    Only CKM and all-cause mortality are analysed.
#    PH link; exposure HRs are time-constant in this specification.
# ============================================================

# -----------------------------
# B1. FPSM endpoints/covariates
# -----------------------------
fpsm_endpoint <- list(
  CKM = c(event = "CKMfu_new", age = "CKMage_new"),
  Death = c(event = "all_deathfu", age = "all_deathage")
)

fpsm_base_covs <- c(
  "sex", "season", "Ethnic", "country",
  "maternal_smoking", "breastfed",
  "TDI", "TDI_missing",
  "baseline_year_ctr", "baseline_year_missing",
  "smoke", "drink", "PA"
)

# Outcome-specific covariates retained from the supplied FPSM_Model3.R.
fpsm_specific_covs <- list(
  CKM = character(0),
  Death = character(0)
)

fpsm_required <- c(
  "ID", "baseline", "birth_mon", "sex", "Ethnic", "country",
  "maternal_smoking", "breastfed", "TDI", "smoke", "drink", "PA",
  exposures,
  unlist(fpsm_endpoint, use.names = FALSE),
  unlist(fpsm_specific_covs, use.names = FALSE)
)
check_columns(raw, fpsm_required, "input data for FPSM")

fpsm_raw <- copy(raw)

fpsm_raw[, baseline_date := parse_baseline_date(baseline)]
fpsm_raw[, season := make_season(birth_mon)]
fpsm_raw[, Ethnic := as_ethnic3(Ethnic)]

fpsm_cat_vars <- unique(c(
  "sex", "season", "country", "maternal_smoking",
  "breastfed", "smoke", "drink", "PA",
  unlist(fpsm_specific_covs, use.names = FALSE)
))
fpsm_raw[, (fpsm_cat_vars) := lapply(.SD, as_cat_fpsm),
         .SDcols = fpsm_cat_vars]

tdi_fpsm <- impute_median_with_indicator(fpsm_raw$TDI, "TDI")
fpsm_raw[, `:=`(
  TDI = tdi_fpsm$value,
  TDI_missing = tdi_fpsm$missing
)]

fpsm_raw[, baseline_year := as.integer(format(baseline_date, "%Y"))]
fpsm_raw[!baseline_year %in% 2006:2010, baseline_year := NA_integer_]

if (all(is.na(fpsm_raw$baseline_year))) {
  stop("No valid baseline years (2006-2010) were identified for FPSM.")
}

fpsm_raw[, baseline_year_missing := as.integer(is.na(baseline_year))]
median_fpsm_year <- median(fpsm_raw$baseline_year, na.rm = TRUE)
fpsm_raw[is.na(baseline_year),
         baseline_year := as.integer(median_fpsm_year)]
fpsm_raw[, baseline_year_ctr := baseline_year - 2008]

fpsm_raw[, sugar_group4 := factor(
  clean_str_fpsm(sugar_group4), levels = c("1", "2", "3", "4")
)]
fpsm_raw[, sugar_group2 := factor(
  clean_str_fpsm(sugar_group2), levels = c("0", "1")
)]

# -----------------------------
# B2. Fit FPSM for each outcome/exposure
# -----------------------------
fpsm_hr <- list()
fpsm_qc <- list()
fpsm_logs <- list()
fpsm_i <- 0L

for (outcome in fpsm_outcomes) {
  for (exposure in exposures) {
    fpsm_i <- fpsm_i + 1L

    covs <- c(fpsm_base_covs, fpsm_specific_covs[[outcome]])
    event_var <- fpsm_endpoint[[outcome]][["event"]]
    age_var <- fpsm_endpoint[[outcome]][["age"]]

    vars <- unique(c(exposure, covs))
    d <- copy(fpsm_raw[, ..vars])
    d[, event := num(fpsm_raw[[event_var]])]
    d[, exit := num(fpsm_raw[[age_var]])]

    # This matches the supplied FPSM script's positive-age eligibility rule.
    d <- d[event %in% 0:1 & is.finite(exit) & exit > 0]
    d <- d[complete.cases(d)]

    for (v in names(d)) {
      if (is.factor(d[[v]])) d[[v]] <- droplevels(d[[v]])
    }

    constant_covs <- covs[
      vapply(covs, function(v) uniqueN(d[[v]]) < 2L, logical(1))
    ]
    if (length(constant_covs)) {
      covs <- setdiff(covs, constant_covs)
    }

    tag <- paste(outcome, exposure, sep = "_")

    fpsm_qc[[fpsm_i]] <- data.table(
      Outcome = outcome,
      Exposure = exposure,
      N = nrow(d),
      Events = sum(d$event),
      MissingOrInvalid = nrow(raw) - nrow(d),
      DroppedConstantCovariates = paste(constant_covs, collapse = ";")
    )

    if (nrow(d) < 100 ||
        sum(d$event) < 10 ||
        uniqueN(d[[exposure]]) < 2L) {
      fpsm_logs[[fpsm_i]] <- data.table(
        Outcome = outcome, Exposure = exposure,
        Status = "INSUFFICIENT_DATA",
        Message = "Not enough rows, events or exposure levels"
      )
      next
    }

    rhs <- paste(
      paste0("`", gsub("`", "", c(exposure, covs), fixed = TRUE), "`"),
      collapse = " + "
    )
    f <- as.formula(paste("Surv(exit, event) ~", rhs))

    mm <- tryCatch(
      model.matrix(as.formula(paste("~", rhs)), data = d),
      error = function(e) e
    )

    if (inherits(mm, "error") || qr(mm)$rank < ncol(mm)) {
      fpsm_logs[[fpsm_i]] <- data.table(
        Outcome = outcome, Exposure = exposure,
        Status = "SINGULAR_MODEL_MATRIX",
        Message = if (inherits(mm, "error")) {
          conditionMessage(mm)
        } else {
          paste("Rank", qr(mm)$rank, "columns", ncol(mm))
        }
      )
      next
    }

    # Age is measured from birth; no delayed entry is specified.
    # PH-link FPSM estimates time-constant exposure HRs.
    fit_file <- file.path(fpsm_dir, paste0("Model_", tag, ".rds"))
    warnings <- character()
    start_time <- proc.time()[3]
    fit <- NULL

    if (reuse_saved_fpsm_models && file.exists(fit_file)) {
      fit <- tryCatch(readRDS(fit_file), error = function(e) NULL)
      if (!is.null(fit)) {
        message("Reused saved FPSM object: ", fit_file)
      } else {
        warning("Could not read saved model; refitting: ", fit_file)
      }
    }

    if (is.null(fit)) {
      fit <- tryCatch(
        withCallingHandlers(
          rstpm2::pstpm2(
            formula = f,
            data = as.data.frame(d),
            link.type = "PH"
          ),
          warning = function(w) {
            warnings <<- unique(c(warnings, conditionMessage(w)))
            invokeRestart("muffleWarning")
          }
        ),
        error = function(e) e
      )
    }

    elapsed <- unname(proc.time()[3] - start_time)

    if (inherits(fit, "error")) {
      fpsm_logs[[fpsm_i]] <- data.table(
        Outcome = outcome, Exposure = exposure,
        Status = "ERROR", Seconds = elapsed,
        Message = conditionMessage(fit),
        Warning = paste(warnings, collapse = " | ")
      )
      next
    }

    if (!file.exists(fit_file) || !reuse_saved_fpsm_models) {
      saveRDS(fit, fit_file)
    }

    b <- tryCatch(coef(fit), error = function(e) e)
    V <- tryCatch(vcov(fit), error = function(e) e)

    if (inherits(b, "error") || inherits(V, "error") ||
        any(!is.finite(b)) || any(!is.finite(V)) ||
        any(dim(V) != c(length(b), length(b)))) {
      fpsm_logs[[fpsm_i]] <- data.table(
        Outcome = outcome, Exposure = exposure,
        Status = "BAD_COEF_OR_VCOV", Seconds = elapsed,
        Message = "Invalid coefficient vector or covariance matrix"
      )
      next
    }

    if (!is.null(rownames(V)) &&
        all(names(b) %in% rownames(V)) &&
        all(names(b) %in% colnames(V))) {
      V <- V[names(b), names(b), drop = FALSE]
    } else {
      fpsm_logs[[fpsm_i]] <- data.table(
        Outcome = outcome, Exposure = exposure,
        Status = "COVARIANCE_NAME_MISMATCH", Seconds = elapsed,
        Message = "Coefficient names do not match covariance matrix"
      )
      next
    }

    se <- sqrt(diag(V))
    names(se) <- names(b)
    coef_names_clean <- gsub("`", "", names(b), fixed = TRUE)
    selected <- which(startsWith(coef_names_clean, exposure))

    if (!length(selected)) {
      fpsm_logs[[fpsm_i]] <- data.table(
        Outcome = outcome, Exposure = exposure,
        Status = "NO_EXPOSURE_COEFFICIENT",
        Seconds = elapsed,
        Message = paste(head(names(b), 30), collapse = " | ")
      )
      next
    }

    cov_eigen <- tryCatch(
      eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values,
      error = function(e) NA_real_
    )
    positive_definite <- all(is.finite(cov_eigen)) &&
      min(cov_eigen) > 0

    valid <- is.finite(se[selected]) &
      se[selected] > 0 &
      se[selected] < 10 &
      is.finite(b[selected]) &
      positive_definite &
      all(is.finite(se) & se > 0)

    fpsm_hr[[length(fpsm_hr) + 1L]] <- data.table(
      Outcome = outcome,
      Exposure = exposure,
      Contrast = coef_names_clean[selected],
      N = nrow(d),
      Events = sum(d$event),
      Model = "FPSM_Model4_PH_link",
      LogHR = as.numeric(b[selected]),
      SE = as.numeric(se[selected]),
      HR = ifelse(valid, exp(b[selected]), NA_real_),
      Lower95 = ifelse(valid, exp(b[selected] - 1.96 * se[selected]), NA_real_),
      Upper95 = ifelse(valid, exp(b[selected] + 1.96 * se[selected]), NA_real_),
      P = ifelse(valid, 2 * pnorm(-abs(b[selected] / se[selected])), NA_real_),
      ReliableWaldCI = valid
    )

    fpsm_logs[[fpsm_i]] <- data.table(
      Outcome = outcome,
      Exposure = exposure,
      Status = if (all(valid)) "COMPLETED_CHECK_CI" else "REVIEW_COVARIANCE",
      Seconds = elapsed,
      N = nrow(d),
      Events = sum(d$event),
      Warning = paste(warnings, collapse = " | "),
      MinCovarianceEigenvalue = if (length(cov_eigen)) min(cov_eigen) else NA_real_
    )

    # Save intermediate QC/log/results after each successful fit.
    fwrite(rbindlist(fpsm_qc, fill = TRUE),
           file.path(fpsm_dir, "FPSM_sample_QC.csv"), bom = TRUE)
    fwrite(rbindlist(fpsm_logs, fill = TRUE),
           file.path(fpsm_dir, "FPSM_fit_log.csv"), bom = TRUE)
    if (length(fpsm_hr)) {
      fwrite(rbindlist(fpsm_hr, fill = TRUE),
             file.path(fpsm_dir, "FPSM_Model4_results.csv"), bom = TRUE)
    }
  }
}

# Final FPSM outputs
if (length(fpsm_qc)) {
  fwrite(rbindlist(fpsm_qc, fill = TRUE),
         file.path(fpsm_dir, "FPSM_sample_QC.csv"), bom = TRUE)
}
if (length(fpsm_logs)) {
  fwrite(rbindlist(fpsm_logs, fill = TRUE),
         file.path(fpsm_dir, "FPSM_fit_log.csv"), bom = TRUE)
}
if (length(fpsm_hr)) {
  fpsm_result <- rbindlist(fpsm_hr, fill = TRUE)
  fwrite(fpsm_result,
         file.path(fpsm_dir, "FPSM_Model4_results.csv"), bom = TRUE)
  print(fpsm_result[, .(
    Outcome, Exposure, Contrast, N, Events,
    HR, Lower95, Upper95, P, ReliableWaldCI
  )])
}



# ============================================================
# C. Nine-category birth-period exposure analyses
#    CKM and all-cause mortality
#    C1. Nine-group Cox Models 1-3 (Supplementary Table 1)
# ============================================================

nine_dir <- file.path(output_dir, "nine_group")
dir.create(nine_dir, recursive = TRUE, showWarnings = FALSE)

# C1. Construct the nine birth-period categories.
# Group 6 (July-December 1954) is the reference group.
check_columns(raw, c("birth_year", "birth_mon"), "input data for nine-group analysis")
d9 <- copy(raw)

d9[, birth_ym := num(birth_year) * 100 + num(birth_mon)]
d9[, sugar_group9 := fcase(
  birth_ym >= 195110 & birth_ym <= 195203, "1",
  birth_ym >= 195204 & birth_ym <= 195209, "2",
  birth_ym >= 195210 & birth_ym <= 195303, "3",
  birth_ym >= 195304 & birth_ym <= 195309, "4",
  birth_ym >= 195310 & birth_ym <= 195406, "5",
  birth_ym >= 195407 & birth_ym <= 195412, "6",
  birth_ym >= 195501 & birth_ym <= 195506, "7",
  birth_ym >= 195507 & birth_ym <= 195512, "8",
  birth_ym >= 195601 & birth_ym <= 195603, "9",
  default = NA_character_
)]

nine_levels <- c("6", "9", "8", "7", "5", "4", "3", "2", "1")
nine_plot_order <- c("9", "8", "7", "6", "5", "4", "3", "2", "1")

nine_labels <- c(
  "9" = "-27 months",
  "8" = "-21 months",
  "7" = "-15 months",
  "6" = "Not rationed (reference)",
  "5" = "In utero",
  "4" = "In utero +6 months",
  "3" = "In utero +12 months",
  "2" = "In utero +18 months",
  "1" = "In utero +24 months"
)

if (anyNA(d9$sugar_group9)) {
  stop("Nine-group classification failed: some birth dates fall outside the nine categories.")
}
d9[, sugar_group9 := factor(sugar_group9, levels = nine_levels)]

nine_group_check <- d9[, .(
  N = .N,
  Earliest_YearMonth = min(birth_ym),
  Latest_YearMonth = max(birth_ym)
), by = sugar_group9]
fwrite(nine_group_check,
       file.path(nine_dir, "Nine_group_birth_period_check.csv"), bom = TRUE)

# C1a. Covariate processing for nine-group analyses.
# This follows the uploaded nine-group scripts: Ethnic is grouped into
# White / Non-White / Missing; birth month/season is NOT adjusted for.
d9[, Ethnic := as_ethnic3(Ethnic)]

nine_cat_vars <- c(
  "sex", "country", "maternal_smoking",
  "breastfed", "smoke", "drink", "PA"
)
d9[, (nine_cat_vars) := lapply(.SD, as_cat_fpsm),
   .SDcols = nine_cat_vars]

nine_tdi <- impute_median_with_indicator(d9$TDI, "TDI")
d9[, `:=`(TDI = nine_tdi$value, TDI_missing = nine_tdi$missing)]

d9[, baseline_date := parse_baseline_date(baseline)]
d9[, baseline_year := as.integer(format(baseline_date, "%Y"))]
d9[!baseline_year %in% 2006:2010, baseline_year := NA_integer_]

if (all(is.na(d9$baseline_year))) {
  stop("No valid baseline years (2006-2010) were identified for nine-group analyses.")
}
d9[, baseline_year_missing := as.integer(is.na(baseline_year))]
nine_median_year <- median(d9$baseline_year, na.rm = TRUE)
d9[is.na(baseline_year),
   baseline_year := as.integer(nine_median_year)]
d9[, baseline_year_ctr := baseline_year - 2008]

nine_model2 <- c(
  "sex", "Ethnic", "country",
  "maternal_smoking", "breastfed",
  "TDI", "TDI_missing",
  "baseline_year_ctr", "baseline_year_missing"
)
nine_model3 <- c(nine_model2, "smoke", "drink", "PA")
nine_models <- list(
  "Model 1" = character(0),
  "Model 2" = nine_model2,
  "Model 3" = nine_model3
)

nine_endpoints <- list(
  CKM = c(event = "CKMfu_new", age = "CKMage_new"),
  Death = c(event = "all_deathfu", age = "all_deathage")
)

# C1b. Fit nine-group Cox Models 1-3 and create Supplementary Table 1.
nine_cox_results <- list()
nine_counts <- list()
nine_i <- 0L

for (outcome in names(nine_endpoints)) {
  event_var <- nine_endpoints[[outcome]][["event"]]
  age_var <- nine_endpoints[[outcome]][["age"]]

  dd0 <- copy(d9)
  dd0[, event := num(get(event_var))]
  dd0[, exit_age := num(get(age_var))]
  dd <- dd0[
    event %in% 0:1 &
      is.finite(exit_age) &
      exit_age > 0 &
      !is.na(sugar_group9)
  ]
  dd[, event := as.integer(event)]

  nine_counts[[outcome]] <- dd[, .(
    N = .N,
    Events = sum(event)
  ), by = sugar_group9][, Outcome := outcome]

  for (model_name in names(nine_models)) {
    covs <- nine_models[[model_name]]

    # Match the supplied nine-group script: remove covariates that
    # are constant in this endpoint-specific analysis set.
    constant_covs <- covs[
      vapply(covs, function(v) uniqueN(dd[[v]]) < 2L, logical(1))
    ]
    active_covs <- setdiff(covs, constant_covs)

    model_vars <- unique(c("event", "exit_age", "sugar_group9", active_covs))
    model_data <- dd[, ..model_vars]
    model_data <- model_data[complete.cases(model_data)]

    for (v in names(model_data)) {
      if (is.factor(model_data[[v]])) {
        model_data[[v]] <- droplevels(model_data[[v]])
      }
    }

    constant_after_cc <- active_covs[
      vapply(active_covs, function(v) uniqueN(model_data[[v]]) < 2L, logical(1))
    ]
    if (length(constant_after_cc)) {
      stop(
        "Covariate(s) became constant after complete-case filtering in ",
        outcome, " / ", model_name, ": ",
        paste(constant_after_cc, collapse = ", ")
      )
    }

    if (uniqueN(model_data$sugar_group9) != 9L) {
      stop("Not all nine exposure groups are represented in ",
           outcome, " / ", model_name, " after model-specific exclusions.")
    }

    f <- reformulate(
      c("sugar_group9", active_covs),
      response = "Surv(exit_age, event)"
    )
    fit <- coxph(f, data = model_data, ties = "efron")
    beta <- coef(fit)
    V <- vcov(fit)

    exposure_terms <- paste0(
      "sugar_group9", nine_plot_order[nine_plot_order != "6"]
    )
    if (!all(exposure_terms %in% names(beta))) {
      stop("Non-estimable nine-group exposure coefficient: ",
           outcome, " / ", model_name)
    }

    global_test <- drop1(fit, test = "Chisq")
    global_p <- global_test["sugar_group9", "Pr(>Chi)"]

    for (g in nine_plot_order) {
      if (g == "6") {
        row <- data.table(
          Outcome = outcome, Group = g,
          Group_Label = nine_labels[[g]], Model = model_name,
          N_model = fit$n, Events_model = fit$nevent,
          HR = 1, CI_Lower = 1, CI_Upper = 1,
          P = NA_real_, P_global = as.numeric(global_p)
        )
      } else {
        term <- paste0("sugar_group9", g)
        b <- unname(beta[[term]])
        se <- sqrt(V[term, term])
        row <- data.table(
          Outcome = outcome, Group = g,
          Group_Label = nine_labels[[g]], Model = model_name,
          N_model = fit$n, Events_model = fit$nevent,
          HR = exp(b),
          CI_Lower = exp(b - 1.96 * se),
          CI_Upper = exp(b + 1.96 * se),
          P = 2 * pnorm(-abs(b / se)),
          P_global = as.numeric(global_p)
        )
      }
      nine_i <- nine_i + 1L
      nine_cox_results[[nine_i]] <- row
    }
  }
}

nine_cox_result <- rbindlist(nine_cox_results)
nine_cox_result[, HR_95CI := sprintf(
  "%.2f (%.2f, %.2f)", HR, CI_Lower, CI_Upper
)]
nine_cox_result[Group == "6", HR_95CI := "Reference"]
nine_cox_result[, P_formatted := fifelse(
  is.na(P), "-",
  fifelse(P < 0.001, "<0.001", sprintf("%.3f", P))
)]
nine_cox_result[, Group_Order := match(Group, nine_plot_order)]
setorder(nine_cox_result, Outcome, Group_Order, Model)

nine_cox_wide <- dcast(
  nine_cox_result,
  Outcome + Group_Order + Group_Label ~ Model,
  value.var = c("HR_95CI", "P_formatted")
)
setorder(nine_cox_wide, Outcome, Group_Order)

wb_nine <- createWorkbook()
addWorksheet(wb_nine, "Supplementary Table 1")
writeData(wb_nine, "Supplementary Table 1", nine_cox_wide)
addWorksheet(wb_nine, "All estimates")
writeData(wb_nine, "All estimates", nine_cox_result)
addWorksheet(wb_nine, "Birth group check")
writeData(wb_nine, "Birth group check", nine_group_check)
addWorksheet(wb_nine, "Sample counts")
writeData(wb_nine, "Sample counts", rbindlist(nine_counts))
saveWorkbook(
  wb_nine,
  file.path(nine_dir, "Supplementary_Table1_Cox_9Groups_CKM_Death.xlsx"),
  overwrite = TRUE
)
fwrite(
  nine_cox_result,
  file.path(nine_dir, "Supplementary_Table1_Cox_9Groups_CKM_Death.csv"),
  bom = TRUE
)

# ============================================================
# D. Kaplan-Meier curves from birth
#    Four-category exposure; CKM and all-cause mortality
#    Includes number-at-risk tables and high-resolution figures.
# ============================================================

km_dir <- file.path(output_dir, "KM_curves")
dir.create(km_dir, recursive = TRUE, showWarnings = FALSE)

km_group_labels <- c(
  "No rationing",
  "In utero",
  "In utero + (0,1] year",
  "In utero + (1,2] year"
)
km_group_colors <- c(
  "No rationing" = "#00428A",
  "In utero" = "#D73027",
  "In utero + (0,1] year" = "#1B7837",
  "In utero + (1,2] year" = "#D94801"
)

km_data <- copy(raw)
km_data[, KM_Group := factor(
  as.character(sugar_group4),
  levels = c("1", "2", "3", "4"),
  labels = km_group_labels
)]

make_km_figure <- function(data, event_var, age_var, outcome_name,
                           x_min, x_max, ymax, ystep, file_prefix) {
  x_ticks <- seq(x_min, floor(x_max / 5) * 5, by = 5)
  x_limits <- c(x_min - 1.8, x_max + 0.8)

  dat <- data.table(
    Group = data$KM_Group,
    Event = num(data[[event_var]]),
    Age = num(data[[age_var]])
  )

  age0_events <- dat[Event == 1 & Age == 0, .N]

  dat <- dat[
    !is.na(Group) &
      Event %in% 0:1 &
      is.finite(Age) &
      Age > 0
  ]
  dat[, Event := as.integer(Event)]
  dat[, Group := factor(Group, levels = km_group_labels)]

  counts <- dat[, .(
    N = .N,
    Events = sum(Event == 1)
  ), by = Group]

  if (nrow(counts) != 4L) {
    stop(outcome_name, ": one or more four-group categories are absent from the KM dataset.")
  }

  km_fit <- survfit(Surv(Age, Event) ~ Group, data = dat)
  km_summary <- summary(km_fit)

  curves <- data.table(
    Age = km_summary$time,
    Incidence = 1 - km_summary$surv,
    Group = sub("^Group=", "", as.character(km_summary$strata))
  )
  origin <- data.table(
    Age = rep(0, length(km_group_labels)),
    Incidence = rep(0, length(km_group_labels)),
    Group = km_group_labels
  )
  curves <- rbind(origin, curves)
  curves[, Group := factor(Group, levels = km_group_labels)]
  setorder(curves, Group, Age)

  p_main <- ggplot(
    curves,
    aes(x = Age, y = Incidence, color = Group)
  ) +
    geom_step(linewidth = 0.85, direction = "hv") +
    scale_color_manual(
      values = km_group_colors, breaks = km_group_labels, drop = FALSE
    ) +
    guides(color = guide_legend(
      override.aes = list(linewidth = 0.85)
    )) +
    scale_x_continuous(
      breaks = x_ticks, limits = x_limits,
      expand = expansion(mult = 0)
    ) +
    scale_y_continuous(
      breaks = seq(0, ymax, by = ystep),
      expand = expansion(mult = 0)
    ) +
    coord_cartesian(
      xlim = x_limits, ylim = c(-0.015, ymax), clip = "on"
    ) +
    labs(
      x = "Age in years",
      y = "Cumulative incidence",
      color = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = c(0.08, 0.88),
      legend.justification = c(0, 1),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 10),
      legend.key.width = unit(0.8, "cm"),
      axis.title.x = element_text(size = 12, margin = margin(t = 8)),
      axis.title.y = element_text(size = 12),
      axis.text.x = element_text(size = 10, color = "black"),
      axis.text.y = element_text(size = 10, color = "black"),
      axis.line = element_line(linewidth = 0.45),
      axis.ticks = element_line(linewidth = 0.45),
      panel.grid = element_blank(),
      plot.margin = margin(10, 18, 6, 15)
    )

  risk_summary <- summary(km_fit, times = x_ticks, extend = TRUE)
  risk_dt <- data.table(
    Age = risk_summary$time,
    N_risk = risk_summary$n.risk,
    Group = sub("^Group=", "", as.character(risk_summary$strata))
  )
  risk_dt[, Group := factor(Group, levels = km_group_labels)]
  risk_dt[, Risk_group := factor(
    as.character(Group), levels = rev(km_group_labels)
  )]

  color_dt <- data.table(
    Group = factor(km_group_labels, levels = km_group_labels),
    Risk_group = factor(km_group_labels, levels = rev(km_group_labels))
  )

  p_risk <- ggplot(risk_dt, aes(x = Age, y = Risk_group)) +
    geom_text(
      aes(label = N_risk), size = 3.4, hjust = 0.5, color = "black"
    ) +
    geom_segment(
      data = color_dt,
      aes(
        x = x_min - 1.45, xend = x_min - 0.95,
        y = Risk_group, yend = Risk_group, color = Group
      ),
      inherit.aes = FALSE,
      linewidth = 0.85,
      show.legend = FALSE
    ) +
    scale_color_manual(values = km_group_colors, guide = "none") +
    scale_x_continuous(
      breaks = x_ticks, limits = x_limits,
      expand = expansion(mult = 0)
    ) +
    scale_y_discrete(
      limits = rev(km_group_labels),
      expand = expansion(add = 0.45)
    ) +
    coord_cartesian(xlim = x_limits, clip = "off") +
    labs(title = "Number at risk", x = NULL, y = NULL) +
    theme_void(base_size = 12) +
    theme(
      plot.title = element_text(size = 12, face = "plain", hjust = 0),
      plot.title.position = "plot",
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank(),
      plot.margin = margin(0, 18, 10, 15)
    )

  g_main <- ggplotGrob(p_main)
  g_risk <- ggplotGrob(p_risk)
  common_widths <- unit.pmax(g_main$widths, g_risk$widths)
  g_main$widths <- common_widths
  g_risk$widths <- common_widths

  draw_full <- function() {
    grid.newpage()
    pushViewport(viewport(
      layout = grid.layout(
        nrow = 2, ncol = 1,
        heights = unit(c(4.0, 1.15), "null")
      )
    ))
    pushViewport(viewport(layout.pos.row = 1))
    grid.draw(g_main)
    popViewport()
    pushViewport(viewport(layout.pos.row = 2))
    grid.draw(g_risk)
    popViewport()
    popViewport()
  }

  # Print sample counts and age-zero events for transparent QC.
  cat("\nKM outcome:", outcome_name, "\n")
  cat("Events recorded at age 0 (excluded from plotted analysis): ",
      age0_events, "\n")
  print(counts)

  # Save number-at-risk table and group counts.
  fwrite(counts, file.path(km_dir, paste0(file_prefix, "_group_counts.csv")),
         bom = TRUE)
  fwrite(risk_dt, file.path(km_dir, paste0(file_prefix, "_number_at_risk.csv")),
         bom = TRUE)

  # Save vector PDF, 600-dpi PNG and TIFF.
  pdf_file <- file.path(km_dir, paste0(file_prefix, ".pdf"))
  if (capabilities("cairo")) {
    cairo_pdf(pdf_file, width = 10, height = 7.5,
              fallback_resolution = 600)
  } else {
    pdf(pdf_file, width = 10, height = 7.5, useDingbats = FALSE)
  }
  draw_full()
  dev.off()

  png(
    file.path(km_dir, paste0(file_prefix, "_600dpi.png")),
    width = 10, height = 7.5, units = "in", res = 600
  )
  draw_full()
  dev.off()

  tiff(
    file.path(km_dir, paste0(file_prefix, "_600dpi.tiff")),
    width = 10, height = 7.5, units = "in", res = 600,
    compression = "lzw"
  )
  draw_full()
  dev.off()

  invisible(list(fit = km_fit, counts = counts, risk_table = risk_dt))
}

# D1. CKM KM curve: age 40-66 years.
km_CKM <- make_km_figure(
  data = km_data,
  event_var = "CKMfu_new",
  age_var = "CKMage_new",
  outcome_name = "CKM",
  x_min = 40, x_max = 66,
  ymax = 0.50, ystep = 0.10,
  file_prefix = "Figure2a_CKM_4Groups"
)

# D2. All-cause mortality KM curve: age 50-66 years.
km_Death <- make_km_figure(
  data = km_data,
  event_var = "all_deathfu",
  age_var = "all_deathage",
  outcome_name = "All-cause mortality",
  x_min = 50, x_max = 66,
  ymax = 0.06, ystep = 0.02,
  file_prefix = "Figure2b_Death_4Groups"
)

# ============================================================
# E. Analysis completion
# ============================================================

cat("\n====================================================\n")
cat("All analyses have been scripted:\n")
cat("A. Two-/four-group Cox Models 1-3: CKM and Death\n")
cat("B. Two-/four-group FPSM Model 4: CKM and Death\n")
cat("C. Nine-group Cox Models 1-3: CKM and Death\n")
cat("D. Four-group KM curves from birth: CKM and Death\n")
cat("Output directory: ", output_dir, "\n", sep = "")
cat("====================================================\n")

cat("\nAll Cox, FPSM, nine-group and KM analysis sections completed.\n")
cat("Cox results: ", cox_dir, "\n", sep = "")
cat("FPSM results: ", fpsm_dir, "\n", sep = "")
