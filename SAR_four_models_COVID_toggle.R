# ============================================================
# SAR: Separate and Joint Window Models
# Output: coefficient tables + R2 / AIC / BIC fit statistics
#
# Model 1: Short-term conflict only
# Model 2: Medium-term conflict only
# Model 3: Long-term conflict only
# Model 4: Short + Medium + Long jointly
# ============================================================

rm(list = ls())
options(scipen = 999)

# ============================================================
# 0. packages
# ============================================================

pkgs <- c(
  "dplyr", "tidyr", "readr", "sf", "spdep",
  "splm", "plm", "purrr", "tibble"
)

new_pkgs <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]

if (length(new_pkgs) > 0) {
  install.packages(new_pkgs)
}

invisible(lapply(pkgs, library, character.only = TRUE))

# ============================================================
# 1. paths and parameters
# ============================================================

DATA_PATH <- "D:/data/ACLED/merged_conflict_era5_env_frp_201908_202311.csv"
SHP_PATH  <- "D:/data/shp/PRIO-GRID/PRIO-GRID.shp"
OUT_DIR   <- "D:/data/ACLED/results_SAR_four_model_coefficients"

if (!dir.exists(OUT_DIR)) {
  dir.create(OUT_DIR, recursive = TRUE)
}

START_DATE <- as.Date("2019-08-01")
END_DATE   <- as.Date("2023-11-01")

W_TYPE <- "knn"
K_NEIGHBOR <- 5

EXPOSURE_LIST <- c(
  "ln_conflict_count",
  "ln_conflict_deaths"
)

CONTROL_VARS <- c(
  "precip",
  "temp",
  "wind_speed"
)

# Toggle the COVID × pre-war CO2 control in all SAR specifications.
# TRUE  = include covid_preco2 in each model.
# FALSE = exclude covid_preco2 from each model.
USE_COVID_CONTROL <- FALSE

COVID_VARS <- if (isTRUE(USE_COVID_CONTROL)) {
  c("covid_preco2")
} else {
  character(0)
}

COVID_CONTROL_LABEL <- if (isTRUE(USE_COVID_CONTROL)) "Yes" else "No"

# ============================================================
# 2. significance stars
# ============================================================

sig_star <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    p < 0.1   ~ ".",
    TRUE      ~ ""
  )
}

# ============================================================
# 3. spatial weights
# ============================================================

make_listw <- function(grid, w_type = "knn", k = 5) {

  grid <- grid %>%
    dplyr::arrange(gid)

  if (w_type == "queen") {

    nb <- spdep::poly2nb(
      grid,
      queen = TRUE
    )

  } else if (w_type == "knn") {

    grid_proj <- sf::st_transform(grid, 3857)

    coords <- sf::st_coordinates(
      sf::st_centroid(grid_proj)
    )

    coords <- as.matrix(coords)
    coords <- coords[, 1:2, drop = FALSE]

    k_use <- min(k, nrow(grid) - 1)

    knn <- spdep::knearneigh(
      coords,
      k = k_use
    )

    nb <- spdep::knn2nb(knn)

  } else {

    stop("W_TYPE must be 'knn' or 'queen'")
  }

  listw <- spdep::nb2listw(
    nb,
    style = "W",
    zero.policy = TRUE
  )

  return(listw)
}

# ============================================================
# 4. coefficient extraction
# ============================================================

extract_coef_table <- function(model) {

  model_sum <- summary(model)

  coef_table <- as.data.frame(model_sum$CoefTable)

  out <- coef_table %>%
    tibble::rownames_to_column("term")

  names(out) <- gsub(" ", "_", names(out))
  names(out) <- gsub("-", "_", names(out))
  names(out) <- gsub("\\(|\\)|>|\\|", "", names(out))

  if ("Estimate" %in% names(out)) {
    out <- out %>%
      dplyr::rename(estimate = Estimate)
  }

  if ("Std._Error" %in% names(out)) {
    out <- out %>%
      dplyr::rename(std_error = Std._Error)
  }

  p_col <- names(out)[grepl("Pr", names(out))]

  if (length(p_col) == 1) {
    out <- out %>%
      dplyr::rename(p_value = dplyr::all_of(p_col))
  }

  if (!"p_value" %in% names(out)) {
    out$p_value <- NA_real_
  }

  out <- out %>%
    dplyr::mutate(
      coefficient_significance = sig_star(p_value)
    )

  return(out)
}

# ============================================================
# 4b. helpers for R2 / AIC / BIC
# ============================================================

first_finite_number <- function(x) {

  x_num <- suppressWarnings(as.numeric(x))

  if (length(x_num) == 0) {
    return(NA_real_)
  }

  x_num <- x_num[is.finite(x_num)]

  if (length(x_num) == 0) {
    return(NA_real_)
  }

  return(x_num[1])
}

get_model_loglik <- function(model) {

  # First try the standard method.
  ll_obj <- tryCatch(
    stats::logLik(model),
    error = function(e) NULL
  )

  ll_value <- first_finite_number(ll_obj)

  if (is.finite(ll_value)) {
    return(list(value = ll_value, object = ll_obj))
  }

  # Fallbacks for splm object structures.
  possible_fields <- c("logLik", "loglik", "LL", "ll")

  for (field_i in possible_fields) {
    if (!is.null(model[[field_i]])) {
      ll_value <- first_finite_number(model[[field_i]])

      if (is.finite(ll_value)) {
        return(list(value = ll_value, object = NULL))
      }
    }
  }

  return(list(value = NA_real_, object = NULL))
}

get_model_nobs <- function(model, residuals_i, df_model, loglik_object = NULL) {

  nobs_i <- tryCatch(
    stats::nobs(model),
    error = function(e) NA_real_
  )

  nobs_i <- first_finite_number(nobs_i)

  if (!is.finite(nobs_i) && !is.null(loglik_object)) {
    nobs_i <- first_finite_number(attr(loglik_object, "nobs"))
  }

  # BIC is conventionally based on the total panel observations.
  if (!is.finite(nobs_i)) {
    nobs_i <- nrow(df_model)
  }

  if (!is.finite(nobs_i) || nobs_i <= 0) {
    nobs_i <- length(residuals_i)
  }

  return(nobs_i)
}

get_model_npar <- function(model, loglik_object = NULL) {

  # If a logLik method supplies degrees of freedom, use it directly.
  if (!is.null(loglik_object)) {
    npar_i <- first_finite_number(attr(loglik_object, "df"))

    if (is.finite(npar_i)) {
      return(npar_i)
    }
  }

  coef_i <- tryCatch(
    stats::coef(model),
    error = function(e) numeric(0)
  )

  if (length(coef_i) == 0 && !is.null(model$coefficients)) {
    coef_i <- model$coefficients
  }

  coef_names <- names(coef_i)
  npar_i <- length(coef_i)

  # Add spatial coefficients only if coef(model) did not already include them.
  if (!("rho" %in% coef_names)) {
    if (!is.null(model$arcoef)) {
      npar_i <- npar_i + length(model$arcoef)
    } else if (!is.null(model$rho)) {
      npar_i <- npar_i + length(model$rho)
    }
  }

  if (!("lambda" %in% coef_names) && !is.null(model$lambda)) {
    npar_i <- npar_i + length(model$lambda)
  }

  # One variance parameter (sigma2) is part of the likelihood.
  npar_i <- npar_i + 1L

  return(npar_i)
}

# ============================================================
# 4c. fit-statistic extraction
#
# R2_within is a pseudo R2:
# 1 - sum(residuals^2) / sum(two-way demeaned CO2^2).
# It is appropriate for reporting fit in this two-way FE SAR setup,
# but should not be described as the ordinary OLS R-squared.
# ============================================================

extract_fit_statistics <- function(model, df_model) {

  residuals_i <- tryCatch(
    as.numeric(stats::residuals(model)),
    error = function(e) numeric(0)
  )

  if (length(residuals_i) == 0 && !is.null(model$residuals)) {
    residuals_i <- suppressWarnings(as.numeric(model$residuals))
  }

  y_i <- as.numeric(df_model$CO2)

  # Two-way fixed-effect transformation:
  # y_it - mean(y_i) - mean(y_t) + mean(y)
  y_gid_mean <- ave(
    y_i,
    df_model$gid,
    FUN = function(x) mean(x, na.rm = TRUE)
  )

  y_time_mean <- ave(
    y_i,
    df_model$time_id,
    FUN = function(x) mean(x, na.rm = TRUE)
  )

  y_grand_mean <- mean(y_i, na.rm = TRUE)

  y_within <- y_i - y_gid_mean - y_time_mean + y_grand_mean

  r2_within <- NA_real_

  if (length(residuals_i) == length(y_within)) {

    valid_i <- is.finite(residuals_i) & is.finite(y_within)

    rss <- sum(residuals_i[valid_i]^2)
    tss <- sum(y_within[valid_i]^2)

    if (is.finite(rss) && is.finite(tss) && tss > 0) {
      r2_within <- 1 - rss / tss
    }
  }

  ll_info <- get_model_loglik(model)

  loglik_i <- ll_info$value

  nobs_i <- get_model_nobs(
    model = model,
    residuals_i = residuals_i,
    df_model = df_model,
    loglik_object = ll_info$object
  )

  npar_i <- get_model_npar(
    model = model,
    loglik_object = ll_info$object
  )

  # Use AIC/BIC methods when present; otherwise calculate manually.
  aic_i <- tryCatch(
    first_finite_number(stats::AIC(model)),
    error = function(e) NA_real_
  )

  bic_i <- tryCatch(
    first_finite_number(stats::BIC(model)),
    error = function(e) NA_real_
  )

  if (!is.finite(aic_i) &&
      is.finite(loglik_i) &&
      is.finite(npar_i)) {
    aic_i <- -2 * loglik_i + 2 * npar_i
  }

  if (!is.finite(bic_i) &&
      is.finite(loglik_i) &&
      is.finite(npar_i) &&
      is.finite(nobs_i) &&
      nobs_i > 0) {
    bic_i <- -2 * loglik_i + log(nobs_i) * npar_i
  }

  return(
    tibble::tibble(
      R2_within = r2_within,
      LogLik = loglik_i,
      AIC = aic_i,
      BIC = bic_i,
      n_parameters = npar_i,
      n_obs_ic = nobs_i
    )
  )
}

# ============================================================
# 4d. ensure table contains all four model columns
# ============================================================

ensure_model_columns <- function(data, model_names) {

  for (model_i in model_names) {
    if (!(model_i %in% names(data))) {
      data[[model_i]] <- ""
    }
  }

  data <- data %>%
    dplyr::select(
      Variable,
      dplyr::all_of(model_names)
    )

  return(data)
}

# ============================================================
# 5. read data
# ============================================================

df_wide <- readr::read_csv(
  DATA_PATH,
  show_col_types = FALSE
)

# ============================================================
# 6. wide to long
# ============================================================

df_long_raw <- df_wide %>%
  tidyr::pivot_longer(
    cols = -c(gid, Year),
    names_to = c(".value", "month"),
    names_pattern = "(.+)_(\\d+)"
  ) %>%
  dplyr::mutate(
    gid = as.integer(gid),
    month = as.integer(month),
    date = as.Date(sprintf("%d-%02d-01", Year, month))
  ) %>%
  dplyr::filter(
    date >= START_DATE,
    date <= END_DATE
  ) %>%
  dplyr::arrange(gid, date)

# ============================================================
# 7. conflict variables
# ============================================================

df_long_raw <- df_long_raw %>%
  dplyr::mutate(
    ln_conflict_count = log1p(ConflictCount),
    ln_conflict_deaths = log1p(ConflictDeaths)
  )

# ============================================================
# 8. read grid
# ============================================================

grid_raw <- sf::st_read(
  SHP_PATH,
  quiet = TRUE
) %>%
  dplyr::mutate(
    gid = as.integer(gid)
  ) %>%
  dplyr::filter(
    gid %in% unique(df_long_raw$gid)
  ) %>%
  dplyr::arrange(gid)

df_long_raw <- df_long_raw %>%
  dplyr::filter(
    gid %in% grid_raw$gid
  )

# ============================================================
# 9. balanced panel
# ============================================================

n_months_full <- length(
  seq(START_DATE, END_DATE, by = "month")
)

valid_gids <- df_long_raw %>%
  dplyr::group_by(gid) %>%
  dplyr::summarise(
    n_time = dplyr::n_distinct(date),
    .groups = "drop"
  ) %>%
  dplyr::filter(
    n_time == n_months_full
  ) %>%
  dplyr::pull(gid)

df_base <- df_long_raw %>%
  dplyr::filter(
    gid %in% valid_gids
  )

grid_base <- grid_raw %>%
  dplyr::filter(
    gid %in% valid_gids
  ) %>%
  dplyr::arrange(gid)

# ============================================================
# 10. COVID control
# ============================================================

pre_covid_co2 <- df_base %>%
  dplyr::filter(
    date < as.Date("2020-03-01")
  ) %>%
  dplyr::group_by(gid) %>%
  dplyr::summarise(
    pre_co2 = mean(CO2, na.rm = TRUE),
    .groups = "drop"
  )

df_base <- df_base %>%
  dplyr::left_join(
    pre_covid_co2,
    by = "gid"
  ) %>%
  dplyr::mutate(
    covid_dummy = ifelse(
      date >= as.Date("2020-03-01") &
        date <= as.Date("2021-12-01"),
      1,
      0
    ),
    covid_preco2 = covid_dummy * pre_co2
  )

# ============================================================
# 11. create L0-L12 variables
# ============================================================

df_base <- df_base %>%
  dplyr::mutate(
    time_id_full = as.integer(factor(date))
  ) %>%
  dplyr::arrange(gid, time_id_full) %>%
  dplyr::group_by(gid)

for (lag_i in 0:12) {

  df_base <- df_base %>%
    dplyr::mutate(
      !!paste0("L", lag_i, "_ln_conflict_count") :=
        dplyr::lag(ln_conflict_count, lag_i),

      !!paste0("L", lag_i, "_ln_conflict_deaths") :=
        dplyr::lag(ln_conflict_deaths, lag_i)
    )
}

df_base <- df_base %>%
  dplyr::ungroup()

# ============================================================
# 12. create short / medium / long windows
# ============================================================

for (exposure_i in EXPOSURE_LIST) {

  short_vars <- paste0("L", 0:3, "_", exposure_i)
  medium_vars <- paste0("L", 4:7, "_", exposure_i)
  long_vars <- paste0("L", 8:12, "_", exposure_i)

  df_base[[paste0("conflict_short_", exposure_i)]] <-
    rowMeans(df_base[, short_vars], na.rm = FALSE)

  df_base[[paste0("conflict_medium_", exposure_i)]] <-
    rowMeans(df_base[, medium_vars], na.rm = FALSE)

  df_base[[paste0("conflict_long_", exposure_i)]] <-
    rowMeans(df_base[, long_vars], na.rm = FALSE)
}

# ============================================================
# 13. run four SAR models
# ============================================================

run_four_sar_models <- function(
    df_input,
    grid_input,
    exposure_base
) {

  cat("\n====================================================\n")
  cat("Running four SAR models for:", exposure_base, "\n")
  cat("====================================================\n")

  short_var <- paste0("conflict_short_", exposure_base)
  medium_var <- paste0("conflict_medium_", exposure_base)
  long_var <- paste0("conflict_long_", exposure_base)

  all_conflict_vars <- c(
    short_var,
    medium_var,
    long_var
  )

  needed_vars <- c(
    "gid",
    "date",
    "CO2",
    all_conflict_vars,
    CONTROL_VARS,
    COVID_VARS
  )

  df_model <- df_input %>%
    dplyr::select(
      dplyr::all_of(needed_vars)
    )

  for (v in needed_vars[-c(1, 2)]) {
    df_model <- df_model %>%
      dplyr::filter(
        !is.na(.data[[v]])
      )
  }

  n_time_model <- length(unique(df_model$date))

  valid_gids_model <- df_model %>%
    dplyr::group_by(gid) %>%
    dplyr::summarise(
      n_time = dplyr::n_distinct(date),
      .groups = "drop"
    ) %>%
    dplyr::filter(
      n_time == n_time_model
    ) %>%
    dplyr::pull(gid)

  df_model <- df_model %>%
    dplyr::filter(
      gid %in% valid_gids_model
    )

  grid_model <- grid_input %>%
    dplyr::filter(
      gid %in% valid_gids_model
    ) %>%
    dplyr::arrange(gid)

  listw_model <- make_listw(
    grid = grid_model,
    w_type = W_TYPE,
    k = K_NEIGHBOR
  )

  df_model <- df_model %>%
    dplyr::mutate(
      time_id = as.integer(factor(date))
    ) %>%
    dplyr::arrange(time_id, gid)

  check_order <- df_model %>%
    dplyr::group_by(time_id) %>%
    dplyr::summarise(
      gid_order = paste(gid, collapse = "_"),
      .groups = "drop"
    )

  if (length(unique(check_order$gid_order)) != 1) {
    stop("gid order differs across time periods.")
  }

  pdata <- plm::pdata.frame(
    df_model,
    index = c("gid", "time_id")
  )

  model_specs <- list(
    M1_Short_only = c(short_var),
    M2_Medium_only = c(medium_var),
    M3_Long_only = c(long_var),
    M4_Full_model = c(short_var, medium_var, long_var)
  )

  model_names <- names(model_specs)

  coef_all <- list()
  model_all <- list()
  fit_all <- list()

  for (model_name in model_names) {

    cat("\nRunning:", model_name, "\n")

    rhs_vars <- c(
      model_specs[[model_name]],
      CONTROL_VARS,
      COVID_VARS
    )

    sar_formula <- stats::as.formula(
      paste(
        "CO2 ~",
        paste(rhs_vars, collapse = " + ")
      )
    )

    print(sar_formula)

    sar_model <- splm::spml(
      formula = sar_formula,
      data = pdata,
      listw = listw_model,
      model = "within",
      effect = "twoways",
      lag = TRUE,
      spatial.error = "none",
      zero.policy = TRUE
    )

    coef_i <- extract_coef_table(sar_model) %>%
      dplyr::mutate(
        model_name = model_name,
        exposure_base = exposure_base,
        n_gid = length(unique(df_model$gid)),
        n_time = n_time_model,
        n_obs = nrow(df_model),
        w_type = W_TYPE,
        k_neighbor = ifelse(W_TYPE == "knn", K_NEIGHBOR, NA)
      )

    fit_i <- extract_fit_statistics(
      model = sar_model,
      df_model = df_model
    ) %>%
      dplyr::mutate(
        model_name = model_name,
        exposure_base = exposure_base,
        n_gid = length(unique(df_model$gid)),
        n_time = n_time_model,
        n_obs = nrow(df_model),
        w_type = W_TYPE,
        k_neighbor = ifelse(W_TYPE == "knn", K_NEIGHBOR, NA)
      ) %>%
      dplyr::select(
        model_name,
        exposure_base,
        R2_within,
        LogLik,
        AIC,
        BIC,
        n_parameters,
        n_obs_ic,
        n_gid,
        n_time,
        n_obs,
        w_type,
        k_neighbor
      )

    coef_all[[model_name]] <- coef_i
    model_all[[model_name]] <- sar_model
    fit_all[[model_name]] <- fit_i

    saveRDS(
      sar_model,
      file.path(
        OUT_DIR,
        paste0(
          "SAR_",
          model_name,
          "_",
          exposure_base,
          ".rds"
        )
      )
    )
  }

  coef_all_df <- dplyr::bind_rows(coef_all)
  fit_all_df <- dplyr::bind_rows(fit_all)

  readr::write_csv(
    coef_all_df,
    file.path(
      OUT_DIR,
      paste0(
        "ALL_four_model_coefficients_",
        exposure_base,
        ".csv"
      )
    )
  )

  readr::write_csv(
    fit_all_df,
    file.path(
      OUT_DIR,
      paste0(
        "SAR_model_fit_statistics_",
        exposure_base,
        ".csv"
      )
    )
  )

  # ==========================================================
  # 14. paper-style coefficient table
  # ==========================================================

  paper_coef <- coef_all_df %>%
    dplyr::filter(
      term %in% c(
        short_var,
        medium_var,
        long_var,
        "rho",
        "lambda"
      )
    ) %>%
    dplyr::mutate(
      term_clean = dplyr::case_when(
        term == short_var ~ "Conflict (Short-term)",
        term == medium_var ~ "Conflict (Medium-term)",
        term == long_var ~ "Conflict (Long-term)",
        term %in% c("rho", "lambda") ~
          "Spatial autoregressive coefficient (rho)",
        TRUE ~ term
      ),
      coef_text = sprintf(
        "%.4f%s (%.4f)",
        estimate,
        coefficient_significance,
        std_error
      )
    ) %>%
    dplyr::select(
      term_clean,
      model_name,
      coef_text
    ) %>%
    tidyr::pivot_wider(
      names_from = model_name,
      values_from = coef_text
    )

  paper_table <- tibble::tibble(
    Variable = c(
      "Conflict (Short-term)",
      "Conflict (Medium-term)",
      "Conflict (Long-term)",
      "Spatial autoregressive coefficient (rho)"
    )
  ) %>%
    dplyr::left_join(
      paper_coef,
      by = c("Variable" = "term_clean")
    ) %>%
    dplyr::mutate(
      dplyr::across(
        .cols = -Variable,
        .fns = ~ ifelse(is.na(.x), "", .x)
      )
    )

  paper_table <- ensure_model_columns(
    data = paper_table,
    model_names = model_names
  )

  # ==========================================================
  # 14b. R2, AIC, BIC rows for paper table
  # ==========================================================

  fit_for_paper <- fit_all_df %>%
    dplyr::select(
      model_name,
      R2_within,
      AIC,
      BIC
    ) %>%
    tidyr::pivot_longer(
      cols = c(R2_within, AIC, BIC),
      names_to = "statistic",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      Variable = dplyr::recode(
        statistic,
        R2_within = "Within pseudo R2",
        AIC = "AIC",
        BIC = "BIC"
      ),
      value_text = dplyr::case_when(
        is.na(value) ~ "",
        Variable == "Within pseudo R2" ~ sprintf("%.4f", value),
        TRUE ~ sprintf("%.2f", value)
      )
    ) %>%
    dplyr::select(
      Variable,
      model_name,
      value_text
    ) %>%
    tidyr::pivot_wider(
      names_from = model_name,
      values_from = value_text
    )

  fit_for_paper <- ensure_model_columns(
    data = fit_for_paper,
    model_names = model_names
  )

  # ==========================================================
  # 14c. model information rows
  # ==========================================================

  model_info <- tibble::tibble(
    Variable = c(
      "Grid fixed effects",
      "Month fixed effects",
      "Controls",
      "COVID × Pre-war CO2",
      "N",
      "Number of grids"
    ),
    M1_Short_only = c(
      "Yes",
      "Yes",
      "Yes",
      COVID_CONTROL_LABEL,
      as.character(nrow(df_model)),
      as.character(length(unique(df_model$gid)))
    ),
    M2_Medium_only = c(
      "Yes",
      "Yes",
      "Yes",
      COVID_CONTROL_LABEL,
      as.character(nrow(df_model)),
      as.character(length(unique(df_model$gid)))
    ),
    M3_Long_only = c(
      "Yes",
      "Yes",
      "Yes",
      COVID_CONTROL_LABEL,
      as.character(nrow(df_model)),
      as.character(length(unique(df_model$gid)))
    ),
    M4_Full_model = c(
      "Yes",
      "Yes",
      "Yes",
      COVID_CONTROL_LABEL,
      as.character(nrow(df_model)),
      as.character(length(unique(df_model$gid)))
    )
  )

  model_info <- ensure_model_columns(
    data = model_info,
    model_names = model_names
  )

  paper_table_final <- dplyr::bind_rows(
    paper_table,
    fit_for_paper,
    model_info
  )

  readr::write_csv(
    paper_table_final,
    file.path(
      OUT_DIR,
      paste0(
        "Table1_four_model_SAR_coefficients_",
        exposure_base,
        ".csv"
      )
    )
  )

  print(paper_table_final)

  return(
    list(
      models = model_all,
      coefficients_raw = coef_all_df,
      model_fit = fit_all_df,
      paper_table = paper_table_final
    )
  )
}

# ============================================================
# 15. run all exposure variables
# ============================================================

all_results <- list()

for (exposure_i in EXPOSURE_LIST) {

  result_i <- run_four_sar_models(
    df_input = df_base,
    grid_input = grid_base,
    exposure_base = exposure_i
  )

  all_results[[exposure_i]] <- result_i
}

# ============================================================
# 16. combine outputs
# ============================================================

all_coef <- purrr::map_dfr(
  all_results,
  "coefficients_raw",
  .id = "exposure"
)

all_fit <- purrr::map_dfr(
  all_results,
  "model_fit",
  .id = "exposure"
)

all_paper_tables <- purrr::map_dfr(
  all_results,
  "paper_table",
  .id = "exposure"
)

readr::write_csv(
  all_coef,
  file.path(
    OUT_DIR,
    "ALL_four_model_SAR_coefficients_raw.csv"
  )
)
 
readr::write_csv(
  all_fit,
  file.path(
    OUT_DIR,
    "ALL_SAR_model_fit_statistics.csv"
  )
)

readr::write_csv(
  all_paper_tables,
  file.path(
    OUT_DIR,
    "ALL_Table1_four_model_SAR_coefficients_paper_format.csv"
  )
)

cat("\n====================================================\n")
cat("DONE.\n")
cat("Four-model SAR coefficient and fit-statistics tables completed.\n")
cat("\nMain outputs:\n")
cat("1. Table1_four_model_SAR_coefficients_ln_conflict_count.csv\n")
cat("2. Table1_four_model_SAR_coefficients_ln_conflict_deaths.csv\n")
cat("3. SAR_model_fit_statistics_ln_conflict_count.csv\n")
cat("4. SAR_model_fit_statistics_ln_conflict_deaths.csv\n")
cat("5. ALL_Table1_four_model_SAR_coefficients_paper_format.csv\n")
cat("6. ALL_four_model_SAR_coefficients_raw.csv\n")
cat("7. ALL_SAR_model_fit_statistics.csv\n")
cat("\nOutput directory:\n")
cat(OUT_DIR, "\n")
cat("====================================================\n")
