# ============================================================
# SAR: Short / Medium / Long Windows
# WITH FIXED-W POOLED RESIDUAL-RESAMPLING BOOTSTRAP
#
# short  = (L0 + L1 + L2 + L3)/4
# medium = (L4 + L5 + L6 + L7)/4
# long   = (L8 + L9 + L10 + L11 + L12)/5
#
# Two-way FE Spatial Autoregressive Model 
# SAR: y = rho Wy + X beta + FE + e
# ============================================================

rm(list = ls())
options(scipen = 999)

# ============================================================
# 0. packages
# ============================================================

pkgs <- c(
  "dplyr", "tidyr", "readr", "sf", "spdep",
  "splm", "plm", "Matrix", "purrr", "tibble"
)

new_pkgs <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]

if (length(new_pkgs) > 0) {
  install.packages(new_pkgs)
}

invisible(
  lapply(pkgs, library, character.only = TRUE)
)

# ============================================================
# 1. paths and parameters
# ============================================================

DATA_PATH <- "D:/data/ACLED/merged_conflict_era5_env_frp_201908_202311.csv"
SHP_PATH  <- "D:/data/shp/PRIO-GRID/PRIO-GRID.shp"

OUT_DIR <- "D:/data/ACLED/results_SAR_window_z0908knn5_residual"
if (!dir.exists(OUT_DIR)) {
  dir.create(OUT_DIR, recursive = TRUE)
}

START_DATE <- as.Date("2019-08-01")
END_DATE   <- as.Date("2023-11-01")

W_TYPE <- "knn"
K_NEIGHBOR <- 5

# Use 499 only for smoke tests. Use at least 999 successful draws for
# final percentile confidence intervals whenever runtime permits.
BOOT_B <- 1000
BOOT_SEED <- 123
MIN_SUCCESS_RATE <- 0.95

EXPOSURE_LIST <- c(
  "ln_conflict_count",
  "ln_conflict_deaths"
)

CONTROL_VARS <- c(
  "precip",
  "temp",
  "wind_speed"
)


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

make_listw <- function(
    grid,
    w_type = "knn",
    k = 5
) {
  
  if (!inherits(grid, "sf")) {
    stop("grid must be an sf object.")
  }
  
  if (!"gid" %in% names(grid)) {
    stop("grid must contain a gid column.")
  }
  
  grid <- grid %>%
    dplyr::mutate(gid = as.integer(gid)) %>%
    dplyr::arrange(gid)
  
  if (nrow(grid) < 2) {
    stop("At least two spatial units are required to construct W.")
  }
  
  if (anyNA(grid$gid) || anyDuplicated(grid$gid)) {
    stop("grid$gid must be non-missing and unique.")
  }
  
  if (any(!sf::st_is_valid(grid), na.rm = TRUE)) {
    stop("Invalid geometries found in grid. Repair geometries before building W.")
  }
  
  if (w_type == "queen") {
    
    nb <- spdep::poly2nb(
      grid,
      queen = TRUE
    )
    
  } else if (w_type == "knn") {
    
    if (length(k) != 1 || !is.finite(k) || k < 1) {
      stop("k must be one positive finite number.")
    }
    
    grid_proj <- sf::st_transform(
      grid,
      3857
    )
    
    coords <- sf::st_coordinates(
      sf::st_centroid(grid_proj)
    )
    
    coords <- as.matrix(coords)
    coords <- coords[, 1:2, drop = FALSE]
    
    k_use <- min(as.integer(k), nrow(grid) - 1)
    
    if (k_use < 1) {
      stop("The effective KNN k is less than one.")
    }
    
    nb <- spdep::knn2nb(
      spdep::knearneigh(
        coords,
        k = k_use
      )
    )
    
  } else {
    stop("w_type must be 'knn' or 'queen'.")
  }
  
  # Explicitly bind W's row/column order to gid order.
  attr(nb, "region.id") <- as.character(grid$gid)
  
  listw <- spdep::nb2listw(
    nb,
    style = "W",
    zero.policy = TRUE
  )
  
  region_id <- attr(listw$neighbours, "region.id")
  
  if (is.null(region_id) ||
      !identical(as.character(region_id), as.character(grid$gid))) {
    stop("The listw region.id order does not match sorted grid$gid.")
  }
  
  return(listw)
}

# ============================================================
# 4. SAR impact calculation
# For SAR:
# S = (I - rho W)^(-1) * beta I
# direct   = mean(diag(S))
# total    = mean(rowSums(S))
# indirect = total - direct
# ============================================================

calc_sar_impacts <- function(
    model,
    W_mat,
    x_vars
) {
  
  if (!is.matrix(W_mat) || nrow(W_mat) != ncol(W_mat)) {
    stop("W_mat must be a square matrix.")
  }
  
  coef_vec <- stats::coef(model)
  
  rho_name <- names(coef_vec)[
    grepl(
      "^(rho|lambda)$",
      names(coef_vec),
      ignore.case = TRUE
    )
  ]
  
  if (length(rho_name) != 1) {
    stop("Could not identify exactly one spatial-lag coefficient (rho/lambda).")
  }
  
  if (!all(x_vars %in% names(coef_vec))) {
    missing_x <- setdiff(x_vars, names(coef_vec))
    stop(
      "The following impact variables are absent from the model coefficients: ",
      paste(missing_x, collapse = ", ")
    )
  }
  
  rho <- unname(as.numeric(coef_vec[rho_name]))
  
  W <- Matrix::Matrix(
    W_mat,
    sparse = TRUE
  )
  
  I_N <- Matrix::Diagonal(nrow(W))
  
  # The spatial multiplier is common to all x_vars within one model.
  # Compute it once, then scale it by each coefficient.
  multiplier <- tryCatch(
    Matrix::solve(I_N - rho * W),
    error = function(e) {
      stop("Failed to invert I - rho*W while calculating impacts: ",
           conditionMessage(e))
    }
  )
  
  direct_multiplier <- mean(Matrix::diag(multiplier))
  total_multiplier <- mean(Matrix::rowSums(multiplier))
  indirect_multiplier <- total_multiplier - direct_multiplier
  
  beta <- unname(as.numeric(coef_vec[x_vars]))
  
  tibble::tibble(
    variable = x_vars,
    direct = beta * direct_multiplier,
    indirect = beta * indirect_multiplier,
    total = beta * total_multiplier,
    rho = rho,
    beta = beta
  )
}

# ============================================================
# 5. Fixed-W within-gid residual-resampling bootstrap for SAR impacts
#
# Conditional pseudo outcome:
#   y*_it = yhat_it + u*_it
#   yhat_it = y_it - uhat_it
#   u*_it is sampled with replacement from the centered residuals
#   observed for the same gid only.
#
# W is held fixed. This ordinary within-gid residual bootstrap
# preserves each gid's residual distribution, but does not preserve
# serial dependence, common time shocks, or SAR equilibrium feedback.
# It is not a null-restricted test bootstrap.
# ============================================================

bootstrap_sar_impacts <- function(
    df_model_original,
    model_original,
    formula_original,
    listw_fixed,
    W_mat_fixed,
    x_vars,
    B = 999,
    seed = 123,
    min_success_rate = 0.95
) {
  
  if (length(B) != 1 || !is.finite(B) || B < 1) {
    stop("B must be a positive integer.")
  }
  
  B <- as.integer(B)
  
  if (length(min_success_rate) != 1 ||
      !is.finite(min_success_rate) ||
      min_success_rate <= 0 ||
      min_success_rate > 1) {
    stop("min_success_rate must lie in (0, 1].")
  }
  
  required_cols <- c("gid", "time_id", "CO2")
  
  if (!all(required_cols %in% names(df_model_original))) {
    stop(
      "df_model_original is missing required columns: ",
      paste(setdiff(required_cols, names(df_model_original)), collapse = ", ")
    )
  }
  
  if (anyNA(df_model_original[, required_cols])) {
    stop("Bootstrap reference data contain missing gid, time_id, or CO2 values.")
  }
  
  if (anyDuplicated(df_model_original[c("gid", "time_id")])) {
    stop("Bootstrap reference data contain duplicate gid-time_id observations.")
  }
  
  gids <- sort(unique(as.integer(df_model_original$gid)))
  n_gid <- length(gids)
  n_time <- dplyr::n_distinct(df_model_original$time_id)
  
  if (nrow(df_model_original) != n_gid * n_time) {
    stop("Bootstrap reference data are not a balanced gid x time_id panel.")
  }
  
  if (!is.matrix(W_mat_fixed) || nrow(W_mat_fixed) != ncol(W_mat_fixed)) {
    stop("W_mat_fixed must be a square matrix.")
  }
  
  if (nrow(W_mat_fixed) != n_gid) {
    stop("Dimension of W_mat_fixed does not equal the number of gids.")
  }
  
  if (!is.null(rownames(W_mat_fixed)) &&
      !identical(as.character(rownames(W_mat_fixed)), as.character(gids))) {
    stop("W_mat_fixed row order does not match sorted bootstrap gids.")
  }
  
  set.seed(seed)
  
  boot_store <- list()
  failure_log <- list()
  fail_count <- 0
  
  # The bootstrap reference data must be in exactly the same order as
  # the residual vector returned by the fitted SAR model.
  res_raw_object <- stats::residuals(model_original)
  res_raw <- as.numeric(res_raw_object)
  
  if (length(res_raw) != nrow(df_model_original)) {
    stop(
      "Residual length does not equal the number of bootstrap-reference rows. ",
      "Residual/data ordering cannot be trusted."
    )
  }
  
  if (any(!is.finite(res_raw))) {
    stop("Non-finite residuals found in the original SAR model.")
  }
  
  # splm 1.6-5 spfeml returns residual values in time-major order.
  # Verify the numeric model data before mapping back to pdata order.
  time_order <- order(df_model_original$time_id, df_model_original$gid)
  fitted_model_y <- as.numeric(model_original$model[, 1])
  if (!isTRUE(all.equal(fitted_model_y,
                       as.numeric(df_model_original$CO2[time_order]),
                       check.attributes = FALSE))) {
    stop("Cannot verify splm model row order; bootstrap aborted.")
  }
  for (v in x_vars) {
    if (!isTRUE(all.equal(as.numeric(model_original$model[[v]]),
                         as.numeric(df_model_original[[v]][time_order]),
                         check.attributes = FALSE))) {
      stop("Model covariate order mismatch: ", v)
    }
  }
  residual_name_check <- identical(names(res_raw_object),
                                   rownames(df_model_original))
  res_raw <- res_raw[order(time_order)]
  residual_alignment_verified <- TRUE

  # Important: construct yhat from raw residuals. Center only the residual
  # pool that is resampled; do not use centered residuals to define yhat.
  y0 <- df_model_original$CO2
  yhat0 <- y0 - res_raw
  
  # Global centering, matching the default setup in code 3/4.
  # Sampling itself is still performed separately within every gid.
  res_centered <- res_raw - mean(res_raw)
  
  if (any(!is.finite(yhat0)) || any(!is.finite(res_centered))) {
    stop("Non-finite fitted values or centered residuals found.")
  }
  
  cat("\n====================================================\n")
  cat("Fixed-W within-gid residual-resampling bootstrap for SAR impacts\n")
  cat("B requested      =", B, "\n")
  cat("n_gid            =", n_gid, "\n")
  cat("n_time           =", n_time, "\n")
  cat("min success rate =", min_success_rate, "\n")
  cat("====================================================\n")
  
  for (b in seq_len(B)) {
    
    cat("Within-gid residual bootstrap:", b, "/", B, "\n")
    
    boot_result <- tryCatch({
      
      # Within-gid residual bootstrap: every gid resamples only from
      # its own centered residual history, with replacement.
      # yhat0 was built from raw residuals before centering.
      boot_df <- df_model_original %>%
        dplyr::mutate(
          .yhat0 = yhat0,
          .res_centered = res_centered
        ) %>%
        dplyr::group_by(gid) %>%
        dplyr::mutate(
          .res_star = sample(
            .res_centered,
            size = dplyr::n(),
            replace = TRUE
          ),
          CO2 = .yhat0 + .res_star
        ) %>%
        dplyr::ungroup() %>%
        dplyr::select(-.yhat0, -.res_centered, -.res_star)
      
      pdata_boot <- plm::pdata.frame(
        boot_df,
        index = c("gid", "time_id")
      )
      
      model_boot <- splm::spml(
        formula = formula_original,
        data = pdata_boot,
        listw = listw_fixed,
        model = "within",
        effect = "twoways",
        lag = TRUE,
        spatial.error = "none",
        zero.policy = TRUE
      )
      
      calc_sar_impacts(
        model = model_boot,
        W_mat = W_mat_fixed,
        x_vars = x_vars
      ) %>%
        dplyr::mutate(boot_id = b)
      
    }, error = function(e) {
      
      fail_count <<- fail_count + 1
      failure_log[[length(failure_log) + 1]] <<- tibble::tibble(
        boot_id = b,
        error = conditionMessage(e)
      )
      
      return(NULL)
    })
    
    if (!is.null(boot_result)) {
      boot_store[[length(boot_store) + 1]] <- boot_result
    }
  }
  
  success_count <- length(boot_store)
  success_rate <- success_count / B
  
  if (success_count == 0) {
    stop("All bootstrap replications failed.")
  }
  
  if (success_rate < min_success_rate) {
    failure_preview <- dplyr::bind_rows(failure_log) %>%
      dplyr::slice_head(n = 3) %>%
      dplyr::pull(error)
    
    stop(
      "Only ", success_count, " of ", B,
      " bootstrap replications succeeded (success rate = ",
      sprintf("%.3f", success_rate), "). Required minimum is ",
      min_success_rate, ". First errors: ",
      paste(failure_preview, collapse = " | ")
    )
  }
  
  if (fail_count > 0) {
    warning(
      fail_count, " of ", B,
      " bootstrap replications failed; successful draws are retained."
    )
  }
  
  boot_df_all <- dplyr::bind_rows(boot_store)
  
  boot_long <- boot_df_all %>%
    tidyr::pivot_longer(
      cols = c(direct, indirect, total),
      names_to = "effect_type",
      values_to = "boot_estimate"
    )
  
  boot_summary <- boot_long %>%
    dplyr::group_by(variable, effect_type) %>%
    dplyr::summarise(
      boot_mean = mean(boot_estimate),
      boot_se = stats::sd(boot_estimate),
      boot_low = stats::quantile(boot_estimate, 0.025),
      boot_high = stats::quantile(boot_estimate, 0.975),
      
      # Descriptive only; this is not a null-restricted bootstrap p value.
      boot_sign_tail_probability = 2 * pmin(
        mean(boot_estimate <= 0),
        mean(boot_estimate >= 0)
      ),
      
      boot_n = dplyr::n(),
      boot_requested = B,
      boot_success = success_count,
      boot_success_rate = success_rate,
      fail_count = fail_count,
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      ci_excludes_zero = boot_low * boot_high > 0,
      residual_name_check = residual_name_check,
      residual_alignment_verified = residual_alignment_verified,
      bootstrap_type =
        "fixed_W_within_gid_residual_resampling_bootstrap_conditional"
    )
  
  failure_log_tbl <- dplyr::bind_rows(failure_log)
  
  if (nrow(failure_log_tbl) == 0) {
    failure_log_tbl <- tibble::tibble(
      boot_id = integer(),
      error = character()
    )
  }
  
  return(list(
    summary = boot_summary,
    failure_log = failure_log_tbl
  ))
}

# ============================================================
# 6. read data
# ============================================================

df_wide <- readr::read_csv(
  DATA_PATH,
  show_col_types = FALSE
)

# ============================================================
# 7. wide -> long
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
    date = as.Date(
      sprintf("%d-%02d-01", Year, month)
    )
  ) %>%
  dplyr::filter(
    date >= START_DATE,
    date <= END_DATE
  ) %>%
  dplyr::arrange(gid, date)

# ============================================================
# 8. conflict variables
# ============================================================

df_long_raw <- df_long_raw %>%
  dplyr::mutate(
    ln_conflict_count =
      log1p(ConflictCount),
    
    ln_conflict_deaths =
      log1p(ConflictDeaths)
  )

# ============================================================
# 9. read grid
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
# 10. balanced panel
# ============================================================

n_months_full <- length(
  seq(
    START_DATE,
    END_DATE,
    by = "month"
  )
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
# 11. COVID control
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
    
    covid_preco2 =
      covid_dummy * pre_co2
  )

# ============================================================
# 12. create L0-L12
# ============================================================

df_base <- df_base %>%
  dplyr::mutate(
    time_id_full =
      as.integer(factor(date))
  ) %>%
  dplyr::arrange(
    gid,
    time_id_full
  ) %>%
  dplyr::group_by(gid)

for (lag_i in 0:12) {
  
  df_base <- df_base %>%
    dplyr::mutate(
      
      !!paste0(
        "L",
        lag_i,
        "_ln_conflict_count"
      ) :=
        dplyr::lag(
          ln_conflict_count,
          lag_i
        ),
      
      !!paste0(
        "L",
        lag_i,
        "_ln_conflict_deaths"
      ) :=
        dplyr::lag(
          ln_conflict_deaths,
          lag_i
        )
    )
}

df_base <- df_base %>%
  dplyr::ungroup()

# ============================================================
# 13. short / medium / long windows
# ============================================================

for (exposure_i in EXPOSURE_LIST) {
  
  short_vars <- paste0(
    "L",
    0:3,
    "_",
    exposure_i
  )
  
  medium_vars <- paste0(
    "L",
    4:7,
    "_",
    exposure_i
  )
  
  long_vars <- paste0(
    "L",
    8:12,
    "_",
    exposure_i
  )
  
  df_base[[paste0(
    "conflict_short_",
    exposure_i
  )]] <-
    rowMeans(
      df_base[, short_vars],
      na.rm = FALSE
    )
  
  df_base[[paste0(
    "conflict_medium_",
    exposure_i
  )]] <-
    rowMeans(
      df_base[, medium_vars],
      na.rm = FALSE
    )
  
  df_base[[paste0(
    "conflict_long_",
    exposure_i
  )]] <-
    rowMeans(
      df_base[, long_vars],
      na.rm = FALSE
    )
}

# ============================================================
# 14. coefficient extraction
# ============================================================

extract_coef_table <- function(model) {
  
  model_sum <- summary(model)
  
  coef_table <- as.data.frame(
    model_sum$CoefTable
  )
  
  out <- coef_table %>%
    tibble::rownames_to_column("term")
  
  names(out) <- gsub(
    " ",
    "_",
    names(out)
  )
  
  names(out) <- gsub(
    "-",
    "_",
    names(out)
  )
  
  names(out) <- gsub(
    "\\(|\\)|>|\\|",
    "",
    names(out)
  )
  
  if ("Estimate" %in% names(out)) {
    
    out <- out %>%
      dplyr::rename(
        estimate = Estimate
      )
  }
  
  if ("Std._Error" %in% names(out)) {
    
    out <- out %>%
      dplyr::rename(
        std_error = Std._Error
      )
  }
  
  p_col <- names(out)[
    grepl("Pr", names(out))
  ]
  
  if (length(p_col) == 1) {
    
    out <- out %>%
      dplyr::rename(
        p_value =
          dplyr::all_of(p_col)
      )
  }
  
  if (!"p_value" %in% names(out)) {
    out$p_value <- NA_real_
  }
  
  out <- out %>%
    dplyr::mutate(
      coefficient_significance =
        sig_star(p_value)
    )
  
  return(out)
}

# ============================================================
# 15. run SAR
# ============================================================

run_window_sar <- function(
    df_input,
    grid_input,
    exposure_base
) {
  
  cat("\n====================================================\n")
  cat("Running window SAR:", exposure_base, "\n")
  cat("====================================================\n")
  
  short_var <- paste0("conflict_short_", exposure_base)
  medium_var <- paste0("conflict_medium_", exposure_base)
  long_var <- paste0("conflict_long_", exposure_base)
  
  conflict_vars <- c(short_var, medium_var, long_var)
  
  needed_vars <- c(
    "gid",
    "date",
    "CO2",
    conflict_vars,
    CONTROL_VARS
  )
  
  df_model <- df_input %>%
    dplyr::select(dplyr::all_of(needed_vars))
  
  # First remove missing values, then validate the actual model sample.
  for (v in needed_vars[-c(1, 2)]) {
    df_model <- df_model %>%
      dplyr::filter(!is.na(.data[[v]]))
  }
  
  if (nrow(df_model) == 0) {
    stop("No complete observations remain for exposure: ", exposure_base)
  }
  
  if (anyDuplicated(df_model[c("gid", "date")])) {
    stop("Duplicate gid-date observations found after filtering.")
  }
  
  numeric_vars <- setdiff(needed_vars, c("gid", "date"))
  
  non_numeric_vars <- numeric_vars[
    !vapply(df_model[numeric_vars], is.numeric, logical(1))
  ]
  
  if (length(non_numeric_vars) > 0) {
    stop(
      "These model variables are not numeric: ",
      paste(non_numeric_vars, collapse = ", ")
    )
  }
  
  non_finite_vars <- numeric_vars[
    !vapply(
      df_model[numeric_vars],
      function(x) all(is.finite(x)),
      logical(1)
    )
  ]
  
  if (length(non_finite_vars) > 0) {
    stop(
      "Non-finite values found in: ",
      paste(non_finite_vars, collapse = ", ")
    )
  }
  
  model_dates <- sort(unique(df_model$date))
  
  if (length(model_dates) < 2) {
    stop("At least two time periods are required.")
  }
  
  expected_dates <- seq(
    min(model_dates),
    max(model_dates),
    by = "month"
  )
  
  if (!identical(model_dates, expected_dates)) {
    stop("The candidate model sample has missing calendar months.")
  }
  
  n_time_model <- length(model_dates)
  
  valid_gids_model <- df_model %>%
    dplyr::group_by(gid) %>%
    dplyr::summarise(
      n_time = dplyr::n_distinct(date),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_time == n_time_model) %>%
    dplyr::pull(gid)
  
  df_model <- df_model %>%
    dplyr::filter(gid %in% valid_gids_model)
  
  if (nrow(df_model) == 0) {
    stop("No balanced-panel gids remain for exposure: ", exposure_base)
  }
  
  n_gid_model <- dplyr::n_distinct(df_model$gid)
  
  if (nrow(df_model) != n_gid_model * n_time_model) {
    stop("Final model sample is not a balanced N x T panel.")
  }
  
  per_time_count <- df_model %>%
    dplyr::count(date, name = "n_gid")
  
  if (any(per_time_count$n_gid != n_gid_model)) {
    stop("The final model sample does not contain the same gids in every period.")
  }
  
  grid_model <- grid_input %>%
    dplyr::filter(gid %in% valid_gids_model) %>%
    dplyr::arrange(gid)
  
  if (nrow(grid_model) != n_gid_model ||
      anyDuplicated(grid_model$gid) ||
      !identical(as.integer(grid_model$gid), sort(as.integer(valid_gids_model)))) {
    stop("grid_model gids do not exactly match the balanced model sample.")
  }
  
  listw_model <- make_listw(
    grid = grid_model,
    w_type = W_TYPE,
    k = K_NEIGHBOR
  )
  
  w_gid_order <- attr(listw_model$neighbours, "region.id")
  
  if (is.null(w_gid_order)) {
    stop("listw has no region.id attribute.")
  }
  
  if (!identical(as.character(w_gid_order), as.character(grid_model$gid))) {
    stop("listw region.id order differs from grid_model gid order.")
  }
  
  W_mat <- spdep::listw2mat(listw_model)
  dimnames(W_mat) <- list(
    as.character(w_gid_order),
    as.character(w_gid_order)
  )
  
  df_model <- df_model %>%
    dplyr::mutate(
      time_id = match(date, model_dates)
    ) %>%
    dplyr::arrange(time_id, gid) %>%
    dplyr::mutate(
      .obs_key = paste(gid, time_id, sep = "__")
    )
  
  check_order <- df_model %>%
    dplyr::group_by(time_id) %>%
    dplyr::summarise(
      gid_order = paste(gid, collapse = "_"),
      .groups = "drop"
    )
  
  expected_gid_order <- paste(grid_model$gid, collapse = "_")
  
  if (length(unique(check_order$gid_order)) != 1) {
    stop("gid order differs across time periods.")
  }
  
  if (!identical(unique(check_order$gid_order), expected_gid_order)) {
    stop("gid order in data time blocks differs from grid/W order.")
  }
  
  x_vars <- c(conflict_vars, CONTROL_VARS)
  
  pdata <- plm::pdata.frame(
    df_model,
    index = c("gid", "time_id")
  )
  
  # Residuals are paired with this exact pdata-order reference data frame.
  df_model_pdata_order <- as.data.frame(pdata) %>%
    dplyr::mutate(
      gid = as.integer(as.character(gid)),
      time_id = as.integer(as.character(time_id)),
      date = as.Date(date),
      .obs_key = as.character(.obs_key)
    )
  
  if (anyDuplicated(df_model_pdata_order$.obs_key) ||
      !setequal(df_model_pdata_order$.obs_key, df_model$.obs_key)) {
    stop("pdata conversion changed the set of gid-time observations.")
  }
  
  if (!all(
    df_model_pdata_order$.obs_key ==
    paste(
      df_model_pdata_order$gid,
      df_model_pdata_order$time_id,
      sep = "__"
    )
  )) {
    stop("pdata-order keys are internally inconsistent.")
  }
  
  rownames(df_model_pdata_order) <- df_model_pdata_order$.obs_key
  
  order_check <- tibble::tibble(
    row_id = seq_len(nrow(df_model)),
    df_gid = df_model$gid,
    df_time = df_model$time_id,
    pdata_gid = df_model_pdata_order$gid,
    pdata_time = df_model_pdata_order$time_id,
    df_obs_key = df_model$.obs_key,
    pdata_obs_key = df_model_pdata_order$.obs_key
  )
  
  order_identical <- all(
    order_check$df_obs_key == order_check$pdata_obs_key
  )
  
  cat(
    "Is time-major df_model order identical to pdata order?",
    order_identical,
    "\n"
  )
  
  readr::write_csv(
    order_check,
    file.path(
      OUT_DIR,
      paste0("order_check_", exposure_base, ".csv")
    )
  )
  
  rhs_vars <- x_vars
  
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
  
  print(names(stats::coef(sar_model)))
  print(stats::coef(sar_model))
  
  coef_results <- extract_coef_table(sar_model) %>%
    dplyr::mutate(
      model = "SAR",
      exposure_base = exposure_base,
      n_gid = n_gid_model,
      n_time = n_time_model,
      n_obs = nrow(df_model),
      w_type = W_TYPE,
      k_neighbor = ifelse(W_TYPE == "knn", K_NEIGHBOR, NA)
    )
  
  impact_point <- calc_sar_impacts(
    model = sar_model,
    W_mat = W_mat,
    x_vars = x_vars
  ) %>%
    tidyr::pivot_longer(
      cols = c(direct, indirect, total),
      names_to = "effect_type",
      values_to = "estimate"
    )
  
  exposure_seed_offset <- match(exposure_base, EXPOSURE_LIST) - 1L
  
  impact_boot_object <- bootstrap_sar_impacts(
    df_model_original = df_model_pdata_order,
    model_original = sar_model,
    formula_original = sar_formula,
    listw_fixed = listw_model,
    W_mat_fixed = W_mat,
    x_vars = x_vars,
    B = BOOT_B,
    seed = BOOT_SEED + exposure_seed_offset,
    min_success_rate = MIN_SUCCESS_RATE
  )
  
  impact_boot <- impact_boot_object$summary
  
  boot_failure_log <- impact_boot_object$failure_log %>%
    dplyr::mutate(
      exposure_base = exposure_base,
      B_requested = BOOT_B
    )
  
  readr::write_csv(
    boot_failure_log,
    file.path(
      OUT_DIR,
      paste0("window_SAR_bootstrap_failures_", exposure_base, ".csv")
    )
  )
  
  impact_results <- impact_point %>%
    dplyr::left_join(
      impact_boot,
      by = c("variable", "effect_type")
    ) %>%
    dplyr::mutate(
      model = "SAR",
      exposure_base = exposure_base,
      variable_type = dplyr::case_when(
        variable %in% conflict_vars ~ "conflict_window",
        variable %in% CONTROL_VARS ~ "control",
        TRUE ~ "other"
      ),
      conflict_window = dplyr::case_when(
        variable == short_var ~ "short_L0_L3",
        variable == medium_var ~ "medium_L4_L7",
        variable == long_var ~ "long_L8_L12",
        TRUE ~ NA_character_
      ),
      n_gid = n_gid_model,
      n_time = n_time_model,
      n_obs = nrow(df_model),
      w_type = W_TYPE,
      k_neighbor = ifelse(W_TYPE == "knn", K_NEIGHBOR, NA),
      boot_bias = boot_mean - estimate,
      boot_bias_ratio = abs(boot_bias) / (abs(estimate) + 1e-8),
      estimate_inside_percentile_ci =
        estimate >= boot_low & estimate <= boot_high
    )
  
  readr::write_csv(
    coef_results,
    file.path(
      OUT_DIR,
      paste0("window_SAR_coefficients_", exposure_base, ".csv")
    )
  )
  
  readr::write_csv(
    impact_results,
    file.path(
      OUT_DIR,
      paste0("window_SAR_impacts_", exposure_base, ".csv")
    )
  )
  
  saveRDS(
    sar_model,
    file.path(
      OUT_DIR,
      paste0("window_SAR_model_", exposure_base, ".rds")
    )
  )
  
  return(list(
    model = sar_model,
    coefficients = coef_results,
    impacts = impact_results
  ))
}

# ============================================================
# 16. run all models
# ============================================================

all_results <- list()

for (exposure_i in EXPOSURE_LIST) {
  
  result_i <- run_window_sar(
    df_input = df_base,
    grid_input = grid_base,
    exposure_base = exposure_i
  )
  
  all_results[[exposure_i]] <- result_i
}

# ============================================================
# 17. combine outputs
# ============================================================

all_coef <- purrr::map_dfr(
  all_results,
  "coefficients",
  .id = "exposure"
)

all_impacts <- purrr::map_dfr(
  all_results,
  "impacts",
  .id = "exposure"
)

readr::write_csv(
  all_coef,
  file.path(
    OUT_DIR,
    "ALL_window_SAR_coefficients.csv"
  )
)

readr::write_csv(
  all_impacts,
  file.path(
    OUT_DIR,
    "ALL_window_SAR_impacts.csv"
  )
)

conflict_impacts <- all_impacts %>%
  dplyr::filter(
    variable_type == "conflict_window"
  )

readr::write_csv(
  conflict_impacts,
  file.path(
    OUT_DIR,
    "ONLY_conflict_window_SAR_impacts.csv"
  )
)

conflict_coefficients <- all_coef %>%
  dplyr::filter(
    grepl("^conflict_(short|medium|long)_ln_conflict", term) |
      term %in% c("rho", "lambda")
  )

readr::write_csv(
  conflict_coefficients,
  file.path(
    OUT_DIR,
    "ONLY_conflict_window_SAR_coefficients.csv"
  )
)

# ============================================================
# 18. diagnostic outputs for bootstrap bias and order alignment
# ============================================================

bias_diagnostics <- all_impacts %>%
  dplyr::filter(
    variable_type == "conflict_window"
  ) %>%
  dplyr::select(
    dplyr::any_of(c(
      "exposure",
      "exposure_base",
      "variable",
      "conflict_window",
      "effect_type",
      "estimate",
      "boot_mean",
      "boot_bias",
      "boot_bias_ratio",
      "boot_low",
      "boot_high",
      "estimate_inside_percentile_ci",
      "ci_excludes_zero",
      "boot_sign_tail_probability",
      "boot_n",
      "boot_requested",
      "boot_success",
      "boot_success_rate",
      "fail_count",
      "residual_name_check",
      "bootstrap_type"
    ))
  ) %>%
  dplyr::arrange(
    exposure_base,
    conflict_window,
    effect_type
  )

readr::write_csv(
  bias_diagnostics,
  file.path(
    OUT_DIR,
    "ONLY_conflict_window_bootstrap_bias_diagnostics.csv"
  )
)

print(conflict_coefficients)
print(conflict_impacts)
print(bias_diagnostics)

cat("\n====================================================\n")

cat("DONE.\n")

cat(
  "Window SAR + fixed-W within-gid residual-resampling bootstrap completed.\n"
)

cat("\nMain outputs:\n")
cat("ALL_window_SAR_coefficients.csv\n")
cat("ALL_window_SAR_impacts.csv\n")
cat("ONLY_conflict_window_SAR_coefficients.csv\n")
cat("ONLY_conflict_window_SAR_impacts.csv\n")
cat("ONLY_conflict_window_bootstrap_bias_diagnostics.csv\n")
cat("window_SAR_bootstrap_failures_<exposure>.csv\n")
cat("order_check_ln_conflict_count.csv\n")
cat("order_check_ln_conflict_deaths.csv\n")

cat("\nBootstrap method:\n")
cat("Fixed W; centered residuals sampled with replacement within each gid; conditional residual bootstrap.\n")
cat("Percentile CI is reported. boot_sign_tail_probability is descriptive, not a null-restricted bootstrap p-value.\n")

cat("\nOutput directory:\n")
cat(OUT_DIR, "\n")

cat("====================================================\n")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
