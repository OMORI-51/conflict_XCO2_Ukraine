# ============================================================
# DIAGNOSTICS: Wald + LR tests for SDM reduction
# Exposure: ln_conflict_deaths
#
# Output:
# Wald_LR_tests.csv
# ============================================================

rm(list = ls())
options(scipen = 999)

# ============================================================
# packages
# ============================================================

pkgs <- c(
  "dplyr",
  "tidyr",
  "sf",
  "spdep",
  "splm",
  "plm",
  "readr",
  "tibble",
  "purrr",
  "Matrix"
)

new_pkgs <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]

if(length(new_pkgs) > 0){
  install.packages(new_pkgs)
}

invisible(
  lapply(pkgs, library, character.only = TRUE)
)

# ============================================================
# paths
# ============================================================

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
ROOT <- if (length(script)) dirname(dirname(normalizePath(script))) else getwd()
EXTERNAL <- Sys.getenv("XCO2_DATA_DIR", unset = file.path(dirname(ROOT), "external_data"))
DATA_PATH <- file.path(ROOT, "merged_conflict_era5_env_frp_201908_202311.csv")
SHP_PATH <- file.path(EXTERNAL, "shp", "PRIO-GRID", "PRIO-GRID.shp")
OUT_DIR <- file.path(ROOT, "results", "Wald_LR")

if(!dir.exists(OUT_DIR)){
  dir.create(OUT_DIR, recursive = TRUE)
}

START_DATE <- as.Date("2019-08-01")
END_DATE   <- as.Date("2023-11-01")

W_TYPE <- "knn"
K_NEIGHBOR <- 5

# ============================================================
# significance stars
# ============================================================

sig_star <- function(p){
  dplyr::case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    p < 0.1   ~ ".",
    TRUE ~ ""
  )
}

# ============================================================
# spatial weights
# ============================================================

make_listw <- function(grid, w_type = "knn", k = 5){
  
  grid <- grid %>%
    dplyr::arrange(gid)
  
  if(w_type == "queen"){
    
    nb <- spdep::poly2nb(
      grid,
      queen = TRUE
    )
    
  } else if(w_type == "knn"){
    
    grid_proj <- sf::st_transform(
      grid,
      3857
    )
    
    coords <- sf::st_coordinates(
      sf::st_centroid(grid_proj)
    )
    
    coords <- as.matrix(coords)
    
    k_use <- min(k, nrow(grid) - 1)
    
    knn <- spdep::knearneigh(
      coords,
      k = k_use
    )
    
    nb <- spdep::knn2nb(knn)
    
  } else {
    
    stop("W_TYPE must be queen or knn")
  }
  
  listw <- spdep::nb2listw(
    nb,
    style = "W",
    zero.policy = TRUE
  )
  
  return(listw)
}

# ============================================================
# add spatially lagged X variables: WX
# ============================================================

add_wx_vars <- function(df, W_mat, x_vars){
  
  df <- df %>%
    dplyr::arrange(time_id, gid)
  
  out_list <- list()
  
  for(t in sort(unique(df$time_id))){
    
    df_t <- df %>%
      dplyr::filter(time_id == t) %>%
      dplyr::arrange(gid)
    
    for(v in x_vars){
      
      wx_name <- paste0("W_", v)
      
      df_t[[wx_name]] <- as.numeric(
        W_mat %*% as.matrix(df_t[[v]])
      )
    }
    
    out_list[[as.character(t)]] <- df_t
  }
  
  out <- dplyr::bind_rows(out_list) %>%
    dplyr::arrange(gid, time_id)
  
  return(out)
}

# ============================================================
# safe vcov matrix
# ============================================================

safe_vcov <- function(model){
  
  coef_vec <- stats::coef(model)
  
  vc <- as.matrix(
    stats::vcov(model)
  )
  
  if(is.null(rownames(vc)) || is.null(colnames(vc))){
    rownames(vc) <- names(coef_vec)
    colnames(vc) <- names(coef_vec)
  }
  
  return(vc)
}

# ============================================================
# safe logLik extraction for splm objects
# ============================================================

safe_logLik_value <- function(model){
  
  out <- tryCatch(
    {
      as.numeric(stats::logLik(model))
    },
    error = function(e){
      NA_real_
    }
  )
  
  if(!is.na(out)){
    return(out)
  }
  
  possible_names <- c(
    "logLik",
    "ll",
    "LL",
    "loglik",
    "logLikValue",
    "log.likelihood"
  )
  
  for(nm in possible_names){
    
    if(!is.null(model[[nm]])){
      
      val <- suppressWarnings(
        as.numeric(model[[nm]])
      )
      
      if(length(val) > 0 && !is.na(val[1])){
        return(val[1])
      }
    }
  }
  
  return(NA_real_)
}

# ============================================================
# Wald test: SDM -> SAR
# H0: theta = 0
# ============================================================

wald_sdm_to_sar <- function(sdm_model, wx_vars){
  
  coef_vec <- stats::coef(sdm_model)
  vc <- safe_vcov(sdm_model)
  
  theta_names <- wx_vars[
    wx_vars %in% names(coef_vec)
  ]
  
  if(length(theta_names) == 0){
    stop("No WX coefficients found in SDM model.")
  }
  
  b <- coef_vec[theta_names]
  
  V <- vc[
    theta_names,
    theta_names,
    drop = FALSE
  ]
  
  stat <- as.numeric(
    t(b) %*% solve(V) %*% b
  )
  
  df <- length(theta_names)
  
  p <- stats::pchisq(
    stat,
    df = df,
    lower.tail = FALSE
  )
  
  tibble::tibble(
    test = "Wald: SDM -> SAR",
    null_hypothesis = "H0: theta = 0",
    statistic = stat,
    parameter = df,
    p_value = p,
    significance = sig_star(p),
    conclusion = dplyr::case_when(
      p < 0.05 ~ "Reject SAR reduction; SDM preferred over SAR",
      TRUE ~ "Do not reject SAR reduction; SAR acceptable"
    )
  )
}

# ============================================================
# Wald test: SDM -> SEM
# H0: theta + rho * beta = 0
# ============================================================

wald_sdm_to_sem <- function(sdm_model, x_vars, wx_vars){
  
  coef_vec <- stats::coef(sdm_model)
  vc <- safe_vcov(sdm_model)
  
  rho_name <- names(coef_vec)[
    grepl(
      "^(rho|lambda)$",
      names(coef_vec),
      ignore.case = TRUE
    )
  ][1]
  
  if(is.na(rho_name)){
    stop("Cannot find rho/lambda coefficient in SDM model.")
  }
  
  rho <- as.numeric(coef_vec[rho_name])
  
  valid_pairs <- tibble::tibble(
    x = x_vars,
    wx = wx_vars
  ) %>%
    dplyr::filter(
      x %in% names(coef_vec),
      wx %in% names(coef_vec)
    )
  
  if(nrow(valid_pairs) == 0){
    stop("No valid X-WX coefficient pairs found.")
  }
  
  g <- numeric(nrow(valid_pairs))
  
  J <- matrix(
    0,
    nrow = nrow(valid_pairs),
    ncol = length(coef_vec)
  )
  
  colnames(J) <- names(coef_vec)
  
  for(i in seq_len(nrow(valid_pairs))){
    
    x_i <- valid_pairs$x[i]
    wx_i <- valid_pairs$wx[i]
    
    beta_i <- as.numeric(coef_vec[x_i])
    theta_i <- as.numeric(coef_vec[wx_i])
    
    g[i] <- theta_i + rho * beta_i
    
    J[i, x_i] <- rho
    J[i, wx_i] <- 1
    J[i, rho_name] <- beta_i
  }
  
  V_g <- J %*% vc %*% t(J)
  
  stat <- as.numeric(
    t(g) %*% solve(V_g) %*% g
  )
  
  df <- nrow(valid_pairs)
  
  p <- stats::pchisq(
    stat,
    df = df,
    lower.tail = FALSE
  )
  
  tibble::tibble(
    test = "Wald: SDM -> SEM",
    null_hypothesis = "H0: theta + rho * beta = 0",
    statistic = stat,
    parameter = df,
    p_value = p,
    significance = sig_star(p),
    conclusion = dplyr::case_when(
      p < 0.05 ~ "Reject SEM reduction; SDM preferred over SEM",
      TRUE ~ "Do not reject SEM reduction; SEM acceptable"
    )
  )
}

# ============================================================
# LR test helper
# If logLik cannot be extracted from splm object, returns NA
# ============================================================

lr_test_models <- function(
    unrestricted_model,
    restricted_model,
    df_diff,
    test_name,
    null_hypothesis,
    conclusion_reject,
    conclusion_not_reject
){
  
  ll_unrestricted <- safe_logLik_value(
    unrestricted_model
  )
  
  ll_restricted <- safe_logLik_value(
    restricted_model
  )
  
  if(is.na(ll_unrestricted) || is.na(ll_restricted)){
    
    return(
      tibble::tibble(
        test = test_name,
        null_hypothesis = null_hypothesis,
        statistic = NA_real_,
        parameter = df_diff,
        p_value = NA_real_,
        significance = "",
        conclusion = "LR not computed: logLik not available for splm object"
      )
    )
  }
  
  stat <- 2 * (
    ll_unrestricted - ll_restricted
  )
  
  p <- stats::pchisq(
    stat,
    df = df_diff,
    lower.tail = FALSE
  )
  
  tibble::tibble(
    test = test_name,
    null_hypothesis = null_hypothesis,
    statistic = stat,
    parameter = df_diff,
    p_value = p,
    significance = sig_star(p),
    conclusion = dplyr::case_when(
      p < 0.05 ~ conclusion_reject,
      TRUE ~ conclusion_not_reject
    )
  )
}

# ============================================================
# read data
# ============================================================

df_wide <- readr::read_csv(
  DATA_PATH,
  show_col_types = FALSE
)

# ============================================================
# wide -> long
# ============================================================

df_long <- df_wide %>%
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
# conflict deaths variable
# ============================================================

df_long <- df_long %>%
  dplyr::mutate(
    ln_conflict_deaths = log1p(ConflictDeaths)
  )

# ============================================================
# read shapefile
# ============================================================

grid <- sf::st_read(
  SHP_PATH,
  quiet = TRUE
) %>%
  dplyr::mutate(
    gid = as.integer(gid)
  ) %>%
  dplyr::filter(
    gid %in% unique(df_long$gid)
  ) %>%
  dplyr::arrange(gid)

# ============================================================
# balanced panel
# ============================================================

n_months_full <- length(
  seq(
    START_DATE,
    END_DATE,
    by = "month"
  )
)

valid_gids <- df_long %>%
  dplyr::group_by(gid) %>%
  dplyr::summarise(
    n_time = dplyr::n_distinct(date),
    .groups = "drop"
  ) %>%
  dplyr::filter(
    n_time == n_months_full
  ) %>%
  dplyr::pull(gid)

df_base <- df_long %>%
  dplyr::filter(
    gid %in% valid_gids
  )

grid_base <- grid %>%
  dplyr::filter(
    gid %in% valid_gids
  ) %>%
  dplyr::arrange(gid)

# ============================================================
# COVID control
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
# create lags for ln_conflict_deaths
# ============================================================

df_base <- df_base %>%
  dplyr::mutate(
    time_id = as.integer(factor(date))
  ) %>%
  dplyr::arrange(gid, time_id) %>%
  dplyr::group_by(gid)

for(lag_i in 0:12){
  
  df_base <- df_base %>%
    dplyr::mutate(
      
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
# conflict-deaths windows
# ============================================================

df_base <- df_base %>%
  dplyr::mutate(
    
    conflict_short =
      rowMeans(
        dplyr::select(
          .,
          L0_ln_conflict_deaths,
          L1_ln_conflict_deaths,
          L2_ln_conflict_deaths,
          L3_ln_conflict_deaths
        ),
        na.rm = FALSE
      ),
    
    conflict_medium =
      rowMeans(
        dplyr::select(
          .,
          L4_ln_conflict_deaths,
          L5_ln_conflict_deaths,
          L6_ln_conflict_deaths,
          L7_ln_conflict_deaths
        ),
        na.rm = FALSE
      ),
    
    conflict_long =
      rowMeans(
        dplyr::select(
          .,
          L8_ln_conflict_deaths,
          L9_ln_conflict_deaths,
          L10_ln_conflict_deaths,
          L11_ln_conflict_deaths,
          L12_ln_conflict_deaths
        ),
        na.rm = FALSE
      )
  )

# ============================================================
# model dataframe
# ============================================================

x_vars <- c(
  "conflict_short",
  "conflict_medium",
  "conflict_long",
  "precip",
  "temp",
  "wind_speed",
  "covid_preco2"
)

df_model <- df_base %>%
  dplyr::select(
    gid,
    date,
    time_id,
    CO2,
    dplyr::all_of(x_vars)
  ) %>%
  tidyr::drop_na()

# ============================================================
# ensure balanced model sample
# ============================================================

n_time_model <- length(
  unique(df_model$date)
)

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

grid_model <- grid_base %>%
  dplyr::filter(
    gid %in% valid_gids_model
  ) %>%
  dplyr::arrange(gid)

# ============================================================
# spatial weights
# ============================================================

listw_model <- make_listw(
  grid = grid_model,
  w_type = W_TYPE,
  k = K_NEIGHBOR
)

W_mat <- spdep::listw2mat(
  listw_model
)

# ============================================================
# check order
# ============================================================

df_model <- df_model %>%
  dplyr::arrange(time_id, gid)

check_order <- df_model %>%
  dplyr::group_by(time_id) %>%
  dplyr::summarise(
    gid_order = paste(gid, collapse = "_"),
    .groups = "drop"
  )

if(length(unique(check_order$gid_order)) != 1){
  stop("gid order differs across time periods.")
}

# ============================================================
# add WX variables
# ============================================================

df_model <- add_wx_vars(
  df = df_model,
  W_mat = W_mat,
  x_vars = x_vars
)

wx_vars <- paste0(
  "W_",
  x_vars
)

# ============================================================
# pdata.frame
# ============================================================

pdata <- plm::pdata.frame(
  df_model,
  index = c("gid", "time_id")
)

# ============================================================
# formulas
# ============================================================

sar_formula <- stats::as.formula(
  paste(
    "CO2 ~",
    paste(
      x_vars,
      collapse = " + "
    )
  )
)

sdm_formula <- stats::as.formula(
  paste(
    "CO2 ~",
    paste(
      c(x_vars, wx_vars),
      collapse = " + "
    )
  )
)

sem_formula <- sar_formula

# ============================================================
# estimate SAR
# ============================================================

cat("\nEstimating SAR...\n")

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

# ============================================================
# estimate SEM
# ============================================================

cat("\nEstimating SEM...\n")

sem_model <- splm::spml(
  formula = sem_formula,
  data = pdata,
  listw = listw_model,
  model = "within",
  effect = "twoways",
  lag = FALSE,
  spatial.error = "b",
  zero.policy = TRUE
)

# ============================================================
# estimate SDM
# ============================================================

cat("\nEstimating SDM...\n")

sdm_model <- splm::spml(
  formula = sdm_formula,
  data = pdata,
  listw = listw_model,
  model = "within",
  effect = "twoways",
  lag = TRUE,
  spatial.error = "none",
  zero.policy = TRUE
)

# ============================================================
# Wald tests
# ============================================================

wald_sar <- wald_sdm_to_sar(
  sdm_model = sdm_model,
  wx_vars = wx_vars
)

wald_sem <- wald_sdm_to_sem(
  sdm_model = sdm_model,
  x_vars = x_vars,
  wx_vars = wx_vars
)

# ============================================================
# LR tests
# ============================================================

lr_sar <- lr_test_models(
  unrestricted_model = sdm_model,
  restricted_model = sar_model,
  df_diff = length(x_vars),
  test_name = "LR: SDM vs SAR",
  null_hypothesis = "H0: SDM can be reduced to SAR",
  conclusion_reject = "Reject SAR reduction; SDM preferred over SAR",
  conclusion_not_reject = "Do not reject SAR reduction; SAR acceptable"
)

lr_sem <- lr_test_models(
  unrestricted_model = sdm_model,
  restricted_model = sem_model,
  df_diff = length(x_vars),
  test_name = "LR: SDM vs SEM",
  null_hypothesis = "H0: SDM can be reduced to SEM",
  conclusion_reject = "Reject SEM reduction; SDM preferred over SEM",
  conclusion_not_reject = "Do not reject SEM reduction; SEM acceptable"
)

# ============================================================
# combine results
# ============================================================

wald_lr_results <- dplyr::bind_rows(
  wald_sar,
  wald_sem,
  lr_sar,
  lr_sem
) %>%
  dplyr::mutate(
    exposure = "ln_conflict_deaths",
    n_gid = length(unique(df_model$gid)),
    n_time = length(unique(df_model$time_id)),
    n_obs = nrow(df_model),
    w_type = W_TYPE,
    k_neighbor = ifelse(W_TYPE == "knn", K_NEIGHBOR, NA)
  )

print(wald_lr_results)

# ============================================================
# output
# ============================================================

readr::write_csv(
  wald_lr_results,
  file.path(
    OUT_DIR,
    "Wald_LR_tests.csv"
  )
)

saveRDS(
  sar_model,
  file.path(
    OUT_DIR,
    "diagnostic_SAR_model_deaths.rds"
  )
)

saveRDS(
  sem_model,
  file.path(
    OUT_DIR,
    "diagnostic_SEM_model_deaths.rds"
  )
)

saveRDS(
  sdm_model,
  file.path(
    OUT_DIR,
    "diagnostic_SDM_model_deaths.rds"
  )
)

cat("\n====================================================\n")
cat("DONE.\n")
cat("Wald and LR tests completed for ln_conflict_deaths.\n")
cat("\nOutput:\n")
cat(file.path(OUT_DIR, "Wald_LR_tests.csv"), "\n")
cat("====================================================\n")
