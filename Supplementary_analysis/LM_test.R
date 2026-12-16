# ============================================================
# PANEL LM TESTS FOR SPATIAL DEPENDENCE
# Exposure: ln_conflict_deaths
#
# Two-way FE panel model
#
# Tests:
# lml   = LM lag
# lme   = LM error
# rlml  = Robust LM lag
# rlme  = Robust LM error
#
# Also:
# Hausman test: FE vs RE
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
  "purrr"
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
OUT_DIR <- file.path(ROOT, "results", "LM")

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

make_listw <- function(
    grid,
    w_type = "knn",
    k = 5
){
  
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
    ln_conflict_deaths =
      log1p(ConflictDeaths)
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
    
    covid_preco2 =
      covid_dummy * pre_co2
  )

# ============================================================
# create lags for ln_conflict_deaths
# ============================================================

df_base <- df_base %>%
  dplyr::mutate(
    time_id =
      as.integer(factor(date))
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
# short / medium / long windows based on deaths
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

df_model <- df_base %>%
  dplyr::select(
    gid,
    date,
    time_id,
    CO2,
    conflict_short,
    conflict_medium,
    conflict_long,
    precip,
    temp,
    wind_speed,
    covid_preco2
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

# ============================================================
# pdata.frame
# ============================================================

pdata <- plm::pdata.frame(
  df_model,
  index = c("gid", "time_id")
)

# ============================================================
# non-spatial base model
# ============================================================

base_formula <- CO2 ~
  conflict_short +
  conflict_medium +
  conflict_long +
  precip +
  temp +
  wind_speed +
  covid_preco2

# ============================================================
# LM tests
# ============================================================

test_types <- c(
  "lml",
  "lme",
  "rlml",
  "rlme"
)

lm_results <- purrr::map_dfr(
  test_types,
  function(tt){
    
    cat("\nRunning:", tt, "\n")
    
    test_i <- splm::slmtest(
      formula = base_formula,
      data = pdata,
      listw = listw_model,
      test = tt,
      model = "within",
      effect = "twoways",
      zero.policy = TRUE
    )
    
    tibble::tibble(
      test = tt,
      statistic = as.numeric(test_i$statistic),
      parameter = as.numeric(test_i$parameter),
      p_value = as.numeric(test_i$p.value),
      method = test_i$method
    )
  }
)

# ============================================================
# LM interpretation
# ============================================================

lm_results <- lm_results %>%
  dplyr::mutate(
    
    exposure = "ln_conflict_deaths",
    
    significance =
      sig_star(p_value),
    
    interpretation =
      dplyr::case_when(
        
        test == "lml" &
          p_value < 0.05 ~
          "LM lag significant -> supports SAR",
        
        test == "lme" &
          p_value < 0.05 ~
          "LM error significant -> supports SEM",
        
        test == "rlml" &
          p_value < 0.05 ~
          "Robust LM lag significant -> SAR preferred",
        
        test == "rlme" &
          p_value < 0.05 ~
          "Robust LM error significant -> SEM preferred",
        
        TRUE ~
          "Not significant"
      ),
    
    n_gid = length(unique(df_model$gid)),
    n_time = length(unique(df_model$time_id)),
    n_obs = nrow(df_model),
    w_type = W_TYPE,
    k_neighbor = ifelse(W_TYPE == "knn", K_NEIGHBOR, NA)
  )

# ============================================================
# Hausman test: Fixed effects vs Random effects
# H0: Random effects is consistent
# H1: Fixed effects is preferred
# ============================================================

cat("\nRunning Hausman test: FE vs RE\n")

fe_model <- plm::plm(
  formula = base_formula,
  data = pdata,
  model = "within",
  effect = "twoways"
)

re_model <- plm::plm(
  formula = base_formula,
  data = pdata,
  model = "random",
  effect = "twoways"
)

hausman_test <- plm::phtest(
  fe_model,
  re_model
)

hausman_results <- tibble::tibble(
  test = "Hausman",
  statistic = as.numeric(hausman_test$statistic),
  parameter = as.numeric(hausman_test$parameter),
  p_value = as.numeric(hausman_test$p.value),
  method = hausman_test$method,
  exposure = "ln_conflict_deaths",
  significance = sig_star(p_value),
  interpretation = dplyr::case_when(
    p_value < 0.05 ~ "Fixed effects preferred",
    p_value < 0.1  ~ "Marginally supports fixed effects at 10%",
    TRUE ~ "Random effects not rejected"
  ),
  n_gid = length(unique(df_model$gid)),
  n_time = length(unique(df_model$time_id)),
  n_obs = nrow(df_model),
  w_type = W_TYPE,
  k_neighbor = ifelse(W_TYPE == "knn", K_NEIGHBOR, NA)
)

# ============================================================
# output
# ============================================================

print(lm_results)
print(hausman_results)

readr::write_csv(
  lm_results,
  file.path(
    OUT_DIR,
    "LM_tests_results_deaths.csv"
  )
)

readr::write_csv(
  hausman_results,
  file.path(
    OUT_DIR,
    "Hausman_test_results_deaths.csv"
  )
)

diagnostic_results <- dplyr::bind_rows(
  lm_results,
  hausman_results
)

readr::write_csv(
  diagnostic_results,
  file.path(
    OUT_DIR,
    "LM_Hausman_tests_results_deaths.csv"
  )
)

cat("\n====================================================\n")
cat("DONE.\n")
cat("LM and Hausman tests completed for ln_conflict_deaths.\n")
cat("\nOutputs:\n")
cat("LM_tests_results_deaths.csv\n")
cat("Hausman_test_results_deaths.csv\n")
cat("LM_Hausman_tests_results_deaths.csv\n")
cat("\nOutput directory:\n")
cat(OUT_DIR, "\n")
cat("====================================================\n")
