# Table S11: TWFE coefficients. Table S12: WCR11 test inversion, UCDP fatalities.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- if (length(script)) dirname(dirname(normalizePath(script))) else getwd()
results <- file.path(root, "results", "TWFE")
dir.create(results, showWarnings = FALSE, recursive = TRUE)
save_csv <- function(x, name) write.csv(x, file.path(results, name), row.names = FALSE, na = "")

# v1 supplies all predictors and the complete response. v2 supplies the
# observation mask and the unfilled response, never a replacement calendar.
v1 <- read.csv(file.path(root, "merged_conflict_era5_env_frp_201908_202311.csv"),
               check.names = FALSE, fileEncoding = "UTF-8-BOM")
v2 <- read.csv(file.path(root, "Supplementary_analysis", "data",
                         "merged_conflict_era5_env_frp_201908_202311_v2.csv"),
               check.names = FALSE, fileEncoding = "UTF-8-BOM")
if (!"CO2_11" %in% names(v2)) v2$CO2_11 <- NA_real_
gids <- sort(unique(v1$gid))
dates <- seq(as.Date("2019-08-01"), as.Date("2023-11-01"), by = "month")
stopifnot(length(gids) == 224L, length(dates) == 52L)
panel <- expand.grid(gid = gids, date = dates)
panel$year_month <- as.integer(format(panel$date, "%Y%m"))
calendar_keys <- paste(panel$gid, panel$year_month %/% 100L)

read_months <- function(wide, variable) {
  keys <- paste(wide$gid, wide$Year)
  fields <- paste0(variable, "_", 1:12)
  stopifnot(!anyDuplicated(keys), !anyDuplicated(names(wide)), all(fields %in% names(wide)),
            setequal(keys, calendar_keys))
  idx <- cbind(match(calendar_keys, keys), panel$year_month %% 100L)
  values <- as.matrix(wide[fields])[idx]
  stopifnot(is.numeric(values), !any(is.infinite(values)))
  values
}

weather <- c("precip", "temp", "wind_speed")
for (v in c("CO2", "ConflictDeaths", weather)) {
  panel[[v]] <- read_months(v1, v)
  stopifnot(all(is.finite(panel[[v]])))
}
panel$XCO2_observed <- read_months(v2, "CO2")
stopifnot(sum(!is.na(panel$XCO2_observed)) == 4789L, all(panel$ConflictDeaths >= 0))

# Each column is one calendar month; take means of log1p, not logs of means.
windows <- list(short_L0_L3 = 0:3, medium_L4_L7 = 4:7, long_L8_L12 = 8:12)
stopifnot(identical(unname(unlist(windows)), 0:12))
terms_x <- paste0("conflict_", c("short", "medium", "long"), "_ln_conflict_deaths")
regressors <- c(terms_x, weather)
exposure <- matrix(log1p(panel$ConflictDeaths), nrow = length(gids))
active <- 13:length(dates)
d0 <- panel[panel$date %in% dates[active], ]
for (j in seq_along(windows)) {
  d0[[terms_x[j]]] <- as.vector(vapply(active, function(t)
    rowMeans(exposure[, t - windows[[j]], drop = FALSE]), numeric(length(gids))))
}
keep <- !is.na(d0$XCO2_observed)
stopifnot(nrow(d0) == 8960L, sum(keep) == 3595L,
          !anyDuplicated(d0[c("gid", "year_month")]),
          length(unique(d0$gid[keep])) == 224L, length(unique(d0$year_month[keep])) == 35L)
save_csv(d0, "model_panel.csv")
if (!requireNamespace("fwildclusterboot", quietly = TRUE))
  stop("Install fwildclusterboot and its dependencies first (see README).")
ssc <- fixest::ssc(adj = TRUE, fixef.K = "nested", cluster.adj = TRUE,
                   cluster.df = "min", t.df = "min", fixef.force_exact = TRUE)
fml <- as.formula(paste("Y ~", paste(regressors, collapse = " + "), "| gid + year_month"))
groups <- c("A", "B", "C")
B <- 9999L
rows <- list()
# Keep d and fml in scope: boottest reconstructs the model frame from the call.
for (i in seq_along(groups)) {
  g <- groups[i]
  d <- if (g == "A") d0 else d0[keep, ]
  d$Y <- if (g == "C") d$XCO2_observed else d$CO2
  stopifnot(all(is.finite(d$Y)))
  f <- fixest::feols(fml, data = d, vcov = ~gid, ssc = ssc, fixef.rm = "none",
                     fixef.tol = 1e-10, fixef.iter = 20000, demeaned = TRUE,
                     data.save = FALSE, nthreads = 2)
  stopifnot(nobs(f) == nrow(d), identical(names(coef(f)), regressors))
  for (j in seq_along(terms_x)) {
    # Historical seed series starts after nine tests of the count exposure.
    seed <- 9123L + ((i - 1L) * 3L + j) * 1000L
    set.seed(seed)
    dqrng::dqset.seed(seed)
    message("TWFE ", g, " / ", names(windows)[j], " / seed ", seed)
    ans <- fwildclusterboot::boottest(f, param = terms_x[j], B = B,
      clustid = "gid", bootcluster = "gid", fe = "gid", r = 0,
      type = "rademacher", impose_null = TRUE, bootstrap_type = "fnw11",
      p_val_type = "two-tailed", conf_int = TRUE, sign_level = .05,
      engine = "R", nthreads = 2L, sampling = "dqrng", tol = 1e-6, maxiter = 100L,
      ssc = fwildclusterboot::boot_ssc(adj = TRUE, fixef.K = "none",
                                     cluster.adj = TRUE, cluster.df = "conventional"))
    tboot <- as.numeric(ans$t_boot)
    ci <- as.numeric(ans$conf_int)
    stopifnot(ans$N == nrow(d), ans$boot_iter == B, length(tboot) == B, all(is.finite(tboot)),
              length(ci) == 2L, all(is.finite(ci)), ci[1] < ci[2],
              abs(mean(abs(tboot) > abs(ans$t_stat)) - ans$p_val) <= 1/B + 1e-12,
              abs(ans$point_estimate - coef(f)[j]) < 1e-10)
    rows[[length(rows) + 1L]] <- data.frame(
      experiment = g, window = names(windows)[j], estimate = unname(coef(f)[j]),
      ci_low = ci[1], ci_high = ci[2], bootstrap_p = ans$p_val,
      B_finite = length(tboot), seed_R_and_dqrng = seed,
      n_obs = nrow(d), n_gid = length(unique(d$gid)), n_month = length(unique(d$year_month)),
      gid_cluster_se = unname(sqrt(diag(vcov(f)))[j]))
  }
}
s12 <- do.call(rbind, rows)
s11 <- data.frame(experiment = groups)
for (w in names(windows)) {
  z <- s12[s12$window == w, ]
  s11[[w]] <- sprintf("%.4f%s", z$estimate, ifelse(z$bootstrap_p < .05, "*", ""))
}
save_csv(s11, "Table_S11.csv")
save_csv(s12, "Table_S12.csv")
stopifnot(nrow(s12) == 9L, all(s12$B_finite == B))
print(s11)
message("Tables S11 and S12 saved to ", results)
