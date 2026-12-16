# ============================================================
# CausalImpact：有冲突区 XCO2 的反事实分析
# + 基于“首次冲突月份”的事件时间分析
# + 同一批完整 0–12 个月随访网格的小提琴图
#
# 区域级 CausalImpact（保持原设计）：
#   处理组：2022-03 至 2023-11 累计 ConflictCount > 0 的网格
#   对照组：2022-03 至 2023-11 累计 ConflictCount == 0 的网格
#   point.effect = 有冲突区实际 XCO2 - 模型反事实预测 XCO2
#
# 网格级小提琴图（本脚本的关键修改）：
#   1. 对每个冲突网格识别首次冲突月份 T_i；
#   2. event_time = 当前月份 - T_i；
#   3. Short  = event_time 0–3；
#      Medium = event_time 4–7；
#      Long   = event_time 8–12；
#   4. 只保留 event_time 0–12 的 XCO2 差值均完整的网格；
#   5. 每个 gid 在每个窗口内先求平均，因此每个 gid 每个窗口只贡献一个值；
#   6. 三个小提琴使用完全相同的一批 gid。
#
# 网格级差值：
#   xco2_difference_ppm =
#     实际 XCO2 -
#     （该网格战前同月基线 + 无冲突组当月平均季节调整异常）
#
# 注意：
#   代码不根据结果正负选择样本或窗口。
#   “短期为正”是待检验假设，而不是筛选条件。
#
# Figure 2 本次修改：
#   1. 只在 Panel B 下显示清晰的“年-月”刻度；
#   2. Panel A、B、C 的子图标题统一约为 20 pt；
#   3. Panel A、B、C 的坐标轴标题统一约为 20 pt；
#   4. Panel A、B、C 的坐标轴刻度统一约为 16 pt；
#   5. 图例、战争标注及 Panel C 内部文字按约 4/3 等比例放大；
#   6. Panel C 的短期、中期、长期小提琴横向分散；
#   7. Panel C 图例靠近长期组上方偏右，并采用紧凑间距；
#   8. 三联图高度比例为 1.00 : 1.00 : 1.35；
#   9. 输出尺寸保持 13.5 × 12.8 英寸。
# ============================================================

# ----------------------------
# 0. 安装并加载所需包
# ----------------------------
cran_pkgs <- c(
  "readr",
  "dplyr",
  "tidyr",
  "lubridate",
  "zoo",
  "CausalImpact",
  "ggplot2"
)

new_cran_pkgs <- setdiff(
  cran_pkgs,
  rownames(installed.packages())
)

if (length(new_cran_pkgs) > 0) {
  install.packages(
    new_cran_pkgs,
    repos = "https://cloud.r-project.org",
    dependencies = TRUE
  )
}

# 第 19 节的 wild cluster bootstrap-t 使用 base R 专用实现，
# 不需要 fwildclusterboot、dqrng 或 Rtools。
required_pkgs <- cran_pkgs
invisible(lapply(required_pkgs, library, character.only = TRUE))

# ----------------------------
# 1. 文件路径与输出目录
# ----------------------------
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
ROOT <- if (length(script)) dirname(normalizePath(script)) else getwd()
DATA_PATH <- file.path(ROOT, "merged_conflict_era5_env_frp_201908_202311.csv")
OUT_DIR <- file.path(ROOT, "results", "Figure2")

if (!file.exists(DATA_PATH)) {
  stop("找不到数据文件，请检查 DATA_PATH：", DATA_PATH)
}

if (!dir.exists(OUT_DIR)) {
  dir.create(OUT_DIR, recursive = TRUE)
}

# ----------------------------
# 2. 时间范围设定
# ----------------------------
START_DATE <- lubridate::ymd("2019-09-01")
END_DATE   <- lubridate::ymd("2023-11-01")

# 用于判断网格在全面战争期间是否发生过冲突
EXPOSURE_START <- lubridate::ymd("2022-03-01")
EXPOSURE_END   <- lubridate::ymd("2023-11-01")

# CausalImpact 战前训练期
PRE_START <- lubridate::ymd("2019-09-01")
PRE_END   <- lubridate::ymd("2022-01-01")

# 2022-02-24 全面战争爆发。
# 月度数据保留 2022-02 以维持连续时间序列；
# 实质解释及窗口分析从 2022-03 开始。
POST_START <- lubridate::ymd("2022-02-01")
POST_END   <- lubridate::ymd("2023-11-01")

# 用于完整战争阶段、窗口统计和小提琴图
FULL_POST_START <- lubridate::ymd("2022-03-01")

# MCMC 抽样次数
NITER <- 5000

# ----------------------------
# 3. 读取原始宽表
# ----------------------------
raw <- readr::read_csv(
  DATA_PATH,
  show_col_types = FALSE,
  name_repair = "minimal"
)

if (!all(c("gid", "Year") %in% names(raw))) {
  stop("数据必须包含 gid 和 Year 两列。")
}

required_month_cols <- c(
  paste0("CO2_", 1:12),
  paste0("ConflictCount_", 1:12)
)

missing_cols <- setdiff(required_month_cols, names(raw))

if (length(missing_cols) > 0) {
  stop(
    "以下关键列缺失：",
    paste(missing_cols, collapse = ", ")
  )
}

# ----------------------------
# 4. 宽表转为 gid × 月份长表
# ----------------------------
panel <- raw %>%
  dplyr::select(
    gid,
    Year,
    dplyr::all_of(required_month_cols)
  ) %>%
  tidyr::pivot_longer(
    cols = -c(gid, Year),
    names_to = c(".value", "month"),
    names_pattern = "^(CO2|ConflictCount)_([1-9]|1[0-2])$"
  ) %>%
  dplyr::mutate(
    gid = as.character(gid),
    Year = as.integer(Year),
    month = as.integer(month),
    date = lubridate::make_date(Year, month, 1),
    xco2 = as.numeric(CO2),
    ConflictCount = as.numeric(ConflictCount)
  ) %>%
  dplyr::select(
    gid,
    date,
    xco2,
    ConflictCount
  ) %>%
  dplyr::filter(
    date >= START_DATE,
    date <= END_DATE
  ) %>%
  dplyr::arrange(gid, date)

if (nrow(panel) != nrow(dplyr::distinct(panel, gid, date))) {
  stop("gid × date 存在重复记录，请检查原始数据。")
}

# ----------------------------
# 4A. 补齐每个 gid 的月度序列
#
# 本版本的小提琴图不再使用滚动的 ConflictShort /
# ConflictMedium / ConflictLong 变量，而是使用相对于每个
# gid 首次冲突月份的 event_time。
# ----------------------------
all_dates <- seq(START_DATE, END_DATE, by = "month")

panel <- panel %>%
  dplyr::group_by(gid) %>%
  tidyr::complete(date = all_dates) %>%
  dplyr::arrange(date, .by_group = TRUE) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(gid, date)

# 保存完整 gid × 月份面板
readr::write_csv(
  panel,
  file.path(OUT_DIR, "01_panel_long_gid_month.csv")
)

# ----------------------------
# 5. 按战争期是否发生过冲突定义网格组别
#
# conflict：
#   EXPOSURE_START 至 EXPOSURE_END 累计 ConflictCount > 0
#
# no_conflict：
#   EXPOSURE_START 至 EXPOSURE_END 累计 ConflictCount == 0
# ----------------------------
expected_exposure_months <- length(
  seq(EXPOSURE_START, EXPOSURE_END, by = "month")
)

grid_exposure <- panel %>%
  dplyr::filter(
    date >= EXPOSURE_START,
    date <= EXPOSURE_END
  ) %>%
  dplyr::group_by(gid) %>%
  dplyr::summarise(
    total_conflict = sum(ConflictCount, na.rm = FALSE),
    valid_conflict_months = sum(!is.na(ConflictCount)),
    .groups = "drop"
  ) %>%
  dplyr::filter(
    valid_conflict_months == expected_exposure_months,
    !is.na(total_conflict)
  ) %>%
  dplyr::mutate(
    exposure_group = dplyr::case_when(
      total_conflict == 0 ~ "no_conflict",
      total_conflict > 0 ~ "conflict",
      TRUE ~ NA_character_
    )
  )

if (nrow(grid_exposure) == 0) {
  stop("没有网格具有完整战争期 ConflictCount 数据。")
}

group_sizes <- grid_exposure %>%
  dplyr::count(exposure_group, name = "n_grids")

print(group_sizes)

if (!all(c("conflict", "no_conflict") %in% group_sizes$exposure_group)) {
  stop(
    "无法形成“有冲突”和“无冲突”两组。",
    "请检查 ConflictCount 数据及 EXPOSURE_START / EXPOSURE_END 的设定。"
  )
}

readr::write_csv(
  grid_exposure,
  file.path(OUT_DIR, "02_grid_conflict_vs_no_conflict_groups.csv")
)

# ----------------------------
# 6. 构建“有冲突 / 无冲突”网格的月度平均 XCO2
# ----------------------------
region_monthly <- panel %>%
  dplyr::inner_join(
    grid_exposure %>%
      dplyr::select(gid, exposure_group),
    by = "gid"
  ) %>%
  dplyr::filter(
    exposure_group %in% c("conflict", "no_conflict")
  ) %>%
  dplyr::group_by(date, exposure_group) %>%
  dplyr::summarise(
    xco2 = if (all(is.na(xco2))) NA_real_ else mean(xco2, na.rm = TRUE),
    n_valid_grids = sum(!is.na(xco2)),
    .groups = "drop"
  )

all_months <- data.frame(
  date = seq(START_DATE, END_DATE, by = "month")
)

ci_df <- region_monthly %>%
  tidyr::pivot_wider(
    names_from = exposure_group,
    values_from = c(xco2, n_valid_grids),
    names_glue = "{.value}_{exposure_group}"
  ) %>%
  dplyr::right_join(
    all_months,
    by = "date"
  ) %>%
  dplyr::arrange(date)

required_ci_cols <- c(
  "xco2_conflict",
  "xco2_no_conflict",
  "n_valid_grids_conflict",
  "n_valid_grids_no_conflict"
)

missing_ci_cols <- setdiff(required_ci_cols, names(ci_df))

if (length(missing_ci_cols) > 0) {
  stop(
    "无法构建“有冲突 / 无冲突”月度序列，缺少：",
    paste(missing_ci_cols, collapse = ", ")
  )
}

missing_xco2_months <- ci_df %>%
  dplyr::filter(
    is.na(xco2_conflict) | is.na(xco2_no_conflict)
  ) %>%
  dplyr::pull(date)

if (length(missing_xco2_months) > 0) {
  stop(
    "以下月份的有冲突或无冲突组 XCO2 缺失：",
    paste(missing_xco2_months, collapse = ", ")
  )
}

# CausalImpact 的第一列必须为处理组结果变量
ci_input <- ci_df %>%
  dplyr::transmute(
    date = date,
    xco2_treated_conflict = xco2_conflict,
    xco2_control_no_conflict = xco2_no_conflict,
    n_grids_conflict = n_valid_grids_conflict,
    n_grids_no_conflict = n_valid_grids_no_conflict
  )

readr::write_csv(
  ci_input,
  file.path(
    OUT_DIR,
    "03_causalimpact_input_conflict_vs_no_conflict.csv"
  )
)

print(ci_input)

# ----------------------------
# 7. 转为 zoo 时间序列
#
# 第一列：有冲突区 XCO2（处理组）
# 第二列：无冲突区 XCO2（反事实预测控制序列）
# ----------------------------
ci_zoo <- zoo::zoo(
  x = as.matrix(
    ci_input[, c(
      "xco2_treated_conflict",
      "xco2_control_no_conflict"
    )]
  ),
  order.by = ci_input$date
)

pre_period <- as.Date(c(PRE_START, PRE_END))
post_period <- as.Date(c(POST_START, POST_END))

# ----------------------------
# 8. 运行 CausalImpact
#
# nseasons = 12 表示月度季节性
# ----------------------------
set.seed(2026)

impact <- CausalImpact::CausalImpact(
  data = ci_zoo,
  pre.period = pre_period,
  post.period = post_period,
  model.args = list(
    nseasons = 12,
    season.duration = 1,
    niter = NITER
  )
)

# ----------------------------
# 9. 输出文字摘要
# ----------------------------
print(summary(impact))
print(summary(impact, "report"))

capture.output(
  summary(impact),
  file = file.path(
    OUT_DIR,
    "04_causalimpact_summary_conflict_vs_no_conflict.txt"
  )
)

capture.output(
  summary(impact, "report"),
  file = file.path(
    OUT_DIR,
    "05_causalimpact_report_conflict_vs_no_conflict.txt"
  )
)

# ----------------------------
# 10. 导出逐月反事实与净效应
#
# point.effect = response - point.pred
#              = 有冲突区实际 XCO2 - 区域级反事实预测 XCO2
# ----------------------------
impact_series_zoo <- impact$series

impact_series <- data.frame(
  date = as.Date(zoo::index(impact_series_zoo)),
  zoo::coredata(impact_series_zoo),
  check.names = FALSE
)

required_effect_cols <- c(
  "response",
  "point.pred",
  "point.pred.lower",
  "point.pred.upper",
  "point.effect",
  "point.effect.lower",
  "point.effect.upper"
)

missing_effect_cols <- setdiff(
  required_effect_cols,
  names(impact_series)
)

if (length(missing_effect_cols) > 0) {
  stop(
    "CausalImpact 输出缺少预期字段：",
    paste(missing_effect_cols, collapse = ", ")
  )
}

impact_series <- impact_series %>%
  dplyr::mutate(
    net_xco2_effect_ppm = point.effect,
    net_xco2_effect_lower_ppm = point.effect.lower,
    net_xco2_effect_upper_ppm = point.effect.upper,
    net_xco2_effect_pct = 100 * point.effect / point.pred,
    ci_excludes_zero = (
      point.effect.lower > 0 |
        point.effect.upper < 0
    )
  )

readr::write_csv(
  impact_series,
  file.path(
    OUT_DIR,
    "06_causalimpact_monthly_effects_conflict_vs_no_conflict.csv"
  )
)

# 仅输出完整战争月份：2022-03 至 2023-11
impact_full_post <- impact_series %>%
  dplyr::filter(
    date >= FULL_POST_START,
    date <= POST_END
  )

readr::write_csv(
  impact_full_post,
  file.path(
    OUT_DIR,
    "07_causalimpact_effects_from_202203_conflict_vs_no_conflict.csv"
  )
)

# ----------------------------
# 11. 输出完整战争阶段的描述统计
#
# 注意：
# 逐月可信区间不能简单平均为总体可信区间。
# ----------------------------
post_description <- impact_full_post %>%
  dplyr::summarise(
    months = dplyr::n(),
    observed_xco2_mean = mean(response, na.rm = TRUE),
    counterfactual_xco2_mean = mean(point.pred, na.rm = TRUE),
    mean_net_effect_ppm = mean(point.effect, na.rm = TRUE),
    median_net_effect_ppm = stats::median(point.effect, na.rm = TRUE),
    positive_effect_months = sum(point.effect > 0, na.rm = TRUE),
    negative_effect_months = sum(point.effect < 0, na.rm = TRUE),
    months_ci_excluding_zero = sum(ci_excludes_zero, na.rm = TRUE)
  )

print(post_description)

readr::write_csv(
  post_description,
  file.path(
    OUT_DIR,
    "08_full_post_effect_description_conflict_vs_no_conflict.csv"
  )
)

# ----------------------------
# 12. 保存 CausalImpact 默认图
# ----------------------------
grDevices::png(
  filename = file.path(
    OUT_DIR,
    "09_causalimpact_plot_conflict_vs_no_conflict.png"
  ),
  width = 2600,
  height = 1900,
  res = 200
)

plot(impact)

grDevices::dev.off()

# 同时显示在 RStudio 绘图窗口
plot(impact)

# ----------------------------
# 13. 保存“区域级净效应”单独图
# ----------------------------
grDevices::png(
  filename = file.path(
    OUT_DIR,
    "10_monthly_net_xco2_effect_conflict_vs_no_conflict.png"
  ),
  width = 2400,
  height = 1300,
  res = 200
)

graphics::plot(
  impact_full_post$date,
  impact_full_post$net_xco2_effect_ppm,
  type = "n",
  xlab = "Date",
  ylab = "Net XCO2 effect (ppm)",
  main = "Conflict-area XCO2: observed minus counterfactual"
)

graphics::abline(h = 0, lty = 2)

graphics::polygon(
  x = c(
    impact_full_post$date,
    rev(impact_full_post$date)
  ),
  y = c(
    impact_full_post$net_xco2_effect_lower_ppm,
    rev(impact_full_post$net_xco2_effect_upper_ppm)
  ),
  border = NA
)

graphics::lines(
  impact_full_post$date,
  impact_full_post$net_xco2_effect_ppm,
  lwd = 2
)

grDevices::dev.off()

# ----------------------------
# 14. 为网格级小提琴图构建反事实和差值
#
# 反事实构建逻辑：
# 1. 对每个 gid 的每一个日历月，计算战前平均 XCO2 基线；
# 2. 计算当月无冲突网格相对于其自身基线的平均异常值；
# 3. 将该无冲突组平均异常值加入冲突网格的战前同月基线；
# 4. 网格级差值 = 冲突网格实际 XCO2 - 上述反事实。
#
# 这样既保留每个网格的本地季节性，又使用无冲突组来控制
# 同期共同的气象、季节及区域背景变化。
# ----------------------------

# 14.1 每个 gid 在战前的“同月基线”
grid_month_baseline <- panel %>%
  dplyr::filter(
    date >= PRE_START,
    date <= PRE_END
  ) %>%
  dplyr::mutate(
    calendar_month = lubridate::month(date)
  ) %>%
  dplyr::group_by(gid, calendar_month) %>%
  dplyr::summarise(
    prewar_xco2_month_mean = if (all(is.na(xco2))) {
      NA_real_
    } else {
      mean(xco2, na.rm = TRUE)
    },
    n_prewar_months = sum(!is.na(xco2)),
    .groups = "drop"
  )

# 14.2 合并静态冲突组别与战前基线
window_panel <- panel %>%
  dplyr::inner_join(
    grid_exposure %>%
      dplyr::select(gid, exposure_group),
    by = "gid"
  ) %>%
  dplyr::mutate(
    calendar_month = lubridate::month(date)
  ) %>%
  dplyr::left_join(
    grid_month_baseline,
    by = c("gid", "calendar_month")
  )

# 14.3 无冲突组每个月的平均季节调整异常值
control_monthly_anomaly <- window_panel %>%
  dplyr::filter(
    exposure_group == "no_conflict",
    date >= FULL_POST_START,
    date <= POST_END,
    !is.na(xco2),
    !is.na(prewar_xco2_month_mean)
  ) %>%
  dplyr::mutate(
    xco2_anomaly = xco2 - prewar_xco2_month_mean
  ) %>%
  dplyr::group_by(date) %>%
  dplyr::summarise(
    control_mean_anomaly = mean(xco2_anomaly, na.rm = TRUE),
    n_control_grids = dplyr::n(),
    .groups = "drop"
  )

if (nrow(control_monthly_anomaly) == 0) {
  stop("无法构建无冲突组的月度季节调整异常值。")
}

# 14.4 冲突网格的实际值、反事实值及差值
window_effects <- window_panel %>%
  dplyr::left_join(
    control_monthly_anomaly,
    by = "date"
  ) %>%
  dplyr::mutate(
    counterfactual_xco2 = prewar_xco2_month_mean + control_mean_anomaly,
    xco2_difference_ppm = xco2 - counterfactual_xco2
  ) %>%
  dplyr::filter(
    exposure_group == "conflict",
    date >= FULL_POST_START,
    date <= POST_END,
    !is.na(xco2_difference_ppm)
  )

if (nrow(window_effects) == 0) {
  stop("没有可用于网格级差值计算的冲突网格 × 月份观测。")
}

# ----------------------------
# 15. 基于首次冲突月份构建互斥事件时间窗口
#
# 研究问题：
#   每个网格首次实际发生冲突后，
#   0–3 / 4–7 / 8–12 个月的 XCO2 是否变化？
#
# 关键限制：
#   三个窗口必须使用同一批 gid。
#   因此只保留 event_time 0–12 的 XCO2 差值均完整的网格。
# ----------------------------

EVENT_SHORT_MIN  <- 0L
EVENT_SHORT_MAX  <- 3L
EVENT_MEDIUM_MIN <- 4L
EVENT_MEDIUM_MAX <- 7L
EVENT_LONG_MIN   <- 8L
EVENT_LONG_MAX   <- 12L

EXPECTED_SHORT_MONTHS  <- 4L
EXPECTED_MEDIUM_MONTHS <- 4L
EXPECTED_LONG_MONTHS   <- 5L
EXPECTED_EVENT_MONTHS  <- 13L

# 数据截至 POST_END。要完整观察 event_time 0–12，
# 首次冲突日期最晚必须为 POST_END 往前 12 个月。
LATEST_COMPLETE_ONSET <- POST_END %m-% lubridate::period(months = 12)

# 15.1 每个网格在战争观察期内的首次冲突月份
first_conflict_by_grid <- panel %>%
  dplyr::filter(
    date >= EXPOSURE_START,
    date <= EXPOSURE_END
  ) %>%
  dplyr::group_by(gid) %>%
  dplyr::summarise(
    total_conflict = if (all(is.na(ConflictCount))) {
      NA_real_
    } else {
      sum(ConflictCount, na.rm = TRUE)
    },
    
    first_conflict_date = if (
      any(ConflictCount > 0, na.rm = TRUE)
    ) {
      min(
        date[ConflictCount > 0],
        na.rm = TRUE
      )
    } else {
      as.Date(NA)
    },
    
    conflict_months = sum(
      ConflictCount > 0,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

readr::write_csv(
  first_conflict_by_grid,
  file.path(
    OUT_DIR,
    "12_first_conflict_date_by_grid.csv"
  )
)

# 15.2 将网格级反事实差值转换为相对于首次冲突的事件时间
event_panel_all <- window_effects %>%
  dplyr::left_join(
    first_conflict_by_grid %>%
      dplyr::select(
        gid,
        first_conflict_date,
        total_conflict,
        conflict_months
      ),
    by = "gid"
  ) %>%
  dplyr::mutate(
    event_time = dplyr::if_else(
      !is.na(first_conflict_date),
      12L * (
        lubridate::year(date) -
          lubridate::year(first_conflict_date)
      ) +
        (
          lubridate::month(date) -
            lubridate::month(first_conflict_date)
        ),
      NA_integer_
    )
  )

# 15.3 检查每个网格是否具有完整 event_time 0–12
followup_status <- event_panel_all %>%
  dplyr::filter(
    !is.na(first_conflict_date),
    event_time >= EVENT_SHORT_MIN,
    event_time <= EVENT_LONG_MAX,
    is.finite(xco2_difference_ppm)
  ) %>%
  dplyr::group_by(
    gid,
    first_conflict_date
  ) %>%
  dplyr::summarise(
    n_valid_event_months = dplyr::n_distinct(event_time),
    min_event_time = min(event_time),
    max_event_time = max(event_time),
    
    all_event_months_present = all(
      (EVENT_SHORT_MIN:EVENT_LONG_MAX) %in%
        unique(event_time)
    ),
    
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    onset_date_eligible =
      first_conflict_date <= LATEST_COMPLETE_ONSET,
    
    complete_followup =
      onset_date_eligible &
      n_valid_event_months == EXPECTED_EVENT_MONTHS &
      min_event_time == EVENT_SHORT_MIN &
      max_event_time == EVENT_LONG_MAX &
      all_event_months_present
  )

# 将没有任何有效 post-period 差值的冲突网格也纳入状态表，
# 便于核查哪些网格被排除。
followup_status_all <- first_conflict_by_grid %>%
  dplyr::filter(
    !is.na(first_conflict_date)
  ) %>%
  dplyr::select(
    gid,
    first_conflict_date,
    total_conflict,
    conflict_months
  ) %>%
  dplyr::left_join(
    followup_status,
    by = c(
      "gid",
      "first_conflict_date"
    )
  ) %>%
  dplyr::mutate(
    n_valid_event_months =
      tidyr::replace_na(
        n_valid_event_months,
        0L
      ),
    
    onset_date_eligible =
      first_conflict_date <= LATEST_COMPLETE_ONSET,
    
    complete_followup =
      tidyr::replace_na(
        complete_followup,
        FALSE
      ),
    
    exclusion_reason = dplyr::case_when(
      complete_followup ~ "included",
      !onset_date_eligible ~
        "first conflict too late for complete 0-12 month follow-up",
      n_valid_event_months < EXPECTED_EVENT_MONTHS ~
        "missing one or more valid XCO2 event months",
      TRUE ~ "other incomplete follow-up"
    )
  )

readr::write_csv(
  followup_status_all,
  file.path(
    OUT_DIR,
    "13_complete_followup_status_by_grid.csv"
  )
)

complete_followup_gids <- followup_status_all %>%
  dplyr::filter(
    complete_followup
  ) %>%
  dplyr::select(
    gid,
    first_conflict_date,
    total_conflict,
    conflict_months
  )

if (nrow(complete_followup_gids) == 0L) {
  stop(
    "没有网格同时具有首次冲突后 event_time 0–12 的完整 XCO2 差值。",
    "请检查数据缺失、首次冲突日期及 POST_END。"
  )
}

cat(
  "\n完整 0–12 个月随访网格数：",
  nrow(complete_followup_gids),
  "\n",
  sep = ""
)

cat(
  "允许纳入的最晚首次冲突月份：",
  format(LATEST_COMPLETE_ONSET, "%Y-%m"),
  "\n",
  sep = ""
)

# 15.4 仅保留同一批完整随访网格，并划分互斥事件窗口
event_month_df <- event_panel_all %>%
  dplyr::semi_join(
    complete_followup_gids,
    by = c(
      "gid",
      "first_conflict_date"
    )
  ) %>%
  dplyr::filter(
    event_time >= EVENT_SHORT_MIN,
    event_time <= EVENT_LONG_MAX,
    is.finite(xco2_difference_ppm)
  ) %>%
  dplyr::mutate(
    exposure_window = dplyr::case_when(
      event_time >= EVENT_SHORT_MIN &
        event_time <= EVENT_SHORT_MAX ~
        "Short-term (0–3 months)",
      
      event_time >= EVENT_MEDIUM_MIN &
        event_time <= EVENT_MEDIUM_MAX ~
        "Medium-term (4–7 months)",
      
      event_time >= EVENT_LONG_MIN &
        event_time <= EVENT_LONG_MAX ~
        "Long-term (8–12 months)",
      
      TRUE ~ NA_character_
    ),
    
    exposure_window = factor(
      exposure_window,
      levels = c(
        "Short-term (0–3 months)",
        "Medium-term (4–7 months)",
        "Long-term (8–12 months)"
      )
    )
  ) %>%
  dplyr::filter(
    !is.na(exposure_window)
  )

# 15.5 严格检查每个 gid 在三个窗口中的月份数
gid_window_month_check <- event_month_df %>%
  dplyr::count(
    gid,
    exposure_window,
    name = "n_months"
  ) %>%
  tidyr::pivot_wider(
    names_from = exposure_window,
    values_from = n_months,
    values_fill = 0
  )

short_col  <- "Short-term (0–3 months)"
medium_col <- "Medium-term (4–7 months)"
long_col   <- "Long-term (8–12 months)"

invalid_complete_gids <- gid_window_month_check %>%
  dplyr::filter(
    .data[[short_col]] != EXPECTED_SHORT_MONTHS |
      .data[[medium_col]] != EXPECTED_MEDIUM_MONTHS |
      .data[[long_col]] != EXPECTED_LONG_MONTHS
  )

if (nrow(invalid_complete_gids) > 0L) {
  stop(
    "完整随访检查失败：部分 gid 未分别贡献 4、4、5 个月。",
    "请查看 event_month_df 和 followup_status_all。"
  )
}

# 15.6 每个 gid 在每个窗口内先求平均
#
# 小提琴图中的一个值 = 一个 gid 在该窗口内的平均 XCO2 差值。
# 因此每个 gid 在每个小提琴中只贡献一次，三个小提琴完全等权。
gid_window_effects <- event_month_df %>%
  dplyr::group_by(
    gid,
    first_conflict_date,
    exposure_window
  ) %>%
  dplyr::summarise(
    mean_window_difference_ppm = mean(
      xco2_difference_ppm,
      na.rm = TRUE
    ),
    
    median_monthly_difference_ppm =
      stats::median(
        xco2_difference_ppm,
        na.rm = TRUE
      ),
    
    n_event_months = dplyr::n_distinct(
      event_time
    ),
    
    first_event_time = min(event_time),
    last_event_time = max(event_time),
    
    total_conflict = dplyr::first(
      total_conflict
    ),
    
    conflict_months = dplyr::first(
      conflict_months
    ),
    
    .groups = "drop"
  ) %>%
  dplyr::rename(
    xco2_difference_ppm =
      mean_window_difference_ppm
  ) %>%
  dplyr::arrange(
    gid,
    exposure_window
  )

# 与原绘图和显著性代码兼容：
# violin_df 每行现在是一个 gid × 事件窗口的平均值，
# 不再是一个 gid × 月份观测。
violin_df <- gid_window_effects

if (nrow(violin_df) == 0L) {
  stop("没有可用于事件时间小提琴图的 gid × 窗口观测。")
}

# 每个窗口的 gid 数必须完全相同。
window_gid_check <- violin_df %>%
  dplyr::group_by(exposure_window) %>%
  dplyr::summarise(
    n_grid_window_values = dplyr::n(),
    n_grids = dplyr::n_distinct(gid),
    .groups = "drop"
  )

print(window_gid_check)

if (
  dplyr::n_distinct(window_gid_check$n_grids) != 1L ||
  any(
    window_gid_check$n_grids !=
    nrow(complete_followup_gids)
  )
) {
  stop("三个事件窗口没有使用完全相同的一批 gid。")
}

# 仅为核密度轮廓进行 2.5%–97.5% 缩尾；
# 白色菱形和统计检验仍使用原始、未缩尾的 gid 窗口均值。
violin_df_plot <- violin_df %>%
  dplyr::group_by(exposure_window) %>%
  dplyr::mutate(
    q025 = stats::quantile(
      xco2_difference_ppm,
      probs = 0.025,
      na.rm = TRUE,
      names = FALSE
    ),
    
    q975 = stats::quantile(
      xco2_difference_ppm,
      probs = 0.975,
      na.rm = TRUE,
      names = FALSE
    ),
    
    xco2_difference_ppm_trimmed = pmin(
      pmax(
        xco2_difference_ppm,
        q025
      ),
      q975
    ),
    
    tail_capped =
      xco2_difference_ppm < q025 |
      xco2_difference_ppm > q975
  ) %>%
  dplyr::ungroup()

# 导出所有网格月份反事实差值
readr::write_csv(
  window_effects,
  file.path(
    OUT_DIR,
    "11_grid_month_xco2_counterfactual_effects.csv"
  )
)

# 导出首次冲突后 event_time 0–12 的月度数据
readr::write_csv(
  event_month_df,
  file.path(
    OUT_DIR,
    "14_event_month_xco2_effects_complete_followup.csv"
  )
)

# 导出用于小提琴图和主显著性检验的 gid × 窗口均值
readr::write_csv(
  violin_df,
  file.path(
    OUT_DIR,
    "15_violin_gid_window_mean_xco2_difference.csv"
  )
)

# ----------------------------
# 16. 按事件时间窗口输出描述统计
# ----------------------------
window_effect_summary <- violin_df %>%
  dplyr::group_by(exposure_window) %>%
  dplyr::summarise(
    n_grid_window_values = dplyr::n(),
    n_grids = dplyr::n_distinct(gid),
    
    mean_difference_ppm = mean(
      xco2_difference_ppm,
      na.rm = TRUE
    ),
    
    median_difference_ppm =
      stats::median(
        xco2_difference_ppm,
        na.rm = TRUE
      ),
    
    sd_difference_ppm =
      stats::sd(
        xco2_difference_ppm,
        na.rm = TRUE
      ),
    
    min_difference_ppm =
      min(
        xco2_difference_ppm,
        na.rm = TRUE
      ),
    
    max_difference_ppm =
      max(
        xco2_difference_ppm,
        na.rm = TRUE
      ),
    
    positive_grid_share =
      mean(
        xco2_difference_ppm > 0,
        na.rm = TRUE
      ),
    
    negative_grid_share =
      mean(
        xco2_difference_ppm < 0,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    expected_sign = dplyr::case_when(
      exposure_window ==
        "Short-term (0–3 months)" ~
        "Expected > 0",
      
      exposure_window ==
        "Long-term (8–12 months)" ~
        "Expected < 0",
      
      TRUE ~
        "No pre-specified sign"
    )
  )

print(window_effect_summary)

readr::write_csv(
  window_effect_summary,
  file.path(
    OUT_DIR,
    "16_xco2_difference_summary_by_event_window.csv"
  )
)

short_mean <- window_effect_summary %>%
  dplyr::filter(
    exposure_window ==
      "Short-term (0–3 months)"
  ) %>%
  dplyr::pull(
    mean_difference_ppm
  )

long_mean <- window_effect_summary %>%
  dplyr::filter(
    exposure_window ==
      "Long-term (8–12 months)"
  ) %>%
  dplyr::pull(
    mean_difference_ppm
  )

cat("\n事件时间窗口差值方向核查：\n")

if (length(short_mean) == 1L) {
  cat(
    "Short-term mean difference = ",
    round(short_mean, 4),
    " ppm；事先理论预期为正。\n",
    sep = ""
  )
}

if (length(long_mean) == 1L) {
  cat(
    "Long-term mean difference = ",
    round(long_mean, 4),
    " ppm；事先理论预期为负。\n",
    sep = ""
  )
}

# ----------------------------
# 17. Figure 2: 合成 A/B/C 三联图
#
# A/B 沿用原有 base graphics 风格
# C 图使用 base graphics 绘制小提琴图
#
# Panel C:
# - 小提琴轮廓使用 2.5%–97.5% 分位数缩尾后的数据
# - 白色菱形表示原始、未缩尾的 gid 窗口均值的算术均值
# - 不展示 IQR 和中位数
# - 横轴不设置总标题，窗口含义由三个类别标签及图注说明
# ----------------------------


# ----------------------------
# 17.1 Figure 2 style settings
# ----------------------------

FIG_FONT <- "Arial"

BASE_FONT_SIZE <- 10

# 以原先 12 pt 的基础可读字号为基准，整体按约 4/3 放大。
# A、B、C 三个子图标题完全一致：10 × 2.00 = 20 pt。
PANEL_TITLE_CEX <- 2.00

# A、B、C 坐标轴标题完全一致：约 20 pt。
AXIS_TITLE_CEX <- 2.00

# A、B、C 坐标轴刻度完全一致：12 × 4/3 ≈ 16 pt。
AXIS_TICK_CEX <- 1.60

# 轴线同步略加粗，但不按 4/3 全幅放大，避免线条过重。
AXIS_LINE_WIDTH <- 0.95

# A 图图例及 A/B 的战争月份标注：
# 原约 11 pt，按 4/3 放大后约 14.7 pt。
AB_INTERNAL_CEX <- 1.47

# Panel C 内部文字按约 4/3 等比例放大：
# 均值标签约 12.7 pt；显著性符号约 14.7 pt；
# 图例约 12 pt。
PANEL_C_MEAN_LABEL_CEX <- 1.27
PANEL_C_STAR_CEX <- 1.47
PANEL_C_LEGEND_CEX <- 1.20

COL_OBSERVED <- "#A34A4A"
COL_COUNTERFACTUAL <- "#4C78A8"
COL_GRID <- "#D9D9D9"
COL_REFERENCE <- "#222222"

COL_SHORT <- "#2A9D8F"   # 青绿色
COL_MEDIUM <- "#E69F00"  # 金橙色
COL_LONG <- "#7E57C2"    # 紫色

# Windows 下让 base graphics 识别 Arial
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(
    Arial = grDevices::windowsFont("Arial")
  )
}


# ----------------------------
# 17.2 A/B 图数据
# ----------------------------

fig2_data <- impact_series %>%
  dplyr::arrange(date)

# Panel B 使用“年-月”标签；每 6 个月显示一个刻度，
# 在保持清晰的同时比仅显示年份更接近旧版 CausalImpact 图。
date_ticks <- seq(
  from = as.Date("2019-09-01"),
  to = as.Date("2023-09-01"),
  by = "6 months"
)

x_limits <- range(
  fig2_data$date,
  na.rm = TRUE
)

ylim_a <- range(
  c(
    fig2_data$response,
    fig2_data$point.pred.lower,
    fig2_data$point.pred.upper
  ),
  na.rm = TRUE
)

ylim_b <- range(
  c(
    fig2_data$point.effect.lower,
    fig2_data$point.effect.upper,
    0
  ),
  na.rm = TRUE
)


# 扩展纵轴范围，避免图形贴边
expand_ylim <- function(y_limits, fraction = 0.05) {
  
  span_i <- diff(y_limits)
  
  if (!is.finite(span_i) || span_i == 0) {
    span_i <- max(abs(y_limits), 1) * fraction
  }
  
  y_limits + c(-1, 1) * span_i * fraction
}

ylim_a <- expand_ylim(
  ylim_a,
  fraction = 0.05
)

ylim_b <- expand_ylim(
  ylim_b,
  fraction = 0.05
)


# ----------------------------
# 17.3 C 图数据
# ----------------------------

# 固定短期、中期、长期的显示顺序
window_levels <- c(
  "Short-term (0–3 months)",
  "Medium-term (4–7 months)",
  "Long-term (8–12 months)"
)

violin_df_plot <- violin_df_plot %>%
  dplyr::mutate(
    exposure_window = factor(
      exposure_window,
      levels = window_levels
    )
  )


# 小提琴轮廓使用缩尾后的差值
violin_groups <- split(
  x = violin_df_plot$xco2_difference_ppm_trimmed,
  f = violin_df_plot$exposure_window,
  drop = FALSE
)

# 只保留有限值
violin_groups <- lapply(
  violin_groups,
  function(x) {
    x[is.finite(x)]
  }
)


# 使用原始、未缩尾的 gid 窗口均值计算每个窗口的算术均值
violin_mean_df <- violin_df %>%
  dplyr::filter(
    is.finite(xco2_difference_ppm)
  ) %>%
  dplyr::mutate(
    exposure_window = factor(
      exposure_window,
      levels = window_levels
    )
  ) %>%
  dplyr::group_by(exposure_window) %>%
  dplyr::summarise(
    mean_value = mean(
      xco2_difference_ppm,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  dplyr::arrange(exposure_window)


# 转换为带名称的数值向量，避免窗口顺序错位
violin_mean_values <- stats::setNames(
  object = violin_mean_df$mean_value,
  nm = as.character(violin_mean_df$exposure_window)
)


# 横轴标签
violin_labels <- c(
  "Short-term (0–3 months)",
  "Medium-term (4–7 months)",
  "Long-term (8–12 months)"
)

# Panel C 横向布局：
# 三个小提琴比原来的 1、2、3 更分散；
# 图例靠近 Long-term 组上方偏右，而不是贴在整幅图最右侧。
VIOLIN_X <- c(0.72, 2.10, 3.48)
PANEL_C_XLIM <- c(0.05, 4.20)

# 均值文字相对于各小提琴中心的横向偏移。
PANEL_C_MEAN_LABEL_OFFSET <- 0.40

# Panel C 图例位置。
PANEL_C_LEGEND_X <- VIOLIN_X[3] + 0.12
PANEL_C_LEGEND_Y_OFFSET <- 0.015


# 小提琴填充颜色
violin_cols <- c(
  grDevices::adjustcolor(
    COL_SHORT,
    alpha.f = 0.28
  ),
  grDevices::adjustcolor(
    COL_MEDIUM,
    alpha.f = 0.24
  ),
  grDevices::adjustcolor(
    COL_LONG,
    alpha.f = 0.28
  )
)


# C 图纵轴范围同时纳入：
# 1. 缩尾后的小提琴数据
# 2. 原始数据均值
# 3. 零值参考线
ylim_c <- range(
  c(
    unlist(
      violin_groups,
      use.names = FALSE
    ),
    unname(violin_mean_values),
    0
  ),
  na.rm = TRUE
)

ylim_c <- expand_ylim(
  ylim_c,
  fraction = 0.08
)


# ----------------------------
# 17.4 小工具函数
# ----------------------------

# 绘制战争开始时间标记
draw_war_marker <- function(post_start, y_lim) {
  
  graphics::abline(
    v = as.numeric(post_start),
    col = COL_REFERENCE,
    lty = 2,
    lwd = 1.1
  )
  
  graphics::text(
    x = as.numeric(post_start) + 16,
    y = y_lim[2] - 0.035 * diff(y_lim),
    labels = "Feb 2022",
    adj = c(0, 1),
    cex = AB_INTERNAL_CEX,
    col = COL_REFERENCE
  )
  
  invisible(NULL)
}


# 绘制单个小提琴
#
# values:
#   用于绘制密度轮廓的缩尾后数据
#
# mean_value:
#   用原始、未缩尾数据计算的算术均值
#
# 该函数不再绘制 IQR 和中位数
draw_base_violin <- function(
    values,
    x_center,
    mean_value,
    violin_width = 0.32,
    fill_col = "grey80",
    border_col = "grey35"
) {
  
  values <- values[is.finite(values)]
  
  # 至少需要两个有效值才能估计核密度
  if (length(values) < 2) {
    return(invisible(NULL))
  }
  
  # 核密度估计
  dens <- stats::density(
    values,
    na.rm = TRUE,
    n = 256
  )
  
  dens_x <- dens$x
  
  # 将密度标准化为指定的小提琴宽度
  dens_y <- dens$y /
    max(dens$y, na.rm = TRUE) *
    violin_width
  
  # 绘制小提琴轮廓
  graphics::polygon(
    x = c(
      x_center - dens_y,
      rev(x_center + dens_y)
    ),
    y = c(
      dens_x,
      rev(dens_x)
    ),
    col = fill_col,
    border = border_col,
    lwd = 0.8
  )
  
  # 仅绘制均值菱形
  if (
    length(mean_value) == 1 &&
    is.finite(mean_value)
  ) {
    graphics::points(
      x = x_center,
      y = mean_value,
      pch = 23,
      bg = "white",
      col = "grey20",
      cex = 1.25,
      lwd = 0.9
    )
  }
  
  invisible(NULL)
}


# ----------------------------
# 17.5 绘制 A/B/C 三联图
# ----------------------------

draw_figure2_abc <- function() {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  on.exit(
    graphics::layout(matrix(1L, nrow = 1L, ncol = 1L)),
    add = TRUE
  )
  
  # A、B 使用相同高度；C 略高，以容纳小提琴分布、
  # 置信区间、显著性符号和外置均值标签。
  graphics::layout(
    mat = matrix(1:3, ncol = 1),
    heights = c(1.00, 1.00, 1.35)
  )
  
  graphics::par(
    family = FIG_FONT,
    mar = c(0.70, 6.20, 4.15, 1.35),
    oma = c(0.25, 0, 0, 0),
    las = 1,
    cex.axis = AXIS_TICK_CEX,
    cex.lab = AXIS_TITLE_CEX,
    lwd = AXIS_LINE_WIDTH
  )
  
  # ============================================================
  # Panel (a): observed and counterfactual XCO2
  # ============================================================
  graphics::plot(
    x = fig2_data$date,
    y = fig2_data$response,
    type = "n",
    xlim = x_limits,
    ylim = ylim_a,
    xlab = "",
    ylab = expression(XCO[2] ~ "(ppm)"),
    xaxt = "n",
    bty = "l"
  )
  
  graphics::abline(
    h = pretty(ylim_a),
    col = COL_GRID,
    lty = 3,
    lwd = 0.6
  )
  
  graphics::polygon(
    x = c(fig2_data$date, rev(fig2_data$date)),
    y = c(
      fig2_data$point.pred.lower,
      rev(fig2_data$point.pred.upper)
    ),
    border = NA,
    col = grDevices::adjustcolor(
      COL_COUNTERFACTUAL,
      alpha.f = 0.20
    )
  )
  
  graphics::lines(
    x = fig2_data$date,
    y = fig2_data$point.pred,
    col = COL_COUNTERFACTUAL,
    lwd = 1.8
  )
  
  graphics::lines(
    x = fig2_data$date,
    y = fig2_data$response,
    col = COL_OBSERVED,
    lwd = 1.8
  )
  
  draw_war_marker(
    post_start = POST_START,
    y_lim = ylim_a
  )
  
  graphics::title(
    main = expression(
      bold(
        "(a) Observed and counterfactual " *
          XCO[2] *
          " in conflict-exposed grids"
      )
    ),
    adj = 0,
    cex.main = PANEL_TITLE_CEX,
    line = 1.0
  )
  
  graphics::legend(
    "topleft",
    legend = c(
      expression("Observed " * XCO[2]),
      expression("Counterfactual prediction")
    ),
    col = c(COL_OBSERVED, COL_COUNTERFACTUAL),
    lwd = c(1.8, 1.8),
    bty = "n",
    cex = AB_INTERNAL_CEX,
    inset = 0.01
  )
  
  # ============================================================
  # Panel (b): pointwise observed-minus-counterfactual difference
  # ============================================================
  graphics::par(
    mar = c(3.00, 6.20, 4.15, 1.35),
    cex.axis = AXIS_TICK_CEX,
    cex.lab = AXIS_TITLE_CEX
  )
  
  graphics::plot(
    x = fig2_data$date,
    y = fig2_data$point.effect,
    type = "n",
    xlim = x_limits,
    ylim = ylim_b,
    xlab = "",
    ylab = expression(
      "Difference in " * XCO[2] * " (ppm)"
    ),
    xaxt = "n",
    bty = "l"
  )
  
  graphics::abline(
    h = pretty(ylim_b),
    col = COL_GRID,
    lty = 3,
    lwd = 0.6
  )
  
  graphics::polygon(
    x = c(fig2_data$date, rev(fig2_data$date)),
    y = c(
      fig2_data$point.effect.lower,
      rev(fig2_data$point.effect.upper)
    ),
    border = NA,
    col = grDevices::adjustcolor(
      COL_OBSERVED,
      alpha.f = 0.18
    )
  )
  
  graphics::abline(
    h = 0,
    col = COL_REFERENCE,
    lty = 2,
    lwd = 0.9
  )
  
  graphics::lines(
    x = fig2_data$date,
    y = fig2_data$point.effect,
    col = COL_OBSERVED,
    lwd = 1.8
  )
  
  draw_war_marker(
    post_start = POST_START,
    y_lim = ylim_b
  )
  
  # 仅在 Panel B 下显示清晰的年份刻度。
  graphics::axis.Date(
    side = 1,
    at = date_ticks,
    format = "%Y-%m",
    cex.axis = AXIS_TICK_CEX,
    tck = -0.018
  )
  
  graphics::title(
    main = expression(
      bold(
        "(b) Pointwise difference between observed and counterfactual " *
          XCO[2]
      )
    ),
    adj = 0,
    cex.main = PANEL_TITLE_CEX,
    line = 1.0
  )
  
  # ============================================================
  # Panel (c): enhanced grid-level violin plot
  # ============================================================
  graphics::par(
    mar = c(4.65, 6.20, 4.30, 1.35),
    cex.axis = AXIS_TICK_CEX,
    cex.lab = AXIS_TITLE_CEX
  )
  
  graphics::plot(
    x = PANEL_C_XLIM,
    y = sig_violin_ylim,
    type = "n",
    xaxt = "n",
    xlab = "",
    ylab = expression(
      "Difference in " * XCO[2] * " (ppm)"
    ),
    bty = "l"
  )
  
  graphics::abline(
    h = pretty(sig_violin_ylim),
    col = COL_GRID,
    lty = 3,
    lwd = 0.6
  )
  
  graphics::abline(
    h = 0,
    col = COL_REFERENCE,
    lty = 2,
    lwd = 0.9
  )
  
  for (i in seq_along(violin_groups)) {
    x_i <- VIOLIN_X[i]
    group_name <- names(violin_groups)[i]
    
    mean_value_i <- unname(
      violin_mean_values[group_name]
    )
    
    ci_lower_i <- unname(
      sig_plot_ci_lower[group_name]
    )
    
    ci_upper_i <- unname(
      sig_plot_ci_upper[group_name]
    )
    
    stars_i <- unname(
      sig_plot_stars[group_name]
    )
    
    draw_base_violin(
      values = violin_groups[[i]],
      x_center = x_i,
      mean_value = mean_value_i,
      violin_width = 0.34,
      fill_col = violin_cols[i],
      border_col = "grey35"
    )
    
    # Wild-cluster-bootstrap 95% CI。
    if (
      length(ci_lower_i) == 1 &&
      length(ci_upper_i) == 1 &&
      is.finite(ci_lower_i) &&
      is.finite(ci_upper_i)
    ) {
      graphics::segments(
        x0 = x_i,
        y0 = ci_lower_i,
        x1 = x_i,
        y1 = ci_upper_i,
        col = "grey15",
        lwd = 1.35
      )
      
      graphics::segments(
        x0 = x_i - 0.055,
        y0 = ci_lower_i,
        x1 = x_i + 0.055,
        y1 = ci_lower_i,
        col = "grey15",
        lwd = 1.35
      )
      
      graphics::segments(
        x0 = x_i - 0.055,
        y0 = ci_upper_i,
        x1 = x_i + 0.055,
        y1 = ci_upper_i,
        col = "grey15",
        lwd = 1.35
      )
    }
    
    # 将均值菱形重新覆盖在置信区间线上方。
    if (length(mean_value_i) == 1 && is.finite(mean_value_i)) {
      graphics::points(
        x = x_i,
        y = mean_value_i,
        pch = 23,
        bg = "white",
        col = "grey20",
        cex = 1.35,
        lwd = 1.0
      )
      
      # 均值数值放在小提琴右侧，避免遮挡分布轮廓。
      graphics::text(
        x = x_i + PANEL_C_MEAN_LABEL_OFFSET,
        y = mean_value_i,
        labels = sprintf("Mean = %.2f", mean_value_i),
        adj = c(0, 0.5),
        cex = PANEL_C_MEAN_LABEL_CEX,
        col = "grey15"
      )
    }
    
    # Holm 校正后的双侧 bootstrap 显著性。
    if (length(stars_i) == 1 && !is.na(stars_i)) {
      graphics::text(
        x = x_i,
        y = annotation_y[i],
        labels = stars_i,
        cex = PANEL_C_STAR_CEX,
        font = 2,
        col = "grey15"
      )
    }
  }
  
  graphics::axis(
    side = 1,
    at = VIOLIN_X,
    labels = violin_labels,
    cex.axis = AXIS_TICK_CEX
  )
  
  graphics::title(
    main = expression(
      bold(
        "(c) Grid-level mean " *
          XCO[2] *
          " differences across exposure windows"
      )
    ),
    adj = 0,
    cex.main = PANEL_TITLE_CEX,
    line = 1.0
  )
  
  # 图例靠近 Long-term 组上方偏右，并放在数据区域上方。
  # 两个图例项目采用紧凑行距，避免占用过多横向空间。
  panel_c_legend_y <- sig_violin_ylim[2] +
    PANEL_C_LEGEND_Y_OFFSET * diff(sig_violin_ylim)
  
  graphics::legend(
    x = PANEL_C_LEGEND_X,
    y = panel_c_legend_y,
    legend = c(
      "Mean",
      "95% wild cluster bootstrap CI"
    ),
    pch = c(23, NA),
    pt.bg = c("white", NA),
    col = c("grey20", "grey15"),
    lty = c(NA, 1),
    lwd = c(NA, 1.35),
    pt.cex = 1.30,
    bty = "n",
    cex = PANEL_C_LEGEND_CEX,
    xjust = 0,
    yjust = 1,
    xpd = NA,
    x.intersp = 0.75,
    y.intersp = 0.88
  )
  
  invisible(NULL)
}

# ----------------------------
# 17.6 PDF 输出函数
# ----------------------------

open_figure2_abc_pdf <- function(filename) {
  
  if (capabilities("cairo")) {
    
    grDevices::cairo_pdf(
      filename = filename,
      width = 13.5,
      height = 12.8,
      family = FIG_FONT,
      pointsize = BASE_FONT_SIZE,
      onefile = TRUE
    )
    
  } else {
    
    warning(
      paste0(
        "Cairo is unavailable. ",
        "The PDF will use Helvetica instead of Arial. ",
        "The PNG output will still use the configured font ",
        "where available."
      )
    )
    
    grDevices::pdf(
      file = filename,
      width = 13.5,
      height = 12.8,
      family = "Helvetica",
      pointsize = BASE_FONT_SIZE,
      useDingbats = FALSE
    )
  }
  
  invisible(NULL)
}


# ----------------------------
# 17.7 保存 Figure 2 A/B/C
# ----------------------------

figure2_abc_png <- file.path(
  OUT_DIR,
  "09_Figure2_Counterfactual_XCO2_ABC.png"
)

figure2_abc_pdf <- file.path(
  OUT_DIR,
  "09_Figure2_Counterfactual_XCO2_ABC.pdf"
)


# Figure 2 的实际绘制延后到第 19 节显著性计算完成之后，
# 以确保子图 C 能同时加入 bootstrap 95% CI、Holm 显著性符号
# 和均值数值标签。

# 控制台输出图中使用的原始均值，便于核对
cat("\nPanel (c) original-data mean values:\n")

print(
  violin_mean_df
)

# ----------------------------
# 18. 输出说明
# ----------------------------
cat("\n====================================================\n")
cat("CausalImpact 与首次冲突事件时间分析已完成。\n")
cat("输出目录：", OUT_DIR, "\n\n")

cat("区域级 CausalImpact 分组：\n")
cat("conflict：2022-03 至 2023-11 累计 ConflictCount > 0 的网格。\n")
cat("no_conflict：同期累计 ConflictCount == 0 的网格。\n\n")

cat("网格级事件时间定义：\n")
cat("event_time 0：每个 gid 首次发生 ConflictCount > 0 的月份。\n")
cat("Short-term：首次冲突后 0–3 个月。\n")
cat("Medium-term：首次冲突后 4–7 个月。\n")
cat("Long-term：首次冲突后 8–12 个月。\n\n")

cat("小提琴图样本：\n")
cat("只使用 event_time 0–12 的 XCO2 差值均完整的同一批 gid。\n")
cat("每个 gid 在每个窗口内先求平均，因此每个窗口每个 gid 只贡献一个值。\n")
cat("三个小提琴的 gid 集合完全相同。\n\n")

cat("关键输出文件：\n")
cat("01_panel_long_gid_month.csv\n")
cat("02_grid_conflict_vs_no_conflict_groups.csv\n")
cat("03_causalimpact_input_conflict_vs_no_conflict.csv\n")
cat("06_causalimpact_monthly_effects_conflict_vs_no_conflict.csv\n")
cat("07_causalimpact_effects_from_202203_conflict_vs_no_conflict.csv\n")
cat("11_grid_month_xco2_counterfactual_effects.csv\n")
cat("12_first_conflict_date_by_grid.csv\n")
cat("13_complete_followup_status_by_grid.csv\n")
cat("14_event_month_xco2_effects_complete_followup.csv\n")
cat("15_violin_gid_window_mean_xco2_difference.csv\n")
cat("16_xco2_difference_summary_by_event_window.csv\n\n")

cat("核心解释：\n")
cat("区域级 point.effect > 0：有冲突区实际 XCO2 高于 CausalImpact 反事实。\n")
cat("网格级 xco2_difference_ppm > 0：该 gid 在相应事件窗口内的平均实际 XCO2 高于控制组调整反事实。\n")
cat("代码不根据结果符号或显著性筛选网格。\n")
cat("====================================================\n")

# ============================================================
# 19. 网格级显著性检验：package-free wild cluster bootstrap-t
#
# 目的：检验每个事件时间窗口内的 gid 平均
#       xco2_difference_ppm 是否显著偏离 0。
#
# 主结果：
#   1. 每个 gid 在每个窗口内已经先求平均；
#   2. 对 gid × 窗口均值拟合仅含截距的模型；
#   3. 按 gid 进行受限 wild cluster bootstrap-t；
#   4. 使用 Rademacher 权重，并在 bootstrap 数据生成过程中施加 H0: mu = r；
#   5. H0: mu = 0 的双侧 bootstrap p 值对三个窗口使用 Holm 校正；
#   6. 图中的白色菱形为所有 gid 窗口均值的算术均值。
#
# 实现说明：
#   这是针对“仅含截距模型”的专用实现，不依赖 fwildclusterboot。
#   每次 bootstrap 在 gid 层面抽取一个 -1/+1 权重。
#   由于每个窗口内每个 gid 仅有一个窗口均值，gid 是独立分析单位。
#
# 置信区间：
#   使用同一组 bootstrap 权重反演双侧检验，得到逐窗口 95% bootstrap CI。
#   该区间未做多重比较校正；图中星号依据 Holm 校正后的双侧 p 值。
#
# 敏感性结果：
#   对同一组 gid 窗口均值进行普通单样本 t 检验。
# ============================================================

GRID_SIG_ALPHA <- 0.05
GRID_SIG_CONF_LEVEL <- 0.95

# 建议至少 9,999 次；正式结果可提高至 49,999 或 99,999。
WILD_BOOT_B <- 9999L
WILD_BOOT_BASE_SEED <- 20260714L

# 控制随机权重矩阵的峰值内存。
# 实际块大小还会根据 gid 数自动缩小。
WILD_BOOT_MAX_CHUNK_ROWS <- 500L
WILD_BOOT_MAX_CHUNK_CELLS <- 2000000L

# 检验反演设置。
WILD_BOOT_CI_MAX_EXPAND <- 30L
WILD_BOOT_CI_BISECT_ITER <- 55L

# 将 p 值转换为图中显著性符号。
p_to_stars <- function(p_value) {
  dplyr::case_when(
    is.na(p_value) ~ NA_character_,
    p_value < 0.001 ~ "***",
    p_value < 0.01  ~ "**",
    p_value < 0.05  ~ "*",
    TRUE ~ "ns"
  )
}

# ------------------------------------------------------------
# 19.1 截距模型的 gid 聚类 CR1 统计量
# ------------------------------------------------------------
prepare_intercept_cluster_data <- function(
    data,
    value_col = "xco2_difference_ppm",
    cluster_col = "gid"
) {
  analysis_data <- data %>%
    dplyr::transmute(
      value = as.numeric(.data[[value_col]]),
      cluster = as.character(.data[[cluster_col]])
    ) %>%
    dplyr::filter(
      is.finite(value),
      !is.na(cluster),
      nzchar(cluster)
    )
  
  n_obs <- nrow(analysis_data)
  
  if (n_obs < 2L) {
    stop("wild cluster bootstrap-t 至少需要两个有效观测。")
  }
  
  cluster_levels <- unique(analysis_data$cluster)
  cluster_index <- match(analysis_data$cluster, cluster_levels)
  n_clusters <- length(cluster_levels)
  
  if (n_clusters < 2L) {
    stop("wild cluster bootstrap-t 至少需要两个不同的 gid。")
  }
  
  cluster_n <- tabulate(
    cluster_index,
    nbins = n_clusters
  )
  
  cluster_y_sum <- as.numeric(
    rowsum(
      matrix(analysis_data$value, ncol = 1L),
      group = cluster_index,
      reorder = FALSE
    )[, 1]
  )
  
  estimate <- mean(analysis_data$value)
  cluster_score <- cluster_y_sum - cluster_n * estimate
  
  # 对仅含截距的模型，常用 CR1 有限样本修正中的
  # (N - 1) / (N - K) 等于 1，因为 K = 1。
  cr1_factor <- n_clusters / (n_clusters - 1)
  variance_cr1 <- cr1_factor * sum(cluster_score^2) / (n_obs^2)
  standard_error <- sqrt(max(variance_cr1, 0))
  
  list(
    n_obs = n_obs,
    n_clusters = n_clusters,
    cluster_n = as.numeric(cluster_n),
    cluster_y_sum = cluster_y_sum,
    estimate = estimate,
    standard_error = standard_error,
    cr1_factor = cr1_factor,
    value_sd = stats::sd(analysis_data$value)
  )
}

# ------------------------------------------------------------
# 19.2 生成 Rademacher 权重的充分统计量
#
# 对每个 bootstrap 重复，只保存计算任意 H0: mu = r 所需的四个量，
# 不保存完整 B × gid 权重矩阵，以降低内存占用。
# ------------------------------------------------------------
generate_rademacher_draw_stats <- function(
    cluster_y_sum,
    cluster_n,
    B,
    seed,
    max_chunk_rows = 500L,
    max_chunk_cells = 2000000L
) {
  B <- as.integer(B)
  seed <- as.integer(seed)
  n_clusters <- length(cluster_y_sum)
  
  if (B < 99L) {
    warning("bootstrap 次数少于 99，p 值分辨率会很低。")
  }
  
  if (length(cluster_n) != n_clusters) {
    stop("cluster_y_sum 与 cluster_n 长度不一致。")
  }
  
  set.seed(seed)
  
  sum_w_y <- numeric(B)
  sum_w_n <- numeric(B)
  sum_w_yn <- numeric(B)
  sum_w_n2 <- numeric(B)
  
  yn <- cluster_y_sum * cluster_n
  n2 <- cluster_n^2
  
  memory_based_rows <- max(
    1L,
    floor(max_chunk_cells / max(n_clusters, 1L))
  )
  
  chunk_rows <- max(
    1L,
    min(
      as.integer(max_chunk_rows),
      as.integer(memory_based_rows),
      B
    )
  )
  
  starts <- seq.int(
    from = 1L,
    to = B,
    by = chunk_rows
  )
  
  for (start_i in starts) {
    end_i <- min(B, start_i + chunk_rows - 1L)
    index_i <- start_i:end_i
    rows_i <- length(index_i)
    
    # sample.int 返回 1 或 2；线性转换为 -1 或 +1。
    weight_matrix <- matrix(
      sample.int(
        n = 2L,
        size = rows_i * n_clusters,
        replace = TRUE
      ) * 2L - 3L,
      nrow = rows_i,
      ncol = n_clusters
    )
    
    sum_w_y[index_i] <- as.vector(
      weight_matrix %*% cluster_y_sum
    )
    
    sum_w_n[index_i] <- as.vector(
      weight_matrix %*% cluster_n
    )
    
    sum_w_yn[index_i] <- as.vector(
      weight_matrix %*% yn
    )
    
    sum_w_n2[index_i] <- as.vector(
      weight_matrix %*% n2
    )
    
    rm(weight_matrix)
  }
  
  list(
    B_requested = B,
    seed = seed,
    sum_w_y = sum_w_y,
    sum_w_n = sum_w_n,
    sum_w_yn = sum_w_yn,
    sum_w_n2 = sum_w_n2
  )
}

# ------------------------------------------------------------
# 19.3 构建单个窗口的 bootstrap 上下文
# ------------------------------------------------------------
make_wild_cluster_context <- function(
    data,
    value_col = "xco2_difference_ppm",
    cluster_col = "gid",
    B = 9999L,
    seed = 20260714L
) {
  prepared <- prepare_intercept_cluster_data(
    data = data,
    value_col = value_col,
    cluster_col = cluster_col
  )
  
  draws <- generate_rademacher_draw_stats(
    cluster_y_sum = prepared$cluster_y_sum,
    cluster_n = prepared$cluster_n,
    B = B,
    seed = seed,
    max_chunk_rows = WILD_BOOT_MAX_CHUNK_ROWS,
    max_chunk_cells = WILD_BOOT_MAX_CHUNK_CELLS
  )
  
  # 以下为快速计算任意零假设值 r 时 bootstrap t* 所需的常数。
  prepared$sum_y2 <- sum(prepared$cluster_y_sum^2)
  prepared$sum_yn <- sum(
    prepared$cluster_y_sum * prepared$cluster_n
  )
  prepared$sum_n2 <- sum(prepared$cluster_n^2)
  prepared$draws <- draws
  
  prepared
}

# ------------------------------------------------------------
# 19.4 在 H0: mu = null_value 下计算受限 bootstrap t*
#
# 受限残差：u_it^R = y_it - null_value
# bootstrap 数据：y_it* = null_value + w_g * u_it^R
# 同一 gid 内所有月份共享同一个 w_g。
# ------------------------------------------------------------
bootstrap_t_at_null <- function(context, null_value = 0) {
  null_value <- as.numeric(null_value)[1]
  
  n_obs <- context$n_obs
  n_clusters <- context$n_clusters
  draws <- context$draws
  
  # 每次重复的 bootstrap 均值减去零假设值。
  delta_star <- (
    draws$sum_w_y - null_value * draws$sum_w_n
  ) / n_obs
  
  # 受限 cluster residual sum 的平方和：sum_g U_g(r)^2。
  q0 <- context$sum_y2 -
    2 * null_value * context$sum_yn +
    null_value^2 * context$sum_n2
  
  # sum_g w_g U_g(r) n_g。
  cross_star <- draws$sum_w_yn -
    null_value * draws$sum_w_n2
  
  # bootstrap 回归重新估计截距后，每个 gid 的 cluster score 为：
  # w_g U_g(r) - n_g * delta_star。
  score_square_sum_star <- q0 -
    2 * delta_star * cross_star +
    delta_star^2 * context$sum_n2
  
  # 处理浮点舍入造成的极小负数。
  roundoff_tolerance <- 1e-10 * max(1, abs(q0))
  
  small_negative <- (
    score_square_sum_star < 0 &
      score_square_sum_star >= -roundoff_tolerance
  )
  
  score_square_sum_star[small_negative] <- 0
  score_square_sum_star[score_square_sum_star < 0] <- NA_real_
  
  variance_star <- context$cr1_factor *
    score_square_sum_star / (n_obs^2)
  
  standard_error_star <- sqrt(variance_star)
  
  t_star <- delta_star / standard_error_star
  
  zero_se <- (
    !is.na(standard_error_star) &
      standard_error_star <= .Machine$double.eps
  )
  
  t_star[zero_se & delta_star > 0] <- Inf
  t_star[zero_se & delta_star < 0] <- -Inf
  t_star[zero_se & delta_star == 0] <- 0
  
  if (
    !is.finite(context$standard_error) ||
    context$standard_error <= .Machine$double.eps
  ) {
    observed_difference <- context$estimate - null_value
    t_observed <- if (observed_difference == 0) {
      0
    } else {
      sign(observed_difference) * Inf
    }
  } else {
    t_observed <- (
      context$estimate - null_value
    ) / context$standard_error
  }
  
  list(
    null_value = null_value,
    t_observed = t_observed,
    t_star = t_star
  )
}

# 使用“加 1”有限样本修正：
# p = (1 + 极端 bootstrap 次数) / (1 + 有效 bootstrap 次数)。
bootstrap_tail_probability <- function(
    test_object,
    alternative = c("two_sided", "greater", "less")
) {
  alternative <- match.arg(alternative)
  
  t_star <- test_object$t_star
  t_observed <- test_object$t_observed
  valid <- !is.na(t_star)
  t_star <- t_star[valid]
  
  if (length(t_star) == 0L) {
    return(NA_real_)
  }
  
  extreme_count <- switch(
    alternative,
    two_sided = sum(abs(t_star) >= abs(t_observed)),
    greater = sum(t_star >= t_observed),
    less = sum(t_star <= t_observed)
  )
  
  (1 + extreme_count) / (1 + length(t_star))
}

bootstrap_p_at_null <- function(
    context,
    null_value,
    alternative = c("two_sided", "greater", "less")
) {
  alternative <- match.arg(alternative)
  
  test_object <- bootstrap_t_at_null(
    context = context,
    null_value = null_value
  )
  
  bootstrap_tail_probability(
    test_object = test_object,
    alternative = alternative
  )
}

# ------------------------------------------------------------
# 19.5 通过反演双侧 bootstrap 检验得到置信区间
# ------------------------------------------------------------
invert_wild_cluster_test <- function(
    context,
    conf_level = 0.95,
    max_expand = 30L,
    bisect_iterations = 55L
) {
  alpha <- 1 - conf_level
  estimate <- context$estimate
  
  scale_value <- max(
    abs(estimate),
    context$value_sd,
    context$standard_error,
    1e-6,
    na.rm = TRUE
  )
  
  initial_step <- if (
    is.finite(context$standard_error) &&
    context$standard_error > .Machine$double.eps
  ) {
    2 * context$standard_error
  } else {
    0.05 * scale_value
  }
  
  initial_step <- max(initial_step, 1e-7 * scale_value)
  
  is_accepted <- function(null_value) {
    p_value <- bootstrap_p_at_null(
      context = context,
      null_value = null_value,
      alternative = "two_sided"
    )
    
    is.finite(p_value) && p_value >= alpha
  }
  
  # estimate 本身的观测 t 值为 0，应属于接受域。
  if (!is_accepted(estimate)) {
    warning("检验反演在点估计处未形成接受域；bootstrap CI 将回退到 CR1 t 区间。")
    
    critical_value <- stats::qt(
      1 - (1 - conf_level) / 2,
      df = context$n_clusters - 1
    )
    
    return(list(
      lower = estimate - critical_value * context$standard_error,
      upper = estimate + critical_value * context$standard_error,
      method = "CR1_t_fallback",
      lower_found = FALSE,
      upper_found = FALSE
    ))
  }
  
  # 向左扩展，寻找“拒绝点 < 接受点”。
  lower_accepted <- estimate
  lower_rejected <- NA_real_
  step_i <- initial_step
  
  for (i in seq_len(as.integer(max_expand))) {
    candidate <- estimate - step_i
    
    if (is_accepted(candidate)) {
      lower_accepted <- candidate
      step_i <- step_i * 2
    } else {
      lower_rejected <- candidate
      break
    }
  }
  
  # 向右扩展，寻找“接受点 < 拒绝点”。
  upper_accepted <- estimate
  upper_rejected <- NA_real_
  step_i <- initial_step
  
  for (i in seq_len(as.integer(max_expand))) {
    candidate <- estimate + step_i
    
    if (is_accepted(candidate)) {
      upper_accepted <- candidate
      step_i <- step_i * 2
    } else {
      upper_rejected <- candidate
      break
    }
  }
  
  lower_found <- is.finite(lower_rejected)
  upper_found <- is.finite(upper_rejected)
  
  # 无法找到边界时，用 CR1 t 区间作为明确标记的后备值，避免绘图失败。
  critical_value <- stats::qt(
    1 - (1 - conf_level) / 2,
    df = context$n_clusters - 1
  )
  
  fallback_lower <- estimate - critical_value * context$standard_error
  fallback_upper <- estimate + critical_value * context$standard_error
  
  if (lower_found) {
    left <- lower_rejected
    right <- lower_accepted
    
    for (i in seq_len(as.integer(bisect_iterations))) {
      midpoint <- (left + right) / 2
      
      if (is_accepted(midpoint)) {
        right <- midpoint
      } else {
        left <- midpoint
      }
    }
    
    ci_lower <- right
  } else {
    warning("未找到 bootstrap CI 下界；使用 CR1 t 区间下界作为后备值。")
    ci_lower <- fallback_lower
  }
  
  if (upper_found) {
    left <- upper_accepted
    right <- upper_rejected
    
    for (i in seq_len(as.integer(bisect_iterations))) {
      midpoint <- (left + right) / 2
      
      if (is_accepted(midpoint)) {
        left <- midpoint
      } else {
        right <- midpoint
      }
    }
    
    ci_upper <- left
  } else {
    warning("未找到 bootstrap CI 上界；使用 CR1 t 区间上界作为后备值。")
    ci_upper <- fallback_upper
  }
  
  ci_method <- if (lower_found && upper_found) {
    "wild_cluster_bootstrap_test_inversion"
  } else {
    "partly_CR1_t_fallback"
  }
  
  list(
    lower = ci_lower,
    upper = ci_upper,
    method = ci_method,
    lower_found = lower_found,
    upper_found = upper_found
  )
}

# ------------------------------------------------------------
# 19.6 单个窗口的 package-free wild cluster bootstrap-t
# ------------------------------------------------------------
wild_cluster_mean_test <- function(
    data,
    window_name,
    seed,
    value_col = "xco2_difference_ppm",
    cluster_col = "gid",
    B = 9999L,
    conf_level = 0.95
) {
  context <- make_wild_cluster_context(
    data = data,
    value_col = value_col,
    cluster_col = cluster_col,
    B = B,
    seed = seed
  )
  
  test_zero <- bootstrap_t_at_null(
    context = context,
    null_value = 0
  )
  
  p_two_sided <- bootstrap_tail_probability(
    test_object = test_zero,
    alternative = "two_sided"
  )
  
  p_greater <- bootstrap_tail_probability(
    test_object = test_zero,
    alternative = "greater"
  )
  
  p_less <- bootstrap_tail_probability(
    test_object = test_zero,
    alternative = "less"
  )
  
  directional_alternative <- dplyr::case_when(
    window_name == "Short-term (0–3 months)" ~ "greater_than_zero",
    window_name == "Long-term (8–12 months)" ~ "less_than_zero",
    TRUE ~ "two_sided"
  )
  
  p_directional <- dplyr::case_when(
    directional_alternative == "greater_than_zero" ~ p_greater,
    directional_alternative == "less_than_zero" ~ p_less,
    TRUE ~ p_two_sided
  )
  
  bootstrap_ci <- invert_wild_cluster_test(
    context = context,
    conf_level = conf_level,
    max_expand = WILD_BOOT_CI_MAX_EXPAND,
    bisect_iterations = WILD_BOOT_CI_BISECT_ITER
  )
  
  tibble::tibble(
    exposure_window = window_name,
    n_grid_window_values = context$n_obs,
    n_grids = context$n_clusters,
    mean_difference_ppm = context$estimate,
    cluster_cr1_se = context$standard_error,
    bootstrap_t_value = test_zero$t_observed,
    bootstrap_iterations_requested = context$draws$B_requested,
    bootstrap_iterations_valid = sum(!is.na(test_zero$t_star)),
    bootstrap_weight = "Rademacher (-1/+1 at gid level)",
    bootstrap_method = "restricted wild cluster bootstrap-t; intercept-only WCR11-style",
    impose_null = TRUE,
    random_seed = context$draws$seed,
    finite_sample_p_correction = "(1 + extreme)/(B + 1)",
    p_two_sided = p_two_sided,
    p_greater_than_zero = p_greater,
    p_less_than_zero = p_less,
    directional_alternative = directional_alternative,
    p_directional = p_directional,
    ci_level = conf_level,
    bootstrap_ci_lower_ppm = bootstrap_ci$lower,
    bootstrap_ci_upper_ppm = bootstrap_ci$upper,
    bootstrap_ci_method = bootstrap_ci$method,
    bootstrap_ci_lower_found = bootstrap_ci$lower_found,
    bootstrap_ci_upper_found = bootstrap_ci$upper_found
  )
}

# 固定窗口顺序，并只运行实际存在数据的窗口。
observed_sig_windows <- window_levels[
  window_levels %in% unique(as.character(violin_df$exposure_window))
]

if (length(observed_sig_windows) == 0L) {
  stop("没有可用于 wild cluster bootstrap-t 的暴露窗口。")
}

wild_boot_results_list <- lapply(
  seq_along(observed_sig_windows),
  function(i) {
    window_name_i <- observed_sig_windows[i]
    
    window_data_i <- violin_df %>%
      dplyr::filter(
        as.character(exposure_window) == window_name_i
      )
    
    cat(
      "\n正在运行 wild cluster bootstrap-t：",
      window_name_i,
      "；B = ",
      WILD_BOOT_B,
      "\n",
      sep = ""
    )
    
    wild_cluster_mean_test(
      data = window_data_i,
      window_name = window_name_i,
      seed = WILD_BOOT_BASE_SEED + i - 1L,
      value_col = "xco2_difference_ppm",
      cluster_col = "gid",
      B = WILD_BOOT_B,
      conf_level = GRID_SIG_CONF_LEVEL
    )
  }
)

grid_wild_boot_significance <- dplyr::bind_rows(
  wild_boot_results_list
) %>%
  dplyr::mutate(
    exposure_window = factor(
      exposure_window,
      levels = window_levels
    ),
    p_two_sided_holm = stats::p.adjust(
      p_two_sided,
      method = "holm"
    ),
    p_directional_holm = stats::p.adjust(
      p_directional,
      method = "holm"
    ),
    significant_two_sided_holm = (
      p_two_sided_holm < GRID_SIG_ALPHA
    ),
    significant_directional_holm = (
      p_directional_holm < GRID_SIG_ALPHA
    ),
    significance_stars = p_to_stars(p_two_sided_holm)
  ) %>%
  dplyr::arrange(exposure_window)

cat("\n网格级显著性：package-free wild cluster bootstrap-t 主结果\n")
print(grid_wild_boot_significance)

readr::write_csv(
  grid_wild_boot_significance,
  file.path(
    OUT_DIR,
    "17_grid_level_significance_wild_cluster_bootstrap.csv"
  )
)

# ------------------------------------------------------------
# 19.7 普通单样本 t 检验敏感性分析
#
# violin_df 已经是一行一个 gid × 窗口均值，因此这里不再重复
# 对月份求平均，只复制为标准化字段供后续函数使用。
# ------------------------------------------------------------
grid_window_means <- violin_df %>%
  dplyr::filter(
    is.finite(xco2_difference_ppm),
    !is.na(gid),
    !is.na(exposure_window)
  ) %>%
  dplyr::transmute(
    exposure_window,
    gid,
    first_conflict_date,
    grid_mean_difference_ppm =
      xco2_difference_ppm,
    n_event_months
  )

readr::write_csv(
  grid_window_means,
  file.path(
    OUT_DIR,
    "18_grid_mean_difference_by_event_window.csv"
  )
)

equal_grid_mean_test <- function(data, conf_level = 0.95) {
  value <- data$grid_mean_difference_ppm
  value <- value[is.finite(value)]
  
  n_grids <- length(value)
  
  if (n_grids < 2) {
    stop("每个网格等权的检验至少需要两个有效 gid。")
  }
  
  estimate <- mean(value)
  std_error <- stats::sd(value) / sqrt(n_grids)
  degrees_freedom <- n_grids - 1
  
  if (!is.finite(std_error) || std_error <= .Machine$double.eps) {
    t_value <- if (estimate == 0) 0 else sign(estimate) * Inf
    p_two_sided <- if (estimate == 0) 1 else 0
    p_greater <- if (estimate > 0) 0 else if (estimate < 0) 1 else 0.5
    p_less <- if (estimate < 0) 0 else if (estimate > 0) 1 else 0.5
    ci_lower <- estimate
    ci_upper <- estimate
  } else {
    t_value <- estimate / std_error
    
    p_two_sided <- 2 * stats::pt(
      q = -abs(t_value),
      df = degrees_freedom
    )
    
    p_greater <- stats::pt(
      q = t_value,
      df = degrees_freedom,
      lower.tail = FALSE
    )
    
    p_less <- stats::pt(
      q = t_value,
      df = degrees_freedom,
      lower.tail = TRUE
    )
    
    critical_value <- stats::qt(
      p = 1 - (1 - conf_level) / 2,
      df = degrees_freedom
    )
    
    ci_lower <- estimate - critical_value * std_error
    ci_upper <- estimate + critical_value * std_error
  }
  
  tibble::tibble(
    n_grids = n_grids,
    equal_grid_weight_mean_ppm = estimate,
    standard_error = std_error,
    degrees_freedom = degrees_freedom,
    t_value = t_value,
    p_two_sided = p_two_sided,
    p_greater_than_zero = p_greater,
    p_less_than_zero = p_less,
    ci_level = conf_level,
    ci_lower_ppm = ci_lower,
    ci_upper_ppm = ci_upper
  )
}

grid_equal_weight_significance <- grid_window_means %>%
  dplyr::group_by(exposure_window) %>%
  dplyr::group_modify(
    ~ equal_grid_mean_test(
      data = .x,
      conf_level = GRID_SIG_CONF_LEVEL
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    directional_alternative = dplyr::case_when(
      exposure_window == "Short-term (0–3 months)" ~ "greater_than_zero",
      exposure_window == "Long-term (8–12 months)" ~ "less_than_zero",
      TRUE ~ "two_sided"
    ),
    p_directional = dplyr::case_when(
      directional_alternative == "greater_than_zero" ~ p_greater_than_zero,
      directional_alternative == "less_than_zero" ~ p_less_than_zero,
      TRUE ~ p_two_sided
    ),
    p_two_sided_holm = stats::p.adjust(
      p_two_sided,
      method = "holm"
    ),
    p_directional_holm = stats::p.adjust(
      p_directional,
      method = "holm"
    ),
    significant_two_sided_holm = (
      p_two_sided_holm < GRID_SIG_ALPHA
    ),
    significant_directional_holm = (
      p_directional_holm < GRID_SIG_ALPHA
    )
  ) %>%
  dplyr::arrange(exposure_window)

cat("\n网格级显著性：每个 gid 等权的敏感性结果\n")
print(grid_equal_weight_significance)

readr::write_csv(
  grid_equal_weight_significance,
  file.path(
    OUT_DIR,
    "19_grid_level_significance_t_test.csv"
  )
)

# ------------------------------------------------------------
# 19.8 保存带 bootstrap 95% CI 和 Holm 显著性标记的小提琴图
#
# 图中：
#   白色菱形 = 原始 gid 窗口均值的算术均值；
#   黑色竖线 = wild cluster bootstrap-t 检验反演得到的逐窗口 95% CI；
#   星号       = 双侧 bootstrap p 值经 Holm 校正后的显著性。
# ------------------------------------------------------------
sig_plot_df <- grid_wild_boot_significance %>%
  dplyr::mutate(
    exposure_window = factor(
      exposure_window,
      levels = window_levels
    )
  ) %>%
  dplyr::arrange(exposure_window)

sig_plot_ci_lower <- stats::setNames(
  sig_plot_df$bootstrap_ci_lower_ppm,
  as.character(sig_plot_df$exposure_window)
)

sig_plot_ci_upper <- stats::setNames(
  sig_plot_df$bootstrap_ci_upper_ppm,
  as.character(sig_plot_df$exposure_window)
)

sig_plot_stars <- stats::setNames(
  sig_plot_df$significance_stars,
  as.character(sig_plot_df$exposure_window)
)

# 计算实际绘制的核密度纵向范围。density() 默认会在样本范围外
# 延伸若干带宽；使用密度曲线范围可避免显著性符号落在小提琴内部，
# 也可防止小提琴尖端被纵轴裁切。
violin_density_ranges <- lapply(
  violin_groups,
  function(x) {
    x <- x[is.finite(x)]
    
    if (length(x) < 2L) {
      return(c(min = NA_real_, max = NA_real_))
    }
    
    density_i <- stats::density(
      x,
      na.rm = TRUE,
      n = 256
    )
    
    c(
      min = min(density_i$x, na.rm = TRUE),
      max = max(density_i$x, na.rm = TRUE)
    )
  }
)

violin_group_min <- vapply(
  violin_density_ranges,
  function(x) unname(x["min"]),
  numeric(1)
)

violin_group_max <- vapply(
  violin_density_ranges,
  function(x) unname(x["max"]),
  numeric(1)
)

base_y_range <- range(
  c(
    violin_group_min,
    violin_group_max,
    sig_plot_df$bootstrap_ci_lower_ppm,
    sig_plot_df$bootstrap_ci_upper_ppm,
    0
  ),
  na.rm = TRUE
)

base_y_span <- diff(base_y_range)

if (!is.finite(base_y_span) || base_y_span == 0) {
  base_y_span <- max(abs(base_y_range), 1)
}

annotation_y <- pmax(
  violin_group_max[names(violin_groups)],
  sig_plot_ci_upper[names(violin_groups)],
  na.rm = TRUE
) + 0.045 * base_y_span

sig_violin_ylim <- c(
  base_y_range[1] - 0.055 * base_y_span,
  max(annotation_y, na.rm = TRUE) + 0.095 * base_y_span
)

draw_grid_significance_violin <- function() {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  
  graphics::par(
    family = FIG_FONT,
    mar = c(6.00, 6.20, 4.55, 1.35),
    las = 1,
    cex.axis = AXIS_TICK_CEX,
    cex.lab = AXIS_TITLE_CEX,
    lwd = AXIS_LINE_WIDTH
  )
  
  graphics::plot(
    x = PANEL_C_XLIM,
    y = sig_violin_ylim,
    type = "n",
    xaxt = "n",
    xlab = "",
    ylab = expression(
      "Difference in " * XCO[2] * " (ppm)"
    ),
    bty = "l"
  )
  
  graphics::abline(
    h = pretty(sig_violin_ylim),
    col = COL_GRID,
    lty = 3,
    lwd = 0.6
  )
  
  graphics::abline(
    h = 0,
    col = COL_REFERENCE,
    lty = 2,
    lwd = 0.9
  )
  
  for (i in seq_along(violin_groups)) {
    x_i <- VIOLIN_X[i]
    group_name <- names(violin_groups)[i]
    
    mean_value_i <- unname(
      violin_mean_values[group_name]
    )
    
    ci_lower_i <- unname(
      sig_plot_ci_lower[group_name]
    )
    
    ci_upper_i <- unname(
      sig_plot_ci_upper[group_name]
    )
    
    stars_i <- unname(
      sig_plot_stars[group_name]
    )
    
    draw_base_violin(
      values = violin_groups[[i]],
      x_center = x_i,
      mean_value = mean_value_i,
      violin_width = 0.34,
      fill_col = violin_cols[i],
      border_col = "grey35"
    )
    
    if (
      length(ci_lower_i) == 1 &&
      length(ci_upper_i) == 1 &&
      is.finite(ci_lower_i) &&
      is.finite(ci_upper_i)
    ) {
      graphics::segments(
        x0 = x_i,
        y0 = ci_lower_i,
        x1 = x_i,
        y1 = ci_upper_i,
        col = "grey15",
        lwd = 1.35
      )
      
      graphics::segments(
        x0 = x_i - 0.055,
        y0 = ci_lower_i,
        x1 = x_i + 0.055,
        y1 = ci_lower_i,
        col = "grey15",
        lwd = 1.35
      )
      
      graphics::segments(
        x0 = x_i - 0.055,
        y0 = ci_upper_i,
        x1 = x_i + 0.055,
        y1 = ci_upper_i,
        col = "grey15",
        lwd = 1.35
      )
      
      # 再绘制均值菱形，确保其位于置信区间线之上。
      if (length(mean_value_i) == 1 && is.finite(mean_value_i)) {
        graphics::points(
          x = x_i,
          y = mean_value_i,
          pch = 23,
          bg = "white",
          col = "grey20",
          cex = 1.25,
          lwd = 0.9
        )
      }
    }
    
    if (length(mean_value_i) == 1 && is.finite(mean_value_i)) {
      graphics::text(
        x = x_i + PANEL_C_MEAN_LABEL_OFFSET,
        y = mean_value_i,
        labels = sprintf("Mean = %.2f", mean_value_i),
        adj = c(0, 0.5),
        cex = 0.78,
        col = "grey15"
      )
    }
    
    if (length(stars_i) == 1 && !is.na(stars_i)) {
      graphics::text(
        x = x_i,
        y = annotation_y[i],
        labels = stars_i,
        cex = 1.10,
        font = 2,
        col = "grey15"
      )
    }
  }
  
  graphics::axis(
    side = 1,
    at = VIOLIN_X,
    labels = violin_labels,
    cex.axis = AXIS_TICK_CEX
  )
  
  graphics::title(
    main = expression(
      bold(
        "Grid-level " * XCO[2] *
          " differences with wild-cluster-bootstrap 95% confidence intervals"
      )
    ),
    adj = 0,
    cex.main = PANEL_TITLE_CEX,
    line = 1.1
  )
  
  standalone_legend_y <- sig_violin_ylim[2] +
    PANEL_C_LEGEND_Y_OFFSET * diff(sig_violin_ylim)
  
  graphics::legend(
    x = PANEL_C_LEGEND_X,
    y = standalone_legend_y,
    legend = c(
      "Mean",
      "95% wild cluster bootstrap CI",
      "Holm-adjusted bootstrap p: * <0.05, ** <0.01, *** <0.001"
    ),
    pch = c(23, NA, NA),
    pt.bg = c("white", NA, NA),
    col = c("grey20", "grey15", "grey15"),
    lty = c(NA, 1, NA),
    lwd = c(NA, 1.35, NA),
    pt.cex = 1.40,
    bty = "n",
    cex = PANEL_C_LEGEND_CEX,
    xjust = 0,
    yjust = 1,
    xpd = NA,
    x.intersp = 0.75,
    y.intersp = 0.88
  )
  
  invisible(NULL)
}

sig_violin_png <- file.path(
  OUT_DIR,
  "20_grid_level_violin_with_wild_cluster_bootstrap_significance.png"
)

sig_violin_pdf <- file.path(
  OUT_DIR,
  "20_grid_level_violin_with_wild_cluster_bootstrap_significance.pdf"
)

grDevices::png(
  filename = sig_violin_png,
  width = 10.5,
  height = 6.8,
  units = "in",
  res = 600,
  pointsize = BASE_FONT_SIZE,
  bg = "white"
)

draw_grid_significance_violin()

grDevices::dev.off()

if (capabilities("cairo")) {
  grDevices::cairo_pdf(
    filename = sig_violin_pdf,
    width = 10.5,
    height = 6.8,
    family = FIG_FONT,
    pointsize = BASE_FONT_SIZE,
    onefile = TRUE
  )
} else {
  grDevices::pdf(
    file = sig_violin_pdf,
    width = 10.5,
    height = 6.8,
    family = "Helvetica",
    pointsize = BASE_FONT_SIZE,
    useDingbats = FALSE
  )
}

draw_grid_significance_violin()

grDevices::dev.off()

# 在 RStudio 绘图窗口显示新图。
draw_grid_significance_violin()

# ------------------------------------------------------------
# 19.9 最终保存增强后的 Figure 2 A/B/C
#
# 此时 bootstrap CI 与 Holm 显著性结果均已生成，因此保存的联图
# 子图 C 包含：均值、95% CI、显著性符号及外置均值数值。
# ------------------------------------------------------------
grDevices::png(
  filename = figure2_abc_png,
  width = 13.5,
  height = 12.8,
  units = "in",
  res = 600,
  pointsize = BASE_FONT_SIZE,
  bg = "white"
)

draw_figure2_abc()

grDevices::dev.off()

open_figure2_abc_pdf(
  filename = figure2_abc_pdf
)

draw_figure2_abc()

grDevices::dev.off()

# 在 RStudio 绘图窗口显示最终增强联图。
draw_figure2_abc()

message("已保存包含显著性信息的 Figure 2 A/B/C：")
message(figure2_abc_png)
message(figure2_abc_pdf)

cat("\n新增网格级显著性输出文件：\n")
cat("17_grid_level_significance_wild_cluster_bootstrap.csv\n")
cat("18_grid_mean_difference_by_event_window.csv\n")
cat("19_grid_level_significance_t_test.csv\n")
cat("20_grid_level_violin_with_wild_cluster_bootstrap_significance.png\n")
cat("20_grid_level_violin_with_wild_cluster_bootstrap_significance.pdf\n")
cat("09_Figure2_Counterfactual_XCO2_ABC.png（增强版 Panel C）\n")
cat("09_Figure2_Counterfactual_XCO2_ABC.pdf（增强版 Panel C）\n")
cat("\n显著性解释：\n")
cat("双侧 wild cluster bootstrap p 值经 Holm 校正后 < 0.05：该窗口平均差值显著偏离 0。\n")
cat("黑色竖线为逐窗口、未进行多重比较校正的 95% bootstrap 置信区间。\n")
cat("方向性结果仅用于事先提出的 Short > 0 和 Long < 0 假设。\n")
cat("若空间相邻 gid 存在强相关，仍建议进一步采用空间区块 bootstrap。\n")
