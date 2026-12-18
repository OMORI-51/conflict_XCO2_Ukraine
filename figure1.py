import os
import pandas as pd
import geopandas as gpd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from matplotlib.colors import ListedColormap, LogNorm
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch


# =============================================================================
# 1. 路径设置
# =============================================================================

ROOT = Path(__file__).resolve().parent
EXTERNAL = Path(os.environ.get("XCO2_DATA_DIR", ROOT.parent / "external_data"))
UKRAINE_SHP = EXTERNAL / "shp/Ukraine/gadm41_UKR_0.shp"
PRIO_GRID_SHP = EXTERNAL / "shp/PRIO-GRID/PRIO-GRID.shp"
UCDP_DATA_PATH = EXTERNAL / "UCDP/ged251-csv/GEDEvent_v25_1.csv"

# Panel C 的月度死亡人数数据
PANEL_CSV = ROOT / "merged_conflict_era5_env_frp_201908_202311.csv"

OUTPUT_DIR = ROOT / "results/Figure1"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 2. 参数设置
# =============================================================================

WAR_START = pd.Timestamp("2022-02-01")

CITY_LABELS = {
    "Kyiv": (30.5146821, 50.4353132),
    "Kharkiv": (36.2480789, 50.0019288),
    "Donetsk": (37.8280342, 48.0019475),
    "Luhansk": (39.3343843, 48.5697602),
    "Zaporizhzhia": (35.1748628, 47.8592430),
    "Kherson": (32.6006649, 46.6325372)
}

periods = {
    "(a) Before the full-scale war (2019.08–2022.01)": (
        "2019-08-01",
        "2022-01-31"
    ),
    "(b) During the full-scale war (2022.02–2023.11)": (
        "2022-02-01",
        "2023-11-30"
    )
}


# =============================================================================
# 3. 图形样式
# =============================================================================

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})


# =============================================================================
# 4. 读取乌克兰边界与 UCDP 数据
# =============================================================================

ukraine = gpd.read_file(UKRAINE_SHP)

if ukraine.crs is None:
    raise ValueError("乌克兰边界 shp 文件缺少坐标系信息。")

ukraine = ukraine.to_crs(epsg=4326)

ucdp = pd.read_csv(UCDP_DATA_PATH)

required_cols = ["country", "date_start", "latitude", "longitude", "best"]
missing_cols = [col for col in required_cols if col not in ucdp.columns]

if missing_cols:
    raise ValueError(f"UCDP 数据缺少字段: {missing_cols}")

ucdp = ucdp[ucdp["country"] == "Ukraine"].copy()

ucdp["date_start"] = pd.to_datetime(
    ucdp["date_start"],
    errors="coerce"
)

ucdp["latitude"] = pd.to_numeric(
    ucdp["latitude"],
    errors="coerce"
)

ucdp["longitude"] = pd.to_numeric(
    ucdp["longitude"],
    errors="coerce"
)

ucdp["best"] = pd.to_numeric(
    ucdp["best"],
    errors="coerce"
).fillna(0)

ucdp = ucdp.dropna(
    subset=["date_start", "latitude", "longitude"]
)

gdf = gpd.GeoDataFrame(
    ucdp,
    geometry=gpd.points_from_xy(
        ucdp["longitude"],
        ucdp["latitude"]
    ),
    crs="EPSG:4326"
)

gdf = gpd.sjoin(
    gdf,
    ukraine[["geometry"]],
    how="inner",
    predicate="within"
)

gdf = gdf.drop(
    columns=["index_right"],
    errors="ignore"
)


# =============================================================================
# 5. 投影转换
# =============================================================================

ukraine_m = ukraine.to_crs(epsg=3857)
gdf_m = gdf.to_crs(epsg=3857)


# =============================================================================
# 6. 读取并裁剪 PRIO 格网
# =============================================================================

prio_grid = gpd.read_file(PRIO_GRID_SHP)

if prio_grid.crs is None:
    raise ValueError("PRIO-GRID shp 文件缺少坐标系信息。")

prio_grid = prio_grid.to_crs(epsg=3857)

grid_ukraine = gpd.clip(
    prio_grid,
    ukraine_m
).copy()

if grid_ukraine.empty:
    raise ValueError(
        "PRIO 格网与乌克兰边界没有相交区域，请检查路径或坐标系。"
    )

grid_ukraine = grid_ukraine.reset_index(drop=True)
grid_ukraine["grid_id"] = grid_ukraine.index


# =============================================================================
# 7. 绘图范围与城市坐标
# =============================================================================

minx, miny, maxx, maxy = ukraine_m.total_bounds

pad_x = (maxx - minx) * 0.035
pad_y = (maxy - miny) * 0.035

xmin = minx - pad_x
xmax = maxx + pad_x
ymin = miny - pad_y
ymax = maxy + pad_y

city_df = pd.DataFrame({
    "city": list(CITY_LABELS.keys()),
    "lon": [coord[0] for coord in CITY_LABELS.values()],
    "lat": [coord[1] for coord in CITY_LABELS.values()]
})

city_gdf = gpd.GeoDataFrame(
    city_df,
    geometry=gpd.points_from_xy(
        city_df["lon"],
        city_df["lat"]
    ),
    crs="EPSG:4326"
).to_crs(epsg=3857)


# =============================================================================
# 8. 按 PRIO 格网汇总 UCDP 冲突死亡人数
# =============================================================================

grid_results = {}

for label, (start, end) in periods.items():

    subset = gdf_m[
        (gdf_m["date_start"] >= pd.Timestamp(start))
        &
        (gdf_m["date_start"] <= pd.Timestamp(end))
    ].copy()

    joined = gpd.sjoin(
        subset[["best", "geometry"]],
        grid_ukraine[["grid_id", "geometry"]],
        how="left",
        predicate="within"
    )

    fatalities_by_grid = (
        joined.groupby("grid_id", dropna=True)["best"]
        .sum()
        .rename("fatalities")
        .reset_index()
    )

    grid_map = grid_ukraine.merge(
        fatalities_by_grid,
        on="grid_id",
        how="left"
    )

    grid_map["fatalities"] = grid_map["fatalities"].fillna(0)

    print(f"\n{label}")
    print(f"  Events: {len(subset):,}")
    print(f"  Total fatalities: {subset['best'].sum():,.0f}")
    print(
        f"  Active PRIO cells: "
        f"{(grid_map['fatalities'] > 0).sum():,}"
    )

    grid_results[label] = grid_map


# =============================================================================
# 9. A/B 图统一色阶
# =============================================================================

all_values = np.concatenate([
    result.loc[
        result["fatalities"] > 0,
        "fatalities"
    ].values
    for result in grid_results.values()
])

if len(all_values) == 0:
    raise ValueError("两个时期均未匹配到含死亡人数的 PRIO 格网。")

vmin = 1
vmax = max(np.nanpercentile(all_values, 99), 1)

# 可替换为 plt.cm.YlOrBr.copy()，使高值为深棕色而非深红色
cmap = ListedColormap(plt.cm.YlOrRd(np.linspace(0.20, 1, 256)))

# LogNorm masks zero. Give it a separate colour, not the colour of one death.
ZERO_COLOR = "#fff9e9"
cmap.set_bad(ZERO_COLOR)
norm = LogNorm(vmin=vmin, vmax=vmax, clip=False)


# =============================================================================
# 10. 构建 Panel C：月度冲突死亡人数
# =============================================================================

panel_df = pd.read_csv(PANEL_CSV)

if "Year" not in panel_df.columns:
    raise ValueError("Panel CSV 中缺少 Year 字段。")

records = []

for _, row in panel_df.iterrows():

    year = int(row["Year"])

    for month in range(1, 13):

        if year == 2019 and month < 8:
            continue

        if year == 2023 and month > 11:
            continue

        death_col = f"ConflictDeaths_{month}"

        if death_col not in panel_df.columns:
            continue

        records.append({
            "date": pd.Timestamp(
                year=year,
                month=month,
                day=1
            ),
            "conflict_deaths": row[death_col]
        })

long_df = pd.DataFrame(records)

if long_df.empty:
    raise ValueError(
        "未能从 Panel CSV 提取 ConflictDeaths 月度数据。"
    )

long_df["conflict_deaths"] = pd.to_numeric(
    long_df["conflict_deaths"],
    errors="coerce"
).fillna(0)

monthly = (
    long_df.groupby("date")
    .agg(
        conflict_deaths=("conflict_deaths", "sum")
    )
    .reset_index()
    .sort_values("date")
)

full_months = pd.DataFrame({
    "date": pd.date_range(
        start="2019-08-01",
        end="2023-11-01",
        freq="MS"
    )
})

monthly = full_months.merge(
    monthly,
    on="date",
    how="left"
)

monthly["conflict_deaths"] = monthly["conflict_deaths"].fillna(0)

monthly["conflict_deaths_ln"] = np.log1p(
    monthly["conflict_deaths"]
)

# 使用自然对数转换，与主回归中的 log1p(ConflictDeaths) 保持一致：
# ln(1 + national monthly conflict-related fatalities)

# =============================================================================
# 10b. Figure 1 summary statistics for the Results section
# =============================================================================

# 注意：
# - 地图统计基于 grid_results，即 UCDP-GED 的 best fatalities；
# - 月度统计基于 PANEL_CSV 中的 ConflictDeaths。
# 若希望 Figure 1 三个 panel 完全使用同一来源，
# 请确认 PANEL_CSV 中的 ConflictDeaths 也来自 UCDP-GED。

period_labels = list(periods.keys())

if len(period_labels) != 2:
    raise ValueError("periods 必须恰好包含战前和战后两个时期。")

pre_label = period_labels[0]
post_label = period_labels[1]


# -----------------------------------------------------------------------------
# A/B 地图统计：活跃格网、累计死亡、最高单格网死亡
# -----------------------------------------------------------------------------
map_summary_records = []

for label in [pre_label, post_label]:

    grid_map = grid_results[label].copy()

    if "fatalities" not in grid_map.columns:
        raise ValueError(f"{label} 的 grid_results 中缺少 fatalities 字段。")

    fatalities = pd.to_numeric(
        grid_map["fatalities"],
        errors="coerce"
    ).fillna(0)

    active_cells = int((fatalities > 0).sum())
    total_fatalities = float(fatalities.sum())
    max_cell_fatalities = float(fatalities.max())

    map_summary_records.append({
        "period": label,
        "n_active_grid_cells": active_cells,
        "total_fatalities": total_fatalities,
        "max_fatalities_in_one_grid_cell": max_cell_fatalities
    })

map_summary = pd.DataFrame(map_summary_records)


# -----------------------------------------------------------------------------
# C 月度死亡统计：战前/战后中位数，以及战后峰值月份
# -----------------------------------------------------------------------------
monthly_stats = monthly.copy()

monthly_stats["date"] = pd.to_datetime(monthly_stats["date"])
monthly_stats["conflict_deaths"] = pd.to_numeric(
    monthly_stats["conflict_deaths"],
    errors="coerce"
).fillna(0)

monthly_pre = monthly_stats.loc[
    monthly_stats["date"] < WAR_START
].copy()

monthly_post = monthly_stats.loc[
    monthly_stats["date"] >= WAR_START
].copy()

if monthly_pre.empty:
    raise ValueError("战前月度死亡序列为空，请检查 WAR_START 或 monthly 数据。")

if monthly_post.empty:
    raise ValueError("战后月度死亡序列为空，请检查 WAR_START 或 monthly 数据。")

post_peak_idx = monthly_post["conflict_deaths"].idxmax()
post_peak_row = monthly_post.loc[post_peak_idx]

monthly_summary = pd.DataFrame([{
    "pre_period": "2019-08 to 2022-01",
    "post_period": "2022-02 to 2023-11",

    "pre_n_months": int(len(monthly_pre)),
    "post_n_months": int(len(monthly_post)),

    "pre_total_monthly_deaths": float(
        monthly_pre["conflict_deaths"].sum()
    ),
    "post_total_monthly_deaths": float(
        monthly_post["conflict_deaths"].sum()
    ),

    "pre_median_monthly_deaths": float(
        monthly_pre["conflict_deaths"].median()
    ),
    "post_median_monthly_deaths": float(
        monthly_post["conflict_deaths"].median()
    ),

    "pre_mean_monthly_deaths": float(
        monthly_pre["conflict_deaths"].mean()
    ),
    "post_mean_monthly_deaths": float(
        monthly_post["conflict_deaths"].mean()
    ),

    "post_peak_monthly_deaths": float(
        post_peak_row["conflict_deaths"]
    ),
    "post_peak_month": post_peak_row["date"].strftime("%Y-%m")
}])


# -----------------------------------------------------------------------------
# 输出与保存
# -----------------------------------------------------------------------------
print("\n" + "=" * 70)
print("Figure 1 spatial summary: UCDP-GED fatalities by PRIO-GRID cell")
print("=" * 70)
print(
    map_summary.to_string(
        index=False,
        formatters={
            "total_fatalities": "{:,.0f}".format,
            "max_fatalities_in_one_grid_cell": "{:,.0f}".format
        }
    )
)

print("\n" + "=" * 70)
print("Figure 1 temporal summary: monthly conflict-related deaths")
print("=" * 70)
print(
    monthly_summary.to_string(
        index=False,
        formatters={
            "pre_total_monthly_deaths": "{:,.0f}".format,
            "post_total_monthly_deaths": "{:,.0f}".format,
            "pre_median_monthly_deaths": "{:,.1f}".format,
            "post_median_monthly_deaths": "{:,.1f}".format,
            "pre_mean_monthly_deaths": "{:,.1f}".format,
            "post_mean_monthly_deaths": "{:,.1f}".format,
            "post_peak_monthly_deaths": "{:,.0f}".format
        }
    )
)

map_summary.to_csv(
    OUTPUT_DIR / "Figure1_spatial_fatality_summary.csv",
    index=False,
    encoding="utf-8-sig"
)

monthly_summary.to_csv(
    OUTPUT_DIR / "Figure1_monthly_fatality_summary.csv",
    index=False,
    encoding="utf-8-sig"
)

print("\nSaved:")
print(OUTPUT_DIR / "Figure1_spatial_fatality_summary.csv")
print(OUTPUT_DIR / "Figure1_monthly_fatality_summary.csv")
# =============================================================================
# 11. 图形布局：A/B 在上，C 在下
# =============================================================================

fig = plt.figure(
    figsize=(13.5, 10.8),
    facecolor="white"
)

gs = fig.add_gridspec(
    2,
    2,
    height_ratios=[1.10, 0.78],
    hspace=0.45,
    wspace=0.04
)

ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[1, :])


# =============================================================================
# 12. Panels A-B：PRIO 格网死亡人数地图
# =============================================================================

for ax, (label, grid_map) in zip(
    [ax_a, ax_b],
    grid_results.items()
):

    ax.set_facecolor("white")

    grid_map.plot(
        column="fatalities",
        ax=ax,
        cmap=cmap,
        norm=norm,
        edgecolor="#ECE7D8",
        linewidth=0.08,
        zorder=1
    )

    ukraine_m.boundary.plot(
        ax=ax,
        color="#3A3A3A",
        linewidth=0.60,
        zorder=4
    )

    for _, row in city_gdf.iterrows():

        x = row.geometry.x
        y = row.geometry.y

        ax.scatter(
            x,
            y,
            s=9,
            color="#555555",
            zorder=5
        )

        ax.text(
            x + 16000,
            y + 10000,
            row["city"],
            fontsize=7.2,
            color="#555555",
            ha="left",
            va="center",
            zorder=6
        )

    ax.set_title(
        label,
        fontsize=12.5,
        fontweight="bold",
        loc="left",
        pad=8
    )

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal")
    ax.set_axis_off()


# =============================================================================
# 13. A/B 色带
# =============================================================================

sm = ScalarMappable(
    norm=norm,
    cmap=cmap
)

sm.set_array([])

cbar_ax = fig.add_axes([
    0.30,
    0.505,
    0.40,
    0.018
])

cbar = fig.colorbar(
    sm,
    cax=cbar_ax,
    orientation="horizontal",
    extend="max" if all_values.max() > vmax else "neither"
)

cbar.set_label(
    "Conflict fatalities per PRIO-GRID cell "
    "(UCDP best estimate)",
    fontsize=9.5,
    labelpad=3
)

ticks = [n for n in (1, 3, 10, 30, 100, 300, 1000, 3000, 10000, 30000)
         if n <= vmax]
cbar.set_ticks(ticks, labels=[f"{n:,}" for n in ticks])
cbar.minorticks_off()
cbar.ax.legend(
    handles=[Patch(facecolor=ZERO_COLOR, edgecolor="#cabe9c", linewidth=0.5,
                   label="0 fatalities")],
    loc="center right", bbox_to_anchor=(-0.06, 0.5), frameon=False,
    fontsize=8.5, borderaxespad=0
)
cbar.ax.tick_params(labelsize=8.5)


# =============================================================================
# 14. Panel C：月度冲突死亡人数
# =============================================================================

ax_c.bar(
    monthly["date"],
    monthly["conflict_deaths_ln"],
    width=24,
    color="#A34A4A",
    alpha=0.88
)

ax_c.axvline(
    WAR_START,
    color="#222222",
    linestyle="--",
    linewidth=1.1
)

ax_c.set_ylabel(
    r"$\ln(\mathrm{fatalities}+1)$",
    fontsize=10,
    labelpad=7
)

ax_c.set_title(
    "(c) Monthly conflict-related deaths",
    fontsize=12.5,
    fontweight="bold",
    loc="left",
    pad=8
)

ax_c.grid(
    axis="y",
    linestyle="--",
    linewidth=0.6,
    alpha=0.25
)

ax_c.spines["top"].set_visible(False)
ax_c.spines["right"].set_visible(False)

ax_c.tick_params(
    axis="both",
    labelsize=9
)

ymax_c = ax_c.get_ylim()[1]

ax_c.annotate(
    "Feb 2022",
    xy=(WAR_START, ymax_c),
    xytext=(8, -8),
    textcoords="offset points",
    fontsize=9,
    color="#222222",
    ha="left",
    va="top"
)


# =============================================================================
# 15. Panel C 横轴
# =============================================================================

xticks = pd.date_range(
    start="2019-08-01",
    end="2023-11-01",
    freq="12MS"
)

ax_c.set_xticks(xticks)

ax_c.set_xticklabels(
    [date.strftime("%Y-%m") for date in xticks],
    fontsize=9,
    rotation=0
)

ax_c.set_xlim(
    pd.Timestamp("2019-08-01"),
    pd.Timestamp("2023-11-01")
)

ax_c.set_xlabel(
    "Month",
    fontsize=10
)


# =============================================================================
# 16. 调整版式与保存
# =============================================================================

plt.subplots_adjust(
    left=0.04,
    right=0.98,
    top=0.93,
    bottom=0.09
)

png_path = OUTPUT_DIR / (
    "Figure_1_log_ivory.png"
)

pdf_path = OUTPUT_DIR / (
    "Figure_1_log_ivory.pdf"
)

plt.savefig(
    png_path,
    dpi=600,
    bbox_inches="tight",
    facecolor="white"
)

plt.savefig(
    pdf_path,
    bbox_inches="tight",
    facecolor="white"
)

plt.show()

print(f"\nPNG saved to: {png_path}")
print(f"PDF saved to: {pdf_path}")
