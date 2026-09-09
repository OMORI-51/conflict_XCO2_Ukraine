import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.lines import Line2D

# =============================================================================
# 1. 路径设置
# =============================================================================

INPUT_CSV = Path(
    "D:\\data\\ACLED\\results_SAR_window_z0908knn5_residual\\ONLY_conflict_window_SAR_impacts.csv"
)

OUTPUT_DIR = Path("D:/data/image/results_SAR_forest_3")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_PNG = OUTPUT_DIR / "Figure_SAR_Impact_Decomposition_ln_conflict_deaths_bootstrap_mean.png"
OUTPUT_PDF = OUTPUT_DIR / "Figure_SAR_Impact_Decomposition_ln_conflict_deaths_bootstrap_mean.pdf"


# =============================================================================
# 2. 读取数据
# =============================================================================

df = pd.read_csv(INPUT_CSV)

required_cols = [
    "exposure_base",
    "effect_type",
    "estimate",
    "boot_mean",
    "boot_low",
    "boot_high",
    "conflict_window"
]

missing = [c for c in required_cols if c not in df.columns]

if missing:
    raise ValueError(
        f"CSV 缺少必要字段: {missing}\n"
        f"请确认 bootstrap 输出中包含 boot_mean。"
    )


# 只保留冲突死亡人数对数结果

plot_df = df[
    df["exposure_base"] == "ln_conflict_deaths"
].copy()

if plot_df.empty:
    raise ValueError(
        "没有找到 exposure_base == 'ln_conflict_deaths' 的结果。"
    )


# 数值转换

for col in [
    "estimate",
    "boot_mean",
    "boot_low",
    "boot_high"
]:
    plot_df[col] = pd.to_numeric(
        plot_df[col],
        errors="coerce"
    )


plot_df = plot_df.dropna(
    subset=[
        "boot_mean",
        "boot_low",
        "boot_high"
    ]
)


# =============================================================================
# 3. 设置顺序和标签
# =============================================================================

window_order = [
    "short_L0_L3",
    "medium_L4_L7",
    "long_L8_L12"
]


window_labels = {
    "short_L0_L3": "Short-term\n0–3 months",
    "medium_L4_L7": "Medium-term\n4–7 months",
    "long_L8_L12": "Long-term\n8–12 months"
}


effect_order = [
    "direct",
    "indirect",
    "total"
]


effect_labels = {
    "direct": "Direct",
    "indirect": "Indirect",
    "total": "Total"
}


effect_colors = {
    "direct": "#0072B2",
    "indirect": "#E69F00",
    "total": "#009E73"
}


effect_markers = {
    "direct": "o",
    "indirect": "s",
    "total": "^"
}


plot_df["conflict_window"] = pd.Categorical(
    plot_df["conflict_window"],
    categories=window_order,
    ordered=True
)


plot_df["effect_type"] = pd.Categorical(
    plot_df["effect_type"],
    categories=effect_order,
    ordered=True
)


plot_df = plot_df.sort_values(
    [
        "conflict_window",
        "effect_type"
    ]
).reset_index(drop=True)



# =============================================================================
# 4. 构建 y 轴位置
# =============================================================================

base_y = {
    "short_L0_L3": 2,
    "medium_L4_L7": 1,
    "long_L8_L12": 0
}


offset_y = {
    "direct": 0.25,
    "indirect": 0.00,
    "total": -0.25
}


plot_df["y"] = plot_df.apply(
    lambda r:
        base_y[r["conflict_window"]]
        +
        offset_y[r["effect_type"]],
    axis=1
)



# =============================================================================
# 5. 绘图参数
# =============================================================================

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 9.5,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})


fig, ax = plt.subplots(
    figsize=(8.4, 5.1),
    facecolor="white"
)



# =============================================================================
# 6. 极浅灰色分组背景
# =============================================================================

for i, w in enumerate(window_order):

    y0 = base_y[w]

    if i % 2 == 0:

        ax.axhspan(
            y0 - 0.42,
            y0 + 0.42,
            color="#000000",
            alpha=0.045,
            zorder=0
        )



# =============================================================================
# 7. 绘制森林图
# 点 = bootstrap mean
# 横线 = 95% bootstrap percentile CI
# =============================================================================

cap_height = 0.045


for _, row in plot_df.iterrows():

    effect = str(row["effect_type"])


    # 修改点估计：
    # bootstrap median --> bootstrap mean

    x = row["boot_mean"]

    y = row["y"]

    low = row["boot_low"]

    high = row["boot_high"]


    color = effect_colors[effect]

    marker = effect_markers[effect]


    # CI 横线

    ax.hlines(
        y=y,
        xmin=low,
        xmax=high,
        color=color,
        linewidth=1.9,
        alpha=0.95,
        zorder=2
    )


    # 左端 cap

    ax.vlines(
        x=low,
        ymin=y-cap_height,
        ymax=y+cap_height,
        color=color,
        linewidth=1.5,
        alpha=0.95,
        zorder=2
    )


    # 右端 cap

    ax.vlines(
        x=high,
        ymin=y-cap_height,
        ymax=y+cap_height,
        color=color,
        linewidth=1.5,
        alpha=0.95,
        zorder=2
    )


    # bootstrap mean 点

    ax.scatter(
        x,
        y,
        s=48,
        marker=marker,
        color=color,
        edgecolor="white",
        linewidth=0.7,
        zorder=3
    )



# =============================================================================
# 8. 零线与网格线
# =============================================================================

ax.axvline(
    0,
    color="#333333",
    linestyle="--",
    linewidth=1.3,
    zorder=1
)


ax.grid(
    axis="x",
    linestyle=":",
    linewidth=0.6,
    color="#D0D0D0",
    alpha=0.8
)


ax.grid(
    axis="y",
    linestyle="",
    alpha=0
)



# =============================================================================
# 9. 坐标轴设置
# =============================================================================

ax.set_yticks(
    [
        base_y[w]
        for w in window_order
    ]
)


ax.set_yticklabels(
    [
        window_labels[w]
        for w in window_order
    ],
    fontsize=9.5
)


ax.set_ylabel(
    "Exposure window",
    fontsize=10,
    labelpad=8
)


ax.set_xlabel(
    "Impact on XCO$_2$ (ppm)",
    fontsize=10,
    labelpad=8
)



# 修改：
# boot_median --> boot_mean

xmin_data = np.nanmin(
    [
        plot_df["boot_low"].min(),
        plot_df["boot_mean"].min()
    ]
)


xmax_data = np.nanmax(
    [
        plot_df["boot_high"].max(),
        plot_df["boot_mean"].max()
    ]
)


max_abs = max(
    abs(xmin_data),
    abs(xmax_data)
)


xlim = np.ceil(
    (max_abs * 1.15) / 0.01
) * 0.01


ax.set_xlim(
    -xlim,
    xlim
)



step = 0.05 if xlim > 0.12 else 0.02


ticks = np.arange(
    -np.ceil(xlim / step) * step,
    np.ceil(xlim / step) * step + step / 2,
    step
)


ticks = ticks[
    (ticks >= -xlim - 1e-9)
    &
    (ticks <= xlim + 1e-9)
]


ax.set_xticks(ticks)


ax.set_ylim(
    -0.55,
    2.55
)


ax.spines["top"].set_visible(False)

ax.spines["right"].set_visible(False)


ax.tick_params(
    axis="both",
    labelsize=9
)



# =============================================================================
# 10. 图例
# =============================================================================

legend_handles = [

    Line2D(
        [0],
        [0],
        marker=effect_markers[e],
        color=effect_colors[e],
        markerfacecolor=effect_colors[e],
        markeredgecolor="white",
        markeredgewidth=0.7,
        linestyle="-",
        linewidth=1.8,
        markersize=6.5,
        label=effect_labels[e]
    )

    for e in effect_order
]


ax.legend(
    handles=legend_handles,
    frameon=False,
    ncol=3,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.02),
    fontsize=9,
    handlelength=1.8,
    columnspacing=1.8,
    handletextpad=0.6
)



# =============================================================================
# 11. 保存
# =============================================================================

plt.tight_layout(
    rect=[0, 0, 1, 0.96]
)


plt.savefig(
    OUTPUT_PNG,
    dpi=600,
    bbox_inches="tight",
    pad_inches=0.12,
    facecolor="white"
)


plt.savefig(
    OUTPUT_PDF,
    bbox_inches="tight",
    pad_inches=0.12,
    facecolor="white"
)


plt.show()


print(
    f"PNG saved to: {OUTPUT_PNG}"
)

print(
    f"PDF saved to: {OUTPUT_PDF}"
)



# =============================================================================
# 12. 输出检查数据
# =============================================================================

cols_to_print = [

    "conflict_window",

    "effect_type",

    "estimate",

    "boot_mean",

    "boot_low",

    "boot_high"

]


if "boot_sig" in plot_df.columns:

    cols_to_print.append(
        "boot_sig"
    )


if "ci_excludes_zero" in plot_df.columns:

    cols_to_print.append(
        "ci_excludes_zero"
    )


print(
    plot_df[cols_to_print]
)