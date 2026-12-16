"""Production OCO-3 aggregation and interpolation for the v1 XCO2 panel.

Port of CO2_step1.py. Defaults cover the paper period only. The optional
spatial holdout analysis is separate and must not use these filled targets.
"""
import argparse
import numpy as np
import xarray as xr
import pandas as pd
import geopandas as gpd
from pykrige.ok import OrdinaryKriging
from scipy.interpolate import griddata
import matplotlib.pyplot as plt
from pathlib import Path
import warnings
import os
from shapely.geometry import Point
from tqdm import tqdm
import time

ROOT = Path(__file__).resolve().parents[1]
EXTERNAL = Path(os.environ.get("XCO2_DATA_DIR", ROOT.parent / "external_data"))


# 2. 加载PRIO-GRID
def load_prio_grid(prio_grid_path):
    """加载PRIO-GRID并提取网格信息"""
    print(f"加载PRIO-GRID: {prio_grid_path}")
    prio_grid = gpd.read_file(prio_grid_path)
    if not prio_grid["gid"].is_unique or prio_grid["gid"].isna().any():
        raise ValueError("PRIO-GRID requires unique, nonmissing gids.")
    if prio_grid.crs is None or not prio_grid.crs.is_geographic:
        raise ValueError("Use the original geographic longitude/latitude PRIO-GRID layer.")

    # 提取网格中心点
    prio_grid['center'] = prio_grid.geometry.centroid
    prio_grid['lon'] = prio_grid.center.x
    prio_grid['lat'] = prio_grid.center.y

    # 创建网格ID到索引的映射
    grid_id_to_idx = {gid: idx for idx, gid in enumerate(prio_grid['gid'])}

    # 创建空间索引以提高性能
    prio_grid.sindex

    return prio_grid, grid_id_to_idx


# 3. 定义处理函数
def process_daily_file(file_path):
    """处理单日OCO-3文件，返回网格化数据"""
    with xr.open_dataset(file_path) as ds:
        # 应用质量筛选 (quality_flag == 0)
        valid_mask = ds['xco2_quality_flag'] == 0
        valid_data = ds.where(valid_mask, drop=True)

        # 提取有效数据
        lats_daily = valid_data['latitude'].values
        lons_daily = valid_data['longitude'].values
        xco2_daily = valid_data['xco2'].values

        # 如果没有有效数据
        if len(xco2_daily) == 0:
            # print(f"警告: {file_path.name} 没有有效数据点")
            return None, None

        # 创建网格累加器
        grid_sum = np.zeros(n_grids)
        grid_count = np.zeros(n_grids)

        # 使用空间索引提高性能
        for lat, lon, xco2 in zip(lats_daily, lons_daily, xco2_daily):
            point = Point(lon, lat)

            # 使用空间索引查找可能的匹配
            possible_matches = list(prio_grid.sindex.intersection(point.bounds))
            if not possible_matches:
                continue

            # 精确匹配
            for idx in possible_matches:
                row = prio_grid.iloc[idx]
                if row.geometry.contains(point):
                    grid_id = row['gid']
                    grid_idx = grid_id_to_idx[grid_id]

                    # 累加
                    grid_sum[grid_idx] += xco2
                    grid_count[grid_idx] += 1
                    break

        # 计算日平均 (避免除以零)
        daily_avg = np.full_like(grid_sum, np.nan)
        valid_cells = grid_count > 0
        daily_avg[valid_cells] = grid_sum[valid_cells] / grid_count[valid_cells]

        return daily_avg, grid_count

def find_daily_file(year, month, day):
    """查找指定日期的数据文件"""
    # 尝试两种可能的文件名格式
    patterns = [
        f"oco3_LtCO2_{str(year)[2:]}{month:02d}{day:02d}_*.nc4",  # 年份后两位
        f"oco3_LtCO2_{year}{month:02d}{day:02d}_*.nc4"  # 完整年份
    ]

    matches = [p for pattern in patterns for p in DATA_DIR.glob(pattern)]
    if len(matches) > 1:
        raise ValueError(f"Multiple input files for one day: {matches}")
    return matches[0] if matches else None


def aggregate_monthly_data(year, month):
    """聚合一个月的数据"""
    # 初始化月累加器
    monthly_weighted_sum = np.zeros(n_grids)
    monthly_total_weight = np.zeros(n_grids)

    # 获取该月所有天数
    days_in_month = pd.Period(f"{year}-{month:02d}").days_in_month
    files_found = 0

    # 使用tqdm显示进度
    for day in tqdm(range(1, days_in_month + 1), desc=f"处理 {year}-{month:02d}"):
        file_path = find_daily_file(year, month, day)

        if file_path is None:
            # print(f"未找到 {year}-{month:02d}-{day:02d} 的数据文件")
            continue

        # print(f"处理: {file_path.name}")
        daily_avg, daily_count = process_daily_file(file_path)

        if daily_avg is None:
            continue

        # 累加到月数据 (使用观测次数作为权重)
        valid_mask = ~np.isnan(daily_avg)
        monthly_weighted_sum[valid_mask] += daily_avg[valid_mask] * daily_count[valid_mask]
        monthly_total_weight[valid_mask] += daily_count[valid_mask]
        files_found += 1

    if files_found == 0:
        print(f"警告: {year}-{month:02d} 没有找到任何有效数据文件")
        return None, None

    # 计算月平均
    monthly_avg = np.full_like(monthly_weighted_sum, np.nan)
    valid_cells = monthly_total_weight > 0
    monthly_avg[valid_cells] = monthly_weighted_sum[valid_cells] / monthly_total_weight[valid_cells]

    return monthly_avg, monthly_total_weight


def kriging_interpolation(data, prio_grid):
    """使用Kriging插值填补缺失值"""
    # 检查是否有有效数据
    if np.all(np.isnan(data)):
        # print("警告：没有有效数据点进行插值")
        # 返回全NaN数组和零方差
        return np.full_like(data, np.nan), np.zeros_like(data), "no_observations"

    # 准备已知点数据
    known_points = []
    known_values = []

    for idx, row in prio_grid.iterrows():
        if not np.isnan(data[idx]):
            known_points.append([row['lon'], row['lat']])
            known_values.append(data[idx])

    if not known_points:
        # print("警告：没有有效数据点进行插值")
        return np.full_like(data, np.nan), np.zeros_like(data), "no_observations"

    known_points = np.array(known_points)
    known_values = np.array(known_values)

    try:
        # 创建Kriging模型
        OK = OrdinaryKriging(
            known_points[:, 0],  # 经度
            known_points[:, 1],  # 纬度
            known_values,
            variogram_model='spherical',
            nlags=6, weight=False, coordinates_type="euclidean", exact_values=True,
            verbose=False,
            enable_plotting=False
        )

        # 准备插值点 (所有PRIO-GRID中心点)
        grid_points = np.array([[row['lon'], row['lat']] for _, row in prio_grid.iterrows()])

        # 执行插值
        interpolated, variance = OK.execute('points', grid_points[:, 0], grid_points[:, 1])

        return interpolated, variance, "ordinary_kriging"

    except Exception as e:
        warnings.warn(f"Kriging failed; using historical nearest-neighbor fallback: {e}")
        result = simple_interpolation(data, prio_grid)
        return result, np.zeros_like(data), "nearest_fallback"


def simple_interpolation(data, prio_grid):
    """简单插值后备方案"""
    # 准备已知点
    known_points = []
    known_values = []

    for idx, row in prio_grid.iterrows():
        if not np.isnan(data[idx]):
            known_points.append([row['lon'], row['lat']])
            known_values.append(data[idx])

    if not known_points:
        return np.full(len(prio_grid), np.nan)

    known_points = np.array(known_points)
    known_values = np.array(known_values)

    # 准备插值点
    grid_points = np.array([[row['lon'], row['lat']] for _, row in prio_grid.iterrows()])

    # 执行最近邻插值
    interpolated = griddata(
        known_points, known_values, grid_points,
        method='nearest'
    )

    return interpolated


# 4. 主处理流程
def process_month(year, month):
    """处理单个月份数据"""
    print(f"\n开始处理 {year}-{month:02d}")
    start_time = time.time()

    # 步骤1: 聚合月数据
    monthly_avg, monthly_count = aggregate_monthly_data(year, month)

    if monthly_avg is None:
        method = "no_observations"
        print(f"警告: {year}-{month:02d} 没有有效数据，创建空数据集")
        # 创建全NaN的数据集
        ds_month = xr.Dataset(
            {
                "xco2": (["gid"], np.full(n_grids, np.nan)),
                "observation_count": (["gid"], np.zeros(n_grids)),
                "xco2_interpolated": (["gid"], np.full(n_grids, np.nan)),
                "kriging_variance": (["gid"], np.zeros(n_grids))
            },
            coords={
                "gid": prio_grid['gid'].values
            }
        )
    else:
        # 创建xarray数据集
        ds_month = xr.Dataset(
            {
                "xco2": (["gid"], monthly_avg),
                "observation_count": (["gid"], monthly_count)
            },
            coords={
                "gid": prio_grid['gid'].values
            }
        )

        # 步骤2: Kriging插值
        # print("执行Kriging插值...")
        interpolated, variance, method = kriging_interpolation(monthly_avg, prio_grid)

        # 添加到数据集
        ds_month["xco2_interpolated"] = (["gid"], interpolated)
        ds_month["kriging_variance"] = (["gid"], variance)

    # 保存结果
    output_file = OUTPUT_DIR / f"oco3_monthly_{year}{month:02d}.nc"
    ds_month.attrs["interpolation_method"] = method
    ds_month.to_netcdf(output_file, mode="w", engine="netcdf4")
    print(f"{year}-{month:02d}: {method}")

    elapsed = time.time() - start_time
    print(f"已保存: {output_file} [耗时: {elapsed:.2f}秒]")

    return ds_month


def visualize_results(ds_month, prio_grid, year, month):
    """可视化结果"""
    # 合并数据到GeoDataFrame
    result_gdf = prio_grid.copy()
    result_gdf['xco2'] = ds_month['xco2'].values
    result_gdf['xco2_interpolated'] = ds_month['xco2_interpolated'].values
    result_gdf['observation_count'] = ds_month['observation_count'].values
    result_gdf['kriging_variance'] = ds_month['kriging_variance'].values

    # 创建绘图
    fig, axes = plt.subplots(2, 2, figsize=(20, 15))
    fig.suptitle(f"OCO-3 XCO2 月平均 - {year}-{month:02d}", fontsize=16)

    # 原始月平均XCO2
    result_gdf.plot(column='xco2', cmap='viridis', ax=axes[0, 0], legend=True,
                    legend_kwds={'label': "XCO2 (ppm)", 'orientation': "horizontal"})
    axes[0, 0].set_title("原始月平均XCO2")
    axes[0, 0].axis('off')

    # Kriging插值后
    result_gdf.plot(column='xco2_interpolated', cmap='viridis', ax=axes[0, 1], legend=True,
                    legend_kwds={'label': "XCO2 (ppm)", 'orientation': "horizontal"})
    axes[0, 1].set_title("Kriging插值后")
    axes[0, 1].axis('off')

    # 观测次数
    result_gdf.plot(column='observation_count', cmap='plasma', ax=axes[1, 0], legend=True,
                    legend_kwds={'label': "观测次数", 'orientation': "horizontal"})
    axes[1, 0].set_title("观测次数")
    axes[1, 0].axis('off')

    # Kriging方差
    result_gdf.plot(column='kriging_variance', cmap='hot', ax=axes[1, 1], legend=True,
                    legend_kwds={'label': "Kriging方差", 'orientation': "horizontal"})
    axes[1, 1].set_title("Kriging方差")
    axes[1, 1].axis('off')

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(OUTPUT_DIR / f"oco3_{year}{month:02d}_results.png")
    plt.close(fig)  # 关闭图形以释放内存


# 5. 执行处理 - 支持时间范围和进度条
def process_time_range(start_year, start_month, end_year, end_month, visualize=False):
    """
    处理指定时间范围内的所有月份数据

    参数:
    start_year: 起始年份
    start_month: 起始月份
    end_year: 结束年份
    end_month: 结束月份
    visualize: 是否可视化结果
    """
    # 生成所有月份列表
    dates = []
    year = start_year
    month = start_month

    while (year < end_year) or (year == end_year and month <= end_month):
        dates.append((year, month))

        # 下一个月
        month += 1
        if month > 12:
            month = 1
            year += 1

    total_months = len(dates)
    print(f"准备处理 {total_months} 个月份的数据: {start_year}-{start_month:02d} 到 {end_year}-{end_month:02d}")

    for year, month in dates:
        target = OUTPUT_DIR / f"oco3_monthly_{year}{month:02d}.nc"
        if target.exists():
            raise FileExistsError(f"Refusing to replace {target}; use a new --output-dir.")

    for i, (year, month) in enumerate(tqdm(dates, desc="处理月份", unit="月")):
        ds_month = process_month(year, month)
        if visualize and not np.all(np.isnan(ds_month.xco2.values)):
            visualize_results(ds_month, prio_grid, year, month)

        # 每处理10个月份输出一次进度
        if (i + 1) % 10 == 0:
            print(f"已完成 {i + 1}/{total_months} 个月份 ({((i + 1) / total_months) * 100:.1f}%)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--daily-dir", type=Path, default=EXTERNAL / "CO2/OCO-3")
    parser.add_argument("--grid", type=Path, default=EXTERNAL / "shp/PRIO-GRID/PRIO-GRID.shp")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/OCO3_monthly")
    parser.add_argument("--start", default="2019-08", metavar="YYYY-MM")
    parser.add_argument("--end", default="2023-11", metavar="YYYY-MM")
    parser.add_argument("--visualize", action="store_true")
    args = parser.parse_args()
    start, end = pd.Period(args.start, freq="M"), pd.Period(args.end, freq="M")
    if start > end:
        parser.error("--start must be no later than --end")
    DATA_DIR, OUTPUT_DIR = args.daily_dir, args.output_dir
    if not any(DATA_DIR.glob("oco3_LtCO2_*.nc4")):
        parser.error(f"No OCO-3 Lite files in {DATA_DIR}")
    if not args.grid.is_file():
        parser.error(f"PRIO-GRID shapefile not found: {args.grid}")
    prio_grid, grid_id_to_idx = load_prio_grid(args.grid)
    n_grids = len(prio_grid)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    process_time_range(start.year, start.month, end.year, end.month, args.visualize)
