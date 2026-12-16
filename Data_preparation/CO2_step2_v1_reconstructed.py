"""Reconstructed Step 2 for the paper period, not the historical source file.

Export the post-interpolation XCO2 field in ppm without a count threshold.
The default output covers all source grids; --panel selects the study gids.
Example from the repository root:
python CO2_step2_v1_reconstructed.py /path/to/monthly_nc output.csv \
    --panel merged_conflict_era5_env_frp_201908_202311.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from netCDF4 import Dataset

MONTH = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
DATES = pd.period_range("2019-08", "2023-11", freq="M")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("nc_dir", type=Path)
    parser.add_argument("output", type=Path, help="New CSV; existing files are not overwritten")
    parser.add_argument("--panel", type=Path, help="Optional v1 panel for gid selection and checks only")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    gids = None
    if args.panel:
        panel = pd.read_csv(args.panel, encoding="utf-8-sig", float_precision="round_trip")
        panel = panel.set_index(["Year", "gid"])
        gids = pd.Index(sorted(panel.index.get_level_values("gid").unique()), name="gid")
        if len(gids) != 224 or not panel.index.is_unique:
            raise ValueError("Expected a unique Year-gid panel with 224 cells")
    columns = {}
    max_diff = 0.0
    for date in DATES:
        nc_path = args.nc_dir / f"oco3_monthly_{date.strftime('%Y%m')}.nc"
        with Dataset(nc_path) as ds:
            source = pd.Index(ds["gid"][:], name="gid")
            if gids is None:
                gids = source
            if not source.is_unique or (not args.panel and len(source) != len(gids)):
                raise ValueError(f"Unexpected gid set in {nc_path.name}")
            positions = source.get_indexer(gids)
            if (positions < 0).any():
                raise ValueError(f"Missing gid in {nc_path.name}")
            # Do not mask the interpolated field using local observation_count.
            values = np.ma.asarray(ds["xco2_interpolated"][:], dtype=float).filled(np.nan)[positions]
        if args.panel:
            ref = panel.loc[date.year].loc[gids, f"CO2_{date.month}"].to_numpy()
            if not np.isfinite(values).all() or not np.isfinite(ref).all():
                raise ValueError(f"Incomplete v1 study panel: {date}")
            np.testing.assert_allclose(values, ref, rtol=0, atol=1e-6, err_msg=str(date))
            max_diff = max(max_diff, float(np.max(np.abs(values - ref))))
        columns[f"{date.year % 100:02d}-{MONTH[date.month-1]}"] = values
    table = pd.DataFrame(columns, index=gids)
    table.to_csv(args.output, encoding="utf-8-sig", mode="x")
    print(f"Exported {len(gids)} cells x {len(DATES)} months. Full NetCDF precision retained.")
    if args.panel:
        print(f"Maximum absolute difference vs v1: {max_diff:.10g} ppm")


if __name__ == "__main__":
    main()
