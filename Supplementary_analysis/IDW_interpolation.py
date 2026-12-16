"""Monthly IDW predictions for S5.2, using great-circle distances and p = 1."""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("XCO2_DATA_DIR", ROOT.parent / "external_data")) / "S5"
OUT = ROOT / "results" / "IDW"
RADIUS_KM = 6371.0088
METHODS = {6: "idw_k06_p1", 12: "idw_k12_p1"}


def predict(xyz, sources, values, targets, k):
    # Query each k separately to retain the original ordering at distance ties.
    chord, near = cKDTree(xyz[sources]).query(xyz[targets], k=k, workers=1)
    km = 2 * RADIUS_KM * np.arcsin(np.clip(chord / 2, 0, 1))
    weights = 1 / np.maximum(km, 1e-9)
    pred = (weights * values[near]).sum(axis=1) / weights.sum(axis=1)
    exact = chord[:, 0] <= 1e-12
    pred[exact] = values[near[exact, 0]]
    seen = np.isin(targets, sources)
    if not np.array_equal(exact, seen) or not np.array_equal(sources[near[seen, 0]], targets[seen]):
        raise ValueError("Inconsistent observed-cell mapping")
    if not np.isfinite(pred).all():
        raise ArithmeticError("Invalid IDW prediction")
    return pred


def main():
    if not (DATA / "global_monthly_inputs.npz").is_file():
        raise FileNotFoundError(f"Missing S5 input in {DATA}. See README.md for XCO2_DATA_DIR.")
    panel = pd.read_csv(ROOT / "merged_conflict_era5_env_frp_201908_202311.csv", usecols=["gid", "Year"])
    v2 = pd.read_csv(Path(__file__).parent / "data" / "merged_conflict_era5_env_frp_201908_202311_v2.csv",
                     usecols=lambda c: c in ("gid", "Year") or c.startswith("CO2_"))
    ids = np.sort(panel.gid.unique())
    keys = pd.MultiIndex.from_product([ids, range(2019, 2024)], names=["gid", "Year"])
    for wide in (panel, v2):
        actual = wide.set_index(["gid", "Year"]).index
        if not actual.is_unique or len(actual) != len(keys) or not actual.isin(keys).all():
            raise ValueError("Unexpected gid-year keys")
    if "CO2_11" not in v2:
        v2["CO2_11"] = np.nan  # No November observations in this product.
    observed = v2.set_index(["Year", "gid"]).sort_index()
    months = pd.period_range("2019-08", "2023-11", freq="M").strftime("%Y%m")
    with np.load(DATA / "global_monthly_inputs.npz") as cache:
        index = pd.Index(cache["gid"])
        targets = index.get_indexer(ids)
        if len(ids) != 224 or np.any(targets < 0) or not cache["ua"][targets].all():
            raise ValueError("Unexpected target cells")
        lon, lat = np.deg2rad(cache["coords"].T)
        xyz = np.c_[np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]
        rows, audit = [], []
        for m in months:
            sources = cache["k" + m]
            values = cache["y" + m]
            if len(sources) <= 12 or len(sources) != len(values) or not np.isfinite(values).all():
                raise ValueError(f"Invalid global observations: {m}")
            # Equal coverage does not imply equal concentration products.
            monthly = pd.Series(values, index=index[sources]).reindex(ids)
            response = observed.loc[int(m[:4]), f"CO2_{int(m[4:])}"].reindex(ids)
            np.testing.assert_array_equal(monthly.notna(), response.notna())
            delta = (monthly - response).abs().dropna()
            audit.append(dict(month=m, common_observed=len(delta), mean_abs_diff_ppm=delta.mean(),
                              max_abs_diff_ppm=delta.max()))
            frame = pd.DataFrame({"gid": ids, "month": int(m)})
            for k, method in METHODS.items():
                frame[method] = predict(xyz, sources, values, targets, k)
            rows.append(frame)
    predictions = pd.concat(rows, ignore_index=True)
    if len(predictions) != 11648 or predictions.duplicated(["gid", "month"]).any():
        raise ValueError("Unexpected regression panel keys")
    OUT.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(audit).to_csv(OUT / "training_vs_v2.csv", index=False)
    predictions.to_csv(OUT / "idw_panel.csv", index=False)
    print("IDW: 52 months x 224 cells. SAR input:", OUT / "idw_panel.csv")


if __name__ == "__main__":
    main()
