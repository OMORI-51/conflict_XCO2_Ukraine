"""Table S9: spatial block validation of the original ordinary kriging procedure."""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsqr
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("XCO2_DATA_DIR", ROOT.parent / "external_data")) / "S5"
OUT = ROOT / "results" / "Kriging"


def partition(xy, layout, month):
    """One shifted, rotated 200-km grid per layout; monthly whole-block folds."""
    rng = np.random.default_rng(20261103 + layout * 7919)
    angle = rng.uniform(0, np.pi)
    rot = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    cell = np.floor((xy @ rot.T + rng.uniform(0, 200000, 2)) / 200000).astype(int)
    blocks = cell[:, 0] * 10000 + cell[:, 1]
    ids, key, counts = np.unique(blocks, return_inverse=True, return_counts=True)
    rng = np.random.default_rng(20261103 + int(month) + layout * 7919)
    order = np.lexsort((rng.random(len(ids)), -counts))
    totals = np.zeros(min(5, len(ids)))
    fold = np.empty(len(ids), int)
    for j in order:
        choice = rng.choice(np.flatnonzero(totals == totals.min()))
        fold[j] = choice
        totals[choice] += counts[j]
    return blocks, fold[key]


def verify_folds(cache, archive, months):
    gids, ua, xy = cache["gid"], cache["ua"], cache["xy"]
    if archive.duplicated(["month", "job", "gid"]).any() or not pd.Index(gids).is_unique:
        raise ValueError("Duplicate validation keys")
    np.testing.assert_array_equal(months.month, pd.period_range(
        "2019-08", "2023-11", freq="M").strftime("%Y%m").astype(int))
    grouped = archive.groupby(["month", "job"])
    for info in months.itertuples():
        m = info.month
        k = cache[f"k{m}"]
        local = ua[k]
        if local.sum() != info.ukraine_observed or len(k) != info.global_observed:
            raise ValueError(f"Support mismatch: {m}")
        if not local.any():
            continue
        occupied = []
        for layout in range(3):
            g = grouped.get_group((m, f"spatial200_r{layout}")).set_index("gid")
            g = g.loc[gids[k[local]]]
            blocks, folds = partition(xy[k[local]], layout, m)
            occupied.append(len(np.unique(blocks)))
            np.testing.assert_array_equal(g.block, blocks)
            np.testing.assert_array_equal(g.fold, folds)
            np.testing.assert_allclose(g.observed, cache[f"y{m}"][local], rtol=0, atol=1e-9)
            np.testing.assert_array_equal(g.foreign_train_n, len(k) - local.sum())
            np.testing.assert_array_equal(g.global_train_n, len(k) - np.bincount(folds)[folds])
        if min(occupied) != info.min_occupied_blocks_across_repeats:
            raise ValueError(f"Occupied-block count differs: {m}")
    if len(archive) != 3 * 6232:
        raise ValueError("Unexpected validation sample")
    eligible = (months.ukraine_observed >= 30) & (months.min_occupied_blocks_across_repeats >= 5)
    np.testing.assert_array_equal(eligible, months.basic_support)
    return months.loc[eligible, "month"]


def load_solver():
    """Load optional numerical dependencies only for actual training-fold refits."""
    import time
    from numba import njit, prange
    from scipy.linalg import cho_factor, cho_solve
    from pykrige.core import _calculate_variogram_model
    from pykrige.variogram_models import spherical_variogram_model

    @njit(parallel=True, cache=False)
    def distance_bounds(d,idx):
        n=len(idx)
        lows=np.full(n,np.inf); highs=np.zeros(n)
        for i in prange(n):
            lo=np.inf; hi=0.
            for j in range(i):
                v=d[idx[i],idx[j]]
                lo=min(lo,v); hi=max(hi,v)
            lows[i]=lo; highs[i]=hi
        return np.min(lows),np.max(highs)

    @njit(parallel=True, cache=False)
    def variogram_sums(d,idx,y,dmin,dmax):
        n=len(idx); width=(dmax-dmin)/6
        counts=np.zeros((n,6)); ds=np.zeros((n,6)); gs=np.zeros((n,6))
        for i in prange(n):
            for j in range(i):
                v=d[idx[i],idx[j]]
                k=min(5,max(0,int((v-dmin)/width)))
                # Match PyKrige's lower-inclusive, upper-exclusive equal-width bins.
                while k>0 and v<dmin+k*width:
                    k-=1
                while k<5 and v>=dmin+(k+1)*width:
                    k+=1
                delta=y[idx[i]]-y[idx[j]]
                counts[i,k]+=1
                ds[i,k]+=v
                gs[i,k]+=.5*delta*delta
        return counts.sum(axis=0),ds.sum(axis=0),gs.sum(axis=0)

    def fit_variogram(d,idx,y):
        lo,hi=distance_bounds(d,idx)
        if not hi>lo:
            raise ValueError('Degenerate interpoint distances')
        n,ds,gs=variogram_sums(d,idx,y,lo,hi)
        good=n>0; lags=ds[good]/n[good]; sv=gs[good]/n[good]
        if len(lags)<3 or np.max(sv)<=0:
            raise ValueError('Insufficient variogram information')
        params=_calculate_variogram_model(lags,sv,'spherical',spherical_variogram_model,False)
        return params,lags,sv,n[good]

    @njit(parallel=True, cache=False)
    def covariance_matrix(d,idx,p,out):
        n=len(idx); psill,rg,nugget=p
        for i in prange(n):
            out[i,i]=psill+nugget
            for j in range(i):
                u=d[idx[i],idx[j]]/rg
                v=psill*(1.-1.5*u+.5*u*u*u) if u<1 else 0.
                out[i,j]=out[j,i]=v

    @njit(parallel=True, cache=False)
    def cross_covariance(d,test,train,p):
        out=np.empty((len(test),len(train)))
        psill,rg,nugget=p
        for i in prange(len(test)):
            for j in range(len(train)):
                v=d[test[i],train[j]]
                u=v/rg
                out[i,j]=psill*(1.-1.5*u+.5*u*u*u) if u<1 else 0.
                if v<=1e-10:
                    out[i,j]=psill+nugget
        return out

    def krige(d,train,test,y,variance_sample,check_residual=False):
        """Full-data ordinary kriging, algebraically equivalent to PyKrige OK."""
        t=time.perf_counter()
        p,lags,sv,pairn=fit_variogram(d,train,y)
        tfit=time.perf_counter()-t
        c=np.empty((len(train),len(train)),order='F')
        covariance_matrix(d,train,p,c)
        centered=y[train]-y[train].mean()
        factor=cho_factor(c,lower=True,overwrite_a=True,check_finite=False)
        solved=cho_solve(factor,np.c_[np.ones(len(train)),centered],check_finite=False)
        q=solved[:,0]; denom=float(q.sum())
        offset=float(solved[:,1].sum()/denom)
        alpha=solved[:,1]-offset*q
        mu=float(y[train].mean()+offset)
        cross=cross_covariance(d,test,train,p)
        pred=mu+cross@alpha
        var=np.full(len(test),np.nan)
        if len(variance_sample):
            cv=cross[variance_sample]
            temp=cho_solve(factor,cv.T,check_finite=False)
            vs=p[0]+p[2]-np.einsum('ij,ji->i',cv,temp)+(1-cv@q)**2/denom
            if np.min(vs)<-1e-6:
                raise ArithmeticError(f'Negative predictive variance: {np.min(vs)}')
            var[variance_sample]=np.maximum(vs,0.)
        meta=dict(psill=float(p[0]),range_degrees=float(p[1]),nugget=float(p[2]),
                  first_lag_degrees=float(lags[0]),
                  variogram_fit_seconds=tfit,total_seconds=time.perf_counter()-t,
                  lags=lags.tolist(),semivariance=sv.tolist(),pair_count=pairn.tolist())
        return pred,var,meta
    return krige


def refit(cache, sample, single):
    """Refit on the complement of each fold, retaining all non-Ukrainian observations."""
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    krige = load_solver()
    from threadpoolctl import threadpool_limits

    rows = []
    if single:
        m, layout, fold = single
        sample = sample.loc[(sample.month == m) & (sample.job == f"spatial200_r{layout}")
                            & (sample.fold == fold)]
        if sample.empty:
            raise ValueError("No eligible records for this month, layout and fold")
    coords, gids = cache["coords"], cache["gid"]
    for m, batch in sample.groupby("month"):
        print(f"Refitting {m}", flush=True)
        k, y = cache[f"k{m}"], cache[f"y{m}"]
        distances = cdist(coords[k], coords[k])
        for _, fold in batch.groupby(["job", "fold"]):
            test = pd.Index(gids[k]).get_indexer(fold.gid)
            train = np.flatnonzero(~np.isin(gids[k], fold.gid))
            if (test < 0).any() or len(train) + len(test) != len(k):
                raise ValueError("Invalid training/holdout split")
            with threadpool_limits(limits=4):
                predicted, _, _ = krige(distances, train, test, y, np.empty(0, int))
            rows.append(fold.assign(refitted=predicted))
        del distances
    result = pd.concat(rows).sort_index()
    err = np.abs(result.refitted - result.kriging_original)
    print(f"Refitted {len(result)} predictions, maximum discrepancy {err.max():.4g} ppm")
    result.to_csv(OUT / ("refit_one.csv" if single else "refit_all.csv"), index=False)
    np.testing.assert_allclose(result.refitted, result.kriging_original, rtol=0, atol=1e-6)
    return result.assign(kriging_original=result.refitted)


def score(g, layout):
    n, cells, months = len(g), g.gid.nunique(), g.month.nunique()
    if (n, cells, months) != (6189, 296, 40):
        raise ValueError("Unexpected Table S9 cohort")
    # Absorb cell and year-month effects separately from each of the two series.
    i, j = pd.factorize(g.gid)[0], pd.factorize(g.month)[0] + cells
    design = csr_matrix((np.ones(2*n), (np.tile(np.arange(n), 2), np.r_[i, j])))
    z = g[["observed", "kriging_original"]].to_numpy()
    resid = z - z.mean(axis=0)
    for col in (0, 1):
        fit = lsqr(design, resid[:, col], atol=1e-14, btol=1e-14)
        if fit[1] not in (1, 2):
            raise ArithmeticError("Fixed-effect projection did not converge")
        resid[:, col] -= design @ fit[0]

    def rmse(v):
        return np.sqrt(np.mean((v[:, 1] - v[:, 0]) ** 2))

    return dict(partition=layout, n=n, grids=cells, months=months, raw_rmse=rmse(z),
                raw_correlation=np.corrcoef(z.T)[0, 1], residual_rmse=rmse(resid))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--refit", nargs=3, type=int, metavar=("YYYYMM", "LAYOUT", "FOLD"))
    group.add_argument("--refit-all", action="store_true")
    args = parser.parse_args()
    if not (DATA / "global_monthly_inputs.npz").is_file():
        raise FileNotFoundError(f"Missing S5 inputs in {DATA}. See README.md for XCO2_DATA_DIR.")
    OUT.mkdir(exist_ok=True, parents=True)
    archive = pd.read_csv(DATA / "original_oof.csv.gz")
    months = pd.read_csv(DATA / "month_support.csv")
    with np.load(DATA / "global_monthly_inputs.npz") as cache:
        eligible = verify_folds(cache, archive, months)
        sample = archive[archive.month.isin(eligible)]
        if args.refit or args.refit_all:
            sample = refit(cache, sample, args.refit)
            if args.refit:
                return
    table = pd.DataFrame([score(sample[sample.job == f"spatial200_r{i}"], i) for i in range(3)])
    table.to_csv(OUT / "Table_S9.csv", index=False)
    print(table.to_string(index=False))
    print("Spatial partitions and folds verified. Table S9:", OUT / "Table_S9.csv")


if __name__ == "__main__":
    main()
