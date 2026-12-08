"""Injection-recovery and false-positive test of the Boyajian-class selection (stage-1 cuts + dips.analyse).

Real Gaia DR4 epoch photometry of ordinary sources (one bulk EpochPhotometry row group, G < 17.5, >= 40 epochs).
NULL: run the full chain on the untouched light curves (false-positive rate per star).
INJECT: add N asymmetric dips at random times (Gaussian ingress of width w/2, exponential egress of e-folding w),
depth d in G, chromatic like Boyajian's star's 2017 dips (dBP = 1.3 d, dRP = 0.75 d). Recompute the stage-1
vari_summary-style statistics from the injected light curve, apply the stage-1 cuts, then dips.analyse.
Usage: python inject_boy.py ROWGROUP_FILE ROWGROUP OUT_PREFIX [NSRC]
"""
import sys, numpy as np, pandas as pd, pyarrow.parquet as pq, fsspec
from scipy.stats import skew, kurtosis
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from dips import analyse

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "bp_obs_time", "bp_flux", "rp_obs_time", "rp_flux"]


def matched(gt, g, xt, x, tol=0.01):
    """Pair G and BP/RP magnitudes from the same transit (nearest time within tol days)."""
    if len(xt) == 0: return np.array([]), np.array([])
    o = np.argsort(xt); xs = xt[o]; j = np.clip(np.searchsorted(xs, gt), 1, len(xs) - 1)
    k = np.where(np.abs(xs[j - 1] - gt) < np.abs(xs[j] - gt), j - 1, j); ok = np.abs(xs[k] - gt) < tol
    return g[ok], x[o][k][ok]


def stage1(gt, gf, bt, bf, rt, rf):
    """Stage-1 cuts recomputed from fluxes (magnitudes, like vari_summary); Pearson on transit-matched pairs."""
    gk = gf > 0; bk = np.isfinite(bf) & (bf > 0); rk = np.isfinite(rf) & (rf > 0)
    gtt, g = gt[gk], -2.5 * np.log10(gf[gk]); btt, b = bt[bk], -2.5 * np.log10(bf[bk]); rtt, r = rt[rk], -2.5 * np.log10(rf[rk])
    if len(g) < 40 or len(b) < 10 or len(r) < 10:
        return False
    rng_ = np.ptp(g); mad = np.median(np.abs(g - np.median(g)))
    g1, b1 = matched(gtt, g, btt, b); g2, r1 = matched(gtt, g, rtt, r)
    pb = np.corrcoef(g1, b1)[0, 1] if len(g1) > 5 else 0; pr = np.corrcoef(g2, r1)[0, 1] if len(g2) > 5 else 0
    sk, ku = skew(g), kurtosis(g)
    base = 0.015 < rng_ < 1.2 and rng_ > 5 * 1.4826 * mad
    return bool(base and ((sk > 1.5 and ku > 3) or (sk > 0.7 and ku > 1 and pb > 0.4)))


def profile(t, t0, w):
    x = t - t0
    return np.where(x < 0, np.exp(-0.5 * (x / (0.5 * w)) ** 2), np.exp(-x / w))


def run(src, rng, nd=0, d=0.0, w=1.0):
    gt, gf, ge = src.g_obs_time.values, src.g_flux.values.astype(float), src.g_flux_error.values.astype(float)
    bt, bf = src.bp_obs_time.values, src.bp_flux.values.astype(float)
    rt, rf = src.rp_obs_time.values, src.rp_flux.values.astype(float)
    if nd:
        t0s = rng.uniform(np.nanmin(gt), np.nanmax(gt), nd)
        dep = lambda t: sum(profile(t, t0, w) for t0 in t0s)
        gf = gf * (1 - d * np.clip(dep(gt), 0, 1)); bf = bf * (1 - 1.3 * d * np.clip(dep(bt), 0, 1))
        rf = rf * (1 - 0.75 * d * np.clip(dep(rt), 0, 1))
    s1 = stage1(gt, gf, bt, bf, rt, rf)
    r = analyse(gt, gf, ge, bt, bf, rt, rf) if s1 else None
    return s1, bool(r and r["boyajian_class"]), (r or {}).get("n_dips", 0)


if __name__ == "__main__":
    f, g, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    nsrc = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
    rng = np.random.default_rng(7)
    with fsspec.filesystem("https", block_size=8 << 20).open(BASE + f, "rb") as fh:
        T = pq.ParquetFile(fh).read_row_group(g, columns=COLS).to_pandas()
    T = T[T.g_flux > 0]
    grp = T.groupby("source_id")
    n = grp.size(); med = grp.g_flux.median(); gmag = 25.6874 - 2.5 * np.log10(med)
    ok = [s for s in n[n >= 40].index if gmag[s] < 17.5]
    rng.shuffle(ok); ok = ok[:nsrc]
    print("sources", len(ok), flush=True)
    srcs = {s: grp.get_group(s) for s in ok}
    rows = []
    for s in ok:  # null
        s1, bc, nd_ = run(srcs[s], rng)
        rows.append(dict(source_id=s, G=gmag[s], nd=0, d=0, w=0, stage1=s1, boy=bc, ndet=nd_))
    print("null: stage1 pass", np.mean([r["stage1"] for r in rows]), "boyajian-class FP", np.sum([r["boy"] for r in rows]), flush=True)
    grid = [(nd, d, w) for nd in (2, 5, 10, 20, 40) for d in (0.02, 0.05, 0.1, 0.2) for w in (1.0, 3.0, 10.0)]
    sub = ok[:200]
    for nd, d, w in grid:
        for s in sub:
            s1, bc, nd_ = run(srcs[s], rng, nd, d, w)
            rows.append(dict(source_id=s, G=gmag[s], nd=nd, d=d, w=w, stage1=s1, boy=bc, ndet=nd_))
        print(nd, d, w, np.mean([r["boy"] for r in rows[-len(sub):]]), flush=True)
    pd.DataFrame(rows).to_csv(out + ".csv", index=False)
