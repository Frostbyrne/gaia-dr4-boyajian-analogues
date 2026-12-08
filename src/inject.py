"""Injection-recovery test of the full selection (stage-1 A/B cuts + refine + event detection).

Real Gaia DR4 epoch photometry of ordinary sources (one bulk row group) receives synthetic
trapezoidal dimming events (10% ingress/egress), with chromatic depths dBP=1.2*d, dRP=0.85*d
(ISM-like dust; the G depth is d). The vari_summary statistics used in stage 1 are recomputed
from the injected light curve (skewness, range, Abbe, Pearson G-BP/G-RP of magnitudes),
then the A/B cuts, refine cuts and events.analyse() are applied.
Usage: python inject.py ROWGROUP_FILE ROWGROUP OUT.csv [NSRC]
"""
import sys, numpy as np, pandas as pd, pyarrow.parquet as pq, fsspec
from scipy.stats import skew, kurtosis
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from events import analyse

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "bp_obs_time", "bp_flux", "rp_obs_time", "rp_flux"]
f, g, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
nsrc = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
rng = np.random.default_rng(42)
with fsspec.filesystem("https", block_size=8 << 20).open(BASE + f, "rb") as fh:
    T = pq.ParquetFile(fh).read_row_group(g, columns=COLS).to_pandas()
T = T[(T.g_flux > 0)]
grp = T.groupby("source_id")
ok = grp.size()
ok = ok[ok >= 40].index
med = grp.g_flux.median()
gmag = 25.6874 - 2.5 * np.log10(med)
ok = [s for s in ok if gmag[s] < 19.0]
rng.shuffle(ok); ok = ok[:nsrc]
print("sources", len(ok), flush=True)

def stats(d):
    m = 25.6874 - 2.5 * np.log10(d.g_flux.values)
    bp = -2.5 * np.log10(d.bp_flux.values); rp = -2.5 * np.log10(d.rp_flux.values)
    good = np.isfinite(m)
    m_ = m[good]
    n = len(m_)
    ab = (np.sum(np.diff(m_) ** 2) / (2 * (n - 1))) / (np.var(m_, ddof=1) + 1e-12)
    pb = np.isfinite(bp) & good; pr = np.isfinite(rp) & good
    pear = lambda a, b: np.corrcoef(a, b)[0, 1] if len(a) > 5 and np.std(a) > 0 and np.std(b) > 0 else np.nan
    return dict(n=n, rng=np.ptp(m_), sk=skew(m_), ku=kurtosis(m_), abbe=ab, pgb=pear(m[pb], bp[pb]),
                pgr=pear(m[pr], rp[pr]), nbp=int(pb.sum()), nrp=int(pr.sum()),
                col=np.nanmedian(bp[pb]) - np.nanmedian(rp[pr]) + (25.3385 - 24.7479))

rows = []
for k, sid in enumerate(ok):
    d0 = grp.get_group(sid).sort_values("g_obs_time")
    t = d0.g_obs_time.values
    for depth in (0.0, 0.3, 0.5, 1.0, 2.0):  # depth 0 = control (false-positive rate)
        for dur in (10, 30, 100, 300, 1000):
            d = d0.copy()
            t0 = rng.uniform(t.min() - 0.5 * dur, t.max() - 0.5 * dur)
            def prof(tt, dd):
                x = (tt - t0) / dur
                ing = 0.1
                p = np.clip(np.minimum(x / ing, (1 - x) / ing), 0, 1)
                p[(x < 0) | (x > 1)] = 0
                return 10 ** (-0.4 * dd * p)
            d["g_flux"] = d.g_flux * prof(d.g_obs_time.values, depth)
            d["bp_flux"] = d.bp_flux * prof(d.bp_obs_time.values, 1.2 * depth)
            d["rp_flux"] = d.rp_flux * prof(d.rp_obs_time.values, 0.85 * depth)
            tg = d.g_obs_time.values
            n_in = int(((tg >= t0 + 0.1 * dur) & (tg <= t0 + 0.9 * dur)).sum())  # epochs at full depth
            s = stats(d)
            A = (s["n"] >= 30) & (s["nbp"] >= 15) & (s["nrp"] >= 15) & (s["sk"] > 1.5) & (s["rng"] > 0.3) \
                & (s["abbe"] < 0.6) & (s["pgb"] > 0.5) & (s["pgr"] > 0.5)
            B = (s["n"] >= 30) & (s["rng"] > 0.8) & (s["abbe"] < 0.2) & (s["pgb"] > 0.5) & (s["pgr"] > 0.5) \
                & (s["sk"] > -0.5) & ((s["col"] < 2.5) | (s["ku"] < -1.75))
            d["bp_obs_time"] = d.g_obs_time  # events.analyse uses per-row BP/RP fluxes
            r = analyse(d.assign(source_id=sid))
            ev = False
            if r is not None and r.get("n_events", 0):
                ev = (r["n_long_events"] >= 1) & (r.get("ev_depth", 0) > 0.3) & (r.get("ev_dbp", 0) > 0.1) & \
                     (r.get("ev_drp", 0) > 0.1) & (r.get("ev_n_bprp", 0) >= 2) & (r["f_dim"] < 0.6) & \
                     (r["quiet_rms"] < 0.05) & (r["bright_excursion"] < 0.3)
            rows.append(dict(source_id=sid, gmag=gmag[sid], depth=depth, dur=dur, n_in=n_in, selA=bool(A), selB=bool(B),
                             event_pass=bool(ev), recovered=bool((A or B) and ev)))
    if k % 200 == 0:
        print(k, flush=True)
R = pd.DataFrame(rows); R.to_csv(out, index=False)
print("control false-positive rate:", R[R.depth == 0].drop_duplicates("source_id").recovered.mean())
R2 = R[(R.n_in >= 3) & (R.depth > 0)]
print("recovery (events with >=3 Gaia epochs in event) by depth x duration:")
print(R2.pivot_table(index="depth", columns="dur", values="recovered", aggfunc="mean").round(2).to_string())
print("by G mag (depth>=0.5, dur>=30):")
q = R2[(R2.depth >= 0.5) & (R2.dur >= 30)]
print(q.groupby(pd.cut(q.gmag, [8, 13, 15, 17, 18, 19])).recovered.mean().round(2).to_string())
