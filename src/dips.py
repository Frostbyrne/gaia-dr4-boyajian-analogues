"""Stage 3 (Boyajian-class): find short, aperiodic, multi-band dips on an otherwise quiet Gaia DR4 light curve.

Input: long-format epoch photometry (one row per transit: g_obs_time, g_flux, g_flux_error, bp_flux, rp_flux).
Per source:
  * baseline: median flux in each band; noise sigma = max(1.4826*MAD, median per-transit error) in relative flux.
  * transits are grouped into visits (gaps > 0.5 d start a new visit; a visit is typically the two FoV
    transits 106 min apart, sometimes a few more within hours).
  * a visit is DIPPED if its median relative G flux deficit d = 1 - f/f0 exceeds max(DMIN, K*sigma/sqrt(n_visit))
    AND at least 2 transits are individually below 1 - max(DMIN, KT*sigma) (rules out single-transit outliers)
    AND BP shows a deficit > 0.5*d in the same visit (the dip is real flux loss, not a G-only artefact).
  * Boyajian-class: >= 2 dipped visits separated by > 10 d, depths between DMIN and DMAX, the dipped visits are
    < MAXFRAC of all visits (mostly quiet), and the light curve has no comparable brightenings
    (n bright visits with excess > max(DMIN, K*sigma) must be <= 1).
  * also returned: depth ratios BP/G and RP/G (chromaticity), and a periodicity score (fraction of trial
    periods 0.3-200 d for which the dipped visits could all be eclipses at one phase while no quiet visit
    falls inside that phase window); EB-like stars score high, isolated aperiodic dips score low.
"""
import numpy as np

DMIN, DMAX, K, KT, MAXFRAC = 0.008, 0.35, 4.0, 2.5, 0.25
K1, K1B, K1R = 5.0, 3.0, 2.0   # single-transit route: G, BP, RP significance


def visits(t, gap=0.5):
    o = np.argsort(t)
    cut = np.r_[0, np.nonzero(np.diff(t[o]) > gap)[0] + 1, len(t)]
    return [o[a:b] for a, b in zip(cut[:-1], cut[1:])]


def rel(f):
    f = np.asarray(f, float)
    ok = np.isfinite(f) & (f > 0)
    m = np.median(f[ok]) if ok.any() else np.nan
    return f / m, ok


def periodicity_score(tdip, tquiet, width=0.04, periods=None):
    """Fraction of trial periods for which every dipped visit lies within +-width (phase) of the first dip's phase
    and no quiet visit does. ~1/n_trials for isolated aperiodic dips; large for strictly periodic eclipses."""
    if len(tdip) < 2:
        return np.nan
    if periods is None:
        periods = np.exp(np.linspace(np.log(0.3), np.log(200.0), 20000))
    ph = lambda t: ((t[None, :] - tdip[0]) / periods[:, None]) % 1.0
    pd = ph(np.asarray(tdip)); dd = np.minimum(pd, 1 - pd)
    ok = (dd <= width).all(1)
    if len(tquiet):
        pq_ = ph(np.asarray(tquiet)); dq = np.minimum(pq_, 1 - pq_)
        ok &= ~(dq <= width).any(1)
    return ok.mean()


BAD = []   # list of (t0, t1) Gaia-time intervals masked for all stars (synchronous systematics), set by caller


def masked(t):
    t = np.asarray(t, float); m = np.zeros(len(t), bool)
    for a, b in BAD:
        m |= (t >= a) & (t < b)
    return m


def analyse(t, gf, gerr, bt, bf, rt, rf):
    t = np.asarray(t, float); gf = np.asarray(gf, float).copy(); gf[masked(t)] = np.nan
    bf = np.asarray(bf, float).copy(); bf[masked(bt)] = np.nan; rf = np.asarray(rf, float).copy(); rf[masked(rt)] = np.nan
    gr, gok = rel(gf)
    if gok.sum() < 30:
        return None
    t, gr = t[gok], gr[gok]
    ge = np.asarray(gerr, float)[gok] / np.nanmedian(np.asarray(gf, float)[gok])
    sig = max(1.4826 * np.median(np.abs(gr - 1)), np.nanmedian(ge))
    br, bok = rel(bf); bt = np.asarray(bt, float)
    rr, rok = rel(rf); rt = np.asarray(rt, float)
    bsig = 1.4826 * np.nanmedian(np.abs(br[bok] - 1)) if bok.any() else np.nan
    V = visits(t)
    dips, bright, quiet = [], 0, []
    for v in V:
        n = len(v); d = 1 - np.median(gr[v]); tv = np.median(t[v])
        thr = max(DMIN, K * sig / np.sqrt(n))
        inb = bok & (np.abs(bt - tv) < 0.3); inr = rok & (np.abs(rt - tv) < 0.3)
        db = 1 - np.median(br[inb]) if inb.any() else np.nan
        dr = 1 - np.median(rr[inr]) if inr.any() else np.nan
        rsig = 1.4826 * np.nanmedian(np.abs(rr[rok] - 1)) if rok.any() else np.nan
        two = d > thr and (1 - gr[v] > max(DMIN, KT * sig)).sum() >= 2 and np.isfinite(db) and db > 0.5 * d
        # single-transit route: the deepest transit is strongly significant in G and corroborated in BP and RP
        dmax1 = (1 - gr[v]).max()
        one = (dmax1 > max(DMIN, K1 * sig) and np.isfinite(db) and db > K1B * bsig and np.isfinite(dr) and dr > K1R * rsig)
        if (two or one) and max(d, dmax1) < DMAX:
            dips.append((tv, d if two else dmax1, db, dr, n))
            continue
        if -d > thr:
            bright += 1
        quiet.append(tv)
    res = dict(n_epochs=len(t), n_visits=len(V), sigma=sig, sigma_bp=bsig, n_dips=len(dips), n_bright=bright,
               t_dips=[round(x[0], 3) for x in dips], depths=[round(x[1], 4) for x in dips],
               depth_max=max([x[1] for x in dips], default=0.0))
    if dips:
        dg = np.array([x[1] for x in dips]); db = np.array([x[2] for x in dips]); dr = np.array([x[3] for x in dips])
        res.update(bp_over_g=float(np.nanmedian(db / dg)), rp_over_g=float(np.nanmedian(dr / dg)),
                   span_days=float(np.ptp([x[0] for x in dips])),
                   per_score=float(periodicity_score(np.array([x[0] for x in dips]), np.array(quiet))))
    base = bool(len(dips) >= 2 and res.get('span_days', 0) > 10 and len(dips) <= MAXFRAC * len(V) and bright <= 1)
    tier = None
    if base:
        dg = np.array([x[1] for x in dips])
        bpg, rpg = res['bp_over_g'], res['rp_over_g']
        chrom = bool(np.isfinite(bpg) and np.isfinite(rpg) and 0.3 <= rpg <= 1.3 and 0.8 <= bpg <= 2.5 and bpg >= rpg)
        signif = bool(dg.max() > 6 * sig)
        cv = float(np.std(dg) / np.mean(dg))
        eb_like = bool((len(dg) >= 3 and cv < 0.15) or (len(dg) == 2 and cv < 0.05))
        res.update(chromatic_ok=chrom, signif_ok=signif, depth_cv=cv, eb_like=eb_like)
        if chrom and signif and not eb_like:
            tier = 'A'
        elif chrom and signif:
            tier = 'B'
    res['tier'] = tier
    res['boyajian_class'] = tier == 'A'
    return res


if __name__ == "__main__":
    import sys, json, pyarrow.parquet as pq
    d = pq.read_table(sys.argv[1]).to_pandas()
    for sid, g in d.groupby("source_id"):
        r = analyse(g.g_obs_time, g.g_flux, g.g_flux_error, g.bp_obs_time, g.bp_flux, g.rp_obs_time, g.rp_flux)
        print(sid, json.dumps(r))
