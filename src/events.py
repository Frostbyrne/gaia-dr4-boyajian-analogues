"""Stage 3: event-level analysis of Gaia DR4 epoch photometry for refined candidates.

For each source:
  * G-band (FoV) magnitudes from positive fluxes; BP/RP likewise.
  * Baseline = median of the brightest 35% of G epochs; noise = 1.4826*MAD of those epochs.
  * A G epoch is "dimmed" if  dG > max(0.2 mag, 5 sigma).
  * Dimmed epochs are grouped into events: consecutive dimmed epochs (in time order) with no
    undimmed epoch between them.  Gaia visits come in clusters (FoV pairs ~1.8 h apart, revisits
    after days-weeks), so an event that contains epochs separated by >1.5 d is resolved over
    at least two independent visits -> genuine long-duration (>~days) dimming, not a glitch.
  * Colour confirmation: during dimmed G epochs, BP and RP (same transit) must also be fainter
    than their own baselines by >0.1 mag (rejects G-only close-pair/IPD artefacts).
Outputs one row per source with summary metrics; 'pass' flags the strict selection.
Usage: python events.py OUT.csv lc_*.parquet
"""
import sys
import numpy as np
import pandas as pd


def mags(flux):
    flux = np.asarray(flux, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        m = 25.6874 - 2.5 * np.log10(flux)  # G zero point (approx; only differences matter)
    m[~np.isfinite(m)] = np.nan
    return m


def base_noise(m):
    m = m[np.isfinite(m)]
    if len(m) < 10:
        return np.nan, np.nan
    q = np.quantile(m, 0.35)  # brightest 35%: robust even when an event covers >half the epochs
    b = m[m <= q]
    med = np.median(b)
    return med, 1.4826 * np.median(np.abs(b - med)) + 1e-4


def analyse(g):
    g = g.sort_values("g_obs_time")
    t = g.g_obs_time.to_numpy()
    G = mags(g.g_flux)
    ok = np.isfinite(t) & np.isfinite(G)
    t, G, gg = t[ok], G[ok], g[ok]
    n = len(t)
    if n < 30:
        return None
    BP = mags(gg.bp_flux)
    RP = mags(gg.rp_flux)
    b, s = base_noise(G)
    bb, _ = base_noise(BP)
    br, _ = base_noise(RP)
    thr = max(0.2, 5 * s)
    dG = G - b
    dim = dG > thr
    out = dict(source_id=int(g.source_id.iloc[0]), n=n, base_g=b, sig_g=s, n_dim=int(dim.sum()),
               f_dim=float(dim.mean()), t0=float(t.min()), t1=float(t.max()))
    # quiescent scatter outside dimmed epochs (robust)
    q = dG[~dim]
    out["quiet_rms"] = float(1.4826 * np.median(np.abs(q - np.median(q)))) if len(q) > 5 else np.nan
    out["bright_excursion"] = float(-np.min(dG))  # brightening beyond baseline (flares/outbursts)
    # events
    events = []
    i = 0
    while i < n:
        if dim[i]:
            j = i
            while j + 1 < n and dim[j + 1]:
                j += 1
            sl = slice(i, j + 1)
            prev_t = t[i - 1] if i > 0 else np.nan
            next_t = t[j + 1] if j + 1 < n else np.nan
            dbp = BP[sl] - bb
            drp = RP[sl] - br
            events.append(dict(start=t[i], end=t[j], npt=j - i + 1, depth=float(np.nanmax(dG[sl])),
                               mean_depth=float(np.nanmean(dG[sl])),
                               dbp=float(np.nanmedian(dbp)) if np.isfinite(dbp).any() else np.nan,
                               drp=float(np.nanmedian(drp)) if np.isfinite(drp).any() else np.nan,
                               n_bprp=int((np.isfinite(dbp) & np.isfinite(drp)).sum()),
                               max_lo=t[j] - t[i],  # resolved span (lower limit on duration)
                               nvisits=int(1 + (np.diff(t[sl]) > 1.5).sum()),  # distinct Gaia visits (FoV pairs merged)
                               max_hi=(next_t - prev_t) if np.isfinite(prev_t) and np.isfinite(next_t) else np.inf))
            i = j + 1
        else:
            i += 1
    out["n_events"] = len(events)
    long_ev = [e for e in events if e["nvisits"] >= 3]
    out["n_long_events"] = len(long_ev)
    if events:
        e = max(events, key=lambda e: (min(e["nvisits"], 3), e["depth"] * np.sqrt(e["npt"])))
        for k, v in e.items():
            out["ev_" + k] = v
    return out


def main():
    outf, files = sys.argv[1], sys.argv[2:]
    rows = []
    for f in files:
        d = pd.read_parquet(f)
        for sid, g in d.groupby("source_id", sort=False):
            r = analyse(g)
            if r:
                rows.append(r)
    R = pd.DataFrame(rows)
    for c in ["ev_start","ev_end","ev_npt","ev_depth","ev_mean_depth","ev_dbp","ev_drp","ev_n_bprp","ev_max_lo","ev_max_hi","ev_nvisits"]:
        if c not in R: R[c] = np.nan
    R["chroma"] = R.ev_dbp / R.ev_drp
    R["pass"] = ((R.n_long_events >= 1) & (R.ev_depth > 0.3) & (R.ev_dbp > 0.1) & (R.ev_drp > 0.1)
                 & (R.ev_n_bprp >= 2) & (R.f_dim < 0.6) & (R.quiet_rms < 0.05) & (R.bright_excursion < 0.3))
    R.to_csv(outf, index=False)
    print(len(R), "analysed;", int(R["pass"].sum()), "pass")


if __name__ == "__main__":
    main()
