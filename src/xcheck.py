"""Stage 4: independent checks for finalists.
  * CDS XMatch against SIMBAD and VSX (B/vsx/vsx) within 3 arcsec.
  * ZTF DR light curves from IRSA (nph_light_curves), 1.5 arcsec, catflags==0.
  * Plot Gaia G/BP/RP + ZTF g/r per source.
Usage: python xcheck.py finalists.csv(with source_id,ra,dec) LC_GLOB OUTDIR
"""
import sys, os, io, glob, time
import numpy as np, pandas as pd, requests
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.table import Table
import astropy.units as u

fin = pd.read_csv(sys.argv[1]); lcs = sys.argv[2]; od = sys.argv[3]
os.makedirs(od, exist_ok=True); os.makedirs(od + "/plots", exist_ok=True); os.makedirs(od + "/ztf", exist_ok=True)

def _get(url, data=None, tries=4):
    for k in range(tries):
        try:
            r = requests.post(url, data=data, timeout=90) if data else requests.get(url, timeout=90)
            if r.ok: return r.text
        except Exception as e:
            print("retry", url[:60], e)
        time.sleep(5 * (k + 1))
    return ""
def simbad(ra, dec):  # Harvard mirror (CDS Strasbourg was down 2026-12-07)
    q = (f"SELECT main_id, otype, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS sep "
         f"FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{3/3600}))=1 ORDER BY sep")
    t = _get("https://simbad.harvard.edu/simbad/sim-tap/sync", dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    d = pd.read_csv(io.StringIO(t)) if t.strip() else pd.DataFrame()
    return (d.main_id.iloc[0], d.otype.iloc[0], float(d.sep.iloc[0])) if len(d) else ("", "", np.nan)
def vsx(ra, dec):
    import json
    t = _get(f"https://vsx.aavso.org/index.php?view=api.list&ra={ra}&dec={dec}&radius={3/3600}&format=json")
    try:
        v = json.loads(t)["VSXObjects"].get("VSXObject", [])
    except Exception:
        v = []
    return (v[0]["Name"], v[0].get("VariabilityType", ""), v[0].get("Period", "")) if v else ("", "", "")
def allwise(ra, dec):
    q = (f"SELECT w1mpro,w2mpro,w3mpro,w4mpro,w1snr,w2snr,w3snr,w4snr FROM allwise_p3as_psd WHERE "
         f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{3/3600}))=1")
    t = _get("https://irsa.ipac.caltech.edu/TAP/sync", dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    d = pd.read_csv(io.StringIO(t)) if t.strip() else pd.DataFrame()
    return d.iloc[0].to_dict() if len(d) else {}
def ztf(ra, dec):
    url = ("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20{:.6f}%20{:.6f}%200.000417"
           "&BANDNAME=g,r&FORMAT=csv&BAD_CATFLAGS_MASK=32768").format(ra, dec)
    for k in range(4):
        try:
            r = requests.get(url, timeout=120)
            if r.ok: return pd.read_csv(io.StringIO(r.text))
        except Exception as e:
            print("ztf retry", e)
        time.sleep(5)
    return pd.DataFrame()

lc = pd.concat([pd.read_parquet(f) for f in glob.glob(lcs)])
lc = lc[lc.source_id.isin(fin.source_id)]
LCG = {k: v for k, v in lc.groupby("source_id")}
import json, concurrent.futures as cf
os.makedirs(od + "/meta", exist_ok=True)
def fetch(r):
    sid = int(r.source_id); zf = f"{od}/ztf/{sid}.csv"; mf = f"{od}/meta/{sid}.json"
    if os.path.exists(zf) and os.path.getsize(zf) > 1:
        z = pd.read_csv(zf)
    else:
        z = ztf(r.ra, r.dec); z.to_csv(zf, index=False)
    if os.path.exists(mf):
        meta = json.load(open(mf))
    else:
        sm = simbad(r.ra, r.dec); vx = vsx(r.ra, r.dec); aw = allwise(r.ra, r.dec)
        meta = dict(simbad_id=sm[0], simbad_otype=sm[1], simbad_sep=sm[2], vsx_name=vx[0], vsx_type=vx[1],
                    vsx_period=vx[2], **{"aw_" + k: (None if pd.isna(v) else float(v)) for k, v in aw.items()})
        json.dump(meta, open(mf, "w"))
    return r, z, meta
rows = []
with cf.ThreadPoolExecutor(6) as ex:
  for r, z, meta in ex.map(fetch, [r for _, r in fin.iterrows()]):
    sid = int(r.source_id)
    if os.path.exists(f"{od}/plots/{sid}.png") and not os.environ.get("REPLOT"):
        rows.append(dict(source_id=sid, **meta)); continue
    g = LCG.get(sid, lc.iloc[:0]).sort_values("g_obs_time")
    fig, ax = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    for band, c in (("g", "k"), ("bp", "b"), ("rp", "r")):
        f = g[band + "_flux"].to_numpy(float); t = g[band + "_obs_time"].to_numpy(float)
        ok = f > 0
        ax[0].plot(t[ok] + 2455197.5 - 2400000.5, -2.5 * np.log10(f[ok]) + {"g": 25.69, "bp": 25.34, "rp": 24.76}[band],
                   ".", color=c, ms=4, label=f"Gaia {band.upper()}")
    ax[0].invert_yaxis(); ax[0].legend(fontsize=7); ax[0].set_ylabel("mag")
    ax[0].set_title(f"Gaia DR4 {sid}  ({r.ra:.5f}, {r.dec:+.5f})  {meta.get('simbad_id','')} {meta.get('vsx_type','')}")
    zs = {}
    if len(z) and "mjd" in z:
        for fid, c in (("zg", "g"), ("zr", "r")):
            s = z[(z.filtercode == fid) & (z.catflags == 0)]
            ax[1].plot(s.mjd, s.mag, ".", color=c, ms=2, label=f"ZTF {fid}")
            if len(s) > 20:
                b = np.median(s.mag[s.mag <= s.mag.quantile(0.6)])
                zs[fid] = (len(s), float(s.mag.max() - b), float(s.mag.quantile(0.98) - b))
    ax[1].invert_yaxis(); ax[1].legend(fontsize=7); ax[1].set_xlabel("MJD"); ax[1].set_ylabel("ZTF mag")
    fig.tight_layout(); fig.savefig(f"{od}/plots/{sid}.png", dpi=90); plt.close(fig)
    rows.append(dict(source_id=sid, **meta, ztf_n_g=zs.get("zg", (0,))[0], ztf_n_r=zs.get("zr", (0,))[0],
                     ztf_dip98_g=zs.get("zg", (0, 0, np.nan))[2], ztf_dip98_r=zs.get("zr", (0, 0, np.nan))[2]))
    print(sid, zs, flush=True)
pd.DataFrame(rows).to_csv(od + "/xcheck.csv", index=False)
