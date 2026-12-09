"""Re-query VSX (and the ASAS-SN variable catalogue II/366) via the Harvard VizieR mirror for every cached candidate,
because the AAVSO VSX API began returning a bot-verification page mid-run (silently empty results)."""
import sys, os, json, glob, time, io, requests, pandas as pd, concurrent.futures as cf
XD = sys.argv[1]; S = pd.read_csv(sys.argv[2])[["source_id", "ra", "dec"]].drop_duplicates("source_id")
def viz(src, ra, dec, cols):
    url = f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={src}&-c={ra}%20{dec:+}&-c.rs=3&-out={cols}&-sort=_r"
    for k in range(5):
        try:
            r = requests.get(url, timeout=60)
            if r.ok and "Human Verification" not in r.text:
                lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
                if len(lines) <= 3: return None
                return [x.strip() for x in lines[3].split("\t")]
        except Exception as e:
            pass
        time.sleep(3 * (k + 1))
    raise RuntimeError("vizier failed " + url)
def work(r):
    f = f"{XD}/meta/{int(r.source_id)}.json"
    if not os.path.exists(f): return None
    m = json.load(open(f))
    v = viz("B/vsx/vsx", r.ra, r.dec, "Name,Type,Period")
    a = viz("II/366/catalog", r.ra, r.dec, "ID,Type")
    m["vsx_name"], m["vsx_type"], m["vsx_period"] = (v + ["", "", ""])[:3] if v else ("", "", "")
    m["asassn_id"], m["asassn_type"] = (a + ["", ""])[:2] if a else ("", "")
    m["vsx_source"] = "vizier.cfa.harvard.edu B/vsx/vsx"
    json.dump(m, open(f, "w")); return int(r.source_id), m["vsx_type"], m["asassn_type"]
n = 0
with cf.ThreadPoolExecutor(4) as ex:
    for res in ex.map(work, [r for r in S.itertuples()]):
        n += 1
        if res and (res[1] or res[2]): print(res, flush=True)
print("done", n)
