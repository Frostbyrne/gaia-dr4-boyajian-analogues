"""Stage 2: extract Gaia DR4 epoch photometry for candidate source_ids via HTTP range reads
of only the needed row groups / columns of the bulk EpochPhotometry parquet files.
Usage: python extract_lc.py CANDS.txt INDEX.tsv SHARD NSHARDS OUT.parquet"""
import sys, bisect, time
import numpy as np, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc, fsspec
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "g_mag", "bp_obs_time", "bp_flux", "bp_flux_error",
        "bp_mag", "rp_obs_time", "rp_flux", "rp_flux_error", "rp_mag", "transit_acq_flags", "transit_proc_flags", "g_n_obs"]
cands, idxf, shard, nsh, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
ids = np.array(sorted(int(l) for l in open(cands) if l.strip()), dtype=np.int64)
idx = []
for l in open(idxf):
    f, g, lo, hi, n = l.split("\t"); idx.append((int(lo), int(hi), f, int(g)))
idx.sort()
need = {}
for lo, hi, f, g in idx:
    a = np.searchsorted(ids, lo); b = np.searchsorted(ids, hi, side="right")
    if b > a: need[(f, g)] = ids[a:b]
keys = sorted(need)[shard::nsh]
print("row groups total", len(need), "mine", len(keys), flush=True)
import concurrent.futures as cf
def work(key):
    f, g = key
    fs = fsspec.filesystem("https", block_size=8 << 20)
    for k in range(6):
        try:
            with fs.open(BASE + f, "rb") as fh:
                t = pq.ParquetFile(fh).read_row_group(g, columns=COLS)
            return t.filter(pc.is_in(t["source_id"], value_set=pa.array(need[(f, g)])))
        except Exception as e:
            print("retry", f, g, e, flush=True); time.sleep(10 * (k + 1))
    print("FAILED", f, g, flush=True)
    return None
tabs = []
with cf.ThreadPoolExecutor(8) as ex:
    for i, s in enumerate(ex.map(work, keys)):
        if s is not None: tabs.append(s)
        if i % 20 == 0: print(i, len(keys), flush=True)
pq.write_table(pa.concat_tables(tabs) if tabs else pa.table({c: [] for c in COLS}), out)
