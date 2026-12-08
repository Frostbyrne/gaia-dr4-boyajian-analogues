"""Build source_id -> (file,row_group) index for Gaia DR4 EpochPhotometry from remote parquet footers."""
import sys, struct, urllib.request, io, time, concurrent.futures as cf
import pyarrow.parquet as pq
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
sizes, shard, nsh, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
files = [(l.split()[0][2:], int(l.split()[1])) for l in open(sizes) if l.strip()][shard::nsh]
def rng(url, a, b):
    for k in range(6):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"})
            with urllib.request.urlopen(req, timeout=120) as r: return r.read()
        except Exception as e:
            time.sleep(5 * (k + 1))
    raise RuntimeError(url)
def foot(fs):
    f, size = fs
    url = BASE + f
    tail = rng(url, size - 8, size - 1)
    flen = struct.unpack("<i", tail[:4])[0]
    blob = rng(url, size - 8 - flen, size - 1)
    md = pq.read_metadata(io.BytesIO(b"\0" * 0 + blob)) if False else None
    # reconstruct a fake file: pad so offsets don't matter for metadata parsing
    md = pq.ParquetFile(io.BytesIO(b"PAR1" + blob)).metadata
    rows = []
    for g in range(md.num_row_groups):
        rg = md.row_group(g); c = rg.column(1).statistics
        rows.append(f"{f}\t{g}\t{c.min}\t{c.max}\t{rg.num_rows}")
    return rows
with cf.ThreadPoolExecutor(16) as ex, open(out, "w") as o:
    for rows in ex.map(foot, files):
        o.write("\n".join(rows) + "\n")
