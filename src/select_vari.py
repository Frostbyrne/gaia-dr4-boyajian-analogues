"""Stage 1 (Boyajian-class): stream Gaia DR4 vari_summary bulk files and keep stars with a few strong,
multi-band faint excursions on an otherwise quiet light curve.
Adapted from Frostbyrne/gaia-dr4-fading-stars src/select_vari.py.
Usage: python select_vari.py SIZES_FILE SHARD NSHARDS OUT.parquet
Loose cuts (refined offline): >=40 G FoV epochs, median G < 17.5, 0.03 < G range < 1.2 mag, range > 6*sigma_MAD,
G-mag skewness > 1.5, BP and RP skewness > 1, Pearson(G,BP) and Pearson(G,RP) > 0.3."""
import sys, io, time, urllib.request
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariSummary/"
sizes, shard, nsh, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
files = [l.split()[0][2:] for l in open(sizes) if l.strip()]
mine = files[shard::nsh]
KEEP = ['source_id', 'num_selected_g_fov', 'time_duration_g_fov', 'median_mag_g_fov', 'range_mag_g_fov', 'trimmed_range_mag_g_fov',
        'std_dev_mag_g_fov', 'skewness_mag_g_fov', 'kurtosis_mag_g_fov', 'mad_mag_g_fov', 'abbe_mag_g_fov', 'iqr_mag_g_fov',
        'outlier_median_g_fov', 'median_mag_bp', 'median_mag_rp', 'range_mag_bp', 'range_mag_rp', 'skewness_mag_bp', 'skewness_mag_rp',
        'kurtosis_mag_bp', 'kurtosis_mag_rp', 'pearson_mag_g_bp', 'pearson_mag_g_rp', 'pearson_mag_bp_rp',
        'in_vari_classifier_result', 'in_vari_rrlyrae', 'in_vari_cepheid', 'in_vari_short_timescale', 'in_vari_long_period_variable',
        'in_vari_eclipsing_binary', 'in_vari_rotation_modulation', 'in_vari_flaring_star', 'in_vari_yso', 'in_vari_agn',
        'in_vari_microlensing', 'in_vari_planetary_transit']
def get(url):
    for k in range(6):
        try:
            with urllib.request.urlopen(url, timeout=300) as r: return r.read()
        except Exception as e:
            print("retry", url, e, flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError(url)
tabs, nin = [], 0
for i, f in enumerate(mine):
    t = pq.read_table(io.BytesIO(get(BASE + f)), columns=KEEP)
    nin += t.num_rows
    g = lambda c: t[c]
    m = pc.greater_equal(g('num_selected_g_fov'), 40)
    for c, op, v in (('median_mag_g_fov', pc.less, 17.5), ('range_mag_g_fov', pc.greater, 0.03), ('range_mag_g_fov', pc.less, 1.2),
                     ('skewness_mag_g_fov', pc.greater, 1.5), ('skewness_mag_bp', pc.greater, 1.0), ('skewness_mag_rp', pc.greater, 1.0),
                     ('pearson_mag_g_bp', pc.greater, 0.3), ('pearson_mag_g_rp', pc.greater, 0.3)):
        m = pc.and_(m, op(g(c), v))
    m = pc.and_(m, pc.greater(g('range_mag_g_fov'), pc.multiply(g('mad_mag_g_fov'), 6 * 1.4826)))
    s = t.filter(pc.fill_null(m, False))
    tabs.append(s)
    print(i, len(mine), f, t.num_rows, s.num_rows, flush=True)
res = pa.concat_tables(tabs)
pq.write_table(res, out)
print("TOTAL in", nin, "kept", res.num_rows)
open(out + ".count", "w").write(f"{nin} {res.num_rows}\n")
