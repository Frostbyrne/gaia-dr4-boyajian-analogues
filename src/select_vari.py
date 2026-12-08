"""Stage 1 (Boyajian-class): stream Gaia DR4 vari_summary bulk files, keep stars with a few strong faint excursions on
an otherwise quiet light curve, then join with the same region's gaia_source and keep FGK-like main-sequence stars.
Adapted from Frostbyrne/gaia-dr4-fading-stars src/select_vari.py.
Usage: python select_vari.py SIZES_FILE SHARD NSHARDS OUT.parquet   (GaiaSource.sizes must sit next to SIZES_FILE)

Summary cuts: >=40 G FoV epochs, median G < 18.5, 0.015 < G range < 1.2 mag, range > 5*sigma_MAD, and
  [ (G skew > 1.5 and G kurtosis > 3)  OR  (G skew > 0.7 and kurtosis > 1 and Pearson(G,BP) > 0.4) ].
  * branch 1 keeps 5/5 known ZTF main-sequence dippers (Tzanidakis+2025) that DR4 shows as multi-dip; their
    Pearson(G,BP/RP) is low because BP/RP noise dominates when only a few epochs are dipped;
  * branch 2 keeps KIC 8462852 (DR4: skew 0.99, kurtosis 2.0, Pearson(G,BP) 0.94);
  * BP/RP corroboration of individual dips is done in stage 3 (src/dips.py).
Main-sequence cut (gaia_source): parallax_over_error > 5, 0.4 < bp_rp - ebpminrp < 1.8, ruwe < 1.4,
  3.9 < logg < 5 where logg is available.
"""
import sys, os, io, time, urllib.request
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc, pandas as pd, fsspec

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariSummary/"
GBASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/"
sizes, shard, nsh, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
files = [l.split()[0][2:] for l in open(sizes) if l.strip()]
gfiles = [l.split()[0][2:] for l in open(os.path.join(os.path.dirname(sizes) or '.', 'GaiaSource.sizes')) if l.strip()]
mine = files[shard::nsh]
KEEP = ['source_id', 'num_selected_g_fov', 'time_duration_g_fov', 'median_mag_g_fov', 'range_mag_g_fov', 'trimmed_range_mag_g_fov',
        'std_dev_mag_g_fov', 'skewness_mag_g_fov', 'kurtosis_mag_g_fov', 'mad_mag_g_fov', 'abbe_mag_g_fov', 'iqr_mag_g_fov',
        'outlier_median_g_fov', 'median_mag_bp', 'median_mag_rp', 'range_mag_bp', 'range_mag_rp', 'skewness_mag_bp', 'skewness_mag_rp',
        'kurtosis_mag_bp', 'kurtosis_mag_rp', 'pearson_mag_g_bp', 'pearson_mag_g_rp', 'pearson_mag_bp_rp',
        'in_vari_classifier_result', 'in_vari_rrlyrae', 'in_vari_cepheid', 'in_vari_short_timescale', 'in_vari_long_period_variable',
        'in_vari_eclipsing_binary', 'in_vari_rotation_modulation', 'in_vari_flaring_star', 'in_vari_yso', 'in_vari_agn',
        'in_vari_microlensing', 'in_vari_planetary_transit']
GCOLS = ['source_id', 'ra', 'dec', 'l', 'b', 'parallax', 'parallax_over_error', 'phot_g_mean_mag', 'bp_rp', 'ebpminrp', 'logg',
         'ruwe', 'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude', 'blended', 'phot_variable_flag']


def get(url):
    for k in range(6):
        try:
            with urllib.request.urlopen(url, timeout=300) as r: return r.read()
        except Exception as e:
            print("retry", url, e, flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError(url)


def gsource(path, ids):
    for k in range(6):
        try:
            with fsspec.filesystem("https", block_size=8 << 20).open(GBASE + path, "rb") as fh:
                t = pq.read_table(fh, columns=GCOLS)
            return t.filter(pc.is_in(t['source_id'], value_set=pa.array(ids))).to_pandas()
        except Exception as e:
            print("retry", path, e, flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError(path)


frames, nin, n1tot = [], 0, 0
for i, f in enumerate(mine):
    t = pq.read_table(io.BytesIO(get(BASE + f)), columns=KEEP)
    nin += t.num_rows
    g = lambda c: t[c]
    m = pc.greater_equal(g('num_selected_g_fov'), 40)
    for c, op, v in (('median_mag_g_fov', pc.less, 18.5), ('range_mag_g_fov', pc.greater, 0.015), ('range_mag_g_fov', pc.less, 1.2)):
        m = pc.and_(m, op(g(c), v))
    m = pc.and_(m, pc.greater(g('range_mag_g_fov'), pc.multiply(g('mad_mag_g_fov'), 5 * 1.4826)))
    sk, ku = g('skewness_mag_g_fov'), g('kurtosis_mag_g_fov')
    brA = pc.fill_null(pc.and_(pc.greater(sk, 1.5), pc.greater(ku, 3.0)), False)
    brB = pc.fill_null(pc.and_(pc.and_(pc.greater(sk, 0.7), pc.greater(ku, 1.0)), pc.greater(g('pearson_mag_g_bp'), 0.4)), False)
    m = pc.and_(pc.fill_null(m, False), pc.or_(brA, brB))
    s = t.filter(m).to_pandas()
    n1 = len(s); n1tot += n1
    if n1:
        reg = f.split('/')[1]
        G = [gsource(gf, s.source_id.values) for gf in gfiles if gf.split('/')[1] == reg]
        G = pd.concat(G) if G else pd.DataFrame(columns=GCOLS)
        s = s.merge(G, on='source_id', how='inner')
        c0 = s.bp_rp - s.ebpminrp.fillna(0)
        ms = (s.parallax_over_error > 5) & (c0 > 0.4) & (c0 < 1.8) & (s.ruwe < 1.4) & (s.logg.isna() | ((s.logg > 3.9) & (s.logg < 5)))
        s = s[ms]
        if len(s): frames.append(s)
    print(i, len(mine), f, t.num_rows, n1, len(s), flush=True)
res = pd.concat(frames) if frames else pd.DataFrame(columns=KEEP + GCOLS[1:])
res.to_parquet(out, index=False)
print("TOTAL in", nin, "summary-pass", n1tot, "kept", len(res))
open(out + ".count", "w").write(f"{nin} {n1tot} {len(res)}\n")
