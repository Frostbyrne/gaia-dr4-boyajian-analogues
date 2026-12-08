"""Fetch gaia_source attributes for a list of source_ids via Gaia archive async TAP (chunks)."""
import sys, time, io, requests, pandas as pd
TAP = "https://gea.esac.esa.int/tap-server/tap/async"
COLS = ("source_id, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, ruwe, ipd_frac_multi_peak, "
        "ipd_gof_harmonic_amplitude, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, "
        "radial_velocity, teff, logg, distance_gspphot, astrometric_excess_noise, "
        "phot_variable_flag, phot_variable_best_class, radial_velocity_error, pmra_error, pmdec_error")
def q(adql):
    for k in range(10):
        try:
            r = requests.post(TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", QUERY=adql),
                              allow_redirects=False, timeout=120)
            url = r.headers["Location"]
            while True:
                ph = requests.get(url + "/phase", timeout=60).text
                if ph in ("COMPLETED", "ERROR", "ABORTED"): break
                time.sleep(3)
            if ph != "COMPLETED": raise RuntimeError(requests.get(url + "/error", timeout=60).text[:300])
            return pd.read_csv(io.StringIO(requests.get(url + "/results/result", timeout=300).text))
        except Exception as e:
            print("retry", e, file=sys.stderr); time.sleep(15 * (k + 1))
    raise RuntimeError("TAP failed")
ids = [l.strip() for l in open(sys.argv[1]) if l.strip()]
out = []
for i in range(0, len(ids), 400):
    out.append(q(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(ids[i:i+400])})"))
    print(i, file=sys.stderr)
pd.concat(out).to_csv(sys.argv[2], index=False)
