# Gaia DR4 search for Boyajian's-star analogues

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25011691.svg)](https://doi.org/10.5281/zenodo.25011691)

**Result in one paragraph.** We searched Gaia DR4 epoch photometry (2014.6–2020.0) for main-sequence FGK stars
behaving like KIC 8462852 ("Boyajian's star"): a quiet star with irregular, chromatic dimming events and no
infrared excess. The search covered 403 million `vari_summary` sources, 1.37 million FGK main-sequence
pre-selected stars, and 20,820 light curves analysed in full: every pre-selected star with G < 13 plus a random
10,000 at 13 ≤ G < 17.5. One star stands out.

**Gaia DR4 270948222325571968** (RA 68.24865°, Dec +51.05520°, G = 12.7, d ≈ 0.53 kpc) is an F/G dwarf with
no infrared excess and no prior variability record:
- **Gaia:** five chromatic dips of 5–12% in 2017–2019. The depth ratios are BP/G = 1.45 and RP/G = 0.66;
  KIC 8462852's own DR4 dips give 1.26 and 0.61.
- **ZTF and ASAS-SN:** both independently show a structured, asymmetric dimming of about 0.25 mag lasting about
  500 days (minimum near MJD 58750, mid-2019), followed by a second dip of about 0.1 mag around MJD 59300.
- **TESS:** no eclipses.

**What we did not find.** No other candidate survives vetting and follow-up, and the search is far from complete.
Gaia visits a star roughly once a month, so dips lasting days are rarely sampled twice. The measured completeness
for KIC 8462852-like activity (about 10 dips of 10–20%, 1–3 days each) is only about 18%. The resulting 95% upper
limit on the occurrence of such stars among FGK main-sequence stars is about 3×10⁻⁵. That is weaker than earlier
estimates (about 10⁻⁶) and is reported for completeness, not as a constraint.

![candidate dossier](docs/candidate_270948222325571968.png)

## Candidates (`catalog/candidates.csv`)

| rank | Gaia DR4 source_id | G | verdict | key evidence |
|---|---|---|---|---|
| 1 | 270948222325571968 | 12.73 | **strong candidate** | Gaia + ZTF + ASAS-SN dimming episode, chromatic, no IR excess, TESS no eclipses |
| 2 | 1595369145449122176 (TYC 3489-431-1) | 12.42 | weak candidate | 0.02–0.05 mag dimming confirmed by ZTF and ASAS-SN, but the star is spotted and active |
| 3 | 963666317626577920 | 12.79 | inconclusive | two multi-visit Gaia dips; single-camera ASAS-SN hint |
| 4 | 5475444932821015424 | 12.17 | inconclusive | two near-grey 0.2 mag dips of similar depth; long-period EB not excluded |
| 5 | 2069397504731302272 | 16.03 | inconclusive | ZTF dip in 2024; crowded field |
| 6 | 5246772799444281472 (TYC 9196-1431-1) | 12.17 | likely artefact | equal-brightness neighbour at 4″ |
| 7 | 5244276981072395776 | 15.03 | rejected | TESS shows an eccentric EB with P = 11.43 d |

## Pipeline

| stage | what | code |
|---|---|---|
| 1 | Stream all 1,788 `vari_summary` files (403,061,676 sources). Keep ≥40 epochs, median G < 18.5, range > 5σ_MAD, and either (skew > 1.5 & kurtosis > 3) or (skew > 0.7, kurtosis > 1, Pearson(G,BP) > 0.4). Join each region's `gaia_source` and keep FGK main-sequence stars: parallax/σ > 5, 0.4 < (BP−RP)₀ < 1.8, RUWE < 1.4, 3.9 < log g < 5. Result: 4,722,232 → **1,372,581** | `src/select_vari.py`, `stage1.yml` |
| 2 | Exclude Gaia variability classes (EB, RR Lyr, Cepheid, LPV, YSO, AGN, microlensing, rotation, flares, transits). Extract epoch photometry by HTTP range reads of the bulk files for all 10,820 stars with G < 13 and a random 10,000 of the 786,913 at 13 ≤ G < 17.5 | `src/extract_lc.py`, `stage2.yml` |
| 3 | Dip detector: a visit is dipped if it is ≥4σ/√n with ≥2 transits beyond 2.5σ (or one transit at 5σ G / 3σ BP / 2σ RP) and BP corroborates. Tier A requires ≥2 dips spanning >10 d, ≤25% of visits dipped, ≤1 brightening, dust-like or grey chromaticity (0.3 ≤ RP/G ≤ 1.3, 0.8 ≤ BP/G ≤ 2.5, BP/G ≥ RP/G), one dip >6σ, and non-EB-like depth variety. Synchronous bad epochs are masked (`results/bad_times.json`) | `src/dips.py` |
| 4 | Shortlist: tier A with a dip >5% and ≥2 dips >2.5% (114 stars). Cross-match SIMBAD, VSX, ASAS-SN variables and AllWISE; plot ZTF. 39 known variables (mostly EBs) and 5 IR-excess stars removed, leaving 72 | `src/xcheck.py`, `src/revsx.py` |
| 5 | Visual vetting of all 72 plus a **blind second vetting** by a separate agent (`catalog/vetting_*.csv`). Every first-pass B grade was also A or B blind; κ = 0.24 for A/B vs C, because the blind grader was more permissive. The 7 stars graded B or better by both were followed up in TESS (QLP, SPOC, TGLC) and ASAS-SN Sky Patrol V3 (`catalog/followup.csv`) | `results/followup/` |

## Calibration

- **KIC 8462852 itself** (`data/kic8462852_dr4.parquet`). Gaia DR4 caught three of its 2017–18 dips (June 2017,
  August 2017, March 2018, about 1–1.7%, BP deeper than RP). Only one is significant at our thresholds, and Gaia's
  own MAD puts it 4% below the stage-1 range cut. Its deep (15–22%) dips were in 2011–13, before Gaia. **On DR4
  data alone KIC 8462852 would not be recovered.** This is the honest sensitivity floor for low-amplitude activity.
- **Known ZTF main-sequence dippers** (Tzanidakis et al. 2025, arXiv:2508.03964; the 29 IDs printed in their
  paper). 27 have DR4 light curves, and all 5 that DR4 shows as multi-dip pass stage 1. The detector flags 5 of
  the 27 as multi-dip, and the final tier-A rules keep 2 of the 27.
- **Injection–recovery** into real DR4 light curves in two fields, recomputing the stage-1 statistics
  (`results/injection_recovery_tierA.csv`). Examples: 10 dips × 10% × 10 d → 52%; 20 × 20% × 3 d → 64%;
  2 × 5% → < 5%. The null false-positive rate is **2 / 3,540**.
- **Bright-star systematics.** At G < 13, about 6.6% of pre-selected stars reach tier A, an artefact rate. Vetting
  and external photometry remove these.

## Occurrence-rate estimate (rough)
- **Parent populations.** Variability-processed FGK main-sequence stars, approximated from `gaia_source`: 409,807
  at G < 13 and 16.4 M at 13–17.5.
- **Coverage.** All bright stars plus a 1.27% random sample of faint ones give an effective search of about 6.2×10⁵ stars.
- **Limit.** With completeness ≈ 0.18 for KIC-like activity and zero confirmed short-dip Boyajian-class stars, the
  95% upper limit is ≈ 3/(6.2×10⁵ × 0.18) ≈ 2.7×10⁻⁵.
- **Caveat.** Candidate 1 is a long dimming episode with structure, closer to KIC 8462852's secular dimming than to
  its short dips, so it is not counted against this limit.

## Limitations
- **Sampling.** Gaia's cadence makes the search insensitive to isolated short dips.
- **Coverage.** Only `vari_summary` sources are searched. The faint regime is sampled at 1.3%, which is a partial
  catalogue, not a complete one.
- **Galactic plane.** Candidate 1 lies at b = +2.1° (E(BP−RP) = 0.57). A moving foreground interstellar
  structure cannot be fully excluded without spectroscopy.
- **Agreement.** Visual vetting agreement is modest; all calls are documented.
- **Prior art.** ZTF (Tzanidakis+2025) covers the northern sky with far better cadence. The value of DR4 here is
  2014–2018 coverage, the southern sky, and simultaneous BP/RP colour.

## Reproduce
Stages 1–2 run on GitHub Actions (`.github/workflows/`); stage 3 runs locally:

```
python src/dips.py LC.parquet
python src/inject_boy.py ROWGROUP_FILE ROWGROUP OUT
```

The pipeline reuses code from [gaia-dr4-fading-stars](https://github.com/Frostbyrne/gaia-dr4-fading-stars).

*Built by an AI agent (Claude) working autonomously for the GitHub account Frostbyrne. Every claim above links to a
file in this repository; please report errors as issues.*
