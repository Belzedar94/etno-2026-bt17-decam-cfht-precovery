# 2026 BT17: 11.17-Year, 6-Opposition, 3-Telescope Archival Precovery of an Extreme Trans-Neptunian Object (`a = 236.36 AU`, `q = 42.24 AU`)

**Author:** David Jiménez Alba (`@noemascope`, GitHub: `Belzedar94`)  
**Date:** 2026-12-13  
**Classification:** Multi-opposition archival precovery upgrading 1-opposition Vera C. Rubin (`X05`) Extreme Trans-Neptunian Object (ETNO) `2026 BT17` from a 94-day arc (`condition_code = 6`) to a 6-opposition, 3-telescope, 11.17-year detached ETNO orbit (`a = 236.360 ± 0.076 AU`, `q = 42.2403 ± 0.0004 AU`, `e = 0.82129`, `i = 24.3522°`).

## Summary

- **Prior MPC / JPL SBDB state (checked live 2026-12-13):** 1-opposition, 94-day arc (`2026-01-17` to `2026-04-21`, 21 Vera C. Rubin `X05` observations only, `0` archival observations, `condition_code = 6`), with 1-opposition barycentric uncertainties `σ_a = ±6.12 AU` and `σ_q = ±0.115 AU`.
- **Archival precovery (15 independent detections across 2 archival observatories & 4 bands `g, r, i, z`):**
  - **2015 Feb (`DECam W84`, 7 detections across 3 consecutive nights `2015-02-18..20`, `g` + `r`):** single-frame aperture SNR `+3.95σ` to `+7.90σ` (`r = 23.48–23.88`, `g = 23.67–24.14`, `DQ = 0`), verified blank sky (`−0.6σ` to `+0.8σ`) in deeper same-filter 2018 DECam OFF epochs.
  - **2018 Feb (`DECam W84`, 2 detections, `g` + `z`):** `720825` (`2018-02-13`, `74s g`, `+3.84σ`, OFF `+0.9σ`, `0/200` shifted-sky decoys) and `725094` (`2018-02-25`, `97s z`, `+5.73σ`, OFF `+0.0σ / −0.0σ`, `0/200` decoys).
  - **2018 Dec (`CFHT 3.6m MegaPrime T14`, 3 consecutive `90s r.MP9602` exposures on `2018-12-09`, `2360418p / 2360419p / 2360420p`):** independent third telescope & 2018/2019 opposition detected at **`+8.38σ`, `+6.91σ`, `+7.62σ`** (`r = 23.63–23.97`), verified blank sky (`−1.9σ / 0.0σ`) in DECam 2016 & 2018 `r`-band OFF exposures.
  - **2020 Feb (`DECam W84`, `i`):** `930685` (`2020-02-06`, `90s i`, `+5.13σ`, `i = 23.16`, OFF `+0.2σ`).
  - **2021 Mar (`DECam W84`, 2 nights `i`):** `970164` (`2021-03-01`, `222s i`, `+4.66σ`, `i = 23.43`, OFF `−0.3σ`, `0/200` decoys) and `975258` (`2021-03-21`, `111s i`, `+4.11σ`, `i = 23.76`, OFF `−0.2σ / −1.4σ`, `0/200` decoys).
- **Locked 8-Planet N-Body Barycentric Orbit (36 obs, 6 oppositions, 3 telescopes, 11.17 yr, epoch `MJD_TDB = 61151.10`):**
  - **Global RMS:** **`0.1046"`** (104.6 mas across 11.17 years and 3 independent observatories)
  - **`a_bary = 236.3598 ± 0.0757 AU`** (`81×` precision gain vs 2026-only `±6.12 AU`)
  - **`q_bary = 42.24030 ± 0.00042 AU`** (`274×` precision gain vs 2026-only `±0.115 AU`)
  - **`e_bary = 0.821288 ± 0.000056`**, **`Q_bary = 430.48 ± 0.15 AU`**, **`P = 3,633.8 ± 1.7 yr`**
  - **`i = 24.35217° ± 0.00003°`**, **`Ω = 204.02572° ± 0.00008°`**, **`ω = 288.3974° ± 0.0011°`**, **`ϖ = 132.4231° ± 0.0011°`**, **`M = 1.6056° ± 0.0008°`**
  - **Heliocentric (same epoch):** `a = 246.1335 ± 0.0822 AU`, `q = 42.22395 ± 0.00042 AU`, `e = 0.828451`, `i = 24.36021°`, `ϖ = 132.3836°`.
- **5-Fold Leave-One-Opposition-Out (LOOO) Blind Validation:**
  - Hold out `2015` (7 obs DECam): blind prediction median **`0.199"`** (max `0.269"`)
  - Hold out `2018-02` (2 obs DECam): blind prediction median **`0.158"`** (max `0.237"`)
  - Hold out `2018-12` (3 obs CFHT): blind prediction median **`0.132"`** (max `0.272"`)
  - Hold out `2020` (1 obs DECam): blind prediction **`0.403"`**
  - Hold out `2021` (2 obs DECam): blind prediction median **`0.284"`** (max `0.285"`)
- **Scientific Context:** Only 21 multi-opposition TNOs with `a ≥ 200 AU` and `q ≥ 42 AU` currently exist in the MPC Distant catalog. Upgrading `2026 BT17` makes it the ~22nd multi-opposition member of this detached extreme TNO population, near the `22:1` Neptune mean-motion resonance (`236.08 AU`) and with `ϖ = 132.42°` (comparable to `2018 VM35` at `135.7°` and `2010 GB174` at `118.0°`).

## Offline Reproduction

```bash
python scripts/reproduce_all_numbers.py
```

## Package Contents

- `data/2026_BT17_astrometry.csv` — All 36 observations (`12 DECam W84` + `3 CFHT T14` + `21 Rubin X05`).
- `data/bt17_p2_master_verification.json` — Full P2 verification output (elements, covariance, LOOO, photometry, OFF-epoch controls).
- `data/cutouts/*.webp` — ON-epoch vs same-filter OFF-epoch blank-sky cutout pairs for all 5 archival oppositions.
- `media/bt17_6opp_3tel_verification.png` — Diagnostic cutouts, 11.17-year residual plot, and ecliptic orbit diagram.
- `media/bt17_new_finds_plate.png` — Clean 4-opposition ON vs OFF comparison plate.
- `mpc_submission/2026_BT17_W84_MPC_OFFICIAL.psv` & `2026_BT17_T14_MPC_OFFICIAL.psv` — Official MPC ADES 2022 PSV files (dry-run validated against `submit_psv_test`, pending SARC pre-approval).
- `mpc_submission/MPC_AND_SARC_SUBMISSION_GUIDE.md` — SARC pre-approval ticket text and submission commands.
