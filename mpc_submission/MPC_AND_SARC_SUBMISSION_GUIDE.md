# Guía oficial de envío al Minor Planet Center (MPC) y SARC — `2026 BT17`

**Fecha de verificación en vivo en la API del MPC (`get-obs`):** 13 de diciembre de 2026  
**Estado en MPC:** `2026 BT17` tiene actualmente solo **21 observaciones de Rubin (`X05`)** (`2026-01-17` a `2026-04-21`, arco de 94 días, `condition_code = 6`) y **0 observaciones de archivo** (`W84` o `T14`).

## 1. Archivos ADES 2022 oficiales validados (separados por observatorio)
- **CTIO 4m DECam (`W84`, 12 observaciones en 4 oposiciones: 2015, 2018 feb., 2020, 2021):** `mpc_submission/2026_BT17_W84_MPC_OFFICIAL.psv`
- **CFHT 3.6m MegaPrime (`T14`, 3 observaciones consecutivas en 2018-12-09):** `mpc_submission/2026_BT17_T14_MPC_OFFICIAL.psv`

## 2. Paso 1 obligatorio — Ticket de preaprobación SARC (Portal Jira del MPC)
- **URL oficial:** `https://minorplanetcenter.net/mpcops/contact/` (*Observations / Archival & Singleton Pre-approval (SARC)*)
- **Asunto:** `SARC archival precovery pre-approval request: ETNO 2026 BT17 (12 DECam W84 + 3 CFHT T14 detections across 2015, 2018, 2020, 2021)`
- **Texto listo para copiar y pegar:**

```text
Hello MPC / SARC team,

I am requesting SARC pre-approval to submit 15 archival single-exposure precovery observations of the 1-opposition Vera C. Rubin (X05) Extreme Trans-Neptunian Object 2026 BT17 in ADES 2022 PSV format, split cleanly into two files by observatory code (12 DECam W84 + 3 CFHT MegaPrime T14).

Summary of the linkage and verification:
- Object: 2026 BT17 (currently 21 X05 observations in MPC, 2026-01-17 to 2026-04-21, 94-day arc, condition_code = 6).
- Archival detections (all single calibrated exposures, DQ = 0, exact UTC mid-exposure timestamps, Gaia DR3 WCS, verified absent in same-filter OFF-epoch exposures):
  * 2015-02-18..20 (W84 DECam, 7 g+r exposures across 3 consecutive nights, S/N 4.0-7.9, OFF -0.6 to +0.8 sigma)
  * 2018-02-13 & 2018-02-25 (W84 DECam, 2 g+z exposures, S/N 3.8 & 5.7, OFF 0.0 to +0.9 sigma)
  * 2018-12-09 (T14 CFHT MegaPrime, 3 consecutive 90s r exposures 2360418p/419p/420p, S/N 6.9-8.4, OFF -1.9 to 0.0 sigma)
  * 2020-02-06 (W84 DECam, 1 i exposure 930685, S/N 5.1, OFF +0.2 sigma)
  * 2021-03-01 & 2021-03-21 (W84 DECam, 2 i exposures 970164/975258, S/N 4.7 & 4.1, OFF -1.4 to -0.2 sigma)
- Orbit & 5-fold Leave-One-Opposition-Out (LOOO) validation: 36-observation 8-planet N-body fit across 6 oppositions and 3 observatories (11.17 yr) yields global RMS = 0.105", barycentric a = 236.360 +/- 0.076 AU, q = 42.2403 +/- 0.0004 AU, e = 0.82129, i = 24.3522 deg. Holding out any archival opposition blindly predicts the held-out opposition within 0.13"-0.40" median.
- Note on single-night archival exposures: If SARC prefers initially receiving only the multi-exposure nights (7 obs in 2015-02 + 3 obs in 2018-12 CFHT = 10 obs across 3 oppositions spanning 11.17 yr), I am happy to submit that subset first or all 15 observations together.

Full reproducible verification package (ON/OFF cutouts, ADES PSV files, LOOO audit, and reproduction script):
- SkyDex: https://skydex.org/2026-bt17-etno-precovery
- GitHub: https://github.com/Belzedar94/etno-2026-bt17-decam-cfht-precovery

Both ADES PSV files have been dry-run validated against https://minorplanetcenter.net/submit_psv_test. Please advise if I may proceed to submit via submit_psv.

Best regards,
David Jimenez Alba
```

## 3. Paso 2 — Comandos oficiales de envío a producción (solo tras visto bueno de SARC)

```powershell
curl.exe https://minorplanetcenter.net/submit_psv `
  -F "ack=Archival W84 DECam precovery of 2026 BT17 (SARC pre-approved)" `
  -F "ac2=TU_EMAIL_AQUI" `
  -F "obj_type=TNO" `
  -F "source=<releases\ETNO_2026_BT17\mpc_submission\2026_BT17_W84_MPC_OFFICIAL.psv"

curl.exe https://minorplanetcenter.net/submit_psv `
  -F "ack=Archival T14 CFHT MegaPrime precovery of 2026 BT17 (SARC pre-approved)" `
  -F "ac2=TU_EMAIL_AQUI" `
  -F "obj_type=TNO" `
  -F "source=<releases\ETNO_2026_BT17\mpc_submission\2026_BT17_T14_MPC_OFFICIAL.psv"
```
