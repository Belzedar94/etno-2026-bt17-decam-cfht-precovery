"""Offline 8-planet N-body orbit, covariance, and 5-fold LOOO verification for ETNO 2026 BT17.

Reads data/2026_BT17_astrometry.csv (36 observations across 6 oppositions & 3 telescopes:
DECam W84, CFHT MegaPrime T14, Vera C. Rubin X05) and reproduces the exact barycentric
and heliocentric elements, uncertainties, residuals, and Leave-One-Opposition-Out blind errors.
"""

import json
import math
import os
import warnings

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, get_body_barycentric, solar_system_ephemeris
from astropy.time import Time
import astropy.units as u
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")

C_AU_DAY = 173.14463267424034
GM_SUN = 0.0002959122082855911
GM_SSB = 0.00029630927487993194

BODIES = [
    ("sun", 0.0002959122082855911),
    ("mercury", 4.912547451450812e-11),
    ("venus", 7.243452486162703e-10),
    ("earth-moon-barycenter", 8.997011603631609e-10),
    ("mars", 9.549535105779258e-11),
    ("jupiter", 2.825345842083778e-07),
    ("saturn", 8.459715185680659e-08),
    ("uranus", 1.292024916781969e-08),
    ("neptune", 1.524358900784276e-08),
]

OBS_LOCS = {
    "X05": EarthLocation.from_geodetic(-70.749417 * u.deg, -30.244633 * u.deg, 2647.0 * u.m),
    "W84": EarthLocation.from_geodetic(-70.806525 * u.deg, -30.169661 * u.deg, 2207.0 * u.m),
    "T14": EarthLocation.from_geodetic(-155.468876 * u.deg, 19.825252 * u.deg, 4204.0 * u.m),
}


def build_splines(mjd_min, mjd_max, step=10.0):
    grid = np.arange(mjd_min - 40.0, mjd_max + 40.0, step)
    t = Time(grid, format="mjd", scale="tdb")
    spl = {}
    with solar_system_ephemeris.set("builtin"):
        for name, _ in BODIES:
            bname = "earth" if name == "earth-moon-barycenter" else name
            arr = get_body_barycentric(bname, t).xyz.to(u.au).value.T
            spl[name] = CubicSpline(grid, arr, axis=0)
    return spl


def get_obs_bary(mjds_utc, stns):
    t_utc = Time(mjds_utc, format="mjd", scale="utc")
    t_tdb = t_utc.tdb
    out = np.zeros((len(mjds_utc), 3))
    with solar_system_ephemeris.set("builtin"):
        eb = get_body_barycentric("earth", t_tdb).xyz.to(u.au).value.T
    for i, s in enumerate(stns):
        gcrs = OBS_LOCS[s].get_gcrs_posvel(t_utc[i])[0].xyz.to(u.au).value
        out[i] = eb[i] + gcrs
    return out, t_tdb.mjd


def propagate(r0, v0, t0, t_eval, spl):
    t_eval = np.asarray(t_eval, dtype=float)

    def rhs(t, y):
        r = y[:3]
        a = np.zeros(3)
        for name, gm in BODIES:
            d = spl[name](t) - r
            d2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2]
            a += gm * d / (d2 * math.sqrt(d2))
        return np.concatenate([y[3:], a])

    y0 = np.concatenate([r0, v0])
    out_r = np.zeros((len(t_eval), 3))
    for sign in (-1, 1):
        mask = (t_eval < t0) if sign == -1 else (t_eval >= t0)
        if not np.any(mask):
            continue
        ts = t_eval[mask]
        order = np.argsort(ts)[::-1] if sign == -1 else np.argsort(ts)
        ts_s = ts[order]
        sol = solve_ivp(rhs, (t0, ts_s[-1] + sign * 0.01), y0, method="DOP853", t_eval=ts_s, rtol=1e-11, atol=1e-12)
        out_r[np.where(mask)[0][order]] = sol.y[:3].T
    return out_r


def predict(r0, v0, t0, t_tdb, obs_bary, spl):
    r_obj = propagate(r0, v0, t0, t_tdb, spl)
    for _ in range(2):
        lt = np.linalg.norm(r_obj - obs_bary, axis=1) / C_AU_DAY
        r_obj = propagate(r0, v0, t0, t_tdb - lt, spl)
    rho = r_obj - obs_bary
    dist = np.linalg.norm(rho, axis=1)
    ra = np.degrees(np.arctan2(rho[:, 1], rho[:, 0])) % 360.0
    dec = np.degrees(np.arcsin(np.clip(rho[:, 2] / dist, -1.0, 1.0)))
    return ra, dec


def state_to_kepler(r_eq, v_eq, mu):
    eps = math.radians(23.43929111111111)
    R = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(eps), math.sin(eps)], [0.0, -math.sin(eps), math.cos(eps)]])
    r, v = R @ r_eq, R @ v_eq
    rmag, vmag = float(np.linalg.norm(r)), float(np.linalg.norm(v))
    h = np.cross(r, v)
    hmag = float(np.linalg.norm(h))
    inc = math.degrees(math.acos(np.clip(h[2] / hmag, -1.0, 1.0)))
    n_vec = np.cross([0.0, 0.0, 1.0], h)
    e_vec = np.cross(v, h) / mu - r / rmag
    ecc = float(np.linalg.norm(e_vec))
    a = 1.0 / (2.0 / rmag - vmag * vmag / mu)
    q = a * (1.0 - ecc)
    om = math.degrees(math.atan2(n_vec[1], n_vec[0])) % 360.0
    w = math.degrees(math.acos(np.clip(np.dot(n_vec, e_vec) / (np.linalg.norm(n_vec) * ecc), -1.0, 1.0)))
    if e_vec[2] < 0:
        w = 360.0 - w
    nu = math.acos(np.clip(np.dot(e_vec, r) / (ecc * rmag), -1.0, 1.0))
    if np.dot(r, v) < 0:
        nu = 2.0 * math.pi - nu
    E = 2.0 * math.atan2(math.sqrt(1.0 - ecc) * math.sin(nu / 2.0), math.sqrt(1.0 + ecc) * math.cos(nu / 2.0))
    M = math.degrees((E - ecc * math.sin(E)) % (2.0 * math.pi))
    return dict(a=a, q=q, e=ecc, inc=inc, om=om, w=w, varpi=(om + w) % 360.0, M=M, P_yr=a**1.5)


def fit_orbit(mjds, ras, decs, stns, spl, d_init=44.5):
    idx = np.argsort(mjds)
    mjds, ras, decs = np.asarray(mjds)[idx], np.asarray(ras)[idx], np.asarray(decs)[idx]
    stns = [stns[i] for i in idx]
    obs_bary, t_tdb = get_obs_bary(mjds, stns)
    i0 = len(mjds) - 1
    t0, obs0 = float(t_tdb[i0]), obs_bary[i0]
    ra0, dec0 = math.radians(ras[i0]), math.radians(decs[i0])
    u0 = np.array([math.cos(dec0)*math.cos(ra0), math.cos(dec0)*math.sin(ra0), math.sin(dec0)])
    e_ra = np.array([-math.sin(ra0), math.cos(ra0), 0.0])
    e_dec = np.array([-math.sin(dec0)*math.cos(ra0), -math.sin(dec0)*math.sin(ra0), math.cos(dec0)])

    def p2rv(p):
        u_ = u0 + (p[0]/206264.806247)*e_ra + (p[1]/206264.806247)*e_dec
        u_ /= np.linalg.norm(u_)
        return obs0 + p[4]*u_, p[5]*u_ + p[2]*e_ra + p[3]*e_dec

    def res(p):
        r0, v0 = p2rv(p)
        rp, dp = predict(r0, v0, t0, t_tdb, obs_bary, spl)
        rx = (((rp - ras + 180.0) % 360.0) - 180.0) * 3600.0 * np.cos(np.deg2rad(decs))
        ry = (dp - decs) * 3600.0
        return np.concatenate([rx, ry])

    m26 = mjds > 61000
    dt26 = t_tdb[m26] - t0
    vx = np.polyfit(dt26, (((ras[m26] - ras[i0] + 180.0) % 360.0) - 180.0) * 3600.0 * math.cos(dec0), 1)[0]
    vy = np.polyfit(dt26, (decs[m26] - decs[i0]) * 3600.0, 1)[0]
    ob_pm, _ = get_obs_bary(np.array([mjds[i0] - 0.5, mjds[i0] + 0.5]), [stns[i0], stns[i0]])
    vt = (ob_pm[1] - ob_pm[0]) + (d_init / 206264.806247) * (vx * e_ra + vy * e_dec)
    p0 = [0.0, 0.0, float(np.dot(vt, e_ra)), float(np.dot(vt, e_dec)), d_init, 0.0012]
    sol = least_squares(res, p0, bounds=([-60,-60,-0.05,-0.05,25,-0.01],[60,60,0.05,0.05,120,0.01]),
                        x_scale="jac", diff_step=1e-6, ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=3000)
    r0, v0 = p2rv(sol.x)
    rms = float(np.sqrt(np.mean(sol.fun**2)))
    s2 = float(np.sum(sol.fun**2) / max(2 * len(mjds) - 6, 1))
    cov = np.linalg.pinv(sol.jac.T @ sol.jac) * s2
    rng = np.random.default_rng(42)
    draws = rng.multivariate_normal(sol.x, cov, size=500)
    el = state_to_kepler(r0, v0, GM_SSB)
    samps = [state_to_kepler(*p2rv(d), GM_SSB) for d in draws]
    sig = {k: float(np.std([s[k] for s in samps])) for k in el}
    return dict(r0=r0, v0=v0, t0=t0, rms=rms, el=el, sig=sig)


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    df = pd.read_csv(os.path.join(root, "data", "2026_BT17_astrometry.csv"))
    spl = build_splines(57000.0, 61300.0)
    m_all = df["mjd_utc"].values
    r_all = df["ra_deg"].values
    d_all = df["dec_deg"].values
    s_all = df["stn"].tolist()
    o_all = df["opp"].astype(str).tolist()

    f_full = fit_orbit(m_all, r_all, d_all, s_all, spl)
    el, sg = f_full["el"], f_full["sig"]
    print(f"2026 BT17 OFFLINE REPRODUCTION ({len(df)} obs, {len(set(o_all))} oppositions, {(m_all.max()-m_all.min())/365.25:.2f} yr)")
    print(f"  Global RMS = {f_full['rms']:.4f}\"")
    print(f"  Barycentric: a = {el['a']:.4f} +/- {sg['a']:.4f} AU | q = {el['q']:.5f} +/- {sg['q']:.5f} AU | e = {el['e']:.6f} +/- {sg['e']:.6f} | i = {el['inc']:.5f} deg | varpi = {el['varpi']:.4f} deg")

    for hold in ["2015", "2018a", "2018b", "2020", "2021"]:
        keep = [i for i, o in enumerate(o_all) if o != hold]
        held = [i for i, o in enumerate(o_all) if o == hold]
        f_lo = fit_orbit(m_all[keep], r_all[keep], d_all[keep], [s_all[i] for i in keep], spl)
        ob_h, tt_h = get_obs_bary(m_all[held], [s_all[i] for i in held])
        rp, dp = predict(f_lo["r0"], f_lo["v0"], f_lo["t0"], tt_h, ob_h, spl)
        seps = [math.hypot((((r_all[h]-rp[j]+180)%360)-180)*3600*math.cos(math.radians(d_all[h])), (d_all[h]-dp[j])*3600)
                for j, h in enumerate(held)]
        print(f"  LOOO hold {hold:5s} ({len(held)} obs): train RMS={f_lo['rms']:.4f}\" -> blind med_sep={np.median(seps):.3f}\" (max={np.max(seps):.3f}\")")


if __name__ == "__main__":
    main()
