#!/usr/bin/env python3
"""
Part V — Script 01 (Standalone): Expelled DBI Shell Weak Lensing vs. KiDS-1000
(Brouwer+2021, full 48x48 correlated covariance, R_max = 6.0 Mpc, N = 960 cells).
Evaluates both abundance-matched (M_200 AM) and strict cosmic-ratio (M_DBI = 5.37*M_bar) halos.
"""
import os, sys, json, math, importlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR    = os.path.dirname(SCRIPT_DIR)
sys.path.insert(0, SCRIPT_DIR)
C = importlib.import_module("00_common_v56")
P = C.P4

KIDS_DIR = os.path.join(C.RAW_DIR, "kids_wl", "brouwer2021")
OUT_TAB  = os.path.join(PKG_DIR, "02_tables_csv")
OUT_FIG  = os.path.join(PKG_DIR, "03_figures_300dpi")
OUT_JSN  = os.path.join(PKG_DIR, "04_metrics_json")
for d in (OUT_TAB, OUT_FIG, OUT_JSN):
    os.makedirs(d, exist_ok=True)

def abel_esd_exact(r_grid, rho_grid, R_eval, M_sph_inner_func=None, tail_power=None):
    r_max = r_grid[-1]
    rho_max = rho_grid[-1]
    log_r = np.log(r_grid)
    log_rho = np.log(np.maximum(rho_grid, 1e-60))

    def eval_rho(rq):
        return np.exp(np.interp(np.log(rq), log_r, log_rho, left=log_rho[0], right=-140.0))

    if M_sph_inner_func is None:
        dM = np.zeros_like(r_grid)
        dM[0] = (4.0 * math.pi / 3.0) * rho_grid[0] * (r_grid[0]**3)
        integrand_m = 4.0 * math.pi * rho_grid * (r_grid**2)
        for i in range(1, len(r_grid)):
            dM[i] = dM[i-1] + 0.5 * (integrand_m[i-1] + integrand_m[i]) * (r_grid[i] - r_grid[i-1])
        M_sph_fn = lambda R: float(np.interp(R, r_grid, dM))
    else:
        M_sph_fn = M_sph_inner_func

    esd_out = np.zeros_like(R_eval, dtype=float)
    for idx, R in enumerate(R_eval):
        u_max = math.sqrt(max(r_max**2 - R**2, 0.0))
        if u_max > 0.0:
            u = np.concatenate([[0.0], np.geomspace(1e-5 * R, u_max, 500)])
            ru = np.sqrt(R**2 + u**2)
            rhu = eval_rho(ru)
            Sigma_R = 2.0 * float(np.trapezoid(rhu, u))
            M_cyl_out = 4.0 * math.pi * float(np.trapezoid(rhu * (ru - u) * u, u))
        else:
            Sigma_R, M_cyl_out = 0.0, 0.0

        if tail_power == 2.0 and r_max > R:
            A = rho_max * (r_max**2)
            Sigma_R += (2.0 * A / R) * math.asin(R / r_max)
            xm = R / r_max
            tail_int = r_max * (math.sqrt(1.0 - xm**2) - 1.0) + R * math.asin(xm)
            M_cyl_out += 4.0 * math.pi * A * tail_int

        Sigma_bar = (M_sph_fn(R) + M_cyl_out) / (math.pi * R**2)
        esd_out[idx] = (Sigma_bar - Sigma_R) / (P.Msun / P.pc**2)
    return esd_out

# Unit test: analytical Singular Isothermal Sphere (SIS)
v_test  = 200.0e3
r_test  = np.geomspace(0.1 * P.kpc, 5000.0 * P.kpc, 1500)
rho_sis = (v_test**2) / (4.0 * math.pi * P.G * r_test**2)
R_chk   = np.geomspace(30.0 * P.kpc, 1200.0 * P.kpc, 12)
esd_num = abel_esd_exact(r_test, rho_sis, R_chk,
                         M_sph_inner_func=lambda R: (v_test**2) * R / P.G, tail_power=2.0)
esd_ana = ((v_test**2) / (4.0 * P.G * R_chk)) / (P.Msun / P.pc**2)
sis_err_pct = float(np.max(np.abs(esd_num / esd_ana - 1.0)) * 100.0)
assert sis_err_pct < 0.05, f"SIS Abel unit test failed: {sis_err_pct:.4f}%"

def pure_rar_esd(M_bar_msun, r_d_kpc, z, R_eval):
    a0_z = float(P.a0_of_z(z))
    M_bar = M_bar_msun * P.Msun
    r_d = r_d_kpc * P.kpc
    r_g = np.geomspace(0.1 * P.kpc, 10000.0 * P.kpc, 2000)
    M_b_enc = M_bar * (r_g / (r_g + r_d))**2
    g_bar = P.G * M_b_enc / (r_g**2)
    y_bar = g_bar / a0_z
    g_tot = g_bar / (1.0 - np.exp(-np.sqrt(np.maximum(y_bar, 1e-14))))
    M_eff_enc = (r_g**2) * g_tot / P.G
    rho_eff = np.maximum(np.gradient(M_eff_enc, np.log(r_g)) / (4.0 * math.pi * r_g**3), 1e-60)
    return abel_esd_exact(r_g, rho_eff, R_eval, M_sph_inner_func=lambda R: float(np.interp(R, r_g, M_eff_enc)), tail_power=2.0)

def run_shell_only_esd(M_bar_msun, M_halo_msun, c200, r_d_kpc, z, R_eval,
                       R_max_kpc=6000.0, N=960, t_snaps=(0.5, 2.0, 5.0)):
    rc_z = float(P.rho_crit_of_z(z))
    a0_z = float(P.a0_of_z(z))
    M200 = M_halo_msun * P.Msun
    R200 = (3.0 * M200 / (4.0 * math.pi * 200.0 * rc_z))**(1.0 / 3.0)
    rs   = R200 / c200
    f_c  = math.log(1.0 + c200) - c200 / (1.0 + c200)
    rho_s = (1.0 - P.f_b_cosm) * (200.0 / 3.0) * rc_z * (c200**3) / f_c

    R_max = R_max_kpc * P.kpc
    dr    = R_max / N
    r_f   = np.linspace(0.0, R_max, N + 1)
    r_c   = 0.5 * (r_f[:-1] + r_f[1:])
    dV    = (4.0 * math.pi / 3.0) * (r_f[1:]**3 - r_f[:-1]**3)
    A_f   = 4.0 * math.pi * (r_f**2)

    rho_bg = P.Om_dbi0 * P.rho_crit0 * (1.0 + z)**3
    x = np.sqrt(r_c**2 + (2.0 * dr)**2) / rs
    rho = np.maximum(rho_s / (x * (1.0 + x)**2), rho_bg)
    rho_init = rho.copy()
    v = np.zeros(N)

    M_bar = M_bar_msun * P.Msun
    r_d   = r_d_kpc * P.kpc
    M_b_enc = M_bar * (r_c / (r_c + r_d))**2
    g_bar = P.G * M_b_enc / (r_c**2)
    y_bar = g_bar / a0_z
    u_r   = y_bar / (1.0 - np.exp(-np.sqrt(np.maximum(y_bar, 1e-12)))) - y_bar
    g_mond_extra = u_r * a0_z
    g_pond = C.G_MAX_UNI * (u_r**4) / (C.U0_PONDER**4 + u_r**4)
    a_rep  = -np.gradient(0.5 * (P.c**2) * g_pond, dr)
    a_rep[0] = 0.0

    v200 = math.sqrt(P.G * M200 / R200)
    g_init = P.G * (M_b_enc + np.cumsum(rho_init * dV)) / (r_c**2) + g_mond_extra
    P_vir = np.zeros(N); P_vir[-1] = rho_init[-1] * (0.2 * v200)**2
    for i in range(N - 2, -1, -1):
        P_vir[i] = P_vir[i + 1] + 0.5 * (rho_init[i] * g_init[i] + rho_init[i + 1] * g_init[i + 1]) * dr
    sig2 = P_vir / rho_init

    t = 0.0; t_end = max(t_snaps) * P.Gyr; nst = 0
    snaps = {}; pending = sorted(t_snaps)
    while t < t_end and nst < 120000:
        cloc = np.sqrt(sig2)
        dt = min(0.35 * dr / max(float(np.max(np.abs(v) + cloc)), 1e3), t_end - t)
        if dt <= 0: break
        g_gr = P.G * (M_b_enc + np.cumsum(rho * dV)) / (r_c**2) + g_mond_extra
        P_r  = rho * sig2; m = rho * v
        re = np.concatenate([[rho[0]], rho, [rho[-1]]])
        ve = np.concatenate([[-v[0]], v, [max(v[-1], 0.0)]])
        Pe = np.concatenate([[P_r[0]], P_r, [P_r[-1]]])
        ce = np.concatenate([[cloc[0]], cloc, [cloc[-1]]])
        me = re * ve
        lam = np.maximum(np.abs(ve[:-1]) + ce[:-1], np.abs(ve[1:]) + ce[1:])
        Fr = 0.5 * (me[:-1] + me[1:]) - 0.5 * lam * (re[1:] - re[:-1])
        Fm = 0.5 * (me[:-1]*ve[:-1] + Pe[:-1] + me[1:]*ve[1:] + Pe[1:]) - 0.5 * lam * (me[1:] - me[:-1])
        rho = np.maximum(rho - (dt / dV) * (A_f[1:]*Fr[1:] - A_f[:-1]*Fr[:-1]), 0.05 * rho_bg)
        m_n = m - (dt / dV) * (A_f[1:]*Fm[1:] - A_f[:-1]*Fm[:-1]) + dt * (((A_f[1:] - A_f[:-1]) / dV) * P_r + rho * (-g_gr + a_rep))
        v = np.clip(m_n / rho, -0.05 * P.c, 0.05 * P.c)
        t += dt; nst += 1
        while pending and t >= pending[0] * P.Gyr - 1e-6:
            snaps[pending[0]] = rho.copy()
            pending.pop(0)

    return {ts: abel_esd_exact(r_c, np.maximum(rho_s - rho_bg, 0.0), R_eval) for ts, rho_s in snaps.items()}

h70    = (P.h * 100.0) / 70.0
h70_m2 = 1.0 / (h70**2)
z_kids = 0.05

cov_raw = np.loadtxt(os.path.join(KIDS_DIR, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt"))
bmins   = sorted(np.unique(cov_raw[:, 0]))

bins_cfg = [
    (1, bmins[0], r"Bin 1: $\log(M_*/M_\odot) \approx 9.9$",  10**9.90  * h70_m2, 3.0e11, 11.0, 2.5, 1.4),
    (2, bmins[1], r"Bin 2: $\log(M_*/M_\odot) \approx 10.5$", 10**10.45 * h70_m2, 7.5e11, 10.0, 3.5, 1.3),
    (3, bmins[2], r"Bin 3: $\log(M_*/M_\odot) \approx 10.7$", 10**10.70 * h70_m2, 1.3e12,  9.5, 4.0, 1.3),
    (4, bmins[3], r"Bin 4: $\log(M_*/M_\odot) \approx 10.9$", 10**10.90 * h70_m2, 2.4e12,  9.0, 5.0, 1.3),
]

keys, y_obs_all, y_rar_all = [], [], []
y_sh_all   = {0.5: [], 2.0: [], 5.0: []}
y_cosm_all = {0.5: [], 2.0: [], 5.0: []}
bin_store  = {}

for bid, bmin, blbl, Mstar, Mhalo, c200, rd, f_bar in bins_cfg:
    dat   = np.loadtxt(os.path.join(KIDS_DIR, f"Fig-3_Lensing-rotation-curves_Massbin-{bid}.txt"))
    m     = (dat[:, 0] >= 0.03) & (dat[:, 0] <= 1.2)
    R_mpc = dat[m, 0]
    y_obs = (dat[m, 1] / dat[m, 4]) * h70
    y_err = (dat[m, 3] / dat[m, 4]) * h70
    R_ev  = R_mpc * P.Mpc
    Mbar  = Mstar * f_bar

    esd_rar = pure_rar_esd(Mbar, rd, z_kids, R_ev)
    esd_am  = run_shell_only_esd(Mbar, Mhalo, c200, rd, z_kids, R_ev, R_max_kpc=6000.0, N=960, t_snaps=(0.5, 2.0, 5.0))
    esd_cos = run_shell_only_esd(Mbar, (1.0 + C.R43_circ) * Mbar, c200, rd, z_kids, R_ev, R_max_kpc=6000.0, N=960, t_snaps=(0.5, 2.0, 5.0))

    i0 = len(keys)
    for rval in R_mpc:
        keys.append((bmin, rval))
    y_obs_all.append(y_obs); y_rar_all.append(esd_rar)
    for ts in (0.5, 2.0, 5.0):
        y_sh_all[ts].append(esd_rar + esd_am[ts])
        y_cosm_all[ts].append(esd_rar + esd_cos[ts])

    bin_store[bid] = {
        "lbl": blbl, "i0": i0, "i1": len(keys), "R_kpc": R_mpc * 1e3,
        "y_obs": y_obs, "y_err": y_err, "rar": esd_rar,
        "t05": esd_rar + esd_am[0.5], "t20": esd_rar + esd_am[2.0], "t50": esd_rar + esd_am[5.0],
        "chi2": {},
    }

y_obs_v = np.concatenate(y_obs_all)
y_rar_v = np.concatenate(y_rar_all)
Ntot    = len(y_obs_v)

Cov = np.zeros((Ntot, Ntot))
key_map = {(round(b0, 2), round(r0, 4)): idx for idx, (b0, r0) in enumerate(keys)}
filled = 0
for row in cov_raw:
    i = key_map.get((round(row[0], 2), round(row[2], 4)), -1)
    j = key_map.get((round(row[1], 2), round(row[3], 4)), -1)
    if i >= 0 and j >= 0:
        Cov[i, j] = (row[4] / row[6]) * (h70**2)
        filled += 1
assert filled == Ntot * Ntot
Cov_inv = np.linalg.inv(Cov)

def full_chi2(ymod):
    d = y_obs_v - ymod
    return float(d @ Cov_inv @ d)

tab_rows = []
for bid in (1, 2, 3, 4):
    bs = bin_store[bid]
    sl = slice(bs["i0"], bs["i1"])
    Cbin_inv = np.linalg.inv(Cov[sl, sl])
    def b_chi2(ym):
        d = bs["y_obs"] - ym
        return float(d @ Cbin_inv @ d)
    c_r, c_05, c_20, c_50 = b_chi2(bs["rar"]), b_chi2(bs["t05"]), b_chi2(bs["t20"]), b_chi2(bs["t50"])
    bs["chi2"] = {"rar": c_r, "0.5": c_05, "2.0": c_20, "5.0": c_50}
    tab_rows.append({
        "Mass_Bin": f"Massbin-{bid}", "N_pts": bs["i1"] - bs["i0"],
        "chi2_PureRAR": round(c_r, 2),
        "chi2_0p5Gyr": round(c_05, 2), "dchi2_0p5": round(c_05 - c_r, 2),
        "chi2_2p0Gyr": round(c_20, 2), "dchi2_2p0": round(c_20 - c_r, 2),
        "chi2_5p0Gyr": round(c_50, 2), "dchi2_5p0": round(c_50 - c_r, 2),
    })

c2_rar = full_chi2(y_rar_v)
c2_05  = full_chi2(np.concatenate(y_sh_all[0.5]))
c2_20  = full_chi2(np.concatenate(y_sh_all[2.0]))
c2_50  = full_chi2(np.concatenate(y_sh_all[5.0]))
c2_c05 = full_chi2(np.concatenate(y_cosm_all[0.5]))
c2_c20 = full_chi2(np.concatenate(y_cosm_all[2.0]))
c2_c50 = full_chi2(np.concatenate(y_cosm_all[5.0]))

tab_rows.append({
    "Mass_Bin": "FULL 48x48 COV", "N_pts": Ntot, "chi2_PureRAR": round(c2_rar, 2),
    "chi2_0p5Gyr": round(c2_05, 2), "dchi2_0p5": round(c2_05 - c2_rar, 2),
    "chi2_2p0Gyr": round(c2_20, 2), "dchi2_2p0": round(c2_20 - c2_rar, 2),
    "chi2_5p0Gyr": round(c2_50, 2), "dchi2_5p0": round(c2_50 - c2_rar, 2),
})
tab_rows.append({
    "Mass_Bin": "COSMIC 5.37*Mbar (48x48)", "N_pts": Ntot, "chi2_PureRAR": round(c2_rar, 2),
    "chi2_0p5Gyr": round(c2_c05, 2), "dchi2_0p5": round(c2_c05 - c2_rar, 2),
    "chi2_2p0Gyr": round(c2_c20, 2), "dchi2_2p0": round(c2_c20 - c2_rar, 2),
    "chi2_5p0Gyr": round(c2_c50, 2), "dchi2_5p0": round(c2_c50 - c2_rar, 2),
})
df_t1 = pd.DataFrame(tab_rows)
df_t1.to_csv(os.path.join(OUT_TAB, "Table1_KiDS1000_FullCov_Summary.csv"), index=False)

metrics_01 = {
    "sis_unit_err_pct": round(sis_err_pct, 4),
    "chi2_full48_PureRAR": round(c2_rar, 2),
    "chi2_full48_0p5Gyr":  round(c2_05, 2),  "dchi2_full48_0p5": round(c2_05 - c2_rar, 2),
    "chi2_full48_2p0Gyr":  round(c2_20, 2),  "dchi2_full48_2p0": round(c2_20 - c2_rar, 2),
    "chi2_full48_5p0Gyr":  round(c2_50, 2),  "dchi2_full48_5p0": round(c2_50 - c2_rar, 2),
    "bin4_dchi2_0p5":      round(bin_store[4]["chi2"]["0.5"] - bin_store[4]["chi2"]["rar"], 2),
    "chi2_cosm48_0p5Gyr":  round(c2_c05, 2), "dchi2_cosm48_0p5": round(c2_c05 - c2_rar, 2),
    "chi2_cosm48_2p0Gyr":  round(c2_c20, 2), "dchi2_cosm48_2p0": round(c2_c20 - c2_rar, 2),
    "chi2_cosm48_5p0Gyr":  round(c2_c50, 2), "dchi2_cosm48_5p0": round(c2_c50 - c2_rar, 2),
}
with open(os.path.join(OUT_JSN, "metrics_01_KiDS1000.json"), "w") as f:
    json.dump(metrics_01, f, indent=2)

print(f"[OK] Part V Script 01 (SIS err={sis_err_pct:.4f}%): RAR={c2_rar:.2f} | AM(2Gyr)={c2_20:.2f} ({c2_20-c2_rar:+.2f}) | Cosmic(0.5/2/5Gyr)={c2_c05:.2f}/{c2_c20:.2f}/{c2_c50:.2f}")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.2, "axes.linewidth": 1.0})
fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.2), dpi=300, sharex=True, sharey=True)
fig.suptitle(r"KiDS-1000 Galaxy–Galaxy Weak Lensing vs. Expelled DBI Condensate Shell ($\Phi_c = 4.5\times 10^{-6}$)",
             fontsize=11.5, fontweight="bold", y=0.98)

for idx, bid in enumerate((1, 2, 3, 4)):
    ax = axes[idx // 2, idx % 2]
    bs = bin_store[bid]
    ax.errorbar(bs["R_kpc"], bs["y_obs"], yerr=bs["y_err"], fmt="o", ms=5.2, color="#111827",
                ecolor="#374151", elinewidth=1.2, capsize=2.5, zorder=5,
                label=r"KiDS-1000 isolated $\Delta\Sigma(R)$ (Brouwer+2021)" if idx == 0 else None)
    ax.loglog(bs["R_kpc"], bs["rar"], "k--", lw=1.9, zorder=3,
              label=r"Pure RAR (no expelled shell)" if idx == 0 else None)
    ax.loglog(bs["R_kpc"], bs["t05"], ":", color="#9f1239", lw=2.0, zorder=3,
              label=r"RAR + young shell ($t = 0.5$ Gyr; disfavored in Bin 4)" if idx == 0 else None)
    ax.loglog(bs["R_kpc"], bs["t20"], "-", color="#0f766e", lw=2.2, zorder=4,
              label=r"RAR + aged shell ($t = 2.0$ Gyr; early expulsion)" if idx == 0 else None)
    ax.loglog(bs["R_kpc"], bs["t50"], "-.", color="#1d4ed8", lw=1.7, zorder=4,
              label=r"RAR + aged shell ($t = 5.0$ Gyr)" if idx == 0 else None)

    c_txt = f"$\\chi^2$ (12 pts): RAR {bs['chi2']['rar']:.1f} | 2 Gyr {bs['chi2']['2.0']:.1f} | 0.5 Gyr {bs['chi2']['0.5']:.1f}"
    col_b = "#991b1b" if bid == 4 else "#0f766e"
    ax.text(0.97, 0.94, c_txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.9,
            color=col_b, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor=col_b, alpha=0.92))
    if bid == 1:
        sum_box = (
            "Full $48\\times 48$ Correlated $\\chi^2$:\n"
            f"• Pure RAR: {c2_rar:.1f}\n"
            f"• 2.0 Gyr shell: {c2_20:.1f} ($\\Delta\\chi^2 = {c2_20 - c2_rar:+.1f}$)\n"
            f"• 5.0 Gyr shell: {c2_50:.1f} ($\\Delta\\chi^2 = {c2_50 - c2_rar:+.1f}$)"
        )
        ax.text(0.03, 0.06, sum_box, transform=ax.transAxes, ha="left", va="bottom", fontsize=7.8,
                color="#0f766e", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.30", facecolor="#f0fdfa", edgecolor="#0f766e", alpha=0.95))
    ax.set_title(bs["lbl"], fontsize=9.8, fontweight="bold", pad=5)
    ax.set_xlim(25, 1400); ax.set_ylim(0.25, 75)
    ax.grid(True, which="major", ls=":", alpha=0.45)
    if idx % 2 == 0: ax.set_ylabel(r"Excess Surface Density $\Delta\Sigma(R)$ [$M_\odot\,{\rm pc}^{-2}$]", fontsize=9.6)
    if idx >= 2:     ax.set_xlabel(r"Projected Radius $R$ [kpc]", fontsize=9.6)

handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.50, 0.01), ncol=2, fontsize=8.4, framealpha=0.96)
plt.tight_layout(rect=[0.0, 0.075, 1.0, 0.955])
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(OUT_FIG, f"Fig1_KiDS1000_Expelled_Shell.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
