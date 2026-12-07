#!/usr/bin/env python3
"""
Script 03 (Part IV Section 4): 3D Symmetron Gradient Barrier & 1D Hydrodynamic Ponderomotive Expulsion
- 3D Symmetron ground-state eigenvalue E_0 across 11 real NFW halos (LVDB, SPARC, z=1 MUSE, SLACS, Groups, Clusters)
- 1D conservative spherical Rusanov Euler simulation (t = 0 -> 0.5 Gyr) from pre-collapsed cold NFW halos:
  CONTROL (no g(u)), LVDB Dwarf, MUSE-DARK III (z=1), SPARC MW (z=0), Exponential-Disk (g(0)->0),
  X-COP Cluster (B=0) and X-COP worst-case (B=1).
Outputs: Fig3_Galactic_Expulsion_Symmetron.(png|pdf), Table2_Symmetron_Hydro.csv, metrics_03.json
"""
import os, csv, json, math, sys, importlib
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
P = importlib.import_module("00_common_physics")

print("=" * 102)
print("SCRIPT 03: 3D SYMMETRON EIGENVALUE BARRIER & 1D HYDRODYNAMIC PONDEROMOTIVE EXPULSION")
print("=" * 102)

# 1. 3D Symmetron Eigenvalue Separation across 11 NFW Halos
def check_sym_eig(M200_msun, c200, z):
    rc_z = P.rho_crit_of_z(z)
    M200 = M200_msun * P.Msun
    R200 = (3.0 * M200 / (4.0 * math.pi * 200.0 * rc_z))**(1.0 / 3.0)
    rs = R200 / c200
    f_c = math.log(1.0 + c200) - c200 / (1.0 + c200)
    rho_s = (1.0 - P.f_b_cosm) * (200.0 / 3.0) * rc_z * (c200**3) / f_c

    N = 400
    R_max = 3.0 * R200
    r = np.linspace(R_max / N, R_max, N)
    dr = r[1] - r[0]
    x = r / rs
    rho_r = rho_s / ((x + 0.01) * (1.0 + x)**2)
    rho_r[r > R200] *= np.exp(-((r[r > R200] - R200) / (0.3 * R200))**2)

    pref = (8.0 * math.pi * P.G / (P.c**2)) * (1.0 / (P.MCHI_OVER_MP**2))
    V_r = pref * (P.DC_SYMMETRON * rc_z - rho_r)
    H_mat = diags([np.full(N - 1, -1.0 / dr**2), 2.0 / dr**2 + V_r, np.full(N - 1, -1.0 / dr**2)],
                  [-1, 0, 1], format="csc") * (R200**2)
    E0 = float(eigsh(H_mat, k=1, which="SA")[0][0])
    phi0 = 4.0 * math.pi * P.G * rho_s * (rs**2) / (P.c**2)
    return E0, phi0

halos = [
    ("LVDB Dwarf (1e10, z=0)",        1e10, 14.0, 0.00, "GALAXY"),
    ("SPARC Spiral (3e11, z=0)",      3e11, 10.5, 0.00, "GALAXY"),
    ("SPARC MW-like (1e12, z=0)",     1e12,  9.5, 0.00, "GALAXY"),
    ("MUSE-DARK disk (3e11, z=1.0)",  3e11,  6.5, 1.00, "GALAXY"),
    ("MUSE-DARK mass. (1e12, z=1.0)", 1e12,  6.0, 1.00, "GALAXY"),
    ("SLACS Ellip (3e12, z=0.2)",     3e12,  7.5, 0.20, "GALAXY"),
    ("Euclid Group (3e13, z=0.5)",    3e13,  5.0, 0.50, "GROUP"),
    ("X-COP Low-M (2e14, z=0.06)",    2e14,  4.2, 0.06, "CLUSTER"),
    ("X-COP Typical (5e14, z=0.06)",  5e14,  4.0, 0.06, "CLUSTER"),
    ("CLASH Cluster (1e15, z=0.4)",   1e15,  4.0, 0.40, "CLUSTER"),
    ("Bullet Cluster (1.5e15, z=0.3)",1.5e15,4.0, 0.30, "CLUSTER"),
]

sym_rows = []
for name, Mh, c2, z, kind in halos:
    E0, p0 = check_sym_eig(Mh, c2, z)
    ok = (E0 > 0) if kind == "GALAXY" else (E0 < 0)
    assert ok, f"Symmetron barrier failed on {name}"
    sym_rows.append({"Halo": name, "Type": kind, "z": z, "Phi0_c2": p0, "E0_R200sq": E0})
print(f"  [PASS] 3D Symmetron Eigenvalue Theorem: 11/11 halos cleanly separated (M_chi/M_P = {P.MCHI_OVER_MP:.1e})")

# 2. 1D Conservative Hydrodynamic Expulsion Simulation (t = 0 -> 0.5 Gyr)
def run_1d_hydro(name, z, M_halo_msun, c200, M_bar_msun, r_d_kpc,
                 R_max_kpc, r_eval_kpc, N=200, t_end_Gyr=0.5,
                 B_screen=1.0, use_g_rep=True, disk_type="hernquist"):
    rc_z = P.rho_crit_of_z(z)
    a0_z = P.a0_of_z(z)
    M200 = M_halo_msun * P.Msun
    R200 = (3.0 * M200 / (4.0 * math.pi * 200.0 * rc_z))**(1.0 / 3.0)
    rs = R200 / c200
    f_c = math.log(1.0 + c200) - c200 / (1.0 + c200)
    rho_s = (1.0 - P.f_b_cosm) * (200.0 / 3.0) * rc_z * (c200**3) / f_c

    R_max = R_max_kpc * P.kpc
    dr = R_max / N
    r_f = np.linspace(0.0, R_max, N + 1)
    r_c = 0.5 * (r_f[:-1] + r_f[1:])
    dV = (4.0 * math.pi / 3.0) * (r_f[1:]**3 - r_f[:-1]**3)
    A_f = 4.0 * math.pi * (r_f**2)

    rho_bg = P.Om_dbi0 * P.rho_crit0 * (1.0 + z)**3
    x = np.sqrt(r_c**2 + (2.0 * dr)**2) / rs
    rho = np.maximum(rho_s / (x * (1.0 + x)**2), rho_bg)
    rho_init = rho.copy()
    v = np.zeros(N)

    M_bar = M_bar_msun * P.Msun
    r_d = r_d_kpc * P.kpc
    if disk_type == "hernquist":
        M_b_enc = M_bar * (r_c / (r_c + r_d))**2
    else:
        yr = r_c / r_d
        M_b_enc = M_bar * (1.0 - (1.0 + yr) * np.exp(-yr))
    g_bar = P.G * M_b_enc / (r_c**2)
    y_bar = g_bar / a0_z
    u_r = B_screen * (y_bar / (1.0 - np.exp(-np.sqrt(np.maximum(y_bar, 1e-12)))) - y_bar)
    g_mond_extra = u_r * a0_z

    if use_g_rep:
        a_rep = -np.gradient(0.5 * (P.c**2) * P.g_ponder(u_r), dr)
        a_rep[0] = 0.0
    else:
        a_rep = np.zeros(N)

    v200 = math.sqrt(P.G * M200 / R200)
    g_init = P.G * (M_b_enc + np.cumsum(rho_init * dV)) / (r_c**2) + g_mond_extra
    P_vir = np.zeros(N); P_vir[-1] = rho_init[-1] * (0.2 * v200)**2
    for i in range(N - 2, -1, -1):
        P_vir[i] = P_vir[i + 1] + 0.5 * (rho_init[i] * g_init[i] + rho_init[i + 1] * g_init[i + 1]) * dr
    sig2 = P_vir / rho_init

    mask_eval = r_c <= r_eval_kpc * P.kpc
    M_init_in = float(np.sum(rho_init[mask_eval] * dV[mask_eval]))
    M_b_in = float(np.interp(r_eval_kpc * P.kpc, r_c, M_b_enc))

    t = 0.0; t_end = t_end_Gyr * P.Gyr; nst = 0
    hist_t, hist_f = [0.0], [1.0]
    next_snap = 0.01 * P.Gyr
    while t < t_end and nst < 35000:
        cloc = np.sqrt(sig2)
        dt = min(0.35 * dr / max(float(np.max(np.abs(v) + cloc)), 1e3), t_end - t)
        if dt <= 0: break
        g_gr = P.G * (M_b_enc + np.cumsum(rho * dV)) / (r_c**2) + g_mond_extra
        P_r = rho * sig2; m = rho * v
        re = np.concatenate([[rho[0]], rho, [rho[-1]]])
        ve = np.concatenate([[-v[0]], v, [max(v[-1], 0.0)]])
        Pe = np.concatenate([[P_r[0]], P_r, [P_r[-1]]])
        ce = np.concatenate([[cloc[0]], cloc, [cloc[-1]]])
        me = re * ve
        lam = np.maximum(np.abs(ve[:-1]) + ce[:-1], np.abs(ve[1:]) + ce[1:])
        Fr = 0.5 * (me[:-1] + me[1:]) - 0.5 * lam * (re[1:] - re[:-1])
        Fm = 0.5 * (me[:-1] * ve[:-1] + Pe[:-1] + me[1:] * ve[1:] + Pe[1:]) - 0.5 * lam * (me[1:] - me[:-1])
        rho_n = rho - (dt / dV) * (A_f[1:] * Fr[1:] - A_f[:-1] * Fr[:-1])
        m_n = m - (dt / dV) * (A_f[1:] * Fm[1:] - A_f[:-1] * Fm[:-1]) + dt * (((A_f[1:] - A_f[:-1]) / dV) * P_r + rho * (-g_gr + a_rep))
        rho = np.maximum(rho_n, 0.05 * rho_bg)
        v = np.clip(m_n / rho, -0.05 * P.c, 0.05 * P.c)
        t += dt; nst += 1
        if t >= next_snap or t >= t_end:
            hist_t.append(t / P.Gyr)
            hist_f.append(float(np.sum(rho[mask_eval] * dV[mask_eval])) / M_init_in)
            next_snap += 0.01 * P.Gyr

    M_fin_in = float(np.sum(rho[mask_eval] * dV[mask_eval]))
    frac_rem = M_fin_in / M_init_in
    ratio_bar = M_fin_in / M_b_in
    D_fin = float(np.interp(0.5 * r_eval_kpc * P.kpc, r_c, rho)) / rc_z
    print(f"  {name:38s} | r<{r_eval_kpc:4.0f}kpc | Retained={frac_rem*100:6.3f}% | M_DBI/M_bar={ratio_bar:6.4f} | D_core={D_fin:7.2f}")
    return {
        "name": name, "r_kpc": r_c / P.kpc, "D_init": rho_init / rc_z, "D_fin": rho / rc_z,
        "t_Gyr": np.array(hist_t), "frac": np.array(hist_f),
        "r_eval_kpc": r_eval_kpc, "frac_rem_pct": frac_rem * 100.0, "M_DBI_over_M_bar": ratio_bar, "D_fin_core": D_fin
    }

runs = [
    run_1d_hydro("CONTROL: MUSE z=1 (no g(u))",       1.00, 3e11,  6.5, 4e10,   3.5, 150.0,  20.0, B_screen=1.0, use_g_rep=False),
    run_1d_hydro("LVDB Dwarf (z=0, S2 ON)",           0.00, 1e10, 14.0, 3e7,    0.6,  40.0,   3.0, B_screen=1.0, use_g_rep=True),
    run_1d_hydro("MUSE-DARK III disk (z=1, S2 ON)",   1.00, 3e11,  6.5, 4e10,   3.5, 150.0,  20.0, B_screen=1.0, use_g_rep=True),
    run_1d_hydro("MUSE Exp-Disk (z=1, g(0)->0)",      1.00, 3e11,  6.5, 4e10,   3.5, 150.0,  20.0, B_screen=1.0, use_g_rep=True, disk_type="exponential"),
    run_1d_hydro("SPARC MW spiral (z=0, S2 ON)",      0.00, 1e12,  9.5, 5e10,   4.0, 200.0,  20.0, B_screen=1.0, use_g_rep=True),
    run_1d_hydro("X-COP Cluster (z=0.06, B=0)",       0.06, 5e14,  4.0, 7e13, 150.0,2000.0, 500.0, B_screen=0.0, use_g_rep=True),
    run_1d_hydro("X-COP Cluster (z=0.06, EVEN B=1!)", 0.06, 5e14,  4.0, 7e13, 150.0,2000.0, 500.0, B_screen=1.0, use_g_rep=True),
]

assert runs[2]["frac_rem_pct"] < 0.01 and runs[3]["frac_rem_pct"] < 0.01 and runs[4]["frac_rem_pct"] < 0.01
assert runs[5]["frac_rem_pct"] > 90.0 and runs[6]["frac_rem_pct"] > 90.0

with open(os.path.join(P.DIR_TAB, "Table2_Symmetron_Hydro.csv"), "w", newline="") as f:
    cols = ["name", "r_eval_kpc", "frac_rem_pct", "M_DBI_over_M_bar", "D_fin_core"]
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
    for r in runs: w.writerow({k: r[k] for k in cols})

# 3-panel 300 DPI Figure 3
plt.rcParams.update({"font.size": 9.6})
fig, axes = plt.subplots(1, 3, figsize=(16.8, 4.9), dpi=300)

y_pos = np.arange(len(sym_rows))
e_vals = [r["E0_R200sq"] for r in sym_rows]
axes[0].barh(y_pos, e_vals, color=["#2ca02c" if v > 0 else "#1f77b4" for v in e_vals], alpha=0.88)
axes[0].axvline(0.0, color="k", lw=1.4)
axes[0].set_xscale("symlog", linthresh=1.0)
axes[0].set_yticks(y_pos); axes[0].set_yticklabels([r["Halo"] for r in sym_rows], fontsize=7.8)
axes[0].invert_yaxis()
axes[0].set_xlabel(r"Ground-State Eigenvalue $E_0 R_{200}^2$ ($>0$: $\chi\equiv 0$; $<0$: Screened)")
axes[0].set_title(r"(a) 3D Symmetron Barrier ($M_\chi/M_P = 2\times 10^{-3}$)", fontweight="bold")
axes[0].grid(True, alpha=0.25)

styles = [
    (0, "gray",    "--", "CONTROL: MUSE z=1 (no $g(u)$)"),
    (1, "#9467bd", "-",  "LVDB Dwarf ($z=0$)"),
    (2, "#d62728", "-",  "MUSE-DARK III disk ($z=1$)"),
    (3, "#8c564b", "-.", "MUSE Exp-Disk ($g_{\\rm bar}(0)\\to 0$)"),
    (4, "#ff7f0e", "-",  "SPARC MW spiral ($z=0$)"),
    (5, "#1f77b4", "-",  "X-COP Cluster ($B=0$)"),
    (6, "#1f77b4", ":",  "X-COP Cluster (worst-case $B=1$)"),
]
for idx_r, col, ls, lab in styles:
    axes[1].plot(runs[idx_r]["t_Gyr"], runs[idx_r]["frac"] * 100.0, lw=2.0, color=col, ls=ls, label=lab)
axes[1].set_xlim(0.0, 0.5); axes[1].set_ylim(-3.0, 108.0)
axes[1].set_xlabel("Physical Time $t$ [Gyr]")
axes[1].set_ylabel(r"Retained DBI Mass $M_{\rm DBI}(<r_{\rm eval}, t)/M_{\rm init}$ [%]")
axes[1].set_title("(b) 1D Hydro Expulsion: Galaxies Cleared in <0.15 Gyr", fontweight="bold")
axes[1].legend(fontsize=7.1, loc="center right"); axes[1].grid(True, alpha=0.25)

r_muse, r_xcop = runs[2], runs[5]
axes[2].loglog(r_muse["r_kpc"], r_muse["D_init"], lw=1.6, ls="--", color="#d62728", alpha=0.7, label="MUSE z=1: Initial cold NFW")
axes[2].loglog(r_muse["r_kpc"], r_muse["D_fin"],  lw=2.4, ls="-",  color="#d62728", label="MUSE z=1: After 0.5 Gyr (Expelled)")
axes[2].loglog(r_xcop["r_kpc"], r_xcop["D_init"], lw=1.6, ls="--", color="#1f77b4", alpha=0.7, label="X-COP cluster: Initial NFW")
axes[2].loglog(r_xcop["r_kpc"], r_xcop["D_fin"],  lw=2.4, ls="-",  color="#1f77b4", label="X-COP cluster: After 0.5 Gyr (Retained)")
axes[2].set_xlim(1.0, 1800.0); axes[2].set_ylim(1e-2, 1e6)
axes[2].set_xlabel("Radius $r$ [kpc]")
axes[2].set_ylabel(r"Condensate Overdensity $\mathcal{D}(r) = \rho_{\rm DBI}/\rho_{\rm crit}(z)$")
axes[2].set_title("(c) Radial Density Profile: Cavity vs. Cluster Halo", fontweight="bold")
axes[2].legend(fontsize=7.3, loc="lower left"); axes[2].grid(True, alpha=0.25)

plt.tight_layout()
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(P.DIR_FIG, f"Fig3_Galactic_Expulsion_Symmetron.{ext}"), dpi=300, bbox_inches="tight")

m03 = {
    "v_exp_kms": math.sqrt(P.G_MAX_PONDER) * P.c_kms,
    "sym_gal_min_E0": min(r["E0_R200sq"] for r in sym_rows if r["Type"] == "GALAXY"),
    "sym_grp_max_E0": max(r["E0_R200sq"] for r in sym_rows if r["Type"] != "GALAXY"),
    "ctrl_ret_pct": runs[0]["frac_rem_pct"],
    "lvdb_ret_pct": runs[1]["frac_rem_pct"],
    "muse_ret_pct": runs[2]["frac_rem_pct"],
    "expdisk_ret_pct": runs[3]["frac_rem_pct"],
    "sparc_ret_pct": runs[4]["frac_rem_pct"],
    "xcop_B0_ret_pct": runs[5]["frac_rem_pct"],
    "xcop_B1_ret_pct": runs[6]["frac_rem_pct"],
}
with open(os.path.join(P.DIR_MET, "metrics_03.json"), "w") as f:
    json.dump(m03, f, indent=2)
print("Saved Fig3_Galactic_Expulsion_Symmetron.(png|pdf), Table2_Symmetron_Hydro.csv, metrics_03.json\n")
