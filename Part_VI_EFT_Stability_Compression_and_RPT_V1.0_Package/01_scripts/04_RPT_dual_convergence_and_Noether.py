#!/usr/bin/env python3
"""
Part VI — Script 04 (Revised): Primordial Partition R_PT, Shift-Symmetric Noether Charge,
and Honest Cross-Scale Dual Convergence Audit (with full SPARC systematics, X-COP b_HSE
correction band, and non-fabricated Stage-IV forecast widths).
"""
import os, sys, json, math, importlib
import numpy as np
import pandas as pd
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR    = os.path.dirname(SCRIPT_DIR)
sys.path.insert(0, SCRIPT_DIR)
C = importlib.import_module("00_common_v56")
P = C.P4

OUT_TAB = os.path.join(PKG_DIR, "02_tables_csv")
OUT_FIG = os.path.join(PKG_DIR, "03_figures_300dpi")
OUT_JSN = os.path.join(PKG_DIR, "04_metrics_json")
for d in (OUT_TAB, OUT_FIG, OUT_JSN):
    os.makedirs(d, exist_ok=True)

# Sync background densities identically with Part II / Part IV (Sigma m_nu = 0.06 eV -> Om_m0 = 0.31533)
rho_dbi0_meV4 = C.rho_dbi0_meV4            # 9.7201 meV^4 (exact sync with Om_m0=0.31533!)
rho_b0_meV4   = rho_dbi0_meV4 / C.R43_circ
Om_m0_nu      = 0.31533
Om_L0_nu      = 1.0 - Om_m0_nu

def dbi_ratio_curve(M_meV, a_arr):
    M4 = M_meV**4
    gamma0 = 1.0 + rho_dbi0_meV4 / M4
    J0 = math.sqrt(gamma0**2 - 1.0)
    R_vals = []
    for a in a_arr:
        x = J0 / (a**3)
        if x > 1e7:
            rho_dbi = M4 * (x - 1.0 + 0.5 / x)
        else:
            rho_dbi = M4 * (math.sqrt(1.0 + x**2) - 1.0)
        R_vals.append(rho_dbi / (rho_b0_meV4 / (a**3)))
    a_trans = (J0 / math.sqrt(3.0))**(1.0 / 3.0)
    t_trans_gyr, _ = quad(lambda a: 1.0 / (a * math.sqrt(Om_m0_nu * a**(-3) + Om_L0_nu)), 1.0, a_trans)
    t_trans_gyr *= (1.0 / C.H0_si) / C.Gyr
    R_past = (M4 * J0) / rho_b0_meV4
    return np.array(R_vals), {
        "M_DBI_meV": M_meV, "gamma0": gamma0, "J0": J0, "R_past": R_past,
        "drift_BBN_to_z0_pct": (C.R43_circ / R_past - 1.0) * 100.0,
        "a_trans_w05": a_trans, "t_future_trans_Gyr": t_trans_gyr
    }

a_grid = np.geomspace(1e-9, 30.0, 600)
R_025, info_025 = dbi_ratio_curve(0.250, a_grid)
R_030, info_030 = dbi_ratio_curve(0.300, a_grid)
R_010, info_010 = dbi_ratio_curve(0.100, a_grid)

H_inf_kms = C.H0_kms * math.sqrt(Om_L0_nu)
a0_inf    = C.a0_0 * math.sqrt(Om_L0_nu)

Ez1 = math.sqrt(Om_m0_nu * 2.0**3 + Om_L0_nu)
R_sparc      = (C.c * C.H0_si) / 1.20e-10
eR_sparc_st  = R_sparc * (0.02 / 1.20)
eR_sparc_sys = R_sparc * (0.24 / 1.20)     # McGaugh+2016: +/- 0.24e-10 m/s^2 (0.08 dex M/L + distance)
R_muse       = (C.c * C.H0_si * Ez1) / 2.19e-10
eR_muse      = R_muse * (0.056 / 2.19)

# Current observations + honest Stage-IV forecast PRECISION widths (no fabricated central-value pull!)
probes = [
    ("Planck 2018 (LCDM free)",       "omega_c/omega_b", "z ~ 1100",   5.3483, 0.0768, 0.0,         "Current",  "Part II V11 / Planck 18"),
    ("Planck + DESI DR1 + Pantheon+", "omega_c/omega_b", "z = 0-1100", 5.2745, 0.0562, 0.0,         "Current",  "Part II V11 / DESI 24"),
    ("SPARC RAR (stat + 0.08dex sys)","cH0 / g_dag",     "z ~ 0.004",  R_sparc, eR_sparc_st, eR_sparc_sys, "Current", "McGaugh+2016: 1.20+/-0.02(st)+/-0.24(sys)"),
    ("MUSE-DARK III (App. E MOND)",   "cH(z) / a0(z)",   "z ~ 1.0",    R_muse, eR_muse, 0.0,        "Current",  "Ciocan+2026 App. E (95% CI -> 1-sig)"),
    ("X-COP Clusters (mean raw HSE)", "M_DBI / M_bar",   "z ~ 0.06",   5.4120, 0.2600, 0.45,        "Current",  "Part IV mean+/-SEM; b_HSE=6-10% -> 5.74-6.04"),
    ("DESI 5-yr + CMB-S4 (1-sig)",    "omega_c/omega_b", "z = 0-1100", 5.2745, 0.0150, 0.0,         "Forecast", "Projected 1-sigma precision around current joint"),
    ("Euclid + Roman + JWST (1-sig)", "cH(z) / a0(z)",   "z = 0-2.5",  5.2745, 0.0450, 0.0,         "Forecast", "Projected 1-sigma precision around current joint"),
]

rows_tab = []
for lbl, dom, ep, val, sig, sys_e, typ, note in probes:
    if typ == "Forecast":
        p_r43, p_163 = "— (forecast)", "— (forecast)"
    else:
        sig_tot = math.hypot(sig, sys_e) if "SPARC" in lbl else sig
        p_r43 = f"{(val - C.R43_circ)/sig:+.2f}s" if sys_e == 0 else f"{(val - C.R43_circ)/sig:+.2f}s (st) / {(val - C.R43_circ)/sig_tot:+.2f}s (tot)"
        p_163 = f"{(val - C.R_bare)/sig:+.2f}s"   if sys_e == 0 else f"{(val - C.R_bare)/sig:+.2f}s (st) / {(val - C.R_bare)/sig_tot:+.2f}s (tot)"
    rows_tab.append({"Probe": lbl, "Domain": dom, "Epoch": ep, "R_value": round(val, 4),
                     "Sigma_stat": round(sig, 4), "Sigma_sys": round(sys_e, 3),
                     "Pull_vs_R43": p_r43, "Pull_vs_16_3": p_163, "Type": typ, "Notes": note})

df_tab = pd.DataFrame(rows_tab)
df_tab.to_csv(os.path.join(OUT_TAB, "Table4_RPT_Dual_Convergence.csv"), index=False)

metrics = {
    "rho_dbi0_meV4": rho_dbi0_meV4, "Om_m0_nu": Om_m0_nu,
    "H_inf_kms": H_inf_kms, "a0_inf_ms2": a0_inf,
    "dbi_025": info_025, "dbi_030": info_030, "dbi_010": info_010,
    "R_sparc": R_sparc, "eR_sparc_stat": eR_sparc_st, "eR_sparc_sys": eR_sparc_sys,
    "R_muse_z1": R_muse, "eR_muse_z1": eR_muse,
    "tension_planck_vs_muse_sig": (R_muse - 5.3483) / math.hypot(eR_muse, 0.0768),
    "tension_joint_vs_muse_sig": (R_muse - 5.2745) / math.hypot(eR_muse, 0.0562),
    "tension_joint_vs_sparc_stat_sig": (R_sparc - 5.2745) / math.hypot(eR_sparc_st, 0.0562),
    "tension_joint_vs_sparc_tot_sig": (R_sparc - 5.2745) / math.hypot(math.hypot(eR_sparc_st, eR_sparc_sys), 0.0562),
}
with open(os.path.join(OUT_JSN, "metrics_04_RPT.json"), "w") as f:
    json.dump(metrics, f, indent=2)

print("=" * 106)
print(f"PART VI — SCRIPT 04 (REVISED): rho_DBI,0={rho_dbi0_meV4:.4f} meV^4 | H_inf={H_inf_kms:.2f} | gamma0={info_025['gamma0']:.1f}")
print("=" * 106)
print(df_tab[["Probe", "R_value", "Sigma_stat", "Sigma_sys", "Pull_vs_R43", "Type"]].to_string(index=False))

# Clean 2-Panel Publication Figure (honest error bars + non-fabricated forecasts)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.4, "axes.linewidth": 1.0})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.3), dpi=300)

ax1.semilogx(a_grid, R_025, color="#0f766e", lw=2.5, label=rf"$M_{{\rm DBI}} = 0.250\ {{\rm meV}}$ (anchor; $a_{{\rm tr}}={info_025['a_trans_w05']:.1f}$)")
ax1.semilogx(a_grid, R_030, color="#2563eb", ls="--", lw=1.8, label=rf"$M_{{\rm DBI}} = 0.300\ {{\rm meV}}$ ($a_{{\rm tr}}={info_030['a_trans_w05']:.1f}$)")
ax1.semilogx(a_grid, R_010, color="#94a3b8", ls=":", lw=1.8, label=rf"$M_{{\rm DBI}} = 0.100\ {{\rm meV}}$ ($a_{{\rm tr}}={info_010['a_trans_w05']:.1f}$)")

ax1.axvline(1.0, color="#111827", ls="-.", lw=1.1, alpha=0.75)
ax1.axvspan(1e-9, 1.0, color="#f0fdfa", alpha=0.55, zorder=0)
ax1.text(3e-9, 0.65, "Observed Cosmic History\n(BBN $\\to$ CMB $\\to$ Today)\nDrift $\\leq 0.04\\%$ ($J_{\\rm DBI}=\\mathrm{const}$)",
         fontsize=8.0, color="#0f766e", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#0f766e", alpha=0.95))
ax1.annotate("Today ($a=1$)", xy=(1.0, 5.367), xytext=(1.2e-3, 4.35),
             fontsize=8.2, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.85),
             arrowprops=dict(arrowstyle="->", color="#111827", lw=0.95))
ax1.annotate(f"Future DBI transition\n($w=0.5$, $+{info_025['t_future_trans_Gyr']:.1f}$ Gyr)",
             xy=(info_025["a_trans_w05"], 3.10), xytext=(2.5e-3, 2.35),
             fontsize=8.0, color="#b91c1c", fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#b91c1c", lw=0.8, alpha=0.95),
             arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.1))

ax1.set_xlim(1e-9, 30.0); ax1.set_ylim(0.0, 6.25)
ax1.set_xlabel(r"Cosmic Scale Factor $a = (1+z)^{-1}$", fontsize=10.2)
ax1.set_ylabel(r"Energy Partition Ratio $\mathcal{R}(a) \equiv \rho_{\rm DBI}(a)/\rho_b(a)$", fontsize=10.2)
ax1.set_title(r"(a) Shift-Charge Lock & Future DBI Phase Transition", fontsize=10.2, fontweight="bold", pad=8)
ax1.grid(True, ls=":", alpha=0.45)
ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=8.0, framealpha=0.95)

# Panel B: Honest Dual Convergence Plot (including SPARC systematic band & X-COP b_HSE shift!)
y_idx = np.arange(len(probes))[::-1]
colors = ["#1d4ed8", "#2563eb", "#0f766e", "#14b8a6", "#64748b", "#b45309", "#d97706"]
markers = ["o", "o", "s", "s", "D", "^", "^"]

ax2.axvline(C.R43_circ, color="#be123c", ls="--", lw=1.5, label=r"One-loop $\mathcal{R}_{4/3}^\circ = 5.3671$")
ax2.axvline(C.R_bare,   color="#0f766e", ls=":",  lw=1.6, label=r"Tree-level $16/3 = 5.3333$")
ax2.axvspan(5.25, 5.37, color="#fef3c7", alpha=0.48, zorder=0, label=r"Partition band $\mathcal{R}_{\rm PT}\in[5.25,5.37]$")

for i, (lbl, dom, ep, val, sig, sys_e, typ, _) in enumerate(probes):
    yi = y_idx[i]
    mfc = "white" if typ == "Forecast" else colors[i]
    # Plot faint outer systematic range for SPARC
    if "SPARC" in lbl:
        ax2.errorbar(val, yi, xerr=sys_e, fmt="none", ecolor="#99f6e4", elinewidth=5.0, capsize=0, zorder=2)
    # Plot hydrostatic bias shift arrow for X-COP (b_HSE = 6-10% -> 5.74-6.04)
    if "X-COP" in lbl:
        ax2.annotate("", xy=(5.95, yi), xytext=(val, yi),
                     arrowprops=dict(arrowstyle="->", color="#94a3b8", lw=2.0, ls="--"), zorder=3)
        ax2.text(5.97, yi, r"$b_{\rm HSE}$", va="center", ha="left", fontsize=7.4, color="#64748b", style="italic")

    ax2.errorbar(val, yi, xerr=sig, fmt=markers[i], ms=6.6, color=colors[i], mfc=mfc, mew=1.5,
                 ecolor=colors[i], elinewidth=1.8, capsize=3.5, zorder=5)

    if typ == "Forecast":
        txt_lbl = rf"$\pm {sig:.3f}$ ($1\sigma$ width)"
        x_txt = 5.42
    elif "SPARC" in lbl:
        txt_lbl = rf"${val:.3f}\pm {sig:.3f}$ (st; $\pm 1.09$ sys)"
        x_txt = 5.56
    elif "X-COP" in lbl:
        txt_lbl = rf"${val:.2f}\pm {sig:.2f}$ (raw)"
        x_txt = 4.55
    else:
        txt_lbl = rf"${val:.3f}\pm {sig:.3f}$"
        x_txt = max(val + sig + 0.04, 5.42)

    ha_use = "left"
    ax2.text(x_txt, yi, txt_lbl, va="center", ha=ha_use, fontsize=7.5, color="#111827",
             bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.88), zorder=6)

ax2.axhline(1.5, color="#9ca3af", ls="--", lw=1.0)
ax2.text(6.32, 1.63, "Current Data", ha="right", va="bottom", fontsize=7.7, color="#374151", style="italic")
ax2.text(6.32, 1.35, "Projected Stage-IV Precision", ha="right", va="top", fontsize=7.7, color="#b45309", style="italic")

ax2.set_yticks(y_idx); ax2.set_yticklabels([p[0] for p in probes], fontsize=8.0)
ax2.set_xlim(4.48, 6.38); ax2.set_ylim(-0.65, len(probes) - 0.30)
ax2.set_xlabel(r"Cross-Scale Partition Constant $\mathcal{R}$ ($\omega_c/\omega_b$ vs. $cH(z)/a_0(z)$)", fontsize=10.0)
ax2.set_title(r"(b) Cross-Scale Dual Convergence Audit ($\mathcal{R}_{\rm cosmo}\equiv\mathcal{R}_{\rm gal}$)", fontsize=10.2, fontweight="bold", pad=8)
ax2.grid(True, axis="x", ls=":", alpha=0.45)
ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=7.7, framealpha=0.95)

plt.tight_layout(pad=1.2)
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(OUT_FIG, f"Fig4_RPT_Dual_Convergence_Noether.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
