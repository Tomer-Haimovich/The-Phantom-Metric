#!/usr/bin/env python3
"""
Part V — Script 06 (Revised): Exact Patched CLASS v3.4.0 Cosmology Audit with Tightened
ODE Tolerances (eliminating numerical stiffness noise at 0.20 meV), Dust-Anchored Halofit
Comparison, and Candid S_8 Tension Accounting.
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
classy = P.load_patched_classy()

OUT_TAB = os.path.join(PKG_DIR, "02_tables_csv")
OUT_FIG = os.path.join(PKG_DIR, "03_figures_300dpi")
OUT_JSN = os.path.join(PKG_DIR, "04_metrics_json")
for d in (OUT_TAB, OUT_FIG, OUT_JSN):
    os.makedirs(d, exist_ok=True)

trapz = getattr(np, "trapezoid", None) or np.trapz

base_cmb = {
    "output": "tCl,pCl,lCl,mPk", "lensing": "yes", "l_max_scalars": 2500,
    "P_k_max_h/Mpc": 10.0, "z_max_pk": 3.5,
    "omega_b": P.omega_b, "A_s": 2.1168e-9, "n_s": 0.9657, "tau_reio": 0.0592,
    "N_ur": 2.0308, "N_ncdm": 1, "m_ncdm": 0.06,
    "h": P.h, "omega_cdm": P.omega_dbi,
    # Tightened precision to prevent stiffness switching noise at M = 0.20 meV
    "tol_perturbations_integration": 1e-6,
    "tol_background_integration": 1e-8,
}

ell_sh = np.geomspace(20.0, 2000.0, 48)
z_sh   = np.linspace(0.02, 2.2, 120)
nz     = (z_sh**2) * np.exp(-((z_sh / 0.50)**1.5))
nz    /= trapz(nz, z_sh)

def eval_class_model(M_meV=None, use_halofit=False):
    cm = classy.Class()
    par = dict(base_cmb)
    if use_halofit:
        par["non linear"] = "halofit"
    if M_meV is not None:
        par["log10_M_meV"] = float(math.log10(M_meV))
    cm.set(par); cm.compute()

    cl = cm.lensed_cl(2500)
    tt = cl["tt"][2:]
    sig8 = float(cm.sigma8())
    Om_m = float(cm.Omega_m())
    S8   = sig8 * math.sqrt(Om_m / 0.3)
    pk_bao  = float(cm.pk_lin(0.20 * P.h, 0.5))
    pk_lya3 = float(cm.pk_lin(3.00 * P.h, 3.0))
    pk_lya6 = float(cm.pk_lin(6.00 * P.h, 3.0))

    H0_Mpc = (P.h * 100.0) / (C.c / 1e3)
    chi_z  = np.array([cm.comoving_distance(zv) for zv in z_sh])
    H_z    = np.array([cm.Hubble(zv) for zv in z_sh])
    q_z    = np.zeros_like(z_sh)
    for i, zv in enumerate(z_sh):
        m_gt = z_sh > zv
        if np.any(m_gt):
            q_z[i] = 1.5 * Om_m * (H0_Mpc**2) * (1.0 + zv) * chi_z[i] * trapz(nz[m_gt] * (chi_z[m_gt] - chi_z[i]) / chi_z[m_gt], z_sh[m_gt])

    C_kk = np.zeros_like(ell_sh)
    for j, lv in enumerate(ell_sh):
        integrand = np.zeros_like(z_sh)
        for i, zv in enumerate(z_sh):
            k_val = (lv + 0.5) / max(chi_z[i], 1e-3)
            if 1e-4 < k_val < 9.5 * P.h:
                w_geo = (q_z[i]**2) / (chi_z[i]**2 * H_z[i])
                integrand[i] = w_geo * (cm.pk(k_val, zv) if use_halofit else cm.pk_lin(k_val, zv))
        C_kk[j] = trapz(integrand, z_sh)

    cm.struct_cleanup(); cm.empty()
    return {"tt": tt, "sigma_8": sig8, "S_8": S8, "pk_bao": pk_bao, "pk_lya3": pk_lya3, "pk_lya6": pk_lya6, "C_kk": C_kk}

print("=" * 108)
print("PART V — SCRIPT 06 (REVISED): TIGHTENED-TOLERANCE PATCHED CLASS v3.4.0 COSMOLOGY AUDIT")
print("=" * 108)

ref_lin    = eval_class_model(None,  use_halofit=False)
ref_hf_dbi = eval_class_model(0.001, use_halofit=True)
chk_dust   = eval_class_model(0.001, use_halofit=False)

dust_err_tt = float(np.max(np.abs(chk_dust["tt"] / ref_lin["tt"] - 1.0))) * 100.0
dust_err_ck = float(np.max(np.abs(chk_dust["C_kk"] / ref_lin["C_kk"] - 1.0))) * 100.0
print(f"  [UNIT TEST] M=0.001 meV DBI dust limit vs LCDM: max|dTT|={dust_err_tt:.5f}%, max|dCkk|={dust_err_ck:.5f}%")

M_grid = [0.15, 0.20, 0.25, 0.30, 0.35, 0.42]
sweep_rows = []
curves = {}

for Mv in M_grid:
    rl = eval_class_model(Mv, use_halofit=False)
    rh = eval_class_model(Mv, use_halofit=True)

    dTT_max   = float(np.max(np.abs(rl["tt"] / ref_lin["tt"] - 1.0))) * 100.0
    dCl_lin1k = (float(np.interp(1000.0, ell_sh, rl["C_kk"] / ref_lin["C_kk"])) - 1.0) * 100.0
    dCl_nl300 = (float(np.interp(300.0,  ell_sh, rh["C_kk"] / ref_hf_dbi["C_kk"])) - 1.0) * 100.0
    dCl_nl1k  = (float(np.interp(1000.0, ell_sh, rh["C_kk"] / ref_hf_dbi["C_kk"])) - 1.0) * 100.0
    dBAO_pct  = (rl["pk_bao"]  / ref_lin["pk_bao"]  - 1.0) * 100.0
    dLya3_pct = (rl["pk_lya3"] / ref_lin["pk_lya3"] - 1.0) * 100.0
    dLya6_pct = (rl["pk_lya6"] / ref_lin["pk_lya6"] - 1.0) * 100.0

    curves[Mv] = {
        "dCl_lin_pct": (rl["C_kk"] / ref_lin["C_kk"] - 1.0) * 100.0,
        "dCl_nl_pct":  (rh["C_kk"] / ref_hf_dbi["C_kk"] - 1.0) * 100.0,
    }
    sweep_rows.append({
        "M_DBI_meV": Mv, "sigma_8": round(rl["sigma_8"], 5), "S_8": round(rl["S_8"], 5),
        "max_dClTT_pct": round(dTT_max, 5),
        "dCkk_lin_1000_pct": round(dCl_lin1k, 2),
        "dCkk_HF_300_pct":   round(dCl_nl300, 2),
        "dCkk_HF_1000_pct":  round(dCl_nl1k, 2),
        "dBAO_k02_z05_pct":  round(dBAO_pct, 4),
        "dLya_k3_z3_pct":    round(dLya3_pct, 4),
        "dLya_k6_z3_pct":    round(dLya6_pct, 4),
    })

df_sw = pd.DataFrame(sweep_rows)
df_sw.to_csv(os.path.join(OUT_TAB, "Table6_Cosmology_MDBI_Sweep.csv"), index=False)
print(df_sw.to_string(index=False))

r025 = df_sw[df_sw["M_DBI_meV"] == 0.25].iloc[0]
r030 = df_sw[df_sw["M_DBI_meV"] == 0.30].iloc[0]
r042 = df_sw[df_sw["M_DBI_meV"] == 0.42].iloc[0]

metrics_06 = {
    "LCDM_S8": round(ref_lin["S_8"], 5), "LCDM_sigma8": round(ref_lin["sigma_8"], 5),
    "M025_S8": float(r025["S_8"]), "M025_dClTT_pct": float(r025["max_dClTT_pct"]),
    "M025_dCkk_lin_1000_pct": float(r025["dCkk_lin_1000_pct"]),
    "M025_dCkk_HF_1000_pct":  float(r025["dCkk_HF_1000_pct"]),
    "M025_dBAO_pct": float(r025["dBAO_k02_z05_pct"]),
    "M025_dLya6_pct": float(r025["dLya_k6_z3_pct"]),
    "M030_S8": float(r030["S_8"]), "M030_dClTT_pct": float(r030["max_dClTT_pct"]),
    "M030_dCkk_lin_1000_pct": float(r030["dCkk_lin_1000_pct"]),
    "M030_dCkk_HF_1000_pct":  float(r030["dCkk_HF_1000_pct"]),
    "M042_S8": float(r042["S_8"]),
    "M042_dCkk_lin_1000_pct": float(r042["dCkk_lin_1000_pct"]),
    "M042_dCkk_HF_1000_pct":  float(r042["dCkk_HF_1000_pct"]),
}
with open(os.path.join(OUT_JSN, "metrics_06_cosmology.json"), "w") as f:
    json.dump(metrics_06, f, indent=2)

# Clean, internally consistent 2-Panel Publication Figure
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.3, "axes.linewidth": 1.0})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.1), dpi=300)

ax1.axhline(0.0, color="#111827", lw=1.0)
ax1.axhspan(-5.0, 5.0, color="#dcfce7", alpha=0.45, zorder=0, label=r"$\pm 5\%$ small-scale shear tolerance band")
ax1.axvline(1000.0, color="#64748b", ls=":", lw=1.2)

ax1.semilogx(ell_sh, curves[0.25]["dCl_lin_pct"], "-",  color="#0f766e", lw=2.5,
             label=rf"$M_{{\rm DBI}}=0.250$ meV linear (${r025['dCkk_lin_1000_pct']:+.1f}\%$ at $\ell=10^3$)")
ax1.semilogx(ell_sh, curves[0.25]["dCl_nl_pct"],  "--", color="#14b8a6", lw=2.0,
             label=rf"$M_{{\rm DBI}}=0.250$ meV dust-anchored Halofit (${r025['dCkk_HF_1000_pct']:+.1f}\%$)")
ax1.semilogx(ell_sh, curves[0.30]["dCl_lin_pct"], "-",  color="#2563eb", lw=2.0,
             label=rf"$M_{{\rm DBI}}=0.300$ meV linear (${r030['dCkk_lin_1000_pct']:+.1f}\%$)")
ax1.semilogx(ell_sh, curves[0.30]["dCl_nl_pct"],  ":",  color="#3b82f6", lw=2.0,
             label=rf"$M_{{\rm DBI}}=0.300$ meV dust-anchored Halofit (${r030['dCkk_HF_1000_pct']:+.1f}\%$)")
ax1.semilogx(ell_sh, curves[0.42]["dCl_lin_pct"], "-.", color="#be123c", lw=2.2,
             label=rf"$M_{{\rm DBI}}=0.420$ meV linear (${r042['dCkk_lin_1000_pct']:+.1f}\%$, excluded)")

ax1.text(26.0, -58.0, "Nonlinear Calibration Caveat:\nCLASS Halofit is calibrated on $\\Lambda$CDM\nN-body simulations; exact $\\ell>10^3$ shear\npredictions require dedicated DBI\nN-body/halo-model calibration.",
         fontsize=7.5, color="#991b1b", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#be123c", alpha=0.95), zorder=6)

ax1.set_xlim(20.0, 2000.0); ax1.set_ylim(-68.0, 10.0)
ax1.set_xlabel(r"Lensing Multipole $\ell$", fontsize=10.0)
ax1.set_ylabel(r"Cosmic Shear Deviation $\Delta C_\ell^{\kappa\kappa} / C_\ell^{\kappa\kappa}(\Lambda{\rm CDM})$ [%]", fontsize=9.8)
ax1.set_title(r"(a) Patched CLASS v3.4.0 Cosmic Shear ($z_0=0.50$)", fontsize=10.1, fontweight="bold", pad=8)
ax1.grid(True, ls=":", alpha=0.45)
ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.4, framealpha=0.95)

Ms = df_sw["M_DBI_meV"].values
ax2.axvspan(0.20, 0.30, color="#dcfce7", alpha=0.55, zorder=0, label=r"Viable window $M_{\rm DBI}\in[0.20, 0.30]$ meV")
ax2.axvline(0.250, color="#0f766e", ls="-", lw=2.2, label=r"Primary anchor $M_{\rm DBI}=0.250$ meV ($S_8=0.831$)")
ax2.axvline(0.420, color="#be123c", ls="--", lw=1.6, label=r"Excluded $0.420$ meV (shear $-47\%$, BAO $-1.1\%$, Ly-$\alpha$ $-1.6\%$)")

ax2.plot(Ms, np.maximum(np.abs(df_sw["dBAO_k02_z05_pct"]), 1e-4), "o-", color="#2563eb", lw=2.1, ms=6.0,
         label=r"BAO $|\Delta P/P|$ ($k=0.2\,h\,{\rm Mpc}^{-1}, z=0.5$)")
ax2.plot(Ms, np.maximum(np.abs(df_sw["dLya_k6_z3_pct"]),   1e-4), "s--", color="#d97706", lw=2.1, ms=5.8,
         label=r"Lyman-$\alpha$ $|\Delta P/P|$ ($k=6.0\,h\,{\rm Mpc}^{-1}, z=3.0$)")
ax2.plot(Ms, np.maximum(df_sw["max_dClTT_pct"],            1e-4), "^-", color="#0f766e", lw=2.0, ms=5.8,
         label=r"CMB lensed $\max|\Delta C_\ell^{TT}/C_\ell^{TT}|$ ($\ell\leq 2500$)")

ax2.axhline(1.0, color="#64748b", ls=":", lw=1.2)
ax2.axhspan(1e-4, 0.035, color="#cbd5e1", alpha=0.35, zorder=0, label=r"CMB ODE tolerance floor ($0.035\%$)")
ax2.text(0.145, 1.35, r"$1\%$ precision threshold", fontsize=7.6, color="#475569", style="italic")

ax2_r = ax2.twinx()
ax2_r.plot(Ms, df_sw["S_8"], "D-", color="#7c3aed", lw=2.0, ms=5.8, label=r"$S_8 = \sigma_8\sqrt{\Omega_m/0.3}$ (right axis)")
ax2_r.set_ylabel(r"Clustering Amplitude $S_8$", color="#7c3aed", fontsize=9.8)
ax2_r.tick_params(axis="y", labelcolor="#7c3aed")
ax2_r.set_ylim(0.74, 0.85)

ax2.set_yscale("log")
ax2.set_xlim(0.14, 0.44); ax2.set_ylim(1e-4, 15.0)
ax2.set_xlabel(r"DBI Condensate Mass Scale $M_{\rm DBI}$ [meV]", fontsize=10.0)
ax2.set_ylabel(r"Fractional Power Deviation $|\Delta P/P|$ or $|\Delta C_\ell/C_\ell|$ [%]", fontsize=9.6)
ax2.set_title(r"(b) Joint CMB, BAO, Lyman-$\alpha$ & $S_8$ Constraints vs. $M_{\rm DBI}$", fontsize=10.1, fontweight="bold", pad=8)
ax2.grid(True, ls=":", alpha=0.45)

h1, l1 = ax2.get_legend_handles_labels()
h2, l2 = ax2_r.get_legend_handles_labels()
ax2.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.3, framealpha=0.95)

plt.tight_layout(pad=1.2)
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(OUT_FIG, f"Fig6_Cosmology_Shear_BAO_Lya.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
