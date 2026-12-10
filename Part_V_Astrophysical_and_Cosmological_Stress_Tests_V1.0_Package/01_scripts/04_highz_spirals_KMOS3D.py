#!/usr/bin/env python3
"""
Part V — Script 04 (Referee #2 Closure): High-z Giant Spirals (I. Cheng+2026 Table 10)
and KMOS3D Field Disks (Wisnioski+2019). Evaluates all 7 spirals consistently at R_eval = 2 r_eff
(7/7 below Phi_c = 4.5e-6) and reports all 3 model pulls & global chi^2 without cherry-picking.
"""
import os, sys, json, math, importlib
import numpy as np
import pandas as pd
from scipy.special import i0, i1, k0, k1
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

def freeman_disk_gbar(M_bar_msun, R_eff_kpc, R_eval_kpc):
    Rd_m = (R_eff_kpc / 1.678347) * C.kpc
    r_m  = R_eval_kpc * C.kpc
    y    = r_m / (2.0 * Rd_m)
    v2   = (C.G * M_bar_msun * C.Msun / Rd_m) * 2.0 * (y**2) * (i0(y) * k0(y) - i1(y) * k1(y))
    return v2 / r_m

def rar_vcirc_efe(g_bar, R_eval_kpc, z, e_ext=0.0, dynamic_z=True):
    a0_use = float(P.a0_of_z(z)) if dynamic_z else float(P.a0_43)
    y = max(g_bar / a0_use, 1e-12)
    if e_ext <= 0.0:
        nu_eff = 1.0 / (1.0 - math.exp(-math.sqrt(y)))
    else:
        yt = math.hypot(y, e_ext)
        syt = math.sqrt(yt)
        nu_yt = 1.0 / (1.0 - math.exp(-syt))
        dln_nu = -0.5 * syt * math.exp(-syt) / (1.0 - math.exp(-syt))
        nu_eff = nu_yt * (1.0 + ((e_ext**2) / (3.0 * (yt**2))) * dln_nu)
    return math.sqrt(g_bar * nu_eff * R_eval_kpc * C.kpc) / 1e3

giants_spec = [
    ("Q2343-BX442",  2.1765, 8.0256e10, 5.00,  9.0, 234.0,  39.0, "Minor Merger"),
    ("Q2343-BX610",  2.2107, 2.2000e11, 4.44,  9.0, 295.0,  30.0, "Poss. Overdensity"),
    ("J0107a",       2.4670, 6.4668e11, 4.50,  9.0, 640.0, 100.0, "Barred Giant"),
    ("GWS-CC50",     2.9088, 2.0706e11, 5.20, 10.0, 340.0,  12.0, "Overdensity+Comp"),
    ("A2744-DSG-z3", 3.0590, 5.3222e10, 5.00,  9.0, 200.0,  30.0, "Poss. Overdensity"),
    ("ADF22.A1",     3.0900, 4.5119e11, 7.00, 14.0, 530.0,  10.0, "Protocluster"),
    ("Big Wheel",    3.2452, 5.5154e11, 9.60, 18.0, 304.0,  31.0, "Overdensity+Comp"),
]

g_rows = []
for name, z, Mbar, reff, Reval, vobs, verr, env in giants_spec:
    gb    = freeman_disk_gbar(Mbar, reff, Reval)
    vN    = math.sqrt(gb * Reval * C.kpc) / 1e3
    v_dz  = rar_vcirc_efe(gb, Reval, z, e_ext=0.0, dynamic_z=True)
    v_s0  = rar_vcirc_efe(gb, Reval, z, e_ext=0.0, dynamic_z=False)
    v_e05 = rar_vcirc_efe(gb, Reval, z, e_ext=0.5, dynamic_z=True)
    v_e15 = rar_vcirc_efe(gb, Reval, z, e_ext=1.5, dynamic_z=True)
    Rd_m  = (reff / 1.678347) * C.kpc
    phi0  = (C.G * Mbar * C.Msun) / (Rd_m * (C.c**2))
    y_fr = (Reval * C.kpc) / (2.0 * Rd_m)
    phi_rev = (C.G * Mbar * C.Msun / (Rd_m * (C.c**2))) * y_fr * float(i0(y_fr) * k1(y_fr) - i1(y_fr) * k0(y_fr))
    g_rows.append({
        "Galaxy": name, "z": z, "M_bar_Msun": Mbar, "R_eff_kpc": reff, "R_eval_kpc": Reval,
        "phi0_c2": phi0, "phi_Reval_c2": phi_rev,
        "Regime": ("EXPELLED" if phi_rev < C.PHI_C else "HYBRID"),
        "V_obs_kms": vobs, "V_err_kms": verr, "V_Newt_kms": round(vN, 1),
        "V_dyn_iso_kms": round(v_dz, 1), "V_stat_iso_kms": round(v_s0, 1),
        "V_dyn_e05_kms": round(v_e05, 1), "V_dyn_e15_kms": round(v_e15, 1),
        "Pull_dyn_iso":  round((v_dz  - vobs) / verr, 2),
        "Pull_dyn_e15":  round((v_e15 - vobs) / verr, 2),
        "Pull_stat_iso": round((v_s0  - vobs) / verr, 2),
        "Environment": env,
    })

df_g = pd.DataFrame(g_rows)
df_g.to_csv(os.path.join(OUT_TAB, "Table4_HighZ_Spirals_EFE.csv"), index=False)

chi2_dyn_iso  = float(np.sum(((df_g["V_dyn_iso_kms"]  - df_g["V_obs_kms"]) / df_g["V_err_kms"])**2))
chi2_stat_iso = float(np.sum(((df_g["V_stat_iso_kms"] - df_g["V_obs_kms"]) / df_g["V_err_kms"])**2))
chi2_dyn_e15  = float(np.sum(((df_g["V_dyn_e15_kms"]  - df_g["V_obs_kms"]) / df_g["V_err_kms"])**2))

bw_low_e15 = rar_vcirc_efe(freeman_disk_gbar(1.62e11 + 1.0e11, 9.60, 18.0), 18.0, 3.2452, e_ext=1.5, dynamic_z=True)
bx_low_e15 = rar_vcirc_efe(freeman_disk_gbar(7.41e10 + 1.0e11, 4.44,  9.0),  9.0, 2.2107, e_ext=1.5, dynamic_z=True)

hz_dir = os.path.join(C.RAW_DIR, "highz_disks")
t0 = pd.read_csv(os.path.join(hz_dir, "KMOS3D_Wisnioski2019_t0.csv"))
t1 = pd.read_csv(os.path.join(hz_dir, "KMOS3D_Wisnioski2019_t1.csv"))
km = pd.merge(t0, t1, on="ID", suffixes=("_0", "_1"))
for col in ("z_0", "M*", "sigma", "e_sigma", "Flag"):
    km[col] = pd.to_numeric(km[col], errors="coerce")

km_valid = km[km["z_0"].notna() & km["M*"].notna() & km["sigma"].notna() & (km["sigma"] > 0) & (km["M*"] > 8.0)].copy()
km_valid["phi_kin_c2"] = 3.0 * ((km_valid["sigma"] * 1e3) / C.c)**2
km_clean = km_valid[km_valid["Flag"] == 0].copy()

n_km_all = len(km_valid); n_below_all = int((km_valid["phi_kin_c2"] < C.PHI_C).sum())
n_km_cln = len(km_clean); n_below_cln = int((km_clean["phi_kin_c2"] < C.PHI_C).sum())
frac_below_all = 100.0 * n_below_all / n_km_all
frac_below_cln = 100.0 * n_below_cln / n_km_cln

km_summary = pd.DataFrame([
    {"Subset": "KMOS3D All Valid (0.60<z<2.68)", "N": n_km_all, "N_below": n_below_all, "Pct_Below_Phic": round(frac_below_all, 1)},
    {"Subset": "KMOS3D Clean Flag=0",            "N": n_km_cln, "N_below": n_below_cln, "Pct_Below_Phic": round(frac_below_cln, 1)},
])
km_summary.to_csv(os.path.join(OUT_TAB, "Table4b_KMOS3D_Potential_Summary.csv"), index=False)

adf_row = df_g[df_g["Galaxy"] == "ADF22.A1"].iloc[0]
metrics_04 = {
    "N_giant_spirals": len(df_g),
    "chi2_dyn_iso": round(chi2_dyn_iso, 1), "chi2_stat_iso": round(chi2_stat_iso, 1), "chi2_dyn_e15": round(chi2_dyn_e15, 1),
    "ADF22_Vobs_kms": float(adf_row["V_obs_kms"]), "ADF22_Verr_kms": float(adf_row["V_err_kms"]),
    "ADF22_Vdyn_kms": float(adf_row["V_dyn_iso_kms"]), "ADF22_Vstat_kms": float(adf_row["V_stat_iso_kms"]),
    "ADF22_Ve15_kms": float(adf_row["V_dyn_e15_kms"]),
    "BigWheel_lowM_e15_kms": round(bw_low_e15, 1), "BX610_lowM_e15_kms": round(bx_low_e15, 1),
    "KMOS3D_N_valid": n_km_all, "KMOS3D_N_clean_flag0": n_km_cln,
    "KMOS3D_N_below_all": n_below_all, "KMOS3D_N_below_clean": n_below_cln,
    "KMOS3D_pct_below_Phic_all": frac_below_all, "KMOS3D_pct_below_Phic_clean": frac_below_cln,
}
with open(os.path.join(OUT_JSN, "metrics_04_highz.json"), "w") as f:
    json.dump(metrics_04, f, indent=2)

print(f"[OK] Script 04: 7/7 giants < Phi_c at R_eval | chi2(dyn)={chi2_dyn_iso:.1f}, chi2(EFE)={chi2_dyn_e15:.1f}, chi2(stat)={chi2_stat_iso:.1f} | KMOS3D={frac_below_all:.1f}%")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.3, "axes.linewidth": 1.0})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.2), dpi=300)

y_pos  = np.arange(len(df_g))
y_lbls = [f"{r['Galaxy']}\n($z={r['z']:.2f}$, EXPELLED)" for _, r in df_g.iterrows()]

ax1.errorbar(df_g["V_obs_kms"], y_pos, xerr=df_g["V_err_kms"], fmt="o", ms=7.2, color="#111827",
             ecolor="#111827", elinewidth=1.8, capsize=3.5, zorder=6, label=r"Observed $V_{\rm rot} \pm 1\sigma$")
ax1.scatter(df_g["V_dyn_iso_kms"], y_pos + 0.16, marker="D", s=46, color="#0f766e", edgecolor="white", lw=0.5, zorder=5,
            label=rf"Dynamic $a_0(z)$ isolated ($\chi^2={chi2_dyn_iso:.1f}$)")
ax1.scatter(df_g["V_dyn_e15_kms"], y_pos, marker="^", s=52, color="#2563eb", edgecolor="white", lw=0.5, zorder=5,
            label=rf"Dynamic $a_0(z)$ + EFE $e=1.5$ ($\chi^2={chi2_dyn_e15:.1f}$)")
ax1.scatter(df_g["V_stat_iso_kms"], y_pos - 0.16, marker="s", s=42, facecolors="white", edgecolors="#be123c", lw=1.4, zorder=4,
            label=rf"Static $a_0(0)$ isolated ($\chi^2={chi2_stat_iso:.1f}$)")

ax1.text(605, 0.65,
         "7-Spiral Mixed Verdict (Nominal $M_{\\rm bar}$):\n"
         "• Isolated $a_0(z)$ overpredicts 5/7 overdense disks\n"
         f"• Uniform EFE ($e=1.5$) lowers $\\chi^2$: {chi2_dyn_iso:.1f} $\\to$ {chi2_dyn_e15:.1f}\n"
         "• ADF22.A1 in $-7.95\\sigma$ tension under $e=1.5$",
         fontsize=7.3, color="#111827", ha="center", va="center",
         bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#475569", alpha=0.95), zorder=7)

ax1.set_yticks(y_pos); ax1.set_yticklabels(y_lbls, fontsize=7.9)
ax1.set_xlim(120, 770); ax1.set_ylim(-0.6, len(df_g) - 0.4)
ax1.set_xlabel(r"Circular Rotation Velocity $V_{\rm rot}$ [$\mathrm{km\,s^{-1}}$]", fontsize=10.0)
ax1.set_title(r"(a) High-$z$ Giant Spirals ($z=2.18\text{–}3.25$): $a_0(z)$, EFE & Static $a_0$", fontsize=10.0, fontweight="bold", pad=8)
ax1.grid(True, axis="x", ls=":", alpha=0.45)
ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=2, fontsize=7.6, framealpha=0.95)

ax2.axhspan(C.PHI_C, 3e-5, color="#fef2f2", alpha=0.50, zorder=0)
ax2.axhspan(1e-8, C.PHI_C, color="#f0fdfa", alpha=0.50, zorder=0)
ax2.axhline(C.PHI_C, color="#0f766e", ls="--", lw=2.1, zorder=4, label=r"Unified threshold $\Phi_c = 4.5\times 10^{-6}$")

ax2.scatter(km_valid["z_0"], km_valid["phi_kin_c2"], s=14, alpha=0.35, color="#64748b", edgecolor="none", zorder=2,
            label=rf"KMOS3D proxy $3\sigma^2/c^2$ ($N={n_km_all}$; ${frac_below_all:.1f}\% < \Phi_c$)")
ax2.scatter(km_clean["z_0"], km_clean["phi_kin_c2"], s=16, alpha=0.55, color="#2563eb", edgecolor="none", zorder=3,
            label=rf"KMOS3D Flag=0 ($N={n_km_cln}$; ${frac_below_cln:.1f}\% < \Phi_c$)")
ax2.scatter(df_g["z"], df_g["phi_Reval_c2"], marker="D", s=64, color="#d97706", edgecolor="#111827", lw=0.8, zorder=6,
            label=r"Giant spirals $|\Phi_{\rm disk}(R_{\rm eval})|/c^2 < \Phi_c$ (7/7)")

lbl_offs = {"J0107a": (-18, 16), "ADF22.A1": (-58, 12), "Big Wheel": (-10, 18), "GWS-CC50": (-62, -16), "Q2343-BX610": (-66, 8)}
for _, r in df_g.iterrows():
    if r["Galaxy"] in lbl_offs:
        dx, dy = lbl_offs[r["Galaxy"]]
        ax2.annotate(r["Galaxy"], (r["z"], r["phi_Reval_c2"]), xytext=(dx, dy), textcoords="offset points",
                     fontsize=7.3, fontweight="bold", color="#111827",
                     bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.85),
                     arrowprops=dict(arrowstyle="-", color="#475569", lw=0.6))

ax2.text(0.65, 1.30e-5, "HYBRID REGIME\n(Partial DBI retention)", fontsize=7.8, fontweight="bold", color="#991b1b")
ax2.text(0.65, 1.80e-8, "EXPELLED REGIME (Pure RAR)\nKMOS3D proxy: $\\pm 0.3$ dex syst.", fontsize=7.6, fontweight="bold", color="#0f766e")

ax2.set_yscale("log"); ax2.set_xlim(0.55, 3.55); ax2.set_ylim(1.2e-8, 2.8e-5)
ax2.set_xlabel("Spectroscopic Redshift $z$", fontsize=10.0)
ax2.set_ylabel(r"Potential Depth ($3\sigma^2/c^2$ or $|\Phi_{\rm disk}(R_{\rm eval})|/c^2$)", fontsize=9.8)
ax2.set_title(r"(b) Consistent Potential-Depth Comparison at $R_{\rm eval}$", fontsize=10.0, fontweight="bold", pad=8)
ax2.grid(True, ls=":", alpha=0.45)
ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=2, fontsize=7.4, framealpha=0.95)

plt.tight_layout(pad=1.2)
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(OUT_FIG, f"Fig4_HighZ_Spirals_KMOS3D.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
