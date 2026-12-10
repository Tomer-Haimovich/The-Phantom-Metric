#!/usr/bin/env python3
"""Auto-generate 05_manuscript_latex/part6_numbers.tex from all 4 verified Part VI JSONs."""
import os, json, math

PKG_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JSN_DIR = os.path.join(PKG_DIR, "04_metrics_json")
TEX_OUT = os.path.join(PKG_DIR, "05_manuscript_latex", "part6_numbers.tex")

m1 = json.load(open(os.path.join(JSN_DIR, "metrics_01_G1_stability.json")))
m2 = json.load(open(os.path.join(JSN_DIR, "metrics_02_G2_compression.json")))
m3 = json.load(open(os.path.join(JSN_DIR, "metrics_03_G2b_sigma.json")))
m4 = json.load(open(os.path.join(JSN_DIR, "metrics_04_RPT.json")))

def sci_tex(val, digits=2):
    s = f"{val:.{digits}e}"
    m, e = s.split("e")
    return f"{m}\\times 10^{{{int(e)}}}"

phi_c    = float(m2.get("Phi_c_locked", 4.5e-6))
mchi_mp  = float(m2.get("Mchi_over_Mp", m2.get("M_chi_over_Mp", math.sqrt(phi_c))))
g_max    = float(m2.get("g_max", 2.0 * phi_c))
v_exp    = float(m2.get("v_exp_kms", math.sqrt(g_max) * 299792.458))
gal_e0   = float(m2.get("gal_min_E0R2", m2.get("locked_gal_min_E0R2", 0.916)))
grp_e0   = float(m2.get("grp_max_E0R2", m2.get("locked_grp_max_E0R2", -25.96)))

macros = [
    ("pSixMDBI",          f"{m1['M_DBI_locked_meV']:.3f}"),
    ("pSixHorndLam",      sci_tex(m1["horndeski_lambda0"], 2)),
    ("pSixHorndDFT",      sci_tex(m1["horndeski_max_dFT"], 2)),
    ("pSixHorndDGT",      sci_tex(m1["horndeski_max_dGT"], 2)),
    ("pSixDcTwoPsi",      f"{m1['dc2_psi_pct']:.2f}\\%"),
    ("pSixCminSolar",     f"{m1['c_minus_solar']:.2f}"),
    ("pSixCminDisk",      sci_tex(m1["c_minus_disk"], 2)),
    ("pSixCminFLRW",      sci_tex(m1["c_minus_flrw"], 2)),
    ("pSixLamMixPc",      f"{m1['lam_mix_flrw_pc']:.1f}"),
    ("pSixDiskKUVMeV",    f"{m1['disk_kUV_max_MeV']:.0f}"),
    ("pSixMinKUVMeV",     f"{m1['min_kUV_max_MeV']:.1f}"),
    ("pSixUVMarginDec",   f"{m1['min_UV_margin_decades']:.1f}"),
    ("pSixPhic",          f"{phi_c*1e6:.1f}\\times 10^{{-6}}"),
    ("pSixMchiMp",        f"{mchi_mp*1e3:.3f}\\times 10^{{-3}}"),
    ("pSixGmax",          f"{g_max*1e6:.1f}\\times 10^{{-6}}"),
    ("pSixVexp",          f"{v_exp:.1f}"),
    ("pSixGalMinE",       f"{gal_e0:.3f}"),
    ("pSixGrpMaxE",       f"{grp_e0:.2f}"),
    ("pSixZbare",         sci_tex(m3["z_bare"], 2)),
    ("pSixZgbOff",        f"{m3['z_gb_off']:.0f}"),
    ("pSixYinf",          f"{m3['y_inf_exact']:.2f}"),
    ("pSixYpumped",       f"{m3['y_pumped_worst']:.1f}"),
    ("pSixYcmb",          f"{m3['y_cmb']:.1f}"),
    ("pSixYzThree",       sci_tex(m3["y_z3"], 2)),
    ("pSixOmbThree",      sci_tex(m3["omb_z3"], 2)),
    ("pSixYzOne",         sci_tex(m3["y_z1"], 2)),
    ("pSixOmbOne",        sci_tex(m3["omb_z1"], 2)),
    ("pSixYtoday",        sci_tex(m3["y_today_worst"], 2)),
    ("pSixOneMinusB",     sci_tex(m3["one_minus_B_today"], 2)),
    ("pSixOmSigma",       sci_tex(m3["Omega_sigma_today"], 2)),
    ("pSixRhoGbOff",      sci_tex(m3["rho_sigma_over_rhoc_gboff"], 2)),
    ("pSixRhoCMB",        sci_tex(m3["rho_sigma_over_rhoc_cmb"], 2)),
    ("pSixOdeErrPct",     f"{m3['ode_check_err_pct']:+.2f}\\%"),
    ("pSixHinf",          f"{m4['H_inf_kms']:.2f}"),
    ("pSixAzeroInf",      sci_tex(m4["a0_inf_ms2"], 3)),
    ("pSixGammaZero",     f"{m4['dbi_025']['gamma0']:.1f}"),
    ("pSixDriftPct",      f"{abs(m4['dbi_025']['drift_BBN_to_z0_pct']):.2f}\\%"),
    ("pSixAtrans",        f"{m4['dbi_025']['a_trans_w05']:.2f}"),
    ("pSixTtransGyr",     f"{m4['dbi_025']['t_future_trans_Gyr']:.1f}"),
    ("pSixRsparc",        f"{m4['R_sparc']:.3f}"),
    ("pSixRmuse",         f"{m4['R_muse_z1']:.3f}"),
    ("pSixSigPlMuse",     f"{m4['tension_planck_vs_muse_sig']:+.2f}\\sigma"),
    ("pSixSigJntSparc",   f"{m4['tension_joint_vs_sparc_stat_sig']:+.2f}\\sigma"),
]

with open(TEX_OUT, "w", encoding="utf-8") as f:
    f.write("% Auto-generated Part VI numerical macros — DO NOT EDIT BY HAND\n")
    for k, v in macros:
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(f"[OK] Generated {len(macros)} Part VI macros -> {TEX_OUT}")
