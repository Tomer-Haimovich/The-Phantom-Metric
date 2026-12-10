#!/usr/bin/env python3
"""Auto-generate 05_manuscript_latex/part5_numbers.tex from all 6 Part V JSONs."""
import os, json

PKG_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JSN_DIR = os.path.join(PKG_DIR, "04_metrics_json")
TEX_OUT = os.path.join(PKG_DIR, "05_manuscript_latex", "part5_numbers.tex")

m1 = json.load(open(os.path.join(JSN_DIR, "metrics_01_KiDS1000.json")))
m2 = json.load(open(os.path.join(JSN_DIR, "metrics_02_3D_heating.json")))
m3 = json.load(open(os.path.join(JSN_DIR, "metrics_03_mergers.json")))
m4 = json.load(open(os.path.join(JSN_DIR, "metrics_04_highz.json")))
m5 = json.load(open(os.path.join(JSN_DIR, "metrics_05_elliptical.json")))
m6 = json.load(open(os.path.join(JSN_DIR, "metrics_06_cosmology.json")))

def sci_tex(val, digits=2):
    s = f"{val:.{digits}e}"
    m, e = s.split("e")
    return f"{m}\\times 10^{{{int(e)}}}"

macros = [
    ("pFiveSISerr",        f"{m1['sis_unit_err_pct']:.4f}\\%"),
    ("pFiveChiRAR",        f"{m1['chi2_full48_PureRAR']:.1f}"),
    ("pFiveChiTwoGyr",     f"{m1['chi2_full48_2p0Gyr']:.1f}"),
    ("pFiveChiFiveGyr",    f"{m1['chi2_full48_5p0Gyr']:.1f}"),
    ("pFiveDchiTwoGyr",    f"{m1['dchi2_full48_2p0']:+.1f}"),
    ("pFiveDchiFiveGyr",   f"{m1['dchi2_full48_5p0']:+.1f}"),
    ("pFiveBinFourYoung",  f"{m1['bin4_dchi2_0p5']:+.1f}"),
    ("pFiveChiCosmHalf",   f"{m1['chi2_cosm48_0p5Gyr']:.1f}"),
    ("pFiveChiCosmTwo",    f"{m1['chi2_cosm48_2p0Gyr']:.1f}"),
    ("pFiveChiCosmFive",   f"{m1['chi2_cosm48_5p0Gyr']:.1f}"),
    ("pFiveDchiCosmHalf",  f"{m1['dchi2_cosm48_0p5']:+.1f}"),
    ("pFiveDchiCosmTwo",   f"{m1['dchi2_cosm48_2p0']:+.1f}"),
    ("pFiveDchiCosmFive",  f"{m1['dchi2_cosm48_5p0']:+.1f}"),
    ("pFiveDiskCtrlDrift", f"{m2['disk_ctrl_max_drift_pct']:.1f}\\%"),
    ("pFiveDwfCtrlDrift",  f"{m2['dwf_ctrl_max_drift_pct']:.1f}\\%"),
    ("pFiveDiskThick",     f"{m2['disk_net_thickening']:.2f}\\times"),
    ("pFiveDiskSHR",       f"{m2['disk_exp_sHR']:.3f}"),
    ("pFiveDiskSHRCtrl",   f"{m2['disk_ctrl_sHR']:.3f}"),
    ("pFiveDiskRinit",     f"{m2['disk_exp_R50_init']:.2f}"),
    ("pFiveDiskRfin",      f"{m2['disk_exp_R50_final']:.2f}"),
    ("pFiveDwfBound",      f"{m2['dwarf_exp_fbound_pct']:.1f}\\%"),
    ("pFiveDwfRadRatio",   f"{m2['dwarf_net_r50_ratio']:.2f}\\times"),
    ("pFiveDwfSigInit",    f"{m2['dwarf_exp_siglos_init']:.1f}"),
    ("pFiveDwfSigFin",     f"{m2['dwarf_exp_siglos_final']:.1f}"),
    ("pFivePramZeroTwoFive", sci_tex(m3["max_P_over_ram_025"], 2)),
    ("pFiveBulletLagRsoftHalf", f"{m3['bullet_lag_025_rsoft25_kpc']:+.1f}"),
    ("pFiveBulletLagLow",  f"{m3['bullet_lag_025_kpc']:+.2f}"),
    ("pFiveBulletGasSep",  f"{m3['bullet_sep_gas_025_kpc']:.1f}"),
    ("pFiveBulletLagEdge", f"{m3['bullet_lag_030_kpc']:+.2f}"),
    ("pFiveBulletLagKill", f"{m3['bullet_lag_042_kpc']:+.2f}"),
    ("pFiveChiDynIso",     f"{m4['chi2_dyn_iso']:.1f}"),
    ("pFiveChiStatIso",    f"{m4['chi2_stat_iso']:.1f}"),
    ("pFiveChiDynEFE",     f"{m4['chi2_dyn_e15']:.1f}"),
    ("pFiveADFobs",        f"{m4['ADF22_Vobs_kms']:.0f}\\pm {m4['ADF22_Verr_kms']:.0f}"),
    ("pFiveADFdyn",        f"{m4['ADF22_Vdyn_kms']:.1f}"),
    ("pFiveADFstat",       f"{m4['ADF22_Vstat_kms']:.1f}"),
    ("pFiveADFeOneFive",   f"{m4['ADF22_Ve15_kms']:.1f}"),
    ("pFiveKMOSNall",      f"{m4['KMOS3D_N_valid']}"),
    ("pFiveKMOSNcln",      f"{m4['KMOS3D_N_clean_flag0']}"),
    ("pFiveKMOSpctAll",    f"{m4['KMOS3D_pct_below_Phic_all']:.1f}\\%"),
    ("pFiveKMOSpctCln",    f"{m4['KMOS3D_pct_below_Phic_clean']:.1f}\\%"),
    ("pFiveSLACSN",        f"{m5['N_slacs']}"),
    ("pFiveSLACSmedDq",    f"{m5['slacs_med_dq']:+.3f}"),
    ("pFiveFFTdqMin",      f"{m5['fft_dq_min']:+.3f}"),
    ("pFiveFFTdqMax",      f"{m5['fft_dq_max']:+.3f}"),
    ("pFiveFFTfphMin",     f"{m5['fft_fph_min_pct']:.1f}\\%"),
    ("pFiveFFTfphMax",     f"{m5['fft_fph_max_pct']:.1f}\\%"),
    ("pFiveETGevacMin",    f"{m5['etg_hydro_min_evac_pct']:.1f}\\%"),
    ("pFiveETGmdbiMax",    f"{m5['etg_hydro_max_mdbi_over_mstar_pct']:.2f}\\%"),
    ("pFiveSLACSSalp",     f"{m5['slacs_med_ratio_salp']:.3f}"),
    ("pFiveSLACSChab",     f"{m5['slacs_med_ratio_chab']:.2f}\\times"),
    ("pFiveSLACSExpRE",    f"{m5['slacs_N_expelled_RE']}"),
    ("pFiveSLACSmaxPhiRE", sci_tex(m5["slacs_max_phi_RE"], 2)),
    ("pFiveSLACSrho",      f"{m5['slacs_spearman_rho']:+.3f}"),
    ("pFiveSLACSpval",     f"{m5['slacs_spearman_p']:.2f}"),
    ("pFiveSLTwoSN",       f"{m5['N_sl2s']}"),
    ("pFiveSLTwoSExpRE",   f"{m5['sl2s_N_expelled_Re']}"),
    ("pFiveSHeightAnchor", f"{m6['M025_S8']:.3f}"),
    ("pFiveSHeightUpper",  f"{m6['M030_S8']:.3f}"),
    ("pFiveShearLinLow",   f"{m6['M025_dCkk_lin_1000_pct']:+.1f}\\%"),
    ("pFiveShearHFLow",    f"{m6['M025_dCkk_HF_1000_pct']:+.1f}\\%"),
    ("pFiveShearLinUpper", f"{m6['M030_dCkk_lin_1000_pct']:+.1f}\\%"),
    ("pFiveShearHFUpper",  f"{m6['M030_dCkk_HF_1000_pct']:+.1f}\\%"),
    ("pFiveShearLinKill",  f"{m6['M042_dCkk_lin_1000_pct']:+.1f}\\%"),
    ("pFiveCMBAnchor",     f"{m6['M025_dClTT_pct']:.4f}\\%"),
    ("pFiveBAOAnchor",     f"{m6['M025_dBAO_pct']:+.4f}\\%"),
    ("pFiveLyaAnchor",     f"{m6['M025_dLya6_pct']:+.4f}\\%"),
]

with open(TEX_OUT, "w", encoding="utf-8") as f:
    f.write("% Auto-generated Part V numerical macros — DO NOT EDIT BY HAND\n")
    for k, v in macros:
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(f"[OK] Generated {len(macros)} Part V macros -> {TEX_OUT}")
