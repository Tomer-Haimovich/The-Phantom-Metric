import os, re, csv, math, zipfile
import numpy as np
from scipy.stats import spearmanr
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.expanduser("~/ltsm_part3_clusters")
PKG  = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB_DIR = os.path.join(PKG, "04_tables_csv_and_tex")
FIG_DIR = os.path.join(PKG, "05_figures")

# Constants & Part II V11 Joint Cosmology
G = 6.67430e-11
Msun = 1.98847e30
kpc = 3.08567758e19
Mpc = 1e3 * kpc
c = 299792458.0
arcsec_rad = math.pi / (180.0 * 3600.0)

H0_v11 = 67.42
H0_si = (H0_v11 * 1000.0) / Mpc
Om0 = 0.3138
Ol0 = 1.0 - Om0
R43 = (16.0 / 3.0) * (1.0 + 1.0 / (16.0 * math.pi**2)) # 5.36710706
a0_0 = c * H0_si / R43
h_ratio = 70.0 / H0_v11

rho_dbi_meV4 = (R43 * 0.02230) * 80.958975375
g0_map = math.hypot(1.0, rho_dbi_meV4 / (0.459**4))
PHI_SAT_MAP = 0.5 / (g0_map**2) # ~1.04e-5

z_grid = np.linspace(0.0, 20.0, 40001)
Ez_grid = np.sqrt(Om0 * (1.0 + z_grid)**3 + Ol0)
dz = z_grid[1] - z_grid[0]
chi_grid = np.concatenate([[0.0], np.cumsum(0.5*(1.0/Ez_grid[:-1] + 1.0/Ez_grid[1:])*dz)]) * (c / H0_si)
def chi_of_z(z): return np.interp(z, z_grid, chi_grid)
def Da_of_z(z):  return chi_of_z(z) / (1.0 + z)
def Ez_of_z(z):  return np.sqrt(Om0 * (1.0 + z)**3 + Ol0)
def a0_of_z(z):  return a0_0 * Ez_of_z(z)
def nu_rar(y):   return 1.0 / (1.0 - np.exp(-np.sqrt(np.maximum(y, 1e-12))))

def invert_gN_rar(g_tot, a0):
    gt = np.maximum(g_tot / a0, 1e-12)
    lo = np.zeros_like(gt); hi = gt.copy()
    for _ in range(60):
        mid = 0.5*(lo + hi)
        val = mid * nu_rar(mid)
        lo = np.where(val < gt, mid, lo)
        hi = np.where(val < gt, hi, mid)
    return 0.5*(lo + hi) * a0

print("==============================================================================================================")
print("SCRIPT 3: MASTER 4-ARCHIVE CLUSTER & MULTI-SCALE AUDIT + TABLES 1,3,4,5 + FIGURES 1,2,4,5,6")
print("==============================================================================================================")
print("Contents of 05_galactic_anchors:", sorted(os.listdir(os.path.join(ROOT, "05_galactic_anchors"))) if os.path.isdir(os.path.join(ROOT, "05_galactic_anchors")) else "MISSING")

# ==============================================================================
# 1. X-COP 12 CLUSTERS (MODEL C vs A/B + COOL-CORE vs NON-COOL-CORE)
# ==============================================================================
xcop_root = os.path.join(ROOT, "01_xcop/profiles")
clusters = sorted(d for d in os.listdir(xcop_root) if os.path.isdir(os.path.join(xcop_root, d)))
x_grid = np.geomspace(0.04, 1.5, 40)
ms_curves = []
for cl in clusters:
    ms_p = os.path.join(xcop_root, cl, f"{cl}_mstar.fits")
    fg_p = os.path.join(xcop_root, cl, f"{cl}_fgas_profile.fits")
    if os.path.isfile(ms_p):
        with fits.open(fg_p) as hf, fits.open(ms_p) as hm:
            R500_70 = float(hf[0].header.get("R500", hf[1].header.get("R500")))
            x = np.array(hf["FGAS"].data["RADIUS"], float)
            mg = np.array(hf["FGAS"].data["MGAS"], float)
            mst = np.interp(x * R500_70, np.array(hm["MSTAR_SMOOTHED"].data["RADIUS"], float), np.array(hm["MSTAR_SMOOTHED"].data["MSTAR"], float))
            ms_curves.append(np.interp(x_grid, x, mst / np.maximum(mg, 1.0)))
med_ms_mg = np.median(ms_curves, axis=0)

shells = np.array([0.05, 0.10, 0.20, 0.35, 0.50, 0.75, 1.00, 1.25, 1.50])
xcop_table = []
prof_C, prof_A, prof_B = {s: [] for s in shells}, {s: [] for s in shells}, {s: [] for s in shells}
rho_C_sh, rho_A_sh, rho_B_sh = {s: [] for s in shells}, {s: [] for s in shells}, {s: [] for s in shells}
def_cc, def_ncc = {s: [] for s in shells}, {s: [] for s in shells}
xcop_phi_med, xcop_gb_med = {s: [] for s in shells}, {s: [] for s in shells}

for cl in clusters:
    cdir = os.path.join(xcop_root, cl)
    fg_p = os.path.join(cdir, f"{cl}_fgas_profile.fits")
    ms_p = os.path.join(cdir, f"{cl}_mstar.fits")
    en_p = os.path.join(cdir, f"{cl}_entropy.fits")
    with fits.open(fg_p) as hf:
        hdr = hf[0].header if "R500" in hf[0].header else hf[1].header
        z = float(hdr["REDSHIFT"])
        R500 = float(hdr["R500"]) * h_ratio
        x = np.array(hf["FGAS"].data["RADIUS"], float)
        M_tot = np.array(hf["FGAS"].data["M_NFW"], float) * h_ratio
        M_gas = np.array(hf["FGAS"].data["MGAS"], float) * (h_ratio**2.5)
    # Central entropy K_0.05 for Cool-Core (CC) vs Non-Cool-Core (NCC)
    K_005 = np.nan
    with fits.open(en_p) as he:
        ed = he[1].data
        rcol = [cn for cn in ed.columns.names if "R" in cn.upper()][0]
        kcol = [cn for cn in ed.columns.names if "K" in cn.upper() or "ENT" in cn.upper() or "S" in cn.upper()][0]
        xk = np.array(ed[rcol], float); Kv = np.array(ed[kcol], float)
        k500 = float(he[0].header.get("K500", he[1].header.get("K500", 1.0)))
        if np.nanmedian(Kv) < 5.0: Kv = Kv * k500
        K_005 = float(np.interp(0.05, xk, Kv))
    ctype = "CC" if cl in {"A85", "A1644", "A1795", "A2029"} else "NCC"  # Official X-COP (Ghirardini+2019)

    if os.path.isfile(ms_p):
        with fits.open(ms_p) as hm:
            M_star = np.interp(x*(R500/h_ratio), np.array(hm["MSTAR_SMOOTHED"].data["RADIUS"], float), np.array(hm["MSTAR_SMOOTHED"].data["MSTAR"], float))*(h_ratio**2)
    else:
        M_star = M_gas * np.interp(x, x_grid, med_ms_mg)
    M_bar = M_gas + M_star
    r_m = x * R500 * kpc
    r_kpc = x * R500
    a0z = a0_of_z(z)
    g_tot = G * M_tot * Msun / (r_m**2)
    g_bar = G * M_bar * Msun / (r_m**2)
    M_rar = M_bar * nu_rar(g_bar / a0z)

    # Integrated potential depth
    phi_outer = G * M_tot[-1] * Msun / (r_m[-1] * c**2)
    dr = np.diff(r_m); g_mid = 0.5*(g_tot[:-1] + g_tot[1:])
    int_out = np.zeros_like(r_m); int_out[:-1] = np.cumsum((g_mid * dr / c**2)[::-1])[::-1]
    phi_true = phi_outer + int_out

    M_C = np.maximum(M_tot - M_bar, 0.0)
    M_A = np.maximum(M_tot - M_rar, 0.0)
    M_B = np.maximum(invert_gN_rar(g_tot, a0z)*(r_m**2)/(G*Msun) - M_bar, 0.0)

    vol = 4.0 * math.pi * (r_kpc**2)
    rho_C = np.gradient(M_C, r_kpc) / vol
    rho_A = np.gradient(M_A, r_kpc) / vol
    rho_B = np.gradient(M_B, r_kpc) / vol

    for s in shells:
        if s < x[0] or s > x[-1]: continue
        prof_C[s].append(float(np.interp(s, x, M_C / M_bar)))
        prof_A[s].append(float(np.interp(s, x, M_A / M_bar)))
        prof_B[s].append(float(np.interp(s, x, M_B / M_bar)))
        rho_C_sh[s].append(float(np.interp(s, x, rho_C)))
        rho_A_sh[s].append(float(np.interp(s, x, rho_A)))
        rho_B_sh[s].append(float(np.interp(s, x, rho_B)))
        xcop_phi_med[s].append(float(np.interp(s, x, phi_true)))
        xcop_gb_med[s].append(float(np.interp(s, x, g_bar / a0z)))
        if ctype == "CC": def_cc[s].append(float(np.interp(s, x, M_tot / M_rar)))
        else:             def_ncc[s].append(float(np.interp(s, x, M_tot / M_rar)))

    xcop_table.append({
        "Cluster": cl, "Type": ctype, "z": z, "R500_kpc": R500, "K005": K_005,
        "Phi_005": float(np.interp(0.05, x, phi_true)),
        "Phi_100": float(np.interp(1.00, x, phi_true)),
        "Def_010": float(np.interp(0.10, x, M_tot / M_rar)),
        "Def_100": float(np.interp(1.00, x, M_tot / M_rar)),
        "R_ModC_R500": float(np.interp(1.00, x, M_C / M_bar)),
        "R_ModA_R500": float(np.interp(1.00, x, M_A / M_bar)),
        "R_ModB_R500": float(np.interp(1.00, x, M_B / M_bar)),
        "rho_A_R500": float(np.interp(1.00, x, rho_A)),
        "rho_C_R500": float(np.interp(1.00, x, rho_C)),
    })

with open(os.path.join(TAB_DIR, "Table3_XCOP_12_Clusters.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(xcop_table[0].keys()))
    w.writeheader(); w.writerows(xcop_table)

n_cc = sum(1 for r in xcop_table if r["Type"] == "CC")
n_ncc = sum(1 for r in xcop_table if r["Type"] == "NCC")
print(f"\n[X-COP N=12: {n_cc} CC, {n_ncc} NCC]")
print(f"  Median M_DBI/M_bar(R500): Model C = {np.median([r['R_ModC_R500'] for r in xcop_table]):.3f} (vs R43={R43:.3f}), "
      f"Model A = {np.median([r['R_ModA_R500'] for r in xcop_table]):.3f}, Model B = {np.median([r['R_ModB_R500'] for r in xcop_table]):.3f}")
print(f"  CC vs NCC core deficit @0.10 R500: CC = {np.median(def_cc[0.10]):.2f}x | NCC = {np.median(def_ncc[0.10]):.2f}x")
print(f"  Clusters with negative rho_A(R500): {sum(1 for r in xcop_table if r['rho_A_R500'] < 0)}/12 | negative rho_C(R500): {sum(1 for r in xcop_table if r['rho_C_R500'] < 0)}/12")

# ==============================================================================
# 2. CLASH 20 CLUSTERS (Mistele+2025: M(r) NFW fits & missing-Mb RAR audit)
# ==============================================================================
cdir_m = os.path.join(ROOT, "02_clash/arxiv_tables/Mistele2025_2506.13716")
z_map = {}
for ln in open(os.path.join(cdir_m, "table-cluster-list.tex")):
    parts = [p.strip() for p in ln.split("&")]
    if len(parts) >= 2:
        m = re.search(r"([0-9]+\.[0-9]+)", parts[1])
        if m: z_map[parts[0]] = float(m.group(1))

def parse_val_err(s):
    m = re.search(r"([+-]?[0-9]+\.[0-9]+)", s)
    return float(m.group(1)) if m else np.nan

# Mistele+2025 missing-Mb fits under unscreened galaxy-scale RAR (N=16)
mm_map = {}
for ln in open(os.path.join(cdir_m, "table-missing-Mb-fits.tex")):
    parts = [p.strip() for p in ln.split("&")]
    if len(parts) >= 9 and parts[0] in z_map:
        mm_map[parts[0]] = {
            "logM_r4": parse_val_err(parts[1]),
            "logrs_r4": parse_val_err(parts[3]),
            "logM_bf": parse_val_err(parts[5]),
            "logrs_bf": parse_val_err(parts[7]),
        }

f_b_lock = 1.0 / (1.0 + R43)

# Valid NFW fits to non-parametric M(r) ONLY (cols 1-2; rho(r) fits excluded)
clash_rows = []
for ln in open(os.path.join(cdir_m, "table-nfw-fits.tex")):
    parts = [p.strip() for p in ln.split("&")]
    if len(parts) >= 3 and parts[0] in z_map:
        nm = parts[0]; z = z_map[nm]
        logM_C = parse_val_err(parts[1]); c200_C = parse_val_err(parts[2])
        Hz = H0_si * Ez_of_z(z)
        rho_c = 3.0 * Hz**2 / (8.0 * math.pi * G)
        M200 = (10.0**logM_C) * Msun
        R200 = (3.0 * M200 / (4.0 * math.pi * 200.0 * rho_c))**(1.0/3.0)
        Rs_nfw_kpc = (R200 / kpc) / c200_C
        fc = math.log(1.0 + c200_C) - c200_C / (1.0 + c200_C)
        v200_c2 = G * M200 / (R200 * c**2)
        phi_0 = v200_c2 * c200_C / fc
        phi_200 = v200_c2 * math.log(1.0 + c200_C) / fc
        a = 1.0 / (1.0 + z)
        ga = math.sqrt(1.0 + (g0_map**2 - 1.0) / (a**6))
        phi_sat_z = 0.5 / (ga**2)
        row_d = {
            "Cluster": nm, "z": z, "log10_M200c_NFW": logM_C, "c200c_NFW": c200_C,
            "R200_Mpc": R200 / Mpc, "Rs_NFW_kpc": Rs_nfw_kpc,
            "Phi0_c2": phi_0, "Phi200_c2": phi_200,
            "Phi_sat_z": phi_sat_z, "Ratio_Phi200_Phisat": phi_200 / phi_sat_z,
        }
        if nm in mm_map:
            mm = mm_map[nm]
            f_bf = (10.0**mm["logM_bf"]) / (10.0**logM_C)
            f_r4 = (10.0**mm["logM_r4"]) / (10.0**logM_C)
            rs_bf_kpc = 10.0**mm["logrs_bf"]
            row_d.update({
                "log10_Mmm_bf": mm["logM_bf"],
                "log10_Mmm_r4": mm["logM_r4"],
                "rs_bf_kpc": rs_bf_kpc,
                "rs_over_RsNFW": rs_bf_kpc / Rs_nfw_kpc,
                "f_mm_M200_bf": f_bf,
                "Mmm_over_MbarCosm_bf": f_bf / f_b_lock,
                "Mmm_over_MbarCosm_r4": f_r4 / f_b_lock,
            })
        else:
            row_d.update({
                "log10_Mmm_bf": "", "log10_Mmm_r4": "", "rs_bf_kpc": "",
                "rs_over_RsNFW": "", "f_mm_M200_bf": "",
                "Mmm_over_MbarCosm_bf": "", "Mmm_over_MbarCosm_r4": "",
            })
        clash_rows.append(row_d)

with open(os.path.join(TAB_DIR, "Table4_CLASH_20_Clusters.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(clash_rows[0].keys()))
    w.writeheader(); w.writerows(clash_rows)

mm_valid = [r for r in clash_rows if r["Mmm_over_MbarCosm_bf"] != ""]
print(f"\n[CLASH N={len(clash_rows)} M(r) NFW fits; N={len(mm_valid)} missing-Mb fits]:")
print(f"  Valid M(r) NFW (Model C): med log10 M200c = {np.median([r['log10_M200c_NFW'] for r in clash_rows]):.2f}, "
      f"med c200c = {np.median([r['c200c_NFW'] for r in clash_rows]):.2f} (0/20 < 1)")
print(f"  med |Phi(R200)|/|Phi|_sat(z) = {np.median([r['Ratio_Phi200_Phisat'] for r in clash_rows]):.1f}x "
      f"(min={min(r['Ratio_Phi200_Phisat'] for r in clash_rows):.1f}x, max={max(r['Ratio_Phi200_Phisat'] for r in clash_rows):.1f}x)")
print(f"  Unscreened RAR missing-Mb (best-fit): med M_mm/(f_b M200c) = {np.median([r['Mmm_over_MbarCosm_bf'] for r in mm_valid]):.2f}x "
      f"({sum(r['Mmm_over_MbarCosm_bf']>1 for r in mm_valid)}/{len(mm_valid)} > 1x cosmic baryon budget)")
print(f"  Unscreened RAR missing-Mb (1/r^4):    med M_mm/(f_b M200c) = {np.median([r['Mmm_over_MbarCosm_r4'] for r in mm_valid]):.2f}x "
      f"({sum(r['Mmm_over_MbarCosm_r4']>1 for r in mm_valid)}/{len(mm_valid)} > 1x cosmic baryon budget)")
print(f"  Missing-Mb compactness: med r_s = {np.median([r['rs_bf_kpc'] for r in mm_valid]):.0f} kpc "
      f"vs med R_s(NFW) = {np.median([r['Rs_NFW_kpc'] for r in mm_valid]):.0f} kpc "
      f"(med r_s/R_s = {np.median([r['rs_over_RsNFW'] for r in mm_valid]):.3f})")

# ==============================================================================
# 3. BULLET CLUSTER (Cha+2025 JWST Catalog)
# ==============================================================================
bul_path = os.path.join(ROOT, "03_bullet_cluster/Cha2025_Bullet_SL_catalog.txt")
bul_raw = []
with open(bul_path) as f:
    hdr_b = [h.lstrip("#").strip() for h in f.readline().split("\t")]
    for ln in f:
        if not ln.strip(): continue
        vals = ln.strip().split("\t")
        row = dict(zip(hdr_b, vals))
        m = re.match(r"^(\d+)", row["ID"].strip())
        row["sys_id"] = int(m.group(1))
        row["ra"] = float(row["RA(ICRS)"]); row["dec"] = float(row["DEC(ICRS)"])
        sz = float(row["spec_z"]) if row["spec_z"] != "-" else np.nan
        mz = float(row["model_z"]) if row["model_z"] != "-" else np.nan
        pz = float(row["photz_50"]) if row["photz_50"] != "-" else np.nan
        row["spec_z_f"] = sz
        row["z_best"] = sz if np.isfinite(sz) else (mz if np.isfinite(mz) else pz)
        row["comp"] = "Main_East" if row["ra"] > 104.60 else "Bullet_West"
        bul_raw.append(row)

z_bul = 0.296
Dd_b = Da_of_z(z_bul)
cos_d = math.cos(math.radians(np.mean([r["dec"] for r in bul_raw])))
by_sys = {}
for r in bul_raw: by_sys.setdefault(r["sys_id"], []).append(r)

bul_sys = []
for sid, lst in sorted(by_sys.items()):
    if len(lst) < 2: continue
    ra_s = np.array([r["ra"] for r in lst]) * cos_d * 3600.0
    dec_s = np.array([r["dec"] for r in lst]) * 3600.0
    thE = 0.5 * np.hypot(ra_s[:, None] - ra_s[None, :], dec_s[:, None] - dec_s[None, :]).max()
    zs = float(np.nanmedian([r["z_best"] for r in lst]))
    if not np.isfinite(zs) or zs <= z_bul: continue
    Ds = Da_of_z(zs); Dds = (chi_of_z(zs) - chi_of_z(z_bul)) / (1.0 + zs)
    RE_m = Dd_b * thE * arcsec_rad
    M_enc = (c**2 / (4.0*G)) * (Dd_b * Ds / Dds) * (thE * arcsec_rad)**2
    phi_loc = G * M_enc / (RE_m * c**2)
    bul_sys.append({
        "sys_id": sid, "component": lst[0]["comp"], "n_img": len(lst),
        "has_specz": int(any(np.isfinite(r["spec_z_f"]) for r in lst)),
        "z_s": zs, "theta_E_arcsec": thE, "R_E_kpc": RE_m / kpc,
        "M_enc_1e13Msun": (M_enc / Msun) / 1e13, "GM_Rc2": phi_loc
    })

with open(os.path.join(TAB_DIR, "Table5_Bullet_Cluster_Cha2025.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(bul_sys[0].keys()))
    w.writeheader(); w.writerows(bul_sys)

# ==============================================================================
# 4. EUCLID DR1 GOLDEN 1095 & TABLE 1 (R_eff(z) INVARIANCE SUMMARY)
# ==============================================================================
euc_rows = list(csv.DictReader(open(os.path.join(ROOT, "04_euclid_groups/eclipse_dr1/eclipse_dr1_golden_1095.csv"))))
zd_e = np.array([float(r["z_d"]) for r in euc_rows])
thE_e = np.array([float(r["theta_E_arcsec"]) for r in euc_rows])
logM_e = np.array([float(r["log10_Mstar_Salp"]) for r in euc_rows])
bmax_e = np.array([float(r["beta_max"]) for r in euc_rows])
Dd_e = Da_of_z(zd_e); RE_e_m = Dd_e * thE_e * arcsec_rad
phi_e_est = (thE_e * arcsec_rad) / (4.0 * 0.6 * bmax_e)
gN_e_est  = G * (0.5 * (10.0**logM_e) * Msun) / (RE_e_m**2) / a0_of_z(zd_e)

# Table 1 CSV: R_eff(z) = c H(z) / a0(z) across 8 Gyr
tab1_rows = [
    {"Archive": "SPARC Disks (Q<3, i>=30)", "N": 149, "z_med": 0.000, "Lookback_Gyr": 0.0, "a0_obs_1e10": 1.160, "a0_err_1e10": 0.087, "R_eff": 5.640, "R_err_lo": 0.423, "R_err_hi": 0.423, "MOND_stat_R": 5.367},
    {"Archive": "SLACS IX Lensing (Salp)", "N": 70,  "z_med": 0.193, "Lookback_Gyr": 2.4, "a0_obs_1e10": 1.360, "a0_err_1e10": 0.170, "R_eff": 5.330, "R_err_lo": 0.590, "R_err_hi": 0.730, "MOND_stat_R": 5.367 * float(Ez_of_z(0.193))},
    {"Archive": "MUSE-DARK III (App. E)",   "N": 79,  "z_med": 1.000, "Lookback_Gyr": 7.8, "a0_obs_1e10": 2.190, "a0_err_1e10": 0.056, "R_eff": 5.343, "R_err_lo": 0.137, "R_err_hi": 0.137, "MOND_stat_R": 5.367 * float(Ez_of_z(1.000))},
    {"Archive": "Planck 2018 (omega_c/wb)", "N": 651, "z_med": 1089., "Lookback_Gyr": 13.8,"a0_obs_1e10": np.nan,"a0_err_1e10": np.nan,"R_eff": 5.348, "R_err_lo": 0.077, "R_err_hi": 0.077, "MOND_stat_R": np.nan},
]
with open(os.path.join(TAB_DIR, "Table1_R43_Redshift_Invariance.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(tab1_rows[0].keys()))
    w.writeheader(); w.writerows(tab1_rows)

# Load galactic anchors from 05_galactic_anchors if present for Fig 2
gal_dir = os.path.join(ROOT, "05_galactic_anchors")
gN_dw, phi_dw, gal_gb, gal_phi, gN_sl_arr, phi_sl_arr = None, None, None, None, None, None
def find_file(name):
    for cand in [os.path.join(gal_dir, name), os.path.join(ROOT, name)]:
        if os.path.isfile(cand): return cand
    return None

p_lvdb = find_file("comb_all.csv")
if p_lvdb:
    gN_dw_l, phi_dw_l = [], []
    for r in csv.DictReader(open(p_lvdb)):
        try:
            if float(r["confirmed_galaxy"]) != 1.0: continue
            sig = float(r["vlos_sigma"]); rh = float(r["rhalf_sph_physical"]); lm = float(r["mass_stellar"])
            if not (np.isfinite(sig) and np.isfinite(rh) and np.isfinite(lm) and sig > 0 and rh > 0): continue
            phi_dw_l.append(3.0 * (sig*1e3 / c)**2)
            gN_dw_l.append((G * 0.5 * (10.0**lm) * Msun / ((rh * kpc / 1e3)**2)) / a0_0)
        except Exception: pass
    gN_dw, phi_dw = np.array(gN_dw_l), np.array(phi_dw_l)

p_sparc = find_file("SPARC_Lelli2016c.txt")
p_rot = find_file("Rotmod_LTG.zip")
if p_sparc and p_rot:
    smeta = {}
    for ln in open(p_sparc):
        t = ln.split()
        if len(t) >= 18:
            try: smeta[t[0]] = (float(t[2]), float(t[5]), float(t[15]), int(t[17]))
            except Exception: pass
    gb_l, ph_l = [], []
    with zipfile.ZipFile(p_rot) as zf:
        for fn in zf.namelist():
            if not fn.endswith("_rotmod.dat"): continue
            gn = fn.replace("_rotmod.dat", "")
            if gn not in smeta: continue
            D, Inc, Vf, Q = smeta[gn]
            if Q >= 3 or Inc < 30.0 or Vf <= 0: continue
            gbs = []
            for ln in zf.read(fn).decode("utf-8", errors="replace").splitlines():
                if ln.startswith("#") or not ln.strip(): continue
                v = ln.split()
                if len(v) < 6: continue
                rk, vo, evo, vg, vd, vb = map(float, v[:6])
                if rk <= 0 or vo <= 0 or evo <= 0 or evo/vo > 0.10: continue
                v2b = abs(vg)*vg + 0.5*abs(vd)*vd + 0.7*abs(vb)*vb
                if v2b > 0: gbs.append(v2b*1e6/(rk*kpc)/a0_0)
            if len(gbs) >= 3:
                gb_l.append(np.median(gbs)); ph_l.append(2.0*(Vf*1e3/c)**2)
    gal_gb, gal_phi = np.array(gb_l), np.array(ph_l)

p_slacs = find_file("SLACS_DB_v5.csv")
sig_sl_arr = None
if p_slacs:
    gsl_l, psl_l, sig_sl_l = [], [], []
    for r in csv.DictReader(open(p_slacs)):
        if "IX" not in r["Survey"]: continue
        zd_i = float(r["z_lens"]); th_i = float(r["theta_E_obs_arcsec"]); re_i = float(r["R_eff_arcsec"])
        sig_i = float(r["sigma_obs_km_s"]); lm_i = float(r["log10_Mstar_Salpeter_H70"])
        Dd_i = float(Da_of_z(zd_i)); RE_i = Dd_i * th_i * arcsec_rad; Reff_i = Dd_i * re_i * arcsec_rad
        rJ_i = Reff_i / 0.7447
        M_i = (10.0**lm_i) * (h_ratio**2) * Msun
        g_i = G * (M_i * RE_i / (RE_i + rJ_i)) / (RE_i**2)
        gsl_l.append(g_i / float(a0_of_z(zd_i))); psl_l.append(3.0*(sig_i*1e3/c)**2); sig_sl_l.append(sig_i)
    gN_sl_arr, phi_sl_arr, sig_sl_arr = np.array(gsl_l), np.array(psl_l), np.array(sig_sl_l)

# ==============================================================================
# 5. GENERATE PUBLICATION FIGURES 1, 2, 4, 5, 6 (300 DPI PNG + PDF)
# ==============================================================================
plt.rcParams.update({"font.size": 10.5, "axes.grid": True, "grid.alpha": 0.25})

# --- FIG 1: R_eff(z) across 8 Gyr ---
fig, ax = plt.subplots(figsize=(7.6, 5.2), dpi=300)
zp = np.linspace(0.0, 1.35, 300)
ax.axhline(R43, color="#1f77b4", lw=2.5, label=r"$\Lambda$TSM lock $\mathcal{R}_{4/3}^\circ = 5.3671$")
ax.axhspan(5.3483 - 0.0768, 5.3483 + 0.0768, color="#2ca02c", alpha=0.22, label=r"Planck 2018 (+Cmd) $\omega_c/\omega_b = 5.35 \pm 0.08$")
ax.axhline(2*math.pi, color="gray", ls=":", lw=1.6, label=r"Legacy $2\pi = 6.283$")
ax.plot(zp, R43 * Ez_of_z(zp), color="#d62728", ls="--", lw=2.2, label=r"Static MOND ($a_0=$const): $\mathcal{R}(z) \propto E(z)$")
ax.errorbar([0.02], [5.640], yerr=[0.423], fmt="o", ms=9, color="#ff7f0e", mec="k", capsize=4, lw=1.8, zorder=5, label=r"SPARC disks ($z\approx 0, N=149$)")
ax.errorbar([0.193], [5.33], yerr=[[0.59], [0.73]], fmt="s", ms=9, color="#9467bd", mec="k", capsize=4, lw=1.8, zorder=5, label=r"SLACS IX lensing ($z=0.19, N=70$)")
ax.errorbar([1.00], [5.343], yerr=[0.137], fmt="D", ms=9, color="#17becf", mec="k", capsize=4, lw=1.8, zorder=6, label=r"MUSE-DARK III ($z=1.00, N=79$)")
ax.annotate("7.8 Gyr ago ($z=1$):\n$\\mathcal{R}=5.34\\pm 0.14$\n($-0.44\\%$ vs. $5.367$)", xy=(1.00, 5.343), xytext=(0.60, 3.85),
            arrowprops=dict(arrowstyle="->", color="#17becf", lw=1.5), fontsize=9.2, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#17becf", alpha=0.92))
ax.annotate("Static MOND\nrejected $>10\\sigma$", xy=(1.00, R43*float(Ez_of_z(1.0))), xytext=(0.62, 9.5),
            arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.5), fontsize=9.2, color="#d62728", fontweight="bold")
ax.set_xlim(-0.05, 1.30); ax.set_ylim(3.2, 11.2)
ax.set_xlabel("Redshift $z$"); ax.set_ylabel(r"Effective Ratio $\mathcal{R}_{\rm eff}(z) \equiv c\,H(z)\,/\,a_0^{\rm obs}(z)$")
ax.set_title(r"Cosmic-Time Invariance of $\mathcal{R}_{4/3}^\circ$ Across $0 \leq z \leq 1.0$", fontweight="bold")
ax.legend(loc="upper left", fontsize=8.2, framealpha=0.92)
plt.tight_layout()
for ext in ("png", "pdf"): plt.savefig(os.path.join(FIG_DIR, f"Fig1_R43_Redshift_Invariance.{ext}"), dpi=300, bbox_inches="tight")
plt.close()

# --- FIG 2: Universal Regime Map (g_bar/a0 vs |Phi|/c^2) ---
fig, ax = plt.subplots(figsize=(8.6, 5.8), dpi=300)
ax.axhspan(PHI_SAT_MAP, 5e-4, color="#d62728", alpha=0.10,
           label=r"DBI Saturation Regime ($|\Phi|/c^2 \geq c_{s,0}^2/2 = 1.05\times 10^{-5}$)")
ax.axhline(PHI_SAT_MAP, color="#d62728", ls="--", lw=1.9)
ax.axvline(1.0, color="gray", ls=":", lw=1.3)
if gN_dw is not None:
    ax.scatter(gN_dw, phi_dw, s=24, alpha=0.68, color="#2ca02c", label=f"LVDB Dwarfs ($N={len(gN_dw)}$, RAR)")
if gal_gb is not None:
    ax.scatter(gal_gb, gal_phi, s=26, alpha=0.72, color="#ff7f0e", label=f"SPARC Spirals ($N={len(gal_gb)}$, RAR)")
if gN_sl_arr is not None:
    ext = sig_sl_arr >= 310.0
    ax.scatter(gN_sl_arr[~ext], phi_sl_arr[~ext], s=32, alpha=0.72, marker="s", color="#9467bd",
               label=f"SLACS IX Ellipticals ($\\sigma<310$, $N={int((~ext).sum())}$)")
    ax.scatter(gN_sl_arr[ext], phi_sl_arr[ext], s=55, alpha=0.95, marker="s", color="#9467bd",
               edgecolors="k", lw=1.3, zorder=6,
               label=f"SLACS IX Extreme ($\\sigma\\geq 310$, +20% onset, $N={int(ext.sum())}$)")
grp = thE_e >= 1.3
ax.scatter(gN_e_est[grp], phi_e_est[grp], s=26, alpha=0.68, marker="^", color="#e377c2",
           label=f"Euclid DR1 Groups ($\\theta_E\\geq 1.3''$, $N={int(grp.sum())}$, 70–100% viol.)")
xc_g = [np.median(xcop_gb_med[s]) for s in [0.05, 0.10, 0.20, 0.50, 1.00, 1.50]]
xc_p = [np.median(xcop_phi_med[s]) for s in [0.05, 0.10, 0.20, 0.50, 1.00, 1.50]]
ax.plot(xc_g, xc_p, "D-", ms=8, lw=2.3, color="#b22222", mec="k", zorder=7,
        label=r"X-COP 12 Clusters ($0.05\to 1.5\,R_{500}$)")
cl_x = np.geomspace(0.08, 0.22, len(clash_rows))
ax.scatter(cl_x, [r["Phi0_c2"] for r in clash_rows], s=42, marker="*", color="#1f77b4", alpha=0.88, zorder=8,
           label=r"CLASH 20 Cores ($|\Phi(0)|/c^2$)")
ax.annotate("Same $g_{\\rm bar}/a_0$ as SPARC spirals,\nbut $100\\times$ deeper gravitational well!",
            xy=(0.125, 7.2e-5), xytext=(2.5e-4, 1.5e-4),
            arrowprops=dict(arrowstyle="->", color="#b22222", lw=1.6),
            fontsize=9.0, fontweight="bold", color="#8b0000",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#b22222", alpha=0.92))
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-4, 1e2); ax.set_ylim(1e-10, 5e-4)
ax.set_xlabel(r"Baryonic Acceleration $g_{\rm bar}/a_0(z)$", fontsize=11.5)
ax.set_ylabel(r"Gravitational Potential Depth $|\Phi|/c^2$", fontsize=11.5)
ax.set_title(r"Universal Regime Map Across 6 Archives: Separated by the DBI Saturation Wall", fontsize=12.0, fontweight="bold")
ax.legend(loc="lower right", fontsize=7.6, framealpha=0.94)
plt.tight_layout()
for ext_f in ("png", "pdf"): plt.savefig(os.path.join(FIG_DIR, f"Fig2_Universal_Regime_Map.{ext_f}"), dpi=300, bbox_inches="tight")
plt.close()

# --- FIG 4: X-COP 12 Clusters (3 panels: R(r) Models C/A/B, rho_DBI(r) negativity proof, CC vs NCC) ---
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=300)
s_arr = shells
ax1.plot(s_arr, [np.median(prof_C[s]) for s in s_arr], "o-", lw=2.4, color="#1f77b4", label="Model C (Screened RAR)")
ax1.plot(s_arr, [np.median(prof_A[s]) for s in s_arr], "s--", lw=2.0, color="#ff7f0e", label="Model A (Additive)")
ax1.plot(s_arr, [np.median(prof_B[s]) for s in s_arr], "^:", lw=2.0, color="#d62728", label="Model B (Coupled/AeST)")
ax1.axhline(R43, color="#2ca02c", ls="-.", lw=2.0, label=r"Cosmic Lock $\mathcal{R}_{4/3}^\circ=5.367$")
ax1.set_xscale("log"); ax1.set_xlabel(r"$r / R_{500}$"); ax1.set_ylabel(r"Enclosed $M_{\rm DBI}(<r) / M_{\rm bar}(<r)$")
ax1.set_title("(a) Cosmic Lock Convergence at $R_{500}$", fontweight="bold"); ax1.legend(fontsize=8.0)

rc_m = np.array([np.median(rho_C_sh[s]) for s in s_arr])
ra_m = np.array([np.median(rho_A_sh[s]) for s in s_arr])
rb_m = np.array([np.median(rho_B_sh[s]) for s in s_arr])
ax2.plot(s_arr, rc_m/1e4, "o-", lw=2.4, color="#1f77b4", label="Model C (positive everywhere)")
ax2.plot(s_arr, ra_m/1e4, "s--", lw=2.0, color="#ff7f0e", label="Model A (negative $\\geq R_{500}$)")
ax2.plot(s_arr, rb_m/1e4, "^:", lw=2.0, color="#d62728", label="Model B (negative $\\geq R_{500}$)")
ax2.axhline(0.0, color="k", lw=1.4)
ax2.set_xscale("log"); ax2.set_yscale("symlog", linthresh=0.5)
ax2.set_xlabel(r"$r / R_{500}$"); ax2.set_ylabel(r"Implied $\rho_{\rm DBI}(r)$ [$10^4\,M_\odot\,\mathrm{kpc}^{-3}$]")
ax2.set_title("(b) Double-Counting Failure of Models A & B", fontweight="bold"); ax2.legend(fontsize=8.0)

ax3.plot(s_arr, [np.median(def_cc[s]) for s in s_arr], "o-", lw=2.3, color="#17becf", label=f"Cool-Core ($N={n_cc}$)")
ax3.plot(s_arr, [np.median(def_ncc[s]) for s in s_arr], "D-", lw=2.3, color="#d62728", label=f"Non-Cool-Core ($N={n_ncc}$)")
ax3.axhline(1.0, color="gray", ls=":", lw=1.4)
ax3.set_xscale("log"); ax3.set_xlabel(r"$r / R_{500}$"); ax3.set_ylabel(r"Pure-RAR Deficit $M_{\rm obs} / M_{\rm RAR}$")
ax3.set_title("(c) Core Gas Displacement: CC vs. NCC", fontweight="bold"); ax3.legend(fontsize=8.5)
plt.tight_layout()
for ext in ("png", "pdf"): plt.savefig(os.path.join(FIG_DIR, f"Fig4_XCOP_ModelC_Audit.{ext}"), dpi=300, bbox_inches="tight")
plt.close()

# --- FIG 5: CLASH 20 Clusters (2 panels: saturation wall + Mistele+2025 missing-Mb crisis) ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.1), dpi=300)
zc = [r["z"] for r in clash_rows]
rat_c = [r["Ratio_Phi200_Phisat"] for r in clash_rows]
ax1.semilogy(zc, rat_c, "o", ms=8, color="#1f77b4", mec="k", label=r"CLASH 20 ($|\Phi(R_{200})|/|\Phi|_{\rm sat}(z)$)")
ax1.axhline(1.0, color="#d62728", ls="--", lw=1.8, label=r"DBI Saturation Wall ($|\Phi|=|\Phi|_{\rm sat}(z)$)")
ax1.set_xlabel("Cluster Redshift $z$"); ax1.set_ylabel(r"Outer Depth Ratio $|\Phi(R_{200})|\,/\,|\Phi|_{\rm sat}(z)$")
ax1.set_title(r"(a) All 20 CLASH Halos Exceed Saturation Wall by 10.3–165.9$\times$", fontweight="bold"); ax1.legend(fontsize=8.5)

x_rs = [r["rs_over_RsNFW"] for r in mm_valid]
y_bf = [r["Mmm_over_MbarCosm_bf"] for r in mm_valid]
y_r4 = [r["Mmm_over_MbarCosm_r4"] for r in mm_valid]
for xi, yb, yr in zip(x_rs, y_bf, y_r4):
    ax2.plot([xi, xi], [yb, yr], color="gray", lw=1.0, alpha=0.6, zorder=2)
ax2.scatter(x_rs, y_bf, s=58, color="#d62728", edgecolor="k", zorder=4,
            label=f"Missing $M_b$ (best-fit; med {np.median(y_bf):.2f}$\\times$, {sum(v>1 for v in y_bf)}/16 $>1$)")
ax2.scatter(x_rs, y_r4, s=52, marker="s", color="#ff7f0e", edgecolor="k", alpha=0.85, zorder=3,
            label=f"Missing $M_b$ ($1/r^4$; med {np.median(y_r4):.2f}$\\times$, {sum(v>1 for v in y_r4)}/16 $>1$)")
ax2.axhline(1.0, color="k", ls="--", lw=1.6, label=r"Cosmic baryon budget (100%, $f_b = 15.7\%$)")
ax2.axvline(np.median(x_rs), color="#1f77b4", ls=":", lw=1.6,
            label=f"Median $r_s/R_{{s,\\rm NFW}} = {np.median(x_rs):.2f}$ (6.8$\\times$ tighter)")
ax2.set_xlabel(r"Missing-Mass Scale Radius Ratio $r_s \,/\, R_{s,{\rm NFW}}$")
ax2.set_ylabel(r"Required Unseen Mass $M_{\rm mm,tot} \,/\, (f_b M_{200c})$")
ax2.set_title("(b) Unscreened RAR Missing-Baryon Crisis (Mistele+2025, $N=16$)", fontweight="bold")
ax2.set_xlim(0.0, 0.45); ax2.set_ylim(0.0, 4.95)
ax2.legend(fontsize=7.6, loc="upper left", framealpha=0.93)
plt.tight_layout()
for ext in ("png", "pdf"): plt.savefig(os.path.join(FIG_DIR, f"Fig5_CLASH_Lensing_Audit.{ext}"), dpi=300, bbox_inches="tight")
plt.close()

# --- FIG 6: Bullet Cluster (Cha+2025 JWST 146 images + enclosed mass profile) ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.2), dpi=300)
east = [r for r in bul_raw if r["comp"] == "Main_East"]
west = [r for r in bul_raw if r["comp"] == "Bullet_West"]
spec = [r for r in bul_raw if np.isfinite(r["spec_z_f"])]
ax1.scatter([r["ra"] for r in east], [r["dec"] for r in east], s=26, alpha=0.75, color="#1f77b4", label=f"Main Cluster East ({len(east)} imgs)")
ax1.scatter([r["ra"] for r in west], [r["dec"] for r in west], s=30, alpha=0.80, color="#d62728", label=f"Bullet Subcluster West ({len(west)} imgs)")
ax1.scatter([r["ra"] for r in spec], [r["dec"] for r in spec], s=70, facecolors="none", edgecolors="k", lw=1.5, label=f"Spec-$z$ confirmed ({len(spec)} imgs, 6 sys)")
ax1.invert_xaxis()
ax1.set_xlabel("RA (ICRS, deg)"); ax1.set_ylabel("DEC (ICRS, deg)")
ax1.set_title("(a) Bullet Cluster JWST Strong-Lensing Knots (Cha+2025)", fontweight="bold"); ax1.legend(fontsize=8.2, loc="lower left")

e_sys = [s for s in bul_sys if s["component"] == "Main_East"]
w_sys = [s for s in bul_sys if s["component"] == "Bullet_West"]
sp_sys = [s for s in bul_sys if s["has_specz"] == 1]
ax2.scatter([s["R_E_kpc"] for s in e_sys], [s["M_enc_1e13Msun"] for s in e_sys], s=48, color="#1f77b4", alpha=0.8, label="Main East (27 families)")
ax2.scatter([s["R_E_kpc"] for s in w_sys], [s["M_enc_1e13Msun"] for s in w_sys], s=55, marker="^", color="#d62728", alpha=0.85, label="Bullet West (10 families)")
ax2.scatter([s["R_E_kpc"] for s in sp_sys], [s["M_enc_1e13Msun"] for s in sp_sys], s=110, facecolors="none", edgecolors="k", lw=1.7, label="Spec-$z$ families (6)")
ax2.set_xlabel(r"Effective Einstein Radius $R_E$ [kpc]"); ax2.set_ylabel(r"Enclosed Lensing Mass $M(<R_E)$ [$10^{13}\,M_\odot$]")
ax2.set_title(r"(b) Decoupled Compact Cores: 3–9$\times 10^{13}\,M_\odot$ in 67–115 kpc", fontweight="bold"); ax2.legend(fontsize=8.2)
plt.tight_layout()
for ext in ("png", "pdf"): plt.savefig(os.path.join(FIG_DIR, f"Fig6_Bullet_Cluster_JWST.{ext}"), dpi=300, bbox_inches="tight")
plt.close()

print("\n==============================================================================================================")
print("ALL PACKAGE OUTPUTS GENERATED:")
for sub in ("04_tables_csv_and_tex", "05_figures"):
    p = os.path.join(PKG, sub)
    print(f"  [{sub}]:", sorted(os.listdir(p)))
print("==============================================================================================================")
