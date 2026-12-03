import os, sys, glob, csv, math
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PKG = os.path.expanduser("~/ltsm_part3_clusters/Part_III_Vector_DBI_Clusters_V1_Package")
TAB_DIR = os.path.join(PKG, "04_tables_csv_and_tex")
FIG_DIR = os.path.join(PKG, "05_figures")

suite_dir = os.path.expanduser("~/class_phantom/LambdaTSM_Cobaya_Suite_v1")
lib_dirs = sorted(glob.glob(os.path.join(suite_dir, "cobaya_packages/code/classy/build/lib.*")))
if lib_dirs:
    sys.path.insert(0, lib_dirs[-1])
import classy

# Locked Part II V11 Joint Cosmology (Table 2 of Part II)
h = 0.6742
omega_b = 0.02230
R43 = (16.0 / 3.0) * (1.0 + 1.0 / (16.0 * math.pi**2))
omega_dbi = R43 * omega_b # 0.119686
c_kms = 299792.458
R_H_Mpc = c_kms / (h * 100.0)
Om_m0 = 0.3138
Om_r0 = 9.15e-5
Om_L0 = 1.0 - Om_m0 - Om_r0
rho_dbi_meV4 = omega_dbi * 80.958975375

base = {
    "output": "mPk,mTk",
    "P_k_max_h/Mpc": 15.0,
    "z_pk": "0.0, 0.5, 1.0, 2.0, 3.0",
    "h": h,
    "omega_b": omega_b,
    "A_s": 2.1168e-9,
    "n_s": 0.9657,
    "tau_reio": 0.0592,
    "N_ur": 2.0308,
    "N_ncdm": 1,
    "m_ncdm": 0.06,
}

lcdm = classy.Class()
lcdm.set({**base, "omega_cdm": omega_dbi})
lcdm.compute()
s8_ref = lcdm.sigma8()
S8_ref = s8_ref * math.sqrt(lcdm.Omega_m() / 0.3)

k_plot_h = np.geomspace(0.01, 8.0, 180)
k_plot_Mpc = k_plot_h * h
pk_lcdm_z0 = np.array([lcdm.pk_lin(km, 0.0) for km in k_plot_Mpc])
pk_lcdm_z3 = np.array([lcdm.pk_lin(km, 3.0) for km in k_plot_Mpc])

def calc_rs_Mpc(M_meV):
    u0 = rho_dbi_meV4 / (M_meV**4)
    val, _ = quad(lambda a: (1.0 / math.sqrt(1.0 + (u0 / (a**3))**2)) / (a**2 * math.sqrt(Om_r0/a**4 + Om_m0/a**3 + Om_L0)), 1e-7, 1.0, limit=200)
    return val * R_H_Mpc

M_grid = [0.100, 0.250, 0.300, 0.340, 0.357, 0.380, 0.400, 0.420, 0.440, 0.459, 0.480, 0.500, 0.513]
k_probe_h = [0.15, 0.35, 1.0, 2.5] # rich cluster, group, galaxy, spiral/Ly-a

rows = []
curves_z0 = {}
curves_z3 = {}
trans_z0  = {}

print("==============================================================================================================")
print("SCRIPT 2: FINE PATCHED CLASS v3.4.0 SCALE-SEPARATION SWEEP (Part II V11 Joint Baseline)")
print(f"Reference Saturated/LCDM: sigma8 = {s8_ref:.4f}, S8 = {S8_ref:.4f}, omega_DBI = {omega_dbi:.6f}")
print("==============================================================================================================")
print(f"{'M(meV)':>7s} {'gamma0':>7s} {'cs0':>6s} {'Phi_sat':>9s} {'rs(Mpc)':>7s} {'S8':>6s} | {'P/P0(.15)':>9s} {'P/P0(.35)':>9s} {'P/P0(1.0)':>9s} {'P/P0_z3(2.5)':>12s} | {'k_half(h/Mpc)':>13s}")
print("-" * 112)

for M_meV in M_grid:
    cm = classy.Class()
    cm.set({**base, "omega_cdm": omega_dbi, "log10_M_meV": float(math.log10(M_meV))})
    cm.compute()
    s8 = cm.sigma8()
    S8 = s8 * math.sqrt(cm.Omega_m() / 0.3)
    u0 = rho_dbi_meV4 / (M_meV**4)
    g0 = math.hypot(1.0, u0)
    cs0_kms = c_kms / g0
    phi_sat = 0.5 / (g0**2)
    rs_Mpc = calc_rs_Mpc(M_meV)

    pk0 = np.array([cm.pk_lin(km, 0.0) for km in k_plot_Mpc])
    pk3 = np.array([cm.pk_lin(km, 3.0) for km in k_plot_Mpc])
    rat0 = pk0 / pk_lcdm_z0
    rat3 = pk3 / pk_lcdm_z3

    # Half-power cutoff wavenumber k_half (first k where P_DBI / P_LCDM <= 0.50 at z=0)
    below = np.where(rat0 <= 0.50)[0]
    k_half = float(k_plot_h[below[0]]) if len(below) > 0 else np.nan

    p015 = cm.pk_lin(0.15*h, 0.0) / lcdm.pk_lin(0.15*h, 0.0)
    p035 = cm.pk_lin(0.35*h, 0.0) / lcdm.pk_lin(0.35*h, 0.0)
    p100 = cm.pk_lin(1.00*h, 0.0) / lcdm.pk_lin(1.00*h, 0.0)
    p250_z3 = cm.pk_lin(2.50*h, 3.0) / lcdm.pk_lin(2.50*h, 3.0)

    if M_meV in (0.250, 0.357, 0.400, 0.459, 0.513):
        curves_z0[M_meV] = rat0
        curves_z3[M_meV] = rat3
        tk0 = cm.get_transfer(0.0)
        kt = np.array(tk0["k (h/Mpc)"])
        db = np.interp(k_plot_h, kt, np.array(tk0["d_b"]))
        df = np.interp(k_plot_h, kt, np.array(tk0["d_fld"]))
        trans_z0[M_meV] = df / np.where(np.abs(db) > 1e-30, db, np.nan)

    rows.append({
        "M_DBI_meV": M_meV, "gamma_0": g0, "cs0_kms": cs0_kms, "Phi_sat_c2": phi_sat,
        "r_s_Mpc": rs_Mpc, "sigma8": s8, "S8": S8,
        "P_rat_z0_k015": p015, "P_rat_z0_k035": p035, "P_rat_z0_k100": p100,
        "P_rat_z3_k250": p250_z3, "k_half_hMpc": k_half
    })
    kh_str = f"{k_half:13.3f}" if np.isfinite(k_half) else f"{'>8.0':>13s}"
    print(f"{M_meV:7.3f} {g0:7.1f} {cs0_kms:6.0f} {phi_sat:9.2e} {rs_Mpc:7.2f} {S8:6.3f} | {p015:9.3f} {p035:9.3f} {p100:9.3f} {p250_z3:12.4f} | {kh_str}")
    cm.struct_cleanup(); cm.empty()

lcdm.struct_cleanup(); lcdm.empty()

# Save Table 2 CSV
csv_out = os.path.join(TAB_DIR, "Table2_CLASS_DBI_Sweep.csv")
with open(csv_out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

# Generate Fig 3: Acoustic Scale Separation (2-panel: P(k) at z=0 & z=3, and delta_DBI/delta_b at z=0)
plt.rcParams.update({"font.size": 10.5, "axes.grid": True, "grid.alpha": 0.25})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2), dpi=300)

colors = {0.250: "#2ca02c", 0.357: "#1f77b4", 0.400: "#ff7f0e", 0.459: "#d62728", 0.513: "#7f7f7f"}
labels = {
    0.250: r"$M_{\rm DBI}=0.250$ meV ($S_8=0.831$)",
    0.357: r"$M_{\rm DBI}=0.357$ meV (68% UL)",
    0.400: r"$M_{\rm DBI}=0.400$ meV ($S_8$ window)",
    0.459: r"$M_{\rm DBI}=0.459$ meV (Part II MAP)",
    0.513: r"$M_{\rm DBI}=0.513$ meV (95% UL)",
}

ax1.axvspan(0.10, 0.35, color="#1f77b4", alpha=0.10, label=r"Clusters ($10^{14}$–$10^{15}\,M_\odot$)")
ax1.axvspan(1.0, 5.0, color="#ff7f0e", alpha=0.10, label=r"Galaxies ($10^{10}$–$10^{12}\,M_\odot$)")
for M_v in [0.250, 0.357, 0.400, 0.459, 0.513]:
    ax1.semilogx(k_plot_h, curves_z0[M_v], lw=2.2, color=colors[M_v], label=labels[M_v])
ax1.semilogx(k_plot_h, curves_z3[0.459], lw=1.8, ls="--", color="#d62728", label=r"$M=0.459$ meV at $z=3$ (Ly-$\alpha$ safe)")
ax1.axhline(0.5, color="k", ls=":", lw=1.0)
ax1.set_xlim(0.02, 6.0); ax1.set_ylim(-0.03, 1.08)
ax1.set_xlabel(r"Wavenumber $k$ [$h\,\mathrm{Mpc}^{-1}$]")
ax1.set_ylabel(r"Linear Power Ratio $P_{\rm DBI}(k,z)\,/\,P_{\Lambda\rm CDM}(k,z)$")
ax1.set_title("(a) Acoustic Scale Separation ($z=0$) & High-$z$ Preservation ($z=3$)", fontweight="bold")
ax1.legend(loc="lower left", fontsize=7.8, framealpha=0.92)

ax2.axvspan(0.10, 0.35, color="#1f77b4", alpha=0.10)
ax2.axvspan(1.0, 5.0, color="#ff7f0e", alpha=0.10)
for M_v in [0.250, 0.357, 0.400, 0.459, 0.513]:
    ax2.semilogx(k_plot_h, trans_z0[M_v], lw=2.2, color=colors[M_v], label=labels[M_v])
ax2.axhline(0.0, color="k", ls="-", lw=0.9)
ax2.axhline(1.0, color="gray", ls=":", lw=1.0)
ax2.text(0.115, 0.44, "Clusters:\ncondensate\ncollapses", fontsize=8.4, color="#1f77b4", fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#1f77b4", alpha=0.88))
ax2.text(1.35, 0.40, "Galaxies:\nacoustically\nwashed out\n(pure RAR)", fontsize=8.5, color="#b85c00", fontweight="bold")
ax2.set_xlim(0.02, 6.0); ax2.set_ylim(-0.35, 1.12)
ax2.set_xlabel(r"Wavenumber $k$ [$h\,\mathrm{Mpc}^{-1}$]")
ax2.set_ylabel(r"Condensate-to-Baryon Transfer $\delta_{\rm DBI}(k,0)\,/\,\delta_b(k,0)$")
ax2.set_title("(b) Species Decoupling: Cluster Collapse vs. Galactic Washout", fontweight="bold")
ax2.legend(loc="lower left", fontsize=7.8, framealpha=0.92)

plt.tight_layout()
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(FIG_DIR, f"Fig3_CLASS_Acoustic_Scale_Separation.{ext}"), dpi=300, bbox_inches="tight")
plt.close()
print(f"\n[SAVED] {csv_out} & Fig3_CLASS_Acoustic_Scale_Separation.(png|pdf)")
