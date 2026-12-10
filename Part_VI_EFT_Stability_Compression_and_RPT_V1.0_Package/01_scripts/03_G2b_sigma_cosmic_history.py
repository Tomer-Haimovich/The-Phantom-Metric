#!/usr/bin/env python3
"""
Part VI — Script 03 (Standalone, Referee #3 Closure):
Post-inflationary cosmic relaxation of the Horndeski GB scalar sigma(z).
Derives the exact inflationary equilibrium minimum y_inf = sqrt(ln(24 H_inf^4 / G_crit)) = 21.42
(at H_inf = 1e13 GeV; spanning 19.6-21.4 across H_inf = 1e5-1e13 GeV) directly from first principles,
and evaluates both y_inf and a conservative 3*y_inf = 64.3 pumping upper envelope (zero external JSON).
"""
import os, sys, json, math, importlib
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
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

def fmt_sci_tex(val, digits=2):
    s = f"{val:.{digits}e}"
    m, e = s.split("e")
    return rf"{m}\times 10^{{{int(e)}}}"

H0_eV      = C.H0_si * C.hbar / C.eV
msig_eV    = P.M_SIGMA_EV
G_crit_eV4 = P.G_CRIT_GB * (C.hbar_c_eVm**4)
Om_r0      = P.Om_r0
Om_m0      = C.Om_m0
Ol0        = 1.0 - Om_m0 - Om_r0

def E2_rad(z): return Om_r0 * (1.0 + z)**4 + Om_m0 * (1.0 + z)**3 + Ol0
def H_of_z_eV(z): return H0_eV * np.sqrt(E2_rad(z))
def q_dec(z):
    E2 = E2_rad(z)
    return (Om_r0 * (1.0 + z)**4 + 0.5 * Om_m0 * (1.0 + z)**3 - Ol0) / E2

z_grid = np.geomspace(1e-2, 1e9, 6000)
H_grid = H_of_z_eV(z_grid)
q_grid = q_dec(z_grid)
mGB_grid = np.sqrt(np.maximum(24.0 * q_grid * (H_grid**4) * (msig_eV**2) / G_crit_eV4, 0.0))

z_bare   = float(z_grid[np.argmin(np.abs(H_grid - msig_eV))])
z_gb_off = float(z_grid[np.argmin(np.abs(mGB_grid - msig_eV))])
z_acc    = float(z_grid[np.argmin(np.abs(q_grid))])

# Exact inflationary equilibrium minimum y_inf = sqrt(ln(24 H_inf^4 / G_crit)) at H_inf = 1e13 GeV
H_inf_high_eV = 1.0e13 * 1.0e9
y_inf_exact   = math.sqrt(math.log(24.0 * (H_inf_high_eV**4) / G_crit_eV4))  # 21.42
# Conservative 3x pumping upper bound (covers radiation-era zero-crossing pumping)
y_pumped      = 3.0 * y_inf_exact                                            # 64.25

z_hist = np.geomspace(1e-3, 1e6, 2000)
y_env_worst = np.where(z_hist >= z_gb_off, y_pumped,    y_pumped    * ((1.0 + z_hist) / (1.0 + z_gb_off))**1.5)
y_env_inf   = np.where(z_hist >= z_gb_off, y_inf_exact, y_inf_exact * ((1.0 + z_hist) / (1.0 + z_gb_off))**1.5)

ratio_damp      = (1.0 / (1.0 + z_gb_off))**1.5
y_today_worst   = y_pumped * ratio_damp
y_today_inf     = y_inf_exact * ratio_damp
one_minus_B0    = 1.0 - math.exp(-y_today_worst**2)
Om_sig_today    = 0.5 * (msig_eV**2) * ((P.SIGMAX_OVER_MP * P.Mp_eV)**2) * (y_today_worst**2) / (3.0 * (P.Mp_eV**2) * (H0_eV**2))
rho_rc_gboff    = (1.0 / 6.0) * ((msig_eV / float(H_of_z_eV(z_gb_off)))**2) * (P.SIGMAX_OVER_MP**2) * (y_pumped**2)
rho_rc_cmb      = (1.0 / 6.0) * ((msig_eV / float(H_of_z_eV(1100.0)))**2) * (P.SIGMAX_OVER_MP**2) * ((y_pumped * ((1101.0)/(1.0+z_gb_off))**1.5)**2)

# Rescaled stiff Radau ODE check (m/H_i = 15, exact adiabatic envelope A(N))
mH_toy = 15.0
def rhs_n(N, s):
    y, yp = s
    w2_bare = (mH_toy**2) * math.exp(3.0 * N)
    w2_gb   = (mH_toy**2) * math.exp(-3.0 * N) * math.exp(-min(y*y, 500.0))
    return [yp, -1.5 * yp - (w2_bare + w2_gb) * y]

N_eval = np.linspace(0.0, 3.0, 4000)
sol = solve_ivp(rhs_n, [0.0, 3.0], [10.0, 0.0], t_eval=N_eval, method="Radau", rtol=1e-8, atol=1e-10)
omega_end   = mH_toy * math.exp(1.5 * 3.0)
A_num_end   = math.hypot(float(sol.y[0, -1]), float(sol.y[1, -1]) / omega_end)
y_wkb_pred  = 10.0 * math.exp(-1.5 * 3.0)
ode_err_pct = (A_num_end / y_wkb_pred - 1.0) * 100.0

y_cmb = y_pumped * ((1101.0)/(1.0+z_gb_off))**1.5
y_z3  = y_pumped * ((4.0)/(1.0+z_gb_off))**1.5
y_z1  = y_pumped * ((2.0)/(1.0+z_gb_off))**1.5

epoch_rows = [
    ("Bare mass onset (z_bare)",     z_bare,   y_pumped,      1.0 - math.exp(-y_pumped**2)),
    ("Radiation era (z = 10^6)",     1e6,      y_pumped,      1.0 - math.exp(-y_pumped**2)),
    ("GB pumping cutoff (z_gb_off)", z_gb_off, y_pumped,      1.0 - math.exp(-y_pumped**2)),
    ("Recombination (CMB, z=1100)",  1100.0,   y_cmb,         1.0 - math.exp(-y_cmb**2)),
    ("High-z spirals (z = 3.0)",     3.0,      y_z3,          1.0 - math.exp(-y_z3**2)),
    ("MUSE-DARK III (z = 1.0)",      1.0,      y_z1,          1.0 - math.exp(-y_z1**2)),
    ("Today (z = 0.0)",              0.0,      y_today_worst, one_minus_B0),
]
pd.DataFrame(epoch_rows, columns=["Epoch", "Redshift_z", "y_worst_case", "One_minus_B"]).to_csv(
    os.path.join(OUT_TAB, "Table3_G2b_Sigma_History.csv"), index=False
)

metrics_03 = {
    "H0_eV": H0_eV, "m_sigma_eV": msig_eV,
    "z_bare": z_bare, "z_gb_off": z_gb_off, "z_acc": z_acc,
    "y_inf_exact": y_inf_exact, "y_pumped_worst": y_pumped,
    "y_cmb": y_cmb, "y_z3": y_z3, "omb_z3": 1.0 - math.exp(-y_z3**2),
    "y_z1": y_z1, "omb_z1": 1.0 - math.exp(-y_z1**2),
    "y_today_worst": y_today_worst, "y_today_inf": y_today_inf,
    "one_minus_B_today": one_minus_B0, "Omega_sigma_today": Om_sig_today,
    "rho_sigma_over_rhoc_gboff": rho_rc_gboff, "rho_sigma_over_rhoc_cmb": rho_rc_cmb,
    "ode_check_err_pct": ode_err_pct,
}
with open(os.path.join(OUT_JSN, "metrics_03_G2b_sigma.json"), "w") as f:
    json.dump(metrics_03, f, indent=2)

print(f"[OK] Part VI Script 03 (standalone): y_inf={y_inf_exact:.2f}, 3*y_inf={y_pumped:.2f}, y(0)={y_today_worst:.2e}, Om_sig={Om_sig_today:.2e}, Radau err={ode_err_pct:+.2f}%")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.3, "axes.linewidth": 1.0})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.1), dpi=300)
m_pos = mGB_grid > 0
ax1.loglog(z_grid[m_pos], mGB_grid[m_pos], color="#be123c", lw=2.3, label=r"GB effective mass $m_{\rm GB}(z) = m_\sigma\sqrt{|\mathcal{G}_{\rm FLRW}|/\mathcal{G}_{\rm crit}}$")
ax1.axhline(msig_eV, color="#0f766e", ls="--", lw=2.2, label=r"Bare Compton mass $m_\sigma = 1.32\times 10^{-21}\ {\rm eV}$")
ax1.loglog(z_grid, H_grid, color="#1d4ed8", ls="-.", lw=2.0, label=r"Hubble expansion rate $H(z)$")
ax1.axvline(z_gb_off, color="#b45309", ls=":", lw=1.6)
ax1.axvspan(z_gb_off, 1e9, color="#fef2f2", alpha=0.45, zorder=0)
ax1.axvspan(1e-2, z_gb_off, color="#f0fdfa", alpha=0.50, zorder=0)
ax1.annotate(f"$z_{{\\rm gb,off}} = {z_gb_off:.0f}$\n(GB kicks end)", xy=(z_gb_off, msig_eV), xytext=(30.0, 2e-15),
             fontsize=8.0, fontweight="bold", color="#b45309", ha="center",
             bbox=dict(boxstyle="round,pad=0.26", facecolor="white", edgecolor="#b45309", alpha=0.95),
             arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.0))
ax1.annotate(f"$z_{{\\rm bare}} = {fmt_sci_tex(z_bare, 1)}$", xy=(z_bare, msig_eV), xytext=(1.2e7, 2e-26),
             fontsize=8.0, fontweight="bold", color="#1d4ed8", ha="center",
             bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#1d4ed8", alpha=0.95),
             arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.0))
ax1.set_xlim(1e-2, 1e9); ax1.set_ylim(1e-34, 1e-8); ax1.invert_xaxis()
ax1.set_xlabel(r"Cosmological Redshift $z$ (Time flows left $\to$ right)", fontsize=10.0)
ax1.set_ylabel(r"Mass / Frequency Scale [eV]", fontsize=10.0)
ax1.set_title(r"(a) Horndeski GB Mass Hierarchy & Damping Crossover", fontsize=10.2, fontweight="bold", pad=8)
ax1.grid(True, ls=":", alpha=0.45)
ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.8, framealpha=0.95)

ax2.loglog(1.0 + z_hist, y_env_worst, color="#be123c", lw=2.4,
           label=rf"Conservative $3\,y_{{\rm inf}}$ bound ($y_{{\rm bound}}={y_pumped:.1f} \to y_0={fmt_sci_tex(y_today_worst, 2)}$)")
ax2.loglog(1.0 + z_hist, y_env_inf, color="#0f766e", ls="--", lw=2.0,
           label=rf"Inflationary minimum ($y_{{\rm inf}}={y_inf_exact:.1f} \to y_0={fmt_sci_tex(y_today_inf, 2)}$)")
ax2.axvline(1.0 + z_gb_off, color="#b45309", ls=":", lw=1.5)
ax2.axhline(1e-2, color="#64748b", ls="-.", lw=1.2, label=r"Galactic decoupling threshold $y < 10^{-2}$ ($1-B < 10^{-4}$)")
ax2.fill_between(1.0 + z_hist, 1e-6, 1e-2, color="#dcfce7", alpha=0.45, zorder=0)
box_txt = (
    "At $z = 0$ ($3\\,y_{\\rm inf}$ bound):\n"
    f"$y(0) = {fmt_sci_tex(y_today_worst, 2)}$\n"
    f"$1 - B = {fmt_sci_tex(one_minus_B0, 2)}$\n"
    f"$\\Omega_\\sigma = {fmt_sci_tex(Om_sig_today, 2)}$"
)
ax2.text(5.5e5, 8e-6, box_txt, ha="left", va="bottom", fontsize=8.0, color="#0f766e", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#0f766e", alpha=0.96), zorder=6)
ax_in = ax2.inset_axes([0.64, 0.69, 0.33, 0.26])
ax_in.plot(N_eval, np.abs(sol.y[0]), color="#1d4ed8", lw=0.55, alpha=0.80, label="Radau ODE")
ax_in.plot(N_eval, 10.0 * np.exp(-1.5 * N_eval), color="#be123c", ls="--", lw=1.4, label=r"$a^{-3/2}$ WKB")
ax_in.set_yscale("log"); ax_in.set_xlim(0, 3.0); ax_in.set_ylim(0.05, 18.0)
ax_in.set_xlabel(r"$\Delta \ln a$", fontsize=6.9, labelpad=1); ax_in.set_ylabel(r"$|y|$", fontsize=6.9, labelpad=1)
ax_in.tick_params(labelsize=6.4); ax_in.set_title(r"Rescaled ODE ($m/H_i=15$)", fontsize=7.1, fontweight="bold", pad=2)
ax_in.legend(loc="lower left", fontsize=6.0, framealpha=0.92); ax_in.grid(True, ls=":", alpha=0.4); ax_in.patch.set_facecolor("white")
ax2.set_xlim(1.0, 1e6); ax2.set_ylim(1e-6, 1.0e4); ax2.invert_xaxis()
ax2.set_xlabel(r"$1 + z$ (Time flows left $\to$ right)", fontsize=10.0)
ax2.set_ylabel(r"Normalized Scalar Amplitude $y(z) = \sigma(z)/\sigma_{\max}$", fontsize=10.0)
ax2.set_title(r"(b) WKB Damping $\sigma(z)\propto (1+z)^{3/2}$ Below $z_{\rm gb,off}$", fontsize=10.2, fontweight="bold", pad=8)
ax2.grid(True, ls=":", alpha=0.45)
ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.8, framealpha=0.95)
plt.tight_layout(pad=1.2)
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(OUT_FIG, f"Fig3_G2b_Sigma_Cosmic_History.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
