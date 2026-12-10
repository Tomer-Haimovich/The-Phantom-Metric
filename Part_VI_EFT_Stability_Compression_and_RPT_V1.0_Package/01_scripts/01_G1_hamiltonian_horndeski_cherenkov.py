#!/usr/bin/env python3
"""
Part VI — Script 01 (Standalone, Referee #3 Closure):
1. Aether-unitary gauge eikonal Dirac-Bergmann Schur complement (k >> k_mix).
2. Inline Horndeski Oort-shell ODE & tridiagonal perturbation eigenvalue stability (zero external JSON).
3. Exact Bardeen potential slip check (Phi_N / Psi_- = 1.000000) & UHECR Cherenkov UV bounds.
4. Symbolic proof that naive +X_Q*X_Y induces a ghost K_phi = (1-X_Y)/sqrt(1+g) < 0 for u > 0.096.
"""
import os, sys, json, math, importlib
import numpy as np
import pandas as pd
import sympy as sp
from scipy.linalg import eigh_tridiagonal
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

# 1. Exact 4x4 eikonal Schur complement in Aether-unitary gauge
w, k = sp.symbols("omega k", positive=True)
KB, c2, B, Kphi, Gphi = sp.symbols("K_B c_2 B K_phi G_phi", positive=True)
I = sp.I
def quad_term(vec): return sp.conjugate(vec) * vec.T

M4 = sp.zeros(4, 4)
M4[2, 2] += -6 * w**2 + 2 * k**2
M4[2, 1] +=  2 * I * w * k**2
M4[1, 2] += -2 * I * w * k**2
M4[0, 2] += -2 * k**2
M4[2, 0] += -2 * k**2
c_F   = sp.Matrix([1, 0, 0, 0])
c_th  = sp.Matrix([0, k**2, 3 * I * w, 0])
c_phi = sp.Matrix([0, 0, 0, 1])

M4 = (M4
      + KB * k**2 * quad_term(c_F)
      - c2 * quad_term(c_th)
      + (2 - KB) * B * k**2 * (sp.conjugate(c_F) * c_phi.T + sp.conjugate(c_phi) * c_F.T)).as_mutable()
M4[3, 3] += Kphi * w**2 - Gphi * k**2

A_cc, B_cd, C_dc, D_dd = M4[0:2, 0:2], M4[0:2, 2:4], M4[2:4, 0:2], M4[2:4, 2:4]
M_phys = sp.simplify(D_dd - C_dc * A_cc.inv() * B_cd)
R_cd   = sp.simplify(-A_cc.inv() * B_cd)

K_mat = sp.simplify(M_phys.applyfunc(lambda e: sp.Poly(sp.expand(e), w, k).coeff_monomial(w**2)))
G_mat = sp.simplify(M_phys.applyfunc(lambda e: -sp.Poly(sp.expand(e), w, k).coeff_monomial(k**2)))

# Symbolic ghost check for naive +X_Q*X_Y cross-term (documents why it is rejected!)
MP_s, MD_s, Q_s, Y_s, g_s = sp.symbols("M_P M_D Q Y g", positive=True)
XQ_s, XY_s = MP_s**2 * Q_s**2 / MD_s**4, MP_s**2 * Y_s / MD_s**4
L_naive = MD_s**4 * (1 - sp.sqrt(1 - XQ_s + XQ_s * XY_s + g_s))
K_naive_Q0 = sp.simplify(sp.diff(L_naive, Q_s, 2).subs(Q_s, 0) / MP_s**2)
assert str(K_naive_Q0) == "(M_D**4 - M_P**2*Y)/(M_D**4*sqrt(g + 1))" or sp.simplify(K_naive_Q0 - (1 - XY_s)/sp.sqrt(1 + g_s)) == 0

KB_v, c2_v = P.KB_GOLD, P.C2_BARE
M_dbi_locked  = C.M_DBI_ANCHOR         # 0.250 meV
rho_dbi0_meV4 = C.rho_dbi0_meV4        # 9.7201 meV^4 (exact sync with Om_m0=0.31533!)
gamma_bg_z0   = 1.0 + rho_dbi0_meV4 / (M_dbi_locked**4)

M_P_eV, M_DBI_eV = 2.435e27, M_dbi_locked * 1e-3
Q0_eV = (M_DBI_eV**2) / M_P_eV
k_mix_flrw_eV   = Q0_eV * math.sqrt((gamma_bg_z0**3) / KB_v)
lam_mix_flrw_pc = (1.97327e-7 / k_mix_flrw_eV) / (3.08568e16)

regimes = [
    ("1. Solar System (Saturn)",            "Solar",    5.22e-16, 1.0,                 1e6,                                                0.0,               10.0),
    ("2. Oort Shell (r = R_sc)",            "Oort",     0.368,    1.0,                 1.5,                                                0.0,               10.0),
    ("3. Galactic Disk (u = 0.5)",          "Disk",     1.0,      1.0,                 float(P.mu_smooth(0.5) + 0.5 * P.dmu_smooth(0.5)),  0.0,               10.0),
    ("4. Deep MOND Disk (u = 0.1)",         "DeepMOND", 1.0,      1.0,                 float(P.mu_smooth(0.1) + 0.1 * P.dmu_smooth(0.1)),  0.0,               10.0),
    ("5. Unexpelled Disk (D = 100)",        "Unexp",    1.0,      (100*gamma_bg_z0)**3,float(P.mu_smooth(0.5) + 0.5 * P.dmu_smooth(0.5)),  100*gamma_bg_z0,   10.0),
    ("6. Cluster Halo (X-COP R_500, D=1e3)","Cluster",  0.015,    (1e3*gamma_bg_z0)**3,0.1,                                                1e3*gamma_bg_z0,   1000.0),
    ("7. Homogeneous FLRW (z = 0)",         "FLRW",     1.0,      gamma_bg_z0**3,      0.0,                                                gamma_bg_z0,       1.0e5),
]

E_GeV, Mp_GeV, kpc_GeV_inv = 1.0e11, 2.435e18, 1.5637e35
rows = []
for rname, rshort, Bv, Kpv, mue, Gdbi, L_kpc in regimes:
    Gpv = (2.0 - KB_v) * (1.0 + mue) + Gdbi
    subs = {KB: KB_v, c2: c2_v, B: Bv, Kphi: Kpv, Gphi: Gpv}
    Kn = np.array(K_mat.subs(subs).evalf(), dtype=float)
    Gn = np.array(G_mat.subs(subs).evalf(), dtype=float)
    K_eigs = np.linalg.eigvalsh(Kn)
    K_isq  = np.diag(1.0 / np.sqrt(np.diag(Kn)))
    c2_eigs, evecs = np.linalg.eigh(K_isq @ Gn @ K_isq)
    c2_m = max(float(c2_eigs[0]), 0.0)
    c_m, c_p = math.sqrt(c2_m), math.sqrt(max(float(c2_eigs[1]), 0.0))

    D_m = K_isq @ evecs[:, 0]
    Psi_m, dphi_m = float(D_m[0]), float(D_m[1])
    Phi_u = float(R_cd[0, 0].subs(subs).evalf()) * Psi_m + float(R_cd[0, 1].subs(subs).evalf()) * dphi_m
    Phi_N = Phi_u - ((3.0 * c2_v + 2.0) / c2_v) * c2_m * Psi_m
    slip_ratio = Phi_N / Psi_m
    assert abs(slip_ratio - 1.0) < 1e-4

    eps_Ch = (Phi_N + Psi_m)**2
    L_GeV  = L_kpc * kpc_GeV_inv
    k_UV_max_MeV = math.sqrt(16.0 * math.pi * (Mp_GeV**2) / (E_GeV * eps_Ch * L_GeV)) * 1e3 if (c_m < 1.0 and eps_Ch > 0.0) else float("inf")
    rows.append({
        "Regime": rname, "Short": rshort, "B": Bv,
        "K_eig_min": float(K_eigs[0]), "K_eig_max": float(K_eigs[1]),
        "c_minus": c_m, "c_plus": c_p, "PhiN_over_PsiN": slip_ratio,
        "Ghost_Free": bool(K_eigs[0] > 0.0), "Grad_Stable": bool(c2_eigs[0] > 0.0),
        "eps_Ch": eps_Ch, "L_path_kpc": L_kpc,
        "k_UV_max_MeV": k_UV_max_MeV if math.isfinite(k_UV_max_MeV) else None,
        "Margin_over_MDBI_decades": (math.log10(k_UV_max_MeV / (M_dbi_locked * 1e-9)) if math.isfinite(k_UV_max_MeV) else None),
    })

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT_TAB, "Table1_G1_Hamiltonian_Cherenkov.csv"), index=False)

# 2. Inline Horndeski Oort-shell stability (100% standalone, zero sandbox JSON!)
xg, y_ode, B_ode, *_ = P.solve_horndeski_sigma_ode(mR=P.MSIG_RSC_FID, N=1000)
ds = math.log(xg[1] / xg[0])
one_minus_B = 1.0 - B_ode
d1_dx = np.gradient(one_minus_B, xg)
d2_dx2 = np.gradient(d1_dx, xg)
rg_over_Rsc = P.R_G_SUN / (P.R_SC_SUN_AU * P.AU)
dFT = 2.0 * P.ETA_GB_FID * rg_over_Rsc * np.abs(d1_dx) / (xg**2)
dGT = 2.0 * P.ETA_GB_FID * rg_over_Rsc * np.abs(d2_dx2) / xg
m_eff2_ratio = 1.0 - (xg**(-6)) * B_ode * (1.0 - 2.0 * y_ode**2)

xf = np.exp(np.linspace(math.log(xg[0]) - 0.5*ds, math.log(xg[-1]) + 0.5*ds, len(xg) + 1))
cp = xf[1:] / (P.MSIG_RSC_FID**2 * ds**2)
cm = xf[:-1] / (P.MSIG_RSC_FID**2 * ds**2); cm[0] = 0.0
main_J = (cp + cm) + (xg**3) * m_eff2_ratio
horndeski_lam0 = float(eigh_tridiagonal(main_J, -cp[:-1], eigvals_only=True, select="i", select_range=(0, 0))[0])
horndeski_dFT  = float(np.max(dFT))
horndeski_dGT  = float(np.max(dGT))
dc2_psi_pct    = (P.ALPHA_PSI**2 * (P.MU0_OVER_MP**2) / 9.0) / P.C2_BARE * 100.0

min_kUV_MeV    = float(df["k_UV_max_MeV"].dropna().min())
min_margin_dec = float(df["Margin_over_MDBI_decades"].dropna().min())
disk_kUV_MeV   = float(df.loc[2, "k_UV_max_MeV"])

metrics_01 = {
    "M_DBI_locked_meV": M_dbi_locked, "rho_dbi0_meV4": rho_dbi0_meV4,
    "lam_mix_flrw_pc": round(lam_mix_flrw_pc, 1),
    "all_7_ghost_free": bool(df["Ghost_Free"].all()),
    "all_7_grad_stable": bool(df["Grad_Stable"].all()),
    "max_slip_err": float(np.max(np.abs(df["PhiN_over_PsiN"] - 1.0))),
    "horndeski_lambda0": horndeski_lam0, "horndeski_max_dFT": horndeski_dFT,
    "horndeski_max_dGT": horndeski_dGT, "dc2_psi_pct": dc2_psi_pct,
    "c_minus_solar": float(df.loc[0, "c_minus"]),
    "c_minus_disk": float(df.loc[2, "c_minus"]),
    "c_minus_flrw": float(df.loc[6, "c_minus"]),
    "disk_kUV_max_MeV": disk_kUV_MeV, "min_kUV_max_MeV": min_kUV_MeV,
    "min_UV_margin_decades": min_margin_dec,
}
with open(os.path.join(OUT_JSN, "metrics_01_G1_stability.json"), "w") as f:
    json.dump(metrics_01, f, indent=2)

print(f"[OK] Part VI Script 01 (standalone): lam0={horndeski_lam0:+.2e}, dGT={horndeski_dGT:.2e}, FLRW c_-={df.loc[6,'c_minus']:.3e}, k_UV^max={min_kUV_MeV:.1f} MeV")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.3, "axes.linewidth": 1.0})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.1), dpi=300)
x = np.arange(len(df))
short_lbls = [
    "1. Solar\n(Saturn)", r"2. Oort" + "\n" + r"($R_{\rm sc}$)", "3. Disk\n(u=0.5)",
    "4. Deep\nMOND", "5. Unexp.\n(D=100)", "6. Halo\n(R500)", "7. FLRW\n(z=0)"
]
ax1.semilogy(x, df["c_plus"],  "o-",  color="#1d4ed8", lw=2.2, ms=6.8, label=r"Fast eigenmode $c_+/c$ (superluminal/Aether)")
ax1.semilogy(x, df["c_minus"], "s--", color="#0f766e", lw=2.2, ms=6.8, label=r"Slow eigenmode $c_-/c$ ($>0$; FLRW $c_-=3.9\times 10^{-4}c\simeq 1/\gamma_0$)")
ax1.axhline(1.0, color="#be123c", ls=":", lw=1.6, label=r"Speed of light $c_s = c$ (Cherenkov threshold)")
ax1.fill_between([-0.4, 6.4], 1e-9, 1.0, color="#fef2f2", alpha=0.45, zorder=0)
ax1.text(3.3, 1.2e-8, "Subluminal region ($c_- < c$, eikonal $k\\gg k_{\\rm mix}$):\nRequires EFT UV cutoff $k_{\\rm UV} < k_{\\rm UV}^{\\max}$",
         ha="center", va="bottom", fontsize=7.9, color="#991b1b", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#be123c", alpha=0.92))
ax1.set_xticks(x); ax1.set_xticklabels(short_lbls, fontsize=8.0)
ax1.set_xlim(-0.4, 6.4); ax1.set_ylim(1e-9, 5e5)
ax1.set_ylabel(r"Eikonal Eigenmode Speed $c_\pm / c$", fontsize=10.0)
ax1.set_title(r"(a) Unitary-Gauge Eikonal Eigenmodes ($K_{AB}>0$, $G_{\rm DBI}=\gamma$)", fontsize=9.9, fontweight="bold", pad=8)
ax1.grid(True, ls=":", alpha=0.45)
ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.18), ncol=1, fontsize=7.7, framealpha=0.95)

sub_df = df.iloc[1:].copy()
xb = np.arange(len(sub_df))
kuv_eV = sub_df["k_UV_max_MeV"].values * 1e6
m_dbi_eV = M_dbi_locked * 1e-3
ax2.bar(xb, kuv_eV, width=0.55, color="#0f766e", alpha=0.82, edgecolor="#111827", lw=0.9, zorder=3,
        label=r"Gauge-invariant UV bound $k_{\rm UV}^{\max}$ ($\tau_{\rm Ch}<1$ at $E=10^{11}$ GeV)")
ax2.axhline(m_dbi_eV, color="#be123c", ls="--", lw=2.2, zorder=5,
            label=r"Locked DBI scale $M_{\rm DBI} = 0.250\ {\rm meV} = 2.5\times 10^{-4}\ {\rm eV}$")
ax2.axhspan(1e-6, m_dbi_eV, color="#dcfce7", alpha=0.55, zorder=0)
for i, val_ev in enumerate(kuv_eV):
    lbl_mev = val_ev / 1e6
    txt = f"{lbl_mev:.0f} MeV" if lbl_mev < 1e4 else f"{lbl_mev:.1e}\nMeV"
    ax2.text(xb[i], val_ev * 1.8, txt, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#111827")
ax2.text(2.5, 4e-2, f"EFT UV Margin: $\\geq {min_margin_dec:.1f}$ orders of magnitude\nbelow Cherenkov bound across all 6 subluminal regimes",
         ha="center", va="center", fontsize=7.9, color="#0f766e", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#0f766e", alpha=0.95), zorder=6)
ax2.set_yscale("log"); ax2.set_xticks(xb); ax2.set_xticklabels(short_lbls[1:], fontsize=8.0)
ax2.set_ylim(1e-6, 1e18); ax2.set_ylabel(r"Energy / Momentum Scale [eV]", fontsize=10.0)
ax2.set_title(r"(b) Gauge-Invariant UHECR Cherenkov UV Condition ($k_{\rm UV}\ll k_{\rm UV}^{\max}$)", fontsize=9.9, fontweight="bold", pad=8)
ax2.grid(True, axis="y", ls=":", alpha=0.45, zorder=0)
ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.18), ncol=1, fontsize=7.8, framealpha=0.95)
plt.tight_layout(pad=1.2)
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(OUT_FIG, f"Fig1_G1_Hamiltonian_Cherenkov.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
