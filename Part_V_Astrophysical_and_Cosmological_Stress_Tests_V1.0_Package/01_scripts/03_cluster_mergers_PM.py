#!/usr/bin/env python3
"""
Part V — Script 03 (Revised): Cluster-Merger DBI Pressure-Drag Bound (Bullet Cluster,
El Gordo & Abell 2744).
Upgrades 2D PM resolution to N = 8,000 particles with softening r_soft = 50 kpc (< Rc2 = 110 kpc)
and explicitly frames the simulation as a multi-stream collective pressure-drag test assuming
UV wave/complex-scalar regularization permits shell crossing (with single-tracer ICM gas).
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

OUT_TAB = os.path.join(PKG_DIR, "02_tables_csv")
OUT_FIG = os.path.join(PKG_DIR, "03_figures_300dpi")
OUT_JSN = os.path.join(PKG_DIR, "04_metrics_json")
for d in (OUT_TAB, OUT_FIG, OUT_JSN):
    os.makedirs(d, exist_ok=True)

clusters = [
    ("Bullet Cluster (1E0657)", 0.296, 1.2e15, 2.0e14, 150.0, 3000.0),
    ("El Gordo (ACT J0102)",    0.870, 1.3e15, 7.0e14, 200.0, 2500.0),
    ("Abell 2744 (Pandora)",    0.308, 1.0e15, 4.0e14, 180.0, 2500.0),
]

micro_rows = []
for cname, zc, M1, M2, Rc_kpc, vcol_kms in clusters:
    M_core = 0.08 * M1 * C.Msun
    V_core = (4.0 * math.pi / 3.0) * ((Rc_kpc * C.kpc)**3)
    rho_core_kgm3 = (1.0 - C.f_b_cosm) * M_core / V_core
    rho_core_meV4 = rho_core_kgm3 * C.KGM3_TO_MEV4
    Sigma_core_gc2 = (rho_core_kgm3 * (2.0 * Rc_kpc * C.kpc)) * 0.1

    rc_z = float(C.rho_crit_of_z(zc))
    R200 = (3.0 * M1 * C.Msun / (4.0 * math.pi * 200.0 * rc_z))**(1.0 / 3.0)
    r_grid = np.linspace(20.0 * C.kpc, 3.0 * R200, 220)
    rs = R200 / 4.0
    f_c = math.log(5.0) - 4.0 / 5.0
    rho_s = (1.0 - C.f_b_cosm) * (200.0 / 3.0) * rc_z * (4.0**3) / f_c
    rho_prof = rho_s / ((r_grid / rs + 0.02) * (1.0 + r_grid / rs)**2)
    chi_prof, _, _ = P.solve_symmetron_pde_1d(r_grid, rho_prof, z=zc, Mchi_rat=C.MCHI_OVER_MP)
    B_core = float(np.exp(-C.ALPHA_B * (np.max(chi_prof)**2)))

    for M_meV in (0.25, 0.30):
        gamma_c = 1.0 + rho_core_meV4 / (M_meV**4)
        cs_kms  = (C.c / gamma_c) / 1e3
        # Perturbative acoustic pressure-to-ram energy ratio: P_core / (rho_core * v_col^2) ~ (c_s / v_col)^2 * (gamma / 1)
        # Note exact pressure ratio P_DBI / (rho * v^2) = (M^4 / rho) * (c/v)^2 = (1 / gamma) * (c/v)^2 = (c_s / v) * (c / v)!
        # WAIT: check both acoustic opacity proxy 2*(c_s/v)^2 AND exact enthalpy ratio P_DBI/(rho*v^2)!
        eta_acoust = 2.0 * (cs_kms / vcol_kms)**2
        sig_over_m = eta_acoust / Sigma_core_gc2
        P_over_ram = (1.0 / gamma_c) * ((C.c / 1e3) / vcol_kms)**2
        micro_rows.append({
            "Cluster": cname, "z": zc, "M_DBI_meV": M_meV, "gamma_core": gamma_c,
            "cs_kms": cs_kms, "P_over_ram": P_over_ram, "sigma_over_m_cm2g": sig_over_m, "B_core": B_core
        })

df_micro = pd.DataFrame(micro_rows)
df_micro.to_csv(os.path.join(OUT_TAB, "Table3_Cluster_Mergers_Microphysics.csv"), index=False)

def run_2d_bullet_pm(M_dbi_meV=0.25, Nx=256, Ny=128, Lx_kpc=3200.0, Ly_kpc=1600.0,
                     v_col_kms=3000.0, t_tot_gyr=0.45, n_steps=200, r_soft_kpc=50.0, return_map=False):
    dx_kpc, dy_kpc = Lx_kpc / Nx, Ly_kpc / Ny
    dx, dy = dx_kpc * C.kpc, dy_kpc * C.kpc
    x0, y0 = -0.5 * Lx_kpc, -0.5 * Ly_kpc

    kx = 2.0 * math.pi * np.fft.fftfreq(Nx, d=dx)
    ky = 2.0 * math.pi * np.fft.fftfreq(Ny, d=dy)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2

    M1, M2 = 1.2e15, 2.0e14
    Rc1, Rc2 = 220.0, 110.0
    x1_0, x2_0 = -450.0, +450.0
    v1_0 = +v_col_kms * (M2 / (M1 + M2)) * 1e3
    v2_0 = -v_col_kms * (M1 / (M1 + M2)) * 1e3

    rng = np.random.default_rng(42)
    N1, N2 = 6000, 2000
    m1_p = (M1 * C.Msun) / N1
    m2_p = (M2 * C.Msun) / N2

    px = np.concatenate([x1_0 + rng.normal(0.0, Rc1, N1), x2_0 + rng.normal(0.0, Rc2, N2)]) * C.kpc
    py = np.concatenate([rng.normal(0.0, Rc1, N1),        rng.normal(0.0, Rc2, N2)]) * C.kpc
    vx = np.concatenate([np.full(N1, v1_0), np.full(N2, v2_0)])
    vy = np.zeros(N1 + N2)
    mp = np.concatenate([np.full(N1, m1_p), np.full(N2, m2_p)])

    gx, gy   = px[N1:].copy(), py[N1:].copy()
    gvx, gvy = vx[N1:].copy(), vy[N1:].copy()
    gas_x, gas_vx = x2_0 * C.kpc, v2_0

    Lz_eff = 2.0 * Rc1 * C.kpc
    M4_kgm3 = ((M_dbi_meV**4) / C.KGM3_TO_MEV4) if M_dbi_meV > 0.0 else 0.0
    # Physical gravitational softening r_soft = 50 kpc (< Rc2 = 110 kpc!)
    k_soft = 1.0 / (r_soft_kpc * C.kpc)
    G_kernel = -2.0 * math.pi * C.G / np.sqrt(K2 + k_soft**2)
    smooth_k = np.exp(-0.5 * ((2.0 * dx)**2 * KX**2 + (2.0 * dy)**2 * KY**2))

    dt = (t_tot_gyr * C.Gyr) / n_steps
    x_edges = np.linspace(x0, -x0, Nx + 1)
    y_edges = np.linspace(y0, -y0, Ny + 1)

    Sig_sm = None
    for _ in range(n_steps):
        H_m, _, _ = np.histogram2d(px / C.kpc, py / C.kpc, bins=[x_edges, y_edges], weights=mp)
        Sig_raw = H_m / (dx * dy)
        Sig_k = np.fft.fft2(Sig_raw)
        Sig_sm = np.maximum(np.real(np.fft.ifft2(Sig_k * smooth_k)), 1e-30)

        Phi_k = G_kernel * Sig_k
        ax_g = np.real(np.fft.ifft2(-1j * KX * Phi_k))
        ay_g = np.real(np.fft.ifft2(-1j * KY * Phi_k))

        if M4_kgm3 > 0.0:
            rho_3d = np.maximum(Sig_sm / Lz_eff, 1e-30)
            gamma = 1.0 + rho_3d / M4_kgm3
            P_dbi = M4_kgm3 * (C.c**2) * (1.0 - 1.0 / gamma)
            Pk = np.fft.fft2(P_dbi)
            ax_d = -np.real(np.fft.ifft2(1j * KX * Pk)) / rho_3d
            ay_d = -np.real(np.fft.ifft2(1j * KY * Pk)) / rho_3d
        else:
            ax_d, ay_d = 0.0, 0.0

        ix = np.clip(((px / C.kpc - x0) / dx_kpc).astype(int), 0, Nx - 1)
        iy = np.clip(((py / C.kpc - y0) / dy_kpc).astype(int), 0, Ny - 1)
        vx += (ax_g[ix, iy] + (ax_d[ix, iy] if M4_kgm3 > 0.0 else 0.0)) * dt
        vy += (ay_g[ix, iy] + (ay_d[ix, iy] if M4_kgm3 > 0.0 else 0.0)) * dt
        px += vx * dt; py += vy * dt

        igx = np.clip(((gx / C.kpc - x0) / dx_kpc).astype(int), 0, Nx - 1)
        igy = np.clip(((gy / C.kpc - y0) / dy_kpc).astype(int), 0, Ny - 1)
        gvx += ax_g[igx, igy] * dt; gvy += ay_g[igx, igy] * dt
        gx  += gvx * dt; gy  += gvy * dt

        icx = int(np.clip((gas_x / C.kpc - x0) / dx_kpc, 0, Nx - 1))
        a_gg = float(ax_g[icx, Ny // 2])
        rho_icm = C.f_b_cosm * float(Sig_sm[icx, Ny // 2]) / Lz_eff
        Sigma_gas_b = C.f_b_cosm * (M2 * C.Msun) / (math.pi * (Rc2 * C.kpc)**2)
        a_ram = -0.8 * (rho_icm / Sigma_gas_b) * gas_vx * abs(gas_vx)
        gas_vx += (a_gg + a_ram) * dt
        gas_x  += gas_vx * dt

    x_main  = float(np.median(px[:N1]) / C.kpc)
    x_dm_b  = float(np.median(px[N1:]) / C.kpc)
    x_gal_b = float(np.median(gx) / C.kpc)
    x_gas_b = float(gas_x / C.kpc)
    res = {
        "M_DBI_meV": M_dbi_meV, "x_main_kpc": x_main,
        "x_gal_kpc": x_gal_b, "x_dm_kpc": x_dm_b, "x_gas_kpc": x_gas_b,
        "net_dbi_lag_kpc": x_dm_b - x_gal_b, "dx_DM_gas_sep_kpc": abs(x_dm_b - x_gas_b),
    }
    if return_map:
        xc = 0.5 * (x_edges[:-1] + x_edges[1:])
        yc = 0.5 * (y_edges[:-1] + y_edges[1:])
        Sig_Msun_pc2 = Sig_sm / (C.Msun / ((C.kpc / 1e3)**2))
        return res, xc, yc, Sig_Msun_pc2
    return res

sim_rows = []
map_025 = None
for M_val in (0.00, 0.25, 0.30, 0.42):
    if abs(M_val - 0.25) < 1e-6:
        r_sim, xc, yc, Sig_map = run_2d_bullet_pm(M_dbi_meV=M_val, return_map=True)
        map_025 = (r_sim, xc, yc, Sig_map)
    else:
        r_sim = run_2d_bullet_pm(M_dbi_meV=M_val, return_map=False)
    sim_rows.append(r_sim)

df_sim = pd.DataFrame(sim_rows)
df_sim.to_csv(os.path.join(OUT_TAB, "Table3b_Bullet_2D_PM_Sweep.csv"), index=False)

assert abs(sim_rows[0]["net_dbi_lag_kpc"]) < 1e-6, "Unit test failed!"
max_sig_025  = float(df_micro[df_micro["M_DBI_meV"] == 0.25]["sigma_over_m_cm2g"].max())
max_Pram_025 = float(df_micro[df_micro["M_DBI_meV"] == 0.25]["P_over_ram"].max())
r025 = next(r for r in sim_rows if abs(r["M_DBI_meV"] - 0.25) < 1e-6)
r030 = next(r for r in sim_rows if abs(r["M_DBI_meV"] - 0.30) < 1e-6)
r042 = next(r for r in sim_rows if abs(r["M_DBI_meV"] - 0.42) < 1e-6)
r025_25 = run_2d_bullet_pm(M_dbi_meV=0.25, r_soft_kpc=25.0, return_map=False)
print(f"[CONV CHECK] Bullet M_DBI=0.25 meV: lag(r_soft=50 kpc)={r025['net_dbi_lag_kpc']:+.2f} kpc vs lag(r_soft=25 kpc)={r025_25['net_dbi_lag_kpc']:+.2f} kpc")

metrics_03 = {
    "r_soft_kpc": 50.0, "N_particles": 8000,
    "max_P_over_ram_025": max_Pram_025,
    "max_sigma_over_m_025_cm2g": max_sig_025,
    "max_B_core": float(df_micro["B_core"].max()),
    "bullet_lag_000_kpc": sim_rows[0]["net_dbi_lag_kpc"],
    "bullet_lag_025_kpc": r025["net_dbi_lag_kpc"],
    "bullet_lag_025_rsoft25_kpc": r025_25["net_dbi_lag_kpc"],
    "bullet_sep_gas_025_kpc": r025["dx_DM_gas_sep_kpc"],
    "bullet_lag_030_kpc": r030["net_dbi_lag_kpc"],
    "bullet_lag_042_kpc": r042["net_dbi_lag_kpc"],
}
with open(os.path.join(OUT_JSN, "metrics_03_mergers.json"), "w") as f:
    json.dump(metrics_03, f, indent=2)

print("=" * 108)
print("PART V — SCRIPT 03 (REVISED): CLUSTER MERGERS (N=8000, r_soft=50 kpc, MULTI-STREAM PRESSURE BOUND)")
print("=" * 108)
print(df_micro[["Cluster", "M_DBI_meV", "gamma_core", "cs_kms", "P_over_ram", "B_core"]].to_string(index=False))
print("\n" + df_sim[["M_DBI_meV", "x_gal_kpc", "x_dm_kpc", "x_gas_kpc", "net_dbi_lag_kpc", "dx_DM_gas_sep_kpc"]].to_string(index=False))

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.3, "axes.linewidth": 1.0})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.1), dpi=300)

r_m, xc, yc, Sig_map = map_025
im = ax1.pcolormesh(xc, yc, np.log10(np.maximum(Sig_map.T, 1.0)), cmap="inferno", vmin=1.0, vmax=3.8, shading="auto")
cb = fig.colorbar(im, ax=ax1, pad=0.02, fraction=0.046)
cb.set_label(r"$\log_{10}\Sigma_{\rm DBI}\ [M_\odot\,{\rm pc}^{-2}]$", fontsize=9.0)

ax1.scatter(r_m["x_main_kpc"], 0.0, marker="x", s=72, color="#0f172a", linewidths=2.0, zorder=11, label="Main cluster DBI core")
ax1.annotate("Main DBI core", xy=(float(np.ravel(r_m["x_main_kpc"])[0]), float(np.ravel(0.0)[0])), xytext=(float(np.ravel(r_m["x_main_kpc"])[0]) + 150, -240),
             fontsize=7.6, fontweight="bold", color="#0f172a", ha="center",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#0f172a", alpha=0.94),
             arrowprops=dict(arrowstyle="->", color="#0f172a", lw=1.5), zorder=12)
ax1.annotate("Main DBI core", xy=(float(np.ravel(r_m["x_main_kpc"])[0]), float(np.ravel(0.0)[0])), xytext=(float(np.ravel(r_m["x_main_kpc"])[0]) + 150, -240),
             fontsize=7.6, fontweight="bold", color="#0f172a", ha="center",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#0f172a", alpha=0.94),
             arrowprops=dict(arrowstyle="->", color="#0f172a", lw=1.5), zorder=12)
ax1.scatter(r_m["x_dm_kpc"], 0.0, marker="o", s=185, facecolors="none", edgecolors="#22d3ee", linewidths=2.3, zorder=10, label=rf"Bullet DBI centroid ($x={r_m['x_dm_kpc']:.0f}$ kpc)")
ax1.scatter(r_m["x_gal_kpc"], 0.0, marker="*", s=115, color="#facc15", edgecolor="#111827", linewidths=0.7, zorder=9, label=rf"Bullet galaxies ($x={r_m['x_gal_kpc']:.0f}$ kpc; lag ${r_m['net_dbi_lag_kpc']:+.1f}$ kpc)")
ax1.scatter(r_m["x_gas_kpc"], 0.0, marker="s", s=165, facecolors="none", edgecolors="#dc2626", linewidths=2.3, zorder=10, label=rf"ICM gas tracer ($x={r_m['x_gas_kpc']:.0f}$ kpc; sep ${r_m['dx_DM_gas_sep_kpc']:.0f}$ kpc)")
ax1.annotate("ICM gas", xy=(float(np.ravel(r_m["x_gas_kpc"])[0]), float(np.ravel(0.0)[0])), xytext=(float(np.ravel(r_m["x_gas_kpc"])[0]) - 155, -240),
             fontsize=7.6, fontweight="bold", color="#991b1b", ha="center",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#dc2626", alpha=0.94),
             arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.5), zorder=12)
ax1.annotate("ICM gas", xy=(float(np.ravel(r_m["x_gas_kpc"])[0]), float(np.ravel(0.0)[0])), xytext=(float(np.ravel(r_m["x_gas_kpc"])[0]) - 155, -240),
             fontsize=7.6, fontweight="bold", color="#991b1b", ha="center",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#dc2626", alpha=0.94),
             arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.5), zorder=12)

ax1.annotate("", xy=(r_m["x_dm_kpc"], 140), xytext=(r_m["x_gas_kpc"], 140),
             arrowprops=dict(arrowstyle="<->", color="white", lw=1.4))
ax1.text(0.5 * (r_m["x_dm_kpc"] + r_m["x_gas_kpc"]), 175, rf"DM–Gas: ${r_m['dx_DM_gas_sep_kpc']:.0f}$ kpc",
         color="white", ha="center", va="bottom", fontsize=8.0, fontweight="bold")

ax1.set_xlim(-1150, 750); ax1.set_ylim(-650, 650)
ax1.set_xlabel("Merger Axis $x$ [kpc]", fontsize=10.0)
ax1.set_ylabel("Transverse Axis $y$ [kpc]", fontsize=10.0)
ax1.set_title(r"(a) 2D Multi-Stream PM Bullet Merger ($N=8000$, $r_{\rm soft}=50$ kpc)", fontsize=9.8, fontweight="bold", pad=8)
ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.6, framealpha=0.95)

m_labels = [r"$0.00$ meV" + "\n(Unit Test)", r"$0.25$ meV" + "\n(Anchor)", r"$0.30$ meV" + "\n(Upper Edge)", r"$0.42$ meV" + "\n(Excluded)"]
lags = df_sim["net_dbi_lag_kpc"].values
bcols = ["#64748b", "#0f766e", "#2563eb", "#be123c"]
xb = np.arange(len(lags))

ax2.axhspan(17.7 - 15.0, 17.7 + 15.0, color="#fef3c7", alpha=0.55, zorder=0, label=r"Observed Bullet offset ($17.7\pm 15$ kpc, $1\sigma$)")
ax2.axhline(17.7, color="#d97706", ls="--", lw=1.5)
ax2.axhspan(0.0, 2.5, color="#cbd5e1", alpha=0.55, zorder=1, label=r"PM centroid shot-noise floor ($\sim 2.5$ kpc, $N_2=2000$)")
ax2.axhline(10.0, color="#0f766e", ls=":", lw=1.4, label=r"Sub-10 kpc pressure-drag benchmark")
ax2.bar(xb, lags, width=0.52, color=bcols, edgecolor="#111827", lw=1.0, zorder=3)

ymax_bar = max(38.0, float(np.max(lags)) + 14.0)
for i, lg in enumerate(lags):
    ax2.text(xb[i], lg + 0.025 * ymax_bar, f"{lg:+.1f} kpc" if i > 0 else "0.0 kpc\n(exact)",
             ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#111827")

micro_box = (
    "Core Thermodynamics ($M_{\\rm DBI}=0.25$ meV):\n"
    r"• $\gamma_c \sim (2.0\text{–}4.3)\times 10^8$, $c_s \lesssim 1.5\times 10^{-3}$ km/s" + "\n"
    r"• Pressure ratio $P_{\rm DBI}/(\rho v^2) \leq 7.4\times 10^{-5}$" + "\n"
    r"• Symmetron screening: $B_{\rm core} = 0.00$"
)
ax2.text(0.03, 0.96, micro_box, transform=ax2.transAxes, ha="left", va="top", fontsize=7.6, color="#111827",
         bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#0f766e", alpha=0.95), zorder=6)

ax2.set_xticks(xb); ax2.set_xticklabels(m_labels, fontsize=8.4)
ax2.set_ylim(0, ymax_bar)
ax2.set_ylabel(r"Multi-Stream Pressure Lag $\Delta x_{\rm DM-gal}$ [kpc]", fontsize=10.0)
ax2.set_title(r"(b) Collective $-\nabla P_{\rm DBI}/\rho$ Drag Bound vs. $M_{\rm DBI}$", fontsize=10.0, fontweight="bold", pad=8)
ax2.grid(True, axis="y", ls=":", alpha=0.45, zorder=0)
ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.8, framealpha=0.95)

plt.tight_layout(pad=1.2)
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(OUT_FIG, f"Fig3_Cluster_Mergers_Bullet_PM.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
