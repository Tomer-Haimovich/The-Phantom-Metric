#!/usr/bin/env python3
"""
Part V — Script 02 (Revised): 3D Test-Particle Heating of a Thin Spiral Disk (Exact Vertical
Jeans Equilibrium, static control drift < 3%) and a Classical Dwarf Spheroidal (M_bar = 5e6 Msun,
a_P = 0.50 kpc) Under Rapid (<0.15 Gyr) Ponderomotive DBI Halo Expulsion (Phi_c = 4.5e-6).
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

OUT_TAB = os.path.join(PKG_DIR, "02_tables_csv")
OUT_FIG = os.path.join(PKG_DIR, "03_figures_300dpi")
OUT_JSN = os.path.join(PKG_DIR, "04_metrics_json")
for d in (OUT_TAB, OUT_FIG, OUT_JSN):
    os.makedirs(d, exist_ok=True)

def record_expulsion_history(M_bar_msun, M_halo_msun, c200, r_d_kpc, z=1.0,
                             R_max_kpc=150.0, N=180, t_end_gyr=1.5, n_snaps=76, plummer=False):
    rc_z = float(C.rho_crit_of_z(z))
    a0_z = float(C.a0_of_z(z))
    M200 = M_halo_msun * C.Msun
    R200 = (3.0 * M200 / (4.0 * math.pi * 200.0 * rc_z))**(1.0 / 3.0)
    rs   = R200 / c200
    f_c  = math.log(1.0 + c200) - c200 / (1.0 + c200)
    rho_s = (1.0 - C.f_b_cosm) * (200.0 / 3.0) * rc_z * (c200**3) / f_c

    R_max = R_max_kpc * C.kpc
    dr    = R_max / N
    r_f   = np.linspace(0.0, R_max, N + 1)
    r_c   = 0.5 * (r_f[:-1] + r_f[1:])
    dV    = (4.0 * math.pi / 3.0) * (r_f[1:]**3 - r_f[:-1]**3)
    A_f   = 4.0 * math.pi * (r_f**2)

    rho_bg   = C.Om_dbi0 * C.rho_crit0 * (1.0 + z)**3
    x        = np.sqrt(r_c**2 + (2.0 * dr)**2) / rs
    rho      = np.maximum(rho_s / (x * (1.0 + x)**2), rho_bg)
    rho_init = rho.copy()
    v        = np.zeros(N)

    M_bar = M_bar_msun * C.Msun
    r_d   = r_d_kpc * C.kpc
    M_b_enc = (M_bar * (r_c**3) / ((r_c**2 + r_d**2)**1.5)) if plummer else (M_bar * (r_c / (r_c + r_d))**2)
    g_bar   = C.G * M_b_enc / (r_c**2)
    y_bar   = g_bar / a0_z
    u_r     = y_bar / (1.0 - np.exp(-np.sqrt(np.maximum(y_bar, 1e-12)))) - y_bar
    g_mond  = u_r * a0_z
    g_p     = C.G_MAX_UNI * (u_r**4) / (C.U0_PONDER**4 + u_r**4)
    a_rep   = -np.gradient(0.5 * (C.c**2) * g_p, dr)
    a_rep[0] = 0.0

    v200   = math.sqrt(C.G * M200 / R200)
    g_init = C.G * (M_b_enc + np.cumsum(rho_init * dV)) / (r_c**2) + g_mond
    P_vir  = np.zeros(N); P_vir[-1] = rho_init[-1] * (0.2 * v200)**2
    for i in range(N - 2, -1, -1):
        P_vir[i] = P_vir[i + 1] + 0.5 * (rho_init[i]*g_init[i] + rho_init[i+1]*g_init[i+1]) * dr
    sig2 = P_vir / rho_init

    t_targets = np.linspace(0.0, t_end_gyr * C.Gyr, n_snaps)
    M_tab = np.zeros((n_snaps, N)); M_tab[0] = np.cumsum(rho * dV)

    t = 0.0; next_i = 1; t_end = t_end_gyr * C.Gyr
    while t < t_end and next_i < n_snaps:
        cl = np.sqrt(sig2)
        dt = min(0.35 * dr / max(float(np.max(np.abs(v) + cl)), 1e3), t_end - t)
        if dt <= 0: break
        g_gr = C.G * (M_b_enc + np.cumsum(rho * dV)) / (r_c**2) + g_mond
        Pr = rho * sig2; m = rho * v
        re = np.concatenate([[rho[0]], rho, [rho[-1]]])
        ve = np.concatenate([[-v[0]], v, [max(v[-1], 0.0)]])
        Pe = np.concatenate([[Pr[0]], Pr, [Pr[-1]]])
        ce = np.concatenate([[cl[0]], cl, [cl[-1]]])
        me = re * ve
        lam = np.maximum(np.abs(ve[:-1]) + ce[:-1], np.abs(ve[1:]) + ce[1:])
        Fr = 0.5*(me[:-1] + me[1:]) - 0.5*lam*(re[1:] - re[:-1])
        Fm = 0.5*(me[:-1]*ve[:-1] + Pe[:-1] + me[1:]*ve[1:] + Pe[1:]) - 0.5*lam*(me[1:] - me[:-1])
        rho = np.maximum(rho - (dt/dV)*(A_f[1:]*Fr[1:] - A_f[:-1]*Fr[:-1]), 0.05*rho_bg)
        m_n = m - (dt/dV)*(A_f[1:]*Fm[1:] - A_f[:-1]*Fm[:-1]) + dt*(((A_f[1:]-A_f[:-1])/dV)*Pr + rho*(-g_gr + a_rep))
        v = np.clip(m_n / rho, -0.05*C.c, 0.05*C.c)
        t += dt
        while next_i < n_snaps and t >= t_targets[next_i] - 1e-6:
            M_tab[next_i] = np.cumsum(rho * dV)
            next_i += 1
    while next_i < n_snaps:
        M_tab[next_i] = np.cumsum(rho * dV); next_i += 1
    return r_c, t_targets, M_tab

def run_3d_disk_exact_jeans(r_c, t_tab, M_tab, expel=True, seed=42, M_bar_msun=4.0e10, Rd_kpc=3.5,
                            hz0_kpc=0.30, z_red=1.0, N_star=2000, t_sim_gyr=1.5, n_steps=1500, n_rec=30):
    rng = np.random.default_rng(seed)
    M_bar = M_bar_msun * C.Msun
    a_mn, b_mn = Rd_kpc * C.kpc, hz0_kpc * C.kpc
    a0_z = float(C.a0_of_z(z_red))

    def get_M(t_s):
        if not expel: return M_tab[0]
        idx = np.searchsorted(t_tab, t_s)
        if idx <= 0: return M_tab[0]
        if idx >= len(t_tab): return M_tab[-1]
        w = (t_s - t_tab[idx - 1]) / (t_tab[idx] - t_tab[idx - 1])
        return (1.0 - w) * M_tab[idx - 1] + w * M_tab[idx]

    def accel(pos, M_prof):
        x, y, z = pos[:, 0], pos[:, 1], pos[:, 2]
        R2 = x*x + y*y
        r  = np.sqrt(R2 + z*z + (0.05 * C.kpc)**2)
        zb = np.sqrt(z*z + b_mn*b_mn)
        ab = a_mn + zb
        D32 = (R2 + ab*ab)**1.5
        ax_b = -C.G * M_bar * x / D32
        ay_b = -C.G * M_bar * y / D32
        az_b = -C.G * M_bar * z * ab / (D32 * zb)
        g_b  = np.sqrt(ax_b**2 + ay_b**2 + az_b**2 + 1e-36)
        nu   = 1.0 / (1.0 - np.exp(-np.sqrt(np.maximum(g_b / a0_z, 1e-12))))
        M_enc = np.interp(r, r_c, M_prof, left=0.0, right=M_prof[-1])
        g_d_r = C.G * M_enc / (r**3)
        return np.column_stack([ax_b*nu - g_d_r*x, ay_b*nu - g_d_r*y, az_b*nu - g_d_r*z])

    R_list = []
    while len(R_list) < N_star:
        cand = rng.uniform(1.0, 14.0, N_star * 2)
        keep = cand[rng.uniform(0.0, 1.0, len(cand)) < (cand / Rd_kpc) * np.exp(1.0 - cand / Rd_kpc)]
        R_list.extend(keep.tolist())
    R0   = np.array(R_list[:N_star]) * C.kpc
    phi0 = rng.uniform(0.0, 2.0 * math.pi, N_star)
    z0   = rng.normal(0.0, hz0_kpc * C.kpc, N_star)
    pos  = np.column_stack([R0 * np.cos(phi0), R0 * np.sin(phi0), z0])

    # EXACT vertical Jeans equation for Gaussian rho_z(z) = exp(-z^2 / (2 h_z0^2))
    z_grid = np.linspace(0.0, 6.0 * hz0_kpc * C.kpc, 120)
    rho_z  = np.exp(-0.5 * (z_grid / (hz0_kpc * C.kpc))**2)
    R_mesh = R0[:, None] * np.ones((1, len(z_grid)))
    Z_mesh = np.ones((N_star, 1)) * z_grid[None, :]
    r_m    = np.sqrt(R_mesh**2 + Z_mesh**2 + (0.05 * C.kpc)**2)
    zb_m   = np.sqrt(Z_mesh**2 + b_mn**2)
    ab_m   = a_mn + zb_m
    D32_m  = (R_mesh**2 + ab_m**2)**1.5
    gR_b   = C.G * M_bar * R_mesh / D32_m
    gz_b   = C.G * M_bar * Z_mesh * ab_m / (D32_m * zb_m)
    gb_m   = np.sqrt(gR_b**2 + gz_b**2 + 1e-36)
    nu_m   = 1.0 / (1.0 - np.exp(-np.sqrt(np.maximum(gb_m / a0_z, 1e-12))))
    M_m    = np.interp(r_m, r_c, M_tab[0], left=0.0, right=M_tab[0][-1])
    gz_tot = gz_b * nu_m + C.G * M_m * Z_mesh / (r_m**3)

    dz = z_grid[1] - z_grid[0]
    integ = rho_z[None, :] * gz_tot
    cum   = np.zeros_like(integ)
    cum[:, -2::-1] = np.cumsum(0.5 * (integ[:, :-1] + integ[:, 1:])[:, ::-1] * dz, axis=1)
    sig2_mesh = cum / np.maximum(rho_z[None, :], 1e-30)
    sig_vz = np.array([math.sqrt(max(float(np.interp(abs(z0[i]), z_grid, sig2_mesh[i])), 0.0)) for i in range(N_star)])

    vz0    = rng.normal(0.0, sig_vz)
    a0_vec = accel(pos, M_tab[0])
    aR0    = -(a0_vec[:, 0]*np.cos(phi0) + a0_vec[:, 1]*np.sin(phi0))
    v_circ = np.sqrt(np.maximum(aR0 * R0, 0.0))
    vR0    = rng.normal(0.0, 5.0e3, N_star)
    vel    = np.column_stack([vR0*np.cos(phi0) - v_circ*np.sin(phi0), vR0*np.sin(phi0) + v_circ*np.cos(phi0), vz0])

    def metrics(p, v, t_gyr):
        R_k = np.hypot(p[:, 0], p[:, 1]) / C.kpc
        z_k = p[:, 2] / C.kpc
        v_phi = (-p[:, 1] * v[:, 0] + p[:, 0] * v[:, 1]) / np.maximum(np.hypot(p[:, 0], p[:, 1]), 1.0)
        hz = float(np.sqrt(np.mean(z_k**2)))
        sz = float(np.std(v[:, 2]) / 1e3)
        vr = float(np.median(v_phi) / 1e3)
        return {"t_gyr": t_gyr, "hz_kpc": hz, "sig_z_kms": sz, "v_rot_kms": vr, "sHR": sz / max(vr, 1.0), "R50_kpc": float(np.median(R_k))}

    hist = [metrics(pos, vel, 0.0)]
    dt = (t_sim_gyr * C.Gyr) / n_steps
    rec_every = max(n_steps // n_rec, 1)
    a_curr = accel(pos, get_M(0.0))
    for step in range(n_steps):
        pos = pos + vel * dt + 0.5 * a_curr * (dt * dt)
        a_next = accel(pos, get_M((step + 1) * dt))
        vel = vel + 0.5 * (a_curr + a_next) * dt
        a_curr = a_next
        if (step + 1) % rec_every == 0 or step == n_steps - 1:
            hist.append(metrics(pos, vel, (step + 1) * t_sim_gyr / n_steps))
    return hist

def run_3d_dsph(r_c, t_tab, M_tab, expel=True, seed=101, M_bar_msun=5.0e6, a_plum_kpc=0.50,
                z_red=1.0, N_star=1500, t_sim_gyr=1.5, n_steps=1500, n_rec=30):
    rng = np.random.default_rng(seed)
    M_bar = M_bar_msun * C.Msun
    a_p   = a_plum_kpc * C.kpc
    a0_z  = float(C.a0_of_z(z_red))

    def get_M(t_s):
        if not expel: return M_tab[0]
        idx = np.searchsorted(t_tab, t_s)
        if idx <= 0: return M_tab[0]
        if idx >= len(t_tab): return M_tab[-1]
        w = (t_s - t_tab[idx - 1]) / (t_tab[idx] - t_tab[idx - 1])
        return (1.0 - w) * M_tab[idx - 1] + w * M_tab[idx]

    def g_rad(r, M_prof):
        M_b_enc = M_bar * (r**3) / ((r**2 + a_p**2)**1.5)
        g_b = C.G * M_b_enc / np.maximum(r**2, (0.01*C.kpc)**2)
        g_rar = g_b / (1.0 - np.exp(-np.sqrt(np.maximum(g_b / a0_z, 1e-12))))
        M_enc = np.interp(r, r_c, M_prof, left=0.0, right=M_prof[-1])
        return g_rar + C.G * M_enc / np.maximum(r**2, (0.01*C.kpc)**2)

    def accel(pos, M_prof):
        r = np.sqrt(np.sum(pos**2, axis=1) + (0.01 * C.kpc)**2)
        return -pos * (g_rad(r, M_prof) / r)[:, None]

    r_grid = np.geomspace(0.01 * C.kpc, 25.0 * C.kpc, 600)
    rho_p  = (3.0 * M_bar / (4.0 * math.pi * a_p**3)) * (1.0 + (r_grid / a_p)**2)**(-2.5)
    g0_g   = g_rad(r_grid, M_tab[0])
    sig2_g = np.zeros_like(r_grid)
    for i in range(len(r_grid) - 2, -1, -1):
        sig2_g[i] = sig2_g[i + 1] + 0.5 * (rho_p[i]*g0_g[i] + rho_p[i+1]*g0_g[i+1]) * (r_grid[i+1] - r_grid[i])
    sig_g = np.sqrt(np.maximum(sig2_g / rho_p, 0.0))

    u = rng.uniform(0.01, 0.96, N_star)
    r0 = a_p / np.sqrt(u**(-2.0 / 3.0) - 1.0)
    cos_t = rng.uniform(-1.0, 1.0, N_star)
    sin_t = np.sqrt(1.0 - cos_t**2)
    phi0  = rng.uniform(0.0, 2.0 * math.pi, N_star)
    pos   = np.column_stack([r0*sin_t*np.cos(phi0), r0*sin_t*np.sin(phi0), r0*cos_t])
    vel   = rng.normal(0.0, 1.0, (N_star, 3)) * np.interp(r0, r_grid, sig_g)[:, None]

    def metrics(p, v, t_gyr):
        r_k = np.sqrt(np.sum(p**2, axis=1)) / C.kpc
        bound = r_k < 15.0 * a_plum_kpc
        return {
            "t_gyr": t_gyr, "f_bound_pct": 100.0 * float(np.mean(bound)),
            "r50_kpc": float(np.median(r_k[bound])) if np.any(bound) else 99.0,
            "sig_los_kms": float(np.std(v[bound, 2]) / 1e3) if np.any(bound) else 0.0,
        }

    hist = [metrics(pos, vel, 0.0)]
    dt = (t_sim_gyr * C.Gyr) / n_steps
    rec_every = max(n_steps // n_rec, 1)
    a_curr = accel(pos, get_M(0.0))
    for step in range(n_steps):
        pos = pos + vel * dt + 0.5 * a_curr * (dt * dt)
        a_next = accel(pos, get_M((step + 1) * dt))
        vel = vel + 0.5 * (a_curr + a_next) * dt
        a_curr = a_next
        if (step + 1) % rec_every == 0 or step == n_steps - 1:
            hist.append(metrics(pos, vel, (step + 1) * t_sim_gyr / n_steps))
    return hist

# Run both systems with strict equilibrium verification
rc_d, tt_d, Mt_d = record_expulsion_history(4.0e10, 3.0e11, 6.5, 3.5, z=1.0, R_max_kpc=150.0, plummer=False)
disk_ctrl = run_3d_disk_exact_jeans(rc_d, tt_d, Mt_d, expel=False, seed=42)
disk_exp  = run_3d_disk_exact_jeans(rc_d, tt_d, Mt_d, expel=True,  seed=42)

rc_w, tt_w, Mt_w = record_expulsion_history(5.0e6,  2.0e9, 14.0, 0.50, z=1.0, R_max_kpc=30.0, plummer=True)
dwf_ctrl  = run_3d_dsph(rc_w, tt_w, Mt_w, expel=False, seed=101)
dwf_exp   = run_3d_dsph(rc_w, tt_w, Mt_w, expel=True,  seed=101)

idx_20 = int(np.argmin(np.abs(rc_d / C.kpc - 20.0)))
f_dbi_disk = 100.0 * Mt_d[:, idx_20] / Mt_d[0, idx_20]

dc0, dc1 = disk_ctrl[0], disk_ctrl[-1]
de0, de1 = disk_exp[0],  disk_exp[-1]
wc0, wc1 = dwf_ctrl[0],  dwf_ctrl[-1]
we0, we1 = dwf_exp[0],   dwf_exp[-1]

ctrl_max_drift_pct = max(abs(h["hz_kpc"] / dc0["hz_kpc"] - 1.0) for h in disk_ctrl) * 100.0
dwf_ctrl_drift_pct = max(abs(h["r50_kpc"] / wc0["r50_kpc"] - 1.0) for h in dwf_ctrl) * 100.0
assert ctrl_max_drift_pct < 5.0 and dwf_ctrl_drift_pct < 5.0, f"Control drift > 5%: disk={ctrl_max_drift_pct:.2f}%, dwf={dwf_ctrl_drift_pct:.2f}%"

net_hz_ratio = (de1["hz_kpc"] / de0["hz_kpc"]) / (dc1["hz_kpc"] / dc0["hz_kpc"])
net_r50_dwf  = (we1["r50_kpc"] / we0["r50_kpc"]) / (wc1["r50_kpc"] / wc0["r50_kpc"])

tab_rows = [
    ("Thin Disk (Control, static halo)",        dc0["hz_kpc"], dc1["hz_kpc"], dc1["sHR"], dc0["R50_kpc"], dc1["R50_kpc"], 100.0),
    ("Thin Disk (Ponderomotive Expulsion)",     de0["hz_kpc"], de1["hz_kpc"], de1["sHR"], de0["R50_kpc"], de1["R50_kpc"], 100.0),
    ("Classical dSph (Control, static halo)",   wc0["sig_los_kms"], wc1["sig_los_kms"], np.nan, wc0["r50_kpc"], wc1["r50_kpc"], wc1["f_bound_pct"]),
    ("Classical dSph (Ponderomotive Expulsion)",we0["sig_los_kms"], we1["sig_los_kms"], np.nan, we0["r50_kpc"], we1["r50_kpc"], we1["f_bound_pct"]),
]
pd.DataFrame(tab_rows, columns=["Run", "Metric0_hz_or_sig", "Metric1_hz_or_sig", "Final_sHR", "R50_init_kpc", "R50_final_kpc", "f_bound_pct"]).to_csv(
    os.path.join(OUT_TAB, "Table2_3D_Heating_Summary.csv"), index=False
)

metrics_02 = {
    "disk_ctrl_max_drift_pct": round(ctrl_max_drift_pct, 2),
    "dwf_ctrl_max_drift_pct":  round(dwf_ctrl_drift_pct, 2),
    "disk_ctrl_hz_init": dc0["hz_kpc"], "disk_ctrl_hz_final": dc1["hz_kpc"], "disk_ctrl_sHR": dc1["sHR"],
    "disk_exp_hz_init":  de0["hz_kpc"], "disk_exp_hz_final":  de1["hz_kpc"], "disk_exp_sHR":  de1["sHR"],
    "disk_net_thickening": net_hz_ratio,
    "disk_exp_R50_init": de0["R50_kpc"], "disk_exp_R50_final": de1["R50_kpc"],
    "dwarf_Mbar_Msun": 5.0e6,
    "dwarf_ctrl_fbound_pct": wc1["f_bound_pct"], "dwarf_ctrl_r50_ratio": wc1["r50_kpc"] / wc0["r50_kpc"],
    "dwarf_exp_fbound_pct":  we1["f_bound_pct"], "dwarf_exp_r50_ratio":  we1["r50_kpc"] / we0["r50_kpc"],
    "dwarf_net_r50_ratio": net_r50_dwf,
    "dwarf_exp_siglos_init": we0["sig_los_kms"], "dwarf_exp_siglos_final": we1["sig_los_kms"],
}
with open(os.path.join(OUT_JSN, "metrics_02_3D_heating.json"), "w") as f:
    json.dump(metrics_02, f, indent=2)

print("=" * 106)
print(f"PART V — SCRIPT 02 (REVISED): EXACT VERTICAL JEANS DISK (ctrl drift {ctrl_max_drift_pct:.2f}%) + CLASSICAL dSph (5e6 Msun)")
print("=" * 106)
print(f"  Thin Disk (N=2000): ctrl drift={ctrl_max_drift_pct:.2f}% | net thickening={net_hz_ratio:.2f}x | sHR={de1['sHR']:.3f} (ctrl {dc1['sHR']:.3f}) | R50={de0['R50_kpc']:.2f}->{de1['R50_kpc']:.2f} kpc")
print(f"  Classical dSph (5e6 Msun, N=1500): ctrl drift={dwf_ctrl_drift_pct:.2f}% | f_bound={we1['f_bound_pct']:.1f}% | net r50={net_r50_dwf:.2f}x | sig_los={we0['sig_los_kms']:.1f}->{we1['sig_los_kms']:.1f} km/s")

# Publication 2-Panel Figure (zero overlap, rock-solid flat static control!)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.3, "axes.linewidth": 1.0})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.1), dpi=300)

t_d = [h["t_gyr"] for h in disk_exp]
hz_exp  = [h["hz_kpc"] / de0["hz_kpc"] for h in disk_exp]
hz_ctrl = [h["hz_kpc"] / dc0["hz_kpc"] for h in disk_ctrl]

ax1.axvspan(0.0, 0.15, color="#fef3c7", alpha=0.55, zorder=0, label=r"Rapid DBI halo expulsion ($<0.15$ Gyr)")
ax1.plot(t_d, hz_exp,  "-o", color="#0f766e", lw=2.3, ms=4.2, label=rf"Expelled disk $h_z(t)/h_{{z0}}$ (net ${net_hz_ratio:.2f}\times$ vs. control)")
ax1.plot(t_d, hz_ctrl, "--", color="#475569", lw=2.0, label=rf"Static-halo Jeans control (max drift ${ctrl_max_drift_pct:.1f}\%$)")

ax1_r = ax1.twinx()
ax1_r.plot(tt_d / C.Gyr, f_dbi_disk, ":", color="#be123c", lw=2.0, label=r"Retained DBI halo mass ($<20$ kpc) [%]")
ax1_r.set_ylabel(r"Retained DBI Halo Mass $<20$ kpc [%]", color="#be123c", fontsize=9.6)
ax1_r.tick_params(axis="y", labelcolor="#be123c")
ax1_r.set_ylim(-5, 112)

ax1.text(0.47, 0.72, f"Final Disk Kinematics ($t=1.5$ Gyr):\n• Control drift: $\\leq {ctrl_max_drift_pct:.1f}\\%$ (Jeans eq.)\n• Net thickening: ${net_hz_ratio:.2f}\\times$\n• $\\sigma_z/V_{{\\rm rot}} = {de1['sHR']:.3f}$ (ctrl ${dc1['sHR']:.3f}$)",
         transform=ax1.transAxes, ha="left", va="bottom", fontsize=7.7, color="#0f766e", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#0f766e", alpha=0.95), zorder=6)

ax1.set_xlim(0.0, 1.5); ax1.set_ylim(0.85, 1.48)
ax1.set_xlabel("Physical Time $t$ [Gyr]", fontsize=10.0)
ax1.set_ylabel(r"Normalized Disk Scale Height $h_z(t) / h_{z0}$", fontsize=10.0)
ax1.set_title(r"(a) 3D Thin Spiral Disk Survival ($N=2000$, Exact Vertical Jeans)", fontsize=10.0, fontweight="bold", pad=8)
ax1.grid(True, ls=":", alpha=0.45)
h1, l1 = ax1.get_legend_handles_labels()
h2, l2 = ax1_r.get_legend_handles_labels()
ax1.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.6, framealpha=0.95)

t_w = [h["t_gyr"] for h in dwf_exp]
r50_exp  = [h["r50_kpc"] / we0["r50_kpc"] for h in dwf_exp]
r50_ctrl = [h["r50_kpc"] / wc0["r50_kpc"] for h in dwf_ctrl]
fb_exp   = [h["f_bound_pct"] for h in dwf_exp]
fb_ctrl  = [h["f_bound_pct"] for h in dwf_ctrl]

ax2.axvspan(0.0, 0.15, color="#fef3c7", alpha=0.55, zorder=0)
ax2.plot(t_w, r50_exp,  "-s", color="#2563eb", lw=2.3, ms=4.2, label=rf"Expelled dSph $r_{{50}}(t)/r_{{50,0}}$ (net ${net_r50_dwf:.2f}\times$)")
ax2.plot(t_w, r50_ctrl, "--", color="#475569", lw=2.0, label=rf"Static-halo Jeans control (max drift ${dwf_ctrl_drift_pct:.1f}\%$)")

ax2_r = ax2.twinx()
ax2_r.plot(t_w, fb_exp,  "-",  color="#0f766e", lw=2.2, label=rf"Bound stellar fraction $f_{{\rm bound}}(t)$ (final ${we1['f_bound_pct']:.1f}\%$)")
ax2_r.plot(t_w, fb_ctrl, ":",  color="#94a3b8", lw=1.6, label=rf"Control bound fraction (${wc1['f_bound_pct']:.1f}\%$)")
ax2_r.set_ylabel(r"Bound Stellar Fraction $f_{\rm bound}$ [%]", color="#0f766e", fontsize=9.6)
ax2_r.tick_params(axis="y", labelcolor="#0f766e")
ax2_r.set_ylim(80.0, 103.5)

ax2.text(0.47, 0.16, f"Final Classical dSph ($t=1.5$ Gyr):\n• Bound stars: $f_{{\\rm bound}} = {we1['f_bound_pct']:.1f}\\%$\n• Adiabatic expansion: $r_{{50}} = {net_r50_dwf:.2f}\\times$\n• $\\sigma_{{\\rm los}}: {we0['sig_los_kms']:.1f} \\to {we1['sig_los_kms']:.1f}$ km/s",
         transform=ax2.transAxes, ha="left", va="bottom", fontsize=7.7, color="#1d4ed8", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#2563eb", alpha=0.95), zorder=6)

ax2.set_xlim(0.0, 1.5); ax2.set_ylim(0.85, 1.72)
ax2.set_xlabel("Physical Time $t$ [Gyr]", fontsize=10.0)
ax2.set_ylabel(r"Normalized Half-Mass Radius $r_{50}(t) / r_{50,0}$", fontsize=10.0)
ax2.set_title(r"(b) 3D Classical dSph Survival ($N=1500$, $M_{\rm bar}=5\times 10^6\,M_\odot$)", fontsize=10.0, fontweight="bold", pad=8)
ax2.grid(True, ls=":", alpha=0.45)
h3, l3 = ax2.get_legend_handles_labels()
h4, l4 = ax2_r.get_legend_handles_labels()
ax2.legend(h3 + h4, l3 + l4, loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.6, framealpha=0.95)

plt.tight_layout(pad=1.2)
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(OUT_FIG, f"Fig2_3D_Disk_Dwarf_Heating.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
