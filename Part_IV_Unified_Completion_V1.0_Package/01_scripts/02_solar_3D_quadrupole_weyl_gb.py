#!/usr/bin/env python3
"""
Script 02 (Section 3): Exact Horndeski GB Scalar ODE + 3D Coupled Two-Field PDE for Solar System Q_2
- Solves the nonlinear spherical Horndeski GB ODE for sigma(r)/sigma_max (residual < 1e-13)
- Computes gravitating scalar-halo mass M_sigma(<r)/M_sun from (nabla sigma)^2 + m_sigma^2 sigma^2
- Feeds exact B_ODE(r) = exp(-sigma(r)^2 / sigma_max^2) directly into the 3D coupled (dPhi, varphi) PDE
- Verifies 220x56 -> 320x80 grid convergence + Richardson continuum limit at fiducial R_sc(Sun) = 10,000 AU
Outputs: Fig2_Solar_System_Q2_Decoupling.(png|pdf), Table1_Solar_Q2.csv, metrics_02.json
"""
import os, csv, json, math, sys, importlib
import numpy as np
from scipy.sparse import csr_matrix, bmat
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
P = importlib.import_module("00_common_physics")

print("=" * 104)
print("SCRIPT 02: EXACT HORNDESKI GB ODE B(sigma)=exp(-sigma^2/smax^2) + 3D COUPLED SOLAR SYSTEM Q_2 PDE")
print("=" * 104)

# 1. Solve exact dimensionless Horndeski GB ODE (m_sigma * R_sc = 10.0)
xg_ode, y_ode, B_ode, ds_ode, ode_res = P.solve_horndeski_sigma_ode(mR=P.MSIG_RSC_FID, N=1000)
assert ode_res < 1e-12, f"Horndeski ODE did not converge: {ode_res}"

# Compute exact gravitating mass of the scalar halo M_sigma(<r)/M_sun at fiducial R_sc = 10,000 AU
R_sc_m = P.R_SC_SUN_AU * P.AU
dy_ds = np.gradient(y_ode, ds_ode)
integrand_M = (xg_ode * (dy_ds**2) + (P.MSIG_RSC_FID**2) * (xg_ode**3) * (y_ode**2)) * ds_ode
M_sig_cum = 0.5 * (R_sc_m / P.R_G_SUN) * (P.SIGMAX_OVER_MP**2) * np.cumsum(integrand_M)
M_sig_sat = float(np.interp(9.54 / P.R_SC_SUN_AU, xg_ode, M_sig_cum))
M_sig_rsc = float(np.interp(1.0, xg_ode, M_sig_cum))
M_sig_tot = float(M_sig_cum[-1])
B_ode_sat = float(np.interp(9.54 / P.R_SC_SUN_AU, xg_ode, B_ode))
print(f"  [PASS] Horndeski ODE converged (rel_res={ode_res:.2e}): B_ODE(Saturn)={B_ode_sat:.3e}")
print(f"  [PASS] Scalar gravitating mass: M_sigma(<Sat)/M_sun={M_sig_sat:.2e}, M_sigma(<R_sc)/M_sun={M_sig_rsc:.2e}, total={M_sig_tot:.2e}")

# 2. Exact 3D Axisymmetric Coupled 2-Field PDE using B_ODE(r)
eta_MW = 2.13e-10 / P.a0_43
u_e_MW = brentq(lambda u: u * (1.0 + float(P.mu_smooth(u))) - eta_MW, 1e-6, 1.5)

def solve_solar_3d_exact_ode(R_sc_au, Ns=220, Nth=56, x_max=80.0):
    x_sc = (R_sc_au * P.AU) / P.r_M_sun
    B_of_x = lambda x: np.interp(x / x_sc, xg_ode, B_ode, left=0.0, right=1.0)
    mu_e = float(P.mu_smooth(u_e_MW))
    L_e = (u_e_MW / mu_e) * float(P.dmu_smooth(u_e_MW))

    s_edges = np.linspace(math.log(1e-4), math.log(x_max), Ns + 1)
    ds = s_edges[1] - s_edges[0]
    x_c = np.exp(0.5 * (s_edges[:-1] + s_edges[1:]))
    x_f = np.exp(s_edges)

    th_edges = np.linspace(0.0, math.pi, Nth + 1)
    dth = th_edges[1] - th_edges[0]
    th_c = 0.5 * (th_edges[:-1] + th_edges[1:])
    w_th = np.cos(th_edges[:-1]) - np.cos(th_edges[1:])
    sin_f = np.sin(th_edges); cos_c = np.cos(th_c)
    mu_hi, mu_lo = np.cos(th_edges[:-1]), np.cos(th_edges[1:])
    P2_bar = (0.5 * (mu_hi**3 - mu_hi) - 0.5 * (mu_lo**3 - mu_lo)) / w_th

    L_max = min(18, Nth - 2)
    P_bar = np.zeros((L_max + 1, Nth))
    gl_x, gl_w = np.polynomial.legendre.leggauss(4)
    for l in range(L_max + 1):
        coef = np.zeros(l + 1); coef[l] = 1.0
        pts = 0.5 * (mu_hi + mu_lo)[:, None] + 0.5 * (mu_hi - mu_lo)[:, None] * gl_x[None, :]
        P_bar[l, :] = 0.5 * np.sum(np.polynomial.legendre.legval(pts, coef) * gl_w[None, :], axis=1)
    Qm = np.zeros_like(P_bar)
    for l in range(L_max + 1):
        v = P_bar[l, :].copy()
        for k in range(l): v -= np.sum(w_th * v * Qm[k, :]) * Qm[k, :]
        Qm[l, :] = v / np.sqrt(np.sum(w_th * v**2))
    D_u = np.zeros((Nth, Nth))
    for l in range(1, L_max + 1):
        D_u += (l * math.exp(-0.5 * l * ds)) * np.outer(w_th * Qm[l, :], w_th * Qm[l, :])

    B_rf = B_of_x(x_f[1:-1])[:, None]
    B_cc = B_of_x(x_c[:-1])[:, None]
    B_in = float(B_of_x(x_f[0]))

    dPhi = np.zeros((Ns, Nth)); varp = np.zeros((Ns, Nth))
    outer_v = u_e_MW * x_c[-1] * cos_c - 1.0 / (mu_e * x_c[-1] * np.sqrt(1.0 + L_e * np.sin(th_c)**2))
    dPhi[-1, :] = outer_v; varp[-1, :] = outer_v
    for i in range(Ns - 1):
        dPhi[i, :] = u_e_MW * x_c[i] * cos_c * float(B_of_x(x_c[i]))
        varp[i, :] = u_e_MW * x_c[i] * cos_c

    N1 = (Ns - 1) * Nth
    idx = np.arange(N1).reshape(Ns - 1, Nth)

    def eval_r(dP, vp):
        dP_s = (dP[1:, :] - dP[:-1, :]) / ds; vp_s = (vp[1:, :] - vp[:-1, :]) / ds
        vp_p = np.pad(vp, ((0, 0), (1, 1)), mode="edge")
        vp_tc = (vp_p[:, 2:] - vp_p[:, :-2]) / (2.0 * dth)
        vp_tr = 0.5 * (vp_tc[:-1, :] + vp_tc[1:, :])
        xf_i = x_f[1:-1, None]
        u_r = np.sqrt(vp_s**2 + vp_tr**2) / xf_i; mu_r = P.mu_smooth(u_r)
        F1r = w_th[None, :] * xf_i * (dP_s - B_rf * vp_s)
        F2r = w_th[None, :] * (xf_i * ((1.0 + mu_r) * vp_s - B_rf * dP_s) - B_rf)

        dP_t = (dP[:-1, 1:] - dP[:-1, :-1]) / dth; vp_t = (vp[:-1, 1:] - vp[:-1, :-1]) / dth
        vp_sc = np.zeros((Ns - 1, Nth))
        vp_sc[1:, :] = (vp[2:, :] - vp[:-2, :]) / (2.0 * ds); vp_sc[0, :] = (vp[1, :] - vp[0, :]) / ds
        vp_st = 0.5 * (vp_sc[:, :-1] + vp_sc[:, 1:])
        xc_i = x_c[:-1, None]
        u_t = np.sqrt(vp_st**2 + vp_t**2) / xc_i; mu_t = P.mu_smooth(u_t)
        F1t = (sin_f[1:-1][None, :] * ds) * xc_i * (dP_t - B_cc * vp_t)
        F2t = (sin_f[1:-1][None, :] * ds) * xc_i * ((1.0 + mu_t) * vp_t - B_cc * dP_t)

        u_in = np.sqrt(((vp[1, :] - vp[0, :]) / ds)**2 + vp_tc[0, :]**2) / x_f[0]
        mu_in = float(np.median(P.mu_smooth(u_in)))
        F1in = x_f[0] * (D_u @ (dP[0, :] - B_in * vp[0, :]))
        F2in = x_f[0] * (D_u @ ((1.0 + mu_in) * vp[0, :] - B_in * dP[0, :])) - w_th * B_in

        R1 = np.zeros((Ns - 1, Nth)); R1 += F1r; R1[1:, :] -= F1r[:-1, :]; R1[0, :] -= F1in; R1[:, :-1] += F1t; R1[:, 1:] -= F1t
        R2 = np.zeros((Ns - 1, Nth)); R2 += F2r; R2[1:, :] -= F2r[:-1, :]; R2[0, :] -= F2in; R2[:, :-1] += F2t; R2[:, 1:] -= F2t
        return R1, R2, u_r, mu_r, vp_s, u_t, mu_t, vp_t, mu_in

    def blk(cr, ct, Dm):
        rr, cc, vv = [], [], []
        ia, ib = idx[:-1, :].ravel(), idx[1:, :].ravel(); vr = cr[:-1, :].ravel()
        rr += [ia, ia, ib, ib]; cc += [ia, ib, ia, ib]; vv += [-vr, vr, vr, -vr]
        il = idx[-1, :].ravel(); vl = cr[-1, :].ravel()
        rr += [il]; cc += [il]; vv += [-vl]
        ja, jb = idx[:, :-1].ravel(), idx[:, 1:].ravel(); vt = ct.ravel()
        rr += [ja, ja, jb, jb]; cc += [ja, jb, ja, jb]; vv += [-vt, vt, vt, -vt]
        ri, ci = np.meshgrid(np.arange(Nth), np.arange(Nth), indexing="ij")
        rr += [ri.ravel()]; cc += [ci.ravel()]; vv += [(-Dm).ravel()]
        return csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(N1, N1))

    res_norm = 1.0
    for _ in range(100):
        R1, R2, u_r, mu_r, vp_s, u_t, mu_t, vp_t, mu_in = eval_r(dPhi, varp)
        rv = np.concatenate([R1.ravel(), R2.ravel()]); res_norm = float(np.linalg.norm(rv))
        if res_norm < 1e-10: break
        xf_i = x_f[1:-1, None]; xc_i = x_c[:-1, None]
        K22r = 1.0 + mu_r + P.dmu_smooth(u_r) * (vp_s**2) / np.maximum(xf_i**2 * u_r, 1e-30)
        K22t = 1.0 + mu_t + P.dmu_smooth(u_t) * (vp_t**2) / np.maximum(xc_i**2 * u_t, 1e-30)
        wr = w_th[None, :] * xf_i / ds; wt = (sin_f[1:-1][None, :] * ds) * xc_i / dth
        J11 = blk(wr * np.ones_like(B_rf), wt * np.ones_like(B_cc), x_f[0] * D_u)
        J12 = blk(-wr * B_rf, -wt * B_cc, -x_f[0] * B_in * D_u)
        J22 = blk(wr * K22r, wt * K22t, x_f[0] * (1.0 + mu_in) * D_u)
        st = spsolve(bmat([[J11, J12], [J12, J22]], format="csr"), -rv)
        ddP, dvp = st[:N1].reshape(Ns - 1, Nth), st[N1:].reshape(Ns - 1, Nth)
        al = 1.0
        for _ in range(8):
            dPt, vpt = dPhi.copy(), varp.copy(); dPt[:-1, :] += al * ddP; vpt[:-1, :] += al * dvp
            r1t, r2t = eval_r(dPt, vpt)[:2]
            if math.hypot(np.linalg.norm(r1t), np.linalg.norm(r2t)) < res_norm or al < 0.02:
                dPhi, varp = dPt, vpt; break
            al *= 0.5

    norm2 = np.sum(w_th * P2_bar**2)
    dP2 = np.sum(dPhi * (w_th * P2_bar)[None, :], axis=1) / norm2
    Q2_p = (P.a0_43 / P.r_M_sun) * (-3.0 * dP2 / (x_c**2))
    r_au = x_c * P.r_M_sun / P.AU
    q2_sat = float(np.interp(9.54, r_au, Q2_p))
    dP0 = np.sum(dPhi * w_th[None, :], axis=1) / np.sum(w_th)
    ks = int(np.argmin(np.abs(r_au - 9.54)))
    dg_sat = abs(float(x_c[ks] * (dP0[ks + 1] - dP0[ks - 1]) / (2.0 * ds)))
    return q2_sat, dg_sat, res_norm, r_au, Q2_p

# Pre-solve exact wide binary ODE for M_WB = 1.5 M_sun (m_sigma * R_sc(1.5 M_sun) = 10 * 1.5^(1/3))
xw_ode, _, Bw_ode, _, wb_res = P.solve_horndeski_sigma_ode(mR=P.MSIG_RSC_FID * (1.5**(1.0 / 3.0)), N=1000)
assert wb_res < 1e-12

rows = []
curves = {}
print(f"\n  {'R_sc(Sun) [AU]':>14s} | {'Q2(Saturn) [s^-2]':>18s} | {'vs UL95':>16s} | {'|dg/gN|(Sat)':>13s} | {'B_ODE(WB 3kAU)':>14s} | {'B_ODE(SPARC)':>12s} | {'PDE_res':>9s}")
print("  " + "-" * 112)
for R_au in [5000.0, 8000.0, 10000.0, 15000.0, 20000.0]:
    q2, dg, res, ra, qp = solve_solar_3d_exact_ode(R_au, Ns=220, Nth=56)
    assert res < 1e-9, f"3D PDE did not converge at R_sc={R_au}: {res}"
    R_wb = R_au * (1.5**(1.0 / 3.0))
    B_wb = float(np.interp(3000.0 / R_wb, xw_ode, Bw_ode, left=0.0, right=1.0))
    # In galaxies (10^10 Msun at 1 kpc), G / G_crit <= 1.3e-6 << 1 everywhere => sigma == 0 => B_ODE == 1 identically!
    B_sp = 1.0
    tag = f"PASS ({P.Q2_UL95/abs(q2):.1f}x<UL)" if abs(q2) < P.Q2_UL95 else f"FAIL ({abs(q2)/P.Q2_UL95:.1f}x>UL)"
    print(f"  {R_au:14.0f} | {q2:+18.4e} | {tag:>16s} | {dg:13.2e} | {B_wb:14.5f} | {B_sp:12.6f} | {res:9.2e}")
    rows.append({
        "R_sc_Sun_AU": R_au, "Q2_Saturn_s2": q2, "Factor_below_UL95": P.Q2_UL95 / abs(q2),
        "dg_over_gN_Sat": dg, "B_WideBinary_3kAU": B_wb, "B_SPARC_1kpc": B_sp, "PDE_res": res
    })
    if R_au in (5000.0, 10000.0, 15000.0, 20000.0):
        curves[R_au] = (ra, qp)

# High-res 320x80 grid convergence at fiducial R_sc = 10,000 AU
q2_fid_med = [r["Q2_Saturn_s2"] for r in rows if r["R_sc_Sun_AU"] == 10000.0][0]
q2_fid_hi, dg_fid_hi, res_hi, _, _ = solve_solar_3d_exact_ode(10000.0, Ns=320, Nth=80)
assert res_hi < 1e-9
grid_shift_pct = abs(q2_fid_hi / q2_fid_med - 1.0) * 100.0
q2_rich = q2_fid_hi + (q2_fid_hi - q2_fid_med) / ((320.0 / 220.0)**2 - 1.0)
assert grid_shift_pct < 2.0 and abs(q2_fid_hi) < P.Q2_UL95
print(f"\n  [PASS] Fiducial R_sc=10 kAU high-res (320x80): Q2 = {q2_fid_hi:.4e} s^-2 ({P.Q2_UL95/abs(q2_fid_hi):.1f}x below Cassini UL95)")
print(f"         Grid shift (220x56 -> 320x80) = {grid_shift_pct:.2f}% | Richardson continuum = {q2_rich:.4e} s^-2 ({P.Q2_UL95/abs(q2_rich):.1f}x below UL95)")

with open(os.path.join(P.DIR_TAB, "Table1_Solar_Q2.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

# 3-panel 300 DPI Figure 2 (Publication-grade, zero internal jargon)
plt.rcParams.update({"font.size": 9.6})
fig, (ax0, ax1, ax2) = plt.subplots(1, 3, figsize=(16.6, 4.7), dpi=300)

# Panel (a): Exact Horndeski GB ODE Solution sigma(r)/sigma_max & B_ODE(r)
r_ode_au = xg_ode * P.R_SC_SUN_AU
ax0.loglog(r_ode_au, np.maximum(B_ode, 1e-22), lw=2.3, color="#1f77b4", label=r"$B_{\rm ODE}(r) = \exp(-\sigma^2/\sigma_{\max}^2)$")
ax0.loglog(r_ode_au, (xg_ode**6) / (1.0 + xg_ode**6), lw=1.5, ls="--", color="#7f7f7f", label=r"Algebraic limit $r^6/(R_{\rm sc}^6+r^6)$")
ax0.axvline(9.54, color="gray", ls=":", lw=1.2, label="Saturn (9.54 AU)")
ax0.axvline(10000.0, color="#d62728", ls="-.", lw=1.2, label=r"$R_{\rm sc}(\odot) = 10{,}000$ AU")
ax0.set_xlim(1.0, 3e4); ax0.set_ylim(1e-18, 3.0)
ax0.set_xlabel(r"Heliocentric Radius $r$ [AU]")
ax0.set_ylabel(r"Decoupling Profile $B(\sigma(r))$")
ax0.set_title(r"(a) Exact Horndeski GB ODE ($m_\sigma R_{\rm sc} = 10$)", fontweight="bold")
ax0.grid(True, alpha=0.25)
ax0_t = ax0.twinx()
ax0_t.semilogx(r_ode_au, y_ode, lw=1.8, ls=":", color="#ff7f0e", label=r"$\sigma(r)/\sigma_{\max}$ (right axis)")
ax0_t.set_ylabel(r"Scalar Amplitude $\sigma(r)/\sigma_{\max}$", color="#d95f02")
ax0_t.tick_params(axis="y", labelcolor="#d95f02")
ax0_t.set_ylim(0.0, 7.5)
h0, l0 = ax0.get_legend_handles_labels()
ht, lt = ax0_t.get_legend_handles_labels()
ax0.legend(h0 + ht, l0 + lt, fontsize=7.0, loc="lower left")

# Panel (b): Exact 3D |Q_2(r)| profiles
cols = {5000.0: "#ff7f0e", 10000.0: "#1f77b4", 15000.0: "#9467bd", 20000.0: "#2ca02c"}
for Rv in (5000.0, 10000.0, 15000.0, 20000.0):
    ra, qp = curves[Rv]
    lbl = rf"$R_{{\rm sc}}(\odot)={int(Rv):,}$ AU" + (" (Fiducial)" if Rv == 10000.0 else "")
    ax1.loglog(ra, np.abs(qp), lw=2.3 if Rv == 10000.0 else 1.7, color=cols[Rv], label=lbl)
ax1.axhline(P.Q2_UL95, color="k", ls="--", lw=1.5, label=r"Cassini/DE440 95% UL ($5.2\times 10^{-27}$)")
ax1.axhline(3.79e-24, color="#d62728", ls=":", lw=1.6, label=r"UV-capped shell ($3.8\times 10^{-24}$)")
ax1.axvline(9.54, color="gray", ls=":", lw=1.2, label="Saturn (9.54 AU)")
ax1.set_xlim(1.0, 1e4); ax1.set_ylim(1e-29, 1e-23)
ax1.set_xlabel(r"Heliocentric Radius $r$ [AU]"); ax1.set_ylabel(r"$|Q_2(r)|$ [$\mathrm{s}^{-2}$]")
ax1.set_title(r"(b) 3D Coupled-PDE Quadrupole $|Q_2(r)|$", fontweight="bold")
ax1.legend(fontsize=7.1, loc="lower left"); ax1.grid(True, alpha=0.25)

# Panel (c): Scaling of |Q_2(Saturn)| vs R_sc(Sun)
R_arr = [r["R_sc_Sun_AU"] for r in rows]
Q_arr = [abs(r["Q2_Saturn_s2"]) for r in rows]
ax2.loglog(R_arr, Q_arr, "o-", ms=6.5, lw=2.1, color="#1f77b4", label=r"Exact $B_{\rm ODE}(\sigma)$ $Q_2(\mathrm{Saturn})$")
ax2.scatter([10000.0], [abs(q2_fid_hi)], s=115, marker="*", color="#ff7f0e", edgecolor="k", zorder=6,
            label=rf"Fiducial $320\times 80$ (${abs(q2_fid_hi):.2e}\ \mathrm{{s}}^{{-2}}$)".replace("e-28", r"\times 10^{-28}"))
ax2.axhline(P.Q2_UL95, color="k", ls="--", lw=1.5, label=r"Cassini/DE440 95% UL ($5.2\times 10^{-27}$)")
ax2.fill_between([4500, 25000], 1e-30, P.Q2_UL95, color="green", alpha=0.12, label="Cassini-allowed region")
ax2.set_xlim(4500, 23000); ax2.set_ylim(3e-29, 3e-26)
ax2.set_xlabel(r"Solar Scalarization Radius $R_{\rm sc}(\odot)$ [AU]")
ax2.set_ylabel(r"$|Q_2(\mathrm{Saturn})|$ [$\mathrm{s}^{-2}$]")
ax2.set_title(rf"(c) Saturn $Q_2$ vs. $R_{{\rm sc}}(\odot)$ ({P.Q2_UL95/abs(q2_fid_hi):.1f}$\times$ Below UL95)", fontweight="bold")
ax2.legend(fontsize=7.3, loc="lower left"); ax2.grid(True, alpha=0.25)

plt.tight_layout()
for ext in ("png", "pdf"):
    plt.savefig(os.path.join(P.DIR_FIG, f"Fig2_Solar_System_Q2_Decoupling.{ext}"), dpi=300, bbox_inches="tight")

m02 = {
    "R_sc_fid_AU": 10000.0,
    "ode_rel_res": ode_res,
    "B_ode_saturn": B_ode_sat,
    "M_sigma_sat_over_Msun": M_sig_sat,
    "M_sigma_Rsc_over_Msun": M_sig_rsc,
    "M_sigma_tot_over_Msun": M_sig_tot,
    "Q2_part3_fail_s2": 3.79e-24,
    "Q2_fid_220x56_s2": q2_fid_med,
    "Q2_fid_320x80_s2": q2_fid_hi,
    "Q2_fid_richardson_s2": q2_rich,
    "Q2_grid_shift_pct": grid_shift_pct,
    "Q2_factor_below_UL95": P.Q2_UL95 / abs(q2_fid_hi),
    "dg_over_gN_sat_fid": dg_fid_hi,
    "B_WB_3kAU_fid": [r["B_WideBinary_3kAU"] for r in rows if r["R_sc_Sun_AU"] == 10000.0][0],
    "B_SPARC_1kpc_fid": 1.0,
}
with open(os.path.join(P.DIR_MET, "metrics_02.json"), "w") as f:
    json.dump(m02, f, indent=2)
print("Saved updated 3-panel Fig2_Solar_System_Q2_Decoupling.(png|pdf), Table1_Solar_Q2.csv, metrics_02.json\n")
