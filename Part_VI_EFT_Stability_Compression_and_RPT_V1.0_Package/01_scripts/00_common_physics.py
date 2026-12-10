#!/usr/bin/env python3
"""
Shared Single-Source-of-Truth Physics Module for Lambda-TSM Part IV Package.
All scripts 01..06 import constants, cosmology, capless mu_M(u), ponderomotive g(u),
and the nonlinear 3D spherical Symmetron PDE solver from here — zero drift across files.
"""
import os, sys, glob, math, hashlib
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq

# Directory anchors
PKG_ROOT = os.path.expanduser("~/ltsm_part4_package")
DIR_TAB  = os.path.join(PKG_ROOT, "02_tables_csv")
DIR_FIG  = os.path.join(PKG_ROOT, "03_figures_300dpi")
DIR_MET  = os.path.join(PKG_ROOT, "04_metrics_json")
DIR_TEX  = os.path.join(PKG_ROOT, "05_manuscript_latex")
ROOT_P3  = os.path.expanduser("~/ltsm_part3_clusters")

# CODATA 2018 / IAU 2015 Fundamental Constants (SI)
G          = 6.67430e-11
c          = 299792458.0
c_kms      = 299792.458
hbar       = 1.054571817e-34
eV_J       = 1.602176634e-19
Msun       = 1.98847e30
AU         = 1.495978707e11
pc         = 3.085677581e16
kpc        = 1.0e3 * pc
Mpc        = 1.0e6 * pc
Gyr        = 3.15576e16
arcsec_rad = math.pi / (180.0 * 3600.0)

# Locked Part II V11 Joint Cosmology
h          = 0.6742
h_ratio    = 70.0 / (100.0 * h)
H0_si      = h * 100.0 * 1000.0 / Mpc
rho_crit0  = 3.0 * H0_si**2 / (8.0 * math.pi * G)
Om0        = 0.3138
Om_r0      = 9.15e-5
Ol0        = 1.0 - Om0 - Om_r0
omega_b    = 0.02230
R43        = (16.0 / 3.0) * (1.0 + 1.0 / (16.0 * math.pi**2))  # 5.36710706
R_bare     = 16.0 / 3.0                                         # 5.33333333
omega_dbi  = R43 * omega_b                                      # 0.11968649
omega_bare = R_bare * omega_b                                   # 0.11893333
Om_b0      = omega_b / (h**2)
Om_dbi0    = omega_dbi / (h**2)
f_b_cosm   = 1.0 / (1.0 + R43)
a0_43      = c * H0_si / R43                                    # 1.2204e-10 m/s^2
a0_bare    = c * H0_si / R_bare                                 # 1.2281e-10 m/s^2
r_M_sun    = math.sqrt(G * Msun / a0_43)

# Exact natural-unit conversions
Mp_kg       = math.sqrt(hbar * c / (8.0 * math.pi * G))
Mp_eV       = Mp_kg * (c**2) / eV_J
hbar_c_eVm  = hbar * c / eV_J
Mp_a0_sq    = ((Mp_eV * (a0_43 / c**2) * hbar_c_eVm) * 1e6)**2  # 0.42583 meV^4
rho_dbi_meV4 = (Om_dbi0 * rho_crit0 * (c**2) / eV_J) * (hbar_c_eVm**3) * 1e12  # 9.689695 meV^4

# Unified Part IV Action Parameters (Fiducial Set — Exact Covariant Mapping)
KB_GOLD       = 1.0e-9                                          # Aether Maxwell coupling (c1 = K_B, c3 = -K_B)
C2_BARE       = 5.0e-9                                          # Explicit bare Einstein-Aether expansion stiffness
ALPHA_PSI     = 20.0                                            # Scale-free tracker stiffness
MU0_OVER_MP   = 1.0e-6                                          # Subdominant tracker scale (dc2_psi = 4.44e-11 << C2_BARE)
EPS_IR_TRACK  = 1.0e-2                                          # Analytic IR regulator: Theta = sqrt((theta/3)^2 + (eps_IR*H0)^2)
C2_GOLD       = C2_BARE                                         # Dominant c_2 in both Minkowski & FLRW
M_DBI_MEV     = 0.300                                           # Cosmic-shear safe DBI tension scale
G_MAX_PONDER  = 1.0e-5                                          # Ponderomotive plateau
U0_PONDER     = 0.15                                            # Ponderomotive knee
MCHI_OVER_MP  = 2.0e-3                                          # 3D Symmetron gradient barrier
DC_SYMMETRON  = 10.0                                            # psi-coupled FLRW threshold
ALPHA_B_FID   = 5.0                                             # Fiducial cluster decoupling
R_SC_SUN_AU   = 10000.0                                         # Horndeski GB scalarization radius for 1 Msun
ETA_GB_FID    = 0.25                                            # 4*f_max / (M_P^2 * R_sc^2) < 1 (perturbative)
MSIG_RSC_FID  = 10.0                                            # m_sigma * R_sc (Compton wavelength = 1,000 AU)
R_G_SUN       = G * Msun / (c**2)
G_CRIT_GB     = 48.0 * (R_G_SUN**2) / ((R_SC_SUN_AU * AU)**6)
WEYL_CRIT     = math.sqrt(G_CRIT_GB)
SIGMAX_OVER_MP = math.sqrt(24.0 * ETA_GB_FID / (MSIG_RSC_FID**2)) * (R_G_SUN / (R_SC_SUN_AU * AU))
M_SIGMA_EV    = (MSIG_RSC_FID / (R_SC_SUN_AU * AU)) * hbar * c / eV_J

# Smooth Capless Monotonic MOND Function mu_M(u) = u * exp(1.039 u + 5.774 u^4)
C1_MU, C4_MU  = 1.039, 5.774

# Park et al. (2026) PRD 114, 024066 Cassini/DE440 Quadrupole Bound
Q2_OBS, Q2_SIG, Q2_UL95 = 1.6e-27, 1.8e-27, 5.2e-27

def load_patched_classy():
    suite_dir = os.path.expanduser("~/class_phantom/LambdaTSM_Cobaya_Suite_v1")
    lib_dirs = sorted(glob.glob(os.path.join(suite_dir, "cobaya_packages/code/classy/build/lib.*")))
    assert len(lib_dirs) > 0, f"Patched classy build not found under {suite_dir}"
    if lib_dirs[-1] not in sys.path:
        sys.path.insert(0, lib_dirs[-1])
    import classy
    return classy

def sha256_short(path):
    hsh = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            hsh.update(chunk)
    return hsh.hexdigest()[:12]

def E2_of_a(a):
    return Om_r0 / (a**4) + Om0 / (a**3) + Ol0

def Ez_of_z(z):
    return math.sqrt(Om_r0 * (1.0 + z)**4 + Om0 * (1.0 + z)**3 + Ol0)

def a0_of_z(z, a0_base=a0_43):
    return a0_base * Ez_of_z(z)

def rho_crit_of_z(z):
    return rho_crit0 * (Om_r0 * (1.0 + z)**4 + Om0 * (1.0 + z)**3 + Ol0)

def mu_smooth(u):
    u_s = np.maximum(u, 1e-30)
    return u_s * np.exp(np.minimum(C1_MU * u_s + C4_MU * (u_s**4), 500.0))

def dmu_smooth(u):
    u_s = np.maximum(u, 1e-30)
    ex = np.exp(np.minimum(C1_MU * u_s + C4_MU * (u_s**4), 500.0))
    return ex * (1.0 + C1_MU * u_s + 4.0 * C4_MU * (u_s**4))

def g_ponder(u):
    return G_MAX_PONDER * (u**4) / (U0_PONDER**4 + u**4)

def dg_ponder_du(u):
    return 4.0 * G_MAX_PONDER * (U0_PONDER**4) * (u**3) / ((U0_PONDER**4 + u**4)**2)

def forward_gtot_over_a0(y_tot, B):
    """Exact spherical coupled PDE forward map: (g_{N,tot}/a0, B) -> (g_tot/a0, u)."""
    if B <= 1e-12 or y_tot <= 0.0:
        return y_tot, 0.0
    def f(u):
        return u * (1.0 - B**2 + float(mu_smooth(u))) - B * y_tot
    hi = max(5.0, B * y_tot / max(1.0 - B**2, 1e-3) + math.sqrt(B * y_tot) + 5.0)
    while f(hi) < 0.0:
        hi *= 1.5
    u_s = brentq(f, 0.0, hi, xtol=1e-12, rtol=1e-12)
    return y_tot + B * u_s, u_s

def inverse_ytot_from_gtot(gtot_a0, B):
    """Exact algebraic inverse of coupled spherical PDE: u(1 + mu_M(u)) = B*(g_tot/a0)."""
    if B <= 1e-12 or gtot_a0 <= 0.0:
        return gtot_a0, 0.0
    def f(u):
        return u * (1.0 + float(mu_smooth(u))) - B * gtot_a0
    hi = max(5.0, B * gtot_a0 + 5.0)
    while f(hi) < 0.0:
        hi *= 1.5
    u_s = brentq(f, 0.0, hi, xtol=1e-12, rtol=1e-12)
    return gtot_a0 - B * u_s, u_s

def solve_symmetron_pde_1d(r_m, rho_dbi_r, z, Mchi_rat=MCHI_OVER_MP, Dc=DC_SYMMETRON):
    """Exact conservative finite-volume Newton solver for 3D spherical Symmetron PDE."""
    rc_z = rho_crit_of_z(z)
    m_chi2 = (8.0 * math.pi * G / (c**2)) * (1.0 / (Mchi_rat**2)) * (Dc * rc_z)
    D_r = np.maximum(rho_dbi_r, 0.0) / rc_z
    N = len(r_m)
    dr = r_m[1] - r_m[0]
    rf = np.zeros(N + 1)
    rf[1:-1] = 0.5 * (r_m[:-1] + r_m[1:])
    rf[0] = max(r_m[0] - 0.5 * dr, 0.0)
    rf[-1] = r_m[-1] + 0.5 * dr
    dV = (4.0 * math.pi / 3.0) * (rf[1:]**3 - rf[:-1]**3)
    Af = 4.0 * math.pi * (rf**2)
    cp = Af[1:] / (dr * dV)
    cm = Af[:-1] / (dr * dV)
    cm[0] = 0.0

    chi = np.sqrt(np.maximum(D_r / Dc - 1.0, 0.0)) + 0.05
    chi[-1] = 0.0
    res_n = 1.0
    for _ in range(60):
        chip = np.empty_like(chi); chip[:-1] = chi[1:]; chip[-1] = 0.0
        chim = np.empty_like(chi); chim[1:] = chi[:-1]; chim[0] = chi[0]
        R = (cp + cm) * chi - cp * chip - cm * chim + m_chi2 * ((1.0 - D_r / Dc) * chi + chi**3)
        R[-1] = chi[-1]
        den = np.linalg.norm((cp + cm) * (np.abs(chi) + 1e-12)) + np.linalg.norm(m_chi2 * (D_r / Dc)) + 1e-80
        res_n = float(np.linalg.norm(R) / den)
        if res_n < 1e-12:
            break
        main = (cp + cm) + m_chi2 * ((1.0 - D_r / Dc) + 3.0 * chi**2)
        main[-1] = 1.0
        up = -cp[:-1].copy(); up[-1] = 0.0
        lo = -cm[1:].copy(); lo[-1] = 0.0
        dchi = spsolve(diags([lo, main, up], [-1, 0, 1], format="csc"), -R)
        al = 1.0
        cn = np.linalg.norm(R)
        for _ in range(10):
            ct = np.maximum(chi + al * dchi, 0.0); ct[-1] = 0.0
            cpt = np.empty_like(ct); cpt[:-1] = ct[1:]; cpt[-1] = 0.0
            cmt = np.empty_like(ct); cmt[1:] = ct[:-1]; cmt[0] = ct[0]
            Rt = (cp + cm) * ct - cp * cpt - cm * cmt + m_chi2 * ((1.0 - D_r / Dc) * ct + ct**3)
            Rt[-1] = ct[-1]
            if np.linalg.norm(Rt) < cn or al < 0.02:
                chi = ct
                break
            al *= 0.5
    return chi, D_r, res_n


def solve_horndeski_sigma_ode(mR=MSIG_RSC_FID, N=1000):
    """
    Exact conservative finite-volume Newton solver for the spherical Horndeski GB ODE:
      -(1/(m_sigma^2 r^2)) d/dr(r^2 dy/dr) + y * [1 - (R_sc/r)^6 * exp(-y^2)] = 0,
    where y(r) = sigma(r)/sigma_max and B_ODE(r) = exp(-y(r)^2).
    """
    s_grid = np.linspace(math.log(5e-5), math.log(4.0), N)
    ds = s_grid[1] - s_grid[0]
    xg = np.exp(s_grid)
    xf = np.exp(np.linspace(s_grid[0] - 0.5 * ds, s_grid[-1] + 0.5 * ds, N + 1))
    cp = xf[1:] / (mR**2 * ds**2)
    cm = xf[:-1] / (mR**2 * ds**2)
    cm[0] = 0.0
    x3 = xg**3
    x_m3 = xg**(-3)

    y = np.sqrt(np.maximum(6.0 * np.log(1.0 / xg), 0.0)) + 1e-3
    y[-1] = 0.0
    rel_res = 1.0
    for _ in range(60):
        yp = np.empty_like(y); yp[:-1] = y[1:]; yp[-1] = 0.0
        ym = np.empty_like(y); ym[1:] = y[:-1]; ym[0] = y[0]
        ex = np.exp(-y**2)
        R = (cp + cm) * y - cp * yp - cm * ym + x3 * y - x_m3 * y * ex
        R[0] += (xf[0] / (mR**2 * ds)) * (3.0 / max(y[0], 0.1))
        R[-1] = y[-1]
        den = np.linalg.norm((cp + cm) * (np.abs(y) + 1e-12) + x3 * np.abs(y) + x_m3 * np.abs(y) * ex) + 1e-30
        rel_res = float(np.linalg.norm(R) / den)
        if rel_res < 1e-13:
            break
        main = (cp + cm) + x3 - x_m3 * ex * (1.0 - 2.0 * y**2)
        main[0] -= (xf[0] / (mR**2 * ds)) * (3.0 / max(y[0], 0.1)**2)
        main[-1] = 1.0
        up = -cp[:-1].copy(); up[-1] = 0.0
        lo = -cm[1:].copy(); lo[-1] = 0.0
        dy = spsolve(diags([lo, main, up], [-1, 0, 1], format="csc"), -R)
        al = 1.0
        cn = np.linalg.norm(R)
        for _ in range(12):
            yt = np.maximum(y + al * dy, 0.0); yt[-1] = 0.0
            ypt = np.empty_like(yt); ypt[:-1] = yt[1:]; ypt[-1] = 0.0
            ymt = np.empty_like(yt); ymt[1:] = yt[:-1]; ymt[0] = yt[0]
            Rt = (cp + cm) * yt - cp * ypt - cm * ymt + x3 * yt - x_m3 * yt * np.exp(-yt**2)
            Rt[0] += (xf[0] / (mR**2 * ds)) * (3.0 / max(yt[0], 0.1))
            Rt[-1] = yt[-1]
            if np.linalg.norm(Rt) < cn or al < 1e-3:
                y = yt
                break
            al *= 0.5
    return xg, y, np.exp(-y**2), ds, rel_res
