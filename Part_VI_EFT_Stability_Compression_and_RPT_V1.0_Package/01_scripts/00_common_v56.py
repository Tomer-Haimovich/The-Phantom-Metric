#!/usr/bin/env python3
"""
Standalone Unified Physics & Locked-Anchor Module for Lambda-TSM Part VI.
Self-contained: imports local 00_common_physics.py with ZERO external directory dependencies.
"""
import os, sys, math, importlib
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
P4 = importlib.import_module("00_common_physics")

# Exact SI / CODATA / IAU constants
G      = 6.67430e-11
c      = 299792458.0
hbar   = 1.054571817e-34
eV     = 1.602176634e-19
Msun   = 1.98847e30
kpc    = 3.085677581491367e19
Mpc    = 3.085677581491367e22
Gyr    = 365.25 * 86400.0 * 1e9

# Locked Cosmological Baseline (exact Sigma m_nu = 0.06 eV -> Om_m0 = 0.31533, rho_DBI,0 = 9.7201 meV^4)
H0_kms     = 67.36
h          = H0_kms / 100.0
H0_si      = (H0_kms * 1e3) / Mpc
omega_b    = 0.02237
R43_circ   = (16.0 / 3.0) * (1.0 + 1.0 / (16.0 * math.pi**2))  # 5.36710706...
R_bare     = 16.0 / 3.0                                         # 5.33333333...
omega_dbi  = R43_circ * omega_b                                 # 0.12006219...
omega_nu   = 0.06 / 93.14                                       # 0.00064419...
Om_b0      = omega_b / (h**2)
Om_dbi0    = omega_dbi / (h**2)
Om_nu0     = omega_nu / (h**2)
Om_m0      = Om_b0 + Om_dbi0 + Om_nu0                           # 0.31533...
Om_L0      = 1.0 - Om_m0
f_b_cosm   = Om_b0 / (Om_b0 + Om_dbi0)
rho_crit0  = 3.0 * (H0_si**2) / (8.0 * math.pi * G)
a0_0       = (c * H0_si) / R43_circ

hbar_c_eVm    = (hbar * c) / eV
rho_dbi0_kgm3 = Om_dbi0 * rho_crit0
rho_dbi0_meV4 = (rho_dbi0_kgm3 * (c**2) / eV) * (hbar_c_eVm**3) * 1e12  # 9.7201 meV^4 (exact!)
rho_b0_meV4   = rho_dbi0_meV4 / R43_circ
KGM3_TO_MEV4  = rho_dbi0_meV4 / rho_dbi0_kgm3

# Locked Unified Closure Parameters
PHI_C        = 4.5e-6
MCHI_OVER_MP = math.sqrt(PHI_C)
G_MAX_UNI    = 2.0 * PHI_C
V_EXP_KMS    = math.sqrt(G_MAX_UNI) * (c / 1e3)
ALPHA_B      = 5.0
U0_PONDER    = 0.15
M_DBI_ANCHOR = 0.250
M_DBI_UPPER  = 0.300

def Ez_of_z(z):
    z = np.asarray(z, dtype=float)
    return np.sqrt(Om_m0 * (1.0 + z)**3 + Om_L0)

def a0_of_z(z):
    return a0_0 * Ez_of_z(z)

def rho_crit_of_z(z):
    return rho_crit0 * (Ez_of_z(z)**2)
