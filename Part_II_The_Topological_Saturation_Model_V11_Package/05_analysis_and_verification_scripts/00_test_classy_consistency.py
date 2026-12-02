import os, sys, glob, math
import numpy as np

# Prefer the locally compiled patched CLASS v3.4.0 inside cobaya_packages
lib_dirs = sorted(glob.glob("./cobaya_packages/code/classy/build/lib.*"))
if lib_dirs:
    sys.path.insert(0, lib_dirs[-1])

print("========================================================================")
print(" Pre-Flight Check: CLASS v3.4.0 DBI Patch + Cobaya V11 Consistency")
print("========================================================================")

import cobaya, getdist, classy
print(f"  cobaya  version : {cobaya.__version__}")
print(f"  getdist version : {getdist.__version__}")
print(f"  classy  path    : {classy.__file__}")

R_PART = (16.0 / 3.0) * (1.0 + 1.0 / (16.0 * math.pi**2))
wb = 0.02237
w_ph = R_PART * wb

base = {
    "output": "tCl,pCl,lCl,mPk",
    "lensing": "yes",
    "l_max_scalars": 2500,
    "omega_b": wb,
    "H0": 67.36,
    "A_s": 2.100e-9,
    "n_s": 0.9649,
    "tau_reio": 0.0544,
    "N_ncdm": 1,
    "m_ncdm": 0.06,
    "N_ur": 2.0308,
}

# Route 1: Cobaya k=5 algebraic hyperplane lock
c1 = classy.Class()
c1.set({**base, "omega_cdm": w_ph})
c1.compute()
cl1 = c1.lensed_cl(2500)
s8_1, rs_1 = c1.sigma8(), c1.rs_drag()
c1.struct_cleanup(); c1.empty()

# Route 2: Exact finite-M DBI fluid patch in saturated limit (M = 1e-3 meV, stub CDM = 1e-10)
c2 = classy.Class()
c2.set({**base, "omega_cdm": w_ph, "log10_M_meV": -3.0})
c2.compute()
cl2 = c2.lensed_cl(2500)
s8_2, rs_2 = c2.sigma8(), c2.rs_drag()
c2.struct_cleanup(); c2.empty()

rel_diff_tt = np.max(np.abs(cl1["tt"][50:2501] - cl2["tt"][50:2501]) / np.maximum(cl1["tt"][50:2501], 1e-30))
print(f"\n[Route 1: k=5 lock R_4/3^o * omega_b = {w_ph:.6f}]: sigma8={s8_1:.6f} | rs_drag={rs_1:.6f} Mpc")
print(f"[Route 2: DBI fluid log10_M_meV=-3.0           ]: sigma8={s8_2:.6f} | rs_drag={rs_2:.6f} Mpc")
print(f"  Max rel TT diff (l=50..2500): {rel_diff_tt:.2e} | |dsigma8|={abs(s8_1-s8_2):.2e} | |drs_d|={abs(rs_1-rs_2):.2e} Mpc")

yaml_path = "ltsm_planck_desi_sn_v11_cmd.yaml"
if not os.path.exists(yaml_path):
    yaml_path = os.path.join("03_cobaya_configs", yaml_path)
print(f"\n[Testing single Cobaya likelihood call on {yaml_path}...]")
from cobaya.model import get_model
from cobaya.yaml import yaml_load_file
info = yaml_load_file(yaml_path)
model = get_model(info)
test_pt = model.prior.reference(max_tries=100, warn_if_no_ref=False)
if isinstance(test_pt, np.ndarray):
    test_pt = dict(zip(model.parameterization.sampled_params(), test_pt))
loglikes, _ = model.loglikes(test_pt, return_derived=True)
print(f"  SUCCESS! Active likelihoods: {list(model.likelihood.keys())}")
for lk_name, ll in zip(model.likelihood.keys(), loglikes):
    print(f"    {lk_name:44s}: chi2 = {-2.0*float(ll):.2f}")
print(f"  Total chi2 at reference point = {-2.0*float(np.sum(loglikes)):.2f}")
print("========================================================================")
