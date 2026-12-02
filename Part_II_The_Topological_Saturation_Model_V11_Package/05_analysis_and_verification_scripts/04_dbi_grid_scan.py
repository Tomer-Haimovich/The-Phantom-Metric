import copy, math
import yaml
import numpy as np
from cobaya.model import get_model

base_yaml = "ltsm_dbi_M_planck_desi_sn_v11_cmd.yaml"
min_file  = "chains_v11_cmd/ltsm_planck_desi_sn.minimum.txt"

with open(base_yaml) as f:
    info = yaml.safe_load(f)

with open(min_file) as f:
    lines = [l.strip() for l in f if l.strip()]
map_dict = dict(zip(lines[0].lstrip("#").split(), [float(x) for x in lines[1].split()]))
chi2_ref = map_dict["chi2"]

for k in ("sampler", "output", "force", "resume"):
    info.pop(k, None)

model = get_model(info)
sampled_names = list(model.parameterization.sampled_params())
derived_names = list(model.parameterization.derived_params())
like_names    = list(model.likelihood.keys())
base_point    = {p: map_dict[p] for p in sampled_names if p in map_dict}

M_grid = [0.001, 0.01, 0.05, 0.10, 0.20, 0.30, 0.357, 0.40, 0.459, 0.513, 0.60, 0.708, 1.00]
rows, out_lines = [], []

def log(s=""):
    print(s)
    out_lines.append(s)

log("=" * 108)
log(f"V11 EXACT DBI 13-POINT FIXED-MAP SWEEP (ref saturated V11 MAP chi2 = {chi2_ref:.4f})")
log("=" * 108)
log(f"{'M_meV':>7s} | {'log10_M':>7s} | {'chi2_tot':>10s} | {'dchi2':>8s} | {'chi2_CMB':>10s} | {'chi2_BAO':>8s} | {'chi2_SN':>9s} | {'sigma8':>7s} | {'S8':>7s}")
log("-" * 108)

for mv in M_grid:
    pt = copy.deepcopy(base_point)
    pt["M_meV"] = float(mv)
    loglikes, derived = model.loglikes(pt, return_derived=True)
    c_map = {k: -2.0 * float(ll) for k, ll in zip(like_names, loglikes)}
    d_map = dict(zip(derived_names, derived))
    chi2_tot = sum(c_map.values())
    chi2_bao = sum(v for k, v in c_map.items() if "bao" in k.lower())
    chi2_sn  = sum(v for k, v in c_map.items() if "sn" in k.lower() or "pantheon" in k.lower())
    chi2_cmb = chi2_tot - chi2_bao - chi2_sn
    dchi2    = chi2_tot - chi2_ref
    sig8     = float(d_map.get("sigma8", float("nan")))
    s8       = float(d_map.get("S8", float("nan")))
    log(f"{mv:7.3f} | {math.log10(mv):7.3f} | {chi2_tot:10.4f} | {dchi2:+8.4f} | {chi2_cmb:10.4f} | {chi2_bao:8.4f} | {chi2_sn:9.4f} | {sig8:7.4f} | {s8:7.4f}")
    rows.append((mv, math.log10(mv), chi2_tot, dchi2, chi2_cmb, chi2_bao, chi2_sn, sig8, s8))

with open("dbi_grid_scan_v11.txt", "w") as f:
    f.write("\n".join(out_lines) + "\n")

arr = np.array(rows)
np.savetxt(
    "dbi_grid_scan_v11.csv", arr, delimiter=",",
    header="M_meV,log10_M_meV,chi2_tot,dchi2,chi2_CMB,chi2_BAO,chi2_SN,sigma8,S8", comments=""
)
print("\n>>> Clean 13-point sweep saved to dbi_grid_scan_v11.csv & dbi_grid_scan_v11.txt")
