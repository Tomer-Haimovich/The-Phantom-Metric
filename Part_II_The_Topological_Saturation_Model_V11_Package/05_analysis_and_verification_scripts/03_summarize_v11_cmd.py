import os, glob, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from getdist import loadMCSamples, plots

os.makedirs("plots_v11_cmd", exist_ok=True)

runs = [
    ("ltsm_planck_only",      r"$\Lambda$TSM (Planck)"),
    ("lcdm_planck_only",      r"$\Lambda$CDM (Planck)"),
    ("ltsm_planck_desi_sn",   r"$\Lambda$TSM (Planck+DESI+SN)"),
    ("lcdm_planck_desi_sn",   r"$\Lambda$CDM (Planck+DESI+SN)"),
]

def read_min(path):
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip()]
    hdr = lines[0].lstrip("#").split()
    vals = [float(x) for x in lines[1].split()]
    return dict(zip(hdr, vals))

out_lines = []
def log(s=""):
    print(s)
    out_lines.append(s)

log("=" * 78)
log("V11 COMMANDER SUITE - FULL SUMMARY (MAP + GETDIST POSTERIORS)")
log("=" * 78)

mins = {}
for name, label in runs:
    p = f"chains_v11_cmd/{name}.minimum.txt"
    if os.path.exists(p):
        mins[name] = read_min(p)
    else:
        log(f"[WARNING] Missing {p}")

for pair_title, m1, m2, N_lo, N_hi in [
    ("PLANCK-ONLY (+Commander)", "ltsm_planck_only", "lcdm_planck_only", 678, 1040),
    ("PLANCK + DESI 2024 + PANTHEON+", "ltsm_planck_desi_sn", "lcdm_planck_desi_sn", 2280, 2642),
]:
    if m1 in mins and m2 in mins:
        a, b = mins[m1], mins[m2]
        dchi2 = a["chi2"] - b["chi2"]
        daic = dchi2 - 2.0
        dbic_lo = dchi2 - math.log(N_lo)
        dbic_hi = dchi2 - math.log(N_hi)
        log(f"\n--- MAP COMPARISON: {pair_title} ---")
        for k in [
            "chi2", "chi2__CMB",
            "chi2__planck_2018_highl_plik.TTTEEE_lite_native",
            "chi2__planck_2018_lowl.TT",
            "chi2__planck_2018_lowl.EE_sroll2",
            "chi2__planck_2018_lensing.native",
            "chi2__bao.desi_2024_bao_all",
            "chi2__sn.pantheonplus",
            "H0", "omega_b", "omega_cdm", "Omega_m", "logA", "n_s",
            "tau_reio", "A_planck", "sigma8", "S8", "rs_drag",
            "dm_baryon_ratio", "a0_unified_1e10"
        ]:
            if k in a and k in b:
                log(f"  {k:48s} | LTSM={a[k]:11.5f} | LCDM={b[k]:11.5f} | diff={a[k]-b[k]:+10.5f}")
        log(f"  >>> Delta chi2 (LTSM - LCDM) = {dchi2:+.4f}")
        log(f"  >>> Delta AIC  (dk = -1)     = {daic:+.4f}")
        log(f"  >>> Delta BIC  (N={N_lo})    = {dbic_lo:+.4f}")
        log(f"  >>> Delta BIC  (N={N_hi})   = {dbic_hi:+.4f}")

key_params = [
    "H0", "omega_b", "omega_cdm", "Omega_m", "logA", "n_s",
    "tau_reio", "A_planck", "sigma8", "S8", "rs_drag",
    "dm_baryon_ratio", "a0_unified_1e10"
]

samples = {}
for name, label in runs:
    root = f"chains_v11_cmd/{name}"
    if glob.glob(root + ".*.txt"):
        s = loadMCSamples(root, settings={"ignore_rows": 0.3})
        samples[name] = s
        stats = s.getMargeStats()
        log(f"\n--- GETDIST MARGINALIZED (burn-in 30%): {name} ---")
        try:
            log(f"  Total samples: {s.numrows} | Gelman-Rubin R-1 = {s.getGelmanRubin():.5f}")
        except Exception:
            log(f"  Total samples: {s.numrows}")
        avail = {p.name for p in s.paramNames.names}
        for p in key_params:
            if p in avail:
                par = stats.parWithName(p)
                if par is not None:
                    log(f"  {p:20s}: {par.mean:12.6f} +/- {par.err:10.6f}  (68%: [{par.limits[0].lower:.6f}, {par.limits[0].upper:.6f}])")

def make_triangle(s1_key, s2_key, labels, out_base):
    if s1_key not in samples or s2_key not in samples:
        return
    s1, s2 = samples[s1_key], samples[s2_key]
    a1 = {p.name for p in s1.paramNames.names}
    a2 = {p.name for p in s2.paramNames.names}
    plot_params = [p for p in ["H0", "Omega_m", "omega_b", "sigma8", "S8", "a0_unified_1e10"] if p in a1 and p in a2]
    g = plots.get_subplot_plotter()
    g.settings.legend_fontsize = 12
    g.settings.axes_fontsize = 11
    g.settings.axes_labelsize = 13
    g.triangle_plot([s1, s2], plot_params, filled=True, legend_labels=labels)
    g.export(f"plots_v11_cmd/{out_base}.png")
    g.export(f"plots_v11_cmd/{out_base}.pdf")
    plt.close("all")
    log(f"\n[SAVED] plots_v11_cmd/{out_base}.png & .pdf")

make_triangle("ltsm_planck_only", "lcdm_planck_only", [r"$\Lambda$TSM (Planck)", r"$\Lambda$CDM (Planck)"], "fig_v11_cmd_planck_only_triangle")
make_triangle("ltsm_planck_desi_sn", "lcdm_planck_desi_sn", [r"$\Lambda$TSM (Planck+DESI+SN)", r"$\Lambda$CDM (Planck+DESI+SN)"], "fig_v11_cmd_full_triangle")

with open("v11_cmd_summary.txt", "w") as f:
    f.write("\n".join(out_lines) + "\n")
print("\n>>> DONE! Full summary saved to: v11_cmd_summary.txt")
