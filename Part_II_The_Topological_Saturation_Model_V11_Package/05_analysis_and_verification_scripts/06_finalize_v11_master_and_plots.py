import os, sys, glob, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from getdist import loadMCSamples, plots

# Load our patched classy for exact P(k) ratio in Fig. 5a
lib_dirs = sorted(glob.glob("./cobaya_packages/code/classy/build/lib.*"))
if lib_dirs:
    sys.path.insert(0, lib_dirs[-1])
from classy import Class

os.makedirs("plots_v11_cmd", exist_ok=True)
R43_LOCK = (16.0 / 3.0) * (1.0 + 1.0 / (16.0 * math.pi**2))

def read_min(path):
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip()]
    hdr = lines[0].lstrip("#").split()
    vals = [float(x) for x in lines[1].split()]
    return dict(zip(hdr, vals))

def wquant(x, w, q):
    idx = np.argsort(x)
    x, w = x[idx], w[idx]
    cdf = np.cumsum(w) / np.sum(w)
    return float(np.interp(q, cdf, x))

runs = [
    ("ltsm_planck_only",         "LTSM k=5 (Planck+Cmd)"),
    ("lcdm_planck_only",         "LCDM k=6 (Planck+Cmd)"),
    ("ltsm_planck_desi_sn",      "LTSM k=5 (Full+Cmd)"),
    ("lcdm_planck_desi_sn",      "LCDM k=6 (Full+Cmd)"),
    ("ltsm_dbi_M_planck_desi_sn","LTSM-DBI k=6 (Full+Cmd, M free)"),
]

out = []
def log(s=""):
    print(s)
    out.append(s)

log("=" * 86)
log("V11 MASTER SUMMARY — ALL 5 CONVERGED RUNS (FULL PLANCK+COMMANDER + DESI + PANTHEON+)")
log("=" * 86)

mins = {}
samples = {}
for name, label in runs:
    mp = f"chains_v11_cmd/{name}.minimum.txt"
    if os.path.exists(mp):
        mins[name] = read_min(mp)
    root = f"chains_v11_cmd/{name}"
    if glob.glob(root + ".*.txt"):
        samples[name] = loadMCSamples(root, settings={"ignore_rows": 0.3})

# 1. MAP Comparisons
def compare_pair(title, a_key, b_key, dk, N_lo, N_hi):
    if a_key not in mins or b_key not in mins:
        return
    a, b = mins[a_key], mins[b_key]
    dchi2 = a["chi2"] - b["chi2"]
    daic = dchi2 + 2.0 * dk
    dbic_lo = dchi2 + dk * math.log(N_lo)
    dbic_hi = dchi2 + dk * math.log(N_hi)
    log(f"\n--- MAP COMPARISON: {title} ({a_key} minus {b_key}, dk={dk:+d}) ---")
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
        "M_meV", "w0_dbi", "log10_cs2_0", "a0_unified_1e10"
    ]:
        if k in a or k in b:
            va = a.get(k, float("nan"))
            vb = b.get(k, float("nan"))
            diff = va - vb if (math.isfinite(va) and math.isfinite(vb)) else float("nan")
            log(f"  {k:48s} | A={va:11.5f} | B={vb:11.5f} | diff={diff:+10.5f}")
    log(f"  >>> Delta chi2 = {dchi2:+.4f} | Delta AIC = {daic:+.4f} | Delta BIC(N={N_lo}) = {dbic_lo:+.4f} | Delta BIC(N={N_hi}) = {dbic_hi:+.4f}")

compare_pair("PLANCK-ONLY (+Commander)", "ltsm_planck_only", "lcdm_planck_only", -1, 651, 678)
compare_pair("FULL JOINT (LTSM k=5 vs LCDM k=6)", "ltsm_planck_desi_sn", "lcdm_planck_desi_sn", -1, 2253, 2280)
compare_pair("FULL JOINT (LTSM-DBI k=6 vs LTSM k=5)", "ltsm_dbi_M_planck_desi_sn", "ltsm_planck_desi_sn", +1, 2253, 2280)
compare_pair("FULL JOINT (LTSM-DBI k=6 vs LCDM k=6)", "ltsm_dbi_M_planck_desi_sn", "lcdm_planck_desi_sn", 0, 2253, 2280)

# 2. Marginalized stats for all 5 runs
key_params = [
    "H0", "omega_b", "omega_cdm", "Omega_m", "logA", "n_s",
    "tau_reio", "A_planck", "sigma8", "S8", "rs_drag",
    "dm_baryon_ratio", "a0_unified_1e10", "M_meV", "w0_dbi", "log10_cs2_0"
]

for name, label in runs:
    if name not in samples:
        continue
    s = samples[name]
    stats = s.getMargeStats()
    log(f"\n--- GETDIST MARGINALIZED (30% burn-in): {name} [{label}] ---")
    try:
        log(f"  Post-burn samples: {s.numrows} | Gelman-Rubin R-1 = {s.getGelmanRubin():.5f}")
    except Exception:
        log(f"  Post-burn samples: {s.numrows}")
    avail = {p.name for p in s.paramNames.names}
    for p in key_params:
        if p in avail:
            par = stats.parWithName(p)
            if par is not None:
                l68 = par.limits[0]
                l95 = par.limits[1]
                log(f"  {p:18s}: {par.mean:10.5f} +/- {par.err:8.5f} | 68% [{l68.lower:.5f}, {l68.upper:.5f}] | 95% [{l95.lower:.5f}, {l95.upper:.5f}]")

# 3. Exact 1-tail upper bounds on M_meV, w0_dbi, cs2_0 (GetDist + exact weighted quantiles)
s_dbi = samples["ltsm_dbi_M_planck_desi_sn"]
p_obj = s_dbi.getParams()
W = s_dbi.weights
m68_w = wquant(p_obj.M_meV, W, 0.68)
m95_w = wquant(p_obj.M_meV, W, 0.95)
m99_w = wquant(p_obj.M_meV, W, 0.99)
w68_w = wquant(p_obj.w0_dbi, W, 0.68)
w95_w = wquant(p_obj.w0_dbi, W, 0.95)
cs2_arr = 10.0**(p_obj.log10_cs2_0)
cs68_w = wquant(cs2_arr, W, 0.68)
cs95_w = wquant(cs2_arr, W, 0.95)

m68_gd = s_dbi.confidence("M_meV", 0.32, upper=True)
m95_gd = s_dbi.confidence("M_meV", 0.05, upper=True)

log("\n--- EXACT ONE-TAIL UPPER BOUNDS (LTSM-DBI, linear prior M in [1e-4, 1.2] meV) ---")
log(f"  M_meV   (weighted quantiles): 68% < {m68_w:.4f} meV | 95% < {m95_w:.4f} meV | 99% < {m99_w:.4f} meV")
log(f"  M_meV   (GetDist confidence): 68% < {m68_gd:.4f} meV | 95% < {m95_gd:.4f} meV")
log(f"  w0_dbi  (weighted quantiles): 68% < {w68_w:.5f} | 95% < {w95_w:.5f}")
log(f"  c_s,0^2 (weighted quantiles): 68% < {cs68_w:.3e} | 95% < {cs95_w:.3e}")

# 4. Exact dm_baryon_ratio pull in V11 Commander LCDM runs + Fig. 4
log("\n--- PARTITION LOCK OFFSET IN V11 COMMANDER LCDM RUNS ---")
ratio_info = {}
for key, lbl, col in [
    ("lcdm_planck_only", "Planck 2018 (+Commander)", "#1f77b4"),
    ("lcdm_planck_desi_sn", "Planck 2018 + DESI 2024 BAO + Pantheon+", "#7b2cbf"),
]:
    sc = samples[key]
    po = sc.getParams()
    r_arr = po.omega_cdm / po.omega_b
    mu = float(np.average(r_arr, weights=sc.weights))
    sd = float(np.sqrt(np.average((r_arr - mu)**2, weights=sc.weights)))
    nsig = (R43_LOCK - mu) / sd
    ratio_info[key] = (r_arr, sc.weights, mu, sd, nsig, lbl, col)
    log(f"  {key:22s}: omega_cdm/omega_b = {mu:.4f} +/- {sd:.4f} (offset from {R43_LOCK:.4f}: {nsig:+.2f} sigma)")

# Plot Fig. 4 (Updated V11 Commander Partition Lock)
fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=240)
grid_r = np.linspace(5.00, 5.85, 500)
for key in ["lcdm_planck_only", "lcdm_planck_desi_sn"]:
    r_arr, w_arr, mu, sd, nsig, lbl, col = ratio_info[key]
    # Smooth histogram / Gaussian KDE using weighted samples
    from scipy.stats import gaussian_kde
    kde = gaussian_kde(r_arr, weights=w_arr)
    y = kde(grid_r)
    y /= np.max(y)
    ax.plot(grid_r, y, lw=2.2, color=col, label=f"$\\Lambda$CDM: {lbl}\n(${mu:.4f} \\pm {sd:.4f}$, diff ${nsig:+.2f}\\sigma$)")
    ax.fill_between(grid_r, 0, y, color=col, alpha=0.18)
ax.axvline(R43_LOCK, color="#9b1b30", ls="--", lw=2.2, label=f"$\\Lambda$TSM Rigid Lock: $\\mathcal{{R}}_{{4/3}}^\\circ = {R43_LOCK:.4f}$")
ax.set_xlim(5.00, 5.85)
ax.set_ylim(0.0, 1.15)
ax.set_xlabel(r"Dark-to-Baryon Density Ratio $\omega_{\mathrm{cdm}}/\omega_b$", fontsize=12)
ax.set_ylabel("Normalized Posterior Probability", fontsize=12)
ax.set_title(r"Direct Observational Test of the $\Lambda$TSM Partition Lock (Full Planck+Commander)", fontsize=10.2, fontweight="bold")
ax.legend(frameon=True, fontsize=9.2, loc="upper right")
ax.grid(alpha=0.25)
plt.tight_layout()
plt.savefig("plots_v11_cmd/fig4_v11_partition_lock.png", bbox_inches="tight")
plt.savefig("plots_v11_cmd/fig4_v11_partition_lock.pdf", bbox_inches="tight")
plt.close()
log("\n[SAVED] plots_v11_cmd/fig4_v11_partition_lock.png & .pdf")

# 5. Plot Fig. 5 (Two-panel: Panel A = P_DBI(k)/P_sat(k) at z=0; Panel B = 2D (M_DBI, S8) + 1D M_DBI)
m_map = mins["ltsm_dbi_M_planck_desi_sn"]["M_meV"]
s8_map = mins["ltsm_dbi_M_planck_desi_sn"]["S8"]

# Compute exact P_DBI(k)/P_sat(k) from patched CLASS
base_cls = {
    'A_s': 2.1167712e-9, 'n_s': 0.9657252, 'H0': 67.404405,
    'omega_b': 0.022300761, 'omega_cdm': 0.11969057, 'tau_reio': 0.059233135,
    'N_ncdm': 1, 'm_ncdm': 0.06, 'N_ur': 2.0308,
    'output': 'mPk', 'P_k_max_1/Mpc': 5.0
}
ks = np.logspace(-3, 0.5, 220)
c0 = Class(); c0.set(base_cls); c0.compute()
pk0 = np.array([c0.pk(float(k), 0.0) for k in ks])
c0.struct_cleanup(); c0.empty()

M_curves = [
    (0.25, "#2b9348", "--", f"$M = 0.25$ meV"),
    (0.35, "#0077b6", "-",  f"$M = 0.35$ meV"),
    (0.40, "#023e8a", "-",  f"$M = 0.40$ meV"),
    (m_map, "#d97706", "-", f"$M = {m_map:.3f}$ meV (MAP)"),
    (m95_w, "#b91c1c", "--", f"$M = {m95_w:.3f}$ meV (95% C.L.)"),
    (0.70, "#6b7280", ":",  f"$M = 0.70$ meV (ruled out)"),
]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=240)

# Panel A: P(k) transfer suppression
ax1.axvspan(0.1, 0.3, color="#e2e8f0", alpha=0.65, label=r"$\sigma_8$ sensitivity window")
ax1.axhline(1.0, color="black", lw=1.0, ls="-", alpha=0.5)
for mv, col, ls, lbl in M_curves:
    p = dict(base_cls); p["log10_M_meV"] = math.log10(mv)
    cm = Class(); cm.set(p); cm.compute()
    pkm = np.array([cm.pk(float(k), 0.0) for k in ks])
    cm.struct_cleanup(); cm.empty()
    ax1.semilogx(ks, pkm / pk0, color=col, ls=ls, lw=2.0, label=lbl)

ax1.set_xlim(1e-3, 3.0)
ax1.set_ylim(0.0, 1.08)
ax1.set_xlabel(r"Comoving Wavenumber $k\;[\mathrm{Mpc}^{-1}]$", fontsize=11.5)
ax1.set_ylabel(r"$P_{\mathrm{DBI}}(k, z=0) / P_{\mathrm{sat}}(k, z=0)$", fontsize=11.5)
ax1.set_title(r"(a) Late-Time DBI Acoustic Suppression at $z=0$", fontsize=10.2, fontweight="bold")
ax1.legend(frameon=True, fontsize=8.5, loc="lower left")
ax1.grid(alpha=0.25)

# Panel B: 2D (M_meV, S8) posterior from GetDist density
d2 = s_dbi.get2DDensity("M_meV", "S8")
d2.normalize("max")
# Find 68% and 95% contour levels
levels = sorted([d2.getContourLevels([0.95, 0.68])[0], d2.getContourLevels([0.95, 0.68])[1]])
X, Y = np.meshgrid(d2.x, d2.y)
ax2.contourf(X, Y, d2.P, levels=[levels[0], levels[1], 1.01], colors=["#93c5fd", "#1d4ed8"], alpha=0.65)
ax2.contour(X, Y, d2.P, levels=levels, colors=["#1e3a8a", "#1e3a8a"], linewidths=[1.1, 1.5])

# DES Y3 & KiDS-1000 reference bands
ax2.axhspan(0.776 - 0.017, 0.776 + 0.017, color="#10b981", alpha=0.22, label=r"DES Y3 ($S_8 = 0.776 \pm 0.017$)")
ax2.axhspan(0.759 - 0.021, 0.759 + 0.024, color="#f59e0b", alpha=0.16, label=r"KiDS-1000 ($S_8 = 0.759^{+0.024}_{-0.021}$)")
ax2.axvline(m95_w, color="#b91c1c", ls="--", lw=2.0, label=rf"95% C.L.: $M_{{\mathrm{{DBI}}}} < {m95_w:.3f}$ meV")
ax2.scatter([m_map], [s8_map], marker="*", s=160, color="#fbbf24", edgecolor="black", zorder=6, label=rf"MAP ($M={m_map:.3f}$ meV, $S_8={s8_map:.3f}$)")

ax2.set_xlim(0.0, 0.68)
ax2.set_ylim(0.45, 0.88)
ax2.set_xlabel(r"DBI Tension Scale $M_{\mathrm{DBI}}\;[\mathrm{meV}]$", fontsize=11.5)
ax2.set_ylabel(r"$S_8 \equiv \sigma_8 \sqrt{\Omega_{m,0}/0.3}$", fontsize=11.5)
ax2.set_title(r"(b) Marginalized $(M_{\mathrm{DBI}}, S_8)$ Posterior (Planck+DESI+SN)", fontsize=10.2, fontweight="bold")
ax2.legend(frameon=True, fontsize=8.3, loc="lower left")
ax2.grid(alpha=0.25)

plt.tight_layout()
plt.savefig("plots_v11_cmd/fig5_v11_dbi_constraints.png")
plt.savefig("plots_v11_cmd/fig5_v11_dbi_constraints.pdf")
plt.close()
log("[SAVED] plots_v11_cmd/fig5_v11_dbi_constraints.png & .pdf")

# Standalone 1D posterior of M_meV (for quick visual check / supplementary)
g = plots.get_single_plotter(width_inch=6.2)
g.plot_1d(s_dbi, "M_meV", filled=True)
ax1d = plt.gca()
ax1d.axvline(m95_w, color="#b91c1c", ls="--", lw=1.8, label=rf"95% C.L. $< {m95_w:.3f}$ meV")
ax1d.axvline(m_map, color="#d97706", ls=":", lw=1.8, label=rf"MAP $= {m_map:.3f}$ meV")
ax1d.legend(fontsize=10)
plt.tight_layout()
plt.savefig("plots_v11_cmd/fig5_supp_M_1d.png", dpi=220)
plt.savefig("plots_v11_cmd/fig5_supp_M_1d.pdf")
plt.close("all")
log("[SAVED] plots_v11_cmd/fig5_supp_M_1d.png & .pdf")

with open("v11_all5_master_table.txt", "w") as f:
    f.write("\n".join(out) + "\n")
print("\n>>> ALL DONE! Send me v11_all5_master_table.txt + fig4 & fig5 PNGs.")
