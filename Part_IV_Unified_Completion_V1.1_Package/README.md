# Covariant Completion of the Topological Saturation Model (Lambda-TSM) — V1.1 Reproducibility Package

**Author:** Tomer Haimovich (ORCID: 0009-0002-1536-1397)  
**Manuscript:** `Part_IV_Unified_Completion_of_LTSM_V1.1.pdf` (11 pages, two-column LaTeX source in `05_manuscript_latex/`)

## Package Contents
- `01_scripts/` — Shared physics module (`00_common_physics.py`) and six self-contained verification scripts (`01`–`06`) covering symbolic stability/PPN/tracker checks, the exact Horndeski Gauss--Bonnet scalar ODE and 3D coupled Solar System $Q_2$ PDE, 3D Symmetron eigenvalue barrier and 1D hydrodynamic expulsion, forward nonlinear cluster PDE solutions on X-COP (12) and CLASH (20), multi-archive regression (SPARC 149, SLACS IX 70, patched CLASS v3.4.0 CMB/Lyman-alpha, cosmic shear, DESI DR1--DR3 forecast), and automated LaTeX macro export (`part4_numbers.tex`, 62 macros).
- `02_tables_csv/` — Synchronized CSV data tables (`Table0`–`Table5`, including full 12-cluster X-COP and 20-cluster CLASH forward-PDE outputs).
- `03_figures_300dpi/` — Six publication figures (`Fig1`–`Fig6`) in both 300 DPI PNG and vector PDF formats.
- `04_metrics_json/` — Exported JSON metric summaries (`metrics_01.json`–`metrics_05.json`).
- `05_manuscript_latex/` — Complete LaTeX source (`Part_IV_Unified_Completion_of_LTSM_V1.1.tex`), auto-generated `part4_numbers.tex`, `orcid.png`, and compiled PDF.
- `SHA256SUMS.txt` — Cryptographic SHA-256 manifest verifying all packaged files.

## Key Fiducial Results (Single Parameter Set)
- **Action & PPN:** $K_B = 10^{-9}$, $c_2 = 5.0\times 10^{-9}$ ($c_1 = -c_3 = K_B$), $c_T = c_V = c$, $\Psi = \Phi$, $c_S^2 = 5.00$, $|\alpha_1| = 4.00\times 10^{-9}$, $|\alpha_2| = 4.00\times 10^{-10} < 2\times 10^{-9}$, $|G_c/G_N - 1| = 8.0\times 10^{-9}$.
- **Analytic $H(z)$ Tracker:** $\max|\Delta a_0/a_0| \le 1.36\%$ ($z \in [0,3]$), $\rho_\psi/\rho_{\rm crit} \le 4.3\times 10^{-13}$.
- **Solar System $Q_2$ & Horndeski ODE:** $Q_2(\text{Saturn}) = 6.39\times 10^{-28}\text{ s}^{-2}$ ($8.1\times$ below Park et al. 2026 UL95; $1.51\%$ grid shift; Richardson limit $6.30\times 10^{-28}\text{ s}^{-2}$), $M_\sigma/M_\odot \le 2.09\times 10^{-12}$, $|\Delta G|/G \le 1.55\times 10^{-12}$ at Saturn.
- **Galactic Expulsion & Symmetron Barrier:** $11/11$ halo separation; $<0.001\%$ DBI mass retained in LVDB, SPARC, and $z=1$ MUSE-DARK III disks within $0.15\text{ Gyr}$; $93.6\%\text{--}96.6\%$ retained in X-COP clusters.
- **Forward Cluster PDE & Regression:** $12/12$ X-COP positive ($0/12$ negative, Einasto $\chi^2/\text{dof} = 1.134$ vs. $1.144$ in GR), $20/20$ CLASH condensed ($+0.027\%$ at $R_{500}$), SPARC $0.13313\text{ dex}$ ($\min B = 1.000000$), SLACS IX $R^2 = 0.7525$, CMB $C_\ell^{TT} \le 0.0067\%$, Lyman-$\alpha$ $0.99892$, linear cosmic-shear suppression $-10.2\%$ at $\ell = 1000$ ($M_{\rm DBI} = 0.300\text{ meV}$).

## Reproduction

    cd 01_scripts
    python3 01_symbolic_stability_and_tracker.py
    python3 02_solar_3D_quadrupole_weyl_gb.py
    python3 03_galactic_expulsion_and_symmetron.py
    python3 04_cluster_forward_PDE_XCOP_CLASH.py
    python3 05_regression_and_cosmology_DESI.py
    python3 06_generate_latex_macros_and_verify.py
    cd ../05_manuscript_latex
    pdflatex Part_IV_Unified_Completion_of_LTSM_V1.1.tex
    pdflatex Part_IV_Unified_Completion_of_LTSM_V1.1.tex

## Version History
- **V1.1 (December 7, 2026):** Forensic dimensional & variational completion: restored explicit $M_P^2$ normalization ($Q_{\rm can} \equiv M_P Q$) in $\mathcal{L}_{\rm DBI}$, corrected inverted-Symmetron conformal sign $\Omega(\chi) = \exp(-\chi^2/2M_\chi^2)$, removed stray $1/2$ prefactor in $\mathcal{L}_\sigma$, added Appendix B with explicit covariant Euler--Lagrange variations and dimensional audit, and added the primordial phase-transition partition ($\mathcal{R}_{\rm PT}$) framing. All numerical outputs, tables, and figures are unchanged from V1.0.
- **V1.0 (December 6, 2026):** Initial release (DOI: `10.5281/zenodo.24889727`, Concept DOI: `10.5281/zenodo.24889726`).
