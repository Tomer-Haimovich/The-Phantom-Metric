# Inhomogeneous Hamiltonian Stability, EFT Compression, Post-Inflationary Relaxation & $\mathcal{R}_{\rm PT}$ in $\Lambda$TSM — Part VI (V1.0) Standalone Reproducibility Package

**Author:** Tomer Haimovich ([ORCID: 0009-0002-1536-1397](https://orcid.org/0009-0002-1536-1397))  
**DOI:** [10.5281/zenodo.25033966](https://doi.org/10.5281/zenodo.25033966)  
**Manuscript:** `05_manuscript_latex/Part_VI_EFT_Stability_Compression_and_RPT_V1.0.pdf` (6 pages)  
**Locked Closure Anchor:** $\Phi_c = 4.5\times 10^{-6}$ ($M_\chi/M_P = 2.121\times 10^{-3}$, $g_{\max} = 9.0\times 10^{-6}$, $v_{\rm exp} = 899.4\text{ km s}^{-1}$), $M_{\rm DBI} = 0.250\text{ meV}$.

## Companion Archives (Concept DOIs)
- **Part I** (Galactic Empirical Baseline): `10.5281/zenodo.23293328`
- **Part II** (DBI Cosmology & Cobaya MCMC): `10.5281/zenodo.23077417`
- **Part III** (Screened Vector–DBI Clusters): `10.5281/zenodo.24779642`
- **Part IV** (Covariant Five-Sector Completion): `10.5281/zenodo.24889726`
- **Part V** (Companion Nonlinear Astrophysical & Cosmological Stress Tests): `10.5281/zenodo.25033950`

## Package Contents
- `01_scripts/` — Standalone constants (`00_common_physics.py`, `00_common_v56.py`), four self-contained theoretical verification scripts (`01`–`04`), and automated LaTeX macro generator (`05_generate_part6_macros.py`).
- `02_tables_csv/` — Synchronized CSV outputs (`Table1`–`Table4`, `Table2b`).
- `03_figures_300dpi/` — Four publication figures (`Fig1`–`Fig4`) in 300 DPI PNG and vector PDF.
- `04_metrics_json/` — Exported JSON metric summaries (`metrics_01`–`metrics_04`).
- `05_manuscript_latex/` — Complete LaTeX source, auto-generated `part6_numbers.tex`, and compiled 6-page PDF.
- `SHA256SUMS.txt` — Cryptographic SHA-256 manifest of all 29 package files.

## Requirements & Reproduction
**Python environment:** Python $\ge 3.10$ with `numpy`, `scipy`, `pandas`, `sympy`, and `matplotlib`. All five scripts run completely standalone in under 15 seconds with zero external data or solver dependencies.

```bash
# 1. Verify cryptographic integrity
sha256sum -c SHA256SUMS.txt

# 2. Reproduce all symbolic/numerical audits, CSV tables, JSON metrics, figures, and LaTeX macros
python3 01_scripts/01_G1_hamiltonian_horndeski_cherenkov.py
python3 01_scripts/02_G2_EFT_compression_Phic.py
python3 01_scripts/03_G2b_sigma_cosmic_history.py
python3 01_scripts/04_RPT_dual_convergence_and_Noether.py
python3 01_scripts/05_generate_part6_macros.py

# 3. Recompile manuscript PDF (requires standard TeX Live / pdflatex)
cd 05_manuscript_latex
pdflatex Part_VI_EFT_Stability_Compression_and_RPT_V1.0.tex
pdflatex Part_VI_EFT_Stability_Compression_and_RPT_V1.0.tex
```
