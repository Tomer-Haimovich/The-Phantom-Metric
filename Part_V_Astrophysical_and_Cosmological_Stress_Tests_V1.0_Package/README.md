# Nonlinear Astrophysical and Cosmological Stress Tests of $\Lambda$TSM — Part V (V1.0) Standalone Reproducibility Package

**Author:** Tomer Haimovich ([ORCID: 0009-0002-1536-1397](https://orcid.org/0009-0002-1536-1397))  
**DOI:** [10.5281/zenodo.25033950](https://doi.org/10.5281/zenodo.25033950)  
**Manuscript:** `05_manuscript_latex/Part_V_Astrophysical_and_Cosmological_Stress_Tests_V1.0.pdf` (7 pages)  
**Locked Closure Anchor:** $\Phi_c = 4.5\times 10^{-6}$ ($M_\chi/M_P = 2.121\times 10^{-3}$, $g_{\max} = 9.0\times 10^{-6}$, $v_{\rm exp} = 899.4\text{ km s}^{-1}$), $M_{\rm DBI} = 0.250\text{ meV}$ (viable window $[0.20, 0.30]\text{ meV}$; $M_{\rm DBI}\ge 0.420\text{ meV}$ excluded).

## Companion Archives (Concept DOIs)
- **Part I** (Galactic Empirical Baseline): `10.5281/zenodo.23293328`
- **Part II** (DBI Cosmology, Patched `CLASS v3.4.0` Source & Cobaya MCMC): `10.5281/zenodo.23077417`
- **Part III** (Screened Vector–DBI Clusters): `10.5281/zenodo.24779642`
- **Part IV** (Covariant Five-Sector Completion): `10.5281/zenodo.24889726`
- **Part VI** (Companion Theoretical Closure: Hamiltonian Stability, EFT Compression, $\sigma(z)$ Relaxation & $\mathcal{R}_{\rm PT}$): `10.5281/zenodo.25033966`

## Package Contents
- `00_raw_data/` — Embedded public observational catalogs (`kids_wl/brouwer2021/`, `highz_disks/`, `strong_lenses/`).
- `01_scripts/` — Standalone constants (`00_common_physics.py`, `00_common_v56.py`), six physics pipelines (`01`–`06`), and automated LaTeX macro generator (`07_generate_part5_macros.py`).
- `02_tables_csv/` — Synchronized CSV outputs (`Table1`–`Table6`).
- `03_figures_300dpi/` — Six publication figures (`Fig1`–`Fig6`) in 300 DPI PNG and vector PDF.
- `04_metrics_json/` — Exported JSON metric summaries (`metrics_01`–`metrics_06`).
- `05_manuscript_latex/` — Complete LaTeX source, auto-generated `part5_numbers.tex`, and compiled 7-page PDF.
- `SHA256SUMS.txt` — Cryptographic SHA-256 manifest of all 83 package files.

## Requirements & Reproduction
**Python environment (Scripts `01`–`05` and `07`):** Python $\ge 3.10$ with `numpy`, `scipy`, `pandas`, and `matplotlib` (pure standard scientific Python; zero external data paths required).  
**Optional Boltzmann solver (Script `06`):** `06_nonlinear_shear_BAO_Lya.py` imports the Python wrapper `classy` built from our patched `CLASS v3.4.0` barotropic DBI module (full C patch archived in **Part II**, DOI `10.5281/zenodo.23077417`). Pre-computed `CLASS v3.4.0` outputs (`Table6_Cosmology_MDBI_Sweep.csv`, `metrics_06_cosmology.json`, `Fig6`) are included for direct inspection without recompiling `CLASS`.

```bash
# 1. Verify cryptographic integrity
sha256sum -c SHA256SUMS.txt

# 2. Reproduce astrophysical stress tests (Scripts 01-05) & cosmological sweep (Script 06, requires patched classy)
python3 01_scripts/01_KiDS1000_expelled_shell.py
python3 01_scripts/02_3D_disk_dwarf_heating.py
python3 01_scripts/03_cluster_mergers_PM.py
python3 01_scripts/04_highz_spirals_KMOS3D.py
python3 01_scripts/05_elliptical_3D_SLACS_SL2S.py
python3 01_scripts/06_nonlinear_shear_BAO_Lya.py   # requires patched CLASS v3.4.0 (Part II)
python3 01_scripts/07_generate_part5_macros.py

# 3. Recompile manuscript PDF (requires standard TeX Live / pdflatex)
cd 05_manuscript_latex
pdflatex Part_V_Astrophysical_and_Cosmological_Stress_Tests_V1.0.tex
pdflatex Part_V_Astrophysical_and_Cosmological_Stress_Tests_V1.0.tex
```
