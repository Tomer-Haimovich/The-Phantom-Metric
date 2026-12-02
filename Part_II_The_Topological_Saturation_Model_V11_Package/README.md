# The Topological Saturation Model (LambdaTSM) -- Part II (V11) Reproducibility Package

**Manuscript:** *The Topological Saturation Model (LambdaTSM): Exact Covariant DBI Cosmology, Finite-Tension Constraints, and Full Cobaya MCMC Analysis*
**Author:** Tomer Haimovich (ORCID: 0009-0002-1536-1397)
**Part II Concept DOI (Zenodo):** https://doi.org/10.5281/zenodo.23077417
**Companion Part I Concept DOI (Zenodo):** https://doi.org/10.5281/zenodo.23293328
**GitHub Repository:** https://github.com/Tomer-Haimovich/The-Phantom-Metric

## 1. Key V11 Results Verified by This Package

All five real-likelihood Cobaya MCMC suites (Sigma m_nu = 0.06 eV, N_ur = 2.0308) converged to Gelman-Rubin R - 1 < 0.01 on means (and R - 1 < 0.10 on 95% bounds) against the complete Planck 2018 baseline (Plik_lite TTTEEE + Commander low-l TT + SROLL2 low-l EE + Lensing), DESI 2024 BAO, and Pantheon+ SNe Ia:

| Suite | Model (k) | chi2_MAP | dchi2_MAP vs LCDM | Key Constraints (68% / 95% C.L.) |
| :--- | :--- | :---: | :---: | :--- |
| Full Planck 2018 (+Cmd) | LambdaTSM (k=5) | 1005.13 | +0.13 | H0 = 67.33 +/- 0.12, Omega_m = 0.3154 +/- 0.0021, low-l TT = 23.48 (dAIC = -1.87, cond. dBIC = -6.35) |
| Full Planck 2018 (+Cmd) | LambdaCDM (k=6) | 1005.00 | 0 (Ref.) | H0 = 67.46 +/- 0.53, omega_cdm/omega_b = 5.3483 +/- 0.0768 (+0.24 sigma from R_4/3) |
| Joint (Planck+DESI+SN) | LambdaTSM (k=5) | 2429.45 | +2.48 | H0 = 67.42 +/- 0.12, S8 = 0.8316 +/- 0.0060, CMB -1.15, SN -1.29, DESI +4.91 (dAIC = +0.48, cond. dBIC = -5.24) |
| Joint (Planck+DESI+SN) | LambdaCDM (k=6) | 2426.98 | 0 (Ref.) | H0 = 68.00 +/- 0.38, omega_cdm/omega_b = 5.2745 +/- 0.0562 (+1.65 sigma DESI pull) |
| Joint (Planck+DESI+SN) | LambdaTSM-DBI (k=6) | 2428.25 | +1.27 | M_DBI < 0.513 meV (95% C.L.), w0_dbi < 7.17e-3, cs2_0 < 5.14e-5; MAP M = 0.459 meV, S8 = 0.715 (S8 = 0.791 +/- 0.084 marginalized); a0(0) = (1.2205 +/- 0.0021)e-10 m/s^2 |

## 2. Important Technical Note for Referees (omega_cdm Column Naming)

In the archived Cobaya chain and .minimum.txt files for the LambdaTSM runs (04_outputs_and_chains_summary/), a derived parameter column labeled omega_cdm is reported alongside standard cosmological parameters. This column does NOT represent particulate Cold Dark Matter. It reports the locked asymptotic early-universe density of the shift-symmetric DBI condensate, omega_DBI,asym = R_4/3 * omega_b = 5.36710706 * omega_b, retained under the standard column name for direct one-to-one comparison with LambdaCDM in GetDist. In the physical CLASS v3.4.0 C implementation (02_class_patch/):

* In the saturated k = 5 mode, the partition lock omega_DBI,asym = R_{4/3}^o * omega_b is enforced algebraically in the Cobaya YAMLs and verified against the saturated DBI fluid branch (log10_M_meV = -3.0, synchronous-gauge CDM stub Omega_0,cdm = 1e-10) by 00_test_classy_consistency.py.
* In the exact finite-M_DBI mode (log10_M_meV active), input.c reduces Omega0_cdm to a 1e-10 synchronous-gauge numerical stub and routes the entire dark-sector density and perturbation hierarchy through the exact barotropic DBI fluid module (c_s^2 = c_a^2 = w_eff^2 = gamma^-2, PPF disabled), with early-dust recombination density restored in external/HyRec2020/wrap_hyrec.c.

## 3. Directory Structure

* 01_manuscript/ -- Final V11 PDF and Overleaf-ready LaTeX source.
* 02_class_patch/ -- Patched CLASS v3.4.0 C/H source files and unified diff patch (classy_v3.4.0_ltsm_dbi.patch).
* 03_cobaya_configs/ -- All five Cobaya YAML configuration files and MPI launch scripts.
* 04_outputs_and_chains_summary/ -- Converged MAP files (.minimum.txt), proposal covariance matrices (.covmat), .updated.yaml records, and v11_all5_master_table.txt. Raw MCMC chain .txt files are archived separately in Part_II_V11_Raw_MCMC_Chains_Zenodo.tar.gz on Zenodo.
* 05_analysis_and_verification_scripts/ -- Python scripts reproducing all tables, BBN/Wishart noiseless checks, and figures.
* 06_figures/ -- Publication Figures 1-5 (PNG & PDF) plus supplementary plots.
* SHA256SUMS.txt -- Cryptographic SHA-256 integrity manifest.

## 4. Quick Reproduction Instructions

1. Apply the CLASS v3.4.0 patch and compile classy:

    cd /path/to/class_v3.4.0
    patch -p1 < /path/to/02_class_patch/classy_v3.4.0_ltsm_dbi.patch
    make clean && make -j4

2. Verify exact tables and regenerate Figures 4-5 from converged chains:

    python3 05_analysis_and_verification_scripts/06_finalize_v11_master_and_plots.py

3. Re-run the finite-tension DBI MCMC + MAP suite from scratch:

    OMP_NUM_THREADS=2 mpirun -n 4 cobaya-run 03_cobaya_configs/ltsm_dbi_M_planck_desi_sn_v11_cmd.yaml
    OMP_NUM_THREADS=8 cobaya-run 03_cobaya_configs/ltsm_dbi_M_planck_desi_sn_v11_cmd.yaml --minimize
