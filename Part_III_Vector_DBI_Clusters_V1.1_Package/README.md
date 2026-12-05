# Screened Vector–DBI Completion of the Topological Saturation Model ($\Lambda\text{TSM}$): Acoustic Scale Separation and Multi-Archive Galaxy Cluster Audit

**Author:** Tomer Haimovich ([ORCID: 0009-0002-1536-1397](https://orcid.org/0009-0002-1536-1397))  
**Affiliation:** Independent Researcher, Modi'in, Israel  
**Contact:** `tomerhaimovich@gmail.com`  
**Companion Archives:**  
- **Part I (Galactic Empirical Baseline, $0 \le z \le 1.50$):** [DOI: 10.5281/zenodo.23293328](https://doi.org/10.5281/zenodo.23293328)  
- **Part II (Exact Covariant DBI Cosmology & Cobaya MCMC V11):** [DOI: 10.5281/zenodo.23077417](https://doi.org/10.5281/zenodo.23077417)  
- **GitHub Repository:** [https://github.com/Tomer-Haimovich/The-Phantom-Metric](https://github.com/Tomer-Haimovich/The-Phantom-Metric)

---

## Overview

This repository contains the complete, self-contained reproducibility package for the **Screened Vector–DBI completion of $\Lambda\text{TSM}$** (`Part_III_Vector_DBI_Clusters_V1.1_Package`). It unifies the cosmologically anchored galactic Radial Acceleration Relation ($a_0(z) = cH(z)/\mathcal{R}_{4/3}^{\circ}$, Part I) with the exact shift-symmetric Dirac–Born–Infeld (DBI) cosmological condensate ($\mathcal{R}_{4/3}^{\circ} \approx 5.3671$, $M_{\text{DBI}} < 0.513\text{ meV}$, Part II) inside a unit-timelike vector–scalar action ($c_T = c$, $\Psi = \Phi$).

### Key Reproducible Findings
1. **Acoustic Scale Separation in Patched `CLASS v3.4.0`:** At the $S_8$-alleviation sweet spot $M_{\text{DBI}} = 0.420\text{ meV}$ ($S_8 = 0.771$, matching DES Y3 and KiDS-1000), linear condensate perturbations are acoustically erased on galaxy scales ($P_{\text{DBI}}/P_{\Lambda\text{CDM}} = 4.0\times 10^{-4}$ at $k = 1.0\,h\,\text{Mpc}^{-1}$) while preserving rich clusters ($92.6\%$ at $k = 0.15\,h\,\text{Mpc}^{-1}$), galaxy groups ($63.5\%$ at $k = 0.35\,h\,\text{Mpc}^{-1}$), and $z = 3$ Lyman-$\alpha$ structure ($99.73\%$ at $k = 2.5\,h\,\text{Mpc}^{-1}$).
2. **Cosmic-Time Invariance of $\mathcal{R}_{4/3}^{\circ}$:** Across $7.8\text{ Gyr}$ ($0 \le z \le 1.0$), MUSE-DARK III measures $\mathcal{R}_{\text{eff}}(1.0) = 5.343 \pm 0.137$ ($-0.44\%$ vs. $5.3671$), rejecting static MOND ($\mathcal{R}(1) = 9.60$) at $>10\sigma$.
3. **Direct Empirical Falsification of Unscreened Cluster Models (A & B):** Across $12$ X-COP clusters and $20$ CLASH lensing clusters ($0.19 \le z \le 0.69$), additive (Model A) and naively coupled (Model B) combinations fail via outer-halo double-counting, yielding negative implied condensate densities at $R_{500}$ in $8/12$ X-COP halos and requiring unseen missing baryons exceeding $100\%$ of the cosmic baryon budget in $8/16$--$13/16$ CLASH lensing clusters (Mistele et al. 2025, median $1.04$--$1.44\times$, $6.8\times$ tighter than $R_{s,\text{NFW}}$).
4. **Empirical Consistency of Screened Vector–DBI (Model C):** A covariant overdensity screening gate $S(\mathcal{D}) = [1 + (\mathcal{D}/\mathcal{D}_c)^2]^{-1}$ ($\mathcal{D} \equiv \rho_{\text{DBI}}/\rho_{\text{crit}}(z)$) eliminates double-counting, locks X-COP to $M_{\text{DBI}}/M_{\text{bar}}(R_{500}) = 5.339$ ($-0.52\%$ vs. $\mathcal{R}_{4/3}^{\circ}$, $0/12$ negative densities), remains consistent with physical CLASH NFW concentrations ($c_{200c} = 4.07$, $0/20 < 1$), and accommodates the decoupled $3\text{--}9\times 10^{13}\,M_\odot$ cores in the 146-image JWST Bullet Cluster catalog (`Cha et al. 2025`).

---

## Directory Structure

```text
Part_III_Vector_DBI_Clusters_V1.1_Package/
├── 01_manuscript/
│   ├── Part_III_Screened_Vector_DBI_Completion_of_the_TSM_V1.1.tex  # Publication-ready LaTeX source (36 verified refs)
│   └── Part_III_Screened_Vector_DBI_Completion_of_the_TSM_V1.1.pdf  # Compiled 9-page manuscript
├── 02_symbolic_and_class/
│   └── 02_class_scale_separation_audit.py                         # 13-point patched CLASS v3.4.0 sweep (0.100–0.513 meV)
├── 03_cluster_and_lensing_audits/
│   └── 03_master_tables_and_figures.py                            # End-to-end audit of X-COP, CLASH, Euclid DR1, Bullet, SPARC, LVDB, SLACS
├── 04_tables_csv_and_tex/
│   ├── Table1_R43_Redshift_Invariance.csv                         # Manuscript Table 2: R_eff(z) across 0 <= z <= 1089
│   ├── Table2_CLASS_DBI_Sweep.csv                                 # Manuscript Table 1: 13-point CLASS v3.4.0 sweep
│   ├── Table3_XCOP_12_Clusters.csv                                # Manuscript Table 3: X-COP 12-cluster Model C vs. A/B audit
│   ├── Table4_CLASH_20_Clusters.csv                               # Manuscript Table 4: CLASH 20-cluster M(r) NFW & N=16 missing-Mb audit
│   └── Table5_Bullet_Cluster_Cha2025.csv                          # Manuscript Table 5: JWST Bullet Cluster 37-family lensing summary
├── 05_figures/
│   ├── Fig3_CLASS_Acoustic_Scale_Separation.(png|pdf)             # Manuscript Fig. 1
│   ├── Fig1_R43_Redshift_Invariance.(png|pdf)                     # Manuscript Fig. 2
│   ├── Fig2_Universal_Regime_Map.(png|pdf)                        # Manuscript Fig. 3
│   ├── Fig4_XCOP_ModelC_Audit.(png|pdf)                           # Manuscript Fig. 4
│   ├── Fig5_CLASH_Lensing_Audit.(png|pdf)                         # Manuscript Fig. 5
│   └── Fig6_Bullet_Cluster_JWST.(png|pdf)                         # Manuscript Fig. 6
├── README.md
└── SHA256SUMS.txt
```

> **Note on Figure & Table File Mapping:** The CSV and figure filenames in `04_tables_csv_and_tex/` and `05_figures/` reflect the pipeline execution order, which maps 1:1 to the manuscript numbering as listed above (e.g., `Fig3_CLASS_Acoustic_Scale_Separation.png` $\to$ **Fig. 1**, `Table2_CLASS_DBI_Sweep.csv` $\to$ **Table 1**).

---

## Requirements & Reproduction Instructions

### Software Dependencies
- Python $\ge 3.10$ with `numpy`, `scipy`, `astropy`, `matplotlib`, and `sympy`.
- Patched `CLASS v3.4.0` (`classy`) from the companion Part II V11 package (`classy_v3.4.0_ltsm_dbi.patch`) for running `02_class_scale_separation_audit.py`.

### Public Observational Data Archives Used
All observational catalogs analyzed by `03_master_tables_and_figures.py` are publicly available from their respective collaborations:
- **X-COP** ($N = 12$ clusters): Eckert et al. (2019), Ettori et al. (2019), Ghirardini et al. (2019).
- **CLASH** ($N = 20$ lensing clusters): Postman et al. (2012), Umetsu et al. (2016), Mistele et al. (2025, *Open J. Astrophys.* 8, `arXiv:2506.13716`).
- **Bullet Cluster (1E 0657–56)** ($146$ JWST strong-lensing images, $37$ families): Cha et al. (2025, *ApJL* 987, L15, `arXiv:2503.21870`).
- **Euclid DR1 ECLIPSE** ($N = 1{,}095$ Grade-A strong lenses): Nersesian et al. (2026), Lines et al. (2026), DOI `10.5281/zenodo.19654904`.
- **Galactic Anchors:** SPARC (Lelli et al. 2016), LVDB (Pace 2025, `arXiv:2411.07424`), SLACS IX (Auger et al. 2009), MUSE-DARK III (Ciocan et al. 2026, *A&A* 709, L16).

### Running the Pipeline
From the workspace root (`~/ltsm_part3_clusters`):

```bash
# 1. Run the 13-point patched CLASS v3.4.0 acoustic scale-separation sweep (generates Table 1 & Fig. 1)
python3 Part_III_Vector_DBI_Clusters_V1.1_Package/02_symbolic_and_class/02_class_scale_separation_audit.py

# 2. Run the multi-archive cluster & lensing audit (generates Tables 2–5 & Figs. 2–6)
python3 Part_III_Vector_DBI_Clusters_V1.1_Package/03_cluster_and_lensing_audits/03_master_tables_and_figures.py
```

---

## License & Citation

This work is released under the **CC-BY 4.0** (manuscript and data summaries) and **MIT** (analysis scripts) licenses. If you use these scripts or tables, please cite the companion $\Lambda\text{TSM}$ papers and the original observational collaborations listed above.