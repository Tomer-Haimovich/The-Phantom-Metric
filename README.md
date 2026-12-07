# The Topological Saturation Model (ΛTSM) & Redshift-Dependent RAR

[![Zenodo Part I](https://img.shields.io/badge/Zenodo_Part_I_(V11_Latest)-10.5281%2Fzenodo.23293328-blue.svg)](https://doi.org/10.5281/zenodo.23293328)
[![Zenodo Part II](https://img.shields.io/badge/Zenodo_Part_II_(V11_Latest)-10.5281%2Fzenodo.23077417-blue.svg)](https://doi.org/10.5281/zenodo.23077417)
[![Zenodo Part III](https://img.shields.io/badge/Zenodo_Part_III_(V1.1_Latest)-10.5281%2Fzenodo.24779642-blue.svg)](https://doi.org/10.5281/zenodo.24779642)
[![Zenodo Part IV](https://img.shields.io/badge/Zenodo_Part_IV_(V1.1_Latest)-10.5281%2Fzenodo.24889726-blue.svg)](https://doi.org/10.5281/zenodo.24889726)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0002--1536--1397-A6CE39.svg)](https://orcid.org/0009-0002-1536-1397)
[![Boltzmann Solver](https://img.shields.io/badge/CLASS-v3.4.0_%2B_HyRec2020-success.svg)](https://github.com/lesgourg/class_public)
[![MCMC](https://img.shields.io/badge/Cobaya-5--Run_MCMC_(R--1_%3C0.01)-informational.svg)](https://cobaya.readthedocs.io/)
[![DBI Bound](https://img.shields.io/badge/M__DBI_(95%25_CL)-%3C_0.513_meV-blueviolet.svg)](#2-part-ii-exact-covariant-dbi-cosmology-finite-tension-constraints--5-run-cobaya-mcmc-part_ii_the_topological_saturation_model_v11_package)
[![Python](https://img.shields.io/badge/Python-3.9%2B-yellow.svg)](https://www.python.org/)

**Author:** Tomer Haimovich ([ORCID: 0009-0002-1536-1397](https://orcid.org/0009-0002-1536-1397)) | **Contact:** tomerhaimovich@gmail.com  
**Current Release:** Part I (V11), Part II (V11), Part III (V1.1) & Part IV (V1.1) (December 7, 2026) *(All Zenodo links below use permanent DOIs)*

* **Part I — Galactic Lensing, Disk Kinematics & 3D Dwarf Spheroidals (V11):**  
  *Testing a Cosmologically Anchored, Redshift-Dependent Radial Acceleration Scale Across Strong Lensing, Disk Kinematics, and 3D Dwarf Spheroidals*  
  PDF: [`Part_I_Topological_Saturation_of_Spatial_Metrics_V11.pdf`](./Part_I_Topological_Saturation_of_Spatial_Metrics_V11.pdf) | Package: [`Part_I_Topological_Saturation_of_Spatial_Metrics_Package/`](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/README.md) | Concept DOI: [10.5281/zenodo.23293328](https://doi.org/10.5281/zenodo.23293328)
* **Part II — Exact Covariant DBI Cosmology, Finite-Tension Constraints & Full `Cobaya` MCMC Analysis (V11):**  
  *The Topological Saturation Model (ΛTSM): Exact Covariant DBI Cosmology, Finite-Tension Constraints, and Full Cobaya MCMC Analysis*  
  PDF: [`Part_II_The_Topological_Saturation_Model_V11.pdf`](./Part_II_The_Topological_Saturation_Model_V11.pdf) | Package: [`Part_II_The_Topological_Saturation_Model_V11_Package/`](./Part_II_The_Topological_Saturation_Model_V11_Package/README.md) | Concept DOI: [10.5281/zenodo.23077417](https://doi.org/10.5281/zenodo.23077417) *(includes full 20-file raw MCMC chain archive `Part_II_V11_Raw_MCMC_Chains_Zenodo.tar.gz`)*
* **Part III — Screened Vector–DBI Completion, Acoustic Scale Separation & Galaxy Cluster Audit (V1.1):**  
  *Screened Vector–DBI Completion of the Topological Saturation Model (ΛTSM): Acoustic Scale Separation and Multi-Archive Galaxy Cluster Audit*  
  PDF: [`Part_III_Screened_Vector_DBI_Completion_of_the_TSM_V1.1.pdf`](./Part_III_Vector_DBI_Clusters_V1.1_Package/01_manuscript/Part_III_Screened_Vector_DBI_Completion_of_the_TSM_V1.1.pdf) | Package: [`Part_III_Vector_DBI_Clusters_V1.1_Package/`](./Part_III_Vector_DBI_Clusters_V1.1_Package/README.md) | Concept DOI: [10.5281/zenodo.24779642](https://doi.org/10.5281/zenodo.24779642)
* **Part IV — Five-Sector Covariant EFT Completion, Horndeski Tidal Decoupling & Forward-PDE Cluster Solutions (V1.1):**  
  *Covariant Completion of the Topological Saturation Model (ΛTSM): Horndeski Tidal Decoupling, Galactic Ponderomotive Expulsion, and Forward-PDE Cluster Solutions*  
  PDF: [`Part_IV_Unified_Completion_of_LTSM_V1.1.pdf`](./Part_IV_Unified_Completion_V1.1_Package/Part_IV_Unified_Completion_of_LTSM_V1.1.pdf) | Package: [`Part_IV_Unified_Completion_V1.1_Package/`](./Part_IV_Unified_Completion_V1.1_Package/README.md) | Concept DOI: [10.5281/zenodo.24889726](https://doi.org/10.5281/zenodo.24889726)

---

## Executive Summary

Standard six-parameter ΛCDM cosmology treats the cold dark matter physical density as an unconstrained parameter ($`\omega_{\mathrm{cdm}} = 0.12000 \pm 0.00120`$ in Planck 2018) alongside numerous per-galaxy halo parameters across galactic kinematics and strong-lensing catalogs.

This repository provides the complete, SHA-256-verified reproducibility suites for **Part I (V11)**, **Part II (V11)**, **Part III (V1.1)**, and **Part IV (V1.1)** of the **Topological Saturation Model (ΛTSM)**: a unified 282-line C patch for **`CLASS v3.4.0`** and **`HyRec2020`**, a converged five-run real-likelihood **`Cobaya` MCMC** suite (**Full Planck 2018 including `Commander` low-ℓ $`TT`$ + DESI 2024 DR1 BAO + Pantheon+**), deterministic MAP minimizations, the quasi-static **Screened Vector–DBI** galaxy-cluster audit (Part III), the five-sector **Covariant EFT Completion** resolving Cassini/DE440 Solar System quadrupole ($`Q_2`$), pulsar preferred-frame ($`\alpha_2`$), $`z \approx 1`$ frozen-halo, and forward-PDE cluster obstacles at a single fiducial parameter set (Part IV), standalone Python verification pipelines across **eight independent galactic and cluster archives**, and an interactive Excel workbench.

In the cosmological sector (Part II), Cold Dark Matter is replaced by a minimally coupled, shift-symmetric Horndeski $`G_2(X)`$ **Dirac–Born–Infeld (DBI)** scalar condensate ($`V = 0`$, tension scale $`M_{\mathrm{DBI}}`$). Being strictly barotropic with $`w_{\mathrm{eff}}(a) = [1 + (a_*/a)^6]^{-1/2}`$ and $`c_s^2 = c_a^2 = w_{\mathrm{eff}}^2 = \gamma^{-2}`$, it satisfies exact separate covariant conservation ($`\nabla^\mu T_{\mu\nu} = 0`$) and luminal gravitational-wave propagation ($`c_T = c`$). Postulating a single redshift-invariant partition ansatz, $`\mathcal{R}_{4/3}^{\circ} \equiv \omega_{\mathrm{DBI,asym}}/\omega_b = \frac{16}{3}\left(1 + \frac{1}{16\pi^2}\right) \approx 5.36710706`$, defines a nested five-parameter ($`k = 5`$) saturated limit ($`M_{\mathrm{DBI}} \to 0`$) and a six-parameter ($`k = 6`$) finite-tension extension ($`M_{\mathrm{DBI}} > 0`$). Part III embedded this DBI condensate into a quasi-static **Screened Vector–DBI** parametrization ($`\Psi = \Phi`$, $`c_T = c`$), auditing the galaxy-to-cluster transition across **X-COP**, **CLASH**, and **JWST Bullet Cluster** lensing alongside the five Part I galactic archives (**SLACS**, **Euclid DR1 ECLIPSE**, **MUSE-DARK III**, **SPARC**, and **LVDB**). **Part IV** upgrades that quasi-static parametrization into a five-sector covariant EFT—coupling the gravity–Aether and ponderomotive DBI sectors to a saturating Horndeski Gauss–Bonnet scalar $`\sigma`$, a 3D gradient-barrier Symmetron $`\chi`$, an analytic $`C^\infty`$ logarithmic tracker $`\psi`$, and a capless response $`\mu_M(u)`$—eliminating the $`\mathcal{F}_{QQ}`$ kinetic ghost and $`c_2^{\mathrm{eff}} < 0`$ instability, lowering Saturn's quadrupole to $`Q_2 = 6.39 \times 10^{-28}\,\mathrm{s}^{-2}`$ (8.1× below Cassini/DE440), clearing $`z = 1`$ galactic halos in < 0.15 Gyr at $`M_{\mathrm{DBI}} = 0.300`$ meV, and verifying forward nonlinear PDE cluster solutions on 12/12 X-COP and 20/20 CLASH halos without regressing SPARC, SLACS IX, CMB, or Lyman-α fits.

> **Terminological & Referee Note:** $`\omega_{\mathrm{DBI,asym}}`$ (denoted $`\omega_{\mathrm{phantom}}`$ in Part I, with local energy density $`\rho_\phi`$) represents **neither** a phantom ghost ($`w < -1`$) **nor** particulate dark matter; it denotes the early-universe asymptotic dust density of the ghost-free, causal ($`0 < c_s^2 < 1`$) shift-symmetric DBI condensate. In archived `Cobaya` outputs, the derived column labeled `omega_cdm` stores $`\omega_{\mathrm{DBI,asym}} = \mathcal{R}_{4/3}^{\circ}\omega_b`$ for direct one-to-one comparison with ΛCDM in `GetDist`.

---

## 1. Shared Covariant Action & Cross-Scale Lock

In natural particle-physics units ($`\hbar = c = 1`$), the minimally coupled, shift-symmetric Horndeski $`G_2(X)`$ Einstein–DBI cosmological action of Part II ($`V(\phi) = 0`$, timelike branch $`X \equiv -\frac{1}{2}g^{\mu\nu}\nabla_\mu\phi\nabla_\nu\phi > 0`$) is:

```math
S = \int d^4x \sqrt{-g} \left[ \frac{R - 2\Lambda}{16\pi G} - M_{\mathrm{DBI}}^4\sqrt{1 - \frac{2X}{M_{\mathrm{DBI}}^4}} + M_{\mathrm{DBI}}^4 + \mathcal{L}_m(\psi_m, g_{\mu\nu}) \right]
```

In Part III, this kinetic DBI sector is embedded into a unit-timelike vector–scalar architecture ($`A_\mu A^\mu = -1`$, $`Q \equiv A^\mu\nabla_\mu\phi`$, $`Y \equiv (g^{\mu\nu} + A^\mu A^\nu)\nabla_\mu\phi\nabla_\nu\phi`$, $`\theta \equiv \nabla_\mu A^\mu`$), which reduces identically to the Part II action on FLRW backgrounds and in linear Boltzmann perturbation theory while enforcing $`c_T = c`$ and $`\Psi = \Phi`$. In **Part IV**, algebraic screening closures are replaced by a five-sector covariant EFT,

```math
S = \int d^4x \sqrt{-g} \left[ \mathcal{L}_{\mathrm{grav}+A} + \mathcal{L}_{\mathrm{DBI}} + \mathcal{L}_{\chi} + \mathcal{L}_{\psi} + \mathcal{L}_{\sigma} - \Lambda_0 - \lambda(A_\mu A^\mu + 1) \right] + S_m[g_{\mu\nu}, \psi_m]
```

with bare Aether expansion stiffness $`c_2 = 5.0 \times 10^{-9}`$ ($`c_1 = -c_3 = K_B = 1 \times 10^{-9}`$), decoupling factor $`B(\chi,\sigma) = \exp(-\sigma^2/\sigma_{\max}^2)/[1 + \alpha_B(\chi/\chi_0)^2]`$, capless monotonic response $`\mu_M(u) = u\exp(1.039\,u + 5.774\,u^4)`$, ponderomotive DBI coupling $`g(u) = g_{\max}u^4/(u_0^4 + u^4)`$ with inverted-Symmetron factor $`\Omega(\chi) = \exp(-\chi^2/2M_\chi^2)`$, analytic tracker $`\Theta = \sqrt{\theta^2/9 + \epsilon_{\mathrm{IR}}^2 H_0^2}`$, and saturating Horndeski Gauss–Bonnet coupling $`f(\sigma)\mathcal{G}`$.

Every cross-scale link across Parts I–IV is anchored by the phenomenological partition postulate $`\mathcal{R}_{4/3}^{\circ}`$ (classified explicitly as a falsifiable phenomenological ansatz rather than a first-principles derivation from the DBI action):

| Physical Quantity | Analytical Relation | Value (Baseline / V11 Joint / Part IV Fiducial) | Physical Role & Cross-Scale Synchronization |
| :--- | :--- | :--- | :--- |
| **Partition Ansatz** | $`\mathcal{R}_{4/3}^{\circ} \equiv \frac{\omega_{\mathrm{DBI,asym}}}{\omega_b} = \frac{16}{3}\left(1 + \frac{1}{16\pi^2}\right)`$ | 5.36710706 | Fixes $`\omega_{\mathrm{DBI,asym}}`$ ($`\Delta k = -1`$ a priori; $`\Delta k_{\mathrm{joint}} = -1`$ empirically) |
| **Asymptotic Condensate Density** | $`\omega_{\mathrm{DBI,asym}} = \mathcal{R}_{4/3}^{\circ}\omega_b`$ | 0.120062 (at $`\omega_b = 0.02237`$) | Within +0.052% of Planck 2018 $`\omega_{\mathrm{cdm}}`$; +0.24σ on Planck+Commander MCMC |
| **Exact Barotropic DBI Fluid** | $`u(a) = u_0 a^{-3}`$, $`\gamma(a) = \sqrt{1 + u(a)^2}`$ | $`w_{\mathrm{eff}} = \gamma^{-1}`$, $`c_s^2 = c_a^2 = \gamma^{-2}`$ | Exact $`\nabla^\mu T_{\mu\nu} = 0`$, $`c_T = c`$, zero entropy perturbations ($`\Gamma_\phi \equiv 0`$) |
| **Cosmological Tension Scale** | Linear prior $`M_{\mathrm{DBI}} \in [10^{-4}, 1.2]`$ meV | $`< 0.513`$ meV (95% C.L.); **0.300 meV** (Part IV) | Part IV lowers $`M_{\mathrm{DBI}}`$ from 0.420 to 0.300 meV ($`S_8 = 0.828`$, CMB $`\le 0.0067`$%, linear shear −10.2%) |
| **Galactic Clearing & Screening** | $`\Phi_{\mathrm{eff}} = \Phi_{\mathrm{grav}} + \frac{c^2}{2}g(u)`$; 3D Symmetron $`\chi`$ | $`v_{\mathrm{exp}} = 948`$ km s⁻¹, $`M_\chi/M_P = 2 \times 10^{-3}`$ | Expels cold $`z \le 1`$ galactic halos in < 0.15 Gyr while retaining 93.6–96.6% in clusters (Part IV) |
| **Solar System Tidal Decoupling** | $`f(\sigma)\mathcal{G}`$, $`B_{\mathrm{ODE}} = \exp(-\sigma^2/\sigma_{\max}^2)`$ | $`R_{\mathrm{sc}}(\odot) = 10{,}000`$ AU, $`\eta_{\mathrm{GB}} = 0.25`$ | Lowers Saturn $`Q_2`$ to $`6.39 \times 10^{-28}\,\mathrm{s}^{-2}`$ (8.1× < Cassini) with $`B_{\mathrm{SPARC}} = 1.000000`$ (Part IV) |
| **Background Expansion** | $`\Omega_{m,0} = (\omega_b + \omega_{\mathrm{DBI,asym}} + \omega_\nu)/h^2`$ | $`H_0 = 67.42 \pm 0.12`$ km s⁻¹ Mpc⁻¹ | Joint V11: $`\Omega_{m,0} = 0.3138 \pm 0.0020`$ ($`k=5`$) / $`0.3132 \pm 0.0022`$ ($`k=6`$) |
| **Present-Day & Evolving RAR** | $`a_0(\psi) = \frac{cH_0}{\mathcal{R}_{4/3}^{\circ}}e^{\psi/\mu_0} \to \frac{cH(z)}{\mathcal{R}_{4/3}^{\circ}}`$ | 1.2194 (Part I) / 1.2204 (V11) × 10⁻¹⁰ m s⁻² | Tracked dynamically to $`\le 1.36`$% ($`z \in [0, 3]`$) by analytic $`\psi`$ with $`\rho_\psi/\rho_{\mathrm{crit}} \le 4.3 \times 10^{-13}`$ |

---

## 2. Part II: Exact Covariant DBI Cosmology, Finite-Tension Constraints & 5-Run `Cobaya` MCMC (`Part_II_The_Topological_Saturation_Model_V11_Package`)

Inside [`Part_II_The_Topological_Saturation_Model_V11_Package/`](./Part_II_The_Topological_Saturation_Model_V11_Package/README.md), a self-contained 282-line unified diff ([`classy_v3.4.0_ltsm_dbi.patch`](./Part_II_The_Topological_Saturation_Model_V11_Package/02_class_patch/classy_v3.4.0_ltsm_dbi.patch)) implements the exact kinetic DBI background, linear barotropic perturbations (`use_ppf = _FALSE_`), and `HyRec2020` early-dust recombination correction natively across `include/background.h`, `source/input.c`, `source/background.c`, `source/perturbations.c`, and `external/HyRec2020/wrap_hyrec.c`. When `log10_M_meV` is active, bare particle CDM is reduced to a negligible synchronous-gauge numerical stub ($`\Omega_{0,\mathrm{cdm}} = 10^{-10}`$) and the dark sector evolves through the exact DBI fluid hierarchy; when omitted, the patch is bypassed completely (100% backward compatible).

### A. `CLASS v3.4.0` Numerical Fidelity Audits
* **Noiseless Baseline Benchmark ($`\Sigma m_\nu = 0`$, $`\ell \in [50, 2500]`$):** Undiluted 2 × 2 Wishart $`\Delta\chi^2_W`$ = **0.1440**, binned Knox $`\chi^2`$ = **0.1416** (211 bins, 0.0259 σ/bin), $`R^2_{TT}`$ = **1.000000**, $`R^2_{TE} = R^2_{EE}`$ = **0.999999**, max $`\vert{}\Delta D_\ell^{TT}\vert{}`$ = −1.66 μK² (−0.033% at $`\ell = 270`$), $`\sigma_8 = 0.82329`$ vs. 0.82302 (+0.033%), $`r_s(z_*) = 144.5320`$ Mpc (−0.0110%), and BBN expansion deviation $`\Delta H/H(z = 10^9)`$ = **0.00000%** (global max 0.0217%).
* **Finite-$`M_{\mathrm{DBI}}`$ Saturation Convergence ($`M_{\mathrm{DBI}} = 10^{-3}`$ meV vs. Saturated V11 MAP, $`\Sigma m_\nu = 0.06`$ eV):** Matches to ODE-solver precision ($`10^{-6}`$–$`10^{-14}`$): $`z_{\mathrm{rec}}`$ to $`3.5 \times 10^{-6}`$, $`r_d`$ to $`1.5 \times 10^{-7}`$ Mpc, $`\sigma_8`$ to $`2.6 \times 10^{-7}`$, and $`\Omega_{m,0}`$ to $`2.7 \times 10^{-14}`$, with full joint likelihood $`\Delta\chi^2 = -0.0062`$ across $`M_{\mathrm{DBI}} \in [0.01, 0.10]`$ meV.

### B. Converged Five-Run Real-Likelihood `Cobaya` MCMC & Deterministic MAP Suite ($`\Sigma m_\nu = 0.06`$ eV, $`R - 1 < 0.01`$)

Evaluated against complete **Planck 2018** (`Plik_lite` $`TT+TE+EE`$ + **`Commander` low-ℓ $`TT`$** + `SROLL2` $`EE`$ + CMB lensing, $`N = 651`$), **DESI 2024 (DR1) BAO**, and **Pantheon+ SNe Ia** ($`N = 2,253`$), followed by deterministic MAP minimization (`cobaya-run --minimize`):

| Parameter / Model-Selection Metric | Planck (+Cmd) ΛTSM ($`k=5`$) | Planck (+Cmd) ΛCDM ($`k=6`$) | Joint ΛTSM ($`k=5`$) | Joint ΛCDM ($`k=6`$) | Joint ΛTSM-DBI ($`k=6`$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $`\omega_b \equiv \Omega_b h^2`$ | 0.02235 ± 0.00008 | 0.02238 ± 0.00015 | 0.02230 ± 0.00008 | 0.02247 ± 0.00013 | 0.02229 ± 0.00008 |
| $`\omega_{\mathrm{DBI,asym}}`$ (locked) / $`\omega_{\mathrm{cdm}}`$ (fit) | 0.11997 ± 0.00045 | 0.11968 ± 0.00117 | 0.11967 ± 0.00043 | 0.11849 ± 0.00083 | 0.11965 ± 0.00045 |
| Ratio $`\omega_{\mathrm{dark}} / \omega_b`$ | **5.3671 (locked)** | 5.3483 ± 0.0768 (**+0.24σ**) | **5.3671 (locked)** | 5.2745 ± 0.0562 (**+1.65σ**) | **5.3671 (locked)** |
| $`M_{\mathrm{DBI}}`$ [meV] | $`\to 0`$ (fixed) | — | $`\to 0`$ (fixed) | — | **< 0.513 (95% C.L.)** |
| $`H_0`$ [km s⁻¹ Mpc⁻¹] | **67.33 ± 0.12** | 67.46 ± 0.53 | **67.42 ± 0.12** | 68.00 ± 0.38 | **67.42 ± 0.12** |
| $`\Omega_{m,0}`$ (incl. $`\Sigma m_\nu = 0.06`$ eV) | **0.3154 ± 0.0021** | 0.3137 ± 0.0072 | **0.3138 ± 0.0020** | 0.3063 ± 0.0050 | **0.3132 ± 0.0022** |
| $`\sigma_8`$ (derived) | 0.8134 ± 0.0049 | 0.8128 ± 0.0055 | 0.8132 ± 0.0050 | 0.8107 ± 0.0053 | $`0.807^{+0.008}_{-0.079}`$ |
| $`S_8 \equiv \sigma_8\sqrt{\Omega_{m,0}/0.3}`$ | 0.8340 ± 0.0061 | 0.8311 ± 0.0129 | 0.8316 ± 0.0060 | 0.8191 ± 0.0094 | $`0.825^{+0.010}_{-0.082}`$ |
| Sound Horizon $`r_d`$ [Mpc] | 147.14 ± 0.21 | 147.18 ± 0.27 | 147.28 ± 0.20 | 147.40 ± 0.22 | 147.29 ± 0.21 |
| Derived $`a_0(0)`$ [10⁻¹⁰ m s⁻²] | 1.2187 ± 0.0022 | 1.2212 ± 0.0096 | **1.2204 ± 0.0022** | 1.2309 ± 0.0069 | **1.2205 ± 0.0021** |
| Post-burn Samples / $`R - 1`$ | 22,631 / 0.0096 | 17,638 / 0.0085 | 10,838 / 0.0056 | 17,051 / 0.0039 | 18,439 / 0.0082 |
| MAP $`\chi^2_{\mathrm{MAP}}`$ (`--minimize`) | **1005.13** | 1005.00 | **2429.45** | 2426.98 | **2428.25** |
| $`\Delta\chi^2_{\mathrm{MAP}}`$ vs. ΛCDM ($`k=6`$) | **+0.13** | 0 (Ref.) | **+2.48** | 0 (Ref.) | **+1.27** |
| $`\Delta\mathrm{AIC}`$ / cond. $`\Delta\mathrm{BIC}`$ vs. ΛCDM | **−1.87 / −6.35** | 0 (Ref.) | **+0.48 / −5.24** | 0 (Ref.) | **+1.27 / +1.27** ($`\Delta k = 0`$) |

*Notes:* In Run 5, $`\sigma_8`$ and $`S_8`$ report weighted medians with 68% equal-tailed intervals (one-tail 95% lower bounds $`\sigma_8 > 0.603`$, $`S_8 > 0.616`$; posterior means $`0.774 \pm 0.081`$ and $`0.791 \pm 0.084`$ reflect the linear-$`M_{\mathrm{DBI}}`$ prior volume). Joint MAP breakdown ($`k=5`$ vs. ΛCDM): **CMB −1.15**, **Pantheon+ −1.29**, and **DESI 2024 BAO +4.91**; low-ℓ `Commander` $`TT`$ matches ΛCDM on Planck alone (23.48 vs. 23.43). Comparing Run 5 ($`k=6`$) against saturated $`k=5`$ gives $`\Delta\chi^2_{\mathrm{MAP}} = -1.21`$ (MAP at $`M_{\mathrm{DBI}} = 0.459`$ meV, $`S_8 = 0.715`$; $`\Delta\mathrm{AIC} = +0.79`$, $`\Delta\mathrm{BIC} = +6.51`$), showing full consistency with $`M_{\mathrm{DBI}} = 0`$ while opening an unconstrained late-thawing window ($`M_{\mathrm{DBI}} \approx 0.35`$–0.43 meV) that softens $`S_8`$ into the DES Y3 / KiDS-1000 bands with $`k_J(z = 3\text{--}4) \approx 7.5\text{--}16.3`$ Mpc⁻¹.

### Part II Publication Figures (`./Part_II_The_Topological_Saturation_Model_V11_Package/06_figures/`)

| Fig. 1: Full CMB ($`TT, TE, EE`$) & $`P(k)`$ Audit (`CLASS v3.4.0`, $`\Delta\chi^2_W = 0.1440`$) | Fig. 2: Primordial BBN Expansion Verification ($`z = 0 \to 10^9`$, $`\Delta H/H = 0.00000`$%) |
| :---: | :---: |
| ![Baseline Solver Verification](./Part_II_The_Topological_Saturation_Model_V11_Package/06_figures/fig1_phantom_full_diagnostic.png) | ![BBN Expansion Verification](./Part_II_The_Topological_Saturation_Model_V11_Package/06_figures/fig2_phantom_bbn_expansion_proof.png) |

| Fig. 3: Converged `Cobaya` MCMC Posterior Contours (Full Planck + Commander + DESI + SN) | Fig. 4: Direct Observational Test of the $`\mathcal{R}_{4/3}^{\circ}`$ Partition Lock (`Cobaya`) |
| :---: | :---: |
| ![Cobaya MCMC Corner Plot](./Part_II_The_Topological_Saturation_Model_V11_Package/06_figures/fig3_v11_cmd_full_triangle.png) | ![Partition Lock Test](./Part_II_The_Topological_Saturation_Model_V11_Package/06_figures/fig4_v11_partition_lock.png) |

| Fig. 5: Exact Finite-$`M_{\mathrm{DBI}}`$ Power-Spectrum Suppression & Marginalized ($`M_{\mathrm{DBI}}, S_8`$) Constraints (Run 5) |
| :---: |
| ![Finite-Tension DBI Constraints](./Part_II_The_Topological_Saturation_Model_V11_Package/06_figures/fig5_v11_dbi_constraints.png) |

---

## 3. Part I: Redshift-Dependent RAR Evaluation Across Five Independent Galactic Archives (`Part_I_Topological_Saturation_of_Spatial_Metrics_Package`)

Inside [`Part_I_Topological_Saturation_of_Spatial_Metrics_Package/`](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/README.md), the single cosmologically anchored scale $`a_0(z) = cH(z)/\mathcal{R}_{4/3}^{\circ}`$ ($`a_0(0) = 1.2194 \times 10^{-10}`$ m s⁻²) coupled to $`\nu(y) = [1 - \exp(-\sqrt{y})]^{-1}`$ is evaluated across five independent archives ($`0 \le z \le 1.50`$) without per-galaxy dark-matter halo parameters:

| # | Archive | Sample & Methodology | Verified Version 11 Empirical Result (No Halo Parameters) |
| :---: | :--- | :--- | :--- |
| **1** | **SLACS** (SLACS IX + S4TM) | $`N = 110`$ Grade-A early-type strong lenses; exact LOS geodesic integration, Jaffe ($`\gamma = 2.0`$) profile, $`d_L^2`$-rescaled masses | Dynamic $`a_0(z_d)`$ achieves $`R^2_{1:1}`$ = **0.8103** on SLACS IX ($`N = 70`$, matching the 0.08 dex HST MC noise ceiling 0.8109 ± 0.0388) and **0.8090** combined across $`N = 110`$ (static $`a_0(0)`$: 0.7996 / 0.8068, sum agreement 99.2% / 98.4%), noting IMF sensitivity on lower-dispersion S4TM ($`N = 40`$). |
| **2** | **Euclid DR1 ECLIPSE** | $`N = 1,095`$ Golden Grade-A lenses ($`z_d \in [0.10, 1.50]`$), exact $`\chi(\infty)`$ horizon bound + paired forward MC ($`N_{\mathrm{MC}} = 500`$/scenario, S1–S3 up to 0.20 dex mass & 5% photo-$`z`$ scatter) | Dynamic $`a_0(z_d)`$ reduces geometrically impossible failures vs. static MOND by **−23.1% overall** (29.8% vs. 38.7%) and **−50% at $`z_d \ge 0.70`$** (9.2% vs. 18.8%; 8.1% vs. 16.2%); forward MC confirms a **−31% to −45%** high-$`z`$ reduction ($`> 5\sigma`$ from zero) across S1–S3 while isolating a low-$`z`$ group-scale excess ($`\theta_E \ge 1.3''`$). |
| **3** | **MUSE-DARK III** | $`N = 79`$ intermediate-$`z`$ star-forming disks ($`0.33 < z < 1.44`$; Ciocan et al. 2026) | Fixed $`a_0(z)`$ agrees with self-consistent MOND/RAR modeling at $`z \sim 1`$ ($`2.19^{+0.12}_{-0.10}`$) within **0.4–1.6%** (2.180 at $`z = 1.00`$ / 2.155 at $`z = 0.98`$) and linearized slope (1.212 vs. 1.20 ± 0.10) within **1.0%**; fits 4-bin DC14 evolution with $`\chi^2`$ = **4.37**, $`p`$ = **0.359** (0.10 dex shared calibration prior, vs. $`p < 10^{-6}`$ static). |
| **4** | **SPARC** | $`N = 175`$ late-type spiral galaxies (3,391 points; locked $`\Upsilon_d = 0.50`$, $`\Upsilon_b = 0.70`$, signed $`V_{\mathrm{gas}}`$) | Unscaled $`a_0(0)`$ achieves clean RAR scatter **0.1797 dex** (strict $`Q = 1`$, $`N = 93`$: **0.1558 dex**, bias −0.0090 dex), global $`R^2_{1:1}`$ = **0.9331** clean (0.9324 all), direct-distance BTFR $`R^2_{1:1}`$ = **0.8832** (**0.0547 dex** RMS, outperforming $`cH_0/(2\pi)`$), and relaxed SPS 0.9763 (0.1330 dex). |
| **5** | **LVDB** | $`N = 158`$ 3D dwarf spheroidals & star clusters (Wolf 2010 estimator) | Lowers classical dSph RMS from 0.7246 dex (Newtonian) to **0.1634 dex** (**0.1600 dex** on $`N = 24`$ external 0% MW dSphs; **0.1297 dex** on $`N = 14`$ isolated field dwarfs), with **zero projected axis-ratio trend** ($`\rho = -0.005`$, $`p = 0.98`$; optimal step cutoff $`\eta_c = 1.01`$). |

### Part I Publication Figures (`./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/`)

| Fig. 1: SLACS 110 Strong Lenses ($`R^2_{1:1} = 0.7996`$–0.8103) | Fig. 2: Euclid DR1 ECLIPSE Forward MC Analysis ($`N = 1,095`$, −31% to −45% at high $`z`$) |
| :---: | :---: |
| ![SLACS 110 Lensing](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/SLACS_110_Figure_v5.png) | ![Euclid DR1 ECLIPSE MC Analysis](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/Euclid_ECLIPSE_MC_Uncertainty_Figure.png) |

| Fig. 3: MUSE-DARK III Disk Kinematics ($`0.33 < z < 1.44`$, $`p = 0.359`$) | Fig. 4: SPARC 175 Disks, BTFR & SPS Evaluation ($`R^2_{1:1} = 0.9331`$ / 0.8832) |
| :---: | :---: |
| ![MUSE-DARK III Evolution](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/MUSE_DARK_III_a0z_Figure.png) | ![SPARC Unified Evaluation](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/SPARC_Unified_Figure_v5.png) |

| Fig. 5: LVDB 158 3D Spheroids & Axis-Ratio Test (0.1600 dex RMS) | Fig. 6: Joint $`\nu_k(y)`$ Stiffness Scan & HST 0.08 dex Noise Ceiling |
| :---: | :---: |
| ![LVDB Axis-Ratio Test](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/LVDB_Flattening_Figure_v5.png) | ![SLACS SPARC Stiffness Noise Floor](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/SLACS_SPARC_Stiffness_NoiseFloor_v6.png) |

---

## 4. Part III: Screened Vector–DBI Completion, Acoustic Scale Separation & Galaxy Cluster Audit (`Part_III_Vector_DBI_Clusters_V1.1_Package`)

Inside [`Part_III_Vector_DBI_Clusters_V1.1_Package/`](./Part_III_Vector_DBI_Clusters_V1.1_Package/README.md), the Part II DBI condensate is embedded into a quasi-static unit-timelike vector–scalar parametrization with overdensity screening gate $`S(\mathcal{D}) = [1 + (\mathcal{D}/\mathcal{D}_c)^2]^{-1}`$ ($`\mathcal{D} \equiv \rho_{\mathrm{DBI}}/\rho_{\mathrm{crit}}(z)`$), resolving the relativistic lensing No-Go theorem ($`\Psi = \Phi`$, $`c_T = c`$) and auditing the galaxy-to-cluster transition across eight archives *(superseded dynamically by the five-sector covariant completion in Part IV below)*:

| Audit Pillar | Sample / Solver | Verified Version 1.1 Result |
| :--- | :--- | :--- |
| **Acoustic Scale Separation** | Patched `CLASS v3.4.0` (13-point sweep, $`M_{\mathrm{DBI}} \in [0.100, 0.513]`$ meV) | At sweet spot $`M_{\mathrm{DBI}} = 0.420`$ meV (**$`S_8 = 0.771`$**), galactic perturbations are acoustically erased ($`P_{\mathrm{DBI}}/P_{\Lambda\mathrm{CDM}} = 4.0 \times 10^{-4}`$ at $`k = 1.0\,h\,\mathrm{Mpc}^{-1}`$) while preserving rich clusters (**92.6%** at $`k = 0.15`$) and $`z = 3`$ Lyman-α structure (**99.73%** at $`k = 2.5`$). |
| **Cosmic-Time Invariance of $`\mathcal{R}_{4/3}^{\circ}`$** | SPARC ($`z=0`$), SLACS IX ($`z=0.19`$), MUSE-DARK III ($`z=1.0`$), Planck 2018 ($`z=1089`$) | MUSE-DARK III measures $`\mathcal{R}_{\mathrm{eff}}(1.0) = 5.343 \pm 0.137`$ (−0.44% vs. 5.3671), rejecting static MOND ($`\mathcal{R}(1) = 9.60`$) at **$`> 10\sigma`$**. |
| **X-COP 12 Galaxy Clusters** | Hydrostatic NFW + gas + stellar profiles ($`0.05 \to 1.5\,R_{500}`$, official Ghirardini+2019 4 CC / 8 NCC) | Unscreened additive (Model A) and coupled (Model B) combinations fail with **negative condensate densities in 8/12 clusters at $`R_{500}`$**; Screened Model C eliminates double-counting (0/12 negative) and yields a positive mass-budget reconstruction locked to $`M_{\mathrm{DBI}}/M_{\mathrm{bar}}(R_{500}) = 5.339`$ (**−0.52%** vs. $`\mathcal{R}_{4/3}^{\circ}`$). |
| **CLASH 20 Lensing Clusters** | Weak+strong lensing $`M(r)`$ NFW ($`N = 20`$) & missing-$`M_b`$ ($`N = 16`$) fits ($`0.19 \le z \le 0.69`$, Mistele et al. 2025) | All 20 halos exceed $`\vert{}\Phi\vert{}_{\mathrm{sat}}(z)`$ by **10.3–165.9×** (median 38.1×) with physical $`M(r)`$ NFW concentrations (**$`c_{200c} = 4.07`$**, 0/20 < 1); unscreened RAR requires unseen missing baryons exceeding 100% of the cosmic baryon budget in **8/16–13/16** halos (median **1.04–1.44×**, $`r_s/R_{s,\mathrm{NFW}} = 0.15`$). |
| **JWST Bullet Cluster** | 146 strong-lensing images, 37 families, 6 spec-$`z`$ systems ($`z = 0.296`$, Cha et al. 2025) | Both Main East ($`5.14\text{--}9.07 \times 10^{13}\,M_\odot`$) and Bullet West ($`3.07\text{--}3.11 \times 10^{13}\,M_\odot`$) aperture cores sit 6–10× above $`\vert{}\Phi\vert{}_{\mathrm{sat}}/c^2`$, accommodated by the saturated DBI condensate decoupled from shocked gas. |

### Part III Publication Figures (`./Part_III_Vector_DBI_Clusters_V1.1_Package/05_figures/`)

| Fig. 1: Acoustic Scale Separation (`CLASS v3.4.0`, $`S_8 = 0.771`$) | Fig. 2: Cosmic-Time Invariance of $`\mathcal{R}_{4/3}^{\circ}`$ ($`0 \le z \le 1.0`$, $`> 10\sigma`$) |
| :---: | :---: |
| ![CLASS Acoustic Scale Separation](./Part_III_Vector_DBI_Clusters_V1.1_Package/05_figures/Fig3_CLASS_Acoustic_Scale_Separation.png) | ![R43 Redshift Invariance](./Part_III_Vector_DBI_Clusters_V1.1_Package/05_figures/Fig1_R43_Redshift_Invariance.png) |

| Fig. 3: Universal Regime Map Across 6 Archives & DBI Saturation Wall | Fig. 4: X-COP 12-Cluster Audit (Model C Lock 5.339 vs. Models A & B Failure) |
| :---: | :---: |
| ![Universal Regime Map](./Part_III_Vector_DBI_Clusters_V1.1_Package/05_figures/Fig2_Universal_Regime_Map.png) | ![XCOP Model C Audit](./Part_III_Vector_DBI_Clusters_V1.1_Package/05_figures/Fig4_XCOP_ModelC_Audit.png) |

| Fig. 5: CLASH Lensing Audit (Saturation Wall & Unscreened RAR Missing-Baryon Crisis) | Fig. 6: Bullet Cluster JWST Strong-Lensing Audit (146 Images, Cha+2025) |
| :---: | :---: |
| ![CLASH Lensing Audit](./Part_III_Vector_DBI_Clusters_V1.1_Package/05_figures/Fig5_CLASH_Lensing_Audit.png) | ![Bullet Cluster JWST](./Part_III_Vector_DBI_Clusters_V1.1_Package/05_figures/Fig6_Bullet_Cluster_JWST.png) |

---

## 5. Part IV: Five-Sector Covariant Completion, Horndeski Tidal Decoupling & Forward-PDE Cluster Solutions (`Part_IV_Unified_Completion_V1.1_Package`)

Inside [`Part_IV_Unified_Completion_V1.1_Package/`](./Part_IV_Unified_Completion_V1.1_Package/README.md), all four open obstacles identified in Section 5 of Part III are resolved simultaneously at a single fiducial parameter set ($`K_B = 1 \times 10^{-9}`$, $`c_2 = 5.0 \times 10^{-9}`$, $`M_{\mathrm{DBI}} = 0.300`$ meV, $`R_{\mathrm{sc}}(\odot) = 10{,}000`$ AU, $`\eta_{\mathrm{GB}} = 0.25`$, $`M_\chi/M_P = 2.0 \times 10^{-3}`$, $`g_{\max} = 1.0 \times 10^{-5}`$, $`\alpha_B = 5.0`$), with all 62 manuscript numbers auto-exported from a single shared physics module (`00_common_physics.py`) into `part4_numbers.tex` and explicit covariant Euler–Lagrange variations audited symbolically in Appendix B:

| Verification Pillar | Solver / Benchmark | Verified Version 1.1 Result |
| :--- | :--- | :--- |
| **Perturbative, PPN & Tracker Stability** | `SymPy` symbolic audit + `Radau` ODE ($`z = 10^6 \to 0`$) under exact $`c_1 = -c_3 = K_B`$ | Positive-definite background 4 × 4 scalar kinetic Hessian ($`\mathrm{diag}(\tilde{\gamma}^3\Omega^2, 1, 1, 1) > 0`$), exact $`\Psi = \Phi`$, $`c_T = c_V = c`$, $`c_S^2 = 5.00 \ge 1`$, $`\vert{}\alpha_1\vert{} = 4.00 \times 10^{-9}`$, $`\vert{}\alpha_2\vert{} = 4.00 \times 10^{-10}`$ (**5.0× below pulsar bound**), $`\vert{}G_c/G_N - 1\vert{} = 8.0 \times 10^{-9}`$; analytic $`C^\infty`$ tracker $`\Theta = \sqrt{\theta^2/9 + \epsilon_{\mathrm{IR}}^2 H_0^2}`$ locks $`a_0(z)`$ within **$`\le 1.36`$%** ($`z \in [0, 3]`$, $`\rho_\psi/\rho_{\mathrm{crit}} \le 4.3 \times 10^{-13}`$); Horndeski GB $`\vert{}\Delta G\vert{}/G \le 1.55 \times 10^{-12}`$ at Saturn, $`3.03 \times 10^{-45}`$ at $`10\,M_\odot`$ BH, and binary-pulsar scalar charge $`\alpha_{\mathrm{NS}} \lesssim 2 \times 10^{-11}`$. |
| **Solar System $`Q_2`$ & Horndeski ODE** | Exact spherical ODE ($`N = 1000`$, res. $`3.48 \times 10^{-14}`$) + 3D axisymmetric coupled PDE ($`220 \times 56 \to 320 \times 80`$) | Exact $`B_{\mathrm{ODE}}(r) = \exp[-\sigma(r)^2/\sigma_{\max}^2]`$ lowers Saturn's quadrupole from $`3.79 \times 10^{-24}`$ (729× excluded UV-capped shell) to **$`6.39 \times 10^{-28}\,\mathrm{s}^{-2}`$** (**8.1× below Cassini/DE440 UL95**; 1.51% grid shift; Richardson limit $`6.30 \times 10^{-28}\,\mathrm{s}^{-2}`$; shell-backreaction estimate $`\approx 9.0 \times 10^{-28}\,\mathrm{s}^{-2}`$, 5.8× < UL95), with scalar mass $`M_\sigma/M_\odot \le 2.09 \times 10^{-12}`$, Newtonian Gaia wide binaries ($`B_{\mathrm{ODE}}(3\,\mathrm{kAU}) = 0.00034`$), and unscreened SPARC disks ($`B_{\mathrm{ODE}} = 1.000000`$). |
| **$`z = 1`$ Expulsion & 3D Symmetron Barrier** | 3D Symmetron Schrödinger eigenvalue solver (11 halos) + 1D conservative Rusanov hydrodynamics ($`0 \to 0.5`$ Gyr) | Ponderomotive barrier ($`v_{\mathrm{exp}} = 948`$ km s⁻¹) clears cold NFW halos in **LVDB (0.0004%)**, **SPARC (0.0002%)**, and **$`z = 1`$ MUSE-DARK III (0.0008%**, exp-disk test **0.0008%**) in **< 0.15 Gyr** (vs. 94.63% frozen control), while the 3D Symmetron barrier separates **11/11 halos** and retains **93.6–96.6%** in X-COP clusters. |
| **Forward Nonlinear PDE Cluster Checks** | Coupled 3D Symmetron + $`(\Phi,\varphi)`$ PDE ($`N = 450`$) on X-COP $`M_{\mathrm{FORW}}`$ (12) & CLASH (20) | Self-consistent screening-activation checks: **12/12 X-COP positive** (0/12 negative, RAR leakage **0.026%** at $`R_{500}`$, relative Einasto diagonal $`\chi^2/\mathrm{dof} = 1.134`$ vs. 1.144 in GR, CC median 1.072, RMS 0.0300 dex; raw hydrostatic median $`M_{\mathrm{DBI}}/M_{\mathrm{bar}} = 5.337`$, shifting to **5.74–6.04** for $`b_{\mathrm{HSE}} = 6\text{--}10`$%); **20/20 CLASH condensed** (**+0.027%** at $`R_{500}`$, **+0.313%** at $`R_{200}`$). |
| **Multi-Archive Regression & Shear/DESI** | SPARC (149, $`\sigma_V/V \le 10`$%), SLACS IX (70, forward Abel), patched `CLASS v3.4.0`, linear Limber shear | Preserves **SPARC** (**0.13313 dex** vs. 0.13290 dex, $`\min B = 1.000000`$) and **SLACS IX** ($`R^2(\log M_{\mathrm{Ein}}) = 0.7525`$, max $`\vert{}\Delta\theta_E\vert{} = 2.03`$%), tightens **CMB $`C_\ell^{TT}`$** by 12× to **$`\le 0.0067`$%** ($`100\theta_s = 1.041956`$), keeps **Lyman-α** ($`z=3, k=6`$) at **0.99892**, and cuts linear cosmic-shear suppression at $`\ell = 1000`$ from −47.2% (0.42 meV) to **−10.2%** (0.30 meV; **−3.2%** at 0.25 meV, *Linear check*). |

### Part IV Publication Figures (`./Part_IV_Unified_Completion_V1.1_Package/03_figures_300dpi/`)

| Fig. 1: Analytic $`H(z)`$ Tracker, Exact PPN ($`\alpha_1, \alpha_2`$) & Cherenkov Island, Horndeski GB Bounds | Fig. 2: Exact Horndeski GB Scalar ODE & 3D Coupled-PDE Solar System $`Q_2`$ (8.1× Below Cassini) |
| :---: | :---: |
| ![Stability Tracker PPN](./Part_IV_Unified_Completion_V1.1_Package/03_figures_300dpi/Fig1_Stability_Tracker_PPN.png) | ![Solar System Q2 Decoupling](./Part_IV_Unified_Completion_V1.1_Package/03_figures_300dpi/Fig2_Solar_System_Q2_Decoupling.png) |

| Fig. 3: 3D Symmetron Barrier (11/11) & 1D Hydrodynamic Galactic Expulsion (< 0.15 Gyr) | Fig. 4: Forward Nonlinear PDE Solutions on X-COP $`M_{\mathrm{FORW}}`$ (12) & CLASH (20) |
| :---: | :---: |
| ![Galactic Expulsion Symmetron](./Part_IV_Unified_Completion_V1.1_Package/03_figures_300dpi/Fig3_Galactic_Expulsion_Symmetron.png) | ![Cluster Forward PDE](./Part_IV_Unified_Completion_V1.1_Package/03_figures_300dpi/Fig4_Cluster_Forward_PDE.png) |

| Fig. 5: Multi-Archive Regression Across SPARC (149), SLACS IX (70) & Lensed CMB ($`\le 0.0067`$%) | Fig. 6: Linear Cosmic Shear Bound on $`M_{\mathrm{DBI}}`$ & DESI DR2/DR3 Arbitration ($`\mathcal{R}_{4/3}^{\circ}`$ vs. 16/3) |
| :---: | :---: |
| ![Regression SPARC SLACS CMB](./Part_IV_Unified_Completion_V1.1_Package/03_figures_300dpi/Fig5_Regression_SPARC_SLACS_CMB.png) | ![Cosmology Shear DESI](./Part_IV_Unified_Completion_V1.1_Package/03_figures_300dpi/Fig6_Cosmology_Shear_DESI.png) |

---

## 6. Open Limitations, Falsifiability Criteria & Roadmap Beyond Part IV

All four manuscripts (**Part I V11**, **Part II V11**, **Part III V1.1**, and **Part IV V1.1**) explicitly delineate the remaining theoretical, computational, and observational boundaries:

* **Hubble Tension Unresolved:** Locking $`\omega_{\mathrm{DBI,asym}}/\omega_b = \mathcal{R}_{4/3}^{\circ}`$ pins $`H_0 = 67.42 \pm 0.12`$ km s⁻¹ Mpc⁻¹, maintaining a **5.37σ** tension with SH0ES ($`73.04 \pm 1.04`$).
* **DESI DR2/DR3 Arbitration & Nonlinear Cosmic Shear:** Free ΛCDM on Planck+DESI DR1+Pantheon+ yields $`\omega_{\mathrm{cdm}}/\omega_b = 5.2745 \pm 0.0562`$ (+1.65σ from 5.3671 vs. +1.05σ from bare 16/3). If DESI DR2/DR3 uncertainties tighten by 55% around the DR1 central value ($`\sigma \approx 0.025`$), $`\mathcal{R}_{4/3}^{\circ} = 5.3671`$ will be rejected at 3.66σ while bare 16/3 stays at 2.33σ ($`\Delta\chi^2 \approx 8.0`$ relative preference; direct hypothesis separation is 1.34σ, requiring $`\sigma \le 0.011`$ for a $`> 3\sigma`$ head-to-head split). Full nonlinear halofit/N-body calibration of the DBI+ponderomotive fluid against DES Y3 / KiDS-1000 / Euclid weak lensing remains open (non-detection of shear suppression above 2% at $`\ell \sim 10^3`$ would tighten $`M_{\mathrm{DBI}} \lesssim 0.22`$ meV without altering Part IV galactic or cluster results).
* **EFT Parameter Count, Nonlinear Hamiltonian Audit & Primordial Inflation:** Beyond $`(M_{\mathrm{DBI}}, \mathcal{R})`$, the five-sector EFT of Part IV carries 15 effective constants (9 primary couplings/scales including $`\eta_{\mathrm{GB}}`$ and 6 dimensionless shape/threshold constants) and a Horndeski scale hierarchy ($`\sigma_{\max}/M_P = 2.42 \times 10^{-13}`$), serving as an infrared EFT existence proof awaiting UV simplification. A full nonlinear Hamiltonian constraint audit including inhomogeneous $`(\delta A_\mu, \delta\psi, \delta\sigma)`$ kinetic mixing, 3D metric backreaction across the Oort transition shell ($`\eta_{\mathrm{GB}} = 0.25`$), and post-inflationary relaxation of $`\sigma \to 0`$ remain open.
* **3D Disk Hydrodynamics, Extended Galaxy Lensing & Bullet Cluster Caustics:** 3D rotating-disk simulations are needed to test whether rapid (< 0.15 Gyr) halo expulsion heats fragile disks or dwarfs and to confront the expelled condensate shell at 20–300 kpc with extended galaxy–galaxy weak lensing. Likewise, classical single-stream DBI fluids can form shell-crossing caustics during ~3,000 km s⁻¹ Bullet Cluster mergers, motivating wave/complex-scalar UV regularization in 3D merger simulations.
* **Microphysical Origin of $`\mathcal{R}`$ & Primordial Phase-Transition Partition:** Across Parts I–IV, $`\mathcal{R}`$ remains an empirical input rather than a first-principles derivation. Rather than hinging exclusively on a rigid rational ansatz (16/3 or $`\mathcal{R}_{4/3}^{\circ}`$), Part IV (V1.1) highlights the physically robust interpretation of $`\mathcal{R}_{\mathrm{PT}} \equiv \bar{\rho}_{\mathrm{DBI}}/\bar{\rho}_b \approx 5.25\text{--}5.35`$ as a spatially uniform super-horizon energy partition frozen out during a primordial (pre-BBN) phase transition (evaluating the joint Planck+DESI DR1+Pantheon+ ratio 5.2745 yields $`a_0(z=1.0) = 2.22 \times 10^{-10}\,\mathrm{m\,s}^{-2}`$, squarely within MUSE-DARK III while preserving $`\Delta k_{\mathrm{joint}} = -1`$). Identifying the microscopic freeze-out mechanism remains an open theoretical target.

---

## 7. Reproducibility & Step-by-Step Execution Guide

All observational catalogs, unified `CLASS v3.4.0` C/H source patches, `Cobaya` YAML/MAP outputs, standalone Python verification scripts, synchronized CSV/JSON artifacts, and the interactive Excel workbench (`Phantom_Clean_Master_SLACS_SPARC-v4.xlsx`) are bundled directly inside the four package directories.

### Prerequisites

```bash
pip install numpy scipy pandas matplotlib openpyxl cython cobaya getdist sympy astropy
```

### A. Reproduce Part I Galactic & Strong-Lensing Pipelines (`Part_I_Topological_Saturation_of_Spatial_Metrics_Package`)

```bash
cd Part_I_Topological_Saturation_of_Spatial_Metrics_Package

# 1. SLACS 110 Strong Lenses (Exact LOS, Jaffe profile) -> Fig. 1
python3 SLACS_110_Code_v5.py

# 2. Euclid DR1 ECLIPSE Golden Subsample (N = 1,095, exact chi(inf)) -> Table 2
python3 run_eclipse_golden_test_v2.py

# 3. Euclid DR1 Forward Monte Carlo Uncertainty Analysis (N_MC = 500/scenario, S1-S3) -> Table 3 & Fig. 2
python3 run_eclipse_mc_uncertainty_audit.py

# 4. MUSE-DARK III Intermediate-z Disk Kinematics (N = 79) -> Table 4 & Fig. 3
python3 MUSE_DARK_III_Audit.py

# 5. SPARC 175 Rotation Curves, BTFR & SPS Evaluation -> Table 5 & Fig. 4
python3 SPARC_Unified_Audit_v5.py

# 6. LVDB 158 3D Dwarf Spheroidals & Axis-Ratio Independence Test -> Table 6 & Fig. 5
python3 LVDB_Morphology_Audit_v5.py

# 7. Joint Transition-Stiffness Scan, Dynamic a_0(z_d) SLACS & HST Noise Floor -> Table 7 & Fig. 6
python3 SLACS_SPARC_Stiffness_NoiseFloor_v6.py
```

*(Optional interactive check without Python: open `Phantom_Clean_Master_SLACS_SPARC-v4.xlsx` to toggle `H_0` or `Dyn_a0_z` live across SLACS, Euclid DR1, and SPARC.)*

### B. Reproduce Part II `CLASS v3.4.0` Patch & 5-Run `Cobaya` MCMC Suite (`Part_II_The_Topological_Saturation_Model_V11_Package`)

```bash
# 0. Verify SHA-256 cryptographic integrity of all 59 packaged files
cd Part_II_The_Topological_Saturation_Model_V11_Package
sha256sum -c SHA256SUMS.txt

# 1. Apply the unified 282-line CLASS v3.4.0 + HyRec2020 DBI patch and compile classy
cd /path/to/class_v3.4.0
patch -p1 < /path/to/Part_II_The_Topological_Saturation_Model_V11_Package/02_class_patch/classy_v3.4.0_ltsm_dbi.patch
make clean && make -j4
cd python && python3 setup.py install --user

# 2. Verify classy consistency, noiseless Wishart baseline (dChi^2_W = 0.1440) & BBN proof (dH/H = 0.00000%)
cd /path/to/Part_II_The_Topological_Saturation_Model_V11_Package
python3 05_analysis_and_verification_scripts/00_test_classy_consistency.py
python3 05_analysis_and_verification_scripts/audit_phantom_full.py
python3 05_analysis_and_verification_scripts/phase1_calibrate_and_bbn.py

# 3. Re-run the 5-run Cobaya MCMC + deterministic MAP suite (Full Planck + Commander + DESI + Pantheon+)
bash 03_cobaya_configs/02_run_v11_commander.sh
bash 03_cobaya_configs/05_run_v11_dbi_M.sh

# 4. Run the 13-point finite-M_DBI Boltzmann scan and regenerate master tables & Figs. 3-5
python3 05_analysis_and_verification_scripts/04_dbi_grid_scan.py
python3 05_analysis_and_verification_scripts/06_finalize_v11_master_and_plots.py
```

*(Raw converged MCMC chains for all five runs—20 chain files, 15.7 MB—are archived in `Part_II_V11_Raw_MCMC_Chains_Zenodo.tar.gz` under the Part II Zenodo Concept DOI.)*

### C. Reproduce Part III Screened Vector–DBI & Multi-Archive Cluster Audits (`Part_III_Vector_DBI_Clusters_V1.1_Package`)

```bash
# 0. Verify SHA-256 cryptographic integrity of all 23 packaged files
cd Part_III_Vector_DBI_Clusters_V1.1_Package
sha256sum -c SHA256SUMS.txt

# 1. Run SymPy symbolic verification & Saturn Solar System radial check
python3 02_symbolic_and_class/01_symbolic_vector_dbi_audit.py

# 2. Run the 13-point patched CLASS v3.4.0 acoustic scale-separation sweep (generates Table 1 & Fig. 1)
python3 02_symbolic_and_class/02_class_scale_separation_audit.py

# 3. Run the multi-archive cluster & lensing audit (generates Tables 2-5 & Figs. 2-6)
python3 03_cluster_and_lensing_audits/03_master_tables_and_figures.py
```

### D. Reproduce Part IV Five-Sector Covariant Completion & Forward PDEs (`Part_IV_Unified_Completion_V1.1_Package`)

```bash
# 0. Verify SHA-256 cryptographic integrity of all 36 packaged files
cd Part_IV_Unified_Completion_V1.1_Package
sha256sum -c SHA256SUMS.txt

# 1. Run all six verification & figure-generation scripts (shared module: 00_common_physics.py)
cd 01_scripts
python3 01_symbolic_stability_and_tracker.py
python3 02_solar_3D_quadrupole_weyl_gb.py
python3 03_galactic_expulsion_and_symmetron.py
python3 04_cluster_forward_PDE_XCOP_CLASH.py
python3 05_regression_and_cosmology_DESI.py
python3 06_generate_latex_macros_and_verify.py

# 2. Compile the 11-page LaTeX manuscript (auto-inputs 62 macros from part4_numbers.tex)
cd ../05_manuscript_latex
pdflatex Part_IV_Unified_Completion_of_LTSM_V1.1.tex
pdflatex Part_IV_Unified_Completion_of_LTSM_V1.1.tex
```

---

## Citation

```bibtex
@misc{haimovich2026a,
  author    = {Haimovich, Tomer},
  title     = {Testing a Cosmologically Anchored, Redshift-Dependent
               Radial Acceleration Scale Across Strong Lensing, Disk
               Kinematics, and 3D Dwarf Spheroidals},
  year      = {2026},
  month     = dec,
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.23293328},
  url       = {https://doi.org/10.5281/zenodo.23293328}
}

@misc{haimovich2026tsm,
  author    = {Haimovich, Tomer},
  title     = {The Topological Saturation Model ($\Lambda$TSM): Exact
              Covariant DBI Cosmology, Finite-Tension Constraints,
              and Full Cobaya MCMC Analysis},
  year      = {2026},
  month     = dec,
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.23077417},
  url       = {https://doi.org/10.5281/zenodo.23077417}
}

@misc{haimovich2026part3,
  author    = {Haimovich, Tomer},
  title     = {Screened Vector--DBI Completion of the Topological
              Saturation Model ($\Lambda$TSM): Acoustic Scale
              Separation and Multi-Archive Galaxy Cluster Audit},
  year      = {2026},
  month     = dec,
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24779642},
  url       = {https://doi.org/10.5281/zenodo.24779642}
}

@misc{haimovich2026part4,
  author    = {Haimovich, Tomer},
  title     = {Covariant Completion of the Topological Saturation Model
              ($\Lambda$TSM): Horndeski Tidal Decoupling, Galactic
              Ponderomotive Expulsion, and Forward-PDE Cluster Solutions},
  year      = {2026},
  month     = dec,
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24889726},
  url       = {https://doi.org/10.5281/zenodo.24889726}
}
```
