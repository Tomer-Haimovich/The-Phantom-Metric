# The Topological Saturation Model (ΛTSM) & Redshift-Dependent RAR

[![Zenodo Part I](https://img.shields.io/badge/Zenodo_Part_I_(V11_Latest)-10.5281%2Fzenodo.23293328-blue.svg)](https://doi.org/10.5281/zenodo.23293328)
[![Zenodo Part II](https://img.shields.io/badge/Zenodo_Part_II_(V11_Latest)-10.5281%2Fzenodo.23077417-blue.svg)](https://doi.org/10.5281/zenodo.23077417)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0002--1536--1397-A6CE39.svg)](https://orcid.org/0009-0002-1536-1397)
[![Boltzmann Solver](https://img.shields.io/badge/CLASS-v3.4.0_%2B_HyRec2020-success.svg)](https://github.com/lesgourg/class_public)
[![MCMC](https://img.shields.io/badge/Cobaya-5--Run_MCMC_(R--1_<0.01)-informational.svg)](https://cobaya.readthedocs.io/)
[![DBI Bound](https://img.shields.io/badge/M__DBI_(95%25_CL)-%3C_0.513_meV-blueviolet.svg)](#2-part-ii-exact-covariant-dbi-cosmology-finite-tension-constraints--5-run-cobaya-mcmc-part_ii_the_topological_saturation_model_v11_package)
[![Python](https://img.shields.io/badge/Python-3.9%2B-yellow.svg)](https://www.python.org/)

**Author:** Tomer Haimovich ([ORCID: 0009-0002-1536-1397](https://orcid.org/0009-0002-1536-1397)) | **Contact:** tomerhaimovich@gmail.com  
**Current Release:** Part I Version 11 & Part II Version 11 (December 2, 2026) *(All Zenodo links below use permanent Concept DOIs that always resolve to the latest release)*

* **Part I — Galactic Lensing, Disk Kinematics & 3D Dwarf Spheroidals (V11):**  
  *Testing a Cosmologically Anchored, Redshift-Dependent Radial Acceleration Scale Across Strong Lensing, Disk Kinematics, and 3D Dwarf Spheroidals*  
  PDF: [`Part_I_Topological_Saturation_of_Spatial_Metrics_V11.pdf`](./Part_I_Topological_Saturation_of_Spatial_Metrics_V11.pdf) | Package: [`Part_I_Topological_Saturation_of_Spatial_Metrics_Package/`](./Part_I_Topological_Saturation_of_Spatial_Metrics_Package/README.md) | Concept DOI: [10.5281/zenodo.23293328](https://doi.org/10.5281/zenodo.23293328)
* **Part II — Exact Covariant DBI Cosmology, Finite-Tension Constraints & Full `Cobaya` MCMC Analysis (V11):**  
  *The Topological Saturation Model (ΛTSM): Exact Covariant DBI Cosmology, Finite-Tension Constraints, and Full Cobaya MCMC Analysis*  
  PDF: [`Part_II_The_Topological_Saturation_Model_V11.pdf`](./Part_II_The_Topological_Saturation_Model_V11.pdf) | Package: [`Part_II_The_Topological_Saturation_Model_V11_Package/`](./Part_II_The_Topological_Saturation_Model_V11_Package/README.md) | Concept DOI: [10.5281/zenodo.23077417](https://doi.org/10.5281/zenodo.23077417) *(includes full 20-file raw MCMC chain archive `Part_II_V11_Raw_MCMC_Chains_Zenodo.tar.gz`)*

---

## Executive Summary

Standard six-parameter ΛCDM cosmology treats the cold dark matter physical density as an unconstrained parameter ($`\omega_{\mathrm{cdm}} = 0.12000 \pm 0.00120`$ in Planck 2018) alongside numerous per-galaxy halo parameters across galactic kinematics and strong-lensing catalogs.

This repository provides the complete, SHA-256-verified reproducibility suites for **Part I (V11)** and **Part II (V11)** of the **Topological Saturation Model (ΛTSM)**: a unified 282-line C patch for **`CLASS v3.4.0`** and **`HyRec2020`**, a converged five-run real-likelihood **`Cobaya` MCMC** suite (**Full Planck 2018 including `Commander` low-ℓ $`TT`$ + DESI 2024 DR1 BAO + Pantheon+**), deterministic MAP minimizations, standalone Python verification pipelines, and an interactive Excel workbench.

In the cosmological sector (Part II), Cold Dark Matter is replaced by a minimally coupled, shift-symmetric Horndeski $`G_2(X)`$ **Dirac–Born–Infeld (DBI)** scalar condensate ($`V = 0`$, tension scale $`M_{\mathrm{DBI}}`$). Being strictly barotropic with $`w_{\mathrm{eff}}(a) = [1 + (a_*/a)^6]^{-1/2}`$ and $`c_s^2 = c_a^2 = w_{\mathrm{eff}}^2 = \gamma^{-2}`$, it satisfies exact separate covariant conservation ($`\nabla^\mu T_{\mu\nu} = 0`$) and luminal gravitational-wave propagation ($`c_T = c`$). Postulating a single redshift-invariant partition ansatz, $`\mathcal{R}_{4/3}^{\circ} \equiv \omega_{\mathrm{DBI,asym}}/\omega_b = \frac{16}{3}\left(1 + \frac{1}{16\pi^2}\right) \approx 5.36710706`$, defines a nested five-parameter ($`k = 5`$) saturated limit ($`M_{\mathrm{DBI}} \to 0`$) and a six-parameter ($`k = 6`$) finite-tension extension ($`M_{\mathrm{DBI}} > 0`$). Anchoring the galactic Radial Acceleration Relation (RAR) scale via $`a_0(z) = cH(z)/\mathcal{R}_{4/3}^{\circ}`$ links linear cosmology directly to **five independent galactic archives** (**SLACS**, **Euclid DR1 ECLIPSE**, **MUSE-DARK III**, **SPARC**, and **LVDB**) without per-galaxy dark-matter halo parameters—retaining a net reduction of one global parameter ($`\Delta k_{\mathrm{joint}} = -1`$) even under a conservative empirical reading of $`\mathcal{R}`$.

> **Terminological & Referee Note:** $`\omega_{\mathrm{DBI,asym}}`$ (denoted $`\omega_{\mathrm{phantom}}`$ in Part I, with local energy density $`\rho_\phi`$) represents **neither** a phantom ghost ($`w < -1`$) **nor** particulate dark matter; it denotes the early-universe asymptotic dust density of the ghost-free, causal ($`0 < c_s^2 < 1`$) shift-symmetric DBI condensate. In archived `Cobaya` outputs, the derived column labeled `omega_cdm` stores $`\omega_{\mathrm{DBI,asym}} = \mathcal{R}_{4/3}^{\circ}\omega_b`$ for direct one-to-one comparison with ΛCDM in `GetDist`.

---

## 1. Shared Covariant Action & Cross-Scale Lock

In natural particle-physics units ($`\hbar = c = 1`$), the minimally coupled, shift-symmetric Horndeski $`G_2(X)`$ Einstein–DBI cosmological action ($`V(\phi) = 0`$, timelike branch $`X \equiv -\frac{1}{2}g^{\mu\nu}\nabla_\mu\phi\nabla_\nu\phi > 0`$) is:

```math
S = \int d^4x \sqrt{-g} \left[ \frac{R - 2\Lambda}{16\pi G} - M_{\mathrm{DBI}}^4\sqrt{1 - \frac{2X}{M_{\mathrm{DBI}}^4}} + M_{\mathrm{DBI}}^4 + \mathcal{L}_m(\psi_m, g_{\mu\nu}) \right]
