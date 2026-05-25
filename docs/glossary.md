# Glossary — PETRA talk Q&A cheat sheet

Acronyms and short definitions for terms used in `PETRA-Beam-Researchers-Slides-v3.md`. Audience-aware: XAS-side and XRD-side beam scientists will know most of these; this is for the speaker's own quick-recall and for non-XAS questions from the floor.

## X-ray techniques

| Term | Full name | One-line definition |
|---|---|---|
| **XAS** | X-ray Absorption Spectroscopy | Method: measure absorption coefficient μ(E) near the absorbing atom's edge (for Cu, K-edge at 8979 eV). Yields oxidation state + local coordination. |
| **XAFS** | X-ray Absorption Fine Structure | Near-synonym for XAS, usually emphasising the whole fine-structure spectrum (XANES + EXAFS together). |
| **XANES** | X-ray Absorption Near-Edge Structure | Near-edge region of XAS, ~±50 eV around edge. Sensitive to **oxidation state** (chemical shift of edge) and **local coordination geometry** (whiteline shape, pre-edge features). What our demo uses. |
| **EXAFS** | Extended X-ray Absorption Fine Structure | Far-edge oscillations, 50–1000 eV above edge. Sensitive to **interatomic distances** and **coordination numbers** via Fourier analysis of χ(k). |
| **XRD** | X-ray Diffraction | Bragg scattering → crystal structure (unit cell, space group, atomic positions). |
| **PXRD / PDF** | Powder XRD / Pair Distribution Function | PXRD: averaged over orientations. PDF: real-space pair distance histogram from total scattering, including amorphous content. |
| **GISAXS / SAXS** | (Grazing-Incidence) Small-Angle X-ray Scattering | Probes nm-scale structures (nanoparticles, thin-film morphology). Complements XAS/XRD for multi-modal studies. |
| **HERFD** | High-Energy-Resolution Fluorescence Detected (XAS) | High-resolution variant of XAS reducing core-hole broadening; sharper features. |

## Edge & spectrum features

| Term | Meaning |
|---|---|
| **E₀ / edge** | Absorption-edge energy — onset of strong absorption when photon energy reaches a core-level binding energy. Used as origin for energy axis. Conventions: max(dμ/dE), half-step (μ_norm = 0.5), 2nd-derivative zero — differ by 2–5 eV for Cu(II) with sharp whitelines. |
| **Whiteline** | Strong post-edge peak from 1s→4p (Cu K-edge) or analogous transitions. Shape varies with local geometry. |
| **Pre-edge** | Weak feature *below* edge, e.g. 1s→3d quadrupole in non-centrosymmetric Cu(II), or 1s→4p_z in linear Cu(I). Strong diagnostic for coordination. |
| **Chemical shift** | Shift of edge position with oxidation state. Cu(0) ≈ 8979, Cu(I) ≈ 8981, Cu(II) ≈ 8984 (literature, half-step). |

## Analysis methods

| Term | Full name | One-line |
|---|---|---|
| **LCA** | Linear Combination Analysis | Fit measured spectrum as Σ wᵢ·μᵢ(E) of known reference spectra; wᵢ ≥ 0, Σwᵢ = 1. Standard way to extract composition fractions. We use `larch.math.lincombo_fit`. |
| **MCR-ALS** | Multivariate Curve Resolution — Alternating Least Squares | Like LCA but the references are *also* extracted from data; no library required. Used by Cassinelli 2014 for Cu/Al₂O₃ to recover an intermediate that wasn't in any bulk library. |
| **PCA** | Principal Component Analysis | Decomposes a set of spectra into principal components; tells you how many independent species are present. |
| **FT-EXAFS** | Fourier Transform of EXAFS χ(k) | Real-space picture of neighbours: peaks at characteristic atom-atom distances. |
| **EIG** | Expected Information Gain | Bayesian metric: how much the next measurement is expected to reduce posterior entropy. Used in adaptive experiment design (Block 1 of the talk). |

## AI / methods

| Term | Meaning |
|---|---|
| **Posterior** | In Bayesian inference: the probability distribution over parameters *given the data*. "Tight posterior" = small uncertainty. |
| **Credible band** | Bayesian analogue of confidence interval — region containing parameter with given probability (e.g. 68%). |
| **Bootstrap** | Resampling method to estimate uncertainty without explicit posterior calculation. We bootstrap residuals to get credible bands. |
| **LLM** | Large Language Model. In our deck: used as "glue and bookkeeping" agent, *not* as the physics reasoner. |
| **MCP** | Model Context Protocol | Anthropic's open protocol for connecting LLM agents to tools/data sources. ARIA pipeline architecture. |
| **JEPA** | Joint-Embedding Predictive Architecture (LeCun) | "World-model" alternative to autoregressive LLMs — predicts in abstract state space. Backup C reference. |

## Software / data sources

| Tool / source | What it is |
|---|---|
| **Larch (xraylarch)** | Open-source Python package for XAS analysis (Athena/Hephaestus successor). Provides `lincombo_fit`, `pre_edge`, FEFF integration. We use 2026.2.0. |
| **larixite** | Python helper: CIF → FEFF input file generator. We use 2026.1.0. |
| **FEFF8L** | Open-source ab-initio XAS calculation code (multiple-scattering theory). Bundled with Larch. We use it for all 5 reference spectra. |
| **FEFF9** | Newer FEFF version, commercial; not used here. |
| **FDMNES** | Alternative XAS calculation code (finite-difference / multiple-scattering); not used here. |
| **COD** | Crystallography Open Database — open CIF repository. Source of our Cu(II) acetate paddlewheel, CuO, Cu₂O, Cu(0) CIFs. |
| **RefXAS** | Open XAS reference-spectra database at DAPHNE4NFDI/DESY. Not used in final demo (we went full-FEFF for cross-source consistency), but mentioned for credibility. |
| **SSHADE/FAME** | Equivalent open XAS reference database at ESRF (French beamlines BM30/BM16). |
| **WebPlotDigitizer** | Web tool for extracting data points from published figure images. |

## Experiments and projects

| Name | Description |
|---|---|
| **AGIPD** | Adaptive Gain Integrating Pixel Detector — DESY-built 4.5 MHz X-ray imager at EuXFEL. Subject of our digital-twin project (Slide 3). |
| **SHiP** | Search for Hidden Particles — fixed-target experiment at CERN SPS. Our SST (Spectrometer Straw Tracker) co-design project (Slide 4). |
| **ARIA (UK)** | Advanced Research + Invention Agency — UK research-funding body. Funds our neuromorphic-Si AI Scientist programme (Slide 5). |
| **HKUST-1** | Hong Kong University of Science & Technology MOF — Cu-BTC (Cu₃(BTC)₂) metal-organic framework. Folkjær 2022 used it as a model system for Cu(II)→Cu(I)→Cu(0) pyrolysis followed by in-situ XAS. We borrow its decomposition schedule. |
| **PAOA** | Probabilistic Approximate Optimization Algorithm | Stochastic-bit-based optimisation algorithm running on FPGA p-computers (Abdelrahman 2025). Backup C context. |

## Common Cu chemistry shorthand

| Notation | Meaning |
|---|---|
| **Cu(0) / Cu⁰** | Metallic copper, oxidation state 0 |
| **Cu(I) / Cu⁺** | Cuprous, in Cu₂O |
| **Cu(II) / Cu²⁺** | Cupric, in CuO and Cu(II)-acetate |
| **Cu(CH₃COO)₂·2H₂O** | Cu(II) acetate monohydrate — paddlewheel dimer Cu₂(OAc)₄(H₂O)₂ |
| **Paddlewheel** | Common Cu(II)-carboxylate structural motif: two Cu atoms bridged by 4 carboxylate ligands, with optional axial water |

## Catalysis terms (for Wolfgang's email reference)

| Term | Meaning |
|---|---|
| **Selectivity** | Fraction of desired product among all products |
| **Yield** | Total amount of desired product formed |
| **TOF** | Turnover Frequency — number of reactant molecules converted per active site per second |
| **Operando / in-situ** | Measurement *while* the reaction is happening (operando = under realistic conditions; in-situ = under reaction-like conditions) |
| **Rational design** | Catalyst design based on understanding structure-function relationship (vs. empirical / "alchemy" screening) |
