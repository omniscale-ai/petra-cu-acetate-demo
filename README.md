# petra-cu-acetate-demo

> **Live composition tracking of Cu(II)-acetate thermal decomposition via streaming Bayesian LCA of in-situ XAS**
> Companion code + figures for the talk *"Closing the Loop at the Beamline"* (PETRA, May 2026).

This demo shows an **AI co-pilot architecture for in-situ XAS** end-to-end on a synthetic Cu(II)-acetate thermal-decomposition ramp (50 → 500 °C). It reconstructs the composition trajectory *live, not post-mortem*, and flags when the reference library is incomplete by monitoring the fit residual against the noise floor.

The pipeline is built from standard XAS tooling — **FEFF8L + Larch + `larixite`** — so it is reproducible on any laptop in ~10 minutes of install + 5 minutes of run.

## What's inside

| | |
|---|---|
| **5 reference XANES** computed by FEFF8L from open CIFs (COD): Cu(II) acetate monohydrate (paddlewheel, `COD 2108330`), anhydrous variant (H₂O removed via `pymatgen`), CuO (`1011148`, Tenorite), Cu₂O (`1010963`, Cuprite), Cu(0) foil (`9008468`). | E₀-aligned to literature within ±0.5 eV. |
| **Synthetic XAS ramp** | 50 → 500 °C at 15 °C/min, 46 scans, σ_noise = 0.02. Schedule informed by Folkjær et al., *Dalton Trans.* 2022 (HKUST-1 pyrolysis, same Cu(II)→Cu₂O→Cu(0) chemistry). |
| **Streaming Bayesian LCA** | `larch.math.lincombo_fit` per scan; non-negative weights summing to 1; 50-resample residual bootstrap for credible bands. |
| **Missing-reference variant** | Re-runs the fit with `anhydrous` removed from the library; the residual climbs from 0.020 (noise floor) to 0.047 (2.4× noise floor) *specifically* in the 150–270 °C window. The loop flags incomplete library without being told. |

See `docs/DESIGN.md` for the full design rationale and `docs/glossary.md` for a Q&A cheat sheet on XAS / LCA / FEFF terminology.

## Quick start

```bash
# 1. Create the environment (micromamba shown; conda/mamba work identically)
micromamba create -n cu-demo python=3.11
micromamba activate cu-demo
micromamba install -c conda-forge numpy scipy matplotlib pandas pip
pip install xraylarch  # brings larixite, FEFF8L, pymatgen

# 2. (Optional) Regenerate FEFF references from CIFs
python code/build_feff_ref.py refs/cif/cu_acetate_monohydrate.cif monohydrate
python code/build_feff_ref.py refs/cif/cu_acetate_anhydrous.cif    anhydrous
python code/build_feff_ref.py refs/cif/CuO.cif                     CuO
python code/build_feff_ref.py refs/cif/Cu2O.cif                    Cu2O
python code/build_feff_ref.py refs/cif/Cu0_foil.cif                Cu0_foil
python code/normalize_refs.py     # E₀-align + post-edge normalise → refs/*.csv

# 3. (Optional) QC the reference library
python code/qc_full.py            # E₀, cosine matrix, overlay figure

# 4. Run the demo (uses refs/*.csv already shipped; ~5 min)
python code/streaming_lca.py
# → figures/feff_demo_full.png             (full-library run)
# → figures/feff_demo_missing_anhydrous.png (missing-anhydrous variant)
```

## Headline results

**Full library** — composition trajectory recovered with tight credible bands, residual at noise floor across the whole ramp:

![Full library demo](figures/feff_demo_full.png)

**Missing anhydrous** — residual spikes to 2.4× noise floor *only* in the dehydration window where the missing species lives:

![Missing reference demo](figures/feff_demo_missing_anhydrous.png)

## File layout

```
petra-cu-acetate-demo/
├── code/                   4 Python scripts (build, normalize, qc, streaming)
├── refs/
│   ├── cif/                5 CIFs (4 from COD + 1 derived by H₂O removal)
│   ├── feff/<species>/     feff.inp per species (FEFF outputs gitignored)
│   └── *.csv               5 normalised reference μ(E) on common grid
├── figures/                7 production figures (demo results + QC + slide aids)
├── docs/
│   ├── DESIGN.md           full design doc, sourcing decisions, risks
│   └── glossary.md         XAS / LCA / FEFF / Cu-chemistry cheat sheet
├── environment.yml
└── README.md               (this file)
```

## Honest scope

This is a **methods demo on synthetic data**, not a measurement claim. The simulator and the fit share the same FEFF8L references, so the systematic calibration error cancels and the fit reaches noise floor. On real measured data you would calibrate FEFF E₀ to a measured Cu foil and accept a slightly higher residual baseline. The *architecture* (streaming LCA + residual-flag + future mechanism-comparison extension) carries over unchanged.

## References

- **Folkjær, M. et al.** *Pyrolysis of a metal-organic framework followed by in situ X-ray absorption spectroscopy.* Dalton Trans. 2022. [DOI 10.1039/D2DT00616B](https://pubs.rsc.org/en/content/articlelanding/2022/DT/D2DT00616B). Published precedent for the method on HKUST-1 (same Cu(II) → Cu₂O → Cu(0) chemistry).
- **Cassinelli, W. H. et al.** *MCR-ALS on time-resolved Quick-XAS of Cu/Al₂O₃ activation.* Catal. Today 2014. Real-world example of LCA failure when the reference library is incomplete.
- **Larch / xraylarch** — Newville, M. et al. [millenia.cars.aps.anl.gov/xraylarch](https://millenia.cars.aps.anl.gov/xraylarch/).
- **FEFF** — Rehr, J. J. et al. *Parameter-free calculations of X-ray spectra with FEFF9.* Phys. Chem. Chem. Phys. 12, 5503 (2010).
- **CIF sources** — Crystallography Open Database: [2108330](http://www.crystallography.net/cod/2108330.html), [1011148](http://www.crystallography.net/cod/1011148.html), [1010963](http://www.crystallography.net/cod/1010963.html), [9008468](http://www.crystallography.net/cod/9008468.html).

## License

MIT (see `LICENSE`).

## Contact

**Andrey Ustyuzhanin** · Constructor Knowledge Labs · AI for Science Group
`andrey.ustyuzhanin@constructor.org`
