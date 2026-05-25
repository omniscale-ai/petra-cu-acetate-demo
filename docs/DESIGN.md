# Cu-acetate anchor demo — design doc

Companion demo for §6a of the PETRA Beam Researchers talk
(`../PETRA-Beam-Researchers-Outline.md`).

## Goal

Live-streaming Bayesian linear-combination (LC) fit of in-situ XAS during
thermal decomposition of Cu(II) acetate monohydrate. Audience: PETRA beamline
scientists. Outcome: three-panel figure showing component fractions vs T with
credible bands, posterior over transition temperatures, and automatic
transition flags — plus a fourth "missing reference" honest slide.

## Scope decisions (locked)

1. **Narrative target = Cu-acetate thermal decomposition** (per Wolfgang slide 3).
   HKUST-1 pyrolysis [Folkjær 2022] is *not* the narrative — it is the literature anchor
   that justifies the decomposition pathway and the LCA methodology.
2. **Build both paths** for the figure:
   - **Path B (primary)**: fully synthetic ramp; references from RefXAS @ DESY;
     decomposition schedule informed by HKUST-1 work + Cu-acetate TGA literature.
   - **Path C (bonus)**: digitize 5–10 key XANES scans from Folkjær Fig. 3 via
     WebPlotDigitizer; run identical Larch pipeline; show cross-validation panel.
     *License caveat*: Dalton Trans. is RSC, typically not CC-BY — only reproduce
     numerical traces for analysis, do not redistribute original figures; cite clearly.
3. **Tooling = Larch (xraylarch)**. Use `larch.xafs.lincombo_fit` as the core LCA;
   wrap with bootstrap loop for credible bands. Reason: aligned with what the audience
   already uses → trust > 2 hours saved on a custom solver.

## Anchor references (saved here so they don't get lost)

- **HKUST-1 pyrolysis benchmark** — Folkjær, M. et al. *Pyrolysis of a metal-organic
  framework followed by in situ X-ray absorption spectroscopy, powder diffraction
  and pair distribution function analysis.* Dalton Trans. 2022.
  DOI: [10.1039/D2DT00616B](https://pubs.rsc.org/en/content/articlelanding/2022/DT/D2DT00616B)
  Why kept: nearly identical Cu(II)→Cu(I)→Cu(0) pathway, RT→500 °C, LCA XANES
  for quantitative phase fractions. Use to (a) tare the decomposition schedule,
  (b) bonus cross-validation, (c) cite as published precedent for the method.

- **MCR-ALS caveat / "missing reference" anchor** — Cassinelli, W. H. et al.
  *MCR analysis applied to time-resolved synchrotron XAS monitoring of Cu/alumina
  catalyst activation.* Catalysis Today 2014.
  [Consensus link](https://consensus.app/papers/details/3c53c304107a50dca80d1082c2b77ee3/)
  Why kept: documents that bulk {CuO, Cu₂O, Cu} references give wrong speciation;
  the real intermediate had 2 O at 1.915 Å, recovered only by MCR-ALS. Cite this
  on the honest "missing reference / unknown component" slide.

- **Reference spectra source** — RefXAS @ DAPHNE4NFDI/DESY.
  Paper: [J. Synchrotron Rad. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11371060/)
  Why kept: open, curated, DESY-hosted → politically perfect for a PETRA audience.

- **Tooling** — xraylarch.
  [LCA / PCA / pre-edge fitting docs](https://millenia.cars.aps.anl.gov/xraylarch/xafs/xanes.html)

## Folder layout

```
demo-cu-acetate/
├── README.md           ← this file
├── refs/               ← downloaded reference XANES (μ(E)), one CSV per species
├── code/
│   ├── simulate_ramp.py    ← Path B synthetic time-series generator
│   ├── streaming_lca.py    ← Larch-based streaming LCA + bootstrap
│   ├── digitize_folkjaer.py← Path C: load WebPlotDigitizer CSVs, run same LCA
│   └── make_figures.py     ← three-panel + missing-reference slide
├── figures/            ← final PNG/PDF outputs for the talk
└── notes/              ← schedule derivation, lit pointers, sanity checks
```

## Path B — synthetic ramp (primary)

### Reference library
Five species on a common energy grid (Cu K-edge, 8950–9200 eV, 0.5 eV step):

| # | Species | Source (locked after 2026-05-25 availability check) |
|---|---|---|
| 1 | Cu(II) acetate monohydrate | **FEFF9 from COD CIF** (paddlewheel dimer) + WebPlotDigitizer cross-check from published figure |
| 2 | Cu(II) acetate anhydrous   | **FEFF9 from COD CIF** |
| 3 | CuO                        | SSHADE/FAME (HERFD entry) or RefXAS |
| 4 | Cu₂O                       | RefXAS / SSHADE |
| 5 | Cu(0) foil                 | SSHADE/FAME (transmission entry, confirmed available) |

**Why FEFF for acetates**: 2026-05-25 search of RefXAS, SSHADE/FAME, and
RSC/Wiley SI turned up no openly downloadable measured XANES for Cu(II)-acetate
in either hydration state. Theoretical XANES from known crystal structures is
the cleanest honest substitute; cross-check via digitization of one published
figure (WebPlotDigitizer) catches gross FEFF errors.

Document source, retrieval date, and any processing per species in
`refs/PROVENANCE.md`.

### Schedule (50 → 500 °C, 15 °C/min, 145 s/scan → ~47 scans)
Derived from HKUST-1 transitions [Folkjær 2022] adapted to Cu-acetate TGA literature:
- 50–110 °C: 100% monohydrate
- 110–220 °C: monohydrate → anhydrous (sigmoid)
- 220–290 °C: anhydrous → {Cu₂O, Cu(0)} (sigmoid, branching ratio from Folkjær)
- 290–500 °C: stable {Cu₂O, Cu(0)} mixture
- Optional: small CuO contamination if measured under air

Schedule lives in `code/simulate_ramp.py` as a single typed dict; reviewers can
trivially flip parameters and regenerate.

### Forward model
`μ_obs(E, T_i) = Σ wⱼ(T_i) · μⱼ_ref(E) + noise(E)`
with:
- Poisson-like noise on transmitted intensity (model μt + I0/I)
- Energy jitter ±0.1 eV per scan
- Optional baseline drift (slow linear in E)

### Streaming LCA
- `larch.xafs.lincombo_fit` per incoming scan, constraints: wⱼ ≥ 0, Σwⱼ = 1
- Credible bands via bootstrap (200 resamples on residuals)
- Persisted state: rolling history of (T_i, ŵ, σ_w) — for the transition-posterior panel

### Three panels (deliverable)
1. **w(T) with credible bands vs ground truth** — five colored ribbons, dashed truth lines
2. **Posterior over transition temperatures** — derived from dŵ/dT inflection + bootstrap
3. **Auto-flagged transitions vs ground truth** — table or annotated T-axis ticks

### Fourth slide: "what if a reference is missing"
- Drop one species (say, anhydrous acetate) from the library
- Show residual norm rises specifically in the 110–220 °C window
- LC weights become non-physical (oscillate, hit boundary) → algorithm flags
  "unknown component, fit unreliable in this range"
- Cite Cassinelli 2014 as the real-world version of this failure

## Path C — Folkjær cross-validation (bonus)

- Use WebPlotDigitizer on Folkjær Fig. 3 (XANES traces at 5–10 temperatures during HKUST-1 pyrolysis)
- Save digitized traces as CSV in `refs/folkjaer_digitized/`
- Run identical `streaming_lca.py` pipeline against {Cu(II), Cu₂O, Cu(0)} subset of refs
- Compare extracted w(T) to phase fractions reported in Folkjær Table / Fig
- Slide: "same pipeline, real published data — fractions within X% of authors' values"
- License: numerical extraction for analysis is fair use; do not republish the
  original figure image; cite Folkjær 2022 in figure caption

Risk: if digitization is too noisy or phase fractions don't match within
reasonable error, drop Path C from the talk; keep it as a backup-of-backup slide.

## Time budget (~2.5–3 days)

| Task | Hours |
|---|---|
| 1a. Pull oxide/foil refs from SSHADE/RefXAS | 1.5 |
| 1b. FEFF9 for Cu-acetate (mono + anhydrous), 2-pass sanity check | 3 |
| 1c. WebPlotDigitizer cross-check of one published acetate XANES | 0.5 |
| 2. Read Folkjær SI; extract schedule + grid | 2 |
| 3. `simulate_ramp.py` | 3 |
| 4. `streaming_lca.py` (Larch + bootstrap) | 6 |
| 5. `make_figures.py` (3 panels + missing-ref slide) | 4 |
| 6. Path C: WebPlotDigitizer + cross-val on Folkjær Fig.3 | 3 |
| 7. Slack / sanity checks / write-up | 3 |
| **Total** | **~26 h** |

## Open risks

- **No public measured XANES for Cu(II) acetate (confirmed 2026-05-25)** — locked
  resolution: FEFF9 from COD CIF for both hydration states, clearly labeled in
  caption as theoretical. Cross-check against one digitized published figure.
- **FEFF sensitivity** — XANES is sensitive to muffin-tin radii and self-energy
  choice (Hedin-Lundqvist default). Run two passes with different settings;
  if they disagree by more than the expected sample-to-sample variation, flag in
  the caption rather than picking one silently. Sanity-check against Cassinelli
  2014 (which used Cu-acetate as one of the candidate refs in their MCR-ALS work).
- **Larch streaming API is not designed for "live" use** — workaround: call
  `lincombo_fit` in a loop, persist state ourselves; perfectly fine for a demo.
- **Path C digitization fidelity** — accept failure, drop the slide.
- **Audience pushback "this is just LCA, what's new"** — pre-empt with framing:
  the *novelty is the loop*, not the fit. Live posterior + auto-flag + honest
  missing-reference detection together form the "AI co-pilot" story, not any
  single component.

## Next concrete step

Set up `code/streaming_lca.py` skeleton with a stub forward model and the
Larch lincombo_fit call wired in, runnable end-to-end on dummy data within
the first half-day. Iterate from there.
