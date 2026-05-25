"""Normalize FEFF xmu.dat → flat-normalized μ on common energy grid.

Strategy (standard XAS practice for FEFF):
  1. Find FEFF E0 via max(dμ/dE) in a narrow physical window [8987, 8998].
  2. Compute energy shift ΔE = LITERATURE_E0 - FEFF_E0, apply to E axis.
  3. On the shifted grid, normalize:
     - pre-edge baseline = μ at FEFF's first data point (constant, since
       FEFF doesn't compute below-edge)
     - post-edge plateau = mean μ in [Lit_E0 + 60, Lit_E0 + 200]
     - μ_flat = (μ - pre) / (post - pre)
  4. Interpolate to common grid 8950–9200, 0.5 eV step.
     Below first FEFF point: constant = 0 (true pre-edge by construction).

This aligns chemical shifts to known literature values, gives clean
pre-edge baseline and post-edge plateau, and yields references that
LCA can compare on shape with proper relative E0 offsets.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
E_GRID = np.arange(8950.0, 9200.5, 0.5)
SPECIES = ["monohydrate", "anhydrous", "CuO", "Cu2O", "Cu0_foil"]

LIT_E0 = {
    "monohydrate": 8984.0,
    "anhydrous":   8984.0,
    "CuO":         8984.0,
    "Cu2O":        8981.0,
    "Cu0_foil":    8979.0,
}

E0_SEARCH_WIN = (8987.0, 8998.0)         # window to find FEFF's E0


def find_feff_e0(E: np.ndarray, mu: np.ndarray) -> float:
    mask = (E >= E0_SEARCH_WIN[0]) & (E <= E0_SEARCH_WIN[1])
    dmu = np.gradient(mu[mask], E[mask])
    return float(E[mask][np.argmax(dmu)])


def normalize_one(xmu_path: Path, lit_e0: float) -> tuple[np.ndarray, np.ndarray, dict]:
    data = np.loadtxt(xmu_path, comments="#")
    # cols: omega(=E in eV), e(=rel-to-edge), k, mu, mu0(=atomic background), chi
    E_raw, mu, mu0 = data[:, 0], data[:, 3], data[:, 4]

    feff_e0 = find_feff_e0(E_raw, mu)
    shift = lit_e0 - feff_e0
    E_aligned = E_raw + shift

    # FEFF's mu0 = smooth atomic absorption background.  Use mu0[0] (first
    # point's atomic value) as pre-edge baseline — physically correct, removes
    # the FEFF artefact where mu[0] sits above the true atomic asymptote.
    pre_lvl = float(mu0[0])
    post_win = (lit_e0 + 60, lit_e0 + 200)
    post_mask = (E_aligned >= post_win[0]) & (E_aligned <= post_win[1])
    post_lvl  = mu[post_mask].mean() if post_mask.any() else mu[-1]
    step = post_lvl - pre_lvl
    mu_flat = (mu - pre_lvl) / step

    info = {"feff_e0": feff_e0, "shift": shift, "lit_e0": lit_e0,
            "pre_lvl": pre_lvl, "post_lvl": post_lvl, "step": step}
    return E_aligned, mu_flat, info


def main() -> None:
    print(f"{'species':12s}  {'FEFF E0':>9s}  {'Lit E0':>8s}  {'shift':>7s}  step")
    for spec in SPECIES:
        E_a, mu_flat, info = normalize_one(REPO / "refs" / "feff" / spec / "xmu.dat",
                                           LIT_E0[spec])
        # Below first FEFF point: by construction pre-edge = 0 (since pre=mu[0]→0)
        mu_grid = np.interp(E_GRID, E_a, mu_flat,
                            left=0.0, right=mu_flat[-1])
        out = REPO / "refs" / f"{spec}.csv"
        pd.DataFrame({"energy_eV": E_GRID, "norm": mu_grid}).to_csv(out, index=False)
        print(f"  {spec:12s}  {info['feff_e0']:8.2f}  {info['lit_e0']:7.1f}  "
              f"{info['shift']:+7.2f}  {info['step']:.3f}")


if __name__ == "__main__":
    main()
