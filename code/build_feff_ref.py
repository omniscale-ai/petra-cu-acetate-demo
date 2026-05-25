"""Build a FEFF-computed XANES reference for one species.

Usage:
    python build_feff_ref.py <cif_path> <species_label> [--cluster 8.0]

Outputs:
    refs/feff/<species_label>/feff.inp  (input)
    refs/feff/<species_label>/xmu.dat   (FEFF output)
    refs/<species_label>.csv            (interpolated μ(E) on common grid)

The common energy grid matches code/streaming_lca.py: 8950–9200 eV, 0.5 eV step.
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from larixite import cif2feffinp
from larch.xafs import feff8l

REPO = Path(__file__).resolve().parent.parent
E_GRID = np.arange(8950.0, 9200.5, 0.5)


def _patch_for_xanes(feff_inp: str, fms_radius: float = 6.0,
                     scf_radius: float = 4.0, xkmax: float = 4.0) -> str:
    """Convert larixite's default EXAFS-mode feff.inp to XANES-mode.

    Replaces the EXAFS card with XANES + FMS + SCF, which gives proper
    near-edge structure including pre-edge region.
    """
    out_lines: list[str] = []
    inserted_xanes = False
    for line in feff_inp.splitlines():
        stripped = line.strip()
        if stripped.upper().startswith("EXAFS"):
            # Replace EXAFS with XANES + supporting cards
            out_lines.append(f"XANES     {xkmax:.2f}  0.07  0.0")
            out_lines.append(f"FMS       {fms_radius:.2f}    0")
            out_lines.append(f"SCF       {scf_radius:.2f}    0  30  0.1")
            inserted_xanes = True
        else:
            out_lines.append(line)
    if not inserted_xanes:
        # No EXAFS card to replace — inject XANES before POTENTIALS
        for i, line in enumerate(out_lines):
            if line.strip().upper().startswith("POTENTIALS"):
                out_lines.insert(i, f"XANES     {xkmax:.2f}  0.07  0.0")
                out_lines.insert(i + 1, f"FMS       {fms_radius:.2f}    0")
                out_lines.insert(i + 2, f"SCF       {scf_radius:.2f}    0  30  0.1")
                out_lines.insert(i + 3, "")
                break
    return "\n".join(out_lines) + "\n"


def build_reference(cif_path: Path, species: str, cluster_size: float = 8.0) -> Path:
    work_dir = REPO / "refs" / "feff" / species
    work_dir.mkdir(parents=True, exist_ok=True)

    feff_inp_text = cif2feffinp(
        cif_path.read_text(),
        absorber="Cu",
        edge="K",
        cluster_size=cluster_size,
        version8=True,
        with_h=False,
    )
    feff_inp_text = _patch_for_xanes(feff_inp_text)
    feff_inp_path = work_dir / "feff.inp"
    feff_inp_path.write_text(feff_inp_text)
    print(f"[{species}] feff.inp (XANES-mode) → {feff_inp_path} ({len(feff_inp_text)} chars)")

    print(f"[{species}] running FEFF8L (this may take a minute)...")
    feff8l(feffinp="feff.inp", folder=str(work_dir), verbose=False)

    xmu_path = work_dir / "xmu.dat"
    if not xmu_path.exists():
        raise RuntimeError(f"FEFF did not produce xmu.dat in {work_dir}")
    print(f"[{species}] xmu.dat ready")

    # Parse xmu.dat — column 1 = energy (eV), column 4 = mu (XANES) by convention
    mu_data = np.loadtxt(xmu_path, comments="#")
    e_raw, mu_raw = mu_data[:, 0], mu_data[:, 3]

    # Interpolate to common grid
    mu_interp = np.interp(E_GRID, e_raw, mu_raw, left=mu_raw[0], right=mu_raw[-1])

    out_csv = REPO / "refs" / f"{species}.csv"
    pd.DataFrame({"energy_eV": E_GRID, "norm": mu_interp}).to_csv(out_csv, index=False)
    print(f"[{species}] interpolated reference saved → {out_csv} ({len(E_GRID)} points)")
    return out_csv


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("cif_path")
    parser.add_argument("species")
    parser.add_argument("--cluster", type=float, default=8.0)
    args = parser.parse_args()
    cif_path = Path(args.cif_path).resolve()
    if not cif_path.exists():
        sys.exit(f"CIF not found: {cif_path}")
    build_reference(cif_path, args.species, args.cluster)


if __name__ == "__main__":
    main()
