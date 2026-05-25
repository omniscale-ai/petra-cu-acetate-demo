"""End-to-end skeleton: synthetic Cu-acetate XAS ramp + streaming Larch LCA.

Run: `python streaming_lca.py` — produces figures/skeleton_demo.png and
results.csv in the demo-cu-acetate/ folder. Uses stub gaussian-style
references (NOT real XANES) so the pipeline is verifiable before plugging
in FEFF/RefXAS spectra.

Replace `make_stub_refs()` with real reference loading once available.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from larch import Group
from larch.math import lincombo_fit

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE.parent
REFS_DIR = OUT_DIR / "refs"

# ---------- 1. Energy grid + real FEFF references -----------------------------

E_GRID = np.arange(8950.0, 9200.5, 0.5)  # Cu K-edge window, 0.5 eV step
NOISE_SIGMA = 0.02   # injected gaussian noise — reference floor for residual plots

# Order matters: indexed by SPECIES throughout
SPECIES = ["monohydrate", "anhydrous", "CuO", "Cu2O", "Cu0_foil"]


def load_feff_refs() -> dict[str, Group]:
    """Load FEFF-computed XANES references from refs/<species>.csv.

    Each CSV has columns energy_eV and norm (flat-normalized μ on E_GRID).
    Run code/build_feff_ref.py + code/normalize_refs.py to produce these.
    """
    refs: dict[str, Group] = {}
    for name in SPECIES:
        csv = REFS_DIR / f"{name}.csv"
        if not csv.exists():
            raise FileNotFoundError(
                f"Missing reference {csv} — run build_feff_ref.py + "
                f"normalize_refs.py to produce it."
            )
        df = pd.read_csv(csv)
        # sanity: grid must match
        assert np.allclose(df["energy_eV"].values, E_GRID), \
            f"{name} energy grid mismatch"
        refs[name] = Group(energy=E_GRID.copy(), norm=df["norm"].values.copy())
    return refs


# ---------- 2. Decomposition schedule + synthetic ramp -----------------------

T_START, T_END = 50.0, 500.0           # °C
RAMP_RATE = 15.0                       # °C / min
# Wolfgang's slide 3 quotes 145 s/scan → T_STEP ≈ 36 °C (only ~13 points).
# We densify to T_STEP = 10 °C (~45 points) for a smoother demo, framed
# as a modernised scan rate (Quick-XAS is routine at synchrotrons today).
T_STEP = 10.0                          # °C between scans


def _sigmoid(T: float, T_mid: float, w: float) -> float:
    return 1.0 / (1.0 + np.exp(-(T - T_mid) / w))


def schedule_weights(T: float) -> np.ndarray:
    """Ground-truth w(T) over SPECIES = [monohydrate, anhydrous, CuO, Cu2O, Cu0_foil].

    Schedule informed by HKUST-1 [Folkjær 2022] adapted to Cu-acetate TGA lit.:
      50-110 °C:  monohydrate
      110-220:    -> anhydrous (dehydration)
      220-290:    anhydrous -> {Cu2O, Cu0_foil} (60/40 branching, inert atm.)
      290-500:    stable mixture
    """
    f_dehydr = _sigmoid(T, T_mid=160.0, w=15.0)   # mono -> anhydrous
    f_decomp = _sigmoid(T, T_mid=255.0, w=10.0)   # anhydrous -> products
    branch_Cu2O, branch_Cu0 = 0.6, 0.4

    w = np.zeros(len(SPECIES))
    w[0] = (1 - f_dehydr) * (1 - f_decomp)         # monohydrate
    w[1] = f_dehydr * (1 - f_decomp)               # anhydrous
    w[2] = 0.0                                     # CuO (air only — kept for missing-ref demo)
    w[3] = f_decomp * branch_Cu2O                  # Cu2O
    w[4] = f_decomp * branch_Cu0                   # Cu0_foil
    return w / w.sum()


def simulate_ramp(refs: dict[str, Group], rng: np.random.Generator,
                  noise_sigma: float = NOISE_SIGMA) -> list[tuple[float, np.ndarray, np.ndarray]]:
    """Return list of (T, mu_obs(E), true_w)."""
    R = np.stack([refs[s].norm for s in SPECIES], axis=1)   # (n_E, n_species)
    temps = np.arange(T_START, T_END + 1e-6, T_STEP)
    scans = []
    for T in temps:
        w_true = schedule_weights(T)
        mu = R @ w_true + rng.normal(0.0, noise_sigma, size=len(E_GRID))
        scans.append((float(T), mu, w_true))
    return scans


# ---------- 3. Streaming LCA + bootstrap credible bands ----------------------

@dataclass
class FitResult:
    T: float
    w_mean: np.ndarray
    w_lo: np.ndarray
    w_hi: np.ndarray
    residual_norm: float


def fit_one_scan(mu_obs: np.ndarray, refs: dict[str, Group],
                 fit_species: list[str],
                 n_boot: int = 50,
                 rng: np.random.Generator | None = None) -> FitResult:
    """Larch lincombo_fit over the subset `fit_species` ⊆ refs.keys()."""
    rng = rng or np.random.default_rng(0)
    components = [refs[s] for s in fit_species]
    n = len(fit_species)

    def _fit(mu: np.ndarray) -> np.ndarray:
        tgt = Group(energy=E_GRID.copy(), norm=mu)
        pt = lincombo_fit(
            tgt, components,
            arrayname="norm", xmin=E_GRID[0], xmax=E_GRID[-1],
            sum_to_one=True, minvals=[0.0]*n, maxvals=[1.0]*n,
        )
        return np.array(list(pt.weights.values()))

    w_hat = _fit(mu_obs)
    R_fit = np.stack([refs[s].norm for s in fit_species], axis=1)
    residual = mu_obs - R_fit @ w_hat
    # RMS per energy point — directly comparable to noise σ
    res_norm = float(np.sqrt((residual ** 2).mean()))

    boot_w = np.zeros((n_boot, n))
    for b in range(n_boot):
        boot_w[b] = _fit(mu_obs + rng.choice(residual, size=len(residual), replace=True))

    return FitResult(
        T=0.0,
        w_mean=w_hat,
        w_lo=np.percentile(boot_w, 16, axis=0),
        w_hi=np.percentile(boot_w, 84, axis=0),
        residual_norm=res_norm,
    )


def run_streaming(scans, refs, fit_species: list[str],
                  n_boot=50, seed=0) -> pd.DataFrame:
    """Stream scans through LCA. Ground-truth w (from simulator) is over all
    SPECIES; fit_species can be a strict subset (for missing-reference demo)."""
    rng = np.random.default_rng(seed)
    rows = []
    for i, (T, mu_obs, w_true) in enumerate(scans):
        res = fit_one_scan(mu_obs, refs, fit_species, n_boot=n_boot, rng=rng)
        row = {"T": T, "residual_norm": res.residual_norm}
        for k, s in enumerate(fit_species):
            row[f"w_{s}"]    = res.w_mean[k]
            row[f"wlo_{s}"]  = res.w_lo[k]
            row[f"whi_{s}"]  = res.w_hi[k]
        for k, s in enumerate(SPECIES):
            row[f"wtrue_{s}"] = w_true[k]
        rows.append(row)
        if (i + 1) % 5 == 0 or i + 1 == len(scans):
            print(f"  [{i+1:02d}/{len(scans)}] T={T:6.1f} °C  res={res.residual_norm:.3f}")
    return pd.DataFrame(rows)


# ---------- 4. Minimal 3-panel figure ----------------------------------------

SPECIES_COLOR = {
    "monohydrate": "#1f77b4",   # blue
    "anhydrous":   "#2ca02c",   # green
    "CuO":         "#8c564b",   # brown
    "Cu2O":        "#7f7f7f",   # grey
    "Cu0_foil":    "#17becf",   # cyan
}


def make_figure(df: pd.DataFrame, fit_species: list[str], out_path: Path,
                title_suffix: str = "") -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    ax_w, ax_res = axes

    # truth (all 5 species, dashed)
    for s in SPECIES:
        ax_w.plot(df["T"], df[f"wtrue_{s}"], color=SPECIES_COLOR[s],
                  lw=1.2, ls="--", alpha=0.45)
    # fit (only species in library, solid + band)
    for s in fit_species:
        ax_w.plot(df["T"], df[f"w_{s}"], color=SPECIES_COLOR[s], label=s, lw=2.2)
        ax_w.fill_between(df["T"], df[f"wlo_{s}"], df[f"whi_{s}"],
                          color=SPECIES_COLOR[s], alpha=0.22)

    missing = [s for s in SPECIES if s not in fit_species]
    if missing:
        for s in missing:
            ax_w.plot([], [], color=SPECIES_COLOR[s], lw=1.2, ls="--",
                      label=f"{s} (truth only — not in library)")

    ax_w.set_xlabel("T (°C)")
    ax_w.set_ylabel("weight")
    ax_w.set_title(f"Streaming LCA — solid: fit ±1σ, dashed: truth\n{title_suffix.strip()}"
                   if title_suffix.strip() else
                   "Streaming LCA — solid: fit ±1σ, dashed: ground truth")
    ax_w.legend(loc="upper right", fontsize=8, ncol=2)
    ax_w.set_ylim(-0.05, 1.1)

    ax_res.plot(df["T"], df["residual_norm"], "k-", lw=1.8, label="fit residual")
    ax_res.axhline(NOISE_SIGMA, color="C3", lw=1.2, ls="--",
                   label=f"noise floor σ={NOISE_SIGMA}")
    ax_res.set_xlabel("T (°C)")
    ax_res.set_ylabel("RMS residual per point")
    ax_res.set_title("Fit residual vs T (proxy for 'unknown component')")
    ax_res.legend(loc="best", fontsize=9)
    ax_res.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=140)
    print(f"figure written → {out_path}")


# ---------- 5. Main -----------------------------------------------------------

def main() -> None:
    refs = load_feff_refs()
    print(f"loaded {len(refs)} FEFF references: {list(refs.keys())}")

    rng_sim = np.random.default_rng(42)
    scans = simulate_ramp(refs, rng=rng_sim, noise_sigma=0.02)
    print(f"simulated {len(scans)} scans from {scans[0][0]:.0f} to {scans[-1][0]:.0f} °C")

    print("\n--- Full library (5 refs) ---")
    df_full = run_streaming(scans, refs, fit_species=SPECIES, n_boot=50)
    df_full.to_csv(OUT_DIR / "results_full.csv", index=False)
    make_figure(df_full, SPECIES,
                OUT_DIR / "figures" / "feff_demo_full.png",
                title_suffix="full library (5 refs)")

    print("\n--- Missing-reference variant: anhydrous removed ---")
    fit_species_4 = [s for s in SPECIES if s != "anhydrous"]
    df_miss = run_streaming(scans, refs, fit_species=fit_species_4, n_boot=50)
    df_miss.to_csv(OUT_DIR / "results_missing_anhydrous.csv", index=False)
    make_figure(df_miss, fit_species_4,
                OUT_DIR / "figures" / "feff_demo_missing_anhydrous.png",
                title_suffix="anhydrous removed from library")


if __name__ == "__main__":
    main()
