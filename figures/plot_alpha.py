"""README figure 2: condensation and evaporation coefficients against Tsuruta et al. (1999).

Usage: python3 figures/plot_alpha.py results/data/lj01.json figures/alpha_vs_T.png

Plotted from the LJ01 summary JSON with the estimators of analysis/ (nothing is refitted):
  alpha_th at the registered 23.2 tau (50 ps) window and at 92.8 tau (200 ps), flux-weighted (Eq. 7 rule);
  alpha_e from vacuum evaporation, which uses no window (formula of analysis/report_lj01.py, section 4);
  the Tsuruta regression a[1 - b exp(-E_n/kT)] integrated by the same rule, with the P1 pass band of +-0.05.
The values are checked against the tables of results/RESULTS_LJ01.md before drawing.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "analysis"))
from compare_tsuruta import TSURUTA, TOL_P1, alpha_th_with_error, pooled  # noqa: E402
from ljbench import ENERGY_GRID, thermal_average, tsuruta_alpha  # noqa: E402

EPS_K = 119.8
SHORT, LONG = "23.2tau", "92.8tau"
DENSITY_REL_ERR = 0.05  # as in report_lj01.py: two seeds, residual filling
# RESULTS_LJ01.md sections 2 and 4: (alpha_th 23.2 tau, alpha_th 92.8 tau, alpha_e) per T*
PUBLISHED = {0.701: (0.910, 0.839, 0.809), 0.751: (0.865, 0.771, 0.816),
             0.851: (0.779, 0.642, 0.602), 1.002: (0.616, 0.474, 0.460)}

COL_SHORT, COL_LONG, COL_E, COL_REF = "#D55E00", "#0072B2", "#111111", "#8C8C8C"


def alpha_e(runs: list[dict], T: float) -> tuple[float, float]:
    """Vacuum evaporation coefficient: all emitted atoms / (2 Lx^2 t * rho_v vbar / 4)."""
    evap = [r for r in runs if r["mode"] == 0 and r["T"] == T]
    closed = [r["closed"]["rho_far"] for r in runs if r["mode"] == 2 and r["T"] == T]
    n_all = sum(r["evap"]["monomers"] + r["evap"]["cluster_atoms"] for r in evap)
    area_t = sum(2 * r["evap"]["area"] * r["evap"]["time_tau"] for r in evap)
    ae = n_all / area_t / (np.mean(closed) * np.sqrt(8 * T / np.pi) / 4)
    return ae, ae * np.sqrt(1 / n_all + DENSITY_REL_ERR ** 2)


def collect(runs: list[dict]) -> dict[float, dict[str, tuple[float, float]]]:
    temps = sorted({r["T"] for r in runs if r["mode"] == 1})
    short, long_ = pooled(runs, SHORT), pooled(runs, LONG)
    out = {}
    for T in temps:
        out[T] = {"short": alpha_th_with_error(short[T]), "long": alpha_th_with_error(long_[T]),
                  "e": alpha_e(runs, T)}
        got = (out[T]["short"][0], out[T]["long"][0], out[T]["e"][0])
        if not np.allclose(got, PUBLISHED[T], atol=6e-4):
            raise SystemExit(f"T* = {T}: {got} differs from RESULTS_LJ01.md {PUBLISHED[T]}")
    return out


def tsuruta_reference() -> tuple[np.ndarray, np.ndarray]:
    ts = np.array(sorted(TSURUTA))
    return ts, np.array([thermal_average(ENERGY_GRID, tsuruta_alpha(ENERGY_GRID, *TSURUTA[t])) for t in ts])


def draw(data: dict, out: str) -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.linewidth": 0.8,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=200)
    ts, ref = tsuruta_reference()
    ax.fill_between(ts, ref - TOL_P1, ref + TOL_P1, color=COL_REF, alpha=0.15, lw=0,
                    label="pass band of P1–P2 (±0.05)")
    ax.plot(ts, ref, "--", color=COL_REF, lw=1.3, marker="o", ms=4, mfc="white",
            label="Tsuruta et al. 1999 regression (same flux average)")
    T = np.array(sorted(data))
    series = [("short", COL_SHORT, "o", -0.008, r"$\alpha_{\mathrm{th}}$, deposition, 50 ps window (registered)"),
              ("long", COL_LONG, "s", 0.0, r"$\alpha_{\mathrm{th}}$, deposition, 200 ps window"),
              ("e", COL_E, "D", 0.008, r"$\alpha_e$, vacuum evaporation (no window)")]
    for key, col, mk, dx, lab in series:
        y = np.array([data[t][key][0] for t in T])
        e = np.array([data[t][key][1] for t in T])
        filled = key != "e"
        ax.errorbar(T + dx, y, yerr=2 * e, fmt=mk, color=col, mfc=col if filled else "white", mec=col,
                    ms=6, capsize=2.5, lw=1.1, label=lab, zorder=3)
    for t in T:  # the window shift that P5 bounded at 0.03
        ax.annotate("", xy=(t, data[t]["long"][0]), xytext=(t - 0.008, data[t]["short"][0]),
                    arrowprops={"arrowstyle": "->", "color": "#555555", "lw": 0.7, "shrinkA": 4, "shrinkB": 4})
    ax.set_xlabel(r"$T^* = kT/\varepsilon$")
    ax.set_ylabel("condensation / evaporation coefficient")
    ax.set_xlim(0.67, 1.11)
    ax.set_ylim(0.3, 1.02)
    top = ax.secondary_xaxis("top", functions=(lambda x: x * EPS_K, lambda k: k / EPS_K))
    top.set_xlabel("argon temperature (K)")
    ax.legend(frameon=False, fontsize=8.2, loc="lower left")
    ax.text(0.99, 0.98, "error bars: 2σ\narrows: 50 → 200 ps window shift", transform=ax.transAxes,
            ha="right", va="top", fontsize=7.8, color="#555555")
    fig.tight_layout()
    fig.savefig(out, facecolor="white")
    fig.savefig(str(Path(out).with_suffix(".svg")), facecolor="white")


def main(argv: list[str]) -> None:
    runs = [r for r in json.load(open(argv[0])) if "error" not in r]
    data = collect(runs)
    for t, d in data.items():
        print(t, {k: tuple(round(x, 3) for x in v) for k, v in d.items()})
    draw(data, argv[1])


if __name__ == "__main__":
    main(sys.argv[1:])
