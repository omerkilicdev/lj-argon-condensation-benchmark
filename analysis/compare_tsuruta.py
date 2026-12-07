"""Compare batch-LJ01 deposition results with the Tsuruta (1999) regression and evaluate the predictions.

Usage: python3 analysis/compare_tsuruta.py results/lj01.json [--window 23.2tau]

Pools the seeds of every (temperature, energy) cell, computes alpha_th by the Eq.-7 rule for each return
window, the Tsuruta reference integrated by the same rule, and prints the P1–P5 verdicts of
protocol/PREDICTIONS_LJ01.md. Verdict logic is fixed by that file; this script only applies it.
"""
from __future__ import annotations

import json
import re
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from ljbench import ENERGY_GRID, WINDOWS_TAU, thermal_average, tsuruta_alpha, wilson  # noqa: E402

TSURUTA = {  # T*: (a, b)   Tsuruta, Tanaka, Masuoka 1999, Table 1
    0.701: (0.971, 0.086), 0.751: (0.935, 0.220), 0.851: (0.923, 0.299), 1.002: (0.750, 0.388), 1.085: (0.685, 0.554)}
TOL_P1, TOL_P4, P5_BAND = 0.05, 0.10, (-0.03, 0.0)


def pooled(runs: list[dict], window: str) -> dict:
    """{T: {en: (captured, eligible)}} summed over seeds."""
    cells: dict[float, dict[float, list[int]]] = {}
    for r in runs:
        if r.get("mode") != 1 or "alpha_c" not in r:
            continue
        a = r["alpha_c"][window]
        c = cells.setdefault(round(r["T"], 3), {}).setdefault(round(r["geom"]["en"], 3), [0, 0])
        c[0] += a["eligible"] - a["returned"]
        c[1] += a["eligible"]
    return cells


def alpha_th_with_error(cell: dict[float, list[int]]) -> tuple[float, float]:
    es = [e for e in ENERGY_GRID if e in cell]
    al = np.array([cell[e][0] / cell[e][1] for e in es])
    ne = np.array([cell[e][1] for e in es])
    th = thermal_average(es, al)
    # linear error propagation: d alpha_th / d alpha_i by finite differences on the interpolation rule
    grad = []
    for i in range(len(es)):
        al2 = al.copy()
        al2[i] += 1e-6
        grad.append((thermal_average(es, al2) - th) / 1e-6)
    var = sum(g * g * a * (1 - a) / n for g, a, n in zip(grad, al, ne))
    return th, float(np.sqrt(var))


def main(argv: list[str]) -> None:
    path = argv[0]
    window = argv[argv.index("--window") + 1] if "--window" in argv else f"{WINDOWS_TAU[2]:g}tau"
    runs = json.load(open(path))
    cells = pooled(runs, window)
    print(f"window {window}")
    print(f"{'T*':>6} {'alpha_th':>9} {'sigma':>6} {'Tsuruta(Eq7)':>13} {'diff':>7}   per-energy alpha_c")
    verdicts = {}
    series = []
    for T in sorted(cells):
        th, sg = alpha_th_with_error(cells[T])
        a, b = TSURUTA[T]
        ref = thermal_average(ENERGY_GRID, tsuruta_alpha(ENERGY_GRID, a, b))
        pe = " ".join(f"{e:g}:{c[0]/c[1]:.3f}" for e, c in sorted(cells[T].items()))
        print(f"{T:6.3f} {th:9.3f} {sg:6.3f} {ref:13.3f} {th-ref:+7.3f}   {pe}")
        series.append((T, th, sg))
        if T == 0.701:
            verdicts["P2"] = abs(th - ref) <= TOL_P1
        else:
            verdicts.setdefault("P1", True)
            verdicts["P1"] &= abs(th - ref) <= TOL_P1
        c025, c3 = cells[T].get(0.25), cells[T].get(3.0)
        if c025 and c3:
            d = c3[0] / c3[1] - c025[0] / c025[1]
            dref = a * b * (np.exp(-0.25) - np.exp(-3.0))
            verdicts.setdefault("P4", True)
            verdicts["P4"] &= (d > 0) and abs(d - dref) <= TOL_P4
    p3 = all(series[i][1] - series[i + 1][1] > 2 * np.hypot(series[i][2], series[i + 1][2]) for i in range(len(series) - 1))
    verdicts["P3"] = p3 and len(series) >= 2
    # P5: window dependence between 23.2 and 92.8 tau
    long_cells = pooled(runs, f"{WINDOWS_TAU[4]:g}tau")
    reg_cells = pooled(runs, f"{WINDOWS_TAU[2]:g}tau")
    p5 = True
    for T in reg_cells:
        if T in long_cells and len(long_cells[T]) == len(ENERGY_GRID):
            d = alpha_th_with_error(long_cells[T])[0] - alpha_th_with_error(reg_cells[T])[0]
            print(f"P5 T*={T}: alpha_th(92.8) - alpha_th(23.2) = {d:+.3f}")
            p5 &= P5_BAND[0] <= d <= P5_BAND[1]
    verdicts["P5"] = p5
    for k in sorted(verdicts):
        print(k, "PASS" if verdicts[k] else "FAIL")


if __name__ == "__main__":
    main(sys.argv[1:])
