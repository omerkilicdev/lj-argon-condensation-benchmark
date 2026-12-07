"""Tables of batch LJ01 from results/data/lj01.json: validity summary, alpha_c per energy and window,
alpha_th against the Tsuruta (1999) form, return times, vacuum evaporation and closure.

Usage: python3 analysis/report_lj01.py results/data/lj01.json
"""
from __future__ import annotations

import json
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from compare_tsuruta import TSURUTA, alpha_th_with_error, pooled  # noqa: E402
from ljbench import ENERGY_GRID, WINDOWS_TAU, thermal_average, tsuruta_alpha  # noqa: E402


def main(path: str) -> None:
    R = [r for r in json.load(open(path)) if "error" not in r]
    temps = sorted({r["T"] for r in R if r["mode"] == 1})

    print("## V2 core temperature: pooled per temperature (mode 1 runs)")
    print("| T* | runs | mean dev (%) | sd of run means (%) | expected sd (%) | runs beyond 1 % |")
    print("|---|---|---|---|---|---|")
    for T in temps:
        rs = [r for r in R if r["mode"] == 1 and r["T"] == T]
        d = np.array([r["core_T_dev_percent"] for r in rs])
        nsamp = rs[0]["steps"] / 1000
        n_core = 2016 * 5 / 28  # 5 sigma core of a ~28 sigma slab
        exp = 100 * np.sqrt(2 / (3 * n_core)) / np.sqrt(nsamp)
        print(f"| {T} | {len(rs)} | {d.mean():+.2f} ± {d.std(ddof=1)/np.sqrt(len(d)):.2f} | {d.std(ddof=1):.2f} | {exp:.2f} | {(abs(d) > 1).sum()} |")

    print("\n## alpha_c per energy (pooled seeds), registered window 23.2 tau; Wilson 95 % half-width in brackets")
    print("| T* | " + " | ".join(f"{e:g} kT" for e in ENERGY_GRID) + " | alpha_th | Tsuruta (Eq. 7) | diff |")
    print("|---|" + "---|" * (len(ENERGY_GRID) + 3))
    cells = pooled(R, "23.2tau")
    for T in temps:
        c = cells[T]
        row = []
        for e in ENERGY_GRID:
            k, n = c[e]
            p = k / n
            row.append(f"{p:.3f} [{1.96*np.sqrt(p*(1-p)/n):.3f}]")
        th, sg = alpha_th_with_error(c)
        a, b = TSURUTA[T]
        ref = thermal_average(ENERGY_GRID, tsuruta_alpha(ENERGY_GRID, a, b))
        print(f"| {T} | " + " | ".join(row) + f" | {th:.3f} ± {sg:.3f} | {ref:.3f} | {th-ref:+.3f} |")

    print("\n## Tsuruta form per energy, a[1 - b exp(-e)], for comparison")
    print("| T* | " + " | ".join(f"{e:g} kT" for e in ENERGY_GRID) + " |")
    print("|---|" + "---|" * len(ENERGY_GRID))
    for T in temps:
        a, b = TSURUTA[T]
        print(f"| {T} | " + " | ".join(f"{v:.3f}" for v in tsuruta_alpha(ENERGY_GRID, a, b)) + " |")

    print("\n## alpha_th by return window")
    print("| T* | " + " | ".join(f"{w:g} tau ({w*2.156:.0f} ps)" for w in WINDOWS_TAU) + " | deposits per energy |")
    print("|---|" + "---|" * (len(WINDOWS_TAU) + 1))
    for T in temps:
        vals = []
        for w in WINDOWS_TAU:
            cw = pooled(R, f"{w:g}tau")[T]
            th, sg = alpha_th_with_error(cw)
            vals.append(f"{th:.3f} ± {sg:.3f}")
        n_elig = min(c[1] for c in pooled(R, "23.2tau")[T].values())
        print(f"| {T} | " + " | ".join(vals) + f" | {n_elig} |")

    print("\n## Return times of reflected atoms (tau), pooled over energies: median / 95th percentile / max")
    for T in temps:
        rs = [r for r in R if r["mode"] == 1 and r["T"] == T]
        q = np.array([r["return_time_tau_quantiles"] for r in rs if r["return_time_tau_quantiles"]])
        print(f"- T* = {T}: median of run medians {np.median(q[:,2]):.1f}, 95th {np.median(q[:,3]):.1f}, max {q[:,4].max():.0f}; "
              f"median |vz_out|/|vz_in| {np.median([r['vz_out_over_vz_in_median'] for r in rs if r['vz_out_over_vz_in_median']]):.2f}")

    print("\n## Closed box (mode 2), first quarter discarded")
    print("| T* | seed | rho_far | rho_monomer | T_vapour | far atoms 1st/last quarter | flux ratio |")
    print("|---|---|---|---|---|---|---|")
    closed = {}
    for r in sorted([r for r in R if r["mode"] == 2], key=lambda r: (r["T"], r["tag"])):
        c = r["closed"]
        closed.setdefault(r["T"], []).append(c)
        print(f"| {r['T']} | {r['tag'][-1]} | {c['rho_far']:.5f} | {c['rho_monomer']:.5f} | {c['T_vapour_from_vz2']:.3f} | {c['far_atoms_first_quarter']:.0f} / {c['far_atoms_last_quarter']:.0f} | {c['flux_ratio']:.3f} ± {c['flux_ratio_stat_sigma']:.3f} |")

    print("\n## Vacuum evaporation (mode 0) and closure; emission counted on both faces, area = 2 Lx^2")
    print("Random-neighbour fraction 1 - exp(-rho 4/3 pi 1.5^3): the distance-based monomer split is not usable where it is large.")
    print("| T* | emitted atoms (3 seeds) | of them in clusters | random-pair fraction at rho_v | alpha_e (all atoms / total density) | alpha_th 23.2 tau | closure 23.2 | alpha_th 92.8 tau | closure 92.8 |")
    print("|---|---|---|---|---|---|---|---|---|")
    for T in temps:
        rs = [r for r in R if r["mode"] == 0 and r["T"] == T]
        mono = sum(r["evap"]["monomers"] for r in rs)
        clus = sum(r["evap"]["cluster_atoms"] for r in rs)
        area_t = sum(2 * r["evap"]["area"] * r["evap"]["time_tau"] for r in rs)
        vbar = np.sqrt(8 * T / np.pi)
        rho_t = np.mean([c["rho_far"] for c in closed[T]])
        rnd = 1 - np.exp(-rho_t * 4 / 3 * np.pi * 1.5 ** 3)
        n_all = mono + clus
        ae = n_all / area_t / (rho_t * vbar / 4)
        ae_s = ae * np.sqrt(1 / n_all + (0.05) ** 2)  # counting error plus 5 % for the density (two seeds, filling)
        cells_s = {}
        for w, lab in ((23.2, "s"), (92.8, "l")):
            th, sg = alpha_th_with_error(pooled(R, f"{w:g}tau")[T])
            cells_s[lab] = (th, sg, abs(th - ae) <= 2 * np.hypot(sg, ae_s), th - ae)
        s_, l_ = cells_s["s"], cells_s["l"]
        print(f"| {T} | {n_all} | {clus} | {rnd:.2f} | {ae:.3f} ± {ae_s:.3f} | {s_[0]:.3f} ± {s_[1]:.3f} | {'pass' if s_[2] else 'FAIL'} ({s_[3]:+.3f}) | {l_[0]:.3f} ± {l_[1]:.3f} | {'pass' if l_[2] else 'FAIL'} ({l_[3]:+.3f}) |")
    print("\n## Closure by window: alpha_th(window) - alpha_e, in units of the combined sigma")
    print("| T* | " + " | ".join(f"{w:g} tau" for w in WINDOWS_TAU) + " |")
    print("|---|" + "---|" * len(WINDOWS_TAU))
    for T in temps:
        rs = [r for r in R if r["mode"] == 0 and r["T"] == T]
        n_all = sum(r["evap"]["monomers"] + r["evap"]["cluster_atoms"] for r in rs)
        area_t = sum(2 * r["evap"]["area"] * r["evap"]["time_tau"] for r in rs)
        rho_t = np.mean([c["rho_far"] for c in closed[T]])
        ae = n_all / area_t / (rho_t * np.sqrt(8 * T / np.pi) / 4)
        ae_s = ae * np.sqrt(1 / n_all + 0.05 ** 2)
        row = []
        for w in WINDOWS_TAU:
            th, sg = alpha_th_with_error(pooled(R, f"{w:g}tau")[T])
            row.append(f"{(th - ae) / np.hypot(sg, ae_s):+.1f}")
        print(f"| {T} | " + " | ".join(row) + " |")


if __name__ == "__main__":
    main(sys.argv[1])
