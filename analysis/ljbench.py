"""Condensation / evaporation coefficients of a Lennard-Jones slab from the in.lj runs.

Usage:  python3 analysis/ljbench.py <runs_dir> [glob_pattern] [--json out.json]

Per run the script reads <tag>.log (GEOM line, thermo) and <tag>.vap (dump of the vapour region) and
returns, by mode:
  bookkeeping (modes 0, 1, 3)  atoms_end - atoms_0 + removed_top + removed_bottom == 0 exactly
  mode 3 (mirror wall)         every deposited atom returns: alpha_c = 0 exactly, |vz_out| = |vz_in|
  mode 1 (condensation)        deposited atom k (id N0 + k) is inserted every ${every} steps; it returns when
                               first seen moving up above zdep + 1 sigma; alpha_c(tau) = 1 - returned/eligible
                               for a scan of return windows tau; Wilson 95 % intervals; return-time quantiles
  mode 0 (vacuum evaporation)  outgoing slab atoms beyond the counting planes, clustered (single linkage, 1.5 sigma)
  mode 2 (closed box)          vapour number density beyond the counting planes, and the one-way crossing
                               flux at the top counting plane against the Maxwell flux n vbar / 4
All quantities are in reduced units; the GEOM line carries tau_ps for conversion.
"""
from __future__ import annotations

import glob
import json
import sys
from collections import Counter
from dataclasses import dataclass
from typing import Iterator

import numpy as np

WINDOWS_TAU = (4.64, 9.28, 23.2, 46.4, 92.8)  # 10, 20, 50, 100, 200 ps for argon
ENERGY_GRID = (0.25, 0.5, 1.0, 2.0, 3.0)
RETURN_HEIGHT = 1.0      # sigma above the deposition plane
CLUSTER_LINK = 1.5       # sigma


@dataclass(frozen=True)
class Geom:
    """The GEOM line of a run: geometry and run parameters."""
    values: dict

    def __getitem__(self, key: str) -> float:
        return self.values[key]

    def get(self, key: str, default=None):
        return self.values.get(key, default)


def frames(path: str) -> Iterator[tuple[int, np.ndarray]]:
    """Yield (step, array[id x y z vz]) per frame of a LAMMPS custom dump."""
    step, rows, state = None, [], None
    with open(path) as fh:
        for line in fh:
            if line.startswith("ITEM: TIMESTEP"):
                if step is not None:
                    yield step, np.array(rows, float).reshape(-1, 5)
                rows, state = [], "t"
            elif line.startswith("ITEM: ATOMS"):
                state = "a"
            elif line.startswith("ITEM"):
                state = None
            elif state == "t":
                step, state = int(line), None
            elif state == "a":
                rows.append(line.split())
    if step is not None:
        yield step, np.array(rows, float).reshape(-1, 5)


def read_log(path: str) -> tuple[Geom, int, np.ndarray, list[str]]:
    """GEOM line, number of created atoms, production thermo table and its column names."""
    geom, n0, thermo, cols, names, prod = {}, 0, [], None, [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("GEOM"):
                t = line.split()[1:]
                geom = {t[i]: float(t[i + 1]) for i in range(0, len(t), 2)}
                prod = True
            elif line.startswith("Created") and "atoms" in line and n0 == 0:
                n0 = int(line.split()[1])
            elif prod and line.strip().startswith("Step"):
                cols = line.split()
                names = cols
            elif prod and cols and len(line.split()) == len(cols) and line.split()[0].isdigit():
                thermo.append([float(x) for x in line.split()])
            elif line.startswith("Loop time"):
                cols = None
    if not geom:
        raise ValueError(f"{path}: no GEOM line (run did not reach production)")
    return Geom(geom), n0, np.array(thermo), names


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Wilson 95 % interval for k successes in n trials."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (float(c - h), float(c + h))


def clusters(out: np.ndarray, box: float, link: float = CLUSTER_LINK) -> list[tuple[int, ...]]:
    """Single-linkage clusters among the rows of one frame (periodic in x, y); tuples of ids."""
    n = len(out)
    if n == 0:
        return []
    d = out[:, None, 1:4] - out[None, :, 1:4]
    d[..., :2] -= box * np.rint(d[..., :2] / box)
    adj = np.sqrt((d ** 2).sum(-1)) < link
    lab = -np.ones(n, int)
    c = 0
    for i in range(n):
        if lab[i] >= 0:
            continue
        stack, lab[i] = [i], c
        while stack:
            j = stack.pop()
            for k in np.where(adj[j] & (lab < 0))[0]:
                lab[k] = c
                stack.append(k)
        c += 1
    return [tuple(sorted(out[lab == q, 0].astype(int))) for q in range(c)]


def thermal_average(energies, alphas, alpha_inf: float = 1.0, e_inf: float = 5.0) -> float:
    """Flux-weighted average  int alpha(e) e^-e de  with linear interpolation between grid points,
    alpha(0) = alpha(e_0), and alpha = alpha_inf beyond e_inf (Eq. 7 of the sodium paper)."""
    e = np.concatenate([[0.0], np.asarray(energies, float), [e_inf]])
    a = np.concatenate([[alphas[0]], np.asarray(alphas, float), [alpha_inf]])
    total = 0.0
    for i in range(len(e) - 1):
        e0, e1, a0, a1 = e[i], e[i + 1], a[i], a[i + 1]
        if e1 == e0:
            continue
        s = (a1 - a0) / (e1 - e0)
        # int (a0 + s (x - e0)) e^-x dx from e0 to e1
        f = lambda x: -(a0 + s * (x - e0) + s) * np.exp(-x)
        total += f(e1) - f(e0)
    total += alpha_inf * np.exp(-e_inf)
    return float(total)


def tsuruta_alpha(e_over_kt, a: float, b: float) -> np.ndarray:
    """Regression form of Tsuruta, Tanaka & Masuoka (1999), Eq. 2: alpha_c = a [1 - b exp(-E_n/kT)]."""
    return a * (1.0 - b * np.exp(-np.asarray(e_over_kt, float)))


def analyse_deposition(g: Geom, n0: int, steps: int, vap: str) -> dict:
    """Mode 1 and 3: return times and alpha_c for the window scan."""
    dt, tau_ps = g["dt"], g.get("tau_ps", float("nan"))
    zref = g["zdep"] + RETURN_HEIGHT
    vn = np.sqrt(2.0 * g["en"] * g["T"] / g.get("mass", 1.0))
    t_in, t_ret, vout = {}, {}, {}
    for step, a in frames(vap):
        if not len(a):
            continue
        dep = a[a[:, 0] > n0]
        for r in dep:
            i = int(r[0])
            t_in.setdefault(i, step)
            if i in t_ret:
                continue
            if r[4] > 0 and r[3] > zref:
                t_ret[i], vout[i] = step, r[4]
    ids = sorted(t_in)
    dts = np.array([(t_ret[i] - t_in[i]) * dt for i in ids if i in t_ret])
    res = {
        "inserted_nominal": steps // int(g["every"]),
        "deposited_seen": len(ids),
        "returned_total": len(t_ret),
        "return_time_tau_quantiles": [float(q) for q in np.percentile(dts, [0, 5, 50, 95, 100])] if len(dts) else [],
        "vz_out_over_vz_in_median": float(np.median(list(vout.values())) / vn) if vout else None,
        "alpha_c": {},
    }
    for tau in WINDOWS_TAU:
        elig = [i for i in ids if (steps - t_in[i]) * dt >= tau]
        nr = sum(1 for i in elig if i in t_ret and (t_ret[i] - t_in[i]) * dt <= tau)
        ne = len(elig)
        res["alpha_c"][f"{tau:g}tau"] = {
            "window_ps": tau * tau_ps, "eligible": ne, "returned": nr,
            "alpha": (ne - nr) / ne if ne else None, "wilson95": wilson(ne - nr, ne)}
    return res


def analyse_evaporation(g: Geom, n0: int, steps: int, vap: str) -> dict:
    """Mode 0: outgoing original atoms beyond the counting planes, by cluster size."""
    seen, in_cluster, csz, first_v = set(), set(), Counter(), {}
    for step, a in frames(vap):
        if not len(a):
            continue
        out = a[((a[:, 3] > g["zevap"]) & (a[:, 4] > 0)) | ((a[:, 3] < g["zbot"]) & (a[:, 4] < 0))]
        out = out[out[:, 0] <= n0]
        for c in clusters(out, g["Lx"]):
            new = [i for i in c if i not in seen]
            if not new:
                continue
            if len(c) > 1:
                if not any(i in in_cluster for i in c):
                    csz[len(c)] += 1
                in_cluster.update(c)
            seen.update(new)
            for r in out:
                if int(r[0]) in new:
                    first_v[int(r[0])] = r[4]
    mono = [i for i in seen if i not in in_cluster]
    en = [0.5 * g.get("mass", 1.0) * first_v[i] ** 2 / g["T"] for i in mono if i in first_v]
    return {"monomers": len(mono), "cluster_atoms": len(seen) - len(mono), "clusters_by_size": dict(csz),
            "time_tau": steps * g["dt"], "area": g["Lx"] ** 2,
            "mean_En_over_kT_monomers": float(np.mean(en)) if en else None}


def analyse_closed_box(g: Geom, steps: int, vap: str, skip_fraction: float = 0.25) -> dict:
    """Mode 2: vapour density beyond the counting planes and the outward crossing flux at ztop.

    The first skip_fraction of the frames is discarded: the vapour of a closed box is still filling at the
    start of production (seen in the smoke runs), and the Maxwell-flux test needs equilibrium. The vapour
    atom count of the first and last quarter is reported so that the transient is visible."""
    far = 3.0  # density measured at least 3 sigma beyond the counting plane
    all_frames = [(step, a) for step, a in frames(vap)]
    n_all = len(all_frames)
    first = int(round(skip_fraction * n_all))
    quarter = max(1, n_all // 4)

    def n_far(a: np.ndarray) -> int:
        return int(((a[:, 3] > g["zevap"] + far) | (a[:, 3] < g["zbot"] - far)).sum()) if len(a) else 0

    fill_first = float(np.mean([n_far(a) for _, a in all_frames[:quarter]])) if n_all else float("nan")
    fill_last = float(np.mean([n_far(a) for _, a in all_frames[-quarter:]])) if n_all else float("nan")
    nfr, tot, mono, nfar, crossings, inward = 0, 0, 0, 0, 0, 0
    prev_top: set[int] = set()
    vz2: list[float] = []
    for step, a in all_frames[first:]:
        nfr += 1
        if not len(a):
            prev_top = set()
            continue
        vap_rows = a[(a[:, 3] > g["zevap"]) | (a[:, 3] < g["zbot"])]
        tot += len(vap_rows)
        mono += sum(1 for c in clusters(vap_rows, g["Lx"]) if len(c) == 1)
        far_rows = a[(a[:, 3] > g["zevap"] + far) | (a[:, 3] < g["zbot"] - far)]
        nfar += len(far_rows)
        vz2.extend(far_rows[:, 4] ** 2)
        top = a[(a[:, 3] > g["ztop"]) & (a[:, 3] <= g["ztop"] + 1.0)]
        ids = {int(r[0]) for r in top}
        crossings += len({int(r[0]) for r in top if r[4] > 0} - prev_top)
        inward += len({int(r[0]) for r in top if r[4] < 0} - prev_top)
        prev_top = ids
    vol = g["Lx"] ** 2 * ((g["Lz"] - g["zevap"]) + g["zbot"])
    vol_far = g["Lx"] ** 2 * ((g["Lz"] - g["zevap"] - far) + (g["zbot"] - far))
    if n_all > first + 1:
        time = (all_frames[-1][0] - all_frames[first][0]) * g["dt"]
    else:
        time = float("nan")
    rho_far = nfar / (nfr * vol_far) if nfr else float("nan")
    vbar = np.sqrt(8.0 * g["T"] / (np.pi * g.get("mass", 1.0)))
    j_maxwell = rho_far * vbar / 4.0
    j_counted = crossings / (g["Lx"] ** 2 * time) if time else float("nan")
    return {"frames_total": n_all, "frames_used": nfr, "skip_fraction": skip_fraction, "time_used_tau": time,
            "vapour_volume": vol, "rho_total": tot / (nfr * vol) if nfr else float("nan"),
            "rho_monomer": mono / (nfr * vol) if nfr else float("nan"), "rho_far": rho_far,
            "T_vapour_from_vz2": float(np.mean(vz2)) if vz2 else None,
            "far_atoms_first_quarter": fill_first, "far_atoms_last_quarter": fill_last,
            "outward_crossings_ztop": crossings, "inward_crossings_ztop": inward,
            "flux_counted": j_counted, "flux_maxwell": float(j_maxwell),
            "flux_ratio": float(j_counted / j_maxwell) if j_maxwell else None,
            "flux_ratio_stat_sigma": float(1.0 / np.sqrt(crossings)) if crossings else None}


def analyse_equilibrium_tagging(g: Geom, steps: int, vap: str, skip_fraction: float = 0.25) -> dict:
    """Mode 2: equilibrium condensation coefficient by atom tagging at the two counting planes.

    An atom beyond a counting plane (z > ztop, or z < zbot) in one frame and not beyond it in the next has
    crossed inward at that frame; an atom newly beyond a plane has crossed outward. An inward crossing is
    condensed if the same atom does not cross outward again within the window."""
    all_frames = [(step, a) for step, a in frames(vap)]
    first = int(round(skip_fraction * len(all_frames)))
    dt = g["dt"]
    inward: list[tuple[int, int]] = []   # (atom id, step)
    outward_steps: dict[int, list[int]] = {}
    prev: set[int] = set()
    n_out = n_in = 0
    last_step = all_frames[-1][0] if all_frames else 0
    for k, (step, a) in enumerate(all_frames):
        beyond = {int(r[0]) for r in a if (r[3] > g["ztop"] or r[3] < g["zbot"])} if len(a) else set()
        if k >= first and k > 0:
            for i in prev - beyond:
                inward.append((i, step))
                n_in += 1
            for i in beyond - prev:
                outward_steps.setdefault(i, []).append(step)
                n_out += 1
        prev = beyond
    res = {"inward_crossings": n_in, "outward_crossings": n_out,
           "balance_sigma": float((n_out - n_in) / np.sqrt(max(n_in + n_out, 1))), "alpha_c_eq": {}}
    for tau in WINDOWS_TAU:
        elig = [(i, t) for i, t in inward if (last_step - t) * dt >= tau]
        rec = 0
        for i, t in elig:
            outs = outward_steps.get(i, [])
            if any(0 < (to - t) * dt <= tau for to in outs):
                rec += 1
        ne = len(elig)
        res["alpha_c_eq"][f"{tau:g}tau"] = {"eligible": ne, "recrossed": rec,
                                             "alpha": (ne - rec) / ne if ne else None, "wilson95": wilson(ne - rec, ne)}
    return res


def frames_full(path: str) -> Iterator[tuple[int, np.ndarray]]:
    """Yield (step, array[id z]) per frame of the full-system dump."""
    step, rows, state = None, [], None
    with open(path) as fh:
        for line in fh:
            if line.startswith("ITEM: TIMESTEP"):
                if step is not None:
                    yield step, np.array(rows, float).reshape(-1, 2)
                rows, state = [], "t"
            elif line.startswith("ITEM: ATOMS"):
                state = "a"
            elif line.startswith("ITEM"):
                state = None
            elif state == "t":
                step, state = int(line), None
            elif state == "a":
                rows.append(line.split())
    if step is not None:
        yield step, np.array(rows, float).reshape(-1, 2)


def slab_profile(g: Geom, full: str, bin_width: float = 0.5) -> dict:
    """Per frame: liquid density at the slab centre, upper slab edge (half-density crossing) and its
    distance to the deposition plane; also the number of original atoms still in the slab region."""
    area = g["Lx"] ** 2
    edges = np.arange(0.0, g["Lz"] + bin_width, bin_width)
    out = {"steps": [], "rho_core": [], "slab_top": [], "top_to_zdep": [], "n_slab": []}
    for step, a in frames_full(full):
        h, _ = np.histogram(a[:, 1], bins=edges)
        rho = h / (area * bin_width)
        core = rho[(edges[:-1] >= g["zc"] - 2) & (edges[:-1] < g["zc"] + 2)].mean()
        above = np.where((edges[:-1] >= g["zc"]) & (rho < 0.5 * core))[0]
        top = float(edges[above[0]]) if len(above) else float("nan")
        out["steps"].append(int(step))
        out["rho_core"].append(float(core))
        out["slab_top"].append(top)
        out["top_to_zdep"].append(float(g["zdep"] - top))
        out["n_slab"].append(int(((a[:, 1] > g["zbot"]) & (a[:, 1] < g["zevap"])).sum()))
    res = {k: v for k, v in out.items()}
    if out["n_slab"]:
        res["mass_loss_fraction"] = float(1.0 - out["n_slab"][-1] / out["n_slab"][0])
        res["min_top_to_zdep"] = float(np.nanmin(out["top_to_zdep"]))
    return res


def analyse(log: str, vap: str) -> dict:
    g, n0, th, cols = read_log(log)
    mode, steps = int(g["mode"]), int(th[-1, 0])
    res = {"tag": log.rsplit("/", 1)[-1][:-4], "T": g["T"], "mode": mode, "steps": steps, "N0": n0,
           "geom": g.values}
    if mode in (0, 1, 3):
        a0, a1 = th[0, cols.index("Atoms")], th[-1, cols.index("Atoms")]
        de = th[-1, cols.index("f_evt")] - th[0, cols.index("f_evt")]
        db = th[-1, cols.index("f_evb")] - th[0, cols.index("f_evb")]
        expected = steps // int(g["every"]) if mode in (1, 3) else 0  # fix deposit inserts at every, 2 every, ...
        balance = a1 - a0 + de + db
        res["bookkeeping"] = {"atoms_0": a0, "atoms_end": a1, "removed_top": de, "removed_bottom": db,
                              "balance": balance, "expected": expected, "ok": bool(balance == expected)}
    if "c_tc" in cols:
        tc = th[:, cols.index("c_tc")]
        res["core_T_mean"], res["core_T_dev_percent"] = float(tc.mean()), float(100 * (tc.mean() - g["T"]) / g["T"])
    if mode in (1, 3):
        res.update(analyse_deposition(g, n0, steps, vap))
    if mode == 0:
        res["evap"] = analyse_evaporation(g, n0, steps, vap)
    if mode == 2:
        res["closed"] = analyse_closed_box(g, steps, vap)
        res["tagging"] = analyse_equilibrium_tagging(g, steps, vap)
    full = log[:-4] + ".full"
    if mode != 3 and __import__("os").path.exists(full):
        res["slab"] = slab_profile(g, full)
    return res


def main(argv: list[str]) -> None:
    if not argv:
        print(__doc__)
        sys.exit(1)
    d, pat, out_path = argv[0], "*", None
    rest = argv[1:]
    if "--json" in rest:
        i = rest.index("--json")
        out_path = rest[i + 1]
        rest = rest[:i] + rest[i + 2:]
    if rest:
        pat = rest[0]
    out = []
    for log in sorted(glob.glob(f"{d}/{pat}.log")):
        try:
            out.append(analyse(log, log[:-4] + ".vap"))
        except Exception as e:  # report the failure, never skip it silently
            out.append({"tag": log, "error": repr(e)})
    for r in out:
        print(json.dumps(r))
    if out_path:
        with open(out_path, "w") as fh:
            json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
