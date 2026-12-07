"""Exact-answer tests of the analysis package (layer A, no MD needed)."""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "analysis"))
import ljbench  # noqa: E402

GEOM = ("GEOM Lx 10.1 Lz 60 zc 30 ztop 39 zevap 43 zbot 18 zremt 16 zrem 26 zdep 43 every {every} mode {mode} "
        "en 1.0 T 0.851 N0 {n0} rec 0 dt 0.004 mass 1.0 kB 1.0 rc 3.5 tau_ps 2.156\n")


def write_run(tmp_path, mode, n0, thermo_rows, dump_frames, every=1200):
    log = tmp_path / "run.log"
    lines = [f"Created {n0} atoms\n", GEOM.format(mode=mode, n0=n0, every=every), "Step Atoms f_evt f_evb\n"]
    lines += [" ".join(str(x) for x in r) + "\n" for r in thermo_rows]
    lines.append("Loop time of 1 on 1 procs\n")
    log.write_text("".join(lines))
    vap = tmp_path / "run.vap"
    out = []
    for step, rows in dump_frames:
        out.append(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{len(rows)}\n"
                   "ITEM: BOX BOUNDS pp pp ff\n0 10.1\n0 10.1\n0 60\nITEM: ATOMS id x y z vz\n")
        out += [" ".join(str(x) for x in r) + "\n" for r in rows]
    vap.write_text("".join(out))
    return str(log), str(vap)


def test_wilson_matches_known_values():
    lo, hi = ljbench.wilson(0, 10)
    assert abs(lo) < 1e-12 and abs(hi - 0.2775) < 1e-3
    lo, hi = ljbench.wilson(295, 295)
    assert abs(hi - 1.0) < 1e-12 and abs(lo - 0.98716) < 1e-4


def test_thermal_average_recovers_tsuruta_closed_form():
    a, b = 0.923, 0.299
    e = np.array(ljbench.ENERGY_GRID)
    alpha = ljbench.tsuruta_alpha(e, a, b)
    # with a dense grid and the alpha = a(1-b e^-e) tail the integral is a(1 - b/2)
    dense = np.linspace(0, 30, 3001)
    val = ljbench.thermal_average(dense[1:], ljbench.tsuruta_alpha(dense[1:], a, b), alpha_inf=a, e_inf=30)
    assert abs(val - a * (1 - b / 2)) < 2e-4
    # the coarse protocol grid with alpha = 1 at 5 kT differs from the closed form by less than 0.012
    assert abs(ljbench.thermal_average(e, alpha) - a * (1 - b / 2)) < 0.012


def test_thermal_average_of_constant_is_the_constant():
    assert abs(ljbench.thermal_average(ljbench.ENERGY_GRID, [0.6] * 5, alpha_inf=0.6) - 0.6) < 1e-12


def test_mirror_wall_gives_alpha_zero_exactly(tmp_path):
    # mode 3: no slab (N0 = 0); two deposited atoms, each seen going down then coming back up above zdep + 1
    vn = math.sqrt(2 * 1.0 * 0.851)  # normal speed for en = 1 kT at T* = 0.851
    rows = [(0, []), (1200, [[1, 5, 5, 43.3, -vn]]), (1500, [[1, 5, 5, 44.5, vn]]),
            (2400, [[2, 5, 5, 43.3, -vn]]), (2700, [[2, 5, 5, 44.5, vn]]),
            (12000, [])]
    thermo = [[0, 0, 0, 0], [3599, 0, 2, 0]]  # two deposits (steps 1200, 2400), both removed at the top; both eligible for 4.64 tau
    log, vap = write_run(tmp_path, 3, 0, thermo, rows)
    r = ljbench.analyse(log, vap)
    assert r["bookkeeping"]["balance"] == 2 and r["bookkeeping"]["ok"]
    a = r["alpha_c"]["4.64tau"]
    assert a["eligible"] == 2 and a["returned"] == 2 and a["alpha"] == 0.0
    assert abs(r["vz_out_over_vz_in_median"] - 1.0) < 1e-12


def test_window_scan_counts_slow_returns_only_in_long_windows(tmp_path):
    # atom 101 returns after 2 tau (500 steps); atom 102 after 40 tau (10000 steps); atom 103 never
    rows = [(0, []),
            (20000, [[101, 1, 1, 43.3, -1.3]]), (20500, [[101, 1, 1, 44.2, 0.8]]),
            (40000, [[102, 1, 1, 43.3, -1.3]]), (50000, [[102, 1, 1, 44.2, 0.5]]),
            (60000, [[103, 1, 1, 43.3, -1.3]]),
            (79000, [])]
    rows.sort(key=lambda t: t[0])
    thermo = [[0, 100, 0, 0], [79000, 101, 2, 0]]  # 3 inserted, 2 removed at the top, one still in the box
    log, vap = write_run(tmp_path, 1, 100, thermo, rows, every=20000)
    r = ljbench.analyse(log, vap)
    assert r["alpha_c"]["4.64tau"]["returned"] == 1 and r["alpha_c"]["4.64tau"]["eligible"] == 3
    assert r["alpha_c"]["46.4tau"]["returned"] == 2
    assert abs(r["alpha_c"]["46.4tau"]["alpha"] - 1 / 3) < 1e-12
    assert r["bookkeeping"]["balance"] == 3 and r["bookkeeping"]["expected"] == 3 and r["bookkeeping"]["ok"]


def test_clusters_single_linkage_periodic():
    out = np.array([[1, 0.1, 0.1, 50, 1], [2, 10.0, 0.1, 50, 1], [3, 5.0, 5.0, 50, 1]])  # 1 and 2 touch across x
    cs = ljbench.clusters(out, 10.1)
    assert sorted(cs) == [(1, 2), (3,)]


def test_closed_box_flux_ratio_is_one_for_ideal_counts(tmp_path):
    # construct frames where one atom crosses ztop upward per frame and the far density is chosen so that
    # n vbar/4 * A * dt_frame equals exactly one crossing per frame
    T, A, dt, every = 0.851, 10.1 ** 2, 0.004, 50
    vbar = math.sqrt(8 * T / math.pi)
    nfr = 200
    vol_far = A * ((60 - 43 - 3) + (18 - 3))
    n_far = 1.0 / (vbar / 4 * A * every * dt)  # density giving one crossing per frame
    n_atoms_far = n_far * vol_far
    k = int(round(n_atoms_far))
    rows = []
    for f in range(nfr):
        step = f * every
        atoms = [[1000 + f, 1, 1, 39.5, 1.0]]  # new id each frame above ztop, moving up: one crossing
        atoms += [[i, 1, 1, 50.0, 0.0] for i in range(k)]  # far atoms
        rows.append((step, atoms))
    thermo = [[0, 100, 0, 0], [(nfr - 1) * every, 100, 0, 0]]
    log, vap = write_run(tmp_path, 2, 100, thermo, rows)
    log_text = open(log).read().replace("Step Atoms f_evt f_evb", "Step c_tc Atoms pe")
    open(log, "w").write(log_text)
    r = ljbench.analyse(log, vap)["closed"]
    used = nfr - int(round(0.25 * nfr))  # the first quarter is discarded as filling transient
    assert r["frames_used"] == used and r["outward_crossings_ztop"] == used
    expected = (used / ((used - 1) * every * dt) / A) / (k / vol_far * vbar / 4)
    assert abs(r["flux_ratio"] - expected) < 1e-9
    assert abs(r["far_atoms_first_quarter"] - k) < 1e-9


def test_compare_pooling_sums_seeds(tmp_path):
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "analysis"))
    import compare_tsuruta as ct
    runs = []
    for s in (1, 2):
        for en in ljbench.ENERGY_GRID:
            runs.append({"mode": 1, "T": 0.851, "geom": {"en": en},
                         "alpha_c": {"23.2tau": {"eligible": 100, "returned": 10}, "92.8tau": {"eligible": 90, "returned": 12}}})
    cells = ct.pooled(runs, "23.2tau")
    assert cells[0.851][1.0] == [180, 200]
    th, sg = ct.alpha_th_with_error(cells[0.851])
    assert abs(th - 0.9) < 0.005 and 0 < sg < 0.03  # the rise to alpha = 1 between 3 and 5 kT adds about 0.002


def test_slab_profile_finds_top_and_mass_loss(tmp_path):
    g = ljbench.Geom({"Lx": 10.0, "Lz": 60.0, "zc": 30.0, "zdep": 43.0, "zbot": 18.0, "zevap": 43.0})
    full = tmp_path / "r.full"
    frames = []
    for f, (n_slab, top) in enumerate([(1000, 37.0), (800, 36.0)]):
        z = np.linspace(30 - (top - 30), top, n_slab, endpoint=False)  # uniform slab between 60 - top and top
        rows = [f"{i + 1} {zz:.4f}\n" for i, zz in enumerate(z)]
        frames.append(f"ITEM: TIMESTEP\n{f * 100}\nITEM: NUMBER OF ATOMS\n{n_slab}\nITEM: BOX BOUNDS pp pp ff\n0 10\n0 10\n0 60\nITEM: ATOMS id z\n" + "".join(rows))
    full.write_text("".join(frames))
    r = ljbench.slab_profile(g, str(full))
    assert abs(r["slab_top"][0] - 37.0) < 0.51 and abs(r["slab_top"][1] - 36.0) < 0.51
    assert abs(r["mass_loss_fraction"] - 0.2) < 1e-9
    assert abs(r["min_top_to_zdep"] - 6.0) < 0.51


def test_equilibrium_tagging_counts_recrossings(tmp_path):
    g = ljbench.Geom({"Lx": 10.0, "Lz": 86.0, "zc": 43.0, "ztop": 62.0, "zbot": 22.0, "zevap": 66.0, "dt": 0.004, "T": 0.851})
    # frames every 50 steps (0.2 tau). Atom 1: beyond ztop in frames 0-4, inward at frame 5, back out at frame 8
    # (0.6 tau later: recrossed in every window). Atom 2: inward at frame 5, never back (condensed).
    # Atom 3: outward only (appears at frame 6). Skip fraction 0 so that every frame counts.
    rows = []
    for f in range(40):
        step = f * 50
        atoms = []
        if f < 5 or f >= 8:
            atoms.append([1, 1, 1, 70.0, 0.5])
        if f < 5:
            atoms.append([2, 2, 2, 70.0, 0.5])
        if f >= 6:
            atoms.append([3, 3, 3, 70.0, 0.5])
        rows.append((step, atoms))
    vap = tmp_path / "t.vap"
    out = []
    for step, atoms in rows:
        out.append(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{len(atoms)}\nITEM: BOX BOUNDS pp pp ff\n0 10\n0 10\n0 86\nITEM: ATOMS id x y z vz\n")
        out += [" ".join(str(x) for x in r) + "\n" for r in atoms]
    vap.write_text("".join(out))
    r = ljbench.analyse_equilibrium_tagging(g, 39 * 50, str(vap), skip_fraction=0.0)
    assert r["inward_crossings"] == 2 and r["outward_crossings"] == 2
    a = r["alpha_c_eq"]["4.64tau"]
    assert a["eligible"] == 2 and a["recrossed"] == 1 and abs(a["alpha"] - 0.5) < 1e-12
