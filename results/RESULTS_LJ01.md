# RESULTS_LJ01 — Lennard-Jones argon against Tsuruta et al. (1999)

Batch LJ01: job array 64910799 on Amarel, 216 runs, all COMPLETED, 16.7 core-hours (17.0 with the smoke runs).
Protocol: PREDICTIONS_LJ01.md (sha256 3e58c238…) with PREDICTIONS_LJ01_amendment.md (sha256 ea931f09…).
Raw data: `lj01_runs.tar.gz` (MD5 in `pack/MD5SUMS` on the cluster); summary `results/data/lj01.json`,
tables `results/data/lj01_report.md`, verdict script output `results/data/lj01_verdicts.txt`.
Every number below is in `lj01_report.md`, produced by `analysis/report_lj01.py` from the summary JSON.

## 1. Validity (evaluated before the predictions)

| Check | Result | Verdict |
|---|---|---|
| V1 bookkeeping identity | exact in all 216 runs (balance = deposits, or 0) | pass |
| V2 core temperature within 1 % per run | 25 runs outside (21 at T* = 1.002, 4 at 0.851). Pooled per temperature the mean deviation is +0.14, +0.24, +0.15, +0.02 % and the spread of the run means equals the sampling expectation of a ~360-atom core (0.19/0.29/0.56/0.81 % observed against 0.23/0.32/0.45/0.79 %). No bias; the per-run criterion was too tight for 30-sample runs (DEVIATIONS D1). All runs kept. | pass on the pooled mean, fail as written |
| V3 deposits seen ≥ 96.7 % | 4499/4500, 4500/4500, 4491/4500, 4482/4500 seen; three T* = 1.002 runs at 48/50 (D2) | pass (3 runs marginal) |
| V3 mass loss ≤ 20 %, slab top ≥ 3 sigma below the launch plane | loss 0.0–1.8 % (0.701), 3–7 % (0.751), 7–11 % (0.851), 4–6 % (1.002), 14 % at most (evaporation runs at 0.701); slab top 7.5–9.5 sigma below | pass |
| V4 mirror | 20 of 20 back, alpha_c = 0 at 23.2 tau, speed ratio 1.000002, round trip 13.0–13.4 tau (free flight 13.3) | pass, exact |
| V5 closed-box Maxwell flux | ratios 0.909 ± 0.088, 1.028 ± 0.082 (0.701); 1.060, 0.944 ± 0.063 (0.751); 1.001 ± 0.037, 0.921 ± 0.039 (0.851); 0.943, 0.933 ± 0.022 (1.002); density flat (near/far within 2 %) | pass (all within 2 sigma + 5 %) |

## 2. Condensation coefficient, registered window 23.2 tau (50 ps)

| T* | 0.25 kT | 0.5 kT | 1 kT | 2 kT | 3 kT | alpha_th | Tsuruta form, Eq. 7 | difference |
|---|---|---|---|---|---|---|---|---|
| 0.701 | 0.873 | 0.892 | 0.920 | 0.959 | 0.964 | 0.910 ± 0.005 | 0.931 | −0.022 |
| 0.751 | 0.796 | 0.850 | 0.902 | 0.921 | 0.930 | 0.865 ± 0.006 | 0.837 | +0.028 |
| 0.851 | 0.664 | 0.754 | 0.829 | 0.896 | 0.880 | 0.779 ± 0.007 | 0.791 | −0.013 |
| 1.002 | 0.500 | 0.568 | 0.662 | 0.733 | 0.763 | 0.616 ± 0.009 | 0.615 | +0.001 |

Wilson 95 % half-widths per energy 0.012–0.036; 733–887 eligible deposits per energy. Tsuruta's form per
energy (a[1 − b e^{−ε}]) lies within the Wilson intervals at 14 of the 20 points; the largest deviations are at
0.25 kT and T* = 0.701 / 0.851 (−0.033 / −0.044).

## 3. Window dependence and return times

| T* | 4.64 tau | 9.28 tau | 23.2 tau | 46.4 tau | 92.8 tau | shift 23.2 → 92.8 |
|---|---|---|---|---|---|---|
| 0.701 | 0.986 | 0.971 | 0.910 | 0.865 | 0.839 | −0.071 |
| 0.751 | 0.982 | 0.957 | 0.865 | 0.801 | 0.771 | −0.094 |
| 0.851 | 0.966 | 0.920 | 0.779 | 0.689 | 0.642 | −0.137 |
| 1.002 | 0.924 | 0.842 | 0.616 | 0.512 | 0.474 | −0.142 |

Errors 0.002–0.016. Return times of reflected atoms: run medians 35 / 27 / 22 / 15 tau and 95th percentiles
666 / 352 / 143 / 44 tau at T* = 0.701 / 0.751 / 0.851 / 1.002; median |vz_out| / |vz_in| 0.76–0.85. The
92.8 tau value is not converged at the two cold temperatures (the 95th percentile exceeds the window).

## 4. Vacuum evaporation and closure

| T* | emitted atoms | in clusters | rho_v (closed box) | alpha_e | alpha_th 23.2 tau | alpha_th 92.8 tau |
|---|---|---|---|---|---|---|
| 0.701 | 835 | 36 | 0.00351 | 0.809 ± 0.049 | 0.910 ± 0.005 | 0.839 ± 0.006 |
| 0.751 | 744 | 35 | 0.00600 | 0.816 ± 0.051 | 0.865 ± 0.006 | 0.771 ± 0.007 |
| 0.851 | 772 | 73 | 0.01584 | 0.602 ± 0.037 | 0.779 ± 0.007 | 0.642 ± 0.009 |
| 1.002 | 599 | 131 | 0.04443 | 0.460 ± 0.030 | 0.616 ± 0.009 | 0.474 ± 0.016 |

alpha_e = emitted atoms on both faces / (2 Lx² t · rho_v vbar/4) with the total vapour density of the closed
box (first quarter of each run discarded); its error is the counting error plus 5 % for the density (two
seeds, residual filling). The monomer/cluster split of the vapour by a 1.5 sigma distance is not usable here:
the fraction of vapour atoms with a random neighbour inside 1.5 sigma is 5, 8, 20 and 47 % (DEVIATIONS D3).

Closure (alpha_th − alpha_e) in units of the combined sigma, by window:

| T* | 4.64 tau | 9.28 tau | 23.2 tau | 46.4 tau | 92.8 tau |
|---|---|---|---|---|---|
| 0.701 | +3.6 | +3.3 | +2.0 | +1.1 | +0.6 |
| 0.751 | +3.3 | +2.8 | +1.0 | −0.3 | −0.9 |
| 0.851 | +9.8 | +8.5 | +4.7 | +2.3 | +1.0 |
| 1.002 | +15.4 | +12.6 | +5.0 | +1.6 | +0.4 |

## 5. Verdicts (pass bands fixed in PREDICTIONS_LJ01.md)

| Prediction | Result | Verdict |
|---|---|---|
| P1 alpha_th within 0.05 of the Tsuruta form at T* = 0.751, 0.851, 1.002 | +0.028, −0.013, +0.001 | PASS |
| P2 same at T* = 0.701 | −0.022 | PASS |
| P3 monotonic decrease, every step > 2 sigma | 0.910 → 0.865 → 0.779 → 0.616 (steps 6, 9, 14 sigma) | PASS |
| P4 alpha_c(3 kT) − alpha_c(0.25 kT) > 0 and within 0.10 of a b (e^{−0.25} − e^{−3}) | 0.091/0.134/0.216/0.263 against 0.061/0.150/0.201/0.212 | PASS |
| P5 alpha_th(92.8 tau) − alpha_th(23.2 tau) in [−0.03, 0] | −0.071, −0.094, −0.137, −0.142 | **FAIL** |
| P6 closure alpha_e = alpha_th(23.2 tau) within 2 sigma | +2.0, +1.0, +4.7, +5.0 sigma | **FAIL** (3 of 4) |

Six tests, four passed. P5 and P6 fail together and for one reason: an atom that is trapped on the surface and
desorbs after tens to hundreds of tau is counted as condensed by a 23.2 tau window. The vacuum evaporation
coefficient does not depend on any window, and it agrees with the 92.8 tau condensation coefficient at every
temperature (|z| ≤ 1.0) while disagreeing with the 23.2 tau one at three (post hoc, not registered).

## 6. Reading
1. The pipeline reproduces the published Lennard-Jones argon coefficient: with the same 50 ps return rule as
   the sodium work, alpha_th agrees with the Tsuruta regression within 0.03 at all four temperatures and
   within the reference's own uncertainty (±0.04 assumed) everywhere. The temperature trend and the
   energy dependence are reproduced. Layer A (mirror, bookkeeping, Maxwell flux) is exact or within error.
2. The condensation coefficient of a monatomic Lennard-Jones liquid depends on the return window as strongly
   as the sodium dimer coefficient did: trapping-desorption with residence times of 10²–10³ tau (20–3000 ps
   for argon) makes the 50 ps estimator too high by 0.07–0.14. The registered prediction that atoms return
   promptly was wrong.
3. Detailed balance selects the window. alpha_e from vacuum evaporation, which involves no window, matches
   the 200 ps (92.8 tau) condensation coefficient at every temperature and not the 50 ps one. The same
   closure test is available for the sodium data (RESULTS_V32 §2, the paper's Table 2) and bears directly on
   the choice of headline window there.
4. The agreement with Tsuruta et al. at 50 ps therefore says that their trajectory classification and a 50 ps
   rule count the same atoms as condensed; by the closure criterion both overstate the equilibrium
   coefficient at T* ≥ 0.85. This is a statement about the window, not about their simulation.
5. Not tested here: T* = 1.085 (excluded before the batch), rotational or molecular effects, and the
   equilibrium-film geometry of the reference (vacuum slab here; mass loss ≤ 14 % per run).
