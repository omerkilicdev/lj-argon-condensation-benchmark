# PREDICTIONS_LJ01 — Lennard-Jones argon condensation coefficient against Tsuruta et al. (1999)

Written 2026-12-06 before any production run. Pass bands and decision rules below are not changed afterwards;
the SHA-256 of this file is recorded in PREDICTIONS_LJ01.md.sha256 before submission.

## Purpose
Show that the deposition / vacuum-evaporation / closed-box pipeline used for the sodium EAM study reproduces
a published Lennard-Jones argon result when run with the same definitions. The pipeline is unchanged except
for the force field and the unit system (reduced units; the argon mapping sigma = 3.405 Å, epsilon/k = 119.8 K,
m = 39.948 u, tau = 2.156 ps is only used to quote picoseconds).

## Reference values (verified)
Tsuruta, Tanaka & Masuoka, Int. J. Heat Mass Transfer 42, 4107–4116 (1999), doi:10.1016/S0017-9310(99)00081-2,
Table 1, regression  alpha_c(E_n) = a [1 − b exp(−E_n / k T_c)]  (their Eq. 2), LJ argon, sigma = 3.405 Å,
epsilon/k = 119.8 K, cutoff 3.5 sigma, 864 atoms (1728 at 130 K), time step 5 fs, periodic film with its own
vapour, 100 injections per (energy, angle) condition. Values re-tabulated in Nagayama & Tsuruta, J. Chem. Phys.
118, 1392 (2003), Table II, together with the thermal average a (1 − b/2). Both PDFs are on disk and were read.

| T_c (K) | T* = T/119.8 | a | b | a(1 − b/2) | method of the source |
|---|---|---|---|---|---|
| 84 | 0.701 | 0.971 | 0.086 | 0.929 | injection (trajectory classification) |
| 90 | 0.751 | 0.935 | 0.220 | 0.832 | injection |
| 102 | 0.851 | 0.923 | 0.299 | 0.785 | injection |
| 120 | 1.002 | 0.750 | 0.388 | 0.605 | equilibrium velocity-distribution method |
| 130 | 1.085 | 0.685 | 0.554 | 0.495 | equilibrium velocity-distribution method |

No uncertainty is published. With 100 injections per condition the binomial error of one point is 0.02–0.05,
and the regression parameters carry an error of that order; we take ±0.04 on a(1 − b/2) as the reference's
own uncertainty (stated assumption, not a published number).

The flux-weighted thermal coefficient of our protocol (Eq. 7 of the sodium paper: linear interpolation on
the grid 0.25, 0.5, 1, 2, 3 kT and alpha = 1 at 5 kT) applied to the Tsuruta form gives 0.929, 0.834, 0.788,
0.611 and 0.506 at the five temperatures (the exact integral a(1 − b/2) differs by at most 0.011 because of
the alpha = 1 tail; the comparison below uses the same Eq. 7 integration on both sides).

## Protocol differences the comparison must tolerate
1. Our slab evaporates into vacuum (removal planes); theirs is a periodic film in equilibrium with its vapour.
2. We draw lateral velocities uniformly in ±sqrt(3kT/m); they vary the incidence angle at fixed energy and
   regress on the normal energy only.
3. Our "returned" rule is a finite window (registered 23.2 tau = 50 ps, the sodium rule); theirs follows the
   trajectory to a classification. We scan 4.64–92.8 tau and report the dependence.
4. Slab of 1152 atoms (6 × 6 × 8 fcc cells at rho* = 0.84 before melting), cutoff 3.5 sigma, dt = 0.004 tau.

## Runs (batch LJ01)
- Mode 3 (mirror wall), T* = 0.851, en = 1: 1 run, 100 deposits. Layer A.
- Mode 2 (closed box), T* = 0.751, 0.851, 1.002: 2 seeds each, 400 000 steps. Layer A and alpha_e normalisation.
- Mode 1 (condensation), T* = 0.701, 0.751, 0.851, 1.002; en = 0.25, 0.5, 1, 2, 3 kT; 3 seeds; 300 deposits
  per run (360 000 steps). 60 runs.
- Mode 0 (vacuum evaporation), T* = 0.751, 0.851, 1.002: 3 seeds each, 400 000 steps.
Estimated cost: 60 × ~0.6 h + 15 × ~0.7 h ≈ 50 core-hours. T* = 1.085 is not run (the slab loses too much
mass into vacuum in a 360 000-step run; registered as out of scope, not as a failure).

## Validity checks (evaluated before any verdict)
V1 Bookkeeping identity holds exactly in every mode 0/1/3 run.
V2 Core temperature within 1 % of the set value over production.
V3 Mode 1: at least 290 of 300 deposits seen; slab top stays more than 3 sigma below the deposition plane.
V4 Mode 3: alpha_c = 0 exactly and median |vz_out| / |vz_in| = 1 within 0.01 (Layer A, hard failure otherwise).
V5 Mode 2: the counted outward crossing flux at ztop equals n_far vbar / 4 within 2 statistical sigma plus
   5 % (frame-resolution systematic); vapour density flat between the two counting regions.

## Predictions (3 seeds pooled; binomial errors; 50 ps = 23.2 tau window unless stated)
P1 alpha_th at T* = 0.751, 0.851, 1.002 agrees with the Eq.-7 integral of the Tsuruta form (0.834, 0.788,
   0.611) within 0.05 at every temperature. Pass requires all three.
P2 alpha_th at T* = 0.701 is within 0.05 of 0.929.
P3 alpha_th decreases monotonically from T* = 0.701 to 1.002 with every step larger than 2 sigma.
P4 Per-energy shape: at every temperature alpha_c(0.25 kT) < alpha_c(3 kT) and the difference agrees with
   a b [exp(−0.25) − exp(−3)] within 0.10.
P5 Window dependence: alpha_th(92.8 tau) − alpha_th(23.2 tau) is between −0.03 and 0 at every temperature
   (monatomic returns are prompt; the long window matters for molecules, not atoms).
P6 Closure: alpha_e from mode 0, normalised by the mode-2 vapour density, equals alpha_th within
   2 sqrt(sigma_th² + sigma_e²) at the three temperatures where both are measured.

## Decision rules
- Any V4 or V1 failure: the pipeline is wrong; nothing else is evaluated until it is fixed and re-run.
- P1 pass: the pipeline is validated against the literature at the 0.05 level; the window scan (P5) is
  reported as a protocol-sensitivity statement.
- P1 fail at one temperature only: report the deviation and the sign; no re-tuning of the protocol.
- P1 fail at two or more: the vacuum-vs-equilibrium difference (item 1 above) becomes the leading
  hypothesis and a follow-up batch (periodic film, Tsuruta geometry) is registered separately.
- Six predictions are tested; a single failure at the 2 sigma level is expected by chance in about one
  batch in four and is reported, not explained away.
