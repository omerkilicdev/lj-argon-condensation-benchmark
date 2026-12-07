# PREDICTIONS_LJ02 — equilibrium tagging on the existing closed-box runs (analysis only, no new MD)

Written 2026-12-06 after RESULTS_LJ01 and before the analysis was run. Uses the eight closed-box dumps of batch
LJ01 (two seeds at T* = 0.701, 0.751, 0.851, 1.002). Hash in PREDICTIONS_LJ02.md.sha256.

## Method (Matsumoto–Yasuoka–Kataoka style, as in the sodium study)
Every atom is tracked at the top and bottom counting planes (zc ± 19 / 21 sigma) in the dump written every
50 steps (0.2 tau). An atom that was beyond a plane in one frame and is not beyond it in the next has crossed
inward; one that appears beyond a plane has crossed outward. An inward crossing counts as condensed if the same
atom has not crossed outward again within the window tau_w; the equilibrium condensation coefficient is
alpha_c,eq(tau_w) = 1 − recrossed(tau_w) / eligible inward crossings (crossings at least tau_w before the end
of the run). Windows as in LJ01: 4.64, 9.28, 23.2, 46.4, 92.8 tau. First quarter of each run discarded (filling).

## Predictions
Q1 alpha_c,eq(92.8 tau) agrees with alpha_e of RESULTS_LJ01 §4 within 2 combined sigma at every temperature.
Q2 alpha_c,eq(23.2 tau) exceeds alpha_c,eq(92.8 tau) by more than 0.05 at every temperature (the same
   trapping-desorption seen in deposition).
Q3 alpha_c,eq(23.2 tau) lies within 0.05 of the deposition alpha_th(23.2 tau) at every temperature (the two
   estimators of the same window agree; the deposition flux is not far from the Maxwell flux in energy weight).
Q4 inward and outward crossing counts agree within 2 sqrt(N) at every plane (detailed balance of the counts).

## Decision rule
Q1 pass and Q2 pass: the three estimators (deposition, vacuum evaporation, equilibrium tagging) agree once the
window is long; the long window is the equilibrium coefficient. Q1 fail: report; the frame resolution (0.2 tau)
and the 2-seed density error are the first suspects. Four tests.
