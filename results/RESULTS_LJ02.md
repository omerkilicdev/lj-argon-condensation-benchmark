# RESULTS_LJ02 — equilibrium tagging on the closed-box runs of LJ01

Analysis-only batch (PREDICTIONS_LJ02.md, sha256 32c91685…), job 64912108, on the eight closed-box dumps of
LJ01 (two seeds per temperature, first quarter of each run discarded). Summary: `results/data/lj02_tagging.json`.

## 1. Crossing balance and equilibrium condensation coefficient (both planes, seeds pooled)

| T* | inward | outward | (out − in)/√N | α_c,eq 4.64 τ | 9.28 τ | 23.2 τ | 46.4 τ | 92.8 τ | α_e (LJ01) | deposition α_th 23.2 / 92.8 τ |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.701 | 557 | 546 | −0.3 | 0.978 | 0.957 | 0.881 ± 0.014 | 0.838 | 0.819 ± 0.017 | 0.809 ± 0.049 | 0.910 / 0.839 |
| 0.751 | 1005 | 1017 | +0.3 | 0.949 | 0.918 | 0.824 ± 0.012 | 0.778 | 0.744 ± 0.014 | 0.816 ± 0.051 | 0.865 / 0.771 |
| 0.851 | 2741 | 2743 | 0.0 | 0.902 | 0.828 | 0.702 ± 0.009 | 0.647 | 0.600 ± 0.010 | 0.602 ± 0.037 | 0.779 / 0.642 |
| 1.002 | 8592 | 8610 | +0.1 | 0.760 | 0.644 | 0.504 ± 0.005 | 0.444 | 0.387 ± 0.005 | 0.460 ± 0.030 | 0.616 / 0.474 |

Eligible inward crossings 513–8555 per cell; binomial errors.

## 2. Verdicts

| Prediction | Result | Verdict |
|---|---|---|
| Q1 α_c,eq(92.8 τ) = α_e within 2 σ at every T* | z = +0.2, −1.4, −0.1, −2.4 | **FAIL** at T* = 1.002 only |
| Q2 α_c,eq(23.2 τ) − α_c,eq(92.8 τ) > 0.05 everywhere | +0.063, +0.080, +0.102, +0.117 | PASS |
| Q3 α_c,eq(23.2 τ) within 0.05 of deposition α_th(23.2 τ) | −0.028, −0.041, −0.076, −0.111 | **FAIL** at T* = 0.851 and 1.002 |
| Q4 inward = outward counts within 2 √N | 0.0–0.3 σ | PASS |

Four tests, two passed.

## 3. Reading
1. The window effect is the same in all three estimators: α_c,eq falls by 0.06–0.12 between 23.2 and 92.8 τ,
   as the deposition coefficient did (0.07–0.14). At T* = 0.70–0.85 the long-window tagging coefficient, the
   long-window deposition coefficient and the vacuum evaporation coefficient agree (0.819 / 0.839 / 0.809;
   0.744 / 0.771 / 0.816; 0.600 / 0.642 / 0.602).
2. The tagging coefficient is systematically below the deposition one at the same window, by an amount that
   grows with the vapour density (−0.03 at ρ_v = 0.0035 to −0.11 at 0.044). The counting plane sits 3 σ above
   the liquid edge; an atom crossing it inward can collide with another vapour atom in that layer and
   recross without having touched the liquid (mean free path about 7 σ at T* = 1.002, 24 σ at 0.851). Such
   atoms are "reflected" for the tagging estimator and do not exist for the deposition one, whose launched atom
   meets no vapour. This is the plane-position systematic of equilibrium counting (the sodium study's plane
   validity rule; Wolf et al. 2024), seen here in a monatomic fluid at the 0.1 level. It also explains the Q1
   failure at T* = 1.002: the 92.8 τ tagging value (0.387, still falling with the window) is low for the same
   reason, while deposition (0.474) and evaporation (0.460) agree.
3. Consequence for the sodium work: the sodium vapour is four orders of magnitude thinner, so the plane
   systematic is negligible there; the window systematic is not, and it is the same for all three estimators.
4. Not done: a plane scan (tagging plane at 1, 2, 3, 5 σ above the edge) would quantify item 2; it needs a
   dump that includes the interfacial region and is left for a later batch.
