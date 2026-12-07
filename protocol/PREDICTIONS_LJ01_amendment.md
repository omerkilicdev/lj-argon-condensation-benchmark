# Amendment 1 to PREDICTIONS_LJ01 (2026-12-06, before the batch; after smoke runs only)

PREDICTIONS_LJ01.md (sha256 3e58c238…) is unchanged. This amendment changes run lengths, seed counts and the
slab thickness because the smoke runs showed that a Lennard-Jones slab in vacuum loses 0.9 (T* = 0.851) and
2.2 (T* = 1.002) atoms per tau, so the registered 360 000-step runs would evaporate the 1152-atom slab. No
reference value, pass band or decision rule changes. Hash recorded in PREDICTIONS_LJ01_amendment.md.sha256.

## Changes
1. Slab: 6 × 6 × 14 fcc cells (2016 atoms) instead of 6 × 6 × 8. Planes scale with it: deposition zc + 23,
   top counting plane zc + 19, bottom counting plane zc − 21, box height 86 sigma, mirror plane zc + 15.
2. Mode 1 production length and seeds (deposit spacing 1200 steps = 4.8 tau unless stated):
   | T* | steps per run | deposits per run | seeds per energy | deposits per (T, E) cell | expected mass loss |
   |---|---|---|---|---|---|
   | 0.701 | 360 000 | 300 | 3 | 900 | < 10 % |
   | 0.751 | 180 000 | 150 | 6 | 900 | ~10 % |
   | 0.851 | 90 000 | 75 | 12 | 900 | ~15 % |
   | 1.002 | 30 000 (every 600) | 50 | 18 | 900 | ~13 % |
   Deposits per cell stay at 900, so the statistical precision of every prediction is as registered.
3. Mode 0 (vacuum evaporation): 3 seeds at each of the four temperatures, same lengths as mode 1 at that
   temperature (0.701 added; alpha_e is then available at all four).
4. Mode 2 (closed box): 2 seeds at each of the four temperatures, 400 000 steps (no mass loss in a closed box).
5. Mode 3 (mirror): one atom every 12 000 steps, 20 deposits, 1 kT, T* = 0.851.
6. Validity check V3 is made explicit: slab loses at most 20 % of its atoms during production (full-system dump
   every 20 000 steps) and its upper half-density edge stays at least 3 sigma below the deposition plane.
7. Thermo output every 1000 steps (V2 then rests on 30–360 samples per run).

## Known before the batch, predictions not changed
- Return times of 3–65 tau were seen for single returning atoms at T* = 0.851 (smoke 2), so P5 (window
  independence for atoms) may fail. It stays as registered.
- The closed-box flux ratio read 1.18 ± 0.09 with a counting plane still touching the interfacial tail; V5 is
  evaluated at the new plane and is a validity check, not a prediction.
