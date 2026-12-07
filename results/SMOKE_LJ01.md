# Smoke runs before batch LJ01 (2026-12-06)

Short runs (20 000–36 000 steps) of every mode, used only to check that the input runs and that the planes
are where the protocol assumes. Nothing here enters a verdict. Changes to `md/in.lj` made because of these
runs are listed so that the batch geometry is traceable; PREDICTIONS_LJ01.md was not changed (it fixes
no plane heights, only the slab size, cutoff and time step).

## Smoke 1 (job 64910620, T* = 0.851, old planes: deposition zc + 13, counting zc + 9 / zc − 12)
- All four modes ran (about 1 min each for 20 000–24 000 steps, 1152 atoms, 74 neighbours per atom).
  Scaling: a 360 000-step deposition run ≈ 16 min on one core; batch LJ01 ≈ 25 core-hours.
- Bookkeeping identity exact in modes 0, 1, 3 (balance = number of deposits, or 0).
- Height histogram of the dumped atoms: the bin just above the top counting plane (zc + 9) held about
  twice the vapour density, i.e. the plane sat in the interfacial tail. **Change:** counting plane raised to
  zc + 12, deposition plane to zc + 16, bottom counting plane to zc − 14.
- Mode 2 flux test gave counted/Maxwell = 2.8 for the same reason (tail atoms crossing the plane); to be
  re-checked with the raised plane.
- Mode 3: the mirror was the box floor, 43 sigma below the deposition plane, so the round trip (66 tau) exceeded
  every window and alpha_c read 1 instead of 0: the test as written could not detect anything. **Change:**
  the mirror is now a reflecting plane at zc + 8 (where the liquid surface would be); round trip 12.3 tau at
  1 kT, 25 tau at 0.25 kT. |vz_out| / |vz_in| = 1.006 (dump resolution 50 steps).
- Core temperature: +0.8 % (mode 1), +0.4 % (mode 2), −3.0 % (mode 0) from 5 thermo samples of a ~370-atom
  core, whose single-sample scatter is ~4 %. **Change:** thermo output every 1000 steps instead of 5000 so that
  the 1 % validity check (V2) rests on 360 samples per run.
- The one returning deposited atom in mode 1 (20 deposits) left at 0.40 of its incoming normal speed after
  10 tau on the surface: trapping-desorption, as for sodium.

## Smoke 2 (job 64910660, raised planes, T* = 0.851 and 1.002) and smoke 3 (job 64910694, mirror at zc + 8)
- Mirror at zc + 8, 1 kT: 15 of 16 eligible atoms back within 23.2 tau, median round trip 13.0 tau against
  the free-flight value 12.3; one atom took 36 tau and the speed ratio was 1.004, because with a deposit every
  4.8 tau three atoms are in flight at once and attract each other. At 0.25 kT (round trip 24.6 tau) the
  spread was 3–90 tau for the same reason. **Change:** the mirror run launches one atom every 12 000 steps
  (48 tau), so the test is exact by construction.
- **Vacuum mass loss (the decisive finding).** Mode 0 at T* = 1.002 lost 174 atoms in 80 tau (2.2 per tau,
  29 % of them in clusters); at T* = 0.851 smoke 1 lost 72 in 80 tau (0.9 per tau). A 360 000-step run
  (1440 tau) would evaporate the whole 1152-atom slab at either temperature. The sodium slab lost about
  1 atom per ns under the same protocol; the LJ vapour pressure at 0.85–1.0 T* is two orders higher.
  **Change:** slab thickness 8 → 14 fcc cells (2016 atoms), and production length per run set so that the
  slab loses at most about 15 % of its atoms: 360 000 steps at T* = 0.701, 180 000 at 0.751, 90 000 at 0.851,
  30 000 (deposit every 600 steps) at 1.002, with the number of seeds raised to keep 900 deposits per
  (temperature, energy) cell. Registered in PREDICTIONS_LJ01_amendment.md before the batch.
- Planes with the thicker slab: deposition zc + 23, counting zc + 19 / zc − 21, box height 86, mirror zc + 15.
- Closed box at T* = 1.002 (plane zc + 12, old thin slab): counted/Maxwell flux 1.18 ± 0.09, bin just above
  the plane still 20 % above the far density; to be re-checked with the plane 4 sigma further out. Core
  temperature read +5 % from 5 samples (now 1000-step thermo).
- Deposition at T* = 0.851, 1 kT: 4 of 16 returned within 23.2 tau with return times 3–65 tau (median 17):
  trapping-desorption times of tens of tau, so the window dependence (P5) may well fail. Noted before the
  batch, prediction unchanged.
- A full-system dump every 20 000 steps (`id z`) was added so that the slab top, liquid density and mass loss
  are measured in every run (validity check V3).

## Smoke 4 (job 64910740, thick slab, final planes; the geometry of batch LJ01)
- Mirror (one atom every 48 tau, 1 kT): 20 of 20 back, round trip 13.0–13.4 tau (free flight from the insertion
  layer 13.3), speed ratio 1.000000, alpha_c = 0 at 23.2 tau. Exact as required by V4.
- Bookkeeping identity exact in every run; core temperature −0.8 to +0.7 % (V2 passes with 1000-step thermo).
- Mass loss over production 7.8 % (T* = 0.851, 90 000 steps), 5.9 % (1.002, 30 000), 7.0 % (mode 0 at 1.002),
  −0.2 % (0.701, 60 000); slab top 8.5–9.5 sigma below the deposition plane; liquid density 0.82 / 0.76 / 0.70
  at T* = 0.701 / 0.851 / 1.002.
- First alpha_c values (small samples): 0.80 [71 deposits] at T* = 0.851, 1 kT (Tsuruta form 0.82); 0.96 [46]
  at 0.701, 1 kT (0.94); 0.56 [41] at 1.002, 0.25 kT (0.52). Return times at 0.851 reach 225 tau; alpha_c
  falls from 0.80 (23.2 tau) to 0.68 (92.8 tau).
- Closed box T* = 1.002, plane zc + 19 (3 sigma above the slab edge): density flat (0.0310 near, 0.0314 far),
  counted/Maxwell outward flux 1.18 ± 0.06. Not understood at submission; diagnosed on this dump while the
  batch runs (see below).
- Timing: 2016 atoms, 90 000 steps = 3 min 54 s; 40 000 closed-box steps = 2 min 27 s.

Batch LJ01 submitted after smoke 4 as job array gc_lj01 (216 runs).

### Closed-box flux ratio, diagnosis on the smoke-4 dump (after submission of the batch)
The far-vapour atom count rose from 85 (first quarter of production) to 139 (last quarter): the vapour of the
closed box was still filling, so there was a net outward flux (242 upward against 208 downward band entries at
the counting plane) and the outward flux exceeded the Maxwell value of the local density. The vapour
temperature from <vz²> was 0.991 against the set 1.002. Not a counting error. The analysis now discards the
first quarter of every closed-box run and reports the first- and last-quarter atom counts; the batch runs are
ten times longer than the smoke. The input file was not changed after submission.
