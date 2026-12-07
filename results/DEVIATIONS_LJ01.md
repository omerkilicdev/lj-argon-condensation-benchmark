# DEVIATIONS_LJ01

D1 **V2 per-run temperature criterion.** 25 of 216 runs have a core-temperature mean more than 1 % from the set
   value. The per-temperature means are within 0.25 % and the spread of run means equals the sampling
   expectation for a ~360-atom core with 30–360 samples (see RESULTS §1). The criterion should have been written
   on the pooled mean; all runs are kept. Lesson: size a per-run temperature criterion to the run's sample count.
D2 **V3 deposits seen.** Three T* = 1.002 runs show 48 of 50 deposits in the vapour dump (criterion 96.7 %).
   The bookkeeping identity holds exactly in these runs, so the two atoms were inserted and removed; they did
   not appear in a 50-step dump frame. Kept; the effect on the pooled cells is ≤ 0.3 % of the deposits.
D3 **Monomer/cluster split of the closed-box vapour is unusable.** The 1.5 sigma distance linkage labels 5, 8,
   20 and 47 % of the vapour atoms as cluster atoms by random proximity alone at T* = 0.701–1.002. P6 was
   registered with "the mode-2 vapour density"; it is evaluated with the total density and the total emitted
   atoms (both consistent). A bound-pair criterion (relative energy) would need velocities in the dump.
D4 **Closed-box filling transient.** The far-vapour atom count rises between the first and last quarter of
   production at T* = 1.002 (133 → 164, 119 → 159) and 0.851 (44 → 58, 49 → 59): the vapour had not finished
   filling at the end of the 2 × 25 000-step equilibration. The analysis discards the first quarter (decided
   on the smoke run, before the batch) and a 5 % density error is carried into alpha_e. The remaining rise
   makes alpha_e at 1.002 at most 5 % too high, which does not change any verdict.
D5 **alpha_e area.** Emission is counted on both faces; the first version of the report script divided by one
   face's area and gave alpha_e > 1 at every temperature. Caught by the "unphysical number, look for the
   analysis error first" rule before anything was written; the published script divides by 2 Lx².
D6 **Mirror test.** Run with one atom in flight at a time (deposit every 12 000 steps), see the amendment;
   with the registered 1200-step spacing the deposited atoms attracted each other (smoke 3).
D7 **P5 and P6 evaluated post hoc at other windows.** The table of closure versus window in RESULTS §4 is
   post hoc; only the 23.2 tau comparison was registered.
