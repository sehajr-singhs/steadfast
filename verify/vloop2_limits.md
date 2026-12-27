## 5. Reading the result

- The gap is partly closed. Over all 5040 cell-sags (7 P0 cells), the class "every tau_v in (0, 0.1 s]", which
  contains the study's 0.060 to 0.100 s loops, is proved at 0.5 T2 in 675 cell-sags, at 0.75 T2 in 425 and at 0.9 T2
  in 69 (track variant; section 1). At P0 = 1.0 the counts are 87, 60 and 27 of 720, against 0 of 720 for the old
  fast-loop statement of `verify/vloop.py`. No cell-sag gets a tau_star above 0.1 s at P0 = 1.0; at P0 0.4 to 0.5 a few
  reach 0.15 and 0.2 s at f = 0.75 or 0.5.
- Coverage at P0 = 1.0 comes only from the D 20 to 40 cells (section 1, last table): no cell with D below 20 covers
  0.06 to 0.1 s at f = 0.5. This is the interconnection bound tau_v <= D / (a L): the manifold moves with the angle
  (a = W0 sup |dh/d delta|), so a lagging EMF takes damping away, and the bound needs D large.
- Fraction 0.9 fails for P0 below 0.7 for a different reason: the reduced model itself (E = h, so E sits at the 1.25
  cap during the sag) has a shorter proof than the E = 1 model there, median T_red / T2 0.84 to 0.88; under current
  limiting a higher EMF lowers the power at a given angle. At P0 = 1.0 the reduced model is better (median 1.08). So
  for low power a fast Vt regulator can not inherit 0.9 T2 under any tau_v; the stated fraction has to be 0.75 or less.
- Exactly which bound fails (section 2, tau* = 0.1 s): `interconnection` (tau* > D_lo / (a L) on the reachable
  region; at the failing step D_lo / (a L) was a median 0.049 s) in most cell-sags at low P0, and `iss` (the
  boundary-layer energy c e_c^2 of the EMF mismatch at clearing exceeds the energy margin; sign-blind Young bound on
  w e) in about as many at P0 0.9 to 1.0. The 108 `no_potential` cell-sags per P0 cell are the three stiffest Xg cells
  (SCR above about 13): with Vref = 1 pu and R = 0.02 the regulator's own equilibrium has no certified bracket there.
- Soundness: 0 slips in every simulated case covered by a proof (1487 faults: just below tau_star, at the tiny-tau end
  of the same class, and at 0.06 / 0.1 s where proved). Outside the proofs, the 2 slips at 0.1 s are not losses of
  synchronism: the angle stayed below du but the lag-induced oscillation was not damped within 0.05 rad in 6 s.
- Side finding, not a proof statement: the published 2-state guard-table time (cells3d.json, fine cells) is NOT safe
  for a fast Vt regulator on stiff grids. With tau_v = 0.2 ms, 4 of 720 members lost synchronism at T2_table - 1 ms
  (all 4 at Xg near 0.027, SCR about 37), and 38 more members have no equilibrium at all under this
  regulator. Any deployment of the 2-state number with a voltage loop that regulates Vt to 1 pu on a stiff grid needs
  this 3-state check, or a reactive droop that keeps the regulator's equilibrium.

## 6. Port contract: what the tests say

- S3 (the study's integrator, ki = 20) meets C0 and C1 on every member and C2 with a finite measured tau_c on every
  member (median 0.073 to 0.074 s by sag, matching the 0.060 to 0.100 s estimate); 123 of 576 members fall in a
  proved cell for their measured tau_c and none of those slipped. 1 uncovered member slipped at T_red.
- S2 (anti-windup lag): C2 fails on a share of members (finite tau_c on 426 of 576 at 20 ms, 414 at 80 ms) because
  the EMF is held while the limiter is still active after clearing, so |e| does not contract. Where it held, the
  measured tau_c equals the lag (0.020 / 0.080 s) and no covered member slipped.
- S1 (cascaded voltage / current PI with circular limiter, as implemented here): fails C1 and C2 on every member.
  During the sag the circular limit on the reactive current reference and the inner current loop drive the EMF down to
  the 0.5 floor, below the pre-fault EMF, and after clearing the loop overshoots the manifold. It is outside the
  contract, and it also slipped at T_red in 54 (fast tuning) and 130 (slow tuning) of 576 members, so for this
  structure the 2-state and reduced-model times are not safe either. A cascade that keeps the EMF magnitude up during
  the sag (for example a separate voltage-magnitude path that is not inside the current limiter) would have to be
  tested on its own.
- The contract quantities are measured on one trajectory per member; meeting them on those trajectories is evidence,
  not a proof that the structure meets them for every fault.

## What did not work, and limits

- A first version tabulated |dP/dE| on bins 5 times coarser in EMF and 4 times coarser in angle; the interval
  formula's dependency near the saturation boundary overestimated L several times over and tau_star came out at a few
  ms. The final tables use 0.005 pu by 0.0008 rad bins. That run is not kept.
- The Young split of the w e cross term throws away its sign. Right after clearing E is above h, which adds electrical
  power and helps the first swing, but the bound charges it as harm (`iss`). A sign-aware proof needs validated
  integration of the post-fault boundary layer over several tau_v; with the first-order box scheme used here the box
  grows roughly like exp(omega_s t) over the swing, so it was not attempted.
- h is the closed-form Vt = 1 manifold with the limiter inactive. A real Vt integrator under current limiting settles
  elsewhere; the contract tests show this matters little for S3 (C2 held) but it is a modelling choice.
- One equilibrium bracket per cell is certified by interval bounds; the interval code rounds outward, but the fault-on
  enclosure and potential tables reuse the non-directed code of cells3d.py, as in the rest of the repo.
- The c iteration did not converge in a few cell-sags (`noconv`, at most 7 per P0 cell); they count as not proved.

## Reproduce

```
cd verify && python vloop2.py A && python vloop2.py P 0,1 && python vloop2.py P 2,3 && python vloop2.py P 4,5
python vloop2_sound.py && python vloop2_slipcheck.py && python vloop2_contract.py && python make_result_vloop2.py
```
(`NPROC` sets the number of processes, default 3. The P0 runs here were Kaggle CPU kernels with 4 processes; the
laptop run of `A` took 2064 s with 3 processes.)
