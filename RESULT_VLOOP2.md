# Fast voltage loops: two-timescale certificate for the 3-state EMF-lag model

Scripts: `verify/vloop2.py` (certificate), `verify/iv.py` (interval arithmetic), `verify/vloop2_sound.py` (simulation check), `verify/vloop2_contract.py` (black-box port contract), `verify/make_result_vloop2.py` (this file). Data: `verify/vloop2.json` (P0 = 1.0, laptop, 3 processes), `verify/vloop2_p0_0_1.json`, `vloop2_p0_2_3.json`, `vloop2_p0_4_5.json` (P0 cells, Kaggle CPU kernels, 4 processes each), `verify/vloop2_sound.json`, `verify/vloop2_contract.json`. Every number below is read from those files.

## Model and construction

3-state model: delta' = W0 w, 2H w' = P0 - P(delta, E, Vg) - D w, tau_v E' = h(delta, Vg) - E, with the circular current limiter of `verify/model.py`. h is the quasi-steady-state EMF of a terminal-voltage regulator (Vref = 1 pu): the E at which Vt = |Vg + (R + j Xg) I| would be 1 pu with the limiter inactive, in closed form, clipped to [0.5, 1.25] (the EMF range of the generalization study). It is evaluated at Vg = Vf during the fault (for every sag here it sits at or near the 1.25 cap) and at Vg = 1 after clearing; E starts at h(ds) of the reduced model's equilibrium. The reduced (slow) model is E = h, power P_h(delta) = P(delta, h(delta), Vg).

Composite function V_eps = W_h + c e^2, e = E - h(delta, 1), with W_h = H w^2 + V_h(delta) the reduced energy (equivalently (1 - d) W_h + d e^2 with d / (1 - d) = c). The three bounds, all checked in interval arithmetic:

- slow flow + interaction: dW_h/dt = -D w^2 + w (P_h(delta) - P(delta, E)) <= -D w^2 + L |w| |e|, L = sup |dP/dE| over the region;
- boundary layer + cross term: d(e^2)/dt = -2 e^2 / tau_v - 2 e (dh/d delta) W0 w <= -2 e^2 / tau_v + 2 a |e| |w|, a = W0 sup |dh/d delta|;
- together: dV_eps/dt <= 0 iff (L + 2 c a)^2 <= 8 D c / tau_v, which has a solution c only if tau_v <= D / (a L) (interconnection bound). The smallest such c is used.

Region: if V_eps <= v < 0 at clearing, the angle stays in the component of {Vlow <= v} around ds and E between its clearing value and h on that set, so a and L are taken over that set (they shrink when the clearing state is deep in the well). Fault-on: validated first-order integration (as cells3d.py) with E as a bounded input, either `track` (E within h_f +- r(t), r from the boundary-layer inequality with tau*) or `band` (E anywhere in [pre-fault EMF, 1.25], any signal; the black-box variant). At each step: sup W_h + c e_c^2 < 0 with e_c the largest EMF mismatch at clearing. Every bound is monotone in tau_v, so a pass at tau* holds for every tau_v in (0, tau*]. tau* ladder: 0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3 s (0 = the reduced model itself).

T2 = the 2-state (E = 1) proved time of the same coarse cell with the same code. A cell-sag covers a tau_v range at fraction f if the proved time for tau_v in (0, tau*] is at least f T2. Coverage of the study's 0.060 to 0.100 s loops means tau* = 0.1 passes (that class contains [0.06, 0.1]). Cells: 20 Xg cells (4 per SCR interval) x 4 H x 3 D x 3 sags = 720 cell-sags per P0 cell.

## 1. Coverage of 0.060 to 0.100 s

Cell-sags whose proof for every tau_v in (0, 0.1] reaches f T2 (track variant; band variant in brackets), and the reduced-model (tau_v -> 0) time as a fraction of T2:

| P0 cell | cell-sags | reduced model proved | T_red / T2 median | f = 0.9 | f = 0.75 | f = 0.5 | any proof at tau* = 0.1 |
|---|---|---|---|---|---|---|---|
| P0 = 1.0 | 720 | 576 | 1.08 | 27 [30] | 60 [59] | 87 [88] | 120 |
| P0 0.4 to 0.5 | 720 | 612 | 0.84 | 0 [0] | 50 [38] | 122 [121] | 168 |
| P0 0.5 to 0.6 | 720 | 612 | 0.86 | 0 [0] | 62 [55] | 110 [108] | 156 |
| P0 0.6 to 0.7 | 720 | 576 | 0.88 | 0 [0] | 70 [68] | 104 [101] | 144 |
| P0 0.7 to 0.8 | 720 | 576 | 0.92 | 4 [3] | 78 [76] | 96 [96] | 120 |
| P0 0.8 to 0.9 | 720 | 576 | 0.98 | 26 [27] | 78 [76] | 96 [96] | 108 |
| P0 0.9 to 1.0 | 720 | 576 | 1.04 | 12 [12] | 27 [27] | 60 [60] | 84 |
| all | 5040 | | | 69 [72] | 425 [399] | 675 [670] | 900 |

tau_star per cell-sag (largest ladder tau* such that every ladder value up to it reaches f T2), track variant, count per value:

| P0 cell | f | 0.001 | 0.002 | 0.005 | 0.01 | 0.02 | 0.04 | 0.06 | 0.08 | 0.1 | 0.15 | 0.2 | 0.3 | none |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P0 = 1.0 | 0.9 | 15 | 62 | 62 | 85 | 118 | 73 | 17 | 22 | 27 | 0 | 0 | 0 | 239 |
| P0 = 1.0 | 0.75 | 0 | 2 | 37 | 81 | 165 | 88 | 43 | 28 | 60 | 0 | 0 | 0 | 216 |
| P0 = 1.0 | 0.5 | 0 | 0 | 12 | 40 | 168 | 82 | 75 | 40 | 87 | 0 | 0 | 0 | 216 |
| P0 0.4 to 0.5 | 0.9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 720 |
| P0 0.4 to 0.5 | 0.75 | 1 | 53 | 76 | 117 | 166 | 76 | 49 | 24 | 32 | 18 | 0 | 0 | 108 |
| P0 0.4 to 0.5 | 0.5 | 0 | 12 | 46 | 74 | 144 | 108 | 48 | 58 | 62 | 48 | 12 | 0 | 108 |
| P0 0.5 to 0.6 | 0.9 | 7 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 707 |
| P0 0.5 to 0.6 | 0.75 | 0 | 23 | 68 | 95 | 161 | 85 | 48 | 34 | 39 | 23 | 0 | 0 | 144 |
| P0 0.5 to 0.6 | 0.5 | 0 | 0 | 36 | 60 | 150 | 102 | 59 | 59 | 62 | 45 | 3 | 0 | 144 |
| P0 0.6 to 0.7 | 0.9 | 24 | 49 | 35 | 33 | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 565 |
| P0 0.6 to 0.7 | 0.75 | 0 | 23 | 61 | 86 | 153 | 90 | 49 | 44 | 44 | 26 | 0 | 0 | 144 |
| P0 0.6 to 0.7 | 0.5 | 0 | 1 | 35 | 62 | 154 | 106 | 50 | 64 | 56 | 48 | 0 | 0 | 144 |
| P0 0.7 to 0.8 | 0.9 | 32 | 73 | 60 | 65 | 65 | 15 | 10 | 3 | 4 | 0 | 0 | 0 | 393 |
| P0 0.7 to 0.8 | 0.75 | 0 | 26 | 59 | 83 | 146 | 87 | 55 | 42 | 49 | 29 | 0 | 0 | 144 |
| P0 0.7 to 0.8 | 0.5 | 0 | 0 | 36 | 60 | 156 | 108 | 48 | 72 | 48 | 48 | 0 | 0 | 144 |
| P0 0.8 to 0.9 | 0.9 | 25 | 55 | 55 | 77 | 100 | 39 | 27 | 13 | 26 | 0 | 0 | 0 | 303 |
| P0 0.8 to 0.9 | 0.75 | 0 | 15 | 45 | 76 | 156 | 74 | 62 | 34 | 59 | 19 | 0 | 0 | 180 |
| P0 0.8 to 0.9 | 0.5 | 0 | 0 | 24 | 48 | 156 | 96 | 61 | 59 | 60 | 36 | 0 | 0 | 180 |
| P0 0.9 to 1.0 | 0.9 | 20 | 49 | 54 | 74 | 89 | 52 | 16 | 19 | 12 | 0 | 0 | 0 | 335 |
| P0 0.9 to 1.0 | 0.75 | 0 | 10 | 42 | 79 | 131 | 82 | 24 | 37 | 27 | 0 | 0 | 0 | 288 |
| P0 0.9 to 1.0 | 0.5 | 0 | 0 | 12 | 48 | 144 | 112 | 20 | 36 | 60 | 0 | 0 | 0 | 288 |

Proved time non-increasing in tau* in every cell-sag and variant: yes.

P0 = 1.0 by damping cell and sag, f = 0.5, track (cell-sags covering 0.06 to 0.1 s of 80 each):

| D cell | Vf 0.05 | Vf 0.3 | Vf 0.5 |
|---|---|---|---|
| D 5 to 10 | 0 | 0 | 0 |
| D 10 to 20 | 0 | 0 | 0 |
| D 20 to 40 | 31 | 28 | 28 |

## 2. Which bound fails

Reason at the first failing step, tau* = 0.1 s (track variant): `iss` = sup W_h + c e_c^2 >= 0 (the EMF mismatch at clearing, about 0.23 pu when E sits at the 1.25 cap and h after clearing is near 1.02, costs more energy than the margin), `interconnection` = no c with (L + 2 c a)^2 <= 8 D c / tau (tau > D / (a L) on the region), `energy` = sup W_h >= 0 (the reduced model's own proof ends), `barrier` / `enclosure` = fault-on enclosure fails, `no_potential` = the reduced model has no certified equilibrium bracket (stiff-grid cells: with Vref = 1 pu and R = 0.02 the regulator lowers E until the synchronizing power is lost), `noconv` = the c iteration did not settle in 60 steps (counted as a failure).

| P0 cell | tau* | iss | interconnection | energy | barrier | enclosure | no_potential | noconv | tmax |
|---|---|---|---|---|---|---|---|---|---|
| P0 = 1.0 | 0.06 | 350 | 224 | 36 | 0 | 0 | 108 | 2 | 0 |
| P0 = 1.0 | 0.1 | 280 | 289 | 36 | 0 | 0 | 108 | 7 | 0 |
| P0 0.4 to 0.5 | 0.06 | 203 | 394 | 13 | 0 | 0 | 108 | 2 | 0 |
| P0 0.4 to 0.5 | 0.1 | 96 | 514 | 0 | 0 | 0 | 108 | 2 | 0 |
| P0 0.5 to 0.6 | 0.06 | 247 | 358 | 5 | 0 | 0 | 108 | 2 | 0 |
| P0 0.5 to 0.6 | 0.1 | 132 | 479 | 0 | 0 | 0 | 108 | 1 | 0 |
| P0 0.6 to 0.7 | 0.06 | 216 | 358 | 36 | 0 | 0 | 108 | 2 | 0 |
| P0 0.6 to 0.7 | 0.1 | 96 | 478 | 36 | 0 | 0 | 108 | 2 | 0 |
| P0 0.7 to 0.8 | 0.06 | 216 | 359 | 36 | 0 | 0 | 108 | 1 | 0 |
| P0 0.7 to 0.8 | 0.1 | 96 | 480 | 36 | 0 | 0 | 108 | 0 | 0 |
| P0 0.8 to 0.9 | 0.06 | 216 | 358 | 36 | 0 | 0 | 108 | 2 | 0 |
| P0 0.8 to 0.9 | 0.1 | 108 | 467 | 36 | 0 | 0 | 108 | 1 | 0 |
| P0 0.9 to 1.0 | 0.06 | 348 | 228 | 0 | 36 | 0 | 108 | 0 | 0 |
| P0 0.9 to 1.0 | 0.1 | 300 | 276 | 0 | 36 | 0 | 108 | 0 | 0 |

Where the interconnection bound fails at tau* = 0.1 s, D_lo / (a L) on the region at the failing step is median 0.0489 s (range 0.0039 to 0.1000 s, 2983 cell-sags).

Xg cells with no reduced-model bracket in some P0 cell: [0.0000, 0.0250], [0.0250, 0.0500], [0.0500, 0.0750].

## 3. Simulation check (P0 = 1.0)

`verify/vloop2_sound.py`: one random member per cell-sag (seed 11), RK4 at dt = min(0.1 ms, tau_v / 5), 6 s, fault length = proved time - 1 ms. Slip = the angle reaches the reduced post-fault unstable equilibrium or does not settle within 0.05 rad of ds.

| case | covered by a proof | faults | slips |
|---|---|---|---|
| below_tau_star | yes | 576 | 0 |
| tiny_tau | yes | 576 | 0 |
| tau_60ms_proved | yes | 216 | 0 |
| tau_60ms_at_T_red | no | 576 | 0 |
| tau_100ms_proved | yes | 119 | 0 |
| tau_100ms_at_T_red | no | 576 | 2 |
| two_state_T2table_tau_0.2ms | no | 720 | 43 |
| two_state_T2table_tau_60ms | no | 720 | 44 |
| two_state_T2table_tau_100ms | no | 720 | 46 |

Slips inside a proved class: none.

- tau_100ms_at_T_red (not covered): 2 slips; by sag Vf 0.05: 1/192, Vf 0.3: 1/192, Vf 0.5: 0/192.
- two_state_T2table_tau_0.2ms (not covered): 43 slips; by sag Vf 0.05: 15/240, Vf 0.3: 15/240, Vf 0.5: 13/240.
- two_state_T2table_tau_60ms (not covered): 44 slips; by sag Vf 0.05: 15/240, Vf 0.3: 16/240, Vf 0.5: 13/240.
- two_state_T2table_tau_100ms (not covered): 46 slips; by sag Vf 0.05: 15/240, Vf 0.3: 15/240, Vf 0.5: 16/240.

Every slip above re-simulated and classified (`verify/vloop2_slipcheck.py`): `no_equilibrium` = the member's reduced model has no stable equilibrium (stiff grid; the fault never mattered), `lost_sync` = the angle reached du, `not_settled` = it stayed below du but was not within 0.05 rad of ds after 6 s.

| case | slips | no_equilibrium | lost_sync | not_settled | reproduced | slowest small-signal decay (max Re eig, 1/s) |
|---|---|---|---|---|---|---|
| tau_100ms_at_T_red | 2 | 0 | 0 | 2 | 2 | -0.046 |
| two_state_T2table_tau_0.2ms | 43 | 38 | 4 | 1 | 43 | -0.164 |
| two_state_T2table_tau_60ms | 44 | 38 | 0 | 6 | 44 | -0.092 |
| two_state_T2table_tau_100ms | 46 | 38 | 0 | 8 | 46 | -0.046 |

## 4. Black-box port contract

The proof uses only these properties of the voltage loop, all measurable at the inverter port (E, delta, Vt, I) once the plant model fixes h:

- C0 rest: before the fault the loop rests at E = h(ds, 1) (it regulates Vt to 1 pu with the limiter inactive).
- C1 range: E in [0.5, 1.25] always; during the fault E stays in [pre-fault EMF, 1.25] (band variant; any signal inside the band is allowed, so the loop may saturate, boost, or hold).
- C2 tracking (bandwidth with no overshoot): after clearing, d|e|/dt <= -|e| / tau_c + |dh/dt| with e = E - h(delta, 1), i.e. a first-order contraction toward the manifold with time constant at most tau_c. Saturation of the voltage loop or of the current limiter after clearing is allowed only if C2 still holds.
- C3: tau_c <= tau* of the cell; then the cell's proved time for (0, tau*] (band variant) applies.

Measured on simulated trajectories (`verify/vloop2_contract.py`, seed 13, one member per cell-sag with a reduced-model proof, P0 = 1.0): tau_c = max over post-fault samples with |e| > 2e-3 of |e| / (|dh/dt| - d|e|/dt), infinite if some sample has d|e|/dt >= |dh/dt| (moving away from or standing off the manifold). This is evidence on those trajectories, not a proof that a structure meets the contract everywhere.

| structure | rest error max | members | C1 band holds | tau_c finite | tau_c median (finite) | covered by contract + proof | slips when covered | slips at T_red (all) |
|---|---|---|---|---|---|---|---|---|
| S1_cascade_fast | 2.8e-15 | 576 | 0 | 0 | - | 0 | 0 | 54 |
| S1_cascade_slow | 1.7e-15 | 576 | 0 | 0 | - | 0 | 0 | 130 |
| S2_aw_20ms | 0.0e+00 | 576 | 576 | 426 | 0.020, 0.020, 0.019 s by sag | 358 | 0 | 0 |
| S2_aw_80ms | 0.0e+00 | 576 | 576 | 414 | 0.080, 0.080, 0.080 s by sag | 186 | 0 | 3 |
| S3_study_ki20 | 5.6e-16 | 576 | 576 | 576 | 0.074, 0.073, 0.073 s by sag | 123 | 0 | 1 |

- S1_cascade_fast: Vf 0.05: E during fault 0.500 to 1.054, C2 violated on up to 39% of post-fault samples; Vf 0.3: E during fault 0.500 to 1.055, C2 violated on up to 40% of post-fault samples; Vf 0.5: E during fault 0.582 to 1.057, C2 violated on up to 40% of post-fault samples.
- S1_cascade_slow: Vf 0.05: E during fault 0.500 to 1.057, C2 violated on up to 52% of post-fault samples; Vf 0.3: E during fault 0.500 to 1.058, C2 violated on up to 50% of post-fault samples; Vf 0.5: E during fault 0.577 to 1.059, C2 violated on up to 54% of post-fault samples.
- S2_aw_20ms: Vf 0.05: E during fault 0.979 to 1.062, C2 violated on up to 28% of post-fault samples; Vf 0.3: E during fault 0.979 to 1.144, C2 violated on up to 27% of post-fault samples; Vf 0.5: E during fault 0.980 to 1.145, C2 violated on up to 30% of post-fault samples.
- S2_aw_80ms: Vf 0.05: E during fault 0.979 to 1.062, C2 violated on up to 9% of post-fault samples; Vf 0.3: E during fault 0.979 to 1.094, C2 violated on up to 8% of post-fault samples; Vf 0.5: E during fault 0.980 to 1.097, C2 violated on up to 5% of post-fault samples.
- S3_study_ki20: Vf 0.05: E during fault 0.980 to 1.250, C2 violated on up to 0% of post-fault samples; Vf 0.3: E during fault 0.980 to 1.250, C2 violated on up to 0% of post-fault samples; Vf 0.5: E during fault 0.980 to 1.250, C2 violated on up to 0% of post-fault samples.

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
