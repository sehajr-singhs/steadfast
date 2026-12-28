# P2 result: joint ride-through certificate, voltage-loop generalization, estimator bias

Scripts: `verify/joint.py` (+ C port `verify/jointkern.c`), `verify/joint_sound.py`, `verify/export_joint.py`,
`guard/steadfast_guard.c` (`hf_guard_admit_joint`), `guard/test_guard.c`, `verify/vloop.py`, `verify/vloop_sound.py`,
`adapters/openibr/sil/run_sil.py` (`bias`, `estimator_rerun`, `estimator_fixed`, `closed_fixed`), `verify/make_result_p2.py`
(this file). Phasor model of one inverter on a Thevenin grid throughout, except section 3 (OpenIBR EMT SIL).

## 1. One certificate for sag + phase jump + frequency ramp

Disturbance class, all at once: the grid voltage sags to Vf (0.05, 0.3 or 0.5 pu) for any time up to T; a grid phase
jump of any size up to +-theta_m at fault inception that is undone at clearing; and a grid frequency deviation that
starts at 0, moves monotonically (any shape, any duration) to a final offset of at most df_m with |ROCOF| <= r at every
instant, then stays there. The proved time T holds for every member of the cell (H x D x Xg = 1/SCR x P0 box).

Method (`verify/joint.py`). In the rotor-angle frame of the nominal reference the frequency ramp is an input in the angle
equation, delta' = W0 (w - w_g(t)), w_g = df / 60. Fault-on: validated interval integration with that input bounded by
|w_g(t)| <= min(rho t, w_m) (rho = r / 60, w_m = df_m / 60). Post-fault, with w~ = w - w_g(t) the system is the healthy
one with a moving power p(t) = P0 - D w_g(t) and an inertial input -2H w_g'. Energy W = H w~^2 + V_p(t)(delta), with V
built against a lower bound of P - p over p in [P0 - D w_m, P0 + D w_m] (the cells3d.py construction) and one reference
angle u_lo for all p. Along trajectories dW/dt <= H^2 w_g'^2 / D + (u_lo - delta_L) D |w_g'| / W0, and with
w_g'^2 <= rho |w_g'| and int |w_g'| dt <= w_m (monotone) the total rise after clearing is at most
dW = (H^2 / D) rho w_m + (u_lo - delta_L) D w_m / W0, whatever the ramp's duration. delta_L is a left barrier where a lower
bound of V_p is >= 0 for every p. If sup W at clearing + dW < 0 the angle can never reach u_lo or delta_L. The jump size
is a proof dimension (slices of 4.17 deg; each slice starts from the pre-fault bracket shifted by the slice and
its clearing box is shifted back). Branch and bound on H and D (depth 1), 4 Xg cells per grid SCR interval,
P0 cells [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]. 580304 boxes, 1244 s on the laptop (8 processes, C kernel).
C kernel vs Python reference: 40 of 40 random boxes identical (max difference 0.0).

Proved time [ms] over all (Xg, H, D) cells of each power cell: cells with a nonzero proof, then min / median / max over them.

| level | P0 0.4 to 0.5 | P0 0.5 to 0.6 | P0 0.6 to 0.7 | P0 0.7 to 0.8 | P0 0.8 to 0.9 | P0 0.9 to 1.0 |
|---|---|---|---|---|---|---|
| sag only | 240/240: 24.0 / 58.5 / 124.8 | 240/240: 22.2 / 52.3 / 108.0 | 240/240: 20.4 / 44.5 / 89.4 | 240/240: 18.2 / 37.2 / 72.2 | 240/240: 10.2 / 26.9 / 55.0 | 216/240: 3.0 / 17.8 / 37.8 |
| sag + 10 deg jump | 240/240: 12.8 / 37.3 / 88.4 | 240/240: 11.6 / 33.2 / 74.4 | 240/240: 10.2 / 27.6 / 59.2 | 240/240: 8.4 / 21.4 / 44.6 | 240/240: 4.6 / 14.4 / 31.0 | 156/240: 2.0 / 7.2 / 15.8 |
| sag + 25 deg jump | 240/240: 11.2 / 32.8 / 78.0 | 240/240: 10.0 / 28.9 / 64.8 | 240/240: 8.6 / 23.8 / 50.4 | 240/240: 7.0 / 17.6 / 36.4 | 240/240: 2.0 / 11.0 / 23.8 | 132/240: 1.0 / 3.9 / 9.0 |
| sag + 5 Hz/s to 0.2 Hz | 164/240: 1.8 / 34.6 / 57.0 | 140/240: 5.8 / 29.6 / 44.4 | 103/240: 3.0 / 24.2 / 33.6 | 65/240: 4.8 / 17.6 / 25.6 | 36/240: 2.2 / 10.8 / 16.6 | 8/240: 1.6 / 6.0 / 7.0 |
| sag + 25 deg jump + 1 Hz/s to 0.2 Hz | 204/240: 3.0 / 22.7 / 52.8 | 155/240: 6.2 / 20.8 / 36.2 | 126/240: 4.2 / 13.0 / 24.4 | 73/240: 1.2 / 8.0 / 15.4 | 18/240: 1.6 / 3.4 / 4.4 | 0/240 |
| sag + 25 deg jump + 5 Hz/s to 0.2 Hz | 152/240: 1.0 / 19.3 / 29.8 | 110/240: 6.8 / 15.8 / 22.0 | 79/240: 2.4 / 10.4 / 16.0 | 43/240: 0.6 / 7.0 / 10.2 | 8/240: 1.6 / 2.7 / 3.0 | 0/240 |

Soundness by simulation (`verify/joint_sound.py`): one random member of every cell with a proof above 1 ms, at the
proved time minus 1 ms, at every corner of its disturbance class (jump -theta_m / 0 / +theta_m; ramp at full ROCOF to
+df_m and to -df_m, and at ROCOF / 4 to -df_m).

| level | cells simulated | disturbance corners | faults simulated | slips |
|---|---|---|---|---|
| sag only | 4248 | 1 | 4248 | 0 |
| sag + 10 deg jump | 4068 | 3 | 12204 | 0 |
| sag + 25 deg jump | 3993 | 3 | 11979 | 0 |
| sag + 5 Hz/s to 0.2 Hz | 1548 | 3 | 4644 | 0 |
| sag + 25 deg jump + 1 Hz/s to 0.2 Hz | 1728 | 9 | 15552 | 0 |
| sag + 25 deg jump + 5 Hz/s to 0.2 Hz | 1171 | 9 | 10539 | 0 |
| total | | | 59166 | 0 |

### Mapping onto IEEE 2800-2022

I could not access the text of IEEE 2800-2022 from this machine (the standard is paywalled and the public summaries I
tried did not load), so no clause numbers are cited here. The requirement values used are the ones already in this repo:
a 25 deg phase jump (`verify/phasejump_ieee.py`) and a 5 Hz/s ROCOF (the IEEE 2800 mention in `verify/freq_event.py`).
The sag durations the standard requires are not used; the table gives the proved time and the guard compares it with
whatever t_req the caller sets. Read against those two values:

- sag + 25 deg jump: cells with a proof per power cell P0 0.4-0.5: 240/240, P0 0.5-0.6: 240/240, P0 0.6-0.7: 240/240, P0 0.7-0.8: 240/240, P0 0.8-0.9: 240/240, P0 0.9-1.0: 132/240.
- sag + 25 deg jump + 5 Hz/s to 0.2 Hz: cells with a proof per power cell P0 0.4-0.5: 152/240, P0 0.5-0.6: 110/240, P0 0.6-0.7: 79/240, P0 0.7-0.8: 43/240, P0 0.8-0.9: 8/240, P0 0.9-1.0: 0/240.
- sag + 5 Hz/s to 0.2 Hz: cells with a proof per power cell P0 0.4-0.5: 164/240, P0 0.5-0.6: 140/240, P0 0.6-0.7: 103/240, P0 0.7-0.8: 65/240, P0 0.8-0.9: 36/240, P0 0.9-1.0: 8/240.

The frequency part is limited to a 0.2 Hz final offset: with the damping D acting against the nominal frequency, a
persistent offset shifts the operating power by D df / 60, and in the first run (independent jumps, below) no cell with a
0.5 Hz offset was proved: sag + 25 deg jumps + 1 Hz/s to 0.5 Hz: 0 cells, sag + 25 deg jumps + 5 Hz/s to 0.5 Hz: 0 cells, sag + 25 deg jumps + 5 Hz/s to 1 Hz: 0 cells.

### Guard

`hf_guard_admit_joint(scr_lo, scr_hi, p0, H, D, t_req, theta_deg, rocof_hz_s, df_hz)` uses every stored level whose
class contains the request and returns the largest bound (each is a proof); it rejects requests outside every level,
p0 outside the power cells, and SCR, H or D outside the table. Table: `guard/steadfast_joint_autogen.h`.
`guard/test_guard.exe`: 10185 checks, 0 failed; joint call over an SCR +-20% interval 158 ns on the laptop (x86, -O2; not an embedded timing claim).

## 2. Does the 2-state certificate stay sound with a voltage loop?

3-state family (`verify/vloop.py`): the EMF magnitude becomes a state, tau_v E' = E_ref - E, E(0) = 1. While the fault is
on the voltage controller may put E_ref anywhere in [1.0, 1.25] (any signal; 1.25 is the EMF cap of the
generalization study); after clearing E_ref = 1. Composite function V3 = W + c (E - 1)^2 with W the 2-state energy and
c = L_E^2 tau_v / (8 D), L_E an analytic Lipschitz bound of P in E over the cell: dV3/dt <= 0 after clearing, so the
2-state barrier holds if sup W + c (E_c - 1)^2 < 0 at clearing. The fault-on part is the interval integration with E as a
bounded input. Three questions per (Xg, H, D) cell and sag (P0 = 1.0, 4 Xg cells per grid SCR interval):

- Fast loop, every tau_v <= tau_star (E can reach 1.25 at once): covered in 0 of 720 cell-sags. The proved
  time with E free in [1, 1.25] is a median 0.71 of the 2-state time T2 (range 0.54 to 0.88), never the required 0.9 T2,
  because under current limiting a higher EMF lowers the power at a given angle (more acceleration during the fault).
  So no tau_star exists: the fast-loop statement could not be proved for any cell.
- Slow loop, every tau_v >= tau_min (E rises at most 1 - exp(-t / tau_v) of the way): covered (proved time >= 0.9 T2
  on every tau_v interval from tau_min up to infinity) in 675 of 720; tau_min distribution: 0.2 s: 4, 0.5 s: 76, 1.0 s: 144, 2.0 s: 126, 5.0 s: 325; not covered: 45.
- Anti-windup (reference held while the limiter is active): proved for every tau_v in 552 of 720 cell-sags (the 2-state
  enclosure is saturated at every step up to T2, so E stays 1 until clearing and the 3-state model is the 2-state one).

T2 here is the 2-state proved time of the same coarse cell with the same enclosure, a median 0.60 of the finer guard table value (16 Xg cells per interval, branch and bound);
T2 is the edge of that proof, which is why the covered test uses 0.9 T2.

Generalization study comparison: its loop is an integrator (ki = 20) on the terminal voltage, effective first-order
time constant 1 / (ki dVt/dE) = 0.060 to 0.100 s (median 0.067 s) over its
operating points. Those values are below every tau_min found here, and the integrator keeps E away from 1 after clearing,
so it is outside the proved family. The study's 0 false certifications in 42,120 faults remain a sweep result, not a proof.

Simulation (`verify/vloop_sound.py`, one random member per cell-sag, fault at the proved time minus 1 ms):

| case | covered by a proof | faults | slips |
|---|---|---|---|
| slow_at_tau_min | yes | 675 | 0 |
| slow_below | no (0.99 tau_min) | 675 | 0 |
| aw_tau_1ms | yes | 552 | 0 |
| aw_tau_50ms | yes | 552 | 0 |
| vt_loop_50ms_not_covered | no | 720 | 0 |

## 3. SIL estimator bias: cause and fix

Cause: clipping in the voltage channel of the ADC model. OpenIBR's harness network has no filter capacitor at the PCC,
so the PCC voltage carries large high-frequency content from the 5 kHz controller output; sampled peaks before the fault
reached SCR 1.5: 2.99 pu (17828 of 204000 samples clipped), SCR 3: 2.40 pu (13413 of 204000 samples clipped), SCR 5: 2.14 pu (8144 of 204000 samples clipped), SCR 10: 1.39 pu (0 of 204000 samples clipped) against the 1.5 pu full scale. Clipping is a nonlinearity the dq filters cannot undo, and it
is worse on weaker grids (larger ripple), which matches the bias pattern. Checked candidates (`sil_bias.json`, seed 1, no fault):

| variant | SCR 1.5 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|
| default (published) | -9.2% | -19.5% | -12.9% | +0.7% |
| estimator reads the plant directly (no ADC, no delay, no noise) | +0.3% | +0.1% | +0.6% | +0.4% |
| estimator reads the ADC without the transport delay | -9.1% | -19.5% | -12.9% | +0.7% |
| estimator reads the plant through quantization only (12 bit, 1.5 pu range, no noise) | -10.3% | -21.2% | -12.6% | +0.5% |
| estimator reads the plant plus noise only (no quantization, no clipping) | -0.5% | -0.5% | +0.8% | +0.1% |
| estimator frame at exactly 60 Hz | -8.9% | -19.1% | -13.3% | +0.5% |
| instrumental variables (dither phase as instrument) | -22.8% | -24.4% | -18.5% | -4.4% |
| estimator channel, 1.5 pu range, 1 kHz anti-aliasing filter | -26.0% | -1.1% | +0.3% | +0.9% |
| estimator channel, 4 pu range, 1 kHz anti-aliasing filter | -26.0% | -1.0% | +0.4% | +0.9% |
| estimator channel, 4 pu range, 1 kHz anti-aliasing filter, frame at 60 Hz | +0.5% | +0.4% | +0.4% | +0.9% |
| estimator channel, 3.5 pu range | +0.5% | +0.6% | +1.2% | +1.1% |
| estimator channel, 4 pu range (the fix) | +0.4% | +0.6% | +1.2% | +1.1% |

- Measurement frame: putting the frame at exactly 60 Hz does not remove the bias. Dither phase reference: using the dither
  phase as an instrument makes it worse. Transport delay: removing the delay from the estimator's samples changes nothing
  (it is common to V and I). Voltage reference vs measured voltage: the regression already uses the measured PCC voltage
  (`v_ac` from the plant, through the ADC), not the converter's reference. Noise alone: no bias. Quantization path with its
  1.5 pu range: the full bias. The plant read directly: no bias.
- Fix: the estimator gets its own sensing channel (same 12-bit resolution, noise level and 2-sample delay) with a 4 pu
  voltage range. The controller's ADC path is unchanged. The 4 pu value was chosen from the peaks above, which come from the
  evaluation runs themselves.
- A 1 kHz anti-aliasing filter instead of the wider range fixes SCR 3 to 10 but not SCR 1.5 (-26%). With the frame at
  exactly 60 Hz it is fine, so the filter exposes a second, latent sensitivity: the estimator frame keeps the PLL frequency
  it had when the RLS started. I did not fix that (two attempts, below, made it worse).

Estimator accuracy before and after (40 runs each, SCR 1.5 to 10, 5 seeds, no fault, value at the commit time). The
default path rerun with the modified host reproduces the published `sil_estimator.json` exactly: True.

| SCR | error % before (mean, min to max) | after | SCR_lo min before | after | SCR_hi max before | after | bound coverage before | after |
|---|---|---|---|---|---|---|---|---|
| 1.5 | -11.8 (-14.6 to -9.2) | +0.3 (-0.0 to +0.6) | 0.78 | 1.22 | 4.41 | 1.95 | 100.0% | 100.0% |
| 2 | -18.1 (-18.4 to -17.3) | -0.0 (-0.7 to +0.4) | 1.02 | 1.56 | 4.04 | 2.72 | 100.0% | 100.0% |
| 2.5 | -16.5 (-17.8 to -15.8) | -0.1 (-0.6 to +0.4) | 1.24 | 1.48 | 6.88 | 8.03 | 100.0% | 100.0% |
| 3 | -20.2 (-21.5 to -19.5) | +0.2 (-0.2 to +0.6) | 1.47 | 1.95 | 5.88 | 6.50 | 100.0% | 100.0% |
| 4 | -18.4 (-19.6 to -17.5) | +0.8 (+0.5 to +1.1) | 1.54 | 1.61 | unbounded | unbounded | 100.0% | 100.0% |
| 5 | -12.6 (-12.9 to -12.2) | +1.1 (+0.7 to +1.6) | 2.07 | 2.12 | unbounded | unbounded | 100.0% | 100.0% |
| 7 | -4.8 (-5.8 to -3.8) | +2.1 (+0.9 to +3.6) | 2.99 | 2.75 | unbounded | unbounded | 100.0% | 100.0% |
| 10 | +0.3 (-0.3 to +0.7) | +0.5 (-0.0 to +1.1) | 8.16 | 8.10 | 12.44 | 12.48 | 100.0% | 100.0% |

Guarded closed-loop sweep (75 EMT runs each: 5 SCR x 3 sags x 5 durations, t_req 0.3 s, seed 1):

| | runs | rode through | guard admitted a setting | admitted and slipped | no certified setting, by SCR |
|---|---|---|---|---|---|
| published estimator (`sil_closed.json`) | 75 | 75 | 30 | 0 | {1.5: 15, 2: 15, 3: 15} |
| fixed sensing channel (`sil_closed_fixed.json`) | 75 | 75 | 45 | 0 | {1.5: 15, 2: 15} |

The published SIL files and `RESULT_SIL.md` are unchanged; the new numbers are only in the new JSON files and here.

## What did not work, and limits

- Independent jumps: a first joint run (`verify/joint_v1_independent_jumps.json`, kept as a record, made by an earlier version of joint.py with branch depth 2) let the phase jump at
  clearing be independent of the one at inception, each up to the level's size. Cells with a proof, 25 deg: P0 0.4-0.5: 0/240, P0 0.5-0.6: 0/240, P0 0.6-0.7: 0/240, P0 0.7-0.8: 0/240, P0 0.8-0.9: 0/240, P0 0.9-1.0: 0/240;
  10 deg: P0 0.4-0.5: 240/240, P0 0.5-0.6: 240/240, P0 0.6-0.7: 240/240, P0 0.7-0.8: 156/240, P0 0.8-0.9: 0/240, P0 0.9-1.0: 0/240. The kept class undoes the
  inception jump at clearing; a jump that persists after clearing (switching) is covered only without a sag, by
  `verify/phasejump.py`.
- The frequency part is weak: 0.2 Hz final offset at most, because damping against the nominal frequency turns a
  persistent offset into a power shift, and the bound on the energy rise uses the whole strip width.
- Voltage loop: the fast-loop (tau_v <= tau_star) statement asked for could not be proved for any cell; only the slow side
  (tau_v >= tau_min, 0.2 to 5.0 s) and the anti-windup variant. The study's loops (0.060 to 0.100 s) are in the gap.
- Estimator: two frame fixes were tried and dropped: locking the frame to the fitted EMF rotation (FLL on the RLS slope),
  and a 1 s moving average of the PLL frequency for the frame. Both made the error larger in single test runs; the code
  was removed and those runs are not kept as results. The estimator interval is still an assumption-based bound, not a proof.
- The guard source changed (new function), so the guard SHA-256 in the published `sil_footprint.json` no longer matches
  the current file; the SIL only calls `hf_guard_admit_snap`, and a default SIL run still reproduces `sil_estimator.json`.
- Same assumptions as P1: one equilibrium crossing in the pre-fault bracket (sampled, not proved); rounding not directed.

## Reproduce

```
cd verify && gcc -O2 -shared -o jointkern.dll jointkern.c && python joint.py check && python joint.py
python joint_sound.py && python export_joint.py && python vloop.py && python vloop_sound.py
cd ../guard && gcc -std=c99 -O2 -o test_guard test_guard.c steadfast_guard.c && ./test_guard > test_guard.json
cd ../adapters/openibr/sil && sh build.sh && python run_sil.py bias && python run_sil.py estimator_rerun
python run_sil.py estimator_fixed && python run_sil.py closed_fixed
cd ../../../verify && python make_result_p2.py
```
