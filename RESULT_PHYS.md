# Physics extensions: electro-thermal current headroom and unbalanced faults

Scripts: `verify/phys/thermal.py`, `verify/phys/cellphys.c` (box integrator), `verify/phys/physcommon.py`, `verify/phys/check_kernel.py`, `verify/phys/headroom.py`, `verify/phys/combine_headroom.py`, `verify/phys/unbalanced.py`, `verify/phys/export_phys.py`, `bench/phys_soundness.py`, `bench/phys_tightness.py`, `guard/steadfast_guard.c`, `guard/test_guard.c`, `verify/phys/make_result_phys.py` (this file). Data: `verify/phys/*.json`, `bench/phys_soundness.json`, `bench/phys_tightness.json`, `guard/test_guard.json`.

Same phasor model of one generic grid-forming inverter as the rest of the repository. Not EMT, not hardware.

## Summary

- Thermal-aware short-term current limit: over 10560 rated-power cells (80 SCR cells x 12 (H, D) cells x 11 Tj0 cells from 65 to 120 C) the certified ride-through time with the best proved limit is a median 1.04 times the one at the fixed 1.2 pu cap (range 1.00 to 1.06; median gain 1.0 ms, largest 2.6 ms). The thermal-aware limit is never worse than the fixed one (cells where the fixed one is better: 0), since 1.2 pu is one of the candidates.
- Soundness by simulation through the C guard: 1731 faults at the proved time minus 1 ms with the chosen limit (295 of 295 proved samples above 1.2 pu): **0 slips**; 3462 junction temperature runs on the datasheet's 4-term network: **0 thermal violations** (max Tj 147.6 C, limit 150 C).
- Unbalanced faults (SLG, LL, LLG) with a dual-sequence limit |I1| + |I2| <= 1.2 pu and the 2-omega ripple as a bounded disturbance: proved on the same 80 x 12 cells. Simulation: 11760 faults (9408 with the real ripple at 4 phases, 2352 with the worst constant disturbance): **0 slips**.
  - SLG: proved time / balanced proved time (min over the three voltages each, same cell): median 0.65, range 0.54 to 0.99.
  - LL: proved time / balanced proved time (min over the three voltages each, same cell): median 0.61, range 0.52 to 0.67.
  - LLG: proved time / balanced proved time (min over the three voltages each, same cell): median 0.59, range 0.51 to 0.79.
- Guard: 5611 checks, 0 failed. New calls `hf_guard_current_limit` and `hf_guard_admit_fault`; every earlier function is unchanged.

## 1. Electro-thermal headroom

### Device and loss model

Device: **Infineon FF6MR12W2M1H_B11**, final datasheet rev 1.10, 2025-03-14, [https://www.infineon.com/assets/row/public/documents/24/49/infineon-ff6mr12w2m1h-b11-datasheet-de.pdf](https://www.infineon.com/assets/row/public/documents/24/49/infineon-ff6mr12w2m1h-b11-datasheet-de.pdf). 1200 V, IDN = 150 A, IDRM = 300 A, SiC trench MOSFET half bridge. The model is one switch position (one MOSFET die with its body diode).

| parameter | value | source |
|---|---|---|
| R_DS(on), ID = 150 A, VGS = 18 V | 5.4 / 8.7 / 11.6 mOhm at 25 / 125 / 175 C | table 5 |
| R_on(Tj) between them | chords (the R_DS(on)(Tj) curve is convex, so chords lie above it) | figure R_DS(on) = f(Tvj) |
| current factor k(Ipk) | 1 + 0.13 max(0, (Ipk - 150 A)/150 A) | figure R_DS(on) = f(ID): 13.1/11.6 at 175 C, 300 A |
| E_on + E_off <= a + b i | a = 0.60 mJ, b = 21.33 uJ/A (7.0 mJ at 300 A) | figures E_on, E_off = f(ID), 175 C, 600 V, RGon 2.7 ohm, RGoff 0.51 ohm; table at 150 A: 2.67 + 0.445 mJ |
| E_rec <= a + b i | a = 0.60 mJ, b = 5.00 uJ/A (2.1 mJ at 300 A) | figure E_rec = f(ISD), 175 C, tdead 1 us; table at 150 A: 1.16 mJ |
| body diode V_SD | <= 5.5 V | table 7 (max 5.35 V at 150 A) and figure (about 4.8 V at 300 A) |
| Z_thJH Foster, 4 terms | r = [0.0201, 0.0845, 0.22, 0.0214] K/W, tau = [0.00132, 0.0202, 0.202, 2.09] s (sum 0.346 = R_thJH 0.346) | figure Z_th = f(t), table 5 |
| Tvj,op | up to 175 C, above 150 C only under overload (AN 2021-13) | table 5 and note |
| switching frequency f_sw | 20 kHz | design choice |
| dead time | 1.0 us | = the datasheet's switching-loss test condition |
| DC link | 600 V | = the datasheet's switching test voltage, so no voltage scaling of E_sw |
| heat sink T_H | 65 C, constant over the event | = the datasheet's IDDC rating condition |
| junction limit T_LIM | 150 C | the normal Tvj,op limit (the overload extension to 175 C is not used) |
| 1 pu current | 166.7 A peak (117.9 A rms) | chosen so that 1.8 pu reaches IDRM = 300 A, which keeps every current inside the datasheet curves |

Loss per die, sinusoidal current of RMS I (pu x base) and peak Ipk, synchronous rectification:

    P_loss = 1/2 R_on(Tj) k(Ipk) I^2  +  f_sw [ (a_ts + a_rr)/2 + (b_ts + b_rr) Ipk / pi ]  +  2 f_sw t_dead V_SD Ipk / pi

The first term is the conduction loss I_rms^2 R_on(Tj) of the leg shared by the two switches (each conducts half the time on average); the second is f_sw E_sw(V, I) averaged over the half cycle in which this die hard-switches (E_on + E_off) or recovers (E_rec); the third is body-diode conduction in the two dead times per period.

| limit [pu] | loss bound at T_LIM [W] | loss at 100 C [W] | steady-state Tj bound [C] |
|---|---|---|---|
| 1.2 | 165.4 | 141.7 | 122.2 |
| 1.3 | 189.5 | 161.3 | 130.6 |
| 1.4 | 215.6 | 182.4 | 139.6 |
| 1.5 | 243.8 | 205.1 | 149.3 |
| 1.6 | 274.1 | 229.5 | 159.8 |
| 1.7 | 306.6 | 255.7 | 171.1 |
| 1.8 | 341.4 | 283.5 | 183.1 |

So the static 1.2 pu cap is a continuous rating with margin (steady state at most 122.2 C), and 1.5 pu or more is not continuous-safe. The question is how long the higher limits are safe.

### 2-state Foster model

Fitted to the datasheet's 4-term Z_th as an upper envelope (linear program over r for a grid of tau pairs): r = (0.06703, 0.26435) K/W, tau = (0.00354, 0.13916) s. Z2(t) >= Z4(t) checked for 0 <= t <= 1 s with a monotone bracket (Z2 at each grid point against Z4 at the next) plus a slope argument near t = 0: True. Over 1 to 250 ms Z2/Z4 is a median 1.145 (max 1.377). At 250 ms: Z2 = 0.2875, Z4 = 0.2632 K/W.

### Thermal proof

For a limit Imax during a fault of length t and 1.2 pu after it, the junction temperature is bounded by

    Tj(s) <= T_H + F(s) + Pbar Z2(s)                                          (during the fault, s <= t)
    Tj(s) <= T_H + F(s) + P12 Z4(s) + (Pbar - P12) (Z4(s) - Z4(s - t))      (after clearing, s >= t, up to 60 s plus a tail bound)

Pbar and P12 are the loss bounds at Imax and 1.2 pu with R_on at T_LIM (valid as long as Tj stays below T_LIM, which the bound itself then proves, by continuity). F(s) is the largest free response of the datasheet network over every split of Tj0 - T_H between its nodes, with each node capped at r_i P12. The cap is the pre-fault assumption: before the fault the current stayed within the static 1.2 pu cap, so each Foster node (a first-order lag driven by r_i P >= 0) is at most r_i P12. Under it Tj0 cannot exceed 122.2 C, and hotter Tj0 cells get no proof. The worst split fills the slowest nodes first. The proved thermal time t_th is the longest t (0.2 ms grid, cap 250 ms) with both bounds below T_LIM.

t_th [ms] (250.0 = the cap; Tj0 cell [lo, hi] C, the proof uses hi):

| limit [pu] | 65-70 | 70-75 | 75-80 | 80-85 | 85-90 | 90-95 | 95-100 | 100-105 | 105-110 | 110-115 | 115-120 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.2 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 |
| 1.3 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 |
| 1.4 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 |
| 1.5 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 | 250.0 |
| 1.6 | 250.0 | 250.0 | 246.0 | 224.6 | 202.2 | 179.2 | 155.4 | 131.6 | 131.4 | 131.4 | 131.4 |
| 1.7 | 192.0 | 178.0 | 163.8 | 149.0 | 133.6 | 117.8 | 101.8 | 85.4 | 85.0 | 84.6 | 84.2 |
| 1.8 | 143.6 | 132.4 | 121.2 | 109.4 | 97.4 | 85.2 | 72.6 | 59.8 | 59.0 | 58.0 | 57.0 |

Tj0 cells above 120 C: t_th = 0 for every limit (not reachable under the pre-fault assumption).

### Energy proof with a raised fault-on limit

The limit applies during the fault and returns to 1.2 pu at clearing, so the post-fault energy function and basin condition are exactly those of `verify/cells3d.py`; only the fault-on power enclosure changes (the angle and Xg Lipschitz bounds are re-derived with the larger limit). `cellphys.c` with limit 1.2 pu and no disturbance reproduces `cellkern.c` exactly on 360 of 360 random boxes (max difference 0.0); the 1.2 pu slice of the new rated table equals `verify/cells3d.json` in 960 of 960 values.

Rated power, 80 SCR cells x 12 (H, D) cells, min over the three sags, energy proof only [ms]:

| fault-on limit [pu] | median | min | max | median ratio to 1.2 pu |
|---|---|---|---|---|
| 1.2 | 28.4 | 6.4 | 60.2 | 1.00 |
| 1.3 | 28.6 | 6.4 | 60.4 | 1.01 |
| 1.4 | 28.7 | 6.4 | 60.8 | 1.01 |
| 1.5 | 28.9 | 6.4 | 61.0 | 1.02 |
| 1.6 | 29.1 | 6.4 | 61.4 | 1.02 |
| 1.7 | 29.2 | 6.2 | 61.8 | 1.03 |
| 1.8 | 29.4 | 6.2 | 62.2 | 1.04 |

### Combined: certified CCT, thermal-aware limit vs the fixed 1.2 pu cap

Per cell the proved time with limit Imax is min(energy proof, thermal proof). Fixed cap: Imax = 1.2. Thermal-aware: the best Imax in the grid 1.2, 1.3, ..., 1.8 for that cell and Tj0 cell.

| Tj0 cell [C] | median fixed [ms] | median thermal-aware [ms] | median ratio | limit chosen (count of cells per pu value) |
|---|---|---|---|---|
| 65-70 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 73, 1.8: 609 |
| 70-75 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 73, 1.8: 609 |
| 75-80 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 73, 1.8: 609 |
| 80-85 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 73, 1.8: 609 |
| 85-90 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 73, 1.8: 609 |
| 90-95 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 73, 1.8: 609 |
| 95-100 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 73, 1.8: 609 |
| 100-105 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 136, 1.8: 546 |
| 105-110 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 154, 1.8: 528 |
| 110-115 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 164, 1.8: 518 |
| 115-120 | 28.4 | 29.4 | 1.04 | 1.2: 69, 1.3: 68, 1.4: 51, 1.5: 45, 1.6: 45, 1.7: 172, 1.8: 510 |

Per sag depth (the tables use the minimum over the three sags, which is almost always the deepest):

| sag [pu] | median fixed [ms] | median thermal-aware [ms] | median ratio | max ratio | max gain [ms] | cells where the thermal proof caps 1.8 pu |
|---|---|---|---|---|---|---|
| 0.05 | 28.4 | 29.4 | 1.04 | 1.06 | 2.6 | 347 |
| 0.3 | 32.2 | 35.8 | 1.09 | 1.18 | 11.2 | 697 |
| 0.5 | 40.2 | 44.6 | 1.08 | 1.28 | 21.6 | 1506 |

Whole SCR grid interval (min over its 16 sub-cells), H 4 to 8 s, D 20 to 40, fixed / thermal-aware [ms]:

| SCR | 65-70 | 70-75 | 75-80 | 80-85 | 85-90 | 90-95 | 95-100 | 100-105 | 105-110 | 110-115 | 115-120 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.5 to 2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 | 18.2 / 18.2 |
| 2 to 3 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 | 35.8 / 36.8 |
| 3 to 5 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 | 49.2 / 51.8 |
| 5 to 10 | 57.0 / 59.4 | 57.0 / 59.4 | 57.0 / 59.4 | 57.0 / 59.4 | 57.0 / 59.4 | 57.0 / 59.4 | 57.0 / 59.4 | 57.0 / 59.4 | 57.0 / 59.0 | 57.0 / 59.0 | 57.0 / 59.0 |
| 10 to inf | 59.0 / 60.4 | 59.0 / 60.4 | 59.0 / 60.4 | 59.0 / 60.4 | 59.0 / 60.4 | 59.0 / 60.4 | 59.0 / 60.4 | 59.0 / 60.2 | 59.0 / 60.2 | 59.0 / 60.2 | 59.0 / 60.2 |

Largest proved limit I_max(Tj0, t) [pu] over the whole SCR interval 3 to 5, per (H, D) cell (0 = nothing proved, not even 1.2 pu):

t = 20ms:

| Tj0 cell | H 0.5 to 1, D 5 to 10 | H 0.5 to 1, D 10 to 20 | H 0.5 to 1, D 20 to 40 | H 1 to 2, D 5 to 10 | H 1 to 2, D 10 to 20 | H 1 to 2, D 20 to 40 | H 2 to 4, D 5 to 10 | H 2 to 4, D 10 to 20 | H 2 to 4, D 20 to 40 | H 4 to 8, D 5 to 10 | H 4 to 8, D 10 to 20 | H 4 to 8, D 20 to 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 65-70 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 70-75 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 75-80 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 80-85 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 85-90 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 90-95 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 95-100 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 100-105 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 105-110 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 110-115 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| 115-120 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |

t = 40ms:

| Tj0 cell | H 0.5 to 1, D 5 to 10 | H 0.5 to 1, D 10 to 20 | H 0.5 to 1, D 20 to 40 | H 1 to 2, D 5 to 10 | H 1 to 2, D 10 to 20 | H 1 to 2, D 20 to 40 | H 2 to 4, D 5 to 10 | H 2 to 4, D 10 to 20 | H 2 to 4, D 20 to 40 | H 4 to 8, D 5 to 10 | H 4 to 8, D 10 to 20 | H 4 to 8, D 20 to 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 65-70 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 70-75 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 75-80 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 80-85 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 85-90 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 90-95 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 95-100 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 100-105 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 105-110 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 110-115 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |
| 115-120 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 1.8 | 1.8 |

t = 60ms:

| Tj0 cell | H 0.5 to 1, D 5 to 10 | H 0.5 to 1, D 10 to 20 | H 0.5 to 1, D 20 to 40 | H 1 to 2, D 5 to 10 | H 1 to 2, D 10 to 20 | H 1 to 2, D 20 to 40 | H 2 to 4, D 5 to 10 | H 2 to 4, D 10 to 20 | H 2 to 4, D 20 to 40 | H 4 to 8, D 5 to 10 | H 4 to 8, D 10 to 20 | H 4 to 8, D 20 to 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 65-70 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 70-75 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 75-80 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 80-85 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 85-90 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 90-95 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 95-100 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 100-105 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 105-110 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 110-115 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 115-120 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |

t = 80ms:

| Tj0 cell | H 0.5 to 1, D 5 to 10 | H 0.5 to 1, D 10 to 20 | H 0.5 to 1, D 20 to 40 | H 1 to 2, D 5 to 10 | H 1 to 2, D 10 to 20 | H 1 to 2, D 20 to 40 | H 2 to 4, D 5 to 10 | H 2 to 4, D 10 to 20 | H 2 to 4, D 20 to 40 | H 4 to 8, D 5 to 10 | H 4 to 8, D 10 to 20 | H 4 to 8, D 20 to 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 65-70 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 70-75 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 75-80 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 80-85 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 85-90 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 90-95 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 95-100 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 100-105 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 105-110 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 110-115 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 115-120 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |

t = 100ms:

| Tj0 cell | H 0.5 to 1, D 5 to 10 | H 0.5 to 1, D 10 to 20 | H 0.5 to 1, D 20 to 40 | H 1 to 2, D 5 to 10 | H 1 to 2, D 10 to 20 | H 1 to 2, D 20 to 40 | H 2 to 4, D 5 to 10 | H 2 to 4, D 10 to 20 | H 2 to 4, D 20 to 40 | H 4 to 8, D 5 to 10 | H 4 to 8, D 10 to 20 | H 4 to 8, D 20 to 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 65-70 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 70-75 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 75-80 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 80-85 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 85-90 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 90-95 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 95-100 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 100-105 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 105-110 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 110-115 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 115-120 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |

t = 150ms:

| Tj0 cell | H 0.5 to 1, D 5 to 10 | H 0.5 to 1, D 10 to 20 | H 0.5 to 1, D 20 to 40 | H 1 to 2, D 5 to 10 | H 1 to 2, D 10 to 20 | H 1 to 2, D 20 to 40 | H 2 to 4, D 5 to 10 | H 2 to 4, D 10 to 20 | H 2 to 4, D 20 to 40 | H 4 to 8, D 5 to 10 | H 4 to 8, D 10 to 20 | H 4 to 8, D 20 to 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 65-70 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 70-75 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 75-80 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 80-85 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 85-90 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 90-95 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 95-100 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 100-105 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 105-110 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 110-115 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| 115-120 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |

Pre-fault power cells (coarser SCR cells, nsub 4, depth 2), medians over SCR and (H, D) cells and feasible Tj0 cells:

| P0 cell [pu] | median fixed [ms] | median thermal-aware [ms] | median ratio | largest proved [ms] |
|---|---|---|---|---|
| 0.2-0.4 | 53.4 | 53.4 | 1.00 | 112.4 |
| 0.4-0.6 | 43.2 | 43.2 | 1.00 | 87.4 |
| 0.6-0.8 | 32.0 | 32.2 | 1.00 | 66.2 |
| 0.8-0.9 | 28.9 | 29.3 | 1.02 | 60.8 |
| 0.9-1.0 | 17.6 | 18.1 | 1.02 | 42.0 |

Compute: rated table 3407040 boxes, P0 table 1015056 boxes (C kernel, 3 processes on a shared laptop).

## 2. Unbalanced faults

Fault classes as source sags with characteristic voltage V (Bollen's sag types, inverter behind a delta winding so no zero sequence): SLG V1 = (2 + V)/3, |V2| = (1 - V)/3; LL V1 = (1 + V)/2, |V2| = (1 - V)/2; LLG V1 = (1 + 2V)/3, |V2| = (1 - V)/3; V = 0.05, 0.3, 0.5 as in the balanced study.

- Negative sequence: zero internal negative-sequence EMF behind the same virtual impedance, demanded current |V2| / |R + j(XV + Xg)|.
- Limiter: |I1| + |I2| <= Imax = 1.2 pu. This is the peak form: the peak phase current over all phases and times is exactly |I1| + |I2|, so it is the variant that protects the switches. The circular form |I1|^2 + |I2|^2 <= Imax^2 lets a phase reach sqrt(2) Imax. Allocation: |I2| = min(demand, kappa Imax) with kappa = 0.5 (grid codes ask for negative-sequence current), positive sequence keeps its circular limiter with I1max = Imax - |I2|.
- Swing equation power at the internal EMF (as in `model.py`): mean = positive-sequence power, plus a 2-omega ripple of amplitude E |I2|. The certificate treats the ripple as any disturbance |d(t)| <= E |I2|max during the fault. After clearing V2 = 0, I2 = 0 and the limit is 1.2 pu again, so the post-fault certificate is the published one.
- Proof: the fault-on enclosure takes the positive-sequence source V1, the limit interval [Imax - I2hi, Imax - I2lo] over the Xg box (4 slices, Lipschitz pad Ls (i1hi - i1lo)/8) and the ripple bound; same cells, depth 3.

Lipschitz bound in the limit s (saturated branch; unsaturated P does not depend on s): with A = E e^{j delta} conj(dE), P = (Re A R s^2 - Im A s sqrt(|dE|^2 - R^2 s^2)) / |dE|^2. Saturation means |dE| > s |R + j(XV + Xg)|, so sqrt(|dE|^2 - R^2 s^2) > s XV and s/|dE| < 1/XV, giving |dP/ds| <= E (1 + 2R/XV + R^2/XV^2) = E (1 + R/XV)^2 (used with 5% extra). P is continuous where the limiter switches.

Proved time [ms], whole SCR grid interval (min over sub-cells), min over the three voltages, rated power, by (H, D) cell:

| H cell [s] | D cell | class | SCR 1.5 to 2 | SCR 2 to 3 | SCR 3 to 5 | SCR 5 to 10 | SCR 10 to inf |
|---|---|---|---|---|---|---|---|
| 0.5 to 1 | 5 to 10 | balanced | 6.4 | 12.4 | 17.0 | 19.8 | 20.4 |
| 0.5 to 1 | 5 to 10 | SLG | 6.2 | 10.0 | 11.4 | 12.8 | 12.4 |
| 0.5 to 1 | 5 to 10 | LL | 4.2 | 8.0 | 10.8 | 12.0 | 12.2 |
| 0.5 to 1 | 5 to 10 | LLG | 5.0 | 8.4 | 10.2 | 11.6 | 12.0 |
| 0.5 to 1 | 10 to 20 | balanced | 6.4 | 12.8 | 17.6 | 20.2 | 20.8 |
| 0.5 to 1 | 10 to 20 | SLG | 6.2 | 9.8 | 11.2 | 12.6 | 12.2 |
| 0.5 to 1 | 10 to 20 | LL | 4.2 | 8.0 | 10.6 | 11.8 | 12.0 |
| 0.5 to 1 | 10 to 20 | LLG | 5.0 | 8.4 | 10.0 | 11.4 | 11.8 |
| 0.5 to 1 | 20 to 40 | balanced | 6.6 | 13.4 | 18.6 | 21.4 | 21.2 |
| 0.5 to 1 | 20 to 40 | SLG | 6.0 | 9.4 | 10.6 | 11.8 | 11.6 |
| 0.5 to 1 | 20 to 40 | LL | 4.2 | 7.8 | 10.2 | 11.4 | 11.4 |
| 0.5 to 1 | 20 to 40 | LLG | 5.0 | 8.2 | 9.8 | 11.0 | 11.4 |
| 1 to 2 | 5 to 10 | balanced | 9.0 | 17.6 | 24.0 | 27.8 | 28.8 |
| 1 to 2 | 5 to 10 | SLG | 8.8 | 14.2 | 16.4 | 18.2 | 17.6 |
| 1 to 2 | 5 to 10 | LL | 6.0 | 11.4 | 15.2 | 17.2 | 17.2 |
| 1 to 2 | 5 to 10 | LLG | 7.0 | 12.0 | 14.4 | 16.4 | 17.2 |
| 1 to 2 | 10 to 20 | balanced | 9.0 | 17.8 | 24.6 | 28.4 | 29.2 |
| 1 to 2 | 10 to 20 | SLG | 8.8 | 14.0 | 16.2 | 18.0 | 17.4 |
| 1 to 2 | 10 to 20 | LL | 6.0 | 11.4 | 15.2 | 17.0 | 17.2 |
| 1 to 2 | 10 to 20 | LLG | 7.0 | 11.8 | 14.4 | 16.4 | 17.0 |
| 1 to 2 | 20 to 40 | balanced | 9.2 | 18.4 | 25.6 | 29.4 | 29.8 |
| 1 to 2 | 20 to 40 | SLG | 8.6 | 13.8 | 15.6 | 17.4 | 17.0 |
| 1 to 2 | 20 to 40 | LL | 6.0 | 11.2 | 14.8 | 16.6 | 16.6 |
| 1 to 2 | 20 to 40 | LLG | 7.0 | 11.8 | 14.2 | 16.0 | 16.6 |
| 2 to 4 | 5 to 10 | balanced | 12.8 | 24.8 | 33.8 | 39.2 | 40.8 |
| 2 to 4 | 5 to 10 | SLG | 12.6 | 20.2 | 23.2 | 26.0 | 25.2 |
| 2 to 4 | 5 to 10 | LL | 8.6 | 16.2 | 21.6 | 24.4 | 24.6 |
| 2 to 4 | 5 to 10 | LLG | 10.0 | 17.0 | 20.4 | 23.4 | 24.4 |
| 2 to 4 | 10 to 20 | balanced | 12.8 | 25.0 | 34.4 | 39.6 | 41.2 |
| 2 to 4 | 10 to 20 | SLG | 12.6 | 20.2 | 23.0 | 25.8 | 25.0 |
| 2 to 4 | 10 to 20 | LL | 8.4 | 16.2 | 21.6 | 24.2 | 24.4 |
| 2 to 4 | 10 to 20 | LLG | 10.0 | 17.0 | 20.4 | 23.4 | 24.2 |
| 2 to 4 | 20 to 40 | balanced | 13.0 | 25.6 | 35.4 | 40.8 | 42.0 |
| 2 to 4 | 20 to 40 | SLG | 12.4 | 19.8 | 22.6 | 25.2 | 24.4 |
| 2 to 4 | 20 to 40 | LL | 8.4 | 16.0 | 21.2 | 23.8 | 24.0 |
| 2 to 4 | 20 to 40 | LLG | 10.0 | 16.8 | 20.2 | 23.0 | 23.8 |
| 4 to 8 | 5 to 10 | balanced | 18.0 | 35.0 | 47.8 | 55.2 | 57.8 |
| 4 to 8 | 5 to 10 | SLG | 17.8 | 28.8 | 33.0 | 36.8 | 35.8 |
| 4 to 8 | 5 to 10 | LL | 12.0 | 23.0 | 30.8 | 34.6 | 34.8 |
| 4 to 8 | 5 to 10 | LLG | 14.2 | 24.0 | 29.0 | 33.2 | 34.6 |
| 4 to 8 | 10 to 20 | balanced | 18.2 | 35.4 | 48.2 | 55.8 | 58.2 |
| 4 to 8 | 10 to 20 | SLG | 17.8 | 28.6 | 32.8 | 36.6 | 35.6 |
| 4 to 8 | 10 to 20 | LL | 12.0 | 23.0 | 30.6 | 34.4 | 34.8 |
| 4 to 8 | 10 to 20 | LLG | 14.2 | 24.0 | 29.0 | 33.2 | 34.4 |
| 4 to 8 | 20 to 40 | balanced | 18.2 | 35.8 | 49.2 | 57.0 | 59.0 |
| 4 to 8 | 20 to 40 | SLG | 17.8 | 28.4 | 32.4 | 36.2 | 35.0 |
| 4 to 8 | 20 to 40 | LL | 12.0 | 22.8 | 30.4 | 34.2 | 34.4 |
| 4 to 8 | 20 to 40 | LLG | 14.2 | 24.0 | 28.8 | 32.8 | 34.2 |

Same characteristic voltage, unbalanced proved time / balanced proved time (all 960 cells):

| class | V | median | min | max | kappa = 0 (no negative-sequence current, depth 2): median |
|---|---|---|---|---|---|
| SLG | 0.05 | 0.65 | 0.54 | 0.99 | 1.88 |
| SLG | 0.3 | 0.61 | 0.50 | 1.02 | 1.68 |
| SLG | 0.5 | 0.59 | 0.46 | 1.04 | 1.38 |
| LL | 0.05 | 0.61 | 0.52 | 0.67 | 1.50 |
| LL | 0.3 | 0.55 | 0.45 | 0.68 | 1.51 |
| LL | 0.5 | 0.50 | 0.39 | 0.70 | 1.31 |
| LLG | 0.05 | 0.59 | 0.51 | 0.79 | 1.19 |
| LLG | 0.3 | 0.56 | 0.46 | 0.81 | 1.26 |
| LLG | 0.5 | 0.54 | 0.43 | 0.84 | 1.19 |

Compute: kappa 0.5 1460156 boxes, kappa 0 354240 boxes.

## Soundness check by simulation (`bench/phys_soundness.py`)

RK4 at 0.2 ms, 4 s, through the compiled guard. A slip is the angle passing the model's post-fault unstable equilibrium.

| check | samples | proved | faults simulated | slips | other |
|---|---|---|---|---|---|
| current limit: random SCR (point or +-2..20%), (H, D), P0 (rated or 0.2..1), Tj0 60..120 C, t_req 10..250 ms; fault = proved time - 1 ms at the chosen limit, 3 sags, SCR ends and one inside | 400 | 295 (295 above 1.2 pu; {'1.8': 294, '1.7': 1}) | 1731 | 0 | thermal: 3462 runs (simulated |I(t)| into the 4-term datasheet network, R_on at the simulated Tj, worst and proportional initial split, 60 s), 0 above 150 C, max 147.6 C |
| unbalanced: random SCR, (H, D), class; real ripple at phases 0, 90, 180, 270 deg | 400 | 400 | 9408 | 0 | by class {'SLG': {'proved': 128, 'faults': 3480, 'slips': 0}, 'LL': {'proved': 140, 'faults': 4260, 'slips': 0}, 'LLG': {'proved': 132, 'faults': 4020, 'slips': 0}} |
| unbalanced: same, worst constant disturbance -E abs(I2) | | | 2352 | 0 | |
| bracket assumption (model ds inside the proof's initial bracket, du >= u_lo) | | | 1616 checks | | 0 violations |

Faults with a proved time under 1.5 ms are skipped.

## Tightness and where the small gain comes from (`bench/phys_tightness.py`, simulation, not a proof)

At 60 random rated-power points, simulated CCT (bisection to about 1 ms, min over the three sags): with the fault-on limit at 1.8 pu it is a median 1.05 times the 1.2 pu value (range 1.00 to 1.06; medians 88.9 and 93.3 ms). The proved ratio at the same points is a median 1.04. So the small gain is the model's physics, not proof conservatism: the virtual-reactance limiter keeps the fault current mostly reactive, and during a deep sag extra current adds little active power. Proved / simulated: 0.47 (1.2 pu) and 0.47 (1.8 pu); proved above simulated: 0.

| class | median simulated CCT, worst constant disturbance [ms] | simulated / balanced simulated | proved / simulated | proved above simulated |
|---|---|---|---|---|
| SLG | 69.3 | 0.77 | 0.39 | 0 |
| LL | 61.5 | 0.70 | 0.40 | 0 |
| LLG | 58.6 | 0.66 | 0.42 | 0 |

Published results with the rebuilt guard (`bench/repro_check.py`): `benchmark.py` exit 0, JSON identical True; `cell_soundness.py` exit 0, JSON identical True; `benchmark_learned.py` exit 0, JSON identical True.

## Guard

`hf_guard_current_limit(scr_lo, scr_hi, p0, H, D, tj0, t_req)` returns the largest proved limit in 1.2..1.8 pu for the required time (or proved = 0 and 1.2 pu), the proved time at that limit and at 1.2 pu. `hf_guard_admit_fault(p, t_req, fault_type)` with HF_FAULT_BAL (= `hf_guard_admit`, unchanged), SLG, LL, LLG or ANY (minimum over the four). Tables in `guard/steadfast_phys_autogen.h` (`verify/phys/export_phys.py`).

`guard/test_guard.c`: 5611 checks, 0 failed. Mean time per call on this laptop (x86, gcc -O2, shared machine; not an embedded timing claim):

| call | ns |
|---|---|
| admit_rel_err_0.2 | 293 |
| range_point | 145 |
| range_pm20pct | 293 |
| derate_fixed_HD | 351 |
| derate_any_HD | 2267 |
| current_limit | 3046 |
| admit_fault_LL | 315 |
| admit_fault_ANY | 1058 |

## Limits

- Phasor model of one generic inverter, as everywhere in this repository. Not EMT, not hardware. The unbalanced model is sequence phasors with an algebraic negative-sequence loop; inner current loops and the DC link are not modelled.
- Thermal: datasheet typical values and curves read by eye from the rendered datasheet (rounded conservatively); module-to-module spread, aging, and the heat sink's own transient are not covered. The heat sink is taken as constant at 65 C (or cooler).
- Linear upper bounds on E_sw(I) and E_rec(I) rely on the curves being convex between 15 and 300 A, as plotted. The R_on(Tj) chords rely on the plotted convexity. The loss model ignores the effect of the modulation index on per-switch loss sharing beyond the average.
- Pre-fault assumption for the thermal proof: the current stayed within 1.2 pu before the fault, so each Foster node is at most r_i P12. A second fault soon after a first one that used a raised limit violates it; the supervisor must then fall back to 1.2 pu or track the node states.
- Tj0 is an input. The guard trusts it; a real converter estimates it (NTC plus a thermal observer) with an error that must be added before calling the guard.
- Not proved, checked by sampling: the single-crossing bracket assumption of `cells3d.py` (bracket column above). Float rounding is not directed. Proved times are capped at 250 ms.
- The ripple is treated as an arbitrary bounded disturbance, which is conservative: a real 2-omega ripple averages out over 8.3 ms. No power-measurement filter is assumed; a filter would shrink the ripple bound.
- The kappa = 0 sensitivity run used branch-and-bound depth 2, the kappa = 0.5 run depth 3.
