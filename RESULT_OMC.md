# Steadfast guard on OpenModelica (with OpenIPSL)

Phasor (RMS) testbench on an open, industry-used modeling platform. The C guard (`guard/steadfast_guard.c`, unchanged) is compiled into the Modelica models as an external C function (`adapters/openmodelica/SteadfastOMC/Resources/Include/hf_modelica.h` includes the source file itself) and picks (H, D) and the proved time from the SCR interval before the fault. Code: `adapters/openmodelica/`. This file is written by `make_result.py` from the JSON files there.

**Level of modeling.** Everything here is phasor domain (RMS, fundamental frequency, balanced). OpenIPSL is a phasor-domain library. This is not EMT: no switching, no inner current or voltage loops, no PLL, no sub-cycle network transients. The EMT checks of the repo are the OpenIBR SIL and `adapters/emt3`.

## Versions

| piece | version |
|---|---|
| OpenModelica | OpenModelica 1.24.4 (Docker image `openmodelica/openmodelica:v1.24.4-minimal`, build file `adapters/openmodelica/docker/Dockerfile`) |
| Modelica Standard Library | Complex 4.1.0+maint.om, Modelica 4.1.0+maint.om, ModelicaServices 4.1.0+maint.om (installed by the OpenModelica package manager; the models ask for 4.0.0 and omc uses 4.1.0, which declares itself compatible) |
| OpenIPSL | tag v3.0.1, commit 648ac5422769915f2e04a5ccd0370e413e3ff23e Thu Jun 23 15:00:56 2022 +0200 |
| C compiler | gcc (Ubuntu 11.4.0-1ubuntu1~22.04) 11.4.0 |
| solver | DASSL, tolerance 1e-8 (SMIB) and 1e-6 (IEEE 9-bus) |

## 1. The OpenModelica SMIB reproduces verify/model.py

`SteadfastOMC.SMIB`: the same VSM swing equation, XV = 0.15, R = 0.02, Imax = 1.2 pu, virtual-reactance current limit, Thevenin grid 1/SCR, sag from t = 0, started at model.py's equilibrium. model.py: RK4 at 0.5 ms. OpenModelica: DASSL with time events at the sag edges and state events at the limiter switch. `compare_smib.py`.

| P0 | H | D | SCR | sag Vf | sag s | max abs angle error rad | max angle model.py | max angle OMC | rides through (py / OMC) |
|---|---|---|---|---|---|---|---|---|---|
| 1.0 | 2.0 | 10.0 | 3.0 | 0.3 | 0.05 | 3.8e-06 | 0.8741 | 0.8741 | yes / yes |
| 1.0 | 0.5 | 5.0 | 1.5 | 0.05 | 0.008 | 7.9e-07 | 1.1006 | 1.1006 | yes / yes |
| 1.0 | 8.0 | 40.0 | 10.0 | 0.5 | 0.1 | 3.9e-07 | 0.4591 | 0.4591 | yes / yes |
| 1.0 | 1.0 | 20.0 | 2.0 | 0.05 | 0.03 | 7.4e-07 | 1.0025 | 1.0025 | yes / yes |
| 0.6 | 4.0 | 10.0 | 5.0 | 0.3 | 0.12 | 1.1e-06 | 0.4504 | 0.4504 | yes / yes |
| 1.0 | 2.0 | 5.0 | 2.0 | 0.05 | 0.06 | 8.7e-05 | 221.5370 | 221.5369 | no / no |
| 1.0 | 4.0 | 20.0 | 1.5 | 0.3 | 0.15 | 1.6e-05 | 63.0805 | 63.0805 | no / no |
| 0.4 | 0.5 | 40.0 | 3.0 | 0.05 | 0.09 | 5.5e-08 | 0.4330 | 0.4330 | yes / yes |

Largest angle difference over all 8 cases and the full 4 s: 8.7e-05 rad, including the two cases that lose synchronism. Verdicts agree in every case.

## 2. The guard inside Modelica is the same guard

300 random queries (SCR 1.5 to 30, relative SCR error 0 to 0.4, P0 0.2 to 1, H and D anywhere in the table) through the Modelica external function and through ctypes on the same source compiled as a shared library: 0 mismatches (267 queries had a nonzero proved time).

## 3. Soundness: faults at the proved time minus 1 ms

`run_smib.py sound`. The guard runs inside `SteadfastOMC.GuardedSMIB` at initialization: it gets the SCR interval, returns the proved time for the proposed (H, D) at P0, and the sag lasts that time minus 1 ms. Pre-fault state: exact equilibrium, sag at 0.1 s, 4 s after it. Grid: SCR {1.5, 1.75, 2, 2.5, 3, 4, 5, 7, 10, 20}; SCR known exactly, or an interval of +-20% given to the guard and the true SCR at both ends and the middle; H {0.5 .. 8} (9 values), D {5 .. 40} (7 values), most of them between table grid points; P0 {0.4, 0.7, 1.0}; sags 0.05, 0.3, 0.5 pu (the proved set) and, with exact SCR only, 0.15 and 0.4 pu (between proved depths, not covered by any proof).

| sag set | runs with a proved time > 1 ms | slips (angle reached du) | still swinging at 4 s (speed above 1e-4 pu or angle 0.05 rad off; bounded, not a slip) |
|---|---|---|---|
| proved depths 0.05 / 0.3 / 0.5 | 19278 | 0 | 4777 |
| between depths 0.15 / 0.4 (no proof) | 3780 | 0 | 967 |

Runs: 23058 in total, 0 simulation errors, 0 with no proved time above 1 ms (nothing to test). Wall time 18.9 min on 3 processes.

| SCR error given to guard | P0 | runs | slips | median proved time ms | median max angle / du |
|---|---|---|---|---|---|
| 0.0 | 0.4 | 1890 | 0 | 77.4 | 0.11 |
| 0.0 | 0.7 | 1890 | 0 | 67.6 | 0.26 |
| 0.0 | 1.0 | 1890 | 0 | 29.3 | 0.52 |
| 0.2 | 0.4 | 4536 | 0 | 74.6 | 0.10 |
| 0.2 | 0.7 | 4536 | 0 | 66.6 | 0.23 |
| 0.2 | 1.0 | 4536 | 0 | 29.6 | 0.44 |

## 4. Closed loop: a tuner proposes, the guard admits

`run_smib.py closed`. Sites: true SCR [1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0], SCR estimate error bound 0, 0.1, 0.2 (estimate drawn inside it, the guard gets the interval), P0 0.7 and 1.0, required ride-through t_req 20, 30, 40, 60 ms. Tuner: per site, the smallest H (D = 10.0) that rides through the shallow 0.5 pu sag for t_req at the ESTIMATED SCR in OpenModelica (tuning on a short test list). Guarded: the tuner's proposal, stepped up in H (then D) until the guard admits; the guard is then called again inside the model. Every resulting setting is simulated for all three sags at t_req at the true SCR.

| policy | sites with a setting | runs | slips | slipped although the guard admits that setting |
|---|---|---|---|---|
| tuner | 192 of 192 | 576 | 105 | 0 |
| guarded | 148 of 192 | 444 | 0 | 0 |

Sites where the guard found no proved setting for t_req (the inverter has to derate or use another mode): 44. Errors: 0.

Tuner slips by sag depth: 0.05 pu: 60, 0.3 pu: 41, 0.5 pu: 4.

## 5. Multi-machine: OpenIPSL IEEE 9-bus with the GFM in place of generator 2

`SteadfastOMC.IEEE9GFM` uses OpenIPSL's 9-bus data and components (PSAT Order4 machines with type II exciters on generators 1 and 3, constant-impedance loads, pi lines, transformers). Generator 2 (bus 3, 85 MW) is replaced by `SteadfastOMC.GFM_VSM` (an OpenIPSL-pin component with the model.py dynamics) behind an extra tie reactance Xtie. The GFM EMF magnitude E comes from the power flow (not 1.0 as in the proofs). No governors (as in the OpenIPSL example). Faults: OpenIPSL PwFault at buses 3 to 9, X = 0.001 pu (near-bolted) or X = 0.05 pu, R = 0, from 0.5 s, 3 s simulated after.

Equivalent SCR (`ieee9_eq.py`): Thevenin impedance at the GFM bus on the GFM base with the machines as transient reactances x1d or x1q and loads as their impedances. The guard gets [0.9 min, 1.1 max] of the two. The equivalent sag is |Vth during the fault| / |Vth before| with machine EMFs held; the smaller of the two machine models is listed.

| Xtie pu | P0 | SCR (x1d / x1q) | interval to guard | Vth magnitude | E | proved (H, D) settings of 15 | proved time range ms |
|---|---|---|---|---|---|---|---|
| 0.0 | 1.00 | 4.90 / 4.47 | 4.02 to 5.39 | 1.029 | 1.017 | 15 | 18.8 to 54.0 |
| 0.0 | 0.70 | 3.43 / 3.13 | 2.82 to 3.77 | 1.029 | 1.017 | 15 | 33.0 to 102.6 |
| 0.1 | 1.00 | 3.47 / 3.26 | 2.93 to 3.82 | 1.029 | 1.022 | 15 | 16.6 to 48.0 |
| 0.1 | 0.70 | 2.43 / 2.28 | 2.05 to 2.67 | 1.029 | 1.018 | 15 | 32.8 to 100.2 |
| 0.2 | 1.00 | 2.69 / 2.56 | 2.30 to 2.95 | 1.029 | 1.033 | 15 | 14.4 to 41.2 |
| 0.2 | 0.70 | 1.88 / 1.79 | 1.61 to 2.07 | 1.029 | 1.026 | 15 | 31.4 to 94.0 |
| 0.3 | 1.00 | 2.19 / 2.10 | 1.89 to 2.41 | 1.029 | 1.052 | 15 | 11.4 to 33.0 |
| 0.3 | 0.70 | 1.53 / 1.47 | 1.33 to 1.69 | 1.029 | 1.041 | 0 | none |
| 0.45 | 1.00 | 1.71 / 1.66 | 1.50 to 1.88 | 1.029 | 1.090 | 0 | none |
| 0.45 | 0.70 | 1.20 / 1.16 | 1.05 to 1.32 | 1.029 | 1.075 | 0 | none |

Runs: 1862, errors 4 (bus 5 X 0.001: the nonlinear solver failed during the fault; not counted). Largest pre-fault angle drift: 6.2e-06 rad (the network starts in steady state).

| fault length | equivalent sag | runs | GFM lost synchronism | of those, machines stayed together | machines separated | median max swing rad |
|---|---|---|---|---|---|---|
| proved time - 1 ms | below 0.05 pu (deeper than any proved sag) | 210 | 0 | 0 | 0 | 0.19 |
| proved time - 1 ms | 0.05 to 0.5 pu | 1153 | 0 | 0 | 0 | 0.14 |
| proved time - 1 ms | above 0.5 pu | 105 | 0 | 0 | 0 | 0.09 |
| 2 x proved time | below 0.05 pu (deeper than any proved sag) | 28 | 0 | 0 | 0 | 0.60 |
| 2 x proved time | 0.05 to 0.5 pu | 152 | 3 | 0 | 3 | 0.35 |
| 2 x proved time | above 0.5 pu | 14 | 0 | 0 | 0 | 0.21 |
| 4 x proved time | below 0.05 pu (deeper than any proved sag) | 28 | 19 | 14 | 5 | 13.93 |
| 4 x proved time | 0.05 to 0.5 pu | 154 | 34 | 17 | 23 | 0.90 |
| 4 x proved time | above 0.5 pu | 14 | 0 | 0 | 0 | 0.41 |

At the proved time the largest GFM swing against the machine COI was 0.54 rad. Divided by the equivalent SMIB's distance from its stable to its unstable equilibrium (model.py at the lower x1d/x1q SCR and P0), the swing is at most 0.45 (median 0.15). Swings that small say the proved times are far from the 9-bus system's real critical times: the test is a soundness test, not a tightness test. With the fault four times as long the GFM did lose synchronism in some runs, so the slip detector does fire. Where the two machines separate from each other, the COI is not a meaningful reference and the GFM count in those rows is not informative on its own.

## Limits

- Phasor (RMS) only, balanced faults only. OpenIPSL is phasor domain; nothing here checks EMT behaviour.
- The SMIB section is a re-implementation of the same equations on a different solver, so it checks the numerics and the guard integration, not the modeling assumptions behind the proofs.
- In the 9-bus system the certificate's assumptions do not hold exactly: the grid is not an ideal source behind a fixed impedance (machines swing, exciters act, the fault changes the Thevenin impedance), the GFM EMF is set by the power flow (E is not 1.0), the network X/R differs from the proof's R = 0.02, and a bus fault is not one of the three proved sag depths. So the 9-bus result is an empirical test of the certificate outside its proof, not a proof. The equivalent SCR is a transient-reactance Thevenin estimate, not a measurement.
- No thermal (heat-port) model was built in this pass.
