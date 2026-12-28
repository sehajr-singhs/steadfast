# EMT4: per-architecture reduced models, per-architecture guard tables, and a dispatch-ramp rule

Code: `verify/arch/` (reduced models, fits, certificate, ramp screen, export), `adapters/emt4/` (EMT host, probes, sweeps,
`make_result.py`), `guard/` (new API, `steadfast_arch_autogen.h`, `test_guard_arch.c`). The tables between the TABLES
markers are written by `adapters/emt4/make_result.py` from the JSON files; the text above them quotes those tables.
Same plant, ADC, delay, estimator, fault set and policies as EMT3 (`RESULT_EMT3.md`). OpenIBR (architecture a) is not
rerun: its tables and its guard path are unchanged, so its EMT3 numbers stand (0 admitted-then-slipped).

<!-- SHORT -->
<!-- /SHORT -->

## 1. Reduced-order models (`verify/arch/reduced.py`, `fit_reduced.py`)

Both controllers are the swing equation by construction: droop with mp = 1/D and a power filter of corner D/(2H) is
exactly 2H w' = P* - P - D w (for constant P*), and dVOC with eta = w0/D and the same filter is the same law with
p / v^2. So the whole architecture difference sits in the electrical power P(delta) the controller sees, and in what
the current limiter does to it. Network: the EMT plant's own LCL, transformer and Thevenin values as 60 Hz phasors.

Fit data: forced-slip probes in EMT (`adapters/emt4/probe.py`). A hook in the EMT4 copy of the controller forces the
frequency to a slow slip (0.0015 pu, one turn in 11 s) while every inner loop, limiter and filter runs unchanged, at
Vg = 1, 0.5, 0.3 and 0.05 pu. Fit set: SCR 1.5, 3, 10 x P0 1.0, 0.4 x both sweep directions (96 probes). Held-out set:
SCR 2 and 5 at P0 0.7 (32 probes).

**(b) droop + cascaded PI, circular current-reference limiter.** Two quasi-static modes.
- V mode (reference inside 1.2 pu): the voltage PI holds the capacitor node at vref = 1 - 0.05 Q behind the transformer.
  This is the model the generic tables use.
- C mode (reference on the circle): the converter current is 1.2 pu along the unsaturated reference
  ff i2 + j Bc v + kpv (vref - v) + c0, where c0 is the voltage-PI integrator. With conditional integration c0 freezes
  at the moment the limit is hit, so it remembers the pre-fault operating point (fault) or the saturation angle
  (post-fault re-entry). ff i2 and c0 both point near the current itself, so the current stays locked to the
  controller's frame: P ~ 1.2 Vth cos(delta + phi) falls with the angle. In C mode droop has no synchronising power.
  This is the mechanism behind the EMT3 optimism, and the virtual-reactance limiter of `verify/model.py` does not have it.
- Assumptions: current loop ideal (300 Hz); bridge-voltage limit ignored; C mode exits only where |reference| < 1.2;
  the post-fault proof uses, at each angle, the LOWEST power of the modes the limiter logic can be in there
  (V, C with the fault's c0, C with the re-entry c0). Branches entered on the negative side (back swing below the
  pre-fault angle) are not modelled.
- No fitted constants. The only number taken from the probes is a margin: the largest amount an EMT bin lies below the
  lowest model curve (fit set) plus 0.02 pu, subtracted from the post-fault curve and the lower fault band (T6).

**(c) dVOC, threshold virtual impedance.** The quasi-static VI model does not describe the EMT: as soon as the VI
engages, the algebraic impedance on the delayed measured current goes into a limit cycle (power ripple about 1 pu,
current 1.4 to 2 pu) and keeps chattering even after the quasi-static current has fallen far below the 1.1 pu threshold.
- Normal mode (VI off): oscillator amplitude from q / v^2 = alpha (1 - v^2), power p / v^2. Valid as a pre-fault state
  only up to 0.95 ith = 1.045 pu converter current (the probes show limiter activity from about 1.05 pu).
- Chatter mode: a constant effective impedance Zc per grid-voltage level replaces the VI (two fitted constants per
  level, a describing-function stand-in), with fitted margins below and above (T6). The post-fault proof assumes the
  chatter can persist anywhere (it did in every probe) and uses min(normal curve where its current is below ith,
  chatter curve - margin); the fault band is the hull of both.

**Damping in EMT (`adapters/emt4/ringdown.py`).** A 5 ms dip to 0.7 pu at fixed settings, 128 runs; the decay of the
filtered frequency oscillation is compared with the model's D/(4H). The swing mode grew in EMT for droop at SCR 10,
H 0.5, D 5 (and slowly at SCR 5, H 4, D 5, P0 0.7), and for dVOC at SCR 1.5, P0 0.7 (all settings tried). The droop
case is a small-signal instability that no fault certificate on the swing model can see. Export rule: a table cell is
set to 0 if any ring-down point in its bracket grew or slipped (`verify/arch/export_arch.py`).

## 2. Certificate and tables (`verify/arch/cells_arch.py`, `envkern.c`, `export_arch.py`)

Same certificate as `verify/cells3d.py` (validated first-order enclosure of the fault-on inclusion, then
W = H w^2 + G(delta) < 0 at clearing), but the power enters only through envelope tables per parameter cell, so one
kernel serves every architecture:
- fault band [lo, hi] per angle interval (hull over the limiter modes and the margins),
- post-fault lower curve (minimum over the modes, minus the margin) for G,
- pre-fault curve with its validity mask for the equilibrium bracket.

One change to the energy argument: the reference u_lo is the end of the first positive run of (P_post - P0) above the
pre-fault equilibrium, even if P_post < P0 just above it. This is needed because both limited modes have their
post-fault equilibrium above the pre-fault one (dVOC in chatter at about 0.8 to 1.4 rad). W is still non-increasing for
the lower model and G(u_lo) = 0, so the argument is unchanged.

Check of the machinery: on 4 cells of the generic model the envelope kernel gave 13 to 54% more than `cells3d.py`
(it encloses the power over the actual angle range instead of padding with a global Lipschitz bound). That comparison
was not checked against simulation (the check run was lost); the EMT soundness sweeps (T1) are the check that counts.

Cells: 40 Xg cells (8 per SCR interval of 1.5, 2, 3, 5, 10, inf), 13 P0 cells from 0.2 to 1.0, 4 H cells x 3 D cells,
sags 0.05, 0.3, 0.5 pu, branch and bound depth 2, 0.25 s cap. Run on Kaggle CPU (droop 2 x 36 min, dVOC 13 min).

**Proof gaps, stated:**
- The envelope pads are sampled Lipschitz bounds with a 1.5x margin (7 Xg x 4 P0 slices, 8001 angles), not derived bounds.
- The models are reduced-order and partly fitted. Soundness against EMT is an empirical result (T1), not a theorem.
- The ring-down screen covers measured corners only (SCR 1.5 to 10, H 0.5 to 4, D 5 and 10, P0 0.4 and 0.7).
  SCR above 10, H above 4 and D above 10 are extrapolated from the nearest measured value.
- Rounding is not directed.

## 3. Dispatch-ramp rule (`verify/arch/ramp.py`, guard `hf_guard_ramp_dmin`)

Differentiating the droop law gives, exactly, 2H w' = P* + (2H/D) dP*/dt - P - D w. A setpoint ramp at rate r acts as
an extra setpoint of 2Hr/D for as long as it lasts: 0.8 pu for (4, 5) at the EMT dispatch rate of 0.5 pu/s. That is
why the EMT3 low-damping settings slipped during the ramp and not at constant power. `verify/model.py` has no filter
derivative, so the phasor certificate never saw it. dVOC with the same filter has the same term.

Screen (not a proof): the reduced normal mode under that exact law, started at equilibrium at P_a = 0, 0.1, ..., P_b,
switched to (H, D) at the start of a 0.5 pu/s ramp to P_b, run for 3 s after the ramp. Pass = the angle stays 0.02 rad
below where the normal mode ends (droop: 1.2 pu current; dVOC: 0.95 ith) and settles. Samples: 3 Xg x 2 P_b x the P_a
list x 3 H x D in {5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 40}. D_min per (SCR cell, P0 cell, H cell) is the smallest D
such that it and every larger listed D pass. 20 Xg cells x 13 P0 cells x 4 H cells per architecture.

Gaps: sampled members, RK4 on the reduced model, Q dither ignored, valid for ramp rates up to 0.5 pu/s and upward
ramps only.

## 4. Guard API (unchanged functions untouched; `test_guard` 16,456 checks, 0 failed)

```
hf_decision hf_guard_admit_arch(int arch, float scr_lo, float scr_hi, float p0, float H, float D, float t_req);
float       hf_guard_ramp_dmin(int arch, float scr_lo, float scr_hi, float p0, float H);
hf_decision hf_guard_admit_arch_ramp(int arch, ..., float t_req, float ramp_pu_s);
hf_derate   hf_guard_derate_arch(int arch, float scr_lo, float scr_hi, float p_req, float H, float D, float t_req, float ramp_pu_s);
```

arch = `HF_ARCH_GENERIC` (the existing tables; at p0 >= 1 it is exactly `hf_guard_admit_range`), `HF_ARCH_DROOP_PI`,
`HF_ARCH_DVOC_VI`. `guard/test_guard_arch.c`: 59,213 checks, 0 failed (`guard/test_guard_arch.json`). The OpenIBR SIL
core-only build still compiles (the new code is behind `HF_GUARD_CORE_ONLY`).

In the EMT4 host the steadfast and oracle policies call `hf_guard_admit_arch_ramp` at P0 = 1 with the 0.5 pu/s ramp that
follows the commit, then `hf_guard_derate_arch` (any cell, ramp rule on). Static and tuner are as in EMT3.

## Limits

- One seed, one R (0.02 pu), my two controllers with my tunings (as EMT3). Other OEM limiters (frozen power loop during
  limiting, virtual-reactance or stable VI designs) need their own probes and fits; the method carries over, the
  numbers do not.
- The droop sweeps ran on a host built while the dVOC tables were not yet exported. The droop table and droop ramp
  values in that build are byte-identical to the final export; dVOC ran on the final build.
- The certificate is still single-machine, balanced, from equilibrium. Unbalanced, phase-jump, ROCOF and back-to-back
  rows are EMT observations only.

## Reproduce

```
sh adapters/emt4/build.sh                       # needs ~/OpenIBR (as EMT3), msys64 gcc, numpy, scipy
cd adapters/emt4 && python probe.py all && python probe.py val && python ringdown.py
cd ../../verify/arch && gcc -O2 -shared -o envkern.dll envkern.c && python fit_reduced.py
python cells_arch.py droop 8 4 && python cells_arch.py dvoc 8 4 && python ramp.py droop 4 && python ramp.py dvoc 4
python export_arch.py && cd ../../adapters/emt4 && sh build.sh
python run_emt4.py sound && python run_emt4.py ramp && python run_emt4.py closed && python make_result.py
```

<!-- TABLES -->
### T1. Soundness: fixed settings, balanced sags, proof at the exact SCR and the run's P0 (`emt4_sound_<arch>.json`)

Proof class: sags 0.05, 0.3, 0.5 pu. Slipped at proved - 1 ms = the EMT plant slipped on a fault 1 ms shorter than the per-architecture proved time (target 0). EMT3 = the same points with the generic tables (RESULT_EMT3.md T1). Ratio = proved time / EMT critical clearing time (6-step bisection; random points have no bisection).

| architecture | point set | points in class | with a proof > 1.5 ms | slipped at proved - 1 ms | proved / EMT CCT median (min to max) | EMT3 generic tables: with proof, slipped |
|---|---|---|---|---|---|---|
| (b) droop + cascaded PI | EMT3 points | 270 | 174 | 0 | 0.19 (0.02 to 1.03) | 270, 43 |
| (b) droop + cascaded PI | random (seed 4) | 240 | 206 | 0 | - (- to -) | - |
| (c) dVOC | EMT3 points | 270 | 72 | 0 | 0.08 (0.00 to 0.21) | 270, 63 |
| (c) dVOC | random (seed 4) | 240 | 90 | 0 | - (- to -) | - |

Slips at proved - 1 ms, by P0 (EMT3 points, in class):

| architecture | P0 1.0 | P0 0.7 | P0 0.4 |
|---|---|---|---|
| (b) droop + cascaded PI | 0 of 6 proved | 0 of 81 proved | 0 of 87 proved |
| (c) dVOC | 0 of 0 proved | 0 of 0 proved | 0 of 72 proved |

### T2. Closed loop with the per-architecture tables and the ramp rule (`emt4_closed_<arch>.json`)

8 SCRs x 17 events = 136 EMT runs per policy, as EMT3 T2 (commissioning at 0.5 pu, then a 0.5 pu/s ramp). EMT3 columns: the same policy with the generic tables.

| architecture | policy | ride-through | slips | of which pre-fault | admitted runs | admitted then slipped | of which in duty (in-duty runs) | EMT3: ride-through | EMT3: admitted then slipped (in duty) | EMT3: pre-fault slips |
|---|---|---|---|---|---|---|---|---|---|---|
| (b) droop + cascaded PI | static | 69/136 | 67 | 0 | 0 | 0 | 0 (0) | 69/136 | 0 (0) | 0 |
| (b) droop + cascaded PI | tuner (t_req 150 ms) | 34/136 | 102 | 17 | 0 | 0 | 0 (0) | 34/136 | 0 (0) | 17 |
| (b) droop + cascaded PI | steadfast (t_req 150 ms) | 75/136 | 58 | 0 | 17 | 3 | 0 (6) | 69/136 | 0 (0) | 0 |
| (b) droop + cascaded PI | oracle (t_req 150 ms) | 83/136 | 50 | 0 | 34 | 7 | 0 (12) | 25/136 | 25 (8) | 17 |
| (b) droop + cascaded PI | tuner (t_req 40 ms) | 25/136 | 111 | 17 | 0 | 0 | 0 (0) | 25/136 | 0 (0) | 17 |
| (b) droop + cascaded PI | steadfast (t_req 40 ms) | 87/136 | 49 | 0 | 85 | 42 | 0 (15) | 44/136 | 85 (15) | 85 |
| (b) droop + cascaded PI | oracle (t_req 40 ms) | 71/136 | 65 | 0 | 136 | 65 | 0 (24) | 4/136 | 132 (23) | 119 |
| (c) dVOC | static | 89/136 | 35 | 17 | 0 | 0 | 0 (0) | 89/136 | 0 (0) | 17 |
| (c) dVOC | tuner (t_req 150 ms) | 62/136 | 72 | 34 | 0 | 0 | 0 (0) | 62/136 | 0 (0) | 34 |
| (c) dVOC | steadfast (t_req 150 ms) | 83/136 | 41 | 0 | 0 | 0 | 0 (0) | 83/136 | 0 (0) | 0 |
| (c) dVOC | oracle (t_req 150 ms) | 83/136 | 41 | 0 | 0 | 0 | 0 (0) | 51/136 | 1 (0) | 0 |
| (c) dVOC | tuner (t_req 40 ms) | 21/136 | 96 | 17 | 0 | 0 | 0 (0) | 21/136 | 0 (0) | 17 |
| (c) dVOC | steadfast (t_req 40 ms) | 52/136 | 6 | 0 | 85 | 0 | 0 (15) | 48/136 | 54 (9) | 51 |
| (c) dVOC | oracle (t_req 40 ms) | 53/136 | 0 | 0 | 136 | 0 | 0 (24) | 14/136 | 91 (15) | 85 |

Certificate of the setting actually used vs EMT, every balanced single-sag run (all policies):

| architecture | cert says ride, EMT rides (no slip) | cert says ride, EMT SLIPS | not covered, EMT rides | not covered, EMT fails |
|---|---|---|---|---|
| (b) droop + cascaded PI | 69 | 0 | 129 | 194 |
| (c) dVOC | 39 | 0 | 159 | 194 |

### T3. Ride-through, power and settings vs the static OEM proxy (main sweep)

Steady curtailment: sum over the 8 sites of (1 - P) x 8760 h. Mean P: mean committed power over the 8 sites. Mean H, D: over the 8 sites (static uses (8, 40) everywhere).

| architecture | policy | FRT survival | mean P | sites below rated | steady curtailment [pu-h/yr] | mean H | mean D | event deficit [pu-h] | f_min median [Hz] |
|---|---|---|---|---|---|---|---|---|---|
| (b) droop + cascaded PI | static | 69/136 | 0.875 | 3 | 8760 | 8.00 | 40.0 | 0.1598 | 59.937 |
| (b) droop + cascaded PI | tuner (t_req 150 ms) | 34/136 | 1.000 | 0 | 0 | 2.81 | 40.0 | 0.1907 | 59.957 |
| (b) droop + cascaded PI | steadfast (t_req 150 ms) | 75/136 | 0.800 | 4 | 14016 | 7.50 | 36.5 | 0.1492 | 59.927 |
| (b) droop + cascaded PI | oracle (t_req 150 ms) | 83/136 | 0.750 | 5 | 17520 | 7.00 | 34.0 | 0.1380 | 59.926 |
| (b) droop + cascaded PI | tuner (t_req 40 ms) | 25/136 | 1.000 | 0 | 0 | 0.50 | 14.4 | 0.2016 | 59.954 |
| (b) droop + cascaded PI | steadfast (t_req 40 ms) | 87/136 | 0.756 | 8 | 17082 | 5.50 | 29.4 | 0.1371 | 59.903 |
| (b) droop + cascaded PI | oracle (t_req 40 ms) | 71/136 | 0.806 | 8 | 13578 | 4.00 | 21.9 | 0.1554 | 59.874 |
| (c) dVOC | static | 89/136 | 0.875 | 3 | 8760 | 8.00 | 40.0 | 0.1198 | 59.936 |
| (c) dVOC | tuner (t_req 150 ms) | 62/136 | 1.000 | 0 | 0 | 2.81 | 40.0 | 0.1165 | 59.946 |
| (c) dVOC | steadfast (t_req 150 ms) | 83/136 | 0.875 | 3 | 8760 | 8.00 | 40.0 | 0.1229 | 59.922 |
| (c) dVOC | oracle (t_req 150 ms) | 83/136 | 0.875 | 3 | 8760 | 8.00 | 40.0 | 0.1229 | 59.922 |
| (c) dVOC | tuner (t_req 40 ms) | 21/136 | 1.000 | 0 | 0 | 0.50 | 14.4 | 0.1293 | 59.635 |
| (c) dVOC | steadfast (t_req 40 ms) | 52/136 | 0.519 | 8 | 33726 | 4.38 | 20.2 | 0.1074 | 59.672 |
| (c) dVOC | oracle (t_req 40 ms) | 53/136 | 0.450 | 8 | 38544 | 2.88 | 11.0 | 0.1053 | 59.639 |

Settings per site, (H, D) P path, rides out of 17:

(b) droop + cascaded PI:

| SCR | static | tuner (t_req 150 ms) | steadfast (t_req 150 ms) | oracle (t_req 150 ms) | tuner (t_req 40 ms) | steadfast (t_req 40 ms) | oracle (t_req 40 ms) |
|---|---|---|---|---|---|---|---|
| 1.5 | (8, 40) P 0.50 none, 16/17 | (8, 40) P 1.00 tuner, 0/17 | (8, 40) P 0.50 nocert, 16/17 | (8, 40) P 0.50 nocert, 16/17 | (0.5, 40) P 1.00 tuner, 3/17 | (8, 40) P 0.50 nocert, 16/17 | (4, 20) P 0.75 derate, 11/17 |
| 2 | (8, 40) P 0.67 none, 16/17 | (8, 40) P 1.00 tuner, 6/17 | (8, 40) P 0.67 nocert, 16/17 | (8, 40) P 0.67 nocert, 16/17 | (0.5, 40) P 1.00 tuner, 4/17 | (8, 40) P 0.67 nocert, 16/17 | (4, 20) P 0.80 derate, 8/17 |
| 2.5 | (8, 40) P 0.83 none, 12/17 | (4, 40) P 1.00 tuner, 5/17 | (8, 40) P 0.83 nocert, 12/17 | (8, 40) P 0.83 nocert, 12/17 | (0.5, 10) P 1.00 tuner, 3/17 | (8, 40) P 0.83 nocert, 12/17 | (4, 20) P 0.75 derate, 11/17 |
| 3 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (0.5, 5) P 1.00 tuner, 3/17 | (4, 20) P 0.75 derate, 11/17 | (4, 20) P 0.80 derate, 9/17 |
| 4 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (0.5, 5) P 1.00 tuner, 4/17 | (4, 20) P 0.80 derate, 8/17 | (4, 20) P 0.80 derate, 8/17 |
| 5 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (0.5, 5) P 1.00 tuner, 4/17 | (4, 25) P 0.80 derate, 8/17 | (4, 25) P 0.85 derate, 8/17 |
| 7 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 4/17 | (8, 40) P 1.00 nocert, 5/17 | (4, 12) P 0.50 derate, 10/17 | (0.5, 5) P 1.00 tuner, 4/17 | (4, 25) P 0.85 derate, 8/17 | (4, 25) P 0.85 derate, 8/17 |
| 10 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 4/17 | (4, 12) P 0.40 derate, 11/17 | (4, 20) P 0.50 derate, 14/17 | (0.5, 5) P 1.00 tuner, 0/17 | (4, 25) P 0.85 derate, 8/17 | (4, 25) P 0.85 derate, 8/17 |

(c) dVOC:

| SCR | static | tuner (t_req 150 ms) | steadfast (t_req 150 ms) | oracle (t_req 150 ms) | tuner (t_req 40 ms) | steadfast (t_req 40 ms) | oracle (t_req 40 ms) |
|---|---|---|---|---|---|---|---|
| 1.5 | (8, 40) P 0.50 none, 16/17 | (8, 40) P 1.00 tuner, 1/17 | (8, 40) P 0.50 nocert, 16/17 | (8, 40) P 0.50 nocert, 16/17 | (0.5, 40) P 1.00 tuner, 3/17 | (8, 40) P 0.50 nocert, 16/17 | (4, 12) P 0.30 derate, 14/17 |
| 2 | (8, 40) P 0.67 none, 15/17 | (8, 40) P 1.00 tuner, 0/17 | (8, 40) P 0.67 nocert, 16/17 | (8, 40) P 0.67 nocert, 16/17 | (0.5, 40) P 1.00 tuner, 3/17 | (8, 40) P 0.67 nocert, 16/17 | (1, 5) P 0.30 derate, 5/17 |
| 2.5 | (8, 40) P 0.83 none, 2/17 | (4, 40) P 1.00 tuner, 2/17 | (8, 40) P 0.83 nocert, 2/17 | (8, 40) P 0.83 nocert, 2/17 | (0.5, 10) P 1.00 tuner, 3/17 | (8, 40) P 0.83 nocert, 2/17 | (4, 12) P 0.40 derate, 7/17 |
| 3 | (8, 40) P 1.00 none, 0/17 | (0.5, 40) P 1.00 tuner, 3/17 | (8, 40) P 1.00 nocert, 2/17 | (8, 40) P 1.00 nocert, 2/17 | (0.5, 5) P 1.00 tuner, 0/17 | (4, 12) P 0.30 derate, 13/17 | (2, 6) P 0.40 derate, 1/17 |
| 4 | (8, 40) P 1.00 none, 10/17 | (0.5, 40) P 1.00 tuner, 13/17 | (8, 40) P 1.00 nocert, 4/17 | (8, 40) P 1.00 nocert, 4/17 | (0.5, 5) P 1.00 tuner, 3/17 | (2, 7) P 0.40 derate, 0/17 | (4, 15) P 0.50 derate, 13/17 |
| 5 | (8, 40) P 1.00 none, 14/17 | (0.5, 40) P 1.00 tuner, 15/17 | (8, 40) P 1.00 nocert, 11/17 | (8, 40) P 1.00 nocert, 11/17 | (0.5, 5) P 1.00 tuner, 3/17 | (1, 5) P 0.40 derate, 5/17 | (2, 8) P 0.50 derate, 2/17 |
| 7 | (8, 40) P 1.00 none, 16/17 | (0.5, 40) P 1.00 tuner, 15/17 | (8, 40) P 1.00 nocert, 16/17 | (8, 40) P 1.00 nocert, 16/17 | (0.5, 5) P 1.00 tuner, 3/17 | (2, 8) P 0.50 derate, 0/17 | (4, 20) P 0.60 derate, 11/17 |
| 10 | (8, 40) P 1.00 none, 16/17 | (0.5, 40) P 1.00 tuner, 13/17 | (8, 40) P 1.00 nocert, 16/17 | (8, 40) P 1.00 nocert, 16/17 | (0.5, 5) P 1.00 tuner, 3/17 | (2, 10) P 0.55 derate, 0/17 | (2, 10) P 0.60 derate, 0/17 |

### T4. Dispatch-ramp rule in EMT (`emt4_ramp_<arch>.json`)

P held at 0.5 pu with (8, 40), then (H, D) switched in and a 0.5 pu/s ramp to P = 0.6, 0.8 or 1.0; no fault. 5 SCRs x 3 P x 5 H x 7 D = 525 runs per architecture. Rule = hf_guard_ramp_dmin at the exact SCR.

| architecture | rule admits: runs, slips | rule rejects: runs, slips | rule admits and the fault table proves > 0 there: runs, slips | D <= 7: runs, slips |
|---|---|---|---|---|
| (b) droop + cascaded PI | 284, 3 | 241, 137 | 240, 0 | 150, 83 |
| (c) dVOC | 194, 0 | 331, 118 | 23, 0 | 150, 62 |

(b) droop + cascaded PI: admitted by the rule and slipped: SCR 10.0, P 0.6, H 0.5, D 5.0 (D_min 5, fault table 0 s); SCR 10.0, P 0.6, H 0.5, D 7.0 (D_min 5, fault table 0 s); SCR 10.0, P 0.8, H 0.5, D 7.0 (D_min 6, fault table 0 s)

### T5. What the per-architecture tables prove (`guard/steadfast_arch_autogen.h`)

Highest P0 cell top for which some (H, D) cell is proved for 40 ms / 150 ms over the whole SCR band, and the best proved time in the top P0 cell (0.95 to 1.0).

| architecture | SCR band | P0 max, 40 ms | P0 max, 150 ms | best proved at P0 0.95 to 1.0 [s] |
|---|---|---|---|---|
| (b) droop + cascaded PI | 1.5 to 2 | 0.75 | - | 0.0000 |
| (b) droop + cascaded PI | 2 to 3 | 0.75 | - | 0.0000 |
| (b) droop + cascaded PI | 3 to 5 | 0.80 | - | 0.0000 |
| (b) droop + cascaded PI | 5 to 10 | 0.85 | 0.50 | 0.0000 |
| (b) droop + cascaded PI | 10 to inf | 0.85 | - | 0.0038 |
| (c) dVOC | 1.5 to 2 | 0.30 | - | 0.0000 |
| (c) dVOC | 2 to 3 | 0.30 | - | 0.0000 |
| (c) dVOC | 3 to 5 | 0.40 | - | 0.0000 |
| (c) dVOC | 5 to 10 | 0.55 | - | 0.0000 |
| (c) dVOC | 10 to inf | 0.60 | 0.30 | 0.0000 |

| architecture | cells | proved > 0 | set to 0 by the EMT ring-down screen | exported > 0 | ramp cells with no passing D |
|---|---|---|---|---|---|
| (b) droop + cascaded PI | 6240 | 5520 | 521 | 4999 | 81 of 1040 |
| (c) dVOC | 6240 | 1740 | 0 | 1740 | 262 of 1040 |

### T6. Reduced models against the EMT forced-slip probes (`verify/arch/fit_reduced.json`)

Droop (no fitted constants). Largest amount an EMT bin mean (forward sweeps, 0 to 3 rad) lies BELOW the lowest consistent model curve, and the margin used (fit set + 0.02 pu):

| Vg | margin used [pu] | held-out set: largest shortfall [pu] | held-out bins inside |
|---|---|---|---|
| 1.0 | 0.086 | 0.041 | 100.0% |
| 0.5 | 0.043 | 0.018 | 100.0% |
| 0.3 | 0.044 | 0.002 | 100.0% |
| 0.05 | 0.022 | 0.004 | 100.0% |

Droop mode errors, worst probe: V mode rms 0.068 pu, C mode rms 0.176 pu.

dVOC chatter mode (2 fitted constants per Vg):

| Vg | Zc fitted (R, X) [pu] | rms fit / held-out [pu] | margin below / above [pu] | held-out: largest below / above [pu] | held-out bins inside |
|---|---|---|---|---|---|
| 1.0 | (0.193, 0.767) | 0.133 / 0.101 | 0.242 / 0.833 | 0.264 / 0.738 | 99.7% |
| 0.5 | (0.004, 0.665) | 0.094 / 0.094 | 0.562 / 0.285 | 0.404 / 0.165 | 100.0% |
| 0.3 | (0.000, 0.562) | 0.067 / 0.062 | 0.237 / 0.283 | 0.277 / 0.208 | 99.8% |
| 0.05 | (0.011, 0.514) | 0.048 / 0.050 | 0.216 / 0.202 | 0.124 / 0.397 | 99.8% |
<!-- /TABLES -->
