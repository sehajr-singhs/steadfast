# EMT3: one guard, three grid-forming architectures, and an OEM-proxy baseline (averaged-switch EMT)

Code: `adapters/emt3/`. Every number here comes from JSON written by `run_emt3.py` from runs of the two EMT hosts
(9,913 EMT runs: 5,425 for the proof checks, 2,856 in the main closed-loop sweep, 1,632 in the sensitivity sweep). The
tables between the TABLES markers are written by `make_result.py`; the text above them quotes those tables. Local laptop,
3 processes, about 36 minutes of sweep time in total. Kaggle and Modal were not used.

## Short version

- **The guard is unchanged** (`guard/steadfast_guard.c`, SHA-256 `8d6ae2e7...abab6aa`, the same in both builds), and so are
  its tables: the repo's generic phasor tables for droop and dVOC, the SIL's OpenIBR tables for the OpenIBR VSM.
- **(a) OpenIBR VSM: the phasor proof was conservative.** At fixed settings, 0 of 144 points slipped at the proved time
  minus 1 ms, and the proved time was a median 0.38 of the EMT critical clearing time. In the closed loop, the guard
  admitted a setting in 340 runs and **0 of them slipped**, including 94 in-duty runs (40 + 54). All 192 single-sag runs the
  certificate covered rode through.
- **(b) droop + cascaded PI and (c) dVOC: the phasor proof was optimistic.** At fixed settings, a fault 1 ms shorter than
  the proved time slipped a pole at 43 of 270 droop points and 63 of 270 dVOC points (in the proof's sag class). Almost all
  of these are at P0 = 1.0 (29 and 54) or 0.7 (11 and 9), where the converter has little or no current headroom.
- **Admitted then slipped (the key safety number):**
  - **Droop:** after the guard admitted a setting, a balanced sag inside the proved duty slipped in 4 of 15 runs
    (oracle SCR, main sweep). The sensitivity sweep gave 9 of 15 (estimator) and 10 of 24 (oracle).
  - **dVOC:** 0 such slips in either sweep.
  - **Pre-fault slips:** most admitted-then-slipped runs for (b) and (c) lost synchronism before any fault. The guard
    admitted low-damping settings (D = 5 with H = 2 or 4). In EMT these slip when they are switched in during the
    0.5 pu/s dispatch ramp. They hold when switched in at constant power. The certificate says nothing about setpoint ramps.
- **OEM proxy vs Steadfast: the static baseline did as well or better on ride-through for every architecture.** The
  baseline is a fixed worst-case (H, D), a 1.2 pu current limit, and curtailment to P = SCR/3 below SCR 3. Main sweep, FRT
  survival out of 136 runs:

  | architecture | static | Steadfast (150 ms) | Steadfast (40 ms) | unguarded tuner (150 ms) | unguarded tuner (40 ms) |
  |---|---|---|---|---|---|
  | OpenIBR VSM | 131 | 131 | 131 | 135 | 135 |
  | droop | 69 | 69 | 44 | 34 | 25 |
  | dVOC | 89 | 83 | 48 | 62 | 21 |

  - **150 ms requirement:** Steadfast fell back to the static setting at every droop and dVOC site, because no generic
    proof covers 150 ms there.
  - **40 ms requirement:** Steadfast admitted settings that the static baseline would never have used, and lost ride-through.
  - **Unguarded tuner:** it beat everything on OpenIBR (no curtailment, 135 of 136) and was the worst on droop and dVOC.
  - **Honest summary:** Steadfast is better than the unguarded tuner on (b) and (c). It is not better than the static OEM
    proxy on ride-through anywhere in this study. On (a) it ties static on ride-through and on curtailment (both curtail 3
    sites); the oracle variant curtails one site less.

## Setup

| piece | what runs |
|---|---|
| plant (`plant.c`, mine) | three-phase LCL filter, averaged-switch bridge (ZOH over the control period, bridge voltage limit 1.33 pu), Thevenin grid R + jX with X = 1/SCR and R = 0.02 pu (R/X 0.03 to 0.2), 30 pu resistive shunt at the PCC. Converter side three-wire, grid side grounded (Dyn transformer). Exact ZOH matrix-exponential step at 40 kHz, one discretisation per fault configuration |
| measurement | 12-bit ADC (V 1.5 pu, I 2.5 pu full scale), Gaussian noise 0.005 pu, sampled every 50 us, 2-sample (100 us) transport delay seen by the controller and the estimator. The estimator has its own 4 pu voltage channel (the P2 bias fix) |
| (a) OpenIBR VSM | OpenIBR `gfm_battery_app.c` + `machine_model_A` + companions, linked unchanged from `~/OpenIBR` (branch `harness/scripted-fault-sweeps`), at its own 5 kHz. Fed the capacitor voltage and converter current. Filter L1 = 0.049 pu (its own 30 uH), Cf = 0.02 pu + 1.5 pu damping, L2 = 0.02 pu. OpenIBR's harness network is not used: it cannot do SLG/LL, phase jumps or ROCOF in sweep mode, so the sil_host plant is replaced by `plant.c`. Guard tables: the SIL's OpenIBR tables (grid points SCR 2/3/5, H 1/2.5/5, D 1/2/4, min over sags 0/0.3/0.5, P = 1.0, CCT capped 0.6 s), called through `hf_guard_admit_snap` exactly as in `sil_host.c` |
| (b) droop (`ctrl.c`, mine) | P-f droop with a power low-pass, Q-V droop (5%), dq voltage PI on the capacitor with 0.5 grid-current feed-forward, dq current PI on the converter current, circular limiter on the current reference at 1.2 pu with conditional integration. Structure as in Pogaku, Prodanovic, Green, IEEE Trans. Power Electron. 22(2), 2007; circular current-reference limiter as surveyed in Fan, Liu, Zhao, Wu, Wang, IEEE OJPEL 3, 2022 (doi 10.1109/OJPEL.2022.3227507). 10 kHz. L1 0.05, Cf 0.05 (+0.5 damping), L2 0.15 pu, so the voltage source sits behind 0.15 pu, the X_V of `verify/model.py`. Mapping: mp = 1/D, filter corner D/(2H), which is exactly 2H w' = P* - P - D w |
| (c) dVOC (`ctrl.c`, mine) | polar dVOC with kappa = pi/2 (Seo, Colombino, Subotic, Johnson, Gross, Dorfler, IEEE APEC 2019, eq. 6; arXiv 1811.08842), eta = w0/D, alpha = 10 (5% Q-V droop), oscillator voltage applied directly as the bridge voltage (no inner loops: my choice; the paper does not say), threshold virtual-impedance limiter (Paquette, Divan, IEEE ECCE 2013, pp. 1039-1046), I_th 1.1 pu, sized for 1.2 pu, X/R 5. H enters only through a power filter of corner D/(2H) that I added so dVOC can be expressed in the guard's (H, D) table at all. Filter L1 0.05, Cf 0.05, L2 0.10 pu (bridge behind 0.15 pu) |
| guard for (b), (c) | `hf_guard_admit_range` over the estimator interval at P0 = 1, then `hf_guard_derate` (any (H, D)), repo generic tables (`guard/*_autogen.h`): SCR 1.5 to infinity, H 0.5 to 8, D 5 to 40, min over sags 0.05/0.3/0.5 pu |
| estimator | `adapters/openibr/sil/sil_est.c` unchanged: RLS Thevenin fit with an assumption-based worst-case interval, 0.1 pu reactive dither at 3 Hz. Measures the PCC for (b), (c) and the capacitor node for (a) (OpenIBR's proof is relative to its terminals) |

**Fault set.** All faults start at 6.0 s (4.0 s in the fixed-setting checks), and runs end 4 s after the last clearing (2 s in the checks):
- balanced grid-EMF sags to 0 pu for 150 ms (ZVRT), and to 0.05, 0.3 and 0.5 pu for 40 and 150 ms;
- SLG (phase a) and LL (b to c) shunt faults at the PCC through 0.01 pu for 150 ms;
- +-25 deg persistent phase jumps;
- +-5 Hz/s ramps to +-0.2 Hz (inside the joint proof class) and to +-1 Hz (outside it);
- back-to-back sags: two 150 ms dips 0.6 s apart, to 0.3 pu and to 0 pu.

**Ride-through** means: no pole slip (inverter angle vs grid EMF angle never moves more than 180 deg from its pre-fault
value), frequency and angle settled in the last 0.5 s (within 0.05 Hz and 0.05 rad), and no PWM trip (OpenIBR only).

**Policies.** The setting is committed at 4.0 s (5.5 s for OpenIBR). Before that, the estimator policies run at a
commissioning power of 0.5 pu with the static setting.
- **static (OEM proxy):** a fixed setting and a fixed power from t = 0, no estimator, no dither.
- **tuner (unguarded adaptive):** at the grid SCR nearest the estimate, the cheapest (H, D) whose phasor simulation, or
  OpenIBR certificate, survives only the shallow 0.5 pu sag for t_req. Applied at P = 1 without a check.
- **steadfast:** the tuner's proposal goes through the guard with the estimator interval. If it is rejected, the policy
  steps up in cost order. If nothing is admitted, it calls `hf_guard_derate` (generic tables only; no OpenIBR power
  table exists). If that also fails ("no certified setting"), it falls back to the static setting and power.
- **oracle:** the same as steadfast, but the guard gets the exact true SCR.
- **t_req:** 150 ms (the ZVRT requirement) and 40 ms (the repo's benchmark value).

## Goal 2: what the OEM proxy is built from (public guidance only)

- **Current limit 1.2 pu, fixed.** This is the hardware limit the proofs assume. UNIFI Specifications for GFM IBRs v1
  (2022), section 3.5, p. 14, gives as an example short-term rating "1.5 times full-rated current for 2 s". I did not
  raise the limit to 1.5 pu, because the proof tables are for 1.2 pu. The NERC GFM white paper (Sept 2023), Appendix A,
  p. 26, lists "typical 1 pu or 1.5 pu at zero voltage" for fast fault current.
- **Fixed worst-case (H, D).** I found no public number for H or D in the NERC or UNIFI documents I read. The rule is mine:
  the (H, D) with the largest proved CCT at the weakest table SCR, applied everywhere. That gives (8, 40) for the generic
  tables and (1, 4) for OpenIBR (largest certified CCT at SCR 2). NERC (2023) chapter 1, pp. 1-2, asks for ride-through of
  faults and phase jumps within equipment ratings, with no tuning numbers.
- **Fixed curtailment at weak sites.** NERC Reliability Guideline "Integrating Inverter-Based Resources into Low Short
  Circuit Strength Systems" (Dec 2017), p. 3: decreasing IBR output directly increases SCR, and curtailment is a mitigation
  under weak-grid conditions. The threshold is my choice, not from those documents: P = min(1, SCR/3), so SCR in MW terms
  stays at or above 3. That curtails SCR 1.5, 2 and 2.5 to 0.50, 0.67 and 0.83 pu.
- **Requirement values.** These are the repo's IEEE 2800-2022 values: 25 deg phase jump and 5 Hz/s ROCOF. I still could not
  read the IEEE 2800 sag-duration table, so the 150 ms and 40 ms durations are design values, not clause numbers. UNIFI v1
  section 2.2 (pp. 10-11) only gives qualitative ride-through, asymmetrical-fault and phase-jump expectations.
- **Sources:**
  [UNIFI v1](https://www.energy.gov/sites/default/files/2023-09/Specs%20for%20GFM%20IBRs%20Version%201.pdf),
  [NERC GFM white paper 2023](https://www.nerc.com/comm/RSTC_Reliability_Guidelines/White_Paper_GFM_Functional_Specification.pdf),
  [NERC low-SCR guideline 2017](https://www.nerc.com/comm/RSTC_Reliability_Guidelines/Item_4a._Integrating%20_Inverter-Based_Resources_into_Low_Short_Circuit_Strength_Systems_-_2017-11-08-FINAL.pdf).
  UNIFI v2 (nrel.gov) did not resolve from this machine, so it was not read. No vendor data was used.

## Findings

1. **OpenIBR VSM: conservative everywhere tested.**
   - Fixed settings (T1): 0 optimistic points out of 144, including the 0.05 pu sag, which is outside its table. The EMT
     CCT was above the 1.0 s scan top at 94 of 108 in-class points.
   - Closed loop (T2): 0 admitted-then-slipped. 2 to 5 slips per policy, all on the 1 Hz ROCOF ramps.
   - Unbalanced faults, phase jumps and back-to-back ZVRT: rode through at every SCR under every policy (T6).
   - The worst events are the -1 Hz ramps: static rides 4 of 8 sites, tuner 7 of 8.
2. **Droop with circular current-reference limiting: the phasor proof is optimistic, and badly so at rated power.**
   - The trace shows the mechanism. At P = 1 the converter runs at about 1.0 pu current against a 1.2 pu limit. A short
     sag advances the droop angle a few degrees, and after clearing the voltage loop asks for more than 1.2 pu. The current
     reference stays saturated, the controller behaves as a current source, and the droop frequency runs away. A 1 ms dip
     at SCR 10, P = 1, H = 0.5, D = 5 was enough.
   - The phasor model's limiter is a virtual reactance and keeps synchronising power. This one does not.
   - Optimism falls with power: 29 of 90 points at P0 1.0, 11 of 90 at 0.7, 3 of 90 at 0.4.
   - The static baseline curtails weak sites to 0.5 to 0.83 pu, and those sites ride 12 to 16 of 17 events. At SCR 3 and
     above (P = 1) it rides only 5 of 17.
3. **dVOC with a virtual-impedance limiter: optimistic at P0 = 1 (54 of 90 points), and even more conservative than (a) where it holds** (median 0.19 of the EMT CCT).
   - With the bridge directly at the oscillator voltage, peak converter current reached a median 3.2 to 3.8 pu (T4 data,
     `i_peak_median` in `emt3_summary.json`), far above 1.2 pu and the UNIFI 1.5 pu example. The virtual impedance does
     not limit the first cycles. This was not analysed further.
   - At P = 1 the arrangement cannot always hold steady operation before a fault: 17 pre-fault slips under static (all at
     SCR 3) and 34 under the 150 ms tuner (at SCR 1.5 and 2).
4. **Admitted settings that slip before any fault.**
   - For (b) and (c) the guard's cheapest admitted settings are D = 5 with H = 2 or 4: very little damping in the swing
     equation.
   - Switched in during the 0.5 pu/s ramp from the commissioning power, they lost synchronism within about 0.3 s, with no
     fault. Trace: droop, SCR 4, (4, 5).
   - The same ramp in `verify/model.py` stays at 0.44 rad. The same setting switched in at constant power, with no dither,
     held in EMT for 3.5 s.
   - Commissioning at 1.0 pu instead (T3) reduces the pre-fault slips under the guard (droop steadfast at 40 ms: 85 to 51),
     though at SCR 1.5 and 2 the commissioning itself at 1.0 pu now fails. But then more fault-time slips inside the proved duty appear: droop 9 of 15 (steadfast) and
     10 of 24 (oracle).
   - The certificate covers a fault from an equilibrium, not a setpoint ramp or a parameter switch. For (b) and (c) a
     small-signal or ramp check would have to come before admission. A minimum D (or a maximum H/D) in the guard is the
     obvious candidate. I did not add one, because the guard was to stay unchanged.
5. **Estimator** (T7, commissioning at 0.5 pu):
   - Every interval held the true SCR before the fault (100% coverage, 24 of 24 runs).
   - The point estimate reads low: -32% (droop) and -33% (dVOC) at SCR 1.5, -11% and -13% for OpenIBR at SCR 1.5 and 2.
   - Below SCR 3 every interval is unbounded above and its lower end falls below the weakest table SCR. So the estimator
     policies found no certified setting at SCR 1.5 to 2.5 (plus SCR 3 for OpenIBR, whose table starts at 2) and fell back
     to static. The oracle got certified settings there, and for (b) and (c) those were the low-damping D = 5 settings of
     finding 4.
6. **OEM-proxy metrics** (T4):
   - **Frequency nadir:** medians 59.80 to 59.96 Hz for runs without a slip. The worst nadirs belong to the oracle or
     tuner policies of dVOC (58.2 to 58.3 Hz) and to every OpenIBR policy (58.6 to 58.9 Hz, on the -1 Hz ramps).
   - **Settling:** static settles fastest on OpenIBR (median 0.01 s). On droop and dVOC, static is not consistently
     fastest.
   - **Curtailment:** static and the 150 ms Steadfast curtail the same 3 sites (8,760 pu-h/yr summed over the 8 sites).
     The 40 ms Steadfast derates 4 sites (9,636 pu-h/yr).
   - **Event energy deficit:** about 0.02 to 0.30 pu-h over each 136-event set. It is dominated by slipped runs, not by curtailment.
   - **Sites needing derate:** static 3, Steadfast 3 or 4, oracle 2 or 3 (OpenIBR and generic).

## Limits

- One seed. One R value (0.02 pu). The SLG/LL fault resistance is 0.01 pu. Durations are 40 and 150 ms rather than a
  dense scan. The fixed-setting checks bisect the EMT CCT in 6 steps (about 9 ms for droop and dVOC, 16 ms for OpenIBR)
  and cap it at 0.6 s or 1.0 s.
- The droop and dVOC controllers are mine, tuned until stable in steady state:
  - droop: voltage-loop gain x16 and 0.5 feed-forward, after a discrete linear analysis showed the textbook gains and full
    feed-forward unstable with 100 us delay;
  - dVOC: limiter threshold raised from 1.0 to 1.1 pu.

  Other OEM tunings would behave differently. In particular, droop schemes that freeze the power loop during current
  limiting (common in practice) were not tested.
- The dVOC (H, D) mapping depends on a power filter I added. Unfiltered dVOC has H = 0 and is outside the guard's table.
- OpenIBR sees the capacitor node of my LCL plant, not its own harness network, so the SIL numbers are not reproduced
  here. They are a different plant.
- The proofs are balanced, single-machine, from equilibrium. The unbalanced, ramp and back-to-back rows are EMT
  observations only. The joint guard (`hf_guard_admit_joint`) was not used in the loop.
- "Settled" needs the frequency within 0.05 Hz in the last 0.5 s. Lightly damped settings that ring longer count as
  "not settled", and are listed separately from slips.

## Reproduce

```
sh adapters/emt3/build.sh          # needs ~/OpenIBR (branch harness/scripted-fault-sweeps), msys64 ucrt64 gcc, numpy
cd adapters/emt3
python run_emt3.py static && python run_emt3.py sound && python run_emt3.py closed && python run_emt3.py closed_pcomm1
python make_result.py
```

<!-- TABLES -->
### T1. Phasor proof vs EMT, fixed settings (balanced grid-EMF sags, `emt3_sound_<arch>.json`)

Proof class: sag depths the tables are proved for (generic: 0.05, 0.3, 0.5 pu; OpenIBR: 0, 0.3, 0.5 pu). Optimistic = the EMT plant slipped a pole on a fault 1 ms shorter than the proved time. Ratio = proved time / EMT critical clearing time (bisection, 6 steps), over points that rode through at the proved time.

| architecture | sags | points | slipped at proved - 1 ms (optimistic) | proved / EMT CCT median (min to max) | EMT CCT above scan top |
|---|---|---|---|---|---|
| (a) OpenIBR VSM | in proof class | 108 | 0 | 0.38 (0.12 to 0.60) | 94 |
| (a) OpenIBR VSM | outside (generic 0 pu, OpenIBR 0.05 pu) | 36 | 0 | 0.38 (0.20 to 0.60) | 26 |
| (b) droop + cascaded PI | in proof class | 270 | 43 | 0.44 (0.05 to 1.19) | 59 |
| (b) droop + cascaded PI | outside (generic 0 pu, OpenIBR 0.05 pu) | 90 | 34 | 0.56 (0.10 to 1.19) | 0 |
| (c) dVOC | in proof class | 270 | 63 | 0.19 (0.05 to 0.70) | 86 |
| (c) dVOC | outside (generic 0 pu, OpenIBR 0.05 pu) | 90 | 21 | 0.21 (0.05 to 0.71) | 17 |

Optimistic points by pre-fault power (in proof class):

| architecture | P0 1.0 | P0 0.7 | P0 0.4 |
|---|---|---|---|
| (b) droop + cascaded PI | 29 of 90 | 11 of 90 | 3 of 90 |
| (c) dVOC | 54 of 90 | 9 of 90 | 0 of 90 |

### T2. Closed loop, main sweep (commissioning at 0.5 pu, `emt3_closed_<arch>.json`)

8 SCRs x 17 events = 136 EMT runs per policy. Ride-through = no slip, settled in the last 0.5 s, no PWM trip. Pre-fault slip = lost synchronism between t = 1 s and the fault (after the commit). Admitted = the guard admitted a setting or hf_guard_derate proved a power. In duty = balanced single sag in the proof class, no longer than the proved time of the setting used at the true SCR.

| architecture | policy | ride-through | slips | of which pre-fault | not settled, no slip | PWM trip | admitted runs | admitted then slipped | of which in duty (in-duty runs) |
|---|---|---|---|---|---|---|---|---|---|
| (a) OpenIBR VSM | static | 131/136 | 4 | 0 | 1 | 0 | 0 | 0 | 0 (0) |
| (a) OpenIBR VSM | tuner (t_req 150 ms) | 135/136 | 1 | 0 | 0 | 0 | 0 | 0 | 0 (0) |
| (a) OpenIBR VSM | steadfast (t_req 150 ms) | 131/136 | 4 | 0 | 1 | 0 | 68 | 0 | 0 (20) |
| (a) OpenIBR VSM | oracle (t_req 150 ms) | 133/136 | 2 | 0 | 1 | 0 | 102 | 0 | 0 (30) |
| (a) OpenIBR VSM | tuner (t_req 40 ms) | 135/136 | 1 | 0 | 0 | 0 | 0 | 0 | 0 (0) |
| (a) OpenIBR VSM | steadfast (t_req 40 ms) | 131/136 | 4 | 0 | 1 | 0 | 68 | 0 | 0 (20) |
| (a) OpenIBR VSM | oracle (t_req 40 ms) | 133/136 | 2 | 0 | 1 | 0 | 102 | 0 | 0 (24) |
| (b) droop + cascaded PI | static | 69/136 | 67 | 0 | 0 | 0 | 0 | 0 | 0 (0) |
| (b) droop + cascaded PI | tuner (t_req 150 ms) | 34/136 | 102 | 17 | 0 | 0 | 0 | 0 | 0 (0) |
| (b) droop + cascaded PI | steadfast (t_req 150 ms) | 69/136 | 67 | 0 | 0 | 0 | 0 | 0 | 0 (0) |
| (b) droop + cascaded PI | oracle (t_req 150 ms) | 25/136 | 85 | 17 | 26 | 0 | 51 | 25 | 8 (18) |
| (b) droop + cascaded PI | tuner (t_req 40 ms) | 25/136 | 111 | 17 | 0 | 0 | 0 | 0 | 0 (0) |
| (b) droop + cascaded PI | steadfast (t_req 40 ms) | 44/136 | 92 | 85 | 0 | 0 | 85 | 85 | 15 (15) |
| (b) droop + cascaded PI | oracle (t_req 40 ms) | 4/136 | 132 | 119 | 0 | 0 | 136 | 132 | 23 (24) |
| (c) dVOC | static | 89/136 | 35 | 17 | 12 | 0 | 0 | 0 | 0 (0) |
| (c) dVOC | tuner (t_req 150 ms) | 62/136 | 72 | 34 | 2 | 0 | 0 | 0 | 0 (0) |
| (c) dVOC | steadfast (t_req 150 ms) | 83/136 | 41 | 0 | 12 | 0 | 0 | 0 | 0 (0) |
| (c) dVOC | oracle (t_req 150 ms) | 51/136 | 36 | 0 | 49 | 0 | 51 | 1 | 0 (18) |
| (c) dVOC | tuner (t_req 40 ms) | 21/136 | 96 | 17 | 19 | 0 | 0 | 0 | 0 (0) |
| (c) dVOC | steadfast (t_req 40 ms) | 48/136 | 60 | 51 | 28 | 0 | 85 | 54 | 9 (15) |
| (c) dVOC | oracle (t_req 40 ms) | 14/136 | 91 | 85 | 31 | 0 | 136 | 91 | 15 (24) |

Certificate of the setting actually used vs EMT, every balanced single-sag run of the sweep (all policies):

| architecture | cert says ride, EMT rides (no slip) | cert says ride, EMT SLIPS | not covered, EMT rides | not covered, EMT fails |
|---|---|---|---|---|
| (a) OpenIBR VSM | 192 | 0 | 200 | 0 |
| (b) droop + cascaded PI | 86 | 46 | 40 | 220 |
| (c) dVOC | 91 | 41 | 91 | 169 |

### T3. Sensitivity: commissioning at 1.0 pu (`emt3_closed_<arch>_pcomm1.json`)

8 SCRs x 17 events = 136 EMT runs per policy. Ride-through = no slip, settled in the last 0.5 s, no PWM trip. Pre-fault slip = lost synchronism between t = 1 s and the fault (after the commit). Admitted = the guard admitted a setting or hf_guard_derate proved a power. In duty = balanced single sag in the proof class, no longer than the proved time of the setting used at the true SCR.

| architecture | policy | ride-through | slips | of which pre-fault | not settled, no slip | PWM trip | admitted runs | admitted then slipped | of which in duty (in-duty runs) |
|---|---|---|---|---|---|---|---|---|---|
| (b) droop + cascaded PI | tuner (t_req 150 ms) | 28/136 | 108 | 34 | 0 | 0 | 0 | 0 | 0 (0) |
| (b) droop + cascaded PI | steadfast (t_req 150 ms) | 37/136 | 99 | 34 | 0 | 0 | 0 | 0 | 0 (0) |
| (b) droop + cascaded PI | oracle (t_req 150 ms) | 25/136 | 94 | 34 | 17 | 0 | 51 | 34 | 12 (18) |
| (b) droop + cascaded PI | tuner (t_req 40 ms) | 21/136 | 115 | 51 | 0 | 0 | 0 | 0 | 0 (0) |
| (b) droop + cascaded PI | steadfast (t_req 40 ms) | 4/136 | 121 | 51 | 11 | 0 | 102 | 87 | 12 (18) |
| (b) droop + cascaded PI | oracle (t_req 40 ms) | 6/136 | 116 | 34 | 14 | 0 | 136 | 116 | 16 (24) |
| (c) dVOC | tuner (t_req 150 ms) | 51/136 | 84 | 68 | 1 | 0 | 0 | 0 | 0 (0) |
| (c) dVOC | steadfast (t_req 150 ms) | 71/136 | 65 | 68 | 0 | 0 | 0 | 0 | 0 (0) |
| (c) dVOC | oracle (t_req 150 ms) | 56/136 | 80 | 68 | 0 | 0 | 51 | 51 | 18 (18) |
| (c) dVOC | tuner (t_req 40 ms) | 7/136 | 102 | 68 | 27 | 0 | 0 | 0 | 0 (0) |
| (c) dVOC | steadfast (t_req 40 ms) | 17/136 | 65 | 68 | 54 | 0 | 102 | 46 | 6 (18) |
| (c) dVOC | oracle (t_req 40 ms) | 9/136 | 82 | 68 | 45 | 0 | 136 | 82 | 12 (24) |

Certificate of the setting actually used vs EMT, every balanced single-sag run of the sweep (all policies):

| architecture | cert says ride, EMT rides (no slip) | cert says ride, EMT SLIPS | not covered, EMT rides | not covered, EMT fails |
|---|---|---|---|---|
| (b) droop + cascaded PI | 53 | 52 | 8 | 223 |
| (c) dVOC | 54 | 51 | 48 | 183 |

### T4. OEM-proxy benchmark metrics (main sweep)

f_min / max |f - f_grid|: inverter internal frequency, over runs without a slip. Settling: time after the last clearing until |f - f_grid| stays below 0.05 Hz, over runs that rode through. Event deficit: sum over the 136 runs of the integral of (1 pu - PCC power) from the fault to the end of the run (pu-h). Steady curtailment: sum over the 8 sites of (1 - P) x 8760 h (pu-h per year, if every site could otherwise run at 1 pu all year).

| architecture | policy | FRT survival | f_min median / worst [Hz] | max abs(f - f_grid) median [Hz] | settling median / max [s] | event deficit [pu-h] | sites below rated (of 8) | steady curtailment [pu-h/yr] | sites with no certified setting |
|---|---|---|---|---|---|---|---|---|---|
| (a) OpenIBR VSM | static | 131/136 | 59.962 / 58.627 | 0.152 | 0.01 / 2.97 | 0.0405 | 3 | 8760 | 0 |
| (a) OpenIBR VSM | tuner (t_req 150 ms) | 135/136 | 59.910 / 58.852 | 0.271 | 0.18 / 1.61 | 0.0191 | 0 | 0 | 0 |
| (a) OpenIBR VSM | steadfast (t_req 150 ms) | 131/136 | 59.962 / 58.859 | 0.182 | 0.07 / 2.90 | 0.0399 | 3 | 8760 | 4 |
| (a) OpenIBR VSM | oracle (t_req 150 ms) | 133/136 | 59.950 / 58.774 | 0.206 | 0.14 / 2.90 | 0.0348 | 2 | 7300 | 2 |
| (a) OpenIBR VSM | tuner (t_req 40 ms) | 135/136 | 59.910 / 58.852 | 0.271 | 0.18 / 1.61 | 0.0191 | 0 | 0 | 0 |
| (a) OpenIBR VSM | steadfast (t_req 40 ms) | 131/136 | 59.951 / 58.891 | 0.189 | 0.10 / 2.90 | 0.0396 | 3 | 8760 | 4 |
| (a) OpenIBR VSM | oracle (t_req 40 ms) | 133/136 | 59.930 / 58.857 | 0.209 | 0.16 / 2.90 | 0.0346 | 2 | 7300 | 2 |
| (b) droop + cascaded PI | static | 69/136 | 59.937 / 59.699 | 0.154 | 0.80 / 2.35 | 0.1598 | 3 | 8760 | 0 |
| (b) droop + cascaded PI | tuner (t_req 150 ms) | 34/136 | 59.957 / 59.741 | 0.190 | 0.15 / 2.20 | 0.1907 | 0 | 0 | 0 |
| (b) droop + cascaded PI | steadfast (t_req 150 ms) | 69/136 | 59.950 / 59.713 | 0.154 | 0.70 / 2.35 | 0.1589 | 3 | 8760 | 8 |
| (b) droop + cascaded PI | oracle (t_req 150 ms) | 25/136 | 59.907 / 59.369 | 0.334 | 0.70 / 2.35 | 0.1931 | 3 | 14016 | 5 |
| (b) droop + cascaded PI | tuner (t_req 40 ms) | 25/136 | 59.954 / 58.846 | 0.194 | 0.34 / 1.72 | 0.2016 | 0 | 0 | 0 |
| (b) droop + cascaded PI | steadfast (t_req 40 ms) | 44/136 | 59.925 / 59.713 | 0.173 | 0.70 / 2.21 | 0.2280 | 4 | 9636 | 3 |
| (b) droop + cascaded PI | oracle (t_req 40 ms) | 4/136 | 59.915 / 59.680 | 0.195 | 0.60 / 0.89 | 0.2972 | 2 | 1314 | 0 |
| (c) dVOC | static | 89/136 | 59.936 / 59.712 | 0.303 | 1.43 / 2.23 | 0.1198 | 3 | 8760 | 0 |
| (c) dVOC | tuner (t_req 150 ms) | 62/136 | 59.946 / 59.585 | 1.122 | 1.03 / 4.00 | 0.1165 | 0 | 0 | 0 |
| (c) dVOC | steadfast (t_req 150 ms) | 83/136 | 59.922 / 59.703 | 0.320 | 1.62 / 3.85 | 0.1229 | 3 | 8760 | 8 |
| (c) dVOC | oracle (t_req 150 ms) | 51/136 | 59.804 / 58.215 | 0.453 | 1.81 / 4.00 | 0.1195 | 3 | 14016 | 5 |
| (c) dVOC | tuner (t_req 40 ms) | 21/136 | 59.635 / 58.315 | 0.629 | 0.88 / 3.95 | 0.1293 | 0 | 0 | 0 |
| (c) dVOC | steadfast (t_req 40 ms) | 48/136 | 59.878 / 58.609 | 0.369 | 1.69 / 4.00 | 0.1333 | 4 | 9636 | 3 |
| (c) dVOC | oracle (t_req 40 ms) | 14/136 | 59.751 / 58.609 | 0.639 | 1.34 / 4.00 | 0.1396 | 2 | 1314 | 0 |

### T5. Settings chosen per site (main sweep): H, D, P, decision path

(a) OpenIBR VSM:

| SCR | static | tuner (t_req 150 ms) | steadfast (t_req 150 ms) | oracle (t_req 150 ms) | tuner (t_req 40 ms) | steadfast (t_req 40 ms) | oracle (t_req 40 ms) |
|---|---|---|---|---|---|---|---|
| 1.5 | (1, 4) P 0.50 none, 15/17 | (1, 1) P 1.00 tuner, 16/17 | (1, 4) P 0.50 nocert, 15/17 | (1, 4) P 0.50 nocert, 15/17 | (1, 1) P 1.00 tuner, 16/17 | (1, 4) P 0.50 nocert, 15/17 | (1, 4) P 0.50 nocert, 15/17 |
| 2 | (1, 4) P 0.67 none, 16/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 4) P 0.67 nocert, 16/17 | (1, 4) P 0.67 nocert, 16/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 4) P 0.67 nocert, 16/17 | (1, 4) P 0.67 nocert, 16/17 |
| 2.5 | (1, 4) P 0.83 none, 16/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 4) P 0.83 nocert, 16/17 | (1, 2) P 1.00 stepped, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 4) P 0.83 nocert, 16/17 | (1, 1) P 1.00 admitted, 17/17 |
| 3 | (1, 4) P 1.00 none, 16/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 4) P 1.00 nocert, 16/17 | (1, 2) P 1.00 stepped, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 4) P 1.00 nocert, 16/17 | (1, 1) P 1.00 admitted, 17/17 |
| 4 | (1, 4) P 1.00 none, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 2) P 1.00 stepped, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 admitted, 17/17 |
| 5 | (1, 4) P 1.00 none, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 2) P 1.00 stepped, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 admitted, 17/17 |
| 7 | (1, 4) P 1.00 none, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 admitted, 17/17 |
| 10 | (1, 4) P 1.00 none, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 tuner, 17/17 | (1, 1) P 1.00 admitted, 17/17 | (1, 1) P 1.00 admitted, 17/17 |

(b) droop + cascaded PI:

| SCR | static | tuner (t_req 150 ms) | steadfast (t_req 150 ms) | oracle (t_req 150 ms) | tuner (t_req 40 ms) | steadfast (t_req 40 ms) | oracle (t_req 40 ms) |
|---|---|---|---|---|---|---|---|
| 1.5 | (8, 40) P 0.50 none, 16/17 | (8, 40) P 1.00 tuner, 0/17 | (8, 40) P 0.50 nocert, 16/17 | (4, 5) P 0.55 derate, 0/17 | (0.5, 40) P 1.00 tuner, 3/17 | (8, 40) P 0.50 nocert, 16/17 | (4, 5) P 0.90 derate, 0/17 |
| 2 | (8, 40) P 0.67 none, 16/17 | (8, 40) P 1.00 tuner, 6/17 | (8, 40) P 0.67 nocert, 16/17 | (4, 5) P 0.55 derate, 0/17 | (0.5, 40) P 1.00 tuner, 4/17 | (8, 40) P 0.67 nocert, 16/17 | (4, 5) P 0.95 derate, 0/17 |
| 2.5 | (8, 40) P 0.83 none, 12/17 | (4, 40) P 1.00 tuner, 5/17 | (8, 40) P 0.83 nocert, 12/17 | (4, 5) P 0.30 derate, 0/17 | (0.5, 10) P 1.00 tuner, 3/17 | (8, 40) P 0.83 nocert, 12/17 | (4, 5) P 1.00 stepped, 0/17 |
| 3 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (0.5, 5) P 1.00 tuner, 3/17 | (4, 5) P 0.90 derate, 0/17 | (4, 5) P 1.00 stepped, 0/17 |
| 4 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (0.5, 5) P 1.00 tuner, 4/17 | (4, 5) P 1.00 stepped, 0/17 | (4, 5) P 1.00 stepped, 0/17 |
| 5 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (0.5, 5) P 1.00 tuner, 4/17 | (4, 5) P 1.00 stepped, 0/17 | (2, 20) P 1.00 stepped, 4/17 |
| 7 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 4/17 | (8, 40) P 1.00 nocert, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (0.5, 5) P 1.00 tuner, 4/17 | (4, 5) P 1.00 stepped, 0/17 | (2, 5) P 1.00 stepped, 0/17 |
| 10 | (8, 40) P 1.00 none, 5/17 | (0.5, 40) P 1.00 tuner, 4/17 | (8, 40) P 1.00 nocert, 5/17 | (8, 40) P 1.00 nocert, 5/17 | (0.5, 5) P 1.00 tuner, 0/17 | (2, 5) P 1.00 stepped, 0/17 | (2, 5) P 1.00 stepped, 0/17 |

(c) dVOC:

| SCR | static | tuner (t_req 150 ms) | steadfast (t_req 150 ms) | oracle (t_req 150 ms) | tuner (t_req 40 ms) | steadfast (t_req 40 ms) | oracle (t_req 40 ms) |
|---|---|---|---|---|---|---|---|
| 1.5 | (8, 40) P 0.50 none, 16/17 | (8, 40) P 1.00 tuner, 1/17 | (8, 40) P 0.50 nocert, 16/17 | (4, 5) P 0.55 derate, 1/17 | (0.5, 40) P 1.00 tuner, 3/17 | (8, 40) P 0.50 nocert, 16/17 | (4, 5) P 0.90 derate, 0/17 |
| 2 | (8, 40) P 0.67 none, 15/17 | (8, 40) P 1.00 tuner, 0/17 | (8, 40) P 0.67 nocert, 16/17 | (4, 5) P 0.55 derate, 0/17 | (0.5, 40) P 1.00 tuner, 3/17 | (8, 40) P 0.67 nocert, 16/17 | (4, 5) P 0.95 derate, 0/17 |
| 2.5 | (8, 40) P 0.83 none, 2/17 | (4, 40) P 1.00 tuner, 2/17 | (8, 40) P 0.83 nocert, 2/17 | (4, 5) P 0.30 derate, 1/17 | (0.5, 10) P 1.00 tuner, 3/17 | (8, 40) P 0.83 nocert, 2/17 | (4, 5) P 1.00 stepped, 0/17 |
| 3 | (8, 40) P 1.00 none, 0/17 | (0.5, 40) P 1.00 tuner, 3/17 | (8, 40) P 1.00 nocert, 2/17 | (8, 40) P 1.00 nocert, 2/17 | (0.5, 5) P 1.00 tuner, 0/17 | (4, 5) P 0.90 derate, 0/17 | (4, 5) P 1.00 stepped, 0/17 |
| 4 | (8, 40) P 1.00 none, 10/17 | (0.5, 40) P 1.00 tuner, 13/17 | (8, 40) P 1.00 nocert, 4/17 | (8, 40) P 1.00 nocert, 4/17 | (0.5, 5) P 1.00 tuner, 3/17 | (4, 5) P 1.00 stepped, 0/17 | (4, 5) P 1.00 stepped, 0/17 |
| 5 | (8, 40) P 1.00 none, 14/17 | (0.5, 40) P 1.00 tuner, 15/17 | (8, 40) P 1.00 nocert, 11/17 | (8, 40) P 1.00 nocert, 11/17 | (0.5, 5) P 1.00 tuner, 3/17 | (4, 5) P 1.00 stepped, 0/17 | (2, 20) P 1.00 stepped, 14/17 |
| 7 | (8, 40) P 1.00 none, 16/17 | (0.5, 40) P 1.00 tuner, 15/17 | (8, 40) P 1.00 nocert, 16/17 | (8, 40) P 1.00 nocert, 16/17 | (0.5, 5) P 1.00 tuner, 3/17 | (2, 20) P 1.00 stepped, 14/17 | (2, 5) P 1.00 stepped, 0/17 |
| 10 | (8, 40) P 1.00 none, 16/17 | (0.5, 40) P 1.00 tuner, 13/17 | (8, 40) P 1.00 nocert, 16/17 | (8, 40) P 1.00 nocert, 16/17 | (0.5, 5) P 1.00 tuner, 3/17 | (2, 5) P 1.00 stepped, 0/17 | (2, 5) P 1.00 stepped, 0/17 |

### T6. Ride-through per event (main sweep, out of 8 SCRs)

(a) OpenIBR VSM:

| event | static | tuner (t_req 150 ms) | steadfast (t_req 150 ms) | oracle (t_req 150 ms) | tuner (t_req 40 ms) | steadfast (t_req 40 ms) | oracle (t_req 40 ms) |
|---|---|---|---|---|---|---|---|
| ZVRT 0 pu 150 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| sag 0.05 pu 40 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| sag 0.05 pu 150 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| sag 0.3 pu 40 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| sag 0.3 pu 150 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| sag 0.5 pu 40 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| sag 0.5 pu 150 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| SLG at PCC 150 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| LL at PCC 150 ms | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| phase jump +25 deg | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| phase jump -25 deg | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| +5 Hz/s to +0.2 Hz | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| -5 Hz/s to -0.2 Hz | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| +5 Hz/s to +1 Hz | 7 | 8 | 7 | 7 | 8 | 7 | 7 |
| -5 Hz/s to -1 Hz | 4 | 7 | 4 | 6 | 7 | 4 | 6 |
| two 0.3 pu 150 ms sags 0.6 s apart | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| two 0 pu 150 ms sags 0.6 s apart | 8 | 8 | 8 | 8 | 8 | 8 | 8 |

(b) droop + cascaded PI:

| event | static | tuner (t_req 150 ms) | steadfast (t_req 150 ms) | oracle (t_req 150 ms) | tuner (t_req 40 ms) | steadfast (t_req 40 ms) | oracle (t_req 40 ms) |
|---|---|---|---|---|---|---|---|
| ZVRT 0 pu 150 ms | 2 | 0 | 2 | 0 | 0 | 2 | 0 |
| sag 0.05 pu 40 ms | 8 | 2 | 8 | 5 | 0 | 3 | 0 |
| sag 0.05 pu 150 ms | 2 | 0 | 2 | 0 | 0 | 2 | 0 |
| sag 0.3 pu 40 ms | 8 | 2 | 8 | 5 | 0 | 3 | 0 |
| sag 0.3 pu 150 ms | 3 | 0 | 3 | 0 | 0 | 3 | 0 |
| sag 0.5 pu 40 ms | 8 | 7 | 8 | 5 | 1 | 3 | 1 |
| sag 0.5 pu 150 ms | 3 | 1 | 3 | 0 | 0 | 3 | 0 |
| SLG at PCC 150 ms | 3 | 0 | 3 | 0 | 0 | 3 | 0 |
| LL at PCC 150 ms | 3 | 0 | 3 | 0 | 0 | 3 | 0 |
| phase jump +25 deg | 3 | 3 | 3 | 0 | 2 | 3 | 0 |
| phase jump -25 deg | 2 | 0 | 2 | 0 | 0 | 2 | 0 |
| +5 Hz/s to +0.2 Hz | 8 | 7 | 8 | 5 | 7 | 3 | 1 |
| -5 Hz/s to -0.2 Hz | 3 | 5 | 3 | 0 | 5 | 3 | 1 |
| +5 Hz/s to +1 Hz | 8 | 7 | 8 | 5 | 7 | 3 | 1 |
| -5 Hz/s to -1 Hz | 0 | 0 | 0 | 0 | 3 | 0 | 0 |
| two 0.3 pu 150 ms sags 0.6 s apart | 3 | 0 | 3 | 0 | 0 | 3 | 0 |
| two 0 pu 150 ms sags 0.6 s apart | 2 | 0 | 2 | 0 | 0 | 2 | 0 |

(c) dVOC:

| event | static | tuner (t_req 150 ms) | steadfast (t_req 150 ms) | oracle (t_req 150 ms) | tuner (t_req 40 ms) | steadfast (t_req 40 ms) | oracle (t_req 40 ms) |
|---|---|---|---|---|---|---|---|
| ZVRT 0 pu 150 ms | 5 | 4 | 4 | 2 | 0 | 3 | 1 |
| sag 0.05 pu 40 ms | 5 | 4 | 5 | 3 | 0 | 3 | 1 |
| sag 0.05 pu 150 ms | 4 | 4 | 4 | 2 | 0 | 3 | 1 |
| sag 0.3 pu 40 ms | 6 | 3 | 5 | 4 | 0 | 3 | 1 |
| sag 0.3 pu 150 ms | 6 | 3 | 5 | 3 | 0 | 3 | 1 |
| sag 0.5 pu 40 ms | 6 | 4 | 5 | 3 | 0 | 3 | 1 |
| sag 0.5 pu 150 ms | 6 | 4 | 5 | 3 | 0 | 3 | 1 |
| SLG at PCC 150 ms | 6 | 4 | 6 | 4 | 0 | 3 | 1 |
| LL at PCC 150 ms | 6 | 4 | 5 | 3 | 0 | 3 | 1 |
| phase jump +25 deg | 6 | 5 | 6 | 4 | 2 | 3 | 1 |
| phase jump -25 deg | 6 | 4 | 5 | 3 | 0 | 3 | 1 |
| +5 Hz/s to +0.2 Hz | 7 | 6 | 8 | 6 | 7 | 3 | 1 |
| -5 Hz/s to -0.2 Hz | 4 | 3 | 4 | 2 | 5 | 3 | 1 |
| +5 Hz/s to +1 Hz | 7 | 7 | 8 | 5 | 7 | 4 | 1 |
| -5 Hz/s to -1 Hz | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| two 0.3 pu 150 ms sags 0.6 s apart | 5 | 3 | 4 | 2 | 0 | 3 | 0 |
| two 0 pu 150 ms sags 0.6 s apart | 4 | 0 | 4 | 2 | 0 | 2 | 0 |

### T7. Online estimator at the commit (steadfast runs, seed 1)

| architecture | SCR nominal | SCR exact at the measurement point | SCR_hat | interval | coverage before the fault |
|---|---|---|---|---|---|
| (a) OpenIBR VSM | 1.5 | 1.457 | 1.29 | 0.43 to unbounded | 100.0% |
| (a) OpenIBR VSM | 2.0 | 1.923 | 1.67 | 0.54 to unbounded | 100.0% |
| (a) OpenIBR VSM | 2.5 | 2.379 | 2.15 | 0.84 to unbounded | 100.0% |
| (a) OpenIBR VSM | 3.0 | 2.827 | 2.65 | 1.21 to unbounded | 100.0% |
| (a) OpenIBR VSM | 4.0 | 3.694 | 3.60 | 2.07 to 13.76 | 100.0% |
| (a) OpenIBR VSM | 5.0 | 4.526 | 4.48 | 2.95 to 9.32 | 100.0% |
| (a) OpenIBR VSM | 7.0 | 6.089 | 6.08 | 4.58 to 9.07 | 100.0% |
| (a) OpenIBR VSM | 10.0 | 8.202 | 8.23 | 6.66 to 10.77 | 100.0% |
| (b) droop + cascaded PI | 1.5 | 1.501 | 1.02 | 0.33 to unbounded | 100.0% |
| (b) droop + cascaded PI | 2.0 | 2.000 | 1.62 | 0.58 to unbounded | 100.0% |
| (b) droop + cascaded PI | 2.5 | 2.499 | 2.20 | 1.00 to unbounded | 100.0% |
| (b) droop + cascaded PI | 3.0 | 2.997 | 2.75 | 1.52 to 14.85 | 100.0% |
| (b) droop + cascaded PI | 4.0 | 3.990 | 3.80 | 2.53 to 7.66 | 100.0% |
| (b) droop + cascaded PI | 5.0 | 4.979 | 4.82 | 3.35 to 8.56 | 100.0% |
| (b) droop + cascaded PI | 7.0 | 6.937 | 6.72 | 4.76 to 11.46 | 100.0% |
| (b) droop + cascaded PI | 10.0 | 9.812 | 9.52 | 6.85 to 15.58 | 100.0% |
| (c) dVOC | 1.5 | 1.501 | 1.00 | 0.33 to unbounded | 100.0% |
| (c) dVOC | 2.0 | 2.000 | 1.60 | 0.60 to unbounded | 100.0% |
| (c) dVOC | 2.5 | 2.499 | 2.18 | 1.04 to unbounded | 100.0% |
| (c) dVOC | 3.0 | 2.997 | 2.74 | 1.56 to 11.15 | 100.0% |
| (c) dVOC | 4.0 | 3.990 | 3.79 | 2.58 to 7.10 | 100.0% |
| (c) dVOC | 5.0 | 4.979 | 4.79 | 3.43 to 7.92 | 100.0% |
| (c) dVOC | 7.0 | 6.937 | 6.69 | 4.89 to 10.59 | 100.0% |
| (c) dVOC | 10.0 | 9.812 | 9.45 | 7.05 to 14.35 | 100.0% |

<!-- /TABLES -->
