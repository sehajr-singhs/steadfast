# Steadfast

Open-source, generalizable supervisory control stack for grid-forming inverters. A supervisory layer (a rule or a
learned policy) proposes controller settings; a certificate decides whether they are allowed. The stack covers the
offline proofs on phasor models, the generated C guard, a grid-strength estimator, and tests in EMT (three controller
architectures, with per-architecture tables for droop + PI and dVOC), in OpenModelica with OpenIPSL, and on an
emulated Cortex-M. One guard, one kernel, every architecture.

Status: research prototype. Proofs on phasor models, EMT for validation, processor-in-the-loop on an emulated
Cortex-M under QEMU (not hardware). Limits are listed at the end.

## Pieces

| folder | what it is |
|---|---|
| `verify/model.py` | generic grid-forming inverter (virtual synchronous machine, circular current limiter) against a grid of strength SCR |
| `verify/certify.py` | energy (Lyapunov) certificate with the basin condition; certified critical clearing time (CCT) |
| `verify/envelope.py` | certifies CCT over a family (SCR x H x D x sag depth), checks soundness and tightness by simulation, exports `guard/steadfast_envelope_autogen.h` |
| `verify/cells3d.py` | proves boxes with SCR (and P0) as interval dimensions; `verify/cellkern.c` is its C port for speed, checked identical to the Python reference |
| `guard/` | `steadfast_guard.c`: C99, no heap, admits a proposed (H, D) for a measured SCR interval only if the proved CCT covers the required ride-through time, and returns a certified power ceiling when nothing is admitted. `test_guard.c`: unit checks and timing |
| `bench/benchmark.py` | fixed tuning vs test-list adaptive tuning vs guarded adaptive tuning, calling the C guard through ctypes |
| `site/` | whitepaper page |

## Results (all reproducible with the commands below)

**Envelope** (`verify/envelope.py`): 300 points (SCR 1.5 to 10, H 0.5 to 8 s, D 5 to 40, sags to 0.05 / 0.3 / 0.5 pu, rated power).
- Soundness: a fault 1 ms shorter than every certified CCT was simulated at all 300 points: **0 violations**.
- Tightness: certified CCT is a median 0.82 of the simulated CCT (where the simulated CCT is at least 50 ms: median 0.77,
  range 0.33 to 1.12; values above 1 are within the 10 ms step used to find the simulated CCT).

**Guard** (`guard/test_guard.exe`): all unit checks pass. The first version took about 90 ns per decision with the 2-D cell lookup;
the current per-call timings are in `RESULT_P1.md` (laptop CPU, x86, -O2). That is not an embedded timing claim; a C2000 or
similar target still has to be measured.

**Benchmark** (`bench/benchmark.py`, required ride-through 40 ms for all three sags):

| policy | sites failing a required sag | sites flagged "no certified setting" | mean H where a setting was used |
|---|---|---|---|
| fixed (one setting for every site) | 1 of 5 (SCR 1.5) | 0 | 4.00 s |
| adaptive, tuned on a test list (shallow sag only) | 2 of 5 (SCR 1.5, 2) | 0 | 0.60 s |
| adaptive + Steadfast guard | **0 of 5** | 1 (SCR 1.5) | 1.88 s |

The test-list policy looks fine on the cases it was tuned on and fails the deep sags. The guarded policy never
fails, uses less than half the inertia of the fixed setting, and instead of failing at SCR 1.5 it reports that no
certified setting exists there, which is the honest answer (that site needs power curtailment or a different mode).

## Limits

- The proofs use a phasor model of one generic inverter against a Thevenin grid. EMT is used for validation only (the
  virtual HIL section below runs the guard inside OpenIBR's EMT loop); unbalanced faults are proved in a
  sequence-phasor model (`verify/phys/`, below), and phase jumps are certified separately (`verify/phasejump.py`) and
  together with a sag and a frequency ramp in `verify/joint.py` (P2 below).
- The 2-state guard tables assume the inner voltage loop is slow or held. With a fast terminal-voltage regulator
  (tau_v = 0.2 ms) the published 2-state time is not safe on stiff grids: 4 of 720 simulated members lost synchronism,
  all near SCR 37, and 38 more had no equilibrium under that regulator (`RESULT_VLOOP2.md`). The two-timescale
  certificate covers tau_v up to 0.1 s only in some cells, mostly at 0.5 or 0.75 of the 2-state time, and never for D
  below 20 at rated power.
- The C guard uses the proved cell values (`guard/steadfast_cells_autogen.h`, from `verify/export_cells.py`), so any
  (H, D) inside the table is covered by a proof at a grid SCR. SCR between grid values used to be snapped down to the
  next grid value with `proved = 0`, because CCT is not monotone in SCR (worst step down 0.004 s). It is now proved by
  the 3-D cells (see the P1 section below); the old behaviour is kept as `hf_guard_admit_snap`.
- No hardware yet. The processor-in-the-loop runs the guard and the set-membership estimator on an emulated
  Cortex-M4F and Cortex-M7 under QEMU (`RESULT_PIL.md`), fed recorded SIL and EMT inputs; QEMU is not cycle-accurate,
  so it gives bit identity and instruction counts, not timing. A hardware test is planned.
- The benchmark's adaptive policy is a rule; the learned policy is in `learn/` (see below).
- Against the static OEM proxy in the three-architecture EMT study (generic tables, 150 ms requirement) Steadfast ties
  the baseline on OpenIBR and falls back to the static setting on droop + dVOC, so it does not win on ride-through
  there; with the per-architecture tables at 40 ms it wins on droop + PI (87 vs 69 runs) and loses on dVOC (52 vs 89).
  The static baseline keeps its ride-through by holding P = min(1, SCR/3) on weak grids (8,760 pu-h/yr of steady
  curtailment over the 8 sites); Steadfast curtails more at 40 ms (17,082 pu-h/yr droop + PI, 33,726 pu-h/yr dVOC)
  and the unguarded tuner curtails none but slips on most faults (at 150 ms: 102 of 136 droop + PI, 72 of 136 dVOC).
- The guard takes an SCR interval and requires every SCR in it to be covered. The proof only holds if the interval
  really contains the true SCR. The set-membership estimator (`adapters/openibr/sil/sil_est_sm.c`, RESULT_EST.md) gives
  an interval that is guaranteed under its stated noise model (Gaussian sensor noise with known sigma, a 2% model-error
  term checked on one harness, constant grid EMF within each 2 s window); it needs a 3.5 pu voltage ADC range. The
  earlier RLS estimator (`sil_est.c`) has an empirical bound and is kept for the published SIL results.
- Estimator (set-membership, `sil_est_sm.c`; `RESULT_EST.md`): the interval held the true SCR at 1,040,080 of 1,040,080
  pre-fault steps in 40 runs (SCR 1.5 to 10, 5 seeds); in closed loop the guard found a certified setting in 45 of 75
  guarded runs, the same as the guard fed the exact SCR, and no admitted run slipped. This replaces the earlier RLS
  estimator (`sil_est.c`), which is kept only for the published SIL results: its point estimate read the grid weaker
  than it is by 12 to 20% (mean) and its intervals were wide (SCR 3: 1.47 to 5.88 at worst), so with it the guard
  found no certified setting at SCR 1.5, 2 and 3.
- Closed loop with the old generic tables, 300 EMT runs (5 SCRs x 3 sags x 5 durations up to 0.6 s, 4 policies): every
  run rode through, under every policy. Guard admitted and slipped: 0. The phasor certificate never predicted a
  ride-through that EMT missed; it is conservative against this EMT plant. With the per-architecture tables (`emt4`,
  `RESULT_EMT4.md`), fixed-setting soundness is 0 slips at the proved time minus 1 ms for 380 droop + PI points and
  162 dVOC points; closed loop at a 40 ms requirement, droop + PI rides through 87 of 136 runs (static 69, tuner 25)
  and dVOC 52 of 136 (static 89, tuner 21). The per-architecture proof is still conservative: proved time is a median
  0.19 of the simulated limit for droop + PI and 0.08 for dVOC. Slips only appear on 0 pu sags of 3 s, far beyond
  every certified time.
- Timing on an x86 laptop (not a DSP): 28 to 38 TSC ticks (2.0 GHz TSC) per guard call at p50 after the timer overhead,
  supervisory step p50 0.5 to 0.6 us (9 runs), guard object 928 bytes of code and 256 bytes of tables at -O2, no RAM.

Build with `sh adapters/openibr/sil/build.sh` (needs `~/OpenIBR` on branch `harness/scripted-fault-sweeps`); OpenIBR is
Apache 2.0, copyright 2025 Heron Power Electronics Company, and is linked at build time, not copied here.

## Set-membership SCR estimator for the SIL (`SIL_EST=sm`)

`adapters/openibr/sil/sil_est_sm.c`: a second estimator behind an env switch (the default build reproduces the committed SIL
JSON field for field, 20 of 20 runs checked). It demodulates the PCC relation `V = E + R I + (X / w_n)(j w_f I + dI/dt)` at two
small reactive dither tones (4 and 7 Hz) with a Nuttall window, so the inverter's own dynamics stay out of the error term, and
bounds the error term by term: Gaussian sensor noise (k = 6.45, exceeded with probability 0.9e-9 per equation), quantization
(Azuma-Hoeffding), grid EMF leakage (bounded rigorously offline, `sm_leak.py`) and an assumed 2% unmodelled network error
(measured at most 0.86% on this harness with the noise off). The (R, X) enclosure is a polygon cut by strips; the guard gets
`[1 / max |Z|, 1 / min |Z|]`. Full tables, assumptions and limits: `RESULT_EST.md`.

- Accuracy, 40 runs (SCR 1.5 to 10, 5 seeds), 0.02 pu per tone: the interval held the true SCR at 1,040,080 of 1,040,080
  pre-fault steps, and the exact complex impedance stayed inside the polygon at all of them. The mean error of the polygon
  centre is within 1% at every SCR. Mean width hi/lo: 1.4 at SCR 1.5 to 3, 1.84 at SCR 10.
- Closed loop, 300 EMT runs: the guard found a certified setting in 45 of 75 guarded runs, the same as the guard fed the
  exact SCR (45 of 75) and up from 30 of 75 with the RLS estimator. All 300 runs rode through; guard admitted then slipped: 0.
- The default 1.5 pu voltage ADC range clips on the SIL's pre-fault oscillation (peaks 1.9 to 3.0 pu at SCR 1.5 to 7). This
  estimator drops clipped windows, so the main runs use a 3.5 pu range. With that range the old RLS point estimate is within
  2.1% at every SCR: its 12 to 20% low bias was the clipping.
- 1,688 bytes of state (against 427,344), no heap; Cortex-M7 `-Os` code 5,650 bytes, M4F 9,878 bytes plus soft double;
  x86 per update p50 448 TSC ticks (2.0 GHz) at -O2, about 17,000 to 27,000 ticks when a window closes (every 0.5 s). No
  Cortex-M cycle counts (no simulator here).
- Conditional guarantee: Gaussian noise of known sigma, EMF constant within each 2 s window (a 0.04 pu |V| step detector
  catches sags that stay inside the voltage band; slow changes are not caught), the 2% model error, Z constant.

## Learned layer

`learn/policy.py` trains a small numpy MLP that maps estimated SCR to a proposed (H, D) setting from the certified grid, using `verify/model.simulate` on off-grid SCR values. `bench/benchmark_learned.py` compares the learned policy with the fixed setting, the test-list rule and the C guard, and runs an SCR estimation error sweep. See `RESULTS_learned.md` for the tables and limits.

## Run

```
pip install numpy
cd verify && python envelope.py          # about 9 minutes on a laptop
cd ../guard && gcc -std=c99 -O2 -o test_guard test_guard.c steadfast_guard.c && ./test_guard
gcc -std=c99 -O2 -shared -o steadfast_guard.dll steadfast_guard.c   # .so on Linux
cd ../bench && python benchmark.py
cd ../verify && gcc -O2 -shared -o cellkern.dll cellkern.c && python cells3d.py A && python cells3d.py B && python export_cells3d.py
cd ../bench && python cell3d_soundness.py && python derate_table.py && python benchmark_scr_interval.py && python repro_check.py
```

Apache 2.0. Sehaj Randhir Singh.

## Phase jumps and frequency events

`verify/phasejump.py` certifies the maximum grid phase jump in both directions with the energy certificate and checks soundness by simulation over the full grid. `verify/phasejump_ieee.py` compares the certified jump with the IEEE 2800-2022 phase jump requirement. `verify/freq_event.py` simulates grid frequency steps and ROCOF ramps; these are simulation only, not a certificate. See `RESULT_H3.md` for the tables and limits.

<!-- P1 -->
## Continuous SCR, SCR error and a certified power ceiling (`verify/cells3d.py`)

SCR is now a proof dimension. Each cell is a box H x D x [SCR] (and x [P0] in the power table): the same energy
certificate and basin condition, checked on the whole enclosure with interval bounds over the grid reactance 1/SCR,
plus branch and bound on H and D. 80 SCR cells cover SCR 1.5 to infinity. Over the whole grid interval SCR 1.5 to 2
the proved time is 6.4 to 18.2 ms depending on the (H, D) cell; over SCR 10 to infinity 20.4 to 59.0 ms.
Against the simulated CCT at 300 random off-grid points the proved value is a median 0.50 of it (range 0.22 to 0.77).

- `hf_guard_admit` with an off-grid SCR now returns `proved = 1` from the 3-D cells. With an SCR error it requires
  every SCR in [scr_est (1 - e), scr_est (1 + e)] to be covered and takes the minimum over the covering cells
  (`hf_guard_admit_range` takes the interval directly). Grid SCR with zero error uses the old 2-D path unchanged.
- `hf_guard_derate` returns the largest proved pre-fault power P0 (cells from 0.2 to 1.0 pu) and an (H, D) for the
  required ride-through time, with `proved = 1`, so the inverter can derate instead of tripping.
- Soundness through the C guard: 14220 faults at the proved time minus 1 ms (off-grid SCR points, SCR
  intervals, derated power, the power table directly), 0 slips (`bench/cell3d_soundness.json`).
- Guard: 426 checks, 0 failed; 181 ns for one SCR value, 282 ns for SCR +-20%, 565 to 1999 ns for a derate call on a loaded laptop (x86, -O2; not an embedded timing claim).
- `bench/benchmark.py`, `bench/cell_soundness.py` and `bench/benchmark_learned.py` give byte-identical JSON
  (`bench/repro_check.json`); the learned benchmark now calls the legacy `hf_guard_admit_snap` it was published with.
- The proof tables are specific to the controller model they were proved on. In EMT (RESULT_EMT3.md) the same guard
  with OpenIBR's own tables was conservative (0 admitted-then-slipped), but with the generic tables a droop + PI
  controller and a dVOC controller slipped at proved times, and a static worst-case setting matched or beat the
  guarded tuner on ride-through. Each architecture needs its own reduced-model proof, and the certificate does not
  cover parameter switches during power ramps (a minimum-damping rule is needed).
- Not proved: that each member has a single equilibrium crossing inside the pre-fault bracket (checked at every
  simulated point, 0 violations). Rounding is not directed. SCR below 1.5 and P0 below 0.2 pu are not covered.

Tables, derating results and limits: `RESULT_P1.md`.
<!-- /P1 -->

## Fleet: four inverters on one feeder (`verify/fleet/`)

Four copies of the Steadfast VSM, each with its own (H, D) from the cell table, on a lossy radial feeder with a weak tie, Kron-reduced. Two grid-tie strengths (`base`, `weak`). See `RESULT_FLEET.md` for every table and the limits.

- Monolithic Lur'e certificate over all 16 states with the current limiter as sector channels, solved as an LMI and re-proved in interval arithmetic. It is proved only on boxes where no limiter is active (7 of 16 boxes at rated power); every box that reaches the limit fails a necessary vertex test. Certified clearing times are 0.02 to 0.21 ms against simulated 60 to 400 ms. This is a negative result: the certificate shows the fleet is locally stable, nothing more.
- Interaction screen: every inverter picks a cell its own guard admits at its planning SCR (t_req = 20 ms). Base grid tie: 0 of 8,100 combos fail as a fleet. Weak shared grid tie: 992 of 2,916 combos fail a 20 ms grid sag as a fleet while every member rides the same sag through alone. Local certificates are not a fleet guarantee when the inverters share a weak tie.
- A per-inverter passivity condition that would imply the fleet certificate holds for 0 of 8,100 combos: the network's allowance is short by a factor above 4e4.
- Using a fleet-aware SCR in the guard instead admits nothing in either network, so it is safe but rejects every combo that works.

```
cd verify/fleet && python check_single.py && python certify_fleet.py && python screen.py
FLEET_NET=weak python screen.py && python local_condition.py && python remedy_scr.py && python make_result_fleet.py
```
The screens took 53 min (weak) and 90 min (base) on 2 Modal CPU cores; the certificate and local-condition runs about 6 min each.

<!-- P2 -->
## Joint ride-through certificate, voltage loops, estimator bias (P2)

- **One proof for sag + phase jump + frequency ramp** (`verify/joint.py`, C port `verify/jointkern.c`): per H x D x SCR x P0
  cell, a sag of any listed depth lasting up to the proved time, a phase jump of up to +-theta at inception (undone at
  clearing) and a monotone frequency ramp with bounded ROCOF and final offset, all at once. The ramp is an input in the
  rotor-angle frame; after clearing the energy can rise by at most (H^2/D) rho w_m + (u_lo - delta_L) D w_m / W0 for any
  ramp shape and duration, and the proof requires the clearing energy plus that rise to stay below the barrier. Checked by
  simulation at every corner of each class (`verify/joint_sound.py`). Exported to `guard/steadfast_joint_autogen.h`;
  `hf_guard_admit_joint(...)` admits only if a stored class contains the requested disturbance.
- **Voltage loop** (`verify/vloop.py`): composite W + c (E - 1)^2 proof for a 3-state EMF-lag family. A fast-loop bound
  (tau_v <= tau_star) could not be proved for any cell; slow loops (tau_v >= tau_min) and the anti-windup variant are proved
  for most cells. The generalization study's loops fall in the unproved gap.
- **SIL estimator bias**: caused by clipping of the PCC voltage in the 1.5 pu ADC range (the harness PCC carries large
  high-frequency content). An estimator channel with a 4 pu range removes the bias; new result files only, the
  published SIL files are unchanged.

Numbers, tables and what did not work: `RESULT_P2.md`.
<!-- /P2 -->

<!-- PHYS -->
## Electro-thermal current headroom and unbalanced faults (`verify/phys/`)

Junction temperature of one switch position of the Infineon FF6MR12W2M1H_B11 SiC module (public datasheet, final datasheet rev 1.10, 2025-03-14): loss model from the datasheet (conduction I_rms^2 R_on(Tj), switching f_sw E_sw(V, I), recovery and dead time), a 2-state Foster model fitted as an upper envelope of the datasheet's 4-term Z_th, and an interval bound on Tj during and after the fault. The energy certificate is re-proved with the current limit raised to 1.2 to 1.8 pu during the fault (back to 1.2 pu at clearing).

- Thermal-aware short-term limit vs the fixed 1.2 pu cap, rated power, 10560 (SCR, H, D, Tj0) cells: certified ride-through a median 1.04 times longer (range 1.00 to 1.06, largest gain 2.6 ms). Simulation agrees that the gain is small (simulated CCT at 1.8 pu is a median 1.05 times the 1.2 pu value): the virtual-reactance limiter keeps fault current mostly reactive, so more current buys little active power in a deep sag.
- Thermal proof: with Tj0 = 65 to 70 C, 1.8 pu is thermally proved for 143.6 ms; from 115 to 120 C for 57.0 ms; 1.5 pu holds for the full 250 ms cap at every reachable Tj0 (Tj0 above 122.2 C is not reachable under the pre-fault assumption that the current stayed within 1.2 pu).
- Simulation through the C guard: 1731 faults at the proved time minus 1 ms with the chosen limit, 0 slips; 3462 Tj runs on the datasheet network, 0 above 150 C (max 147.6 C).
- Unbalanced SLG, LL, LLG faults: positive and negative sequence (Bollen sag types), limiter |I1| + |I2| <= 1.2 pu (the form that bounds every phase peak), negative sequence given up to half of it, 2-omega ripple as a bounded disturbance. Proved time relative to the balanced proof of the same cell (min over the three voltages): SLG median 0.65; LL median 0.61; LLG median 0.59. Simulation: 11760 faults (real ripple and worst constant disturbance), 0 slips.
- Guard: `hf_guard_current_limit(scr_lo, scr_hi, p0, H, D, tj0, t_req)` and `hf_guard_admit_fault(p, t_req, fault_type)`; earlier calls unchanged. 5611 checks, 0 failed.

Tables, parameters with sources, and limits: `RESULT_PHYS.md`.

```
cd verify/phys && gcc -O2 -shared -o cellphys.dll cellphys.c && python thermal.py && python check_kernel.py
python headroom.py A && python headroom.py B && python unbalanced.py 0.5 && python unbalanced.py 0 && python combine_headroom.py && python export_phys.py
cd ../../guard && gcc -std=c99 -O2 -o test_guard test_guard.c steadfast_guard.c && ./test_guard && gcc -std=c99 -O2 -shared -o steadfast_guard.dll steadfast_guard.c
cd ../bench && python phys_soundness.py && python phys_tightness.py && cd ../verify/phys && python make_result_phys.py
```
<!-- /PHYS -->

## Fleet part 2: a local rule that removes the weak-tie failures (`verify/fleet2/`)

See `RESULT_FLEET2.md` for every table and the limits.

- Diagnosis: the 992 weak-tie failures are not a mismatch between inverters (no D/H, natural-frequency or damping-ratio spread separates failing from passing combos). The inverters nearest the substation run at 1.16 pu against the 1.2 pu current limit, stay current-limited for seconds after a deep sag, and with a constant power reference the current-limited mode has an unstable real mode (frozen-time eigenvalue +0.9 to +3.2 1/s). They slip against the grid 0.95 to 3.36 s after the fault starts (24 sampled failures).
- Coherent damping band D/H in [a_min, a_max]: does not work. The only band with zero failures on a training half keeps 9 of 2,916 combos and lets a held-out failure through.
- Current-limit active-power foldback, local to each inverter (P_ref = P0 max(0, 1 - kp (|z| - IMAX) / IMAX) while the current reference exceeds the limit, inactive in steady state): 0 fleet failures on both ties (weak 0 of 2,916, base 0 of 8,100) for kp = 0.25, 0.5 and 1, every fault at t_req and every sag at the guards' joint promise, every combo kept. Simulated fleet CCT is 8.7 to 14.6 times the promise on the weak tie (was 0.66 to 1.34). On a sampled 8-inverter feeder: weak tie 5 of 609 failures without foldback, 0 with it.
- Proof: a two-mode Lur'e certificate (limiter modes kept apart, foldback term added, interval-proved) passes the vertex test on limiter boxes that failed it in part 1, but no common quadratic certificate was found there. Proved boxes stay limiter-free and certified CCTs stay below 0.1 ms. Not a ride-through proof.
- C guard: `hf_guard_admit_fleet(p, t_req, cfg)` keeps the local decision and adds the fleet rule (foldback with kp in the screened range, otherwise a screened cell table). `test_guard`: 1,512 checks, 0 failed.

```
cd verify/fleet2 && python check_fastsim.py && python diagnose.py && python frozen_modes.py
python rules.py weak ip0.5 4 0 0 0 0 0.5 && python rules.py base ip0.5 4 0 0 0 0 0.5   # also kp 0.25 and 1
python band_rules.py && python cct_sample.py weak none && python cct_sample.py weak ip0.5 4 0 0 0 0 0.5
python certify_pw.py base 0.5 3 15 0.005,0.01,0.02 0.008,0.016 && python certify_pw.py weak 0.5 3 15 0.001,0.002,0.005 0.0005,0.001,0.002
python scale8.py weak 600 none && python scale8.py weak 600 ip0.5 4 0 0 0 0 0.5
python export_fleet_guard.py && python make_result_fleet2.py
```
All part-2 runs were local (at most 3 processes on a shared laptop).

<!-- EMT3 -->
## One guard, three GFM architectures, and an OEM-proxy baseline in EMT (`adapters/emt3/`)

The unchanged C guard runs in closed loop with three structurally different grid-forming controllers:
- (a) OpenIBR's VSM, linked unchanged;
- (b) a droop controller with cascaded voltage/current PI and a circular current limiter (Pogaku et al. 2007; Fan et al. 2022);
- (c) dVOC (Seo et al., APEC 2019) with a virtual-impedance limiter.

The plant is my averaged-switch LCL plant: 40 kHz, Thevenin grid, SCR 1.5 to 10, 12-bit ADC, sensor noise and a 100 us delay.

The fault set covers balanced sags (0 pu for 150 ms, then 0.05, 0.3 and 0.5 pu), SLG and LL faults, +-25 deg phase jumps,
+-5 Hz/s ramps and back-to-back dips. 9,913 EMT runs in total. Full tables and limits: `RESULT_EMT3.md`.

- **(a) OpenIBR VSM: the phasor proof was conservative.**
  - 0 of 144 fixed-setting points slipped at the proved time minus 1 ms.
  - The proved time is a median 0.38 of the EMT critical clearing time.
  - 0 of 340 guard-admitted closed-loop runs slipped.
- **(b) droop and (c) dVOC: the phasor proof was optimistic, mainly at rated power.**
  - Slips at the proved time minus 1 ms: 43 of 270 points (droop) and 63 of 270 (dVOC).
  - After a guard admission, balanced sags inside the proved duty slipped in 4 of 15 droop runs (oracle SCR).
    The sensitivity sweep gave 9 of 15 and 10 of 24. dVOC: 0.
  - Many admitted low-damping settings (D = 5) lost synchronism before any fault, when switched in during a dispatch
    ramp. The certificate does not cover ramps.
- **OEM-proxy baseline from public guidance did as well or better on ride-through for all three architectures.**
  - The baseline: fixed worst-case (H, D), fixed 1.2 pu limit, and curtailment to SCR/3 below SCR 3 (mechanism from NERC 2017).
  - FRT survival out of 136 events:

    | architecture | static | Steadfast (t_req 150 ms) | Steadfast (t_req 40 ms) |
    |---|---|---|---|
    | OpenIBR VSM | 131 | 131 | 131 |
    | droop | 69 | 69 | 44 |
    | dVOC | 89 | 83 | 48 |

  - Steadfast does beat the unguarded adaptive tuner on droop and dVOC.

```
sh adapters/emt3/build.sh && cd adapters/emt3 && python run_emt3.py static && python run_emt3.py sound
python run_emt3.py closed && python run_emt3.py closed_pcomm1 && python make_result.py
```
<!-- /EMT3 -->

<!-- EMT4 -->
## Per-architecture proofs: droop + PI and dVOC, and a dispatch-ramp rule (`verify/arch/`, `adapters/emt4/`)

In EMT3 the generic phasor tables were optimistic for two of the three architectures. The fix has two parts: a
reduced model per architecture (the swing equation with that architecture's own power-angle curve and limiter mode),
and a minimum-damping rule for dispatch ramps. One kernel serves every architecture; the tables are
`guard/steadfast_arch_autogen.h` and the API is `hf_guard_admit_arch`, `hf_guard_ramp_dmin`,
`hf_guard_admit_arch_ramp`, `hf_guard_derate_arch`. `test_guard_arch` 59,213 checks, 0 failed; `test_guard` unchanged
(16,456 checks). Full tables and limits: `RESULT_EMT4.md`.

- **(b) droop + cascaded PI**: the circular current-reference limiter has a mode where the current stays locked to the
  controller's frame and droop has no synchronising power. The reduced model carries that mode and the voltage mode.
- **(c) dVOC**: the threshold virtual-impedance limiter chatters. A chatter mode with a constant effective impedance
  per grid-voltage level, fitted from forced-slip probes, models the power-angle curve.
- **Soundness (fixed settings, balanced sags, proved time minus 1 ms)**: 0 of 380 proved droop points slipped (the
  generic tables slipped 43 of 270); 0 of 162 proved dVOC points slipped (generic: 63 of 270). The price is
  conservatism: the proved time is a median 0.19 (droop) and 0.08 (dVOC) of the EMT critical clearing time.
- **Closed loop at a 40 ms requirement**: droop, Steadfast rides through 87 of 136 runs against 69 for the static
  setting and 25 for the unguarded tuner; the guard admitted a setting in 85 runs and 42 of them slipped outside the
  certified duty (0 of 15 in-duty runs). dVOC: 52 of 136, static 89, tuner 21; 0 admitted-then-slipped.
- **Dispatch ramp**: a setpoint ramp at rate r acts as an extra setpoint of 2Hr/D for as long as it lasts (the EMT
  dispatch rate is 0.5 pu/s). The ramp screen gives a minimum D per (SCR, P0, H) cell; 81 droop cells and 262 dVOC
  cells have no passing D, so the guard derates or refuses there.
- **Limits.** The per-architecture tables prove no setting at rated power (best proved power cell 0.85 pu for droop,
  0.60 for dVOC at 40 ms), so the closed-loop runs use derated power. The ramp rule admitted 3 droop runs that
  slipped (SCR 10, H 0.5, D 5 or 7); cells with D at most 7 slipped in 83 of 150 droop and 62 of 150 dVOC ramp runs.
  A ring-down screen sets 521 droop cells to 0 where the swing mode grew in EMT. The models are reduced and partly
  fitted, the envelope pads are sampled Lipschitz bounds, the ring-down screen covers measured corners only, and
  rounding is not directed. The method carries over to other controllers, the numbers do not.

```
sh adapters/emt4/build.sh && cd adapters/emt4 && python probe.py all && python probe.py val && python ringdown.py
cd ../../verify/arch && python fit_reduced.py && python cells_arch.py droop 8 4 && python cells_arch.py dvoc 8 4
python ramp.py droop 4 && python ramp.py dvoc 4 && python export_arch.py
cd ../../adapters/emt4 && sh build.sh && python run_emt4.py sound && python run_emt4.py ramp
python run_emt4.py closed && python make_result.py
```
<!-- /EMT4 -->

<!-- VLOOP2 -->
## Fast voltage loops: two-timescale certificate (`verify/vloop2.py`)

- **Model**: the 3-state EMF-lag model tau_v E' = h(delta, Vg) - E, with h the quasi-steady EMF of a terminal-voltage
  regulator (Vref = 1 pu, closed form, clipped to [0.5, 1.25]). Composite (Kokotovic) function V_eps = W_h + c (E - h)^2
  with W_h the reduced model's energy; the slow-flow, boundary-layer and cross-term bounds are evaluated in interval
  arithmetic (`verify/iv.py`) over each H x D x SCR x P0 cell and sag, and one check at tau* covers every tau_v in
  (0, tau*].
- **Result**: the class tau_v in (0, 0.1 s], which contains the generalization study's 0.060 to 0.100 s loops, is proved
  at half the 2-state time in 675 of 5040 cell-sags (87 of 720 at P0 = 1.0, where the old fast-loop statement had 0).
  It needs D of 20 or more at P0 = 1.0: the bound that fails is the interconnection condition tau_v <= D / (a L) or the
  boundary-layer energy at clearing, both reported per cell. 0 slips in 1487 simulated faults inside proved classes.
- **Port contract**: four measurable conditions on an unknown voltage loop (rest point, EMF band during the sag,
  first-order contraction toward the manifold after clearing, tau_c <= tau*). The study's integrator meets them
  (measured tau_c about 0.073 s); an anti-windup lag meets them only when it is not held after clearing; a cascaded
  voltage / current PI with a circular limiter, as implemented here, does not (its EMF falls to the floor during the sag).
- **Side finding**: with a fast Vt regulator, the published 2-state time is not safe on stiff grids (4 losses of
  synchronism near SCR 37 in simulation).

Numbers, tables and what did not work: `RESULT_VLOOP2.md`.
<!-- /VLOOP2 -->

## OpenModelica and OpenIPSL testbench (`adapters/openmodelica/`, `RESULT_OMC.md`)

The guard on an open, industry-used modeling platform. Versions: OpenModelica 1.24.4 (official Docker image
`openmodelica/openmodelica:v1.24.4-minimal`), Modelica Standard Library 4.1.0 (the models ask for 4.0.0; omc uses 4.1.0,
which declares itself compatible), OpenIPSL v3.0.1, gcc 11.4. Build file: `adapters/openmodelica/docker/Dockerfile`.

- `SteadfastOMC.SMIB` is the model.py VSM (same limiter, same parameters) in Modelica. Against model.py the angle differs by
  at most 8.7e-05 rad over 4 s in 8 cases, including two that lose synchronism, and every ride-through verdict agrees.
- The C guard is compiled into the Modelica models as an external C function: `SteadfastOMC/Resources/Include/hf_modelica.h`
  includes `guard/steadfast_guard.c` itself. On 300 random queries it returns exactly what the same source returns through
  ctypes. In `SteadfastOMC.GuardedSMIB` the guard picks (H, D) and the proved time from the SCR interval at initialization.
- Soundness: 23058 sags at the proved time minus 1 ms (SCR 1.5 to 20, exact or +-20% interval, H and D on and off the table
  grid, P0 0.4 / 0.7 / 1.0, sags 0.05 / 0.3 / 0.5 and, outside any proof, 0.15 / 0.4): 0 slips.
- Closed loop: a tuner that tunes on the shallow sag only slips in 105 of 576 runs; none of those settings is admitted by
  the guard. Guarded settings: 0 slips in 444 runs; 44 of 192 sites get no proved setting (derate or another mode).
- Multi-machine: OpenIPSL's IEEE 9-bus system with generator 2 replaced by the GFM (an OpenIPSL-pin component) behind a tie
  reactance, equivalent SCR 1.2 to 4.9 on the GFM base from a transient-reactance Thevenin calculation (the 3 weakest
  cases get no proved setting, so nothing to test there). Faults at buses 3 to 9
  for the proved time minus 1 ms: 0 losses of synchronism in 1468 runs. At 4 times the proved time the GFM did lose
  synchronism in 53 of 196 runs, so the detector works. The proved times are far below this network's real critical times.

Limits: phasor (RMS) only. OpenIPSL is a phasor-domain library, so this says nothing about EMT behaviour. In the 9-bus system
the proof's assumptions do not hold exactly (machines swing, the fault changes the Thevenin impedance, E comes from the power
flow, bus faults are not the proved sag depths), so that part is an empirical test outside the proof. 4 near-bolted faults at
bus 5 stopped the nonlinear solver and are not counted. No thermal heat-port model was built.

Run (Git Bash, Docker Desktop running):
```
cd adapters/openmodelica
docker build -t steadfast-omc:1 docker
./dock.sh python3 compare_smib.py           # model.py check
./dock.sh python3 run_smib.py guardcheck    # Modelica guard vs ctypes guard
./dock.sh python3 run_smib.py sound         # about 19 min on 3 processes
./dock.sh python3 run_smib.py closed
./dock.sh python3 run_ieee9.py              # about 4 min
python make_result.py                       # writes RESULT_OMC.md
```

<!-- PIL -->
## Processor in the loop on an emulated Cortex-M (`adapters/pil/`)

Emulated, not hardware; a hardware test is planned. Written by `adapters/pil/make_result.py` from `adapters/pil/pil_result.json`; full tables in `RESULT_PIL.md`.

- **Guard: byte-identical to the x86-64 build in 8 of 8 target and optimisation pairs** (Cortex-M4F and Cortex-M7, -Os and -O2; the SIL build's guard calls and the repo guard's calls).
- **Estimator: byte-identical over whole runs in 0 of 4 pairs.** It calls sin, cos, exp and log, and newlib (Cortex-M) and the Windows C runtime (x86-64) round some of them differently in the last bit: on 20,000 seeded arguments, sin differs in 456, cos in 472, exp in 108, log in 4. The first differing sample is 5.20 s into a run; after that the SCR bounds and point estimate differ by at most a relative 5.0e-16, and the integer outputs (ready, vertex count, equation count) agree in 4 of 4 pairs. The guard calls in that input are the x86 run's, so the replay does not show whether the guard would decide differently on the emulated estimator's interval.
- SIL inputs: 5 OpenIBR SIL runs (`sil_host.exe` with `SIL_PILLOG`), 1,030,000 estimator samples and 4256126 guard calls, replayed through `sil_est_sm.c` and the guard build the SIL links (OpenIBR tables, `hf_guard_admit_snap`). Guard inputs: 2,176 calls rebuilt from the EMT3 closed-loop runs and 4,000 seeded random calls to every entry point of `guard/steadfast_guard.c`.
- Size (arm-none-eabi-size, object alone, -Os): repo guard 166,176 bytes of flash on the M4F (3,528 code, 162,648 tables), 166,160 on the M7, 0 bytes of RAM; set-membership estimator 11,060 / 6,816 bytes of flash, 0 bytes of static RAM (its state is the caller's struct).
- Instructions executed (QEMU instruction trace, not cycles), -Os: `sm_update` median 39,726 on the M4F (doubles in software) and 1,228 on the M7, at most 1,010,844 / 47,451; `hf_guard_admit_range` median 998, `hf_guard_derate` median 7,939 (at most 180,477) on the M4F.
- QEMU (xPack QEMU emulator version 9.2.4) is not cycle-accurate. No cycle count and no timing claim is made here.

```
sh adapters/openibr/sil/build.sh      # SIL host (with SIL_PILLOG) and the OpenIBR guard copy
sh adapters/pil/build.sh              # x86-64, Cortex-M4F and Cortex-M7 builds
python adapters/pil/gen_inputs.py     # records the SIL runs and writes the guard inputs
python adapters/pil/run_pil.py        # QEMU (xPack QEMU Arm, QEMU_ARM=path) -> adapters/pil/pil_result.json
python adapters/pil/make_result.py    # this file
```
<!-- /PIL -->
