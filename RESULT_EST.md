# Steadfast SIL: a set-membership grid impedance estimator with a derived error bound

A second estimator for the virtual HIL (`adapters/openibr/sil/`), behind `SIL_EST=sm`. The default build is unchanged: 20 of 20 runs of the committed `sil_estimator.json` and `sil_closed.json` reproduce field for field (timing fields excluded; `sil_sm_regress.json`). Every number below comes from a JSON file written by `run_sil_sm.py` from runs of `sil_host.exe`, or from the compilers; this file is written by `make_result_est.py`.

## What it computes

The estimator works on the same two signals on both sides of the network equation. In a synchronous frame that turns at a frequency w_f, held fixed within each window, an R-L Thevenin network satisfies at every instant

    V(t) = E(t) + R I(t) + (X / w_n) (j w_f I(t) + dI/dt),    X = w_n L, w_n = 2 pi 60

with V the PCC voltage and I the injected current. The inverter's own dynamics (its power swings, the delay-driven oscillation) appear on both sides of this equation and not in its error term. Each window (Nuttall, continuous first derivative, T = 2 s, four windows staggered by T/4) demodulates V and I at each dither tone (4 and 7 Hz, both signs of the frequency in dq), and dI/dt is moved onto the window by summation by parts. Per tone and sign this gives one complex equation `Y = R A + X B + w`.

The error w is bounded by eps, term by term:

| term | model | bound used |
|---|---|---|
| sensor noise | iid Gaussian per phase sample, sigma = 0.005 pu on V and I (the SIL's sensor model, taken as a known spec) | the demodulated noise is circular complex Gaussian with a variance computed from the window; radius k sigma with k = sqrt(2 ln(1/p_g)) = 6.454, which the noise exceeds with probability exactly p_g = 0.9 x 10^-9 |
| quantization | 12-bit, error in [-lsb/2, lsb/2] per sample; with Gaussian noise of sigma >> lsb its conditional mean is at most beta (Fourier series of the sawtooth: beta_V = 2.3e-77, beta_I = 5.8e-148 pu) | Azuma-Hoeffding on the martingale part, p_q = 10^-10 (k_q = 3.494), plus beta times the L1 norm of the weights |
| grid EMF | constant magnitude, at most E_max = 1.2 pu, turning at a constant frequency of at most 0.5 Hz in the frame during a window (assumption A2) | E_max L(T, f): L bounded on a 10 uHz grid with a second-derivative remainder (`sm_leak.py`): L = 2.16e-05 at 4 Hz, 7.12e-06 at 7 Hz |
| unmodelled network dynamics | the harness network is not exactly R-L (30 pu shunt with its 400 us solver filter, forward Euler at 80 kHz) | delta_Z |Z| |A| with delta_Z = 0.02, an assumption (A4) checked below |
| transport delay | 2 samples on V and I | none needed: V and I are delayed together, so the equation holds on the delayed pair |
| ADC clipping | a clipped sample has no error bound | any window that contains one is dropped (counted) |
| EMF step inside the voltage band | breaks A2 | detector, not a bound: |V| more than 0.04 pu from its 0.5 s average drops the windows in progress |

|R| and |X| inside eps are taken as the maxima over the current enclosure. The enclosure of (R, X) is a convex polygon (at most 24 vertices): the prior box R in [-0.1, 1], X in [0, 2] pu, cut by 8 strip pairs per equation. Each strip contains the disk |w| <= eps, so every cut is an outer bound. Output: [SCR_lo, SCR_hi] = [1 / max |Z|, 1 / min |Z|] over the polygon; the guard gets that interval exactly as it got the RLS interval.

Guarantee as stated: if A1 (noise model), A2 (EMF), A3 (no clipping in a used window, checked online), A4 (delta_Z) and A5 (Z constant, inside the prior box) hold, the true (R, X) is in the polygon except with probability at most n_eq x p_eq, p_eq = 1e-09 per equation (union bound, no independence needed). Each window starts at a stopping time and its weights are fixed by then, so the Gaussian and Azuma-Hoeffding statements hold for every window actually formed, including the closed loop where the noise feeds back through OpenIBR's controller.

## Check of the model-error assumption (noise off, 24-bit ADC)

Residual of every equation at the exact Thevenin impedance of the harness network (complex, at 60 Hz), divided by |Z| |A|. This is an empirical bound on delta_Z for this plant (it also contains the EMF leakage and 24-bit rounding, both far smaller).

| SCR | delay samples | equations | max residual / (|Z| |A|) |
|---|---|---|---|
| 1.5 | 0 | 44 | 0.0085 |
| 1.5 | 2 | 44 | 0.0086 |
| 2 | 0 | 44 | 0.0080 |
| 2 | 2 | 44 | 0.0072 |
| 3 | 0 | 44 | 0.0061 |
| 3 | 2 | 44 | 0.0056 |
| 5 | 0 | 44 | 0.0046 |
| 5 | 2 | 44 | 0.0042 |
| 10 | 0 | 44 | 0.0035 |
| 10 | 2 | 44 | 0.0034 |

Worst case 0.0086 against the assumed 0.02: a margin of 2.3x on this plant. This is a check on one harness, not a proof about other networks.

## The default V ADC range clips

With the 2-sample delay seen by OpenIBR's controller, the PCC voltage carries a fast oscillation before any fault. Peak phase voltage between the estimator start (2.6 s) and the fault, default sensors (`sil_sm_accuracy_fs15.json`):

| SCR | peak |V| pu (5 seeds) | clipped samples, whole run (min to max) | runs with an interval at the commit |
|---|---|---|---|---|
| 1.5 | 2.81 to 3.04 | 37607 to 38981 | 0 of 5 |
| 2 | 2.74 to 2.82 | 36735 to 36827 | 0 of 5 |
| 2.5 | 2.42 to 2.50 | 34750 to 34900 | 0 of 5 |
| 3 | 2.35 to 2.41 | 31693 to 31865 | 0 of 5 |
| 4 | 2.28 to 2.29 | 24062 to 24272 | 0 of 5 |
| 5 | 2.09 to 2.11 | 19331 to 19417 | 0 of 5 |
| 7 | 1.90 to 1.95 | 9391 to 9452 | 0 of 5 |
| 10 | 1.38 to 1.39 | 1 to 1 | 5 of 5 |

The default ADC full scale is 1.5 pu peak. The RLS estimator used the clipped samples as if they were valid; the set-membership estimator cannot bound a clipped sample, so it drops the window and gives no interval, and the guard then reports no certified setting. The main runs below therefore use a 3.5 pu V full scale (`SIL_FSV=3.5`, lsb 1.7 mV/V instead of 0.73), which nothing clips; the RLS estimator was rerun at 3.5 pu too so the comparison is like for like. Changing the range also changes what OpenIBR's controller sees, so the plant runs are not identical to the committed ones.

### The RLS bias was the clipping

Mean error of the point estimate at the commit time, 5 seeds, no fault (the RLS point estimate; the SM polygon centre):

| SCR | RLS, V FS 1.5 pu (committed) | RLS, V FS 3.5 pu | SM centre, V FS 3.5 pu |
|---|---|---|---|
| 1.5 | -11.8% | -0.6% | +0.4% |
| 2 | -18.1% | -1.2% | +0.5% |
| 2.5 | -16.5% | -0.7% | -0.6% |
| 3 | -20.2% | -0.4% | -0.0% |
| 4 | -18.4% | +0.4% | +0.0% |
| 5 | -12.6% | +0.9% | +0.1% |
| 7 | -4.8% | +2.1% | -0.9% |
| 10 | +0.3% | +0.3% | -0.8% |

With the V channel not clipping, the RLS point estimate is within 2.1% at every SCR, against 12 to 20% low at SCR 1.5 to 5 with the default range. So the bias RESULT_SIL.md could not explain is, in these runs, the clipped voltage samples. Clipping is a nonlinearity on V alone; I did not trace how it maps into the RLS fit. A bias correction inside the RLS would be correcting a sensor artefact, so the V range (or rejecting clipped samples) is the first thing to fix. The RLS interval at 3.5 pu held the true value in 1920000 of 1920000 steps, but its bound is still the empirical 1.5 times the largest residual.

## Dither amplitude

No fault, seeds 1 and 2, value at the commit time (5.5 s), two tones at 4 and 7 Hz on Q_request, each of the amplitude shown (`sil_sm_dither.json`). Ratio = SCR_hi / SCR_lo.

| dither pu per tone | SCR 1.5 [lo, hi] | SCR 3 [lo, hi] | SCR 5 [lo, hi] | SCR 10 [lo, hi] | worst ratio | coverage | lo at or above the true SCR's guard row |
|---|---|---|---|---|---|---|---|
| 0.005 | 0.65 to unbounded | 1.61 to 12.90 | 2.45 to 49.75 | 4.18 to unbounded | unbounded | 100% | no |
| 0.01 | 1.06 to 2.38 | 2.13 to 4.72 | 3.37 to 8.97 | 5.98 to 26.72 | 4.18 | 100% | yes |
| 0.015 | 1.19 to 1.97 | 2.38 to 3.96 | 3.77 to 7.16 | 6.87 to 17.35 | 2.37 | 100% | yes |
| 0.02 | 1.26 to 1.80 | 2.50 to 3.67 | 4.01 to 6.50 | 7.36 to 14.66 | 1.89 | 100% | yes |
| 0.03 | 1.32 to 1.70 | 2.63 to 3.44 | 4.27 to 5.93 | 8.00 to 12.75 | 1.53 | 100% | yes |

My first tightness rule (ratio at most 1.5 at every SCR) was met by none of the amplitudes tried; 0.03 pu came closest. The rule used instead asks what the guard needs: SCR_lo at or above the guard row the true SCR snaps to (rows 2, 3, 5), so the interval never pushes the guard to a weaker row than the exact SCR would. Smallest amplitude meeting it: 0.01 pu per tone (two tones, 0.02 pu peak together, against the old single 0.1 pu tone). Main runs use 0.02 pu per tone, the smallest with ratio at most 2 at every SCR; the closed loop was also run at 0.01.

## Accuracy and coverage (no fault, 5 seeds, 0.02 pu per tone, V full scale 3.5 pu)

Coverage counts supervisory steps (50 us) from the first completed window to the fault time 6.0 s; `R, X in polygon` is the stronger check that the exact complex impedance is inside the enclosure. RLS columns: the old estimator at the same V full scale (`sil_rls_accuracy_fs35.json`) and as committed at 1.5 pu (`sil_estimator.json`).

| SCR | SCR exact | SM [lo, hi] at commit (worst over seeds) | SM width hi/lo (mean) | SM centre (min to max) | SM coverage of SCR | SM R, X in polygon | max residual / eps | RLS 3.5 pu [lo, hi] | RLS 1.5 pu [lo, hi] |
|---|---|---|---|---|---|---|---|---|---|
| 1.5 | 1.496 | 1.26 to 1.81 | 1.41 | 1.49 to 1.52 | 100.0% of 130010 | 100.0% | 0.309 | 1.30 to 1.74 | 0.78 to 4.41 |
| 2 | 1.995 | 1.68 to 2.42 | 1.39 | 1.98 to 2.02 | 100.0% of 130010 | 100.0% | 0.326 | 1.16 to 6.15 | 1.02 to 4.04 |
| 2.5 | 2.494 | 2.11 to 3.03 | 1.40 | 2.44 to 2.52 | 100.0% of 130010 | 100.0% | 0.330 | 2.10 to 3.02 | 1.24 to 6.88 |
| 3 | 2.992 | 2.50 to 3.67 | 1.42 | 2.90 to 3.08 | 100.0% of 130010 | 100.0% | 0.345 | 1.85 to 7.68 | 1.47 to 5.88 |
| 4 | 3.985 | 3.25 to 5.09 | 1.49 | 3.95 to 4.06 | 100.0% of 130010 | 100.0% | 0.357 | 1.70 to unbounded | 1.54 to unbounded |
| 5 | 4.974 | 4.01 to 6.50 | 1.53 | 4.83 to 5.12 | 100.0% of 130010 | 100.0% | 0.353 | 2.51 to unbounded | 2.07 to unbounded |
| 7 | 6.932 | 5.37 to 9.66 | 1.67 | 6.68 to 7.19 | 100.0% of 130010 | 100.0% | 0.356 | 2.60 to unbounded | 2.99 to unbounded |
| 10 | 9.807 | 7.34 to 14.66 | 1.84 | 9.27 to 10.32 | 100.0% of 130010 | 100.0% | 0.378 | 8.20 to 12.34 | 8.16 to 12.44 |

Coverage of the true SCR: 1040080 of 1040080 steps over 40 runs (0 misses); equations whose disk missed the exact impedance: 0; polygon resets (empty intersection): 0. The largest residual was 0.378 of eps, so the bound was never close to binding. The centre is the vertex mean of the polygon, reported for reference only; the guard uses the interval.

## Closed loop, 300 EMT runs per configuration

Same sweep as RESULT_SIL.md (SCR 1.5, 2, 3, 5, 10 x sag 0, 0.3, 0.5 pu x 5 durations to 0.6 s x 4 policies, t_req 0.3 s, seed 1). Admission = guarded runs where the guard found a certified setting (the rest keep the OpenIBR default and flag `no certified setting`). The oracle policy feeds the guard the exact SCR, so its admission is the most any estimator can reach with these tables: nominal SCR 1.5 and 2 sit below the table's first row (exact SCR 1.496 and 1.995 < 2).

| configuration | estimator coverage of true SCR, steps before the fault | guarded: certified setting found | oracle: found | guarded: tuner proposal rejected | rides through (all 300) | slips | PWM trips | guard admitted then slipped | guard admitted then did not ride through |
|---|---|---|---|---|---|---|---|---|---|
| SM, 0.02 pu x 2 tones, V FS 3.5 pu (main) | 100.0% of 7800600 | 45 of 75 | 45 of 75 | 60 of 75 | 300 | 0 | 0 | 0 | 0 |
| SM, 0.01 pu x 2 tones, V FS 3.5 pu | 100.0% of 7800600 | 45 of 75 | 45 of 75 | 60 of 75 | 300 | 0 | 0 | 0 | 0 |
| SM, 0.02 pu x 2 tones, V FS 1.5 pu (default ADC) | 100.0% of 1560120 | 15 of 75 | 45 of 75 | 60 of 75 | 300 | 0 | 0 | 0 | 0 |
| RLS, 0.1 pu at 3 Hz, V FS 3.5 pu | 100.0% of 14400000 (RLS window 3.6 to 6 s) | 30 of 75 | 45 of 75 | 60 of 75 | 300 | 0 | 0 | 0 | 0 |
| RLS, 0.1 pu at 3 Hz, V FS 1.5 pu (committed) | 100.0% of 14400000 (RLS window 3.6 to 6 s) | 30 of 75 | 45 of 75 | 60 of 75 | 300 | 0 | 0 | 0 | 0 |

Per policy, main configuration:

| policy | runs | ride through | slip | PWM trip | not settled (no slip) | no certified setting | settings used |
|---|---|---|---|---|---|---|---|
| fixed | 75 | 75 | 0 | 0 | 0 | 0 | (2.5, 2) |
| tuner | 75 | 75 | 0 | 0 | 0 | 0 | (1, 1) |
| guarded | 75 | 75 | 0 | 0 | 0 | 30 | (1, 1), (1, 2), (1, 4), (2.5, 2) |
| guarded_oracle | 75 | 75 | 0 | 0 | 0 | 30 | (1, 1), (1, 2), (1, 4), (2.5, 2) |

Per SCR, guarded policy, the interval the guard got at the commit and its pick (main configuration vs the RLS at 3.5 pu):

| SCR | SM [lo, hi] at commit (min lo, max hi over 15 runs) | SM guarded pick | oracle pick | RLS 3.5 pu [lo, hi] | RLS guarded pick |
|---|---|---|---|---|---|
| 1.5 | 1.31 to 1.80 | no certified setting | no certified setting | 1.30 to 1.74 | no certified setting |
| 2 | 1.77 to 2.38 | no certified setting | no certified setting | 1.46 to 3.04 | no certified setting |
| 3 | 2.64 to 3.67 | (1, 4) | (1, 4) | 1.97 to 6.23 | no certified setting |
| 5 | 4.26 to 6.50 | (1, 2) | (1, 2) | 3.24 to 11.14 | (1, 2) |
| 10 | 7.80 to 14.66 | (1, 1) | (1, 1) | 8.34 to 12.09 | (1, 1) |

Equations used over the 300 main runs: 6952; union bound on any miss in the whole sweep 7.0e-06. Equations whose disk missed the exact impedance: 0 (0 before the fault); largest residual 0.357 of eps; polygon resets: 0. After the fault (not used by the guard, which commits at 5.5 s) the interval held the true SCR in 25980000 of 25980000 steps and the polygon held (R, X) in 25980000. The |V| step detector fired at the fault in 300 of 300 runs; it never fired in the 40 no-fault accuracy runs, and every closed-loop run had 2 completed windows by the commit. Clipping dropped windows in 220 runs, all after the fault (the largest pre-fault peak was 2.79 pu against the 3.5 pu range).

Why the step detector is there: in a first version without it (`sil_sm_closed_v0_nostep.json`), the sag cases SCR 1.5, 0.5 pu for 0.1 s kept the filtered PCC voltage inside the 0.9 to 1.1 pu band, so the windows spanning the sag were used. That breaks A2 (the EMF changed inside a window): in 4 runs, 12 equations each landed outside eps (up to 34.9 times eps), and the polygon went empty and was reset 36 to 39 times, all after the commit, so no guard decision used them. The detector and dropping the windows in progress on an empty polygon removed it; all other tables use the final code.

## Footprint and timing

State: `sizeof(sil_est_sm)` = 1688 bytes on x86-64 and 1688 bytes on Cortex-M7 (arm-none-eabi-gcc), against 427,344 bytes for the RLS estimator. Diagnostics (`sm_diag`, optional, used only to check against the true impedance) are 104 bytes more. No heap, no recursion. Stack per function (gcc -fstack-usage): cortex-m7 -Os: clip 440, sm_update 296, sm_init 160, qbias 56, abort_epoch 16, zero_window 0; x86-64 -O2: clip 528, sm_update 480, sm_init 304, qbias.part.0 144, zero_window 8. The other functions are inlined; the deepest chain is sm_update calling clip: 736 bytes (cortex-m7 -Os), 1008 bytes (x86-64 -O2).

| object | compiler, flags | code bytes | read-only data bytes | RAM (.data + .bss) bytes |
|---|---|---|---|---|
| SM estimator | x86-64 gcc 15.2, -O2 | 9104 | 1632 | 0 |
| SM estimator | x86-64 gcc 15.2, -Os | 8256 | 1568 | 0 |
| guard (current source, OpenIBR tables) | x86-64 gcc 15.2, -O2 | 3264 | 18944 | 0 |
| guard (current source, OpenIBR tables) | x86-64 gcc 15.2, -Os | 2064 | 18944 | 0 |
| SM estimator | arm-none-eabi-gcc 13.3.0, `-Os -mcpu=cortex-m7 -mfpu=fpv5-d16 -mfloat-abi=hard -mthumb` | 5650 | 1176 | 0 |
| SM estimator | arm-none-eabi-gcc 13.3.0, `-O2 -mcpu=cortex-m7 -mfpu=fpv5-d16 -mfloat-abi=hard -mthumb` | 6060 | 1176 | 0 |
| guard | arm-none-eabi-gcc 13.3.0, `-Os -mcpu=cortex-m7 -mfpu=fpv5-d16 -mfloat-abi=hard -mthumb` | 1680 | 18816 | 0 |
| guard | arm-none-eabi-gcc 13.3.0, `-O2 -mcpu=cortex-m7 -mfpu=fpv5-d16 -mfloat-abi=hard -mthumb` | 2120 | 18804 | 0 |
| SM estimator | arm-none-eabi-gcc 13.3.0, `-Os -mcpu=cortex-m4 -mfpu=fpv4-sp-d16 -mfloat-abi=hard -mthumb` | 9878 | 1176 | 0 |
| SM estimator | arm-none-eabi-gcc 13.3.0, `-O2 -mcpu=cortex-m4 -mfpu=fpv4-sp-d16 -mfloat-abi=hard -mthumb` | 10692 | 1176 | 0 |
| guard | arm-none-eabi-gcc 13.3.0, `-Os -mcpu=cortex-m4 -mfpu=fpv4-sp-d16 -mfloat-abi=hard -mthumb` | 1694 | 18816 | 0 |
| guard | arm-none-eabi-gcc 13.3.0, `-O2 -mcpu=cortex-m4 -mfpu=fpv4-sp-d16 -mfloat-abi=hard -mthumb` | 2112 | 18804 | 0 |

Read-only data of the estimator is mostly the leakage table (48 entries of 3 doubles); a build for one window and one tone pair needs 2 of them. The guard's read-only data is its tables (the current guard source with the 3-D cell tables, 18.9 KB; RESULT_SIL.md's 256 bytes were measured on an older guard source). On Cortex-M4F the estimator's doubles go through the soft-float library (`__aeabi_d*` calls listed in `sil_sm_footprint.json`), which is not counted above; the M7 build with fpv5-d16 uses the hardware double unit. Per-sample code calls no trig function: cos/sin/log/exp appear only in `sm_init`, at a new frame epoch and at a window close (8 strip directions).

No cycle-accurate Cortex-M simulator was available here, so no Cortex-M cycle counts or timings are reported.

Per-update time on x86 (laptop, Windows, high priority, pinned; TSC ticks at the invariant TSC rate, including one rdtsc pair). `bench_sm.c` feeds 20 s of synthetic SCR 3 signals at 20 kHz (`sil_sm_bench.json`):

| build | rep | normal update p50 / p99 / p99.9 / max ticks | window-close update min / median / max ticks (n) | rdtsc pair ticks | TSC GHz | interval holds truth |
|---|---|---|---|---|---|---|
| -O2 | 0 | 448 / 458 / 464 / 110990 | 17374 / 19222 / 25400 (33) | 58 | 2.00 | yes (2.701 to 3.304 vs 2.992) |
| -O2 | 1 | 448 / 458 / 464 / 2684966 | 17756 / 19566 / 26268 (33) | 58 | 2.00 | yes (2.701 to 3.304 vs 2.992) |
| -O2 | 2 | 448 / 458 / 464 / 95572 | 17706 / 19448 / 26686 (33) | 58 | 2.00 | yes (2.701 to 3.304 vs 2.992) |
| -Os | 0 | 616 / 704 / 730 / 1391520 | 17962 / 19672 / 26904 (33) | 58 | 2.00 | yes (2.701 to 3.304 vs 2.992) |
| -Os | 1 | 616 / 708 / 728 / 23710 | 18042 / 19782 / 26734 (33) | 58 | 2.00 | yes (2.701 to 3.304 vs 2.992) |
| -Os | 2 | 616 / 708 / 732 / 21768 | 17944 / 19850 / 26172 (33) | 58 | 2.00 | yes (2.701 to 3.304 vs 2.992) |

Inside the SIL loop (`sil_sm_timing.json`, guarded policy, 0 pu sag for 0.3 s, 9 serial runs at high priority), per call of `sm_update` including the rdtsc pair: p50 340 to 504 ticks, p99 458 to 724, max 86508 to 175090 (rdtsc pair p50 62 to 86 ticks; TSC 2.00 GHz). The in-loop histogram tops out at 4096 ticks, so window closes only show in the max.

The max column includes operating-system preemption (Windows is not a real-time OS). A window close happens once every T/4 = 0.5 s and costs up to the window-close max; it could be spread over several supervisory steps if a budget needed it.

## Limits

- The guarantee is conditional. A1 takes the sensor noise as iid Gaussian with a known sigma; a real sensor needs that spec, and heavier tails would need a larger k or a hard noise cap. A2 needs the grid EMF to hold its magnitude and frequency within each 2 s window; a grid frequency ramp, or an EMF change smaller than the 0.04 pu step detector, breaks it without being detected. A4 (delta_Z = 0.02) was checked on this one harness network only. A5 assumes Z constant during an epoch; an empty polygon (none in the final runs) resets to the prior box.
- The probability is per equation, combined by a union bound; it is not a statement about the plant or the guard.
- The default 1.5 pu V ADC range clips on this SIL's pre-fault oscillation at SCR 1.5, 2, 2.5, 3, 4, 5, 7, and then this estimator gives no interval (safe, but no certified setting). The main results need a 3.5 pu V range. The oscillation itself comes from the 2-sample delay in OpenIBR's controller input; I did not analyse it.
- The intervals are widest at SCR 10 (mean hi/lo 1.84 at 0.02 pu per tone): the dither current is small there relative to the noise radius, and the RLS interval at SCR 10 is narrower (but empirical). Against the RLS at the same 3.5 pu range the set-membership interval is about as wide at SCR 1.5 and 2.5 and narrower at 2, 3, 4, 5 and 7, where the RLS upper end is unbounded at 4 to 7.
- Rounding is not directed (as elsewhere in the repo); eps carries a 1e-9 relative and 1e-12 absolute margin. The leakage table was computed in double precision with a 1e-9 margin.
- One plant, one seed in the closed loop, x86 timing only, no Cortex-M cycle counts.

## Reproduce

```
sh adapters/openibr/sil/build.sh          # needs ~/OpenIBR on branch harness/scripted-fault-sweeps
cd adapters/openibr/sil
python sm_leak.py                          # leakage table (sil_sm_leak_autogen.h), then rebuild
python run_sil_sm.py regress
python run_sil_sm.py dither
python run_sil_sm.py modelcheck
python run_sil_sm.py accuracy
python run_sil_sm.py accuracy15
python run_sil_sm.py rls35acc
python run_sil_sm.py closed
python run_sil_sm.py closed01
python run_sil_sm.py closed15
python run_sil_sm.py rls35closed
python run_sil_sm.py footprint
python run_sil_sm.py bench
python make_result_est.py
```

