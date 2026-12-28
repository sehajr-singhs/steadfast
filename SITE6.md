# SITE6: what changed

Branch `site6`. Not pushed. Every number below is read from a result file at build time; this file lists them.

## Figures
- One script, `site2/make_figures.py`, writes every figure from result JSON: PNG to `site2/figs/` (site), PDF to
  `site/whitepaper/figs/` (whitepaper and the four papers), and the published f1 to f7 PNG to `site/figs/` (older site).
  `site/make_figs.py` now just runs it.
- Style of the certified-interconnection site: grayscale only (#111111, #8a8a8a, #cfcfcf), TeX Gyre Heros (copied to
  `site2/assets/`), no top or right spines, 1 px #d6d6d6 border on each image in the page, a caption under each.
  The .otf fonts are converted to TrueType at build time (gitignored `site2/figs/.font/`) so the PDFs embed TrueType,
  not Type 3.
- New: `hero.gif` (OpenIBR firmware through a deep sag, tuner vs guard, animated), `fig_decay_sil`, `fig_decay_emt3`,
  `fig_soundness`, `fig_emt3`, `fig_fleet2`, `fig_vloop2`, `fig_omc`, `fig_pil`, `fig_stack` (replaces the ASCII and
  TikZ architecture diagrams). f1 to f7 redrawn without color.

## Disturbance traces
- `adapters/traces/run_traces.py` reruns five recorded runs (two from `adapters/openibr/sil/sil_closed.json`, three from
  `adapters/emt3/emt3_closed_droop.json`) with the hosts' own 1 kHz trace and saves them as JSON. Each rerun's summary
  (slip, ride-through, max swing) matches the recorded one exactly (`adapters/traces/index.json`).
- `adapters/emt3/build.sh`: the OpenIBR host is now compiled with `-DHF_GUARD_CORE_ONLY` (it failed to build after the
  physics and fleet extensions were added to the guard).

## Processor in the loop
- `adapters/pil/`: the guard and the set-membership estimator cross-compiled with arm-none-eabi-gcc for an emulated
  Cortex-M4F (QEMU mps2-an386) and Cortex-M7 (mps2-an500), replaying inputs recorded from the SIL (`SIL_PILLOG`, new in
  `adapters/openibr/sil/sil_host.c`, off by default) and from the EMT3 runs plus a seeded sweep. `RESULT_PIL.md`, a
  README section and a README limit. Emulated, not hardware; QEMU gives instruction counts, not cycles.
- Finding: the guard is byte-identical to x86 in every pair; the estimator is not, because newlib and the Windows C
  runtime round sin and cos differently in the last bit (checked directly, `libm_check.c`).

## Sites
- site2 framed as the full supervisory control stack; new pages `voltage-loop.html`, `openmodelica.html`, `emt.html`,
  `pil.html`; index has an IMPACT section (decay traces, benchmark, EMT3 against the static baseline, OpenModelica,
  fleet rule) and a HARDWARE section (emulated Cortex-M, hardware planned).
- Upstream contributions: only the HeronPower/OpenIBR items; power-grid-model items and the PGM sentence removed (both
  sites and both `upstream.json`).
- ASCII diagrams and the box rows removed; the stack is a grayscale figure. The raw EMT3 header and the doubled vloop2
  "Scripts:" paragraph are gone: pages render one named section of a result file (`{{S:FILE:Heading}}`) with a link to
  the full file.
- Kept: the Limits section (README), negative results (EMT3 static baseline matched or beat Steadfast; vloop2 stiff-grid
  finding; thermal gain about 4%; droop admitted-then-slipped trace), the affiliation line, the site2 design.
- steadfast main merged in (OpenModelica testbench); its numbers come from `adapters/openmodelica/*.json`.

## Papers
- Whitepaper and the four notes in grayscale (accent color set to #111111, figures grayscale), TikZ diagram replaced by
  `fig_stack.pdf`. Whitepaper adds the set-membership estimator, fast voltage loops, thermal and unbalanced faults, the
  fleet rule, OpenModelica, EMT3 and PIL, each with the Limits section of its result file. Numbers are still
  `make_numbers.py` macros.

## Source of every number on site2 (from `site2/numbers_used.json`)

| key | value | source |
|---|---|---|
| `benchFixedFails` | 1 | `bench/benchmark.json` |
| `benchFixedMeanH` | 4.00 | `bench/benchmark.json` |
| `benchGuardFails` | 0 | `bench/benchmark.json` |
| `benchGuardMeanH` | 1.88 | `bench/benchmark.json` |
| `benchGuardNoneScr` | 1.5 | `bench/benchmark.json` |
| `benchListFails` | 2 | `bench/benchmark.json` |
| `benchSites` | 5 | `bench/benchmark.json` |
| `benchTreqMs` | 40 | `bench/benchmark.json` |
| `cellsBoxes` | 486,720 | `verify/cells3d.json` |
| `cellsCapMs` | 250 | `verify/cells3d.json` |
| `cellsDtMs` | 0.2 | `verify/cells3d.json` |
| `cellsInflation` | 1e-6 | `verify/cells3d.json` |
| `cvNotRide` | 36 | `adapters/openibr/sil/sil_summary.json` |
| `cvRideFail` | 0 | `adapters/openibr/sil/sil_summary.json` |
| `cvRideRide` | 144 | `adapters/openibr/sil/sil_summary.json` |
| `eDrpHfLong` | 69 | `adapters/emt3/emt3_summary.json` |
| `eDrpHfShort` | 44 | `adapters/emt3/emt3_summary.json` |
| `eDrpSndN` | 270 | `adapters/emt3/emt3_summary.json` |
| `eDrpSndSlip` | 43 | `adapters/emt3/emt3_summary.json` |
| `eDrpStatic` | 69 | `adapters/emt3/emt3_summary.json` |
| `eDrpTunLong` | 34 | `adapters/emt3/emt3_summary.json` |
| `eDrpTunShort` | 25 | `adapters/emt3/emt3_summary.json` |
| `eDvcHfLong` | 83 | `adapters/emt3/emt3_summary.json` |
| `eDvcHfShort` | 48 | `adapters/emt3/emt3_summary.json` |
| `eDvcSndN` | 270 | `adapters/emt3/emt3_summary.json` |
| `eDvcSndSlip` | 63 | `adapters/emt3/emt3_summary.json` |
| `eDvcStatic` | 89 | `adapters/emt3/emt3_summary.json` |
| `eDvcTunLong` | 62 | `adapters/emt3/emt3_summary.json` |
| `eDvcTunShort` | 21 | `adapters/emt3/emt3_summary.json` |
| `eFourDropAdm` | 85 | `adapters/emt4/emt4_summary.json` |
| `eFourDropAdmSlip` | 42 | `adapters/emt4/emt4_summary.json` |
| `eFourDropHfShort` | 87 | `adapters/emt4/emt4_summary.json` |
| `eFourDropInDuty` | 15 | `adapters/emt4/emt4_summary.json` |
| `eFourDropInDutySlip` | 0 | `adapters/emt4/emt4_summary.json` |
| `eFourDropMasked` | 521 | `adapters/emt4/emt4_summary.json` |
| `eFourDropRampAdm` | 284 | `adapters/emt4/emt4_summary.json` |
| `eFourDropRampLowN` | 150 | `adapters/emt4/emt4_summary.json` |
| `eFourDropRampLowSlip` | 83 | `adapters/emt4/emt4_summary.json` |
| `eFourDropRampNoD` | 81 | `adapters/emt4/emt4_summary.json` |
| `eFourDropRampSlip` | 3 | `adapters/emt4/emt4_summary.json` |
| `eFourDropRatio` | 0.19 | `adapters/emt4/emt4_summary.json` |
| `eFourDropRuns` | 136 | `adapters/emt4/emt4_summary.json` |
| `eFourDropSndN` | 380 | `adapters/emt4/emt4_summary.json` |
| `eFourDropSndSlip` | 0 | `adapters/emt4/emt4_summary.json` |
| `eFourDropStatic` | 69 | `adapters/emt4/emt4_summary.json` |
| `eFourDropTunShort` | 25 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcHfShort` | 52 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcRampAdm` | 194 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcRampLowN` | 150 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcRampLowSlip` | 62 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcRampNoD` | 262 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcRampSlip` | 0 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcRatio` | 0.08 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcSndN` | 162 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcSndSlip` | 0 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcStatic` | 89 | `adapters/emt4/emt4_summary.json` |
| `eFourDvcTunShort` | 21 | `adapters/emt4/emt4_summary.json` |
| `eFourLowD` | rule) | `adapters/emt4/emt4_summary.json` |
| `eOibAdm` | 340 | `adapters/emt3/emt3_summary.json` |
| `eOibAdmSlip` | 0 | `adapters/emt3/emt3_summary.json` |
| `eOibHfLong` | 131 | `adapters/emt3/emt3_summary.json` |
| `eOibHfShort` | 131 | `adapters/emt3/emt3_summary.json` |
| `eOibSndN` | 108 | `adapters/emt3/emt3_summary.json` |
| `eOibSndRatio` | 0.38 | `adapters/emt3/emt3_summary.json` |
| `eOibSndSlip` | 0 | `adapters/emt3/emt3_summary.json` |
| `eOibStatic` | 131 | `adapters/emt3/emt3_summary.json` |
| `eOibTunLong` | 135 | `adapters/emt3/emt3_summary.json` |
| `eOibTunShort` | 135 | `adapters/emt3/emt3_summary.json` |
| `eRuns` | 136 | `adapters/emt3/emt3_summary.json` |
| `eTreqLong` | 150 | `adapters/emt3/emt3_closed_droop.json` |
| `eTreqShort` | 40 | `adapters/emt3/emt3_closed_droop.json` |
| `envPoints` | 300 | `verify/envelope.json` |
| `envSags` | 0.05, 0.3, 0.5 | `verify/envelope.json` |
| `envScrLo` | 1.5 | `verify/envelope.json` |
| `envTightMedian` | 0.82 | `verify/envelope.json` |
| `envViolations` | 0 | `verify/envelope.json` |
| `estStateBytes` | 427,344 | `adapters/openibr/sil/sil_summary.json` |
| `estThreeHi` | 5.88 | `adapters/openibr/sil/sil_summary.json` |
| `estThreeLo` | 1.47 | `adapters/openibr/sil/sil_summary.json` |
| `fTwoBaseAfter` | 0 | `verify/fleet2/rules_base_ip0.5.json` |
| `fTwoBaseN` | 8,100 | `verify/fleet2/rules_base_ip0.5.json` |
| `fTwoKp` | 0.5 | `verify/fleet2/rules_weak_ip0.5.json` |
| `fTwoWeakAfter` | 0 | `verify/fleet2/rules_weak_ip0.5.json` |
| `fTwoWeakBefore` | 992 | `verify/fleet/screen_weak.json` |
| `fTwoWeakN` | 2,916 | `verify/fleet2/rules_weak_ip0.5.json` |
| `flBaseFail` | 0 | `verify/fleet/screen.json` |
| `flBaseN` | 8,100 | `verify/fleet/screen.json` |
| `flBaseTie` | 0.05 | `verify/fleet/screen.json` |
| `flBaseTreq` | 20 | `verify/fleet/screen.json` |
| `flBoxes` | 16 | `verify/fleet/certify_fleet.json` |
| `flCertHi` | 0.21 | `verify/fleet/certify_fleet.json` |
| `flCertLo` | 0.02 | `verify/fleet/certify_fleet.json` |
| `flLocalHolds` | 0 | `verify/fleet/local_condition.json` |
| `flLocalN` | 8,100 | `verify/fleet/local_condition.json` |
| `flModelDiff` | 13 | `verify/fleet/single_check.json` |
| `flProved` | 7 | `verify/fleet/certify_fleet.json` |
| `flRemBaseAdm` | 0 | `verify/fleet/remedy_scr.json` |
| `flRemWeakAdm` | 0 | `verify/fleet/remedy_scr.json` |
| `flSimHi` | 400 | `verify/fleet/certify_fleet.json` |
| `flSimLo` | 60 | `verify/fleet/certify_fleet.json` |
| `flStates` | 16 | `verify/fleet/certify_fleet.json` |
| `flWeakFail` | 992 | `verify/fleet/screen_weak.json` |
| `flWeakN` | 2,916 | `verify/fleet/screen_weak.json` |
| `flWeakTie` | 0.12 | `verify/fleet/screen_weak.json` |
| `fpCode` | 928 | `adapters/openibr/sil/sil_summary.json` |
| `fpCodeOs` | 576 | `adapters/openibr/sil/sil_summary.json` |
| `fpRam` | 0 | `adapters/openibr/sil/sil_summary.json` |
| `fpTables` | 256 | `adapters/openibr/sil/sil_summary.json` |
| `gNowMSevenCode` | 1,680 | `adapters/openibr/sil/sil_sm_footprint.json` |
| `gNowMSevenTables` | 18,816 | `adapters/openibr/sil/sil_sm_footprint.json` |
| `gNowRam` | 0 | `adapters/openibr/sil/sil_sm_footprint.json` |
| `guardChecks` | 16456 | `guard/test_guard.json` |
| `guardFailed` | 0 | `guard/test_guard.json` |
| `hdCells` | 12 | `verify/cells3d.json` |
| `ieeeBothOk` | 9 | `verify/phasejump_ieee.json` |
| `ieeeN` | 15 | `verify/phasejump_ieee.json` |
| `ieeeNegBelow` | 6 | `verify/phasejump_ieee.json` |
| `ieeePosBelow` | 1 | `verify/phasejump_ieee.json` |
| `ieeeReq` | 25 | `verify/phasejump_ieee.json` |
| `jCellN` | 240 | `verify/joint.json` |
| `jDf` | 0.2 | `verify/joint.json` |
| `jKernN` | 40 | `verify/jointkern_check.json` |
| `jKernSame` | 40 | `verify/jointkern_check.json` |
| `jPLo` | 0.4 | `verify/joint.json` |
| `jPLoHi` | 0.5 | `verify/joint.json` |
| `jRocof` | 5 | `verify/joint.json` |
| `jSoundFaults` | 59,166 | `verify/joint_sound.json` |
| `jSoundSlips` | 0 | `verify/joint_sound.json` |
| `jTheta` | 25 | `verify/joint.json` |
| `jTopLowN` | 152 | `verify/joint.json` |
| `jTopRatedN` | 0 | `verify/joint.json` |
| `kernBoxes` | 360 | `verify/cellkern_check.json` |
| `kernCSec` | 49 | `verify/cellkern_check.json` |
| `kernIdentical` | 360 | `verify/cellkern_check.json` |
| `kernPySec` | 920 | `verify/cellkern_check.json` |
| `kernValues` | 2,880 | `verify/cellkern_check.json` |
| `learnedFails` | 1 | `bench/benchmark_learned.json` |
| `learnedGuardFails` | 0 | `bench/benchmark_learned.json` |
| `longRuns` | 60 | `adapters/openibr/sil/sil_summary.json` |
| `longSlipTf` | 3 | `adapters/openibr/sil/sil_summary.json` |
| `longSlips` | 14 | `adapters/openibr/sil/sil_summary.json` |
| `mlpActions` | 20 | `learn/policy.json` |
| `mlpHidden` | 8 | `learn/policy.json` |
| `mlpTrain` | 25 | `learn/policy.json` |
| `nsDerateAny` | 1187 | `guard/test_guard.json` |
| `nsJoint` | 149 | `guard/test_guard.json` |
| `nsRangePoint` | 88 | `guard/test_guard.json` |
| `oibCapped` | 109 | `adapters/openibr/envelope_openibr.json` |
| `oibCctHi` | 0.60 | `adapters/openibr/envelope_openibr.json` |
| `oibCctLo` | 0.12 | `adapters/openibr/envelope_openibr.json` |
| `oibD` | 1, 2, 4 | `adapters/openibr/envelope_openibr.json` |
| `oibH` | 1, 2.5, 5 | `adapters/openibr/envelope_openibr.json` |
| `oibPoints` | 162 | `adapters/openibr/envelope_openibr.json` |
| `oibScr` | 2, 3, 5 | `adapters/openibr/envelope_openibr.json` |
| `omcClGrdAdmSlip` | 0 | `adapters/openmodelica/omc_closed.json` |
| `omcClGrdN` | 444 | `adapters/openmodelica/omc_closed.json` |
| `omcClGrdSlip` | 0 | `adapters/openmodelica/omc_closed.json` |
| `omcClTunN` | 576 | `adapters/openmodelica/omc_closed.json` |
| `omcClTunSlip` | 105 | `adapters/openmodelica/omc_closed.json` |
| `omcCmpN` | 8 | `adapters/openmodelica/omc_compare.json` |
| `omcErr` | 8.7e-5 | `adapters/openmodelica/omc_compare.json` |
| `omcGcMis` | 0 | `adapters/openmodelica/omc_guardcheck.json` |
| `omcGcN` | 300 | `adapters/openmodelica/omc_guardcheck.json` |
| `omcNineN` | 1,468 | `adapters/openmodelica/omc_ieee9.json` |
| `omcNineSlip` | 0 | `adapters/openmodelica/omc_ieee9.json` |
| `omcSndN` | 23,058 | `adapters/openmodelica/omc_sound.json` |
| `omcSndProofN` | 19,278 | `adapters/openmodelica/omc_sound.json` |
| `omcSndSlips` | 0 | `adapters/openmodelica/omc_sound.json` |
| `omcVer` | 1.24.4 | `adapters/openmodelica/omc_compare.json` |
| `phCells` | 10,560 | `verify/phys/headroom_summary.json` |
| `phGainMs` | 1.0 | `verify/phys/headroom_summary.json` |
| `phGainPct` | 4 | `verify/phys/headroom_summary.json` |
| `phLimFaults` | 1,731 | `bench/phys_soundness.json` |
| `phLimSlips` | 0 | `bench/phys_soundness.json` |
| `phUnbFaults` | 11,760 | `bench/phys_soundness.json` |
| `phUnbSlips` | 0 | `bench/phys_soundness.json` |
| `pilCountCalls` | 772 | `adapters/pil/pil_result.json` |
| `pilCountSamples` | 600 | `adapters/pil/pil_result.json` |
| `pilDerateMedMfour` | 7,939 | `adapters/pil/pil_result.json` |
| `pilEstDiffPairs` | 4 | `adapters/pil/pil_result.json` |
| `pilEstFirstS` | 5.2 | `adapters/pil/pil_result.json` |
| `pilEstFlashMfour` | 11,060 | `adapters/pil/pil_result.json` |
| `pilEstFlashMseven` | 6,816 | `adapters/pil/pil_result.json` |
| `pilEstIdent` | 0 | `adapters/pil/pil_result.json` |
| `pilEstIntSame` | 4 | `adapters/pil/pil_result.json` |
| `pilEstMaxRel` | 5e-16 | `adapters/pil/pil_result.json` |
| `pilEstRamMfour` | 0 | `adapters/pil/pil_result.json` |
| `pilEstSamples` | 1,030,000 | `adapters/pil/pil_result.json` |
| `pilGuardCodeMfour` | 3,528 | `adapters/pil/pil_result.json` |
| `pilGuardFlashMfour` | 166,176 | `adapters/pil/pil_result.json` |
| `pilGuardFlashMseven` | 166,160 | `adapters/pil/pil_result.json` |
| `pilGuardIdent` | 8 | `adapters/pil/pil_result.json` |
| `pilGuardPairs` | 8 | `adapters/pil/pil_result.json` |
| `pilGuardRamMfour` | 0 | `adapters/pil/pil_result.json` |
| `pilGuardTabMfour` | 162,648 | `adapters/pil/pil_result.json` |
| `pilLibmCos` | 472 | `adapters/pil/pil_result.json` |
| `pilLibmExp` | 108 | `adapters/pil/pil_result.json` |
| `pilLibmLog` | 4 | `adapters/pil/pil_result.json` |
| `pilLibmN` | 20,000 | `adapters/pil/pil_result.json` |
| `pilLibmSin` | 456 | `adapters/pil/pil_result.json` |
| `pilQemu` | 9.2.4 | `adapters/pil/pil_result.json` |
| `pilRangeMaxMfour` | 3,682 | `adapters/pil/pil_result.json` |
| `pilRangeMedMfour` | 998 | `adapters/pil/pil_result.json` |
| `pilRepoRec` | 6,176 | `adapters/pil/pil_result.json` |
| `pilRepoRecorded` | 2,176 | `adapters/pil/pil_result.json` |
| `pilRepoSweep` | 4,000 | `adapters/pil/pil_result.json` |
| `pilSilGuard` | 4256126 | `adapters/pil/pil_result.json` |
| `pilSilPairs` | 4 | `adapters/pil/pil_result.json` |
| `pilSilRuns` | 5 | `adapters/pil/pil_result.json` |
| `pilSmMaxMfour` | 1,010,844 | `adapters/pil/pil_result.json` |
| `pilSmMaxMseven` | 47,451 | `adapters/pil/pil_result.json` |
| `pilSmMedMfour` | 39,726 | `adapters/pil/pil_result.json` |
| `pilSmMedMseven` | 1,228 | `adapters/pil/pil_result.json` |
| `pjMargin` | 0.5 | `verify/phasejump.json` |
| `pjPoints` | 300 | `verify/phasejump.json` |
| `pjSlips` | 0 | `verify/phasejump.json` |
| `powerBoxes` | 1,535,040 | `verify/cells3d_p0.json` |
| `recheckFaults` | 14,424 | `bench/cell3d_soundness_recheck.json` |
| `recheckSlips` | 0 | `bench/cell3d_soundness_recheck.json` |
| `reproN` | 3 | `bench/repro_check.json` |
| `reproSame` | 3 | `bench/repro_check.json` |
| `rlsBiasWorst` | 20.2 | `adapters/openibr/sil/sil_sm_summary.json` |
| `rlsFound` | 30 | `adapters/openibr/sil/sil_sm_summary.json` |
| `rlsFsBiasMax` | 2.1 | `adapters/openibr/sil/sil_sm_summary.json` |
| `rpMarginN` | 50 | `adapters/openibr/replay.json` |
| `rpMarginRide` | 50 | `adapters/openibr/replay.json` |
| `rpMarginS` | 0.1 | `adapters/openibr/replay.json` |
| `rpN` | 50 | `adapters/openibr/replay.json` |
| `rpRide` | 50 | `adapters/openibr/replay.json` |
| `scrCells` | 80 | `verify/cells3d.json` |
| `siemAwCert` | 6,553 | `site2/data/siemens_generalize.json` |
| `siemAwRide` | 7,342 | `site2/data/siemens_generalize.json` |
| `siemFalse` | 0 | `site2/data/siemens_generalize.json` |
| `siemFaults` | 42,120 | `site2/data/siemens_generalize.json` |
| `siemSets` | 234 | `site2/data/siemens_generalize.json` |
| `siemShareHi` | 91 | `site2/data/siemens_generalize.json` |
| `siemShareLo` | 85 | `site2/data/siemens_generalize.json` |
| `siemThreeCert` | 6,495 | `site2/data/siemens_generalize.json` |
| `siemThreeRide` | 7,610 | `site2/data/siemens_generalize.json` |
| `siemTwoCert` | 6,413 | `site2/data/siemens_generalize.json` |
| `siemTwoRide` | 7,077 | `site2/data/siemens_generalize.json` |
| `silAdcBits` | 12 | `adapters/openibr/sil/sil_closed.json` |
| `silAdmSlip` | 0 | `adapters/openibr/sil/sil_summary.json` |
| `silCtrlKhz` | 5 | `adapters/openibr/sil/sil_host.c` |
| `silDelay` | 2 | `adapters/openibr/sil/sil_closed.json` |
| `silDelayUs` | 100 | `adapters/openibr/sil/sil_closed.json` |
| `silDither` | 0.1 | `adapters/openibr/sil/sil_closed.json` |
| `silDitherHz` | 3 | `adapters/openibr/sil/sil_closed.json` |
| `silFsvDefault` | 1.5 | `adapters/openibr/sil/sil_host.c` |
| `silPlantKhz` | 80 | `adapters/openibr/sil/sil_host.c` |
| `silRej` | 60 | `adapters/openibr/sil/sil_summary.json` |
| `silRejN` | 75 | `adapters/openibr/sil/sil_summary.json` |
| `silRide` | 300 | `adapters/openibr/sil/sil_summary.json` |
| `silRuns` | 300 | `adapters/openibr/sil/sil_summary.json` |
| `silStepUs` | 50 | `adapters/openibr/sil/sil_host.c` |
| `smAccCovIn` | 1,040,080 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smAccCovN` | 1,040,080 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smAccRuns` | 40 | `adapters/openibr/sil/sil_sm_accuracy.json` |
| `smCovIn` | 7,800,600 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smCovN` | 7,800,600 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smDither` | 0.02 | `adapters/openibr/sil/sil_sm_accuracy.json` |
| `smFound` | 45 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smFsFound` | 15 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smFsv` | 3.5 | `adapters/openibr/sil/sil_sm_accuracy.json` |
| `smN` | 75 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smOracleFound` | 45 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smPeq` | 1e-9 | `adapters/openibr/sil/sil_sm_accuracy.json` |
| `smStateBytes` | 1,688 | `adapters/openibr/sil/sil_sm_accuracy.json` |
| `smThreeHi` | 3.67 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smThreeLo` | 2.50 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smTickClose` | 26,686 | `adapters/openibr/sil/sil_sm_bench.json` |
| `smTickPfifty` | 448 | `adapters/openibr/sil/sil_sm_bench.json` |
| `smToneA` | 4 | `adapters/openibr/sil/sil_sm_accuracy.json` |
| `smToneB` | 7 | `adapters/openibr/sil/sil_sm_accuracy.json` |
| `smTscGhz` | 2.00 | `adapters/openibr/sil/sil_sm_bench.json` |
| `smWidthHi` | 1.84 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smWidthLo` | 1.39 | `adapters/openibr/sil/sil_sm_summary.json` |
| `smWindow` | 2 | `adapters/openibr/sil/sil_sm_accuracy.json` |
| `sndFaults` | 14,220 | `bench/cell3d_soundness.json` |
| `sndSlips` | 0 | `bench/cell3d_soundness.json` |
| `strongBandHi` | 59.0 | `verify/cells3d.json` |
| `strongBandLo` | 20.4 | `verify/cells3d.json` |
| `sweepErr` | 30 | `bench/benchmark_scr_interval.json` |
| `sweepMaxFails` | 0 | `bench/benchmark_scr_interval.json` |
| `tightAbove` | 0 | `bench/cell3d_tightness.json` |
| `tightMax` | 0.77 | `bench/cell3d_tightness.json` |
| `tightMedian` | 0.50 | `bench/cell3d_tightness.json` |
| `tightMin` | 0.22 | `bench/cell3d_tightness.json` |
| `tightSamples` | 300 | `bench/cell3d_tightness.json` |
| `tmGhz` | 2.00 | `adapters/openibr/sil/sil_summary.json` |
| `tmNetHi` | 38 | `adapters/openibr/sil/sil_summary.json` |
| `tmNetLo` | 28 | `adapters/openibr/sil/sil_summary.json` |
| `tmRuns` | 9 | `adapters/openibr/sil/sil_summary.json` |
| `tmStepHi` | 0.6 | `adapters/openibr/sil/sil_summary.json` |
| `tmStepLo` | 0.5 | `adapters/openibr/sil/sil_summary.json` |
| `trDhD` | 40 | `adapters/traces/emt3_droop_scr3_steadfast.json` |
| `trDhH` | 8 | `adapters/traces/emt3_droop_scr3_steadfast.json` |
| `trDhScr` | 3 | `adapters/traces/emt3_droop_scr3_steadfast.json` |
| `trDhSwing` | 7.3 | `adapters/traces/emt3_droop_scr3_steadfast.json` |
| `trDhTfMs` | 40 | `adapters/traces/emt3_droop_scr3_steadfast.json` |
| `trDhTreqMs` | 150 | `adapters/traces/emt3_droop_scr3_steadfast.json` |
| `trDhVf` | 0.05 | `adapters/traces/emt3_droop_scr3_steadfast.json` |
| `trDoD` | 5 | `adapters/traces/emt3_droop_scr1p5_oracle.json` |
| `trDoH` | 4 | `adapters/traces/emt3_droop_scr1p5_oracle.json` |
| `trDoP` | 0.55 | `adapters/traces/emt3_droop_scr1p5_oracle.json` |
| `trDoScr` | 1.5 | `adapters/traces/emt3_droop_scr1p5_oracle.json` |
| `trDoTfMs` | 150 | `adapters/traces/emt3_droop_scr1p5_oracle.json` |
| `trDoVf` | 0 | `adapters/traces/emt3_droop_scr1p5_oracle.json` |
| `trDtD` | 40 | `adapters/traces/emt3_droop_scr3_tuner.json` |
| `trDtH` | 0.5 | `adapters/traces/emt3_droop_scr3_tuner.json` |
| `trGD` | 4 | `adapters/traces/sil_scr5_guarded.json` |
| `trGH` | 1 | `adapters/traces/sil_scr5_guarded.json` |
| `trGProved` | 0.44 | `adapters/traces/sil_scr5_guarded.json` |
| `trGScr` | 5 | `adapters/traces/sil_scr5_guarded.json` |
| `trGSwing` | 8.0 | `adapters/traces/sil_scr5_guarded.json` |
| `trGTfMs` | 300 | `adapters/traces/sil_scr5_guarded.json` |
| `trGVf` | 0 | `adapters/traces/sil_scr5_guarded.json` |
| `trTD` | 1 | `adapters/traces/sil_scr5_tuner.json` |
| `trTH` | 1 | `adapters/traces/sil_scr5_tuner.json` |
| `trTProved` | 0.12 | `adapters/traces/sil_scr5_tuner.json` |
| `trTSwing` | 22.4 | `adapters/traces/sil_scr5_tuner.json` |
| `vlAw` | 552 | `verify/vloop.json` |
| `vlFast` | 0 | `verify/vloop.json` |
| `vlN` | 720 | `verify/vloop.json` |
| `vlSlow` | 675 | `verify/vloop.json` |
| `vlStudyHi` | 0.100 | `verify/vloop_sound.json` |
| `vlStudyLo` | 0.060 | `verify/vloop_sound.json` |
| `vlTauHi` | 5 | `verify/vloop.json` |
| `vlTauLo` | 0.2 | `verify/vloop.json` |
| `vtAllHalf` | 675 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtAllN` | 5,040 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtAllNine` | 69 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtAllTq` | 425 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtN` | 720 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtOneHalf` | 87 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtOneNine` | 27 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtOneTq` | 60 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtPcells` | 7 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `vtStiffNoEq` | 38 | `verify/vloop2_slipcheck.json` |
| `vtStiffSync` | 4 | `verify/vloop2_slipcheck.json` |
| `vtStiffTauMs` | 0.2 | `verify/vloop2_slipcheck.json` |
| `vtTau` | 0.1 | `verify/vloop2.json, verify/vloop2_p0_*.json` |
| `weakBandHi` | 18.2 | `verify/cells3d.json` |
| `weakBandLo` | 6.4 | `verify/cells3d.json` |

Tables on the pages name their source file under each table; sections rendered from result files name the file and section. The papers use the same keys as LaTeX macros (`\\hf<key>`, `site/*/gen/numbers.tex`, each line commented with its source).

## Source of every figure (from `site2/figs/sources.json`)

| figure | reads |
|---|---|
| `f1_envelope` | `verify/envelope.json` |
| `f2_certified_vs_true` | `verify/envelope.json` |
| `f3_benchmark` | `bench/benchmark.json` |
| `f4_cells` | `verify/cells.json` |
| `f5_scr_cells` | `verify/cells3d.json` |
| `f6_estimator` | `adapters/openibr/sil/sil_summary.json` |
| `f7_phasejump` | `verify/phasejump.json`, `verify/phasejump_ieee.json` |
| `fig_decay_emt3` | `adapters/traces/emt3_droop_scr3_steadfast.json`, `adapters/traces/emt3_droop_scr3_tuner.json`, `adapters/traces/emt3_droop_scr1p5_oracle.json` |
| `fig_decay_sil` | `adapters/traces/sil_scr5_guarded.json`, `adapters/traces/sil_scr5_tuner.json` |
| `fig_emt3` | `adapters/emt3/emt3_summary.json` |
| `fig_emt4` | `adapters/emt4/emt4_summary.json`, `adapters/emt3/emt3_summary.json` |
| `fig_fleet2` | `verify/fleet/screen_weak.json`, `verify/fleet/screen.json`, `verify/fleet2/rules_weak_ip0.5.json`, `verify/fleet2/rules_base_ip0.5.json` |
| `fig_omc` | `adapters/openmodelica/omc_sound.json`, `adapters/openmodelica/omc_closed.json`, `adapters/openmodelica/omc_ieee9.json` |
| `fig_pil` | `adapters/pil/pil_result.json` |
| `fig_siemens` | `site2/data/siemens_generalize.json` |
| `fig_soundness` | `verify/envelope.json`, `bench/cell3d_soundness.json`, `bench/cell3d_soundness_recheck.json`, `verify/joint_sound.json`, `bench/phys_soundness.json`, `adapters/emt3/emt3_summary.json` |
| `fig_vloop2` | `verify/vloop2.json`, `verify/vloop2_p0_0_1.json`, `verify/vloop2_p0_2_3.json`, `verify/vloop2_p0_4_5.json` |
| `hero.gif` | `adapters/traces/sil_scr5_guarded.json`, `adapters/traces/sil_scr5_tuner.json` |
