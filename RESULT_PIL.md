# Processor in the loop: the guard and the estimator on an emulated Cortex-M

Emulated Cortex-M under QEMU, not hardware; a hardware test is planned. Code: `adapters/pil/` (harness `pil_harness.c`, `startup.c`, `pil.ld`, `build.sh`, `gen_inputs.py`, `run_pil.py`, this file `make_result.py`). Every number below is read from `adapters/pil/pil_result.json`, written by `run_pil.py`.

## Short version

- **Guard: byte-identical to the x86-64 build in 8 of 8 target and optimisation pairs** (Cortex-M4F and Cortex-M7, -Os and -O2; the SIL build's guard calls and the repo guard's calls).
- **Estimator: byte-identical over whole runs in 0 of 4 pairs.** It calls sin, cos, exp and log, and newlib (Cortex-M) and the Windows C runtime (x86-64) round some of them differently in the last bit: on 20,000 seeded arguments, sin differs in 456, cos in 472, exp in 108, log in 4. The first differing sample is 5.20 s into a run; after that the SCR bounds and point estimate differ by at most a relative 5.0e-16, and the integer outputs (ready, vertex count, equation count) agree in 4 of 4 pairs. The guard calls in that input are the x86 run's, so the replay does not show whether the guard would decide differently on the emulated estimator's interval.
- SIL inputs: 5 OpenIBR SIL runs (`sil_host.exe` with `SIL_PILLOG`), 1,030,000 estimator samples and 4256126 guard calls, replayed through `sil_est_sm.c` and the guard build the SIL links (OpenIBR tables, `hf_guard_admit_snap`). Guard inputs: 2,176 calls rebuilt from the EMT3 closed-loop runs and 4,000 seeded random calls to every entry point of `guard/steadfast_guard.c`.
- Size (arm-none-eabi-size, object alone, -Os): repo guard 166,176 bytes of flash on the M4F (3,528 code, 162,648 tables), 166,160 on the M7, 0 bytes of RAM; set-membership estimator 11,060 / 6,816 bytes of flash, 0 bytes of static RAM (its state is the caller's struct).
- Instructions executed (QEMU instruction trace, not cycles), -Os: `sm_update` median 39,726 on the M4F (doubles in software) and 1,228 on the M7, at most 1,010,844 / 47,451; `hf_guard_admit_range` median 998, `hf_guard_derate` median 7,939 (at most 180,477) on the M4F.
- QEMU (xPack QEMU emulator version 9.2.4) is not cycle-accurate. No cycle count and no timing claim is made here.

## Setup

| piece | what |
|---|---|
| compilers | arm-none-eabi-gcc.exe (GCC) 13.3.0; x86-64: gcc.exe (Rev8, Built by MSYS2 project) 15.2.0 |
| flags | `-std=c99 -ffp-contract=off`; M4F `-mcpu=cortex-m4 -mthumb -mfloat-abi=hard -mfpu=fpv4-sp-d16`; M7 `-mcpu=cortex-m7 -mthumb -mfloat-abi=hard -mfpu=fpv5-d16`; -Os and -O2 |
| targets | QEMU `mps2-an386` (Cortex-M4F) and `mps2-an500` (Cortex-M7), code at 0x0, data at 0x20000000, newlib with semihosting file I/O (`--specs=rdimon.specs`, own startup) |
| SIL build | `adapters/openibr/sil/build/guard_openibr/steadfast_guard.c` (byte copy of the repo guard) with `-DHF_GUARD_CORE_ONLY` and the OpenIBR tables, plus `adapters/openibr/sil/sil_est_sm.c` |
| repo build | `guard/steadfast_guard.c` with the repo tables, all entry points |
| comparison | the harness writes every result struct (and the estimator's interval, readiness, vertex and equation counts after every sample, and its whole state at the end); files compared byte for byte |

## Bit identity

| build | target | records | output bytes | identical to x86-64 | QEMU seconds |
|---|---|---|---|---|---|
| sil | m4 -Os | 5,286,131 | 92,275,224 | no: guard identical, 438,008 of 1,030,000 estimator samples differ, max relative 5.0e-16 | 2026.4 |
| sil | m7 -Os | 5,286,131 | 92,275,224 | no: guard identical, 438,008 of 1,030,000 estimator samples differ, max relative 5.0e-16 | 101.4 |
| sil | m4 -O2 | 5,286,131 | 92,275,224 | no: guard identical, 438,008 of 1,030,000 estimator samples differ, max relative 5.0e-16 | 3583.8 |
| sil | m7 -O2 | 5,286,131 | 92,275,224 | no: guard identical, 438,008 of 1,030,000 estimator samples differ, max relative 5.0e-16 | 1182.9 |
| repo | m4 -Os | 6,176 | 222,336 | yes | 1.7 |
| repo | m7 -Os | 6,176 | 222,336 | yes | 1.6 |
| repo | m4 -O2 | 6,176 | 222,336 | yes | 1.5 |
| repo | m7 -O2 | 6,176 | 222,336 | yes | 1.7 |

sil x86 -O2 vs -Os: identical.

repo x86 -O2 vs -Os: identical.

## Size

| object | target | flags | code (.text) | tables (.rodata) | .data | .bss | flash | RAM |
|---|---|---|---|---|---|---|---|---|
| guard (repo source, all entry points, repo tables) | Cortex-M4F (QEMU mps2-an386) | -Os | 3,528 | 162,648 | 0 | 0 | 166,176 | 0 |
| guard (SIL build: core only, OpenIBR tables) | Cortex-M4F (QEMU mps2-an386) | -Os | 2,124 | 30,520 | 0 | 0 | 32,644 | 0 |
| set-membership estimator | Cortex-M4F (QEMU mps2-an386) | -Os | 9,884 | 1,176 | 0 | 0 | 11,060 | 0 |
| guard (repo source, all entry points, repo tables) | Cortex-M4F (QEMU mps2-an386) | -O2 | 4,940 | 162,648 | 0 | 0 | 167,588 | 0 |
| guard (SIL build: core only, OpenIBR tables) | Cortex-M4F (QEMU mps2-an386) | -O2 | 3,072 | 30,508 | 0 | 0 | 33,580 | 0 |
| set-membership estimator | Cortex-M4F (QEMU mps2-an386) | -O2 | 10,684 | 1,176 | 0 | 0 | 11,860 | 0 |
| guard (repo source, all entry points, repo tables) | Cortex-M7 (QEMU mps2-an500) | -Os | 3,512 | 162,648 | 0 | 0 | 166,160 | 0 |
| guard (SIL build: core only, OpenIBR tables) | Cortex-M7 (QEMU mps2-an500) | -Os | 2,108 | 30,520 | 0 | 0 | 32,628 | 0 |
| set-membership estimator | Cortex-M7 (QEMU mps2-an500) | -Os | 5,640 | 1,176 | 0 | 0 | 6,816 | 0 |
| guard (repo source, all entry points, repo tables) | Cortex-M7 (QEMU mps2-an500) | -O2 | 4,928 | 162,648 | 0 | 0 | 167,576 | 0 |
| guard (SIL build: core only, OpenIBR tables) | Cortex-M7 (QEMU mps2-an500) | -O2 | 3,072 | 30,508 | 0 | 0 | 33,580 | 0 |
| set-membership estimator | Cortex-M7 (QEMU mps2-an500) | -O2 | 6,060 | 1,176 | 0 | 0 | 7,236 | 0 |

Library calls left undefined in the objects (resolved from libgcc / libm at link time): guard_repo m4 -Os: none; guard_openibr m4 -Os: none; est_sm m4 -Os: __aeabi_d2iz, __aeabi_dadd, __aeabi_dcmpge, __aeabi_dcmpgt, __aeabi_dcmple, __aeabi_dcmplt, __aeabi_ddiv, __aeabi_dmul, __aeabi_dsub, __aeabi_i2d, cos, exp, floor, log, sin, sqrt; guard_repo m7 -Os: none; guard_openibr m7 -Os: none; est_sm m7 -Os: cos, exp, log, sin, sqrt.

## Instructions executed per call

Counted from QEMU's exec trace with one instruction per translation block, filtered to the harness, guard, estimator, libgcc and libm code. Guard: every 8th call of the guard inputs (772 calls). Estimator: 600 consecutive samples of SIL run 2, starting 41,698 samples after the estimator starts, loaded with the exact state the x86 replay had there, so the slice contains window closes; plus that run's 500 guard calls. Counts include a few instructions of argument set-up; the empty marker pair is subtracted. Filter check (M4F -Os, filtered against unfiltered trace): guard equal on 40 calls, estimator equal on 300 samples.

| call | target | n | min | median | p99 | max | mean |
|---|---|---|---|---|---|---|---|
| `hf_guard_admit` | Cortex-M4F (QEMU mps2-an386) -Os | 65 | 66 | 565 | 1,726 | 1,729 | 566.3 |
| `hf_guard_admit_fault` | Cortex-M4F (QEMU mps2-an386) -Os | 75 | 42 | 471 | 3,705 | 4,416 | 675.8 |
| `hf_guard_admit_fleet` | Cortex-M4F (QEMU mps2-an386) -Os | 68 | 88 | 711 | 1,748 | 1,945 | 666.2 |
| `hf_guard_admit_joint` | Cortex-M4F (QEMU mps2-an386) -Os | 57 | 45 | 259 | 689 | 768 | 245.8 |
| `hf_guard_admit_range` | Cortex-M4F (QEMU mps2-an386) -Os | 334 | 45 | 998 | 3,682 | 3,682 | 1120.4 |
| `hf_guard_admit_snap` | Cortex-M4F (QEMU mps2-an386) -Os | 72 | 45 | 59 | 59 | 59 | 58.4 |
| `hf_guard_current_limit` | Cortex-M4F (QEMU mps2-an386) -Os | 52 | 50 | 1,964 | 6,105 | 7,125 | 1561.7 |
| `hf_guard_derate` | Cortex-M4F (QEMU mps2-an386) -Os | 49 | 50 | 7,939 | 161,964 | 180,477 | 25589.9 |
| `sm_update` | Cortex-M4F (QEMU mps2-an386) -Os | 600 | 31,954 | 39,726 | 40,156 | 1,010,844 | 41343.2 |
| `hf_guard_admit_snap (SIL build)` | Cortex-M4F (QEMU mps2-an386) -Os | 500 | 211 | 236 | 236 | 236 | 232.4 |
| `hf_guard_admit` | Cortex-M7 (QEMU mps2-an500) -Os | 65 | 66 | 555 | 1,668 | 1,671 | 552.6 |
| `hf_guard_admit_fault` | Cortex-M7 (QEMU mps2-an500) -Os | 75 | 42 | 467 | 3,591 | 4,272 | 660.3 |
| `hf_guard_admit_fleet` | Cortex-M7 (QEMU mps2-an500) -Os | 68 | 88 | 700 | 1,690 | 1,879 | 650.8 |
| `hf_guard_admit_joint` | Cortex-M7 (QEMU mps2-an500) -Os | 57 | 45 | 259 | 680 | 756 | 245.4 |
| `hf_guard_admit_range` | Cortex-M7 (QEMU mps2-an500) -Os | 334 | 45 | 970 | 3,542 | 3,542 | 1084.9 |
| `hf_guard_admit_snap` | Cortex-M7 (QEMU mps2-an500) -Os | 72 | 45 | 59 | 59 | 59 | 58.4 |
| `hf_guard_current_limit` | Cortex-M7 (QEMU mps2-an500) -Os | 52 | 50 | 1,929 | 5,902 | 6,880 | 1524.1 |
| `hf_guard_derate` | Cortex-M7 (QEMU mps2-an500) -Os | 49 | 50 | 7,705 | 156,149 | 173,925 | 24749.8 |
| `sm_update` | Cortex-M7 (QEMU mps2-an500) -Os | 600 | 1,228 | 1,228 | 1,228 | 47,451 | 1305.0 |
| `hf_guard_admit_snap (SIL build)` | Cortex-M7 (QEMU mps2-an500) -Os | 500 | 206 | 230 | 230 | 230 | 226.5 |

## Limits

- Emulated, not hardware. QEMU runs the instruction set of the Cortex-M4F and Cortex-M7; it does not model pipelines, caches, flash wait states or bus timing, so it is not cycle-accurate. Instruction counts are not cycle counts, and no time per call on a real microcontroller is claimed. A hardware test is planned.
- Bit identity of the guard is shown for these inputs, these compilers and these flags (floating-point contraction off). The estimator is not bit-identical because the two math libraries round differently; linking the same libm on both sides, or a correctly rounded one, was not tried.
- The guard inputs of the repo build are EMT3 decisions rebuilt from the result files and a seeded random sweep, not a log of a live loop; the SIL build's inputs are a log of live SIL runs.
- The estimator's instruction counts come from a slice of one run, started from the logged state; the guard's from every eighth call. The largest counts are the largest seen in those subsets, not a proved worst case.
- Only the supervisory code runs on the emulated core. The plant and OpenIBR's controller stay on x86 in the SIL; this is not a closed loop through the emulated microcontroller.

## Reproduce

```
sh adapters/openibr/sil/build.sh      # SIL host (with SIL_PILLOG) and the OpenIBR guard copy
sh adapters/pil/build.sh              # x86-64, Cortex-M4F and Cortex-M7 builds
python adapters/pil/gen_inputs.py     # records the SIL runs and writes the guard inputs
python adapters/pil/run_pil.py        # QEMU (xPack QEMU Arm, QEMU_ARM=path) -> adapters/pil/pil_result.json
python adapters/pil/make_result.py    # this file
```
