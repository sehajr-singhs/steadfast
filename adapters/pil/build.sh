#!/bin/sh
# Build the PIL harness for x86-64 and for two emulated Cortex-M targets into adapters/pil/build/ (gitignored).
# Needs: the SIL build (adapters/openibr/sil/build.sh, for the OpenIBR guard copy and its tables), host gcc and
# arm-none-eabi-gcc (msys2 ucrt64). QEMU is not needed to build.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
SIL=$REPO/adapters/openibr/sil
G=$SIL/build/guard_openibr
export PATH=/c/msys64/ucrt64/bin:$PATH
B=$HERE/build
mkdir -p $B
STRICT="-std=c99 -Wall -ffp-contract=off"
M4="-mcpu=cortex-m4 -mthumb -mfloat-abi=hard -mfpu=fpv4-sp-d16"
M7="-mcpu=cortex-m7 -mthumb -mfloat-abi=hard -mfpu=fpv5-d16"
LINK="--specs=rdimon.specs -nostartfiles -T $HERE/pil.ld -Wl,--gc-sections"
for opt in O2 Os; do
  # x86-64 reference builds
  gcc $STRICT -$opt -DPIL_SIL -DHF_GUARD_CORE_ONLY -I$G -I$SIL -o $B/pil_sil_x86_$opt.exe \
    $HERE/pil_harness.c $G/steadfast_guard.c $SIL/sil_est_sm.c -lm
  gcc $STRICT -$opt -DPIL_REPO -I$REPO/guard -o $B/pil_repo_x86_$opt.exe $HERE/pil_harness.c $REPO/guard/steadfast_guard.c -lm
  for t in m4 m7; do
    [ $t = m4 ] && F=$M4 || F=$M7
    arm-none-eabi-gcc $STRICT -$opt $F -DPIL_SIL -DHF_GUARD_CORE_ONLY -I$G -I$SIL $LINK -Wl,-Map=$B/pil_sil_${t}_$opt.map -o $B/pil_sil_${t}_$opt.elf \
      $HERE/startup.c $HERE/pil_harness.c $G/steadfast_guard.c $SIL/sil_est_sm.c -lm
    arm-none-eabi-gcc $STRICT -$opt $F -DPIL_REPO -I$REPO/guard $LINK -Wl,-Map=$B/pil_repo_${t}_$opt.map -o $B/pil_repo_${t}_$opt.elf \
      $HERE/startup.c $HERE/pil_harness.c $REPO/guard/steadfast_guard.c -lm
    # objects alone, for flash / RAM size
    arm-none-eabi-gcc $STRICT -$opt $F -c -o $B/guard_repo_${t}_$opt.o $REPO/guard/steadfast_guard.c
    arm-none-eabi-gcc $STRICT -$opt $F -DHF_GUARD_CORE_ONLY -I$G -c -o $B/guard_openibr_${t}_$opt.o $G/steadfast_guard.c
    arm-none-eabi-gcc $STRICT -$opt $F -I$SIL -c -o $B/est_sm_${t}_$opt.o $SIL/sil_est_sm.c
  done
done
arm-none-eabi-gcc --version | head -1 > $B/arm_gcc_version.txt
gcc --version | head -1 > $B/x86_gcc_version.txt

# libm comparison (run_pil.py libm_check)
gcc $STRICT -O2 -o $B/libm_x86.exe $HERE/libm_check.c -lm
arm-none-eabi-gcc $STRICT -O2 $M7 $LINK -o $B/libm_m7.elf $HERE/startup.c $HERE/libm_check.c -lm
echo built $B
