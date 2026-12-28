#!/bin/sh
# Build the EMT3 hosts into adapters/emt3/build/ (gitignored). Reads, never writes, the OpenIBR checkout.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
OI=${OPENIBR:-$HOME/OpenIBR}
export PATH=/c/msys64/ucrt64/bin:$PATH
B=$HERE/build
SIL=$REPO/adapters/openibr/sil
mkdir -p $B
python "$HERE/gen_generic.py"
python "$SIL/gen_tables.py"            # OpenIBR guard tables, written to $SIL/build/guard_openibr (same as the SIL)
CF="-std=c99 -O2 -Wall"
# generic build: droop + dVOC, repo guard source and repo tables, unchanged
gcc $CF -I$REPO/guard -I$SIL -I$HERE -I$B/generic -o $B/emt3_generic.exe \
  $HERE/emt3_host.c $HERE/plant.c $HERE/ctrl.c $SIL/sil_est.c $REPO/guard/steadfast_guard.c -lm
gcc $CF -shared -o $B/hfg.dll $REPO/guard/steadfast_guard.c
# OpenIBR build: same guard source (byte-identical copy made by gen_tables.py) against the OpenIBR tables
G=$SIL/build/guard_openibr
LIB=$OI/c_language_library
SRC="$OI/ieee_cigre_dll/gfm_battery_app.c \
 $LIB/gfm_essentials/machine_model_A/machine_model_A.c \
 $LIB/gfm_essentials/current_limiting_A/current_limiting_A.c \
 $LIB/companion_algorithms/ac_monitor_A/ac_monitor_A.c \
 $LIB/companion_algorithms/ac_checks_A/ac_checks_A.c \
 $LIB/companion_algorithms/current_source_A/current_source_A.c \
 $LIB/companion_algorithms/power_limiter_A/power_limiter_A.c \
 $LIB/design_specific_examples/circuit_controls_B/circuit_controls_B.c \
 $LIB/helper_lib/cmplx.c $LIB/helper_lib/timers.c"
gcc -std=c99 -O2 -DARCH_OPENIBR -DHF_GUARD_CORE_ONLY -I$OI/ieee_cigre_dll -I$OI -I$G -I$SIL -I$HERE -o $B/emt3_openibr.exe \
  $HERE/emt3_host.c $HERE/plant.c $SIL/sil_est.c $G/steadfast_guard.c $SRC -lm
sha256sum $REPO/guard/steadfast_guard.c $G/steadfast_guard.c > $B/guard_sha256.txt
cat $B/guard_sha256.txt
echo built $B/emt3_generic.exe $B/emt3_openibr.exe
