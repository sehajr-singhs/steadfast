#!/bin/sh
# Build the EMT4 hosts into adapters/emt4/build/ (gitignored). Plant from adapters/emt3, controllers from the EMT4 copy.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
E3=$REPO/adapters/emt3
OI=${OPENIBR:-$HOME/OpenIBR}
export PATH=/c/msys64/ucrt64/bin:$PATH
B=$HERE/build
SIL=$REPO/adapters/openibr/sil
mkdir -p $B/generic
python "$E3/gen_generic.py" && cp $E3/build/generic/tuner_generic.h $B/generic/
python "$SIL/gen_tables.py"
CF="-std=c99 -O2 -Wall -Wno-unused-variable"
gcc $CF -I$REPO/guard -I$SIL -I$HERE -I$E3 -I$B/generic -o $B/emt4_generic.exe \
  $HERE/emt4_host.c $E3/plant.c $HERE/ctrl.c $SIL/sil_est.c $REPO/guard/steadfast_guard.c -lm
gcc $CF -shared -o $B/hfg.dll $REPO/guard/steadfast_guard.c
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
gcc -std=c99 -O2 -DARCH_OPENIBR -DHF_GUARD_CORE_ONLY -I$OI/ieee_cigre_dll -I$OI -I$G -I$SIL -I$HERE -I$E3 -o $B/emt4_openibr.exe \
  $HERE/emt4_host.c $E3/plant.c $SIL/sil_est.c $G/steadfast_guard.c $SRC -lm
sha256sum $REPO/guard/steadfast_guard.c $G/steadfast_guard.c > $B/guard_sha256.txt
echo built $B/emt4_generic.exe $B/emt4_openibr.exe
