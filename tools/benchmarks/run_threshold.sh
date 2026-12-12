#!/bin/bash
# Fluence sweep of the threshold test (docs/VALIDATION.md §10 step 2): one 1-D column per fluence.
#   run_threshold.sh <runs dir> <end time s> <F0 mJ/cm2> [F0 ...]
# F0 is the peak fluence before the glass, as in the mesh-study case (332 mJ/cm2); the energy on the film
# is 0.87545 F0 pi w0^2 / 2 with w0 = 3 um (USER_GUIDE.md §4.1). Each case: stage 1 to 2 ps (time step at
# most 10 fs, written every 0.1 ps), stage 2 to <end> (at most 1 ps, written every 5 ps), as tools/run_case.sh.
# Extra arguments of make_threshold.sh (wavelength, FWHM, absorption, R) can be passed in MAKE_ARGS.
# Restartable: a finished case (status "done") is skipped; an interrupted one continues from its last write.
set -e
B=$(cd "$(dirname "$0")" && pwd)
RUNS=$1; END=$2; shift 2
source /usr/lib/openfoam/openfoam2406/etc/bashrc >/dev/null 2>&1 || true
mkdir -p "$RUNS"
for F in "$@"; do
  C=$RUNS/F$F
  if [ -f $C/status ] && grep -q done $C/status; then echo "F$F done"; continue; fi
  if [ ! -d $C/constant ]; then
    E=$(python3 -c "import math; print('%.6g' % (0.87545*$F*10*math.pi*(3e-6)**2/2))")   # mJ/cm2 -> J/m2: x10
    bash $B/make_threshold.sh $C $E $MAKE_ARGS
  fi
  if [ ! -d $C/constant/polyMesh ]; then   # also for a case built (and edited) by another script
    (cd $C && blockMesh > log.blockMesh 2>&1 && rm -rf 0 && cp -r 0.orig 0 && topoSet > log.topoSet 2>&1 \
      && setFields > log.setFields 2>&1)
  fi
  cd $C
  stage() {  # stage <end> <maxDeltaT> <writeInterval> <log>
    local last=$(foamListTimes -latestTime -noZero 2>/dev/null | tail -1)
    python3 -c "import sys; sys.exit(0 if float('${last:-0}') < $1*(1-1e-9) else 1)" || return 0
    sed -i -E "s/^endTime .*/endTime         $1;/; s/^maxDeltaT .*/maxDeltaT       $2;/; s/^writeInterval .*/writeInterval   $3;/" system/controlDict
    local n=1; while [ -f $4.part$n ]; do n=$((n+1)); done; [ -f $4 ] && mv $4 $4.part$n
    compInterFoam < /dev/null > $4 2>&1 || { echo "F$F exit $? in $4" >> status; return 1; }
  }
  stage 2e-12 1e-14 1e-13 log.stage1 && stage $END 1e-12 5e-12 log.stage2 && echo done > status
  cd - > /dev/null
done
