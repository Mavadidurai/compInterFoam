#!/bin/bash
# Run a droplet-impact case built by make_impact.sh: to 2 ns written every 0.05 ns (spreading), then to
# 6 ns written every 0.2 ns (recoil). Restartable: it continues from the latest write.
#   run_impact.sh <case dir> [number of processes, default 1]
# With more than one process the case is decomposed (scotch) and reconstructed at the end.
set -e
cd "$1"; NP=${2:-1}
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
if [ $NP -gt 1 ]; then
  sed -i -E "s/^numberOfSubdomains .*/numberOfSubdomains $NP;/; s/^method .*/method          scotch;/" system/decomposeParDict
  [ -d processor0 ] || decomposePar > log.decomposePar 2>&1
  latest() { foamListTimes -processor -latestTime -noZero 2>/dev/null | tail -1; }
  solve() { mpirun -np $NP compInterFoam -parallel < /dev/null > $1 2>&1; }
else
  latest() { foamListTimes -latestTime -noZero 2>/dev/null | tail -1; }
  solve() { compInterFoam < /dev/null > $1 2>&1; }
fi
lt() { python3 -c "import sys; sys.exit(0 if float('${1:-0}') < float('$2')*(1-1e-9) else 1)"; }
step() {  # step <end> <writeInterval> <log>
  lt "$(latest)" $1 || return 0
  sed -i -E "s/^endTime .*/endTime         $1;/; s/^writeInterval .*/writeInterval   $2;/" system/controlDict
  local n=1; while [ -f $3.part$n ]; do n=$((n+1)); done; [ -f $3 ] && mv $3 $3.part$n
  echo "$(date -u +%FT%T) run from t=$(latest) to $1 on $NP process(es)" >> status.txt
  local rc=0; solve $3 || rc=$?
  echo "$(date -u +%FT%T) exit $rc at t=$(latest)" >> status.txt
  [ $rc = 0 ] || exit $rc
}
step 2e-9 5e-11 log.run1
step 6e-9 2e-10 log.run2
if [ $NP -gt 1 ]; then reconstructPar -newTimes > log.reconstructPar 2>&1 && rm -rf processor*; fi
echo "$(date -u +%FT%T) finished" >> status.txt
