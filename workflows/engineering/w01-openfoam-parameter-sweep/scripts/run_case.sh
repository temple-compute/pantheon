#!/bin/bash
# Mesh, check and solve one OpenFOAM case, then keep only what the report
# reads: function object files, short logs and the case parameters.
# Usage: run_case.sh <case dir> <output dir>
set -uo pipefail
case_in=$1
out=$2
mkdir -p "$out"
work=$(mktemp -d)   # inside the container: gone when it exits
cp -r "$case_in"/. "$work"/
cd "$work" || exit 1
np=$(foamDictionary -entry numberOfSubdomains -value system/decomposeParDict)
solver=$(foamDictionary -entry application -value system/controlDict)
start=$(date +%s)
status=ok

run() {  # run <log> <command...>; a failed step stops the case, not the map
    local log=$1; shift
    if ! "$@" > "$log" 2>&1; then
        status="failed: $*"
        return 1
    fi
}

{
    run log.blockMesh blockMesh &&
    { checkMesh > log.checkMesh 2>&1 || echo "checkMesh reported failed checks"; } &&
    if [ "$np" -gt 1 ]; then
        run log.decomposePar decomposePar &&
        run log.solver mpirun -np "$np" "$solver" -parallel
    else
        run log.solver "$solver"
    fi
}
end=$(date +%s)

cp -r postProcessing "$out"/ 2>/dev/null
cp system/parameters "$out"/parameters
cp log.blockMesh log.checkMesh "$out"/ 2>/dev/null
# The solver log grows with every step: keep the start and the end.
if [ -f log.solver ]; then
    head -n 60 log.solver > "$out"/log.solver.head
    tail -n 200 log.solver > "$out"/log.solver.tail
fi
cells=$(awk '/^ *cells:/ {print $2; exit}' log.checkMesh 2>/dev/null)
nonortho=$(awk '/Mesh non-orthogonality Max:/ {print $4; exit}' log.checkMesh 2>/dev/null)
skew=$(awk '/Max skewness =/ {print $4; exit}' log.checkMesh 2>/dev/null)
last=$(awk '!/^#/ && NF {t=$1} END {print t}' postProcessing/forceCoeffs/0/coefficient.dat 2>/dev/null)
cat > "$out"/run.txt <<INFO
status=$status
seconds=$((end - start))
np=$np
solver=$solver
cells=${cells:-}
max_non_orthogonality=${nonortho:-}
max_skewness=${skew:-}
last_time=${last:-}
INFO
cat "$out"/run.txt
exit 0
