#!/usr/bin/env bash
# Written by failsmart_matengine.dft_slice. Prints the plan; starts nothing without --start.
#   PSEUDO_ROOT  folder made by `python -m failsmart_matengine.dft_slice pseudos` (required)
#   NP, NK       MPI ranks and k-point pools (default 4 and 4)
#   PW           pw.x executable (default pw.x)
set -euo pipefail
cd "$(dirname "$0")"
STEPS=(hse_nosoc.scf:pbe_sr)
if [ "${1:-}" != "--start" ]; then
  echo "Dry run. Steps: ${STEPS[*]}"
  echo "To run: PSEUDO_ROOT=/path/to/pseudos NP=4 NK=4 ./run.sh --start"
  exit 0
fi
: "${PSEUDO_ROOT:?set PSEUDO_ROOT}"
PSEUDO_ROOT="$(cd "$PSEUDO_ROOT" && pwd)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
for s in "${STEPS[@]}"; do
  name="${s%%:*}"; export ESPRESSO_PSEUDO="$PSEUDO_ROOT/${s##*:}"
  echo "== $name"
  run() { ${MPIRUN:-mpirun} -np "${NP:-4}" "${PW:-pw.x}" -nk "${NK:-4}" -in "$name.in" > "$name.out"; }
  if ! run; then
    # In some cells the grid that pw.x picks for the exchange step clashes with the crystal's symmetry. The same step
    # without symmetry has more k-points and takes several times as long (docs/DFT_RUN_KIT.md).
    grep -q "scale_sym_ops" "$name.out" && ! grep -q "nosym" "$name.in" || exit 1
    echo "== $name again, without symmetry"
    mv "$name.out" "$name.symmetry_error.txt"
    sed -i 's/^&SYSTEM$/\&SYSTEM
  nosym = .true./' "$name.in"
    run
  fi
done
