# Silicon at every level, plus an exchange-mesh test and the PBEsol fixture (dense self-consistent run).
set -uo pipefail
kit="python -m failsmart_matengine.dft_slice"
$kit prepare mp-149 --level pbesol_nosoc --out results --k 12 12 12 --k-dense 12 12 12
$kit prepare mp-149 --level pbesol_soc --out results --k 8 8 8 --k-dense 12 12 12
$kit prepare mp-149 --level hse_nosoc --out results --k 6 6 6 --nq 3 3 3
for q in 1 2 6; do $kit prepare mp-149 --level hse_nosoc --out "results/nq$q" --k 6 6 6 --nq $q $q $q; done
for r in $(find results -name run.sh | sort); do timeout 900 bash "$r" --start || echo "FAILED $r"; done
grep -rH "highest occ\|convergence has\|WALL" results --include=*.out | grep -v ":.*calls" | tail -40
