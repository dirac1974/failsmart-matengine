# Generic case <id>_<level> or <id>_<level>_<note>: one compound, one level, the kit's default meshes, 3 hours at most.
# The note "gmesh" replaces the dense mesh by the self-consistent one (for cells too large for the dense mesh);
# "nk1" and "nk2" use one or two k-point pools, which need less memory.
set -uo pipefail
id="${CASE%%_*}"; rest="${CASE#*_}"
level="${rest%_gmesh}"; level="${level%_nk[12]}"
python -m failsmart_matengine.dft_slice prepare "$id" --level "$level" --out results
d="results/${id}_$level"
case "$rest" in *_gmesh) true;; *) false;; esac && { sed -i "s/ $level.nscf:[a-z_]*//" "$d/run.sh"; }
cat "$d/README.txt"
[ "$level" = hse_nosoc ] && [ "$(grep -c "\[" "$d/structure.json")" -gt 14 ] && export NK=2
case "$rest" in *_nk1) export NK=1;; *_nk2) export NK=2;; esac
timeout 10800 bash "$d/run.sh" --start ; rc=$?
tail -n 25 "$d"/*.out
[ $rc = 0 ] || echo "FAILED or stopped by the time limit (exit $rc)"
exit $rc
