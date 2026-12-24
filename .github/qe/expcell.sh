# Case <id>_<level>_exp: runs the committed input in .github/qe/decks/<id>_<level> as it is (experimental cell).
# One compound and one level per job. Stops after 5 h 35 min, so that the output is still uploaded.
set -uo pipefail
name="${CASE%_exp}"; mkdir -p results; cp -r ".github/qe/decks/$name" results/; d="results/$name"
cat "$d/README.txt"
case "$name" in mp-1079541_hse*) export NK=1;; *hse*) export NK=2;; *) export NK=4;; esac
timeout 20100 bash "$d/run.sh" --start; rc=$?
tail -n 25 "$d"/*.out
[ $rc = 0 ] || echo "FAILED or stopped by the time limit (exit $rc)"
exit $rc
