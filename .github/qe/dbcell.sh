# Case <id>_<level>_db: runs the committed input in .github/qe/decks_db/<id>_<level> (database cell).
# A step that reaches the time limit is stopped cleanly by pw.x itself (max_seconds) and continued from its saved
# state by the next job. Only max_seconds, restart_mode and disk_io are added to the input; the physics is unchanged.
# disk_io keeps the wavefunctions of the spin-orbit runs on disk: CuSbSe2 needs 11 GB for them and ran out of memory.
# Exit 0: all steps done. Exit 75: stopped in time, state kept in results/. Other: failed.
#   LIMIT    seconds after which the job stops itself (default: hybrid 14400, others 18000). pw.x ends a hybrid run only
#            between exchange iterations, and one took 68 minutes for Cu2ZnSnS4, so the hybrid margin is large.
set -uo pipefail
name="${CASE%_db}"; d="results/$name"; mkdir -p results
[ -d "$d" ] || cp -r "${DECKS:-.github/qe/decks_db}/$name" results/
cat "$d/README.txt"; cd "$d" || exit 1
steps=$(sed -n 's/^STEPS=(\(.*\))$/\1/p' run.sh); [ -n "$steps" ] || { echo "no steps in run.sh"; exit 1; }
case "$name" in mp-1079541_hse*) nk=1;; *hse*) nk=2;; mp-20331_*|mp-28711_*|mp-15221_*|mp-561134_*|mp-1102833_*|mp-1189056_*) nk=2;; *) nk=4;; esac
case "$name" in *hse*) LIMIT="${LIMIT:-14400}";; *) LIMIT="${LIMIT:-18000}";; esac
nk="${NK:-$nk}"; [ -f nk1 ] && nk=1
export OMP_NUM_THREADS=1
# The limit can fall just after a hybrid run has reached self-consistency; restarting that finished run crashes pw.x.
finished() {
  [ -f "$1.out" ] && grep -q "JOB DONE" "$1.out" || return 1
  grep -q "EXX self-consistency reached" "$1.out" || ! grep -q "Maximum CPU time exceeded" "$1.out"
}
for s in $steps; do
  step="${s%%:*}"; export ESPRESSO_PSEUDO="$PSEUDO_ROOT/${s##*:}"
  finished "$step" && continue
  left=$(( LIMIT - SECONDS )); [ "$left" -lt "${MIN_LEFT:-300}" ] && { echo "no time left for $step"; exit 75; }
  mode=from_scratch
  if [ -f "$step.out" ]; then
    n=$(ls "$step".out.part* 2>/dev/null | wc -l); mv "$step.out" "$step.out.part$((n + 1))"
    grep -q "Maximum CPU time exceeded" "$step.out.part$((n + 1))" && mode=restart
  fi
  disk=""; [ "$step" = pbesol_soc.scf ] && disk="\n  disk_io = '${DISK_IO:-medium}'"
  sed "s/^&CONTROL$/\&CONTROL\n  max_seconds = $left\n  restart_mode = '$mode'$disk/" "$step.in" > "$step.run.in"
  echo "== $step ($mode, $left s, $nk pools)"
  ${MPIRUN:-mpirun} -np 4 pw.x -nk "$nk" -in "$step.run.in" > "$step.out"; rc=$?
  tail -n 12 "$step.out"
  finished "$step" && continue
  grep -q "Maximum CPU time exceeded" "$step.out" && { echo "$step stopped at the limit"; exit 75; }
  echo "FAILED $step (exit $rc)"
  # Killed without a message is most often memory: the one allowed repeat then uses one pool.
  if [ "$nk" != 1 ] && ! grep -q "Error in routine" "$step.out"; then touch nk1; exit 75; fi
  exit 1
done
