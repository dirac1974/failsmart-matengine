# One chunk of a job. Writes to GITHUB_ENV: ran (chunks so far) and unfinished (yes or empty).
#   CHUNK     seconds after which a chunk stops itself (default 5400)
#   DEADLINE  seconds after the start of the job when no new work begins (default: hybrid 14400, others 18000).
#             pw.x ends a hybrid run only between exchange iterations; one took 68 minutes for Cu2ZnSnS4.
mkdir -p results
{ "$CONDA/bin/conda" list -p "$RUNNER_TEMP/qe" | grep -E "^(qe|openmpi|libblas|fftw|libxc)"; lscpu | grep -E "Model name|^CPU\(s\)|Thread"; free -g | head -2; df -h . | tail -1; } | tee -a results/environment.txt
python -m failsmart_matengine.dft_slice pseudos --out ~/pseudo_archives > /dev/null || exit 1
export PSEUDO_ROOT=~/pseudo_archives MPIRUN="mpirun --oversubscribe"
# Some runners expose a network device that Open MPI's UCX layer cannot open; use shared memory only.
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm
s=".github/qe/$CASE.sh"; [ -f "$s" ] || s=.github/qe/level.sh
case "$CASE" in
  *_exp) s=.github/qe/expcell.sh;;
  *_db) s=.github/qe/dbcell.sh
    case "$CASE" in *hse*) d=14400;; *) d=18000;; esac
    case "$CASE" in mp-149_*) CHUNK=20; d=100; export MIN_LEFT=5;; esac   # silicon: tests the hand-over from job to job
    left=$(( ${DEADLINE:-$d} - ( $(date +%s) - JOB_START ) )); LIMIT="${CHUNK:-5400}"; [ "$left" -lt "$LIMIT" ] && LIMIT="$left"
    [ "$LIMIT" -lt "${MIN_LEFT:-300}" ] && { echo "no time left in this job"; exit 0; }
    export LIMIT;;
esac
echo "ran=$(( ${ran:-0} + 1 ))" >> "$GITHUB_ENV"
rc=0; bash "$s" || rc=$?
if [ "$rc" = 75 ]; then echo "unfinished=yes" >> "$GITHUB_ENV"; exit 0; fi
echo "unfinished=" >> "$GITHUB_ENV"
[ "$rc" = 0 ] && touch results/DONE
exit "$rc"
