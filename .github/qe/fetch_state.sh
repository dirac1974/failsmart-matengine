# Fetch what earlier jobs saved for a case. usage: fetch_state.sh CASE RUN_ID [RUN_ID ...]   (needs GH_TOKEN)
# Leaves results/ with a finished run (results/DONE), a saved state to continue, or nothing. Newest run and state first.
set -uo pipefail
case_name="$1"; shift
for run in "$@"; do
  names=$(gh api --paginate "repos/$GITHUB_REPOSITORY/actions/runs/$run/artifacts?per_page=100" -q '.artifacts[]|select(.expired|not)|.name') || continue
  for n in "$case_name-continued" "$case_name"; do
    grep -qxF "$n" <<< "$names" || continue
    rm -rf results; gh run download "$run" -R "$GITHUB_REPOSITORY" -n "$n" -D results && [ -f results/DONE ] && { echo "finished in run $run ($n)"; exit 0; }
  done
  for n in state2-$case_name-{4,3,2,1} state-$case_name-{4,3,2,1}; do
    grep -qxF "$n" <<< "$names" || continue
    rm -rf results; gh run download "$run" -R "$GITHUB_REPOSITORY" -n "$n" -D results && { echo "continues from $n of run $run"; exit 0; }
  done
done
rm -rf results; echo "nothing saved: starts from the beginning"
