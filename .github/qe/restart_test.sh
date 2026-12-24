# Does a calculation stopped and continued several times give the same bands as one run in one go? Silicon, not a control.
set -uo pipefail
kit="python -m failsmart_matengine.dft_slice"
$kit prepare mp-149 --level hse_nosoc --out decks_test --k 12 12 12 --nq 6 6 6
$kit prepare mp-149 --level pbesol_soc --out decks_test --k 8 8 8 --k-dense 30 30 30
cat > compare.py <<'P'
import sys, pathlib, numpy as np
from failsmart_matengine.dft_slice import _final_bands, parse_pw_output
bad = 0
for level, step in (("hse_nosoc", "hse_nosoc.scf"), ("pbesol_soc", "pbesol_soc.scf"), ("pbesol_soc", "pbesol_soc.nscf")):
    if level != sys.argv[1]: continue
    f = [pathlib.Path(f"results/{w}_{level}/{step}.out") for w in ("whole", "pieces")]
    (ka, a), (kb, b) = (_final_bands(x.read_text()) for x in f)
    parts = len(list(f[1].parent.glob(step + ".out.part*")))
    same = a is not None and b is not None and a.shape == b.shape and ka == kb
    diff = float(np.abs(a - b).max()) if same else None
    ga, gb = (parse_pw_output(x) for x in f)
    print(step, "stopped", parts, "times; bands", None if a is None else a.shape, "largest difference in eV:", diff)
    print("   whole ", {k: v for k, v in ga.items() if "gap" in k or "conv" in k}); print("   pieces", {k: v for k, v in gb.items() if "gap" in k or "conv" in k})
    bad += (not same) or diff > 0.002 or not gb["converged"] or (parts == 0 and step != "pbesol_soc.scf")
sys.exit(bad)
P
export DECKS="$PWD/decks_test"; root="$PWD"; bad=0
for run in hse_nosoc:25 hse_nosoc:18 hse_nosoc:14 pbesol_soc:17; do
  level="${run%%:*}"; PIECE="${run##*:}"; rm -rf results/whole_* results/pieces_*; echo "#### $level in pieces of $PIECE s"
  export CASE="mp-149_${level}_db"
  LIMIT=5000 bash .github/qe/dbcell.sh | grep -E "^==|stopped|FAILED"; mv "results/mp-149_$level" "results/whole_$level"
  t=$(grep -h "PWSCF.*WALL" results/whole_$level/*.out | tail -1); echo "in one go: $t"
  n=0; rc=75
  while [ $rc = 75 ] && [ $n -lt 40 ]; do LIMIT="${PIECE:-25}" MIN_LEFT=5 bash .github/qe/dbcell.sh > piece.log; rc=$?; n=$((n + 1)); grep -E "^==|stopped|FAILED" piece.log; done
  mv "results/mp-149_$level" "results/pieces_$level"; echo "$level: $n pieces, exit $rc"; [ $rc = 0 ] || bad=1
  PYTHONPATH="$root" python compare.py $level || bad=1
  mkdir -p "results/$PIECE"; cp -r results/whole_* results/pieces_* "results/$PIECE/"
done
exit $bad
