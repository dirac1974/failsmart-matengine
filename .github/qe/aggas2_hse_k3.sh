# AgGaS2 hybrid on a 3x3x3 mesh (spacing 0.55 to 0.6 per angstrom, coarser than the kit's 0.51):
# the default 4x4x4 is estimated from the other timings to need about two hours on this runner.
set -uo pipefail
python -m failsmart_matengine.dft_slice prepare mp-5342 --level hse_nosoc --out results --k 3 3 3 --nq 3 3 3
d=results/mp-5342_hse_nosoc
timeout 2940 bash $d/run.sh --start; rc=$?
tail -n 25 $d/*.out; exit $rc
